function out = ossd_sspi(x, modes, varargin)
%OSSD_SSPI  Self-Similarity Preservation Index of a decomposition.
%   Part of OSSD-Basic by F. Latifoğlu and L. Latifoğlu (Erciyes
%   University).  See ossd_decompose.m for full author / citation
%   information; LICENSE in package root for terms of use.
%
%   out = ossd_sspi(x, modes)
%   out = ossd_sspi(x, modes, 'L', 80, 'max_tau', 120, ...)
%
%   Quantifies how well a decomposition (x ~ sum_k modes(:,k))
%   preserves the input's geometric self-similarity structure:
%
%       SSPI(x, modes) = 1 - || S(x) - S(xhat) ||_F / || S(x) ||_F
%
%   where xhat = sum(modes, 2) and S(.) is the robust-normalised
%   self-similarity plane built exactly as in ossd_band_pipeline
%   (trajectory matrix, |cosine| similarity, median/MAD per delay).
%
%   Interpretation:
%     SSPI -> 1   modes preserve x's self-similarity structure
%                 (geometric, delay-domain content is retained)
%     SSPI -> 0   the decomposition has discarded structural
%                 information; the recombined signal looks similar
%                 in the time domain but lives on a different
%                 self-similarity manifold
%     SSPI < 0    pathological case (rarely occurs unless modes
%                 introduce spurious structure not present in x)
%
%   This metric is a structural quality criterion that
%   distinguishes self-similarity-based decompositions from purely
%   additive ones.  Frequency-domain methods (EMD, VMD, SSA) only
%   guarantee sum(modes) ~ x and therefore can score arbitrarily
%   low SSPI even when their RRE is excellent — the recomposed
%   signal matches in time but its geometric structure is not
%   preserved.  OSSD, by construction, optimises a band-wise
%   approximation of S(x) and therefore lies near SSPI -> 1.
%
%   --- Inputs ---
%     x     N x 1 input signal.
%     modes N x K matrix of decomposition modes (any method).
%     ...   name-value options:
%             'L'           (default 80)  trajectory window length
%             'max_tau'     (default 120) max lag for similarity plane
%             'use_robust'  (default true) compare on robust-normalised
%                           plane S_rob; set false to compare on raw S
%             'legacy'      (default false) true reproduces the values of
%                           the first release, which ignored use_robust
%                           and L: signed cosine plane without
%                           normalisation, last max_tau rows dropped, L = 80
%
%   --- Outputs (struct) ---
%     out.sspi              scalar in (-inf, 1]
%     out.frob_diff         || S(x) - S(xhat) ||_F
%     out.frob_ref          || S(x) ||_F
%     out.rre_time_domain   reconstruction error in the time domain
%                           (for sanity comparison: rre << 1 - sspi
%                           means the decomposition is structurally
%                           less faithful than its time-domain error
%                           would suggest)
%     out.params_used       struct of parameters used for S(.)
%
%   --- Example ---
%     out = ossd_decompose(x, params);
%     s = ossd_sspi(x, out.modes);
%     fprintf('SSPI = %.4f (RRE = %.4f)\n', s.sspi, s.rre_time_domain);

% --------------------------------------------------------------------------
% Parse options.
% --------------------------------------------------------------------------
opt = struct('L', 80, 'max_tau', 120, 'use_robust', true, 'legacy', false);
fn = fieldnames(opt);
for i = 1:2:numel(varargin)
    hit = find(strcmpi(varargin{i}, fn), 1);    % case-insensitive ('L' or 'l')
    if isempty(hit)
        error('ossd_sspi:option', 'Unknown option: %s', varargin{i});
    end
    opt.(fn{hit}) = varargin{i + 1};
end
if opt.legacy
    opt.L = 80;
    opt.use_robust = false;
end

x = x(:);
N = numel(x);

if isempty(modes)
    out = struct('sspi', NaN, 'frob_diff', NaN, 'frob_ref', NaN, ...
                 'rre_time_domain', 1, 'params_used', opt);
    return;
end

xhat = sum(modes, 2);

% --------------------------------------------------------------------------
% Build self-similarity planes for x and xhat using OSSD's pipeline.
% --------------------------------------------------------------------------
[Sx, Sxhat] = local_build_planes(x, xhat, opt);

if isempty(Sx) || isempty(Sxhat)
    out = struct('sspi', NaN, 'frob_diff', NaN, 'frob_ref', NaN, ...
                 'rre_time_domain', norm(x - xhat) / (norm(x) + eps), ...
                 'params_used', opt);
    return;
end

% Both planes must have identical shape; trim to common region if not.
[Sx, Sxhat] = local_align_planes(Sx, Sxhat);

% --------------------------------------------------------------------------
% Compute Frobenius distance, ignoring NaNs (which may appear at the
% borders of the robust-normalised plane).
% --------------------------------------------------------------------------
mask = isfinite(Sx) & isfinite(Sxhat);
if ~any(mask(:))
    out = struct('sspi', NaN, 'frob_diff', NaN, 'frob_ref', NaN, ...
                 'rre_time_domain', norm(x - xhat) / (norm(x) + eps), ...
                 'params_used', opt);
    return;
end

dif = Sx(mask) - Sxhat(mask);
ref = Sx(mask);
frob_diff = sqrt(sum(dif .^ 2));
frob_ref  = sqrt(sum(ref .^ 2));
sspi = 1 - frob_diff / (frob_ref + eps);

out = struct();
out.sspi            = sspi;
out.frob_diff       = frob_diff;
out.frob_ref        = frob_ref;
out.rre_time_domain = norm(x - xhat) / (norm(x) + eps);
out.params_used     = opt;
end


% ==========================================================================
% Helpers
% ==========================================================================

function [Sx, Sxhat] = local_build_planes(x, xhat, opt)
if opt.legacy
    [Sx,    ok1] = local_simple_plane(x,    opt.L, opt.max_tau);
    [Sxhat, ok2] = local_simple_plane(xhat, opt.L, opt.max_tau);
    if ~ok1 || ~ok2
        Sx = []; Sxhat = [];
    end
    return;
end
Sx    = local_plane(x,    opt.L, opt.max_tau);
Sxhat = local_plane(xhat, opt.L, opt.max_tau);
if opt.use_robust
    Sx    = local_robust_normalize_plane(Sx);
    Sxhat = local_robust_normalize_plane(Sxhat);
end
end

function S = local_plane(x, L, max_tau)
% Same plane as ossd_band_pipeline: S(n, tau) = |cos(window n, window n+tau)|,
% NaN where window n+tau does not exist.
x = x(:);
M = numel(x) - L + 1;
S = [];
if M < 2, return; end
X = x(bsxfun(@plus, (1:L)', 0:M - 1));
Xn = bsxfun(@rdivide, X, sqrt(sum(X .^ 2, 1)) + eps);
mt = min(max_tau, M - 1);
S = nan(M, mt);
for tau = 1:mt
    S(1:M - tau, tau) = abs(sum(Xn(:, 1:M - tau) .* Xn(:, 1 + tau:M), 1)).';
end
end

function Srob = local_robust_normalize_plane(S)
% Same as ossd_band_pipeline: (S - median) / (MAD / 0.6745) per delay.
Srob = S;
for j = 1:size(S, 2)
    v = S(:, j);
    idx = isfinite(v);
    if ~any(idx), continue; end
    vv = v(idx);
    medv = median(vv);
    madv = median(abs(vv - medv)) / 0.6745 + eps;
    Srob(idx, j) = (vv - medv) / madv;
end
end

function [S, ok] = local_simple_plane(x, L, max_tau)
x = x(:);
N = numel(x);
M = N - L + 1;
ok = true;
if M < 2
    S = [];
    ok = false;
    return;
end
% Hankel matrix.
X = zeros(L, M);
for j = 1:M
    X(:, j) = x(j:j + L - 1);
end
% Column-wise normalisation.
nrm = sqrt(sum(X .^ 2, 1)) + eps;
Xn = X ./ nrm;

mt = min(max_tau, M - 1);
S = zeros(M - mt, mt);
for n = 1:(M - mt)
    base = Xn(:, n);
    for tau = 1:mt
        S(n, tau) = sum(base .* Xn(:, n + tau));
    end
end
end

function [A, B] = local_align_planes(A, B)
% Trim two planes to a common rectangular shape if they differ.
if isequal(size(A), size(B))
    return;
end
nA = min(size(A, 1), size(B, 1));
mA = min(size(A, 2), size(B, 2));
A = A(1:nA, 1:mA);
B = B(1:nA, 1:mA);
end
