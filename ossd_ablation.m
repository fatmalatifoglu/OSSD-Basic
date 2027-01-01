% OSSD_ABLATION  Ablation study of OSSD-Basic (article Section 2.4, Table 1).
%   Part of OSSD-Basic by F. Latifoğlu and L. Latifoğlu (Erciyes
%   University).  See ossd_decompose.m for full author / citation
%   information; LICENSE in package root for terms of use.
%
%   >> ossd_ablation
%
%   Runs six variants on the synthetic signal of the ablation and sensitivity
%   studies (dominant carrier 3.08 Hz; not the signal of reproduce.m):
%
%     V0  full OSSD-Basic, default parameters, n_modes = 4
%     V1  joint_refine_iters = 0
%     V2  ossd_band_pipeline only (no outer pipeline, no MGS + LS)
%     V3  rank_energy_target = 1.0
%     V4  threshold check, band_thresh_k = 1.5 (the default, so V4 = V0)
%     V5  V2 with joint_refine_iters = 0
%
%   Notes on the variants and columns
%     V1     ossd_joint_refine always performs at least one sweep and the
%            final least-squares step, so joint_refine_iters = 0 reduces the
%            refinement to its minimum and does not skip it.
%     OI     || |Mn'*Mn| - I ||_F / (K(K-1)/2), Mn = modes with unit norm.
%            This is the quantity in Table 1.  It is not Eq. (40), which
%            divides by the total mode energy and is what ossd_decompose
%            returns in out.diagnostics.orthogonality_index.  The values of
%            the two definitions cannot be compared with each other.
%     Burst  highest |corr| of a single mode, or of the sum of two modes,
%            with c2 + c4.
%     Diag   sum of |corr| over ALL mode-component pairs (4 x 4 = 16 terms
%            for K = 4).  This is the quantity in the Diag column of Table 1.
%     RRE    Eq. (39), ||x - sum(modes)|| / ||x||.
%     SNR    sum(modes) against the noise-free signal, in dB.
%   RRE and SNR are not part of Table 1.
%
%   The signal contains random noise, so other random number generators
%   (for example GNU Octave) give different values for the same seed.
%
%   Output: console table and paper_demo_outputs/Table_Ablation.csv, .xlsx
%   Requires the Signal Processing Toolbox (hilbert) and the Statistics and
%   Machine Learning Toolbox (corr).

clear; close all; clc;
thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
addpath(thisDir);
paperDir = fullfile(thisDir, 'paper_demo_outputs');
if ~isfolder(paperDir), mkdir(paperDir); end

%% Signal
rng(7, 'twister');
fs = 400;  N = 3200;  t = (0:N-1)'/fs;
c1 = 15*sin(2*pi*3.08*t);
c2 = 3*exp(-((t-1.5).^2)/(2*(0.4/3)^2)).*sin(2*pi*22*t);
c3 = 4*(1+0.5*sin(2*pi*1.2*t)).*sin(2*pi*7.8*t);
c4 = 2*exp(-((t-5.5).^2)/(2*(0.3/3)^2)).*sin(2*pi*35*t);
noise   = 0.3*randn(N,1);
x       = c1+c2+c3+c4+noise;
x_clean = c1+c2+c3+c4;
GT      = [c1, c2, c3, c4];
fprintf('N=%d fs=%d Hz\n', N, fs);

%% Variants
p0 = ossd_default_params(N, fs, struct('n_modes', 4));
p1 = p0;  p1.joint_refine_iters = 0;
p3 = p0;  p3.rank_energy_target = 1.0;
p4 = p0;  p4.band_thresh_k      = 1.5;

v_label = {'V0 Full OSSD-Basic'; ...
           'V1 No JointRefine (iters=0)'; ...
           'V2 No MGS+LS (band pipeline only)'; ...
           'V3 Fixed rank (rank_energy_target=1.0)'; ...
           'V4 Threshold check (k=1.5, default)'; ...
           'V5 No JointRefine + No MGS+LS'};
v_par  = {p0; p1; p0; p3; p4; p1};
v_band = [false; false; true; false; false; true];   % band pipeline only

nV = numel(v_label);
v_K     = nan(nV,1);  v_OI   = nan(nV,1);  v_RRE  = nan(nV,1);
v_SNR   = nan(nV,1);  v_c1   = nan(nV,1);  v_burst = nan(nV,1);
v_diag  = nan(nV,1);

fprintf('\n=== ABLATION STUDY ===\n\n');
for i = 1:nV
    fprintf('[%s]\n', v_label{i});
    try
        modes = local_modes(x, v_par{i}, v_band(i));
        [v_K(i), v_OI(i), v_RRE(i), v_SNR(i), v_c1(i), v_burst(i), v_diag(i)] = ...
            local_metrics(x, x_clean, GT, modes);
    catch ME
        fprintf('     [FAILED: %s]\n', ME.message);
    end
end

%% Table
dOI = v_OI - v_OI(1);
dBurst = v_burst - v_burst(1);
T = table(v_label, v_K, v_OI, v_burst, v_diag, v_c1, v_RRE, v_SNR, dOI, dBurst, ...
    'VariableNames', {'Variant','K','OI','burst_rec','diag_sum','c1_rec', ...
    'RRE','SNR_dB','delta_OI','delta_burst'});
writetable(T, fullfile(paperDir, 'Table_Ablation.csv'));
fprintf('\nCSV saved.\n');
try
    writetable(T, fullfile(paperDir, 'Table_Ablation.xlsx'), 'Sheet', 'Ablation');
    fprintf('Excel saved.\n');
catch ME
    fprintf('Excel file not saved: %s\n', ME.message);
end

fprintf('\n%s\n', repmat('=',1,100));
fprintf('%-40s %3s %10s %8s %8s %8s %8s %8s\n', ...
    'Variant','K','OI','Burst','Diag','c1','RRE','SNR(dB)');
fprintf('%s\n', repmat('-',1,100));
for i = 1:nV
    fprintf('%-40s %3g %10.2e %8.3f %8.3f %8.4f %8.4f %8.2f\n', ...
        v_label{i}, v_K(i), v_OI(i), v_burst(i), v_diag(i), ...
        v_c1(i), v_RRE(i), v_SNR(i));
end
fprintf('%s\n', repmat('=',1,100));
fprintf('Table 1 of the article reports K, OI, Burst and Diag.\n');

%% ========================================================================
%% LOCAL FUNCTIONS
%% ========================================================================

function modes = local_modes(x, p, band_only)
% Modes of the full decomposition, or of the band pipeline alone.
if band_only
    out   = ossd_band_pipeline(x, p);
    modes = out.modes;
    if ~isempty(modes) && ~isempty(p.n_modes) && p.n_modes > 0
        modes = modes(:, 1:min(p.n_modes, size(modes,2)));
    end
else
    out   = ossd_decompose(x, p);
    modes = out.modes;
end
end

function [K, OI, RRE, SNR_dB, c1_rec, burst_rec, diag_sum] = ...
    local_metrics(x, x_clean, GT, modes)
% Definitions are given in the file header.
K      = size(modes, 2);
xhat   = sum(modes, 2);
RRE    = norm(x - xhat) / (norm(x) + 1e-12);
SNR_dB = 20*log10(norm(x_clean) / (norm(x_clean - xhat) + 1e-12));

if K >= 2
    Mn = modes ./ (vecnorm(modes,2,1) + 1e-12);
    C  = abs(Mn'*Mn) - eye(K);
    OI = norm(C,'fro') / (K*(K-1)/2);
elseif K == 1
    OI = 0;
else
    OI = NaN;
end

burst_gt = GT(:,2) + GT(:,4);
c1_rec = 0;  burst_rec = 0;  diag_sum = 0;
for ki = 1:K
    c1_rec    = max(c1_rec,    abs(corr(modes(:,ki), GT(:,1))));
    burst_rec = max(burst_rec, abs(corr(modes(:,ki), burst_gt)));
    for gi = 1:size(GT,2)
        diag_sum = diag_sum + abs(corr(modes(:,ki), GT(:,gi)));
    end
end
for ki = 1:K
    for kj = ki+1:K
        burst_rec = max(burst_rec, abs(corr(modes(:,ki)+modes(:,kj), burst_gt)));
    end
end
end
