% OSSD_SENSITIVITY_ANALYSIS  Sensitivity of OSSD-Basic to L, max_tau and k.
%   Part of OSSD-Basic by F. Latifoğlu and L. Latifoğlu (Erciyes
%   University).  See ossd_decompose.m for full author / citation
%   information; LICENSE in package root for terms of use.
%
%   >> ossd_sensitivity_analysis
%
%   Parameter sweeps described at the end of Section 2.7 of the article, on
%   the same synthetic signal as ossd_ablation.m.  One parameter is varied at
%   a time; the others stay at the reference point
%
%       L = 128, max_tau = 120, band_thresh_k = 2.0, n_modes = 4.
%
%   k = 2.0 is the reference of the sweeps.  The package default is
%   band_thresh_k = 1.5 (Table 2 of the article, ossd_default_params.m).
%
%   Columns
%     OI     || |Mn'*Mn| - I ||_F / (K(K-1)/2), Mn = modes with unit norm.
%            It is not Eq. (40), which ossd_decompose returns in
%            out.diagnostics.orthogonality_index.  OI has no meaning for
%            K = 0 and K = 1, where it is 0 or close to 0.
%     Diag   sum of |corr| over ALL mode-component pairs (K x 4 terms), so it
%            also grows with K.
%     RRE    Eq. (39), ||x - sum(modes)|| / ||x||  (1 when K = 0).
%     SNR    sum(modes) against the noise-free signal, in dB.
%   The article reports K, OI and Diag for these sweeps.
%
%   The signal contains random noise, so other random number generators
%   (for example GNU Octave) give different values for the same seed.
%
%   Output: console table and
%           paper_demo_outputs/Table_SA_Sensitivity.csv, .xlsx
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
fs = 400;  T = 8;  N = fs*T;
t  = (0:N-1)' / fs;
c1   = 15 * sin(2*pi*3.08*t);
env2 = exp(-((t-1.5).^2)/(2*(0.4/3)^2));
c2   = 3  * env2 .* sin(2*pi*22*t);
c3   = 4  * (1+0.5*sin(2*pi*1.2*t)) .* sin(2*pi*7.8*t);
env4 = exp(-((t-5.5).^2)/(2*(0.3/3)^2));
c4   = 2  * env4 .* sin(2*pi*35*t);
noise = 0.3*randn(N,1);
x       = c1+c2+c3+c4+noise;
x_clean = c1+c2+c3+c4;
GT      = [c1, c2, c3, c4];
fprintf('Signal: N=%d, fs=%d Hz\n', N, fs);

%% Reference point and grids
ref = struct('L', 128, 'max_tau', 120, 'band_thresh_k', 2.0, ...
             'n_modes', 4, 'fs', fs);
sweep_name = {'L', 'max_tau', 'band_thresh_k'};
sweep_grid = {[64, 96, 128, 160, 192, 256], ...
              [60, 90, 120, 150, 180], ...
              [1.5, 1.75, 2.0, 2.5, 3.0, 3.5]};

%% Sweeps
nR = sum(cellfun(@numel, sweep_grid));
Parameter = cell(nR,1);   Value = nan(nR,1);   Reference = false(nR,1);
K   = nan(nR,1);  OI  = nan(nR,1);  Diag   = nan(nR,1);
RRE = nan(nR,1);  SNR_dB = nan(nR,1);
i = 0;
for s = 1:numel(sweep_name)
    name = sweep_name{s};
    fprintf('\n=== Sweeping %s ===\n', name);
    for val = sweep_grid{s}
        i = i + 1;
        p = ref;
        p.(name) = val;
        Parameter{i} = name;
        Value(i)     = val;
        Reference(i) = (val == ref.(name));
        try
            out = ossd_decompose(x, p);
            [K(i), OI(i), Diag(i), RRE(i), SNR_dB(i)] = ...
                local_metrics(x, x_clean, GT, out.modes);
        catch ME
            fprintf('  [FAILED: %s]\n', ME.message);
        end
        fprintf('  %s=%g  K=%g  OI=%.2e  Diag=%.3f\n', name, val, K(i), OI(i), Diag(i));
    end
end

%% Table
T_sa = table(Parameter, Value, Reference, K, OI, Diag, RRE, SNR_dB);
writetable(T_sa, fullfile(paperDir, 'Table_SA_Sensitivity.csv'));
fprintf('\nCSV saved.\n');
try
    writetable(T_sa, fullfile(paperDir, 'Table_SA_Sensitivity.xlsx'), ...
               'Sheet', 'Sensitivity');
    fprintf('Excel saved.\n');
catch ME
    fprintf('Excel file not saved: %s\n', ME.message);
end

fprintf('\n%s\n', repmat('-',1,78));
fprintf('%-14s %8s %4s %11s %8s %8s %8s\n', ...
    'Parameter','Value','K','OI','Diag','RRE','SNR(dB)');
fprintf('%s\n', repmat('-',1,78));
for i = 1:nR
    mark = '';
    if Reference(i), mark = '  <-- reference'; end
    fprintf('%-14s %8.2f %4g %11.2e %8.3f %8.4f %8.2f%s\n', ...
        Parameter{i}, Value(i), K(i), OI(i), Diag(i), RRE(i), SNR_dB(i), mark);
end
fprintf('%s\n', repmat('-',1,78));

%% ========================================================================
%% LOCAL FUNCTIONS
%% ========================================================================

function [K, OI, diag_sum, RRE, SNR_dB] = local_metrics(x, x_clean, GT, modes)
% Definitions are given in the file header.
K      = size(modes, 2);
xhat   = sum(modes, 2);
RRE    = norm(x - xhat) / (norm(x) + 1e-12);
SNR_dB = 20*log10(norm(x_clean) / (norm(x_clean - xhat) + 1e-12));

Mn = modes ./ (vecnorm(modes,2,1) + 1e-12);
C  = abs(Mn'*Mn) - eye(K);
OI = norm(C,'fro') / max(1, K*(K-1)/2);

diag_sum = 0;
for ki = 1:K
    for gi = 1:size(GT,2)
        diag_sum = diag_sum + abs(corr(modes(:,ki), GT(:,gi)));
    end
end
end
