# Changelog

## v1.1.0

### Fixed
- `ossd_sspi.m`: the function looked for helper functions that are local to
  `ossd_band_pipeline.m` and never found them. It therefore always used a raw,
  signed cosine plane with L = 80 and ignored the options `'use_robust'` and `'L'`.
  It now builds the same plane as the decomposition (absolute cosine similarity,
  median/MAD normalization per delay), and both options work.

### Added
- `ossd_sspi(x, modes, 'legacy', true)` returns the v1.0.0 value.
- `ossd_sspi` reports an error for an unknown option instead of ignoring it.
- `reproduce.m` prints SSPI on the normalized plane (Equation 43 of the article),
  on the raw plane, and as computed in v1.0.0.
- `ossd_ablation.m` (Section 2.4, Table 1) and `ossd_sensitivity_analysis.m` (end of
  Section 2.7). They were not part of v1.0.0.

### Notes on the two added scripts
- K, OI, Burst and Diag are computed as for the article.
- RRE and SNR are computed from the sum of the modes. The version used while preparing
  the article added the residual back first, so RRE was always 0 and SNR was only
  that of the added noise. These columns are not printed in the article.
- The SSPI column of the sensitivity script was removed. It was always 1 for the same
  reason and is not reported in the article for these sweeps.
- OI in both scripts is the off-diagonal Frobenius norm of the normalized Gram matrix
  divided by K(K-1)/2. It differs from Equation 40, which `ossd_decompose` returns.
- Diag is the sum of |corr| over all mode-component pairs, not only matched pairs.
- V1 reduces the joint refinement to one sweep and the final least-squares step; it
  does not skip it.
- V4 uses k = 1.5, which is the default, so it repeats V0.
- The sweeps use k = 2.0 as their reference; the package default is 1.5.
- README: note on the noise dependence of the ablation results. In ten noise
  realisations the effect of MGS+LS on OI always appears; the lower burst recovery of
  V3 appears in three.

### Changed
- `demo_OSSD_Basic.m` is unchanged, but the SSPI it prints is now computed on the
  normalized plane with L = 128, so it differs from v1.0.0.

### Effect on reported values
Synthetic benchmark of the article (`reproduce.m`, MATLAB, rng(7,'twister')):

| SSPI | Value |
|------|-------|
| as computed in v1.0.0 (value printed in the article) | 0.9858 |
| normalized plane, L = 128 (`'use_robust', true`) | 0.7963 |
| raw plane, L = 128 (`'use_robust', false`) | 0.9892 |

The value in the article differs from the definition in Equation 43 because the
v1.0.0 code did not apply the normalization and used L = 80. The definition is
unchanged; v1.1.0 follows it.

The other Table 3 values that `reproduce.m` prints agree with the article.

On nearly periodic signals the spread of each delay column is very small, and the
normalization enlarges small differences. SSPI on the normalized plane can then
be low or negative even when the reconstruction error is small.

### Not changed
The decomposition and all other metrics (RRE, SNR, OI, recoveries, CCI, SDI, MSR).

### Documentation
- Citation updated to the published article.
- Toolbox requirements corrected: `hilbert` needs the Signal Processing Toolbox,
  `corr` in `reproduce.m`, `ossd_ablation.m` and `ossd_sensitivity_analysis.m` needs the Statistics and Machine Learning Toolbox.
- Table and figure numbers follow the published article.

## v1.0.0
The code that accompanied the article.
