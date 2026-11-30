# Stage D results (scripts `workflows/03_generate_space.R` with `config/surrogate.R`, `08_learn.R`, `09_inverse_calibration.R`)

All numbers are outputs in `validation/results/stageD-*.csv`. Adoption thresholds were written in `08_learn.R` before evaluation.

## T1 surrogate (16,384 virtual drugs per structure, 5 regimens, K01xP01 and K01xP04; 70/30 split by virtual drug plus a withheld design-corner block)
Boosted trees (xgboost, fixed settings, no tuning on test data) vs the quadratic-in-log-parameters baseline vs a no-information baseline, median over regimens, held-out RMSE (log scale; logit scale for time-above):

| structure | target | null | linear | boost | boost / linear |
| --- | --- | --- | --- | --- | --- |
| K01xP01 | AUC | 2.05 | 0.264 | 0.0077 | 0.028 |
| K01xP04 | AUC | 2.06 | 0.262 | 0.0076 | 0.028 |
| K01xP01 | Cmax | 1.01 | 0.176 | 0.0044 | 0.022 |
| K01xP04 | Cmax | 1.01 | 0.175 | 0.0043 | 0.021 |
| K01xP01 | mean effect | 2.47 | 0.782 | 0.119 | 0.165 |
| K01xP04 | mean effect | 2.41 | 0.319 | 0.118 | 0.377 |
| K01xP01 | time above | 6.02 | 2.77 | 0.459 | 0.174 |
| K01xP04 | time above | 6.63 | 3.60 | 1.81 | 0.504 |

Speed per drug-regimen row: simulator 0.78 ms (K01xP01), 0.70 ms (K01xP04); boosted prediction 6.1 and 4.1 microseconds (about 130x and 170x). The simulator figure includes all features and the cost of feature extraction.
Against the pre-set rule (ratio <= 0.5, >= 5x faster): adopted as an optional approximation for AUC, Cmax, mean effect (both structures) and time-above on K01xP01. Not adopted: time-above on K01xP04 (ratio 0.504; absolute error 1.8 logit units, also large at the design edge). Even where adopted, time-above and mean effect keep large absolute errors; the simulator stays the default.
Caveats: the bounding-box domain check reports ~99-100% of the withheld corner as "in domain" (it cannot see a missing corner), so out-of-distribution protection is weak. Only two structures and one regimen panel were studied; 14 structures are untested.

## T2 empirical prior (FRDB, drug-level repeated 5-fold, 50 folds)
Oral (909 drugs): held-out log density -3.84 (independent), -3.789 (sample covariance), -3.789 (shrinkage); the correlation of log apparent clearance and log half-life is -0.32. A modest gain from modeling correlation, not from shrinkage.
Intravenous (156 drugs): -4.017 / -4.019 / -4.049; correlation -0.09. No improvement over independent normals; correlation not adopted for IV.
Limits: one value per drug is a geometric mean over heterogeneous studies; studies differ in population, assay and formulation; no modality or target conditioning was fitted.

## T3 inverse mapping (400 held-out synthetic drugs, 100,000-candidate library, noise SD 0.10 = likelihood SD, so this checks calibration, not robustness)
90% interval coverage: CL/F 0.915, V/F 0.885, ka 0.873, F 0.880 (nominal 0.90); rank-histogram chi-square (9 df): 2.95, 4.30, 9.80, 6.75 (5% critical value 16.9). Median 90% interval width (log): 0.29 for CL/F, 1.98 V/F, 5.99 ka, 1.84 F. Median ESS 42 (low; larger libraries would help).
Direct boosted-tree point regression has similar point errors (log-RMSE CL/F 0.094 vs 0.086, V/F 1.79 vs 1.84, ka 2.19 vs 2.17, F 0.62 vs 0.67) and no uncertainty: it gives a confident number where the posterior is nearly as wide as the prior. The weighted-candidate set is kept; no amortized estimator was added.

## Not done
Surrogates for the other 14 structures and for oral regimens; hierarchical/modality-conditioned priors; SBI; time-course-mode acceleration.
