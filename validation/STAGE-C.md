# Stage C results (script: `workflows/06_map_real_drugs.R`, seed 20261126, library 100,000 candidates)

All numbers are outputs in `validation/results/`.

## FRDB coverage (frdb-audit-*.csv)
13,455 rows, 3,079 drugs (all Homo sapiens); Cmax 11,358 rows, AUC 11,054, half-life 9,195, all three 7,798; 1,577 rows have per-kg or per-m2 doses (not converted); 36 duplicated rows; 20 half-lives above 1,000 h and 5 non-positive Cmax flagged, not removed.

## Oral summary mapping (per-drug table not distributed; see DATA_SOURCES.md)
Of 3,079 drugs: ok 1,309; insufficient evidence 1,567; out of support 66; not identifiable 134; low ESS 3 (abstentions kept in the table).

## Hold-out of Cmax (300 drugs; Cmax withheld, predicted from AUC + half-life)
Log-RMSE 1.11 (map) vs 1.85 (baseline: median dose-normalized Cmax of other drugs); within 2-fold 63% vs 30%; 90% predictive interval covers 71% (below nominal: intervals too narrow, i.e. under-dispersed uncertainty). Exploratory; drug-level hold-out, but the first 300 eligible drugs, not a random draw.

## Individual time courses (single-dose subjects, first 60% of observations condition, rest predicted)
Theophylline (12 subjects): log-RMSE 0.665 (map) vs 0.287 (population baseline), 90% interval coverage 1.0. Warfarin (32 subjects): 0.448 vs 0.389, coverage 1.0.
The mapping did NOT beat the population-profile baseline on these data; the baseline uses information from the other subjects, the mapping uses only the subject's early points with a very wide prior. Intervals are over-wide here.

## Not evaluated
Published-model reproduction (V3); mapping of multi-dose time courses (nimoData); a second independent summary dataset; PD mapping; synthetic-recovery study of CL vs F identifiability beyond the unit test.
