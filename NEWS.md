# pkpdspace 0.1.0

First release. Same code as the development version 0.0.5 (Stage E, research and release preparation).

* `DATA_SOURCES.md`: data sources and terms. Per-drug FRDB tables are not distributed; only aggregate validation summaries are included.
* CI on Linux, Windows and macOS.

# pkpdspace 0.0.5

Stage E (research and release preparation), development version.

* Vignettes (`pkpdspace`, `evidence-and-mapping`), `_pkgdown.yml`, `CITATION.cff`.
* `workflows/10_frequency_study.R` and `config/frequency.R`: dosing-frequency case study.

# pkpdspace 0.0.4

Stage D (learning), development version.

* `fit_surrogate()` / `predict()` (quadratic-in-log baseline or xgboost; domain box, seed, training-data hash, fallback recorded), `drug_pk_table()`, `fit_empirical_prior()`, `evaluate_empirical_prior()`.
* `workflows/08_learn.R`, `09_inverse_calibration.R`, `config/surrogate.R`; `03_generate_space.R` now saves the parameter table and accepts a structure filter. Results in `validation/STAGE-D.md`.

# pkpdspace 0.0.3

Stage C (evidence and mapping), development version.

* Evidence layer: `import_frdb()` (user-supplied FRDB files, units to h/mg/mg/L, original values kept), `audit_evidence()`, `import_curated()`, `import_adme_assay()`, `import_timecourse()`, evidence-type vocabulary.
* Mapping: label-free `pk_library()`; `map_drug()`/`map_drugs()` (summary mode, abstention: `insufficient_evidence`, `out_of_support`, `not_identifiable`, `low_effective_sample_size`); `map_subject()`/`evaluate_timecourse()`; `annotate_drugs()` attaches labels only afterwards.
* Requires R >= 4.5.0 (`tools::sha256sum`).
* `workflows/06_map_real_drugs.R`; results in `validation/STAGE-C.md`. No data are redistributed.

# pkpdspace 0.0.2

Stage B (dynamic space), development version.

* Model library: K01 to K05 and P01 to P05 (see `supported_models()` for the registered combinations), rxode2 engine with the closed form kept as reference.
* `parameter_space()`, `sample_space()` (randomly shifted Sobol or pseudo-random, identifiers by design index), `simulate_space()` (chunking, atomic chunk files, resume, dry run, failure records), `compare_regimens()` (equal-total-dose check, pairwise differences, Pareto flags).
* `workflows/03_generate_space.R`, `workflows/07_convergence.R`, pilot report in `validation/PILOT.md`.
* Fixed: tiny negative concentrations from the solver made the Hill term NaN and failed whole parameter sets.

# pkpdspace 0.0.1

Stage A (foundation), development version.

* Event engine: `regimen()`, `regimen_set()` (iv bolus, finite infusion; repeated, loading and step-up doses).
* Registry: one-compartment linear PK (K01) and direct Emax / Hill PD (P01); other combinations are rejected.
* `simulate_profile()` in closed form, `extract_features()`, `dimensionless()` and `phase_diagram()` (equal dose rate, closed-form steady state).
* Verification: closed form against an independent RK4 solver and `rxode2`, mass balance, steady-state formulas against numerical integration, Jensen property, unit invariance, input rejection.
* Not implemented yet: other PK/PD structures, parameter-space sampling, batched simulation, evidence import, mapping, learning.
