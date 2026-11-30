# Stage E results (research case study and release preparation)

Scripts: `workflows/03_generate_space.R` with `config/frequency.R` (4 mechanisms x 8,192 virtual drugs x 5 regimens, 0.001% to 0.26% failed solves per structure), `workflows/10_frequency_study.R`. Outputs: `validation/results/freq-*.csv`, `outputs/figures/freq-fig*.png`.

## Dosing-frequency case study (QOI: when do qd and bid differ at equal total dose?)
Thresholds were fixed in the script before the analysis (time above threshold: difference >= 0.10 of the window; mean effect: relative difference >= 5%).
Share of virtual drugs above the threshold (time above / mean effect / either): direct Emax 10.3% / 40.4% / 41.6%; effect compartment 6.3% / 21.7% / 22.9%; indirect response 1.9% / 40.7% / 41.0%; persistent binding 3.2% / 7.2% / 8.3%.
Median |relative mean-effect difference| for alpha_qd <= 1 was at most 0.20% in all four mechanisms; for alpha_qd above 10 it was 55.3%, 7.4%, 46.0% and 0.85%.
Real-drug overlay (PK coordinate only; 1,994 FRDB drugs with a half-life): 44.5% have alpha_qd > 3. No PD coordinate exists for these drugs, so no real-drug claim about frequency is made.
Equation (1) agrees with `steady_state_bolus()` (0.4488198 in the checked example).
Draft article (English and Japanese, unpublished): `design/writing-draft/`.

## Release preparation (nothing published)
Vignettes `pkpdspace` and `evidence-and-mapping`; `_pkgdown.yml`; `CITATION.cff` (no DOI); `site-integration/` (site registry entry proposal, data manifest with sha256, model manifest, release checklist). No repository, tag, release, DOI, R-universe or CRAN entry exists; the site was not modified.

## Not done
The `research` and `full` generation tiers (configs not written, NOT RUN); public browser demo; pkgdown deployment; CI run; V3 published-model reproduction; a PD-bearing real dataset for the overlay.
