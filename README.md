# pkpdspace

Simulation and exploration of PK/PD spaces.

**Status: development version 0.0.5. Not released: no tag, no DOI, no CRAN or R-universe submission.** Implemented: 5 PK and 5 PD/toxicity-proxy components (16 PD-bearing structures), a randomly shifted Sobol design, chunked and resumable batch simulation, regimen comparison at equal total dose, a dimensionless phase diagram, importers and audit for user-supplied FRDB files, mapping of real-drug summaries and individual time courses onto a label-free one-compartment library with abstention, and an optional surrogate. See `NEWS.md`, `validation/` and `design/`.

The package is for methodological research and exploratory comparison of dosing strategies. It is not a clinical dosing or regulatory decision tool. Units are h, L, mg and mg/L; all example values are synthetic.

```r
library(pkpdspace)
model <- pkpd_model(pk = "one_compartment", pd = "direct_emax")
par <- c(CL = 2, V = 20, EC50 = 0.5, hill = 1)   # synthetic
a <- regimen(amount = 24, interval = 24, n = 14)
b <- regimen(amount = 12, interval = 12, n = 28)
dimensionless(model, par, a)$regimen[c("alpha", "beta", "mean_effect")]
dimensionless(model, par, b)$regimen[c("alpha", "beta", "mean_effect")]
```

Both regimens deliver 24 mg/day. With `hill = 1` the direct Emax relation is concave in concentration, so the more frequent regimen has the higher mean steady-state effect; `phase_diagram()` maps where this difference is large or negligible, and where the time above an effect threshold moves the other way.

## What the validation shows (and does not)

Results are in `validation/` (STAGE-C.md, STAGE-D.md, STAGE-E.md) and are reproduced by `workflows/`. Real-drug mapping beat a population-median baseline for a held-out Cmax but its 90% intervals were too narrow, and it did not beat a population-profile baseline on two individual time-course datasets. Surrogates were evaluated on two structures only. Published-model reproduction and a second independent real summary dataset were not done (NOT EVALUATED).

## Data

The package never downloads or redistributes data; see `design/data-terms.md`. Fixtures in `inst/extdata/` are synthetic.

Development plan, acceptance record and design decisions: `design/`.
