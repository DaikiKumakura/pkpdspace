# pkpdspace guide

[Back to README](README.md)

## What is implemented (0.0.5)

- 5 PK and 5 PD/toxicity-proxy components (16 PD-bearing structures).
- A randomly shifted Sobol design, chunked and resumable batch simulation.
- Regimen comparison at equal total dose and a dimensionless phase diagram (`phase_diagram()`).
- Importers and audit for user-supplied FRDB files.
- Mapping of real-drug summaries and individual time courses onto a label-free one-compartment library, with abstention.
- An optional surrogate model.

Units are h, L, mg and mg/L. Change history: [NEWS.md](NEWS.md).

## Validation

Results are in [`validation/`](validation/) ([STAGE-C](validation/STAGE-C.md), [STAGE-D](validation/STAGE-D.md),
[STAGE-E](validation/STAGE-E.md), [PILOT](validation/PILOT.md)) and are reproduced by the scripts in `workflows/`.

- Real-drug mapping beat a population-median baseline for a held-out Cmax, but its 90% intervals were too narrow.
- It did not beat a population-profile baseline on two individual time-course datasets.
- Surrogates were evaluated on two structures only.
- Published-model reproduction and a second independent real summary dataset were **not evaluated**.

## Data

The package never downloads or redistributes data; see [`design/data-terms.md`](design/data-terms.md). Fixtures in
`inst/extdata/` are synthetic.

## Design records

Development plan, acceptance record and design decisions: [`design/PLAN.md`](design/PLAN.md),
[`design/decisions.md`](design/decisions.md).
