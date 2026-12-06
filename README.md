# pkpdspace

**Simulation and exploration of PK/PD spaces: compare dosing strategies across whole families of PK/PD models.**

> [!WARNING]
> Development version 0.0.5, not released: no tag, no DOI, no CRAN or R-universe submission. For methodological
> research and exploratory comparison of dosing strategies only; not a clinical dosing or regulatory decision tool.

## Installation

```r
# install.packages("remotes")
remotes::install_github("DaikiKumakura/pkpdspace")
```

## Quick start

```r
library(pkpdspace)
model <- pkpd_model(pk = "one_compartment", pd = "direct_emax")
par <- c(CL = 2, V = 20, EC50 = 0.5, hill = 1)   # synthetic
a <- regimen(amount = 24, interval = 24, n = 14)
b <- regimen(amount = 12, interval = 12, n = 28)
dimensionless(model, par, a)$regimen[c("alpha", "beta", "mean_effect")]
dimensionless(model, par, b)$regimen[c("alpha", "beta", "mean_effect")]
```

Both regimens deliver 24 mg/day. With `hill = 1` the direct Emax relation is concave in concentration, so the more
frequent regimen has the higher mean steady-state effect; `phase_diagram()` maps where this difference is large or
negligible, and where the time above an effect threshold moves the other way. All example values are synthetic.

## Documentation

- [README-GUIDE.md](README-GUIDE.md): implemented features, validation results, data policy and design records
- Vignettes: `vignettes/` (introduction, evidence and mapping)

## Validation and limitations

Real-drug mapping beat a population-median baseline for a held-out Cmax, but its 90% intervals were too narrow and
it did not beat a population-profile baseline on individual time courses. Published-model reproduction was not
evaluated. Details: [README-GUIDE.md](README-GUIDE.md#validation).

## License

GPL (>= 3). See [LICENSE.md](LICENSE.md).
