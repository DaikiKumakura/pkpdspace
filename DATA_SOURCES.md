# Data sources and terms (audited 2026-11-26)

Publicly accessible is not the same as redistributable. No source data are committed or redistributed. The workflows read them from the git-ignored `workflows/data-cache/`. Per-drug FRDB tables produced by `workflows/06_map_real_drugs.R` are written there locally and are not distributed; only aggregate summaries are kept in `validation/results/`.

| Source | Use here | Version / hash | Terms found | Redistributed |
| --- | --- | --- | --- | --- |
| NCATS Fast Response Database (FRDB) | cross-drug summary PK (13,455 rows, 3,079 compounds) | frdb-v2024-12-30.zip, sha256 647b80d9...9c7a | No redistribution licence found on the download page; treated as use-only | no |
| nlmixr2data 2.0.10 (CRAN) | individual time courses (theo_sd, warfarin) | tarball sha256 8555db27117eac43... | package licence GPL-2 / GPL-3; origin of each dataset per its help page | no |
| PK-DB (Grzegorzewski et al., NAR 2021;49(D1):D1358-D1364, doi:10.1093/nar/gkaa990) | not imported | - | attribution and citation required; substantial-reuse and commercial-licensing conditions | no |

Synthetic fixtures (`inst/extdata/*_fixture.csv`) carry `evidence_type = "synthetic"` and are for tests only.
