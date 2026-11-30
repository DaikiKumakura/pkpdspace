frdb_fixture <- function() {
  s <- data.frame(
    evidence_id = sprintf("fx-%d", 1:3), source = "synthetic fixture", drug_id = c("fx-a", "fx-a", "fx-b"), drug_name = c("A", "A", "B"),
    unii = NA_character_, evidence_type = "synthetic", species = "Homo sapiens", route = c("Oral", "Oral", "Intravenous"),
    schedule = "SINGLE", dose_mg = c(100, 100, 50), dose_basis = "absolute", auc_type = "∞",
    cmax_mg_per_l = c(2, 2.2, NA), auc_mg_h_per_l = c(20, 22, 10), thalf_h = c(6, 6.4, 4), source_uri = NA_character_, stringsAsFactors = FALSE)
  structure(list(summaries = s, drugs = NULL, manifest = NULL), class = "pkpd_evidence")
}

test_that("unit conversion is explicit and never guesses", {
  expect_equal(to_mg_per_l(5, "ng/mL", NA_real_), 5e-3)
  expect_equal(to_mg_per_l(1, "μM", 300), 0.3)
  expect_true(is.na(to_mg_per_l(1, "μM", NA_real_)))
  expect_equal(to_mg_h_per_l(60, "ng × min/mL", NA_real_), 1e-3)
  expect_true(is.na(to_mg_h_per_l(1, "mg/L", NA_real_)))
  expect_true(is.na(to_mg_per_l(1, "weird", 100)))
  expect_equal(to_hours(c(30, 1), c("min", "day")), c(0.5, 24))
})

test_that("a library summary matches the analytic one-compartment results", {
  lib <- data.frame(CL = 2, V = 20, ka = 1, F = 0.5)
  iv <- pk_summaries(lib, "iv"); expect_equal(iv$auc_per_dose, 0.5); expect_equal(iv$thalf, log(2) / 0.1)
  po <- pk_summaries(lib, "oral"); expect_equal(po$auc_per_dose, 0.25)
  tmax <- log(1 / 0.1) / (1 - 0.1)
  expect_equal(po$cmax_per_dose, 0.5 / 20 * 1 / 0.9 * (exp(-0.1 * tmax) - exp(-tmax)))
})

test_that("map_drug recovers a known drug from its own summaries and abstains without evidence", {
  set.seed(1)
  lib <- pk_library(20000, seed = 3)
  truth <- data.frame(CL = 10, V = 50, ka = 2, F = 0.6)
  sm <- pk_summaries(truth, "oral"); d <- 100
  ev <- frdb_fixture(); ev$summaries <- ev$summaries[0, ]
  ev$summaries <- data.frame(drug_id = "t", drug_name = "T", unii = NA, route = "Oral", schedule = "SINGLE", dose_mg = d, dose_basis = "absolute", auc_type = "∞",
                             cmax_mg_per_l = sm$cmax_per_dose * d, auc_mg_h_per_l = sm$auc_per_dose * d, thalf_h = sm$thalf, source_uri = NA, stringsAsFactors = FALSE)
  m <- map_drug(ev, "t", "Oral", lib)
  expect_true(m$status %in% c("ok", "not_identifiable"))
  # apparent CL/F is identified: truth 10/0.6
  expect_gt(m$parameters$CL_F[3], 10 / 0.6); expect_lt(m$parameters$CL_F[1], 10 / 0.6)
  expect_gt(m$ess, 1)
  one <- ev; one$summaries <- one$summaries[, ]; one$summaries$cmax_mg_per_l <- NA; one$summaries$thalf_h <- NA
  expect_equal(map_drug(one, "t", "Oral", lib)$status, "insufficient_evidence")
  expect_error(map_drug(ev, "nope", "Oral", lib), "Unknown drug_id")
})

test_that("evidence from mg/kg doses is not converted and is kept out of mapping", {
  ev <- frdb_fixture(); ev$summaries$dose_basis <- "per_kg"
  expect_equal(map_drug(ev, "fx-a", "Oral", pk_library(500, seed = 1))$status, "insufficient_evidence")
})

test_that("curated and ADME importers validate their input", {
  f <- system.file("extdata", "curated_fixture.csv", package = "pkpdspace")
  d <- import_curated(f); expect_s3_class(d, "pkpd_curated"); expect_true(all(d$evidence_type == "synthetic"))
  bad <- utils::read.csv(f); bad$evidence_type[1] <- "real"; tmp <- tempfile(fileext = ".csv"); utils::write.csv(bad, tmp, row.names = FALSE)
  expect_error(import_curated(tmp), "Unknown evidence type")
  bad <- utils::read.csv(f); bad$evidence_type <- "published_estimate"; utils::write.csv(bad, tmp, row.names = FALSE)
  expect_error(import_curated(tmp), "source_uri")
  a <- import_adme_assay(system.file("extdata", "adme_fixture.csv", package = "pkpdspace")); expect_equal(nrow(a), 2)
})

test_that("import_timecourse builds one regimen and observation set per subject", {
  d <- data.frame(ID = c(1, 1, 1, 1, 2, 2, 2), TIME = c(0, 0, 1, 4, 0, 2, 6), AMT = c(100, 0, 0, 0, 80, 0, 0),
                  DV = c(0, 0, 3, 1.5, 0, 2, 1), EVID = c(1, 0, 0, 0, 1, 0, 0))
  tc <- import_timecourse(d, "ID", "TIME", "DV", "AMT", evid = "EVID", route = "oral")
  expect_length(tc$subjects, 2); expect_equal(tc$subjects[[1]]$conc, c(3, 1.5)); expect_equal(tc$dropped, 1L)
})
