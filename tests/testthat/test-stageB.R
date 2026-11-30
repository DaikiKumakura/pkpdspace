skip_if_not_installed("rxode2")

p1 <- c(CL = 2, V = 20)
two_comp_amount <- function(t, D, CL, V, Q, Vp) {
  M <- matrix(c(-(CL + Q) / V, Q / Vp, Q / V, -Q / Vp), 2, 2)
  e <- eigen(M)
  vapply(t, function(tt) (e$vectors %*% diag(exp(e$values * tt)) %*% solve(e$vectors) %*% c(D, 0))[1], numeric(1))
}

test_that("ODE engine reproduces the K01 x P01 closed form", {
  m <- pkpd_model("one_compartment", "direct_emax")
  par <- c(p1, EC50 = 0.5, hill = 2)
  for (r in list(regimen(amount = 24, interval = 24, n = 3),
                 regimen(amounts = c(50, 25), interval = 12, n = 2, route = "iv_infusion", duration = 3))) {
    tt <- seq(0, 72, by = 0.5)
    a <- simulate_profile(m, par, r, tt, engine = "analytic")
    b <- simulate_profile(m, par, r, tt, engine = "ode")
    expect_lt(max(abs(a$amount - b$amount)) / max(a$amount), 1e-6)
    expect_lt(max(abs(a$effect - b$effect)), 1e-6)
  }
})

test_that("K02 oral input matches the closed form including ka = k", {
  m <- pkpd_model("first_order_input")
  tt <- seq(0, 60, by = 1)
  r <- regimen(amount = 100, route = "oral")
  for (ka in c(0.5, 3)) {
    p <- simulate_profile(m, c(p1, ka = ka, F = 0.7), r, tt)
    k <- 0.1
    ref <- 0.7 * 100 * ka / (ka - k) * (exp(-k * tt) - exp(-ka * tt))
    expect_lt(max(abs(p$amount - ref)) / max(ref), 1e-6)
  }
  p <- simulate_profile(m, c(p1, ka = 0.1, F = 1), r, tt)
  expect_lt(max(abs(p$amount - 100 * 0.1 * tt * exp(-0.1 * tt))) / 100, 1e-6)
  # iv input into the central compartment is not scaled by F
  piv <- simulate_profile(m, c(p1, ka = 1, F = 0.3), regimen(amount = 100), tt)
  expect_equal(piv$amount, 100 * exp(-0.1 * tt), tolerance = 1e-6)
})

test_that("K03 matches an eigen-decomposition reference", {
  m <- pkpd_model("two_compartment")
  par <- c(CL = 2, V = 20, Q = 5, Vp = 40)
  tt <- seq(0, 100, by = 2)
  p <- simulate_profile(m, par, regimen(amount = 100), tt)
  ref <- two_comp_amount(tt, 100, 2, 20, 5, 40)
  expect_lt(max(abs(p$amount - ref)) / 100, 1e-6)
  # Q -> 0 limit recovers K01
  p0 <- simulate_profile(m, c(par[c("CL", "V")], Q = 1e-10, Vp = 40), regimen(amount = 100), tt)
  expect_equal(p0$amount, 100 * exp(-0.1 * tt), tolerance = 1e-6)
})

test_that("K04: Vmax -> 0 recovers K01; saturation lowers clearance at high dose; mass balance holds", {
  m <- pkpd_model("saturable_elimination")
  tt <- seq(0, 200, by = 0.05)
  r <- regimen(amount = 100)
  p <- simulate_profile(m, c(p1, Vmax = 1e-12, Km = 1), r, tt)
  expect_equal(p$amount, 100 * exp(-0.1 * tt), tolerance = 1e-6)
  lo <- simulate_profile(m, c(p1, Vmax = 5, Km = 1), regimen(amount = 10), tt)
  hi <- simulate_profile(m, c(p1, Vmax = 5, Km = 1), regimen(amount = 1000), tt)
  trapz <- function(y) sum(diff(tt) * (head(y, -1) + tail(y, -1)) / 2)
  # dose-normalized AUC rises with dose when elimination saturates
  expect_gt(trapz(hi$concentration) / 1000, trapz(lo$concentration) / 10)
  # mass balance: dose = amount + eliminated (linear + saturable)
  elim <- trapz(2 * hi$concentration + 5 * hi$concentration / (1 + hi$concentration))
  expect_equal(hi$amount[length(tt)] + elim, 1000, tolerance = 1e-4)
})

test_that("K05: mass balance of parent and active species; analyte outputs are separate", {
  m <- pkpd_model("active_species", "direct_emax")
  par <- c(CL = 2, V = 20, fm = 0.4, CLm = 1, Vm = 10, mwr = 0.8, EC50 = 0.2, hill = 1)
  tt <- seq(0, 400, by = 0.05)
  p <- simulate_profile(m, par, regimen(amount = 100), tt)
  trapz <- function(y) sum(diff(tt) * (head(y, -1) + tail(y, -1)) / 2)
  M <- p$active_concentration * 10
  formed <- 0.8 * 0.4 * 2 * trapz(p$concentration)
  expect_equal(M[length(tt)] + 1 * trapz(p$active_concentration), formed, tolerance = 1e-4)
  expect_equal(formed, 0.8 * 0.4 * 100, tolerance = 1e-3)
  expect_true(all(c("concentration", "active_concentration", "effect") %in% names(p)))
  # the default driver is the active species
  expect_equal(p$stimulus, p$active_concentration / (0.2 + p$active_concentration), tolerance = 1e-6)
})

# long infusion -> constant driver concentration Css = rate / CL
steady_regimen <- regimen(amount = 2000, route = "iv_infusion", duration = 1000)

test_that("PD structures reach their analytic steady states under a constant driver", {
  Css <- 2000 / 1000 / 2
  tt <- c(0, 900)
  S <- function(C, EC, h) C^h / (EC^h + C^h)
  p2 <- simulate_profile(pkpd_model("one_compartment", "effect_compartment"), c(p1, ke0 = 0.5, EC50 = 0.7, hill = 2, Emax = 0.9), steady_regimen, tt)
  expect_equal(p2$effect[2], 0.9 * S(Css, 0.7, 2), tolerance = 1e-5)
  expect_equal(p2$effect[1], 0)
  p3 <- simulate_profile(pkpd_model("one_compartment", "indirect_response"), c(p1, kout = 0.3, Imax = 0.8, EC50 = 0.7, hill = 1.5), steady_regimen, tt)
  expect_equal(p3$effect[2], 0.8 * S(Css, 0.7, 1.5), tolerance = 1e-5)
  expect_equal(p3$effect[1], 0)
  p4 <- simulate_profile(pkpd_model("one_compartment", "binding"), c(p1, kon = 2, koff = 0.5, Emax = 1), steady_regimen, tt)
  expect_equal(p4$effect[2], 2 * Css / (2 * Css + 0.5), tolerance = 1e-5)
  p5 <- simulate_profile(pkpd_model("one_compartment", toxicity = "toxicity_proxy"), c(p1, krec = 0.2, Hmax = 0.6, EC50_tox = 0.4, hill_tox = 3), steady_regimen, tt)
  expect_equal(p5$toxicity[2], 0.6 * S(Css, 0.4, 3), tolerance = 1e-5)
  expect_equal(p5$toxicity[1], 0)
})

test_that("indirect response and occupancy stay in range; a toxicity proxy runs in parallel with efficacy", {
  m <- pkpd_model("first_order_input", "direct_emax", toxicity = "toxicity_proxy")
  par <- c(CL = 2, V = 20, ka = 1, F = 1, EC50 = 0.2, hill = 1, EC50_tox = 1, hill_tox = 2, krec = 0.1)
  p <- simulate_profile(m, par, regimen(amount = 50, interval = 24, n = 7, route = "oral"), seq(0, 240, by = 1))
  expect_true(all(c("effect", "toxicity") %in% names(p)))
  expect_true(all(p$toxicity >= 0 & p$toxicity <= 1 + 1e-9))
  pb <- simulate_profile(pkpd_model("one_compartment", "binding"), c(p1, kon = 50, koff = 0.01), regimen(amount = 500, interval = 12, n = 10), seq(0, 120, by = 0.5))
  expect_true(all(pb$effect >= 0 & pb$effect <= 1 + 1e-9))
})

test_that("sample_space is deterministic by design index and rejects bad input", {
  m <- pkpd_model("one_compartment", "direct_emax")
  sp <- parameter_space(m, list(CL = c(0.1, 10), V = c(5, 100), EC50 = c(0.01, 10)), fixed = c(hill = 1))
  a <- sample_space(sp, 64, seed = 3); b <- sample_space(sp, 64, seed = 3)
  expect_identical(a, b)
  c2 <- sample_space(sp, 64, seed = 4)
  expect_false(isTRUE(all.equal(a$CL, c2$CL)))
  expect_true(all(a$CL >= 0.1 & a$CL <= 10)); expect_true(all(a$hill == 1))
  expect_error(parameter_space(m, list(CL = c(10, 1))), "lower < upper")
  expect_error(parameter_space(m, list(foo = c(1, 2))), "Unknown")
  expect_error(parameter_space(m, list(CL = c(0.1, 10))), "neither")
  sp2 <- parameter_space(m, list(CL = c(0.1, 10), V = c(5, 100), EC50 = c(0.01, 10)), fixed = c(hill = 1), constraints = function(th) th$CL / th$V < 0.1)
  d <- sample_space(sp2, 64, seed = 3)
  expect_true(any(d$status == "rejected")); expect_equal(d$virtual_id, a$virtual_id)
})

test_that("simulate_space does not depend on chunk size and resumes without duplication", {
  m <- pkpd_model("first_order_input", "direct_emax")
  sp <- parameter_space(m, list(CL = c(0.5, 5), V = c(10, 50), ka = c(0.2, 5), EC50 = c(0.05, 2)), fixed = c(hill = 1.5))
  drugs <- sample_space(sp, 24, seed = 11, method = "random")
  regs <- regimen_set(qd = regimen(amount = 24, interval = 24, n = 7, route = "oral"), bid = regimen(amount = 12, interval = 12, n = 14, route = "oral"))
  r1 <- simulate_space(drugs, regs, chunk_size = 24)
  r2 <- simulate_space(drugs, regs, chunk_size = 5)
  r1d <- as.data.frame(r1); r2d <- as.data.frame(r2)
  num <- setdiff(names(r1d), c("virtual_id", "regimen_id", "status", "reason"))
  expect_equal(r1d[order(r1d$virtual_id, r1d$regimen_id), num], r2d[order(r2d$virtual_id, r2d$regimen_id), num], tolerance = 1e-9, ignore_attr = TRUE)
  expect_equal(nrow(r1d), 24 * 2)
  td <- withr::local_tempdir()
  a <- simulate_space(drugs, regs, chunk_size = 5, dir = td)
  expect_equal(attr(a, "manifest")$chunks_resumed, 0)
  file.remove(file.path(td, "chunk_000002.rds"))
  b <- simulate_space(drugs, regs, chunk_size = 5, dir = td)
  expect_equal(attr(b, "manifest")$chunks_resumed, 4)
  expect_equal(nrow(b), nrow(a)); expect_false(anyDuplicated(paste(b$virtual_id, b$regimen_id)) > 0)
  dr <- simulate_space(drugs, regs, chunk_size = 5, dry_run = TRUE)
  expect_s3_class(dr, "pkpd_dry_run"); expect_gt(dr$est_seconds, 0)
})

test_that("compare_regimens: equal total dose is enforced; Jensen shows in the results; failures are not zero-filled", {
  m <- pkpd_model("one_compartment", "direct_emax")
  sp <- parameter_space(m, list(CL = c(0.5, 5), V = c(10, 50), EC50 = c(0.05, 2)), fixed = c(hill = 1))
  drugs <- sample_space(sp, 40, seed = 5, method = "random")
  regs <- regimen_set(qd = regimen(amount = 24, interval = 24, n = 14), bid = regimen(amount = 12, interval = 12, n = 28))
  res <- simulate_space(drugs, regs, times = seq(0, 504, by = 0.5), window = c(336, 504))
  cmp <- compare_regimens(res, metrics = c("mean_effect", "time_above"))
  me <- cmp$pairwise[cmp$pairwise$metric == "mean_effect", ]
  expect_true(all(me$difference >= -1e-3, na.rm = TRUE))
  expect_s3_class(cmp, "pkpd_comparison")
  regs2 <- regimen_set(qd = regimen(amount = 24, interval = 24, n = 14), half = regimen(amount = 6, interval = 12, n = 28))
  res2 <- simulate_space(drugs, regs2, times = seq(0, 504, by = 1), window = c(336, 504))
  expect_error(compare_regimens(res2), "equal total dose")
  bad <- as.data.frame(res); bad$status[1] <- "failed"; bad$mean_effect[1] <- NA
  class(bad) <- c("pkpd_results", "data.frame")
  c3 <- compare_regimens(bad, metrics = "mean_effect")
  expect_true(any(!c3$pairwise$comparable))
  expect_true(is.na(c3$pairwise$difference[!c3$pairwise$comparable][1]))
})
