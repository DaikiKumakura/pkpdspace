model <- pkpd_model("one_compartment", "direct_emax")
par0 <- c(CL = 2, V = 20, EC50 = 0.5, hill = 1)

test_that("single IV bolus matches the closed form", {
  r <- regimen(amount = 100, route = "iv_bolus")
  tt <- c(0, 1, 5, 24, 72)
  p <- simulate_profile(model, par0, r, tt)
  expect_equal(p$concentration, 100 / 20 * exp(-0.1 * tt), tolerance = 1e-12)
  expect_equal(p$amount, 100 * exp(-0.1 * tt), tolerance = 1e-12)
})

test_that("closed form agrees with an independent RK4 solver (bolus, repeated, infusion, step-up)", {
  tt <- seq(0, 96, by = 0.5)
  regs <- list(
    regimen(amount = 24, interval = 24, n = 4),
    regimen(amounts = c(200, 100, 100), interval = 12, n = 3, route = "iv_infusion", duration = 2),
    regimen(amounts = c(10, 20, 40, 80), interval = 8, n = 4))
  for (r in regs) {
    ref <- rk4_one_comp(tt, r$events, CL = 2, V = 20)
    a <- simulate_profile(model, par0, r, tt)$amount
    expect_lt(max(abs(a - ref)) / max(ref), 1e-6)
  }
})

test_that("closed form agrees with rxode2 when available", {
  skip_if_not_installed("rxode2")
  suppressMessages(library(rxode2))
  m <- rxode2({ d/dt(A) <- -k * A })
  r <- regimen(amount = 24, interval = 24, n = 4)
  tt <- seq(0, 96, by = 1)
  ev <- et(amt = 24, ii = 24, addl = 3, cmt = "A") |> et(tt)
  s <- as.data.frame(rxSolve(m, c(k = 0.1), ev, atol = 1e-12, rtol = 1e-12))
  a <- simulate_profile(model, par0, r, tt)$amount
  expect_lt(max(abs(a - s$A)) / max(a), 1e-8)
})

test_that("mass balance: AUC from dose accounting equals trapezoid AUC", {
  # infusions keep the profile continuous, so the trapezoid rule is accurate
  r <- regimen(amount = 50, interval = 12, n = 5, route = "iv_infusion", duration = 4)
  tt <- seq(0, 600, by = 0.05)
  p <- simulate_profile(model, par0, r, tt)
  auc_num <- sum(diff(tt) * (head(p$concentration, -1) + tail(p$concentration, -1)) / 2)
  expect_equal(auc_num, sum(r$events$amount) / par0[["CL"]], tolerance = 1e-5)
})

test_that("steady-state formulas match numerical integration over one interval", {
  D <- 24; tau <- 24
  r <- regimen(amount = D, interval = tau, n = 60)
  tt <- seq(59 * tau, 60 * tau, by = 0.001)
  p <- simulate_profile(model, par0, r, tt)
  dl <- dimensionless(model, par0, r)$regimen
  expect_equal(dl[["Cmax_ss"]], max(p$concentration), tolerance = 1e-6)
  expect_equal(dl[["Cmin_ss"]], min(p$concentration), tolerance = 1e-6)
  expect_equal(dl[["Cavg_ss"]], mean(p$concentration), tolerance = 1e-4)
  eff <- p$concentration / (par0[["EC50"]] + p$concentration)
  expect_equal(dl[["mean_effect"]], sum(diff(tt) * (head(eff, -1) + tail(eff, -1)) / 2) / tau, tolerance = 1e-6)
  tta <- sum(diff(tt) * (head(eff, -1) >= 0.5)) / tau
  expect_equal(dl[["time_above_threshold"]], tta, tolerance = 2e-3)
})

test_that("steady-state coordinates are stable at extremes", {
  for (a in c(1e-8, 1e-3, 1, 50, 700)) {
    z <- steady_state_bolus(CL = a, V = 1, EC50 = 1, D = 1, tau = 1)
    expect_true(all(is.finite(z)))
  }
  expect_equal(steady_state_bolus(CL = 1, V = 1, EC50 = 1, D = 0, tau = 1)[["mean_effect"]], 0)
})

test_that("Jensen: split dosing at equal dose rate never lowers the hill = 1 mean effect", {
  ph <- phase_diagram(n = 40, split = 2)
  expect_gte(min(ph$d_mean_effect), -1e-12)
  ph4 <- phase_diagram(n = 25, split = 4)
  expect_gte(min(ph4$d_mean_effect), -1e-12)
  expect_true(min(ph$d_time_above_threshold) < 0 && max(ph$d_time_above_threshold) > 0)
})

test_that("linear PK: equal dose rate gives equal mean concentration", {
  a <- regimen(amount = 24, interval = 24, n = 30)
  b <- regimen(amount = 12, interval = 12, n = 60)
  tt <- seq(18 * 24, 30 * 24, by = 0.01)
  ca <- mean(simulate_profile(model, par0, a, tt)$concentration)
  cb <- mean(simulate_profile(model, par0, b, tt)$concentration)
  expect_equal(ca, cb, tolerance = 2e-3)
})

test_that("unit invariance: h to day and mg to g rescaling", {
  r_h <- regimen(amount = 24, interval = 24, n = 3)
  p_h <- simulate_profile(model, par0, r_h, c(10, 40, 70))
  par_d <- c(CL = 48, V = 20, EC50 = 0.5e-3, hill = 1)
  r_d <- regimen(amount = 0.024, interval = 1, n = 3)
  p_d <- simulate_profile(model, par_d, r_d, c(10, 40, 70) / 24)
  expect_equal(p_h$concentration, p_d$concentration * 1000, tolerance = 1e-12)
  expect_equal(p_h$effect, p_d$effect, tolerance = 1e-12)
})

test_that("pre/post-dose semantics: a bolus is included at its own time", {
  r <- regimen(amount = 10, interval = 5, n = 2)
  p <- simulate_profile(model, par0, r, c(4.999999, 5, 5.000001))
  expect_gt(p$concentration[2], p$concentration[1] + 0.49)
})

test_that("C = 0 gives a zero stimulus and no NaN", {
  r <- regimen(amount = 10, route = "iv_bolus", start = 50)
  p <- simulate_profile(model, par0, r, c(0, 10, 49))
  expect_true(all(p$concentration == 0))
  expect_true(all(p$effect == 0))
})

test_that("invalid inputs are rejected", {
  expect_error(regimen(amount = -1), "positive")
  expect_error(regimen(amount = 1, n = 3), "interval")
  expect_error(regimen(amount = 1, route = "iv_infusion"), "duration")
  expect_error(regimen(amount = 1, route = "iv_bolus", duration = 1), "duration")
  expect_error(regimen(amount = 1, interval = 1, n = 2, route = "iv_infusion", duration = 2), "Overlapping")
  expect_error(regimen(amount = 1, route = "intramuscular"))
  expect_error(simulate_profile(model, par0, regimen(amount = 1, route = "oral"), 1), "not supported")
  expect_error(simulate_profile(model, c(CL = 2, V = 20, EC50 = 0.5), regimen(amount = 1), 1), "Missing")
  expect_error(simulate_profile(model, c(par0, foo = 1), regimen(amount = 1), 1), "Unknown")
  expect_error(simulate_profile(model, c(CL = -2, V = 20, EC50 = 0.5, hill = 1), regimen(amount = 1), 1), "valid range")
  expect_error(simulate_profile(model, c(CL = NA, V = 20, EC50 = 0.5, hill = 1), regimen(amount = 1), 1), "finite")
  expect_error(simulate_profile(model, par0, regimen(amount = 1), -1), "non-negative")
  expect_error(pkpd_model("three_compartment"), "Unsupported")
  expect_error(pkpd_model("one_compartment", "no_such_pd"), "Unsupported")
  expect_error(pkpd_model("one_compartment", toxicity = "x"), "Unsupported")
  expect_error(pkpd_model("two_compartment", "indirect_response"), "not implemented")
  expect_error(dimensionless(model, par0, regimen(amount = 1, route = "iv_infusion", duration = 1, interval = 2, n = 3)), "intravenous bolus")
})

test_that("regimen_set labels and validates", {
  a <- regimen(amount = 1, interval = 1, n = 2)
  b <- regimen(amount = 2, interval = 2, n = 2)
  s <- regimen_set(daily = a, b)
  expect_equal(names(s$regimens), c("daily", "regimen_2"))
  expect_error(regimen_set(a = a, a = b), "unique")
  expect_error(regimen_set(1), "pkpd_regimen")
})

test_that("extract_features reproduces known one-compartment values", {
  r <- regimen(amount = 100, route = "iv_bolus")
  tt <- seq(0, 240, by = 0.01)
  p <- simulate_profile(model, par0, r, tt)
  f <- extract_features(p, window = c(0, 240))
  expect_equal(f$auc, 100 / 2, tolerance = 1e-4)
  expect_equal(f$cmax, 5)
  f2 <- extract_features(p, window = c(0, 240), threshold = 0.5)
  expect_equal(f2$time_above * 240, log(10) / 0.1, tolerance = 1e-3)
})

test_that("available_models lists only implemented structures", {
  am <- available_models()
  expect_setequal(am$id, c("K01", "K02", "K03", "K04", "K05", "P01", "P02", "P03", "P04", "P05"))
})
