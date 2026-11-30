test_that("surrogates recover a smooth function and flag out-of-domain inputs", {
  set.seed(2); n <- 600
  th <- data.frame(CL = exp(runif(n, -1, 1)), V = exp(runif(n, -1, 1)), F = runif(n, 0.1, 0.9))
  y <- log(th$F / th$CL) + 0.1 * log(th$V)^2
  s1 <- fit_surrogate(th, y, "linear", seed = 1)
  expect_lt(sqrt(mean((predict(s1, th)$fit - y)^2)), 0.05)
  new <- th[1:3, ]; new$CL[2] <- 1e3
  p <- predict(s1, new)
  expect_equal(p$in_domain, c(TRUE, FALSE, TRUE)); expect_true(is.na(p$fit[2]))
  expect_true(nzchar(s1$train_hash)); expect_equal(s1$seed, 1)
  skip_if_not_installed("xgboost")
  s2 <- fit_surrogate(th, y, "boost", seed = 1, nrounds = 100)
  expect_lt(sqrt(mean((predict(s2, th)$fit - y)^2)), 0.1)
})

test_that("surrogate fits are reproducible from the seed", {
  set.seed(3); th <- data.frame(a = exp(runif(200)), b = exp(runif(200))); y <- log(th$a) - log(th$b)
  expect_equal(fit_surrogate(th, y, "linear", seed = 5)$train_hash, fit_surrogate(th, y, "linear", seed = 5)$train_hash)
})

test_that("empirical prior: shrinkage stays positive definite and recovers correlation", {
  set.seed(4); d <- data.frame(a = rnorm(200)); d$b <- 0.8 * d$a + rnorm(200, 0, 0.6)
  p <- fit_empirical_prior(d, c("a", "b"), shrink = 0)
  expect_gt(stats::cov2cor(p$cov)[1, 2], 0.7)
  q <- fit_empirical_prior(d[1:8, ], c("a", "b"), "lw"); expect_true(all(eigen(q$cov)$values > 0))
  expect_error(fit_empirical_prior(d[1:3, ], c("a", "b")), "At least 5")
  e <- evaluate_empirical_prior(d, c("a", "b"), reps = 2)
  expect_gt(e$mean_lpd[e$estimator == "sample_covariance"], e$mean_lpd[e$estimator == "independent_normals"])
})
