#!/usr/bin/env Rscript
# Stability of design-level summaries with the number of design points and across randomizations.
# For K01 x P01 (equal dose rate: daily vs twice daily) the summaries are the median change in mean effect, the median change in the
# fraction of time above an effect threshold, and the share of drugs for which twice-daily dosing has the higher time above threshold,
# at 2^10, 2^12 and 2^14 points with 5 random shifts (Sobol) or 5 seeds (pseudo-random).
# Usage: Rscript workflows/07_convergence.R --out validation/results/convergence.csv
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 2 && args[1] == "--out") args[2] else "validation/results/convergence.csv"
suppressMessages(pkgload::load_all(".", quiet = TRUE))
source("workflows/config/pilot.R")
T0 <- config$reference_time; Vref <- config$reference_volume; Dref <- config$reference_dose; Cref <- Dref / Vref
model <- pkpd_model("one_compartment", "direct_emax")
sp <- parameter_space(model, ranges = list(CL = Vref * config$ranges$k_T0 / T0, EC50 = Cref * config$ranges$EC50_Cref, hill = config$ranges$hill),
                      fixed = c(V = Vref, Emax = 1))
tot <- config$dose_rate * config$course_h
regs <- regimen_set(qd = regimen(amount = tot / 14, interval = 24, n = 14), bid = regimen(amount = tot / 28, interval = 12, n = 28))
times <- seq(0, config$course_h + 168, by = 1); win <- c(config$course_h - 168, config$course_h)
rows <- list()
for (method in c("sobol", "random")) for (lg in c(10, 12, 14)) for (rep in 1:5) {
  seed <- 1000L * rep + lg
  d <- sample_space(sp, n = 2^lg, method = method, seed = seed)
  res <- simulate_space(d, regs, times = times, window = win, chunk_size = 2048)
  cmp <- compare_regimens(res, metrics = c("mean_effect", "time_above"))
  p <- cmp$pairwise
  me <- p$difference[p$metric == "mean_effect" & p$comparable]; ta <- p$difference[p$metric == "time_above" & p$comparable]
  rows[[length(rows) + 1L]] <- data.frame(method = d$design_method[1], n = 2^lg, replicate = rep, seed = seed, n_comparable = length(me),
                                          median_d_mean_effect = median(me), median_d_time_above = median(ta), share_bid_higher_time_above = mean(ta > 1e-9),
                                          share_bid_lower_time_above = mean(ta < -1e-9), min_d_mean_effect = min(me))
  message(sprintf("%s n=2^%d rep %d done", d$design_method[1], lg, rep))
}
r <- do.call(rbind, rows)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(r, out, row.names = FALSE)
s <- aggregate(cbind(median_d_mean_effect, median_d_time_above, share_bid_higher_time_above) ~ method + n, r, function(v) c(mean = mean(v), sd = sd(v)))
print(s, digits = 4)
