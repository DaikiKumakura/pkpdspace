# Independent reference: fixed-step RK4 for dA/dt = rate(t) - k * A, with bolus
# events added to the state. Written separately from the package code.
rk4_one_comp <- function(times, events, CL, V, h = 0.01) {
  k <- CL / V
  tmax <- max(times)
  ends <- events$time + ifelse(is.na(events$duration), 0, events$duration)
  grid <- sort(unique(c(seq(0, tmax, by = h), times, events$time, ends)))
  grid <- grid[grid <= tmax + 1e-12]
  inf <- events$route == "iv_infusion"
  bol <- events$route == "iv_bolus"
  rate_at <- function(t) {
    if (!any(inf)) return(0)
    sum(events$amount[inf] / events$duration[inf] *
          (t >= events$time[inf] - 1e-12 & t < events$time[inf] + events$duration[inf] - 1e-12))
  }
  A <- 0
  state <- numeric(length(grid))
  for (i in seq_along(grid)) {
    t <- grid[i]
    if (i > 1L) {
      dt <- t - grid[i - 1L]
      r <- rate_at(grid[i - 1L] + dt / 2)
      f <- function(a) r - k * a
      k1 <- f(A); k2 <- f(A + dt / 2 * k1); k3 <- f(A + dt / 2 * k2); k4 <- f(A + dt * k3)
      A <- A + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    }
    A <- A + sum(events$amount[bol & abs(events$time - t) < 1e-12])
    state[i] <- A
  }
  stats::approx(grid, state, xout = times)$y
}
