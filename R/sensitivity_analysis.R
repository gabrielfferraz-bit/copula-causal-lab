# sensitivity_analysis.R -- Chapter 4: copula-ratio sensitivity analysis.
#   h_x(z)  = c(F_X(x), F_Z(z)) - 1
#   delta(x) = E|h_x(Z)| = int |f_{Z|X}(z|x) - f_Z(z)| dz = 2 TV(F_{Z|X=x}, F_Z)  in [0, 2]
#   M(x)     = ess sup_z |m(x,z)|
#   B(x)     = mu_obs(x) - mu(x) = E[m(x,Z) h_x(Z)],     |B(x)| <= M(x) delta(x)   (Holder, L1-Linf)
#   Delta_crit(x) = |mu_obs(x)| / M(x)

h_fun <- function(mod, x) function(v) mod$ratio(x, v) - 1

delta_x <- function(mod, x) {
  r <- int01_abs(h_fun(mod, x))
  if (!is.finite(r$value)) return(status_obj(NA_real_, "numerical-failure", paste("Integration failed:", r$method)))
  status_obj(r$value, if (isTRUE(r$ok)) "numerical" else "numerical-approx",
             "delta(x) = E|h_x(Z)| by quadrature split at the sign changes of h_x.")
}

bias_x <- function(mod, x) {
  if (!isTRUE(mod$mean_status$ok)) return(.undefined(mod))
  .num_status(int01(function(v) mod$m(x, v) * (mod$ratio(x, v) - 1)), "B(x) = E[m(x,Z) h_x(Z)] by quadrature;")
}

# Definition 4.1.4: defined only when mu_obs(x) != 0 and 0 < M(x) < Inf; then Delta_crit lies in (0, 1] (Prop. 4.1.4)
delta_crit_val <- function(mu_obs, M) {
  if (is.na(mu_obs) || is.na(M) || !is.finite(M) || M <= 0 || abs(mu_obs) < 1e-14) return(NA_real_)
  abs(mu_obs) / M
}

# Interpretation of delta versus the critical threshold (Corollary 4.1.1 / Theorem 4.1.2)
sign_verdict <- function(delta, dcrit, mu = NA_real_, mu_obs = NA_real_, tol = 1e-10) {
  if (is.na(delta) || is.na(dcrit))
    return(list(code = "undetermined", headline = "No critical threshold is available.",
      detail = "A finite, positive M(x) and a defined mu_obs(x) are needed to compare delta(x) with the critical threshold."))
  actual <- ""
  if (!is.na(mu) && !is.na(mu_obs)) {
    rev <- mu * mu_obs < 0
    actual <- if (rev) sprintf(" In this fully specified model the sign DOES reverse (mu = %s, mu_obs = %s).", fmt_num(mu), fmt_num(mu_obs))
              else sprintf(" In this fully specified model the sign does NOT reverse (mu = %s, mu_obs = %s).", fmt_num(mu), fmt_num(mu_obs))
  }
  if (delta < dcrit - tol)
    return(list(code = "preserved", headline = "Sign preserved (guaranteed)",
      detail = paste0("delta(x) < \u0394_crit(x): the interval [mu_obs - M\u03b4, mu_obs + M\u03b4] excludes zero, so mu(x) and mu_obs(x) must have the same sign (sufficient condition).", actual)))
  if (abs(delta - dcrit) <= tol)
    return(list(code = "boundary", headline = "Boundary case",
      detail = paste0("delta(x) = \u0394_crit(x): the sensitivity interval touches zero. A sign reversal would still require delta(x) > \u0394_crit(x).", actual)))
  list(code = "not_guaranteed", headline = "Sign preservation not guaranteed",
    detail = paste0("delta(x) > \u0394_crit(x): zero lies inside the sensitivity interval, so the bound alone cannot exclude a sign change. Exceeding the threshold is necessary for a reversal but not sufficient.", actual))
}

# Everything for one x (fully specified model)
sens_at <- function(mod, x) {
  M <- mod$M(x)
  d <- delta_x(mod, x)
  mu <- mean_do(mod, x); mu_obs <- mean_obs(mod, x); B <- bias_x(mod, x)
  Mval <- M$value; dv <- d$value
  bound <- if (is.na(Mval) || is.na(dv)) NA_real_ else if (is.infinite(Mval)) Inf else Mval * dv
  lower <- if (is.na(bound) || is.na(mu_obs$value)) NA_real_ else mu_obs$value - bound
  upper <- if (is.na(bound) || is.na(mu_obs$value)) NA_real_ else mu_obs$value + bound
  dc <- delta_crit_val(mu_obs$value, Mval)
  list(x = x, mu = mu, mu_obs = mu_obs, B = B, delta = d, M = M, bound = bound, lower = lower, upper = upper,
       delta_crit = dc,
       contains_mu = if (is.na(lower) || is.na(mu$value)) NA else (mu$value >= lower - 1e-9 && mu$value <= upper + 1e-9),
       tightness = if (is.na(bound) || is.infinite(bound) || bound == 0 || is.na(B$value)) NA_real_ else abs(B$value) / bound,
       verdict = sign_verdict(dv, dc, mu$value, mu_obs$value))
}

# Curves over x (fully specified model): delta(x), M(x), mu, mu_obs, B, interval, Delta_crit
sens_curves <- function(mod, xs) {
  rows <- lapply(xs, function(x) {
    s <- sens_at(mod, x)
    data.frame(x = x, mu = s$mu$value, mu_obs = s$mu_obs$value, B = s$B$value, delta = s$delta$value,
               M = s$M$value, lower = s$lower, upper = s$upper, delta_crit = s$delta_crit)
  })
  do.call(rbind, rows)
}

# Hypothetical (user-supplied) sensitivity parameters: only mu_obs, M and an assumed delta are used
hypothetical_interval <- function(mu_obs, M, delta) {
  bound <- if (is.na(M) || is.na(delta)) NA_real_ else if (is.infinite(M)) Inf else M * delta
  dc <- delta_crit_val(mu_obs, M)
  list(lower = mu_obs - bound, upper = mu_obs + bound, bound = bound, delta_crit = dc,
       verdict = sign_verdict(delta, dc))
}

# Worst-case interval (Remark 4.1.3): delta <= 2 and M <= max(|ymin|,|ymax|) give |B| <= 2 max(|ymin|,|ymax|)
worst_case_interval <- function(mu_obs, ymin, ymax) {
  Mb <- max(abs(ymin), abs(ymax)); c(lower = mu_obs - 2 * Mb, upper = mu_obs + 2 * Mb)
}

# Support-based threshold (Remark 4.1.2): M(x) <= max(|ymin|, |ymax|) for outcomes with bounded support
support_delta_crit <- function(mu_obs, ymin, ymax) {
  Mb <- max(abs(ymin), abs(ymax))
  if (is.na(Mb) || Mb <= 0 || is.na(mu_obs)) return(NA_real_)
  abs(mu_obs) / Mb
}
