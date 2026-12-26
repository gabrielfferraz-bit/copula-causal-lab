# causal_interventions.R -- observational vs interventional regimes (Chapters 1 and 3).
# Observational:   f(x,y,z)    = f(y|x,z) f(x|z) f(z)
# Interventional:  f^{X|}(x,y,z) = f(y|x,z) f(x)  f(z) = f(x,y,z) / c_XZ(F_X(x), F_Z(z))   (Justus 2024, Thm 5.2.1)
# All averages over Z are taken on the probability scale v = F_Z(z).

.undefined <- function(mod) status_obj(NA_real_, "undefined", mod$mean_status$reason)

.num_status <- function(r, note) {
  if (!is.finite(r$value)) return(status_obj(NA_real_, "numerical-failure", paste("Integration failed:", r$method)))
  status_obj(r$value, if (isTRUE(r$ok)) "numerical" else "numerical-approx", paste(note, r$method))
}

# mu(x) = E^{X|}[Y | X = x] = int m(x,z) f_Z(z) dz
mean_do <- function(mod, x) {
  if (!isTRUE(mod$mean_status$ok)) return(.undefined(mod))
  .num_status(int01(function(v) mod$m(x, v)), "mu(x) = E[m(x,Z)] by quadrature over F_Z;")
}

# mu_obs(x) = E[Y | X = x] = int m(x,z) f_{Z|X}(z|x) dz,  f_{Z|X}(z|x) = c(F_X(x),F_Z(z)) f_Z(z)
mean_obs <- function(mod, x) {
  if (!isTRUE(mod$mean_status$ok)) return(.undefined(mod))
  .num_status(int01(function(v) mod$m(x, v) * mod$ratio(x, v)), "mu_obs(x) = E[m(x,Z) c(F_X(x),F_Z(Z))] by quadrature;")
}

mean_curve <- function(mod, xs, which = c("do", "obs")) {
  which <- match.arg(which)
  f <- if (which == "do") mean_do else mean_obs
  vapply(xs, function(x) f(mod, x)$value, numeric(1))
}

# Pairwise interventional contrast ATE(x1,x2) = mu(x1) - mu(x2)
ate <- function(mod, x1, x2) {
  a <- mean_do(mod, x1); b <- mean_do(mod, x2)
  if (is.na(a$value) || is.na(b$value)) return(status_obj(NA_real_, "undefined", if (!isTRUE(mod$mean_status$ok)) mod$mean_status$reason else "mu(x) could not be evaluated."))
  status_obj(a$value - b$value, "numerical", "Difference of two interventional means (pairwise contrast for continuous treatment levels).")
}

# numerical derivative d mu / dx (clearly a finite-difference approximation)
mean_slope <- function(mod, xs, which = c("do", "obs"), h = NULL) {
  which <- match.arg(which)
  f <- if (which == "do") mean_do else mean_obs
  vapply(xs, function(x) {
    hh <- h %||% (1e-4 * max(1, abs(x)))
    (f(mod, x + hh)$value - f(mod, x - hh)$value) / (2 * hh)
  }, numeric(1))
}

# conditional density / CDF of Y given X = x under either regime
cond_y <- function(mod, x, ys, regime = c("do", "obs"), what = c("pdf", "cdf"), N = 300) {
  regime <- match.arg(regime); what <- match.arg(what)
  if (length(ys) == 1L) {      # a single y: adaptive quadrature (robust to step-like integrands)
    f <- function(v) {
      w <- if (regime == "obs") mod$ratio(x, v) else 1
      (if (what == "pdf") mod$fy_xz(ys, x, v) else mod$Fy_xz(ys, x, v)) * w
    }
    return(int01(f)$value)
  }
  g <- gl_rule(N); n <- length(ys)
  w <- if (regime == "obs") mod$ratio(x, g$x) else rep(1, N)
  Ym <- matrix(ys, n, N); Vm <- matrix(g$x, n, N, byrow = TRUE)
  val <- if (what == "pdf") mod$fy_xz(Ym, x, Vm) else mod$Fy_xz(Ym, x, Vm)
  val <- matrix(as.vector(val), n, N)
  as.vector(val %*% (g$w * w))
}

# joint density of (X,Z) on a grid, rows = x, cols = z
joint_xz <- function(mod, xs, zs, regime = c("obs", "do")) {
  regime <- match.arg(regime)
  vs <- mod$Z$p(zs)
  G <- expand.grid(i = seq_along(xs), j = seq_along(zs))
  fz <- mod$Z$d(zs[G$j])
  val <- if (regime == "obs") mod$fxz(xs[G$i], vs[G$j]) * fz else mod$fx(xs[G$i]) * fz
  matrix(val, length(xs), length(zs))
}

# joint density of (X,Y) on a grid, rows = x, cols = y
joint_xy <- function(mod, xs, ys, regime = c("obs", "do"), N = 120) {
  regime <- match.arg(regime)
  out <- vapply(xs, function(x) cond_y(mod, x, ys, regime, "pdf", N) * mod$fx(x), numeric(length(ys)))
  t(matrix(out, length(ys), length(xs)))
}

# marginal density of Y under a regime: int f(y | q_X(u)) du  (obs weights by c)
marginal_y <- function(mod, ys, regime = c("obs", "do"), Nu = 48, N = 100) {
  regime <- match.arg(regime)
  g <- gl_rule(Nu); xs <- mod$qx(g$x)
  rows <- vapply(seq_along(xs), function(i) cond_y(mod, xs[i], ys, regime, "pdf", N), numeric(length(ys)))
  as.vector(matrix(rows, length(ys), Nu) %*% g$w)
}

# Check of the representation f^{X|}(y|x) = int f(x,y,z)/c(F_X,F_Z) dz / f_X(x)
copula_representation_check <- function(mod, x, y) {
  direct <- cond_y(mod, x, y, "do", "pdf")
  via <- int01(function(v) mod$fy_xz(y, x, v) * mod$fxz(x, v) / mod$ratio(x, v))$value / mod$fx(x)
  c(direct = direct, representation = via)
}

# mass of the interventional joint density: int f^{X|}(x,y,z) = 1 by construction
