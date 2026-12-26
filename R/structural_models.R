# structural_models.R -- data-generating models used by Modules II-VII.
#
# Three constructors return objects with the SAME interface:
#   model_struct()         Z = e_Z,  X = f_X(Z, e_X),  Y = f_Y(X, Z, e_Y)          (structural equations)
#   model_copula_struct()  (X,Z) joined by a copula with chosen marginals, Y = f_Y(X, Z, e_Y)
#   model_vine()           (X,Y,Z) from the D-vine X-Z-Y (pair-copula construction)
# Interface (v = F_Z(z) in (0,1); all integrals over Z are taken on the v scale):
#   Z, ratio(x, v) = c(F_X(x), v), fxz(x, v) = f_{X|Z}(x | q_Z(v)), fx, Fx, qx,
#   m(x, v) = E[Y | X=x, Z=q_Z(v)],  fy_xz(y, x, v),  Fy_xz(y, x, v),
#   M(x) -> status list (value, status, note),  mean_status,  sim_obs(n), sim_do(n),
#   x_range(), y_range(), implied_copula(n)

NL_CHOICES <- c("None" = "none", "Sine" = "sin", "Cosine" = "cos", "Tanh" = "tanh", "Logistic" = "logistic")

.basis <- function(type, freq) {
  switch(type,
    sin = function(t) sin(freq * t), cos = function(t) cos(freq * t),
    tanh = function(t) tanh(freq * t), logistic = function(t) plogis(freq * t),
    function(t) 0 * t)
}

# Essential range of amp * g(freq * t) over the closure of (lo, hi)
.basis_ess_range <- function(type, amp, freq, lo, hi) {
  if (type == "none" || amp == 0) return(c(0, 0))
  g <- .basis(type, freq)
  if (freq == 0) { v <- amp * g(0); return(c(v, v)) }
  if (type %in% c("sin", "cos")) {
    if (!is.finite(lo) || !is.finite(hi) || (hi - lo) >= 2 * pi / abs(freq)) return(c(-abs(amp), abs(amp)))
    return(range(amp * g(seq(lo, hi, length.out = 20001))))
  }
  range(amp * g(c(lo, hi)))
}

# ---- LaTeX builders for the structural equations -------------------------------------
.num <- function(v) format(signif(v, 3), trim = TRUE, scientific = FALSE)
.join_terms <- function(const, items) {
  out <- ""
  if (!is.null(const) && abs(const) > 0) out <- .num(const)
  for (it in items) {
    cf <- it[[1]]; ex <- it[[2]]
    if (abs(cf) < 1e-12) next
    sgn <- if (cf < 0) "-" else "+"
    mag <- if (abs(abs(cf) - 1) < 1e-12) "" else .num(abs(cf))
    out <- if (out == "") paste0(if (cf < 0) "-" else "", mag, ex) else paste(out, sgn, paste0(mag, ex))
  }
  if (out == "") "0" else out
}
.nl_latex <- function(type, freq, var) switch(type, sin = sprintf("\\sin(%s%s)", if (freq == 1) "" else .num(freq), var),
  cos = sprintf("\\cos(%s%s)", if (freq == 1) "" else .num(freq), var),
  tanh = sprintf("\\tanh(%s%s)", if (freq == 1) "" else .num(freq), var),
  logistic = sprintf("\\sigma(%s%s)", if (freq == 1) "" else .num(freq), var), "")
.eps_latex <- function(eq_eps, name) sprintf("%s\\sim %s", name, dist_tex(do.call(make_dist, list(eq_eps$family, eq_eps$par))))

# ---- structural equation for X ------------------------------------------------------------
x_eq_default <- function() list(a0 = 0, poly = c(0.8, 0, 0, 0, 0), nl_type = "none", nl_amp = 0, nl_freq = 1,
  kappa = 0, eps = list(family = "normal", par = list(mean = 0, sd = 1)), center = FALSE)

make_x_eq <- function(eq) {
  g <- .basis(eq$nl_type, eq$nl_freq)
  eps <- make_dist(eq$eps$family, eq$eps$par)
  shift <- if (isTRUE(eq$center) && !is.na(eps$mean)) eps$mean else 0
  a <- function(z) {
    out <- eq$a0 + 0 * z
    for (k in seq_along(eq$poly)) if (eq$poly[k] != 0) out <- out + eq$poly[k] * z^k
    out + eq$nl_amp * g(z)
  }
  s <- function(z) exp(eq$kappa * tanh(z))
  list(eq = eq, a = a, s = s, eps = eps, shift = shift,
    fx_z = function(x, z) eps$d((x - a(z)) / s(z) + shift) / s(z),
    Fx_z = function(x, z) eps$p((x - a(z)) / s(z) + shift),
    rx = function(n, z) a(z) + s(z) * (eps$r(n) - shift),
    latex = function() {
      items <- lapply(seq_along(eq$poly), function(k) list(eq$poly[k], if (k == 1) "Z" else sprintf("Z^{%d}", k)))
      if (eq$nl_type != "none" && eq$nl_amp != 0) items <- c(items, list(list(eq$nl_amp, .nl_latex(eq$nl_type, eq$nl_freq, "Z"))))
      noise <- if (eq$kappa != 0) sprintf("e^{%s\\tanh Z}\\,\\varepsilon_X", .num(eq$kappa)) else "\\varepsilon_X"
      sprintf("X=%s+%s", .join_terms(eq$a0, items), noise)
    })
}

# ---- structural equation for Y ---------------------------------------------------------------
y_eq_default <- function() list(a0 = 0, px = c(0.5, 0, 0), pz = c(0.7, 0, 0, 0, 0), cross = c(0, 0, 0),
  nlx = list(type = "none", amp = 0, freq = 1), nlz = list(type = "none", amp = 0, freq = 1),
  kx = 0, kz = 0, eps = list(family = "normal", par = list(mean = 0, sd = 0.5)), center = TRUE)

make_y_eq <- function(eq) {
  gx <- .basis(eq$nlx$type, eq$nlx$freq); gz <- .basis(eq$nlz$type, eq$nlz$freq)
  eps <- make_dist(eq$eps$family, eq$eps$par)
  shift <- if (isTRUE(eq$center) && !is.na(eps$mean)) eps$mean else 0
  mu_eps <- if (is.na(eps$mean)) NA_real_ else eps$mean - shift      # E[e_Y'] (0 when centred)
  a <- function(x, z) {
    out <- eq$a0 + 0 * x + 0 * z
    for (k in seq_along(eq$px)) if (eq$px[k] != 0) out <- out + eq$px[k] * x^k
    for (k in seq_along(eq$pz)) if (eq$pz[k] != 0) out <- out + eq$pz[k] * z^k
    out <- out + eq$cross[1] * x * z + eq$cross[2] * x * z^2 + eq$cross[3] * x^2 * z
    out + eq$nlx$amp * gx(x) + eq$nlz$amp * gz(z)
  }
  s <- function(x, z) exp(eq$kx * tanh(x) + eq$kz * tanh(z))
  # polynomial coefficients c0..c5 of z -> a(x,z) for fixed x (excluding the non-polynomial z term)
  zcoef <- function(x) {
    cf <- numeric(6)
    cf[1] <- eq$a0 + sum(eq$px * x^seq_along(eq$px)) + eq$nlx$amp * gx(x)
    cf[2:6] <- eq$pz
    cf[2] <- cf[2] + eq$cross[1] * x + eq$cross[3] * x^2
    cf[3] <- cf[3] + eq$cross[2] * x
    cf
  }
  zdeg <- function(x) { cf <- zcoef(x); nz <- which(abs(cf[-1]) > 1e-12); if (length(nz)) max(nz) else 0L }
  max_zdeg_all <- function() {
    d <- 0L
    nz <- which(eq$pz != 0); if (length(nz)) d <- max(d, max(nz))
    if (eq$cross[1] != 0 || eq$cross[3] != 0) d <- max(d, 1L)
    if (eq$cross[2] != 0) d <- max(d, 2L)
    d
  }
  list(eq = eq, a = a, s = s, eps = eps, shift = shift, mu_eps = mu_eps, zcoef = zcoef, zdeg = zdeg,
    max_zdeg_all = max_zdeg_all,
    m = function(x, z) a(x, z) + s(x, z) * mu_eps,
    fy_xz = function(y, x, z) eps$d((y - a(x, z)) / s(x, z) + shift) / s(x, z),
    Fy_xz = function(y, x, z) eps$p((y - a(x, z)) / s(x, z) + shift),
    ry = function(n, x, z) a(x, z) + s(x, z) * (eps$r(n) - shift),
    latex = function() {
      items <- c(
        lapply(seq_along(eq$px), function(k) list(eq$px[k], if (k == 1) "X" else sprintf("X^{%d}", k))),
        lapply(seq_along(eq$pz), function(k) list(eq$pz[k], if (k == 1) "Z" else sprintf("Z^{%d}", k))),
        list(list(eq$cross[1], "XZ"), list(eq$cross[2], "XZ^{2}"), list(eq$cross[3], "X^{2}Z")))
      if (eq$nlx$type != "none" && eq$nlx$amp != 0) items <- c(items, list(list(eq$nlx$amp, .nl_latex(eq$nlx$type, eq$nlx$freq, "X"))))
      if (eq$nlz$type != "none" && eq$nlz$amp != 0) items <- c(items, list(list(eq$nlz$amp, .nl_latex(eq$nlz$type, eq$nlz$freq, "Z"))))
      sc <- c(if (eq$kx != 0) sprintf("%s\\tanh X", .num(eq$kx)), if (eq$kz != 0) sprintf("%s\\tanh Z", .num(eq$kz)))
      noise <- if (length(sc)) sprintf("e^{%s}\\,\\varepsilon_Y", paste(sc, collapse = "+")) else "\\varepsilon_Y"
      sprintf("Y=%s+%s", .join_terms(eq$a0, items), noise)
    })
}

# ---- M(x) = ess sup_z |m(x,z)| for a structural Y equation -------------------------------------
M_struct <- function(Y, Z, x) {
  mu <- Y$mu_eps
  if (is.na(mu)) return(status_obj(NA_real_, "undefined", "e_Y has no finite mean, so m(x,z) and M(x) are undefined."))
  lo <- Z$support[1]; hi <- Z$support[2]
  eq <- Y$eq
  cf <- Y$zcoef(x); deg <- Y$zdeg(x)
  s_x <- exp(eq$kx * tanh(x))
  scale_z <- (eq$kz != 0) && abs(mu) > 1e-14
  nlz <- eq$nlz$type != "none" && eq$nlz$amp != 0
  mf <- function(z) Y$m(x, z)
  if (is.finite(lo) && is.finite(hi)) {
    if (!nlz && !scale_z) {
      cand <- c(lo, hi)
      if (deg >= 2) {
        d <- cf[2:6] * 1:5
        while (length(d) > 1 && abs(d[length(d)]) < 1e-14) d <- d[-length(d)]
        if (length(d) > 1) {
          r <- polyroot(d); r <- Re(r[abs(Im(r)) < 1e-9])
          cand <- c(cand, r[r > lo & r < hi])
        }
      }
      return(status_obj(max(abs(mf(cand))), "analytic",
        "Exact: maximum of |m(x,.)| over the compact support (endpoints and critical points)."))
    }
    zs <- seq(lo, hi, length.out = 40001)
    val <- abs(mf(zs)); i <- which.max(val)
    best <- val[i]
    if (i > 1 && i < length(zs)) {
      o <- optimize(function(z) -abs(mf(z)), c(zs[i - 1], zs[i + 1]))
      best <- max(best, -o$objective)
    }
    return(status_obj(best, "numerical", "Numerical maximum of |m(x,.)| over the closed compact support (grid + local refinement)."))
  }
  if (deg >= 1)
    return(status_obj(Inf, "infinite", sprintf("m(x,z) grows like |z|^%d on an unbounded support, so M(x) = +Inf: no finite sensitivity bound.", deg)))
  if (!nlz && !scale_z)
    return(status_obj(abs(cf[1] + s_x * mu), "analytic", "m(x,.) does not depend on z."))
  if (nlz && !scale_z) {
    rng <- .basis_ess_range(eq$nlz$type, eq$nlz$amp, eq$nlz$freq, lo, hi)
    K <- cf[1] + s_x * mu
    return(status_obj(max(abs(K + rng)), "analytic", "Exact supremum of a bounded transformation of z over the support."))
  }
  zs <- Z$q(seq(1e-7, 1 - 1e-7, length.out = 20001))
  status_obj(max(abs(mf(zs))), "numerical-approx",
    "Approximation (lower estimate) over the central 1-2e-7 probability mass; exact supremum not available in closed form.")
}

.mean_status_struct <- function(Y, Z) {
  if (is.na(Y$mu_eps)) return(list(ok = FALSE, reason = "e_Y has no finite mean (Cauchy or Student-t with df <= 1): m(x,z), mu(x), mu_obs(x) and contrasts are undefined."))
  k <- Y$max_zdeg_all()
  if (k >= 1 && !moment_exists(Z, k))
    return(list(ok = FALSE, reason = sprintf("E|Z|^%d is infinite for this Z distribution, so mu(x) = E[m(x,Z)] is undefined.", k)))
  list(ok = TRUE, reason = "")
}

# ---- shared pieces -----------------------------------------------------------------------------
.range_from_sim <- function(v, pad = 0.05) {
  r <- unname(as.numeric(quantile(v, c(0.005, 0.995), na.rm = TRUE))); d <- diff(r); if (d <= 0) d <- 1   # unnamed: named vectors are serialized as JSON objects
  c(r[1] - pad * d, r[2] + pad * d)
}

.finish_model <- function(mod) {
  # implied (X,Z) copula density on a regular (u,v) grid
  mod$implied_copula <- function(n = 41) {
    u <- seq(0.02, 0.98, length.out = n); v <- seq(0.02, 0.98, length.out = n)
    xs <- mod$qx(u)
    cm <- vapply(seq_along(xs), function(i) mod$ratio(xs[i], v), numeric(n))   # n (v) x n (u)
    list(u = u, v = v, c = t(cm))   # rows = u, cols = v
  }
  mod
}

# ---- structural model --------------------------------------------------------------------------
model_struct <- function(spec) {
  Z <- make_dist(spec$z$family, spec$z$par)
  X <- make_x_eq(spec$xz$x_eq); Y <- make_y_eq(spec$y$y_eq)
  qZ <- Z$q; g <- gl_rule(256)
  fx <- memo_scalar(function(x) vapply(x, function(xx) sum(g$w * X$fx_z(xx, qZ(g$x))), numeric(1)))
  Fx <- memo_scalar(function(x) vapply(x, function(xx) sum(g$w * X$Fx_z(xx, qZ(g$x))), numeric(1)))
  xs_cache <- NULL
  sim_obs <- function(n) { z <- Z$r(n); x <- X$rx(n, z); data.frame(X = x, Y = Y$ry(n, x, z), Z = z) }
  sim_do <- function(n) { z <- Z$r(n); x <- X$rx(n, Z$r(n)); data.frame(X = x, Y = Y$ry(n, x, z), Z = z) }
  rng_cache <- NULL
  sims <- function() { if (is.null(rng_cache)) rng_cache <<- with_seed(11, sim_obs(20000)); rng_cache }
  qx <- function(u) {
    if (is.null(xs_cache)) {
      r <- .range_from_sim(sims()$X, pad = 0.6)
      xg <- seq(r[1], r[2], length.out = 801)
      xs_cache <<- list(x = xg, F = Fx(xg))
    }
    approx(xs_cache$F, xs_cache$x, xout = u, ties = "ordered", rule = 2)$y
  }
  mod <- list(kind = "structural", Z = Z, X = X, Y = Y, spec = spec,
    label = "Structural equations", fx = fx, Fx = Fx, qx = qx,
    ratio = function(x, v) X$fx_z(x, qZ(v)) / fx(x),
    fxz = function(x, v) X$fx_z(x, qZ(v)),
    m = function(x, v) Y$m(x, qZ(v)),
    fy_xz = function(y, x, v) Y$fy_xz(y, x, qZ(v)),
    Fy_xz = function(y, x, v) Y$Fy_xz(y, x, qZ(v)),
    M = function(x) M_struct(Y, Z, x),
    mean_status = .mean_status_struct(Y, Z),
    sim_obs = sim_obs, sim_do = sim_do,
    x_range = function() .range_from_sim(sims()$X),
    y_range = function() .range_from_sim(sims()$Y),
    z_range = function() dist_range(Z),
    y_bounds = function() c(NA_real_, NA_real_),
    latex = function() c(sprintf("Z=\\varepsilon_Z,\\ %s", .eps_latex(spec$z, "\\varepsilon_Z")), X$latex(), Y$latex()))
  .finish_model(mod)
}

# ---- copula-first model: (X,Z) from marginals + copula, Y structural ----------------------------
model_copula_struct <- function(spec) {
  Z <- make_dist(spec$z$family, spec$z$par)
  Xm <- make_dist(spec$xz$x_marg$family, spec$xz$x_marg$par)
  cop <- cop_spec(spec$xz$cop$family, spec$xz$cop$par, spec$xz$cop$rotation)
  Y <- make_y_eq(spec$y$y_eq); qZ <- Z$q
  sim_obs <- function(n) { uv <- cop$sim(n); x <- Xm$q(uv[, 1]); z <- qZ(uv[, 2]); data.frame(X = x, Y = Y$ry(n, x, z), Z = z) }
  sim_do <- function(n) { uv <- cop$sim(n); x <- Xm$q(runif(n)); z <- qZ(uv[, 2]); data.frame(X = x, Y = Y$ry(n, x, z), Z = z) }
  rng_cache <- NULL
  sims <- function() { if (is.null(rng_cache)) rng_cache <<- with_seed(11, sim_obs(20000)); rng_cache }
  mod <- list(kind = "copula", Z = Z, Xm = Xm, cop = cop, Y = Y, spec = spec,
    label = "Copula for (X,Z) + structural Y", fx = Xm$d, Fx = Xm$p, qx = Xm$q,
    ratio = function(x, v) cop$pdf(Xm$p(x), v),
    fxz = function(x, v) cop$pdf(Xm$p(x), v) * Xm$d(x),
    m = function(x, v) Y$m(x, qZ(v)),
    fy_xz = function(y, x, v) Y$fy_xz(y, x, qZ(v)),
    Fy_xz = function(y, x, v) Y$Fy_xz(y, x, qZ(v)),
    M = function(x) M_struct(Y, Z, x),
    mean_status = .mean_status_struct(Y, Z),
    sim_obs = sim_obs, sim_do = sim_do,
    x_range = function() dist_range(Xm),
    y_range = function() .range_from_sim(sims()$Y),
    z_range = function() dist_range(Z),
    y_bounds = function() c(NA_real_, NA_real_),
    latex = function() c(sprintf("Z\\sim %s", dist_tex(Z)), sprintf("X\\sim %s,\\ \\text{copula}(X,Z)=\\text{%s}", dist_tex(Xm), cop$label), Y$latex()))
  .finish_model(mod)
}

# ---- D-vine model: Y | X,Z from the pair-copula construction ---------------------------------------
model_vine <- function(spec) {
  Z <- make_dist(spec$z$family, spec$z$par)
  Xm <- make_dist(spec$xz$x_marg$family, spec$xz$x_marg$par)
  Ym <- make_dist(spec$y$y_marg$family, spec$y$y_marg$par)
  cxz <- cop_spec(spec$xz$cop$family, spec$xz$cop$par, spec$xz$cop$rotation)
  cyz <- cop_spec(spec$y$cyz$family, spec$y$cyz$par, spec$y$cyz$rotation)
  cxy <- cop_spec(spec$y$cxy$family, spec$y$cxy$par, spec$y$cxy$rotation)
  slope <- spec$y$slope %||% 0
  V <- vine3(Xm, Ym, Z, cxz, cyz, cxy, slope)
  qZ <- Z$q; pf <- V$pfun
  parts_xy <- function(y, x, v) {
    ux <- Xm$p(x); uy <- Ym$p(y)
    n <- max(length(ux), length(uy), length(v)); ux <- rep_len(ux, n); uy <- rep_len(uy, n); v <- rep_len(v, n)
    list(ux = ux, uy = uy, v = v, a = cxz$dCdv(ux, v), b = cyz$dCdv(uy, v))
  }
  Fy_xz <- function(y, x, v) { P <- parts_xy(y, x, v); cxy$dCdu(P$a, P$b, p1 = pf(P$v)) }
  fy_xz <- function(y, x, v) { P <- parts_xy(y, x, v); cxy$pdf(P$a, P$b, p1 = pf(P$v)) * cyz$pdf(P$uy, P$v) * Ym$d(y) }
  # Gauss-Legendre in t with the smoothstep map s = t^2(3-2t): clusters nodes at the endpoints where copula densities are steep
  gN <- local({ g <- gl_rule(128); t <- g$x; list(x = t^2 * (3 - 2 * t), w = g$w * 6 * t * (1 - t)) })
  m <- function(x, v) {
    n <- max(length(x), length(v)); x <- rep_len(x, n); v <- rep_len(v, n)
    a <- cxz$dCdv(Xm$p(x), v); N <- length(gN$x)
    s <- rep(gN$x, each = n); vf <- rep(v, times = N); af <- rep(a, times = N); p1 <- rep(pf(v), times = N)
    val <- Ym$q(s) * cxy$pdf(af, cyz$dCdv(s, vf), p1 = p1) * cyz$pdf(s, vf)
    as.vector(matrix(val, n, N) %*% gN$w)
  }
  M <- function(x) {
    lo <- Z$support[1]; hi <- Z$support[2]; compact <- is.finite(lo) && is.finite(hi)
    v <- if (compact) seq(0, 1, length.out = 4001)[-c(1, 4001)] else seq(1e-6, 1 - 1e-6, length.out = 4001)
    val <- max(abs(m(x, v)))
    if (!is.finite(val)) return(status_obj(NA_real_, "undefined", "m(x,z) is not finite for this vine specification."))
    if (compact) status_obj(val, "numerical", "Numerical maximum of |m(x,.)| over the support of Z (D-vine, quadrature in y).")
    else status_obj(val, "numerical-approx", "Approximation (lower estimate): supremum over the central 1-2e-6 probability mass of Z.")
  }
  sim_obs <- function(n) V$sim(n)
  sim_do <- function(n) {
    uz <- runif(n); ux <- runif(n); w <- runif(n)
    a <- cxz$dCdv(ux, uz); b <- cxy$inv_dCdu(a, w, p1 = pf(uz)); uy <- cyz$inv_dCdv(uz, b)
    data.frame(X = Xm$q(ux), Y = Ym$q(uy), Z = qZ(uz))
  }
  mean_ok <- !is.na(Ym$mean)
  mod <- list(kind = "vine", Z = Z, Xm = Xm, Ym = Ym, cxz = cxz, cyz = cyz, cxy = cxy, slope = slope, V = V, spec = spec,
    label = "D-vine (X-Z-Y)", fx = Xm$d, Fx = Xm$p, qx = Xm$q,
    ratio = function(x, v) cxz$pdf(Xm$p(x), v),
    fxz = function(x, v) cxz$pdf(Xm$p(x), v) * Xm$d(x),
    m = m, fy_xz = fy_xz, Fy_xz = Fy_xz, M = M,
    mean_status = list(ok = mean_ok, reason = if (mean_ok) "" else "Y marginal has no finite mean."),
    sim_obs = sim_obs, sim_do = sim_do,
    x_range = function() dist_range(Xm), y_range = function() dist_range(Ym), z_range = function() dist_range(Z),
    y_bounds = function() Ym$support,
    latex = function() c(sprintf("(X,Y,Z)\\ \\text{from the D-vine }X\\!-\\!Z\\!-\\!Y"),
      sprintf("C_{XZ}:\\ \\text{%s},\\ C_{YZ}:\\ \\text{%s},\\ C_{XY|Z}:\\ \\text{%s}%s", cxz$label, cyz$label, cxy$label,
              if (isTRUE(all.equal(slope, 0))) "\\ \\text{(simplifying assumption)}" else "\\ \\text{(parameter varies with }z)")))
  .finish_model(mod)
}

build_model <- function(spec) {
  if (identical(spec$y$mode, "vine")) return(model_vine(spec))
  if (identical(spec$xz$mode, "copula")) return(model_copula_struct(spec))
  model_struct(spec)
}

# ---- reference specifications (dissertation examples) ------------------------------------------------
default_model_spec <- function() list(
  z = list(family = "normal", par = list(mean = 0, sd = 1)),
  xz = list(mode = "struct", x_eq = x_eq_default()),
  y = list(mode = "struct", y_eq = y_eq_default()))

# Example 4.1.1: FGM(beta) for (X,Z) with U(0,1) margins; Y = 0.6 X + Z - 0.4 + e, e ~ U(-eta, eta)
fgm_running_spec <- function(beta = 0.5, eta = 0.2) {
  ye <- y_eq_default(); ye$a0 <- -0.4; ye$px <- c(0.6, 0, 0); ye$pz <- c(1, 0, 0, 0, 0)
  ye$eps <- list(family = "uniform", par = list(min = -eta, max = eta)); ye$center <- FALSE
  list(z = list(family = "uniform", par = list(min = 0, max = 1)),
       xz = list(mode = "copula", x_marg = list(family = "uniform", par = list(min = 0, max = 1)),
                 cop = list(family = "fgm", par = beta, rotation = 0)),
       y = list(mode = "struct", y_eq = ye))
}

# Example 4.1.2: observationally equivalent family, Y = 0.6 X + F_{Z|X}(Z|X) - 0.4 + e
fgm_equivalent_spec <- function(beta = 0.5, eta = 0.2) {
  sp <- fgm_running_spec(beta, eta); ye <- sp$y$y_eq
  ye$pz <- c(1 + beta, -beta, 0, 0, 0); ye$cross <- c(-2 * beta, 2 * beta, 0)
  sp$y$y_eq <- ye; sp
}

# Example 3.3.1: all margins U(0,1), all three pair copulas FGM
trivariate_fgm_spec <- function(alpha = 0.5, beta = 0.5, eta = 0.5) {
  u01 <- list(family = "uniform", par = list(min = 0, max = 1))
  list(z = u01, xz = list(mode = "copula", x_marg = u01, cop = list(family = "fgm", par = beta, rotation = 0)),
       y = list(mode = "vine", y_marg = u01, cyz = list(family = "fgm", par = eta, rotation = 0),
                cxy = list(family = "fgm", par = alpha, rotation = 0), slope = 0))
}

# Example 4.1.6(b): Z ~ N(0,1), X | Z ~ N(Z,1), Y = X + Z + e  (no finite M)
unbounded_m_spec <- function(eta = 0.2) {
  xe <- x_eq_default(); xe$poly <- c(1, 0, 0, 0, 0)
  ye <- y_eq_default(); ye$px <- c(1, 0, 0); ye$pz <- c(1, 0, 0, 0, 0)
  ye$eps <- list(family = "uniform", par = list(min = -eta, max = eta))
  list(z = list(family = "normal", par = list(mean = 0, sd = 1)),
       xz = list(mode = "struct", x_eq = xe), y = list(mode = "struct", y_eq = ye))
}
