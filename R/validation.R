# validation.R -- numerical validation of the mathematical engine.
# run_validation("fast") takes a few seconds; "full" adds Monte Carlo comparisons.
# Returns a data.frame(id, group, check, value, tolerance, pass, note).

.cop_configs <- function() {
  L <- list(list("indep", NULL, 0), list("fgm", 0.9, 0), list("fgm", -0.9, 0),
            list("gaussian", 0.8, 0), list("gaussian", -0.6, 0), list("t", c(0.5, 3), 0), list("t", c(-0.7, 8), 0),
            list("frank", 6, 0), list("frank", -4, 0))
  for (rot in c(0, 90, 180, 270))
    L <- c(L, list(list("clayton", 2.5, rot), list("gumbel", 2.5, rot), list("joe", 3, rot)))
  c(L, list(list("clayton", 8, 0), list("gumbel", 6, 0)))
}

# Closed forms of Chapter 3 / Example 3.3.1 (trivariate FGM, derived symbolically and checked against (3.18))
fgm3_closed <- function(alpha, beta, eta, x, y = NULL) {
  mu <- 0.5 - alpha * (1 - 2 * x) * (15 - eta^2) / 90
  B <- -beta * eta * (1 - 2 * x) / 18 + alpha * beta^2 * (25 - 3 * eta^2) / 225 * x * (1 - x) * (1 - 2 * x)
  out <- list(mu = mu, B = B, mu_obs = mu + B)
  if (!is.null(y)) out$F_do <- y + alpha * (1 - 2 * x) * y * (1 - y) * (1 - eta^2 / 3 * y * (1 - y)) -
    2 * alpha * beta * eta / 3 * x * (1 - x) * y * (1 - y) * (1 - 2 * y)
  out
}

# Closed forms of Example 3.3.2 / 3.3.4 (Gaussian pair copulas, uniform margins)
gauss3_closed <- function(r_xz, r_yz, r_xy_z, x) {
  rho_xy <- r_xy_z * sqrt((1 - r_xz^2) * (1 - r_yz^2)) + r_xz * r_yz
  bx <- r_xy_z * sqrt((1 - r_yz^2) / (1 - r_xz^2))
  bz <- r_yz - r_xz * r_xy_z * sqrt((1 - r_yz^2) / (1 - r_xz^2))
  s2 <- 1 - bx * rho_xy - bz * r_yz
  list(mu = pnorm(bx * qnorm(x) / sqrt(1 + s2 + bz^2)), mu_obs = pnorm(rho_xy * qnorm(x) / sqrt(2 - rho_xy^2)))
}

# analytic benchmarks of the FGM running example (Example 4.1.1)
fgm_bench <- function(x, beta) {
  mu <- 0.6 * x + 0.1; mu_obs <- mu - beta * (1 - 2 * x) / 6; M <- 0.6 * x + 0.6
  list(mu = mu, mu_obs = mu_obs, M = M, delta = abs(beta * (1 - 2 * x)) / 2, B = -beta * (1 - 2 * x) / 6,
       delta_crit = abs(mu_obs) / M)
}

run_validation <- function(level = c("fast", "full")) {
  level <- match.arg(level)
  rows <- list()
  add <- function(id, group, desc, pass, value = NA_real_, tol = NA_real_, note = "") {
    rows[[length(rows) + 1L]] <<- data.frame(id = id, group = group, check = desc, value = as.numeric(value),
      tolerance = as.numeric(tol), pass = isTRUE(pass), note = note, stringsAsFactors = FALSE)
  }
  eq <- function(id, group, desc, err, tol, note = "") {
    ok <- length(err) > 0 && all(is.finite(err)) && max(abs(err)) <= tol
    add(id, group, desc, ok, if (length(err)) suppressWarnings(max(abs(err))) else NA, tol, note)
  }
  safe <- function(expr, default = NA_real_) tryCatch(expr, error = function(e) default)
  g <- seq(0.02, 0.98, length.out = 25)
  G <- expand.grid(u = g, v = g)

  ## ---- A. copula engine -----------------------------------------------------------
  ind <- cop_spec("indep")
  eq("A1", "Copula engine", "Independence copula: C = uv, c = 1, dC/du = v, dC/dv = u",
     c(abs(ind$cdf(G$u, G$v) - G$u * G$v), abs(ind$pdf(G$u, G$v) - 1), abs(ind$dCdu(G$u, G$v) - G$v), abs(ind$dCdv(G$u, G$v) - G$u)), 1e-12)
  cfg <- .cop_configs()
  cops <- lapply(cfg, function(z) cop_spec(z[[1]], z[[2]], z[[3]]))
  nm <- vapply(cops, function(cc) paste0(cc$label, " [", paste(round(cc$par, 2), collapse = ","), "]"), "")
  minpdf <- vapply(cops, function(cc) min(cc$pdf(G$u, G$v)), numeric(1))
  add("A2", "Copula engine", "All copula densities are non-negative and finite on (0,1)^2 (families x rotations)",
      all(is.finite(minpdf)) && min(minpdf) >= -1e-12, min(minpdf), 0, note = sprintf("%d configurations", length(cops)))
  err_int <- vapply(cops, function(cc) {
    max(vapply(c(0.1, 0.35, 0.5, 0.8), function(a) {
      e1 <- abs(stats::integrate(function(t) cc$pdf(a, t), 0, 1, rel.tol = 1e-9, subdivisions = 400)$value - 1)
      e2 <- abs(stats::integrate(function(t) cc$pdf(t, a), 0, 1, rel.tol = 1e-9, subdivisions = 400)$value - 1)
      max(e1, e2)
    }, numeric(1)))
  }, numeric(1))
  eq("A3", "Copula engine", "Copula densities have uniform marginals: int c(u,v) dv = int c(u,v) du = 1", err_int, 1e-5,
     note = paste("worst:", nm[which.max(err_int)]))
  fr <- vapply(cops, function(cc) {
    C <- cc$cdf(G$u, G$v)
    max(max(pmax(G$u + G$v - 1, 0) - C), max(C - pmin(G$u, G$v)), max(abs(cc$cdf(g, rep(1 - 1e-13, length(g))) - g)),
        max(abs(cc$cdf(g, rep(1e-13, length(g))))))
  }, numeric(1))
  eq("A4", "Copula engine", "CDFs respect Frechet-Hoeffding bounds and the boundary conditions C(u,1)=u, C(u,0)=0", pmax(fr, 0), 2e-4,
     note = "t-copula CDF is a deterministic quadrature")
  mono <- vapply(cops, function(cc) {
    vv <- seq(0.01, 0.99, length.out = 60)
    h <- vapply(g, function(a) cc$dCdu(rep(a, 60), vv), numeric(60))
    h2 <- vapply(g, function(a) cc$dCdv(vv, rep(a, 60)), numeric(60))
    min(c(diff(h), diff(h2), h, h2, 1 - h, 1 - h2))
  }, numeric(1))
  add("A5", "Copula engine", "Conditional CDFs (h-functions) are nondecreasing and lie in [0,1]", min(mono) >= -1e-9, min(mono), 0)
  inv <- vapply(cops, function(cc) {
    uu <- c(0.1, 0.4, 0.7, 0.9); vv <- c(0.2, 0.5, 0.8, 0.95)
    max(abs(cc$inv_dCdu(uu, cc$dCdu(uu, vv)) - vv), abs(cc$inv_dCdv(vv, cc$dCdv(uu, vv)) - uu))
  }, numeric(1))
  eq("A6", "Copula engine", "Inverse conditional distributions invert the h-functions", inv, 1e-7)
  if (requireNamespace("copula", quietly = TRUE) && requireNamespace("VineCopula", quietly = TRUE)) {
    set.seed(3); u <- runif(300, 0.02, 0.98); v <- runif(300, 0.02, 0.98)
    ref <- list(
      list(cop_spec("gaussian", 0.6), 1, 0.6, 0), list(cop_spec("gaussian", -0.8), 1, -0.8, 0),
      list(cop_spec("t", c(0.5, 4)), 2, 0.5, 4), list(cop_spec("clayton", 2), 3, 2, 0),
      list(cop_spec("gumbel", 2), 4, 2, 0), list(cop_spec("frank", 5), 5, 5, 0), list(cop_spec("frank", -3), 5, -3, 0),
      list(cop_spec("joe", 2.5), 6, 2.5, 0), list(cop_spec("clayton", 2, 180), 13, 2, 0),
      list(cop_spec("gumbel", 2, 180), 14, 2, 0), list(cop_spec("joe", 2.5, 90), 26, -2.5, 0),
      list(cop_spec("clayton", 3, 270), 33, -3, 0), list(cop_spec("gumbel", 2, 90), 24, -2, 0))
    e <- vapply(ref, function(r) {
      cc <- r[[1]]
      max(max(abs(cc$pdf(u, v) / VineCopula::BiCopPDF(u, v, r[[2]], r[[3]], r[[4]]) - 1)),
          max(abs(cc$dCdu(u, v) - VineCopula::BiCopHfunc1(u, v, r[[2]], r[[3]], r[[4]]))),
          max(abs(cc$dCdv(u, v) - VineCopula::BiCopHfunc2(u, v, r[[2]], r[[3]], r[[4]]))))
    }, numeric(1))
    eq("A7", "Copula engine", "Densities and h-functions agree with VineCopula (13 families/rotations)", e, 1e-9)
    ec <- c(max(abs(cop_spec("clayton", 2)$cdf(u, v) - copula::pCopula(cbind(u, v), copula::claytonCopula(2)))),
            max(abs(cop_spec("gumbel", 2)$cdf(u, v) - copula::pCopula(cbind(u, v), copula::gumbelCopula(2)))),
            max(abs(cop_spec("frank", 5)$cdf(u, v) - copula::pCopula(cbind(u, v), copula::frankCopula(5)))),
            max(abs(cop_spec("joe", 2.5)$cdf(u, v) - copula::pCopula(cbind(u, v), copula::joeCopula(2.5)))),
            max(abs(cop_spec("gaussian", 0.6)$cdf(u, v) - copula::pCopula(cbind(u, v), copula::normalCopula(0.6)))),
            max(abs(cop_spec("fgm", 0.7)$cdf(u, v) - copula::pCopula(cbind(u, v), copula::fgmCopula(0.7)))),
            max(abs(cop_spec("fgm", 0.7)$pdf(u, v) - copula::dCopula(cbind(u, v), copula::fgmCopula(0.7)))))
    eq("A8", "Copula engine", "CDFs (and FGM density) agree with the 'copula' package", ec, 1e-7)
    tcdf <- max(abs(cop_spec("t", c(0.5, 4))$cdf(u, v) - copula::pCopula(cbind(u, v), copula::tCopula(0.5, df = 4, df.fixed = TRUE))))
    eq("A9", "Copula engine", "Student-t copula CDF agrees with copula::pCopula (reference uses randomised QMC)", tcdf, 5e-4)
    tk <- c(abs(cop_spec("clayton", 2)$tau() - copula::tau(copula::claytonCopula(2))), abs(cop_spec("gumbel", 2)$tau() - copula::tau(copula::gumbelCopula(2))),
            abs(cop_spec("frank", 5)$tau() - copula::tau(copula::frankCopula(5))), abs(cop_spec("joe", 2.5)$tau() - copula::tau(copula::joeCopula(2.5))),
            abs(cop_spec("fgm", 0.7)$tau() - copula::tau(copula::fgmCopula(0.7))), abs(cop_spec("gaussian", 0.6)$tau() - copula::tau(copula::normalCopula(0.6))),
            abs(cop_spec("frank", -3)$tau() - copula::tau(copula::frankCopula(-3))))
    eq("A10", "Copula engine", "Kendall's tau agrees with copula::tau", tk, 1e-6)
    sr <- c(abs(cop_spec("fgm", 0.7)$rho_s() - copula::rho(copula::fgmCopula(0.7))), abs(cop_spec("gaussian", 0.6)$rho_s() - copula::rho(copula::normalCopula(0.6))),
            abs(cop_spec("frank", 5)$rho_s() - copula::rho(copula::frankCopula(5))), abs(cop_spec("clayton", 2)$rho_s() - copula::rho(copula::claytonCopula(2))),
            abs(cop_spec("gumbel", 2)$rho_s() - copula::rho(copula::gumbelCopula(2))))
    eq("A11", "Copula engine", "Spearman's rho agrees with copula::rho", sr, 2e-3, note = "numerical for Clayton/Gumbel")
  } else add("A7", "Copula engine", "Cross-check against copula/VineCopula", FALSE, note = "packages not installed")
  set.seed(5)
  kt <- vapply(cops[c(2, 4, 6, 8, 10, 11, 12, 15)], function(cc) {
    s <- cc$sim(1500); abs(suppressWarnings(cor(s[, 1], s[, 2], method = "kendall")) - cc$tau())
  }, numeric(1))
  eq("A12", "Copula engine", "Simulated samples reproduce the theoretical Kendall's tau", kt, 0.06, note = "sampling error, n = 1500")

  ## ---- B. regimes, marginalisation, normalisation -----------------------------------------
  xg <- c(0.05, 0.3, 0.5, 0.75, 0.95)
  m_fgm0 <- build_model(fgm_running_spec(0, 0.2))
  sp_ind <- default_model_spec(); sp_ind$xz$x_eq$poly <- c(0, 0, 0, 0, 0); sp_ind$xz$x_eq$a0 <- 1
  m_ind <- build_model(sp_ind)
  sp_cind <- fgm_running_spec(0.3, 0.2); sp_cind$xz$x_marg <- list(family = "normal", par = list(mean = 0, sd = 1))
  sp_cind$z <- list(family = "gamma", par = list(shape = 2, rate = 1)); sp_cind$xz$cop <- list(family = "indep", par = NULL, rotation = 0)
  m_cind <- build_model(sp_cind)
  d_mu <- unlist(lapply(list(m_fgm0, m_ind, m_cind), function(mm) vapply(xg, function(x) mean_obs(mm, x)$value - mean_do(mm, x)$value, numeric(1))))
  eq("B1", "Regimes", "X independent of Z (FGM theta=0; X not depending on Z; independence copula): mu_obs(x) = mu(x)", d_mu, 1e-8)
  ys <- seq(-1, 2, length.out = 41)
  d_cdf <- vapply(xg, function(x) max(abs(cond_y(m_fgm0, x, ys, "obs", "cdf") - cond_y(m_fgm0, x, ys, "do", "cdf"))), numeric(1))
  eq("B2", "Regimes", "X independent of Z: observational and interventional conditional CDFs of Y coincide", d_cdf, 1e-9)
  m_gc <- build_model(modifyList(fgm_running_spec(0.3, 0.2), list(xz = list(mode = "copula", x_marg = list(family = "normal", par = list(mean = 0, sd = 1)),
         cop = list(family = "clayton", par = 3, rotation = 0)), z = list(family = "beta", par = list(shape1 = 2, shape2 = 3)))))
  m_str <- build_model(default_model_spec()); m_vine <- build_model(trivariate_fgm_spec(0.5, 0.5, 0.5))
  sp_g <- trivariate_fgm_spec(); sp_g$xz$cop <- list(family = "gaussian", par = 0.6, rotation = 0)
  sp_g$y$cyz <- list(family = "clayton", par = 2, rotation = 0); sp_g$y$cxy <- list(family = "frank", par = -4, rotation = 0); sp_g$y$slope <- 0.8
  m_vine2 <- build_model(sp_g)
  mods <- list(`structural N` = m_str, `copula Clayton` = m_gc, `vine FGM` = m_vine, `vine mixed, non-simplified` = m_vine2)
  e_norm <- unlist(lapply(mods, function(mm) vapply(xg, function(x) int01(function(v) mm$ratio(mm$qx(0.5) * 0 + (if (mm$kind == "structural") x * 2 - 1 else x), v))$value - 1, numeric(1))))
  eq("B3", "Regimes", "Conditional density of Z given X integrates to one: int c(F_X(x), v) dv = 1 (all model types)", e_norm, 1e-6)
  e_mar <- vapply(xg, function(x) int01(function(v) m_gc$fxz(x - 0.5, v))$value - m_gc$fx(x - 0.5), numeric(1))
  eq("B4", "Regimes", "Marginalisation: int f(x|z) f_Z(z) dz = f_X(x) (copula route)", e_mar, 1e-8)
  yg <- seq(-6, 8, length.out = 400)
  cdf_lim <- unlist(lapply(list(m_str, m_gc, m_fgm0), function(mm) {
    x0 <- mean(mm$x_range()); yr <- mm$y_range(); lo <- yr[1] - 8 * diff(yr); hi <- yr[2] + 8 * diff(yr)
    c(cond_y(mm, x0, lo, "do", "cdf"), cond_y(mm, x0, lo, "obs", "cdf"), 1 - cond_y(mm, x0, hi, "do", "cdf"), 1 - cond_y(mm, x0, hi, "obs", "cdf"))
  }))
  eq("B5", "Regimes", "Conditional CDFs of Y tend to 0 and 1 (observational and interventional)", cdf_lim, 1e-6)
  mono_y <- vapply(list(m_str, m_gc, m_vine, m_vine2), function(mm) {
    x0 <- if (mm$kind == "structural") 0.3 else 0.4; yr <- mm$y_range(); yy <- seq(yr[1], yr[2], length.out = 80)
    cc <- cbind(cond_y(mm, x0, yy, "do", "cdf"), cond_y(mm, x0, yy, "obs", "cdf"))
    min(diff(cc), cc, 1 - cc)
  }, numeric(1))
  add("B6", "Regimes", "Conditional CDFs of Y are nondecreasing and between 0 and 1 (up to quadrature error)", min(mono_y) >= -1e-6, min(mono_y), -1e-6)
  dn <- vapply(list(m_str, m_gc), function(mm) {
    x0 <- mean(mm$x_range()); yr <- mm$y_range(); r <- diff(yr)
    yy <- seq(yr[1] - 6 * r, yr[2] + 6 * r, length.out = 6001)
    max(abs(sum(cond_y(mm, x0, yy, "do", "pdf")) * (yy[2] - yy[1]) - 1), abs(sum(cond_y(mm, x0, yy, "obs", "pdf")) * (yy[2] - yy[1]) - 1))
  }, numeric(1))
  eq("B7", "Regimes", "Conditional densities of Y given X integrate to one in both regimes", dn, 2e-3, note = "Riemann sum on a wide grid")
  rep_chk <- c(max(abs(diff(copula_representation_check(m_str, 0.3, 0.8)))), max(abs(diff(copula_representation_check(m_vine, 0.4, 0.6)))),
               max(abs(diff(copula_representation_check(m_gc, 0.2, 0.5)))))
  eq("B8", "Regimes", "Representation f^{X|}(y|x) = int f(x,y,z)/c(F_X,F_Z) dz / f_X(x) reproduces the direct computation", rep_chk, 1e-8)
  # joint density of the D-vine integrates to one (3D Gauss-Legendre)
  vmass <- function(mm, N) { g3 <- gl_rule(N); id <- expand.grid(i = 1:N, j = 1:N, k = 1:N)
    sum(g3$w[id$i] * g3$w[id$j] * g3$w[id$k] * mm$V$dens(g3$x[id$i], g3$x[id$j], g3$x[id$k])) }
  add("B9", "Regimes", "Trivariate FGM D-vine density integrates to one on the unit cube", abs(vmass(m_vine, 16) - 1) < 1e-10, vmass(m_vine, 16) - 1, 1e-10)
  add("B10", "Regimes", "Mixed D-vine without the simplifying assumption (Gaussian/Clayton/Frank) integrates to one", abs(vmass(m_vine2, 40) - 1) < 2e-3, vmass(m_vine2, 40) - 1, 2e-3,
      note = "3D Gauss-Legendre, 40 nodes per axis")
  gi <- gl_rule(36); id <- expand.grid(i = 1:36, j = 1:36, k = 1:36)
  v_simpl <- build_model(modifyList(sp_g, list(y = modifyList(sp_g$y, list(slope = 0)))))
  dd <- max(abs(m_vine2$V$dens(gi$x[id$i[1:500]], gi$x[id$j[1:500]], gi$x[id$k[1:500]]) - v_simpl$V$dens(gi$x[id$i[1:500]], gi$x[id$j[1:500]], gi$x[id$k[1:500]])))
  add("B11", "Regimes", "Switching the simplifying assumption off changes the joint density (it is a modelling choice, not a hidden default)", dd > 1e-3, dd, 1e-3)
  nm <- naive_product_mass(cop_spec("gaussian", 0.6), cop_spec("gaussian", 0.6), cop_spec("gaussian", 0.6))
  add("B12", "Regimes", "The naive product of three arbitrary pair-copula densities is NOT a valid trivariate density", abs(nm - 1) > 1e-2, nm, NA,
      note = sprintf("integral over the cube = %.4f (would be 1)", nm))

  ## ---- C. dissertation benchmarks ---------------------------------------------------------
  bs <- c(-1, -0.6, 0, 0.2, 0.8, 1); xs <- c(0.01, 0.1, 0.35, 0.5, 0.77, 0.99)
  errs <- list(mu = 0, mu_obs = 0, B = 0, delta = 0, M = 0, delta_crit = 0)
  for (b in bs) { mm <- build_model(fgm_running_spec(b, 0.2)); for (x in xs) {
    s <- sens_at(mm, x); a <- fgm_bench(x, b)
    errs$mu <- max(errs$mu, abs(s$mu$value - a$mu)); errs$mu_obs <- max(errs$mu_obs, abs(s$mu_obs$value - a$mu_obs))
    errs$B <- max(errs$B, abs(s$B$value - a$B)); errs$delta <- max(errs$delta, abs(s$delta$value - a$delta))
    errs$M <- max(errs$M, abs(s$M$value - a$M)); errs$delta_crit <- max(errs$delta_crit, abs(s$delta_crit - a$delta_crit)) } }
  for (nme in names(errs)) add(paste0("C1.", nme), "Benchmarks", sprintf("FGM running example (Ex. 4.1.1): numerical %s equals the analytic benchmark", nme),
                              errs[[nme]] <= 1e-8, errs[[nme]], 1e-8)
  s2 <- sens_at(build_model(fgm_running_spec(0.2, 0.2)), 0.01); s8 <- sens_at(build_model(fgm_running_spec(0.8, 0.2)), 0.01)
  rep <- c(round(s2$mu_obs$value, 4) - 0.0733, round(s2$delta$value, 3) - 0.098, round(s2$delta_crit, 4) - 0.1210, round(s2$lower, 4) - 0.0139, round(s2$upper, 4) - 0.1327,
           round(s8$mu_obs$value, 4) + 0.0247, round(s8$delta$value, 3) - 0.392, round(s8$delta_crit, 4) - 0.0407, round(s8$lower, 4) + 0.2622, round(s8$upper, 4) - 0.2129)
  eq("C2", "Benchmarks", "Example 4.1.8 of the dissertation (x = 0.01; beta = 0.2 and 0.8): all ten reported values are reproduced", rep, 1.5e-4, note = "dissertation values rounded to 3-4 decimals")
  ft <- 0
  for (a in c(-0.8, 0.3, 1)) for (b in c(-0.5, 0.6, 1)) for (e in c(-1, 0.4, 0.9)) {
    mm <- build_model(trivariate_fgm_spec(a, b, e))
    for (x in c(0.15, 0.5, 0.9)) {
      cl <- fgm3_closed(a, b, e, x, y = 0.37)
      ft <- max(ft, abs(mean_do(mm, x)$value - cl$mu), abs(mean_obs(mm, x)$value - cl$mu_obs), abs(bias_x(mm, x)$value - cl$B),
                abs(cond_y(mm, x, 0.37, "do", "cdf") - cl$F_do))
    } }
  eq("C3", "Benchmarks", "Trivariate FGM (Ex. 3.3.1): numerical mu, mu_obs, B and F^{X|}(y|x) match the closed forms (incl. Eq. 3.18)", ft, 1e-7, note = "closed forms for mu_obs and B derived symbolically")
  gt <- 0
  for (cfg3 in list(c(0.6, 0.4, 0.5), c(-0.5, 0.7, 0.3), c(0.3, -0.6, -0.4))) {
    sp <- trivariate_fgm_spec(); sp$xz$cop <- list(family = "gaussian", par = cfg3[1], rotation = 0)
    sp$y$cyz <- list(family = "gaussian", par = cfg3[2], rotation = 0); sp$y$cxy <- list(family = "gaussian", par = cfg3[3], rotation = 0)
    mm <- build_model(sp)
    for (x in c(0.1, 0.4, 0.8)) { cl <- gauss3_closed(cfg3[1], cfg3[2], cfg3[3], x)
      gt <- max(gt, abs(mean_do(mm, x)$value - cl$mu), abs(mean_obs(mm, x)$value - cl$mu_obs)) } }
  eq("C4", "Benchmarks", "Gaussian D-vine (Ex. 3.3.2/3.3.4): mu(x) = Phi(K Phi^-1(x)) and mu_obs(x) match the closed forms", gt, 2e-6, note = "quadrature in y: 128 Gauss-Legendre nodes with endpoint clustering")

  ## ---- D. sensitivity logic ------------------------------------------------------------------
  viol_in <- 0; checked <- 0; viol_sign <- 0; viol_nec <- 0; not_suff <- 0; tv_err <- 0; dmax <- 0; Bid <- 0
  bound_models <- list(`FGM` = lapply(c(-0.9, 0.3, 0.8), function(b) build_model(fgm_running_spec(b, 0.2))),
    `Clayton/poly` = list(build_model({ sp <- fgm_running_spec(0.3, 0.2); sp$xz$cop <- list(family = "clayton", par = 3, rotation = 0)
        sp$y$y_eq$px <- c(0.6, -0.8, 0); sp$y$y_eq$pz <- c(1, 0.5, 0, 0, 0); sp$y$y_eq$cross <- c(-1, 0, 0); sp })),
    `tanh/normal` = list(build_model({ sp <- default_model_spec(); sp$y$y_eq$pz <- numeric(5); sp$y$y_eq$nlz <- list(type = "tanh", amp = 1.5, freq = 1.2); sp$y$y_eq$a0 <- 0.2; sp })),
    `vine` = list(m_vine, m_vine2))
  for (grp in bound_models) for (mm in grp) {
    xr <- mm$x_range(); xv <- if (mm$kind == "structural") seq(xr[1] + 0.2 * diff(xr), xr[2] - 0.2 * diff(xr), length.out = 5) else seq(0.1, 0.9, length.out = 5)
    for (x in xv) {
      s <- sens_at(mm, x); if (is.na(s$bound) || is.infinite(s$bound)) next
      checked <- checked + 1
      viol_in <- viol_in + (!isTRUE(s$contains_mu))
      dmax <- max(dmax, s$delta$value)
      Bid <- max(Bid, abs(s$B$value - (s$mu_obs$value - s$mu$value)))
      vv <- (seq_len(200000) - 0.5) / 200000
      hp <- sum(pmax(mm$ratio(x, vv) - 1, 0)) / 200000                    # independent midpoint Riemann sum
      tv_err <- max(tv_err, abs(hp - s$delta$value / 2))
    } }
  add("D1", "Sensitivity", "The interval [mu_obs - M delta, mu_obs + M delta] contains mu(x) (FGM, Clayton/polynomial, tanh, D-vines)", viol_in == 0, viol_in, 0, note = sprintf("%d (model, x) pairs", checked))
  add("D2", "Sensitivity", "0 <= delta(x) <= 2 in every tested model", dmax <= 2 + 1e-9, dmax, 2)
  eq("D3", "Sensitivity", "delta(x) = 2 x total variation distance between F_{Z|X=x} and F_Z (independent Riemann sum)", tv_err, 2e-4)
  eq("D4", "Sensitivity", "B(x) = E[m h_x] equals mu_obs(x) - mu(x)", Bid, 1e-7)
  cnt <- list(sign = 0, nec = 0, ns = 0, n = 0)
  for (b in seq(-1, 1, by = 0.1)) { mm <- build_model(fgm_running_spec(b, 0.2)); for (x in seq(0.01, 0.99, length.out = 12)) {
    s <- sens_at(mm, x); cnt$n <- cnt$n + 1; rev <- s$mu$value * s$mu_obs$value < 0
    if (s$delta$value < s$delta_crit - 1e-10 && rev) cnt$sign <- cnt$sign + 1       # sufficient condition violated?
    if (rev && !(s$delta$value > s$delta_crit)) cnt$nec <- cnt$nec + 1                  # necessary condition violated?
    if (s$delta$value > s$delta_crit && !rev) cnt$ns <- cnt$ns + 1 } }
  add("D5", "Sensitivity", "delta < Delta_crit guarantees the same sign of mu and mu_obs (sufficient condition)", cnt$sign == 0, cnt$sign, 0, note = sprintf("%d cases", cnt$n))
  add("D6", "Sensitivity", "A sign reversal always has delta > Delta_crit (necessary condition)", cnt$nec == 0, cnt$nec, 0)
  add("D7", "Sensitivity", "delta > Delta_crit does not by itself imply a reversal (cases exist)", cnt$ns > 0, cnt$ns, NA, note = "the bound is conservative")
  dc_max <- 0
  for (grp in bound_models) for (mm in grp) { xr <- mm$x_range()
    xv <- if (mm$kind == "structural") seq(xr[1] + 0.2 * diff(xr), xr[2] - 0.2 * diff(xr), length.out = 4) else seq(0.1, 0.9, length.out = 4)
    for (x in xv) { s <- sens_at(mm, x); if (!is.na(s$delta_crit)) dc_max <- max(dc_max, s$delta_crit) } }
  add("D11", "Sensitivity", "Proposition 4.1.4: whenever defined, Delta_crit(x) lies in (0, 1]", dc_max <= 1 + 1e-9 && dc_max > 0, dc_max, 1)
  m416 <- build_model(unbounded_m_spec()); st <- m416$M(0)
  add("D8", "Sensitivity", "Ex. 4.1.6(b): M(x) = +Inf is reported (no arbitrary finite truncation) and no critical threshold is produced",
      is.infinite(st$value) && st$status == "infinite" && is.na(sens_at(m416, 0)$delta_crit), st$value, NA)
  m_cau <- build_model({ sp <- default_model_spec(); sp$y$y_eq$eps <- list(family = "cauchy", par = list(loc = 0, scale = 1)); sp })
  m_t15 <- build_model({ sp <- default_model_spec(); sp$z <- list(family = "t", par = list(df = 1.5, loc = 0, scale = 1)); sp$y$y_eq$pz <- c(0, 0.5, 0, 0, 0); sp })
  m_t3q <- build_model({ sp <- default_model_spec(); sp$z <- list(family = "t", par = list(df = 3, loc = 0, scale = 1)); sp$y$y_eq$pz <- c(0, 0.5, 0, 0, 0); sp })
  und <- c(is.na(mean_do(m_cau, 0)$value) && mean_do(m_cau, 0)$status == "undefined", is.na(mean_obs(m_t15, 0)$value) && mean_obs(m_t15, 0)$status == "undefined",
           is.na(ate(m_cau, 0, 1)$value), !is.na(mean_do(m_t3q, 0)$value), is.infinite(m_t3q$M(0)$value))
  add("D9", "Sensitivity", "Heavy tails: expectation-based quantities are withheld when moments do not exist (Cauchy noise; Student-t(1.5) with a quadratic Z effect) and kept when they do (t(3), quadratic)",
      all(und), sum(und), 5)
  mfin <- c(build_model(fgm_running_spec(0.3, 0.2))$M(0.4)$status == "analytic", build_model({ sp <- default_model_spec(); sp$y$y_eq$pz <- numeric(5); sp$y$y_eq$nlz <- list(type = "sin", amp = 2, freq = 1); sp })$M(0)$status == "analytic",
            is.finite(build_model({ sp <- default_model_spec(); sp$y$y_eq$pz <- numeric(5); sp$y$y_eq$nlz <- list(type = "sin", amp = 2, freq = 1); sp })$M(0)$value))
  add("D10", "Sensitivity", "M(x) is exact for compact supports and for bounded transformations on unbounded supports", all(mfin), sum(mfin), 3)

  ## ---- E. utilities and reproducibility -----------------------------------------------------------
  r8 <- gl_rule(8)
  add("E1", "Numerics", "Gauss-Legendre rule integrates polynomials of degree <= 15 exactly", abs(sum(r8$w * r8$x^15) - 1 / 16) < 1e-12, sum(r8$w * r8$x^15) - 1 / 16, 1e-12)
  eq("E2", "Numerics", "Splitting at sign changes integrates |h| exactly (kink test)", int01_abs(function(v) 2 * v - 0.6)$value - (0.6^2 / 4 + 1.4^2 / 4), 1e-12)
  a1 <- with_seed(9, runif(3)); a2 <- with_seed(9, runif(3))
  add("E3", "Numerics", "Demonstrations use reproducible seeds without disturbing the global RNG state", identical(a1, a2))

  ## ---- F. Monte Carlo (full) ----------------------------------------------------------------------
  if (level == "full") {
    mc <- with_seed(21, {
      mm <- build_model(modifyList(default_model_spec(), list(y = list(mode = "struct", y_eq = modifyList(y_eq_default(), list(eps = list(family = "t", par = list(df = 5, loc = 0, scale = 0.5))))))))
      x0 <- 0.4; z <- mm$Z$r(400000); mz <- mm$Y$m(x0, z)
      se <- sd(mz) / sqrt(length(z)); q1 <- mean_do(mm, x0)$value
      v <- mm$Z$p(z); w <- mm$ratio(x0, v); mo <- sum(w * mz) / sum(w); qo <- mean_obs(mm, x0)$value
      c(abs(mean(mz) - q1) / se, abs(mo - qo) / (sd(mz) / sqrt(length(z)) * 1.5))
    })
    add("F1", "Monte Carlo", "Quadrature for mu(x) and mu_obs(x) agrees with Monte Carlo (structural model, t(5) noise)", all(mc < 4), max(mc), 4, note = "errors in standard-error units")
    chk_sim <- function(mm, x0, h, n = 600000) {
      so <- mm$sim_obs(n); sd_ <- mm$sim_do(n)
      c(obs = mean(so$Y[abs(so$X - x0) < h]) - mean_obs(mm, x0)$value, do = mean(sd_$Y[abs(sd_$X - x0) < h]) - mean_do(mm, x0)$value)
    }
    with_seed(33, {
      e1 <- chk_sim(m_gc, 0.2, 0.15); add("F2", "Monte Carlo", "Simulated DGP (Clayton copula for (X,Z), structural Y): windowed means match mu_obs and mu", all(abs(e1) < 0.05), max(abs(e1)), 0.05, note = "window half-width 0.15, n = 6e5")
      e2 <- chk_sim(m_str, 0.3, 0.1); add("F3", "Monte Carlo", "Simulated structural DGP: windowed means match mu_obs and mu", all(abs(e2) < 0.03), max(abs(e2)), 0.03)
      mv <- build_model(trivariate_fgm_spec(0.8, 0.7, 0.9)); x0 <- 0.3
      so <- mv$sim_obs(500000); sd_ <- mv$sim_do(500000); cl <- fgm3_closed(0.8, 0.7, 0.9, x0)
      e3 <- c(mean(so$Y[abs(so$X - x0) < 0.02]) - cl$mu_obs, mean(sd_$Y[abs(sd_$X - x0) < 0.02]) - cl$mu)
      add("F4", "Monte Carlo", "D-vine simulation (observational and controlled-assignment regimes) matches the closed forms", all(abs(e3) < 0.012), max(abs(e3)), 0.012) })
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
