# learn_engine.R -- numerical engine behind the guided lessons.
# Discrete (binary) adjustment formula, the Primer's drug example, factorization identities,
# the linear-Gaussian illustrations, and the dissertation bridge (copula-ratio identities).

# ---- discrete model with binary Z, X, Y --------------------------------------------------------------------------
# pz1 = P(Z=1); px1_z = c(P(X=1|Z=0), P(X=1|Z=1)); py1_xz = 2x2 matrix, rows x = 0,1 and columns z = 0,1: P(Y=1 | X=x, Z=z)
disc_model <- function(pz1, px1_z, py1_xz) {
  stopifnot(pz1 >= 0, pz1 <= 1, all(px1_z >= 0 & px1_z <= 1), all(py1_xz >= 0 & py1_xz <= 1))
  list(pz = c(`0` = 1 - pz1, `1` = pz1), px1_z = setNames(px1_z, c("0", "1")),
       py1_xz = matrix(py1_xz, 2, 2, dimnames = list(x = c("0", "1"), z = c("0", "1"))))
}
disc_px_z <- function(m, x, z) { p1 <- m$px1_z[[as.character(z)]]; if (x == 1) p1 else 1 - p1 }
disc_py_xz <- function(m, y, x, z) { p1 <- m$py1_xz[as.character(x), as.character(z)]; if (y == 1) p1 else 1 - p1 }
disc_joint <- function(m) {
  J <- array(0, c(2, 2, 2), dimnames = list(x = c("0", "1"), y = c("0", "1"), z = c("0", "1")))
  for (x in 0:1) for (y in 0:1) for (z in 0:1) J[x + 1, y + 1, z + 1] <- m$pz[[as.character(z)]] * disc_px_z(m, x, z) * disc_py_xz(m, y, x, z)
  J
}
disc_px <- function(m, x) sum(disc_joint(m)[as.character(x), , ])
disc_z_given_x <- function(m, x) { J <- disc_joint(m); w <- apply(J[as.character(x), , , drop = FALSE], 3, sum); w / sum(w) }
disc_obs <- function(m, x) { J <- disc_joint(m); sum(J[as.character(x), "1", ]) / sum(J[as.character(x), , ]) }      # P(Y=1 | X=x)
disc_do  <- function(m, x) sum(vapply(0:1, function(z) disc_py_xz(m, 1, x, z) * m$pz[[as.character(z)]], numeric(1)))    # adjustment formula
disc_do_truncated <- function(m, x) {           # truncated product: delete the factor P(x|z), keep P(z) P(y|x,z)
  Pm <- array(0, c(2, 2), dimnames = list(y = c("0", "1"), z = c("0", "1")))
  for (y in 0:1) for (z in 0:1) Pm[y + 1, z + 1] <- m$pz[[as.character(z)]] * disc_py_xz(m, y, x, z)
  sum(Pm["1", ])
}
disc_do_scm <- function(m, x, n = 4e5, seed = 1) with_seed(seed, {           # structural simulation of the manipulated model
  z <- rbinom(n, 1, m$pz[["1"]]); mean(rbinom(n, 1, m$py1_xz[as.character(x), cbind(z + 1)[, 1]])) })
disc_ace <- function(m) disc_do(m, 1) - disc_do(m, 0)
disc_assoc <- function(m) disc_obs(m, 1) - disc_obs(m, 0)

# the same joint distribution factorised along three different variable orderings
disc_factorizations <- function(m) {
  J <- disc_joint(m); mx <- apply(J, 1, sum); my <- apply(J, 2, sum); mz <- apply(J, 3, sum)
  Jxy <- apply(J, c(1, 2), sum); Jxz <- apply(J, c(1, 3), sum); Jyx <- Jxy
  err <- c(zxy = 0, xzy = 0, yxz = 0)
  for (x in 0:1) for (y in 0:1) for (z in 0:1) {
    i <- c(x, y, z) + 1; xs <- as.character(x); ys <- as.character(y); zs <- as.character(z)
    f1 <- mz[[zs]] * (Jxz[xs, zs] / mz[[zs]]) * (J[xs, ys, zs] / Jxz[xs, zs])                     # P(z) P(x|z) P(y|x,z)
    f2 <- mx[[xs]] * (Jxz[xs, zs] / mx[[xs]]) * (J[xs, ys, zs] / Jxz[xs, zs])                     # P(x) P(z|x) P(y|x,z)
    f3 <- my[[ys]] * (Jyx[xs, ys] / my[[ys]]) * (J[xs, ys, zs] / Jyx[xs, ys])                     # P(y) P(x|y) P(z|x,y)
    err <- pmax(err, c(abs(f1 - J[xs, ys, zs]), abs(f2 - J[xs, ys, zs]), abs(f3 - J[xs, ys, zs])))
  }
  err
}

# ---- the Primer's drug example (Pearl, Glymour & Jewell 2016, Table 1.1 and Section 3.2) -------------------------------
# Z = 1: male. Counts: men 81/87 (drug), 234/270 (no drug); women 192/263 (drug), 55/80 (no drug).
PRIMER_COUNTS <- list(drug = list(men = c(rec = 81, n = 87), women = c(rec = 192, n = 263)), nodrug = list(men = c(rec = 234, n = 270), women = c(rec = 55, n = 80)))
primer_drug_model <- function(rounded = TRUE) {
  n_men <- 87 + 270; n_wom <- 263 + 80; N <- n_men + n_wom
  r <- function(a, b) if (rounded) a else b
  # rows x = 0 (no drug), 1 (drug); columns z = 0 (women), 1 (men)
  py <- rbind(c(r(0.69, 55 / 80), r(0.87, 234 / 270)), c(r(0.73, 192 / 263), r(0.93, 81 / 87)))
  disc_model(pz1 = n_men / N, px1_z = c(263 / n_wom, 87 / n_men), py1_xz = py)
}
primer_numbers <- function(rounded = TRUE) {
  m <- primer_drug_model(rounded)
  list(model = m, do1 = disc_do(m, 1), do0 = disc_do(m, 0), ace = disc_ace(m), obs1 = disc_obs(m, 1), obs0 = disc_obs(m, 0), assoc = disc_assoc(m),
       pz_men = m$pz[["1"]], pz_women = m$pz[["0"]])
}

# ---- linear-Gaussian illustration for lessons 1 and 3: Z ~ N(0,1), X = a Z + e_X, Y = c X + b Z + e_Y ------------------
lin2_slopes <- function(a, b, c, sx = 1) list(obs = c + b * a / (a^2 + sx^2), do = c, backdoor = b * a / (a^2 + sx^2), causal = c)
lin2_EZ_given_x <- function(a, sx, x) a * x / (a^2 + sx^2)
lin2_spec <- function(a, b, c, sx = 1, sy = 0.5) {
  xe <- x_eq_default(); xe$poly <- c(a, 0, 0, 0, 0); xe$eps <- list(family = "normal", par = list(mean = 0, sd = sx))
  ye <- y_eq_default(); ye$px <- c(c, 0, 0); ye$pz <- c(b, 0, 0, 0, 0); ye$eps <- list(family = "normal", par = list(mean = 0, sd = sy))
  list(z = list(family = "normal", par = list(mean = 0, sd = 1)), xz = list(mode = "struct", x_eq = xe), y = list(mode = "struct", y_eq = ye))
}

# ---- backdoor scenarios of lesson 4 --------------------------------------------------------------------------------------
BACKDOOR_SCENARIOS <- list(
  common_cause = list(title = "A genuine common cause", edges = c("Z->X", "Z->Y", "X->Y"), coefs = c("Z->X" = 0.8, "Z->Y" = 0.7, "X->Y" = 0.5), candidates = "Z",
    pos = list(Z = c(280, 60), X = c(100, 250), Y = c(460, 250)), roles = c(Z = "z", X = "x", Y = "y"), latent = character()),
  mediator = list(title = "A mediator (a descendant of X)", edges = c("Z->X", "Z->Y", "X->M", "M->Y", "X->Y"), coefs = c("Z->X" = 0.6, "Z->Y" = 0.4, "X->M" = 0.7, "M->Y" = 0.6, "X->Y" = 0.2),
    candidates = c("Z", "M"), pos = list(Z = c(280, 45), X = c(90, 265), M = c(280, 160), Y = c(470, 265)), roles = c(Z = "z", X = "x", M = "o", Y = "y"), latent = character()),
  collider = list(title = "A collider (M-bias)", edges = c("A->X", "A->C", "B->C", "B->Y", "X->Y"), coefs = c("A->X" = 0.6, "A->C" = 0.7, "B->C" = 0.7, "B->Y" = 0.6, "X->Y" = 0.5),
    candidates = c("A", "B", "C"), pos = list(A = c(100, 55), B = c(460, 55), C = c(280, 150), X = c(100, 265), Y = c(460, 265)), roles = c(A = "o", B = "o", C = "o", X = "x", Y = "y"), latent = c("A", "B")))

backdoor_demo <- function(key, S = character()) {
  sc <- BACKDOOR_SCENARIOS[[key]]; g <- dag_make(sc$edges)
  chk <- dag_backdoor(g, "X", "Y", S); sem <- lin_sem(g, sc$coefs, 1)
  list(check = chk, graph = g, truth = lin_total_effect(sem, "X", "Y"), estimate = lin_adjusted_coef(sem, "X", "Y", S))
}

# ---- bridge to the dissertation (continuous Z) ---------------------------------------------------------------------------
# model: X, Z ~ N(0,1) joined by a copula; Y = c X + b Z + e (centred normal noise)
bridge_spec <- function(family = "gaussian", par = 0.6, b = 0.7, c = 0.5, sy = 0.4) {
  ye <- y_eq_default(); ye$px <- c(c, 0, 0); ye$pz <- c(b, 0, 0, 0, 0); ye$eps <- list(family = "normal", par = list(mean = 0, sd = sy))
  list(z = list(family = "normal", par = list(mean = 0, sd = 1)),
       xz = list(mode = "copula", x_marg = list(family = "normal", par = list(mean = 0, sd = 1)), cop = list(family = family, par = par, rotation = 0)),
       y = list(mode = "struct", y_eq = ye))
}
# densities at a point (x, y, z) in the observational and (X-down) regimes, via the project's engine
bridge_point <- function(mod, x, y, z) {
  v <- mod$Z$p(z); fz <- mod$Z$d(z); fx <- mod$fx(x); cc <- mod$ratio(x, v)
  fy <- mod$fy_xz(y, x, v)
  f_obs <- fy * mod$fxz(x, v) * fz                 # f(y|x,z) f(x|z) f(z)
  f_do <- fy * fx * fz                             # f(y|x,z) f_X(x) f_Z(z)
  fz_given_x <- cc * fz                            # c(F_X(x), F_Z(z)) f_Z(z)
  list(c = cc, fz = fz, fx = fx, fy_xz = fy, f_obs = f_obs, f_do = f_do, fz_given_x = fz_given_x, f_obs_over_c = f_obs / cc,
       f_point_do = f_obs / mod$fxz(x, v))          # f(z, y | do(X = x)) = f_obs / f(x|z)  (Primer Eq. 3.10)
}
