# copula_functions.R -- bivariate copula families, rotations, dependence measures,
# simulation, and the trivariate D-vine (pair-copula) construction used in the dissertation.
# Convention: C(u,v) with first argument U, second V.
#   dCdu(u,v) = dC/du = P(V <= v | U = u)      dCdv(u,v) = dC/dv = P(U <= u | V = v)

# ---- numerical building blocks -------------------------------------------------

.lse2 <- function(a, b) { m <- pmax(a, b); m + log(exp(a - m) + exp(b - m)) }

.pbvn <- function(a, b, r) {
  if (!requireNamespace("pbivnorm", quietly = TRUE)) return(NULL)
  n <- max(length(a), length(b), length(r))
  pbivnorm::pbivnorm(rep_len(a, n), rep_len(b, n), rho = rep_len(r, n))
}

# C(u,v) = int_0^u dCdu(w,v) dw by Gauss-Legendre (used when no closed form exists)
.cdf_gl <- function(dCdu_fun, u, v, p1, p2, N = 96) {
  g <- gl_rule(N); n <- length(u)
  Uu <- clip01(outer(u, g$x))
  Vv <- matrix(v, n, N)
  P1 <- matrix(p1, n, N)
  vals <- dCdu_fun(Uu, clip01(Vv), P1, p2)
  u * as.vector(vals %*% g$w)
}

# ---- base families (rotation 0). Elementwise functions f(u, v, p1, p2) ------------

.FAMS <- list()

.FAMS$indep <- list(
  cdf = function(u, v, p1, p2) u * v,
  pdf = function(u, v, p1, p2) 1 + 0 * u * v,
  dCdu = function(u, v, p1, p2) v + 0 * u,
  dCdv = function(u, v, p1, p2) u + 0 * v)

.FAMS$fgm <- list(
  cdf = function(u, v, th, p2) u * v * (1 + th * (1 - u) * (1 - v)),
  pdf = function(u, v, th, p2) 1 + th * (1 - 2 * u) * (1 - 2 * v),
  dCdu = function(u, v, th, p2) v * (1 + th * (1 - 2 * u) * (1 - v)),
  dCdv = function(u, v, th, p2) u * (1 + th * (1 - 2 * v) * (1 - u)))

.FAMS$gaussian <- list(
  cdf = function(u, v, r, p2) {
    out <- .pbvn(qnorm(u), qnorm(v), r)
    if (is.null(out)) .cdf_gl(.FAMS$gaussian$dCdu, u, v, r, p2) else out
  },
  pdf = function(u, v, r, p2) {
    a <- qnorm(u); b <- qnorm(v)
    exp(-(r^2 * (a^2 + b^2) - 2 * r * a * b) / (2 * (1 - r^2))) / sqrt(1 - r^2)
  },
  dCdu = function(u, v, r, p2) pnorm((qnorm(v) - r * qnorm(u)) / sqrt(1 - r^2)),
  dCdv = function(u, v, r, p2) pnorm((qnorm(u) - r * qnorm(v)) / sqrt(1 - r^2)))

.FAMS$t <- list(
  cdf = function(u, v, r, nu) .cdf_gl(.FAMS$t$dCdu, u, v, r, nu),
  pdf = function(u, v, r, nu) {
    a <- qt(u, nu); b <- qt(v, nu)
    lc <- lgamma((nu + 2) / 2) - lgamma(nu / 2) - log(nu * pi) - 0.5 * log(1 - r^2) -
      ((nu + 2) / 2) * log1p((a^2 - 2 * r * a * b + b^2) / (nu * (1 - r^2))) -
      dt(a, nu, log = TRUE) - dt(b, nu, log = TRUE)
    exp(lc)
  },
  dCdu = function(u, v, r, nu) {
    a <- qt(u, nu); b <- qt(v, nu)
    pt((b - r * a) / sqrt((nu + a^2) * (1 - r^2) / (nu + 1)), nu + 1)
  },
  dCdv = function(u, v, r, nu) {
    a <- qt(u, nu); b <- qt(v, nu)
    pt((a - r * b) / sqrt((nu + b^2) * (1 - r^2) / (nu + 1)), nu + 1)
  })

.FAMS$clayton <- list(
  cdf = function(u, v, th, p2) exp(-(1 / th) * .lse2s(-th * log(u), -th * log(v))),
  pdf = function(u, v, th, p2) {
    lu <- log(u); lv <- log(v); lS <- .lse2s(-th * lu, -th * lv)
    exp(log1p(th) + (-1 - th) * (lu + lv) + (-2 - 1 / th) * lS)
  },
  dCdu = function(u, v, th, p2) {
    lu <- log(u); lv <- log(v); lS <- .lse2s(-th * lu, -th * lv)
    exp((-th - 1) * lu + (-1 / th - 1) * lS)
  },
  dCdv = function(u, v, th, p2) {
    lu <- log(u); lv <- log(v); lS <- .lse2s(-th * lu, -th * lv)
    exp((-th - 1) * lv + (-1 / th - 1) * lS)
  })
# log(exp(a) + exp(b) - 1), stable
.lse2s <- function(a, b) { m <- pmax(a, b, 0); m + log(exp(a - m) + exp(b - m) - exp(-m)) }

.FAMS$gumbel <- list(
  cdf = function(u, v, th, p2) { x <- -log(u); y <- -log(v); exp(-(x^th + y^th)^(1 / th)) },
  pdf = function(u, v, th, p2) {
    lx <- log(-log(u)); ly <- log(-log(v)); lS <- .lse2(th * lx, th * ly)
    A <- exp(lS / th)
    exp(-A - log(u) - log(v) + (th - 1) * (lx + ly) + (1 / th - 2) * lS + log(A + th - 1))
  },
  dCdu = function(u, v, th, p2) {
    lx <- log(-log(u)); ly <- log(-log(v)); lS <- .lse2(th * lx, th * ly)
    exp(-exp(lS / th) - log(u) + (th - 1) * lx + (1 / th - 1) * lS)
  },
  dCdv = function(u, v, th, p2) {
    lx <- log(-log(u)); ly <- log(-log(v)); lS <- .lse2(th * lx, th * ly)
    exp(-exp(lS / th) - log(v) + (th - 1) * ly + (1 / th - 1) * lS)
  })

.FAMS$frank <- list(
  cdf = function(u, v, th, p2) -log1p(expm1(-th * u) * expm1(-th * v) / expm1(-th)) / th,
  pdf = function(u, v, th, p2) {
    D <- expm1(-th) + expm1(-th * u) * expm1(-th * v)
    th * (-expm1(-th)) * exp(-th * (u + v)) / D^2
  },
  dCdu = function(u, v, th, p2) exp(-th * u) * expm1(-th * v) / (expm1(-th) + expm1(-th * u) * expm1(-th * v)),
  dCdv = function(u, v, th, p2) exp(-th * v) * expm1(-th * u) / (expm1(-th) + expm1(-th * u) * expm1(-th * v)))

.FAMS$joe <- list(
  cdf = function(u, v, th, p2) { ub <- (1 - u)^th; vb <- (1 - v)^th; 1 - (ub + vb - ub * vb)^(1 / th) },
  pdf = function(u, v, th, p2) {
    ub <- 1 - u; vb <- 1 - v; S <- ub^th + vb^th - ub^th * vb^th
    S^(1 / th - 2) * ub^(th - 1) * vb^(th - 1) * (th - 1 + S)
  },
  dCdu = function(u, v, th, p2) {
    ub <- 1 - u; vb <- 1 - v; S <- ub^th + vb^th - ub^th * vb^th
    S^(1 / th - 1) * ub^(th - 1) * (1 - vb^th)
  },
  dCdv = function(u, v, th, p2) {
    ub <- 1 - u; vb <- 1 - v; S <- ub^th + vb^th - ub^th * vb^th
    S^(1 / th - 1) * vb^(th - 1) * (1 - ub^th)
  })

# ---- family metadata -----------------------------------------------------------

COP_FAMILIES <- list(
  indep    = list(label = "Independence", npar = 0, par_names = character(0), par_labels = character(0),
                  lo = numeric(0), hi = numeric(0), default = numeric(0), step = numeric(0), rot = FALSE,
                  restr = "No parameter."),
  fgm      = list(label = "Farlie-Gumbel-Morgenstern (FGM)", npar = 1, par_names = "theta",
                  par_labels = "\u03b8 (dependence)", lo = -1, hi = 1, default = 0.6, step = 0.01, rot = FALSE,
                  restr = "\\theta\\in[-1,1]; weak dependence only (Spearman's \\rho_S=\\theta/3\\in[-\\tfrac13,\\tfrac13])."),
  gaussian = list(label = "Gaussian", npar = 1, par_names = "rho", par_labels = "\u03c1 (correlation)",
                  lo = -0.99, hi = 0.99, default = 0.6, step = 0.01, rot = FALSE,
                  restr = "\\rho\\in(-1,1) (the slider stops at \\pm0.99 for numerical stability)."),
  t        = list(label = "Student-t", npar = 2, par_names = c("rho", "nu"),
                  par_labels = c("\u03c1 (correlation)", "\u03bd (degrees of freedom)"),
                  lo = c(-0.99, 2), hi = c(0.99, 30), default = c(0.6, 4), step = c(0.01, 0.5), rot = FALSE,
                  restr = "\\rho\\in(-1,1),\\ \\nu>0 (the slider uses \\nu\\in[2,30])."),
  clayton  = list(label = "Clayton", npar = 1, par_names = "theta", par_labels = "\u03b8 > 0", lo = 0.05, hi = 15,
                  default = 2, step = 0.05, rot = TRUE, restr = "\\theta>0 (positive dependence; use rotations for negative or upper-tail dependence)."),
  gumbel   = list(label = "Gumbel", npar = 1, par_names = "theta", par_labels = "\u03b8 \u2265 1", lo = 1, hi = 10,
                  default = 2, step = 0.05, rot = TRUE, restr = "\\theta\\ge 1 (\\theta=1 is independence)."),
  frank    = list(label = "Frank", npar = 1, par_names = "theta", par_labels = "\u03b8 \u2260 0", lo = -20, hi = 20,
                  default = 5, step = 0.1, rot = FALSE, restr = "\\theta\\in\\mathbb R\\setminus\\{0\\} (negative values give negative dependence)."),
  joe      = list(label = "Joe", npar = 1, par_names = "theta", par_labels = "\u03b8 \u2265 1", lo = 1, hi = 10,
                  default = 2.5, step = 0.05, rot = TRUE, restr = "\\theta\\ge 1 (\\theta=1 is independence).")
)
COP_CHOICES <- setNames(names(COP_FAMILIES), vapply(COP_FAMILIES, function(z) z$label, ""))

cop_fix_par <- function(family, par = NULL) {
  info <- COP_FAMILIES[[family]]
  if (info$npar == 0) return(numeric(0))
  out <- info$default
  if (length(par)) { k <- min(length(par), info$npar); out[seq_len(k)] <- as.numeric(par[seq_len(k)]) }
  out[is.na(out)] <- info$default[is.na(out)]
  out <- pmin(pmax(out, info$lo), info$hi)
  if (family == "frank" && abs(out[1]) < 1e-3) out[1] <- if (out[1] < 0) -1e-3 else 1e-3
  out
}

.clamp_p1 <- function(family, p1) {
  switch(family,
    gaussian = , t = pmin(pmax(p1, -0.995), 0.995),
    fgm = pmin(pmax(p1, -1), 1),
    clayton = pmax(p1, 0.01),
    gumbel = , joe = pmax(p1, 1 + 1e-6),
    frank = ifelse(abs(p1) < 1e-3, ifelse(p1 < 0, -1e-3, 1e-3), p1),
    p1)
}

.rot_eval <- function(fam, rot, what, u, v, p1, p2) {
  b <- function(w, uu, vv) fam[[w]](clip01(uu), clip01(vv), p1, p2)
  if (rot == 0L) return(b(what, u, v))
  if (rot == 180L) return(switch(what,
    cdf = u + v - 1 + b("cdf", 1 - u, 1 - v), pdf = b("pdf", 1 - u, 1 - v),
    dCdu = 1 - b("dCdu", 1 - u, 1 - v), dCdv = 1 - b("dCdv", 1 - u, 1 - v)))
  if (rot == 90L) return(switch(what,
    cdf = v - b("cdf", 1 - u, v), pdf = b("pdf", 1 - u, v),
    dCdu = b("dCdu", 1 - u, v), dCdv = 1 - b("dCdv", 1 - u, v)))
  switch(what,   # 270
    cdf = u - b("cdf", u, 1 - v), pdf = b("pdf", u, 1 - v),
    dCdu = 1 - b("dCdu", u, 1 - v), dCdv = b("dCdv", u, 1 - v))
}

.bisect_inv <- function(fun, target, n_iter = 55) {
  lo <- rep(0, length(target)); hi <- rep(1, length(target))
  for (i in seq_len(n_iter)) {
    mid <- (lo + hi) / 2
    up <- fun(mid) < target
    lo <- ifelse(up, mid, lo); hi <- ifelse(up, hi, mid)
  }
  (lo + hi) / 2
}

# ---- dependence measures ----------------------------------------------------------

.debye <- function(k, x) {  # D_k(x) = (k/x^k) int_0^x t^k/(e^t-1) dt, x>0
  k / x^k * stats::integrate(function(t) t^k / expm1(t), 0, x, rel.tol = 1e-10)$value
}

.tau_base <- function(family, par) {
  switch(family,
    indep = 0, fgm = 2 * par[1] / 9, gaussian = , t = 2 / pi * asin(par[1]),
    clayton = par[1] / (par[1] + 2), gumbel = 1 - 1 / par[1],
    frank = { th <- abs(par[1]); s <- sign(par[1]); s * (1 - 4 / th * (1 - .debye(1, th))) },
    joe = { k <- 1:200000; th <- par[1]; 1 - 4 * sum(1 / (k * (th * k + 2) * (th * (k - 1) + 2))) })
}

.rho_base <- function(cop) {
  fam <- cop$family; par <- cop$par
  switch(fam,
    indep = 0, fgm = par[1] / 3, gaussian = 6 / pi * asin(par[1] / 2),
    frank = { th <- abs(par[1]); s <- sign(par[1]); s * (1 - 12 / th * (.debye(1, th) - .debye(2, th))) },
    t = {  # 12 E[UV] - 3 with the density
      g <- gl_rule(60); U <- rep(g$x, each = 60); V <- rep(g$x, times = 60); W <- rep(g$w, each = 60) * rep(g$w, times = 60)
      12 * sum(W * U * V * cop$pdf(U, V)) - 3 },
    { g <- gl_rule(48); U <- rep(g$x, each = 48); V <- rep(g$x, times = 48); W <- rep(g$w, each = 48) * rep(g$w, times = 48)
      12 * sum(W * cop$cdf(U, V)) - 3 })
}

.tail_base <- function(family, par) {
  switch(family,
    clayton = c(lower = 2^(-1 / par[1]), upper = 0),
    gumbel = , joe = c(lower = 0, upper = 2 - 2^(1 / par[1])),
    t = { l <- 2 * pt(-sqrt((par[2] + 1) * (1 - par[1]) / (1 + par[1])), par[2] + 1); c(lower = l, upper = l) },
    c(lower = 0, upper = 0))
}

# ---- LaTeX strings -----------------------------------------------------------------

.LATEX_C <- list(
  indep = "C(u,v)=uv",
  fgm = "C(u,v)=uv\\,[1+\\theta(1-u)(1-v)]",
  gaussian = "C(u,v)=\\Phi_2\\big(\\Phi^{-1}(u),\\Phi^{-1}(v);\\rho\\big)",
  t = "C(u,v)=T_{2,\\nu}\\big(t_\\nu^{-1}(u),t_\\nu^{-1}(v);\\rho\\big)",
  clayton = "C(u,v)=\\big(u^{-\\theta}+v^{-\\theta}-1\\big)^{-1/\\theta}",
  gumbel = "C(u,v)=\\exp\\Big\\{-\\big[(-\\ln u)^{\\theta}+(-\\ln v)^{\\theta}\\big]^{1/\\theta}\\Big\\}",
  frank = "C(u,v)=-\\tfrac1\\theta\\ln\\Big[1+\\frac{(e^{-\\theta u}-1)(e^{-\\theta v}-1)}{e^{-\\theta}-1}\\Big]",
  joe = "C(u,v)=1-\\big[\\bar u^{\\theta}+\\bar v^{\\theta}-\\bar u^{\\theta}\\bar v^{\\theta}\\big]^{1/\\theta},\\ \\bar u=1-u")
.LATEX_c <- list(
  indep = "c(u,v)=1",
  fgm = "c(u,v)=1+\\theta(1-2u)(1-2v)",
  gaussian = "c(u,v)=\\frac{1}{\\sqrt{1-\\rho^2}}\\exp\\Big\\{-\\frac{\\rho^2(a^2+b^2)-2\\rho ab}{2(1-\\rho^2)}\\Big\\},\\ a=\\Phi^{-1}(u),\\,b=\\Phi^{-1}(v)",
  t = "c(u,v)=\\frac{f_{\\nu,\\rho}(a,b)}{f_\\nu(a)\\,f_\\nu(b)},\\ a=t_\\nu^{-1}(u),\\,b=t_\\nu^{-1}(v)",
  clayton = "c(u,v)=(1+\\theta)(uv)^{-1-\\theta}\\big(u^{-\\theta}+v^{-\\theta}-1\\big)^{-2-1/\\theta}",
  gumbel = "c(u,v)=\\frac{C(u,v)}{uv}\\,\\frac{(\\tilde u\\tilde v)^{\\theta-1}}{S^{2-1/\\theta}}\\big(S^{1/\\theta}+\\theta-1\\big),\\ \\tilde u=-\\ln u,\\,\\tilde v=-\\ln v,\\,S=\\tilde u^{\\theta}+\\tilde v^{\\theta}",
  frank = "c(u,v)=\\frac{\\theta(1-e^{-\\theta})e^{-\\theta(u+v)}}{\\big[(1-e^{-\\theta})-(1-e^{-\\theta u})(1-e^{-\\theta v})\\big]^2}",
  joe = "c(u,v)=S^{1/\\theta-2}\\,\\bar u^{\\theta-1}\\bar v^{\\theta-1}\\big(\\theta-1+S\\big),\\ S=\\bar u^\\theta+\\bar v^\\theta-\\bar u^\\theta\\bar v^\\theta")
.LATEX_h <- list(
  indep = "\\partial_u C=v,\\quad \\partial_v C=u",
  fgm = "\\partial_u C(u,v)=v\\,[1+\\theta(1-2u)(1-v)]",
  gaussian = "\\partial_u C(u,v)=\\Phi\\Big(\\frac{b-\\rho a}{\\sqrt{1-\\rho^2}}\\Big)",
  t = "\\partial_u C(u,v)=T_{\\nu+1}\\Big(\\frac{b-\\rho a}{\\sqrt{(\\nu+a^2)(1-\\rho^2)/(\\nu+1)}}\\Big)",
  clayton = "\\partial_u C(u,v)=u^{-\\theta-1}\\big(u^{-\\theta}+v^{-\\theta}-1\\big)^{-1/\\theta-1}",
  gumbel = "\\partial_u C(u,v)=\\frac{C(u,v)}{u}\\,\\tilde u^{\\theta-1}S^{1/\\theta-1}",
  frank = "\\partial_u C(u,v)=\\frac{e^{-\\theta u}(e^{-\\theta v}-1)}{(e^{-\\theta}-1)+(e^{-\\theta u}-1)(e^{-\\theta v}-1)}",
  joe = "\\partial_u C(u,v)=S^{1/\\theta-1}\\,\\bar u^{\\theta-1}\\,(1-\\bar v^{\\theta})")

# ---- the copula object ----------------------------------------------------------------

cop_spec <- function(family, par = NULL, rotation = 0) {
  info <- COP_FAMILIES[[family]]
  if (is.null(info)) stop("Unknown copula family: ", family, call. = FALSE)
  par <- cop_fix_par(family, par)
  rotation <- as.integer(rotation %||% 0)
  if (!isTRUE(info$rot)) rotation <- 0L
  if (!rotation %in% c(0L, 90L, 180L, 270L)) stop("rotation must be 0, 90, 180 or 270", call. = FALSE)
  base <- .FAMS[[family]]
  p1_def <- if (length(par) >= 1) par[1] else 0
  p2_def <- if (length(par) >= 2) par[2] else NA_real_
  ev <- function(what, u, v, p1 = NULL) {
    n <- max(length(u), length(v), length(p1))
    u <- rep_len(u, n); v <- rep_len(v, n)
    p <- .clamp_p1(family, rep_len(if (is.null(p1)) p1_def else p1, n))
    .rot_eval(base, rotation, what, u, v, p, p2_def)
  }
  obj <- list(family = family, par = par, rotation = rotation, info = info,
    label = if (rotation == 0L) info$label else sprintf("%s (%d\u00b0)", info$label, rotation),
    cdf  = function(u, v, p1 = NULL) ev("cdf", u, v, p1),
    pdf  = function(u, v, p1 = NULL) ev("pdf", u, v, p1),
    dCdu = function(u, v, p1 = NULL) ev("dCdu", u, v, p1),
    dCdv = function(u, v, p1 = NULL) ev("dCdv", u, v, p1))
  # inverse conditional distributions (used by simulation and by the vine)
  obj$inv_dCdu <- function(u, w, p1 = NULL) {   # solve dC/du(u, v) = w for v
    n <- max(length(u), length(w), length(p1)); u <- rep_len(u, n); w <- rep_len(w, n)
    p1 <- if (is.null(p1)) NULL else rep_len(p1, n)
    .bisect_inv(function(t) obj$dCdu(u, t, p1), w)
  }
  obj$inv_dCdv <- function(v, w, p1 = NULL) {   # solve dC/dv(u, v) = w for u
    n <- max(length(v), length(w), length(p1)); v <- rep_len(v, n); w <- rep_len(w, n)
    p1 <- if (is.null(p1)) NULL else rep_len(p1, n)
    .bisect_inv(function(t) obj$dCdv(t, v, p1), w)
  }
  sgn <- if (rotation %in% c(90L, 270L)) -1 else 1
  obj$tau <- function() sgn * .tau_base(family, par)
  obj$rho_s <- function() sgn * .rho_base(obj0 <- list(family = family, par = par,
    pdf = function(u, v) ev0("pdf", u, v), cdf = function(u, v) ev0("cdf", u, v)))
  ev0 <- function(what, u, v) {  # un-rotated evaluation (rotation handled by the sign)
    n <- max(length(u), length(v)); u <- rep_len(u, n); v <- rep_len(v, n)
    .rot_eval(base, 0L, what, u, v, rep_len(p1_def, n), p2_def)
  }
  obj$tail <- function() {
    tl <- .tail_base(family, par)
    if (rotation == 180L) tl <- c(lower = tl[["upper"]], upper = tl[["lower"]])
    if (rotation %in% c(90L, 270L)) tl <- c(lower = NA_real_, upper = NA_real_)
    tl
  }
  obj$sim <- function(n) {
    if (family == "gaussian") {
      z1 <- rnorm(n); z2 <- rnorm(n)
      return(cbind(pnorm(z1), pnorm(par[1] * z1 + sqrt(1 - par[1]^2) * z2)))
    }
    if (family == "t") {
      z1 <- rnorm(n); z2 <- rnorm(n); w <- sqrt(rchisq(n, par[2]) / par[2])
      return(cbind(pt(z1 / w, par[2]), pt((par[1] * z1 + sqrt(1 - par[1]^2) * z2) / w, par[2])))
    }
    u <- runif(n); w <- runif(n)
    cbind(u, obj$inv_dCdu(u, w))
  }
  obj$latex <- function() {
    rot <- switch(as.character(rotation), "0" = NULL,
      "90" = "C_{90}(u,v)=v-C(1-u,v)\\ \\text{(rotated by }90^\\circ\\text{)}",
      "180" = "C_{180}(u,v)=u+v-1+C(1-u,1-v)\\ \\text{(survival copula)}",
      "270" = "C_{270}(u,v)=u-C(u,1-v)\\ \\text{(rotated by }270^\\circ\\text{)}")
    list(C = .LATEX_C[[family]], c = .LATEX_c[[family]], h = .LATEX_h[[family]], rotation = rot, restr = info$restr)
  }
  class(obj) <- "copspec"
  obj
}

# Parameter of the conditional copula as a function of the PIT v of the conditioning variable.
# slope = 0 is the simplifying assumption (constant parameter).
cond_par_fun <- function(family, p_center, slope = 0) {
  # simplifying assumption (slope = 0): the conditional copula parameter is exactly constant
  if (isTRUE(all.equal(slope, 0))) return(function(v) rep(p_center, length(v)))
  s <- function(v) 2 * v - 1
  switch(family,
    fgm = , gaussian = , t = { e0 <- atanh(max(min(p_center, 0.995), -0.995)); function(v) tanh(e0 + slope * s(v)) },
    clayton = { e0 <- log(max(p_center, 1e-3)); function(v) exp(e0 + slope * s(v)) },
    gumbel = , joe = { e0 <- log(max(p_center - 1, 1e-3)); function(v) 1 + exp(e0 + slope * s(v)) },
    frank = function(v) p_center * exp(slope * s(v)),
    indep = function(v) rep(0, length(v)),
    stop("unsupported family"))
}

# ---- trivariate D-vine X - Z - Y (Equation 2.2 of the dissertation) -----------------------
# f(x,y,z) = f_X f_Y f_Z * c_XZ(F_X,F_Z) * c_YZ(F_Y,F_Z) * c_{XY|Z}(F_{X|Z}(x|z), F_{Y|Z}(y|z) | z)
vine3 <- function(mx, my, mz, cxz, cyz, cxy, slope = 0) {
  pfun <- cond_par_fun(cxy$family, cxy$par[1], slope)
  parts <- function(x, y, z) {
    ux <- mx$p(x); uy <- my$p(y); uz <- mz$p(z)
    a <- cxz$dCdv(ux, uz)      # F_{X|Z}(x|z)
    b <- cyz$dCdv(uy, uz)      # F_{Y|Z}(y|z)
    list(fx = mx$d(x), fy = my$d(y), fz = mz$d(z), ux = ux, uy = uy, uz = uz, a = a, b = b,
         c_xz = cxz$pdf(ux, uz), c_yz = cyz$pdf(uy, uz), c_xy_z = cxy$pdf(a, b, p1 = pfun(uz)))
  }
  dens <- function(x, y, z) { P <- parts(x, y, z); P$fx * P$fy * P$fz * P$c_xz * P$c_yz * P$c_xy_z }
  sim <- function(n) {
    uz <- runif(n); a <- runif(n); w <- runif(n)
    b <- cxy$inv_dCdu(a, w, p1 = pfun(uz))
    ux <- cxz$inv_dCdv(uz, a); uy <- cyz$inv_dCdv(uz, b)
    data.frame(X = mx$q(ux), Y = my$q(uy), Z = mz$q(uz))
  }
  list(mx = mx, my = my, mz = mz, cxz = cxz, cyz = cyz, cxy = cxy, slope = slope, pfun = pfun,
       parts = parts, dens = dens, sim = sim, simplified = isTRUE(all.equal(slope, 0)))
}

# Mass of the naive product c_XY * c_XZ * c_YZ over the unit cube: generally NOT 1 (not a valid copula density)
naive_product_mass <- function(cxy, cxz, cyz, N = 28) {
  g <- gl_rule(N)
  idx <- expand.grid(i = seq_len(N), j = seq_len(N), k = seq_len(N))
  ux <- g$x[idx$i]; uy <- g$x[idx$j]; uz <- g$x[idx$k]
  w <- g$w[idx$i] * g$w[idx$j] * g$w[idx$k]
  sum(w * cxy$pdf(ux, uy) * cxz$pdf(ux, uz) * cyz$pdf(uy, uz))
}
