# distributions.R -- univariate marginal / noise distributions with moment bookkeeping

DIST_FAMILIES <- list(
  uniform     = list(label = "Uniform",     pars = c("min", "max"),         defaults = c(0, 1)),
  normal      = list(label = "Normal",      pars = c("mean", "sd"),         defaults = c(0, 1)),
  t           = list(label = "Student-t",   pars = c("df", "loc", "scale"), defaults = c(5, 0, 1)),
  cauchy      = list(label = "Cauchy",      pars = c("loc", "scale"),       defaults = c(0, 1)),
  logistic    = list(label = "Logistic",    pars = c("loc", "scale"),       defaults = c(0, 1)),
  exponential = list(label = "Exponential", pars = c("rate"),               defaults = c(1)),
  gamma       = list(label = "Gamma",       pars = c("shape", "rate"),      defaults = c(2, 1)),
  beta        = list(label = "Beta",        pars = c("shape1", "shape2"),   defaults = c(2, 2))
)
DIST_CHOICES <- setNames(names(DIST_FAMILIES), vapply(DIST_FAMILIES, function(z) z$label, ""))

dist_check <- function(family, p) {
  bad <- function(cond, msg) if (isTRUE(cond)) msg else NULL
  switch(family,
    uniform     = bad(!(p$min < p$max), "Uniform requires min < max."),
    normal      = bad(!(p$sd > 0), "Normal requires sd > 0."),
    t           = bad(!(p$df > 0 && p$scale > 0), "Student-t requires df > 0 and scale > 0."),
    cauchy      = bad(!(p$scale > 0), "Cauchy requires scale > 0."),
    logistic    = bad(!(p$scale > 0), "Logistic requires scale > 0."),
    exponential = bad(!(p$rate > 0), "Exponential requires rate > 0."),
    gamma       = bad(!(p$shape > 0 && p$rate > 0), "Gamma requires shape > 0 and rate > 0."),
    beta        = bad(!(p$shape1 > 0 && p$shape2 > 0), "Beta requires both shapes > 0."),
    "Unknown distribution family.")
}

# Returns a list with d, p, q, r, support, mean (NA if it does not exist) and mom_max:
# moments of order k exist iff k < mom_max.
make_dist <- function(family, par = NULL) {
  info <- DIST_FAMILIES[[family]]
  if (is.null(info)) stop("Unknown distribution family: ", family, call. = FALSE)
  p <- as.list(setNames(info$defaults, info$pars))
  if (length(par)) for (nm in names(par)) if (nm %in% info$pars && !is.null(par[[nm]]) && !is.na(par[[nm]])) p[[nm]] <- as.numeric(par[[nm]])
  err <- dist_check(family, p)
  if (!is.null(err)) stop(err, call. = FALSE)
  core <- switch(family,
    uniform = list(
      d = function(x) dunif(x, p$min, p$max), p = function(q) punif(q, p$min, p$max),
      q = function(u) qunif(u, p$min, p$max), r = function(n) runif(n, p$min, p$max),
      support = c(p$min, p$max), mean = (p$min + p$max) / 2, mom_max = Inf),
    normal = list(
      d = function(x) dnorm(x, p$mean, p$sd), p = function(q) pnorm(q, p$mean, p$sd),
      q = function(u) qnorm(u, p$mean, p$sd), r = function(n) rnorm(n, p$mean, p$sd),
      support = c(-Inf, Inf), mean = p$mean, mom_max = Inf),
    t = list(
      d = function(x) dt((x - p$loc) / p$scale, p$df) / p$scale,
      p = function(q) pt((q - p$loc) / p$scale, p$df),
      q = function(u) p$loc + p$scale * qt(u, p$df),
      r = function(n) p$loc + p$scale * rt(n, p$df),
      support = c(-Inf, Inf), mean = if (p$df > 1) p$loc else NA_real_, mom_max = p$df),
    cauchy = list(
      d = function(x) dcauchy(x, p$loc, p$scale), p = function(q) pcauchy(q, p$loc, p$scale),
      q = function(u) qcauchy(u, p$loc, p$scale), r = function(n) rcauchy(n, p$loc, p$scale),
      support = c(-Inf, Inf), mean = NA_real_, mom_max = 1),
    logistic = list(
      d = function(x) dlogis(x, p$loc, p$scale), p = function(q) plogis(q, p$loc, p$scale),
      q = function(u) qlogis(u, p$loc, p$scale), r = function(n) rlogis(n, p$loc, p$scale),
      support = c(-Inf, Inf), mean = p$loc, mom_max = Inf),
    exponential = list(
      d = function(x) dexp(x, p$rate), p = function(q) pexp(q, p$rate),
      q = function(u) qexp(u, p$rate), r = function(n) rexp(n, p$rate),
      support = c(0, Inf), mean = 1 / p$rate, mom_max = Inf),
    gamma = list(
      d = function(x) dgamma(x, p$shape, p$rate), p = function(q) pgamma(q, p$shape, p$rate),
      q = function(u) qgamma(u, p$shape, p$rate), r = function(n) rgamma(n, p$shape, p$rate),
      support = c(0, Inf), mean = p$shape / p$rate, mom_max = Inf),
    beta = list(
      d = function(x) dbeta(x, p$shape1, p$shape2), p = function(q) pbeta(q, p$shape1, p$shape2),
      q = function(u) qbeta(u, p$shape1, p$shape2), r = function(n) rbeta(n, p$shape1, p$shape2),
      support = c(0, 1), mean = p$shape1 / (p$shape1 + p$shape2), mom_max = Inf)
  )
  structure(c(core, list(family = family, params = p, label = info$label)), class = "dist")
}

moment_exists <- function(dist, k) k < dist$mom_max

# Window used ONLY for plotting (quantile based for infinite supports); never a theoretical support.
dist_range <- function(dist, eps = 0.005) {
  lo <- dist$support[1]; hi <- dist$support[2]
  unname(as.numeric(c(if (is.finite(lo)) lo else dist$q(eps), if (is.finite(hi)) hi else dist$q(1 - eps))))   # unnamed numeric pair
}

dist_summary <- function(dist) {
  p <- dist$params
  txt <- paste(sprintf("%s = %s", names(p), vapply(p, function(v) format(signif(v, 4)), "")), collapse = ", ")
  mean_txt <- if (is.na(dist$mean)) "does not exist" else format(signif(dist$mean, 4))
  sprintf("%s(%s); mean %s; moments of order k exist for k < %s", dist$label, txt, mean_txt,
          if (is.infinite(dist$mom_max)) "\u221e" else format(signif(dist$mom_max, 4)))
}

dist_latex <- function(dist) {
  switch(dist$family,
    uniform = list(pdf = "f(x)=\\frac{1}{b-a}\\,\\mathbf 1\\{a<x<b\\}", cdf = "F(x)=\\frac{x-a}{b-a},\\; a<x<b"),
    normal = list(pdf = "f(x)=\\frac{1}{\\sigma\\sqrt{2\\pi}}\\exp\\Big\\{-\\frac{(x-\\mu)^2}{2\\sigma^2}\\Big\\}", cdf = "F(x)=\\Phi\\big((x-\\mu)/\\sigma\\big)"),
    t = list(pdf = "f(x)=\\frac{1}{s}\\,t_\\nu\\big(\\tfrac{x-m}{s}\\big)", cdf = "F(x)=T_\\nu\\big(\\tfrac{x-m}{s}\\big)"),
    cauchy = list(pdf = "f(x)=\\frac{1}{\\pi s\\,[1+((x-m)/s)^2]}", cdf = "F(x)=\\tfrac12+\\tfrac1\\pi\\arctan\\big(\\tfrac{x-m}{s}\\big)"),
    logistic = list(pdf = "f(x)=\\frac{e^{-(x-m)/s}}{s\\,[1+e^{-(x-m)/s}]^2}", cdf = "F(x)=\\frac{1}{1+e^{-(x-m)/s}}"),
    exponential = list(pdf = "f(x)=\\lambda e^{-\\lambda x},\\; x\\ge 0", cdf = "F(x)=1-e^{-\\lambda x}"),
    gamma = list(pdf = "f(x)=\\frac{\\lambda^{k}}{\\Gamma(k)}x^{k-1}e^{-\\lambda x}", cdf = "F(x)=P(k,\\lambda x)\\;\\text{(regularised incomplete gamma)}"),
    beta = list(pdf = "f(x)=\\frac{x^{a-1}(1-x)^{b-1}}{B(a,b)}", cdf = "F(x)=I_x(a,b)\\;\\text{(regularised incomplete beta)}"))
}

# Compact TeX for a distribution, used inside equations
dist_tex <- function(dist) {
  p <- dist$params; f <- function(v) format(signif(v, 3), trim = TRUE)
  switch(dist$family,
    uniform = sprintf("\\mathrm{U}(%s,%s)", f(p$min), f(p$max)),
    normal = sprintf("\\mathrm{N}(%s,%s^2)", f(p$mean), f(p$sd)),
    t = sprintf("t_{%s}(\\text{loc}=%s,\\text{scale}=%s)", f(p$df), f(p$loc), f(p$scale)),
    cauchy = sprintf("\\mathrm{Cauchy}(%s,%s)", f(p$loc), f(p$scale)),
    logistic = sprintf("\\mathrm{Logistic}(%s,%s)", f(p$loc), f(p$scale)),
    exponential = sprintf("\\mathrm{Exp}(%s)", f(p$rate)),
    gamma = sprintf("\\mathrm{Gamma}(%s,%s)", f(p$shape), f(p$rate)),
    beta = sprintf("\\mathrm{Beta}(%s,%s)", f(p$shape1), f(p$shape2)))
}
