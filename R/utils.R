# utils.R -- numerical helpers, palette and formatting (no Shiny dependency)

`%||%` <- function(a, b) if (is.null(a)) b else a

# Colour code used across the whole application:
# observational = blue, interventional = red, X teal, Y amber, Z violet (latent)
LAB <- list(
  obs = "#2d5bd1", do = "#d1495b", x = "#0f8b8d", y = "#d98a1c", z = "#7a4fd0",
  ink = "#14202e", mute = "#5b6b7c", rule = "#d5dce4", paper = "#f4f6f8",
  ok = "#2e7d5b", warn = "#b7791f", bad = "#b3261e", band = "rgba(45,91,209,0.16)"
)

clip01 <- function(u, eps = 1e-12) pmin(pmax(u, eps), 1 - eps)

# Gauss-Legendre rule on (0,1) via the Golub-Welsch algorithm (cached)
gl_rule <- local({
  cache <- list()
  function(n) {
    key <- as.character(n)
    if (!is.null(cache[[key]])) return(cache[[key]])
    i <- seq_len(n - 1)
    b <- i / sqrt(4 * i^2 - 1)
    J <- matrix(0, n, n)
    J[cbind(i, i + 1)] <- b
    J[cbind(i + 1, i)] <- b
    e <- eigen(J, symmetric = TRUE)
    ord <- order(e$values)
    t <- e$values[ord]
    w <- 2 * e$vectors[1, ord]^2
    res <- list(x = (t + 1) / 2, w = w / 2)
    cache[[key]] <<- res
    res
  }
})

# Fixed-order quadrature of a vectorised f over (0,1)
quad01 <- function(f, n = 128) {
  r <- gl_rule(n)
  sum(r$w * f(r$x))
}

# Adaptive integral over (0,1); returns value, status and method. Never silent about failure.
int01 <- function(f, rel.tol = 1e-9, subdivisions = 500L) {
  res <- tryCatch(
    stats::integrate(f, 0, 1, rel.tol = rel.tol, subdivisions = subdivisions, stop.on.error = FALSE),
    error = function(e) NULL
  )
  if (!is.null(res) && identical(res$message, "OK") && is.finite(res$value))
    return(list(value = res$value, error = res$abs.error, ok = TRUE, method = "adaptive quadrature"))
  nodes <- gl_rule(400)
  fx <- tryCatch(f(nodes$x), error = function(e) rep(NA_real_, length(nodes$x)))
  if (any(!is.finite(fx)))
    return(list(value = NA_real_, error = NA_real_, ok = FALSE, method = "failed (non-finite integrand)"))
  list(value = sum(nodes$w * fx), error = NA_real_, ok = FALSE, method = "Gauss-Legendre (fallback)")
}

# Integral of |h| over (0,1) splitting at the sign changes of h (removes the kink error)
int01_abs <- function(h, grid_n = 1201L) {
  v <- seq(0, 1, length.out = grid_n)[-c(1, grid_n)]
  hv <- tryCatch(h(v), error = function(e) rep(NA_real_, length(v)))
  if (any(!is.finite(hv))) return(int01(function(t) abs(h(t))))
  s <- sign(hv)
  idx <- which(s[-1] * s[-length(s)] < 0)
  roots <- vapply(idx, function(i) {
    tryCatch(stats::uniroot(h, c(v[i], v[i + 1]), tol = 1e-13)$root,
             error = function(e) mean(c(v[i], v[i + 1])))
  }, numeric(1))
  br <- sort(unique(c(0, roots, 1)))
  tot <- 0
  ok <- TRUE
  for (k in seq_len(length(br) - 1)) {
    a <- br[k]; b <- br[k + 1]
    if (b - a < 1e-14) next
    r <- tryCatch(stats::integrate(function(t) abs(h(t)), a, b, rel.tol = 1e-10,
                                   subdivisions = 300L, stop.on.error = FALSE), error = function(e) NULL)
    if (is.null(r) || !identical(r$message, "OK") || !is.finite(r$value)) {
      g <- gl_rule(200)
      val <- sum(g$w * abs(h(a + (b - a) * g$x))) * (b - a)
      ok <- FALSE
      tot <- tot + val
    } else tot <- tot + r$value
  }
  list(value = tot, error = NA_real_, ok = ok, method = "adaptive quadrature split at sign changes")
}

fmt_num <- function(x, digits = 4) {
  if (is.null(x) || length(x) == 0) return("undefined")
  vapply(x, function(v) {
    if (is.na(v)) "undefined"
    else if (is.infinite(v)) if (v > 0) "+\u221e" else "\u2212\u221e"
    else format(round(v, digits), nsmall = 0, trim = TRUE, scientific = FALSE)
  }, character(1))
}

# Lightweight status object used everywhere a quantity may be unavailable
status_obj <- function(value = NA_real_, status = "ok", note = "") {
  list(value = value, status = status, note = note)
}

# Run `expr` with a fixed seed and restore the caller's RNG state afterwards
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  })
  set.seed(seed)
  force(expr)
}

# memoise a function of a scalar numeric argument (vector calls pass through)
memo_scalar <- function(f) {
  cache <- new.env(parent = emptyenv())
  function(x) {
    if (length(x) != 1L) return(f(x))
    k <- format(x, digits = 17)
    if (!is.null(cache[[k]])) return(cache[[k]])
    val <- f(x); assign(k, val, envir = cache); val
  }
}

# keep a treatment-level slider consistent with the active model's x range (kept inside the support)
sync_x_slider <- function(session, id, m, current = NULL) {
  r <- unname(as.numeric(m$x_range())); d <- diff(r); lo <- signif(r[1] + 0.01 * d, 3); hi <- signif(r[2] - 0.01 * d, 3)
  if (!is.null(current)) current <- unname(as.numeric(current))
  val <- if (is.null(current) || is.na(current) || current < lo || current > hi) signif(mean(r), 3) else current
  updateSliderInput(session, id, min = unname(lo), max = unname(hi), value = unname(val), step = unname(signif((hi - lo) / 200, 2)))
}

# standard guard used by the analysis modules
need_model <- function(am) {
  m <- am$model()
  validate(need(!is.null(m), am$msg() %||% "The model specification is not valid; check the parameters."))
  m
}
