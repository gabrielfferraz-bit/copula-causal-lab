# learn_states.R -- pure functions returning the DAG states sent to the browser (and the factorization checks).
# They contain no Shiny code, so that every interactive change of a DAG can be tested directly.

.add <- function(lst, key, val) { lst[[key]] <- unique(c(lst[[key]], val)); lst }

# Lesson 1: scenario ("ice" has no arrow X -> Y, "conf" has one), mode ("obs"/"do"), highlighted path
l1_state <- function(scn, mode, hl = "none") {
  e <- list(); has_xy <- identical(scn, "conf")
  if (identical(mode, "do")) e <- .add(e, "Z->X", "cut")
  if (identical(hl, "causal") && has_xy) e <- .add(e, "X->Y", "causal")
  if (identical(hl, "back")) { e <- .add(e, "Z->X", "backdoor"); e <- .add(e, "Z->Y", "backdoor") }
  if (identical(hl, "assoc")) for (k in c("Z->X", "Z->Y", if (has_xy) "X->Y")) e <- .add(e, k, "highlight")
  list(nodes = list(), edges = e, labels = list(X = if (identical(mode, "do")) "do(X)" else "X"))
}

# Lesson 2: clicking a node or an edge of Z -> X, Z -> Y, X -> Y
L2_EDGES <- c("Z->X", "Z->Y", "X->Y")
l2_click_state <- function(click, edges = L2_EDGES) {
  g <- dag_make(edges); n <- list(); e <- list()
  if (identical(click$type, "node")) {
    v <- click$id; n <- .add(n, v, "selected")
    for (p in dag_parents(g, v)) { n <- .add(n, p, "parent"); e <- .add(e, paste0(p, "->", v), "parent") }
    for (ch in dag_children(g, v)) n <- .add(n, ch, "child")
    info <- list(type = "node", id = v, parents = dag_parents(g, v), children = dag_children(g, v), ancestors = dag_ancestors(g, v), descendants = dag_descendants(g, v))
  } else {
    s <- strsplit(click$id, "->", fixed = TRUE)[[1]]; e <- .add(e, click$id, "highlight"); n <- .add(n, s[1], "parent"); n <- .add(n, s[2], "child")
    info <- list(type = "edge", id = click$id, from = s[1], to = s[2])
  }
  list(nodes = n, edges = e, info = info)
}
l2_factor_state <- function(which) {
  n <- list(); e <- list()
  if (identical(which, "z")) n <- .add(n, "Z", "selected")
  if (identical(which, "x")) { n <- .add(n, "X", "selected"); n <- .add(n, "Z", "parent"); e <- .add(e, "Z->X", "parent") }
  if (identical(which, "y")) { n <- .add(n, "Y", "selected"); n <- .add(n, "X", "parent"); n <- .add(n, "Z", "parent"); e <- .add(e, "X->Y", "parent"); e <- .add(e, "Z->Y", "parent") }
  list(nodes = n, edges = e)
}
l2_cycle_state <- function(add) {
  if (!isTRUE(add)) return(list(nodes = list(), edges = list(`Y->Z` = "hidden"), cycle = NULL))
  g <- dag_make(c(L2_EDGES, "Y->Z")); cyc <- dag_find_cycle(g)
  e <- list(); if (!is.null(cyc)) for (i in seq_len(length(cyc) - 1)) e <- .add(e, paste0(cyc[i], "->", cyc[i + 1]), "cycle")
  list(nodes = list(), edges = e, cycle = cyc)
}

# Lesson 3: intervention switch and the step of the derivation
l3_state <- function(do, step = 1) {
  n <- list(); e <- list()
  if (isTRUE(do)) e <- .add(e, "Z->X", "cut") else if (step %in% 1:3) e <- .add(e, "Z->X", "highlight")
  if (step == 1) n <- .add(n, "X", "highlight")
  if (step == 2) n <- .add(n, "Z", "highlight")
  if (step == 3) { n <- .add(n, "Z", "highlight"); n <- .add(n, "X", "highlight") }
  if (step == 4) n <- .add(n, "Z", "selected")
  if (step == 5) { n <- .add(n, "Y", "selected"); e <- .add(e, "X->Y", "parent"); e <- .add(e, "Z->Y", "parent") }
  list(nodes = n, edges = e)
}

# Lesson 4: states from the backdoor check of a scenario and a chosen conditioning set
l4_states <- function(key, S = character()) {
  sc <- BACKDOOR_SCENARIOS[[key]]; g <- dag_make(sc$edges); chk <- dag_backdoor(g, "X", "Y", S)
  n <- list(); for (s in S) n <- .add(n, s, "conditioned")
  for (d in setdiff(dag_descendants(g, "X"), "Y")) n <- .add(n, d, "descendant")
  prio <- c(open = 3, causal = 2, blocked = 1); est <- character()
  tab <- chk$paths
  for (i in seq_along(chk$path_objects)) {
    kind <- tab$kind[i]; op <- tab$open_S[i]
    st <- if (kind == "backdoor") (if (op) "open" else "blocked") else if (kind == "causal") (if (op) "causal" else "blocked") else NA_character_
    if (is.na(st)) next
    for (ed in dag_path_edges(chk$path_objects[[i]])) if (is.na(est[ed]) || prio[[st]] > prio[[est[[ed]]]]) est[ed] <- st
  }
  e <- as.list(est)
  list(nodes = n, edges = e, check = chk)
}

# Lesson 5: mechanism diagram. int in "none", "point", "stoch"
l5_state <- function(int) {
  rep <- !identical(int, "none")
  list(mechs = if (rep) list(MZ = "invariant", MY = "invariant", MX = "replaced") else list(),
       edges = if (rep) list(`Z->MX` = "cut") else list(),
       labels = list(MX = switch(int, point = "X = x\u2080", stoch = "X ~ f_X", "f(x | z)")))
}

# Lesson 6: the arrow Z -> X is removed from step 2 on (the intervention (X-down))
l6_state <- function(step) {
  e <- list(); n <- list()
  if (step >= 2) e <- .add(e, "Z->X", "cut")
  if (step == 2) n <- .add(n, "X", "highlight")
  if (step == 4) n <- .add(n, "Z", "highlight")
  if (step == 5) { n <- .add(n, "Z", "highlight"); n <- .add(n, "X", "highlight") }
  list(nodes = n, edges = e)
}

# value of the factorization along an ordering at a cell (x, y, z) of a discrete joint J[x,y,z]
disc_fact_cell <- function(J, order, x, y, z) {
  xs <- as.character(x); ys <- as.character(y); zs <- as.character(z)
  mx <- apply(J, 1, sum); my <- apply(J, 2, sum); mz <- apply(J, 3, sum); Jxz <- apply(J, c(1, 3), sum); Jxy <- apply(J, c(1, 2), sum)
  switch(order,
    zxy = mz[[zs]] * (Jxz[xs, zs] / mz[[zs]]) * (J[xs, ys, zs] / Jxz[xs, zs]),
    xzy = mx[[xs]] * (Jxz[xs, zs] / mx[[xs]]) * (J[xs, ys, zs] / Jxz[xs, zs]),
    yxz = my[[ys]] * (Jxy[xs, ys] / my[[ys]]) * (J[xs, ys, zs] / Jxy[xs, ys]))
}
ORDER_INFO <- list(zxy = list(tex = "P(z)\\,P(x\\mid z)\\,P(y\\mid x,z)", arrows = "Z \u2192 X, Z \u2192 Y, X \u2192 Y"),
                   xzy = list(tex = "P(x)\\,P(z\\mid x)\\,P(y\\mid x,z)", arrows = "X \u2192 Z, X \u2192 Y, Z \u2192 Y"),
                   yxz = list(tex = "P(y)\\,P(x\\mid y)\\,P(z\\mid x,y)", arrows = "Y \u2192 X, Y \u2192 Z, X \u2192 Z"))

# Lesson 5 note: the three distinct objects of the (X-down) intervention in the linear-Gaussian model of lin2_spec
# (Z ~ N(0,1), X = aZ + e_X, Y = cX + bZ + e_Y). Returns the numbers displayed in the interface.
mixture_objects <- function(a, b, c, x, sx = 1, sy = 0.5, z0 = 0.5) {
  mod <- build_model(lin2_spec(a, b, c, sx, sy)); sdo <- sqrt(b^2 + sy^2)
  y0 <- c * x + sdo * c(-1, 0, 1)
  # (i) joint density at one point (x, y, z0): (X-down) versus f_X(x) times the point-intervention density f^{do(X=x)}(y,z)
  v0 <- mod$Z$p(z0); fz <- mod$Z$d(z0); yj <- c * x + b * z0
  joint_down <- mod$fy_xz(yj, x, v0) * mod$fx(x) * fz
  joint_point <- mod$fy_xz(yj, x, v0) * fz                      # f^{do(X=x)}(y,z) = f_Z(z) f(y | x,z)
  # (ii) conditional outcome density at x: integrate the (X-down) joint over z, divide by f_X(x); versus N(cx, b^2 + sy^2)
  cond_lhs <- vapply(y0, function(y) int01(function(v) mod$fy_xz(y, x, v) * mod$fx(x))$value / mod$fx(x), numeric(1))
  cond_rhs <- dnorm(y0, c * x, sdo)
  # (iii) marginal outcome density: mix the point-intervention outcome laws over f_X
  ym <- c(-1, 0, 1) * sqrt(c^2 * (a^2 + sx^2) + b^2 + sy^2)
  # X ~ N(0, a^2 + sx^2) in this model; mix over f_X on the probability scale u = F_X(x) with adaptive quadrature
  mix <- vapply(ym, function(y) int01(function(u) dnorm(y, c * qnorm(u, 0, sqrt(a^2 + sx^2)), sdo))$value, numeric(1))
  closed <- dnorm(ym, 0, sqrt(c^2 * (a^2 + sx^2) + b^2 + sy^2))
  list(x = x, z0 = z0, y_joint = yj, joint_down = joint_down, joint_point_times_fx = mod$fx(x) * joint_point,
       y_cond = y0, cond_lhs = cond_lhs, cond_rhs = cond_rhs, y_marg = ym, mix = mix, closed = closed)
}
