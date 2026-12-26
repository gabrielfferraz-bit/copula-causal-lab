# dag_utils.R -- small DAG toolkit for the guided lessons (no external dependency):
# parents/children/ancestors/descendants, cycle detection, path enumeration, d-separation, backdoor criterion.

dag_make <- function(edges, nodes = NULL) {
  if (is.character(edges)) { sp <- strsplit(edges, "->", fixed = TRUE); e <- data.frame(from = vapply(sp, `[`, "", 1), to = vapply(sp, `[`, "", 2), stringsAsFactors = FALSE) }
  else e <- data.frame(from = character(), to = character(), stringsAsFactors = FALSE)
  structure(list(nodes = nodes %||% unique(c(e$from, e$to)), edges = e), class = "dag")
}
dag_parents  <- function(g, v) g$edges$from[g$edges$to == v]
dag_children <- function(g, v) g$edges$to[g$edges$from == v]
.dag_closure <- function(step, v) {
  out <- character(); frontier <- v
  repeat { nxt <- setdiff(unique(unlist(lapply(frontier, step))), out); if (!length(nxt)) break; out <- c(out, nxt); frontier <- nxt }
  out
}
dag_descendants <- function(g, v) .dag_closure(function(u) dag_children(g, u), v)
dag_ancestors   <- function(g, v) .dag_closure(function(u) dag_parents(g, u), v)

# a cycle as a node sequence (first node repeated at the end) or NULL when the graph is acyclic
dag_find_cycle <- function(g) {
  state <- setNames(rep(0L, length(g$nodes)), g$nodes); stack <- character(); found <- NULL
  visit <- function(u) {
    if (!is.null(found)) return(invisible())
    state[[u]] <<- 1L; stack <<- c(stack, u)
    for (w in dag_children(g, u)) {
      if (!is.null(found)) break
      if (state[[w]] == 1L) { i <- match(w, stack); found <<- c(stack[i:length(stack)], w) }
      else if (state[[w]] == 0L) visit(w)
    }
    stack <<- stack[-length(stack)]; state[[u]] <<- 2L
  }
  for (u in g$nodes) if (state[[u]] == 0L) visit(u)
  found
}
dag_is_acyclic <- function(g) is.null(dag_find_cycle(g))

dag_directed_paths <- function(g, from, to) {
  out <- list()
  rec <- function(path) { u <- path[length(path)]
    if (u == to) { out[[length(out) + 1]] <<- path; return(invisible()) }
    for (w in setdiff(dag_children(g, u), path)) rec(c(path, w)) }
  rec(from); out
}

# all simple undirected paths a ... b; dirs[i] = "->" if the edge points from nodes[i] to nodes[i+1], else "<-"
dag_paths <- function(g, a, b) {
  out <- list()
  nb <- function(u) rbind(if (length(dag_children(g, u))) data.frame(w = dag_children(g, u), d = "->", stringsAsFactors = FALSE),
                          if (length(dag_parents(g, u))) data.frame(w = dag_parents(g, u), d = "<-", stringsAsFactors = FALSE))
  rec <- function(nodes, dirs) { u <- nodes[length(nodes)]
    if (u == b) { out[[length(out) + 1]] <<- list(nodes = nodes, dirs = dirs); return(invisible()) }
    N <- nb(u); if (is.null(N)) return(invisible())
    for (i in seq_len(nrow(N))) if (!(N$w[i] %in% nodes)) rec(c(nodes, N$w[i]), c(dirs, N$d[i])) }
  rec(a, character()); out
}
dag_path_label <- function(p) {
  s <- p$nodes[1]
  for (i in seq_along(p$dirs)) s <- paste(s, if (p$dirs[i] == "->") "\u2192" else "\u2190", p$nodes[i + 1])
  s
}
dag_path_edges <- function(p) vapply(seq_along(p$dirs), function(i) if (p$dirs[i] == "->") paste0(p$nodes[i], "->", p$nodes[i + 1]) else paste0(p$nodes[i + 1], "->", p$nodes[i]), "")
dag_path_kind <- function(p) { if (all(p$dirs == "->")) "causal" else if (p$dirs[1] == "<-") "backdoor" else "other" }

dag_path_open <- function(g, p, S = character()) {
  k <- length(p$nodes); if (k <= 2) return(TRUE)
  for (i in 2:(k - 1)) {
    v <- p$nodes[i]; collider <- p$dirs[i - 1] == "->" && p$dirs[i] == "<-"
    if (collider) { if (!(v %in% S || any(dag_descendants(g, v) %in% S))) return(FALSE) }
    else if (v %in% S) return(FALSE)
  }
  TRUE
}
dag_d_separated <- function(g, a, b, S = character()) !any(vapply(dag_paths(g, a, b), function(p) dag_path_open(g, p, S), TRUE))

# Backdoor criterion (Pearl, Glymour & Jewell 2016, Def. 3.3.1): no node of S is a descendant of X and S blocks every path
# between X and Y that contains an arrow into X. Returns every path with its status plus the reasons for failure.
dag_backdoor <- function(g, x, y, S = character()) {
  desc <- dag_descendants(g, x); offenders <- intersect(S, desc)
  P <- dag_paths(g, x, y)
  rows <- lapply(P, function(p) { kind <- dag_path_kind(p)
    data.frame(path = dag_path_label(p), kind = kind, open_empty = dag_path_open(g, p, character()), open_S = dag_path_open(g, p, S), stringsAsFactors = FALSE) })
  tab <- if (length(rows)) do.call(rbind, rows) else data.frame(path = character(), kind = character(), open_empty = logical(), open_S = logical())
  bd <- tab$kind == "backdoor"
  open_bd <- tab$path[bd & tab$open_S]
  opened_by_S <- tab$path[bd & !tab$open_empty & tab$open_S]
  list(valid = length(offenders) == 0 && length(open_bd) == 0, descendants_in_S = offenders, open_backdoor = open_bd, opened_by_conditioning = opened_by_S,
       paths = tab, path_objects = P, S = S)
}
# all valid adjustment sets among the candidates
dag_valid_sets <- function(g, x, y, candidates) {
  out <- list()
  for (k in 0:length(candidates)) if (k == 0) { if (dag_backdoor(g, x, y, character())$valid) out[[length(out) + 1]] <- character() }
    else for (S in combn(candidates, k, simplify = FALSE)) if (dag_backdoor(g, x, y, S)$valid) out[[length(out) + 1]] <- S
  out
}

# ---- linear Gaussian structural models (for numerical demonstrations of adjustment) ----------------
# coefs: named numeric "from->to"; every variable has an independent N(0, sd^2) disturbance
lin_sem <- function(g, coefs, sd = 1) {
  p <- length(g$nodes); B <- matrix(0, p, p, dimnames = list(g$nodes, g$nodes))
  for (e in names(coefs)) { s <- strsplit(e, "->", fixed = TRUE)[[1]]; B[s[2], s[1]] <- coefs[[e]] }
  A <- solve(diag(p) - B); D <- diag(rep_len(sd, p)^2, p)
  Sigma <- A %*% D %*% t(A); dimnames(Sigma) <- list(g$nodes, g$nodes)
  list(B = B, A = A, Sigma = Sigma)
}
lin_total_effect <- function(sem, x, y) sem$A[y, x]
lin_adjusted_coef <- function(sem, x, y, S = character()) { W <- c(x, S); unname(solve(sem$Sigma[W, W, drop = FALSE], sem$Sigma[W, y])[1]) }
