# learn_helpers.R -- UI building blocks for the guided causal-reasoning module:
# section cards, tooltips, progressive steppers, quizzes and animated SVG DAGs (state is switched client-side via CSS classes).

LEARN_TAGS <- c(intuition = "Intuition", graph = "Graphical representation", math = "Mathematical formulation",
                experiment = "Interactive experiment", dissertation = "Connection to the dissertation", source = "Sources")

lcard <- function(kind, title = NULL, ...) {
  div(class = paste0("lcard lcard-", kind), span(class = "lcard-tag", LEARN_TAGS[[kind]]), if (!is.null(title)) h5(title), ...)
}
term <- function(text, def) span(class = "term", tabindex = 0, `data-def` = def, text)
mjx <- function(tex) HTML(sprintf("\\(%s\\)", tex))          # inline math
mjxd <- function(tex) HTML(sprintf("\\[%s\\]", tex))         # display math
# coloured inline factor: kind = z / x / y / obs / do
fx <- function(tex, kind) {
  col <- switch(kind, z = LAB$z, x = LAB$x, y = LAB$y, obs = LAB$obs, do = LAB$do, inv = LAB$ok, LAB$ink)
  span(style = sprintf("color:%s;font-weight:600;", col), HTML(sprintf("\\(%s\\)", tex)))
}

stepper_ui <- function(ns, id, steps, start = 1) {
  btn <- function(act, lab, cls = "btn-outline-secondary") tags$button(type = "button", class = paste("btn btn-sm", cls), `data-stepper` = ns(id), `data-stepper-act` = act, lab)
  div(id = ns(id), class = "stepper", `data-current` = start, `data-start` = start, `data-input` = ns(paste0(id, "_step")),
    div(class = "stepper-ctrl", btn("prev", "\u2190 Back"), btn("next", "Next step \u2192", "btn-primary"), btn("all", "Show all"), btn("reset", "Restart"), span(class = "stepper-count", paste0(start, " / ", length(steps)))),
    lapply(seq_along(steps), function(i) div(class = "step", `data-step` = i, span(class = paste("op", steps[[i]]$cls), steps[[i]]$op), steps[[i]]$body)))
}

quiz_ui <- function(ns, id, question, choices) {
  div(class = "quiz", div(class = "quiz-q", HTML(question)),
    radioButtons(ns(paste0(id, "_ans")), NULL, choices = choices, selected = character(0)),
    actionButton(ns(paste0(id, "_chk")), "Check my answer", class = "btn-outline-primary btn-sm"), uiOutput(ns(paste0(id, "_fb"))))
}
# explain: named list (option key -> explanation text). Feedback always explains the chosen option.
quiz_server <- function(input, output, id, correct, explain, state) {
  last <- reactiveVal(NULL)
  observeEvent(input[[paste0(id, "_chk")]], { a <- input[[paste0(id, "_ans")]]; req(a); last(a); state$quiz[[id]] <- identical(a, correct) })
  output[[paste0(id, "_fb")]] <- renderUI({ a <- last(); if (is.null(a)) return(NULL)
    ok <- identical(a, correct)
    div(class = paste("quiz-fb", if (ok) "good" else "bad"), withMathJax(HTML(paste0("<b>", if (ok) "Correct. " else "Not quite. ", "</b>", explain[[a]],
      if (!ok) paste0("<br><i>Answer:</i> ", explain[[correct]]) else "")))) })
}

# ---- animated SVG DAG -----------------------------------------------------------------------------------------------
.sv <- function(name, ...) htmltools::tag(name, list(...))
dag_svg <- function(id, nodes, edges, input_id = NULL, width = 560, height = 320, r = 27, mech = NULL, label = "Causal graph") {
  nodes <- as.data.frame(nodes, stringsAsFactors = FALSE)
  if (!"label" %in% names(nodes)) nodes$label <- nodes$name
  for (col in c("sub", "tip")) if (!col %in% names(nodes)) nodes[[col]] <- ""
  if (!"latent" %in% names(nodes)) nodes$latent <- FALSE
  if (!"clickable" %in% names(nodes)) nodes$clickable <- TRUE
  if (!"role" %in% names(nodes)) nodes$role <- "o"
  if (!"init" %in% names(nodes)) nodes$init <- ""
  if (!is.null(mech) && !"init" %in% names(mech)) mech$init <- ""
  .stcls <- function(x) if (!is.null(x) && !is.na(x) && nzchar(x)) paste0("st-", strsplit(x, " ", fixed = TRUE)[[1]], collapse = " ") else ""
  edges <- as.data.frame(edges, stringsAsFactors = FALSE)
  if (!"curve" %in% names(edges)) edges$curve <- 0
  if (!"clickable" %in% names(edges)) edges$clickable <- TRUE
  for (col in c("init", "tip")) if (!col %in% names(edges)) edges[[col]] <- ""
  centers <- list(); shape <- list()
  for (i in seq_len(nrow(nodes))) { centers[[nodes$name[i]]] <- c(nodes$x[i], nodes$y[i]); shape[[nodes$name[i]]] <- list(type = "circle", r = r) }
  if (!is.null(mech)) for (i in seq_len(nrow(mech))) { centers[[mech$name[i]]] <- c(mech$x[i], mech$y[i]); shape[[mech$name[i]]] <- list(type = "rect", w = mech$w[i], h = mech$h[i]) }
  boundary <- function(nm, u) { s <- shape[[nm]]; if (s$type == "circle") s$r + 5 else min((s$w / 2) / max(abs(u[1]), 1e-9), (s$h / 2) / max(abs(u[2]), 1e-9)) + 4 }
  edge_el <- lapply(seq_len(nrow(edges)), function(i) {
    a <- centers[[edges$from[i]]]; b <- centers[[edges$to[i]]]; d <- b - a; L <- sqrt(sum(d^2)); u <- d / L; cv <- edges$curve[i]
    ctrl <- if (cv != 0) (a + b) / 2 + c(-u[2], u[1]) * cv else NULL
    ua <- if (is.null(ctrl)) u else (ctrl - a) / sqrt(sum((ctrl - a)^2)); ub <- if (is.null(ctrl)) u else (b - ctrl) / sqrt(sum((b - ctrl)^2))
    S <- a + ua * boundary(edges$from[i], ua); E <- b - ub * boundary(edges$to[i], ub)
    B <- E - 13 * ub; nr <- c(-ub[2], ub[1]); P1 <- B + 6.5 * nr; P2 <- B - 6.5 * nr
    shaft <- if (is.null(ctrl)) sprintf("M %.1f %.1f L %.1f %.1f", S[1], S[2], B[1], B[2]) else sprintf("M %.1f %.1f Q %.1f %.1f %.1f %.1f", S[1], S[2], ctrl[1], ctrl[2], B[1], B[2])
    mid <- if (is.null(ctrl)) (S + E) / 2 else 0.25 * S + 0.5 * ctrl + 0.25 * E
    init <- if (nzchar(edges$init[i])) paste0("st-", strsplit(edges$init[i], " ", fixed = TRUE)[[1]], collapse = " ") else ""
    .sv("g", class = trimws(paste("edge", if (isTRUE(edges$clickable[i])) "clickable", init)), `data-edge` = paste0(edges$from[i], "->", edges$to[i]),
      if (nzchar(edges$tip[i])) .sv("title", edges$tip[i]), .sv("path", class = "hit", d = shaft), .sv("path", class = "shaft", d = shaft),
      .sv("polygon", class = "head", points = sprintf("%.1f,%.1f %.1f,%.1f %.1f,%.1f", E[1], E[2], P1[1], P1[2], P2[1], P2[2])),
      .sv("text", class = "cutmark", x = sprintf("%.1f", mid[1]), y = sprintf("%.1f", mid[2]), "\u2702")) })
  node_el <- lapply(seq_len(nrow(nodes)), function(i) { n <- nodes[i, ]
    .sv("g", class = trimws(paste("node", paste0("n-", n$role), if (isTRUE(n$latent)) "latent", if (isTRUE(n$clickable)) "clickable", .stcls(n$init))), `data-node` = n$name, transform = sprintf("translate(%.1f,%.1f)", n$x, n$y),
      if (nzchar(n$tip)) .sv("title", n$tip), .sv("circle", r = r, cx = 0, cy = 0),
      .sv("text", class = "nlabel", x = 0, y = 0, `text-anchor` = "middle", `dominant-baseline` = "central", n$label),
      if (nzchar(n$sub)) .sv("text", class = "nsub", x = 0, y = r + 17, `text-anchor` = "middle", style = "fill:#2c3a49;", n$sub)) })
  mech_el <- if (is.null(mech)) NULL else lapply(seq_len(nrow(mech)), function(i) { m <- mech[i, ]
    .sv("g", class = trimws(paste("mech", m$cls, .stcls(m$init))), `data-mech` = m$name, transform = sprintf("translate(%.1f,%.1f)", m$x - m$w / 2, m$y - m$h / 2),
      .sv("rect", width = m$w, height = m$h, rx = 8, style = sprintf("stroke:%s;", m$color)),
      .sv("text", class = "mlabel", x = m$w / 2, y = m$h / 2, `text-anchor` = "middle", `dominant-baseline` = "central", m$label),
      .sv("text", class = "lock", x = m$w / 2, y = m$h + 15, `text-anchor` = "middle", "unchanged")) })
  .sv("svg", id = id, class = "dag-svg", viewBox = sprintf("0 0 %d %d", as.integer(width), as.integer(height)), `data-input` = input_id, role = "img", `aria-label` = label,
      edge_el, mech_el, node_el)
}

dag_send <- function(session, svg_id, nodes = list(), edges = list(), mechs = list(), labels = NULL) {
  session$sendCustomMessage("dag-state", list(svg = svg_id, nodes = nodes, edges = edges, mechs = mechs, labels = labels))
}

# ---- node/edge layouts reused by several lessons ---------------------------------------------------------------------------
three_nodes <- function(z_label = "Z", x_label = "X", y_label = "Y", subs = c("", "", ""), latent_z = FALSE, tips = c("", "", "")) {
  data.frame(name = c("Z", "X", "Y"), x = c(280, 100, 460), y = c(62, 250, 250), label = c(z_label, x_label, y_label), sub = subs, role = c("z", "x", "y"),
             latent = c(latent_z, FALSE, FALSE), tip = tips, stringsAsFactors = FALSE)
}
