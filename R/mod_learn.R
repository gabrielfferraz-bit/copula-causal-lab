# mod_learn.R -- "Start here: learning to think causally": container, navigation, progress and the server of the lessons.

LEARN_TITLES <- c("Start here", "1  Seeing is not doing", "2  Bayesian networks", "3  Adjustment formula", "4  When to adjust", "5  Modularity", "6  To the dissertation", "7  Bridge")

mod_learn_ui <- function(id) {
  ns <- NS(id)
  panes <- lapply(0:7, function(k) tabPanelBody(paste0("l", k), div(class = if (k > 0) "lazy-math tex2jax_ignore" else NULL, get(paste0("learn_l", k, "_ui"))(ns))))
  div(class = "learn-wrap",
    uiOutput(ns("bar")),
    do.call(tabsetPanel, c(list(id = ns("tabs"), type = "hidden"), panes)),
    div(class = "nav-row", actionButton(ns("prev"), "\u2190 Previous lesson", class = "btn-outline-secondary"), actionButton(ns("next"), "Next lesson \u2192", class = "btn-primary")))
}

mod_learn_server <- function(id, shared) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    lesson <- reactiveVal(0L); visited <- reactiveVal(0L); state <- reactiveValues(quiz = list())
    go <- function(k) { k <- as.integer(max(0, min(7, k))); lesson(k); visited(union(visited(), k)); updateTabsetPanel(session, "tabs", selected = paste0("l", k)); session$sendCustomMessage("scroll-top", list()) }
    observeEvent(input$goto, go(input$goto)); observeEvent(input$start, go(1)); observeEvent(input[["next"]], go(lesson() + 1)); observeEvent(input$prev, go(lesson() - 1))
    observeEvent(input$skip, shared$goto <- list(tab = "Graphs", nonce = runif(1)))
    output$bar <- renderUI({ cur <- lesson(); vis <- visited()
      chips <- lapply(0:7, function(k) tags$button(type = "button", class = paste("lesson-chip", if (k == cur) "current", if (k %in% vis && k > 0) "done"),
        onclick = sprintf("Shiny.setInputValue('%s', %d, {priority:'event'})", ns("goto"), k), LEARN_TITLES[k + 1]))
      done <- length(setdiff(vis, 0L)); tagList(div(class = "lesson-bar", chips), div(class = "progress-rail", div(class = "progress-fill", style = sprintf("width:%d%%;", round(100 * done / 7)))),
        p(class = "hint", sprintf("Lessons visited: %d of 7. You can leave at any time; every other tab stays available.", done))) })
    send <- function(svg, st) dag_send(session, ns(svg), nodes = st$nodes %||% list(), edges = st$edges %||% list(), mechs = st$mechs %||% list(), labels = st$labels)
    Q <- function(id, correct, explain) quiz_server(input, output, id, correct, explain, state)
    mj <- function(...) withMathJax(...)

    ## ============================ Lesson 1 =====================================================================
    hl1 <- reactiveVal("none")
    observeEvent(input$l1_p_assoc, hl1("assoc")); observeEvent(input$l1_p_causal, hl1("causal")); observeEvent(input$l1_p_back, hl1("back"))
    l1_scn <- reactive(input$l1_scn %||% "ice"); l1_mode <- reactive(input$l1_mode %||% "obs")
    output$l1_svg <- renderUI({ scn <- l1_scn(); mode <- isolate(l1_mode())
      nodes <- three_nodes("Z", if (mode == "do") "do(X)" else "X", "Y", if (scn == "ice") c("Temperature", "Ice-cream sales", "Crime") else c("Common cause", "Treatment", "Outcome"),
        tips = c("Z: a common cause of X and Y", "X: the variable we observe or set", "Y: the outcome"))
      edges <- data.frame(from = c("Z", "Z", if (scn == "conf") "X"), to = c("X", "Y", if (scn == "conf") "Y"), init = c(if (mode == "do") "cut" else "", "", if (scn == "conf") ""), stringsAsFactors = FALSE)
      dag_svg(ns("l1_dag"), nodes, edges, input_id = ns("l1_click"), label = "Causal graph for lesson 1") })
    observeEvent(list(l1_mode(), hl1(), l1_scn()), { st <- l1_state(l1_scn(), l1_mode(), hl1()); send("l1_dag", st) }, ignoreInit = TRUE)
    output$l1_text <- renderUI({ scn <- l1_scn(); mode <- l1_mode()
      txt <- if (scn == "ice" && mode == "obs") "We observe high ice-cream sales. Hot days make people buy ice cream, and hot days also bring more crime, so high sales are evidence of a hot day, and through the temperature they change what we expect of crime. Sales and crime move together although ice cream does not cause crime."
        else if (scn == "ice") "We now set ice-cream sales ourselves, for example with a promotion that ignores the weather. The arrow Temperature \u2192 Ice cream is cut: temperature no longer decides the sales, so high sales are no longer evidence of a hot day. There is no arrow from sales to crime, so crime does not change."
        else if (mode == "obs") "Observing X = x selects units whose Z tends to be compatible with x. Whatever Z does to Y is then mixed into the association between X and Y, together with the direct effect of X."
        else "Setting X ourselves cuts Z \u2192 X: the value of X no longer carries information about Z. What remains in the comparison between values of X is the direct effect of X on Y."
      div(class = if (mode == "obs") "callout callout-info" else "callout", txt) })
    l1_p <- reactive({ scn <- l1_scn(); list(a = input$l1_a %||% 0.9, b = input$l1_b %||% 0.8, c = if (scn == "ice") 0 else (input$l1_c %||% 0.5), sx = input$l1_sx %||% 1) })
    output$l1_math <- renderUI({
      p <- l1_p()
      sl <- lin2_slopes(p$a, p$b, p$c, p$sx)
      f <- function(v) sprintf("%.3f", v)

      formula <- sprintf(
        paste0(
          "\\begin{aligned}",
          "\\mathbb E[Y\\mid X=x] &= ",
          "\\left(\\color{#2e7d5b}{c}+",
          "\\color{#7a4fd0}{\\frac{ba}{a^2+\\sigma_X^2}}\\right)x\\\\",
          "&= ",
          "\\left(\\color{#2e7d5b}{%s}+",
          "\\color{#7a4fd0}{%s}\\right)x=%s\\,x,\\\\[6pt]",
          "\\mathbb E[Y\\mid do(X=x)] &= ",
          "\\color{#2e7d5b}{c}\\,x=%s\\,x,\\\\",
          "\\mathbb E[Z\\mid X=x] &= ",
          "\\frac{a}{a^2+\\sigma_X^2}\\,x=%s\\,x,\\\\",
          "\\mathbb E[Z\\mid do(X=x)] &= 0",
          "\\end{aligned}"
        ),
        f(sl$causal),
        f(sl$backdoor),
        f(sl$obs),
        f(sl$do),
        f(lin2_EZ_given_x(p$a, p$sx, 1))
      )

      mj(tagList(
        div(class = "eq-block", mjxd(formula)),
        p(
          class = "hint",
          HTML(paste0(
            "The association is the sum of the ",
            "<span style='color:#2e7d5b;font-weight:600'>causal path X \u2192 Y</span>",
            " and the ",
            "<span style='color:#7a4fd0;font-weight:600'>backdoor path X \u2190 Z \u2192 Y</span>.")
          ))
        )
      )
    })
    output$l1_lines <- renderPlotly({ p <- l1_p(); sl <- lin2_slopes(p$a, p$b, p$c, p$sx); x <- seq(-3, 3, length.out = 61)
      plt_series(list(list(x = x, y = sl$obs * x, name = "E[Y | X = x]  (observe)", color = LAB$obs), list(x = x, y = sl$do * x, name = "E[Y | do(X = x)]  (set X)", color = LAB$do, dash = "dash")), "Mean of Y", "x", "mean of Y") })
    output$l1_z <- renderPlotly({ p <- l1_p(); x <- seq(-3, 3, length.out = 61)
      plt_series(list(list(x = x, y = lin2_EZ_given_x(p$a, p$sx, x), name = "E[Z | X = x]  (observe)", color = LAB$obs), list(x = x, y = rep(0, length(x)), name = "E[Z | do(X = x)] = E[Z]", color = LAB$do, dash = "dash")), "What each action tells us about Z", "x", "mean of Z") })
    Q("q1a", "b", list(a = "Association is not causation: temperature drives both variables, and the ban only cuts the arrow Temperature \u2192 Ice cream.",
      b = "Banning sales sets X by an external decision, and there is no arrow X \u2192 Y, so crime does not respond. The earlier association came from the backdoor path through temperature.",
      c = "Setting X does not remove information about temperature; it stops X from carrying any information about it."))
    Q("q1b", "b", list(a = "Not in general: the two coincide only when nothing else drives both X and Y (no open backdoor path).",
      b = "P(Y | do(X = x)) refers to the population in which the mechanism that produces X has been overridden.",
      c = "Selecting the units with X = x gives P(Y | X = x), which is contaminated by the causes of X."))

    ## ============================ Lesson 2 =====================================================================
    output$l2_svg <- renderUI({
      nodes <- three_nodes("Z", "X", "Y", c("", "", ""), tips = c("Z: no parents", "X: parent Z", "Y: parents X and Z"))
      edges <- data.frame(from = c("Z", "Z", "X", "Y"), to = c("X", "Y", "Y", "Z"), init = c("", "", "", "hidden"), curve = c(0, 0, 0, 0), stringsAsFactors = FALSE)
      dag_svg(ns("l2_dag"), nodes, edges, input_id = ns("l2_click"), label = "Directed acyclic graph for lesson 2") })
    sel2 <- reactiveVal(NULL)
    observeEvent(input$l2_click, { cl <- input$l2_click; st <- l2_click_state(cl); sel2(st$info); send("l2_dag", st); updateCheckboxInput(session, "l2_cycle", value = FALSE) })
    observeEvent(input$l2_cycle, { st <- l2_cycle_state(input$l2_cycle); if (isTRUE(input$l2_cycle)) { sel2(list(type = "cycle", cycle = st$cycle)); send("l2_dag", st) } else { sel2(NULL); send("l2_dag", st) } }, ignoreInit = TRUE)
    output$l2_info <- renderUI({ i <- sel2(); f <- function(v) if (length(v)) paste(v, collapse = ", ") else "none"
      if (is.null(i)) return(p(class = "hint", "Nothing selected yet. Click a node or an arrow."))
      if (i$type == "cycle") return(div(class = "alert-bad", HTML(sprintf("<b>Not a DAG.</b> The path %s is a directed cycle. A Bayesian network needs acyclicity so that parents can be ordered before children and the product decomposition exists.", paste(i$cycle, collapse = " \u2192 ")))))
      if (i$type == "node") return(tagList(p(HTML(sprintf("<b>Node %s.</b> Parents: %s. Children: %s.", i$id, f(i$parents), f(i$children)))), p(class = "hint", sprintf("Ancestors: %s. Descendants: %s.", f(i$ancestors), f(i$descendants)))))
      p(HTML(sprintf("<b>Arrow %s \u2192 %s.</b> %s is a parent of %s: it enters the mechanism that generates %s.", i$from, i$to, i$from, i$to, i$to))) })
    observeEvent(input$l2_f_z, send("l2_dag", l2_factor_state("z"))); observeEvent(input$l2_f_x, send("l2_dag", l2_factor_state("x"))); observeEvent(input$l2_f_y, send("l2_dag", l2_factor_state("y")))
    observeEvent(input$l2_stepper_step, { k <- input$l2_stepper_step; if (k >= 1) send("l2_dag", l2_factor_state(c("z", "x", "y")[min(k, 3)])) })
    l2_joint <- reactive(disc_joint(primer_drug_model(TRUE)$model %||% primer_drug_model(TRUE)))
    output$l2_fact <- renderUI({ o <- input$l2_order %||% "zxy"; info <- ORDER_INFO[[o]]
      mj(tagList(mjxd(sprintf("P(x,y,z)=%s", info$tex)), p(class = "hint", sprintf("Arrows of the complete DAG for this ordering: %s.", info$arrows)),
        if (o != "zxy") div(class = "callout", "Same probabilities, different arrows. The graph of the causal model is the first one only because of what we know about how the data arise, not because of the numbers."))) })
    output$l2_fact_tab <- renderTable({ o <- input$l2_order %||% "zxy"; J <- l2_joint(); rows <- list()
      for (x in 0:1) for (y in 0:1) for (z in 0:1) rows[[length(rows) + 1]] <- data.frame(`(x, y, z)` = sprintf("(%d, %d, %d)", x, y, z), `joint P(x,y,z)` = J[as.character(x), as.character(y), as.character(z)], `factorization` = disc_fact_cell(J, o, x, y, z), check.names = FALSE)
      d <- do.call(rbind, rows); d$`|difference|` <- format(abs(d[[2]] - d[[3]]), digits = 2, scientific = TRUE); d[[2]] <- round(d[[2]], 6); d[[3]] <- round(d[[3]], 6); d }, striped = TRUE, spacing = "s")
    output$l2_scatter <- renderPlotly({ a <- input$l2_a %||% 0.9; b <- input$l2_b %||% 0.8; cc <- input$l2_c %||% 0.5
      d <- with_seed(7, { z <- rnorm(600); x <- a * z + rnorm(600, 0, 0.7); data.frame(x = x, y = cc * x + b * z + rnorm(600, 0, 0.7), z = z) })
      plot_ly(d, x = ~x, y = ~y, type = "scatter", mode = "markers", marker = list(size = 5, color = ~z, colorscale = list(c(0, "#e9e0fa"), c(1, "#4a2a96")), showscale = TRUE, colorbar = list(title = "Z", thickness = 10), opacity = 0.75), hoverinfo = "x+y") |>
        lab_layout("Simulated data from the structural equations", "X", "Y", legend = FALSE) })
    Q("q2a", "b", list(a = "A factorization is a statement about probabilities; it does not establish causation.",
      b = "Right: the graph encodes the product decomposition, and reading the arrows causally needs extra assumptions.",
      c = "No independence between X and Y is needed; the factorization holds for any joint law compatible with the parent structure."))
    Q("q2b", "b", list(a = "A new arrow pointing back into Z closes a loop: the graph is no longer acyclic.",
      b = "Z \u2192 X \u2192 Y \u2192 Z is a directed cycle, so no ordering of parents before children exists.",
      c = "A collider needs two arrows pointing into the same node; here Z would receive only one."))

    ## ============================ Lesson 3 =====================================================================
    output$l3_svg <- renderUI({ nodes <- three_nodes("Z", "X", "Y", c("gender", "treatment", "recovery"))
      edges <- data.frame(from = c("Z", "Z", "X"), to = c("X", "Y", "Y"), init = c("highlight", "", ""), stringsAsFactors = FALSE)
      dag_svg(ns("l3_dag"), nodes, edges, input_id = ns("l3_click"), label = "Graph of the drug study") })
    observeEvent(list(input$l3_do, input$l3_stepper_step), send("l3_dag", l3_state(isTRUE(input$l3_do), input$l3_stepper_step %||% 1)), ignoreInit = TRUE)
    output$l3_fact <- renderUI({ if (isTRUE(input$l3_do)) mj(tagList(mjxd("P_m(x,y,z)=P(z)\\,P(y\\mid x,z)\\quad(\\text{factor }P(x\\mid z)\\text{ deleted; }X\\text{ held at }x)"), p(class = "hint", "Manipulated model: the assignment mechanism is replaced; the other two factors are unchanged.")))
      else mj(tagList(mjxd("P(x,y,z)=P(z)\\,P(x\\mid z)\\,P(y\\mid x,z)"), p(class = "hint", "Observational model."))) })
    observeEvent(input$l3_primer, { updateSliderInput(session, "l3_pz", value = 0.51); updateSliderInput(session, "l3_px0", value = 0.77); updateSliderInput(session, "l3_px1", value = 0.24)
      updateSliderInput(session, "l3_y00", value = 0.69); updateSliderInput(session, "l3_y01", value = 0.87); updateSliderInput(session, "l3_y10", value = 0.73); updateSliderInput(session, "l3_y11", value = 0.93) })
    observeEvent(input$l3_rand, { updateSliderInput(session, "l3_px0", value = 0.5); updateSliderInput(session, "l3_px1", value = 0.5) })
    l3m <- reactive(disc_model(input$l3_pz %||% 0.51, c(input$l3_px0 %||% 0.77, input$l3_px1 %||% 0.24),
      rbind(c(input$l3_y00 %||% 0.69, input$l3_y01 %||% 0.87), c(input$l3_y10 %||% 0.73, input$l3_y11 %||% 0.93))))
    output$l3_verdict <- renderUI({ m <- l3m(); a <- disc_assoc(m); ace <- disc_ace(m); f <- function(v) sprintf("%+.4f", v)
      rev <- a * ace < 0
      div(class = paste("verdict", if (rev) "verdict-warn" else "verdict-ok"), div(class = "verdict-head", if (rev) "The aggregated and the adjusted comparisons point in opposite directions" else "The two comparisons agree in sign"),
        div(class = "verdict-body", sprintf("Aggregated (observational): P(Y=1|X=1) \u2212 P(Y=1|X=0) = %s.  Adjusted: ACE = P(Y=1|do(X=1)) \u2212 P(Y=1|do(X=0)) = %s.", f(a), f(ace)))) })
    output$l3_bars <- renderPlotly({ m <- l3m(); v <- c(disc_obs(m, 0), disc_do(m, 0), disc_obs(m, 1), disc_do(m, 1))
      plot_ly(x = c("X = 0", "X = 0", "X = 1", "X = 1"), y = v, type = "bar", color = factor(c("observational P(Y=1|X=x)", "adjusted: sum_z P(Y=1|x,z)P(z)", "observational P(Y=1|X=x)", "adjusted: sum_z P(Y=1|x,z)P(z)")),
        colors = c(LAB$obs, LAB$do), text = sprintf("%.3f", v), textposition = "outside", hoverinfo = "y+name") |> lab_layout("Probability of recovery", NULL, "P(Y = 1)", legend = TRUE) |> layout(barmode = "group", yaxis = list(range = c(0, 1.05))) })
    output$l3_comp <- renderPlotly({ m <- l3m(); d <- data.frame(who = c("population P(z)", "treated: P(z|X=1)", "untreated: P(z|X=0)"), z1 = c(m$pz[["1"]], disc_z_given_x(m, 1)[["1"]], disc_z_given_x(m, 0)[["1"]]))
      plot_ly(d, x = ~who, y = ~z1, type = "bar", name = "Z = 1", marker = list(color = LAB$z)) |> add_bars(y = ~(1 - z1), name = "Z = 0", marker = list(color = "#cbb8ef")) |>
        lab_layout("Composition of Z", NULL, "share", legend = TRUE) |> layout(barmode = "stack", yaxis = list(range = c(0, 1))) })
    output$l3_calc <- renderUI({ m <- l3m(); pz <- m$pz; f <- function(v) sprintf("%.4f", v); rows <- list()
      for (x in 1:0) { t0 <- m$py1_xz[as.character(x), "0"]; t1 <- m$py1_xz[as.character(x), "1"]; zx <- disc_z_given_x(m, x)
        rows[[length(rows) + 1]] <- tags$tr(tags$td(class = "diff", sprintf("P(Y=1 | do(X=%d))", x)), tags$td(HTML(sprintf("%.2f \u00d7 %.2f + %.2f \u00d7 %.2f", t0, pz[["0"]], t1, pz[["1"]]))), tags$td(class = "num", f(disc_do(m, x))))
        rows[[length(rows) + 1]] <- tags$tr(tags$td(class = "same", sprintf("P(Y=1 | X=%d)", x)), tags$td(HTML(sprintf("%.2f \u00d7 %.3f + %.2f \u00d7 %.3f", t0, zx[["0"]], t1, zx[["1"]]))), tags$td(class = "num", f(disc_obs(m, x)))) }
      match <- abs(disc_do(m, 1) - 0.832) < 5e-4 && abs(disc_do(m, 0) - 0.7818) < 5e-4
      tagList(tags$table(class = "mini-table", tags$tr(tags$th("Quantity"), tags$th("Terms (P(Y=1|x,z=0) \u00d7 weight0 + P(Y=1|x,z=1) \u00d7 weight1)"), tags$th("Value")), rows,
        tags$tr(tags$td(tags$b("ACE (adjusted)")), tags$td("P(Y=1|do(X=1)) \u2212 P(Y=1|do(X=0))"), tags$td(class = "num", tags$b(f(disc_ace(m))))),
        tags$tr(tags$td(tags$b("Aggregated difference")), tags$td("P(Y=1|X=1) \u2212 P(Y=1|X=0)"), tags$td(class = "num", tags$b(f(disc_assoc(m)))))),
        if (match) div(class = "badge-ok", HTML("These are the Primer's numbers: P(Y=1|do(X=1)) = 0.832, P(Y=1|do(X=0)) = 0.7818 and ACE = 0.0502 (computed with the rounded percentages 0.93, 0.87, 0.73, 0.69).")) else p(class = "hint", "Press \u201cLoad the Primer's drug example\u201d to reproduce the numbers of the book.")) })
    cont_mod <- reactive(build_model(lin2_spec(0.9, 0.8, 0.5, 1, 0.5)))
    output$l3_cont <- renderUI({ m <- cont_mod(); x <- input$l3_xc %||% 1; mu <- mean_do(m, x)$value; mo <- mean_obs(m, x)$value; f <- function(v) sprintf("%.5f", v)
      mj(tagList(mjxd(sprintf("m(x,z)=0.5\\,x+0.8\\,z;\\quad \\mu(x)=\\int m(x,z)f_Z(z)\\,dz=%s\\ \\ (\\text{closed form }0.5x=%s)", f(mu), f(0.5 * x))),
        mjxd(sprintf("\\mathbb E[Y\\mid X=x]=\\int m(x,z)f_{Z\\mid X}(z\\mid x)\\,dz=%s\\ \\ (\\text{closed form }(0.5+\\tfrac{0.8\\cdot 0.9}{0.9^2+1})x=%s)", f(mo), f(lin2_slopes(0.9, 0.8, 0.5, 1)$obs * x))))) })
    Q("q3a", "b", list(a = "Those are the weights of the observational P(Y | X = x): the composition among the units that received x.",
      b = "The adjustment formula averages the stratum-specific comparisons with P(z), the composition of the target population.",
      c = "P(x | z) are the assignment probabilities; they disappear when the assignment mechanism is replaced."))
    Q("q3b", "b", list(a = "The sample size is not the issue: the reversal is present in the population quantities too.",
      b = "Treatment was assigned unevenly across the two groups, and the groups differ in baseline recovery, so the aggregated comparison mixes the group effect with the treatment effect.",
      c = "In the example the drug helps in both groups; the reversal comes from composition, not from opposite effects."))

    ## ============================ Lesson 4 =====================================================================
    L4_SUB <- c(Z = "common cause", X = "treatment", Y = "outcome", M = "mediator", C = "collider", A = "unobserved", B = "unobserved")
    l4_key <- reactive(input$l4_scn %||% "common_cause")
    l4_S <- reactive(intersect(input$l4_S %||% character(), BACKDOOR_SCENARIOS[[l4_key()]]$candidates))
    output$l4_svg <- renderUI({ k <- l4_key(); sc <- BACKDOOR_SCENARIOS[[k]]; st <- l4_states(k, isolate(l4_S())); nm <- names(sc$pos)
      nodes <- data.frame(name = nm, x = vapply(sc$pos, `[`, 0, 1), y = vapply(sc$pos, `[`, 0, 2), label = nm, role = unname(sc$roles[nm]), latent = nm %in% sc$latent,
        sub = unname(L4_SUB[nm]), init = vapply(nm, function(v) paste(st$nodes[[v]], collapse = " "), ""), clickable = FALSE, stringsAsFactors = FALSE)
      sp <- strsplit(sc$edges, "->", fixed = TRUE)
      edges <- data.frame(from = vapply(sp, `[`, "", 1), to = vapply(sp, `[`, "", 2), clickable = FALSE, stringsAsFactors = FALSE)
      edges$init <- vapply(sc$edges, function(e) paste(st$edges[[e]], collapse = " "), "")
      dag_svg(ns("l4_dag"), nodes, edges, input_id = NULL, width = 560, height = 330, label = paste("Backdoor scenario:", sc$title)) })
    observeEvent(l4_S(), send("l4_dag", l4_states(isolate(l4_key()), l4_S())), ignoreInit = TRUE, ignoreNULL = FALSE)
    output$l4_sets <- renderUI({ sc <- BACKDOOR_SCENARIOS[[l4_key()]]; cand <- sc$candidates
      lab <- setNames(cand, vapply(cand, function(v) paste0(v, " (", L4_SUB[[v]], if (v %in% sc$latent) "; cannot be measured in practice" else "", ")"), ""))
      checkboxGroupInput(ns("l4_S"), "Variables to condition on (selected set S)", choices = lab) })
    l4_chk <- reactive(backdoor_demo(l4_key(), l4_S()))
    output$l4_verdict <- renderUI({ d <- l4_chk(); ck <- d$check; S <- l4_S(); lab <- paste0("{", paste(S, collapse = ", "), "}")
      # The backdoor criterion on this screen targets the TOTAL effect. In the mediator
      # graph, adjusting for Z and M blocks confounding and the mediated path, so the
      # coefficient of X in this linear model is the direct path effect instead.
      mediator_direct <- identical(l4_key(), "mediator") && setequal(S, c("Z", "M"))
      if (mediator_direct) {
        co <- BACKDOOR_SCENARIOS$mediator$coefs
        div(class = "verdict verdict-warn",
          div(class = "verdict-head", "Not admissible for the total effect — identifies the direct effect in this linear example"),
          div(class = "verdict-body",
            p("Z blocks the backdoor path X ← Z → Y. Conditioning on mediator M blocks the indirect path X → M → Y. Therefore, the coefficient of X in Y ~ X + Z + M is the direct path coefficient in this additive linear model."),
            mj(mjxd(sprintf("\\tau_{\\mathrm{total}}=\\beta_{XY}+\\beta_{XM}\\beta_{MY}=%.3f+(%.3f)(%.3f)=%.3f,\\qquad \\tau_{\\mathrm{direct}}=\\beta_{XY}=%.3f.", co[["X->Y"]], co[["X->M"]], co[["M->Y"]], d$truth, d$estimate))),
            p(class = "hint", "This is a controlled direct-effect interpretation for the specified additive linear SEM. It is not, by itself, a general identification result for the natural direct effect."),
            p(class = "hint", sprintf("S = %s", lab))))
      } else if (ck$valid) {
        return(mj(div(class = "verdict verdict-ok", div(class = "verdict-head", "Admissible adjustment set for the total effect"),
          div(class = "verdict-body", HTML(sprintf("S = %s contains no descendant of X and blocks every backdoor path%s. Then \\(P(y\\mid do(x))=\\sum_s P(y\\mid x,s)P(s)\\).", lab, if (!length(S)) " (there is none that is open)" else ""))))))
      } else {
        why <- c(if (length(ck$descendants_in_S)) sprintf("It conditions on a descendant of X (%s), which blocks part of the total causal effect.", paste(ck$descendants_in_S, collapse = ", ")),
                 if (length(ck$opened_by_conditioning)) sprintf("Conditioning on a collider (or its descendant) opens the blocked path %s.", paste(ck$opened_by_conditioning, collapse = "; ")),
                 if (length(setdiff(ck$open_backdoor, ck$opened_by_conditioning))) sprintf("The backdoor path %s is still open.", paste(setdiff(ck$open_backdoor, ck$opened_by_conditioning), collapse = "; ")))
        div(class = "verdict verdict-bad", div(class = "verdict-head", "Not admissible for the total effect"), div(class = "verdict-body", tags$ul(lapply(why, tags$li)), p(class = "hint", sprintf("S = %s", lab))))
      }
    })
    output$l4_paths <- renderUI({ ck <- l4_chk()$check; tab <- ck$paths; if (!nrow(tab)) return(p("No path between X and Y."))
      kind <- c(causal = "causal path", backdoor = "backdoor path", other = "other path")
      tagList(h6("Paths between X and Y"), tags$table(class = "mini-table", tags$tr(tags$th("Path"), tags$th("Type"), tags$th("Given S")),
        lapply(seq_len(nrow(tab)), function(i) tags$tr(tags$td(tab$path[i]), tags$td(kind[[tab$kind[i]]]),
          tags$td(span(class = paste("chip", if (tab$open_S[i]) "chip-noid" else "chip-calc"), if (tab$open_S[i]) "open" else "blocked")))))) })
    output$l4_est <- renderPlotly({ d <- l4_chk(); ok <- d$check$valid; S <- l4_S()
      mediator_direct <- identical(l4_key(), "mediator") && setequal(S, c("Z", "M"))
      if (mediator_direct) {
        direct <- unname(BACKDOOR_SCENARIOS$mediator$coefs[["X->Y"]])
        vals <- c(d$truth, direct, d$estimate)
        labs <- c("Total effect", "Direct path effect", "Coefficient given Z and M")
        cols <- c(LAB$ok, LAB$warn, LAB$obs)
      } else {
        vals <- c(d$truth, d$estimate)
        labs <- c("True total effect of X on Y", "Coefficient of X in Y ~ X + S")
        cols <- c(LAB$ok, if (ok) LAB$obs else LAB$do)
      }
      plot_ly(x = labs, y = vals, type = "bar", marker = list(color = cols),
        text = sprintf("%.3f", vals), textposition = "outside") |> lab_layout(NULL, NULL, "effect of X on Y", legend = FALSE) |> layout(yaxis = list(range = c(0, max(1, vals) * 1.2))) })
    output$l4_est_txt <- renderUI({ d <- l4_chk(); b <- d$estimate - d$truth; S <- l4_S()
      mediator_direct <- identical(l4_key(), "mediator") && setequal(S, c("Z", "M"))
      if (mediator_direct) {
        co <- BACKDOOR_SCENARIOS$mediator$coefs
        return(tagList(
          p(class = "hint", sprintf("With S = {Z, M}, the adjusted coefficient %.3f matches the direct path effect %.3f. It excludes the mediated contribution %.3f, so it is not the total effect %.3f.", d$estimate, unname(co[["X->Y"]]), unname(co[["X->M"]] * co[["M->Y"]]), d$truth)),
          mj(mjxd(sprintf("\\tau_{\\mathrm{total}}=%.3f+%.3f=%.3f,\\qquad \\tau_{\\mathrm{direct}}=%.3f.", unname(co[["X->Y"]]), unname(co[["X->M"]] * co[["M->Y"]]), d$truth, d$estimate)))
        ))
      }
      p(class = "hint", if (abs(b) < 1e-9) "The estimate equals the true total effect." else sprintf("Bias: %+.3f. The coefficient no longer measures the total effect of X on Y.", b)) })
    Q("q4a", "b", list(a = "M lies on the causal path from X to Y, but conditioning on it removes the mediated part; it is not needed to identify the total effect.",
      b = "Conditioning on M blocks X → M → Y. Because Z is also adjusted for, the coefficient of X equals the direct path effect in this additive linear example, not the total effect. Identifying a natural direct effect in general requires additional mediation assumptions.",
      c = "The estimate does change: conditioning on M removes the mediated contribution, so it cannot remain the total effect."))
    Q("q4b", "b", list(a = "C is a collider; conditioning on a collider opens paths even though C is not affected by X.",
      b = "The path X \u2190 A \u2192 C \u2190 B \u2192 Y is blocked at the collider C; conditioning on C opens it and creates a spurious association.",
      c = "The backdoor path is already blocked at the collider; conditioning on C would open it, not block it."))

    ## ============================ Lesson 5 =====================================================================
    l5_int <- reactive(input$l5_int %||% "none")
    output$l5_svg <- renderUI({ st <- l5_state(isolate(l5_int()))
      nodes <- data.frame(name = c("Z", "X", "Y"), x = c(320, 110, 530), y = c(150, 292, 292), label = c("Z", "X", "Y"), role = c("z", "x", "y"), latent = FALSE, clickable = FALSE, stringsAsFactors = FALSE)
      mech <- data.frame(name = c("MZ", "MX", "MY"), x = c(320, 110, 530), y = c(50, 205, 205), w = c(130, 150, 170), h = 44, label = c("f(z)", st$labels$MX, "f(y | x, z)"),
        color = c(LAB$z, LAB$x, LAB$y), cls = c("m-z", "m-x", "m-y"), init = c(if (length(st$mechs)) "invariant" else "", if (length(st$mechs)) "replaced" else "", if (length(st$mechs)) "invariant" else ""), stringsAsFactors = FALSE)
      edges <- data.frame(from = c("MZ", "Z", "MX", "Z", "X", "MY"), to = c("Z", "MX", "X", "MY", "MX", "Y"), clickable = FALSE, curve = c(0, 0, 0, 0, 0, 0), stringsAsFactors = FALSE)
      edges <- edges[edges$from != "X" | edges$to != "MX", ]; edges <- rbind(edges, data.frame(from = "X", to = "MY", clickable = FALSE, curve = -35))
      edges$init <- ifelse(edges$from == "Z" & edges$to == "MX" & length(st$edges) > 0, "cut", "")
      dag_svg(ns("l5_dag"), nodes, edges, input_id = NULL, width = 640, height = 345, mech = mech, label = "Mechanisms of the graph and the effect of an intervention on X") })
    observeEvent(l5_int(), send("l5_dag", l5_state(l5_int())), ignoreInit = TRUE)
    output$l5_text <- renderUI({ int <- l5_int(); tagList(switch(int,
      none = p("Observational regime: each mechanism operates as it does in nature. The block f(x | z) describes how Z influences X."),
      point = p(HTML("The mechanism f(x | z) is replaced by a <b>constant</b>: X = x\u2080 for every unit, whatever Z is. The arrow Z \u2192 X is cut, while f(z) and f(y | x, z) keep working as before.")),
      stoch = p(HTML("The mechanism f(x | z) is replaced by the marginal <b>f<sub>X</sub></b>: X is drawn from its own law, independently of Z. The arrow Z \u2192 X is cut, while f(z) and f(y | x, z) are unchanged. This is the point intervention do(X = x) applied at a random x ~ f<sub>X</sub>: a mixture of point interventions."))),
      if (int != "none") div(class = "callout callout-info", HTML("Only the mechanism of X changes. That is what makes the calculation possible: the rest of the model is held fixed by the modularity assumption."))) })
    output$l5_fact <- renderUI({ int <- l5_int(); hi <- function(k) if (identical(int, k)) "font-weight:700;" else "opacity:.75;"
      mj(tags$table(class = "mini-table", tags$tr(tags$th("Regime"), tags$th("Factorization")),
        tags$tr(style = hi("none"), tags$td(span(class = "pill-obs", "observational")), tags$td(mjx("f(x,y,z)=\\color{#7a4fd0}{f_Z(z)}\\,\\color{#0f8b8d}{f_{X\\mid Z}(x\\mid z)}\\,\\color{#d98a1c}{f_{Y\\mid X,Z}(y\\mid x,z)}"))),
        tags$tr(style = hi("point"), tags$td(span(class = "pill-do", "point intervention")), tags$td(mjx("f^{do(X=x_0)}(y,z)=\\color{#7a4fd0}{f_Z(z)}\\,\\color{#d98a1c}{f_{Y\\mid X,Z}(y\\mid x_0,z)}"))),
        tags$tr(style = hi("stoch"), tags$td(span(class = "pill-do", "stochastic intervention (X\u2193)")), tags$td(mjx("f^{(X\\downarrow)}(x,y,z)=\\color{#7a4fd0}{f_Z(z)}\\,\\color{#0f8b8d}{f_X(x)}\\,\\color{#d98a1c}{f_{Y\\mid X,Z}(y\\mid x,z)}=f_X(x)\\,f^{do(X=x)}(y,z)")))),
        p(class = "hint", "Factors in colour: Z (violet), X (teal), Y (amber). In both intervention rows the factors of Z and Y are the ones from the observational row.")) })
    l5_model <- reactive(build_model(lin2_spec(input$l5_a %||% 0.9, input$l5_b %||% 0.8, input$l5_c %||% 0.5, 1, 0.5)))
    l5_sims <- reactive({ m <- l5_model(); with_seed(2026, list(obs = m$sim_obs(30000), do = m$sim_do(30000))) })
    output$l5_m <- renderPlotly({ s <- l5_sims(); br <- seq(-3, 3, length.out = 13); mid <- (br[-1] + br[-length(br)]) / 2; cols <- c("#c9b6ee", "#8f6bd8", "#4a2a96"); lab <- c("low Z", "middle Z", "high Z")
      curve <- function(d, g) vapply(seq_along(mid), function(i) { k <- d$X >= br[i] & d$X < br[i + 1] & g; if (sum(k) < 40) NA_real_ else mean(d$Y[k]) }, numeric(1))
      p <- plot_ly()
      for (r in c("obs", "do")) { d <- s[[r]]; q <- quantile(d$Z, c(1 / 3, 2 / 3)); grp <- list(d$Z <= q[1], d$Z > q[1] & d$Z <= q[2], d$Z > q[2])
        for (j in 1:3) p <- add_trace(p, x = mid, y = curve(d, grp[[j]]), type = "scatter", mode = if (r == "obs") "lines+markers" else "lines", name = sprintf("%s, %s", lab[j], if (r == "obs") "observational" else "interventional"),
          line = list(color = cols[j], width = 2.4, dash = if (r == "obs") "solid" else "dash"), marker = if (r == "obs") list(color = cols[j], size = 6) else NULL, connectgaps = FALSE) }
      lab_layout(p, "E[Y | X = x, Z in a stratum]", "x", "mean of Y", legend = TRUE) })
    output$l5_x <- renderPlotly({ s <- l5_sims(); p <- plot_ly(); cols <- list(obs = c("#9db5ef", "#1f3f9e"), do = c("#efa3ad", "#a8283b"))
      for (r in c("obs", "do")) { d <- s[[r]]; q <- quantile(d$Z, c(1 / 3, 2 / 3)); for (j in 1:2) { k <- if (j == 1) d$Z <= q[1] else d$Z > q[2]; dn <- density(d$X[k], n = 200, from = -4, to = 4)
        p <- add_lines(p, x = dn$x, y = dn$y, name = sprintf("%s Z, %s", if (j == 1) "low" else "high", if (r == "obs") "observational" else "interventional"), line = list(color = cols[[r]][j], width = 2.4, dash = if (r == "do") "dash" else "solid")) } }
      lab_layout(p, "Distribution of X within low and high Z", "x", "density", legend = TRUE) })
    output$l5_mix <- renderUI({ x <- input$l5_xc %||% 1; a <- input$l5_a %||% 0.9; b <- input$l5_b %||% 0.8; cc <- input$l5_c %||% 0.5
      o <- mixture_objects(a, b, cc, x); f <- function(v) sprintf("%.6f", v); df <- function(u, v) format(abs(u - v), digits = 2, scientific = TRUE)
      mj(tagList(tags$table(class = "mini-table",
        tags$tr(tags$th("Object"), tags$th("Computed from the (X\u2193) model"), tags$th("Point-intervention side"), tags$th("|difference|")),
        tags$tr(tags$td(tags$b("Joint density"), HTML(sprintf("<br><span class='hint'>at (x, y, z) = (%.2f, %.2f, %.2f)</span>", o$x, o$y_joint, o$z0))), tags$td(HTML("\\(f^{(X\\downarrow)}(x,y,z)\\)"), br(), f(o$joint_down)), tags$td(HTML("\\(f_X(x)\\,f^{do(X=x)}(y,z)\\)"), br(), f(o$joint_point_times_fx)), tags$td(class = "num", df(o$joint_down, o$joint_point_times_fx))),
        lapply(1:3, function(i) tags$tr(tags$td(if (i == 1) tags$b("Conditional outcome density"), if (i == 1) HTML(sprintf("<br><span class='hint'>at X = %.2f</span>", o$x)), HTML(sprintf("<span class='hint'> y = %.2f</span>", o$y_cond[i]))),
          tags$td(if (i == 1) HTML("\\(f^{(X\\downarrow)}_{Y\\mid X}(y\\mid x)\\)"), br(), f(o$cond_lhs[i])), tags$td(if (i == 1) HTML("\\(f_{Y\\mid do(X=x)}(y)\\)"), br(), f(o$cond_rhs[i])), tags$td(class = "num", df(o$cond_lhs[i], o$cond_rhs[i])))),
        lapply(1:3, function(i) tags$tr(tags$td(if (i == 1) tags$b("Marginal outcome density"), if (i == 1) HTML("<br><span class='hint'>mixing over f<sub>X</sub></span>"), HTML(sprintf("<span class='hint'> y = %.2f</span>", o$y_marg[i]))),
          tags$td(if (i == 1) HTML("\\(\\int f_X(x')\\,f_{Y\\mid do(X=x')}(y)\\,dx'\\)"), br(), f(o$mix[i])), tags$td(if (i == 1) HTML("closed form N(0, \\(c^2(a^2+\\sigma_X^2)+b^2+\\sigma_Y^2\\))"), br(), f(o$closed[i])), tags$td(class = "num", df(o$mix[i], o$closed[i]))))),
        p(class = "hint", "Three different objects: the joint law of (X, Y, Z) under (X\u2193); the conditional outcome law at one x; and the marginal outcome law obtained by mixing over f_X. Conditions: f_X(x) > 0 at the chosen x, and f(y | x, z) is the outcome mechanism, defined for f_Z-almost every z; the model here is linear-Gaussian with Z ~ N(0,1), \u03c3_X = 1, \u03c3_Y = 0.5."))) })
    Q("q5a", "b", list(a = "Only one mechanism is replaced: resetting the whole system would erase the very mechanisms we want to hold fixed.",
      b = "An intervention on X replaces the mechanism that determines X; the mechanisms of Z and Y are kept.", c = "The mechanism of Y is what we hold fixed, so that the effect of X on Y can be read off."))
    Q("q5b", "b", list(a = "No: the formal replacement of one equation is a modelling operation; physical feasibility is a separate matter.",
      b = "The formal operation is well defined even when a real-world action cannot isolate one mechanism; whether the action matches the model is a question about the world.",
      c = "Modularity is an assumption of the causal model; observational data cannot verify it by themselves."))

    ## ============================ Lesson 6 =====================================================================
    l6_step <- reactive(input$l6_stepper_step %||% 1)
    output$l6_svg <- renderUI({ st <- l6_state(isolate(l6_step())); nodes <- three_nodes("Z", "X", "Y", c("unobserved", "treatment", "outcome"), latent_z = TRUE)
      nodes$init <- vapply(nodes$name, function(v) paste(st$nodes[[v]], collapse = " "), "")
      edges <- data.frame(from = c("Z", "Z", "X"), to = c("X", "Y", "Y"), clickable = FALSE, init = c(paste(st$edges[["Z->X"]], collapse = " "), "", ""), stringsAsFactors = FALSE)
      dag_svg(ns("l6_dag"), nodes, edges, input_id = NULL, label = "The dissertation's graph with Z unobserved") })
    observeEvent(l6_step(), send("l6_dag", l6_state(l6_step())), ignoreInit = TRUE)
    l6_map <- reactive({ fam <- input$l6_fam %||% "gaussian"; s <- input$l6_par %||% 0.6
      switch(fam, fgm = list(family = "fgm", par = s, rotation = 0), frank = list(family = "frank", par = 6 * s, rotation = 0),
        clayton = list(family = "clayton", par = 0.1 + 5 * abs(s), rotation = if (s >= 0) 0 else 90), list(family = "gaussian", par = s, rotation = 0)) })
    l6_model <- reactive({ m <- l6_map(); sp <- bridge_spec(m$family, m$par, b = 0.7, c = 0.5, sy = 0.4); sp$xz$cop$rotation <- m$rotation; build_model(sp) })
    output$l6_par_note <- renderUI({ m <- l6_map(); cp <- cop_spec(m$family, m$par, m$rotation)
      p(class = "hint", sprintf("%s, natural parameter %s%s; Kendall's tau = %.3f. X and Z have N(0,1) margins; Y = 0.5 X + 0.7 Z + noise.", cp$label, format(round(cp$par[1], 3)), if (m$rotation != 0) paste0(" (rotated ", m$rotation, "\u00b0)") else "", cp$tau())) })
    output$l6_w <- renderPlotly({ mod <- l6_model(); x <- input$l6_x %||% 1; zz <- seq(-3.5, 3.5, length.out = 300); vv <- mod$Z$p(zz); fz <- mod$Z$d(zz); fzx <- mod$ratio(x, vv) * fz
      p <- plot_ly() |> add_lines(x = zz, y = fz, name = "f_Z(z): weight in \u03bc(x)", fill = "tozeroy", fillcolor = "rgba(122,79,208,0.25)", line = list(color = LAB$z, width = 2.2)) |>
        add_lines(x = zz, y = fzx, name = "f_{Z|X}(z | x): weight in \u03bc_obs(x)", fill = "tozeroy", fillcolor = "rgba(45,91,209,0.22)", line = list(color = LAB$obs, width = 2.2)) |>
        add_lines(x = zz, y = mod$m(rep(x, length(zz)), vv), name = "m(x, z)", yaxis = "y2", line = list(color = LAB$y, width = 2, dash = "dash"))
      layout(lab_layout(p, sprintf("Two weights for m(x, z) at x = %.2f", x), "z", "density", legend = TRUE), yaxis2 = list(overlaying = "y", side = "right", title = "m(x, z)", showgrid = FALSE)) })
    output$l6_c <- renderPlotly({ mod <- l6_model(); x <- input$l6_x %||% 1; z0 <- input$l6_z %||% 0.5; g <- seq(-3, 3, length.out = 55); G <- expand.grid(a = g, b = g)
      M <- matrix(mod$cop$pdf(pnorm(G$a), pnorm(G$b)), 55); p <- plt_heat(M, g, g, "Copula density c(F_X(x), F_Z(z))", "x", "z", "c", SCALE_DO, zmax = as.numeric(quantile(M, 0.985)), hover_z = "c")
      add_trace(p, type = "scatter", mode = "markers", x = x, y = z0, z = NULL, inherit = FALSE, marker = list(color = "#14202e", size = 11, symbol = "x"), name = "(x, z)", showlegend = FALSE) })
    output$l6_nums <- renderUI({ mod <- l6_model(); x <- input$l6_x %||% 1; mu <- mean_do(mod, x)$value; mo <- mean_obs(mod, x)$value; B <- bias_x(mod, x)$value
      ez <- int01(function(v) mod$Z$q(v) * mod$ratio(x, v))$value
      mj(tagList(mjxd(sprintf("\\mu(x)=%.5f,\\qquad \\mu_{\\mathrm{obs}}(x)=%.5f,\\qquad B(x)=\\mu_{\\mathrm{obs}}(x)-\\mu(x)=%.5f", mu, mo, B)),
        p(class = "hint", sprintf("Because m(x, z) is linear in z with slope 0.7, B(x) = 0.7 (E[Z | X = x] \u2212 E[Z]) = 0.7 \u00d7 %.5f = %.5f, which matches.", ez, 0.7 * ez)))) })
    output$l6_ident <- renderUI({ mod <- l6_model(); x <- input$l6_x %||% 1; z0 <- input$l6_z %||% 0.5; y0 <- 0.5 * x + 0.7 * z0; P <- bridge_point(mod, x, y0, z0); v <- mod$Z$p(z0)
      direct_do <- P$fz * P$fy_xz; f <- function(u) sprintf("%.8f", u); df <- function(u, w) format(abs(u - w), digits = 2, scientific = TRUE); m <- l6_map()
      closed <- if (m$family == "gaussian") dnorm(z0, m$par * x, sqrt(1 - m$par^2)) else NA_real_
      rows <- list(
        list("f_{Z|X}(z | x) from the joint:  f_{X,Z}(x,z) / f_X(x)", mod$fxz(x, v) * P$fz / P$fx, "c(F_X(x), F_Z(z)) f_Z(z)", P$fz_given_x),
        list("f^{(X\u2193)}(x,y,z):  f_obs(x,y,z) / c", P$f_obs_over_c, "f_Z(z) f_X(x) f(y | x, z)", P$f_do),
        list("f^{(X\u2193)}(x,y,z)", P$f_do, "f_X(x) \u00b7 f^{do(X=x)}(y,z), with f^{do(X=x)}(y,z) = f_Z(z) f(y | x, z)", P$fx * direct_do),
        list("f^{do(X=x)}(y,z) = f_obs(x,y,z) / f(x | z)  (truncation)", P$f_point_do, "f_Z(z) f(y | x, z)", direct_do))
      if (!is.na(closed)) rows <- c(rows, list(list("f_{Z|X}(z | x) via the copula identity", P$fz_given_x, sprintf("closed form N(\u03c1x, 1 \u2212 \u03c1\u00b2) for the Gaussian copula (\u03c1 = %.2f)", m$par), closed)))
      tagList(p(class = "hint", sprintf("Evaluated at x = %.2f, z = %.2f, y = %.3f (c = %.4f).", x, z0, y0, P$c)),
        tags$table(class = "mini-table", tags$tr(tags$th("Left side"), tags$th("Value"), tags$th("Right side"), tags$th("Value"), tags$th("|difference|")),
          lapply(rows, function(r) tags$tr(tags$td(r[[1]]), tags$td(class = "num", f(r[[2]])), tags$td(r[[3]]), tags$td(class = "num", f(r[[4]])), tags$td(class = "num", df(r[[2]], r[[4]]))))),
        p(class = "hint", "Valid where c_{X,Z} > 0 and f(x | z) > 0, with X and Z continuous and jointly absolutely continuous.")) })
    l6_eq <- reactive({ A <- build_model(fgm_equivalent_spec(input$l6_b1 %||% 0.2, 0.2)); B <- build_model(fgm_equivalent_spec(input$l6_b2 %||% 0.9, 0.2))
      xs <- seq(0.05, 0.95, length.out = 12); ys <- seq(-0.5, 1.5, length.out = 24)
      list(xs = xs, dd = max(abs(joint_xy(A, xs[c(3, 6, 10)], ys, "obs", 100) - joint_xy(B, xs[c(3, 6, 10)], ys, "obs", 100))), oA = mean_curve(A, xs, "obs"), oB = mean_curve(B, xs, "obs"), dA = mean_curve(A, xs, "do"), dB = mean_curve(B, xs, "do")) })
    output$l6_nonid <- renderUI({ d <- l6_eq(); div(class = "badge-info", HTML(sprintf("The observed joint densities f(x, y) of models A and B differ by at most <b>%s</b> on a grid, and \u03bc_obs(x) differs by at most <b>%s</b>; yet \u03bc(x) differs by up to <b>%s</b>. The data on (X, Y) do not determine the dependence between X and Z, nor the intervention target.",
      format(d$dd, digits = 2, scientific = TRUE), format(max(abs(d$oA - d$oB)), digits = 2, scientific = TRUE), format(max(abs(d$dA - d$dB)), digits = 3)))) })
    output$l6_nonid_plot <- renderPlotly({ d <- l6_eq(); plt_series(list(list(x = d$xs, y = d$oA, name = "\u03bc_obs(x), models A and B", color = LAB$obs, width = 3), list(x = d$xs, y = d$dA, name = "\u03bc(x), model A", color = LAB$do), list(x = d$xs, y = d$dB, name = "\u03bc(x), model B", color = "#e8a0a9", dash = "dash")), "Same observed data, different interventional means", "x", "mean of Y") })
    Q("q6a", "b", list(a = "The opposite: f_Z is preserved and f_{X|Z} is replaced.",
      b = "(X\u2193) replaces f_{X|Z} by f_X. Under absolute continuity this is the mixture of the point interventions do(X = x) weighted by f_X(x), with f_Z and f_{Y|X,Z} preserved.",
      c = "That describes a single point intervention do(X = x\u2080), one particular instance of the framework; (X\u2193) draws x from f_X, so it mixes point interventions."))
    Q("q6b", "b", list(a = "The identity holds for continuous X and Z under the stated conditions; the difficulty is elsewhere.",
      b = "Because Z is unobserved, the copula density of (X, Z) is not determined by the observed law of (X, Y). This is why a sensitivity analysis is needed.",
      c = "The copula density equals 1 only when X and Z are independent, which is not the general case."))

    ## ============================ Lesson 7 =====================================================================
    l7_model <- reactive(build_model(fgm_running_spec(input$l7_beta %||% 0.8, 0.2)))
    l7_sens <- reactive(sens_at(l7_model(), input$l7_x %||% 0.01))
    output$l7_nums <- renderUI({ s <- l7_sens(); f <- function(v) fmt_num(v, 4)
      tagList(tags$table(class = "mini-table", tags$tr(tags$th("Quantity"), tags$th("Value")),
        tags$tr(tags$td(mjx("\\delta(x)")), tags$td(class = "num", f(s$delta$value))), tags$tr(tags$td(mjx("B(x)")), tags$td(class = "num", f(s$B$value))), tags$tr(tags$td(mjx("M(x)")), tags$td(class = "num", f(s$M$value))),
        tags$tr(tags$td(mjx("M(x)\\delta(x)")), tags$td(class = "num", f(s$bound))), tags$tr(tags$td(mjx("|B(x)|\\le M(x)\\delta(x)")), tags$td(span(class = paste("chip", if (abs(s$B$value) <= s$bound + 1e-12) "chip-calc" else "chip-noid"), if (abs(s$B$value) <= s$bound + 1e-12) "holds" else "violated"))),
        tags$tr(tags$td(mjx("\\Delta_{\\mathrm{crit}}(x)")), tags$td(class = "num", f(s$delta_crit)))),
        div(class = paste("verdict", switch(s$verdict$code, preserved = "verdict-ok", "verdict-warn")), div(class = "verdict-head", s$verdict$headline))) })
    output$l7_h <- renderPlotly({ m <- l7_model(); x <- input$l7_x %||% 0.01; zz <- seq(0.001, 0.999, length.out = 300); h <- m$ratio(x, zz) - 1
      plot_ly() |> add_lines(x = zz, y = pmax(h, 0), name = "h > 0 (more weight than f_Z)", fill = "tozeroy", fillcolor = "rgba(45,91,209,0.25)", line = list(color = LAB$obs, width = 1.5)) |>
        add_lines(x = zz, y = pmin(h, 0), name = "h < 0 (less weight than f_Z)", fill = "tozeroy", fillcolor = "rgba(209,73,91,0.25)", line = list(color = LAB$do, width = 1.5)) |> lab_layout("h\u2093(z) = c(F_X(x), F_Z(z)) \u2212 1 in the running example", "z", "h\u2093(z)", legend = TRUE) })
    observeEvent(input$l7_go, shared$preset <- list(spec = fgm_running_spec(input$l7_beta %||% 0.8, 0.2), source = "copula", goto = "Sensitivity", nonce = runif(1)))
    Q("q7a", "a", list(a = "If \u03b4(x) < \u0394_crit(x), the interval [\u03bc_obs \u2212 M\u03b4, \u03bc_obs + M\u03b4] excludes zero, so \u03bc(x) and \u03bc_obs(x) share the same sign.",
      b = "The statement concerns the signs of the two means, not whether X has a causal effect.", c = "Z remains unobserved; \u03b4(x) is a sensitivity quantity, not a sign that Z was measured."))
    Q("q7b", "b", list(a = "Exceeding the threshold does not force a reversal.",
      b = "\u03b4 > \u0394_crit is necessary for a sign reversal but not sufficient: the bound is conservative.", c = "Nothing is said about misspecification; the model may be exactly right."))
  })
}
