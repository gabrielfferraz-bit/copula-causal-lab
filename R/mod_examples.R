# mod_examples.R -- Module VII: reference examples from the dissertation, with analytic benchmarks and the validation suite

.cmp_table <- function(rows) {
  tags$table(class = "mini-table", tags$tr(tags$th("Quantity"), tags$th("Analytic / reported"), tags$th("This application"), tags$th("|difference|"), tags$th("")),
    lapply(rows, function(r) { d <- abs(r[[2]] - r[[3]]); ok <- !is.na(d) && d <= (r[[4]] %||% 1e-6)
      tags$tr(tags$td(r[[1]]), tags$td(class = "num", fmt_num(r[[2]], 5)), tags$td(class = "num", fmt_num(r[[3]], 5)), tags$td(class = "num", format(d, digits = 2, scientific = TRUE)), tags$td(span(class = if (ok) "chip chip-calc" else "chip chip-noid", if (ok) "match" else "check"))) }))
}

mod_examples_ui <- function(id) {
  ns <- NS(id)
  navset_card_tab(
    nav_panel("FGM running example (Ch. 4)",
      layout_columns(col_widths = c(4, 8),
        div(p(class = "hint", "Example 4.1.1: X, Z ~ U(0,1) with FGM(\u03b2) copula; Y = 0.6X + Z \u2212 0.4 + \u03b5, \u03b5 ~ U(\u2212\u03b7, \u03b7)."),
          sliderInput(ns("beta"), "\u03b2", -1, 1, 0.8, step = 0.05), sliderInput(ns("eta"), "\u03b7 (noise half-width)", 0.01, 0.5, 0.2, step = 0.01), sliderInput(ns("x"), "x", 0.01, 0.99, 0.01, step = 0.01),
          actionButton(ns("load_fgm"), "Load in the analysis tabs", class = "btn-primary btn-sm")),
        div(card(card_header("Analytic benchmarks versus numerical integration"), uiOutput(ns("fgm_tab"))),
            card(card_header("Example 4.1.8 of the dissertation (x = 0.01)"), uiOutput(ns("ex418"))))),
      p(class = "hint", "Analytic: \u03bc(x) = 0.6x + 0.1, \u03bc_obs = \u03bc \u2212 \u03b2(1\u22122x)/6, M(x) = 0.6x + 0.6, \u03b4(x) = |\u03b2(1\u22122x)|/2, B(x) = \u2212\u03b2(1\u22122x)/6.")),
    nav_panel("Observationally equivalent models (Ex. 4.1.2)",
      layout_columns(col_widths = c(4, 8),
        div(p(class = "hint", "The same observed law of (X, Y) is compatible with different values of \u03b2, hence with different interventional means."),
          sliderInput(ns("eq_b1"), "\u03b2 in model A", -1, 1, 0.2, step = 0.05), sliderInput(ns("eq_b2"), "\u03b2 in model B", -1, 1, 0.9, step = 0.05),
          actionButton(ns("load_eq"), "Load model B in the analysis tabs", class = "btn-primary btn-sm")),
        div(uiOutput(ns("eq_msg")), plotlyOutput(ns("eq_plot"), height = 380)))),
    nav_panel("No finite bound (Ex. 4.1.6b)",
      layout_columns(col_widths = c(5, 7),
        div(p("Z ~ N(0,1); X | Z ~ N(Z, 1); Y = X + Z + \u03b5. Here m(x,z) = x + z is unbounded in z, so M(x) = +\u221e."), uiOutput(ns("inf_msg")), actionButton(ns("load_inf"), "Load in the analysis tabs", class = "btn-primary btn-sm")),
        card(card_header("What the application does"), p("It reports M(x) = +\u221e and withholds the critical threshold: the sensitivity bound is not available. It never substitutes a finite grid maximum for the supremum.")))),
    nav_panel("Trivariate FGM (Ch. 3)",
      layout_columns(col_widths = c(4, 8),
        div(p(class = "hint", "Example 3.3.1: all margins U(0,1); D-vine X\u2013Z\u2013Y with FGM(\u03b2) for (X,Z), FGM(\u03b7) for (Y,Z), FGM(\u03b1) for (X,Y | Z) under the simplifying assumption."),
          sliderInput(ns("t_a"), "\u03b1 (X,Y | Z)", -1, 1, 0.6, step = 0.05), sliderInput(ns("t_b"), "\u03b2 (X,Z)", -1, 1, 0.5, step = 0.05), sliderInput(ns("t_e"), "\u03b7 (Y,Z)", -1, 1, 0.7, step = 0.05),
          sliderInput(ns("t_x"), "x", 0.05, 0.95, 0.3, step = 0.01), sliderInput(ns("t_y"), "y", 0.05, 0.95, 0.4, step = 0.01),
          actionButton(ns("load_tri"), "Load in the analysis tabs", class = "btn-primary btn-sm")),
        card(card_header("Closed forms (Eq. 3.18 and the mean formulas) versus numerical integration"), uiOutput(ns("tri_tab"))))),
    nav_panel("Gaussian D-vine (Ch. 3)",
      layout_columns(col_widths = c(4, 8),
        div(p(class = "hint", "Examples 3.3.2 and 3.3.4: Gaussian pair copulas with uniform margins; \u03bc(x) = \u03a6(K \u03a6\u207b\u00b9(x))."),
          sliderInput(ns("g_xz"), "\u03c1 (X,Z)", -0.9, 0.9, 0.6, step = 0.05), sliderInput(ns("g_yz"), "\u03c1 (Y,Z)", -0.9, 0.9, 0.4, step = 0.05), sliderInput(ns("g_c"), "\u03c1 (X,Y | Z)", -0.9, 0.9, 0.5, step = 0.05),
          sliderInput(ns("g_x"), "x", 0.05, 0.95, 0.4, step = 0.01), actionButton(ns("load_gauss"), "Load in the analysis tabs", class = "btn-primary btn-sm")),
        card(card_header("Closed forms versus numerical integration"), uiOutput(ns("gauss_tab"))))),
    nav_panel("Heavy tails",
      p("Expectations may not exist. Choose a case; the application states why and withholds \u03bc(x), \u03bc_obs(x), contrasts and M(x) instead of reporting a number."),
      radioButtons(ns("ht_case"), NULL, c("Cauchy noise in Y (no finite mean)" = "cauchy", "Student-t(1.5) for Z with a quadratic effect of Z (E|Z|\u00b2 = \u221e)" = "t15", "Student-t(3) for Z with a quadratic effect (moment exists)" = "t3"), inline = FALSE),
      uiOutput(ns("ht_msg")), actionButton(ns("load_ht"), "Load in the analysis tabs", class = "btn-primary btn-sm")),
    nav_panel("Validation suite",
      p("Numerical checks of the engine: copula formulas against the 'copula' and 'VineCopula' packages, normalisation and marginalisation, closed forms of the dissertation, the sensitivity inequality, and heavy-tail handling."),
      layout_columns(col_widths = c(6, 6), fill = FALSE, actionButton(ns("val_fast"), "Run validation (about 20 s)", class = "btn-primary"), actionButton(ns("val_full"), "Run full validation incl. Monte Carlo (about 1 min)", class = "btn-outline-primary")),
      uiOutput(ns("val_summary")), DT::DTOutput(ns("val_table")))
  )
}

mod_examples_server <- function(id, shared) {
  moduleServer(id, function(input, output, session) {
    send <- function(spec, source, goto = "Sensitivity") shared$preset <- list(spec = spec, source = source, goto = goto, nonce = runif(1))
    fgm_m <- reactive(build_model(fgm_running_spec(input$beta, input$eta)))
    output$fgm_tab <- renderUI({ m <- fgm_m(); s <- sens_at(m, input$x); a <- fgm_bench(input$x, input$beta)
      .cmp_table(list(list("\u03bc(x)", a$mu, s$mu$value, 1e-8), list("\u03bc_obs(x)", a$mu_obs, s$mu_obs$value, 1e-8), list("B(x)", a$B, s$B$value, 1e-8), list("\u03b4(x)", a$delta, s$delta$value, 1e-8),
        list("M(x)", a$M, s$M$value, 1e-8), list("\u0394_crit(x)", a$delta_crit, s$delta_crit, 1e-8))) })
    output$ex418 <- renderUI({ rows <- list(); for (b in c(0.2, 0.8)) { s <- sens_at(build_model(fgm_running_spec(b, 0.2)), 0.01)
      rep <- if (b == 0.2) c(0.0733, 0.098, 0.1210, 0.0139, 0.1327) else c(-0.0247, 0.392, 0.0407, -0.2622, 0.2129)
      rows <- c(rows, list(list(sprintf("\u03b2 = %.1f: \u03bc_obs", b), rep[1], round(s$mu_obs$value, 4), 1.5e-4), list(sprintf("\u03b2 = %.1f: \u03b4", b), rep[2], round(s$delta$value, 3), 1.5e-4),
        list(sprintf("\u03b2 = %.1f: \u0394_crit", b), rep[3], round(s$delta_crit, 4), 1.5e-4), list(sprintf("\u03b2 = %.1f: interval lower", b), rep[4], round(s$lower, 4), 1.5e-4), list(sprintf("\u03b2 = %.1f: interval upper", b), rep[5], round(s$upper, 4), 1.5e-4))) }
      .cmp_table(rows) })
    observeEvent(input$load_fgm, send(fgm_running_spec(input$beta, input$eta), "copula"))
    mA <- reactive(build_model(fgm_equivalent_spec(input$eq_b1, 0.2))); mB <- reactive(build_model(fgm_equivalent_spec(input$eq_b2, 0.2)))
    eqdata <- reactive({ xs <- seq(0.05, 0.95, length.out = 30); ys <- seq(-0.5, 1.5, length.out = 30)
      jA <- joint_xy(mA(), xs[c(5, 15, 25)], ys, "obs", 120); jB <- joint_xy(mB(), xs[c(5, 15, 25)], ys, "obs", 120)
      list(xs = xs, dens_diff = max(abs(jA - jB)), obsA = mean_curve(mA(), xs, "obs"), obsB = mean_curve(mB(), xs, "obs"), doA = mean_curve(mA(), xs, "do"), doB = mean_curve(mB(), xs, "do")) })
    output$eq_msg <- renderUI({ d <- eqdata(); div(class = "badge-info", HTML(sprintf("Largest difference between the observed joint densities f(x,y) of models A and B on a grid: <b>%s</b>. Observed mean curves differ by at most <b>%s</b>; interventional means differ by up to <b>%s</b>.",
      format(d$dens_diff, digits = 2, scientific = TRUE), format(max(abs(d$obsA - d$obsB)), digits = 2, scientific = TRUE), format(max(abs(d$doA - d$doB)), digits = 3)))) })
    output$eq_plot <- renderPlotly({ d <- eqdata(); plt_series(list(list(x = d$xs, y = d$obsA, name = "\u03bc_obs(x), model A (= model B)", color = LAB$obs, width = 3), list(x = d$xs, y = d$doA, name = sprintf("\u03bc(x), \u03b2 = %.2f", input$eq_b1), color = LAB$do),
      list(x = d$xs, y = d$doB, name = sprintf("\u03bc(x), \u03b2 = %.2f", input$eq_b2), color = "#e8a0a9", dash = "dash")), "Same observed data, different causal answers", "x", "mean of Y") })
    observeEvent(input$load_eq, send(fgm_equivalent_spec(input$eq_b2, 0.2), "copula"))
    output$inf_msg <- renderUI({ m <- build_model(unbounded_m_spec()); st <- m$M(0.3); div(class = "verdict verdict-bad", div(class = "verdict-head", sprintf("M(0.3) = %s", fmt_num(st$value))), div(class = "verdict-body", st$note)) })
    observeEvent(input$load_inf, send(unbounded_m_spec(), "struct"))
    tri_m <- reactive(build_model(trivariate_fgm_spec(input$t_a, input$t_b, input$t_e)))
    output$tri_tab <- renderUI({ m <- tri_m(); cl <- fgm3_closed(input$t_a, input$t_b, input$t_e, input$t_x, input$t_y); x <- input$t_x
      .cmp_table(list(list("F^{X\u2193}(y | x)  (Eq. 3.18)", cl$F_do, cond_y(m, x, input$t_y, "do", "cdf"), 1e-8), list("\u03bc(x)", cl$mu, mean_do(m, x)$value, 1e-8), list("\u03bc_obs(x)", cl$mu_obs, mean_obs(m, x)$value, 1e-8), list("B(x)", cl$B, bias_x(m, x)$value, 1e-8))) })
    observeEvent(input$load_tri, send(trivariate_fgm_spec(input$t_a, input$t_b, input$t_e), "vine"))
    gspec <- reactive({ sp <- trivariate_fgm_spec(); sp$xz$cop <- list(family = "gaussian", par = input$g_xz, rotation = 0); sp$y$cyz <- list(family = "gaussian", par = input$g_yz, rotation = 0)
      sp$y$cxy <- list(family = "gaussian", par = input$g_c, rotation = 0); sp })
    output$gauss_tab <- renderUI({ m <- build_model(gspec()); cl <- gauss3_closed(input$g_xz, input$g_yz, input$g_c, input$g_x)
      .cmp_table(list(list("\u03bc(x) = \u03a6(K \u03a6\u207b\u00b9(x))", cl$mu, mean_do(m, input$g_x)$value, 5e-6), list("\u03bc_obs(x)", cl$mu_obs, mean_obs(m, input$g_x)$value, 5e-6))) })
    observeEvent(input$load_gauss, send(gspec(), "vine"))
    ht_spec <- reactive({ sp <- default_model_spec()
      if (input$ht_case == "cauchy") sp$y$y_eq$eps <- list(family = "cauchy", par = list(loc = 0, scale = 1))
      if (input$ht_case == "t15") { sp$z <- list(family = "t", par = list(df = 1.5, loc = 0, scale = 1)); sp$y$y_eq$pz <- c(0, 0.5, 0, 0, 0) }
      if (input$ht_case == "t3") { sp$z <- list(family = "t", par = list(df = 3, loc = 0, scale = 1)); sp$y$y_eq$pz <- c(0, 0.5, 0, 0, 0) }
      sp })
    output$ht_msg <- renderUI({ m <- build_model(ht_spec()); a <- mean_do(m, 0); st <- m$M(0)
      tagList(div(class = if (is.na(a$value)) "alert-bad" else "badge-ok", HTML(sprintf("<b>\u03bc(0)</b>: %s. %s", fmt_num(a$value, 4), a$note))), p(HTML(sprintf("<b>M(0)</b>: %s. %s", fmt_num(st$value), st$note)))) })
    observeEvent(input$load_ht, send(ht_spec(), "struct"))
    val <- reactiveVal(NULL)
    observeEvent(input$val_fast, { withProgress(message = "Running validation", value = 0.5, val(run_validation("fast"))) })
    observeEvent(input$val_full, { withProgress(message = "Running full validation (Monte Carlo)", value = 0.5, val(run_validation("full"))) })
    output$val_summary <- renderUI({ v <- val(); if (is.null(v)) return(p(class = "hint", "Not run yet."))
      div(class = if (all(v$pass)) "verdict verdict-ok" else "verdict verdict-bad", div(class = "verdict-head", sprintf("%d of %d checks passed", sum(v$pass), nrow(v)))) })
    output$val_table <- DT::renderDT({ v <- val(); req(v); d <- v[, c("id", "group", "check", "value", "tolerance", "pass", "note")]; d$value <- signif(d$value, 3); d$tolerance <- signif(d$tolerance, 3)
      DT::datatable(d, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE), class = "compact") |> DT::formatStyle("pass", color = DT::styleEqual(c(TRUE, FALSE), c(LAB$ok, LAB$bad)), fontWeight = "bold") })
  })
}
