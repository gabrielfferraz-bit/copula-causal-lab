# mod_sensitivity.R -- Module V: sensitivity analysis under unmeasured confounding (Chapter 4)

badge <- function(kind) switch(kind,
  calc = span(class = "chip chip-calc", "Calculated (fully specified model)"),
  hyp = span(class = "chip chip-hyp", "Hypothetical (sensitivity parameter)"),
  noid = span(class = "chip chip-noid", "Not identifiable from the observed (X, Y) alone"),
  ident = span(class = "chip chip-ident", "Identified from the observed (X, Y)"))

# Consequences of a bounded outcome support (Remarks 4.1.2 and 4.1.3), built on the engine functions worst_case_interval() and support_delta_crit():
# M(x) <= Mb = max(|y_min|, |y_max|); |B(x)| <= 2 Mb; and delta(x) < |mu_obs(x)| / Mb guarantees that mu(x) and mu_obs(x) have the same sign.
support_bounds <- function(mu_obs, ymin, ymax, delta = NA_real_, M = NA_real_) {
  wc <- worst_case_interval(mu_obs, ymin, ymax); dcs <- support_delta_crit(mu_obs, ymin, ymax); Mb <- max(abs(ymin), abs(ymax))
  list(Mb = Mb, lower = unname(wc[["lower"]]), upper = unname(wc[["upper"]]), delta_crit = dcs,
       same_sign = if (is.na(dcs) || is.na(delta)) NA else delta < dcs, M_consistent = if (is.na(M) || !is.finite(M)) NA else M <= Mb + 1e-9)
}

mod_sensitivity_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 330, open = TRUE,
      radioButtons(ns("mode"), "Source of the quantities", c("Fully specified model (calculated)" = "model", "Hypothetical sensitivity parameters" = "hyp")),
      sliderInput(ns("x"), "Treatment level x", 0, 1, 0.5, step = 0.01),
      sliderInput(ns("dassumed"), "Assumed \u03b4(x)", 0, 1, 0.2, step = 0.005),
      actionButton(ns("setd"), "Set assumed \u03b4 to the model's \u03b4(x)", class = "btn-outline-primary btn-sm"),
      conditionalPanel(sprintf("input['%s'] == 'hyp'", ns("mode")), hr(),
        numericInput(ns("h_muobs"), "\u03bc_obs(x)", 0.07, step = 0.01), numericInput(ns("h_M"), "M(x)", 0.6, min = 0, step = 0.05),
        checkboxInput(ns("h_inf"), "M(x) is unbounded (+\u221e)", FALSE)),
      hr(), h6("Outcome support (optional, bounded Y)"), layout_columns(col_widths = c(6, 6), numericInput(ns("ymin"), "y_min", NA), numericInput(ns("ymax"), "y_max", NA)),
      p(class = "hint", "With bounded support, M(x) \u2264 max(|y_min|, |y_max|) (Remark 4.1.2) and |B(x)| \u2264 2 max(|y_min|, |y_max|) (Remark 4.1.3).")),
    uiOutput(ns("verdict")),
    uiOutput(ns("support_box")),
    card(card_header("Where does \u03b4(x) sit relative to the critical threshold \u0394_crit(x)?"), plotlyOutput(ns("gauge"), height = 190)),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Sensitivity interval as the assumed \u03b4 varies"), plotlyOutput(ns("cone"), height = 380)),
      card(card_header("Copula-ratio deviation h\u2093(z) and the contributions to B(x)"), plotlyOutput(ns("hplot"), height = 380))),
    layout_columns(col_widths = c(7, 5),
      card(card_header("Quantities, with their status"), uiOutput(ns("qtable"))),
      card(card_header("How to read this"),
        conditionalPanel("!input.view_technical", p(EXPL$sens_intuitive), p(class = "hint", EXPL$cornfield)),
        conditionalPanel("input.view_technical", withMathJax(p(HTML(EXPL$sens_technical)))))),
    card(card_header("Profile over x"), actionButton(ns("prof"), "Compute \u03b4(x), \u0394_crit(x) and the interval over a grid of x", class = "btn-primary btn-sm"),
      p(class = "hint", "Fully specified models only. Each point requires several numerical integrals."), plotlyOutput(ns("profile"), height = 380))
  )
}

mod_sensitivity_server <- function(id, am) {
  moduleServer(id, function(input, output, session) {
    observe({ m <- am$model(); if (is.null(m)) return(); sync_x_slider(session, "x", m, isolate(input$x)) })
    hyp <- reactive(identical(input$mode, "hyp"))
    s <- reactive({ m <- need_model(am); x <- input$x; req(x); sens_at(m, x) })
    observeEvent(input$setd, { if (!hyp()) { d <- s()$delta$value; if (!is.na(d)) updateSliderInput(session, "dassumed", max = max(1, ceiling(d * 10) / 10 + 0.1), value = round(d, 3)) } })
    qty <- reactive({
      if (hyp()) { M <- if (isTRUE(input$h_inf)) Inf else (input$h_M %||% NA); mo <- input$h_muobs; d <- input$dassumed
        hi <- hypothetical_interval(mo, M, d); list(mu_obs = mo, M = M, delta = d, dcrit = hi$delta_crit, lower = hi$lower, upper = hi$upper, mu = NA_real_, B = NA_real_, bound = hi$bound,
          verdict = hi$verdict, M_status = list(status = "hypothetical", note = "user-supplied"), tight = NA_real_) }
      else { z <- s(); list(mu_obs = z$mu_obs$value, M = z$M$value, delta = z$delta$value, dcrit = z$delta_crit, lower = z$lower, upper = z$upper, mu = z$mu$value, B = z$B$value, bound = z$bound,
          verdict = z$verdict, M_status = z$M, tight = z$tightness, notes = list(mu = z$mu, obs = z$mu_obs)) } })
    delta_used <- reactive({ q <- qty(); if (hyp()) q$delta else q$delta })
    output$verdict <- renderUI({ q <- qty(); v <- q$verdict
      cls <- switch(v$code, preserved = "verdict-ok", boundary = "verdict-warn", not_guaranteed = "verdict-warn", "verdict-na")
      extra <- if (!hyp() && !is.na(q$tight)) sprintf(" Tightness |B|/(M\u03b4) = %.2f: the closer to 1, the less conservative the bound.", q$tight) else ""
      if (!hyp() && identical(q$M_status$status, "infinite")) { cls <- "verdict-bad"; v <- list(headline = "No finite sensitivity bound", detail = paste(q$M_status$note, "The sensitivity interval is unbounded; this is not an approximation but a feature of the specification.")) }
      div(class = paste("verdict", cls), div(class = "verdict-head", v$headline), div(class = "verdict-body", paste0(v$detail, extra))) })
    output$support_box <- renderUI({
      y0 <- input$ymin; y1 <- input$ymax
      if (is.null(y0) || is.null(y1) || is.na(y0) || is.na(y1)) return(NULL)
      if (y0 >= y1) return(div(class = "alert-bad", "The outcome support needs y_min < y_max."))
      q <- qty(); if (is.na(q$mu_obs)) return(NULL)
      b <- support_bounds(q$mu_obs, y0, y1, q$delta, q$M); f <- function(v) if (is.na(v)) "undefined" else fmt_num(v, 4)
      msg <- if (isTRUE(b$same_sign)) c("verdict-ok", "\u03b4(x) is below the support-based threshold: \u03bc(x) and \u03bc_obs(x) have the same sign, using only the bounded support.")
             else if (identical(b$same_sign, FALSE)) c("verdict-warn", "\u03b4(x) is not below the support-based threshold: with this support alone the sign of \u03bc(x) is not guaranteed (the bound is conservative).")
             else c("verdict-na", "The support-based threshold is not defined at this x.")
      card(card_header("Bounded support: what y_min and y_max alone imply (Remarks 4.1.2 and 4.1.3)"),
        tags$table(class = "mini-table", tags$tr(tags$th("Quantity"), tags$th("Value")),
          tags$tr(tags$td("max(|y_min|, |y_max|), an upper bound for M(x)"), tags$td(class = "num", f(b$Mb))),
          tags$tr(tags$td("worst-case interval for \u03bc(x) with no assumption on \u03b4: \u03bc_obs(x) \u00b1 2 max(|y_min|, |y_max|)"), tags$td(class = "num", sprintf("[%s, %s]", f(b$lower), f(b$upper)))),
          tags$tr(tags$td("support-based threshold |\u03bc_obs(x)| / max(|y_min|, |y_max|)"), tags$td(class = "num", f(b$delta_crit))),
          tags$tr(tags$td(if (hyp()) "assumed \u03b4(x)" else "model \u03b4(x)"), tags$td(class = "num", f(q$delta)))),
        div(class = paste("verdict", msg[1]), div(class = "verdict-body", msg[2])),
        if (identical(b$M_consistent, FALSE)) div(class = "alert-bad", sprintf("The calculated M(x) = %s exceeds max(|y_min|, |y_max|) = %s: the support entered is too narrow for this model.", f(q$M), f(b$Mb))))
    })
    output$gauge <- renderPlotly({ q <- qty(); plt_gauge(q$delta, q$dcrit, input$dassumed) })
    output$cone <- renderPlotly({ q <- qty(); validate(need(!is.na(q$mu_obs), "\u03bc_obs(x) is undefined."), need(!is.na(q$M) && is.finite(q$M), "M(x) is infinite or undefined: the interval is unbounded."))
      top <- max(c(q$delta, q$dcrit, input$dassumed, 0.05), na.rm = TRUE) * 1.5; top <- min(top, 2); d <- seq(0, top, length.out = 200); lo <- q$mu_obs - q$M * d; up <- q$mu_obs + q$M * d
      ser <- list(list(x = d, y = up, name = "upper bound", color = LAB$obs, width = 1.4), list(x = d, y = lo, name = "lower bound", color = LAB$obs, width = 1.4, fill = "tonexty", fillcolor = LAB$band),
                  list(x = d, y = rep(q$mu_obs, length(d)), name = "\u03bc_obs(x)", color = LAB$obs, dash = "dot", width = 1.4))
      p <- plt_series(ser, NULL, "assumed \u03b4(x)", "plausible values of \u03bc(x)", hlines = list(list(y = 0, color = LAB$ink, dash = "solid")),
        vlines = c(if (!is.na(q$dcrit)) list(list(x = q$dcrit, label = "\u0394_crit", color = LAB$ink, dash = "dash")), if (!hyp() && !is.na(q$delta)) list(list(x = q$delta, label = "model \u03b4", color = LAB$do))))
      if (!hyp() && !is.na(q$mu) && !is.na(q$delta)) p <- p |> add_markers(x = q$delta, y = q$mu, name = "true \u03bc(x) (model)", marker = list(color = LAB$do, size = 11, symbol = "diamond", line = list(color = "#fff", width = 1.5)))
      p })
    output$hplot <- renderPlotly({ m <- need_model(am); x <- input$x; req(x); r <- m$z_range(); zz <- seq(r[1], r[2], length.out = 300); vv <- m$Z$p(zz); h <- m$ratio(x, vv) - 1
      p <- plt_series(list(list(x = zz, y = h, name = "h\u2093(z) = c(F_X(x), F_Z(z)) \u2212 1", color = LAB$z)), NULL, "z", "h\u2093(z)", hlines = list(list(y = 0)))
      if (isTRUE(m$mean_status$ok)) { contrib <- m$m(rep(x, 300), vv) * h * m$Z$d(zz)
        p <- p |> add_lines(x = zz, y = contrib, name = "m(x,z) h\u2093(z) f_Z(z): integrand of B(x)", line = list(color = LAB$y, width = 2, dash = "dash"), yaxis = "y2") |>
          layout(yaxis2 = list(overlaying = "y", side = "right", title = "integrand", showgrid = FALSE)) }
      p })
    output$qtable <- renderUI({ q <- qty(); st <- if (hyp()) "hyp" else "calc"; f <- function(v) if (is.na(v)) "undefined" else fmt_num(v, 4)
      rows <- list(
        list("\u03bc_obs(x) = E[Y | X = x]", f(q$mu_obs), if (hyp()) badge("hyp") else tagList(badge("calc"), badge("ident")), "Def. 3.3.1"),
        list("M(x) = ess sup |m(x,z)|", f(q$M), if (hyp()) badge("hyp") else tagList(badge("calc"), span(class = "hint", q$M_status$status)), "Def. 4.1.3"),
        list("\u03b4(x) = E|h\u2093(Z)|", f(q$delta), if (hyp()) badge("hyp") else tagList(badge("calc"), badge("noid")), "Def. 4.1.2"),
        list("\u03bc(x) = E^{X\u2193}[Y | X = x]", f(q$mu), if (hyp()) badge("noid") else tagList(badge("calc"), badge("noid")), "Def. 3.3.1"),
        list("B(x) = \u03bc_obs(x) \u2212 \u03bc(x)", f(q$B), if (hyp()) badge("noid") else tagList(badge("calc"), badge("noid")), "Def. 3.3.2"),
        list("M(x)\u03b4(x): bound on |B(x)|", f(q$bound), badge(st), "Thm 4.1.1"),
        list("\u0394_crit(x) = |\u03bc_obs(x)| / M(x)", f(q$dcrit), badge(st), "Def. 4.1.4"),
        list("Interval for \u03bc(x)", if (is.na(q$lower)) "undefined" else sprintf("[%s, %s]", fmt_num(q$lower, 4), fmt_num(q$upper, 4)), badge(st), "Cor. 4.1.1"))
      tags$table(class = "mini-table", tags$tr(tags$th("Quantity"), tags$th("Value"), tags$th("Status"), tags$th("Source")),
        lapply(rows, function(r) tags$tr(tags$td(r[[1]]), tags$td(class = "num", r[[2]]), tags$td(r[[3]]), tags$td(class = "hint", r[[4]])))) })
    prof <- eventReactive(input$prof, { m <- need_model(am); r <- m$x_range(); d <- diff(r); xs <- seq(r[1] + 0.05 * d, r[2] - 0.05 * d, length.out = if (m$kind == "vine") 15 else 25)
      withProgress(message = "Profile over x", value = 0.4, sens_curves(m, xs)) })
    output$profile <- renderPlotly({ validate(need(input$prof > 0, "Press the button to compute the profile.")); d <- prof(); fin <- is.finite(d$lower) & is.finite(d$upper)
      validate(need(any(fin), "M(x) is infinite or undefined for this model; no finite interval exists."))
      p1 <- plt_series(list(list(x = d$x[fin], y = d$upper[fin], name = "upper", color = LAB$obs, width = 1.2), list(x = d$x[fin], y = d$lower[fin], name = "lower", color = LAB$obs, width = 1.2, fill = "tonexty", fillcolor = LAB$band),
        list(x = d$x, y = d$mu_obs, name = "\u03bc_obs(x)", color = LAB$obs, dash = "dot"), list(x = d$x, y = d$mu, name = "\u03bc(x)", color = LAB$do)), NULL, "x", "mean of Y", hlines = list(list(y = 0, color = LAB$ink, dash = "solid")))
      p2 <- plt_series(list(list(x = d$x, y = d$delta, name = "\u03b4(x)", color = LAB$do), list(x = d$x, y = d$delta_crit, name = "\u0394_crit(x)", color = LAB$ink, dash = "dash")), NULL, "x", "")
      subplot(p1, p2, nrows = 2, shareX = TRUE, heights = c(0.62, 0.38), titleY = TRUE, margin = 0.06) })
  })
}
