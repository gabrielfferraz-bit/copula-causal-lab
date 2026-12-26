# mod_means.R -- Module IV: interventional means, observational means and causal contrasts

mod_means_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 310, open = TRUE,
      sliderInput(ns("x"), "Treatment level x", 0, 1, 0.5, step = 0.01),
      hr(), h6("Pairwise contrast"), p(class = "hint", "ATE(x\u2081, x\u2082) = \u03bc(x\u2081) \u2212 \u03bc(x\u2082): a contrast between two interventional means for continuous treatment levels."),
      sliderInput(ns("x1"), "x\u2081", 0, 1, 0.75, step = 0.01), sliderInput(ns("x2"), "x\u2082", 0, 1, 0.25, step = 0.01),
      hr(), checkboxInput(ns("show_slope"), "Show slopes d\u03bc/dx and d\u03bc_obs/dx (labelled approximation)", FALSE),
      actionButton(ns("mc"), "Monte Carlo check (simulated data)", class = "btn-outline-primary btn-sm"),
      p(class = "hint", "Simulates the data-generating process in both regimes and overlays binned means on the curves.")),
    uiOutput(ns("status_msg")),
    layout_columns(col_widths = c(4, 4, 4), fill = FALSE,
      value_box(title = "\u03bc(x): interventional mean", value = textOutput(ns("v_mu")), theme = "danger"),
      value_box(title = "\u03bc_obs(x): observational mean", value = textOutput(ns("v_obs")), theme = "primary"),
      value_box(title = "B(x) = \u03bc_obs(x) \u2212 \u03bc(x)", value = textOutput(ns("v_B")), theme = "secondary")),
    layout_columns(col_widths = c(7, 5),
      card(card_header("Response curves"), plotlyOutput(ns("curves"), height = 400)),
      card(card_header("Confounding bias B(x)"), plotlyOutput(ns("bias"), height = 400))),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Conditional mean m(x, z) = E[Y | X = x, Z = z]"),
        radioButtons(ns("mview"), NULL, c("as a function of x, for three values of z" = "x", "as a function of z, at the selected x" = "z"), inline = TRUE),
        plotlyOutput(ns("mplot"), height = 330)),
      card(card_header("Interventional contrast"), uiOutput(ns("contrast")), plotlyOutput(ns("contrast_plot"), height = 250))),
    conditionalPanel(sprintf("input['%s']", ns("show_slope")),
      card(card_header("Slopes and Simpson-type reversal"), p(class = "hint", "Shaded regions: the observational and interventional slopes have opposite signs, a continuous analogue of Simpson's reversal. Finite differences on the plotted grid."),
        plotlyOutput(ns("slopes"), height = 320)))
  )
}

mod_means_server <- function(id, am) {
  moduleServer(id, function(input, output, session) {
    observe({ m <- am$model(); if (is.null(m)) return()
      sync_x_slider(session, "x", m, isolate(input$x)); r <- unname(as.numeric(m$x_range())); d <- diff(r)
      updateSliderInput(session, "x1", min = signif(r[1] + 0.01 * d, 3), max = signif(r[2] - 0.01 * d, 3), value = signif(r[1] + 0.75 * d, 3), step = signif(d / 200, 2))
      updateSliderInput(session, "x2", min = signif(r[1] + 0.01 * d, 3), max = signif(r[2] - 0.01 * d, 3), value = signif(r[1] + 0.25 * d, 3), step = signif(d / 200, 2)) })
    xs <- reactive({ m <- need_model(am); r <- m$x_range(); d <- diff(r); seq(r[1] + 0.03 * d, r[2] - 0.03 * d, length.out = if (m$kind == "vine") 25 else 41) })
    curves <- reactive({ m <- need_model(am); x <- xs()
      withProgress(message = "Evaluating mu(x) and mu_obs(x)", value = 0.5, { data.frame(x = x, mu = mean_curve(m, x, "do"), mu_obs = mean_curve(m, x, "obs")) }) })
    status <- reactive({ m <- need_model(am); m$mean_status })
    output$status_msg <- renderUI({ s <- status(); if (isTRUE(s$ok)) NULL else div(class = "alert-bad", HTML(paste0("<b>Expectation-based quantities are not reported.</b> ", s$reason))) })
    pt <- reactive({ m <- need_model(am); x <- input$x; req(x); list(mu = mean_do(m, x), obs = mean_obs(m, x), B = bias_x(m, x)) })
    show <- function(s) if (is.na(s$value)) "undefined" else fmt_num(s$value, 4)
    output$v_mu <- renderText(show(pt()$mu)); output$v_obs <- renderText(show(pt()$obs)); output$v_B <- renderText(show(pt()$B))
    mc <- eventReactive(input$mc, { m <- need_model(am); withProgress(message = "Simulating", value = 0.3, {
      s <- with_seed(2026, list(obs = m$sim_obs(150000), do = m$sim_do(150000)))
      r <- range(xs()); br <- seq(r[1], r[2], length.out = 17); mid <- (br[-1] + br[-length(br)]) / 2
      bin <- function(d) vapply(seq_along(mid), function(i) { k <- d$X >= br[i] & d$X < br[i + 1]; if (sum(k) < 30) NA_real_ else mean(d$Y[k]) }, numeric(1))
      data.frame(x = mid, obs = bin(s$obs), do = bin(s$do)) }) })
    output$curves <- renderPlotly({ d <- curves(); x0 <- input$x; req(x0)
      ser <- list(list(x = d$x, y = d$mu_obs, name = "\u03bc_obs(x) = E[Y | X = x]", color = LAB$obs), list(x = d$x, y = d$mu, name = "\u03bc(x) = E^{X\u2193}[Y | X = x]", color = LAB$do))
      p <- plt_series(ser, NULL, "treatment level x", "mean of Y", vlines = list(list(x = x0, label = sprintf("x = %.3g", x0), color = LAB$mute)))
      if (!is.null(input$mc) && input$mc > 0) { b <- tryCatch(mc(), error = function(e) NULL)
        if (!is.null(b)) p <- p |> add_markers(x = b$x, y = b$obs, name = "simulated mean (obs)", marker = list(color = LAB$obs, size = 7, symbol = "circle-open", line = list(width = 2))) |>
          add_markers(x = b$x, y = b$do, name = "simulated mean (do)", marker = list(color = LAB$do, size = 7, symbol = "diamond-open", line = list(width = 2))) }
      p })
    output$bias <- renderPlotly({ d <- curves(); plt_series(list(list(x = d$x, y = d$mu_obs - d$mu, name = "B(x)", color = LAB$ink, fill = "tozeroy", fillcolor = "rgba(20,32,46,0.08)")), NULL, "treatment level x", "B(x) = \u03bc_obs(x) \u2212 \u03bc(x)",
      hlines = list(list(y = 0))) })
    output$mplot <- renderPlotly({ m <- need_model(am); validate(need(isTRUE(m$mean_status$ok), m$mean_status$reason)); cols <- c(LAB$x, LAB$obs, LAB$do); vs <- c(0.1, 0.5, 0.9)
      if (input$mview == "x") { x <- xs(); plt_series(lapply(seq_along(vs), function(i) list(x = x, y = m$m(x, rep(vs[i], length(x))), name = sprintf("z = %.3g (F_Z = %.1f)", m$Z$q(vs[i]), vs[i]), color = cols[i])), NULL, "x", "m(x, z)") }
      else { zr <- m$z_range(); zz <- seq(zr[1], zr[2], length.out = 150); vv <- m$Z$p(zz); x0 <- input$x
        plt_series(list(list(x = zz, y = m$m(rep(x0, 150), vv), name = sprintf("m(%.3g, z)", x0), color = LAB$y)), NULL, "z", "m(x, z)") } })
    output$contrast <- renderUI({ m <- need_model(am); a <- ate(m, input$x1, input$x2)
      if (is.na(a$value)) div(class = "alert-bad", HTML(paste0("Contrast undefined. ", a$note)))
      else withMathJax(tagList(div(class = "eq-block", HTML(sprintf("\\[\\mathrm{ATE}(%.3g,%.3g)=\\mu(%.3g)-\\mu(%.3g)=%s\\]", input$x1, input$x2, input$x1, input$x2, fmt_num(a$value, 4)))),
        p(class = "hint", a$note))) })
    output$contrast_plot <- renderPlotly({ m <- need_model(am); a <- mean_do(m, input$x1); b <- mean_do(m, input$x2); validate(need(!is.na(a$value) && !is.na(b$value), "\u03bc(x) is undefined here."))
      plot_ly(x = c(sprintf("\u03bc(%.3g)", input$x1), sprintf("\u03bc(%.3g)", input$x2)), y = c(a$value, b$value), type = "bar", marker = list(color = c(LAB$do, "#e9a5ae"))) |> lab_layout(NULL, NULL, "interventional mean", legend = FALSE) })
    output$slopes <- renderPlotly({ d <- curves(); g <- function(y, x) { n <- length(x); c((y[2] - y[1]) / (x[2] - x[1]), (y[3:n] - y[1:(n - 2)]) / (x[3:n] - x[1:(n - 2)]), (y[n] - y[n - 1]) / (x[n] - x[n - 1])) }
      so <- g(d$mu_obs, d$x); sd_ <- g(d$mu, d$x); opp <- so * sd_ < 0
      p <- plt_series(list(list(x = d$x, y = so, name = "d\u03bc_obs/dx", color = LAB$obs), list(x = d$x, y = sd_, name = "d\u03bc/dx", color = LAB$do)), NULL, "x", "slope", hlines = list(list(y = 0)))
      if (any(opp, na.rm = TRUE)) { r <- rle(opp); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
        sh <- lapply(which(r$values), function(k) list(type = "rect", xref = "x", yref = "paper", x0 = d$x[max(starts[k] - 1, 1)], x1 = d$x[min(ends[k] + 1, length(d$x))], y0 = 0, y1 = 1, fillcolor = "rgba(183,121,31,0.16)", line = list(width = 0)))
        p <- layout(p, shapes = sh) }
      p })
  })
}
