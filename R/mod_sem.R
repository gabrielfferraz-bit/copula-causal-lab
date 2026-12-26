# mod_sem.R -- Module II: structural equation model builder (Z = e_Z, X = f_X(Z, e_X), Y = f_Y(X, Z, e_Y))
# Safe by construction: only predefined parameterised functions are offered, no eval() of user text.

.num0 <- function(v, d = 0) if (is.null(v) || length(v) == 0 || is.na(v)) d else v

nl_inputs <- function(ns, pre, label_var) {
  tagList(selectInput(ns(paste0(pre, "_nl_type")), sprintf("Bounded nonlinear term in %s", label_var), NL_CHOICES, "none", width = "100%"),
    conditionalPanel(sprintf("input['%s'] != 'none'", ns(paste0(pre, "_nl_type"))),
      layout_columns(col_widths = c(6, 6), numericInput(ns(paste0(pre, "_nl_amp")), "amplitude", 1, step = 0.1), numericInput(ns(paste0(pre, "_nl_freq")), "frequency", 1, step = 0.1))))
}

mod_sem_ui <- function(id) {
  ns <- NS(id); xd <- x_eq_default(); yd <- y_eq_default()
  coef_row <- function(prefix, labs, vals, start = 1) do.call(layout_columns, c(list(col_widths = rep(floor(12 / length(vals)), length(vals))),
    lapply(seq_along(vals), function(k) numericInput(ns(paste0(prefix, start + k - 1)), labs[k], vals[k], step = 0.1))))
  layout_sidebar(
    sidebar = sidebar(width = 360, open = TRUE,
      accordion(open = c("Distribution of Z", "Y = f_Y(X, Z, \u03b5_Y)"), multiple = TRUE,
        accordion_panel("Distribution of Z", p(class = "hint", "Z = \u03b5_Z. All exogenous errors are mutually independent."),
          dist_picker_ui(ns, "z", "Z (unobserved common cause)", "normal", list(mean = 0, sd = 1))),
        accordion_panel("X = f_X(Z, \u03b5_X)",
          numericInput(ns("x_a0"), "intercept a", xd$a0, step = 0.1),
          coef_row("x_b", c("b\u2081 Z", "b\u2082 Z\u00b2", "b\u2083 Z\u00b3"), xd$poly[1:3]),
          coef_row("x_b", c("b\u2084 Z\u2074", "b\u2085 Z\u2075"), xd$poly[4:5], start = 4),
          nl_inputs(ns, "x", "Z"),
          sliderInput(ns("x_kappa"), "Noise interaction \u03ba: scale of \u03b5_X is exp(\u03ba tanh Z)", -1.5, 1.5, 0, step = 0.1),
          dist_picker_ui(ns, "ex", "\u03b5_X distribution", "normal", list(mean = 0, sd = 1)),
          checkboxInput(ns("x_center"), "Centre \u03b5_X at its mean (when finite)", FALSE)),
        accordion_panel("Y = f_Y(X, Z, \u03b5_Y)",
          numericInput(ns("y_a0"), "intercept a", yd$a0, step = 0.1),
          coef_row("y_bx", c("X", "X\u00b2", "X\u00b3"), yd$px), coef_row("y_bz", c("Z", "Z\u00b2", "Z\u00b3"), yd$pz[1:3]), coef_row("y_bz", c("Z\u2074", "Z\u2075"), yd$pz[4:5], start = 4),
          coef_row("y_d", c("X\u00b7Z", "X\u00b7Z\u00b2", "X\u00b2\u00b7Z"), yd$cross),
          nl_inputs(ns, "ynx", "X"), nl_inputs(ns, "ynz", "Z"),
          sliderInput(ns("y_kx"), "Scale interaction with X: exp(\u03ba\u2093 tanh X)", -1.5, 1.5, 0, step = 0.1),
          sliderInput(ns("y_kz"), "Scale interaction with Z: exp(\u03ba_z tanh Z)", -1.5, 1.5, 0, step = 0.1),
          dist_picker_ui(ns, "ey", "\u03b5_Y distribution", "normal", list(mean = 0, sd = 0.5)),
          checkboxInput(ns("y_center"), "Centre \u03b5_Y at its mean (when finite)", TRUE)))),
    uiOutput(ns("banner")),
    navset_card_tab(
      nav_panel("Equations and graph",
        layout_columns(col_widths = c(7, 5),
          card(card_header("Structural equations"), uiOutput(ns("eqs")), uiOutput(ns("mean_msg"))),
          card(card_header("Causal graph"), plotlyOutput(ns("dag"), height = 320)))),
      nav_panel("Distributions",
        layout_columns(col_widths = c(6, 6),
          card(card_header("Z: density and CDF"), plotlyOutput(ns("z_plot"), height = 330)),
          card(card_header("\u03b5_X and \u03b5_Y"), plotlyOutput(ns("eps_plot"), height = 330))),
        layout_columns(col_widths = c(6, 6),
          card(card_header("X given Z = z (three values of z)"), plotlyOutput(ns("xz_curves"), height = 330)),
          card(card_header("Marginal distribution of X"), plotlyOutput(ns("x_marg"), height = 330)))),
      nav_panel("Conditional structure",
        layout_columns(col_widths = c(6, 6),
          card(card_header("Density of X given Z: f(x | z)"), plotlyOutput(ns("fxz_heat"), height = 360)),
          card(card_header("Copula implied by the structural equations: c(F_X(x), F_Z(z))"), plotlyOutput(ns("implied"), height = 360))),
        layout_columns(col_widths = c(6, 6),
          card(card_header("Conditional mean m(x, z) = E[Y | X = x, Z = z]"), plotlyOutput(ns("m_surf"), height = 400)),
          card(card_header("Conditional law of Y given (X = x, Z = z)"),
            sliderInput(ns("x0"), "x", 0, 1, 0.5, step = 0.01, width = "260px"), plotlyOutput(ns("fy_slices"), height = 330)))),
      nav_panel("Simulation",
        layout_columns(col_widths = c(4, 8),
          div(sliderInput(ns("nsim"), "Sample size", 500, 5000, 2000, step = 500), p(class = "hint", "Seeded (seed 1) so that demonstrations are reproducible."), tableOutput(ns("sim_tab"))),
          card(plotlyOutput(ns("sim3d"), height = 480)))))
  )
}

mod_sem_server <- function(id, shared, active_model) {
  moduleServer(id, function(input, output, session) {
    z_d <- reactive(dist_picker_value(input, "z"))
    x_eq <- reactive({ xd <- x_eq_default()
      list(a0 = .num0(input$x_a0), poly = vapply(1:5, function(k) .num0(input[[paste0("x_b", k)]]), numeric(1)),
        nl_type = input$x_nl_type %||% "none", nl_amp = .num0(input$x_nl_amp, 1), nl_freq = .num0(input$x_nl_freq, 1), kappa = .num0(input$x_kappa),
        eps = dist_picker_value(input, "ex") %||% xd$eps, center = isTRUE(input$x_center)) })
    y_eq <- reactive({ yd <- y_eq_default()
      list(a0 = .num0(input$y_a0), px = vapply(1:3, function(k) .num0(input[[paste0("y_bx", k)]]), numeric(1)),
        pz = vapply(1:5, function(k) .num0(input[[paste0("y_bz", k)]]), numeric(1)), cross = vapply(1:3, function(k) .num0(input[[paste0("y_d", k)]]), numeric(1)),
        nlx = list(type = input$ynx_nl_type %||% "none", amp = .num0(input$ynx_nl_amp, 1), freq = .num0(input$ynx_nl_freq, 1)),
        nlz = list(type = input$ynz_nl_type %||% "none", amp = .num0(input$ynz_nl_amp, 1), freq = .num0(input$ynz_nl_freq, 1)),
        kx = .num0(input$y_kx), kz = .num0(input$y_kz), eps = dist_picker_value(input, "ey") %||% yd$eps, center = isTRUE(input$y_center)) })
    sem_spec <- reactive(list(z = z_d(), xz = list(mode = "struct", x_eq = x_eq()), y = list(mode = "struct", y_eq = y_eq())))
    sem_spec_d <- debounce(sem_spec, 300)
    mod <- reactive({ tryCatch(model_struct(sem_spec_d()), error = function(e) { attr(e, "msg") <- conditionMessage(e); structure(list(msg = conditionMessage(e)), class = "model_error") }) })
    ok <- function() { m <- mod(); validate(need(!inherits(m, "model_error"), if (inherits(m, "model_error")) m$msg else "")); m }

    output$banner <- renderUI({ am <- active_model$label()
      div(class = "banner", HTML(sprintf("This page always shows the <b>structural-equation</b> model built here. The model used by the analysis tabs is chosen in the header (currently: <b>%s</b>).", am))) })
    output$eqs <- renderUI({ m <- ok(); L <- m$latex()
      withMathJax(tagList(lapply(L, function(l) div(class = "eq-block", HTML(sprintf("\\[%s\\]", l)))),
        p(class = "hint", HTML("\\(\\varepsilon_Z,\\varepsilon_X,\\varepsilon_Y\\) are mutually independent, so the only source of dependence between X and Y beyond the direct effect is Z.")))) })
    output$mean_msg <- renderUI({ m <- ok(); if (isTRUE(m$mean_status$ok)) NULL else div(class = "alert-bad", m$mean_status$reason) })
    output$dag <- renderPlotly(plt_dag("confounding", "Z \u2192 X, Z \u2192 Y, X \u2192 Y"))

    output$z_plot <- renderPlotly({ m <- ok(); r <- dist_range(m$Z); zz <- seq(r[1], r[2], length.out = 300)
      plt_series(list(list(x = zz, y = m$Z$d(zz), name = "density f_Z", color = LAB$z), list(x = zz, y = m$Z$p(zz), name = "CDF F_Z", color = LAB$mute, dash = "dash")), dist_summary(m$Z), "z", "") })
    output$eps_plot <- renderPlotly({ m <- ok(); ex <- m$X$eps; ey <- m$Y$eps
      rx <- dist_range(ex, 0.01); ry <- dist_range(ey, 0.01); a <- seq(rx[1], rx[2], length.out = 250); b <- seq(ry[1], ry[2], length.out = 250)
      plt_series(list(list(x = a, y = ex$d(a), name = "\u03b5_X", color = LAB$x), list(x = b, y = ey$d(b), name = "\u03b5_Y", color = LAB$y)), "Densities of the exogenous errors", "value", "density") })
    output$xz_curves <- renderPlotly({ m <- ok(); xr <- m$x_range(); xs <- seq(xr[1], xr[2], length.out = 250); vs <- c(0.1, 0.5, 0.9); cols <- c(LAB$x, LAB$obs, LAB$do)
      plt_series(lapply(seq_along(vs), function(i) list(x = xs, y = m$fxz(xs, rep(vs[i], length(xs))), name = sprintf("z = %.2f (F_Z = %.1f)", m$Z$q(vs[i]), vs[i]), color = cols[i])), "f(x | z)", "x", "density") })
    output$x_marg <- renderPlotly({ m <- ok(); xr <- m$x_range(); xs <- seq(xr[1], xr[2], length.out = 120)
      plt_series(list(list(x = xs, y = m$fx(xs), name = "f_X (numerical integral over Z)", color = LAB$x), list(x = xs, y = m$Fx(xs), name = "F_X", color = LAB$mute, dash = "dash")), "Marginal of X = \u222b f(x|z) f_Z(z) dz", "x", "") })
    output$fxz_heat <- renderPlotly({ m <- ok(); xr <- m$x_range(); zr <- m$z_range(); xs <- seq(xr[1], xr[2], length.out = 60); zs <- seq(zr[1], zr[2], length.out = 60)
      M <- joint_xz(m, xs, zs, "obs"); fz <- m$Z$d(zs); F <- M / matrix(fz, nrow = 60, ncol = 60, byrow = TRUE)
      plt_heat(F, zs, xs, NULL, "z", "x", "f(x|z)", SCALE_OBS, contour = TRUE, hover_z = "f") })
    output$implied <- renderPlotly({ m <- ok(); ic <- m$implied_copula(41)
      plt_heat(ic$c, ic$u, ic$v, NULL, "F_X(x)", "F_Z(z)", "c", SCALE_DO, contour = TRUE, zmax = as.numeric(quantile(ic$c, 0.985)), hover_z = "c") })
    observe({ m <- mod(); if (inherits(m, "model_error")) return(); r <- unname(as.numeric(m$x_range())); updateSliderInput(session, "x0", min = signif(r[1], 3), max = signif(r[2], 3), value = signif(mean(r), 3), step = signif(diff(r) / 200, 2)) })
    output$m_surf <- renderPlotly({ m <- ok(); validate(need(isTRUE(m$mean_status$ok), m$mean_status$reason))
      xr <- m$x_range(); zr <- m$z_range(); xs <- seq(xr[1], xr[2], length.out = 36); zs <- seq(zr[1], zr[2], length.out = 36)
      G <- expand.grid(x = xs, z = zs); M <- matrix(m$Y$m(G$x, G$z), 36); plt_surface(M, xs, zs, NULL, "x", "z", "m(x,z)", SCALE_NEUT) })
    output$fy_slices <- renderPlotly({ m <- ok(); x0 <- input$x0 %||% mean(m$x_range()); vs <- c(0.1, 0.5, 0.9); cols <- c(LAB$x, LAB$obs, LAB$do)
      yr <- m$y_range(); ys <- seq(yr[1], yr[2], length.out = 250)
      plt_series(lapply(seq_along(vs), function(i) list(x = ys, y = m$fy_xz(ys, rep(x0, 250), rep(vs[i], 250)), name = sprintf("z = %.2f", m$Z$q(vs[i])), color = cols[i])),
        sprintf("f(y | x = %.2f, z)", x0), "y", "density") })
    sim <- reactive({ m <- ok(); n <- input$nsim %||% 2000; with_seed(1, list(obs = m$sim_obs(n), do = m$sim_do(n))) })
    output$sim3d <- renderPlotly({ s <- sim(); plt_scatter3d(s$obs, sprintf("Simulated (X, Y, Z), n = %d", nrow(s$obs)), LAB$obs) })
    output$sim_tab <- renderTable({ s <- sim()$obs; data.frame(Statistic = c("mean X", "mean Y", "sd X", "sd Y", "cor(X,Y)", "cor(X,Z)", "cor(Y,Z)"),
      Value = round(c(mean(s$X), mean(s$Y), sd(s$X), sd(s$Y), cor(s$X, s$Y), cor(s$X, s$Z), cor(s$Y, s$Z)), 4)) }, striped = TRUE, spacing = "s")

    # ---- presets -------------------------------------------------------------------------------------
    observeEvent(shared$preset, {
      sp <- shared$preset$spec; req(sp)
      if (identical(sp$xz$mode, "struct")) {
        set_dist_picker(session, "z", sp$z$family, sp$z$par); xe <- sp$xz$x_eq
        updateNumericInput(session, "x_a0", value = xe$a0); for (k in 1:5) updateNumericInput(session, paste0("x_b", k), value = xe$poly[k])
        updateSelectInput(session, "x_nl_type", selected = xe$nl_type); updateNumericInput(session, "x_nl_amp", value = xe$nl_amp); updateNumericInput(session, "x_nl_freq", value = xe$nl_freq)
        updateSliderInput(session, "x_kappa", value = xe$kappa); set_dist_picker(session, "ex", xe$eps$family, xe$eps$par); updateCheckboxInput(session, "x_center", value = isTRUE(xe$center))
      }
      if (identical(sp$y$mode, "struct")) {
        ye <- sp$y$y_eq; updateNumericInput(session, "y_a0", value = ye$a0)
        for (k in 1:3) { updateNumericInput(session, paste0("y_bx", k), value = ye$px[k]); updateNumericInput(session, paste0("y_d", k), value = ye$cross[k]) }
        for (k in 1:5) updateNumericInput(session, paste0("y_bz", k), value = ye$pz[k])
        updateSelectInput(session, "ynx_nl_type", selected = ye$nlx$type); updateNumericInput(session, "ynx_nl_amp", value = ye$nlx$amp); updateNumericInput(session, "ynx_nl_freq", value = ye$nlx$freq)
        updateSelectInput(session, "ynz_nl_type", selected = ye$nlz$type); updateNumericInput(session, "ynz_nl_amp", value = ye$nlz$amp); updateNumericInput(session, "ynz_nl_freq", value = ye$nlz$freq)
        updateSliderInput(session, "y_kx", value = ye$kx); updateSliderInput(session, "y_kz", value = ye$kz)
        set_dist_picker(session, "ey", ye$eps$family, ye$eps$par); updateCheckboxInput(session, "y_center", value = isTRUE(ye$center))
      }
    }, ignoreInit = TRUE)

    list(z = z_d, x_eq = x_eq, y_eq = y_eq)
  })
}
