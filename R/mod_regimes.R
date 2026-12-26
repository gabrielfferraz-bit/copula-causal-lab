# mod_regimes.R -- Module III: observational versus interventional regimes

mod_regimes_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 300, open = TRUE,
      sliderInput(ns("x"), "Treatment level x", 0, 1, 0.5, step = 0.01),
      checkboxInput(ns("show_diff"), "Show interventional minus observational (heatmaps)", FALSE),
      p(class = "hint", "Blue always means observational, red interventional."),
      uiOutput(ns("indep_note"))),
    layout_columns(col_widths = c(6, 6),
      card(card_header(class = "hdr-obs", "Observational regime"), plotlyOutput(ns("dag_obs"), height = 260),
        withMathJax(div(class = "eq-block", HTML("\\[f(x,y,z)=f(y\\mid x,z)\\,f(x\\mid z)\\,f(z)\\]")))),
      card(card_header(class = "hdr-do", "Interventional regime (controlled assignment)"), plotlyOutput(ns("dag_do"), height = 260),
        withMathJax(div(class = "eq-block", HTML("\\[f^{X\\downarrow}(x,y,z)=f(y\\mid x,z)\\,f_X(x)\\,f_Z(z)\\]"))))),
    layout_columns(col_widths = c(7, 5),
      card(card_header("Copula representation (Justus, Thm 5.2.1; Ferraz, Thm 3.2.1)"),
        withMathJax(div(class = "eq-block", HTML("\\[f^{X\\downarrow}(x,y,z)=\\frac{f(x,y,z)}{c_{XZ}\\big(F_X(x),F_Z(z)\\big)}\\quad\\text{on }\\{c_{XZ}>0\\}\\]"))),
        conditionalPanel("!input.view_technical", p(EXPL$regimes_intuitive)),
        conditionalPanel("input.view_technical", withMathJax(p(HTML(EXPL$regimes_technical)))),
        p(class = "hint", "The copula density c is the dependence that the intervention removes. If X and Z are independent, c = 1 and the two regimes coincide.")),
      card(card_header("What changes and what stays the same"),
        tags$table(class = "mini-table",
          tags$tr(tags$th("Object"), tags$th("Status")),
          tags$tr(tags$td("Law of Z, f_Z"), tags$td(class = "same", "unchanged")), tags$tr(tags$td("Law of X, f_X"), tags$td(class = "same", "unchanged (marginal preserved)")),
          tags$tr(tags$td("Outcome kernel f(y | x, z)"), tags$td(class = "same", "unchanged")),
          tags$tr(tags$td("f(x | z)"), tags$td(class = "diff", "replaced by f_X(x)")), tags$tr(tags$td("Dependence between X and Z"), tags$td(class = "diff", "removed (copula \u2192 1)")),
          tags$tr(tags$td("Law of Z given X = x"), tags$td(class = "diff", "becomes f_Z")), tags$tr(tags$td("Law of Y"), tags$td(class = "diff", "changes in general"))),
        p(class = "hint", "A single point intervention do(X = x) fixes X at one value. This intervention draws X from its own marginal law, independently of Z: it is a mixture of the point interventions do(X = x), weighted by f_X(x)."))),
    layout_columns(col_widths = c(4, 4, 4),
      card(card_header("Joint density of (X, Z): observational"), plotlyOutput(ns("jxz_obs"), height = 320)),
      card(card_header("Joint density of (X, Z): interventional"), plotlyOutput(ns("jxz_do"), height = 320)),
      card(card_header("Law of Z given X = x"), plotlyOutput(ns("z_given_x"), height = 320))),
    layout_columns(col_widths = c(4, 4, 4),
      card(card_header("Joint density of (X, Y): observational"), plotlyOutput(ns("jxy_obs"), height = 320)),
      card(card_header("Joint density of (X, Y): interventional"), plotlyOutput(ns("jxy_do"), height = 320)),
      card(card_header("Marginals: X and Z invariant, Y changes"), plotlyOutput(ns("marg"), height = 320))),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Conditional density of Y given X = x"), plotlyOutput(ns("cd_pdf"), height = 340)),
      card(card_header("Conditional CDF of Y given X = x"), plotlyOutput(ns("cd_cdf"), height = 340))),
    card(card_header("Distribution of Y at several treatment levels"), plotlyOutput(ns("multi"), height = 360))
  )
}

mod_regimes_server <- function(id, am) {
  moduleServer(id, function(input, output, session) {
    observe({ m <- am$model(); if (is.null(m)) return(); sync_x_slider(session, "x", m, isolate(input$x)) })
    heavy <- reactive({ m <- need_model(am); m$kind == "vine" })
    nx <- reactive(if (heavy()) 28 else 44); ny <- reactive(if (heavy()) 36 else 56)
    xs_grid <- reactive({ m <- need_model(am); r <- m$x_range(); d <- diff(r); seq(r[1] + 0.01 * d, r[2] - 0.01 * d, length.out = nx()) })
    ys_grid <- reactive({ m <- need_model(am); r <- m$y_range(); seq(r[1], r[2], length.out = ny()) })
    zs_grid <- reactive({ m <- need_model(am); r <- m$z_range(); d <- diff(r); seq(r[1] + 0.01 * d, r[2] - 0.01 * d, length.out = 48) })
    output$dag_obs <- renderPlotly(plt_dag("confounding", "Z \u2192 X, Z \u2192 Y, X \u2192 Y"))
    output$dag_do <- renderPlotly(plt_dag("interventional", "arrow Z \u2192 X removed; X and Z independent"))
    output$indep_note <- renderUI({ m <- need_model(am); xs <- seq(m$x_range()[1], m$x_range()[2], length.out = 7)[2:6]; vs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
      dev <- max(vapply(xs, function(x) max(abs(m$ratio(x, vs) - 1)), numeric(1)))
      if (dev < 1e-8) div(class = "badge-ok", "X and Z are independent in this model (c \u2261 1): both regimes coincide.") else div(class = "badge-info", sprintf("Largest deviation of c from 1 on a coarse grid: %.3f", dev)) })
    jxz <- function(reg) { m <- need_model(am); joint_xz(m, xs_grid(), zs_grid(), reg) }
    zmx <- reactive({ max(jxz("obs"), jxz("do")) })
    output$jxz_obs <- renderPlotly({ M <- if (isTRUE(input$show_diff)) jxz("do") - jxz("obs") else jxz("obs")
      if (isTRUE(input$show_diff)) plt_heat(M, xs_grid(), zs_grid(), "do \u2212 obs", "x", "z", "", SCALE_DIV, hover_z = "difference", zmin = -max(abs(M)), zmax = max(abs(M)))
      else plt_heat(M, xs_grid(), zs_grid(), NULL, "x", "z", "f(x,z)", SCALE_OBS, zmin = 0, zmax = zmx(), hover_z = "f") })
    output$jxz_do <- renderPlotly(plt_heat(jxz("do"), xs_grid(), zs_grid(), NULL, "x", "z", "f(x,z)", SCALE_DO, zmin = 0, zmax = zmx(), hover_z = "f"))
    output$z_given_x <- renderPlotly({ m <- need_model(am); x <- input$x; req(x); r <- m$z_range(); zs <- seq(r[1], r[2], length.out = 300); vs <- m$Z$p(zs)
      plt_series(list(list(x = zs, y = m$ratio(x, vs) * m$Z$d(zs), name = "f(z | x), observational", color = LAB$obs), list(x = zs, y = m$Z$d(zs), name = "f_Z(z) = f(z | x), interventional", color = LAB$do, dash = "dash")),
        sprintf("Law of Z given X = %.3g", x), "z", "density") })
    jxy <- function(reg) { m <- need_model(am); joint_xy(m, xs_grid(), ys_grid(), reg, if (heavy()) 100 else 160) }
    jxy_both <- reactive(list(obs = jxy("obs"), do = jxy("do")))
    output$jxy_obs <- renderPlotly({ J <- jxy_both(); zm <- max(J$obs, J$do)
      if (isTRUE(input$show_diff)) { D <- J$do - J$obs; plt_heat(D, xs_grid(), ys_grid(), "do \u2212 obs", "x", "y", "", SCALE_DIV, zmin = -max(abs(D)), zmax = max(abs(D)), hover_z = "difference") }
      else plt_heat(J$obs, xs_grid(), ys_grid(), NULL, "x", "y", "f(x,y)", SCALE_OBS, zmin = 0, zmax = zm, hover_z = "f") })
    output$jxy_do <- renderPlotly({ J <- jxy_both(); plt_heat(J$do, xs_grid(), ys_grid(), NULL, "x", "y", "f(x,y)", SCALE_DO, zmin = 0, zmax = max(J$obs, J$do), hover_z = "f") })
    output$marg <- renderPlotly({ m <- need_model(am); yr <- m$y_range(); yy <- seq(yr[1], yr[2], length.out = 90); xr <- m$x_range(); xx <- seq(xr[1], xr[2], length.out = 90); zr <- m$z_range(); zz <- seq(zr[1], zr[2], length.out = 90)
      fy_o <- marginal_y(m, yy, "obs", if (heavy()) 24 else 40, if (heavy()) 60 else 100); fy_d <- marginal_y(m, yy, "do", if (heavy()) 24 else 40, if (heavy()) 60 else 100)
      p <- plot_ly() |> add_lines(x = xx, y = m$fx(xx), name = "f_X (both)", line = list(color = LAB$x, width = 2.2)) |> add_lines(x = zz, y = m$Z$d(zz), name = "f_Z (both)", line = list(color = LAB$z, width = 2.2)) |>
        add_lines(x = yy, y = fy_o, name = "f_Y observational", line = list(color = LAB$obs, width = 2.4)) |> add_lines(x = yy, y = fy_d, name = "f_Y interventional", line = list(color = LAB$do, width = 2.4, dash = "dash"))
      lab_layout(p, NULL, "value of the variable", "density") })
    cd <- function(what) { m <- need_model(am); x <- input$x; req(x); ys <- ys_grid(); ys <- seq(min(ys), max(ys), length.out = 220)
      list(ys = ys, obs = cond_y(m, x, ys, "obs", what), do = cond_y(m, x, ys, "do", what)) }
    output$cd_pdf <- renderPlotly({ d <- cd("pdf"); plt_series(list(list(x = d$ys, y = d$obs, name = "f(y | x): observational", color = LAB$obs), list(x = d$ys, y = d$do, name = "f^{X\u2193}(y | x) = \u222b f(y|x,z) f_Z(z) dz", color = LAB$do, dash = "dash")),
        sprintf("X = %.3g", input$x), "y", "density") })
    output$cd_cdf <- renderPlotly({ d <- cd("cdf"); plt_series(list(list(x = d$ys, y = d$obs, name = "observational", color = LAB$obs), list(x = d$ys, y = d$do, name = "interventional", color = LAB$do, dash = "dash")),
        sprintf("X = %.3g", input$x), "y", "conditional CDF") })
    output$multi <- renderPlotly({ m <- need_model(am); r <- m$x_range(); d <- diff(r); xv <- r[1] + c(0.2, 0.5, 0.8) * d; ys <- seq(m$y_range()[1], m$y_range()[2], length.out = 160)
      ps <- lapply(seq_along(xv), function(i) { o <- cond_y(m, xv[i], ys, "obs", "pdf", 160); dd <- cond_y(m, xv[i], ys, "do", "pdf", 160)
        p <- plot_ly() |> add_lines(x = ys, y = o, name = "observational", line = list(color = LAB$obs, width = 2.2), showlegend = (i == 1)) |>
          add_lines(x = ys, y = dd, name = "interventional", line = list(color = LAB$do, width = 2.2, dash = "dash"), showlegend = (i == 1))
        layout(p, xaxis = list(title = "y"), annotations = list(list(text = sprintf("x = %.3g", xv[i]), x = 0.5, y = 1.05, xref = "paper", yref = "paper", showarrow = FALSE))) })
      p <- subplot(ps, nrows = 1, shareY = TRUE, titleX = TRUE, margin = 0.03)
      config(layout(p, legend = list(orientation = "h", x = 0, y = -0.25), paper_bgcolor = "rgba(0,0,0,0)", font = list(family = LAB_FONT, color = LAB$ink, size = 12)), displaylogo = FALSE) })
  })
}
