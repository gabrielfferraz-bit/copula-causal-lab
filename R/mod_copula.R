# mod_copula.R -- Module I: copula laboratory (bivariate lab, comparison, parameter sweep, trivariate D-vine)

cop_grid <- function(cop, what = c("pdf", "cdf"), n = 50, lim = 0.01) {
  what <- match.arg(what)
  g <- seq(lim, 1 - lim, length.out = n); G <- expand.grid(u = g, v = g)
  list(g = g, M = matrix(cop[[what]](G$u, G$v), n, n))
}

par_latex <- function(cop) {
  f <- function(v) format(round(v, 3), trim = TRUE)
  switch(cop$family, indep = "\\text{no parameter}", fgm = sprintf("\\theta=%s", f(cop$par[1])),
    gaussian = sprintf("\\rho=%s", f(cop$par[1])), t = sprintf("\\rho=%s,\\ \\nu=%s", f(cop$par[1]), f(cop$par[2])),
    sprintf("\\theta=%s%s", f(cop$par[1]), if (cop$rotation != 0) sprintf(",\\ \\text{rotation }%d^\\circ", cop$rotation) else ""))
}

cop_formula_ui <- function(cop) {
  L <- cop$latex()
  withMathJax(tagList(
    div(class = "eq-block", HTML(sprintf("\\[%s\\]", L$C))), div(class = "eq-block", HTML(sprintf("\\[%s\\]", L$c))),
    div(class = "eq-block", HTML(sprintf("\\[%s\\]", L$h))),
    if (!is.null(L$rotation)) div(class = "eq-block", HTML(sprintf("\\[%s\\]", L$rotation))),
    p(class = "param-line", HTML(sprintf("Current parameters: \\(%s\\). Admissible space: \\(%s\\)", par_latex(cop), L$restr)))))
}

cop_measures <- function(cop) {
  tl <- cop$tail()
  data.frame(Measure = c("Kendall's tau", "Spearman's rho", "Lower-tail dependence", "Upper-tail dependence"),
    Value = c(fmt_num(cop$tau(), 4), fmt_num(cop$rho_s(), 4), fmt_num(tl[["lower"]], 4), fmt_num(tl[["upper"]], 4)), stringsAsFactors = FALSE)
}

mod_copula_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 340, open = TRUE,
      accordion(open = c("Pair copulas"), multiple = TRUE,
        accordion_panel("Marginals", p(class = "hint", "Uniform(0,1) as in the dissertation examples; any family can be selected."),
          dist_picker_ui(ns, "mx", "X marginal", "uniform"), dist_picker_ui(ns, "my", "Y marginal", "uniform"), dist_picker_ui(ns, "mz", "Z marginal", "uniform")),
        accordion_panel("Pair copulas",
          p(class = "hint", "Each pair is explored on its own. The three pair copulas are NOT multiplied to build a trivariate law; see the D-vine tab."),
          cop_picker_ui(ns, "xz", "(X, Z) copula", "fgm", 0.6), cop_picker_ui(ns, "yz", "(Y, Z) copula", "gaussian", 0.5),
          cop_picker_ui(ns, "xy", "(X, Y) copula (unconditional, bivariate lab only)", "gaussian", 0.4)),
        accordion_panel("D-vine: copula of (X, Y) given Z",
          cop_picker_ui(ns, "cxyz", "Conditional copula C(X,Y | Z)", "fgm", 0.5),
          checkboxInput(ns("simplify"), "Simplifying assumption: the conditional copula does not depend on z", TRUE),
          conditionalPanel(sprintf("!input['%s']", ns("simplify")),
            sliderInput(ns("slope"), "Variation of the parameter with z (link scale)", -3, 3, 1, step = 0.1)),
          p(class = "hint", "The unconditional (X,Z) and (Y,Z) copulas of the vine are the ones selected under 'Pair copulas'.")))),
    navset_card_tab(
      nav_panel("Bivariate copulas",
        radioButtons(ns("pair"), NULL, c("(X, Z)" = "xz", "(Y, Z)" = "yz", "(X, Y)" = "xy"), inline = TRUE),
        layout_columns(col_widths = c(7, 5),
          card(card_header("Formulas"), uiOutput(ns("formulas"))),
          card(card_header("Dependence measures"), tableOutput(ns("measures")), uiOutput(ns("note_measures")))),
        layout_columns(col_widths = c(6, 6),
          card(card_header("Copula density c(u,v)"), plotlyOutput(ns("p_pdf"), height = 360)),
          card(card_header("Copula CDF C(u,v)"), plotlyOutput(ns("p_cdf"), height = 360))),
        layout_columns(col_widths = c(6, 6),
          card(card_header("Density surface (rotate, zoom)"), plotlyOutput(ns("s_pdf"), height = 400)),
          card(card_header("CDF surface (rotate, zoom)"), plotlyOutput(ns("s_cdf"), height = 400))),
        card(card_header("Conditional distribution given U = u"), sliderInput(ns("u0"), "Condition on U = u", 0.02, 0.98, 0.3, step = 0.01, width = "320px"),
          layout_columns(col_widths = c(6, 6), plotlyOutput(ns("p_cond_pdf"), height = 300), plotlyOutput(ns("p_cond_cdf"), height = 300))),
        layout_columns(col_widths = c(5, 7),
          card(card_header("Marginal densities and CDFs"), plotlyOutput(ns("p_marg"), height = 340)),
          card(card_header("Joint density on the original scale"), uiOutput(ns("joint_note")), plotlyOutput(ns("p_joint"), height = 340)))),
      nav_panel("Compare families",
        layout_columns(col_widths = c(6, 6),
          div(cop_picker_ui(ns, "cmpA", "Family A", "clayton", 2.5), cop_picker_ui(ns, "cmpB", "Family B", "gaussian", 0.7)),
          div(radioButtons(ns("cmp_what"), "Show", c("Density" = "pdf", "CDF" = "cdf"), inline = TRUE),
              radioButtons(ns("cmp_kind"), "Display", c("3D surface" = "surface", "Heatmap" = "heat"), inline = TRUE),
              tableOutput(ns("cmp_tab")))),
        layout_columns(col_widths = c(6, 6), card(plotlyOutput(ns("cmpA_plot"), height = 420)), card(plotlyOutput(ns("cmpB_plot"), height = 420)))),
      nav_panel("Parameter sweep",
        layout_columns(col_widths = c(4, 8),
          div(selectInput(ns("sw_family"), "Family", setdiff(COP_CHOICES, "indep"), "clayton"),
              uiOutput(ns("sw_ui"))),
          card(plotlyOutput(ns("sweep_plot"), height = 520)))),
      nav_panel("Trivariate D-vine",
        layout_columns(col_widths = c(7, 5),
          card(card_header("Pair-copula construction X \u2013 Z \u2013 Y"), uiOutput(ns("vine_eq"))),
          card(card_header("Is the construction a valid density?"), uiOutput(ns("vine_checks")))),
        card(card_header("How the three components build the trivariate density"),
          sliderInput(ns("z0"), "Slice at Z = F_Z\u207b\u00b9(w), w =", 0.05, 0.95, 0.5, step = 0.01, width = "320px"),
          layout_columns(col_widths = c(3, 3, 3, 3),
            plotlyOutput(ns("v_cxz"), height = 280), plotlyOutput(ns("v_cyz"), height = 280),
            plotlyOutput(ns("v_cxyz"), height = 280), plotlyOutput(ns("v_joint"), height = 280))),
        uiOutput(ns("vine_text")))))
}

mod_copula_server <- function(id, shared) {
  moduleServer(id, function(input, output, session) {
    mx <- reactive(dist_picker_value(input, "mx")); my <- reactive(dist_picker_value(input, "my")); mz <- reactive(dist_picker_value(input, "mz"))
    c_xz <- reactive(cop_picker_value(input, "xz")); c_yz <- reactive(cop_picker_value(input, "yz")); c_xy <- reactive(cop_picker_value(input, "xy"))
    c_cx <- reactive(cop_picker_value(input, "cxyz"))
    slope <- reactive(if (isTRUE(input$simplify)) 0 else (input$slope %||% 0))
    cX <- reactive(safe_cop(c_xz())); cY <- reactive(safe_cop(c_yz())); cXY <- reactive(safe_cop(c_xy())); cC <- reactive(safe_cop(c_cx()))
    dX <- reactive(safe_dist(mx())); dY <- reactive(safe_dist(my())); dZ <- reactive(safe_dist(mz()))
    pair_cop <- reactive(switch(input$pair %||% "xz", xz = cX(), yz = cY(), xy = cXY()))
    pair_names <- reactive(switch(input$pair %||% "xz", xz = c("X", "Z"), yz = c("Y", "Z"), xy = c("X", "Y")))
    pair_margs <- reactive(switch(input$pair %||% "xz", xz = list(dX(), dZ()), yz = list(dY(), dZ()), xy = list(dX(), dY())))

    output$formulas <- renderUI({ cp <- pair_cop(); req(cp); cop_formula_ui(cp) })
    output$measures <- renderTable({ cp <- pair_cop(); req(cp); cop_measures(cp) }, striped = TRUE, spacing = "s", width = "100%")
    output$note_measures <- renderUI({ cp <- pair_cop(); req(cp)
      p(class = "hint", if (cp$family %in% c("clayton", "gumbel", "joe", "t")) "Spearman's rho is computed numerically for this family; tails are exact." else "Closed-form dependence measures.") })

    cp_axes <- reactive({ nm <- pair_names(); list(x = sprintf("u = F<sub>%s</sub>", nm[1]), y = sprintf("v = F<sub>%s</sub>", nm[2])) })
    clipz <- function(M) as.numeric(quantile(M, 0.985))
    output$p_pdf <- renderPlotly({ cp <- pair_cop(); req(cp); G <- cop_grid(cp, "pdf", 60); ax <- cp_axes()
      plt_heat(G$M, G$g, G$g, NULL, ax$x, ax$y, "c(u,v)", SCALE_OBS, contour = TRUE, zmax = clipz(G$M), hover_z = "c") })
    output$p_cdf <- renderPlotly({ cp <- pair_cop(); req(cp); G <- cop_grid(cp, "cdf", 50); ax <- cp_axes()
      plt_heat(G$M, G$g, G$g, NULL, ax$x, ax$y, "C(u,v)", SCALE_NEUT, contour = TRUE, hover_z = "C") })
    output$s_pdf <- renderPlotly({ cp <- pair_cop(); req(cp); G <- cop_grid(cp, "pdf", 38, 0.02); M <- pmin(G$M, clipz(G$M) * 1.2)
      plt_surface(M, G$g, G$g, NULL, "u", "v", "c(u,v)", SCALE_OBS) })
    output$s_cdf <- renderPlotly({ cp <- pair_cop(); req(cp); G <- cop_grid(cp, "cdf", 38, 0.02); plt_surface(G$M, G$g, G$g, NULL, "u", "v", "C(u,v)", SCALE_NEUT) })
    output$p_cond_pdf <- renderPlotly({ cp <- pair_cop(); req(cp); v <- seq(0.005, 0.995, length.out = 400); nm <- pair_names()
      plt_series(list(list(x = v, y = cp$pdf(rep(input$u0, 400), v), name = "c(u\u2080, v)", color = LAB$obs), list(x = v, y = rep(1, 400), name = "independence", color = LAB$mute, dash = "dot", width = 1.4)),
        sprintf("Density of F<sub>%s</sub>(%s) given F<sub>%s</sub>(%s) = %.2f", nm[2], nm[2], nm[1], nm[1], input$u0), sprintf("v = F<sub>%s</sub>", nm[2]), "c(u\u2080, v)") })
    output$p_cond_cdf <- renderPlotly({ cp <- pair_cop(); req(cp); v <- seq(0.005, 0.995, length.out = 400); nm <- pair_names()
      plt_series(list(list(x = v, y = cp$dCdu(rep(input$u0, 400), v), name = "\u2202C/\u2202u (u\u2080, v)", color = LAB$obs), list(x = v, y = v, name = "independence", color = LAB$mute, dash = "dot", width = 1.4)),
        "Conditional CDF  P(V \u2264 v | U = u\u2080)", sprintf("v = F<sub>%s</sub>", nm[2]), "conditional CDF") })
    output$p_marg <- renderPlotly({ ms <- pair_margs(); req(ms[[1]], ms[[2]]); nm <- pair_names(); cols <- c(LAB$x, LAB$z)
      p1 <- plot_ly(); p2 <- plot_ly()
      for (k in 1:2) { r <- dist_range(ms[[k]]); xx <- seq(r[1], r[2], length.out = 200)
        p1 <- add_lines(p1, x = xx, y = ms[[k]]$d(xx), name = sprintf("f<sub>%s</sub>", nm[k]), line = list(color = cols[k], width = 2.2))
        p2 <- add_lines(p2, x = xx, y = ms[[k]]$p(xx), name = sprintf("F<sub>%s</sub>", nm[k]), line = list(color = cols[k], width = 2.2)) }
      subplot(lab_layout(p1, NULL, "value", "density"), lab_layout(p2, NULL, "value", "CDF"), nrows = 2, shareX = FALSE, titleY = TRUE, margin = 0.08) })
    output$joint_note <- renderUI(p(class = "hint", "f(a,b) = c(F\u2090(a), F_b(b)) f\u2090(a) f_b(b): the joint density combines the copula with the marginals (Sklar)."))
    output$p_joint <- renderPlotly({ cp <- pair_cop(); ms <- pair_margs(); req(cp, ms[[1]], ms[[2]]); nm <- pair_names()
      ra <- dist_range(ms[[1]], 0.01); rb <- dist_range(ms[[2]], 0.01); a <- seq(ra[1], ra[2], length.out = 60); b <- seq(rb[1], rb[2], length.out = 60)
      G <- expand.grid(a = a, b = b); ua <- ms[[1]]$p(G$a); ub <- ms[[2]]$p(G$b)
      M <- matrix(cp$pdf(ua, ub) * ms[[1]]$d(G$a) * ms[[2]]$d(G$b), 60, 60)
      plt_heat(M, a, b, NULL, nm[1], nm[2], "f(a,b)", SCALE_OBS, contour = TRUE, zmax = clipz(M), hover_z = "f") })

    cA <- reactive(safe_cop(cop_picker_value(input, "cmpA"))); cB <- reactive(safe_cop(cop_picker_value(input, "cmpB")))
    cmp_plot <- function(cp) { req(cp); what <- input$cmp_what %||% "pdf"; G <- cop_grid(cp, what, if (input$cmp_kind == "surface") 36 else 55, 0.02)
      M <- if (what == "pdf") pmin(G$M, clipz(G$M) * 1.2) else G$M
      ttl <- sprintf("%s: %s", cp$label, paste0(names(cp$info$par_names %||% NULL), collapse = ""))
      if (input$cmp_kind == "surface") plt_surface(M, G$g, G$g, cp$label, "u", "v", if (what == "pdf") "c(u,v)" else "C(u,v)", if (what == "pdf") SCALE_OBS else SCALE_NEUT)
      else plt_heat(M, G$g, G$g, cp$label, "u", "v", "", if (what == "pdf") SCALE_OBS else SCALE_NEUT, contour = TRUE) }
    output$cmpA_plot <- renderPlotly(cmp_plot(cA())); output$cmpB_plot <- renderPlotly(cmp_plot(cB()))
    output$cmp_tab <- renderTable({ a <- cA(); b <- cB(); req(a, b); ma <- cop_measures(a); mb <- cop_measures(b)
      data.frame(Measure = ma$Measure, A = ma$Value, B = mb$Value) }, striped = TRUE, spacing = "s")

    output$sw_ui <- renderUI({ fam <- input$sw_family %||% "clayton"; info <- COP_FAMILIES[[fam]]
      tagList(sliderInput(session$ns("sw_rng"), sprintf("Range of %s", info$par_labels[1]), info$lo[1], info$hi[1], c(info$lo[1] + 0.1 * (info$hi[1] - info$lo[1]), info$lo[1] + 0.5 * (info$hi[1] - info$lo[1])), step = info$step[1]),
        if (info$npar > 1) sliderInput(session$ns("sw_p2"), info$par_labels[2], info$lo[2], info$hi[2], info$default[2], step = info$step[2]),
        if (isTRUE(info$rot)) selectInput(session$ns("sw_rot"), "Rotation", c("0\u00b0" = 0, "90\u00b0" = 90, "180\u00b0" = 180, "270\u00b0" = 270)),
        p(class = "hint", "Four equally spaced parameter values over the chosen range; the colour scale is shared.")) })
    output$sweep_plot <- renderPlotly({ fam <- input$sw_family; rng <- input$sw_rng; req(fam, rng); info <- COP_FAMILIES[[fam]]
      vals <- seq(rng[1], rng[2], length.out = 4); rot <- as.integer(input$sw_rot %||% 0)
      Ms <- lapply(vals, function(v) cop_grid(cop_spec(fam, c(v, input$sw_p2 %||% NULL), rot), "pdf", 40, 0.02))
      zmax <- max(vapply(Ms, function(G) clipz(G$M), numeric(1)))
      ps <- lapply(seq_along(vals), function(i) { p <- plot_ly(x = Ms[[i]]$g, y = Ms[[i]]$g, z = t(pmin(Ms[[i]]$M, zmax)), type = "contour", colorscale = SCALE_OBS, zmin = 0, zmax = zmax,
          showscale = (i == 4), contours = list(coloring = "heatmap"), line = list(width = 0.4, color = "rgba(20,32,46,0.3)"))
        layout(p, xaxis = list(title = "u"), yaxis = list(title = "v"), annotations = list(list(text = sprintf("<b>%s = %.2f</b>", info$par_names[1], vals[i]), x = 0.5, y = 1.06, xref = "paper", yref = "paper", showarrow = FALSE))) })
      p <- subplot(ps, nrows = 2, margin = 0.06, titleX = TRUE, titleY = TRUE)
      config(layout(p, showlegend = FALSE, paper_bgcolor = "rgba(0,0,0,0)", font = list(family = LAB_FONT, color = LAB$ink, size = 12)), displaylogo = FALSE) })

    vine <- reactive({ cxz <- cX(); cyz <- cY(); cc <- cC(); mx_ <- dX(); my_ <- dY(); mz_ <- dZ(); req(cxz, cyz, cc, mx_, my_, mz_)
      vine3(mx_, my_, mz_, cxz, cyz, cc, slope()) })
    output$vine_eq <- renderUI({ v <- vine(); cs <- c(v$cxz$label, v$cyz$label, v$cxy$label)
      withMathJax(tagList(
        div(class = "eq-block", HTML("\\[f(x,y,z)=f_X(x)f_Y(y)f_Z(z)\\;\\times\\;c_{XZ}\\big(F_X(x),F_Z(z)\\big)\\;\\times\\;c_{YZ}\\big(F_Y(y),F_Z(z)\\big)\\;\\times\\;c_{XY|Z}\\big(F_{X|Z}(x|z),F_{Y|Z}(y|z)\\,\\big|\\,z\\big)\\]")),
        p(HTML(sprintf("\\(c_{XZ}\\): %s; \\(c_{YZ}\\): %s; \\(c_{XY|Z}\\): %s. \\(F_{X|Z}=\\partial C_{XZ}/\\partial v\\), \\(F_{Y|Z}=\\partial C_{YZ}/\\partial v\\).", cs[1], cs[2], cs[3]))),
        p(class = if (v$simplified) "badge-ok" else "badge-warn", if (v$simplified) "Simplifying assumption ON: the parameter of c_{XY|Z} is the same for every z."
          else "Simplifying assumption OFF: the parameter of c_{XY|Z} varies with z (still a valid pair-copula construction)."))) })
    output$vine_checks <- renderUI({ v <- vine(); cxy <- safe_cop(c_xy()); req(cxy)
      N <- 22; g <- gl_rule(N); id <- expand.grid(i = 1:N, j = 1:N, k = 1:N)
      mass <- sum(g$w[id$i] * g$w[id$j] * g$w[id$k] * v$cxz$pdf(g$x[id$i], g$x[id$k]) * v$cyz$pdf(g$x[id$j], g$x[id$k]) *
        v$cxy$pdf(v$cxz$dCdv(g$x[id$i], g$x[id$k]), v$cyz$dCdv(g$x[id$j], g$x[id$k]), p1 = v$pfun(g$x[id$k])))
      naive <- naive_product_mass(cxy, v$cxz, v$cyz, 22)
      tagList(p(HTML(sprintf("<b>D-vine:</b> the copula density integrates to <b>%.4f</b> over the unit cube (should be 1).", mass))),
        p(HTML(sprintf("<b>Naive product</b> c<sub>XY</sub>\u00b7c<sub>XZ</sub>\u00b7c<sub>YZ</sub> of the three unconditional pair copulas selected above integrates to <b>%.4f</b>.", naive))),
        p(class = "hint", "A valid trivariate copula density must integrate to 1 and have uniform bivariate margins. Multiplying arbitrary pair copulas does not guarantee this, which is why the application uses the vine construction.")) })
    z_at <- reactive({ mz_ <- dZ(); req(mz_); mz_$q(input$z0 %||% 0.5) })
    gridv <- seq(0.02, 0.98, length.out = 48)
    output$v_cxz <- renderPlotly({ v <- vine(); G <- cop_grid(v$cxz, "pdf", 44); plt_heat(G$M, G$g, G$g, "c<sub>XZ</sub>", "F<sub>X</sub>", "F<sub>Z</sub>", "", SCALE_OBS, zmax = clipz(G$M)) })
    output$v_cyz <- renderPlotly({ v <- vine(); G <- cop_grid(v$cyz, "pdf", 44); plt_heat(G$M, G$g, G$g, "c<sub>YZ</sub>", "F<sub>Y</sub>", "F<sub>Z</sub>", "", SCALE_OBS, zmax = clipz(G$M)) })
    output$v_cxyz <- renderPlotly({ v <- vine(); w <- input$z0 %||% 0.5; G <- expand.grid(a = gridv, b = gridv)
      M <- matrix(v$cxy$pdf(G$a, G$b, p1 = rep(v$pfun(w), nrow(G))), length(gridv)); plt_heat(M, gridv, gridv, sprintf("c<sub>XY|Z</sub> at w=%.2f", w), "F<sub>X|Z</sub>", "F<sub>Y|Z</sub>", "", SCALE_DO, zmax = clipz(M)) })
    output$v_joint <- renderPlotly({ v <- vine(); z0 <- z_at(); w <- input$z0 %||% 0.5
      rx <- dist_range(v$mx, 0.02); ry <- dist_range(v$my, 0.02); xs <- seq(rx[1], rx[2], length.out = 44); ys <- seq(ry[1], ry[2], length.out = 44)
      G <- expand.grid(x = xs, y = ys); f <- v$dens(G$x, G$y, rep(z0, nrow(G))) / v$mz$d(z0)
      plt_heat(matrix(f, 44), xs, ys, sprintf("f(x,y | z=%.2f)", z0), "x", "y", "", SCALE_NEUT, contour = TRUE, hover_z = "f") })
    output$vine_text <- renderUI(p(class = "hint", "Panels: the two unconditional copulas; the conditional copula of (X,Y) at the selected z expressed in the conditional-CDF coordinates F(x|z), F(y|z); and the resulting conditional density f(x,y|z). Changing only the third panel changes the dependence between X and Y that is left once Z is known."))

    # ---- preset support: copy relevant parts of a model spec into the inputs ---------------------
    observeEvent(shared$preset, {
      sp <- shared$preset$spec; req(sp)
      if (identical(sp$xz$mode, "copula")) {
        set_dist_picker(session, "mx", sp$xz$x_marg$family, sp$xz$x_marg$par); set_dist_picker(session, "mz", sp$z$family, sp$z$par)
        set_cop_picker(session, "xz", sp$xz$cop$family, sp$xz$cop$par, sp$xz$cop$rotation)
      }
      if (identical(sp$y$mode, "vine")) {
        set_dist_picker(session, "my", sp$y$y_marg$family, sp$y$y_marg$par)
        set_cop_picker(session, "yz", sp$y$cyz$family, sp$y$cyz$par, sp$y$cyz$rotation)
        set_cop_picker(session, "cxyz", sp$y$cxy$family, sp$y$cxy$par, sp$y$cxy$rotation)
        updateCheckboxInput(session, "simplify", value = isTRUE(all.equal(sp$y$slope %||% 0, 0)))
        if (!isTRUE(all.equal(sp$y$slope %||% 0, 0))) updateSliderInput(session, "slope", value = sp$y$slope)
      }
    }, ignoreInit = TRUE)

    list(marg_x = mx, marg_y = my, marg_z = mz, cop_xz = c_xz, cop_yz = c_yz, cop_xy_z = c_cx, slope = slope)
  })
}
