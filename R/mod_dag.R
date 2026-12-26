# mod_dag.R -- Module: DAGs and causal structures (fork, chain, collider, confounding, intervention)

DAG_INFO <- list(
  confounding = list(fact = "f(x,y,z)=f_Z(z)\\,f(x\\mid z)\\,f(y\\mid x,z)", indep = "No conditional independence is implied (the graph is complete): Z is a common cause of X and Y and X also affects Y.",
    note = "This is the principal model of the dissertation. The path X \u2190 Z \u2192 Y is a backdoor path that creates confounding when Z is unobserved.", active = TRUE),
  interventional = list(fact = "f^{X\\downarrow}(x,y,z)=f_Z(z)\\,f_X(x)\\,f(y\\mid x,z)", indep = "X \u22a5 Z: the intervention makes the assigned X independent of Z.",
    note = "The arrow Z \u2192 X is removed. The marginal laws of X and Z and the kernel f(y | x, z) are preserved.", active = TRUE),
  fork = list(fact = "f(x,y,z)=f_Z(z)\\,f(x\\mid z)\\,f(y\\mid z)", indep = "X \u22a5 Y | Z, but X and Y are marginally dependent.",
    note = "A common cause creates association without causation. Pooling over Z can reverse an association (Simpson's paradox; Remark 1.3.2).", active = FALSE),
  chain = list(fact = "f(x,y,z)=f_X(x)\\,f(z\\mid x)\\,f(y\\mid z)", indep = "X \u22a5 Y | Z: conditioning on the mediator Z blocks the path.",
    note = "Z transmits the effect of X on Y. Conditioning on Z would remove the effect that we may want to measure.", active = FALSE),
  collider = list(fact = "f(x,y,z)=f_X(x)\\,f_Y(y)\\,f(z\\mid x,y)", indep = "X \u22a5 Y marginally, but X and Y become dependent given Z.",
    note = "Conditioning on (or selecting by) a collider induces association (Berkson's paradox; Remark 1.3.2).", active = FALSE))

mod_dag_ui <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 300, open = TRUE,
      radioButtons(ns("kind"), "Causal structure", setNames(names(DAG_STRUCTURES), vapply(DAG_STRUCTURES, function(z) z$label, ""))),
      checkboxInput(ns("latent"), "Show Z as unobserved (dashed)", TRUE), hr(),
      p(class = "hint", "A copula describes dependence; it does not by itself determine the direction of causation. Causal calculations are enabled only for structures whose factorization and intervention are established in the dissertation.")),
    layout_columns(col_widths = c(5, 7),
      card(card_header("Graph"), plotlyOutput(ns("dag"), height = 380)),
      div(card(card_header("Factorization"), uiOutput(ns("fact"))), card(card_header("Implied (in)dependences"), uiOutput(ns("indep"))), uiOutput(ns("status")))),
    # Render each paradox as an independent Plotly widget.  plt_dag() draws
    # arrows/nodes with layout annotations and shapes tied to x/y axes; combining
    # two such figures with subplot() can leave the second graph's shapes and
    # annotations attached to the first subplot, making the Berkson DAG disappear.
    layout_columns(col_widths = c(6, 6),
      card(card_header("Simpson's paradox: the fork"),
        plotlyOutput(ns("simpson_dag"), height = 300),
        p(class = "hint", "Gender is a common cause: gender → drug receipt and gender → recovery. Stratifying by gender blocks this backdoor path.")),
      card(card_header("Berkson's paradox: the collider"),
        plotlyOutput(ns("berkson_dag"), height = 300),
        p(class = "hint", "Study selection is a collider: smoking → selection ← health status. Conditioning on selection opens a non-causal association between smoking and health status (Remark 1.3.2, Figure 7)."))),
    card(card_header("Graph structure versus statistical dependence"),
      p("A DAG encodes which mechanisms generate which variables. A copula only describes how two variables co-vary. The same copula can arise from different causal graphs; to read a causal direction one needs substantive assumptions in addition to the data."),
      p(class = "hint", "Use the Copulas tab to explore dependence, the Structural model tab to generate data from a causal graph, and the Regimes tab to see what an intervention changes."))
  )
}

mod_dag_server <- function(id, shared) {
  moduleServer(id, function(input, output, session) {
    info <- reactive(DAG_INFO[[input$kind %||% "confounding"]])
    output$dag <- renderPlotly(plt_dag(input$kind %||% "confounding", latent_z = isTRUE(input$latent)))
    output$fact <- renderUI(withMathJax(div(class = "eq-block", HTML(sprintf("\\[%s\\]", info()$fact)))))
    output$indep <- renderUI(tagList(p(info()$indep), p(class = "hint", info()$note)))
    output$status <- renderUI(if (info()$active) div(class = "badge-ok", "Intervention and sensitivity calculations are available for this structure (Regimes, Means, Sensitivity tabs).")
      else div(class = "badge-warn", "Displayed for understanding only: the intervention and sensitivity calculations of the dissertation apply to the confounding DAG."))
    output$simpson_dag <- renderPlotly(
      plt_dag("fork", "Gender is a common cause")
    )
    output$berkson_dag <- renderPlotly(
      plt_dag("collider", "Study selection is a collider")
    )
  })
}
