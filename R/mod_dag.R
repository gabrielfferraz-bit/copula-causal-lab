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
    layout_columns(col_widths = c(6, 6),
      card(card_header("Fork and collider in Simpson's and Berkson's paradoxes"), plotlyOutput(ns("paradoxes"), height = 280),
        p(class = "hint", "Simpson: gender (common cause) affects both drug receipt and recovery. Berkson: selection into the study is a collider of smoking and health status (Remark 1.3.2, Figure 7).")),
      card(card_header("Graph structure versus statistical dependence"),
        p("A DAG encodes which mechanisms generate which variables. A copula only describes how two variables co-vary. The same copula can arise from different causal graphs; to read a causal direction one needs substantive assumptions in addition to the data."),
        p(class = "hint", "Use the Copulas tab to explore dependence, the Structural model tab to generate data from a causal graph, and the Regimes tab to see what an intervention changes.")))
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
    output$paradoxes <- renderPlotly({ a <- plt_dag("fork", "Simpson: gender is a common cause"); b <- plt_dag("collider", "Berkson: selection is a collider")
      subplot(a, b, nrows = 1, margin = 0.02) |> layout(showlegend = FALSE, paper_bgcolor = "rgba(0,0,0,0)") |> config(displayModeBar = FALSE) })
  })
}
