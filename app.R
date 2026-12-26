# app.R -- Copula Causal Lab: application entry point.  Start it from the project root with  shiny::runApp()
# The file only composes the existing modules (R/mod_*.R); no module logic is duplicated here.
suppressPackageStartupMessages({ library(shiny); library(bslib); library(plotly); library(DT) })
setwd("E:/User/Gabriel/Unicamp/Mestrado/copula-causal-lab")
source("R/load_order.R", local = TRUE, encoding = "UTF-8")
load_app_files(".", environment())

# Explicit URL for application assets. This is robust with the custom ui_handler below.
# Remove a previous registration when the app is re-sourced from the same R session.
try(removeResourcePath("lab-assets"), silent = TRUE)
addResourcePath(
  "lab-assets",
  normalizePath(file.path("www"), winslash = "/", mustWork = TRUE)
)

# ---- model that the analysis tabs (Regimes, Means, Sensitivity) work on -------------------------------------------
# Labels are identical to the canonical `label` of each model constructor (R/structural_models.R).
SOURCES <- c(struct = "Structural equations", copula = "Copula for (X,Z) + structural Y", vine = "D-vine (X-Z-Y)")

theme <- bs_theme(version = 5, bg = LAB$paper, fg = LAB$ink, primary = LAB$obs, secondary = LAB$mute, success = LAB$ok, danger = LAB$do, warning = LAB$warn,
  base_font = font_google("Source Sans 3", local = FALSE), heading_font = font_google("Source Serif 4", local = FALSE), "border-radius" = "3px")

# Local copy of the strftime library under a higher version number, so that htmltools prefers it over the dependency shipped with distro builds
# of shiny whose file name differs (see www/vendor/strftime/README.txt).
strftime_dep <- htmltools::htmlDependency("strftime", "0.9.99", src = c(file = normalizePath(file.path("www", "vendor", "strftime"))), script = "strftime-min.js")

ui <- tagList(
  # These elements must be in the document HEAD, not inside page_navbar(header = ...).
  tags$head(
    tags$link(rel = "stylesheet", href = "/lab-assets/lab.css?v=3"),
    tags$script(src = "/lab-assets/lab.js?v=3")
  ),
  withMathJax(),
  strftime_dep,

  page_navbar(
    title = "Copula Causal Lab",
    window_title = "Copula Causal Lab",
    id = "nav",
    selected = "Learn",
    theme = theme,
    fillable = FALSE,
    lang = "en",

    header = div(
      class = "model-strip",
      selectInput(
        "source",
        "Active model for the Regimes, Means and Sensitivity tabs",
        choices = setNames(names(SOURCES), unname(SOURCES)),
        selected = "struct",
        width = "330px"
      ),
      div(class = "strip-eq", uiOutput("model_eq"))
    ),

    nav_panel(
      "Start here: learning to think causally",
      value = "Learn",
      mod_learn_ui("learn")
    ),
    nav_panel("Graphs", value = "Graphs", mod_dag_ui("dag")),
    nav_panel("Copulas", value = "Copulas", mod_copula_ui("cop")),
    nav_panel("Structural model", value = "Structural", mod_sem_ui("sem")),
    nav_panel("Regimes", value = "Regimes", mod_regimes_ui("reg")),
    nav_panel("Means", value = "Means", mod_means_ui("means")),
    nav_panel(
      "Sensitivity", value = "Sensitivity",
      mod_sensitivity_ui("sens")
    ),
    nav_panel("Examples", value = "Examples", mod_examples_ui("ex")),
    nav_spacer(),
    nav_item(input_switch("view_technical", "Technical detail", value = FALSE))
  )
)

server <- function(input, output, session) {
  # state shared by the modules: presets (written by Examples and lesson 7) and navigation requests (written by the lessons)
  shared <- reactiveValues(preset = NULL, goto = NULL)

  learn <- mod_learn_server("learn", shared)
  cop <- mod_copula_server("cop", shared)
  src_label <- reactive(unname(SOURCES[[input$source %||% "struct"]]))
  sem <- mod_sem_server("sem", shared, active_model = list(label = src_label))

  # specification of the model selected for the analysis tabs, assembled from the reactives returned by the modules
  spec <- reactive({
    switch(input$source %||% "struct",
      struct = list(z = sem$z(), xz = list(mode = "struct", x_eq = sem$x_eq()), y = list(mode = "struct", y_eq = sem$y_eq())),
      copula = list(z = cop$marg_z(), xz = list(mode = "copula", x_marg = cop$marg_x(), cop = cop$cop_xz()), y = list(mode = "struct", y_eq = sem$y_eq())),
      vine = list(z = cop$marg_z(), xz = list(mode = "copula", x_marg = cop$marg_x(), cop = cop$cop_xz()),
                  y = list(mode = "vine", y_marg = cop$marg_y(), cyz = cop$cop_yz(), cxy = cop$cop_xy_z(), slope = cop$slope())))
  })
  spec_d <- debounce(spec, 350)
  built <- reactive({
    s <- spec_d()
    tryCatch(list(model = build_model(s), msg = NULL), error = function(e) list(model = NULL, msg = conditionMessage(e)))
  })
  am <- list(model = reactive(built()$model), msg = reactive(built()$msg), label = src_label)

  mod_regimes_server("reg", am)
  mod_means_server("means", am)
  mod_sensitivity_server("sens", am)
  mod_examples_server("ex", shared)
  mod_dag_server("dag", shared)

  output$model_eq <- renderUI({
    m <- am$model()
    if (is.null(m)) return(span(class = "hint", am$msg() %||% "The model specification is not valid."))
    withMathJax(HTML(paste0("\\(", paste(m$latex(), collapse = "\\qquad "), "\\)")))
  })

  # navigation: a preset selects its model source and may request a tab; lessons request tabs through shared$goto
  observeEvent(shared$preset, {
    p <- shared$preset
    if (!is.null(p$source) && p$source %in% names(SOURCES)) updateSelectInput(session, "source", selected = p$source)
    if (!is.null(p$goto) && nzchar(p$goto)) nav_select("nav", p$goto, session = session)
  }, ignoreInit = TRUE)
  observeEvent(shared$goto, { if (!is.null(shared$goto$tab)) nav_select("nav", shared$goto$tab, session = session) }, ignoreInit = TRUE)
}

# The page is served by a function so that the local lesson media can be answered with HTTP Range support (R/media_server.R);
# every other path falls through (NULL) to Shiny's static files, resource paths and 404 handling.
ui_handler <- function(req) {
  if (grepl("^/media-stream/", req$PATH_INFO)) return(serve_media(req))
  if (identical(req$PATH_INFO, "/")) return(ui)
  NULL
}

shinyApp(ui_handler, server, uiPattern = ".*")
