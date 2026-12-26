# load_order.R -- the order in which the application files are sourced: engine first, then widgets, then the modules.
APP_FILES <- c("utils", "media_server", "distributions", "copula_functions", "structural_models", "causal_interventions", "sensitivity_analysis",
               "visualizations", "pickers", "explanations", "validation", "dag_utils", "learn_engine", "learn_states", "learn_helpers", "learn_lessons",
               "mod_copula", "mod_sem", "mod_regimes", "mod_means", "mod_sensitivity", "mod_examples", "mod_dag", "mod_learn")
load_app_files <- function(root = ".", env = parent.frame()) {
  for (f in APP_FILES) source(file.path(root, "R", paste0(f, ".R")), local = env, encoding = "UTF-8")
  invisible(APP_FILES)
}
