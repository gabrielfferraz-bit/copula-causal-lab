# pickers.R -- reusable input widgets (distribution picker, copula picker) and their readers.
# Parameter widgets exist for every family at all times (shown/hidden by conditionalPanel), so presets
# can set any value without waiting for a re-render.

.pid <- function(...) paste(..., sep = "_")

dist_picker_ui <- function(ns, id, label, family = "normal", par = NULL, choices = DIST_CHOICES) {
  fid <- ns(.pid(id, "family"))
  panels <- lapply(names(DIST_FAMILIES), function(f) {
    info <- DIST_FAMILIES[[f]]
    vals <- setNames(info$defaults, info$pars)
    if (f == family && length(par)) for (nm in names(par)) if (nm %in% info$pars) vals[[nm]] <- par[[nm]]
    conditionalPanel(sprintf("input['%s'] == '%s'", fid, f),
      div(class = "param-row", lapply(info$pars, function(p) numericInput(ns(.pid(id, f, p)), p, vals[[p]], step = 0.1, width = "100%"))))
  })
  tagList(selectInput(ns(.pid(id, "family")), label, choices = choices, selected = family, width = "100%"), panels)
}

dist_picker_value <- function(input, id) {
  f <- input[[.pid(id, "family")]]
  if (is.null(f)) return(NULL)
  info <- DIST_FAMILIES[[f]]
  par <- setNames(lapply(seq_along(info$pars), function(k) {
    v <- input[[.pid(id, f, info$pars[k])]]
    if (is.null(v) || is.na(v)) info$defaults[k] else v
  }), info$pars)
  list(family = f, par = par)
}

set_dist_picker <- function(session, id, family, par = NULL) {
  updateSelectInput(session, .pid(id, "family"), selected = family)
  info <- DIST_FAMILIES[[family]]
  for (k in seq_along(info$pars)) {
    v <- if (!is.null(par[[info$pars[k]]])) par[[info$pars[k]]] else info$defaults[k]
    updateNumericInput(session, .pid(id, family, info$pars[k]), value = v)
  }
}

cop_picker_ui <- function(ns, id, label, family = "gaussian", par = NULL, rotation = 0, families = COP_CHOICES) {
  fid <- ns(.pid(id, "family"))
  panels <- lapply(names(COP_FAMILIES), function(f) {
    info <- COP_FAMILIES[[f]]
    if (info$npar == 0) return(NULL)
    vals <- info$default
    if (f == family && length(par)) vals[seq_along(par)] <- par
    conditionalPanel(sprintf("input['%s'] == '%s'", fid, f),
      lapply(seq_len(info$npar), function(k)
        sliderInput(ns(.pid(id, f, info$par_names[k])), info$par_labels[k], min = info$lo[k], max = info$hi[k],
                    value = vals[k], step = info$step[k], width = "100%")))
  })
  rot_ids <- paste(sprintf("'%s'", names(COP_FAMILIES)[vapply(COP_FAMILIES, function(z) isTRUE(z$rot), TRUE)]), collapse = ",")
  tagList(selectInput(ns(.pid(id, "family")), label, choices = families, selected = family, width = "100%"), panels,
    conditionalPanel(sprintf("[%s].indexOf(input['%s']) >= 0", rot_ids, fid),
      selectInput(ns(.pid(id, "rotation")), "Rotation", c("0\u00b0" = 0, "90\u00b0" = 90, "180\u00b0 (survival)" = 180, "270\u00b0" = 270),
                  selected = rotation, width = "100%")))
}

cop_picker_value <- function(input, id) {
  f <- input[[.pid(id, "family")]]
  if (is.null(f)) return(NULL)
  info <- COP_FAMILIES[[f]]
  par <- vapply(seq_len(info$npar), function(k) { v <- input[[.pid(id, f, info$par_names[k])]]; if (is.null(v) || is.na(v)) info$default[k] else v }, numeric(1))
  rot <- if (isTRUE(info$rot)) as.integer(input[[.pid(id, "rotation")]] %||% 0) else 0L
  list(family = f, par = par, rotation = rot)
}

set_cop_picker <- function(session, id, family, par = NULL, rotation = 0) {
  updateSelectInput(session, .pid(id, "family"), selected = family)
  info <- COP_FAMILIES[[family]]
  for (k in seq_len(info$npar)) updateSliderInput(session, .pid(id, family, info$par_names[k]), value = if (length(par) >= k) par[k] else info$default[k])
  if (isTRUE(info$rot)) updateSelectInput(session, .pid(id, "rotation"), selected = rotation)
}

# safe constructors from picker values: return NULL (not an error) on invalid input
safe_cop <- function(d) tryCatch(cop_spec(d$family, d$par, d$rotation), error = function(e) NULL)
safe_dist <- function(d) tryCatch(make_dist(d$family, d$par), error = function(e) NULL)
