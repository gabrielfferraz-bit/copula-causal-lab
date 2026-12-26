# visualizations.R -- Plotly builders with a consistent visual language:
# observational = blue, interventional = red, X teal, Y amber, Z violet (latent, dashed).

LAB_FONT <- "Source Sans 3, Helvetica Neue, Arial, sans-serif"

.axis <- function(title = NULL, ...) list(title = title, gridcolor = "#e8edf2", zerolinecolor = "#c9d2dc",
  linecolor = "#c9d2dc", ticks = "outside", tickcolor = "#c9d2dc", ...)

lab_layout <- function(p, title = NULL, xlab = NULL, ylab = NULL, legend = TRUE, ...) {
  p <- layout(p, title = list(text = title, x = 0.01, xanchor = "left", font = list(size = 14)),
    xaxis = .axis(xlab), yaxis = .axis(ylab), font = list(family = LAB_FONT, color = LAB$ink, size = 12),
    paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "#ffffff", margin = list(l = 62, r = 18, t = 46, b = 52),
    showlegend = legend, legend = list(orientation = "h", x = 0, y = -0.24), ...)
  config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "autoScale2d"))
}

SCALE_OBS  <- list(c(0, "#f4f7fd"), c(0.5, "#9db5ef"), c(1, "#1f3f9e"))
SCALE_DO   <- list(c(0, "#fdf5f6"), c(0.5, "#efa3ad"), c(1, "#a8283b"))
SCALE_NEUT <- list(c(0, "#f6f8fa"), c(0.5, "#a9b8c6"), c(1, "#243447"))
SCALE_DIV  <- list(c(0, "#a8283b"), c(0.5, "#ffffff"), c(1, "#1f3f9e"))

# generic line chart: series = list(list(x, y, name, color, dash, width, fill))
plt_series <- function(series, title = NULL, xlab = NULL, ylab = NULL, vlines = NULL, hlines = NULL, legend = TRUE) {
  p <- plot_ly()
  for (s in series) {
    p <- add_trace(p, x = s$x, y = s$y, type = "scatter", mode = s$mode %||% "lines", name = s$name,
      line = list(color = s$color %||% LAB$ink, dash = s$dash %||% "solid", width = s$width %||% 2.2),
      marker = if (grepl("markers", s$mode %||% "lines")) list(color = s$color %||% LAB$ink, size = s$size %||% 6) else NULL,
      fill = s$fill %||% "none", fillcolor = s$fillcolor, hoverinfo = "x+y+name", connectgaps = FALSE)
  }
  shapes <- list(); ann <- list()
  for (v in vlines) {
    shapes[[length(shapes) + 1]] <- list(type = "line", x0 = v$x, x1 = v$x, y0 = 0, y1 = 1, yref = "paper",
      line = list(color = v$color %||% LAB$mute, dash = v$dash %||% "dot", width = 1.4))
    if (!is.null(v$label)) ann[[length(ann) + 1]] <- list(x = v$x, y = 1, yref = "paper", text = v$label, showarrow = FALSE,
      xanchor = "left", yanchor = "top", font = list(size = 11, color = v$color %||% LAB$mute), xshift = 4)
  }
  for (h in hlines) {
    shapes[[length(shapes) + 1]] <- list(type = "line", y0 = h$y, y1 = h$y, x0 = 0, x1 = 1, xref = "paper",
      line = list(color = h$color %||% LAB$mute, dash = h$dash %||% "dot", width = 1.2))
  }
  p <- lab_layout(p, title, xlab, ylab, legend)
  layout(p, shapes = shapes, annotations = ann)
}

plt_heat <- function(mat, x, y, title = NULL, xlab = NULL, ylab = NULL, zlab = "", colors = SCALE_OBS,
                     contour = FALSE, zmin = NULL, zmax = NULL, hover_z = "z") {
  p <- plot_ly(x = x, y = y, z = t(mat), type = if (contour) "contour" else "heatmap", colorscale = colors,
    zmin = zmin, zmax = zmax, colorbar = list(title = zlab, thickness = 12, len = 0.85),
    contours = if (contour) list(coloring = "heatmap", showlines = TRUE) else NULL,
    line = if (contour) list(width = 0.5, color = "rgba(20,32,46,0.35)") else NULL,
    hovertemplate = paste0(xlab %||% "x", " = %{x:.3f}<br>", ylab %||% "y", " = %{y:.3f}<br>", hover_z, " = %{z:.4f}<extra></extra>"))
  lab_layout(p, title, xlab, ylab, legend = FALSE)
}

plt_surface <- function(mat, x, y, title = NULL, xlab = "u", ylab = "v", zlab = "", colors = SCALE_OBS) {
  p <- plot_ly(x = x, y = y, z = t(mat), type = "surface", colorscale = colors,
    colorbar = list(title = zlab, thickness = 12, len = 0.7), showscale = TRUE,
    contours = list(z = list(show = TRUE, usecolormap = TRUE, project = list(z = FALSE))))
  p <- layout(p, title = list(text = title, x = 0.01, xanchor = "left", font = list(size = 14)),
    scene = list(xaxis = list(title = xlab), yaxis = list(title = ylab), zaxis = list(title = zlab),
                 camera = list(eye = list(x = 1.55, y = -1.55, z = 0.9))),
    font = list(family = LAB_FONT, color = LAB$ink, size = 12), paper_bgcolor = "rgba(0,0,0,0)",
    margin = list(l = 0, r = 0, t = 40, b = 0))
  config(p, displaylogo = FALSE)
}

plt_scatter3d <- function(df, title = NULL, color = NULL) {
  p <- plot_ly(df, x = ~X, y = ~Y, z = ~Z, type = "scatter3d", mode = "markers",
    marker = list(size = 2.2, color = color %||% LAB$obs, opacity = 0.55), hoverinfo = "x+y+z")
  p <- layout(p, title = list(text = title, x = 0.01, xanchor = "left", font = list(size = 14)),
    scene = list(xaxis = list(title = "X"), yaxis = list(title = "Y"), zaxis = list(title = "Z (latent)")),
    font = list(family = LAB_FONT, color = LAB$ink, size = 12), paper_bgcolor = "rgba(0,0,0,0)", margin = list(l = 0, r = 0, t = 40, b = 0))
  config(p, displaylogo = FALSE)
}

# ---- DAGs ---------------------------------------------------------------------------------------
DAG_POS <- list(Z = c(0.5, 1), X = c(0, 0), Y = c(1, 0))
DAG_COL <- list(X = LAB$x, Y = LAB$y, Z = LAB$z)
DAG_STRUCTURES <- list(
  confounding = list(label = "Confounding (Z \u2192 X, Z \u2192 Y, X \u2192 Y)", edges = rbind(c("Z", "X"), c("Z", "Y"), c("X", "Y")), latent = "Z"),
  interventional = list(label = "Interventional (arrow Z \u2192 X removed)", edges = rbind(c("Z", "Y"), c("X", "Y")), latent = "Z", removed = rbind(c("Z", "X"))),
  fork = list(label = "Fork (Z \u2192 X, Z \u2192 Y)", edges = rbind(c("Z", "X"), c("Z", "Y")), latent = NULL),
  chain = list(label = "Chain (X \u2192 Z \u2192 Y)", edges = rbind(c("X", "Z"), c("Z", "Y")), latent = NULL),
  collider = list(label = "Collider (X \u2192 Z \u2190 Y)", edges = rbind(c("X", "Z"), c("Y", "Z")), latent = NULL))

plt_dag <- function(kind = "confounding", title = NULL, latent_z = NULL) {
  st <- DAG_STRUCTURES[[kind]]
  lat <- if (is.null(latent_z)) st$latent else if (latent_z) "Z" else NULL
  r <- 0.115
  shapes <- list(); ann <- list()
  arrow <- function(a, b, col, dash = "solid", width = 2.4, cut = FALSE) {
    pa <- DAG_POS[[a]]; pb <- DAG_POS[[b]]; d <- pb - pa; L <- sqrt(sum(d^2)); u <- d / L
    s <- pa + u * (r + 0.01); e <- pb - u * (r + 0.02)
    ann[[length(ann) + 1]] <<- list(x = e[1], y = e[2], ax = s[1], ay = s[2], xref = "x", yref = "y", axref = "x", ayref = "y",
      showarrow = TRUE, arrowhead = 2, arrowsize = 1.3, arrowwidth = width, arrowcolor = col, text = "", standoff = 0, opacity = if (cut) 0.55 else 1)
    if (cut) { m <- (s + e) / 2
      ann[[length(ann) + 1]] <<- list(x = m[1], y = m[2], text = "\u2716", showarrow = FALSE, font = list(size = 22, color = LAB$do)) }
  }
  for (i in seq_len(nrow(st$edges))) arrow(st$edges[i, 1], st$edges[i, 2], LAB$ink)
  if (!is.null(st$removed)) for (i in seq_len(nrow(st$removed))) arrow(st$removed[i, 1], st$removed[i, 2], LAB$do, cut = TRUE, width = 1.6)
  for (n in names(DAG_POS)) {
    p <- DAG_POS[[n]]; is_lat <- n %in% lat
    shapes[[length(shapes) + 1]] <- list(type = "circle", xref = "x", yref = "y", x0 = p[1] - r, x1 = p[1] + r, y0 = p[2] - r, y1 = p[2] + r,
      fillcolor = if (is_lat) "rgba(122,79,208,0.10)" else DAG_COL[[n]], line = list(color = DAG_COL[[n]], width = 2.4, dash = if (is_lat) "dash" else "solid"))
    ann[[length(ann) + 1]] <- list(x = p[1], y = p[2], text = paste0("<b>", n, "</b>"), showarrow = FALSE,
      font = list(size = 18, color = if (is_lat) DAG_COL[[n]] else "#ffffff"))
  }
  if (length(lat)) ann[[length(ann) + 1]] <- list(x = DAG_POS$Z[1], y = DAG_POS$Z[2] + r + 0.09, text = "unobserved", showarrow = FALSE, font = list(size = 11, color = LAB$z))
  p <- plot_ly(x = c(-0.3, 1.3), y = c(-0.3, 1.3), type = "scatter", mode = "markers", marker = list(opacity = 0), hoverinfo = "none")
  p <- layout(p, title = list(text = title %||% st$label, x = 0.01, xanchor = "left", font = list(size = 14)),
    xaxis = list(visible = FALSE, range = c(-0.3, 1.3), fixedrange = TRUE), yaxis = list(visible = FALSE, range = c(-0.3, 1.3), scaleanchor = "x", fixedrange = TRUE),
    shapes = shapes, annotations = ann, showlegend = FALSE, paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    margin = list(l = 5, r = 5, t = 40, b = 5), font = list(family = LAB_FONT, color = LAB$ink))
  config(p, displayModeBar = FALSE)
}

# ---- sensitivity gauge: delta versus the critical threshold ---------------------------------------------
plt_gauge <- function(delta, dcrit, assumed = NULL, dmax = NULL) {
  top <- dmax %||% max(c(delta, dcrit, assumed, 0.05) * 1.35, na.rm = TRUE)
  top <- min(top, 2)
  dc <- if (is.na(dcrit)) NA_real_ else min(dcrit, top)
  shapes <- list(list(type = "rect", x0 = 0, x1 = if (is.na(dc)) top else dc, y0 = 0.25, y1 = 0.75, fillcolor = "rgba(46,125,91,0.22)", line = list(width = 0)),
                 list(type = "rect", x0 = if (is.na(dc)) top else dc, x1 = top, y0 = 0.25, y1 = 0.75, fillcolor = "rgba(183,121,31,0.25)", line = list(width = 0)))
  ann <- list(list(x = (if (is.na(dc)) top else dc) / 2, y = 0.5, text = "sign preservation guaranteed", showarrow = FALSE, font = list(size = 11, color = LAB$ok)),
              list(x = if (is.na(dc)) top / 2 else (dc + top) / 2, y = 0.5, text = if (is.na(dc)) "no critical threshold available" else "not guaranteed (reversal possible)", showarrow = FALSE, font = list(size = 11, color = LAB$warn)))
  p <- plot_ly(height = 190)
  pts <- data.frame(x = c(delta, assumed), nm = c("\u03b4(x): model", if (!is.null(assumed)) "assumed \u03b4"), col = c(LAB$do, if (!is.null(assumed)) LAB$obs),
                    sym = c("diamond", if (!is.null(assumed)) "circle"))
  pts <- pts[!is.na(pts$x), ]
  for (i in seq_len(nrow(pts))) p <- add_trace(p, x = pts$x[i], y = 0.5, type = "scatter", mode = "markers", name = pts$nm[i],
    marker = list(size = 16, color = pts$col[i], symbol = pts$sym[i], line = list(color = "#fff", width = 1.5)), hoverinfo = "x+name")
  if (!is.na(dc)) p <- add_trace(p, x = c(dc, dc), y = c(0.12, 0.88), type = "scatter", mode = "lines", name = "\u0394_crit(x)", line = list(color = LAB$ink, width = 2.6, dash = "dash"), hoverinfo = "x+name")
  p <- layout(p, shapes = shapes, annotations = ann, xaxis = .axis("sensitivity parameter \u03b4(x) = E|h\u2093(Z)|", range = c(0, top)),
    yaxis = list(visible = FALSE, range = c(0, 1), fixedrange = TRUE), showlegend = TRUE, legend = list(orientation = "h", x = 0, y = -0.45),
    margin = list(l = 40, r = 18, t = 8, b = 70), paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "#ffffff", font = list(family = LAB_FONT, color = LAB$ink, size = 12))
  config(p, displayModeBar = FALSE)
}
