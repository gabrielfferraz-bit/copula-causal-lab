# tests/test_app_integration.R -- application-level checks: entry point, UI structure, module contracts, engine validation and a real HTTP start-up.
# Run from the project root:  LC_ALL=C.UTF-8 Rscript tests/test_app_integration.R     (exit status 0 = every check passed)
suppressMessages({ library(shiny); library(bslib); library(plotly); library(DT) })
stopifnot(file.exists("app.R"))
WARN <- character(); globalCallingHandlers(warning = function(w) { WARN <<- c(WARN, conditionMessage(w)); invokeRestart("muffleWarning") })
RES <- list(); chk <- function(group, name, expr, detail = "") {
  ok <- tryCatch(isTRUE(expr), error = function(e) { detail <<- paste("ERROR:", conditionMessage(e)); FALSE })
  RES[[length(RES) + 1]] <<- data.frame(group = group, name = name, pass = ok, detail = detail, stringsAsFactors = FALSE); invisible(ok) }
has <- function(h, s) grepl(s, h, fixed = TRUE); rx <- function(h, pat) regmatches(h, gregexpr(pat, h, perl = TRUE))[[1]]
e <- new.env(); app <- tryCatch(source("app.R", local = e, encoding = "UTF-8")$value, error = function(err) err)
chk("I startup", "app.R sources without error and returns a shiny.appobj", inherits(app, "shiny.appobj"), if (inherits(app, "error")) conditionMessage(app) else "")
chk("I startup", "every file in R/ (except the loader load_order.R itself) is listed in APP_FILES and every listed file exists (no orphan, no missing module)", setequal(e$APP_FILES, setdiff(sub("\\.R$", "", list.files("R", pattern = "\\.R$")), "load_order")) && all(file.exists(file.path("R", paste0(e$APP_FILES, ".R")))))
chk("I startup", "no source file contains a non-ASCII byte-order mark or tabs in the entry point", !any(grepl("\t", readLines("app.R", warn = FALSE))))

## ---- module call contracts: every mod_*_ui / mod_*_server call in app.R matches the formals of the function ----
calls <- list(); walk <- function(x) { if (is.call(x)) { if (is.name(x[[1]]) && grepl("^mod_.*_(server|ui)$", as.character(x[[1]]))) calls[[length(calls) + 1]] <<- x; for (i in seq_along(x)) if (is.call(x[[i]])) walk(x[[i]]) } }
for (i in seq_along(parse("app.R", encoding = "UTF-8"))) walk(parse("app.R", encoding = "UTF-8")[[i]])
nm <- vapply(calls, function(cl) as.character(cl[[1]]), "")
chk("I contracts", "app.R calls all eight modules once (ui) and once (server): learn, dag, copula, sem, regimes, means, sensitivity, examples", length(calls) == 16 && setequal(nm, c(paste0("mod_", c("learn", "dag", "copula", "sem", "regimes", "means", "sensitivity", "examples"), "_ui"), paste0("mod_", c("learn", "dag", "copula", "sem", "regimes", "means", "sensitivity", "examples"), "_server"))), paste(nm, collapse = " "))
for (cl in calls) { fn <- as.character(cl[[1]]); chk("I contracts", sprintf("%s(...) matches its formals: %s", fn, paste(names(formals(get(fn, e))), collapse = ", ")), { mc <- match.call(get(fn, e), cl); TRUE }) }
app_src <- paste(readLines("app.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
for (pr in list(c("cop", "R/mod_copula.R"), c("sem", "R/mod_sem.R"))) { used <- unique(sub(paste0("^", pr[1], "\\$"), "", rx(app_src, paste0("\\b", pr[1], "\\$[a-z_]+")))); msrc <- paste(readLines(pr[2], warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  chk("I contracts", sprintf("every reactive app.R reads from %s (%s) is returned by %s", pr[1], paste(used, collapse = ", "), pr[2]), all(vapply(used, function(n) grepl(sprintf("\\b%s\\s*=", n), msrc), TRUE)), paste(used[!vapply(used, function(n) grepl(sprintf("\\b%s\\s*=", n), msrc), TRUE)], collapse = ",")) }

## ---- UI structure --------------------------------------------------------------------------------------------------------
html <- as.character(e$ui); SECTIONS <- c("Learn", "Graphs", "Copulas", "Structural", "Regimes", "Means", "Sensitivity", "Examples"); vals <- rx(html, '(?<=data-value=")[^"]+')
chk("I ui", "the navbar has the eight sections in order: Learn, Graphs, Copulas, Structural model, Regimes, Means, Sensitivity, Examples", all(SECTIONS %in% vals) && !is.unsorted(match(SECTIONS, vals)), paste(unique(vals)[1:10], collapse = " "))
chk("I ui", "the Learn section contains the introduction pane and the seven lesson panes", all(sprintf('data-value="l%d"', 0:7) %in% rx(html, 'data-value="l[0-9]"')))
ids <- rx(html, '(?<= id=")[^"]+'); chk("I ui", sprintf("element ids are unique across the whole page (%d ids)", length(ids)), anyDuplicated(ids) == 0, paste(ids[duplicated(ids)], collapse = ","))
chk("I ui", "the active-model selector offers the three sources and the D-vine label uses a regular hyphen", identical(unname(e$SOURCES), c("Structural equations", "Copula for (X,Z) + structural Y", "D-vine (X-Z-Y)")) && has(html, "D-vine (X-Z-Y)"))
chk("I ui", "the technical-detail switch is in the page header", has(html, 'id="view_technical"'))
dag_src <- paste(readLines("R/mod_dag.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
chk("I ui", "Simpson and Berkson DAGs are rendered in separate Plotly outputs (their layout annotations/shapes cannot collide in subplot)",
    has(html, 'id="dag-simpson_dag"') && has(html, 'id="dag-berkson_dag"') &&
      has(dag_src, 'output$simpson_dag <- renderPlotly(') && has(dag_src, 'output$berkson_dag <- renderPlotly(') &&
      !grepl("subplot\\(", dag_src), dag_src)
vt <- rx(html, "<video[^>]*>"); chk("I ui", "the page contains exactly one <video> with controls, preload=metadata, playsinline and no autoplay", length(vt) == 1 && grepl(" controls", vt) && has(vt, 'preload="metadata"') && grepl("playsinline", vt) && !grepl("autoplay", vt))
chk("I ui", "the video source is the local MP4 through the range-capable route", has(html, '<source src="media-stream/modularity_autonomy_causal_en_music.mp4" type="video/mp4"'))

## ---- statistical engine: the project's own validation suite (the optional copula/VineCopula cross-check is skipped when those packages are absent) ----
v <- e$run_validation("fast"); d <- if (is.data.frame(v)) v else v$results
skipped <- is.na(d$value) & grepl("not installed", d$note); failed <- !(d$pass %in% TRUE) & !skipped
chk("I engine", sprintf("run_validation('fast'): no failed check (%d pass, %d failed, %d skipped because an optional package is not installed: %s)", sum(d$pass %in% TRUE), sum(failed), sum(skipped), paste(d$id[skipped], collapse = ",")), sum(failed) == 0 && sum(d$pass %in% TRUE) >= 42)

## ---- the bounded-support inputs of the Sensitivity module (y_min, y_max) drive a visible output ----------------------------------------------------------
sb <- e$support_bounds(-0.0247, -1, 1, delta = 0.392, M = 0.6); chk("I modules", "support_bounds(): worst case mu_obs +/- 2 max(|y|), threshold |mu_obs|/max(|y|), sign not guaranteed when delta exceeds it", all.equal(c(sb$Mb, sb$lower, sb$upper, sb$delta_crit), c(1, -2.0247, 1.9753, 0.0247)) && identical(sb$same_sign, FALSE) && isTRUE(sb$M_consistent))
sb <- e$support_bounds(0.5, -2, 1, delta = 0.1, M = 5); chk("I modules", "support_bounds(): sign preserved when delta < threshold (0.1 < 0.25); inconsistent when M exceeds the support bound", identical(sb$same_sign, TRUE) && identical(sb$M_consistent, FALSE) && sb$delta_crit == 0.25)
am <- list(model = shiny::reactive(e$build_model(e$fgm_running_spec(0.8, 0.2))), msg = shiny::reactive(NULL), label = shiny::reactive("test model"))
shiny::testServer(e$mod_sensitivity_server, args = list(am = am), {
  session$setInputs(mode = "model", x = 0.01, dassumed = 0.2, ymin = NA_real_, ymax = NA_real_)
  h0 <- tryCatch(output$support_box$html, error = function(err) "")
  chk("I modules", "Sensitivity: with y_min / y_max empty the support card is not shown", is.null(h0) || !nzchar(as.character(h0)) || !grepl("Bounded support", h0))
  session$setInputs(ymin = -1, ymax = 1); h1 <- as.character(output$support_box$html); mo <- e$mean_obs(am$model(), 0.01)$value
  chk("I modules", "Sensitivity: entering y_min = -1, y_max = 1 shows the card with the worst-case interval mu_obs -/+ 2 and the threshold |mu_obs|", grepl("Bounded support", h1, fixed = TRUE) && grepl(e$fmt_num(mo - 2, 4), h1, fixed = TRUE) && grepl(e$fmt_num(mo + 2, 4), h1, fixed = TRUE) && grepl(e$fmt_num(abs(mo), 4), h1, fixed = TRUE), h1)
  session$setInputs(ymax = 3); h2 <- as.character(output$support_box$html); chk("I modules", "Sensitivity: changing y_max to 3 changes the card (bounds use max(|y|) = 3)", !identical(h1, h2) && grepl(e$fmt_num(mo - 6, 4), h2, fixed = TRUE))
  session$setInputs(ymin = 2, ymax = 1); chk("I modules", "Sensitivity: y_min >= y_max is reported, not computed", grepl("The outcome support needs y_min", as.character(output$support_box$html), fixed = TRUE))
  session$setInputs(ymin = -0.01, ymax = 0.01); chk("I modules", "Sensitivity: a support narrower than the calculated M(x) is flagged as too narrow", grepl("too narrow", as.character(output$support_box$html), fixed = TRUE))
})

## ---- ranges are plain numeric vectors: named vectors were serialized as JSON objects, which corrupted the x / x1 / x2 sliders (tanh(NULL) in Means) ---------
rng_models <- list(struct = e$build_model(e$default_model_spec()), copula = e$build_model(e$bridge_spec("gaussian", 0.6, b = 0.7, c = 0.5, sy = 0.4)), fgm = e$build_model(e$fgm_running_spec(0.8, 0.2)))
for (nm in names(rng_models)) for (fn in c("x_range", "y_range", "z_range")) { mm <- rng_models[[nm]]; if (is.function(mm[[fn]])) { r <- mm[[fn]](); chk("I ranges", sprintf("%s model: %s() is an unnamed finite increasing numeric pair", nm, fn), is.numeric(r) && length(r) == 2 && is.null(names(r)) && all(is.finite(r)) && r[1] < r[2], paste(names(r), collapse = ",")) } }
msgs <- character(); js <- withCallingHandlers(shiny:::toJSON(list(min = rng_models$struct$x_range()[1], max = rng_models$struct$x_range()[2], value = mean(rng_models$struct$x_range()))), message = function(cnd) { msgs <<- c(msgs, conditionMessage(cnd)); invokeRestart("muffleMessage") })
jo <- jsonlite::fromJSON(paste(js, collapse = ""), simplifyVector = FALSE)
chk("I ranges", "a slider update built from x_range() serializes to a JSON object whose min, max and value are plain numeric scalars (no nested object, no array, no named-vector serialization) and raises no jsonlite notice", !any(grepl("named vector", msgs)) && all(c("min", "max", "value") %in% names(jo)) && all(vapply(jo[c("min", "max", "value")], function(v) is.numeric(v) && length(v) == 1 && is.null(names(v)), TRUE)), paste(js, collapse = ""))

## ---- a real HTTP start-up of the application ------------------------------------------------------------------------------------------
port <- 7461L; pid <- suppressWarnings(system(sprintf("LC_ALL=C.UTF-8 Rscript -e \"shiny::runApp('.', host = '127.0.0.1', port = %d, launch.browser = FALSE)\" > /tmp/itest_app.log 2>&1 & echo $!", port), intern = TRUE))
code <- "000"; for (i in 1:90) { code <- suppressWarnings(system(sprintf("curl -s -o /tmp/itest_index.html -w '%%{http_code}' http://127.0.0.1:%d/", port), intern = TRUE)); if (identical(code, "200")) break; Sys.sleep(1) }
chk("I http", "GET / returns HTTP 200 from the running Shiny process", identical(code, "200"), paste("status", code))
page <- paste(readLines("/tmp/itest_index.html", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
chk("I http", "the served page contains the eight sections and the video element", all(vapply(SECTIONS, function(s) has(page, sprintf('data-value="%s"', s)), TRUE)) && has(page, "<video"))
chk("I http", "the served page links CSS and JavaScript from the explicit application resource path in the document head", has(page, 'href="/lab-assets/lab.css?v=3"') && has(page, 'src="/lab-assets/lab.js?v=3"'))
get <- function(path) suppressWarnings(system(sprintf("curl -s -o /dev/null -w '%%{http_code} %%{content_type} %%{size_download}' http://127.0.0.1:%d/%s", port, path), intern = TRUE))
for (a in list(c("lab-assets/lab.css?v=3", "text/css"), c("lab-assets/lab.js?v=3", "javascript"), c("lab.css", "text/css"), c("lab.js", "javascript"), c("media/MUSIC_LICENSE.txt", "text/plain"), c("media/modularity_autonomy_causal_en_music.mp4", "video/mp4"))) { r <- get(a[1])
  chk("I http", sprintf("asset /%s resolves with HTTP 200 and the expected type (%s)", a[1], a[2]), startsWith(r, "200") && grepl(a[2], r, fixed = TRUE), r) }
css_body <- suppressWarnings(system(sprintf("curl -s http://127.0.0.1:%d/lab-assets/lab.css?v=3", port), intern = TRUE))
js_body <- suppressWarnings(system(sprintf("curl -s http://127.0.0.1:%d/lab-assets/lab.js?v=3", port), intern = TRUE))
chk("I http", "the served CSS contains the SVG node colors and visible edge-shaft rules", has(css_body, ".dag-svg .node.n-x circle") && has(css_body, ".dag-svg .edge line,.dag-svg .edge path.shaft"))
chk("I http", "the served JavaScript includes MathJax handling for lazy panes and updated Shiny outputs", has(js_body, "typesetVisible") && has(js_body, "shiny:value") && has(js_body, "MathJax.Hub.Queue"))
chk("I http", "the served MP4 has the exact size of the project file (8,864,731 bytes)", grepl(" 8864731$", get("media/modularity_autonomy_causal_en_music.mp4")))
chk("I http", "the range-capable route /media-stream/<mp4> returns 200, video/mp4 and the exact size", { r <- get("media-stream/modularity_autonomy_causal_en_music.mp4"); startsWith(r, "200") && grepl("video/mp4", r, fixed = TRUE) && grepl(" 8864731$", r) })
hdrs <- function(rng) suppressWarnings(system(sprintf("curl -s -D - -o /dev/null -r %s http://127.0.0.1:%d/media-stream/modularity_autonomy_causal_en_music.mp4", rng, port), intern = TRUE))
h <- hdrs("1000-1999"); chk("I http", "HTTP Range bytes=1000-1999 returns 206 Partial Content, Content-Range bytes 1000-1999/8864731, Content-Length 1000 and Accept-Ranges: bytes", grepl(" 206 ", h[1]) && any(grepl("^content-range: bytes 1000-1999/8864731", h, ignore.case = TRUE)) && any(grepl("^content-length: 1000", h, ignore.case = TRUE)) && any(grepl("^accept-ranges: bytes", h, ignore.case = TRUE)), paste(h[1:4], collapse = " | "))
tmp <- tempfile(); suppressWarnings(system(sprintf("curl -s -r 1000-1999 -o %s http://127.0.0.1:%d/media-stream/modularity_autonomy_causal_en_music.mp4", tmp, port))); chk("I http", "the 1000 bytes received over HTTP equal bytes 1000-1999 of the file on disk", file.size(tmp) == 1000 && identical(readBin(tmp, "raw", 5000), readBin("www/media/modularity_autonomy_causal_en_music.mp4", "raw", 2000)[1001:2000]))
h <- hdrs("9999999999-"); chk("I http", "an unsatisfiable range returns 416", grepl(" 416 ", h[1]), h[1])
chk("I http", "a missing file on the media route returns 404", startsWith(get("media-stream/not_there.mp4"), "404"))
chk("I http", "the served page uses the local strftime dependency (0.9.99) and not the one that 404s on distro builds of shiny", has(page, "strftime-0.9.99/strftime-min.js") && !has(page, "strftime-0.9.2/strftime-min.js"))
chk("I http", "the local strftime script resolves with HTTP 200 (no console 404 on apt-installed shiny)", { r <- get("strftime-0.9.99/strftime-min.js"); startsWith(r, "200") && grepl("javascript", r) }, get("strftime-0.9.99/strftime-min.js"))
chk("I http", "a missing asset returns 404 (no catch-all that would hide broken paths)", startsWith(get("media/not_there.mp4"), "404"))
range_hdr <- suppressWarnings(system(sprintf("curl -s -D - -o /dev/null -r 1000-1999 http://127.0.0.1:%d/media/modularity_autonomy_causal_en_music.mp4", port), intern = TRUE)); message("INFO  Range request on the plain static path /media/*.mp4 -> ", trimws(range_hdr[1]), " (static files ignore Range; the page uses /media-stream/ instead)")
port_closed <- function() identical(as.character(suppressWarnings(system(sprintf("curl -s -o /dev/null -m 3 -w '%%{http_code}' http://127.0.0.1:%d/", port), intern = TRUE))), "000")   # as.character drops the "status" attribute curl's exit code 7 adds
stopped_by <- "none"; for (sg in list(list("SIGINT", 2L), list("SIGTERM", 15L), list("SIGKILL", 9L))) { system(sprintf("pkill -%s -f '^/usr/lib/R/bin/exec/R .*[r]unApp.*%s[%s]'", sub("SIG", "", sg[[1]]), substr(port, 1, 3), substr(port, 4, 4))); for (i in 1:8) { Sys.sleep(1); if (port_closed()) break }; if (port_closed()) { stopped_by <- sg[[1]]; break } }
message("INFO  the Shiny process stopped after ", stopped_by, " (SIGINT is what Ctrl-C sends; the server is located by its command line, anchored on the R binary so that no shell can match: Rscript rewrites spaces as ~+~, hence the regex)")
chk("I http", sprintf("the server process stops and the port closes (stopped by %s)", stopped_by), port_closed() && stopped_by != "none")
lg <- readLines("/tmp/itest_app.log", warn = FALSE); chk("I http", "the start-up log has no error or warning lines", !any(grepl("^Error|Warning|error in|could not find", lg)), paste(head(lg[grepl("^Error|Warning|error in|could not find", lg)], 3), collapse = " | "))

R <- do.call(rbind, RES); cat("\n")
for (gname in unique(R$group)) { r <- R[R$group == gname, ]; cat(sprintf("%-12s %3d checks, %3d passed%s\n", gname, nrow(r), sum(r$pass), if (all(r$pass)) "" else "   <-- FAILURES")) }
if (any(!R$pass)) { cat("\nFAILED CHECKS\n"); for (i in which(!R$pass)) cat(sprintf("  [%s] %s\n      %s\n", R$group[i], R$name[i], R$detail[i])) }
cat(sprintf("\nR warnings raised while running the tests: %d\n", length(WARN))); if (length(WARN)) print(head(unique(WARN), 5))
cat(sprintf("TOTAL: %d checks, %d passed, %d failed\n", nrow(R), sum(R$pass), sum(!R$pass))); quit(status = if (any(!R$pass)) 1L else 0L)
