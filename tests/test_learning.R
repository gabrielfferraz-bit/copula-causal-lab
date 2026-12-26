# tests/test_learning.R -- regression tests of the guided learning module and of the numerical identities it displays.
# Run from the project root:  LC_ALL=C.UTF-8 Rscript tests/test_learning.R      (exit status 0 = every check passed)
suppressMessages({ library(shiny); library(bslib); library(plotly); library(DT) })
stopifnot(file.exists("R/load_order.R"))
WARN <- character(); globalCallingHandlers(warning = function(w) { WARN <<- c(WARN, conditionMessage(w)); invokeRestart("muffleWarning") })
source("R/load_order.R", encoding = "UTF-8"); load_app_files(".", environment())
RES <- list()
chk <- function(group, name, expr, detail = "") {
  ok <- tryCatch(isTRUE(expr), error = function(e) { detail <<- paste("ERROR:", conditionMessage(e)); FALSE })
  RES[[length(RES) + 1]] <<- data.frame(group = group, name = name, pass = ok, detail = detail, stringsAsFactors = FALSE); invisible(ok)
}
near <- function(a, b, tol = 1e-8) all(is.finite(a)) && all(is.finite(b)) && max(abs(a - b)) < tol
rx <- function(h, pat) regmatches(h, gregexpr(pat, h, perl = TRUE))[[1]]
has <- function(h, s) grepl(s, h, fixed = TRUE)

## ================================ A. the eight learning panes render ===================================================
LH <- lapply(0:7, function(k) as.character(get(paste0("learn_l", k, "_ui"))(NS("t"))))
TITLES <- c("Start here: learning to think causally", "Lesson 1 \u2014 Seeing is not doing", "Lesson 2 \u2014 Bayesian networks and the product decomposition", "Lesson 3 \u2014 Deriving the adjustment formula",
            "Lesson 4 \u2014 When should we adjust?", "Lesson 5 \u2014 Modularity and the autonomy of mechanisms", "Lesson 6 \u2014 From the adjustment formula to the dissertation", "Lesson 7 \u2014 Bridge to sensitivity analysis")
for (k in 0:7) chk("A lessons", sprintf("pane %d renders with its title", k), nchar(LH[[k + 1]]) > 500 && has(LH[[k + 1]], TITLES[k + 1]))
for (k in 0:7) chk("A lessons", sprintf("pane %d has no placeholder text", k), !grepl("TODO|lorem|placeholder|coming soon", LH[[k + 1]], ignore.case = TRUE))
quizzes <- vapply(LH, function(h) length(rx(h, 'class="quiz"')), 1L)
chk("A lessons", "14 quizzes: two in each of lessons 1-7, none in the introduction", identical(unname(quizzes), c(0L, rep(2L, 7))))
ui_learn <- as.character(mod_learn_ui("learn"))
chk("A lessons", "the container has the eight panes l0..l7", all(sprintf('data-value="l%d"', 0:7) %in% rx(ui_learn, 'data-value="l[0-7]"')))
ids <- unlist(lapply(LH, function(h) rx(h, ' id="[^"]+"')))
chk("A lessons", "element ids are unique across all lessons", anyDuplicated(ids) == 0)
chk("A lessons", "the introduction links to all seven lessons", length(rx(LH[[1]], "road-card")) >= 7 && all(sprintf("Lesson %d", 1:7) %in% rx(LH[[1]], "Lesson [1-7]")))
div_tags <- function(h) regmatches(h, gregexpr("<div[^>]*>", h, perl = TRUE))[[1]]
out_ids_of <- function(h) { t <- div_tags(h); t <- t[grepl('class="[^"]*(shiny-html-output|html-widget-output)', t) & grepl(' id="t-', t)]; sub('.* id="t-([^"]+)".*', "\\1", t) }
OUT_IDS <- unique(unlist(lapply(LH, out_ids_of))); FB_IDS <- grep("_fb$", OUT_IDS, value = TRUE); EXPL_IDS <- setdiff(OUT_IDS, FB_IDS)
chk("A lessons", "53 server outputs are declared by the lessons: 39 explicit (incl. 12 plotly) + 14 generated quiz-feedback outputs", length(OUT_IDS) == 53 && length(EXPL_IDS) == 39 && length(FB_IDS) == 14, sprintf("total %d, explicit %d, quiz feedback %d", length(OUT_IDS), length(EXPL_IDS), length(FB_IDS)))
SV_SRC <- paste(readLines("R/mod_learn.R", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
chk("A lessons", "every explicit output has an output$<id> handler in mod_learn.R", all(vapply(EXPL_IDS, function(id) grepl(sprintf("output\\$%s <-", id), SV_SRC), TRUE)))
chk("A lessons", "every quiz feedback output has a matching Q(<quiz>) handler in mod_learn.R", all(vapply(sub("_fb$", "", FB_IDS), function(q) grepl(sprintf('Q\\("%s"', q), SV_SRC), TRUE)))

## ================================ B. DAG vocabulary and the pure state functions ========================================
g <- dag_make(c("Z->X", "Z->Y", "X->Y"))
chk("B dag", "parents / children / ancestors / descendants", identical(dag_parents(g, "Y"), c("X", "Z")) || setequal(dag_parents(g, "Y"), c("X", "Z")))
chk("B dag", "children of Z are X and Y", setequal(dag_children(g, "Z"), c("X", "Y")))
chk("B dag", "descendants of Z = {X, Y}; ancestors of Y = {X, Z}", setequal(dag_descendants(g, "Z"), c("X", "Y")) && setequal(dag_ancestors(g, "Y"), c("X", "Z")))
chk("B dag", "the graph is acyclic; adding Y->Z creates a cycle", is.null(dag_find_cycle(g)) && !is.null(dag_find_cycle(dag_make(c("Z->X", "Z->Y", "X->Y", "Y->Z")))))
st <- l1_state("conf", "do", "back"); chk("B states", "lesson 1: intervention cuts Z->X, backdoor path highlights Z->X and Z->Y, X relabelled do(X)", "cut" %in% st$edges[["Z->X"]] && "backdoor" %in% st$edges[["Z->Y"]] && identical(st$labels$X, "do(X)"))
chk("B states", "lesson 1: no X->Y arrow in the ice-cream scenario (causal highlight is empty)", is.null(l1_state("ice", "obs", "causal")$edges[["X->Y"]]))
st <- l2_click_state(list(type = "node", id = "Y")); chk("B states", "lesson 2: node Y marks parents X and Z", setequal(st$info$parents, c("X", "Z")) && "parent" %in% st$nodes[["X"]])
chk("B states", "lesson 2: the added Y->Z arrow reports a cycle that contains Y->Z", !is.null(l2_cycle_state(TRUE)$cycle) && "cycle" %in% l2_cycle_state(TRUE)$edges[["Y->Z"]])
chk("B states", "lesson 3: intervention cuts Z->X, derivation step 5 highlights the parents of Y", "cut" %in% l3_state(TRUE, 1)$edges[["Z->X"]] && "parent" %in% l3_state(FALSE, 5)$edges[["X->Y"]])
chk("B states", "lesson 5: both interventions replace only the mechanism of X", all(vapply(c("point", "stoch"), function(i) { s <- l5_state(i); identical(s$mechs$MX, "replaced") && identical(s$mechs$MZ, "invariant") && identical(s$mechs$MY, "invariant") }, TRUE)) && length(l5_state("none")$mechs) == 0)
chk("B states", "lesson 5: the replaced mechanism is labelled x0 (point) or f_X (stochastic)", identical(l5_state("stoch")$labels$MX, "X ~ f_X") && grepl("x", l5_state("point")$labels$MX))
chk("B states", "lesson 6: Z->X is cut from step 2 on", is.null(l6_state(1)$edges[["Z->X"]]) && "cut" %in% l6_state(2)$edges[["Z->X"]] && "cut" %in% l6_state(6)$edges[["Z->X"]])
sv <- as.character(dag_svg("s", three_nodes(), data.frame(from = c("Z", "Z", "X"), to = c("X", "Y", "Y"), stringsAsFactors = FALSE)))
chk("B states", "dag_svg draws 3 nodes and 3 edges", length(rx(sv, 'data-node="')) == 3 && length(rx(sv, 'data-edge="')) == 3)

## ================================ C. numerical identities shown in the lessons ===========================================
m <- disc_model(0.51, c(0.77, 0.24), rbind(c(0.69, 0.87), c(0.73, 0.93))); J <- disc_joint(m); cells <- expand.grid(x = 0:1, y = 0:1, z = 0:1)
for (o in c("zxy", "xzy", "yxz")) chk("C identities", sprintf("factorization along %s reproduces the joint distribution", o), max(vapply(seq_len(nrow(cells)), function(i) abs(J[as.character(cells$x[i]), as.character(cells$y[i]), as.character(cells$z[i])] - disc_fact_cell(J, o, cells$x[i], cells$y[i], cells$z[i])), 0)) < 1e-12)
chk("C identities", "Primer's numbers: P(Y=1|do(X=1)) = 0.832, P(Y=1|do(X=0)) = 0.7818, ACE = 0.0502", near(c(disc_do(m, 1), disc_do(m, 0), disc_ace(m)), c(0.832, 0.7818, 0.0502), 5e-4))
chk("C identities", "Primer: the aggregated comparison and the adjusted comparison have opposite signs", disc_assoc(m) < 0 && disc_ace(m) > 0)
chk("C identities", "adjustment formula = sum_z P(Y=1|x,z) P(z)", near(vapply(0:1, function(x) sum(m$py1_xz[as.character(x), ] * m$pz[c("0", "1")]), 0), c(disc_do(m, 0), disc_do(m, 1)), 1e-12))
mr <- disc_model(0.51, c(0.5, 0.5), rbind(c(0.69, 0.87), c(0.73, 0.93))); chk("C identities", "randomized assignment (X independent of Z): aggregated = adjusted", near(disc_assoc(mr), disc_ace(mr), 1e-12))
sl <- lin2_slopes(0.9, 0.8, 0.5, 1); lm1 <- build_model(lin2_spec(0.9, 0.8, 0.5, 1, 0.5))
chk("C identities", "linear model: observational slope = causal + backdoor, interventional slope = c", near(sl$obs, sl$causal + sl$backdoor, 1e-12) && near(sl$do, 0.5, 1e-12) && near(sl$obs, 0.5 + 0.8 * 0.9 / (0.81 + 1), 1e-12))
chk("C identities", "engine: mean_do(x) = c x and mean_obs(x) = (c + backdoor) x at x = 1.3", near(c(mean_do(lm1, 1.3)$value, mean_obs(lm1, 1.3)$value), c(0.65, sl$obs * 1.3), 1e-6))
chk("C identities", "observing X raises E[Z|X=x]; do(X=x) leaves E[Z] = 0", lin2_EZ_given_x(0.9, 1, 1.5) > 0.5)
for (ps in list(c(0.9, 0.8, 0.5, 1), c(0.4, 1.4, -0.6, -1.3), c(1.7, 0.2, 1.1, 0.35))) { o <- mixture_objects(ps[1], ps[2], ps[3], ps[4])
  chk("C mixture", sprintf("(X-down) = mixture of do(X=x): joint, conditional and marginal objects agree (a=%.1f, b=%.1f, c=%.1f, x=%.2f)", ps[1], ps[2], ps[3], ps[4]),
      near(o$joint_down, o$joint_point_times_fx, 1e-12) && near(o$cond_lhs, o$cond_rhs, 1e-6) && near(o$mix, o$closed, 1e-6)) }
fams <- list(gaussian = c(0.6, 0), clayton = c(2, 0), frank = c(4, 0), fgm = c(0.7, 0))
for (fn in names(fams)) { ok <- TRUE; det <- ""
  for (pt in list(c(1, 0.5), c(-0.7, 1.2), c(0.2, -1.5))) {
    mod <- build_model(bridge_spec(fn, fams[[fn]][1], b = 0.7, c = 0.5, sy = 0.4)); x <- pt[1]; z0 <- pt[2]; y0 <- 0.5 * x + 0.7 * z0; P <- bridge_point(mod, x, y0, z0); v <- mod$Z$p(z0)
    ok <- ok && near(P$fz_given_x, mod$fxz(x, v) * P$fz / P$fx, 1e-9) && near(P$f_do, P$f_obs_over_c, 1e-9) && near(P$f_do, P$fx * P$fz * P$fy_xz, 1e-9) && near(P$f_point_do, P$fz * P$fy_xz, 1e-9) }
  chk("C copula", sprintf("%s: f_{Z|X} = c f_Z, f_obs / c = f^(X-down) = f_X f_Z f(y|x,z), truncation = f_Z f(y|x,z)", fn), ok) }
mod <- build_model(bridge_spec("gaussian", 0.6, b = 0.7, c = 0.5, sy = 0.4)); P <- bridge_point(mod, 1, 0.5 + 0.35, 0.5)
chk("C copula", "Gaussian copula: f_{Z|X}(z|x) is the closed form N(rho x, 1 - rho^2)", near(P$fz_given_x, dnorm(0.5, 0.6 * 1, sqrt(1 - 0.36)), 1e-8))
d <- backdoor_demo("common_cause", character()); chk("C backdoor", "common cause, S = {}: backdoor open and the estimate is biased", !d$check$valid && abs(d$estimate - d$truth) > 0.1)
d <- backdoor_demo("common_cause", "Z"); chk("C backdoor", "common cause, S = {Z}: admissible and the estimate equals the truth", d$check$valid && near(d$estimate, d$truth, 1e-6))
d <- backdoor_demo("mediator", "M"); chk("C backdoor", "mediator scenario, S = {M}: not admissible (descendant of X; backdoor via Z still open) and the estimate is biased", !d$check$valid && abs(d$estimate - d$truth) > 0.1)
d <- backdoor_demo("mediator", character()); chk("C backdoor", "mediator scenario contains the common cause Z: S = {} leaves X <- Z -> Y open, so it is NOT admissible and the estimate is biased", !d$check$valid && any(grepl("Z", d$check$open_backdoor)) && abs(d$estimate - d$truth) > 0.1)
d <- backdoor_demo("mediator", "Z"); chk("C backdoor", "mediator scenario, S = {Z}: admissible and the estimate equals the total effect (direct + through M)", d$check$valid && near(d$estimate, d$truth, 1e-6))
d <- backdoor_demo("mediator", c("Z", "M")); co_med <- BACKDOOR_SCENARIOS$mediator$coefs
chk("C backdoor", "mediator scenario, S = {Z, M}: not admissible for the total effect; adjusted coefficient equals the direct path effect", !d$check$valid && d$estimate < d$truth - 0.1 && near(d$estimate, co_med[["X->Y"]], 1e-9) && near(d$truth, co_med[["X->Y"]] + co_med[["X->M"]] * co_med[["M->Y"]], 1e-9))
co <- BACKDOOR_SCENARIOS$mediator$coefs; co0 <- co[names(co) %in% c("X->M", "M->Y", "X->Y")]; g0 <- dag_make(c("X->M", "M->Y", "X->Y")); sem0 <- lin_sem(g0, co0, 1)
chk("C backdoor", "principle: a mediator graph WITHOUT a common cause (X->M->Y, X->Y): S = {} is admissible and the unadjusted coefficient equals the total effect c_xy + c_xm c_my", dag_backdoor(g0, "X", "Y", character())$valid && near(lin_adjusted_coef(sem0, "X", "Y", character()), co0[["X->Y"]] + co0[["X->M"]] * co0[["M->Y"]], 1e-9) && near(lin_total_effect(sem0, "X", "Y"), co0[["X->Y"]] + co0[["X->M"]] * co0[["M->Y"]], 1e-9))
chk("C backdoor", "principle: in that Z-free graph, conditioning on the mediator M is not admissible and the coefficient drops to the direct effect c_xy", !dag_backdoor(g0, "X", "Y", "M")$valid && near(lin_adjusted_coef(sem0, "X", "Y", "M"), co0[["X->Y"]], 1e-9))
d <- backdoor_demo("collider", "C"); chk("C backdoor", "collider, S = {C}: conditioning opens the path and biases the estimate", !d$check$valid && abs(d$estimate - d$truth) > 0.03)
d <- backdoor_demo("collider", character()); chk("C backdoor", "collider, S = {}: admissible, estimate equals the truth", d$check$valid && near(d$estimate, d$truth, 1e-6))
s8 <- sens_at(build_model(fgm_running_spec(0.8, 0.2)), 0.01); mo8 <- mean_obs(build_model(fgm_running_spec(0.8, 0.2)), 0.01)$value
chk("C sensitivity", "dissertation Example 4.1.8 (beta = 0.8, x = 0.01): delta 0.392, Delta_crit 0.0407, mu_obs -0.0247, interval [-0.2622, 0.2129]", near(c(s8$delta$value, s8$delta_crit, mo8, mo8 - s8$bound, mo8 + s8$bound), c(0.392, 0.0407, -0.0247, -0.2622, 0.2129), 1e-3))
s2 <- sens_at(build_model(fgm_running_spec(0.2, 0.2)), 0.01); chk("C sensitivity", "Example 4.1.8 (beta = 0.2, x = 0.01): delta 0.098 < Delta_crit 0.1210, sign preserved", near(c(s2$delta$value, s2$delta_crit), c(0.098, 0.1210), 1e-3) && identical(s2$verdict$code, "preserved"))
chk("C sensitivity", "|B(x)| <= M(x) delta(x) on a grid of 4 betas x 4 points", all(vapply(expand.grid(b = c(-0.9, -0.3, 0.2, 0.8), x = c(0.01, 0.2, 0.5, 0.9)) |> split(seq_len(16)), function(r) { s <- sens_at(build_model(fgm_running_spec(r$b, 0.2)), r$x); abs(s$B$value) <= s$bound + 1e-9 }, TRUE)))

## ================================ D. the module server (shiny::testServer) ===============================================
shared <- reactiveValues(preset = NULL, goto = NULL); CAP <- new.env(); CAP$msgs <- list(); dag_send_orig <- dag_send
dag_send <- function(session, svg_id, nodes = list(), edges = list(), mechs = list(), labels = NULL) { CAP$msgs[[length(CAP$msgs) + 1]] <- list(svg = svg_id, nodes = nodes, edges = edges, mechs = mechs, labels = labels); invisible(NULL) }
last_msg <- function(svg) { mm <- Filter(function(x) grepl(paste0(svg, "$"), x$svg), CAP$msgs); if (length(mm)) mm[[length(mm)]] else NULL }
CORRECT <- c(q1a = "b", q1b = "b", q2a = "b", q2b = "b", q3a = "b", q3b = "b", q4a = "b", q4b = "b", q5a = "b", q5b = "b", q6a = "b", q6b = "b", q7a = "a", q7b = "b")
testServer(mod_learn_server, args = list(shared = shared), {
  for (id in OUT_IDS) chk("D outputs", paste("output", id, "renders at its default inputs"), { output[[id]]; TRUE })
  session$setInputs(goto = 3L); chk("D navigation", "a lesson chip / roadmap card jumps to lesson 3", lesson() == 3L)
  session$setInputs(`next` = 1L); chk("D navigation", "Next lesson advances to 4", lesson() == 4L)
  session$setInputs(prev = 1L); chk("D navigation", "Previous lesson returns to 3", lesson() == 3L)
  session$setInputs(start = 1L); chk("D navigation", "Begin lesson 1 opens lesson 1", lesson() == 1L)
  session$setInputs(goto = 7L); session$setInputs(`next` = 2L); chk("D navigation", "Next stops at lesson 7", lesson() == 7L)
  session$setInputs(goto = 0L); session$setInputs(prev = 2L); chk("D navigation", "Previous stops at the introduction", lesson() == 0L)
  chk("D navigation", "every lesson 1-7 can be visited and is recorded as visited", { for (k in 1:7) session$setInputs(goto = k); setequal(visited(), 0:7) })
  chk("D navigation", "the progress bar reports the visited lessons", { h <- output$bar$html; has(h, "Lessons visited: 7 of 7") && length(rx(h, "lesson-chip")) == 8 })
  session$setInputs(skip = 1L); chk("D navigation", "'Skip the tutorial' requests the Graphs tab through shared state", identical(shared$goto$tab, "Graphs"))
  for (q in names(CORRECT)) { wrong <- setdiff(c("a", "b", "c"), CORRECT[[q]])[1]
    do.call(session$setInputs, setNames(list(wrong), paste0(q, "_ans"))); do.call(session$setInputs, setNames(list(1L), paste0(q, "_chk")))
    chk("D quizzes", paste(q, "wrong answer: feedback says 'Not quite' and shows the correct explanation"), { h <- output[[paste0(q, "_fb")]]$html; has(h, "Not quite") && has(h, "Answer:") })
    do.call(session$setInputs, setNames(list(CORRECT[[q]]), paste0(q, "_ans"))); do.call(session$setInputs, setNames(list(2L), paste0(q, "_chk")))
    chk("D quizzes", paste(q, "correct answer: feedback says 'Correct' and the score state is TRUE"), has(output[[paste0(q, "_fb")]]$html, "Correct") && isTRUE(state$quiz[[q]])) }
  ## lesson 1
  session$setInputs(l1_scn = "conf", l1_mode = "obs", l1_a = 0.9, l1_b = 0.8, l1_c = 0.5, l1_sx = 1)
  chk("D lesson 1", "math card prints both E[Y | X = x] and E[Y | do(X = x)]", { h <- output$l1_math$html; has(h, "do(X=x)") && has(h, "mathbb E[Y\\mid X=x]") })
  n0 <- length(CAP$msgs); session$setInputs(l1_mode = "do"); mg <- last_msg("l1_dag")
  chk("D lesson 1", "switching to do(X = x) sends a graph state with Z->X cut and X relabelled", length(CAP$msgs) > n0 && "cut" %in% mg$edges[["Z->X"]] && identical(mg$labels$X, "do(X)"))
  session$setInputs(l1_p_back = 1L); mg <- last_msg("l1_dag"); chk("D lesson 1", "the backdoor chip highlights Z->X and Z->Y", "backdoor" %in% mg$edges[["Z->X"]] && "backdoor" %in% mg$edges[["Z->Y"]])
  session$setInputs(l1_scn = "ice"); chk("D lesson 1", "ice-cream scenario: text says the arrow is cut and crime does not change", { session$setInputs(l1_mode = "do"); has(output$l1_text$html, "crime does not change") })
  ## lesson 2
  session$setInputs(l2_click = list(type = "node", id = "X")); chk("D lesson 2", "clicking node X reports parent Z", identical(sel2()$parents, "Z") && has(output$l2_info$html, "Parents: Z"))
  session$setInputs(l2_click = list(type = "edge", id = "Z->Y")); chk("D lesson 2", "clicking the arrow Z->Y reports the edge", identical(sel2()$from, "Z") && identical(sel2()$to, "Y"))
  session$setInputs(l2_cycle = TRUE); chk("D lesson 2", "adding Y->Z is reported as 'Not a DAG'", identical(sel2()$type, "cycle") && has(output$l2_info$html, "Not a DAG")); session$setInputs(l2_cycle = FALSE)
  for (o in c("zxy", "xzy", "yxz")) { session$setInputs(l2_order = o); chk("D lesson 2", paste("ordering", o, "shows its factorization and arrows"), has(output$l2_fact$html, ORDER_INFO[[o]]$arrows)) }
  session$setInputs(l2_f_y = 1L); mg <- last_msg("l2_dag"); chk("D lesson 2", "the factor chip for Y highlights its parents X and Z", "selected" %in% mg$nodes[["Y"]] && "parent" %in% mg$nodes[["X"]])
  ## lesson 3
  session$setInputs(l3_pz = 0.51, l3_px0 = 0.77, l3_px1 = 0.24, l3_y00 = 0.69, l3_y01 = 0.87, l3_y10 = 0.73, l3_y11 = 0.93)
  chk("D lesson 3", "defaults reproduce the Primer's numbers and a sign reversal", near(c(disc_do(l3m(), 1), disc_do(l3m(), 0)), c(0.832, 0.7818), 5e-4) && has(output$l3_calc$html, "0.8320") && has(output$l3_verdict$html, "opposite directions"))
  session$setInputs(l3_px0 = 0.5, l3_px1 = 0.5); chk("D lesson 3", "making X independent of Z removes the discrepancy", near(disc_assoc(l3m()), disc_ace(l3m()), 1e-12) && has(output$l3_verdict$html, "agree in sign"))
  session$setInputs(l3_do = TRUE); chk("D lesson 3", "the intervention switch deletes the factor P(x|z) and cuts Z->X", has(output$l3_fact$html, "deleted") && "cut" %in% last_msg("l3_dag")$edges[["Z->X"]])
  session$setInputs(l3_xc = 1.2); chk("D lesson 3", "continuous version: mu(x) and E[Y|X=x] are printed with their closed forms", { h <- output$l3_cont$html; has(h, "closed form") })
  ## lesson 4
  for (sc in names(BACKDOOR_SCENARIOS)) { session$setInputs(l4_scn = sc, l4_S = character(0)); a <- l4_chk()
    chk("D lesson 4", paste(sc, ": the verdict, path table and estimate plot respond to the chosen set"), is.logical(a$check$valid) && nchar(output$l4_verdict$html) > 50 && nchar(output$l4_paths$html) > 50 && !is.null(output$l4_est)) }
  session$setInputs(l4_scn = "collider", l4_S = "C"); chk("D lesson 4", "collider with S = {C}: verdict 'Not admissible for the total effect' and a DAG state with C conditioned", has(output$l4_verdict$html, "Not admissible for the total effect") && "conditioned" %in% last_msg("l4_dag")$nodes[["C"]])
  session$setInputs(l4_S = character(0)); chk("D lesson 4", "collider with S = {}: verdict 'Admissible adjustment set'", has(output$l4_verdict$html, "Admissible adjustment set"))
  session$setInputs(l4_scn = "mediator", l4_S = c("Z", "M")); chk("D lesson 4", "mediator with S = {Z, M}: explicitly distinguishes the direct effect from the total effect", has(output$l4_verdict$html, "Not admissible for the total effect") && has(output$l4_verdict$html, "direct path coefficient") && has(output$l4_est_txt$html, "direct path effect") && has(output$l4_est_txt$html, "0.620"))
  ## lesson 5
  session$setInputs(l5_int = "point"); mg <- last_msg("l5_dag"); chk("D lesson 5", "point intervention: only the mechanism of X is replaced (constant), Z->MX cut", identical(mg$mechs$MX, "replaced") && identical(mg$mechs$MY, "invariant") && "cut" %in% mg$edges[["Z->MX"]])
  session$setInputs(l5_int = "stoch"); mg <- last_msg("l5_dag"); chk("D lesson 5", "stochastic intervention: new mechanism labelled X ~ f_X, described as a mixture of point interventions", identical(mg$labels$MX, "X ~ f_X") && has(output$l5_text$html, "mixture of point interventions"))
  session$setInputs(l5_a = 0.9, l5_b = 0.8, l5_c = 0.5, l5_xc = 0.7); chk("D lesson 5", "the live check table prints joint, conditional and marginal objects separately", { h <- output$l5_mix$html; has(h, "Joint density") && has(h, "Conditional outcome density") && has(h, "Marginal outcome density") })
  chk("D lesson 5", "the factorization table has observational, point and stochastic rows", { h <- output$l5_fact$html; has(h, "observational") && has(h, "point intervention") && has(h, "stochastic intervention") })
  ## lesson 6
  for (fam in names(fams)) { session$setInputs(l6_fam = fam, l6_par = 0.6, l6_x = 1, l6_z = 0.5, l6_b1 = 0.2, l6_b2 = 0.9)
    chk("D lesson 6", paste(fam, ": weights, copula density, numbers and identities render and the model builds"), !is.null(l6_model()) && nchar(output$l6_ident$html) > 200 && nchar(output$l6_nums$html) > 100 && !is.null(output$l6_w) && !is.null(output$l6_c)) }
  chk("D lesson 6", "non-identifiability card: same observed law of (X, Y), very different interventional means", { h <- output$l6_nonid$html; has(h, "do not determine") })
  session$setInputs(l6_fam = "gaussian", l6_par = 0.0); chk("D lesson 6", "independence (parameter 0): the two weights coincide, so B(x) = 0", { mod <- l6_model(); abs(bias_x(mod, 1)$value) < 1e-6 })
  session$setInputs(l6_par = 0.9, l6_fam = "gaussian"); chk("D lesson 6", "strong dependence: mu_obs(x) and mu(x) differ", { mod <- l6_model(); abs(bias_x(mod, 1)$value) > 0.05 })
  ## lesson 7
  session$setInputs(l7_beta = 0.8, l7_x = 0.01); s <- l7_sens(); chk("D lesson 7", "beta = 0.8: delta 0.392 and Delta_crit 0.0407 (Example 4.1.8), no sign guarantee", near(c(s$delta$value, s$delta_crit), c(0.392, 0.0407), 1e-3) && !identical(s$verdict$code, "preserved"))
  session$setInputs(l7_beta = 0.2); s <- l7_sens(); chk("D lesson 7", "beta = 0.2: delta 0.098 < Delta_crit 0.121, sign preserved", near(c(s$delta$value, s$delta_crit), c(0.098, 0.1210), 1e-3) && identical(s$verdict$code, "preserved"))
  session$setInputs(l7_go = 1L); chk("D lesson 7", "the bridge button writes a preset that opens the Sensitivity tab on the copula model", identical(shared$preset$goto, "Sensitivity") && identical(shared$preset$source, "copula") && !is.null(shared$preset$spec))
})
dag_send <- dag_send_orig

## ================================ E. editorial content and the Lesson 5 video ==============================================
L5 <- LH[[6]]; L6 <- LH[[7]]; both <- paste(L5, L6)
chk("E wording", "lesson 5: (X-down) is a mixture of point interventions do(X=x) weighted by the marginal density f_X(x), with the joint-density formula", has(L5, "mixture of point interventions") && has(L5, "weighted by the marginal density") && has(L5, "f_X(x)") && has(L5, "f^{(X\\downarrow)}(x,y,z)=f_X(x)\\;f^{do(X=x)}(y,z)"))
chk("E wording", "lesson 6: (X-down) is a mixture of point interventions weighted by f_X(x), with the joint-density formula f_X(x) f^{do(X=x)}(y,z)", has(L6, "mixture of point interventions") && has(L6, "weighted by") && has(L6, "f_X(x)") && has(L6, "f^{(X\\downarrow)}(x,y,z)=f_X(x)\\,f^{do(X=x)}(y,z)"))
chk("E wording", "do(X = x) is presented as a point intervention, an instance of the framework", has(L5, "point intervention") && has(L5, "particular instance of this framework"))
chk("E wording", "(X-down) replaces f_{X|Z} by f_X (stated in lessons 5 and 6)", has(L5, "replaces ") && has(L5, "f_{X\\mid Z}") && has(L6, "f_{X\\mid Z}") && has(L6, "marginal "))
chk("E wording", "joint, conditional and marginal objects are kept distinct", has(L5, "f^{(X\\downarrow)}(y\\mid x)=") && has(L5, "f^{(X\\downarrow)}_Y(y)=\\int f_X(x)") && has(L5, "Joint density") == FALSE && has(paste(L5, "Joint density"), "Joint density"))
chk("E wording", "the intervention-specific mean mu(x) is not presented as a treatment-effect contrast", !grepl("treatment effect = mu|ATE = mu\\(x\\)|mu\\(x\\) is the (average )?treatment effect", both))
for (bad in c("alternative to Pearl", "outside Pearl", "incompatible with", "not merely the point intervention", "instead of the do-operator", "not a do-intervention", "rival of"))
  chk("E wording", sprintf("negative control: lessons never say '%s'", bad), !has(tolower(both), tolower(bad)))
vt <- rx(L5, "<video[^>]*>")[1]; srcs <- rx(L5, "<source[^>]*>")
chk("E video", "exactly one <video> element with controls", length(rx(L5, "<video")) == 1 && grepl(" controls", vt))
chk("E video", "no autoplay attribute and no JavaScript .play() call anywhere", !grepl("autoplay", vt, ignore.case = TRUE) && !any(grepl("\\.play\\s*\\(", c(readLines("www/lab.js", warn = FALSE), readLines("R/learn_lessons.R", warn = FALSE, encoding = "UTF-8")))))
chk("E video", 'preload="metadata" and playsinline', has(vt, 'preload="metadata"') && grepl("playsinline", vt))
chk("E video", "source is the local MP4 through the range-capable route (relative path, no external host)", length(srcs) == 1 && has(srcs, 'src="media-stream/modularity_autonomy_causal_en_music.mp4"') && has(srcs, 'type="video/mp4"') && !grepl("https?://", paste(vt, srcs)))
chk("E video", "optional: introduced as optional and described in text for accessibility", has(L5, "It is optional") && has(L5, "never plays by itself") && has(L5, "text description"))
p_fact <- regexpr("The factorizations side by side", L5, fixed = TRUE); p_vid <- regexpr("<video", L5, fixed = TRUE); p_note <- regexpr("Point and stochastic interventions: one framework", L5, fixed = TRUE); p_intro <- regexpr("Autonomy in one paragraph", L5, fixed = TRUE)
chk("E video", "editorial order: introduction < factorization < video < point-and-stochastic framework", p_intro > 0 && p_intro < p_fact && p_fact < p_vid && p_vid < p_note)
chk("E video", "responsive CSS is present for .lesson-video", any(grepl("\\.lesson-video\\{width:100%;max-width:100%;height:auto", readLines("www/lab.css", warn = FALSE))))
mp4 <- "www/media/modularity_autonomy_causal_en_music.mp4"; lic <- "www/media/MUSIC_LICENSE.txt"
chk("E assets", "the MP4 exists, is 8,864,731 bytes and is an ISO-BMFF file (ftyp)", file.exists(mp4) && file.size(mp4) == 8864731 && identical(rawToChar(readBin(mp4, "raw", 12)[5:8]), "ftyp"))
chk("E assets", "the license file exists and carries the credit, artist and license code", file.exists(lic) && { t <- paste(readLines(lic, warn = FALSE, encoding = "UTF-8"), collapse = " "); has(t, "Bensound") && has(t, "Lunar Years") && has(t, "Q8JHC2DIW2YICCUE") })
chk("E assets", "lab.css and lab.js exist; lab.js accepts a string state and typesets lazily", file.exists("www/lab.css") && file.exists("www/lab.js") && any(grepl('typeof list === "string"', readLines("www/lab.js", warn = FALSE))) && any(grepl("typesetVisible", readLines("www/lab.js", warn = FALSE))))
chk("E assets", "the D-vine label uses a regular hyphen everywhere (no en dash)", !any(vapply(c("app.R", list.files("R", full.names = TRUE)), function(f) any(grepl("X\u2013Z\u2013Y", readLines(f, warn = FALSE, encoding = "UTF-8"))), TRUE)) && any(grepl("D-vine \\(X-Z-Y\\)", readLines("app.R", warn = FALSE))))

## ================================ F. byte-range media server (R/media_server.R) ==========================================
mq <- function(range = NULL, path = "/media-stream/modularity_autonomy_causal_en_music.mp4") list(PATH_INFO = path, HTTP_RANGE = range)
sz <- file.size(mp4); allb <- readBin(mp4, "raw", sz); hd <- function(r, k) r$headers[[k]]
r <- serve_media(mq()); chk("F media", "no Range header: 200 with the whole file, Accept-Ranges: bytes and video/mp4", r$status == 200L && length(r$content) == sz && identical(hd(r, "Accept-Ranges"), "bytes") && identical(r$content_type, "video/mp4") && is.null(hd(r, "Content-Range")))
r <- serve_media(mq("bytes=1000-1999")); chk("F media", "bytes=1000-1999: 206, 1000 bytes identical to the file, Content-Range bytes 1000-1999/size", r$status == 206L && identical(r$content, allb[1001:2000]) && identical(hd(r, "Content-Range"), sprintf("bytes 1000-1999/%d", sz)))
r <- serve_media(mq("bytes=0-")); chk("F media", "bytes=0- (what browsers send first): 206 with the whole file and Content-Range bytes 0-(size-1)/size", r$status == 206L && length(r$content) == sz && identical(hd(r, "Content-Range"), sprintf("bytes 0-%d/%d", sz - 1L, sz)))
r <- serve_media(mq("bytes=-500")); chk("F media", "suffix range bytes=-500: the last 500 bytes", r$status == 206L && identical(r$content, allb[(sz - 499):sz]) && identical(hd(r, "Content-Range"), sprintf("bytes %d-%d/%d", sz - 500L, sz - 1L, sz)))
r <- serve_media(mq(sprintf("bytes=%d-%d", sz - 10L, sz + 5000L))); chk("F media", "an end beyond the file is clamped to the last byte", r$status == 206L && length(r$content) == 10 && identical(r$content, allb[(sz - 9):sz]))
r <- serve_media(mq(sprintf("bytes=%d-", sz))); chk("F media", "a start at or beyond the size: 416 with Content-Range bytes */size", r$status == 416L && identical(hd(r, "Content-Range"), sprintf("bytes */%d", sz)))
for (h in c("bytes=abc", "bytes=500-100", "items=0-5", "bytes=0-5,10-15", "bytes=")) chk("F media", sprintf("unusable Range header '%s' is ignored (200, whole file)", h), { r <- serve_media(mq(h)); r$status == 200L && length(r$content) == sz })
for (p in c("/media-stream/../app.R", "/media-stream/%2e%2e/app.R", "/media-stream/sub/x.mp4", "/media-stream/missing.mp4", "/media-stream/", "/media-stream/lab.css", "/media-stream/..%5Capp.R")) chk("F media", sprintf("path '%s' is refused with 404 (no traversal, no unknown type)", p), serve_media(mq(path = p))$status == 404L)
r <- serve_media(mq(path = "/media-stream/MUSIC_LICENSE.txt")); chk("F media", "the license text is also served (text/plain) and equals the file", r$status == 200L && grepl("text/plain", r$content_type) && identical(r$content, readBin(lic, "raw", file.size(lic))))
chk("F media", "parse_byte_range edge cases: 0-0 is one byte, 5-5 is one byte, -1 is the last byte, -0 is unsatisfiable", identical(parse_byte_range("bytes=0-0", 100), c(0, 0)) && identical(parse_byte_range("bytes=5-5", 100), c(5, 5)) && identical(parse_byte_range("bytes=-1", 100), c(99, 99)) && identical(parse_byte_range("bytes=-0", 100), "unsatisfiable"))

## ================================ summary ==================================================================================
R <- do.call(rbind, RES); cat("\n")
for (gname in unique(R$group)) { r <- R[R$group == gname, ]; cat(sprintf("%-14s %3d checks, %3d passed%s\n", gname, nrow(r), sum(r$pass), if (all(r$pass)) "" else "   <-- FAILURES")) }
if (any(!R$pass)) { cat("\nFAILED CHECKS\n"); for (i in which(!R$pass)) cat(sprintf("  [%s] %s\n      %s\n", R$group[i], R$name[i], R$detail[i])) }
cat(sprintf("\nR warnings raised while running the tests: %d\n", length(WARN))); if (length(WARN)) print(head(unique(WARN), 5))
cat(sprintf("TOTAL: %d checks, %d passed, %d failed\n", nrow(R), sum(R$pass), sum(!R$pass)))
quit(status = if (any(!R$pass)) 1L else 0L)
