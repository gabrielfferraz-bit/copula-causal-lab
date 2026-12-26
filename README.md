# Copula Causal Lab

An interactive R Shiny application for learning to think causally and for exploring the copula-based intervention framework of the dissertation
*(observational versus interventional regimes, the stochastic intervention (X↓), sensitivity analysis under unmeasured confounding)*.
The interface is in English. The first section is a guided course (an introduction and seven lessons); the other seven sections are interactive tools.

## 🚀 Live Application

The Copula Causal Lab is available online. You can access the interactive application directly in your browser:

[**Launch Copula Causal Lab**](https://gabrielferraz-bit-copula-causal-lab.share.connect.posit.cloud)

Explore interactive lessons on causal inference, DAGs, copula dependence modeling, structural causal models, interventions, and sensitivity analysis under unmeasured confounding.

## Requirements
* R ≥ 4.3 (verified with R 4.3.3 on Ubuntu 24.04).
* Required packages (versions verified): `shiny` 1.8.0, `bslib` 0.6.1, `plotly` 4.10.4, `DT` 0.31 (htmltools 0.5.7 and jsonlite 1.8.8 come with them).
* Optional packages: `copula`, `VineCopula` (cross-check A7 of `run_validation()`, reported as skipped when absent) and `pbivnorm` (fast path). Not needed to run the app.
* A modern browser. Formulas are typeset by MathJax and fonts come from Google Fonts, both loaded from a CDN: offline, formulas stay as plain TeX and fonts fall back to system fonts. Everything else, including the video, is local.

Install the packages with `Rscript install_packages.R`, or on Debian/Ubuntu: `sudo apt-get install r-base-core r-cran-shiny r-cran-bslib r-cran-plotly r-cran-dt`.

## Run
From this folder:

    Rscript -e "shiny::runApp('.', port = 8080)"        # then open http://127.0.0.1:8080
    # or, inside R:  shiny::runApp()

## The eight sections
1. **Start here: learning to think causally** (*Learn*): introduction + Lessons 1-7: seeing vs doing, Bayesian networks, the adjustment formula (Primer's drug example), the backdoor criterion, modularity and autonomy of mechanisms (with the optional animation), from the adjustment formula to the dissertation ((X↓) as a mixture of point interventions, copula representation), and the bridge to sensitivity analysis. 14 quizzes.
2. **Graphs**: DAG kinds, factorization, optional latent confounder.
3. **Copulas**: families, parameters, pairs, densities, joint / marginal / conditional / cumulative views.
4. **Structural model**: structural equations Z → X → Y (no `eval`; validated builders).
5. **Regimes**: observational f vs intervention (X↓), conditional distributions given X = x.
6. **Means**: μ(x), μ_obs(x), bias, ATE(x1, x2).
7. **Sensitivity**: δ(x), M(x), B(x), Δ_crit, gauge, interval plot, and the bounded-support card driven by y_min / y_max.
8. **Examples**: reference models and presets that load a model into the analysis tabs.

The header selector chooses the model used by Regimes, Means and Sensitivity: *Structural equations*, *Copula for (X,Z) + structural Y*, or *D-vine (X-Z-Y)*.

## Lesson 5 video
`www/media/modularity_autonomy_causal_en_music.mp4` (local, H.264/AAC, 1920x1080, 68.9 s) sits between the factorization card and the point/stochastic-intervention note.
Standard controls, `preload="metadata"`, `playsinline`, never autoplays, text description provided. The license text is `www/media/MUSIC_LICENSE.txt`; the credit line is shown under the video.
Shiny's static file server ignores HTTP Range requests, which makes a `<video>` unseekable, so the page requests `/media-stream/<file>`, answered by `R/media_server.R` (RFC 7233: 206 / 416) from the same file in `www/media/`.

## Tests
    LC_ALL=C.UTF-8 Rscript tests/test_learning.R            # lessons, DAG states, numerical identities, wording, video markup, media server
    LC_ALL=C.UTF-8 Rscript tests/test_app_integration.R     # entry point, module contracts, UI, engine validation, real HTTP start-up and Range checks
Browser tests (Node ≥ 18, `playwright` with Chromium; start the app first, then):

    APP_URL=http://127.0.0.1:7471/ PHASES=core,responsive node tests/browser/browser_test.js
    APP_URL=http://127.0.0.1:7471/ node tests/browser/labs_targeted.js     # real slider drags / typing: Means x1,x2, Regimes x, Sensitivity y_min,y_max

Verified at delivery (2026-12-18, this code): learning 235/235; integration 65/65; Chromium core 52/52 (all 8 sections, 8 lesson panes, quizzes, video playback and seeking to 31 s and 66 s);
responsive at 1024 and 390 px 7/7; targeted controls 30/30. Not re-run on the final code: the generic control sweep (`PHASES=labs`) of `browser_test.js`, whose slider handling was corrected after its last run;
the controls that exposed the corrected defects were re-verified with `labs_targeted.js`.

## Layout
    app.R                      entry point (page, shared state, model selection, navigation)
    R/                         load_order.R (APP_FILES), engine (utils, distributions, copula_functions, structural_models, causal_interventions, sensitivity_analysis,
                               visualizations, pickers, explanations, validation, dag_utils, learn_engine), learning layer (learn_states/helpers/lessons, mod_learn),
                               modules (mod_copula/sem/regimes/means/sensitivity/examples/dag), media_server.R
    www/                       lab.css, lab.js, media/ (video + MUSIC_LICENSE.txt), vendor/strftime/ (see its README.txt)
    tests/                     test_learning.R, test_app_integration.R, browser/ (Playwright)
    _disable_autoload.R        stops Shiny from auto-sourcing R/ (the load order is explicit in R/load_order.R)

## Notes
* Mathematical content follows the dissertation: `do(X = x)` is a point intervention; (X↓) replaces f_{X|Z} by f_X and, under absolute continuity, is a mixture of the point interventions weighted by f_X(x).
  An intervention-specific mean is not a treatment-effect contrast. Sources are cited in the lessons.
* The `www/vendor/strftime` copy only avoids a console 404 on distro builds of Shiny whose file name differs; the app uses numeric sliders only.
