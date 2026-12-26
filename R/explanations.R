# explanations.R -- text shown in the interface (intuitive / technical) and the source map

EXPL <- list(
  overview_intro = "This laboratory lets you build a causal model, change how the treatment X and the unobserved confounder Z depend on each other, and watch what a controlled-assignment intervention would change. Everything is computed from the objects in the two dissertations: copulas describe dependence, the do-type regime removes the arrow Z \u2192 X, and the sensitivity module asks how wrong the observational mean can be when Z is never observed.",
  regimes_intuitive = "In the observational world Z pushes X around: people with large Z tend to receive large X. The intervention assigns X as if it were drawn independently of Z, while every other mechanism keeps working as before. What changes is only the dependence between X and Z; what stays fixed is the distribution of Z, the distribution of X, and how Y reacts to (X, Z).",
  regimes_technical = "\\(f(x,y,z)=f(y\\mid x,z)f(x\\mid z)f(z)\\) is replaced by \\(f^{X\\downarrow}(x,y,z)=f(y\\mid x,z)f_X(x)f_Z(z)=f(x,y,z)/c_{XZ}(F_X(x),F_Z(z))\\) on \\(\\{c_{XZ}>0\\}\\) (Justus, Thm 5.2.1; Ferraz, Thm 3.2.1). The marginal laws of X and Z and the kernel \\(f(y\\mid x,z)\\) are invariant. This is controlled assignment preserving \\(F_X\\): under absolute continuity it is a mixture of the point interventions \\(do(X=x)\\) weighted by \\(f_X(x)\\).",
  sens_intuitive = "The unknown dependence between X and Z is summarised by one number, \u03b4(x): how far the distribution of Z among units with X = x is from the overall distribution of Z. The bias of the observational mean can never exceed M(x)\u00b7\u03b4(x), where M(x) is the largest size of the conditional outcome mean. If \u03b4 is smaller than the critical threshold, the observational and interventional means must have the same sign. Larger \u03b4 makes a reversal possible, not certain.",
  sens_technical = "\\(h_x(z)=c_{XZ}(F_X(x),F_Z(z))-1,\\ \\delta(x)=E|h_x(Z)|\\in[0,2],\\ M(x)=\\operatorname{ess\\,sup}_z|m(x,z)|,\\ B(x)=\\mu_{obs}(x)-\\mu(x)=E[m(x,Z)h_x(Z)],\\ |B(x)|\\le M(x)\\delta(x)\\) (H\u00f6lder, \\(L^1\\)\u2013\\(L^\\infty\\); Thm 4.1.1). With \\(\\Delta_{crit}(x)=|\\mu_{obs}(x)|/M(x)\\in(0,1]\\): \\(\\delta<\\Delta_{crit}\\Rightarrow\\operatorname{sign}\\mu=\\operatorname{sign}\\mu_{obs}\\) (Cor. 4.1.1); a sign reversal requires \\(\\delta>\\Delta_{crit}\\) (Thm 4.1.2).",
  cornfield = "The reasoning mirrors Cornfield et al. (1959): instead of asking whether confounding exists, ask how strong it would have to be to explain the association away.")

# Where each implemented formula comes from
SOURCE_MAP <- data.frame(
  Quantity = c("Observational and interventional regimes", "Copula representation of the intervention", "Interventional CDF via copulas",
    "Pair-copula (D-vine) decomposition X\u2013Z\u2013Y", "Interventional and observational means; confounding bias", "FGM trivariate example (alpha, beta, eta)",
    "Gaussian trivariate example", "Copula-ratio deviation h_x and index delta(x)", "delta(x) = 2 TV distance; delta <= 2", "Bound M(x)",
    "B(x) = E[m h_x]", "Sensitivity inequality |B| <= M delta", "Critical threshold Delta_crit", "Sign preservation / necessary condition for reversal",
    "Support-based bound and worst-case interval", "FGM running example and benchmarks", "Observationally equivalent family", "Example with no finite M", "Illustrative values at x = 0.01"),
  Ferraz = c("Def. 1.4.1 (p. 27)", "Thm 3.2.1 (p. 35)", "Cor. 3.3.1 (p. 37) \u2014 original", "Prop. 2.3.2 (p. 32); Eq. (2.2)", "Def. 3.3.1, Prop. 3.3.1, Def. 3.3.2 (pp. 43\u201346)",
    "Ex. 3.3.1, 3.3.3, 3.3.5 (pp. 39\u201346)", "Ex. 3.3.2, 3.3.4, 3.3.6 (pp. 41\u201348)", "Def. 4.1.1, Rem. 4.1.1 (p. 58)", "Def. 4.1.2, Prop. 4.1.2 (p. 59)", "Def. 4.1.3 (p. 60)",
    "Prop. 4.1.3, Eq. (4.13) (p. 60)", "Thm 4.1.1 (p. 61)", "Def. 4.1.4, Prop. 4.1.4 (p. 63)", "Thm 4.1.2, Cor. 4.1.1 (pp. 63\u201365)", "Rem. 4.1.2 (p. 60); Rem. 4.1.3 (p. 68)",
    "Ex. 4.1.1 (p. 53); Ex. 4.1.7, 4.1.9", "Ex. 4.1.2 (p. 54)", "Ex. 4.1.6(b) (p. 60)", "Ex. 4.1.8 (p. 66); Ex. 4.1.10 (p. 68)"),
  Justus = c("Ch. 5 (setup)", "Thm 5.2.1 \u2014 original", "\u2014", "Ch. 4 / Cor. 5.2.1 (D-vine forms)", "\u2014", "Ex. 5.2.1 (different vine order)", "\u2014",
    "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014"),
  Module = c("Regimes", "Regimes", "Regimes", "Copulas (D-vine)", "Means", "Examples", "Examples", "Sensitivity", "Sensitivity", "Sensitivity", "Sensitivity",
    "Sensitivity", "Sensitivity", "Sensitivity", "Sensitivity", "Examples; Sensitivity", "Examples", "Examples", "Examples"),
  stringsAsFactors = FALSE)

# Feedback recorded at the defense (automatic transcript of the recording), and how the app responds
STERN_MAP <- data.frame(
  Comment = c("Provide more worked examples that people can try (suggested as a path towards the doctorate).",
              "A small piece of software to explore the framework hands-on.",
              "Develop the Simpson's-paradox example in the framework (idea raised by Prof. Esteves and endorsed by Prof. Stern).",
              "Read the sensitivity argument in the spirit of Cornfield (1959): how strong must the confounding be?",
              "The single bound M is rigid and conservative; more flexible conditions would be welcome."),
  Response = c("Examples tab: six guided configurations with the dissertation's closed forms next to the numerical results.",
               "This application.",
               "Slope-reversal indicator in the Means tab (continuous Simpson-type reversal of d\u03bc_obs/dx versus d\u03bc/dx) and the Simpson/Berkson DAGs in the Graphs tab.",
               "Sensitivity tab: the gauge compares the actual \u03b4(x) with the critical threshold \u0394_crit(x).",
               "The tightness ratio |B|/(M\u03b4) is displayed; no new bound is introduced because none is established in the dissertations."),
  stringsAsFactors = FALSE)
