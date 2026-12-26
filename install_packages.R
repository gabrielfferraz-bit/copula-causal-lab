# Installs the R packages that Copula Causal Lab needs. Run once:  Rscript install_packages.R   (add --with-optional for the engine cross-check packages)
required <- c("shiny", "bslib", "plotly", "DT")
optional <- c("pbivnorm", "copula", "VineCopula")   # only used by the engine's cross-check (run_validation); the application works without them
want <- if ("--with-optional" %in% commandArgs(trailingOnly = TRUE)) c(required, optional) else required
missing <- setdiff(want, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org") else message("All requested packages are already installed.")
for (p in want) message(sprintf("%-11s %s", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"))
