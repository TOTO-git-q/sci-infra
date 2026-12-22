#!/usr/bin/env Rscript
# install_dependencies.R -- make sure the its-analysis engine can run.
#
# CRAN status (P2-its-analysis.md sec 0.3, verified 2026-08-14, R 4.6.0):
# orcutt is NOT available for this R version ("package 'orcutt' is not
# available for this version of R") and is deliberately NOT listed below --
# Cochrane-Orcutt differs from Prais-Winsten only in how the first
# observation is handled (the module's own hand verification: a 0.039
# difference in the level-change estimate on its worked example), so it is
# not worth an unavailable dependency; if a user specifically wants
# Cochrane-Orcutt, hand-write the 8-line transform documented in
# references/qc-guardrails.md rather than depending on this package.

REQUIRED <- c(
  sandwich = "Newey-West HAC robust variance (the module's default standard-error route)",
  lmtest   = "Durbin-Watson and Breusch-Godfrey autocorrelation diagnostics",
  nlme     = "GLS-AR(1) sensitivity route (gls() + corAR1())",
  MASS     = "negative-binomial sensitivity fit (glm.nb) on the count/rate branch",
  prais    = "Prais-Winsten sensitivity route (hard dependency: pcse)",
  tsModel  = "harmonic() Fourier seasonality terms (Gasparrini's own package)",
  AER      = "dispersiontest() overdispersion test",
  ggplot2  = "the counterfactual figure",
  yaml     = "--spec spec.yaml reading"
)
OPTIONAL <- c(
  jsonlite = "machine-readable results.json (falls back to a dput() text dump)",
  car      = "durbinWatsonTest()'s bootstrap P value (cross-check only, not used by default)"
)

repos <- getOption("repos")
if (is.null(repos[["CRAN"]]) || repos[["CRAN"]] == "@CRAN@") {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}

installed <- rownames(utils::installed.packages())
report <- function(pkgs, label) {
  miss <- setdiff(names(pkgs), installed)
  if (!length(miss)) { cat(sprintf("[ok] all %s packages present\n", label)); return(character(0)) }
  cat(sprintf("[--] missing %s packages:\n", label))
  for (m in miss) cat(sprintf("     %-12s %s\n", m, pkgs[[m]]))
  miss
}

miss_req <- report(REQUIRED, "required")
miss_opt <- report(OPTIONAL, "optional")

to_install <- c(miss_req, miss_opt)
if (length(to_install)) {
  cat(sprintf("\nInstalling: %s\n", paste(to_install, collapse = ", ")))
  utils::install.packages(to_install)
  still <- setdiff(to_install, rownames(utils::installed.packages()))
  if (length(intersect(still, names(REQUIRED)))) {
    stop(sprintf("MS_MISSING_PACKAGE: could not install required package(s): %s",
                 paste(intersect(still, names(REQUIRED)), collapse = ", ")))
  }
  if (length(still)) {
    cat(sprintf("\n[--] optional package(s) still missing: %s\n", paste(still, collapse = ", ")))
    cat("     The engine will run; the capabilities listed above are unavailable.\n")
  }
}

cat("\nVersions:\n")
for (p in c(names(REQUIRED), names(OPTIONAL))) {
  v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) "MISSING")
  cat(sprintf("  %-12s %s\n", p, v))
}
cat(sprintf("\n%s\n", R.version.string))
