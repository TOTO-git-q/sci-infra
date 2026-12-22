# medstat suite container package install, layer 2:
# epiR (needs the GDAL/GEOS/PROJ system stack via its sf dependency) plus the
# best-effort tier. Kept in its own Docker layer so a failure here never
# invalidates the big layer-1 install.

options(Ncpus = 4, timeout = 600)

install.packages("epiR")
if (!requireNamespace("epiR", quietly = TRUE)) {
  stop("epiR failed to install")
}

# Best-effort tier: heavy or non-CRAN packages. Failure here must not fail the
# image build -- the engines that reference them have documented fallbacks.
best_effort <- function(label, expr) {
  ok <- tryCatch({ expr; requireNamespace(label, quietly = TRUE) },
                 error = function(e) FALSE)
  cat(sprintf("best-effort %s: %s\n", label, if (ok) "OK" else "SKIPPED"))
}

best_effort("rstan", install.packages("rstan"))
best_effort("TwoSampleMR", install.packages(
  "TwoSampleMR",
  repos = c("https://mrcieu.r-universe.dev", getOption("repos"))
))
best_effort("CMAverse", remotes::install_github(
  "BS1125/CMAverse", upgrade = "never", quiet = TRUE
))

# Phase 3 modules (time-dependent-exposure, target-trial, agreement,
# assoc-workflow extensions), added 2026-08-23.
for (pkg in c("AF", "graphPAF", "ipw", "TrialEmulation", "episensr", "GLMMadaptive", "geepack", "lme4", "irr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) best_effort(pkg, install.packages(pkg))
}

cat("layer-2 package install complete\n")
