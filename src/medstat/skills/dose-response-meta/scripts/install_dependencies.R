#!/usr/bin/env Rscript
# install_dependencies.R -- make sure the dose-response-meta engine can run.
#
# CRAN status (P2-dose-response-meta.md sec 0.2, verified 2026-08-14):
# dosresmeta 2.2.0 depends on mixmeta (NOT the older mvmeta many tutorials
# still reference) and is NOT archived. Do not add mvmeta to this list.

REQUIRED <- c(
  dosresmeta = "the two-stage/one-stage GL trend and RCS dose-response engine",
  mixmeta    = "dosresmeta's own hard dependency (random-effects meta-regression backend)",
  metafor    = "Egger/Begg/trim-and-fill publication-bias tests and the highest-vs-lowest pool",
  Hmisc      = "restricted cubic spline basis and knot placement (shared with rcs-analysis)",
  ggplot2    = "figures",
  yaml       = "--spec spec.yaml reading"
)
OPTIONAL <- c(
  jsonlite = "machine-readable results.json (falls back to a dput() text dump)",
  rms      = "cross-checking the RCS basis against an independent implementation",
  dplyr    = "convenience only; the engine does not require it directly"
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
