#!/usr/bin/env Rscript
# install_dependencies.R -- make sure the survey-design engine can run.
#
# Split into required and optional on purpose: the audit must not fail
# because an optional convenience package is missing, and the user should be
# told which capability they lose rather than getting a cryptic error later.

REQUIRED <- c(
  survey    = "svydesign()/audit_design() -- the whole point of this skill"
)
OPTIONAL <- c(
  mitools   = "multiply-imputed designs (--mi-object, svyimputationList)",
  jsonlite  = "machine-readable *_design_audit.json (falls back to skipping the file)"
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
