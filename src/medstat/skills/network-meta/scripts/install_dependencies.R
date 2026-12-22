#!/usr/bin/env Rscript
# install_dependencies.R -- make sure the network-meta engine can run.
#
# Environment verified 2026-08-14 (P2-network-meta.md sec 0.3): R 4.6.0,
# netmeta 3.6-1, meta 8.5.0 (netmeta's Depends -- pairwise() lives in meta,
# NOT netmeta; do not list it as a netmeta export in any docs written here).
# Bayesian NMA (gemtc/rjags) is out of scope for this module: JAGS is a
# system-level executable this environment does not have and is not in the
# "missing R package -> install from CRAN" authorization envelope. Do not add
# rjags/gemtc/BUGSnet/multinma to this list.

REQUIRED <- c(
  netmeta      = "the frequentist network meta-analysis engine (graph-theoretical, Rucker 2012)",
  meta         = "netmeta's own Depends; pairwise() (arm-level to contrast-level) and metagen()/metabias() live here",
  metafor      = "netmeta's own Imports (indirect dependency)",
  ggplot2      = "figures (network_estimates model-comparison forest via _shared/scripts/forest.R)",
  forestploter = "_shared/scripts/forest.R's renderer",
  gtable       = "_shared/scripts/forest.R's renderer dependency",
  yaml         = "--spec spec.yaml reading"
)
OPTIONAL <- c(
  jsonlite  = "machine-readable results.json (falls back to a dput() text dump)",
  netmetabin = "Mantel-Haenszel sparse-data fallback engine (--engine netmetabin); usually ships alongside netmeta"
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

to_install <- setdiff(c(miss_req, miss_opt), "netmetabin")  # netmetabin ships inside the netmeta source tarball's namespace on most CRAN builds; do not try to install it as a separate package name if missing -- flag only.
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

if (!requireNamespace("netmeta", quietly = TRUE) || !exists("netmetabin", where = asNamespace("netmeta"))) {
  cat("[--] netmetabin() not found inside the installed netmeta package.\n")
  cat("     --engine netmetabin (sparse-data Mantel-Haenszel fallback, MS_SPARSE_NETWORK) will be unavailable.\n")
} else {
  cat("[ok] netmetabin() available inside netmeta\n")
}

cat("\nVersions:\n")
for (p in c(names(REQUIRED), names(OPTIONAL))) {
  v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) "MISSING")
  cat(sprintf("  %-12s %s\n", p, v))
}
cat(sprintf("\n%s\n", R.version.string))
cat("\nBayesian NMA (gemtc/rjags/BUGSnet/multinma) is intentionally out of scope\n")
cat("for this module -- JAGS is a system-level executable, not a CRAN package,\n")
cat("and this module's spec (P2-network-meta.md sec 0.2) rules it out. See\n")
cat("SKILL.md 'Known limitations'.\n")
