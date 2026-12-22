# The CRAN packages the medstat modules call, installed into your own R library. Safe to run again.
#   python scripts/setup.py r              everything below (119 packages and what they need, as Windows binaries)
#   python scripts/setup.py r irr pwr      only these
# Not on CRAN and left out: CMAverse, TwoSampleMR (two optional routes; those modules say so when they need them).
packages <- c(
  "adjustedCurves", "AER", "boot", "brant", "broom", "CalibrationCurves", "clinfun", "clubSandwich", "cmprsk",
  "cobalt", "coin", "data.table", "dcurves", "DescTools", "did", "digest", "dlnm", "dosresmeta", "dplyr",
  "emmeans", "epiR", "episensr", "etm", "EValue", "eventglm", "finalfit", "flexsurv", "flexsurvcure",
  "flextable", "forestploter", "frailtypack", "geepack", "ggplot2", "ggtext", "glmmTMB", "glmnet", "gnm",
  "gsDesign", "gt", "gtable", "gtsummary", "haven", "Hmisc", "icenReg", "interval", "irr", "jsonlite",
  "lattice", "lcmm", "lme4", "lmerTest", "lmtest", "lpSolve", "mada", "magick", "maraca", "markovMSM", "MASS",
  "MatchIt", "mclust", "mediation", "meta", "metafor", "metasens", "mgcv", "mice", "mitools", "mmrm", "msm",
  "mstate", "naniar", "netmeta", "nlme", "nnet", "nphRCT", "officer", "optparse", "ordinal", "patchwork",
  "pmsampsize", "pmvalsampsize", "png", "poLCA", "posterior", "prais", "presize", "pROC", "prodlim", "psych",
  "pwr", "quantreg", "regmedint", "relsurv", "ResourceSelection", "riskRegression", "rlang", "rms", "rstpm2",
  "RVAideMemoire", "sandwich", "scales", "SCCS", "segmented", "survey", "survival", "survminer", "survRM2",
  "tableone", "tidycmprsk", "tidyr", "tidyselect", "TOSTER", "TrialSize", "tsModel", "UpSetR", "vcd",
  "WeightIt", "WINS", "yaml"
)
asked <- commandArgs(trailingOnly = TRUE)
if (length(asked)) packages <- asked
# without this folder a non-interactive R refuses to install when Program Files is read-only
own <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1]
if (!is.na(own) && nzchar(own)) {
  dir.create(own, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(own, .libPaths()))
}
here <- function() rownames(installed.packages())
missing <- setdiff(packages, here())
cat("R", as.character(getRversion()), "-", length(packages) - length(missing), "already here,", length(missing), "to install into", .libPaths()[1], "\n")
if (length(missing)) install.packages(missing, lib = .libPaths()[1], repos = "https://cloud.r-project.org")
failed <- setdiff(packages, here())
if (length(failed)) {
  cat("NOT installed:", paste(failed, collapse = ", "), "\n")
  quit(status = 1)
}
cat("All", length(packages), "packages are installed.\n")
