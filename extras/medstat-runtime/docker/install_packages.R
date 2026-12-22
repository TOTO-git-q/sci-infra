# medstat suite container package install.
# rocker/r-ver ships with the Posit Package Manager binary repo preconfigured,
# so CRAN installs below are fast binary installs, not source compiles.

options(Ncpus = 4, timeout = 600)

core <- c(
  "adjustedCurves", "AER", "aod", "boot", "broom", "CalibrationCurves",
  "cardx", "clubSandwich", "cmprsk", "cobalt", "coin", "dcurves",
  "DescTools", "digest", "dosresmeta", "dplyr", "emmeans",
  "EValue", "eventglm", "finalfit", "flextable", "forestploter",
  "geepack", "ggplot2", "glmnet", "gsDesign", "gt", "gtable",
  "gtsummary", "Hmisc", "interactionR", "jsonlite", "lcmm", "lme4",
  "lmerTest", "lmtest", "MASS", "MatchIt", "mclust", "mediation",
  "MendelianRandomization", "meta", "metadat", "metafor", "metasens",
  "mice", "mitools", "mmrm", "moments", "msm", "naniar", "netmeta",
  "nlme", "nphRCT", "patchwork", "pmsampsize", "pmvalsampsize",
  "poLCA", "posterior", "prais", "presize", "pROC", "prodlim", "pwr",
  "regmedint", "remotes", "ResourceSelection", "riskRegression", "rms",
  "RVAideMemoire", "sandwich", "scales", "segmented", "survey",
  "survival", "survminer", "survRM2", "tableone", "tidycmprsk",
  "tidyLPA", "tidyselect", "TrialSize", "tsModel", "WeightIt", "yaml"
)

install.packages(core)

missing <- core[!vapply(core, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("core packages failed to install: ", paste(missing, collapse = ", "))
}

cat("layer-1 package install complete; core =", length(core), "packages\n")
