#!/usr/bin/env Rscript
# run_mediation.R -- one-command counterfactual mediation analysis: total /
# natural direct / natural indirect / controlled direct effects, a guarded
# proportion mediated, the exposure-mediator and mediator-outcome path
# estimates AGReMA asks for, an interaction-term sensitivity pair, E-values,
# a causal diagram, a CM-01..CM-16 guardrail report, an AGReMA self-check,
# and Methods / Results / Limitations drafts with the numbers already in.
#
# Usage (direct CLI):
#   Rscript run_mediation.R --data d.csv --exposure bmi --a0 23.8 --a1 30.4 \
#     --mediator crp --outcome mortstat --ytype cox --time permth_exm \
#     --covars age,sex,race --outdir out/
#
# Usage (spec.yaml, shared with assoc-workflow / rcs-analysis):
#   Rscript run_mediation.R --spec spec.yaml --a0 23.8 --a1 30.4
#
# Run with --help for the full option list.
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "spec.R"))
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "render_docx.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "var_typing.R"))
  source(file.path(here, "mediation_core.R"))
  source(file.path(here, "mediation_qc.R"))
  source(file.path(here, "mediation_report.R"))
  library(survival)
}))

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "="); i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- argv[i + 1]; i <- i + 2
    } else { out[[key]] <- "TRUE"; i <- i + 1 }
  }
  out
}

parse_kv_list <- function(s, pair_sep = ";", kv_sep = "=") {
  if (is.null(s) || !nzchar(s)) return(NULL)
  parts <- trimws(strsplit(s, pair_sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return(NULL)
  keys <- character(length(parts)); vals <- character(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[i]; j <- regexpr(kv_sep, p, fixed = TRUE)
    if (j < 0) stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' as key%svalue.", p, kv_sep), call. = FALSE)
    keys[i] <- trimws(substr(p, 1, j - 1)); vals[i] <- trimws(substr(p, j + 1, nchar(p)))
  }
  stats::setNames(vals, keys)
}

USAGE <- "
Counterfactual mediation analysis (medstat / causal-mediation skill)

Required (or supply --spec instead)
  --data PATH             CSV (or .rds) with one row per participant
  --exposure NAME         exposure variable
  --mediator a,b,c        one or more candidate mediators (each analysed on its own;
                          a joint model is added automatically when more than one)
  --outcome NAME          outcome column
  --ytype TYPE            logistic | linear | cox | poisson | negbin | loglinear |
                          aft-exponential | aft-weibull

Time-to-event outcomes
  --time NAME             follow-up time column (required for cox/aft-*)
  --event NAME            0/1 event indicator (defaults to --outcome when omitted)

Exposure contrast (REQUIRED when the exposure is continuous)
  --a0 VALUE --a1 VALUE   the two exposure levels being contrasted (effects are a1 vs a0)
  --contrast-desc TEXT    human wording for the contrast, e.g. 'IQR, Q3 vs Q1'

Adjustment
  --covars a,b,c          covariates entering BOTH the mediator and outcome models
  --model1 / --model2 / --model3 a,b,c
                          progressive adjustment tiers; when given, the analysis is
                          repeated per tier and the last declared tier is primary

Modelling choices
  --engine ENGINE         regmedint (default) | cmaverse | mediation
  --em-interaction true|false   exposure x mediator term in the outcome model (default true)
  --m-cde median|mean|VALUE     mediator level the controlled direct effect fixes (default median)
  --mreg linear|logistic  mediator model (inferred from the mediator column when omitted)
  --report-pair tnie_pnde|pnie_tnde   which direct/indirect pair is primary (default tnie_pnde)
  --four-way true|false   add the four-way decomposition (default false)
  --inference delta|bootstrap   default delta (closed form); bootstrap is the slow route
  --nboot N               bootstrap resamples (default 1000)
  --sims N                simulations for --engine mediation (default 1000)
  --boot true|false       --engine mediation: true = nonparametric bootstrap,
                          false (default) = quasi-Bayesian Monte Carlo
  --boot-ci-type perc|bca

Stratified analysis
  --stratify-by NAME      run the whole decomposition separately within each level
  --min-stratum-n N       refuse to fit a stratum below this N (default 100)

Complex survey design (see the SKILL for why this is restrictive)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false       PSU nested in strata (default true)
  --unweighted-primary    keep the unweighted analysis as primary and add a weighted comparison

Rare-outcome handling
  --force-rare            keep the closed-form estimator even when the outcome is common
                          (the override is recorded in provenance/)

Sensitivity
  --evalue true|false             E-values for total/direct/indirect effects (default true)
  --outcome-rare true|false       required with --evalue for an odds ratio or hazard ratio
  --mediational-evalue true|false mediational E-value for mediator-outcome confounding
  --legacy-baron-kenny true|false traditional causal-steps + bootstrap product test
  --multiplicity TEXT             your stated position on multiplicity across mediators

Reporting
  --design cross-sectional|cohort|case-control   default cross-sectional
  --agrema short|full     AGReMA self-check form (default short)
  --var-labels 'a=Label a;b=Label b'   reader-facing names (--labels is an alias)
  --labels-file PATH      CSV with columns 'variable,label'
  --docx true|false       also write the main table as .docx (default false)
  --pm-in-main-table true|false   also write a combined table with the proportion
                          mediated folded in as its own row alongside the total/
                          direct/indirect effects (default false; Table 1 and
                          Table 2 are written either way and are unaffected)

Output
  --outdir PATH           output directory (default ./mediation_output)
  --prefix TEXT           filename prefix (default 'mediation')
  --lang en|cn|both       drafted language (default en)
  --alpha A               significance level (default 0.05)
  --seed N                random seed (default 20250814)
  --force                 produce the drafts even if a blocking guardrail triggered
  --spec PATH             read the shared spec.yaml; any flag given here overrides it
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force","force-rare","unweighted-primary")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --a0 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --a1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --agrema VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --boot true|false  Explicit value; a bare switch means true.\n  --boot-ci-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --contrast-desc VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --docx true|false  Explicit value; a bare switch means true.\n  --em-interaction true|false  Explicit value; a bare switch means true.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --evalue true|false  Explicit value; a bare switch means true.\n  --event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --force-rare true|false  Explicit value; a bare switch means true.\n  --four-way true|false  Explicit value; a bare switch means true.\n  --inference VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --legacy-baron-kenny true|false  Explicit value; a bare switch means true.\n  --m-cde VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mediational-evalue true|false  Explicit value; a bare switch means true.\n  --mediator VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --min-stratum-n VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model3 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mreg VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --multiplicity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nboot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-rare true|false  Explicit value; a bare switch means true.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pm-in-main-table true|false  Explicit value; a bare switch means true.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --report-pair VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sims VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --stratify-by VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --unweighted-primary true|false  Explicit value; a bare switch means true.\n  --var-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ytype VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

# ---- spec.yaml -> flags -----------------------------------------------------
# P1 sec 9.4: the shared spec.R schema is reused as far as it goes, and the
# translation lives HERE rather than in _shared (spec_to_args() only knows
# 'rcs' and 'assoc'). Fields the shared schema cannot express -- the exposure
# contrast a0/a1, the engine, the interaction switch, the mediator model --
# have to be supplied as CLI flags alongside --spec; a CLI flag always wins,
# so `--spec s.yaml --a0 23.8 --a1 30.4` is a complete run.
.spec_to_args_mediation <- function(spec, data_path) {
  args <- c("--data", data_path,
            "--exposure", spec[["exposure"]][["var"]],
            "--outcome", spec[["outcome"]][["var"]])
  ytype <- spec[["outcome"]][["type"]]
  args <- c(args, "--ytype", ytype)
  if (identical(ytype, "cox")) {
    args <- c(args, "--time", spec[["outcome"]][["time"]])
    if (!is.null(spec[["outcome"]][["event"]])) args <- c(args, "--event", spec[["outcome"]][["event"]])
  }
  med <- spec[["mediators"]]
  if (!is.null(med) && length(med)) args <- c(args, "--mediator", paste(med, collapse = ","))
  models <- spec[["models"]]
  if (!is.null(models) && length(models)) {
    for (k in intersect(c("model1", "model2", "model3"), names(models))) {
      cv <- .ms_spec_model_covars(models[[k]])
      if (length(cv) && any(nzchar(cv))) args <- c(args, paste0("--", k), paste(cv, collapse = ","))
    }
  }
  sv <- spec[["survey"]]
  if (!is.null(sv)) {
    if (!is.null(sv[["weights"]])) args <- c(args, "--weights", sv[["weights"]])
    if (!is.null(sv[["strata"]]))  args <- c(args, "--svy-strata", sv[["strata"]])
    if (!is.null(sv[["psu"]]))     args <- c(args, "--svy-psu", sv[["psu"]])
    if (!is.null(sv[["nest"]]))    args <- c(args, "--nest", tolower(as.character(sv[["nest"]])))
  }
  out <- spec[["output"]]
  if (!is.null(out)) {
    if (!is.null(out[["outdir"]])) args <- c(args, "--outdir", out[["outdir"]])
    if (!is.null(out[["prefix"]])) args <- c(args, "--prefix", out[["prefix"]])
    if (!is.null(out[["lang"]]))   args <- c(args, "--lang", out[["lang"]])
    if (!is.null(out[["seed"]]))   args <- c(args, "--seed", as.character(out[["seed"]]))
  }
  args
}

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec <- read_spec(opt_cli[["spec"]])
  validate_spec(spec)
  dp <- spec[["data"]]
  sd <- attr(spec, "spec_dir")
  if (!is.null(sd) && !grepl("^([A-Za-z]:)?[/\\\\]", dp)) dp <- file.path(sd, dp)
  opt_spec <- parse_args(.spec_to_args_mediation(spec, dp))
  opt <- utils::modifyList(opt_spec, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

need <- c("data", "exposure", "mediator", "outcome", "ytype")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
bool_opt <- function(k, default) {
  if (is.null(opt[[k]])) return(default)
  tolower(opt[[k]]) %in% c("true", "1", "yes")
}

msg <- function(...) cat(sprintf(...), "\n", sep = "")

outdir <- opt[["outdir"]] %||% "mediation_output"
for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}
prefix <- opt[["prefix"]] %||% "mediation"
ms_run_start(outdir, prefix, module = "causal-mediation")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"causal-mediation",outdir,prefix)
alpha  <- num_opt("alpha", 0.05)
seed   <- as.integer(num_opt("seed", 20250814))
set.seed(seed)
lang   <- opt[["lang"]] %||% "en"
force  <- .ms_cli_bool(opt[["force"]])

# ---- outcome-model vocabulary ----------------------------------------------
.YTYPE_MAP <- c(logistic = "logistic", linear = "linear", cox = "survCox",
                poisson = "poisson", negbin = "negbin", loglinear = "loglinear",
                `aft-exponential` = "survAFT_exp", `aft-weibull` = "survAFT_weibull")
ytype <- tolower(opt[["ytype"]])
if (!ytype %in% names(.YTYPE_MAP)) {
  stop(sprintf("MS_INVALID_PARAMETER: --ytype '%s' is not supported. Choose one of: %s.",
               ytype, paste(names(.YTYPE_MAP), collapse = ", ")), call. = FALSE)
}
yreg <- unname(.YTYPE_MAP[[ytype]])
is_surv <- yreg %in% c("survCox", "survAFT_exp", "survAFT_weibull")

exposure <- opt[["exposure"]]
outcome_var <- opt[["outcome"]]
mediators <- csv_list(opt[["mediator"]])
if (!length(mediators)) stop("MS_INVALID_PARAMETER: --mediator needs at least one column name.", call. = FALSE)
time_var <- opt[["time"]]
event_var <- opt[["event"]]
if (is_surv) {
  if (is.null(time_var)) stop(sprintf("MS_INVALID_PARAMETER: --ytype %s requires --time.", ytype), call. = FALSE)
  if (is.null(event_var)) event_var <- outcome_var
}
# B7 fix (defect: --legacy-baron-kenny fed survival outcomes to lm() on the
# follow-up time ignoring censoring, and poisson/negbin/loglinear outcomes to a
# binomial glm): refuse anything but a linear/logistic outcome, before fitting.
if (bool_opt("legacy-baron-kenny", FALSE) && (is_surv || !yreg %in% c("linear", "logistic"))) {
  stop(sprintf(paste0("MS_INVALID_PARAMETER: legacy Baron-Kenny is only defined here for linear/logistic outcomes ",
                      "(got --ytype %s). Drop --legacy-baron-kenny; the counterfactual decomposition is the ",
                      "analysis for this outcome type."), ytype), call. = FALSE)
}

# ---- data -------------------------------------------------------------------
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

# ---- labels -----------------------------------------------------------------
lab_flag <- opt[["var-labels"]] %||% opt[["labels"]]
if (!is.null(lab_flag) && !is.null(opt[["labels-file"]])) {
  stop("MS_INVALID_PARAMETER: pass either --var-labels/--labels or --labels-file, not both.", call. = FALSE)
}
var_labels <- NULL
if (!is.null(lab_flag)) {
  var_labels <- parse_kv_list(lab_flag)
} else if (!is.null(opt[["labels-file"]])) {
  if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
  lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) {
    stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
  }
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}
L <- function(v) apply_var_labels(v, var_labels)

# ---- model tiers ------------------------------------------------------------
tiers <- list()
for (k in c("model1", "model2", "model3")) if (!is.null(opt[[k]])) tiers[[k]] <- csv_list(opt[[k]])
covars_flat <- csv_list(opt[["covars"]])
if (!length(tiers)) tiers <- list(primary = covars_flat)
primary_tier <- names(tiers)[length(tiers)]
covars <- tiers[[primary_tier]]

# ---- survey / weights -------------------------------------------------------
weights_var <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
svy_nest <- bool_opt("nest", TRUE)
engine <- tolower(opt[["engine"]] %||% "regmedint")
if (!engine %in% c("regmedint", "cmaverse", "mediation")) {
  stop("MS_INVALID_PARAMETER: --engine must be regmedint, cmaverse or mediation.", call. = FALSE)
}
if (engine == "mediation" && is_surv) {
  stop(paste0("MS_MEDIATION_ENGINE_MISMATCH: --engine mediation does not cover time-to-event outcomes in this ",
              "module (its decomposition is defined on the difference scale for a regression outcome). Use the ",
              "default engine for a survival outcome, or model a binary event indicator instead."), call. = FALSE)
}
unweighted_primary <- .ms_cli_bool(opt[["unweighted-primary"]])

# P1 sec 5.1 / MUST 10: neither closed-form package has any weight entry
# point at all, so a declared weight cannot be honoured silently and must not
# be silently dropped either. Two routes are genuinely available and both are
# offered by name.
if (!is.null(weights_var) && engine != "mediation" && !unweighted_primary) {
  stop(paste0("MS_MEDIATION_NO_WEIGHTS_SUPPORT: sampling weights were declared, but neither closed-form ",
              "implementation accepts weights in any form -- there is no weights argument to pass them to, ",
              "and a survey design object cannot be handed to either one. Refusing to drop the weights ",
              "silently. Choose one of:\n",
              "  (a) --engine mediation  : weighted mediator and outcome regressions (a survey-weighted ",
              "regression when strata and PSU are also given, otherwise mean-1 normalised frequency ",
              "weights). The marginalisation step is still unweighted, and the Methods draft says so.\n",
              "  (b) --unweighted-primary: the unweighted analysis stays primary, a weighted comparison is ",
              "produced alongside it, and the difference is reported.\n",
              "Both routes write weighted and unweighted results side by side."), call. = FALSE)
}
weights_route <- if (is.null(weights_var)) NA_character_ else if (engine == "mediation") "mediation" else "unweighted-primary"
# WP-D3: the nonparametric bootstrap of --engine mediation resamples ROWS. Under a
# declared stratified/clustered design that ignores the PSU structure (Rao & Wu,
# JASA 1988 require resampling PSUs within strata), and mediation::mediate()
# cannot refit a survey-weighted model on resampled rows anyway (it died with a
# raw R error). Refuse by name instead of running a resampling that would not
# respect the design.
if (!is.null(weights_var) && engine == "mediation" && bool_opt("boot", FALSE) &&
    !is.null(svy_strata) && !is.null(svy_psu)) {
  stop(paste0("MS_INVALID_PARAMETER: --boot true resamples individual rows, which does not respect the declared ",
              "survey design (strata and PSUs would have to be resampled as clusters), and a survey-weighted model ",
              "cannot be refitted on resampled rows. Use the default quasi-Bayesian simulation (--boot false), ",
              "whose intervals come from the design-based covariance of the weighted regressions."), call. = FALSE)
}

# ---- complete-case set ------------------------------------------------------
msg("[1/10] building the analysis set")
needed <- unique(c(exposure, mediators, outcome_var, time_var, event_var,
                   unlist(tiers, use.names = FALSE), weights_var, svy_strata, svy_psu,
                   opt[["stratify-by"]]))
needed <- needed[!is.null(needed) & !is.na(needed) & nzchar(needed)]
prep <- prep_mediation_data(dat, needed)
d0 <- prep$data
msg("      n_total = %d ; complete cases = %d ; excluded = %d (%.1f%%)",
    prep$n_total, prep$n_cc, prep$n_dropped, 100 * prep$n_dropped / max(prep$n_total, 1))
if (prep$n_cc < 30) stop("MS_INSUFFICIENT_DATA: fewer than 30 complete cases remain; a mediation decomposition on this sample would not be interpretable.", call. = FALSE)

# blank-string levels are a missing-value encoding, never a real category
blank_cols <- character(0)
for (cn in needed) {
  if (is.character(d0[[cn]]) && any(!is.na(d0[[cn]]) & !nzchar(d0[[cn]]))) blank_cols <- c(blank_cols, cn)
}
if (length(blank_cols)) {
  stop(sprintf("MS_BLANK_STRING_LEVEL: column(s) %s contain an empty-string value, which this engine treats as a missing-value encoding rather than a category. Recode it to NA before running.",
               paste(L(blank_cols), collapse = ", ")), call. = FALSE)
}

# ---- exposure contrast ------------------------------------------------------
ex_vals <- unique(stats::na.omit(d0[[exposure]]))
if (!is.numeric(d0[[exposure]])) {
  stop(sprintf("MS_INVALID_PARAMETER: the exposure %s must be numeric (0/1 for a binary exposure). Recode it before running.",
               L(exposure)), call. = FALSE)
}
exposure_continuous <- length(ex_vals) > 2
a0 <- if (!is.null(opt[["a0"]])) as.numeric(opt[["a0"]]) else NA_real_
a1 <- if (!is.null(opt[["a1"]])) as.numeric(opt[["a1"]]) else NA_real_
contrast_given <- is.finite(a0) && is.finite(a1)
if (exposure_continuous && !contrast_given) {
  q <- stats::quantile(d0[[exposure]], c(0.25, 0.75), na.rm = TRUE)
  s <- stats::sd(d0[[exposure]], na.rm = TRUE); m <- mean(d0[[exposure]], na.rm = TRUE)
  stop(sprintf(paste0("MS_INVALID_PARAMETER: %s is continuous, so --a0 and --a1 are required. On a ratio scale ",
                      "the decomposition is not invariant to the size of the contrast: the same simulated data gave ",
                      "a proportion mediated of 34%% for a one-unit contrast and 71%% for a 20-to-35 contrast. ",
                      "Three conventional choices for this variable: per unit (--a0 %.4g --a1 %.4g), per SD ",
                      "(--a0 %.4g --a1 %.4g), or interquartile (--a0 %.4g --a1 %.4g)."),
               L(exposure), floor(min(ex_vals)), floor(min(ex_vals)) + 1,
               m - s / 2, m + s / 2, q[[1]], q[[2]]), call. = FALSE)
}
if (!exposure_continuous && !contrast_given) {
  a0 <- min(ex_vals); a1 <- max(ex_vals)
}
contrast_desc <- opt[["contrast-desc"]] %||% ""

# ---- covariate expansion ----------------------------------------------------
exp_res <- expand_covariates(d0, covars)
d <- exp_res$data
cvar <- exp_res$cvar
c_cond <- if (length(cvar)) vapply(cvar, function(cn) mean(d[[cn]], na.rm = TRUE), numeric(1)) else numeric(0)

# ---- mediator model / CDE level --------------------------------------------
mreg_flag <- opt[["mreg"]]
m_cde_rule <- opt[["m-cde"]] %||% "median"
m_cde_fixed <- suppressWarnings(as.numeric(m_cde_rule))
interaction <- bool_opt("em-interaction", TRUE)
report_pair <- opt[["report-pair"]] %||% "tnie_pnde"
if (!report_pair %in% c("tnie_pnde", "pnie_tnde")) {
  stop("MS_INVALID_PARAMETER: --report-pair must be tnie_pnde or pnie_tnde.", call. = FALSE)
}
# NEVER 7 of the spec: with no interaction term the four natural effects
# collapse to two, and the pure/total prefixes carry no information -- keeping
# them would tell a reviewer an interaction was modelled when it was not.
direct_q <- if (report_pair == "tnie_pnde") "pnde" else "tnde"
indirect_q <- if (report_pair == "tnie_pnde") "tnie" else "pnie"
direct_label <- if (!interaction) "natural direct effect" else
  if (direct_q == "pnde") "pure natural direct effect" else "total natural direct effect"
indirect_label <- if (!interaction) "natural indirect effect" else
  if (indirect_q == "tnie") "total natural indirect effect" else "pure natural indirect effect"

# ---- binary coding check (outcome + any logistic mediator) -----------------
# A logistic model handed a variable coded e.g. 1/2 instead of 0/1 (a common
# survey encoding) crashes deep inside the fitting engine with a raw R error
# ("y values must be 0 <= y <= 1") that names internal functions
# (fit_one -> fit_cmest_one) the reader has no way to act on. Every other bad
# -input path in this file raises a named MS_ code with what was observed and
# what is required; this closes the one gap. Checked on the complete-case set
# actually going into the models, before any model is fitted.
.assert_binary_coding <- function(v, label, role) {
  if (!is.numeric(v)) return(invisible(TRUE))  # non-numeric coding is a separate, pre-existing failure mode
  u <- sort(unique(stats::na.omit(v)))
  if (length(u) != 2) return(invisible(TRUE))
  if (!isTRUE(all.equal(u, c(0, 1)))) {
    stop(sprintf(paste0("MS_INVALID_PARAMETER: %s (%s) has exactly two observed values (%s), but a logistic ",
                        "model requires it coded 0/1. Recode it (the higher value -> 1, the lower -> 0) before ",
                        "running -- this is commonly a survey variable coded 1/2 for yes/no."),
                 role, label, paste(u, collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}
if (identical(yreg, "logistic")) .assert_binary_coding(d0[[outcome_var]], L(outcome_var), "the outcome")
for (.mv_check in mediators) {
  .mv_mreg <- mreg_flag %||% infer_mreg(d0[[.mv_check]], .mv_check)
  if (identical(.mv_mreg, "logistic")) .assert_binary_coding(d0[[.mv_check]], L(.mv_check), "the mediator")
}
rm(list = intersect(c(".mv_check", ".mv_mreg"), ls()))

# ---- outcome frequency / estimator tier ------------------------------------
of <- outcome_frequency(d, outcome_var, yreg, if (is_surv) event_var else NULL)
forced_rare <- .ms_cli_bool(opt[["force-rare"]])
inference <- opt[["inference"]] %||% "delta"
nboot <- as.integer(num_opt("nboot", 1000))
use_montecarlo <- identical(of$tier, "common") && !forced_rare && engine != "mediation"
if (identical(inference, "bootstrap") && engine != "mediation") use_montecarlo <- TRUE
if (use_montecarlo) {
  est_seconds <- 0.03 * nboot * (prep$n_cc / 3000) * length(mediators)
  msg("      outcome %s = %.1f%%: switching the primary estimator to the Monte-Carlo route (%d resamples, roughly %.0f s expected)",
      of$kind %||% "frequency", 100 * (of$p %||% NA_real_), nboot, est_seconds)
}
estimator_kind <- if (use_montecarlo) "monte-carlo" else "closed-form"

# ---- one decomposition ------------------------------------------------------
fit_one <- function(dd, mv, use_int, wts = NULL, dsg = NULL, quiet = TRUE) {
  mreg <- mreg_flag %||% infer_mreg(dd[[mv]], mv)
  if (!mreg %in% MEDIATION_MREG) {
    stop(sprintf("MS_INVALID_PARAMETER: --mreg must be one of %s.", paste(MEDIATION_MREG, collapse = ", ")), call. = FALSE)
  }
  m_cde <- if (is.finite(m_cde_fixed)) m_cde_fixed else
    if (identical(m_cde_rule, "mean")) mean(dd[[mv]], na.rm = TRUE) else stats::median(dd[[mv]], na.rm = TRUE)
  if (engine == "mediation") {
    r <- fit_mediation_pkg(dd, outcome_var, exposure, mv, cvar, yreg, mreg,
                           alpha = alpha, sims = as.integer(num_opt("sims", 1000)),
                           boot = bool_opt("boot", FALSE), boot_ci_type = opt[["boot-ci-type"]] %||% "perc",
                           weights = wts, design = dsg, seed = seed, a0 = a0, a1 = a1,
                           interaction = use_int)  # B4: actually fit the a x m term
    r$m_cde <- m_cde
    r$path <- path_coefficients(dd, outcome_var, exposure, mv, cvar, yreg, mreg,
                                eventvar = NULL, interaction = use_int, alpha = alpha,
                                weights = wts, design = dsg, a_eval = a0)
    return(r)
  }
  if (use_montecarlo || engine == "cmaverse") {
    r <- fit_cmest_one(dd, if (is_surv) time_var else outcome_var, exposure, mv, cvar, yreg, mreg,
                       eventvar = if (is_surv) event_var else NULL, a0 = a0, a1 = a1,
                       m_cde = m_cde, c_cond = c_cond, interaction = use_int, alpha = alpha,
                       nboot = nboot,
                       estimation = if (use_montecarlo) "imputation" else "paramfunc",
                       inference = if (use_montecarlo) "bootstrap" else "delta")
    r$m_cde <- m_cde
    r$path <- path_coefficients(dd, if (is_surv) time_var else outcome_var, exposure, mv, cvar, yreg, mreg,
                                eventvar = if (is_surv) event_var else NULL, interaction = use_int, alpha = alpha,
                                a_eval = a0)
    return(r)
  }
  r <- fit_regmedint_one(dd, yvar = if (is_surv) time_var else outcome_var, avar = exposure,
                         mvar = mv, cvar = cvar, yreg = yreg, mreg = mreg,
                         eventvar = if (is_surv) event_var else NULL,
                         a0 = a0, a1 = a1, m_cde = m_cde, c_cond = c_cond,
                         interaction = use_int, alpha = alpha)
  r$m_cde <- m_cde
  r
}

attach_guard <- function(r) {
  te <- eff_row(r, "te"); nie <- eff_row(r, indirect_q); pm <- eff_row(r, "pm")
  r$guard <- pm_guard(pm$estimate, pm$ci_low, pm$ci_high, te$estimate, te$ci_low, te$ci_high,
                      nie$estimate, r$scale$ratio, te$se)
  r
}

# ---- survey design / weights ------------------------------------------------
w_norm <- NULL; w_record <- NULL; design_obj <- NULL
if (!is.null(weights_var)) {
  nw <- normalize_weights(d[[weights_var]])
  w_norm <- nw$w; w_record <- nw$record
  if (!is.null(svy_strata) && !is.null(svy_psu)) {
    d$.ms_wnorm <- w_norm
    # WP-D3: the design is built ONCE on every sampled row and the complete-case
    # set is a domain of it (subset), never a row-filtered svydesign() -- see
    # build_mediation_domain_design() in mediation_core.R. Normalised weights
    # live on the domain rows; out-of-domain rows keep their sampling weight.
    dsg_info <- build_mediation_domain_design(dat, d, prep$keep, w_norm, weights_var,
                                              svy_strata, svy_psu, svy_nest)
    design_obj <- dsg_info$design
    msg("      survey design built on %d sampled rows; analysis domain = %d complete-case rows%s",
        dsg_info$n_design, dsg_info$n_domain,
        if (dsg_info$n_outside_design > 0) sprintf(" (%d row(s) with a missing weight/stratum/PSU cannot enter any design)", dsg_info$n_outside_design) else "")
  }
}

msg("[2/10] fitting the primary decomposition (%s, %s)", engine, estimator_kind)
per_mediator <- list()
for (mv in mediators) {
  r <- fit_one(d, mv, interaction,
               wts = if (engine == "mediation") w_norm else NULL,
               dsg = if (engine == "mediation") design_obj else NULL)
  per_mediator[[mv]] <- attach_guard(r)
  msg("      %s: total %.4g, indirect %.4g, PM %s", L(mv),
      eff_row(r, "te")$estimate, eff_row(r, indirect_q)$estimate,
      if (isTRUE(per_mediator[[mv]]$guard$report)) sprintf("%.1f%%", 100 * eff_row(r, "pm")$estimate) else "not reported")
}
primary <- per_mediator[[1]]
if (inherits(primary$fit,"regmedint")) {
  ms_content_fitted_levels(primary$fit$yreg_fit)
} else if (!is.null(primary$y_fit)) {
  ms_content_fitted_levels(primary$y_fit)
} else if (inherits(primary$fit,c("lm","glm","coxph"))) {
  ms_content_fitted_levels(primary$fit)
}

# ---- MUST 1: independent re-computation ------------------------------------
cross_check <- list(ran = FALSE, ok = NA, mode = NA_character_, reason = NA_character_, table = NULL)
if (engine == "regmedint" && !use_montecarlo) {
  msg("[3/10] re-computing the same specification with a second, independent implementation")
  cross_check <- cross_check_estimates(primary, d, exposure_continuous = exposure_continuous,
                                      nboot = if (bool_opt("four-way", FALSE)) min(nboot, 200) else 20)
  if (isTRUE(cross_check$ran)) msg("      %s comparator: agreement within %.2g (tolerance %.2g)",
                                   cross_check$mode, max(cross_check$table$rel_diff, na.rm = TRUE),
                                   cross_check$table$tolerance[1])
  else msg("      skipped: %s", cross_check$reason)
} else {
  msg("[3/10] independent re-computation not applicable to this estimator")
  cross_check$reason <- "the independent re-computation applies to the closed-form estimator only, and a different estimator was used here."
}

# ---- interaction sensitivity (always both ways) -----------------------------
msg("[4/10] interaction-term sensitivity (with and without)")
alt <- try(attach_guard(fit_one(d, mediators[1], !interaction,
                                wts = if (engine == "mediation") w_norm else NULL,
                                dsg = if (engine == "mediation") design_obj else NULL)), silent = TRUE)
emint_tab <- NULL; emint_rationale <- ""
p_int <- NA_real_
if (!is.null(primary$path)) {
  pr <- primary$path[primary$path$path == "a_x_m", , drop = FALSE]
  if (nrow(pr)) p_int <- pr$p_value[1]
}
if (!inherits(alt, "try-error")) {
  mk <- function(r, lbl) {
    pm <- eff_row(r, "pm")
    data.frame(model = lbl,
               te = eff_row(r, "te")$estimate,
               direct = eff_row(r, direct_q)$estimate,
               indirect = eff_row(r, indirect_q)$estimate,
               pm = if (isTRUE(r$guard$report)) pm$estimate else NA_real_,
               pm_ci_low = if (isTRUE(r$guard$report)) pm$ci_low else NA_real_,
               pm_ci_high = if (isTRUE(r$guard$report)) pm$ci_high else NA_real_,
               stringsAsFactors = FALSE)
  }
  emint_tab <- rbind(mk(if (interaction) primary else alt, "With exposure-mediator interaction"),
                     mk(if (interaction) alt else primary, "Without exposure-mediator interaction"))
  pm_gap <- abs(diff(emint_tab$pm))
  emint_tab$conclusion_changed <- c(NA, !is.na(pm_gap) && pm_gap >= 0.10)
  # AGReMA Item 14 asks for the justification for including OR excluding the
  # term. Both branches are written from the numbers actually obtained.
  if (interaction) {
    sig <- if (is.finite(p_int)) (if (p_int < 0.05) "statistically significant" else "not statistically significant") else "not estimable"
    emint_rationale <- sprintf(paste0("An exposure-mediator interaction term was included in the outcome model, so that ",
                                      "the natural direct and indirect effects are identified without assuming the absence ",
                                      "of interaction; the interaction term was %s%s."),
                               sig, if (is.finite(p_int)) sprintf(" (P = %.3f)", p_int) else "")
  } else {
    ai <- emint_tab[emint_tab$model == "With exposure-mediator interaction", ]
    am <- emint_tab[emint_tab$model == "Without exposure-mediator interaction", ]
    emint_rationale <- sprintf(paste0("No exposure-mediator interaction term was included in the outcome model. A ",
                                      "sensitivity analysis including the interaction term yielded an indirect effect of ",
                                      "%.2f and a proportion mediated of %s, compared with %.2f and %s in the main model, ",
                                      "and did not alter the conclusions."),
                               ai$indirect, if (is.na(ai$pm)) "not reportable" else sprintf("%.1f%%", 100 * ai$pm),
                               am$indirect, if (is.na(am$pm)) "not reportable" else sprintf("%.1f%%", 100 * am$pm))
  }
} else {
  emint_rationale <- sprintf("The exposure-mediator interaction term was %s in the outcome model; the paired sensitivity fit could not be produced for this specification.",
                             if (interaction) "included" else "omitted")
}

# ---- joint multi-mediator ---------------------------------------------------
joint <- NULL
if (length(mediators) > 1) {
  msg("[5/10] joint model with all %d mediators", length(mediators))
  mreg_j <- mreg_flag %||% infer_mreg(d[[mediators[1]]], mediators[1])
  mvals <- vapply(mediators, function(mv) if (is.finite(m_cde_fixed)) m_cde_fixed else
    if (identical(m_cde_rule, "mean")) mean(d[[mv]], na.rm = TRUE) else stats::median(d[[mv]], na.rm = TRUE), numeric(1))
  # The closed-form estimator handles a single mediator only ("'paramfunc'
  # only supports a single mediator"), so the joint model always uses the
  # Monte-Carlo estimator. That is a different estimator from the
  # mediator-specific fits above, which is why the joint result is reported
  # in its own row with its own footnote and never blended into them.
  joint_nboot <- min(nboot, 200L)
  j <- try(fit_cmest_one(d, if (is_surv) time_var else outcome_var, exposure, mediators, cvar, yreg, mreg_j,
                         eventvar = if (is_surv) event_var else NULL, a0 = a0, a1 = a1,
                         m_cde = unname(mvals), c_cond = c_cond, interaction = interaction,
                         alpha = alpha, nboot = joint_nboot,
                         estimation = "imputation", inference = "bootstrap"), silent = TRUE)
  if (!inherits(j, "try-error")) { j$m_cde <- mvals[1]; joint <- attach_guard(j) }
  else msg("      joint model not available for this specification: %s", trimws(conditionMessage(attr(j, "condition"))))
} else {
  msg("[5/10] single mediator; no joint model needed")
}

# ---- stratified analysis ----------------------------------------------------
strat_var <- opt[["stratify-by"]]
min_stratum_n <- as.integer(num_opt("min-stratum-n", 100))
strata_fits <- list()
if (!is.null(strat_var)) {
  levs <- sort(unique(as.character(d[[strat_var]])))
  msg("[6/10] stratified decomposition by %s (%d level(s))", L(strat_var), length(levs))
  for (lv in levs) {
    dd <- d[as.character(d[[strat_var]]) == lv, , drop = FALSE]
    if (nrow(dd) < min_stratum_n) {
      stop(sprintf(paste0("MS_INSUFFICIENT_DATA: stratum %s = '%s' has %d observations, below the --min-stratum-n ",
                          "floor of %d. Refusing to fit it -- a stratum that cannot be fitted must not be filled in ",
                          "with the overall result. Lower the floor deliberately, merge levels, or drop the ",
                          "stratification."), L(strat_var), lv, nrow(dd), min_stratum_n), call. = FALSE)
    }
    # the stratifying variable has no within-stratum variance, so it cannot be
    # one of its own adjustment covariates
    keep_c <- setdiff(cvar, c(strat_var, exp_res$expanded[[strat_var]] %||% character(0)))
    cvar_bak <- cvar; ccond_bak <- c_cond
    cvar <<- keep_c
    c_cond <<- if (length(keep_c)) vapply(keep_c, function(cn) mean(dd[[cn]], na.rm = TRUE), numeric(1)) else numeric(0)
    fs <- try(attach_guard(fit_one(dd, mediators[1], interaction)), silent = TRUE)
    cvar <<- cvar_bak; c_cond <<- ccond_bak
    if (inherits(fs, "try-error")) {
      stop(sprintf("MS_MEDIATION_STRATUM_FAILED: the decomposition could not be fitted within %s = '%s' (%s). This stratum is reported as a failure, never as a copy of the overall estimate.",
                   L(strat_var), lv, trimws(conditionMessage(attr(fs, "condition")))), call. = FALSE)
    }
    fs$stratum <- lv; fs$n <- nrow(dd)
    strata_fits[[lv]] <- fs
  }
  # lesson from the previous acceptance round: a "stratified" table that is
  # actually the overall result repeated is worse than no table at all.
  ests <- vapply(strata_fits, function(f) eff_row(f, indirect_q)$estimate, numeric(1))
  if (length(ests) > 1 && stats::sd(ests) == 0) {
    stop("MS_MEDIATION_STRATUM_IDENTICAL: every stratum returned an identical indirect effect, which means the stratification did not take effect. Refusing to write a stratified table that is a copy of the overall result.", call. = FALSE)
  }
} else {
  msg("[6/10] no --stratify-by requested")
}

# ---- weight sensitivity -----------------------------------------------------
weight_sensitivity <- NULL; weight_statement <- NULL; weight_limitation <- NULL
divergence_checked <- FALSE
if (!is.null(weights_var)) {
  msg("[7/10] weighted vs unweighted comparison")
  divergence_checked <- TRUE
  paired <- try({
    if (engine == "mediation") attach_guard(fit_one(d, mediators[1], interaction, wts = NULL, dsg = NULL))
    else attach_guard(fit_mediation_pkg(d, outcome_var, exposure, mediators[1], cvar, yreg,
                                        mreg_flag %||% infer_mreg(d[[mediators[1]]], mediators[1]),
                                        alpha = alpha, sims = as.integer(num_opt("sims", 1000)),
                                        weights = w_norm, design = design_obj, seed = seed,
                                        a0 = a0, a1 = a1, interaction = interaction))
  }, silent = TRUE)
  if (!inherits(paired, "try-error")) {
    row_of <- function(r, lbl, wtd) data.frame(
      analysis = lbl, weighted = wtd, te = eff_row(r, "te")$estimate,
      direct = eff_row(r, direct_q)$estimate, indirect = eff_row(r, indirect_q)$estimate,
      pm = if (isTRUE(r$guard$report)) eff_row(r, "pm")$estimate else NA_real_,
      estimator = r$estimator, stringsAsFactors = FALSE)
    weight_sensitivity <- if (engine == "mediation")
      rbind(row_of(primary, "Weighted (primary)", TRUE), row_of(paired, "Unweighted", FALSE))
    else rbind(row_of(primary, "Unweighted (primary)", FALSE), row_of(paired, "Weighted comparison", TRUE))
    weight_sensitivity$direction_consistent <- c(NA, sign(weight_sensitivity$indirect[2] - if (primary$scale$ratio) 1 else 0) ==
                                                   sign(weight_sensitivity$indirect[1] - if (primary$scale$ratio) 1 else 0))
  }
  weight_statement <- if (engine == "mediation") sprintf(paste0(
    "Survey weights (%s) were incorporated into both the mediator and the outcome regression model after ",
    "rescaling to a mean of 1. Because no available implementation of counterfactual mediation analysis fully ",
    "accommodates a stratified, clustered survey design in the marginalisation step, the reported direct and ",
    "indirect effects should be regarded as weighted-regression estimates rather than fully design-consistent ",
    "estimates; unweighted results are reported alongside them for comparison."), L(weights_var))
  else sprintf(paste0(
    "Sampling weights (%s) were available but the primary decomposition is unweighted, because the estimator ",
    "used for the primary analysis has no weight entry point. A weighted comparison fitted with a ",
    "weighted-regression estimator is reported alongside it, and the two are compared directly rather than ",
    "one being presented as if it were the other."), L(weights_var))
  weight_limitation <- if (engine == "mediation")
    "Because the weights enter the regression models but not the marginalisation step, the direct and indirect effects are weighted-regression estimates and their standard errors do not incorporate the stratified, clustered sampling design."
  else "The primary estimates are unweighted and therefore describe the analysed sample rather than the population the sampling weights represent."
} else {
  msg("[7/10] no sampling weights declared")
}

# ---- rare-outcome paired estimator -----------------------------------------
rare_sensitivity <- NULL
if (identical(of$tier, "borderline") && engine != "mediation") {
  msg("      borderline outcome frequency: adding the Monte-Carlo comparison")
  alt2 <- try(attach_guard(fit_cmest_one(d, if (is_surv) time_var else outcome_var, exposure, mediators[1], cvar,
                                         yreg, mreg_flag %||% infer_mreg(d[[mediators[1]]], mediators[1]),
                                         eventvar = if (is_surv) event_var else NULL, a0 = a0, a1 = a1,
                                         m_cde = primary$m_cde, c_cond = c_cond, interaction = interaction,
                                         alpha = alpha, nboot = min(nboot, 200),
                                         estimation = "imputation", inference = "bootstrap")), silent = TRUE)
  if (!inherits(alt2, "try-error")) {
    rr <- function(r, lbl) data.frame(estimator = lbl, te = eff_row(r, "te")$estimate,
                                      direct = eff_row(r, direct_q)$estimate,
                                      indirect = eff_row(r, indirect_q)$estimate,
                                      pm = if (isTRUE(r$guard$report)) eff_row(r, "pm")$estimate else NA_real_,
                                      stringsAsFactors = FALSE)
    rare_sensitivity <- rbind(rr(primary, "Closed form (assumes a rare outcome)"),
                              rr(alt2, "Monte Carlo (no rare-outcome assumption)"))
  }
}

# ---- E-values ---------------------------------------------------------------
msg("[8/10] sensitivity: E-values, mediational E-value, legacy comparison")
evalue_ran <- bool_opt("evalue", TRUE)
outcome_rare_flag <- if (is.null(opt[["outcome-rare"]])) NA else bool_opt("outcome-rare", NA)
ev_tab <- NULL; med_ev_tab <- NULL
if (evalue_ran) {
  if (primary$scale$effect_type %in% c("OR", "HR") && is.na(outcome_rare_flag)) {
    stop(sprintf(paste0("MS_INVALID_PARAMETER: --outcome-rare true|false is required with --evalue for %s estimates. ",
                        "The same estimate gives materially different E-values under the two conventions (measured: ",
                        "2.19 read as a risk ratio against 1.67 read as a non-rare odds ratio, a 31%% overstatement of ",
                        "robustness), so it is not guessed. The observed outcome %s in this sample is %.1f%%."),
                 primary$scale$effect_type, of$kind %||% "frequency", 100 * (of$p %||% NA_real_)), call. = FALSE)
  }
  # B2: no contrast is passed -- the effects are already per a0 -> a1, so
  # the linear-outcome E-value uses delta = 1 inside evalue_table().
  ev_tab <- evalue_table(primary, rare = isTRUE(outcome_rare_flag),
                         outcome_sd = if (identical(yreg, "linear")) stats::sd(d[[outcome_var]], na.rm = TRUE) else NA_real_)
}
if (bool_opt("mediational-evalue", FALSE)) {
  med_ev_tab <- mediational_evalue_table(primary, rare = isTRUE(outcome_rare_flag))
}

# strongest measured confounder, for the E-value comparison sentence
strongest_cov <- NULL
if (!is.null(primary$path) && length(cvar)) {
  yfit <- primary$fit
  cf <- try(stats::coef(summary(if (inherits(yfit, "regmedint")) yfit$yreg_fit else yfit)), silent = TRUE)
  if (!inherits(cf, "try-error") && is.matrix(cf)) {
    hit <- intersect(cvar, rownames(cf))
    if (length(hit)) {
      bi <- hit[which.max(abs(cf[hit, 1]))]
      strongest_cov <- list(name = bi, ratio = if (primary$scale$ratio) exp(abs(cf[bi, 1])) else abs(cf[bi, 1]))
    }
  }
}

# ---- legacy Baron-Kenny -----------------------------------------------------
legacy <- NULL
if (bool_opt("legacy-baron-kenny", FALSE)) {
  # B7: survival/count outcomes were refused up front (see the outcome-model
  # vocabulary block); only linear/logistic reach this call.
  legacy <- legacy_baron_kenny(d, outcome_var, exposure, mediators[1], cvar,
                               yreg,
                               mreg_flag %||% infer_mreg(d[[mediators[1]]], mediators[1]),
                               nboot = min(nboot, 1000), alpha = alpha,
                               boot_ci_type = opt[["boot-ci-type"]] %||% "perc", seed = seed)
}

# ---- assemble the reporting bundle -----------------------------------------
# The hash exists so a figure and a table can be machine-checked as coming
# from the same specification. a0/a1 are part of it deliberately: two runs
# that differ only in the contrast produce genuinely different proportions
# mediated (34% versus 71% on the same simulated data) and must not collide.
.ms_hash <- function(key) {
  v <- utf8ToInt(key)
  h1 <- 0; h2 <- 0
  for (i in seq_along(v)) {
    h1 <- (h1 * 31 + v[i]) %% 1048573
    h2 <- (h2 * 131 + v[i] * i) %% 1048573
  }
  sprintf("%05x%05x", h1, h2)
}
model_spec_hash <- .ms_hash(paste(c(exposure, mediators, outcome_var, yreg, sort(covars),
                                    sprintf("%.10g", a0), sprintf("%.10g", a1),
                                    as.character(interaction), engine, estimator_kind,
                                    as.character(prep$n_cc)), collapse = "|"))

# The internal-check sentence must describe the comparator that was actually
# used, and with the actual agreement achieved -- a fixed sentence would be a
# claim about a run that did not happen.
cross_check_sentence <- if (isTRUE(cross_check$ran)) {
  achieved <- max(cross_check$table$rel_diff, na.rm = TRUE)
  if (identical(cross_check$mode, "closed-form"))
    sprintf(paste0("As an internal check, the identical specification was re-estimated with a second, ",
                   "independent software implementation of the same closed-form decomposition; the two ",
                   "agreed on every effect to within %.2g%%."), 100 * achieved)
  else if (identical(cross_check$mode, "independent closed-form re-derivation"))
    sprintf(paste0("As an internal check, every effect was recomputed from the fitted mediator and ",
                   "outcome models using an independent re-derivation of the same closed-form ",
                   "expressions; the two agreed to within %.1g%%."), 100 * max(achieved, 1e-9))
  else
    sprintf(paste0("As an internal check, the identical specification was re-estimated with an ",
                   "independent, simulation-based estimator that uses no closed-form expression; the two ",
                   "agreed on every effect to within %.1f%%, the residual difference reflecting the ",
                   "rare-outcome approximation the closed form makes and the simulation-based estimator ",
                   "does not."), 100 * achieved)
} else NA_character_

# has_cde: whether THIS run's effect table actually contains a controlled
# direct effect row. --engine mediation produces no "cde" quantity at all
# (fit_mediation_pkg()'s effects table has no cde row), so the sentence
# promising a controlled direct effect must not be appended for that engine --
# a promised quantity with no row anywhere in the output is exactly the kind
# of prose/table mismatch this module exists to prevent everywhere else.
has_cde <- !is.null(eff_row(primary, "cde")) && is.finite((eff_row(primary, "cde") %||% list(estimate = NA_real_))$estimate)

# four_way_estimator: which estimator Table 9 (if requested) will actually
# use, decided by the SAME predicates the Table-9 block below uses to pick
# its source fit, computed here (before the Methods draft is assembled) so
# the Methods estimator sentence can name it when it differs from Table 1's.
# The closed form handles a single mediator only and is unsafe for a
# continuous exposure with an interaction term (P1), so Table 9 silently
# switching estimators is common, not an edge case, and the previous
# acceptance round found the Methods sentence claiming a single closed-form
# estimator for the whole run even when Table 9 used a Monte-Carlo one.
four_way_requested <- bool_opt("four-way", FALSE)
.four_way_estimator_fn <- function() {
  if (!four_way_requested) return(NA_character_)
  if (!is.null(cross_check$cmest)) {
    return(if (identical(cross_check$mode, "monte-carlo"))
      sprintf("a Monte-Carlo (imputation-based) estimator with %d nonparametric bootstrap resamples", min(nboot, 200))
    else "a closed-form estimator with delta-method standard errors")
  }
  if (identical(primary$engine, "cmaverse")) return(primary$estimator)
  if (exposure_continuous && interaction)
    return(sprintf("a Monte-Carlo (imputation-based) estimator with %d nonparametric bootstrap resamples", min(nboot, 200)))
  "a closed-form estimator with delta-method standard errors"
}
four_way_estimator <- .four_way_estimator_fn()

assumptions_text <- assumptions_paragraph(L(exposure), oxford_and(L(mediators)), L(outcome_var),
                                          L(covars), postc_declared = FALSE)
if (has_cde) {
  assumptions_text <- paste(assumptions_text, cde_assumptions_sentence(L(exposure), oxford_and(L(mediators)), L(outcome_var)))
}

pkgs <- c(if (engine == "regmedint") sprintf("the regmedint package (version %s)", utils::packageVersion("regmedint")),
          if (engine == "cmaverse" || use_montecarlo || !is.null(joint) || isTRUE(cross_check$ran))
            sprintf("the CMAverse package (version %s)", utils::packageVersion("CMAverse")),
          if (engine == "mediation" || !is.null(weight_sensitivity))
            sprintf("the mediation package (version %s)", utils::packageVersion("mediation")),
          if (evalue_ran) sprintf("the EValue package (version %s)", utils::packageVersion("EValue")),
          if (!is.null(legacy)) sprintf("the boot package (version %s)", utils::packageVersion("boot")))
pkgs <- unique(pkgs[!vapply(pkgs, is.null, logical(1))])
software_statement <- sprintf("Analyses were performed in R %s.%s using %s; a two-sided %s was considered statistically significant.",
                              R.version$major, R.version$minor, oxford_and(pkgs), alpha_phrase(alpha))

res <- list(
  exposure = exposure, outcome_var = outcome_var, mediators = mediators, covars = covars,
  time_var = time_var, event_var = event_var, yreg = yreg,
  mreg = mreg_flag %||% infer_mreg(d[[mediators[1]]], mediators[1]),
  a0 = a0, a1 = a1, contrast_desc = contrast_desc, exposure_continuous = exposure_continuous,
  m_cde_rule = m_cde_rule, m_cde_value = vapply(per_mediator, function(r) r$m_cde, numeric(1)),
  interaction = interaction, direct_q = direct_q, indirect_q = indirect_q,
  direct_label = direct_label, indirect_label = indirect_label,
  scale = primary$scale, alpha = alpha, engine = engine, estimator = primary$estimator,
  has_cde = has_cde, four_way_requested = four_way_requested, four_way_estimator = four_way_estimator,
  closed_form = !identical(engine, "mediation") && !use_montecarlo,
  # the rare-outcome discussion belongs to the closed-form FAMILY of
  # estimators -- including the case where the approximation is the reason
  # the run switched away from it
  closed_form_family = !identical(engine, "mediation"),
  n_total = prep$n_total, n_cc = prep$n_cc, n_dropped = prep$n_dropped,
  per_mediator = per_mediator, joint = joint, strata = strata_fits, strat_var = strat_var,
  cross_check = cross_check, cross_check_sentence = cross_check_sentence,
  emint_rationale = emint_rationale, emint_table = emint_tab,
  outcome_freq = of, forced_rare = forced_rare, rare_sensitivity = rare_sensitivity,
  weight_sensitivity = weight_sensitivity, weight_statement = weight_statement,
  weight_limitation = weight_limitation, weights_var = weights_var,
  evalue = ev_tab, evalue_ran = evalue_ran, mediational_evalue = med_ev_tab,
  mediational_evalue_ran = !is.null(med_ev_tab), strongest_covariate = strongest_cov,
  legacy = legacy, legacy_ran = !is.null(legacy),
  design = opt[["design"]] %||% "cross-sectional",
  outcome_prospective_mediator_concurrent = is_surv,
  assumptions_text = assumptions_text, software_statement = software_statement,
  var_labels = var_labels, model_spec_hash = model_spec_hash, postc_declared = FALSE)

msg("[9/10] drafting Methods / Results / Limitations, then the guardrail report")
methods_txt <- methods_en(res)
results_txt <- results_en(res)
limits_txt <- limitations_en(res)
legend_txt <- legend_en(res)
dag_legend_txt <- dag_legend_en(res)
path_legend_txt <- if (!is.null(primary$path)) path_legend_en(res, primary) else NULL

qc_ctx <- list(
  pm_guards = c(lapply(per_mediator, function(r) r$guard),
                if (!is.null(joint)) list(joint$guard) else NULL,
                lapply(strata_fits, function(r) r$guard)),
  pm_reported_despite_null = FALSE,
  pm_has_ci = all(vapply(per_mediator, function(r) {
    if (!isTRUE(r$guard$report)) return(TRUE)
    p <- eff_row(r, "pm"); is.finite(p$ci_low) && is.finite(p$ci_high) }, logical(1))),
  outcome_freq = of, forced_rare = forced_rare, estimator_kind = estimator_kind,
  weights_given = !is.null(weights_var), weights_route = weights_route,
  divergence_checked = divergence_checked, divergence_detected = FALSE,
  design = res$design, draft_text = c(methods_txt, results_txt, limits_txt, legend_txt),
  dag_written = TRUE, path_table_written = !is.null(primary$path),
  assumptions_text = assumptions_text,
  exposure_continuous = exposure_continuous, contrast_given = contrast_given || !exposure_continuous,
  n_mediators = length(mediators), joint_reported = !is.null(joint),
  summed_pm_reported = FALSE, multiplicity_declared = !is.null(opt[["multiplicity"]]),
  engines_used = unique(vapply(per_mediator, function(r) r$engine, character(1))),
  evalue_ran = evalue_ran,
  evalue_has_ci = is.null(ev_tab) || all(is.finite(ev_tab$evalue_ci)))
checks <- run_qc(qc_ctx)
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden)" else if (n_block) " -- drafts withheld" else "")

# =============================================================================
# output
# =============================================================================
msg("[10/10] writing tables, figures and drafts")
tp <- function(...) file.path(outdir, "tables", paste0(prefix, "_", ...))
fp <- function(...) file.path(outdir, "figures", paste0(prefix, "_", ...))
dp <- function(...) file.path(outdir, "draft", paste0(prefix, "_", ...))

scale_note <- sprintf("Effects are %ss for a contrast of %s versus %s in %s%s.",
                      res$scale$label, .num(a1), .num(a0), L(exposure),
                      if (nzchar(contrast_desc)) sprintf(" (%s)", contrast_desc) else "")
adj_note <- if (length(covars)) sprintf("Adjusted for %s.", oxford_and(L(covars))) else "No covariate adjustment."
if (length(strata_fits)) {
  # dropping the stratifying variable from its own within-stratum adjustment
  # set is a linear-algebra necessity (no within-stratum variance), not a
  # style choice, and a reader has to be told it happened
  adj_note <- paste(adj_note, sprintf("Within each stratum of %s that variable is not adjusted for, having no variation there.",
                                      L(strat_var)))
}
# Reader-facing column headers. Every .csv keeps the machine names; only the
# rendered .md gets these, so nothing that re-parses this run's output as
# data is affected (no raw column name or internal identifier may reach a
# reader-facing artefact).
.hdr <- function(df, map) { names(df) <- ifelse(names(df) %in% names(map), unname(map[names(df)]), names(df)); df }
wt_note <- if (is.null(weights_var)) "Estimates are unweighted." else
  if (engine == "mediation") "Estimates are weighted (regression models only; the marginalisation step is unweighted)." else
  "Estimates are unweighted; see the weighting sensitivity table for the weighted comparison."

# ---- Table 1: effect decomposition -----------------------------------------
# NEVER 1 of the spec: the proportion mediated is NOT a row here. Mixing a
# proportion into a table of ratios makes the shared renderer fall back to a
# generic "Estimate (95% CI)" header, so a 0.64 and a 4.72 end up in one
# column with nothing saying they are different quantities.
q_labels <- c(te = "Total effect", cde = "Controlled direct effect")
q_labels[direct_q] <- paste0(toupper(substring(direct_label, 1, 1)), substring(direct_label, 2))
q_labels[indirect_q] <- paste0(toupper(substring(indirect_label, 1, 1)), substring(indirect_label, 2))
q_order <- c("te", direct_q, indirect_q, "cde")

et <- new_effect_table()
for (mv in names(per_mediator)) {
  r <- per_mediator[[mv]]
  for (q in q_order) {
    row <- eff_row(r, q); if (is.null(row)) next
    et <- add_effect_rows(et, term = unname(q_labels[[q]]),
                          level = if (length(mediators) > 1) L(mv) else NA_character_,
                          analysis_id = "primary", effect_type = r$scale$effect_type,
                          estimate = row$estimate, ci_low = row$ci_low, ci_high = row$ci_high,
                          ci_level = 1 - alpha, p_value = row$p_value,
                          n_unweighted = r$n, n_events = r$n_events,
                          weighted = !is.null(weights_var) && engine == "mediation",
                          stratum_var = if (length(mediators) > 1) "mediator" else NA_character_,
                          stratum = if (length(mediators) > 1) L(mv) else NA_character_,
                          test_name = r$estimator, model_spec_hash = model_spec_hash,
                          notes = if (q == "cde") sprintf("Mediator fixed at %s", .num(r$m_cde)) else NA_character_,
                          validate = FALSE)
  }
}
for (lv in names(strata_fits)) {
  r <- strata_fits[[lv]]
  for (q in q_order) {
    row <- eff_row(r, q); if (is.null(row)) next
    et <- add_effect_rows(et, term = unname(q_labels[[q]]), level = lv,
                          analysis_id = sprintf("stratum_%s", lv), effect_type = r$scale$effect_type,
                          estimate = row$estimate, ci_low = row$ci_low, ci_high = row$ci_high,
                          ci_level = 1 - alpha, p_value = row$p_value, n_unweighted = r$n,
                          n_events = r$n_events, weighted = FALSE,
                          stratum_var = strat_var, stratum = lv, test_name = r$estimator,
                          model_spec_hash = model_spec_hash, validate = FALSE)
  }
}
v <- validate_effect_table(et)
if (!v$ok) stop(sprintf("MS_SCHEMA_INVALID: the assembled effect table failed validation -- %s", paste(v$errors, collapse = "; ")), call. = FALSE)
ms_flow_effects(et, prep$n_total, "participants")
utils::write.csv(et, tp("effect_decomposition.csv"), row.names = FALSE)
et_disp <- et
# display-only relabelling: the .csv above keeps the machine ids
.is_strat <- grepl("^stratum_", et_disp$analysis_id)
et_disp$analysis_id <- ifelse(et_disp$analysis_id == "primary", "Primary model",
                       ifelse(.is_strat, "Stratified", et_disp$analysis_id))
et_disp$stratum[.is_strat] <- sprintf("%s = %s", L(strat_var), et_disp$stratum[.is_strat])
et_disp$level[.is_strat] <- NA_character_        # the stratum column already names it
et_disp$stratum[!.is_strat & !is.na(et_disp$stratum)] <- NA_character_
.eff_digits <- if (isTRUE(res$scale$ratio)) 2 else 3
# the shared renderer would otherwise put the schema's effect_type token in
# the column header (e.g. "prop_diff"); a conventional abbreviation for the
# ratio measures, the spelled-out name for the rest
.eff_label <- sprintf("%s (%s CI)",
                      if (res$scale$effect_type %in% c("OR", "HR", "RR", "IRR")) res$scale$effect_type
                      else ucfirst(res$scale$label), .ci_pct_txt(alpha))
render_effect_table_md(et_disp, title = "Table 1. Decomposition of the total effect",
                       style = "ama", digits = .eff_digits, effect_label = .eff_label,
                       footnote = paste(c(scale_note, adj_note, wt_note,
                                          sprintf("Estimated with %s; N = %s.", res$estimator, .n_fmt(prep$n_cc)),
                                          "The proportion mediated is reported separately (Table 2) because it is a proportion, not an effect on this scale."),
                                        collapse = " "),
                       path = tp("effect_decomposition.md"))
if (bool_opt("docx", FALSE)) {
  try(render_effect_table_docx(et_disp, path = tp("effect_decomposition.docx"),
                               title = "Table 1. Decomposition of the total effect",
                               style = "ama", digits = .eff_digits, effect_label = .eff_label,
                               footnote = paste(scale_note, adj_note, wt_note)), silent = TRUE)
}

# ---- Table 2: proportion mediated (its own table, its own scale) -----------
# The point estimate and interval are ALWAYS carried in pm_tab/the .csv, even
# when the guardrail withholds the number from the reader-facing .md table --
# an auditor re-deriving what pm_guard() decided needs the withheld value and
# its status side by side, not an NA that could equally mean "never computed"
# (round-2 acceptance audit: previously both the .csv and .json wrote NA/null
# for a withheld PM, with --force not restoring it either, because --force
# only overrides the DRAFT-withholding guardrail, never the PM display guard,
# which is a narrower and deliberately separate decision). The rendered .md
# below still shows "NR" -- withholding an unstable percentage from the
# artefact meant for a manuscript is the guardrail's entire purpose, and
# retaining the value in machine-readable output does not undo that.
pm_rows <- list()
add_pm <- function(r, label, kind) {
  p <- eff_row(r, "pm")
  data.frame(analysis = label, kind = kind,
             proportion_mediated = p$estimate, ci_low = p$ci_low, ci_high = p$ci_high,
             reported = isTRUE(r$guard$report), status = r$guard$status,
             note = r$guard$reason, stringsAsFactors = FALSE)
}
for (mv in names(per_mediator)) pm_rows[[mv]] <- add_pm(per_mediator[[mv]], L(mv), "single mediator")
if (!is.null(joint)) pm_rows[["joint"]] <- add_pm(joint, sprintf("All mediators jointly (%s)", oxford_and(L(mediators))), "joint")
for (lv in names(strata_fits)) pm_rows[[paste0("s_", lv)]] <- add_pm(strata_fits[[lv]], sprintf("%s = %s", L(strat_var), lv), "stratum")
pm_tab <- do.call(rbind, pm_rows); rownames(pm_tab) <- NULL
utils::write.csv(pm_tab, tp("proportion_mediated.csv"), row.names = FALSE)
pm_disp <- pm_tab
# The .md display is keyed on `reported` (the guardrail's decision), not on
# is.na(proportion_mediated) -- the value is no longer NA when withheld, so
# using is.na() here would leak the withheld number into the manuscript-facing
# table exactly the guardrail exists to prevent.
pm_disp$proportion_mediated <- ifelse(pm_disp$reported, sprintf("%.1f%%", 100 * pm_disp$proportion_mediated), "NR")
pm_disp$interval <- ifelse(pm_disp$reported, sprintf("%.1f%% to %.1f%%", 100 * pm_tab$ci_low, 100 * pm_tab$ci_high), "NR")
.pm_status <- c(ok = "Reported", not_reported = "Not reported", suppression = "Suppression",
                over_100 = "Exceeds 100%")
pm_disp$status <- ifelse(pm_disp$status %in% names(.pm_status), unname(.pm_status[pm_disp$status]), pm_disp$status)
.pm_kind <- c("single mediator" = "Single mediator", joint = "All mediators jointly", stratum = "Stratum")
pm_disp$kind <- ifelse(pm_disp$kind %in% names(.pm_kind), unname(.pm_kind[pm_disp$kind]), pm_disp$kind)
pm_disp <- pm_disp[, c("analysis", "kind", "proportion_mediated", "interval", "status", "note")]
pm_disp <- .hdr(pm_disp, c(analysis = "Analysis", kind = "Type",
                           proportion_mediated = "Proportion mediated",
                           interval = sprintf("%s CI", .ci_pct_txt(alpha)),
                           status = "Reporting status", note = "Comment"))
pm_foot <- c(sprintf("Proportion mediated on the %s scale, as implemented by the estimator used for the primary analysis.",
                     if (res$scale$ratio) "excess relative risk" else "difference"),
             "NR = not reported.", scale_note)
if (length(mediators) > 1) pm_foot <- c(pm_foot,
  "Mediator-specific proportions mediated are not additive; the joint proportion is estimated in a single joint model and is not the sum of the individual values.")
if (!is.null(joint)) pm_foot <- c(pm_foot, sprintf("Joint row: %s.", joint$estimator))
render_md_table(pm_disp, title = "Table 2. Proportion mediated",
                footnote = paste(pm_foot, collapse = " "), path = tp("proportion_mediated.md"))

# ---- Table 1b (opt-in): the proportion mediated folded into the main table -
# Several published exemplars (see acceptance/exemplars/causal-mediation.md,
# e.g. Gu 2025, PMID 39985035) put total/direct/indirect effects and the
# proportion mediated in ONE table, PM as the last row or column. Table 1
# keeps them apart by design (NEVER 1 above: mixing a proportion into a
# ratio-scale table makes the shared renderer's column header fall back to a
# generic "Estimate (95% CI)"), so this is a SEPARATE, opt-in table built
# entirely in this module (not a change to the _shared renderer or to Table
# 1/2 themselves) that assembles the combined view by hand, with each row
# formatted in its own correct scale (ratio/difference for the effects, a
# percentage for PM) rather than pushed through one shared numeric formatter.
# The proportion-mediated row still honours the withhold guardrail (prints
# "NR" exactly where Table 2 would), so this switch is presentation-only.
if (bool_opt("pm-in-main-table", FALSE)) {
  ct_rows <- list()
  add_ct_row <- function(term, group, estimate_txt, n_txt, p_txt) {
    ct_rows[[length(ct_rows) + 1]] <<- data.frame(
      Term = term, Group = group %||% NA_character_,
      Estimate = estimate_txt, N = n_txt, P = p_txt, stringsAsFactors = FALSE)
  }
  add_ct_effect <- function(r, q, group) {
    row <- eff_row(r, q); if (is.null(row)) return(invisible(NULL))
    add_ct_row(unname(q_labels[[q]]), group,
               format_ci(row$estimate, row$ci_low, row$ci_high, digits = .eff_digits, sep = ", "),
               .n_fmt(r$n), format_p(row$p_value, style = "ama"))
  }
  add_ct_pm <- function(r, group) {
    pm <- eff_row(r, "pm")
    est_txt <- if (isTRUE(r$guard$report))
      sprintf("%s (%s to %s)", .fmt_pct(pm$estimate), .fmt_pct(pm$ci_low), .fmt_pct(pm$ci_high))
    else "NR"
    p_txt <- if (isTRUE(r$guard$report) && is.finite(pm$p_value %||% NA_real_)) format_p(pm$p_value, style = "ama") else "--"
    add_ct_row("Proportion mediated", group, est_txt, .n_fmt(r$n), p_txt)
  }
  for (mv in names(per_mediator)) {
    r <- per_mediator[[mv]]; grp <- if (length(mediators) > 1) L(mv) else NA_character_
    for (q in q_order) add_ct_effect(r, q, grp)
    add_ct_pm(r, grp)
  }
  for (lv in names(strata_fits)) {
    r <- strata_fits[[lv]]; grp <- sprintf("%s = %s", L(strat_var), lv)
    for (q in q_order) add_ct_effect(r, q, grp)
    add_ct_pm(r, grp)
  }
  ct <- do.call(rbind, ct_rows)
  if (length(mediators) <= 1 && !length(strata_fits)) ct$Group <- NULL
  ct <- .hdr(ct, c(Term = "Term", Group = "Group", Estimate = .eff_label, N = "N", P = p_label(.canon_style("ama"))$header))
  render_md_table(ct, title = "Table 1b. Decomposition of the total effect, with the proportion mediated in the same table",
                  footnote = paste(c(scale_note, adj_note, wt_note,
                    "The 'Proportion mediated' row is on a percentage scale, not the ratio/difference scale of the rows above it in this table; NR = not reported (withheld by the same guardrail as Table 2, for the reason given there).",
                    "Produced because --pm-in-main-table was given. Table 1 and Table 2 above are the primary tables and are unchanged by this switch."),
                    collapse = " "),
                  path = tp("effect_decomposition_with_pm.md"))
}

# ---- Table 3: path coefficients (AGReMA Item 18) ---------------------------
path_rows <- list()
for (mv in names(per_mediator)) {
  r <- per_mediator[[mv]]
  if (is.null(r$path)) next
  pp <- r$path
  pp$mediator <- L(mv)
  pp$term <- L(pp$term)
  path_rows[[mv]] <- pp[, c("mediator", "path", "path_label", "term", "estimate", "se", "ci_low", "ci_high", "p_value")]
}
path_tab <- if (length(path_rows)) do.call(rbind, path_rows) else NULL
if (!is.null(path_tab)) {
  rownames(path_tab) <- NULL
  utils::write.csv(path_tab, tp("path_coefficients.csv"), row.names = FALSE)
  ptd <- path_tab
  ptd$estimate <- round(ptd$estimate, 4); ptd$se <- round(ptd$se, 4)
  ptd$interval <- sprintf("%.4f, %.4f", ptd$ci_low, ptd$ci_high)
  ptd$p_value <- vapply(ptd$p_value, format_p, character(1))
  .path_disp <- c(a = "a", b = "b", c_prime = "c'", a_x_m = "a x m")
  ptd$path <- ifelse(ptd$path %in% names(.path_disp), unname(.path_disp[ptd$path]), ptd$path)
  ptd <- ptd[, c("mediator", "path", "path_label", "estimate", "se", "interval", "p_value")]
  ptd <- .hdr(ptd, c(mediator = "Mediator", path = "Path", path_label = "Relationship",
                     estimate = "Coefficient", se = "SE",
                     interval = sprintf("%s CI", .ci_pct_txt(alpha)), p_value = "P"))
  render_md_table(ptd, title = "Table 3. Exposure-mediator and mediator-outcome estimates",
                  footnote = paste("Coefficients are on each model's own link scale (untransformed).",
                                   "AGReMA Item 18 asks for these to be reported in every mediation analysis,",
                                   "because they rest on weaker assumptions than the direct and indirect effects do.",
                                   adj_note),
                  path = tp("path_coefficients.md"))
}

# ---- Table 4: interaction sensitivity --------------------------------------
if (!is.null(emint_tab)) {
  utils::write.csv(emint_tab, tp("emint_sensitivity.csv"), row.names = FALSE)
  ed <- emint_tab
  ed$te <- round(ed$te, 3); ed$direct <- round(ed$direct, 3); ed$indirect <- round(ed$indirect, 3)
  ed$pm <- ifelse(is.na(ed$pm), "NR", sprintf("%.1f%%", 100 * ed$pm))
  ed$pm_ci_low <- NULL; ed$pm_ci_high <- NULL
  ed$conclusion_changed <- ifelse(is.na(ed$conclusion_changed), "--",
                                  ifelse(ed$conclusion_changed, "Yes", "No"))
  ed <- .hdr(ed, c(model = "Outcome model", te = "Total effect", direct = "Direct effect",
                   indirect = "Indirect effect", pm = "Proportion mediated",
                   conclusion_changed = "Conclusion changed"))
  render_md_table(ed, title = "Table 4. With and without the exposure-mediator interaction term",
                  footnote = paste(sprintf("Both models were fitted on the same %s participants.", .n_fmt(prep$n_cc)),
                                   "The last column flags a shift of 10 percentage points or more in the proportion mediated.",
                                   emint_rationale),
                  path = tp("emint_sensitivity.md"))
}

# ---- Table 5: weight sensitivity -------------------------------------------
if (!is.null(weight_sensitivity)) {
  utils::write.csv(weight_sensitivity, tp("weight_sensitivity.csv"), row.names = FALSE)
  ws <- weight_sensitivity
  ws$te <- round(ws$te, 3); ws$direct <- round(ws$direct, 3); ws$indirect <- round(ws$indirect, 3)
  ws$pm <- ifelse(is.na(ws$pm), "NR", sprintf("%.1f%%", 100 * ws$pm))
  ws$weighted <- ifelse(ws$weighted, "Yes", "No")
  ws$direction_consistent <- ifelse(is.na(ws$direction_consistent), "--",
                                    ifelse(ws$direction_consistent, "Yes", "No"))
  ws <- .hdr(ws, c(analysis = "Analysis", weighted = "Weighted", te = "Total effect",
                   direct = "Direct effect", indirect = "Indirect effect",
                   pm = "Proportion mediated", estimator = "Estimator",
                   direction_consistent = "Same direction"))
  wf <- c(weight_statement,
          "The weighted and unweighted rows are different estimators and must not be quoted interchangeably.")
  if (!is.null(w_record)) wf <- c(wf, sprintf("Weights as supplied: min %.4g, max %.4g, mean %.4g. Rescaled to a mean of 1 before use.",
                                              w_record$min[1], w_record$max[1], w_record$mean[1]))
  render_md_table(ws, title = "Table 5. Weighted versus unweighted", footnote = paste(wf, collapse = " "),
                  path = tp("weight_sensitivity.md"))
}

# ---- Table 6: E-values ------------------------------------------------------
if (!is.null(ev_tab)) {
  utils::write.csv(ev_tab, tp("evalue.csv"), row.names = FALSE)
  ed2 <- ev_tab
  ed2$estimate <- round(ed2$estimate, 3)
  ed2$interval <- sprintf("%.3f, %.3f", ed2$ci_low, ed2$ci_high)
  ed2$evalue_point <- round(ed2$evalue_point, 2); ed2$evalue_ci <- round(ed2$evalue_ci, 2)
  ed2$rare_outcome_assumed <- ifelse(is.na(ed2$rare_outcome_assumed), "--",
                                     ifelse(ed2$rare_outcome_assumed, "Yes", "No"))
  ed2 <- ed2[, c("effect", "effect_type", "estimate", "interval", "evalue_point", "evalue_ci", "rare_outcome_assumed")]
  ed2 <- .hdr(ed2, c(effect = "Effect", effect_type = "Scale", estimate = "Estimate",
                     interval = sprintf("%s CI", .ci_pct_txt(alpha)),
                     evalue_point = "E-value (point estimate)",
                     evalue_ci = "E-value (confidence limit)",
                     rare_outcome_assumed = "Rare outcome assumed"))
  evf <- c("evalue_point is the minimum strength of association an unmeasured confounder would need with both the exposure and the outcome to explain away the estimate; evalue_ci is the same quantity for the confidence limit closest to the null -- the confidence-limit value is the one to quote.",
           sprintf("rare_outcome_assumed records the convention used; it was declared explicitly, not inferred. The observed outcome %s was %.1f%%.",
                   of$kind %||% "frequency", 100 * (of$p %||% NA_real_)))
  render_md_table(ed2, title = "Table 6. E-values for unmeasured confounding",
                  footnote = paste(evf, collapse = " "), path = tp("evalue.md"))
}
if (!is.null(med_ev_tab)) {
  utils::write.csv(med_ev_tab, tp("mediational_evalue.csv"), row.names = FALSE)
  md2 <- med_ev_tab
  md2$estimate <- round(md2$estimate, 3); md2$rr_scale_estimate <- round(md2$rr_scale_estimate, 3)
  md2$mediational_evalue_point <- round(md2$mediational_evalue_point, 2)
  md2$mediational_evalue_ci <- round(md2$mediational_evalue_ci, 2)
  md2 <- md2[, c("effect", "estimate", "rr_scale_estimate", "mediational_evalue_point", "mediational_evalue_ci", "assumption_targeted")]
  md2 <- .hdr(md2, c(effect = "Effect", estimate = "Estimate",
                     rr_scale_estimate = "On the risk-ratio scale",
                     mediational_evalue_point = "Mediational E-value (point estimate)",
                     mediational_evalue_ci = "Mediational E-value (confidence limit)",
                     assumption_targeted = "Assumption examined"))
  render_md_table(md2, title = "Table 7. Mediational E-value for unmeasured mediator-outcome confounding",
                  footnote = paste("Approximate bound following Smith LH, VanderWeele TJ. Mediational E-values.",
                                   "Epidemiology 2019;30(6):835-837 (PMID 31348008, DOI 10.1097/EDE.0000000000001064).",
                                   "The two arms of the bound are the confounder-outcome association and the approximate",
                                   "confounder-mediator association. Neither of the estimation packages used here implements this,",
                                   "so it is computed directly from the reported effects after conversion to the risk-ratio scale."),
                  path = tp("mediational_evalue.md"))
}

# ---- Table 8: rare-outcome estimator comparison ----------------------------
if (!is.null(rare_sensitivity)) {
  utils::write.csv(rare_sensitivity, tp("rare_outcome_sensitivity.csv"), row.names = FALSE)
  rs <- rare_sensitivity
  rs$te <- round(rs$te, 3); rs$direct <- round(rs$direct, 3); rs$indirect <- round(rs$indirect, 3)
  rs$pm <- ifelse(is.na(rs$pm), "NR", sprintf("%.1f%%", 100 * rs$pm))
  rs <- .hdr(rs, c(estimator = "Estimator", te = "Total effect", direct = "Direct effect",
                   indirect = "Indirect effect", pm = "Proportion mediated"))
  render_md_table(rs, title = "Table 8. Closed-form versus Monte-Carlo estimator",
                  footnote = sprintf("The outcome %s was %.1f%%, at the edge of the range in which the closed-form decomposition's rare-outcome approximation holds; both estimators are shown so the reader can judge the approximation.",
                                     of$kind %||% "frequency", 100 * (of$p %||% NA_real_)),
                  path = tp("rare_outcome_sensitivity.md"))
}

# ---- Table 9: four-way decomposition ---------------------------------------
if (bool_opt("four-way", FALSE)) {
  src <- if (!is.null(cross_check$cmest)) cross_check$cmest
         else if (identical(primary$engine, "cmaverse")) primary$fit
         else {
           # the four-way decomposition is only produced by the second package,
           # so it needs its own fit when the internal check did not make one
           tryCatch(fit_cmest_one(d, if (is_surv) time_var else outcome_var, exposure, mediators[1], cvar,
                                  yreg, res_mreg <- (mreg_flag %||% infer_mreg(d[[mediators[1]]], mediators[1])),
                                  eventvar = if (is_surv) event_var else NULL, a0 = a0, a1 = a1,
                                  m_cde = primary$m_cde, c_cond = c_cond, interaction = interaction,
                                  alpha = alpha, nboot = min(nboot, 200),
                                  estimation = if (exposure_continuous && interaction) "imputation" else "paramfunc",
                                  inference = if (exposure_continuous && interaction) "bootstrap" else "delta")$fit,
                    error = function(e) NULL)
         }
  fw <- if (!is.null(src)) four_way_table(src) else NULL
  if (!is.null(fw)) {
    utils::write.csv(fw, tp("four_way.csv"), row.names = FALSE)
    fd <- fw; fd$estimate <- round(fd$estimate, 4)
    fd$interval <- sprintf("%.4f, %.4f", fd$ci_low, fd$ci_high)
    fd$p_value <- vapply(fd$p_value, format_p, character(1))
    fd <- .hdr(fd[, c("component", "description", "estimate", "interval", "p_value")],
               c(component = "Component", description = "Meaning", estimate = "Estimate",
                 interval = sprintf("%s CI", .ci_pct_txt(alpha)), p_value = "P"))
    # Same discipline the joint multi-mediator row already uses ("Joint row:
    # <estimator>."): this table is regularly produced by a DIFFERENT
    # estimator from Table 1 (Monte-Carlo/bootstrap here, closed-form/delta
    # there, for a continuous exposure with an interaction term), and the
    # previous acceptance round found the components summing to a total
    # 1.1% away from Table 1's total effect with nothing in the table saying
    # why. The footnote below states which estimator produced THIS table and,
    # when it differs from Table 1's, says explicitly that the two totals
    # need not match to the last digit for that reason.
    fw_est_txt <- if (is.na(four_way_estimator)) ""
      else if (identical(four_way_estimator, primary$estimator))
        sprintf(" Estimated with %s, the same estimator used for Table 1.", four_way_estimator)
      else sprintf(paste0(" Estimated with %s, which is NOT the estimator used for Table 1 (%s); because the two ",
                          "tables use different estimators, the total implied by summing this table's four ",
                          "components need not equal Table 1's total effect exactly."),
                   four_way_estimator, primary$estimator)
    render_md_table(fd,
                    title = "Table 9. Four-way decomposition",
                    footnote = paste0("Excess relative risk attributable to the controlled direct effect, reference interaction, ",
                                     "mediated interaction and pure indirect effect; the four components sum to the total excess ",
                                     "relative risk as estimated by this table.", fw_est_txt, " ", scale_note),
                    path = tp("four_way.md"))
  }
}

# ---- Table S1: legacy comparison (supplementary only) ----------------------
if (!is.null(legacy)) {
  utils::write.csv(legacy$steps, tp("legacy_baron_kenny.csv"), row.names = FALSE)
  ls_ <- legacy$steps
  ls_$estimate <- round(ls_$estimate, 4); ls_$se <- round(ls_$se, 4)
  ls_$interval <- sprintf("%.4f, %.4f", ls_$ci_low, ls_$ci_high)
  ls_$p_value <- vapply(ls_$p_value, format_p, character(1))
  pr <- legacy$product
  pr$estimate <- round(pr$estimate, 4)
  pr$interval <- ifelse(is.na(pr$ci_low), "--", sprintf("%.4f, %.4f", pr$ci_low, pr$ci_high))
  pr$p_value <- vapply(pr$p_value, format_p, character(1))
  .lg_disp <- c(c = "c", a = "a", b = "b", c_prime = "c'")
  ls_$path <- ifelse(ls_$path %in% names(.lg_disp), unname(.lg_disp[ls_$path]), ls_$path)
  render_md_table(.hdr(ls_[, c("path", "description", "estimate", "se", "interval", "p_value")],
                       c(path = "Path", description = "Relationship", estimate = "Coefficient",
                         se = "SE", interval = sprintf("%s CI", .ci_pct_txt(alpha)), p_value = "P")),
                  title = "Supplementary Table S1. Traditional causal-steps decomposition",
                  footnote = paste("Supplementary material only. These coefficients are on a different scale from the",
                                   "counterfactual estimates in Table 1 and must never be placed in the same table as them.",
                                   "The traditional approaches are valid under restricted conditions -- linear models without",
                                   "exposure-mediator interaction -- whereas the counterfactual estimates reported in the main",
                                   "analysis remain valid under general model specifications and make the required causal",
                                   "assumptions explicit (AGReMA, PMID 34546296)."),
                  path = tp("legacy_baron_kenny.md"))
  render_md_table(.hdr(pr[, c("quantity", "estimate", "interval", "p_value", "method")],
                       c(quantity = "Quantity", estimate = "Estimate",
                         interval = sprintf("%s CI", .ci_pct_txt(alpha)), p_value = "P",
                         method = "Method")),
                  title = "Supplementary Table S1b. Product of coefficients and Sobel test",
                  footnote = "The bootstrap interval for the coefficient product is the recommended test; the Sobel statistic is reported alongside it for readers who expect it.",
                  path = tp("legacy_product_test.md"))
}

# ---- figures ----------------------------------------------------------------
try(draw_dag(res, fp("dag.png")), silent = TRUE)
try(draw_dag(res, fp("dag.pdf")), silent = TRUE)
try(draw_path_diagram(res, primary, fp("path_diagram.png")), silent = TRUE)
try(draw_path_diagram(res, primary, fp("path_diagram.pdf")), silent = TRUE)

if (length(mediators) > 1 || length(strata_fits) > 1) {
  fet <- new_effect_table()
  if (length(mediators) > 1) {
    for (mv in names(per_mediator)) {
      r <- per_mediator[[mv]]; row <- eff_row(r, indirect_q)
      pmv <- eff_row(r, "pm")
      fet <- add_effect_rows(fet, term = L(mv), analysis_id = "mediator_forest",
                             effect_type = r$scale$effect_type, estimate = row$estimate,
                             ci_low = row$ci_low, ci_high = row$ci_high, ci_level = 1 - alpha,
                             p_value = row$p_value, n_unweighted = r$n,
                             stratum_var = "mediator", stratum = L(mv),
                             notes = if (isTRUE(r$guard$report)) sprintf("PM %.1f%%", 100 * pmv$estimate) else "PM not reported",
                             model_spec_hash = model_spec_hash, validate = FALSE)
    }
  } else {
    for (lv in names(strata_fits)) {
      r <- strata_fits[[lv]]; row <- eff_row(r, indirect_q); pmv <- eff_row(r, "pm")
      fet <- add_effect_rows(fet, term = lv, analysis_id = "stratum_forest",
                             effect_type = r$scale$effect_type, estimate = row$estimate,
                             ci_low = row$ci_low, ci_high = row$ci_high, ci_level = 1 - alpha,
                             p_value = row$p_value, n_unweighted = r$n,
                             stratum_var = strat_var, stratum = lv,
                             notes = if (isTRUE(r$guard$report)) sprintf("PM %.1f%%", 100 * pmv$estimate) else "PM not reported",
                             model_spec_hash = model_spec_hash, validate = FALSE)
    }
  }
  ff <- try(forest_plot(fet, preset = "subgroup", ratio = res$scale$ratio,
                        effect_label = sprintf("%s (%s CI)", res$indirect_label, .ci_pct_txt(alpha)),
                        title = sprintf("Indirect effect of %s on %s", L(exposure), L(outcome_var)),
                        footnote = paste(c(scale_note, adj_note, wt_note,
                                           "Each row is a separate model; the proportion mediated shown alongside each row cannot be added across rows."),
                                         collapse = "\n")), silent = TRUE)
  if (!inherits(ff, "try-error")) {
    try(save_forest(ff, fp("mediator_forest.png")), silent = TRUE)
    try(save_forest(ff, fp("mediator_forest.pdf")), silent = TRUE)
    utils::write.csv(fet, tp("mediator_forest_data.csv"), row.names = FALSE)
  }
}

# ---- QC + AGReMA ------------------------------------------------------------
writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks, file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)
agrema_mode <- opt[["agrema"]] %||% "short"
chk <- agrema_checklist(list(dag_written = TRUE, path_table_written = !is.null(path_tab)), mode = agrema_mode)
writeLines(enc2utf8(render_agrema_md(chk, agrema_mode)),
           file.path(outdir, "qc", paste0(prefix, "_agrema_checklist.md")), useBytes = TRUE)
utils::write.csv(chk, file.path(outdir, "qc", paste0(prefix, "_agrema_checklist.csv")), row.names = FALSE)

# ---- drafts -----------------------------------------------------------------
hdr <- c(sprintf("# Mediation analysis draft -- %s", prefix), "",
         "Numbers below come straight from the fitted models. Edit the wording freely, but re-run",
         "rather than retype if any estimate changes.", "")
if (blocked) {
  writeLines(enc2utf8(c(hdr, "## DRAFT WITHHELD", "",
                        "A blocking guardrail triggered (see the guardrail report) and no override was given.",
                        "Methods, Results and Limitations are not included. Address the finding, or re-run with --force.")),
             dp("draft.md"), useBytes = TRUE)
  writeLines("Draft withheld: a blocking guardrail triggered. See qc/.", dp("methods.md"))
  writeLines("Draft withheld: a blocking guardrail triggered. See qc/.", dp("results.md"))
  writeLines("Draft withheld: a blocking guardrail triggered. See qc/.", dp("limitations.md"))
} else {
  writeLines(enc2utf8(c("## Methods", "", methods_txt)), dp("methods.md"), useBytes = TRUE)
  writeLines(enc2utf8(c("## Results", "", results_txt)), dp("results.md"), useBytes = TRUE)
  writeLines(enc2utf8(c("## Limitations", "", limits_txt)), dp("limitations.md"), useBytes = TRUE)
  body <- c(hdr, "## Methods", "", methods_txt, "", "## Results", "", results_txt,
            "", "## Limitations", "", limits_txt,
            "", "## Figure legend -- assumed causal model", "", dag_legend_txt)
  if (!is.null(path_legend_txt)) body <- c(body, "", "## Figure legend -- path diagram", "", path_legend_txt)
  if (length(mediators) > 1 || length(strata_fits) > 1) body <- c(body, "", "## Figure legend -- indirect-effect figure", "", legend_txt)
  if (identical(lang, "cn") || identical(lang, "both")) body <- c(body, "", "## Chinese summary", "", results_cn(res))
  writeLines(enc2utf8(body), dp("draft.md"), useBytes = TRUE)
}

# ---- provenance -------------------------------------------------------------
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
.sq <- function(s) sprintf("'%s'", gsub("'", "''", s, fixed = TRUE))
.lst <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .sq, character(1)), collapse = ", "))
spec_used <- c(
  "# Replayable spec for this run, in the shared spec.yaml schema.",
  "# The shared schema cannot yet express the exposure contrast (a0/a1), the engine,",
  "# the interaction switch, the mediator model, --m-cde, --design, --outcome-rare or",
  "# --stratify-by. Re-supply those as CLI flags alongside --spec; a CLI flag always",
  "# overrides the spec, so that combination is a complete replay.",
  sprintf("data: %s", .sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  sprintf("exposure: {var: %s, type: %s}", .sq(exposure), .sq(if (exposure_continuous) "continuous" else "categorical")),
  sprintf("outcome: {var: %s, type: %s%s}", .sq(outcome_var),
          .sq(if (is_surv) "cox" else if (yreg == "logistic") "logistic" else if (yreg == "linear") "linear" else "poisson"),
          if (is_surv) sprintf(", time: %s, event: %s", .sq(time_var), .sq(event_var)) else ""),
  sprintf("mediators: %s", .lst(mediators)),
  "models:",
  paste0("  ", primary_tier, ": {covars: ", .lst(covars), "}"),
  if (!is.null(weights_var)) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}",
                                     .sq(weights_var), .sq(svy_strata %||% ""), .sq(svy_psu %||% ""),
                                     if (svy_nest) "true" else "false") else "survey: {}",
  sprintf("output: {outdir: %s, prefix: %s, lang: %s, seed: %d}", .sq(outdir), .sq(prefix), .sq(lang), seed),
  "",
  sprintf("# engine: %s", engine),
  sprintf("# estimator: %s", primary$estimator),
  sprintf("# contrast: a0 = %.10g, a1 = %.10g%s", a0, a1, if (nzchar(contrast_desc)) sprintf(" (%s)", contrast_desc) else ""),
  sprintf("# em_interaction: %s", tolower(as.character(interaction))),
  sprintf("# m_cde rule: %s (value %.10g)", m_cde_rule, primary$m_cde),
  sprintf("# model_spec_hash: %s", model_spec_hash),
  sprintf("# force_override_used: %s", tolower(as.character(force))),
  sprintf("# force_rare_override_used: %s", tolower(as.character(forced_rare))))
if (!is.null(w_record)) {
  spec_used <- c(spec_used, "# survey weight rescaling:",
                 sprintf("#   %-22s min %.6g  max %.6g  mean %.6g  sum %.6g",
                         w_record$stage, w_record$min, w_record$max, w_record$mean, w_record$sum))
}
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))
if (!is.null(cross_check$table)) {
  utils::write.csv(cross_check$table, file.path(outdir, "provenance", paste0(prefix, "_engine_crosscheck.csv")), row.names = FALSE)
}

results_json <- list(
  exposure = exposure, mediators = mediators, outcome = outcome_var, outcome_model = yreg,
  engine = engine, estimator_kind = estimator_kind, effect_type = res$scale$effect_type,
  a0 = a0, a1 = a1, em_interaction = interaction,
  n_total = prep$n_total, n_analysed = prep$n_cc, n_excluded = prep$n_dropped,
  total_effect = eff_row(primary, "te")$estimate,
  direct_effect = eff_row(primary, direct_q)$estimate,
  indirect_effect = eff_row(primary, indirect_q)$estimate,
  # Always the actual point estimate/interval, whether or not the guardrail
  # reports it in the rendered tables/drafts -- `proportion_mediated_reported`
  # and `_status` are the fields that say whether the number below was judged
  # fit for a manuscript; a withheld PM is no longer indistinguishable in
  # this file from one that was never computed (round-2 acceptance audit).
  proportion_mediated = eff_row(primary, "pm")$estimate,
  proportion_mediated_ci_low = eff_row(primary, "pm")$ci_low,
  proportion_mediated_ci_high = eff_row(primary, "pm")$ci_high,
  proportion_mediated_reported = isTRUE(primary$guard$report),
  proportion_mediated_status = primary$guard$status,
  cross_check_ran = isTRUE(cross_check$ran),
  cross_check_max_rel_diff = if (!is.null(cross_check$table)) max(cross_check$table$rel_diff, na.rm = TRUE) else NA_real_,
  qc_triggered = n_trig, qc_blocking_triggered = n_block, draft_blocked = blocked,
  force_override = force, model_spec_hash = model_spec_hash)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
             file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read qc/%s_qc.md first, then draft/%s_draft.md.", prefix, prefix)

ms_content_finish()
