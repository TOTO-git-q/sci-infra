#!/usr/bin/env Rscript
# run_longitudinal.R -- one-command longitudinal group x time workflow:
# trial MMRM / cohort LMM / GEE / survey-weighted GEE, estimated marginal
# means, a per-timepoint difference table, a group-by-time interaction test,
# an LC-01/LC-03..LC-10 QC guardrail report, and Methods/Results drafts.
#
# Usage (direct CLI, trial):
#   Rscript run_longitudinal.R --data trial.csv --design trial \
#     --outcome madrs --subject usubjid --time avisit --group trt \
#     --baseline base --baseline-handling ancova --outdir out/
#
# Usage (direct CLI, cohort):
#   Rscript run_longitudinal.R --data cohort.csv --design cohort \
#     --outcome y --subject id --time visit --group grp --outdir out/
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "survey_design.R"))
  source(file.path(here, "longitudinal_core.R"))
  source(file.path(here, "longitudinal_glmm.R"))
  source(file.path(here, "longitudinal_qc.R"))
  source(file.path(here, "longitudinal_report.R"))
  library(mmrm); library(lme4); library(lmerTest); library(nlme)
  library(emmeans); library(geepack); library(clubSandwich)
}))

# ------------------------------------------------------------ arg parsing ----
parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "=")
      i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- argv[i + 1]; i <- i + 2
    } else { out[[key]] <- "TRUE"; i <- i + 1 }
  }
  out
}

# .lc_read_spec(): a deliberately standalone spec.yaml reader for this module.
# _shared/scripts/spec.R's validate_spec()/spec_to_args() do NOT accept this
# module's fields yet (rejects a top-level 'longitudinal' key, outcome.type
# outside cox/logistic/linear/poisson, and outcome.subject) -- confirmed by
# running P0's own worked spec.yaml example against it
# (P2-longitudinal-change.md sec 14.6 open_issue #2, itself read-only per
# this module's house rules: _shared is read-only, suspected bugs there are
# recorded as open_issues, not patched locally). Rather than block on a
# _shared change, this reads the YAML directly (bypassing validate_spec()
# entirely) and only understands the keys this module actually uses. A
# --spec run therefore is NOT validated by the shared schema layer; every
# field below still goes through this file's own --xxx validation once
# merged into `opt`, same as a CLI-only run.
.lc_read_spec <- function(path) {
  if (!file.exists(path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", path), call. = FALSE)
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("MS_MISSING_DEPENDENCY: package 'yaml' could not be found (install.packages('yaml')).", call. = FALSE)
  }
  spec <- tryCatch(yaml::read_yaml(path), error = function(e)
    stop(sprintf("MS_YAML_PARSE_ERROR: %s (%s)", path, conditionMessage(e)), call. = FALSE))
  # .lc_str(): a value expected to be a column/level NAME that came out of
  # YAML parsing as a logical is a strong, specific signal of YAML 1.1's
  # bareword-boolean gotcha (y/Y/yes/Yes/YES/n/N/no/... all parse to
  # TRUE/FALSE unless quoted) -- assoc-workflow's spec_used.yaml writer
  # (run_assoc.R BUG HISTORY M6) hit exactly this with an outcome column
  # literally named "y" or "n". Rather than silently carry a TRUE/FALSE
  # forward into --outcome/--subject/etc. (which then fails many steps later
  # as a confusing "MS_MISSING_COLUMNS: TRUE"), fail loudly HERE with the
  # actual fix.
  .lc_str <- function(x, field) {
    if (is.null(x)) return(NULL)
    if (is.logical(x)) {
      stop(sprintf("MS_YAML_PARSE_ERROR: spec field '%s' parsed as a YAML boolean (%s), not a string. This is almost always YAML 1.1's bareword-boolean rule (y/Y/yes/n/N/no/on/off/true/false all parse as booleans unless quoted) firing on a column literally named 'y'/'n'/etc. Quote the value in the YAML file, e.g. var: '%s'.",
                   field, x, tolower(as.character(x))), call. = FALSE)
    }
    as.character(x)
  }
  out <- list()
  if (!is.null(spec$data)) out$data <- .lc_str(spec$data, "data")
  oc <- spec$outcome %||% list()
  if (!is.null(oc$var)) out$outcome <- .lc_str(oc$var, "outcome.var")
  if (!is.null(oc$time)) out$time <- .lc_str(oc$time, "outcome.time")
  if (!is.null(oc$subject)) out$subject <- .lc_str(oc$subject, "outcome.subject")
  if (!is.null(oc$type)) out[["outcome-type"]] <- .lc_str(oc$type, "outcome.type")
  ex <- spec$exposure %||% list()
  if (!is.null(ex$var)) out$group <- .lc_str(ex$var, "exposure.var")
  if (!is.null(ex$ref)) out[["group-ref"]] <- as.character(ex$ref)
  lc <- spec$longitudinal %||% list()
  for (nm in c("design", "engine", "covariance", "random_effects", "baseline",
              "baseline_by_time", "outcome_scale", "multiplicity", "interaction_gate",
              "random", "nagq", "offset", "family")) {
    if (!is.null(lc[[nm]])) out[[gsub("_", "-", nm, fixed = TRUE)]] <- as.character(lc[[nm]])
  }
  if (!is.null(lc$time_type)) out[["time-type"]] <- lc$time_type
  if (!is.null(lc$baseline_handling)) out[["baseline-handling"]] <- lc$baseline_handling
  if (!is.null(lc$df_method)) out[["df-method"]] <- lc$df_method
  if (!is.null(lc$gee) && !is.null(lc$gee$corstr)) out[["gee-corstr"]] <- lc$gee$corstr
  if (!is.null(lc$gee) && !is.null(lc$gee$small_cluster_correction)) out[["gee-small-cluster-correction"]] <- lc$gee$small_cluster_correction
  # time_levels round-trip: the writer emits it as a YAML list
  # (longitudinal.time_levels: [...]); this reader previously did not look
  # for that key at all, so a hand-written or emitted `time_levels:` was
  # silently ignored and any --time needing it (non-numeric/Date/ordered-
  # factor) hard-errored MS_TIME_ORDER_UNSPECIFIED on replay.
  if (!is.null(lc$time_levels)) {
    tl <- lc$time_levels
    if (is.list(tl)) tl <- unlist(tl)
    out[["time-levels"]] <- paste(vapply(tl, function(x) .lc_str(x, "longitudinal.time_levels"), character(1)), collapse = ",")
  }
  # The four reader-facing label fields, and --alpha (below, under output),
  # were likewise accepted by no key this reader understood -- a spec-file
  # replay of a labelled/non-default-alpha run always silently reverted to
  # the raw column names and alpha=0.05.
  for (nm in c("outcome_label", "group_label", "time_label", "baseline_label")) {
    if (!is.null(lc[[nm]])) out[[gsub("_", "-", nm, fixed = TRUE)]] <- .lc_str(lc[[nm]], sprintf("longitudinal.%s", nm))
  }
  models <- spec$models %||% list()
  if (!is.null(models$model3)) {
    cv <- if (is.list(models$model3)) models$model3$covars else models$model3
    if (length(cv)) out$covars <- paste(cv, collapse = ",")
  }
  sv <- spec$survey %||% list()
  if (!is.null(sv$weights)) out$weights <- sv$weights
  if (!is.null(sv$strata)) out[["svy-strata"]] <- sv$strata
  if (!is.null(sv$psu)) out[["svy-psu"]] <- sv$psu
  outp <- spec$output %||% list()
  if (!is.null(outp$outdir)) out$outdir <- outp$outdir
  if (!is.null(outp$prefix)) out$prefix <- outp$prefix
  if (!is.null(outp$lang)) out$lang <- outp$lang
  if (!is.null(outp$seed)) out$seed <- as.character(outp$seed)
  if (!is.null(outp$alpha)) out$alpha <- as.character(outp$alpha)
  out
}

USAGE <- "
Longitudinal group x time workflow (medstat / longitudinal-change skill)

Required (or supply --spec instead)
  --data PATH             CSV (or .rds), long format (one row per subject x timepoint)
  --outcome NAME          the repeated outcome column
  --subject NAME          participant id column (must repeat across timepoints)
  --time NAME             timepoint column (a factor level or a numeric/date-like value)
  --group NAME            the group/treatment column
  --design trial|cohort   no default -- decides 9 other defaults at once (see SKILL.md)
  --time-levels a,b,c     required whenever --time is not numeric/Date/an ordered factor (e.g. an
                          ADaM-style AVISIT column, 'Week 2,Week 4,Week 6,Week 12') -- gives the
                          chronological order explicitly. This engine refuses
                          (MS_TIME_ORDER_UNSPECIFIED) rather than silently sorting a non-numeric
                          --time column alphabetically, even in the case where the alphabetical
                          order and the chronological order happen to coincide

Trial-only
  --baseline NAME               baseline value of the outcome (a column present on every row)
  --baseline-handling ancova|none   no default when --design trial (MS_MISSING_BASELINE_HANDLING)
  --baseline-by-time true|false     baseline x visit interaction (default true)
  --covariance us|toeph|csh|ar1h|toep|ad|adh|cs|ar1   starting covariance structure (default us)

Cohort-only
  --baseline-handling ancova|none   default 'none' (P2 sec 6.5: RCT baseline rules do not transfer)
  --random-effects auto|intercept|intercept_slope   default auto (see SKILL.md decision table)

Shared
  --time-type factor|continuous   default factor
  --outcome-type continuous|binary|count   default continuous. binary/count are fit by --engine gee /
                                  svyglm (population-averaged OR/IRR) or by --engine glmm
                                  (subject-specific, conditional OR/IRR); --engine mmrm/lmer refuses a
                                  non-continuous outcome (MS_NOT_IMPLEMENTED), and so does an
                                  --engine-less binary/count run (it needs an explicit choice
                                  between the two interpretations)
  --engine mmrm|lmer|gee|svyglm|glmm   default: trial->mmrm, cohort->lmer (forced svyglm if --weights given)
  --df-method Kenward-Roger|Satterthwaite|Residual|Between-Within
                                  default: trial->Kenward-Roger, cohort->Satterthwaite
  --covars a,b,c                 additional adjustment covariates (constant per subject)
  --group-ref LEVEL              reference level for --group
  --multiplicity none|bonferroni|holm|sidak   default none (across all timepoints jointly)
  --outcome-label TEXT --group-label TEXT --time-label TEXT --baseline-label TEXT
                                  reader-facing labels for Methods/Results/figure text; each
                                  defaults to the matching --outcome/--group/--time/--baseline
                                  column name if not given

GEE-only
  --gee-corstr exchangeable|ar1|unstructured|independence   default exchangeable
  --gee-small-cluster-correction auto|CR2|none               default auto (<40 clusters -> CR2)

GLMM-only (--engine glmm: subject-specific / conditional OR or IRR, binary or count outcome)
  --random intercept|slope   random intercept per subject (default) or intercept + random time
                             slope with unstructured correlation (needs >= 3 timepoints)
  --nagq N                   adaptive Gauss-Hermite nodes (default 1 = Laplace; >1 only for a
                             random-intercept model: more accurate for binary outcomes with few
                             events per subject, slower)
  --family poisson|nbinom2   count outcomes only (default poisson; nbinom2 needs glmmTMB)
  --offset NAME              count outcomes only: column holding a positive exposure (e.g.
                             person-time); the engine uses log(exposure) as an offset
  (survey flags with --engine glmm are refused: MS_NOT_IMPLEMENTED)

Complex survey design (all three or none; forces --engine svyglm)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false   PSU nested in strata (default true when survey given)

QC override
  --force   produce the draft even if a high-severity QC rule blocked it (recorded in provenance/)

Input via spec.yaml instead of the flags above
  --spec PATH   read directly by this file (NOT by _shared/scripts/spec.R -- see the
                comment over .lc_read_spec() in this file for why); any flag also given
                on the command line overrides the spec's value

Output
  --outdir PATH     output directory (default ./longitudinal_output)
  --prefix TEXT     filename prefix (default 'lc')
  --lang en         English only (P2-longitudinal-change.md sec 11's landing rule); any
                    other value is rejected rather than silently producing English anyway
  --alpha A         significance level (default 0.05); changes the CI width (every summary()
                    call is re-run at level = 1 - alpha) AND every CI-percentage label to match,
                    and drives the 'statistically significant' wording in Results and rule LC-05
  --seed N          random seed (default 20250813)
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]]))
    stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
  map <- character(0)
  if (!is.null(opt[["labels-file"]])) {
    d <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE, check.names = FALSE)
    key <- if ("variable" %in% names(d)) "variable" else "key"
    if (!all(c(key, "label") %in% names(d)) || anyNA(d[,c(key,"label")]) || anyDuplicated(d[[key]]))
      stop("MS_INVALID_PARAMETER: labels CSV needs unique variable (or key),label rows.", call. = FALSE)
    map <- stats::setNames(as.character(d$label), as.character(d[[key]]))
  } else if (!is.null(opt[["labels"]])) {
    parts <- strsplit(opt[["labels"]], ";", fixed = TRUE)[[1L]]
    for (part in parts) {
      at <- regexpr("=", part, fixed = TRUE)[1L]
      if (at < 2L) stop("MS_INVALID_PARAMETER: --labels uses key=Label;key=Label.", call. = FALSE)
      key <- trimws(substr(part,1L,at-1L)); value <- trimws(substring(part,at+1L))
      if (!nzchar(value) || key %in% names(map)) stop("MS_INVALID_PARAMETER: labels must be nonempty and unique.", call. = FALSE)
      map[[key]] <- value
    }
  }
  key <- opt[["outcome"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("outcome" %in% names(map)) map[["outcome"]] else NULL
  if (is.null(opt[["outcome-label"]]) && !is.null(label)) opt[["outcome-label"]] <- label
  key <- opt[["group"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("group" %in% names(map)) map[["group"]] else NULL
  if (is.null(opt[["group-label"]]) && !is.null(label)) opt[["group-label"]] <- label
  key <- opt[["time"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("time" %in% names(map)) map[["time"]] else NULL
  if (is.null(opt[["time-label"]]) && !is.null(label)) opt[["time-label"]] <- label
  key <- opt[["baseline"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("baseline" %in% names(map)) map[["baseline"]] else NULL
  if (is.null(opt[["baseline-label"]]) && !is.null(label)) opt[["baseline-label"]] <- label
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --baseline VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --baseline-by-time true|false  Explicit value; a bare switch means true.\n  --baseline-handling VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --baseline-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariance VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --df-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --engine-less VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --family VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --gee-corstr VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --gee-small-cluster-correction VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --group VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --group-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --group-ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --multiplicity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nagq VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --offset VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --random VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --random-effects VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --subject VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-levels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt_spec <- .lc_read_spec(opt_cli[["spec"]])
  opt <- utils::modifyList(opt_spec, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

# --design gets its OWN dedicated error code (MS_MISSING_DESIGN), whether
# the flag is absent entirely or present with an invalid value -- P2 sec 1.3
# specifically names this the field that "must throw MS_MISSING_DESIGN if
# missing", not a generic MS_INVALID_PARAMETER, because it alone decides 9
# other defaults (baseline handling, random-effects structure, df method,
# covariance structure, ...), so a wrong guess here silently wrongs half the
# run. It is therefore checked and reported BEFORE the generic
# required-argument sweep below, not folded into it.
if (is.null(opt[["design"]]) || !opt[["design"]] %in% c("trial", "cohort")) {
  cat(USAGE)
  stop(sprintf("MS_MISSING_DESIGN: --design must be 'trial' or 'cohort', got '%s'. This is a required, no-default field (P2-longitudinal-change.md sec 1.3): it alone decides 9 other defaults (baseline handling, random-effects structure, df method, covariance structure, ...), so a wrong guess here silently wrongs half the run.", opt[["design"]] %||% "(missing)"), call. = FALSE)
}

need <- c("data", "outcome", "subject", "time", "group")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}
design <- opt[["design"]]

lang <- opt[["lang"]] %||% "en"
if (!identical(lang, "en")) {
  stop(sprintf("MS_INVALID_PARAMETER: --lang '%s' is not supported. This module's deliverables are English-only by house rule (P2-longitudinal-change.md sec 11); --lang exists for interface parity with the rest of the suite and currently only accepts 'en'.", lang), call. = FALSE)
}

outdir <- opt[["outdir"]] %||% "longitudinal_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}
prefix <- opt[["prefix"]] %||% "lc"
ms_run_start(outdir, prefix, module = "longitudinal-change")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"longitudinal-change",outdir,prefix)
alpha  <- as.numeric(opt[["alpha"]] %||% 0.05)
seed   <- as.numeric(opt[["seed"]] %||% 20250813)
set.seed(seed)

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

outcome_var <- opt[["outcome"]]; subject_var <- opt[["subject"]]; time_var <- opt[["time"]]; group_var <- opt[["group"]]
for (cn in c(outcome_var, subject_var, time_var, group_var)) {
  if (!cn %in% names(dat)) stop(sprintf("MS_MISSING_COLUMNS: %s", cn), call. = FALSE)
}
check_longitudinal(dat, subject_var)

# --time-levels: required whenever --time cannot be trusted to sort itself
# chronologically. sort(unique(...)) on a character/factor --time column
# (an ADaM-style AVISIT is the canonical case; SKILL.md's own example uses
# it) orders alphabetically -- "Week 12" before "Week 2" -- which silently
# corrupts the trajectory figure/table row order, the monotone-dropout
# classification (the sole input to the geepack segfault guard, rule
# LC-06), and .lc_time_c. Rather than guess right most of the time and be
# silently, catastrophically wrong the rest of the time, this is a hard
# stop unless the caller either supplies the order explicitly or the column
# is already something that DOES sort correctly on its own (numeric, Date/
# POSIXct, or an already-ordered factor).
time_levels_arg <- csv_list(opt[["time-levels"]])
.time_col_raw <- dat[[time_var]]
.time_self_orders <- is.numeric(.time_col_raw) || inherits(.time_col_raw, c("Date", "POSIXct", "POSIXt")) || is.ordered(.time_col_raw)
if (!length(time_levels_arg) && !.time_self_orders) {
  stop(sprintf(
    "MS_TIME_ORDER_UNSPECIFIED: --time '%s' is not numeric/Date/an ordered factor (sample values: %s), so this engine cannot infer a chronological order for it -- sorting alphabetically would silently misorder something like 'Week 12' before 'Week 2'. Pass --time-levels with the timepoints in chronological order (e.g. --time-levels 'Week 2,Week 4,Week 6,Week 12'), or recode --time to a numeric or ordered-factor value yourself.",
    time_var, paste(utils::head(sort(unique(as.character(.time_col_raw))), 6), collapse = ", ")), call. = FALSE)
}
time_levels_opt <- if (length(time_levels_arg)) time_levels_arg else NULL

baseline_var <- opt[["baseline"]]
time_type <- opt[["time-type"]] %||% "factor"
outcome_type <- opt[["outcome-type"]] %||% "continuous"
covars <- csv_list(opt[["covars"]])

outcome_label  <- opt[["outcome-label"]] %||% outcome_var
group_label    <- opt[["group-label"]] %||% group_var
time_label     <- opt[["time-label"]] %||% time_var
baseline_label <- opt[["baseline-label"]] %||% (baseline_var %||% "")

baseline_handling <- opt[["baseline-handling"]]
if (identical(design, "trial") && is.null(baseline_handling)) {
  stop("MS_MISSING_BASELINE_HANDLING: --baseline-handling is required when --design trial (ancova or none), no default (P2-longitudinal-change.md sec 6.6). Trial baseline handling is the ONE choice in this module that can flip the sign of the treatment effect under baseline imbalance -- see SKILL.md.", call. = FALSE)
}
baseline_handling <- baseline_handling %||% "none"
if (!baseline_handling %in% c("ancova", "none")) {
  if (identical(baseline_handling, "clda")) {
    stop("MS_NOT_IMPLEMENTED: --baseline-handling clda is not automated in this engine version (constrained LDA needs the baseline value stacked into the outcome vector as an additional timepoint with no group main effect, a materially different model build than ANCOVA -- P2-longitudinal-change.md sec 6.4). Use --baseline-handling ancova (numerically similar, and the report's own literature review found cLDA's claimed efficiency edge did not replicate, sec 6.4). Recorded as an open issue for a future version.", call. = FALSE)
  }
  stop(sprintf("MS_INVALID_PARAMETER: --baseline-handling must be 'ancova' or 'none', got '%s'.", baseline_handling), call. = FALSE)
}
if (identical(baseline_handling, "ancova") && is.null(baseline_var)) {
  stop("MS_INVALID_PARAMETER: --baseline-handling ancova requires --baseline NAME (the column carrying each subject's baseline outcome value).", call. = FALSE)
}
baseline_by_time <- if (is.null(opt[["baseline-by-time"]])) TRUE else tolower(opt[["baseline-by-time"]]) %in% c("true", "1", "yes")

weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
n_svy_given <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy_given > 0 && n_svy_given < 3) {
  stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given. A declared complex survey design must be complete (all three) or absent (all three).", call. = FALSE)
}
svy_nest <- if (n_svy_given == 3) tolower(opt[["nest"]] %||% "true") %in% c("true", "1", "yes") else TRUE
is_survey <- n_svy_given == 3

engine <- opt[["engine"]]
if (is_survey && identical(engine, "glmm")) {
  stop("MS_NOT_IMPLEMENTED: --engine glmm cannot be combined with a complex survey design (--weights/--svy-strata/--svy-psu): this module has no design-weighted GLMM. A declared survey design is fitted by --engine svyglm (population-averaged); drop --engine glmm to get it.", call. = FALSE)
}
if (is_survey) {
  if (!is.null(engine) && !identical(engine, "svyglm")) {
    msg("[note] --engine %s overridden to svyglm because a complex survey design was declared.", engine)
  }
  engine <- "svyglm"
}
engine <- engine %||% if (identical(design, "trial")) "mmrm" else "lmer"

covariance <- opt[["covariance"]] %||% "us"
df_method <- opt[["df-method"]] %||% if (identical(design, "trial")) "Kenward-Roger" else "Satterthwaite"
random_effects <- opt[["random-effects"]] %||% "auto"
multiplicity <- opt[["multiplicity"]] %||% "none"
gee_corstr <- opt[["gee-corstr"]] %||% "exchangeable"
gee_cc <- opt[["gee-small-cluster-correction"]] %||% "auto"
group_ref <- opt[["group-ref"]]
force <- .ms_cli_bool(opt[["force"]])

family_obj <- switch(outcome_type, continuous = stats::gaussian(), binary = stats::binomial(), count = stats::poisson(),
                     stop(sprintf("MS_INVALID_PARAMETER: --outcome-type must be continuous/binary/count, got '%s'.", outcome_type), call. = FALSE))

# WP-N6: the subject-specific GLMM route's own flags, validated before anything
# is fitted or written.
glmm_random_arg <- opt[["random"]]; glmm_nagq_arg <- opt[["nagq"]]
glmm_offset_arg <- opt[["offset"]]; glmm_family_arg <- opt[["family"]]
glmm_validated <- NULL
if (identical(engine, "glmm")) {
  glmm_validated <- tryCatch(
    lc_glmm_validate(outcome_type, random = glmm_random_arg, nagq = glmm_nagq_arg, offset = glmm_offset_arg,
                     family = glmm_family_arg, time_type = time_type, random_effects = opt[["random-effects"]]),
    error = function(e) stop(conditionMessage(e), call. = FALSE))
} else {
  tryCatch(lc_glmm_check_flags_non_glmm(engine, random = glmm_random_arg, nagq = glmm_nagq_arg,
                                        offset = glmm_offset_arg, family = glmm_family_arg),
           error = function(e) stop(conditionMessage(e), call. = FALSE))
}

if (!is.null(group_ref)) {
  dat[[group_var]] <- stats::relevel(factor(dat[[group_var]]), ref = group_ref)
} else {
  dat[[group_var]] <- factor(dat[[group_var]])
}

msg("[1/8] preparing the analysis set (subject-level covariate completeness; row-level outcome completeness)")
prep <- prep_longitudinal(dat, subject = subject_var, time = time_var, outcome = outcome_var,
                          group = group_var, baseline = if (identical(baseline_handling, "ancova")) baseline_var else NULL,
                          covars = covars, time_levels = time_levels_opt)
msg("      subjects: %d used / %d total (%d dropped) ; rows: %d used / %d total ; K = %d timepoints ; missingness = %s",
    prep$n_subjects_used, prep$n_subjects_total, prep$n_subjects_dropped,
    prep$n_rows_used, prep$n_rows_total, prep$k_time, if (prep$monotone) "monotone/none" else sprintf("NON-monotone (%d subjects)", prep$n_non_monotone))

# baseline imbalance, computed regardless of baseline_handling (LC-01 needs it
# even when the run chose 'none', to show what adjustment would have controlled for).
baseline_imbalance <- NULL
if (!is.null(baseline_var) && baseline_var %in% names(prep$data)) {
  # Defect C11 (pseudo-replication): baseline is a subject-level quantity, so
  # the comparison uses ONE row per subject, not all K visit rows.
  baseline_imbalance <- lc_baseline_imbalance(prep$data, prep$subject, baseline_var, group_var)
}

# mmrm is Gaussian-only by design (no non-gaussian family argument exists in
# its own API); fit_cohort_lmm()/.lc_fit_lmer() calls lmerTest::lmer() only,
# never lme4::glmer(). The subject-specific binary/count route is the separate
# --engine glmm (longitudinal_glmm.R). Silently fitting a linear model to a
# 0/1 or count outcome (a linear probability/rate model) under mmrm/lmer --
# or silently picking one of the two interpretations when no --engine was
# given -- would be exactly the kind of wrong-model-no-error failure this
# module exists to prevent, so it is refused rather than left to produce a
# quietly-mis-specified fit.
if (!identical(outcome_type, "continuous") && engine %in% c("mmrm", "lmer")) {
  stop(sprintf(
    "MS_NOT_IMPLEMENTED: --engine %s does not support --outcome-type %s (mmrm has no non-gaussian family; the lmer path fits lmerTest::lmer() only, a Gaussian model). Choose the interpretation explicitly: --engine gee (population-averaged OR/IRR), --engine svyglm (population-averaged, survey-weighted) or --engine glmm (subject-specific, conditional OR/IRR from a generalised linear mixed model).",
    engine, outcome_type), call. = FALSE)
}

msg("[2/8] fitting the %s model (engine = %s)", design, engine)
fit_result <- switch(engine,
  mmrm = fit_trial_mmrm(prep, covariance = covariance, df_method = df_method,
                        baseline_by_time = baseline_by_time, covars = covars),
  lmer = fit_cohort_lmm(prep, time_type = time_type, random_effects = random_effects,
                        baseline_handling = baseline_handling, covars = covars),
  gee  = fit_gee(prep, corstr = gee_corstr, covars = covars, family = family_obj,
                small_cluster_correction = gee_cc),
  svyglm = fit_survey(prep, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu,
                      svy_nest = svy_nest, covars = covars, family = family_obj),
  glmm = fit_glmm(prep, outcome_type, glmm_validated, covars = covars),
  stop(sprintf("MS_INVALID_PARAMETER: --engine must be one of mmrm/lmer/gee/svyglm/glmm, got '%s'.", engine), call. = FALSE))

if (identical(engine, "mmrm") && isTRUE(fit_result$fallback_triggered)) {
  msg("      covariance fell back: %s -> %s", covariance, fit_result$covariance_used)
}
if (identical(engine, "lmer")) {
  msg("      random effects: requested=%s, used=%s%s", fit_result$re_requested, fit_result$re_structure,
      if (isTRUE(fit_result$degenerate)) " (still flagged degenerate by the 3-criteria union, see qc/convergence.md)" else "")
}

if (identical(engine, "glmm")) {
  msg("      GLMM (%s, %s): random = %s, nAGQ = %d, converged = %s%s%s", fit_result$fitter, fit_result$family,
      fit_result$random, fit_result$nagq, if (fit_result$converged) "yes" else "NO",
      if (fit_result$singular) " ; random-effects fit is singular (rule LC-12)" else "",
      if (is.finite(fit_result$overdispersion)) sprintf(" ; Pearson chi-sq / df = %.2f", fit_result$overdispersion) else "")
}

df_method_for_report <- switch(engine, mmrm = df_method, lmer = df_method,
                               gee = "robust_sandwich_or_CR2", svyglm = "design_df",
                               glmm = "wald_asymptotic")

msg("[3/8] estimated marginal means, group-by-time interaction, per-timepoint differences")
ms_content_fitted_levels(fit_result$model)
et <- lc_emm_and_tests(fit_result, prep, df_method_declared = if (engine %in% c("mmrm", "lmer")) df_method else "asymptotic",
                       multiplicity = multiplicity, alpha = alpha, outcome_type = outcome_type)

eff <- lc_effect_label(outcome_type, engine)
hash <- model_spec_hash(prep, extra = c(engine, covariance, df_method))

emm_et <- emm_effect_rows(et$emm_df, prep, group_var, time_var, analysis_id = sprintf("%s_primary", engine),
                          ratio = eff$ratio, hash = hash, ci_level = et$ci_level)
diff_et <- diff_effect_rows(et$contrast_raw, et$contrast_adjusted, time_var, analysis_id = sprintf("%s_primary", engine),
                            ratio = eff$ratio, hash = hash, effect_type = eff$abbr,
                            adjust_method = if (!identical(multiplicity, "none")) multiplicity else NA_character_,
                            ci_level = et$ci_level, prep = prep, group = group_var)
int_et <- interaction_effect_rows(et$joint_tests, analysis_id = sprintf("%s_primary", engine), hash = hash)

jt_df <- if (!is.null(et$joint_tests)) as.data.frame(et$joint_tests) else NULL
# Find the interaction row order-agnostically (emmeans lists interaction
# terms in whatever order the model formula produced them, and the time
# term's own model-internal name varies: "factor(visit)" for mmrm/gee/
# svyglm/lmer-factor-time, ".lc_time_c" for lmer-continuous-time) rather than
# assuming one fixed sprintf() ordering.
# emmeans::joint_tests() reports the term under the BARE variable name
# even when the model formula wrapped it in factor(...) (verified: a model
# fit with "trt * factor(visit)" produces a joint_tests() row literally
# named "trt:visit", not "trt:factor(visit)") -- only the continuous-time
# lmer branch's synthetic ".lc_time_c" column keeps its own name. Computed
# unconditionally (not only inside the `!is.null(jt_df)` branch below) so
# Table 3's row-classification code further down can rely on it even on a
# run where joint_tests() itself came back NULL.
time_term_name <- if (identical(engine, "lmer") && identical(time_type, "continuous")) ".lc_time_c" else time_var

jt_p <- NA_real_
if (!is.null(jt_df)) {
  terms_split <- strsplit(jt_df$`model term`, ":", fixed = TRUE)
  is_interaction <- vapply(terms_split, function(tt) length(tt) >= 2 && group_var %in% tt && time_term_name %in% tt, logical(1))
  if (any(is_interaction)) jt_p <- jt_df$p.value[which(is_interaction)[1]]
}

msg("      omnibus group x time interaction: P = %s", format_p_qc(jt_p))

# --------------------------------------------- LC-04 alt-engine sensitivity --
diff_display <- diff_et[, c("term", "level", "estimate", "ci_low", "ci_high", "p_value", "p_adjusted")]
names(diff_display)[names(diff_display) == "level"] <- "level"
borderline_n <- sum(!is.na(diff_et$p_value) & diff_et$p_value >= 0.01 & diff_et$p_value <= 0.10)
random_fallback <- identical(engine, "lmer") && identical(fit_result$re_structure %||% "", "intercept_fallback")
# glmm: no automatic alternate-engine re-fit -- the only comparable alternative is
# GEE, which estimates a different (marginal) quantity, so putting it in a
# "sensitivity" table next to a conditional OR would read as a disagreement
# that is really a different estimand. LC-04 still reports the borderline P.
sens_needed <- (borderline_n > 0 || random_fallback) && !identical(engine, "glmm")
sens_table <- NULL
sensitivity_written <- FALSE
sens_reasons <- c(if (borderline_n > 0) "borderline_p", if (random_fallback) "random_effects_fallback")
if (sens_needed) {
  msg("[4/8] borderline P (or a forced random-effects fallback) triggered an alternate-engine sensitivity fit (rule LC-04/LC-03)")
  alt_rows <- list()
  alt_fit <- tryCatch({
    if (engine %in% c("mmrm", "svyglm")) fit_gee(prep, corstr = "exchangeable", covars = covars, family = family_obj, small_cluster_correction = gee_cc)
    else if (identical(engine, "gee")) fit_cohort_lmm(prep, time_type = time_type, random_effects = "intercept", baseline_handling = baseline_handling, covars = covars)
    else fit_gee(prep, corstr = "exchangeable", covars = covars, family = family_obj, small_cluster_correction = gee_cc)
  }, error = function(e) { msg("      alt-engine fit failed: %s", conditionMessage(e)); NULL })
  if (!is.null(alt_fit)) {
    alt_et <- tryCatch(lc_emm_and_tests(alt_fit, prep, df_method_declared = "asymptotic", multiplicity = "none", alpha = alpha),
                       error = function(e) NULL)
    if (!is.null(alt_et)) {
      alt_diff <- as.data.frame(alt_et$contrast_raw)
      alt_rows[["alt_engine"]] <- data.frame(engine = alt_fit$engine %||% "alt", level = alt_diff[[time_var]],
                                             estimate = alt_diff$estimate, p_value = alt_diff$p.value,
                                             stringsAsFactors = FALSE)
    }
  }
  if (!is.null(fit_result$sensitivity_gls)) {
    # mode="df.error" (plain residual df) rather than emmeans' default
    # Satterthwaite attempt for a gls object -- that default errors outright
    # ("Can't estimate Satterthwaite parameters") on a corSymm/varIdent
    # structure; this is a SENSITIVITY fit, not the primary df-method
    # declaration, so a simpler df here is an acceptable trade for the fit
    # succeeding at all.
    gls_emm <- tryCatch(emmeans::emmeans(fit_result$sensitivity_gls, stats::as.formula(sprintf("~ %s | %s", group_var, time_var)),
                                         data = prep$data, mode = "df.error"), error = function(e) NULL)
    if (!is.null(gls_emm)) {
      gls_ct <- as.data.frame(summary(emmeans::contrast(gls_emm, "revpairwise"), infer = c(TRUE, TRUE)))
      alt_rows[["un_gls"]] <- data.frame(engine = "gls_UN", level = gls_ct[[time_var]],
                                         estimate = gls_ct$estimate, p_value = gls_ct$p.value, stringsAsFactors = FALSE)
    }
  }
  primary_rows <- data.frame(engine = sprintf("%s_primary", engine), level = diff_et$level,
                             estimate = diff_et$estimate, p_value = diff_et$p_value, stringsAsFactors = FALSE)
  if (length(alt_rows)) {
    sens_table <- do.call(rbind, c(list(primary_rows), alt_rows))
    sensitivity_written <- TRUE
  }
}

# ------------------------------------------------------------- LC-10 inputs --
grp_var_by <- stats::aggregate(prep$data[[outcome_var]], by = list(g = prep$data[[group_var]]), FUN = stats::var, na.rm = TRUE)
group_variance_ratio <- if (nrow(grp_var_by) == 2 && all(grp_var_by$x > 0)) max(grp_var_by$x) / min(grp_var_by$x) else NA_real_
dropout_diff_pp <- NA_real_
tab_g_t <- table(prep$data[[group_var]], prep$data[[time_var]])
if (nrow(tab_g_t) == 2) {
  last_col <- ncol(tab_g_t)
  n0 <- rowSums(tab_g_t)[, drop = TRUE]
  completion_rate <- tab_g_t[, last_col] / apply(tab_g_t, 1, max)
  dropout_diff_pp <- abs(diff(range(100 * (1 - completion_rate))))
}

msg("[5/8] QC guardrail report (LC-01, LC-03..LC-10)")
qc_ctx <- list(design = design, baseline_handling = baseline_handling, baseline_imbalance = baseline_imbalance,
              k_time = prep$k_time, re_structure = fit_result$re_structure, re_requested = fit_result$re_requested,
              k3_warning = isTRUE(fit_result$k3_warning), degenerate = isTRUE(fit_result$degenerate),
              fallback_log = fit_result$fallback_log, diff_table = diff_et, interaction_p = jt_p,
              engine_sensitivity_run = sensitivity_written, gee_cc_log = fit_result$cc_log,
              df_method = df_method_for_report, df_actual = et$df_actual, multiplicity = multiplicity,
              group_variance_ratio = group_variance_ratio, dropout_diff_pp = dropout_diff_pp,
              alpha = alpha)
if (identical(engine, "glmm")) {
  qc_ctx <- c(qc_ctx, list(glmm = TRUE, glmm_converged = fit_result$converged,
                           glmm_conv_messages = fit_result$conv_messages, glmm_singular = fit_result$singular,
                           glmm_random = fit_result$random, glmm_overdispersion = fit_result$overdispersion,
                           glmm_family = fit_result$family, glmm_outcome_type = outcome_type,
                           glmm_nbinom_available = lc_pkg_present("glmmTMB")))
}
checks <- run_qc(qc_ctx)
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered)
n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")

# ----------------------------------------------------------------- output ----
msg("[6/8] tables and figure")

ms_flow_counts(prep$n_subjects_total, prep$n_subjects_used, "subject_set", unit = "unique subjects")
ms_flow_counts(prep$n_rows_total, prep$n_rows_used, "observation_set", unit = "person-time observations")
ms_flow_effects(emm_et, prep$n_subjects_total, "unique subjects at the reported group/timepoint")
ms_flow_effects(diff_et, prep$n_subjects_total, "unique subjects")
ms_flow_effects(int_et, prep$n_subjects_total, "unique subjects")
utils::write.csv(emm_et, file.path(outdir, "tables", paste0(prefix, "_emm_by_timepoint.csv")), row.names = FALSE)
# Table 1 is built by hand rather than via render_effect_table_md(): that
# generic renderer (a) unconditionally adds a P-value column even when
# every p_value in the table is NA (an EMM/level row has no natural null to
# test, so the column was always empty), (b) has no SE column at all, even
# though the trajectory figure's error bars and its own drafted legend both
# say "+/- SE" -- a reader had no way to reconcile the two, and (c) repeats
# the same long `notes` sentence on every row instead of stating it once as
# a footnote.
emm_disp <- data.frame(row.names = seq_len(nrow(emm_et)))
emm_disp[[group_label]] <- emm_et$term
emm_disp[[time_label]] <- emm_et$level
emm_disp[[sprintf("%s (SE)", lc_emm_display_label(outcome_type))]] <-
  sprintf("%s (%s)", fmt_num(emm_et$estimate, 2), fmt_num(emm_et$se, 2))
emm_disp[[sprintf("%s CI", .ci_pct_txt(alpha))]] <-
  sprintf("%s to %s", fmt_num(emm_et$ci_low, 2), fmt_num(emm_et$ci_high, 2))
emm_disp[["N"]] <- ifelse(is.na(emm_et$n_unweighted), "--", format(emm_et$n_unweighted, trim = TRUE))
emm_footnote <- sprintf(
  "From the %s model described in Methods. SE = standard error; CI = confidence interval. EMM at the model's reference covariate values (see Methods). N is the observed group x time cell count, not the model's effective sample size.",
  engine)
if (identical(engine, "glmm")) {
  emm_footnote <- paste(emm_footnote, "Probabilities (rates) are conditional on the random effects being zero (a subject-specific, not a population-averaged, level).")
}
render_md_table(emm_disp, title = "Table 1. Estimated marginal means by group and timepoint",
               footnote = emm_footnote,
               path = file.path(outdir, "tables", paste0(prefix, "_emm_by_timepoint.md")))

utils::write.csv(diff_et, file.path(outdir, "tables", paste0(prefix, "_differences_by_timepoint.csv")), row.names = FALSE)
mult_footnote <- if (!identical(multiplicity, "none")) sprintf(
  "df method: %s. Multiplicity correction: %s (applied jointly across all timepoints via summary(contrast, by=NULL, adjust=), never per-timepoint -- P2 sec 7.6).",
  lc_df_method_label(df_method_for_report), multiplicity) else sprintf(
  "df method: %s. Multiplicity correction: none (raw per-timepoint P values, no adjustment across timepoints).",
  lc_df_method_label(df_method_for_report))
render_effect_table_md(diff_et, title = "Table 2. Between-group difference at each timepoint",
                       style = "ama", digits = 2,
                       effect_label = sprintf("%s (%s CI)", lc_effect_display_label(eff$abbr), .ci_pct_txt(alpha)),
                       reader_facing = TRUE,
                       display_names = c(term = group_label, level = time_label,
                                         estimate = sprintf("%s (%s CI)", lc_effect_display_label(eff$abbr), .ci_pct_txt(alpha))),
                       footnote = mult_footnote,
                       path = file.path(outdir, "tables", paste0(prefix, "_differences_by_timepoint.md")))

utils::write.csv(int_et, file.path(outdir, "tables", paste0(prefix, "_interaction_test.csv")), row.names = FALSE)
# Table 3 is also built by hand: P2 sec 13 specifies exactly 3 rows (group
# main effect, time main effect, group-by-time interaction) for this table,
# but joint_tests() returns one row per fixed-effect term in the model,
# which for a baseline-adjusted/--covars run also includes nuisance-
# covariate main effects (e.g. "base", "site", "avisit:base") that do not
# belong in a reader-facing deliverable table. The full, unfiltered set
# (with its own df1 column, added in interaction_effect_rows()) still ships
# in the CSV for anyone who wants it.
.lc_int_role <- function(term) {
  parts <- strsplit(term, ":", fixed = TRUE)[[1]]
  if (length(parts) >= 2 && group_var %in% parts && time_term_name %in% parts) "interaction"
  else if (identical(term, group_var)) "group"
  else if (identical(term, time_term_name)) "time"
  else "other"
}
int_et$.lc_role <- if (nrow(int_et)) vapply(int_et$term, .lc_int_role, character(1)) else character(0)
role_order <- c("group", "time", "interaction")
role_label <- c(group = "Group", time = "Time", interaction = "Group x time interaction")
int3 <- int_et[match(role_order, int_et$.lc_role), , drop = FALSE]
int3 <- int3[!is.na(int3$term), , drop = FALSE]
if (nrow(int3)) {
  disp3 <- data.frame(Term = unname(role_label[int3$.lc_role]), stringsAsFactors = FALSE)
  disp3[["F ratio"]] <- fmt_num(int3$estimate, 2)
  disp3[["df1"]] <- fmt_num(int3$df1, 0)
  disp3[["df2"]] <- fmt_num(int3$design_df, 2)
  disp3[[p_label("ama")$header]] <- format_p(int3$p_value, style = "ama")
  render_md_table(disp3, title = "Table 3. Group, time, and group-by-time interaction (omnibus tests)",
                 footnote = "F ratio is the Wald F/chi-square joint test statistic. From emmeans::joint_tests() on the same model and df method as Table 2 (P2 sec 7.5). Nuisance-covariate terms (baseline, --covars, their interactions with time) are omitted from this table but retained in the CSV.",
                 path = file.path(outdir, "tables", paste0(prefix, "_interaction_test.md")))
} else {
  render_md_table(data.frame(Note = "No group/time/interaction term could be identified in this model's joint_tests() output; see the CSV.", stringsAsFactors = FALSE),
                 title = "Table 3. Group, time, and group-by-time interaction (omnibus tests)",
                 path = file.path(outdir, "tables", paste0(prefix, "_interaction_test.md")))
}
int_et$.lc_role <- NULL

if (!is.null(sens_table)) {
  utils::write.csv(sens_table, file.path(outdir, "tables", paste0(prefix, "_engine_sensitivity.csv")), row.names = FALSE)
  render_md_table(sens_table, title = "Table 4. Engine/structure sensitivity (rule LC-04/LC-03)",
                 footnote = "Rows with a different 'engine' value are a re-fit of the SAME analysis set with an alternate engine or covariance structure, triggered because a primary-analysis P value fell in [0.01, 0.10] and/or a forced random-effects fallback occurred.",
                 path = file.path(outdir, "tables", paste0(prefix, "_engine_sensitivity.md")))
}

if (identical(engine, "gee") && !is.null(fit_result$robust$cr2)) {
  cr2_df <- as.data.frame(fit_result$robust$cr2)
  utils::write.csv(cr2_df, file.path(outdir, "tables", paste0(prefix, "_gee_small_cluster_robust.csv")), row.names = FALSE)
  render_md_table(cr2_df, title = "Table: GEE small-cluster CR2 correction (coefficient level, informational -- rule LC-07)",
                 footnote = sprintf("method=%s. These rows are MODEL COEFFICIENTS (e.g. a group main effect, a group:time interaction term), NOT the per-timepoint contrasts in tables/*_differences_by_timepoint.csv -- see qc/*_warnings.md rule LC-07 for why the two are not interchangeable in this engine version.", fit_result$robust$method),
                 path = file.path(outdir, "tables", paste0(prefix, "_gee_small_cluster_robust.md")))
}

if (identical(engine, "mmrm") && isTRUE(fit_result$fallback_triggered)) {
  cov_tbl <- data.frame(covariance = fit_result$covariance_requested, status = "requested, did not converge")
  cov_tbl <- rbind(cov_tbl, data.frame(covariance = fit_result$covariance_used, status = "used"))
  utils::write.csv(cov_tbl, file.path(outdir, "tables", paste0(prefix, "_covariance_selection.csv")), row.names = FALSE)
  render_md_table(cov_tbl, title = "Table 5. Covariance-structure fallback (rule triggered by non-convergence, never by AIC alone -- P2 sec 8)",
                 footnote = paste(fit_result$fallback_log, collapse = " | "),
                 path = file.path(outdir, "tables", paste0(prefix, "_covariance_selection.md")))
}

slope_diff_table <- NULL
if (identical(time_type, "continuous") && engine %in% c("lmer")) {
  emt <- tryCatch(emmeans::emtrends(fit_result$model, stats::as.formula(sprintf("~ %s", group_var)), var = ".lc_time_c", data = prep$data),
                  error = function(e) NULL)
  if (!is.null(emt)) {
    # infer=c(TRUE, FALSE): CI yes, test no -- the per-group trend row has no
    # natural null to test against; the DIFFERENCE row below (slope_ct) does.
    emt_df <- as.data.frame(summary(emt, infer = c(TRUE, FALSE)))
    slope_ct <- as.data.frame(summary(emmeans::contrast(emt, "revpairwise"), infer = c(TRUE, TRUE)))
    utils::write.csv(emt_df, file.path(outdir, "tables", paste0(prefix, "_slopes_by_group.csv")), row.names = FALSE)
    trend_col <- emt_df$.lc_time_c.trend %||% emt_df[[grep("trend$", names(emt_df), value = TRUE)[1]]]
    # Table 6's primary estimand for --time-type continuous (SKILL.md: "how
    # much faster did one group change") is the SLOPE DIFFERENCE, the second
    # rbind()-ed block below -- routed through the same effect-table ->
    # render_effect_table_md() path as every other deliverable table,
    # instead of a raw data.frame of 8-significant-figure estimates and a
    # scientific-notation P value straight from emmeans' summary().
    # Count unique subjects in the actual joint fitted model, not visit rows.
    # This is a fit-level N for both group slopes and their contrasts.
    slope_subjects <- lme4::getME(fit_result$model, "flist")[[subject_var]]
    if (is.null(slope_subjects) || !length(slope_subjects))
      stop("MS_EFFECT_N_UNAVAILABLE: fitted subject grouping is unavailable.", call. = FALSE)
    slope_n <- length(unique(slope_subjects))
    slope_et <- add_effect_rows(
      term = as.character(emt_df[[group_var]]), analysis_id = "slope_by_group", effect_type = "beta",
      estimate = trend_col, ci_low = emt_df$lower.CL %||% emt_df$asymp.LCL,
      ci_high = emt_df$upper.CL %||% emt_df$asymp.UCL, ci_level = et$ci_level,
      n_unweighted = slope_n,
      notes = "Per-group linear time slope (emmeans::emtrends()); no p_value (no natural null to test a single group's slope against). N counts unique subjects in the joint fitted model, not subgroup members or visit rows.",
      validate = FALSE)
    slope_et <- add_effect_rows(slope_et,
      term = if (nrow(slope_ct)) gsub(" - ", " vs ", slope_ct$contrast, fixed = TRUE) else character(0),
      analysis_id = "slope_difference", effect_type = "beta",
      estimate = slope_ct$estimate, ci_low = slope_ct$lower.CL %||% slope_ct$asymp.LCL,
      ci_high = slope_ct$upper.CL %||% slope_ct$asymp.UCL, ci_level = et$ci_level, p_value = slope_ct$p.value,
      n_unweighted = slope_n,
      notes = "Difference in linear time slopes between groups -- the primary estimand for --time-type continuous. N counts unique subjects in the joint fitted model, not visit rows.",
      validate = FALSE)
    ms_flow_effects(slope_et, prep$n_subjects_total, "unique subjects")
utils::write.csv(slope_et, file.path(outdir, "tables", paste0(prefix, "_slopes_by_group_effect_table.csv")), row.names = FALSE)
    render_effect_table_md(slope_et, title = "Table 6. Per-group linear time slopes and their difference (emtrends)",
                           style = "ama", digits = 2,
                           effect_label = sprintf("Slope (%s CI)", .ci_pct_txt(alpha)),
                           footnote = "Only produced when --time-type continuous. The slope-difference row (analysis_id = slope_difference) is the primary continuous-time estimand.",
                           path = file.path(outdir, "tables", paste0(prefix, "_slopes_by_group.md")))
    slope_diff_table <- data.frame(
      contrast = if (nrow(slope_ct)) gsub(" - ", " vs ", slope_ct$contrast, fixed = TRUE) else character(0),
      estimate = slope_ct$estimate, ci_low = slope_ct$lower.CL %||% slope_ct$asymp.LCL,
      ci_high = slope_ct$upper.CL %||% slope_ct$asymp.UCL, p_value = slope_ct$p.value,
      stringsAsFactors = FALSE)
  }
}

# EMM trajectory figure (own compact ggplot2 line plot -- forest.R's three
# presets are all bar/CI-per-row layouts, not a fit for a line-over-time
# trajectory, so this module draws its own rather than force-fitting one).
if (requireNamespace("ggplot2", quietly = TRUE)) {
  emm_plot_df <- et$emm_df
  emm_plot_df$.time_num <- as.numeric(factor(emm_plot_df[[time_var]], levels = prep$time_levels))
  # emmeans names the point-estimate column differently depending on the
  # model family and whether it was back-transformed to the response scale:
  # "emmean" (gaussian, link scale), "response" (generic back-transform),
  # "prob" (binomial response scale), "rate" (poisson response scale).
  y_col <- intersect(c("emmean", "response", "prob", "rate"), names(emm_plot_df))[1]
  lo_col <- intersect(c("lower.CL", "asymp.LCL"), names(emm_plot_df))[1]
  hi_col <- intersect(c("upper.CL", "asymp.UCL"), names(emm_plot_df))[1]
  # qnorm(1 - alpha/2), not a hard-coded qnorm(0.975) -- the CI half-width
  # this backs out an implied SE from is itself computed at `alpha` (every
  # summary()/emmeans() call upstream was re-run at level = 1 - alpha), so
  # the back-conversion must use the SAME z multiplier or the implied SE is
  # silently wrong under any --alpha != 0.05.
  se_col <- if ("SE" %in% names(emm_plot_df)) emm_plot_df$SE else (emm_plot_df[[hi_col]] - emm_plot_df[[y_col]]) / stats::qnorm(1 - alpha / 2)
  # Display-only: reuse the exact emmeans confidence columns already in et.
  emm_plot_df$display_ci_low <- if(ms_content_p1_active()) emm_plot_df[[lo_col]] else emm_plot_df[[y_col]]-se_col
  emm_plot_df$display_ci_high <- if(ms_content_p1_active()) emm_plot_df[[hi_col]] else emm_plot_df[[y_col]]+se_col
  p <- ggplot2::ggplot(emm_plot_df, ggplot2::aes(x = .time_num, y = .data[[y_col]], color = .data[[group_var]], group = .data[[group_var]])) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = display_ci_low, ymax = display_ci_high), width = 0.08) +
    ggplot2::scale_x_continuous(breaks = seq_along(prep$time_levels), labels = as.character(prep$time_levels)) +
    # No in-plot title: the separately-drafted figure legend (legend_en(),
    # draft/*_draft.md) already states this; most journals want the caption
    # to carry it, not both.
    ggplot2::labs(x = time_label, y = if(ms_content_p1_active()) sprintf("Estimated marginal mean of %s (%s CI)",outcome_label,.ci_pct_txt(alpha)) else sprintf("Estimated marginal mean of %s (+/- SE)", outcome_label), color = group_label) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(face = "plain", size = 10),
      plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 18, unit = "pt"),
      legend.position = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = ggplot2::element_rect(fill = "white", color = "grey70"),
      legend.key = ggplot2::element_rect(fill = "white", color = NA))
  if(ms_content_p1_active()) {
    attr(p$layers[[3]],"medstat_confidence_interval") <- "bounds"
    # The former in-panel legend obscured the last group's actual CI.
    p <- p + ggplot2::theme(legend.position="bottom",legend.justification="center")
  }
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_emm_trajectory.png")), p, width = 6.5, height = 4.5, dpi = 300, bg = "white")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_emm_trajectory.pdf")), p, width = 6.5, height = 4.5)

  # Optional figure 2: EMM vs raw observed means, auto-produced only when
  # they differ by > 0.25 SD (P2 sec 2.1's own worked threshold, MUST rule 2).
  obs_df <- stats::aggregate(prep$data[[outcome_var]], by = list(g = prep$data[[group_var]], t = prep$data[[time_var]]), FUN = mean, na.rm = TRUE)
  names(obs_df) <- c(group_var, time_var, "obs_mean")
  cmp <- merge(emm_plot_df[, c(group_var, time_var, y_col, ".time_num")], obs_df, by = c(group_var, time_var))
  outcome_sd <- stats::sd(prep$data[[outcome_var]], na.rm = TRUE)
  max_diff_sd <- if (outcome_sd > 0) max(abs(cmp[[y_col]] - cmp$obs_mean)) / outcome_sd else 0
  if (max_diff_sd > 0.25) {
    cmp_long <- rbind(
      data.frame(g = cmp[[group_var]], t = cmp$.time_num, val = cmp[[y_col]], series = "EMM"),
      data.frame(g = cmp[[group_var]], t = cmp$.time_num, val = cmp$obs_mean, series = "Observed"))
    p2 <- ggplot2::ggplot(cmp_long, ggplot2::aes(x = t, y = val, color = g, linetype = series, group = interaction(g, series))) +
      ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 1.5) +
      ggplot2::scale_x_continuous(breaks = seq_along(prep$time_levels), labels = as.character(prep$time_levels)) +
      ggplot2::labs(x = time_label, y = outcome_label, color = group_label, linetype = NULL) +
      ggplot2::theme_bw(base_size = 11)
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_emm_vs_observed.png")), p2, width = 6.5, height = 4.5, dpi = 300, bg = "white")
    msg("      figure 2 (EMM vs observed) auto-produced: max difference %.2f SD (> 0.25 SD threshold)", max_diff_sd)
  }
}

writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_warnings.md")), useBytes = TRUE)
utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")],
                 file.path(outdir, "qc", paste0(prefix, "_warnings.csv")), row.names = FALSE)

conv_lines <- c("# Convergence / singularity log", "",
               sprintf("engine: %s", engine),
               if (identical(engine, "lmer")) c(
                 sprintf("random effects requested: %s", fit_result$re_requested),
                 sprintf("random effects used: %s", fit_result$re_structure),
                 sprintf("final fit flagged degenerate (isSingular OR |RE corr|>0.99 OR non-empty lme4 convergence message): %s", fit_result$degenerate)) else character(0),
               if (identical(engine, "mmrm")) c(
                 sprintf("covariance requested: %s", fit_result$covariance_requested),
                 sprintf("covariance used: %s", fit_result$covariance_used)) else character(0),
               if (identical(engine, "glmm")) c(
                 sprintf("fitter: %s ; family: %s ; random effects: %s ; nAGQ: %d", fit_result$fitter, fit_result$family, fit_result$random, fit_result$nagq),
                 sprintf("optimizer / convergence: %s", fit_result$code_txt),
                 sprintf("converged (code 0, no convergence/identifiability warning): %s", fit_result$converged),
                 sprintf("singular random-effects fit (isSingular(tol=1e-4) or |RE corr| > 0.99): %s", fit_result$singular),
                 sprintf("random-effect SD(s): %s", paste(sprintf("%.4g", fit_result$re_sd), collapse = ", ")),
                 if (is.finite(fit_result$overdispersion)) sprintf("Pearson chi-square / residual df (Poisson GLMM): %.3f", fit_result$overdispersion)) else character(0),
               "", "fallback / warning log:",
               if (length(fit_result$fallback_log)) paste0("- ", fit_result$fallback_log) else "(none)")
writeLines(enc2utf8(conv_lines), file.path(outdir, "qc", paste0(prefix, "_convergence.md")), useBytes = TRUE)

# ------------------------------------------------------------- provenance ----
msg("[7/8] provenance")
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", s, fixed = TRUE))
spec_used <- c(
  "# Replayable analysis spec (this module's own --spec reader, NOT _shared/scripts/spec.R -- see run_longitudinal.R's .lc_read_spec() comment).",
  sprintf("data: %s", .yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  sprintf("outcome: {var: %s, time: %s, subject: %s, type: %s}",
         .yaml_sq(outcome_var), .yaml_sq(time_var), .yaml_sq(subject_var), .yaml_sq(outcome_type)),
  sprintf("exposure: {var: %s%s}", .yaml_sq(group_var), if (!is.null(group_ref)) sprintf(", ref: %s", .yaml_sq(group_ref)) else ""),
  "longitudinal:",
  sprintf("  design: %s", .yaml_sq(design)),
  sprintf("  time_type: %s", .yaml_sq(time_type)),
  sprintf("  engine: %s", .yaml_sq(engine)),
  sprintf("  covariance: %s", .yaml_sq(covariance)),
  sprintf("  df_method: %s", .yaml_sq(df_method)),
  sprintf("  random_effects: %s", .yaml_sq(random_effects)),
  sprintf("  baseline_handling: %s", .yaml_sq(baseline_handling)),
  if (!is.null(baseline_var)) sprintf("  baseline: %s", .yaml_sq(baseline_var)),
  sprintf("  baseline_by_time: %s", if (baseline_by_time) "true" else "false"),
  sprintf("  multiplicity: %s", .yaml_sq(multiplicity)),
  if (identical(engine, "glmm")) sprintf("  random: %s", .yaml_sq(glmm_validated$random)),
  if (identical(engine, "glmm")) sprintf("  nagq: %s", .yaml_sq(as.character(glmm_validated$nagq))),
  if (identical(engine, "glmm")) sprintf("  family: %s", .yaml_sq(glmm_validated$family)),
  if (identical(engine, "glmm") && !is.null(glmm_validated$offset)) sprintf("  offset: %s", .yaml_sq(glmm_validated$offset)),
  # time_levels/the four *_label fields/alpha were previously dropped
  # entirely by this writer, even though SKILL.md advertises spec_used.yaml
  # as "a replayable spec" -- a replay of a run whose --time needed
  # --time-levels (any non-numeric/Date/ordered-factor column, the common
  # ADaM-AVISIT case) hard-errored with MS_TIME_ORDER_UNSPECIFIED, and even
  # a replay that DID run silently reverted every label to the raw column
  # name and alpha to 0.05. prep$time_levels is always populated (whether
  # the order came from --time-levels or the column's own natural sort), so
  # emitting it here is always safe and always round-trips.
  sprintf("  time_levels: [%s]", paste(vapply(as.character(prep$time_levels), .yaml_sq, character(1)), collapse = ", ")),
  sprintf("  outcome_label: %s", .yaml_sq(outcome_label)),
  sprintf("  group_label: %s", .yaml_sq(group_label)),
  sprintf("  time_label: %s", .yaml_sq(time_label)),
  if (nzchar(baseline_label)) sprintf("  baseline_label: %s", .yaml_sq(baseline_label)),
  if (length(covars)) sprintf("models:\n  model3: {covars: [%s]}", paste(vapply(covars, .yaml_sq, character(1)), collapse = ", ")),
  if (is_survey) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}",
                         .yaml_sq(weights), .yaml_sq(svy_strata), .yaml_sq(svy_psu), if (svy_nest) "true" else "false") else "survey: {}",
  sprintf("output: {outdir: %s, prefix: %s, lang: %s, seed: %d, alpha: %s}",
         .yaml_sq(outdir), .yaml_sq(prefix), .yaml_sq(lang), as.integer(seed), format(alpha, scientific = FALSE, trim = TRUE)),
  "",
  sprintf("# force_override_used: %s", force),
  sprintf("# actual_df_method_used: %s", df_method_for_report),
  sprintf("# actual_df_values: %s", paste(sprintf("%.2f", et$df_actual), collapse = ",")))
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))

# ---------------------------------------------------------------- drafting ---
msg("[8/8] Methods/Results draft")

res <- list(design = design, engine = engine, outcome_type = outcome_type,
           outcome_label = outcome_label, group_label = group_label, time_label = time_label,
           baseline_label = baseline_label,
           baseline_handling = baseline_handling, baseline_by_time = baseline_by_time,
           covars = covars,
           time_type = time_type, time_levels = prep$time_levels, k_time = prep$k_time,
           n_subjects_used = prep$n_subjects_used, n_rows_used = prep$n_rows_used,
           covariance_used = fit_result$covariance_used %||% NA_character_,
           covariance_requested = fit_result$covariance_requested %||% NA_character_,
           df_method = df_method_for_report, re_structure = fit_result$re_structure %||% NA_character_,
           k3_warning = isTRUE(fit_result$k3_warning),
           gee_corstr = gee_corstr, gee_waves_used = isTRUE(fit_result$waves_used),
           gee_robust_method = fit_result$robust$method %||% "sandwich_z", gee_n_clusters = fit_result$n_clusters %||% NA_integer_,
           svy_strata = svy_strata, svy_psu = svy_psu,
           multiplicity = multiplicity, effect_label = eff, alpha = alpha,
           jt_p = jt_p, diff_table = diff_et, sensitivity_written = sensitivity_written,
           sensitivity_reasons = sens_reasons, degenerate = isTRUE(fit_result$degenerate),
           slope_diff_table = slope_diff_table,
           glmm = if (identical(engine, "glmm")) list(random = fit_result$random, nagq = fit_result$nagq,
                                                      offset = fit_result$offset, family = fit_result$family,
                                                      fitter = fit_result$fitter) else NULL,
           packages = unique(c("emmeans", switch(engine, mmrm = "mmrm", lmer = c("lme4", "lmerTest"),
                                                 gee = "geepack", svyglm = "survey",
                                                 glmm = c("lme4", if (identical(fit_result$fitter, "glmmTMB")) "glmmTMB")))))
methods_txt <- methods_en(res)
results_txt <- results_en(res)
legend_txt <- legend_en(res)

draft <- c(sprintf("# Longitudinal-change draft -- %s", prefix), "",
          "Numbers below are generated from the fitted model(s). Edit the wording freely, but",
          "re-run rather than retype if any estimate changes.", "")
if (blocked) {
  draft <- c(draft, "## DRAFT WITHHELD", "",
            "One or more blocking QC rule(s) triggered (see qc/*_warnings.md) and --force was not given.",
            "Methods/Results are NOT included below. Address the finding(s), or re-run with --force.")
} else {
  # A --force'd run that overrode a blocking QC rule must not read as an
  # ordinary, unremarkable draft -- without this banner, a --force'd naive
  # (baseline-unadjusted) trial run was indistinguishable at a glance from a
  # correctly-specified one; the override was recorded only in provenance/,
  # which nobody reads before the draft.
  override_banner <- if (isTRUE(force) && n_block > 0) c(
    "## QC OVERRIDE IN EFFECT", "",
    sprintf(paste(
      "%d blocking QC rule(s) triggered on this run and were overridden with --force.",
      "See qc/%s_warnings.md for what triggered, and provenance/%s_spec_used.yaml",
      "(force_override_used: TRUE) for the record of the override. Do not treat the",
      "Methods/Results below as final without addressing the finding(s) first."),
      n_block, prefix, prefix),
    "") else character(0)
  draft <- c(draft, override_banner, "## Methods", "", methods_txt, "", "## Results", "", results_txt, "",
            "## Figure legend", "", legend_txt)
}
writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

results_json <- list(design = design, engine = engine, n_subjects_used = prep$n_subjects_used,
                     n_rows_used = prep$n_rows_used, k_time = prep$k_time, monotone = prep$monotone,
                     interaction_p = jt_p, df_method = df_method_for_report,
                     qc_triggered = n_trig, qc_blocking_triggered = n_block, draft_blocked = blocked,
                     force_override = force, sensitivity_written = sensitivity_written)
if (identical(engine, "glmm")) {
  results_json$glmm <- list(fitter = fit_result$fitter, family = fit_result$family, random = fit_result$random,
                            nagq = fit_result$nagq, converged = fit_result$converged, singular = fit_result$singular,
                            overdispersion = if (is.finite(fit_result$overdispersion)) fit_result$overdispersion else NULL)
}
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_draft.md first, and qc/%s_warnings.md for the guardrail findings.", prefix, prefix)

ms_content_finish()
