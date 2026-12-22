#!/usr/bin/env Rscript
# run_cpm.R -- one-command clinical prediction model workup, TRIPOD+AI
# reporting scope: sample size (Riley/pmsampsize) -> variable selection with
# an automatic suppression-variable scan -> a single shared model fit ->
# discrimination (Harrell's C, +Uno's C for Cox) -> calibration (intercept,
# slope, moderate curve) -> decision curve analysis -> bootstrap internal
# validation (selection re-run inside the loop when not prespecified) ->
# nomogram (nint=50, read-off fidelity check) -> a TRIPOD+AI self-check and a
# CPM-01..CPM-12 QC guardrail report.
#
# Usage (direct CLI, prognostic/Cox):
#   Rscript run_cpm.R --data rotterdam.csv --task prognostic \
#     --time rfstime --time-unit Year --outcome rfs --horizon 1,3,5 \
#     --predictors age,meno,grade_c,nodes,pgr,er \
#     --sample-size-source "Wang 2021, PMID xxxxxxx" \
#     --dca-thresholds 0.05,0.50 --outdir out/
#
# Usage (spec.yaml -- hand-parsed here, NOT via _shared/scripts/spec.R; see
# this file's own comment at the --spec handling site for why):
#   Rscript run_cpm.R --spec spec.yaml
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "run_record.R"))
  source(file.path(here, "cpm_core.R"))
  source(file.path(here, "cpm_qc.R"))
  source(file.path(here, "cpm_report.R"))
  source(file.path(here, "cpm_nested.R"))
  library(survival)
}))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
cpm_register_templates()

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

csv_list <- function(s) if (is.null(s) || !nzchar(s)) character(0) else trimws(strsplit(s, ",", fixed = TRUE)[[1]])
num_csv_list <- function(s) if (is.null(s) || !nzchar(s)) numeric(0) else as.numeric(csv_list(s))

parse_kv_list <- function(s, pair_sep = ";", kv_sep = "=") {
  if (is.null(s) || !nzchar(s)) return(NULL)
  parts <- trimws(strsplit(s, pair_sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return(NULL)
  keys <- character(length(parts)); vals <- character(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[i]
    j <- regexpr(kv_sep, p, fixed = TRUE)
    if (j < 0) stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' as key%svalue.", p, kv_sep), call. = FALSE)
    keys[i] <- trimws(substr(p, 1, j - 1)); vals[i] <- trimws(substr(p, j + 1, nchar(p)))
  }
  stats::setNames(vals, keys)
}

USAGE <- "
Clinical prediction model pipeline (medstat / cpm-pipeline skill)
TRIPOD+AI reporting scope: sample size, selection + suppression scan, one
shared fit, discrimination, calibration, DCA, bootstrap internal validation,
nomogram, TRIPOD self-check.

Required (or supply --spec instead)
  --data PATH             CSV (or .rds), one row per participant
  --task diagnostic|prognostic
  --outcome NAME          event/outcome column. diagnostic: 0/1. prognostic: 0/1 event indicator
  --predictors a,b,c      candidate predictor columns (comma list)
  --sample-size-source TEXT   where the assumed C-statistic/R-squared came from (TRIPOD+AI item 10;
                          no default -- an untraceable assumption is exactly what this rule exists to stop)
  --dca-thresholds lo,hi  the PRE-SPECIFIED clinically relevant threshold-probability range
                          (never inferred from the curve afterwards -- CPM-08)

Prognostic only
  --time NAME             follow-up time column
  --time-unit STR         e.g. Year, Month, Day (must match --time's actual scale -- P2 sec 9.3 mine B)
  --horizon 1,3,5         prediction horizon(s), in --time-unit units
  --primary-horizon N     which horizon drives discrimination/calibration/DCA (default: first --horizon value)

Sample size (Riley via pmsampsize; auto-estimated from the data when a metric is omitted --
             disclosed as circular in tables/sample_size.md when that happens)
  --sample-size-cstatistic N     diagnostic; default: estimated from a full-candidate-model fit on this data
  --sample-size-csrsquared N     prognostic (Cox-Snell R2); default: estimated the same way
  --sample-size-prevalence N     diagnostic; default: observed outcome prevalence in the analytic sample
  --sample-size-rate/--sample-size-timepoint/--sample-size-meanfup   prognostic; default: derived from the data
  --sample-size-shrinkage N      default 0.9

Variable selection (P2 sec 4.4's decision table)
  --selection prespecified|univariable|lasso|backward   default prespecified
  --alpha-select A        univariable screening P threshold, default 0.20 (NOT 0.05 -- P2 sec 4.3/4.4)
  --lasso-lambda lambda.min|lambda.1se   default lambda.1se (NOT lambda.min -- P2 sec 4.2/4.4)
  --force-selection        proceed with --selection univariable even if the suppression scan (CPM-03)
                          flagged a candidate predictor (recorded in provenance/)

Internal validation
  --boot-B N              bootstrap repetitions, default 1000, hard floor 200 (P2 sec 6.3)
  --split-sample           also run a 7:3 split-sample sensitivity analysis (never the primary analysis)
  --split-ratio R           default 0.7

Calibration
  --hl-test true|false    default false (Van Calster et al. 2019 recommend against it; when on, this
                          engine always reports it alongside, never in place of, the slope/intercept)

Decision curve analysis
  --dca-harm N             constant harm to subtract from net benefit, default 0
  --dca-prevalence N        required when --design case-control

Presentation
  --presentation nomogram,equation   default 'nomogram,equation' (the model equation is ALWAYS produced
                          regardless -- P2 sec 8.4 MUST rule 11; 'nomogram' toggles the nomogram figure)
  --nomogram-nint N        default 50 (NEVER rms::nomogram()'s own default of 10 -- P2 sec 8.2)

Design / optional extras
  --design cohort|case-control   default cohort
  --external-data PATH     evaluate the SAME fit (no re-estimation) on an external cohort
                          (NOTE: a standalone ROC / time-dependent-AUC figure and a clinical-impact
                          curve are P2 sec 12's OPTIONAL fourth artefacts and are not produced by
                          this version of the engine -- Harrell's/Uno's C already cover
                          discrimination numerically; add them by hand from timeROC/dcurves if a
                          reviewer specifically asks for the figure)

QC
  --strict                  promotes CPM-01 (actual N below the Riley/pmsampsize lower bound) to
                          blocking (project convention: rigor is an opt-in switch, not the default)
  --force                  produce the draft even if a blocking QC rule triggered (recorded in provenance/)

Input via spec.yaml instead of the flags above
  --spec PATH             hand-parsed by THIS file via the yaml package directly -- NOT via
                          _shared/scripts/spec.R, which does not (yet) recognise a 'cpm:' block or
                          'outcome.horizon'/'outcome.time_unit' (see references/troubleshooting.md's
                          '--spec does not go through _shared/scripts/spec.R' entry). Any flag also
                          given on the command line overrides the spec's value; see SKILL.md's
                          Limitations section for what does and does not round-trip through
                          provenance/spec_used.yaml.

Nested-model incremental discrimination route (binary outcome; separate from the 10-step pipeline above)
  --compare-nested         switch: fit a base logistic model and base + added term(s) on the SAME complete-case
                          rows; report AUC (DeLong CI), delta AUC with CI from the DeLong covariance, paired
                          DeLong P and the nested likelihood-ratio test. Apparent performance only. Needs
                          --data, --outcome (0/1), --added-covars and one of --base-covars / --base-sets;
                          --task, --predictors, --sample-size-source and --dca-thresholds are not used.
  --base-covars a,b       one base covariate set
  --base-sets 'n1=a,b;n2=a,e'   several named base sets (use instead of --base-covars)
  --added-covars c,d      term(s) added to every base set
  --subset-var NAME       repeat every comparison in each subset level (full cohort is always included)
  --subset-levels l1,l2   levels of --subset-var, one extra comparison per level per base set
  --factor-vars a,b       columns to treat as categorical (integer-coded factors are NOT auto-detected)
  (also honours --labels, --labels-file, --outcome-label, --outdir, --prefix [default cpm_nested], --alpha,
   --seed, --force, --spec)

Reader-facing labels
  --outcome-label TEXT    clinical name for the outcome in prose and figure legends; when omitted,
                          --labels' outcome entry is used, otherwise the generic \"the outcome\" is used
  --labels 'a=Label a;b=Label b'
  --labels-file PATH       CSV with columns 'variable,label'

Output
  --outdir PATH           output directory (default ./cpm_output)
  --prefix TEXT           filename prefix (default 'cpm')
  --alpha A               significance level for CIs (default 0.05)
  --seed N                random seed (default 20250813)
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("compare-nested","force","force-selection","split-sample","strict")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --added-covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --alpha-select VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --base-covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --base-sets VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --boot-B VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --compare-nested true|false  Explicit value; a bare switch means true.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --dca-harm VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dca-prevalence VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dca-thresholds VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --external-data VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --factor-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --force-selection true|false  Explicit value; a bare switch means true.\n  --hl-test true|false  Explicit value; a bare switch means true.\n  --horizon VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --lasso-lambda VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nomogram-nint VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --predictors VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --presentation VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --primary-horizon VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-csrsquared VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-cstatistic VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-meanfup VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-prevalence VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-rate VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-shrinkage VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-source VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sample-size-timepoint VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --selection VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --split-ratio VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --split-sample true|false  Explicit value; a bare switch means true.\n  --strict true|false  Explicit value; a bare switch means true.\n  --subset-levels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subset-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --task VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON_OR_FILE  Original label, unit and scale metadata for shared content checks.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  # BUG HISTORY / open issue (mirrors P2-cpm-pipeline.md sec 13.6 open_issue
  # #3, itself the same underlying gap as P1's open_issue #3): feeding this
  # module's spec.yaml block through _shared/scripts/spec.R's read_spec() ->
  # validate_spec() throws MS_INVALID_SPEC ("unknown key 'cpm'", "unknown key
  # 'outcome.horizon'", ...) because that schema has never been taught this
  # module's fields -- confirmed by hand against the actual shared script
  # (not just the P2 report's own earlier probe) before writing this
  # workaround. Per the project's read-only rule on skills/_shared, this
  # module does NOT edit that file; it reads the YAML directly with the
  # `yaml` package instead and translates the fields it needs into the same
  # flag-name space parse_args() produces, so --spec still works end-to-end
  # today. If/when spec.R grows a 'cpm' block, this hand-rolled reader can be
  # deleted in favour of read_spec()/spec_to_args(spec, "cpm").
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: --spec requires the 'yaml' package. Install.packages('yaml').", call. = FALSE)
  }
  sp <- yaml::read_yaml(opt_cli[["spec"]])
  spec_flags <- list()
  if (!is.null(sp$data)) spec_flags$data <- sp$data
  oc <- sp$outcome %||% list()
  if (!is.null(oc$var)) spec_flags$outcome <- oc$var
  if (!is.null(oc$label)) spec_flags[["outcome-label"]] <- oc$label
  if (!is.null(oc$time)) spec_flags$time <- oc$time
  if (!is.null(oc$time_unit)) spec_flags[["time-unit"]] <- oc$time_unit
  if (!is.null(oc$horizon)) spec_flags$horizon <- paste(oc$horizon, collapse = ",")
  if (!is.null(oc$primary_horizon)) spec_flags[["primary-horizon"]] <- oc$primary_horizon
  cp <- sp$cpm %||% list()
  if (!is.null(cp$task)) spec_flags$task <- cp$task
  if (!is.null(cp$mode)) spec_flags$mode <- cp$mode
  if (!is.null(cp$predictors)) spec_flags$predictors <- paste(cp$predictors, collapse = ",")
  se <- cp$selection %||% list()
  if (!is.null(se$method)) spec_flags$selection <- se$method
  if (!is.null(se$alpha)) spec_flags[["alpha-select"]] <- se$alpha
  if (!is.null(se$lasso_lambda)) spec_flags[["lasso-lambda"]] <- se$lasso_lambda
  if (isTRUE(se$force_selection)) spec_flags[["force-selection"]] <- "TRUE"
  ssz <- cp$sample_size %||% list()
  if (!is.null(ssz$assumed_cstatistic)) spec_flags[["sample-size-cstatistic"]] <- ssz$assumed_cstatistic
  if (!is.null(ssz$assumed_csrsquared)) spec_flags[["sample-size-csrsquared"]] <- ssz$assumed_csrsquared
  if (!is.null(ssz$assumed_source)) spec_flags[["sample-size-source"]] <- ssz$assumed_source
  iv <- cp$internal_validation %||% list()
  if (!is.null(iv$B)) spec_flags[["boot-B"]] <- iv$B
  ss_blk <- iv$split_sample %||% list()
  if (isTRUE(ss_blk$requested)) spec_flags[["split-sample"]] <- "TRUE"
  if (!is.null(ss_blk$ratio)) spec_flags[["split-ratio"]] <- ss_blk$ratio
  ca <- cp$calibration %||% list()
  if (!is.null(ca$hl_test)) spec_flags[["hl-test"]] <- tolower(as.character(ca$hl_test))
  dc <- cp$dca %||% list()
  if (!is.null(dc$thresholds)) spec_flags[["dca-thresholds"]] <- paste(dc$thresholds, collapse = ",")
  if (!is.null(dc$harm)) spec_flags[["dca-harm"]] <- dc$harm
  if (!is.null(dc$prevalence)) spec_flags[["dca-prevalence"]] <- dc$prevalence
  if (!is.null(cp$presentation)) spec_flags$presentation <- paste(cp$presentation, collapse = ",")
  no <- cp$nomogram %||% list()
  if (!is.null(no$nint)) spec_flags[["nomogram-nint"]] <- no$nint
  ev <- sp$external_validation %||% list()
  if (!is.null(ev$data)) spec_flags[["external-data"]] <- ev$data
  # Fields that used to be dropped on read-back entirely (acceptance
  # finding: feeding a run's own spec_used.yaml back through --spec produced
  # a DIFFERENT analysis -- the Hosmer-Lemeshow paragraph disappeared,
  # --labels prose reverted to raw column names, --design/--strict were
  # silently lost, and output was written to ./cpm_output instead of the
  # outdir the file itself recorded).
  if (!is.null(sp$design)) spec_flags$design <- sp$design
  if (isTRUE(sp$strict)) spec_flags$strict <- "TRUE"
  if (!is.null(sp$labels) && nzchar(sp$labels)) spec_flags$labels <- sp$labels
  out_blk <- sp$output %||% list()
  if (!is.null(out_blk$outdir)) spec_flags$outdir <- out_blk$outdir
  if (!is.null(out_blk$prefix)) spec_flags$prefix <- out_blk$prefix
  if (!is.null(out_blk$seed)) spec_flags$seed <- out_blk$seed
  if (!is.null(out_blk$alpha)) spec_flags$alpha <- out_blk$alpha
  cn <- sp$cpm_nested %||% list()
  if (length(cn)) {
    spec_flags[["compare-nested"]] <- "TRUE"
    if (!is.null(cn$base_sets)) spec_flags[["base-sets"]] <- cn$base_sets
    if (!is.null(cn$added)) spec_flags[["added-covars"]] <- paste(cn$added, collapse = ",")
    if (!is.null(cn$subset_var)) spec_flags[["subset-var"]] <- cn$subset_var
    if (length(cn$subset_levels)) spec_flags[["subset-levels"]] <- paste(cn$subset_levels, collapse = ",")
    if (length(cn$factor_vars)) spec_flags[["factor-vars"]] <- paste(cn$factor_vars, collapse = ",")
  }
  spec_flags <- lapply(spec_flags, as.character)
  # "Any flag also given on the command line overrides the spec's value"
  # (USAGE's own documented contract) -- spec_flags is the base, opt_cli
  # (the flags actually typed on THIS invocation's command line, --spec
  # itself excluded below) wins on any key present in both.
  opt <- utils::modifyList(spec_flags, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

# Nested-model incremental-discrimination route: handled entirely by cpm_nested.R
# (own required-argument checks); the 10-step pipeline below is not entered.
if (.ms_cli_bool(opt[["compare-nested"]])) {
  source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
  ms_content_init(opt,"cpm-pipeline",opt[["outdir"]] %||% "cpm_output",opt[["prefix"]] %||% "cpm_nested")
  cpm_nested_main(opt)
  ms_content_finish()
  quit(status = 0)
}

if (is.null(opt[["task"]])) {
  cat(USAGE)
  # A missing --task gets its own error code (MS_MISSING_TASK), not the
  # generic MS_INVALID_PARAMETER the other required flags share below --
  # SKILL.md and the build spec (sec 13.1) both document MS_MISSING_TASK as
  # what this specific omission produces; --task has no default on purpose
  # (a diagnostic/prognostic mismatch must never be silently guessed).
  stop("MS_MISSING_TASK: --task is required and has no default (must be 'diagnostic' or 'prognostic'; P2 sec 13.1).", call. = FALSE)
}
need <- c("data", "outcome", "predictors", "sample-size-source", "dca-thresholds")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}
task <- opt[["task"]]
if (!task %in% c("diagnostic", "prognostic")) {
  stop(sprintf("MS_MISSING_TASK: --task must be 'diagnostic' or 'prognostic', got '%s' (no default -- P2 sec 13.1).", task), call. = FALSE)
}
if (identical(task, "prognostic") && (is.null(opt[["time"]]) || is.null(opt[["time-unit"]]) || is.null(opt[["horizon"]]))) {
  stop("MS_INVALID_PARAMETER: --task prognostic requires --time, --time-unit, and --horizon.", call. = FALSE)
}

num_opt <- function(k, default = NA_real_) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
bool_opt <- function(k, default) { if (is.null(opt[[k]])) return(default); tolower(opt[[k]]) %in% c("true", "1", "yes") }

outdir <- opt[["outdir"]] %||% "cpm_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "cpm"
ms_run_start(outdir, prefix, module = "cpm-pipeline")
source(file.path(here, "..", "..", "_shared", "scripts", "content_gate.R"))
.ms_content_opt <- opt
.ms_content_raw <- parse_args(commandArgs(trailingOnly=TRUE))
for (.key in c("labels", "labels-file", "var-meta")) if (!is.null(.ms_content_raw[[.key]])) .ms_content_opt[[.key]] <- .ms_content_raw[[.key]]
ms_content_init(.ms_content_opt, "cpm-pipeline", outdir, prefix)

alpha <- num_opt("alpha", 0.05)
seed <- as.integer(num_opt("seed", 20250813))
set.seed(seed)

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
dat <- cpm_read_data(opt[["data"]])
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

event_var <- opt[["outcome"]]
time_var <- opt[["time"]]
time_unit <- opt[["time-unit"]]
horizon <- num_csv_list(opt[["horizon"]])
predictors <- csv_list(opt[["predictors"]])
primary_horizon <- num_opt("primary-horizon", if (length(horizon)) horizon[1] else NA_real_)
design <- opt[["design"]] %||% "cohort"

if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
  stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.", call. = FALSE)
}
var_labels <- NULL
if (!is.null(opt[["labels"]])) {
  var_labels <- parse_kv_list(opt[["labels"]])
} else if (!is.null(opt[["labels-file"]])) {
  if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
  lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}
outcome_label <- opt[["outcome-label"]] %||% if (!is.null(var_labels) && event_var %in% names(var_labels)) unname(var_labels[[event_var]]) else NULL
if (!is.null(outcome_label)) { outcome_label <- trimws(as.character(outcome_label)); if (!nzchar(outcome_label)) outcome_label <- NULL }

msg("[1/10] complete-case set")
complete_vars <- unique(c(event_var, time_var, predictors))
cc <- cpm_complete_case(dat, complete_vars)
dat_cc <- cc$data
n_events <- sum(dat_cc[[event_var]] == 1, na.rm = TRUE)
msg("      n_total = %d ; n_cc = %d ; dropped = %d (%.1f%%) ; events = %d",
    cc$n_total, cc$n_cc, cc$n_dropped, 100 * cc$n_dropped / cc$n_total, n_events)
for (aid in c("final_model", "apparent", "boot_corrected")) {
  ms_flow_input(cc$n_total, analysis_id = aid)
  ms_flow_exclude(cc$n_dropped, "Incomplete model variables", analysis_id = aid)
  ms_flow_analysed(cc$n_cc, analysis_id = aid, n_events = n_events)
}

if (identical(task, "prognostic")) dat_cc <- cpm_apply_time_unit(dat_cc, time_var, time_unit)
cpm_validate_outcome_support(task, dat_cc, event_var, time_var)
# Stamp Hmisc::label() on labelled predictor columns BEFORE the shared fit
# (cpm_fit(), step 4/10) is built -- rms::nomogram()'s default vnames="labels"
# reads a predictor's label off the fit's own captured Design info, not off
# whatever data.frame is passed to nomogram() later, so this must happen
# here, not right before the nomogram step (--labels previously reached
# every reader-facing table/prose but not the nomogram figure; see
# cpm_apply_var_labels()'s own comment for how this was verified by hand).
dat_cc <- cpm_apply_var_labels(dat_cc, predictors, var_labels)

msg("[2/10] sample size (pmsampsize)")
sample_size_source <- opt[["sample-size-source"]]
shrinkage <- num_opt("sample-size-shrinkage", 0.9)
.assumed_note <- character(0)
# metric_circular / metric_circular_note: whether the ASSUMED METRIC itself
# (C-statistic for diagnostic, Cox-Snell R2 for prognostic -- the quantity
# TRIPOD+AI item 10 cares about being traceable to a source) was auto-derived
# from this analysis's own data, as opposed to the prevalence/rate/meanfup
# auxiliary inputs. Written into BOTH the Methods sentence's assumed_source
# slot and the sample_size.md footnote below (P2/acceptance finding: this
# disclosure previously reached ONLY stdout via msg(), so a run's own written
# artefacts -- including the Methods paragraph that quotes assumed_source
# directly -- attributed the auto-estimated value to --sample-size-source's
# citation with no written trace of the circularity anywhere).
metric_circular <- FALSE
metric_circular_note <- NULL
if (identical(task, "diagnostic")) {
  prevalence <- num_opt("sample-size-prevalence")
  if (is.na(prevalence)) { prevalence <- mean(dat_cc[[event_var]] == 1, na.rm = TRUE); .assumed_note <- c(.assumed_note, "prevalence auto-derived from the analytic sample") }
  cstat <- num_opt("sample-size-cstatistic")
  if (is.na(cstat)) {
    full_f <- cpm_formula(task, event_var, time_var, predictors)
    full_glm <- stats::glm(full_f, data = dat_cc, family = stats::binomial())
    lp_full <- stats::predict(full_glm, type = "link")
    cstat <- cpm_harrell_c(task, stats::plogis(lp_full), y_binary = dat_cc[[event_var]])$C
    metric_circular <- TRUE
    metric_circular_note <- sprintf("the assumed C-statistic (%.3f) was auto-estimated from a full-candidate-model fit on THIS analytic dataset -- this is circular, not an independent justification; supply --sample-size-cstatistic from an independent source to remove this caveat", cstat)
    .assumed_note <- c(.assumed_note, "C-statistic auto-estimated from a full-candidate-model fit on THIS dataset (circular; supply --sample-size-cstatistic from an independent source for a non-circular justification)")
  }
  sample_size_source_disclosed <- if (metric_circular) sprintf("%s -- NOTE: %s.", sample_size_source, metric_circular_note) else sample_size_source
  ss <- cpm_sample_size(task, length(predictors), sample_size_source_disclosed, assumed_cstatistic = cstat,
                        prevalence = prevalence, shrinkage = shrinkage)
  sample_size_assumed_value <- cstat
} else {
  rate <- num_opt("sample-size-rate"); timepoint <- num_opt("sample-size-timepoint", primary_horizon)
  meanfup <- num_opt("sample-size-meanfup")
  if (is.na(rate)) { rate <- n_events / sum(dat_cc[[time_var]], na.rm = TRUE); .assumed_note <- c(.assumed_note, "event rate auto-derived from the analytic sample's total person-time") }
  if (is.na(meanfup)) { meanfup <- mean(dat_cc[[time_var]], na.rm = TRUE); .assumed_note <- c(.assumed_note, "mean follow-up auto-derived from the analytic sample") }
  csr2 <- num_opt("sample-size-csrsquared")
  if (is.na(csr2)) {
    full_f <- cpm_formula(task, event_var, time_var, predictors)
    full_cox <- survival::coxph(full_f, data = dat_cc)
    csr2 <- max(0.001, 1 - exp(-(full_cox$loglik[2] - full_cox$loglik[1]) * 2 / cc$n_cc))
    metric_circular <- TRUE
    metric_circular_note <- sprintf("the assumed Cox-Snell R-squared (%.4f) was auto-estimated from a full-candidate-model fit on THIS analytic dataset -- this is circular, not an independent justification; supply --sample-size-csrsquared from an independent source to remove this caveat", csr2)
    .assumed_note <- c(.assumed_note, "Cox-Snell R-squared auto-estimated from a full-candidate-model fit on THIS dataset (circular; supply --sample-size-csrsquared from an independent source for a non-circular justification)")
  }
  sample_size_source_disclosed <- if (metric_circular) sprintf("%s -- NOTE: %s.", sample_size_source, metric_circular_note) else sample_size_source
  ss <- cpm_sample_size(task, length(predictors), sample_size_source_disclosed, csrsquared = csr2,
                        rate = rate, timepoint = timepoint, meanfup = meanfup, shrinkage = shrinkage)
  sample_size_assumed_value <- csr2
}
if (length(.assumed_note)) msg("      NOTE: %s", paste(.assumed_note, collapse = "; "))
msg("      Riley lower bound: n=%d, events=%s (final_shrinkage=%.3f)", ss$sample_size, format(ss$events %||% NA), ss$final_shrinkage %||% NA)

msg("[3/10] variable selection (%s) + suppression-variable scan (CPM-03)", opt[["selection"]] %||% "prespecified")
selection_method <- opt[["selection"]] %||% "prespecified"
alpha_select <- num_opt("alpha-select", 0.20)
lasso_lambda <- opt[["lasso-lambda"]] %||% "lambda.1se"
force_selection <- .ms_cli_bool(opt[["force-selection"]])
sel <- cpm_select_predictors(dat_cc, predictors, selection_method, task, time_var, event_var,
                             alpha = alpha_select, lasso_lambda = lasso_lambda, seed = seed, force = force_selection)
predictors_selected <- sel$selected
msg("      selected %d/%d predictor(s): %s", length(predictors_selected), length(predictors), paste(predictors_selected, collapse = ", "))
if (length(sel$suppression_hits)) msg("      CPM-03: suppression signature on %s", paste(sel$suppression_hits, collapse = ", "))

msg("[4/10] final model fit (shared by discrimination/calibration/DCA/nomogram)")
fit <- cpm_fit(dat_cc, task, time_var, event_var, predictors_selected, time_unit = time_unit, primary_horizon = primary_horizon)
model_hash <- cpm_spec_hash(predictors_selected, task, time_var, event_var, cc$n_cc)
lp_dev <- cpm_lp(fit)
# datadist set once, early: rms::Survival()/summary.rms() consult it, and
# for task=prognostic that happens as early as the calibration/DCA steps
# below, well before the nomogram step would otherwise have set it first.
cpm_set_datadist(dat_cc)

msg("[5/10] discrimination")
c_kind <- "Harrell's C-index"
if (identical(task, "prognostic")) {
  c_app <- cpm_harrell_c(task, lp_dev, y_time = dat_cc[[time_var]], y_event = dat_cc[[event_var]])
  uno <- cpm_uno_c(lp_dev, dat_cc[[time_var]], dat_cc[[event_var]])
} else {
  p_dev <- stats::predict(fit, type = "fitted")
  c_app <- cpm_harrell_c(task, p_dev, y_binary = dat_cc[[event_var]])
  uno <- list(C = NA_real_, se = NA_real_)
}
# Normal-approximation CI at the requested --alpha (default 0.05 -> 95%),
# not a literal 1.96 (see cpm_z_ci()) -- used for the apparent/Uno rows in
# tables/performance.md; the boot_corrected row keeps its own bootstrap CI.
c_app_ci <- cpm_z_ci(c_app$C, c_app$se, alpha = alpha)
uno_ci <- if (is.finite(uno$C) && is.finite(uno$se)) cpm_z_ci(uno$C, uno$se, alpha = alpha) else c(low = NA_real_, high = NA_real_)

msg("[6/10] bootstrap internal validation (B=%s)", opt[["boot-B"]] %||% 1000)
boot_B <- as.integer(num_opt("boot-B", 1000))
bv <- cpm_bootstrap_validate(fit, dat_cc, task, time_var, event_var, predictors_selected, selection_method,
                             alpha = alpha_select, lasso_lambda = lasso_lambda, B = boot_B, seed = seed,
                             force_selection = force_selection, ci_alpha = alpha)
discrimination <- list(apparent_C = c_app$C, corrected_C = bv$corrected_C, optimism_C = bv$optimism_C,
                       ci_low = bv$ci_low, ci_high = bv$ci_high, uno_C = uno$C, engine = bv$engine,
                       corrected_slope = bv$corrected_slope, optimism_slope = bv$optimism_slope,
                       slope_ci_low = bv$slope_ci_low %||% NA_real_, slope_ci_high = bv$slope_ci_high %||% NA_real_)

split_sample_requested <- .ms_cli_bool(opt[["split-sample"]])
split_result <- NULL
split_sample_info <- NULL
if (split_sample_requested) {
  split_ratio <- num_opt("split-ratio", 0.7)
  idx <- sample.int(nrow(dat_cc), size = floor(split_ratio * nrow(dat_cc)))
  train_s <- dat_cc[idx, , drop = FALSE]; test_s <- dat_cc[-idx, , drop = FALSE]
  fit_s <- cpm_fit(train_s, task, time_var, event_var, predictors_selected, time_unit = time_unit, primary_horizon = primary_horizon)
  lp_test_s <- cpm_lp(fit_s, newdata = test_s)
  split_result <- if (identical(task, "prognostic")) cpm_harrell_c(task, lp_test_s, y_time = test_s[[time_var]], y_event = test_s[[event_var]])$C else
    cpm_harrell_c(task, stats::predict(fit_s, newdata = test_s, type = "fitted"), y_binary = test_s[[event_var]])$C
  msg("      split-sample (%.0f/%.0f) sensitivity C = %.3f (SENSITIVITY ONLY, not the primary internal validation)", split_ratio * 100, (1 - split_ratio) * 100, split_result)
  # split_sample_info: carries the ratio+C into the drafted Results sentence
  # (cpm_report.R's r5), tables/performance.md, and results.json below --
  # previously this number reached ONLY stdout (P2/acceptance finding).
  split_sample_info <- list(ratio = split_ratio, c = split_result, n_test = nrow(test_s))
  ms_flow_input(nrow(dat_cc), analysis_id = "split_sample_sensitivity")
  ms_flow_exclude(nrow(train_s), "Assigned to the split-sample training set",
                  analysis_id = "split_sample_sensitivity")
  ms_flow_analysed(nrow(test_s), analysis_id = "split_sample_sensitivity")
}

msg("[7/10] calibration")
hl_enabled <- bool_opt("hl-test", FALSE)
km_curve_for_hl <- NULL
if (identical(task, "prognostic")) {
  citl <- cpm_citl(task, lp_dev, y_time = dat_cc[[time_var]], y_event = dat_cc[[event_var]], horizon = primary_horizon, surv_fn = rms::Survival(fit))
  # CPM-07's 200/200 floor must be evaluated on events/non-events AT the
  # primary horizon, not over the whole follow-up (the old eval_events <-
  # n_events / eval_nonevents <- cc$n_cc - n_events counted every event
  # regardless of when it happened, so it could report the floor met when
  # the set actually usable for a horizon-specific curve was far smaller --
  # caught on this module's own acceptance run). Subjects censored before
  # the horizon are neither a confirmed event nor a confirmed non-event AT
  # that horizon and are excluded from both counts, mirroring how
  # rms::calibrate()'s own KM grouping treats them.
  horizon_event <- dat_cc[[time_var]] <= primary_horizon & dat_cc[[event_var]] == 1
  horizon_nonevent <- dat_cc[[time_var]] >= primary_horizon & !horizon_event
  eval_events <- sum(horizon_event, na.rm = TRUE); eval_nonevents <- sum(horizon_nonevent, na.rm = TRUE)
  p_for_curve <- 1 - rms::Survival(fit)(primary_horizon, lp_dev)
  # E9 note: y_for_curve codes subjects censored before the horizon as 0 (non-event). It is used only by
  # cpm_calibration_stats() for non-Brier numeric stats; the prognostic Brier is IPCW-weighted (cpm_ipcw_brier()).
  y_for_curve <- as.integer(horizon_event)
  hl_res <- NULL
} else {
  p_for_curve <- stats::predict(fit, type = "fitted")
  y_for_curve <- dat_cc[[event_var]]
  citl <- cpm_citl(task, lp_dev, y_binary = dat_cc[[event_var]])
  eval_events <- sum(y_for_curve == 1); eval_nonevents <- sum(y_for_curve == 0)
  hl_res <- if (isTRUE(hl_enabled) && requireNamespace("ResourceSelection", quietly = TRUE))
    tryCatch(ResourceSelection::hoslem.test(y_for_curve, p_for_curve, g = 10), error = function(e) NULL) else NULL
}
curve_drawn <- eval_events >= 200 && eval_nonevents >= 200
if (identical(task, "prognostic")) {
  # Moderate calibration curve via rms::calibrate(cmethod="KM") (build spec
  # sec 5.4/9.1's mandated engine for survival calibration): the previous
  # loess-on-naive-binary-indicator curve coded every subject censored
  # before the horizon as event-free, which understated observed risk and
  # made the FIGURE contradict the O/E ratio printed in its own legend on
  # the same run -- see cpm_moderate_calibration_km()'s own comment.
  cal_curve_data <- if (curve_drawn) cpm_moderate_calibration_km(fit, time_var, event_var, primary_horizon, alpha = alpha) else NULL
  if (isTRUE(hl_enabled)) {
    # Censoring-aware HL analogue computed on the SAME KM-grouped
    # predicted/observed pairs the curve above uses (cpm_hl_km()), not
    # hoslem.test() on the naive 0/1 "event by horizon" indicator, which
    # has the identical censoring-blind problem the curve just moved away
    # from.
    km_curve_for_hl <- cal_curve_data %||% cpm_moderate_calibration_km(fit, time_var, event_var, primary_horizon, alpha = alpha)
    hl_res <- cpm_hl_km(km_curve_for_hl)
  }
} else {
  cal_curve_data <- if (curve_drawn) cpm_moderate_calibration(p_for_curve, y_for_curve, alpha = alpha) else NULL
}
cal_stats <- cpm_calibration_stats(p_for_curve, y_for_curve)
calibration <- list(citl = citl, corrected_slope = bv$corrected_slope, curve_drawn = curve_drawn,
                    hl = list(enabled = hl_enabled, chisq = if (!is.null(hl_res)) unname(hl_res$statistic) else NA_real_,
                             p = if (!is.null(hl_res)) hl_res$p.value else NA_real_,
                             g = if (!is.null(hl_res) && !is.null(hl_res$g)) hl_res$g else 10),
                    stats = cal_stats)

msg("[8/10] decision curve analysis")
dca_thresh_range <- num_csv_list(opt[["dca-thresholds"]])
if (length(dca_thresh_range) != 2) stop("MS_INVALID_PARAMETER: --dca-thresholds needs exactly two numbers 'lo,hi' (the pre-specified clinically relevant range).", call. = FALSE)
dca_harm <- num_opt("dca-harm", 0)
dca_prevalence <- num_opt("dca-prevalence")
if (identical(design, "case-control") && is.na(dca_prevalence)) {
  stop("MS_MISSING_PARAMETER: --dca-prevalence is required when --design case-control (P2 sec 7.1).", call. = FALSE)
}
harm_arg <- if (dca_harm != 0) stats::setNames(list(dca_harm), "risk_score") else NULL
if (identical(task, "prognostic")) {
  risk_col_dat <- dat_cc; risk_col_dat$risk_score <- 1 - rms::Survival(fit)(primary_horizon, lp_dev)
  dca_full <- cpm_dca(task, risk_col_dat, "risk_score", time_var = time_var, event_var = event_var,
                      horizon = primary_horizon, thresholds = seq(0.01, 0.99, by = 0.01), harm = harm_arg, prevalence = dca_prevalence)
} else {
  risk_col_dat <- dat_cc; risk_col_dat$risk_score <- stats::predict(fit, type = "fitted")
  dca_full <- cpm_dca(task, risk_col_dat, "risk_score", event_var = event_var,
                      thresholds = seq(0.01, 0.99, by = 0.01), harm = harm_arg, prevalence = dca_prevalence)
}
dca_full$row_kind <- ifelse(dca_full$variable == "all", "Treat All", ifelse(dca_full$variable == "none", "Treat None", "Model"))
# Nearest-threshold match, not exact equality: dca_full's own threshold grid
# is seq(0.01, 0.99, by=0.01), so an arbitrary --dca-thresholds midpoint
# (e.g. mean(0.05, 0.50) = 0.275) will never equal a grid value exactly --
# an early version of this function used `abs(diff) < 1e-9` and silently
# returned an all-NA row (and an all-NA "NA additional true positives per
# 100 patients" sentence in the draft) whenever that happened, caught while
# eyeballing this module's own smoke-test output.
.mk_range_row <- function(thr) {
  model_rows <- dca_full[dca_full$row_kind == "Model", ]
  all_rows <- dca_full[dca_full$row_kind == "Treat All", ]
  m <- model_rows[which.min(abs(model_rows$threshold - thr)), ]
  a <- all_rows[which.min(abs(all_rows$threshold - thr)), ]
  data.frame(threshold = m$threshold, net_benefit_model = m$net_benefit, net_benefit_all = a$net_benefit)
}
thr_grid <- unique(sort(c(dca_thresh_range, mean(dca_thresh_range))))
range_table <- do.call(rbind, lapply(thr_grid, .mk_range_row))
dca <- list(range_table = range_table, full = dca_full, harm = dca_harm, prevalence = dca_prevalence, thresholds_used = dca_thresh_range)

msg("[9/10] nomogram")
presentation <- csv_list(opt[["presentation"]] %||% "nomogram,equation")
nomogram_nint <- as.integer(num_opt("nomogram-nint", 50))
nomogram_built <- "nomogram" %in% presentation
nom_fidelity <- NULL; nom_nonmono <- character(0); nom_negligible <- character(0)
nom_obj <- NULL; nom_plot_obj <- NULL; nom_label_every <- 1L
if (nomogram_built) {
  # vnames="names" (the default) so this object stays indexed by RAW
  # predictor name -- cpm_nomogram_fidelity() and the monotonicity table
  # below both look predictors up by name, and would silently find nothing
  # if the object were keyed by --labels text instead.
  nom_obj <- cpm_nomogram(fit, dat_cc, task, horizon = horizon, nint = nomogram_nint, time_unit = time_unit)
  nom_fidelity <- cpm_nomogram_fidelity(nom_obj, fit, dat_cc, task, predictors_selected, horizon = horizon, primary_horizon = primary_horizon)
  nom_nonmono <- nom_fidelity$monotonicity$predictor[!nom_fidelity$monotonicity$monotonic]
  nom_negligible <- nom_fidelity$monotonicity$predictor[nom_fidelity$monotonicity$negligible_span]
  msg("      read-off fidelity: max=%.4f mean=%.4f p95=%.4f (n=%d)", nom_fidelity$max_error, nom_fidelity$mean_error, nom_fidelity$p95_error, nom_fidelity$n)
  # A SEPARATE display-only copy, ALWAYS built with label_predictor_axes=TRUE
  # (small per-variable tick grids -- P2/acceptance finding: at nint=50 a
  # continuous predictor axis with no explicit grid renders as a solid,
  # unlabelled tick smear, e.g. "Age at diagnosis, years" as four crammed
  # labels over a ~17-point span) and, when --labels was supplied, also
  # vnames="labels" so --labels (already threaded into the shared fit via
  # cpm_apply_var_labels(), and already reaching every table/prose sentence
  # via .cpm_lbl()) reaches the nomogram FIGURE too. Previously this second
  # object was built ONLY when var_labels was non-NULL and reused nom_obj's
  # dense default predictor grid otherwise -- every run without --labels
  # silently plotted the illegible dense-grid figure. Only used for plot();
  # every internal computation above (fidelity, monotonicity) used nom_obj,
  # which keeps the fine nint-resolution grid label_predictor_axes must
  # never be applied to.
  ## nint = 10 for the DISPLAY copy only: rms::plot.nomogram() labels the
  ## Points / Total Points / Linear Predictor axes at pretty(n = nint)
  ## ticks, i.e. 51 overprinted labels at nint=50 (2026-08-22 figure
  ## audit). The predictor axes carry their own explicit grids, and every
  ## fidelity / monotonicity number still comes from nom_obj at
  ## --nomogram-nint, so nothing reported changes.
  nom_plot_obj <- cpm_nomogram(fit, dat_cc, task, horizon = horizon, nint = 10L, time_unit = time_unit,
                               vnames = if (!is.null(var_labels)) "labels" else "names",
                               label_predictor_axes = TRUE, range_only = nom_negligible)
  # label.every: with label_predictor_axes=TRUE the predictor axes are
  # already a small explicit grid (.cpm_predictor_grid()), so no further
  # thinning is needed at plot time. (Previously this was the ONLY lever
  # available to fight nint=50's default density, thinning every axis
  # including ones a custom grid now already keeps sparse.)
  ## rms::plot.nomogram() labels the Points / Total Points / Linear
  ## Predictor axes at pretty(n = nint) ticks, i.e. 51 labels at nint=50
  ## (2026-08-22 figure audit: solid overprinted label smear). label.every
  ## thins those three axes back to ~10 printed labels; the predictor axes
  ## already carry their own small grids and are unaffected.
  nom_label_every <- 1L
}

external <- NULL
if (!is.null(opt[["external-data"]])) {
  msg("      external validation: %s (same fit, no re-estimation)", opt[["external-data"]])
  ext_dat_raw <- cpm_read_data(opt[["external-data"]])
  ext_cc <- cpm_complete_case(ext_dat_raw, complete_vars)
  ext_dat <- ext_cc$data
  if (identical(task, "prognostic")) ext_dat <- cpm_apply_time_unit(ext_dat, time_var, time_unit)
  external <- cpm_external_eval(fit, task, ext_dat, time_var = time_var, event_var = event_var, horizon = c(primary_horizon), ci_alpha = alpha)
  ms_flow_input(ext_cc$n_total, analysis_id = "external")
  ms_flow_exclude(ext_cc$n_dropped, "Incomplete external validation variables", analysis_id = "external")
  ms_flow_analysed(external$n, analysis_id = "external", n_events = external$n_events)
  external_c_ci <- cpm_z_ci(external$C$C, external$C$se, alpha = alpha)
  # E9: prognostic external Brier must be censoring-aware (IPCW at the primary horizon); the old call scored
  # the overall event indicator against the horizon risk. Withheld when riskRegression is unavailable.
  external_brier <- if (identical(task, "prognostic")) {
    ipcw_ext <- cpm_ipcw_brier(external$risk, ext_dat[[time_var]], ext_dat[[event_var]], primary_horizon)
    if (is.null(ipcw_ext)) NA_real_ else ipcw_ext$value
  } else tryCatch(cpm_calibration_stats(external$risk, ext_dat[[event_var]])$stats[["Brier"]], error = function(e) NA_real_)
}

# ----------------------------------------------------------------- output ----
msg("[10/10] tables, figures, QC, TRIPOD checklist, draft")

coef_table <- cpm_coefficients_table(fit, task, predictors_selected, cc$n_cc, n_events, model_hash, alpha = alpha)
et_coef <- new_effect_table()
for (i in seq_len(nrow(coef_table))) {
  r <- coef_table[i, ]
  et_coef <- add_effect_rows(et_coef, term = .cpm_lbl(r$term, var_labels), analysis_id = "final_model",
                             effect_type = r$effect_type, estimate = r$estimate, ci_low = r$ci_low, ci_high = r$ci_high,
                             ci_level = r$ci_level, p_value = r$p_value, n_unweighted = r$n_unweighted, n_events = r$n_events,
                             model_spec_hash = r$model_spec_hash, validate = TRUE)
}
render_effect_table_md(et_coef, title = "Table 2. Final model equation", reader_facing = TRUE,
                       display_names = c(estimate = sprintf("%s (%.0f%% CI)", unique(coef_table$effect_type)[1], 100 * (1 - alpha))),
                       footnote = sprintf("%s (%.0f%% CI), exponentiated coefficients from a single %s model, N=%d%s. The nomogram, calibration curve, and decision-curve analysis use this same fitted model; machine-readable identifiers are retained in provenance/.",
                                          unique(coef_table$effect_type)[1], 100 * (1 - alpha), if (identical(task, "prognostic")) "Cox" else "logistic",
                                          cc$n_cc, if (!is.na(n_events)) sprintf(", %d events", n_events) else ""),
                       path = file.path(outdir, "tables", paste0(prefix, "_model_coefficients.md")))
utils::write.csv(coef_table, file.path(outdir, "tables", paste0(prefix, "_model_coefficients.csv")), row.names = FALSE)

# citl_row_term/citl_row_notes: a single O/E ratio number (target 1.0) is a
# DIFFERENT quantity from the offset-logit calibration intercept (target
# 0.0) that Methods describes -- both used to share the row label
# "calibration_in_the_large" with only a terse, CSV-only "oe_ratio" note to
# tell them apart, contradicting Van Calster 2019 (PMID 31842878, this
# module's own cited source), which reserves "calibration intercept" for the
# target-0 quantity. The prognostic row is now labelled for what it is; the
# diagnostic row keeps the term this module's Methods paragraph actually
# describes.
citl_val <- calibration$citl$value %||% NA_real_
citl_row_term <- if (identical(task, "prognostic")) "Observed/expected event ratio" else "calibration_in_the_large"
citl_row_notes <- if (identical(task, "prognostic")) "oe_ratio; target 1.0 (perfect agreement on average); no CI computed by this engine" else "offset-logit calibration intercept; target 0.0"
# effect_type (machine-readable, not just the Term prose above): the SAME
# conflation the module's headline safety claim is about used to survive in
# the machine columns -- results.json's "citl" key and this row's
# effect_type were BOTH "cal_intercept"/"citl" for a PROGNOSTIC run even
# though the value stored there is an observed/expected RATIO (target 1.0),
# not a calibration-in-the-large log-odds INTERCEPT (target 0.0) -- P2/
# acceptance finding. "oe_ratio" is accepted by EFFECT_TYPE_VOCAB's own
# "other values accepted with a warning, not rejected" rule (_shared/scripts/
# effect_table.R); "cal_intercept"/"citl" are kept for the diagnostic path,
# where the stored value really is that log-odds intercept.
citl_row_effect_type <- if (identical(task, "prognostic")) "oe_ratio" else "cal_intercept"

# Table 3's own two discrimination rows (apparent Harrell's vs apparent
# Uno's) used to share the identical Term "discrimination" with different
# numbers and no distinguishing column actually rendered in the markdown
# (test_name is a real effect_table.R column, but render_effect_table_md()/
# format_effect_table_for_display() -- both in the read-only _shared layer --
# never render it). Folding the statistic's name into the Term text itself
# is a fix this module CAN make without touching _shared (MUST rule 14, P2
# sec 13.3).
harrell_term <- sprintf("discrimination (%s)", c_kind)
uno_term <- "discrimination (Uno's C, IPCW)"

et_perf <- new_effect_table()
et_perf <- add_effect_rows(et_perf, term = harrell_term, analysis_id = "apparent", effect_type = "c_index",
                           estimate = discrimination$apparent_C, ci_low = c_app_ci["low"], ci_high = c_app_ci["high"],
                           ci_level = 1 - alpha, n_unweighted = cc$n_cc, n_events = n_events,
                           test_name = c_kind, model_spec_hash = model_hash, validate = TRUE)
et_perf <- add_effect_rows(et_perf, term = harrell_term, analysis_id = "boot_corrected", effect_type = "c_index",
                           estimate = discrimination$corrected_C, ci_low = discrimination$ci_low, ci_high = discrimination$ci_high,
                           ci_level = 1 - alpha, n_unweighted = cc$n_cc, n_events = n_events, test_name = c_kind, model_spec_hash = model_hash,
                           notes = sprintf("optimism=%.4f; engine=%s", discrimination$optimism_C, discrimination$engine), validate = TRUE)
if (!is.na(discrimination$uno_C)) {
  et_perf <- add_effect_rows(et_perf, term = uno_term, analysis_id = "apparent", effect_type = "c_index",
                             estimate = discrimination$uno_C, ci_low = uno_ci["low"], ci_high = uno_ci["high"],
                             ci_level = 1 - alpha, n_unweighted = cc$n_cc, n_events = n_events,
                             test_name = "Uno's C (IPCW)", model_spec_hash = model_hash, validate = TRUE)
}
et_perf <- add_effect_rows(et_perf, term = "calibration_slope", analysis_id = "boot_corrected", effect_type = "cal_slope",
                           estimate = discrimination$corrected_slope,
                           ci_low = discrimination$slope_ci_low, ci_high = discrimination$slope_ci_high,
                           ci_level = 1 - alpha, n_unweighted = cc$n_cc, n_events = n_events,
                           model_spec_hash = model_hash,
                           notes = sprintf("bootstrap CI; engine=%s", discrimination$engine), validate = TRUE)
et_perf <- add_effect_rows(et_perf, term = citl_row_term, analysis_id = "apparent", effect_type = citl_row_effect_type,
                           estimate = citl_val, ci_level = 1 - alpha, n_unweighted = cc$n_cc, n_events = n_events, model_spec_hash = model_hash,
                           notes = citl_row_notes, validate = TRUE)
# Brier score (spec sec 12's Table 3 elements). Diagnostic task: computed by
# cpm_calibration_stats() (CalibrationCurves::val.prob.ci.2); it does not
# itself return a CI for Brier, so this row has no ci_low/ci_high -- disclosed
# via the notes column rather than fabricated.
# E9 (verified defect): for task=prognostic the old code fed val.prob.ci.2()
# the horizon-specific 0/1 indicator in which subjects censored before the
# horizon were scored as NON-events (they were excluded only from the 200/200
# counts, not from this Brier), i.e. the Brier ignored censoring. Prognostic
# Brier is now the IPCW Brier at the primary horizon (cpm_ipcw_brier(), Graf
# 1999) when riskRegression is installed; otherwise the row is WITHHELD and
# brier_withheld_note is added to the Table 3 footnote.
brier_val <- NA_real_
brier_withheld_note <- NULL
if (identical(task, "prognostic")) {
  ipcw <- cpm_ipcw_brier(p_for_curve, dat_cc[[time_var]], dat_cc[[event_var]], primary_horizon)
  if (!is.null(ipcw)) {
    brier_val <- ipcw$value
    brier_engine <- ipcw$engine
  } else {
    brier_withheld_note <- "Brier score: not computed (censoring-aware Brier requires IPCW; riskRegression::Score was unavailable or failed). A naive Brier that scores subjects censored before the horizon as non-events was deliberately NOT reported."
    msg("      %s", brier_withheld_note)
  }
} else {
  brier_val <- tryCatch(calibration$stats$stats[["Brier"]], error = function(e) NA_real_)
  brier_engine <- NULL
}
if (!is.null(brier_val) && is.finite(brier_val)) {
  et_perf <- add_effect_rows(et_perf, term = "Brier score", analysis_id = "apparent", effect_type = "brier",
                             estimate = brier_val, ci_level = 1 - alpha, n_unweighted = cc$n_cc, n_events = n_events, model_spec_hash = model_hash,
                             notes = if (identical(task, "prognostic")) sprintf("development-set; IPCW Brier at the primary horizon (%s); no CI computed by this engine", brier_engine)
                                     else paste0("development-set",
                                            "; no CI computed by this engine (CalibrationCurves::val.prob.ci.2 does not return one for Brier)"),
                             validate = TRUE)
}
if (split_sample_requested && !is.null(split_sample_info)) {
  # Previously computed and printed to stdout ONLY (P2/acceptance finding) --
  # this row is the same C-index quantity as harrell_term's other rows, on a
  # single held-out 7:3 test split rather than the bootstrap; no CI is given
  # (a single split has no resampling distribution to draw one from).
  et_perf <- add_effect_rows(et_perf, term = harrell_term, analysis_id = "split_sample_sensitivity", effect_type = "c_index",
                             estimate = split_sample_info$c, ci_level = 1 - alpha, n_unweighted = split_sample_info$n_test,
                             test_name = c_kind, model_spec_hash = model_hash,
                             notes = sprintf("%.0f/%.0f train/test split-sample SENSITIVITY analysis (Steyerberg 2001, PMID 11470385) -- a single split, not the primary internal validation; no CI (single point estimate).",
                                             split_sample_info$ratio * 100, (1 - split_sample_info$ratio) * 100),
                             validate = TRUE)
}
if (!is.null(external)) {
  et_perf <- add_effect_rows(et_perf, term = harrell_term, analysis_id = "external", effect_type = "c_index",
                             estimate = external$C$C, ci_low = external_c_ci["low"], ci_high = external_c_ci["high"],
                             ci_level = 1 - alpha, n_unweighted = external$n, n_events = external$n_events,
                             test_name = c_kind, model_spec_hash = model_hash, validate = TRUE)
  et_perf <- add_effect_rows(et_perf, term = "calibration_slope", analysis_id = "external", effect_type = "cal_slope",
                             estimate = external$slope, ci_low = external$slope_ci_low, ci_high = external$slope_ci_high,
                             ci_level = 1 - alpha, n_unweighted = external$n, n_events = external$n_events,
                             model_spec_hash = model_hash, notes = "CI from the same coxph/glm refit that produces the slope",
                             validate = TRUE)
  ext_citl_row_term <- if (identical(task, "prognostic")) "Observed/expected event ratio" else "calibration_in_the_large"
  et_perf <- add_effect_rows(et_perf, term = ext_citl_row_term, analysis_id = "external", effect_type = citl_row_effect_type,
                             estimate = external$citl$value %||% NA_real_, ci_level = 1 - alpha, n_unweighted = external$n, n_events = external$n_events,
                             model_spec_hash = model_hash, notes = citl_row_notes, validate = TRUE)
  if (!is.null(external_brier) && is.finite(external_brier)) {
    et_perf <- add_effect_rows(et_perf, term = "Brier score", analysis_id = "external", effect_type = "brier",
                               estimate = external_brier, ci_level = 1 - alpha, n_unweighted = external$n, n_events = external$n_events,
                               model_spec_hash = model_hash, notes = "external cohort", validate = TRUE)
  }
}
# effect_label is passed explicitly rather than left to
# format_effect_table_for_display()'s own auto-inference (_shared/scripts/
# render_md.R, read-only to this module): that inference falls back to a
# HARD-CODED "Estimate (95% CI)" whenever a table mixes more than one
# effect_type (which tables/performance.md always does -- c_index, cal_slope,
# cal_intercept, brier all in the same table) REGARDLESS of the table's own
# ci_level column, so a --alpha other than 0.05 would print a "95% CI" header
# over what are actually (1-alpha)% intervals. Overriding effect_label here
# keeps the header honest without touching the read-only _shared layer.
perf_display <- et_perf
perf_display$term <- vapply(seq_len(nrow(perf_display)), function(i) {
  term <- perf_display$term[i]; analysis <- perf_display$analysis_id[i]
  prefix_word <- switch(analysis, apparent = "Apparent", boot_corrected = "Bootstrap-corrected", external = "External-validation", split_sample_sensitivity = "Split-sample sensitivity", "")
  term <- sub("^calibration_slope$", "calibration slope", term)
  if (nzchar(prefix_word)) paste(prefix_word, term) else term
}, character(1))
perf_display$notes <- vapply(seq_len(nrow(perf_display)), function(i) {
  analysis <- perf_display$analysis_id[i]
  if (identical(analysis, "boot_corrected")) sprintf("Bootstrap internal validation (B=%d).", boot_B)
  else if (identical(analysis, "split_sample_sensitivity")) "Sensitivity analysis; not the primary internal validation."
  else if (identical(analysis, "external")) "Original fitted model evaluated without re-estimating coefficients."
  else if (identical(perf_display$effect_type[i], "oe_ratio")) "Target 1.0 indicates perfect agreement on average; no confidence interval was computed."
  else if (identical(perf_display$effect_type[i], "brier")) (if (identical(task, "prognostic")) "Development-set IPCW Brier at the primary horizon; no confidence interval was computed." else "Development-set value; no confidence interval was computed.")
  else ""
}, character(1))
render_effect_table_md(perf_display, title = "Table 3. Model performance", reader_facing = TRUE,
                       display_names = c(estimate = sprintf("Estimate (%.0f%% CI)", 100 * (1 - alpha))),
                       effect_label = sprintf("Estimate (%.0f%% CI)", 100 * (1 - alpha)),
                       footnote = sprintf("Discrimination CI is a %.0f%% normal-approximation interval on the C-statistic's own SE (Harrell's versus Uno's C are named directly in the Variable column, a different quantity when both are shown). Bootstrap internal validation used B=%d repetitions.%s", 100 * (1 - alpha), boot_B,
                                         if (!is.null(brier_withheld_note)) paste0(" ", brier_withheld_note) else ""),
                       path = file.path(outdir, "tables", paste0(prefix, "_performance.md")))
utils::write.csv(et_perf, file.path(outdir, "tables", paste0(prefix, "_performance.csv")), row.names = FALSE)

# pmsampsize::pmsampsize()'s own results_table prints raw internal column
# names (Samp_size, Shrinkage, Parameter, CS_Rsq, Max_Rsq, Nag_Rsq, EPP) and
# marks its binding criterion with a bare "Criteria 3 *" row label -- neither
# is meant for a reader. Renamed to reader-facing labels here; the asterisk
# (pmsampsize's own "this is the criterion that set the final N" marker) is
# moved into the footnote instead of left as an unexplained symbol in a row
# label. `pmsampsize_binding_criterion` records which raw criterion won, for
# anyone comparing against pmsampsize's own console output.
.SS_COL_MAP <- c(Samp_size = "sample_size", Shrinkage = "shrinkage", Parameter = "parameters",
                 CS_Rsq = "cox_snell_r2_assumed", Max_Rsq = "max_r2", Nag_Rsq = "nagelkerke_r2", EPP = "events_per_parameter")
ss_tab <- if (!is.null(ss$results_table)) {
  rt <- as.data.frame(ss$results_table)
  raw_criterion <- rownames(rt)
  binding <- raw_criterion[grepl("\\*", raw_criterion, fixed = FALSE)]
  if (!length(binding)) {
    # pmsampsize does NOT always mark the binding criterion with a "*" in its
    # own rownames -- verified by hand: type="s" (prognostic) sometimes does
    # ("Criteria 3 *"/"Final SS"), type="b" (diagnostic) never does (its last
    # row is bare "Final", no asterisk anywhere), so the grepl() above always
    # returns character(0) on a diagnostic run and the footnote silently fell
    # back to "n/a" even when the binding criterion was plainly determinable
    # (P2/acceptance finding: "Criteria 1 (390)"). When no row is
    # asterisk-marked, the binding criterion is whichever "Criteria N" row
    # shares the SAME Samp_size as the "Final" row (pmsampsize always sets
    # Final's N to the max of the individual criteria, so at least one
    # criterion row always matches).
    final_ix <- grepl("^Final", raw_criterion)
    if (any(final_ix) && "Samp_size" %in% names(rt)) {
      final_n <- rt$Samp_size[final_ix][1]
      binding <- raw_criterion[!final_ix & rt$Samp_size == final_n]
    }
  }
  criterion_clean <- trimws(gsub("*", "", raw_criterion, fixed = TRUE))
  rt <- cbind(criterion = criterion_clean, rt); rownames(rt) <- NULL
  if (all(names(.SS_COL_MAP) %in% names(rt))) {
    names(rt)[match(names(.SS_COL_MAP), names(rt))] <- unname(.SS_COL_MAP)
  }
  attr(rt, "pmsampsize_binding_criterion") <- binding
  rt
} else data.frame(criterion = "Final", sample_size = ss$sample_size)
render_md_table(ss_tab, title = "Table 1. Sample size (pmsampsize / Riley et al.)",
               footnote = sprintf("Assumed source: %s. Actual analytic N=%d%s (%s Riley lower bound of %d). Binding criterion: %s (pmsampsize's own terminology; see Riley et al. for what each numbered criterion tests).",
                                  ss$assumed_source %||% sample_size_source, cc$n_cc, if (!is.na(n_events)) sprintf(", %d events", n_events) else "",
                                  if (cc$n_cc >= ss$sample_size) "meets" else "BELOW", round(ss$sample_size),
                                  if (length(attr(ss_tab, "pmsampsize_binding_criterion"))) trimws(gsub("*", "", attr(ss_tab, "pmsampsize_binding_criterion")[1], fixed = TRUE)) else "n/a"),
               path = file.path(outdir, "tables", paste0(prefix, "_sample_size.md")))
utils::write.csv(ss_tab, file.path(outdir, "tables", paste0(prefix, "_sample_size.csv")), row.names = FALSE)

dca_disp <- dca$range_table
dca_disp$net_benefit_model <- round(dca_disp$net_benefit_model, 4)
dca_disp$net_benefit_all <- round(dca_disp$net_benefit_all, 4)
render_md_table(dca_disp, title = "Table 4. Decision curve analysis at the pre-specified threshold range",
               footnote = sprintf("Pre-specified range: %.2f to %.2f (P2/Vickers 2019: stated in advance, never read off the curve). Full curve (0.01-0.99) in figures/dca.png; Treat-None row omitted here (its per-100 scaling produces large uninterpretable negative numbers -- P2 sec 7.1), still drawn in the figure.",
                                  dca_thresh_range[1], dca_thresh_range[2]),
               path = file.path(outdir, "tables", paste0(prefix, "_dca_summary.md")))
utils::write.csv(dca$full, file.path(outdir, "tables", paste0(prefix, "_dca_summary.csv")), row.names = FALSE)

# Table 5 (build spec sec 12: candidate variable, univariable P, conditional
# coefficient, bootstrap inclusion frequency) -- previously an entirely
# different, INCOMPLETE schema per selection method ('predictor|p_value|
# selected' for univariable, 'term|coef' penalized betas for lasso, nothing
# at all for prespecified/backward since sel$detail was NULL for those two),
# missing both the conditional coefficient and the bootstrap inclusion
# frequency columns for every method (P2/acceptance finding). Unified here
# across all four --selection methods.
uni_screen_full <- tryCatch(cpm_univariable_screen(dat_cc, predictors, task, time_var, event_var, alpha = alpha_select),
                            error = function(e) NULL)
cond_beta_map <- stats::setNames(sel$suppression$conditional_beta, sel$suppression$predictor)
incl_freq_map <- switch(selection_method,
  prespecified = stats::setNames(rep(100, length(predictors)), predictors),
  backward = {
    kept <- tryCatch(attr(bv$raw, "kept"), error = function(e) NULL)
    if (!is.null(kept)) stats::setNames(100 * colMeans(kept), colnames(kept)) else stats::setNames(rep(NA_real_, length(predictors)), predictors)
  },
  stats::setNames(rep(NA_real_, length(predictors)), predictors))
if (selection_method %in% c("univariable", "lasso") && !is.null(bv$inclusion_freq)) {
  incl_freq_map <- bv$inclusion_freq
}
selection_detail <- data.frame(
  candidate_predictor = predictors,
  selected_in_final_model = predictors %in% predictors_selected,
  univariable_p = if (!is.null(uni_screen_full)) uni_screen_full$p_value[match(predictors, uni_screen_full$predictor)] else rep(NA_real_, length(predictors)),
  conditional_coefficient = unname(cond_beta_map[predictors]),
  bootstrap_inclusion_pct = unname(incl_freq_map[predictors]),
  stringsAsFactors = FALSE)
if (identical(selection_method, "lasso") && !is.null(sel$detail)) {
  # LASSO's own penalized coefficients (a DIFFERENT quantity from the
  # reported model's unpenalized coefficients in tables/model_coefficients.md
  # -- glmnet shrinks these toward 0) are additionally reported, matched to
  # candidate_predictor, so a reader is not left comparing the wrong beta.
  lasso_map <- stats::setNames(sel$detail$coef, sel$detail$term)
  selection_detail$lasso_penalized_coef <- vapply(predictors, function(p) {
    # E4: exact predictor->dummy mapping (assign-based, from cpm_lasso_select), not a name prefix (x1 vs x10)
    hit <- sel$detail$term[!is.na(sel$detail$predictor) & sel$detail$predictor == p]
    if (length(hit)) unname(lasso_map[hit[1]]) else NA_real_
  }, numeric(1))
}
utils::write.csv(selection_detail, file.path(outdir, "qc", paste0(prefix, "_selection_detail.csv")), row.names = FALSE)
detail_disp <- selection_detail
# P values through _shared's fmt_p() (bare style, table-cell-appropriate),
# NOT raw R numeric formatting -- P2/acceptance finding: '2.622999e-03' in a
# reader-facing table. Same for the other numeric columns (fixed 4dp; a
# consistent, non-scientific-notation format, matching the module's own
# convention elsewhere).
detail_disp$univariable_p <- vapply(detail_disp$univariable_p, function(pv) fmt_p(pv, style = "bare"), character(1))
detail_disp$conditional_coefficient <- fmt_num(detail_disp$conditional_coefficient, digits = 4)
detail_disp$bootstrap_inclusion_pct <- ifelse(is.na(selection_detail$bootstrap_inclusion_pct), "--", sprintf("%.0f%%", selection_detail$bootstrap_inclusion_pct))
if ("lasso_penalized_coef" %in% names(detail_disp)) detail_disp$lasso_penalized_coef <- fmt_num(detail_disp$lasso_penalized_coef, digits = 4)
render_md_table(detail_disp, title = "Supplementary diagnostic: variable selection detail",
               footnote = sprintf(paste("Selection method: %s. univariable_p: unadjusted univariable-screening P value for EVERY candidate",
                                        "(alpha=%.2f governs selection only for --selection univariable). conditional_coefficient: beta from",
                                        "the FULL candidate-predictor model (suppression-variable scan; qc/predictor_diagnostics.md), NOT the",
                                        "final selected-model coefficient in tables/model_coefficients.md. bootstrap_inclusion_pct: %% of",
                                        "successful bootstrap resamples that retained the predictor (100%% for prespecified, since nothing is",
                                        "data-driven there; \"--\" when the selection method's bootstrap engine does not track this).%s"),
                                  selection_method, alpha_select,
                                  if (identical(selection_method, "lasso")) " lasso_penalized_coef: glmnet's own penalized beta at the chosen lambda, a DIFFERENT quantity from conditional_coefficient/model_coefficients.md (shrunk toward 0)." else ""),
               path = file.path(outdir, "qc", paste0(prefix, "_selection_detail.md")))
utils::write.csv(sel$suppression, file.path(outdir, "qc", paste0(prefix, "_predictor_diagnostics.csv")), row.names = FALSE)
render_md_table(sel$suppression, title = "Suppression-variable scan (CPM-03): marginal vs conditional coefficient",
               footnote = "flagged = sign flip between marginal and conditional coefficient, or |conditional| > 2x|marginal| (P2 sec 4.3).",
               path = file.path(outdir, "qc", paste0(prefix, "_predictor_diagnostics.md")))

# ---- figures ----
if (curve_drawn) {
  # Title always states the horizon (prognostic) so the figure cannot be read
  # in isolation from which prediction time point it calibrates; a rug of the
  # actual predicted-risk distribution is added underneath so a curve
  # excursion driven by a handful of subjects at a sparse tail is visible as
  # sparse, not mistaken for a densely-supported miscalibration (Austin &
  # Steyerberg 2014, this module's own cited backing for the curve, plot the
  # predicted-risk distribution alongside for exactly this reason).
  cal_title <- if (identical(task, "prognostic"))
    sprintf("%s-%s calibration (slope = %.3f)", primary_horizon, tolower(time_unit %||% ""), discrimination$corrected_slope)
  else
    sprintf("Calibration (slope = %.3f)", discrimination$corrected_slope)
  rug_df <- data.frame(predicted = p_for_curve[is.finite(p_for_curve)])
  cal_plot_data <- transform(cal_curve_data, curve_label = "Observed calibration", band_label = "95% confidence band")
  ideal_df <- data.frame(predicted = c(0, 1), observed = c(0, 1), line_label = "Ideal")
  cal_g <- ggplot2::ggplot(cal_plot_data, ggplot2::aes(x = predicted, y = observed)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper, fill = band_label), alpha = 0.15) +
    ggplot2::geom_line(ggplot2::aes(color = curve_label), linewidth = 0.8) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::geom_rug(data = rug_df, mapping = ggplot2::aes(x = predicted), inherit.aes = FALSE, sides = "b", alpha = 0.2) +
    ggplot2::geom_line(data = ideal_df, mapping = ggplot2::aes(x = predicted, y = observed, linetype = line_label), inherit.aes = FALSE, color = "grey40") +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::scale_color_manual(values = c("Observed calibration" = "black")) +
    ggplot2::scale_fill_manual(values = c("95% confidence band" = "grey70")) +
    ggplot2::scale_linetype_manual(values = c("Ideal" = "dashed")) +
    ggplot2::labs(x = "Predicted probability (risk)", y = "Observed proportion", title = cal_title,
                  color = NULL, fill = NULL, linetype = NULL) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11), legend.position = "bottom")
  ms_content_ggsave(file.path(outdir, "figures", paste0(prefix, "_calibration.png")), cal_g, width = 6, height = 6, dpi = 300, bg = "white")
  ms_content_ggsave(file.path(outdir, "figures", paste0(prefix, "_calibration.pdf")), cal_g, width = 6, height = 6)
}

dca_plot_df <- dca$full[dca$full$threshold <= 0.99, ]
# See cpm_dca_ylim()'s own comment (cpm_core.R) for why this clips rather
# than expands the y-axis.
dca_ylim <- cpm_dca_ylim(dca_plot_df)
# Title states the prediction horizon (prognostic task) -- the net benefit
# curve is specific to a single horizon's risk score, exactly like the
# calibration figure's own title a few lines above; a bare "Decision curve
# analysis" title previously left that horizon undisclosed on the figure
# itself (P2/acceptance minor -- troubleshooting.md's own entry shows how
# much a mismatched horizon can matter when a figure is read in isolation).
dca_title <- if (identical(task, "prognostic"))
  sprintf("Decision curve analysis (%s-%s risk)", primary_horizon, tolower(time_unit %||% "")) else
  "Decision curve analysis"
dca_g <- ggplot2::ggplot(dca_plot_df, ggplot2::aes(x = threshold, y = net_benefit, color = row_kind)) +
  ggplot2::geom_line(ggplot2::aes(linetype = row_kind), linewidth = 0.8) +
  ggplot2::coord_cartesian(ylim = dca_ylim) +
  ggplot2::geom_vline(xintercept = dca_thresh_range, linetype = "dotted", color = "grey40") +
  ggplot2::scale_linetype_manual(values = c("Model" = "solid", "Treat All" = "dashed", "Treat None" = "dashed")) +
  ggplot2::labs(x = "Risk threshold", y = "Net Benefit", color = NULL, linetype = NULL,
               title = dca_title,
               subtitle = sprintf("Pre-specified threshold range: %.2f to %.2f", dca_thresh_range[1], dca_thresh_range[2])) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(plot.title = ggplot2::element_text(size = 11), legend.position = "bottom")
ms_content_ggsave(file.path(outdir, "figures", paste0(prefix, "_dca.png")), dca_g, width = 6.5, height = 5, dpi = 300, bg = "white")
ms_content_ggsave(file.path(outdir, "figures", paste0(prefix, "_dca.pdf")), dca_g, width = 6.5, height = 5)

if (nomogram_built && length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied)) {
  nom_content <- ms_content_nomogram_display(nom_plot_obj,event_var)
  draw_nomogram <- function() plot(nom_content,label.every=nom_label_every,force.label=TRUE,cex.axis=0.75)
  attr(draw_nomogram,"content_title") <- "";attr(draw_nomogram,"content_caption") <- ""
  attr(draw_nomogram,"content_variables") <- unique(c(predictors_selected,event_var))
  attr(draw_nomogram,"content_reference") <- "Predictor points sum to total points, which map through the fitted model to the displayed outcome probability; no effect-null line applies."
  ms_content_base_save(file.path(outdir,"figures",paste0(prefix,"_nomogram.png")),
    file.path(outdir,"figures",paste0(prefix,"_nomogram.pdf")),draw_nomogram,width=11,height=7.3,res=220)
} else if (nomogram_built) {
  png(file.path(outdir, "figures", paste0(prefix, "_nomogram.png")), width = 2400, height = 1600, res = 220, bg = "white")
  plot(nom_plot_obj, label.every = nom_label_every, force.label = TRUE, cex.axis = 0.75)
  invisible(dev.off())
  pdf(file.path(outdir, "figures", paste0(prefix, "_nomogram.pdf")), width = 11, height = 7.3)
  plot(nom_plot_obj, label.every = nom_label_every)
  invisible(dev.off())
}

# ---- QC + TRIPOD checklist ----
res <- list(task = task, mode = opt[["mode"]] %||% "development", time_var = time_var, outcome_label = outcome_label, event_var = event_var,
           time_unit = time_unit, horizon = horizon, primary_horizon = primary_horizon,
           predictors_candidate = predictors, predictors_selected = predictors_selected,
           selection_method = selection_method, selection_alpha = alpha_select, selection_lambda = lasso_lambda,
           n_total = cc$n_total, n_cc = cc$n_cc, n_dropped = cc$n_dropped, n_events = n_events,
           sample_size = ss, sample_size_assumed_value = sample_size_assumed_value,
           suppression = sel$suppression, suppression_hits = sel$suppression_hits,
           coef_table = coef_table, discrimination = discrimination, c_kind = c_kind,
           calibration = calibration, hl_enabled = hl_enabled,
           dca = dca, dca_lo = dca_thresh_range[1], dca_hi = dca_thresh_range[2],
           nomogram_built = nomogram_built, nomogram_nint = nomogram_nint, nomogram_fidelity = nom_fidelity,
           nomogram_nonmonotonic = nom_nonmono, external = external, var_labels = var_labels,
           boot_B = boot_B, design = design, model_hash = model_hash, prefix = prefix,
           split_sample = split_sample_info)

methods_txt <- methods_en(res)
results_txt <- results_en(res)
legend_txt <- figure_legends_en(res)

qc_ctx <- list(sample_size = ss, n_cc = cc$n_cc, suppression_hits = sel$suppression_hits, selection_method = selection_method,
              boot_B = boot_B, split_sample_requested = split_sample_requested,
              split_sample_c = split_sample_info$c %||% NA_real_,
              eval_n_events = eval_events, eval_n_nonevents = eval_nonevents, calibration_curve_drawn = curve_drawn,
              nomogram_fidelity = nom_fidelity, nomogram_nonmonotonic = nom_nonmono, nomogram_nint = nomogram_nint,
              nomogram_negligible_span = nom_negligible,
              hl_enabled = hl_enabled, draft_text = c(methods_txt, results_txt), strict = .ms_cli_bool(opt[["strict"]]))
checks <- run_qc(qc_ctx)
force <- .ms_cli_bool(opt[["force"]])
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d CPM rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")

writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")],
                 file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

tripod <- tripod_checklist(res)
render_md_table(tripod, title = "TRIPOD+AI self-check (all 27 main items, PMID 38626948)",
               footnote = paste("The `title` column is a topic label/paraphrase, not verbatim checklist text --",
                                "check exact item wording against PMID 38626948 before quoting it in a submission.",
                                "Item numbering and section boundaries (title=1, abstract=2, introduction=3-4,",
                                "methods=5-17, open science=18, PPI=19, results=20-24, discussion=25-27) are",
                                "verified against the PMC full text of PMID 38626948."),
               path = file.path(outdir, "qc", paste0(prefix, "_tripod_checklist.md")))
utils::write.csv(tripod, file.path(outdir, "qc", paste0(prefix, "_tripod_checklist.csv")), row.names = FALSE)

if (!is.null(nom_fidelity)) {
  nf_lines <- c("# Nomogram read-off fidelity (CPM-10)", "",
               sprintf("Computed on all %d analytic-sample subjects (not a held-out set -- this is a readability", nom_fidelity$n),
               sprintf("check of the printed nomogram, not a performance estimate). nint = %d.", nomogram_nint), "",
               sprintf("- max absolute error: %.4f", nom_fidelity$max_error),
               sprintf("- mean absolute error: %.4f", nom_fidelity$mean_error),
               sprintf("- p95 absolute error: %.4f", nom_fidelity$p95_error), "",
               "## Axis monotonicity", "")
  writeLines(enc2utf8(c(nf_lines, render_md_table(nom_fidelity$monotonicity))),
            file.path(outdir, "qc", paste0(prefix, "_nomogram_fidelity.md")), useBytes = TRUE)
}

# ------------------------------------------------------------- draft text ----
draft <- c(sprintf("# Clinical prediction model draft -- %s", prefix), "",
          "Numbers below are generated from the fitted model. Edit the wording freely, but re-run",
          "rather than retype if any estimate changes.", "")
if (blocked) {
  draft <- c(draft, "## DRAFT WITHHELD", "",
            "One or more blocking QC rule(s) triggered (see qc/*_qc.md) and --force was not given.",
            "Methods/Results are NOT included below. Address the finding(s), or re-run with --force.")
} else {
  draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt, "", "## Figure legends", "", legend_txt)
}
writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

# ------------------------------------------------------------- provenance ----
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
writeLines(c("# Model and validation provenance", "", sprintf("model_spec_hash: %s", model_hash), sprintf("bootstrap_validation_engine: %s", discrimination$engine)), file.path(outdir, "provenance", paste0(prefix, "_model_details.md")))

.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
.yaml_list <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .yaml_sq, character(1)), collapse = ", "))
.yaml_bool <- function(b) if (isTRUE(b)) "true" else "false"
# Every field written here that the --spec reader (top of this file) also
# knows how to read back is a REAL, replayable field, not a comment --
# acceptance finding: feeding a run's own spec_used.yaml back through
# --spec used to produce a DIFFERENT analysis because several fields
# (--hl-test, --labels, --split-sample, --primary-horizon, --design,
# --dca-harm/--dca-prevalence, --strict, and the entire output: block) were
# either never written, or written only as a "# comment" the YAML parser
# does not treat as data. Keep this list and the --spec reader's field list
# in sync -- a field written here but not read there (or vice versa) is
# exactly this bug again.
labels_kv <- if (!is.null(var_labels) && length(var_labels)) paste(sprintf("%s=%s", names(var_labels), var_labels), collapse = ";") else NULL
spec_used <- c(
  "# Replayable analysis spec for cpm-pipeline (hand-parsed by run_cpm.R's",
  "# own --spec reader, NOT by _shared/scripts/spec.R -- see run_cpm.R's",
  "# --spec handling comment for why). Fields under a real (non-comment) key",
  "# are read back by --spec PATH; see run_cpm.R's --spec handling block.",
  sprintf("data: %s", .yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  sprintf("outcome: {var: %s%s%s%s}", .yaml_sq(event_var),
         if (!is.null(outcome_label)) sprintf(", label: %s", .yaml_sq(outcome_label)) else "",
         if (identical(task, "prognostic")) sprintf(", time: %s, time_unit: %s, horizon: %s", .yaml_sq(time_var), .yaml_sq(time_unit), .yaml_list(horizon)) else "",
         if (identical(task, "prognostic")) sprintf(", primary_horizon: %s", primary_horizon) else ""),
  sprintf("design: %s", .yaml_sq(design)),
  sprintf("strict: %s", .yaml_bool(.ms_cli_bool(opt[["strict"]]))),
  if (!is.null(labels_kv)) sprintf("labels: %s", .yaml_sq(labels_kv)),
  "cpm:",
  sprintf("  task: %s", .yaml_sq(task)),
  sprintf("  predictors: %s", .yaml_list(predictors)),
  sprintf("  selection: {method: %s, alpha: %.3f, lasso_lambda: %s, force_selection: %s}",
         .yaml_sq(selection_method), alpha_select, .yaml_sq(lasso_lambda), .yaml_bool(force_selection)),
  sprintf("  sample_size: {assumed_source: %s}", .yaml_sq(sample_size_source)),
  sprintf("  internal_validation: {method: boot, B: %d, split_sample: {requested: %s, ratio: %s}}",
         boot_B, .yaml_bool(split_sample_requested), if (split_sample_requested) sprintf("%.2f", num_opt("split-ratio", 0.7)) else "0.7"),
  sprintf("  calibration: {hl_test: %s}", .yaml_bool(hl_enabled)),
  sprintf("  dca: {thresholds: %s, harm: %s, prevalence: %s}",
         .yaml_list(dca_thresh_range), dca_harm, if (is.na(dca_prevalence)) "null" else dca_prevalence),
  sprintf("  presentation: %s", .yaml_list(presentation)),
  sprintf("  nomogram: {nint: %d}", nomogram_nint),
  if (!is.null(opt[["external-data"]])) sprintf("external_validation: {data: %s}", .yaml_sq(normalizePath(opt[["external-data"]], mustWork = FALSE))),
  sprintf("output: {outdir: %s, prefix: %s, seed: %d, alpha: %.3f}", .yaml_sq(outdir), .yaml_sq(prefix), seed, alpha),
  "",
  sprintf("# force_override_used: %s  (audit trail only -- NOT replayed by --spec on purpose;", force),
  "# a blocking QC finding should be re-reviewed on replay, not silently bypassed)")
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))

results_json <- list(task = task, outcome = event_var, n_total = cc$n_total, n_cc = cc$n_cc, n_events = n_events,
                     predictors_selected = predictors_selected, selection_method = selection_method,
                     sample_size_required = ss$sample_size, sample_size_met = cc$n_cc >= ss$sample_size,
                     c_apparent = discrimination$apparent_C, c_corrected = discrimination$corrected_C,
                     c_ci_low = discrimination$ci_low, c_ci_high = discrimination$ci_high,
                     calibration_slope = discrimination$corrected_slope,
                     dca_range = dca_thresh_range, boot_B = boot_B, model_spec_hash = model_hash,
                     qc_triggered = n_trig, qc_blocking_triggered = n_block, draft_blocked = blocked, force_override = force,
                     split_sample_c = split_sample_info$c %||% NA_real_)
# citl vs oe_ratio: task-conditional JSON key, matching citl_row_effect_type
# above -- a prognostic run's stored value is an observed/expected RATIO
# (target 1.0), never the diagnostic path's log-odds calibration-in-the-large
# INTERCEPT (target 0.0), so it is emitted under its own name rather than
# under "citl" for both tasks (P2/acceptance finding: the exact conflation
# this module's headline safety claim warns readers about).
if (identical(task, "prognostic")) results_json$oe_ratio <- citl_val else results_json$citl <- citl_val
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
# Additive D4-safe display; never replaces the existing calibration/rug figure.
source(file.path(here, "calibration_binned.R"))
tryCatch({
  binned <- cpm_calibration_binned(p_for_curve, dat_cc[[event_var]],
    time = if (identical(task, "prognostic")) dat_cc[[time_var]] else NULL,
    horizon = if (identical(task, "prognostic")) primary_horizon else NULL, alpha = alpha)
  cpm_write_calibration_binned(binned, outdir, prefix,
    if (identical(task, "prognostic")) primary_horizon else NULL)
}, error = function(e) message("MS_FIGURE_METADATA_UNAVAILABLE: binned calibration: ", conditionMessage(e)))

msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.", prefix, prefix)

for (.variable in predictors) ms_content_model_levels(fit,.variable)
ms_content_finish()
