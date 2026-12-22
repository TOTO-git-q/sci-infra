#!/usr/bin/env Rscript
# run_interaction.R -- one-command additive + multiplicative interaction
# workup: Knol & VanderWeele (2012)'s two-scale report (RERI/AP/SI with a
# delta-method or MOVER CI, plus the ratio-of-ratios multiplicative test),
# an auto-recode-to-lowest-risk-reference step (Knol et al. 2011), an SI
# computability gate, an OR-vs-RR prevalence sensitivity check, a QC
# guardrail report (IA-01..IA-13), and Methods/Results drafts.
#
# Usage (direct CLI):
#   Rscript run_interaction.R --data d.csv --exposure-a trouble_sleep \
#     --exposure-b depression --outcome hypertension --model logistic \
#     --covars age,sex,race,bmi,smoke,alcohol,dm,stroke \
#     --covars-b age,sex,race,pir \
#     --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
#     --outdir out/
#
# Usage (spec.yaml, PARTIAL -- see the --spec section of USAGE below):
#   Rscript run_interaction.R --spec spec.yaml --exposure-a a --exposure-b b
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "spec.R"))
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "run_record.R"))
  source(file.path(here, "interaction_core.R"))
  source(file.path(here, "interaction_qc.R"))
  source(file.path(here, "interaction_report.R"))
  library(survival)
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

# Same convention/implementation as assoc-workflow's run_assoc.R and
# baseline-table's run_table1.R (kv_sep matched at the FIRST "=" only, so a
# label containing "=" is not truncated). Copied rather than shared so this
# module stays runnable standalone.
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
Additive + multiplicative interaction workup (medstat / interaction-analysis skill)

Required (or supply --spec for data/outcome/survey/covars, see below)
  --data PATH               CSV (or .rds) with one row per participant
  --exposure-a NAME         first (binary 0/1, or any 2-level column) exposure
  --exposure-b NAME         second (binary 0/1, or any 2-level column) exposure
  --outcome NAME            outcome column (0/1)
  --model logistic|cox      cox requires --time

Adjustment
  --covars a,b,c            the ONE model's shared adjustment set (both exposures + this set)
  --covars-b a,b,c          confounders of B's own relation with the outcome (Knol step 4);
                             REQUIRED when --mode interaction. Every model is fitted on the
                             union of --covars and --covars-b
  --mode interaction|em     interaction (default): both exposures' confounders required (step 4);
                             em: effect modification, only exposure-a's confounders required

Additive-scale options
  --scale auto|or|rr        auto (default): also run the RR-scale sensitivity when weighted
                             prevalence > 20%; or retains only the OR/HR primary analysis,
                             rr requests an additional RR sensitivity (not supported for Cox)
  --ci-method delta|mover|both|boot   delta (default, Hosmer & Lemeshow 1992); mover (Zou 2008,
                             RERI only -- AP/SI keep their delta CI); both prints both for RERI;
                             boot -- AP only (bootstrap is refused for RERI/SI, see references/
                             troubleshooting.md); RERI/SI still get their delta CI even with boot
  --report-p true|false     report a two-sided P for RERI/AP/SI (default false -- CI only,
                             per Knol & VanderWeele 2012's own template; never the one-sided P
                             some third-party packages compute by default)
  --recode auto|never       auto (default): recode exposures so the lowest-fitted-risk cell is
                             the reference whenever it is not already (Knol et al. 2011)
  --sampling cross_sectional|cohort|case_control|incidence_density   default cross_sectional;
                             incidence_density exempts the OR-vs-RR prevalence warning (IA-05/06)

Complex survey design (all three or none)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false         PSU nested in strata (default true when survey given)
  --design-df degf|residual  which design df feeds the CI multiplier under a survey design
                             (default degf -- survey::degf(design), matching assoc-workflow)

QC
  --force                   produce the draft even if a high-severity QC rule blocked it
  --assoc-model-spec-hash HASH   optional: compare this run's model_spec_hash against a
                             companion assoc-workflow run's (IA-12)
  --scan-draft PATH         optional: scan a plain-text/markdown manuscript draft you wrote
                             yourself for the four language patterns IA-08..IA-11 check
                             (synergy language without an additive-scale result, a joint-effect
                             cell described as \"the interaction\", the difference-in-significance
                             fallacy, and the AP over-generalisation). Without this flag those
                             four rules report \"not applicable\" -- this engine's own generated
                             Methods/Results text is written to satisfy this module's own house
                             style and can never itself trigger them.

Input via spec.yaml (PARTIAL -- _shared/scripts/spec.R has no 'interaction:' block yet;
                      see references/troubleshooting.md for the open issue). --spec only
                      supplies data/outcome/survey/models.model3-as-covars/output; every
                      --exposure-a/--exposure-b/--covars-b/--mode/--scale/--ci-method/
                      --recode/--sampling flag must still be given on the command line.
                      NOTE: spec.R's own schema requires a top-level 'exposure: {var: ...}'
                      block to validate at all, even though this module ignores it -- put
                      any placeholder column name there (e.g. your --exposure-a) if your
                      spec.yaml does not already have one for another module.
  --spec PATH

Reader-facing labels (optional; raw column names are used unchanged when absent)
  --labels 'a=Label a;b=Label b'
  --labels-file PATH        alternative: a CSV with columns 'variable,label'

Output
  --outdir PATH             output directory (default ./interaction_output)
  --prefix TEXT             filename prefix (default 'int')
  --lang en|cn|both         language of the drafted Methods/Results (default en; every
                             deliverable only needs to exist in English -- cn is a compact
                             numerically-real summary, not a full parallel translation)
  --alpha A                 significance level (default 0.05)
  --seed N                  random seed, used only by --ci-method boot (default 20250813)
  --boot-r N                bootstrap replicate count for --ci-method boot (default 1000)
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
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --assoc-model-spec-hash VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --boot-r VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars-b VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --design-df VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-a VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-b VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mode VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --recode VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --report-p true|false  Explicit value; a bare switch means true.\n  --sampling VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --scale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --scan-draft VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

# ----------------------------------------------------- partial --spec route --
# See the USAGE note above and references/troubleshooting.md: _shared/scripts/
# spec.R's validate_spec() whitelist has no 'interaction:' top-level key yet
# (P1-interaction-analysis.md sec 10, open issue 3 -- explicitly left for the
# orchestrator, not this module, to add). Rather than either (a) silently
# ignoring --spec or (b) editing _shared/spec.R (out of this module's
# editable scope per this suite's house rule), this reads the spec through
# the EXISTING whitelisted fields only (data/outcome/survey/models.model3 as
# the shared --covars/output) and lets every interaction-specific flag keep
# coming from the command line, which parse_args()'s own CLI-overrides-spec
# behavior already supports cleanly.
.ia_spec_to_partial_args <- function(spec) {
  args <- c("--data", spec[["data"]], "--outcome", spec[["outcome"]][["var"]], "--model", spec[["outcome"]][["type"]])
  if (identical(spec[["outcome"]][["type"]], "cox")) args <- c(args, "--time", spec[["outcome"]][["time"]])
  m3 <- spec[["models"]][["model3"]]
  cv <- .ms_spec_model_covars(m3)
  if (length(cv) && any(nzchar(cv))) args <- c(args, "--covars", paste(cv, collapse = ","))
  sv <- spec[["survey"]]
  if (!is.null(sv)) {
    if (!is.null(sv[["weights"]])) args <- c(args, "--weights", sv[["weights"]])
    if (!is.null(sv[["strata"]])) args <- c(args, "--svy-strata", sv[["strata"]])
    if (!is.null(sv[["psu"]])) args <- c(args, "--svy-psu", sv[["psu"]])
    if (!is.null(sv[["nest"]])) args <- c(args, "--nest", if (isTRUE(sv[["nest"]])) "true" else "false")
  }
  out <- spec[["output"]]
  if (!is.null(out)) {
    if (!is.null(out[["outdir"]])) args <- c(args, "--outdir", out[["outdir"]])
    if (!is.null(out[["prefix"]])) args <- c(args, "--prefix", out[["prefix"]])
    if (!is.null(out[["lang"]])) args <- c(args, "--lang", out[["lang"]])
    if (!is.null(out[["seed"]])) args <- c(args, "--seed", as.character(out[["seed"]]))
  }
  args
}

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec <- read_spec(opt_cli[["spec"]])
  spec_dir <- attr(spec, "spec_dir")
  if (!is.null(spec_dir) && !grepl("^(/|[A-Za-z]:[\\\\/])", spec[["data"]])) {
    spec[["data"]] <- file.path(spec_dir, spec[["data"]])
  }
  spec_args <- .ia_spec_to_partial_args(spec)
  opt_spec <- parse_args(spec_args)
  opt <- utils::modifyList(opt_spec, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

need <- c("data", "exposure-a", "exposure-b", "outcome", "model")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s", paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}
if (identical(opt[["model"]], "cox") && is.null(opt[["time"]])) {
  stop("MS_INVALID_PARAMETER: --model cox requires --time.", call. = FALSE)
}
if (!opt[["model"]] %in% c("logistic", "cox")) {
  stop(sprintf("MS_INVALID_PARAMETER: --model must be 'logistic' or 'cox' (got '%s'). interaction-analysis's RERI/AP/SI framework is defined on a ratio scale (OR/HR); a linear (mean-difference) outcome does not fit Knol & VanderWeele's additive-scale definitions.", opt[["model"]]), call. = FALSE)
}

bool_opt <- function(k, default) { if (is.null(opt[[k]])) return(default); tolower(opt[[k]]) %in% c("true", "1", "yes") }
num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])

mode <- opt[["mode"]] %||% "interaction"
if (!mode %in% c("interaction", "em")) stop("MS_INVALID_PARAMETER: --mode must be 'interaction' or 'em'.", call. = FALSE)
scale_opt <- opt[["scale"]] %||% "auto"
if (!scale_opt %in% c("auto", "or", "rr")) stop("MS_INVALID_PARAMETER: --scale must be 'auto', 'or', or 'rr'.", call. = FALSE)
ci_method <- opt[["ci-method"]] %||% "delta"
if (!ci_method %in% c("delta", "mover", "both", "boot")) stop("MS_INVALID_PARAMETER: --ci-method must be 'delta', 'mover', 'both', or 'boot'.", call. = FALSE)
recode_setting <- opt[["recode"]] %||% "auto"
if (!recode_setting %in% c("auto", "never")) stop("MS_INVALID_PARAMETER: --recode must be 'auto' or 'never'.", call. = FALSE)
sampling <- opt[["sampling"]] %||% "cross_sectional"
if (!sampling %in% c("cross_sectional", "cohort", "case_control", "incidence_density")) {
  stop("MS_INVALID_PARAMETER: --sampling must be one of cross_sectional/cohort/case_control/incidence_density.", call. = FALSE)
}
design_df_setting <- opt[["design-df"]] %||% "degf"
if (!design_df_setting %in% c("degf", "residual")) stop("MS_INVALID_PARAMETER: --design-df must be 'degf' or 'residual'.", call. = FALSE)
report_p <- bool_opt("report-p", FALSE)

covars <- csv_list(opt[["covars"]])
covars_b <- csv_list(opt[["covars-b"]])
if (identical(mode, "interaction") && !length(covars_b)) {
  stop(paste0(
    "MS_MISSING_FIELD: --mode interaction requires --covars-b (Knol & VanderWeele 2012 step 4: ",
    "for a genuine interaction analysis -- as opposed to effect modification -- the confounders ",
    "for BOTH exposures' relation with the outcome must be listed, not just the primary ",
    "exposure's). Pass --covars-b, or use --mode em if only exposure-a's confounding matters ",
    "for this analysis."), call. = FALSE)
}

# B6 fix (defect: --covars-b never entered the model although the Methods
# claimed both exposures' confounder sets were controlled for): every model
# is fitted on the UNION of --covars and --covars-b, and that union is the
# adjustment set the Methods reports and IA-04 audits.
covars_fit <- unique(c(covars, covars_b))

exposure_a <- opt[["exposure-a"]]; exposure_b <- opt[["exposure-b"]]
if (identical(exposure_a, exposure_b)) stop("MS_INVALID_PARAMETER: --exposure-a and --exposure-b must be different columns.", call. = FALSE)
if (exposure_a %in% covars_fit || exposure_b %in% covars_fit) {
  stop("MS_INVALID_PARAMETER: --exposure-a/--exposure-b must not also appear in --covars or --covars-b (they enter the model as the interaction term, not as an additional adjustment covariate).", call. = FALSE)
}
outcome_var <- opt[["outcome"]]; outcome_type <- opt[["model"]]; time_var <- opt[["time"]]

# ------------------------------------------------------------ labels (F-4) ----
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

outdir <- opt[["outdir"]] %||% "interaction_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "int"
ms_run_start(outdir, prefix, module = "interaction-analysis")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"interaction-analysis",outdir,prefix)
alpha <- num_opt("alpha", 0.05)
seed <- as.integer(num_opt("seed", 20250813))
lang <- opt[["lang"]] %||% "en"
boot_r <- as.integer(num_opt("boot-r", 1000))
force <- .ms_cli_bool(opt[["force"]])

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
# na.strings=c("NA","") -- see assoc-workflow's run_assoc.R for the full
# rationale (a blank-encoded missing value is NOT caught by read.csv()'s
# default na.strings, silently becoming a spurious extra category).
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

needed <- unique(c(exposure_a, exposure_b, outcome_var, time_var, covars_fit))  # B6: covars_b in the complete-case set
needed <- needed[!is.na(needed) & nzchar(needed)]
miss_cols <- setdiff(needed, names(dat))
if (length(miss_cols)) stop(sprintf("MS_MISSING_COLUMNS: %s", paste(miss_cols, collapse = ", ")), call. = FALSE)

weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
n_svy_given <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy_given > 0 && n_svy_given < 3) {
  stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given; all three or none.", call. = FALSE)
}
svy_nest <- if (n_svy_given == 3) bool_opt("nest", TRUE) else TRUE

msg("[1/9] building the complete-case analysis set")
use_survey <- n_svy_given == 3
if (use_survey) {
  des_full <- build_design(dat, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
  des_cc <- safe_domain(des_full, complete_vars = needed, label = "interaction-analysis complete-case set")
  n_total <- nrow(dat); n_cc <- attr(des_cc, "ms_domain_n_kept"); n_dropped <- attr(des_cc, "ms_domain_n_dropped")
  mode_str <- "survey"
} else {
  cc <- stats::complete.cases(dat[, needed, drop = FALSE])
  data_cc <- dat[cc, , drop = FALSE]
  n_total <- nrow(dat); n_cc <- sum(cc); n_dropped <- sum(!cc)
  mode_str <- "plain"
}
msg("      n_total = %d ; n_complete_case = %d ; dropped = %d (%.1f%%) ; survey design = %s",
    n_total, n_cc, n_dropped, 100 * n_dropped / n_total, use_survey)
ms_flow_input(n_total, analysis_id = "int_*")
ms_flow_exclude(n_dropped, "Incomplete model variables or survey eligibility", analysis_id = "int_*")
ms_flow_analysed(n_cc, analysis_id = "int_*")

msg("[2/9] checking exposures are binary and recoding to 0/1")
raw_col <- if (use_survey) des_cc$variables else data_cc
chk_a <- check_binary01(raw_col[[exposure_a]], exposure_a)
chk_b <- check_binary01(raw_col[[exposure_b]], exposure_b)
if (use_survey) {
  des_cc$variables[[exposure_a]] <- chk_a$x01
  des_cc$variables[[exposure_b]] <- chk_b$x01
} else {
  data_cc[[exposure_a]] <- chk_a$x01
  data_cc[[exposure_b]] <- chk_b$x01
}
msg("      %s: 0 = %s, 1 = %s%s", exposure_a, chk_a$low_label, chk_a$high_label, if (chk_a$was_01_already) "" else " (recoded from original labels)")
msg("      %s: 0 = %s, 1 = %s%s", exposure_b, chk_b$low_label, chk_b$high_label, if (chk_b$was_01_already) "" else " (recoded from original labels)")

if (identical(outcome_type, "logistic")) {
  ycol <- if (use_survey) des_cc$variables[[outcome_var]] else data_cc[[outcome_var]]
  yu <- sort(unique(ycol[!is.na(ycol)]))
  if (!isTRUE(all.equal(as.numeric(yu), c(0, 1)))) {
    stop(sprintf("MS_INVALID_PARAMETER: --model logistic requires a 0/1 --outcome; %s has values %s.",
                 outcome_var, paste(yu, collapse = ", ")), call. = FALSE)
  }
}

data_or_design <- if (use_survey) des_cc else data_cc

msg("[3/9] fitting the interaction model (%s ~ %s*%s + covariates)", outcome_var, exposure_a, exposure_b)
fit1 <- fit_interaction_model(mode_str, data_or_design, exposure_a, exposure_b, outcome_var, time_var, covars_fit, outcome_type = outcome_type)
b123 <- get_b123V(fit1, exposure_a, exposure_b)
cr1 <- cell_ratios(b123$b1, b123$b2, b123$b3)
msg("      OR10=%.4f OR01=%.4f OR11=%.4f", cr1$OR10, cr1$OR01, cr1$OR11)

msg("[4/9] reference-cell check (Knol et al. 2011)")
dec <- recode_decision(cr1$OR10, cr1$OR01, cr1$OR11)
recoded <- FALSE; flip_a <- FALSE; flip_b <- FALSE
if (dec$needed) {
  if (identical(recode_setting, "auto")) {
    msg("      lowest-risk cell is NOT the doubly-unexposed cell (min_cell=%s) -- auto-recoding and refitting", dec$min_cell)
    data_or_design <- recode_apply(mode_str, data_or_design, exposure_a, exposure_b, dec$flip_a, dec$flip_b)
    fit1 <- fit_interaction_model(mode_str, data_or_design, exposure_a, exposure_b, outcome_var, time_var, covars_fit, outcome_type = outcome_type)
    b123 <- get_b123V(fit1, exposure_a, exposure_b)
    cr1 <- cell_ratios(b123$b1, b123$b2, b123$b3)
    recoded <- TRUE; flip_a <- dec$flip_a; flip_b <- dec$flip_b
    msg("      recoded: flip_a=%s flip_b=%s ; new OR10=%.4f OR01=%.4f OR11=%.4f", flip_a, flip_b, cr1$OR10, cr1$OR01, cr1$OR11)
  } else {
    msg("      lowest-risk cell is NOT the doubly-unexposed cell (min_cell=%s) -- --recode never given, keeping original reference (IA-02 will flag this)", dec$min_cell)
  }
} else {
  msg("      doubly-unexposed cell is already the lowest-risk cell -- no recode needed")
}

# The CURRENT (post-any-flip) low/high level labels for each exposure, in the
# raw data's own original terms (chk_a/chk_b$low_label/high_label come
# straight from check_binary01(), which keeps the actual as-observed values
# -- "1"/"2" for a 1/2-coded exposure, "No"/"Yes" for a text-coded one, "0"/
# "1" already if the column was already clean 0/1). If a's Knol-recode flip
# happened, "0" now means what was originally the HIGH level, and vice
# versa. Threaded through res$labels_a/res$labels_b so every downstream
# reader-facing product (Methods, the Knol table header, the footnote) can
# name the actual reference category instead of a bare, ambiguous "= 0"/
# "= 1" -- this is the fix for tests/audit-findings.md B-03 (an auto-recode
# direction that appeared in NO output product) and B-04 (a 1/2-coded
# exposure silently relabeled 0/1 with the original coding recorded nowhere).
cur_low_a <- if (flip_a) chk_a$high_label else chk_a$low_label
cur_high_a <- if (flip_a) chk_a$low_label else chk_a$high_label
cur_low_b <- if (flip_b) chk_b$high_label else chk_b$low_label
cur_high_b <- if (flip_b) chk_b$low_label else chk_b$high_label

design_df <- NA_real_
if (use_survey) {
  design_df <- if (identical(design_df_setting, "residual")) {
    tryCatch(fit1$df.residual, error = function(e) NA_real_)
  } else {
    tryCatch(survey::degf(data_or_design), error = function(e) NA_real_)
  }
}

msg("[5/9] additive-scale measures (%s)", ci_method)
delta <- delta_measures(b123$b1, b123$b2, b123$b3, b123$V, alpha, design_df)
mover <- NULL
if (ci_method %in% c("mover", "both")) mover <- mover_reri(b123$b1, b123$b2, b123$b3, b123$V, alpha, design_df)
boot_res <- NULL
if (identical(ci_method, "boot")) {
  msg("      bootstrapping AP (R=%d, 90%% percentile; RERI/SI keep their delta CI -- see MUST-NEVER rule 6)", boot_r)
  boot_res <- boot_ap(mode_str, data_or_design, exposure_a, exposure_b, outcome_var, covars_fit, outcome_type = outcome_type, R = boot_r, seed = seed)
}
msg("      RERI=%.4f (%.4f, %.4f)  AP=%.4f (%.4f, %.4f)  SI=%s",
    delta$RERI, delta$RERI_ci[1], delta$RERI_ci[2], delta$AP, delta$AP_ci[1], delta$AP_ci[2],
    if (is.finite(delta$SI)) sprintf("%.4f (%.4f, %.4f)", delta$SI, delta$SI_ci[1], delta$SI_ci[2]) else "not estimable")

msg("[6/9] multiplicative-scale test")
mult <- multiplicative_measures(b123$b3, sqrt(b123$V[3, 3]), alpha, design_df)
mult_p_method <- "Wald z/t on the product-term coefficient"
if (use_survey) {
  mp <- multiplicative_p_survey(fit1, exposure_a, exposure_b, data_or_design)
  mult$p_value <- mp$p; mult_p_method <- mp$method
}
msg("      ratio of %ss = %.4f (%.4f, %.4f) ; P = %s", if (outcome_type == "logistic") "OR" else "HR",
    mult$estimate, mult$ci[1], mult$ci[2], format_p(mult$p_value))

msg("[7/9] prevalence and scale sensitivity")
prev <- outcome_prevalence(mode_str, data_or_design, outcome_var)
msg("      outcome prevalence = %.1f%%", 100 * prev)
scale_sensitivity <- NULL
# Cox is NEVER eligible for the automated RR-scale sensitivity fit, under
# EITHER trigger (auto-by-prevalence or an explicit --scale rr): fit_rr_scale()
# always fits a plain Poisson/quasipoisson GLM on outcome_var directly, with
# no person-time offset, which is not a valid rate-ratio model for
# time-to-event data. Previously only the AUTO trigger checked
# outcome_type=="logistic"; an explicit --scale rr on a Cox run fell through
# to the "ran" path with no gate at all. Fixed alongside the QC/Methods text
# fix (tests/audit-findings.md B-02) so "not supported for Cox" is true at
# every layer, not just the ones that happened to already check it.
run_rr_sens <- !identical(outcome_type, "cox") &&
  (identical(scale_opt, "rr") || (identical(scale_opt, "auto") && is.finite(prev) && prev > 0.20))
if (run_rr_sens) {
  msg("      fitting the RR-scale (Poisson) sensitivity model")
  rr_fit <- tryCatch(fit_rr_scale(mode_str, data_or_design, exposure_a, exposure_b, outcome_var, covars_fit), error = function(e) { message(sprintf("RR-scale sensitivity model failed: %s", conditionMessage(e))); NULL })
  if (!is.null(rr_fit)) {
    rr_cr <- cell_ratios(rr_fit$b123V$b1, rr_fit$b123V$b2, rr_fit$b123V$b3)
    rr_delta <- delta_measures(rr_fit$b123V$b1, rr_fit$b123V$b2, rr_fit$b123V$b3, rr_fit$b123V$V, alpha, design_df)
    scale_sensitivity <- list(cr = rr_cr, delta = rr_delta, robust = rr_fit$robust)
    msg("      RR-scale: OR10->RR10=%.4f OR01->RR01=%.4f OR11->RR11=%.4f ; RERI=%.4f (%.4f, %.4f)",
        rr_cr$OR10, rr_cr$OR01, rr_cr$OR11, rr_delta$RERI, rr_delta$RERI_ci[1], rr_delta$RERI_ci[2])
  }
}
# rr_sens_status is the SINGLE fact that drives every reader-facing product
# that mentions whether a rate-ratio-scale sensitivity table exists: IA-05's
# QC message, methods_en()'s scale_note, AND this console message. Before
# this fix, each of those three independently re-derived (and sometimes
# mis-derived) the same "was it run" answer, so a Cox run at 47.4% event
# prevalence had the console print "not run (prevalence <=20%)" -- FALSE --
# right after printing the true 47.4% number, the QC report claim the
# sensitivity table "has been added" -- also FALSE, it was never generated
# -- and the Methods draft separately (and also wrongly) say prevalence
# "did not exceed 20%" (tests/audit-findings.md B-02).
rr_sens_status <- if (!is.null(scale_sensitivity)) {
  "ran"
} else if (identical(outcome_type, "cox")) {
  "cox_not_supported"
} else if (identical(scale_opt, "or")) {
  "scale_or_forced"
} else if (run_rr_sens) {
  "attempted_failed"
} else {
  "low_prevalence"
}
if (rr_sens_status != "ran") {
  reason_txt <- switch(rr_sens_status,
    cox_not_supported = "outcome model is Cox; not supported for Cox models in this engine version",
    scale_or_forced = "--scale or forces the primary (OR/HR) scale only",
    attempted_failed = "attempted but the Poisson sensitivity model failed to fit (see the warning above)",
    "prevalence <=20% and --scale auto")
  msg("      not run (%s)", reason_txt)
}

msg("[8/9] Knol table, effect table, Methods/Results, QC")
fourcell <- four_cell_counts(if (use_survey) data_or_design$variables else data_or_design, exposure_a, exposure_b, outcome_var)
knol_cells <- build_knol_cells(fourcell, b123$b1, b123$b2, b123$b3, b123$V, alpha, design_df)
knol_strata <- build_knol_strata(b123$b1, b123$b2, b123$b3, b123$V, alpha, design_df)
cell_risks <- if (use_survey) weighted_cell_risk(data_or_design, exposure_a, exposure_b, outcome_var) else NULL

# reri_est_used/reri_ci_used/reri_ci_method_used: the ONE RERI point
# estimate/CI/method-label this run reports everywhere -- delta's, unless
# --ci-method mover, in which case mover's (the point estimate is always
# identical between the two methods; only the CI/method LABEL differ).
# Computed ONCE here and read by results_en(), knol_table_footnote(), and
# the results.json/effect-table blocks below, closing tests/audit-
# findings.md B-01 (the same RERI used to carry two different 95% CIs across
# four output products under --ci-method mover).
reri_ci_used <- if (identical(ci_method, "mover") && !is.null(mover)) mover$ci else delta$RERI_ci
reri_est_used <- if (identical(ci_method, "mover") && !is.null(mover)) mover$RERI else delta$RERI
reri_ci_method_used <- if (identical(ci_method, "mover") && !is.null(mover)) mover$method else delta$method

sparse_gate <- sparse_or_separation_gate(knol_cells, knol_strata, mult)

res <- list(exposure_a = exposure_a, exposure_b = exposure_b, outcome_var = outcome_var, outcome_type = outcome_type,
            mode = mode, sampling = sampling, covars = covars, covars_b = covars_b, covars_fit = covars_fit,
            weighted = use_survey,
            alpha = alpha, ci_method = ci_method, scale = scale_opt, recoded = recoded, flip_a = flip_a, flip_b = flip_b,
            min_cell_pre = dec$min_cell, labels_a = list(low = cur_low_a, high = cur_high_a),
            labels_b = list(low = cur_low_b, high = cur_high_b),
            fourcell = knol_cells, knol_strata = knol_strata, delta = delta, mover = mover,
            reri_est_used = reri_est_used, reri_ci_used = reri_ci_used, reri_ci_method_used = reri_ci_method_used,
            mult = mult, mult_p_method = mult_p_method, prevalence = prev, scale_sensitivity = scale_sensitivity,
            rr_sens_status = rr_sens_status, n_cc = n_cc, design_df = design_df, var_labels = var_labels, report_p = report_p,
            ran_rr_sensitivity = !is.null(scale_sensitivity), rr_used_sandwich = isTRUE(scale_sensitivity$robust))

methods_txt <- methods_en(res)
results_txt <- results_en(res)
knol_footnote <- knol_table_footnote(res)

h_this <- model_spec_hash(exposure_a, exposure_b, outcome_var, covars_fit, n_cc)
h_assoc <- opt[["assoc-model-spec-hash"]]

# --scan-draft PATH feeds a USER-SUPPLIED manuscript into IA-08..11 (see
# interaction_qc.R's comment on those rules and tests/audit-findings.md
# B-09: scanning only this engine's own fixed-wording draft_text can never
# trigger any of the four, because the fixed generator never writes the
# flagged phrasings in the first place -- these rules exist to check an
# AUTHOR's draft, not this engine's own output).
scan_draft_text <- if (!is.null(opt[["scan-draft"]])) {
  if (!file.exists(opt[["scan-draft"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["scan-draft"]]), call. = FALSE)
  paste(readLines(opt[["scan-draft"]], warn = FALSE, encoding = "UTF-8"), collapse = " ")
} else NULL

qc_ctx <- list(exposure_a = exposure_a, exposure_b = exposure_b, outcome = outcome_var, mode = mode,
               covars_b = covars_b, covars_fit = covars_fit, additive_ok = is.finite(delta$RERI) && is.finite(delta$se_RERI),
               recoded = recoded, recode_setting = recode_setting, min_cell = if (recoded) "ref" else dec$min_cell,
               si_gate = delta$si_gate, prevalence = prev, sampling = sampling, outcome_type = outcome_type,
               rr_sens_status = rr_sens_status, sparse_gate = sparse_gate,
               reri_ci = delta$RERI_ci, ap_ci = delta$AP_ci, si_ci = delta$SI_ci,
               draft_text = c(methods_txt, results_txt), scan_text = scan_draft_text,
               assoc_model_spec_hash = h_assoc, this_model_spec_hash = h_this)
ms_content_fitted_levels(fit1)
checks <- run_qc(qc_ctx)
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d IA rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")

# ----------------------------------------------------------------- output ----
msg("[9/9] writing output")

# tables/knol_cells.csv + knol_strata.csv (machine-readable Knol table)
utils::write.csv(knol_cells, file.path(outdir, "tables", paste0(prefix, "_knol_cells.csv")), row.names = FALSE)
utils::write.csv(knol_strata, file.path(outdir, "tables", paste0(prefix, "_knol_strata.csv")), row.names = FALSE)
if (!is.null(cell_risks)) utils::write.csv(cell_risks, file.path(outdir, "tables", paste0(prefix, "_cell_risks.csv")), row.names = FALSE)

# tables/knol_table.md -- the human-readable cross-table (P1 sec 1.3/9's
# exact layout: columns = exposure-a, rows = exposure-b, right-hand column
# is "A within strata of B", bottom row (interaction mode only) is
# "B within strata of A"; three footnote lines).
.cell <- function(av, bv) knol_cells[knol_cells$a_level == av & knol_cells$b_level == bv, , drop = FALSE]
c00 <- .cell(0, 0); c10 <- .cell(1, 0); c01 <- .cell(0, 1); c11 <- .cell(1, 1)
.eff_lbl <- if (outcome_type == "logistic") "OR" else "HR"
.a_disp <- .disp(exposure_a, var_labels); .b_disp <- .disp(exposure_b, var_labels)
# Column/row headers use the CURRENT (post-any-flip) level labels
# (cur_low_a/cur_high_a/cur_low_b/cur_high_b, computed at step [4/9]) rather
# than a bare "= 0"/"= 1": for already-clean 0/1 data these ARE "0"/"1" (no
# behaviour change), but for a 1/2-coded or Yes/No-coded exposure this
# prints the actual category, and for a recoded (flipped) exposure it makes
# the header self-explanatory instead of silently reversed relative to the
# raw data (tests/audit-findings.md B-03/B-04).
.a_lvl0 <- as.character(cur_low_a); .a_lvl1 <- as.character(cur_high_a)
.b_lvl0 <- as.character(cur_low_b); .b_lvl1 <- as.character(cur_high_b)
.a0_hdr <- sprintf("%s = %s", .a_disp, .a_lvl0); .a1_hdr <- sprintf("%s = %s", .a_disp, .a_lvl1)
.b0_hdr <- sprintf("%s = %s", .b_disp, .b_lvl0); .b1_hdr <- sprintf("%s = %s", .b_disp, .b_lvl1)
# Each cell now carries its own P value (build_knol_cells()/build_knol_strata()
# already compute p_value for every non-reference cell -- it was simply never
# rendered here, tests/audit-findings.md B-08/finding-4). Rendered
# unconditionally (not gated behind --report-p, which only governs the
# RERI/AP/SI additive-scale rows per MUST rule 5): P1 sec 9's own table-1
# column spec is "OR [95% CI]; P" for every per-cell/per-stratum estimate.
.cellcell_txt <- function(row) if (isTRUE(row$is_reference)) sprintf("%d/%d  1.0 [Reference]", row$n_with_outcome, row$n_without_outcome) else
  sprintf("%d/%d  %s; %s", row$n_with_outcome, row$n_without_outcome, format_ci(row$estimate, row$ci_low, row$ci_high), fmt_p(row$p_value))
.strata_txt <- function(i) sprintf("%s; %s", format_ci(knol_strata$estimate[i], knol_strata$ci_low[i], knol_strata$ci_high[i]), fmt_p(knol_strata$p_value[i]))
knol_md <- c(
  sprintf("**Table. Knol two-by-two %s table for %s x %s on %s**", if (mode == "interaction") "interaction" else "effect-modification", .a_disp, .b_disp, .disp(outcome_var, var_labels)),
  "",
  sprintf("| | %s | %s | %s (%s%% CI) for %s = %s vs %s within strata of %s |", .a0_hdr, .a1_hdr, .eff_lbl, .ci_percent(alpha), .a_disp, .a_lvl1, .a_lvl0, .b_disp),
  "| --- | --- | --- | --- |",
  sprintf("| **%s** | %s | %s | %s |", .b0_hdr, .cellcell_txt(c00), .cellcell_txt(c10), .strata_txt(1)),
  sprintf("| **%s** | %s | %s | %s |", .b1_hdr, .cellcell_txt(c01), .cellcell_txt(c11), .strata_txt(2)),
  if (mode == "interaction") sprintf("| **%s (%s%% CI) for %s = %s vs %s within strata of %s** | %s | %s | |", .eff_lbl, .ci_percent(alpha), .b_disp, .b_lvl1, .b_lvl0, .a_disp,
                                      .strata_txt(3), .strata_txt(4)) else NULL,
  "", paste(knol_footnote, collapse = "  \n"))
writeLines(enc2utf8(knol_md), file.path(outdir, "tables", paste0(prefix, "_knol_table.md")), useBytes = TRUE)
.ms_content_state$knol <- list(exposure_a=exposure_a,exposure_b=exposure_b,
  a_levels=as.list(c(.a_lvl0,.a_lvl1)),b_levels=as.list(c(.b_lvl0,.b_lvl1)),
  measure=.eff_lbl,mode=mode,footnote=as.list(knol_footnote))
.ms_content_state$levels[[exposure_a]] <- as.list(c(.a_lvl0,.a_lvl1))
.ms_content_state$levels[[exposure_b]] <- as.list(c(.b_lvl0,.b_lvl1))

# tables/interaction_measures.csv -- effect_table.R schema subset (P1 sec 9).
# EFFECT_TYPE_VOCAB has no RERI/AP/SI entry yet (P1 sec 10 open issue 1,
# left for the orchestrator); this module uses effect_type="other" and
# disambiguates via `term`, exactly as that open issue recommends, so no
# MS_SCHEMA_WARNING noise on every run.
et <- new_effect_table()
aid <- sprintf("int_%s_x_%s_model3", exposure_a, exposure_b)
et <- add_effect_rows(et, term = "multiplicative", analysis_id = aid, effect_type = "other",
                       estimate = mult$estimate, ci_low = mult$ci[1], ci_high = mult$ci[2], ci_level = 1 - alpha,
                       p_value = mult$p_value, n_unweighted = n_cc, design_df = design_df, weighted = use_survey,
                       test_name = mult_p_method, model_spec_hash = h_this,
                       notes = sprintf("ratio of %ss; mathematically equal to the exponentiated interaction coefficient", .eff_lbl))
# notes' P-formula description reads the SAME fact two_sided_p() actually
# branches on (a finite positive design_df -> t distribution, else standard
# normal) -- previously this was a hard-coded "2*(1-pnorm|z|))", which is the
# NORMAL-distribution formula, printed even on a weighted run where the
# engine actually (correctly) used a t distribution with the design degrees
# of freedom throughout (tests/audit-findings.md B-06; also an R function
# name, pnorm, in a reader-facing column).
.p_formula_note <- if (is.finite(design_df) && design_df > 0) {
  sprintf("two-sided P from a t distribution with %d design degrees of freedom, not the one-sided value some third-party packages compute", as.integer(design_df))
} else {
  "two-sided P from a standard normal distribution, not the one-sided value some third-party packages compute"
}
add_ia_row <- function(et, term, d, method_lbl) {
  add_effect_rows(et, term = term, analysis_id = aid, effect_type = "other",
                   estimate = d$est, ci_low = d$ci[1], ci_high = d$ci[2], ci_level = 1 - alpha,
                   p_value = if (report_p) d$p else NA_real_, n_unweighted = n_cc, design_df = design_df,
                   weighted = use_survey, test_name = method_lbl, model_spec_hash = h_this,
                   notes = if (report_p) .p_formula_note else "P not reported by default (confidence interval only); see Methods")
}
# RERI's row(s): --ci-method mover REPLACES the delta row with the MOVER row
# (matches SKILL.md/USAGE's documented "mover (RERI only)" semantics --
# mover is a substitute CI for RERI specifically, not an addition); --both
# keeps BOTH rows side by side; delta/boot keep the single delta row (boot
# never touches RERI's CI at all, see MUST-NEVER rule 6). AP/SI have no
# published MOVER formula and always keep their delta row regardless of
# --ci-method (interactionR's own "mover" branch does the same silent
# fallback for SI, see references/method-notes.md).
if (identical(ci_method, "mover") && !is.null(mover)) {
  et <- add_ia_row(et, "RERI", list(est = mover$RERI, ci = mover$ci, p = NA_real_), mover$method)
} else {
  et <- add_ia_row(et, "RERI", list(est = delta$RERI, ci = delta$RERI_ci, p = delta$RERI_p), delta$method)
  if (identical(ci_method, "both") && !is.null(mover)) {
    et <- add_ia_row(et, "RERI", list(est = mover$RERI, ci = mover$ci, p = NA_real_), mover$method)
  }
}
et <- add_ia_row(et, "AP", list(est = delta$AP, ci = delta$AP_ci, p = delta$AP_p), delta$method)
if (is.finite(delta$SI)) {
  et <- add_ia_row(et, "SI", list(est = delta$SI, ci = delta$SI_ci, p = delta$SI_p), delta$method)
} else {
  et <- add_effect_rows(et, term = "SI", analysis_id = aid, effect_type = "other", estimate = NA_real_,
                         n_unweighted = n_cc, design_df = design_df, weighted = use_survey,
                         notes = "not estimable: the doubly-unexposed cell was not the lowest-risk cell after any recoding, or a main-effect OR was below 1 (Knol et al. 2011); see IA-02/IA-03.")
}
if (!is.null(boot_res) && isTRUE(boot_res$ok)) {
  et <- add_effect_rows(et, term = "AP", analysis_id = aid, effect_type = "other", estimate = delta$AP,
                         ci_low = boot_res$ci[1], ci_high = boot_res$ci[2], ci_level = 0.90,
                         n_unweighted = n_cc, design_df = design_df, weighted = use_survey,
                         test_name = boot_res$method, model_spec_hash = h_this,
                         notes = sprintf("unstable (forced 90%% percentile, %d/%d replicates converged); RERI/SI refused this CI method by design, see MUST-NEVER rule 6", boot_res$n_ok, boot_res$R))
}
utils::write.csv(et, file.path(outdir, "tables", paste0(prefix, "_interaction_measures.csv")), row.names = FALSE)

if (!is.null(scale_sensitivity)) {
  ss <- data.frame(
    scale = c("OR (primary)", "RR (sensitivity)"),
    OR10_or_RR10 = c(cr1$OR10, scale_sensitivity$cr$OR10), OR01_or_RR01 = c(cr1$OR01, scale_sensitivity$cr$OR01),
    OR11_or_RR11 = c(cr1$OR11, scale_sensitivity$cr$OR11),
    RERI = c(delta$RERI, scale_sensitivity$delta$RERI),
    RERI_ci_low = c(delta$RERI_ci[1], scale_sensitivity$delta$RERI_ci[1]),
    RERI_ci_high = c(delta$RERI_ci[2], scale_sensitivity$delta$RERI_ci[2]),
    AP = c(delta$AP, scale_sensitivity$delta$AP),
    SI = c(delta$SI, scale_sensitivity$delta$SI),
    robust_variance = c(NA, isTRUE(scale_sensitivity$robust)), stringsAsFactors = FALSE)
  utils::write.csv(ss, file.path(outdir, "tables", paste0(prefix, "_scale_sensitivity.csv")), row.names = FALSE)
}

writeLines(enc2utf8(c(sprintf("# Methods -- %s", prefix), "", methods_txt)), file.path(outdir, "draft", paste0(prefix, "_methods.md")), useBytes = TRUE)
results_out <- if (blocked) c("# Results", "", "DRAFT WITHHELD: one or more high-severity QC rule(s) triggered (see qc/*.md) and --force was not given.") else c(sprintf("# Results -- %s", prefix), "", results_txt)
if (!blocked && lang %in% c("cn", "both")) results_out <- c(results_out, "", "## Chinese summary", "", methods_cn(res), "", results_cn(res))
writeLines(enc2utf8(results_out), file.path(outdir, "draft", paste0(prefix, "_results.md")), useBytes = TRUE)

writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_warnings.md")), useBytes = TRUE)
utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")],
                  file.path(outdir, "qc", paste0(prefix, "_warnings.csv")), row.names = FALSE)

utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", paste0(prefix, "_session_info.txt")))
.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", s, fixed = TRUE))
.yaml_list <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .yaml_sq, character(1)), collapse = ", "))
spec_used <- c(
  "# Provenance/audit record. NOT fully replayable via --spec yet (spec.R has no",
  "# 'interaction:' block -- P1-interaction-analysis.md sec 10 open issue 3); replay",
  "# by re-supplying --exposure-a/--exposure-b/--covars-b/--mode/--scale/--ci-method/",
  "# --recode/--sampling on the command line alongside --spec <this file>.",
  sprintf("data: %s", .yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  sprintf("outcome: {var: %s, type: %s%s}", .yaml_sq(outcome_var), .yaml_sq(outcome_type),
          if (!is.null(time_var)) sprintf(", time: %s", .yaml_sq(time_var)) else ""),
  "models:", sprintf("  model3: {covars: %s}", .yaml_list(covars)),
  if (use_survey) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}", .yaml_sq(weights), .yaml_sq(svy_strata), .yaml_sq(svy_psu), if (svy_nest) "true" else "false") else "survey: {}",
  sprintf("output: {outdir: %s, prefix: %s, lang: %s, seed: %d}", .yaml_sq(outdir), .yaml_sq(prefix), .yaml_sq(lang), seed),
  "",
  sprintf("# interaction: {exposure_a: %s, exposure_b: %s, mode: %s, scale: %s, ci_method: %s, recode: %s, sampling: %s, covars_b: %s}",
          exposure_a, exposure_b, mode, scale_opt, ci_method, recode_setting, sampling, paste(covars_b, collapse = ",")),
  # recode: records BOTH check_binary01()'s own 0/1 mapping (original_low/
  # original_high -- the as-observed values, e.g. "1"/"2" for a 1/2-coded
  # exposure, present regardless of whether a Knol recode happened) AND
  # whether the Knol lowest-risk-reference flip (step [4/9]) was applied.
  # Before this, NEITHER fact was recorded anywhere in provenance/, even
  # though the Knol footnote told readers to "see provenance/ for the
  # original coding" (tests/audit-findings.md B-03/B-04).
  sprintf("recode: {exposure_a_original: {low: %s, high: %s}, exposure_b_original: {low: %s, high: %s}, knol_flip_applied: %s, flip_a: %s, flip_b: %s, current_reference: {exposure_a: %s, exposure_b: %s}}",
          .yaml_sq(chk_a$low_label), .yaml_sq(chk_a$high_label), .yaml_sq(chk_b$low_label), .yaml_sq(chk_b$high_label),
          if (recoded) "true" else "false", if (flip_a) "true" else "false", if (flip_b) "true" else "false",
          .yaml_sq(cur_low_a), .yaml_sq(cur_low_b)),
  sprintf("# model_spec_hash: %s", h_this),
  sprintf("# force_override_used: %s", force))
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))

# RERI/RERI_ci_low/RERI_ci_high read reri_est_used/reri_ci_used -- the SAME
# single source of truth draft/results.md and tables/knol_table.md now read
# (see the comment where reri_est_used/reri_ci_used are computed above).
# Previously this hard-coded delta$RERI/delta$RERI_ci, so a --ci-method
# mover run's machine-readable results.json disagreed with its own
# tables/*_interaction_measures.csv (which correctly used the MOVER row) --
# tests/audit-findings.md B-01. RERI_ci_method makes which method produced
# these numbers explicit for any downstream consumer; the mover_ci_* fields
# are included (non-NA) whenever a MOVER CI was actually computed, so a
# --ci-method both run's machine-readable output carries both without
# forcing a consumer to re-derive one from the CSV.
results_json <- list(exposure_a = exposure_a, exposure_b = exposure_b, outcome = outcome_var, model = outcome_type,
                      mode = mode, n_total = n_total, n_cc = n_cc, n_dropped = n_dropped, survey_weighted = use_survey,
                      recoded = recoded, flip_a = flip_a, flip_b = flip_b, OR10 = unname(cr1$OR10), OR01 = unname(cr1$OR01), OR11 = unname(cr1$OR11),
                      RERI = reri_est_used, RERI_ci_low = reri_ci_used[1], RERI_ci_high = reri_ci_used[2],
                      RERI_ci_method = reri_ci_method_used,
                      RERI_mover_ci_low = if (!is.null(mover)) mover$ci[1] else NA_real_,
                      RERI_mover_ci_high = if (!is.null(mover)) mover$ci[2] else NA_real_,
                      AP = delta$AP, AP_ci_low = delta$AP_ci[1], AP_ci_high = delta$AP_ci[2],
                      SI = delta$SI, SI_ci_low = delta$SI_ci[1], SI_ci_high = delta$SI_ci[2],
                      mult_ratio = mult$estimate, mult_ci_low = mult$ci[1], mult_ci_high = mult$ci[2], mult_p = mult$p_value,
                      prevalence = prev, ran_rr_sensitivity = !is.null(scale_sensitivity), rr_sens_status = rr_sens_status,
                      model_spec_hash = h_this, qc_triggered = n_trig, qc_blocking_triggered = n_block,
                      draft_blocked = blocked, force_override = force)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
             file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read qc/%s_warnings.md first, then tables/%s_knol_table.md and draft/%s_results.md.", prefix, prefix, prefix)

ms_content_finish()
