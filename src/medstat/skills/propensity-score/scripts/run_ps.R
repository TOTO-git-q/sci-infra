#!/usr/bin/env Rscript
# run_ps.R -- one-command propensity-score workup: PS model (with a
# design-matrix conditioning guard), a pre-method-choice overlap
# diagnostic, three effect estimators run side by side (1:1 caliper
# matching on the logit(PS), IPTW, overlap weighting) plus unadjusted and
# regression-adjusted reference rows, a pooled-SD/std-binary cobalt
# balance table (SMD + variance ratio + KS, P values banned), a combined
# Love plot, method-appropriate variance, a multi-method forest plot, a
# PS-01..PS-LONELY QC guardrail report, and Methods/Results drafts.
#
# Usage (direct CLI):
#   Rscript run_ps.R --data d.csv --treatment statin --outcome mace \
#     --model logistic --estimand ATO --role primary \
#     --confounders age,sex,ldl,egfr,htn,dm --outdir out/
#
# Usage (spec.yaml, this module's own propensity_score: block):
#   Rscript run_ps.R --spec spec.yaml
#
# NOTE on --spec: _shared/scripts/spec.R's read_spec()/spec_to_args() do
# NOT yet recognise a top-level `propensity_score:` key (spec_schema.md's
# known_top whitelist would reject it with MS_INVALID_SPEC -- see this
# module's references/troubleshooting.md, "open issue: spec.R does not
# know this module"). Rather than block on a _shared change this skill is
# not permitted to make, --spec here is handled by this file's OWN
# lightweight YAML reader (read_ps_spec_args() below), which understands
# exactly the fields research/phase2/P2-propensity-score.md sec 14.1
# defines. It is intentionally a light duplicate of spec.R's translation
# idea (read once, translate to this module's own CLI flags), not a
# dependency on _shared's spec.R -- so this module keeps working today,
# and can be pointed at _shared's spec.R with a one-line change the day
# spec.R grows a "propensity_score" module target.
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
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(here, "ps_core.R"))
  source(file.path(here, "ps_qc.R"))
  source(file.path(here, "ps_report.R"))
  library(survival); library(survey); library(sandwich); library(lmtest)
  library(MatchIt); library(WeightIt); library(cobalt); library(ggplot2)
}))

# ------------------------------------------------------------ arg parsing ----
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

#' This module's OWN spec.yaml reader -- see the header comment above for
#' why it does not go through _shared/scripts/spec.R. Understands the
#' `propensity_score:` block from P2-propensity-score.md sec 14.1 plus the
#' common top-level fields (data/id/survey/exposure/outcome/output) other
#' modules' spec.yaml files already use, so the SAME spec.yaml a project
#' shares with assoc-workflow/rcs-analysis can carry this module's block
#' too. Returns a --flag/value character vector, same shape parse_args()
#' consumes, so the rest of this file cannot tell whether an option came
#' from --spec or the command line.
read_ps_spec_args <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("MS_MISSING_PACKAGE: yaml", call. = FALSE)
  if (!file.exists(path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", path), call. = FALSE)
  spec <- tryCatch(yaml::read_yaml(path), error = function(e)
    stop(sprintf("MS_YAML_PARSE_ERROR: %s", conditionMessage(e)), call. = FALSE))
  g <- function(...) { x <- spec; for (k in list(...)) { if (is.null(x) || !is.list(x) || is.null(x[[k]])) return(NULL); x <- x[[k]] }; x }
  csv <- function(v) if (is.null(v)) NULL else paste(unlist(v), collapse = ",")
  base_dir <- dirname(normalizePath(path, mustWork = FALSE))
  data_path <- g("data")
  if (!is.null(data_path) && !.ps_is_abs(data_path)) data_path <- file.path(base_dir, data_path)

  out <- list()
  out[["data"]] <- data_path
  out[["id"]] <- g("id")
  out[["treatment"]] <- g("exposure", "var")
  out[["outcome"]] <- g("outcome", "var")
  out[["model"]] <- g("outcome", "type")
  out[["time"]] <- g("outcome", "time")
  out[["estimand"]] <- g("propensity_score", "estimand")
  out[["role"]] <- g("propensity_score", "role")
  out[["methods"]] <- csv(g("propensity_score", "methods"))
  out[["confounders"]] <- csv(g("propensity_score", "ps_model", "confounders"))
  out[["outcome-only"]] <- csv(g("propensity_score", "ps_model", "outcome_only"))
  out[["exposure-only"]] <- csv(g("propensity_score", "ps_model", "exposure_only"))
  out[["mediators"]] <- csv(g("propensity_score", "ps_model", "mediators"))
  out[["caliper"]] <- g("propensity_score", "matching", "caliper")
  out[["ratio"]] <- g("propensity_score", "matching", "ratio")
  out[["replace"]] <- g("propensity_score", "matching", "replace")
  out[["match-method"]] <- g("propensity_score", "matching", "method")
  out[["stabilize"]] <- g("propensity_score", "weighting", "stabilize")
  out[["trim"]] <- g("propensity_score", "weighting", "trim")
  out[["smd-threshold"]] <- g("propensity_score", "balance", "smd_threshold")
  out[["smd-acceptable"]] <- g("propensity_score", "balance", "smd_acceptable")
  out[["regression-covars"]] <- csv(g("models", "regression_reference", "covars"))
  out[["weights"]] <- g("survey", "weights")
  out[["svy-strata"]] <- g("survey", "strata")
  out[["svy-psu"]] <- g("survey", "psu")
  out[["nest"]] <- g("survey", "nest")
  out[["outdir"]] <- g("output", "outdir")
  out[["prefix"]] <- g("output", "prefix")
  out[["lang"]] <- g("output", "lang")
  out[["seed"]] <- g("output", "seed")
  out <- out[!vapply(out, is.null, logical(1))]
  as.character(rbind(paste0("--", names(out)), vapply(out, as.character, character(1))))
}
.ps_is_abs <- function(p) grepl("^(/|[A-Za-z]:[\\\\/])", p)

USAGE <- "
Propensity-score workup (medstat / propensity-score skill)

Required (or supply --spec instead)
  --data PATH             CSV (or .rds), one row per participant
  --treatment NAME        binary exposure/treatment column (exactly 2 levels)
  --outcome NAME          outcome column
  --model MODEL           cox | logistic | linear | poisson
  --estimand ATT|ATE|ATO  REQUIRED, no default -- decides which row is the primary analysis
  --role primary|sensitivity  REQUIRED -- is PS the paper's primary analysis or a robustness check
  --confounders a,b,c     PS-model covariates (at least 1)

Cox only
  --time NAME             follow-up time column

PS-model covariate roles (P2-propensity-score.md sec 2)
  --outcome-only a,b      included in the PS model (reduces variance), reported separately
  --exposure-only a,b     excluded by default (Brookhart 2006: increases variance only)
  --keep-exposure-only    override the above default
  --mediators a,b         QC-only declaration; HARD ERROR if any also appears in --confounders

Methods (default: all three)
  --methods psm,iptw,overlap
  --caliper N             SD(logit PS) units (default 0.2, Austin 2011)
  --ratio N --replace true|false --match-method nearest|optimal   (matching only)
  --stabilize true|false  stabilised IPTW weights (ATE only, default false)
  --trim RULE             none|crump|symmetric|sturmer|percentile -- when not 'none', ALL FOUR
                          rules are run and reported as tables/trim_sensitivity.csv (sensitivity
                          only; the default handling of extreme weights is overlap weighting, not
                          trimming -- P2-propensity-score.md sec 5.2)
  --no-caliper-sensitivity  skip the caliper 0.1/0.2/0.3/0.5 sensitivity table (on by default when psm runs)
  --regression-covars a,b,c  covariates for the regression-adjusted reference row (default = --confounders)

Balance thresholds
  --smd-threshold N (default 0.1)  --smd-acceptable N (default 0.25)

Which level counts as \"treated\" (P2-propensity-score.md sec 12.3)
  --treated-level VALUE   pin the treated level explicitly (default: sort(unique(treatment))[2], the
                          usual plain-0/1-column convention); always reported by PS-TRTLVL either way

Complex survey design (all three or none)
  --weights NAME --svy-strata NAME --svy-psu NAME --nest true|false (default true)
  --id NAME               participant id column, used to re-audit lonely PSUs after matching

Other
  --exposure-was-continuous   flags a PS-CONT QC note pointing to rcs-analysis
  --force                  produce the draft even if a high-severity QC rule blocked it (recorded in provenance/)

Input via spec.yaml instead of the flags above
  --spec PATH             this module's own YAML reader (NOT _shared/scripts/spec.R -- see the
                          header comment in this file for why); any flag also given on the
                          command line overrides the spec's value

Reader-facing labels (optional; raw column names are used unchanged when absent)
  --labels 'a=Label a;b=Label b'   covariate/outcome display names, same convention as
                          assoc-workflow/baseline-table; every .csv/.json still keeps the raw
                          column name
  --labels-file PATH
  --treated-label TEXT --control-label TEXT   clean arm names for the treated/control level in
                          drafted prose (e.g. --treated-label 'SGLT2 inhibitor' --control-label
                          'sulfonylurea'); without these, prose still never prints a bare raw
                          level -- it is always qualified by the (labelled) exposure variable
                          name instead (e.g. 'sglt2i = 1')

Output
  --outdir PATH   (default ./ps_output)   --prefix TEXT (default 'ps')
  --lang en (default; en only -- this module's deliverables are English-only, P2-propensity-score.md sec 10)
                          --alpha A (default 0.05)
  --seed N (default 20250813)
"

# Every flag this file recognises (used only to WARN, never to hard-stop, on
# an unrecognised/mistyped --flag -- e.g. '--calipers 0.3', a typo of
# --caliper, previously ran silently at the 0.2 default with no indication
# the flag was never read). --aipw is intentionally NOT in this list: it is
# documented in SKILL.md/troubleshooting.md sec 14 as an unimplemented
# feature and is refused explicitly below, not merely warned about.
.PS_KNOWN_FLAGS <- c("var-meta",
  "data", "treatment", "outcome", "model", "estimand", "role", "confounders", "time",
  "outcome-only", "exposure-only", "keep-exposure-only", "mediators",
  "methods", "caliper", "ratio", "replace", "match-method", "stabilize", "trim",
  "no-caliper-sensitivity", "regression-covars", "smd-threshold", "smd-acceptable",
  "treated-level", "weights", "svy-strata", "svy-psu", "nest", "id",
  "exposure-was-continuous", "force", "spec", "labels", "labels-file",
  "treated-label", "control-label", "outdir", "prefix", "lang", "alpha", "seed", "help")


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("aipw","exposure-was-continuous","force","keep-exposure-only","no-caliper-sensitivity")) {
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --aipw true|false  Explicit value; a bare switch means true.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --caliper VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --calipers VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --confounders VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --control-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --estimand VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-only VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-was-continuous true|false  Explicit value; a bare switch means true.\n  --flag VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --id VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --keep-exposure-only true|false  Explicit value; a bare switch means true.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --match-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mediators VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --methods VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --no-caliper-sensitivity true|false  Explicit value; a bare switch means true.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-only VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ratio VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --regression-covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --replace true|false  Explicit value; a bare switch means true.\n  --role VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --smd-acceptable VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --smd-threshold VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --stabilize true|false  Explicit value; a bare switch means true.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treated-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treated-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treatment VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trim VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec_args <- read_ps_spec_args(opt_cli[["spec"]])
  opt_spec <- parse_args(spec_args)
  opt <- utils::modifyList(opt_spec, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

if (.ms_cli_bool(opt[["aipw"]])) {
  stop("MS_INVALID_PARAMETER: --aipw (augmented IPTW / doubly robust estimation) is not implemented in this version -- see SKILL.md 'Known limitations' and references/troubleshooting.md sec 14. Remove this flag; it was previously accepted and silently ignored, which is worse than refusing it.", call. = FALSE)
}
unknown_flags <- setdiff(names(opt), .PS_KNOWN_FLAGS)
if (length(unknown_flags)) {
  cat(sprintf("WARNING: unrecognised flag(s) ignored (check for a typo against --help): %s\n",
             paste0("--", unknown_flags, collapse = ", ")))
}

need <- c("data", "treatment", "outcome", "model", "estimand", "role")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  code <- if ("estimand" %in% missing_req) "MS_MISSING_ESTIMAND" else "MS_INVALID_PARAMETER"
  stop(sprintf("%s: missing required argument(s): %s", code,
              paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}
if (!opt[["estimand"]] %in% c("ATT", "ATE", "ATO")) {
  stop(sprintf("MS_MISSING_ESTIMAND: --estimand must be ATT, ATE or ATO (got '%s'). This field has no default -- it decides which effects_by_method.csv row Methods/Results treats as primary (P2-propensity-score.md sec 1.3).", opt[["estimand"]]), call. = FALSE)
}
if (!opt[["role"]] %in% c("primary", "sensitivity")) {
  stop(sprintf("MS_INVALID_PARAMETER: --role must be 'primary' or 'sensitivity' (got '%s').", opt[["role"]]), call. = FALSE)
}
if (identical(opt[["model"]], "cox") && is.null(opt[["time"]])) {
  stop("MS_INVALID_PARAMETER: --model cox requires --time.", call. = FALSE)
}
if (is.null(opt[["confounders"]]) || !nzchar(opt[["confounders"]])) {
  stop("MS_INVALID_PARAMETER: --confounders requires at least one covariate.", call. = FALSE)
}

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
bool_opt <- function(k, default) if (is.null(opt[[k]])) default else tolower(as.character(opt[[k]])) %in% c("true", "1", "yes")

outdir <- opt[["outdir"]] %||% "ps_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "ps"
ms_run_start(outdir, prefix, module = "propensity-score")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"propensity-score",outdir,prefix)
alpha <- num_opt("alpha", 0.05)
seed <- num_opt("seed", 20250813)
set.seed(seed)
lang <- opt[["lang"]] %||% "en"
force <- .ms_cli_bool(opt[["force"]])

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------------ inputs ---
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

treatment <- opt[["treatment"]]; outcome_var <- opt[["outcome"]]; outcome_type <- opt[["model"]]
time_var <- opt[["time"]]; estimand <- opt[["estimand"]]; role <- opt[["role"]]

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
treated_label <- opt[["treated-label"]]
control_label <- opt[["control-label"]]
treated_level_opt <- opt[["treated-level"]]

confounders <- csv_list(opt[["confounders"]])
outcome_only <- csv_list(opt[["outcome-only"]])
exposure_only <- csv_list(opt[["exposure-only"]])
mediators <- csv_list(opt[["mediators"]])
keep_exposure_only <- .ms_cli_bool(opt[["keep-exposure-only"]])
regression_covars <- csv_list(opt[["regression-covars"]]) %||% confounders

# PS-01 / mediator-confounder overlap: HARD ERROR before any modelling.
bad_med <- intersect(mediators, c(confounders, outcome_only))
if (length(bad_med)) {
  stop(sprintf("MS_INVALID_PS_COVARIATE: %s declared as both --mediators and a PS-model covariate. A mediator must never enter the PS model (Brookhart 2006, PMID 16624967; Hashimoto & Yasunaga 2025, PMID 40697798) -- it biases the effect and increases variance. Remove it from --confounders/--outcome-only or from --mediators.",
              paste(bad_med, collapse = ", ")), call. = FALSE)
}
exposure_only_kept <- if (keep_exposure_only) exposure_only else character(0)
exposure_only_dropped <- if (keep_exposure_only) character(0) else exposure_only

weights_col <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
n_svy_given <- sum(!vapply(list(weights_col, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy_given > 0 && n_svy_given < 3) {
  stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given; a declared complex survey design must be complete (all three) or absent (all three).", call. = FALSE)
}
has_survey <- n_svy_given == 3
svy_nest <- if (has_survey) bool_opt("nest", TRUE) else TRUE
id_col <- opt[["id"]]

# MUST rule 15 (P2-propensity-score.md sec 8.3): under a declared complex
# survey design, the DEFAULT method set is weighting only (IPTW + overlap) --
# matching can silently empty a PSU-stratum cell in a way weighting cannot,
# so the user must explicitly opt back into --methods including psm rather
# than get it by the plain unweighted default. An explicit --methods always
# wins (including an explicit "psm" under a survey design; PS-LONELY then
# re-audits the matched subset for exactly this risk).
methods <- csv_list(opt[["methods"]]) %||% (if (has_survey) c("iptw", "overlap") else c("psm", "iptw", "overlap"))
bad_methods <- setdiff(methods, c("psm", "iptw", "overlap"))
if (length(bad_methods)) stop(sprintf("MS_INVALID_PARAMETER: unknown --methods token(s): %s (allowed: psm, iptw, overlap).", paste(bad_methods, collapse = ", ")), call. = FALSE)

caliper <- num_opt("caliper", 0.2)
ratio <- as.integer(num_opt("ratio", 1))
replace <- bool_opt("replace", FALSE)
match_method <- opt[["match-method"]] %||% "nearest"
stabilize <- bool_opt("stabilize", FALSE)
trim_rule <- opt[["trim"]] %||% "none"
smd_threshold <- num_opt("smd-threshold", 0.1)
smd_acceptable <- num_opt("smd-acceptable", 0.25)
do_caliper_sens <- is.null(opt[["no-caliper-sensitivity"]])
exposure_was_continuous <- .ms_cli_bool(opt[["exposure-was-continuous"]])

ps_covars <- unique(c(confounders, outcome_only, exposure_only_kept))

msg("[1/9] preparing the analysis set (treatment + outcome[+ time] + PS-model covariates)")
prep <- prep_ps_data(dat, treatment, outcome_var, time_var, ps_covars,
                     exposure_only_kept = exposure_only_kept, weights_col = weights_col, id_col = id_col,
                     treated_level = treated_level_opt)
msg("      n_total = %d ; n_complete_case = %d ; dropped = %d (%.1f%%)",
    prep$n_total, prep$n_cc, prep$n_dropped, 100 * prep$n_dropped / prep$n_total)
n_treated <- sum(prep$data[[treatment]] == 1); n_control <- sum(prep$data[[treatment]] == 0)
msg("      treatment='%s': %s (n=%d) vs %s (n=%d)", treatment, prep$level1, n_treated, prep$level0, n_control)

# WP-D1: every survey-weighted outcome fit below goes through this closure --
# the design is built ONCE on all sampled rows (`dat`) and the analysis rows
# (complete cases / matched units / kept-after-trimming units) are a domain of
# it, never a design rebuilt on the surviving rows (build_ps_domain_design()
# in ps_core.R). `dom` holds the domain rows (columns treatment 0/1 etc.),
# `pos` their row positions in prep$data, `w` their analysis weights.
ps_domain_design <- function(dom, pos, w, label) {
  if (anyNA(pos)) stop("MS_MODEL_FAILED: internal: a domain row could not be traced back to the full input data.", call. = FALSE)
  build_ps_domain_design(dat, prep$row_index[pos], w, dom[[treatment]], treatment, weights_col,
                         svy_strata, svy_psu, svy_nest, label = label)
}

msg("[2/9] fitting the propensity-score model")
psfit <- fit_ps_model(prep$data, treatment, ps_covars, s_weights_col = if (has_survey) weights_col else NULL)
if (psfit$standardized) msg("      kappa=%.1f > 1000: standardised %s", psfit$kappa, paste(psfit$cont_vars_standardized, collapse = ","))
data_fit <- psfit$data_fit

msg("[3/9] overlap diagnostics (before any method is chosen)")
ov <- overlap_diagnostics(psfit$ps, data_fit[[treatment]])
msg("      %s", ov$message)
make_overlap_figure(psfit$ps, data_fit[[treatment]], ov$common_support,
                    file.path(outdir, "figures", paste0(prefix, "_ps_overlap.png")),
                    file.path(outdir, "figures", paste0(prefix, "_ps_overlap.pdf")))

.eff_map <- c(cox = "HR", logistic = "OR", poisson = "IRR", linear = "mean_diff")
effect_type <- .eff_map[[outcome_type]]
eff <- effect_label(outcome_type)
mspec_hash <- model_spec_hash(treatment, ps_covars, prep$n_cc)

et <- new_effect_table()

# ------------------------------------------------------ unadjusted / regr ---
msg("[4/9] unadjusted and regression-adjusted reference rows (Elze 2017, PMID 28104076)")
oc_un <- fit_outcome_effect(data_fit, treatment, outcome_var, outcome_type, time_var, alpha = alpha)
et <- add_effect_rows(et, term = treatment, analysis_id = "Unadjusted", effect_type = effect_type,
                      estimate = oc_un$estimate, ci_low = oc_un$ci_low, ci_high = oc_un$ci_high,
                      ci_level = 1 - alpha, p_value = oc_un$p_value, n_unweighted = oc_un$n,
                      n_events = oc_un$n_events, weighted = FALSE, test_name = oc_un$test_name,
                      model_spec_hash = mspec_hash, notes = "no adjustment")
oc_ra <- fit_outcome_effect(data_fit, treatment, outcome_var, outcome_type, time_var,
                            extra_covars = regression_covars, alpha = alpha)
et <- add_effect_rows(et, term = treatment, analysis_id = "Regression-adjusted", effect_type = effect_type,
                      estimate = oc_ra$estimate, ci_low = oc_ra$ci_low, ci_high = oc_ra$ci_high,
                      ci_level = 1 - alpha, p_value = oc_ra$p_value, n_unweighted = oc_ra$n,
                      n_events = oc_ra$n_events, weighted = FALSE, test_name = oc_ra$test_name,
                      model_spec_hash = mspec_hash, notes = "multivariable regression adjustment")

psm_r <- NULL; iptw_r <- NULL; overlap_r <- NULL
ps09_rows <- list()
caliper_sens <- NULL; trim_sens <- NULL

# --------------------------------------------------------------------- PSM --
if ("psm" %in% methods) {
  msg("[5/9] propensity-score matching (caliper=%.2f SD(logit PS))", caliper)
  psm_r <- run_psm(data_fit, treatment, ps_covars, psfit$ps, caliper = caliper, ratio = ratio,
                   replace = replace, match_method = match_method,
                   s_weights_norm = if (has_survey) psfit$s_weights_norm else NULL)
  msg("      effective caliper = %.5f ; matched n = %d (%d treated)", psm_r$effective_caliper,
      psm_r$n_matched, psm_r$n_treated_matched)
  md <- psm_r$match_data
  # Under a declared complex survey design, the matched sample's variance
  # must incorporate strata/PSU, not just pair-clustering (M9 in the
  # acceptance report: glm+vcovCL/coxph cluster=subclass alone silently
  # ignores the design and mislabels the row weighted=FALSE even though the
  # point estimate IS survey-weighted via s.weights inside matchit()). The
  # design is rebuilt on the matched subset (matching weight combined with
  # the raw sampling weight, same "combined_weight = ps/match weight x
  # survey weight" formula sec 8.3 already requires for IPTW/overlap below);
  # matched-pair membership is NOT additionally layered on as a further
  # clustering level on top of strata/PSU -- a disclosed simplification
  # (see the Methods clause this triggers and SKILL.md Known limitations),
  # not a silent one.
  if (has_survey) {
    # matched units are the DOMAIN of the full design (WP-D1); each keeps its
    # own sampling weight times its matching weight (natural retained weights)
    des_psm <- ps_domain_design(md, match(rownames(md), rownames(prep$data)), md[[weights_col]] * md$weights,
                                "PSM matched units")
    oc_m <- fit_outcome_effect(md, treatment, outcome_var, outcome_type, time_var, svy_design = des_psm, alpha = alpha)
  } else {
    oc_m <- fit_outcome_effect(md, treatment, outcome_var, outcome_type, time_var,
                               weights_vec = md$weights, cluster_vec = md$subclass, alpha = alpha)
  }
  et <- add_effect_rows(et, term = treatment, analysis_id = "PSM", effect_type = effect_type,
                        estimate = oc_m$estimate, ci_low = oc_m$ci_low, ci_high = oc_m$ci_high,
                        ci_level = 1 - alpha, p_value = oc_m$p_value, n_unweighted = oc_m$n,
                        n_events = oc_m$n_events, weighted = isTRUE(oc_m$weighted), test_name = oc_m$test_name,
                        design_df = oc_m$design_df, model_spec_hash = mspec_hash,
                        notes = sprintf("1:%d %s matching, replacement=%s, caliper=%.4f (logit SD units); %s",
                                       ratio, match_method, replace, psm_r$effective_caliper,
                                       if (has_survey) "matched units as a domain of the full survey design (strata/PSU of all sampled rows kept), svyglm/svycoxph variance -- pair membership not additionally clustered" else "cluster-robust SE by matched pair"))
  se_ref_m <- ps09_reference_se(md, treatment, outcome_var, outcome_type, time_var)
  ps09_rows$PSM <- data.frame(method = "PSM", se = oc_m$se, se_ref = se_ref_m, ratio = oc_m$se / se_ref_m)

  if (do_caliper_sens) {
    msg("      caliper sensitivity (0.1/0.2/0.3/0.5 SD logit PS)")
    outcome_fn <- function(md2) {
      if (has_survey) {
        des2 <- ps_domain_design(md2, match(rownames(md2), rownames(prep$data)), md2[[weights_col]] * md2$weights,
                                 "PSM matched units (caliper sensitivity)")
        fit_outcome_effect(md2, treatment, outcome_var, outcome_type, time_var, svy_design = des2, alpha = alpha)
      } else {
        fit_outcome_effect(md2, treatment, outcome_var, outcome_type, time_var,
                           weights_vec = md2$weights, cluster_vec = md2$subclass, alpha = alpha)
      }
    }
    caliper_sens <- tryCatch(
      caliper_sensitivity_table(data_fit, treatment, ps_covars, psfit$ps, ratio, replace, match_method,
                                outcome_fn, s_weights_norm = if (has_survey) psfit$s_weights_norm else NULL),
      error = function(e) { msg("      caliper sensitivity failed: %s", conditionMessage(e)); NULL })
  }

  if (has_survey && !is.null(id_col)) {
    msg("      re-auditing the matched subset's survey design for lonely PSUs (PS-LONELY)")
    des_full <- build_design(prep$data, weights = weights_col, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
    matched_ids <- md[[id_col]]
    sub_des <- tryCatch(safe_domain(des_full, expr = sprintf("%s %%in%% matched_ids", id_col), label = "PSM matched subset"),
                        error = function(e) NULL)
    lonely_psu_count <- if (!is.null(sub_des)) {
      a <- tryCatch(audit_design(sub_des), error = function(e) NULL)
      if (!is.null(a)) a$checks$lonely_psu_count$value else NA_integer_
    } else NA_integer_
  } else lonely_psu_count <- NULL
} else lonely_psu_count <- NULL

# -------------------------------------------------------------------- IPTW --
if ("iptw" %in% methods) {
  iptw_estimand <- if (identical(estimand, "ATT")) "ATT" else "ATE"
  msg("[5/9] inverse probability of treatment weighting (targeting %s)", iptw_estimand)
  iptw_r <- run_weighting(data_fit, treatment, ps_covars, estimand = iptw_estimand, stabilize = stabilize,
                          s_weights_norm = if (has_survey) psfit$s_weights_norm else NULL)
  if (has_survey) {
    # analysis rows (all complete cases) are a domain of the full design (WP-D1)
    des_iptw <- ps_domain_design(data_fit, seq_len(nrow(data_fit)), iptw_r$weights * psfit$s_weights_raw,
                                 "IPTW analysis rows")
    oc_w <- fit_outcome_effect(data_fit, treatment, outcome_var, outcome_type, time_var, svy_design = des_iptw, alpha = alpha)
  } else {
    oc_w <- fit_outcome_effect(data_fit, treatment, outcome_var, outcome_type, time_var,
                               weights_vec = iptw_r$weights, alpha = alpha)
  }
  et <- add_effect_rows(et, term = treatment, analysis_id = "IPTW", effect_type = effect_type,
                        estimate = oc_w$estimate, ci_low = oc_w$ci_low, ci_high = oc_w$ci_high,
                        ci_level = 1 - alpha, p_value = oc_w$p_value, n_unweighted = oc_w$n,
                        n_events = oc_w$n_events, weighted = TRUE, test_name = oc_w$test_name,
                        design_df = oc_w$design_df, model_spec_hash = mspec_hash,
                        notes = sprintf("IPTW-%s%s; %s", iptw_estimand, if (stabilize) " (stabilised)" else "",
                                       if (has_survey) "combined with sampling weight, analysis rows as a domain of the full survey design, svyglm/svycoxph variance" else "HC0 robust SE"))
  se_ref_w <- ps09_reference_se(data_fit, treatment, outcome_var, outcome_type, time_var)
  ps09_rows$IPTW <- data.frame(method = "IPTW", se = oc_w$se, se_ref = se_ref_w, ratio = oc_w$se / se_ref_w)

  if (!identical(trim_rule, "none")) {
    msg("      trim sensitivity (all four rules, ATE-scale weighting)")
    # B9 fix (defect: survey mode dropped the sampling weights and the
    # design in the trim-sensitivity refits): mirror the main IPTW branch --
    # combine the trimmed PS weights with the raw sampling weights of the
    # kept rows and fit through the rebuilt survey design.
    outcome_fn_trim <- function(d2, w2, keep = NULL) {
      if (has_survey) {
        if (is.null(keep)) stop("trim sensitivity under a survey design needs the kept-row index", call. = FALSE)
        # kept rows are a domain of the full design, not a deletion (WP-D1)
        des_trim <- ps_domain_design(d2, which(keep), w2 * psfit$s_weights_raw[keep], "trimmed IPTW analysis rows")
        fit_outcome_effect(d2, treatment, outcome_var, outcome_type, time_var, svy_design = des_trim, alpha = alpha)
      } else {
        fit_outcome_effect(d2, treatment, outcome_var, outcome_type, time_var, weights_vec = w2, alpha = alpha)
      }
    }
    trim_sens <- tryCatch(
      trim_sensitivity_table(data_fit, treatment, ps_covars, psfit$ps, if (has_survey) psfit$s_weights_norm else NULL,
                             stabilize, outcome_fn_trim),
      error = function(e) { msg("      trim sensitivity failed: %s", conditionMessage(e)); NULL })
  }
}

# ----------------------------------------------------------------- overlap --
if ("overlap" %in% methods) {
  msg("[5/9] overlap weighting (ATO)")
  overlap_r <- run_weighting(data_fit, treatment, ps_covars, estimand = "ATO", stabilize = FALSE,
                             s_weights_norm = if (has_survey) psfit$s_weights_norm else NULL)
  # PS-05's exact-balance guarantee is a property of the PS model that
  # PRODUCED the overlap weights: when a sampling weight informed the PS fit
  # (has_survey), the guarantee is on the sampling-weight-times-overlap-weight
  # combination, not the overlap weight alone -- checking the overlap weight
  # alone against a survey-weighted PS fit fails this assertion on realistic
  # numbers (verified while building this file: relative diffs of 1-4%, not
  # noise) even though the combined weight balances to the expected 1e-9.
  ow_check_weight <- if (has_survey) overlap_r$weights * psfit$s_weights_raw else overlap_r$weights
  ow_worst <- assert_overlap_balance(data_fit, treatment, ps_covars, ow_check_weight)
  msg("      exact-balance self-check passed (worst relative diff = %.3g)", ow_worst)
  if (has_survey) {
    des_ow <- ps_domain_design(data_fit, seq_len(nrow(data_fit)), ow_check_weight, "overlap-weighting analysis rows")
    oc_o <- fit_outcome_effect(data_fit, treatment, outcome_var, outcome_type, time_var, svy_design = des_ow, alpha = alpha)
  } else {
    oc_o <- fit_outcome_effect(data_fit, treatment, outcome_var, outcome_type, time_var,
                               weights_vec = overlap_r$weights, alpha = alpha)
  }
  et <- add_effect_rows(et, term = treatment, analysis_id = "Overlap weighting", effect_type = effect_type,
                        estimate = oc_o$estimate, ci_low = oc_o$ci_low, ci_high = oc_o$ci_high,
                        ci_level = 1 - alpha, p_value = oc_o$p_value, n_unweighted = oc_o$n,
                        n_events = oc_o$n_events, weighted = TRUE, test_name = oc_o$test_name,
                        design_df = oc_o$design_df, model_spec_hash = mspec_hash,
                        notes = sprintf("Overlap weighting (ATO); %s; exact-balance check passed (worst rel. diff %.3g)",
                                       if (has_survey) "combined with sampling weight, analysis rows as a domain of the full survey design, svyglm/svycoxph variance" else "HC0 robust SE", ow_worst))
  se_ref_o <- ps09_reference_se(data_fit, treatment, outcome_var, outcome_type, time_var)
  ps09_rows$Overlap <- data.frame(method = "Overlap weighting", se = oc_o$se, se_ref = se_ref_o, ratio = oc_o$se / se_ref_o)
} else ow_worst <- NA_real_

assert_effect_table(et)

# ---------------------------------------------------------------- balance ---
msg("[6/9] covariate balance (cobalt, binary='std', s.d.denom='pooled')")
bal <- balance_table(psm_obj = psm_r$match_obj, iptw_obj = iptw_r$weightit_obj, overlap_obj = overlap_r$weightit_obj)
balance_verdicts <- list()
for (m in intersect(c("PSM", "IPTW", "Overlap weighting"), unique(bal$method))) balance_verdicts[[m]] <- balance_verdict(bal, m, smd_threshold, smd_acceptable)

# Under a declared survey design, tables/*_balance.md reports SURVEY-WEIGHTED
# SMDs (cobalt picks up s.weights from the matchit/weightit object
# automatically); spec sec 8.2 requires the PS-weight-ONLY (non-survey-
# weighted) reference to be recoverable too, since the two are different
# estimands (M8 in the acceptance report). Computed directly from a
# formula+weights call to cobalt::bal.tab() so the sampling weight never
# enters it.
unweighted_smd_ref <- NULL
if (has_survey) {
  fml_bal <- stats::as.formula(paste(treatment, "~", paste(ps_covars, collapse = " + ")))
  .ps_max_smd_ps_only <- function(w, mth) {
    bt <- tryCatch(cobalt::bal.tab(fml_bal, data = data_fit, weights = w, method = mth,
                                   binary = "std", s.d.denom = "pooled", un = FALSE)$Balance,
                  error = function(e) NULL)
    if (is.null(bt)) return(NA_real_)
    bt <- bt[!(rownames(bt) %in% c("distance", "prop.score")), , drop = FALSE]
    suppressWarnings(max(abs(bt$Diff.Adj), na.rm = TRUE))
  }
  ref_vals <- c(
    IPTW = if (!is.null(iptw_r)) .ps_max_smd_ps_only(iptw_r$weights, "weighting") else NA_real_,
    Overlap = if (!is.null(overlap_r)) .ps_max_smd_ps_only(overlap_r$weights, "weighting") else NA_real_)
  unweighted_smd_ref <- ref_vals[!is.na(ref_vals)]
  if (!length(unweighted_smd_ref)) unweighted_smd_ref <- NULL
}

make_love_plot(psm_r$match_obj, iptw_r$weightit_obj, overlap_r$weightit_obj,
              file.path(outdir, "figures", paste0(prefix, "_love_plot.png")),
              file.path(outdir, "figures", paste0(prefix, "_love_plot.pdf")),
              var_labels = var_labels)
if (!is.null(iptw_r) || !is.null(overlap_r)) {
  make_weight_distribution_figure(data_fit[[treatment]], iptw_weights = iptw_r$weights, overlap_weights = overlap_r$weights,
                                  path_png = file.path(outdir, "figures", paste0(prefix, "_weight_distribution.png")),
                                  path_pdf = file.path(outdir, "figures", paste0(prefix, "_weight_distribution.pdf")))
}

primary_method <- switch(estimand,
  ATT = if ("psm" %in% methods) "PSM" else if ("iptw" %in% methods) "IPTW" else NULL,
  ATE = if ("iptw" %in% methods) "IPTW" else NULL,
  ATO = if ("overlap" %in% methods) "Overlap weighting" else NULL)

n_by_method <- stats::setNames(et$n_unweighted, et$analysis_id)

msg("[7/9] QC guardrail report (PS-01 .. PS-LONELY)")
qc_ctx <- list(estimand = estimand, role = role, methods = methods,
              exposure_only_dropped = exposure_only_dropped, overlap_tier = ov$tier, overlap_message = ov$message,
              effective_caliper = psm_r$effective_caliper, ow_worst_relative_diff = ow_worst,
              kappa = psfit$kappa, standardized = psfit$standardized, cont_vars_standardized = psfit$cont_vars_standardized,
              s_weights_range = psfit$s_weights_range, ps09 = do.call(rbind, ps09_rows), balance_verdicts = balance_verdicts,
              primary_method = primary_method, n_by_method = n_by_method, lonely_psu_count = lonely_psu_count,
              exposure_was_continuous = exposure_was_continuous, outcome_type = outcome_type,
              n_dropped = prep$n_dropped, n_total = prep$n_total, missing_by_var = prep$missing_by_var,
              level1 = prep$level1, level0 = prep$level0, n_treated = n_treated, n_control = n_control,
              treated_level_explicit = prep$treated_level_explicit, unweighted_smd_ref = unweighted_smd_ref)
checks <- run_qc(qc_ctx)
blocked <- qc_blocks_draft(checks, force = force)
msg("      %d/%d rule(s) triggered ; %d blocking%s", sum(checks$triggered), nrow(checks), sum(checks$triggered & checks$blocking),
    if (any(checks$triggered & checks$blocking) && force) " (overridden by --force)" else if (any(checks$triggered & checks$blocking)) " -- draft withheld" else "")

# ------------------------------------------------------------------ output --
msg("[8/9] tables, figures, QC report")

# Rounded, reader-facing copies for the .md renders ONLY -- the .csv siblings
# keep full machine precision (same "raw csv / rounded md" split the effect
# table already used via et/et_disp). Fixes M11: three of these tables
# previously rendered raw doubles straight into the .md ("-3.681640e-01",
# "2.00000000", p_value "2.918284e-04") because they went through
# render_md_table() on unrounded numeric columns, unlike the effect table's
# own render_effect_table_md(digits=2) path.
.ps_round_num <- function(v, digits) ifelse(is.na(v), NA_real_, round(v, digits))
.ps_round_int <- function(v) ifelse(is.na(v), NA_integer_, as.integer(round(v)))

et_disp <- et
et_disp$term <- apply_var_labels(et_disp$term, var_labels, fallback = "the exposure")
render_effect_table_md(et_disp, title = "Table. Effect estimates by method", style = "ama", digits = 2, reader_facing = TRUE,
                       footnote = paste(TARGET_POP_SENTENCE, sprintf("Declared estimand: %s (role: %s); primary-analysis row: %s.", estimand, role, primary_method %||% "not determined")),
                       path = file.path(outdir, "tables", paste0(prefix, "_effects_by_method.md")))
ms_flow_effects(et, prep$n_total, "participants before matching or weighting")
utils::write.csv(et, file.path(outdir, "tables", paste0(prefix, "_effects_by_method.csv")), row.names = FALSE)

adjustments <- list(Unadjusted = list(data = prep$data, weights = NULL, balance_method = "Unadjusted"))
if (!is.null(psm_r)) adjustments$PSM <- list(data = prep$data[match(rownames(psm_r$match_data), rownames(prep$data)), , drop = FALSE], weights = psm_r$match_data$weights, balance_method = "PSM")
if (!is.null(iptw_r)) adjustments$IPTW <- list(data = prep$data,
  weights = if (has_survey) iptw_r$weights * psfit$s_weights_raw else iptw_r$weights, balance_method = "IPTW")
if (!is.null(overlap_r)) adjustments$`Overlap weighting` <- list(data = prep$data,
  weights = if (has_survey) overlap_r$weights * psfit$s_weights_raw else overlap_r$weights, balance_method = "Overlap weighting")
baseline_disp <- baseline_characteristics_table(prep$data, treatment, confounders, bal, adjustments, var_labels)
utils::write.csv(baseline_disp,file.path(outdir,"tables",paste0(prefix,"_baseline_characteristics.csv")),row.names=FALSE)
base_sizes <- vapply(adjustments, function(a) {
  if (is.null(a$weights)) sprintf("n = %d", nrow(a$data)) else sprintf("weighted total = %.1f", sum(a$weights))
}, character(1))
render_md_table(baseline_disp, title = "Table 1. Baseline characteristics before and after propensity-score adjustment",
               footnote = paste("Continuous characteristics are mean (SD); binary and categorical characteristics are n (%). Standardised mean differences use the pooled-SD denominator.",
                                paste(sprintf("%s: %s", names(base_sizes), base_sizes), collapse = "; ")),
               path = file.path(outdir, "tables", paste0(prefix, "_baseline_characteristics.md")))

bal_disp <- bal
bal_disp$smd <- .ps_round_num(bal_disp$smd, 3)
bal_disp$variance_ratio <- .ps_round_num(bal_disp$variance_ratio, 3)
bal_disp$ks <- .ps_round_num(bal_disp$ks, 3)
bal_footnote <- if (has_survey) {
  "Standardised mean differences: binary='std', s.d.denom='pooled' (never cobalt's raw/treated-SD defaults). Under the declared complex survey design, these are SURVEY-WEIGHTED standardised mean differences (propensity-score weight combined with the sampling weight) -- see qc/*_qc.md (PS-SVY-SMD) for the propensity-score-weight-only reference, a different estimand. Variance ratio acceptable range [0.5, 2.0] (cobalt convention). The propensity score itself (distance/prop.score) is excluded from every row and from any max|SMD| summary."
} else {
  "Standardised mean differences: binary='std', s.d.denom='pooled' (never cobalt's raw/treated-SD defaults). Variance ratio acceptable range [0.5, 2.0] (cobalt convention). The propensity score itself (distance/prop.score) is excluded from every row and from any max|SMD| summary."
}
render_md_table(bal_disp, title = "Supplementary diagnostic. Covariate balance (SMD, variance ratio, KS -- no P values)",
               footnote = bal_footnote,
               path = file.path(outdir, "qc", paste0(prefix, "_balance_diagnostics.md")))
utils::write.csv(bal, file.path(outdir, "qc", paste0(prefix, "_balance_diagnostics.csv")), row.names = FALSE)

utils::write.csv(ov$summary, file.path(outdir, "tables", paste0(prefix, "_overlap_summary.csv")), row.names = FALSE)
ov_disp <- ov$summary
ov_disp$value <- vapply(seq_len(nrow(ov_disp)), function(i) {
  st <- ov_disp$stat[i]; v <- ov_disp$value[i]
  if (grepl("^n_", st)) as.character(.ps_round_int(v))
  else if (identical(st, "coverage_pct")) sprintf("%.1f", v)
  else sprintf("%.4f", v)
}, character(1))
render_md_table(ov_disp, title = "Table. Propensity-score overlap / positivity summary",
               footnote = ov$message, path = file.path(outdir, "tables", paste0(prefix, "_overlap_summary.md")))

if (!is.null(caliper_sens)) {
  utils::write.csv(caliper_sens, file.path(outdir, "tables", paste0(prefix, "_caliper_sensitivity.csv")), row.names = FALSE)
  cs_disp <- caliper_sens
  cs_disp$n_matched <- .ps_round_int(cs_disp$n_matched); cs_disp$n_treated_matched <- .ps_round_int(cs_disp$n_treated_matched)
  cs_disp$estimate <- .ps_round_num(cs_disp$estimate, 2); cs_disp$ci_low <- .ps_round_num(cs_disp$ci_low, 2); cs_disp$ci_high <- .ps_round_num(cs_disp$ci_high, 2)
  cs_disp$max_abs_smd <- .ps_round_num(cs_disp$max_abs_smd, 3)
  cs_disp$p_value <- vapply(cs_disp$p_value, function(p) fmt_p(p, style = "bare"), character(1))
  render_md_table(cs_disp, title = "Table. Caliper sensitivity (matching)",
                 footnote = "Austin 2011 (PMID 20925139): MSE-minimising interval is 0.20-0.55 SD(logit PS).",
                 path = file.path(outdir, "tables", paste0(prefix, "_caliper_sensitivity.md")))
}
if (!is.null(trim_sens)) {
  utils::write.csv(trim_sens, file.path(outdir, "tables", paste0(prefix, "_trim_sensitivity.csv")), row.names = FALSE)
  ts_disp <- trim_sens
  ts_disp$estimate <- .ps_round_num(ts_disp$estimate, 2); ts_disp$ci_low <- .ps_round_num(ts_disp$ci_low, 2); ts_disp$ci_high <- .ps_round_num(ts_disp$ci_high, 2)
  ts_disp$max_abs_smd <- .ps_round_num(ts_disp$max_abs_smd, 3)
  render_md_table(ts_disp, title = "Table. Trimming sensitivity (ATE-scale IPTW)",
                 footnote = "Sturmer et al. 2010 (PMID 20716704): trimmed estimates do not correspond to the same causal parameter as the untrimmed estimate. Sensitivity only -- overlap weighting is this module's default answer to extreme weights.",
                 path = file.path(outdir, "tables", paste0(prefix, "_trim_sensitivity.md")))
}

msg("      forest plot (multi-method)")
et_forest <- et
et_forest$panel <- et_forest$analysis_id
et_forest$term <- apply_var_labels(treatment, var_labels, fallback = "the exposure")
# build_forest_footnote(n_subgroups = NULL) still emits subgroup-specific
# sentences it should skip in that case (this module's
# references/troubleshooting.md documents the finding) -- this footnote is
# hand-written instead of routed through that helper.
forest_footnote <- paste(
  sprintf("Adjusted for %s.", paste(apply_var_labels(ps_covars, var_labels, fallback = "measured covariates"), collapse = ", ")),
  sprintf("Unweighted N differs across methods by construction (matching drops unmatched rows; weighting keeps all %d rows).", prep$n_cc),
  "PSM = propensity-score matching; IPTW = inverse probability of treatment weighting.",
  "Vertical dashed line = null effect (0).")
forest_ref <- if (isTRUE(eff$ratio)) 1 else 0
forest_range <- range(c(et_forest$ci_low, et_forest$ci_high, forest_ref), finite = TRUE)
forest_ticks <- pretty(forest_range, n = 3)
forest_ticks <- forest_ticks[forest_ticks >= forest_range[1] & forest_ticks <= forest_range[2]]
if (isTRUE(eff$ratio)) forest_ticks <- forest_ticks[forest_ticks > 0]
fp <- withCallingHandlers(
  forest_plot(et_forest, preset = "multi-method", ratio = isTRUE(eff$ratio),
              effect_label = sprintf("%s (%s%% CI)", effect_type, .ci_pct(alpha)),
              xlab = sprintf("%s (%s%% CI)", effect_type, .ci_pct(alpha)),
              ticks_at = forest_ticks,
              legend_name = "Method", legend_position = "bottom",
              footnote = forest_footnote,
              title = sprintf("Figure. %s by propensity-score method", apply_var_labels(outcome_var, var_labels, fallback = "the outcome"))),
  message = function(m) { if (grepl("^MS_NOTE: n_unweighted differs", conditionMessage(m))) invokeRestart("muffleMessage") })
forest_png <- file.path(outdir, "figures", paste0(prefix, "_forest_methods.png"))
save_forest(fp, forest_png, width = fp$width_in + 1.25)
make_png_opaque(forest_png)
save_forest(fp, file.path(outdir, "figures", paste0(prefix, "_forest_methods.pdf")))

writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")],
                 file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

msg("[9/9] draft text")
res <- list(outcome_var = outcome_var, outcome_type = outcome_type, time_var = time_var, treatment = treatment,
           effect = eff, level0 = prep$level0, level1 = prep$level1, n_treated = n_treated, n_control = n_control,
           n_cc = prep$n_cc, n_total = prep$n_total, n_dropped = prep$n_dropped, missing_by_var = prep$missing_by_var,
           confounders = confounders, cont_vars_standardized = psfit$cont_vars_standardized,
           standardized = psfit$standardized, overlap = ov, methods = methods, caliper = caliper, ratio = ratio,
           replace = replace, match_method = match_method, psm = psm_r, iptw = iptw_r, stabilize = stabilize,
           smd_threshold = smd_threshold, smd_acceptable = smd_acceptable, has_survey = has_survey,
           regression_covars = regression_covars, caliper_sensitivity = caliper_sens, trim_sensitivity = trim_sens,
           packages = c("MatchIt", "WeightIt", "cobalt", "sandwich", if (has_survey) "survey"),
           alpha = alpha, effect_table = et, estimand = estimand, role = role, primary_method = primary_method,
           balance_verdicts = balance_verdicts, var_labels = var_labels,
           treated_label = treated_label, control_label = control_label)

methods_txt <- methods_en(res); results_txt <- results_en(res); legend_txt <- legend_en(res)
robust_txt <- robustness_paragraph(res); limitations_txt <- limitations_en(res)

draft <- c(sprintf("# Propensity-score workup draft -- %s", prefix), "",
          "Numbers below are generated from the fitted models. Edit the wording freely, but",
          "re-run rather than retype if any estimate changes.", "")
if (blocked) {
  draft <- c(draft, "## DRAFT WITHHELD", "",
            "One or more high-severity QC rules triggered (see qc/*_qc.md) and --force was not given.",
            "Methods/Results are NOT included below. Address the finding(s), or re-run with --force.")
} else {
  draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt,
            "", "## Robustness across methods", "", robust_txt,
            "", "## Figure legend", "", paste(legend_txt, collapse = " "))
  if (!is.null(limitations_txt)) draft <- c(draft, "", "## Limitations", "", limitations_txt)
  if (identical(lang, "cn") || identical(lang, "both")) {
    msg("      note: --lang %s requested, but this module's deliverables are English-only by spec (P2-propensity-score.md sec 10) -- no Chinese draft is produced.", lang)
  }
}
draft <- c(draft, "", "## Effect estimates by method", "",
          "See the reader-facing effect-estimates table in tables/*_effects_by_method.md.")
writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

# --------------------------------------------------------------- provenance --
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", paste0(prefix, "_session_info.txt")))

.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", s, fixed = TRUE))
.yaml_list <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .yaml_sq, character(1)), collapse = ", "))
spec_used <- c(
  "# Replayable spec for THIS module's own --spec reader (read_ps_spec_args() in run_ps.R),",
  "# NOT _shared/scripts/spec.R (which does not yet know a 'propensity_score' block -- see",
  "# references/troubleshooting.md).",
  sprintf("data: %s", .yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  # treated_level records which value coerce_binary_treatment() actually
  # used, whether pinned via --treated-level or picked by the sort()
  # default -- a replay of this spec reproduces the same treated/control
  # assignment either way (M7 in the acceptance report).
  sprintf("exposure: {var: %s, treated_level: %s}", .yaml_sq(treatment), .yaml_sq(prep$level1)),
  sprintf("outcome: {var: %s, type: %s%s}", .yaml_sq(outcome_var), .yaml_sq(outcome_type),
         if (!is.null(time_var)) sprintf(", time: %s", .yaml_sq(time_var)) else ""),
  "propensity_score:",
  sprintf("  estimand: %s", .yaml_sq(estimand)),
  sprintf("  role: %s", .yaml_sq(role)),
  sprintf("  methods: %s", .yaml_list(methods)),
  "  ps_model:",
  sprintf("    confounders: %s", .yaml_list(confounders)),
  if (length(outcome_only)) sprintf("    outcome_only: %s", .yaml_list(outcome_only)),
  if (length(exposure_only)) sprintf("    exposure_only: %s", .yaml_list(exposure_only)),
  if (length(mediators)) sprintf("    mediators: %s", .yaml_list(mediators)),
  sprintf("  matching: {caliper: %.4f, ratio: %d, replace: %s, method: %s}", caliper, ratio, tolower(as.character(replace)), .yaml_sq(match_method)),
  sprintf("  weighting: {stabilize: %s, trim: %s}", tolower(as.character(stabilize)), .yaml_sq(trim_rule)),
  sprintf("  balance: {smd_threshold: %.3f, smd_acceptable: %.3f}", smd_threshold, smd_acceptable),
  sprintf("models: {regression_reference: {covars: %s}}", .yaml_list(regression_covars)),
  if (has_survey) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}",
                          .yaml_sq(weights_col), .yaml_sq(svy_strata), .yaml_sq(svy_psu), tolower(as.character(svy_nest))) else "survey: {}",
  # alpha and --labels/--treated-label/--control-label previously fell out of
  # this "replayable spec" entirely -- a replay reproduced neither the CI
  # width nor the reader-facing names it claimed to carry (minor 14 in the
  # acceptance report).
  sprintf("output: {outdir: %s, prefix: %s, lang: %s, seed: %d, alpha: %.4f}", .yaml_sq(outdir), .yaml_sq(prefix), .yaml_sq(lang), as.integer(seed), alpha),
  if (length(var_labels)) c("labels:", sprintf("  %s: %s", names(var_labels), vapply(var_labels, .yaml_sq, character(1)))) else "labels: {}",
  if (!is.null(treated_label) || !is.null(control_label))
    sprintf("arm_labels: {treated: %s, control: %s}",
           .yaml_sq(treated_label %||% ""), .yaml_sq(control_label %||% "")) else "arm_labels: {}",
  "",
  sprintf("# ps_model_standardized: %s (%s)", psfit$standardized, paste(psfit$cont_vars_standardized, collapse = ",")),
  sprintf("# force_override_used: %s", force))
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))

results_json <- list(
  treatment = treatment, outcome = outcome_var, model = outcome_type, estimand = estimand, role = role,
  n_total = prep$n_total, n_cc = prep$n_cc, n_treated = n_treated, n_control = n_control,
  overlap_coverage_pct = ov$summary$value[ov$summary$stat == "coverage_pct"], overlap_tier = ov$tier,
  primary_method = primary_method, kappa = psfit$kappa, standardized = psfit$standardized,
  qc_triggered = sum(checks$triggered), qc_blocking_triggered = sum(checks$triggered & checks$blocking),
  draft_blocked = blocked, force_override = force)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.", prefix, prefix)

ms_content_finish()
