#!/usr/bin/env Rscript
# run_diagacc.R -- one-command single-study diagnostic-accuracy analysis
# (per-subject index test score vs a binary reference standard).
#
# Produces the full artefact set STARD 2015 + this module's own QC guardrails
# require: contingency table, primary accuracy table, multi-cutoff table,
# predictive-value-by-prevalence table, AUC summary (+ comparison), cut-off
# optimism table (when a data-driven cut-off is used), participant-flow
# table, ROC/comparison/distribution/pAUC figures, STARD checklist,
# Methods/Results/figure-legend drafts, a QC guardrail report, results.json
# (the single machine-readable source every other artefact's numbers trace
# back to), and provenance.
#
# Usage:
#   Rscript run_diagacc.R --data cohort.csv --score s100b --reference outcome \
#     --positive-class Poor --direction higher-is-positive \
#     --cutpoint 0.205 --cutpoint-source prespecified \
#     --labels labels.csv --seed 20260814 --outdir out/
#
# Run with --help for the full option list. ASCII only on purpose: R on
# Windows with a non-UTF8 locale mangles UTF-8 source.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(here, "diagacc_core.R"))
  source(file.path(here, "diagacc_qc.R"))
  source(file.path(here, "diagacc_plot.R"))
  source(file.path(here, "diagacc_report.R"))
  source(file.path(here, "diagacc_spec.R"))
  library(pROC)
}))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------ arg parsing ----
# Hand-rolled (no optparse dependency, per audit3p section 8). Repeated flags
# accumulate into a vector (used by --compare-score / --compare-score-label)
# rather than the last one silently winning.
parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- c(out[[kv[1]]], paste(kv[-1], collapse = "="))
      i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- c(out[[key]], argv[i + 1]); i <- i + 2
    } else { out[[key]] <- c(out[[key]], "TRUE"); i <- i + 1 }
  }
  out
}

USAGE <- "
Single-study diagnostic-accuracy analysis (medstat / diagnostic-accuracy skill)

Required
  --data PATH                 per-subject CSV, one row per participant
  --score NAME                index-test column (continuous or 0/1)
  --reference NAME            reference-standard column
  --positive-class VALUE      level of --reference meaning 'has target condition' (no default)
  --direction WORD            higher-is-positive | lower-is-positive (no default)
  --seed N                    required whenever any bootstrap path runs
  --outdir PATH

Cut-off
  --cutpoint VALUE            numeric (pre-specified) | youden | closest.topleft
  --cutpoint-source SRC       required when --cutpoint is numeric:
                               prespecified | published | guideline | exploratory
  --cutpoints a,b,c           multi-cutoff table thresholds (independent of --cutpoint)
  --internal-validation MODE  loo | bootstrap | none (default loo; applies to a data-driven cutpoint)
  --allow-optimistic-cutpoint override DA-12 (recorded in provenance/)

Comparison / partial AUC
  --compare-score NAME        a second index test; repeatable for >1 comparison
  --compare-score-label TEXT  paired 1:1 with --compare-score by position
  --pauc lo,hi                partial-AUC range (e.g. 0.9,1.0); triggers bootstrap-only inference
  --pauc-focus WORD           specificity | sensitivity (required when --pauc is given)
  --boot-n N                  bootstrap replicates (default 2000)

Reader-facing names (required to generate draft/)
  --labels PATH                labels.csv (key,label)
  --score-label TEXT            shorthand for one row of labels.csv
  --compare-score-label TEXT    shorthand, paired with --compare-score
  --target-condition TEXT       else a STARD placeholder is used
  --study-design WORD           prospective | retrospective; else a STARD placeholder
  --cutpoint-rationale TEXT     else a STARD placeholder

Other
  --prevalence-grid a,b,c     default 0.01,0.05,0.10,0.25,0.50 (sample prevalence always added)
  --ci-method exact|wilson    default exact (Clopper-Pearson)
  --conf-level P              default 0.95
  --unit TEXT                 unit string shown after the cut-off value (default '')
  --id NAME                   id column, used only to flag duplicated rows (DA-04)
  --indeterminate-value TEXT  sentinel string in --reference marking an indeterminate result
  --indeterminate MODE        exclude | positive | negative (default exclude)
  --subgroup NAME             repeatable; triggers a per-level accuracy table
  --lang en                   only 'en' is implemented; all output is English regardless
  --spec PATH                 module-local spec.yaml (top-level 'diagacc:' block); CLI flags
                               above override the same-named spec.yaml value when both are given
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_public_cli <- function(opt) {
  if (!is.null(opt[["help"]])) return(opt)
  for (key in c("allow-optimistic-cutpoint","force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
  if (!is.null(opt[["labels-file"]])) {
    if (!is.null(opt[["labels"]])) stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
    opt[["labels"]] <- opt[["labels-file"]]; opt[["labels-file"]] <- NULL
  }
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --allow-optimistic-cutpoint true|false  Explicit value; a bare switch means true.\n  --boot-n VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --compare-score VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --compare-score-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --conf-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cutpoint VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cutpoint-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cutpoint-source VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cutpoints VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --direction VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --id VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --indeterminate VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --indeterminate-value VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --internal-validation VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pauc VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --pauc-focus VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --positive-class VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  Run-record prefix only; legacy fixed artifact filenames are retained.\n  --prevalence-grid VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reference VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --score VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --score-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --study-design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroup VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --target-condition VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON_OR_FILE  Original label, unit and scale metadata for shared content checks.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_raw <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_raw[["help"]])) { cat(USAGE); quit(status = 0) }
opt <- lapply(opt_raw, function(v) v[1])          # scalar view for single-value flags
opt_vec <- opt_raw                                # vector view for repeatable flags

spec <- NULL
if (!is.null(opt[["spec"]])) spec <- read_diagacc_spec(opt[["spec"]])

gv <- function(key, default = NULL) spec_value(opt, spec, key, default)

# ------------------------------------------------------------- required ------
data_path <- gv("data")
score_col <- gv("score")
reference_col <- gv("reference")
positive_class <- gv("positive_class") %||% gv("positive-class")
direction_word <- gv("direction")
seed_raw <- gv("seed")
outdir <- gv("outdir")

req_missing <- character(0)
if (is.null(data_path)) req_missing <- c(req_missing, "--data")
if (is.null(score_col)) req_missing <- c(req_missing, "--score")
if (is.null(reference_col)) req_missing <- c(req_missing, "--reference")
if (is.null(outdir)) req_missing <- c(req_missing, "--outdir")
if (length(req_missing)) { cat(USAGE); stop(sprintf("MS_MISSING_PARAMETER: missing required argument(s): %s",
                                                     paste(req_missing, collapse = ", ")), call. = FALSE) }
if (is.null(positive_class)) stop("MS_MISSING_POSITIVE_CLASS: --positive-class is required and has no default (DA-M03).", call. = FALSE)
if (is.null(direction_word)) stop("MS_MISSING_DIRECTION: --direction is required and has no default (DA-M03).", call. = FALSE)
if (!direction_word %in% c("higher-is-positive", "lower-is-positive")) {
  stop(sprintf("MS_INVALID_PARAMETER: --direction must be 'higher-is-positive' or 'lower-is-positive', got '%s'.", direction_word), call. = FALSE)
}
direction <- if (direction_word == "higher-is-positive") "<" else ">"
if (is.null(seed_raw) || !nzchar(seed_raw)) stop("MS_MISSING_SEED: --seed is required (any bootstrap path needs a recorded seed).", call. = FALSE)
seed <- suppressWarnings(as.integer(seed_raw))
if (is.na(seed)) stop("MS_INVALID_PARAMETER: --seed must be an integer.", call. = FALSE)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
ms_run_start(outdir, opt[["prefix"]] %||% "", module = "diagnostic-accuracy")
source(file.path(here, "..", "..", "_shared", "scripts", "content_gate.R"))
.ms_content_opt <- opt
.ms_content_raw <- parse_args(commandArgs(trailingOnly=TRUE))
for (.key in c("labels", "labels-file", "var-meta")) if (!is.null(.ms_content_raw[[.key]])) .ms_content_opt[[.key]] <- .ms_content_raw[[.key]]
ms_content_init(.ms_content_opt, "diagnostic-accuracy", outdir, opt[["prefix"]] %||% "diagnostic")

for (sub in c("figures", "tables", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE)

csv_list <- function(v, num = FALSE) {
  if (is.null(v) || !nzchar(v)) return(NULL)
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]]); p <- p[nzchar(p)]
  if (num) as.numeric(p) else p
}

conf_level <- as.numeric(gv("conf_level") %||% gv("conf-level") %||% "0.95")
ci_method <- gv("ci_method") %||% gv("ci-method") %||% "exact"
ci_method_label_txt <- if (identical(ci_method, "wilson")) "Wilson score intervals" else "exact (Clopper-Pearson) intervals"
ci_method_adj <- if (identical(ci_method, "wilson")) "Wilson score" else "exact (Clopper-Pearson)"   # D16
boot_n <- as.integer(gv("boot_n") %||% gv("boot-n") %||% "2000")
unit <- gv("unit") %||% ""
internal_validation <- gv("internal_validation") %||% gv("internal-validation") %||% "loo"
allow_optimistic <- .ms_cli_bool(opt[["allow-optimistic-cutpoint"]])
indeterminate_value <- gv("indeterminate_value") %||% gv("indeterminate-value")
indeterminate_policy <- gv("indeterminate") %||% "exclude"
lang <- gv("lang") %||% "en"

# ----------------------------------------------------------------- inputs ----
if (!file.exists(data_path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", data_path), call. = FALSE)
dat <- utils::read.csv(data_path, stringsAsFactors = FALSE, check.names = TRUE)
n_input <- nrow(dat)
if (!n_input) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)
if (!score_col %in% names(dat)) stop(sprintf("MS_MISSING_COLUMN: --score column '%s' not found.", score_col), call. = FALSE)
if (!reference_col %in% names(dat)) stop(sprintf("MS_MISSING_COLUMN: --reference column '%s' not found.", reference_col), call. = FALSE)

qc_rows <- list()

id_col_name <- gv("id")
if (!is.null(id_col_name) && id_col_name %in% names(dat)) qc_rows$da04 <- qc_da04(dat[[id_col_name]])

if (!indeterminate_policy %in% c("exclude", "positive", "negative")) {
  stop(sprintf("MS_INVALID_PARAMETER: --indeterminate must be 'exclude', 'positive', or 'negative', got '%s'.",
              indeterminate_policy), call. = FALSE)
}

ref_raw <- as.character(dat[[reference_col]])
is_indet_ref <- rep(FALSE, n_input)
if (!is.null(indeterminate_value)) {
  is_indet_ref <- !is.na(ref_raw) & tolower(trimws(ref_raw)) == tolower(trimws(indeterminate_value))
}
n_indet_total <- sum(is_indet_ref)  # descriptive count -- how many indeterminate results exist,
                                     # independent of whether the primary analysis excludes or
                                     # substitutes them (used for DA-16 / STARD item 15 / the
                                     # always-produced indeterminate_sensitivity table).

score_missing <- is.na(dat[[score_col]])
ref_missing <- is.na(dat[[reference_col]]) | ref_raw == ""

# --------------------------------------------------------- level discovery ---
# Pass 1: find the two "real" (non-indeterminate) reference-standard levels
# using the SAME exclude-everything mask regardless of --indeterminate, since
# positive_class/negative_class must be resolved before an indeterminate row
# can be substituted with either label's text (pass 2 below).
cc_discovery <- !score_missing & !ref_missing & !is_indet_ref
dat_discovery <- dat[cc_discovery, , drop = FALSE]
ref_levels_found <- unique(as.character(dat_discovery[[reference_col]]))
qc_rows$da03 <- qc_da03(ref_levels_found)
if (length(ref_levels_found) != 2) {
  stop(sprintf("MS_INVALID_REFERENCE: the reference standard must have exactly two levels after excluding missing/indeterminate rows; found %d: %s.",
               length(ref_levels_found), paste(ref_levels_found, collapse = ", ")), call. = FALSE)
}
if (!positive_class %in% ref_levels_found) {
  stop(sprintf("MS_INVALID_PARAMETER: --positive-class '%s' is not one of the reference-standard levels present (%s).",
              positive_class, paste(ref_levels_found, collapse = ", ")), call. = FALSE)
}
negative_class <- setdiff(ref_levels_found, positive_class)[1]
levels_vec <- c(negative_class, positive_class)

# --------------------------------------------------- primary complete case ---
# Pass 2: --indeterminate controls the PRIMARY analysis's handling (per
# references/open-issues.md #6). 'exclude' (default) drops indeterminate rows
# exactly like pass 1 above. 'positive'/'negative' instead ADMIT them into the
# primary analysis with the reference standard substituted to the named
# class, so the ROC fit, cut-off selection, and the primary 2x2 table all
# genuinely reflect the substitution DA-16/STARD item 15 describe -- a row
# can only be admitted this way if its index-test score is present.
substituted_class <- NA_character_  # the actual class label (e.g. "Poor"), not the CLI enum word
                                     # ("positive"/"negative") -- always defined so downstream text
                                     # (DA-16, STARD item 15) can reference it unconditionally.
if (identical(indeterminate_policy, "exclude")) {
  cc <- cc_discovery
  n_excl_missing_index <- sum(score_missing & !is_indet_ref)
  n_excl_missing_reference <- sum(ref_missing & !is_indet_ref)
  n_excl_indeterminate_reference <- n_indet_total
  ref_effective <- ref_raw
} else {
  cc <- !score_missing & !ref_missing
  n_excl_missing_index <- sum(score_missing)
  n_excl_missing_reference <- sum(ref_missing)
  n_excl_indeterminate_reference <- 0L
  substituted_class <- if (identical(indeterminate_policy, "positive")) positive_class else negative_class
  ref_effective <- ref_raw
  ref_effective[is_indet_ref] <- substituted_class
}
n_true_miss <- sum(score_missing | ref_missing)  # STARD 16 / DA-01: genuine missingness only,
                                                  # never conflated with indeterminacy (STARD 15).
miss_vars <- c(if (any(score_missing)) score_col, if (any(ref_missing)) reference_col)
if (n_true_miss > 0) qc_rows$da01 <- qc_da01(n_true_miss, n_input, miss_vars, sum(cc))

dat_cc <- dat[cc, , drop = FALSE]
ref_effective_cc <- ref_effective[cc]

response <- factor(ref_effective_cc, levels = levels_vec)
predictor <- as.numeric(dat_cc[[score_col]])
if (any(is.na(predictor))) stop("MS_INVALID_PARAMETER: --score column is not numeric after complete-case filtering.", call. = FALSE)

n_analysed <- length(response)
n_positive <- sum(response == positive_class)
n_negative <- sum(response == negative_class)

msg("[1/9] fitting full ROC for %s (direction: %s)", score_col, direction_word)
full_fit <- fit_full_roc(response, predictor, levels_vec, direction, conf_level = conf_level)
auto_chk <- direction_auto_check(response, predictor, levels_vec, direction, full_fit$auc)
auto_chk$declared_direction_label <- direction_word
qc_rows$da06 <- qc_da06(auto_chk)
qc_rows$da07 <- qc_da07(full_fit$auc)
msg("      AUC = %.4f (DeLong %d%% CI %.4f-%.4f)", full_fit$auc, round(100 * conf_level), full_fit$ci_low, full_fit$ci_high)
qc_rows$da14_auc <- qc_da14(full_fit$auc, full_fit$ci_low, full_fit$ci_high, sprintf("AUC (%s)", score_col))

# ------------------------------------------------------- primary cut-off -----
cutpoint_opt <- gv("cutpoint")
cutpoint_source <- gv("cutpoint_source") %||% gv("cutpoint-source")
cutpoint_kind <- NULL   # "prespecified" | "youden" | "closest.topleft" | NULL
acc <- NULL; lr <- NULL; primary_threshold <- NA_real_
cutopt_table <- NULL

if (!is.null(cutpoint_opt)) {
  if (cutpoint_opt %in% c("youden", "closest.topleft")) {
    cutpoint_kind <- cutpoint_opt
    msg("[2/9] data-driven cut-off (%s)", cutpoint_kind)
    best_y <- roc_best_cutoff(full_fit$roc, "youden")
    best_t <- roc_best_cutoff(full_fit$roc, "closest.topleft")
    qc_rows$da10 <- qc_da10(best_y$threshold, best_t$threshold)
    chosen <- if (cutpoint_kind == "youden") best_y else best_t
    primary_threshold <- chosen$threshold
    acc <- accuracy_from_counts(chosen$tp, chosen$fn, chosen$fp, chosen$tn, conf_level, ci_method)
    lr <- simel_lr(chosen$tp, chosen$fn, chosen$fp, chosen$tn, conf_level)

    ci_coord <- tryCatch(cutoff_ci_coords(full_fit$roc, cutpoint_kind, boot_n = boot_n, seed = seed, conf_level = conf_level),
                         error = function(e) NULL)
    have_ci_coord <- !is.null(ci_coord)
    if (internal_validation == "loo") {
      cv <- loo_cutoff_validation(response, predictor, levels_vec, direction, cutpoint_kind)
      cv_acc <- accuracy_from_counts(cv$tp, cv$fn, cv$fp, cv$tn, conf_level, ci_method)
      cv_method_label <- "leave-one-out"
      have_cv <- TRUE
    } else if (internal_validation == "bootstrap") {
      # D9 (audit): out-of-bag bootstrap internal validation. Refit + reselect
      # the cut-off on each of B resamples, evaluate Se/Sp on THAT resample's
      # own out-of-bag rows, and report the mean of the per-resample values
      # with their percentile interval. (The previous code summed the
      # out-of-bag predictions of all resamples into one 2x2 table and applied
      # Clopper-Pearson to the inflated pooled count -- an interval ~9x too
      # narrow -- and called it "0.632+-style" without doing .632+.)
      set.seed(seed)
      n <- length(response)
      bs_se <- numeric(0); bs_sp <- numeric(0)
      for (b in seq_len(min(boot_n, 200))) {
        idx <- sample.int(n, n, replace = TRUE)
        oob <- setdiff(seq_len(n), unique(idx))
        if (!length(oob)) next
        rr <- tryCatch(build_roc(response[idx], predictor[idx], levels_vec, direction), error = function(e) NULL)
        if (is.null(rr)) next
        cut_b <- tryCatch(as.numeric(pROC::coords(rr, x = "best", best.method = cutpoint_kind, ret = "threshold"))[1],
                          error = function(e) NA_real_)
        if (is.na(cut_b)) next
        pred_pos <- if (direction == "<") predictor[oob] >= cut_b else predictor[oob] <= cut_b
        act_pos <- response[oob] == positive_class
        if (sum(act_pos) == 0 || sum(!act_pos) == 0) next   # Se or Sp undefined on this out-of-bag sample
        bs_se <- c(bs_se, sum(pred_pos & act_pos) / sum(act_pos))
        bs_sp <- c(bs_sp, sum(!pred_pos & !act_pos) / sum(!act_pos))
      }
      if (length(bs_se) >= 2) {
        alpha_bs <- 1 - conf_level
        qs <- function(v) unname(stats::quantile(v, c(alpha_bs / 2, 1 - alpha_bs / 2), names = FALSE, type = 7))
        cv_acc <- list(sens = mean(bs_se), sens_lo = qs(bs_se)[1], sens_hi = qs(bs_se)[2],
                       spec = mean(bs_sp), spec_lo = qs(bs_sp)[1], spec_hi = qs(bs_sp)[2],
                       youden_j = mean(bs_se + bs_sp - 1), n_resamples = length(bs_se))
        cv_method_label <- sprintf("out-of-bag bootstrap (%d resamples, percentile interval)", length(bs_se))
        have_cv <- TRUE
      } else {
        cv_acc <- NULL; cv_method_label <- "none"; have_cv <- FALSE
      }
    } else {
      have_cv <- FALSE
      cv_acc <- NULL
      cv_method_label <- "none"
    }

    # DA-12 fires whenever any part of the mandatory trio (bootstrap cut-off
    # interval / internal validation / caveat sentence) is absent -- it
    # always FIRES so the QC log records the gap; --allow-optimistic-cutpoint
    # only changes whether that H-severity row is allowed to block draft/
    # generation (handled later via blocking_after_override), it does not
    # suppress the row itself.
    missing_parts <- character(0)
    if (!have_ci_coord) missing_parts <- c(missing_parts, "the bootstrap interval for the cut-off itself")
    if (!have_cv) missing_parts <- c(missing_parts, "an internal-validation estimate (--internal-validation was 'none')")
    if (length(missing_parts)) qc_rows$da12 <- qc_da12(paste(missing_parts, collapse = "; "))

    if (have_ci_coord) qc_rows$da13 <- qc_da13(primary_threshold, ci_coord$threshold_lo, ci_coord$threshold_hi)

    cv_ci_method_txt <- if (have_cv && identical(internal_validation, "bootstrap"))
      "percentile interval over out-of-bag resamples, cut-off re-selected each resample"   # D9
      else if (have_cv) sprintf("%s, at the %s fixed cut-off", ci_method_label_txt, cv_method_label) else NA_character_
    cutopt_table <- data.frame(
      Quantity = c("Cut-off", "Sensitivity (apparent)", "Specificity (apparent)", "Youden J (apparent)",
                  sprintf("Sensitivity (%s)", cv_method_label), sprintf("Specificity (%s)", cv_method_label),
                  sprintf("Youden J (%s)", cv_method_label)),
      Estimate = c(sprintf("%.4g", primary_threshold), sprintf("%.4f", acc$sens), sprintf("%.4f", acc$spec),
                  sprintf("%.4f", acc$youden_j),
                  if (have_cv) sprintf("%.4f", cv_acc$sens) else "not computed",
                  if (have_cv) sprintf("%.4f", cv_acc$spec) else "not computed",
                  if (have_cv) sprintf("%.4f", cv_acc$youden_j) else "not computed"),
      CI = c(if (have_ci_coord) sprintf("%.4g to %.4g", ci_coord$threshold_lo, ci_coord$threshold_hi) else "not computed",
            if (have_ci_coord) sprintf("%.4f to %.4f", ci_coord$sens_lo, ci_coord$sens_hi) else "--",
            if (have_ci_coord) sprintf("%.4f to %.4f", ci_coord$spec_lo, ci_coord$spec_hi) else "--",
            "--",
            if (have_cv) sprintf("%.4f to %.4f", cv_acc$sens_lo, cv_acc$sens_hi) else "--",
            if (have_cv) sprintf("%.4f to %.4f", cv_acc$spec_lo, cv_acc$spec_hi) else "--", "--"),
      # The "apparent" rows' CI and the internally-validated rows' CI are two
      # different kinds of interval that happen to share one column -- the
      # bootstrap interval re-selects the cut-off on every replicate (honest
      # about selection uncertainty), the internally-validated rows' interval
      # is a plain fixed-cut-off interval on pooled out-of-sample counts. A
      # reader comparing the two CI widths needs to know that up front (spec
      # section 5.3), not infer it from the Quantity label alone.
      "CI method" = c(if (have_ci_coord) "bootstrap, cut-off re-selected each replicate" else "not computed",
                      if (have_ci_coord) "bootstrap, cut-off re-selected each replicate" else "not computed",
                      if (have_ci_coord) "bootstrap, cut-off re-selected each replicate" else "not computed",
                      "not computed",
                      if (have_cv) cv_ci_method_txt else "not computed",
                      if (have_cv) cv_ci_method_txt else "not computed",
                      "not computed"),
      stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    cutpoint_kind <- "prespecified"
    primary_threshold <- as.numeric(cutpoint_opt)
    if (is.na(primary_threshold)) stop("MS_INVALID_PARAMETER: --cutpoint must be numeric, 'youden', or 'closest.topleft'.", call. = FALSE)
    if (is.null(cutpoint_source)) stop("MS_MISSING_PARAMETER: --cutpoint-source is required when --cutpoint is numeric.", call. = FALSE)
    msg("[2/9] pre-specified cut-off %.4g (%s)", primary_threshold, cutpoint_source)
    row <- roc_counts_at(full_fit$roc, primary_threshold)
    acc <- accuracy_from_counts(row$tp, row$fn, row$fp, row$tn, conf_level, ci_method)
    lr <- simel_lr(row$tp, row$fn, row$fp, row$tn, conf_level)
  }
  qc_rows$da08 <- qc_da08(acc$tp, acc$fn, acc$fp, acc$tn)
  qc_rows$da09 <- qc_da09(acc$youden_j)
  qc_rows$da11 <- qc_da11(isTRUE(lr$has_zero_cell))
  qc_rows$da17 <- qc_da17(n_analysed, n_positive, n_negative)
  qc_rows$da18 <- qc_da18(acc$sens, acc$sens_lo, acc$sens_hi, acc$spec, acc$spec_lo, acc$spec_hi)
  qc_rows$da14_sens <- qc_da14(acc$sens, acc$sens_lo, acc$sens_hi, "Sensitivity")
  qc_rows$da14_spec <- qc_da14(acc$spec, acc$spec_lo, acc$spec_hi, "Specificity")

  # DA-08/DA-11 both promise a 0.5 continuity-corrected LR sensitivity
  # analysis "alongside" whenever a 2x2 cell is zero -- actually build and
  # write it here (simel_lr_cc() already existed in diagacc_core.R but was
  # never called from the driver), so those messages point at a real file.
  lr_cc_table <- NULL
  if (isTRUE(lr$has_zero_cell)) {
    lr_cc <- simel_lr_cc(acc$tp, acc$fn, acc$fp, acc$tn, conf_level)
    lr_cc_table <- data.frame(
      Quantity = c("Positive likelihood ratio", "Negative likelihood ratio", "Diagnostic odds ratio"),
      Estimate = c(.fmt_num(lr_cc$lr_pos), .fmt_num(lr_cc$lr_neg), .fmt_num(lr_cc$dor)),
      CI = c(sprintf("%s to %s", .fmt_num(lr_cc$lr_pos_lo), .fmt_num(lr_cc$lr_pos_hi)),
            sprintf("%s to %s", .fmt_num(lr_cc$lr_neg_lo), .fmt_num(lr_cc$lr_neg_hi)),
            sprintf("%s to %s", .fmt_num(lr_cc$dor_lo), .fmt_num(lr_cc$dor_hi))),
      stringsAsFactors = FALSE)
  }
} else {
  msg("[2/9] no --cutpoint given: ROC/AUC only, no primary 2x2 table")
  lr_cc_table <- NULL
}

# --------------------------------------------------------- indeterminate -----
# Whenever any indeterminate reference-standard result exists, a 3-scenario
# sensitivity table is ALWAYS produced (excluded / as-positive / as-negative),
# regardless of which --indeterminate policy the primary analysis used, so a
# reader can see all three side by side. The baseline scenario is always
# built from the exclude-everything complete-case set (cc_discovery/pass 1
# above) rather than from `acc` -- when --indeterminate positive/negative was
# used, `acc` already has the indeterminate rows folded into its counts, and
# reusing it here would silently double-count them.
indet_sens_table <- NULL
if (n_indet_total > 0) {
  qc_rows$da16 <- qc_da16(n_indet_total, indeterminate_policy, "tables/indeterminate_sensitivity.csv", substituted_class)
  if (!is.null(acc) && !is.na(primary_threshold)) {
    resp_excl <- factor(as.character(dat_discovery[[reference_col]]), levels = levels_vec)
    pred_excl <- as.numeric(dat_discovery[[score_col]])
    roc_excl <- build_roc(resp_excl, pred_excl, levels_vec, direction)
    row_excl <- roc_counts_at(roc_excl, primary_threshold)
    acc_excl <- accuracy_from_counts(row_excl$tp, row_excl$fn, row_excl$fp, row_excl$tn, conf_level, ci_method)

    dat_indet <- dat[is_indet_ref & !score_missing, , drop = FALSE]
    ind_pred <- as.numeric(dat_indet[[score_col]])
    pred_pos_ind <- if (direction == "<") ind_pred >= primary_threshold else ind_pred <= primary_threshold
    n_ind_pos_pred <- sum(pred_pos_ind, na.rm = TRUE); n_ind_neg_pred <- sum(!pred_pos_ind, na.rm = TRUE)
    acc_as_pos <- accuracy_from_counts(acc_excl$tp + n_ind_pos_pred, acc_excl$fn + n_ind_neg_pred, acc_excl$fp, acc_excl$tn, conf_level, ci_method)
    acc_as_neg <- accuracy_from_counts(acc_excl$tp, acc_excl$fn, acc_excl$fp + n_ind_pos_pred, acc_excl$tn + n_ind_neg_pred, conf_level, ci_method)
    indet_sens_table <- data.frame(
      Scenario = c("Indeterminate excluded (baseline)", "Indeterminate treated as target-condition positive", "Indeterminate treated as target-condition negative"),
      Sensitivity = c(sprintf("%.4f (%.4f-%.4f)", acc_excl$sens, acc_excl$sens_lo, acc_excl$sens_hi),
                      sprintf("%.4f (%.4f-%.4f)", acc_as_pos$sens, acc_as_pos$sens_lo, acc_as_pos$sens_hi),
                      sprintf("%.4f (%.4f-%.4f)", acc_as_neg$sens, acc_as_neg$sens_lo, acc_as_neg$sens_hi)),
      Specificity = c(sprintf("%.4f (%.4f-%.4f)", acc_excl$spec, acc_excl$spec_lo, acc_excl$spec_hi),
                      sprintf("%.4f (%.4f-%.4f)", acc_as_pos$spec, acc_as_pos$spec_lo, acc_as_pos$spec_hi),
                      sprintf("%.4f (%.4f-%.4f)", acc_as_neg$spec, acc_as_neg$spec_lo, acc_as_neg$spec_hi)),
      stringsAsFactors = FALSE)
  }
}

# ------------------------------------------------------------ multi-cutoff ---
cutpoints_grid <- csv_list(gv("cutpoints"), num = TRUE)
multicut_table <- NULL
if (!is.null(cutpoints_grid)) {
  # Merge the primary cut-off into the grid (dedupe + sort), the same way the
  # prevalence grid below merges the sample prevalence -- otherwise a primary
  # cut-off that is not itself one of --cutpoints is never marked Primary =
  # TRUE anywhere in this table (spec section 6 DA-R10).
  if (!is.na(primary_threshold)) cutpoints_grid <- sort(unique(c(cutpoints_grid, primary_threshold)))
  msg("[3/9] multi-cutoff table (%d thresholds)", length(cutpoints_grid))
  rows <- lapply(cutpoints_grid, function(cv) {
    row <- roc_counts_at(full_fit$roc, cv)
    a <- accuracy_from_counts(row$tp, row$fn, row$fp, row$tn, conf_level, ci_method)
    data.frame(Cutoff = cv, TP = row$tp, FN = row$fn, FP = row$fp, TN = row$tn,
              Sensitivity = a$sens, Sensitivity_lo = a$sens_lo, Sensitivity_hi = a$sens_hi,
              Specificity = a$spec, Specificity_lo = a$spec_lo, Specificity_hi = a$spec_hi,
              PPV = a$ppv, NPV = a$npv, J = a$youden_j,
              Primary = (!is.na(primary_threshold) && isTRUE(all.equal(cv, primary_threshold))),
              stringsAsFactors = FALSE)
  })
  multicut_table <- do.call(rbind, rows)
  ok_id3 <- all(multicut_table$TP + multicut_table$FN == n_positive)
  ok_id4 <- all(multicut_table$TN + multicut_table$FP == n_negative)
  if (!ok_id3 || !ok_id4) {
    stop("MS_INTERNAL_INCONSISTENCY: multi-cutoff table rows do not sum to n_positive/n_negative.", call. = FALSE)
  }
} else {
  msg("[3/9] --cutpoints not given: multi-cutoff table skipped")
}

# ------------------------------------------------------ prevalence grid ------
prevalence_grid <- csv_list(gv("prevalence_grid") %||% gv("prevalence-grid"), num = TRUE) %||% c(0.01, 0.05, 0.10, 0.25, 0.50)
sample_prevalence <- n_positive / n_analysed
pv_table <- NULL
if (!is.null(acc)) {
  msg("[4/9] predictive-value-by-prevalence projection")
  pv_table <- prevalence_projection_table(acc$sens, acc$spec, prevalence_grid, sample_prevalence)
  qc_rows$da20 <- qc_da20(sample_prevalence, prevalence_grid)
} else {
  msg("[4/9] no primary cut-off: predictive-value projection skipped")
}

# ---------------------------------------------------------- compare scores ---
compare_names <- opt_vec[["compare-score"]]
compare_labels_cli <- opt_vec[["compare-score-label"]]
comparisons <- list()
compare_fits <- list()
n_pauc <- 0
if (!is.null(compare_names)) {
  msg("[5/9] paired DeLong comparison(s): %s vs %s", score_col, paste(compare_names, collapse = ", "))
  for (i in seq_along(compare_names)) {
    cname <- compare_names[i]
    if (!cname %in% names(dat)) stop(sprintf("MS_MISSING_COLUMN: --compare-score column '%s' not found.", cname), call. = FALSE)
    # cc2 must apply the SAME --indeterminate policy as the primary cc (built
    # above), or a substitution policy makes the two index tests' complete-
    # case sets differ on exactly the indeterminate rows and the identity
    # check below fires a false MS_INVALID_PAIRED_SET / DA-15.
    cname_missing <- is.na(dat[[cname]])
    cc2 <- if (identical(indeterminate_policy, "exclude")) {
      !cname_missing & !ref_missing & !is_indet_ref
    } else {
      !cname_missing & !ref_missing
    }
    dat_cc2 <- dat[cc2, , drop = FALSE]
    resp2 <- factor(ref_effective[cc2], levels = levels_vec)
    pred2 <- as.numeric(dat_cc2[[cname]])
    n1 <- sum(cc); n2 <- sum(cc2)
    idx1 <- which(cc); idx2 <- which(cc2)
    if (!identical(sort(idx1), sort(idx2))) {
      n_diff <- length(union(setdiff(idx1, idx2), setdiff(idx2, idx1)))
      qc_rows[[paste0("da15_", i)]] <- qc_da15(n1, n2, n_diff)
      stop(sprintf("MS_INVALID_PAIRED_SET: paired comparison requested but %s and %s have different analysis samples (n = %d vs %d; %d participant(s) differ). A paired DeLong test is not valid here.",
                   score_col, cname, n1, n2, n_diff), call. = FALSE)
    }
    fit2 <- fit_full_roc(resp2, pred2, levels_vec, direction, conf_level = conf_level)
    compare_fits[[cname]] <- fit2
    cmp <- paired_delong(full_fit$roc, fit2$roc, conf_level = conf_level)
    comparisons[[cname]] <- cmp
    n_pauc <- n_pauc + 1
  }
  qc_rows$da22 <- qc_da22(length(comparisons), FALSE)
} else {
  msg("[5/9] --compare-score not given: paired comparison skipped")
}

# ------------------------------------------------------------- partial AUC ---
pauc_range <- csv_list(gv("pauc"), num = TRUE)
pauc_fit <- NULL
pauc_focus <- gv("pauc_focus") %||% gv("pauc-focus")
if (!is.null(pauc_range)) {
  if (is.null(pauc_focus)) stop("MS_MISSING_PARAMETER: --pauc-focus is required when --pauc is given.", call. = FALSE)
  msg("[6/9] partial AUC over %s %s", pauc_focus, paste(pauc_range, collapse = "-"))
  pauc_fit <- fit_partial_roc(response, predictor, levels_vec, direction, pauc_range, pauc_focus,
                              boot_n = boot_n, seed = seed, conf_level = conf_level)
  qc_rows$da19 <- qc_da19(pauc_focus, min(pauc_range), max(pauc_range), boot_n, seed)
  qc_rows$da14_pauc <- qc_da14(pauc_fit$auc, pauc_fit$ci_low, pauc_fit$ci_high, "partial AUC")
} else {
  msg("[6/9] --pauc not given: partial AUC skipped")
}

# ------------------------------------------------------------- participant flow --
flow <- participant_flow(
  n_input = n_input, n_excl_missing_index = n_excl_missing_index,
  n_excl_missing_reference = n_excl_missing_reference,
  n_excl_indeterminate_index = 0, n_excl_indeterminate_reference = n_excl_indeterminate_reference,
  n_excl_other = 0, n_analysed = n_analysed, n_positive = n_positive, n_negative = n_negative,
  tp = acc$tp %||% NA_integer_, fn = acc$fn %||% NA_integer_, tn = acc$tn %||% NA_integer_, fp = acc$fp %||% NA_integer_)
if (!is.null(acc)) qc_rows$da02 <- qc_da02(flow)

# ------------------------------------------------------------------- labels --
labels <- NULL
if (!is.null(gv("labels"))) labels <- read_labels_csv(gv("labels"))
score_label_cli <- gv("score_label") %||% gv("score-label")
compare_label_map <- if (!is.null(compare_names) && !is.null(compare_labels_cli)) {
  stats::setNames(compare_labels_cli[seq_along(compare_names)], compare_names)
} else NULL
labels_supplied <- !is.null(gv("labels")) || !is.null(score_label_cli) || !is.null(compare_label_map)
labels <- merge_labels(labels, if (!is.null(score_label_cli)) stats::setNames(score_label_cli, score_col) else NULL,
                       compare_label_map)

# DA-05 / MUST #16: check BEFORE any draft/ text is assembled -- not
# after -- that every key the draft will need a human-readable name for
# actually resolves. merge_labels() always returns a (possibly zero-length)
# named vector rather than NULL, so "labels supplied at all" is tracked
# separately in labels_supplied; the real gate is per-key resolvability.
required_label_keys <- unique(c(score_col, reference_col, positive_class, negative_class, unlist(compare_names)))
missing_label_keys <- required_label_keys[!vapply(required_label_keys, function(k) k %in% names(labels), logical(1))]
if (!labels_supplied || length(missing_label_keys)) {
  qc_rows$da05_missing <- qc_da05_missing_labels(if (labels_supplied) missing_label_keys else required_label_keys)
}

model_hash <- model_spec_hash(score_col, reference_col, positive_class, direction, cutpoint_opt %||% "none", seed, conf_level)

# ------------------------------------------------------------------ figures --
msg("[7/9] figures")
index_label_safe <- tryCatch(label_of(labels, score_col), error = function(e) score_col)
cutpoint_label_txt <- if (!is.null(cutpoint_kind)) sprintf("%s cut-off (%.4g %s)", cutpoint_kind, primary_threshold, unit) else NULL
g1 <- plot_roc_curve(full_fit$roc, index_label_safe, full_fit$auc, full_fit$ci_low, full_fit$ci_high,
                     conf_level = conf_level, cutpoint_sens = acc$sens %||% NA_real_, cutpoint_spec = acc$spec %||% NA_real_,
                     cutpoint_label = cutpoint_label_txt, boot_n = boot_n, seed = seed)
save_diagacc_plot(g1, file.path(outdir, "figures", "roc_curve"))

if (length(compare_fits)) {
  compare_curve_labels <- vapply(names(compare_fits), function(nm) {
    fit <- compare_fits[[nm]]
    lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
    sprintf("%s\nAUC %.2f [%.2f, %.2f]", lbl, fit$auc, fit$ci_low, fit$ci_high)
  }, character(1))
  primary_curve_label <- sprintf("%s\nAUC %.2f [%.2f, %.2f]", index_label_safe,
                                 full_fit$auc, full_fit$ci_low, full_fit$ci_high)
  curves <- c(stats::setNames(list(full_fit$roc), primary_curve_label),
             stats::setNames(lapply(compare_fits, function(f) f$roc), compare_curve_labels))
  p_labels <- vapply(names(comparisons), function(nm) {
    lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
    sprintf("Paired DeLong test: %s vs %s, %s", index_label_safe, lbl, fmt_p(comparisons[[nm]]$p_value))
  }, character(1))
  g2 <- plot_roc_comparison(curves, p_labels = p_labels)
  save_diagacc_plot(g2, file.path(outdir, "figures", "roc_comparison"))
}

neg_label_safe <- tryCatch(label_of(labels, negative_class), error = function(e) negative_class)
pos_label_safe <- tryCatch(label_of(labels, positive_class), error = function(e) positive_class)
group_display <- ifelse(as.character(response) == positive_class, pos_label_safe, neg_label_safe)
g3 <- plot_score_distribution(predictor, group_display, index_label_safe, neg_label_safe, pos_label_safe,
                              cutpoint = primary_threshold, cutpoint_label = cutpoint_label_txt)
save_diagacc_plot(g3, file.path(outdir, "figures", "score_distribution"))

if (!is.null(pauc_fit)) {
  g4 <- plot_pauc_region(pauc_fit$roc, pauc_range, pauc_focus, index_label_safe)
  save_diagacc_plot(g4, file.path(outdir, "figures", "pauc_region"))
}
target_condition_for_flow <- gv("target_condition") %||% gv("target-condition") %||%
  tryCatch(label_of(labels, positive_class), error = function(e) "the target condition")
if(length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied))
  target_condition_for_flow <- ms_content_label(reference_col)
g_flow <- plot_participant_flow(flow, target_condition_for_flow)
attr(g_flow,"content_variables") <- reference_col
save_diagacc_plot(g_flow, file.path(outdir, "figures", "participant_flow"))

# ---------------------------------------------------------------- QC report --
qc_report <- assemble_qc_report(qc_rows)
blocking <- qc_report[qc_report$severity == "H", , drop = FALSE]
blocking_after_override <- blocking[!(blocking$code == "DA-12" & allow_optimistic), , drop = FALSE]
draft_blocked_by_qc <- nrow(blocking_after_override) > 0

# ---------------------------------------------------------------- tables ----
msg("[8/9] tables")
contingency <- if (!is.null(acc)) data.frame(
  " " = c("Index test positive", "Index test negative", "Total"),
  Positive = c(acc$tp, acc$fn, acc$n_positive), Negative = c(acc$fp, acc$tn, acc$n_negative),
  Total = c(acc$n_test_pos, acc$n_test_neg, acc$n_analysed), check.names = FALSE, stringsAsFactors = FALSE) else NULL

primary_et <- if (!is.null(acc)) build_primary_effect_table(acc, lr, model_hash, conf_level,
                                                             sprintf("cut-off %.4g %s (%s)", primary_threshold, unit, cutpoint_kind)) else NULL
auc_et <- build_auc_effect_table(full_fit, index_label_safe, model_hash, conf_level, n_analysed)
if (length(compare_fits)) {
  for (nm in names(compare_fits)) {
    lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
    auc_et <- combine_effect_tables(auc_et, build_auc_effect_table(compare_fits[[nm]], lbl, model_hash, conf_level, n_analysed))
  }
}
if (!is.null(pauc_fit)) {
  auc_et <- combine_effect_tables(auc_et, build_pauc_effect_table(pauc_fit, index_label_safe, model_hash, conf_level, n_analysed))
}
cmp_et <- NULL
if (length(comparisons)) {
  for (nm in names(comparisons)) {
    lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
    row <- build_comparison_effect_table(comparisons[[nm]], index_label_safe, lbl, conf_level, n_analysed)
    cmp_et <- if (is.null(cmp_et)) row else combine_effect_tables(cmp_et, row)
  }
}

ms_flow_counts(n_input, n_analysed, "analysis_set", n_positive, "participants")
ms_flow_effects(primary_et, n_input, "participants in the reported diagnostic denominator")
ms_flow_effects(auc_et, n_input, "participants")
ms_flow_effects(cmp_et, n_input, "participants")
if (!is.null(contingency)) render_md_table(contingency, title = "Table 1. Cross tabulation",
  footnote = sprintf("Rows sum to n = %d.", acc$n_analysed), path = file.path(outdir, "tables", "contingency_2x2.md"))
if (!is.null(contingency)) utils::write.csv(contingency, file.path(outdir, "tables", "contingency_2x2.csv"), row.names = FALSE)
if (!is.null(primary_et)) {
  # accuracy_primary mixes effect_type "risk" (Se/Sp/PPV/NPV/accuracy) and
  # "other" (LR+/LR-/DOR/J), so format_effect_table_for_display()'s own
  # single-effect_type inference falls back to the literal "Estimate (95%
  # CI)" -- always 95%, regardless of --conf-level. Supply the true label
  # explicitly (render_md.R already accepts effect_label; no _shared change
  # needed) so a non-default --conf-level run's header matches its own data.
  primary_effect_label <- sprintf("Estimate (%d%% CI)", round(100 * conf_level))
  render_effect_table_md(primary_et, title = "Table 2. Diagnostic accuracy at the primary cut-off",
    style = "generic", effect_label = primary_effect_label, reader_facing = TRUE,
    display_names = c(estimate = primary_effect_label, p_value = NA_character_),
    path = file.path(outdir, "tables", "accuracy_primary.md"))
  utils::write.csv(primary_et, file.path(outdir, "tables", "accuracy_primary.csv"), row.names = FALSE)
}
if (!is.null(lr_cc_table)) {
  render_md_table(lr_cc_table, title = "Table 2b. Likelihood ratios with a 0.5 continuity correction (sensitivity analysis)",
    footnote = "0.5 was added to all four cells of the primary 2x2 table (tp, fn, fp, tn) before computing these likelihood ratios and the diagnostic odds ratio; the primary estimates in Table 2 are uncorrected (DA-08/DA-11).",
    path = file.path(outdir, "tables", "lr_continuity_corrected.md"))
  utils::write.csv(lr_cc_table, file.path(outdir, "tables", "lr_continuity_corrected.csv"), row.names = FALSE)
}
if (!is.null(multicut_table)) {
  # cutpoint_table.csv keeps full numeric precision for machine use; the .md
  # is routed through the same estimate-with-CI display convention every
  # other reader-facing table in this module uses (subgroup_accuracy.md,
  # spec section 6's own exemplar "0.829 (0.679-0.929)"), not a 15-column,
  # 7-decimal-place raw dump of internal field names (spec DA-R10).
  ci_pct_lbl <- sprintf("%d%% CI", round(100 * conf_level))
  cutoff_disp <- sprintf(if (nzchar(unit)) "%.4g %s" else "%.4g", multicut_table$Cutoff, unit)
  multicut_display <- data.frame(
    "Cut-off" = cutoff_disp, Primary = ifelse(multicut_table$Primary, "Yes", "No"),
    TP = multicut_table$TP, FN = multicut_table$FN, FP = multicut_table$FP, TN = multicut_table$TN,
    stringsAsFactors = FALSE, check.names = FALSE)
  multicut_display[[sprintf("Sensitivity (%s)", ci_pct_lbl)]] <- sprintf("%.3f (%.3f-%.3f)",
    multicut_table$Sensitivity, multicut_table$Sensitivity_lo, multicut_table$Sensitivity_hi)
  multicut_display[[sprintf("Specificity (%s)", ci_pct_lbl)]] <- sprintf("%.3f (%.3f-%.3f)",
    multicut_table$Specificity, multicut_table$Specificity_lo, multicut_table$Specificity_hi)
  multicut_display$PPV <- sprintf("%.3f", multicut_table$PPV)
  multicut_display$NPV <- sprintf("%.3f", multicut_table$NPV)
  multicut_display$J <- sprintf("%.3f", multicut_table$J)
  render_md_table(multicut_display, title = "Table 3. Multi-cutoff table",
    footnote = sprintf("Se/Sp intervals are %s, computed independently at each cut-off (not from internal validation). The primary cut-off used elsewhere in this report is marked Primary = Yes.", ci_method_label_txt),
    path = file.path(outdir, "tables", "cutpoint_table.md"))
  utils::write.csv(multicut_table, file.path(outdir, "tables", "cutpoint_table.csv"), row.names = FALSE)
}
if (!is.null(pv_table)) {
  # Same raw-dump problem as cutpoint_table.md: internal field name
  # `is_sample_prevalence` and 7-decimal proportions. pv_by_prevalence.csv
  # keeps the raw schema; the .md gets reader-facing headers/precision and
  # the Table 4 footnote states the Se/Sp held constant across the
  # projection, as the spec's table shell requires.
  pv_display <- data.frame(
    Prevalence = sprintf("%.1f%%", 100 * pv_table$prevalence),
    "Study prevalence" = ifelse(pv_table$is_sample_prevalence, "Yes", "No"),
    PPV = sprintf("%.3f", pv_table$ppv), NPV = sprintf("%.3f", pv_table$npv),
    stringsAsFactors = FALSE, check.names = FALSE)
  render_md_table(pv_display, title = "Table 4. Predictive values projected across prevalence",
    footnote = sprintf("Intervals are not given for projected values (assumed prevalence is a fixed input, not an estimated quantity). Sensitivity %.3f and specificity %.3f, as observed at the primary cut-off, are held constant across this projection.",
      acc$sens, acc$spec),
    path = file.path(outdir, "tables", "pv_by_prevalence.md"))
  utils::write.csv(pv_table, file.path(outdir, "tables", "pv_by_prevalence.csv"), row.names = FALSE)
}
auc_effect_label <- sprintf("AUC (%d%% CI)", round(100 * conf_level))
render_effect_table_md(auc_et, title = "Table 5. AUC summary", reader_facing = TRUE,
  effect_label = auc_effect_label, display_names = c(estimate = auc_effect_label, p_value = NA_character_),
  path = file.path(outdir, "tables", "auc_summary.md"))
utils::write.csv(auc_et, file.path(outdir, "tables", "auc_summary.csv"), row.names = FALSE)
if (!is.null(cmp_et)) {
  comparison_effect_label <- sprintf("AUC difference (%d%% CI)", round(100 * conf_level))
  render_effect_table_md(cmp_et, title = "Table 6. Paired AUC comparison", reader_facing = TRUE,
    effect_label = comparison_effect_label, display_names = c(estimate = comparison_effect_label),
    path = file.path(outdir, "tables", "auc_comparison.md"))
  utils::write.csv(cmp_et, file.path(outdir, "tables", "auc_comparison.csv"), row.names = FALSE)
}
if (!is.null(cutopt_table)) {
  render_md_table(cutopt_table, title = "Table 7. Cut-off optimism (apparent vs internally validated)",
    path = file.path(outdir, "tables", "cutpoint_optimism.md"))
  utils::write.csv(cutopt_table, file.path(outdir, "tables", "cutpoint_optimism.csv"), row.names = FALSE)
}
flow_table <- participant_flow_table(flow)
render_md_table(flow_table, title = "Table 8. Participant flow", path = file.path(outdir, "tables", "participant_flow.md"))
utils::write.csv(flow_table, file.path(outdir, "tables", "participant_flow.csv"), row.names = FALSE)
if (!is.null(indet_sens_table)) {
  render_md_table(indet_sens_table, title = "Indeterminate-result sensitivity analysis",
    path = file.path(outdir, "tables", "indeterminate_sensitivity.md"))
  utils::write.csv(indet_sens_table, file.path(outdir, "tables", "indeterminate_sensitivity.csv"), row.names = FALSE)
}

subgroup_vars <- opt_vec[["subgroup"]]
sg_table <- NULL
subgroup_skipped <- character(0)
if (!is.null(subgroup_vars) && !is.null(acc)) {
  sg_rows <- list()
  for (sv in subgroup_vars) {
    if (!sv %in% names(dat_cc)) {
      subgroup_skipped <- c(subgroup_skipped, sprintf("%s: column not found in the analysis data", sv))
      next
    }
    for (lev in unique(as.character(dat_cc[[sv]]))) {
      sel <- as.character(dat_cc[[sv]]) == lev
      if (sum(sel) < 5) {
        subgroup_skipped <- c(subgroup_skipped, sprintf("%s = %s: n = %d (fewer than 5 analysed rows)", sv, lev, sum(sel)))
        next
      }
      rr <- tryCatch(build_roc(response[sel], predictor[sel], levels_vec, direction), error = function(e) NULL)
      if (is.null(rr)) {
        subgroup_skipped <- c(subgroup_skipped, sprintf("%s = %s: only one reference-standard class present in this level", sv, lev))
        next
      }
      row <- tryCatch(roc_counts_at(rr, primary_threshold), error = function(e) NULL)
      if (is.null(row)) {
        subgroup_skipped <- c(subgroup_skipped, sprintf("%s = %s: the primary cut-off could not be evaluated in this level", sv, lev))
        next
      }
      a <- accuracy_from_counts(row$tp, row$fn, row$fp, row$tn, conf_level, ci_method)
      sg_rows[[length(sg_rows) + 1]] <- data.frame(Subgroup = sv, Level = lev, N = sum(sel),
        Sensitivity = sprintf("%.3f (%.3f-%.3f)", a$sens, a$sens_lo, a$sens_hi),
        Specificity = sprintf("%.3f (%.3f-%.3f)", a$spec, a$spec_lo, a$spec_hi), stringsAsFactors = FALSE)
    }
  }
  if (length(sg_rows)) {
    sg_table <- do.call(rbind, sg_rows)
    render_md_table(sg_table, title = "Table 9. Subgroup accuracy", path = file.path(outdir, "tables", "subgroup_accuracy.md"))
    utils::write.csv(sg_table, file.path(outdir, "tables", "subgroup_accuracy.csv"), row.names = FALSE)
  }
  # A requested --subgroup analysis can vanish entirely (every level skipped
  # for being too small / single-class / not found) with no table written and
  # no QC disclosure -- DA-23 makes that silent gap visible.
  if (length(subgroup_skipped)) qc_rows$da23 <- qc_da23_subgroup_skipped(subgroup_skipped)
}

# ------------------------------------------------------------------ draft ---
# draft_ok depends only on the QC blocking gate now: DA-05 (missing/
# unresolvable --labels) is itself a high-severity QC row folded into
# draft_blocked_by_qc above, computed BEFORE any draft text is written (see
# the required_label_keys check next to the labels merge) -- so there is no
# separate is.null(labels) shortcut here that could disagree with it.
draft_ok <- !draft_blocked_by_qc
if (draft_blocked_by_qc) msg("[9/9] draft/ skipped: high-severity QC finding(s) unresolved: %s",
                              paste(blocking_after_override$code, collapse = ", "))

register_diagacc_templates()
# Default target_condition to the POSITIVE CLASS's own label (the condition
# being detected, e.g. "poor outcome (GOS 1-3)"), not the reference-standard
# column's label (the assessment/procedure, e.g. "6-month neurological
# outcome") -- using the column label here produced the redundant sentence
# "...against 6-month neurological outcome as the reference standard for
# 6-month neurological outcome." during manual verification.
target_condition <- gv("target_condition") %||% gv("target-condition") %||%
  tryCatch(label_of(labels, positive_class), error = function(e) "[TO BE SPECIFIED BY AUTHORS: target condition]")
study_design <- gv("study_design") %||% gv("study-design") %||% "[TO BE SPECIFIED BY AUTHORS: prospective or retrospective]"
cutpoint_rationale <- gv("cutpoint_rationale") %||% gv("cutpoint-rationale") %||% "[TO BE SPECIFIED BY AUTHORS: rationale for this cut-off]"
reference_label_safe <- tryCatch(label_of(labels, reference_col), error = function(e) reference_col)

if (draft_ok) {
  msg("[9/9] draft/, STARD checklist, QC report")
  methods_lines <- c(da_fill("da.methods.design", list(index_test = index_label_safe, reference_standard = reference_label_safe,
                                                     target_condition = target_condition, prospective_or_retrospective = study_design)))
  if (!is.null(cutpoint_kind)) {
    if (cutpoint_kind == "prespecified") {
      methods_lines <- c(methods_lines, da_fill("da.methods.cutpoint_prespecified",
        list(cutpoint = sprintf("%.4g", primary_threshold), unit = unit, cutpoint_rationale = cutpoint_rationale)))
    } else {
      # cv_method_label ("leave-one-out" / "bootstrap (0.632+-style pooled
      # out-of-bag)") is the human-readable form; `internal_validation` is
      # the raw CLI enum ("loo"/"bootstrap") and must never reach reader-
      # facing prose (it did until this fix, disagreeing with the Results
      # sentence built from cv_method_label a few lines below in this file).
      methods_lines <- c(methods_lines, da_fill("da.methods.cutpoint_datadriven",
        list(cutpoint = sprintf("%.4g", primary_threshold), unit = unit,
            internal_validation_method = cv_method_label)))
    }
  }
  methods_lines <- c(methods_lines, da_fill("da.methods.analysis", list(conf_pct = sprintf("%.0f", 100 * conf_level),
    ci_adj = ci_method_adj)))   # D16: wording follows --ci-method
  for (nm in names(comparisons)) {
    lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
    methods_lines <- c(methods_lines, da_fill("da.methods.comparison", list(test_a = index_label_safe, test_b = lbl)))
  }
  if (!is.null(pauc_fit)) {
    methods_lines <- c(methods_lines, da_fill("da.methods.pauc", list(focus = pauc_focus, pauc_lo = sprintf("%.2f", min(pauc_range)),
      pauc_hi = sprintf("%.2f", max(pauc_range)), boot_n = boot_n)))
  }
  if (!is.null(pv_table)) {
    methods_lines <- c(methods_lines, da_fill("da.methods.predictive_values",
      list(prevalence_list = sprintf("%.0f%%", 100 * prevalence_grid))))
  }
  methods_lines <- c(methods_lines, da_fill("da.methods.software", list(software_statement =
    software_statement(c("pROC", "ggplot2"), alpha = 1 - conf_level))))
  writeLines(enc2utf8(c("# Methods", "", methods_lines)), file.path(outdir, "draft", "methods.md"), useBytes = TRUE)

  # n_excluded/exclusion_reasons are built from the SAME flow object that
  # tables/participant_flow.md renders (participant_flow(), qc/consistency.md
  # already checks its 4 internal identities) -- not recomputed by hand here,
  # which previously produced a prose sentence that both contradicted the
  # table in the same outdir and failed its own arithmetic under the
  # --indeterminate positive/negative substitution policies.
  flow_reason_buckets <- c(
    "missing index test" = flow$n_excl_missing_index,
    "missing reference standard" = flow$n_excl_missing_reference,
    "index test indeterminate" = flow$n_excl_indeterminate_index,
    "reference standard indeterminate" = flow$n_excl_indeterminate_reference,
    "other" = flow$n_excl_other)
  flow_reason_buckets <- flow_reason_buckets[flow_reason_buckets > 0]
  exclusion_reasons_txt <- if (length(flow_reason_buckets)) {
    paste(sprintf("%d %s", flow_reason_buckets, names(flow_reason_buckets)), collapse = ", ")
  } else "none"
  results_lines <- c(da_fill("da.results.flow", list(
    n_input = flow$n_input, n_excluded = flow$n_input - flow$n_analysed,
    exclusion_reasons = exclusion_reasons_txt,
    n_analysed = n_analysed, n_positive = n_positive, n_negative = n_negative,
    target_condition = target_condition, prevalence_pct = .fmt_pct(sample_prevalence))))
  if (!is.null(acc)) {
    # When either CI bound is unavailable (NA -- a zero cell, e.g. LR- has no
    # CI when tn=fn=0, or NPV itself is undefined when n_test_neg=0), the old
    # "{{conf_pct}}% CI {{x_lo}} to {{x_hi}}" template rendered the broken
    # "95% CI not estimable to not estimable" (two independent "not
    # estimable" strings glued onto a "to"). Build one collapsed phrase
    # instead, for every CI-bearing sentence in this section, so the whole
    # parenthetical reads as a single, correct statement either way.
    conf_pct_txt <- sprintf("%.0f", 100 * conf_level)
    .ci_phrase <- function(lo, hi, fmt_fn = .fmt_num) {
      if (is.na(lo) || is.na(hi)) sprintf("%s%% CI not estimable", conf_pct_txt)
      else sprintf("%s%% CI %s to %s", conf_pct_txt, fmt_fn(lo), fmt_fn(hi))
    }
    results_lines <- c(results_lines, da_fill("da.results.primary", list(
      cutpoint = sprintf("%.4g", primary_threshold), unit = unit, index_test = index_label_safe,
      sens_pct = .fmt_pct(acc$sens), tp = acc$tp, n_positive = acc$n_positive, conf_pct = sprintf("%.0f", 100 * conf_level),
      sens_lo = .fmt_pct(acc$sens_lo), sens_hi = .fmt_pct(acc$sens_hi),
      spec_pct = .fmt_pct(acc$spec), tn = acc$tn, n_negative = acc$n_negative,
      spec_lo = .fmt_pct(acc$spec_lo), spec_hi = .fmt_pct(acc$spec_hi))))
    results_lines <- c(results_lines, da_fill("da.results.predictive", list(
      prevalence_pct = .fmt_pct(sample_prevalence), ppv_pct = .fmt_pct(acc$ppv),
      ppv_ci_phrase = .ci_phrase(acc$ppv_lo, acc$ppv_hi, function(v) .fmt_pct(v)),
      npv_pct = .fmt_pct(acc$npv), npv_ci_phrase = .ci_phrase(acc$npv_lo, acc$npv_hi, function(v) .fmt_pct(v)))))
    results_lines <- c(results_lines, da_fill("da.results.likelihood_ratios", list(
      lrp = .fmt_num(lr$lr_pos), lrp_ci_phrase = .ci_phrase(lr$lr_pos_lo, lr$lr_pos_hi),
      lrn = .fmt_num(lr$lr_neg), lrn_ci_phrase = .ci_phrase(lr$lr_neg_lo, lr$lr_neg_hi))))
  }
  results_lines <- c(results_lines, da_fill("da.results.auc", list(index_test = index_label_safe,
    auc = .fmt_num(full_fit$auc), conf_pct = sprintf("%.0f", 100 * conf_level),
    auc_lo = .fmt_num(full_fit$ci_low), auc_hi = .fmt_num(full_fit$ci_high)),
    sources = list(auc = ms_src("roc", index_label_safe, field = "estimate",
                                table = "tables/auc_summary.csv"),
                   auc_lo = ms_src("roc", index_label_safe, field = "ci_low",
                                   table = "tables/auc_summary.csv"),
                   auc_hi = ms_src("roc", index_label_safe, field = "ci_high",
                                   table = "tables/auc_summary.csv"))))
  for (nm in names(comparisons)) {
    lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
    cmp <- comparisons[[nm]]
    sig_word <- if (cmp$p_value < 0.05) "statistically significant" else "not statistically significant"
    results_lines <- c(results_lines, da_fill("da.results.comparison", list(
      auc_a = .fmt_num(cmp$auc_a), test_a = index_label_safe, auc_b = .fmt_num(cmp$auc_b), test_b = lbl,
      auc_diff = .fmt_est_ci(cmp$auc_diff, cmp$ci_low, cmp$ci_high), significance_word = sig_word, p = cmp$p_value)))
  }
  if (!is.null(pauc_fit)) {
    # --pauc computes the partial AUC (fed into DA-14/DA-19's QC rows and a
    # Methods sentence) but, before this fix, the number itself never reached
    # any reader-facing artefact -- no auc_summary row, no results.json field,
    # no Results sentence, despite a figure (pauc_region.png) being written.
    results_lines <- c(results_lines, da_fill("da.results.pauc", list(
      focus = pauc_focus, pauc_lo = sprintf("%.2f", min(pauc_range)), pauc_hi = sprintf("%.2f", max(pauc_range)),
      pauc = .fmt_est_ci(pauc_fit$auc, pauc_fit$ci_low, pauc_fit$ci_high), conf_pct = sprintf("%.0f", 100 * conf_level),
      boot_n = boot_n)))
  }
  if (!is.null(cutopt_table) && !is.null(ci_coord)) {
    results_lines <- c(results_lines, da_fill("da.results.cutpoint_optimism", list(
      cutpoint = sprintf("%.4g", primary_threshold), unit = unit, conf_pct = sprintf("%.0f", 100 * conf_level),
      cut_lo = sprintf("%.4g", ci_coord$threshold_lo), cut_hi = sprintf("%.4g", ci_coord$threshold_hi),
      sens_app_pct = .fmt_pct(acc$sens), spec_app_pct = .fmt_pct(acc$spec),
      internal_validation_method = cv_method_label,
      sens_cv_pct = if (have_cv) .fmt_pct(cv_acc$sens) else "not estimable",
      spec_cv_pct = if (have_cv) .fmt_pct(cv_acc$spec) else "not estimable",
      j_app = sprintf("%.4f", acc$youden_j), j_cv = if (have_cv) sprintf("%.4f", cv_acc$youden_j) else "not estimable")))
    results_lines <- c(results_lines, "", da_fill("da.caveat.datadriven_cutpoint"))
  }
  if (!is.null(multicut_table)) {
    results_lines <- c(results_lines, da_fill("da.results.multiple_cutpoints", list(
      k = nrow(multicut_table), table_ref = "Table 3", sens_min_pct = .fmt_pct(min(multicut_table$Sensitivity)),
      sens_max_pct = .fmt_pct(max(multicut_table$Sensitivity)), spec_min_pct = .fmt_pct(min(multicut_table$Specificity)),
      spec_max_pct = .fmt_pct(max(multicut_table$Specificity)))))
  }
  if (!is.null(pv_table)) results_lines <- c(results_lines, "", da_fill("da.caveat.predictive_values"))
  results_lines <- c(results_lines, "", da_fill("da.caveat.fixed_reader"))
  # Multiplicity is a >1-comparison concern; a single AUC comparison has
  # nothing to adjust for, so the caveat previously fired (>= 1) even on a
  # run with exactly one comparison, where it does not apply.
  if (length(comparisons) >= 2) results_lines <- c(results_lines, "", da_fill("da.caveat.multiplicity"))
  writeLines(enc2utf8(c("# Results", "", results_lines)), file.path(outdir, "draft", "results.md"), useBytes = TRUE)

  # da.legend.roc / da.legend.distribution (verbatim templates) both always
  # describe a marked cut-off point/line -- correct only when a primary
  # cut-off was actually requested. plot_roc_curve()/plot_score_distribution()
  # only draw that marker when cutpoint_kind is non-NULL (see diagacc_plot.R),
  # so using the verbatim template unconditionally would describe a marked
  # point the figure does not contain whenever --cutpoint was omitted (an
  # AUC/ROC-only run). Falls back to a short, honestly different sentence for
  # that case rather than filling {{cutpoint}} with a fabricated "NA" value.
  fig1_legend <- if (!is.null(cutpoint_kind)) {
    da_fill("da.legend.roc", list(index_test = index_label_safe, target_condition = target_condition,
      n_analysed = n_analysed, n_positive = n_positive, conf_pct = sprintf("%.0f", 100 * conf_level), boot_n = boot_n,
      cutpoint_kind = cutpoint_kind, cutpoint = sprintf("%.4g", primary_threshold), unit = unit,
      auc = .fmt_est_ci(full_fit$auc, full_fit$ci_low, full_fit$ci_high)))
  } else {
    sprintf(paste0("Receiver operating characteristic curve for %s in the detection of %s (%d participants, ",
                   "%d with the target condition). The shaded band is the %s%% confidence region for sensitivity, ",
                   "obtained from %d stratified bootstrap replicates. No cut-off was specified for this run; no ",
                   "point is marked on the curve. AUC %s, DeLong %s%% confidence interval."),
            index_label_safe, target_condition, n_analysed, n_positive, sprintf("%.0f", 100 * conf_level), boot_n,
            .fmt_est_ci(full_fit$auc, full_fit$ci_low, full_fit$ci_high), sprintf("%.0f", 100 * conf_level))
  }
  # Figure numbers are assigned sequentially over the figures actually
  # written this run, not the fixed literals 1/2/3 -- an AUC-only run with
  # --pauc but no --compare-score used to emit "## Figure 1" then "## Figure
  # 3" with nothing for the pAUC figure that pauc_region.png actually is.
  fig_n <- 1L
  legend_lines <- c(sprintf("## Figure %d", fig_n), "", fig1_legend)
  fig_n <- fig_n + 1L
  if (length(comparisons)) {
    legend_lines <- c(legend_lines, "", sprintf("## Figure %d", fig_n), "")
    fig_n <- fig_n + 1L
    for (nm in names(comparisons)) {
      lbl <- tryCatch(label_of(labels, nm), error = function(e) nm)
      legend_lines <- c(legend_lines, da_fill("da.legend.comparison", list(test_a = index_label_safe, test_b = lbl,
        n_analysed = n_analysed, p = comparisons[[nm]]$p_value)))
    }
  }
  fig3_legend <- if (!is.null(cutpoint_kind)) {
    da_fill("da.legend.distribution", list(index_test = index_label_safe, target_condition = target_condition,
      cutpoint_kind = cutpoint_kind, cutpoint = sprintf("%.4g", primary_threshold), unit = unit))
  } else {
    sprintf("Distribution of %s in participants with and without %s. No cut-off was specified for this run; no vertical line is marked.",
           index_label_safe, target_condition)
  }
  legend_lines <- c(legend_lines, "", sprintf("## Figure %d", fig_n), "", fig3_legend)
  fig_n <- fig_n + 1L
  if (!is.null(pauc_fit)) {
    pauc_legend <- da_fill("da.legend.pauc", list(index_test = index_label_safe, focus = pauc_focus,
      pauc_lo = sprintf("%.2f", min(pauc_range)), pauc_hi = sprintf("%.2f", max(pauc_range)),
      pauc = .fmt_est_ci(pauc_fit$auc, pauc_fit$ci_low, pauc_fit$ci_high)))
    legend_lines <- c(legend_lines, "", sprintf("## Figure %d", fig_n), "", pauc_legend)
    fig_n <- fig_n + 1L
  }
  flow_legend <- sprintf("Participant flow diagram. Of %d participants assessed, %d were excluded and %d were analysed; the analysed set included %d participants with and %d without %s. Table 8 provides the auditable stage-by-stage counts.",
    flow$n_input, flow$n_input - flow$n_analysed, flow$n_analysed, flow$n_positive, flow$n_negative, target_condition)
  legend_lines <- c(legend_lines, "", sprintf("## Figure %d", fig_n), "", flow_legend)
  fig_n <- fig_n + 1L
  writeLines(enc2utf8(legend_lines), file.path(outdir, "draft", "figure_legends.md"), useBytes = TRUE)

  filled_stard <- list(
    "12a" = if (!is.null(cutpoint_kind)) sprintf("The index test was considered positive at %s. Cut-off %.4g %s, source: %s.",
      if (cutpoint_kind == "prespecified") "a pre-specified cut-off" else "a data-driven (exploratory) cut-off",
      primary_threshold, unit, cutpoint_kind) else "[TO BE COMPLETED BY AUTHORS: Definition of and rationale for test positivity cut-offs, distinguishing pre-specified from exploratory]",
    "14" = sprintf("Sensitivity/specificity/PPV/NPV/accuracy: %s confidence intervals. Likelihood ratios: log-normal (Simel 1991) confidence intervals. AUC: DeLong method.", ci_method_adj),   # D16
    "15" = if (n_indet_total <= 0) sprintf("No indeterminate reference-standard results were present (0 of %d records).", n_input)
      else if (identical(indeterminate_policy, "exclude"))
        sprintf("%d indeterminate reference-standard result(s) were excluded from the primary analysis; both substitutions (treated as positive / treated as negative) are reported as a sensitivity analysis in tables/indeterminate_sensitivity.{csv,md}.", n_indet_total)
      else
        sprintf("%d indeterminate reference-standard result(s) were treated as target-condition '%s' in the primary analysis (--indeterminate %s); the excluded-baseline and opposite-substitution scenarios are reported as a sensitivity analysis in tables/indeterminate_sensitivity.{csv,md}.",
                n_indet_total, substituted_class, indeterminate_policy),
    "16" = sprintf("Complete-case analysis: %d of %d records excluded for missing index test or reference standard data (indeterminate results are handled separately, see item 15).", n_true_miss, n_input),
    "17" = if (!is.null(cutopt_table) || !is.null(sg_table)) paste0("See cutpoint_optimism and/or subgroup_accuracy tables.",
        if (!is.null(cutopt_table) && isTRUE(have_cv)) sprintf(" Internal validation of the data-driven cut-off: %s.", cv_method_label) else "")   # D9
      else if (!is.null(subgroup_vars)) "A subgroup accuracy analysis was requested but produced no table (every level was skipped -- see DA-23 in qc/warnings.md for the level(s) and reasons)."
      else "No variability analyses were run in this configuration.",
    "19" = "See figures/participant_flow.{png,pdf} and tables/participant_flow.{csv,md}.",
    "23" = "See tables/contingency_2x2.{csv,md}.",
    "24" = "See tables/accuracy_primary.{csv,md} and tables/auc_summary.{csv,md}, all with confidence intervals."
  )
  stard_tab <- stard_checklist_table(filled_stard)
  render_md_table(stard_tab, title = "STARD 2015 checklist (PMID 26511519, BMJ Table 1, transcribed verbatim)",
    path = file.path(outdir, "draft", "stard_checklist.md"))

  draft_text_all <- paste(c(methods_lines, results_lines, legend_lines), collapse = " ")
  raw_names_to_scan <- c(score_col, reference_col, unlist(compare_names))
  compare_labels_used <- vapply(names(compare_fits), function(nm) tryCatch(label_of(labels, nm), error = function(e) ""), character(1))
  used_label_texts <- c(index_label_safe, reference_label_safe, target_condition, pos_label_safe, neg_label_safe, compare_labels_used)
  qc_rows$da05_scan <- qc_da05_scan_draft(draft_text_all, raw_names_to_scan, used_label_texts)
  qc_report <- assemble_qc_report(qc_rows)
}

writeLines(enc2utf8(render_qc_md(qc_report)), file.path(outdir, "qc", "warnings.md"), useBytes = TRUE)

# qc/consistency.md previously only PRINTED full_fit$auc's own value next to
# a claim that three artefacts "derive from" it, without reading any of the
# three back -- 2 of its 4 lines could never fail, no matter what the
# rendered files actually said (MUST #18 requires an actual comparison). This
# now re-reads the rendered tables.csv/draft text and compares both sides
# with a tolerance, printing both sides so a real divergence is visible here.
.cchk <- function(label, lhs, rhs, ok, tol_note = "") {
  status <- if (isTRUE(ok)) "OK" else if (is.na(ok)) "SKIPPED (artefact not produced this run)" else "MISMATCH"
  sprintf("- **%s**: %s -- lhs = %s, rhs = %s%s", label, status, lhs, rhs, tol_note)
}

auc_check <- {
  auc_csv_path <- file.path(outdir, "tables", "auc_summary.csv")
  if (file.exists(auc_csv_path)) {
    auc_csv <- utils::read.csv(auc_csv_path, stringsAsFactors = FALSE)
    row <- auc_csv[auc_csv$analysis_id == "roc" & auc_csv$term == index_label_safe, , drop = FALSE]
    if (nrow(row) == 1) {
      ok <- abs(row$estimate[1] - full_fit$auc) < 1e-6
      .cchk("AUC: full_fit$auc vs tables/auc_summary.csv", sprintf("%.10f", full_fit$auc), sprintf("%.10f", row$estimate[1]), ok)
    } else .cchk("AUC: full_fit$auc vs tables/auc_summary.csv", sprintf("%.10f", full_fit$auc), "row not found", NA)
  } else .cchk("AUC: full_fit$auc vs tables/auc_summary.csv", sprintf("%.10f", full_fit$auc), "file not written", NA)
}
auc_results_check <- {
  results_path <- file.path(outdir, "draft", "results.md")
  if (file.exists(results_path)) {
    results_txt <- paste(readLines(results_path, warn = FALSE), collapse = " ")
    expected <- .fmt_num(full_fit$auc, 2)
    ok <- grepl(expected, results_txt, fixed = TRUE)
    .cchk("AUC: full_fit$auc vs draft/results.md text", sprintf("%.10f (formatted %s)", full_fit$auc, expected),
          if (ok) sprintf("'%s' found in results.md", expected) else "not found in results.md", ok)
  } else .cchk("AUC: full_fit$auc vs draft/results.md text", sprintf("%.10f", full_fit$auc), "draft/ not generated this run", NA)
}
j_primary_check <- {
  if (!is.null(primary_et)) {
    prim_csv <- utils::read.csv(file.path(outdir, "tables", "accuracy_primary.csv"), stringsAsFactors = FALSE)
    row <- prim_csv[prim_csv$term == "Youden index J", , drop = FALSE]
    if (nrow(row) == 1) {
      ok <- abs(row$estimate[1] - acc$youden_j) < 1e-9
      .cchk("Youden J: acc$youden_j vs tables/accuracy_primary.csv", sprintf("%.10f", acc$youden_j), sprintf("%.10f", row$estimate[1]), ok)
    } else .cchk("Youden J: acc$youden_j vs tables/accuracy_primary.csv", sprintf("%.10f", acc$youden_j), "row not found", NA)
  } else .cchk("Youden J: acc$youden_j vs tables/accuracy_primary.csv", "n/a", "no primary cut-off this run", NA)
}
j_cutpoint_table_check <- {
  if (!is.null(multicut_table)) {
    ct_csv <- utils::read.csv(file.path(outdir, "tables", "cutpoint_table.csv"), stringsAsFactors = FALSE)
    row <- ct_csv[as.character(ct_csv$Primary) == "TRUE", , drop = FALSE]
    if (nrow(row) >= 1) {
      ok <- abs(row$J[1] - acc$youden_j) < 1e-9
      .cchk("Youden J: acc$youden_j vs tables/cutpoint_table.csv (Primary row)", sprintf("%.10f", acc$youden_j), sprintf("%.10f", row$J[1]), ok)
    } else .cchk("Youden J: acc$youden_j vs tables/cutpoint_table.csv (Primary row)", sprintf("%.10f", acc$youden_j), "no Primary=TRUE row found", NA)
  } else .cchk("Youden J: acc$youden_j vs tables/cutpoint_table.csv (Primary row)", "n/a", "no --cutpoints grid this run", NA)
}

consistency_lines <- c("# Consistency checks", "",
  "Each line below re-reads the rendered artefact and compares its value against the in-memory number that produced it (not merely restating the in-memory number).", "",
  sprintf("- effect_table validation: %s", if (!is.null(primary_et)) {
    v <- validate_effect_table(primary_et); if (v$ok) "ok, 0 errors" else paste("FAILED:", paste(v$errors, collapse = "; "))
  } else "no primary_et (no --cutpoint given)"),
  auc_check, auc_results_check, j_primary_check, j_cutpoint_table_check,
  sprintf("- Participant-flow identities: %s", if (isTRUE(flow$ok)) "all 4 balance" else "FAILED"))
writeLines(enc2utf8(consistency_lines), file.path(outdir, "qc", "consistency.md"), useBytes = TRUE)

# ------------------------------------------------------------- results.json --
results_json <- list(
  score = score_col, reference = reference_col, positive_class = positive_class, negative_class = negative_class,
  direction = direction_word, n_input = n_input, n_analysed = n_analysed, n_positive = n_positive, n_negative = n_negative,
  n_indeterminate = n_indet_total, indeterminate_policy = indeterminate_policy, sample_prevalence = sample_prevalence,
  auc = full_fit$auc, auc_ci_low = full_fit$ci_low, auc_ci_high = full_fit$ci_high,
  pauc = if (!is.null(pauc_fit)) list(estimate = pauc_fit$auc, ci_low = pauc_fit$ci_low, ci_high = pauc_fit$ci_high,
    focus = pauc_fit$focus, range_lo = min(pauc_fit$range), range_hi = max(pauc_fit$range),
    boot_n = pauc_fit$boot_n) else NULL,
  cutpoint_kind = cutpoint_kind, cutpoint = primary_threshold, cutpoint_source = cutpoint_source,
  accuracy = acc, likelihood_ratios = lr,
  likelihood_ratios_continuity_corrected = if (!is.null(lr_cc_table)) lr_cc_table else NULL,
  seed = seed, conf_level = conf_level, ci_method = ci_method,
  model_spec_hash = model_hash, qc_summary = list(n_high = sum(qc_report$severity == "H"),
    n_medium = sum(qc_report$severity == "M"), n_info = sum(qc_report$severity == "I")))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 8, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, "results.json"))
} else {
  utils::capture.output(str(results_json), file = file.path(outdir, "results.txt"))
}

overrides <- list()
da12_present <- "DA-12" %in% qc_report$code
if (allow_optimistic && da12_present) overrides[["allow-optimistic-cutpoint"]] <- "TRUE (DA-12 fired and was overridden to allow draft/ generation)"
if (allow_optimistic && !da12_present) overrides[["allow-optimistic-cutpoint"]] <- "TRUE (flag was set but DA-12 never fired -- no override was actually needed)"
write_provenance(outdir, list(score = score_col, reference = reference_col, positive_class = positive_class,
  direction = direction_word, cutpoint = cutpoint_opt %||% "none", cutpoint_source = cutpoint_source %||% "none",
  ci_method = ci_method, conf_level = conf_level, boot_n = boot_n, seed = seed,
  internal_validation = internal_validation, model_spec_hash = model_hash), overrides)

stray <- setdiff(list.files("."), character(0))
stray <- stray[stray %in% c("Rplots.pdf")]
qc_final_rows <- qc_rows
qc_final_rows$da21 <- qc_da21(stray)
if (!is.null(qc_final_rows$da21)) {
  qc_report <- assemble_qc_report(qc_final_rows)
  writeLines(enc2utf8(render_qc_md(qc_report)), file.path(outdir, "qc", "warnings.md"), useBytes = TRUE)
}

msg("")
msg("Done. Wrote outputs to %s", normalizePath(outdir))
msg("QC: %d high, %d medium, %d info. %s", sum(qc_report$severity == "H"), sum(qc_report$severity == "M"),
    sum(qc_report$severity == "I"), if (draft_ok) "draft/ generated." else "draft/ NOT generated (see above).")

ms_content_finish()
