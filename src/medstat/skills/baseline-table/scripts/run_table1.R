#!/usr/bin/env Rscript
# run_table1.R -- one-command Table 1 (baseline characteristics table) generator.
#
# Wraps gtsummary + tableone (see baseline_table.R's header for why this suite
# does not hand-roll SMD/chi-square/Fisher routing) with the routing decisions
# and NHANES-style survey conventions documented in
# research/phase2/P0-baseline-table.md.
#
# Usage:
#   Rscript run_table1.R --data cohort.csv --strata group_var \
#     --vars age,sex,bmi,bili,stage --factor-vars sex,stage --smd \
#     --outdir out/
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- file.path(here, "..", "..", "_shared", "scripts")
  source(file.path(shared, "var_typing.R"))
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "render_docx.R"))
  source(file.path(here, "baseline_table.R"))
  source(file.path(here, "baseline_qc.R"))
  source(file.path(here, "baseline_trend.R"))
  source(file.path(here, "baseline_paired.R"))
}))

# ------------------------------------------------------------ arg parsing ----
# Hand-rolled, same convention as rcs-analysis/scripts/run_rcs.R: no optparse
# dependency, so a missing package never breaks the CLI boundary itself.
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

USAGE <- "
Table 1 / baseline characteristics table (medstat / baseline-table skill)

Required
  --data PATH             CSV (or .rds) with one row per participant

Variables
  --strata NAME           grouping column; omit for a single-column (Overall) table
  --vars a,b,c            analysis variables (Table 1 rows); default: every column
                          except --strata/--weights/--svy-strata/--svy-psu/--cycle-var
  --factor-vars a,b       force these columns to categorical/binary even if numeric-coded
                          (classify_variable() never guesses this from unique-value count)
  --exact-vars a,b        force Fisher's exact test for these columns regardless of
                          the expected-cell-count check (mirrors tableone's exact=)
  --labels 'a=Label a;b=Label b'   reader-facing row labels (and the --strata column's
                          label in the title/Methods); a raw column name never appears
                          in the rendered table for a variable listed here
  --labels-file PATH      alternative to --labels: a CSV with columns variable,label
  --level-labels 'sex:m=Male,f=Female;stage:1=I,2=II'   reader-facing level labels --
                          semicolon-separated per variable, colon before the level map,
                          comma-separated raw=Label pairs within it. Also retypes that
                          column categorical/binary even without --factor-vars (see
                          SKILL.md)
  --weight-label TEXT     reader-facing name for the --weights column in the drafted
                          Methods paragraph (default: the survey's sampling weights);
                          the raw column name (e.g. WTMEC2YR) is never substituted in

Comparison options
  --smd                   force SMD column on (default: on automatically when --strata
                          is given and >=2 groups remain, off otherwise)
  --no-smd                force SMD column off
  --overall               add an Overall column alongside the per-group columns
  --rct                   RCT mode: suppress the P-value column, force SMD on, and cite
                          CONSORT in the footnote (CONSORT Item 15 -- do not test baseline
                          balance in a randomized trial)
  --p-adjust bonferroni|BH  multiplicity-adjust the P column (gtsummary::add_q()); off by
                          default (house convention: report raw P, adjust only on request,
                          and always alongside the raw P, never in its place)
  --dichotomize           show only one level for binary variables (the AMA/NEJM/Lancet
                          convention); default off because guessing which level to hide
                          is a real correctness risk on data this tool has not seen

Ordered-group trend (extra 'P for trend' column; needs --strata with >= 3 ordered levels)
  --trend-test            add a 'P for trend' column after the ordinary P: Cochran-Armitage
                          (binary), Jonckheere-Terpstra (continuous), linear-by-linear
                          association (categorical, > 2 levels); under a survey design a
                          design-based Wald test of the group score. Requires --strata-order
  --strata-order a,b,c    the declared order of the --strata levels (positions are the trend
                          scores 1..k; written as displayed, i.e. after --level-labels). Only
                          valid with --trend-test, where it is mandatory; it also orders the
                          table columns

Paired / pre-post comparison (separate route: no groups, no SMD, not for survey data)
  --paired-by NAME        long format: participant id column; needs --time-var
  --time-var NAME         long format: time-point column (exactly two time points)
  --time-levels pre,post  long format: the two time-point values, first = pre (default: the
                          two values observed in --time-var)
  --paired-wide 'a_pre=a_post;b_pre=b_post'   wide format: one pre=post column pair per
                          variable, pairs separated by semicolons (a single pair may be
                          written 'pre_col,post_col'); mutually exclusive with --paired-by
  --time-labels Pre,Post  column headers for the two time points (default: the --time-levels
                          values, or Pre and Post for the wide format)
  --force                 run despite the blocking paired QC rule BT-24 (fewer than 10
                          complete pairs for a variable); has no effect outside this route

Complex survey design (NHANES and similar)
  --weights NAME          sampling-weight column (triggers the survey branch)
  --svy-strata NAME       survey strata column (required with --weights)
  --svy-psu NAME          survey PSU/cluster column (required with --weights)
  --cycle-var NAME        column identifying which multi-year cycle each row is from,
                          for pooling across NHANES cycles (see survey_design.md)
  --design-audit          also run audit_design() and write <prefix>_design_audit.md/.json

Output
  --journal generic|ama|jama|nejm|lancet   P-value/CI format and column labels (default generic)
  --docx                  also write <prefix>_table1.docx (gt-based three-line table)
  --outdir PATH           output directory (default ./table1_output)
  --prefix TEXT           filename prefix (default 'table1')
  --lang en|cn|both       language of the drafted Methods snippet (default en)
  --alpha A               significance level, stated in the drafted Methods (default 0.05;
                          does not change test ROUTING, only the stated threshold)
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
  if (!is.null(opt[["spec"]])) {
    if (!requireNamespace("yaml", quietly = TRUE)) stop("MS_MISSING_PACKAGE: yaml", call. = FALSE)
    spec <- yaml::read_yaml(opt[["spec"]])
    if (!is.list(spec) || is.null(names(spec)) || any(vapply(spec, is.list, logical(1))))
      stop("MS_INVALID_PARAMETER: this module's new --spec uses a flat YAML flag mapping.", call. = FALSE)
    names(spec) <- gsub("_", "-", names(spec), fixed = TRUE)
    spec <- lapply(spec, function(x) {
      if (length(x) != 1L || is.na(x)) stop("MS_INVALID_PARAMETER: spec fields must be scalar.", call. = FALSE)
      as.character(x)
    })
    opt[["spec"]] <- NULL
    opt <- utils::modifyList(spec, opt)
  }
  for (key in c("design-audit","dichotomize","docx","force","no-smd","overall","rct","smd","trend-test")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (!is.null(opt[["seed"]])) {
    seed <- suppressWarnings(as.numeric(opt[["seed"]]))
    if (length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)
      stop("MS_INVALID_PARAMETER: --seed must be a nonnegative R integer.", call. = FALSE)
    set.seed(as.integer(seed))
    assign(".BT_FISHER_MC_SEED", as.integer(seed), envir = .GlobalEnv)
  }
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --design-audit true|false  Explicit value; a bare switch means true.\n  --dichotomize true|false  Explicit value; a bare switch means true.\n  --docx true|false  Explicit value; a bare switch means true.\n  --exact-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --factor-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --journal VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --level-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-smd true|false  Explicit value; a bare switch means true.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --overall true|false  Explicit value; a bare switch means true.\n  --p-adjust VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --paired-by VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --paired-wide VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rct true|false  Explicit value; a bare switch means true.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --smd true|false  Explicit value; a bare switch means true.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --strata-order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-levels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trend-test true|false  Explicit value; a bare switch means true.\n  --vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weight-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --imputation-var COLUMN  Pool completed datasets with Rubin/Barnard-Rubin rules; see MI-EXISTING.md for supported options.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON_OR_FILE  Original label, unit and scale metadata for shared content checks.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

if (is.null(opt[["data"]])) {
  cat(USAGE)
  stop("MS_INVALID_PARAMETER: missing required argument --data", call. = FALSE)
}

# Opt-in completed-imputation path; no change to the legacy no-flag route.
if (!is.null(opt[["imputation-var"]])) {
  mi_shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(mi_shared, "survey_design.R"))
  source(file.path(mi_shared, "effect_table.R"))
  source(file.path(mi_shared, "mi_existing.R"))
  source(file.path(mi_shared,"content_gate.R"))
  ms_content_init(opt,"baseline-table",opt[["outdir"]] %||% "mi_output",opt[["prefix"]] %||% "mi")
  ms_run_existing_mi(opt, "baseline-table", mi_shared)
  ms_content_finish()
  quit(status = 0)
}

csv_list <- function(v) {
  if (is.null(v)) return(NULL)
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}

# Shared key/value and per-variable level-label parsers.
source(file.path(here, "..", "..", "_shared", "scripts", "level_labels.R"))

outdir <- opt[["outdir"]] %||% "table1_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "table1"
ms_run_start(outdir, prefix, module = "baseline-table")
source(file.path(here, "..", "..", "_shared", "scripts", "content_gate.R"))
.ms_content_opt <- opt
.ms_content_raw <- parse_args(commandArgs(trailingOnly=TRUE))
for (.key in c("labels", "labels-file", "var-meta")) if (!is.null(.ms_content_raw[[.key]])) .ms_content_opt[[.key]] <- .ms_content_raw[[.key]]
ms_content_init(.ms_content_opt, "baseline-table", outdir, prefix)

journal <- opt[["journal"]] %||% "generic"
if (!journal %in% THREE_LINE_STYLES) {
  stop(sprintf("MS_INVALID_PARAMETER: --journal must be one of %s, got %s.",
               paste(THREE_LINE_STYLES, collapse = "/"), shQuote(journal)), call. = FALSE)
}
lang <- opt[["lang"]] %||% "en"
alpha <- as.numeric(opt[["alpha"]] %||% "0.05")
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  stop(sprintf("MS_INVALID_PARAMETER: --alpha must be a number in (0, 1), got %s.", shQuote(opt[["alpha"]])), call. = FALSE)
}

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE)
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

strata      <- opt[["strata"]]
weights     <- opt[["weights"]]
svy_strata  <- opt[["svy-strata"]]
svy_psu     <- opt[["svy-psu"]]
cycle_var   <- opt[["cycle-var"]]
factor_vars <- csv_list(opt[["factor-vars"]]) %||% character(0)
exact_vars  <- csv_list(opt[["exact-vars"]]) %||% character(0)

# ------------------------------------------------------------ labels (F-4) --
if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
  stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.", call. = FALSE)
}
var_labels <- NULL
if (!is.null(opt[["labels"]])) {
  var_labels <- parse_kv_list(opt[["labels"]])
} else if (!is.null(opt[["labels-file"]])) {
  if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
  lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) {
    stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
  }
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}

level_labels <- parse_level_labels(opt[["level-labels"]])

weight_label <- opt[["weight-label"]] %||% "the survey's sampling weights"

# ----------------------------------------------- paired route / trend flags ----
# Both are opt-in; with none of these flags given this block does nothing and
# every earlier behaviour of this script is unchanged.
paired_mode <- !is.null(opt[["paired-by"]]) || !is.null(opt[["paired-wide"]]) ||
  !is.null(opt[["time-var"]]) || !is.null(opt[["time-levels"]]) || !is.null(opt[["time-labels"]])
trend_mode <- .ms_cli_bool(opt[["trend-test"]])
if (!is.null(opt[["strata-order"]]) && !trend_mode) {
  stop("MS_INVALID_PARAMETER: --strata-order is only used together with --trend-test.", call. = FALSE)
}
if (paired_mode && trend_mode) {
  stop("MS_INVALID_PARAMETER: --trend-test (ordered independent groups) and the paired route (--paired-by/--paired-wide) cannot be combined.", call. = FALSE)
}
if (!paired_mode && .ms_cli_bool(opt[["force"]])) {
  cat("[note] --force has no effect outside the paired route (no other baseline-table rule blocks).\n")
}
if (paired_mode) {
  if (!is.null(weights) || !is.null(svy_strata) || !is.null(svy_psu) || !is.null(cycle_var)) {
    stop("MS_NOT_IMPLEMENTED: the paired / pre-post route has no survey-design implementation (a design-based paired test with a complex-survey variance is not provided, and silently running it unweighted would misstate the population). Drop --weights/--svy-strata/--svy-psu, or analyse the paired differences with survey-design / longitudinal-change.", call. = FALSE)
  }
  bad_flags <- c("strata", "rct", "smd", "no-smd", "overall", "dichotomize", "p-adjust", "exact-vars", "design-audit")
  bad_given <- bad_flags[vapply(bad_flags, function(f) !is.null(opt[[f]]), logical(1))]
  if (length(bad_given)) {
    stop(sprintf("MS_INVALID_PARAMETER: %s not applicable to the paired / pre-post route (there are no comparison groups, no SMD and no multiplicity family here).",
                 paste0("--", bad_given, collapse = ", ")), call. = FALSE)
  }
  if (lang != "en") cat("[note] the paired route writes an English Methods draft only (--lang ignored).\n")
  bt_paired_run(dat, opt, outdir, prefix, journal, alpha, var_labels, level_labels, factor_vars,
                force = .ms_cli_bool(opt[["force"]]), docx = .ms_cli_bool(opt[["docx"]]), msg = msg, csv_list = csv_list)
  ms_content_finish()
  quit(status = 0)
}

vars <- csv_list(opt[["vars"]])
if (is.null(vars)) {
  reserved <- c(strata, weights, svy_strata, svy_psu, cycle_var)
  vars <- setdiff(names(dat), reserved)
  msg("[vars] --vars not given; using all %d remaining columns as analysis variables", length(vars))
}

smd <- if (.ms_cli_bool(opt[["no-smd"]])) FALSE else if (.ms_cli_bool(opt[["smd"]])) TRUE else NULL
rct <- .ms_cli_bool(opt[["rct"]])
dichotomize <- .ms_cli_bool(opt[["dichotomize"]])
overall <- .ms_cli_bool(opt[["overall"]])
p_adjust_method <- opt[["p-adjust"]]
if (!is.null(p_adjust_method) && !p_adjust_method %in% c("bonferroni", "BH")) {
  stop(sprintf("MS_INVALID_PARAMETER: --p-adjust must be 'bonferroni' or 'BH', got %s.",
               shQuote(p_adjust_method)), call. = FALSE)
}

# strata_label: the --labels entry for the --strata column, if any -- used in
# the title and the drafted Methods text so a reader never sees the raw
# column name there when a readable one was supplied (still falls back to
# the raw name, exactly as before --labels existed, when it was not).
strata_label <- if (!is.null(strata)) {
  if (!is.null(var_labels) && strata %in% names(var_labels)) unname(var_labels[[strata]]) else strata
} else NULL

msg("[1/5] classifying %d variable(s)%s", length(vars),
    if (!is.null(strata)) sprintf(" by %s", strata_label) else " (no strata: overall table only)")

# --trend-test: validate, and put the --strata column in the declared order
# (applied to a working copy, so the QC/audit steps below still see `dat`).
dat_bt <- dat
level_labels_bt <- level_labels
strata_order <- NULL
if (trend_mode) {
  if (is.null(strata)) stop("MS_INVALID_PARAMETER: --trend-test needs --strata (the ordered groups).", call. = FALSE)
  if (isTRUE(rct)) stop("MS_INVALID_PARAMETER: --trend-test cannot be combined with --rct (no baseline hypothesis tests in a randomized comparison; CONSORT 2010 Item 15).", call. = FALSE)
  if (is.null(opt[["strata-order"]])) {
    stop("MS_INVALID_PARAMETER: --trend-test needs --strata-order a,b,c (the declared order of the --strata levels; a trend across levels in alphabetical order is not a test anyone asked for).", call. = FALSE)
  }
  if (!strata %in% names(dat)) stop(sprintf("MS_MISSING_COLUMNS: column(s) not found in data: %s", strata), call. = FALSE)
  strata_order <- csv_list(opt[["strata-order"]])
  if (anyDuplicated(strata_order)) stop("MS_INVALID_PARAMETER: --strata-order lists a level twice.", call. = FALSE)
  sv <- dat[[strata]]
  if (!is.null(level_labels) && strata %in% names(level_labels)) sv <- .bt_apply_level_labels(sv, level_labels[[strata]])
  obs <- unique(as.character(sv[!is.na(sv)]))
  if (length(obs) < 3L) {
    stop(sprintf("MS_INVALID_PARAMETER: --trend-test needs a --strata column with at least 3 ordered levels; '%s' has %d.", strata, length(obs)), call. = FALSE)
  }
  if (!setequal(strata_order, obs)) {
    stop(sprintf("MS_INVALID_PARAMETER: --strata-order must name every observed level of '%s' exactly once (levels as displayed). Observed: %s; missing from --strata-order: %s; not observed: %s.%s",
                 strata, paste(obs, collapse = ", "),
                 paste(setdiff(obs, strata_order), collapse = ", "), paste(setdiff(strata_order, obs), collapse = ", "),
                 if (any(grepl(",", obs, fixed = TRUE))) " A level that contains a comma cannot be listed in --strata-order; recode that column in the data file first." else ""), call. = FALSE)
  }
  dat_bt[[strata]] <- factor(as.character(sv), levels = strata_order)
  if (!is.null(level_labels_bt)) level_labels_bt[[strata]] <- NULL
}

bt <- build_table1(
  dat_bt, vars = vars, strata = strata, factor_vars = factor_vars, exact_vars = exact_vars,
  weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, cycle_var = cycle_var,
  smd = smd, rct = rct, dichotomize = dichotomize, overall = overall,
  p_adjust_method = p_adjust_method, alpha = alpha,
  var_labels = var_labels, level_labels = level_labels_bt)
if (trend_mode) {
  bt$trend <- bt_trend_run(bt, strata_order)
  tt_cols <- setdiff(names(bt$trend$table), c("variable", "var_type"))
  ti <- match(bt$test_log$variable, bt$trend$table$variable)
  for (cc in tt_cols) bt$test_log[[cc]] <- bt$trend$table[[cc]][ti]
}

if (bt$n_strata_dropped > 0) {
  msg("      dropped %d row(s) with missing %s", bt$n_strata_dropped, strata)
}
ms_flow_input(nrow(dat))
ms_flow_exclude(bt$n_strata_dropped, if (is.null(strata)) "No grouping-variable exclusion" else
                  sprintf("Missing grouping variable (%s)", strata))
ms_flow_analysed(nrow(dat) - bt$n_strata_dropped)
msg("      n_groups = %d ; survey = %s ; smd = %s ; test column = %s",
    bt$meta$n_groups, bt$meta$survey, bt$meta$smd, bt$meta$do_test)

# ----------------------------------------------------------------- output ----
msg("[2/5] table")
disp <- table1_to_display(bt, style = journal)
title <- sprintf("Table 1. Baseline characteristics%s.",
                  if (!is.null(strata)) sprintf(" by %s", strata_label) else "")
footnote <- character(0)
if (bt$meta$survey) {
  footnote <- c(footnote, "Data are presented as unweighted n (weighted %) for categorical variables and weighted mean (SD) or median (Q1, Q3) for continuous variables, incorporating the complex survey design; column headers report the unweighted analytic sample size.")
} else {
  footnote <- c(footnote, "Data are presented as mean (SD) for approximately normally distributed continuous variables, median (Q1, Q3) for skewed continuous variables (assessed by skewness, |skewness| > 1), and n (%) for categorical variables.")
}
if (isTRUE(bt$meta$smd)) {
  footnote <- c(footnote, "SMD = standardized mean difference; an absolute SMD < 0.1 is conventionally considered to indicate negligible between-group imbalance (Normand et al. 2001, PMID 11297888; Austin 2009, doi:10.1002/sim.3697).")
  if (identical(bt$smd$type, "pairwise_avg")) {
    footnote <- c(footnote, "With 3 or more groups, SMD is the pairwise-average standardized mean difference across all group pairs.")
  }
}
if (isTRUE(bt$meta$dichotomize)) {
  # The shown level is now stated directly on the variable's own row (see
  # table1_to_display()), not behind a footnote/test_log cross-reference
  # (major: tests/audit-findings.md M1 / baseline-table-acceptance.md F-5).
  footnote <- c(footnote, "Binary variables show the count/percentage of one level only; the displayed level is stated in that variable's own row label.")
}
if (isTRUE(bt$meta$rct)) {
  footnote <- c(footnote, "Per CONSORT guidance, formal hypothesis testing of baseline characteristics between randomized groups was not performed, as such tests assess the play of chance rather than a substantive hypothesis (CONSORT 2010 Item 15).")
}
pl <- p_label(journal)
if (isTRUE(bt$meta$do_test)) {
  # Name the actual test(s) used, the way every full-text exemplar's own
  # footnote does (baseline-table-acceptance.md F-3/blocker: a prior version
  # replaced this with "the specific test used for each variable is in
  # <prefix>_test_log.csv", i.e. an internal filename instead of a test
  # name, inside a file SKILL.md itself describes as "for pasting into a
  # manuscript table"). The per-variable routing is still pointed at, as
  # supplementary detail, not as a replacement for naming the tests.
  human_tests <- unique(stats::na.omit(bt$test_log$test_name_actual))
  footnote <- c(footnote, sprintf(
    "%s values are two-sided. Between-group comparisons used %s, as appropriate to each variable's type and distribution.",
    pl$header, oxford(human_tests)))
  if (!is.null(p_adjust_method)) {
    footnote <- c(footnote, sprintf("Raw P values are reported alongside %s-adjusted values for multiple comparisons.", p_adjust_method))
  }
  # B3 fix (audit): a test that errored must be visible in the table itself,
  # not a silent blank P cell.
  if (length(bt$p_failed)) {
    footnote <- c(footnote, sprintf(
      "%s = %s value could not be computed for %s (the test returned an error).",
      .BT_P_FAILED_MARK, pl$header, oxford(bt$table_body$label[match(names(bt$p_failed), bt$table_body$variable)])))
  }
}
if (!is.null(bt$trend)) {
  footnote <- c(footnote, bt_trend_footnote(bt$trend, p_header = pl$header))
  if (length(bt$trend$failed)) {
    footnote <- c(footnote, sprintf("%s = %s for trend could not be computed for %s (the test returned an error).",
                                    .BT_P_FAILED_MARK, pl$header, oxford(bt$table_body$label[match(names(bt$trend$failed), bt$table_body$variable)])))
  }
}
footnote <- c(footnote, "-- = not applicable/not computed at this row.")

render_md_table(disp, title = title, footnote = footnote,
                 path = file.path(outdir, paste0(prefix, "_table1.md")))
if (.ms_cli_bool(opt[["docx"]])) {
  # render_docx_table() (skills/_shared/scripts/render_docx.R) builds its gt
  # table straight from `disp`'s column names via gt::gt()'s default
  # cols_label, with no gt::md() pass over the header text -- so a header
  # built for markdown emphasis (p_label("ama")$header == "*P*", used by both
  # AMA and JAMA style) reaches the .docx file as the four literal characters
  # "*P*", not an italic "P" (confirmed by inspecting a generated docx's
  # word/document.xml: the run cell reads "*P*" verbatim). That gap is in the
  # shared renderer -- render_md.R's own header comment claims "render_docx.R
  # applies the equivalent gt::md()/cell styling from the same table so the
  # two outputs agree on which styles italicise it", but render_docx_table()
  # never calls cols_label()/md() on the header at all -- and baseline-table
  # cannot edit skills/_shared/scripts/render_docx.R (out of this module's
  # scope; see tests/audit-resolution.md for the forwarded finding). This is
  # a docx-only, LOCAL mitigation: strip the markdown emphasis characters
  # from a throwaway copy of the column names before handing them to
  # render_docx_table(), so the shipped .docx reads the plain word "P"
  # (correct content, no italics) instead of the literal, obviously-broken
  # "*P*". The .md file above is unaffected -- it still gets the real
  # "*P*" emphasis markup, which a markdown renderer displays correctly.
  disp_docx <- disp
  names(disp_docx) <- gsub("^\\*(.+)\\*$", "\\1", names(disp_docx))
  names(disp_docx) <- sub("^\\*(.+)\\* for trend$", "\\1 for trend", names(disp_docx))
  render_docx_table(disp_docx, title = title, footnote = footnote,
                     path = file.path(outdir, paste0(prefix, "_table1.docx")))
}

msg("[3/5] supporting tables")
utils::write.csv(bt$test_log, file.path(outdir, paste0(prefix, "_test_log.csv")), row.names = FALSE)
utils::write.csv(bt$missing, file.path(outdir, paste0(prefix, "_missing.csv")), row.names = FALSE)
if (!is.null(bt$smd)) {
  smd_df <- as.data.frame(bt$smd$table)
  smd_df <- cbind(variable = rownames(bt$smd$table), smd_df)
  rownames(smd_df) <- NULL
  utils::write.csv(smd_df, file.path(outdir, paste0(prefix, "_smd.csv")), row.names = FALSE)
}
# BASELINE_TABLE_SCHEMA-shaped tidy export (see baseline_table_schema()):
# one row per (variable, level) with the group columns folded into the same
# long shape effect_table.R uses for its own schema, for anyone downstream
# who wants row-per-estimate rather than the wide display table.
#
# Every column baseline_table_schema() documents is written here (major:
# tests/audit-findings.md M3 -- a prior version wrote 8 of the then-17
# documented columns, even though every missing value already existed in
# memory at this point via bt$test_log/bt$missing/bt$smd$type/bt$meta --
# references/baseline-table-schema.md states the R function is authoritative
# over this document when the two disagree, so the fix is to make the CSV
# match the function, not shrink the function to match the CSV). Per-variable
# facts (var_type, test_name, ..., missing_n, ...) are looked up by
# tb$variable and so repeat across every row of that variable's label/level/
# missing block, the same convention already used for smd/weighted below.
tb <- bt$table_body
tl <- bt$test_log
tl_i <- match(tb$variable, tl$variable)
mi <- bt$missing
mi_i <- match(tb$variable, mi$variable)

tidy_rows <- data.frame(
  variable = tb$variable,
  level = ifelse(tb$row_type == "level", tb$label, NA_character_),
  row_type = tb$row_type,
  var_type = tl$var_type[tl_i],
  summary_stat = tl$summary_stat[tl_i],
  n_groups = bt$meta$n_groups,
  test_name = tl$test_name_actual[tl_i],
  test_r_call = tl$test_r_call[tl_i],
  p_value = if ("p.value" %in% names(tb)) tb$p.value else NA_real_,
  p_adjusted = if ("q.value" %in% names(tb)) tb$q.value else NA_real_,
  p_adj_method = if ("q.value" %in% names(tb)) (p_adjust_method %||% NA_character_) else NA_character_,
  smd = if (!is.null(bt$smd)) ifelse(tb$variable %in% names(bt$smd$average), bt$smd$average[tb$variable], NA_real_) else NA_real_,
  smd_type = if (!is.null(bt$smd)) bt$smd$type else NA_character_,
  missing_n = mi$n_missing[mi_i],
  missing_pct = mi$pct_missing[mi_i],
  missing_pct_weighted = mi$pct_missing_weighted[mi_i],
  weighted = isTRUE(bt$meta$survey),
  notes = tl$notes[tl_i],
  stringsAsFactors = FALSE
)
if (!is.null(bt$trend)) {
  tt_i <- match(tb$variable, bt$trend$table$variable)
  tidy_rows$p_trend <- ifelse(tb$row_type == "label", bt$trend$table$trend_p[tt_i], NA_real_)
  tidy_rows$trend_test <- bt$trend$table$trend_test[tt_i]
}
for (i in seq_along(bt$group_labels)) {
  col <- sprintf("stat_%d", i)
  if (col %in% names(tb)) tidy_rows[[paste0("grp_", bt$group_labels[i])]] <- tb[[col]]
}
if ("stat_0" %in% names(tb)) tidy_rows[["overall"]] <- tb$stat_0
# Carry the R renderer's row/column decisions into the M09 projection. Numeric
# summaries still bind to the machine columns; labels retain factor-order choices.
tidy_rows$reader_label <- disp$Characteristic
reader_columns <- attr(disp, "reader_columns")
stopifnot(length(reader_columns) == ncol(disp), !anyNA(reader_columns), !anyDuplicated(reader_columns))
for (cc in intersect(c("p_value", "p_adjusted", "p_trend"), reader_columns)) {
  tidy_rows[[paste0("reader_", cc)]] <- disp[[match(cc, reader_columns)]]
}
.ms_content_state$table_layouts[[paste0(prefix, "_table1_data.csv")]] <-
  as.list(stats::setNames(names(disp), reader_columns))
.ms_content_state$table_notes[[paste0(prefix, "_table1_data.csv")]] <- paste(footnote, collapse="\n")
utils::write.csv(tidy_rows, file.path(outdir, paste0(prefix, "_table1_data.csv")), row.names = FALSE)

if (.ms_cli_bool(opt[["design-audit"]]) && bt$meta$survey) {
  msg("[4/5] survey design audit")
  a <- audit_design(bt$design, original_data = dat)
  writeLines(enc2utf8(render_audit_md(a)), file.path(outdir, paste0(prefix, "_design_audit.md")))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    write_audit_json(a, file.path(outdir, paste0(prefix, "_design_audit.json")))
  }
  msg("      design audit status: %s", a$status)
} else {
  msg("[4/5] survey design audit skipped%s", if (!bt$meta$survey) " (not a survey design)" else "")
}

msg("[5/5] Methods draft")
n_total <- nrow(dat)
test_names_used <- unique(stats::na.omit(bt$test_log$test_name_actual))
pkgs <- c("gtsummary", "tableone")
if (bt$meta$survey) pkgs <- c(pkgs, "survey")

methods_en <- function() {
  para <- character(0)
  if (bt$meta$survey) {
    # F-8 (minor, baseline-table-acceptance.md): guard the "excluding N with
    # missing ..." clause the same way the non-survey branch below already
    # does, instead of always printing "(N after excluding 0 with missing
    # ...)" even when nothing was excluded.
    para <- c(para, sprintf(
      "Baseline characteristics were tabulated for %d participants%s, incorporating the complex, multistage probability sampling design (primary sampling units, stratification, and %s) using the R survey package.",
      n_total,
      if (bt$n_strata_dropped > 0) sprintf(" (%d after excluding %d with missing %s)", nrow(dat) - bt$n_strata_dropped, bt$n_strata_dropped, strata_label %||% "the grouping variable") else "",
      weight_label))
    para <- c(para, survey_weighting_statement("the weighted means (SD) and weighted percentages in Table 1"))
  } else {
    para <- c(para, sprintf(
      "Baseline characteristics were tabulated for %d participants%s.",
      nrow(dat) - bt$n_strata_dropped,
      if (bt$n_strata_dropped > 0) sprintf(" (%d excluded for missing %s)", bt$n_strata_dropped, strata_label %||% "the grouping variable") else ""))
  }
  # F-3 (blocker, baseline-table-acceptance.md) / m1 (tests/audit-findings.md):
  # this sentence used to end "; see var_typing.R)" -- an internal source
  # file name with no meaning outside this module's own scratch directory --
  # and unconditionally claimed "(unweighted n with weighted % under the
  # survey design)" even on a non-survey run (F-7, minor). Both are fixed
  # below: the file reference is gone, and the survey clause is now guarded.
  para <- c(para, paste0(
    "Continuous variables were assessed for normality by skewness (|skewness| > 1 indicating a skewed distribution); Shapiro-Wilk P and the Q-Q correlation are also reported, in ", prefix, "_test_log.csv, for reference but were not used as the routing criterion at this sample size. Continuous variables are presented as mean (SD) or median (Q1, Q3) accordingly; categorical variables are presented as n (%)",
    if (bt$meta$survey) " (unweighted n with weighted % under the survey design)" else "",
    "."))
  if (isTRUE(bt$meta$do_test)) {
    # F-3 (blocker): name the tests the way a human reads them (Methods
    # templates in references/reporting-templates.md already do this; a
    # prior version instead pasted the raw gtsummary/R alias -- e.g.
    # "bt_svy_wald_test" and "svy.chisq.test" -- straight into this sentence).
    para <- c(para, sprintf(
      "Between-group comparisons used %s, as appropriate to each variable's type and distribution.",
      oxford(test_names_used)))
  } else if (isTRUE(bt$meta$rct)) {
    para <- c(para, "Per CONSORT guidance, no formal hypothesis testing of baseline characteristics was performed for this randomized comparison.")
  }
  if (isTRUE(bt$meta$smd)) {
    para <- c(para, "Standardized mean differences (SMD) were calculated for all variables (tableone::CreateTableOne()/svyCreateTableOne(), Austin 2009 formulation); an absolute SMD < 0.1 was considered to indicate negligible between-group imbalance.")
  }
  if (!is.null(bt$trend)) para <- c(para, bt_trend_methods_sentence(bt$trend))
  para <- c(para, "Missing data for each variable are reported in the table (row 'Missing').")
  para <- c(para, software_statement(pkgs, alpha = alpha))
  paste(para, collapse = " ")
}

draft <- c(
  "# Table 1 -- draft Methods text",
  "",
  "Numbers below are generated from the fitted table. Edit the wording freely, but",
  "re-run rather than retype if the data or options change.",
  "",
  "## Methods", "", methods_en())
if (lang %in% c("cn", "both")) {
  # Chinese prose is written as \uXXXX escapes so this .R source file itself
  # stays pure ASCII (this suite's hard rule: a GBK-locale R session on
  # Windows mangles literal UTF-8 multi-byte characters in .R source, see
  # skills/_shared/docs/CONVENTIONS.md section 2). R evaluates \uXXXX in a
  # double-quoted string to the actual Unicode character regardless of source
  # encoding, and the draft is written out with enc2utf8()/useBytes=TRUE
  # below, so the OUTPUT .md file still gets correct UTF-8 Chinese text -- only
  # the .R source itself is ASCII, not the text this code produces.
  cn_hdr    <- "## \u65b9\u6cd5\uff08\u4e2d\u6587\uff09"
  cn_main   <- "\u57fa\u7ebf\u7279\u5f81\u63cf\u8ff0%s\u3002\u8fde\u7eed\u53d8\u91cf\u6839\u636e\u504f\u5ea6\uff08|skewness| > 1 \u5224\u4e3a\u504f\u6001\uff09\u5206\u522b\u4ee5\u5747\u6570(\u6807\u51c6\u5dee)\u6216\u4e2d\u4f4d\u6570[\u56db\u5206\u4f4d\u95f4\u8ddd]\u62a5\u544a\uff0c\u5206\u7c7b\u53d8\u91cf\u4ee5\u9891\u6570(\u767e\u5206\u6bd4)\u62a5\u544a%s\u3002\u7f3a\u5931\u6570\u636e\u5728\u8868\u4e2d\u5217\u4e3a\u72ec\u7acb\u884c\u3002"
  cn_survey <- "\uff0c\u5206\u6790\u8003\u8651\u4e86\u590d\u6742\u62bd\u6837\u8bbe\u8ba1\uff08\u5206\u5c42\u3001\u62bd\u6837\u96c6\u4e0e\u6743\u91cd\uff09"
  cn_test   <- "\uff0c\u7ec4\u95f4\u6bd4\u8f83\u4f7f\u7528\u4e0e\u53d8\u91cf\u7c7b\u578b/\u5206\u5e03\u76f8\u5339\u914d\u7684\u68c0\u9a8c\u65b9\u6cd5"
  cn_rct    <- "\uff0c\u6309 CONSORT \u6307\u5357\u672a\u5bf9\u57fa\u7ebf\u7279\u5f81\u8fdb\u884c\u5047\u8bbe\u68c0\u9a8c"
  draft <- c(draft, "",
    cn_hdr, "",
    sprintf(cn_main,
      if (bt$meta$survey) cn_survey else "",
      if (isTRUE(bt$meta$do_test)) cn_test else if (isTRUE(bt$meta$rct)) cn_rct else ""))
}
writeLines(enc2utf8(draft), file.path(outdir, paste0(prefix, "_methods_snippet.md")), useBytes = TRUE)
writeLines(enc2utf8(c(title, "", footnote)),
           file.path(outdir, paste0(prefix, "_footnote.md")), useBytes = TRUE)

# --------------------------------------------------------- QC guardrails ----
# BT-01..BT-23 (scripts/baseline_qc.R; provenance per rule in
# references/qc-rules.md). Purely additive: the report is written AFTER every
# other artifact of this run already exists, reads them rather than changing
# them, and never withholds anything (baseline-table has no --force/draft-
# withholding architecture -- see .BT_BLOCKING_IDS' comment for why the
# blocking set is empty by design). The step is deliberately not numbered
# "[6/6]": the [1/5]..[5/5] labels above are pre-existing console contract.
msg("[qc] guardrail report")
qc_checks <- run_bt_qc(list(
  bt = bt, raw_data = dat, display = disp, footnote = footnote,
  factor_vars = factor_vars, var_labels = var_labels, level_labels = level_labels,
  weights_col = weights, overall = overall,
  no_smd_flag = .ms_cli_bool(opt[["no-smd"]]),
  p_adjust_method = p_adjust_method, prefix = prefix))
qc_family <- "BT-01 .. BT-23"
if (!is.null(bt$trend)) {
  # BT-26 exists only on --trend-test runs (BT-24/25 belong to the paired route).
  qc_checks <- rbind(qc_checks, bt_qc_trend(bt$trend, bt, alpha = alpha, prefix = prefix))
  qc_family <- "BT-01 .. BT-23 and BT-26"
}
writeLines(enc2utf8(render_bt_qc_md(qc_checks, prefix = prefix, family = qc_family)),
           file.path(outdir, paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(qc_checks, file.path(outdir, paste0(prefix, "_qc.csv")), row.names = FALSE)
msg("      %d of %d rule(s) triggered%s", sum(qc_checks$triggered), nrow(qc_checks),
    if (any(qc_checks$triggered))
      sprintf(": %s", paste(qc_checks$id[qc_checks$triggered], collapse = ", ")) else "")

utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "session_info.txt"))

msg("")
msg("Done. Wrote %d files to %s", length(list.files(outdir)), normalizePath(outdir))
msg("Read %s_table1.md first for the table, %s_methods_snippet.md for the drafted Methods paragraph.", prefix, prefix)
msg("Read %s_qc.md before the table goes into a manuscript (QC guardrails BT-01..BT-23).", prefix)

ms_content_finish()
