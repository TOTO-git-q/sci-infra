#!/usr/bin/env Rscript
# run_recur.R -- one-command workflow for recurrent-event analysis: negative
# binomial annualised rates, Andersen-Gill, Prentice-Williams-Peterson (total
# time and gap time), Lin-Wei-Yang-Ying proportional rates, Wei-Lin-Weissfeld by
# event order, and the joint frailty model when death is a terminal event.
#
# Spec: acceptance/exemplars/recurrent-events/PACK.md (S1-frozen, 2026-08-28).
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_recur.R --data events.csv --id id --start start --stop stop \
#     --event event --group arm --terminal-event censored \
#     --labels "arm=Treatment;event=Heart failure hospitalisation" --outdir out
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
  source(file.path(here, "recur_core.R"))
  source(file.path(here, "recur_qc.R"))
  source(file.path(here, "recur_report.R"))
  # attached, not just namespaced: coxph() resolves strata() and cluster() by
  # name inside the model frame
  library(survival)
}))

USAGE <- "
Recurrent events (medstat / recurrent-events skill)

  The same participant can have the same outcome more than once, and follow-up
  is NOT censored at the first one. One command fits the first-event and the
  total-event analyses, prints them side by side, and drafts the text.

Required
  --data PATH                 CSV, RDS or Stata .dta
  --labels PATH|'a=A;b=B'     reader-facing labels (mandatory)
  --outdir PATH               output directory
  --terminal-event censored|joint_frailty|composite
                              how death (or any event that ends the recurrent
                              process) is handled. There is no default: not
                              taking a position is what 11 of 21 exemplar full
                              texts did, and it is an omission, not an option.

Data shape (one of the three; --data-form auto detects it)
  long   --id --start --stop --event      counting-process intervals
  wide   --id --time --event --enum       one row per subject per event order
  count  --id --n-events --followup       one row per subject

  --data-form auto|long|wide|count        (default auto)
  --enum NAME                 event-order column (wide form; optional on long)

Analysis
  --group NAME                exposure / treatment column; the contrast
  --reference LEVEL           reference level of --group (default: first)
  --covariates a,b,c          adjustment set, shared by every model
  --death NAME                terminal-event indicator (needed by
                              --terminal-event joint_frailty and composite)
  --specialty respiratory|cardiology|nephrology|other      (default other)
                              decides the DEFAULT estimator: respiratory ->
                              negative binomial (10/11 exemplars, no runner-up);
                              cardiology -> negative binomial or LWYY; anything
                              else -> chosen from the data shape.
  --estimator negbin|ag|lwyy|pwp-total|pwp-gap|wlw|joint-frailty
                              overrides the specialty default
  --also a,b                  additional estimators, reported alongside the
                              primary one rather than instead of it
  --events both|first|total   (default both) which analyses to release. Dropping
                              one warns; under --specialty cardiology it is
                              refused, because 14 of 18 cardiology exemplars
                              report both.
  --wlw                       add the Wei-Lin-Weissfeld by-event-order table
  --wlw-orders K              how many event orders WLW fits (default: the
                              largest observed, capped at 4)
  --prior-event-covariate     Andersen-Gill only: adjust for the participant's
                              own previous events as a time-varying cumulative
                              count
  --frailty-hazard Weibull|Splines|Piecewise-per     joint frailty baseline
  --sensitivity               fit the alternative estimator for this specialty
                              and report both (never choose between them)

Time and rates
  --time-unit days|weeks|months|years     unit of the time columns (default days)
  --per N                     rate denominator in person-years (default 1000)
  --period-label TEXT         e.g. '52-week treatment period', used in T-5

Figures
  --no-mcf                    suppress the cumulative-event figure
  --mcf-boot N                bootstrap replicates for the Ghosh-Lin interval
                              (default 200; 0 disables the band)

Rendering (journal-family habits, never statistical rules)
  --alpha A                   two-sided alpha (default 0.05)
  --ci-sep hyphen|to|comma|endash         (default hyphen)
  --p-style plain|jama                    (default plain)
  --thousands none|space|comma            (default none)
  --minus ascii|unicode                   (default ascii)
  --outcome-label TEXT        singular noun for one event
  --outcome-plural TEXT       plural noun for several
  --no-strobe                 suppress the reporting-guideline sentence
  --prefix NAME               output file prefix (default recur)
  --spec FILE                 replayable YAML; command-line values win
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force",
  "data", "labels", "outdir", "terminal-event", "data-form", "id", "start", "stop",
  "event", "time", "enum", "n-events", "followup", "group", "reference", "covariates",
  "death", "specialty", "estimator", "also", "events", "wlw", "wlw-orders",
  "prior-event-covariate", "frailty-hazard", "sensitivity", "time-unit", "per",
  "period-label", "no-mcf", "mcf-boot", "alpha", "ci-sep", "p-style", "thousands",
  "minus", "outcome-label", "outcome-plural", "no-strobe", "prefix", "spec", "help")

re_read_spec <- function(path) {
  re_require("yaml")
  if (!file.exists(path)) .re_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .re_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  add <- function(flag, v) {
    if (is.null(v)) return(invisible(NULL))
    if (is.logical(v)) { if (isTRUE(v)) args <<- c(args, sprintf("--%s", flag)); return(invisible(NULL)) }
    v <- paste(as.character(unlist(v)), collapse = ",")
    if (!nzchar(v)) return(invisible(NULL))
    args <<- c(args, sprintf("--%s", flag), v)
  }
  for (k in names(y)) {
    # provenance specs append informational *_resolved keys; the file's own
    # header promises it is replayable, so those must be skipped, not fatal.
    if (grepl("_resolved$", k)) next
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS) {
      .re_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
    }
    add(flag, y[[k]])
  }
  args
}

# ================================================================= resolve ====


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force","no-mcf","no-strobe","sensitivity","wlw")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
  if (!is.null(opt[["seed"]])) {
    seed <- suppressWarnings(as.numeric(opt[["seed"]]))
    if (length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)
      stop("MS_INVALID_PARAMETER: --seed must be a nonnegative R integer.", call. = FALSE)
    set.seed(as.integer(seed))
  }
  if (!is.null(opt[["labels-file"]])) {
    if (!is.null(opt[["labels"]])) stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
    opt[["labels"]] <- opt[["labels-file"]]; opt[["labels-file"]] <- NULL
  }
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --also VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-sep VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariates VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --data-form VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --death VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --enum VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --estimator VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --events VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --followup VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --frailty-hazard VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --group VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --id VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --mcf-boot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --minus VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-events VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-mcf true|false  Explicit value; a bare switch means true.\n  --no-strobe true|false  Explicit value; a bare switch means true.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-plural VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --p-style VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --per VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --period-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prior-event-covariate VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reference VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sensitivity true|false  Explicit value; a bare switch means true.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --specialty VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --start VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --stop VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --terminal-event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --thousands VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --wlw true|false  Explicit value; a bare switch means true.\n  --wlw-orders VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(re_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .re_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(re_parse_args(re_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "labels", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .re_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}

chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
num_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else .re_num(opt[[k]])
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

alpha <- num_opt("alpha", 0.05)
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  .re_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
}
fmt <- list(ci_sep = re_ci_sep(chr_opt("ci-sep", "hyphen")),
            p_style = chr_opt("p-style", "plain"),
            thousands = chr_opt("thousands", "none"),
            minus = chr_opt("minus", "ascii"))
if (!fmt$p_style %in% c("plain", "jama")) {
  .re_stop("MS_INVALID_PARAMETER", "--p-style must be 'plain' or 'jama'.")
}
if (!fmt$thousands %in% c("none", "space", "comma")) {
  .re_stop("MS_INVALID_PARAMETER", "--thousands must be 'none', 'space' or 'comma'.")
}
if (!fmt$minus %in% c("ascii", "unicode")) {
  .re_stop("MS_INVALID_PARAMETER", "--minus must be 'ascii' or 'unicode'.")
}
prefix <- chr_opt("prefix", "recur")
outdir <- opt[["outdir"]]
ms_run_start(outdir, prefix, module = "recurrent-events")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"recurrent-events",outdir,prefix)
labels <- re_read_labels(opt[["labels"]])
dat <- re_read_data(opt[["data"]])

# ------------------------------------------------------- V-5: no empty slot --

terminal_event <- chr_opt("terminal-event")
if (is.null(terminal_event) || !nzchar(terminal_event)) {
  cat(USAGE)
  .re_stop("MS_TERMINAL_EVENT_REQUIRED", paste0(
    "--terminal-event must be one of censored, joint_frailty or composite. Eleven of the twenty-one exemplar ",
    "full texts declared nothing at all; not writing anything is not a third option, it is an omission. Pick ",
    "'censored' if death is rare or unrelated and say so, 'joint_frailty' if the two processes are plausibly ",
    "correlated, or 'composite' to fold the terminal event into the endpoint."))
}
if (!terminal_event %in% c("censored", "joint_frailty", "composite")) {
  .re_stop("MS_INVALID_PARAMETER",
           "--terminal-event must be censored, joint_frailty or composite.")
}

specialty <- chr_opt("specialty", "other")
if (!specialty %in% c("respiratory", "cardiology", "nephrology", "other")) {
  .re_stop("MS_INVALID_PARAMETER",
           "--specialty must be respiratory, cardiology, nephrology or other.")
}

events_released <- chr_opt("events", "both")
if (!events_released %in% c("both", "first", "total")) {
  .re_stop("MS_INVALID_PARAMETER", "--events must be both, first or total.")
}
# S1 appendix ruling on V-2: dual reporting is the module default; dropping a
# column warns, except in cardiology where 14 of 18 exemplars report both and
# the run stops.
if (!identical(events_released, "both")) {
  if (identical(specialty, "cardiology")) {
    .re_stop("MS_DUAL_COLUMN_REQUIRED", sprintf(paste0(
      "--events %s drops one of the two analyses, but 14 of the 18 cardiology exemplars report the first ",
      "event and the total number of events side by side. Remove --events, or run with a different ",
      "--specialty and accept the typed warning."), events_released))
  }
  .re_warn("MS_DUAL_COLUMN_DROPPED", sprintf(paste0(
    "--events %s releases only one of the two analyses. Dual reporting is this module's default; the ",
    "single-column form is a minority convention outside cardiology (respiratory 2/11) and is accepted here, ",
    "but the omission is recorded in the QC report as RE-03."), events_released))
}

# ------------------------------------------------------------- data shape ----

data_form <- chr_opt("data-form", "auto")
if (!data_form %in% c("auto", "long", "wide", "count")) {
  .re_stop("MS_INVALID_PARAMETER", "--data-form must be auto, long, wide or count.")
}
id_col <- chr_opt("id")
if (is.null(id_col)) .re_stop("MS_INVALID_PARAMETER", "--id is required.")
if (identical(data_form, "auto")) {
  data_form <- if (!is.null(opt[["start"]]) && !is.null(opt[["stop"]])) "long"
  else if (!is.null(opt[["time"]]) && !is.null(opt[["enum"]])) "wide"
  else if (!is.null(opt[["n-events"]]) && !is.null(opt[["followup"]])) "count"
  else NA_character_
  if (is.na(data_form)) {
    cat(USAGE)
    .re_stop("MS_DATA_FORM_UNRESOLVED", paste0(
      "the supplied columns do not identify a data shape. Give --start/--stop for counting-process ",
      "intervals, --time/--enum for the wide (Wei-Lin-Weissfeld) layout, or --n-events/--followup for one ",
      "row per subject; or name the shape with --data-form."))
  }
}

# A shape named with --data-form still has to have its columns. Without this the
# count branch reaches dat[[NULL]] and dies with an untyped R error instead of
# saying which flag is missing.
shape_needs <- switch(data_form,
                      long = c("start", "stop", "event"),
                      wide = c("time", "event", "enum"),
                      count = c("n-events", "followup"))
miss_flags <- shape_needs[vapply(shape_needs, function(k) is.null(opt[[k]]), logical(1))]
if (length(miss_flags)) {
  .re_stop("MS_MISSING_COLUMNS",
           sprintf("--data-form %s needs %s.", data_form,
                   paste0("--", miss_flags, collapse = ", ")))
}

group <- chr_opt("group")
if (is.null(group)) .re_stop("MS_INVALID_PARAMETER", "--group is required.")
covariates <- re_csv_list(chr_opt("covariates", ""))
death_col <- chr_opt("death")
need_cols <- c(id_col, group, covariates)
need_cols <- c(need_cols, switch(data_form,
                                 long = c(opt[["start"]], opt[["stop"]], opt[["event"]]),
                                 wide = c(opt[["time"]], opt[["event"]], opt[["enum"]]),
                                 count = c(opt[["n-events"]], opt[["followup"]])))
if (!is.null(death_col)) need_cols <- c(need_cols, death_col)
need_cols <- unique(need_cols[!vapply(need_cols, is.null, logical(1))])
miss_c <- setdiff(need_cols, names(dat))
if (length(miss_c)) .re_stop("MS_MISSING_COLUMNS", paste(miss_c, collapse = ", "))

dat[[group]] <- factor(dat[[group]])
lv <- levels(dat[[group]])
if (length(lv) < 2) {
  .re_stop("MS_INVALID_PARAMETER", sprintf("--group '%s' has only one level.", group))
}
reference <- chr_opt("reference", lv[1])
if (!reference %in% lv) {
  .re_stop("MS_INVALID_PARAMETER",
           sprintf("--reference '%s' is not a level of %s (levels: %s).", reference, group,
                   paste(lv, collapse = ", ")))
}
dat[[group]] <- stats::relevel(dat[[group]], ref = reference)
lv <- levels(dat[[group]])

time_unit <- chr_opt("time-unit", "days")
tuy <- re_time_unit_years(time_unit)
per <- num_opt("per", 1000)
if (!is.finite(per) || per <= 0) .re_stop("MS_INVALID_PARAMETER", "--per must be a positive number.")

# ------------------------------------------------------- reshape (C-1d) ------

keep <- unique(c(group, covariates, if (!is.null(death_col)) death_col))
reshape_note <- list()
long <- NULL; wide <- NULL; subj <- NULL

if (identical(data_form, "long")) {
  long <- dat
  names(long)[names(long) == opt[["start"]]] <- "start"
  names(long)[names(long) == opt[["stop"]]] <- "stop"
  names(long)[names(long) == opt[["event"]]] <- "event"
  long$enum <- re_event_order(long, id_col, "start")
} else if (identical(data_form, "wide")) {
  long <- re_wide_to_long(dat, id_col, opt[["time"]], opt[["event"]], opt[["enum"]], keep = keep)
  reshape_note <- list(what = "the wide-to-long (WLW to Andersen-Gill) reshape",
                       total_followup = re_total_followup_long(long))
} else {
  subj <- data.frame(.id = dat[[id_col]],
                     n_events = as.numeric(dat[[opt[["n-events"]]]]),
                     followup = as.numeric(dat[[opt[["followup"]]]]),
                     stringsAsFactors = FALSE)
  names(subj)[1] <- id_col
  subj <- cbind(subj, dat[, keep, drop = FALSE])
}

if (!is.null(long)) {
  subj <- re_subject_frame(long, id_col, "start", "stop", "event", keep = keep)
  if (!length(reshape_note)) {
    reshape_note <- list(what = "the per-subject aggregation",
                         total_followup = re_total_followup_long(long))
  }
}

# --terminal-event composite folds the terminal event into the recurrent process
n_terminal <- 0L
if (!is.null(death_col) && !is.null(long)) {
  n_terminal <- sum(tapply(as.numeric(long[[death_col]]), as.character(long[[id_col]]), max) == 1)
}
if (identical(terminal_event, "composite")) {
  if (is.null(death_col)) {
    .re_stop("MS_INVALID_PARAMETER",
             "--terminal-event composite needs --death: the terminal event has to be in the data to be folded into the endpoint.")
  }
  if (is.null(long)) {
    .re_stop("MS_INVALID_PARAMETER",
             "--terminal-event composite needs the long or wide data shape; a per-subject count table has no event times to fold into.")
  }
  before <- re_total_followup_long(long)
  sp <- split(seq_len(nrow(long)), as.character(long[[id_col]]))
  for (idx in sp) {
    o <- idx[order(long$stop[idx])]
    lastr <- o[length(o)]
    if (as.numeric(long[[death_col]][lastr]) == 1 && long$event[lastr] == 0) {
      long$event[lastr] <- 1
    }
  }
  re_assert_followup(before, re_total_followup_long(long),
                     "folding the terminal event into the endpoint")
  subj <- re_subject_frame(long, id_col, "start", "stop", "event", keep = keep)
}

if (identical(terminal_event, "joint_frailty") && is.null(death_col)) {
  .re_stop("MS_INVALID_PARAMETER",
           "--terminal-event joint_frailty needs --death: the joint model estimates a hazard for the terminal event too.")
}

# ------------------------------------------------------------- estimators ----

estimator_user_set <- !is.null(opt[["estimator"]])
estimator <- chr_opt("estimator", re_default_estimator(specialty, data_form))
if (!estimator %in% RE_ESTIMATORS) {
  .re_stop("MS_INVALID_PARAMETER",
           sprintf("--estimator must be one of %s.", paste(RE_ESTIMATORS, collapse = ", ")))
}
if (identical(specialty, "respiratory") && !identical(estimator, "negbin")) {
  .re_warn("MS_SPECIALTY_DEFAULT_OVERRIDDEN", sprintf(paste0(
    "--specialty respiratory with --estimator %s. Ten of the eleven respiratory exemplars use a negative ",
    "binomial annualised rate and none of them uses a second estimator; the override is accepted and ",
    "recorded, but the Methods draft will not be able to cite the field's convention for it."), estimator))
}
if (identical(terminal_event, "joint_frailty") && !identical(estimator, "joint-frailty")) {
  # not an error: 38581389 fits a negative binomial as the primary analysis and
  # the joint frailty model as the prespecified sensitivity analysis
  extra_joint <- TRUE
} else {
  extra_joint <- FALSE
}
also <- re_csv_list(chr_opt("also", ""))
bad_also <- setdiff(also, RE_ESTIMATORS)
if (length(bad_also)) {
  .re_stop("MS_INVALID_PARAMETER",
           sprintf("--also contains unknown estimator(s): %s.", paste(bad_also, collapse = ", ")))
}
if (flag_on("sensitivity")) {
  alt <- switch(specialty, respiratory = "ag", cardiology = "lwyy",
                nephrology = "negbin", "negbin")
  if (identical(alt, estimator)) alt <- if (identical(estimator, "negbin")) "lwyy" else "negbin"
  also <- unique(c(also, alt))
}
also <- setdiff(unique(also), estimator)
if (extra_joint) also <- unique(c(also, "joint-frailty"))

count_only <- identical(data_form, "count")
if (count_only) {
  bad <- setdiff(c(estimator, also), "negbin")
  if (length(bad)) {
    .re_stop("MS_INVALID_PARAMETER", sprintf(paste0(
      "the per-subject count shape carries no event times, so %s cannot be fitted from it. Supply the long ",
      "(--start/--stop/--event) or wide (--time/--enum) shape, or use --estimator negbin."),
      paste(bad, collapse = ", ")))
  }
}

want_wlw <- flag_on("wlw") || identical(estimator, "wlw") || "wlw" %in% also
if (want_wlw && count_only) {
  .re_stop("MS_INVALID_PARAMETER",
           "the Wei-Lin-Weissfeld model needs event times; it cannot be fitted from a per-subject count table.")
}

# ------------------------------------------------------------------ labels ---

outcome_label <- chr_opt("outcome-label",
                         if (!is.null(opt[["event"]])) re_label(labels, opt[["event"]])
                         else re_label(labels, "event", "the outcome"))
outcome_plural <- chr_opt("outcome-plural", sprintf("%ss", outcome_label))
# The in-sentence forms of the label. re_lower_label() demotes a sentence-cased
# ordinary word and leaves an acronym alone, so --outcome-label "COPD
# exacerbation" survives as "COPD exacerbation" rather than becoming "copd
# exacerbation" on every reader-facing surface (PACK T-5's source prints "severe
# COPD exacerbation events" verbatim). Sentence-initial capitals are put back by
# .re_ucfirst() where a surface needs one.
event_noun <- re_lower_label(outcome_label)
event_noun_plural <- re_lower_label(outcome_plural)
group_label <- re_label(labels, group)
missing_labels <- character(0)
for (cl in c(group, covariates, opt[["event"]], death_col)) {
  if (!is.null(cl) && nzchar(cl) && !cl %in% names(labels)) missing_labels <- c(missing_labels, cl)
}
arm_label <- function(l) re_label(labels, sprintf("%s:%s", group, l), l)
arms <- data.frame(level = lv,
                   label = vapply(lv, arm_label, character(1)),
                   n = vapply(lv, function(l) sum(as.character(subj[[group]]) == l), numeric(1)),
                   stringsAsFactors = FALSE)

# ================================================================== fitting ===

res <- list(
  specialty = specialty, estimator = estimator, estimator_user_set = estimator_user_set,
  terminal_event = terminal_event, has_terminal_event = !is.null(death_col) && n_terminal > 0,
  # W-4(c) can only be written about an event that was ascertained: without a
  # --death column the terminal event was never observed, and the drafts must not
  # report a count of it.
  terminal_observed = !is.null(death_col),
  n_terminal = n_terminal, terminal_label = if (is.null(death_col)) "death"
  else re_lower_label(re_label(labels, death_col, "death")),
  events_released = events_released, data_form = data_form, reshape = reshape_note,
  group = group, group_label = group_label, reference = reference, arms = arms,
  covariates = covariates,
  labels = labels, alpha = alpha, per = per, time_unit = time_unit,
  rate_time_label = "years",
  time_axis_label = if (identical(time_unit, "days")) "Study day"
  else sprintf("Time since study entry (%s)", time_unit),
  outcome_label = outcome_label, outcome_family = outcome_plural,
  event_noun = event_noun, event_noun_plural = event_noun_plural,
  period_label = chr_opt("period-label", "study period"),
  subj = subj, strobe = !flag_on("no-strobe"),
  prior_event_covariate = flag_on("prior-event-covariate"),
  covariate_phrase = if (length(covariates))
    sprintf(" adjusted for %s", paste(vapply(covariates, function(k) re_label(labels, k),
                                             character(1)), collapse = ", ")) else "",
  missing_labels = unique(missing_labels))

res$event_account <- re_event_account(subj)
res$total_followup <- sum(subj$followup) / tuy
res$followup_uncensored <- res$event_account$n_with_recurrence > 0 ||
  (!is.null(long) && any(long$enum > 1))

# ---- the fitters, one per estimator name, all sharing one covariate set ------

fit_one <- function(name) {
  switch(name,
    negbin = re_fit_negbin(subj, group, covariates, alpha),
    ag = re_fit_ag(long, id_col, "start", "stop", "event", group, covariates, alpha,
                   prior_event_covariate = res$prior_event_covariate),
    lwyy = re_fit_lwyy(long, id_col, "start", "stop", "event", group, covariates, alpha),
    `pwp-total` = re_fit_pwp(long, id_col, "start", "stop", "event", group, covariates,
                             alpha, "total"),
    `pwp-gap` = re_fit_pwp(long, id_col, "start", "stop", "event", group, covariates,
                           alpha, "gap"),
    wlw = NULL,
    `joint-frailty` = re_fit_joint(long, id_col, "start", "stop", "event", death_col,
                                   group, covariates, alpha = alpha,
                                   hazard = chr_opt("frailty-hazard", "Weibull")),
    NULL)
}

group_terms <- paste0(group, lv[-1])
pick_group_row <- function(tidy) {
  r <- tidy[tidy$term %in% group_terms, , drop = FALSE]
  if (!nrow(r)) return(NULL)
  r[1, , drop = FALSE]
}

fits <- list()
estimators_fitted <- character(0)
if (!identical(events_released, "first")) {
  primary <- if (identical(estimator, "wlw")) NULL else fit_one(estimator)
  if (!is.null(primary)) {
    fits[[estimator]] <- primary
    estimators_fitted <- c(estimators_fitted, estimator)
  }
  for (a in also) {
    if (identical(a, "wlw")) next
    f <- try(fit_one(a), silent = TRUE)
    if (inherits(f, "try-error")) {
      .re_warn("MS_ENGINE_OUTPUT",
               sprintf("the %s did not converge on this data and was dropped from the sensitivity set.",
                       re_model_name(a)))
      next
    }
    fits[[a]] <- f
    estimators_fitted <- c(estimators_fitted, a)
  }
}
res$estimators_fitted <- estimators_fitted
res$negbin <- fits[["negbin"]]
res$joint <- fits[["joint-frailty"]]
res$pwp <- fits[["pwp-total"]] %||% fits[["pwp-gap"]]

# audit-0902 F-1: a model that stopped rather than converged is not a result.
# re_fit_joint() reads frailtypack's own istop and carries the verdict out with
# the fit; everything downstream (the T-4 table, the W-10 sensitivity sentence,
# the joint-frailty paragraph in the Results, the shared effect table and the
# QC ledger) reads THIS one field, so a withheld block can never be withheld in
# one place and released in another.
res$nonconverged_models <- character(0)
res$nonconverged_codes <- list()
if (!is.null(fits[["joint-frailty"]]) && !isTRUE(fits[["joint-frailty"]]$converged)) {
  res$nonconverged_models <- "joint-frailty"
  res$nonconverged_codes <- stats::setNames(
    list(list(package = "frailtypack", code = fits[["joint-frailty"]]$istop)), "joint-frailty")
}

if (identical(estimator, "wlw")) {
  # WLW is the by-order table, not a single total-event summary; the main
  # dual-block table still needs one number, so LWYY supplies it and both are
  # reported (W-10) rather than one being silently substituted for the other.
  if (!identical(events_released, "first")) {
    fits[["lwyy"]] <- fit_one("lwyy")
    estimators_fitted <- unique(c(estimators_fitted, "lwyy"))
    res$estimators_fitted <- estimators_fitted
  }
}

primary_name <- if (identical(estimator, "wlw")) "lwyy" else estimator
# audit-0902 F-1: withholding a non-converged block only works while there is
# something else to carry the headline. If the non-converged model IS the
# primary estimator, the run stops instead.
re_assert_primary_converged(primary_name, res$nonconverged_models, res$nonconverged_codes)
res$effect_name <- re_effect_name(primary_name)
res$total_row <- if (is.null(fits[[primary_name]])) NULL else {
  tt <- fits[[primary_name]]
  if (!is.null(tt$tidy)) pick_group_row(tt$tidy) else
    pick_group_row(tt$rows[tt$rows$block == "recurrent", , drop = FALSE])
}
res$effect_by_level <- list()
if (!is.null(fits[[primary_name]])) {
  tt <- fits[[primary_name]]
  td <- if (!is.null(tt$tidy)) tt$tidy else tt$rows[tt$rows$block == "recurrent", , drop = FALSE]
  for (i in seq_along(lv[-1])) {
    r <- td[td$term == group_terms[i], , drop = FALSE]
    if (nrow(r)) res$effect_by_level[[lv[-1][i]]] <- r[1, , drop = FALSE]
  }
}
res$sensitivity_rows <- list()
for (a in setdiff(estimators_fitted, primary_name)) {
  # A non-converged estimator is not an "alternative estimator of the same
  # quantity": W-10's rule that both numbers go in, with the reason they
  # differ, is what forced the degenerate joint-frailty HR into the drafted
  # Results in audit-0902 F-1. The rule applies to estimates; this is not one.
  if (a %in% (res$nonconverged_models %||% character(0))) next
  tt <- fits[[a]]
  td <- if (!is.null(tt$tidy)) tt$tidy else tt$rows[tt$rows$block == "recurrent", , drop = FALSE]
  r <- pick_group_row(td)
  if (!is.null(r)) res$sensitivity_rows[[a]] <- r
}

# ---- first event -------------------------------------------------------------

if (!identical(events_released, "total") && !count_only) {
  fe_fit <- re_fit_first(long, id_col, "start", "stop", "event", group, covariates, alpha)
  res$first <- fe_fit
  res$first_row <- pick_group_row(fe_fit$tidy)
  res$first_curve <- re_first_cuminc(fe_fit$data, group, alpha)
  if (!is.null(fe_fit$ph)) {
    tb <- fe_fit$ph$table
    res$ph_test <- list(p_value = as.numeric(tb[nrow(tb), "p"]))
  }
  fe <- fe_fit$data
  res$first_counts <- do.call(rbind, lapply(lv, function(l) {
    s <- fe[as.character(fe[[group]]) == l, , drop = FALSE]
    py <- sum(s$time) / tuy
    n <- sum(s$event)
    data.frame(level = l, n_with_event = n, person_time = py,
               rate = per * n / py, stringsAsFactors = FALSE)
  }))
  sf <- res$first_curve$fit
  med <- tryCatch(summary(sf)$table, error = function(e) NULL)
  res$median_first <- vapply(seq_along(lv), function(i) {
    if (is.null(med) || !is.matrix(med)) return("NE")
    # the interval columns are named for the level that was requested
    # ("0.95LCL" / "0.99LCL"), so they are found by suffix, not by literal name
    r <- med[i, , drop = TRUE]
    nm <- names(r)
    lci <- nm[grepl("LCL$", nm)][1]; uci <- nm[grepl("UCL$", nm)][1]
    m <- r[["median"]]
    lo <- if (!is.na(lci)) r[[lci]] else NA_real_
    hi <- if (!is.na(uci)) r[[uci]] else NA_real_
    if (!is.finite(m)) return("NE")
    sprintf("%s (%s%s%s)", re_fmt_num(m / tuy, 1, fmt$thousands, fmt$minus),
            if (is.finite(lo)) re_fmt_num(lo / tuy, 1, fmt$thousands, fmt$minus) else "NE",
            fmt$ci_sep,
            if (is.finite(hi)) re_fmt_num(hi / tuy, 1, fmt$thousands, fmt$minus) else "NE")
  }, character(1))
} else {
  res$first <- NULL; res$first_row <- NULL
}

# ---- total-event counts and adjusted rates -----------------------------------

res$total_counts <- do.call(rbind, lapply(lv, function(l) {
  s <- subj[as.character(subj[[group]]) == l, , drop = FALSE]
  py <- sum(s$followup) / tuy
  data.frame(level = l, n_events = sum(s$n_events), person_time = py,
             rate = per * sum(s$n_events) / py, stringsAsFactors = FALSE)
}))
res$total_rate_adjusted <- FALSE
res$annual_rate <- res$total_counts$rate / per
res$annual_rate_low <- rep(NA_real_, nrow(arms))
res$annual_rate_high <- rep(NA_real_, nrow(arms))
if (!is.null(res$negbin)) {
  ar <- re_adjusted_rates(res$negbin, subj, group, per = 1, time_unit_years = tuy,
                          alpha = alpha)
  ar <- ar[match(lv, ar$level), , drop = FALSE]
  if (all(is.finite(ar$adjusted_rate))) {
    res$total_rate_adjusted <- TRUE
    res$annual_rate <- ar$adjusted_rate
    res$annual_rate_low <- ar$ci_low
    res$annual_rate_high <- ar$ci_high
    res$total_counts$rate <- res$annual_rate * per
  }
}
if (!isTRUE(res$total_rate_adjusted)) {
  # observed rates keep their exact Poisson interval; the point estimate and the
  # interval always come from the same place
  cr <- re_crude_rate(res$total_counts$n_events, res$total_counts$person_time, alpha, 1)
  res$annual_rate_low <- cr$rate_low
  res$annual_rate_high <- cr$rate_high
}

res$count_table <- re_count_table(subj, group, reference, alpha, per, tuy)

# ---- Wei-Lin-Weissfeld -------------------------------------------------------

if (want_wlw) {
  k_max <- num_opt("wlw-orders", min(4, max(1, res$event_account$max_events)))
  # A by-event-order table follows each participant only as far as event order K,
  # which is what a Wei-Lin-Weissfeld analysis is; the strict wide<->long
  # invariant belongs to the Andersen-Gill re-expression, not to this
  # replication. Adding follow-up is still refused (see re_long_to_wide).
  wide <- re_long_to_wide(long, id_col, "start", "stop", "event", k_max = k_max, keep = keep,
                          invariance = "non-increasing")
  res$wlw <- re_fit_wlw(wide, id_col, "time", "event", group, covariates, "enum", alpha)
  res$wide <- wide
  # audit-0902 F-10: MS_WLW_FOLLOWUP_TRUNCATED is a documented, intended
  # carve-out with real numbers in it, and it used to exist only as transient
  # console text. The numbers travel here so RE-24 can put the same carve-out on
  # the permanent record the SKILL.md tells the reader to open.
  .fu_before <- attr(wide, "followup_before"); .fu_after <- attr(wide, "followup_after")
  res$wlw_truncation <- list(
    k_max = attr(wide, "k_max"),
    n_beyond_k = attr(wide, "n_beyond_k") %||% 0L,
    n_truncated = attr(wide, "n_truncated") %||% 0L,
    followup_before = .fu_before, followup_after = .fu_after,
    followup_lost = if (is.finite(.fu_before) && is.finite(.fu_after)) .fu_before - .fu_after else NA_real_)
  cnt <- do.call(rbind, lapply(sort(unique(wide$enum)), function(k) {
    data.frame(order = k,
               n1 = sum(subj$n_events[as.character(subj[[group]]) == lv[1]] >= k),
               n2 = sum(subj$n_events[as.character(subj[[group]]) == lv[2]] >= k),
               stringsAsFactors = FALSE)
  }))
  res$wlw_counts <- cnt
}

# ---- mean cumulative function ------------------------------------------------

res$mcf_drawn <- FALSE
if (!flag_on("no-mcf") && !count_only) {
  use_gl <- !is.null(death_col) && n_terminal > 0 && !identical(terminal_event, "composite")
  res$mcf_estimator <- if (use_gl) "Ghosh-Lin" else "Nelson-Aalen"
  boot <- as.integer(num_opt("mcf-boot", 200))
  mcf_rows <- NULL
  for (l in lv) {
    keep_rows <- as.character(long[[group]]) == l
    d <- long[keep_rows, , drop = FALSE]
    m <- if (use_gl) {
      re_ghosh_lin(d$start, d$stop, d$event, d[[death_col]], d[[id_col]], alpha, boot, seed = as.integer(num_opt("seed", 20260828)))
    } else {
      re_mcf(d$start, d$stop, d$event, d[[id_col]], alpha)
    }
    if (!nrow(m)) next
    m$stratum <- l
    mcf_rows <- rbind(mcf_rows,
                      m[, c("stratum", "time", "mcf", "ci_low", "ci_high"), drop = FALSE])
  }
  if (!is.null(mcf_rows) && nrow(mcf_rows)) {
    res$mcf_by_arm <- mcf_rows
    res$mcf_drawn <- TRUE
  }
}

# per-subject follow-up, for the numbers-at-risk strips and the cumulative count
res$fu_by_subject <- data.frame(stratum = as.character(subj[[group]]),
                                fu = subj$followup, stringsAsFactors = FALSE)
if (!count_only) {
  cc <- NULL
  for (l in lv) {
    d <- long[as.character(long[[group]]) == l & long$event == 1, , drop = FALSE]
    if (!nrow(d)) next
    tt <- sort(d$stop)
    cc <- rbind(cc, data.frame(stratum = l, time = tt, n_cum = seq_along(tt),
                               stringsAsFactors = FALSE))
  }
  res$cumulative_count <- cc
}

# ---- disagreement between the two analyses (W-9) ------------------------------

if (!is.null(res$first_row) && !is.null(res$total_row)) {
  f_sig <- res$first_row$ci_low > 1 || res$first_row$ci_high < 1
  t_sig <- res$total_row$ci_low > 1 || res$total_row$ci_high < 1
  res$disagreement <- list(first_significant = f_sig, total_significant = t_sig,
                           disagree = !identical(f_sig, t_sig))
}

# ---- forest rows (F-5 / T-2) --------------------------------------------------

forest_rows <- NULL
add_row <- function(label, header, est = NA_real_, lo = NA_real_, hi = NA_real_) {
  forest_rows <<- rbind(forest_rows,
                        data.frame(label = label, is_header = header, estimate = est,
                                   ci_low = lo, ci_high = hi, stringsAsFactors = FALSE))
}
if (!is.null(res$first_row)) {
  add_row("First events", TRUE)
  add_row(res$outcome_label, FALSE, res$first_row$estimate, res$first_row$ci_low,
          res$first_row$ci_high)
}
if (!is.null(res$total_row)) {
  add_row("Recurrent events", TRUE)
  add_row(res$outcome_label, FALSE, res$total_row$estimate, res$total_row$ci_low,
          res$total_row$ci_high)
}
res$forest_rows <- forest_rows

# RE-20 counts estimates that were RELEASED; a withheld block contributes none.
res$n_estimates <- sum(!is.null(res$first_row), !is.null(res$total_row)) +
  length(res$sensitivity_rows) +
  (if (!is.null(res$wlw)) nrow(res$wlw$rows) else 0) +
  (if (!is.null(res$joint) && re_model_converged(res, "joint-frailty")) nrow(res$joint$rows) else 0)

# ================================================================== output ====

tab_dir <- re_mkdir(outdir, "tables")
fig_dir <- re_mkdir(outdir, "figures")
drf_dir <- re_mkdir(outdir, "draft")
qc_dir <- re_mkdir(outdir, "qc")
prov_dir <- re_mkdir(outdir, "provenance")
pp <- function(dir, name) file.path(dir, sprintf("%s_%s", prefix, name))

write_tab <- function(df, stem, title) {
  re_write_csv(df, pp(tab_dir, paste0(stem, ".csv")))
  re_write_text(re_md_table(df, footnotes = attr(df, "footnotes"), title = title),
                pp(tab_dir, paste0(stem, ".md")))
}

if (identical(events_released, "both")) {
  write_tab(re_table_dual(res, fmt), "dual_block",
            sprintf("**Table 1.** First and total %s, %s versus %s.",
                    res$event_noun_plural, arms$label[2], arms$label[1]))
  write_tab(re_table_first_vs_recurrent(res, fmt), "first_vs_recurrent",
            sprintf("**Table 2.** First and recurrent %s.", res$event_noun_plural))
}
if (!identical(events_released, "first")) {
  # T-3 is a table of TOTAL events; on a first-event-only run its rate-ratio row
  # would have nothing to put in it, and an all-NA row is not a table
  write_tab(re_table_counts(res, fmt), "recurrent_counts",
            sprintf("**Table 3.** Recurrent %s by %s.", res$event_noun_plural, group_label))
}
if (!is.null(res$total_row)) {
  write_tab(re_table_annualised(res, fmt), "annualized_rate",
            sprintf("**Table 4.** Annualized rate of %s.", res$event_noun_plural))
}
if (!is.null(res$wlw)) {
  write_tab(re_table_wlw(res, fmt), "wlw_by_order",
            sprintf("**Table 5.** Time to %s by number of events.", res$event_noun))
}
if (!is.null(res$joint)) {
  write_tab(re_table_joint(res, fmt), "joint_frailty",
            sprintf("**Table 6.** Joint frailty model for recurrent %s and %s.",
                    res$event_noun_plural, res$terminal_label))
}

# shared effect-table schema
et <- NULL
push_et <- function(row, aid, etype, note) {
  if (is.null(row)) return(invisible(NULL))
  et <<- add_effect_rows(et, term = row$term[1], analysis_id = aid, effect_type = etype,
                         estimate = row$estimate[1], ci_low = row$ci_low[1],
                         ci_high = row$ci_high[1], ci_level = 1 - alpha,
                         p_value = row$p_value[1],
                         n_unweighted = as.integer(row$n_unweighted[1] %||% NA_integer_),
                         n_events = as.integer(row$n_events[1] %||% NA_integer_),
                         weighted = FALSE, notes = note, validate = FALSE)
}
push_et(res$first_row, "first_event", "HR", "Time to first event (Cox)")
push_et(res$total_row, "total_events", re_effect_abbrev(primary_name), re_model_name(primary_name))
for (a in names(res$sensitivity_rows)) {
  push_et(res$sensitivity_rows[[a]], sprintf("total_events_%s", a), re_effect_abbrev(a),
          re_model_name(a))
}
if (!is.null(res$wlw)) {
  for (i in seq_len(nrow(res$wlw$rows))) {
    push_et(res$wlw$rows[i, , drop = FALSE], "wlw_by_order", "HR",
            sprintf("Wei-Lin-Weissfeld, event order %g%s", res$wlw$rows$order[i],
                    if (isTRUE(res$wlw$rows$fitted[i])) ""
                    else " (no events at this order; not estimable)"))
  }
}
ms_flow_counts(length(unique(dat[[id_col]])), nrow(subj), "subject_set", unit = "unique subjects")
.re_flow_subjects <- function(row) {
  aid <- as.character(row$analysis_id)
  identical(aid, "first_event") || grepl("negbin|joint-frailty", aid) ||
    (identical(aid, "total_events") && estimator %in% c("negbin", "joint-frailty"))
}
ms_flow_effects(et, function(row) {
  if (.re_flow_subjects(row)) length(unique(dat[[id_col]]))
  else if (identical(as.character(row$analysis_id), "wlw_by_order")) nrow(wide)
  else nrow(long)
}, function(row) {
  if (.re_flow_subjects(row)) "unique subjects" else "model counting-process intervals (not unique subjects)"
})
if (!is.null(et)) re_write_csv(et, pp(tab_dir, "effect_table.csv"))
re_write_csv(res$event_account$distribution, pp(tab_dir, "event_distribution.csv"))

# ------------------------------------------------------------------ figures ---

figs <- list()
try_fig <- function(name, path, expr) {
  ok <- tryCatch(expr, error = function(e) { .re_warn("MS_FIGURE_FAILED",
    sprintf("%s could not be drawn: %s", name, conditionMessage(e))); FALSE })
  if (isTRUE(ok) && file.exists(path)) figs[[name]] <<- path
  invisible(NULL)
}
if (identical(events_released, "both") && isTRUE(res$mcf_drawn) && !is.null(res$first_curve)) {
  p <- pp(fig_dir, "dual_panel.png")
  try_fig("dual", p, re_fig_dual_panel(res, p, fmt))
}
if (isTRUE(res$mcf_drawn)) {
  p <- pp(fig_dir, if (identical(res$mcf_estimator, "Ghosh-Lin")) "ghosh_lin.png" else "mcf.png")
  try_fig("mcf", p, re_fig_mcf(res, p, fmt))
}
if (!is.null(res$forest_rows) && nrow(res$forest_rows)) {
  p <- pp(fig_dir, "dual_forest.png")
  try_fig("forest", p, re_fig_dual_forest(res, p, fmt))
}
if (!is.null(res$total_row)) {
  p <- pp(fig_dir, "annualized_rate.png")
  try_fig("rate_bar", p, re_fig_rate_bar(res, p, fmt))
}
p <- pp(fig_dir, "event_distribution.png")
try_fig("distribution", p, re_fig_event_distribution(res, p, fmt))

# ------------------------------------------------------------------- drafts ---

re_write_text(re_draft_methods(res, fmt), pp(drf_dir, "methods.md"))
re_write_text(re_draft_results(res, fmt), pp(drf_dir, "results.md"))
re_write_text(re_draft_limitations(res), pp(drf_dir, "limitations.md"))
re_write_text(re_draft_legends(res, figs), pp(drf_dir, "figure_legends.md"))
re_write_text(re_draft_abstract_lines(res, fmt), pp(drf_dir, "abstract.md"))
re_write_text(re_draft_table_shells(res), pp(drf_dir, "table_shells.md"))

# ----------------------------------------------------------------------- qc ---

qc <- re_run_qc(res)
re_write_csv(qc, pp(qc_dir, "qc.csv"))
re_write_text(re_qc_markdown(qc), pp(qc_dir, "qc.md"))
diag <- data.frame(
  item = c("data form", "primary estimator", "effect measure", "terminal event",
           "events released", "subjects", "events", "total follow-up (years)",
           "alpha", "ci separator", "p style", "mcf estimator", "overdispersion"),
  value = c(data_form, re_model_name(primary_name), res$effect_name, terminal_event,
            events_released, as.character(res$event_account$n_subjects),
            as.character(res$event_account$n_events),
            sprintf("%.4f", res$total_followup), as.character(alpha),
            chr_opt("ci-sep", "hyphen"), fmt$p_style,
            if (isTRUE(res$mcf_drawn)) res$mcf_estimator else "not drawn",
            if (is.null(res$negbin)) "NA" else sprintf("%.6f", res$negbin$overdispersion)),
  stringsAsFactors = FALSE)
re_write_csv(diag, pp(qc_dir, "diagnostics.csv"))

# --------------------------------------------------------------- provenance ---

prov <- list(
  module = "recurrent-events", data_form = data_form, specialty = specialty,
  estimator = estimator, primary_estimator = primary_name,
  estimators_fitted = estimators_fitted, effect_name = res$effect_name,
  terminal_event = terminal_event, n_terminal = n_terminal,
  events_released = events_released, reshape = reshape_note,
  total_followup_years = res$total_followup, event_account = res$event_account,
  arms = arms, first = res$first_row, total = res$total_row,
  sensitivity = res$sensitivity_rows, count_table = res$count_table,
  wlw = if (is.null(res$wlw)) NULL else list(rows = res$wlw$rows,
                                             consistency = res$wlw$consistency),
  joint = if (is.null(res$joint)) NULL else list(rows = res$joint$rows,
                                                 parameters = res$joint$parameters,
                                                 hazard = res$joint$hazard,
                                                 # audit-0902 F-1: the machine payload has to
                                                 # carry the verdict too, or a wrapper reading
                                                 # results.json re-releases what the tables and
                                                 # drafts withheld.
                                                 converged = isTRUE(res$joint$converged),
                                                 istop = res$joint$istop),
  nonconverged_models = res$nonconverged_models %||% character(0),
  negbin = if (is.null(res$negbin)) NULL else list(theta = res$negbin$theta,
                                                   overdispersion = res$negbin$overdispersion,
                                                   lr_vs_poisson = res$negbin$lr_vs_poisson),
  mcf_estimator = if (isTRUE(res$mcf_drawn)) res$mcf_estimator else NULL,
  disagreement = res$disagreement, qc = qc, figures = names(figs),
  input_file = opt[["data"]], input_rows = nrow(dat),
  r_version = as.character(getRversion()),
  executed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(prov, auto_unbox = TRUE, digits = NA, null = "null",
                              na = "null", pretty = TRUE),
             pp(prov_dir, "results.json"))
}
resolved <- opt[order(names(opt))]
writeLines(c("# resolved options (replayable with --spec)",
             vapply(names(resolved), function(k)
               sprintf("%s: %s", gsub("-", "_", k), as.character(resolved[[k]])), character(1)),
             sprintf("data_form_resolved: %s", data_form),
             sprintf("estimator_resolved: %s", estimator)),
           pp(prov_dir, "resolved_spec.yml"))
writeLines(utils::capture.output(utils::sessionInfo()), pp(prov_dir, "session_info.txt"))

n_fail <- sum(qc$status == "fail")
cat(sprintf("recurrent-events: %s complete. %d table file(s), %d figure(s), %d QC flag(s).\n",
            re_model_name(primary_name), length(list.files(tab_dir)), length(figs), n_fail))
# audit-0902 F-1: the count on its own was printed one line below a typed
# convergence warning and read as "nothing to see here". A flagged run names the
# rules and points at the file, so the count cannot be skimmed past.
if (n_fail > 0) {
  cat(sprintf("Read qc/%s_qc.md first -- %d rule(s) flagged: %s.\n", prefix, n_fail,
              paste(qc$code[qc$status == "fail"], collapse = ", ")))
}
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
