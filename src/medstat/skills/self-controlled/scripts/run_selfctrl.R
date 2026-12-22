#!/usr/bin/env Rscript
# run_selfctrl.R -- one-command workflow for the self-controlled design family:
# self-controlled case series (standard, semi-parametric, and the two
# event-dependent corrections), self-controlled risk interval, and
# case-crossover (individual-level conditional logistic, or aggregated counts
# through conditional Poisson with a mandatory overdispersion pre-check).
#
# Spec: acceptance/exemplars/self-controlled/PACK.md (S1-frozen).
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_selfctrl.R --data cases.csv --id case --obs-start sta \
#     --obs-end end --event itp --exposure mmr --risk-window 0-42 \
#     --risk-split 0,15,29 --no-pre-exposure-window --day0 include \
#     --age-groups 427,488,549,610,671 --no-season-adjust \
#     --labels "mmr=MMR vaccination;itp=Idiopathic thrombocytopenic purpura" \
#     --outdir out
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
  source(file.path(shared, "forest.R"))
  source(file.path(here, "selfctrl_core.R"))
  source(file.path(here, "selfctrl_qc.R"))
  source(file.path(here, "selfctrl_report.R"))
  # attached, not just namespaced: clogit() builds and evaluates a coxph() call
  # by name, and strata() has to resolve inside the model frame
  library(survival)
}))

USAGE <- "
Self-controlled designs (medstat / self-controlled skill)

  SCCS   -- the whole observation period; risk windows vs all remaining time
  SCRI   -- a fixed risk interval vs a fixed control interval around one exposure
  case-crossover -- case days vs self-matched control days

Required
  --data PATH                 CSV, RDS or Stata .dta
  --labels PATH|'a=A;b=B'     reader-facing labels (mandatory)
  --outdir PATH               output directory

Route selection
  --design auto|sccs|sccs-modified|scri|case-crossover      (default auto)
                              auto routes from the columns you supplied; see
                              references/design-choice.md for the routing table.

SCCS / SCRI columns
  --id NAME                   one identifier per case
  --obs-start NAME            start of the observation period, on the analysis clock
  --obs-end NAME              end of the observation period
  --event NAME                event time on the same clock
  --exposure NAME[,NAME2,..]  exposure start time(s); more than one column means
                              more than one dose of the same exposure
  --exposure-end NAME         optional observed end of a variable-length exposure
                              (overrides the risk-window end)
  --censor NAME               censoring indicator, required by
                              --event-dependent observation

Risk windows (all in days relative to the exposure day; day 0 = exposure day)
  --risk-window a-b           required, e.g. '1-42'
  --risk-split d1,d2,..       days on which a sub-window STARTS, on the same
                              clock as --risk-window (not offsets from its
                              start). With --risk-window 1-42, '15,29' gives
                              days 1-14, 15-28 and 29-42
                              Any day left unclaimed between two named windows
                              is given its own named row rather than folded
                              into a neighbour
  --pre-exposure-window N     fit a pre-exposure window of N days ending the day
                              before exposure. SCCS fits one by default and the
                              length is never guessed.
  --no-pre-exposure-window    state that this design does not need one
  --washout a-b               washout interval between the risk and control
                              intervals (SCRI)
  --control-window a-b        SCRI control interval; supplying it selects SCRI
  --day0 exclude|include|separate     (default exclude)

Time-trend adjustment
  --age-groups c1,c2,..       age-band cut points on the analysis clock
  --season-groups c1,c2,..    calendar/season band cut points
  --no-season-adjust          fit no calendar band
  --dob NAME                  date-of-birth column; required before a calendar
                              band can be fitted
  --semiparametric            also fit the semi-parametric age model as a
                              sensitivity analysis
  --dose-parameters shared|separate    (default shared) one parameter per dose
                              or a common parameter across doses
  --event-dependent none|exposure|observation      (default none)
  --outcome-is-death          declares the outcome blocks later exposure

case-crossover columns
  --case-date NAME            date (or day number) of the event; one row per
                              case event. Each row is its own matched set; a
                              repeated --id (several events per person) is
                              kept as the clustering unit for robust SEs
  --exposure NAME             exposure column
  --exposure-series PATH      exposure time series, joined on date (+ unit)
  --count NAME                event count per unit-period; selects the
                              aggregated conditional Poisson route
  --unit NAME                 spatial or individual unit
  --hour NAME                 hour of the event; adds hour to the strata
  --overdispersion auto|poisson|quasipoisson        (default auto) aggregated
                              route only; auto switches to quasi-Poisson when
                              the pre-check finds dispersion above 1.2
  --referent time-stratified|fixed-offset           (default time-stratified)
  --referent-offset N         days before the case day (default 14)
  --strata-extra NAME         extra matching dimension
  --covariates a,b,c          time-varying covariates in the model
  --lag N                     maximum lag; enables the distributed lag model
  --lag-df N                  df of the lag basis (default 3)
  --var-df N                  df of the exposure basis (default 2); 1 = linear
  --exposure-ref VALUE        reference exposure (default the median)
  --exposure-at VALUE         contrast exposure (default the 99th percentile)

Common
  --modifier NAME             effect modifier; released as an interaction ROR
  --doses N                   doses administered, for the attributable-risk table
  --alpha A                   two-sided alpha (default 0.05)
  --effect-label IRR|RI|OR|rate ratio   overrides the route default
  --ci-sep hyphen|to|comma|endash       (default hyphen)
  --p-style plain|jama                  (default plain)
  --thousands none|space|comma          (default none)
  --no-strobe                 suppress the reporting-guideline sentence
  --sensitivity               run the route's sensitivity menu
  --shared-forest TRUE|FALSE  use the suite's shared forest renderer (default TRUE)
  --prefix NAME               output file prefix (default selfctrl)
  --spec FILE                 replayable YAML; command-line values win
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force",
  "data", "labels", "outdir", "design", "id", "obs-start", "obs-end", "event",
  "exposure", "exposure-end", "censor", "risk-window", "risk-split",
  "pre-exposure-window", "no-pre-exposure-window", "washout", "control-window",
  "day0", "age-groups", "season-groups", "no-season-adjust", "semiparametric",
  "dose-parameters", "event-dependent", "outcome-is-death", "case-date",
  "exposure-series", "count", "unit", "hour", "referent", "referent-offset",
  "strata-extra", "covariates", "lag", "lag-df", "var-df", "exposure-ref",
  "exposure-at", "modifier", "doses", "alpha", "effect-label", "ci-sep",
  "p-style", "thousands", "no-strobe", "sensitivity", "shared-forest",
  "prefix", "spec", "help", "exposure-label", "outcome-label", "overlap-model", "dob",
  "overdispersion")

sc_read_spec <- function(path) {
  sc_require("yaml")
  if (!file.exists(path)) .sc_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .sc_stop("MS_INVALID_PARAMETER",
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
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS) {
      .sc_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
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
  for (key in c("force","no-pre-exposure-window","no-season-adjust","no-strobe")) {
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --age-groups VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --case-date VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --censor VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-sep VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --control-window VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --count VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariates VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --day0 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dob VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dose-parameters VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --doses VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --effect-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-dependent VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-at VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-end VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-series VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hour VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --id VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lag VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --lag-df VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --modifier VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-pre-exposure-window true|false  Explicit value; a bare switch means true.\n  --no-season-adjust true|false  Explicit value; a bare switch means true.\n  --no-strobe true|false  Explicit value; a bare switch means true.\n  --obs-end VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --obs-start VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-is-death VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --overdispersion VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --p-style VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --pre-exposure-window VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --referent VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --referent-offset VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --risk-split VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --risk-window VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --season-groups VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --semiparametric VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sensitivity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --shared-forest true|false  Explicit value; a bare switch means true.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --strata-extra VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --thousands VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --var-df VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --washout VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(sc_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .sc_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(sc_parse_args(sc_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "labels", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .sc_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}

chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
num_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else .sc_num(opt[[k]])
# comma-separated numeric lists (--age-groups, --season-groups, --risk-split)
# must be split BEFORE as.numeric(), or the whole string silently becomes NA
numlist_opt <- function(k, d = NULL) {
  if (is.null(opt[[k]])) return(d)
  v <- suppressWarnings(as.numeric(sc_csv_list(opt[[k]])))
  if (!length(v) || any(!is.finite(v))) {
    .sc_stop("MS_INVALID_PARAMETER",
             sprintf("--%s must be a comma-separated list of numbers; got '%s'.", k, opt[[k]]))
  }
  v
}
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

alpha <- num_opt("alpha", 0.05)
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  .sc_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
}
fmt <- list(ci_sep = sc_ci_sep(chr_opt("ci-sep", "hyphen")),
            p_style = chr_opt("p-style", "plain"),
            thousands = chr_opt("thousands", "none"))
if (!fmt$p_style %in% c("plain", "jama")) {
  .sc_stop("MS_INVALID_PARAMETER", "--p-style must be 'plain' or 'jama'.")
}
if (!fmt$thousands %in% c("none", "space", "comma")) {
  .sc_stop("MS_INVALID_PARAMETER", "--thousands must be 'none', 'space' or 'comma'.")
}
prefix <- chr_opt("prefix", "selfctrl")
outdir <- opt[["outdir"]]
ms_run_start(outdir, prefix, module = "self-controlled")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"self-controlled",outdir,prefix)
labels <- sc_read_labels(opt[["labels"]])
dat <- sc_read_data(opt[["data"]])

# ------------------------------------------------------------- V-1 routing ---

design_user_set <- !is.null(opt[["design"]]) && !identical(opt[["design"]], "auto")
design <- chr_opt("design", "auto")
if (!design %in% c("auto", "sccs", "sccs-modified", "scri", "case-crossover")) {
  .sc_stop("MS_INVALID_PARAMETER",
           "--design must be one of auto, sccs, sccs-modified, scri, case-crossover.")
}
event_dependent <- chr_opt("event-dependent", "none")
if (!event_dependent %in% c("none", "exposure", "observation")) {
  .sc_stop("MS_INVALID_PARAMETER", "--event-dependent must be none, exposure or observation.")
}
outcome_is_death <- flag_on("outcome-is-death")
if (identical(design, "auto")) {
  design <- if (!is.null(opt[["count"]]) || !is.null(opt[["case-date"]])) "case-crossover"
  else if (!is.null(opt[["control-window"]])) "scri"
  else if (outcome_is_death || identical(event_dependent, "observation")) "sccs-modified"
  else if (!is.null(opt[["obs-start"]]) && !is.null(opt[["obs-end"]])) "sccs"
  else NA_character_
  if (is.na(design)) {
    cat(USAGE)
    .sc_stop("MS_DESIGN_UNRESOLVED", paste0(
      "the supplied columns do not identify a member of the family. Supply --obs-start/--obs-end for SCCS, ",
      "--control-window for SCRI, or --case-date/--count for case-crossover; or name the route with --design."))
  }
}
if (outcome_is_death && identical(design, "sccs")) {
  .sc_stop("MS_ASSUMPTION_VIOLATED", paste0(
    "the outcome was declared a death, which precludes later exposure and ends the observation period, so the ",
    "standard SCCS assumptions A2 and A3 fail. Use --design sccs-modified (with --censor), --design scri, or ",
    "--design case-crossover."))
}
if (identical(event_dependent, "observation") && identical(design, "sccs")) design <- "sccs-modified"

# V-10 asks for the interaction-term ROR. The event-dependent corrections
# reweight the likelihood, so a product term inside them is not that quantity;
# the flag is refused up front rather than accepted and quietly dropped.
if (!is.null(opt[["modifier"]]) &&
    (identical(design, "sccs-modified") || !identical(event_dependent, "none"))) {
  .sc_stop("MS_INVALID_PARAMETER", sprintf(paste0(
    "--modifier is not available on the '%s' route%s. The event-dependent corrections reweight the ",
    "observations to a counterfactual in which the event cannot change later exposure or observation, so an ",
    "exposure-by-modifier product term in that likelihood is not the relative incidence ratio V-10 asks for. ",
    "Run each stratum as its own analysis and compare them by hand, or drop the event-dependent correction."),
    design, if (identical(event_dependent, "none")) "" else
      sprintf(" with --event-dependent %s", event_dependent)))
}

effect_label <- chr_opt("effect-label",
                        if (design %in% c("sccs", "sccs-modified", "scri")) "IRR" else "OR")

exposure_cols <- sc_csv_list(chr_opt("exposure", ""))
exposure_label <- chr_opt("exposure-label",
                          if (length(exposure_cols)) sc_label(labels, exposure_cols[1]) else "exposure")
if(ms_content_p1_active()) .ms_content_state$figure_role_inputs <- list(
  exposure_variable=if(length(exposure_cols)) exposure_cols[1] else NULL, exposure_label=exposure_label)
outcome_label <- chr_opt("outcome-label",
                         if (!is.null(opt[["event"]])) sc_label(labels, opt[["event"]])
                         else if (!is.null(opt[["count"]])) sc_label(labels, opt[["count"]])
                         else "the outcome")
missing_labels <- character(0)
for (cl in c(exposure_cols, opt[["event"]], opt[["count"]], opt[["modifier"]],
             sc_csv_list(chr_opt("covariates", "")))) {
  if (!is.null(cl) && nzchar(cl) && !cl %in% names(labels)) missing_labels <- c(missing_labels, cl)
}

# ------------------------------------------------------------ window config --

risk <- sc_parse_window(chr_opt("risk-window"), "--risk-window")
if (is.null(risk) && design != "case-crossover") {
  .sc_stop("MS_INVALID_PARAMETER", "--risk-window is required for the SCCS and SCRI routes.")
}
if (is.null(risk)) risk <- c(0, num_opt("lag", 0) %||% 0)
risk_split <- numlist_opt("risk-split", numeric(0))
if (length(risk_split)) risk_split <- sort(unique(risk_split))
pre_len <- num_opt("pre-exposure-window", NA_real_)
pre_waived <- flag_on("no-pre-exposure-window")
if (design %in% c("sccs", "sccs-modified") && !is.finite(pre_len) && !pre_waived) {
  .sc_stop("MS_PRE_WINDOW_REQUIRED", paste0(
    "SCCS fits a pre-exposure window by default and its length is never guessed. Supply ",
    "--pre-exposure-window N (A01 used 90 days; A02 derived 21 days from an event-dependence check), or pass ",
    "--no-pre-exposure-window to state that this design does not need one."))
}
pre <- if (is.finite(pre_len) && pre_len > 0) c(-pre_len, -1) else NULL
washout <- sc_parse_window(chr_opt("washout"), "--washout")
control <- sc_parse_window(chr_opt("control-window"), "--control-window")
day0 <- chr_opt("day0", "exclude")
if (!day0 %in% c("exclude", "include", "separate")) {
  .sc_stop("MS_INVALID_PARAMETER", "--day0 must be exclude, include or separate.")
}
day0_shifted <- FALSE
if (identical(day0, "separate") && risk[1] <= 0) {
  # a separately reported day of exposure cannot also be the first day of the
  # risk window (A02 analyses day 0 as its own category, then days 1 onwards)
  risk[1] <- 1
  risk_split <- risk_split[risk_split >= 1]
  day0_shifted <- TRUE
}
cfg <- sc_window_config(design = design, risk = risk, risk_split = risk_split,
                        pre = pre, washout = washout, control = control, day0 = day0)

reference_direction <- if (design %in% c("sccs", "sccs-modified")) {
  "all observation time that falls outside the risk windows"
} else if (identical(design, "scri")) {
  sprintf("a fixed control interval on days %g to %g after exposure", control[1], control[2])
} else if (identical(chr_opt("referent", "time-stratified"), "fixed-offset")) {
  sprintf("a single control day %g days before each case day", num_opt("referent-offset", 14))
} else {
  "the other days in the same month that share the case day's day of the week"
}

# ============================================================ SCCS / SCRI =====

res <- list(design = design, design_user_set = design_user_set, config = cfg,
            alpha = alpha, effect_label = effect_label,
            exposure_label = exposure_label, outcome_label = outcome_label,
            missing_labels = unique(missing_labels),
            pre_window_waived = pre_waived, event_dependent = event_dependent,
            outcome_is_death = outcome_is_death,
            reference_direction = reference_direction,
            reference_direction_written = TRUE,
            strobe = !flag_on("no-strobe"),
            # initialised here on purpose: `$` partial-matches on lists, so an
            # absent res$overlap would otherwise resolve to res$overlap_model
            overlap = list(any = FALSE, n = 0L, ids = character(0)),
            overlap_model = chr_opt("overlap-model", "three-part"))
if (!res$overlap_model %in% c("three-part", "merge")) {
  .sc_stop("MS_INVALID_PARAMETER", "--overlap-model must be 'three-part' or 'merge'.")
}

sccs_route <- design %in% c("sccs", "sccs-modified", "scri")

if (sccs_route) {
  sc_require(c("SCCS", "survival"))
  need <- c("id", "obs-start", "obs-end", "event")
  miss <- need[vapply(need, function(k) is.null(opt[[k]]), logical(1))]
  if (length(miss)) {
    .sc_stop("MS_INVALID_PARAMETER",
             sprintf("the %s route needs %s.", design, paste0("--", miss, collapse = ", ")))
  }
  if (!length(exposure_cols)) .sc_stop("MS_INVALID_PARAMETER", "--exposure is required.")
  cols <- c(opt[["id"]], opt[["obs-start"]], opt[["obs-end"]], opt[["event"]], exposure_cols)
  if (!is.null(opt[["censor"]])) cols <- c(cols, opt[["censor"]])
  miss_c <- setdiff(cols, names(dat))
  if (length(miss_c)) .sc_stop("MS_MISSING_COLUMNS", paste(miss_c, collapse = ", "))

  d <- dat
  # V-1 last row / A08: overlapping dose risk windows are a hard interlock.
  ov <- sc_detect_overlap(d[, c(opt[["id"]], exposure_cols), drop = FALSE], exposure_cols, cfg)
  res$overlap <- ov
  if (isTRUE(ov$any) && !identical(res$overlap_model, "three-part")) {
    .sc_stop("MS_OVERLAPPING_RISK_WINDOWS", sprintf(paste0(
      "%d individual(s) have a dose-2 risk window that overlaps the dose-1 risk window. Folding the overlap ",
      "into either dose overestimates that dose's relative incidence by 6.0-26.0%% (dose 1) or 7.3-34.0%% ",
      "(dose 2). Keep --overlap-model three-part, shorten the risk window, or drop the second dose."), ov$n))
  }

  n_before <- nrow(d)
  n_cases_before <- length(unique(d[[opt[["id"]]]]))
  n_day0_excluded <- 0L
  if (identical(day0, "exclude")) {
    ev <- suppressWarnings(as.numeric(d[[opt[["event"]]]]))
    hit <- rep(FALSE, nrow(d))
    for (ec in exposure_cols) {
      ex <- suppressWarnings(as.numeric(d[[ec]]))
      hit <- hit | (is.finite(ev) & is.finite(ex) & ev == ex)
    }
    n_day0_excluded <- sum(hit)
    d <- d[!hit, , drop = FALSE]
    if (!nrow(d)) .sc_stop("MS_EMPTY_DATA", "excluding day-0 events removed every case.")
  }
  res$n_day0_excluded <- n_day0_excluded
  res$n_supplied <- n_before
  # the selection flow counts CASES, because that is what the analysis counts;
  # the day-0 rule removes event records, and a case with other events survives
  # it, so the two numbers are carried separately and never conflated
  res$n_cases_supplied <- n_cases_before
  res$n_cases_after_day0 <- length(unique(d[[opt[["id"]]]]))
  res$n_cases <- res$n_cases_after_day0

  scri_mode <- identical(design, "scri")
  if (scri_mode) {
    # -------------------------------------------------------------- SCRI -----
    if (is.null(control)) {
      .sc_stop("MS_INVALID_PARAMETER", "the SCRI route needs --control-window.")
    }
    expo <- suppressWarnings(as.numeric(d[[exposure_cols[1]]]))
    evd <- suppressWarnings(as.numeric(d[[opt[["event"]]]]))
    o0 <- suppressWarnings(as.numeric(d[[opt[["obs-start"]]]]))
    o1 <- suppressWarnings(as.numeric(d[[opt[["obs-end"]]]]))
    agegrp <- numlist_opt("age-groups", NULL)
    # The schematic draws the observation period as covering every declared
    # window (F-1 is a configuration echo). If the data cannot actually reach
    # the control interval, that is a configuration error and it is said out
    # loud, not drawn as a picture that contradicts itself.
    n_short <- sum(is.finite(expo) & is.finite(o1) & o1 < expo + cfg$control[2])
    if (n_short > 0) {
      .sc_warn("MS_WINDOW_TRUNCATED", sprintf(paste0(
        "%d of %d case(s) have an observation period that ends before day %g after exposure, so their control ",
        "interval is truncated and contributes less person-time than the configuration declares. Shorten ",
        "--control-window, or check that --obs-end is on the same clock as --exposure."),
        n_short, length(expo), cfg$control[2]))
    }
    res$n_control_truncated <- n_short
    iv <- sc_scri_intervals(expo, evd, o0, o1, cfg, d[[opt[["id"]]]], age_cut = agegrp)
    res$n_dropped_no_event <- length(attr(iv, "dropped_ids"))
    res$n_cases <- length(unique(iv$id))
    # cases that contributed at least one interval: the selection flow has to
    # account for the ones whose exposure date is missing or whose risk and
    # control intervals fall outside their observation period, or the chain of
    # counts does not close
    res$n_cases_entered <- res$n_cases + res$n_dropped_no_event
    tidy <- sc_fit_scri(iv, ref_window = "control", alpha = alpha,
                        effect_type = effect_label, analysis_id = "scri_main")
    res$engine <- "conditional Poisson (exact conditional likelihood, washout excluded)"
    res$scri_intervals <- iv
    res$time_adjust_phrase <- if (is.null(agegrp)) "no time-varying covariate" else
      "age as a time-varying covariate"
    res$time_adjustment_note <- sprintf(paste0(
      "scri route: %s. Washout time is removed from the analysis rather than folded into the control ",
      "interval; %d case(s) had no event inside the retained intervals and carry no information in a ",
      "conditional likelihood."), res$time_adjust_phrase, res$n_dropped_no_event)

    wf <- sc_window_frame(cfg)
    wf <- wf[wf$role %in% c("risk", "reference") & is.finite(wf$start), , drop = FALSE]
    # one builder, used for the overall analysis and for every stratum of an
    # effect-modification analysis, so a stratified block cannot drift away from
    # the main table's column set (T-1 hard rule 3)
    scri_main_table <- function(ivx, tidyx) {
      m <- data.frame(id = wf$id, label = wf$label, start = wf$start, end = wf$end,
                      role = ifelse(wf$role == "reference", "reference", "risk"),
                      stringsAsFactors = FALSE)
      m$n_events <- vapply(m$id, function(k) sum(ivx$event[ivx$window == k]), numeric(1))
      m$person_years <- vapply(m$id, function(k) sum(ivx$len[ivx$window == k]) / 365.25, numeric(1))
      m <- cbind(m, sc_crude_rate(m$n_events, m$person_years, alpha))
      m$estimate <- NA_real_; m$ci_low <- NA_real_; m$ci_high <- NA_real_
      m$p_value <- NA_real_; m$coef <- NA_real_; m$se <- NA_real_
      if (!is.null(tidyx)) {
        for (i in seq_len(nrow(m))) {
          r <- tidyx[tidyx$term == sprintf("window%s", m$id[i]), , drop = FALSE]
          if (nrow(r)) {
            m$estimate[i] <- r$estimate[1]; m$ci_low[i] <- r$ci_low[1]
            m$ci_high[i] <- r$ci_high[1]; m$p_value[i] <- r$p_value[1]
            m$coef[i] <- r$coef[1]; m$se[i] <- r$se[1]
          }
        }
      }
      sp <- m$id[m$role == "risk" & is.finite(m$n_events) & m$n_events < SC_MIN_EVENTS]
      for (sname in sp) {
        i <- which(m$id == sname)
        m$estimate[i] <- NA_real_; m$ci_low[i] <- NA_real_
        m$ci_high[i] <- NA_real_; m$p_value[i] <- NA_real_
      }
      m$n_unweighted <- nrow(ivx)
      attr(m, "suppressed_windows") <- as.character(sp)
      m
    }
    main <- scri_main_table(iv, tidy)
    n_win <- sum(main$role == "risk")
    res$suppressed_windows <- attr(main, "suppressed_windows")
    res$main_table <- main
    res$tidy <- tidy
    res$fit_converged <- TRUE  # sc_fit_scri() already typed-refuses a bad fit
    res$n_tests <- as.integer(n_win)
    drug_col <- "window"

    # ---- effect modification on the SCRI route (T-1 hard rule 3 + V-10) ------
    mod_col <- chr_opt("modifier", NULL)
    if (!is.null(mod_col)) {
      if (!mod_col %in% names(d)) {
        .sc_stop("MS_MISSING_COLUMNS",
                 sprintf("--modifier names a column that is not in the data: %s.", mod_col))
      }
      mv_all <- factor(d[[mod_col]])
      lvls <- levels(mv_all)
      if (length(lvls) != 2) {
        .sc_stop("MS_INVALID_PARAMETER", sprintf(paste0(
          "--modifier must name a column with exactly two levels on this route; '%s' has %d (%s). ",
          "The relative incidence ratio V-10 asks for is a two-group contrast."),
          mod_col, length(lvls), paste(lvls, collapse = ", ")))
      }
      mod_label <- sc_label(labels, mod_col)
      iv$.sc_mod <- factor(mv_all[match(iv$id, as.character(d[[opt[["id"]]]]))], levels = lvls)
      strat_rows <- list()
      for (lv in lvls) {
        ivx <- iv[!is.na(iv$.sc_mod) & iv$.sc_mod == lv, , drop = FALSE]
        tdx <- if (nrow(ivx)) tryCatch(
          sc_fit_scri(ivx, ref_window = "control", alpha = alpha,
                      effect_type = effect_label, analysis_id = "scri_stratum"),
          error = function(e) NULL) else NULL
        if (is.null(tdx)) {
          .sc_warn("MS_ENGINE_OUTPUT", sprintf(
            "the '%s' stratum of --modifier %s did not converge; it is reported as NA.", lv, mod_col))
        }
        tb <- scri_main_table(if (nrow(ivx)) ivx else iv[0, , drop = FALSE], tdx)
        tb$stratum <- lv
        tb$stratum_label <- sprintf("%s: %s", mod_label, lv)
        strat_rows[[lv]] <- tb
      }
      strata_windows <- do.call(rbind, strat_rows)
      rownames(strata_windows) <- NULL
      # the interaction term: with the individual as the stratum the modifier's
      # own main effect is absorbed, so window x modifier is exactly the relative
      # incidence ratio V-10 asks for
      ivi <- iv[!is.na(iv$.sc_mod), , drop = FALSE]
      ror_rows <- NULL; ror_primary <- NULL
      if (nrow(ivi)) {
        ivi$window <- stats::relevel(factor(ivi$window), ref = "control")
        rhs_i <- "window * .sc_mod"
        if (!all(is.na(ivi$age_band)) && length(unique(ivi$age_band[!is.na(ivi$age_band)])) > 1) {
          ivi$age_band <- factor(ivi$age_band)
          rhs_i <- paste(rhs_i, "age_band", sep = " + ")
        }
        mi <- tryCatch(survival::coxph(stats::as.formula(sprintf(
          "survival::Surv(rep(1, nrow(ivi)), event) ~ %s + strata(id) + offset(log(len))", rhs_i)),
          data = ivi, method = "exact"), error = function(e) NULL)
        if (!is.null(mi)) {
          cmi <- summary(mi)$coefficients
          zq <- sc_z(alpha)
          rr <- list()
          for (wid in main$id[main$role == "risk"]) {
            nm <- sprintf("window%s:.sc_mod%s", wid, lvls[2])
            if (!nm %in% rownames(cmi) || !is.finite(cmi[nm, 1]) || !is.finite(cmi[nm, 3])) next
            rr[[length(rr) + 1]] <- data.frame(
              window = wid, window_label = main$label[main$id == wid][1],
              estimate = exp(cmi[nm, 1]),
              ci_low = exp(cmi[nm, 1] - zq * cmi[nm, 3]),
              ci_high = exp(cmi[nm, 1] + zq * cmi[nm, 3]),
              p_value = 2 * stats::pnorm(-abs(cmi[nm, 1] / cmi[nm, 3])),
              coef = cmi[nm, 1], se = cmi[nm, 3], stringsAsFactors = FALSE)
          }
          if (length(rr)) ror_rows <- sc_suppress_ror(do.call(rbind, rr), strat_rows)
        }
      }
      prim_id <- main$id[main$role == "risk"][1]
      ror_window_label <- NULL
      if (!is.null(ror_rows)) {
        pr <- ror_rows[ror_rows$window == prim_id & is.finite(ror_rows$estimate), , drop = FALSE]
        if (!nrow(pr)) pr <- ror_rows[is.finite(ror_rows$estimate), , drop = FALSE]
        if (nrow(pr)) {
          ror_primary <- as.list(pr[1, c("estimate", "ci_low", "ci_high", "p_value", "coef", "se")])
          ror_window_label <- pr$window_label[1]
        }
      }
      a_row <- strat_rows[[lvls[1]]][strat_rows[[lvls[1]]]$id == prim_id, , drop = FALSE]
      b_row <- strat_rows[[lvls[2]]][strat_rows[[lvls[2]]]$id == prim_id, , drop = FALSE]
      z_test <- if (nrow(a_row) && nrow(b_row) && is.finite(a_row$coef[1]) &&
                    is.finite(b_row$coef[1]))
        sc_z_test(b_row$coef[1], b_row$se[1], a_row$coef[1], a_row$se[1]) else NULL
      res$effect_modification <- list(
        strata = do.call(rbind, lapply(lvls, function(lv) {
          r <- strat_rows[[lv]][strat_rows[[lv]]$id == prim_id, , drop = FALSE]
          data.frame(label = sprintf("%s: %s", mod_label, lv),
                     n_events = if (nrow(r)) r$n_events[1] else NA_integer_,
                     estimate = if (nrow(r)) r$estimate[1] else NA_real_,
                     ci_low = if (nrow(r)) r$ci_low[1] else NA_real_,
                     ci_high = if (nrow(r)) r$ci_high[1] else NA_real_,
                     stringsAsFactors = FALSE)
        })),
        strata_windows = strata_windows,
        ror = ror_primary, ror_rows = ror_rows, z_test = z_test,
        ror_window_label = ror_window_label,
        modifier_label = mod_label,
        reference_label = sprintf("%s: %s", mod_label, lvls[1]),
        contrast_label = sprintf("%s: %s", mod_label, lvls[2]),
        primary_window = prim_id)
      res$n_tests <- res$n_tests + as.integer(n_win * length(lvls))
    }
  } else {
  # Translate the window configuration into the SCCS package's parameterisation.
  # The windows come from the SAME configuration object the schematic is drawn
  # from -- that is what makes the picture a check on the model rather than an
  # illustration of it. adrug is the first day of the earliest window; expogrp
  # gives the offsets, in days from adrug, at which each subsequent one begins.
  wf_cfg <- sc_window_frame(cfg)
  wf_cfg <- wf_cfg[wf_cfg$role == "risk" & is.finite(wf_cfg$start), , drop = FALSE]
  wf_cfg <- wf_cfg[order(wf_cfg$start), , drop = FALSE]
  win_starts <- wf_cfg$start
  win_ends <- wf_cfg$end
  win_ids <- wf_cfg$id
  win_labels <- wf_cfg$label
  expogrp <- win_starts - win_starts[1]
  drug_offset <- win_starts[1]
  end_offset <- if (identical(design, "scri") && !is.null(control)) control[2] else risk[2]

  build_expr <- function(col, off) {
    if (off == 0) col else sprintf("%s%s%g", col, if (off > 0) "+" else "-", abs(off))
  }
  adrug_txt <- vapply(exposure_cols, build_expr, character(1), off = drug_offset)
  aedrug_txt <- if (!is.null(opt[["exposure-end"]])) rep(opt[["exposure-end"]], length(exposure_cols))
  else vapply(exposure_cols, build_expr, character(1), off = risk[2])
  multi <- length(exposure_cols) > 1
  adrug_str <- if (multi) sprintf("cbind(%s)", paste(adrug_txt, collapse = ", ")) else adrug_txt
  aedrug_str <- if (multi) sprintf("cbind(%s)", paste(aedrug_txt, collapse = ", ")) else aedrug_txt

  astart_str <- opt[["obs-start"]]; aend_str <- opt[["obs-end"]]

  agegrp <- numlist_opt("age-groups", NULL)
  season_off <- flag_on("no-season-adjust")
  dob_col <- chr_opt("dob", NULL)
  if (!is.null(dob_col) && !dob_col %in% names(d)) {
    .sc_stop("MS_MISSING_COLUMNS", sprintf("--dob names a column that is not in the data: %s.", dob_col))
  }
  # The SCCS package maps a calendar/season band onto the age clock through the
  # date of birth, so the calendar term is only available when --dob is given.
  # V-8 wants it adjusted by default; without --dob the run says so rather than
  # pretending the adjustment happened.
  season_requested <- !season_off
  seasongrp <- if (season_off || is.null(dob_col)) NULL else
    numlist_opt("season-groups", seq(1, 337, by = 28))
  season_skipped <- season_requested && is.null(dob_col)
  terms <- exposure_cols[1]
  if (multi) terms <- exposure_cols[1]
  if (!is.null(agegrp)) terms <- c(terms, "age")
  if (!is.null(seasongrp)) terms <- c(terms, "season")
  formula_txt <- sprintf("event ~ %s", paste(terms, collapse = " + "))
  res$time_adjust_phrase <- paste(
    c(if (!is.null(agegrp)) "age as a time-varying covariate" else NULL,
      if (!is.null(seasongrp)) "calendar time in bands" else NULL,
      if (is.null(agegrp) && is.null(seasongrp)) "no time-varying covariate" else NULL),
    collapse = " and ")
  res$time_adjustment_note <- sprintf(
    "%s route: %s. Calendar bands: %s; age bands: %s.%s", design, res$time_adjust_phrase,
    if (is.null(seasongrp)) "none" else sprintf("%d cut points", length(seasongrp)),
    if (is.null(agegrp)) "none" else sprintf("%d cut points", length(agegrp)),
    if (isTRUE(season_skipped))
      " Calendar-time adjustment was requested by default but not fitted: the SCCS engine maps a calendar band onto the analysis clock through the date of birth, so supply --dob to enable it, or pass --no-season-adjust to state that it is not wanted."
    else "")

  call_args <- list(
    formula = stats::as.formula(formula_txt),
    indiv = as.name(opt[["id"]]), astart = as.name(astart_str), aend = as.name(aend_str),
    aevent = as.name(opt[["event"]]),
    adrug = str2lang(adrug_str), aedrug = str2lang(aedrug_str),
    expogrp = expogrp, agegrp = agegrp, seasongrp = seasongrp,
    dob = if (is.null(seasongrp)) NULL else as.name(dob_col),
    data = d)
  # dataformat/sameexpopar are only meaningful with more than one dose column;
  # passing them for a single exposure makes the package's own data assembly
  # produce columns of unequal length.
  if (multi) {
    call_args$dataformat <- "multi"
    call_args$sameexpopar <- !identical(chr_opt("dose-parameters", "shared"), "separate")
  }
  call_args <- call_args[!vapply(call_args, is.null, logical(1))]

  fit_std <- function(extra = list()) {
    a <- utils::modifyList(call_args, extra)
    do.call(SCCS::standardsccs, a)
  }

  fit <- NULL; fit_kind <- "standardsccs"
  if (identical(event_dependent, "exposure")) {
    a <- call_args[setdiff(names(call_args), c("formula", "seasongrp"))]
    fit <- do.call(SCCS::eventdepenexp, a)
    fit_kind <- "eventdepenexp"
  } else if (identical(event_dependent, "observation") || identical(design, "sccs-modified")) {
    if (is.null(opt[["censor"]])) {
      .sc_stop("MS_INVALID_PARAMETER",
               "the modified (event-dependent observation) SCCS needs --censor, the indicator of an event-dependent end of observation.")
    }
    a <- call_args[setdiff(names(call_args), c("seasongrp", "sameexpopar"))]
    a$censor <- as.name(opt[["censor"]])
    edo <- do.call(SCCS::eventdepenobs, a)
    fit <- edo$summary
    res$modelfit <- edo$modelfit
    fit_kind <- "eventdepenobs"
  } else {
    fit <- fit_std()
  }
  res$engine <- fit_kind
  tidy <- sc_tidy_sccs(fit, alpha = alpha, effect_type = effect_label,
                       analysis_id = sprintf("%s_main", design))

  chop <- do.call(SCCS::formatdata,
                  call_args[intersect(names(call_args),
                                      c("indiv", "astart", "aend", "aevent", "adrug", "aedrug",
                                        "expogrp", "agegrp", "seasongrp", "dataformat", "data"))])
  # Report-only M-03 count: eventdepenobs expands an event-ending boundary
  # by one day internally before formatdata(). Its model intervals therefore
  # differ from the unchanged descriptive counts in chop. Reconstruct only
  # that input representation, not the fit or its weights, on a private copy.
  .ms_sccs_input_intervals <- nrow(chop)
  if (identical(fit_kind, "eventdepenobs")) {
    .ms_count_args <- call_args[intersect(names(call_args), names(formals(SCCS::formatdata)))]
    .ms_count_args$seasongrp <- NULL  # eventdepenobs has no seasonal argument
    .ms_count_args$data <- d
    .ms_end <- as.character(call_args$aend)
    .ms_event <- as.character(call_args$aevent)
    .ms_count_args$data[[.ms_end]] <- ifelse(d[[.ms_end]] == d[[.ms_event]], d[[.ms_end]] + 1, d[[.ms_end]])
    .ms_sccs_input_intervals <- nrow(do.call(SCCS::formatdata, .ms_count_args))
  }
  drug_col <- exposure_cols[1]
  counts <- sc_window_counts(chop, drug_col)

  n_win <- length(win_ids)
  main <- sc_build_window_table(tidy, counts, win_ids, win_labels, win_starts, win_ends,
                                drug_col, alpha, .sc_int(fit$n))
  res$suppressed_windows <- attr(main, "suppressed_windows")
  res$main_table <- main
  res$tidy <- tidy
  res$fit_converged <- sc_model_converged(fit)
  res$n_tests <- as.integer(n_win)

  # ---- effect modification: stratified blocks (T-1 hard rule 3) + ROR (V-10) --
  # A stratified block repeats the COMPLETE set of window rows, and the question
  # "is the effect different between these two groups" is answered by an
  # interaction term, never by two estimates printed side by side. The pooled
  # interaction is fitted as a conditional Poisson on the SAME chopped data the
  # SCCS fit used; the smoke test pins that parameterisation against
  # standardsccs() to 1e-6, so this is the same estimator, not a second one.
  mod_col <- chr_opt("modifier", NULL)
  if (!is.null(mod_col)) {
    if (!mod_col %in% names(d)) {
      .sc_stop("MS_MISSING_COLUMNS", sprintf("--modifier names a column that is not in the data: %s.", mod_col))
    }
    if (!identical(fit_kind, "standardsccs")) {
      .sc_stop("MS_INVALID_PARAMETER", sprintf(paste0(
        "--modifier is not available on the '%s' engine. The event-dependent corrections reweight the ",
        "likelihood, so an exposure-by-modifier interaction term in it would not be the relative incidence ",
        "ratio V-10 asks for. Run the two strata as separate analyses and compare them by hand, or drop ",
        "--event-dependent."), fit_kind))
    }
    mvals <- factor(d[[mod_col]])
    lvls <- levels(mvals)
    if (length(lvls) != 2) {
      .sc_stop("MS_INVALID_PARAMETER", sprintf(paste0(
        "--modifier must name a column with exactly two levels on this route; '%s' has %d (%s). ",
        "The relative incidence ratio V-10 asks for is a two-group contrast."),
        mod_col, length(lvls), paste(lvls, collapse = ", ")))
    }
    sc_require("gnm")
    mod_label <- sc_label(labels, mod_col)
    fmt_names <- c("indiv", "astart", "aend", "aevent", "adrug", "aedrug",
                   "expogrp", "agegrp", "seasongrp", "dataformat", "data")
    stratum_table <- function(dd) {
      a <- call_args; a$data <- dd
      f_l <- tryCatch(do.call(SCCS::standardsccs, a), error = function(e) NULL)
      if (is.null(f_l)) return(NULL)
      td <- tryCatch(sc_tidy_sccs(f_l, alpha = alpha, effect_type = effect_label,
                                  analysis_id = "sccs_stratum"),
                     error = function(e) NULL)
      if (is.null(td)) return(NULL)
      ch <- tryCatch(do.call(SCCS::formatdata, a[intersect(names(a), fmt_names)]),
                     error = function(e) NULL)
      cnt <- if (is.null(ch)) NULL else sc_window_counts(ch, drug_col)
      sc_build_window_table(td, cnt, win_ids, win_labels, win_starts, win_ends,
                            drug_col, alpha, .sc_int(f_l$n))
    }
    strat_rows <- list()
    for (lv in lvls) {
      tb <- stratum_table(d[mvals == lv, , drop = FALSE])
      if (is.null(tb)) {
        .sc_warn("MS_ENGINE_OUTPUT",
                 sprintf("the '%s' stratum of --modifier %s did not converge; it is reported as NA.", lv, mod_col))
        tb <- main
        tb$estimate <- NA_real_; tb$ci_low <- NA_real_; tb$ci_high <- NA_real_
        tb$p_value <- NA_real_; tb$coef <- NA_real_; tb$se <- NA_real_
        tb$n_events <- NA_integer_; tb$person_years <- NA_real_
        tb$rate <- NA_real_; tb$rate_low <- NA_real_; tb$rate_high <- NA_real_
        tb$n_unweighted <- NA_integer_
      }
      tb$stratum <- lv
      tb$stratum_label <- sprintf("%s: %s", mod_label, lv)
      strat_rows[[lv]] <- tb
    }
    strata_windows <- do.call(rbind, strat_rows)
    rownames(strata_windows) <- NULL

    # the pooled interaction, on the chopped data the main fit was built from
    chop_i <- chop
    chop_i$.sc_mod <- factor(mvals[match(chop_i$indiv, d[[opt[["id"]]]])], levels = lvls)
    ror_rows <- NULL; ror_primary <- NULL
    if (!all(is.na(chop_i$.sc_mod))) {
      rhs_i <- paste(c(sprintf("%s * .sc_mod", drug_col), setdiff(terms, drug_col)),
                     collapse = " + ")
      mi <- tryCatch(gnm::gnm(stats::as.formula(
        sprintf("event ~ %s + offset(log(interval))", rhs_i)),
        family = stats::poisson, eliminate = indivL, data = chop_i),
        error = function(e) NULL)
      if (!is.null(mi)) {
        ci_m <- stats::coef(mi); se_m <- sqrt(diag(stats::vcov(mi)))
        zq <- sc_z(alpha)
        rr <- list()
        for (i in seq_len(n_win)) {
          nm <- sprintf("%s%d:.sc_mod%s", drug_col, i, lvls[2])
          if (!nm %in% names(ci_m) || !is.finite(ci_m[[nm]]) || !is.finite(se_m[[nm]])) next
          rr[[length(rr) + 1]] <- data.frame(
            window = win_ids[i], window_label = win_labels[i],
            estimate = exp(ci_m[[nm]]),
            ci_low = exp(ci_m[[nm]] - zq * se_m[[nm]]),
            ci_high = exp(ci_m[[nm]] + zq * se_m[[nm]]),
            p_value = 2 * stats::pnorm(-abs(ci_m[[nm]] / se_m[[nm]])),
            coef = ci_m[[nm]], se = se_m[[nm]], stringsAsFactors = FALSE)
        }
        if (length(rr)) ror_rows <- sc_suppress_ror(do.call(rbind, rr), strat_rows)
      }
    }
    # the reported ROR is the primary window's when that window is estimable in
    # both strata, and otherwise the first window that is
    ror_window_label <- NULL
    prim_id <- win_ids[which(grepl("^risk", win_ids))[1]]
    if (is.na(prim_id)) prim_id <- win_ids[1]
    if (!is.null(ror_rows)) {
      pr <- ror_rows[ror_rows$window == prim_id & is.finite(ror_rows$estimate), , drop = FALSE]
      if (!nrow(pr)) pr <- ror_rows[is.finite(ror_rows$estimate), , drop = FALSE]
      if (nrow(pr)) {
        ror_primary <- as.list(pr[1, c("estimate", "ci_low", "ci_high", "p_value", "coef", "se")])
        ror_window_label <- pr$window_label[1]
      }
    }
    # V-10 also asks for the z-test version (A04/A07), computed on the two
    # stratum-specific estimates of the primary window
    z_test <- NULL
    a_row <- strat_rows[[lvls[1]]][strat_rows[[lvls[1]]]$id == prim_id, , drop = FALSE]
    b_row <- strat_rows[[lvls[2]]][strat_rows[[lvls[2]]]$id == prim_id, , drop = FALSE]
    if (nrow(a_row) && nrow(b_row) && is.finite(a_row$coef[1]) && is.finite(b_row$coef[1])) {
      z_test <- sc_z_test(b_row$coef[1], b_row$se[1], a_row$coef[1], a_row$se[1])
    }
    res$effect_modification <- list(
      strata = do.call(rbind, lapply(lvls, function(lv) {
        r <- strat_rows[[lv]][strat_rows[[lv]]$id == prim_id, , drop = FALSE]
        data.frame(label = sprintf("%s: %s", mod_label, lv),
                   n_events = if (nrow(r)) r$n_events[1] else NA_integer_,
                   estimate = if (nrow(r)) r$estimate[1] else NA_real_,
                   ci_low = if (nrow(r)) r$ci_low[1] else NA_real_,
                   ci_high = if (nrow(r)) r$ci_high[1] else NA_real_,
                   stringsAsFactors = FALSE)
      })),
      strata_windows = strata_windows,
      ror = ror_primary, ror_rows = ror_rows, z_test = z_test,
      ror_window_label = ror_window_label,
      modifier_label = mod_label,
      reference_label = sprintf("%s: %s", mod_label, lvls[1]),
      contrast_label = sprintf("%s: %s", mod_label, lvls[2]),
      primary_window = prim_id)
    res$n_tests <- res$n_tests + as.integer(n_win * length(lvls))
  }

  }

  # sensitivity menu -------------------------------------------------------
  # Every row reports the SAME quantity: the primary risk window, which is the
  # first window that starts on or after the exposure day. Reporting whichever
  # coefficient happened to come out first would put the pre-exposure window on
  # the "main analysis" row and make the table incomparable with itself.
  # "risk1" is the first window the user actually asked for; a pre-exposure
  # window, a separated day of exposure and an auto-named gap all sort before it
  primary_i <- which(grepl("^risk", main$id))[1]
  if (is.na(primary_i)) primary_i <- 1L
  primary_label <- main$label[primary_i]
  primary_k <- primary_i
  # everything before the exposure day; the collapsed model keeps these and
  # merges the rest into one window, which is then term number pre_k + 1
  pre_k <- sum(main$role == "risk" & is.finite(main$start) & main$start < 0)
  if (flag_on("sensitivity")) {
    sens <- list()
    add_sens <- function(lbl, f, k = primary_k) {
      t <- tryCatch(f(), error = function(e) NULL)
      if (is.null(t)) return(invisible(NULL))
      want <- if (scri_mode) sprintf("window%s", main$id[primary_i])
      else sprintf("%s%d", drug_col, k)
      r <- t[t$term == want, , drop = FALSE]
      if (!nrow(r)) return(invisible(NULL))
      sens[[length(sens) + 1]] <<- data.frame(
        analysis = lbl, term = r$term[1], estimate = r$estimate[1],
        ci_low = r$ci_low[1], ci_high = r$ci_high[1], p_value = r$p_value[1],
        n_unweighted = r$n_unweighted[1], n_events = r$n_events[1],
        stringsAsFactors = FALSE)
    }
    add_sens("Main analysis", function() tidy)
    if (!scri_mode && length(expogrp) > pre_k + 1) {
      # collapse the risk sub-windows but keep any pre-exposure window, so the
      # comparison is about the split and nothing else
      add_sens("Single risk window (no sub-windows)", function()
        sc_tidy_sccs(fit_std(list(expogrp = if (pre_k > 0) expogrp[seq_len(pre_k + 1)] else 0)),
                     alpha, effect_label, "sens_single_window"),
        k = pre_k + 1)
    }
    if (!scri_mode && !is.null(agegrp)) {
      add_sens("Without age adjustment", function() {
        a <- call_args; a$agegrp <- NULL
        a$formula <- stats::as.formula(sprintf("event ~ %s",
                                               paste(setdiff(terms, "age"), collapse = " + ")))
        sc_tidy_sccs(do.call(SCCS::standardsccs, a), alpha, effect_label, "sens_no_age")
      })
    }
    if (!scri_mode && flag_on("semiparametric")) {
      add_sens("Semi-parametric age effect", function() {
        a <- call_args[setdiff(names(call_args), c("agegrp", "seasongrp"))]
        a$formula <- stats::as.formula(sprintf("event ~ %s", drug_col))
        sc_tidy_sccs(do.call(SCCS::semisccs, a), alpha, effect_label, "sens_semiparametric")
      })
    }
    if (length(sens)) {
      res$sensitivity <- do.call(rbind, sens)
      res$sensitivity_window <- primary_label
    }
  }

  # attributable risk (T-4) -------------------------------------------------
  # A02's table title is explicit about which rows belong here: "exposures with
  # elevated RIs with P <{alpha}". Computing an attributable fraction from an
  # interval that crosses 1 produces a negative "attributable" count, which is
  # not a quantity anyone can report.
  doses <- num_opt("doses", NA_real_)
  if (is.finite(doses) && doses > 0) {
    ar_rows <- main[main$role == "risk", , drop = FALSE]
    ar_rows <- ar_rows[is.finite(ar_rows$estimate) & ar_rows$estimate > 1 &
                         is.finite(ar_rows$p_value) & ar_rows$p_value < alpha, , drop = FALSE]
    if (nrow(ar_rows)) {
      a <- sc_attributable(ar_rows$estimate, ar_rows$ci_low, ar_rows$ci_high,
                           ar_rows$n_events, doses)
      a$window <- ar_rows$label
      a$n_events <- ar_rows$n_events
      res$attributable <- a
    }
  }
}

# =========================================================== case-crossover ===

if (identical(design, "case-crossover")) {
  referent <- chr_opt("referent", "time-stratified")
  if (!referent %in% c("time-stratified", "fixed-offset")) {
    .sc_stop("MS_INVALID_PARAMETER", "--referent must be 'time-stratified' or 'fixed-offset'.")
  }
  res$referent <- referent
  res$referent_offset <- num_opt("referent-offset", 14)
  exp_col <- if (length(exposure_cols)) exposure_cols[1] else
    .sc_stop("MS_INVALID_PARAMETER", "--exposure is required for the case-crossover route.")
  covs <- sc_csv_list(chr_opt("covariates", ""))
  strata_dims <- c("year", "month", "day of week")
  if (!is.null(opt[["hour"]])) strata_dims <- c(strata_dims, "hour of day")
  if (!is.null(opt[["strata-extra"]])) strata_dims <- c(strata_dims, sc_label(labels, opt[["strata-extra"]]))
  if (!is.null(opt[["unit"]])) strata_dims <- c(strata_dims, sc_label(labels, opt[["unit"]]))
  res$strata_dims <- strata_dims
  res$time_adjustment_note <- paste0(
    "The time-stratified case-crossover absorbs long-term, seasonal and weekly trend by matching rather than ",
    "by modelling it; no calendar term was fitted.")
  res$time_adjust_phrase <- "matching on the time stratum"

  agg <- !is.null(opt[["count"]])
  res$cc_data_form <- if (agg) "aggregate" else "individual"

  if (agg) {
    sc_require("gnm")
    if (!is.null(opt[["modifier"]])) {
      .sc_stop("MS_INVALID_PARAMETER", paste0(
        "--modifier is not available on the aggregated-count case-crossover route. The rows are unit-periods, ",
        "not individuals, so a person-level modifier has no row to sit on; the exemplars that report an ROR ",
        "(A11) are all individual-level. Supply --case-date instead of --count to take the individual-level ",
        "route, or add the modifier as an extra matching dimension with --strata-extra."))
    }
    need <- c(opt[["count"]], exp_col)
    miss_c <- setdiff(need, names(dat))
    if (length(miss_c)) .sc_stop("MS_MISSING_COLUMNS", paste(miss_c, collapse = ", "))
    date_col <- chr_opt("case-date", "date")
    if (!date_col %in% names(dat)) {
      .sc_stop("MS_MISSING_COLUMNS",
               sprintf("the aggregated route needs a date column; '%s' is not present.", date_col))
    }
    d <- dat
    dts <- if (inherits(d[[date_col]], "Date")) d[[date_col]] else
      suppressWarnings(as.Date(as.character(d[[date_col]])))
    if (all(is.na(dts))) .sc_stop("MS_INVALID_PARAMETER", "the date column could not be parsed as dates.")
    d$.sc_date <- dts
    extra <- NULL
    if (!is.null(opt[["unit"]])) extra <- as.character(d[[opt[["unit"]]]])
    if (!is.null(opt[["strata-extra"]])) {
      extra <- if (is.null(extra)) as.character(d[[opt[["strata-extra"]]]])
      else paste(extra, as.character(d[[opt[["strata-extra"]]]]), sep = "|")
    }
    hours <- if (!is.null(opt[["hour"]])) as.integer(d[[opt[["hour"]]]]) else NULL
    d$.sc_stratum <- sc_time_strata(d$.sc_date, hours = hours, extra = extra)
    rhs <- paste(c(exp_col, covs), collapse = " + ")
    f <- stats::as.formula(sprintf("%s ~ %s", opt[["count"]], rhs))

    # V-4 / A10 / Armstrong 2014: the overdispersion screen runs BEFORE the
    # estimate is reported, because conditional logistic regression cannot
    # carry overdispersion and would understate the uncertainty.
    od <- sc_overdispersion_check(f, d, d$.sc_stratum, alpha)
    res$overdispersion <- od
    res$cc_engine <- "conditional Poisson"
    od_mode <- chr_opt("overdispersion", "auto")
    if (!od_mode %in% c("auto", "poisson", "quasipoisson")) {
      .sc_stop("MS_INVALID_PARAMETER", "--overdispersion must be auto, poisson or quasipoisson.")
    }
    use_quasi <- switch(od_mode, auto = isTRUE(od$overdispersed),
                        poisson = FALSE, quasipoisson = TRUE)
    res$overdispersion_mode <- od_mode
    res$overdispersion_applied <- use_quasi
    fam <- if (use_quasi) stats::quasipoisson else stats::poisson
    m <- sc_guard_fit(gnm::gnm(f, data = d, family = fam, eliminate = .sc_stratum),
                      engine = "case-crossover conditional Poisson model")
    res$fit_converged <- sc_model_converged(m)
    co <- stats::coef(m); se <- sqrt(diag(stats::vcov(m)))
    z <- sc_z(alpha)
    res$n_cases <- sum(d[[opt[["count"]]]], na.rm = TRUE)
    res$n_strata <- nlevels(d$.sc_stratum)
    res$n_supplied <- nrow(dat)
    res$n_rows_analysed <- sum(stats::complete.cases(
      d[, intersect(c(opt[["count"]], exp_col, covs), names(d)), drop = FALSE]))
    res$cc_model <- m
    res$cc_data <- d
    res$cc_formula <- f
    keep <- intersect(names(co), c(exp_col, covs))
    main <- data.frame(
      id = keep,
      label = vapply(keep, function(k) sc_label(labels, k), character(1)),
      role = "risk", start = NA_real_, end = NA_real_,
      n_events = NA_integer_, person_years = NA_real_,
      rate = NA_real_, rate_low = NA_real_, rate_high = NA_real_,
      coef = as.numeric(co[keep]), se = as.numeric(se[keep]),
      estimate = exp(as.numeric(co[keep])),
      ci_low = exp(as.numeric(co[keep]) - z * as.numeric(se[keep])),
      ci_high = exp(as.numeric(co[keep]) + z * as.numeric(se[keep])),
      p_value = 2 * stats::pnorm(-abs(as.numeric(co[keep]) / as.numeric(se[keep]))),
      n_unweighted = nrow(d),
      case_text = sc_fmt_count(rep(sum(d[[opt[["count"]]]], na.rm = TRUE), length(keep)), fmt$thousands),
      control_text = sc_fmt_count(rep(nlevels(d$.sc_stratum), length(keep)), fmt$thousands),
      stringsAsFactors = FALSE)
    main$n_events <- as.integer(sum(d[[opt[["count"]]]], na.rm = TRUE))
    res$main_table <- main
    res$n_tests <- nrow(main)
    if (identical(effect_label, "OR")) {
      res$effect_label <- "rate ratio"
      effect_label <- "rate ratio"
    }
  } else {
    sc_require("survival")
    date_col <- chr_opt("case-date")
    if (is.null(date_col) || !date_col %in% names(dat)) {
      .sc_stop("MS_MISSING_COLUMNS", "--case-date must name a column in --data.")
    }
    id_col <- chr_opt("id", NULL)
    ids <- if (!is.null(id_col) && id_col %in% names(dat)) as.character(dat[[id_col]])
    else as.character(seq_len(nrow(dat)))
    cds <- if (inherits(dat[[date_col]], "Date")) dat[[date_col]] else
      suppressWarnings(as.Date(as.character(dat[[date_col]])))
    if (all(is.na(cds))) .sc_stop("MS_INVALID_PARAMETER", "--case-date could not be parsed as dates.")
    hours <- if (!is.null(opt[["hour"]])) as.integer(dat[[opt[["hour"]]]]) else NULL
    unit <- if (!is.null(opt[["unit"]])) as.character(dat[[opt[["unit"]]]]) else NULL
    cc <- sc_expand_case_control(cds, ids, referent = referent,
                                 offset_days = res$referent_offset,
                                 hours = hours, extra = unit)
    if (is.null(opt[["exposure-series"]])) {
      .sc_stop("MS_INVALID_PARAMETER",
               "the individual-level case-crossover route needs --exposure-series: a time series with a date column and the exposure.")
    }
    ser <- sc_read_data(opt[["exposure-series"]])
    sdate <- chr_opt("case-date", "date")
    if (!sdate %in% names(ser)) sdate <- names(ser)[1]
    ser$.sc_date <- if (inherits(ser[[sdate]], "Date")) ser[[sdate]] else
      suppressWarnings(as.Date(as.character(ser[[sdate]])))
    if (!exp_col %in% names(ser)) {
      .sc_stop("MS_MISSING_COLUMNS", sprintf("--exposure-series has no column '%s'.", exp_col))
    }
    key_ser <- if (!is.null(opt[["unit"]]) && opt[["unit"]] %in% names(ser))
      paste(as.character(ser[[opt[["unit"]]]]), as.character(ser$.sc_date)) else as.character(ser$.sc_date)
    key_cc <- if (!is.null(opt[["unit"]]) && opt[["unit"]] %in% names(ser))
      paste(cc$.sc_extra, as.character(cc$.sc_date)) else as.character(cc$.sc_date)
    idx <- match(key_cc, key_ser)
    cc[[exp_col]] <- ser[[exp_col]][idx]
    for (cv in covs) if (cv %in% names(ser)) cc[[cv]] <- ser[[cv]][idx]
    # C4: counted per case event (matched set), not per person, so the
    # selection flow still closes when one person has several case events
    n_cases_matched <- length(unique(cc$.sc_set[cc$.sc_case == 1L]))
    .ms_cc_input_rows <- nrow(cc)
    cc <- cc[stats::complete.cases(cc[, c(exp_col, covs), drop = FALSE]), , drop = FALSE]
    if (!nrow(cc)) .sc_stop("MS_EMPTY_DATA", "no case or control day could be matched to an exposure value.")
    res$n_supplied <- nrow(dat)
    res$n_matched <- n_cases_matched
    mod_col <- chr_opt("modifier", NULL)
    if (!is.null(mod_col) && mod_col %in% names(dat)) {
      cc[[mod_col]] <- dat[[mod_col]][match(cc$.sc_id, ids)]
    }
    rhs <- paste(c(exp_col, covs), collapse = " + ")
    # Defect C4: one matched set per case event (.sc_set); a person who
    # contributes more than one case event makes those sets correlated, so the
    # SE is then the cluster-robust one, clustered on the person (.sc_id).
    case_ids <- cc$.sc_id[cc$.sc_case == 1L]
    res$cc_repeated_ids <- any(duplicated(case_ids))
    res$cc_n_persons <- length(unique(case_ids))
    cl_term <- if (res$cc_repeated_ids) " + cluster(.sc_id)" else ""
    f <- stats::as.formula(sprintf("%s ~ %s + survival::strata(.sc_set)%s", ".sc_case", rhs, cl_term))
    # with one case per matched set the exact, Breslow and Efron conditional
    # likelihoods coincide; clogit() only allows the robust variance with a
    # non-exact method, so Efron is named when clustering (C4)
    cl_method <- if (res$cc_repeated_ids) "efron" else "exact"
    m <- sc_guard_fit(survival::clogit(f, data = cc, method = cl_method),
                      engine = "case-crossover conditional logistic model")
    res$cc_engine <- "clogit"
    res$cc_model <- m
    res$fit_converged <- sc_model_converged(m)
    res$cc_data <- cc
    res$n_cases <- sum(cc$.sc_case == 1L)
    cm <- summary(m)$coefficients
    z <- sc_z(alpha)
    keep <- intersect(rownames(cm), c(exp_col, covs))
    # T-5/T-6 hard rule: a case-crossover table gives the case-day and the
    # control-day counts SEPARATELY, and the column header promises "No. (%)",
    # so both cells carry the percentage. Only the exposure row is a subject
    # count; the adjustment rows leave those cells empty rather than repeating
    # the same pair of numbers as if it meant something different there.
    n_case_days <- sum(cc$.sc_case == 1L)
    n_ctrl_days <- sum(cc$.sc_case == 0L)
    case_txt <- rep(NA_character_, length(keep))
    ctrl_txt <- rep(NA_character_, length(keep))
    i_exp <- which(keep == exp_col)
    if (length(i_exp)) {
      case_txt[i_exp] <- sprintf("%s (100.0)", sc_fmt_count(n_case_days, fmt$thousands))
      ctrl_txt[i_exp] <- sprintf("%s (100.0)", sc_fmt_count(n_ctrl_days, fmt$thousands))
    }
    main <- data.frame(
      id = keep,
      label = vapply(keep, function(k) sc_label(labels, k), character(1)),
      role = "risk", start = NA_real_, end = NA_real_,
      n_events = as.integer(sum(cc$.sc_case == 1L)), person_years = NA_real_,
      rate = NA_real_, rate_low = NA_real_, rate_high = NA_real_,
      coef = cm[keep, 1], se = cm[keep, sc_se_col(cm)],
      estimate = exp(cm[keep, 1]),
      ci_low = exp(cm[keep, 1] - z * cm[keep, sc_se_col(cm)]),
      ci_high = exp(cm[keep, 1] + z * cm[keep, sc_se_col(cm)]),
      p_value = 2 * stats::pnorm(-abs(cm[keep, 1] / cm[keep, sc_se_col(cm)])),
      n_unweighted = nrow(cc),
      case_text = case_txt,
      control_text = ctrl_txt,
      stringsAsFactors = FALSE)
    res$main_table <- main
    res$n_tests <- nrow(main)

    # V-10: effect modification is an interaction term released as an ROR;
    # two stratum-specific odds ratios printed side by side are not a test.
    if (!is.null(mod_col) && mod_col %in% names(cc)) {
      mv <- factor(cc[[mod_col]])
      if (nlevels(mv) == 2) {
        cc$.sc_mod <- mv
        f2 <- stats::as.formula(sprintf("%s ~ %s * .sc_mod + %ssurvival::strata(.sc_set)%s",
                                        ".sc_case", exp_col,
                                        if (length(covs)) paste0(paste(covs, collapse = " + "), " + ") else "",
                                        cl_term))
        m2 <- survival::clogit(f2, data = cc, method = cl_method)
        it <- grep(":", rownames(summary(m2)$coefficients), value = TRUE)
        ror <- if (length(it)) sc_ror(m2, it[1], alpha) else NULL
        strata_rows <- do.call(rbind, lapply(levels(mv), function(lv) {
          sub <- cc[cc[[mod_col]] == lv, , drop = FALSE]
          fit_l <- tryCatch(survival::clogit(f, data = sub, method = cl_method), error = function(e) NULL)
          if (is.null(fit_l)) return(NULL)
          cml <- summary(fit_l)$coefficients
          data.frame(label = sprintf("%s: %s", sc_label(labels, mod_col), lv),
                     n_events = sum(sub$.sc_case == 1L),
                     estimate = exp(cml[exp_col, 1]),
                     ci_low = exp(cml[exp_col, 1] - z * cml[exp_col, sc_se_col(cml)]),
                     ci_high = exp(cml[exp_col, 1] + z * cml[exp_col, sc_se_col(cml)]),
                     stringsAsFactors = FALSE)
        }))
        z_test <- NULL
        if (!is.null(strata_rows) && nrow(strata_rows) == 2) {
          c1 <- summary(survival::clogit(f, data = cc[cc[[mod_col]] == levels(mv)[1], , drop = FALSE],
                                         method = cl_method))$coefficients
          c2 <- summary(survival::clogit(f, data = cc[cc[[mod_col]] == levels(mv)[2], , drop = FALSE],
                                         method = cl_method))$coefficients
          if (exp_col %in% rownames(c1) && exp_col %in% rownames(c2)) {
            z_test <- sc_z_test(c2[exp_col, 1], c2[exp_col, sc_se_col(c2)],
                                c1[exp_col, 1], c1[exp_col, sc_se_col(c1)])
          }
        }
        res$effect_modification <- list(
          strata = strata_rows, ror = ror, z_test = z_test,
          modifier_label = sc_label(labels, mod_col),
          reference_label = sprintf("%s: %s", sc_label(labels, mod_col), levels(mv)[1]),
          contrast_label = sprintf("%s", levels(mv)[2]))
        res$n_tests <- res$n_tests + nlevels(mv)
      }
    }
  }

  # F-3 / F-4: the lag dimension is off until a lag is asked for (V-4).
  lag_max <- num_opt("lag", NA_real_)
  if (is.finite(lag_max) && lag_max > 0 && agg) {
    ok <- requireNamespace("dlnm", quietly = TRUE) && requireNamespace("tsModel", quietly = TRUE)
    if (!ok) {
      .sc_warn("MS_MISSING_PACKAGE",
               "dlnm and tsModel are needed for the distributed lag model; the lag branch was skipped.")
    } else {
      d <- res$cc_data
      x <- suppressWarnings(as.numeric(d[[exp_col]]))
      var_df <- num_opt("var-df", 2)
      lag_df <- num_opt("lag-df", 3)
      argvar <- if (var_df <= 1) list(fun = "lin") else list(fun = "ns", df = var_df)
      cb <- dlnm::crossbasis(x, lag = c(0, lag_max), argvar = argvar,
                             arglag = list(fun = "ns", df = lag_df))
      rhs2 <- paste(c("cb", covs, "factor(.sc_stratum)"), collapse = " + ")
      # C-3 proves the unconditional Poisson with the stratum as a factor is
      # numerically identical to the conditional Poisson; it is used here only
      # because dlnm::crosspred needs a glm.
      d$cb <- cb
      m3 <- stats::glm(stats::as.formula(sprintf("%s ~ %s", opt[["count"]], rhs2)),
                       data = d, family = stats::poisson)
      ref <- num_opt("exposure-ref", stats::median(x, na.rm = TRUE))
      at_v <- num_opt("exposure-at", stats::quantile(x, 0.99, na.rm = TRUE, names = FALSE))
      pr <- dlnm::crosspred(cb, m3, at = sort(unique(c(seq(min(x, na.rm = TRUE),
                                                          max(x, na.rm = TRUE), length.out = 40),
                                                       ref, at_v))),
                            cen = ref, cumul = TRUE)
      zq <- sc_z(alpha)
      lagseq <- seq(0, lag_max)
      i_at <- which.min(abs(as.numeric(rownames(pr$matfit)) - at_v))
      res$lag_rows <- data.frame(
        lag = lagseq,
        estimate = exp(as.numeric(pr$matfit[i_at, ])),
        ci_low = exp(as.numeric(pr$matfit[i_at, ]) - zq * as.numeric(pr$matse[i_at, ])),
        ci_high = exp(as.numeric(pr$matfit[i_at, ]) + zq * as.numeric(pr$matse[i_at, ])),
        stringsAsFactors = FALSE)
      res$er_rows <- data.frame(
        x = as.numeric(rownames(pr$matfit)),
        estimate = exp(as.numeric(pr$allfit)),
        ci_low = exp(as.numeric(pr$allfit) - zq * as.numeric(pr$allse)),
        ci_high = exp(as.numeric(pr$allfit) + zq * as.numeric(pr$allse)),
        stringsAsFactors = FALSE)
      res$exposure_ref <- ref; res$exposure_at <- at_v
      res$dlnm <- TRUE
      res$n_tests <- res$n_tests + length(lagseq)
    }
  }

  if (flag_on("sensitivity")) {
    sens <- list()
    push <- function(lbl, est, lo, hi, p, n) {
      sens[[length(sens) + 1]] <<- data.frame(analysis = lbl, term = exp_col,
                                              estimate = est, ci_low = lo, ci_high = hi,
                                              p_value = p, n_unweighted = n,
                                              n_events = NA_integer_, stringsAsFactors = FALSE)
    }
    mt <- res$main_table[res$main_table$id == exp_col, , drop = FALSE]
    if (nrow(mt)) push("Main analysis", mt$estimate[1], mt$ci_low[1], mt$ci_high[1],
                       mt$p_value[1], mt$n_unweighted[1])
    if (agg && !is.null(res$overdispersion)) {
      # whichever family the main model did NOT use, so the row adds information
      alt_fam <- if (isTRUE(res$overdispersion_applied)) stats::poisson else stats::quasipoisson
      alt_lbl <- if (isTRUE(res$overdispersion_applied))
        "Poisson (no allowance for overdispersion)" else "Quasi-Poisson (allowing for overdispersion)"
      ma <- tryCatch(gnm::gnm(res$cc_formula, data = res$cc_data, family = alt_fam,
                              eliminate = .sc_stratum), error = function(e) NULL)
      if (!is.null(ma)) {
        cq <- stats::coef(ma); sq <- sqrt(diag(stats::vcov(ma)))
        if (exp_col %in% names(cq)) {
          zq <- sc_z(alpha)
          push(alt_lbl, exp(cq[[exp_col]]),
               exp(cq[[exp_col]] - zq * sq[[exp_col]]), exp(cq[[exp_col]] + zq * sq[[exp_col]]),
               2 * stats::pnorm(-abs(cq[[exp_col]] / sq[[exp_col]])), nrow(res$cc_data))
        }
      }
    }
    if (length(sens)) res$sensitivity <- do.call(rbind, sens)
  }
}

res$assumptions_written <- TRUE
res$strobe_written <- isTRUE(res$strobe)

# A fit warning is not a publication result.  Sparse windows intentionally
# suppressed by SC_MIN_EVENTS remain NA, but any otherwise reportable window
# with a non-finite estimate or CI is a failed fit and must not reach the
# effect table or drafted prose.
.sc_assert_releaseable_main <- function(main_table, fit_converged = TRUE) {
  if (!isTRUE(fit_converged)) {
    .sc_stop("MS_MODEL_DID_NOT_CONVERGE",
             "the fitted model did not converge to finite estimable coefficients; effect table and draft are withheld.")
  }
  reportable <- main_table$role == "risk" &
    (is.na(main_table$n_events) | main_table$n_events >= SC_MIN_EVENTS)
  bad <- reportable & (!is.finite(main_table$estimate) |
                       !is.finite(main_table$ci_low) |
                       !is.finite(main_table$ci_high))
  if (any(bad, na.rm = TRUE)) {
    .sc_stop("MS_NONFINITE_EFFECT", sprintf(
      "non-finite estimate or confidence interval in reportable window(s): %s; effect table and draft are withheld.",
      paste(main_table$id[which(bad)], collapse = ", ")))
  }
}
.sc_assert_releaseable_main(res$main_table, res$fit_converged %||% TRUE)

# ================================================================== output ====

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- sc_mkdir(outdir, "tables")
fig_dir <- sc_mkdir(outdir, "figures")
drf_dir <- sc_mkdir(outdir, "draft")
qc_dir <- sc_mkdir(outdir, "qc")
prov_dir <- sc_mkdir(outdir, "provenance")
pp <- function(dir, suffix) file.path(dir, sprintf("%s_%s", prefix, suffix))

ci_lab <- sc_ci_label(alpha)

design_tab <- sc_table_design(res)
sc_write_csv(design_tab, pp(tab_dir, "design_windows.csv"))
sc_write_text(sc_md_table(design_tab,
                          footnotes = sprintf("Reference period: %s.", reference_direction),
                          title = "**Table.** Risk-window configuration."),
              pp(tab_dir, "design_windows.md"))

main_md_fn <- switch(design,
                     `case-crossover` = sc_table_main_cc,
                     if (identical(effect_label, "RI")) sc_table_main_ri else sc_table_main_sccs)
main_tab <- main_md_fn(res, fmt)
sc_write_csv(res$main_table, pp(tab_dir, "main_results.csv"))
eff_long <- switch(effect_label, IRR = "incidence rate ratio", RI = "relative incidence",
                   OR = "odds ratio", NULL)
foot <- c(if (is.null(eff_long)) "CI = confidence interval; NA = not applicable."
          else sprintf("%s = %s; CI = confidence interval; NA = not applicable.",
                       effect_label, eff_long))
if (length(res$suppressed_windows)) {
  foot <- c(foot, sprintf("No estimate is given for risk periods with fewer than %d cases.", SC_MIN_EVENTS))
}
if (design %in% c("sccs", "sccs-modified", "scri")) {
  foot <- c(foot, sprintf("All estimates are adjusted for %s.", res$time_adjust_phrase))
}
if (identical(res$cc_data_form, "aggregate")) {
  foot <- c(foot, "Estimates are from a conditional Poisson model stratified on the matched time stratum.")
}
sc_write_text(sc_md_table(main_tab, footnotes = foot,
                          title = "**Table 1.** Main analysis."),
              pp(tab_dir, "main_results.md"))

if (!is.null(res$sensitivity)) {
  s <- res$sensitivity
  st <- data.frame(Variable = s$analysis,
                   x = sc_fmt_est_ci(s$estimate, s$ci_low, s$ci_high, fmt$ci_sep, 2, fmt$thousands),
                   `P value` = sc_fmt_p(s$p_value, fmt$p_style),
                   check.names = FALSE, stringsAsFactors = FALSE)
  names(st)[2] <- sprintf("%s (%s)", effect_label, ci_lab)
  sc_write_csv(s, pp(tab_dir, "sensitivity.csv"))
  sc_write_text(sc_md_table(st, title = "**Table.** Sensitivity analyses.",
                            footnotes = sprintf(
                              "Every row reports the same quantity: %s, versus the reference period.",
                              tolower(res$sensitivity_window %||% "the primary risk window"))),
                pp(tab_dir, "sensitivity.md"))
}

if (!is.null(res$attributable)) {
  sc_write_csv(res$attributable, pp(tab_dir, "attributable_risk.csv"))
  sc_write_text(sc_md_table(sc_table_attributable(res$attributable, fmt, ci_lab),
                            footnotes = "AF = (RI - 1)/RI; attributable cases = AF x cases in that interval.",
                            title = "**Table.** Attributable risk estimates."),
                pp(tab_dir, "attributable_risk.md"))
}

if (!is.null(res$effect_modification)) {
  em <- res$effect_modification
  em_foot <- c(sprintf(paste0(
    "The relative %s comes from the exposure-by-%s interaction term, not from dividing one stratum estimate ",
    "by the other."),
    if (identical(design, "case-crossover")) "odds ratio" else "effect estimate",
    tolower(em$modifier_label %||% "modifier")))
  if (!is.null(em$z_test)) {
    em_foot <- c(em_foot, sprintf(paste0(
      "The z test comparing the two stratum-specific estimates on the log scale gives P = %s (A04, A07); ",
      "the interaction term is the primary test (V-10)."),
      sc_fmt_p(em$z_test$p_value, fmt$p_style)))
  }
  if (!is.null(em$strata_windows)) {
    # SCCS/SCRI: the stratified block repeats the complete set of window rows
    sc_write_csv(em$strata_windows, pp(tab_dir, "effect_modification.csv"))
    if (!is.null(em$ror_rows)) sc_write_csv(em$ror_rows, pp(tab_dir, "effect_modification_ror.csv"))
    em_tab <- sc_table_effect_mod_blocks(res, fmt, main_md_fn)
    if (!is.null(em$ror_rows) && any(!is.finite(em$ror_rows$estimate))) {
      em_foot <- c(em_foot, sprintf(paste0(
        "NA indicates not available: the window carried fewer than %d events in at least one stratum, so no ",
        "stratum estimate and no interaction term is given for it."), SC_MIN_EVENTS))
    }
    em_foot <- c(em_foot,
                 sprintf("All estimates are adjusted for %s.", res$time_adjust_phrase))
    sc_write_text(sc_md_table(em_tab, footnotes = em_foot,
                              title = sprintf("**Table.** Effect modification by %s.",
                                              tolower(em$modifier_label))),
                  pp(tab_dir, "effect_modification.md"))
  } else {
    sc_write_csv(em$strata, pp(tab_dir, "effect_modification.csv"))
    sc_write_text(sc_md_table(sc_table_effect_mod(em, fmt, ci_lab, effect_label),
                              footnotes = em_foot,
                              title = "**Table.** Effect modification."),
                  pp(tab_dir, "effect_modification.md"))
  }
}

# shared effect-table schema
et <- NULL
mt <- res$main_table
for (i in seq_len(nrow(mt))) {
  if (identical(mt$role[i], "reference")) next
  et <- add_effect_rows(et, term = mt$id[i], analysis_id = sprintf("%s_main", design),
                        effect_type = if (effect_label %in% c("IRR", "OR")) effect_label else "IRR",
                        estimate = mt$estimate[i], ci_low = mt$ci_low[i], ci_high = mt$ci_high[i],
                        ci_level = 1 - alpha, p_value = mt$p_value[i],
                        n_unweighted = as.integer(mt$n_unweighted[i] %||% NA_integer_),
                        n_events = as.integer(mt$n_events[i] %||% NA_integer_),
                        weighted = FALSE, notes = mt$label[i], validate = FALSE)
}
if (design %in% c("sccs", "sccs-modified", "scri")) {
  ms_flow_counts(res$n_cases_supplied, res$n_cases_after_day0, "case_set", unit = "unique cases before/after day-0 exclusion")
}
ms_flow_effects(et,
  if (identical(design, "scri")) nrow(iv)
  else if (design %in% c("sccs", "sccs-modified")) .ms_sccs_input_intervals
  else if (exists(".ms_cc_input_rows", inherits = FALSE)) .ms_cc_input_rows else nrow(dat),
  if (design %in% c("sccs", "sccs-modified", "scri")) "expanded risk intervals (not unique cases)" else "case/control observation rows")
if (!is.null(et)) sc_write_csv(et, pp(tab_dir, "effect_table.csv"))

# ---------------------------------------------------------------- figures ----

figs <- list()
fig_design_path <- pp(fig_dir, "design_schematic.png")
invisible(sc_fig_design(cfg, fig_design_path, exposure_label = exposure_label,
                        event_label = outcome_label, alpha = alpha,
                        subtitle = sprintf("Reference period: %s", reference_direction)))
if (file.exists(fig_design_path)) figs$design <- fig_design_path

# F-6: the selection flow, built from the counts the engine already carries.
flow_spine <- character(0); flow_n <- numeric(0); flow_excl <- NULL
add_excl <- function(after, text, n = NA_real_) {
  flow_excl <<- rbind(flow_excl, data.frame(after = after, text = text, n = as.numeric(n),
                                            stringsAsFactors = FALSE))
}
n_txt <- function(x) if (is.null(x) || !is.finite(x)) "NA" else sc_fmt_count(x, fmt$thousands)
# a step that removed nobody gets no box: a flow diagram whose consecutive boxes
# carry the same count teaches the reader nothing and invites the question of
# what happened in between
step <- function(text, n, excl_text = NULL, excl_n = NULL) {
  drop_step <- !is.null(excl_n) && is.finite(excl_n) && excl_n == 0
  if (drop_step) return(invisible(NULL))
  if (!is.null(excl_text)) add_excl(length(flow_spine), excl_text, excl_n %||% NA_real_)
  flow_spine <<- c(flow_spine, sprintf("%s\n(n = %s)", text, n_txt(n)))
  flow_n <<- c(flow_n, as.numeric(n))
  invisible(NULL)
}
if (sccs_route) {
  n_d0 <- (res$n_cases_supplied %||% NA) - (res$n_cases_after_day0 %||% NA)
  flow_spine <- sprintf("Cases supplied\n(n = %s, contributing %s event records)",
                        n_txt(res$n_cases_supplied), n_txt(res$n_supplied))
  flow_n <- as.numeric(res$n_cases_supplied %||% NA)
  if (identical(design, "scri")) {
    step("Cases retained after the day-0 rule", res$n_cases_after_day0,
         sprintf("Excluded: every event record fell on the day of %s (n = %s cases; %s event records removed)",
                 exposure_label, n_txt(n_d0), n_txt(res$n_day0_excluded %||% 0)),
         if (identical(day0, "exclude")) n_d0 else 0)
    n_noint <- (res$n_cases_after_day0 %||% NA) - (res$n_cases_entered %||% NA)
    step("Cases contributing a risk or control interval", res$n_cases_entered,
         sprintf(paste0("Excluded: no %s date recorded, or the risk and control intervals fall outside the ",
                        "observation period (n = %s)"), exposure_label, n_txt(n_noint)),
         n_noint)
    step("Cases in the analysis", res$n_cases,
         sprintf("Excluded: no event inside the risk or control interval (n = %s)",
                 n_txt(res$n_dropped_no_event)),
         res$n_dropped_no_event %||% 0)
  } else {
    step("Cases in the analysis", res$n_cases,
         sprintf("Excluded: every event record fell on the day of %s (n = %s cases; %s event records removed)",
                 exposure_label, n_txt(n_d0), n_txt(res$n_day0_excluded %||% 0)),
         if (identical(day0, "exclude")) n_d0 else 0)
  }
  if (length(flow_spine) < 2) {
    flow_spine <- c(flow_spine, sprintf("Cases in the analysis\n(n = %s)", n_txt(res$n_cases)))
    flow_n <- c(flow_n, as.numeric(res$n_cases))
  }
} else if (identical(res$cc_data_form, "individual")) {
  flow_spine <- sprintf("Case records supplied\n(n = %s)", n_txt(res$n_supplied))
  flow_n <- as.numeric(res$n_supplied %||% NA)
  step("Case days with self-matched control days", res$n_matched,
       sprintf("Excluded: no usable case date, or no control day in the matching stratum (n = %s)",
               n_txt((res$n_supplied %||% NA) - (res$n_matched %||% NA))),
       (res$n_supplied %||% NA) - (res$n_matched %||% NA))
  step("Case days in the analysis", res$n_cases,
       sprintf("Excluded: no %s value on the case day or its control days (n = %s)",
               exposure_label, n_txt((res$n_matched %||% NA) - (res$n_cases %||% NA))),
       (res$n_matched %||% NA) - (res$n_cases %||% NA))
  if (length(flow_spine) < 2) {
    flow_spine <- c(flow_spine, sprintf("Case days in the analysis\n(n = %s)", n_txt(res$n_cases)))
    flow_n <- c(flow_n, as.numeric(res$n_cases))
  }
} else {
  flow_spine <- sprintf("Unit-periods supplied\n(n = %s)", n_txt(res$n_supplied))
  flow_n <- as.numeric(res$n_supplied %||% NA)
  step("Unit-periods in the analysis", res$n_rows_analysed,
       sprintf("Excluded: incomplete %s or covariate value (n = %s)", exposure_label,
               n_txt((res$n_supplied %||% NA) - (res$n_rows_analysed %||% NA))),
       (res$n_supplied %||% NA) - (res$n_rows_analysed %||% NA))
  # the last box counts EVENTS, not unit-periods, so the chain of subtractions
  # stops at the box above it
  flow_spine <- c(flow_spine, sprintf("Events in the analysis\n(n = %s)", n_txt(res$n_cases)))
  flow_n <- c(flow_n, NA_real_)
}
fig_flow_path <- pp(fig_dir, "selection_flow.png")
invisible(tryCatch(sc_fig_selection_flow(
  flow_spine, flow_excl, fig_flow_path,
  title = sprintf("Selection of the %s analysed",
                  if (identical(res$cc_data_form, "aggregate")) "unit-periods" else "cases"),
  subtitle = sprintf("%s route", design)), error = function(e) NULL))
if (file.exists(fig_flow_path)) figs$selection <- fig_flow_path
flow_tab <- data.frame(kind = "step", position = seq_along(flow_spine),
                       n = flow_n[seq_along(flow_spine)],
                       text = gsub("\n", " ", flow_spine), stringsAsFactors = FALSE)
if (!is.null(flow_excl) && nrow(flow_excl)) {
  flow_tab <- rbind(flow_tab,
                    data.frame(kind = "exclusion", position = flow_excl$after,
                               n = flow_excl$n, text = flow_excl$text,
                               stringsAsFactors = FALSE))
}
sc_write_csv(flow_tab, pp(tab_dir, "selection_flow.csv"))

fig_forest_path <- pp(fig_dir, "forest.png")
shared_forest <- !identical(toupper(chr_opt("shared-forest", "TRUE")), "FALSE")
ok_forest <- sc_fig_forest(res$main_table, fig_forest_path, effect_label, alpha, fmt,
                           title = sprintf("Adjusted %s for %s associated with %s",
                                           effect_label, outcome_label, exposure_label),
                           shared_forest = shared_forest)
if (isTRUE(ok_forest) && file.exists(fig_forest_path)) figs$forest <- fig_forest_path

# F-7 item 4 for the drug and vaccine cluster: the subgroup forest, one row per
# stratum x window, built from the same stratified block the table prints.
if (!is.null(res$effect_modification) && !is.null(res$effect_modification$strata_windows)) {
  em0 <- res$effect_modification
  sw <- em0$strata_windows
  sw <- sw[sw$role != "reference", , drop = FALSE]
  if (nrow(sw)) {
    # Grouped by risk window, one category header per window carrying that
    # window's interaction P: this is the one figure in the module where the
    # shared renderer's "P for interaction" column has something to say.
    sub_rows <- NULL
    for (wid in unique(sw$id)) {
      wr <- sw[sw$id == wid, , drop = FALSE]
      glab <- wr$label[1]
      pint <- NA_real_
      if (!is.null(em0$ror_rows)) {
        h <- em0$ror_rows[em0$ror_rows$window == wid, , drop = FALSE]
        if (nrow(h)) pint <- h$p_value[1]
      }
      sub_rows <- rbind(
        sub_rows,
        data.frame(label = glab, group = glab, row_type = "header", role = "risk",
                   estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                   n_unweighted = NA_integer_, n_events = NA_integer_,
                   p_interaction = pint, stringsAsFactors = FALSE),
        data.frame(label = wr$stratum_label, group = glab, row_type = "level", role = "risk",
                   estimate = wr$estimate, ci_low = wr$ci_low, ci_high = wr$ci_high,
                   n_unweighted = wr$n_unweighted, n_events = wr$n_events,
                   p_interaction = NA_real_, stringsAsFactors = FALSE))
    }
    p_sub <- pp(fig_dir, "subgroup_forest.png")
    ok_sub <- tryCatch(sc_fig_forest(
      sub_rows, p_sub, effect_label, alpha, fmt,
      # kept to one line on purpose: the shared renderer's title band clips the
      # descenders of a wrapped second line, and the exposure is already named
      # in the drafted figure legend
      title = sprintf("Adjusted %s for %s, by %s",
                      effect_label, outcome_label, tolower(em0$modifier_label)),
      shared_forest = shared_forest, interaction = TRUE), error = function(e) FALSE)
    if (isTRUE(ok_sub) && file.exists(p_sub)) figs$subgroup_forest <- p_sub
  }
}

if (!is.null(res$lag_rows)) {
  p <- pp(fig_dir, "lag_pattern.png")
  invisible(sc_fig_lag(res$lag_rows, p, effect_label, alpha, fmt, smooth = TRUE,
                       title = sprintf("Lag pattern for the association between %s and %s",
                                       exposure_label, outcome_label)))
  if (file.exists(p)) figs$lag <- p
  sc_write_csv(res$lag_rows, pp(tab_dir, "lag_estimates.csv"))
}
if (!is.null(res$er_rows)) {
  p <- pp(fig_dir, "exposure_response.png")
  invisible(sc_fig_exposure_response(res$er_rows, p, effect_label, alpha, res$exposure_ref,
                                     exposure_label = exposure_label,
                                     title = sprintf("Exposure-response curve for %s and %s",
                                                     exposure_label, outcome_label)))
  if (file.exists(p)) figs$exposure_response <- p
  sc_write_csv(res$er_rows, pp(tab_dir, "exposure_response.csv"))
}

# ----------------------------------------------------------------- drafts ----

sc_write_text(sc_draft_methods(res, fmt), pp(drf_dir, "methods.md"))
sc_write_text(sc_draft_results(res, fmt), pp(drf_dir, "results.md"))
sc_write_text(sc_draft_limitations(res), pp(drf_dir, "limitations.md"))
sc_write_text(sc_draft_legends(res, figs), pp(drf_dir, "figure_legends.md"))
sc_write_text(sc_draft_abstract_lines(res), pp(drf_dir, "abstract.md"))
sc_write_text(sc_draft_table_shells(res), pp(drf_dir, "table_shells.md"))

# --------------------------------------------------------------------- qc ----

qc <- sc_run_qc(res)
sc_write_csv(qc, pp(qc_dir, "qc.csv"))
sc_write_text(sc_qc_markdown(qc), pp(qc_dir, "qc.md"))
diag <- data.frame(
  item = c("design", "engine", "cases", "risk windows", "alpha", "ci separator",
           "p style", "day0 policy", "pre-exposure window", "dispersion"),
  value = c(design, res$engine %||% res$cc_engine %||% "NA",
            as.character(res$n_cases %||% NA), as.character(sum(res$main_table$role == "risk")),
            as.character(alpha), chr_opt("ci-sep", "hyphen"), fmt$p_style,
            if (identical(design, "case-crossover")) "not applicable" else day0,
            if (is.null(cfg$pre)) "none" else sprintf("%g days", abs(cfg$pre[1])),
            if (is.null(res$overdispersion)) "NA" else sprintf("%.6f", res$overdispersion$dispersion)),
  stringsAsFactors = FALSE)
sc_write_csv(diag, pp(qc_dir, "diagnostics.csv"))

# --------------------------------------------------------------- provenance --

prov <- list(
  module = "self-controlled", design = design, design_user_set = design_user_set,
  engine = res$engine %||% res$cc_engine, effect_label = effect_label, alpha = alpha,
  windows = sc_window_frame(cfg), reference_direction = reference_direction,
  day0_policy = day0, n_cases = res$n_cases, n_day0_excluded = res$n_day0_excluded,
  overlap = res$overlap, suppressed_windows = res$suppressed_windows,
  main_table = res$main_table, sensitivity = res$sensitivity,
  attributable = res$attributable, overdispersion = if (is.null(res$overdispersion)) NULL else
    list(dispersion = res$overdispersion$dispersion, overdispersed = res$overdispersion$overdispersed),
  n_supplied = res$n_supplied, selection_flow = gsub("\n", " ", flow_spine),
  effect_modification = if (is.null(res$effect_modification)) NULL else
    list(strata = res$effect_modification$strata,
         strata_windows = res$effect_modification$strata_windows,
         ror = res$effect_modification$ror,
         ror_rows = res$effect_modification$ror_rows,
         z_test = res$effect_modification$z_test,
         modifier_label = res$effect_modification$modifier_label),
  lag_rows = res$lag_rows, exposure_response = res$er_rows,
  qc = qc, figures = names(figs),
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
             sprintf("design_resolved: %s", design)),
           pp(prov_dir, "resolved_spec.yml"))
writeLines(utils::capture.output(utils::sessionInfo()), pp(prov_dir, "session_info.txt"))

n_fail <- sum(qc$status == "fail")
cat(sprintf("self-controlled: %s route complete. %d table file(s), %d figure(s), %d QC flag(s).\n",
            design, length(list.files(tab_dir)), length(figs), n_fail))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
