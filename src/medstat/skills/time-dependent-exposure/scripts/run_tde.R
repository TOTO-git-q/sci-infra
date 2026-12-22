#!/usr/bin/env Rscript
# run_tde.R -- one-command workflow for an irreversible hospital-acquired
# time-dependent exposure: cause-specific counting-process Cox models for
# in-hospital death and discharge alive, the mandatory naive "ever exposed"
# versus time-dependent contrast, an opt-in Fine-Gray subdistribution
# sensitivity, landmark and risk-set-matched sensitivities, multi-state
# attributable excess length of stay (cLOS), and an association-scale
# population attributable fraction with a causal PAF behind an explicit
# assumptions gate.
#
# Spec: research/phase3/P3-time-dependent-exposure.md.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_tde.R --data cohort.csv --id stay_id --entry admission_time \
#     --exit exit_time --exposure-onset complication_time \
#     --terminal-event exit_status \
#     --event-labels "0=Censored,1=In-hospital death,2=Discharge alive" \
#     --covariates age,sex,baseline_severity --time-unit days \
#     --timepoints 7,14,28 --analysis all --labels labels.csv --outdir out
#
# scripts/run_tdexp.R is a thin alias for this file (RULING-1 in tde_core.R).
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
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "render_md.R"))
  # forest.R is no longer used for Figure 1 (see the Figure 1 block for why) but
  # is kept sourced so a later route can reach the shared preset without a
  # second dependency hunt; it costs nothing at load time.
  source(file.path(shared, "forest.R"))
  source(file.path(here, "tde_core.R"))
  source(file.path(here, "tde_ms.R"))
  source(file.path(here, "tde_qc.R"))
  source(file.path(here, "tde_report.R"))
  # attached (not just namespaced) because tmerge() evaluates event()/tdc() in
  # the caller frame -- see tde_build_td_long() in tde_core.R
  library(survival)
}))

.tde_require <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    .tde_stop("MS_PACKAGE_MISSING",
              sprintf("required package(s) not available: %s. Install them or run the module in an environment that has them.",
                      paste(miss, collapse = ", ")))
  }
}
.tde_require(c("survival", "mstate", "etm", "boot"))

USAGE <- "
Time-dependent exposure workflow (medstat / time-dependent-exposure skill)

Required (or supply the same values through --spec)
  --data PATH                 CSV (or .rds); one or more rows per stay
  --id NAME                   scalar index-stay identifier column
  --entry NAME                admission time column (the analysis clock origin)
  --exit NAME                 exit time column
  --exposure-onset NAME       first exposure-onset time; missing = never exposed
  --terminal-event NAME       0=censored, 1=in-hospital death, 2=discharge alive
  --time-unit UNIT            seconds|minutes|hours|days|weeks
  --labels PATH|'a=A;b=B'     reader-facing labels (mandatory, TD-19)
  --outdir PATH               output directory

Event coding
  --event-labels '0=Censored,1=In-hospital death,2=Discharge alive'
                              required unless fully supplied in --spec. Declaring
                              only codes 0 and 1 selects the documented two-state
                              exit code: total cLOS only (TD-14).

Model
  --covariates a,b,c          baseline adjustment set (shared by every route)
  --time-varying-confounders a,b   declared time-varying confounder history
                              (required for the causal PAF branch)
  --timepoints 7,14,28        absolute-risk / PAF evaluation times
  --analysis all|cox,landmark,multistate,paf
  --alpha A                   two-sided alpha (default 0.05). Governs every
                              confidence interval AND the confidence level
                              printed on every table, figure and sentence.

Exposure-clock policies
  --index-stay-rule error|first_admission|last_admission   (default error)
  --day0-policy baseline|exclude|separate                  (default baseline)
                              baseline: a prevalent (day-0) exposure enters the
                              cause-specific models on its own baseline
                              indicator. separate: the same indicator, and its
                              coefficient is also released as a prespecified
                              prevalent stratum row. exclude: prevalent stays
                              leave the cohort.
  --tie-policy error|exposure_first|terminal_first         (default error)
  --tie-justification TEXT    required by any non-error --tie-policy
  --exposure-end NAME         optional column proving a reversible path (TD-06)

Sensitivities
  --finegray-td off|sensitivity        (default off, TD-11)
  --landmarks auto|t1,t2,t3            (default auto = onset quartiles)
  --landmark-primary T                 explicit value is labelled prespecified
  --matching riskset|off               (default riskset)
  --match-ratio N                      integer 1-5 (default 1)
  --match-caliper X                    SD units of the risk-score logit (default 0.2)
  --control-later-exposure censor|as-treated   (default censor)
  --matching-partial-estimand          accept a restricted target population when
                              some exposure onsets cannot be matched (default:
                              the matching branch is refused instead, TD-13)

Multi-state / cLOS
  --los-horizon T             default = observed administrative maximum. The
                              multi-state history is administratively censored
                              at this time before etm::clos() is called, in the
                              point estimate and in every bootstrap replicate.
  --bootstrap N               whole-patient resamples (default 1000, min 50)
  --seed N                    recorded in every bootstrap artifact
                              (default 20260822 when not supplied)

PAF
  --paf-mode association|causal|both   (default association)
  --intervention TEXT         natural-language target intervention (causal only)
  --assumptions PATH          YAML/JSON assumption declarations (causal only)
  --tvc-data PATH             long-format measured history of the declared
                              time-varying confounders: one row per (id, time)
                              with the id column, a numeric 'time' column in
                              --time-unit since admission, and one column per
                              confounder. Required by the causal PAF branch:
                              a confounder with no within-patient variation is
                              refused (MS_PAF_TIME_INVARIANT_CONFOUNDERS).
  --weight-truncation 0.01,0.99        weight truncation quantiles

Input via this module's own minimal YAML reader
  --spec PATH                 command-line values override the file

Output
  --prefix TEXT               filename prefix (default 'tde')
"

# ------------------------------------------------------------ arg parsing ----
parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .tde_stop("MS_INVALID_PARAMETER", sprintf("unexpected positional argument '%s'; every input must be a --flag.", a))
    }
    key <- sub("^--", "", a); val <- NULL
    if (grepl("=", key, fixed = TRUE)) {
      j <- regexpr("=", key, fixed = TRUE)
      val <- substr(key, j + 1, nchar(key)); key <- substr(key, 1, j - 1); i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      val <- argv[i + 1]; i <- i + 2
    } else { val <- "TRUE"; i <- i + 1 }
    if (key %in% seen) .tde_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "id", "entry", "exit", "exposure-onset", "terminal-event", "time-unit",
                 "labels", "outdir", "event-labels", "covariates", "time-varying-confounders",
                 "timepoints", "analysis", "alpha", "index-stay-rule", "day0-policy", "tie-policy",
                 "tie-justification", "exposure-end", "finegray-td", "landmarks", "landmark-primary",
                 "matching", "match-ratio", "match-caliper", "control-later-exposure", "los-horizon",
                 "matching-partial-estimand",
                 "bootstrap", "seed", "paf-mode", "intervention", "assumptions", "tvc-data",
                 "weight-truncation",
                 "spec", "prefix", "help")

parse_kv <- function(s, pair_sep = ",") {
  if (is.null(s) || !nzchar(s)) return(NULL)
  parts <- trimws(strsplit(s, pair_sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  keys <- character(0); vals <- character(0)
  for (p in parts) {
    j <- regexpr("=", p, fixed = TRUE)
    if (j < 0) .tde_stop("MS_INVALID_PARAMETER", sprintf("could not parse '%s' as key=value.", p))
    keys <- c(keys, trimws(substr(p, 1, j - 1)))
    vals <- c(vals, trimws(substr(p, j + 1, nchar(p))))
  }
  stats::setNames(vals, keys)
}

csv_list <- function(s) {
  if (is.null(s) || !nzchar(s)) return(character(0))
  v <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
  v[nzchar(v)]
}

# ------------------------------------------------------ module YAML reader ----
# Module-local (spec sec 6.2): mappings, scalar strings/numbers/booleans and
# scalar lists only. Anchors, tags, executable expressions, duplicate keys and
# cross-file includes are rejected before anything is parsed.
read_tde_spec <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    .tde_stop("MS_PACKAGE_MISSING", "the 'yaml' package is required for --spec.")
  }
  if (!file.exists(path)) .tde_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .tde_stop("MS_INVALID_PARAMETER", "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  keys <- trimws(sub(":.*$", "", body[grepl("^[A-Za-z_][A-Za-z0-9_]*\\s*:", body)]))
  if (any(duplicated(keys))) {
    .tde_stop("MS_INVALID_PARAMETER", sprintf("--spec has duplicate top-level key(s): %s.",
                                              paste(unique(keys[duplicated(keys)]), collapse = ", ")))
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  add <- function(flag, v) {
    if (is.null(v)) return(invisible(NULL))
    if (is.logical(v)) v <- if (isTRUE(v)) "TRUE" else "FALSE"
    v <- paste(as.character(unlist(v)), collapse = ",")
    if (!nzchar(v)) return(invisible(NULL))
    args <<- c(args, sprintf("--%s", flag), v)
  }
  add("data", y$data)
  r <- y$roles %||% list()
  add("id", r$id); add("entry", r$entry); add("exit", r$exit)
  add("exposure-onset", r$exposure_onset); add("terminal-event", r$terminal_event)
  if (!is.null(y$event_labels)) {
    add("event-labels", paste(vapply(names(y$event_labels),
        function(k) sprintf("%s=%s", k, y$event_labels[[k]]), character(1)), collapse = ","))
  }
  add("covariates", y$covariates); add("time-varying-confounders", y$time_varying_confounders)
  add("time-unit", y$time_unit); add("timepoints", y$timepoints); add("analysis", y$analysis)
  add("landmarks", y$landmarks); add("landmark-primary", y$landmark_primary)
  add("matching", y$matching); add("match-ratio", y$match_ratio); add("match-caliper", y$match_caliper)
  if (!is.null(y$finegray_td)) add("finegray-td", if (isTRUE(y$finegray_td)) "sensitivity" else "off")
  add("paf-mode", y$paf_mode); add("intervention", y$intervention); add("assumptions", y$assumptions)
  add("tvc-data", y$tvc_data)
  add("los-horizon", y$los_horizon); add("bootstrap", y$bootstrap); add("seed", y$seed)
  add("day0-policy", y$day0_policy); add("tie-policy", y$tie_policy)
  add("index-stay-rule", y$index_stay_rule)
  add("labels", y$labels); add("outdir", y$outdir); add("prefix", y$prefix); add("alpha", y$alpha)
  args
}

# --------------------------------------------------------------- resolve -----

# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force","matching-partial-estimand")) {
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
  if (!is.null(opt[["labels-file"]])) {
    if (!is.null(opt[["labels"]])) stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
    opt[["labels"]] <- opt[["labels-file"]]; opt[["labels-file"]] <- NULL
  }
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --analysis VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --assumptions VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --bootstrap VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --control-later-exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariates VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --day0-policy VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --entry VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-end VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-onset VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --finegray-td VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --flag VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --id VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --index-stay-rule VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --intervention VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --landmark-primary VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --landmarks VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --los-horizon VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --match-caliper VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --match-ratio VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --matching VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --matching-partial-estimand true|false  Explicit value; a bare switch means true.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --paf-mode VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --terminal-event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tie-justification VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tie-policy VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-varying-confounders VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --timepoints VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tvc-data VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weight-truncation VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .tde_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt_spec <- parse_args(read_tde_spec(opt_cli[["spec"]]))
  opt <- utils::modifyList(opt_spec, opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
required <- c("data", "id", "entry", "exit", "exposure-onset", "terminal-event", "time-unit", "labels", "outdir")
missing_req <- required[!required %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  .tde_stop("MS_INVALID_PARAMETER", sprintf("missing required argument(s): %s", paste0("--", missing_req, collapse = ", ")))
}

num_opt <- function(k, d) if (is.null(opt[[k]])) d else .tde_num(opt[[k]])
chr_opt <- function(k, d) if (is.null(opt[[k]])) d else opt[[k]]

time_unit <- chr_opt("time-unit", "days")
if (!time_unit %in% names(.TDE_UNIT_SECONDS)) {
  .tde_stop("MS_INVALID_PARAMETER", sprintf("--time-unit must be one of %s.", paste(names(.TDE_UNIT_SECONDS), collapse = ", ")))
}
analysis <- csv_list(chr_opt("analysis", "all"))
if (!length(analysis)) analysis <- "all"
bad_an <- setdiff(analysis, c("all", "cox", "landmark", "multistate", "paf"))
if (length(bad_an)) .tde_stop("MS_INVALID_PARAMETER", sprintf("--analysis does not accept: %s.", paste(bad_an, collapse = ", ")))
want <- function(k) "all" %in% analysis || k %in% analysis

alpha <- num_opt("alpha", 0.05)
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  .tde_stop("MS_INVALID_PARAMETER", "--alpha must be a number strictly between 0 and 1.")
}
ci_label <- tde_ci_label(alpha)
ci_pct_label <- sprintf("%s%%", tde_ci_pct(alpha))
prefix <- chr_opt("prefix", "tde")
outdir <- opt[["outdir"]]
seed <- as.integer(num_opt("seed", 20260822))
n_boot <- as.integer(num_opt("bootstrap", 1000))
if (!is.finite(n_boot) || n_boot < 50) {
  .tde_stop("MS_INVALID_PARAMETER", "--bootstrap must be an integer of at least 50 (production default 1000).")
}
paf_mode <- chr_opt("paf-mode", "association")
if (!paf_mode %in% c("association", "causal", "both")) {
  .tde_stop("MS_INVALID_PARAMETER", "--paf-mode must be 'association', 'causal', or 'both'.")
}
fg_mode <- chr_opt("finegray-td", "off")
if (!fg_mode %in% c("off", "sensitivity")) .tde_stop("MS_INVALID_PARAMETER", "--finegray-td must be 'off' or 'sensitivity'.")
matching_mode <- chr_opt("matching", "riskset")
if (!matching_mode %in% c("riskset", "off")) {
  .tde_stop("MS_INVALID_PARAMETER", "--matching accepts only 'riskset' or 'off'; baseline propensity-score matching is not accepted for an internal time-dependent exposure.")
}
match_ratio <- as.integer(num_opt("match-ratio", 1))
if (!is.finite(match_ratio) || match_ratio < 1 || match_ratio > 5) {
  .tde_stop("MS_INVALID_PARAMETER", "--match-ratio must be an integer between 1 and 5.")
}
match_caliper <- num_opt("match-caliper", 0.2)
control_later <- chr_opt("control-later-exposure", "censor")
wt_trunc <- .tde_num(csv_list(chr_opt("weight-truncation", "0.01,0.99")))
if (length(wt_trunc) != 2 || any(!is.finite(wt_trunc)) || wt_trunc[1] >= wt_trunc[2]) {
  .tde_stop("MS_INVALID_PARAMETER", "--weight-truncation must be two increasing quantiles, for example 0.01,0.99.")
}

if (!file.exists(opt[["data"]])) .tde_stop("MS_FILE_NOT_FOUND", opt[["data"]])
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE,
                  na.strings = c("NA", ""), fileEncoding = "UTF-8")
if (!nrow(dat)) .tde_stop("MS_EMPTY_DATA", "the input file has no rows.")

roles <- list(id = opt[["id"]], entry = opt[["entry"]], exit = opt[["exit"]],
              exposure_onset = opt[["exposure-onset"]], terminal_event = opt[["terminal-event"]])
miss_roles <- unlist(roles)[!unlist(roles) %in% names(dat)]
if (length(miss_roles)) .tde_stop("MS_MISSING_COLUMNS", paste(miss_roles, collapse = ", "))

labels <- tde_read_labels(opt[["labels"]])
event_labels <- parse_kv(chr_opt("event-labels", ""))
if (is.null(event_labels)) {
  .tde_stop("MS_MISSING_LABEL", "--event-labels is required (for example \"0=Censored,1=In-hospital death,2=Discharge alive\").")
}
covariates <- csv_list(chr_opt("covariates", ""))
tvc <- csv_list(chr_opt("time-varying-confounders", ""))
day0_policy <- chr_opt("day0-policy", "baseline")
if (!day0_policy %in% c("baseline", "exclude", "separate")) {
  .tde_stop("MS_INVALID_PARAMETER", "--day0-policy must be 'baseline', 'exclude', or 'separate'.")
}
tvc_path <- opt[["tvc-data"]]
tvc_long <- if (!is.null(tvc_path) && length(tvc))
  tde_read_tvc_history(tvc_path, roles$id, tvc, time_unit) else NULL

# TD-19 coverage runs HERE, before the output directory exists: a run that
# cannot label its own variables must not leave publication artifacts behind
# (gate blocker 5). The leak half of TD-19 still runs at the release gate.
tde_check_label_coverage(unique(c(roles$exposure_onset, covariates, tvc)), labels, NULL)
ms_run_start(outdir, prefix, module = "time-dependent-exposure")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"time-dependent-exposure",outdir,prefix)

qc <- tde_qc_new()
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------- preflight -----
msg("[1/9] preflight, index-stay reduction and exposure classification")
prep <- tde_prepare(dat, roles,
                    list(time_unit = time_unit, event_labels = event_labels,
                         covariates = covariates,
                         time_varying_confounders = if (is.null(tvc_long)) tvc else character(0),
                         index_stay_rule = chr_opt("index-stay-rule", "error"),
                         day0_policy = day0_policy,
                         tie_policy = chr_opt("tie-policy", "error"),
                         tie_justification = opt[["tie-justification"]],
                         exposure_end = opt[["exposure-end"]]),
                    labels, qc)
base <- prep$base
terminal_mode <- prep$terminal_mode
if (!nrow(base)) .tde_stop("MS_EMPTY_DATA", "no stay survived preflight and complete-case selection.")
msg("      analysed stays=%d  incident=%d  prevalent=%d  never=%d  terminal mode=%s",
    nrow(base), sum(base$exposure_class == "incident"), sum(base$exposure_class == "prevalent"),
    sum(base$exposure_class == "never"), terminal_mode)

msg("[2/9] building the canonical counting-process object (tmerge)")
td_long <- tde_build_td_long(prep)
tde_check_cohort_alignment(base, td_long, covariates, qc)
msg("      td_long: %d intervals over %d stays", nrow(td_long), length(unique(td_long$id)))

# ------------------------------------------------------------ label store ----
exposure_key <- roles$exposure_onset
exposure_label <- tde_label(labels, exposure_key, "the hospital-acquired exposure")
covariate_labels <- tde_labels_vec(labels, covariates)
# [[ ]] on a named character vector ERRORS on a missing key rather than
# returning NULL, so %||% never gets a chance (a real defect found here on the
# collapsed two-state fixture, which declares no code 2).
elab <- function(code, default) {
  v <- if (code %in% names(event_labels)) unname(event_labels[[code]]) else NULL
  if (is.null(v) || !nzchar(v)) default else v
}
death_label <- elab("1", "In-hospital death")
discharge_label <- if (identical(terminal_mode, "cause_specific")) elab("2", "Discharge alive") else
  elab("1", "Terminal exit")
censor_label <- elab("0", "Censored")
origin_label <- tde_label(labels, roles$entry, "hospital admission")
# Rscript parses this file expression by expression, so a top-level `else` may
# never start its own line (verified failure mode: "unexpected 'else'").
state_labels <- if (identical(terminal_mode, "cause_specific")) {
  list(`0` = "Admitted, unexposed", `1` = sprintf("Admitted with %s", tde_lower(exposure_label)),
       `2` = discharge_label, `3` = death_label)
} else {
  list(`0` = "Admitted, unexposed", `1` = sprintf("Admitted with %s", tde_lower(exposure_label)),
       `2` = "Terminal exit")
}

timepoints <- .tde_num(csv_list(chr_opt("timepoints", "")))
if (!length(timepoints) || any(!is.finite(timepoints))) {
  timepoints <- unname(round(stats::quantile(base$t_exit, probs = c(0.25, 0.5, 0.75), na.rm = TRUE), 2))
}
timepoints <- sort(unique(timepoints[is.finite(timepoints) & timepoints > 0 & timepoints <= max(base$t_exit)]))
if (!length(timepoints)) timepoints <- max(base$t_exit)
# format() right-pads to a common width, which left a stray double space in the
# drafted sentence; trim = TRUE removes it. oxford() supplies the "and".
timepoint_labels <- oxford(sprintf("%s %s", format(timepoints, trim = TRUE), time_unit))

R <- list(analysis_title = sprintf("%s and in-hospital outcomes", exposure_label),
          exposure_label = exposure_label, exposure_label_lower = tde_lower(exposure_label),
          covariate_labels = covariate_labels, time_unit = time_unit,
          origin_label = origin_label, death_label = death_label,
          death_label_lower = tde_lower(death_label), discharge_label = discharge_label,
          discharge_label_lower = tde_lower(discharge_label),
          timepoint_labels = timepoint_labels, terminal_mode = terminal_mode,
          n_analysed = nrow(base), n_incident = sum(base$exposure_class == "incident"),
          n_prevalent = sum(base$exposure_class == "prevalent"),
          n_never = sum(base$exposure_class == "never"),
          n_death = sum(base$death), n_discharge = sum(base$discharge),
          n_exit_any = sum(base$exit_any), n_censored = sum(base$terminal_code == 0L),
          endpoint_labels = if (identical(terminal_mode, "cause_specific"))
            c(death_label, discharge_label) else discharge_label,
          state_labels = unlist(state_labels, use.names = FALSE),
          match_ratio = match_ratio, ci_label = ci_label, ci_pct_label = ci_pct_label,
          day0_policy = day0_policy,
          # filled in from the released PAF objects once the PAF route has run;
          # the Figure 4 legend is written from this and nothing else
          paf_estimands = character(0))

# ------------------------------------------------------- output skeleton -----
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}
Tpath <- function(...) file.path(outdir, "tables", paste0(prefix, "_", ...))
Fpath <- function(...) file.path(outdir, "figures", paste0(prefix, "_", ...))
Dpath <- function(...) file.path(outdir, "draft", paste0(prefix, "_", ...))
Qpath <- function(...) file.path(outdir, "qc", paste0(prefix, "_", ...))
Ppath <- function(...) file.path(outdir, "provenance", paste0(prefix, "_", ...))
wcsv <- function(x, p) utils::write.csv(x, p, row.names = FALSE, fileEncoding = "UTF-8")
wtxt <- function(x, p) writeLines(enc2utf8(x), p, useBytes = TRUE)
artifact_status <- list()
mark <- function(k, v) artifact_status[[k]] <<- v

# ============================================================================
# Route 1 -- cause-specific time-dependent Cox and the signature contrast
# ============================================================================
msg("[3/9] cause-specific time-dependent Cox and the naive contrast")
# In collapsed two-state mode the only identified transition is "terminal exit,
# cause not recorded": the signature naive-versus-time-dependent contrast is
# still mandatory (MUST-6) and is fitted on that endpoint, while every
# cause-specific product (death model, Fine-Gray, cLOS components, mortality
# PAF) is refused with MS_TERMINAL_TYPE_MISSING (spec sec 7.6).
endpoints <- if (identical(terminal_mode, "cause_specific")) {
  list(death = death_label, discharge = discharge_label)
} else {
  list(exit_any = discharge_label)
}

# MUST-4: a prevalent (day-0) exposure is carried by its own baseline
# indicator in BOTH models, so the 0-to-1 coefficient never absorbs a stay that
# was already exposed at admission.
design_terms <- tde_design_terms(base, day0_policy)
if (length(design_terms)) {
  msg("      day-0 policy '%s': %s enters both model right-hand sides", day0_policy,
      paste(design_terms, collapse = ", "))
}
prevalent_label <- "Prevalent (day-0) exposure at admission"

fits_td <- list(); fits_naive <- list(); sig_rows <- list(); estimable <- list()
for (ep in names(endpoints)) {
  suffix <- if (identical(ep, "discharge")) "d" else ""
  f_td <- tde_fit_td_cox(td_long, ep, covariates, alpha, design_terms)
  ok <- tde_check_estimability(td_long, base, ep, endpoints[[ep]], f_td, qc, suffix)
  estimable[[ep]] <- ok
  if (!ok) next
  f_na <- tde_fit_naive_cox(base, ep, covariates, alpha, design_terms)
  if (!isTRUE(f_na$ok)) { estimable[[ep]] <- FALSE; next }
  fits_td[[ep]] <- f_td; fits_naive[[ep]] <- f_na
  sig_rows[[ep]] <- tde_signature_row(endpoints[[ep]], exposure_label, f_na, f_td)
}
if (!length(sig_rows)) {
  .tde_stop("MS_NO_RISKSET_OVERLAP",
            "No endpoint model is estimable because exposed and unexposed risk sets do not overlap at target events.")
}
signature <- do.call(rbind, sig_rows); rownames(signature) <- NULL
ph_tbl <- tde_ph_diagnostics(fits_td, alpha, qc)
msg("      %s", paste(sprintf("%s: naive HR %.3f vs TD HR %.3f (%s)", signature$endpoint,
                              signature$naive_hr, signature$td_hr, signature$bias_direction), collapse = "; "))

# --------------------------------------------------------- effect table ------
et <- new_effect_table()
# Reader-facing identity of every effect-table row, recorded as the row is
# added. Parsing it back out of the machine analysis_id later was tried first
# and produced "Landmark NA days": format() pads a numeric VECTOR to a common
# width, so the digits of "3" in the id ("3") and in the lookup ("3.0" -> "30")
# did not match. Never re-derive an identity you already had.
et_endpoint_label <- character(0)
et_model_label <- character(0)
tag_row <- function(aid, endpoint_label, model_label) {
  et_endpoint_label[[aid]] <<- endpoint_label
  et_model_label[[aid]] <<- model_label
  aid
}
add_hr <- function(et, term, aid, est, lo, hi, p, n, ne, notes, hash) {
  suppressWarnings(add_effect_rows(et, term = term, analysis_id = aid, effect_type = "HR",
                                   estimate = est, ci_low = lo, ci_high = hi, ci_level = 1 - alpha,
                                   p_value = p, n_unweighted = as.integer(n), n_events = as.integer(ne),
                                   weighted = FALSE, test_name = "coxph", model_spec_hash = hash,
                                   notes = notes, validate = FALSE))
}
for (ep in names(fits_td)) {
  tag_row(sprintf("naive_cs_%s", ep), endpoints[[ep]], "Naive ever-exposed (baseline classification)")
  tag_row(sprintf("td_cs_%s", ep), endpoints[[ep]], "Time-dependent (counting process)")
  et <- add_hr(et, exposure_label, sprintf("naive_cs_%s", ep),
               fits_naive[[ep]]$row$hr, fits_naive[[ep]]$row$lo, fits_naive[[ep]]$row$hi,
               fits_naive[[ep]]$row$p, fits_naive[[ep]]$n_ids, fits_naive[[ep]]$n_events,
               sprintf("Deliberately naive baseline classification of eventual exposure; bias diagnostic only. Adjusted for %s.",
                       tde_join(covariate_labels)),
               fits_naive[[ep]]$hash)
  et <- add_hr(et, exposure_label, sprintf("td_cs_%s", ep),
               fits_td[[ep]]$row$hr, fits_td[[ep]]$row$lo, fits_td[[ep]]$row$hi,
               fits_td[[ep]]$row$p, fits_td[[ep]]$n_ids, fits_td[[ep]]$n_events,
               sprintf("Counting-process time-dependent exposure with patient-clustered robust standard errors. Adjusted for %s.",
                       tde_join(covariate_labels)),
               fits_td[[ep]]$hash)
  # --day0-policy separate additionally releases the prevalent indicator as its
  # own prespecified stratum row; under 'baseline' it stays a nuisance term.
  if (identical(day0_policy, "separate") && length(design_terms)) {
    pr <- fits_td[[ep]]$design_rows[["prevalent_exposure"]]
    if (!is.null(pr)) {
      aid <- sprintf("td_cs_%s_prevalent", ep)
      tag_row(aid, endpoints[[ep]], "Time-dependent (prevalent day-0 stratum)")
      et <- add_hr(et, prevalent_label, aid, pr$hr, pr$lo, pr$hi, pr$p,
                   fits_td[[ep]]$n_ids, fits_td[[ep]]$n_events,
                   sprintf("Prespecified prevalent (day-0) stratum released by --day0-policy separate; hazard relative to stays never exposed. Adjusted for %s.",
                           tde_join(covariate_labels)),
                   fits_td[[ep]]$hash)
    }
  }
}

# --------------------------------------------------------- Fine-Gray ---------
fg <- NULL
if (identical(fg_mode, "sensitivity")) {
  if (!identical(terminal_mode, "cause_specific")) {
    tde_qc_add(qc, "TD-11", "STOP", TRUE,
               "Time-dependent Fine-Gray is limited to an irreversible exposure and is a subdistribution-hazard sensitivity without a cumulative-incidence intervention interpretation.",
               "Refused: terminal cause is not recorded, so no subdistribution model is identified.",
               "MS_TERMINAL_TYPE_MISSING")
    mark("finegray_sensitivity.csv", "refused")
  } else {
    fg <- tde_finegray_sensitivity(td_long, covariates, "death", alpha, qc, design_terms)
    tde_check_finegray(fg_mode, TRUE, fg, qc)
    if (isTRUE(fg$ok)) {
      tag_row("finegray_sd_death", death_label, "Fine-Gray subdistribution sensitivity")
      et <- add_hr(et, exposure_label, "finegray_sd_death", fg$row$hr, fg$row$lo, fg$row$hi, fg$row$p,
                   length(unique(td_long$id)), sum(td_long$death),
                   "Subdistribution hazard association only; no cumulative-incidence intervention interpretation.",
                   fg$hash)
      mark("finegray_sensitivity.csv", "written")
    } else mark("finegray_sensitivity.csv", "failed")
  }
} else {
  tde_check_finegray("off", TRUE, NULL, qc)
  mark("finegray_sensitivity.csv", "not_requested")
}

# ============================================================================
# Route 2 -- landmark sensitivity
# ============================================================================
lm_res <- NULL
if (want("landmark")) {
  msg("[4/9] landmark sensitivity")
  resolution <- if (prep$date_only) 1 else min(diff(sort(unique(c(0, base$t_exit)))), na.rm = TRUE)
  if (!is.finite(resolution) || resolution <= 0) resolution <- 1
  grid <- tde_landmark_grid(base, chr_opt("landmarks", "auto"), time_unit, max(resolution, 0.1))
  horizon_lm <- max(base$t_exit)
  lm_res <- tde_landmark_route(base, endpoints, covariates, grid, horizon_lm,
                               if (!is.null(opt[["landmark-primary"]])) .tde_num(opt[["landmark-primary"]]) else NULL,
                               alpha, qc)
  if (isTRUE(lm_res$ok)) {
    for (i in which(lm_res$table$supported)) {
      r <- lm_res$table[i, ]
      tag_row(sprintf("landmark_%s_%s", tde_landmark_slug(r$landmark), r$endpoint_key),
              r$endpoint, sprintf("Landmark %s %s", format(r$landmark, trim = TRUE), time_unit))
      et <- add_hr(et, exposure_label,
                   sprintf("landmark_%s_%s", tde_landmark_slug(r$landmark), r$endpoint_key),
                   r$hr, r$ci_low, r$ci_high, r$p_value, r$n_eligible,
                   r$events_exposed + r$events_unexposed,
                   sprintf("Landmark %s %s; conditional on being alive, still admitted, and event-free at the landmark (%s).",
                           format(r$landmark), time_unit,
                           if (abs(r$landmark - lm_res$primary) < 1e-9) lm_res$primary_status else "sensitivity"),
                   .tde_hash(list(l = r$landmark, e = r$endpoint_key, n = r$n_eligible)))
    }
    mark("landmark_sensitivity.csv", "written")
  } else mark("landmark_sensitivity.csv", "refused")
} else mark("landmark_sensitivity.csv", "not_requested")

# ============================================================================
# Route 3 -- risk-set matching
# ============================================================================
mm <- NULL; mm_fits <- list()
if (want("landmark") && identical(matching_mode, "riskset")) {
  msg("[5/9] risk-set (sequential-stratification) matching")
  mm <- tde_riskset_match(base, covariates, match_ratio, match_caliper, seed, control_later, qc, labels,
                          partial_estimand = .ms_cli_bool(opt[["matching-partial-estimand"]]))
  if (isTRUE(mm$ok)) {
    for (ep in names(endpoints)) {
      col <- switch(ep, death = "death_m", discharge = "discharge_m", "exit_any_m")
      f <- tde_riskset_fit(mm, col, covariates, alpha)
      mm_fits[[ep]] <- f
      if (isTRUE(f$ok)) {
        tag_row(sprintf("riskset_%s", ep), endpoints[[ep]], "Risk-set matched")
        et <- add_hr(et, exposure_label, sprintf("riskset_%s", ep), f$row$hr, f$row$lo, f$row$hi,
                     f$row$p, f$n, f$n_events,
                     "Risk-set matched at each incident onset; stratified by matched set with patient-clustered robust standard errors.",
                     f$hash)
      }
    }
    mark("riskset_support.csv", "written"); mark("riskset_balance.csv", "written")
  } else { mark("riskset_support.csv", "refused"); mark("riskset_balance.csv", "refused") }
} else {
  mark("riskset_support.csv", if (identical(matching_mode, "off")) "not_requested" else "not_requested")
  mark("riskset_balance.csv", "not_requested")
}

# ============================================================================
# Route 4 -- multi-state state occupation and cLOS
# ============================================================================
ms_fit <- NULL; los <- NULL; naive_los <- NULL; occ <- NULL; abs_tbl <- NULL
if (want("multistate") || want("cox")) {
  msg("[6/9] multi-state state occupation and attributable excess length of stay")
  lf <- tde_ms_long(base, terminal_mode)
  ms_fit <- tde_etm_fit(lf)
  if (!isTRUE(ms_fit$ok)) {
    tde_qc_add(qc, "TD-14b", "STOP", TRUE,
               sprintf("The event history does not support the requested multi-state topology: %s.", ms_fit$error),
               "The multi-state branch is refused.", "MS_INVALID_MULTISTATE_TOPOLOGY")
    mark("state_occupation.csv", "refused"); mark("excess_los.csv", "refused")
  } else {
    occ <- tde_state_occupation(ms_fit, state_labels)
    abs_tbl <- tde_absolute_probabilities(ms_fit, timepoints, state_labels, alpha)
    mark("state_occupation.csv", "written"); mark("absolute_probabilities.csv", "written")
    mark("transition_probabilities.csv", "written")
  }
}
# Every route below the Cox pair runs on the incident-exposure eligible subset
# (spec sec 1.1). Its own N and event count travel with its effect rows -- the
# whole-cohort nrow(base) used to be reported against estimates computed on
# this subset (gate major 10).
ms_eligible <- base$exposure_class != "prevalent"
n_ms_eligible <- sum(ms_eligible)
n_ms_death <- sum(base$death[ms_eligible])

if (want("multistate") && !is.null(ms_fit) && isTRUE(ms_fit$ok)) {
  horizon <- num_opt("los-horizon", max(base$t_exit))
  if (!is.finite(horizon) || horizon <= 0) {
    .tde_stop("MS_INVALID_PARAMETER", "--los-horizon must be a positive supported time.")
  }
  # The horizon is a real administrative censoring time, not a label: the
  # multi-state history is truncated before etm() in the point estimate and in
  # every bootstrap replicate (gate blocker 3).
  los_base <- tde_apply_horizon(base[ms_eligible, , drop = FALSE], horizon)
  ms_fit_los <- if (horizon < max(base$t_exit))
    tde_etm_fit(tde_ms_long(base, terminal_mode, horizon)) else ms_fit
  tde_check_los_horizon(ms_fit_los, horizon, los_base, time_unit, qc)
  pt <- if (isTRUE(ms_fit_los$ok)) tde_clos_point(ms_fit_los) else list(ok = FALSE, error = ms_fit_los$error)
  if (!isTRUE(pt$ok)) {
    tde_qc_add(qc, "TD-16", "STOP", TRUE, sprintf("Only 0/%d bootstrap replicates were valid; no confidence interval was released.", n_boot),
               sprintf("The cLOS point estimate itself failed: %s.", pt$error), "MS_BOOTSTRAP_UNSTABLE")
    mark("excess_los.csv", "failed")
  } else {
    bt <- tde_clos_boot(base, terminal_mode, n_boot, seed, horizon)
    ci_ok <- tde_check_bootstrap(bt, "excess length of stay", qc, "TD-16", 1 - alpha)
    ci <- if (ci_ok) tde_boot_ci(bt$total, 1 - alpha) else c(NA_real_, NA_real_)
    los <- list(point = pt, boot = bt, ci = ci, horizon = horizon,
                ci_discharge = if (ci_ok) tde_boot_ci(bt$discharge, 1 - alpha) else c(NA_real_, NA_real_),
                ci_death = if (ci_ok) tde_boot_ci(bt$death, 1 - alpha) else c(NA_real_, NA_real_))
    naive_los <- tde_naive_los(base, covariates, time_unit, alpha)
    et <- suppressWarnings(add_effect_rows(et, term = exposure_label, analysis_id = "clos_total",
      effect_type = "mean_diff", estimate = pt$total, ci_low = ci[1], ci_high = ci[2],
      ci_level = 1 - alpha, n_unweighted = nrow(los_base),
      n_events = as.integer(sum(los_base$exit_any)),
      weighted = FALSE, test_name = "etm::clos", model_spec_hash = .tde_hash(list(h = horizon, n = nrow(los_base))),
      notes = sprintf("Attributable excess length of stay in %s over a %s-%s horizon, on the %d incident-exposure eligible stays; %d/%d whole-patient bootstrap replicates.",
                      time_unit, format(horizon), time_unit, nrow(los_base),
                      bt$successful, bt$requested), validate = FALSE))
    et <- suppressWarnings(add_effect_rows(et, term = exposure_label, analysis_id = "naive_los_comparator",
      effect_type = "mean_diff", estimate = naive_los$crude_difference,
      ci_low = naive_los$adjusted_ci_low, ci_high = naive_los$adjusted_ci_high, ci_level = 1 - alpha,
      n_unweighted = naive_los$n_ever_exposed + naive_los$n_never_exposed, n_events = NA_integer_,
      weighted = FALSE, test_name = "lm", model_spec_hash = .tde_hash(list(n = nrow(base), s = "naive_los")),
      notes = "Immortal-time-biased comparator: observed total length of stay by eventual exposure status. Not an attributable effect.",
      validate = FALSE))
    mark("excess_los.csv", "written"); mark("naive_los_comparator.csv", "written")
  }
} else if (!want("multistate")) {
  mark("excess_los.csv", "not_requested"); mark("naive_los_comparator.csv", "not_requested")
}

# ============================================================================
# Route 5 -- PAF
# ============================================================================
paf_a <- NULL; paf_c <- NULL; gate <- NULL; wdiag <- NULL
if (want("paf")) {
  msg("[7/9] population attributable fraction (%s)", paf_mode)
  if (paf_mode %in% c("association", "both")) {
    paf_a <- tde_paf_association(base, terminal_mode, timepoints, n_boot, seed, qc, alpha)
    if (!isTRUE(paf_a$ok)) { mark("paf.csv", "refused"); paf_a <- NULL } else mark("paf.csv", "written")
  }
  if (paf_mode %in% c("causal", "both")) {
    assum <- NULL
    if (!is.null(opt[["assumptions"]]) && file.exists(opt[["assumptions"]])) {
      assum <- tryCatch(yaml::read_yaml(opt[["assumptions"]]), error = function(e) NULL)
    }
    tvc_hist <- tde_tvc_history_check(tvc, base, covariates, tvc_long)
    gate <- tde_causal_gate(assum, opt[["intervention"]], tvc, qc, tvc_hist)
    if (isTRUE(gate$ok)) {
      horizon_p <- num_opt("los-horizon", max(base$t_exit))
      tvc_grid <- tde_tvc_grid(base, tvc_long, tvc, max(1L, ceiling(horizon_p)))
      paf_c <- tde_paf_causal(base, terminal_mode, covariates, tvc, timepoints, horizon_p,
                              n_boot, seed, wt_trunc, gate, qc, tvc_grid, alpha)
      wdiag <- tde_weight_diagnostics(base, covariates, tvc, horizon_p, tvc_grid)
      if (!isTRUE(paf_c$ok)) { paf_c <- NULL; mark("weight_diagnostics.csv", "written") }
      else { mark("paf.csv", "written"); mark("weight_diagnostics.csv", "written") }
    } else {
      mark("weight_diagnostics.csv", "refused")
      if (is.null(paf_a)) mark("paf.csv", "refused")
    }
  } else mark("weight_diagnostics.csv", "not_requested")
} else { mark("paf.csv", "not_requested"); mark("weight_diagnostics.csv", "not_requested") }
if (!is.null(paf_a)) {
  for (i in seq_along(paf_a$time)) {
    et <- suppressWarnings(add_effect_rows(et, term = exposure_label, analysis_id = sprintf("paf_association_t%s", format(paf_a$time[i])),
      effect_type = "other", estimate = paf_a$paf[i], ci_low = paf_a$ci_low[i], ci_high = paf_a$ci_high[i],
      ci_level = 1 - alpha, n_unweighted = n_ms_eligible, n_events = as.integer(n_ms_death), weighted = FALSE,
      test_name = "Aalen-Johansen standardization", model_spec_hash = paf_a$hash,
      notes = sprintf("Measure: association-scale population attributable fraction at %s %s. The fraction of observed %s statistically associated with %s; not preventability.",
                      format(paf_a$time[i]), time_unit, tde_lower(death_label), tde_lower(exposure_label)),
      contrast = "association PAF: observed versus standardized no-exposure risk", validate = FALSE))
  }
}
# OPEN ISSUE (recorded in SKILL.md): spec sec 7.8 offers the opt-in column
# row_role = "estimand" for PAF rows, but ROW_ROLE_VOCAB in
# _shared/scripts/effect_table.R is a CLOSED vocabulary
# (study/pooled/subgroup_pooled/sensitivity) and rejects "estimand" as a hard
# error, and _shared is read-only for this module. The estimand therefore
# travels in the opt-in free-text `contrast` column and in `notes`, which
# carry the same information without breaking the shared validator.
if (!is.null(paf_c)) {
  for (i in seq_along(paf_c$time)) {
    et <- suppressWarnings(add_effect_rows(et, term = exposure_label, analysis_id = sprintf("paf_causal_t%s", format(paf_c$time[i])),
      effect_type = "other", estimate = paf_c$paf[i], ci_low = paf_c$ci_low[i], ci_high = paf_c$ci_high[i],
      ci_level = 1 - alpha, n_unweighted = n_ms_eligible, n_events = as.integer(n_ms_death), weighted = TRUE,
      test_name = "censor-at-exposure IPCW + weighted Aalen-Johansen", model_spec_hash = paf_c$hash,
      notes = sprintf("Measure: causal population attributable fraction at %s %s under the declared intervention and assumptions.",
                      format(paf_c$time[i]), time_unit),
      contrast = "causal PAF: observed versus standardized no-exposure risk", validate = FALSE))
  }
}

# One object decides which PAF estimands exist; the figure, the legend and
# results.json all read it, so they cannot name different estimands
# (gate blocker 2).
paf_panels <- Filter(Negate(is.null), list(paf_a, paf_c))
paf_estimands <- vapply(paf_panels, function(z) z$estimand, character(1))
R$paf_estimands <- paf_estimands

# ============================================================================
# Tables
# ============================================================================
msg("[8/9] writing tables, figures and drafts")

flow <- prep$flow
flow$step <- as.character(flow$step)
extra_flow <- data.frame(
  step = c("Primary time-dependent Cox eligible",
           "Landmark-eligible stays (primary landmark)",
           "Risk-set matching: exposure onsets retained",
           "Multi-state eligible",
           "PAF eligible"),
  n = c(nrow(base),
        if (!is.null(lm_res) && isTRUE(lm_res$ok))
          lm_res$table$n_eligible[which.min(abs(lm_res$table$landmark - lm_res$primary))] else NA_integer_,
        if (!is.null(mm) && isTRUE(mm$ok)) mm$n_matched_treated else NA_integer_,
        # the multi-state / cLOS / PAF branches run on incident-exposure
        # eligibility, which excludes prevalent (day-0) stays (spec sec 1.1)
        if (!is.null(ms_fit) && isTRUE(ms_fit$ok)) sum(base$exposure_class != "prevalent") else NA_integer_,
        if (!is.null(paf_a) || !is.null(paf_c)) sum(base$exposure_class != "prevalent") else NA_integer_),
  stringsAsFactors = FALSE)
flow <- rbind(flow, extra_flow)
names(flow) <- c("Step", "Stays")
wcsv(flow, Tpath("cohort_flow.csv"))
render_md_table(flow, title = "Table 1. Cohort construction and event history",
                footnote = sprintf("Analysis clock: elapsed %s since %s. Day-0 onsets are classified as prevalent with no artificial time offset.",
                                   time_unit, origin_label),
                path = Tpath("cohort_flow.md"))
mark("cohort_flow.csv", "written")

wcsv(signature, Tpath("naive_vs_td.csv"))
sig_disp <- data.frame(
  Endpoint = signature$endpoint, Exposure = signature$exposure,
  `N / events` = sprintf("%d / %d", signature$n, signature$n_events),
  `Naive HR` = sprintf("%s (%s)", tde_num(signature$naive_hr),
                       mapply(tde_ci, signature$naive_lo, signature$naive_hi)),
  `Time-dependent HR` = sprintf("%s (%s)", tde_num(signature$td_hr),
                                mapply(tde_ci, signature$td_lo, signature$td_hi)),
  `Naive/TD HR ratio` = tde_num(signature$hr_ratio),
  `Log-HR shift` = tde_num(signature$log_hr_shift),
  `Bias direction` = signature$bias_direction,
  check.names = FALSE, stringsAsFactors = FALSE)
names(sig_disp)[names(sig_disp) == "Naive HR"] <- sprintf("Naive ever-exposed HR (%s)", ci_label)
names(sig_disp)[names(sig_disp) == "Time-dependent HR"] <- sprintf("Time-dependent exposure HR (%s)", ci_label)
render_md_table(sig_disp, title = "Table 2. Naive versus time-dependent exposure classification",
                footnote = sprintf("Both models use the same %d patients, the same endpoint, the same adjustment set (%s), and the same adjustment status%s. Differences reflect exposure-time classification and are not a formal bias estimate.",
                                   nrow(base), tde_join(covariate_labels),
                                   if (length(design_terms))
                                     sprintf(", and both carry the same day-0 (prevalent) exposure indicator under the '%s' day-0 policy", day0_policy)
                                   else ""),
                path = Tpath("naive_vs_td.md"))
mark("naive_vs_td.csv", "written")

et_val <- suppressWarnings(validate_effect_table(et))
assert_ok <- isTRUE(et_val$ok)
if (!assert_ok) message("MS_NOTE: shared effect-table validation: ", paste(et_val$errors, collapse = " | "))
ms_flow_effects(et, prep$n_input, "baseline stays (not expanded intervals)")
wcsv(et, Tpath("cause_specific_effects.csv"))
et_hr <- et[et$effect_type == "HR", , drop = FALSE]
# format_effect_table_for_display(reader_facing = TRUE) deliberately drops the
# machine analysis_id, which left every row of this table reading "<exposure>"
# with no way to tell the naive death model from the time-dependent discharge
# model (a real defect found while reading the rendered table). The shared
# formatter still owns every NUMBER; two reader-facing identity columns are
# prepended to its output, derived from the same analysis_id, so the table is
# readable without putting a machine slug in front of a reader.
.aid_endpoint <- function(a) et_endpoint_label[[a]] %||% discharge_label
.aid_model <- function(a) et_model_label[[a]] %||% "Other"
et_effect_header <- sprintf("HR (%s)", ci_label)
# display_names is required, not just effect_label: under reader_facing = TRUE
# the shared formatter takes the estimate header from EFFECT_TABLE_DISPLAY_NAMES
# ("Estimate") and ignores effect_label, so writing into the header this module
# expects created a SECOND estimate column (caught by the new MUST-20 check).
et_md <- format_effect_table_for_display(et_hr, style = "generic", digits = 2,
                                         effect_label = et_effect_header,
                                         display_names = c(estimate = et_effect_header),
                                         reader_facing = TRUE)
# The shared formatter emits a comma CI separator; MUST-20 allows exactly one
# separator per document, so the estimate column is re-rendered through this
# module's tde_ci() (gate major 7). Every other column stays the shared
# formatter's own output.
et_md[[et_effect_header]] <- sprintf("%s (%s)", tde_num(et_hr$estimate),
                                     tde_ci(et_hr$ci_low, et_hr$ci_high))
et_md <- cbind(
  Endpoint = vapply(et_hr$analysis_id, .aid_endpoint, character(1), USE.NAMES = FALSE),
  Model = vapply(et_hr$analysis_id, .aid_model, character(1), USE.NAMES = FALSE),
  et_md, stringsAsFactors = FALSE)
render_md_table(et_md, title = "Table 2b. Hazard ratios from every fitted model",
                footnote = sprintf("HR, hazard ratio. Adjusted for %s. The Model column names the hazard each row estimates: every row is a cause-specific hazard ratio except the Fine-Gray row, which is a subdistribution hazard ratio and is not interchangeable with the others. Naive rows classify eventual exposure at admission and are shown only as a bias diagnostic; they are never an alternative estimate. The machine analysis identifier for every row is in the accompanying .csv.",
                                   tde_join(covariate_labels)),
                path = Tpath("cause_specific_effects.md"))
mark("cause_specific_effects.csv", "written")

if (!is.null(abs_tbl)) {
  ab <- abs_tbl
  ab$ci_level <- 1 - alpha
  ab$ci_method <- "complementary log-log on etm::trcov()"
  ab$at_risk <- tde_at_risk_counts(ms_fit, ab$time)
  wcsv(ab, Tpath("absolute_probabilities.csv"))
}
if (!is.null(occ)) {
  wcsv(occ, Tpath("state_occupation.csv"))
  tp_tbl <- occ[occ$state != "0", , drop = FALSE]
  names(tp_tbl)[names(tp_tbl) == "probability"] <- "transition_probability_from_admission"
  wcsv(tp_tbl, Tpath("transition_probabilities.csv"))
}
if (!is.null(fg) && isTRUE(fg$ok)) {
  wcsv(data.frame(analysis_id = "finegray_sd_death", endpoint = death_label,
                  exposure = exposure_label, sdhr = fg$row$hr, ci_low = fg$row$lo,
                  ci_high = fg$row$hi, p_value = fg$row$p,
                  expanded_rows = fg$n_expanded_rows, weight_min = fg$weight_min,
                  weight_max = fg$weight_max,
                  interpretation = "Subdistribution hazard association only; not a risk ratio and not an intervention effect on cumulative incidence.",
                  stringsAsFactors = FALSE), Tpath("finegray_sensitivity.csv"))
}
if (!is.null(lm_res) && isTRUE(lm_res$ok)) {
  lt <- lm_res$table
  lt$prespecification <- ifelse(abs(lt$landmark - lm_res$primary) < 1e-9, lm_res$primary_status, "sensitivity")
  wcsv(lt, Tpath("landmark_sensitivity.csv"))
}
if (!is.null(mm) && isTRUE(mm$ok)) {
  wcsv(data.frame(eligible_exposure_onsets = mm$n_eligible_treated,
                  matched_exposure_onsets = mm$n_matched_treated,
                  unmatched_exposure_onsets = mm$n_failed,
                  unique_controls = mm$unique_controls, controls_reused = mm$reuse_n,
                  match_ratio = match_ratio, caliper_sd_units = mm$caliper_sd,
                  caliper_raw_logit = mm$caliper_raw,
                  largest_realized_distance = mm$realized_distance_max,
                  onset_risk_score_model = mm$score_model,
                  control_later_exposure = control_later,
                  stringsAsFactors = FALSE), Tpath("riskset_support.csv"))
  bal <- mm$smd
  bal$variable_label <- tde_labels_vec(labels, bal$variable)
  bal$flag <- ifelse(is.finite(bal$smd_post) & abs(bal$smd_post) > 0.10, "above 0.10", "within 0.10")
  wcsv(bal[, c("variable_label", "smd_pre", "smd_post", "flag")], Tpath("riskset_balance.csv"))
}
if (!is.null(los)) {
  wcsv(data.frame(horizon = los$horizon, time_unit = time_unit,
                  total_clos = los$point$total, ci_low = los$ci[1], ci_high = los$ci[2],
                  discharge_component = los$point$discharge,
                  discharge_ci_low = los$ci_discharge[1], discharge_ci_high = los$ci_discharge[2],
                  death_component = los$point$death,
                  death_ci_low = los$ci_death[1], death_ci_high = los$ci_death[2],
                  bootstrap_successful = los$boot$successful, bootstrap_requested = los$boot$requested,
                  seed = los$boot$seed, ci_method = los$boot$ci_method,
                  estimator = "etm::clos (Schulgen-Schumacher multi-state)",
                  stringsAsFactors = FALSE), Tpath("excess_los.csv"))
  wcsv(naive_los, Tpath("naive_los_comparator.csv"))
  wcsv(data.frame(branch = c("cLOS total", "cLOS discharge component", "cLOS death component"),
                  successful = los$boot$successful, requested = los$boot$requested,
                  seed = los$boot$seed, method = los$boot$ci_method,
                  stringsAsFactors = FALSE), Qpath("bootstrap_diagnostics.csv"))
}
paf_rows <- list()
for (p in list(paf_a, paf_c)) {
  if (is.null(p)) next
  ceil <- if (identical(p$estimand, "causal"))
    "Preventable fraction under the specified hypothetical intervention and the recorded assumptions."
  else sprintf("The fraction of observed %s statistically associated with the exposure by time t; not preventability.",
               tde_lower(death_label))
  paf_rows[[length(paf_rows) + 1]] <- data.frame(
    estimand = p$estimand, time = p$time, time_unit = time_unit,
    observed_death_risk = p$observed_risk, standardized_no_exposure_risk = p$standardized_risk,
    paf = p$paf, ci_low = p$ci_low, ci_high = p$ci_high,
    bootstrap_successful = p$boot_successful, bootstrap_requested = p$boot_requested,
    weight_ess = if (identical(p$estimand, "causal")) p$weights$ess else NA_real_,
    claim_ceiling = ceil, stringsAsFactors = FALSE)
}
if (length(paf_rows)) wcsv(do.call(rbind, paf_rows), Tpath("paf.csv"))
if (!is.null(wdiag)) wcsv(wdiag, Qpath("weight_diagnostics.csv"))
if (!is.null(ph_tbl)) wcsv(ph_tbl, Qpath("ph_diagnostics.csv"))

# ============================================================================
# Figures
# ============================================================================
figures <- character(0)
open_png <- function(path, w = 2100, h = 1500, res = 300) {
  grDevices::png(path, width = w, height = h, res = res, bg = "white", type = "cairo")
}
save_twin <- function(draw, png_path, pdf_path = NULL, w = 7, h = 5) {
  if(ms_content_p1_active()) {
    if(is.null(pdf_path)) pdf_path <- sub("\\.png$",".pdf",png_path)
    ms_content_base_save(png_path,pdf_path,draw,w,h)
    figures <<- c(figures,pdf_path,png_path)
    return(TRUE)
  }
  open_png(png_path, w = w * 300, h = h * 300, res = 300)
  ok <- tryCatch({ draw(); TRUE }, error = function(e) { message("MS_NOTE: ", conditionMessage(e)); FALSE })
  grDevices::dev.off()
  if (!is.null(pdf_path)) {
    grDevices::cairo_pdf(pdf_path, width = w, height = h, bg = "white")
    tryCatch(draw(), error = function(e) NULL)
    grDevices::dev.off()
    figures <<- c(figures, pdf_path)
  }
  figures <<- c(figures, png_path)
  ok
}

# ---- Figure 1: naive vs TD forest (module-owned, base graphics) -------------
# forestploter is no longer used here. Two things it cannot do are required:
#   * MUST-20 allows ONE confidence-interval separator per document, and
#     _shared/scripts/forest.R hard-codes a hyphen inside the plotted effect
#     string while every other surface of this module emits an en dash
#     (gate major 7). _shared is read-only for this module.
#   * A single "Favours exposure / Favours no exposure" arrow pair cannot serve
#     two endpoints of opposite desirability: a discharge-alive HR below 1 is a
#     longer stay, which that axis would label as favouring exposure
#     (gate major 9). The arrows are dropped and each endpoint gets its own
#     interpretation line instead.
f1_png <- Fpath("naive_vs_td_forest.png"); f1_pdf <- Fpath("naive_vs_td_forest.pdf")
f1_rows <- list()
for (i in seq_len(nrow(signature))) {
  f1_rows[[length(f1_rows) + 1]] <- data.frame(
    kind = "header", label = signature$endpoint[i], model = NA_character_,
    est = NA_real_, lo = NA_real_, hi = NA_real_, n = NA_integer_, ne = NA_integer_,
    stringsAsFactors = FALSE)
  f1_rows[[length(f1_rows) + 1]] <- data.frame(
    kind = "est", label = "Naive ever-exposed", model = "naive",
    est = signature$naive_hr[i], lo = signature$naive_lo[i], hi = signature$naive_hi[i],
    n = signature$n[i], ne = signature$n_events[i], stringsAsFactors = FALSE)
  f1_rows[[length(f1_rows) + 1]] <- data.frame(
    kind = "est", label = "Time-dependent exposure", model = "td",
    est = signature$td_hr[i], lo = signature$td_lo[i], hi = signature$td_hi[i],
    n = signature$n[i], ne = signature$n_events[i], stringsAsFactors = FALSE)
}
fr <- do.call(rbind, f1_rows); rownames(fr) <- NULL
# The axis always contains the null and every plotted interval; a clamp, if it
# ever bites, is declared in the footnote rather than applied silently.
fp_lim_raw <- range(c(fr$lo, fr$hi, 1), na.rm = TRUE)
fp_lim <- c(max(0.02, fp_lim_raw[1] * 0.7), min(50, fp_lim_raw[2] * 1.4))
fp_clamped <- fp_lim[1] > fp_lim_raw[1] || fp_lim[2] < fp_lim_raw[2]
f1_direction <- if (identical(terminal_mode, "cause_specific")) {
  sprintf("A hazard ratio above 1 is a higher cause-specific hazard of %s. For %s a hazard ratio below 1 is a slower transition, and therefore a longer stay: neither end of this axis favours exposure.",
          tde_lower(death_label), tde_lower(discharge_label))
} else {
  sprintf("A hazard ratio above 1 is a higher cause-specific hazard of %s.", tde_lower(discharge_label))
}

draw1 <- function() {
  nr <- nrow(fr)
  yy <- rev(seq_len(nr))
  ylim <- c(0.35, nr + 0.95)
  ## Conventional 1-2-5 ladder on the log axis (pretty(log()) printed e^k
  ## values such as 0.14/0.37/2.70/7.40 -- 2026-08-23 figure review).
  ladder <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 3, 5, 10, 20, 50, 100)
  ticks <- ladder[ladder >= fp_lim[1] & ladder <= fp_lim[2]]
  if (length(ticks) > 7) ticks <- setdiff(ticks, c(0.02, 0.25, 3, 20))
  if (length(ticks) < 3) ticks <- signif(exp(seq(log(fp_lim[1]), log(fp_lim[2]), length.out = 5)), 2)
  graphics::layout(matrix(1:3, nrow = 1), widths = c(3.0, 4.2, 2.8))
  ## oma bottom 7.0 (was 6.0): the last wrapped footnote line was shaved at
  ## the canvas edge.
  graphics::par(oma = c(7.0, 0.6, 2.6, 0.6), bg = "white")
  common_mar <- c(if(ms_content_p1_active()) 4.8 else 3.2, 0.4, 1.0, 0.4)

  graphics::par(mar = common_mar)
  graphics::plot(NA, xlim = c(0, 1), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  graphics::text(0, nr + 0.75, "Endpoint and exposure classification",
                 adj = c(0, 0.5), font = 2, cex = 0.82)
  for (i in seq_len(nr)) {
    if (identical(fr$kind[i], "header")) {
      graphics::text(0, yy[i], fr$label[i], adj = c(0, 0.5), font = 2, cex = 0.82)
    } else {
      graphics::text(0.07, yy[i], fr$label[i], adj = c(0, 0.5), cex = 0.78, col = "grey20")
    }
  }

  graphics::par(mar = common_mar)
  graphics::plot(NA, xlim = log(fp_lim), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  graphics::abline(v = 0, col = "grey45", lty = 2)
  for (i in which(fr$kind == "est")) {
    if(ms_content_p1_active()) ms_content_ci_segments(max(fr$lo[i],fp_lim[1]),min(fr$hi[i],fp_lim[2]),yy[i],transform=log,lwd=2,col="grey25")
    else graphics::segments(log(max(fr$lo[i], fp_lim[1])), yy[i],
                       log(min(fr$hi[i], fp_lim[2])), yy[i], lwd = 2, col = "grey25")
    graphics::points(log(fr$est[i]), yy[i], pch = if (identical(fr$model[i], "td")) 15 else 22,
                     cex = 1.4, col = "grey15", bg = "white")
  }
  graphics::axis(1, at = log(ticks), labels = format(ticks, trim = TRUE), cex.axis = 0.78,
                 col = "grey40", col.axis = "grey20")
  graphics::mtext(if(ms_content_p1_active()) paste(ms_content_label(roles$terminal_event),sprintf("Cause-specific hazard ratio (%s), log scale",ci_label),sep="\n") else sprintf("Cause-specific hazard ratio (%s), log scale", ci_label),
                  side = 1, line = if(ms_content_p1_active()) 3.4 else 2.1, cex = 0.72, col = "grey20")
  graphics::par(mar = common_mar)
  graphics::plot(NA, xlim = c(0, 1), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  graphics::text(0, nr + 0.75, sprintf("HR (%s)", ci_label), adj = c(0, 0.5), font = 2, cex = 0.82)
  graphics::text(1, nr + 0.75, "N / events", adj = c(1, 0.5), font = 2, cex = 0.82)
  for (i in which(fr$kind == "est")) {
    graphics::text(0, yy[i], sprintf("%s (%s)", tde_num(fr$est[i]), tde_ci(fr$lo[i], fr$hi[i])),
                   adj = c(0, 0.5), cex = 0.78, col = "grey20")
    graphics::text(1, yy[i], sprintf("%d / %d", fr$n[i], fr$ne[i]), adj = c(1, 0.5),
                   cex = 0.78, col = "grey20")
  }

  if(!ms_content_p1_active()) graphics::mtext("Figure 1. Naive versus time-dependent exposure classification",
                  side = 3, outer = TRUE, line = 0.5, font = 2, cex = 0.95, adj = 0)
  foot <- c(f1_direction,
            sprintf("Open squares are the naive ever-exposed series and filled squares the time-dependent series. Adjusted for %s. Both series use the same %d patients and the same adjustment set; the naive series is a bias diagnostic, never an alternative estimate.",
                    tde_join(covariate_labels), nrow(base)),
            if (fp_clamped) sprintf("The hazard-ratio axis is truncated to %.2f%s%.2f; no plotted confidence interval extends beyond it.",
                                    fp_lim[1], TDE_EN_DASH, fp_lim[2]) else NULL)
  # One mtext per wrapped line, anchored from the OUTER edge inward. A single
  # multi-line string anchored at one `line` grew upward as the footnote grew
  # and struck through the axis label (caught by reading the rendered PNG).
  fl <- strwrap(paste(foot, collapse = " "), width = 165)
  if(!ms_content_p1_active()) for (i in seq_along(fl)) {
    graphics::mtext(fl[i], side = 1, outer = TRUE,
                    line = 5.1 - (length(fl) - i) * 0.85,
                    cex = 0.66, col = "grey30", adj = 0)
  }
}
if(ms_content_p1_active()) {
    attr(draw1,"content_title") <- "";attr(draw1,"content_caption") <- ""
    attr(draw1,"content_variables") <- roles$terminal_event
    attr(draw1,"content_reference") <- paste0("The hazard-ratio reference line is one. Both classifications use the same adjustment set; baseline classification is a bias diagnostic. ",f1_direction,if(fp_clamped) sprintf(" The displayed axis is truncated to %.2f through %.2f.",fp_lim[1],fp_lim[2]) else "")
  }
f1_ok <- save_twin(draw1, f1_png, f1_pdf, 11, 1.60 + 0.42 * nrow(fr))
mark("naive_vs_td_forest.png", if (isTRUE(f1_ok)) "written" else "failed")

# ---- Figure 2: landmark sensitivity ----------------------------------------
if (!is.null(lm_res) && isTRUE(lm_res$ok)) {
  key <- if ("death" %in% names(endpoints)) "death" else "discharge"
  sub <- lm_res$table[lm_res$table$endpoint_key == key & lm_res$table$supported, , drop = FALSE]
  td_ref <- if (!is.null(fits_td[[key]])) fits_td[[key]]$row$hr else NA_real_
  if (nrow(sub)) {
    draw2 <- function() {
      graphics::par(mar = c(6.5, 6.5, 3.2, 1.4), bg = "white", xpd = FALSE)
      xr <- range(c(sub$ci_low, sub$ci_high, td_ref, 1), na.rm = TRUE)
      xr <- c(xr[1] * 0.85, xr[2] * 1.15)
      graphics::plot(NA, xlim = log(xr), ylim = c(0.5, nrow(sub) + 1.1), yaxt = "n",
                     xaxt = "n", xlab = "", ylab = "",
                     main = if(ms_content_p1_active()) NULL else "Figure 2. Landmark sensitivity analysis")
      ticks <- pretty(xr, 5); ticks <- ticks[ticks > 0]
      graphics::axis(1, at = log(ticks), labels = format(ticks))
      graphics::mtext(sprintf("Adjusted cause-specific hazard ratio for %s (%s)", tde_lower(endpoints[[key]]), ci_label),
                      side = 1, line = 2.6)
      graphics::abline(v = 0, col = "grey40", lty = 2)
      if (is.finite(td_ref)) graphics::abline(v = log(td_ref), col = "#1b7a74", lty = 3, lwd = 2)
      for (i in seq_len(nrow(sub))) {
        y <- nrow(sub) - i + 1
        if(ms_content_p1_active()) ms_content_ci_segments(sub$ci_low[i],sub$ci_high[i],y,transform=log,lwd=2,col="grey25")
        else graphics::segments(log(sub$ci_low[i]), y, log(sub$ci_high[i]), y, lwd = 2, col = "grey25")
        pre <- abs(sub$landmark[i] - lm_res$primary) < 1e-9 && identical(lm_res$primary_status, "prespecified")
        graphics::points(log(sub$hr[i]), y, pch = if (pre) 15 else 22, cex = 1.5,
                         col = "grey15", bg = "white")
      }
      graphics::axis(2, at = rev(seq_len(nrow(sub))),
                     labels = sprintf("%s %s", format(sub$landmark), time_unit), las = 1, cex.axis = 0.85)
      graphics::mtext("Landmark", side = 2, line = 5, cex = 0.95)
      # A "favours" arrow is only meaningful when a lower hazard is the better
      # outcome. That holds for the death endpoint; for a discharge-alive
      # endpoint a lower hazard is a longer stay, so the panel gets neutral
      # direction words instead (same reasoning as Figure 1, gate major 9).
      dir_lab <- if (identical(key, "death")) c("Favours exposure", "Favours no exposure")
      else c(sprintf("Lower hazard of %s with exposure", tde_lower(endpoints[[key]])),
             sprintf("Higher hazard of %s with exposure", tde_lower(endpoints[[key]])))
      graphics::mtext(dir_lab, side = 1, line = 4.0,
                      at = c(log(xr[1]), log(xr[2])), adj = c(0, 1), cex = 0.8, col = "grey30")
      # Opaque key box: both reference lines are vertical and span the whole
      # panel, so a transparent key is struck through in either top corner.
      graphics::legend("topleft", bg = "white", box.col = "grey80", cex = 0.75,
                       legend = c("Prespecified landmark", "Data-driven sensitivity",
                                  "Time-dependent primary estimate"),
                       pch = c(15, 22, NA), lty = c(NA, NA, 3), lwd = c(NA, NA, 2),
                       col = c("grey15", "grey15", "#1b7a74"), pt.bg = "white")
    }
if(ms_content_p1_active()) {
    attr(draw2,"content_title") <- "";attr(draw2,"content_caption") <- ""
    attr(draw2,"content_variables") <- ms_content_variables(c(endpoints[[key]]))
    attr(draw2,"content_reference") <- "The hazard-ratio reference is one; the dotted line is the primary time-dependent estimate."
  }
    save_twin(draw2, Fpath("landmark_sensitivity.png"), Fpath("landmark_sensitivity.pdf"), 7.5, 5)
    mark("landmark_sensitivity.png", "written")
  } else mark("landmark_sensitivity.png", "not_applicable")
} else mark("landmark_sensitivity.png", if (want("landmark")) "refused" else "not_requested")

# ---- Figure 3: state diagram + state occupation ----------------------------
if (!is.null(ms_fit) && isTRUE(ms_fit$ok)) {
  four <- identical(terminal_mode, "cause_specific")
  # Long state names are wrapped to the box width instead of being drawn as one
  # line: "Admitted with ICU-acquired bloodstream infection" overflowed its box
  # and struck through an arrow before this (a real defect found here).
  wrap_box <- function(txt, width = 22) strsplit(paste(strwrap(txt, width = width), collapse = "\n"), "\n")[[1]]
  draw3 <- function() {
    graphics::par(mar = c(3.0, 0.8, 3.2, 0.8), bg = "white")
    graphics::plot(NA, xlim = c(0, 100), ylim = c(0, 100), axes = FALSE, xlab = "", ylab = "",
                   main = if(ms_content_p1_active()) NULL else "Figure 3a. Allowed transitions in the multi-state model")
    bx <- function(cx, cy, txt, terminal = FALSE, hw = 21, hh = 11) {
      graphics::rect(cx - hw, cy - hh, cx + hw, cy + hh,
                     col = if (terminal) "#e9eef2" else "white",
                     border = "grey25", lwd = if (terminal) 2.6 else 1.2)
      lines_txt <- wrap_box(txt)
      n <- length(lines_txt)
      ys <- cy + (seq(n, 1) - (n + 1) / 2) * 5.4
      graphics::text(cx, ys, lines_txt, cex = 0.72)
      invisible(c(cx = cx, cy = cy, hw = hw, hh = hh))
    }
    # arrows stop at the box border so an arrowhead never lands inside a box
    ar <- function(a, b) {
      dx <- b[["cx"]] - a[["cx"]]; dy <- b[["cy"]] - a[["cy"]]
      sc_a <- min(if (dx != 0) a[["hw"]] / abs(dx) else Inf, if (dy != 0) a[["hh"]] / abs(dy) else Inf)
      sc_b <- min(if (dx != 0) b[["hw"]] / abs(dx) else Inf, if (dy != 0) b[["hh"]] / abs(dy) else Inf)
      graphics::arrows(a[["cx"]] + dx * sc_a, a[["cy"]] + dy * sc_a,
                       b[["cx"]] - dx * sc_b, b[["cy"]] - dy * sc_b,
                       length = 0.09, col = "grey35", lwd = 1.4)
    }
    s0 <- bx(24, 78, state_labels[["0"]])
    s1 <- bx(24, 30, state_labels[["1"]])
    if (four) {
      s2 <- bx(76, 78, state_labels[["2"]], TRUE)
      s3 <- bx(76, 30, state_labels[["3"]], TRUE)
      ar(s0, s1); ar(s0, s2); ar(s0, s3); ar(s1, s2); ar(s1, s3)
      note <- "Shaded boxes with a heavy border are terminal states. No backward transition is allowed."
    } else {
      s2 <- bx(76, 54, state_labels[["2"]], TRUE)
      ar(s0, s1); ar(s0, s2); ar(s1, s2)
      note <- "Terminal cause is not recorded, so discharge alive and death are collapsed into one exit state."
    }
    if(!ms_content_p1_active()) graphics::mtext(note, side = 1, line = 1.0, cex = 0.7, col = "grey35")
  }
if(ms_content_p1_active()) {
    attr(draw3,"content_title") <- "";attr(draw3,"content_caption") <- ""
    attr(draw3,"content_variables") <- character()
    attr(draw3,"content_axis_variables_verified") <- TRUE
    attr(draw3,"content_reference") <- "Allowed transitions in the declared state model; no confidence intervals are estimated for this structural diagram."
  }
  save_twin(draw3, Fpath("state_diagram.png"), NULL, 7.5, 5)
  mark("state_diagram.png", "written")

  # Two panels: the stacked probabilities on top, the state key and the
  # number-under-observation row underneath. Drawing the key inside the panel
  # put it on top of the data (a real defect found here).
  draw4 <- function() {
    tms <- unique(occ$time)
    states <- unique(occ$state)
    cols <- c("#cfe3e1", "#5f9ea0", "#e8c37e", "#b8564c")[seq_along(states)]
    mat <- vapply(states, function(s) occ$probability[occ$state == s], numeric(length(tms)))
    cum <- t(apply(mat, 1, cumsum))
    xmax <- max(tms)
    graphics::layout(matrix(c(1, 2), nrow = 2), heights = c(3.4, 1.3))
    graphics::par(mar = c(3.6, 5.0, 3.0, 1.4), bg = "white")
    graphics::plot(NA, xlim = c(0, xmax), ylim = c(0, 1), xlab = "", yaxs = "i", xaxs = "i",
                   ylab = if(ms_content_p1_active()) paste("State-occupation probability",ms_content_label(opt[["terminal-event"]]),sep="\n") else "State-occupation probability",
                   main = if(ms_content_p1_active()) NULL else "Figure 3. State occupation after admission")
    prev <- rep(0, length(tms))
    for (k in seq_along(states)) {
      graphics::polygon(c(tms, rev(tms)), c(cum[, k], rev(prev)), col = cols[k], border = NA)
      prev <- cum[, k]
    }
    graphics::box()
    graphics::mtext(sprintf("%s since %s", tools::toTitleCase(time_unit), origin_label), side = 1, line = 2.3)
    tk <- pretty(c(0, xmax), 6)
    tk <- tk[tk >= 0 & tk <= xmax]
    # At the origin every analysed stay is under observation; etm's risk set
    # starts at the first event time, so t = 0 is filled in explicitly instead
    # of printing NA under the axis (a real defect found here).
    nr <- tde_at_risk_counts(ms_fit, tk)
    nr[!is.finite(nr) & tk <= min(tms)] <- as.integer(sum(base$exposure_class != "prevalent"))
    graphics::par(mar = c(0.2, 5.0, 0.2, 1.4))
    graphics::plot(NA, xlim = c(0, xmax), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "", xaxs = "i")
    # xpd = NA: the t = 0 count sits on the panel's left edge and was being
    # clipped in half by the default clipping region (a real defect found here).
    graphics::text(0, 9.4, "Number under observation", adj = c(0, 0.5), cex = 0.74,
                   col = "grey25", xpd = NA)
    graphics::text(tk, 6.6, labels = ifelse(is.na(nr), "", format(nr)), cex = 0.8,
                   col = "grey25", xpd = NA)
    graphics::legend("bottom", legend = unlist(state_labels, use.names = FALSE), fill = cols,
                     border = "grey40", bty = "n", cex = 0.78, ncol = 2, title = "State",
                     title.adj = 0, x.intersp = 0.7)
  }
if(ms_content_p1_active()) {
    attr(draw4,"content_title") <- "";attr(draw4,"content_caption") <- ""
    attr(draw4,"content_variables") <- unique(c(opt[["terminal-event"]],ms_content_variables(c(death_label,discharge_label,origin_label))))
    attr(draw4,"content_reference") <- "State occupation probabilities start at admission; no confidence intervals are computed for this stacked display."
  }
  save_twin(draw4, Fpath("state_occupation.png"), Fpath("state_occupation.pdf"), 8, 6)
  mark("state_occupation.png", "written")
} else { mark("state_diagram.png", "not_requested"); mark("state_occupation.png", "not_requested") }

# ---- Figure 4: PAF curve ----------------------------------------------------
# One panel per RELEASED estimand, drawn from paf_panels -- the same object the
# drafted legend is written from. Picking the plotted series independently of
# the legend let a "Causal" title sit over an "Association" legend under
# --paf-mode both (gate blocker 2).
if (length(paf_panels)) {
  draw5 <- function() {
    graphics::par(mfrow = c(1, length(paf_panels)), oma = c(3.4, 0.4, 2.6, 0.4), bg = "white")
    for (pp in paf_panels) {
      graphics::par(mar = c(3.4, 5.0, 2.4, 1.0))
      yr <- range(c(pp$paf, pp$ci_low, pp$ci_high, 0), na.rm = TRUE)
      pad <- max(0.05, 0.15 * diff(yr))
      graphics::plot(pp$time, pp$paf, type = "n", ylim = c(yr[1] - pad, yr[2] + pad),
                     xlim = range(c(0, pp$time)),
                     xlab = "", ylab = sprintf("Population attributable fraction (%s)", ci_label),
                     main = sprintf("%s estimand", tools::toTitleCase(pp$estimand)),
                     cex.main = 0.95)
      graphics::abline(h = 0, col = "grey40", lty = 2)
      # only draw a whisker where the interval has nonzero length: a zero-length
      # arrow is dropped by R with a warning and leaves the point unmarked
      has_ci <- is.finite(pp$ci_low) & is.finite(pp$ci_high) &
        (pp$ci_high - pp$ci_low) > 1e-10
      if (any(has_ci)) {
        if(ms_content_p1_active()) ms_content_ci_arrows(pp$time[has_ci],pp$ci_low[has_ci],pp$ci_high[has_ci],code=3,angle=90,length=.05,col="grey30",lwd=1.6)
        else graphics::arrows(pp$time[has_ci], pp$ci_low[has_ci],
                         pp$time[has_ci], pp$ci_high[has_ci],
                         code = 3, angle = 90, length = 0.05, col = "grey30", lwd = 1.6)
      }
      graphics::lines(pp$time, pp$paf, col = "#1b7a74", lwd = 2)
      graphics::points(pp$time, pp$paf, pch = 19, col = "#1b7a74", cex = 1.2)
      graphics::mtext(sprintf("%s since %s", tools::toTitleCase(time_unit), origin_label),
                      side = 1, line = 2.2, cex = 0.72)
    }
    if(!ms_content_p1_active()) graphics::mtext("Figure 4. Time-dependent population attributable fraction",
                    side = 3, outer = TRUE, line = 0.5, font = 2, cex = 0.95, adj = 0)
    if(!ms_content_p1_active()) graphics::mtext("The dashed line marks a fraction of zero. Negative estimates are shown as computed and are never clipped.",
                    side = 1, outer = TRUE, line = 1.4, cex = 0.66, col = "grey30", adj = 0)
  }
if(ms_content_p1_active()) {
    attr(draw5,"content_title") <- "";attr(draw5,"content_caption") <- ""
    attr(draw5,"content_variables") <- ms_content_variables(c(death_label,origin_label))
    attr(draw5,"content_reference") <- "The dashed line marks a fraction of zero; negative estimates are displayed without clipping."
  }
  save_twin(draw5, Fpath("paf_curve.png"), Fpath("paf_curve.pdf"),
            if (length(paf_panels) > 1) 11 else 7, 5)
  mark("paf_curve.png", "written")
} else mark("paf_curve.png", if (want("paf")) "refused" else "not_requested")

# ============================================================================
# Drafts
# ============================================================================
have_multistate_los <- !is.null(los)
have <- list(landmark = !is.null(lm_res) && isTRUE(lm_res$ok),
             matching = !is.null(mm) && isTRUE(mm$ok),
             multistate = !is.null(los),
             paf = !is.null(paf_a) || !is.null(paf_c))
death_key <- if ("death" %in% names(fits_td)) "death" else names(fits_td)[1]

m_parts <- list(
  cohort = tde_methods_cohort(R),
  cox = tde_methods_cox(R),
  finegray = if (!is.null(fg) && isTRUE(fg$ok)) tde_methods_finegray() else NULL,
  landmark = if (have$landmark) tde_methods_landmark(R, lm_res) else NULL,
  matching = if (have$matching) tde_methods_matching(R, mm) else NULL,
  clos = if (have$multistate) tde_methods_clos(R, los) else NULL,
  paf_assoc = if (!is.null(paf_a)) tde_methods_paf_association(R, paf_a) else NULL,
  paf_causal = if (!is.null(paf_c)) tde_methods_paf_causal(R, gate) else NULL,
  software = software_statement(c("survival", "mstate", "etm", "boot"), alpha = alpha))

sig_death <- signature[signature$endpoint == endpoints[[death_key]], , drop = FALSE][1, ]
sig_other <- signature[signature$endpoint != endpoints[[death_key]], , drop = FALSE]
r_parts <- list(
  signature = tde_results_signature(R, sig_death),
  discharge = if (nrow(sig_other)) tde_results_discharge(R, sig_other[1, ]) else NULL,
  absolute = if (!is.null(abs_tbl)) tde_results_absolute(R, abs_tbl) else NULL,
  finegray = if (!is.null(fg) && isTRUE(fg$ok)) tde_results_finegray(R, fg) else NULL,
  landmark = if (have$landmark) tde_results_landmark(R, lm_res, death_key,
                                                     if (!is.null(fits_td[[death_key]])) fits_td[[death_key]]$row$hr else NA_real_) else NULL,
  matching = if (have$matching) tde_results_matching(R, mm, mm_fits[[death_key]] %||% list(ok = FALSE),
                                                     endpoints[[death_key]]) else NULL,
  clos = if (have$multistate) tde_results_clos(R, los, naive_los) else NULL,
  paf_assoc = if (!is.null(paf_a)) tde_results_paf_association(R, paf_a) else NULL,
  paf_causal = if (!is.null(paf_c)) tde_results_paf_causal(R, paf_c) else NULL)

methods_lines <- tde_methods_doc(R, m_parts)
results_lines <- tde_results_doc(R, r_parts)
legend_lines <- c("# Figure legends", "", tde_figure_legends(R, have))
shell_lines <- tde_table_shells(R, have)
wtxt(methods_lines, Dpath("methods.md"))
wtxt(results_lines, Dpath("results.md"))
wtxt(legend_lines, Dpath("figure_legends.md"))
wtxt(shell_lines, Dpath("table_shells.md"))

# ============================================================================
# TD-19 label scan and TD-20 output verification
# ============================================================================
msg("[9/9] guardrail release gates and provenance")
reader_files <- c(list.files(file.path(outdir, "tables"), pattern = "\\.md$", full.names = TRUE),
                  list.files(file.path(outdir, "draft"), pattern = "\\.md$", full.names = TRUE))
texts <- stats::setNames(lapply(reader_files, function(f) readLines(f, warn = FALSE, encoding = "UTF-8")),
                         basename(reader_files))
texts[["figure text"]] <- c(unlist(state_labels, use.names = FALSE), exposure_label, covariate_labels,
                            death_label, discharge_label, origin_label)
protected <- unique(c(exposure_key, covariates, tvc))

# TD-20's action, applied to every release-gate failure: "Remove partial
# publication artifacts but retain QC/provenance". Before this, a stop at the
# gate left 19 finished tables, figures and drafts on disk with no QC file and
# no provenance directory at all (gate blocker 5). The COVERAGE half of TD-19
# already ran before the output directory existed, so the common missing-label
# case never reaches this point.
release_purge <- function() {
  for (sub in c("tables", "figures", "draft")) {
    unlink(file.path(outdir, sub), recursive = TRUE, force = TRUE)
  }
  for (k in names(artifact_status)) artifact_status[[k]] <<- "refused"
}
label_err <- tryCatch({ tde_check_labels(protected, labels, texts, qc); NULL },
                      error = function(e) e)

results_json <- list(
  module = "time-dependent-exposure", prefix = prefix,
  analysis = analysis, terminal_mode = terminal_mode, time_unit = time_unit,
  alpha = alpha, ci_level = 1 - alpha, ci_label = ci_label, seed = seed, bootstrap = n_boot,
  day0_policy = day0_policy, design_terms = as.list(design_terms),
  los_horizon = if (have_multistate_los) los$horizon else NULL,
  cohort = list(n_input = prep$n_input, n_analysed = nrow(base),
                n_incident = R$n_incident, n_prevalent = R$n_prevalent, n_never = R$n_never,
                n_death = R$n_death, n_discharge = R$n_discharge, n_censored = R$n_censored,
                cohort_hash = prep$cohort_hash, interval_hash = attr(td_long, "interval_hash"),
                n_intervals = nrow(td_long)),
  labels = list(exposure = exposure_label, death = death_label, discharge = discharge_label,
                origin = origin_label, covariates = as.list(covariate_labels)),
  signature = as.list(signature),
  timepoints = timepoints,
  absolute_probabilities = if (!is.null(abs_tbl)) as.list(abs_tbl) else NULL,
  finegray = if (!is.null(fg) && isTRUE(fg$ok)) list(sdhr = fg$row$hr, ci_low = fg$row$lo,
                                                     ci_high = fg$row$hi, p_value = fg$row$p,
                                                     expanded_rows = fg$n_expanded_rows) else NULL,
  landmark = if (have$landmark) list(primary = lm_res$primary, status = lm_res$primary_status,
                                     source = lm_res$source, table = as.list(lm_res$table)) else NULL,
  matching = if (have$matching) list(eligible = mm$n_eligible_treated, matched = mm$n_matched_treated,
                                     unmatched = mm$n_failed, unique_controls = mm$unique_controls,
                                     reuse = mm$reuse_n, max_smd_post = mm$max_smd_post) else NULL,
  excess_los = if (have$multistate) list(horizon = los$horizon, total = los$point$total,
                                         ci_low = los$ci[1], ci_high = los$ci[2],
                                         discharge_component = los$point$discharge,
                                         death_component = los$point$death,
                                         bootstrap_successful = los$boot$successful,
                                         bootstrap_requested = los$boot$requested) else NULL,
  naive_los = if (have$multistate) as.list(naive_los) else NULL,
  paf_estimand = if (length(paf_estimands)) paf_estimands else NULL,
  paf = if (have$paf) lapply(Filter(Negate(is.null), list(paf_a, paf_c)), function(p)
    list(estimand = p$estimand, time = p$time, observed_risk = p$observed_risk,
         standardized_risk = p$standardized_risk, paf = p$paf,
         ci_low = p$ci_low, ci_high = p$ci_high,
         bootstrap_successful = p$boot_successful, bootstrap_requested = p$boot_requested)) else NULL,
  artifact_status = artifact_status)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  wtxt(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 12, pretty = TRUE,
                        null = "null", na = "null"), Ppath("results.json"))
}

cross <- list(
  `Table 2 naive HR` = tde_cross_check("Table 2 naive HR",
    as.numeric(sub("^([0-9.-]+).*$", "\\1", sig_disp[[sprintf("Naive ever-exposed HR (%s)", ci_label)]])),
    round(signature$naive_hr, 2)),
  `Table 2 time-dependent HR` = tde_cross_check("Table 2 time-dependent HR",
    as.numeric(sub("^([0-9.-]+).*$", "\\1", sig_disp[[sprintf("Time-dependent exposure HR (%s)", ci_label)]])),
    round(signature$td_hr, 2)),
  `effect table matches signature` = tde_cross_check("effect table matches signature",
    et$estimate[et$analysis_id == sprintf("td_cs_%s", death_key)], sig_death$td_hr),
  `effect table schema` = list(ok = assert_ok,
    reason = sprintf("the shared effect table failed validate_effect_table(): %s",
                     paste(et_val$errors, collapse = "; "))))
if (have$multistate) {
  cross[["excess LOS prose"]] <- tde_cross_check("excess LOS prose",
    as.numeric(sprintf("%.2f", los$point$total)), round(results_json$excess_los$total, 2))
}
if (!is.null(occ)) {
  sums <- tapply(occ$probability, occ$time, sum)
  cross[["state probabilities sum to 1"]] <- list(
    ok = all(abs(sums - 1) < 1e-8),
    reason = sprintf("state-occupation probabilities depart from 1 by up to %.3g", max(abs(sums - 1))))
}
ver <- tde_check_outputs(outdir, unique(figures), cross, qc)

qc_tbl <- tde_qc_table(qc, TDE_QC_CODES)
wcsv(qc_tbl, Qpath("qc.csv"))
wtxt(tde_render_qc_md(qc_tbl, prefix), Qpath("qc.md"))

# MUST-28: one row per fitted or estimated object, with the formula that
# defines it. The formula column is what makes --day0-policy auditable: the
# prevalent (day-0) indicator is visible in the model right-hand side.
hash_rows <- list()
add_hash <- function(aid, hash, formula) {
  hash_rows[[length(hash_rows) + 1]] <<- data.frame(
    analysis_id = aid, model_spec_hash = hash, model_formula = formula,
    stringsAsFactors = FALSE)
}
for (ep in names(fits_naive)) add_hash(sprintf("naive_cs_%s", ep), fits_naive[[ep]]$hash,
                                       fits_naive[[ep]]$formula %||% NA_character_)
for (ep in names(fits_td)) add_hash(sprintf("td_cs_%s", ep), fits_td[[ep]]$hash,
                                    fits_td[[ep]]$formula %||% NA_character_)
if (!is.null(fg) && isTRUE(fg$ok)) add_hash("finegray_sd_death", fg$hash, fg$formula %||% NA_character_)
if (!is.null(lm_res) && isTRUE(lm_res$ok)) {
  for (i in which(lm_res$table$supported)) {
    r <- lm_res$table[i, ]
    add_hash(sprintf("landmark_%s_%s", tde_landmark_slug(r$landmark), r$endpoint_key),
             .tde_hash(list(l = r$landmark, e = r$endpoint_key, n = r$n_eligible)),
             r$model_formula %||% NA_character_)
  }
}
if (!is.null(mm) && isTRUE(mm$ok)) {
  for (ep in names(mm_fits)) {
    if (!isTRUE(mm_fits[[ep]]$ok)) next
    add_hash(sprintf("riskset_%s", ep), mm_fits[[ep]]$hash,
             mm_fits[[ep]]$formula %||% NA_character_)
  }
}
if (!is.null(los)) add_hash("clos_total", .tde_hash(list(h = los$horizon, n = nrow(los_base))),
                            sprintf("etm::clos on the %d-state topology over a %s-%s horizon (%s)",
                                    length(state_labels), format(los$horizon), time_unit,
                                    if (los$horizon < max(base$t_exit))
                                      "the history is administratively censored at that time"
                                    else "the observed administrative maximum; no stay is truncated"))
if (!is.null(naive_los)) add_hash("naive_los_comparator",
                                  .tde_hash(list(n = nrow(base), s = "naive_los")),
                                  sprintf("lm(t_exit ~ %s)", paste(c("ever_exposed", covariates), collapse = " + ")))
if (!is.null(paf_a)) add_hash("paf_association", paf_a$hash,
                              "Aalen-Johansen observed risk versus standardized no-exposure risk")
if (!is.null(paf_c)) add_hash("paf_causal", paf_c$hash,
                              sprintf("censor-at-exposure IPCW, denominator .censor_now ~ log(.k) + %s",
                                      paste(unique(c(covariates, tvc)), collapse = " + ")))
add_hash("cohort", prep$cohort_hash, NA_character_)
add_hash("intervals", attr(td_long, "interval_hash"), NA_character_)
hashes <- do.call(rbind, hash_rows)
wcsv(hashes, Ppath("model_hashes.csv"))

.sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
.lst <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .sq, character(1)), collapse = ", "))
spec_used <- c(
  "# Resolved specification for this module's own --spec reader (read_tde_spec()).",
  sprintf("data: %s", .sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  "roles:",
  sprintf("  id: %s", .sq(roles$id)), sprintf("  entry: %s", .sq(roles$entry)),
  sprintf("  exit: %s", .sq(roles$exit)),
  sprintf("  exposure_onset: %s", .sq(roles$exposure_onset)),
  sprintf("  terminal_event: %s", .sq(roles$terminal_event)),
  "event_labels:",
  paste(sprintf("  \"%s\": %s", names(event_labels), .sq(unname(event_labels))), collapse = "\n"),
  sprintf("covariates: %s", .lst(covariates)),
  sprintf("time_varying_confounders: %s", .lst(tvc)),
  sprintf("time_unit: %s", .sq(time_unit)),
  sprintf("timepoints: [%s]", paste(format(timepoints), collapse = ", ")),
  sprintf("analysis: %s", .lst(analysis)),
  sprintf("landmarks: %s", .sq(chr_opt("landmarks", "auto"))),
  sprintf("landmark_primary: %s", if (have$landmark) format(lm_res$primary) else "null"),
  sprintf("matching: %s", .sq(matching_mode)),
  sprintf("match_ratio: %d", match_ratio),
  sprintf("match_caliper: %s", format(match_caliper)),
  sprintf("finegray_td: %s", if (identical(fg_mode, "sensitivity")) "true" else "false"),
  sprintf("paf_mode: %s", .sq(paf_mode)),
  sprintf("tvc_data: %s", if (is.null(tvc_path)) "null" else .sq(tvc_path)),
  sprintf("day0_policy: %s", .sq(day0_policy)),
  sprintf("tie_policy: %s", .sq(chr_opt("tie-policy", "error"))),
  sprintf("index_stay_rule: %s", .sq(chr_opt("index-stay-rule", "error"))),
  sprintf("los_horizon: %s", if (have$multistate) format(los$horizon) else "null"),
  sprintf("bootstrap: %d", n_boot), sprintf("seed: %d", seed),
  sprintf("alpha: %s", format(alpha)),
  sprintf("labels: %s", .sq(opt[["labels"]])),
  sprintf("outdir: %s", .sq(outdir)), sprintf("prefix: %s", .sq(prefix)))
wtxt(spec_used, Ppath("resolved_spec.yml"))

prov <- list(
  module = "time-dependent-exposure", engine = "scripts/run_tde.R",
  spec = "research/phase3/P3-time-dependent-exposure.md",
  command = paste(c("Rscript run_tde.R", argv), collapse = " "),
  executed_utc = format(as.POSIXlt(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
  input_file = normalizePath(opt[["data"]], mustWork = FALSE),
  input_rows = prep$n_input, input_checksum = .tde_hash(list(d = utils::capture.output(utils::str(dat, max.level = 1)))),
  data_roles = roles, event_labels = as.list(event_labels),
  timezone = Sys.timezone(), time_unit = time_unit, seed = seed, bootstrap = n_boot,
  alpha = alpha, ci_level = 1 - alpha, day0_policy = day0_policy,
  design_terms = as.list(design_terms),
  time_varying_confounder_history = if (is.null(tvc_path)) "not supplied" else
    normalizePath(tvc_path, mustWork = FALSE),
  los_horizon = if (have_multistate_los) los$horizon else NULL,
  paf_estimand = if (length(paf_estimands)) paf_estimands else NULL,
  cohort_hash = prep$cohort_hash, interval_hash = attr(td_long, "interval_hash"),
  spec_hash = .tde_hash(spec_used),
  packages = lapply(c("survival", "mstate", "etm", "boot", "MatchIt", "optmatch", "cmprsk", "prodlim"),
                    function(p) list(package = p,
                                     version = tryCatch(as.character(utils::packageVersion(p)),
                                                        error = function(e) "not installed"))),
  optional_packages_absent = Filter(Negate(is.null), lapply(c("AF", "graphPAF", "rsmatch"), function(p)
    if (!requireNamespace(p, quietly = TRUE))
      list(package = p, note = "conceptual comparator only; the estimand is unchanged by its absence") else NULL)),
  artifact_status = artifact_status,
  qc_triggered = sum(qc_tbl$triggered), qc_total = nrow(qc_tbl),
  output_verification = list(ok = ver$ok, problems = ver$problems))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  wtxt(jsonlite::toJSON(prov, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
       Ppath("provenance.json"))
}
utils::capture.output(print(utils::sessionInfo()), file = Ppath("session_info.txt"))

if (!is.null(label_err) || !isTRUE(ver$ok)) {
  release_purge()
  if (!is.null(label_err)) stop(label_err)
  .tde_stop("MS_OUTPUT_INCONSISTENT",
            sprintf("Output verification failed for %d artefact(s): %s", length(ver$problems),
                    paste(ver$problems, collapse = "; ")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_results.md first, then qc/%s_qc.md for the TD-01..TD-20 register.", prefix, prefix)

ms_content_finish()
