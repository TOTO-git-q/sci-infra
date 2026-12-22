#!/usr/bin/env Rscript
# run_tte.R -- one-command observational target-trial emulation.
#
# The seven-component protocol table is a GATE: nothing is fitted until the
# protocol-to-data mapping has been produced and audited. Three routes are
# supported, each driven by ONE fitted/weighted object -- a marginal structural
# model with longitudinal IPTW/IPCW (default), clone-censor-weight, and
# sequential trials. Competing events enter only through an explicitly selected
# estimand. The report never calls the data randomly allocated and never claims
# that emulation removes unmeasured confounding.
#
# Spec: research/phase3/P3-target-trial.md.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_tte.R --data longitudinal.csv --protocol protocol.csv \
#     --config target_trial.yml --outdir out --seed 240822
#
# scripts/run_targettrial.R is a thin alias for this file (RULING-1).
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
  source(file.path(shared, "forest.R"))
  source(file.path(here, "tte_core.R"))
  source(file.path(here, "tte_qc.R"))
  source(file.path(here, "tte_report.R"))
}))

USAGE <- "
Observational target-trial emulation (medstat / target-trial skill)

Required
  --data PATH       longitudinal CSV/TSV, one row per subject-period
  --protocol PATH   seven-component target-trial protocol table (CSV/TSV)
  --config PATH     analysis configuration (restricted YAML subset)
  --outdir PATH     explicit output directory; nothing is written outside it
  --seed N          reproducible integer seed (no default)

Optional
  --overwrite false|true   reuse a non-empty --outdir (default false)
  --format csv|tsv         input delimiter; inferred from the extension when absent
  --labels PATH|'a=A;b=B'  publication-safe English labels, merged over the
                           configuration's publication_labels block. Every
                           reader-facing surface uses these labels; a raw source
                           column name reaching public output fails TT-26.
  --quiet                  suppress progress messages
  --help                   this message

There is no --force. No flag relaxes a QC rule.

Routes are selected from protocol semantics and recorded in results.json:
  msm         marginal structural model with longitudinal IPTW/IPCW (default)
  ccw         clone-censor-weight for sustained strategies with a grace period
  sequential  stacked emulated trials at repeated eligibility times
A baseline-only exposure is refused here and routed to skills/propensity-score.
"

# --------------------------------------------------------------- arg parsing -
# Spec sec 8 names the complete flag set and states "There is no production
# --force and no CLI option that silently relaxes QC". Silently SWALLOWING an
# undocumented flag is worse than rejecting it: the acceptance gate showed
# `--force`, `--nonsense 7` and a misspelled `--overwrit true` all running to
# exit 0, so a user could believe --force took effect and, worse, --overwrit
# silently discarded the intended --overwrite. Every argv token is therefore
# checked against this list (RULING-14, acceptance gate 2026-08-23, Major 4).
TT_CLI_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "protocol", "config", "outdir", "seed",
                  "overwrite", "format", "labels", "quiet", "help")

parse_args <- function(argv) {
  out <- list()
  stray <- character(0)
  i <- 1L
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { stray <- c(stray, a); i <- i + 1L; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "=")
      i <- i + 1L
    } else if (i < length(argv) && !startsWith(argv[i + 1L], "--")) {
      out[[key]] <- argv[i + 1L]; i <- i + 2L
    } else { out[[key]] <- "TRUE"; i <- i + 1L }
  }
  attr(out, "stray") <- stray
  out
}

#' Reject any argv token outside the documented flag set, naming it and, when
#' the realistic cause is a typo, the flag it most resembles.
check_cli_flags <- function(opt) {
  unknown <- setdiff(names(opt)[nzchar(names(opt))], TT_CLI_FLAGS)
  stray <- attr(opt, "stray") %||% character(0)
  if (!length(unknown) && !length(stray)) return(invisible(TRUE))
  parts <- character(0)
  for (u in unknown) {
    d <- utils::adist(u, TT_CLI_FLAGS, ignore.case = TRUE)[1, ]
    j <- which.min(d)
    parts <- c(parts, if (length(j) && d[j] <= max(2L, floor(nchar(u) / 3)))
      sprintf("'--%s' (did you mean '--%s'?)", u, TT_CLI_FLAGS[j]) else sprintf("'--%s'", u))
  }
  for (s in stray) parts <- c(parts, sprintf("'%s'", s))
  .tt_fail("MS_INVALID_CONFIG",
           sprintf("Unrecognised command-line argument(s): %s. The documented flags are %s.",
                   paste(parts, collapse = ", "),
                   paste0("--", TT_CLI_FLAGS, collapse = " ")))
}

#' The boolean flags take true/false or nothing. Left unchecked, a trailing
#' token is silently swallowed as the flag's value ("--quiet junkvalue" set
#' quiet to a string that then evaluated as not-quiet), which is the same class
#' of silent misparse as an unknown flag.
check_cli_values <- function(opt) {
  for (f in c("overwrite", "quiet", "help")) {
    v <- opt[[f]]
    if (is.null(v)) next
    if (is.na(suppressWarnings(as.logical(v)))) {
      .tt_fail("MS_INVALID_CONFIG",
               sprintf("The --%s flag takes true or false; '%s' is neither.", f, v))
    }
  }
  if (!is.null(opt$format) && !opt$format %in% c("csv", "tsv")) {
    .tt_fail("MS_INVALID_CONFIG", sprintf("--format '%s' is not csv or tsv.", opt$format))
  }
  invisible(TRUE)
}


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["spec"]])) {
    if (!is.null(opt[["config"]])) stop("MS_INVALID_PARAMETER: use --spec or --config, not both.", call. = FALSE)
    opt[["config"]] <- opt[["spec"]]; opt[["spec"]] <- NULL
  }
  for (key in c("force","quiet")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
  if (!is.null(opt[["labels-file"]])) {
    if (!is.null(opt[["labels"]])) stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
    opt[["labels"]] <- opt[["labels-file"]]; opt[["labels-file"]] <- NULL
  }
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --config VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --format VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --overwrite true|false  Explicit value; a bare switch means true.\n  --prefix VALUE  Run-record prefix only; legacy fixed artifact filenames are retained.\n  --protocol VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --quiet true|false  Explicit value; a bare switch means true.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (isTRUE(as.logical(opt$help %||% "FALSE")) || !length(argv)) {
  cat(USAGE); quit(save = "no", status = 0L)
}
QUIET <- isTRUE(as.logical(opt$quiet %||% "FALSE"))
msg <- function(...) if (!QUIET) cat(sprintf(...), "\n", sep = "")

TEST_MODE <- identical(Sys.getenv("MEDSTAT_TEST_MODE"), "1")
TEST_HOOK <- Sys.getenv("MEDSTAT_TT_TEST_HOOK")

ledger <- tt_qc_new()
outdir <- NULL

# Every typed failure is written into the QC ledger before the process exits,
# so a refused run still leaves an auditable qc/ directory (spec sec 7: "a
# failure prevents a primary estimate ... but does not delete diagnostic
# artifacts already written").
# Spec sec 7: "A failure prevents a primary estimate/report finalization but
# does not delete diagnostic artifacts already written." So on a typed failure
# the ESTIMATE-BEARING artifacts are withdrawn -- the effect table, the risk
# curve, the sensitivity table, the whole drafted report, and the two figures
# that display an estimate -- while the diagnostics (cohort flow, weights,
# probabilities, balance, QC ledger, provenance) stay on disk for the audit.
# A failure caught after the report was rendered must not leave a finalized
# report lying next to a ledger that says the run failed.
TT_ESTIMATE_ARTIFACTS <- c(
  "tables/effect_estimates.csv", "tables/standardized_risk_curve.csv",
  "tables/sensitivity_estimates.csv", "tables/bootstrap_summary.csv",
  "report/methods_results_draft.md", "report/table_shells.md",
  "report/figure_legends.md",
  "figures/cumulative_risk.png", "figures/cumulative_risk.pdf",
  "figures/sensitivity_forest.png", "figures/sensitivity_forest.pdf",
  "results.json", "manifest.csv")

finish_with_failure <- function(cond) {
  tt_qc_from_condition(ledger, cond)
  if (!is.null(outdir) && dir.exists(outdir)) {
    for (rel in TT_ESTIMATE_ARTIFACTS) {
      f <- file.path(outdir, rel)
      if (file.exists(f)) unlink(f, force = TRUE)
    }
    qc <- tt_qc_table(ledger)
    dir.create(file.path(outdir, "qc"), showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(qc, file.path(outdir, "qc", "qc_results.csv"), row.names = FALSE, na = "")
    writeLines(tt_qc_render_md(qc, ANALYSIS_ID %||% "target_trial"),
               file.path(outdir, "qc", "qc_summary.md"), useBytes = TRUE)
  }
  message(conditionMessage(cond))
  quit(save = "no", status = 1L)
}
ANALYSIS_ID <- NULL

main <- function() {

check_cli_flags(opt)
check_cli_values(opt)

# ------------------------------------------------------------- 1. arguments --
# The output directory is resolved and created FIRST so that even the earliest
# refusal (a missing protocol, a missing seed) still leaves an auditable qc/
# ledger behind, as spec sec 7 requires.
if (is.null(opt$outdir) || !nzchar(opt$outdir)) {
  .tt_fail("MS_INVALID_CONFIG", "The --outdir flag is required.")
}
outdir <<- opt$outdir
if (grepl("[.][.]", outdir)) {
  .tt_fail("MS_OUTPUT_BOUNDARY", sprintf("The output directory '%s' contains a parent-directory traversal.", outdir))
}
overwrite <- isTRUE(as.logical(opt$overwrite %||% "FALSE"))
if (dir.exists(outdir) && length(list.files(outdir)) && !overwrite) {
  .tt_fail("MS_OUTPUT_BOUNDARY",
           sprintf("The output directory '%s' is not empty; pass --overwrite true to reuse it.", outdir))
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outdir <<- normalizePath(outdir, winslash = "/", mustWork = TRUE)
ms_run_start(outdir, opt[["prefix"]] %||% "", module = "target-trial")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"target-trial",outdir,opt[["prefix"]] %||% "")
for (sub in c("tables", "figures", "report", "qc", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}

for (req in c("data", "protocol", "config", "seed")) {
  if (is.null(opt[[req]]) || !nzchar(opt[[req]])) {
    if (identical(req, "protocol")) .tt_fail("MS_MISSING_PROTOCOL", "The --protocol flag was not supplied.")
    if (identical(req, "seed")) .tt_fail("MS_INVALID_SEED", "The --seed flag was not supplied.")
    .tt_fail("MS_INVALID_CONFIG", sprintf("The --%s flag is required.", req))
  }
}
seed_raw <- trimws(opt$seed)
if (!grepl("^-?[0-9]+$", seed_raw)) {
  .tt_fail("MS_INVALID_SEED", sprintf("The value '%s' is not an integer.", seed_raw))
}
SEED <- as.integer(seed_raw)
if (is.na(SEED)) .tt_fail("MS_INVALID_SEED", sprintf("The value '%s' is not an integer.", seed_raw))
tt_qc_pass(ledger, "TT-31",
           sprintf("Not triggered: seed %d was supplied and the RNG stream is declared as L'Ecuyer-CMRG.", SEED))

ARTIFACTS <- character(0)
opath <- function(rel) {
  if (grepl("\\.\\.", rel) || grepl("^([A-Za-z]:|/)", rel)) {
    .tt_fail("MS_OUTPUT_BOUNDARY", sprintf("Artifact path '%s' escapes the output directory.", rel))
  }
  p <- file.path(outdir, rel)
  ARTIFACTS <<- unique(c(ARTIFACTS, p))
  p
}

fmt <- opt$format
if (!is.null(fmt) && !fmt %in% c("csv", "tsv")) {
  .tt_fail("MS_INVALID_CONFIG", sprintf("--format '%s' is not csv or tsv.", fmt))
}

# ------------------------------------------------------- 2. protocol gate ----
msg("[1/10] protocol gate")
protocol <- read_tt_protocol(opt$protocol, fmt)
tt_qc_pass(ledger, "TT-01", "Not triggered: the protocol table was supplied and is readable.")
tt_qc_pass(ledger, "TT-02",
           "Not triggered: the protocol table contains exactly the seven required components, each with a nonblank specification, mapping, rationale, and owner.")
tz <- check_time_zero_alignment(protocol)
tt_qc_pass(ledger, "TT-04",
           sprintf("Not triggered: eligibility, strategy assignment, covariate assessment, and follow-up share time zero %s.",
                   format(tz$time_zero)))

cfg <- read_tt_config(opt$config)
# Spec sec 8: "unknown keys fail". A dropped key silently substitutes a default
# for what the user asked for -- see RULING in tte_core.R.
validate_tt_config_schema(cfg)
ANALYSIS_ID <<- as.character(cfg$analysis_id %||% "target_trial")
estimand <- cfg$estimand %||% list()
horizon <- as.numeric(estimand$horizon %||% NA_real_)
if (!is.finite(horizon)) .tt_fail("MS_INVALID_CONFIG", "estimand.horizon must be a finite number.")
time_unit <- as.character(estimand$time_unit %||% "period")
unit_plural <- tt_plural_unit(time_unit)
ci_level_frac <- as.numeric((cfg$bootstrap %||% list())$confidence_level %||% 0.95)
if (!is.finite(ci_level_frac) || ci_level_frac <= 0 || ci_level_frac >= 1) {
  .tt_fail("MS_INVALID_CONFIG", "bootstrap.confidence_level must lie strictly inside (0, 1).")
}
CI_LEVEL <- round(100 * ci_level_frac)

# ------------------------------------------------------ 3. data + labels -----
msg("[2/10] longitudinal data contract")
raw <- read_tt_data(opt$data, fmt)
roles <- resolve_roles(cfg, raw)
tt_qc_pass(ledger, "TT-05",
           "Not triggered: every required data role has exactly one explicit column label and every declared column exists.")

labels <- list()
pl <- cfg$publication_labels %||% list()
for (nm in names(pl)) labels[[nm]] <- as.character(pl[[nm]])
if (!is.null(opt$labels) && nzchar(opt$labels)) {
  lb <- opt$labels
  if (file.exists(lb)) {
    lt <- .tt_read_delim(lb, fmt)
    if (!all(c("variable", "label") %in% names(lt))) {
      .tt_fail("MS_MISSING_LABEL", "A --labels file must have columns 'variable' and 'label'.")
    }
    for (i in seq_len(nrow(lt))) labels[[as.character(lt$variable[i])]] <- as.character(lt$label[i])
  } else {
    for (kv in strsplit(lb, ";", fixed = TRUE)[[1]]) {
      kv <- trimws(kv)
      if (!nzchar(kv)) next
      j <- regexpr("=", kv, fixed = TRUE)
      if (j < 1L) .tt_fail("MS_MISSING_LABEL", sprintf("Could not parse label assignment '%s'.", kv))
      labels[[trimws(substr(kv, 1L, j - 1L))]] <- trimws(substr(kv, j + 1L, nchar(kv)))
    }
  }
}
# A label may be keyed by the SOURCE COLUMN NAME or by the ROLE name -- spec
# sec 8's example config uses `treatment:` and `outcome:` as label keys, while
# the covariate labels are keyed by column. Both are honoured. A name mapped to
# itself is not a label (spec TT-26 fixture: "map raw_sev_x7 to itself").
label_for <- function(col, alias = NULL) {
  for (key in c(col, alias)) {
    if (is.null(key) || !length(key) || is.na(key) || !nzchar(key)) next
    v <- labels[[key]]
    if (!is.null(v) && length(v) == 1L && !is.na(v) && nzchar(as.character(v)) &&
        !identical(as.character(v), col)) return(as.character(v))
  }
  NA_character_
}
lab_of <- function(col, fallback = NULL) {
  v <- label_for(col)
  # Defence in depth for Blocker 1: the display fallback is GENERIC TEXT, never
  # the raw source column name. In practice the gate below makes it unreachable
  # for any variable the module displays.
  if (!is.na(v)) return(v)
  fallback %||% "an unlabelled study variable"
}

# TT-26 label gate (RULING-13; spec MUST 3 "mandatory user-supplied labels ...
# no name guessing", MUST 28 "suppress raw source column names from report
# prose/axes"). Every variable this module DISPLAYS -- the treatment, the
# outcome, and every declared covariate, which reach the drafted prose, the
# balance figure's y-axis and balance_by_time.csv:variable_label -- must carry
# an explicit publication-safe English label before anything is fitted.
# Refusing here is what TT-26's own public message already asserts; the
# alternative, printing the raw name on an axis while the ledger says PASS, is
# what the acceptance gate found.
display_vars <- unique(c(roles$treatment, roles$outcome_event,
                         roles$baseline_covariates, roles$time_varying_confounders))
display_alias <- c(treatment = roles$treatment, outcome = roles$outcome_event)
unlabelled <- display_vars[vapply(display_vars, function(v) {
  alias <- names(display_alias)[match(v, display_alias)]
  is.na(label_for(v, alias))
}, logical(1))]
if (length(unlabelled)) {
  .tt_fail("MS_UNSAFE_LABEL",
           sprintf("No publication-safe label was supplied for %s. Add them under 'publication_labels:' in the configuration or pass --labels '%s=...'.",
                   paste(unlabelled, collapse = ", "), unlabelled[1]))
}
OUTCOME_LABEL <- label_for(roles$outcome_event, "outcome") %||% "the prespecified study outcome"
TREATMENT_LABEL <- label_for(roles$treatment, "treatment") %||% "the treatment under study"

competing_action <- tolower(trimws(as.character(cfg$competing_event_action %||% "")))
if (!nzchar(competing_action)) competing_action <- protocol_competing_action(protocol)
if (nzchar(competing_action) && !competing_action %in% c("competing_risk", "censor", "composite")) {
  .tt_fail("MS_UNDEFINED_COMPETING_EVENT",
           sprintf("competing_event_action '%s' is not one of competing_risk, censor, composite.", competing_action))
}

# Treatment support beyond binary needs a verified multinomial weighting route.
# Spec sec 3: `ipw` and `TrialEmulation` are absent, and no module-local route
# is validated for multinomial treatments, so the request is refused rather
# than silently answered as if it were binary (MUST 33).
treatment_type <- tolower(trimws(as.character(cfg$treatment_type %||% "binary")))
if (!identical(treatment_type, "binary")) {
  need <- c("ipw", "TrialEmulation", "WeightIt")
  have <- need[vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  .tt_fail("MS_MISSING_PACKAGE",
           sprintf("treatment_type '%s' requires a verified multinomial longitudinal weighting route; available packages are %s and no module-local multinomial route is validated.",
                   treatment_type,
                   if (length(have)) paste(have, collapse = ", ") else "none of ipw, TrialEmulation, WeightIt"))
}

ana <- validate_tt_data(raw, roles, competing_action)
tt_qc_pass(ledger, "TT-06",
           sprintf("Not triggered: %d subject-period records across %d individuals are unique, ordered, and nonoverlapping.",
                   nrow(ana), length(unique(ana$.id))))
tt_qc_pass(ledger, "TT-07",
           "Not triggered: no record follows a first event, no outcome precedes time zero, and no outcome ties a competing event.")
tt_qc_pass(ledger, "TT-08",
           "Not triggered: every observed treatment value lies inside the declared binary support.")
if (any(ana$.cmp == 1L)) {
  tt_qc_pass(ledger, "TT-19",
             sprintf("Not triggered: %d competing event(s) enter the estimand as '%s'.",
                     sum(ana$.cmp == 1L), competing_action))
} else {
  tt_qc_set(ledger, "TT-19", "NOT_APPLICABLE")
}
if (identical(competing_action, "composite")) {
  ana$.y <- pmax(ana$.y, ana$.cmp)
  ana$.cmp <- 0L
} else if (identical(competing_action, "censor")) {
  ana$.cen <- pmax(ana$.cen, ana$.cmp)
  ana$.cmp <- 0L
}
USE_CIF <- identical(competing_action, "competing_risk") && any(ana$.cmp == 1L)

# ------------------------------------------------------ 4. strategies --------
msg("[3/10] strategy grammar and route ruling")
allowed_vars <- unique(c(roles$baseline_covariates, roles$time_varying_confounders))
forbidden_vars <- unique(c(roles$outcome_event, roles$censor_event, roles$competing_event))
strategies <- build_strategies(cfg, protocol, allowed_vars, forbidden_vars)
tt_qc_pass(ledger, "TT-03",
           sprintf("Not triggered: %d strategies (%s) resolve to executable rules from observed history.",
                   length(strategies), paste(names(strategies), collapse = ", ")))
tt_qc_pass(ledger, "TT-18",
           "Not triggered: every strategy rule and weight-model term uses only history available at its decision time.")
if (any(vapply(strategies, function(s) identical(s$type, "initiation_window"), logical(1)))) {
  tt_qc_pass(ledger, "TT-17",
             "Not triggered: every initiation-window strategy declares an explicit grace period and unit.")
} else {
  tt_qc_set(ledger, "TT-17", "NOT_APPLICABLE")
}

ruling <- select_route(ana, strategies, cfg$route %||% "auto")
ROUTE <- ruling$route
tt_qc_pass(ledger, "TT-09",
           sprintf("Not triggered: treatment is reconsidered at %d decision times and %s within subjects, so this is not a baseline-only exposure.",
                   ruling$n_decision_times, if (ruling$any_treatment_change) "does change" else "does not change"))
tt_qc_pass(ledger, "TT-10",
           sprintf("Not triggered: %d treatment decision times are available.", ruling$n_decision_times))

sids <- names(strategies)
STRATEGY_A <- strategies[[sids[1]]]$label
STRATEGY_B <- strategies[[sids[2]]]$label
if (identical(ROUTE, "sequential")) {
  STRATEGY_A <- "Initiation at this time zero"
  STRATEGY_B <- "No initiation at this time zero"
}

# --------------------------------------------- 5. route-specific expansion ---
msg("[4/10] route expansion (%s)", ROUTE)
clone_flow <- NULL
seq_flow <- NULL
if (identical(ROUTE, "msm")) {
  work <- ana
  work$.original_id <- work$.id
  work$.clone_id <- work$.id
  work$.assigned <- work$.a
  work$.artcens <- 0L
  work$.strategy_id <- ifelse(work$.a == 1L, sids[1], sids[2])
  STRAT_COL <- ".a"
} else if (identical(ROUTE, "ccw")) {
  cl <- build_clones(ana, strategies)
  work <- cl$clones
  clone_flow <- cl$flow
  work$.id <- work$.clone_id
  STRAT_COL <- ".assigned"
} else {
  sq <- build_sequential_trials(ana)
  work <- sq$trials
  seq_flow <- sq$flow
  work$.id <- work$.clone_id
  STRAT_COL <- ".assigned"
}
work <- add_lag_treatment(work, ".clone_id")
work$.tvar <- work$.k + 1L

period_time <- tapply(ana$.t1, ana$.k, function(v) v[1])
period_k <- as.integer(names(period_time))
time_of_period <- function(k) {
  v <- period_time[as.character(k)]
  ifelse(is.na(v), k + 1, as.numeric(v))
}
K_all <- sort(unique(work$.k))
horizon_k <- K_all[time_of_period(K_all) <= horizon + 1e-9]
if (!length(horizon_k)) horizon_k <- K_all
HORIZON_PERIODS <- horizon_k + 1L
HORIZON_TIMES <- time_of_period(horizon_k)

# ------------------------------------------------------------- 6. weights ----
msg("[5/10] longitudinal weights and diagnostics")
wcfg <- cfg$weighting %||% list()
stabilized <- isTRUE(wcfg$stabilized %||% TRUE)
trunc_lo <- as.numeric(wcfg$truncation_lower %||% 0.01)
trunc_hi <- as.numeric(wcfg$truncation_upper %||% 0.99)

denom_exclude <- as.character(wcfg$denominator_exclude %||% character(0))
denom_exclude <- denom_exclude[nzchar(denom_exclude)]
unknown_excl <- setdiff(denom_exclude, c(roles$baseline_covariates, roles$time_varying_confounders))
if (length(unknown_excl)) {
  .tt_fail("MS_INVALID_CONFIG",
           sprintf("weighting.denominator_exclude names undeclared covariate(s): %s.",
                   paste(unknown_excl, collapse = ", ")))
}

fit_weights <- function(df, positivity = TRUE) {
  if (identical(ROUTE, "msm")) {
    build_longitudinal_weights(df, roles$baseline_covariates, roles$time_varying_confounders,
                               stabilized = stabilized, id_col = ".clone_id",
                               treat_col = ".a", positivity = positivity,
                               denominator_exclude = denom_exclude)
  } else {
    build_censoring_weights(df, roles$baseline_covariates, roles$time_varying_confounders,
                            id_col = ".clone_id", stabilized = stabilized)
  }
}
wobj <- fit_weights(work)
tt_qc_pass(ledger, "TT-11",
           "Not triggered: both treatment levels are observed in every fitted risk set.")
tt_qc_pass(ledger, "TT-13",
           sprintf("Not triggered: the smallest realized denominator probability is %s and every cumulative weight is finite and positive.",
                   tt_num(min(wobj$p_denom), 4)))

work$.w_raw <- wobj$w_raw
tr <- truncate_weights(work$.w_raw, trunc_lo, trunc_hi)
work$.w <- tr$w

# TT-12 near-positivity
p_probe <- c(wobj$p_denom, wobj$p_num)
p_probe <- p_probe[is.finite(p_probe)]
near_pos <- any(p_probe < 0.01 | p_probe > 0.99)
if (near_pos) {
  tt_qc_set(ledger, "TT-12", "WARN",
            sprintf("The smallest realized probability is %s and the largest is %s.",
                    tt_num(min(p_probe), 4), tt_num(max(p_probe), 4)))
} else {
  tt_qc_pass(ledger, "TT-12",
             sprintf("Not triggered: every realized probability lies inside [%s, %s].",
                     tt_num(min(p_probe), 3), tt_num(max(p_probe), 3)))
}

extreme <- max(work$.w_raw) > 20 || tr$pct_trunc > 5
if (extreme) {
  tt_qc_set(ledger, "TT-14", "WARN",
            sprintf("The maximum raw weight is %s and %s%% of weights were truncated.",
                    tt_num(max(work$.w_raw), 2), tt_pct(tr$pct_trunc)))
} else {
  tt_qc_pass(ledger, "TT-14",
             sprintf("Not triggered: the maximum raw weight is %s and %s%% of weights were truncated.",
                     tt_num(max(work$.w_raw), 2), tt_pct(tr$pct_trunc)))
}

n_subjects <- length(unique(work$.original_id))
# Two different quantities, and the acceptance gate found them conflated: ESS_RAW
# is the information in the cumulative weights BEFORE truncation, ESS is the
# information in the weights the primary model actually fitted. On the
# acceptance fixture they are 277.5 and 1068.4 -- a factor of 3.85, which is
# exactly the thing a reader wants to see (spec sec 5.2 asks for diagnostics of
# raw AND truncated cumulative weights).
ess_raw <- kish_ess(work$.w_raw)
ess <- kish_ess(work$.w)
ess_floor <- max(20, 0.1 * n_subjects)
if (!is.finite(ess) || ess < ess_floor) {
  .tt_fail("MS_LOW_EFFECTIVE_SAMPLE",
           sprintf("The Kish effective sample size of the truncated cumulative weights is %s against a floor of %s (raw-weight effective sample size %s).",
                   tt_num(ess, 1), tt_num(ess_floor, 1), tt_num(ess_raw, 1)))
}
tt_qc_pass(ledger, "TT-15",
           sprintf("Not triggered: the Kish effective sample size is %s before truncation and %s after, against a floor of %s.",
                   tt_num(ess_raw, 1), tt_num(ess, 1), tt_num(ess_floor, 1)))

# RULING-7 (tte_core.R): balance is assessed in the unstabilized pseudo-
# population, the one in which A_t is independent of the measured history.
# RULING-11 (tte_core.R): on the cloned routes the panel is restricted to
# BASELINE covariates at TIME ZERO. A post-baseline covariate compared across
# the two ASSIGNED arms at t > 0 measures the assigned design, not residual
# confounding, and firing TT-16 on it is a false alarm (the untouched CCW
# acceptance run reported "residual imbalance 5.004" for exactly that reason).
if (identical(ROUTE, "msm")) {
  bal_covars <- allowed_vars
  bal_times <- NULL
  BALANCE_SCOPE <- "prespecified baseline and time-varying confounders at every treatment decision time"
  BALANCE_COMPARISON <- "observed treatment at the decision time"
} else {
  bal_covars <- if (length(roles$baseline_covariates)) roles$baseline_covariates else allowed_vars
  bal_times <- 0L
  BALANCE_SCOPE <- "prespecified baseline covariates at time zero"
  BALANCE_COMPARISON <- "assigned strategy arm at time zero"
}
bal <- balance_by_time(work, bal_covars, wobj$w_unstabilized, STRAT_COL, times = bal_times)
max_smd <- suppressWarnings(max(abs(bal$smd_weighted), na.rm = TRUE))
if (!is.finite(max_smd)) max_smd <- NA_real_
if (is.finite(max_smd) && max_smd > 0.10) {
  tt_qc_set(ledger, "TT-16", "WARN",
            sprintf("The largest absolute standardized mean difference after weighting is %s, assessed over %s (comparison: %s).",
                    tt_num(max_smd), BALANCE_SCOPE, BALANCE_COMPARISON))
} else {
  tt_qc_pass(ledger, "TT-16",
             sprintf("Not triggered: the largest absolute standardized mean difference after weighting is %s, assessed over %s (comparison: %s).",
                     tt_num(max_smd), BALANCE_SCOPE, BALANCE_COMPARISON))
}

# ------------------------------------------------------------- 7. events -----
n_events_total <- sum(work$.y[work$.k %in% horizon_k])
ev_by_strategy <- tapply(work$.y[work$.k %in% horizon_k], work[[STRAT_COL]][work$.k %in% horizon_k], sum)
ev_min <- suppressWarnings(min(as.numeric(ev_by_strategy), na.rm = TRUE))
if (!is.finite(ev_min)) ev_min <- 0
if (n_events_total < 10 || ev_min < 3) {
  .tt_fail("MS_INSUFFICIENT_EVENTS",
           sprintf("%d outcome event(s) in total and %d in the smaller strategy block.",
                   as.integer(n_events_total), as.integer(ev_min)))
}
if (n_events_total < 20) {
  tt_qc_set(ledger, "TT-20", "WARN",
            sprintf("%d outcome events were observed; output is exploratory only.", as.integer(n_events_total)))
} else {
  tt_qc_pass(ledger, "TT-20",
             sprintf("Not triggered: %d outcome events in total and %d in the smaller strategy block.",
                     as.integer(n_events_total), as.integer(ev_min)))
}

# ------------------------------------------------ 8. one fitted analysis -----
msg("[6/10] weighted outcome model and standardization")
omcfg <- cfg$outcome_model %||% list()
om_type <- tolower(as.character(omcfg$type %||% "pooled_logistic"))
if (!identical(om_type, "pooled_logistic")) {
  .tt_fail("MS_INVALID_CONFIG",
           sprintf("outcome_model.type '%s' is not supported; the primary route is pooled_logistic.", om_type))
}
time_terms <- omcfg$time_terms %||% c("time", "time_squared")
baseline_adjust <- if (isTRUE(omcfg$baseline_adjustment %||% FALSE)) roles$baseline_covariates else character(0)
OUTCOME_MODEL_LABEL <- "pooled logistic regression with flexible time terms and a strategy-by-time interaction"

base_rows <- work[!duplicated(work$.clone_id), , drop = FALSE]

# The weight fit is the expensive half of a replicate, so it is separated from
# the rest: every sensitivity that changes only the TRUNCATION RULE or the
# OUTCOME-MODEL TIME FORM reuses the weight object already fitted on that
# analysis frame. Without this, giving each sensitivity its own honest bootstrap
# interval (Major 1) would have multiplied the runtime by the number of
# sensitivity rows instead of by roughly two.
analyse_with <- function(df, wo, lo, hi, time_terms_local = time_terms, use_cif = USE_CIF) {
  df$.w_raw <- wo$w_raw
  trn <- truncate_weights(df$.w_raw, lo, hi)
  df$.w <- trn$w
  fitY <- fit_pooled_logistic(df, ".y", STRAT_COL, time_terms_local, baseline_adjust)
  fitC <- if (use_cif) fit_pooled_logistic(df, ".cmp", STRAT_COL, time_terms_local, baseline_adjust) else NULL
  br <- df[!duplicated(df$.clone_id), , drop = FALSE]
  st <- standardize_risk(fitY, br, STRAT_COL, HORIZON_PERIODS, fitC)
  list(weights = wo, trunc = trn, fit = fitY, fit_competing = fitC, std = st, data = df)
}

run_analysis <- function(df, lo, hi, time_terms_local = time_terms, positivity = TRUE,
                         wo = NULL, use_cif = USE_CIF) {
  if (is.null(wo)) wo <- fit_weights(df, positivity = positivity)
  analyse_with(df, wo, lo, hi, time_terms_local, use_cif)
}

#' The risk difference at the configured horizon from a standardization grid.
rd_of <- function(st) st$risk1[length(HORIZON_PERIODS)] - st$risk0[length(HORIZON_PERIODS)]

primary <- run_analysis(work, trunc_lo, trunc_hi)
RISK_A <- primary$std$risk1[length(HORIZON_PERIODS)]
RISK_B <- primary$std$risk0[length(HORIZON_PERIODS)]
RD <- RISK_A - RISK_B

# ------------------------------------- 8b. prespecified sensitivity ladder ----
# RULING-15 (acceptance gate 2026-08-23, Major 1). Every sensitivity analysis is
# DECLARED here, once, as a closure, and the same closure produces both the
# point estimate and every bootstrap replicate of that analysis. The first
# implementation gave each sensitivity row the FULL-COHORT bootstrap standard
# error, so "Site A only" (n = 133, 18 events) carried the same interval
# half-width as the 400-subject primary analysis -- a precision the subset does
# not have, printed in a CSV a user would paste into a manuscript.
#
# Two kinds of sensitivity:
#   shared -- same analysis sample as the primary, so its replicate can be
#             computed from the SAME resample inside the primary bootstrap loop
#             (common random numbers, and one weight fit shared where the
#             weight model is unchanged).
#   subset -- a different analysis sample (a site restriction, a different grace
#             window and therefore a different clone set). Each gets its OWN
#             bootstrap over its own resampling units.
# Nothing borrows an interval from another row. When an analysis's own bootstrap
# does not clear the 95% success rule its interval is left empty and the row
# says "not estimated".
sens_cfg <- cfg$sensitivity %||% list()
SENS_BOOTSTRAP <- isTRUE(sens_cfg$bootstrap %||% TRUE)

sens_shared <- list()
sens_subset <- list()
add_shared <- function(key, label, note, fn) {
  sens_shared[[length(sens_shared) + 1L]] <<- list(key = key, label = label, note = note, fn = fn)
}
add_subset <- function(key, label, note, frame, fn) {
  sens_subset[[length(sens_subset) + 1L]] <<- list(key = key, label = label, note = note,
                                                   frame = frame, fn = fn)
}

add_shared("untruncated", "Untruncated weights",
           "Mandatory untruncated analysis, identical in every other setting.",
           function(df, wo) rd_of(analyse_with(df, wo, 0, 1)$std))

sens_grid <- sens_cfg$truncation %||% list()
if (length(sens_grid)) {
  for (gi in seq_along(sens_grid)) {
    g <- as.numeric(sens_grid[[gi]])
    if (length(g) != 2L) next
    if (isTRUE(all.equal(g, c(trunc_lo, trunc_hi))) || isTRUE(all.equal(g, c(0, 1)))) next
    local({
      gg <- g
      add_shared(sprintf("truncation_%s_%s", format(gg[1]), format(gg[2])),
                 sprintf("Truncation at the %s/%s percentiles",
                         format(100 * gg[1]), format(100 * gg[2])),
                 "Alternative declared truncation rule.",
                 function(df, wo) rd_of(analyse_with(df, wo, gg[1], gg[2])$std))
    })
  }
}

alt_time <- if (any(grepl("squared", tolower(as.character(time_terms))))) c("time") else
  c("time", "time_squared")
add_shared("alt_time_form", "Alternative outcome-model time form",
           sprintf("Time terms: %s.", paste(alt_time, collapse = ", ")),
           function(df, wo) rd_of(analyse_with(df, wo, trunc_lo, trunc_hi, alt_time)$std))

if (USE_CIF) {
  add_shared("competing_censored", "Competing event treated as censoring",
             "Alternative estimand in which the competing event is handled as censoring; reported because the choice is not neutral.",
             function(df, wo) {
               d2 <- df
               d2$.cen <- pmax(d2$.cen, d2$.cmp)
               d2$.cmp <- 0L
               rd_of(run_analysis(d2, trunc_lo, trunc_hi, positivity = FALSE, use_cif = FALSE)$std)
             })
}

GRACE_SENTENCE <- "No strategy declared a nonzero grace period, so no grace-period sensitivity was required."
grace_vals <- unique(vapply(strategies, function(s) s$grace_value, numeric(1)))
if (identical(ROUTE, "ccw") && any(grace_vals > 0)) {
  gbase <- max(grace_vals)
  alts <- unique(pmax(0, c(gbase - 1, gbase + 1)))
  alts <- alts[alts != gbase]
  done <- character(0)
  for (gv in alts) {
    st2 <- strategies
    for (nm in names(st2)) {
      if (identical(st2[[nm]]$parsed$kind, "initiate_within")) {
        st2[[nm]]$parsed$window <- as.integer(gv)
        st2[[nm]]$grace_value <- gv
      }
    }
    w2 <- tryCatch({
      cl2 <- build_clones(ana, st2)
      x <- cl2$clones
      x$.id <- x$.clone_id
      x <- add_lag_treatment(x, ".clone_id")
      x$.tvar <- x$.k + 1L
      x
    }, error = function(e) NULL)
    if (is.null(w2)) next
    add_subset(sprintf("grace_%s", format(gv)),
               sprintf("Grace period of %s %s", format(gv),
                       tt_unit_phrase(gv, strategies[[1]]$grace_unit)),
               "Clinically defensible alternative grace window; estimated and bootstrapped on its own clone set.",
               w2,
               function(df) rd_of(run_analysis(df, trunc_lo, trunc_hi, positivity = FALSE)$std))
    done <- c(done, format(gv))
  }
  if (length(done)) {
    GRACE_SENTENCE <- sprintf(
      "Alternative grace periods of %s %s were examined alongside the protocol value of %s %s.",
      paste(done, collapse = " and "),
      if (length(done) == 1L) tt_unit_phrase(done[1], strategies[[1]]$grace_unit)
        else tt_plural_unit(strategies[[1]]$grace_unit),
      format(gbase), tt_unit_phrase(gbase, strategies[[1]]$grace_unit))
  }
}

site_levels <- sort(unique(work$.site[!is.na(work$.site)]))
if (length(site_levels) >= 2L) {
  for (s in site_levels) {
    local({
      ss <- s
      ws <- work[work$.site == ss, , drop = FALSE]
      add_subset(sprintf("site_%s", ss), sprintf("Site %s only", ss),
                 "Mandatory site sensitivity, estimated and bootstrapped within this site only; external transportability is not established by this analysis.",
                 ws,
                 function(df) rd_of(run_analysis(df, trunc_lo, trunc_hi, positivity = FALSE)$std))
    })
  }
}

# ------------------------------------------------------------ 9. bootstrap ---
boot_cfg <- cfg$bootstrap %||% list()
B_requested <- as.integer(boot_cfg$replicates %||% 1000L)
if (!is.finite(B_requested) || B_requested < 500L) {
  .tt_fail("MS_TOO_FEW_BOOTSTRAPS", sprintf("%s replicates were requested.", format(B_requested)))
}
tt_qc_pass(ledger, "TT-21",
           sprintf("Not triggered: %d bootstrap replicates were requested.", B_requested))
B <- if (TEST_MODE) 20L else B_requested
PRODUCTION_ELIGIBLE <- !TEST_MODE

msg("[7/10] full-pipeline bootstrap (%d replicates)", B)
boot_unit <- if (!all(is.na(work$.site)) && length(unique(work$.site)) >= 10L) "site" else "original individual"
# Row indices per resampling unit, precomputed once. Subsetting the frame per
# drawn unit and rbind()-ing 400 small data.frames inside every replicate is
# the difference between a 500-replicate run taking minutes and taking an hour.
unit_rows <- split(seq_len(nrow(work)),
                   if (identical(boot_unit, "site")) work$.site else work$.original_id)
units <- names(unit_rows)
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)
rng_state <- paste(utils::head(as.integer(.Random.seed), 8), collapse = ",")

B_SENS <- if (SENS_BOOTSTRAP)
  max(2L, min(B, as.integer(sens_cfg$bootstrap_replicates %||% B))) else 0L

boot_rows <- matrix(NA_real_, nrow = B, ncol = 3L,
                    dimnames = list(NULL, c("risk_a", "risk_b", "rd")))
boot_curve_a <- matrix(NA_real_, nrow = B, ncol = length(HORIZON_PERIODS))
boot_curve_b <- matrix(NA_real_, nrow = B, ncol = length(HORIZON_PERIODS))
# One column per shared-sample sensitivity, filled from the SAME resample as the
# primary estimate in that replicate (RULING-15).
boot_shared <- matrix(NA_real_, nrow = B, ncol = length(sens_shared),
                      dimnames = list(NULL, vapply(sens_shared, function(s) s$key, character(1))))
failures <- list()
for (b in seq_len(B)) {
  drawn <- sample(units, length(units), replace = TRUE)
  res <- tryCatch({
    if (identical(TEST_HOOK, "bootstrap_fail") && b %% 3L != 0L) {
      stop("test hook: deterministic replicate failure")
    }
    picked <- unit_rows[drawn]
    idx <- unlist(picked, use.names = FALSE)
    # A subject drawn twice must behave as two independent units, so each draw
    # gets its own suffix on both the person and the analysis-unit identifier.
    tag <- rep(seq_along(drawn), times = lengths(picked))
    bd <- work[idx, , drop = FALSE]
    bd$.original_id <- paste0(bd$.original_id, "#", tag)
    bd$.clone_id <- paste0(bd$.clone_id, "#", tag)
    bd$.id <- bd$.clone_id
    bd <- bd[order(bd$.clone_id, bd$.k), , drop = FALSE]
    r <- run_analysis(bd, trunc_lo, trunc_hi, positivity = FALSE)
    list(std = r$std, data = bd, weights = r$weights)
  }, error = function(e) {
    failures[[length(failures) + 1L]] <<- data.frame(
      replicate = b, reason = conditionMessage(e), stringsAsFactors = FALSE)
    NULL
  })
  if (is.null(res)) next
  boot_curve_a[b, ] <- res$std$risk1
  boot_curve_b[b, ] <- res$std$risk0
  boot_rows[b, ] <- c(res$std$risk1[length(HORIZON_PERIODS)], res$std$risk0[length(HORIZON_PERIODS)],
                      res$std$risk1[length(HORIZON_PERIODS)] - res$std$risk0[length(HORIZON_PERIODS)])
  # Shared-sample sensitivities off the same resample. A sensitivity that fails
  # in one replicate loses that replicate only -- it never invalidates the
  # primary draw, and it never silently borrows the primary interval.
  if (b <= B_SENS && length(sens_shared)) {
    for (j in seq_along(sens_shared)) {
      boot_shared[b, j] <- tryCatch(
        suppressWarnings(sens_shared[[j]]$fn(res$data, res$weights)),
        error = function(e) NA_real_)
    }
  }
}
n_ok <- sum(stats::complete.cases(boot_rows))
boot_failures <- if (length(failures)) do.call(rbind, failures) else
  data.frame(replicate = integer(0), reason = character(0), stringsAsFactors = FALSE)
utils::write.csv(boot_failures, opath("qc/bootstrap_failures.csv"), row.names = FALSE, na = "")
if (n_ok < 0.95 * B) {
  .tt_fail("MS_BOOTSTRAP_FAILURE",
           sprintf("%d of %d replicates completed; failure reasons are retained in qc/bootstrap_failures.csv.",
                   n_ok, B))
}
tt_qc_pass(ledger, "TT-22",
           sprintf("Not triggered: %d of %d bootstrap replicates completed successfully.", n_ok, B))

alpha <- 1 - ci_level_frac
pctl <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 2L) return(c(NA_real_, NA_real_))
  unname(stats::quantile(v, probs = c(alpha / 2, 1 - alpha / 2), type = 7))
}
ci_a <- pctl(boot_rows[, "risk_a"])
ci_b <- pctl(boot_rows[, "risk_b"])
ci_rd <- pctl(boot_rows[, "rd"])
se_rd <- stats::sd(boot_rows[, "rd"], na.rm = TRUE)
# C12: P is read off the bootstrap distribution (null = 0 for a difference), so it
# agrees with the percentile CI above; a Wald z from the bootstrap SD could not.
p_rd <- if (is.finite(se_rd) && se_rd > 0) tt_boot_p(boot_rows[, "rd"], null = 0) else NA_real_

# ------------------------------- 9b. bootstrap for the subset sensitivities ---
# A subset sensitivity is resampled over ITS OWN original individuals. Even when
# the primary analysis resamples sites, a single-site restriction has no site
# left to resample, so the subset unit is always the original individual and the
# row records which unit it used.
boot_subset_draws <- function(frame, fn, n_rep) {
  out <- rep(NA_real_, max(n_rep, 0L))
  if (n_rep < 2L || !nrow(frame)) return(out)
  ur <- split(seq_len(nrow(frame)), frame$.original_id)
  un <- names(ur)
  if (length(un) < 2L) return(out)
  for (b in seq_len(n_rep)) {
    drawn <- sample(un, length(un), replace = TRUE)
    picked <- ur[drawn]
    idx <- unlist(picked, use.names = FALSE)
    tag <- rep(seq_along(drawn), times = lengths(picked))
    bd <- frame[idx, , drop = FALSE]
    bd$.original_id <- paste0(bd$.original_id, "#", tag)
    bd$.clone_id <- paste0(bd$.clone_id, "#", tag)
    bd$.id <- bd$.clone_id
    bd <- bd[order(bd$.clone_id, bd$.k), , drop = FALSE]
    out[b] <- tryCatch(suppressWarnings(fn(bd)), error = function(e) NA_real_)
  }
  out
}

#' Percentile interval for one sensitivity from its own draws. An analysis whose
#' own bootstrap does not clear the same 95% success rule as the primary gets NO
#' interval -- never a borrowed one.
sens_interval <- function(v, requested) {
  finite <- v[is.finite(v)]
  n_s <- length(finite)
  if (requested < 2L) {
    return(list(lo = NA_real_, hi = NA_real_, se = NA_real_, n_ok = 0L, n_req = 0L,
                method = "not estimated (per-analysis bootstrap disabled)"))
  }
  if (n_s < ceiling(0.95 * requested) || n_s < 2L) {
    return(list(lo = NA_real_, hi = NA_real_, se = NA_real_, n_ok = n_s, n_req = requested,
                method = "not estimated (fewer than 95% of this analysis's replicates completed)"))
  }
  q <- unname(stats::quantile(finite, probs = c(alpha / 2, 1 - alpha / 2), type = 7))
  list(lo = q[1], hi = q[2], se = stats::sd(finite), n_ok = n_s, n_req = requested,
       method = "percentile bootstrap of this analysis")
}

curve <- do.call(rbind, lapply(seq_along(HORIZON_PERIODS), function(i) {
  ca <- pctl(boot_curve_a[, i]); cb <- pctl(boot_curve_b[, i])
  at_risk <- length(unique(work$.original_id[work$.k >= horizon_k[i]]))
  ess_i <- kish_ess(work$.w[work$.k == horizon_k[i]])
  rbind(
    data.frame(analysis_id = ANALYSIS_ID, strategy_id = sids[1], strategy_label = STRATEGY_A,
               time = HORIZON_TIMES[i], risk = primary$std$risk1[i], ci_low = ca[1], ci_high = ca[2],
               n_at_risk_unweighted = at_risk, weighted_ess = ess_i, stringsAsFactors = FALSE),
    data.frame(analysis_id = ANALYSIS_ID, strategy_id = sids[2], strategy_label = STRATEGY_B,
               time = HORIZON_TIMES[i], risk = primary$std$risk0[i], ci_low = cb[1], ci_high = cb[2],
               n_at_risk_unweighted = at_risk, weighted_ess = ess_i, stringsAsFactors = FALSE))
}))

# --------------------------------------------- 10. secondary Cox / PH check --
HR <- NA_real_; HR_LO <- NA_real_; HR_HI <- NA_real_; HR_P <- NA_real_; PH_P <- NA_real_
want_hr <- "HR" %in% toupper(as.character(estimand$primary_measures %||% character(0))) ||
  isTRUE(cfg$secondary_hazard_ratio %||% FALSE)
if (want_hr) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    .tt_fail("MS_MISSING_PACKAGE", "A weighted Cox hazard ratio was requested but the 'survival' package is absent.")
  }
  sv <- survival::Surv(work$.t0, work$.t1, work$.y == 1L)
  cx <- tryCatch(suppressWarnings(survival::coxph(
    stats::as.formula(paste0("sv ~ ", STRAT_COL, " + cluster(.original_id)")),
    data = work, weights = work$.w, robust = TRUE, x = TRUE, model = TRUE)), error = function(e) NULL)
  if (!is.null(cx)) {
    sm <- summary(cx)$coefficients
    HR <- unname(exp(sm[1, "coef"]))
    se <- unname(sm[1, "robust se"])
    HR_LO <- exp(log(HR) - stats::qnorm(1 - alpha / 2) * se)
    HR_HI <- exp(log(HR) + stats::qnorm(1 - alpha / 2) * se)
    HR_P <- unname(sm[1, ncol(sm)])
    zp <- tryCatch(survival::cox.zph(cx), error = function(e) NULL)
    if (!is.null(zp)) PH_P <- unname(zp$table[nrow(zp$table), "p"])
  }
}
if (is.finite(PH_P)) {
  if (PH_P < 0.05) {
    tt_qc_set(ledger, "TT-23", "WARN",
              sprintf("The global proportional-hazards test gives %s.", tt_p_text(PH_P)))
  } else {
    tt_qc_pass(ledger, "TT-23",
               sprintf("Not triggered: the global proportional-hazards test gives %s.", tt_p_text(PH_P)))
  }
} else {
  tt_qc_set(ledger, "TT-23", "NOT_APPLICABLE")
}

# ------------------------------------------------------ 11. sensitivities ----
# Point estimates and intervals come from the SAME closures declared in section
# 8b, so a row's interval always belongs to the analysis printed beside it
# (RULING-15). No row reuses another row's standard error.
msg("[8/10] prespecified sensitivity analyses")
sens_rows <- list()
add_sens <- function(label, est, ci, note, n_units = n_subjects, n_ev = n_events_total,
                     unit = boot_unit) {
  sens_rows[[length(sens_rows) + 1L]] <<- data.frame(
    analysis_label = label, estimate = est, ci_low = ci$lo, ci_high = ci$hi,
    std_error = ci$se, bootstrap_replicates = as.integer(ci$n_req),
    bootstrap_successful = as.integer(ci$n_ok), resampling_unit = unit,
    interval_method = ci$method,
    n_unweighted = as.integer(n_units), n_events = as.integer(n_ev),
    note = note, stringsAsFactors = FALSE)
}

add_sens("Primary analysis", RD,
         list(lo = ci_rd[1], hi = ci_rd[2], se = se_rd, n_ok = n_ok, n_req = B,
              method = "percentile bootstrap of this analysis"),
         sprintf("Stabilized weights truncated at the %s/%s percentiles.",
                 format(100 * trunc_lo), format(100 * trunc_hi)))

RD_UNTR <- NA_real_
for (j in seq_along(sens_shared)) {
  sp <- sens_shared[[j]]
  est <- tryCatch(suppressWarnings(sp$fn(primary$data, primary$weights)),
                  error = function(e) NA_real_)
  if (!is.finite(est)) next
  if (identical(sp$key, "untruncated")) RD_UNTR <- est
  add_sens(sp$label, est, sens_interval(boot_shared[seq_len(B_SENS), j], B_SENS), sp$note)
}
if (!is.finite(RD_UNTR)) RD_UNTR <- rd_of(run_analysis(work, 0, 1)$std)

for (sp in sens_subset) {
  est <- tryCatch(suppressWarnings(sp$fn(sp$frame)), error = function(e) NA_real_)
  if (!is.finite(est)) next
  draws <- boot_subset_draws(sp$frame, sp$fn, B_SENS)
  add_sens(sp$label, est, sens_interval(draws, B_SENS), sp$note,
           n_units = length(unique(sp$frame$.original_id)),
           n_ev = sum(sp$frame$.y), unit = "original individual")
}

sens <- do.call(rbind, sens_rows)
rownames(sens) <- NULL
SENS_NOT_ESTIMATED <- sum(!is.finite(sens$ci_low))

EV_POINT <- NA_real_; EV_BOUND <- NA_real_
if (isTRUE(cfg$evalue %||% FALSE)) {
  if (!is.finite(HR)) {
    .tt_fail("MS_INVALID_EVALUE",
             "No positive ratio-scale estimate was produced; an E-value cannot be computed for a risk difference.")
  }
  evr <- tt_evalue(HR, HR_LO, HR_HI)
  EV_POINT <- evr$point; EV_BOUND <- evr$bound
  tt_qc_pass(ledger, "TT-29", "Not triggered: the E-value was computed for an eligible positive ratio-scale estimate.")
} else {
  tt_qc_set(ledger, "TT-29", "NOT_APPLICABLE")
}

# ------------------------------------------------------------- 12. tables ----
msg("[9/10] tables, figures, and drafted report")

utils::write.csv(protocol$verbatim, opath("tables/target_trial_protocol.csv"), row.names = FALSE, na = "")

deviations <- list(
  eligibility = "Eligibility is assessed from recorded data rather than by a screening visit.",
  strategies = "Strategy adherence is inferred from recorded treatment status at each decision time.",
  follow_up = "Follow-up ends at the administrative horizon, the first outcome, a competing event, or loss to follow-up.",
  outcome = "Outcome ascertainment depends on the completeness of the source records.",
  causal_contrast = "The contrast is identified under the stated assumptions, not by design.",
  analysis_plan = sprintf("Route: %s. %s", toupper(ROUTE), ruling$reason))
pm <- data.frame(
  analysis_id = ANALYSIS_ID,
  component_id = protocol$verbatim$component_id,
  target_trial_specification = protocol$verbatim$target_trial_specification,
  observational_mapping = protocol$verbatim$observational_mapping,
  rationale = protocol$verbatim$rationale,
  source_or_owner = protocol$verbatim$source_or_owner,
  deviation_or_limitation = vapply(protocol$verbatim$component_id, function(cp) {
    if (identical(cp, "assignment")) "No random assignment; exchangeability is conditional on measured history."
    else deviations[[cp]] %||% ""
  }, character(1)),
  declared_time_zero = tz$time_zero,
  route_ruling = ROUTE,
  stringsAsFactors = FALSE)
utils::write.csv(pm, opath("tables/protocol_mapping.csv"), row.names = FALSE, na = "")

flow_stages <- list(
  c("Subject-period records supplied", nrow(ana)),
  c("Unique individuals supplied", length(unique(ana$.id))),
  c("Eligible individuals at time zero", length(unique(ana$.id[ana$.elig == 1L & ana$.k == 0L]))),
  c(if (identical(ROUTE, "ccw")) "Strategy copies created" else if (identical(ROUTE, "sequential")) "Trial memberships created" else "Analysis units followed",
    length(unique(work$.clone_id))),
  c("Person-period records analysed", nrow(work)),
  c("Artificially censored at first deviation", sum(work$.artcens == 1L)),
  c("Natural loss to follow-up", sum(work$.cen == 1L)),
  c("Competing events", sum(work$.cmp == 1L)),
  c("Outcome events", sum(work$.y == 1L)))
cohort_flow <- data.frame(
  analysis_id = ANALYSIS_ID,
  stage = vapply(flow_stages, function(x) x[1], character(1)),
  count = as.integer(vapply(flow_stages, function(x) x[2], character(1))),
  stringsAsFactors = FALSE)
utils::write.csv(cohort_flow, opath("tables/cohort_flow.csv"), row.names = FALSE, na = "")

wsum <- do.call(rbind, lapply(sort(unique(work$.k)), function(k) {
  ix <- work$.k == k
  wr <- work$.w_raw[ix]; wt <- work$.w[ix]
  bk <- bal[bal$decision_time == k, , drop = FALSE]
  data.frame(
    analysis_id = ANALYSIS_ID, decision_time = k,
    period_time = time_of_period(k),
    n_rows = sum(ix), n_individuals = length(unique(work$.original_id[ix])),
    n_treated = sum(work$.a[ix] == 1L),
    pct_treated = 100 * mean(work$.a[ix] == 1L),
    weight_mean = mean(wr), weight_sd = stats::sd(wr),
    weight_cv = stats::sd(wr) / mean(wr),
    weight_min = min(wr), weight_max = max(wr),
    weight_p1 = unname(stats::quantile(wr, 0.01)),
    weight_p5 = unname(stats::quantile(wr, 0.05)),
    weight_median = stats::median(wr),
    weight_p95 = unname(stats::quantile(wr, 0.95)),
    weight_p99 = unname(stats::quantile(wr, 0.99)),
    weight_median_trunc = stats::median(wt),
    weight_p1_trunc = unname(stats::quantile(wt, 0.01)),
    weight_p99_trunc = unname(stats::quantile(wt, 0.99)),
    weight_sum = sum(wt),
    pct_truncated = 100 * mean(wr < (tr$lo %||% -Inf) | wr > (tr$hi %||% Inf)),
    # Raw and truncated are reported side by side on purpose: their ratio is how
    # much information the extreme weights destroyed (spec sec 5.2).
    kish_ess_raw = kish_ess(wr),
    kish_ess_truncated = kish_ess(wt),
    ess_strategy_a_truncated = kish_ess(wt[work[[STRAT_COL]][ix] == 1L]),
    ess_strategy_b_truncated = kish_ess(wt[work[[STRAT_COL]][ix] == 0L]),
    max_weighted_smd = if (nrow(bk)) max(abs(bk$smd_weighted), na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE)
}))
utils::write.csv(wsum, opath("tables/weight_summary.csv"), row.names = FALSE, na = "")

psum <- do.call(rbind, lapply(sort(unique(work$.k)), function(k) {
  ix <- work$.k == k
  data.frame(analysis_id = ANALYSIS_ID, decision_time = k,
             n_rows = sum(ix),
             p_denominator_min = min(wobj$p_denom[ix]),
             p_denominator_p1 = unname(stats::quantile(wobj$p_denom[ix], 0.01)),
             p_denominator_median = stats::median(wobj$p_denom[ix]),
             p_denominator_max = max(wobj$p_denom[ix]),
             p_numerator_min = min(wobj$p_num[ix]),
             p_numerator_median = stats::median(wobj$p_num[ix]),
             p_numerator_max = max(wobj$p_num[ix]),
             observed_treatment_prevalence = mean(work$.a[ix] == 1L),
             stringsAsFactors = FALSE)
}))
utils::write.csv(psum, opath("tables/probability_summary.csv"), row.names = FALSE, na = "")

# One resolver for the display label, used by the CSV's `variable_label` column,
# by the Figure 3 y-axis, and by the TT-26 scan (RULING-13). The three can no
# longer disagree, and none of them can fall back to the raw column name.
BAL_VAR_LABELS <- vapply(bal$variable, function(v) lab_of(v), character(1))
BAL_ROW_LABELS <- if (nrow(bal)) sprintf("%s (%s %s)", BAL_VAR_LABELS,
                                         tt_title_unit(time_unit),
                                         format(bal$decision_time)) else character(0)
bal_out <- bal
bal_out$analysis_id <- ANALYSIS_ID
bal_out$variable_label <- BAL_VAR_LABELS
bal_out$comparison <- BALANCE_COMPARISON
bal_out <- bal_out[, c("analysis_id", "decision_time", "variable", "variable_label",
                       "comparison", "smd_unweighted", "smd_weighted")]
utils::write.csv(bal_out, opath("tables/balance_by_time.csv"), row.names = FALSE, na = "")

MODEL_SPEC_HASH <- NULL
hash_available <- requireNamespace("digest", quietly = TRUE)
spec_payload <- paste(c(ANALYSIS_ID, ROUTE, primary$fit$formula,
                        unname(wobj$formulas), format(trunc_lo), format(trunc_hi),
                        paste(allowed_vars, collapse = ","), format(SEED), format(B_requested)),
                      collapse = "|")
MODEL_SPEC_HASH <- if (hash_available) digest::digest(spec_payload, algo = "sha256") else
  paste0("nohash-", formatC(sum(utils::strtoi(charToRaw(spec_payload), 16L)), format = "d"))

curve$model_spec_hash <- MODEL_SPEC_HASH
curve <- curve[, c("analysis_id", "model_spec_hash", "strategy_id", "strategy_label", "time",
                   "risk", "ci_low", "ci_high", "n_at_risk_unweighted", "weighted_ess")]
utils::write.csv(curve, opath("tables/standardized_risk_curve.csv"), row.names = FALSE, na = "")

et <- new_effect_table()
et <- add_effect_rows(et, term = STRATEGY_A, analysis_id = ANALYSIS_ID, effect_type = "risk",
                      estimate = RISK_A, ci_low = ci_a[1], ci_high = ci_a[2],
                      ci_level = ci_level_frac, n_unweighted = as.integer(n_subjects),
                      n_events = as.integer(n_events_total), weighted = TRUE,
                      test_name = "standardized pooled logistic",
                      model_spec_hash = MODEL_SPEC_HASH,
                      notes = "Standardized cumulative risk under the assigned strategy.",
                      contrast = "strategy_risk")
et <- add_effect_rows(et, term = STRATEGY_B, analysis_id = ANALYSIS_ID, effect_type = "risk",
                      estimate = RISK_B, ci_low = ci_b[1], ci_high = ci_b[2],
                      ci_level = ci_level_frac, n_unweighted = as.integer(n_subjects),
                      n_events = as.integer(n_events_total), weighted = TRUE,
                      test_name = "standardized pooled logistic",
                      model_spec_hash = MODEL_SPEC_HASH,
                      notes = "Standardized cumulative risk under the assigned strategy.",
                      contrast = "strategy_risk")
CONTRAST_LABEL <- sprintf("%s versus %s", STRATEGY_A, STRATEGY_B)
et <- add_effect_rows(et, term = CONTRAST_LABEL, analysis_id = ANALYSIS_ID, effect_type = "prop_diff",
                      estimate = RD, ci_low = ci_rd[1], ci_high = ci_rd[2],
                      ci_level = ci_level_frac, p_value = p_rd, n_unweighted = as.integer(n_subjects),
                      n_events = as.integer(n_events_total), weighted = TRUE,
                      test_name = "full-pipeline cluster bootstrap",
                      model_spec_hash = MODEL_SPEC_HASH,
                      notes = "Primary estimand: standardized risk difference at the configured horizon.",
                      contrast = "primary")
if (is.finite(HR)) {
  et <- add_effect_rows(et, term = CONTRAST_LABEL, analysis_id = ANALYSIS_ID, effect_type = "HR",
                        estimate = HR, ci_low = HR_LO, ci_high = HR_HI, ci_level = ci_level_frac,
                        p_value = HR_P, n_unweighted = as.integer(n_subjects),
                        n_events = as.integer(n_events_total), weighted = TRUE,
                        test_name = "weighted Cox model with subject-cluster robust variance",
                        model_spec_hash = MODEL_SPEC_HASH,
                        notes = "Secondary; a hazard ratio is not interpreted as a risk ratio.",
                        contrast = "secondary")
}
if (identical(TEST_HOOK, "effect_schema")) et$estimate <- format(et$estimate)
vres <- validate_effect_table(et)
if (!isTRUE(vres$ok)) {
  .tt_fail("MS_EFFECT_SCHEMA", paste(vres$errors, collapse = " "))
}
if (!is.numeric(et$estimate) || !is.numeric(et$ci_low) || !is.numeric(et$ci_high) ||
    !is.numeric(et$p_value)) {
  .tt_fail("MS_EFFECT_SCHEMA", "One or more of estimate, ci_low, ci_high, p_value is not stored numerically.")
}
tt_qc_pass(ledger, "TT-24",
           sprintf("Not triggered: the effect table satisfies the canonical suite schema across %d rows with numeric estimate, interval, and P-value storage.",
                   nrow(et)))
et_out <- et
et_out$method <- ifelse(et_out$effect_type == "HR",
                        "Weighted Cox proportional-hazards model",
                        sprintf("Standardized %s (%s route)", OUTCOME_MODEL_LABEL, toupper(ROUTE)))
et_out$adjustment <- paste(c(sprintf("longitudinal %s weights", if (stabilized) "stabilized" else "unstabilized"),
                             sprintf("baseline: %s", paste(vapply(roles$baseline_covariates, function(v) lab_of(v, v), character(1)), collapse = "; ")),
                             sprintf("time-varying: %s", paste(vapply(roles$time_varying_confounders, function(v) lab_of(v, v), character(1)), collapse = "; "))),
                           collapse = " | ")
et_out$outcome <- OUTCOME_LABEL
et_out$scale <- ifelse(et_out$effect_type == "HR", "ratio", "absolute")
et_out$term_type <- ifelse(et_out$effect_type == "risk", "strategy", "contrast")
et_out$std_error <- ifelse(et_out$effect_type == "prop_diff", se_rd, NA_real_)
et_out$converged <- isTRUE(primary$fit$converged)
et_out$warnings <- paste(tt_qc_table(ledger)$qc_id[tt_qc_table(ledger)$status == "WARN"], collapse = ";")
ms_flow_effects(et_out, length(unique(raw[[roles$id]])), "original subjects before eligibility and cloning")
utils::write.csv(et_out, opath("tables/effect_estimates.csv"), row.names = FALSE, na = "")

sens$analysis_id <- ANALYSIS_ID
sens$model_spec_hash <- MODEL_SPEC_HASH
sens$effect_type <- "prop_diff"
sens$ci_level <- ci_level_frac
utils::write.csv(sens[, c("analysis_id", "model_spec_hash", "analysis_label", "effect_type",
                          "estimate", "ci_low", "ci_high", "ci_level", "std_error",
                          "interval_method", "bootstrap_replicates", "bootstrap_successful",
                          "resampling_unit", "n_unweighted", "n_events", "note")],
                 opath("tables/sensitivity_estimates.csv"), row.names = FALSE, na = "")

bsum <- data.frame(analysis_id = ANALYSIS_ID, model_spec_hash = MODEL_SPEC_HASH,
                   replicates_requested = B_requested, replicates_run = B,
                   replicates_successful = n_ok,
                   success_rate = n_ok / B, resampling_unit = boot_unit,
                   rng_kind = "L'Ecuyer-CMRG", seed = SEED, rng_state_head = rng_state,
                   workers = 1L, production_eligible = PRODUCTION_ELIGIBLE,
                   risk_a_se = stats::sd(boot_rows[, "risk_a"], na.rm = TRUE),
                   risk_b_se = stats::sd(boot_rows[, "risk_b"], na.rm = TRUE),
                   risk_difference_se = se_rd, stringsAsFactors = FALSE)
utils::write.csv(bsum, opath("tables/bootstrap_summary.csv"), row.names = FALSE, na = "")
if (identical(ROUTE, "ccw")) {
  clone_flow$analysis_id <- ANALYSIS_ID
  utils::write.csv(clone_flow, opath("tables/clone_flow.csv"), row.names = FALSE, na = "")
}
if (identical(ROUTE, "sequential")) {
  seq_flow$analysis_id <- ANALYSIS_ID
  utils::write.csv(seq_flow, opath("tables/sequential_trial_flow.csv"), row.names = FALSE, na = "")
}

# ------------------------------------------------------------ 13. figures ----
fig_paths <- character(0)
p1 <- c(opath("figures/cohort_flow.png"), opath("figures/cohort_flow.pdf"))
tt_render_figure(p1[1], p1[2],
                 tt_fig_cohort_flow(cohort_flow,
                                    sprintf("Flow through the observational target-trial emulation (%s route)",
                                            toupper(ROUTE))),
                 width = 8, height = 6.2)
p2 <- c(opath("figures/weights_by_time.png"), opath("figures/weights_by_time.pdf"))
tt_render_figure(p2[1], p2[2],
                 tt_fig_weights(wsum, 100 * trunc_lo, 100 * trunc_hi, time_unit,time_variable=roles$time_start))
p3 <- c(opath("figures/balance_by_time.png"), opath("figures/balance_by_time.pdf"))
tt_render_figure(p3[1], p3[2], tt_fig_balance(bal, BAL_ROW_LABELS),
                 width = 9, height = max(4.2, 0.34 * nrow(bal) + 2))
p4 <- c(opath("figures/cumulative_risk.png"), opath("figures/cumulative_risk.pdf"))
tt_render_figure(p4[1], p4[2],
                 tt_fig_risk_curve(curve, STRATEGY_A, STRATEGY_B, OUTCOME_LABEL, unit_plural, CI_LEVEL))
p5 <- c(opath("figures/sensitivity_forest.png"), opath("figures/sensitivity_forest.pdf"))
favours <- c(sprintf("Favours %s", STRATEGY_A), sprintf("Favours %s", STRATEGY_B))
tt_render_figure(p5[1], p5[2],
                 tt_fig_sensitivity_forest(
                   sens, CONTRAST_LABEL, CI_LEVEL, favours, outcome_label = OUTCOME_LABEL,
                   footnote = sprintf("Risk difference on the absolute scale; negative values favour %s. Every interval is a percentile bootstrap interval of the analysis on its own row: analyses sharing the primary sample are recomputed inside each primary replicate, and an analysis on a different sample (a site restriction or an alternative grace window) is resampled within that sample. No interval is borrowed from another row; a row whose own bootstrap did not clear the 95%% success rule is printed as \"interval not estimated\". Diamond marks the primary analysis.",
                                      STRATEGY_A)),
                 width = 10, height = max(4.2, 0.38 * nrow(sens) + 3.2))
fig_paths <- c(p1, p2, p3, p4, p5)
if (identical(TEST_HOOK, "figure_render")) writeLines(character(0), p4[1])
fig_problems <- tt_check_figures(fig_paths, outdir)
if (length(fig_problems)) {
  .tt_fail("MS_FIGURE_RENDER", paste(fig_problems, collapse = "; "))
}
tt_qc_pass(ledger, "TT-27",
           sprintf("Not triggered: all %d figure files rendered to nonempty PNG and PDF and no Rplots.pdf was produced.",
                   length(fig_paths)))

# ------------------------------------------------------------- 14. report ----
methods_values <- list(
  STRATEGY_A = STRATEGY_A, STRATEGY_B = STRATEGY_B,
  ELIGIBLE_POPULATION = as.character(estimand$population %||% "the eligible study population"),
  TIME_ZERO_DESCRIPTION = sprintf("the shared time zero (%s %s)", format(tz$time_zero), time_unit),
  HORIZON = format(horizon), TIME_UNIT_PLURAL = unit_plural,
  OUTCOME_LABEL = OUTCOME_LABEL,
  CAUSAL_CONTRAST = gsub("_", "-", as.character(estimand$contrast %||% "per-protocol")),
  PRIMARY_EFFECT_MEASURES = "the standardized cumulative risk under each strategy and their difference")
methods_design <- tt_fill(TT_TPL_METHODS_DESIGN, methods_values)

# The count a reader needs is the number of replicates that PRODUCED the
# interval, not the number requested. Reporting "500" while 491 succeeded
# overstates the resampling actually behind the limits (acceptance gate Major 3).
BOOTSTRAP_REPLICATES_TEXT <- sprintf("%d successful of %d", n_ok, B)
route_values <- list(
  LOWER_PERCENTILE = format(100 * trunc_lo), UPPER_PERCENTILE = format(100 * trunc_hi),
  OUTCOME_MODEL_LABEL = OUTCOME_MODEL_LABEL,
  BOOTSTRAP_REPLICATES = BOOTSTRAP_REPLICATES_TEXT, BOOTSTRAP_UNIT = boot_unit,
  SEED = format(SEED),
  GRACE_VALUE = format(max(grace_vals)),
  GRACE_UNIT = tt_unit_phrase(max(grace_vals), strategies[[1]]$grace_unit),
  POOLING_MODEL_DESCRIPTION = "a common pooled logistic outcome model with trial-start-adjusted time terms")
# The MSM paragraph (spec 10.2) describes TREATMENT weights and belongs only to
# the MSM route. Appending it to a clone-censor-weight or sequential-trial
# Methods section would describe models that route never fits. Those routes get
# their own template plus one supplementary sentence carrying the truncation,
# bootstrap and seed numbers that spec 10.3/10.4 leave unstated.
methods_route_raw <- switch(ROUTE,
  msm = tt_fill(TT_TPL_METHODS_MSM, route_values),
  ccw = paste(tt_fill(TT_TPL_METHODS_CCW, route_values),
              tt_fill(TT_TPL_METHODS_NUMBERS, route_values)),
  sequential = paste(tt_fill(TT_TPL_METHODS_SEQ, route_values),
                     tt_fill(TT_TPL_METHODS_NUMBERS, route_values)))
methods_route <- tt_fix_ordinals(methods_route_raw)
# C12: state the convention joining the interval and the P value
methods_route <- paste(methods_route, paste0(
  "Intervals are percentile bootstrap intervals, and the P value for the risk difference was derived ",
  "from the bootstrap distribution (twice the smaller tail of the replicates beyond zero), so that it ",
  "agrees with the interval."))

clone_phrase <- switch(ROUTE,
  msm = "",
  ccw = sprintf(", comprising %d strategy copies of %d eligible individuals",
                length(unique(work$.clone_id)), n_subjects),
  sequential = sprintf(", comprising %d trial memberships contributed by %d eligible individuals",
                       length(unique(work$.clone_id)), n_subjects))

results_cohort <- tt_fill(TT_TPL_RESULTS_COHORT, list(
  N_ELIGIBLE = format(n_subjects), N_EVENTS = format(as.integer(n_events_total)),
  N_PERSON_PERIODS = format(nrow(work)),
  CLONE_PHRASE = if (nzchar(clone_phrase)) clone_phrase else " ",
  WEIGHT_MEAN = tt_num(mean(work$.w_raw)), WEIGHT_SD = tt_num(stats::sd(work$.w_raw)),
  WEIGHT_MEDIAN = tt_num(stats::median(work$.w_raw)),
  WEIGHT_P99 = tt_num(unname(stats::quantile(work$.w_raw, 0.99))),
  WEIGHT_MAX = tt_num(max(work$.w_raw)),
  # The sec-10.5 sentence opens "Before truncation", so this slot is the RAW
  # effective sample size. The truncated one follows in its own sentence.
  WEIGHTED_ESS = tt_num(ess_raw, 1), PERCENT_TRUNCATED = tt_pct(tr$pct_trunc),
  MAX_WEIGHTED_SMD = tt_num(max_smd),
  POSITIVITY_SENTENCE = if (near_pos || extreme) TT_POSITIVITY_CROSSED else TT_POSITIVITY_CLEAN))
# tt_fill() refuses an empty slot value on purpose, so an inapplicable optional
# clause is passed as a single space and the orphan space is closed up here.
results_cohort <- gsub(" +([.;,])", "\\1", results_cohort)
results_cohort <- gsub("  +", " ", results_cohort)
results_ess_trunc <- tt_fill(TT_TPL_RESULTS_ESS_TRUNCATED,
                             list(WEIGHTED_ESS_TRUNCATED = tt_num(ess, 1)))
# The maximum-SMD sentence of the sec-10.5 template does not say WHICH panel the
# number came from, and on the cloned routes that panel is deliberately narrow
# (RULING-11), so the scope is stated immediately after it.
results_balance_scope <- sprintf(
  "Balance was assessed over %s, comparing the %s.", BALANCE_SCOPE, BALANCE_COMPARISON)

hr_sentence <- if (is.finite(HR)) tt_fill(TT_TPL_HR_SENTENCE, list(
  HR = tt_num(HR, 2), CI_LEVEL = format(CI_LEVEL), HR_LOW = tt_num(HR_LO, 2),
  HR_HIGH = tt_num(HR_HI, 2))) else ""
results_primary <- tt_fill(TT_TPL_RESULTS_PRIMARY, list(
  HORIZON = format(horizon), TIME_UNIT_PLURAL = unit_plural,
  RISK_A = tt_num(RISK_A), CI_LEVEL = format(CI_LEVEL),
  RISK_A_LOW = tt_num(ci_a[1]), RISK_A_HIGH = tt_num(ci_a[2]),
  RISK_B = tt_num(RISK_B), RISK_B_LOW = tt_num(ci_b[1]), RISK_B_HIGH = tt_num(ci_b[2]),
  STRATEGY_A = STRATEGY_A, STRATEGY_B = STRATEGY_B,
  RISK_DIFFERENCE = tt_num(100 * RD, 1), RD_LOW = tt_num(100 * ci_rd[1], 1),
  RD_HIGH = tt_num(100 * ci_rd[2], 1), P_TEXT = tt_p_text(p_rd),
  HR_SENTENCE = if (nzchar(hr_sentence)) hr_sentence else " "))
results_primary <- trimws(gsub("  +", " ", results_primary))

results_sens <- tt_fill(TT_TPL_RESULTS_SENSITIVITY, list(
  UNTRUNCATED_ESTIMATE = sprintf("%s percentage points", tt_num(100 * RD_UNTR, 1)),
  PRIMARY_ESTIMATE = sprintf("%s percentage points", tt_num(100 * RD, 1)),
  SENSITIVITY_MIN = sprintf("%s percentage points", tt_num(100 * min(sens$estimate), 1)),
  SENSITIVITY_MAX = sprintf("%s percentage points", tt_num(100 * max(sens$estimate), 1)),
  GRACE_SENSITIVITY_SENTENCE = GRACE_SENTENCE))

table3 <- data.frame(
  label = c(STRATEGY_A, STRATEGY_B, CONTRAST_LABEL),
  measure = c("Risk", "Risk", "Risk difference"),
  estimate = c(RISK_A, RISK_B, RD),
  ci_low = c(ci_a[1], ci_b[1], ci_rd[1]),
  ci_high = c(ci_a[2], ci_b[2], ci_rd[2]),
  p_value = c(NA_real_, NA_real_, p_rd),
  n_unweighted = rep(as.integer(n_subjects), 3L),
  n_events = rep(as.integer(n_events_total), 3L),
  analysis = c("Primary", "Primary", "Primary"), stringsAsFactors = FALSE)
if (is.finite(HR)) {
  table3 <- rbind(table3, data.frame(
    label = CONTRAST_LABEL, measure = "Hazard ratio", estimate = HR, ci_low = HR_LO,
    ci_high = HR_HI, p_value = HR_P, n_unweighted = as.integer(n_subjects),
    n_events = as.integer(n_events_total), analysis = "Secondary", stringsAsFactors = FALSE))
}

legend_values <- list(
  LOWER_PERCENTILE = format(100 * trunc_lo), UPPER_PERCENTILE = format(100 * trunc_hi),
  OUTCOME_LABEL = OUTCOME_LABEL, STRATEGY_A = STRATEGY_A, STRATEGY_B = STRATEGY_B,
  HORIZON = format(horizon), TIME_UNIT_PLURAL = unit_plural, CI_LEVEL = format(CI_LEVEL),
  BOOTSTRAP_REPLICATES = BOOTSTRAP_REPLICATES_TEXT, BOOTSTRAP_UNIT = boot_unit,
  PRIMARY_CONTRAST_LABEL = CONTRAST_LABEL)
legend3 <- if (identical(ROUTE, "msm")) TT_LEGEND_3 else
  paste(TT_LEGEND_3, TT_LEGEND_3_CLONED_SCOPE)
legends <- tt_fix_ordinals(c(
  "# Figure legends", "",
  TT_LEGEND_1, "",
  tt_fill(TT_LEGEND_2, legend_values), "",
  legend3, "",
  tt_fill(TT_LEGEND_4, legend_values), "",
  tt_fill(TT_LEGEND_5, legend_values), ""))
writeLines(legends, opath("report/figure_legends.md"), useBytes = TRUE)

shell_protocol <- tt_table1_protocol(protocol, deviations)
shell_rest <- c(tt_table2_weights(wsum),
                tt_table3_effects(table3, CI_LEVEL, format(horizon), unit_plural))
shells <- c("# Table shells", "", shell_protocol, shell_rest)
if (identical(TEST_HOOK, "number_mismatch")) {
  shells <- sub(tt_num(RD), tt_num(RD + 0.137), shells, fixed = TRUE)
  shell_rest <- sub(tt_num(RD), tt_num(RD + 0.137), shell_rest, fixed = TRUE)
}
writeLines(shells, opath("report/table_shells.md"), useBytes = TRUE)

draft <- c(
  sprintf("# %s -- drafted Methods and Results", ANALYSIS_ID), "",
  "## Methods", "",
  "### Design and estimand", "", methods_design, "",
  sprintf("### Analysis: %s", switch(ROUTE,
    msm = "marginal structural model with longitudinal inverse-probability weights",
    ccw = "clone-censor-weight",
    sequential = "sequential emulated trials")),
  "", methods_route, "",
  "## Results", "",
  "### Cohort and weights", "",
  paste(results_cohort, results_ess_trunc, results_balance_scope), "",
  "### Primary effect", "", results_primary, "",
  "### Sensitivity analyses", "", results_sens, "",
  "## Limitations", "", TT_LIMITATIONS, "")
if (identical(TEST_HOOK, "claim")) draft <- c(draft, "", "The randomized trial proved the benefit.")
if (identical(TEST_HOOK, "unsafe_label")) {
  # Spec TT-26 fixture: a column "mapped to itself", i.e. never given a
  # publication-safe English label, that nonetheless reaches the prose.
  leak_col <- roles$time_varying_confounders[1]
  labels[[leak_col]] <- leak_col
  draft <- c(draft, "", sprintf("Adjusted for %s at each decision time.", leak_col))
}
writeLines(draft, opath("report/methods_results_draft.md"), useBytes = TRUE)

# Every reader-facing string, including the ones that only ever appear inside a
# rendered figure. Defined once and used by BOTH the claim-ceiling scan (TT-32)
# and the unsafe-label scan (TT-26) -- a figure axis is as public as a sentence.
axis_text <- c(BAL_ROW_LABELS, BAL_VAR_LABELS,
               sprintf("Standardized cumulative incidence of %s (%s%% CI)", OUTCOME_LABEL, CI_LEVEL),
               sprintf("Time since time zero (%s)", unit_plural),
               sprintf("Treatment decision time (%s)", time_unit),
               sprintf("Risk difference in %s (%s%% CI)", CONTRAST_LABEL, CI_LEVEL),
               favours, STRATEGY_A, STRATEGY_B,
               sens$analysis_label, sens$note, sens$interval_method,
               cohort_flow$stage)
reader_text <- c(draft, shells, legends, axis_text)
claims <- tt_scan_claims(reader_text)
if (length(claims)) {
  .tt_fail("MS_CLAIM_CEILING",
           sprintf("Forbidden wording found in the drafted report: %s.",
                   paste(shQuote(claims), collapse = ", ")))
}
tt_qc_pass(ledger, "TT-32",
           "Not triggered: the drafted report describes an observational target-trial emulation and contains no randomization or proof-of-causation wording.")

raw_cols <- unique(c(roles$id, roles$time_start, roles$time_stop, roles$eligible, roles$treatment,
                     roles$outcome_event, roles$censor_event, roles$competing_event,
                     roles$baseline_covariates, roles$time_varying_confounders))
# RULING-6: Table 1 IS the protocol-to-data mapping -- naming the source
# columns there is its purpose and the auditable record TT-02/TT-19 depend on.
# The TT-26 scan therefore covers the drafted prose, Tables 2-3, and every
# figure legend and axis label, but not the mapping table itself.
#
# RULING-13: the scan set now INCLUDES the rendered figure axis labels and the
# `variable_label` column of balance_by_time.csv. Those are reader-facing
# surfaces that the first implementation never scanned, which is how
# "daily_severity (t = 3)" reached a y-axis while the ledger reported TT-26
# PASS with the message "no raw source column name reaches reader-facing
# output" (acceptance gate 2026-08-23, Blocker 1). `axis_text` (built above) is
# assembled from the same objects handed to the renderers, so the check and the
# render cannot diverge.
prose_text <- c(draft, shell_rest, legends, axis_text)
unsafe <- tt_scan_unsafe_labels(prose_text, raw_cols)
if (length(unsafe)) {
  .tt_fail("MS_UNSAFE_LABEL",
           sprintf("Unmapped source column name(s) in reader-facing output: %s.",
                   paste(unsafe, collapse = ", ")))
}
tt_qc_pass(ledger, "TT-26",
           "Not triggered: every displayed variable uses a publication-safe English label; no raw source column name reaches reader-facing output.")

# TT-25: every number in the rendered report must be recomputable from the
# analysis bundle at the configured precision.
check_tokens <- c(tt_num(RISK_A), tt_num(RISK_B), tt_num(100 * RD, 1),
                  tt_num(ess_raw, 1), tt_num(ess, 1), tt_num(max(work$.w_raw)))
mismatch <- check_tokens[!vapply(check_tokens, function(tok)
  any(grepl(tok, reader_text, fixed = TRUE)), logical(1))]
render_blob <- paste(shells, collapse = " ")
if (!grepl(tt_num(RD), render_blob, fixed = TRUE)) {
  mismatch <- c(mismatch, sprintf("risk difference %s absent from the rendered tables", tt_num(RD)))
}
if (length(mismatch)) {
  .tt_fail("MS_NUMBER_MISMATCH",
           sprintf("Rendered value(s) not recoverable from the analysis bundle: %s.",
                   paste(mismatch, collapse = ", ")))
}
tt_qc_pass(ledger, "TT-25",
           "Not triggered: every headline value in the drafted report, tables, and figure legends was recomputed from the stored analysis bundle and matched at the configured precision.")

# --------------------------------------------------------- 15. provenance ----
msg("[10/10] provenance, manifest, and QC ledger")
pkgs <- data.frame(
  package = c("survival", "WeightIt", "boot", "cobalt", "data.table", "geepack", "sandwich",
              "survey", "riskRegression", "ipw", "TrialEmulation", "digest", "forestploter"),
  required = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
               FALSE, TRUE),
  stringsAsFactors = FALSE)
pkgs$available <- vapply(pkgs$package, function(p) requireNamespace(p, quietly = TRUE), logical(1))
pkgs$version <- vapply(seq_len(nrow(pkgs)), function(i)
  if (pkgs$available[i]) as.character(utils::packageVersion(pkgs$package[i])) else NA_character_,
  character(1))
pkgs$functions_checked <- c("coxph, cox.zph, Surv", "weightitMSM", "boot", "bal.tab", "data.table",
                            "geeglm", "vcovCL", "svydesign", "predictRisk", "ipwtm",
                            "trial_sequence", "digest", "forest")
pkgs$fallback <- c(
  "Only the optional secondary hazard ratio uses survival; its absence blocks that route with MS_MISSING_PACKAGE.",
  "Not used: weights are built module-locally with stats::glm() (RULING-2).",
  "Not used: the bootstrap is wrapped locally so cloning, weights, truncation, fitting and standardization repeat inside every replicate.",
  "Not used: standardized mean differences are computed module-locally and unit-tested.",
  "Not used: person-period expansion uses base R so behaviour does not depend on the package being present.",
  "Not used in the primary route.", "Not used in the primary route.", "Not used in the primary route.",
  "Not used: competing events enter through the module's own discrete-time cumulative-incidence estimator.",
  "Absent; no route depends on it (RULING-2).",
  "Absent; clone-censor-weight and sequential expansion are implemented independently (RULING-2).",
  "Absent digest downgrades SHA-256 artifact hashes to a recorded non-cryptographic checksum.",
  "Required for the sensitivity forest figure.")
utils::write.csv(pkgs, opath("package_manifest.csv"), row.names = FALSE, na = "")
if (!hash_available) {
  tt_qc_set(ledger, "TT-30", "WARN",
            "The 'digest' package is absent, so artifact hashes are recorded as a non-cryptographic checksum.")
} else {
  tt_qc_pass(ledger, "TT-30",
             sprintf("Not triggered: every package a declared route depends on is available (%s).",
                     paste(pkgs$package[pkgs$available], collapse = ", ")))
}

cfg_norm <- c(
  sprintf("analysis_id: %s", ANALYSIS_ID),
  sprintf("route: %s", ROUTE),
  sprintf("route_requested: %s", ruling$requested),
  sprintf("route_reason: %s", ruling$reason),
  sprintf("time_zero: %s", format(tz$time_zero)),
  sprintf("horizon: %s", format(horizon)),
  sprintf("time_unit: %s", time_unit),
  sprintf("contrast: %s", as.character(estimand$contrast %||% "per_protocol")),
  sprintf("competing_event_action: %s", if (nzchar(competing_action)) competing_action else "none"),
  sprintf("stabilized: %s", tolower(as.character(stabilized))),
  sprintf("truncation_lower: %s", format(trunc_lo)),
  sprintf("truncation_upper: %s", format(trunc_hi)),
  sprintf("denominator_exclude: [%s]", paste(denom_exclude, collapse = ", ")),
  sprintf("outcome_model_type: %s", om_type),
  sprintf("outcome_model_time_terms: [%s]", paste(as.character(time_terms), collapse = ", ")),
  sprintf("bootstrap_replicates_requested: %d", B_requested),
  sprintf("bootstrap_replicates_run: %d", B),
  sprintf("bootstrap_confidence_level: %s", format(ci_level_frac)),
  sprintf("bootstrap_unit: %s", boot_unit),
  sprintf("sensitivity_bootstrap: %s", tolower(as.character(SENS_BOOTSTRAP))),
  sprintf("sensitivity_bootstrap_replicates: %d", B_SENS),
  sprintf("balance_scope: %s", BALANCE_SCOPE),
  sprintf("balance_comparison: %s", BALANCE_COMPARISON),
  sprintf("seed: %d", SEED),
  sprintf("rng_kind: %s", "L'Ecuyer-CMRG"),
  sprintf("production_eligible: %s", tolower(as.character(PRODUCTION_ELIGIBLE))),
  sprintf("model_spec_hash: %s", MODEL_SPEC_HASH),
  "roles:",
  sprintf("  id: %s", roles$id), sprintf("  time_start: %s", roles$time_start),
  sprintf("  time_stop: %s", roles$time_stop), sprintf("  eligible: %s", roles$eligible),
  sprintf("  treatment: %s", roles$treatment), sprintf("  outcome_event: %s", roles$outcome_event),
  sprintf("  censor_event: %s", roles$censor_event %||% "none"),
  sprintf("  competing_event: %s", roles$competing_event %||% "none"),
  sprintf("  baseline_covariates: [%s]", paste(roles$baseline_covariates, collapse = ", ")),
  sprintf("  time_varying_confounders: [%s]", paste(roles$time_varying_confounders, collapse = ", ")),
  "strategies:",
  unlist(lapply(names(strategies), function(s) c(
    sprintf("  %s:", s),
    sprintf("    label: %s", strategies[[s]]$label),
    sprintf("    type: %s", strategies[[s]]$type),
    sprintf("    rule: %s", strategies[[s]]$rule),
    sprintf("    grace_value: %s", format(strategies[[s]]$grace_value)),
    sprintf("    grace_unit: %s", strategies[[s]]$grace_unit),
    sprintf("    adherence_tolerance: %s", format(strategies[[s]]$adherence_tolerance))))),
  "weight_model_formulas:",
  unlist(lapply(names(wobj$formulas), function(n)
    sprintf("  %s: %s", n, wobj$formulas[[n]] %||% "not fitted"))),
  sprintf("outcome_model_formula: %s", primary$fit$formula))
writeLines(cfg_norm, opath("provenance/config_normalized.yml"), useBytes = TRUE)

hash_file <- function(p) {
  if (!file.exists(p)) return(NA_character_)
  if (hash_available) digest::digest(file = p, algo = "sha256") else
    unname(tools::md5sum(p))
}
inputs <- data.frame(
  role = c("data", "protocol", "config"),
  path = c(basename(opt$data), basename(opt$protocol), basename(opt$config)),
  sha256 = c(hash_file(opt$data), hash_file(opt$protocol), hash_file(opt$config)),
  algorithm = if (hash_available) "sha256" else "md5 (digest unavailable)",
  stringsAsFactors = FALSE)
utils::write.csv(inputs, opath("provenance/input_hashes.csv"), row.names = FALSE, na = "")

model_manifest <- data.frame(
  model_spec_hash = MODEL_SPEC_HASH,
  role = c(names(wobj$formulas), "outcome"),
  formula = c(unname(vapply(wobj$formulas, function(x) x %||% NA_character_, character(1))),
              primary$fit$formula),
  stringsAsFactors = FALSE)
utils::write.csv(model_manifest, opath("provenance/model_manifest.csv"), row.names = FALSE, na = "")

bundle <- list(
  analysis_id = ANALYSIS_ID, route = ROUTE, model_spec_hash = MODEL_SPEC_HASH,
  fit = primary$fit, fit_competing = primary$fit_competing,
  weights = list(raw = work$.w_raw, truncated = work$.w, components = wobj,
                 truncation = tr, lower = trunc_lo, upper = trunc_hi,
                 kish_ess_raw = ess_raw, kish_ess_truncated = ess),
  standardization = primary$std, horizon_periods = HORIZON_PERIODS,
  horizon_times = HORIZON_TIMES,
  bootstrap = list(draws = boot_rows, curve_a = boot_curve_a, curve_b = boot_curve_b,
                   unit = boot_unit, seed = SEED, requested = B_requested, run = B,
                   successful = n_ok, failures = boot_failures),
  thresholds = list(ess_floor = ess_floor, smd = 0.10, min_events = 20L,
                    near_positivity = c(0.01, 0.99), max_raw_weight = 20),
  formulas = c(wobj$formulas, outcome = primary$fit$formula),
  estimates = list(risk_a = RISK_A, risk_b = RISK_B, risk_difference = RD,
                   ci_risk_a = ci_a, ci_risk_b = ci_b, ci_risk_difference = ci_rd,
                   p_value = p_rd, hazard_ratio = HR, hr_ci = c(HR_LO, HR_HI),
                   evalue = c(EV_POINT, EV_BOUND)),
  warnings = tt_qc_table(ledger)$qc_id[tt_qc_table(ledger)$status == "WARN"])
saveRDS(bundle, opath("provenance/analysis_bundle.rds"))
utils::capture.output(print(utils::sessionInfo()), file = opath("provenance/session_info.txt"))

qc <- tt_qc_table(ledger)
utils::write.csv(qc, opath("qc/qc_results.csv"), row.names = FALSE, na = "")
writeLines(tt_qc_render_md(qc, ANALYSIS_ID), opath("qc/qc_summary.md"), useBytes = TRUE)

results <- list(
  analysis_id = ANALYSIS_ID, route = ROUTE, route_reason = ruling$reason,
  model_spec_hash = MODEL_SPEC_HASH, seed = SEED, production_eligible = PRODUCTION_ELIGIBLE,
  estimand = list(population = as.character(estimand$population %||% ""),
                  horizon = horizon, time_unit = time_unit,
                  contrast = as.character(estimand$contrast %||% "per_protocol"),
                  competing_event_action = if (nzchar(competing_action)) competing_action else "none",
                  strategy_a = STRATEGY_A, strategy_b = STRATEGY_B),
  cohort = list(n_eligible = n_subjects, n_person_periods = nrow(work),
                n_analysis_units = length(unique(work$.clone_id)),
                n_events = as.integer(n_events_total)),
  # Raw and truncated weight diagnostics are SEPARATE objects. The first
  # implementation put the truncated ESS in with five raw-weight statistics
  # under one unlabelled "weights" object, which is how a truncated ESS ended up
  # quoted as a pre-truncation quantity (acceptance gate Blocker 4).
  weights = list(
    raw = list(mean = mean(work$.w_raw), sd = stats::sd(work$.w_raw),
               median = stats::median(work$.w_raw), max = max(work$.w_raw),
               p99 = unname(stats::quantile(work$.w_raw, 0.99)), kish_ess = ess_raw),
    truncated = list(mean = mean(work$.w), sd = stats::sd(work$.w),
                     median = stats::median(work$.w), max = max(work$.w),
                     p99 = unname(stats::quantile(work$.w, 0.99)), kish_ess = ess),
    truncation = list(lower_percentile = 100 * trunc_lo, upper_percentile = 100 * trunc_hi,
                      pct_truncated = tr$pct_trunc),
    balance = list(max_weighted_smd = max_smd, scope = BALANCE_SCOPE,
                   comparison = BALANCE_COMPARISON)),
  estimates = list(risk_a = RISK_A, risk_a_ci = ci_a, risk_b = RISK_B, risk_b_ci = ci_b,
                   risk_difference = RD, risk_difference_ci = ci_rd, p_value = p_rd,
                   hazard_ratio = HR, hazard_ratio_ci = c(HR_LO, HR_HI),
                   ph_global_p = PH_P, evalue = c(EV_POINT, EV_BOUND)),
  bootstrap = list(requested = B_requested, run = B, successful = n_ok, unit = boot_unit,
                   sensitivity_replicates = B_SENS,
                   sensitivity_intervals_not_estimated = SENS_NOT_ESTIMATED),
  qc = list(fail = qc$qc_id[qc$status == "FAIL"], warn = qc$qc_id[qc$status == "WARN"]))
json <- if (requireNamespace("jsonlite", quietly = TRUE))
  jsonlite::toJSON(results, auto_unbox = TRUE, digits = 10, na = "null", pretty = TRUE) else
  paste0("{\"analysis_id\":\"", ANALYSIS_ID, "\",\"note\":\"jsonlite unavailable\"}")
writeLines(as.character(json), opath("results.json"), useBytes = TRUE)

if (identical(TEST_HOOK, "escape")) {
  esc <- file.path(dirname(outdir), "escape.csv")
  utils::write.csv(data.frame(x = 1), esc, row.names = FALSE)
  ARTIFACTS <- c(ARTIFACTS, esc)
}
boundary <- tt_check_output_boundary(outdir, ARTIFACTS)
if (length(boundary)) {
  .tt_fail("MS_OUTPUT_BOUNDARY",
           sprintf("Artifact(s) resolved outside the output directory: %s.", paste(boundary, collapse = ", ")))
}
tt_qc_pass(ledger, "TT-28",
           sprintf("Not triggered: all %d artifacts resolve below the explicit output directory.",
                   length(ARTIFACTS)))

rel_path <- function(p) {
  p <- gsub("\\\\", "/", p)
  if (startsWith(p, paste0(outdir, "/"))) substring(p, nchar(outdir) + 2L) else p
}
man <- data.frame(
  path = vapply(ARTIFACTS, rel_path, character(1)),
  sha256 = vapply(ARTIFACTS, hash_file, character(1)),
  media_type = ifelse(grepl("[.]png$", ARTIFACTS), "image/png",
               ifelse(grepl("[.]pdf$", ARTIFACTS), "application/pdf",
               ifelse(grepl("[.]csv$", ARTIFACTS), "text/csv",
               ifelse(grepl("[.]json$", ARTIFACTS), "application/json",
               ifelse(grepl("[.]rds$", ARTIFACTS), "application/octet-stream", "text/markdown"))))),
  privacy_class = ifelse(grepl("analysis_bundle[.]rds$", ARTIFACTS), "private-row-level", "public"),
  model_spec_hash = MODEL_SPEC_HASH,
  stringsAsFactors = FALSE)
rownames(man) <- NULL
utils::write.csv(man, file.path(outdir, "manifest.csv"), row.names = FALSE, na = "")

qc <- tt_qc_table(ledger)
utils::write.csv(qc, file.path(outdir, "qc", "qc_results.csv"), row.names = FALSE, na = "")
writeLines(tt_qc_render_md(qc, ANALYSIS_ID), file.path(outdir, "qc", "qc_summary.md"), useBytes = TRUE)

if (tt_qc_blocked(ledger)) {
  .tt_fail(TT_QC_REGISTRY$typed_condition[match(qc$qc_id[qc$status == "FAIL"][1], TT_QC_REGISTRY$qc_id)],
           "See qc/qc_summary.md.")
}
msg("done -- %s", outdir)
ms_content_finish()
invisible(TRUE)
}

withCallingHandlers(
  tryCatch(main(), medstat_error = finish_with_failure,
           error = function(e) {
             message(sprintf("MS_INTERNAL: %s", conditionMessage(e)))
             quit(save = "no", status = 1L)
           }),
  medstat_warning = function(w) invokeRestart("muffleWarning"))
