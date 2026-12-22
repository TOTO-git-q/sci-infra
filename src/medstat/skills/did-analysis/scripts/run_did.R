#!/usr/bin/env Rscript
# run_did.R -- one-command workflow for difference-in-differences and
# event-study designs: two-way fixed-effects DiD with cluster-robust standard
# errors, an event study with a joint pre-trend test, the Callaway-Sant'Anna
# estimator for staggered adoption, placebo tests, a wild cluster bootstrap for
# few clusters, a parallel-trends figure, an effect table and drafted
# Methods/Results.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_did.R --data panel.csv --outcome rate --unit hospital --time year \
#     --treated policy_hospital --post post --event-study \
#     --labels "rate=Admission rate;year=Year" --outdir out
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
  source(file.path(here, "did_core.R"))
  source(file.path(here, "did_qc.R"))
  source(file.path(here, "did_report.R"))
}))

USAGE <- "
Difference-in-differences and event-study designs (medstat / did-analysis skill)

  Panel data: one row per unit and period (several rows per unit-period are allowed,
  e.g. patients nested in hospital-periods; the unit is the level treatment is assigned at).

Required
  --data PATH                 CSV or RDS
  --outcome NAME              outcome column (continuous, 0/1, or a count)
  --unit NAME                 unit identifier (the level at which treatment is assigned)
  --time NAME                 numeric period column (a year, a month number, ...)
  --outdir PATH               output directory

Treatment definition (give exactly one of these)
  --treated NAME --post NAME  treated-group 0/1 (constant within a unit) and post-period 0/1
                              (the same for every unit in a period, switching 0 -> 1 once)
  --treated NAME --treatment-time T   treated-group 0/1 and ONE common treatment period T
  --treatment-time NAME       per-unit first treated period (blank, NA or Inf = never treated);
                              different periods across units = STAGGERED adoption

Outcome
  --outcome-type auto|continuous|binary|count   (default auto: 0/1 -> binary, else continuous;
                              a count must be declared)
  --offset NAME               count only: exposure column, entered as log(exposure) offset
  --weights NAME              analytic weights (weighted least squares); no strata/PSU
  --cluster NAME              cluster variable containing whole units (default: the unit)

Dynamics, placebo, inference
  --event-study               event-study coefficients (reference period -1) and a joint
                              pre-trend test
  --max-lead N --max-lag N    event-study window (default: every available relative period);
                              two-way FE end points are binned, Callaway-Sant'Anna end points dropped
  --placebo-time T            fake treatment at period T, pre-treatment data only
  --placebo-outcome NAME      same model on an outcome the intervention should not affect
  --wild-bootstrap auto|on|off   wild cluster bootstrap P (default auto = when clusters < 20)
  --boot-reps N               bootstrap replications (default 999)

Output
  --labels PATH|'a=Label a;b=Label b'   reader-facing labels
  --digits N                  decimals for estimates (default 2)
  --prefix NAME               output file prefix (default did)
  --alpha A                   two-sided alpha (default 0.05)
  --seed N                    random seed (default 20250813)
  --spec FILE                 replayable YAML; command-line values win
  --force                     run despite a blocking QC rule (DD-01, DD-03, DD-06); recorded in the QC report
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "outcome", "unit", "time", "treated", "post", "treatment-time", "outcome-type",
                 "offset", "weights", "cluster", "event-study", "max-lead", "max-lag", "placebo-time",
                 "placebo-outcome", "wild-bootstrap", "boot-reps", "labels", "digits", "prefix", "alpha",
                 "seed", "spec", "force", "outdir", "help")

dd_read_spec <- function(path) {
  dd_require("yaml", "--spec")
  if (!file.exists(path)) .dd_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .dd_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  for (k in names(y)) {
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS || identical(flag, "spec")) {
      .dd_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
    }
    v <- y[[k]]
    if (is.null(v)) next
    if (is.logical(v)) { if (isTRUE(v)) args <- c(args, sprintf("--%s", flag)); next }
    v <- paste(as.character(unlist(v)), collapse = ",")
    if (nzchar(v)) args <- c(args, sprintf("--%s", flag), v)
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
  for (key in c("event-study","force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --boot-reps VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cluster VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --digits VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-study true|false  Explicit value; a bare switch means true.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --max-lag VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --max-lead VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --offset VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --placebo-outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --placebo-time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --post VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treated VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treatment-time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --wild-bootstrap VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(dd_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .dd_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(dd_parse_args(dd_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "outcome", "unit", "time", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .dd_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}
chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

alpha <- .dd_num(chr_opt("alpha", "0.05"))
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) .dd_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
seed <- .dd_num(chr_opt("seed", "20250813"))
if (!is.finite(seed)) .dd_stop("MS_INVALID_PARAMETER", "--seed must be a number.")
digits <- .dd_num(chr_opt("digits", "2"))
if (!is.finite(digits) || digits < 0 || digits > 6) .dd_stop("MS_INVALID_PARAMETER", "--digits must be between 0 and 6.")
prefix <- chr_opt("prefix", "did")
outdir <- opt[["outdir"]]
force <- flag_on("force")
event_study <- flag_on("event-study")
outcome_type <- chr_opt("outcome-type", "auto")
if (!outcome_type %in% c("auto", "continuous", "binary", "count")) {
  .dd_stop("MS_INVALID_PARAMETER", "--outcome-type must be auto, continuous, binary or count.")
}
wild_mode <- chr_opt("wild-bootstrap", "auto")
if (!wild_mode %in% c("auto", "on", "off")) .dd_stop("MS_INVALID_PARAMETER", "--wild-bootstrap must be auto, on or off.")
boot_reps <- .dd_num(chr_opt("boot-reps", "999"))
if (!is.finite(boot_reps) || boot_reps < 99 || boot_reps > 99999 || boot_reps != round(boot_reps)) {
  .dd_stop("MS_INVALID_PARAMETER", "--boot-reps must be an integer between 99 and 99999.")
}
int_opt <- function(k, lo) {
  if (is.null(opt[[k]])) return(NULL)
  v <- .dd_num(opt[[k]])
  if (!is.finite(v) || v != round(v) || v < lo) .dd_stop("MS_INVALID_PARAMETER", sprintf("--%s must be an integer of at least %d.", k, lo))
  as.integer(v)
}
max_lead <- int_opt("max-lead", 2L); max_lag <- int_opt("max-lag", 0L)
if (!event_study && (!is.null(max_lead) || !is.null(max_lag))) {
  .dd_stop("MS_INVALID_PARAMETER", "--max-lead and --max-lag apply only with --event-study.")
}
if (!is.null(opt[["offset"]]) && !identical(outcome_type, "count")) {
  .dd_stop("MS_INVALID_PARAMETER", "--offset applies only to --outcome-type count (a log-exposure offset of a Poisson model).")
}
placebo_time <- NULL
if (!is.null(opt[["placebo-time"]])) {
  placebo_time <- .dd_num(opt[["placebo-time"]])
  if (!is.finite(placebo_time)) .dd_stop("MS_INVALID_PARAMETER", "--placebo-time must be a period value from the time column.")
}

# packages: refuse before any scientific artifact exists
dd_require("sandwich", "cluster-robust standard errors")
dd_require("ggplot2", "the figures")

dat <- dd_read_data(opt[["data"]])

# treatment definition
tt_arg <- opt[["treatment-time"]]
tt_is_col <- !is.null(tt_arg) && tt_arg %in% names(dat)
tt_value <- if (!is.null(tt_arg) && !tt_is_col) .dd_num(tt_arg) else NULL
if (!is.null(tt_arg) && !tt_is_col && !is.finite(tt_value)) {
  .dd_stop("MS_MISSING_COLUMNS", sprintf("--treatment-time '%s' is neither a column of the data nor a number.", tt_arg))
}
if (!is.null(opt[["post"]]) && !is.null(tt_arg)) {
  .dd_stop("MS_INVALID_PARAMETER", "give either --post or --treatment-time, not both.")
}
if (tt_is_col && !is.null(opt[["treated"]])) {
  .dd_stop("MS_INVALID_PARAMETER", "--treatment-time as a column already defines who is treated; drop --treated.")
}
if (is.null(tt_arg) && (is.null(opt[["treated"]]) || is.null(opt[["post"]]))) {
  cat(USAGE)
  .dd_stop("MS_INVALID_PARAMETER", paste0("the treatment definition is incomplete: give --treated with --post, ",
                                           "or --treated with a common --treatment-time period, or --treatment-time as a per-unit column."))
}
if (!is.null(tt_value) && is.null(opt[["treated"]])) {
  .dd_stop("MS_INVALID_PARAMETER", "a numeric --treatment-time (one common period) needs --treated to say who is treated.")
}
spec <- list(outcome = opt[["outcome"]], unit = opt[["unit"]], time = opt[["time"]], treated = opt[["treated"]],
             post = opt[["post"]], tt_col = if (tt_is_col) tt_arg else NULL, tt_value = tt_value,
             outcome_type = outcome_type, offset = opt[["offset"]], weights = opt[["weights"]],
             cluster = opt[["cluster"]], placebo_outcome = opt[["placebo-outcome"]])

ms_run_start(outdir, prefix, module = "did-analysis")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"did-analysis",outdir,prefix)
labels <- dd_read_labels(chr_opt("labels", ""))
prep <- dd_prepare(dat, spec)
f <- prep$facts
if (event_study && f$n_periods < 3) .dd_stop("MS_INVALID_PARAMETER", "an event study needs at least 3 periods.")

# the Callaway-Sant'Anna route
did_ok <- dd_pkg_ok("did")
cs_possible <- isTRUE(f$staggered) && did_ok && !identical(f$outcome_type, "count")

missing_labels <- character(0)
for (v in unique(c(spec$outcome, spec$time, spec$placebo_outcome))) if (!v %in% names(labels)) missing_labels <- c(missing_labels, v)

res <- list(facts = f, outcome = spec$outcome, outcome_type = f$outcome_type, unit_var = spec$unit, time_var = spec$time,
            cluster_var = spec$cluster, offset_var = spec$offset, weights_var = spec$weights,
            placebo_outcome_var = spec$placebo_outcome, placebo_time = placebo_time,
            alpha = alpha, seed = seed, force = force, with_event = event_study, labels = labels,
            missing_labels = missing_labels, can_cs = cs_possible,
            did_version = if (did_ok) as.character(utils::packageVersion("did")) else NA_character_,
            y_all = prep$data$dd_y)

# ------------------------------------------------------------ pre-fit QC ----

dir.create(file.path(outdir, "qc"), recursive = TRUE, showWarnings = FALSE)
pp <- function(dir, suffix) file.path(dir, sprintf("%s_%s", prefix, suffix))
w_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "NA")
w_txt <- function(x, path) writeLines(enc2utf8(x), path, useBytes = TRUE)
qc_dir <- file.path(outdir, "qc")
qc_pre <- dd_run_qc(res, stage = "pre")
if (dd_qc_blocking(qc_pre)) {
  w_csv(qc_pre, pp(qc_dir, "qc.csv"))
  w_txt(dd_qc_markdown(qc_pre), pp(qc_dir, "qc.md"))
  b <- qc_pre[qc_pre$triggered & qc_pre$blocking, , drop = FALSE]
  code <- if (identical(b$code[1], "DD-03") && !did_ok && !identical(f$outcome_type, "count")) "MS_MISSING_PACKAGE" else "MS_QC_BLOCKED"
  .dd_stop(code, sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}

# -------------------------------------------------------------- estimation ---

cfg <- list(alpha = alpha, seed = seed, wild = wild_mode, boot_reps = as.integer(boot_reps), use_cs = cs_possible,
            event_study = event_study, max_lead = max_lead, max_lag = max_lag, placebo_time = placebo_time,
            placebo_outcome = spec$placebo_outcome,
            placebo_outcome_label = if (is.null(spec$placebo_outcome)) NULL else dd_label(labels, spec$placebo_outcome))
est <- dd_estimate(prep, cfg)
res <- utils::modifyList(res, est[setdiff(names(est), c("facts", "outcome_type"))])
res$use_cs <- cs_possible
res$digits <- digits
qc <- dd_run_qc(res, stage = "all")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(outdir, "tables"); fig_dir <- file.path(outdir, "figures")
drf_dir <- file.path(outdir, "draft"); prov_dir <- file.path(outdir, "provenance")
for (dd in c(tab_dir, fig_dir, drf_dir, qc_dir, prov_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
w_md_table <- function(tab, path, title = NULL, footnote = NULL) {
  render_md_table(tab$disp, title = title, footnote = footnote, path = path)
}

# ---------------------------------------------------------------- tables -----

main <- dd_table_main(res, digits)
w_csv(main$csv, pp(tab_dir, "did_main.csv"))
w_md_table(main, pp(tab_dir, "did_main.md"),
           title = sprintf("Table. Difference-in-differences estimates for %s", dd_label(labels, spec$outcome)),
           footnote = dd_main_footnote(res))
evt <- dd_table_event(res, digits)
if (!is.null(evt)) {
  w_csv(evt$csv, pp(tab_dir, "event_study.csv"))
  w_md_table(evt, pp(tab_dir, "event_study.md"),
             title = sprintf("Table. Event-study estimates for %s by period relative to treatment", dd_label(labels, spec$outcome)),
             footnote = dd_event_footnote(res))
}
plc <- dd_table_placebo(res, digits)
if (!is.null(plc)) {
  w_csv(plc$csv, pp(tab_dir, "placebo.csv"))
  w_md_table(plc, pp(tab_dir, "placebo.md"), title = "Table. Placebo difference-in-differences estimates",
             footnote = "A placebo estimate distinguishable from zero points to a violated identifying assumption (DD-10).")
}
gm <- res$group_means
gm_out <- gm; gm_out$measure <- attr(gm, "measure")
w_csv(gm_out, pp(tab_dir, "group_means.csv"))
et <- dd_effect_table(res)
ms_flow_effects(et, f$n_input, "person-period rows")
w_csv(et, pp(tab_dir, "effect_table.csv"))

# --------------------------------------------------------------- figures -----

figs <- character(0)
fig_tr <- pp(fig_dir, "parallel_trends.png")
invisible(tryCatch(dd_fig_trends(res, fig_tr), error = function(e) {
  warning(sprintf("MS_FIGURE_FAILED: the group-trend figure could not be drawn (%s).", conditionMessage(e)), call. = FALSE); NULL }))
if (file.exists(fig_tr)) figs <- c(figs, "parallel_trends")
if (event_study) {
  fig_ev <- pp(fig_dir, "event_study.png")
  invisible(tryCatch(dd_fig_event(res, fig_ev), error = function(e) {
    warning(sprintf("MS_FIGURE_FAILED: the event-study figure could not be drawn (%s).", conditionMessage(e)), call. = FALSE); NULL }))
  if (file.exists(fig_ev)) figs <- c(figs, "event_study")
}

# ---------------------------------------------------------------- drafts -----

w_txt(dd_draft_methods(res, digits), pp(drf_dir, "methods.md"))
w_txt(dd_draft_results(res, digits), pp(drf_dir, "results.md"))

# ------------------------------------------------------------------- QC ------

w_csv(qc, pp(qc_dir, "qc.csv"))
w_txt(dd_qc_markdown(qc), pp(qc_dir, "qc.md"))
prim <- res$main_rows[[1]]
bp <- Filter(function(r) !is.null(r$boot) && isTRUE(r$boot$ok), res$main_rows)
diag <- data.frame(
  item = c("outcome_type", "design_mode", "primary_estimator", "staggered_adoption", "cohorts", "did_package",
           "n_input", "n_complete", "n_units", "n_treated_units", "n_comparison_units", "n_periods", "n_clusters",
           "weighted", "wild_bootstrap", "wild_bootstrap_reps", "pretrend_test", "alpha", "seed"),
  value = c(f$outcome_type, f$mode, prim$estimator, f$staggered, paste(format(f$cohort_periods), collapse = ","),
            if (did_ok) res$did_version else "MS_MISSING_PACKAGE: did is not installed",
            f$n_input, f$n_complete, f$n_units, f$n_treated_units, f$n_comparison_units, f$n_periods, f$n_clusters,
            f$weighted, if (length(bp)) bp[[1]]$boot$method else if (isTRUE(res$wild)) "requested, not available for this route" else "not run",
            if (length(bp)) bp[[1]]$boot$B else NA,
            if (is.null(res$pretrend)) "not run" else if (isTRUE(res$pretrend$ok)) sprintf("%s %.3f, P = %.4f", res$pretrend$stat_name, res$pretrend$stat, res$pretrend$p_value) else (res$pretrend$note %||% "not available"),
            alpha, seed),
  stringsAsFactors = FALSE)
w_csv(diag, pp(qc_dir, "diagnostics.csv"))

# ------------------------------------------------------------ provenance -----

prov <- list(
  module = "did-analysis", design_mode = f$mode, outcome_type = f$outcome_type, primary_estimator = prim$estimator,
  staggered = f$staggered, cohorts = f$cohort_periods, n_input = f$n_input, n_complete = f$n_complete,
  n_units = f$n_units, n_treated_units = f$n_treated_units, n_periods = f$n_periods, n_clusters = f$n_clusters,
  alpha = alpha, seed = seed, wild_bootstrap = isTRUE(res$wild),
  estimates = lapply(res$main_rows, function(r) list(id = r$id, estimate = r$estimate, ci_low = r$ci_low, ci_high = r$ci_high, p_value = r$p_value)),
  pretrend = if (!is.null(res$pretrend) && isTRUE(res$pretrend$ok)) list(estimator = res$pretrend$estimator, statistic = res$pretrend$stat, p_value = res$pretrend$p_value) else NULL,
  qc = qc[, c("code", "status", "triggered", "blocking")], figures = figs,
  input_file = opt[["data"]], r_version = as.character(getRversion()),
  executed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(prov, auto_unbox = TRUE, digits = NA, null = "null", na = "null", pretty = TRUE),
             pp(prov_dir, "results.json"))
}
resolved <- opt[setdiff(names(opt), "spec")]
resolved <- resolved[order(names(resolved))]
names(resolved) <- gsub("-", "_", names(resolved))
if (requireNamespace("yaml", quietly = TRUE)) {
  yaml::write_yaml(lapply(resolved, as.character), pp(prov_dir, "resolved_spec.yml"))
} else {
  writeLines(c("# resolved options (replayable with --spec)",
               vapply(names(resolved), function(k) sprintf("%s: \"%s\"", k, resolved[[k]]), character(1))),
             pp(prov_dir, "resolved_spec.yml"))
}
writeLines(utils::capture.output(utils::sessionInfo()), pp(prov_dir, "session_info.txt"))

n_warn <- sum(qc$triggered)
cat(sprintf("did-analysis: %s route complete (%s). %d table file(s), %d figure(s), %d QC flag(s).\n",
            if (isTRUE(res$use_cs)) "staggered (Callaway-Sant'Anna primary)" else "two-way fixed-effects", prim$estimator,
            length(list.files(tab_dir)), length(figs), n_warn))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
