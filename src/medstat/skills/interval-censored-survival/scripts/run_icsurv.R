#!/usr/bin/env Rscript
# run_icsurv.R -- one-command workflow for interval-censored and left-truncated
# time-to-event data: the Turnbull non-parametric estimate with a generalised
# log-rank group test, the semi-parametric proportional hazards model
# (icenReg), parametric Weibull / lognormal / loglogistic models, the
# midpoint-imputation sensitivity comparison, and the delayed-entry (left
# truncation) Cox / Kaplan-Meier route, each with Model 1/2/3 progression, a
# forest plot, an effect table and drafted Methods/Results.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_icsurv.R --data screen.csv --left L --right R --exposure arm \
#     --covars age,sex --labels "arm=Arm;age=Age (years);sex=Sex" --time-unit months --outdir out
#
#   Rscript run_icsurv.R --data cohort.csv --time exit_age --event died --entry-time entry_age \
#     --exposure smoker --covars sex --time-unit years --outdir out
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
  source(file.path(shared, "var_typing.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(here, "icsurv_core.R"))
  source(file.path(here, "icsurv_qc.R"))
  source(file.path(here, "icsurv_report.R"))
}))

USAGE <- "
Interval-censored and left-truncated survival (medstat / interval-censored-survival skill)

  interval  -- the event is known only to lie between two visits: Turnbull NPMLE with a
               generalised log-rank test, semi-parametric PH (icenReg), Weibull PH and
               lognormal / loglogistic AFT (survreg), midpoint-imputation sensitivity
  entry     -- delayed entry (left truncation, age as the time scale): Kaplan-Meier and Cox
               with the risk set built after entry

Required
  --data PATH                 CSV or RDS, one row per participant
  --exposure NAME             exposure of interest (continuous, binary or categorical)
  --outdir PATH               output directory
  and ONE of the two timing layouts
    interval layout:  --left NAME --right NAME
        the event time lies in (L, R]. Right-censored: R empty or Inf. Left-censored: L = 0.
        Exactly observed: L = R. A missing L is a missing-data row, not a left-censored one.
    delayed-entry layout:  --time NAME --event NAME --entry-time NAME
        exit time, event indicator (0/1) and the time at which the participant entered the
        risk set (for age as the time scale give attained ages). Interval-censored data with
        delayed entry is not implemented.

Covariate tiers (comma-separated column lists; the exposure is always included)
  Model 1 is always the unadjusted exposure.
  --model2 a,b                optional partially adjusted tier; must be a subset of --covars
  --covars a,b                fully adjusted tier (Model 3, or Model 2 when --model2 is absent);
                              drives the forest plot and the events-per-parameter rule
  --categorical a,b           treat these numeric columns as unordered categories
  --predictor-ref 'v=level;w=level'   reference level of a categorical predictor

Engines and inference
  --engine auto|sp|param      auto (default) runs the semi-parametric model when icenReg is
                              installed and records a typed note when it is not; sp requires
                              icenReg and refuses with MS_MISSING_PACKAGE without it; param
                              skips the semi-parametric model. Interval layout only.
  --n-boot B                  bootstrap resamples for the semi-parametric standard errors and
                              the NPMLE survival intervals (default 200, minimum 20)
  --n-perm P                  permutations for the group test (default 2000)
  --times a,b,c               times at which survival is reported (default: quartiles of the
                              observed finite follow-up)
  --time-unit TEXT            unit of time for axis labels and prose (default 'time units')

Output
  --labels PATH|'a=Label a;b=Label b'   reader-facing labels
  --digits N                  decimals for ratios (default 2)
  --prefix NAME               output file prefix (default icsurv)
  --alpha A                   two-sided alpha (default 0.05)
  --seed N                    random seed (default 20250813)
  --spec FILE                 replayable YAML; command-line values win
  --force                     run despite IC-05 (no genuine interval or delayed-entry
                              information); recorded in the QC report. IC-01 cannot be forced.
  --help                      this message

Complex survey designs (--weights, --svy-strata, --svy-psu) are not implemented and are
refused with MS_NOT_IMPLEMENTED.
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "outdir", "exposure", "left", "right", "time", "event", "entry-time", "covars",
                 "model2", "categorical", "predictor-ref", "engine", "n-boot", "n-perm", "times",
                 "time-unit", "labels", "digits", "prefix", "alpha", "seed", "spec", "force", "help",
                 "weights", "svy-strata", "svy-psu", "nest")

ic_read_spec <- function(path) {
  ic_require("yaml", "--spec")
  if (!file.exists(path)) .ic_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .ic_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  for (k in names(y)) {
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS || identical(flag, "spec")) {
      .ic_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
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
  for (key in c("force")) {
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --categorical VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --digits VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --entry-time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --left VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-boot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-perm VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --predictor-ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --right VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --times VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(ic_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .ic_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(ic_parse_args(ic_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "exposure", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .ic_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}
chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

# survey designs: refused by name, before anything else is read
if (!is.null(opt[["weights"]]) || !is.null(opt[["svy-strata"]]) || !is.null(opt[["svy-psu"]]) || !is.null(opt[["nest"]])) {
  .ic_stop("MS_NOT_IMPLEMENTED", paste0(
    "interval-censored and left-truncated models under a complex survey design are not implemented. ",
    "Neither icenReg nor survreg takes survey weights with design-based variance for an interval-censored likelihood. ",
    "Drop --weights, --svy-strata and --svy-psu and state in the manuscript that the design was ignored, ",
    "or analyse the right-censored version with the survival-nonph module."))
}

alpha <- .ic_num(chr_opt("alpha", "0.05"))
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) .ic_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
seed <- .ic_num(chr_opt("seed", "20250813"))
if (!is.finite(seed)) .ic_stop("MS_INVALID_PARAMETER", "--seed must be a number.")
digits <- .ic_num(chr_opt("digits", "2"))
if (!is.finite(digits) || digits < 0 || digits > 6) .ic_stop("MS_INVALID_PARAMETER", "--digits must be between 0 and 6.")
n_boot <- .ic_num(chr_opt("n-boot", "200"))
if (!is.finite(n_boot) || n_boot < 20 || n_boot != round(n_boot)) .ic_stop("MS_INVALID_PARAMETER", "--n-boot must be a whole number of at least 20.")
n_perm <- .ic_num(chr_opt("n-perm", "2000"))
if (!is.finite(n_perm) || n_perm < 100 || n_perm != round(n_perm)) .ic_stop("MS_INVALID_PARAMETER", "--n-perm must be a whole number of at least 100.")
prefix <- chr_opt("prefix", "icsurv")
outdir <- opt[["outdir"]]
force <- flag_on("force")
time_unit <- chr_opt("time-unit", "time units")
engine_opt <- chr_opt("engine", "auto")
if (!engine_opt %in% c("auto", "sp", "param")) .ic_stop("MS_INVALID_PARAMETER", "--engine must be auto, sp or param.")

# timing layout
has_int <- !is.null(opt[["left"]]) || !is.null(opt[["right"]])
has_ent <- !is.null(opt[["time"]]) || !is.null(opt[["event"]]) || !is.null(opt[["entry-time"]])
if (has_int && has_ent) {
  if (!is.null(opt[["entry-time"]]) && !is.null(opt[["left"]])) {
    .ic_stop("MS_NOT_IMPLEMENTED", paste0("interval-censored data with delayed entry (left truncation) is not implemented: ",
                                          "the Turnbull estimator and icenReg models here do not take an entry time. ",
                                          "Analyse the interval-censored data without --entry-time, or the delayed-entry data as right-censored times."))
  }
  .ic_stop("MS_INVALID_PARAMETER", "give either --left/--right (interval layout) or --time/--event/--entry-time (delayed-entry layout), not both.")
}
if (!has_int && !has_ent) {
  cat(USAGE)
  .ic_stop("MS_INVALID_PARAMETER", "no timing columns given: use --left and --right, or --time, --event and --entry-time.")
}
mode <- if (has_int) "interval" else "entry"
if (mode == "interval" && (is.null(opt[["left"]]) || is.null(opt[["right"]]))) {
  .ic_stop("MS_INVALID_PARAMETER", "the interval layout needs both --left and --right.")
}
if (mode == "entry" && (is.null(opt[["time"]]) || is.null(opt[["event"]]))) {
  .ic_stop("MS_INVALID_PARAMETER", "the delayed-entry layout needs --time and --event (and --entry-time for the left truncation).")
}
if (mode == "entry" && engine_opt != "auto") {
  .ic_stop("MS_INVALID_PARAMETER", "--engine applies to the interval layout only.")
}

# tiers: Model 1 = exposure only; --model2 subset of --covars
model2 <- if (!is.null(opt[["model2"]])) ic_csv_list(opt[["model2"]]) else NULL
covars <- if (!is.null(opt[["covars"]])) ic_csv_list(opt[["covars"]]) else NULL
tier_covs <- list(model1 = character(0))
if (!is.null(model2) && is.null(covars)) .ic_stop("MS_INVALID_PARAMETER", "--model2 requires --covars (the fully adjusted tier).")
if (!is.null(model2)) tier_covs$model2 <- model2
if (!is.null(covars)) tier_covs[[if (!is.null(model2)) "model3" else "model2"]] <- covars
tier_names <- names(tier_covs)
for (i in seq_along(tier_names)[-1]) {
  if (!all(tier_covs[[i - 1]] %in% tier_covs[[i]])) {
    .ic_stop("MS_INVALID_PARAMETER", sprintf(
      "the covariate tiers must be nested: every covariate of %s must also appear in %s (missing: %s).",
      tier_names[i - 1], tier_names[i], paste(setdiff(tier_covs[[i - 1]], tier_covs[[i]]), collapse = ", ")))
  }
}
if (any(vapply(tier_covs, function(v) opt[["exposure"]] %in% v, logical(1)))) {
  .ic_stop("MS_INVALID_PARAMETER", "the exposure must not be repeated in a covariate list.")
}
covars_all <- unique(unlist(tier_covs))
primary <- tier_names[length(tier_names)]

# packages: refuse before any scientific artifact exists
ic_require("survival", "interval-censored and delayed-entry survival models")
ic_require("ggplot2", "the figures")
if (mode == "interval" && engine_opt == "sp") ic_require("icenReg", "the semi-parametric proportional hazards model (--engine sp)")
sp_on <- mode == "interval" && engine_opt != "param" && ic_pkg_ok("icenReg")
engine_notes <- character(0)
if (mode == "interval" && engine_opt == "auto" && !sp_on) {
  engine_notes <- c(engine_notes, "MS_MISSING_PACKAGE: the icenReg package is not installed; the semi-parametric proportional hazards model was skipped and the Weibull model is the primary hazard ratio.")
}
if (mode == "interval" && engine_opt == "param") {
  engine_notes <- c(engine_notes, "The semi-parametric model was not requested (--engine param); the Weibull model is the primary hazard ratio.")
}

ms_run_start(outdir, prefix, module = "interval-censored-survival")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"interval-censored-survival",outdir,prefix)
labels <- ic_read_labels(chr_opt("labels", ""))
dat <- ic_read_data(opt[["data"]])

spec <- list(mode = mode, left = opt[["left"]], right = opt[["right"]], time = opt[["time"]], event = opt[["event"]],
             entry = opt[["entry-time"]], exposure = opt[["exposure"]], covars = covars_all,
             categorical = ic_csv_list(chr_opt("categorical", "")),
             predictor_ref = ic_parse_kv(chr_opt("predictor-ref", ""), "--predictor-ref"))
prep <- ic_prepare(dat, spec)
if (prep$n_complete < 20) {
  .ic_stop("MS_EMPTY_DATA", sprintf("only %d participants have complete data on the timing columns, exposure and covariates.", prep$n_complete))
}
d <- prep$data[prep$cc, , drop = FALSE]
vm <- prep$varmap
ids_of <- function(vars) vm$id[match(c(spec$exposure, vars), vm$var)]
n_input <- prep$n_input; n_complete <- prep$n_complete
exp_row <- match(spec$exposure, vm$var)
exp_type <- vm$type[exp_row]; exp_id <- vm$id[exp_row]

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(outdir, "tables"); fig_dir <- file.path(outdir, "figures")
drf_dir <- file.path(outdir, "draft"); qc_dir <- file.path(outdir, "qc"); prov_dir <- file.path(outdir, "provenance")
for (dd in c(tab_dir, fig_dir, drf_dir, qc_dir, prov_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
pp <- function(dir, suffix) file.path(dir, sprintf("%s_%s", prefix, suffix))
w_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "NA")
w_txt <- function(x, path) writeLines(enc2utf8(x), path, useBytes = TRUE)
w_md_table <- function(tab, path, title = NULL, footnote = NULL) render_md_table(tab$disp, title = title, footnote = footnote, path = path)

missing_labels <- character(0)
for (v in c(spec$exposure, covars_all)) if (!v %in% names(labels)) missing_labels <- c(missing_labels, v)

raw <- if (mode == "interval") list(L = d$ic_L, R = d$ic_R) else list(time = d$ic_time, event = d$ic_event, entry = d$ic_entry)
res <- list(mode = mode, exposure = spec$exposure, varmap = vm, n_input = n_input, n_complete = n_complete,
            alpha = alpha, seed = seed, n_boot = n_boot, n_perm = n_perm, force = force, labels = labels,
            missing_labels = missing_labels, primary = primary, time_unit = time_unit, raw = raw,
            engine_notes = engine_notes, sp_ran = FALSE)

# ------------------------------------------------------------ pre-fit QC ----

qc_pre <- ic_run_qc(res, stage = "pre")
if (ic_qc_blocking(qc_pre)) {
  w_csv(qc_pre, pp(qc_dir, "qc.csv"))
  w_txt(ic_qc_markdown(qc_pre), pp(qc_dir, "qc.md"))
  b <- qc_pre[qc_pre$triggered & qc_pre$blocking, , drop = FALSE]
  .ic_stop("MS_QC_BLOCKED", sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}

# -------------------------------------------------------------- estimation ---

res$tiers <- list()
group <- NULL
if (identical(exp_type, "factor") && nlevels(droplevels(d[[exp_id]])) >= 2 && nlevels(droplevels(d[[exp_id]])) <= 8) {
  group <- droplevels(d[[exp_id]])
  # reader-facing group names: "Treatment arm: 1" (never a bare code)
  levels(group) <- sprintf("%s: %s", ic_label(labels, spec$exposure), levels(group))
}
if (mode == "interval") {
  ct <- table(factor(ic_row_type(d$ic_L, d$ic_R), levels = c("interval", "left", "right", "exact")))
  res$row_counts <- stats::setNames(as.integer(ct), names(ct))
  res$n_events <- sum(is.finite(d$ic_R))
  aic_rows <- list()
  for (tn in tier_names) {
    ids <- ids_of(tier_covs[[tn]])
    tr <- list(vars = c(spec$exposure, tier_covs[[tn]]), ids = ids, tidy = list(),
               hash = ic_hash(list(vars = c(spec$exposure, tier_covs[[tn]]), n = n_complete)))
    for (ds in names(IC_DISTS)) {
      rec <- ic_fit_survreg(ids, d, ds)
      if (!rec$ok) {
        if (identical(ds, "weibull")) .ic_stop("MS_MODEL_FAILED", sprintf("the Weibull model failed in %s: %s.", sub("^model", "Model ", tn), rec$note))
        engine_notes <- c(engine_notes, sprintf("MS_MODEL_FAILED: the %s model failed in %s (%s).", IC_DIST_PROSE[[ds]], sub("^model", "Model ", tn), rec$note))
        next
      }
      aic_rows[[length(aic_rows) + 1]] <- data.frame(tier = tn, dist = ds, aic = rec$aic, loglik = rec$loglik, npar = rec$npar,
                                                     scale = rec$scale, stringsAsFactors = FALSE)
      if (ds == "weibull") {
        tr$tidy$weibull_ph <- ic_tidy_weibull_ph(rec, vm, alpha, tn)
        tr$tidy$weibull_aft <- ic_tidy_survreg_tr(rec, vm, alpha, tn, "weibull_aft")
        tr$weibull <- rec
      } else {
        tr$tidy[[ds]] <- ic_tidy_survreg_tr(rec, vm, alpha, tn, ds)
      }
    }
    if (sp_on) {
      sp <- ic_fit_sp(ids, d, n_boot, seed)
      if (sp$ok) {
        tr$tidy$sp <- ic_tidy_beta(sp$beta, sp$V, vm, alpha, tn, "sp", "HR")
        res$sp_ran <- TRUE
      } else {
        engine_notes <- c(engine_notes, sprintf("MS_MODEL_FAILED: the semi-parametric model failed in %s (%s).", sub("^model", "Model ", tn), sp$note))
      }
    }
    mp <- ic_fit_midpoint_cox(ids, d)
    if (mp$ok) tr$tidy$midpoint <- ic_tidy_beta(mp$beta, mp$V, vm, alpha, tn, "midpoint", "HR")
    else engine_notes <- c(engine_notes, sprintf("MS_MODEL_FAILED: the midpoint Cox model failed in %s (%s).", sub("^model", "Model ", tn), mp$note))
    res$tiers[[tn]] <- tr
  }
  res$aic <- do.call(rbind, aic_rows)
  res$engine_notes <- engine_notes
  ms_content_fitted_levels(res$tiers[[primary]]$weibull$fit,vm)
  res$npar_primary <- length(setdiff(names(stats::coef(res$tiers[[primary]]$weibull$fit)), "(Intercept)"))
  # non-parametric survival
  tt <- if (!is.null(opt[["times"]])) .ic_num(ic_csv_list(opt[["times"]])) else ic_default_times_ic(d$ic_R, ic_turnbull(d$ic_L, d$ic_R))
  if (any(!is.finite(tt)) || any(tt <= 0) || !length(tt)) .ic_stop("MS_INVALID_PARAMETER", "--times must be positive numbers.")
  tt <- sort(unique(tt))
  res$times <- tt
  npm <- ic_npmle_groups(d, group, tt, n_boot = n_boot, alpha = alpha, seed = seed)
  npm$report_time <- tt[ceiling(length(tt) / 2)]
  npm$note <- if (is.null(group) && !identical(exp_type, "factor")) "The exposure is continuous, so one pooled Turnbull curve is shown; the hazard ratio models carry the exposure effect." else NULL
  res$npmle <- npm
  res$crosscheck <- ic_crosscheck_survfit(d$ic_L, d$ic_R, ic_turnbull(d$ic_L, d$ic_R))
  res$group_test <- if (!is.null(group)) ic_group_test(d, group, n_perm = n_perm, seed = seed) else NULL
  # midpoint comparison: exposure rows of every tier against the interval-censored engine
  ic_eng <- if (res$sp_ran) "sp" else "weibull_ph"
  mrows <- list()
  for (tn in tier_names) {
    a <- res$tiers[[tn]]$tidy[[ic_eng]]; b <- res$tiers[[tn]]$tidy$midpoint
    if (is.null(a) || is.null(b)) next
    a <- a[a$var == spec$exposure, , drop = FALSE]; b <- b[b$var == spec$exposure, , drop = FALSE]
    for (i in seq_len(nrow(a))) {
      j <- match(paste(a$var[i], a$level[i]), paste(b$var, b$level))
      if (is.na(j)) next
      mrows[[length(mrows) + 1]] <- data.frame(
        tier = tn, label = ic_row_label(vm, a$var[i], a$level[i], labels), engine = ic_eng,
        engine_short = IC_ENGINE_SHORT[[ic_eng]], engine_label = IC_ENGINE_LABEL[[ic_eng]],
        ic_ratio = a$ratio[i], ic_low = a$ci_low[i], ic_high = a$ci_high[i], ic_se = a$se[i],
        mid_ratio = b$ratio[j], mid_low = b$ci_low[j], mid_high = b$ci_high[j], mid_se = b$se[j],
        stringsAsFactors = FALSE)
    }
  }
  res$midpoint_cmp <- if (length(mrows)) do.call(rbind, mrows) else NULL
} else {
  res$n_events <- sum(d$ic_event == 1)
  res$n_delayed <- sum(d$ic_entry > 0)
  res$time_scale_text <- "the scale of the supplied entry and exit columns (for example attained age)"
  for (tn in tier_names) {
    ids <- ids_of(tier_covs[[tn]])
    tr <- list(vars = c(spec$exposure, tier_covs[[tn]]), ids = ids, tidy = list(),
               hash = ic_hash(list(vars = c(spec$exposure, tier_covs[[tn]]), n = n_complete)))
    ce <- ic_fit_cox_entry(ids, d, use_entry = TRUE)
    if (!ce$ok) .ic_stop("MS_MODEL_FAILED", sprintf("the Cox model with delayed entry failed in %s: %s.", sub("^model", "Model ", tn), ce$note))
    tr$tidy$cox_entry <- ic_tidy_beta(ce$beta, ce$V, vm, alpha, tn, "cox_entry", "HR")
    cn <- ic_fit_cox_entry(ids, d, use_entry = FALSE)
    if (cn$ok) tr$tidy$cox_naive <- ic_tidy_beta(cn$beta, cn$V, vm, alpha, tn, "cox_naive", "HR")
    else engine_notes <- c(engine_notes, sprintf("MS_MODEL_FAILED: the entry-ignored Cox model failed in %s (%s).", sub("^model", "Model ", tn), cn$note))
    if (identical(tn, primary)) res$npar_primary <- length(ce$beta)
    res$tiers[[tn]] <- tr
  }
  res$engine_notes <- engine_notes
  evt <- d$ic_time[d$ic_event == 1]
  tt <- if (!is.null(opt[["times"]])) .ic_num(ic_csv_list(opt[["times"]])) else ic_default_times(evt)
  if (any(!is.finite(tt)) || any(tt <= 0) || !length(tt)) .ic_stop("MS_INVALID_PARAMETER", "--times must be positive numbers.")
  tt <- sort(unique(tt)); res$times <- tt
  km <- ic_km_entry(d, group, tt, alpha)
  km$report_time <- tt[ceiling(length(tt) / 2)]
  res$km <- km
  # number at risk after entry on a regular grid of times (also drawn under the curves)
  res$entry_min <- min(d$ic_entry)
  x1 <- max(d$ic_time)
  grid <- pretty(c(res$entry_min, x1), n = 6); grid <- grid[grid > 0 & grid >= res$entry_min & grid <= x1]
  rl <- list()
  for (g in km$levels) {
    idx <- if (is.null(group)) seq_len(nrow(d)) else which(group == g)
    rl[[g]] <- data.frame(group = g, time = grid, n_risk = vapply(grid, function(t) ic_risk_set(d$ic_entry[idx], d$ic_time[idx], t), numeric(1)),
                          stringsAsFactors = FALSE)
  }
  res$risk_table <- do.call(rbind, rl)
  t1 <- min(evt)
  res$risk_first <- list(time = t1, n_risk = ic_risk_set(d$ic_entry, d$ic_time, t1))
  # score (log-rank) test of the exposure with delayed entry
  g1 <- ic_fit_cox_entry(ids_of(character(0)), d, TRUE)
  if (g1$ok) {
    sc <- summary(g1$fit)$sctest
    res$group_test <- list(method = "the score (log-rank) test from a Cox model with delayed entry", link = "coxph score test",
                           statistic = unname(sc["test"]), df = as.integer(unname(sc["df"])), p_value = unname(sc["pvalue"]),
                           p_asymptotic = unname(sc["pvalue"]), n_perm = NA_integer_, n = n_complete,
                           groups = if (is.null(group)) NA_integer_ else nlevels(group), notes = character(0))
  }
}
res$tidy_all <- ic_tidy_all(res)
res$digits <- digits

# ------------------------------------------------------------------ QC ------

qc <- ic_run_qc(res, stage = "all")

# ---------------------------------------------------------------- tables -----

sv <- ic_table_survival(res)
w_csv(sv$csv, pp(tab_dir, "survival_at_times.csv"))
w_md_table(sv, pp(tab_dir, "survival_at_times.md"),
           title = if (mode == "interval") "Table. Survival at fixed times, Turnbull non-parametric estimate"
                   else "Table. Survival at fixed times, Kaplan-Meier estimate with delayed entry",
           footnote = ic_survival_footnote(res))
hr <- ic_table_hr(res, digits)
w_csv(hr$csv, pp(tab_dir, "hr_main.csv"))
w_md_table(hr, pp(tab_dir, "hr_main.md"), title = "Table. Hazard ratios by covariate tier and engine", footnote = ic_hr_footnote(res))
if (mode == "interval") {
  aft <- ic_table_aft(res, digits)
  if (!is.null(aft)) {
    w_csv(aft$csv, pp(tab_dir, "aft.csv"))
    w_md_table(aft, pp(tab_dir, "aft.md"), title = "Table. Accelerated failure time models: time ratios", footnote = ic_aft_footnote(res))
  }
  at <- ic_table_aic(res)
  w_csv(at$csv, pp(tab_dir, "aic.csv"))
  w_md_table(at, pp(tab_dir, "aic.md"), title = "Table. Parametric families compared by Akaike's information criterion",
             footnote = c("Lower AIC is better; Delta AIC is the difference from the best-fitting family within the same model tier.",
                          "The AIC compares families on the same interval-censored data; it does not assess absolute fit."))
  mc <- ic_table_midpoint(res, digits)
  if (!is.null(mc)) {
    w_csv(mc$csv, pp(tab_dir, "midpoint_comparison.csv"))
    w_md_table(mc, pp(tab_dir, "midpoint_comparison.md"),
               title = "Table. Midpoint-imputation sensitivity analysis beside the interval-censored estimate", footnote = ic_midpoint_footnote(res))
  }
} else {
  rt <- ic_table_risk(res)
  if (!is.null(rt)) {
    w_csv(rt$csv, pp(tab_dir, "risk_table.csv"))
    w_md_table(rt, pp(tab_dir, "risk_table.md"), title = "Table. Number at risk after delayed entry",
               footnote = "At risk at time t means entry before t and exit at or after t.")
  }
}
gt <- ic_table_group_test(res)
if (!is.null(gt)) {
  w_csv(gt$csv, pp(tab_dir, "group_test.csv"))
  w_md_table(gt, pp(tab_dir, "group_test.md"), title = "Table. Comparison of survival across groups",
             footnote = if (mode == "interval" && grepl("permutation", res$group_test$link, fixed = TRUE))
               sprintf("P value from %d random permutations of the group labels; the statistic is the permutation-scaled score statistic and is referred to a chi-square distribution only as a guide.", res$group_test$n_perm))
}
et <- ic_effect_table(res)
ms_flow_effects(et, n_input, "participants")
w_csv(et, pp(tab_dir, "effect_table.csv"))

# --------------------------------------------------------------- figures -----

figs <- character(0)
fig_main <- pp(fig_dir, if (mode == "interval") "turnbull.png" else "km_entry.png")
invisible(tryCatch(if (mode == "interval") ic_fig_turnbull(res, fig_main) else ic_fig_km_entry(res, fig_main),
                   error = function(e) {
                     warning(sprintf("MS_FIGURE_FAILED: the survival figure could not be drawn (%s).", conditionMessage(e)), call. = FALSE); NULL }))
if (file.exists(fig_main)) figs <- c(figs, if (mode == "interval") "turnbull" else "km_entry")
fig_forest <- pp(fig_dir, "forest.png")
invisible(tryCatch(ic_fig_forest(res, fig_forest), error = function(e) {
  warning(sprintf("MS_FIGURE_FAILED: the forest plot could not be drawn (%s).", conditionMessage(e)), call. = FALSE); NULL }))
if (file.exists(fig_forest)) figs <- c(figs, "forest")

# ---------------------------------------------------------------- drafts -----

w_txt(ic_draft_methods(res, digits), pp(drf_dir, "methods.md"))
w_txt(ic_draft_results(res, digits), pp(drf_dir, "results.md"))

# ------------------------------------------------------------------- QC ------

w_csv(qc, pp(qc_dir, "qc.csv"))
w_txt(ic_qc_markdown(qc), pp(qc_dir, "qc.md"))
diag <- data.frame(
  item = c("layout", "n_complete", "n_input", "n_events", "primary_tier", "semi_parametric", "npmle_survfit_max_abs",
           "npmle_iterations", "group_test", "n_boot", "n_perm", "alpha", "seed"),
  value = c(mode, n_complete, n_input, res$n_events, primary,
            if (mode != "interval") "not applicable" else if (res$sp_ran) "ran" else "not run",
            if (is.null(res$crosscheck) || !isTRUE(res$crosscheck$ok)) "NA" else sprintf("%.3g", res$crosscheck$max_abs),
            if (mode == "interval") paste(vapply(res$npmle$fits, function(f) as.character(f$iterations), character(1)), collapse = ",") else "not applicable",
            if (is.null(res$group_test)) "not requested" else res$group_test$link, n_boot, n_perm, alpha, seed),
  stringsAsFactors = FALSE)
w_csv(diag, pp(qc_dir, "diagnostics.csv"))

# ------------------------------------------------------------ provenance -----

prim_t <- res$tidy_all[res$tidy_all$tier == primary & res$tidy_all$exposure, c("engine", "level", "ratio", "ci_low", "ci_high", "p_value")]
prov <- list(
  module = "interval-censored-survival", layout = mode, primary_tier = primary, tiers = tier_names,
  n_complete = n_complete, n_input = n_input, n_events = res$n_events, alpha = alpha, seed = seed,
  n_boot = n_boot, n_perm = n_perm, semi_parametric = isTRUE(res$sp_ran),
  group_test = if (is.null(res$group_test)) NULL else res$group_test$link,
  crosscheck_max_abs = if (is.null(res$crosscheck)) NULL else res$crosscheck$max_abs,
  exposure_estimates = prim_t, qc = qc[, c("code", "status", "triggered", "blocking")], figures = figs,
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
cat(sprintf("interval-censored-survival: %s route complete. %d table file(s), %d figure(s), %d QC flag(s).\n",
            if (mode == "interval") "interval-censored" else "delayed-entry", length(list.files(tab_dir)), length(figs), n_warn))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
