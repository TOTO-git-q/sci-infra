#!/usr/bin/env Rscript
# run_rcs.R -- one-command restricted cubic spline analysis.
#
# Produces the full set of artefacts a paper needs: the curve figure, the
# absolute-risk figure, the knot-sensitivity figure, point contrasts, the
# threshold-effect table, diagnostics, and Methods/Results/legend drafts whose
# numbers are taken from the fitted model rather than retyped.
#
# Usage:
#   Rscript run_rcs.R --data d.csv --exposure bmi --outcome status \
#     --time futime --model cox --covars age,sex --outdir out/
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  source(file.path(here, "rcs_core.R"))
  source(file.path(here, "rcs_plot.R"))
  source(file.path(here, "rcs_report.R"))
  source(file.path(here, "rcs_qc.R"))
  source(normalizePath(file.path(here, "..", "..", "_shared", "scripts", "effect_table.R"),
                       mustWork = TRUE))
  source(file.path(here, "..", "..", "_shared", "scripts", "run_record.R"))
  source(file.path(here, "..", "..", "_shared", "scripts", "model_diagnostics.R"))
}))

# ------------------------------------------------------------ arg parsing ----
# Hand-rolled so the skill has no optparse dependency; a missing package at the
# CLI boundary is a needless failure mode.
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
Restricted cubic spline analysis (medstat / rcs-analysis skill)

Required
  --data PATH             CSV (or .rds) with one row per participant
  --exposure NAME         continuous exposure to be splined
  --outcome NAME          outcome column (0/1 for logistic and cox, numeric for linear)
  --model MODEL           cox | logistic | linear | poisson

Cox only
  --time NAME             follow-up time column
  --risk-times a,b,c      time horizons for the absolute-risk figure

Model
  --covars a,b,c          adjustment covariates (comma separated)
  --knots K               number of knots (default 4)
  --knot-values a,b,c     explicit knot positions, overrides --knots
  --ref VALUE             reference value (default: median of the exposure)
  --ref-basis TEXT        how the reference is described in Methods (default 'the median')
  --weights NAME          sampling-weight column
  --svy-strata NAME       survey strata column   (triggers complex-survey estimation)
  --svy-psu NAME          survey PSU/cluster column
  --robust                robust variance (Cox: coxph robust; glm: sandwich::vcovHC HC0)
  --family quasipoisson   quasi-likelihood family for overdispersed counts
                          (also quasibinomial); disables the LRT
  --alpha A               significance level (default 0.05)

Smoother (second engine; the default stays restricted cubic splines)
  --engine rcs|gam        rcs (default) = restricted cubic splines; gam = penalised thin-plate
                          regression spline fitted with mgcv, smoothing parameter by REML.
                          gam supports cox | logistic | linear | poisson and refuses survey
                          weights/strata/PSU, --robust and --family (MS_NOT_IMPLEMENTED)
  --gam-k K               gam basis dimension (default 10)
  --offset NAME           gam + poisson only: column holding log(exposure time), used as an offset
                          Under gam, --sensitivity lists basis dimensions (default 5,10,20);
                          --knots/--knot-values configure the restricted-cubic-spline comparator
                          used by the always-run cross-engine check (RC-21).

Display labels (reader-facing text; the raw column name is used, with a
console WARNING, when a label is not supplied -- a submitted manuscript
should never contain a raw column name)
  --exposure-label TEXT   how the exposure is named in Methods/Results/legend/tables
  --outcome-label TEXT    how the outcome is named in Methods/Results/legend/tables
  --covar-labels a,b,c    display names for --covars, same order, same count

Analysis options
  --trunc lo,hi           plotting quantile range (default 0.01,0.99)
  --contrast-at a,b,c     exposure values for the point-contrast table
  --threshold auto|yes|no run the two-piecewise threshold analysis (default auto:
                          only when P-non-linearity < alpha)
  --boot N                bootstrap resamples for the inflection-point CI (default 0)
  --sensitivity 3,4,5     knot counts for the sensitivity analysis (default 3,4,5)
  --no-sensitivity        skip the knot sensitivity analysis
  --prose-verbosity terse|full  how much of the threshold/reference-CI detail is
                          repeated inline in Methods/Results (default terse, matching
                          the applied literature; the numbers are always complete in
                          _results.json and _threshold_table.csv either way)
  --force                 write the Methods/Results/legend prose even when a blocking
                          QC rule fired (the finding is still reported in _qc.md; every
                          table, figure and CSV is produced either way)

Output
  --outdir PATH           output directory (default ./rcs_output)
  --layout overlay|stacked  figure layout (default overlay)
  --knot-style tick|line|none  how knots are marked (default tick)
  --x-label TEXT          x-axis label (default: exposure name)
  --width W --height H    figure size in inches (default 6.0 x 4.6)
  --show-hist TRUE|FALSE  draw the exposure distribution (histogram, secondary axis or lower panel) under
                          the curve (default TRUE, unchanged behaviour). FALSE gives the curve with its
                          confidence band only and drops the histogram sentence from the figure legend;
                          nothing else changes. Used where a mark on a figure must not stand for a small
                          group of people.
  --annotate-p TRUE|FALSE bake the P-overall / P-nonlinear text onto the curve figure
                          (default TRUE, unchanged behaviour). FALSE omits it from every
                          curve-figure variant (overlay and stacked layout); the numbers
                          are unaffected and stay in _results.json / the console log.
  --prefix TEXT           filename prefix (default 'rcs')
  --lang en|cn|both       language of the drafted Methods/Results (default en)
  --seed N                random seed (default 20250813)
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
  for (key in c("force","no-sensitivity","robust")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]]))
    stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
  map <- character(0)
  if (!is.null(opt[["labels-file"]])) {
    d <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE, check.names = FALSE)
    key <- if ("variable" %in% names(d)) "variable" else "key"
    if (!all(c(key, "label") %in% names(d)) || anyNA(d[,c(key,"label")]) || anyDuplicated(d[[key]]))
      stop("MS_INVALID_PARAMETER: labels CSV needs unique variable (or key),label rows.", call. = FALSE)
    map <- stats::setNames(as.character(d$label), as.character(d[[key]]))
  } else if (!is.null(opt[["labels"]])) {
    parts <- strsplit(opt[["labels"]], ";", fixed = TRUE)[[1L]]
    for (part in parts) {
      at <- regexpr("=", part, fixed = TRUE)[1L]
      if (at < 2L) stop("MS_INVALID_PARAMETER: --labels uses key=Label;key=Label.", call. = FALSE)
      key <- trimws(substr(part,1L,at-1L)); value <- trimws(substring(part,at+1L))
      if (!nzchar(value) || key %in% names(map)) stop("MS_INVALID_PARAMETER: labels must be nonempty and unique.", call. = FALSE)
      map[[key]] <- value
    }
  }
  key <- opt[["exposure"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("exposure" %in% names(map)) map[["exposure"]] else NULL
  if (is.null(opt[["exposure-label"]]) && !is.null(label)) opt[["exposure-label"]] <- label
  key <- opt[["outcome"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("outcome" %in% names(map)) map[["outcome"]] else NULL
  if (is.null(opt[["outcome-label"]]) && !is.null(label)) opt[["outcome-label"]] <- label
  if (is.null(opt[["covar-labels"]]) && !is.null(opt[["covars"]]) && length(map)) {
    cols <- trimws(strsplit(opt[["covars"]],",",fixed=TRUE)[[1L]])
    opt[["covar-labels"]] <- paste(vapply(cols, function(k) if (k %in% names(map)) map[[k]] else k, character(1)), collapse=",")
  }
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --annotate-p true|false  Explicit value; a bare switch means true.\n  --boot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --contrast-at VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covar-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --family VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --gam-k VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --height VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --knot-style VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --knot-values VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --knots VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --layout VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-sensitivity true|false  Explicit value; a bare switch means true.\n  --offset VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prose-verbosity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ref-basis VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --risk-times VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --robust true|false  Explicit value; a bare switch means true.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sensitivity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --show-hist true|false  Explicit value; a bare switch means true.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --threshold VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trunc VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --width VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --x-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --imputation-var COLUMN  Pool completed datasets with Rubin/Barnard-Rubin rules; see MI-EXISTING.md for supported options.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON_OR_FILE  Original label, unit and scale metadata for shared content checks.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

need <- c("data", "exposure", "outcome", "model")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("RCS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}

# Opt-in completed-imputation path; no change to the legacy no-flag route.
if (!is.null(opt[["imputation-var"]])) {
  mi_shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(mi_shared, "survey_design.R"))
  source(file.path(mi_shared, "effect_table.R"))
  source(file.path(mi_shared, "mi_existing.R"))
  source(file.path(mi_shared,"content_gate.R"))
  ms_content_init(opt,"rcs-analysis",opt[["outdir"]] %||% "mi_output",opt[["prefix"]] %||% "mi")
  ms_run_existing_mi(opt, "rcs-analysis", mi_shared)
  ms_content_finish()
  quit(status = 0)
}

# ----------------------------------------------------------- second engine ----
# --engine gam (penalised thin-plate spline, mgcv) is a separate path: it is sourced
# only on request, so the default engine below is exactly as it was and never
# needs mgcv. gam_preflight() makes every refusal (survey flags, missing mgcv,
# unsupported options) BEFORE the output directory is created.
engine <- opt[["engine"]] %||% "rcs"
if (!engine %in% c("rcs", "gam")) {
  stop(sprintf("MS_INVALID_PARAMETER: --engine must be 'rcs' or 'gam', got %s.", shQuote(engine)), call. = FALSE)
}
if (identical(engine, "gam")) {
  source(file.path(here, "gam_core.R"))
  gam_preflight(opt)
  source(file.path(here, "gam_report.R"))
  source(file.path(here, "gam_run.R"))
  source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
  ms_content_init(opt,"rcs-analysis",opt[["outdir"]] %||% "rcs_output",opt[["prefix"]] %||% "rcs")
  run_gam_engine(opt)
  ms_content_finish()
  quit(status = 0)
} else if (!is.null(opt[["gam-k"]]) || !is.null(opt[["offset"]])) {
  stop("MS_INVALID_PARAMETER: --gam-k and --offset belong to --engine gam; the default rcs engine does not take them.", call. = FALSE)
}

csv_list <- function(v, num = FALSE) {
  if (is.null(v)) return(NULL)
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p <- p[nzchar(p)]
  if (num) as.numeric(p) else p
}
num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])

outdir <- opt[["outdir"]] %||% "rcs_output"
prefix <- opt[["prefix"]] %||% "rcs"
force  <- .ms_cli_bool(opt[["force"]])
# RC-18 needs the directory's contents from BEFORE this run overwrites anything:
# artefacts left by an earlier run with different settings are the direct path
# to putting the wrong table in a paper (audit-robustness B-09).
stale_files <- if (dir.exists(outdir)) {
  grep(sprintf("^%s_", prefix), list.files(outdir), value = TRUE)
} else character(0)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
ms_run_start(outdir, prefix, module = "rcs-analysis")
source(file.path(here, "..", "..", "_shared", "scripts", "content_gate.R"))
.ms_content_opt <- opt
.ms_content_raw <- parse_args(commandArgs(trailingOnly=TRUE))
for (.key in c("labels", "labels-file", "var-meta")) if (!is.null(.ms_content_raw[[.key]])) .ms_content_opt[[.key]] <- .ms_content_raw[[.key]]
ms_content_init(.ms_content_opt, "rcs-analysis", outdir, prefix)

alpha  <- num_opt("alpha", 0.05)
seed   <- num_opt("seed", 20250813)
set.seed(seed)

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("RCS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE)
if (!nrow(dat)) stop("RCS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

covars <- csv_list(opt[["covars"]]) %||% character(0)
trunc  <- csv_list(opt[["trunc"]], num = TRUE) %||% c(0.01, 0.99)
nk     <- as.integer(num_opt("knots", 4))

msg <- function(...) cat(sprintf(...), "\n", sep = "")
msg("[1/9] fitting %s model: %s ~ rcs(%s, %d)%s", opt[["model"]], opt[["outcome"]], opt[["exposure"]], nk,
    if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else "")

# WP-I2: the warnings raised while building and fitting the spline models are
# recorded for qc/model_diagnostics.* without being muffled (the calling handler
# returns, so every warning still reaches the console exactly as before).
.fit_warnings <- character(0)
obj <- withCallingHandlers(fit_rcs(
  data = dat, exposure = opt[["exposure"]], outcome = opt[["outcome"]], model = opt[["model"]],
  time = opt[["time"]], covars = covars, nk = nk,
  knot_values = csv_list(opt[["knot-values"]], num = TRUE),
  weights = opt[["weights"]], robust = .ms_cli_bool(opt[["robust"]]), family = opt[["family"]],
  svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]]),
  warning = function(w) .fit_warnings <<- c(.fit_warnings, conditionMessage(w)))
ms_flow_input(nrow(dat), analysis_id = "rcs_*")
ms_flow_exclude(obj$n_dropped, "Incomplete model variables or survey eligibility", analysis_id = "rcs_*")
ms_flow_analysed(obj$n, analysis_id = "rcs_*", n_events = obj$n_events)

# Note the [[ ]]: opt$ref would prefix-match the --ref-basis key and hand back a
# prose string, which as.numeric() turns into NA and the referent silently moves.
ref <- if (!is.null(opt[["ref"]])) {
  rv <- suppressWarnings(as.numeric(opt[["ref"]]))
  if (!is.finite(rv)) {
    stop(sprintf("RCS_INVALID_PARAMETER: --ref must be a number, got %s.",
                 shQuote(opt[["ref"]])), call. = FALSE)
  }
  rv
} else stats::median(obj$x, na.rm = TRUE)
p_nl <- if (is.finite(obj$p_nonlinear_lrt$p)) obj$p_nonlinear_lrt$p else obj$p_nonlinear_wald$p

# Reader-facing text (Methods/Results/legend/tables) must never contain a raw
# column name -- "bmi", "status" and "male" are not words a submitted
# manuscript uses. When no display label is supplied, fall back to the raw
# name so the run still completes, but say so loudly: silently shipping a
# raw column name into a draft manuscript is exactly the defect this option
# exists to close.
labels_missing <- character(0)   # RC-17
exposure_label <- opt[["exposure-label"]]
if (is.null(exposure_label)) {
  labels_missing <- c(labels_missing, "exposure")
  exposure_label <- obj$exposure
  msg("      WARNING: no --exposure-label given; Methods/Results/legend will read '%s' (the raw", obj$exposure)
  msg("               column name) instead of a human-readable name. Pass --exposure-label before submission.")
}
outcome_label <- opt[["outcome-label"]]
if (is.null(outcome_label)) {
  labels_missing <- c(labels_missing, "outcome")
  outcome_label <- obj$outcome
  msg("      WARNING: no --outcome-label given; Methods/Results/legend will read '%s' (the raw", obj$outcome)
  msg("               column name) instead of a human-readable name. Pass --outcome-label before submission.")
}
covar_labels <- csv_list(opt[["covar-labels"]])
if (!is.null(covar_labels)) {
  if (length(covar_labels) != length(covars)) {
    stop(sprintf("RCS_INVALID_PARAMETER: --covar-labels has %d entries but --covars has %d; they must match 1:1.",
                 length(covar_labels), length(covars)), call. = FALSE)
  }
} else {
  covar_labels <- covars
  if (length(covars)) {
    labels_missing <- c(labels_missing, "covars")
    msg("      WARNING: no --covar-labels given; Methods/legend will list raw column names (%s).",
        paste(covars, collapse = ", "))
  }
}
labels <- list(exposure = exposure_label, outcome = outcome_label, covars = covar_labels)

verbosity <- opt[["prose-verbosity"]] %||% "terse"
if (!verbosity %in% c("terse", "full")) {
  stop(sprintf("RCS_INVALID_PARAMETER: --prose-verbosity must be 'terse' or 'full', got %s.",
               shQuote(verbosity)), call. = FALSE)
}

msg("      n = %d (%d dropped for missingness); events = %s; knots at %s",
    obj$n, obj$n_dropped, ifelse(is.na(obj$n_events), "-", obj$n_events),
    paste(sprintf("%.4g", obj$knots), collapse = ", "))
msg("      P-overall = %s ; P-non-linearity = %s", .pbare(obj$p_overall$p), .pbare(p_nl))

msg("[2/9] building the exposure-response curve (referent = %.4g)", ref)
curve <- rcs_curve(obj, ref = ref, trunc = trunc)
shape <- classify_shape(curve, p_nl, alpha = alpha, ratio = isTRUE(attr(curve, "ratio")))
msg("      shape: %s", shape$shape)

msg("[3/9] diagnostics")
diag <- rcs_diagnostics(obj)
if (!diag$epp_ok) {
  msg("      WARNING: %.1f events per parameter (<15). Consider fewer knots; note it in Limitations.",
      diag$events_per_parameter)
}
if (isTRUE(is.finite(diag$ph_global_p)) && diag$ph_global_p < 0.05) {
  msg("      WARNING: proportional hazards questionable (global Schoenfeld P = %s).", .pbare(diag$ph_global_p))
}
if (isTRUE(is.finite(diag$dispersion)) && diag$dispersion > 1.5) {
  msg("      WARNING: Poisson dispersion = %.2f (>1.5). Model-based standard errors are too small;", diag$dispersion)
  msg("               every P value below is anti-conservative. Re-run with --family quasipoisson")
  msg("               or --robust before believing any of this.")
}

msg("[4/9] point contrasts")
points <- point_contrasts(obj, ref = ref, at = csv_list(opt[["contrast-at"]], num = TRUE),
                          exposure_label = labels$exposure)

thr_mode <- opt[["threshold"]] %||% "auto"
run_thr <- switch(thr_mode,
  yes = TRUE, "TRUE" = TRUE, no = FALSE, "FALSE" = FALSE,
  auto = is.finite(p_nl) && p_nl < alpha,
  is.finite(p_nl) && p_nl < alpha)
thr <- NULL
if (run_thr) {
  msg("[5/9] threshold / two-piecewise analysis")
  thr <- tryCatch(threshold_analysis(obj, boot = as.integer(num_opt("boot", 0)), seed = seed),
                  error = function(e) { msg("      threshold analysis failed: %s", conditionMessage(e)); NULL })
  if (!is.null(thr)) {
    dv <- davies_threshold_test(obj)
    thr$davies_p <- dv$p
    thr$davies_statistic <- dv$statistic %||% NA_real_
    if (!all(is.finite(thr$cut_ci))) {
      # No bootstrap CI. Take the WHOLE threshold row from segmented instead of
      # grafting segmented's interval onto the grid scan's point estimate: the
      # scan maximises a profile log-likelihood over a fixed candidate grid,
      # segmented fits Muggeo's iterative break-point, and the two are different
      # estimands. Mixing them printed a point estimate outside its own CI
      # (RC-08). So: psi becomes the reported cut, the two-piecewise model is
      # refitted AT psi so the slopes describe the break-point beside them, and
      # the grid scan is demoted to the audit artefact it should always have
      # been (ll_profile, grid_cut, cut_at_search_edge -- all still written out,
      # and RC-09 still reads the profile).
      sg <- segmented_breakpoint(obj, psi_start = thr$cut, seed = seed)
      thr_sg <- if (!is.null(sg) && is.finite(sg$psi) && all(is.finite(sg$ci)))
        threshold_refit_at_cut(obj, thr, sg$psi) else NULL
      if (!is.null(thr_sg)) {
        thr <- thr_sg
        thr$cut_ci <- sg$ci
        thr$ci_source <- "segmented"
        thr$segmented_psi <- sg$psi
        thr$segmented_se <- sg$se
        msg("      inflection point %.4g (segmented; 95%% CI %.4g to %.4g; slopes refitted at this cut)",
            thr$cut, sg$ci[1], sg$ci[2])
        if (isTRUE(thr$cut_at_search_edge)) {
          msg("      note: the log-likelihood grid scan's argmax (%.4g) sat on the edge of the",
              thr$grid_cut)
          msg("            [P10, P90] search window; the reported inflection point above comes from")
          msg("            the segmented refit, not from that boundary value.")
        }
      } else {
        msg("      inflection point %.4g (CI not estimable)", thr$cut)
        if (isTRUE(thr$cut_at_search_edge)) {
          msg("      WARNING: this value is the log-likelihood scan's argmax sitting ON the edge of")
          msg("               the [P10, P90] search window (%.4g to %.4g). A boundary argmax is not an",
              thr$search_lo, thr$search_hi)
          msg("               interior optimum; treat the location as unresolved.")
        }
      }
    } else {
      msg("      inflection point %.4g (bootstrap 95%% CI %.4g to %.4g)", thr$cut, thr$cut_ci[1], thr$cut_ci[2])
      if (isTRUE(thr$cut_at_search_edge)) {
        msg("      WARNING: the scanned cut-point sits ON the edge of the [P10, P90] search window")
        msg("               (%.4g to %.4g); a boundary argmax is not an interior optimum.",
            thr$search_lo, thr$search_hi)
      }
    }
    # Computed on the pair that is actually REPORTED, whichever path produced it,
    # so a downstream consumer never has to re-derive RC-08's condition itself.
    thr$cut_ci_contains_cut <- if (is.numeric(thr$cut_ci) && length(thr$cut_ci) == 2 &&
                                   all(is.finite(thr$cut_ci)) && is.finite(thr$cut)) {
      thr$cut >= min(thr$cut_ci) && thr$cut <= max(thr$cut_ci)
    } else NA
    msg("      LRT P = %s ; Davies P = %s", .pbare(thr$lrt_p), .pbare(thr$davies_p))
  }
} else {
  msg("[5/9] threshold analysis skipped (P-non-linearity = %s, mode = %s)", .pbare(p_nl), thr_mode)
}

sens <- NULL
if (is.null(opt[["no-sensitivity"]])) {
  msg("[6/9] knot sensitivity")
  nks <- as.integer(csv_list(opt[["sensitivity"]], num = TRUE) %||% c(3, 4, 5))
  sens <- tryCatch(knot_sensitivity(obj, nks = nks, ref = ref, trunc = trunc),
                   error = function(e) { msg("      sensitivity failed: %s", conditionMessage(e)); NULL })
}

# Build and validate the canonical machine-readable result table before any
# figure, prose, JSON, or module-local table is written.  This is deliberately
# separate from the presentation-oriented point/threshold CSVs below: the
# shared schema is the publication gate and those existing files remain stable
# for legacy consumers.
model_hash <- rcs_model_spec_hash(obj)
effect_kind <- .effect_abbr(obj$model)
model_test <- if (isTRUE(obj$survey)) {
  if (obj$model == "cox") "survey::svycoxph" else "survey::svyglm"
} else if (obj$model == "cox") "survival::coxph" else "stats::glm"
design_df_value <- if (isTRUE(obj$survey) && is.finite(obj$design_df))
  as.numeric(obj$design_df) else NA_real_
event_count <- if (length(obj$n_events) && is.finite(obj$n_events))
  as.integer(obj$n_events) else NA_integer_
variance_note <- if (isTRUE(obj$survey)) {
  "Complex-survey design-based variance."
} else if (isTRUE(obj$robust)) {
  "Robust variance used (Cox robust variance or sandwich::vcovHC HC0)."
} else {
  "Model-based variance."
}

effect_table <- new_effect_table()
effect_table <- add_effect_rows(
  effect_table,
  term = rep(obj$exposure, nrow(points)), level = as.character(points$label),
  analysis_id = "rcs_point_contrast", effect_type = effect_kind,
  estimate = as.numeric(points$estimate), ci_low = as.numeric(points$lower),
  ci_high = as.numeric(points$upper), ci_level = 0.95,
  p_value = as.numeric(points$p_value), n_unweighted = as.integer(obj$n),
  n_events = event_count, design_df = design_df_value,
  weighted = isTRUE(obj$survey), test_name = model_test,
  model_spec_hash = model_hash,
  notes = paste0(as.character(points$comparison), "; ", variance_note),
  validate = FALSE)

overall_test <- if (isTRUE(obj$survey)) "design-based Wald F test" else "Wald chi-square test"
effect_table <- add_effect_rows(
  effect_table, term = obj$exposure, level = "overall",
  analysis_id = "rcs_overall", effect_type = "other",
  estimate = as.numeric(obj$p_overall$chisq), p_value = as.numeric(obj$p_overall$p),
  n_unweighted = as.integer(obj$n), n_events = event_count,
  design_df = design_df_value, weighted = isTRUE(obj$survey),
  test_name = overall_test, model_spec_hash = model_hash,
  notes = sprintf("Joint test of all spline terms; numerator df=%s. %s",
                  format(obj$p_overall$df), variance_note), validate = FALSE)

use_nl_lrt <- is.finite(obj$p_nonlinear_lrt$p)
nl_test <- if (use_nl_lrt) obj$p_nonlinear_lrt else obj$p_nonlinear_wald
nl_test_name <- if (use_nl_lrt) "log-likelihood ratio test" else
  if (isTRUE(obj$survey)) "design-based Wald F test" else "Wald chi-square test"
effect_table <- add_effect_rows(
  effect_table, term = obj$exposure, level = "nonlinearity",
  analysis_id = "rcs_nonlinearity", effect_type = "other",
  estimate = as.numeric(nl_test$chisq), p_value = as.numeric(nl_test$p),
  n_unweighted = as.integer(obj$n), n_events = event_count,
  design_df = design_df_value, weighted = isTRUE(obj$survey),
  test_name = nl_test_name, model_spec_hash = model_hash,
  notes = sprintf("Joint test of the nonlinear spline terms; numerator df=%s. %s",
                  format(nl_test$df), if (use_nl_lrt) "Compared with the linear-only model."
                  else paste("Likelihood-ratio testing was unavailable;", variance_note)),
  validate = FALSE)

if (!is.null(thr)) {
  threshold_values <- list(thr$single, thr$slope1, thr$slope2, thr$diff)
  threshold_levels <- c("single_line", "below_cut", "above_cut", "slope_change")
  threshold_p <- c(thr$single_p, thr$slope1_p, thr$slope2_p, thr$diff_p)
  threshold_notes <- c(
    "Single-line comparator.",
    sprintf("Per-unit effect below the reported cut point (%s).", format(thr$cut, digits = 8)),
    sprintf("Per-unit effect at or above the reported cut point (%s).", format(thr$cut, digits = 8)),
    if (obj$model == "linear") "Difference between the above- and below-cut slopes."
    else "Ratio of the above- to below-cut per-unit effects (exponentiated hinge coefficient).")
  effect_table <- add_effect_rows(
    effect_table, term = rep(obj$exposure, 4), level = threshold_levels,
    analysis_id = "rcs_threshold", effect_type = effect_kind,
    estimate = vapply(threshold_values, function(value) as.numeric(value[1]), numeric(1)),
    ci_low = vapply(threshold_values, function(value) as.numeric(value[2]), numeric(1)),
    ci_high = vapply(threshold_values, function(value) as.numeric(value[3]), numeric(1)),
    ci_level = 0.95, p_value = as.numeric(threshold_p),
    n_unweighted = as.integer(obj$n), n_events = event_count,
    design_df = design_df_value, weighted = isTRUE(obj$survey),
    test_name = model_test, model_spec_hash = model_hash,
    notes = paste(threshold_notes, variance_note), validate = FALSE)

  cut_ci <- if (length(thr$cut_ci) == 2 && all(is.finite(thr$cut_ci)))
    as.numeric(thr$cut_ci) else c(NA_real_, NA_real_)
  effect_table <- add_effect_rows(
    effect_table, term = obj$exposure, level = "inflection_point",
    analysis_id = "rcs_threshold", effect_type = "other",
    estimate = as.numeric(thr$cut), ci_low = cut_ci[1], ci_high = cut_ci[2],
    ci_level = 0.95, n_unweighted = as.integer(obj$n), n_events = event_count,
    design_df = design_df_value, weighted = isTRUE(obj$survey),
    test_name = "two-piecewise threshold search", model_spec_hash = model_hash,
    notes = sprintf("Cut point on the exposure scale; CI source=%s; grid boundary=%s.",
                    thr$ci_source %||% "none", isTRUE(thr$cut_at_search_edge)),
    validate = FALSE)
  effect_table <- add_effect_rows(
    effect_table, term = obj$exposure, level = "threshold_lrt",
    analysis_id = "rcs_threshold", effect_type = "other",
    estimate = as.numeric(thr$lrt_chisq), p_value = as.numeric(thr$lrt_p),
    n_unweighted = as.integer(obj$n), n_events = event_count,
    design_df = design_df_value, weighted = isTRUE(obj$survey),
    test_name = "likelihood-ratio test", model_spec_hash = model_hash,
    notes = if (is.finite(thr$lrt_p))
      "Exploratory likelihood-ratio test at a data-selected cut point; P value is anti-conservative."
    else "Likelihood-ratio test is undefined for the fitted design/likelihood.",
    validate = FALSE)
  effect_table <- add_effect_rows(
    effect_table, term = obj$exposure, level = "threshold_davies",
    analysis_id = "rcs_threshold", effect_type = "other",
    estimate = as.numeric(thr$davies_statistic %||% NA_real_),
    p_value = as.numeric(thr$davies_p %||% NA_real_),
    n_unweighted = as.integer(obj$n), n_events = event_count,
    design_df = design_df_value, weighted = isTRUE(obj$survey),
    test_name = "Davies test", model_spec_hash = model_hash,
    notes = "Cut-point-adjusted Davies test; estimate is NA when no test statistic is available.",
    validate = FALSE)
}
assert_effect_table(effect_table, label = "rcs canonical effect table")
utils::write.csv(effect_table, file.path(outdir, paste0(prefix, "_effect_table.csv")), row.names = FALSE)

# ----------------------------------------------------------------- output ----
msg("[7/9] figures")
xlab <- opt[["x-label"]] %||% opt[["exposure"]]
W <- num_opt("width", 6.0); H <- num_opt("height", 4.6)
layout <- opt[["layout"]] %||% "overlay"

knot_style <- opt[["knot-style"]] %||% "tick"
# --annotate-p (default TRUE, matches the pre-existing baked-in behaviour): a
# hand-rolled bare flag ("--annotate-p" with no value) parses to the string
# "TRUE" (see parse_args() above), so only an explicit "false"/"0"/"no" value
# turns the annotation off. plot_rcs_curve() already accepts annotate_p for
# both the overlay and stacked layout (rcs_plot.R); this just threads the CLI
# switch through to the one call site that renders the curve figure.
show_hist <- {
  v <- opt[["show-hist"]]
  if (is.null(v)) TRUE else !(tolower(v) %in% c("false", "0", "no"))
}
annotate_p <- {
  v <- opt[["annotate-p"]]
  if (is.null(v)) TRUE else !(tolower(v) %in% c("false", "0", "no"))
}
if (length(.ms_content_state$meta) && isTRUE(.ms_content_state$supplied)) show_hist <- FALSE
g <- plot_rcs_curve(curve, raw_x = obj$x, obj = obj, threshold = thr, shape = shape,
                    x_label = xlab, layout = layout, knot_style = knot_style,
                    p_overall = obj$p_overall$p, p_nonlinear = p_nl,
                    annotate_p = annotate_p, show_hist = show_hist)
fig <- file.path(outdir, paste0(prefix, "_curve"))
.ms_ref_meta <- .ms_content_state$meta[[obj$exposure]]
.ms_ref_value <- ref * (if (is.null(.ms_ref_meta)) 1 else .ms_ref_meta$scale)
.ms_ref_caption <- paste0(if (isTRUE(attr(curve,"ratio"))) "Relative-effect reference = 1; " else "Difference reference = 0; ",
  ms_content_label(obj$exposure), " reference value = ", format(.ms_ref_value,trim=TRUE,digits=7), ".")
ms_content_ggsave(paste0(fig, ".pdf"), g, width = W, height = H, device = grDevices::cairo_pdf, reference=.ms_ref_caption)
ms_content_ggsave(paste0(fig, ".png"), g, width = W, height = H, dpi = 300, reference=.ms_ref_caption)
for (.ms_ext in c("png", "pdf")) ms_figure_record(paste0(prefix, "_curve.", .ms_ext),
  if (show_hist) "curve_with_histogram" else "rcs_curve_ci",
  if (show_hist) NA_integer_ else obj$n,
  if (show_hist) "Histogram bins are not minimum-count suppressed; withhold composite figure" else
    paste0(prefix, "_effect_table.csv:n_unweighted; fitted aggregate curve with confidence band"))

abs_df <- tryCatch(
  rcs_absolute(obj, times = csv_list(opt[["risk-times"]], num = TRUE), trunc = trunc),
  error = function(e) { msg("      absolute-risk figure skipped: %s", conditionMessage(e)); NULL })
absolute_produced <- !is.null(abs_df)   # RC-20
if (!is.null(abs_df)) {
  ga <- plot_absolute(abs_df, x_label = xlab, by_time = "time" %in% names(abs_df))
  ms_content_ggsave(file.path(outdir, paste0(prefix, "_absolute.png")), ga, width = W, height = H, dpi = 300)
  ms_content_ggsave(file.path(outdir, paste0(prefix, "_absolute.pdf")), ga, width = W, height = H, device = grDevices::cairo_pdf)
  utils::write.csv(abs_df, file.path(outdir, paste0(prefix, "_absolute_data.csv")), row.names = FALSE)
}

if (!is.null(sens) && !is.null(sens$curves)) {
  gs <- plot_knot_sensitivity(sens$curves, ratio = isTRUE(attr(curve, "ratio")),
                              x_label = xlab,
                              y_label = sprintf("%s (95%% CI)", attr(curve, "effect_label")))
  ms_content_ggsave(file.path(outdir, paste0(prefix, "_knot_sensitivity.png")), gs, width = W, height = H, dpi = 300, reference=.ms_ref_caption)
  ms_content_ggsave(file.path(outdir, paste0(prefix, "_knot_sensitivity.pdf")), gs, width = W, height = H, device = grDevices::cairo_pdf, reference=.ms_ref_caption)
  utils::write.csv(sens$table, file.path(outdir, paste0(prefix, "_knot_sensitivity.csv")), row.names = FALSE)
}

msg("[8/9] tables and QC guardrail report")
utils::write.csv(curve, file.path(outdir, paste0(prefix, "_curve_data.csv")), row.names = FALSE)
utils::write.csv(points, file.path(outdir, paste0(prefix, "_point_contrasts.csv")), row.names = FALSE)
if (!is.null(thr)) {
  utils::write.csv(threshold_table(obj, thr, labels = labels), file.path(outdir, paste0(prefix, "_threshold_table.csv")), row.names = FALSE)
  utils::write.csv(thr$ll_profile, file.path(outdir, paste0(prefix, "_loglik_profile.csv")), row.names = FALSE)
}

# The prose is generated BEFORE the QC pass because RC-19 scans it: the rule is
# a net under the generators (SKILL.md Hard rules 4 and 5), so it needs the
# finished sentences, not the inputs they were built from.
methods_txt <- methods_en(obj, curve, thr, diag, sens,
                          ref_basis = opt[["ref-basis"]] %||% "the median",
                          labels = labels, prose_verbosity = verbosity)
results_txt <- results_en(obj, curve, shape, thr, points, alpha = alpha,
                          labels = labels, prose_verbosity = verbosity)
legend_txt  <- legend_en(obj, curve, thr, layout = layout, knot_style = knot_style,
                         labels = labels, show_hist = show_hist)

qc_ctx <- list(
  exposure = obj$exposure, outcome = obj$outcome, model = obj$model, prefix = prefix,
  x = obj$x, knots = obj$knots, knot_pct = obj$knot_pct, knots_auto = obj$knots_auto,
  ref = ref, trunc_range = unname(attr(curve, "trunc_range")),
  outcome_values = unique(obj$data[[obj$outcome]][!is.na(obj$data[[obj$outcome]])]),
  diag = diag, alpha = alpha, p_nl = p_nl, p_overall = obj$p_overall$p,
  p_nonlinear_lrt = obj$p_nonlinear_lrt$p,
  thr = thr, thr_mode = thr_mode, shape = shape, sens = sens,
  weights_col = obj$weights_col, svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]],
  survey = isTRUE(obj$survey), robust = isTRUE(obj$robust), quasi = isTRUE(obj$quasi),
  labels_missing = labels_missing, stale_files = stale_files,
  covars = covars, absolute_produced = absolute_produced,
  draft_text = c(methods_txt, results_txt, legend_txt))
checks <- run_rcs_qc(qc_ctx)
# WP-I2: persisted model diagnostics for the spline model and its linear-only
# comparator (the model behind the non-linearity LRT). RC-22 is appended only
# when it triggers, so a clean run's QC table is unchanged.
model_diag <- tryCatch(list(
  rcs_spline = md_fit_record(obj$fit, "rcs_spline", obj$data, outcome_type = obj$model,
                             survey = isTRUE(obj$survey), n = obj$n, warnings = .fit_warnings),
  rcs_linear = md_fit_record(obj$fit_linear, "rcs_linear", obj$data, outcome_type = obj$model,
                             survey = isTRUE(obj$survey), n = obj$n, warnings = .fit_warnings)),
  error = function(e) NULL)
if (length(model_diag)) invisible(md_write(model_diag, file.path(outdir, "qc"), "rcs-analysis"))
.rc22 <- rc22_row(model_diag)
if (!is.null(.rc22)) checks <- rbind(checks, .rc22)
blocked <- rcs_qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- Methods/Results withheld" else "")
writeLines(enc2utf8(render_rcs_qc_md(checks, force = force)),
           file.path(outdir, paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks, file.path(outdir, paste0(prefix, "_qc.csv")), row.names = FALSE)

results_json <- list(
  exposure = obj$exposure, outcome = obj$outcome, model = obj$model,
  # The raw column names above are for programmatic round-tripping; these are
  # the human-readable names every piece of generated prose actually used, so
  # a reader auditing the draft against the JSON never has to guess which
  # display name a given number came with.
  exposure_label = labels$exposure, outcome_label = labels$outcome, covar_labels = labels$covars,
  n = obj$n, n_events = obj$n_events, n_dropped = obj$n_dropped,
  n_knots = obj$nk, knot_values = unname(obj$knots), knot_percentiles = unname(obj$knot_pct),
  reference_value = ref, survey_weighted = isTRUE(obj$survey),
  p_overall = obj$p_overall$p, p_overall_df = obj$p_overall$df,
  p_nonlinear_wald = obj$p_nonlinear_wald$p, p_nonlinear_lrt = obj$p_nonlinear_lrt$p,
  p_nonlinear_reported = p_nl, aic = obj$aic,
  shape = shape$shape, shape_evidence = shape$evidence,
  nadir = shape$nadir, peak = shape$peak,
  plot_range = unname(attr(curve, "trunc_range")),
  diagnostics = diag,
  threshold = if (is.null(thr)) NULL else list(
    cut = thr$cut, cut_ci = unname(thr$cut_ci), lrt_p = thr$lrt_p, davies_p = thr$davies_p,
    # Provenance of the interval, and of the pair as a whole: 'bootstrap' (the
    # scanned cut with a resampled CI), 'segmented' (Muggeo's psi with its own
    # CI and the slopes refitted there), or 'none'. Dropping it left a consumer
    # unable to tell those apart from the numbers alone.
    ci_source = thr$ci_source %||% "none",
    # Audit trail for the grid scan, which is no longer necessarily the reported
    # estimate: what the scan chose, and whether that choice was a boundary
    # value of the [P10, P90] window rather than an interior optimum.
    grid_cut = thr$grid_cut,
    cut_at_search_edge = isTRUE(thr$cut_at_search_edge),
    # RC-08's condition, evaluated on the reported pair.
    cut_ci_contains_cut = thr$cut_ci_contains_cut,
    slope1 = unname(thr$slope1), slope1_p = thr$slope1_p,
    slope2 = unname(thr$slope2), slope2_p = thr$slope2_p,
    effect_difference = unname(thr$diff), effect_difference_p = thr$diff_p),
  point_contrasts = points,
  # The sensitivity table's AIC-range verdict, auditable and reproducible
  # (knot_sensitivity_verdict() in rcs_core.R) rather than a hand-written
  # adjective -- see the conclusion sentence appended to Methods.
  knot_sensitivity_verdict = if (!is.null(sens)) sens$verdict else NULL,
  aic_range_pct = if (!is.null(sens)) sens$aic_range_pct else NULL,
  # QC guardrail summary (full detail in <prefix>_qc.md / <prefix>_qc.csv), so a
  # downstream pipeline can gate on it without parsing markdown.
  qc = list(n_rules = nrow(checks), n_triggered = n_trig, n_blocking = n_block,
            blocked = blocked, force_override_used = force,
            triggered_ids = as.character(checks$id[checks$triggered])))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  # na = "null" matters: the default serialises NA_real_ as the STRING "NA", so
  # anything reading this file downstream sees text where it expects a number or
  # a null. Quantities that are genuinely undefined (AIC or an LRT under a survey
  # design) must come out as JSON null.
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE,
                              null = "null", na = "null"),
             file.path(outdir, paste0(prefix, "_results.json")))
} else {
  utils::capture.output(str(results_json), file = file.path(outdir, paste0(prefix, "_results.txt")))
}

msg("[9/9] draft text")
lang <- opt[["lang"]] %||% "en"
draft <- c(
  "# RCS analysis - draft text",
  "",
  "Numbers below are generated from the fitted model. Edit the wording freely, but",
  "re-run rather than retype if any estimate changes.",
  "")
if (blocked) {
  # Only the reader-facing PROSE is withheld. Every figure, CSV and the tables
  # below are produced exactly as they would have been, so nothing is lost and
  # the numbers stay auditable -- what is withheld is text that would be pasted
  # into a manuscript while a blocking rule says it is wrong.
  draft <- c(draft, "## METHODS/RESULTS WITHHELD", "",
             sprintf("%d blocking QC rule(s) triggered (see %s_qc.md) and --force was not given.", n_block, prefix),
             "The Methods, Results and figure-legend prose are NOT included below.",
             "Address the finding(s), or re-run with --force to produce them anyway.", "")
} else {
  draft <- c(draft,
             "## Methods", "", methods_txt,
             "", "## Results", "", results_txt,
             "", "## Figure legend", "", legend_txt)
  if (lang %in% c("cn", "both")) {
    draft <- c(draft,
               "", "## 方法（中文）", "", methods_cn(obj, curve, thr, labels = labels),
               "", "## 结果（中文）", "", results_cn(obj, curve, shape, thr, alpha = alpha, labels = labels))
  }
}
# Tables below are rendered as markdown pipe tables (md_table()), not a
# console print() capture: capture.output(print(df)) produces fixed-width
# text that any Markdown renderer (GitHub, VS Code preview, a submission
# system's rich-text box) collapses into one run-on paragraph, and R itself
# wraps wide tables across two blocks of lines at the console width, which
# then looks like two unrelated tables stacked on top of each other. The
# point-contrasts table additionally gets a presentation-only formatting
# pass (format_points_table(), reusing the same fmt/round conventions the
# threshold table already had) so the draft does not show "7.181557e-13" in
# one table next to "<0.001" in the next.
draft <- c(draft, "", "## Point contrasts", "",
  md_table(format_points_table(points, isTRUE(attr(points, "ratio")))))
if (!is.null(thr)) {
  draft <- c(draft, "", "## Threshold effect analysis", "",
             md_table(threshold_table(obj, thr, labels = labels)))
  # A boundary argmax is a property of the search window, not of the data, and
  # it is invisible in the table above. Say so next to the number rather than
  # only in the console log, which nobody re-reads when copying a table.
  if (isTRUE(thr$cut_at_search_edge)) {
    draft <- c(draft, "",
      sprintf(paste0("*Caveat: the log-likelihood grid scan's maximum fell on the edge of its ",
                     "[10th, 90th] percentile search window (argmax %s, window %s to %s). A boundary ",
                     "argmax is a limit of the search range, not an interior optimum, so the scan does ",
                     "not by itself locate the inflection point."),
              format(signif(thr$grid_cut, 6)), format(signif(thr$search_lo, 6)),
              format(signif(thr$search_hi, 6))),
      if (identical(thr$ci_source, "segmented"))
        paste0("The inflection point reported above is the segmented-regression (Muggeo) estimate, ",
               "with the two-piecewise slopes refitted at it; the grid scan is retained only as the ",
               "diagnostic profile in `", prefix, "_loglik_profile.csv`.*")
      else
        paste0("Treat the reported location as unresolved, and widen the search window or report the ",
               "cut-point as exploratory before using it.*"))
  }
}
if (!is.null(sens) && !is.null(sens$table)) {
  draft <- c(draft, "", "## Knot sensitivity", "",
             md_table(sens$table))
}
writeLines(enc2utf8(draft), file.path(outdir, paste0(prefix, "_draft.md")), useBytes = TRUE)

utils::capture.output(print(summary(obj$fit)), file = file.path(outdir, paste0(prefix, "_model_summary.txt")))
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "session_info.txt"))

msg("")
msg("Done. Wrote %d files to %s", length(list.files(outdir)), normalizePath(outdir))
msg("Read %s_draft.md first: it contains the Methods/Results/legend text with the numbers filled in.", prefix)
msg("Then read %s_qc.md: %d of %d guardrail rule(s) triggered on this run.", prefix, n_trig, nrow(checks))

ms_content_finish()
