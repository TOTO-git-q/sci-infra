#!/usr/bin/env Rscript
# run_ordinal.R -- one-command workflow for ordinal and multinomial outcome
# models: proportional odds (cumulative logit) with the proportional-odds
# assumption checks and the partial proportional odds model, the
# survey-weighted proportional odds model, and the multinomial
# (baseline-category) logit, each with Model 1/2/3 progression, predicted
# probabilities, a forest plot, an effect table and drafted Methods/Results.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_ordinal.R --data trial.csv --outcome mrs --outcome-levels 0,1,2,3,4,5,6 \
#     --exposure treatment --model2 age,sex --model3 age,sex,nihss \
#     --labels "mrs=Modified Rankin Scale at 90 days;treatment=Treatment" --outdir out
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
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(here, "ordinal_core.R"))
  source(file.path(here, "ordinal_qc.R"))
  source(file.path(here, "ordinal_report.R"))
}))

USAGE <- "
Ordinal and multinomial outcome models (medstat / ordinal-regression skill)

  ordinal  -- proportional odds (cumulative logit); PO assumption tests; partial PO model
  nominal  -- multinomial (baseline-category) logit; relative risk ratios

Required
  --data PATH                 CSV or RDS, one row per participant
  --outcome NAME              outcome column (three or more categories)
  --exposure NAME             exposure of interest (continuous, binary or categorical)
  --outdir PATH               output directory

Outcome
  --outcome-type ordinal|nominal   (default ordinal)
  --outcome-levels a,b,c      the outcome categories IN ORDER, lowest first. REQUIRED for
                              ordinal (the order is a scientific declaration the engine
                              will not guess); optional for nominal
  --reference-level L         nominal only: reference category. Default: the first of
                              --outcome-levels when given, else the most frequent category

Covariate tiers (comma-separated column lists; the exposure is always included)
  --model1 a,b                default empty = unadjusted
  --model2 a,b                must be a subset of --model3 when both are given
  --model3 a,b                fully adjusted; drives the proportional odds checks, the
                              forest plot and the predicted probabilities (the highest
                              tier given is the primary model)
  --categorical a,b           treat these numeric columns as unordered categories
  --predictor-ref 'v=level;w=level'   reference level of a categorical predictor
                              (default: first level, numeric-aware)

Complex survey design (all three or none; ordinal route only)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false           PSU nested in strata (default true)

Extra analyses (all optional; the default output is unchanged without them)
  --trend-test                categorical exposure with 3+ levels: fit it as a factor and as an
                              integer score in the same rows; likelihood-ratio test of departure
                              from a log-linear trend (df (K-2)x(J-1) nominal, K-2 ordinal) plus
                              the per-level score ratio, for every covariate tier
  --exposure-order a,b,c      the exposure levels, lowest first (for the integer score; required
                              when the levels are not numbers)
  --subgroups a,b,c           categorical columns: exposure-by-subgroup likelihood-ratio test per
                              variable (Benjamini-Hochberg across variables), within-stratum
                              ratios and a forest plot. A continuous column is refused
  --sensitivity evalue        E-values for the primary-model exposure contrasts and their CI limit
  --outcome-rare true|false   with --sensitivity evalue: treat the odds ratio as a risk ratio
                              (true) or take its square root (false, default)

Output and inference
  --labels PATH|'a=Label a;b=Label b'   reader-facing labels
  --pred-ci delta|bootstrap   interval for predicted probabilities (default delta;
                              bootstrap = 500 parametric draws, uses --seed)
  --pred-standardize conditional|marginal
                              predicted probabilities at covariate means/reference levels
                              (conditional, default) or marginally standardised: every analysed
                              participant's exposure set to each value, predictions averaged over
                              the analysed participants (survey: weighted average)
  --n-boot N                  marginal + --pred-ci bootstrap only: nonparametric bootstrap
                              resamples, the model refitted in each (default 200, minimum 20);
                              the interval is refused when fewer than 90% of refits converge
  --digits N                  decimals for odds ratios (default 2)
  --prefix NAME               output file prefix (default ordinal)
  --alpha A                   two-sided alpha (default 0.05)
  --seed N                    random seed (default 20250813)
  --spec FILE                 replayable YAML; command-line values win
  --force                     run despite a blocking QC rule (OR-01); recorded in the QC report
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "outcome", "exposure", "outdir", "outcome-type", "outcome-levels",
                 "reference-level", "model1", "model2", "model3", "categorical", "predictor-ref",
                 "weights", "svy-strata", "svy-psu", "nest", "labels", "pred-ci", "digits",
                 "prefix", "alpha", "seed", "spec", "force", "help", "pred-standardize", "n-boot",
                 "trend-test", "exposure-order", "subgroups", "sensitivity", "outcome-rare")

or_read_spec <- function(path) {
  or_require("yaml", "--spec")
  if (!file.exists(path)) .or_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .or_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  for (k in names(y)) {
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS || identical(flag, "spec")) {
      .or_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --categorical VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --digits VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --model1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model3 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-boot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-levels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-rare true|false  Explicit value; a bare switch means true.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pred-ci VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --pred-standardize VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --predictor-ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reference-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sensitivity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroups VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trend-test VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(or_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .or_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(or_parse_args(or_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "outcome", "exposure", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .or_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}
chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

alpha <- .or_num(chr_opt("alpha", "0.05"))
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  .or_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
}
seed <- .or_num(chr_opt("seed", "20250813"))
if (!is.finite(seed)) .or_stop("MS_INVALID_PARAMETER", "--seed must be a number.")
digits <- .or_num(chr_opt("digits", "2"))
if (!is.finite(digits) || digits < 0 || digits > 6) .or_stop("MS_INVALID_PARAMETER", "--digits must be between 0 and 6.")
prefix <- chr_opt("prefix", "ordinal")
outdir <- opt[["outdir"]]
force <- flag_on("force")

outcome_type <- chr_opt("outcome-type", "ordinal")
if (!outcome_type %in% c("ordinal", "nominal")) {
  .or_stop("MS_INVALID_PARAMETER", "--outcome-type must be 'ordinal' or 'nominal'.")
}
nominal <- identical(outcome_type, "nominal")
outcome_levels <- or_csv_list(chr_opt("outcome-levels", ""))
if (!length(outcome_levels)) outcome_levels <- NULL
if (!nominal && is.null(outcome_levels)) {
  # OR-04: the order of the categories is a scientific declaration
  .or_stop("MS_INVALID_PARAMETER", paste0(
    "--outcome-levels is required for an ordinal outcome: list the categories in order, lowest first ",
    "(for example --outcome-levels 0,1,2,3,4,5,6). The engine never infers an order from the data."))
}
if (!nominal && !is.null(opt[["reference-level"]])) {
  .or_stop("MS_INVALID_PARAMETER", "--reference-level applies only to --outcome-type nominal.")
}
pred_ci <- chr_opt("pred-ci", "delta")
if (!pred_ci %in% c("delta", "bootstrap")) .or_stop("MS_INVALID_PARAMETER", "--pred-ci must be delta or bootstrap.")
pred_std <- chr_opt("pred-standardize", "conditional")
if (!pred_std %in% c("conditional", "marginal")) {
  .or_stop("MS_INVALID_PARAMETER", "--pred-standardize must be conditional or marginal.")
}
marginal <- identical(pred_std, "marginal")
n_boot_given <- !is.null(opt[["n-boot"]])
n_boot <- .or_num(chr_opt("n-boot", "200"))
if (n_boot_given && !(marginal && identical(pred_ci, "bootstrap"))) {
  .or_stop("MS_INVALID_PARAMETER", "--n-boot applies only with --pred-standardize marginal --pred-ci bootstrap (the conditional bootstrap always uses 500 parametric draws).")
}
if (!is.finite(n_boot) || n_boot < 20 || n_boot != round(n_boot)) {
  .or_stop("MS_INVALID_PARAMETER", "--n-boot must be a whole number of at least 20.")
}
trend_on <- flag_on("trend-test")
exposure_order_arg <- or_csv_list(chr_opt("exposure-order", ""))
subgroups <- or_csv_list(chr_opt("subgroups", ""))
if (anyDuplicated(subgroups)) .or_stop("MS_INVALID_PARAMETER", "--subgroups lists a column more than once.")
sens_arg <- or_csv_list(chr_opt("sensitivity", ""))
if (length(setdiff(sens_arg, "evalue"))) {
  .or_stop("MS_INVALID_PARAMETER", sprintf("--sensitivity accepts only 'evalue'; got: %s.", paste(setdiff(sens_arg, "evalue"), collapse = ", ")))
}
evalue_on <- "evalue" %in% sens_arg
if (!is.null(opt[["outcome-rare"]]) && !evalue_on) {
  .or_stop("MS_INVALID_PARAMETER", "--outcome-rare applies only with --sensitivity evalue.")
}
rare_arg <- tolower(chr_opt("outcome-rare", "false"))
if (!rare_arg %in% c("true", "false")) .or_stop("MS_INVALID_PARAMETER", "--outcome-rare must be true or false.")
outcome_rare <- identical(rare_arg, "true")
if (length(exposure_order_arg) && !(trend_on || length(subgroups))) {
  .or_stop("MS_INVALID_PARAMETER", "--exposure-order applies only with --trend-test or --subgroups.")
}

# survey flags: all three or none
svy_given <- c(!is.null(opt[["weights"]]), !is.null(opt[["svy-strata"]]), !is.null(opt[["svy-psu"]]))
if (any(svy_given) && !all(svy_given)) {
  .or_stop("MS_SURVEY_INCOMPLETE", "--weights, --svy-strata and --svy-psu must be supplied together (all three or none).")
}
survey_on <- all(svy_given)
if (survey_on && nominal) {
  .or_stop("MS_NOT_IMPLEMENTED", paste0(
    "multinomial models under a complex survey design are not implemented. Use the unweighted multinomial ",
    "engine (drop --weights, --svy-strata and --svy-psu) and state in the manuscript that the design was ignored, ",
    "or fit a proportional odds model if the outcome is ordered."))
}
nest_on <- !identical(tolower(chr_opt("nest", "true")), "false")
if (survey_on && (trend_on || length(subgroups))) {
  .or_stop("MS_NOT_IMPLEMENTED", paste0(
    "--trend-test and --subgroups use likelihood-ratio tests, which are not design-valid under a complex survey design. ",
    "Drop the survey flags and state that the design was ignored, or run the unweighted analysis as a sensitivity check."))
}
if (survey_on && marginal && identical(pred_ci, "bootstrap")) {
  .or_stop("MS_NOT_IMPLEMENTED", paste0(
    "a nonparametric bootstrap of the marginal probabilities is not design-valid under a complex survey design. ",
    "Use --pred-ci delta (design-based delta-method interval) with --pred-standardize marginal."))
}

# tiers
model1 <- or_csv_list(chr_opt("model1", ""))
model2 <- if (!is.null(opt[["model2"]])) or_csv_list(opt[["model2"]]) else NULL
model3 <- if (!is.null(opt[["model3"]])) or_csv_list(opt[["model3"]]) else NULL
tier_covs <- list(model1 = model1)
if (!is.null(model2)) tier_covs$model2 <- model2
if (!is.null(model3)) tier_covs$model3 <- model3
tier_names <- names(tier_covs)
for (i in seq_along(tier_names)[-1]) {
  if (!all(tier_covs[[i - 1]] %in% tier_covs[[i]])) {
    .or_stop("MS_INVALID_PARAMETER", sprintf(
      "the covariate tiers must be nested: every covariate of %s must also appear in %s (missing: %s).",
      tier_names[i - 1], tier_names[i], paste(setdiff(tier_covs[[i - 1]], tier_covs[[i]]), collapse = ", ")))
  }
}
if (any(vapply(tier_covs, function(v) opt[["exposure"]] %in% v, logical(1)))) {
  .or_stop("MS_INVALID_PARAMETER", "the exposure must not be repeated in a covariate list.")
}
covars_all <- unique(unlist(tier_covs))
primary <- tier_names[length(tier_names)]
tier_text <- paste(sprintf("%s (%s)", sub("^model", "Model ", tier_names),
                           vapply(tier_covs, function(v) if (length(v)) paste(length(v), "covariate(s)") else "unadjusted",
                                  character(1))), collapse = ", ")

# packages: refuse before any scientific artifact exists
if (nominal) {
  or_require("nnet", "the multinomial logit model")
} else {
  if (survey_on) or_require("survey", "the survey-weighted proportional odds model")
  if (!survey_on && !or_pkg_ok("ordinal") && !or_pkg_ok("MASS")) {
    or_require("ordinal", "the proportional odds model (MASS is not available either)")
  }
}
or_require("ggplot2", "the figures")

ms_run_start(outdir, prefix, module = "ordinal-regression")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"ordinal-regression",outdir,prefix)
labels <- or_read_labels(chr_opt("labels", ""))
dat <- or_read_data(opt[["data"]])

spec <- list(outcome = opt[["outcome"]], outcome_type = outcome_type, outcome_levels = outcome_levels,
             reference_level = opt[["reference-level"]], exposure = opt[["exposure"]], covars = covars_all,
             categorical = or_csv_list(chr_opt("categorical", "")),
             predictor_ref = or_parse_kv(chr_opt("predictor-ref", ""), "--predictor-ref"),
             weights = opt[["weights"]], svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]])
prep <- or_prepare(dat, spec)
d_cc_counts <- table(factor(as.character(prep$data$or_y[prep$cc]), levels = prep$levels))
counts <- stats::setNames(as.integer(d_cc_counts), names(d_cc_counts))
if (prep$n_complete < 20) {
  .or_stop("MS_EMPTY_DATA", sprintf("only %d participants have complete data on the outcome, exposure and covariates.", prep$n_complete))
}
# WP-M1 options that need the prepared predictors: validated before any model is fitted
ex_vm <- prep$varmap[prep$varmap$role == "exposure", , drop = FALSE]
ex_is_factor <- identical(ex_vm$type, "factor")
ex_K <- if (ex_is_factor) length(strsplit(ex_vm$levels, "\r", fixed = TRUE)[[1]]) else NA_integer_
ex_order <- NULL
if (trend_on) {
  if (!ex_is_factor || ex_K < 3) {
    .or_stop("MS_INVALID_PARAMETER", paste0(
      "--trend-test needs a categorical exposure with at least three levels (a continuous or two-level exposure is already a single term). ",
      "Name the exposure in --categorical if it is a numeric code."))
  }
}
if (length(subgroups)) or_check_subgroups(dat, subgroups, spec$exposure, spec$outcome, spec$categorical)
if (trend_on || (length(subgroups) && ex_is_factor && ex_K > 2)) {
  ex_order <- or_exposure_order(prep$varmap, exposure_order_arg)
}

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(outdir, "tables"); fig_dir <- file.path(outdir, "figures")
drf_dir <- file.path(outdir, "draft"); qc_dir <- file.path(outdir, "qc"); prov_dir <- file.path(outdir, "provenance")
for (dd in c(tab_dir, fig_dir, drf_dir, qc_dir, prov_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
pp <- function(dir, suffix) file.path(dir, sprintf("%s_%s", prefix, suffix))
w_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "NA")
w_txt <- function(x, path) writeLines(enc2utf8(x), path, useBytes = TRUE)
w_md_table <- function(tab, path, title = NULL, footnote = NULL) {
  render_md_table(tab$disp, title = title, footnote = footnote, path = path)
}

missing_labels <- character(0)
for (v in c(spec$outcome, spec$exposure, covars_all)) if (!v %in% names(labels)) missing_labels <- c(missing_labels, v)

res <- list(
  outcome = spec$outcome, outcome_type = outcome_type, exposure = spec$exposure, varmap = prep$varmap,
  levels = prep$levels, levels_declared = outcome_levels, unused_levels = prep$unused_levels,
  ref_level = prep$ref_level, ref_rule = prep$ref_rule, counts = counts,
  n_input = prep$n_input, n_complete = prep$n_complete, alpha = alpha, seed = seed,
  survey = survey_on, force = force, labels = labels, missing_labels = missing_labels,
  tier_text = tier_text, primary = primary)

# ------------------------------------------------------------ pre-fit QC ----

qc_pre <- or_run_qc(res, stage = "pre")
if (or_qc_blocking(qc_pre)) {
  w_csv(qc_pre, pp(qc_dir, "qc.csv"))
  w_txt(or_qc_markdown(qc_pre), pp(qc_dir, "qc.md"))
  b <- qc_pre[qc_pre$triggered & qc_pre$blocking, , drop = FALSE]
  .or_stop("MS_QC_BLOCKED", sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}

# -------------------------------------------------------------- estimation ---

full <- prep$data
design <- NULL; dom <- NULL
if (survey_on) {
  bad <- vapply(c(spec$weights, spec$svy_strata, spec$svy_psu), function(cn) any(is.na(full[[cn]])), logical(1))
  if (any(bad)) {
    .or_stop("MS_SURVEY_INCOMPLETE", sprintf("missing values in the design column(s): %s. Design columns must be complete.",
                                             paste(names(bad)[bad], collapse = ", ")))
  }
  design <- build_design(full, weights = spec$weights, svy_strata = spec$svy_strata, svy_psu = spec$svy_psu,
                         svy_nest = nest_on)
  dom <- safe_domain(design, complete_vars = c("or_y", prep$varmap$id))
  d <- dom$variables
  res$design_df <- survey::degf(dom)
  res$n_psu <- length(unique(d[[spec$svy_psu]]))
  res$n_strata <- length(unique(d[[spec$svy_strata]]))
} else {
  d <- full[prep$cc, , drop = FALSE]
}

ids_of <- function(vars) prep$varmap$id[match(c(spec$exposure, vars), prep$varmap$var)]
res$tiers <- list()
for (tn in tier_names) {
  vars <- c(spec$exposure, tier_covs[[tn]])
  fml <- or_formula(ids_of(tier_covs[[tn]]))
  rec <- if (nominal) or_fit_multinom(fml, d)
         else if (survey_on) or_fit_svyolr(fml, dom)
         else if (or_pkg_ok("ordinal")) or_fit_clm(fml, d)
         else or_fit_polr(fml, d)
  tidy <- if (nominal) or_tidy_multi(rec, prep$varmap, alpha, tn) else or_tidy_cum(rec, prep$varmap, alpha, tn)
  res$tiers[[tn]] <- list(vars = vars, formula = fml, rec = rec, tidy = tidy,
                          hash = or_hash(list(vars = vars, n = prep$n_complete)))
}
res$engine_primary <- res$tiers[[1]]$rec$engine
res$tidy_all <- or_tidy_all(res)
prim <- res$tiers[[primary]]
ms_content_fitted_levels(res$tiers[[primary]]$rec$fit,prep$varmap)
ids_primary <- ids_of(tier_covs[[primary]])
fml_primary <- prim$formula

# ---- second engine -----------------------------------------------------------
res$engine_check <- NULL; res$check_reason <- NULL
if (!nominal) {
  tol <- 1e-4
  if (identical(res$engine_primary, "clm") && or_pkg_ok("MASS")) {
    dmax <- tryCatch(max(vapply(names(res$tiers), function(tn) {
      r2 <- or_fit_polr(res$tiers[[tn]]$formula, d)
      max(abs(res$tiers[[tn]]$rec$beta[names(r2$beta)] - r2$beta))
    }, numeric(1))), error = function(e) NA_real_)
    if (is.finite(dmax)) res$engine_check <- list(primary = "ordinal::clm", second = "MASS::polr", max_abs = dmax, tol = tol)
    else res$check_reason <- "MASS::polr did not converge on this data"
  } else if (identical(res$engine_primary, "svyolr") && or_pkg_ok("ordinal")) {
    dmax <- tryCatch(max(vapply(names(res$tiers), function(tn) {
      r2 <- or_fit_clm(res$tiers[[tn]]$formula, d, weights = d[[spec$weights]])
      max(abs(res$tiers[[tn]]$rec$beta[names(r2$beta)] - r2$beta))
    }, numeric(1))), error = function(e) NA_real_)
    if (is.finite(dmax)) res$engine_check <- list(primary = "survey::svyolr", second = "weighted ordinal::clm (point estimates)",
                                                  max_abs = dmax, tol = tol)
    else res$check_reason <- "weighted ordinal::clm did not converge on this data"
  } else {
    res$check_reason <- "the second engine package is not installed"
  }
}

# ---- proportional odds assumption ---------------------------------------------
res$po <- NULL; res$flagged_ids <- character(0); res$flagged_labels <- character(0); res$ppo <- NULL
if (!nominal) {
  if (length(prep$levels) < 3) {
    res$po <- list(lrt = list(ok = FALSE, note = "fewer than three categories"), brant = list(ok = FALSE, note = NA_character_),
                   not_assessed_reason = "fewer than three outcome categories")
  } else {
    lrt <- or_nominal_tests(fml_primary, d, prep$varmap)
    br <- if (survey_on) list(ok = FALSE, code = NA_character_, note = NA_character_, table = NULL)
          else or_brant_test(fml_primary, d, prep$varmap)
    res$po <- list(lrt = lrt, brant = br,
                   not_assessed_reason = if (!lrt$ok && !br$ok) {
                     paste(c(if (!lrt$ok) lrt$note, if (!br$ok && !is.na(br$note)) br$note), collapse = "; ")
                   } else NA_character_)
    flagged_ids <- character(0)
    if (lrt$ok) {
      flagged_ids <- lrt$table$id[is.finite(lrt$table$p_value) & lrt$table$p_value < alpha]
    } else if (br$ok) {
      bt <- br$table[br$table$var != "Omnibus", , drop = FALSE]
      pv <- tapply(bt$p_value, bt$var, min)
      fv <- names(pv)[is.finite(pv) & pv < alpha]
      flagged_ids <- prep$varmap$id[match(fv, prep$varmap$var)]
    }
    res$flagged_ids <- flagged_ids
    res$flagged_labels <- vapply(prep$varmap$var[match(flagged_ids, prep$varmap$id)], or_label, character(1), labels = labels)
    if (length(flagged_ids)) {
      if (survey_on) {
        ct <- or_svy_cutspecific(ids_primary, dom, prep$levels, flagged_ids, prep$varmap, alpha)
        res$ppo <- list(ok = !is.null(ct) && nrow(ct) > 0, table = ct, note = NA_character_,
                        method = "design-based quasi-binomial logistic regression, one model per cumulative split")
      } else {
        pf <- or_fit_ppo(fml_primary, d, flagged_ids, prep$varmap, alpha)
        pf$method <- "partial proportional odds model, ordinal::clm with nominal effects"
        res$ppo <- pf
      }
    }
  }
}

# ---- predicted probabilities ----------------------------------------------------
sc <- or_scenarios(prep, spec, d, if (survey_on) dom else NULL)
Xs <- or_scenario_matrix(sc$newdata, ids_primary)
pred_extra <- list()
if (marginal) {
  ex_id_m <- prep$varmap$id[prep$varmap$role == "exposure"]
  vals_m <- sc$newdata[[ex_id_m]]
  Xm <- lapply(seq_along(vals_m), function(s_) or_marginal_X(d, ids_primary, ex_id_m, vals_m[s_]))
  w_m <- if (survey_on) d[[spec$weights]] else NULL
  pr <- or_marginal_probs(prim$rec, Xm, prep$levels, w_m, alpha, ci = if (identical(pred_ci, "delta")) "delta" else "none")
  pred_extra <- list(standardize = "marginal")
  if (identical(pred_ci, "bootstrap")) {
    fit_fun <- function(db) {
      if (nominal) or_fit_multinom(fml_primary, db)
      else if (identical(res$engine_primary, "clm")) or_fit_clm(fml_primary, db)
      else or_fit_polr(fml_primary, db)
    }
    bt <- or_marginal_boot(fit_fun, d, ids_primary, ex_id_m, vals_m, length(prep$levels), w_m, as.integer(n_boot), seed)
    refused <- bt$n_ok < 0.9 * bt$n_boot
    if (!refused) {
      pr$ci_low <- apply(bt$draws, 2, stats::quantile, probs = alpha / 2, names = FALSE)
      pr$ci_high <- apply(bt$draws, 2, stats::quantile, probs = 1 - alpha / 2, names = FALSE)
      pr$se <- apply(bt$draws, 2, stats::sd)
    }
    pred_extra <- c(pred_extra, list(n_boot = bt$n_boot, n_boot_ok = bt$n_ok, ci_refused = refused))
  }
} else {
  pr <- or_predict_probs(prim$rec, Xs, prep$levels, alpha, method = pred_ci, boot = 500L, seed = seed)
}
if (!identical(prep$varmap$type[match(spec$exposure, prep$varmap$var)], "continuous")) {
  sc$labels <- sprintf("%s = %s", or_label(labels, spec$exposure), sc$labels)
}
pr$scenario_label <- factor(sc$labels, levels = sc$labels)[pr$scenario]
pr$scenario_label <- as.character(pr$scenario_label)
res$pred <- c(list(table = pr, labels = sc$labels, method = pred_ci, boot = 500L), pred_extra)

# ---- WP-M1 optional analyses ------------------------------------------------------
res$trend <- NULL; res$subgroups <- NULL; res$evalues <- NULL; res$exposure_order <- ex_order
engine_ext <- res$engine_primary
ex_term <- if (!ex_is_factor || ex_K == 2) ex_vm$id else "or_score"
if (trend_on || (length(subgroups) && identical(ex_term, "or_score"))) {
  d$or_score <- or_score_column(d[[ex_vm$id]], ex_order)
}
if (trend_on) {
  tier_cov_ids <- lapply(stats::setNames(tier_names, tier_names), function(tn) ids_of(tier_covs[[tn]])[-1])
  res$trend <- or_trend_test(d, ex_vm$id, tier_cov_ids, nominal, engine_ext, ex_K, length(prep$levels), alpha)
}
if (length(subgroups)) {
  sgr <- or_subgroups(d, subgroups, prep$varmap, tier_covs[[primary]], ex_term, nominal, engine_ext,
                      length(prep$levels), alpha)
  sgr$exposure_text <- if (!ex_is_factor) "each 1-unit increase in the exposure"
                       else if (ex_K == 2) sprintf("%s compared with %s", strsplit(ex_vm$levels, "\r", fixed = TRUE)[[1]][2], ex_vm$ref)
                       else sprintf("an integer score 1 to %d (%s)", ex_K, paste(ex_order, collapse = " < "))
  res$subgroups <- sgr
}
if (evalue_on) {
  res$evalue_rare <- outcome_rare
  res$evalue_engine <- or_evalue_engine()
  res$evalues <- or_build_evalues(res, outcome_rare)
}

res$tidy_all <- or_tidy_all(res)
res$digits <- digits

# ------------------------------------------------------------------ QC ------

qc <- or_run_qc(res, stage = "all")

# ---------------------------------------------------------------- tables -----

main <- or_table_main(res, digits)
w_csv(main$csv, pp(tab_dir, "or_main.csv"))
w_md_table(main, pp(tab_dir, "or_main.md"),
           title = sprintf("Table. %s for %s by covariate tier",
                           if (nominal) "Relative risk ratios" else "Common odds ratios",
                           or_label(labels, spec$outcome)),
           footnote = or_main_footnote(res))
dist <- or_table_dist(res)
w_csv(dist$csv, pp(tab_dir, "outcome_distribution.csv"))
w_md_table(dist, pp(tab_dir, "outcome_distribution.md"),
           title = sprintf("Table. Distribution of %s among the %s analysed participants",
                           or_label(labels, spec$outcome), format(prep$n_complete, big.mark = ",")))
po_tab <- if (!nominal) or_table_po(res, digits) else NULL
if (!is.null(po_tab)) {
  w_csv(po_tab$csv, pp(tab_dir, "po_test.csv"))
  w_md_table(po_tab, pp(tab_dir, "po_test.md"),
             title = "Table. Tests of the proportional odds assumption",
             footnote = c(sprintf("Terms with P < %s are treated as violating proportional odds (OR-03).", format(alpha, scientific = FALSE)),
                          if (survey_on) "Under a complex survey design these likelihood-ratio tests use the unweighted data and are a screening result only."))
}
ppo_tab <- or_table_ppo(res, digits)
if (!is.null(ppo_tab)) {
  w_csv(ppo_tab$csv, pp(tab_dir, "ppo.csv"))
  w_md_table(ppo_tab, pp(tab_dir, "ppo.md"),
             title = "Table. Threshold-specific odds ratios for covariates that violate proportional odds",
             footnote = c(sprintf("Odds ratios are for being above versus at or below each threshold; method: %s.", res$ppo$method),
                          "The common (proportional odds) odds ratio for the same covariates is in the main table."))
}
pred_tab <- or_table_pred(res)
w_csv(pred_tab$csv, pp(tab_dir, "predicted_probs.csv"))
w_md_table(pred_tab, pp(tab_dir, "predicted_probs.md"),
           title = sprintf("Table. Predicted probability of each category of %s", or_label(labels, spec$outcome)),
           footnote = or_pred_footnote(res))
et <- or_effect_table(res)
ms_flow_effects(et, prep$n_input, "participants")
w_csv(et, pp(tab_dir, "effect_table.csv"))
if (!is.null(res$trend)) {
  tt_ <- or_table_trend(res, digits)
  w_csv(tt_$csv, pp(tab_dir, "trend_test.csv"))
  w_md_table(tt_, pp(tab_dir, "trend_test.md"), title = "Table. Factor versus integer-score exposure: departure from a log-linear trend",
             footnote = or_trend_footnote(res))
}
if (!is.null(res$subgroups)) {
  sg1 <- or_table_subgroup(res, digits); sg2 <- or_table_subgroup_inter(res)
  w_csv(sg1$csv, pp(tab_dir, "subgroup_strata.csv"))
  w_md_table(sg1, pp(tab_dir, "subgroup_strata.md"), title = sprintf("Table. Within-stratum ratios by subgroup for %s", or_label(labels, spec$outcome)),
             footnote = or_subgroup_footnote(res))
  w_csv(sg2$csv, pp(tab_dir, "subgroup_interaction.csv"))
  w_md_table(sg2, pp(tab_dir, "subgroup_interaction.md"), title = "Table. Exposure-by-subgroup interaction tests",
             footnote = or_subgroup_footnote(res))
}
if (!is.null(res$evalues)) {
  ev_ <- or_table_evalue(res, digits)
  w_csv(ev_$csv, pp(tab_dir, "evalues.csv"))
  w_md_table(ev_, pp(tab_dir, "evalues.md"), title = "Table. E-values for the primary-model exposure contrasts",
             footnote = or_evalue_footnote(res))
}

# --------------------------------------------------------------- figures -----

figs <- character(0)
fig_forest <- pp(fig_dir, "forest.png")
ok_f <- tryCatch({ or_fig_forest(res, fig_forest); TRUE }, error = function(e) {
  warning(sprintf("MS_FIGURE_FAILED: the forest plot could not be drawn (%s).", conditionMessage(e)), call. = FALSE)
  FALSE })
if (isTRUE(ok_f) && file.exists(fig_forest)) figs <- c(figs, "forest")
fig_pred <- pp(fig_dir, "predicted_probs.png")
invisible(tryCatch(or_fig_predicted(res, fig_pred), error = function(e) {
  warning(sprintf("MS_FIGURE_FAILED: the predicted-probability figure could not be drawn (%s).", conditionMessage(e)), call. = FALSE)
  NULL }))
if (file.exists(fig_pred)) figs <- c(figs, "predicted_probs")
if (!is.null(res$subgroups)) {
  fig_sg <- pp(fig_dir, "subgroup_forest.png")
  invisible(tryCatch(or_fig_subgroup(res, fig_sg), error = function(e) {
    warning(sprintf("MS_FIGURE_FAILED: the subgroup forest plot could not be drawn (%s).", conditionMessage(e)), call. = FALSE)
    NULL }))
  if (file.exists(fig_sg)) figs <- c(figs, "subgroup_forest")
}

# ---------------------------------------------------------------- drafts -----

w_txt(or_draft_methods(res, digits), pp(drf_dir, "methods.md"))
w_txt(or_draft_results(res, digits), pp(drf_dir, "results.md"))

# ------------------------------------------------------------------- QC ------

w_csv(qc, pp(qc_dir, "qc.csv"))
w_txt(or_qc_markdown(qc), pp(qc_dir, "qc.md"))
diag <- data.frame(
  item = c("outcome_type", "primary_engine", "primary_tier", "n_complete", "n_input", "outcome_levels",
           "engine_max_abs_log_odds_diff", "po_terms_flagged", "ppo_fitted", "prediction_interval", "alpha", "seed", "brant_test", "lrt_nominal_test"),
  value = c(outcome_type, res$engine_primary, primary, prep$n_complete, prep$n_input, paste(prep$levels, collapse = ","),
            if (is.null(res$engine_check)) "NA" else sprintf("%.3g", res$engine_check$max_abs),
            paste(res$flagged_labels, collapse = ","), isTRUE(res$ppo$ok), pred_ci, alpha, seed,
            if (nominal) "not applicable" else if (survey_on) "not run under a survey design"
            else if (isTRUE(res$po$brant$ok)) "run" else (res$po$brant$note %||% "not run"),
            if (nominal) "not applicable" else if (isTRUE(res$po$lrt$ok)) "run" else (res$po$lrt$note %||% "not run")),
  stringsAsFactors = FALSE)
if (marginal || !is.null(res$trend) || !is.null(res$subgroups) || !is.null(res$evalues)) {
  dx <- data.frame(item = character(0), value = character(0), stringsAsFactors = FALSE)
  addx <- function(i, v) dx[nrow(dx) + 1, ] <<- list(i, as.character(v))
  if (marginal) {
    addx("pred_standardize", "marginal")
    if (identical(pred_ci, "bootstrap")) {
      addx("n_boot", res$pred$n_boot); addx("n_boot_ok", res$pred$n_boot_ok); addx("marginal_ci_refused", res$pred$ci_refused)
    }
  }
  if (!is.null(res$trend)) addx("trend_test", paste(res$exposure_order, collapse = " < "))
  if (!is.null(res$subgroups)) addx("subgroups", paste(subgroups, collapse = ","))
  if (!is.null(res$evalues)) { addx("evalue_engine", res$evalue_engine); addx("evalue_outcome_rare", res$evalue_rare) }
  diag <- rbind(diag, dx)
}
w_csv(diag, pp(qc_dir, "diagnostics.csv"))

# ------------------------------------------------------------ provenance -----

prim_t <- prim$tidy
prov <- list(
  module = "ordinal-regression", outcome_type = outcome_type, engine = res$engine_primary,
  primary_tier = primary, tiers = tier_names, n_complete = prep$n_complete, n_input = prep$n_input,
  outcome_levels = prep$levels, outcome_counts = as.list(counts), alpha = alpha, seed = seed,
  survey = survey_on, design_df = if (survey_on) res$design_df else NULL,
  engine_check = res$engine_check, po_flagged = res$flagged_labels,
  ppo_fitted = isTRUE(res$ppo$ok),
  exposure_estimates = prim_t[prim_t$var == spec$exposure, c("category", "level", "ratio", "ci_low", "ci_high", "p_value")],
  qc = qc[, c("code", "status", "triggered", "blocking")], figures = figs,
  input_file = opt[["data"]], r_version = as.character(getRversion()),
  executed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
if (marginal) prov$pred_standardize <- "marginal"
if (marginal && identical(pred_ci, "bootstrap")) prov$marginal_bootstrap <- list(n_boot = res$pred$n_boot, n_boot_ok = res$pred$n_boot_ok, ci_refused = res$pred$ci_refused)
if (!is.null(res$trend)) prov$trend_test <- res$trend[res$trend$tier == primary, c("category", "ratio", "ci_low", "ci_high", "lrt_departure_chisq", "lrt_departure_df", "lrt_departure_p")]
if (!is.null(res$subgroups)) prov$subgroup_interaction <- res$subgroups$interaction[, c("subgroup", "lrt_df", "p_interaction", "p_bh")]
if (!is.null(res$evalues)) prov$evalues <- res$evalues[, c("category", "contrast", "estimate", "evalue_point", "evalue_ci")]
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
cat(sprintf("ordinal-regression: %s route complete (%s). %d table file(s), %d figure(s), %d QC flag(s).\n",
            outcome_type, res$engine_primary, length(list.files(tab_dir)), length(figs), n_warn))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
