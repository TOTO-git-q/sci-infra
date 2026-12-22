#!/usr/bin/env Rscript
# run_qreg.R -- one-command workflow for quantile regression on a skewed
# continuous outcome: the effect of an exposure on the median or on the tails,
# Model 1/2/3 progression, bootstrap / cluster-bootstrap / nid / rank
# inference, the weighted survey estimator with PSU-cluster bootstrap, the
# quantile process plot against the OLS mean, a test of equality of the
# coefficient across quantile levels, predicted quantiles, an effect table and
# drafted Methods/Results.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_qreg.R --data stay.csv --outcome los --exposure treatment \
#     --model2 age,sex --model3 age,sex,severity --tau-grid \
#     --labels "los=Length of stay (days);treatment=Treatment" --outdir out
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
  source(file.path(here, "qreg_core.R"))
  source(file.path(here, "qreg_qc.R"))
  source(file.path(here, "qreg_report.R"))
}))

USAGE <- "
Quantile regression for a skewed continuous outcome (medstat / quantile-regression skill)

  Effect of an exposure on the median (default) or on other quantiles of the outcome,
  with Model 1/2/3 adjustment, bootstrap inference and a quantile process plot.

Required
  --data PATH                 CSV or RDS, one row per participant
  --outcome NAME              continuous outcome column (length of stay, cost, biomarker level)
  --exposure NAME             exposure of interest (continuous, binary or categorical)
  --outdir PATH               output directory

Quantile levels
  --tau a[,b,...]             quantile level(s) strictly between 0 and 1 (default 0.5, the median)
  --tau-grid [a,b,...]        add a grid of levels; bare flag = 0.1,0.25,0.5,0.75,0.9. A grid
                              enables the process plot, the equality test and the crossing check

Covariate tiers (comma-separated column lists; the exposure is always included)
  --model1 a,b                default empty = unadjusted
  --model2 a,b                must be a subset of --model3 when both are given
  --model3 a,b                fully adjusted; the highest tier given is the primary model that
                              drives the process plot, the equality test and the predictions
  --categorical a,b           treat these numeric columns as unordered categories
  --predictor-ref 'v=level;w=level'   reference level of a categorical predictor
                              (default: first level, numeric-aware)

Standard errors
  --se boot|nid|rank          boot (default): xy-pairs bootstrap, or the cluster bootstrap when
                              --cluster or a survey design is given; nid: Hendricks-Koenker
                              sandwich; rank: rank-inversion intervals (heteroskedasticity-robust).
                              nid and rank are for an unweighted, unclustered analysis only
  --n-boot N                  bootstrap replicates (default 500)
  --cluster NAME              cluster id column: cluster bootstrap (Hagemann 2017)

Complex survey design (weights AND a PSU; strata optional but never alone)
  --weights NAME --svy-psu NAME [--svy-strata NAME]
  --nest true|false           PSU ids nested in strata (default true)
  The weighted quantile regression uses the PSU as the bootstrap cluster. This is NOT a full
  design-based variance estimator and the drafted Methods says so.

Output
  --predict-at a,b,c          continuous exposure: values for the predicted quantiles (default
                              the 25th and 75th percentiles; a categorical exposure uses its levels)
  --labels PATH|'a=Label a;b=Label b'   reader-facing labels
  --digits N                  decimals for differences (default: chosen from the outcome's spread)
  --prefix NAME               output file prefix (default qreg)
  --alpha A                   two-sided alpha (default 0.05)
  --seed N                    random seed (default 20250813)
  --spec FILE                 replayable YAML; command-line values win
  --force                     run despite a blocking QC rule (QR-01, QR-04); recorded in the QC report
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "outcome", "exposure", "outdir", "tau", "tau-grid", "model1", "model2", "model3",
                 "categorical", "predictor-ref", "se", "n-boot", "cluster", "weights", "svy-strata",
                 "svy-psu", "nest", "predict-at", "labels", "digits", "prefix", "alpha", "seed", "spec",
                 "force", "help")

DEFAULT_GRID <- "0.1,0.25,0.5,0.75,0.9"

qr_read_spec <- function(path) {
  qr_require("yaml", "--spec")
  if (!file.exists(path)) .qr_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .qr_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  for (k in names(y)) {
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS || identical(flag, "spec")) {
      .qr_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --categorical VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cluster VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --digits VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --model1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model3 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-boot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --predict-at VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --predictor-ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tau VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tau-grid VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(qr_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .qr_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(qr_parse_args(qr_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "outcome", "exposure", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .qr_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}
chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

alpha <- .qr_num(chr_opt("alpha", "0.05"))
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  .qr_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
}
seed <- .qr_num(chr_opt("seed", "20250813"))
if (!is.finite(seed)) .qr_stop("MS_INVALID_PARAMETER", "--seed must be a number.")
digits_opt <- if (is.null(opt[["digits"]])) NULL else .qr_num(opt[["digits"]])
if (!is.null(digits_opt) && (!is.finite(digits_opt) || digits_opt < 0 || digits_opt > 8)) {
  .qr_stop("MS_INVALID_PARAMETER", "--digits must be between 0 and 8.")
}
n_boot <- .qr_num(chr_opt("n-boot", "500"))
if (!is.finite(n_boot) || n_boot < 20 || n_boot > 20000 || abs(n_boot - round(n_boot)) > 1e-9) {
  .qr_stop("MS_INVALID_PARAMETER", "--n-boot must be a whole number between 20 and 20000.")
}
n_boot <- as.integer(round(n_boot))
prefix <- chr_opt("prefix", "qreg")
outdir <- opt[["outdir"]]
force <- flag_on("force")

# ---- quantile levels
tau_explicit <- !is.null(opt[["tau"]])
tau_main_in <- if (tau_explicit) qr_parse_taus(opt[["tau"]], "--tau") else 0.5
taus <- tau_main_in
if (!is.null(opt[["tau-grid"]])) {
  grid <- qr_parse_taus(if (identical(toupper(opt[["tau-grid"]]), "TRUE")) DEFAULT_GRID else opt[["tau-grid"]], "--tau-grid")
  taus <- if (tau_explicit) sort(unique(c(tau_main_in, grid))) else grid
}
taus <- sort(unique(round(taus, 6)))
tau_main <- if (tau_explicit) tau_main_in[1] else if (any(abs(taus - 0.5) < 1e-9)) 0.5 else taus[1]
has_median <- any(abs(taus - 0.5) < 1e-9)

# ---- standard errors, cluster, survey
se <- chr_opt("se", "boot")
if (!se %in% c("boot", "nid", "rank")) .qr_stop("MS_INVALID_PARAMETER", "--se must be boot, nid or rank.")
svy_w <- !is.null(opt[["weights"]]); svy_s <- !is.null(opt[["svy-strata"]]); svy_p <- !is.null(opt[["svy-psu"]])
survey_on <- svy_w && svy_p
if ((svy_w || svy_s || svy_p) && !survey_on) {
  .qr_stop("MS_SURVEY_INCOMPLETE", paste0(
    "a survey design needs sampling weights AND a primary sampling unit: supply --weights and --svy-psu (and --svy-strata if the design is stratified). ",
    if (svy_s && !svy_p && !svy_w) "Strata alone cannot be bootstrapped because the resampling unit is the PSU. "
    else if (svy_w && !svy_p) "Weights without a PSU leave the bootstrap nothing to resample: add --svy-psu. "
    else if (svy_p && !svy_w) "A PSU without weights is a clustered analysis: use --cluster instead. " else ""))
}
cluster_on <- !is.null(opt[["cluster"]])
if (cluster_on && (survey_on || svy_s)) {
  .qr_stop("MS_INVALID_PARAMETER", "--cluster cannot be combined with --weights/--svy-psu/--svy-strata: under a survey design the PSU is the cluster.")
}
if ((survey_on || cluster_on) && !identical(se, "boot")) {
  .qr_stop("MS_INVALID_PARAMETER", sprintf(
    "--se %s cannot be used with %s: only the (cluster) bootstrap respects the clustering. Drop --se or use --se boot.",
    se, if (survey_on) "a survey design" else "--cluster"))
}
nest_on <- !identical(tolower(chr_opt("nest", "true")), "false")
predict_at <- NULL
if (!is.null(opt[["predict-at"]])) {
  predict_at <- .qr_num(qr_csv_list(opt[["predict-at"]]))
  if (!length(predict_at) || any(!is.finite(predict_at))) {
    .qr_stop("MS_INVALID_PARAMETER", "--predict-at must be a comma-separated list of numbers.")
  }
}

# ---- tiers
model1 <- qr_csv_list(chr_opt("model1", ""))
model2 <- if (!is.null(opt[["model2"]])) qr_csv_list(opt[["model2"]]) else NULL
model3 <- if (!is.null(opt[["model3"]])) qr_csv_list(opt[["model3"]]) else NULL
tier_covs <- list(model1 = model1)
if (!is.null(model2)) tier_covs$model2 <- model2
if (!is.null(model3)) tier_covs$model3 <- model3
tier_names <- names(tier_covs)
for (i in seq_along(tier_names)[-1]) {
  if (!all(tier_covs[[i - 1]] %in% tier_covs[[i]])) {
    .qr_stop("MS_INVALID_PARAMETER", sprintf(
      "the covariate tiers must be nested: every covariate of %s must also appear in %s (missing: %s).",
      tier_names[i - 1], tier_names[i], paste(setdiff(tier_covs[[i - 1]], tier_covs[[i]]), collapse = ", ")))
  }
}
if (any(vapply(tier_covs, function(v) opt[["exposure"]] %in% v, logical(1)))) {
  .qr_stop("MS_INVALID_PARAMETER", "the exposure must not be repeated in a covariate list.")
}
covars_all <- unique(unlist(tier_covs))
primary <- tier_names[length(tier_names)]
tier_text <- paste(sprintf("%s (%s)", sub("^model", "Model ", tier_names),
                           vapply(tier_covs, function(v) if (length(v)) paste(length(v), "covariate(s)") else "unadjusted",
                                  character(1))), collapse = ", ")

# packages: refuse before any scientific artifact exists
qr_require("quantreg", "quantile regression")
qr_require("ggplot2", "the figures")
if (survey_on) qr_require("survey", "the survey-weighted analysis")

ms_run_start(outdir, prefix, module = "quantile-regression")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"quantile-regression",outdir,prefix)
labels <- qr_read_labels(chr_opt("labels", ""))
dat <- qr_read_data(opt[["data"]])

spec <- list(outcome = opt[["outcome"]], exposure = opt[["exposure"]], covars = covars_all,
             categorical = qr_csv_list(chr_opt("categorical", "")),
             predictor_ref = qr_parse_kv(chr_opt("predictor-ref", ""), "--predictor-ref"),
             weights = opt[["weights"]], svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]],
             cluster = opt[["cluster"]], nest = nest_on)
prep <- qr_prepare(dat, spec)
if (prep$n_complete < 20) {
  .qr_stop("MS_EMPTY_DATA", sprintf("only %d participants have complete data on the outcome, exposure and covariates.", prep$n_complete))
}
if (survey_on) {
  bad <- vapply(c(spec$weights, spec$svy_strata, spec$svy_psu), function(cn) any(is.na(dat[[cn]])), logical(1))
  if (any(bad)) {
    .qr_stop("MS_SURVEY_INCOMPLETE", sprintf("missing values in the design column(s): %s. Design columns must be complete.",
                                             paste(names(bad)[bad], collapse = ", ")))
  }
}
dyy <- prep$data$qr_y[prep$cc]
tab_y <- table(dyy)
ties <- list(share = max(tab_y) / length(dyy), value = as.numeric(names(tab_y)[which.max(tab_y)]))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(outdir, "tables"); fig_dir <- file.path(outdir, "figures")
drf_dir <- file.path(outdir, "draft"); qc_dir <- file.path(outdir, "qc"); prov_dir <- file.path(outdir, "provenance")
for (dd in c(qc_dir, prov_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
pp <- function(dir, suffix) file.path(dir, sprintf("%s_%s", prefix, suffix))
w_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "NA")
w_txt <- function(x, path) writeLines(enc2utf8(x), path, useBytes = TRUE)
w_md_table <- function(tab, path, title = NULL, footnote = NULL) {
  render_md_table(tab$disp, title = title, footnote = footnote, path = path)
}

missing_labels <- character(0)
for (v in c(spec$outcome, spec$exposure, covars_all)) if (!v %in% names(labels)) missing_labels <- c(missing_labels, v)

res <- list(
  outcome = spec$outcome, exposure = spec$exposure, varmap = prep$varmap, taus = taus, tau_main = tau_main,
  has_median = has_median, n_input = prep$n_input, n_complete = prep$n_complete, alpha = alpha, seed = seed,
  survey = survey_on, cluster_on = cluster_on, has_strata = survey_on && !is.null(spec$svy_strata),
  force = force, labels = labels, missing_labels = missing_labels, tier_text = tier_text,
  primary = primary, se = se, n_boot = n_boot, ties = ties,
  n_distinct = length(unique(dyy)), predict_at = predict_at,
  weights_name = spec$weights, svy_psu_name = spec$svy_psu, cluster_name = spec$cluster,
  mean_name = if (survey_on) "Mean, weighted LS" else "Mean, OLS",
  se_label = switch(se, boot = if (survey_on || cluster_on) "cluster bootstrap SE" else "bootstrap SE",
                    nid = "nid SE", rank = "rank-inversion CI"))

# ------------------------------------------------------------ pre-fit QC ----

qc_pre <- qr_run_qc(res, stage = "pre")
if (qr_qc_blocking(qc_pre)) {
  w_csv(qc_pre, pp(qc_dir, "qc.csv"))
  w_txt(qr_qc_markdown(qc_pre), pp(qc_dir, "qc.md"))
  b <- qc_pre[qc_pre$triggered & qc_pre$blocking, , drop = FALSE]
  .qr_stop("MS_QC_BLOCKED", sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}
for (dd in c(tab_dir, fig_dir, drf_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------- estimation ---

full <- prep$data
dom <- NULL
if (survey_on) {
  design <- build_design(full, weights = spec$weights, svy_strata = spec$svy_strata, svy_psu = spec$svy_psu,
                         svy_nest = nest_on)
  dom <- safe_domain(design, complete_vars = c("qr_y", prep$varmap$id),
                     expr = sprintf("`%s` > 0", spec$weights))
  d <- dom$variables
  if (nrow(d) != prep$n_complete) {
    .qr_stop("MS_MODEL_FAILED", sprintf("internal check failed: the survey domain holds %d rows but %d participants are complete.",
                                         nrow(d), prep$n_complete))
  }
} else {
  d <- full[prep$cc, , drop = FALSE]
}
weighted <- survey_on
cl_vec <- if (survey_on || cluster_on) d$qr_cl else NULL
res$n_clusters <- if (!is.null(cl_vec)) length(unique(cl_vec)) else NA_integer_
res$n_strata <- if (survey_on && !is.null(spec$svy_strata)) length(unique(d[[spec$svy_strata]])) else NA_integer_

ids_of <- function(vars) prep$varmap$id[match(c(spec$exposure, vars), prep$varmap$var)]
res$tiers <- list(); res$ols <- list(); solver_notes <- character(0)
fit_store <- list()
for (tn in tier_names) {
  vars <- c(spec$exposure, tier_covs[[tn]])
  fml <- qr_formula(ids_of(tier_covs[[tn]]))
  recs <- list(); infs <- list(); rows <- list()
  for (j in seq_along(taus)) {
    rec <- qr_fit_rq(fml, d, taus[j], weighted = weighted)
    inf <- qr_inference(rec, se = se, n_boot = n_boot, cluster = cl_vec, alpha = alpha, seed = seed,
                        keep_boot = identical(tn, primary) && identical(se, "boot"))
    solver_notes <- c(solver_notes, rec$notes, inf$notes)
    recs[[j]] <- rec; infs[[j]] <- inf
    rows[[j]] <- qr_tidy(inf$table, prep$varmap, tn, taus[j], "quantile")
  }
  ols <- qr_fit_ols(fml, d, weighted = weighted && !survey_on, cluster = if (cluster_on) cl_vec else NULL,
                    design = dom, alpha = alpha)
  res$ols[[tn]] <- ols
  res$tiers[[tn]] <- list(vars = vars, formula = fml, tidy = do.call(rbind, rows),
                          ols_tidy = qr_tidy(ols$table, prep$varmap, tn, NA_real_, "mean"),
                          hash = qr_hash(list(vars = vars, n = prep$n_complete, taus = taus)))
  fit_store[[tn]] <- list(recs = recs, infs = infs)
}
prim <- res$tiers[[primary]]; prim_fit <- fit_store[[primary]]
ms_content_fitted_levels(prim_fit$recs[[1]]$fit,prep$varmap)
res$tidy_all <- qr_tidy_all(res)

# ---- equality of the exposure coefficient across tau (primary tier) ----------
betas <- lapply(prim_fit$recs, function(r) r$beta)
eid <- prep$varmap$id[match(spec$exposure, prep$varmap$var)]
cn_all <- names(betas[[1]])
exp_cols <- which(substr(cn_all, 1, 6) == eid)
slope_cols <- which(cn_all != "(Intercept)")
res$exposure_coefs <- cn_all[exp_cols]
res$equality <- NULL
if (length(taus) >= 2) {
  Blist <- lapply(prim_fit$infs, function(x) x$B)
  if (any(vapply(Blist, is.null, logical(1)))) {
    # nid / rank: draw the bootstrap replicates for the test only (common random numbers)
    Blist <- lapply(prim_fit$recs, function(r)
      qr_inference(r, se = "boot", n_boot = n_boot, cluster = cl_vec, alpha = alpha, seed = seed, keep_boot = TRUE)$B)
  }
  eq_exp <- qr_equality_wald(betas, Blist, exp_cols)
  eq_all <- qr_equality_wald(betas, Blist, slope_cols)
  an <- if (!survey_on && !cluster_on) qr_equality_anova(prim$formula, d, taus) else NULL
  if (!is.null(an)) solver_notes <- c(solver_notes, an$warnings)
  ex_t <- res$tidy_all[res$tidy_all$exposure & res$tidy_all$tier == primary & res$tidy_all$stat == "quantile", , drop = FALSE]
  tau_at_max <- ex_t$tau[which.max(abs(ex_t$est))]
  res$equality <- list(exposure = eq_exp, all = eq_all, anova = an,
                       understates = isTRUE(abs(tau_at_max - 0.5) > 1e-9))
}

# ---- quantile crossing (primary tier, every analysed row) --------------------
res$crossing <- NULL
if (length(taus) >= 2) {
  Xm <- stats::model.matrix(prim$formula, d)
  Bm <- do.call(cbind, betas)
  Fm <- Xm %*% Bm
  dif <- Fm[, -1, drop = FALSE] - Fm[, -ncol(Fm), drop = FALSE]
  res$crossing <- list(n = nrow(Xm), n_cross = sum(apply(dif < -1e-8, 1, any)))
}

# ---- predicted quantiles --------------------------------------------------------
ids_primary <- ids_of(tier_covs[[primary]])
sc <- qr_scenarios(prep, spec, d, predict_at = predict_at, weights = if (survey_on) d$qr_w else NULL)
Xs <- qr_scenario_matrix(sc$newdata, ids_primary)
prl <- list()
for (j in seq_along(taus)) {
  q <- qr_predict_quantile(prim_fit$recs[[j]]$beta, prim_fit$infs[[j]]$V, Xs, alpha, prim_fit$infs[[j]]$df)
  q$scenario_label <- sc$labels; q$tau <- taus[j]
  prl[[j]] <- q
}
pr <- do.call(rbind, prl)
if (!identical(prep$varmap$type[match(spec$exposure, prep$varmap$var)], "continuous")) {
  pr$scenario_label <- sprintf("%s = %s", qr_label(labels, spec$exposure), pr$scenario_label)
  sc$labels <- sprintf("%s = %s", qr_label(labels, spec$exposure), sc$labels)
} else if (!is.null(predict_at)) {
  pr$scenario_label <- sprintf("%s = %s", qr_label(labels, spec$exposure), pr$scenario_label)
  sc$labels <- sprintf("%s = %s", qr_label(labels, spec$exposure), sc$labels)
}
shown <- if (nrow(Xs) > 2) tau_main else sort(unique(c(min(taus), tau_main, max(taus))))
res$pred <- list(table = pr, labels = sc$labels, taus_shown = shown)

# ---- outcome summary --------------------------------------------------------------
yv <- d$qr_y; wv <- if (survey_on) d$qr_w else rep(1, length(yv))
mu <- stats::weighted.mean(yv, wv)
res$outcome_summary <- list(
  n = length(yv), mean = mu, sd = sqrt(sum(wv * (yv - mu)^2) / sum(wv) * length(yv) / (length(yv) - 1)),
  min = min(yv), max = max(yv),
  median = qr_wquantile(yv, wv, 0.5), q25 = qr_wquantile(yv, wv, 0.25), q75 = qr_wquantile(yv, wv, 0.75),
  quantiles = stats::setNames(qr_wquantile(yv, wv, taus), format(taus, trim = TRUE)))
res$digits <- if (is.null(digits_opt)) qr_auto_digits(yv) else as.integer(digits_opt)
digits <- res$digits
res$solver_notes <- unique(solver_notes)

# ------------------------------------------------------------------ QC ------

# ---- QR-12: degenerate LP-vertex solution (needs the fitted coefficients)
ycol <- d$qr_y
y_is_int <- all(abs(ycol - round(ycol)) < QR_DEGEN_TOL)
res$degeneracy <- list(
  n_distinct = length(unique(ycol)), y_integer = y_is_int,
  tiers = stats::setNames(lapply(tier_names, function(tn) {
    fs <- fit_store[[tn]]
    cn_t <- names(fs$recs[[1]]$beta)
    qr_degeneracy_tier(lapply(fs$recs, function(r) r$beta),
                       lapply(fs$infs, function(x) stats::setNames(x$table$se, x$table$coef)),
                       cn_t[substr(cn_t, 1, 6) == eid], taus, y_is_int, length(unique(ycol)))
  }), tier_names))

qc <- qr_run_qc(res, stage = "all")
if (qr_qc_blocking(qc)) {
  # post-fit block: keep the QC record only, no table, figure or draft
  w_csv(qc, pp(qc_dir, "qc.csv"))
  w_txt(qr_qc_markdown(qc), pp(qc_dir, "qc.md"))
  for (dd in c(tab_dir, fig_dir, drf_dir)) if (dir.exists(dd) && !length(list.files(dd))) unlink(dd, recursive = TRUE)
  b <- qc[qc$triggered & qc$blocking, , drop = FALSE]
  .qr_stop("MS_QC_BLOCKED", sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}

# ---------------------------------------------------------------- tables -----

out_lab <- qr_label(labels, spec$outcome)
osum <- qr_table_outcome(res, digits)
w_csv(osum$csv, pp(tab_dir, "outcome_summary.csv"))
w_md_table(osum, pp(tab_dir, "outcome_summary.md"),
           title = sprintf("Table. Distribution of %s among the %s analysed participants", out_lab, format(prep$n_complete, big.mark = ",")),
           footnote = if (survey_on) "Mean, standard deviation and quantiles are weighted by the sampling weights." else NULL)
tc <- qr_table_coef(res, digits)
w_csv(tc$csv, pp(tab_dir, "coef_primary.csv"))
w_md_table(tc, pp(tab_dir, "coef_primary.md"),
           title = sprintf("Table. Differences in conditional quantiles of %s by predictor (%s)", out_lab, sub("^model", "Model ", primary)),
           footnote = c(sprintf("Each cell is the difference in the stated conditional quantile of the outcome (outcome units) per 1-unit increase of a continuous predictor, or versus the reference level; %s%% CI. %s = difference in the mean from the least-squares reference fit.",
                                qr_ci_pct(alpha), res$mean_name),
                        sprintf("All models were fitted to the same %s participants with complete data on every variable.", format(prep$n_complete, big.mark = ",")),
                        switch(se, boot = if (survey_on || cluster_on) sprintf("Wald intervals from a cluster bootstrap (%d replicates, %d clusters).", n_boot, res$n_clusters)
                                          else sprintf("Wald intervals from an xy-pairs bootstrap (%d replicates).", n_boot),
                               nid = "Wald (t) intervals from the nid sandwich covariance.",
                               rank = "Rank-inversion intervals; P values are the Wald P implied by the interval half-width."),
                        if (survey_on) "Weighted estimator with PSU-cluster bootstrap standard errors; not a full design-based variance."))
te <- qr_table_exposure(res, digits)
w_csv(te$csv, pp(tab_dir, "exposure_by_model.csv"))
w_md_table(te, pp(tab_dir, "exposure_by_model.md"),
           title = sprintf("Table. Exposure coefficient by covariate tier: %s", qr_label(labels, spec$exposure)),
           footnote = sprintf("Models: %s. Differences are in outcome units.", paste(.qr_tier_text(res), collapse = "; ")))
tq <- qr_table_equality(res)
if (!is.null(tq)) {
  w_csv(tq$csv, pp(tab_dir, "equality_test.csv"))
  w_md_table(tq, pp(tab_dir, "equality_test.md"),
             title = "Table. Tests of equality of coefficients across the quantile levels",
             footnote = c(sprintf("QR-02 uses the P value of the exposure row of the primary bootstrap Wald test (alpha = %s).", format(alpha, scientific = FALSE)),
                          "Bootstrap Wald statistics are chi-square; Koenker-Bassett statistics are F. anova.rq cannot account for weights or clustering, so it is shown only for unweighted, unclustered analyses."))
}
tp <- qr_table_pred(res, digits)
w_csv(tp$csv, pp(tab_dir, "predicted_quantiles.csv"))
w_md_table(tp, pp(tab_dir, "predicted_quantiles.md"),
           title = sprintf("Table. Predicted conditional quantiles of %s", out_lab),
           footnote = qr_pred_footnote(res))
et <- qr_effect_table(res)
ms_flow_effects(et, prep$n_input, "participants")
w_csv(et, pp(tab_dir, "effect_table.csv"))

# --------------------------------------------------------------- figures -----

figs <- character(0)
fig_proc <- pp(fig_dir, "process.png")
if (length(taus) >= 2) {
  ok_f <- tryCatch({ qr_fig_process(res, fig_proc); TRUE }, error = function(e) {
    warning(sprintf("MS_FIGURE_FAILED: the quantile process plot could not be drawn (%s).", conditionMessage(e)), call. = FALSE)
    FALSE })
  if (isTRUE(ok_f) && file.exists(fig_proc)) figs <- c(figs, "process")
}

# ---------------------------------------------------------------- drafts -----

w_txt(qr_draft_methods(res, digits), pp(drf_dir, "methods.md"))
w_txt(qr_draft_results(res, digits), pp(drf_dir, "results.md"))

# ------------------------------------------------------------------- QC ------

w_csv(qc, pp(qc_dir, "qc.csv"))
w_txt(qr_qc_markdown(qc), pp(qc_dir, "qc.md"))
diag <- data.frame(
  item = c("primary_tier", "taus", "tau_main", "se_method", "n_boot", "n_complete", "n_input", "n_clusters",
           "equality_exposure_chi2", "equality_exposure_df", "equality_exposure_p", "equality_anova_exposure_p",
           "quantile_crossing_rows", "solver_notes", "alpha", "seed", "digits", "quantreg_version"),
  value = c(primary, paste(format(taus, trim = TRUE), collapse = ","), format(tau_main), se, if (se == "boot") n_boot else "NA",
            prep$n_complete, prep$n_input, res$n_clusters %||% "NA",
            if (is.null(res$equality)) "NA" else sprintf("%.4g", res$equality$exposure$chi2),
            if (is.null(res$equality)) "NA" else res$equality$exposure$df,
            if (is.null(res$equality)) "NA" else sprintf("%.4g", res$equality$exposure$p_value),
            if (is.null(res$equality) || !isTRUE(res$equality$anova$ok)) "NA" else {
              pe <- res$equality$anova$per[res$equality$anova$per$coef %in% res$exposure_coefs, , drop = FALSE]
              sprintf("%.4g", min(pe$p_value))
            },
            if (is.null(res$crossing)) "NA" else res$crossing$n_cross,
            if (length(res$solver_notes)) paste(res$solver_notes, collapse = " | ") else "none",
            alpha, seed, digits, as.character(utils::packageVersion("quantreg"))),
  stringsAsFactors = FALSE)
w_csv(diag, pp(qc_dir, "diagnostics.csv"))

# ------------------------------------------------------------ provenance -----

ex_prov <- res$tidy_all[res$tidy_all$exposure & res$tidy_all$tier == primary,
                        c("stat", "tau", "level", "est", "se", "ci_low", "ci_high", "p_value")]
prov <- list(
  module = "quantile-regression", primary_tier = primary, tiers = tier_names, taus = taus, tau_main = tau_main,
  se_method = se, n_boot = if (se == "boot") n_boot else NULL, n_complete = prep$n_complete, n_input = prep$n_input,
  survey = survey_on, cluster = cluster_on, n_clusters = if (is.finite(res$n_clusters)) res$n_clusters else NULL,
  equality_exposure = if (is.null(res$equality)) NULL else res$equality$exposure[c("chi2", "df", "p_value")],
  exposure_estimates = ex_prov, qc = qc[, c("code", "status", "triggered", "blocking")], figures = figs,
  alpha = alpha, seed = seed, input_file = opt[["data"]], r_version = as.character(getRversion()),
  quantreg_version = as.character(utils::packageVersion("quantreg")),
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
cat(sprintf("quantile-regression: %d quantile level(s), %s standard errors. %d table file(s), %d figure(s), %d QC flag(s).\n",
            length(taus), res$se_label, length(list.files(tab_dir)), length(figs), n_warn))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
