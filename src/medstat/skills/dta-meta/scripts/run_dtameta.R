#!/usr/bin/env Rscript
# run_dtameta.R -- one-command workflow for a diagnostic test accuracy
# meta-analysis: bivariate random-effects model (Reitsma 2005; exact binomial
# GLMM of Chu and Cole 2006 as the always-run cross-check or fallback), pooled
# sensitivity and specificity, likelihood ratios and diagnostic odds ratio,
# HSROC curve with confidence and prediction regions, paired forest plot,
# threshold-effect check, one-covariate meta-regression, an effect table and
# drafted Methods/Results.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 1).
#
#   Rscript run_dtameta.R --data studies.csv --outdir out \
#     --labels "index_test=Rapid antigen test;target_condition=influenza"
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
  source(file.path(here, "dtameta_core.R"))
  source(file.path(here, "dtameta_qc.R"))
  source(file.path(here, "dtameta_report.R"))
}))

USAGE <- "
Diagnostic test accuracy meta-analysis (medstat / dta-meta skill)

  Bivariate random-effects model (Reitsma 2005) for one index test: pooled sensitivity
  and specificity with their between-study correlation, likelihood ratios, diagnostic
  odds ratio, HSROC curve with 95% confidence and prediction regions, paired forest
  plot, threshold-effect check and an optional one-covariate meta-regression.

Required
  --data PATH                 CSV or RDS, one row per study with columns
                              study, tp, fp, fn, tn (optional: year, threshold, and the
                              --covariate column)
  --outdir PATH               output directory

Model
  --engine auto|glmer|mada    auto (default) = mada::reitsma() when mada is installed, else
                              the exact binomial GLMM lme4::glmer(); the other engine is run
                              as a cross-check whenever it is available (glmer always is)
  --covariate NAME            one BINARY study-level column added to the sensitivity and the
                              specificity equation (meta-regression)

Output and inference
  --labels PATH|'a=Label a;b=Label b'   reader-facing labels; the keys index_test and
                              target_condition name the test and the condition in the
                              drafted prose, other keys label --covariate
  --nsim N                    parametric draws for the likelihood-ratio and diagnostic odds
                              ratio intervals (default 1000, uses --seed)
  --digits N                  decimals in tables and prose (default 2)
  --prefix NAME               output file prefix (default dtameta)
  --alpha A                   two-sided alpha (default 0.05)
  --seed N                    random seed (default 20250813)
  --spec FILE                 replayable YAML; command-line values win
  --force                     run despite a blocking QC rule (DM-01, fewer than 4 studies);
                              recorded in the QC report
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "outdir", "engine", "covariate", "labels", "nsim", "digits", "prefix",
                 "alpha", "seed", "spec", "force", "help")

dm_read_spec <- function(path) {
  dm_require("yaml", "--spec")
  if (!file.exists(path)) .dm_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .dm_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  for (k in names(y)) {
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS || identical(flag, "spec")) {
      .dm_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariate VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --digits VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --nsim VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(dm_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .dm_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(dm_parse_args(dm_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .dm_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}
chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")

alpha <- .dm_num(chr_opt("alpha", "0.05"))
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  .dm_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
}
seed <- .dm_num(chr_opt("seed", "20250813"))
if (!is.finite(seed)) .dm_stop("MS_INVALID_PARAMETER", "--seed must be a number.")
seed <- as.integer(round(seed))
digits <- .dm_num(chr_opt("digits", "2"))
if (!is.finite(digits) || digits < 0 || digits > 6) .dm_stop("MS_INVALID_PARAMETER", "--digits must be between 0 and 6.")
nsim <- .dm_num(chr_opt("nsim", "1000"))
if (!is.finite(nsim) || nsim < 200 || nsim > 1e5) .dm_stop("MS_INVALID_PARAMETER", "--nsim must be between 200 and 100000.")
nsim <- as.integer(round(nsim))
prefix <- chr_opt("prefix", "dtameta")
outdir <- opt[["outdir"]]
force <- flag_on("force")
engine_opt <- chr_opt("engine", "auto")
if (!engine_opt %in% c("auto", "glmer", "mada")) .dm_stop("MS_INVALID_PARAMETER", "--engine must be auto, glmer or mada.")
covariate <- opt[["covariate"]]

# packages: refuse before any scientific artifact (or any output directory) exists
dm_require(c("lme4", "ggplot2"), "the bivariate model and the figures")
if (identical(engine_opt, "mada")) dm_require("mada", "--engine mada")
mada_ok <- dm_pkg_ok("mada")
engine <- if (identical(engine_opt, "auto")) (if (mada_ok) "mada" else "glmer") else engine_opt
engine_reason <- if (identical(engine, "glmer")) {
  if (identical(engine_opt, "glmer")) "--engine glmer was requested" else "it is not installed in this R"
} else NULL
second <- if (identical(engine, "mada")) "glmer" else if (mada_ok) "mada" else NULL

ms_run_start(outdir, prefix, module = "dta-meta")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"dta-meta",outdir,prefix)
labels <- dm_read_labels(chr_opt("labels", ""))
dat <- dm_read_data(opt[["data"]])
prep <- dm_prepare(dat, covariate)
d <- prep$data
K <- nrow(d)

cov_groups <- NULL; n_cov_missing <- 0L; n_metareg <- 0L
if (!is.null(covariate)) {
  cv_lv <- unique(stats::na.omit(d$covariate))
  if (length(cv_lv) != 2) {
    .dm_stop("MS_INVALID_PARAMETER", sprintf(
      "--covariate must be binary: '%s' has %d distinct non-missing value(s) (%s). Recode it to exactly two groups.",
      covariate, length(cv_lv), paste(utils::head(cv_lv, 6), collapse = ", ")))
  }
  cov_groups <- table(d$covariate[!is.na(d$covariate)])
  cov_groups <- stats::setNames(as.integer(cov_groups), names(cov_groups))
  n_cov_missing <- sum(is.na(d$covariate)); n_metareg <- sum(cov_groups)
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

res <- list(
  data = d, n_studies = K, n_participants = sum(d$n), n_diseased = sum(d$n_dis),
  duplicated_names = prep$duplicated_names, covariate = covariate, cov_groups = cov_groups,
  n_covariate_missing = n_cov_missing, n_metareg = n_metareg, labels = labels,
  alpha = alpha, seed = seed, force = force, engine_primary = engine, engine_reason = engine_reason,
  spec_hash = dm_hash(list(n = K, covariate = covariate, engine = engine)))

# ------------------------------------------------------------ pre-fit QC ----

qc_pre <- dm_run_qc(res, stage = "pre")
if (dm_qc_blocking(qc_pre)) {
  w_csv(qc_pre, pp(qc_dir, "qc.csv"))
  w_txt(dm_qc_markdown(qc_pre), pp(qc_dir, "qc.md"))
  b <- qc_pre[qc_pre$triggered & qc_pre$blocking, , drop = FALSE]
  .dm_stop("MS_QC_BLOCKED", sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}
if (K < 3) {
  .dm_stop("MS_QC_BLOCKED", sprintf("only %d stud%s: even with --force a bivariate model needs at least 3 studies.", K, if (K == 1) "y" else "ies"))
}

# -------------------------------------------------------------- estimation ---

fit <- dm_fit(engine, d)
res$fit_primary <- fit
res$pooled <- dm_pooled(fit, alpha, nsim, seed)

res$engine_check <- NULL; res$check_reason <- NULL
if (is.null(second)) {
  res$check_reason <- "the mada package is not installed"
} else {
  f2 <- tryCatch(dm_fit(second, d), error = function(e) e)
  if (inherits(f2, "error")) {
    res$check_reason <- sprintf("the %s cross-check fit failed (%s)", second, conditionMessage(f2))
  } else {
    res$fit_second <- f2
    res$engine_check <- list(primary = if (engine == "mada") "mada::reitsma" else "lme4::glmer",
                             second = if (second == "mada") "mada::reitsma" else "lme4::glmer",
                             max_abs = max(abs(fit$beta[c("se", "sp")] - f2$beta[c("se", "sp")])), tol = 0.05)
  }
}

res$study_table <- dm_study_table(d, alpha)
res$threshold <- dm_threshold(res$study_table, d, 0.6)
res$fpr_range <- range(1 - res$study_table$spec)
res$curve <- dm_sroc_curve(res$pooled, res$fpr_range)

res$metareg <- NULL; res$mr_engine_diff <- NA_real_
if (!is.null(covariate)) {
  res$metareg <- dm_metareg(d, covariate, engine, alpha, nsim, seed)
  if (!is.null(second)) {
    m2 <- tryCatch(dm_metareg(d, covariate, second, alpha, nsim, seed), error = function(e) NULL)
    if (!is.null(m2)) res$mr_engine_diff <- max(abs(res$metareg$coefs$log_or - m2$coefs$log_or))
  }
}
res$digits <- digits

# ------------------------------------------------------------------ QC ------

qc <- dm_run_qc(res, stage = "all")
res$qc <- qc

# ---------------------------------------------------------------- tables -----

pooled_t <- dm_table_pooled(res, digits)
w_csv(pooled_t$csv, pp(tab_dir, "pooled.csv"))
w_md_table(pooled_t, pp(tab_dir, "pooled.md"),
           title = sprintf("Table. Pooled accuracy of %s from the bivariate random-effects model (%d studies)", .dm_test_lab(res), K),
           footnote = c(sprintf("Engine: %s. Likelihood ratios and the diagnostic odds ratio are derived from the pooled sensitivity and specificity; intervals from %d parametric draws (seed %d). Prediction intervals are marginal and cover a new study.",
                                .dm_engine_name(engine), nsim, seed)))
var_t <- dm_table_variance(res, digits)
w_csv(var_t$csv, pp(tab_dir, "variance_components.csv"))
w_md_table(var_t, pp(tab_dir, "variance_components.md"),
           title = "Table. Between-study variance components and HSROC-equivalent parameters",
           footnote = "Variances and the correlation are on the logit scale. I-squared is not reported: it is not appropriate for diagnostic accuracy data (DM-07). HSROC-equivalent parameters follow Harbord et al. (2007).")
st_t <- dm_table_studies(res, digits)
w_csv(st_t$csv, pp(tab_dir, "studies.csv"))
w_md_table(st_t, pp(tab_dir, "studies.md"), title = "Table. Study-level counts, sensitivity and specificity",
           footnote = if (any(res$study_table$continuity_corrected)) "Studies with a zero cell are displayed with 0.5 added to each cell; the model itself uses the exact counts (DM-03)." else NULL)
th_t <- dm_table_threshold(res, digits)
w_csv(th_t$csv, pp(tab_dir, "threshold_effect.csv"))
w_md_table(th_t, pp(tab_dir, "threshold_effect.md"), title = "Table. Threshold-effect check",
           footnote = sprintf("Spearman rank correlation across studies; an absolute value above %.1f flags a threshold effect (DM-02).", res$threshold$cutoff))
mr_t <- dm_table_metareg(res, digits)
if (!is.null(mr_t)) {
  w_csv(mr_t$csv, pp(tab_dir, "metaregression.csv"))
  w_md_table(mr_t, pp(tab_dir, "metaregression.md"),
             title = sprintf("Table. Meta-regression on %s (covariate added to both equations)", dm_label(labels, covariate)),
             footnote = c(sprintf("Odds ratios compare the group '%s' with the reference group '%s' on the odds of a positive result among the diseased (sensitivity) or a negative result among the non-diseased (specificity). Joint Wald test of both coefficients: %s.",
                                  res$metareg$other, res$metareg$ref, .dm_p(res$metareg$p_joint)),
                          sprintf("%d stud%s used (%d with the reference group, %d with the comparison group).", res$metareg$n_studies,
                                  if (res$metareg$n_studies == 1) "y" else "ies", res$metareg$n_ref, res$metareg$n_other)))
}
et <- dm_effect_table(res)
ms_flow_counts(nrow(dat), K, "study_set", unit = "studies")
ms_flow_effects(et, sum(d$n), "participants in supplied study 2x2 tables")
w_csv(et, pp(tab_dir, "effect_table.csv"))

# --------------------------------------------------------------- figures -----

figs <- character(0)
fig_sroc <- pp(fig_dir, "sroc.png")
invisible(tryCatch(dm_fig_sroc(res, fig_sroc), error = function(e) {
  warning(sprintf("MS_FIGURE_FAILED: the SROC figure could not be drawn (%s).", conditionMessage(e)), call. = FALSE); NULL }))
if (file.exists(fig_sroc)) figs <- c(figs, "sroc")
fig_forest <- pp(fig_dir, "forest.png")
invisible(tryCatch(dm_fig_forest(res, fig_forest, digits), error = function(e) {
  warning(sprintf("MS_FIGURE_FAILED: the forest plot could not be drawn (%s).", conditionMessage(e)), call. = FALSE); NULL }))
if (file.exists(fig_forest)) figs <- c(figs, "forest")

# ---------------------------------------------------------------- drafts -----

meth <- dm_draft_methods(res, digits)
resu <- dm_draft_results(res, digits)
w_txt(c("# Methods (draft)", "", paste0(meth, collapse = "\n\n")), pp(drf_dir, "methods.md"))
w_txt(c("# Results (draft)", "", paste0(resu, collapse = "\n\n")), pp(drf_dir, "results.md"))

# ------------------------------------------------------------------- QC ------

w_csv(qc, pp(qc_dir, "qc.csv"))
w_txt(dm_qc_markdown(qc), pp(qc_dir, "qc.md"))
diag <- data.frame(
  item = c("primary_engine", "second_engine", "engine_max_abs_logit_diff", "metareg_engine_max_abs_log_or_diff",
           "n_studies", "n_participants", "n_diseased", "primary_converged", "primary_singular", "primary_warnings",
           "spearman_rho", "threshold_flagged", "zero_cell_studies", "nsim", "alpha", "seed"),
  value = c(engine, if (is.null(res$engine_check)) "none" else res$engine_check$second,
            if (is.null(res$engine_check)) "NA" else sprintf("%.4f", res$engine_check$max_abs),
            if (is.finite(res$mr_engine_diff)) sprintf("%.4f", res$mr_engine_diff) else "NA",
            K, res$n_participants, res$n_diseased, fit$converged, fit$singular,
            if (length(fit$warnings)) paste(fit$warnings, collapse = " | ") else "none",
            if (is.finite(res$threshold$rho)) sprintf("%.4f", res$threshold$rho) else "NA", res$threshold$flagged,
            sum(d$zero_cell), nsim, alpha, seed), stringsAsFactors = FALSE)
w_csv(diag, pp(qc_dir, "diagnostics.csv"))

# ------------------------------------------------------------ provenance -----

p <- res$pooled
prov <- list(
  module = "dta-meta", engine = engine, second_engine = res$engine_check, n_studies = K,
  n_participants = res$n_participants, n_diseased = res$n_diseased, alpha = alpha, seed = seed, nsim = nsim,
  pooled = list(sensitivity = p$sens, sensitivity_ci = p$sens_ci, specificity = p$spec, specificity_ci = p$spec_ci,
                lr_pos = p$lr_pos, lr_pos_ci = p$lr_pos_ci, lr_neg = p$lr_neg, lr_neg_ci = p$lr_neg_ci,
                dor = p$dor, dor_ci = p$dor_ci, tau2_sens = p$tau2_sens, tau2_spec = p$tau2_spec, rho = p$rho,
                logit_sens = p$logit_sens, logit_spec = p$logit_spec),
  threshold = list(rho = res$threshold$rho, p = res$threshold$p, flagged = res$threshold$flagged),
  covariate = covariate, qc = qc[, c("code", "status", "triggered", "blocking")], figures = figs,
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

n_warn <- sum(qc$triggered & qc$status == "warn")
cat(sprintf("dta-meta: bivariate model complete (%s, %d studies). %d table file(s), %d figure(s), %d QC flag(s).\n",
            engine, K, length(list.files(tab_dir)), length(figs), n_warn))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
