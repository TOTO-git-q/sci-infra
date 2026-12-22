#!/usr/bin/env Rscript
# run_corrstruct.R -- one-command workflow for scale reliability and
# correlation structure of an item or biomarker set: Cronbach's alpha with
# Feldt / bootstrap intervals, McDonald's omega, split-half, a correlation
# heatmap, a partial-correlation network, PCA with parallel analysis, optional
# EFA with KMO and Bartlett gates, the one-common-axis versus several-domains
# comparison, an effect table and drafted Methods/Results.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
#   Rscript run_corrstruct.R --data scale.csv --items q1,q2,q3,q4,q5,q6 \
#     --reverse-items q3 --labels "q1=Item 1;q2=Item 2" --outdir out
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  # Only the estimation kernel is sourced up front: every argument and data
  # refusal below then fires before the (slower) shared helpers load.
  source(file.path(here, "corrstruct_core.R"))
}))

USAGE <- "
Scale reliability and correlation structure (medstat / corr-structure skill)

  reliability -- Cronbach's alpha (Feldt / bootstrap interval), McDonald's omega, split-half,
                 item-total statistics, alpha if item deleted
  structure   -- correlation matrix heatmap, partial-correlation network, PCA with parallel
                 analysis, KMO and Bartlett, optional EFA, one common axis versus several domains

Required
  --data PATH                 CSV or RDS, one row per participant
  --items a,b,c               the item or biomarker columns (at least three, numeric); the
                              word all-numeric takes every numeric column that is not a
                              survey design column
  --outdir PATH               output directory

Route and scoring
  --mode reliability|structure|both   (default both)
  --reverse-items a,b         reverse-score these items as (max + min) - x; never automatic
  --scale-range lo,hi         the instrument range used by the reversal (default: observed
                              range of each reversed item)
  --missing listwise|pairwise (default listwise)

Structure route
  --method pearson|spearman   correlation type (default pearson)
  --order hclust|given        heatmap and table order (default hclust: average linkage on 1 - |r|)
  --efa                       fit an exploratory factor analysis (KMO below 0.5 blocks it)
  --fa-method ml|minres       factor extraction (default ml)
  --rotation oblimin|varimax  factor rotation (default oblimin)
  --n-factors N               number of components / factors (default: parallel analysis)
  --pa-iter N                 simulated datasets for parallel analysis (default 100)
  --network-min R             smallest |partial r| drawn as an edge (default 0.10)

Reliability route
  --alpha-ci feldt|bootstrap  interval behind the headline alpha (default feldt)
  --boot N                    bootstrap resamples for alpha and omega intervals (default 500;
                              0 skips the bootstrap)
  --omega-groups N            number of group factors for omega (default: parallel analysis)

Complex survey design (all three or none)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false           PSU nested in strata (default true)

Output and inference
  --labels PATH|'a=Label a;b=Label b'   reader-facing labels
  --prefix NAME               output file prefix (default corrstruct)
  --alpha A                   two-sided alpha for intervals and tests (default 0.05)
  --seed N                    random seed (default 20250813)
  --spec FILE                 replayable YAML; command-line values win
  --force                     run despite a blocking QC rule (CS-03); recorded in the QC report
  --help                      this message
"

KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "items", "outdir", "mode", "reverse-items", "scale-range", "missing", "method", "order",
                 "efa", "fa-method", "rotation", "n-factors", "pa-iter", "network-min", "alpha-ci", "boot",
                 "omega-groups", "weights", "svy-strata", "svy-psu", "nest", "labels", "prefix", "alpha",
                 "seed", "spec", "force", "help")

cs_read_spec <- function(path) {
  cs_require("yaml", "--spec")
  if (!file.exists(path)) .cs_stop("MS_FILE_NOT_FOUND", path)
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  body <- sub("#.*$", "", raw)
  if (any(grepl("(^|\\s)[&*][A-Za-z0-9_]", body)) || any(grepl("!!", body, fixed = TRUE)) ||
      any(grepl("<<\\s*:", body)) || any(grepl("!include|\\$\\(|`", body))) {
    .cs_stop("MS_INVALID_PARAMETER",
             "--spec rejects YAML anchors, aliases, tags, merge keys, includes and executable expressions.")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  for (k in names(y)) {
    flag <- gsub("_", "-", k)
    if (!flag %in% KNOWN_FLAGS || identical(flag, "spec")) {
      .cs_stop("MS_INVALID_PARAMETER", sprintf("--spec contains an unknown key '%s'.", k))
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
  for (key in c("efa","force")) {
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
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --alpha-ci VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --boot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --efa true|false  Explicit value; a bare switch means true.\n  --fa-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --items VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --missing VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mode VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-factors VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --network-min VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --omega-groups VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pa-iter VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reverse-items VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rotation VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --scale-range VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(cs_parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
unknown <- setdiff(names(opt_cli), KNOWN_FLAGS)
if (length(unknown)) {
  cat(USAGE)
  .cs_stop("MS_INVALID_PARAMETER", sprintf("unknown flag(s): %s", paste0("--", unknown, collapse = ", ")))
}
opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  opt <- utils::modifyList(cs_parse_args(cs_read_spec(opt_cli[["spec"]])), opt_cli)
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
for (k in c("data", "items", "outdir")) {
  if (is.null(opt[[k]])) { cat(USAGE); .cs_stop("MS_INVALID_PARAMETER", sprintf("--%s is required.", k)) }
}
chr_opt <- function(k, d = NULL) if (is.null(opt[[k]])) d else opt[[k]]
flag_on <- function(k) !is.null(opt[[k]]) && !identical(toupper(opt[[k]]), "FALSE")
int_opt <- function(k, d, lo, hi) {
  v <- .cs_num(chr_opt(k, as.character(d)))
  if (!is.finite(v) || v != round(v) || v < lo || v > hi) {
    .cs_stop("MS_INVALID_PARAMETER", sprintf("--%s must be a whole number between %d and %d.", k, lo, hi))
  }
  as.integer(v)
}

alpha <- .cs_num(chr_opt("alpha", "0.05"))
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) .cs_stop("MS_INVALID_PARAMETER", "--alpha must be strictly between 0 and 1.")
seed <- .cs_num(chr_opt("seed", "20250813"))
if (!is.finite(seed)) .cs_stop("MS_INVALID_PARAMETER", "--seed must be a number.")
seed <- as.integer(seed)
prefix <- chr_opt("prefix", "corrstruct")
outdir <- opt[["outdir"]]
force <- flag_on("force")

mode <- chr_opt("mode", "both")
if (!mode %in% c("reliability", "structure", "both")) .cs_stop("MS_INVALID_PARAMETER", "--mode must be reliability, structure or both.")
do_rel <- mode %in% c("reliability", "both"); do_str <- mode %in% c("structure", "both")
missing_how <- chr_opt("missing", "listwise")
if (!missing_how %in% c("listwise", "pairwise")) .cs_stop("MS_INVALID_PARAMETER", "--missing must be listwise or pairwise.")
method <- chr_opt("method", "pearson")
if (!method %in% c("pearson", "spearman")) .cs_stop("MS_INVALID_PARAMETER", "--method must be pearson or spearman.")
order_how <- chr_opt("order", "hclust")
if (!order_how %in% c("hclust", "given")) .cs_stop("MS_INVALID_PARAMETER", "--order must be hclust or given.")
efa_on <- flag_on("efa")
if (efa_on && !do_str) .cs_stop("MS_INVALID_PARAMETER", "--efa needs the structure route: use --mode structure or --mode both.")
fa_method <- chr_opt("fa-method", "ml")
if (!fa_method %in% c("ml", "minres")) .cs_stop("MS_INVALID_PARAMETER", "--fa-method must be ml or minres.")
rotation <- chr_opt("rotation", "oblimin")
if (!rotation %in% c("oblimin", "varimax")) .cs_stop("MS_INVALID_PARAMETER", "--rotation must be oblimin or varimax.")
pa_iter <- int_opt("pa-iter", 100L, 20L, 5000L)
boot <- int_opt("boot", 500L, 0L, 20000L)
network_min <- .cs_num(chr_opt("network-min", "0.10"))
if (!is.finite(network_min) || network_min < 0 || network_min >= 1) .cs_stop("MS_INVALID_PARAMETER", "--network-min must be between 0 and 1.")
alpha_ci <- chr_opt("alpha-ci", "feldt")
if (!alpha_ci %in% c("feldt", "bootstrap")) .cs_stop("MS_INVALID_PARAMETER", "--alpha-ci must be feldt or bootstrap.")
if (identical(alpha_ci, "bootstrap") && boot == 0L) .cs_stop("MS_INVALID_PARAMETER", "--alpha-ci bootstrap needs --boot greater than 0.")
n_factors <- if (!is.null(opt[["n-factors"]])) int_opt("n-factors", 1L, 1L, 50L) else NULL
omega_groups <- if (!is.null(opt[["omega-groups"]])) int_opt("omega-groups", 1L, 1L, 50L) else NULL
scale_range <- NULL
if (!is.null(opt[["scale-range"]])) {
  sr <- .cs_num(cs_csv_list(opt[["scale-range"]]))
  if (length(sr) != 2 || any(!is.finite(sr)) || sr[1] >= sr[2]) {
    .cs_stop("MS_INVALID_PARAMETER", "--scale-range must be two numbers 'lo,hi' with lo below hi.")
  }
  scale_range <- sr
}
reverse_items <- cs_csv_list(chr_opt("reverse-items", ""))

# survey flags: all three or none
svy_given <- c(!is.null(opt[["weights"]]), !is.null(opt[["svy-strata"]]), !is.null(opt[["svy-psu"]]))
if (any(svy_given) && !all(svy_given)) {
  .cs_stop("MS_SURVEY_INCOMPLETE", "--weights, --svy-strata and --svy-psu must be supplied together (all three or none).")
}
survey_on <- all(svy_given)
if (survey_on && identical(method, "spearman")) {
  .cs_stop("MS_NOT_IMPLEMENTED", paste0("Spearman correlations under a complex survey design are not implemented (weighted ranks have no ",
                                       "design-based covariance). Use --method pearson with the design, or drop the design flags and say the design was ignored."))
}
if (survey_on && identical(missing_how, "pairwise")) {
  .cs_stop("MS_NOT_IMPLEMENTED", paste0("pairwise deletion under a complex survey design is not implemented; the design-based covariance ",
                                       "matrix uses the rows complete on every item. Use --missing listwise."))
}
nest_on <- !identical(tolower(chr_opt("nest", "true")), "false")

labels <- cs_read_labels(chr_opt("labels", ""))
dat <- cs_read_data(opt[["data"]])

items <- cs_csv_list(opt[["items"]])
if (identical(items, "all-numeric")) {
  excl <- c(opt[["weights"]], opt[["svy-strata"]], opt[["svy-psu"]])
  items <- names(dat)[vapply(dat, is.numeric, logical(1)) & !(names(dat) %in% excl)]
}
spec <- list(items = items, reverse = reverse_items, scale_range = scale_range,
             weights = opt[["weights"]], svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]])
prep <- cs_prepare(dat, spec)
p <- length(items)
if (prep$n_complete < max(10L, p + 3L) && identical(missing_how, "listwise")) {
  .cs_stop("MS_EMPTY_DATA", sprintf("only %d participants have complete data on the %d items; at least %d are needed.",
                                   prep$n_complete, p, max(10L, p + 3L)))
}
if (!is.null(n_factors)) {
  if (((p - n_factors)^2 - (p + n_factors)) / 2 <= 0 && efa_on) {
    .cs_stop("MS_INVALID_PARAMETER", sprintf("--n-factors %d is too many for %d items (the factor model needs positive degrees of freedom).", n_factors, p))
  }
  if (n_factors >= p) .cs_stop("MS_INVALID_PARAMETER", "--n-factors must be smaller than the number of items.")
}

# packages: refuse before any scientific artifact exists
cs_require("psych", "reliability and factor analysis")
cs_require("ggplot2", "the figures")
if (survey_on) cs_require("survey", "the design-based covariance matrix")
if (do_rel || (efa_on && identical(rotation, "oblimin"))) cs_require("GPArotation", "McDonald's omega and oblique rotation (psych)")

suppressWarnings(suppressPackageStartupMessages({
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "var_typing.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "survey_design.R"))
  source(file.path(here, "corrstruct_qc.R"))
  source(file.path(here, "corrstruct_report.R"))
}))
ms_run_start(outdir, prefix, module = "corr-structure")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"corr-structure",outdir,prefix)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(outdir, "tables"); fig_dir <- file.path(outdir, "figures")
drf_dir <- file.path(outdir, "draft"); qc_dir <- file.path(outdir, "qc"); prov_dir <- file.path(outdir, "provenance")
for (dd in c(tab_dir, fig_dir, drf_dir, qc_dir, prov_dir)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)
pp <- function(dir, suffix) file.path(dir, sprintf("%s_%s", prefix, suffix))
w_csv <- function(x, path) utils::write.csv(x, path, row.names = FALSE, na = "NA")
w_txt <- function(x, path) writeLines(enc2utf8(x), path, useBytes = TRUE)
w_md_table <- function(tab, path, title = NULL, footnote = NULL) render_md_table(tab$disp, title = title, footnote = footnote, path = path)

missing_labels <- items[!items %in% names(labels)]

# ------------------------------------------------------------ matrices -------

dom <- NULL
if (survey_on) {
  bad <- vapply(c(spec$weights, spec$svy_strata, spec$svy_psu), function(cn) any(is.na(prep$data[[cn]])), logical(1))
  if (any(bad)) {
    .cs_stop("MS_SURVEY_INCOMPLETE", sprintf("missing values in the design column(s): %s. Design columns must be complete.",
                                            paste(names(bad)[bad], collapse = ", ")))
  }
  design <- build_design(prep$data, weights = spec$weights, svy_strata = spec$svy_strata, svy_psu = spec$svy_psu, svy_nest = nest_on)
  dom <- safe_domain(design, complete_vars = prep$ids)
  mat_rel <- cs_mat_weighted(dom, prep$ids, items, spec$weights)
  mat_str <- mat_rel
  if (nrow(dom$variables) < max(10L, p + 3L)) {
    .cs_stop("MS_EMPTY_DATA", sprintf("only %d participants have complete data on the %d items.", nrow(dom$variables), p))
  }
} else {
  mat_rel <- cs_mat_unweighted(prep$X, "pearson", missing_how)
  mat_str <- if (identical(method, "pearson")) mat_rel else cs_mat_unweighted(prep$X, method, missing_how)
}
mat <- if (do_str) mat_str else mat_rel
n_used <- if (survey_on) mat$n else if (identical(missing_how, "listwise")) mat$n_rows else prep$n_input
sd_cols <- sqrt(diag(mat_rel$S))
if (any(!is.finite(sd_cols) | sd_cols <= 0)) {
  .cs_stop("MS_INVALID_PARAMETER", "an item has zero variance among the analysed rows; remove it from --items.")
}
pd <- cs_pd(mat$R)
R_use <- pd$R

res <- list(
  mode = mode, items = items, labels = labels, missing_labels = missing_labels, spec = spec, prep = prep,
  n_input = prep$n_input, n_used = n_used, missing = missing_how, method = method, survey = survey_on, dom = dom,
  mat = mat, mat_rel = mat_rel, alpha = alpha, seed = seed, force = force, efa = efa_on, fa_method = fa_method,
  rotation = rotation, reverse_given = reverse_items, order_how = order_how, network_min = network_min,
  smoothed = pd$smoothed, min_eig = pd$min_eig)

# ------------------------------------------------------------ structure pre ---

if (do_str) {
  res$fact <- cs_factorability(R_use, mat$n_fit, items)
}
qc_pre <- cs_run_qc(res, stage = "pre")
if (cs_qc_blocking(qc_pre)) {
  w_csv(qc_pre, pp(qc_dir, "qc.csv"))
  w_txt(cs_qc_markdown(qc_pre), pp(qc_dir, "qc.md"))
  b <- qc_pre[qc_pre$triggered & qc_pre$blocking, , drop = FALSE]
  .cs_stop("MS_QC_BLOCKED", sprintf("%s: %s %s", b$code[1], b$message[1], b$action[1]))
}

# -------------------------------------------------------------- estimation ---

# parallel analysis on the matrix the structure route uses (the Pearson matrix
# when only the reliability route runs); omega's group-factor count follows the
# Pearson matrix.
res$pa <- cs_parallel(R_use, mat$n_fit, iter = pa_iter, seed = seed + 10L)
pa_rel <- if (do_rel && (!do_str || !identical(method, "pearson"))) {
  if (!do_str) res$pa else cs_parallel(cs_pd(mat_rel$R)$R, mat_rel$n_fit, iter = pa_iter, seed = seed + 11L)
} else res$pa
k_pa <- res$pa$k
k_used <- if (!is.null(n_factors)) n_factors else k_pa
res$k_used <- k_used; res$override_k <- !is.null(n_factors)

if (do_rel) {
  g <- if (!is.null(omega_groups)) omega_groups else pa_rel$k
  g <- max(1L, min(as.integer(g), max(1L, floor(p / 2))))
  res$override_g <- !is.null(omega_groups)
  res$rel <- cs_reliability(mat_rel, if (survey_on) NULL else prep$X, items, alpha, mat_rel$n_fit, g = g, boot = boot,
                            alpha_ci = alpha_ci, seed = seed + 20L, missing = missing_how)
}

if (do_str) {
  res$pairs <- cs_pair_table(mat, items, alpha)
  res$order <- cs_order(R_use, order_how)
  res$pca <- cs_pca(R_use, mat$n_fit, k_used, items)
  res$domains <- if (k_used >= 2) cs_domains(R_use, res$pca, items) else NULL
  res$partial <- cs_partial(R_use, mat$n_fit, items, alpha, p_values = !survey_on)
  if (efa_on) {
    df_of <- function(k) ((p - k)^2 - (p + k)) / 2
    k_efa <- k_used
    while (k_efa > 1 && df_of(k_efa) <= 0) k_efa <- k_efa - 1L
    res$k_efa <- k_efa
    res$efa_note <- if (k_efa < k_used) sprintf("the exploratory factor analysis was fitted with %d factor(s) instead of %d because a %d-factor model for %d items has no degrees of freedom",
                                                k_efa, k_used, k_used, p) else NULL
    res$efa_fit <- cs_efa(R_use, mat$n_fit, k_efa, fa_method, rotation, items)
    if (!isTRUE(res$efa_fit$ok)) .cs_stop("MS_MODEL_FAILED", sprintf("the exploratory factor analysis failed: %s", res$efa_fit$note))
  }
  res$common <- cs_common_axis(R_use, mat$n_fit, k_pa, fm = fa_method, rotate = "none", items = items, k_alt = max(2L, k_used))
}

# ------------------------------------------------------------------ QC ------

qc <- cs_run_qc(res, stage = "all")

# ---------------------------------------------------------------- tables -----

if (do_rel) {
  tb <- cs_table_reliability(res)
  w_csv(tb$csv, pp(tab_dir, "reliability.csv"))
  w_md_table(tb, pp(tab_dir, "reliability.md"), title = "Table. Reliability coefficients",
             footnote = c(sprintf("Alpha interval: %s. Omega prefers to alpha when items are not tau-equivalent.", .cs_alpha_ci(res)$method),
                          if (isTRUE(survey_on)) "Design-based point estimates; intervals are approximate and not design-based."))
  it <- cs_table_items(res)
  w_csv(it$csv, pp(tab_dir, "item_stats.csv"))
  w_md_table(it, pp(tab_dir, "item_stats.md"), title = "Table. Item statistics",
             footnote = c("* corrected item-total correlation below 0.30 (rule CS-01); no item was dropped.",
                          if (length(reverse_items)) "Reversed items were scored as (maximum + minimum) minus the value."))
}
if (do_str) {
  cm_tab <- cs_table_corr(res)
  w_csv(cm_tab$csv, pp(tab_dir, "correlation_matrix.csv"))
  w_md_table(cm_tab, pp(tab_dir, "correlation_matrix.md"),
             title = sprintf("Table. %s correlation matrix", if (identical(method, "spearman")) "Spearman" else "Pearson"),
             footnote = c(sprintf("* the Bonferroni-adjusted %s%% confidence interval excludes zero. Variables are %s.", cs_ci_pct(alpha),
                                  if (identical(order_how, "hclust")) "ordered by hierarchical clustering (average linkage on 1 - |r|)" else "in the supplied order"),
                          if (survey_on) "Design-based point estimates; the intervals behind the marker are approximate and not design-based."))
  w_csv(cs_table_pairs(res), pp(tab_dir, "correlation_pairs.csv"))
  pt <- cs_table_partial(res)
  w_csv(pt$csv, pp(tab_dir, "partial_correlations.csv"))
  w_md_table(pt, pp(tab_dir, "partial_correlations.md"), title = "Table. Partial correlations",
             footnote = "Each cell is the correlation between two variables after adjusting for all the other variables.")
  w_csv(res$partial$pairs, pp(tab_dir, "partial_pairs.csv"))
  et_ <- cs_table_eigen(res)
  w_csv(et_$csv, pp(tab_dir, "eigenvalues.csv"))
  w_md_table(et_, pp(tab_dir, "eigenvalues.md"), title = "Table. Principal-component eigenvalues and parallel analysis",
             footnote = sprintf("Parallel analysis: %d simulated normal datasets; a component is retained while its eigenvalue exceeds the %s.", pa_iter, res$pa$criterion %||% "reference value"))
  pl <- cs_table_pca(res)
  w_csv(pl$csv, pp(tab_dir, "pca_loadings.csv"))
  w_md_table(pl, pp(tab_dir, "pca_loadings.md"), title = sprintf("Table. Loadings on the %d retained component%s", k_used, if (k_used == 1) "" else "s"),
             footnote = c("PC = unrotated principal components; RC = varimax-rotated components. The sign of a component is arbitrary and is set so that its loadings sum to a positive value.",
                          if (!is.null(res$domains)) "Domain = the rotated component with the largest absolute loading."))
  fb <- cs_table_factorability(res)
  w_csv(fb$csv, pp(tab_dir, "factorability.csv"))
  w_md_table(fb, pp(tab_dir, "factorability.md"), title = "Table. Sampling adequacy and Bartlett's test",
             footnote = "KMO = Kaiser-Meyer-Olkin measure of sampling adequacy; MSA = per-item measure.")
  if (efa_on) {
    ef <- cs_table_efa(res)
    w_csv(ef$csv, pp(tab_dir, "efa_loadings.csv"))
    w_md_table(ef, pp(tab_dir, "efa_loadings.md"),
               title = sprintf("Table. %d-factor exploratory solution (%s, %s)", res$efa_fit$k, if (identical(fa_method, "ml")) "maximum likelihood" else "minres",
                               if (res$efa_fit$k < 2) "no rotation" else rotation))
    if (!is.null(res$efa_fit$phi) && res$efa_fit$k >= 2) {
      w_csv(data.frame(factor = rownames(res$efa_fit$phi), res$efa_fit$phi, check.names = FALSE), pp(tab_dir, "efa_factor_correlations.csv"))
    }
  }
  ft <- cs_table_fit(res)
  if (!is.null(ft)) {
    w_csv(ft$csv, pp(tab_dir, "fit_comparison.csv"))
    w_md_table(ft, pp(tab_dir, "fit_comparison.md"), title = "Table. One common factor versus several factors",
               footnote = c(sprintf("Fit by %s; a lower BIC is better and a BIC difference above 10 is very strong evidence (Raftery 1995).",
                                    if (identical(fa_method, "ml")) "maximum likelihood" else "minimum residual (indices approximate)"),
                            if (!is.null(res$common$lrt) && is.finite(res$common$lrt$p_value))
                              sprintf("Likelihood-ratio test of the one-factor against the %d-factor model: chi-square %.1f on %d df, %s.",
                                      res$common$k_alt, res$common$lrt$chisq, as.integer(res$common$lrt$df), .cs_pp(res$common$lrt$p_value))))
  }
}
et <- cs_effect_table(res)
ms_flow_effects(et, prep$n_input, "participants")
w_csv(et, pp(tab_dir, "effect_table.csv"))

# --------------------------------------------------------------- figures -----

figs <- character(0)
fig_try <- function(fun, name) {
  path <- pp(fig_dir, sprintf("%s.png", name))
  invisible(tryCatch(fun(res, path), error = function(e) {
    warning(sprintf("MS_FIGURE_FAILED: the %s figure could not be drawn (%s).", name, conditionMessage(e)), call. = FALSE)
    NULL }))
  if (file.exists(path)) figs <<- c(figs, name)
}
if (do_str) {
  fig_try(cs_fig_heatmap, "heatmap")
  fig_try(cs_fig_network, "network")
  fig_try(cs_fig_scree, "scree")
}

# ---------------------------------------------------------------- drafts -----

w_txt(cs_draft_methods(res), pp(drf_dir, "methods.md"))
w_txt(cs_draft_results(res), pp(drf_dir, "results.md"))

# ------------------------------------------------------------------- QC ------

w_csv(qc, pp(qc_dir, "qc.csv"))
w_txt(cs_qc_markdown(qc), pp(qc_dir, "qc.md"))
dg <- function(k, v) data.frame(item = k, value = as.character(v), stringsAsFactors = FALSE)
diag <- rbind(
  dg("mode", mode), dg("n_input", prep$n_input), dg("n_used", n_used), dg("missing", missing_how), dg("method", method),
  dg("n_for_fit", round(mat$n_fit)), dg("parallel_components", res$pa$k_raw), dg("components_used", k_used),
  dg("parallel_iterations", pa_iter), dg("alpha_engine", if (do_rel) res$rel$engine else "not applicable"),
  dg("alpha_engine_max_abs_diff", if (do_rel && is.finite(res$rel$engine_diff)) sprintf("%.3g", res$rel$engine_diff) else "NA"),
  dg("omega_group_factors", if (do_rel) res$rel$omega$g else "not applicable"),
  dg("bootstrap_resamples", if (do_rel && !is.null(res$rel$boot)) res$rel$boot$B else 0),
  dg("kmo", if (do_str) sprintf("%.3f", res$fact$kmo) else "not applicable"),
  dg("common_axis_verdict", if (do_str) res$common$verdict else "not applicable"),
  dg("smoothed_matrix", pd$smoothed), dg("alpha_level", alpha), dg("seed", seed))
w_csv(diag, pp(qc_dir, "diagnostics.csv"))

# ------------------------------------------------------------ provenance -----

prov <- list(
  module = "corr-structure", mode = mode, n_input = prep$n_input, n_used = n_used, n_for_fit = mat$n_fit,
  items = items, missing = missing_how, method = method, survey = survey_on, alpha = alpha, seed = seed,
  reliability = if (do_rel) list(alpha_raw = res$rel$alpha$raw, alpha_std = res$rel$alpha$std, omega_total = res$rel$omega$total,
                                 omega_hierarchical = res$rel$omega$hier, omega_groups = res$rel$omega$g,
                                 splithalf_mean = if (isTRUE(res$rel$split$ok)) res$rel$split$mean else NA_real_) else NULL,
  structure = if (do_str) list(parallel_components = res$pa$k_raw, pc1_proportion = res$pca$pc1_prop, kmo = res$fact$kmo,
                               common_axis = res$common$verdict, bic_diff_one_vs_k = res$common$bic_diff) else NULL,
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
cat(sprintf("corr-structure: %s route complete. %d table file(s), %d figure(s), %d QC flag(s).\n",
            mode, length(list.files(tab_dir)), length(figs), n_warn))
cat(sprintf("Output: %s\n", normalizePath(outdir, winslash = "/")))
invisible(NULL)

ms_content_finish()
