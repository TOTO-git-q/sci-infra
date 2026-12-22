#!/usr/bin/env Rscript
# run_lca.R -- one-command latent-class workup: cross-sectional LCA/LPA or
# longitudinal GBTM/LCGA/GMM trajectory models. Model-selection table (k x
# {AIC,BIC,aBIC,entropy,min class %,min APPA,...}), class-adequacy panel
# (APPA/OCC/mismatch), by-class Table 1 (class-defining vs external split),
# class -> outcome inference (pseudo-class draws by default), a QC guardrail
# report (LC-01..LC-13), and Methods/Results drafts.
#
# Usage (cross-sectional, direct CLI):
#   Rscript run_lca.R --mode cross_sectional --data d.csv \
#     --indicators htn,dm,cvd,copd,arth,depr --indicator-scale binary \
#     --k-range 1:6 --k-selected 3 --k-rationale "BIC/aBIC agreed; ..." \
#     --missing complete_case --outdir out/
#
# Usage (trajectory, direct CLI):
#   Rscript run_lca.R --mode trajectory --data d_long.csv \
#     --response MMSE --time age --subject ID --random-effects none \
#     --k-range 1:6 --k-selected 4 --k-rationale "..." --outdir out/
#
# Usage (spec.yaml): NOT via _shared/scripts/spec.R's read_spec()/
#   spec_to_args() -- those hard-require a single exposure.var/outcome.var
#   and reject 'indicators'/'latent_class' as unknown top-level keys
#   (verified; see references/troubleshooting.md and
#   research/phase2/P2-latent-class.md sec 13.6 open_issue #1). This module
#   reads its OWN spec.yaml shape directly with yaml::read_yaml(), bypassing
#   _shared's validate_spec() entirely, and does not modify _shared (house
#   rule: skills/_shared is read-only from this module).
#     Rscript run_lca.R --spec spec.yaml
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
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(here, "lc_core.R"))
  source(file.path(here, "lc_qc.R"))
  source(file.path(here, "lc_report.R"))
  # mclust internally resolves several of its own helper functions
  # (mclustBIC() among them) by name lookup in the search path rather than
  # through its own namespace when only referenced via mclust::Mclust() --
  # verified: mclust::Mclust() alone throws "could not find function
  # 'mclustBIC'" every time; library(mclust) (attaching it to the search
  # path) fixes it with no other change. poLCA/lcmm/survival/survey are
  # attached for the same reason assoc-workflow's run_assoc.R attaches
  # survival: some of their formula-building/plotting internals also expect
  # to be on the search path, not just namespace-loaded.
  suppressPackageStartupMessages({
    library(mclust); library(poLCA); library(lcmm); library(survival); library(survey)
  })
}))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

apply_var_labels <- function(x, var_labels) {
  if (is.null(var_labels) || !length(var_labels) || !length(x)) return(x)
  x <- as.character(x)
  hit <- !is.na(x) & x %in% names(var_labels)
  x[hit] <- unname(var_labels[x[hit]])
  x
}

#' Return a supplied reader-facing label, never a raw analysis-column name.
reader_label_or <- function(x, var_labels, fallback) {
  x <- as.character(x)
  has_label <- !is.null(var_labels) && length(var_labels) && length(x) == 1 && !is.na(x) && x %in% names(var_labels) && nzchar(var_labels[[x]])
  if (isTRUE(has_label)) unname(var_labels[[x]]) else fallback
}

#' Return supplied labels or numbered generic phrases for a reader-facing
#' list/axis/table. This deliberately does not expose raw column names.
reader_labels_or <- function(x, var_labels, generic) {
  x <- as.character(x)
  vapply(seq_along(x), function(i) reader_label_or(x[i], var_labels, sprintf("%s %d", generic, i)), character(1))
}

#' Rename a manually rendered table with reader-facing headings only.
reader_table_names <- function(df, display_names, fallback = "Measure") {
  names(df) <- vapply(names(df), function(nm) { hit <- display_names[nm]; if (!length(hit) || is.na(hit)) { if (is.null(fallback)) nm else fallback } else unname(hit) }, character(1))
  df
}

#' Reader-facing prose for the internal --step enum value; never leave a raw
#' enum token like "three_step_pcd" in a Methods/Results sentence.
step_method_prose <- function(step_method) {
  switch(step_method,
    three_step_pcd = "a three-step approach with pseudo-class draws",
    three_step_modal = "a three-step approach with modal assignment",
    # E10 (verified defect): a one-step model is NOT implemented; what is
    # computed under --step one_step is the pseudo-class-draws estimator.
    one_step = "pseudo-class draws (a one-step model is not implemented in this module; --step one_step falls back to the pseudo-class-draws estimator)",
    step_method)
}

#' E10: the clause that follows the lc.entropy.low opener, per --step. Modal
#' assignment propagates NO classification uncertainty, so the old sentence
#' ("class-membership uncertainty was therefore propagated using ... modal
#' assignment") misdescribed the estimator.
lc_entropy_low_clause <- function(step_method, entropy) {
  switch(step_method,
    three_step_modal = sprintf("classification uncertainty was NOT propagated in the primary estimates, which use modal class assignment (relative entropy = %.3f); pseudo-class-draw and posterior-probability-weighted estimates are reported alongside as sensitivity analyses.", entropy),
    one_step = "class-membership uncertainty was propagated using pseudo-class draws (Rubin-combined); a one-step model was not fitted because it is not implemented in this module.",
    "class-membership uncertainty was propagated using a three-step approach with pseudo-class draws (Rubin-combined).")
}

#' Reader-facing prose for a model-tier analysis_id ("model3" -> "Model 3").
analysis_id_prose <- function(id) {
  m <- c(model1 = "Model 1", model2 = "Model 2", model3 = "Model 3")
  ifelse(id %in% names(m), unname(m[id]), id)
}

#' Class-size Results sentence, shared verbatim by cross-sectional and
#' trajectory mode (LC-03, P2 sec 3.2/8.3) so the "report both numbers"
#' obligation cannot exist in one branch's drafting code and not the
#' other's -- the failure this fixes was measured on real lcmm::paquid data:
#' LC-03 triggered in trajectory mode but the drafted Results still reported
#' only the modal figure.
class_size_results_lines <- function(ca, label_fn = NULL) {
  lbl <- function(j) if (is.null(label_fn)) sprintf("Class %d", j) else label_fn(j)
  base <- sprintf("Class sizes (modal assignment) were %s (n=%s).",
                   paste(sprintf("%s: %.1f%%", vapply(ca$class, lbl, character(1)), ca$pct_modal_unweighted), collapse = "; "),
                   paste(ca$n_modal, collapse = "/"))
  bad <- abs(ca$mismatch_pp) > 5 & !is.na(ca$mismatch_pp)
  mismatch <- if (any(bad)) sprintf(
    "Modal-assignment and model-estimated class prevalences diverged by more than 5 percentage points for class(es) %s: %s (LC-03; both figures are also in the class-adequacy table).",
    paste(vapply(ca$class[bad], lbl, character(1)), collapse = ", "),
    paste(sprintf("%s modal %.1f%% (model-estimated %.1f%%)", vapply(ca$class[bad], lbl, character(1)), ca$pct_modal_unweighted[bad], ca$pct_model_unweighted[bad]), collapse = "; ")
  ) else NULL
  c(base, mismatch)
}

msg <- function(...) cat(sprintf(...), "\n", sep = "")
csv_list <- function(s) if (is.null(s) || !nzchar(s)) character(0) else trimws(strsplit(s, ",", fixed = TRUE)[[1]])

# ------------------------------------------------------------ arg parsing ----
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

parse_kv_list <- function(s, pair_sep = ";", kv_sep = "=") {
  if (is.null(s) || !nzchar(s)) return(NULL)
  parts <- trimws(strsplit(s, pair_sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return(NULL)
  keys <- character(length(parts)); vals <- character(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[i]
    j <- regexpr(kv_sep, p, fixed = TRUE)
    if (j < 0) stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' as key%svalue.", p, kv_sep), call. = FALSE)
    keys[i] <- trimws(substr(p, 1, j - 1)); vals[i] <- trimws(substr(p, j + 1, nchar(p)))
  }
  stats::setNames(vals, keys)
}

parse_k_range <- function(s) {
  if (is.null(s)) return(NULL)
  parts <- as.integer(strsplit(s, ":", fixed = TRUE)[[1]])
  if (length(parts) != 2 || anyNA(parts) || parts[1] != 1L || parts[2] < parts[1]) {
    stop(sprintf("MS_INVALID_INDICATORS: --k-range must be 'lo:hi' with lo==1 (a 1-class baseline is required, MUST-1); got '%s'.", s), call. = FALSE)
  }
  parts[1]:parts[2]
}

USAGE <- "
Latent-class workup (medstat / latent-class skill)

Mode (required)
  --mode cross_sectional|trajectory

Cross-sectional (LCA/LPA) required
  --data PATH                    CSV (or .rds), one row per participant
  --indicators a,b,c             >=3 columns defining the classes
  --indicator-scale SCALE        binary | ordinal | continuous | mixed
  --k-range LO:HI                LO must be 1 (MUST-1)
  --k-selected K --k-rationale TEXT   no default; k is a human decision (MS_MISSING_RATIONALE)
  --missing complete_case|fiml   no default (MS_MISSING_STRATEGY); fiml only via poLCA na.rm=FALSE

Trajectory (GBTM/LCGA/GMM) required
  --data PATH                    long format, one row per subject-visit
  --response NAME --time NAME --subject NAME
  --k-range LO:HI --k-selected K --k-rationale TEXT
  --random-effects none|intercept|slope|quadratic   (omit to scan all four, MUST-6)
  --time-basis linear|linear+quadratic  (default linear)

Common options
  --engine auto|poLCA|mclust|lcmm       (default: auto by mode/scale)
  --nrep N                              poLCA/glca random restarts (default 50)
  --maxiter N                           poLCA EM iteration cap per start (default 5000); a fit with numiter == maxiter is reported as NOT converged
  --gridsearch-rep N --gridsearch-maxiter N --extra-starts N   trajectory multistart (default 50/30/10, MUST-4)
  --structure-scan default|full|none    LPA covariance structures (default default, MUST-6)
  --standardize auto|zscore|none        continuous/mixed indicators (required if scale is continuous/mixed)
  --min-class-pct-floor P --min-class-pct-warn P --entropy-floor E   (default 1.0 / 5.0 / 0.50)
  --blrt auto|always|never --blrt-nboot N     (default auto / 100)
  --blrt-maxiter N                      poLCA EM iteration cap per BLRT replicate fit (default 3000); non-converged replicates are counted and reported
  --step three_step_pcd|three_step_modal|one_step   (default three_step_pcd, sec 7.5)
  --pcd-draws D                         pseudo-class draws (default 20)
  --reference-class largest|N           class -> outcome reference (default largest)

Outcome (optional; omit for a pure descriptive/typology run)
  --outcome NAME --outcome-type cox|logistic|linear|poisson  --time NAME (cox only)
  --model1 a,b,c --model2 a,b,c --model3 a,b,c

Complex survey design (all three or none; route A, sec 8.3 -- fitting is
always unweighted, only the outcome step and the third prevalence column use it)
  --weights NAME --svy-strata NAME --svy-psu NAME --nest true|false

QC override
  --force                        produce the draft even if a blocking LC rule triggered

Reader-facing labels (raw column names used unchanged when absent)
  --var-labels 'a=Label a;b=Label b'   --var-labels-file PATH (csv: variable,label)
  --class-labels '1=Label for class 1;2=Label for class 2'   (sec 9.4; value-judgment
    words like healthy/unhealthy/good/bad are rejected outright, MS_INVALID_PARAMETER)

Input via spec.yaml (this module's OWN reader, NOT _shared/scripts/spec.R --
see this file's header comment)
  --spec PATH

Output
  --outdir PATH (default ./lc_output)  --prefix TEXT (default 'lc')
  --lang en (default; this module's drafted output is English-only, sec 10)
  --alpha A (default 0.05)  --seed N (default 20260814)
"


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
  if (length(map)) {
    if (!is.null(opt[["var-labels"]])) stop("MS_INVALID_PARAMETER: duplicate public/native label maps.", call. = FALSE)
    opt[["var-labels"]] <- paste(names(map), map, sep="=", collapse=";")
  }
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --blrt VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --blrt-maxiter VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --blrt-nboot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --class-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --entropy-floor VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --extra-starts VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --gridsearch-maxiter VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --gridsearch-rep VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --indicator-scale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --indicators VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --k-range VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --k-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --k-selected VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --maxiter VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --min-class-pct-floor VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --min-class-pct-warn VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --missing VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mode VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model3 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --nrep VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pcd-draws VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --random-effects VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reference-class VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --response VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --standardize VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --step VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --structure-scan VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subject VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-basis VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --var-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --var-labels-file VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

# --------------------------------------------------------- spec.yaml (own reader) ----
if (!is.null(opt[["spec"]])) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("MS_MISSING_PACKAGE: install.packages('yaml')", call. = FALSE)
  if (!file.exists(opt[["spec"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["spec"]]), call. = FALSE)
  sp <- tryCatch(yaml::read_yaml(opt[["spec"]]), error = function(e)
    stop(sprintf("MS_YAML_PARSE_ERROR: %s (%s)", opt[["spec"]], conditionMessage(e)), call. = FALSE))
  lc <- sp[["latent_class"]] %||% list()
  ind <- sp[["indicators"]] %||% list()
  spec_flags <- list(
    data = sp[["data"]], mode = lc[["mode"]], "k-range" = if (!is.null(lc$k_range)) paste(lc$k_range, collapse = ":"),
    "k-selected" = lc$k_selected, "k-rationale" = lc$k_rationale, engine = lc$engine, nrep = lc$nrep, maxiter = lc$maxiter,
    "structure-scan" = lc$structure_scan, missing = lc$missing, "min-class-pct-floor" = lc$min_class_pct_floor,
    "min-class-pct-warn" = lc$min_class_pct_warn, "entropy-floor" = lc$entropy_floor, blrt = lc$blrt,
    "blrt-nboot" = lc$blrt_nboot, "blrt-maxiter" = lc$blrt_maxiter, step = lc$step, "pcd-draws" = lc$pcd_draws, "reference-class" = lc$reference_class,
    response = lc$response,
    # "time" is overloaded across the two modes this CLI flag serves:
    # trajectory mode's --time (the growth-model time axis, lc$time) and
    # cross-sectional mode's --time (the Cox outcome step's follow-up-time
    # column, outcome.time in spec.yaml -- see SKILL.md/P2 sec 13.1's own
    # worked spec.yaml example, `outcome: {type: cox, time: permth_exm}`). A
    # spec is one mode or the other, never both, so falling back to
    # outcome.time when lc$time is absent is unambiguous and was previously
    # simply missing from this mapping -- every Cox spec.yaml run died deep
    # inside fit_outcome_one()'s str2lang() instead of ever reaching --time.
    time = lc$time %||% sp[["outcome"]][["time"]],
    subject = lc$subject, "time-basis" = lc$time_basis,
    "random-effects" = lc$random_effects, indicators = if (!is.null(ind$vars)) paste(ind$vars, collapse = ","),
    "indicator-scale" = ind$scale, standardize = ind$standardize,
    weights = sp[["survey"]][["weights"]], "svy-strata" = sp[["survey"]][["strata"]], "svy-psu" = sp[["survey"]][["psu"]],
    nest = sp[["survey"]][["nest"]], outcome = sp[["outcome"]][["var"]], "outcome-type" = sp[["outcome"]][["type"]],
    model1 = if (!is.null(sp$models$model1$covars)) paste(sp$models$model1$covars, collapse = ","),
    model2 = if (!is.null(sp$models$model2$covars)) paste(sp$models$model2$covars, collapse = ","),
    model3 = if (!is.null(sp$models$model3$covars)) paste(sp$models$model3$covars, collapse = ","),
    outdir = sp[["output"]][["outdir"]], seed = sp[["output"]][["seed"]])
  spec_flags <- spec_flags[!vapply(spec_flags, is.null, logical(1))]
  spec_flags <- lapply(spec_flags, as.character)
  opt <- utils::modifyList(spec_flags, opt); opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

if (is.null(opt[["mode"]]) || !opt[["mode"]] %in% c("cross_sectional", "trajectory")) {
  cat(USAGE)
  stop("MS_MISSING_MODE: --mode cross_sectional|trajectory is required (sec 13.1; no default).", call. = FALSE)
}
mode <- opt[["mode"]]
if (is.null(opt[["data"]])) stop("MS_INVALID_PARAMETER: --data is required.", call. = FALSE)
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
if (is.null(opt[["k-range"]])) stop("MS_INVALID_PARAMETER: --k-range is required (e.g. 1:6).", call. = FALSE)
if (is.null(opt[["k-selected"]])) stop("MS_MISSING_RATIONALE: --k-selected is required with no default -- k is a human decision (sec 13.1).", call. = FALSE)
if (is.null(opt[["k-rationale"]]) || !nzchar(opt[["k-rationale"]])) {
  stop("MS_MISSING_RATIONALE: --k-rationale is required whenever --k-selected is given -- k is the single most consequential human decision this module leaves to the user, and it must be justified in writing (sec 13.1).", call. = FALSE)
}

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
int_opt <- function(k, default) if (is.null(opt[[k]])) default else as.integer(opt[[k]])
bool_opt <- function(k, default) if (is.null(opt[[k]])) default else tolower(opt[[k]]) %in% c("true", "1", "yes")

outdir <- opt[["outdir"]] %||% "lc_output"
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "lc"
ms_run_start(outdir, prefix, module = "latent-class")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"latent-class",outdir,prefix)
alpha <- num_opt("alpha", 0.05)
seed <- int_opt("seed", 20260814)
set.seed(seed)
force <- .ms_cli_bool(opt[["force"]])

var_labels <- NULL
if (!is.null(opt[["var-labels"]]) && !is.null(opt[["var-labels-file"]])) {
  stop("MS_INVALID_PARAMETER: pass either --var-labels or --var-labels-file, not both.", call. = FALSE)
}
if (!is.null(opt[["var-labels"]])) {
  var_labels <- parse_kv_list(opt[["var-labels"]])
} else if (!is.null(opt[["var-labels-file"]])) {
  if (!file.exists(opt[["var-labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["var-labels-file"]]), call. = FALSE)
  lf <- utils::read.csv(opt[["var-labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) stop("MS_INVALID_PARAMETER: --var-labels-file must have columns 'variable,label'.", call. = FALSE)
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}

dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

k_range <- parse_k_range(opt[["k-range"]])
k_selected <- int_opt("k-selected", NA_integer_)
k_rationale <- opt[["k-rationale"]]
min_class_pct_floor <- num_opt("min-class-pct-floor", 1.0)
min_class_pct_warn <- num_opt("min-class-pct-warn", 5.0)
entropy_floor <- num_opt("entropy-floor", 0.50)
step_method <- opt[["step"]] %||% "three_step_pcd"
pcd_draws <- int_opt("pcd-draws", 20)
reference_class_opt <- opt[["reference-class"]] %||% "largest"
blrt_opt <- opt[["blrt"]] %||% "auto"
blrt_nboot <- int_opt("blrt-nboot", 100)
blrt_maxiter <- int_opt("blrt-maxiter", 3000)

weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
n_svy_given <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy_given > 0 && n_svy_given < 3) {
  stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given (all three or none).", call. = FALSE)
}
survey_declared <- n_svy_given == 3
svy_nest <- if (survey_declared) bool_opt("nest", TRUE) else TRUE

outcome_var <- opt[["outcome"]]; outcome_type <- opt[["outcome-type"]]; time_var_outcome <- opt[["time"]]
model1 <- csv_list(opt[["model1"]]); model2 <- csv_list(opt[["model2"]]); model3 <- csv_list(opt[["model3"]])
if (length(model2) && !all(model2 %in% model3)) stop("MS_MODEL_NOT_NESTED: --model2 must be a subset of --model3.", call. = FALSE)
# Fail fast, at argument-validation time, rather than ~2 minutes into fitting
# inside fit_outcome_one()'s str2lang(NULL) -> uninformative internal R
# error. A Cox outcome always needs a follow-up-time column in addition to
# the event indicator; --outcome-type cox with no --time (CLI) or no
# outcome.time (spec.yaml, see the spec-reader mapping above) is refused
# here with an actionable message instead.
if (!is.null(outcome_var) && identical(outcome_type, "cox") && (is.null(time_var_outcome) || !nzchar(time_var_outcome))) {
  stop("MS_MISSING_PARAMETER: --time is required when --outcome-type cox (a Cox model needs a follow-up-time column in addition to --outcome as the event indicator; via --spec, set outcome.time in spec.yaml).", call. = FALSE)
}

# --class-labels 'N=Label text;N=Label text' (spec sec 9.4, MUST-15). Rejected
# outright if any label carries a value-judgment word (LC_BANNED_LABEL_WORDS,
# lc_report.R) -- naming a class "healthy"/"unhealthy" etc is exactly the
# mistake sec 9.4's MUST/NEVER rule and QC rule LC-10 exist to catch, so this
# is refused at parse time rather than merely flagged after the fact.
class_labels_opt <- NULL
if (!is.null(opt[["class-labels"]])) {
  class_labels_opt <- parse_kv_list(opt[["class-labels"]])
  bad_hits <- unlist(lapply(class_labels_opt, check_label_value_judgment))
  if (length(bad_hits)) {
    stop(sprintf("MS_INVALID_PARAMETER: --class-labels contains value-judgment word(s) not allowed as a class name (sec 9.4): %s. Name classes by what they look like (e.g. 'high comorbidity burden'), never by whether they are good or bad.", paste(unique(bad_hits), collapse = ", ")), call. = FALSE)
  }
}
#' Reader-facing class label: "Class N" if no --class-labels were given (or
#' none was declared for class N), else "Class N (declared label)". Every
#' place a class is named in a drafted sentence, table header, or figure
#' routes through this ONE function so a declared label appears verbatim
#' everywhere by construction (LC-10) rather than by hand-typing it twice.
class_label_for <- function(j) {
  if (is.null(class_labels_opt)) return(sprintf("Class %d", j))
  lbl <- class_labels_opt[[as.character(j)]]
  if (is.null(lbl) || !nzchar(lbl)) sprintf("Class %d", j) else sprintf("Class %d (%s)", j, lbl)
}

register_lc_templates()

# ============================================================================
# ============================ CROSS-SECTIONAL MODE ==========================
# ============================================================================
if (mode == "cross_sectional") {
  indicators <- csv_list(opt[["indicators"]])
  if (length(indicators) < 3) stop("MS_INVALID_INDICATORS: --indicators needs >= 3 columns (a latent-class model needs a set of indicators, not a single exposure -- sec 1.3's reverse-trigger rule).", call. = FALSE)
  scale <- opt[["indicator-scale"]] %||% stop("MS_INVALID_INDICATORS: --indicator-scale is required (binary|ordinal|continuous|mixed).", call. = FALSE)
  if (!scale %in% c("binary", "ordinal", "continuous", "mixed")) stop("MS_INVALID_INDICATORS: --indicator-scale must be binary|ordinal|continuous|mixed.", call. = FALSE)
  missing_strategy <- opt[["missing"]] %||% stop("MS_MISSING_STRATEGY: --missing complete_case|fiml is required, no default (sec 6.4/13.1).", call. = FALSE)
  if (!missing_strategy %in% c("complete_case", "fiml")) stop("MS_MISSING_STRATEGY: --missing must be complete_case or fiml.", call. = FALSE)
  if (scale %in% c("continuous", "mixed") && missing_strategy == "fiml") {
    stop("MS_INVALID_PARAMETER: --missing fiml is only supported on the poLCA (categorical-indicator) path; mclust::Mclust() is complete-case only (sec 6.1).", call. = FALSE)
  }
  standardize <- opt[["standardize"]]
  if (scale %in% c("continuous", "mixed") && is.null(standardize)) {
    stop("MS_INVALID_PARAMETER: --standardize auto|zscore|none is required when indicator-scale is continuous or mixed (raw-scale BIC is not comparable across standardizations, sec 13.1).", call. = FALSE)
  }
  # --engine auto (the documented default, whether it comes from omitting
  # --engine entirely or from typing "--engine auto" explicitly) MUST resolve
  # to the scale-based default engine before any dispatch below. The
  # previous `opt[["engine"]] %||% default` only applied the default when
  # --engine was OMITTED -- an explicit "--engine auto" set opt[["engine"]]
  # to the literal string "auto", which is neither "poLCA" nor "mclust", so
  # every `if (engine == "poLCA") ... else <mclust path>` silently took the
  # mclust (Gaussian mixture) branch regardless of indicator scale.
  engine_opt <- opt[["engine"]] %||% "auto"
  engine <- if (identical(engine_opt, "auto")) {
    if (scale == "continuous") "mclust" else "poLCA"
  } else if (engine_opt %in% c("poLCA", "mclust")) {
    engine_opt
  } else {
    stop(sprintf("MS_INVALID_PARAMETER: --engine must be one of auto|poLCA|mclust for --mode cross_sectional (lcmm is trajectory-only); got '%s'.", engine_opt), call. = FALSE)
  }
  nrep <- int_opt("nrep", 50)
  polca_maxiter <- int_opt("maxiter", 5000)
  structure_scan_opt <- opt[["structure-scan"]] %||% "default"

  missing_cols <- setdiff(indicators, names(dat))
  if (length(missing_cols)) stop(sprintf("MS_MISSING_COLUMNS: indicator column(s) not found: %s", paste(missing_cols, collapse = ", ")), call. = FALSE)

  msg("[1/8] preparing the analytic sample (missing = %s)", missing_strategy)
  ind_df_raw <- dat[, indicators, drop = FALSE]
  if (missing_strategy == "complete_case") {
    keep <- stats::complete.cases(ind_df_raw)
    dat_an <- dat[keep, , drop = FALSE]
    na_rm_flag <- TRUE
  } else {
    dat_an <- dat
    na_rm_flag <- FALSE
  }
  ms_flow_counts(nrow(dat), nrow(dat_an), "class_sample", unit = "participants with observed indicators")
  n_total <- nrow(dat); n_an <- nrow(dat_an)
  # rows (of the full input) that entered the class model; WP-D4 domain bookkeeping
  in_class_sample <- if (missing_strategy == "complete_case") keep else rep(TRUE, nrow(dat))
  msg("      n_total = %d ; n_analytic = %d (missing_strategy = %s)", n_total, n_an, missing_strategy)

  if (engine == "poLCA") {
    ind_df <- dat_an[, indicators, drop = FALSE]
    ind_df[] <- lapply(ind_df, function(x) as.integer(factor(x)))
    fit_data <- ind_df
  } else {
    if (!all(vapply(dat_an[, indicators, drop = FALSE], is.numeric, logical(1)))) {
      stop("MS_INVALID_INDICATORS: engine=mclust requires all --indicators to be numeric (continuous). For mixed-scale indicators, discretize the continuous ones first and use engine=poLCA instead (sec 1.3).", call. = FALSE)
    }
    X <- as.matrix(dat_an[, indicators, drop = FALSE])
    if (identical(standardize %||% "auto", "zscore") || identical(standardize, "auto")) {
      X <- scale(X)
    }
    fit_data <- as.data.frame(X)
  }

  msg("[2/8] fitting k = %s (engine = %s%s)", paste(range(k_range), collapse = ".."), engine,
      if (engine == "mclust") sprintf(", structure_scan = %s", structure_scan_opt) else "")

  fits <- list()
  # Raw (uncollapsed) k x structure grid, mclust only -- kept separately so
  # the grid CSV can be rewritten if LC-01 expansion adds more k's below
  # (the collapsed `fits` loses the per-structure detail select_best_fit_per_k()
  # discards).
  fits_grid <- NULL
  if (engine == "poLCA") {
    # E6: ms_step() so the MS_ENGINE_NONCONVERGENCE warning lands in qc/<prefix>_conditions.csv (engine warnings)
    for (k in k_range) fits[[length(fits) + 1]] <- ms_step("fit_poLCA", fit_poLCA_k(fit_data, indicators, k, nrep = nrep, maxiter = polca_maxiter, na_rm = na_rm_flag, verbose = FALSE), analysis_id = sprintf("k%d", k))
    ms_tab <- build_model_selection_table(fits, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = FALSE)
  } else {
    structures <- if (structure_scan_opt == "none") "VVV" else if (structure_scan_opt == "full") LC_LPA_STRUCTURES_FULL else LC_LPA_STRUCTURES_DEFAULT
    for (k in k_range) for (st in structures) {
      fi <- fit_mclust_k(fit_data, k, st)
      fits[[length(fits) + 1]] <- fi
    }
    fits_grid <- fits
    ms_grid <- build_model_selection_table(fits_grid, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = TRUE)
    utils::write.csv(ms_grid, file.path(outdir, "tables", paste0(prefix, "_model_selection_grid.csv")), row.names = FALSE)
    # Main table = one row per k (best non-disqualified structure by BIC; if
    # every structure at some k was disqualified, that k STILL gets a row --
    # MUST-14 forbids a k silently vanishing from the table).
    fits <- select_best_fit_per_k(fits)
    ms_tab <- build_model_selection_table(fits, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = TRUE)
  }

  ic_ub <- detect_ic_at_upper_bound(ms_tab)
  lc01_hit <- isTRUE(any(ic_ub, na.rm = TRUE))
  if (lc01_hit) {
    msg("      LC-01: IC minimum at k upper bound (%s) -- attempting to expand k_max by 2", paste(names(ic_ub)[!is.na(ic_ub) & ic_ub], collapse = ","))
    k_extra <- (max(k_range) + 1):(max(k_range) + 2)
    for (k in k_extra) {
      if (engine == "poLCA") {
        fits[[length(fits) + 1]] <- ms_step("fit_poLCA", fit_poLCA_k(fit_data, indicators, k, nrep = nrep, maxiter = polca_maxiter, na_rm = na_rm_flag, verbose = FALSE), analysis_id = sprintf("k%d", k))
      } else {
        best_st <- fits[[which.min(vapply(fits, function(f) if (isTRUE(f$converged)) f$bic %||% Inf else Inf, numeric(1)))]]$structure %||% "VVV"
        fi_extra <- fit_mclust_k(fit_data, k, best_st)
        fits[[length(fits) + 1]] <- fi_extra
        fits_grid[[length(fits_grid) + 1]] <- fi_extra
      }
    }
    ms_tab <- build_model_selection_table(fits, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = engine == "mclust")
    ic_ub <- detect_ic_at_upper_bound(ms_tab)
    if (engine == "mclust") {
      # Keep tables/*_model_selection_grid.csv in sync with the (possibly
      # expanded) main table -- previously the grid CSV was written BEFORE
      # this block ran and never touched again, so a reader comparing the
      # two would see k values in model_selection.csv that
      # model_selection_grid.csv had no rows for at all.
      ms_grid <- build_model_selection_table(fits_grid, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = TRUE)
      utils::write.csv(ms_grid, file.path(outdir, "tables", paste0(prefix, "_model_selection_grid.csv")), row.names = FALSE)
    }
  }

  n_analytic_by_k <- ms_tab$n_analytic[ms_tab$converged]
  k1_present <- 1 %in% ms_tab$k

  msg("[2b/8] BLRT (blrt = %s)", blrt_opt)
  blrt_requested <- !identical(blrt_opt, "never")
  blrt_tab <- NULL
  if (blrt_requested && engine == "mclust") {
    # LPA: mclust::mclustBootstrapLRT() is fast enough to run by default
    # (P2 sec 4.4: ~1.6s for a full k range on n=145) -- default ON.
    best_struct <- ms_tab$structure[which.min(ifelse(ms_tab$disqualified | !ms_tab$converged, Inf, ms_tab$BIC))] %||% "VVV"
    blrt_tab <- tryCatch(blrt_mclust(fit_data, best_struct, max(ms_tab$k), nboot = blrt_nboot), error = function(e) NULL)
    if (!is.null(blrt_tab) && is.data.frame(blrt_tab)) {
      utils::write.csv(blrt_tab, file.path(outdir, "tables", paste0(prefix, "_blrt.csv")), row.names = FALSE)
      ms_tab$BLRT_p <- blrt_tab$blrt_p_display[match(ms_tab$k, blrt_tab$k)]
      ms_tab$BLRT_nboot <- blrt_tab$blrt_nboot[match(ms_tab$k, blrt_tab$k)]
    } else blrt_requested <- FALSE
  } else if (blrt_requested && engine == "poLCA") {
    # LCA: no native BLRT (P2 sec 4). Cost-gated (sec 4.4): only run the
    # single adjacent pair around k_selected when n*k_max is small enough to
    # be affordable in an interactive run; otherwise skip and say why.
    cost_ok <- identical(blrt_opt, "always") || (n_an * max(ms_tab$k) <= 3000)
    if (cost_ok && k_selected > 1) {
      fkm1 <- Filter(function(f) f$k == k_selected - 1, fits)
      fk <- Filter(function(f) f$k == k_selected, fits)
      if (length(fkm1) && length(fk) && isTRUE(fkm1[[1]]$converged) && isTRUE(fk[[1]]$converged)) {
        br <- tryCatch(blrt_poLCA(fit_data, indicators, fkm1[[1]], fk[[1]], nrep = min(5, nrep), maxiter = blrt_maxiter, nboot = blrt_nboot), error = function(e) NULL)
        if (!is.null(br)) {
          blrt_tab <- data.frame(k_minus_1 = k_selected - 1, k = k_selected, blrt_stat = br$obs_stat,
                                  blrt_p = br$p, blrt_nboot = br$nboot, blrt_p_display = br$p_display,
                                  blrt_nboot_valid = br$nboot_valid, blrt_n_nonconverged = br$n_nonconverged, stringsAsFactors = FALSE)
          if (br$n_nonconverged > 0) {
            # E6: replicates that did not converge are excluded from the p-value; count them (conditions file + Methods)
            ms_step("blrt_poLCA", warning(sprintf("MS_BLRT_REPLICATES_NONCONVERGED: %d of %d BLRT bootstrap replicates did not converge (poLCA maxiter) and were excluded from the p-value (%d valid).",
                            br$n_nonconverged, br$nboot, br$nboot_valid), call. = FALSE))
          }
          utils::write.csv(blrt_tab, file.path(outdir, "tables", paste0(prefix, "_blrt.csv")), row.names = FALSE)
        }
      }
    } else {
      blrt_requested <- FALSE
    }
  } else {
    blrt_requested <- FALSE
  }
  blrt_cost_note <- if (engine == "poLCA" && !blrt_requested) sprintf(
    "BLRT was not computed for the LCA solution (computational cost scales roughly linearly with k for poLCA's parametric bootstrap, P2 sec 4.4; n*k_max = %d exceeds the 3000 auto-run threshold). k selection relied on BIC/aBIC, minimum class size, and interpretability instead.",
    n_an * max(ms_tab$k)) else NULL

  sel_fit <- Filter(function(fi) fi$k == k_selected, fits)
  if (!length(sel_fit) || !isTRUE(sel_fit[[1]]$converged)) {
    # E6: say WHY (poLCA maxiter exhaustion is no longer silently treated as convergence)
    why_nc <- if (length(sel_fit) && isTRUE(sel_fit[[1]]$hit_maxiter)) sprintf(" (poLCA reached maxiter: numiter=%s of maxiter=%s; raise --maxiter / --nrep)", format(sel_fit[[1]]$numiter), format(sel_fit[[1]]$maxiter)) else ""
    stop(sprintf("MS_INVALID_PARAMETER: k_selected=%d did not converge or was not fitted%s -- widen --k-range.", k_selected, why_nc), call. = FALSE)
  }
  sel_fit <- sel_fit[[1]]

  msg("[3/8] relabeling classes (ascending on %s)", indicators[1])
  if (is.null(sel_fit$class_order_stat)) {
    if (engine == "poLCA") {
      # First indicator's class-conditional expected level (weighted mean of
      # level index by probability) -- a monotone, comparable ordering
      # statistic for categorical items (sec 6.6, MUST-5).
      p1 <- sel_fit$probs[[1]]
      levs <- seq_len(ncol(p1))
      stat1 <- as.vector(p1 %*% levs)
      order_stat <- matrix(stat1, ncol = 1)
      for (j in seq_along(indicators)[-1]) {
        pj <- sel_fit$probs[[j]]
        order_stat <- cbind(order_stat, as.vector(pj %*% seq_len(ncol(pj))))
      }
      sel_fit$class_order_stat <- order_stat
    }
  }
  perm <- compute_class_order(sel_fit$class_order_stat)
  sel_fit <- apply_class_relabel(sel_fit, perm)
  writeLines(jsonlite::toJSON(sel_fit$class_relabel_map, auto_unbox = TRUE), file.path(outdir, "provenance", paste0(prefix, "_class_relabel.json")))

  posterior <- sel_fit$posterior
  modal <- modal_class_vector(posterior)
  k_sel <- ncol(posterior)

  # ms_tab (Table 1) was built from `fits` BEFORE the deterministic class
  # relabeling above was applied (relabeling only ever touched sel_fit) --
  # its `class_sizes` string for k_selected therefore reported n's in the
  # OLD, pre-relabel class order while every other table/the drafted prose
  # used the relabeled order. Overwrite just that one row's class_sizes with
  # the relabeled n's so Table 1 and Table 2 (class_adequacy, built from the
  # already-relabeled `posterior`) agree about which class has which n.
  ms_tab$class_sizes[ms_tab$k == k_selected] <- paste(class_adequacy(posterior)$n_modal, collapse = "/")

  msg("[4/8] class adequacy + small-class + Salsa checks")
  ca <- class_adequacy(posterior)
  small_flags <- small_class_check(dat_an[, indicators, drop = FALSE], modal, min_class_pct_warn = min_class_pct_warn)
  class_means_std <- t(sapply(seq_len(k_sel), function(j) {
    vapply(indicators, function(v) {
      x <- dat_an[[v]]
      xz <- if (is.numeric(x)) (x - mean(x, na.rm = TRUE)) / (stats::sd(x, na.rm = TRUE) %||% 1) else as.numeric(as.factor(x))
      mean(xz[modal == j], na.rm = TRUE)
    }, numeric(1))
  }))
  salsa <- salsa_detector(class_means_std)

  disq_row <- ms_tab[ms_tab$k == k_selected, , drop = FALSE]
  k_disqualified <- nrow(disq_row) > 0 && isTRUE(disq_row$disqualified[1])

  msg("[5/8] weighted prevalence%s", if (survey_declared) "" else " (skipped: no survey design declared)")
  weighted_prev <- NULL
  if (survey_declared) {
    des_full <- build_design(dat_an, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
    des_full$variables$.lc_class <- modal
    weighted_prev <- weighted_class_prevalence(des_full)
  }
  ca$pct_modal_weighted <- if (!is.null(weighted_prev)) weighted_prev$pct_modal_weighted[match(ca$class, weighted_prev$class)] else NA_real_

  msg("[6/8] outcome step (%s)", if (!is.null(outcome_var)) sprintf("outcome = %s, step = %s", outcome_var, step_method) else "no --outcome given, typology-only run")
  eff <- NULL; et <- new_effect_table(); reference_label <- NULL; reference_pct <- NA_real_; reference_n <- NA_integer_
  outcome_ran <- !is.null(outcome_var)
  n_out_primary <- NA_integer_
  if (!is.null(outcome_var)) {
    eff <- effect_label(outcome_type)
    ref_class <- if (identical(reference_class_opt, "largest")) ca$class[which.max(ca$n_modal)] else as.integer(reference_class_opt)
    reference_label <- class_label_for(ref_class)
    reference_pct <- ca$pct_modal_unweighted[ca$class == ref_class]
    reference_n <- ca$n_modal[ca$class == ref_class]
    class_f_levels <- c(ref_class, setdiff(seq_len(k_sel), ref_class))
    # WP-D4: the single design of the class-to-outcome step, on ALL input rows
    # (domains are reached per tier with lc_design_domain(), never by filtering).
    des_all_fd <- if (survey_declared) lc_full_design(dat, in_class_sample, weights, svy_strata, svy_psu, svy_nest) else NULL

    d_out <- dat_an
    d_out$.lc_class <- modal

    # Model 1/2/3 progressive adjustment (spec sec 9.3, Table 4): --model3
    # is always fit under analysis_id "model3" (the module's long-standing
    # default outcome model); --model1/--model2 are ADDITIONALLY fit, tagged
    # model1/model2, only when the user explicitly passed those flags --
    # accepting and nesting-validating them and then never using them (the
    # pre-fix behaviour) silently drops the request instead.
    model_tiers <- list(model3 = model3)
    if (!is.null(opt[["model2"]])) model_tiers <- c(list(model2 = model2), model_tiers)
    if (!is.null(opt[["model1"]])) model_tiers <- c(list(model1 = model1), model_tiers)
    model_tier_ids <- intersect(c("model1", "model2", "model3"), names(model_tiers))

    # MAJOR-1 fix: in this suite's convention "Model 3" means fully adjusted.
    # When no --model1/--model2/--model3 flag was given at all, the sole
    # implicit tier above is still keyed "model3" but carries ZERO
    # covariates -- an unadjusted (crude) fit tagged and narrated as "Model
    # 3" is a real, reader-facing lie about what was adjusted for. Relabel
    # that one covariate-free tier "model1" (Crude) instead. (--model2 is
    # required to be a subset of --model3, so an empty --model3 forces an
    # empty --model2 too when both are given -- this covers that case as
    # well, since model_tier_ids is then still exactly "model3".)
    if (identical(model_tier_ids, "model3") && length(model_tiers[["model3"]]) == 0) {
      names(model_tiers) <- "model1"
      model_tier_ids <- "model1"
    }
    # The tier that is reported in the drafted Results/forest figure -- the
    # MOST adjusted tier that was actually fit this run (model3 if given,
    # else model2, else model1/the relabeled crude tier above). Referenced
    # instead of a hardcoded "model3" everywhere downstream so the prose,
    # the table, and the figure can never name three different things as
    # "the" reported estimate.
    primary_tier_id <- utils::tail(model_tier_ids, 1)

    # Reader-facing term labels (never leave a raw R factor-term string like
    # ".cls2" in a deliverable -- historical audit lesson, see this module's
    # SKILL.md / references/troubleshooting.md).
    clean_cls_term <- function(term_vec) {
      lvl <- as.integer(sub("^\\.cls", "", term_vec))
      sprintf("%s vs %s (reference)", vapply(lvl, class_label_for, character(1)), reference_label)
    }

    fit_outcome_one <- function(data_rows, class_vec, covars) {
      dd <- data_rows
      dd$.cls <- factor(class_vec, levels = class_f_levels)
      rhs <- paste(c(".cls", covars), collapse = " + ")
      f <- stats::as.formula(sprintf("%s ~ %s", if (outcome_type == "cox") sprintf("survival::Surv(%s, %s)", time_var_outcome, outcome_var) else outcome_var, rhs))
      m <- tryCatch({
        if (outcome_type == "cox") survival::coxph(f, data = dd)
        else if (outcome_type == "logistic") stats::glm(f, data = dd, family = stats::binomial())
        else if (outcome_type == "poisson") stats::glm(f, data = dd, family = stats::poisson())
        else stats::lm(f, data = dd)
      }, error = function(e) e)
      if (inherits(m, "error")) return(NULL)
      cf <- stats::coef(m); se <- sqrt(diag(stats::vcov(m)))
      cls_terms <- grepl("^\\.cls", names(cf))
      data.frame(term = names(cf)[cls_terms], estimate = unname(cf[cls_terms]), se = unname(se[cls_terms]), stringsAsFactors = FALSE)
    }

    for (tier_id in model_tier_ids) {
      covars <- model_tiers[[tier_id]]
      complete_cols <- unique(c(outcome_var, time_var_outcome, covars))
      keep_t <- stats::complete.cases(d_out[, complete_cols[complete_cols %in% names(d_out)], drop = FALSE])
      n_out <- sum(keep_t)
      dd_t <- d_out[keep_t, , drop = FALSE]
      posterior_t <- posterior[keep_t, , drop = FALSE]

      modal_est <- fit_outcome_one(dd_t, modal[keep_t], covars)
      pcd_raw <- pseudo_class_draws(posterior_t, function(draw) {
        r <- fit_outcome_one(dd_t, draw, covars)
        if (is.null(r)) return(list(coef = rep(NA_real_, k_sel - 1), se = rep(NA_real_, k_sel - 1)))
        list(coef = stats::setNames(r$estimate, r$term), se = stats::setNames(r$se, r$term))
      }, D = pcd_draws, seed = seed)
      pcd_est <- data.frame(term = pcd_raw$term, estimate = pcd_raw$estimate, se = pcd_raw$se, stringsAsFactors = FALSE)

      # True posterior-probability-weighted arm (MUST-9, P2 sec 7.5): stack
      # the analytic rows K times (once per class), case-weight each
      # pseudo-row by that subject's posterior probability of the class it
      # represents, and fit ONCE -- distinct from the SURVEY-weighted arm
      # below, which is a complex-sampling correction, not a classification-
      # uncertainty correction. Variance is cluster-robust by subject
      # (coxph's own cluster= argument; sandwich::vcovCL for glm when
      # available) because each subject contributes k correlated pseudo-rows
      # and the naive model-based SE on the stacked frame is anti-conservative.
      posterior_weighted_est <- NULL
      pw_stack <- posterior_weighted_rows(dd_t, posterior_t, class_f_levels)
      rhs_pw <- paste(c(".cls", covars), collapse = " + ")
      f_pw <- stats::as.formula(sprintf("%s ~ %s", if (outcome_type == "cox") sprintf("survival::Surv(%s, %s)", time_var_outcome, outcome_var) else outcome_var, rhs_pw))
      m_pw <- tryCatch({
        if (outcome_type == "cox") survival::coxph(f_pw, data = pw_stack, weights = pw_stack$.pw, cluster = pw_stack$.subj_id)
        else if (outcome_type == "logistic") stats::glm(f_pw, data = pw_stack, family = stats::quasibinomial(), weights = pw_stack$.pw)
        else if (outcome_type == "poisson") stats::glm(f_pw, data = pw_stack, family = stats::quasipoisson(), weights = pw_stack$.pw)
        else stats::lm(f_pw, data = pw_stack, weights = pw_stack$.pw)
      }, error = function(e) e)
      if (!inherits(m_pw, "error")) {
        cf_pw <- stats::coef(m_pw)
        cls_terms_pw <- grepl("^\\.cls", names(cf_pw))
        se_pw <- if (outcome_type == "cox") {
          sqrt(diag(m_pw$var)) # coxph(cluster=) already returns the robust sandwich covariance in $var
        } else if (requireNamespace("sandwich", quietly = TRUE)) {
          tryCatch(sqrt(diag(sandwich::vcovCL(m_pw, cluster = pw_stack$.subj_id))), error = function(e) sqrt(diag(stats::vcov(m_pw))))
        } else {
          sqrt(diag(stats::vcov(m_pw))) # naive fallback (sandwich not installed); anti-conservative, see Methods
        }
        if (length(se_pw) == length(cf_pw)) {
          posterior_weighted_est <- data.frame(term = names(cf_pw)[cls_terms_pw], estimate = unname(cf_pw[cls_terms_pw]),
                                                se = unname(se_pw[cls_terms_pw]), stringsAsFactors = FALSE)
        }
      }

      weighted_est <- NULL; design_df_val <- NA_real_
      if (survey_declared) {
        # WP-D4: subpopulation analysis. The design lives on ALL input rows
        # (des_all_fd, built once before the tier loop); this tier's domain =
        # rows used by the class model AND complete on the outcome/time/
        # covariates (dd_t). Filtering first and calling svydesign() on dd_t
        # dropped the PSUs/strata of every excluded row from the variance.
        in_dom_t <- logical(nrow(dat)); in_dom_t[which(in_class_sample)[keep_t]] <- TRUE
        modal_full <- rep(NA_integer_, nrow(dat)); modal_full[in_class_sample] <- modal
        des_out <- lc_design_domain(des_all_fd, in_dom_t,
                                    columns = list(.cls = factor(modal_full, levels = class_f_levels)))
        rhs_w <- paste(c(".cls", covars), collapse = " + ")
        fw <- stats::as.formula(sprintf("%s ~ %s", if (outcome_type == "cox") sprintf("survival::Surv(%s, %s)", time_var_outcome, outcome_var) else outcome_var, rhs_w))
        # This library's own documented lonely-PSU default (attr
        # ms_lonely_psu_default, set by build_design(), normally "adjust")
        # must be honoured here -- base R's survey.lonely.psu default is
        # "fail", under which svycoxph/svyglm throw on a stratum with only
        # one PSU (the single most common NHANES/domain situation).
        old_lonely <- getOption("survey.lonely.psu")
        options(survey.lonely.psu = attr(des_out, "ms_lonely_psu_default") %||% "adjust")
        mw <- tryCatch(if (outcome_type == "cox") survey::svycoxph(fw, design = des_out) else survey::svyglm(fw, design = des_out,
                        family = switch(outcome_type, logistic = stats::quasibinomial(), poisson = stats::quasipoisson(), stats::gaussian())),
                        error = function(e) e)
        options(survey.lonely.psu = old_lonely)
        if (!inherits(mw, "error")) {
          cf <- stats::coef(mw); se <- sqrt(diag(stats::vcov(mw)))
          cls_terms <- grepl("^\\.cls", names(cf))
          weighted_est <- data.frame(term = names(cf)[cls_terms], estimate = unname(cf[cls_terms]), se = unname(se[cls_terms]), stringsAsFactors = FALSE)
          design_df_val <- as.numeric(survey::degf(des_out))
        }
      }

      if (!is.null(modal_est)) modal_est$term <- clean_cls_term(modal_est$term)
      if (!is.null(pcd_est)) pcd_est$term <- clean_cls_term(pcd_est$term)
      if (!is.null(posterior_weighted_est)) posterior_weighted_est$term <- clean_cls_term(posterior_weighted_est$term)
      if (!is.null(weighted_est)) weighted_est$term <- clean_cls_term(weighted_est$term)

      # BLOCKER-4 fix: when a complex survey design is declared, the
      # design-appropriate primary class-to-outcome estimator is the
      # survey-weighted arm (MUST-10 for the NHANES/complex-survey route) --
      # never an unweighted arm silently flagged primary while the Methods
      # paragraph tells the reader every association was survey-weighted.
      # Only override when the survey-weighted fit for THIS tier actually
      # succeeded; if it errored (weighted_est is NULL) fall back to
      # --step's normal (unweighted) primary-arm choice rather than leaving
      # this tier's contrasts with no primary arm flagged at all.
      primary_override_this_tier <- if (survey_declared && !is.null(weighted_est)) "Survey-weighted" else NULL
      et <- build_class_outcome_rows(et, analysis_id = tier_id, effect_type = eff$abbr, ratio = eff$ratio,
                                      modal_est = modal_est, pcd_est = pcd_est,
                                      posterior_weighted_est = posterior_weighted_est, weighted_est = weighted_est,
                                      reference_class_label = reference_label, n_unweighted = n_out,
                                      class_pct = ca$pct_modal_unweighted, class_n = ca$n_modal,
                                      step_method = step_method, design_df = design_df_val,
                                      primary_panel_override = primary_override_this_tier, alpha = alpha)
      if (identical(tier_id, primary_tier_id)) n_out_primary <- n_out
    }
  }

  msg("[7/8] by-class Table 1 + drafts")
  external_vars <- setdiff(names(dat_an), c(indicators, ".lc_class"))
  # Survey design variables (weight/strata/PSU) and the outcome/time-to-event
  # variable are never a meaningful "external characteristic" for this
  # table -- they either describe the sampling design, not the person, or
  # they ARE the thing class membership is later tested against, and a
  # descriptive by-class comparison of them (with a P-value) is not a
  # sensible use of Table 3.
  external_vars <- setdiff(external_vars, c(weights, svy_strata, svy_psu, outcome_var, time_var_outcome))
  external_vars <- external_vars[vapply(dat_an[external_vars], function(x) is.numeric(x) || is.character(x) || is.factor(x), logical(1))]
  # Drop apparent identifier columns (every value unique) -- these are never
  # a meaningful "external characteristic" and would otherwise clutter Table
  # 3 with a raw ID column.
  external_vars <- external_vars[vapply(dat_an[external_vars], function(x) length(unique(x)) < nrow(dat_an), logical(1))]
  external_vars_n_before_trunc <- length(external_vars)
  external_vars <- head(external_vars, 15) # keep the table readable; user can pass --var-labels for the ones that matter
  external_vars_truncated <- external_vars_n_before_trunc > length(external_vars)
  t1 <- table1_by_class(dat_an, indicators, external_vars, modal)

  ent_sel <- ms_tab$entropy[ms_tab$k == k_selected][1]
  ent_word <- entropy_quality_word(ent_sel)
  full_names <- c(binary = "latent class analysis", ordinal = "latent class analysis",
                   continuous = "latent profile analysis", mixed = "latent class analysis")
  abbrev <- if (engine == "poLCA") "LCA" else "LPA"
  # The count and identity of covariance structures actually searched (LC-01
  # expansion, when it fires, may have appended fits at additional k using
  # only ONE structure -- `structures` still names every structure the GRID
  # itself was built from, which is what the Methods sentence must describe,
  # not a hardcoded reference to LC_LPA_STRUCTURES_DEFAULT regardless of
  # --structure-scan).
  structures_used <- if (engine == "mclust") structures else NULL
  appa_min_v <- min(ca$appa, na.rm = TRUE); appa_max_v <- max(ca$appa, na.rm = TRUE)
  occ_min_v <- min(ca$occ, na.rm = TRUE); occ_max_v <- max(ca$occ, na.rm = TRUE)
  appa_note <- if (is.finite(appa_min_v) && appa_min_v >= 0.70) "all >= 0.70" else "the lowest class fell below the 0.70 adequacy threshold (LC-02)"
  occ_low_cls <- ca$class[!is.na(ca$occ) & ca$occ < 5.0]
  occ_note <- if (length(occ_low_cls)) sprintf(" Class(es) %s had an odds of correct classification below 5.0 (Lennon 2018's adequacy threshold, PMID 29982203).", paste(occ_low_cls, collapse = ", ")) else ""
  methods_lines <- c(
    sprintf("A %s (%s) was fitted to %d indicators (%s) on an analytic sample of n=%d (missing-data strategy: %s).",
            full_names[[scale]], abbrev, length(indicators), scale, n_an, missing_strategy),
    sprintf("Models were fitted for k=%d to k=%d classes%s; a k=1 baseline was included to assess whether the data supported any class structure at all.",
            min(ms_tab$k), max(ms_tab$k), if (engine == "mclust") sprintf(" across %d covariance structure(s) (--structure-scan %s: %s)", length(unique(structures_used)), structure_scan_opt, paste(unique(structures_used), collapse = ", ")) else ""),
    sprintf("The %d-class solution was selected (%s).", k_selected, k_rationale),
    fill("lc.entropy.report", list(k = as.character(k_selected), entropy = ent_sel, quality = ent_word)),
    if (outcome_ran && !is.na(ent_sel) && ent_sel < 0.80) fill("lc.entropy.low", list(method = lc_entropy_low_clause(step_method, ent_sel))) else NULL,
    fill("lc.appa.report", list(appa_min = appa_min_v, appa_max = appa_max_v, occ_min = occ_min_v, occ_max = occ_max_v,
                                 appa_note = appa_note, occ_note = occ_note)),
    if (survey_declared) fill("lc.methods.weights", list(mode = ucfirst(sprintf("%s (%s)", full_names[[scale]], abbrev)), n = n_an,
                                                          outcome = reader_label_or(outcome_var, var_labels, "the outcome"),
                                                          design = "complex survey", strata = reader_label_or(svy_strata, var_labels, "sampling strata"),
                                                          psu = reader_label_or(svy_psu, var_labels, "primary sampling units"), weight = reader_label_or(weights, var_labels, "survey weights"),
                                                          df = as.character(survey::degf(des_full)))) else NULL,
    if (blrt_requested && !is.null(blrt_tab)) sprintf("A bootstrap likelihood ratio test (BLRT, %d bootstrap samples) was used as a supplementary class-count criterion; naive chi-square-based p-values for this comparison are not reported because the boundary-parameter likelihood ratio is not chi-square distributed.%s", blrt_nboot,
      if ("blrt_n_nonconverged" %in% names(blrt_tab) && isTRUE(blrt_tab$blrt_n_nonconverged[1] > 0)) sprintf(" %d of the %d bootstrap replicates did not converge and were excluded from the p-value.", blrt_tab$blrt_n_nonconverged[1], blrt_nboot) else "") else blrt_cost_note,
    # MAJOR-2 fix: disclose which covariates each fitted model tier actually
    # contains -- previously this appeared nowhere (not the table footnote,
    # not the Methods prose, not model_spec_hash, which is always NA), so a
    # reader had no way to know what "Model 2" vs "Model 3" was adjusted for
    # in THIS run.
    if (!is.null(outcome_var) && exists("model_tier_ids") && length(model_tier_ids)) sprintf(
      "Class-to-outcome models were adjusted as follows: %s.",
      paste(vapply(model_tier_ids, function(id) sprintf("%s = %s", analysis_id_prose(id),
              if (length(model_tiers[[id]])) paste(reader_labels_or(model_tiers[[id]], var_labels, "Covariate"), collapse = ", ") else "no covariates (crude)"),
            character(1)), collapse = "; ")) else NULL)
  # BLOCKER-4 fix: when a complex survey design is declared, the primary
  # class-to-outcome estimator is the survey-weighted arm (see
  # build_class_outcome_rows()'s primary_panel_override, same rule) -- the
  # drafted Results sentence, the forest figure, and this table must all
  # name the SAME arm as primary, never three different things.
  primary_panel_label <- if (survey_declared) "Survey-weighted" else
    switch(step_method, three_step_pcd = "Pseudo-class draws", three_step_modal = "Modal assignment", "Pseudo-class draws")
  # MINOR fix: a plain comma join with no "and" before the last item reads
  # as a run-on list ("modal-assignment, posterior-probability-weighted
  # estimates") -- build the comparison-arm list with a proper English
  # joiner instead (2 items -> "A and B"; 3 -> "A, B, and C").
  comparison_arms <- c("modal-assignment", "posterior-probability-weighted")
  if (survey_declared) comparison_arms <- c(comparison_arms, sprintf("unweighted %s", step_method_prose(step_method)))
  comparison_arms_txt <- if (length(comparison_arms) <= 1) paste(comparison_arms, collapse = "") else
    paste0(paste(utils::head(comparison_arms, -1), collapse = ", "), if (length(comparison_arms) > 2) ", and " else " and ", utils::tail(comparison_arms, 1))
  results_lines <- c(
    class_size_results_lines(ca, class_label_for),
    if (!is.null(outcome_var)) sprintf("Associations between class membership and %s used %s as the primary estimator; sensitivity estimates are provided in Supplementary Table S1. The reference category was %s (%.1f%% of the analytic sample, n=%d).",
      reader_label_or(outcome_var, var_labels, "the outcome"),
      if (survey_declared) "a survey-weighted model accounting for the complex sampling design" else step_method_prose(step_method),
      reference_label, reference_pct, reference_n) else NULL,
    if (is.data.frame(salsa) && any(salsa$flagged, na.rm = TRUE)) "The selected latent classes differed mainly in overall indicator burden rather than in their relative indicator pattern." else NULL)
  if (!is.null(outcome_var) && nrow(et)) {
    # BLOCKER-1 fix (shared with the forest figure below): the reported
    # tier is primary_tier_id (the most-adjusted tier actually fit this
    # run), never a hardcoded "model3" -- see the MAJOR-1 tier-naming fix
    # above for why "model3" alone was sometimes the wrong tier to read.
    primary_rows <- et[et$analysis_id == primary_tier_id & grepl(sprintf("panel=%s;", primary_panel_label), et$notes, fixed = TRUE), , drop = FALSE]
    if (nrow(primary_rows)) {
      contrast_lines <- vapply(seq_len(nrow(primary_rows)), function(i) {
        r <- primary_rows[i, ]
        dirw <- fmt_direction_word(r$estimate, null_value = if (eff$ratio) 1 else 0)
        sprintf("Compared with %s, %s (%s, %s) had a %s %s (%.2f [%s]; %s).",
                reference_label, sub(" vs .*", "", r$term), analysis_id_prose(primary_tier_id), primary_panel_label, dirw, eff$word,
                r$estimate, fmt_ci(r$ci_low, r$ci_high), fmt_p(r$p_value, style = "full"))
      }, character(1))
      results_lines <- c(results_lines, contrast_lines)
    }
  }

  draft_lines <- c(sprintf("# Latent-class draft -- %s", prefix), "",
                    "## Methods", "", methods_lines, "",
                    "## Results", "", results_lines)

  msg("[8/8] writing output")
  # Display copies are rounded for the rendered .md; the .csv beside each one
  # always keeps full raw precision (a reader should never see
  # "min_class_pct 100.0000000" or "entropy 0.6331888" in a table meant to be
  # read, not parsed).
  ms_disp <- ms_tab
  for (cn in c("AIC", "BIC", "aBIC", "CAIC")) if (cn %in% names(ms_disp)) ms_disp[[cn]] <- round(ms_disp[[cn]], 1)
  for (cn in c("entropy", "min_APPA")) if (cn %in% names(ms_disp)) ms_disp[[cn]] <- round(ms_disp[[cn]], 3)
  if ("min_class_pct" %in% names(ms_disp)) ms_disp$min_class_pct <- round(ms_disp$min_class_pct, 1)
  ms_disp <- reader_table_names(ms_disp, c(k = "Number of classes", loglik = "Log likelihood", npar = "Parameters", AIC = "AIC", BIC = "BIC", aBIC = "Adjusted BIC", CAIC = "CAIC", entropy = "Entropy", min_class_pct = "Smallest class (%)", min_APPA = "Lowest APPA", class_sizes = "Modal class sizes", converged = "Converged", disqualified = "Disqualified", notes = "Notes", n_analytic = "Analytic sample size", BLRT_p = "BLRT P value", BLRT_nboot = "BLRT bootstrap samples"))
  render_md_table(ms_disp, title = "Table 1. Model-selection statistics",
                   footnote = "Adjusted BIC is a sample-size-adjusted information criterion. Interpret the information criteria, class size, classification adequacy, and clinical interpretability together when selecting the number of classes.",
                   path = file.path(outdir, "tables", paste0(prefix, "_model_selection.md")))
  utils::write.csv(ms_tab, file.path(outdir, "tables", paste0(prefix, "_model_selection.csv")), row.names = FALSE)

  ca_disp <- ca
  for (cn in c("pct_modal_unweighted", "pct_model_unweighted", "pct_modal_weighted", "mismatch_pp")) if (cn %in% names(ca_disp)) ca_disp[[cn]] <- round(ca_disp[[cn]], 1)
  ca_disp$appa <- round(ca_disp$appa, 3)
  ca_disp$occ <- round(ca_disp$occ, 2)
  ca_disp <- reader_table_names(ca_disp, c(class = "Class", n_modal = "Modal n", pct_modal_unweighted = "Modal prevalence (%)", pct_model_unweighted = "Model-estimated prevalence (%)", pct_modal_weighted = "Survey-weighted modal prevalence (%)", appa = "APPA", occ = "OCC", mismatch_pp = "Difference (percentage points)"))
  render_md_table(ca_disp, title = "Table 2. Class adequacy (APPA / OCC / mismatch / prevalence)",
                   footnote = "Modal prevalence is based on assigned class membership; model-estimated prevalence is based on posterior probabilities. Survey-weighted modal prevalence is unavailable when no survey design was declared.",
                   path = file.path(outdir, "tables", paste0(prefix, "_class_adequacy.md")))
  utils::write.csv(ca, file.path(outdir, "tables", paste0(prefix, "_class_adequacy.csv")), row.names = FALSE)

  # NOTE: cbind(block = "X", NULL) does NOT return a 0-row frame (it silently
  # returns a 1-column, 1-row matrix) -- either block being empty (e.g. no
  # non-indicator, non-ID columns left over for block B) must be filtered
  # out explicitly before rbind(), or the two blocks' column counts mismatch
  # and rbind() errors.
  t1_blocks <- list()
  if (is.data.frame(t1$block_a) && nrow(t1$block_a)) t1_blocks[[length(t1_blocks) + 1]] <- cbind(block = "A_class_defining", t1$block_a)
  if (is.data.frame(t1$block_b) && nrow(t1$block_b)) t1_blocks[[length(t1_blocks) + 1]] <- cbind(block = "B_external", t1$block_b)
  t1_all <- if (length(t1_blocks)) do.call(rbind, t1_blocks) else data.frame(block = character(0), variable = character(0), stringsAsFactors = FALSE)
  utils::write.csv(t1_all, file.path(outdir, "tables", paste0(prefix, "_table1_by_class.csv")), row.names = FALSE)
  t1_disp <- t1_all
  t1_disp$block <- ifelse(t1_disp$block == "A_class_defining", "Class-defining indicators", "External characteristics")
  t1_disp$variable <- vapply(t1_disp$variable, function(v) {
    i <- match(v, indicators)
    if (!is.na(i)) return(reader_label_or(v, var_labels, sprintf("Indicator %d", i)))
    j <- match(v, external_vars)
    reader_label_or(v, var_labels, sprintf("External characteristic %d", j))
  }, character(1))
  names(t1_disp) <- vapply(names(t1_disp), function(nm) {
    m <- regmatches(nm, regexec("^class_(\\d+)$", nm))[[1]]
    if (length(m) == 2) class_label_for(as.integer(m[2])) else nm
  }, character(1))
  if ("p_value" %in% names(t1_disp)) t1_disp$p_value <- vapply(t1_disp$p_value, function(p) fmt_p(p, style = "bare"), character(1))
  # test/divergence are internal diagnostic columns for provenance/debugging
  # (kept in the .csv above) -- not something a reader of the rendered table
  # needs to see.
  t1_disp$test <- NULL
  t1_disp$divergence <- NULL
  t1_disp <- reader_table_names(t1_disp, c(block = "Section", variable = "Characteristic", p_value = "P value"), fallback = NULL)
  t1_footnote <- paste(t1$note_a, t1$note_b)
  if (isTRUE(external_vars_truncated)) {
    t1_footnote <- paste(t1_footnote, sprintf("Block B was truncated to the first %d external characteristics (of %d available); use --var-labels to prioritize which ones matter and re-run with a narrower --data if the rest are needed.", length(external_vars), external_vars_n_before_trunc))
  }
  render_md_table(t1_disp, title = "Table 3. By-class Table 1",
                   footnote = t1_footnote, path = file.path(outdir, "tables", paste0(prefix, "_table1_by_class.md")))

  if (nrow(et)) {
    ms_flow_effects(et, nrow(dat), "participants")
utils::write.csv(et, file.path(outdir, "tables", paste0(prefix, "_class_outcome.csv")), row.names = FALSE)
    # MAJOR-2 fix: disclose each tier's adjustment set in the table footnote
    # (previously the only footnote was the generic CI/P sentence -- a
    # reader could not tell what "Model 2" meant in THIS run without
    # re-deriving it from the CLI invocation).
    tier_footnote <- if (exists("model_tier_ids") && length(model_tier_ids)) paste0(
      "Adjustment sets: ", paste(vapply(model_tier_ids, function(id) sprintf("%s = %s", analysis_id_prose(id),
        if (length(model_tiers[[id]])) paste(reader_labels_or(model_tiers[[id]], var_labels, "Covariate"), collapse = ", ") else "no covariates (crude)"),
        character(1)), collapse = "; "), ".") else NULL
    primary_disp <- class_outcome_primary_display(et, model_tier_ids)
    render_md_table(primary_disp, title = sprintf("Table 4. Associations of latent-class membership with %s", reader_label_or(outcome_var, var_labels, "the outcome")),
                    footnote = paste(c(tier_footnote, "This table presents the prespecified primary estimate for each model tier. Classification-uncertainty sensitivity analyses are in Supplementary Table S1."), collapse = " "), path = file.path(outdir, "tables", paste0(prefix, "_class_outcome.md")))
    sensitivity_disp <- class_outcome_sensitivity_display(et)
    render_md_table(sensitivity_disp, title = sprintf("Supplementary Table S1. Sensitivity analyses for associations of latent-class membership with %s", reader_label_or(outcome_var, var_labels, "the outcome")),
                    footnote = "Alternative class-membership assignment approaches are shown as sensitivity analyses and are not the manuscript primary estimates.", path = file.path(outdir, "tables", paste0(prefix, "_class_outcome_sensitivity.md")))
    if (requireNamespace("forestploter", quietly = TRUE)) {
      # BLOCKER-1 fix: subset to the SAME tier the drafted Results/footnote
      # report (primary_tier_id) before building the figure. et previously
      # carried every fitted model tier's rows for the same term (e.g.
      # "Class 2 vs Class 1 (reference)" appears once per tier) --
      # .forest_panels() takes the FIRST non-missing row per (panel, term),
      # which is whichever tier was added to `et` first (model1 if given,
      # not the fully-adjusted tier the footnote/prose describe). The
      # figure, the table, and the text must show the same contrast.
      et_fp <- effect_table_for_forest(et, primary_tier_id)
      # Built by hand from only the parts that actually apply to THIS figure
      # -- build_forest_footnote()'s stratifying_note/p_interaction_method
      # defaults assume a subgroup forest and always add "Except for the
      # variable used in each specific subgroup analysis..." and a P-for-
      # interaction methods sentence, neither of which exists here (this is
      # a single class-to-outcome contrast shown across estimation methods,
      # not subgroups, and no interaction test is ever run).
      forest_lines <- character(0)
      primary_tier_covars <- model_tiers[[primary_tier_id]]
      forest_lines <- c(forest_lines, sprintf("%s (%s).", analysis_id_prose(primary_tier_id),
        if (length(primary_tier_covars)) sprintf("adjusted for %s", paste(reader_labels_or(primary_tier_covars, var_labels, "Covariate"), collapse = ", ")) else "no covariates, crude"))
      forest_lines <- c(forest_lines, sprintf(
        "Modal-assignment, pseudo-class-draws, and posterior-probability-weighted panels are all estimated on the unweighted analytic sample%s.",
        if (survey_declared) "; the survey-weighted panel additionally accounts for the complex, multistage probability sampling design" else ""))
      forest_labels <- lc_forest_figure_labels(eff, alpha = alpha)
      fp <- tryCatch(forest_plot(et_fp, preset = "multi-method", ratio = eff$ratio,
                                  effect_label = forest_labels$effect_label,
                                  xlab = forest_labels$xlab,
                                  first_col_header = "Class contrast",
                                  ci_width_chars = 28,
                                  base_size = 11,
                                  footnote = paste(paste(forest_lines, collapse = "\n"),
                                                    lc_reference_note(reference_label, reference_pct, reference_n, step_method_prose(step_method)), sep = "\n"),
                                  title = sprintf("Figure. Associations of latent-class membership with %s by sensitivity-analysis method (%s)", reader_label_or(outcome_var, var_labels, "the outcome"), analysis_id_prose(primary_tier_id))),
                      error = function(e) NULL)
      if (!is.null(fp)) {
        # save_forest() uses the forest object's own computed width/height
        # (a hardcoded 12 x 4.5 in clipped both margins -- 2026-08-22 figure
        # audit) and writes an opaque white background.
        save_forest(fp, file.path(outdir, "figures", paste0(prefix, "_class_outcome_forest.png")))
        tryCatch(save_forest(fp, file.path(outdir, "figures", paste0(prefix, "_class_outcome_forest.pdf"))), error = function(e) NULL)
      }
    }
  }

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    # MAJOR-9 fix: P2 sec 9.1 fixes the class-profile figure's y-axis as the
    # model's class-CONDITIONAL quantity, which for the LCA (poLCA) path is
    # the class-conditional response probability (0-1 scale), not a
    # standardized observed mean of the modal classes -- the two can differ
    # substantially, and only the former is actually the fitted model's
    # own parameter. LPA (mclust, continuous indicators) keeps the
    # standardized-mean plot, which IS the model-appropriate quantity there.
    # sel_fit$probs is already in the relabeled class order (lc_core.R's
    # apply_class_relabel() now permutes it, fixed alongside this).
    if (engine == "poLCA") {
      # vapply()'s own simplify rule collapses to a plain VECTOR (not a
      # k_sel x length(indicators) matrix) whenever k_sel == 1 (a real,
      # supported --k-selected value, "no class structure" -- see B-2 in
      # references/troubleshooting.md) -- wrapping in matrix() with
      # explicit dims makes this robust at every k_sel instead of only
      # k_sel >= 2.
      prof_mat <- matrix(vapply(seq_along(indicators), function(vi) {
        pm <- sel_fit$probs[[vi]]
        pm[, ncol(pm)] # P(indicator at its HIGHEST coded level | class)
      }, numeric(k_sel)), nrow = k_sel, ncol = length(indicators))
      y_lab <- "P(highest coded level | class)"
      y_limits <- c(0, 1)
      title_txt <- "Class profiles (class-conditional response probabilities)"
    } else {
      prof_mat <- class_means_std
      y_lab <- "Standardized mean"
      y_limits <- NULL
      title_txt <- "Class profiles (standardized indicator means)"
    }
    # MAJOR-9 fix (legend): append each class's n and modal-assignment %
    # to the legend text -- the legend previously read only "Class 1" /
    # "Class 2" with no size information at all.
    legend_lbls <- vapply(seq_len(k_sel), function(j) sprintf("%s (n=%d, %.1f%%)", class_label_for(j),
                             ca$n_modal[ca$class == j], ca$pct_modal_unweighted[ca$class == j]), character(1))
    prof <- as.data.frame(prof_mat); names(prof) <- indicators
    prof$class <- factor(legend_lbls, levels = legend_lbls)
    prof_long <- utils::stack(prof, select = indicators)
    prof_long$class <- rep(prof$class, length(indicators))
    ind_disp <- reader_labels_or(indicators, var_labels, "Indicator")
    prof_long$indicator <- factor(reader_labels_or(as.character(prof_long$ind), var_labels, "Indicator"), levels = ind_disp)
    if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
    g <- ggplot2::ggplot(prof_long, ggplot2::aes(x = indicator, y = values, group = class, color = class)) +
      ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 1.8) +
      ggplot2::labs(title = title_txt, x = NULL, y = y_lab, color = "Class") +
      ggplot2::theme_minimal() +
      # plot.margin's left inset keeps a long rotated first x-axis label
      # (e.g. "...tolic blood pressure (z)") from being clipped against the
      # figure's left edge -- a 30-degree rotation with no left margin was
      # observed to clip that label.
      ggplot2::theme(plot.title = ggplot2::element_text(size = 10),
                     legend.title = ggplot2::element_text(size = 9),
                     legend.text = ggplot2::element_text(size = 8),
                     legend.key.height = grid::unit(0.35, "cm"),
                     axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                     plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 20))
    if (!is.null(y_limits)) g <- g + ggplot2::coord_cartesian(ylim = y_limits)
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_class_profiles.png")), g, width = 7, height = 4.5, dpi = 300, bg = "white")
    tryCatch((if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_class_profiles.pdf")), g, width = 7, height = 4.5), error = function(e) NULL)
  }
  if (lc01_hit && requireNamespace("ggplot2", quietly = TRUE)) {
    if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
    ic_rows <- ms_tab[!is.na(ms_tab$BIC), ]
    ge <- ggplot2::ggplot(ic_rows, ggplot2::aes(x = k, y = BIC)) + ggplot2::geom_line() + ggplot2::geom_point() +
      ggplot2::scale_x_continuous(breaks = ic_rows$k) +
      ggplot2::labs(title = "IC elbow (BIC minimum was at the tested k upper bound, LC-01)") + ggplot2::theme_minimal()
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_ic_elbow.png")), ge, width = 6, height = 4, dpi = 300, bg = "white")
    tryCatch((if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_ic_elbow.pdf")), ge, width = 6, height = 4), error = function(e) NULL)
  }

  small_flag_hit <- any(vapply(small_flags, function(f) f$single_indicator_driven, logical(1)))
  # LC-10 (P2 sec 9.4): every declared label must appear verbatim wherever
  # classes are named. Every occurrence above was generated by calling
  # class_label_for() -- the SAME function used here -- so a declared label
  # cannot drift out of sync with itself; label_occurrences is still checked
  # against the actual drafted text (not just re-derived) so a future
  # hand-edited sentence that bypasses class_label_for() is still caught.
  class_labels_declared <- if (!is.null(class_labels_opt)) {
    unname(vapply(seq_len(k_sel), function(j) class_labels_opt[[as.character(j)]] %||% NA_character_, character(1)))
  } else character(0)
  class_labels_declared <- class_labels_declared[!is.na(class_labels_declared) & nzchar(class_labels_declared)]
  draft_txt_all <- paste(draft_lines, collapse = " ")
  label_occurrences <- class_labels_declared[vapply(class_labels_declared, function(l) grepl(l, draft_txt_all, fixed = TRUE), logical(1))]
  qc_ctx <- list(model_selection_table = ms_tab, ic_at_upper_bound = ic_ub, k_selected = k_selected,
                 k_rationale = k_rationale, class_adequacy = ca, entropy_selected = ent_sel, entropy_floor = entropy_floor,
                 draft_text = draft_lines, blrt_requested = blrt_requested, blrt_table = blrt_tab,
                 salsa = salsa, survey_declared = survey_declared,
                 # MAJOR-8 fix: give LC-01 the audit trail it needs to report
                 # an auto-expansion honestly (triggered-and-remediated)
                 # instead of a bare "not triggered" that contradicts the
                 # ic_elbow.png figure this run may have written.
                 ic_expansion_attempted = lc01_hit,
                 k_range_requested = paste(range(k_range), collapse = ":"),
                 k_range_tested = paste(range(ms_tab$k), collapse = ":"),
                 weights_statement_present = survey_declared && any(grepl("unweighted analytic sample", methods_lines)),
                 table1_block_a = t1$block_a, class_labels = class_labels_declared, label_occurrences = label_occurrences,
                 n_analytic_by_k = n_analytic_by_k, k1_present = k1_present, mode = "cross_sectional")
  checks <- run_qc(qc_ctx)
  blocked <- qc_blocks_draft(checks, force = force)
  writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
  utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")], file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

  final_draft <- if (blocked) c(sprintf("# Latent-class draft -- %s", prefix), "", "## DRAFT WITHHELD", "",
                                  "One or more high-severity LC rule(s) triggered (see qc/*_qc.md) and --force was not given.") else draft_lines
  writeLines(enc2utf8(final_draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", paste0(prefix, "_session_info.txt")))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    class_labels_out <- if (length(class_labels_declared)) {
      stats::setNames(as.list(vapply(seq_len(k_sel), function(j) class_labels_opt[[as.character(j)]] %||% NA_character_, character(1))),
                       paste0("class_", seq_len(k_sel)))
    } else list()
    writeLines(jsonlite::toJSON(list(mode = mode, engine = engine, k_selected = k_selected, k_rationale = k_rationale,
                                      n_analytic = n_an, entropy = ent_sel, disqualified = k_disqualified,
                                      class_labels = class_labels_out,
                                      small_class_flags = names(Filter(function(f) f$single_indicator_driven, small_flags))),
                                 auto_unbox = TRUE, pretty = TRUE, null = "null"),
               file.path(outdir, "provenance", paste0(prefix, "_class_labels.json")))
  }
  # provenance/spec_used.yaml (spec sec 13.2): the fully-resolved option set
  # this run actually used (after --spec/--engine-auto/default resolution),
  # so a reader can see exactly what was run without reconstructing it from
  # the console log.
  if (requireNamespace("yaml", quietly = TRUE)) {
    # MAJOR-8 fix: k_range must record the range actually TESTED (range(ms_tab$k),
    # which reflects LC-01's auto-expansion when it fired), not the originally
    # -requested --k-range -- this file is documented as "the fully-resolved
    # option set this run actually used". k_range_requested is kept alongside
    # whenever the two differ, so the expansion itself is also visible here,
    # not only in the console log and qc/*_qc.md.
    k_range_tested <- paste(range(ms_tab$k), collapse = ":")
    k_range_requested_str <- paste(range(k_range), collapse = ":")
    resolved <- list(mode = mode, data = opt[["data"]], indicators = indicators, indicator_scale = scale,
                      engine = engine, k_range = k_range_tested,
                      k_range_requested = if (!identical(k_range_tested, k_range_requested_str)) k_range_requested_str else NULL,
                      k_selected = k_selected,
                      k_rationale = k_rationale, missing_strategy = missing_strategy,
                      structure_scan = if (engine == "mclust") structure_scan_opt else NULL,
                      step = step_method, pcd_draws = pcd_draws, reference_class = reference_class_opt,
                      blrt = blrt_opt, blrt_nboot = blrt_nboot, survey_declared = survey_declared,
                      maxiter = if (engine == "poLCA" && polca_maxiter != 5000L) polca_maxiter else NULL,
                      blrt_maxiter = if (engine == "poLCA" && blrt_maxiter != 3000L) blrt_maxiter else NULL,
                      weights = weights, svy_strata = svy_strata, svy_psu = svy_psu,
                      outcome = outcome_var, outcome_type = outcome_type, model1 = model1, model2 = model2, model3 = model3,
                      seed = seed, alpha = alpha, prefix = prefix)
    resolved <- resolved[!vapply(resolved, is.null, logical(1))]
    tryCatch(yaml::write_yaml(resolved, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml"))), error = function(e) NULL)
  }
  # qc/engine_crosscheck.md (spec sec 6.1/6.6): this module does not run a
  # second engine (glca/tidyLPA) to cross-check the fitted solution -- an
  # explicit "not run" note is written so the ABSENCE of a cross-check is
  # itself disclosed, rather than the deliverable silently never appearing.
  writeLines(c("# Engine cross-check", "",
               "Not run for this run. This module fits ONE engine per mode (poLCA for LCA, mclust for LPA, lcmm for trajectory) and does not automatically cross-check the selected solution against a second implementation (e.g. glca, tidyLPA, flexmix).",
               "",
               "If corroborating the selected k/solution against a second engine matters for this analysis, re-fit the same k with a second package by hand and compare class sizes, entropy, and the class-conditional response probabilities/means."),
             file.path(outdir, "qc", paste0(prefix, "_engine_crosscheck.md")))

  msg(""); msg("Done. Wrote files to %s", normalizePath(outdir))
  msg("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.", prefix, prefix)
}

# ============================================================================
# ================================ TRAJECTORY MODE ============================
# ============================================================================
if (mode == "trajectory") {
  response <- opt[["response"]] %||% stop("MS_INVALID_PARAMETER: --response is required in trajectory mode.", call. = FALSE)
  time_var <- opt[["time"]] %||% stop("MS_INVALID_PARAMETER: --time is required in trajectory mode.", call. = FALSE)
  subject <- opt[["subject"]] %||% stop("MS_INVALID_PARAMETER: --subject is required in trajectory mode.", call. = FALSE)
  if (!is.null(outcome_var)) {
    # --outcome/--outcome-type/--model1/2/3 (class -> outcome inference, the
    # forest figure, pseudo-class draws) are cross-sectional-only in this
    # module version -- silently accepting and then dropping the request
    # (the pre-fix behaviour) produced a run that exited 0 with no
    # class_outcome table, no forest, and no warning. Refuse explicitly.
    stop("MS_UNSUPPORTED_MODEL: --outcome/--outcome-type is not implemented for --mode trajectory in this module version (class -> outcome inference, the forest figure, and pseudo-class draws are cross-sectional-only; see SKILL.md's 'When this is the wrong tool' / Known limitations). Re-run without --outcome for a typology-only trajectory run, or take the derived class assignment into a separate cross-sectional analysis (e.g. assoc-workflow) as an exposure.", call. = FALSE)
  }
  time_basis <- opt[["time-basis"]] %||% "linear"
  random_effects_opt <- opt[["random-effects"]]
  gridsearch_rep <- int_opt("gridsearch-rep", 50); gridsearch_maxiter <- int_opt("gridsearch-maxiter", 30)
  extra_starts <- int_opt("extra-starts", 10)

  for (cn in c(response, time_var, subject)) if (!cn %in% names(dat)) stop(sprintf("MS_MISSING_COLUMNS: column '%s' not found.", cn), call. = FALSE)
  dat_an <- dat[stats::complete.cases(dat[, c(response, time_var, subject)]), , drop = FALSE]
  ms_flow_counts(length(unique(dat[[subject]][!is.na(dat[[subject]])])),
                 length(unique(dat_an[[subject]])), "trajectory_sample", unit = "unique subjects")
  n_subjects <- length(unique(dat_an[[subject]]))
  msg("[1/6] preparing the trajectory sample: %d rows, %d subjects", nrow(dat_an), n_subjects)

  structures <- if (!is.null(random_effects_opt)) random_effects_opt else LC_TRAJECTORY_STRUCTURES_DEFAULT
  msg("[2/6] fitting k = %s x random_effects = %s (MUST-4: gridsearch rep=%d maxiter=%d + %d extra starts)",
      paste(range(k_range), collapse = ".."), paste(structures, collapse = ","), gridsearch_rep, gridsearch_maxiter, extra_starts)

  fits <- list(); local_maxima_all <- list()
  for (re in structures) for (k in k_range) {
    fi <- fit_hlme_k(dat_an, response, time_var, subject, k, random_effects = re, time_basis = time_basis,
                      gridsearch_rep = gridsearch_rep, gridsearch_maxiter = gridsearch_maxiter,
                      extra_starts = if (k == 1) 0 else extra_starts, seed = seed)
    fi$structure <- re
    fits[[length(fits) + 1]] <- fi
    if (is.data.frame(fi$local_maxima) && nrow(fi$local_maxima)) {
      local_maxima_all[[length(local_maxima_all) + 1]] <- cbind(k = k, random_effects = re, fi$local_maxima)
    }
  }
  local_maxima <- if (length(local_maxima_all)) do.call(rbind, local_maxima_all) else data.frame()
  utils::write.csv(local_maxima, file.path(outdir, "qc", paste0(prefix, "_local_maxima.csv")), row.names = FALSE)

  ms_grid <- build_model_selection_table(fits, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = TRUE)
  utils::write.csv(ms_grid, file.path(outdir, "tables", paste0(prefix, "_model_selection_grid.csv")), row.names = FALSE)
  # One row per k (best random-effects structure by BIC; a k where every
  # structure was disqualified still gets a row, MUST-14).
  fits <- select_best_fit_per_k(fits)
  ms_tab <- build_model_selection_table(fits, min_class_pct_floor, min_class_pct_warn, entropy_floor, structure_col = TRUE)
  ic_ub <- detect_ic_at_upper_bound(ms_tab)

  sel_fit <- Filter(function(fi) fi$k == k_selected, fits)
  if (!length(sel_fit) || !isTRUE(sel_fit[[1]]$converged)) stop(sprintf("MS_INVALID_PARAMETER: k_selected=%d did not converge -- widen --k-range or check random-effects.", k_selected), call. = FALSE)
  sel_fit <- sel_fit[[1]]
  reproducibility <- sel_fit$reproducibility %||% NA_real_

  msg("[3/6] relabeling classes (ascending on class intercept proxy)")
  perm <- compute_class_order(sel_fit$class_order_stat)
  sel_fit <- apply_class_relabel(sel_fit, perm)
  writeLines(jsonlite::toJSON(sel_fit$class_relabel_map, auto_unbox = TRUE), file.path(outdir, "provenance", paste0(prefix, "_class_relabel.json")))

  posterior <- sel_fit$posterior
  ca <- class_adequacy(posterior)
  # Same fix as cross-sectional mode: ms_tab was built before relabeling, so
  # k_selected's class_sizes string must be overwritten with the relabeled
  # n's to agree with class_adequacy (Table 2) and the drafted prose.
  ms_tab$class_sizes[ms_tab$k == k_selected] <- paste(ca$n_modal, collapse = "/")

  msg("[4/6] trajectory figures")
  time_disp <- reader_label_or(time_var, var_labels, "Time"); resp_disp <- reader_label_or(response, var_labels, "Outcome")
  k_traj <- ncol(posterior)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
    d_plot <- dat_an
    subj_class <- stats::setNames(sel_fit$predclass, sel_fit$subject_ids)
    d_plot$.class_id <- subj_class[as.character(d_plot[[subject]])]
    d_plot$.class <- factor(vapply(d_plot$.class_id, function(j) if (is.na(j)) NA_character_ else class_label_for(j), character(1)),
                             levels = vapply(seq_len(k_traj), class_label_for, character(1)))
    # lcmm::predictY() on a regular time grid, with draws=TRUE for a genuine
    # analytic 95% predictive interval (Lennon 2018 step 5 / PMC6042544:
    # "Plot mean trajectories with 95% predictive intervals for each class
    # (one class per graph)") -- NOT a per-timepoint sample mean of a
    # continuous time variable, which is a single raw observation at most
    # distinct time values and plots as an unreadable saw-tooth.
    time_rng <- range(dat_an[[time_var]], na.rm = TRUE)
    # MAJOR-6 fix: each class's own OBSERVED follow-up time range, used
    # below to clip that class's predicted curve -- a single pooled time
    # range for every class draws each class's curve out to time points no
    # member of that class was ever observed at, extrapolating a polynomial
    # fit well past its data and (verified on lcmm::paquid) into an
    # implausible response range.
    class_time_range <- lapply(seq_len(k_traj), function(j) {
      rng <- range(d_plot[[time_var]][!is.na(d_plot$.class_id) & d_plot$.class_id == j], na.rm = TRUE)
      if (!all(is.finite(rng))) time_rng else rng
    })
    time_grid <- seq(time_rng[1], time_rng[2], length.out = 30)
    newdata <- data.frame(time_grid); names(newdata) <- time_var
    pred <- tryCatch(lcmm::predictY(sel_fit$raw, newdata, var.time = time_var, draws = TRUE), error = function(e) NULL)

    # Subjects still contributing an observation within each of a small
    # number of time bins, by class -- the trajectory-figure analogue of an
    # "at risk" row, since visit times are irregular (not a fixed visit
    # schedule) so a single "at time t" count is not well defined.
    nb <- min(6, length(unique(d_plot[[time_var]])))
    breaks <- if (nb >= 2) seq(time_rng[1], time_rng[2], length.out = nb + 1) else c(time_rng[1] - 1, time_rng[2] + 1)
    d_plot$.time_bin <- cut(d_plot[[time_var]], breaks = breaks, include.lowest = TRUE)
    atrisk <- stats::aggregate(d_plot[[subject]], by = list(class = d_plot$.class, bin = d_plot$.time_bin),
                                FUN = function(x) length(unique(x)))
    names(atrisk)[3] <- "n"
    bin_mid <- breaks[-length(breaks)] + diff(breaks) / 2
    atrisk$time <- bin_mid[as.integer(atrisk$bin)]
    atrisk <- atrisk[!is.na(atrisk$class) & !is.na(atrisk$time), , drop = FALSE]

    pred_ok <- !is.null(pred) && is.list(pred) && !is.null(pred$pred) && (is.matrix(pred$pred) || is.data.frame(pred$pred))
    if (pred_ok) {
      pr <- as.data.frame(pred$pred)
      col_mean  <- function(j) if (k_traj == 1) "Ypred" else sprintf("Ypred_class%d", j)
      col_lower <- function(j) if (k_traj == 1) "lower.Ypred" else sprintf("lower.Ypred_class%d", j)
      col_upper <- function(j) if (k_traj == 1) "upper.Ypred" else sprintf("upper.Ypred_class%d", j)
      pred_ok <- all(vapply(seq_len(k_traj), function(j) col_mean(j) %in% names(pr), logical(1)))
    }
    if (pred_ok) {
      long <- do.call(rbind, lapply(seq_len(k_traj), function(j) {
        d <- data.frame(time = time_grid, class = class_label_for(j),
                         mean = pr[[col_mean(j)]], lower = pr[[col_lower(j)]], upper = pr[[col_upper(j)]])
        # MAJOR-6 fix: blank out (NA) any grid point outside THIS class's
        # own observed time range -- ggplot2 breaks a line/ribbon at NA
        # rather than interpolating through it, so the drawn curve stops at
        # the edge of what this class's members were actually observed
        # over instead of extrapolating to the pooled range's edges.
        rng <- class_time_range[[j]]
        out_of_range <- d$time < rng[1] | d$time > rng[2]
        d$mean[out_of_range] <- NA_real_; d$lower[out_of_range] <- NA_real_; d$upper[out_of_range] <- NA_real_
        d
      }))
      long$class <- factor(long$class, levels = vapply(seq_len(k_traj), class_label_for, character(1)))
      # MAJOR-5 fix: this is lcmm::predictY(draws=TRUE)'s Monte-Carlo
      # interval for the predicted CLASS MEAN (parameter uncertainty only)
      # -- it is not, and cannot serve as, a predictive interval for an
      # individual's trajectory, which would additionally need the
      # class-specific residual/random-effect variance this module does
      # not add to the band. Retitled to say what the band actually is.
      g1 <- ggplot2::ggplot(long, ggplot2::aes(x = time, y = mean)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.2) +
        ggplot2::geom_line(linewidth = 1) +
        ggplot2::geom_text(data = atrisk, ggplot2::aes(x = time, y = -Inf, label = n), vjust = -0.5, size = 2.5, inherit.aes = FALSE) +
        ggplot2::facet_wrap(~ class) +
        ggplot2::labs(title = "Mean trajectories by class with 95% confidence bands for the class mean",
                      subtitle = paste("Bands reflect parameter (estimation) uncertainty in the class mean only, NOT within-class",
                                        "individual variability (see the spaghetti plot for that); curves are clipped to each",
                                        "class's own observed time range. Bottom numbers: subjects observed in that time bin."),
                      x = time_disp, y = resp_disp) +
        ggplot2::theme_minimal()
    } else {
      # predictY() unavailable/failed -- fall back to an honest per-class-
      # panel mean trajectory over a BINNED time axis (never a raw per-
      # timepoint mean of a continuous variable, which is the defect this
      # whole figure is fixing) and say plainly that no PI is shown.
      g1 <- ggplot2::ggplot(d_plot[!is.na(d_plot$.class), ], ggplot2::aes(x = .data[[time_var]], y = .data[[response]])) +
        ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 1) +
        ggplot2::stat_summary(fun = mean, geom = "point") +
        ggplot2::facet_wrap(~ .class) +
        ggplot2::labs(title = "Mean trajectories by class (confidence bands not available: lcmm::predictY() could not be computed for this fit)",
                      x = time_disp, y = resp_disp) +
        ggplot2::theme_minimal()
    }
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_trajectories_with_pi.png")), g1, width = 8, height = 5, dpi = 300, bg = "white")
    tryCatch((if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_trajectories_with_pi.pdf")), g1, width = 8, height = 5), error = function(e) NULL)

    # MAJOR-7 fix: Lennon 2018 step 5's FIRST trajectory-mode figure is all
    # classes' mean trajectories overlaid in a single graph (PMC6042544:
    # "Plot mean trajectories across time for each class in a single
    # graph"), distinct from the one-panel-per-class figure above; this
    # module previously produced only the faceted (one class per panel)
    # figure and the spaghetti plot, silently skipping this one.
    g0 <- if (pred_ok) {
      ggplot2::ggplot(long, ggplot2::aes(x = time, y = mean, color = class)) +
        ggplot2::geom_line(linewidth = 1, na.rm = TRUE) +
        ggplot2::labs(title = "Mean trajectories by class (single graph)",
                      subtitle = "Curves are clipped to each class's own observed time range",
                      x = time_disp, y = resp_disp, color = "Class") +
        ggplot2::theme_minimal()
    } else {
      ggplot2::ggplot(d_plot[!is.na(d_plot$.class), ], ggplot2::aes(x = .data[[time_var]], y = .data[[response]], color = .class)) +
        ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 1) +
        ggplot2::labs(title = "Mean trajectories by class (single graph)", x = time_disp, y = resp_disp, color = "Class") +
        ggplot2::theme_minimal()
    }
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_trajectories_overlay.png")), g0, width = 7, height = 4.5, dpi = 300, bg = "white")
    tryCatch((if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_trajectories_overlay.pdf")), g0, width = 7, height = 4.5), error = function(e) NULL)

    set.seed(seed)
    samp_ids <- sample(unique(d_plot[[subject]]), size = min(60, length(unique(d_plot[[subject]]))))
    g2 <- ggplot2::ggplot(d_plot[d_plot[[subject]] %in% samp_ids & !is.na(d_plot$.class), ],
                           ggplot2::aes(x = .data[[time_var]], y = .data[[response]], group = .data[[subject]], color = .class)) +
      ggplot2::geom_line(alpha = 0.4) +
      ggplot2::labs(title = "Spaghetti plot (random subsample of subjects)", x = time_disp, y = resp_disp, color = "Class") + ggplot2::theme_minimal()
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_spaghetti_by_class.png")), g2, width = 7, height = 4.5, dpi = 300, bg = "white")
    tryCatch((if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_spaghetti_by_class.pdf")), g2, width = 7, height = 4.5), error = function(e) NULL)
  }

  msg("[5/6] drafts")
  ent_sel <- ms_tab$entropy[ms_tab$k == k_selected][1]
  re_word <- switch(sel_fit$structure %||% (structures[1]), none = "a group-based trajectory model with no within-class random effects",
                     intercept = "a growth mixture model with a random intercept", slope = "a growth mixture model with random intercept and slope",
                     quadratic = "a growth mixture model with random intercept, slope, and quadratic term", "an unspecified random-effects setting")
  # MAJOR-11 fix: lc.appa.report and (when entropy is low) lc.entropy.low
  # are documented in references/reporting-templates.md as "always present"
  # sentences, but trajectory mode previously never emitted either one --
  # a real classification-adequacy problem (e.g. an OCC below Lennon 2018's
  # 5.0 threshold) was disclosed only inside qc/*_qc.md, never in the
  # drafted text a reader is expected to read first.
  appa_min_v <- min(ca$appa, na.rm = TRUE); appa_max_v <- max(ca$appa, na.rm = TRUE)
  occ_min_v <- min(ca$occ, na.rm = TRUE); occ_max_v <- max(ca$occ, na.rm = TRUE)
  appa_note <- if (is.finite(appa_min_v) && appa_min_v >= 0.70) "all >= 0.70" else "the lowest class fell below the 0.70 adequacy threshold (LC-02)"
  occ_low_cls <- ca$class[!is.na(ca$occ) & ca$occ < 5.0]
  occ_note <- if (length(occ_low_cls)) sprintf(" Class(es) %s had an odds of correct classification below 5.0 (Lennon 2018's adequacy threshold, PMID 29982203).", paste(occ_low_cls, collapse = ", ")) else ""
  methods_lines <- c(
    sprintf("A latent class growth analysis (LCGA; %s) was fitted to %s over %s for %d subjects (%d observations).",
            re_word, resp_disp, time_disp, n_subjects, nrow(dat_an)),
    sprintf("Models were fitted for k=%d to k=%d classes across %d random-effects structure(s) (%s), each with lcmm::gridsearch() (rep=%d, maxiter=%d) plus %d additional independent random starts (MUST-4).",
            min(ms_tab$k), max(ms_tab$k), length(structures), paste(structures, collapse = ", "), gridsearch_rep, gridsearch_maxiter, extra_starts),
    sprintf("The %d-class solution was selected (%s). Best-solution reproducibility across independent starts was %s.",
            k_selected, k_rationale, if (is.na(reproducibility)) "not computable" else sprintf("%.0f%%", 100 * reproducibility)),
    fill("lc.entropy.report", list(k = as.character(k_selected), entropy = ent_sel, quality = entropy_quality_word(ent_sel))),
    if (!is.na(ent_sel) && ent_sel < 0.80) fill("lc.entropy.low", list(method = sprintf("classification uncertainty was NOT propagated: trajectory mode reports modal class assignment (relative entropy = %.3f); propagate class-membership uncertainty explicitly if this classification feeds a downstream analysis.", ent_sel))) else NULL,
    fill("lc.appa.report", list(appa_min = appa_min_v, appa_max = appa_max_v, occ_min = occ_min_v, occ_max = occ_max_v,
                                 appa_note = appa_note, occ_note = occ_note)))
  results_lines <- class_size_results_lines(ca, class_label_for)
  draft_lines <- c(sprintf("# Latent-class trajectory draft -- %s", prefix), "", "## Methods", "", methods_lines, "", "## Results", "", results_lines)

  class_labels_declared <- if (!is.null(class_labels_opt)) {
    unname(vapply(seq_len(k_traj), function(j) class_labels_opt[[as.character(j)]] %||% NA_character_, character(1)))
  } else character(0)
  class_labels_declared <- class_labels_declared[!is.na(class_labels_declared) & nzchar(class_labels_declared)]
  draft_txt_all <- paste(draft_lines, collapse = " ")
  label_occurrences <- class_labels_declared[vapply(class_labels_declared, function(l) grepl(l, draft_txt_all, fixed = TRUE), logical(1))]
  qc_ctx <- list(model_selection_table = ms_tab, ic_at_upper_bound = ic_ub, k_selected = k_selected, k_rationale = k_rationale,
                 class_adequacy = ca, entropy_selected = ent_sel, entropy_floor = entropy_floor, draft_text = draft_lines,
                 blrt_requested = FALSE, survey_declared = FALSE, table1_block_a = NULL, class_labels = class_labels_declared,
                 label_occurrences = label_occurrences, n_analytic_by_k = ms_tab$n_analytic[ms_tab$converged], k1_present = 1 %in% ms_tab$k,
                 mode = "trajectory", reproducibility_rate = reproducibility)
  checks <- run_qc(qc_ctx)
  blocked <- qc_blocks_draft(checks, force = force)
  writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
  utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")], file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

  msg("[6/6] writing output")
  ms_disp <- ms_tab
  for (cn in c("AIC", "BIC", "aBIC", "CAIC")) if (cn %in% names(ms_disp)) ms_disp[[cn]] <- round(ms_disp[[cn]], 1)
  for (cn in c("entropy", "min_APPA")) if (cn %in% names(ms_disp)) ms_disp[[cn]] <- round(ms_disp[[cn]], 3)
  if ("min_class_pct" %in% names(ms_disp)) ms_disp$min_class_pct <- round(ms_disp$min_class_pct, 1)
  render_md_table(ms_disp, title = "Table 1. Trajectory model-selection statistics", path = file.path(outdir, "tables", paste0(prefix, "_model_selection.md")))
  utils::write.csv(ms_tab, file.path(outdir, "tables", paste0(prefix, "_model_selection.csv")), row.names = FALSE)
  ca_disp <- ca
  for (cn in c("pct_modal_unweighted", "pct_model_unweighted", "pct_modal_weighted", "mismatch_pp")) if (cn %in% names(ca_disp)) ca_disp[[cn]] <- round(ca_disp[[cn]], 1)
  ca_disp$appa <- round(ca_disp$appa, 3); ca_disp$occ <- round(ca_disp$occ, 2)
  render_md_table(ca_disp, title = "Table 2. Class adequacy", path = file.path(outdir, "tables", paste0(prefix, "_class_adequacy.md")))
  utils::write.csv(ca, file.path(outdir, "tables", paste0(prefix, "_class_adequacy.csv")), row.names = FALSE)

  final_draft <- if (blocked) c(sprintf("# Latent-class trajectory draft -- %s", prefix), "", "## DRAFT WITHHELD", "",
                                  "One or more high-severity LC rule(s) triggered (see qc/*_qc.md) and --force was not given.") else draft_lines
  writeLines(enc2utf8(final_draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)
  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", paste0(prefix, "_session_info.txt")))

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    class_labels_out <- if (length(class_labels_declared)) {
      stats::setNames(as.list(vapply(seq_len(k_traj), function(j) class_labels_opt[[as.character(j)]] %||% NA_character_, character(1))),
                       paste0("class_", seq_len(k_traj)))
    } else list()
    writeLines(jsonlite::toJSON(list(mode = mode, engine = "lcmm", k_selected = k_selected, k_rationale = k_rationale,
                                      n_subjects = n_subjects, entropy = ent_sel, reproducibility = reproducibility,
                                      class_labels = class_labels_out),
                                 auto_unbox = TRUE, pretty = TRUE, null = "null"),
               file.path(outdir, "provenance", paste0(prefix, "_class_labels.json")))
  }
  if (requireNamespace("yaml", quietly = TRUE)) {
    resolved <- list(mode = mode, data = opt[["data"]], response = response, time = time_var, subject = subject,
                      time_basis = time_basis, random_effects = paste(structures, collapse = ","),
                      k_range = paste(range(k_range), collapse = ":"), k_selected = k_selected, k_rationale = k_rationale,
                      gridsearch_rep = gridsearch_rep, gridsearch_maxiter = gridsearch_maxiter, extra_starts = extra_starts,
                      seed = seed, alpha = alpha, prefix = prefix)
    resolved <- resolved[!vapply(resolved, is.null, logical(1))]
    tryCatch(yaml::write_yaml(resolved, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml"))), error = function(e) NULL)
  }
  writeLines(c("# Engine cross-check", "",
               "Not run for this run. Trajectory mode fits ONE engine (lcmm::hlme()) and does not automatically cross-check the selected solution against a second implementation.",
               "",
               "If corroborating the selected k/solution matters for this analysis, re-fit the same k with a second package (e.g. flexmix, crimCV for count outcomes) by hand and compare class sizes and trajectory shapes."),
             file.path(outdir, "qc", paste0(prefix, "_engine_crosscheck.md")))

  msg(""); msg("Done. Wrote files to %s", normalizePath(outdir))
  msg("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.", prefix, prefix)
}

ms_content_finish()
