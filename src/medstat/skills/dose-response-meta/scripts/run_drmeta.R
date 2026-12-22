#!/usr/bin/env Rscript
# run_drmeta.R -- dose-response meta-analysis: Greenland-Longnecker two-stage
# / Crippa one-stage trend and restricted-cubic-spline curve, with the
# reference-dose / knot / dose-assignment sensitivity tables, publication-bias
# and heterogeneity guardrails, and Methods/Results drafts this module's own
# spec (research/phase2/P2-dose-response-meta.md) requires.
#
# Usage (direct CLI):
#   Rscript run_drmeta.R --extraction extraction_table.csv \
#     --outcome-type binary --ref-dose 0 --dose-unit "cups/day" --per-unit 1 \
#     --knots 3 --proc auto --covariance gl --outdir out/
#
# Usage (spec.yaml, module-local reader -- see the header comment below for
# why this does NOT go through _shared/scripts/spec.R):
#   Rscript run_drmeta.R --spec spec.yaml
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
  rcs_shared <- normalizePath(file.path(here, "..", "..", "rcs-analysis", "scripts", "rcs_core.R"), mustWork = TRUE)
  # Load order matters, twice over:
  # (1) rcs_core.R and report_engine.R both define fmt_p(); report_engine.R's
  #     richer version (style=/journal=) must win, so rcs_core is sourced FIRST.
  # (2) metafor and forestploter BOTH export a function named forest() (a
  #     genuine cross-package name collision, not a bug in either package).
  #     forest.R (_shared) calls the unqualified forest() internally, so
  #     whichever package's library() call runs LAST wins the unqualified
  #     lookup for every caller for the rest of the session. drmeta_core.R
  #     library()s metafor; it MUST be sourced BEFORE forest.R, or every
  #     forest_plot() call in this module silently dispatches to
  #     metafor::forest.default() instead and fails with "Must specify
  #     either 'vi', 'sei', or ('ci.lb','ci.ub')" -- caught in module testing.
  source(rcs_shared)
  source(file.path(here, "drmeta_core.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(here, "drmeta_report.R"))
  .drm_register_templates()
  library(ggplot2)
}))

# NOTE on --spec (P2 sec 13.6 open_issue #1): _shared/scripts/spec.R's
# validate_spec()/spec_to_args() currently model only "one individual-level
# dataset + one exposure + one outcome + Model 1/2/3", per its own
# `known_top`/`valid_models` whitelist. This module's input is an aggregate
# extraction table (one row per study per dose group) with no analog of
# exposure.var/outcome.var/models.model1-3, so it cannot go through that
# validator without a `kind: aggregate_meta` branch _shared does not have yet
# (skills/_shared is read-only to this module's author; see the module's own
# open_issues). --spec here is therefore a MODULE-LOCAL yaml reader (route B
# in the report's own options table) that only understands a top-level
# `drmeta:` block -- it does NOT get spec.R's cross-module model_spec_hash
# validation against rcs-analysis's spec (P2 MUST #19) until that _shared
# change lands.
read_drmeta_spec <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    .drm_stop("MS_MISSING_PACKAGE", "package 'yaml' is required to read --spec; install.packages(\"yaml\").")
  }
  if (!file.exists(path)) .drm_stop("MS_FILE_NOT_FOUND", "spec file not found at '%s'.", path)
  raw <- yaml::read_yaml(path)
  if (is.null(raw$drmeta)) {
    .drm_stop("MS_INVALID_SPEC", "spec file '%s' has no top-level 'drmeta:' block.", path)
  }
  dm <- raw$drmeta
  out <- list(data = raw$data)
  for (nm in names(dm)) out[[nm]] <- dm[[nm]]
  out
}

# ------------------------------------------------------------ arg parsing ----
parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "="); i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- argv[i + 1]; i <- i + 2
    } else { out[[key]] <- "TRUE"; i <- i + 1 }
  }
  out
}
csv_list <- function(s) { if (is.null(s) || !nzchar(s)) return(character(0)); trimws(strsplit(s, ",", fixed = TRUE)[[1]]) }

# Reader-facing label parsing follows the suite's --labels convention. Keys
# are semantic roles (exposure/outcome), subgroup variables, or subgroup
# coefficients/levels; raw keys never reach a manuscript artifact when they
# are not mapped.
parse_label_map <- function(text) {
  if (is.null(text) || !nzchar(text)) return(character(0))
  pairs <- trimws(strsplit(text, ";", fixed = TRUE)[[1]])
  out <- character(0)
  for (pair in pairs) {
    kv <- strsplit(pair, "=", fixed = TRUE)[[1]]
    if (length(kv) < 2 || !nzchar(trimws(kv[1])) || !nzchar(trimws(paste(kv[-1], collapse = "=")))) {
      stop("MS_INVALID_PARAMETER: --labels must use key=Reader-facing label pairs separated by semicolons.", call. = FALSE)
    }
    out[[trimws(kv[1])]] <- trimws(paste(kv[-1], collapse = "="))
  }
  out
}

read_label_map <- function(opt) {
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
    stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.", call. = FALSE)
  }
  if (!is.null(opt[["labels-file"]])) {
    path <- opt[["labels-file"]]
    if (!file.exists(path)) stop(sprintf("MS_MISSING_LABEL: --labels-file not found: %s", path), call. = FALSE)
    tab <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("variable", "label") %in% names(tab))) {
      stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
    }
    keep <- !is.na(tab$variable) & nzchar(trimws(tab$variable)) & !is.na(tab$label) & nzchar(trimws(tab$label))
    return(stats::setNames(trimws(tab$label[keep]), trimws(tab$variable[keep])))
  }
  parse_label_map(opt[["labels"]])
}

singularize_unit <- function(unit, per_unit) {
  if (isTRUE(is.finite(per_unit) && per_unit == 1)) sub("s/", "/", unit, fixed = TRUE) else unit
}

label_or <- function(labels, key, fallback) {
  if (!is.null(labels) && key %in% names(labels) && nzchar(labels[[key]])) labels[[key]] else fallback
}

USAGE <- "
Dose-response meta-analysis (medstat / dose-response-meta skill)

Required (or supply --spec instead)
  --extraction PATH        extraction table CSV: one row per study per dose group
  --outcome-type TYPE      binary | continuous  (no default -- must be explicit)
  --ref-dose X             reference dose, in the extraction table's own dose units (no default -- MS_MISSING_REF_DOSE)
  --outdir PATH            output directory

Column mapping (defaults match the canonical extraction-table schema)
  --study-id NAME (study_id) --dose NAME (dose) --dose-label NAME (dose_label, optional)
  --type NAME (type) --cases NAME (cases) --n NAME (n)                          [binary]
  --rr NAME (rr) --ci-low NAME (ci_low) --ci-high NAME (ci_high)                [binary]
  --y NAME (y) --sd NAME (sd)                                                   [continuous]

Model specification
  --shape linear|nonlinear|both     default 'both' (always reports both trend and P-nonlinearity)
  --knots N                 default 3 (meta default is 3, not rcs-analysis's 4 -- see SKILL.md)
  --knot-values '0,2,6.5'   explicit knot doses instead of --knots
  --knot-rule pooled|weighted_n|weighted_cases   default 'pooled' (unweighted dose-group rows)
  --proc auto|2stage|1stage default 'auto': two-stage unless a study cannot support it, then one-stage
  --covariance gl|h|indep   default 'gl'; 'indep' always triggers a parallel gl fit + decay report (DR-01)
  --dose-unit TEXT          default 'unit'; used only in prose/labels
  --per-unit X              default 1; the increment the linear-trend RR/mean-difference is reported per
  --grid-points N           default 500 (DR-06's fixed prediction grid; changing this breaks the
                            reproducibility guarantee stated in provenance/, so change only deliberately)
  --allow-nonconvergence    keep an unconverged fit as primary instead of the automatic knot backoff + DR-12 block

Dose assignment (open-ended exposure categories, DR-11)
  --open-lowest-multiplier X   default 0.5 (lowest open category = upper bound x X)
  --open-highest-multiplier X  default 1.2 (highest open category = lower bound x X)

Optional analyses
  --subgroups a,b           subgroup variable(s) present as columns in the extraction table
  --ref-dose-candidates '0,6,12'   extra reference doses for the sensitivity table (ref-dose is always included)

Reader-facing labels
  --labels 'exposure=Coffee;outcome=All-cause mortality;area=Region;areaJapan=Japan vs Europe'
                            semantic display labels for drafts, figures, and Markdown tables
  --labels-file PATH        CSV alternative with columns variable,label
  --exposure-label TEXT     direct display label for the exposure (overrides --labels exposure=)
  --outcome-label TEXT      direct display label for the outcome (overrides --labels outcome=)

Input via spec.yaml instead of the flags above
  --spec PATH               a module-local yaml reader for a top-level 'drmeta:' block (see this file's
                            header comment for why this does not go through _shared/scripts/spec.R yet)

Output
  --prefix TEXT             filename prefix (default 'drmeta')
  --force                   proceed past a DR-12 (non-convergence) block; recorded in provenance/
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("allow-nonconvergence","force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["data"]])) {
    if (!is.null(opt[["extraction"]])) stop("MS_INVALID_PARAMETER: use --data or --extraction, not both.", call. = FALSE)
    opt[["extraction"]] <- opt[["data"]]; opt[["data"]] <- NULL
  }
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
  if (!is.null(opt[["seed"]])) {
    seed <- suppressWarnings(as.numeric(opt[["seed"]]))
    if (length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)
      stop("MS_INVALID_PARAMETER: --seed must be a nonnegative R integer.", call. = FALSE)
    set.seed(as.integer(seed))
  }
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --allow-nonconvergence true|false  Explicit value; a bare switch means true.\n  --cases VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-high VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-low VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariance VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --dose VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dose-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dose-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --extraction VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --grid-points VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --knot-rule VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --knot-values VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --knots VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --n VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --open-highest-multiplier VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --open-lowest-multiplier VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --per-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --proc VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ref-dose VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ref-dose-candidates VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rr VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --shape VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --study-id VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroups VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --y VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec <- read_drmeta_spec(opt_cli[["spec"]])
  spec_flat <- list()
  for (nm in names(spec)) {
    v <- spec[[nm]]
    # "data:" is the spec.yaml top-level key (P2 sec 13.1's own example:
    # `data: extraction_table.csv`), but the CLI flag for the same thing is
    # --extraction (matching this module's column-mapping flag family);
    # "open_ended:" is a one-level-nested block (lowest_multiplier/
    # highest_multiplier) rather than a flat scalar. Both need a manual
    # remap; everything else is a flat scalar/vector handled generically.
    key <- if (identical(nm, "data")) "extraction" else gsub("_", "-", nm, fixed = TRUE)
    if (identical(nm, "open_ended") && is.list(v)) {
      if (!is.null(v$lowest_multiplier)) spec_flat[["open-lowest-multiplier"]] <- as.character(v$lowest_multiplier)
      if (!is.null(v$highest_multiplier)) spec_flat[["open-highest-multiplier"]] <- as.character(v$highest_multiplier)
      next
    }
    spec_flat[[key]] <- if (length(v) > 1) paste(v, collapse = ",") else as.character(v)
  }
  opt <- utils::modifyList(spec_flat, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

need <- c("extraction", "outcome-type", "ref-dose", "outdir")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  # --ref-dose gets its OWN documented error code (SKILL.md, --help text,
  # references/extraction-table-schema.md all say MS_MISSING_REF_DOSE) --
  # it is not a formatting convenience like the other required flags, it is
  # a methodological choice with no sane default (P2 sec 4.2). Caught in
  # module testing: this branch was folding it into the generic
  # MS_INVALID_PARAMETER message, so the documented code was never actually
  # emitted.
  if ("ref-dose" %in% missing_req) {
    extra <- setdiff(missing_req, "ref-dose")
    stop(sprintf("MS_MISSING_REF_DOSE: --ref-dose has no default and must be supplied explicitly (it is a methodological choice, not a computational convenience).%s",
                 if (length(extra)) sprintf(" Also missing: %s.", paste0("--", extra, collapse = ", ")) else ""),
         call. = FALSE)
  }
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s", paste0("--", missing_req, collapse = ", ")),
       call. = FALSE)
}

outcome_type <- match.arg(opt[["outcome-type"]], c("binary", "continuous"))
ref_dose <- as.numeric(opt[["ref-dose"]])
if (!is.finite(ref_dose)) stop("MS_MISSING_REF_DOSE: --ref-dose must be a finite number.", call. = FALSE)

outdir <- opt[["outdir"]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "supplementary", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "drmeta"
ms_run_start(outdir, prefix, module = "dose-response-meta")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"dose-response-meta",outdir,prefix)
label_map <- read_label_map(opt)
if (!is.null(opt[["exposure-label"]]) && nzchar(opt[["exposure-label"]])) label_map[["exposure"]] <- opt[["exposure-label"]]
if (!is.null(opt[["outcome-label"]]) && nzchar(opt[["outcome-label"]])) label_map[["outcome"]] <- opt[["outcome-label"]]
exposure_label <- label_or(label_map, "exposure", "the exposure")
outcome_label <- label_or(label_map, "outcome", "the outcome")
msg <- function(...) cat(sprintf(...), "\n", sep = "")
# NA, not a fabricated 0, when a summed column is entirely absent -- relevant
# now that --covariance indep can run without cases/n/type (DR-01 carve-out):
# sum(NULL, na.rm=TRUE) silently returns 0, which is indistinguishable from a
# genuine zero total.
.sum_or_na <- function(x) if (is.null(x)) NA_real_ else sum(x, na.rm = TRUE)

# ----------------------------------------------------------------- inputs ----
col_study_id <- opt[["study-id"]] %||% "study_id"
col_dose     <- opt[["dose"]] %||% "dose"
col_dose_lab <- opt[["dose-label"]] %||% "dose_label"
col_type     <- opt[["type"]] %||% "type"
col_cases    <- opt[["cases"]] %||% "cases"
col_n        <- opt[["n"]] %||% "n"
col_rr       <- opt[["rr"]] %||% "rr"
col_ci_low   <- opt[["ci-low"]] %||% "ci_low"
col_ci_high  <- opt[["ci-high"]] %||% "ci_high"
col_y        <- opt[["y"]] %||% "y"
col_sd       <- opt[["sd"]] %||% "sd"

raw <- read_extraction_table(opt[["extraction"]])
rename_map <- if (outcome_type == "binary") {
  c(study_id = col_study_id, type = col_type, dose = col_dose, cases = col_cases, n = col_n,
    rr = col_rr, ci_low = col_ci_low, ci_high = col_ci_high)
} else {
  c(study_id = col_study_id, dose = col_dose, y = col_y, sd = col_sd, n = col_n)
}
for (canon in names(rename_map)) {
  raw_name <- rename_map[[canon]]
  if (raw_name %in% names(raw) && canon != raw_name) {
    if (canon %in% names(raw)) raw[[paste0(canon, "__orig")]] <- raw[[canon]]
    raw[[canon]] <- raw[[raw_name]]
  }
}
if (col_dose_lab %in% names(raw)) raw[["dose_label"]] <- raw[[col_dose_lab]]

# Read straight off the raw --covariance flag (not the outcome_type-defaulted
# `covariance` variable assembled further below) -- the default is never
# "indep", so this is a safe, self-contained check for "was indep explicitly
# requested", used only to relax the cases/n/type column requirement below
# (references/qc-guardrails.md's DR-01 carve-out).
indep_explicit <- identical(opt[["covariance"]], "indep")
validate_extraction_table(raw, outcome_type, indep_explicit = indep_explicit)

if (outcome_type == "binary") {
  dat <- derive_logrr_se(raw)
  ref_info <- identify_referent_rows(dat, id_col = "study_id", dose_col = "dose")
} else {
  dat <- raw
  dat$logrr <- NA_real_; dat$se <- NA_real_  # not used on the continuous path; kept for shared plumbing
  ref_info <- list(referent_not_lowest_dose = character(0))
}

n_studies <- length(unique(dat$study_id))
msg("[ok] loaded %d rows, %d studies (outcome_type=%s)", nrow(dat), n_studies, outcome_type)

# ------------------------------------------------------------- dose scale ----
dose_min <- min(dat$dose, na.rm = TRUE); dose_max <- max(dat$dose, na.rm = TRUE)
dose_unit <- opt[["dose-unit"]] %||% "unit"
dose_unit_display <- singularize_unit(dose_unit, as.numeric(opt[["per-unit"]] %||% 1))
per_unit <- as.numeric(opt[["per-unit"]] %||% 1)
grid_points <- as.integer(opt[["grid-points"]] %||% 500)
## Covariance approximation defaults differ by outcome_type: "gl" (Greenland-
## Longnecker) requires cases/n/type and is meaningless for a continuous
## outcome; dosresmeta's continuous branch is covariance="md" (mean
## difference, Crippa & Orsini 2016) or "smd". A user's explicit --covariance
## always wins; only the DEFAULT depends on outcome_type.
covariance <- opt[["covariance"]] %||% (if (outcome_type == "continuous") "md" else "gl")
if (outcome_type == "continuous" && covariance %in% c("gl", "h", "indep")) {
  stop(sprintf("MS_INVALID_PARAMETER: --covariance %s is for outcome_type=binary; outcome_type=continuous needs \"md\" or \"smd\".", covariance), call. = FALSE)
}
if (outcome_type == "binary" && covariance %in% c("md", "smd")) {
  stop(sprintf("MS_INVALID_PARAMETER: --covariance %s is for outcome_type=continuous; outcome_type=binary needs \"gl\", \"h\", or \"indep\".", covariance), call. = FALSE)
}
proc_request <- opt[["proc"]] %||% "auto"
shape <- opt[["shape"]] %||% "both"
knot_rule <- opt[["knot-rule"]] %||% "pooled"
allow_nonconv <- .ms_cli_bool(opt[["allow-nonconvergence"]])
force <- .ms_cli_bool(opt[["force"]])
open_lo_mult <- as.numeric(opt[["open-lowest-multiplier"]] %||% 0.5)
open_hi_mult <- as.numeric(opt[["open-highest-multiplier"]] %||% 1.2)

knot_values_fixed <- if (!is.null(opt[["knot-values"]])) as.numeric(csv_list(opt[["knot-values"]])) else NULL
nk_default <- if (!is.null(opt[["knots"]])) as.integer(opt[["knots"]]) else 3L

grid <- seq(dose_min, dose_max, length.out = grid_points)
if (!any(abs(grid - ref_dose) < (dose_max - dose_min) / grid_points)) {
  msg("[note] --ref-dose %.6g is not within the observed dose range [%.6g, %.6g]; the prediction grid is extended to include it.",
      ref_dose, dose_min, dose_max)
}

# ---------------------------------------------- fit_fn builders (closures) --
fit_fn <- function(data, rhs, pr = "2stage") {
  fit_drm(data, rhs_vars = rhs, id_col = "study_id", type_col = "type", cases_col = "cases", n_col = "n",
          se_col = "se", outcome_type = outcome_type, y_col = if (outcome_type == "binary") "logrr" else "y",
          sd_col = "sd", covariance = covariance, proc = pr)
}

# --------------------------------------------------------------- linear ----
proc_lin <- resolve_proc(dat, "dose", proc_request = proc_request, id_col = "study_id")
lin_res <- fit_fn(dat, "dose", pr = proc_lin$proc)
if (!lin_res$ok) stop(sprintf("MS_MODEL_FIT_FAILED: linear trend model failed to fit: %s", lin_res$error), call. = FALSE)
lin_fit <- lin_res$fit
lin_est <- as.numeric(coef(lin_fit)[1]); lin_se <- sqrt(vcov(lin_fit)[1, 1])
lin_scale <- if (outcome_type == "binary") function(x) exp(x * per_unit) else function(x) x * per_unit
linear_trend <- list(estimate = lin_scale(lin_est), ci_low = lin_scale(lin_est - Z975 * lin_se),
                     ci_high = lin_scale(lin_est + Z975 * lin_se),
                     p_value = 2 * stats::pnorm(-abs(lin_est / lin_se)), k = n_studies)
if (identical(proc_lin$proc, "2stage")) {
  qi2 <- q_based_i2(lin_fit)
  linear_trend$Q <- qi2$Q; linear_trend$df <- qi2$df; linear_trend$Q_p <- qi2$p; linear_trend$i2 <- qi2$i2
  mf_cross <- metafor_i2_crosscheck(lin_fit)
} else { mf_cross <- NULL }
msg("[ok] linear trend (%s): %.5f (%.5f, %.5f), proc=%s", dose_unit, linear_trend$estimate, linear_trend$ci_low,
    linear_trend$ci_high, proc_lin$proc)

# ------------------------------------------------------- covariance audit ---
cov_sens <- NULL
if (identical(covariance, "indep") && outcome_type == "binary") {
  cov_sens <- covariance_sensitivity(dat, "dose", outcome_type, proc = proc_lin$proc)
  if (isTRUE(cov_sens$gl_skipped)) {
    msg("[warn] DR-01: covariance=indep requested; parallel gl comparison skipped (cases/n/type not supplied).")
  } else {
    msg("[warn] DR-01: covariance=indep requested; trend %s %.1f%% (magnitude) vs gl.",
        cov_sens$direction_word %||% "changed", abs(cov_sens$decay_pct %||% NA_real_))
  }
}

# ------------------------------------------------------------ nonlinear ----
nonlinear_res <- NULL; extremum <- NULL; nk_used <- NA_integer_; knots_used <- NULL
proc_used_nl <- NA_character_; convergence_ctx <- NULL; wnl <- NULL
if (shape %in% c("nonlinear", "both")) {
  cap_check <- resolve_proc(dat, rep("x", max(nk_default - 1, 2)), proc_request = proc_request, id_col = "study_id")
  backoff <- fit_rcs_with_backoff(
    data_full = dat, nk_start = nk_default, knot_rule = knot_rule, knot_values_fixed = knot_values_fixed,
    fit_fn = function(data, rhs) {
      rp <- resolve_proc(dat, rhs, proc_request = proc_request, id_col = "study_id")
      fit_fn(data, rhs, pr = rp$proc)
    }, allow_nonconvergence = allow_nonconv)
  nk_used <- backoff$nk_used; knots_used <- backoff$knots
  nl_fit_res <- backoff$result
  convergence_ctx <- list(nk_requested = nk_default, nk_used = nk_used, downgraded = backoff$downgraded,
                          exhausted = isTRUE(backoff$exhausted), allow_nonconvergence = allow_nonconv)
  if (nl_fit_res$ok) {
    nonlinear_fit <- nl_fit_res$fit
    proc_used_nl <- nl_fit_res$proc
    if (length(backoff$rhs) > 1) wnl <- wald_nonlinear(nonlinear_fit, 2:length(backoff$rhs))
    curve <- drm_predict_curve(nonlinear_fit, knots_used, ref_dose = ref_dose, dose_min = dose_min,
                               dose_max = dose_max, grid_points = grid_points, expo = (outcome_type == "binary"))
    # D8: continuous extremum = prediction with the largest |value| (increase or decrease)
    mode <- if (outcome_type == "binary") "min" else "absmax"
    extremum <- find_extremum_and_flat(curve, mode = mode)
    if (outcome_type == "continuous") {
      # ED80 (references/extraction-table-schema.md: "the dose achieving 80%
      # of [the maximum predicted effect], in place of a 'nadir'") -- carried
      # on extremum$ed80 so it reaches the Results draft, tables/predicted_*
      # and results.json rather than being computed and discarded (caught in
      # module testing: this value never appeared in any output artefact).
      # D8: ED80 relative to |extremum|, in the extremum's own direction.
      sgn <- if (extremum$value < 0) -1 else 1
      idx80 <- which(sgn * curve$pred >= 0.8 * abs(extremum$value))[1]
      extremum$ed80 <- if (!is.na(idx80)) curve$dose[idx80] else NA_real_
    }
    nonlinear_res <- list(fit = nonlinear_fit, curve = curve, proc = proc_used_nl)
  } else {
    msg("[warn] DR-12: non-linear model did not converge/fit at nk=%d: %s", nk_used, nl_fit_res$error %||% "unresolved")
  }
}

vpc_res <- NULL; gof_res <- NULL
if (!is.null(nonlinear_res)) {
  if (identical(proc_used_nl, "1stage")) {
    vpc_res <- vpc_summary(nonlinear_res$fit)
  } else {
    gof_res <- gof_summary(nonlinear_res$fit)
  }
}

# --------------------------------------------------------- knot sensitivity -
knot_sens_tbl <- knot_sensitivity_table(dat, nks = 3:5, procs = c("2stage", "1stage"), ref_dose = ref_dose,
                                        id_col = "study_id", outcome_type = outcome_type,
                                        fit_fn_builder = fit_fn, dose_min = dose_min, dose_max = dose_max,
                                        grid_points = grid_points)

# DR-07 verdict computed ONCE here and handed to both qc_ctx and draft_ctx
# (build_qc()'s own DR-07 row prefers these fields when present) so the QC
# report and the Results/Limitations prose can never disagree about how many
# cells were actually compared. A stability verdict needs >=2 usable ("ok")
# cells; with 0 or 1, "stable" cannot honestly be claimed -- that used to be
# exactly what happened (dr07_triggered was FALSE, and every downstream
# sentence defaulted to the "stable" wording) whenever a run converged at
# only a single nk x proc combination (caught in module testing: run1,
# edgeB).
pn_vals <- suppressWarnings(as.numeric(knot_sens_tbl$p_nonlinear[knot_sens_tbl$status == "ok"]))
pn_vals <- pn_vals[is.finite(pn_vals)]
dr07_n_ok_cells <- length(pn_vals)
dr07_unstable <- dr07_n_ok_cells >= 2 && (min(pn_vals) < 0.05) != (max(pn_vals) < 0.05)
dr07_p_range_txt <- if (dr07_n_ok_cells >= 2) sprintf(" P-nonlinearity ranged %.3g-%.3g across the knot counts tried.", min(pn_vals), max(pn_vals)) else ""
dr07_not_assessable <- dr07_n_ok_cells < 2
dr07_triggered <- dr07_unstable || dr07_not_assessable

# --------------------------------------------------------- ref-dose sensit. -
# DR-04 requires at least 3 candidate reference points in this table, so the
# default always includes the observed dose distribution's quartiles
# alongside the user's own --ref-dose, not just --ref-dose-candidates.
ref_candidates <- unique(c(ref_dose, as.numeric(csv_list(opt[["ref-dose-candidates"]] %||% ""))))
ref_candidates <- ref_candidates[is.finite(ref_candidates)]
if (length(ref_candidates) < 3) {
  qs <- round(stats::quantile(dat$dose, probs = c(0.25, 0.5, 0.75), na.rm = TRUE), 4)
  ref_candidates <- unique(c(ref_candidates, qs))
}
at_doses <- unique(round(c(dose_min, stats::quantile(dat$dose, c(0.25, 0.5, 0.75)), dose_max), 4))
ref_dose_sens <- if (!is.null(nonlinear_res)) {
  ref_dose_sensitivity(nonlinear_res$fit, knots_used, ref_candidates, dose_min, dose_max, grid_points, at_doses,
                       expo = (outcome_type == "binary"))
} else NULL

# ------------------------------------------------------ dose-label sensit. --
dose_lab_sens_cols <- if ("dose_label" %in% names(dat)) dose_label_sensitivity_columns(dat, "dose_label",
                                                                                        lowest_multiplier = open_lo_mult) else NULL
dose_assignment_sens <- NULL
if (!is.null(dose_lab_sens_cols)) {
  rows <- list()
  for (key in setdiff(names(dose_lab_sens_cols), "n_open_rows")) {
    d2 <- dat; d2$dose <- dose_lab_sens_cols[[key]]
    r <- fit_fn(d2, "dose", pr = "2stage")
    if (!r$ok) r <- fit_fn(d2, "dose", pr = "1stage")
    if (r$ok) {
      e <- as.numeric(coef(r$fit)[1]); se <- sqrt(vcov(r$fit)[1, 1])
      rows[[key]] <- data.frame(scenario = key, estimate = lin_scale(e), ci_low = lin_scale(e - Z975 * se),
                                ci_high = lin_scale(e + Z975 * se), stringsAsFactors = FALSE)
    }
  }
  dose_assignment_sens <- do.call(rbind, rows)
}

# ------------------------------------------------------- publication bias --
pub_bias <- NULL; trend_obj <- NULL
if (outcome_type == "binary") {
  trend_obj <- study_linear_trends(dat, outcome_type, covariance = covariance)
  pub_bias <- publication_bias(trend_obj)
}

# -------------------------------------------------------------------- LOO --
loo_tbl <- leave_one_out(dat, outcome_type, covariance = covariance,
                         y_col = if (outcome_type == "binary") "logrr" else "y")

# --------------------------------------------------------------- subgroup --
# --subgroups a,b used to fit and report ONLY subgroup_var[1] with no
# warning, no QC trace and no provenance record of the ignored variable(s) --
# --help and SKILL.md both advertise "subgroup variable(s)" (plural), and a
# user asking for --subgroups area,gender got only the area analysis with no
# indication anything was dropped (caught in module testing, major fix M-03,
# edgeI). Every requested subgroup that exists as a column is now fitted and
# reported; one that does not exist in the extraction table is warned about
# loudly (as before) and recorded in provenance/ as skipped, never silently
# dropped.
subgroup_var <- csv_list(opt[["subgroups"]])
subgroup_results <- list()  # sv -> list(res = subgroup_metareg() output, coef = subgroup_metareg_coef_table() output or NULL)
subgroup_skipped <- character(0)
for (sv in subgroup_var) {
  if (!(sv %in% names(dat))) {
    msg("[warn] subgroup column '%s' not found in extraction table; skipped.", sv)
    subgroup_skipped <- c(subgroup_skipped, sv)
    next
  }
  sres <- tryCatch(subgroup_metareg(dat, sv, "dose", outcome_type, covariance = covariance,
                                    y_col = if (outcome_type == "binary") "logrr" else "y"),
                   error = function(e) { msg("[warn] subgroup '%s' skipped: %s", sv, conditionMessage(e)); NULL })
  if (is.null(sres)) { subgroup_skipped <- c(subgroup_skipped, sv); next }
  subgroup_results[[sv]] <- sres
}

# ---------------------------------------------------------- highest v low --
hvl <- if (outcome_type == "binary") highest_vs_lowest(dat) else NULL

# ================================================================ tables ====
# model_spec_hash used to omit the data, the study set, and the NON-LINEAR
# model's own proc (knots_used already encodes the nonlinear knot placement,
# but not which proc fit it) -- two materially different primary analyses
# (a 22-study non-linear two-stage fit and a 25-study non-linear one-stage
# fit) collided on the same hash (caught in module testing, major fix M-09).
# Spec MUST #19 needs this hash to discriminate different analyses for the
# rcs-analysis cross-module check, so n_studies and a digest of the sorted
# study-id set are now folded in alongside proc_used_nonlinear.
study_id_digest <- paste(sort(unique(as.character(dat$study_id))), collapse = ",")
spec_hash <- model_spec_hash(dose_unit, knots_used %||% "linear-only", proc_lin$proc,
                             if (!is.null(nonlinear_res)) nonlinear_res$proc else "no-nonlinear-model",
                             covariance, ref_dose, n_studies, study_id_digest)

# n_unweighted used to be a bare sum(dat$n) presented UNQUALIFIED as a
# population size -- on the binary branch, `type` can legitimately mix
# "ci"/"cc" (headcount) and "ir" (person-time) rows within the SAME run
# (coffee_mort does; this module's own extraction-table-schema.md refuses
# n-weighted knot placement for exactly this reason), so summing across
# types adds incomparable units (caught in module testing, major fix M-10).
# n_unweighted stays the sum (effect_table.R's own schema treats it as a
# REQUIRED, non-NA column -- add_effect_rows() emits an
# MS_SCHEMA_WARNING for a NA'd-out required field, which _shared is
# read-only to relax here), but when types are mixed the notes/footnote text
# now ALWAYS carries the per-type breakdown alongside it, so a reader is
# never left to mistake the total for a homogeneous sample size.
n_types_present <- if (outcome_type == "binary" && "type" %in% names(dat)) sort(unique(dat$type)) else character(0)
n_mixed_types <- length(n_types_present) > 1
n_report_primary <- .sum_or_na(dat$n)
n_by_type_txt <- if (n_mixed_types) {
  by_type <- tapply(dat$n, dat$type, function(x) sum(x, na.rm = TRUE))
  sprintf(" N mixes incomparable units across type (%s: headcount vs person-time) and should not be read as a single homogeneous sample size -- by type: %s.",
          paste(n_types_present, collapse = "/"),
          paste(sprintf("%s=%s", names(by_type), format(by_type, big.mark = ",", trim = TRUE)), collapse = ", "))
} else ""

## tables/study_characteristics
## Table 1 used to omit `type` (study design/data type, cc|ir|ci) and
## `adjustment` -- both named in the spec's own section 12 Table-1 design and
## both present whenever the extraction table supplies them; `adjustment` in
## particular is the column a reviewer of a dose-response characteristics
## table scans for first (caught in module testing, major fix M-07).
study_tbl <- do.call(rbind, lapply(unique(dat$study_id), function(id) {
  d <- dat[dat$study_id == id, ]
  data.frame(study_id = id, author = if ("author" %in% names(d)) d$author[1] else NA_character_,
             year = if ("year" %in% names(d)) d$year[1] else NA_integer_,
             type = if (outcome_type == "binary" && "type" %in% names(d)) paste(sort(unique(d$type)), collapse = "/") else NA_character_,
             n_dose_groups = nrow(d), dose_range = sprintf("%.4g-%.4g", min(d$dose), max(d$dose)),
             referent_dose = if (outcome_type == "binary") d$dose[abs(d$se) < 1e-12][1] else min(d$dose),
             n_total = if ("n" %in% names(d)) sum(d$n, na.rm = TRUE) else NA_real_,
             cases_total = if ("cases" %in% names(d)) sum(d$cases, na.rm = TRUE) else NA,
             adjustment = if ("adjustment" %in% names(d)) d$adjustment[1] else NA_character_,
             stringsAsFactors = FALSE)
}))
study_display <- study_tbl
study_display$study_id <- ifelse(is.na(study_display$author), as.character(study_display$study_id),
                                 paste(study_display$author, study_display$year))
study_display$type <- vapply(study_display$type, function(x) {
  pieces <- strsplit(x %||% "", "/", fixed = TRUE)[[1]]
  paste(vapply(pieces, function(piece) switch(piece,
    ci = "Cohort (cumulative incidence)", cc = "Case-control", ir = "Incidence rate", "Study design"), character(1)), collapse = "; ")
}, character(1))
names(study_display) <- c("Study", "Author", "Year", "Study design", "Dose groups", "Exposure range", "Reference dose", "Participants", "Cases", "Adjustment")
render_md_table(study_display, title = sprintf("Table 1. Included studies of %s and %s", exposure_label, outcome_label),
                path = file.path(outdir, "tables", paste0(prefix, "_study_characteristics.md")))
utils::write.csv(study_tbl, file.path(outdir, "tables", paste0(prefix, "_study_characteristics.csv")), row.names = FALSE)

## effect_table for pooled_trend + predicted_rr + subgroup rows
et <- new_effect_table()
et <- add_effect_rows(et, term = "linear_trend_per_unit", analysis_id = sprintf("drm_linear_%s", proc_lin$proc),
                      effect_type = if (outcome_type == "binary") "RR" else "mean_diff",
                      estimate = linear_trend$estimate, ci_low = linear_trend$ci_low, ci_high = linear_trend$ci_high,
                      p_value = linear_trend$p_value, n_unweighted = n_report_primary,
                      n_events = if (outcome_type == "binary") .sum_or_na(dat$cases) else NA_integer_,
                      model_spec_hash = spec_hash,
                      notes = sprintf("proc=%s; covariance=%s; per %s %s; k=%d studies%s", proc_lin$proc, covariance,
                                      per_unit, dose_unit, n_studies, n_by_type_txt))
if (!is.null(wnl)) {
  et <- add_effect_rows(et, term = "nonlinearity_wald", analysis_id = sprintf("drm_rcs_%s", proc_used_nl),
                        effect_type = "other", estimate = wnl$chi2, p_value = wnl$p,
                        n_unweighted = n_report_primary, model_spec_hash = spec_hash,
                        notes = sprintf("Wald chi2 on %d nonlinear term(s); df=%d; nk=%d; knots=%s; proc=%s",
                                        wnl$df, wnl$df, nk_used, paste(sprintf("%.4g", knots_used), collapse = "/"), proc_used_nl))
}
# digits=3 (was the render_effect_table_md() default of 2): a per-unit
# dose-response RR sits close to 1 by construction, and 2 decimals collapses
# the headline effect -- Table 2 printed "0.97 (0.96, 0.98)" while the
# Results prose for the SAME fit printed "0.968 (0.958-0.978)" (caught in
# module testing, major fix M-08; the numbers agreed, but a reader comparing
# the two saw what looked like a different answer).
et_display <- et
et_display$term[et_display$term == "linear_trend_per_unit"] <- sprintf("Linear trend: %s per %s %s", if (outcome_type == "binary") "RR" else "mean difference", per_unit, dose_unit_display)
et_display$term[et_display$term == "nonlinearity_wald"] <- "P for non-linearity"
render_effect_table_md(et_display,
                       title = sprintf("Table 2. Pooled association of %s with %s", exposure_label, outcome_label),
                       digits = 3, effect_label = "Effect estimate (95% CI)", reader_facing = TRUE,
                       display_names = c(n_unweighted = "Participants or person-time", notes = NA_character_),
                       footnote = "The non-linearity P value is from a joint Wald test. Model procedure and fit identifiers are retained only in the CSV and provenance files.",
                       path = file.path(outdir, "tables", paste0(prefix, "_pooled_trend.md")))
ms_flow_counts(nrow(raw), nrow(dat), "extraction_rows", unit = "dose-category extraction rows")
ms_flow_effects(et, as.integer(.sum_or_na(raw$n)),
  if (n_mixed_types) "reported N units (mixed headcount/person-time; not a participant count)" else
    if (identical(n_types_present, "ir")) "reported person-time units (not participants)" else "reported study headcounts")
utils::write.csv(et, file.path(outdir, "tables", paste0(prefix, "_pooled_trend.csv")), row.names = FALSE)

## tables/predicted_rr
if (!is.null(nonlinear_res)) {
  picks <- vapply(at_doses, function(d) which.min(abs(nonlinear_res$curve$dose - d)), integer(1))
  pred_tbl <- nonlinear_res$curve[picks, ]
  pred_tbl$point_label <- sprintf("%.4g %s", pred_tbl$dose, dose_unit)
  # SKILL.md's own deliverable-table description promises the nadir/extremum
  # row is included here, not just in tables/knot_sensitivity.* -- caught in
  # module testing: it was absent. Add it (plus ED80 on the continuous
  # branch) as extra rows rather than a silent grid pick that might miss it.
  extra_rows <- list()
  if (!is.null(extremum)) {
    ext_label <- if (outcome_type == "binary") "nadir (lowest predicted risk)" else if (identical(extremum$direction, "decrease")) "trough (lowest predicted response)" else "peak (highest predicted response)"
    extra_rows$extremum <- data.frame(dose = extremum$dose, pred = extremum$value,
                                       ci_low = extremum$ci_low, ci_high = extremum$ci_high,
                                       point_label = ext_label, stringsAsFactors = FALSE)
    if (outcome_type == "continuous" && !is.null(extremum$ed80) && is.finite(extremum$ed80)) {
      idx80b <- which.min(abs(nonlinear_res$curve$dose - extremum$ed80))
      extra_rows$ed80 <- data.frame(dose = nonlinear_res$curve$dose[idx80b], pred = nonlinear_res$curve$pred[idx80b],
                                     ci_low = nonlinear_res$curve$ci_low[idx80b], ci_high = nonlinear_res$curve$ci_high[idx80b],
                                     point_label = "ED80 (80% of largest predicted effect)", stringsAsFactors = FALSE)
    }
  }
  pred_tbl$dose_unit <- dose_unit
  if (length(extra_rows)) {
    extra_df <- do.call(rbind, extra_rows)
    extra_df$dose_unit <- dose_unit
    pred_tbl <- rbind(pred_tbl[, names(extra_df)], extra_df)
  }
  pred_display <- data.frame(
    "Exposure dose" = ifelse(pred_tbl$point_label %in% c("nadir (lowest predicted risk)", "peak (highest predicted response)", "trough (lowest predicted response)", "ED80 (80% of largest predicted effect)"), pred_tbl$point_label, sprintf("%.4g %s", pred_tbl$dose, dose_unit_display)),
    "Predicted effect" = sprintf("%.3f", pred_tbl$pred),
    "95% CI" = sprintf("%.3f to %.3f", pred_tbl$ci_low, pred_tbl$ci_high),
    check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(pred_display, title = sprintf("Table 3. Predicted association of %s with %s", exposure_label, outcome_label),
                  footnote = "Selected doses are supplemented by the curve extremum (and ED80 for continuous outcomes). The CSV retains machine-readable prediction fields.",
                  path = file.path(outdir, "tables", paste0(prefix, "_predicted_rr.md")))
  utils::write.csv(pred_tbl, file.path(outdir, "tables", paste0(prefix, "_predicted_rr.csv")), row.names = FALSE)
}

## tables/knot_sensitivity
render_md_table(knot_sens_tbl, title = "Supplementary Table S1. Knot-count sensitivity (technical diagnostic)",
                footnote = "BLOCKED cells indicate a two-stage fit could not run because one or more studies had fewer non-referent dose groups than the model's design-matrix columns; no study was silently dropped -- see qc/. NOT-CONVERGED cells fit but did not converge (converged=FALSE) and are excluded from DR-07's stability verdict.",
                path = file.path(outdir, "qc", paste0(prefix, "_knot_sensitivity.md")))
utils::write.csv(knot_sens_tbl, file.path(outdir, "qc", paste0(prefix, "_knot_sensitivity.csv")), row.names = FALSE)

## tables/goodness_of_fit (conditional: two-stage non-linear model only)
## Spec MUST #11 / DR-09 (P2 sec 6.3): gof_summary() was computed and, before
## this fix, only its $tdata slot was ever used (for the figure above) -- the
## deviance D/df/P and R2/R2adj themselves reached no table, no qc/ row, and
## no results.json field, so an assessment the Methods claimed to have run
## was never actually shown anywhere, INCLUDING when it formally rejected the
## model's fit (caught in module testing, blocker fix). This table is the
## first of the three places that number now lands (qc/ and results.json are
## further below); build_limitations_draft() forces the Limitation sentence
## when gof$p < 0.05, per the spec's own mandatory landing rule.
if (!is.null(gof_res) && is.finite(gof_res$p %||% NA_real_)) {
  gof_tbl <- data.frame(
    statistic = c("Deviance D", "df", "P (deviance test)", "R-squared", "R-squared (adjusted)"),
    value = c(sprintf("%.4f", gof_res$D), sprintf("%s", gof_res$df %||% NA_integer_),
              format_p_compact(gof_res$p), sprintf("%.4f", gof_res$R2), sprintf("%.4f", gof_res$R2adj)),
    stringsAsFactors = FALSE)
  gof_verdict <- if (gof_res$p < 0.05) {
    "REJECTS the model's fit at P<0.05 -- see draft/*_draft.md Limitations (more knots or a one-stage model are the spec's own recommended responses)."
  } else "does not reject the model's fit (P>=0.05)."
  render_md_table(gof_tbl, title = "Supplementary Table S2. Two-stage spline goodness of fit (technical diagnostic)",
                  footnote = sprintf("The deviance test %s", gof_verdict),
                  path = file.path(outdir, "qc", paste0(prefix, "_goodness_of_fit.md")))
  utils::write.csv(gof_tbl, file.path(outdir, "qc", paste0(prefix, "_goodness_of_fit.csv")), row.names = FALSE)
}

## tables/ref_dose_sensitivity
if (!is.null(ref_dose_sens)) {
  render_md_table(ref_dose_sens, title = "Supplementary Table S3. Reference-dose sensitivity",
                  footnote = "Point estimates are a pure rescaling across reference doses; only the confidence-interval width reshuffles (it collapses to a point CI at each curve's own reference point and widens away from it -- see SKILL.md Step 5).",
                  path = file.path(outdir, "qc", paste0(prefix, "_ref_dose_sensitivity.md")))
  utils::write.csv(ref_dose_sens, file.path(outdir, "qc", paste0(prefix, "_ref_dose_sensitivity.csv")), row.names = FALSE)
}

## tables/dose_assignment_sensitivity
if (!is.null(dose_assignment_sens)) {
  render_md_table(dose_assignment_sens, title = "Supplementary Table S4. Dose-assignment sensitivity for open-ended categories",
                  path = file.path(outdir, "qc", paste0(prefix, "_dose_assignment_sensitivity.md")))
  utils::write.csv(dose_assignment_sens, file.path(outdir, "qc", paste0(prefix, "_dose_assignment_sensitivity.csv")), row.names = FALSE)
}

## tables/leave_one_out
if (!is.null(loo_tbl)) {
  render_md_table(loo_tbl, title = "Supplementary Table S5. Leave-one-study-out sensitivity (linear trend)",
                  path = file.path(outdir, "qc", paste0(prefix, "_leave_one_out.md")))
  utils::write.csv(loo_tbl, file.path(outdir, "qc", paste0(prefix, "_leave_one_out.csv")), row.names = FALSE)
}

## tables/subgroup_metareg_<var> (one Table 8 per --subgroups variable, see
## the subgroup loop above)
## The mod= meta-regression IS the formal subgroup-difference test (P2 sec
## 6.5, SKILL.md's "mod= meta-regression result + stratified display fits");
## it was being fitted and then discarded, with only the stratified display
## fits ever written -- the old footnote's own "see qc/" pointed at content
## that qc/ never contained. Table 8 now carries BOTH blocks in one file: the
## mod= coefficients (with their own Wald P values) first, the stratified
## fits second, exactly as SKILL.md promises. Filenames are suffixed by the
## subgroup variable name (never a shared "_subgroup_metareg.*") so that
## --subgroups a,b cannot have one variable's table silently overwrite the
## other's.
subgroup_summaries <- list()
for (sv in names(subgroup_results)) {
  subgroup_res <- subgroup_results[[sv]]
  if (is.null(subgroup_res$stratified)) next
  sv_label <- label_or(label_map, sv, "Subgroup")
  sv_coef <- if (isTRUE(subgroup_res$metareg$ok)) subgroup_metareg_coef_table(subgroup_res$metareg$fit) else NULL
  tbl8_lines <- character(0)
  if (!is.null(sv_coef)) {
    coef_display <- sv_coef$coef_table
    coef_display$term <- vapply(coef_display$term, function(term) {
      if (identical(term, "(Intercept)")) return("Reference subgroup trend")
      label_or(label_map, term, "Comparison subgroup")
    }, character(1))
    names(coef_display) <- c("Result", "Estimate (log effect per increment)", "Standard error", "Z statistic", "P value")
    tbl8_lines <- c(tbl8_lines, render_md_table(coef_display,
      title = sprintf("Supplementary Table S5. %s meta-regression coefficients", sv_label),
      footnote = sprintf("Overall subgroup-difference joint Wald test: chi-square=%.3f, df=%d, %s. Coefficients are on the log effect scale; the reference subgroup trend is shown separately from comparison-subgroup differences.",
                          sv_coef$overall_chi2, sv_coef$overall_df,
                          fmt_p(sv_coef$overall_p, style = "full"))), "")
    utils::write.csv(sv_coef$coef_table,
                     file.path(outdir, "supplementary", paste0(prefix, "_subgroup_metareg_", sv, "_coef.csv")), row.names = FALSE)
  } else {
    tbl8_lines <- c(tbl8_lines, sprintf("**Supplementary Table S5. %s meta-regression coefficients**", sv_label), "",
                    "The meta-regression fit did not produce usable coefficients; only the stratified display fits below are available.", "")
  }
  strat_display <- subgroup_res$stratified
  strat_display$level <- vapply(as.character(strat_display$level), function(level) {
    label_or(label_map, paste0(sv, ":", level), label_or(label_map, level, "Subgroup level"))
  }, character(1))
  strat_display[["Effect estimate (95% CI)"]] <- format_ci(strat_display$estimate, strat_display$ci_low, strat_display$ci_high, digits = 3)
  strat_display <- strat_display[c("level", "k", "Effect estimate (95% CI)")]
  names(strat_display) <- c("Subgroup", "Studies", "Effect estimate (95% CI)")
  tbl8_lines <- c(tbl8_lines, render_md_table(strat_display,
    title = sprintf("Supplementary Table S5 (continued). %s: stratified display fits", sv_label),
    footnote = "Stratified fits are descriptive; the formal subgroup-difference test is the joint Wald test above."))
  writeLines(enc2utf8(tbl8_lines), file.path(outdir, "supplementary", paste0(prefix, "_subgroup_metareg_", sv, ".md")), useBytes = TRUE)
  utils::write.csv(subgroup_res$stratified, file.path(outdir, "supplementary", paste0(prefix, "_subgroup_metareg_", sv, ".csv")), row.names = FALSE)
  subgroup_summaries[[sv]] <- list(var = sv_label, coef = sv_coef)
}
## tables/highest_vs_lowest
## The reader-facing .md used to be the SAME data.frame as the .csv --
## study_id/ref_dose/highest_dose/rr/rr_ci_low/rr_ci_high/logrr/se, the last
## four at full machine precision -- so a per-study row read like
## "0.8282060 | 1.4345465 | 0.086177696 | 0.14014089" with no single "RR
## (95% CI)" column a reader could scan (caught in module testing, major fix
## M-06). The .md now gets a formatted "RR (95% CI)" column via format_ci()
## (render_md.R, already sourced); logrr/se stay in the .csv only, for a
## re-analysis, never in the reader-facing table.
if (!is.null(hvl)) {
  hvl_tbl <- hvl$per_study
  hvl_display <- data.frame(
    study_id = hvl_tbl$study_id, ref_dose = hvl_tbl$ref_dose, highest_dose = hvl_tbl$highest_dose,
    stringsAsFactors = FALSE)
  hvl_display[["RR (95% CI)"]] <- format_ci(hvl_tbl$rr, hvl_tbl$rr_ci_low, hvl_tbl$rr_ci_high, digits = 3)
  names(hvl_display)[1:3] <- c("Study", "Reference dose", "Highest dose")
  footnote_txt <- fill("drm.highest_vs_lowest_footnote", list(
    lo = sprintf("%.3g", hvl$highest_lo), hi = sprintf("%.3g", hvl$highest_hi), unit = dose_unit,
    med = sprintf("%.3g", hvl$highest_median)))
  render_md_table(hvl_display, title = sprintf("Supplementary Table S6. Highest vs lowest category (pooled RR %.4f, 95%% CI %.4f-%.4f, I2=%.1f%%, k=%d)",
                                           hvl$pooled$estimate, hvl$pooled$ci_low, hvl$pooled$ci_high, hvl$pooled$i2, hvl$pooled$k),
                  footnote = footnote_txt, path = file.path(outdir, "supplementary", paste0(prefix, "_highest_vs_lowest.md")))
  utils::write.csv(hvl_tbl, file.path(outdir, "supplementary", paste0(prefix, "_highest_vs_lowest.csv")), row.names = FALSE)
}

# =============================================================== figures ===

## figure 1: dose_response_curve
if (!is.null(nonlinear_res)) {
  curve <- nonlinear_res$curve
  yaxis_lab <- if (outcome_type == "binary") "Relative risk" else "Mean difference"
  hline <- if (outcome_type == "binary") 1 else 0
  p <- ggplot2::ggplot(curve, ggplot2::aes(x = dose, y = pred)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high, fill = "95% confidence interval"), alpha = 0.18) +
    ggplot2::geom_line(ggplot2::aes(color = "Summary RR"), linewidth = 1) +
    ggplot2::geom_hline(ggplot2::aes(yintercept = hline, linetype = "Null RR = 1"), color = "grey40") +
    ggplot2::scale_color_manual(values = c("Summary RR" = "#2b6cb0")) +
    ggplot2::scale_fill_manual(values = c("95% confidence interval" = "#2b6cb0")) +
    ggplot2::scale_linetype_manual(values = c("Null RR = 1" = "dashed")) +
    ggplot2::labs(x = sprintf("%s dose (%s)", exposure_label, dose_unit_display), y = yaxis_lab,
                 title = sprintf("Pooled dose-response curve: %s and %s", exposure_label, outcome_label)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_blank())
  fp <- file.path(outdir, "figures", paste0(prefix, "_dose_response_curve.png"))
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(fp, plot = p, width = 7, height = 5, dpi = 300, bg = "white")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(sub("\\.png$", ".pdf", fp), plot = p, width = 7, height = 5)
  invisible(NULL)
}

## figure 2: study_trends_forest.
## DEVIATION FROM P2 sec 13.5 (documented, not silent -- see the module's
## open_issues): the report's own instruction was preset="multi-method" with
## a single constant `panel` value. That preset DOES build successfully
## (forest_plot() returns an ms_forest object with the right n_rows), but
## saving it via save_forest()/ggsave() throws "'list' object cannot be
## coerced to type 'double'" inside forestploter's makeci_static() --
## .forest_panels() always wraps `sizes` in a list (one element per panel,
## even when there is only one), while .forest_subgroup() passes `sizes` as a
## plain numeric vector; only the latter shape renders correctly in this
## environment (forestploter 1.1.4). Verified directly: the exact same
## effect_table saves fine under preset="subgroup" and fails every time under
## preset="multi-method". Using preset="subgroup" here (one flat list of
## studies + an Overall row, no P-interaction column populated) instead.
if (!is.null(trend_obj) && trend_obj$k >= 2) {
  study_labels <- if ("author" %in% names(dat)) {
    vapply(trend_obj$ids, function(id) { a <- dat$author[dat$study_id == id][1]; y <- dat$year[dat$study_id == id][1]
      if (!is.null(a)) sprintf("%s %s", a, y %||% "") else id }, character(1))
  } else trend_obj$ids
  est_r <- exp(trend_obj$bi); lo_r <- exp(trend_obj$bi - Z975 * sqrt(trend_obj$Si)); hi_r <- exp(trend_obj$bi + Z975 * sqrt(trend_obj$Si))
  # Overall N used to be the same unconditional sum(dat$n) as Table 2's --
  # now n_report_primary, NA (not a misleading total) when `type` mixes
  # headcount and person-time rows (see n_report_primary's own comment
  # above, major fix M-10).
  et_f <- add_effect_rows(NULL, term = c(study_labels, "Overall"), analysis_id = "drm_study_trend",
                          effect_type = "RR", estimate = c(est_r, linear_trend$estimate),
                          ci_low = c(lo_r, linear_trend$ci_low), ci_high = c(hi_r, linear_trend$ci_high),
                          n_unweighted = c(rep(NA_integer_, length(est_r)), as.integer(n_report_primary)),
                          weighted = FALSE, validate = FALSE)
  fn <- sprintf("Method: %s (PMID 1626547); covariance approximation: %s; per %s %s. Study-level rows are each study's own first-stage linear trend.%s Symbols: squares = study estimates (size reflects precision); horizontal lines = 95%% confidence intervals; diamond = pooled estimate; dashed vertical line = null RR = 1.",
               fill("drm.gl_method_name"), covariance, per_unit, dose_unit_display, n_by_type_txt)
  # digits=3, matching Table 2 (major fix M-08): the default digits=2 rounded
  # rows like "0.98 (0.97-0.98)"/"0.99 (0.97-1.00)" where the point estimate
  # and a CI bound coincided after rounding, for a statistic that sits close
  # to 1 by construction.
  fplot <- tryCatch(forest_plot(et_f, preset = "subgroup", ratio = TRUE, effect_label = "RR (95% CI)",
                                digits = 3, footnote = fn, xlab = "Relative risk (95% CI)",
                                arrow_lab = c("Lower relative risk", "Higher relative risk"),
                                title = sprintf("Study-specific linear trends: %s and %s", exposure_label, outcome_label)),
                    error = function(e) { msg("[warn] study_trends_forest skipped: %s", conditionMessage(e)); NULL })
  if (!is.null(fplot)) {
    # preset="subgroup" is a documented workaround (see the DEVIATION note
    # above) that brings its own "Subgroup"/"P for interaction" chrome along
    # for a figure that has no subgroup structure at all -- patch those two
    # header labels after rendering (drmeta_report.R's own comment explains
    # why this cannot be fixed inside _shared/scripts/forest.R).
    fplot <- patch_study_trends_forest_labels(fplot)
    # save_forest_white_bg() (drmeta_report.R), not _shared/forest.R's own
    # save_forest(): ggsave()'s default background for a forestploter gtable
    # is transparent (verified directly: corner alpha 0), which journals do
    # not want from a submitted figure (minor fix). save_forest() itself
    # cannot be changed from this module (skills/_shared is read-only here).
    save_forest_white_bg(fplot, file.path(outdir, "figures", paste0(prefix, "_study_trends_forest.png")))
    save_forest_white_bg(fplot, file.path(outdir, "figures", paste0(prefix, "_study_trends_forest.pdf")))
  }
}

## figure 3: funnel_trend (base graphics via metafor::funnel(); labeled per DR-10)
if (!is.null(pub_bias) && isTRUE(pub_bias$assessed)) {
  fp <- file.path(outdir, "figures", paste0(prefix, "_funnel_trend.png"))
  funnel_xlab <- sprintf("Log RR per %s %s for %s (study-level linear trend)", per_unit, dose_unit_display, exposure_label)
  # The explanatory sentence belongs in the external draft caption, not in
  # the plotting device. The compact in-figure key identifies the dotted
  # reference and funnel-boundary lines (see drmeta_report.R).
  grDevices::png(fp, width = 1600, height = 1200, res = 200, bg = "white")
  tryCatch(draw_funnel_with_key(pub_bias$rma_fit, funnel_xlab), finally = grDevices::dev.off())
  grDevices::pdf(sub("\\.png$", ".pdf", fp), width = 8, height = 6)
  tryCatch(draw_funnel_with_key(pub_bias$rma_fit, funnel_xlab), finally = grDevices::dev.off())
}

## figure 4: knot_sensitivity_curves (nk=3/4/5 overlay, 1stage where possible else 2stage)
## Non-converged fits used to be overlaid with the SAME solid line weight as
## the converged primary curve, with no marker at all, although the
## companion table (supplementary/*_knot_sensitivity.*) marks exactly those cells
## converged=FALSE/NOT-CONVERGED and its own footnote says they are excluded
## from DR-07's verdict -- the figure gave them equal visual authority
## anyway (caught in module testing, major fix M-12). Each curve now carries
## its own `converged` flag through to linetype (dashed = NOT-CONVERGED) and
## the legend label says so explicitly.
{
  curves <- list()
  for (nk in 3:5) {
    kk <- tryCatch(drm_knots(dat, nk = nk, knot_rule = knot_rule), error = function(e) NULL)
    if (is.null(kk)) next
    fr <- drm_rcs_frame(dat, kk)
    rp <- resolve_proc(dat, fr$rhs, proc_request = "auto", id_col = "study_id")
    fr2 <- fit_fn(fr$data, fr$rhs, pr = rp$proc)
    if (!fr2$ok) next
    cv <- drm_predict_curve(fr2$fit, kk, ref_dose = ref_dose, dose_min = dose_min, dose_max = dose_max,
                            grid_points = grid_points, expo = (outcome_type == "binary"))
    conv_lbl <- if (isTRUE(fr2$converged)) "" else ", not converged"
    proc_label <- if (identical(rp$proc, "2stage")) "two-stage" else "one-stage"
    cv$model <- factor(sprintf("%d knots (%s%s)", nk, proc_label, conv_lbl))
    cv$converged <- isTRUE(fr2$converged)
    curves[[as.character(nk)]] <- cv
  }
  if (length(curves)) {
    allc <- do.call(rbind, curves)
    hline <- if (outcome_type == "binary") 1 else 0
    model_levels <- unique(as.character(allc$model))
    line_values <- stats::setNames(ifelse(grepl("not converged", model_levels, fixed = TRUE), "22", "solid"), model_levels)
    line_values <- c(line_values, "Null RR = 1" = "dashed")
    p <- ggplot2::ggplot(allc, ggplot2::aes(x = dose, y = pred, color = model, linetype = model)) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::geom_hline(ggplot2::aes(yintercept = hline, linetype = "Null RR = 1"), color = "grey40") +
      ggplot2::scale_linetype_manual(values = line_values, name = "Spline model / reference line") +
      ggplot2::scale_color_discrete(name = "Spline model") +
      ggplot2::labs(x = sprintf("%s dose (%s)", exposure_label, dose_unit_display),
                   y = if (outcome_type == "binary") "Relative risk" else "Mean difference",
                   title = sprintf("Knot-count sensitivity: %s and %s", exposure_label, outcome_label),
                   caption = "Dashed spline curves did not converge and are excluded from the stability assessment.") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(plot.margin = ggplot2::margin(5.5, 5.5, 18, 5.5))
    if(ms_content_p1_active()) p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin=ci_low,ymax=ci_high,fill=model),alpha=.12,colour=NA,show.legend=FALSE) +
      ggplot2::labs(x=ms_content_label("dose"),
        y=paste(if(outcome_type=="binary") "Relative risk" else "Mean difference",ms_content_label("outcome"),sep="\n"))
    fp <- file.path(outdir, "figures", paste0(prefix, "_knot_sensitivity_curves.png"))
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(fp, plot = p, width = 8, height = 5.75, dpi = 300, bg = "white")
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(sub("\\.png$", ".pdf", fp), plot = p, width = 7, height = 5)
  }
}

## figure 5 (conditional): vpc_by_dose
if (!is.null(vpc_res) && !is.null(nonlinear_res)) {
  tryCatch({
    # dosresmeta() fits only the non-referent (v != 0) rows internally but
    # $model keeps the FULL model frame (including referent rows), so the
    # dose vector must be filtered through the model's own $v the same way
    # dosresmeta.fit() was, or it silently misaligns with vpc()'s
    # per-fitted-row output (caught in module testing: 18 model rows vs 13
    # vpc() values on the 'ari' continuous-outcome example, the 5-row gap
    # being exactly the 5 studies' referent rows).
    v_all <- nonlinear_res$fit$v
    dose_all <- nonlinear_res$fit$model[[2]]
    dose_nonref <- if (!is.null(v_all) && length(v_all) == length(dose_all)) dose_all[v_all != 0] else dose_all
    if (length(dose_nonref) != length(vpc_res$values)) stop("dose/vpc length mismatch after filtering referent rows")
    vd <- data.frame(dose = dose_nonref, vpc = vpc_res$values)
    # vpc() is bounded on [0,1] by construction, but a loess smoother through
    # a handful of near-0 points can dip below 0, which a variance partition
    # coefficient cannot do -- coord_cartesian(ylim=) clips the DISPLAY only
    # (never the underlying data/smoother fit) so the plotted curve cannot
    # visually claim an impossible negative value (minor fix). simpleLoess's
    # own "pseudoinverse used"/"reciprocal condition number 0" warnings on a
    # small/narrow-range vpc vector are expected and harmless on this branch
    # (a handful of points spanning a short exposure range) -- suppressed
    # here rather than left to print to stderr and make a clean run look
    # broken (minor fix).
    p <- ggplot2::ggplot(vd, ggplot2::aes(x = dose, y = vpc)) + ggplot2::geom_point(alpha = 0.6) +
      ggplot2::geom_smooth(se = FALSE, method = "loess", formula = y ~ x, color = "#2b6cb0") +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::labs(x = sprintf("%s dose (%s)", exposure_label, dose_unit_display), y = "Variance partition coefficient",
                   title = "One-stage variance partition coefficient across the exposure range") +
      ggplot2::theme_minimal(base_size = 11)
    fp <- file.path(outdir, "figures", paste0(prefix, "_vpc_by_dose.png"))
    suppressWarnings((if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(fp, plot = p, width = 7, height = 5, dpi = 300, bg = "white"))
  }, error = function(e) msg("[warn] vpc_by_dose figure skipped: %s", conditionMessage(e)))
}

## figure 6 (conditional): gof_residuals
if (!is.null(gof_res) && !is.null(gof_res$tdata)) {
  tryCatch({
    td <- as.data.frame(gof_res$tdata)
    # gof()$tdata's columns are "tlogrr"/"tmd" (the transformed OUTCOME),
    # "trcs_1".."trcs_k" (the transformed spline basis), "tresiduals", "id".
    # ROUND-1 fix mistakenly plotted trcs_1 under an explicit "Dose (%s)"
    # label/title, on the false premise that "trcs_1 is always the
    # transformed DOSE itself" -- it is not: gof()'s Cholesky decorrelation
    # transform MIXES ROWS WITHIN A STUDY, so trcs_1 is not on the dose scale
    # at all (measured directly on a real fit: trcs_1 spanned -10.8 to 177.7
    # while the study's actual dose range was 0-9.5). That produced a
    # confident, FALSE axis label -- worse than round 1's original unlabelled
    # wrong-column bug, and flagged as an escalation in the module's own
    # acceptance review (round 2, B-01) precisely because relabelling the
    # x AXIS to claim "dose" without changing what is plotted does not fix a
    # false-numbers problem.
    #
    # Recovering the untransformed per-row dose that trcs_1 corresponds to
    # would require re-deriving gof()'s internal Cholesky row permutation,
    # which dosresmeta does not expose -- not attempted here. Per the
    # acceptance review's own stated fix (either option is acceptable):
    # keep trcs_1 and label the axis/title honestly as the DECORRELATED
    # (TRANSFORMED) exposure scale Discacciati 2017's diagnostic is actually
    # defined on, rather than claiming it is dose. SKILL.md's file table is
    # updated to match (never says "vs dose" for this figure any more).
    if (all(c("tresiduals", "trcs_1") %in% names(td))) {
      p <- ggplot2::ggplot(td, ggplot2::aes(x = trcs_1, y = tresiduals)) + ggplot2::geom_point(alpha = 0.6) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
        ggplot2::labs(x = "Decorrelated (transformed) exposure (not on the raw dose scale)",
                     y = "Decorrelated residual",
                     title = "Decorrelated residuals vs decorrelated exposure (two-stage goodness of fit)") +
        ggplot2::theme_minimal(base_size = 11)
      fp <- file.path(outdir, "figures", paste0(prefix, "_gof_residuals.png"))
      (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(fp, plot = p, width = 7, height = 5, dpi = 300, bg = "white")
    } else {
      msg("[warn] gof_residuals figure skipped: expected column 'trcs_1' not found in gof()$tdata (got: %s)",
          paste(names(td), collapse = ", "))
    }
  }, error = function(e) msg("[warn] gof_residuals figure skipped: %s", conditionMessage(e)))
}

# ==================================================================== QC ===
# gof/proc_used_nonlinear/ref_dose_sensitivity_present/dose_assignment_sens_
# present used to be entirely absent from qc_ctx, so build_qc()'s DR-09
# (goodness of fit), DR-04 (ref-dose sensitivity) and DR-11 (dose-assignment
# sensitivity) rows all fell back to their "not applicable/not triggered"
# text on EVERY run, even ones that had actually produced the artefact in
# question (caught in module testing, blocker fix for DR-09/gof; DR-04/DR-11
# were previously "enforced upstream"/"n/a" per references/qc-guardrails.md,
# now restored as live per-run checks to match). dr07_* are passed explicitly
# (not just left to build_qc()'s own fallback recomputation) so the QC row
# and the Results/Limitations prose read the exact same numbers by
# construction, never two independent computations that could drift apart.
qc_ctx <- list(covariance = covariance, covariance_sensitivity = cov_sens, highest_vs_lowest = hvl,
              ref_dose = ref_dose, dose_unit = dose_unit, referent_not_lowest = ref_info$referent_not_lowest_dose,
              extremum = extremum, grid_points = grid_points, knot_sensitivity_table = knot_sens_tbl,
              publication_bias = pub_bias, convergence = convergence_ctx, outcome_type = outcome_type,
              metafor_crosscheck = mf_cross, q_i2 = linear_trend$i2 %||% NA_real_,
              proc_used_linear = proc_lin$proc,
              proc_used_nonlinear = if (!is.null(nonlinear_res)) nonlinear_res$proc else NA_character_,
              gof = gof_res,
              ref_dose_sensitivity_present = !is.null(ref_dose_sens),
              ref_dose_candidates_n = length(ref_candidates),
              dose_assignment_sens_present = !is.null(dose_assignment_sens),
              dose_assignment_sens_n_open = dose_lab_sens_cols$n_open_rows %||% NA_integer_,
              dr07_n_ok_cells = dr07_n_ok_cells, dr07_unstable = dr07_unstable, dr07_p_range_txt = dr07_p_range_txt)
qc <- build_qc(qc_ctx)
render_qc_md(qc, file.path(outdir, "qc", paste0(prefix, "_qc.md")))
utils::write.csv(qc, file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

## qc/extraction_checks.md + qc/convergence.md (spec sec 12, MUST #15/#17):
## previously never produced at all -- a user saw only the one-line DR-12
## pass/fail and had no access to the dose_label->dose mapping, the GL
## pseudo-count reconstruction check (the spec's own words: "the single most
## effective extraction-error check available"), niter, captured warnings, or
## the random-effects correlation-matrix landmine check (major fix M-04).
## Both render_*_md() functions and the checks themselves already existed in
## drmeta_core.R/drmeta_report.R; they were simply never called from here.
mapping_tbl <- dose_label_mapping_table(dat, "dose_label", "dose", "study_id")
gl_check_tbl <- if (outcome_type == "binary" && covariance %in% c("gl", "h")) gl_pseudo_count_check(dat) else NULL
render_extraction_checks_md(mapping_tbl, gl_check_tbl, file.path(outdir, "qc", paste0(prefix, "_extraction_checks.md")))

conv_entries <- list(list(
  label = sprintf("Linear trend (proc=%s)", proc_lin$proc), ok = lin_res$ok, converged = lin_res$converged,
  niter = lin_res$niter, warnings = lin_res$warnings,
  max_abs_corr = if (isTRUE(lin_res$ok)) random_effects_corr_check(lin_fit)$max_abs_corr else NA_real_,
  corr_flag = if (isTRUE(lin_res$ok)) random_effects_corr_check(lin_fit)$flag else FALSE))
if (!is.null(nonlinear_res) && exists("nl_fit_res") && isTRUE(nl_fit_res$ok)) {
  rc <- random_effects_corr_check(nonlinear_res$fit)
  conv_entries[[length(conv_entries) + 1]] <- list(
    label = sprintf("Restricted cubic spline (nk=%d, proc=%s)", nk_used, nonlinear_res$proc),
    ok = nl_fit_res$ok, converged = nl_fit_res$converged, niter = nl_fit_res$niter, warnings = nl_fit_res$warnings,
    max_abs_corr = rc$max_abs_corr, corr_flag = rc$flag)
}
render_convergence_md(conv_entries, file.path(outdir, "qc", paste0(prefix, "_convergence.md")))

blocked <- any(qc$blocking) && !force
if (blocked) msg("[BLOCKED] DR-12 non-convergence blocked the draft; re-run with --allow-nonconvergence or --force to proceed.")

# ============================================================= draft/prose =
draft_ctx <- list(dose_unit = dose_unit_display, exposure_label = exposure_label, outcome_label = outcome_label, per_unit = per_unit, outcome_type = outcome_type, shape = shape,
                  covariance = covariance, method = "REML", n_knots = nk_used,
                  knot_percentiles = if (!is.null(knots_used)) knot_percentile_label(nk_used, knot_values_fixed, knot_rule) else NA,
                  knot_values = if (!is.null(knots_used)) paste(sprintf("%.4g", knots_used), collapse = "/") else NA,
                  proc_used_linear = proc_lin$proc,
                  proc_used_nonlinear = if (!is.null(nonlinear_res)) nonlinear_res$proc else NA_character_,
                  ref_dose = ref_dose, ref_dose_rationale = "pre-specified", alpha = 0.05,
                  publication_bias = pub_bias, linear_trend = linear_trend, nonlinear = wnl, extremum = extremum,
                  dr07_triggered = dr07_triggered, dr07_unstable = dr07_unstable, vpc = vpc_res,
                  highest_vs_lowest = hvl, covariance_sensitivity = cov_sens, gof = gof_res,
                  has_ref_dose_sens = !is.null(ref_dose_sens),
                  has_dose_assignment_sens = !is.null(dose_assignment_sens),
                  has_loo = !is.null(loo_tbl),
                  subgroup_summaries = subgroup_summaries,
                  ref_dose_candidates_txt = paste(sprintf("%.4g", ref_candidates), collapse = ", "))

methods_txt <- build_methods_draft(draft_ctx)
results_txt <- build_results_draft(draft_ctx)
# build_limitations_draft() already existed (P2 sec 6.3's mandatory
# Limitation sentence when the deviance test rejects the spline's fit, plus
# the DR-07 instability/not-assessable caveat) but was never called -- no
# draft ever had a "## Limitations" section at all (minor fix, and part of
# blocker fix B-02's "force a Limitation sentence" requirement).
limitations_txt <- build_limitations_draft(draft_ctx)
legend_txt <- figure_legend_dose_response(draft_ctx)
funnel_legend_txt <- if (!is.null(pub_bias) && isTRUE(pub_bias$assessed)) figure_legend_funnel(draft_ctx) else ""
draft_legend_txt <- paste(Filter(nzchar, c(legend_txt, funnel_legend_txt)), collapse = "\n\n")

if (blocked) {
  writeLines(c("# Draft withheld", "", "DR-12 (non-convergence) blocked this draft. See qc/*_qc.md.",
              "Re-run with --allow-nonconvergence (keeps the unconverged fit, recorded in provenance/) or --force."),
            file.path(outdir, "draft", paste0(prefix, "_draft.md")))
} else {
  writeLines(c(methods_txt, "", results_txt, "", limitations_txt, "", "## Figure legend", "", draft_legend_txt),
            file.path(outdir, "draft", paste0(prefix, "_draft.md")))
}

# ============================================================ provenance ===
# publication_bias_model_differs_from_primary and the subgroups_* lines are
# the provenance records spec sec 6.4's landing rule and M-03's fix
# respectively require -- neither existed before (caught in module testing:
# run4's session_info.txt had no note that Egger/Begg used a different model
# than the primary one-stage fit; edgeI's spec_used.yaml omitted `subgroups`
# entirely even though a second variable was silently dropped).
pub_bias_model_differs <- if (!is.null(pub_bias) && isTRUE(pub_bias$assessed)) {
  !identical(proc_lin$proc, "2stage")
} else NA
prov_lines <- c(drm_session_block(), "", sprintf("outcome_type: %s", outcome_type),
                sprintf("shape: %s", shape), sprintf("proc_requested: %s", proc_request),
                sprintf("proc_used_linear: %s", proc_lin$proc),
                sprintf("proc_used_nonlinear: %s", if (!is.null(nonlinear_res)) nonlinear_res$proc else NA_character_),
                sprintf("covariance: %s", covariance), sprintf("ref_dose: %.6g", ref_dose),
                sprintf("knots_used: %s", if (!is.null(knots_used)) paste(sprintf("%.6g", knots_used), collapse = ",") else NA),
                sprintf("grid_points: %d", grid_points), sprintf("model_spec_hash: %s", spec_hash),
                sprintf("force_used: %s", force), sprintf("allow_nonconvergence: %s", allow_nonconv),
                sprintf("open_lowest_multiplier: %.3f", open_lo_mult), sprintf("open_highest_multiplier: %.3f", open_hi_mult),
                sprintf("publication_bias_model_differs_from_primary: %s", pub_bias_model_differs),
                sprintf("subgroups_requested: %s", if (length(subgroup_var)) paste(subgroup_var, collapse = ",") else NA),
                sprintf("subgroups_analysed: %s", if (length(subgroup_summaries)) paste(names(subgroup_summaries), collapse = ",") else NA),
                sprintf("subgroups_skipped: %s", if (length(subgroup_skipped)) paste(subgroup_skipped, collapse = ",") else NA))
writeLines(prov_lines, file.path(outdir, "provenance", "session_info.txt"))

spec_used <- list(drmeta = list(outcome_type = outcome_type, ref_dose = ref_dose, dose_unit = dose_unit,
                                per_unit = per_unit, shape = shape, knots = nk_used, knot_rule = knot_rule,
                                proc = proc_request, covariance = covariance, grid_points = grid_points,
                                open_ended = list(lowest_multiplier = open_lo_mult, highest_multiplier = open_hi_mult),
                                subgroups = if (length(subgroup_var)) subgroup_var else NULL,
                                ref_dose_candidates = ref_candidates,
                                knot_values_resolved = knots_used))
if (requireNamespace("yaml", quietly = TRUE)) {
  yaml::write_yaml(spec_used, file.path(outdir, "provenance", "spec_used.yaml"))
}

# ============================================================= results.json
results_list <- list(linear_trend = linear_trend, nonlinear_wald = wnl, extremum = extremum,
                     n_studies = n_studies, n_rows = nrow(dat), proc_linear = proc_lin$proc,
                     proc_nonlinear = if (!is.null(nonlinear_res)) nonlinear_res$proc else NA_character_,
                     gof = if (!is.null(gof_res)) list(D = gof_res$D, df = gof_res$df, p = gof_res$p,
                                                        R2 = gof_res$R2, R2adj = gof_res$R2adj) else NULL,
                     model_spec_hash = spec_hash, qc_blocking = blocked)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_list, auto_unbox = TRUE, null = "null", digits = 6),
            file.path(outdir, paste0(prefix, "_results.json")))
} else {
  dput(results_list, file.path(outdir, paste0(prefix, "_results.txt")))
}

msg("[done] outputs written to %s", normalizePath(outdir))

ms_content_finish()
