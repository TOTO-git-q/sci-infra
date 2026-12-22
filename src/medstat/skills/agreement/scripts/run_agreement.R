#!/usr/bin/env Rscript
# run_agreement.R -- one-command agreement, reliability, and
# outcome-misclassification analysis (medstat / agreement skill).
#
# Four routes, one per --analysis value:
#   kappa         Cohen's kappa, weighted kappa, binary PABAK companions,
#                 Fleiss' kappa for three or more raters
#   icc           an explicitly selected intraclass correlation coefficient
#   bland-altman  one independent pair per subject, with the clinical gate
#   qba           outcome-misclassification quantitative bias analysis for a
#                 crude binary exposure-by-outcome table
#
# Contract: research/phase3/P3-agreement.md. Scope ruling: agreement is not
# validity and not accuracy; no reader-facing surface produced here may say
# otherwise, and a release scan enforces that before anything is published.
#
# Usage:
#   Rscript run_agreement.R --analysis kappa --input ratings.csv --format wide \
#     --id-col patient_id --rater-cols nursing_review,icd_algorithm \
#     --scale nominal --outdir results/agreement --prefix nursing_icd \
#     --labels labels.yaml
#
# Run with --help for the full option list. ASCII only on purpose: R on Windows
# with a non-UTF8 locale mangles UTF-8 source.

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
  source(file.path(here, "agreement_core.R"))
  source(file.path(here, "agreement_qc.R"))
  source(file.path(here, "agreement_plot.R"))
  source(file.path(here, "agreement_report.R"))
}))

msg <- function(...) cat(sprintf(...), "\n", sep = "")

USAGE <- "
Agreement, reliability, and outcome-misclassification analysis (medstat / agreement)

Required
  --analysis WORD        kappa | icc | bland-altman | qba
  --input PATH           input CSV
  --outdir PATH          output directory (created; nothing else is written)
  --prefix STEM          artifact stem, [A-Za-z0-9][A-Za-z0-9._-]*
  --labels PATH          label map (.yaml/.yml/.json/.csv with key,label);
                         --labels-file is an accepted alias. Mandatory: it must
                         cover every reader-facing variable, category, rater,
                         method, exposure, and outcome.

Common
  --spec PATH            module-local YAML with an 'agreement:' block; CLI wins
  --id-col NAME          subject identifier column
  --format WORD          wide | long | counts (default wide; qba defaults to counts)
  --confidence-level P   default 0.95
  --ci-method WORD       analytic | bootstrap (default analytic)
  --bootstrap-reps N     default 2000
  --seed N               required for any bootstrap or simulation path
  --interpretation WORD  landis-koch | mchugh | none (default landis-koch)
  --missing WORD         fail (the only accepted value in v1)

Categorical agreement (--analysis kappa)
  --rater-cols A,B[,C]   two raters route to Cohen kappa; three or more route to Fleiss
  --rater-col NAME       long format: the rater column
  --rating-col NAME      long format: the rating column
  --count-col NAME       counts format: the cell-count column
  --scale WORD           nominal | ordinal (default nominal)
  --levels A,B,C         ordered category vector; REQUIRED for --scale ordinal
  --weights WORD         none | linear | quadratic | both (nominal data must use none)
  --paradox-agreement P            default 0.80
  --paradox-kappa K                default 0.60
  --paradox-prevalence-index P     default 0.50
  --paradox-bias-index B           default 0.20
  --marginal-divergence D          default 0.20 (total-variation, non-binary tables)

Intraclass correlation (--analysis icc)
  --rater-cols A,B,C           the rater columns (complete balanced matrix)
  --icc-model WORD             auto | oneway | twoway (default auto)
  --icc-definition WORD        agreement | consistency
  --icc-unit WORD              single | average
  --rater-population WORD      random | fixed
  --same-raters BOOL           true | false
  --adequacy-threshold X       user acceptability threshold; takes precedence over any band
  --icc-fixed-agreement-rationale TEXT  required to permit fixed raters + absolute agreement

Bland-Altman (--analysis bland-altman)
  --method-a-col NAME
  --method-b-col NAME
  --difference WORD            b-minus-a | a-minus-b
  --units TEXT                 measurement units shown on the figure and in the drafts
  --clinical-limit-lower X     prespecified acceptable difference, lower bound
  --clinical-limit-upper X     prespecified acceptable difference, upper bound

Outcome-misclassification bias analysis (--analysis qba)
  --exposure-col NAME          --outcome-col NAME          --count-col NAME
  --exposed-level VALUE        --unexposed-level VALUE
  --case-level VALUE           --noncase-level VALUE
  --mode WORD                  deterministic | grid | probabilistic
  --differential BOOL          true | false
  --se-exposed X   --se-unexposed X   --sp-exposed X   --sp-unexposed X
  --se-exposed-range lo,hi   --se-unexposed-range lo,hi
  --sp-exposed-range lo,hi   --sp-unexposed-range lo,hi
  --validation PATH            validation counts CSV
                               (reference_outcome, observed_outcome, n[, exposure_stratum]);
                               outcome levels must equal --case-level/--noncase-level, and
                               a differential analysis needs exposure_stratum values equal
                               to --exposed-level/--unexposed-level (matched by value)
  --corr-se R                  probabilistic differential only: correlation of the exposed and
                               unexposed sensitivity draws, in [0, 1) (default 0 = independent)
  --corr-sp R                  same for specificity (default 0 = independent)
  --simulations N              default 10000
  --effect-measure WORD        rr | or (default rr; both are always tabulated)
  --reference-note TEXT        describes an imperfect or partly documented reference standard
  --continuity-correction WORD only 'none' is accepted

Testing hook
  MEDSTAT_AGREEMENT_SIMULATE_MISSING=pkg1,pkg2 makes the boundary check treat those
  packages as absent, so the dependency-refusal paths can be tested without uninstalling.
  MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT=N shifts the analysed count published in the
  machine result by N, so AG-18's cross-artifact error path can be tested positively.
  The run must then abort with MS_RELEASE_BLOCKED and leave no artifact.
"

# ------------------------------------------------------------ arg parsing ----
# Hand-rolled from commandArgs(trailingOnly = TRUE). Supports --key value and
# --key=value; rejects duplicate keys, unknown keys, and missing values.
KNOWN_KEYS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force",
  "help", "analysis", "input", "outdir", "prefix", "labels", "labels-file", "spec",
  "id-col", "format", "confidence-level", "ci-method", "bootstrap-reps", "seed",
  "interpretation", "missing",
  "rater-cols", "rater-col", "rating-col", "count-col", "scale", "levels", "weights",
  "paradox-agreement", "paradox-kappa", "paradox-prevalence-index", "paradox-bias-index",
  "marginal-divergence",
  "icc-model", "icc-definition", "icc-unit", "rater-population", "same-raters",
  "adequacy-threshold", "icc-fixed-agreement-rationale",
  "method-a-col", "method-b-col", "difference", "units",
  "clinical-limit-lower", "clinical-limit-upper",
  "exposure-col", "outcome-col", "exposed-level", "unexposed-level",
  "case-level", "noncase-level", "mode", "differential",
  "se-exposed", "se-unexposed", "sp-exposed", "sp-unexposed",
  "se-exposed-range", "se-unexposed-range", "sp-exposed-range", "sp-unexposed-range",
  "validation", "simulations", "effect-measure", "reference-note", "continuity-correction",
  "corr-se", "corr-sp"
)

parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      ag_stop("MS_INVALID_PARAMETER", "unexpected positional argument '%s'; every option must start with '--'.", a)
    }
    key <- sub("^--", "", a)
    val <- NULL
    if (grepl("=", key, fixed = TRUE)) {
      pos <- regexpr("=", key, fixed = TRUE)
      val <- substring(key, pos + 1)
      key <- substring(key, 1, pos - 1)
      i <- i + 1
    } else if (key %in% c("help", "differential","force","same-raters") && (i == length(argv) || startsWith(argv[i + 1L], "--"))) {
      val <- "true"; i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      val <- argv[i + 1]; i <- i + 2
    } else {
      ag_stop("MS_INVALID_PARAMETER", "option '--%s' was given without a value.", key)
    }
    if (!key %in% KNOWN_KEYS) {
      ag_stop("MS_UNKNOWN_OPTION", "unknown option '--%s'. Run with --help for the option list.", key)
    }
    if (!is.null(out[[key]])) {
      ag_stop("MS_DUPLICATE_OPTION", "option '--%s' was given more than once; every option may appear at most once.", key)
    }
    out[[key]] <- val
    if (is.null(val) || !nzchar(val)) {
      if (!identical(key, "units") && !identical(key, "reference-note")) {
        ag_stop("MS_INVALID_PARAMETER", "option '--%s' was given an empty value.", key)
      }
    }
  }
  out
}

read_module_spec <- function(path) {
  # Module-local reader, not _shared/scripts/spec.R: validate_spec() there is
  # shaped for the single exposure-outcome association model and does not know
  # about rater matrices, ICC design metadata, or bias-analysis parameters.
  # CONVENTIONS.md section 7.1 rules this an accepted permanent pattern.
  if (!file.exists(path)) ag_stop("MS_FILE_NOT_FOUND", "--spec file '%s' does not exist.", basename(path))
  if (!ag_pkg_available("yaml")) ag_stop("MS_PACKAGE_MISSING", "reading --spec requires the 'yaml' package.")
  y <- yaml::read_yaml(path)
  if (is.null(y)) return(list())
  blk <- if (!is.null(y$agreement)) y$agreement else y
  if (!is.list(blk)) ag_stop("MS_INVALID_PARAMETER", "--spec must contain a mapping (optionally under an 'agreement:' key).")
  out <- list()
  for (nm in names(blk)) {
    key <- gsub("_", "-", nm, fixed = TRUE)
    if (!key %in% KNOWN_KEYS) {
      ag_stop("MS_UNKNOWN_OPTION", "--spec contains unknown key '%s'.", nm)
    }
    v <- blk[[nm]]
    if (is.logical(v)) v <- if (isTRUE(v)) "true" else "false"
    out[[key]] <- paste(as.character(v), collapse = ",")
  }
  out
}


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
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["data"]])) {
    if (!is.null(opt[["input"]])) stop("MS_INVALID_PARAMETER: use --data or --input, not both.", call. = FALSE)
    opt[["input"]] <- opt[["data"]]; opt[["data"]] <- NULL
  }
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --adequacy-threshold VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --analysis VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --bootstrap-reps VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --case-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --clinical-limit-lower VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --clinical-limit-upper VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --confidence-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --continuity-correction VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --corr-se VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --corr-sp VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --count-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --difference VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --differential true|false  Explicit value; a bare switch means true.\n  --effect-measure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposed-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --format VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --icc-definition VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --icc-fixed-agreement-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --icc-model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --icc-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --id-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --input VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --interpretation VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --key VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --levels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --marginal-divergence VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --method-a-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --method-b-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --missing VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mode VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --noncase-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --paradox-agreement VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --paradox-bias-index VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --paradox-kappa VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --paradox-prevalence-index VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rater-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rater-cols VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rater-population VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rating-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reference-note VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --same-raters true|false  Explicit value; a bare switch means true.\n  --scale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-exposed VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-exposed-range VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-unexposed VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-unexposed-range VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --simulations VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sp-exposed VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sp-exposed-range VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sp-unexposed VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sp-unexposed-range VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --unexposed-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --units VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --validation VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
if (!length(argv)) { cat(USAGE); quit(status = 0) }
opt_cli <- .ms_public_cli(parse_args(argv))
if (!is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

spec_opts <- if (!is.null(opt_cli[["spec"]])) read_module_spec(opt_cli[["spec"]]) else list()
opt <- utils::modifyList(spec_opts, opt_cli)   # CLI wins over --spec
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
gv <- function(key, default = NULL) {
  v <- opt[[key]]
  if (is.null(v)) default else v
}

# ------------------------------------------------------------- validation ----
family <- gv("analysis")
if (is.null(family)) { cat(USAGE); ag_stop("MS_MISSING_PARAMETER", "--analysis is required.") }
if (!family %in% c("kappa", "icc", "bland-altman", "qba")) {
  ag_stop("MS_INVALID_PARAMETER", "--analysis must be kappa, icc, bland-altman, or qba; got '%s'.", family)
}
input_path <- gv("input"); outdir <- gv("outdir"); prefix <- gv("prefix")
labels_path <- gv("labels") %||% gv("labels-file")
req <- character(0)
if (is.null(input_path)) req <- c(req, "--input")
if (is.null(outdir)) req <- c(req, "--outdir")
if (is.null(prefix)) req <- c(req, "--prefix")
if (length(req)) { cat(USAGE); ag_stop("MS_MISSING_PARAMETER", "missing required argument(s): %s", paste(req, collapse = ", ")) }
if (is.null(labels_path)) {
  ag_stop("MS_LABEL_MISSING",
          paste0("AG-03: --labels (or --labels-file) is mandatory. Every reader-facing variable, category, ",
                 "rater, method, exposure, and outcome needs an English label so that raw column names and ",
                 "category codes never reach a table, figure, or draft."))
}
prefix <- ag_safe_prefix(prefix)

conf_level <- ag_as_num(gv("confidence-level", "0.95"), "confidence-level")
if (conf_level <= 0 || conf_level >= 1) ag_stop("MS_INVALID_PARAMETER", "--confidence-level must be strictly between 0 and 1.")
ci_method <- gv("ci-method", "analytic")
if (!ci_method %in% c("analytic", "bootstrap")) ag_stop("MS_INVALID_PARAMETER", "--ci-method must be analytic or bootstrap.")
boot_reps <- ag_as_int(gv("bootstrap-reps", "2000"), "bootstrap-reps")
if (boot_reps < 100) ag_stop("MS_INVALID_PARAMETER", "--bootstrap-reps must be at least 100.")
scheme <- gv("interpretation", "landis-koch")
if (!scheme %in% c("landis-koch", "mchugh", "none")) {
  ag_stop("MS_INVALID_PARAMETER", "--interpretation must be landis-koch, mchugh, or none.")
}
missing_policy <- gv("missing", "fail")
if (!identical(missing_policy, "fail")) {
  ag_stop("MS_INVALID_PARAMETER",
          paste0("--missing accepts only 'fail' in v1. Silent complete-case deletion changes the analysed ",
                 "population without saying so; handle the missing ratings explicitly before this step."))
}
cc <- gv("continuity-correction", "none")
if (!identical(cc, "none")) {
  ag_stop("MS_INVALID_PARAMETER",
          "--continuity-correction accepts only 'none'; silently adding 0.5 to an invalid corrected cell is refused.")
}
seed_raw <- gv("seed")
seed <- if (is.null(seed_raw)) NULL else ag_as_int(seed_raw, "seed")

thresholds <- AG_DEFAULTS
thresholds$paradox_agreement <- ag_as_num(gv("paradox-agreement", thresholds$paradox_agreement), "paradox-agreement")
thresholds$paradox_kappa <- ag_as_num(gv("paradox-kappa", thresholds$paradox_kappa), "paradox-kappa")
thresholds$paradox_prevalence_index <- ag_as_num(gv("paradox-prevalence-index", thresholds$paradox_prevalence_index), "paradox-prevalence-index")
thresholds$paradox_bias_index <- ag_as_num(gv("paradox-bias-index", thresholds$paradox_bias_index), "paradox-bias-index")
thresholds$marginal_tv_distance <- ag_as_num(gv("marginal-divergence", thresholds$marginal_tv_distance), "marginal-divergence")

labels <- ag_read_labels(labels_path)
lab <- function(key, fallback = NULL) ag_label(labels, key, fallback)
population_label <- lab("population", "the study population")
measurement_label <- lab("measurement", "the measurement")

ag_declare_templates()
ci_label <- ag_ci_label(conf_level)
conf_pct <- sprintf("%s%%", formatC(round(100 * conf_level), format = "d"))
family_label <- switch(family,
                       "kappa" = "categorical agreement between raters",
                       "icc" = "intraclass correlation reliability",
                       "bland-altman" = "Bland-Altman method comparison",
                       "qba" = "outcome-misclassification bias analysis")

# The typed refusal (template 7.9) is the only reader-facing surface a failed
# run produces, and it reaches the caller on stderr because MUST-15 forbids
# leaving partial scientific artifacts behind.
refuse <- function(reason, action) {
  stop(ag_refusal_text(family_label, reason, action), call. = FALSE)
}

# ------------------------------------------------------------------ staging --
outdir_existed <- dir.exists(outdir)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outdir <- normalizePath(outdir, winslash = "/", mustWork = FALSE)
staging <- file.path(outdir, sprintf(".staging_%s_%d", prefix, Sys.getpid()))
if (dir.exists(staging)) unlink(staging, recursive = TRUE)
dir.create(staging, showWarnings = FALSE, recursive = TRUE)
SUBDIRS <- c("tables", "figures", "report", "qc", "machine", "provenance", "draft", "publication")
for (s in SUBDIRS) dir.create(file.path(staging, s), showWarnings = FALSE)
ms_run_start(staging, prefix, module = "agreement")
source(file.path(shared,"content_gate.R"))
ms_content_init(opt,"agreement",staging,prefix,label_map=labels)
cleanup_ok <- FALSE
ag_cleanup <- function() {
  if (cleanup_ok) return(invisible(NULL))
  if (dir.exists(staging)) unlink(staging, recursive = TRUE)
  # A failed run must not leave a scientific artifact behind, and it must not
  # leave a directory it created either: an empty results/ folder reads as
  # "the analysis ran and produced nothing", which is not what happened.
  if (!outdir_existed && dir.exists(outdir) &&
      !length(list.files(outdir, all.files = TRUE, no.. = TRUE))) {
    unlink(outdir, recursive = TRUE)
  }
  while (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
  if (file.exists("Rplots.pdf")) unlink("Rplots.pdf")
  invisible(NULL)
}
# NOTE (real bug found on 2026-08-23): a top-level on.exit() in a script run by
# Rscript does NOT fire when stop() aborts the run, so the staging directory
# survived every typed refusal. options(error = ) is the handler that actually
# runs in non-interactive R, and it must quit explicitly so the exit status
# stays non-zero.
options(error = function() { ag_cleanup(); quit(save = "no", status = 1, runLast = FALSE) })
sp <- function(sub, name) file.path(staging, sub, sprintf("%s_%s", prefix, name))

# grid measurement needs a device; keep the default one from ever opening in cwd
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

dat <- ag_read_csv(input_path)
input_sha <- ag_sha256(input_path)
n_input_rows <- nrow(dat)

packages <- list()
qc <- ag_qc_new()
fallback_note <- NULL
artifacts <- character(0)

# =============================================================== KAPPA ========
result <- NULL
effect_rows <- list()
table_titles <- list()
figure_legends <- list()
result_paragraphs <- character(0)
caveats <- character(0)
methods_analysis <- ""
estimand_sentence <- ""
scope_sentence <- ""
flow_sentence <- ""

if (family == "kappa") {
  fmt <- gv("format", "wide")
  if (!fmt %in% c("wide", "long", "counts")) ag_stop("MS_INVALID_PARAMETER", "--format must be wide, long, or counts.")
  rater_cols <- ag_split_csv(gv("rater-cols"))
  if (is.null(rater_cols)) ag_stop("MS_MISSING_PARAMETER", "--rater-cols is required for --analysis kappa.")
  scale <- gv("scale", "nominal")
  if (!scale %in% c("nominal", "ordinal")) ag_stop("MS_INVALID_PARAMETER", "--scale must be nominal or ordinal.")
  weights_kind <- gv("weights", if (scale == "ordinal") "both" else "none")
  if (!weights_kind %in% c("none", "linear", "quadratic", "both")) {
    ag_stop("MS_INVALID_PARAMETER", "--weights must be none, linear, quadratic, or both.")
  }
  levels_declared <- ag_split_csv(gv("levels"))

  built <- ag_build_ratings(dat, fmt, gv("id-col"), rater_cols, gv("rater-col"), gv("rating-col"),
                            gv("count-col"), levels_declared)
  levels_final <- ag_resolve_levels(built$ratings, scale, levels_declared)

  ag_require_labels(labels, rater_cols, "rater column")
  ag_require_labels(labels, levels_final, "category level")
  rater_labels <- vapply(rater_cols, function(k) lab(k), character(1))
  level_labels <- vapply(levels_final, function(k) lab(k), character(1))

  if (length(rater_cols) >= 3) {
    if (identical(ci_method, "bootstrap") || TRUE) {
      if (is.null(seed)) ag_stop("MS_MISSING_PARAMETER", "--seed is required for the Fleiss route (its interval is a subject bootstrap).")
    }
    packages <- list(ag_pkg_record("irr", "Fleiss' kappa for m raters"))
    fl <- ag_fleiss_route(built$ratings, levels_final, conf_level, boot_reps, seed, scheme)
    result <- list(kind = "fleiss", fleiss = fl,
                   n_subjects = fl$n_subjects, n_raters = fl$n_raters,
                   rater_labels = rater_labels, level_labels = level_labels, levels = levels_final)
  } else {
    packages <- list(ag_pkg_record("vcd", "two-rater kappa coefficient and approximate large-sample SE"),
                     ag_pkg_record("epiR", "PABAK, prevalence index, and bias index"))
    if (identical(ci_method, "bootstrap") && is.null(seed)) {
      ag_stop("MS_MISSING_PARAMETER", "--seed is required when --ci-method bootstrap is selected.")
    }
    kp <- ag_kappa_route(built$ratings, built$weights, levels_final, scale, weights_kind,
                         conf_level, ci_method, boot_reps, seed %||% 0L, scheme, thresholds)
    result <- list(kind = "cohen", kappa = kp,
                   rater_labels = rater_labels, level_labels = level_labels, levels = levels_final)
  }
  result$format <- fmt
  result$has_ids <- built$has_ids
  result$n_input <- built$n_input
  result$ratings_matrix <- built$ratings
}

# ================================================================= ICC ========
if (family == "icc") {
  rater_cols <- ag_split_csv(gv("rater-cols"))
  if (is.null(rater_cols) || length(rater_cols) < 2) {
    ag_stop("MS_MISSING_PARAMETER", "--rater-cols must name at least two rater columns for --analysis icc.")
  }
  id_col <- gv("id-col")
  if (is.null(id_col)) ag_stop("MS_MISSING_PARAMETER", "--id-col is required for --analysis icc (MUST-01).")
  ag_need_cols(dat, c(id_col, rater_cols), "the ICC column(s)")
  ids <- as.character(dat[[id_col]])
  if (anyDuplicated(ids)) {
    ag_stop("MS_DUPLICATE_ID", "AG-02: --analysis icc needs one row per subject; %d duplicate ID(s) were found.",
            length(unique(ids[duplicated(ids)])))
  }
  mat <- as.matrix(dat[, rater_cols, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- ids
  ag_require_labels(labels, rater_cols, "rater column")
  rater_labels <- vapply(rater_cols, function(k) lab(k), character(1))

  design <- ag_icc_design(gv("icc-model", "auto"), gv("icc-definition"), gv("icc-unit"),
                          gv("rater-population"), ag_as_bool(gv("same-raters"), "same-raters"),
                          gv("icc-fixed-agreement-rationale"))
  packages <- list(ag_pkg_record("irr", "primary intraclass correlation engine"),
                   ag_pkg_record("psych", "constrained documented ICC fallback"))
  icc <- ag_icc_route(mat, design, conf_level)
  if (isTRUE(icc$fallback_used)) {
    # The estimand is unchanged, so the hash is unchanged -- but the ESTIMATOR
    # is not, and the reader must not infer from "the form is unchanged" that
    # the number is (gate 2026-08-23, Minor 7).
    fallback_note <- sprintf(paste0("The primary engine irr::icc was unavailable in this R library, so the ",
                                    "documented constrained fallback psych::ICC %s was used for the exactly ",
                                    "mapped complete balanced matrix. The ICC form, design, definition, and ",
                                    "unit are unchanged, and the estimand hash is therefore unchanged; the ",
                                    "estimator is not. psych::ICC fits the variance components by a mixed ",
                                    "model, so its point estimate and its interval can differ from the ",
                                    "primary engine's on the same data. The variance-component fit %s by the ",
                                    "fallback engine."),
                             icc$engine_version,
                             if (isTRUE(icc$fallback_singular_fit))
                               "was reported as singular" else "was not reported as singular")
  }
  adequacy <- if (is.null(gv("adequacy-threshold"))) NULL else ag_as_num(gv("adequacy-threshold"), "adequacy-threshold")
  result <- list(kind = "icc", icc = icc, rater_labels = rater_labels, adequacy = adequacy,
                 n_input = nrow(dat))
}

# ======================================================== BLAND-ALTMAN ========
if (family == "bland-altman") {
  a_col <- gv("method-a-col"); b_col <- gv("method-b-col")
  if (is.null(a_col) || is.null(b_col)) {
    ag_stop("MS_MISSING_PARAMETER", "--method-a-col and --method-b-col are required for --analysis bland-altman.")
  }
  id_col <- gv("id-col")
  if (is.null(id_col)) ag_stop("MS_MISSING_PARAMETER", "--id-col is required for --analysis bland-altman (MUST-01).")
  ag_need_cols(dat, c(id_col, a_col, b_col), "the Bland-Altman column(s)")
  ids <- as.character(dat[[id_col]])
  if (anyDuplicated(ids)) {
    dupn <- length(unique(ids[duplicated(ids)]))
    ag_stop("MS_REPEATED_MEASURES",
            paste0("AG-12: v1 accepts exactly one independent pair per subject, but %d subject ID(s) appear more ",
                   "than once, which makes this a repeated-measures or clustered design. Ordinary limits of ",
                   "agreement understate the uncertainty in that design. Required action: reduce to one pair per ",
                   "subject, or wait for the repeated-measures estimand this module deliberately refuses in v1."),
            dupn)
  }
  dir_word <- gv("difference")
  if (is.null(dir_word)) ag_stop("MS_MISSING_PARAMETER", "--difference is required and has no default; the caller declares the difference direction.")
  if (!dir_word %in% c("b-minus-a", "a-minus-b")) ag_stop("MS_INVALID_PARAMETER", "--difference must be b-minus-a or a-minus-b.")
  cl <- if (is.null(gv("clinical-limit-lower"))) NULL else ag_as_num(gv("clinical-limit-lower"), "clinical-limit-lower")
  cu <- if (is.null(gv("clinical-limit-upper"))) NULL else ag_as_num(gv("clinical-limit-upper"), "clinical-limit-upper")
  if (xor(is.null(cl), is.null(cu))) {
    ag_stop("MS_INVALID_PARAMETER",
            "AG-12: clinical acceptability limits must be supplied as a pair; give both --clinical-limit-lower and --clinical-limit-upper or neither.")
  }
  if (!is.null(cl) && !(cl < cu)) {
    ag_stop("MS_INVALID_PARAMETER", "AG-12: --clinical-limit-lower (%s) must be strictly below --clinical-limit-upper (%s).",
            ag_fmt(cl), ag_fmt(cu))
  }
  ag_require_labels(labels, c(a_col, b_col), "method column")
  method_labels <- c(lab(a_col), lab(b_col))
  units <- gv("units", "")
  ba <- ag_bland_altman(as.numeric(dat[[a_col]]), as.numeric(dat[[b_col]]), ids, dir_word, conf_level, cl, cu)
  ba$direction_text <- if (identical(dir_word, "b-minus-a")) {
    sprintf("%s minus %s", method_labels[2], method_labels[1])
  } else {
    sprintf("%s minus %s", method_labels[1], method_labels[2])
  }
  result <- list(kind = "bland_altman", ba = ba, method_labels = method_labels, units = units,
                 n_input = nrow(dat))
  packages <- list()
}

# ================================================================= QBA ========
if (family == "qba") {
  fmt <- gv("format", "counts")
  exp_col <- gv("exposure-col"); out_col <- gv("outcome-col")
  if (is.null(exp_col) || is.null(out_col)) {
    ag_stop("MS_MISSING_PARAMETER", "--exposure-col and --outcome-col are required for --analysis qba.")
  }
  ag_need_cols(dat, c(exp_col, out_col), "the bias-analysis column(s)")
  exposed_lv <- gv("exposed-level"); case_lv <- gv("case-level")
  if (is.null(exposed_lv) || is.null(case_lv)) {
    ag_stop("MS_MISSING_PARAMETER", "--exposed-level and --case-level are required; the orientation of the 2x2 table is never inferred.")
  }
  ex <- trimws(as.character(dat[[exp_col]])); ou <- trimws(as.character(dat[[out_col]]))
  unexposed_lv <- gv("unexposed-level") %||% setdiff(unique(ex), exposed_lv)[1]
  noncase_lv <- gv("noncase-level") %||% setdiff(unique(ou), case_lv)[1]
  if (is.na(unexposed_lv) || is.na(noncase_lv)) {
    ag_stop("MS_INVALID_INPUT", "AG-01: the exposure and outcome columns must each contain exactly two levels.")
  }
  if (!setequal(unique(ex), c(exposed_lv, unexposed_lv)) || !setequal(unique(ou), c(case_lv, noncase_lv))) {
    ag_stop("MS_LEVEL_MISMATCH",
            "AG-04: declared levels do not match the data. Exposure declared %s/%s, observed %s. Outcome declared %s/%s, observed %s.",
            exposed_lv, unexposed_lv, paste(unique(ex), collapse = "/"),
            case_lv, noncase_lv, paste(unique(ou), collapse = "/"))
  }
  if (identical(fmt, "counts")) {
    cnt_col <- gv("count-col")
    if (is.null(cnt_col)) ag_stop("MS_MISSING_PARAMETER", "--count-col is required for --format counts.")
    ag_need_cols(dat, cnt_col, "the count column")
    n <- suppressWarnings(as.numeric(dat[[cnt_col]]))
    if (any(is.na(n)) || any(n < 0) || any(abs(n - round(n)) > 1e-9)) {
      ag_stop("MS_INVALID_INPUT", "AG-01: '%s' must contain non-negative integer counts.", cnt_col)
    }
    cell <- paste(ex, ou, sep = "\r")
    if (anyDuplicated(cell)) ag_stop("MS_DUPLICATE_ID", "AG-02: counts input must have exactly one row per cell.")
    want <- as.vector(outer(c(exposed_lv, unexposed_lv), c(case_lv, noncase_lv), paste, sep = "\r"))
    if (length(setdiff(want, cell))) {
      ag_stop("MS_INVALID_INPUT", "AG-01: counts input must contain exactly one row per declared cell; %d cell(s) are absent.",
              length(setdiff(want, cell)))
    }
    getn <- function(e, o) sum(n[ex == e & ou == o])
  } else {
    id_col <- gv("id-col")
    if (!is.null(id_col)) {
      ag_need_cols(dat, id_col, "the --id-col column")
      if (anyDuplicated(as.character(dat[[id_col]]))) {
        ag_stop("MS_DUPLICATE_ID", "AG-02: per-subject bias-analysis input needs one row per subject.")
      }
    }
    getn <- function(e, o) sum(ex == e & ou == o)
  }
  a <- getn(exposed_lv, case_lv); b <- getn(exposed_lv, noncase_lv)
  cc_ <- getn(unexposed_lv, case_lv); d <- getn(unexposed_lv, noncase_lv)
  if (any(c(a, b, cc_, d) < 0) || (a + b) == 0 || (cc_ + d) == 0) {
    ag_stop("MS_INVALID_INPUT", "AG-01: both exposure strata must contain at least one observation.")
  }
  ag_require_labels(labels, c(exp_col, out_col, exposed_lv, unexposed_lv, case_lv, noncase_lv),
                    "bias-analysis column or level")
  exposure_label <- lab(exp_col); outcome_label <- lab(out_col)
  exposed_label <- lab(exposed_lv); unexposed_label <- lab(unexposed_lv)
  case_label <- lab(case_lv); noncase_label <- lab(noncase_lv)

  mode <- gv("mode", "deterministic")
  if (!mode %in% c("deterministic", "grid", "probabilistic")) {
    ag_stop("MS_INVALID_PARAMETER", "--mode must be deterministic, grid, or probabilistic.")
  }
  differential <- ag_as_bool(gv("differential", "false"), "differential")
  measure <- tolower(gv("effect-measure", "rr"))
  if (!measure %in% c("rr", "or")) ag_stop("MS_INVALID_PARAMETER", "--effect-measure must be rr or or.")
  measure_label <- if (measure == "rr") "Risk ratio" else "Odds ratio"

  packages <- list(ag_pkg_record("episensr", "deterministic and probabilistic outcome-misclassification bias analysis"))
  # Defect E1: the declared case/non-case levels orient the validation counts.
  validation <- if (is.null(gv("validation"))) NULL else ag_qba_validation_parms(gv("validation"), case_lv, noncase_lv)
  # Defect E2b: strata are matched to the declared exposure levels by value.
  vsel <- NULL
  if (!is.null(validation)) {
    if (isTRUE(differential) && length(validation) < 2) {
      if (mode == "probabilistic") {
        refuse("a differential bias analysis needs stratum-specific validation counts and only one stratum was supplied",
               "add an exposure_stratum column to the validation file with one stratum per exposure group, or declare --differential false")
      }
    } else {
      vsel <- ag_qba_select_strata(validation, differential, exposed_lv, unexposed_lv)
    }
  }
  # Defect E2a: between-stratum correlation of the Se and Sp draws (differential
  # probabilistic analysis only); 0 = independent draws.
  corr_arg <- function(key) {
    v <- ag_as_num(gv(key, "0"), key)
    if (!is.finite(v) || v < 0 || v >= 1) {
      ag_stop("MS_INVALID_PARAMETER", "--%s must lie in [0, 1); got %s.", key, gv(key))
    }
    v
  }
  corr_se <- corr_arg("corr-se"); corr_sp <- corr_arg("corr-sp")

  # Point Se/Sp: explicit values win; otherwise derive from the validation
  # sub-study. Never inferred from anything else.
  pt <- function(key, fallback) {
    v <- gv(key)
    if (!is.null(v)) return(ag_as_num(v, key))
    fallback
  }
  # Defect E2b: in deterministic mode the unexposed point values come from the
  # unexposed validation stratum (matched by value), not from file order.
  vse <- if (!is.null(vsel)) vsel$exposed$se_point else NA_real_
  vsp <- if (!is.null(vsel)) vsel$exposed$sp_point else NA_real_
  vse_u <- if (!is.null(vsel) && isTRUE(differential)) vsel$unexposed$se_point else NA_real_
  vsp_u <- if (!is.null(vsel) && isTRUE(differential)) vsel$unexposed$sp_point else NA_real_
  se_e <- pt("se-exposed", vse); se_u <- pt("se-unexposed", if (isTRUE(differential)) vse_u else se_e)
  sp_e <- pt("sp-exposed", vsp); sp_u <- pt("sp-unexposed", if (isTRUE(differential)) vsp_u else sp_e)
  if (!isTRUE(differential)) { se_u <- se_e; sp_u <- sp_e }

  mat <- ag_qba_matrix(a, b, cc_, d, case_label, noncase_label, exposed_label, unexposed_label)
  # Pre-call reconstruction assertion (MUST-12): episensr reads ROWS as outcome
  # (case first) and COLUMNS as exposure (exposed first). Verify the transpose
  # round-trips to the module's own exposure-by-outcome counts before calling.
  stopifnot(identical(as.numeric(mat[1, 1]), as.numeric(a)),
            identical(as.numeric(mat[2, 1]), as.numeric(b)),
            identical(as.numeric(mat[1, 2]), as.numeric(cc_)),
            identical(as.numeric(mat[2, 2]), as.numeric(d)))
  observed_rr <- (a / (a + b)) / (cc_ / (cc_ + d))
  observed_or <- (a * d) / (b * cc_)

  scenarios <- list(); prob <- NULL
  if (mode == "probabilistic") {
    if (is.null(validation)) {
      refuse("a probabilistic bias analysis needs sensitivity and specificity DISTRIBUTIONS, and only point values were supplied; an interval manufactured from point values would be fabricated uncertainty",
             "supply --validation with a validation-count table, or run --mode deterministic and report a single scenario without an interval")
    }
    if (is.null(seed)) ag_stop("MS_MISSING_PARAMETER", "--seed is required for --mode probabilistic.")
    reps <- ag_as_int(gv("simulations", "10000"), "simulations")
    v1 <- vsel$exposed
    v2 <- vsel$unexposed
    ag_qba_check_parms(v1$se_point, if (isTRUE(differential)) v2$se_point else v1$se_point,
                       v1$sp_point, if (isTRUE(differential)) v2$sp_point else v1$sp_point, differential)
    prob <- ag_qba_probabilistic(mat, v1$se_parms, v1$sp_parms, v2$se_parms, v2$sp_parms,
                                 differential, reps, seed, conf_level,
                                 corr_se = corr_se, corr_sp = corr_sp)
    scenarios <- list(ag_qba_deterministic(mat, v1$se_point, if (isTRUE(differential)) v2$se_point else v1$se_point,
                                           v1$sp_point, if (isTRUE(differential)) v2$sp_point else v1$sp_point,
                                           conf_level, "Validation-study point estimates", differential))
  } else if (mode == "grid") {
    rng <- function(key) {
      v <- ag_split_csv(gv(key), numeric = TRUE)
      if (is.null(v) || length(v) != 2) {
        refuse(sprintf("a grid bias analysis needs a plausible range for every parameter and --%s was absent or malformed", key),
               sprintf("supply --%s lo,hi (two numbers in [0, 1]) for all four parameters, or run --mode deterministic", key))
      }
      sort(v)
    }
    r_se_e <- rng("se-exposed-range"); r_sp_e <- rng("sp-exposed-range")
    r_se_u <- if (isTRUE(differential)) rng("se-unexposed-range") else r_se_e
    r_sp_u <- if (isTRUE(differential)) rng("sp-unexposed-range") else r_sp_e
    lvls <- function(r) sort(unique(c(r[1], mean(r), r[2])))
    grid <- if (isTRUE(differential)) {
      expand.grid(se_e = r_se_e, se_u = r_se_u, sp_e = r_sp_e, sp_u = r_sp_u)
    } else {
      g <- expand.grid(se_e = lvls(r_se_e), sp_e = lvls(r_sp_e))
      data.frame(se_e = g$se_e, se_u = g$se_e, sp_e = g$sp_e, sp_u = g$sp_e)
    }
    for (i in seq_len(nrow(grid))) {
      ag_qba_check_parms(grid$se_e[i], grid$se_u[i], grid$sp_e[i], grid$sp_u[i], differential)
      lbl <- if (isTRUE(differential)) {
        sprintf("Se %s/%s, Sp %s/%s", ag_fmt(grid$se_e[i]), ag_fmt(grid$se_u[i]), ag_fmt(grid$sp_e[i]), ag_fmt(grid$sp_u[i]))
      } else {
        sprintf("Se %s, Sp %s", ag_fmt(grid$se_e[i]), ag_fmt(grid$sp_e[i]))
      }
      scenarios[[length(scenarios) + 1L]] <- ag_qba_deterministic(mat, grid$se_e[i], grid$se_u[i],
                                                                  grid$sp_e[i], grid$sp_u[i],
                                                                  conf_level, lbl, differential)
    }
  } else {
    ag_qba_check_parms(se_e, se_u, sp_e, sp_u, differential)
    lbl <- if (isTRUE(differential)) {
      sprintf("Se %s/%s, Sp %s/%s", ag_fmt(se_e), ag_fmt(se_u), ag_fmt(sp_e), ag_fmt(sp_u))
    } else {
      sprintf("Se %s, Sp %s", ag_fmt(se_e), ag_fmt(sp_e))
    }
    scenarios <- list(ag_qba_deterministic(mat, se_e, se_u, sp_e, sp_u, conf_level, lbl, differential))
  }
  result <- list(kind = "qba", mode = mode, differential = differential,
                 measure = measure, measure_label = measure_label,
                 cells = c(a = a, b = b, c = cc_, d = d),
                 observed_rr = observed_rr, observed_or = observed_or,
                 scenarios = scenarios, prob = prob, validation = validation,
                 labels = list(exposure = exposure_label, outcome = outcome_label,
                               exposed = exposed_label, unexposed = unexposed_label,
                               case = case_label, noncase = noncase_label),
                 n_input = a + b + cc_ + d)
}

# ==================================================== estimand and hashing ====
estimand <- list(
  analysis_family = family,
  unit_of_analysis = if (family == "qba") "subject contributing one exposure-outcome pair" else "subject",
  population = population_label,
  confidence_level = conf_level,
  ci_method = ci_method,
  interpretation_scheme = scheme,
  missing_policy = missing_policy
)
if (family == "kappa") {
  estimand$raters <- unname(result$rater_labels)
  # MUST-03 lists the category scale in the estimand record. The Fleiss route
  # applies no weights either way, but "these categories are ordered" and "these
  # categories are unordered" are still different declarations about the same
  # data, and a hash that cannot tell them apart is not a record of the estimand
  # (gate 2026-08-23, Minor 6).
  estimand$category_scale <- if (identical(result$kind, "fleiss")) scale else result$kappa$scale
  estimand$category_order <- unname(result$level_labels)
  estimand$agreement_definition <- if (identical(result$kind, "fleiss")) {
    "chance-corrected agreement across a fixed number of ratings per subject (Fleiss chance model)"
  } else {
    "chance-corrected agreement between two raters (Cohen chance model)"
  }
  estimand$weights <- if (identical(result$kind, "fleiss")) "none" else gv("weights", if (result$kappa$scale == "ordinal") "both" else "none")
}
if (family == "icc") {
  estimand$raters <- unname(result$rater_labels)
  estimand$icc_form <- result$icc$notation
  estimand$icc_model <- result$icc$design$model_description
  estimand$icc_definition <- result$icc$design$definition_description
  estimand$icc_unit <- result$icc$design$unit_description
  estimand$rater_population <- result$icc$design$rater_population
  estimand$same_raters <- result$icc$design$same_raters
}
if (family == "bland-altman") {
  estimand$methods <- unname(result$method_labels)
  estimand$difference_direction <- result$ba$direction_text
  estimand$units <- result$units
  estimand$clinical_limits <- if (isTRUE(result$ba$clinical_limits_supplied)) {
    c(result$ba$clinical_lower, result$ba$clinical_upper)
  } else "not prespecified"
}
if (family == "qba") {
  estimand$exposure <- result$labels$exposure
  estimand$outcome <- result$labels$outcome
  estimand$orientation <- sprintf("%s versus %s, observed outcome %s versus %s",
                                  result$labels$exposed, result$labels$unexposed,
                                  result$labels$case, result$labels$noncase)
  estimand$effect_measure <- result$measure_label
  estimand$mode <- result$mode
  estimand$differential <- result$differential
  # The assumed sensitivity and specificity ARE the estimand for a bias
  # analysis: "the risk ratio under Se 0.90 / Sp 0.96" and "the risk ratio
  # under Se 0.80 / Sp 0.92" are different quantities, so they must not share
  # an analysis_id or an estimand hash.
  estimand$assumptions <- vapply(result$scenarios, function(s)
    sprintf("%s|%s|%s|%s", ag_fmt(s$se_exposed, 4), ag_fmt(s$se_unexposed, 4),
            ag_fmt(s$sp_exposed, 4), ag_fmt(s$sp_unexposed, 4)), character(1))
  if (!is.null(result$prob)) {
    estimand$prior <- sprintf("Beta(%s,%s) sensitivity; Beta(%s,%s) specificity; %d draws; seed %s",
                              ag_fmt(result$prob$seca_parms[1], 0), ag_fmt(result$prob$seca_parms[2], 0),
                              ag_fmt(result$prob$spca_parms[1], 0), ag_fmt(result$prob$spca_parms[2], 0),
                              result$prob$reps_requested, as.character(result$prob$seed))
  }
}
estimand_hash <- ag_hash_record(estimand)
analysis_id <- sprintf("agreement_%s_%s", gsub("-", "_", family, fixed = TRUE), substr(estimand_hash, 1, 8))

# ======================================================= tables and prose =====
et <- NULL
add_row <- function(..., status = "primary", validate = TRUE) {
  r <- add_effect_rows(NULL, ..., ci_level = conf_level, model_spec_hash = estimand_hash,
                       validate = validate)
  r$status <- status
  et <<- if (is.null(et)) r else rbind(et, r)
  invisible(NULL)
}

# `md_drop` names columns kept in the machine-readable CSV but withheld from the
# rendered .md twin. It exists for one column: `Engine`. MUST-07 requires the
# engine and version on every interval row, and the CSV, the effect table and
# the machine result all carry it; but no exemplar paper prints a package
# version inside a results table, and "epiR::epi.kappa(method=\"fleiss\") 2.0.96"
# in a cell reads as machine output (gate 2026-08-23, Minor 2). The table
# footnote names the engines in prose instead.
write_table <- function(df, name, title, footnote = NULL, md_drop = character(0)) {
  csv <- sp("tables", paste0(name, ".csv"))
  utils::write.csv(df, csv, row.names = FALSE, na = "NA")
  md <- sp("tables", paste0(name, ".md"))
  md_df <- df[, setdiff(names(df), md_drop), drop = FALSE]
  render_md_table(md_df, title = title, footnote = footnote, path = md)
  artifacts <<- c(artifacts, csv, md)
  table_titles[[length(table_titles) + 1L]] <<- list(id = sprintf("Table (%s)", name), title = title)
  invisible(csv)
}

# ---------------------------------------------------------------- KAPPA -------
if (family == "kappa" && identical(result$kind, "cohen")) {
  kp <- result$kappa
  rl <- result$rater_labels; ll <- result$level_labels
  stat_rows <- list()
  for (r in kp$coefficients) {
    stat_rows[[length(stat_rows) + 1L]] <- data.frame(
      Statistic = r$coefficient,
      Estimate = ag_fmt(r$estimate),
      `Confidence interval` = sprintf("[%s, %s]", ag_fmt(r$ci_lower), ag_fmt(r$ci_upper)),
      `Interval method` = r$ci_method,
      Engine = sprintf("%s %s", r$engine, r$engine_version),
      Interpretation = if (is.na(r$interpretation)) "not labelled" else sprintf("%s: %s", ag_scheme_label(scheme), r$interpretation),
      Role = if (identical(r$status, "primary")) "Primary" else "Sensitivity",
      check.names = FALSE, stringsAsFactors = FALSE)
    add_row(term = r$coefficient, analysis_id = sprintf("kappa_%s", r$weights),
            effect_type = "other", estimate = r$estimate,
            ci_low = r$ci_lower, ci_high = r$ci_upper,
            # Ruling: the null hypothesis kappa = 0 (no agreement beyond chance)
            # is almost never the clinical question, and printing its P value
            # next to a coefficient invites the "kappa was not significant"
            # misreading this module exists to prevent (Sim and Wright 2005).
            # The test statistic stays in machine/results.json; no P value is
            # placed on a reader-facing kappa row.
            p_value = NA_real_,
            n_unweighted = as.integer(kp$n),
            test_name = r$engine,
            notes = sprintf("coefficient %s; weights %s; interval %s from %s %s; interpretation scheme %s. %s",
                            r$coefficient, r$weights, r$ci_method, r$engine, r$engine_version,
                            ag_scheme_label(scheme), AG_INTERPRETATION_CAVEAT),
            status = r$status)
  }
  stat_rows[[length(stat_rows) + 1L]] <- data.frame(
    Statistic = "Observed agreement",
    Estimate = sprintf("%s%%", ag_fmt_pct(kp$observed_agreement)),
    `Confidence interval` = "NA",
    `Interval method` = "not applicable (a raw proportion, reported alongside the chance-corrected coefficient)",
    Engine = "medstat agreement",
    Interpretation = "not labelled",
    Role = "Descriptive", check.names = FALSE, stringsAsFactors = FALSE)
  stat_rows[[length(stat_rows) + 1L]] <- data.frame(
    Statistic = "Expected agreement by chance",
    Estimate = sprintf("%s%%", ag_fmt_pct(kp$expected_agreement)),
    `Confidence interval` = "NA", `Interval method` = "not applicable",
    Engine = "medstat agreement", Interpretation = "not labelled",
    Role = "Descriptive", check.names = FALSE, stringsAsFactors = FALSE)
  add_row(term = "Observed agreement", analysis_id = "observed_agreement", effect_type = "other",
          estimate = kp$observed_agreement, n_unweighted = as.integer(kp$n),
          test_name = "medstat agreement",
          notes = "raw proportion of concordant pairs; reported with the chance-corrected coefficient because percent agreement alone ignores chance",
          status = "descriptive")

  if (!is.null(kp$binary)) {
    bn <- kp$binary
    comp <- list(
      list("PABAK (prevalence-adjusted bias-adjusted kappa)", bn$pabak, bn$pabak_ci_lower, bn$pabak_ci_upper,
           "sensitivity companion to Cohen's kappa; never a replacement"),
      list("Prevalence index", bn$prevalence_index, bn$prevalence_index_ci[1], bn$prevalence_index_ci[2],
           sprintf("imbalance between the two concordant cells, %s and %s", ll[1], ll[2])),
      list("Bias index", bn$bias_index, bn$bias_index_ci[1], bn$bias_index_ci[2],
           sprintf("difference between how often %s and %s used the two categories", rl[1], rl[2])),
      list(sprintf("Specific agreement, %s", ll[1]), bn$specific_agreement_first, NA_real_, NA_real_,
           sprintf("agreement conditional on at least one rater choosing %s", ll[1])),
      list(sprintf("Specific agreement, %s", ll[2]), bn$specific_agreement_second, NA_real_, NA_real_,
           sprintf("agreement conditional on at least one rater choosing %s", ll[2]))
    )
    promoted <- isTRUE(kp$paradox$triggered)
    for (cmp in comp) {
      is_pabak <- grepl("^PABAK", cmp[[1]])
      eng <- if (is_pabak || grepl("index$", cmp[[1]])) sprintf("epiR::epi.kappa(method=\"fleiss\") %s", bn$engine_version) else "medstat agreement"
      stat_rows[[length(stat_rows) + 1L]] <- data.frame(
        Statistic = cmp[[1]], Estimate = ag_fmt(cmp[[2]]),
        `Confidence interval` = if (is.na(cmp[[3]])) "NA" else sprintf("[%s, %s]", ag_fmt(cmp[[3]]), ag_fmt(cmp[[4]])),
        `Interval method` = if (is.na(cmp[[3]])) "not applicable" else sprintf("epiR Fleiss-method interval, reported separately from the vcd kappa interval"),
        Engine = eng, Interpretation = cmp[[5]],
        Role = if (promoted) "Sensitivity (promoted to the main table by the paradox rule)" else "Sensitivity",
        check.names = FALSE, stringsAsFactors = FALSE)
      add_row(term = cmp[[1]], analysis_id = gsub("[^a-z0-9]+", "_", tolower(cmp[[1]])),
              effect_type = "other", estimate = cmp[[2]], ci_low = cmp[[3]], ci_high = cmp[[4]],
              n_unweighted = as.integer(kp$n), test_name = eng,
              notes = sprintf("%s. %s", cmp[[5]],
                              if (is_pabak) "PABAK = 2 x observed agreement - 1; it is a sensitivity companion and is never reported alone." else "Binary companion statistic for the declared level order."),
              status = "sensitivity")
    }
  }
  stat_df <- do.call(rbind, stat_rows)
  write_table(stat_df, "agreement_statistics",
              sprintf("Agreement between %s and %s for %s in %s", rl[1], rl[2], measurement_label, population_label),
              footnote = paste0("Cohen's kappa and its interval come from vcd::Kappa (approximate large-sample standard error). ",
                                # The companion sentence names rows that exist only under a
                                # two-category table (gate 2026-08-23, Minor 1).
                                if (!is.null(kp$binary))
                                  paste0("PABAK and the prevalence and bias indices come from epiR::epi.kappa with the Fleiss ",
                                         "method, and their intervals are reported separately because the two engines give ",
                                         "materially different intervals for the same point estimate. ") else "",
                                "Confidence intervals are retained without truncation to the parameter range. ",
                                AG_INTERPRETATION_CAVEAT),
              md_drop = "Engine")

  ct <- as.data.frame.matrix(kp$contingency)
  colnames(ct) <- ll
  ct <- cbind(data.frame(Category = ll, check.names = FALSE, stringsAsFactors = FALSE), ct)
  ct$Total <- as.numeric(rowSums(kp$contingency))
  total_row <- as.data.frame(as.list(c(unname(colSums(kp$contingency)), sum(kp$contingency))),
                             stringsAsFactors = FALSE)
  names(total_row) <- c(ll, "Total")
  total_row <- cbind(data.frame(Category = "Total", check.names = FALSE, stringsAsFactors = FALSE), total_row)
  ct <- rbind(ct, total_row)
  rownames(ct) <- NULL
  for (j in seq_along(ct)[-1]) ct[[j]] <- as.integer(ct[[j]])
  write_table(ct, "contingency",
              sprintf("Cross-classification of %s: rows are %s, columns are %s", measurement_label, rl[1], rl[2]),
              footnote = sprintf("Counts of subjects. Rows are %s and columns are %s; this orientation is fixed between computation and display. Concordant cells lie on the diagonal (%d of %d subjects).",
                                 rl[1], rl[2], as.integer(kp$diagonal_total), as.integer(kp$n)))

  mg <- kp$marginals
  mg_df <- data.frame(
    Category = ll,
    `Rater 1, n` = as.integer(mg$rater_1_n),
    `Rater 1, %` = ag_fmt_pct(mg$rater_1_prop),
    `Rater 2, n` = as.integer(mg$rater_2_n),
    `Rater 2, %` = ag_fmt_pct(mg$rater_2_prop),
    check.names = FALSE, stringsAsFactors = FALSE)
  names(mg_df) <- c("Category", sprintf("%s, n", rl[1]), sprintf("%s, %%", rl[1]),
                    sprintf("%s, n", rl[2]), sprintf("%s, %%", rl[2]))
  write_table(mg_df, "rater_marginals",
              sprintf("Category use by %s and by %s", rl[1], rl[2]),
              footnote = "Marginal distributions are shown because a chance-corrected coefficient can be depressed by imbalanced marginals even when raw agreement is high.")

  qc <- ag_qc_kappa(qc, analysis_id, kp, labels, thresholds)

  png1 <- sp("figures", "agreement_heatmap.png"); pdf1 <- sp("figures", "agreement_heatmap.pdf")
  ag_plot_heatmap_matrix(kp$contingency, ll, ll, rl[1], rl[2], png1, pdf1,
                         title = sprintf("Cross-classification of %s", measurement_label),
                         subtitle = sprintf("%d subjects; observed agreement %s%%; %s %s (%s %s to %s)",
                                            as.integer(kp$n), ag_fmt_pct(kp$observed_agreement),
                                            kp$coefficients[[which(vapply(kp$coefficients, function(r) r$status == "primary", logical(1)))[1]]]$coefficient,
                                            ag_fmt(kp$coefficients[[which(vapply(kp$coefficients, function(r) r$status == "primary", logical(1)))[1]]]$estimate),
                                            ci_label,
                                            ag_fmt(kp$coefficients[[which(vapply(kp$coefficients, function(r) r$status == "primary", logical(1)))[1]]]$ci_lower),
                                            ag_fmt(kp$coefficients[[which(vapply(kp$coefficients, function(r) r$status == "primary", logical(1)))[1]]]$ci_upper)))
  artifacts <- c(artifacts, png1, pdf1)
  figure_legends[[length(figure_legends) + 1L]] <- list(
    id = "Figure (agreement heatmap)",
    legend = sprintf(paste0("Cross-classification of %s by %s (rows) and %s (columns) among %d subjects in %s. ",
                            "Each cell shows the number of subjects and that number as a percentage of the row total; ",
                            "shading follows the row percentage. Concordant cells lie on the diagonal and are shown in bold. ",
                            "Categories are displayed in the declared order %s."),
                     measurement_label, rl[1], rl[2], as.integer(kp$n), population_label,
                     paste(ll, collapse = ", ")))
}

# ------------------------------------------------------- FLEISS (>=3 raters) --
if (family == "kappa" && identical(result$kind, "fleiss")) {
  fl <- result$fleiss
  rl <- result$rater_labels; ll <- result$level_labels
  stat_rows <- list(data.frame(
    Statistic = "Fleiss' kappa (overall)",
    Estimate = ag_fmt(fl$estimate),
    `Confidence interval` = sprintf("[%s, %s]", ag_fmt(fl$ci_lower), ag_fmt(fl$ci_upper)),
    `Interval method` = sprintf("%s, %d of %d replicates succeeded (seed %d)",
                                fl$ci_method, fl$bootstrap_success, fl$bootstrap_reps, fl$bootstrap_seed),
    Engine = sprintf("%s %s", fl$engine, fl$engine_version),
    Interpretation = if (is.na(fl$interpretation)) "not labelled" else sprintf("%s: %s", ag_scheme_label(scheme), fl$interpretation),
    Role = "Primary", check.names = FALSE, stringsAsFactors = FALSE))
  add_row(term = "Fleiss' kappa", analysis_id = "fleiss_kappa", effect_type = "other",
          estimate = fl$estimate, ci_low = fl$ci_lower, ci_high = fl$ci_upper, p_value = fl$p_value,
          n_unweighted = as.integer(fl$n_subjects), test_name = fl$engine,
          notes = sprintf("Fleiss chance model across %d raters; %s. Fleiss and Cohen use different chance models and are not interchangeable. %s",
                          fl$n_raters, fl$ci_method, AG_INTERPRETATION_CAVEAT),
          status = "primary")
  if (!is.null(fl$category_results)) {
    for (i in seq_len(nrow(fl$category_results))) {
      cat_lab <- lab(fl$category_results$category[i], fl$category_results$category[i])
      stat_rows[[length(stat_rows) + 1L]] <- data.frame(
        Statistic = sprintf("Fleiss' kappa, %s", cat_lab),
        Estimate = ag_fmt(fl$category_results$kappa[i]),
        `Confidence interval` = "NA",
        `Interval method` = sprintf("not estimated; the package reports a z test only (%s)", ag_fmt_p(fl$category_results$p_value[i])),
        Engine = sprintf("%s %s", fl$engine, fl$engine_version),
        Interpretation = if (identical(scheme, "none")) "not labelled" else sprintf("%s: %s", ag_scheme_label(scheme), ag_interpret(fl$category_results$kappa[i], scheme)),
        Role = "Sensitivity", check.names = FALSE, stringsAsFactors = FALSE)
      add_row(term = sprintf("Fleiss' kappa, %s", cat_lab),
              analysis_id = sprintf("fleiss_kappa_%d", i), effect_type = "other",
              estimate = fl$category_results$kappa[i], p_value = fl$category_results$p_value[i],
              n_unweighted = as.integer(fl$n_subjects), test_name = fl$engine,
              notes = "category-specific Fleiss' kappa; the package supplies a z test rather than an interval",
              status = "sensitivity")
    }
  }
  write_table(do.call(rbind, stat_rows), "agreement_statistics",
              sprintf("Agreement among %d raters for %s in %s", fl$n_raters, measurement_label, population_label),
              footnote = paste0("Fleiss' kappa describes agreement across a fixed number of ratings per subject and uses a different ",
                                "chance model from Cohen's kappa; the two are not interchangeable. Fleiss' kappa and its category-specific ",
                                "values come from irr::kappam.fleiss. The interval is a subject bootstrap (percentile), which resamples ",
                                "subjects rather than rating cells. ", AG_INTERPRETATION_CAVEAT),
              md_drop = "Engine")

  cat_by_rater <- matrix(0, nrow = length(rl), ncol = length(result$levels),
                         dimnames = list(rl, ll))
  for (j in seq_along(rl)) {
    tb <- table(factor(result$ratings_matrix[, j], levels = result$levels))
    cat_by_rater[j, ] <- as.numeric(tb)
  }
  mg_df <- cbind(data.frame(Rater = rl, check.names = FALSE, stringsAsFactors = FALSE),
                 as.data.frame.matrix(cat_by_rater))
  mg_df$Total <- rowSums(cat_by_rater)
  write_table(mg_df, "rater_marginals",
              sprintf("Category use by each of the %d raters", fl$n_raters),
              footnote = "Counts of subjects assigned to each category by each rater.")

  png1 <- sp("figures", "agreement_heatmap.png"); pdf1 <- sp("figures", "agreement_heatmap.pdf")
  ag_plot_heatmap_matrix(cat_by_rater, rl, ll, "Rater", sprintf("Category of %s", measurement_label),
                         png1, pdf1,
                         title = sprintf("Category use by rater for %s", measurement_label),
                         subtitle = sprintf("%d subjects, %d raters; Fleiss' kappa %s (subject-bootstrap %s %s to %s)",
                                            fl$n_subjects, fl$n_raters, ag_fmt(fl$estimate), ci_label,
                                            ag_fmt(fl$ci_lower), ag_fmt(fl$ci_upper)))
  artifacts <- c(artifacts, png1, pdf1)
  figure_legends[[length(figure_legends) + 1L]] <- list(
    id = "Figure (category use by rater)",
    legend = sprintf(paste0("Distribution of %s across the declared categories %s for each of the %d raters, over %d subjects in %s. ",
                            "Each cell shows the number of subjects and that number as a percentage of the rater's own total. ",
                            "The figure shows how the raters used the category set; it does not itself measure agreement."),
                     measurement_label, paste(ll, collapse = ", "), fl$n_raters, fl$n_subjects, population_label))

  if (fl$bootstrap_failures > 0) {
    qc <- ag_qc_add(qc, "AG-06", "warning", analysis_id,
                    sprintf("%d subject-bootstrap replicate(s) failed and were dropped from the percentile interval.", fl$bootstrap_failures),
                    sprintf("%d of %d replicates succeeded", fl$bootstrap_success, fl$bootstrap_reps),
                    "Increase --bootstrap-reps or check for near-degenerate resamples.",
                    "tables/<prefix>_agreement_statistics.csv",
                    note = "The percentile interval rests on the replicates that succeeded, and the number of them is reported with the interval.")
  }
}

# ------------------------------------------------------------------ ICC ------
if (family == "icc") {
  ic <- result$icc
  rl <- result$rater_labels
  band_phrase <- ag_icc_band_phrase(ic$estimate, ic$ci_lower, ic$ci_upper)
  icc_df <- data.frame(
    `ICC form` = ic$notation,
    Model = ic$design$model_description,
    Definition = ic$design$definition_description,
    Unit = ic$design$unit_description,
    Subjects = as.integer(ic$n_subjects),
    Raters = as.integer(ic$n_raters),
    Estimate = ag_fmt(ic$estimate),
    `Confidence interval` = sprintf("[%s, %s]", ag_fmt(ic$ci_lower), ag_fmt(ic$ci_upper)),
    `Interval method` = ic$ci_method,
    Engine = sprintf("%s %s", ic$engine, ic$engine_version),
    `Descriptive band` = band_phrase,
    check.names = FALSE, stringsAsFactors = FALSE)
  write_table(icc_df, "icc",
              sprintf("Reliability of %s across %d raters in %s", measurement_label, ic$n_raters, population_label),
              footnote = paste0("The intraclass correlation coefficient is reported with its Shrout-Fleiss form because ",
                                "model, definition, and unit are part of the estimand; a bare ICC value is not interpretable. ",
                                "Koo and Li bands (below 0.50 poor, 0.50 to 0.75 moderate, 0.75 to 0.90 good, above 0.90 excellent) ",
                                "are descriptive conventions, not thresholds for fitness for clinical use, and no band establishes ",
                                "that the raters can be substituted for one another. The estimating engine and its version are ",
                                "recorded in the machine-readable twin of this table, in the summary of estimates, and in the ",
                                "Methods software statement."),
              md_drop = "Engine")
  add_row(term = ic$notation, analysis_id = sprintf("icc_%s_%s", ic$design$shrout_fleiss_index, ic$design$unit),
          effect_type = "other", estimate = ic$estimate, ci_low = ic$ci_lower, ci_high = ic$ci_upper,
          p_value = ic$p_value, n_unweighted = as.integer(ic$n_subjects),
          test_name = ic$engine,
          notes = sprintf("%s: %s model for %s using %s; %d raters; %s. Koo and Li descriptive band: %s.",
                          ic$notation, ic$design$model_description, ic$design$definition_description,
                          ic$design$unit_description, ic$n_raters, ic$ci_method, band_phrase),
          status = "primary")
  if (!is.null(result$adequacy)) {
    meets <- ic$ci_lower >= result$adequacy
    add_row(term = sprintf("%s versus the prespecified adequacy threshold", ic$notation),
            analysis_id = "icc_adequacy", effect_type = "other",
            estimate = ic$estimate, ci_low = ic$ci_lower, ci_high = ic$ci_upper,
            n_unweighted = as.integer(ic$n_subjects), test_name = ic$engine,
            notes = sprintf("prespecified adequacy threshold %s; the lower confidence bound %s it",
                            ag_fmt(result$adequacy), if (meets) "reaches or exceeds" else "falls below"),
            status = "sensitivity")
  }
  qc <- ag_qc_packages(qc, analysis_id, packages, fallback_note)
}

# ------------------------------------------------------- BLAND-ALTMAN --------
if (family == "bland-altman") {
  ba <- result$ba
  ml <- result$method_labels
  u <- result$units
  u_sfx <- if (nzchar(u)) sprintf(" (%s)", u) else ""
  ba_df <- data.frame(
    Statistic = c("Mean difference (bias)", "SD of the differences",
                  "Lower 95% limit of agreement", "Upper 95% limit of agreement"),
    Estimate = c(ag_fmt(ba$bias), ag_fmt(ba$sd_difference), ag_fmt(ba$loa_lower), ag_fmt(ba$loa_upper)),
    `Confidence interval` = c(sprintf("[%s, %s]", ag_fmt(ba$bias_ci_lower), ag_fmt(ba$bias_ci_upper)),
                              "NA",
                              sprintf("[%s, %s]", ag_fmt(ba$loa_lower_ci_lower), ag_fmt(ba$loa_lower_ci_upper)),
                              sprintf("[%s, %s]", ag_fmt(ba$loa_upper_ci_lower), ag_fmt(ba$loa_upper_ci_upper))),
    Units = rep(if (nzchar(u)) u else "not declared", 4),
    check.names = FALSE, stringsAsFactors = FALSE)
  if (isTRUE(ba$clinical_limits_supplied)) {
    ba_df <- rbind(ba_df, data.frame(
      Statistic = "Prespecified acceptable difference interval",
      Estimate = sprintf("%s to %s", ag_fmt(ba$clinical_lower), ag_fmt(ba$clinical_upper)),
      `Confidence interval` = "NA",
      Units = if (nzchar(u)) u else "not declared",
      check.names = FALSE, stringsAsFactors = FALSE))
  }
  write_table(ba_df, "bland_altman",
              sprintf("Difference between %s and %s in %s", ml[2], ml[1], population_label),
              footnote = sprintf(paste0("Differences are defined as %s. Limits of agreement are the mean difference plus or minus ",
                                        "1.96 standard deviations of the differences; the mean difference and each limit are reported with ",
                                        "their normal-theory %s. Correlation between the two measurements is deliberately not reported: ",
                                        "it measures association, not agreement. %s"),
                                 ba$direction_text, ci_label,
                                 if (isTRUE(ba$clinical_limits_supplied)) "" else
                                   "No clinical acceptability limits were prespecified, so this table is descriptive only."))
  add_row(term = sprintf("Mean difference, %s", ba$direction_text), analysis_id = "bland_altman_bias",
          effect_type = "mean_diff", estimate = ba$bias, ci_low = ba$bias_ci_lower, ci_high = ba$bias_ci_upper,
          n_unweighted = as.integer(ba$n), test_name = "medstat agreement (Bland-Altman normal theory)",
          notes = sprintf("difference direction %s%s; SD of the differences %s; normal-theory interval (Bland and Altman 1986, 1999)",
                          ba$direction_text, u_sfx, ag_fmt(ba$sd_difference)),
          status = "primary")
  add_row(term = "Lower 95% limit of agreement", analysis_id = "bland_altman_loa_lower",
          effect_type = "other", estimate = ba$loa_lower,
          ci_low = ba$loa_lower_ci_lower, ci_high = ba$loa_lower_ci_upper,
          n_unweighted = as.integer(ba$n), test_name = "medstat agreement (Bland-Altman normal theory)",
          notes = sprintf("bias - 1.96 x SD of the differences, direction %s%s; the estimate is the limit and the interval is the limit's own uncertainty",
                          ba$direction_text, u_sfx),
          status = "primary")
  add_row(term = "Upper 95% limit of agreement", analysis_id = "bland_altman_loa_upper",
          effect_type = "other", estimate = ba$loa_upper,
          ci_low = ba$loa_upper_ci_lower, ci_high = ba$loa_upper_ci_upper,
          n_unweighted = as.integer(ba$n), test_name = "medstat agreement (Bland-Altman normal theory)",
          notes = sprintf("bias + 1.96 x SD of the differences, direction %s%s; the estimate is the limit and the interval is the limit's own uncertainty",
                          ba$direction_text, u_sfx),
          status = "primary")

  pr <- ba$pairs
  pairs_df <- data.frame(
    Subject = as.character(pr$subject_id),
    A = pr$method_a, B = pr$method_b,
    `Pair mean` = pr$pair_mean, Difference = pr$difference,
    `Externally studentized difference` = round(pr$studentized_difference, 3),
    check.names = FALSE, stringsAsFactors = FALSE)
  names(pairs_df)[2:3] <- ml
  write_table(pairs_df, "bland_altman_pairs",
              sprintf("Individual paired measurements of %s", measurement_label),
              footnote = sprintf("One independent pair per subject. Differences are %s. The externally studentized difference is an exploratory influence diagnostic and does not define agreement.",
                                 ba$direction_text))

  qc <- ag_qc_ba(qc, analysis_id, ba, thresholds, u)
  png1 <- sp("figures", "bland_altman.png"); pdf1 <- sp("figures", "bland_altman.pdf")
  ag_plot_bland_altman(ba, ml, u, png1, pdf1,
                       title = sprintf("Bland-Altman plot: %s versus %s", ml[2], ml[1]),
                       subtitle = sprintf("%d subjects in %s; mean difference %s %s (%s %s to %s); 95%% limits of agreement %s to %s %s",
                                          as.integer(ba$n), population_label, ag_fmt(ba$bias),
                                          if (nzchar(u)) u else "units", ci_label,
                                          ag_fmt(ba$bias_ci_lower), ag_fmt(ba$bias_ci_upper),
                                          ag_fmt(ba$loa_lower), ag_fmt(ba$loa_upper),
                                          if (nzchar(u)) u else "units"))
  artifacts <- c(artifacts, png1, pdf1)
  figure_legends[[length(figure_legends) + 1L]] <- list(
    id = "Figure (Bland-Altman plot)",
    legend = sprintf(paste0("Bland-Altman plot of the difference between %s and %s against the mean of the two, for %d subjects in %s. ",
                            "Differences are %s%s. The solid line is the mean difference (%s), the dashed lines are the 95%% limits of ",
                            "agreement (%s and %s), and the dotted line marks zero difference%s. Shaded bands are the %s for the mean ",
                            "difference and for each limit. %s"),
                     ml[2], ml[1], as.integer(ba$n), population_label, ba$direction_text, u_sfx,
                     ag_fmt(ba$bias), ag_fmt(ba$loa_lower), ag_fmt(ba$loa_upper),
                     if (isTRUE(ba$clinical_limits_supplied))
                       sprintf("; the long-dashed lines are the prespecified acceptable difference interval (%s to %s%s)",
                               ag_fmt(ba$clinical_lower), ag_fmt(ba$clinical_upper), u_sfx) else "",
                     ci_label,
                     if (isTRUE(ba$clinical_limits_supplied))
                       "The comparison with the prespecified interval is specific to the declared population and measurement design." else
                       "No clinical acceptability limits were prespecified, so the plot is descriptive only."))
}

# ------------------------------------------------------------------ QBA ------
if (family == "qba") {
  QL <- result$labels
  n_total <- sum(result$cells)
  n_cases <- result$cells[["a"]] + result$cells[["c"]]
  meas_is_rr <- identical(result$measure, "rr")
  obs_primary <- if (meas_is_rr) result$observed_rr else result$observed_or
  diff_word <- if (isTRUE(result$differential)) "differential" else "nondifferential"

  scen_rows <- list()
  for (s in result$scenarios) {
    ok <- identical(s$status, "ok")
    scen_rows[[length(scen_rows) + 1L]] <- data.frame(
      Scenario = s$scenario,
      Assumption = diff_word,
      `Sensitivity, exposed` = ag_fmt(s$se_exposed, 3),
      `Sensitivity, unexposed` = ag_fmt(s$se_unexposed, 3),
      `Specificity, exposed` = ag_fmt(s$sp_exposed, 3),
      `Specificity, unexposed` = ag_fmt(s$sp_unexposed, 3),
      `Bias-adjusted risk ratio` = if (ok) ag_fmt(s$adjusted_rr) else "withheld",
      `Bias-adjusted odds ratio` = if (ok) ag_fmt(s$adjusted_or) else "withheld",
      Status = if (ok) "Sensitivity scenario" else sprintf("Withheld: %s", s$reason),
      check.names = FALSE, stringsAsFactors = FALSE)
    if (ok) {
      add_row(term = sprintf("Bias-adjusted risk ratio (%s)", s$scenario),
              analysis_id = sprintf("qba_adjusted_rr_%d", length(scen_rows)), effect_type = "RR",
              estimate = s$adjusted_rr, n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
              test_name = sprintf("%s %s", s$engine, s$engine_version),
              notes = sprintf("%s outcome misclassification, %s; deterministic scenario, no interval; corrected cells %s. Conditional on the stated assumptions, not a true effect.",
                              diff_word, s$scenario,
                              paste(ag_fmt(s$corrected_cells, 1), collapse = "/")),
              status = "sensitivity")
      add_row(term = sprintf("Bias-adjusted odds ratio (%s)", s$scenario),
              analysis_id = sprintf("qba_adjusted_or_%d", length(scen_rows)), effect_type = "OR",
              estimate = s$adjusted_or, n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
              test_name = sprintf("%s %s", s$engine, s$engine_version),
              notes = sprintf("%s outcome misclassification, %s; deterministic scenario, no interval. Conditional on the stated assumptions, not a true effect.",
                              diff_word, s$scenario),
              status = "sensitivity")
    } else {
      add_row(term = sprintf("Bias-adjusted risk ratio (%s)", s$scenario),
              analysis_id = sprintf("qba_adjusted_rr_%d", length(scen_rows)), effect_type = "RR",
              estimate = NA_real_, n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
              test_name = "episensr::misclass",
              notes = sprintf("withheld: %s", s$reason), status = "withheld", validate = FALSE)
    }
  }
  obs_row <- data.frame(
    Scenario = "Observed (no bias adjustment)", Assumption = "none",
    `Sensitivity, exposed` = "NA", `Sensitivity, unexposed` = "NA",
    `Specificity, exposed` = "NA", `Specificity, unexposed` = "NA",
    `Bias-adjusted risk ratio` = ag_fmt(result$observed_rr),
    `Bias-adjusted odds ratio` = ag_fmt(result$observed_or),
    Status = "Observed estimate", check.names = FALSE, stringsAsFactors = FALSE)
  write_table(rbind(obs_row, do.call(rbind, scen_rows)), "qba_scenarios",
              sprintf("Outcome-misclassification bias analysis for %s and %s in %s",
                      QL$exposure, QL$outcome, population_label),
              footnote = paste0("Each row is a sensitivity analysis conditional on the stated sensitivity and specificity of ",
                                "outcome classification; none of these values is an estimate known to be the true effect. ",
                                "Parameters are given in the fixed order sensitivity among the exposed, sensitivity among the ",
                                "unexposed, specificity among the exposed, specificity among the unexposed. No continuity ",
                                "correction is applied: a scenario producing a non-positive corrected cell is withheld rather ",
                                "than rescued by adding 0.5."))
  s1 <- if (length(result$scenarios)) result$scenarios[[1]] else NULL
  add_row(term = "Observed risk ratio", analysis_id = "qba_observed_rr", effect_type = "RR",
          estimate = result$observed_rr,
          ci_low = if (!is.null(s1) && !is.null(s1$observed_rr_ci)) s1$observed_rr_ci[1] else NA_real_,
          ci_high = if (!is.null(s1) && !is.null(s1$observed_rr_ci)) s1$observed_rr_ci[2] else NA_real_,
          n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
          test_name = "medstat agreement (crude 2x2)",
          notes = "crude risk ratio from the observed 2x2 table, before any bias adjustment",
          status = "primary")
  add_row(term = "Observed odds ratio", analysis_id = "qba_observed_or", effect_type = "OR",
          estimate = result$observed_or,
          ci_low = if (!is.null(s1) && !is.null(s1$observed_or_ci)) s1$observed_or_ci[1] else NA_real_,
          ci_high = if (!is.null(s1) && !is.null(s1$observed_or_ci)) s1$observed_or_ci[2] else NA_real_,
          n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
          test_name = "medstat agreement (crude 2x2)",
          notes = "crude odds ratio from the observed 2x2 table, before any bias adjustment",
          status = "primary")

  if (!is.null(result$prob)) {
    pb <- result$prob
    sim_df <- data.frame(
      Quantity = c("Sensitivity of outcome classification", "Specificity of outcome classification",
                   "Bias-adjusted risk ratio (systematic error only)", "Bias-adjusted risk ratio (systematic and random error)",
                   "Bias-adjusted odds ratio (systematic error only)", "Bias-adjusted odds ratio (systematic and random error)"),
      Median = c(ag_fmt(pb$se_draw_summary[["median"]], 3), ag_fmt(pb$sp_draw_summary[["median"]], 3),
                 ag_fmt(pb$systematic_rr), ag_fmt(pb$total_rr), ag_fmt(pb$systematic_or), ag_fmt(pb$total_or)),
      `Simulation interval` = c(
        sprintf("[%s, %s]", ag_fmt(pb$se_draw_summary[["lower"]], 3), ag_fmt(pb$se_draw_summary[["upper"]], 3)),
        sprintf("[%s, %s]", ag_fmt(pb$sp_draw_summary[["lower"]], 3), ag_fmt(pb$sp_draw_summary[["upper"]], 3)),
        sprintf("[%s, %s]", ag_fmt(pb$systematic_rr_ci[1]), ag_fmt(pb$systematic_rr_ci[2])),
        sprintf("[%s, %s]", ag_fmt(pb$total_rr_ci[1]), ag_fmt(pb$total_rr_ci[2])),
        sprintf("[%s, %s]", ag_fmt(pb$systematic_or_ci[1]), ag_fmt(pb$systematic_or_ci[2])),
        sprintf("[%s, %s]", ag_fmt(pb$total_or_ci[1]), ag_fmt(pb$total_or_ci[2]))),
      check.names = FALSE, stringsAsFactors = FALSE)
    write_table(sim_df, "qba_simulation_summary",
                sprintf("Probabilistic outcome-misclassification bias analysis for %s and %s", QL$exposure, QL$outcome),
                footnote = sprintf(paste0("%s simulations (seed %d); %d draws were retained and %d were discarded because a corrected cell ",
                                          "was non-positive. Sensitivity was drawn from Beta(%s, %s) and specificity from Beta(%s, %s)%s, ",
                                          "priors derived from the validation counts with a uniform prior. Intervals are %s ",
                                          "simulation intervals, which are neither sampling confidence intervals nor plausible ranges: ",
                                          "they summarise the assumed distributions plus, for the total-error rows, random error."),
                                   formatC(pb$reps_requested, format = "d", big.mark = ","), pb$seed,
                                   pb$valid_draws, pb$discarded_draws,
                                   ag_fmt(pb$seca_parms[1], 0), ag_fmt(pb$seca_parms[2], 0),
                                   ag_fmt(pb$spca_parms[1], 0), ag_fmt(pb$spca_parms[2], 0),
                                   # Defect E2: the unexposed-stratum priors and the
                                   # between-stratum dependence are disclosed too.
                                   if (isTRUE(pb$differential)) {
                                     sprintf(" among the exposed, and from Beta(%s, %s) and Beta(%s, %s) among the unexposed (%s)",
                                             ag_fmt(pb$seexp_parms[1], 0), ag_fmt(pb$seexp_parms[2], 0),
                                             ag_fmt(pb$spexp_parms[1], 0), ag_fmt(pb$spexp_parms[2], 0),
                                             if (pb$corr_se == 0 && pb$corr_sp == 0) "independent Se/Sp draws between exposure strata"
                                             else sprintf("between-stratum correlation %s for Se and %s for Sp", format(pb$corr_se), format(pb$corr_sp)))
                                   } else " (independent priors, one common draw for both exposure strata)",
                                   conf_pct))
    add_row(term = "Bias-adjusted risk ratio (probabilistic, total error)",
            analysis_id = "qba_probabilistic_rr", effect_type = "RR",
            estimate = pb$total_rr, ci_low = pb$total_rr_ci[1], ci_high = pb$total_rr_ci[2],
            n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
            test_name = sprintf("%s %s", pb$engine, pb$engine_version),
            notes = sprintf("%s outcome misclassification; %s simulations, seed %d, %d retained draws; %s, not a sampling confidence interval. Conditional on the stated distributions, not a true effect.",
                            diff_word, formatC(pb$reps_requested, format = "d", big.mark = ","), pb$seed,
                            pb$valid_draws, pb$interval_label),
            status = "sensitivity")
    add_row(term = "Bias-adjusted odds ratio (probabilistic, total error)",
            analysis_id = "qba_probabilistic_or", effect_type = "OR",
            estimate = pb$total_or, ci_low = pb$total_or_ci[1], ci_high = pb$total_or_ci[2],
            n_unweighted = as.integer(n_total), n_events = as.integer(n_cases),
            test_name = sprintf("%s %s", pb$engine, pb$engine_version),
            notes = sprintf("%s outcome misclassification; %s, not a sampling confidence interval. Conditional on the stated distributions, not a true effect.",
                            diff_word, pb$interval_label),
            status = "sensitivity")
  }

  qc <- ag_qc_qba(qc, analysis_id, result$scenarios, result$prob, thresholds, gv("reference-note"))
  blocked <- any(qc$code == "AG-15" & qc$severity == "error")
  png1 <- sp("figures", "qba_sensitivity.png"); pdf1 <- sp("figures", "qba_sensitivity.pdf")
  # When every scenario is withheld there is nothing to plot; the figure is then
  # not produced at all rather than emitted empty (the artifact contract lists
  # only artifacts relevant to what was actually estimated).
  fig <- ag_plot_qba(result$scenarios, if (blocked) NULL else result$prob, obs_primary, result$measure_label,
              png1, pdf1,
              title = sprintf("Outcome-misclassification bias analysis: %s and %s", QL$exposure, QL$outcome),
              subtitle = sprintf("Observed %s %s; %s assumptions; %d subjects, %d with an observed %s",
                                 tolower(result$measure_label), ag_fmt(obs_primary), diff_word,
                                 as.integer(n_total), as.integer(n_cases), tolower(QL$case)),
              ci_level = conf_level)
  if (!is.null(fig)) {
  artifacts <- c(artifacts, png1, pdf1)
  figure_legends[[length(figure_legends) + 1L]] <- list(
    id = "Figure (bias-analysis sensitivity)",
    legend = sprintf(paste0("Bias-adjusted %s for %s and %s under %s outcome-misclassification assumptions, in %s. ",
                            "Circles are deterministic scenarios and carry no interval, because a single assumed pair of ",
                            "sensitivity and specificity values contains no uncertainty to summarise. %s",
                            "The solid vertical line is the observed %s (%s) and the dotted line marks no association. ",
                            "Every point is conditional on its stated assumptions and none is an estimate known to be the true effect."),
                     tolower(result$measure_label), QL$exposure, QL$outcome, diff_word, population_label,
                     if (!is.null(result$prob) && !blocked)
                       sprintf("The diamond is the median of %s simulation draws with its %s. ",
                               formatC(result$prob$reps_requested, format = "d", big.mark = ","),
                               result$prob$interval_label) else "",
                     tolower(result$measure_label), ag_fmt(obs_primary)))
  }
}

# ================================================== prose: estimand and flow ==
# The closing sentence names artifacts, so it is assembled per family rather
# than shared: an ICC or Bland-Altman run emits neither rater marginals nor
# paradox companions, and naming them there sends the reader looking for a
# table that does not exist (gate 2026-08-23, Minor 1).
scope_common <- paste0(
  "Agreement describes whether two or more measurements coincide under the design stated above. ",
  "It does not establish that either measurement is correct, and it is not a measure of how well a ",
  "test detects a condition; that question needs a defensible reference standard and belongs to a ",
  "diagnostic-accuracy analysis."
)
scope_categorical_tail <- function(has_companions) {
  paste0(
    " Chance-corrected coefficients can also be depressed by imbalanced category use even when raw ",
    "agreement is high, which is why the rater marginals are reported alongside every coefficient",
    if (isTRUE(has_companions))
      ", together with the prevalence-adjusted bias-adjusted companions and the prevalence and bias indices."
    else ".")
}

if (family == "kappa") {
  if (identical(result$kind, "cohen")) {
    kp <- result$kappa
    rl <- result$rater_labels; ll <- result$level_labels
    estimand_sentence <- sprintf(
      paste0("chance-corrected agreement between %s and %s on %s, in %s, with the %s categories %s, ",
             "using the Cohen chance model for two raters and a %s confidence interval at the %s level."),
      rl[1], rl[2], measurement_label, population_label, kp$scale, paste(ll, collapse = ", "),
      if (identical(ci_method, "bootstrap")) "subject-bootstrap percentile" else "normal-approximation analytic",
      conf_pct)
    flow_sentence <- sprintf(
      paste0("%d subjects contributed a complete pair of ratings and all %d were analysed; no rating was ",
             "missing, because this module fails rather than silently dropping an incomplete subject. ",
             "The two sources agreed on %d of %d subjects (%s%%)."),
      as.integer(kp$n), as.integer(kp$n), as.integer(kp$n_agree), as.integer(kp$n), ag_fmt_pct(kp$observed_agreement))
    unw <- Filter(function(r) identical(r$weights, "none"), kp$coefficients)[[1]]
    result_paragraphs <- c(result_paragraphs, fill("agreement.results.cohen_kappa", list(
      rater_1 = rl[1], rater_2 = rl[2],
      observed_agreement = 100 * kp$observed_agreement,
      agreement_count = kp$n_agree, n = kp$n,
      kappa = unw$estimate, ci_label = ci_label,
      ci_lower = unw$ci_lower, ci_upper = unw$ci_upper,
      interpretation_scheme = ag_scheme_label(scheme),
      interpretation = if (is.na(unw$interpretation)) "no label requested" else unw$interpretation),
      sources = list(
        kappa = ms_src("kappa_none", unw$coefficient, field = "estimate",
                       table = sprintf("tables/%s_effects.csv", prefix)),
        ci_lower = ms_src("kappa_none", unw$coefficient, field = "ci_low",
                          table = sprintf("tables/%s_effects.csv", prefix)),
        ci_upper = ms_src("kappa_none", unw$coefficient, field = "ci_high",
                          table = sprintf("tables/%s_effects.csv", prefix)))))
    lin <- Filter(function(r) identical(r$weights, "linear"), kp$coefficients)
    quad <- Filter(function(r) identical(r$weights, "quadratic"), kp$coefficients)
    if (length(lin) && length(quad)) {
      result_paragraphs <- c(result_paragraphs, fill("agreement.results.weighted_kappa", list(
        level_order = paste(ll, collapse = ", "), ci_label = ci_label, ci_label2 = ci_label,
        linear_kappa = lin[[1]]$estimate, linear_lower = lin[[1]]$ci_lower, linear_upper = lin[[1]]$ci_upper,
        quadratic_kappa = quad[[1]]$estimate, quadratic_lower = quad[[1]]$ci_lower,
        quadratic_upper = quad[[1]]$ci_upper)))
    } else if (length(lin)) {
      result_paragraphs <- c(result_paragraphs, sprintf(
        "With categories ordered as %s, linear weighted kappa was %s (%s %s to %s). Quadratic weighting was not requested; because it can be materially larger, the weighting convention is named here rather than left implicit.",
        paste(ll, collapse = ", "), ag_fmt(lin[[1]]$estimate), ci_label,
        ag_fmt(lin[[1]]$ci_lower), ag_fmt(lin[[1]]$ci_upper)))
    }
    if (!is.null(kp$binary) && isTRUE(kp$paradox$triggered)) {
      result_paragraphs <- c(result_paragraphs, fill("agreement.results.kappa_paradox", list(
        observed_agreement = 100 * kp$observed_agreement, kappa = unw$estimate,
        prevalence_index = kp$binary$prevalence_index, bias_index = kp$binary$bias_index,
        pabak = kp$binary$pabak)))
    } else if (!is.null(kp$binary)) {
      result_paragraphs <- c(result_paragraphs, sprintf(
        paste0("No prespecified medstat kappa-paradox threshold fired (prevalence index %s; bias index %s). ",
               "PABAK was %s and is reported in the sensitivity block as a companion to Cohen's kappa, never as a replacement for it."),
        ag_fmt(kp$binary$prevalence_index), ag_fmt(kp$binary$bias_index), ag_fmt(kp$binary$pabak)))
      result_paragraphs <- c(result_paragraphs, sprintf(
        "Specific agreement was %s%% for %s and %s%% for %s.",
        ag_fmt_pct(kp$binary$specific_agreement_first), ll[1],
        ag_fmt_pct(kp$binary$specific_agreement_second), ll[2]))
    }
    result_paragraphs <- c(result_paragraphs, AG_INTERPRETATION_CAVEAT)
    methods_analysis <- sprintf(
      paste0("Cross-classification of %s by %s and %s was tabulated in the declared category order %s, and ",
             "observed and chance-expected agreement were computed from that table. Cohen's %skappa and its ",
             "approximate large-sample standard error came from vcd::Kappa, and the %s confidence interval is ",
             "the point estimate plus or minus the corresponding normal quantile times that standard error, ",
             "retained without truncation to the parameter range. %sInterpretation labels follow %s. ",
             "Percent agreement is reported alongside, never instead of, the chance-corrected coefficient."),
      measurement_label, rl[1], rl[2], paste(ll, collapse = ", "),
      if (kp$scale == "ordinal") "unweighted, linear weighted, and quadratic weighted " else "unweighted ",
      conf_pct,
      if (!is.null(kp$binary)) paste0("For the two-category table, PABAK and the prevalence and bias indices came ",
                                      "from epiR::epi.kappa with the Fleiss method; their intervals are reported separately ",
                                      "from the vcd interval because the two engines differ materially on the same point ",
                                      "estimate, so the engine and interval method are part of the estimand. ") else "",
      ag_scheme_label(scheme))
  } else {
    fl <- result$fleiss
    rl <- result$rater_labels; ll <- result$level_labels
    estimand_sentence <- sprintf(
      paste0("chance-corrected agreement among %d raters (%s) on %s, in %s, with the categories %s, using the ",
             "Fleiss chance model for a fixed number of ratings per subject."),
      fl$n_raters, paste(rl, collapse = ", "), measurement_label, population_label, paste(ll, collapse = ", "))
    flow_sentence <- sprintf(
      paste0("%d subjects each received exactly %d ratings and all were analysed; a subject with a missing rating ",
             "would have stopped the run rather than been dropped."),
      fl$n_subjects, fl$n_raters)
    result_paragraphs <- c(result_paragraphs, fill("agreement.results.fleiss_kappa", list(
      rater_count = fl$n_raters, subject_count = fl$n_subjects, kappa = fl$estimate,
      ci_label = ci_label, ci_lower = fl$ci_lower, ci_upper = fl$ci_upper,
      bootstrap_reps = fl$bootstrap_success)))
    result_paragraphs <- c(result_paragraphs, AG_INTERPRETATION_CAVEAT)
    methods_analysis <- sprintf(
      paste0("Fleiss' kappa was computed with irr::kappam.fleiss on the complete %d by %d subject-by-rater matrix. ",
             "Its %s confidence interval is a percentile interval from %d bootstrap resamples of SUBJECTS (seed %d), ",
             "not of rating cells, so the resampling unit matches the sampling unit. Fleiss' kappa is not a multi-rater ",
             "Cohen's kappa: the two use different chance models and are not interchangeable. Interpretation labels follow %s."),
      fl$n_subjects, fl$n_raters, conf_pct, fl$bootstrap_reps, fl$bootstrap_seed, ag_scheme_label(scheme))
  }
  scope_sentence <- paste0(scope_common, scope_categorical_tail(
    identical(result$kind, "cohen") && !is.null(result$kappa$binary)))
}

if (family == "icc") {
  ic <- result$icc
  estimand_sentence <- sprintf(
    paste0("the reliability of %s measured by %d raters (%s) in %s, as %s -- a %s model for %s using %s, with ",
           "the rater population declared %s and the same raters rating every subject declared %s."),
    measurement_label, ic$n_raters, paste(result$rater_labels, collapse = ", "), population_label,
    ic$notation, ic$design$model_description, ic$design$definition_description,
    ic$design$unit_description, ic$design$rater_population,
    if (isTRUE(ic$design$same_raters)) "true" else "false")
  flow_sentence <- sprintf(
    paste0("%d subjects each had a complete set of %d ratings and all were analysed; an incomplete or unbalanced ",
           "matrix would have stopped the run rather than been reduced by listwise deletion."),
    ic$n_subjects, ic$n_raters)
  result_paragraphs <- c(result_paragraphs, fill("agreement.results.icc", list(
    icc_form = ic$notation, model_description = ic$design$model_description,
    definition = ic$design$definition_description, unit_description = ic$design$unit_description,
    ci_label = ci_label, icc = ic$estimate, ci_lower = ic$ci_lower, ci_upper = ic$ci_upper,
    subject_count = ic$n_subjects, rater_count = ic$n_raters)))
  result_paragraphs <- c(result_paragraphs, sprintf(
    paste0("On the Koo and Li descriptive bands the estimate falls %s. These bands are descriptive conventions ",
           "rather than thresholds for fitness for clinical use, and no band establishes that one rater can be ",
           "substituted for another."),
    ag_icc_band_phrase(ic$estimate, ic$ci_lower, ic$ci_upper)))
  if (!is.null(result$adequacy)) {
    result_paragraphs <- c(result_paragraphs, sprintf(
      "Against the prespecified adequacy threshold of %s, the lower confidence bound (%s) %s it.",
      ag_fmt(result$adequacy), ag_fmt(ic$ci_lower),
      if (ic$ci_lower >= result$adequacy) "reaches or exceeds" else "falls below"))
  }
  methods_analysis <- sprintf(
    paste0("The intraclass correlation coefficient was specified before computation from the sampling design and the ",
           "intended use, not chosen from the observed values: %s, a %s model for %s using %s. It was estimated with ",
           "%s and is reported with its %s confidence interval (%s). Because model, definition, and unit are part of the estimand, the ",
           "coefficient is never reported as a bare number, and single-rater and average-rater forms are treated as ",
           "different quantities.%s"),
    ic$notation, ic$design$model_description, ic$design$definition_description, ic$design$unit_description,
    sprintf("%s %s", ic$engine, ic$engine_version), conf_pct, ic$ci_method,
    if (isTRUE(ic$fallback_used)) sprintf(" %s", fallback_note) else "")
  scope_sentence <- paste0(scope_common,
    " A reliability coefficient describes how well the measurement separates subjects in this population; ",
    "it is population-dependent and does not transfer unchanged to a population with a different spread of true values.")
}

if (family == "bland-altman") {
  ba <- result$ba; ml <- result$method_labels
  u <- result$units; u_txt <- if (nzchar(u)) u else "measurement units"
  estimand_sentence <- sprintf(
    paste0("the difference between %s and %s on %s in %s, defined as %s, from exactly one independent pair per ",
           "subject; repeated measurements, clusters, and comparisons of more than two methods are refused in this version."),
    ml[1], ml[2], measurement_label, population_label, ba$direction_text)
  flow_sentence <- sprintf(
    "%d subjects contributed one independent pair each and all %d were analysed; a repeated subject identifier would have stopped the run.",
    as.integer(ba$n), as.integer(ba$n))
  if (isTRUE(ba$clinical_limits_supplied)) {
    compat <- if (isTRUE(ba$compatible)) {
      "compatible with the prespecified limits"
    } else {
      "not compatible with the prespecified limits, because the estimated limits or their uncertainty extend beyond that interval"
    }
    result_paragraphs <- c(result_paragraphs, fill("agreement.results.bland_altman_limits", list(
      difference_direction = ba$direction_text, units = u_txt, units2 = u_txt,
      compatibility_statement = compat,
      loa_lower = ba$loa_lower, loa_upper = ba$loa_upper,
      clinical_lower = ba$clinical_lower, clinical_upper = ba$clinical_upper)))
    result_paragraphs <- c(result_paragraphs, sprintf(
      "The mean difference was %s %s (%s %s to %s), and each limit of agreement is reported with its own %s.",
      ag_fmt(ba$bias), u_txt, ci_label, ag_fmt(ba$bias_ci_lower), ag_fmt(ba$bias_ci_upper), ci_label))
  } else {
    result_paragraphs <- c(result_paragraphs, fill("agreement.results.bland_altman_nolimits", list(
      difference_direction = ba$direction_text, units = u_txt, units2 = u_txt, ci_label = ci_label,
      bias = ba$bias, bias_lower = ba$bias_ci_lower, bias_upper = ba$bias_ci_upper,
      loa_lower = ba$loa_lower, loa_upper = ba$loa_upper)))
  }
  result_paragraphs <- c(result_paragraphs, paste0(
    "Correlation between the two measurements is deliberately not reported, and a non-significant paired test would ",
    "not be evidence of agreement: both answer questions about association, not about how far apart two measurements ",
    "of the same subject can be."))
  methods_analysis <- sprintf(
    paste0("For each subject the difference (%s) and the mean of the two measurements were computed. The mean difference ",
           "is the bias and the 95%% limits of agreement are the bias plus or minus 1.96 standard deviations of the ",
           "differences (Bland and Altman 1986, 1999). The bias and each limit are reported with a normal-theory %s ",
           "confidence interval: ",
           "the bias interval uses the standard error of the mean difference, and each limit uses the standard error ",
           "sqrt(1/n + 1.96^2 / (2 (n - 1))) times the standard deviation of the differences.%s Difference-versus-mean ",
           "trend, heteroscedasticity, influence, and normality were examined as exploratory diagnostics only; no ",
           "transformation and no proportional-bias adjustment was applied, because either would change the estimand."),
    ba$direction_text, conf_pct,
    if (isTRUE(ba$clinical_limits_supplied))
      sprintf(" The acceptable difference interval of %s to %s %s was prespecified before the comparison, and the estimated limits with their uncertainty were compared against it.",
              ag_fmt(ba$clinical_lower), ag_fmt(ba$clinical_upper), u_txt)
    else " No clinical acceptability limits were prespecified, so the analysis is descriptive.")
  scope_sentence <- paste0(scope_common,
    if (isTRUE(ba$clinical_limits_supplied))
      " The comparison against the prespecified acceptable interval is specific to the declared population, measurement range, and difference direction, and does not transfer to another setting."
    else
      " Without prespecified clinical acceptability limits there is no benchmark against which the limits of agreement can be judged, so this analysis reports how far apart the two measurements were and stops there.")
}

if (family == "qba") {
  QL <- result$labels
  diff_word <- if (isTRUE(result$differential)) "differential" else "nondifferential"
  meas_is_rr <- identical(result$measure, "rr")
  obs_primary <- if (meas_is_rr) result$observed_rr else result$observed_or
  n_total <- sum(result$cells); n_cases <- result$cells[["a"]] + result$cells[["c"]]
  estimand_sentence <- sprintf(
    paste0("the crude association between %s (%s versus %s) and %s (%s versus %s) in %s, and how that association ",
           "would change under stated assumptions about the sensitivity and specificity with which the outcome was ",
           "classified; exposure misclassification, adjusted regression, survival outcomes, and non-binary outcomes are ",
           "outside this analysis."),
    QL$exposure, QL$exposed, QL$unexposed, QL$outcome, QL$case, QL$noncase, population_label)
  flow_sentence <- sprintf(
    "%d subjects contributed to the crude 2x2 table, of whom %d had an observed %s: %d of %d in the %s group and %d of %d in the %s group.",
    as.integer(n_total), as.integer(n_cases), tolower(QL$case),
    as.integer(result$cells[["a"]]), as.integer(result$cells[["a"]] + result$cells[["b"]]), QL$exposed,
    as.integer(result$cells[["c"]]), as.integer(result$cells[["c"]] + result$cells[["d"]]), QL$unexposed)

  ok_scen <- Filter(function(s) identical(s$status, "ok"), result$scenarios)
  blocked <- any(qc$code == "AG-15" & qc$severity == "error")
  if (!is.null(result$prob) && !blocked) {
    pb <- result$prob
    adj <- if (meas_is_rr) pb$total_rr else pb$total_or
    adj_ci <- if (meas_is_rr) pb$total_rr_ci else pb$total_or_ci
    assumption <- sprintf(
      "sensitivity drawn from Beta(%s, %s) and specificity from Beta(%s, %s), independent, %s across exposure groups, over %s simulations with seed %d",
      ag_fmt(pb$seca_parms[1], 0), ag_fmt(pb$seca_parms[2], 0),
      ag_fmt(pb$spca_parms[1], 0), ag_fmt(pb$spca_parms[2], 0),
      if (isTRUE(result$differential)) "allowed to differ" else "held equal",
      formatC(pb$reps_requested, format = "d", big.mark = ","), pb$seed)
    result_paragraphs <- c(result_paragraphs, fill("agreement.results.qba", list(
      effect_measure = tolower(result$measure_label), effect_measure2 = tolower(result$measure_label),
      observed_estimate = obs_primary, differential_status = diff_word,
      assumption_summary = assumption, interval_label = pb$interval_label,
      adjusted_estimate = adj, interval_lower = adj_ci[1], interval_upper = adj_ci[2])))
    result_paragraphs <- c(result_paragraphs, sprintf(
      "Of %s draws, %d were retained and %d were discarded because a corrected cell would have been non-positive; no continuity correction was applied.",
      formatC(pb$reps_requested, format = "d", big.mark = ","), pb$valid_draws, pb$discarded_draws))
  } else if (length(ok_scen)) {
    s <- ok_scen[[1]]
    adj <- if (meas_is_rr) s$adjusted_rr else s$adjusted_or
    assumption <- if (isTRUE(result$differential)) {
      sprintf("sensitivity %s among the exposed and %s among the unexposed, specificity %s among the exposed and %s among the unexposed",
              ag_fmt(s$se_exposed, 2), ag_fmt(s$se_unexposed, 2), ag_fmt(s$sp_exposed, 2), ag_fmt(s$sp_unexposed, 2))
    } else {
      sprintf("sensitivity %s and specificity %s, applied equally to the exposed and the unexposed",
              ag_fmt(s$se_exposed, 2), ag_fmt(s$sp_exposed, 2))
    }
    result_paragraphs <- c(result_paragraphs, fill("agreement.results.qba_deterministic", list(
      effect_measure = tolower(result$measure_label), effect_measure2 = tolower(result$measure_label),
      observed_estimate = obs_primary, differential_status = diff_word,
      assumption_summary = assumption, adjusted_estimate = adj)))
    if (length(ok_scen) > 1) {
      vals <- vapply(ok_scen, function(z) if (meas_is_rr) z$adjusted_rr else z$adjusted_or, numeric(1))
      result_paragraphs <- c(result_paragraphs, sprintf(
        paste0("Across the %d scenarios in the assumption grid, the bias-adjusted %s ranged from %s to %s. This is a ",
               "plausible range over assumed values, not a confidence interval and not a simulation interval."),
        length(ok_scen), tolower(result$measure_label), ag_fmt(min(vals)), ag_fmt(max(vals))))
      if (!isTRUE(result$differential)) {
        result_paragraphs <- c(result_paragraphs, paste0(
          "Under nondifferential outcome misclassification the corrected risk ratio is a function of specificity ",
          "alone -- sensitivity cancels between the two exposure groups -- so the risk-ratio column is constant ",
          "within each specificity level while the odds ratio moves with both parameters. The grid is therefore ",
          "driven mainly by how confident one is about specificity."))
      }
    }
  } else {
    result_paragraphs <- c(result_paragraphs, sprintf(
      "No bias-adjusted %s is reported: every requested scenario produced a non-positive corrected cell and was withheld rather than rescued by a continuity correction.",
      tolower(result$measure_label)))
  }
  if (!isTRUE(result$differential)) {
    result_paragraphs <- c(result_paragraphs, paste0(
      "The nondifferential assumption is stated rather than assumed harmless: when it is wrong, a nondifferential ",
      "correction can move the estimate further from the truth than no correction at all, so the directional ",
      "scenarios above are part of the result, not an optional extra."))
  }
  methods_analysis <- sprintf(
    paste0("The crude 2x2 table of %s by observed %s was assembled with %s and %s as the exposure contrast and %s and %s ",
           "as the outcome contrast. Outcome-misclassification bias analysis used episensr, whose parameter vector for an ",
           "outcome analysis is ordered sensitivity among the exposed, sensitivity among the unexposed, specificity among ",
           "the exposed, specificity among the unexposed; the table is passed with outcome in rows and exposure in columns ",
           "as that package requires, and the reconstruction is asserted before every call. Each sensitivity and specificity ",
           "value was checked to lie in [0, 1] with their sum above 1 in each stratum. No continuity correction is available: ",
           "a scenario producing a non-positive corrected cell is withheld and counted.%s"),
    QL$exposure, QL$outcome, QL$exposed, QL$unexposed, QL$case, QL$noncase,
    if (!is.null(result$prob))
      paste0(
        if (isTRUE(result$differential)) {
          sprintf(" The probabilistic analysis drew sensitivity from Beta(%s, %s) among the exposed and Beta(%s, %s) among the unexposed, and specificity from Beta(%s, %s) and Beta(%s, %s) respectively -- Beta priors formed from the stratum-specific validation counts with a uniform prior%s --",
                  ag_fmt(result$prob$seca_parms[1], 0), ag_fmt(result$prob$seca_parms[2], 0),
                  ag_fmt(result$prob$seexp_parms[1], 0), ag_fmt(result$prob$seexp_parms[2], 0),
                  ag_fmt(result$prob$spca_parms[1], 0), ag_fmt(result$prob$spca_parms[2], 0),
                  ag_fmt(result$prob$spexp_parms[1], 0), ag_fmt(result$prob$spexp_parms[2], 0),
                  if (result$prob$corr_se == 0 && result$prob$corr_sp == 0) {
                    ", with independent Se/Sp draws between exposure strata"
                  } else {
                    sprintf(", with the exposed and unexposed draws correlated at %s for sensitivity and %s for specificity",
                            format(result$prob$corr_se), format(result$prob$corr_sp))
                  })
        } else {
          sprintf(" The probabilistic analysis drew sensitivity from Beta(%s, %s) and specificity from Beta(%s, %s) -- independent Beta priors formed from the validation counts with a uniform prior --",
                  ag_fmt(result$prob$seca_parms[1], 0), ag_fmt(result$prob$seca_parms[2], 0),
                  ag_fmt(result$prob$spca_parms[1], 0), ag_fmt(result$prob$spca_parms[2], 0))
        },
        sprintf(" over %s simulations with seed %d, and reports medians with %s.",
                formatC(result$prob$reps_requested, format = "d", big.mark = ","), result$prob$seed,
                result$prob$interval_label))
    else " Only deterministic scenarios were requested, so no interval is attached to any adjusted estimate.")
  scope_sentence <- paste0(
    "Every bias-adjusted value above is a sensitivity analysis conditional on its stated assumptions, not an estimate ",
    "known to be the true effect. The assumptions themselves are the weakest link: if the assumed sensitivity and ",
    "specificity are wrong, so is the adjustment.",
    if (!is.null(result$validation))
      " The validation estimates were obtained relative to the reference standard used in the validation sub-study, and every claim inherits that reference's own limitations."
    else "")
}

# ============================================================== effect table ==
if (is.null(et) || !nrow(et)) ag_stop("MS_SCHEMA_INVALID", "no effect rows were produced; refusing to release an empty effect table.")
et$notes <- gsub("\\s+", " ", et$notes)
ms_flow_effects(et, result$n_input, "subjects/units represented by the supplied ratings or 2x2 counts")
eff_csv <- sp("tables", "effects.csv")
utils::write.csv(et, eff_csv, row.names = FALSE, na = "NA")
artifacts <- c(artifacts, eff_csv)
disp <- format_effect_table_for_display(et[et$status != "withheld", , drop = FALSE], reader_facing = TRUE)
eff_md <- sp("tables", "effects.md")
# A withheld row has no estimate to display, so it cannot be rendered as a table
# row -- but silently omitting it from the .md twin makes the two files look
# like they describe different runs. The twin therefore accounts for every
# withheld row by name (gate 2026-08-23, Minor 9).
withheld_disp <- et[et$status == "withheld", , drop = FALSE]
withheld_sentence <- if (nrow(withheld_disp)) sprintf(
  " %d estimate(s) were withheld and carry no value, so they have no row above: %s. Each withheld row, with its typed reason, is in the machine-readable twin of this table and in the quality-control report.",
  nrow(withheld_disp), paste(sprintf("%s", withheld_disp$term), collapse = "; ")) else ""
render_md_table(disp, title = sprintf("Summary of estimates: %s in %s", family_label, population_label),
                footnote = paste0("One row per estimate, rendered from the same canonical result object as every other ",
                                  "artifact in this run. Kappa, PABAK, ICC, and limit-of-agreement rows are bounded ",
                                  "coefficients rather than contrasts between groups, so no reference group applies to them.",
                                  withheld_sentence),
                path = eff_md)
artifacts <- c(artifacts, eff_md)
table_titles[[length(table_titles) + 1L]] <- list(id = "Table (effects)",
  title = sprintf("Summary of estimates: %s in %s", family_label, population_label))

# ============================================================ QC and release ==
qc <- ag_qc_packages(qc, analysis_id, packages, if (family == "icc") NULL else fallback_note)
qc <- qc[!duplicated(paste(qc$code, qc$message)), , drop = FALSE]

release_checks <- list()
chk <- function(ok, detail) release_checks[[length(release_checks) + 1L]] <<- list(ok = isTRUE(ok), detail = detail)
for (i in seq_len(nrow(et))) {
  if (is.na(et$estimate[i])) next
  if (!is.na(et$ci_low[i]) && !is.na(et$ci_high[i])) {
    chk(et$ci_low[i] <= et$estimate[i] + 1e-9 && et$estimate[i] <= et$ci_high[i] + 1e-9,
        sprintf("row '%s': estimate %s outside its interval [%s, %s]", et$term[i],
                ag_fmt(et$estimate[i], 4), ag_fmt(et$ci_low[i], 4), ag_fmt(et$ci_high[i], 4)))
  }
  chk(identical(et$model_spec_hash[i], estimand_hash),
      sprintf("row '%s' carries a different estimand hash from the run", et$term[i]))
}
# Analysed-count identity. `machine/*_results.json` publishes
# `subjects_or_units_analysed = result$n_input`, and the contingency table, the
# effect table and the drafted prose publish the route's own analysed count.
# If any silent deletion ever creeps back in, those two numbers separate, and
# the reader gets a self-contradicting artifact set. This is the backstop for
# that class of defect, independent of where the deletion happened.
# MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT is a test-only hook (mirroring the
# namespace shim) that perturbs the published count so AG-18's error path can
# be exercised positively; it is never set in ordinary use.
analysed_published <- result$n_input
drift <- suppressWarnings(as.integer(Sys.getenv("MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT", "")))
if (!is.na(drift) && drift != 0L) analysed_published <- analysed_published + drift
route_n <- switch(family,
  "kappa" = if (identical(result$kind, "cohen")) result$kappa$n else result$fleiss$n_subjects,
  "icc" = result$icc$n_subjects,
  "bland-altman" = result$ba$n,
  "qba" = sum(result$cells))
chk(is.finite(route_n) && abs(analysed_published - route_n) < 1e-9,
    sprintf("the analysed count published in machine/<prefix>_results.json (%s) does not equal the count the tables and the prose report (%s)",
            ag_fmt(analysed_published, 0), ag_fmt(route_n, 0)))
if (family == "kappa" && identical(result$kind, "cohen")) {
  chk(abs(sum(result$kappa$contingency) - result$kappa$n) < 1e-9,
      "the contingency table total does not equal the analysed subject count")
  chk(abs(sum(diag(result$kappa$contingency)) - result$kappa$n_agree) < 1e-9,
      "the diagonal total does not equal the reported agreement count")
  chk(abs(sum(result$kappa$contingency) - analysed_published) < 1e-9,
      "the contingency table total does not equal the analysed count published in the machine result")
}
if (family == "bland-altman") {
  chk(result$ba$loa_lower < result$ba$bias && result$ba$bias < result$ba$loa_upper,
      "the mean difference does not lie between the two limits of agreement")
  chk(nrow(result$ba$pairs) == analysed_published,
      "the Bland-Altman pair table has a different row count from the analysed count published in the machine result")
}
if (family == "qba") {
  chk(abs(sum(result$cells) - result$n_input) < 1e-9, "the 2x2 cell counts do not sum to the analysed total")
}
qc <- ag_qc_release(qc, analysis_id, release_checks)
if (any(qc$code == "AG-18" & qc$severity == "error")) {
  ag_stop("MS_RELEASE_BLOCKED", "AG-18: %s",
          paste(qc$evidence[qc$code == "AG-18"], collapse = "; "))
}
# Reader-facing surface: the `note` column, never `action` (which may name a
# CLI flag and belongs to qc/<prefix>_warnings.md).
caveats <- if (nrow(qc)) sprintf("%s (%s): %s %s", qc$code, qc$severity, qc$message, qc$note) else character(0)

qc_csv <- sp("qc", "warnings.csv")
utils::write.csv(qc, qc_csv, row.names = FALSE, na = "NA")
qc_md <- sp("qc", "warnings.md")
writeLines(ag_qc_render_md(qc, analysis_id, estimand_hash, family_label), qc_md, useBytes = TRUE)
artifacts <- c(artifacts, qc_csv, qc_md)

# ================================================================== reports ===
ctx <- list(
  family_label = family_label, estimand = estimand, estimand_sentence = estimand_sentence,
  flow_sentence = flow_sentence, methods_analysis = methods_analysis,
  result_paragraphs = result_paragraphs, caveats = caveats,
  table_titles = table_titles, figure_legends = figure_legends,
  scope_sentence = scope_sentence, packages = packages, fallback_note = fallback_note,
  analysis_id = analysis_id, estimand_hash = estimand_hash,
  r_version = R.version.string
)
methods_md <- ag_methods_md(ctx)
results_md <- ag_results_md(ctx)
m_path <- sp("report", "methods.md"); r_path <- sp("report", "results.md")
writeLines(methods_md, m_path, useBytes = TRUE)
writeLines(results_md, r_path, useBytes = TRUE)
artifacts <- c(artifacts, m_path, r_path)

# ============================================================ machine result ==
strip_nonfinite <- function(x) {
  if (is.list(x)) return(lapply(x, strip_nonfinite))
  if (is.numeric(x)) { x[!is.finite(x)] <- NA; return(x) }
  x
}
results_block <- switch(family,
  "kappa" = if (identical(result$kind, "cohen")) list(
      n = result$kappa$n, n_agree = result$kappa$n_agree,
      observed_agreement = result$kappa$observed_agreement,
      expected_agreement = result$kappa$expected_agreement,
      contingency = as.data.frame.matrix(result$kappa$contingency),
      levels = result$levels, level_labels = unname(result$level_labels),
      coefficients = lapply(result$kappa$coefficients, function(r) r),
      binary_companions = result$kappa$binary,
      marginals = result$kappa$marginals,
      paradox = result$kappa$paradox
    ) else list(
      n_subjects = result$fleiss$n_subjects, n_raters = result$fleiss$n_raters,
      estimate = result$fleiss$estimate, ci_lower = result$fleiss$ci_lower,
      ci_upper = result$fleiss$ci_upper, ci_method = result$fleiss$ci_method,
      bootstrap = list(reps = result$fleiss$bootstrap_reps, success = result$fleiss$bootstrap_success,
                       failures = result$fleiss$bootstrap_failures, seed = result$fleiss$bootstrap_seed),
      category_results = result$fleiss$category_results,
      category_distribution = result$fleiss$category_distribution),
  "icc" = list(notation = result$icc$notation, design = result$icc$design,
               n_subjects = result$icc$n_subjects, n_raters = result$icc$n_raters,
               estimate = result$icc$estimate, ci_lower = result$icc$ci_lower,
               ci_upper = result$icc$ci_upper, ci_method = result$icc$ci_method,
               engine = result$icc$engine, engine_version = result$icc$engine_version,
               fallback_used = result$icc$fallback_used,
               fallback_singular_fit = result$icc$fallback_singular_fit,
               fallback_engine_messages = result$icc$fallback_engine_messages),
  "bland-altman" = list(n = result$ba$n, direction = result$ba$direction_text,
                        bias = result$ba$bias, bias_ci = c(result$ba$bias_ci_lower, result$ba$bias_ci_upper),
                        sd_difference = result$ba$sd_difference,
                        loa_lower = result$ba$loa_lower,
                        loa_lower_ci = c(result$ba$loa_lower_ci_lower, result$ba$loa_lower_ci_upper),
                        loa_upper = result$ba$loa_upper,
                        loa_upper_ci = c(result$ba$loa_upper_ci_lower, result$ba$loa_upper_ci_upper),
                        clinical_limits_supplied = result$ba$clinical_limits_supplied,
                        clinical_lower = result$ba$clinical_lower, clinical_upper = result$ba$clinical_upper,
                        compatible = result$ba$compatible,
                        diagnostics = result$ba$diagnostics,
                        pairs = result$ba$pairs),
  "qba" = list(cells = as.list(result$cells), observed_rr = result$observed_rr,
               observed_or = result$observed_or, mode = result$mode,
               differential = result$differential, scenarios = result$scenarios,
               probabilistic = result$prob, validation = result$validation)
)
withheld <- et[et$status == "withheld", , drop = FALSE]
machine <- list(
  schema_version = AG_SCHEMA_VERSION,
  analysis_id = analysis_id,
  analysis_family = family,
  estimand = estimand,
  estimand_hash = estimand_hash,
  input = list(file = basename(input_path), sha256 = input_sha,
               rows_read = n_input_rows, subjects_or_units_analysed = analysed_published,
               format = gv("format", if (family == "qba") "counts" else "wide"),
               missing_policy = missing_policy),
  packages = packages,
  results = strip_nonfinite(results_block),
  withheld = if (nrow(withheld)) lapply(seq_len(nrow(withheld)), function(i)
      list(term = withheld$term[i], value = NULL, reason = withheld$notes[i])) else list(),
  qc = qc,
  artifacts = basename(artifacts),
  provenance = list(r_version = R.version.string, platform = R.version$platform,
                    locale = Sys.getlocale("LC_CTYPE"), timezone = Sys.timezone(),
                    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                    seed = seed %||% NA_integer_)
)
json_path <- sp("machine", "results.json")
if (!ag_pkg_available("jsonlite")) ag_stop("MS_PACKAGE_MISSING", "writing the machine result requires the 'jsonlite' package.")
writeLines(jsonlite::toJSON(machine, auto_unbox = TRUE, na = "null", null = "null",
                            digits = NA, pretty = TRUE, force = TRUE),
           json_path, useBytes = TRUE)
artifacts <- c(artifacts, json_path)

# ================================================================ provenance ==
inv <- sprintf("Rscript run_agreement.R %s",
               paste(vapply(names(opt_cli), function(k) {
                 v <- opt_cli[[k]]
                 if (k %in% c("input", "outdir", "labels", "labels-file", "spec", "validation")) v <- basename(v)
                 sprintf("--%s %s", k, v)
               }, character(1)), collapse = " "))
spec_yaml <- c(
  "# Normalized options for this run. Absolute paths are reduced to file names",
  "# on purpose; no absolute path from this machine is recorded in any artifact.",
  "agreement:",
  sprintf("  analysis: %s", family),
  sprintf("  input: %s", basename(input_path)),
  sprintf("  input_sha256: %s", input_sha),
  sprintf("  labels: %s", basename(labels_path)),
  sprintf("  prefix: %s", prefix),
  sprintf("  confidence_level: %s", format(conf_level)),
  sprintf("  ci_method: %s", ci_method),
  sprintf("  bootstrap_reps: %d", boot_reps),
  sprintf("  interpretation: %s", scheme),
  sprintf("  missing: %s", missing_policy),
  sprintf("  seed: %s", if (is.null(seed)) "null" else as.character(seed)),
  sprintf("  analysis_id: %s", analysis_id),
  sprintf("  estimand_hash: %s", estimand_hash),
  "  thresholds:",
  sprintf("    paradox_agreement: %s", format(thresholds$paradox_agreement)),
  sprintf("    paradox_kappa: %s", format(thresholds$paradox_kappa)),
  sprintf("    paradox_prevalence_index: %s", format(thresholds$paradox_prevalence_index)),
  sprintf("    paradox_bias_index: %s", format(thresholds$paradox_bias_index)),
  sprintf("    marginal_divergence: %s", format(thresholds$marginal_tv_distance)),
  "  invocation: |",
  sprintf("    %s", inv)
)
sy <- sp("provenance", "spec.yaml"); writeLines(spec_yaml, sy, useBytes = TRUE)
sess <- c(
  sprintf("analysis_id: %s", analysis_id),
  sprintf("estimand_hash: %s", estimand_hash),
  sprintf("timestamp: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  sprintf("timezone: %s", Sys.timezone()),
  sprintf("R: %s", R.version.string),
  sprintf("platform: %s", R.version$platform),
  sprintf("locale: %s", Sys.getlocale("LC_CTYPE")),
  sprintf("seed: %s", if (is.null(seed)) "not used" else as.character(seed)),
  "packages:",
  if (length(packages)) vapply(packages, function(p)
    sprintf("  - %s: %s (%s; %s)", p$name, p$version %||% "not installed", p$role, p$status), character(1))
  else "  - none required for this route",
  sprintf("declared_fallback: %s", fallback_note %||% "none"),
  sprintf("input_sha256: %s", input_sha),
  sprintf("input_file: %s", basename(input_path))
)
st <- sp("provenance", "session.txt"); writeLines(sess, st, useBytes = TRUE)
artifacts <- c(artifacts, sy, st)

ms_content_finish()
artifacts <- unique(c(artifacts,list.files(staging,recursive=TRUE,full.names=TRUE)))
manifest <- data.frame(
  artifact = sub(sprintf("^%s/", staging), "", gsub("\\\\", "/", artifacts)),
  bytes = vapply(artifacts, function(f) as.integer(file.info(f)$size), integer(1)),
  sha256 = vapply(artifacts, ag_sha256, character(1)),
  stringsAsFactors = FALSE)
manifest$artifact <- vapply(artifacts, function(f) {
  p <- gsub("\\\\", "/", f); s <- gsub("\\\\", "/", staging)
  sub(paste0("^", s, "/"), "", p)
}, character(1))
mf <- sp("provenance", "manifest.csv")
utils::write.csv(manifest, mf, row.names = FALSE)

# ============================================================= release scan ===
# Reader-facing surfaces must not leak raw column names, machine slugs, or an
# absolute path, and must not upgrade an agreement result into a validity or
# accuracy claim (the module's scope ruling).
reader_files <- list.files(staging, pattern = "\\.md$", recursive = TRUE, full.names = TRUE)
reader_text <- paste(unlist(lapply(reader_files, function(f) readLines(f, warn = FALSE))), collapse = "\n")

# The cell-count column is deliberately excluded: it names a structural column
# of a counts file rather than a measured variable, it is never a reader-facing
# entity, and it is conventionally called "n", which would match everywhere.
# Names shorter than three characters are excluded for the same reason -- a
# one- or two-letter column name cannot be distinguished from ordinary prose.
raw_names <- unique(c(gv("id-col"), ag_split_csv(gv("rater-cols")), gv("rater-col"), gv("rating-col"),
                      gv("method-a-col"), gv("method-b-col"),
                      gv("exposure-col"), gv("outcome-col")))
raw_names <- raw_names[!is.na(raw_names) & nchar(raw_names) >= 3]
# Only machine-looking identifiers are scanned: a name carrying an underscore,
# a dot, a digit, or an internal capital cannot be ordinary prose, whereas a
# bare lowercase English word such as "exposure" is indistinguishable from the
# module's own vocabulary and would produce a false positive on every run.
raw_names <- raw_names[grepl("[_.0-9]|[A-Z]", raw_names)]
raw_names <- setdiff(raw_names, unname(labels))     # a label may legitimately equal the column name
re_escape <- function(s) gsub("([][{}()+*^$|\\\\?.-])", "\\\\\\1", s)
leaked <- raw_names[vapply(raw_names, function(nm)
  grepl(sprintf("(^|[^A-Za-z0-9_])%s([^A-Za-z0-9_]|$)", re_escape(nm)), reader_text), logical(1))]
if (length(leaked)) {
  ag_stop("MS_RAW_NAME_LEAK",
          "AG-18: raw column name(s) reached a reader-facing artifact: %s. Reader output must use the label map.",
          paste(sprintf("'%s'", leaked), collapse = ", "))
}
if (grepl("(^|[^A-Za-z])[A-Za-z]:[\\\\/]", reader_text) || grepl("\n/[A-Za-z]+/[A-Za-z]+/", reader_text)) {
  ag_stop("MS_PATH_LEAK", "AG-18: an absolute filesystem path reached a reader-facing artifact.")
}
# report/<prefix>_{results,methods}.md are the drafted paper text. A CLI flag
# name there is machine output in a reader surface, exactly like a raw column
# name or an absolute path, so it is scanned for rather than merely avoided
# (gate 2026-08-23, Major 2). qc/ is excluded: its `action` field is written for
# the operator who will rerun the command.
draft_files <- reader_files[basename(dirname(reader_files)) == "report"]
draft_text <- paste(unlist(lapply(draft_files, function(f) readLines(f, warn = FALSE))), collapse = " ")
flag_hits <- unique(regmatches(draft_text,
                               gregexpr("(?<![A-Za-z0-9_-])--[A-Za-z][A-Za-z0-9-]+", draft_text, perl = TRUE))[[1]])
if (length(flag_hits)) {
  ag_stop("MS_FLAG_LEAK",
          "AG-18: a command-line flag name reached the drafted report: %s. Reader-facing text names quantities, not flags.",
          paste(sprintf("'%s'", utils::head(flag_hits, 5)), collapse = ", "))
}
claim_patterns <- c(
  "(?i)\\b(establish(es|ed)?|demonstrat(es|ed)|confirm(s|ed)?|prov(es|ed)|show(s|ed)?)\\s+(the\\s+)?(validity|accuracy|correctness)\\b",
  "(?i)\\bhigh (validity|accuracy)\\b",
  "(?i)\\b(is|was|are|were)\\s+(valid|accurate)\\b"
)
if (family == "bland-altman" && !isTRUE(result$ba$clinical_limits_supplied)) {
  claim_patterns <- c(claim_patterns,
                      "(?i)\\b(is|are|was|were)\\s+interchangeable\\b",
                      "(?i)\\bclinically acceptable\\b",
                      "(?i)\\b(methods?|devices?|measurements?)\\s+agree\\b")
}
hits <- claim_patterns[vapply(claim_patterns, function(p) grepl(p, reader_text, perl = TRUE), logical(1))]
if (length(hits)) {
  ag_stop("MS_CLAIM_CEILING",
          "AG-18: a reader-facing artifact contains a claim above this module's ceiling (pattern: %s).",
          paste(hits, collapse = " | "))
}

# ================================================================= promote ====
for (s in SUBDIRS) {
  src <- file.path(staging, s)
  files <- list.files(src, full.names = TRUE)
  if (!length(files)) { unlink(src, recursive = TRUE); next }
  dst <- file.path(outdir, s)
  dir.create(dst, showWarnings = FALSE, recursive = TRUE)
  for (f in files) {
    target <- file.path(dst, basename(f))
    if (file.exists(target)) unlink(target)
    if (!file.rename(f, target)) {
      file.copy(f, target, overwrite = TRUE)
      unlink(f)
    }
  }
}
# Promote the root inventory only after the original release scan succeeds.
content_inventory <- file.path(staging,"outputs.json")
if (file.exists(content_inventory) && !file.copy(content_inventory,file.path(outdir,"outputs.json"),overwrite=TRUE))
  stop("MS_CONTENT_PROMOTION: output inventory copy failed",call.=FALSE)
unlink(staging, recursive = TRUE)
cleanup_ok <- TRUE
while (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
if (file.exists("Rplots.pdf")) unlink("Rplots.pdf")

msg("medstat agreement: %s", family_label)
msg("  analysis id     %s", analysis_id)
msg("  estimand hash   %s", estimand_hash)
msg("  artifacts       %d recorded in provenance/%s_manifest.csv, under %s", nrow(manifest), prefix, outdir)
msg("  guardrails      %d row(s) in qc/%s_warnings.md", nrow(qc), prefix)
invisible(NULL)
