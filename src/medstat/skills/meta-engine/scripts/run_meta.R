#!/usr/bin/env Rscript
# run_meta.R -- meta-engine: generic pairwise aggregate-data meta-analysis
# (binary-2x2 / continuous / generic) and single-arm proportion pooling, per
# research/phase2/P2-meta-engine.md. One fitted object feeds every table,
# figure and prose number (NON-NEGOTIABLE #1).
#
# Usage (direct CLI):
#   Rscript run_meta.R --data studies.csv --design pairwise --input binary-2x2 \
#     --measure RR --event-e event_e --n-e n_e --event-c event_c --n-c n_c \
#     --outcome-label "All-cause mortality" --group-e "Intervention" \
#     --group-c "Control" --outdir out/
#
# Usage (spec.yaml, module-local reader -- see read_meta_spec()'s header for
# why this does not go through _shared/scripts/spec.R):
#   Rscript run_meta.R --spec spec.yaml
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
  # meta_core.R library()s meta. It MUST be sourced BEFORE _shared/forest.R:
  # forest.R library()s forestploter at its own top level (P2 sec 13.6 open
  # issue #3 / CONVENTIONS: meta, metafor and forestploter all export a
  # function named forest()). Whichever package's library() call runs LAST
  # wins the unqualified forest() lookup for the rest of the session, and
  # forest.R's OWN internal code calls unqualified forest() expecting
  # forestploter's version. Loading meta first, then sourcing forest.R
  # (which loads forestploter second), leaves forestploter last on the
  # search path -- exactly what forest.R's internals need. This module's own
  # calls to meta's forest plotting always use the fully-qualified
  # meta::forest() regardless, so this module's own code is unaffected by
  # search order either way; only forest.R's internals depend on it.
  source(file.path(here, "meta_core.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(here, "meta_report.R"))
  .me_register_templates()
  library(ggplot2)
}))

# NOTE on --spec (P2 sec 13.6 open_issue #1, shared with dose-response-meta's
# open_issue #1): _shared/scripts/spec.R's validate_spec()/spec_to_args()
# model only "one individual-level dataset + one exposure + one outcome +
# Model 1/2/3". This module's input is an aggregate extraction table (one
# row per study) with no analog of exposure.var/outcome.var/models.model1-3,
# so it cannot go through that validator without a `kind: aggregate_meta`
# branch _shared does not have yet (skills/_shared is read-only to this
# module's author). --spec here is therefore a MODULE-LOCAL yaml reader
# (route B, same as dose-response-meta) that only understands a top-level
# `meta_engine:` block.
read_meta_spec <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: package 'yaml' is required to read --spec; install.packages(\"yaml\").", call. = FALSE)
  }
  if (!file.exists(path)) stop(sprintf("MS_FILE_NOT_FOUND: spec file not found at '%s'.", path), call. = FALSE)
  raw <- yaml::read_yaml(path)
  if (is.null(raw$meta_engine)) {
    stop(sprintf("MS_INVALID_SPEC: spec file '%s' has no top-level 'meta_engine:' block.", path), call. = FALSE)
  }
  me <- raw$meta_engine
  out <- list(data = raw$data)
  for (nm in names(me)) out[[nm]] <- me[[nm]]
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
kv_list <- function(s) {
  if (is.null(s) || !nzchar(s)) return(list())
  pairs <- csv_list(s)
  out <- list()
  for (p in pairs) {
    kv <- strsplit(p, "=", fixed = TRUE)[[1]]
    if (length(kv) >= 2) out[[trimws(kv[1])]] <- trimws(paste(kv[-1], collapse = "="))
  }
  out
}

USAGE <- "
Meta-analysis of aggregate study-level data (medstat / meta-engine skill)

Required (or supply --spec instead)
  --data PATH               extraction table CSV: one row per study
  --design TYPE              pairwise | single-arm            (no default -- MS_MISSING_DESIGN)
  --input TYPE                binary-2x2 | continuous | generic | single-arm  (no default -- MS_MISSING_INPUT)
  --measure NAME              RR|OR|RD|HR|IRR|MD|SMD|ROM|PROP  (no default -- MS_MISSING_MEASURE)
  --outcome-label TEXT         human-readable outcome name      (no default -- MS_MISSING_LABEL)
  --outdir PATH                output directory

Column mapping (defaults match the canonical names)
  --study-label NAME (study)   --year NAME (year)
  binary-2x2:    --event-e (event_e) --n-e (n_e) --event-c (event_c) --n-c (n_c)
  continuous:    --n-e (n_e) --mean-e (mean_e) --sd-e (sd_e) --n-c (n_c) --mean-c (mean_c) --sd-c (sd_c)
  generic:       --effect (effect) --ci-low (ci_low) --ci-high (ci_high)  [or --te (te) --se-te (se_te)]
                 --n (n) is OPTIONAL for generic (P2 sec 2.1 does not name a
                 sample-size column for this branch); supply it if your
                 extraction table has one, so n_unweighted is not left NA.
  single-arm:    --events (events) --n (n)

Labels (--labels route is mandatory for every reader-facing noun; see SKILL.md)
  --group-e TEXT --group-c TEXT (required for binary-2x2/continuous; OPTIONAL
                 for --input generic, which has no arms of its own to name)
  --exposure-label TEXT
  --covariate-labels 'col1=Label 1,col2=Label 2'
  --subgroup-level-labels 'value1=Label 1,value2=Label 2'
                  optional reader-facing labels for levels of the first
                  --subgroup variable; Boolean levels otherwise use generic
                  Category 1/Category 2 labels rather than TRUE/FALSE
  --rob-column NAME (already-graded risk-of-bias column, optional; shown as
                 its own column in Table 1 when supplied and present in --data)

Model specification
  --pool-method mh|inverse|peto|glmm   default 'mh' (binary-2x2 only)
  --tau2 reml|pm|dl                    default 'reml'
  --hk                                  Hartung-Knapp CI (default off; always sensitivity-tabled)
  --pi-method HTS|V|HK|S|KR             default 'HTS'
  --no-prediction                       suppress the prediction interval entirely
  --report random|both                  default 'random'
  --level X                             default 0.95 (level of the POOLED intervals)
  --ci-level-input X                    default 0.95; level of the CIs in a --input generic table
                                        (se = width / (2 * qnorm(1 - (1 - X) / 2)); ME-23 states a non-95 conversion)
  --zero-cell none|add-half|all-half    default 'none' (binary-2x2 only)
  --no-rare-event                       suppress the automatic Peto add-on at event rate <1%
  --prop-transform logit-glmm|logit-iv|pft|pas|raw   default 'logit-glmm' (single-arm only)

Exploratory
  --subgroup col1,col2          each fitted and reported separately
  --metareg col1,col2           each fitted and reported separately
  --tau-common                   default off
  --cumulative                   default off

Small-study effects
  --bias-test auto|Egger|Harbord|Peters|Begg|Thompson|Deeks|Schwarzer   default 'auto'
  --no-trimfill                  suppress trim-and-fill (binary/continuous/generic only)
  --adjust limit,copas            opt-in, requires the metasens package
  --funnel                       (single-arm only) explicitly request a funnel/bias assessment
                                  -- always declined with a fixed sentence (ME-14); never produces output

Input via spec.yaml instead of the flags above
  --spec PATH                    module-local yaml reader for a top-level 'meta_engine:' block

Output
  --prefix TEXT                  filename prefix (default 'meta')
  --lang en                      default en; deliverables are English only
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("cumulative","force","funnel","hk","no-prediction","no-rare-event","no-trimfill","tau-common")) {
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
  if (!is.null(opt[["seed"]])) {
    seed <- suppressWarnings(as.numeric(opt[["seed"]]))
    if (length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)
      stop("MS_INVALID_PARAMETER: --seed must be a nonnegative R integer.", call. = FALSE)
    set.seed(as.integer(seed))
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
  roles <- c(outcome="outcome-label", exposure="exposure-label", intervention="group-e", comparator="group-c", group1="group-e", group2="group-c")
  for (key in names(roles)) {
    flag <- roles[[key]]
    if (key %in% names(map) && is.null(opt[[flag]])) opt[[flag]] <- map[[key]]
  }
  other <- setdiff(names(map), names(roles))
  if (length(other) && is.null(opt[["covariate-labels"]]))
    opt[["covariate-labels"]] <- paste(other, map[other], sep="=", collapse=",")
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --adjust VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --bias-test VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-high VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-level-input VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-low VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariate-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cumulative true|false  Explicit value; a bare switch means true.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --effect VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-c VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-e VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --events VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --funnel true|false  Explicit value; a bare switch means true.\n  --group-c VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --group-e VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hk true|false  Explicit value; a bare switch means true.\n  --input VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean-c VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean-e VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --measure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --metareg VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-c VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-e VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-prediction true|false  Explicit value; a bare switch means true.\n  --no-rare-event true|false  Explicit value; a bare switch means true.\n  --no-trimfill true|false  Explicit value; a bare switch means true.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pi-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --pool-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prop-transform VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --report VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rob-column VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd-c VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd-e VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-te VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --study-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroup VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroup-level-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tau-common true|false  Explicit value; a bare switch means true.\n  --tau2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --te VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --year VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --zero-cell VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec <- read_meta_spec(opt_cli[["spec"]])
  spec_flat <- list()
  for (nm in names(spec)) {
    v <- spec[[nm]]
    key <- if (identical(nm, "data")) "data" else gsub("_", "-", nm, fixed = TRUE)
    if (identical(nm, "labels") && is.list(v)) {
      if (!is.null(v$outcome)) spec_flat[["outcome-label"]] <- as.character(v$outcome)
      if (!is.null(v$group_e)) spec_flat[["group-e"]] <- as.character(v$group_e)
      if (!is.null(v$group_c)) spec_flat[["group-c"]] <- as.character(v$group_c)
      if (!is.null(v$exposure)) spec_flat[["exposure-label"]] <- as.character(v$exposure)
      if (!is.null(v$covariates) && is.list(v$covariates)) {
        spec_flat[["covariate-labels"]] <- paste(sprintf("%s=%s", names(v$covariates), unlist(v$covariates)), collapse = ",")
      }
      next
    }
    spec_flat[[key]] <- if (length(v) > 1) paste(v, collapse = ",") else as.character(v)
  }
  opt <- utils::modifyList(spec_flat, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

## ------------------------------------------------------- required fields ---
if (is.null(opt[["design"]])) stop("MS_MISSING_DESIGN: --design (pairwise|single-arm) has no default and must be supplied explicitly.", call. = FALSE)
design <- opt[["design"]]
if (!design %in% c("pairwise", "single-arm")) stop(sprintf("MS_INVALID_PARAMETER: --design must be 'pairwise' or 'single-arm', got '%s'.", design), call. = FALSE)

if (is.null(opt[["input"]])) stop("MS_MISSING_INPUT: --input (binary-2x2|continuous|generic|single-arm) has no default and must be supplied explicitly.", call. = FALSE)
input <- opt[["input"]]
if (!input %in% c("binary-2x2", "continuous", "generic", "single-arm")) {
  stop(sprintf("MS_INVALID_PARAMETER: --input must be one of binary-2x2/continuous/generic/single-arm, got '%s'.", input), call. = FALSE)
}
## Mode dispatch must not accept inputs it cannot handle (pre-mortem
## checklist item): design and input must agree, and each input demands its
## own measure family.
if (design == "single-arm" && input != "single-arm") {
  stop("MS_INVALID_DESIGN: --design single-arm requires --input single-arm.", call. = FALSE)
}
if (design == "pairwise" && input == "single-arm") {
  stop("MS_INVALID_DESIGN: --input single-arm requires --design single-arm.", call. = FALSE)
}

if (is.null(opt[["measure"]])) stop("MS_MISSING_MEASURE: --measure has no default and must be supplied explicitly (P2 sec 2.1, ME-R1).", call. = FALSE)
measure <- opt[["measure"]]
measure_allowed <- switch(input,
  "binary-2x2" = c("RR", "OR", "RD"),
  "continuous" = c("MD", "SMD", "ROM"),
  "generic" = c("RR", "OR", "HR", "IRR", "MD", "SMD"),
  "single-arm" = c("PROP"))
if (!measure %in% measure_allowed) {
  stop(sprintf("MS_INVALID_PARAMETER: --measure '%s' is not valid for --input %s (allowed: %s).",
               measure, input, paste(measure_allowed, collapse = "/")), call. = FALSE)
}

if (is.null(opt[["outcome-label"]]) || !nzchar(opt[["outcome-label"]])) {
  stop("MS_MISSING_LABEL: --outcome-label has no default and must be supplied explicitly (P2 sec 13.1: raw column names must never reach reader-facing text).", call. = FALSE)
}
if (is.null(opt[["outdir"]])) stop("MS_INVALID_PARAMETER: --outdir is required.", call. = FALSE)
if (is.null(opt[["data"]])) stop("MS_INVALID_PARAMETER: --data is required.", call. = FALSE)

outdir <- opt[["outdir"]]
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "meta"
ms_run_start(outdir, prefix, module = "meta-engine")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"meta-engine",outdir,prefix)
msg <- function(...) cat(sprintf(...), "\n", sep = "")

labels <- list(
  outcome = opt[["outcome-label"]],
  group_e = opt[["group-e"]],
  group_c = opt[["group-c"]],
  exposure = opt[["exposure-label"]],
  covariates = kv_list(opt[["covariate-labels"]]))
subgroup_level_labels <- kv_list(opt[["subgroup-level-labels"]])

level <- as.numeric(opt[["level"]] %||% 0.95)
tau2 <- opt[["tau2"]] %||% "reml"
hk_flag <- .ms_cli_bool(opt[["hk"]])
pi_method <- opt[["pi-method"]] %||% "HTS"
prediction_ok <- is.null(opt[["no-prediction"]])
report_both <- identical(opt[["report"]] %||% "random", "both")
zero_cell <- opt[["zero-cell"]] %||% "none"
rare_event_on <- is.null(opt[["no-rare-event"]])
prop_transform <- opt[["prop-transform"]] %||% "logit-glmm"
pool_method <- opt[["pool-method"]] %||% "mh"
tau_common <- .ms_cli_bool(opt[["tau-common"]])
subgroup_cols <- csv_list(opt[["subgroup"]])
metareg_cols <- csv_list(opt[["metareg"]])
bias_test_req <- opt[["bias-test"]] %||% "auto"
trimfill_on <- is.null(opt[["no-trimfill"]])
adjust_req <- csv_list(opt[["adjust"]])
funnel_requested <- .ms_cli_bool(opt[["funnel"]])
cumulative_on <- .ms_cli_bool(opt[["cumulative"]])
rob_col <- opt[["rob-column"]]

## ------------------------------------------------------------- load data ---
raw <- utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = FALSE)
col_study <- opt[["study-label"]] %||% "study"
col_year  <- opt[["year"]] %||% "year"

rename_map <- switch(input,
  "binary-2x2" = c(study = col_study,
                   event_e = opt[["event-e"]] %||% "event_e", n_e = opt[["n-e"]] %||% "n_e",
                   event_c = opt[["event-c"]] %||% "event_c", n_c = opt[["n-c"]] %||% "n_c"),
  "continuous" = c(study = col_study,
                   n_e = opt[["n-e"]] %||% "n_e", mean_e = opt[["mean-e"]] %||% "mean_e", sd_e = opt[["sd-e"]] %||% "sd_e",
                   n_c = opt[["n-c"]] %||% "n_c", mean_c = opt[["mean-c"]] %||% "mean_c", sd_c = opt[["sd-c"]] %||% "sd_c"),
  "generic" = c(study = col_study),
  "single-arm" = c(study = col_study, events = opt[["events"]] %||% "events", n = opt[["n"]] %||% "n"))

for (canon in names(rename_map)) {
  raw_name <- rename_map[[canon]]
  if (raw_name %in% names(raw) && canon != raw_name) raw[[canon]] <- raw[[raw_name]]
}
if (!"study" %in% names(raw)) stop(sprintf("MS_INVALID_INPUT: study-label column '%s' not found in --data.", col_study), call. = FALSE)
if (col_year %in% names(raw)) raw[["year"]] <- raw[[col_year]]

if (input == "generic") {
  col_effect <- opt[["effect"]] %||% "effect"; col_ci_low <- opt[["ci-low"]] %||% "ci_low"; col_ci_high <- opt[["ci-high"]] %||% "ci_high"
  col_te <- opt[["te"]] %||% "te"; col_se_te <- opt[["se-te"]] %||% "se_te"
  col_n <- opt[["n"]] %||% "n"   # OPTIONAL for generic (P2 sec 2.1 does not name a sample-size
                                  # column for this branch, but effect_table.R's n_unweighted is a
                                  # required, non-NA column -- pick it up if the extraction table
                                  # happens to carry one; if not, n_unweighted stays NA and
                                  # validate_effect_table() warns rather than fabricating a number.
  if (col_effect %in% names(raw)) raw$effect <- raw[[col_effect]]
  if (col_ci_low %in% names(raw)) raw$ci_low <- raw[[col_ci_low]]
  if (col_ci_high %in% names(raw)) raw$ci_high <- raw[[col_ci_high]]
  if (col_te %in% names(raw)) raw$te <- raw[[col_te]]
  if (col_se_te %in% names(raw)) raw$se_te <- raw[[col_se_te]]
  if (col_n %in% names(raw)) raw$n <- raw[[col_n]]
  has_effect_ci <- all(c("effect", "ci_low", "ci_high") %in% names(raw))
  has_te_se <- all(c("te", "se_te") %in% names(raw))
  if (!has_effect_ci && !has_te_se) {
    stop("MS_INVALID_INPUT: --input generic needs either effect/ci_low/ci_high or te/se_te columns.", call. = FALSE)
  }
}

## ------------------------------------------------------------- validation --
invalid_rows <- switch(input,
  "binary-2x2" = validate_binary_input(raw),
  "continuous" = validate_continuous_input(raw),
  "generic" = if (all(c("ci_low", "ci_high") %in% names(raw))) validate_generic_input(raw) else data.frame(study = character(0), reason = character(0)),
  "single-arm" = validate_prop_input(raw))
if (nrow(invalid_rows)) {
  msgs <- sprintf("study %s: %s", invalid_rows$study, invalid_rows$reason)
  stop(sprintf("MS_INVALID_INPUT: input validation failed (ME-18) for %d row(s): %s.",
               nrow(invalid_rows), paste(msgs, collapse = "; ")), call. = FALSE)
}

## WP-F3.5: --ci-level-input is the level of the CI the INPUT TABLE reports
## (default 0.95); --level is the level of the POOLED output intervals, which
## is a different quantity (a 99% pooled CI built from 95% study CIs is a
## normal request), so --level cannot double as the input level.
ci_level_input <- as.numeric(opt[["ci-level-input"]] %||% 0.95)
if (!is.null(opt[["ci-level-input"]]) && input != "generic") {
  stop("MS_INVALID_PARAMETER: --ci-level-input only applies to --input generic (the engine derives each standard error from a supplied CI); other inputs carry counts or means/SDs and have no input CI to convert.", call. = FALSE)
}
ci_input_used <- input == "generic" && all(c("effect", "ci_low", "ci_high") %in% names(raw)) &&
  !(all(c("te", "se_te") %in% names(raw)) && all(!is.na(raw$te)) && all(!is.na(raw$se_te)))
if (input == "generic") raw <- derive_generic_te(raw, measure, ci_level = ci_level_input)

n_studies <- length(unique(raw$study))
msg("[ok] loaded %d rows, %d studies (design=%s, input=%s, measure=%s)", nrow(raw), n_studies, design, input, measure)

## Subgroup/metareg column existence check
for (sv in c(subgroup_cols, metareg_cols)) {
  if (!(sv %in% names(raw))) stop(sprintf("MS_INVALID_PARAMETER: column '%s' (named in --subgroup/--metareg) not found in --data.", sv), call. = FALSE)
}
if (length(subgroup_cols) && identical(design, "single-arm")) {
  stop("MS_INVALID_DESIGN: --subgroup is not supported for --design single-arm in this module (P2 does not define it).", call. = FALSE)
}
if (length(metareg_cols) && identical(design, "single-arm")) {
  stop("MS_INVALID_DESIGN: --metareg is not supported for --design single-arm in this module (P2 does not define it).", call. = FALSE)
}

## Resolve the subgroup label lazily via .me_label() -- hard stop if the
## user asked for --subgroup but did not supply a covariate label for it
## (MUST #22: no fallback to the raw column name).
subgroup_label <- if (length(subgroup_cols)) .me_label(labels$covariates, subgroup_cols[1]) else NULL
## Boolean subgroup values are implementation values, not reader-facing
## category labels. An explicit map gives users their clinical/design labels;
## otherwise use neutral generic categories rather than leaking TRUE/FALSE
## into the table, draft, or forest-plot subgroup headers.
if (length(subgroup_cols)) {
  subgroup_col1 <- subgroup_cols[1]
  subgroup_values <- as.character(raw[[subgroup_col1]])
  subgroup_is_boolean <- is.logical(raw[[subgroup_col1]]) ||
    all(stats::na.omit(subgroup_values) %in% c("TRUE", "FALSE"))
  if (length(subgroup_level_labels) || subgroup_is_boolean) {
    level_order <- unique(subgroup_values)
    fallback <- sprintf("Category %d", match(subgroup_values, level_order))
    mapped <- vapply(subgroup_values, function(value) subgroup_level_labels[[value]] %||% NA_character_, character(1))
    display_values <- ifelse(!is.na(mapped) & nzchar(mapped), mapped, fallback)
    raw[[subgroup_col1]] <- factor(display_values, levels = unique(display_values))
  }
}

## ------------------------------------------------- primary fit dispatch ----
fit_failed <- list(failed = FALSE, msg = NULL)
subgroup_col1 <- if (length(subgroup_cols)) subgroup_cols[1] else NULL

fit <- tryCatch({
  if (design == "single-arm") {
    me_fit_prop(raw, transform = prop_transform, prediction_ok = prediction_ok, pi_method = pi_method, level = level)
  } else if (input == "binary-2x2") {
    me_fit_binary(raw, measure = measure, pool_method = pool_method, tau2 = tau2, hk = hk_flag,
                  prediction_ok = prediction_ok, pi_method = pi_method, level = level,
                  zero_cell = zero_cell, subgroup_col = subgroup_col1, tau_common = tau_common)
  } else if (input == "continuous") {
    me_fit_continuous(raw, measure = measure, tau2 = tau2, hk = hk_flag, prediction_ok = prediction_ok,
                      pi_method = pi_method, level = level, subgroup_col = subgroup_col1, tau_common = tau_common)
  } else {
    me_fit_generic(raw, measure = measure, tau2 = tau2, hk = hk_flag, prediction_ok = prediction_ok,
                   pi_method = pi_method, level = level, subgroup_col = subgroup_col1, tau_common = tau_common)
  }
}, error = function(e) e)

if (inherits(fit, "error")) fit_failed <- list(failed = TRUE, msg = conditionMessage(fit))
if (!isTRUE(fit_failed$failed) && design != "single-arm") {
  if (is.null(fit$TE.random) || (isTRUE(fit$k > 1) && !is.finite(fit$TE.random))) {
    fit_failed <- list(failed = TRUE, msg = "primary fit produced a non-finite random-effects estimate")
  }
}
glmm_flag <- identical(pool_method, "glmm") || (design == "single-arm" && identical(prop_transform, "logit-glmm"))

## ============================================================= EARLY EXIT ==
## ME-21 blocks the draft outright; still write qc/provenance so the run is
## auditable, but no tables/figures/draft are produced.
if (isTRUE(fit_failed$failed)) {
  qc <- new_qc()
  qc <- qc_set(qc, "ME-21", "high", TRUE, sprintf(
    "Primary model did not converge: %s. Draft withheld; the fallback fit (if any) is recorded in provenance but is not used for the draft.", fit_failed$msg), blocking = TRUE)
  render_qc_md(qc, file.path(outdir, "qc", "warnings.md"))
  writeLines(enc2utf8(c(sprintf("fit_error: %s", fit_failed$msg))), file.path(outdir, "provenance", "session_info.txt"))
  stop(sprintf("MS_MODEL_FIT_FAILED: %s", fit_failed$msg), call. = FALSE)
}

fs <- fit_summary(fit)
k <- fs$k; k_all <- fs$k_all
## MUST #5 (Cochrane Handbook sec 10.10.4.3): a prediction interval needs at
## least 5 studies to be even minimally informative and must never reach a
## table, figure or sentence below that, regardless of whether meta itself
## computed one (`prediction_ok` above never consulted k at all -- a k=3 run
## printed a PI in the headline sentence, the PI-interpretation sentence, the
## figure legend and the forest plot while qc/warnings.md's ME-03 simultaneously
## claimed it had been withheld). This is the one gate that enforces that for
## every downstream consumer of `fs`; me_forest_save() calls below also pass
## `prediction = fs$pi_reported` explicitly so the figure's PI bar agrees.
if (isTRUE(k < 5)) fs$pi_reported <- FALSE
dropped_studies <- if (design != "single-arm") fit$studlab[is.na(fit$TE)] else character(0)
null_value <- if (isTRUE(fs$ratio)) 1 else 0
n_total <- fs$n_total; n_events <- fs$n_events
if (input == "generic" && "n" %in% names(raw) && is.numeric(raw$n)) n_total <- sum(raw$n, na.rm = TRUE)

het_sentence_default <- .me_het_sentence(fs, fmt_p)
## Figure-only split of the heterogeneity sentence into two shorter lines so
## text.addline1 never runs under the axis "Favours" labels (2026-08-22 audit).
.me_het_two_lines <- function(txt) {
  parts <- strsplit(txt, "; ", fixed = TRUE)[[1]]
  if (length(parts) < 3) return(list(text.addline1 = txt))
  k <- ceiling(length(parts) / 2)
  list(text.addline1 = paste(parts[seq_len(k)], collapse = "; "),
       text.addline2 = paste0("    ", paste(parts[-seq_len(k)], collapse = "; ")))
}
het_lines_fig <- .me_het_two_lines(het_sentence_default)
msg("[ok] primary fit: k=%d (of %d), %s = %.4g (95%% CI %.4g to %.4g)", k, k_all, measure,
    fs$est_random %||% fs$est_common, fs$lo_random %||% fs$lo_common, fs$hi_random %||% fs$hi_common)

## =================================================== zero-cell audit (binary) =
if (input == "binary-2x2") {
  addhalf_fit <- tryCatch(me_fit_binary(raw, measure = measure, pool_method = "mh", tau2 = tau2, hk = FALSE,
                                        prediction_ok = FALSE, pi_method = pi_method, level = level,
                                        zero_cell = "add-half"), error = function(e) NULL)
}

## =========================================================== rare event ====
rare <- NULL; peto_sens <- NULL
if (input == "binary-2x2" && rare_event_on) {
  rare <- rare_event_check(raw)
  rare$extreme_effect <- isTRUE(fs$est_common < 0.2 || fs$est_common > 5)
  if (isTRUE(rare$is_rare)) {
    ## Peto's method is odds-ratio-only in meta 8.5.0 (metabin() errors with
    ## "Peto's method only possible with argument 'sm = \"OR\"'" for any other
    ## sm=) -- always fit it on the OR scale regardless of --measure, and
    ## report it explicitly as an odds ratio (see the "Peto odds ratio" table
    ## row labels below / ME-02 / M-8) rather than silently swallowing the
    ## error and letting the draft claim an analysis that was never run.
    peto_fit <- tryCatch(me_fit_binary(raw, measure = "OR", pool_method = "peto", tau2 = tau2, hk = FALSE,
                                       prediction_ok = FALSE, pi_method = pi_method, level = level, zero_cell = "none"),
                         error = function(e) NULL)
    if (!is.null(peto_fit)) {
      pfs <- fit_summary(peto_fit)
      peto_sens <- list(est = pfs$est_common, lo = pfs$lo_common, hi = pfs$hi_common)
    }
  }
}

## ============================================================ HK sensitivity =
hk_sens <- NULL
if (design != "single-arm" && k >= 2) {
  fit_hk_alt <- tryCatch({
    if (input == "binary-2x2") me_fit_binary(raw, measure = measure, pool_method = pool_method, tau2 = tau2, hk = !hk_flag,
                                             prediction_ok = FALSE, pi_method = pi_method, level = level, zero_cell = zero_cell)
    else if (input == "continuous") me_fit_continuous(raw, measure = measure, tau2 = tau2, hk = !hk_flag, prediction_ok = FALSE, pi_method = pi_method, level = level)
    else me_fit_generic(raw, measure = measure, tau2 = tau2, hk = !hk_flag, prediction_ok = FALSE, pi_method = pi_method, level = level)
  }, error = function(e) NULL)
  if (!is.null(fit_hk_alt)) {
    fs_alt <- fit_summary(fit_hk_alt)
    ci_this <- c(fs$lo_random, fs$hi_random); ci_alt <- c(fs_alt$lo_random, fs_alt$hi_random)
    ci_classic <- if (hk_flag) ci_alt else ci_this
    ci_hk_v <- if (hk_flag) ci_this else ci_alt
    excl_classic <- (ci_classic[1] > null_value) || (ci_classic[2] < null_value)
    excl_hk <- (ci_hk_v[1] > null_value) || (ci_hk_v[2] < null_value)
    hk_sens <- list(ci_classic = ci_classic, ci_hk = ci_hk_v, disagree = (excl_classic != excl_hk))
  }
}

## ========================================================= tau2 sensitivity =
tau_sens <- NULL
if (design != "single-arm" && k >= 2) {
  tau_variants <- setdiff(c("reml", "pm", "dl"), tau2)
  tau_fits <- list()
  tau_fits[[tau2]] <- fs
  for (tv in tau_variants) {
    tf <- tryCatch({
      if (input == "binary-2x2") me_fit_binary(raw, measure = measure, pool_method = pool_method, tau2 = tv, hk = FALSE,
                                               prediction_ok = FALSE, pi_method = pi_method, level = level, zero_cell = zero_cell)
      else if (input == "continuous") me_fit_continuous(raw, measure = measure, tau2 = tv, hk = FALSE, prediction_ok = FALSE, pi_method = pi_method, level = level)
      else me_fit_generic(raw, measure = measure, tau2 = tv, hk = FALSE, prediction_ok = FALSE, pi_method = pi_method, level = level)
    }, error = function(e) NULL)
    if (!is.null(tf)) tau_fits[[tv]] <- fit_summary(tf)
  }
  if (all(c("reml", "pm", "dl") %in% names(tau_fits))) {
    excl <- vapply(c("reml", "pm", "dl"), function(nm) {
      lo <- tau_fits[[nm]]$lo_random; hi <- tau_fits[[nm]]$hi_random
      isTRUE((lo > null_value) || (hi < null_value))
    }, logical(1))
    tau_sens <- list(
      reml = list(est = tau_fits$reml$est_random, lo = tau_fits$reml$lo_random, hi = tau_fits$reml$hi_random),
      pm = list(est = tau_fits$pm$est_random, lo = tau_fits$pm$lo_random, hi = tau_fits$pm$hi_random),
      dl = list(est = tau_fits$dl$est_random, lo = tau_fits$dl$lo_random, hi = tau_fits$dl$hi_random),
      disagree = length(unique(excl)) > 1)
  }
}

## ===================================================== small-study effects =
bias <- NULL; singlearm_bias_requested <- FALSE; singlearm_bias_cor <- NULL
if (design == "single-arm") {
  if (isTRUE(funnel_requested)) {
    singlearm_bias_requested <- TRUE
    lp <- suppressWarnings(log(fit$event / fit$n / (1 - fit$event / fit$n)))
    se_lp <- suppressWarnings(sqrt(1 / fit$event + 1 / (fit$n - fit$event)))
    ok <- is.finite(lp) & is.finite(se_lp)
    if (sum(ok) >= 3) singlearm_bias_cor <- stats::cor(lp[ok], se_lp[ok])
  }
} else {
  bias_default <- if (identical(bias_test_req, "auto")) bias_default_test(measure, input) else bias_test_req   # D6: Harbord only for binary-2x2
  bias_long_names <- c(Egger = "Egger's test", Begg = "Begg's rank correlation test", Thompson = "Thompson's test",
                       Harbord = "Harbord's test", Peters = "Peters' test", Deeks = "Deeks' test",
                       Schwarzer = "Schwarzer's test", Pustejovsky = "Pustejovsky-Rodgers' test", Macaskill = "Macaskill's test")
  ## meta::metabias() on a fit carrying `subgroup=` returns a stub result
  ## (names "subgroup","x","version") with $p.value genuinely NULL at ANY k,
  ## not just k < k.min -- verified directly on dat.bcg with --subgroup: all
  ## nine tests come back "not estimable" even at k=13 >= k.min=10, and the
  ## SAME data without --subgroup reproduces every one of the spec's
  ## hand-verified P values exactly. subgroup= only changes how metabin/
  ## metacont/metagen PARTITION and DISPLAY the fit; it does not change any
  ## individual study's TE/seTE/weight, so a subgroup-free refit on the same
  ## data gives bias tests that are numerically identical to what one would
  ## get if metabias() could read the subgrouped fit directly. Refit once
  ## here, purely for bias testing -- the point estimate used everywhere
  ## else in this run remains the (possibly subgrouped) primary `fit`.
  bias_fit <- fit
  if (length(subgroup_cols)) {
    bias_fit <- tryCatch({
      if (input == "binary-2x2") me_fit_binary(raw, measure = measure, pool_method = pool_method, tau2 = tau2, hk = hk_flag,
                    prediction_ok = FALSE, pi_method = pi_method, level = level, zero_cell = zero_cell)
      else if (input == "continuous") me_fit_continuous(raw, measure = measure, tau2 = tau2, hk = hk_flag, prediction_ok = FALSE, pi_method = pi_method, level = level)
      else me_fit_generic(raw, measure = measure, tau2 = tau2, hk = hk_flag, prediction_ok = FALSE, pi_method = pi_method, level = level)
    }, error = function(e) fit)
  }
  bt_all <- bias_test_all(bias_fit, k_min = 10)
  k_ok <- k >= 10
  ## D6: if the auto-selected default cannot be computed for this fit but Egger can,
  ## use Egger (the Methods text and Results then name the test actually run).
  if (identical(bias_test_req, "auto") && k_ok && !isTRUE(bt_all[[bias_default]]$ok) && isTRUE(bt_all[["Egger"]]$ok)) bias_default <- "Egger"
  default_res <- bt_all[[bias_default]]
  disagree <- FALSE; disagree_summary <- ""
  if (k_ok && isTRUE(default_res$ok)) {
    others <- Filter(function(x) isTRUE(x$ok), bt_all[setdiff(names(bt_all), bias_default)])
    default_sig <- default_res$p_value < 0.05
    mismatched <- Filter(function(x) (x$p_value < 0.05) != default_sig, others)
    disagree <- length(mismatched) > 0
    if (disagree) disagree_summary <- paste(sprintf("%s P=%.4g", names(mismatched), vapply(mismatched, function(x) x$p_value, numeric(1))), collapse = ", ")
  }
  bias <- list(requested = TRUE, k_ok = k_ok, default_name = bias_default, default_long = bias_long_names[[bias_default]] %||% bias_default,
              default_p = if (k_ok) default_res$p_value else NA_real_, disagree = disagree, disagree_summary = disagree_summary, all = bt_all)
}

## =============================================================== trim-fill =
trimfill_res <- NULL
if (design != "single-arm" && trimfill_on && k >= 3) {
  tf <- tryCatch(meta::trimfill(fit), error = function(e) NULL)
  if (!is.null(tf)) {
    tfs <- fit_summary(tf)
    trimfill_res <- list(k0 = tf$k0, left = isTRUE(tf$left), est = tfs$est_random, lo = tfs$lo_random, hi = tfs$hi_random, fit = tf)
  }
}

## ---- metasens opt-in: limitmeta / copas, added to sensitivity table only --
adjust_res <- list()
if (design != "single-arm" && length(adjust_req)) {
  if (!requireNamespace("metasens", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: --adjust requires the 'metasens' package; install.packages(\"metasens\").", call. = FALSE)
  }
  if ("limit" %in% adjust_req) {
    lm_fit <- tryCatch(metasens::limitmeta(fit), error = function(e) NULL)
    if (!is.null(lm_fit)) {
      est <- if (isTRUE(fs$ratio)) exp(lm_fit$TE.adjust) else lm_fit$TE.adjust
      z_lvl <- stats::qnorm(1 - (1 - level) / 2)   # D14: follows --level (was a hard-coded 1.96)
      lo <- if (isTRUE(fs$ratio)) exp(lm_fit$TE.adjust - z_lvl * lm_fit$seTE.adjust) else lm_fit$TE.adjust - z_lvl * lm_fit$seTE.adjust
      hi <- if (isTRUE(fs$ratio)) exp(lm_fit$TE.adjust + z_lvl * lm_fit$seTE.adjust) else lm_fit$TE.adjust + z_lvl * lm_fit$seTE.adjust
      adjust_res$limit <- list(est = est, lo = lo, hi = hi)
    }
  }
  if ("copas" %in% adjust_req) {
    cp_fit <- tryCatch(metasens::copas(fit), error = function(e) NULL)
    if (!is.null(cp_fit)) {
      ## $TE.slope/$lower.slope/$upper.slope are vectors, one entry per
      ## selection-probability level in copas()'s own diagnostic grid (9-11
      ## entries depending on the data) -- using $TE.slope directly as a
      ## scalar silently recycled that whole vector against a length-1
      ## `term`, producing one table/figure row per gamma level, all labelled
      ## identically "Copas selection model", with no CI (previously lo/hi
      ## were hard-coded NA_real_ regardless). $TE.adjust/$lower.adjust/
      ## $upper.adjust are the single number the package itself reports as
      ## "Adjusted estimate" in summary(copas(fit)) -- verified equal to
      ## TE.slope[1] on dat.bcg, with a real CI (lower/upper.adjust), which
      ## $TE.slope alone never carried.
      est <- if (isTRUE(fs$ratio)) exp(cp_fit$TE.adjust) else cp_fit$TE.adjust
      lo  <- if (isTRUE(fs$ratio)) exp(cp_fit$lower.adjust) else cp_fit$lower.adjust
      hi  <- if (isTRUE(fs$ratio)) exp(cp_fit$upper.adjust) else cp_fit$upper.adjust
      adjust_res$copas <- list(est = est, lo = lo, hi = hi)
    }
  }
}

## =================================================================== LOO ===
loo <- if (k >= 2) tryCatch(leave_one_out(fit), error = function(e) NULL) else NULL

## =============================================================== subgroup ==
subgroup_qb <- NA_real_; subgroup_qb_df <- NA_integer_; subgroup_qb_p <- NA_real_
subgroup_tbl <- NULL
if (length(subgroup_cols) && design != "single-arm") {
  subgroup_tbl <- subgroup_table(fit)
  subgroup_qb <- fit$Q.b.random %||% NA_real_
  subgroup_qb_df <- fit$df.Q.b.random %||% NA_integer_
  subgroup_qb_p <- fit$pval.Q.b.random %||% NA_real_
}

## ============================================================= meta-regr. ==
metareg_results <- list()
if (length(metareg_cols) && design != "single-arm") {
  for (cv in metareg_cols) {
    lbl <- .me_label(labels$covariates, cv)
    mr <- tryCatch(metareg_wrap(fit, cv), error = function(e) NULL)
    if (!is.null(mr)) {
      metareg_results[[cv]] <- list(coef = mr$coef, se = mr$se, qm = mr$qm, qm_df = mr$qm_df, qm_p = mr$qm_p,
                                    r2 = mr$r2, resid_i2 = mr$resid_i2, resid_tau2 = mr$resid_tau2,
                                    k = k, n_cov = 1, underpowered = (k / 1) < 10)
    }
  }
}

## ============================================================ single-arm ==
boundary <- NULL; pft_sens <- NULL; study_range <- NULL; prop_sens_tbl <- NULL
if (design == "single-arm") {
  boundary <- boundary_check(fit, raw)
  props <- raw$events / raw$n
  study_range <- list(min = min(props), max = max(props), median = stats::median(props))
  if (identical(prop_transform, "pft")) {
    harm_n <- harmonic_mean(raw$n)
    bt <- meta::backtransf(fit$TE.random, sm = "PFT", n = harm_n)
    pft_sens <- list(est = bt, lo = meta::backtransf(fit$lower.random, sm = "PFT", n = harm_n),
                     hi = meta::backtransf(fit$upper.random, sm = "PFT", n = harm_n), n_used = harm_n)
  }
  ## prop_transform_sensitivity table: GLMM / logit-IV / PFT / PAS side by side
  variants <- c("logit-glmm", "logit-iv", "pft", "pas")
  rows <- list()
  for (v in variants) {
    vf <- tryCatch(me_fit_prop(raw, transform = v, prediction_ok = FALSE, pi_method = pi_method, level = level), error = function(e) NULL)
    if (!is.null(vf)) {
      vfs <- fit_summary(vf)
      rows[[v]] <- data.frame(transform = v, estimate = 100 * vfs$est_random, ci_low = 100 * vfs$lo_random,
                              ci_high = 100 * vfs$hi_random, k = vfs$k, stringsAsFactors = FALSE)
    }
  }
  prop_sens_tbl <- do.call(rbind, rows)
  ## Label the scale explicitly in the column header itself: this table's
  ## numbers are on the PERCENTAGE scale (0-100, matching the draft's "%.1f%%"
  ## prose), while results.json/summary_estimates hold the same quantity as a
  ## fraction (0-1) -- e.g. 19.89 here vs 0.1989 there. Without a unit in the
  ## header the two looked like disagreeing numbers rather than the same
  ## number on two conventional scales (found in this module's own audit).
  names(prop_sens_tbl) <- c("transform", "estimate (%)", "ci_low (%)", "ci_high (%)", "k")
}

## ============================================================ absolute eff =
absolute_effect <- NULL
if (input == "binary-2x2" && measure %in% c("RR", "OR") && design != "single-arm") {
  baseline <- sum(raw$event_c, na.rm = TRUE) / sum(raw$n_c, na.rm = TRUE)
  ## The absolute-effect conversion (P2 sec 2.4) is defined for a RISK ratio:
  ## ARR = p0 * (1 - RR). For --measure OR the odds ratio must first be
  ## converted to the implied risk ratio AT THE OBSERVED CONTROL-GROUP RISK
  ## (RR = OR / (1 - p0*(1-OR))) before that formula applies -- treating OR
  ## and RR as interchangeable overstates the absolute benefit whenever the
  ## outcome is not rare (found in this module's own audit: an 8-trial
  ## worked example, control risk 30.0%, pooled OR 0.5009, gave a naive
  ## "149.5 fewer events per 1000" where the RR-converted number is "123.1
  ## fewer per 1000" -- matching the crude risk difference of 123.6/1000 in
  ## the same data; the naive OR-as-RR number was 21% too large).
  or_to_rr <- function(or, p0) or / (1 - p0 * (1 - or))
  rr_est <- if (identical(measure, "OR")) or_to_rr(fs$est_random, baseline) else fs$est_random
  rr_lo  <- if (identical(measure, "OR")) or_to_rr(fs$lo_random, baseline) else fs$lo_random
  rr_hi  <- if (identical(measure, "OR")) or_to_rr(fs$hi_random, baseline) else fs$hi_random
  arr <- function(rr) baseline * (1 - rr) * 1000
  a_est <- arr(rr_est); a_from_lo <- arr(rr_lo); a_from_hi <- arr(rr_hi)
  absolute_effect <- list(n = a_est, lo = min(a_from_lo, a_from_hi), hi = max(a_from_lo, a_from_hi),
                          baseline = baseline, direction = if (a_est >= 0) "fewer" else "more")
}

## =============================================================== metafor ==
i2_metafor <- NULL
if (design != "single-arm" && k >= 2) {
  mf <- tryCatch(metafor::rma(yi = fit$TE, sei = fit$seTE, method = toupper(tau2)), error = function(e) NULL)
  if (!is.null(mf)) i2_metafor <- as.numeric(mf$I2)
}

## missing labels encountered (soft ME-22, rob_column absence only per house
## rule -- every other missing label is a hard MS_MISSING_LABEL stop already
## raised at the point of use by .me_label()).
missing_labels_soft <- character(0)
rob_column_missing <- is.null(rob_col) || !(rob_col %in% names(raw))

## =================================================================== ctx ==
## consistency_fail is filled in for real BELOW (ME-20 requires results_list
## and the built drafts, both of which do not exist yet at this point) --
## build_qc(ctx) is deliberately called a second time, further down, once
## the real verdict is known; this first ctx/ctx-consumer pass supplies
## everything build_methods_draft()/build_results_draft()/build_legends_draft()
## need, none of which read ctx$consistency_fail or qc at all.
ctx <- list(
  design = design, input = input, measure = measure, labels = labels,
  fit = fit, fs = fs, k = k, k_all = k_all, dropped_studies = dropped_studies,
  null_value = null_value, n_total = n_total, n_events = n_events,
  rare = rare, peto_sens = peto_sens, hk_flag = hk_flag, hk = hk_sens, tau2 = tau2, tau_sens = tau_sens,
  bias = bias, trimfill = trimfill_res, adjust = adjust_res, loo = loo,
  subgroup_vars = subgroup_cols, subgroup_label = subgroup_label, subgroup_results = subgroup_tbl,
  subgroup_qb = subgroup_qb, subgroup_qb_df = subgroup_qb_df, subgroup_qb_p = subgroup_qb_p,
  metareg_vars = metareg_cols, metareg_results = metareg_results,
  boundary = boundary, pft_sens = pft_sens, study_range = study_range,
  pool_method = pool_method, prop_transform = prop_transform, zero_cell = zero_cell,   # D7/D14: text must follow the pooling method actually used
  glmm = glmm_flag, asym_flagged_studies = if (input == "generic") raw$study[!is.na(raw$asym) & raw$asym > 0.01] else character(0),
  ci_level_input = ci_level_input, ci_input_used = ci_input_used,
  singlearm_bias_requested = singlearm_bias_requested, singlearm_bias_cor = singlearm_bias_cor,
  invalid_rows = invalid_rows, report_both = report_both, absolute_effect = absolute_effect,
  i2_metafor = i2_metafor, missing_labels_soft = missing_labels_soft, rob_column_missing = rob_column_missing,
  fit_failed = fit_failed, consistency_fail = list(failed = FALSE),
  het_sentence = het_sentence_default)

## =============================================================== drafts ===
methods_lines <- build_methods_draft(ctx)
results_lines <- build_results_draft(ctx, NULL)
legends_lines <- build_legends_draft(ctx)

## ============================================================ results.json =
## Built HERE, before ME-20's consistency check, rather than at the very end
## as before -- the check needs a fully flattened results_list to compare
## draft/meta_results.md's numbers against, and MUST #23/P2 sec 13.5 also
## calls for results.json to "hold every number that reaches a table, figure
## or sentence", not just the primary headline numbers (previously it lacked
## the subgroup level estimates, the trim-and-fill estimate, per-study
## leave-one-out values, meta-regression SE, residual I2, and the
## absolute-effect numbers -- all of which DO reach draft/meta_results.md).
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("MS_MISSING_PACKAGE: jsonlite is required to write results.json; install.packages(\"jsonlite\").", call. = FALSE)
results_list <- list(
  design = design, input = input, measure = measure, k = k, k_all = k_all,
  n_total = n_total, n_events = n_events,
  estimate_random = fs$est_random, ci_low_random = fs$lo_random, ci_high_random = fs$hi_random, p_random = fs$p_random,
  estimate_common = fs$est_common, ci_low_common = fs$lo_common, ci_high_common = fs$hi_common, p_common = fs$p_common,
  i2 = fs$i2, i2_lo = fs$i2_lo, i2_hi = fs$i2_hi, tau2 = fs$tau2, q = fs$q, q_df = fs$q_df, q_p = fs$q_p,
  pi_lo = fs$pi_lo, pi_hi = fs$pi_hi, pi_reported = fs$pi_reported,
  rare = if (!is.null(rare)) list(rate = rare$rate, is_rare = rare$is_rare) else NULL,
  peto = if (!is.null(peto_sens)) list(est = peto_sens$est, lo = peto_sens$lo, hi = peto_sens$hi) else NULL,
  hk_sensitivity = if (!is.null(hk_sens)) list(ci_classic = hk_sens$ci_classic, ci_hk = hk_sens$ci_hk) else NULL,
  tau_sensitivity = if (!is.null(tau_sens)) list(reml = tau_sens$reml, pm = tau_sens$pm, dl = tau_sens$dl) else NULL,
  bias_default_p = bias$default_p %||% NA_real_,
  bias_all = if (!is.null(bias)) lapply(bias$all, function(x) list(statistic = x$statistic, p_value = x$p_value)) else NULL,
  trimfill = if (!is.null(trimfill_res)) list(k0 = trimfill_res$k0, est = trimfill_res$est, lo = trimfill_res$lo, hi = trimfill_res$hi) else NULL,
  adjust = if (length(adjust_res)) lapply(adjust_res, function(a) list(est = a$est, lo = a$lo, hi = a$hi)) else NULL,
  loo = if (!is.null(loo)) list(max_pct = loo$max_pct, driver_study = loo$driver_study, driver_est = loo$driver_est,
                                driver_lo = loo$driver_lo, driver_hi = loo$driver_hi, table = loo$table) else NULL,
  subgroup = if (!is.null(subgroup_tbl)) list(qb = subgroup_qb, qb_df = subgroup_qb_df, qb_p = subgroup_qb_p, levels = subgroup_tbl) else NULL,
  metareg = lapply(metareg_results, function(r) list(coef = r$coef, se = r$se, r2 = r$r2, qm_p = r$qm_p, resid_i2 = r$resid_i2, resid_tau2 = r$resid_tau2)),
  absolute_effect = if (!is.null(absolute_effect)) list(n = absolute_effect$n, lo = absolute_effect$lo, hi = absolute_effect$hi, baseline = absolute_effect$baseline) else NULL,
  boundary = if (!is.null(boundary)) list(n_boundary = boundary$n_boundary, k = boundary$k, min_prop = boundary$min_prop, max_prop = boundary$max_prop, ci_width = boundary$ci_width) else NULL,
  pft_sens = if (!is.null(pft_sens)) list(est = pft_sens$est, lo = pft_sens$lo, hi = pft_sens$hi) else NULL,
  study_range = study_range,
  prop_transform_sensitivity = if (!is.null(prop_sens_tbl)) prop_sens_tbl else NULL,
  i2_metafor = i2_metafor,
  loo_max_pct = loo$max_pct %||% NA_real_, loo_driver = loo$driver_study %||% NA_character_)

## ME-20 number self-consistency (P2 sec 13.5, MUST #23, project bottom line
## "number self-consistency"): scrape every decimal numeric token out of
## draft/meta_results.md and confirm each is traceable, within rounding
## tolerance, to a number this run actually computed (a flattened
## results_list, with the x100 percentage form generated automatically for
## every fraction-scale number, since P2 sec 11 prose routinely prints a
## fraction-scale ctx field as a percentage). A drafted number that cannot be
## traced back is exactly what this guardrail exists to catch -- previously
## `consistency_fail` was hard-coded to `list(failed = FALSE)` and never
## reassigned anywhere in the codebase, so ME-20 always read PASS regardless
## of what the draft actually said.
flat_numbers <- .me_flatten_numeric(results_list)
consistency <- check_number_consistency(results_lines, flat_numbers)
ctx$consistency_fail <- if (isTRUE(consistency$failed)) {
  list(failed = TRUE, slot = paste(sprintf("%.6g", consistency$unmatched), collapse = ", "),
       artifact = sprintf("draft/%s_results.md", prefix), a = "present in draft", b = "not found in results.json")
} else list(failed = FALSE)

qc <- build_qc(ctx)

## ============================================================= EARLY EXIT ==
## (mirrors the ME-21/fit_failed early exit above) -- ME-20 is one of only
## two checks that withhold the draft outright (SKILL.md "Step 4"). qc/
## provenance are still written so the run is auditable, but no tables,
## figures, results.json or draft files are produced from numbers that
## failed their own self-consistency check.
if (isTRUE(ctx$consistency_fail$failed)) {
  render_qc_md(qc, file.path(outdir, "qc", "warnings.md"))
  writeLines(enc2utf8(c(sprintf("consistency_check_failed: unmatched numeric token(s) in draft/%s_results.md: %s",
                                prefix, ctx$consistency_fail$slot))), file.path(outdir, "provenance", "session_info.txt"))
  stop(sprintf("MS_INTERNAL_ERROR: ME-20 number self-consistency check failed -- draft/%s_results.md contains numeric token(s) not traceable to results.json: %s. This is a builder bug, not a user input problem.",
               prefix, ctx$consistency_fail$slot), call. = FALSE)
}

## results_lines was already built above (build_results_draft() never reads
## its `qc` argument -- verified: qc/warnings.md-relevant facts reach the
## draft entirely through ctx, so the pre-ME-20 build and a rebuild with the
## final qc object are identical; not rebuilding avoids doing the work twice).
writeLines(enc2utf8(methods_lines), file.path(outdir, "draft", paste0(prefix, "_methods.md")), useBytes = TRUE)
writeLines(enc2utf8(results_lines), file.path(outdir, "draft", paste0(prefix, "_results.md")), useBytes = TRUE)
writeLines(enc2utf8(legends_lines), file.path(outdir, "draft", paste0(prefix, "_legends.md")), useBytes = TRUE)

## Draft text must never leak a raw input column name (MUST #22). Excludes
## this module's own fixed vocabulary (study/year/events/n/event_e/... and
## their canonical siblings) -- those are ordinary English words this
## module's OWN templates legitimately use ("the number of events and the
## number of participants"), not a leaked column name; the real risk this
## check guards against is an idiosyncratic user-chosen column name (or an
## unlabelled --subgroup/--metareg covariate column) reaching prose verbatim
## (caught in this module's own smoke testing: "events" false-positived
## against the templates' own prose before this allowlist was added).
.me_safe_vocab <- c("study", "year", "events", "n", "event_e", "n_e", "event_c", "n_c",
                    "mean_e", "sd_e", "mean_c", "sd_c", "effect", "ci_low", "ci_high",
                    "te", "se_te", "TE", "seTE", "asym")
## Also exempt any word that appears verbatim inside a user-SUPPLIED label
## value (outcome/group_e/group_c/exposure/covariates): a column named
## "era" legitimately triggers this check if its value leaks unlabelled,
## but a human-chosen label like "Study era" containing the English word
## "era" is not a leak -- it is exactly the labelled text MUST #22 asks for.
.me_label_words <- unique(unlist(strsplit(tolower(paste(c(
  labels$outcome, labels$group_e, labels$group_c, labels$exposure,
  unlist(labels$covariates)), collapse = " ")), "[^a-z0-9]+")))
## Scope the scan to columns this run actually CONSUMES as a covariate
## (--subgroup/--metareg/--rob-column). No other input column is ever
## interpolated into prose -- the templates only ever emit resolved labels
## (.me_label()) or this module's own fixed vocabulary -- so scanning every
## column in --data against every draft sentence produced false positives
## whenever an unrelated, UNUSED column happened to share an ordinary
## English word with the module's own template text (found in this module's
## own audit: an unused `region` column false-positived against the
## contour-funnel legend's "the non-significant (white) region", and fired
## even with no --subgroup/--metareg at all, i.e. the column was never read
## for anything). Figure text is not scanned here (a .md text search cannot
## see inside a PNG); the corresponding figure-side leak is closed at the
## source by passing the resolved label into meta::forest() directly rather
## than letting it fall back to the raw column name (see me_forest_save()
## call sites below).
used_cov_cols <- unique(c(subgroup_cols, metareg_cols, rob_col))
raw_colnames <- intersect(used_cov_cols, names(raw))
raw_colnames <- setdiff(raw_colnames, .me_safe_vocab)
raw_colnames <- raw_colnames[!tolower(raw_colnames) %in% .me_label_words]
all_draft_text <- paste(c(methods_lines, results_lines, legends_lines), collapse = "\n")
leaked <- raw_colnames[vapply(raw_colnames, function(cn) grepl(paste0("\\b", cn, "\\b"), all_draft_text, fixed = FALSE), logical(1))]
if (length(leaked)) {
  stop(sprintf("MS_MISSING_LABEL: raw column name(s) leaked into reader-facing draft text: %s. This is a builder bug, not a user input problem.",
               paste(leaked, collapse = ", ")), call. = FALSE)
}

## ================================================================ tables ==
et <- new_effect_table()
et <- add_effect_rows(et, term = labels$outcome, analysis_id = if (design == "single-arm" && identical(prop_transform, "logit-glmm")) "primary_random_glmm" else if (design == "single-arm") sprintf("primary_random_%s", gsub("-", "_", prop_transform)) else sprintf("primary_random_%s", tau2),
                      effect_type = if (design == "single-arm") "prevalence" else switch(measure, RR="RR", OR="OR", RD="risk", HR="HR", IRR="IRR", MD="mean_diff", SMD="SMD", ROM="other", "other"),
                      estimate = fs$est_random %||% fs$est_common, ci_low = fs$lo_random %||% fs$lo_common,
                      ci_high = fs$hi_random %||% fs$hi_common, p_value = fs$p_random %||% fs$p_common,
                      n_unweighted = as.integer(n_total %||% NA_integer_), n_events = as.integer(n_events %||% NA_integer_),
                      weighted = FALSE, model_spec_hash = model_spec_hash(design, input, measure, tau2, pool_method, zero_cell, prop_transform),
                      notes = sprintf("k = %d (of %d); I-squared = %.1f%%; tau-squared = %.4g", k, k_all, fs$i2, fs$tau2 %||% NA_real_))
for (i in seq_len(nrow(raw))) {
  if (design != "single-arm" && fit$studlab[i] %in% dropped_studies) next
  if (design == "single-arm") {
    st_est <- raw$events[i] / raw$n[i]
    st_lo <- NA_real_; st_hi <- NA_real_  # exact (Clopper-Pearson) study CIs live on the forest plot, not duplicated here
    st_n <- as.integer(raw$n[i])
  } else {
    bt1 <- function(x) if (isTRUE(fs$ratio)) exp(x) else x
    st_est <- bt1(fit$TE[i]); st_lo <- bt1(fit$lower[i]); st_hi <- bt1(fit$upper[i])
    st_n <- as.integer(sum(c(raw$n_e[i], raw$n_c[i], raw$n[i]), na.rm = TRUE))
  }
  et <- add_effect_rows(et, term = raw$study[i], analysis_id = "study_level",
                        effect_type = if (design == "single-arm") "prevalence" else switch(measure, RR="RR", OR="OR", RD="risk", HR="HR", IRR="IRR", MD="mean_diff", SMD="SMD", ROM="other", "other"),
                        estimate = st_est, ci_low = st_lo, ci_high = st_hi, n_unweighted = st_n,
                        weighted = FALSE, validate = FALSE)
}
ms_flow_counts(nrow(raw), fs$k, "study_set", unit = "study extraction rows")
ms_flow_effects(et, if (input %in% c("binary-2x2", "continuous")) sum(raw$n_e + raw$n_c, na.rm = TRUE)
                else if ("n" %in% names(raw)) sum(raw$n, na.rm = TRUE) else NA_real_,
                "participants in supplied study aggregates")
utils::write.csv(et, file.path(outdir, "tables", "effect_table.csv"), row.names = FALSE)
ev <- validate_effect_table(et)
if (!isTRUE(ev$ok)) msg("[warn] effect_table.csv did not pass validate_effect_table(): %s", paste(ev$errors, collapse = "; "))

## Table 1: study characteristics. Column headers use the user's OWN
## --group-e/--group-c labels (falling back to "exposed"/"comparator" only
## when generic input has none) instead of the fixed generic words this
## table used unconditionally before (a run with --group-e "BCG vaccine"
## --group-c "No vaccine" still read "Events/Total, exposed" here).
ge <- labels$group_e %||% "exposed"; gc_ <- labels$group_c %||% "comparator"
study_tbl <- if (design == "single-arm") {
  setNames(data.frame(raw$study, raw$events, raw$n, sprintf("%.1f", 100 * raw$events / raw$n), stringsAsFactors = FALSE),
           c("Study", "Events", "N", "Proportion (%)"))
} else if (input == "binary-2x2") {
  setNames(data.frame(raw$study, if ("year" %in% names(raw)) raw$year else NA,
                      sprintf("%s/%s", raw$event_e, raw$n_e), sprintf("%s/%s", raw$event_c, raw$n_c),
                      stringsAsFactors = FALSE),
           c("Study", "Year", sprintf("Events/Total, %s", ge), sprintf("Events/Total, %s", gc_)))
} else if (input == "continuous") {
  setNames(data.frame(raw$study, if ("year" %in% names(raw)) raw$year else NA,
                      raw$n_e, sprintf("%.3g (%.3g)", raw$mean_e, raw$sd_e),
                      raw$n_c, sprintf("%.3g (%.3g)", raw$mean_c, raw$sd_c),
                      stringsAsFactors = FALSE),
           c("Study", "Year", sprintf("N, %s", ge), sprintf("Mean (SD), %s", ge),
             sprintf("N, %s", gc_), sprintf("Mean (SD), %s", gc_)))
} else {
  setNames(data.frame(raw$study, if ("year" %in% names(raw)) raw$year else NA,
                      raw$effect %||% exp(raw$TE), raw$ci_low %||% NA, raw$ci_high %||% NA,
                      stringsAsFactors = FALSE),
           c("Study", "Year", "Effect", "CI low", "CI high"))
}
## --rob-column, when supplied and actually present in --data, is shown as
## its own column -- previously collected (rob_column_missing) but never
## rendered anywhere, so a user who DID supply --rob-column still got no
## risk-of-bias column in the one table that should carry it.
if (!isTRUE(rob_column_missing)) study_tbl[["Risk of bias"]] <- as.character(raw[[rob_col]])
render_md_table(study_tbl, title = "Table 1. Characteristics of included studies",
                path = file.path(outdir, "tables", "study_characteristics.md"))
utils::write.csv(study_tbl, file.path(outdir, "tables", "study_characteristics.csv"), row.names = FALSE)

## Table 2: summary estimates (reuses et's primary row)
et_primary <- et[et$analysis_id != "study_level" & !grepl("^subgroup", et$analysis_id), , drop = FALSE]
render_effect_table_md(et_primary, title = "Table 2. Summary estimate and heterogeneity", digits = 4,
                       reader_facing = TRUE, path = file.path(outdir, "tables", "summary_estimates.md"))
utils::write.csv(et_primary, file.path(outdir, "tables", "summary_estimates.csv"), row.names = FALSE)

## Table 4 / sensitivity_overview data: Primary / PM / DL / HK / common / Peto / trimfill
sens_rows <- list()
add_sens <- function(label, est, lo, hi, k_row = k) {
  sens_rows[[label]] <<- data.frame(term = label, analysis_id = "sensitivity", effect_type = et_primary$effect_type[1],
                                    estimate = est, ci_low = lo, ci_high = hi, n_unweighted = as.integer(n_total %||% NA_integer_),
                                    weighted = FALSE, k = as.integer(k_row), stringsAsFactors = FALSE)
}
## The Primary row's method description is read back off the FITTED OBJECT
## (fs$method_tau/fs$method_random_ci), not the CLI's --tau2/--hk flags --
## those two do not even apply to single-arm GLMM fits (me_fit_prop() always
## uses method.tau="ML" for the GLMM default and method.random.ci="classic",
## ignoring --tau2/--hk entirely), so labelling every single-arm run
## "REML, Wald" from the unused CLI defaults contradicted the Methods
## draft's own "estimated by maximum likelihood" sentence in the same run
## (found in this module's own audit).
primary_tau_lbl <- toupper(fs$method_tau %||% tau2)
primary_ci_lbl <- if (identical(fs$method_random_ci, "HK")) "HK" else "Wald"
add_sens(sprintf("Primary (random effects, %s, %s)", primary_tau_lbl, primary_ci_lbl), fs$est_random, fs$lo_random, fs$hi_random)
if (!is.null(tau_sens)) { add_sens("Paule-Mandel tau2", tau_sens$pm$est, tau_sens$pm$lo, tau_sens$pm$hi); add_sens("DerSimonian-Laird tau2", tau_sens$dl$est, tau_sens$dl$lo, tau_sens$dl$hi) }
## The Hartung-Knapp adjustment changes only the CONFIDENCE INTERVAL method,
## never the point estimate -- the row's estimate is always fs$est_random
## regardless of which CI method (classic/HK) the primary analysis used.
## Previously this was NA_real_ whenever hk_flag was FALSE (i.e. on every
## run that did not pass --hk, which is the default), producing a table row
## and a sensitivity-overview figure row with an interval but no point
## estimate to draw it from (rendered as a bare "Reference" by the shared
## forest preset, which treats a missing estimate as a reference category).
if (!is.null(hk_sens)) add_sens("Hartung-Knapp CI", fs$est_random, hk_sens$ci_hk[1], hk_sens$ci_hk[2])
## D14: the label names the pooling method actually used (not always Mantel-Haenszel).
if (design != "single-arm" && !is.na(fs$est_common)) add_sens(sprintf("Common effect (%s)", me_common_label(input, pool_method)), fs$est_common, fs$lo_common, fs$hi_common)
if (!is.null(peto_sens)) add_sens("Peto odds ratio (rare events)", peto_sens$est, peto_sens$lo, peto_sens$hi)
if (!is.null(trimfill_res)) add_sens("Trim-and-fill adjusted (sensitivity only)", trimfill_res$est, trimfill_res$lo, trimfill_res$hi, k_row = k + trimfill_res$k0)
if (!is.null(adjust_res$limit)) add_sens("Limit meta-analysis (Rucker)", adjust_res$limit$est, adjust_res$limit$lo, adjust_res$limit$hi)
if (!is.null(adjust_res$copas)) add_sens("Copas selection model", adjust_res$copas$est, adjust_res$copas$lo, adjust_res$copas$hi)
sens_tbl_display <- do.call(rbind, sens_rows)
sens_tbl_display$change_pct <- 100 * abs(sens_tbl_display$estimate - fs$est_random) / abs(fs$est_random)
## The reader-facing .md gets a clean subset (spec sec 11.7 shells: an
## analysis label, a study count, the estimate+CI, percent change from
## primary) instead of dumping effect_table's own internal machinery
## columns (analysis_id -- literally "sensitivity" on every single row,
## carrying no information -- effect_type, n_unweighted, weighted) straight
## into a deliverable table (found in this module's own audit). The full
## internal schema is kept in the .csv for programmatic/audit consumers.
sens_tbl_md <- data.frame(Analysis = sens_tbl_display$term, `Studies (k)` = sens_tbl_display$k,
                          Estimate = sprintf("%.4g", sens_tbl_display$estimate),
                          `95% CI` = mapply(fmt_ci, sens_tbl_display$ci_low, sens_tbl_display$ci_high),
                          `Change from primary (%)` = sprintf("%.1f", sens_tbl_display$change_pct),
                          check.names = FALSE)
render_md_table(sens_tbl_md, title = "Technical supplement. Sensitivity analyses", path = file.path(outdir, "qc", "sensitivity.md"))
utils::write.csv(sens_tbl_display, file.path(outdir, "qc", "sensitivity.csv"), row.names = FALSE)

## Technical supplement: all small-study-effect tests (conditional, k>=10).
## Only the pre-specified test belongs in reader-facing prose.
if (!is.null(bias) && isTRUE(bias$k_ok)) {
  b_all <- bias$all
  b_tbl <- do.call(rbind, lapply(names(b_all), function(nm) {
    x <- b_all[[nm]]
    data.frame(Test = nm, Statistic = if (is.na(x$statistic)) NA else sprintf("%.4g", x$statistic),
              df = NA, `P value` = if (is.null(x$p_value) || is.na(x$p_value)) "not estimable" else fmt_p(x$p_value, style = "bare"),
              `Pre-specified?` = ifelse(nm == bias$default_name, "yes", "no"), check.names = FALSE)
  }))
  render_md_table(b_tbl, title = "Technical supplement. Small-study effects (all nine tests; only the pre-specified test is used in prose)",
                  path = file.path(outdir, "qc", "small_study_effects.md"))
  utils::write.csv(b_tbl, file.path(outdir, "qc", "small_study_effects.csv"), row.names = FALSE)
}

## Table 6: leave-one-out
if (!is.null(loo)) {
  loo_md <- if (identical(design, "single-arm")) {
    data.frame(Study = loo$table$study,
               `Pooled proportion (%)` = sprintf("%.1f", 100 * loo$table$estimate),
               `95% CI` = mapply(function(lo, hi) fmt_ci(100 * lo, 100 * hi), loo$table$ci_low, loo$table$ci_high),
               `Change from primary (%)` = sprintf("%+.1f", 100 * (loo$table$estimate - fs$est_random)),
               check.names = FALSE)
  } else loo$table
  render_md_table(loo_md, title = sprintf("Table 6. Leave-one-out sensitivity (max relative change %.1f%%, driver: %s)", loo$max_pct, loo$driver_study),
                  path = file.path(outdir, "tables", "leave_one_out.md"))
  utils::write.csv(loo$table, file.path(outdir, "tables", "leave_one_out.csv"), row.names = FALSE)
}

## Table 7: metaregression (conditional)
if (length(metareg_results)) {
  mr_tbl <- do.call(rbind, lapply(names(metareg_results), function(nm) {
    r <- metareg_results[[nm]]
    data.frame(covariate = nm, coef = r$coef, se = r$se, QM = r$qm, QM_df = r$qm_df, QM_p = r$qm_p,
              R2 = r$r2, resid_I2 = r$resid_i2, resid_tau2 = r$resid_tau2, stringsAsFactors = FALSE)
  }))
  if (any(mr_tbl$R2 > 100, na.rm = TRUE)) stop("MS_INTERNAL_ERROR: metareg R2 > 100 detected (must never happen, MUST #11).", call. = FALSE)
  render_md_table(mr_tbl, title = "Table 7. Meta-regression", path = file.path(outdir, "tables", "metaregression.md"))
  utils::write.csv(mr_tbl, file.path(outdir, "tables", "metaregression.csv"), row.names = FALSE)
}

## Technical supplement: rare-event sensitivity (conditional)
if (!is.null(rare) && isTRUE(rare$is_rare)) {
  ## GLMM, like Peto above, is odds-ratio-only in meta 8.5.0 for metabin();
  ## force sm="OR" regardless of --measure and label the row accordingly
  ## (see the peto_fit comment above for the full repro).
  glmm_re <- tryCatch(me_fit_binary(raw, measure = "OR", pool_method = "glmm", tau2 = "reml", hk = FALSE,
                                    prediction_ok = FALSE, pi_method = pi_method, level = level, zero_cell = "none"), error = function(e) NULL)
  re_rows <- list(
    data.frame(method = if (identical(pool_method, "mh") && identical(zero_cell, "none")) "MH, no correction" else sprintf("Primary common effect (%s)", me_common_label(input, pool_method)),   # D14
               estimate = fs$est_common, ci_low = fs$lo_common, ci_high = fs$hi_common, stringsAsFactors = FALSE))
  if (exists("addhalf_fit") && !is.null(addhalf_fit)) {
    af <- fit_summary(addhalf_fit)
    re_rows$addhalf <- data.frame(method = "MH, 0.5 continuity correction", estimate = af$est_common, ci_low = af$lo_common, ci_high = af$hi_common, stringsAsFactors = FALSE)
  }
  if (!is.null(peto_sens)) re_rows$peto <- data.frame(method = "Peto odds ratio", estimate = peto_sens$est, ci_low = peto_sens$lo, ci_high = peto_sens$hi, stringsAsFactors = FALSE)
  if (!is.null(glmm_re)) { gfs <- fit_summary(glmm_re); re_rows$glmm <- data.frame(method = "GLMM odds ratio", estimate = gfs$est_random, ci_low = gfs$lo_random, ci_high = gfs$hi_random, stringsAsFactors = FALSE) }
  re_tbl <- do.call(rbind, re_rows)
  scale_note <- if (!identical(measure, "OR")) sprintf(" Peto's method and the GLMM are odds-ratio-only regardless of --measure; those two rows are on the odds-ratio scale even though the primary analysis (--measure %s) is not.", measure) else ""
  render_md_table(re_tbl, title = sprintf("Technical supplement. Rare-event sensitivity (overall event rate %.2f%%)", 100 * rare$rate),
                  footnote = sprintf("Bradburn preconditions: group-size imbalance %s; extreme common-effect estimate %s.%s",
                                     if (rare$imbalanced) "present" else "absent", if (rare$extreme_effect) "present" else "absent", scale_note),
                  path = file.path(outdir, "qc", "rare_event_sensitivity.md"))
  utils::write.csv(re_tbl, file.path(outdir, "qc", "rare_event_sensitivity.csv"), row.names = FALSE)
}

## Table 9: prop_transform_sensitivity (conditional, single-arm)
if (!is.null(prop_sens_tbl)) {
  render_md_table(prop_sens_tbl, title = "Table 9. Proportion-transform sensitivity (GLMM / logit-IV / PFT / PAS)",
                  footnote = "PFT back-transformation depends on the sample size substituted at the final step; see qc/ for the harmonic/arithmetic/min/max demonstration.",
                  path = file.path(outdir, "tables", "prop_transform_sensitivity.md"))
  utils::write.csv(prop_sens_tbl, file.path(outdir, "tables", "prop_transform_sensitivity.csv"), row.names = FALSE)
  if (identical(prop_transform, "pft")) {
    pft_fit <- me_fit_prop(raw, transform = "pft", prediction_ok = FALSE, pi_method = pi_method, level = level)
    ptbl <- pft_backtransform_table(pft_fit, raw$n)
    utils::write.csv(ptbl, file.path(outdir, "qc", "pft_n_dependence.csv"), row.names = FALSE)
  }
}

## Table 3: subgroup (conditional)
if (!is.null(subgroup_tbl)) {
  subgroup_md <- data.frame(
    `Subgroup level` = subgroup_tbl$level,
    `Studies (k)` = subgroup_tbl$k,
    `Effect (95% CI)` = mapply(function(est, lo, hi) sprintf("%.4g (%s)", est, fmt_ci(lo, hi)),
                                                     subgroup_tbl$estimate, subgroup_tbl$ci_low, subgroup_tbl$ci_high),
    `I-squared` = sprintf("%.1f%%", subgroup_tbl$i2),
    `Tau-squared` = sprintf("%.4g", subgroup_tbl$tau2),
    check.names = FALSE)
  names(subgroup_md)[3] <- sprintf("%s (95%% CI)", measure)
  render_md_table(subgroup_md, title = sprintf("Table 3. Subgroup analyses by %s", subgroup_label),
                  footnote = sprintf("Test for subgroup differences (random effects): Q = %.2f, df = %s, %s. Shared between-subgroup variance: %s.",
                                     subgroup_qb, as.character(subgroup_qb_df), fmt_p(subgroup_qb_p, style = "full"), if (tau_common) "yes" else "no"),
                  path = file.path(outdir, "tables", "subgroup.md"))
  utils::write.csv(subgroup_tbl, file.path(outdir, "tables", "subgroup.csv"), row.names = FALSE)
}

## Cumulative meta-analysis (opt-in, ME-R18)
if (cumulative_on && design != "single-arm" && k >= 2) {
  sortv <- if ("year" %in% names(raw)) raw$year[!raw$study %in% dropped_studies] else seq_len(k)
  ct <- cumulative_table(fit, sortvar = sortv)
  render_md_table(ct, title = "Table 10. Cumulative meta-analysis", path = file.path(outdir, "tables", "cumulative.md"))
  utils::write.csv(ct, file.path(outdir, "tables", "cumulative.csv"), row.names = FALSE)
}

## ================================================================ figures =
fig_dir <- file.path(outdir, "figures")

## fit_main: forest_main.png must show ONE pooled analysis, not the subgroup
## breakdown (that is forest_subgroup.png's job). Passing subgroup=FALSE to
## meta::forest() was tried and does NOT suppress the breakdown (verified
## directly: forest_main.png and forest_subgroup.png stayed identical in
## structure, differing only in which subgroup.name was supplied) -- the
## reliable way to get a plot with no subgroup structure at all is to refit
## without subgroup= in the first place, exactly as bias_fit does above for
## the same underlying reason (subgroup= is baked into the fitted object,
## not a display-only toggle). The refit matches the primary fit's other
## settings (including whether a prediction interval was computed) so the
## bottom "Random effects model"/"Prediction interval" rows read identically
## to the primary numbers everywhere else in this run's output.
fit_main <- fit
if (design != "single-arm" && length(subgroup_cols)) {
  fit_main <- tryCatch({
    if (input == "binary-2x2") me_fit_binary(raw, measure = measure, pool_method = pool_method, tau2 = tau2, hk = hk_flag,
                  prediction_ok = isTRUE(fs$pi_reported), pi_method = pi_method, level = level, zero_cell = zero_cell)
    else if (input == "continuous") me_fit_continuous(raw, measure = measure, tau2 = tau2, hk = hk_flag, prediction_ok = isTRUE(fs$pi_reported), pi_method = pi_method, level = level)
    else me_fit_generic(raw, measure = measure, tau2 = tau2, hk = hk_flag, prediction_ok = isTRUE(fs$pi_reported), pi_method = pi_method, level = level)
  }, error = function(e) fit)
}

## Group labels are passed straight into meta::forest() rather than left to
## fall back to the package's own "Experimental"/"Control" defaults (spec
## judge-rubric sec 2-2 names exactly this as a FAIL-level figure defect).
.me_fs_label_args <- function(arm_columns = TRUE) {
  a <- list()
  if (!is.null(labels$group_e)) a$label.e <- labels$group_e
  if (!is.null(labels$group_c)) a$label.c <- labels$group_c
  if (isTRUE(arm_columns) && input == "binary-2x2" && !is.null(labels$group_e) && !is.null(labels$group_c)) {
    ## Arm names go INTO the per-column headers (two-line "Arm<newline>Events") so
    ## meta::forest() sizes every column to its own header and two long arm
    ## names can never overlap (the spanning label.e/label.c headers did,
    ## 2026-08-22 figure audit). label.e/label.c are therefore blanked.
    a$label.e <- ""
    a$label.c <- ""
    a$leftcols <- c("studlab", "event.e", "n.e", "event.c", "n.c")
    a$leftlabs <- c("Study", paste0(labels$group_e, "\nEvents"), paste0(labels$group_e, "\nTotal"),
                    paste0(labels$group_c, "\nEvents"), paste0(labels$group_c, "\nTotal"))
    a$label.left <- sprintf("Favours [%s]", labels$group_e)
    a$label.right <- sprintf("Favours [%s]", labels$group_c)
    a$bottom.lr <- TRUE
  }
  ## Extra blank rows below the pooled diamond so the heterogeneity line and
  ## the axis tick labels never collide (seen in the 2026-08-22 figure audit).
  a$addrows.below.overall <- 2
  a$label.tau2 <- "tau-squared"
  a$label.I2 <- "I-squared"
  a$smlab <- sprintf("%s (95%% CI)", .me_measure_long(measure))
  a$xlab <- if (exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
    sprintf("%s (95%% CI)", .me_measure_long(measure)) else
    sprintf("Solid line: %s = %s; dashed line: Overall %s", measure,
            format(null_value), measure)
  a
}

if (design == "single-arm") {
  rightcols_singlearm <- if (isTRUE(glmm_flag)) c("effect", "ci") else c("effect", "ci", "w.random")
  ## rightlabs must be given explicitly: meta's own default header for the
  ## "effect" column on a metaprop object is "Events", which is wrong here --
  ## the column holds the back-transformed pooled/study PROPORTION (percent,
  ## via pscale=100), not an event count (the event count is already shown,
  ## correctly, in the "Cases" leftcol). Verified on real output: the numbers
  ## under "Events" were 19.17/21.43/... i.e. percentages, not counts.
  rightlabs_singlearm <- if (isTRUE(glmm_flag)) c("Prevalence (%)", "95% CI") else c("Prevalence (%)", "95% CI", "Weight")
  ## prediction = fs$pi_reported (not left at the fit's own default): the
  ## k>=5 gate above (MUST #5) already turns fs$pi_reported off for k<5, but
  ## `fit` itself still carries whatever prediction=TRUE/FALSE was passed at
  ## fit time (before k was known) -- without this override the FIGURE would
  ## still draw a PI bar for a k<5 synthesis even though the draft text
  ## correctly withholds it.
  me_forest_save(fit, file.path(fig_dir, "forest_singlearm.png"),
                 pscale = 100, xlab = "Prevalence (%)", smlab = "Prevalence (%)",
                 leftcols = c("studlab", "event", "n"), leftlabs = c("Study", "Cases", "Total"),
                 rightcols = rightcols_singlearm, rightlabs = rightlabs_singlearm,
                 common = FALSE, hetstat = FALSE, text.addline1 = het_lines_fig$text.addline1, text.addline2 = het_lines_fig$text.addline2,
                 prediction = isTRUE(fs$pi_reported))
} else {
  rightcols_main <- if (isTRUE(glmm_flag)) c("effect", "ci") else c("effect", "ci", "w.random")
  ## forest_main.png: the primary analysis figure, collapsed to one overall
  ## estimate (subgroup=FALSE) even when --subgroup was used -- the subgroup
  ## breakdown gets its OWN figure below. Previously both files were built
  ## from the identical call (fit already carries subgroup= baked in, and
  ## forest() shows the breakdown by default), so with the common default
  ## (--report random, i.e. common=FALSE for both) the two PNGs came out
  ## byte-identical. `prediction = fs$pi_reported` re-applies the k>=5 gate
  ## at figure time (see the comment on the singlearm branch above).
  do.call(me_forest_save, c(list(fit_main, file.path(fig_dir, "forest_main.png"), common = report_both,
                                 rightcols = rightcols_main, hetstat = FALSE,
                                 text.random = "Overall (95% CI)",
                                 prediction = isTRUE(fs$pi_reported)),
                            het_lines_fig, .me_fs_label_args()))
  if (!is.null(subgroup_tbl)) {
    ## forest_subgroup.png: the subgroup breakdown, with the user-supplied
    ## subgroup label (subgroup.name) instead of the raw column name, so the
    ## banner reads "WHO region = High latitude" rather than
    ## "region = High latitude" (the raw-column-name leak judge-rubric
    ## sec 2-2 flags -- this is the figure-side half of the fix; the
    ## draft-text-side half is the narrowed leak scan above).
    do.call(me_forest_save, c(list(fit, file.path(fig_dir, "forest_subgroup.png"), common = FALSE,
                                   rightcols = rightcols_main, hetstat = FALSE,
                                   text.random = "Overall (95% CI)", text.random.w = "Subtotal (95% CI)",
                                   subgroup.hetstat = TRUE, test.subgroup = TRUE, subgroup = TRUE,
                                   subgroup.name = subgroup_label, prediction = isTRUE(fs$pi_reported)),
                              .me_fs_label_args()))
  }
}

## funnel_contour (pairwise only, always drawn). The x-axis label names the
## actual measure being pooled ("Log risk ratio", "Risk difference", ...)
## rather than the generic placeholder "Log effect"/"Effect" the module
## previously always printed regardless of --measure (spec sec 9.3 example is
## measure-specific: xlab = "Log risk ratio").
.me_funnel_xlab <- function(measure, ratio) {
  long <- .me_measure_long(measure)
  long <- paste0(toupper(substr(long, 1, 1)), substr(long, 2, nchar(long)))
  if (isTRUE(ratio)) sprintf("Log %s", tolower(long)) else long
}
## Every figure gets a PDF twin alongside its PNG (spec sec 12/13.2 lists
## {png,pdf} for every figure; previously no figure in this module had one).
## .me_png()'s own expr= argument is unevaluated (force()'d once, inside
## whichever device wrapper receives it), so the same plotting call written
## again at the .me_pdf() call site is simply evaluated a second time against
## a fresh PDF device -- there is no shared/cached state to worry about here,
## every one of these calls is a deterministic re-draw from the same fitted
## object.
if (design != "single-arm") {
  funnel_xlab <- .me_funnel_xlab(measure, fs$ratio)
  if(ms_content_p1_active() && "outcome" %in% names(.ms_content_state$meta)) funnel_xlab <- paste(funnel_xlab,ms_content_label("outcome"),sep="\n")
  .me_funnel_contour_expr <- function() {
    meta::funnel(fit, type = "contour", contour.levels = c(0.9, 0.95, 0.99),
                col.contour = c("gray88", "gray78", "gray66"), backtransf = FALSE,
                xlab = funnel_xlab, ylab = "Standard error", common = FALSE, lty.random = 3)
    graphics::legend("bottomleft", c("p > 0.10", "0.05 < p < 0.10", "0.01 < p < 0.05", "p < 0.01"),
                     fill = c("white", "gray88", "gray78", "gray66"), bty = "n", cex = 0.75, bg = "white")
    graphics::legend("topright", c("Pooled effect", "Pseudo-funnel limits"), lty = c(3, 3),
                     col = "black", bty = "n", cex = 0.75, bg = "white")
  }
  if(ms_content_p1_active()) {
    attr(.me_funnel_contour_expr,"content_variables") <- intersect("outcome",names(.ms_content_state$meta))
    attr(.me_funnel_contour_expr,"content_title") <- "";attr(.me_funnel_contour_expr,"content_caption") <- ""
    attr(.me_funnel_contour_expr,"content_reference") <- "The pooled-effect reference and funnel diagnostic limits are displayed; pseudo-funnel boundaries are not effect confidence intervals."
    ms_content_base_save(file.path(fig_dir,"funnel_contour.png"),file.path(fig_dir,"funnel_contour.pdf"),.me_funnel_contour_expr,width=7,height=6)
  } else {
  .me_png(file.path(fig_dir, "funnel_contour.png"), w = 7, h = 6, expr = .me_funnel_contour_expr())
  .me_pdf(file.path(fig_dir, "funnel_contour.pdf"), w = 7, h = 6, expr = .me_funnel_contour_expr())
  }
  if (!is.null(trimfill_res)) {
    .me_funnel_trimfill_expr <- function() {
      meta::funnel(trimfill_res$fit, backtransf = FALSE, xlab = funnel_xlab, ylab = "Standard error",
                   lty.random = 3)
      graphics::abline(v = fit$TE.random, lty = 2, col = "black")
      graphics::legend("bottomleft",
                       c("Observed studies", sprintf("Imputed studies (n = %d)", trimfill_res$k0),
                         "Original pooled effect", "Trim-and-fill adjusted effect"),
                       pch = c(21, 1, NA, NA), pt.bg = c("darkgray", NA, NA, NA),
                       lty = c(NA, NA, 2, 3), col = "black", bty = "n", cex = 0.75, bg = "white")
    }
    if(ms_content_p1_active()) {
      attr(.me_funnel_trimfill_expr,"content_variables") <- intersect("outcome",names(.ms_content_state$meta))
      attr(.me_funnel_trimfill_expr,"content_title") <- "";attr(.me_funnel_trimfill_expr,"content_caption") <- ""
      attr(.me_funnel_trimfill_expr,"content_reference") <- "The pooled-effect reference and funnel diagnostic limits are displayed; pseudo-funnel boundaries are not effect confidence intervals."
      ms_content_base_save(file.path(fig_dir,"funnel_trimfill.png"),file.path(fig_dir,"funnel_trimfill.pdf"),.me_funnel_trimfill_expr,width=7,height=6)
    } else {
    .me_png(file.path(fig_dir, "funnel_trimfill.png"), w = 7, h = 6, expr = .me_funnel_trimfill_expr())
    .me_pdf(file.path(fig_dir, "funnel_trimfill.pdf"), w = 7, h = 6, expr = .me_funnel_trimfill_expr())
    }
  }
}

## forest_loo
if (!is.null(loo) && design != "single-arm") {
  loo_raw <- meta::metainf(fit, pooled = "random")
  do.call(me_forest_save, c(list(loo_raw, file.path(fig_dir, "forest_loo.png"),
                                 text.random = "Overall (95% CI)"), .me_fs_label_args(arm_columns = FALSE)))
}

## bubble_<covariate>
for (nm in names(metareg_results)) {
  mr_fit <- meta::metareg(fit, stats::as.formula(paste("~", nm)))
  .me_bubble_expr <- function() {
    if(ms_content_p1_active()) graphics::par(mar=c(5,7,3,2))
    meta::bubble(mr_fit,
    xlab=if(ms_content_p1_active()) ms_content_label(nm) else .me_label(labels$covariates,nm),
    ylab=if(ms_content_p1_active()) paste(sprintf("%s (log scale)",measure),ms_content_label("outcome"),sep="\n") else sprintf("%s (log scale)",measure))
  }
  if(ms_content_p1_active()) {
    attr(.me_bubble_expr,"content_variables") <- intersect(c(nm,"outcome"),names(.ms_content_state$meta))
    attr(.me_bubble_expr,"content_title") <- "";attr(.me_bubble_expr,"content_caption") <- ""
    attr(.me_bubble_expr,"content_reference") <- "The existing meta-regression line is a diagnostic across the observed covariate range; this draw has no bound effect interval."
    ms_content_base_save(file.path(fig_dir,sprintf("bubble_%s.png",nm)),file.path(fig_dir,sprintf("bubble_%s.pdf",nm)),.me_bubble_expr,width=7,height=5)
  } else {
    .me_png(file.path(fig_dir,sprintf("bubble_%s.png",nm)),w=7,h=5,expr=.me_bubble_expr())
    .me_pdf(file.path(fig_dir,sprintf("bubble_%s.pdf",nm)),w=7,h=5,expr=.me_bubble_expr())
  }
}

## sensitivity_overview. Previously built via _shared/forest.R's
## forest_plot(preset="subgroup"); dropped in favour of a small hand-rolled
## ggplot2 dot-and-whisker plot (ggplot2 is already loaded by this script's
## header) for three reasons found in this module's own audit: (1) the
## "subgroup" preset's column headers are hard-coded in _shared (read-only
## to this module) as "Subgroup" and, worse, "P for interaction" -- a phrase
## MUST #10/sec 8.1 forbids this module from using anywhere, and this figure
## has no interaction test at all, so the column showed a misleading header
## with nothing under it; (2) a row with no "group" column made
## .forest_subgroup() emit "MS_NOTE: effect_table has no 'group' column..."
## to stderr on every single run; (3) not going through forestploter avoids
## that package's own known save-time issues with this suite's other preset.
if (design != "single-arm" && nrow(sens_tbl_display) >= 2) {
  sv <- sens_tbl_display[stats::complete.cases(sens_tbl_display[, c("estimate", "ci_low", "ci_high")]), , drop = FALSE]
  if (nrow(sv) >= 2) {
    sv$term <- factor(sv$term, levels = rev(sv$term))
    sv$display_ci <- sprintf("%s %.2f [%.2f, %.2f]", measure, sv$estimate, sv$ci_low, sv$ci_high)
    null_caption <- sprintf("%s = %s (null)", measure, format(null_value))
    p <- ggplot2::ggplot(sv, ggplot2::aes(x = estimate, y = term)) +
      ggplot2::geom_vline(xintercept = null_value, linetype = "dashed", color = "grey40") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.15) +
      ggplot2::geom_point(size = 2.5) +
      ggplot2::geom_text(ggplot2::aes(label = display_ci), hjust = -0.08, size = 3) +
      ggplot2::labs(title = "Sensitivity overview", x = sprintf("%s (95%% CI)", measure), y = NULL,
                    caption = sprintf("Points are estimates; whiskers are 95%% CIs. Dashed line: %s. Values show estimate [95%% CI].", null_caption)) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                     plot.margin = ggplot2::margin(5.5, 85, 5.5, 5.5)) +
      ggplot2::coord_cartesian(clip = "off")
    if (isTRUE(fs$ratio)) p <- p + ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.02, 0.35)))
    else p <- p + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.35)))
    sens_h <- max(3, 0.6 * nrow(sv) + 1)
    tryCatch({
      (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(fig_dir, "sensitivity_overview.png"), p, width = 8, height = sens_h, dpi = 300, limitsize = FALSE, bg = "white")
      (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(fig_dir, "sensitivity_overview.pdf"), p, width = 8, height = sens_h, limitsize = FALSE)
    }, error = function(e) msg("[warn] sensitivity_overview skipped: %s", conditionMessage(e)))
  }
}

## ============================================================ results.json =
## results_list itself was built earlier (see the ME-20 section above) so the
## consistency check runs against the exact same object written here; only
## qc_triggered (which needs the final qc, computed after ME-20) is added now.
results_list$qc_triggered <- qc$code[qc$triggered]
jsonlite::write_json(results_list, file.path(outdir, "results.json"), auto_unbox = TRUE, null = "null", na = "null", digits = 10)

## =========================================================== qc/ artefacts =
render_qc_md(qc, file.path(outdir, "qc", "warnings.md"))
if (!is.null(bias)) {
  bt_lines <- c("**All nine small-study-effect tests (audit only, not a deliverable)**", "")
  for (nm in names(bias$all)) {
    x <- bias$all[[nm]]
    bt_lines <- c(bt_lines, sprintf("- %s: statistic=%s, P=%s%s", nm,
                                    if (is.na(x$statistic)) "NA" else sprintf("%.4g", x$statistic),
                                    if (is.null(x$p_value) || is.na(x$p_value)) "not estimable" else fmt_p(x$p_value, style = "bare"),
                                    if (!is.na(x$note %||% NA)) sprintf(" (%s)", x$note) else ""))
  }
  writeLines(enc2utf8(bt_lines), file.path(outdir, "qc", "bias_test_all.md"), useBytes = TRUE)
}
input_check_lines <- c("**Input checks**", "",
  sprintf("- k = %d, k.all = %d, dropped = %s", k, k_all, if (length(dropped_studies)) paste(dropped_studies, collapse = ", ") else "none"),
  sprintf("- log-CI asymmetry > 0.01: %s", if (length(ctx$asym_flagged_studies)) paste(ctx$asym_flagged_studies, collapse = ", ") else "none"))
writeLines(enc2utf8(input_check_lines), file.path(outdir, "qc", "input_checks.md"), useBytes = TRUE)
cross_check_lines <- c("**Cross-package check**", "",
  sprintf("- meta I2 (Q-based) = %.4f%%; metafor I2 (tau2-based) = %s; difference = %s percentage points.",
          fs$i2, if (is.null(i2_metafor)) "not computed" else sprintf("%.4f%%", i2_metafor),
          if (is.null(i2_metafor)) "NA" else sprintf("%.4f", abs(fs$i2 - i2_metafor))))
writeLines(enc2utf8(cross_check_lines), file.path(outdir, "qc", "cross_check.md"), useBytes = TRUE)

## ======================================================== provenance ======
prov_lines <- c(
  sprintf("R version: %s", R.version.string),
  sprintf("meta package version: %s", as.character(utils::packageVersion("meta"))),
  sprintf("metafor package version: %s", as.character(utils::packageVersion("metafor"))),
  sprintf("design=%s input=%s measure=%s", design, input, measure),
  sprintf("method=%s method.tau=%s method.random.ci=%s method.predict=%s prediction=%s level=%s",
          fs$method %||% NA, fs$method_tau %||% NA, fs$method_random_ci %||% NA, fs$method_predict %||% NA,
          as.character(isTRUE(fs$pi_reported)), as.character(level)),
  sprintf("MH.exact=%s method.incr=%s", as.character(fs$mh_exact %||% NA), as.character(fs$method_incr %||% NA)),
  sprintf("model_spec_hash=%s", model_spec_hash(design, input, measure, tau2, pool_method, zero_cell, prop_transform)))
writeLines(enc2utf8(prov_lines), file.path(outdir, "provenance", "session_info.txt"), useBytes = TRUE)
spec_used <- list(data = opt[["data"]], meta_engine = list(design = design, input = input, measure = measure,
                  pool_method = pool_method, tau2 = tau2, hk = hk_flag, pi_method = pi_method, zero_cell = zero_cell,
                  prop_transform = prop_transform, level = level, ci_level_input = ci_level_input))
if (requireNamespace("yaml", quietly = TRUE)) yaml::write_yaml(spec_used, file.path(outdir, "provenance", "spec_used.yaml"))

msg("[ok] wrote outputs to %s", normalizePath(outdir))

## ================================================= closing collapse line ==
## audit-0902 F-3. This module used to end after three "[ok]" lines and print
## nothing at all about QC, while every other module in the suite ends with a
## triggered-rule count and a reading order. On the audit's own run four rules
## had fired -- one of them HIGH -- and a first-time user who trusted the
## console never opened qc/warnings.md. The wording below is the suite's:
## `run_assoc.R` / `run_cmprsk.R` print the same two-part collapse.
me_n_trig <- sum(qc$triggered)
me_n_block <- sum(qc$triggered & qc$blocking)
me_high <- qc$code[qc$triggered & !is.na(qc$severity) & qc$severity == "high"]
msg("      %d/%d rule(s) triggered ; %d blocking", me_n_trig, nrow(qc), me_n_block)
if (me_n_trig) {
  msg("      triggered: %s",
      paste(sprintf("%s [%s]", qc$code[qc$triggered], toupper(qc$severity[qc$triggered])),
            collapse = ", "))
}
if (length(me_high)) {
  msg("      %d HIGH-severity rule(s) triggered: %s -- read qc/warnings.md before quoting anything.",
      length(me_high), paste(me_high, collapse = ", "))
}
msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_results.md first, and qc/warnings.md for the guardrail findings.", prefix)

# Source study count, not participant denominators from other case-flow rows.
if(ms_content_p1_active()) for(stem in names(.ms_content_state$plots))
  .ms_content_state$plots[[stem]]$n <- sprintf("N = %d studies in the source meta-analysis; analysis-specific omissions are shown in the corresponding table.",fit$k)
ms_content_finish()
