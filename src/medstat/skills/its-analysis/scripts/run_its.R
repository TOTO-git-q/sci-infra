#!/usr/bin/env Rscript
# run_its.R -- interrupted time series (Bernal 2017 segmented regression):
# level/slope design on a pre-specified, exogenous intervention date, four
# parallel standard-error routes, an offset-safe counterfactual figure, the
# washout/lag/placebo/seasonality sensitivity menus, and the IT-01..IT-20 QC
# guardrail report this module's own spec (research/phase2/P2-its-analysis.md)
# requires.
#
# Usage (direct CLI):
#   Rscript run_its.R --data series.csv --time-var period --outcome admissions \
#     --intervention-time 2005-01 --outcome-type count --denominator stdpop \
#     --outdir out/
#
# Usage (spec.yaml, module-local reader -- see read_its_spec()'s header
# comment for why this does NOT go through _shared/scripts/spec.R):
#   Rscript run_its.R --spec spec.yaml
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
  source(file.path(here, "its_core.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(here, "its_report.R"))
  .its_register_templates()
  library(ggplot2)
}))

# NOTE on --spec (P2 sec 11 open_issue #1, same blocker dose-response-meta
# and competing-risks already hit): _shared/scripts/spec.R's validate_spec()/
# spec_to_args() only models "one individual-level dataset + one exposure +
# one outcome + Model 1/2/3" (known_top/valid_models whitelist). This
# module's input is an aggregate SINGLE TIME SERIES with no individual-level
# exposure/outcome/model tier at all, so it cannot go through that validator
# without a `kind:` branch _shared does not have yet (skills/_shared is
# read-only to this module's author). --spec here is therefore a
# MODULE-LOCAL yaml reader (route B, the house convention this suite has
# already adopted twice) understanding only a top-level `its:` block.
read_its_spec <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: package 'yaml' is required to read --spec; install.packages(\"yaml\").", call. = FALSE)
  }
  if (!file.exists(path)) stop(sprintf("MS_FILE_NOT_FOUND: spec file not found at '%s'.", path), call. = FALSE)
  raw <- yaml::read_yaml(path)
  if (is.null(raw$its)) stop(sprintf("MS_INVALID_SPEC: spec file '%s' has no top-level 'its:' block.", path), call. = FALSE)
  it <- raw$its
  # `labels:` sub-keys map to CLI flags that do NOT all follow one mechanical
  # pattern (outcome -> --outcome-label, but outcome_unit -> --outcome-unit,
  # not --outcome-unit-label) -- an explicit table, not a generic
  # underscore-to-dash + "-label" suffix transform, which produced
  # "outcome_unit-label" and "unit-word-label" (neither is a real flag) the
  # first time this was written by mechanical rule alone.
  label_key_map <- c(outcome = "outcome-label", outcome_unit = "outcome-unit",
                     denominator = "denominator-label", denominator_unit = "denominator-unit",
                     time_unit = "time-unit", intervention = "intervention-label", unit_word = "unit-word")
  out <- list(data = raw$data)
  for (nm in names(it)) {
    if (identical(nm, "labels") && is.list(it[[nm]])) {
      for (lnm in names(it$labels)) {
        key <- unname(label_key_map[lnm]); if (is.na(key)) key <- gsub("_", "-", lnm, fixed = TRUE)
        out[[key]] <- it$labels[[lnm]]
      }
      next
    }
    if (identical(nm, "output") && is.list(it[[nm]])) {
      for (onm in names(it$output)) out[[gsub("_", "-", onm, fixed = TRUE)]] <- it$output[[onm]]
      next
    }
    out[[gsub("_", "-", nm, fixed = TRUE)]] <- it[[nm]]
  }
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
csv_num <- function(s) suppressWarnings(as.numeric(csv_list(s)))

USAGE <- "
Interrupted time series analysis (medstat / its-analysis skill)

Required (or supply --spec instead)
  --data PATH                summary time series CSV: one row per time point
  --time-var NAME             the time column (YYYY-MM, a date, or a plain sequential number)
  --outcome NAME               outcome column
  --intervention-time X        the pre-specified intervention date/period (no default -- MS_MISSING_INTERVENTION_TIME)
  --outcome-type continuous|count|rate     no default -- must be explicit
  --outdir PATH

Design
  --intervention-at-period first-post|same-period   default first-post (P2 sec 1.1 landmine A)
  --impact-model level+slope|level|slope   default level+slope (Hudson 2019's most-reported combination)
  --lag N                    default 0 (a priori; ALL of --lags is also always computed as a sensitivity grid)
  --washout N                 default 0 (transition/wash-in period excluded from the fit, still plotted)
  --intervention-rationale TEXT   record why this date was chosen (IT-19; omitting it triggers a joinpoint-vs-ITS warning)

Count/rate branch
  --denominator NAME           required for outcome-type=rate (IT-13 downgrade to plain counts if absent)
  --rate-multiplier N          default 100000
  --family quasipoisson|poisson|negbin   default quasipoisson (Bernal 2017's own scaling-adjustment default)

Seasonality
  --season-var NAME            default: derived from time + season-period
  --season-period N            default 12
  --seasonality harmonic|dummies|none   default: auto (harmonic if >=2 complete cycles, else none)
  --harmonics N                 default 2

Standard errors
  --se-method hac|ols|prais|gls   default hac (P2 sec 3.4: only HAC is valid on both outcome branches)
  --hac-lag N|period            default: floor(4*(n/100)^(2/9)) (NEVER an automatic bandwidth function)

Sensitivity menus (all always computed)
  --horizons '12,24'            default 12,24
  --lags '0,1,2,3'               default 0,1,2,3
  --placebo-dates auto|'t1,t2,...'  default auto (3 points strictly inside the pre-intervention period)
  --rel-ci delta|bootstrap        default delta
  --boot-R N                     default 2000

Labels (reader-facing text NEVER uses a raw column name -- IT-20)
  --outcome-label / --outcome-unit / --time-unit / --intervention-label
  --denominator-label / --denominator-unit / --unit-word

Optional study context (rendered in the Methods draft)
  --data-source TEXT / --setting TEXT / --outcome-definition TEXT

Output
  --prefix TEXT                default 'its'
  --lang en                     default en (English-only, project convention)
  --alpha N / --ci-level N       default 0.05 / 0.95
  --seed N
  --allow-qc-override            proceed past a high-severity IT-xx block to produce the draft anyway (recorded in provenance/)

Input via spec.yaml instead of the flags above
  --spec PATH                  a module-local yaml reader for a top-level 'its:' block
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("allow-qc-override","force")) {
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
  key <- opt[["outcome"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("outcome" %in% names(map)) map[["outcome"]] else NULL
  if (is.null(opt[["outcome-label"]]) && !is.null(label)) opt[["outcome-label"]] <- label
  key <- opt[["intervention"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("intervention" %in% names(map)) map[["intervention"]] else NULL
  if (is.null(opt[["intervention-label"]]) && !is.null(label)) opt[["intervention-label"]] <- label
  key <- opt[["denominator"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("denominator" %in% names(map)) map[["denominator"]] else NULL
  if (is.null(opt[["denominator-label"]]) && !is.null(label)) opt[["denominator-label"]] <- label
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --allow-qc-override true|false  Explicit value; a bare switch means true.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --boot-R VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --data-source VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --denominator VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --denominator-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --denominator-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --family VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --hac-lag VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --harmonics VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --horizons VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --impact-model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --intervention-at-period VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --intervention-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --intervention-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --intervention-time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lag VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --lags VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-definition VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --placebo-dates VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rate-multiplier VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rel-ci VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --season-period VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --season-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seasonality VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --setting VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --time-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --unit-word VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --washout VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec <- read_its_spec(opt_cli[["spec"]])   # already flat, dash-cased keys matching CLI flags
  spec_flat <- lapply(spec, function(v) if (length(v) > 1) paste(v, collapse = ",") else as.character(v))
  opt <- utils::modifyList(spec_flat, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

# Unknown --flags were previously accepted and silently discarded (a typo
# like --se-methodd hac ran to completion using the default, with no
# warning) -- validate the option-key set against everything USAGE actually
# documents before doing anything else.
KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "data", "time-var", "outcome", "intervention-time", "outcome-type", "outdir",
  "intervention-at-period", "impact-model", "lag", "washout", "intervention-rationale",
  "denominator", "rate-multiplier", "family", "season-var", "season-period", "seasonality", "harmonics",
  "se-method", "hac-lag", "horizons", "lags", "placebo-dates", "rel-ci", "boot-R",
  "outcome-label", "outcome-unit", "time-unit", "intervention-label", "denominator-label", "denominator-unit", "unit-word",
  "data-source", "setting", "outcome-definition",
  "prefix", "lang", "alpha", "ci-level", "seed", "allow-qc-override", "spec", "help")
unknown_flags <- setdiff(names(opt), KNOWN_FLAGS)
if (length(unknown_flags)) {
  stop(sprintf("MS_INVALID_PARAMETER: unrecognised option(s): %s. Run --help to see the full option list.",
               paste0("--", unknown_flags, collapse = ", ")), call. = FALSE)
}

# --rel-ci bootstrap / --boot-R are documented in USAGE but the bootstrap
# route was never implemented anywhere in this engine -- refuse loudly
# (MS_NOT_IMPLEMENTED) rather than silently falling back to the delta
# method with no warning (a run with --rel-ci bootstrap --boot-R 500
# previously produced a results.json byte-identical to the delta run).
rel_ci_opt <- opt[["rel-ci"]] %||% "delta"
if (!identical(rel_ci_opt, "delta")) {
  stop(sprintf("MS_NOT_IMPLEMENTED: --rel-ci %s is not implemented; only 'delta' (the default delta-method interval, computed via contrast_effect()) is currently supported.", rel_ci_opt), call. = FALSE)
}

need <- c("data", "time-var", "outcome", "intervention-time", "outcome-type", "outdir")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  if ("intervention-time" %in% missing_req) {
    extra <- setdiff(missing_req, "intervention-time")
    stop(sprintf("MS_MISSING_INTERVENTION_TIME: --intervention-time has no default (this defines the entire design, not a formatting choice).%s",
                 if (length(extra)) sprintf(" Also missing: %s.", paste0("--", extra, collapse = ", ")) else ""), call. = FALSE)
  }
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s", paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}

outcome_type <- match.arg(opt[["outcome-type"]], c("continuous", "count", "rate"))
outdir <- opt[["outdir"]]
prefix <- opt[["prefix"]] %||% "its"
seed <- as.integer(opt[["seed"]] %||% 20260814)
set.seed(seed)
alpha <- as.numeric(opt[["alpha"]] %||% 0.05)
ci_level <- as.numeric(opt[["ci-level"]] %||% 0.95)
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: data file not found at '%s'.", opt[["data"]]), call. = FALSE)
raw <- utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = FALSE)
if (!nrow(raw)) stop("MS_INVALID_INPUT: data file has zero rows.", call. = FALSE)

time_var <- opt[["time-var"]]; outcome_var <- opt[["outcome"]]
if (!outcome_var %in% names(raw)) stop(sprintf("MS_INVALID_PARAMETER: outcome column '%s' not found in data.", outcome_var), call. = FALSE)

ti <- build_time_index(raw, time_var)
df <- ti$df
n <- ti$n
at_period <- opt[["intervention-at-period"]] %||% "first-post"
iv <- resolve_intervention_tp(ti, opt[["intervention-time"]], at_period = at_period)
tp <- iv$tp
n_pre <- tp; n_post <- n - tp

lag <- as.integer(opt[["lag"]] %||% 0)
washout <- as.integer(opt[["washout"]] %||% 0)
design <- build_design(df$time, tp, lag = lag, washout = washout)

# ------------------------------------------------------------ label audit ----
# MUST-19/NEVER-14 (non-negotiable, project brief item 4): a raw R column
# name must NEVER reach reader-facing prose/figures/tables, full stop --
# acceptance rubric grades that FAIL regardless of whether a QC warning also
# fired. This is a deliberate, documented DEVIATION from the spec's own
# literal MUST-19 wording ("--outcome-label missing -> fall back to the
# column name AND trigger IT-20"): falling back to a GENERIC placeholder
# (never the raw column name) while still triggering IT-20 satisfies the
# warning half of that rule without ever violating the harder "never a raw
# column name in reader-facing text" rule -- see SKILL.md's known
# limitations. IT-20 fires whenever the corresponding --*-label flag was not
# user-supplied, independent of what the generic fallback text says.
lbl <- function(flag, fallback) {
  v <- opt[[flag]]
  list(value = v %||% fallback, user_supplied = !is.null(v))
}
outcome_label <- lbl("outcome-label", "the outcome")
outcome_unit <- lbl("outcome-unit", "")
time_unit <- lbl("time-unit", "period")
time_unit_plural <- paste0(time_unit$value, "s")
intervention_label <- lbl("intervention-label", "the intervention")
denom_label <- lbl("denominator-label", "the denominator")
denom_unit <- lbl("denominator-unit", "unit")
unit_word <- lbl("unit-word", "site")
data_source <- lbl("data-source", "")
setting <- lbl("setting", "")
outcome_definition <- lbl("outcome-definition", "")
missing_labels <- character(0)
if (!outcome_label$user_supplied) missing_labels <- c(missing_labels, outcome_var)
if (!intervention_label$user_supplied) missing_labels <- c(missing_labels, "intervention_label")
if (!time_unit$user_supplied) missing_labels <- c(missing_labels, "time_unit")
if (outcome_type != "continuous" && !is.null(opt[["denominator"]]) && !denom_label$user_supplied) {
  missing_labels <- c(missing_labels, opt[["denominator"]])
}

# --intervention-at-period default "first-post" means the labelled
# --intervention-time itself is coded as the LAST PRE-intervention
# observation (the modelled effect begins the FOLLOWING period) -- echo the
# resolved boundary at run time so a user who expected the labelled date
# itself to be the first post-intervention observation (--intervention-at-period
# same-period) notices immediately rather than discovering a silently
# shifted design later (SKILL.md Step 2's own worked example was exactly
# this case; see gate finding M10).
msg("[info] intervention resolved: --intervention-time %s -> last pre-intervention %s = %s, first post-intervention %s = %s (--intervention-at-period %s).",
    opt[["intervention-time"]], time_unit$value, ti$raw_label[tp], time_unit$value, if (tp < n) ti$raw_label[tp + 1] else "NA", at_period)

# --------------------------------------------------------- denominator ----
has_denom <- FALSE; denom_col_name <- NULL
if (outcome_type %in% c("count", "rate")) {
  if (!is.null(opt[["denominator"]]) && opt[["denominator"]] %in% names(df)) { has_denom <- TRUE; denom_col_name <- opt[["denominator"]] }
}
rate_multiplier <- as.numeric(opt[["rate-multiplier"]] %||% 100000)
# P2 sec 5.2 step 5: "the counterfactual on the rate scale = exp(eta_c) /
# denominator * rate_multiplier". Whenever an offset was actually fitted
# (has_denom TRUE, on EITHER the count or the rate outcome-type -- the
# spec's own worked example uses --outcome-type count with a denominator and
# still reports the result per rate_multiplier), fitted/counterfactual
# values are raw expected COUNTS on the eta scale and must be divided by the
# denominator and multiplied by rate_multiplier before they reach any
# reader-facing table/figure/draft sentence that calls them a rate -- this
# module's own gate testing found every one of those consumers printing
# unconverted counts next to a "per 100 000 person-years" label.
rate_scale <- has_denom
rate_convert <- function(x, denom_vec) if (isTRUE(rate_scale)) x / denom_vec * rate_multiplier else x

# --------------------------------------------------------------- season ----
season_period <- as.integer(opt[["season-period"]] %||% 12)
n_harmonics <- as.integer(opt[["harmonics"]] %||% 2)
season_kind <- opt[["seasonality"]] %||% default_seasonality(n, season_period)
season_unit_plural <- if (season_period == 12) "months" else if (season_period == 4) "quarters" else "seasons"
season_var_raw <- opt[["season-var"]]
season_vals <- if (!is.null(season_var_raw) && season_var_raw %in% names(df)) df[[season_var_raw]] else (((df$time - 1) %% season_period) + 1)

# --------------------------------------------------- assemble engine data ----
md <- data.frame(time = df$time, level = design$level, slope = design$slope, y = df[[outcome_var]],
                  season = season_vals, stringsAsFactors = FALSE)
if (has_denom) md$denom <- df[[denom_col_name]]
md_full <- md            # kept for the figure/table (all n rows, exclusion flag below)
md_fit <- md[!design$exclude, , drop = FALSE]   # what the model actually sees (washout excluded)

resid_df_check <- nrow(md_fit) - (2 + (opt[["impact-model"]] %||% "level+slope" != "level") + (opt[["impact-model"]] %||% "level+slope" != "slope"))
if (n_pre < 3 || n_post < 3 || resid_df_check <= 0) {
  stop(sprintf("MS_INSUFFICIENT_TIMEPOINTS: only %d/%d time point(s) in the pre/post segment (residual df <= 0); the segmented model is not identifiable and standard errors would be NaN.", n_pre, n_post), call. = FALSE)
}

# Output subdirectories are created only once the run is known to be
# viable -- an MS_* refusal above this point now leaves outdir untouched
# rather than five empty tables/figures/draft/qc/provenance directories.
ms_run_start(outdir, prefix, module = "its-analysis")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"its-analysis",outdir,prefix)
.ms_content_state$figure_role_inputs <- list(intervention_label=intervention_label$value,
  intervention_time=opt[["intervention-time"]])
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)

impact_model <- opt[["impact-model"]] %||% "level+slope"
impact_model_user_specified <- !is.null(opt[["impact-model"]])
offset_term <- if (outcome_type != "continuous" && has_denom) " + offset(log(denom))" else ""
season_term <- season_formula_term(season_kind, k = n_harmonics, period = season_period, colname = "season")
formula <- build_formula(impact_model, season_term, offset_term)

# ----------------------------------------------------------------- family ----
family_explicit <- !is.null(opt[["family"]])
family_requested <- opt[["family"]] %||% "quasipoisson"
gaussian_branch <- identical(outcome_type, "continuous")
# Mode/data compatibility guard (pre-mortem checklist item): a continuous
# outcome is ALWAYS fit gaussian -- refuse loudly if the user also passed an
# incompatible --family, rather than silently overriding it (an engine that
# accepts an input it cannot handle without comment is exactly the defect
# class this guard exists to catch).
if (gaussian_branch && family_explicit && !identical(family_requested, "gaussian")) {
  stop(sprintf("MS_INVALID_PARAMETER: --family %s was given with --outcome-type continuous; continuous outcomes are always fit gaussian (drop --family or pass --family gaussian).", family_requested), call. = FALSE)
}
if (!gaussian_branch && family_explicit && identical(family_requested, "gaussian")) {
  stop(sprintf("MS_INVALID_PARAMETER: --family gaussian is not valid with --outcome-type %s; use quasipoisson (default), poisson, or negbin.", outcome_type), call. = FALSE)
}

dispersion_scaled <- FALSE; dispersion <- NA_real_
qp_fit <- NULL
if (gaussian_branch) {
  primary_family <- "gaussian"
  primary_fit <- fit_its(md_fit, formula, "gaussian")
} else {
  qp_fit <- fit_its(md_fit, formula, "quasipoisson")
  dispersion <- dispersion_pearson(qp_fit)
  if (identical(family_requested, "negbin")) {
    primary_family <- "negbin"
    primary_fit <- tryCatch(fit_its(md_fit, formula, "negbin"), error = function(e) qp_fit)
    if (identical(primary_fit, qp_fit)) primary_family <- "quasipoisson"
  } else if (family_explicit && identical(family_requested, "poisson")) {
    primary_family <- "poisson"
    primary_fit <- fit_its(md_fit, formula, "poisson")
    dispersion_scaled <- FALSE
  } else {
    if (is.finite(dispersion) && dispersion < 0.8) {
      primary_family <- "poisson"; primary_fit <- fit_its(md_fit, formula, "poisson")
    } else {
      primary_family <- "quasipoisson"; primary_fit <- qp_fit; dispersion_scaled <- TRUE
    }
  }
}
negbin_fit <- if (!gaussian_branch) tryCatch(fit_its(md_fit, formula, "negbin"), error = function(e) NULL) else NULL
ratio_scale <- !gaussian_branch
# D12: Gaussian fits (OLS / HAC / Prais-Winsten / GLS) use t inference on the
# residual df n_fit - p (Bernal 2017; lmtest::coeftest(lm, vcov = NeweyWest));
# count/rate fits keep the normal approximation.
ci_df <- function(co, n_obs) if (gaussian_branch) n_obs - length(co) else Inf

# MUST-05: a side-by-side poisson-vs-quasi-Poisson CI comparison, using each
# family's own MODEL-NATIVE variance (never HAC here) -- HAC/sandwich SEs are
# dispersion-invariant by construction (this module's own gate testing found
# --family poisson and the quasipoisson default gave a byte-identical b2 CI
# under the default --se-method hac), so a HAC-based comparison would always
# show "no difference" and hide the exact effect MUST-05 exists to document.
dispersion_cmp_tbl <- NULL
if (!gaussian_branch) {
  pois_cmp_fit <- if (identical(primary_family, "poisson")) primary_fit else tryCatch(fit_its(md_fit, formula, "poisson"), error = function(e) NULL)
  qpois_cmp_fit <- qp_fit
  cmp_row <- function(fit_c, lbl) {
    if (is.null(fit_c)) return(NULL)
    lev <- contrast_effect(stats::coef(fit_c), stats::vcov(fit_c), list(level = 1), ratio = TRUE, ci_level = ci_level)
    data.frame(family = lbl, level_estimate = lev$estimate, level_ci_low = lev$ci_low, level_ci_high = lev$ci_high, level_p = lev$p_value, stringsAsFactors = FALSE)
  }
  dispersion_cmp_tbl <- do.call(rbind, Filter(Negate(is.null), list(cmp_row(pois_cmp_fit, "poisson"), cmp_row(qpois_cmp_fit, "quasipoisson"))))
}

resid_df <- stats::df.residual(primary_fit)
n_used <- nrow(md_fit)

# ---------------------------------------------------------- autocorrelation ----
diag <- autocorrelation_diagnostics(primary_fit, n_used, period = season_period)
autocorr_present <- autocorrelation_present(diag)

# ------------------------------------------------------------------ HAC lag --
hac_lag_opt <- opt[["hac-lag"]]
if (is.null(hac_lag_opt)) {
  hac_lag <- hac_lag_default(n_used); hac_lag_source <- "rule"
} else if (identical(hac_lag_opt, "period")) {
  hac_lag <- season_period; hac_lag_source <- "period"
} else {
  hac_lag <- as.integer(hac_lag_opt); hac_lag_source <- "user"
}
hac_lag <- as.integer(hac_lag)  # hac_lag_default() returns a double (floor()); keep the type an integer
                                 # end to end so provenance/spec_used.yaml round-trips as 3, not 3.0.

# Same rule the primary hac_lag used (rule/period/user), re-applied to a
# SENSITIVITY variant's own n -- so a variant that happens to use exactly
# the same data as the primary fit (e.g. washout=0, lag=0) reproduces
# hac_lag exactly, and any other variant still follows the same choice of
# rule the primary analysis made (gate finding B1).
hac_lag_variant <- function(n_v) {
  switch(hac_lag_source, user = hac_lag, period = season_period, hac_lag_default(n_v))
}

se_method <- opt[["se-method"]] %||% "hac"
routes <- resolve_se_routes(primary_fit, md_fit, formula, se_method, hac_lag, gaussian_branch)
primary_coef <- routes$primary$coef; primary_V <- routes$primary$V
se_method_label <- switch(se_method, ols = "ordinary least squares", hac = "Newey-West HAC",
                          prais = "Prais-Winsten", gls = "AR(1) generalised least squares (REML)")

# ---------------------------------------------------------- core estimates ----
b1_est <- contrast_effect(primary_coef, primary_V, list(time = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
b2_est <- contrast_effect(primary_coef, primary_V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
b3_est <- contrast_effect(primary_coef, primary_V, list(slope = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
eff <- list(b1 = b1_est, b2 = b2_est, b3 = b3_est)

# MUST-02 landmine A: same-period vs first-post b2 differ by exactly b3.
b2_alt_diff <- if ("slope" %in% names(primary_coef)) unname(primary_coef["slope"]) else NA_real_

# ------------------------------------------------------- 4-route comparison --
route_row <- function(nm, cf, lbl) {
  if (is.null(cf) || (is.list(cf) && !isTRUE(cf$ok) && !is.null(cf$coef) == FALSE && is.null(cf$V))) return(NULL)
  co <- cf$coef %||% NULL; V <- cf$V %||% NULL
  if (is.null(co) || is.null(V)) return(NULL)
  lev <- contrast_effect(co, V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, n_used))
  slp <- contrast_effect(co, V, list(slope = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, n_used))
  data.frame(method = nm, label = lbl, level_estimate = lev$estimate, level_ci_low = lev$ci_low, level_ci_high = lev$ci_high,
             level_p = lev$p_value, slope_estimate = slp$estimate, slope_ci_low = slp$ci_low, slope_ci_high = slp$ci_high,
             slope_p = slp$p_value, stringsAsFactors = FALSE)
}
autocorr_rows <- list(
  ols = route_row("ols", routes$ols, "OLS/model-native"),
  hac = route_row("hac", routes$hac, "Newey-West HAC"),
  prais = route_row("prais", routes$prais, "Prais-Winsten"),
  gls = route_row("gls", routes$gls, "AR(1) GLS (REML)"))
na_route_row <- function(nm, lbl, note) data.frame(method = nm, label = lbl, level_estimate = NA_real_, level_ci_low = NA_real_,
  level_ci_high = NA_real_, level_p = NA_real_, slope_estimate = NA_real_, slope_ci_low = NA_real_, slope_ci_high = NA_real_,
  slope_p = NA_real_, note = note, stringsAsFactors = FALSE)
autocorr_tbl <- do.call(rbind, lapply(names(autocorr_rows), function(nm) {
  r <- autocorr_rows[[nm]]
  if (is.null(r)) {
    note <- if (nm == "prais") routes$prais$note %||% "not applicable" else if (nm == "gls") routes$gls$note %||% "not applicable" else "not applicable"
    r <- na_route_row(nm, switch(nm, prais = "Prais-Winsten", gls = "AR(1) GLS (REML)", nm), note)
  } else r$note <- NA_character_
  r
}))
autocorr_tbl$primary <- autocorr_tbl$method == se_method

se_disagree <- FALSE; se_disagree_txt <- NULL; se_disagree_p_hac <- NA_real_; se_disagree_p_gls <- NA_real_
hac_row <- autocorr_tbl[autocorr_tbl$method == "hac", ]; gls_row <- autocorr_tbl[autocorr_tbl$method == "gls", ]
if (nrow(hac_row) && nrow(gls_row) && is.finite(hac_row$level_p) && is.finite(gls_row$level_p)) {
  se_disagree <- (hac_row$level_p < alpha) != (gls_row$level_p < alpha)
  se_disagree_p_hac <- hac_row$level_p; se_disagree_p_gls <- gls_row$level_p
  se_disagree_txt <- sprintf("Newey-West HAC %s vs AR(1) GLS %s", fmt_p(se_disagree_p_hac, style = "full"), fmt_p(se_disagree_p_gls, style = "full"))
}

# --------------------------------------------------------------- horizons ----
horizons <- as.integer(csv_num(opt[["horizons"]] %||% "12,24"))
horizons <- horizons[is.finite(horizons) & horizons > 0]
if (!length(horizons)) horizons <- c(12L, 24L)

horizon_rows <- list(); horizon_sentences <- list()
cf_width_first <- NA_real_; cf_width_last <- NA_real_; H_start <- min(horizons); H_end <- max(horizons)
horizon_extrapolates <- FALSE; horizon_extrapolates_which <- character(0)

for (H in horizons) {
  t_h <- tp + H
  if (t_h > n) {
    # extrapolate: synthetic row (cyclic season, last observed denom)
    row <- data.frame(time = t_h, level = 1L, slope = pmax(0L, t_h - tp - lag - washout), season = (((t_h - 1) %% season_period) + 1))
    if (has_denom) row$denom <- md_fit$denom[nrow(md_fit)]
  } else {
    row <- md_full[md_full$time == t_h, , drop = FALSE]
    row$level <- 1L; row$slope <- pmax(0L, t_h - tp - lag - washout)
  }
  offc <- if (has_denom) "denom" else NULL
  fitted_h <- fitted_predict(primary_fit, row, primary_coef, primary_V, offset_col = offc, ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
  cf_h <- counterfactual_predict(primary_fit, row, primary_coef, primary_V, offset_col = offc, ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
  if (isTRUE(rate_scale)) {
    fitted_h$fitted <- rate_convert(fitted_h$fitted, row$denom); fitted_h$fitted_lo <- rate_convert(fitted_h$fitted_lo, row$denom); fitted_h$fitted_hi <- rate_convert(fitted_h$fitted_hi, row$denom)
    cf_h$cf <- rate_convert(cf_h$cf, row$denom); cf_h$cf_lo <- rate_convert(cf_h$cf_lo, row$denom); cf_h$cf_hi <- rate_convert(cf_h$cf_hi, row$denom)
  }
  # D10: the contrast must use the SAME slope value the fitted row used
  # (H - lag - washout, floored at 0), not the raw horizon H, otherwise the
  # CI/P belong to a different contrast than the point estimate.
  ch <- contrast_effect(primary_coef, primary_V, list(level = 1, slope = row$slope), ratio = ratio_scale, ci_level = ci_level,
                        df = ci_df(primary_coef, n_used))
  abs_diff <- fitted_h$fitted - cf_h$cf
  rel_diff <- if (cf_h$cf != 0) (fitted_h$fitted - cf_h$cf) / cf_h$cf else NA_real_
  # SE/CI of the absolute difference: same linear contrast as `ch` on the
  # natural scale for continuous; for ratio families ch IS the rate ratio
  # (fitted/cf, offset and season terms cancel identically) -- P2 sec 5.2's
  # own worked example confirms fitted/cf collapses to exp(level*b2+slope*b3).
  if (gaussian_branch) {
    abs_lo <- ch$ci_low; abs_hi <- ch$ci_high; abs_p <- ch$p_value
    # Relative-difference CI has no closed form on the difference scale;
    # approximate by dividing the (much more precise) absolute-difference
    # bounds by the counterfactual point value, treating cf as fixed -- a
    # standard delta-method simplification, reported as an approximation.
    rel_lo <- abs_lo / cf_h$cf; rel_hi <- abs_hi / cf_h$cf
  } else {
    abs_lo <- cf_h$cf * (ch$ci_low - 1); abs_hi <- cf_h$cf * (ch$ci_high - 1); abs_p <- ch$p_value
    rel_lo <- ch$ci_low - 1; rel_hi <- ch$ci_high - 1
  }
  digits <- if (gaussian_branch) 3 else 2
  h_ctx <- list(H = H, time_unit_plural = time_unit_plural, fitted_val = fitted_h$fitted, cf_val = cf_h$cf,
                cf_lo = cf_h$cf_lo, cf_hi = cf_h$cf_hi, abs_diff = abs_diff, abs_diff_lo = abs_lo, abs_diff_hi = abs_hi,
                abs_diff_p = abs_p, rel_diff = rel_diff, rel_diff_lo = rel_lo, rel_diff_hi = rel_hi,
                outcome_unit = outcome_unit$value, digits = digits)
  horizon_sentences[[length(horizon_sentences) + 1]] <- horizon_sentence(h_ctx)
  horizon_rows[[length(horizon_rows) + 1]] <- data.frame(
    horizon = H, fitted = fitted_h$fitted, counterfactual = cf_h$cf, cf_ci_low = cf_h$cf_lo, cf_ci_high = cf_h$cf_hi,
    absolute_difference = abs_diff, absolute_ci_low = abs_lo, absolute_ci_high = abs_hi, absolute_p = abs_p,
    relative_difference_pct = 100 * rel_diff, contrast_estimate = ch$estimate, contrast_ci_low = ch$ci_low,
    contrast_ci_high = ch$ci_high, contrast_p = ch$p_value, extrapolated = t_h > n, stringsAsFactors = FALSE)
  if (H == min(horizons)) cf_width_first <- cf_h$cf_hi - cf_h$cf_lo
  if (H == max(horizons)) cf_width_last <- cf_h$cf_hi - cf_h$cf_lo
  if (H > n_pre || t_h > n) { horizon_extrapolates <- TRUE; horizon_extrapolates_which <- c(horizon_extrapolates_which, as.character(H)) }
}
horizon_tbl <- do.call(rbind, horizon_rows)

# --------------------------------------------------------------- fitted series (figure 1 data, Table 8, MUST-13) --
offc <- if (has_denom) "denom" else NULL
fitted_all <- fitted_predict(primary_fit, md_full, primary_coef, primary_V, offset_col = offc, ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
cf_all <- counterfactual_predict(primary_fit, md_full, primary_coef, primary_V, offset_col = offc, ratio = ratio_scale, ci_level = ci_level, df = ci_df(primary_coef, n_used))
observed_disp <- md_full$y
if (isTRUE(rate_scale)) {
  fitted_all$fitted <- rate_convert(fitted_all$fitted, md_full$denom)
  cf_all$cf <- rate_convert(cf_all$cf, md_full$denom); cf_all$cf_lo <- rate_convert(cf_all$cf_lo, md_full$denom); cf_all$cf_hi <- rate_convert(cf_all$cf_hi, md_full$denom)
  observed_disp <- rate_convert(md_full$y, md_full$denom)  # same units as fitted/counterfactual, so the figure's points and lines are on the same scale
}
fitted_series <- data.frame(time = md_full$time, time_label = ti$raw_label, observed = observed_disp,
                            fitted = fitted_all$fitted, counterfactual = ifelse(md_full$time > tp, cf_all$cf, NA_real_),
                            cf_lo = ifelse(md_full$time > tp, cf_all$cf_lo, NA_real_), cf_hi = ifelse(md_full$time > tp, cf_all$cf_hi, NA_real_),
                            segment = ifelse(md_full$time > tp, "post", "pre"), excluded = design$exclude, stringsAsFactors = FALSE)

# ---------------------------------------------------- seasonality sensitivity (MUST-11) --
fit_variant <- function(kind, k) {
  st <- season_formula_term(kind, k = k, period = season_period, colname = "season")
  f <- build_formula(impact_model, st, offset_term)
  fit_v <- tryCatch(fit_its(md_fit, f, primary_family), error = function(e) NULL)
  if (is.null(fit_v)) return(data.frame(seasonality = kind, harmonics = k, level_estimate = NA_real_, level_ci_low = NA_real_,
                                        level_ci_high = NA_real_, level_p = NA_real_, dispersion = NA_real_, residual_df = NA_integer_, stringsAsFactors = FALSE))
  rt <- sensitivity_route(fit_v, md_fit, f, se_method, hac_lag_variant(nrow(md_fit)), gaussian_branch)
  co <- rt$coef; V <- rt$V
  lev <- contrast_effect(co, V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, nrow(md_fit)))
  data.frame(seasonality = kind, harmonics = k, level_estimate = lev$estimate, level_ci_low = lev$ci_low,
             level_ci_high = lev$ci_high, level_p = lev$p_value,
             dispersion = if (gaussian_branch) NA_real_ else dispersion_pearson(fit_v), residual_df = stats::df.residual(fit_v),
             stringsAsFactors = FALSE)
}
season_sens_tbl <- rbind(fit_variant("none", 0L), fit_variant("harmonic", 1L), fit_variant("harmonic", 2L), fit_variant("dummies", NA_integer_))
season_sens_tbl$seasonality[2:3] <- c("harmonic (k=1)", "harmonic (k=2)")

df0_row <- season_sens_tbl[season_sens_tbl$seasonality == "none", ]
dummies_row <- season_sens_tbl[season_sens_tbl$seasonality == "dummies", ]
df0 <- df0_row$residual_df[1]; dummies_df_used <- df0 - dummies_row$residual_df[1]
dummies_df_pct <- if (is.finite(df0) && df0 > 0) 100 * dummies_df_used / df0 else NA_real_
dummies_df_pct_gt25 <- is.finite(dummies_df_pct) && dummies_df_pct > 25

season_resid <- if (!identical(season_kind, "none")) autocorrelation_diagnostics(primary_fit, n_used, period = season_period) else NULL
# IT-14's scan window must match IT-07's own rule (lag <= max_lag/2, i.e.
# P2's "lag <= period") -- a previous version scanned all the way to
# 2*period, so IT-14 could TRIGGER on a lag the module's own IT-07 rule
# does not consider evidence of autocorrelation at all, producing two rows
# in the same QC report that flatly contradicted each other.
season_resid_scope <- if (!is.null(season_resid)) season_resid$acf[season_resid$acf$lag <= season_resid$max_lag / 2, , drop = FALSE] else NULL
season_resid_autocorr <- if (!is.null(season_resid_scope) && nrow(season_resid_scope)) any(abs(season_resid_scope$acf) > season_resid$bartlett_bound, na.rm = TRUE) else FALSE
season_resid_max_acf <- if (!is.null(season_resid_scope) && nrow(season_resid_scope)) season_resid_scope$acf[which.max(abs(season_resid_scope$acf))] else NA_real_
season_resid_max_acf_lag <- if (!is.null(season_resid_scope) && nrow(season_resid_scope)) season_resid_scope$lag[which.max(abs(season_resid_scope$acf))] else NA_integer_

# --------------------------------------------------------------- washout sensitivity --
washout_variant <- function(w) {
  d2 <- build_design(df$time, tp, lag = lag, washout = w)
  m2 <- data.frame(time = df$time, level = d2$level, slope = d2$slope, y = df[[outcome_var]], season = season_vals)
  if (has_denom) m2$denom <- df[[denom_col_name]]
  m2 <- m2[!d2$exclude, , drop = FALSE]
  fit_v <- tryCatch(fit_its(m2, formula, primary_family), error = function(e) NULL)
  if (is.null(fit_v)) return(data.frame(washout = w, n = nrow(m2), level_estimate = NA_real_, level_ci_low = NA_real_, level_ci_high = NA_real_, level_p = NA_real_, stringsAsFactors = FALSE))
  rt <- sensitivity_route(fit_v, m2, formula, se_method, hac_lag_variant(nrow(m2)), gaussian_branch)
  co <- rt$coef; V <- rt$V
  lev <- contrast_effect(co, V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, nrow(m2)))
  data.frame(washout = w, n = nrow(m2), level_estimate = lev$estimate, level_ci_low = lev$ci_low, level_ci_high = lev$ci_high, level_p = lev$p_value, stringsAsFactors = FALSE)
}
washout_grid <- sort(unique(c(0L, washout)))
washout_tbl <- do.call(rbind, lapply(washout_grid, washout_variant))

# --------------------------------------------------------------------- lag grid --
lags <- as.integer(csv_num(opt[["lags"]] %||% "0,1,2,3"))
lags <- unique(lags[is.finite(lags) & lags >= 0]); if (!length(lags)) lags <- 0L
lag_variant <- function(l) {
  d2 <- build_design(df$time, tp, lag = l, washout = washout)
  m2 <- data.frame(time = df$time, level = d2$level, slope = d2$slope, y = df[[outcome_var]], season = season_vals)
  if (has_denom) m2$denom <- df[[denom_col_name]]
  m2 <- m2[!d2$exclude, , drop = FALSE]
  fit_v <- tryCatch(fit_its(m2, formula, primary_family), error = function(e) NULL)
  if (is.null(fit_v)) return(data.frame(lag = l, level_estimate = NA_real_, level_ci_low = NA_real_, level_ci_high = NA_real_, level_p = NA_real_, stringsAsFactors = FALSE))
  rt <- sensitivity_route(fit_v, m2, formula, se_method, hac_lag_variant(nrow(m2)), gaussian_branch)
  co <- rt$coef; V <- rt$V
  lev <- contrast_effect(co, V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, nrow(m2)))
  data.frame(lag = l, level_estimate = lev$estimate, level_ci_low = lev$ci_low, level_ci_high = lev$ci_high, level_p = lev$p_value, stringsAsFactors = FALSE)
}
lag_grid_tbl <- do.call(rbind, lapply(lags, lag_variant))
sens_p_vals <- lag_grid_tbl$level_p[is.finite(lag_grid_tbl$level_p)]
sens_est_vals <- lag_grid_tbl$level_estimate[is.finite(lag_grid_tbl$level_estimate)]
null_val <- if (gaussian_branch) 0 else 1
sens_grid_unstable <- (length(sens_p_vals) >= 2 && (min(sens_p_vals) < alpha) != (max(sens_p_vals) < alpha)) ||
  (length(sens_est_vals) >= 2 && (min(sens_est_vals) < null_val) != (max(sens_est_vals) < null_val))
sens_grid_lo <- if (length(sens_est_vals)) sprintf("%.4f", min(sens_est_vals)) else NA_character_
sens_grid_hi <- if (length(sens_est_vals)) sprintf("%.4f", max(sens_est_vals)) else NA_character_

# ------------------------------------------------------------ impact-model x washout grid (Table 6) --
impact_grid_variant <- function(im, w) {
  d2 <- build_design(df$time, tp, lag = lag, washout = w)
  m2 <- data.frame(time = df$time, level = d2$level, slope = d2$slope, y = df[[outcome_var]], season = season_vals)
  if (has_denom) m2$denom <- df[[denom_col_name]]
  m2 <- m2[!d2$exclude, , drop = FALSE]
  f2 <- tryCatch(build_formula(im, season_term, offset_term), error = function(e) NULL)
  fit_v <- if (!is.null(f2)) tryCatch(fit_its(m2, f2, primary_family), error = function(e) NULL) else NULL
  if (is.null(fit_v)) return(data.frame(impact_model = im, washout = w, level_estimate = NA_real_, level_ci_low = NA_real_, level_ci_high = NA_real_, level_p = NA_real_, slope_estimate = NA_real_, slope_ci_low = NA_real_, slope_ci_high = NA_real_, slope_p = NA_real_, stringsAsFactors = FALSE))
  rt <- sensitivity_route(fit_v, m2, f2, se_method, hac_lag_variant(nrow(m2)), gaussian_branch)
  co <- rt$coef; V <- rt$V
  lev <- contrast_effect(co, V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, nrow(m2)))
  slp <- contrast_effect(co, V, list(slope = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, nrow(m2)))
  data.frame(impact_model = im, washout = w, level_estimate = lev$estimate, level_ci_low = lev$ci_low, level_ci_high = lev$ci_high, level_p = lev$p_value,
             slope_estimate = slp$estimate, slope_ci_low = slp$ci_low, slope_ci_high = slp$ci_high, slope_p = slp$p_value, stringsAsFactors = FALSE)
}
impact_grid_tbl <- do.call(rbind, lapply(c("level+slope", "level", "slope"), function(im) do.call(rbind, lapply(washout_grid, function(w) impact_grid_variant(im, w)))))

# --------------------------------------------------------------------- placebo --
placebo_opt <- opt[["placebo-dates"]] %||% "auto"
if (identical(placebo_opt, "auto")) {
  lower <- 4L; upper <- tp - 3L
  placebo_tps <- if (upper >= lower) unique(round(seq(lower, upper, length.out = min(3, upper - lower + 1)))) else integer(0)
} else {
  placebo_tps <- as.integer(csv_num(placebo_opt))
  placebo_tps <- placebo_tps[is.finite(placebo_tps) & placebo_tps > 0 & placebo_tps < tp]
}
placebo_variant <- function(tp_p) {
  d_pre <- df[df$time <= tp, , drop = FALSE]
  lev_p <- as.integer(d_pre$time > tp_p); slp_p <- pmax(0L, d_pre$time - tp_p)
  m2 <- data.frame(time = d_pre$time, level = lev_p, slope = slp_p, y = d_pre[[outcome_var]], season = season_vals[df$time <= tp])
  if (has_denom) m2$denom <- d_pre[[denom_col_name]]
  fit_v <- tryCatch(fit_its(m2, formula, primary_family), error = function(e) NULL)
  if (is.null(fit_v) || nrow(m2) < 6) return(NULL)
  rt <- tryCatch(sensitivity_route(fit_v, m2, formula, se_method, hac_lag_variant(nrow(m2)), gaussian_branch),
                 error = function(e) list(coef = stats::coef(fit_v), V = stats::vcov(fit_v)))
  co <- rt$coef; V <- rt$V
  lev <- contrast_effect(co, V, list(level = 1), ratio = ratio_scale, ci_level = ci_level, df = ci_df(co, nrow(m2)))
  data.frame(placebo_time = tp_p, placebo_label = ti$raw_label[tp_p], n = nrow(m2), level_estimate = lev$estimate,
             level_ci_low = lev$ci_low, level_ci_high = lev$ci_high, level_p = lev$p_value, stringsAsFactors = FALSE)
}
placebo_tbl <- if (length(placebo_tps)) do.call(rbind, Filter(Negate(is.null), lapply(placebo_tps, placebo_variant))) else NULL
placebo_any_significant <- !is.null(placebo_tbl) && any(placebo_tbl$level_p < alpha, na.rm = TRUE)
placebo_sig_which <- if (placebo_any_significant) placebo_tbl$placebo_label[which(placebo_tbl$level_p < alpha)[1]] else NULL
placebo_sig_p_txt <- if (placebo_any_significant) fmt_p(placebo_tbl$level_p[which(placebo_tbl$level_p < alpha)[1]], style = "full") else NULL

# =============================================================== effect_table ====
n_timepoints <- n; digest_id <- paste(round(as.numeric(diag$dw_stat %||% 0), 4))
spec_hash <- model_spec_hash(outcome_type, primary_family, season_kind, n_harmonics, impact_model, se_method, hac_lag, tp, lag, washout, n)

if (outcome_type == "continuous") {
  effect_type <- "beta"; n_unweighted_val <- n; n_events_val <- NA_integer_; notes_n <- NA_character_
} else if (has_denom) {
  effect_type <- "IRR"; n_unweighted_val <- round(sum(md_fit$denom, na.rm = TRUE)); n_events_val <- round(sum(md_fit$y, na.rm = TRUE)); notes_n <- NA_character_
} else {
  effect_type <- "IRR"; n_unweighted_val <- n; n_events_val <- NA_integer_; notes_n <- sprintf("total count = %s", format(round(sum(md_fit$y, na.rm = TRUE)), big.mark = ","))
}

# contrast_effect() now returns NA (rather than a fabricated point estimate,
# gate finding M5) when a requested coefficient is not in the model -- e.g.
# --impact-model level has no "slope" term at all. effect_table's own schema
# REQUIRES a `notes` explanation whenever `estimate` is NA, so route the
# specific "this impact model has no such term" reason into `notes` for
# exactly the rows this can affect, rather than leaving them to fail
# assert_effect_table() with an opaque MS_SCHEMA_INVALID.
has_level_term <- "level" %in% names(primary_coef)
has_slope_term <- "slope" %in% names(primary_coef)
level_notes_n <- if (!has_level_term) sprintf("Not estimable: --impact-model %s does not include a level term.", impact_model) else notes_n
slope_notes_n <- if (!has_slope_term) sprintf("Not estimable: --impact-model %s does not include a slope term.", impact_model) else notes_n
horizon_notes_n <- if (!has_level_term || !has_slope_term) sprintf("Not estimable: --impact-model %s does not include both a level and a slope term.", impact_model) else notes_n

et <- new_effect_table()
et <- add_effect_rows(et, term = "pre_trend", analysis_id = "its_main", effect_type = effect_type, ci_level = ci_level,
                      estimate = b1_est$estimate, ci_low = b1_est$ci_low, ci_high = b1_est$ci_high, p_value = b1_est$p_value,
                      n_unweighted = n_unweighted_val, n_events = n_events_val, model_spec_hash = spec_hash, notes = notes_n)
et <- add_effect_rows(et, term = "level_change", analysis_id = "its_main", effect_type = effect_type, ci_level = ci_level,
                      estimate = b2_est$estimate, ci_low = b2_est$ci_low, ci_high = b2_est$ci_high, p_value = b2_est$p_value,
                      n_unweighted = n_unweighted_val, n_events = n_events_val, model_spec_hash = spec_hash, notes = level_notes_n)
et <- add_effect_rows(et, term = "slope_change", analysis_id = "its_main", effect_type = effect_type, ci_level = ci_level,
                      estimate = b3_est$estimate, ci_low = b3_est$ci_low, ci_high = b3_est$ci_high, p_value = b3_est$p_value,
                      n_unweighted = n_unweighted_val, n_events = n_events_val, model_spec_hash = spec_hash, notes = slope_notes_n)
for (i in seq_len(nrow(horizon_tbl))) {
  et <- add_effect_rows(et, term = sprintf("change_at_%d", horizon_tbl$horizon[i]), analysis_id = "its_main", effect_type = effect_type, ci_level = ci_level,
                        estimate = horizon_tbl$contrast_estimate[i], ci_low = horizon_tbl$contrast_ci_low[i],
                        ci_high = horizon_tbl$contrast_ci_high[i], p_value = horizon_tbl$contrast_p[i],
                        n_unweighted = n_unweighted_val, n_events = n_events_val, model_spec_hash = spec_hash, notes = horizon_notes_n)
}
for (m in c("ols", "prais", "gls")) {
  r <- autocorr_tbl[autocorr_tbl$method == m, ]
  if (nrow(r) && is.finite(r$level_estimate)) {
    et <- add_effect_rows(et, term = "level_change", analysis_id = sprintf("its_%s", m), effect_type = effect_type, ci_level = ci_level,
                          estimate = r$level_estimate, ci_low = r$level_ci_low, ci_high = r$level_ci_high, p_value = r$level_p,
                          n_unweighted = n_unweighted_val, n_events = n_events_val, model_spec_hash = spec_hash, notes = notes_n)
  }
}
for (i in seq_len(nrow(lag_grid_tbl))) {
  r <- lag_grid_tbl[i, ]
  if (is.finite(r$level_estimate)) {
    et <- add_effect_rows(et, term = "level_change", analysis_id = sprintf("its_sens_lag%d", r$lag), effect_type = effect_type, ci_level = ci_level,
                          estimate = r$level_estimate, ci_low = r$level_ci_low, ci_high = r$level_ci_high, p_value = r$level_p,
                          n_unweighted = n_unweighted_val, n_events = n_events_val, model_spec_hash = spec_hash, notes = notes_n)
  }
}
if (!is.null(placebo_tbl)) for (i in seq_len(nrow(placebo_tbl))) {
  r <- placebo_tbl[i, ]
  et <- add_effect_rows(et, term = "level_change", analysis_id = sprintf("its_placebo_t%d", r$placebo_time), effect_type = effect_type, ci_level = ci_level,
                        estimate = r$level_estimate, ci_low = r$level_ci_low, ci_high = r$level_ci_high, p_value = r$level_p,
                        n_unweighted = r$n, n_events = NA_integer_, model_spec_hash = spec_hash, notes = notes_n)
}
et$n_timepoints <- n_timepoints; et$n_pre <- n_pre; et$n_post <- n_post
assert_effect_table(et, label = "its effect table")

# ============================================================ tables/figures ====

## Table 1: series_summary
# Outcome mean, pre/post: on the rate branch this must be on the SAME rate
# scale as every other reader-facing number (Table 3, Figure 1, the draft) --
# never the raw per-timepoint count mean sitting next to numbers that are
# all divided by the denominator and multiplied by rate_multiplier elsewhere.
pre_mean_disp <- if (isTRUE(rate_scale)) mean(rate_convert(md_full$y[md_full$time <= tp], md_full$denom[md_full$time <= tp])) else mean(md_full$y[md_full$time <= tp])
post_mean_disp <- if (isTRUE(rate_scale)) mean(rate_convert(md_full$y[md_full$time > tp], md_full$denom[md_full$time > tp])) else mean(md_full$y[md_full$time > tp])
series_tbl <- data.frame(
  metric = c("Time points (n)", "Pre-intervention observations", "Post-intervention observations", "Series span", "Modal interval",
             "Gaps detected", "Duplicate time values", "Mean outcome before intervention", "Mean outcome after intervention",
             if (has_denom) "Total denominator across fitted observations" else NULL),
  value = c(n, n_pre, n_post, sprintf("%s to %s", ti$raw_label[1], ti$raw_label[n]), format(ti$modal_interval),
            ti$n_gaps, ti$n_dup, sprintf("%.4g", pre_mean_disp), sprintf("%.4g", post_mean_disp),
            if (has_denom) format(round(sum(md_fit$denom)), big.mark = ",") else NULL), stringsAsFactors = FALSE)
render_md_table(series_tbl, title = sprintf("Table 1. Descriptive summary of %s", outcome_label$value),
                footnote = if (has_denom) sprintf("Outcome values are expressed per %s %s.", format(rate_multiplier, big.mark = ",", scientific = FALSE), denom_unit$value) else NULL,
                path = file.path(outdir, "tables", paste0(prefix, "_series_summary.md")))
utils::write.csv(series_tbl, file.path(outdir, "tables", paste0(prefix, "_series_summary.csv")), row.names = FALSE)

## Table 2: segmented_estimates (main)
t2_footnote <- fill("its.table2_footnote", list(family = primary_family, n_total = n_used, time_unit_plural = time_unit_plural,
  # the template appends its own "." right after {{se_short}} -- se_sentence()
  # always ends its own text with a period, so strip it here to avoid ".. The"
  se_short = sub("\\.\\s*$", "", se_sentence_core(se_method, hac_lag, hac_lag_source, time_unit_plural)),
  time_unit = time_unit$value, intervention_date = opt[["intervention-time"]]))
pp_footnote <- sprintf("Of the %d %s in the fitted model, %d are pre-intervention and %d are post-intervention.", n_used, time_unit_plural, n_pre, n_post)
ms_flow_counts(nrow(md_full), nrow(md_fit), "timepoint_set", unit = "timepoints")
ms_flow_effects(et, function(row) {
  if (has_denom && !grepl("^its_placebo_", row$analysis_id)) round(sum(md_full$denom, na.rm = TRUE)) else nrow(md_full)
}, function(row) {
  if (has_denom && !grepl("^its_placebo_", row$analysis_id)) "summed denominator units (not timepoints)" else "timepoints"
})
main_et <- et[et$analysis_id == "its_main", ]
# Display copy only: the underlying et/CSV keep the machine term IDs (pre_trend/
# level_change/...) for downstream reuse; the reader-facing .md table uses the
# spec sec 9.6 row labels, and drops the single-model "Model" column that
# format_effect_table_for_display() always adds (every row here is the SAME
# model, so it carries no information).
main_et_disp <- main_et
main_et_disp$term <- its_table2_term_label(main_et_disp$term, time_unit$value, time_unit_plural)
t2_disp <- format_effect_table_for_display(main_et_disp, style = "generic", digits = 4, reader_facing = TRUE)
t2_disp$Model <- NULL
render_md_table(t2_disp, title = "Table 2. Segmented regression estimates",
                footnote = c("CI = confidence interval. P values are two-sided.", t2_footnote, pp_footnote),
                path = file.path(outdir, "tables", paste0(prefix, "_segmented_estimates.md")))
utils::write.csv(main_et, file.path(outdir, "tables", paste0(prefix, "_segmented_estimates.csv")), row.names = FALSE)

## Table 3: counterfactual_horizons
# The CSV retains its full machine schema. The Markdown table below is a
# reader-facing display copy with no internal field names or boolean flags.
fmt_p_col <- function(x) vapply(x, function(v) fmt_p(v, style = "bare"), character(1))
display_na <- "&mdash;"
display_num <- function(x, digits = 3) vapply(x, function(v) if (is.finite(v)) sprintf(paste0("%.", digits, "f"), v) else display_na, character(1))
display_ci <- function(estimate, lower, upper, digits = 3) {
  vapply(seq_along(estimate), function(i) {
    if (is.finite(estimate[i]) && is.finite(lower[i]) && is.finite(upper[i])) {
      sprintf(paste0("%.", digits, "f (%.", digits, "f to %.", digits, "f)"), estimate[i], lower[i], upper[i])
    } else display_na
  }, character(1))
}
display_p <- function(x) vapply(x, function(v) if (is.finite(v)) fmt_p(v, style = "bare") else display_na, character(1))
horizon_tbl_disp <- data.frame(
  "Horizon after intervention" = paste(horizon_tbl$horizon, time_unit_plural, ifelse(horizon_tbl$extrapolated, "(extrapolated)", "")),
  "Predicted outcome" = display_num(horizon_tbl$fitted),
  "Counterfactual outcome (95% CI)" = display_ci(horizon_tbl$counterfactual, horizon_tbl$cf_ci_low, horizon_tbl$cf_ci_high),
  "Absolute difference (95% CI)" = display_ci(horizon_tbl$absolute_difference, horizon_tbl$absolute_ci_low, horizon_tbl$absolute_ci_high),
  "P value" = display_p(horizon_tbl$absolute_p),
  "Relative difference" = paste0(display_num(horizon_tbl$relative_difference_pct, digits = 1), "%"),
  check.names = FALSE, stringsAsFactors = FALSE)
render_md_table(horizon_tbl_disp, title = "Table 3. Counterfactual horizons",
                footnote = "An extrapolated row is beyond the final observed time point; its counterfactual uses the fitted seasonal pattern and the last observed denominator when applicable.",
                path = file.path(outdir, "tables", paste0(prefix, "_counterfactual_horizons.md")))
utils::write.csv(horizon_tbl, file.path(outdir, "tables", paste0(prefix, "_counterfactual_horizons.csv")), row.names = FALSE)
## Table 4: autocorrelation (diagnostics half rendered alongside the
## estimation-method comparison half -- MUST-10 requires both; a previous
## version folded the diagnostics into an unused variable and never rendered
## them, leaving only the CSV, with a footnote that then contradicted the
## comparison table's own blank Prais/GLS rows on the count/rate branch).
diag_tbl <- data.frame("Statistic" = c("Durbin-Watson", "Durbin-Watson P", sprintf("Breusch-Godfrey(1) P"), sprintf("Breusch-Godfrey(%d) P", diag$bgP_order),
                                     "Residual lag-1 ACF", "Prais-Winsten rho", "GLS-AR1 phi (REML)"),
                       "Value" = c(sprintf("%.4f", diag$dw_stat), fmt_p(diag$dw_p, style = "bare"), fmt_p(diag$bg1_p, style = "bare"), fmt_p(diag$bgP_p, style = "bare"),
                                 sprintf("%.4f", diag$rho1), sprintf("%s", if (isTRUE(routes$prais$ok)) sprintf("%.4f", routes$prais$rho) else display_na),
                                 sprintf("%s", if (isTRUE(routes$gls$ok)) sprintf("%.4f", routes$gls$phi) else display_na)), stringsAsFactors = FALSE)
autocorr_tbl_disp <- data.frame(
  "Method" = autocorr_tbl$label,
  "Level change (95% CI)" = display_ci(autocorr_tbl$level_estimate, autocorr_tbl$level_ci_low, autocorr_tbl$level_ci_high),
  "P value (level change)" = display_p(autocorr_tbl$level_p),
  "Change in slope (95% CI)" = display_ci(autocorr_tbl$slope_estimate, autocorr_tbl$slope_ci_low, autocorr_tbl$slope_ci_high),
  "P value (slope change)" = display_p(autocorr_tbl$slope_p),
  "Primary analysis" = ifelse(autocorr_tbl$primary, "Yes", "No"),
  "Notes" = ifelse(is.na(autocorr_tbl$note) | !nzchar(autocorr_tbl$note), display_na, autocorr_tbl$note),
  check.names = FALSE, stringsAsFactors = FALSE)
t4_footnote <- if (gaussian_branch) {
  fill("its.table4_footnote", list(se_method_label = se_method_label))
} else {
  c("Ordinary least squares and Newey-West share the same point estimates because the Newey-West correction changes only the variance.",
    sprintf("Prais-Winsten and generalised least squares are Gaussian-only methods and are not applicable to this %s outcome (see the 'Notes' column).", outcome_type),
    sprintf("The primary analysis uses %s; the other applicable row(s) are sensitivity analyses.", se_method_label))
}
diag_lines <- render_md_table(diag_tbl, title = "Table 4a. Residual autocorrelation diagnostics")
route_lines <- render_md_table(autocorr_tbl_disp,
                               title = "Table 4b. Estimation-method comparison", footnote = t4_footnote)
writeLines(enc2utf8(c(diag_lines, "", route_lines)), file.path(outdir, "tables", paste0(prefix, "_autocorrelation.md")), useBytes = TRUE)
utils::write.csv(autocorr_tbl, file.path(outdir, "tables", paste0(prefix, "_autocorrelation.csv")), row.names = FALSE)
utils::write.csv(diag_tbl, file.path(outdir, "tables", paste0(prefix, "_autocorrelation_diagnostics.csv")), row.names = FALSE)

## Table 4c: family sensitivity (negative binomial) -- P2 sec 2.2: "--family
## negbin always runs as one sensitivity tier, does not need user request".
## This module previously fit negbin_fit and never reported it anywhere,
## while Methods prose claimed it was "reported as a sensitivity analysis" --
## a fabricated claim about the deliverable. It is now an actual row.
family_sens_tbl <- NULL
if (!gaussian_branch) {
  primary_row <- data.frame(family = primary_family, level_estimate = b2_est$estimate, level_ci_low = b2_est$ci_low,
                            level_ci_high = b2_est$ci_high, level_p = b2_est$p_value, slope_estimate = b3_est$estimate,
                            slope_ci_low = b3_est$ci_low, slope_ci_high = b3_est$ci_high, slope_p = b3_est$p_value,
                            primary = TRUE, stringsAsFactors = FALSE)
  if (!is.null(negbin_fit)) {
    nb_co <- stats::coef(negbin_fit); nb_V <- stats::vcov(negbin_fit)
    nb_lev <- contrast_effect(nb_co, nb_V, list(level = 1), ratio = TRUE, ci_level = ci_level)
    nb_slp <- contrast_effect(nb_co, nb_V, list(slope = 1), ratio = TRUE, ci_level = ci_level)
    negbin_row <- data.frame(family = "negbin", level_estimate = nb_lev$estimate, level_ci_low = nb_lev$ci_low,
                             level_ci_high = nb_lev$ci_high, level_p = nb_lev$p_value, slope_estimate = nb_slp$estimate,
                             slope_ci_low = nb_slp$ci_low, slope_ci_high = nb_slp$ci_high, slope_p = nb_slp$p_value,
                             primary = FALSE, stringsAsFactors = FALSE)
    family_sens_tbl <- rbind(primary_row, negbin_row)
  } else {
    family_sens_tbl <- primary_row
  }
  family_sens_disp <- data.frame(
    "Model family" = family_sens_tbl$family,
    "Level change (95% CI)" = display_ci(family_sens_tbl$level_estimate, family_sens_tbl$level_ci_low, family_sens_tbl$level_ci_high),
    "P value (level change)" = display_p(family_sens_tbl$level_p),
    "Change in slope (95% CI)" = display_ci(family_sens_tbl$slope_estimate, family_sens_tbl$slope_ci_low, family_sens_tbl$slope_ci_high),
    "P value (slope change)" = display_p(family_sens_tbl$slope_p),
    "Primary analysis" = ifelse(family_sens_tbl$primary, "Yes", "No"),
    check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(family_sens_disp, title = "Table 4c. Family sensitivity",
                  footnote = if (is.null(negbin_fit)) "The negative binomial model (MASS::glm.nb) did not converge for this series; only the primary family is shown." else
                    "Point estimates can change materially between quasi-Poisson/Poisson and negative binomial (P2 sec 2.2); AIC does not arbitrate between a quasi-likelihood family and a full-likelihood family and is not used here for that purpose. This row is reported as a sensitivity check, never as the primary analysis.",
                  path = file.path(outdir, "tables", paste0(prefix, "_family_sensitivity.md")))
  utils::write.csv(family_sens_tbl, file.path(outdir, "tables", paste0(prefix, "_family_sensitivity.csv")), row.names = FALSE)
}

## Table 5: seasonality_sensitivity
season_sens_disp <- data.frame(
  "Seasonal adjustment" = season_sens_tbl$seasonality,
  "Level change (95% CI)" = display_ci(season_sens_tbl$level_estimate, season_sens_tbl$level_ci_low, season_sens_tbl$level_ci_high),
  "P value" = display_p(season_sens_tbl$level_p),
  "Residual degrees of freedom" = display_num(season_sens_tbl$residual_df, digits = 0),
  check.names = FALSE, stringsAsFactors = FALSE)
render_md_table(season_sens_disp, title = "Table 5. Seasonality sensitivity",
                footnote = sprintf("Dummy-variable indicators consume %s of %s residual degrees of freedom (%.1f%%) relative to the unadjusted model.",
                                   format(dummies_df_used), format(df0), dummies_df_pct %||% NA_real_),
                path = file.path(outdir, "tables", paste0(prefix, "_seasonality_sensitivity.md")))
utils::write.csv(season_sens_tbl, file.path(outdir, "tables", paste0(prefix, "_seasonality_sensitivity.csv")), row.names = FALSE)

## Table 6: impact_model_sensitivity (impact model x washout) + lag grid
impact_label <- c("level+slope" = "Level and slope change", "level" = "Level change only", "slope" = "Slope change only")
impact_grid_disp <- data.frame(
  "Impact model" = unname(impact_label[impact_grid_tbl$impact_model]),
  "Washout periods" = impact_grid_tbl$washout,
  "Level change (95% CI)" = display_ci(impact_grid_tbl$level_estimate, impact_grid_tbl$level_ci_low, impact_grid_tbl$level_ci_high),
  "P value (level change)" = display_p(impact_grid_tbl$level_p),
  "Change in slope (95% CI)" = display_ci(impact_grid_tbl$slope_estimate, impact_grid_tbl$slope_ci_low, impact_grid_tbl$slope_ci_high),
  "P value (slope change)" = display_p(impact_grid_tbl$slope_p),
  check.names = FALSE, stringsAsFactors = FALSE)
render_md_table(impact_grid_disp, title = "Table 6. Impact-model x washout sensitivity",
                footnote = "The lag dimension of this grid is reported separately in the lag-sensitivity table/figure below; washout=0 is always included alongside the requested --washout value.",
                path = file.path(outdir, "tables", paste0(prefix, "_impact_model_sensitivity.md")))
# Preserve the established machine-readable CSV schema for downstream users.
utils::write.csv(impact_grid_tbl[, c("impact_model", "washout", "level_estimate", "level_p", "slope_estimate", "slope_p")], file.path(outdir, "tables", paste0(prefix, "_impact_model_sensitivity.csv")), row.names = FALSE)
lag_grid_disp <- data.frame(
  "Assumed lag (periods)" = lag_grid_tbl$lag,
  "Level change (95% CI)" = display_ci(lag_grid_tbl$level_estimate, lag_grid_tbl$level_ci_low, lag_grid_tbl$level_ci_high),
  "P value" = display_p(lag_grid_tbl$level_p), check.names = FALSE, stringsAsFactors = FALSE)
render_md_table(lag_grid_disp, title = "Table 6b. Lag sensitivity",
                footnote = "The primary analysis always uses the a priori --lag (default 0); this grid is a sensitivity check, never a model-selection device (NEVER-08).",
                path = file.path(outdir, "tables", paste0(prefix, "_lag_sensitivity.md")))
utils::write.csv(lag_grid_tbl, file.path(outdir, "tables", paste0(prefix, "_lag_sensitivity.csv")), row.names = FALSE)
washout_disp <- data.frame(
  "Washout periods" = washout_tbl$washout,
  "Time points included" = washout_tbl$n,
  "Level change (95% CI)" = display_ci(washout_tbl$level_estimate, washout_tbl$level_ci_low, washout_tbl$level_ci_high),
  "P value" = display_p(washout_tbl$level_p), check.names = FALSE, stringsAsFactors = FALSE)
render_md_table(washout_disp, title = "Table 6c. Washout sensitivity", path = file.path(outdir, "tables", paste0(prefix, "_washout_sensitivity.md")))
utils::write.csv(washout_tbl, file.path(outdir, "tables", paste0(prefix, "_washout_sensitivity.csv")), row.names = FALSE)
## Table 7: placebo
if (!is.null(placebo_tbl) && nrow(placebo_tbl)) {
  placebo_disp <- data.frame(
    "Placebo interruption date" = placebo_tbl$placebo_label,
    "Time points included" = placebo_tbl$n,
    "Level change (95% CI)" = display_ci(placebo_tbl$level_estimate, placebo_tbl$level_ci_low, placebo_tbl$level_ci_high),
    "P value" = display_p(placebo_tbl$level_p), check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(placebo_disp, title = "Table 7. Placebo interruption dates", footnote = fill("its.table7_footnote"),
                  path = file.path(outdir, "tables", paste0(prefix, "_placebo.md")))
  utils::write.csv(placebo_tbl, file.path(outdir, "tables", paste0(prefix, "_placebo.csv")), row.names = FALSE)
} else {
  writeLines(c("**Table 7. Placebo interruption dates**", "", "Not computed: the pre-intervention period is too short (< 7 points) to place 3 placebo dates at least 3 periods from the true intervention and 4 periods from the series start."),
             file.path(outdir, "tables", paste0(prefix, "_placebo.md")))
}

## Table 8: fitted_series (MUST-13)
utils::write.csv(fitted_series, file.path(outdir, "tables", paste0(prefix, "_fitted_series.csv")), row.names = FALSE)

# =============================================================== figures ====

## Figure 1: counterfactual (the module's headline figure, MUST-12)
build_fig_counterfactual <- function(fs, tp, washout, outcome_label, outcome_unit, time_unit, intervention_label, intervention_date, ci_level) {
  fs$segment <- factor(fs$segment, levels = c("pre", "post"))
  p <- ggplot2::ggplot(fs, ggplot2::aes(x = time)) +
    ggplot2::geom_point(ggplot2::aes(y = observed, shape = "Observed values"), size = 2, fill = "white", color = "grey20") +
    ggplot2::geom_line(ggplot2::aes(y = fitted, group = segment, color = "Fitted trend"), linewidth = 1) +
    ggplot2::geom_ribbon(data = fs[fs$segment == "post", ], ggplot2::aes(ymin = cf_lo, ymax = cf_hi, fill = sprintf("Counterfactual %d%% CI", round(100 * ci_level))), alpha = 0.15) +
    ggplot2::geom_line(data = fs[fs$segment == "post", ], ggplot2::aes(y = counterfactual, color = "Counterfactual"), linetype = "dashed", linewidth = 1) +
    ggplot2::geom_vline(xintercept = tp + 0.5, linetype = "dotted", color = "grey30") +
    ## Intervention label: horizontal, top-left of the dotted line, inside
    ## the panel (a rotated label at the series maximum overprinted the
    ## fitted curve -- 2026-08-22 figure audit).
    ggplot2::annotate("label", x = tp + 0.5, y = Inf, label = sprintf("%s (%s)", intervention_label, intervention_date),
                      vjust = 1.3, hjust = 1.05, size = 3, color = "grey30", fill = "white", label.size = 0) +
    ## One untitled legend: the three scales share an empty name so ggplot
    ## merges them into a single key row (three "Figure elements" legends
    ## overflowed the page width -- 2026-08-22 figure audit).
    ggplot2::scale_color_manual(name = NULL, values = c("Fitted trend" = "#2b6cb0", "Counterfactual" = "#c05621")) +
    ggplot2::scale_fill_manual(name = NULL, values = stats::setNames("#c05621", sprintf("Counterfactual %d%% CI", round(100 * ci_level)))) +
    ggplot2::scale_shape_manual(name = NULL, values = c("Observed values" = 21)) +
    ggplot2::labs(x = ucfirst(time_unit), y = sprintf("%s%s", ucfirst(outcome_label), if (nzchar(outcome_unit)) sprintf(" (%s)", outcome_unit) else ""),
                 title = "Interrupted time series") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal", legend.title = ggplot2::element_blank())
  if (isTRUE(washout > 0)) {
    p <- p + ggplot2::annotate("rect", xmin = tp + 0.5, xmax = tp + washout + 0.5, ymin = -Inf, ymax = Inf, alpha = 0.08, fill = "grey50")
  }
  invisible(p)
}
p1 <- build_fig_counterfactual(fitted_series, tp, washout, outcome_label$value, outcome_unit$value, time_unit$value,
                               intervention_label$value, opt[["intervention-time"]], ci_level)
fp1 <- file.path(outdir, "figures", paste0(prefix, "_counterfactual.png"))
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(fp1, plot = p1, width = 8, height = 5, dpi = 300, bg = "white")
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(sub("\\.png$", ".pdf", fp1), plot = p1, width = 8, height = 5)

## Figure 2: residual diagnostics (3-panel base graphics; explicit device hygiene)
fp2 <- file.path(outdir, "figures", paste0(prefix, "_residual_diagnostics.png"))
draw_residual_diagnostics <- function() {
  op <- graphics::par(mfrow=c(1,3),mar=c(4.5,5,3.5,1));on.exit(graphics::par(op),add=TRUE)
  resid_v <- diag_resid(primary_fit)
  graphics::plot(md_fit$time,resid_v,
    xlab=if(ms_content_p1_active()) ms_content_label(opt[["time-var"]]) else "Time",
    ylab=if(ms_content_p1_active()) paste("Residual",ms_content_label(opt$outcome),sep="\n") else "Residual",
    main=if(ms_content_p1_active()) "A" else "Residuals vs time",pch=16)
  graphics::abline(h=0,lty=2,col="grey50")
  stats::acf(resid_v,main="ACF",lag.max=diag$max_lag)
  stats::pacf(resid_v,main="PACF",lag.max=diag$max_lag)
}
if(ms_content_p1_active()) {
  attr(draw_residual_diagnostics,"content_variables") <- c(opt[["time-var"]],opt$outcome)
  attr(draw_residual_diagnostics,"content_title") <- "";attr(draw_residual_diagnostics,"content_caption") <- ""
  attr(draw_residual_diagnostics,"content_reference") <- "Residuals and lag correlations are compared with zero; autocorrelation reference limits are diagnostic, not effect confidence intervals."
  ms_content_base_save(fp2,sub("\\.png$",".pdf",fp2),draw_residual_diagnostics,width=11,height=4.2,res=150)
} else {
  grDevices::png(fp2,width=1500,height=500,res=150,bg="white")
  draw_residual_diagnostics();invisible(grDevices::dev.off())
}

## Figure 3 (conditional): lag sensitivity
if (nrow(lag_grid_tbl) > 1) {
  p3 <- ggplot2::ggplot(lag_grid_tbl, ggplot2::aes(x = factor(lag), y = level_estimate)) +
    ggplot2::geom_hline(data = data.frame(yintercept = null_val, element = "No change (0)"), ggplot2::aes(yintercept = yintercept, linetype = element), color = "grey50") +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = level_ci_low, ymax = level_ci_high, shape = "Estimate with 95% CI")) +
    ggplot2::scale_linetype_manual(name = "Plot elements", values = c("No change (0)" = "dashed")) +
    ggplot2::scale_shape_manual(name = "Plot elements", values = c("Estimate with 95% CI" = 16)) +
    ggplot2::labs(x = sprintf("Assumed lag (%s)", time_unit_plural), y = sprintf("Immediate level change in %s", outcome_label$value), title = "Lag sensitivity") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
  fp3 <- file.path(outdir, "figures", paste0(prefix, "_lag_sensitivity.png"))
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(fp3, plot = p3, width = 6, height = 4, dpi = 300, bg = "white")
}

# =================================================================== QC ====
n_used_fit <- n_used
it03_min_seg <- min(n_pre, n_post)
software_pkgs <- c("sandwich", "lmtest", "nlme", "prais", "tsModel")
if (!gaussian_branch) software_pkgs <- c(software_pkgs, "MASS", "AER")
software_pkgs_txt <- software_statement(software_pkgs, alpha = alpha)

qc_ctx <- list(tp = tp, n = n, n_pre = n_pre, n_post = n_post, resid_df = resid_df, n_gaps = ti$n_gaps, n_dup = ti$n_dup,
              gap_list = ti$gap_list, modal_interval = ti$modal_interval, impact_model_user_specified = impact_model_user_specified,
              impact_model = impact_model, diag = diag, autocorr_present = autocorr_present, se_method = se_method,
              se_disagree = se_disagree, se_disagree_txt = se_disagree_txt, alpha = alpha, hac_lag = hac_lag,
              hac_lag_source = hac_lag_source, time_unit_plural = time_unit_plural, dispersion = dispersion,
              family_requested = if (family_explicit) family_requested else "quasipoisson", outcome_type = outcome_type,
              has_denominator = has_denom, season_resid_autocorr = season_resid_autocorr, season_resid_max_acf = season_resid_max_acf,
              season_resid_max_acf_lag = season_resid_max_acf_lag, dummies_df_used = dummies_df_used, df0 = df0,
              dummies_df_pct = dummies_df_pct, dummies_df_pct_gt25 = dummies_df_pct_gt25, horizon_extrapolates = horizon_extrapolates,
              horizon_extrapolates_which = paste(horizon_extrapolates_which, collapse = ", "), cf_width_first = sprintf("%.2f", cf_width_first),
              cf_width_last = sprintf("%.2f", cf_width_last), placebo_any_significant = placebo_any_significant,
              placebo_sig_which = placebo_sig_which, placebo_sig_p_txt = placebo_sig_p_txt, sens_grid_unstable = sens_grid_unstable,
              sens_grid_lo = sens_grid_lo, sens_grid_hi = sens_grid_hi, intervention_rationale = opt[["intervention-rationale"]],
              missing_labels = missing_labels)
qc <- build_qc(qc_ctx)
# MUST-02's own note: on the ratio scale b2/b3 are already exp()'d rate
# ratios, so the same-period level change is the PRODUCT b2 * b3 (equivalent
# to exp(log(b2) + log(b3))), never the sum b2 + b3 -- that would silently
# add a ratio to a log-ratio, which independent worked examples in this
# module's own gate testing showed is wrong by more than rounding (a
# from-scratch lag-1 refit landed at the b2*b3 answer, not the b2+b3 one).
extra_notes <- if (ratio_scale) sprintf(
  "MUST-02 (intervention-at-period): under --intervention-at-period same-period, the level-change rate ratio would be b2 x b3 = %s (b3, the slope-change rate ratio, = %s).",
  fmt_num_generic(b2_est$estimate * b3_est$estimate), fmt_num_generic(b3_est$estimate)) else sprintf(
  "MUST-02 (intervention-at-period): under --intervention-at-period same-period, the level-change coefficient would be b2 + b3 = %s (delta = the slope-change coefficient, %s).",
  fmt_num_generic(b2_est$estimate + b3_est$estimate), fmt_num_generic(b3_est$estimate))
render_qc_md(qc, path = file.path(outdir, "qc", paste0(prefix, "_qc.md")), extra_notes = extra_notes)
utils::write.csv(qc, file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

gls_line <- if (gaussian_branch) sprintf("ok: %s", isTRUE(routes$gls$ok)) else sprintf(
  "ok: %s (not applicable: GLS-AR1 is a Gaussian-only method; this run's outcome is %s)", isTRUE(routes$gls$ok), outcome_type)
fit_log <- c("# Fit log", "", "## Prais-Winsten iteration trace", "", if (isTRUE(routes$prais$ok)) routes$prais$log else (routes$prais$log %||% "not applicable"),
             "", "## GLS convergence", "", gls_line)
writeLines(fit_log, file.path(outdir, "qc", paste0(prefix, "_fit_log.txt")))

# MUST-05: qc/*_family_comparison.md -- poisson vs quasi-Poisson, model-native SE, side by side.
if (!is.null(dispersion_cmp_tbl)) {
  dispersion_cmp_disp <- dispersion_cmp_tbl; dispersion_cmp_disp$level_p <- fmt_p_col(dispersion_cmp_tbl$level_p)
  render_md_table(dispersion_cmp_disp, title = "Poisson vs quasi-Poisson: level-change rate ratio, model-native standard errors",
                  footnote = sprintf("Point estimates are identical; only the standard error (and hence the CI width and P value) differs, by a factor of sqrt(dispersion) = %s (dispersion = %s). This comparison uses each family's own model-native variance; it does NOT reflect the interval this run actually reports if --se-method hac (the default) was used, because the Newey-West sandwich variance is dispersion-invariant and gives the same interval for both families -- see qc/*_qc.md IT-11.",
                                     fmt_num_generic(sqrt(dispersion), digits = 4), fmt_num_generic(dispersion, digits = 4)),
                  path = file.path(outdir, "qc", paste0(prefix, "_family_comparison.md")))
  utils::write.csv(dispersion_cmp_tbl, file.path(outdir, "qc", paste0(prefix, "_family_comparison.csv")), row.names = FALSE)
}

allow_override <- .ms_cli_bool(opt[["allow-qc-override"]])
qc_blocking <- any(qc$blocking)
if (qc_blocking && !allow_override) {
  msg("[warn] high-severity QC finding(s) present (%s); draft withheld. Re-run with --allow-qc-override to produce it anyway.",
      paste(qc$id[qc$blocking], collapse = ", "))
}

# ============================================================== provenance ====
writeLines(c("its-analysis provenance", "========================", "",
            sprintf("R version: %s", R.version.string),
            sprintf("Packages: %s", paste(sprintf("%s %s", software_pkgs, vapply(software_pkgs, function(p) as.character(utils::packageVersion(p)), character(1))), collapse = ", ")),
            sprintf("intervention_time (raw): %s -> tp=%d (at_period=%s)", opt[["intervention-time"]], tp, at_period),
            sprintf("se_method: %s", se_method), sprintf("hac_lag: %d (source=%s)", hac_lag, hac_lag_source),
            sprintf("season: kind=%s harmonics=%d period=%d", season_kind, n_harmonics, season_period),
            sprintf("impact_model: %s (source=%s)", impact_model, if (impact_model_user_specified) "user" else "default"),
            sprintf("family: requested=%s used=%s dispersion=%.4f scaled=%s", family_requested, primary_family, dispersion, dispersion_scaled),
            sprintf("seed: %d", seed), sprintf("model_spec_hash: %s", spec_hash),
            sprintf("allow_qc_override: %s", allow_override)),
          file.path(outdir, "provenance", "session_info.txt"))
spec_used <- list(data = opt[["data"]], its = list(time_var = time_var, outcome = outcome_var, intervention_time = opt[["intervention-time"]],
  outcome_type = outcome_type, denominator = opt[["denominator"]], data_source = data_source$value, setting = setting$value, outcome_definition = outcome_definition$value, family = primary_family, season_period = season_period,
  seasonality = season_kind, harmonics = n_harmonics, impact_model = impact_model, lag = lag, washout = washout,
  se_method = se_method, hac_lag = hac_lag, horizons = horizons, lags = lags, output = list(outdir = outdir, prefix = prefix, alpha = alpha, ci_level = ci_level, seed = seed)))
if (requireNamespace("yaml", quietly = TRUE)) {
  yaml::write_yaml(spec_used, file.path(outdir, "provenance", "spec_used.yaml"))
} else {
  writeLines(deparse(spec_used), file.path(outdir, "provenance", "spec_used.yaml"))
}

# =================================================================== draft ====
if (!qc_blocking || allow_override) {
  draft_ctx <- list(time_unit = time_unit$value, time_unit_plural = time_unit_plural, intervention_label = intervention_label$value,
    intervention_date = opt[["intervention-time"]], outcome_label = outcome_label$value, outcome_unit = outcome_unit$value,
    data_source = data_source$value, setting = setting$value, outcome_definition = outcome_definition$value,
    n = n, n_pre = n_pre, n_post = n_post, outcome_type = outcome_type, impact_model = impact_model,
    impact_model_user_specified = impact_model_user_specified, season_kind = season_kind, n_harmonics = n_harmonics,
    season_period = season_period, season_unit_plural = season_unit_plural, se_method = se_method, hac_lag = hac_lag,
    hac_lag_source = hac_lag_source, software_pkgs_txt = software_pkgs_txt, alpha = alpha, denominator_label = denom_label$value,
    denominator_unit = denom_unit$value, rate_multiplier = rate_multiplier, dispersion = dispersion, dispersion_scaled = dispersion_scaled,
    eff = eff, horizon_sentences = horizon_sentences, diag = diag, se_disagree = se_disagree, se_disagree_p_hac = se_disagree_p_hac,
    se_disagree_p_gls = se_disagree_p_gls, t_autocorr_ref = "4", unit_word = unit_word$value, washout = washout,
    it03_triggered = it03_min_seg >= 3 && it03_min_seg <= 11, it18_triggered = sens_grid_unstable, lag = lag,
    t_sens_ref = "6b", it14_triggered = season_resid_autocorr, it16_triggered = horizon_extrapolates,
    horizon_extrapolates_which = paste(horizon_extrapolates_which, collapse = ", "), date_start = ti$raw_label[1],
    date_end = ti$raw_label[n], ci_level = ci_level, cf_width_first = sprintf("%.2f", cf_width_first),
    cf_width_last = sprintf("%.2f", cf_width_last), H_start = H_start, H_end = H_end, multi_horizon = length(horizons) > 1,
    se_method_label = se_method_label, has_denominator = has_denom, primary_family = primary_family, negbin_reported = !is.null(negbin_fit))
  methods_txt <- build_methods_draft(draft_ctx)
  results_txt <- build_results_draft(draft_ctx)
  limitations_txt <- build_limitations_draft(draft_ctx)
  legend_txt <- figure_legend_counterfactual(draft_ctx)
  draft_full <- paste(c(methods_txt, results_txt, limitations_txt, paste0("## Figure legend\n\n", legend_txt)), collapse = "\n\n")
  writeLines(enc2utf8(draft_full), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)
} else {
  writeLines("Draft withheld: high-severity QC finding(s) present. Re-run with --allow-qc-override to produce it anyway (see qc/*_qc.md).",
             file.path(outdir, "draft", paste0(prefix, "_draft.md")))
}

# ============================================================== results.json ====
results <- list(n = n, n_pre = n_pre, n_post = n_post, tp = tp, outcome_type = outcome_type, family = primary_family,
                dispersion = dispersion, se_method = se_method, hac_lag = hac_lag, b1 = eff$b1, b2 = eff$b2, b3 = eff$b3,
                horizons = horizon_tbl, autocorrelation = autocorr_tbl, dw = list(stat = diag$dw_stat, p = diag$dw_p, rho1 = diag$rho1),
                model_spec_hash = spec_hash, qc_blocking = qc_blocking)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(results, file.path(outdir, paste0(prefix, "_results.json")), auto_unbox = TRUE, digits = 10, na = "null")
} else {
  writeLines(deparse(results), file.path(outdir, paste0(prefix, "_results.json")))
}

msg("[ok] its-analysis complete: n=%d (pre=%d/post=%d), family=%s, se_method=%s, level_change=%.4f (%s).",
    n, n_pre, n_post, primary_family, se_method, b2_est$estimate, fmt_p(b2_est$p_value, style = "bare"))

ms_content_fitted_levels(primary_fit)
ms_content_finish()
