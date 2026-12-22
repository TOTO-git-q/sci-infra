#!/usr/bin/env Rscript
# run_trend.R -- one-command population-level temporal trend analysis for
# continuous cross-sectional survey data (NHANES-style cycles and similar).
#
# Produces: the weighted trend-test triplet (linear / orthogonal-polynomial /
# omnibus), an age-standardized cycle-level estimate table, joinpoint
# segmentation with a dual-formula AAPC, the trend figure, an effect table in
# the suite's canonical schema, and Methods/Results/legend drafts.
#
# Usage:
#   Rscript run_trend.R --data d.csv --outcome obese --outcome-type binary \
#     --cycle-var cycle --age-var age --weights WTMEC2YR \
#     --svy-strata SDMVSTRA --svy-psu SDMVPSU --outdir out/
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  source(file.path(here, "trend_core.R"))
  .load_shared_survey_design(here)
  source(file.path(here, "..", "..", "_shared", "scripts", "report_engine.R"))
  source(file.path(here, "..", "..", "_shared", "scripts", "run_record.R"))
  source(file.path(here, "..", "..", "_shared", "scripts", "effect_table.R"))
  source(file.path(here, "..", "..", "_shared", "scripts", "render_md.R"))
  source(file.path(here, "trend_plot.R"))
  source(file.path(here, "trend_report.R"))
  source(file.path(here, "trend_qc.R"))
}))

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

USAGE <- "
Population-level temporal trend analysis (medstat / trend-analysis skill)

Required
  --data PATH             CSV (or .rds), one row per participant
  --outcome NAME          outcome column (0/1 for binary/prevalence, numeric for continuous)
  --cycle-var NAME        column identifying the survey cycle each row belongs to
                          (NHANES-style codes such as '2015-2016', or plain years)

Design
  --outcome-type continuous|binary  default: auto-detected from the data
  --covars a,b,c          adjustment covariates for the trend-test models
  --weights NAME          sampling-weight column (omit for an unweighted/SRS analysis)
  --svy-strata NAME       survey strata column
  --svy-psu NAME          survey PSU/cluster column
  --cycle-weight-map a=s,b=s  explicit cycle-span overrides (years), e.g. for
                          1999-2000/2001-2002 which NCHS does not span-merge automatically.
                          Plain 4-digit-year cycle codes default to a 1-year span
                          automatically (an annual survey) unless overridden here.
  --cycle-years a=y,b=y   explicit cycle -> mid-year map, overrides auto-parsing of
                          'YYYY-YYYY'-style codes

Age standardization
  --age-var NAME          age column; supplying this turns on age standardization
  --age-std on|off        default: on iff --age-var is given

Trend / joinpoint
  --strata-var NAME       optional stratification variable: a side-by-side figure, each
                          panel with its own crude/standardized series and its own
                          joinpoint run
  --joinpoint auto|yes|no default 'auto': attempted only when >=4 cycles are present
  --joinpoint-kmax N      max breakpoints to consider (default: as many as the data support)
  --aapc-se clegg|muggeo  which AAPC variance formula is primary in the prose (default clegg);
                          both are always computed and tabulated side by side
  --alpha A               significance level, strictly between 0 and 1 (default 0.05)

Labels (cosmetic only -- never change what is computed)
  --outcome-label TEXT       human-readable outcome name for prose/titles/axis (default: --outcome)
  --covar-labels a=A,b=B     human-readable covariate names for prose (default: the column names)

Output
  --outdir PATH           output directory (default ./trend_output)
  --prefix TEXT           filename prefix (default 'trend')
  --lang en|cn|both       language of the drafted Methods/Results (default en)
  --seed N                random seed (default 20260814)
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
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
  for (key in c("force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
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
  if (is.null(opt[["covar-labels"]]) && length(map)) opt[["covar-labels"]] <- paste(names(map),map,sep="=",collapse=",")
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --aapc-se VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --age-std VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --age-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covar-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-weight-map VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-years VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --joinpoint VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --joinpoint-kmax VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --strata-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

# QC input for TR-12 (tests/audit-findings.md MINOR 1): a flag this engine
# never reads is currently accepted silently -- '--age_var age' (underscore
# instead of hyphen) parses into an unread key and the whole run proceeds with
# no age standardization at all. The parse is deliberately left permissive
# here (rejecting it outright would change existing behaviour); the QC report
# names the unread flag instead.
.KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force", "help", "data", "outcome", "cycle-var", "outcome-type", "covars",
                  "weights", "svy-strata", "svy-psu", "cycle-weight-map", "cycle-years",
                  "age-var", "age-std", "strata-var", "joinpoint", "joinpoint-kmax",
                  "aapc-se", "alpha", "outcome-label", "covar-labels", "outdir",
                  "prefix", "lang", "seed")
unknown_flags <- setdiff(names(opt), .KNOWN_FLAGS)

need <- c("data", "outcome", "cycle-var")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}

csv_list <- function(v) {
  if (is.null(v)) return(NULL)
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}
kv_map <- function(v) {
  if (is.null(v)) return(NULL)
  parts <- csv_list(v)
  kv <- strsplit(parts, "=", fixed = TRUE)
  vals <- vapply(kv, function(x) as.numeric(x[2]), numeric(1))
  stats::setNames(vals, vapply(kv, function(x) x[1], character(1)))
}
# Same shape as kv_map() but keeps the value as text -- used for
# --covar-labels, where the right-hand side is a display string, not a
# number.
kv_map_str <- function(v) {
  if (is.null(v)) return(NULL)
  parts <- csv_list(v)
  kv <- strsplit(parts, "=", fixed = TRUE)
  vals <- vapply(kv, function(x) paste(x[-1], collapse = "="), character(1))
  stats::setNames(vals, vapply(kv, function(x) x[1], character(1)))
}
num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])

outdir <- opt[["outdir"]] %||% "trend_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "trend"
ms_run_start(outdir, prefix, module = "trend-analysis")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"trend-analysis",outdir,prefix)
alpha  <- num_opt("alpha", 0.05)
# BUGFIX (tests/audit-findings.md B4): --alpha previously had no validation
# at all -- 1.5 silently produced inverted "95% CI" intervals, "abc"/empty
# silently produced NA everywhere, 0 gave infinite intervals -- and every
# CI/legend/Methods label was hardcoded to "95%" regardless of the alpha
# actually used. The hardcoded labels are fixed at the point they are
# rendered (trend_report.R's .ci_pct_label()); this stop() closes the
# validation gap.
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  stop(sprintf("MS_INVALID_PARAMETER: --alpha must be a finite number strictly between 0 and 1 (got '%s').",
              opt[["alpha"]] %||% "<missing>"), call. = FALSE)
}
seed   <- num_opt("seed", 20260814)
set.seed(seed)
lang <- opt[["lang"]] %||% "en"
aapc_primary <- opt[["aapc-se"]] %||% "clegg"
if (!aapc_primary %in% c("clegg", "muggeo")) {
  stop("MS_INVALID_PARAMETER: --aapc-se must be 'clegg' or 'muggeo'.", call. = FALSE)
}
if (!is.null(opt[["age-std"]]) && !opt[["age-std"]] %in% c("on", "off")) {
  stop("MS_INVALID_PARAMETER: --age-std must be 'on' or 'off'.", call. = FALSE)
}

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_MISSING_COLUMNS: file not found: %s", opt[["data"]]), call. = FALSE)
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE)
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

outcome <- opt[["outcome"]]; cycle_var <- opt[["cycle-var"]]
covars <- csv_list(opt[["covars"]]) %||% character(0)
age_var <- opt[["age-var"]]
strata_var <- opt[["strata-var"]]

# Human-readable labels for prose/titles/axes only -- `outcome`/`covars`
# (the actual column names) are still what every computation uses.
# BUGFIX (acceptance report finding): raw column names such as "obese" or
# "male" previously appeared verbatim in Methods/Results/figure text with
# no way to override them.
outcome_label <- opt[["outcome-label"]] %||% outcome
covar_label_map <- kv_map_str(opt[["covar-labels"]])
covar_labels <- if (length(covars)) {
  vapply(covars, function(cv) {
    if (!is.null(covar_label_map) && cv %in% names(covar_label_map)) covar_label_map[[cv]] else cv
  }, character(1))
} else character(0)

needed <- unique(c(outcome, cycle_var, covars, age_var, strata_var,
                   opt[["weights"]], opt[["svy-strata"]], opt[["svy-psu"]]))
needed <- needed[!is.na(needed) & nzchar(needed)]
miss <- setdiff(needed, names(dat))
if (length(miss)) stop(sprintf("MS_MISSING_COLUMNS: %s", paste(miss, collapse = ", ")), call. = FALSE)

outcome_type <- opt[["outcome-type"]]
if (is.null(outcome_type)) {
  uv <- unique(dat[[outcome]][!is.na(dat[[outcome]])])
  outcome_type <- if (length(uv) <= 2 && all(uv %in% c(0, 1))) "binary" else "continuous"
}
if (!outcome_type %in% c("continuous", "binary")) {
  stop("MS_INVALID_PARAMETER: --outcome-type must be 'continuous' or 'binary'.", call. = FALSE)
}
# QC input for TR-11 (tests/audit-findings.md MINOR 11): auto-detection only
# recognises a 0/1 coding, so a 1/2-coded binary outcome is silently typed
# continuous and reported as a "mean level".
outcome_type_given <- !is.null(opt[["outcome-type"]])
outcome_n_levels <- length(unique(dat[[outcome]][!is.na(dat[[outcome]])]))
msg("[1/7] outcome '%s' treated as %s (n = %d rows read)", outcome, outcome_type, nrow(dat))

# 2017-March 2020 hard stop, even for an unweighted analysis (S7 pitfall #3).
guard_cycle_codes(dat[[cycle_var]])

# ---------------------------------------------------------- cycle ordering ---
cyc_codes <- sort(unique(as.character(dat[[cycle_var]])))
override_years <- kv_map(opt[["cycle-years"]])
parse_one_year <- function(code) {
  if (!is.null(override_years) && code %in% names(override_years)) return(unname(override_years[code]))
  m <- regmatches(code, regexec("^(19|20)([0-9]{2})[^0-9]*(19|20)?([0-9]{2})$", code))[[1]]
  if (length(m) == 5 && nzchar(m[4])) {
    y1 <- as.numeric(paste0(m[2], m[3])); y2 <- as.numeric(paste0(m[4], m[5]))
    return((y1 + y2) / 2)
  }
  if (grepl("^[0-9]{4}$", code)) return(as.numeric(code))
  NA_real_
}
cycle_years <- stats::setNames(as.list(vapply(cyc_codes, parse_one_year, numeric(1))), cyc_codes)
bad_years <- names(cycle_years)[!is.finite(unlist(cycle_years))]
if (length(bad_years)) {
  stop(sprintf(paste0("MS_INVALID_PARAMETER: could not infer a mid-year for cycle code(s): %s. ",
                      "Supply --cycle-years \"%s=YYYY,...\" explicitly."),
              paste(bad_years, collapse = ", "), bad_years[1]), call. = FALSE)
}
cycles_ordered <- cyc_codes[order(unlist(cycle_years))]
msg("      %d cycles, %s to %s (mid-years %.1f-%.1f)", length(cycles_ordered),
    cycles_ordered[1], cycles_ordered[length(cycles_ordered)],
    min(unlist(cycle_years)), max(unlist(cycle_years)))

# age_std_used is decided from the arguments alone, before the design is
# built, because it now gates both (a) which columns must be complete-case
# (see design_cc below) and (b) whether age_standardize_table() ever runs.
age_std_used <- !is.null(age_var) && !identical(opt[["age-std"]], "off")

# ------------------------------------------------------------------ design ---
weighted <- !is.null(opt[["weights"]])
wt_col <- opt[["weights"]]
if (!weighted) {
  wt_col <- ".ms_unit_weight"
  dat[[wt_col]] <- 1
  msg("      no --weights supplied: analysis is unweighted (simple-random-sample design).")
}

# BUGFIX (tests/audit-findings.md B7): plain 4-digit-year cycle codes are an
# advertised, documented use case (this script's own --cycle-var help,
# SKILL.md's description) but previously could not run at all, because
# build_design(..., cycle_var=) is unconditional and cycle_merge_coefficients()
# demands a resolvable NCHS span for every code -- which a plain year never
# has. Two-part fix:
#   (a) when EVERY cycle code present is a plain 4-digit year (never for a
#       mix with NHANES-style codes, to avoid guessing on a genuinely
#       ambiguous dataset), default each to a 1-year span (an annual
#       survey) unless the user already supplied that code an explicit
#       --cycle-weight-map entry;
#   (b) skip cycle_var (and therefore the whole merge-coefficient step)
#       entirely on the UNWEIGHTED path, where every row's weight is
#       already a flat 1 regardless of cycle and a merge coefficient would
#       be mathematically inert -- guard_cycle_codes() above already
#       enforces the 2019-March2020 rule independently of build_design(),
#       so that protection is not lost by skipping cycle_var here.
user_cwm <- kv_map(opt[["cycle-weight-map"]])
cwm <- user_cwm
auto_span_codes <- character(0)   # QC input for TR-14
if (weighted) {
  all_plain_year <- length(cyc_codes) > 0 && all(grepl("^[0-9]{4}$", cyc_codes))
  if (all_plain_year) {
    need_default <- setdiff(cyc_codes, names(user_cwm))
    if (length(need_default)) {
      auto_span_codes <- need_default
      auto_cwm <- stats::setNames(rep(1, length(need_default)), need_default)
      msg(paste0("      NOTE: every cycle code is a plain 4-digit year; defaulting each to a 1-year ",
                "merge span (an annual survey design). Override with --cycle-weight-map if these ",
                "rounds are not annual/equal-span."))
      cwm <- c(user_cwm, auto_cwm)
    }
  }
}
if (!length(cwm)) cwm <- NULL

design <- if (weighted) {
  build_design(dat, weights = wt_col, svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]],
              cycle_var = cycle_var, cycle_weight_map = cwm)
} else {
  build_design(dat, weights = wt_col, svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]],
              cycle_var = NULL, cycle_weight_map = NULL)
}
msg("[2/7] survey design built (weighted = %s)", weighted)

# BUGFIX (tests/audit-findings.md M5): the trend test (svyglm, listwise
# deletion on outcome+covariates) and the age-standardized series (na.rm on
# outcome+age only) used to draw from different complete-case sets with no
# warning and no N column anywhere -- a direct violation of SKILL.md's own
# final Hard rule ("Never let the figure, the tables, and the drafted text
# come from differently specified models ... different complete-case
# sets"). Harmonize once, here, via the shared safe_domain(), and use this
# single domain for the trend test, the age standardization (or crude
# fallback), and the --strata-var panels.
complete_vars <- unique(c(outcome, covars, if (isTRUE(age_std_used)) age_var else NULL))
design_cc <- safe_domain(design, complete_vars = complete_vars,
                         label = sprintf("complete-case on %s", paste(complete_vars, collapse = ", ")))
n_kept <- attr(design_cc, "ms_domain_n_kept")
n_excluded <- nrow(dat) - n_kept
ms_flow_input(nrow(dat), analysis_id = "*")
ms_flow_exclude(n_excluded, "Incomplete trend variables or survey domain eligibility", analysis_id = "*")
ms_flow_analysed(n_kept, analysis_id = "*")
if (n_excluded > 0) {
  msg("      complete-case domain: %d of %d rows retained (%d excluded for missing %s).",
      n_kept, nrow(dat), n_excluded, paste(complete_vars, collapse = ", "))
}

# ---------------------------------------------------------- trend test ------
msg("[3/7] weighted trend test: linear + orthogonal-polynomial + omnibus")
tt <- weighted_trend_test(design_cc, outcome, cycle_var, cycles_ordered, covars = covars,
                          outcome_type = outcome_type, alpha = alpha)
msg("      linear: estimate = %.4g (P %s) | omnibus (%d df): P %s",
    tt$linear$estimate, .pbare2(tt$linear$p), tt$k - 1, .pbare2(tt$omnibus$p))
if (isTRUE(tt$discordant)) {
  msg("      NOTE: linear trend is non-significant but the omnibus test is: pattern is likely non-monotonic (see joinpoint).")
}
if (!is.null(tt$poly_quad)) {
  msg("      quadratic (curvature) term: estimate = %.4g (P %s)", tt$poly_quad$estimate, .pbare2(tt$poly_quad$p))
}

# ------------------------------------------------------ age standardization --
# BUGFIX (tests/audit-findings.md B3): this used to branch on
# `!is.null(age_var)` for whether to RUN age_standardize_table(), while the
# figure/prose branched on age_std_used -- so `--age-std off` silently
# standardized anyway: astab$std_est held standardized values, joinpoint and
# the AAPC were computed on the standardized series, the figure plotted the
# crude series (use_standardized = age_std_used = FALSE), and Methods said
# "crude" while Results quoted the standardized numbers. Both what RUNS and
# what gets REPORTED now branch on the same single flag, age_std_used.
if (is.null(age_var)) {
  msg("[4/7] age standardization skipped (no --age-var); crude weighted estimates only.")
} else if (!age_std_used) {
  msg("[4/7] age standardization skipped (--age-std off); crude weighted estimates only.")
} else {
  msg("[4/7] age standardization: direct method, %s", STD_POP_SOURCE)
}
if (age_std_used) {
  astab <- age_standardize_table(design_cc, outcome, age_var, cycle_var, cycles_ordered, cycle_years,
                                 outcome_type = outcome_type, alpha = alpha)
  if (any(astab$renormalized)) {
    msg("      NOTE: the data do not cover all 19 standard age groups; standard-population weights were renormalized to the groups present (see table).")
  }
} else {
  # No age standardization (either no --age-var, or --age-std off): fall
  # back to per-cycle crude estimates only, in the same table shape so
  # downstream plotting/reporting code has one code path.
  rows <- lapply(seq_along(cycles_ordered), function(i) {
    cyc <- cycles_ordered[i]
    # BUGFIX (tests/audit-findings.md B5): subset(design, get(cycle_var) ==
    # cyc) is NSE evaluated against design$variables first, so a data
    # column literally named "cyc" (an entirely ordinary name) would
    # silently shadow this loop variable and return the pooled estimate
    # for every cycle. Compute the keep vector with `[[` (never NSE) and
    # index the design directly.
    keep <- design_cc$variables[[cycle_var]] == cyc
    sub <- design_cc[keep, ]
    old_lonely <- getOption("survey.lonely.psu"); options(survey.lonely.psu = "adjust")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    # BUGFIX (fable audit T2a): Korn-Graubard CI for a binary outcome, t on
    # design df for a continuous one (was est +/- qnorm * se for both).
    cr <- crude_cycle_estimate(sub, outcome, outcome_type = outcome_type, alpha = alpha)
    est <- cr$estimate; se <- cr$se
    data.frame(cycle = cyc, year_mid = cycle_years[[cyc]], n_unweighted = sum(keep),
              crude_est = est, crude_se = se, crude_lo = cr$ci[1], crude_hi = cr$ci[2],
              std_est = est, std_se = se, std_lo = cr$ci[1], std_hi = cr$ci[2],
              n_age_groups_used = NA_integer_, renormalized = FALSE, stringsAsFactors = FALSE)
  })
  astab <- do.call(rbind, rows); astab <- astab[order(astab$year_mid), ]; rownames(astab) <- NULL
}
utils::write.csv(astab, file.path(outdir, paste0(prefix, "_age_std_table.csv")), row.names = FALSE)

age_std_info <- if (age_std_used) {
  list(renormalized = any(astab$renormalized), n_used = astab$n_age_groups_used[1], n_total = nrow(STD_POP_2000_19))
} else NULL

# ------------------------------------------------------------- joinpoint ----
jp_mode <- opt[["joinpoint"]] %||% "auto"
n_cyc <- length(cycles_ordered)
run_jp <- switch(jp_mode, yes = TRUE, "TRUE" = TRUE, no = FALSE, "FALSE" = FALSE, auto = n_cyc >= 4, n_cyc >= 4)
jp_warnings <- character(0)
if (run_jp) {
  msg("[5/7] joinpoint segmentation (%d cycles)", n_cyc)
  # QC input for TR-06/TR-08: `segmented`'s own "Breakpoint estimate(s)
  # outdistanced ..." warning and the engine's MS_JOINPOINT_RAW_SCALE warning
  # previously reached the console only and nothing else (tests/audit-
  # findings.md MINOR 9; acceptance report F15). withCallingHandlers()
  # RECORDS them without muffling, so the console output is unchanged and the
  # QC report can see them too.
  jp <- withCallingHandlers(
    run_joinpoint(astab$year_mid, astab$std_est, astab$std_se,
                  kmax = if (!is.null(opt[["joinpoint-kmax"]])) as.integer(opt[["joinpoint-kmax"]]) else NULL,
                  alpha = alpha),
    warning = function(w) {
      jp_warnings <<- c(jp_warnings, conditionMessage(w))
    })
  if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
    msg("      %d joinpoint(s) at %s (scale = %s)", jp$n_breaks,
        paste(sprintf("%.1f", jp$breakpoints$year), collapse = ", "), if (isTRUE(jp$use_log)) "log/percent" else "raw")
    msg("      AAPC (Clegg) = %.4g (%s CI %.4g to %.4g) | AAPC (Muggeo) = %.4g (%s CI %.4g to %.4g) [%s]",
        jp$aapc_clegg$estimate, .ci_pct_label(alpha), jp$aapc_clegg$ci_low, jp$aapc_clegg$ci_high,
        jp$aapc_muggeo$estimate, .ci_pct_label(alpha), jp$aapc_muggeo$ci_low, jp$aapc_muggeo$ci_high,
        if (isTRUE(jp$use_log)) "%/year" else "raw units/year, not a percent")
  } else {
    msg("      %s", jp$reason)
  }
} else {
  jp <- list(applicable = FALSE, n_breaks = 0L,
            reason = sprintf("joinpoint not requested or too few cycles (%d < 4); reporting the linear trend only.", n_cyc))
  msg("[5/7] joinpoint skipped (%s)", jp$reason)
}
if (!is.null(jp$segments)) utils::write.csv(jp$segments, file.path(outdir, paste0(prefix, "_joinpoint_segments.csv")), row.names = FALSE)
if (!is.null(jp$breakpoints)) utils::write.csv(jp$breakpoints, file.path(outdir, paste0(prefix, "_joinpoint_breakpoints.csv")), row.names = FALSE)
if (!is.null(jp$aapc_clegg)) {
  aapc_tab <- data.frame(
    formula = c("Clegg et al. 2009 (NCI convention, breakpoints fixed)", "segmented::aapc() (Muggeo joint delta method)"),
    scale = rep(if (isTRUE(jp$use_log)) "log_pct_per_year" else "raw_units_per_year", 2),
    aapc_estimate = c(jp$aapc_clegg$estimate, jp$aapc_muggeo$estimate),
    ci_low = c(jp$aapc_clegg$ci_low, jp$aapc_muggeo$ci_low),
    ci_high = c(jp$aapc_clegg$ci_high, jp$aapc_muggeo$ci_high))
  utils::write.csv(aapc_tab, file.path(outdir, paste0(prefix, "_aapc.csv")), row.names = FALSE)
}

# ------------------------------------------------------------------ figure --
msg("[6/7] figure")
y_lab <- sprintf("%s%s", outcome_label, if (outcome_type == "binary") " (%)" else "")
g <- plot_trend_panel(astab, jp = jp, y_label = y_lab, use_standardized = age_std_used,
                      pct_scale = outcome_type == "binary")
fig <- file.path(outdir, paste0(prefix, "_trend"))
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(paste0(fig, ".pdf"), g, width = 6.5, height = 4.6, device = grDevices::cairo_pdf)
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(paste0(fig, ".png"), g, width = 6.5, height = 4.6, dpi = 300)

strata_levels <- NULL
panel_astabs <- NULL
panel_jp <- NULL
if (!is.null(strata_var)) {
  strata_levels <- sort(unique(as.character(dat[[strata_var]])))
  panel_astabs <- vector("list", length(strata_levels))
  panel_jp <- vector("list", length(strata_levels))
  for (i in seq_along(strata_levels)) {
    lv <- strata_levels[i]
    # BUGFIX (tests/audit-findings.md B5): explicit logical index, not
    # subset(design, get(strata_var) == lv) -- same class of bug as above.
    keep_s <- design_cc$variables[[strata_var]] == lv
    des_s <- design_cc[keep_s, ]
    as_s <- if (age_std_used) {
      age_standardize_table(des_s, outcome, age_var, cycle_var, cycles_ordered, cycle_years,
                            outcome_type = outcome_type, alpha = alpha)
    } else {
      # BUGFIX (tests/audit-findings.md B6): this used to fall back to
      # `astab` -- the POOLED table -- for every level whenever age
      # standardization was off, so every panel of the "stratified" figure
      # silently showed the identical pooled series (a publishable-looking
      # figure in which no panel was actually stratum-specific, with
      # nothing in the console/draft/JSON disclosing it). Build each
      # level's own crude series on the same per-cycle-subset logic as the
      # pooled crude fallback above, just starting from des_s.
      rows_s <- lapply(seq_along(cycles_ordered), function(j) {
        cyc <- cycles_ordered[j]
        keep_c <- des_s$variables[[cycle_var]] == cyc
        sub_c <- des_s[keep_c, ]
        old_lonely <- getOption("survey.lonely.psu"); options(survey.lonely.psu = "adjust")
        on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
        # BUGFIX (fable audit T2a): same crude_cycle_estimate() as the pooled
        # series (Korn-Graubard / t on design df), not est +/- qnorm * se.
        cr <- if (sum(keep_c) > 0) tryCatch(
          crude_cycle_estimate(sub_c, outcome, outcome_type = outcome_type, alpha = alpha),
          error = function(e) NULL) else NULL
        if (is.null(cr)) {
          data.frame(cycle = cyc, year_mid = cycle_years[[cyc]], n_unweighted = sum(keep_c),
                    crude_est = NA_real_, crude_se = NA_real_, crude_lo = NA_real_, crude_hi = NA_real_,
                    std_est = NA_real_, std_se = NA_real_, std_lo = NA_real_, std_hi = NA_real_,
                    n_age_groups_used = NA_integer_, renormalized = FALSE, stringsAsFactors = FALSE)
        } else {
          est <- cr$estimate; se <- cr$se
          data.frame(cycle = cyc, year_mid = cycle_years[[cyc]], n_unweighted = sum(keep_c),
                    crude_est = est, crude_se = se, crude_lo = cr$ci[1], crude_hi = cr$ci[2],
                    std_est = est, std_se = se, std_lo = cr$ci[1], std_hi = cr$ci[2],
                    n_age_groups_used = NA_integer_, renormalized = FALSE, stringsAsFactors = FALSE)
        }
      })
      out_s <- do.call(rbind, rows_s); out_s <- out_s[order(out_s$year_mid), ]; rownames(out_s) <- NULL
      out_s
    }
    panel_astabs[[i]] <- as_s

    # Each stratum level gets its OWN joinpoint run (SKILL.md Step 4 already
    # advertised this; the engine never actually did it -- jp was always
    # NULL for every panel). A level with too few non-missing cycle
    # estimates degrades to "not applicable" rather than erroring the whole
    # run.
    n_cyc_s <- sum(is.finite(as_s$std_est))
    jp_s <- tryCatch({
      if (run_jp && n_cyc_s >= 4) {
        run_joinpoint(as_s$year_mid[is.finite(as_s$std_est)], as_s$std_est[is.finite(as_s$std_est)],
                     as_s$std_se[is.finite(as_s$std_est)],
                     kmax = if (!is.null(opt[["joinpoint-kmax"]])) as.integer(opt[["joinpoint-kmax"]]) else NULL,
                     alpha = alpha)
      } else {
        list(applicable = FALSE, n_breaks = 0L,
            reason = sprintf("joinpoint not requested or too few cycles with a non-missing estimate (%d < 4) within %s = %s.",
                             n_cyc_s, strata_var, lv))
      }
    }, error = function(e) list(applicable = FALSE, n_breaks = 0L,
                                reason = sprintf("joinpoint failed within %s = %s: %s", strata_var, lv, conditionMessage(e))))
    panel_jp[[i]] <- jp_s
  }

  # Shared y-axis across panels (S5.1 asks for panels a reader can compare
  # directly; each panel previously auto-scaled to its own data range --
  # acceptance report finding).
  mult_s <- if (outcome_type == "binary") 100 else 1
  all_vals <- unlist(lapply(panel_astabs, function(a) c(a$std_lo, a$std_hi, a$std_est) * mult_s))
  all_vals <- all_vals[is.finite(all_vals)]
  y_limits_s <- if (length(all_vals)) range(all_vals) else NULL

  panels <- lapply(seq_along(strata_levels), function(i) {
    plot_trend_panel(panel_astabs[[i]], jp = panel_jp[[i]], y_label = y_lab, title = as.character(strata_levels[i]),
                     use_standardized = age_std_used, pct_scale = outcome_type == "binary", y_limits = y_limits_s)
  })
  gs <- tryCatch(plot_trend_stratified(panels), error = function(e) { msg("      stratified figure skipped: %s", conditionMessage(e)); NULL })
  if (!is.null(gs)) (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, paste0(prefix, "_trend_stratified.png")), gs, width = 4 * length(panels), height = 4.2, dpi = 300, limitsize = FALSE)

  seg_rows <- Map(function(lv, jp_s) {
    if (isTRUE(jp_s$applicable) && (jp_s$n_breaks %||% 0L) > 0) {
      d <- jp_s$segments; d[[strata_var]] <- lv; d[, c(strata_var, setdiff(names(d), strata_var))]
    } else NULL
  }, strata_levels, panel_jp)
  seg_rows <- Filter(Negate(is.null), seg_rows)
  if (length(seg_rows)) {
    seg_by_strata <- do.call(rbind, seg_rows)
    utils::write.csv(seg_by_strata, file.path(outdir, sprintf("%s_joinpoint_segments_by_%s.csv", prefix, strata_var)), row.names = FALSE)
  }
}

# -------------------------------------------------------------- effect table --
et <- new_effect_table()
ci_level <- 1 - alpha
et <- add_effect_rows(et, term = cycle_var, analysis_id = "trend_linear", effect_type = "beta",
                      estimate = tt$linear$estimate, ci_low = tt$linear$ci[1], ci_high = tt$linear$ci[2],
                      ci_level = ci_level, p_value = tt$linear$p, n_unweighted = n_kept, weighted = weighted,
                      test_name = "svyglm (continuous cycle index)",
                      notes = "linear trend across cycles, 1 df; scale is the outcome's model scale (log-odds for binary, natural units for continuous)")
et <- add_effect_rows(et, term = cycle_var, analysis_id = "trend_omnibus", effect_type = "other",
                      estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, ci_level = ci_level,
                      p_value = tt$omnibus$p, n_unweighted = n_kept, weighted = weighted, test_name = "regTermTest (unordered factor)",
                      notes = sprintf("omnibus test of any difference among %d cycles, %s df; no single point estimate/CI applies to a multi-df test", tt$k, tt$k - 1))
if (!is.null(tt$poly_quad)) {
  # BUGFIX (fable audit T2b): CI is t on the svyglm residual df (computed in
  # weighted_trend_test()), matching the summary.svyglm P; was qnorm.
  et <- add_effect_rows(et, term = cycle_var, analysis_id = "trend_poly_quadratic", effect_type = "beta",
                        estimate = tt$poly_quad$estimate,
                        ci_low = tt$poly_quad$ci[1],
                        ci_high = tt$poly_quad$ci[2],
                        ci_level = ci_level, p_value = tt$poly_quad$p, n_unweighted = n_kept, weighted = weighted,
                        test_name = "svyglm (orthogonal-polynomial quadratic contrast)",
                        notes = "quadratic (curvature) term from the orthogonal-polynomial decomposition of cycle, testing deviation from a straight-line trend beyond the linear term; scale is the outcome's model scale (log-odds for binary, natural units for continuous)")
}
if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
  apc_note <- if (isTRUE(jp$use_log)) "APC (%/year)" else "slope, raw outcome units per year (NOT a percent -- raw-scale joinpoint fallback)"
  for (i in seq_len(nrow(jp$segments))) {
    s <- jp$segments[i, ]
    et <- add_effect_rows(et, term = sprintf("joinpoint_segment_%d", s$segment), analysis_id = "joinpoint",
                          effect_type = "other", estimate = s$apc, ci_low = s$apc_lo, ci_high = s$apc_hi,
                          ci_level = ci_level, p_value = s$p_value, n_unweighted = n_kept, weighted = weighted,
                          test_name = "segmented", notes = sprintf("%s, segment %.1f-%.1f", apc_note, s$year_start, s$year_end))
  }
  aapc_note_suffix <- if (isTRUE(jp$use_log)) "AAPC (%/year)" else "AAC, raw outcome units per year (NOT a percent -- raw-scale joinpoint fallback)"
  et <- add_effect_rows(et, term = "AAPC_clegg", analysis_id = "joinpoint_aapc", effect_type = "other",
                        estimate = jp$aapc_clegg$estimate, ci_low = jp$aapc_clegg$ci_low, ci_high = jp$aapc_clegg$ci_high,
                        ci_level = ci_level, p_value = NA_real_, n_unweighted = n_kept, weighted = weighted,
                        notes = sprintf("%s, Clegg et al. 2009 formula, breakpoints fixed", aapc_note_suffix))
  et <- add_effect_rows(et, term = "AAPC_muggeo", analysis_id = "joinpoint_aapc", effect_type = "other",
                        estimate = jp$aapc_muggeo$estimate, ci_low = jp$aapc_muggeo$ci_low, ci_high = jp$aapc_muggeo$ci_high,
                        ci_level = ci_level, p_value = NA_real_, n_unweighted = n_kept, weighted = weighted,
                        notes = sprintf("%s, segmented::aapc() joint delta method (Muggeo 2010)", aapc_note_suffix))
}
vres <- validate_effect_table(et)
if (length(vres$errors)) msg("      WARNING: effect table failed validation: %s", paste(vres$errors, collapse = " | "))
utils::write.csv(et, file.path(outdir, paste0(prefix, "_effect_table.csv")), row.names = FALSE)
tryCatch(render_effect_table_md(et, title = sprintf("Table. Trend and joinpoint estimates for %s", outcome_label),
                                style = "generic", path = file.path(outdir, paste0(prefix, "_effect_table.md"))),
        error = function(e) msg("      effect table markdown render skipped: %s", conditionMessage(e)))

# ----------------------------------------------------------------- results ---
msg("[7/7] results JSON and draft text")
results_json <- list(
  outcome = outcome, outcome_label = outcome_label, outcome_type = outcome_type, cycle_var = cycle_var,
  cycles = cycles_ordered, cycle_years = unlist(cycle_years), weighted = weighted,
  n_rows = nrow(dat), n_analytic = n_kept, covars = covars, covar_labels = as.list(stats::setNames(covar_labels, covars)),
  alpha = alpha, ci_level = ci_level,
  trend_linear = list(estimate = tt$linear$estimate, se = tt$linear$se, ci = tt$linear$ci, p = tt$linear$p, df = tt$linear$df),
  trend_omnibus = list(df = tt$k - 1, p = tt$omnibus$p),
  trend_poly_quadratic = if (!is.null(tt$poly_quad)) list(estimate = tt$poly_quad$estimate, se = tt$poly_quad$se, ci = tt$poly_quad$ci, p = tt$poly_quad$p, df = tt$poly_quad$df) else NULL,
  trend_discordant = tt$discordant,
  age_standardized = age_std_used,
  std_pop_source = if (age_std_used) STD_POP_SOURCE else NULL,
  age_std_info = age_std_info,
  joinpoint = list(applicable = jp$applicable, n_breaks = jp$n_breaks %||% 0L, reason = jp$reason,
                   use_log = jp$use_log %||% NA,
                   aapc_clegg = jp$aapc_clegg, aapc_muggeo = jp$aapc_muggeo, aapc_primary = aapc_primary))
if (!is.null(strata_var)) {
  results_json$stratified <- list(
    strata_var = strata_var, levels = strata_levels, age_standardized = age_std_used,
    per_level = stats::setNames(lapply(seq_along(strata_levels), function(i) {
      jp_s <- panel_jp[[i]]
      list(n_breaks = jp_s$n_breaks %||% 0L, applicable = isTRUE(jp_s$applicable), reason = jp_s$reason,
          aapc_clegg = jp_s$aapc_clegg, aapc_muggeo = jp_s$aapc_muggeo)
    }), strata_levels))
}
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

methods_txt <- methods_en(tt, cycles_ordered, cycle_years, outcome_label, outcome_type, covar_labels,
                          age_std_used, STD_POP_SOURCE, jp, aapc_primary = aapc_primary,
                          weighted = weighted, alpha = alpha, age_std_info = age_std_info)
if (n_excluded > 0) {
  methods_txt <- paste(methods_txt, missing_data_statement(complete_vars, n_excluded, nrow(dat)), sep = "\n\n")
}

cn_results_section <- if (lang %in% c("cn", "both")) {
  results_cn(astab, tt, jp, outcome_label, age_std_used,
             aapc_primary = aapc_primary, alpha = alpha)
} else NULL

draft <- c(
  "# Trend analysis - draft text", "",
  "Numbers below are generated from the fitted model. Edit the wording freely, but",
  "re-run rather than retype if any estimate changes.", "",
  "## Methods", "",
  methods_txt,
  "", "## Results", "",
  results_en(astab, tt, jp, outcome_label, outcome_type, age_std_used, aapc_primary = aapc_primary, alpha = alpha),
  "", "## Figure legend", "",
  legend_en(outcome_label, cycles_ordered, STD_POP_SOURCE, age_std_used, jp, alpha = alpha, age_std_info = age_std_info))
if (lang %in% c("cn", "both")) {
  draft <- c(draft, "", "## \u65b9\u6cd5\uff08\u4e2d\u6587\uff09", "",
            methods_cn(tt, cycles_ordered, outcome_label, age_std_used, jp, weighted),
            "", "## \u7ed3\u679c\uff08\u4e2d\u6587\uff09", "",
            cn_results_section)
}
draft <- c(draft, "", "## Cycle-level estimates", "",
          cycle_table_md(astab, outcome_type, tt, alpha, age_std_used))
if (!is.null(jp$segments)) {
  draft <- c(draft, "", "## Joinpoint segments", "",
            paste(utils::capture.output(print(jp$segments, row.names = FALSE)), collapse = "\n"))
}
if (!is.null(strata_var)) {
  draft <- c(draft, "", "## Figure legend (stratified)", "",
            legend_stratified_en(outcome_label, strata_var, strata_levels, age_std_used, STD_POP_SOURCE,
                                 panel_jp, alpha = alpha, age_std_info = age_std_info))
  any_jp_s <- any(vapply(panel_jp, function(j) isTRUE(j$applicable) && (j$n_breaks %||% 0L) > 0, logical(1)))
  if (any_jp_s) {
    draft <- c(draft, "", "## Joinpoint segments by stratum", "")
    for (i in seq_along(strata_levels)) {
      jp_s <- panel_jp[[i]]
      if (isTRUE(jp_s$applicable) && (jp_s$n_breaks %||% 0L) > 0) {
        draft <- c(draft, sprintf("**%s = %s**", strata_var, strata_levels[i]), "",
                  paste(utils::capture.output(print(jp_s$segments, row.names = FALSE)), collapse = "\n"), "")
      } else {
        draft <- c(draft, sprintf("**%s = %s**: no joinpoint segmentation (%s)", strata_var, strata_levels[i], jp_s$reason %||% "insufficient cycles"), "")
      }
    }
  } else {
    draft <- c(draft, "", sprintf("No joinpoint segmentation was possible within any level of %s -- see the console output and _results.json$stratified for the reason at each level.", strata_var))
  }
}
writeLines(enc2utf8(draft), file.path(outdir, paste0(prefix, "_draft.md")), useBytes = TRUE)

# ---------------------------------------------------------------- QC report --
# Additive product only: the TR-01..TR-16 guardrail family reads the objects
# already computed above and writes qc/<prefix>_qc.{csv,md}. It never changes,
# reorders or withholds anything written before this point, and there is no
# --force flag to override (see scripts/trend_qc.R's header and
# references/qc-rules.md).
qc_ctx <- list(
  tt = tt, alpha = alpha,
  age_std_used = age_std_used, age_std_info = age_std_info,
  jp = jp, run_jp = run_jp, jp_warnings = jp_warnings,
  year_mid = astab$year_mid,
  astab = astab, n_analytic = n_kept,
  outcome_type = outcome_type, outcome_type_given = outcome_type_given,
  outcome_n_levels = outcome_n_levels,
  unknown_flags = unknown_flags,
  strata_var = strata_var, strata_levels = strata_levels, panel_jp = panel_jp,
  auto_span_codes = auto_span_codes,
  lang = lang,
  cn_contract_evaluated = !is.null(cn_results_section),
  cn_contract_errors = if (!is.null(cn_results_section)) {
    cn_results_contract_errors(cn_results_section, tt, jp, age_std_used,
                               aapc_primary = aapc_primary, alpha = alpha)
  } else character(),
  n_cycles = n_cyc)
qc_checks <- run_qc(qc_ctx)
dir.create(file.path(outdir, "qc"), showWarnings = FALSE, recursive = TRUE)
utils::write.csv(qc_checks, file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)
writeLines(enc2utf8(render_qc_md(qc_checks)),
           file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
n_trig <- sum(qc_checks$triggered)
msg("      QC guardrail: %d of %d rules triggered (%d high severity) -- see qc/%s_qc.md",
    n_trig, nrow(qc_checks), sum(qc_checks$triggered & qc_checks$severity == "high"), prefix)
if (n_trig > 0) {
  msg("      triggered: %s", paste(qc_checks$id[qc_checks$triggered], collapse = ", "))
}

utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "session_info.txt"))

msg("")
msg("Done. Wrote %d files to %s", length(list.files(outdir)), normalizePath(outdir))
msg("Read %s_draft.md first: it contains the Methods/Results/legend text with the numbers filled in.", prefix)
msg("Then read qc/%s_qc.md: it lists which of the TR-01..TR-16 guardrails fired on this run.", prefix)

ms_content_finish()
