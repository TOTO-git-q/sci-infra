#!/usr/bin/env Rscript
# run_survey_audit.R -- one-command NHANES-style complex-survey design audit.
#
# Builds a svydesign()/svyimputationList object from the FULL data (never
# from a pre-filtered data.frame), reaches any subgroup/complete-case domain
# via subset() only, and writes a design "health check" report plus a
# Methods-section draft with the numbers already filled in.
#
# Usage:
#   Rscript run_survey_audit.R --data nhanes.csv --weights WTMEC2YR \
#     --svy-strata SDMVSTRA --svy-psu SDMVPSU --outdir out/
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  source(file.path(here, "..", "..", "_shared", "scripts", "run_record.R"))
  source(file.path(here, "..", "..", "_shared", "scripts", "survey_design.R"))
  source(file.path(here, "..", "..", "_shared", "scripts", "report_engine.R"))
  source(file.path(here, "survey_report.R"))
  source(file.path(here, "survey_qc.R"))
}))

# ------------------------------------------------------------ arg parsing ----
# Hand-rolled, same shape as rcs-analysis/scripts/run_rcs.R: no optparse
# dependency, a missing package at the CLI boundary is a needless failure mode.
#
# Any "--foo" token not consumed as a key here is still recorded (via
# attr(out, "stray")) rather than silently skipped -- audit-findings.md
# documented that a typo'd flag (e.g. "--domian" for "--domain", "--svy-strat"
# for "--svy-strata") used to be dropped with exit 0 and no message anywhere,
# silently running a design of the wrong scope. The actual unknown-flag/
# unknown-key rejection happens after parse_args() returns (see
# KNOWN_FLAGS below), once --help has had a chance to short-circuit first.
parse_args <- function(argv) {
  out <- list()
  stray <- character(0)
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { stray <- c(stray, a); i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "=")
      i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- argv[i + 1]; i <- i + 2
    } else { out[[key]] <- "TRUE"; i <- i + 1 }
  }
  attr(out, "stray") <- stray
  out
}

# Every flag this script understands. Anything else on the command line is
# now a hard MS_UNKNOWN_ARGUMENT error rather than a silently-ignored no-op
# (audit-findings.md: "--domian", "--svy-strat", "--nest" [see note below],
# and a duplicated "--weights A --weights B" all used to exit 0 with no
# trace). "nest" is listed as an accepted no-op alias -- it is documented in
# the flag spec's own CLI draft (Sec 12.2) even though nest=TRUE is already
# this script's default, so a caller who passes it explicitly to be certain
# should not be rejected; --no-nest still requires --nest-reason as before.
KNOWN_FLAGS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force",
  "data", "mi-object", "weights", "svy-strata", "svy-psu", "no-nest", "nest", "nest-reason",
  "cycle-var", "cycle-weight-map",
  "domain", "complete-vars", "domain-label", "var-labels",
  "known-pop-total", "deff-vars", "cycle-scan-var", "advise-weight-vars",
  "outdir", "prefix", "lang", "help")

USAGE <- "
Complex-survey design audit (medstat / survey-design skill)

Data (exactly one of the two)
  --data PATH             CSV or .rds holding a single data.frame:
                           the COMPLETE dataset, never pre-filtered
  --mi-object PATH        .rds holding a list of imputed data.frames, or an
                           mitools::imputationList; mutually exclusive with
                           --data (Sec 5: the design must be built INSIDE
                           each imputed dataset, so the two input paths are
                           never mixed)

Required
  --weights NAME          sampling-weight column name

Design (all optional, but --svy-strata/--svy-psu are needed for a real
design df; omitting them is audited and flagged, not silently accepted)
  --svy-strata NAME       stratification column (NHANES: SDMVSTRA)
  --svy-psu NAME          primary sampling unit column (NHANES: SDMVPSU)
  --no-nest               set nest=FALSE (default is nest=TRUE); REQUIRES
                           --nest-reason, because NHANES SDMVPSU codes are
                           reused across strata and turning nesting off is a
                           real design decision (Sec 1.4)
  --nest-reason TEXT      required together with --no-nest; recorded in the
                           audit report verbatim

Cycle pooling
  --cycle-var NAME        column identifying each row's NHANES cycle (e.g.
                           values like \"2015-2016\", \"2017-2020\"); triggers
                           automatic 1/N (or 3.2/5.2 for 2017-March 2020)
                           merge-coefficient computation (Sec 1.2/1.3)
  --cycle-weight-map MAP  CODE=SPAN pairs separated by ';', supplies the span
                           (years) for cycle codes the engine cannot
                           auto-resolve, e.g. a combined-file code alongside
                           an ordinary cycle: \"1999-2002=4;2003-2004=2\"
                           (the official NCHS 4-year 1999-2002 weight, pooled
                           with the ordinary 2-year 2003-2004 cycle). NEVER
                           supply '1999-2000' or '2001-2002' as SEPARATE
                           entries here -- NCHS defines no span-proportional
                           coefficient for splitting those two cycles apart
                           (any span you type, even equal spans, silently
                           produces a bogus 1/N weight); this is rejected
                           with MS_CYCLE_WEIGHT_MAP_FORBIDDEN. Use the
                           official pre-combined 4-year weight directly as
                           --weights (no --cycle-var) for 1999-2002 data.

Domain (subgroup / complete-case set) -- ALWAYS reached via subset() on the
full design; there is deliberately no argument that filters the data.frame
first (Sec 2, Sec 12.2)
  --domain EXPR            R expression string evaluated against the design's
                            own variables, e.g. \"age>=18 & sex=='F'\"
  --complete-vars a,b,c    domain = complete.cases() on these columns
  --domain-label TEXT      human-readable label for the domain in the report.
                            Without it, --complete-vars auto-drafts a plain-
                            language label from --var-labels (or the column
                            names themselves); a bare --domain EXPR with no
                            label drafts as \"the analytic subgroup\" plus an
                            inline TODO marker naming the expression, rather
                            than printing the R expression itself into the
                            Methods draft.
  --var-labels a=Label;b=Label2   human-readable label for analysis-variable
                            column names, used only to phrase the
                            --complete-vars domain sentence in plain language
                            (e.g. \"bmi=body mass index;ldl=LDL cholesterol\")

Audit extras
  --known-pop-total N      sanity-check svytotal(~1) against a known
                            population figure (+-5% flags WARN)
  --deff-vars a,b,c        variables to compute DEFF for (default: first 10
                            numeric non-design columns)
  --cycle-scan-var NAME    column audit_design() scans for un-declared pooled
                            cycles (default SDDSRVYR; pass 'none' to disable)
  --advise-weight-vars a,b,c   also run weight_advisor() on these analysis
                            variables and cross-check its recommendation
                            against --weights (Sec 1.1 least-common-
                            denominator rule)

Output
  --outdir PATH            output directory (default ./survey_audit_output)
  --prefix TEXT            filename prefix (default 'survey')
  --lang en|cn|both         language of the drafted Methods snippet (default en)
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
  for (key in c("force","no-nest")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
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
  if (length(map)) {
    if (!is.null(opt[["var-labels"]])) stop("MS_INVALID_PARAMETER: duplicate public/native label maps.", call. = FALSE)
    opt[["var-labels"]] <- paste(names(map), map, sep="=", collapse=";")
  }
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --advise-weight-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --complete-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-scan-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-weight-map VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --deff-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --domain VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --domain-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --known-pop-total VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mi-object VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest-reason VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-nest true|false  Explicit value; a bare switch means true.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --var-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

# Unknown/misspelled flags and stray positional tokens are now a hard error
# instead of being silently dropped (audit-findings.md: "--domian", "--svy-
# strat" and duplicate flags used to exit 0 with a design of the wrong scope
# and no message anywhere). Checked after the --help short-circuit above so
# `--help` itself never trips this.
unknown_flags <- setdiff(names(opt), KNOWN_FLAGS)
if (length(unknown_flags)) {
  stop(sprintf(
    "MS_UNKNOWN_ARGUMENT: unrecognized flag(s): %s. Run with --help for the full option list; check for a typo (e.g. --domain, not --domian; --svy-strata, not --svy-strat).",
    paste(sprintf("--%s", unknown_flags), collapse = ", ")), call. = FALSE)
}
stray_args <- attr(opt, "stray") %||% character(0)
if (length(stray_args)) {
  stop(sprintf(
    "MS_UNKNOWN_ARGUMENT: unrecognized positional argument(s) (every option must be passed as --flag value): %s",
    paste(stray_args, collapse = ", ")), call. = FALSE)
}

csv_list <- function(v) {
  if (is.null(v)) return(NULL)
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p <- p[nzchar(p)]
  if (length(p)) p else NULL
}

# CODE=Label pairs separated by ';' (same shape as --cycle-weight-map),
# e.g. "bmi=body mass index;ldl=LDL cholesterol". Used only to phrase the
# --complete-vars domain sentence in plain language (GAP-2: raw column names
# such as "complete.cases(bmi, ldl, fasting_glucose)" must not leak into the
# drafted Methods text).
parse_var_labels <- function(s) {
  if (is.null(s)) return(NULL)
  pairs <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
  pairs <- pairs[nzchar(pairs)]
  if (!length(pairs)) return(NULL)
  keys <- character(length(pairs)); vals <- character(length(pairs))
  for (i in seq_along(pairs)) {
    parts <- strsplit(pairs[i], "=", fixed = TRUE)[[1]]
    if (length(parts) < 2) {
      stop(sprintf("MS_INVALID_PARAMETER: --var-labels entry '%s' is not in COLUMN=Label form.", pairs[i]), call. = FALSE)
    }
    keys[i] <- trimws(parts[1])
    vals[i] <- trimws(paste(parts[-1], collapse = "="))
  }
  stats::setNames(vals, keys)
}

# Plain-language phrase for a column name when no --var-labels entry covers
# it: turn "fasting_glucose" into "fasting glucose" rather than printing the
# raw column name verbatim. Not a guess at clinical terminology -- just
# de-snake-cases so the fallback reads as prose, not code; --var-labels is
# the correct way to supply the real clinical name.
.humanize_colname <- function(v) gsub("_", " ", v, fixed = TRUE)

label_for_var <- function(v, var_labels) {
  if (!is.null(var_labels) && v %in% names(var_labels)) return(var_labels[[v]])
  .humanize_colname(v)
}

parse_cycle_map <- function(s) {
  if (is.null(s)) return(NULL)
  pairs <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
  pairs <- pairs[nzchar(pairs)]
  if (!length(pairs)) return(NULL)
  codes <- character(length(pairs)); spans <- numeric(length(pairs))
  for (i in seq_along(pairs)) {
    parts <- strsplit(pairs[i], "=", fixed = TRUE)[[1]]
    if (length(parts) != 2) {
      stop(sprintf("MS_INVALID_PARAMETER: --cycle-weight-map entry '%s' is not in CODE=SPAN form.", pairs[i]), call. = FALSE)
    }
    codes[i] <- trimws(parts[1])
    spans[i] <- suppressWarnings(as.numeric(trimws(parts[2])))
  }
  if (anyNA(spans)) stop("MS_INVALID_PARAMETER: --cycle-weight-map span values must be numeric.", call. = FALSE)
  # 1999-2000 and 2001-2002 are NOT a normal "unresolved span" case: NCHS
  # defines no span-proportional merge coefficient for them at all (the
  # sample design changed between the two cycles -- P0-survey-design.md
  # Sec 1.2). Any span typed here, even two equal spans that look like a
  # harmless 1/N split, silently produces a coefficient NCHS does not
  # sanction (verified: cycle_weight_map=c("1999-2000"=4,"2001-2002"=4)
  # yields the plain 0.5/0.5 an ordinary two-cycle pool would get, which is
  # exactly the WRONG number these two cycles exist to prevent). Reject
  # both codes here rather than letting cycle_merge_coefficients() (shared,
  # not modified by this check) treat a user-supplied span as authoritative.
  canon <- vapply(codes, .ms_canon_cycle, character(1))
  forbidden <- canon %in% c("19992000", "20012002")
  if (any(forbidden)) {
    stop(sprintf(paste0(
      "MS_CYCLE_WEIGHT_MAP_FORBIDDEN: --cycle-weight-map entry/entries %s name one of the two earliest ",
      "continuous-NHANES cycles (1999-2000, 2001-2002). NCHS does not define a span-proportional merge ",
      "coefficient for these two cycles (P0-survey-design.md Sec 1.2); supplying any span here, even equal ",
      "spans, produces a coefficient NCHS does not sanction. Use the NCHS-provided pre-combined 4-year ",
      "weight directly as --weights and omit --cycle-var/--cycle-weight-map for this cycle instead (or, if ",
      "pooling the pre-combined 1999-2002 file with a later ordinary cycle, pass the ALREADY-COMBINED code, ",
      "e.g. --cycle-weight-map \"1999-2002=4;2003-2004=2\", never '1999-2000'/'2001-2002' separately)."),
      paste(sprintf("'%s'", codes[forbidden]), collapse = ", ")), call. = FALSE)
  }
  stats::setNames(spans, codes)
}

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------------ inputs ----
if (!is.null(opt[["data"]]) && !is.null(opt[["mi-object"]])) {
  stop("MS_INVALID_PARAMETER: pass either --data or --mi-object, not both (Sec 5: the design must be built inside each imputed dataset, so the two data paths are mutually exclusive).", call. = FALSE)
}
if (is.null(opt[["data"]]) && is.null(opt[["mi-object"]])) {
  cat(USAGE)
  stop("MS_INVALID_PARAMETER: one of --data or --mi-object is required.", call. = FALSE)
}
if (is.null(opt[["weights"]]) || !nzchar(opt[["weights"]])) {
  cat(USAGE)
  stop("MS_INVALID_PARAMETER: --weights is required.", call. = FALSE)
}

mi_input <- !is.null(opt[["mi-object"]])
if (mi_input) {
  mi_path <- opt[["mi-object"]]
  if (!file.exists(mi_path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", mi_path), call. = FALSE)
  data_obj <- readRDS(mi_path)
  is_impl <- inherits(data_obj, "imputationList")
  is_plain_list <- is.list(data_obj) && !is.data.frame(data_obj) && !is_impl
  if (!is_impl && !is_plain_list) {
    stop("MS_INVALID_PARAMETER: --mi-object must be a .rds file holding a list of data.frames or an mitools::imputationList.", call. = FALSE)
  }
  original_data_for_audit <- if (is_impl) data_obj$imputations[[1]] else data_obj[[1]]
  if (!is.data.frame(original_data_for_audit)) {
    stop("MS_INVALID_PARAMETER: --mi-object's first element is not a data.frame.", call. = FALSE)
  }
} else {
  data_path <- opt[["data"]]
  if (!file.exists(data_path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", data_path), call. = FALSE)
  data_obj <- if (grepl("\\.rds$", data_path, ignore.case = TRUE)) readRDS(data_path) else
    utils::read.csv(data_path, stringsAsFactors = FALSE, check.names = TRUE)
  if (!is.data.frame(data_obj)) {
    stop("MS_INVALID_PARAMETER: --data must hold a single data.frame (CSV, or an .rds of one); use --mi-object for multiply-imputed data.", call. = FALSE)
  }
  if (!nrow(data_obj)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)
  original_data_for_audit <- data_obj
}

# --------------------------------------------------- weight-column sanity ----
# build_design() (shared, not modified here) does not validate the weight
# column itself -- it happily builds a design on an all-zero, all-NA, or
# negative-weight column, and the resulting audit can come back PASS/WARN
# with no field ever saying "negative" or "every row is zero-weight"
# (audit-findings.md "Degenerate designs are reported as PASS or near-PASS").
# This is a module-level compensating control: reject the unusable cases
# up front, before build_design() ever runs, with a named error that says
# what is wrong.
{
  wcol_name <- opt[["weights"]]
  raw_w <- if (wcol_name %in% names(original_data_for_audit)) original_data_for_audit[[wcol_name]] else NULL
  if (is.null(raw_w)) {
    stop(sprintf("MS_MISSING_COLUMNS: weight column '%s' not found in the data.", wcol_name), call. = FALSE)
  }
  if (!is.numeric(raw_w)) {
    stop(sprintf("MS_INVALID_WEIGHT: weight column '%s' is not numeric (class '%s'); a sampling weight must be a numeric column.", wcol_name, class(raw_w)[1]), call. = FALSE)
  }
  if (all(is.na(raw_w))) {
    stop(sprintf("MS_INVALID_WEIGHT: weight column '%s' is entirely NA -- there is no usable weight to build a design from.", wcol_name), call. = FALSE)
  }
  n_neg <- sum(!is.na(raw_w) & raw_w < 0)
  if (n_neg > 0) {
    stop(sprintf(paste0(
      "MS_INVALID_WEIGHT: weight column '%s' has %d row(s) with a NEGATIVE sampling weight, which is not a ",
      "valid survey weight (a negative weight subtracts, rather than adds, that row's implied population ",
      "share). Check the source file/merge for a coding error before proceeding."),
      wcol_name, n_neg), call. = FALSE)
  }
  if (all(!is.na(raw_w) & raw_w == 0)) {
    stop(sprintf(paste0(
      "MS_INVALID_WEIGHT: weight column '%s' is zero for every row -- every row would be excluded from every ",
      "estimate (n_unweighted = 0), which is never a usable design. Check this is the right weight column ",
      "for this data (a subsample weight, e.g. WTSAF2YR, is legitimately 0 for rows outside that subsample, ",
      "but should not be 0 for EVERY row of the file being audited)."),
      wcol_name), call. = FALSE)
  }
}

svy_nest <- is.null(opt[["no-nest"]])
if (!svy_nest && is.null(opt[["nest-reason"]])) {
  stop("MS_INVALID_PARAMETER: --no-nest requires --nest-reason TEXT (survey_design.md Sec 1.4: NHANES SDMVPSU codes are reused across strata; turning nesting off is a real design decision and must be justified in the audit trail, not passed silently).", call. = FALSE)
}

cycle_weight_map <- parse_cycle_map(opt[["cycle-weight-map"]])
outdir <- opt[["outdir"]] %||% "survey_audit_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "survey"
ms_run_start(outdir, prefix, module = "survey-design")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"survey-design",outdir,prefix)
lang <- opt[["lang"]] %||% "en"

# ------------------------------------------------------------- 1. build ----
msg("[1/6] building the complex-survey design from the FULL data")
des_full <- build_design(
  data = data_obj, weights = opt[["weights"]],
  svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]], svy_nest = svy_nest,
  cycle_var = opt[["cycle-var"]], cycle_weight_map = cycle_weight_map)
msg("      weight = %s ; strata = %s ; psu = %s ; nest = %s ; mi = %s",
    opt[["weights"]], opt[["svy-strata"]] %||% "(none)", opt[["svy-psu"]] %||% "(none)",
    svy_nest, isTRUE(attr(des_full, "ms_mi")))
cyc0 <- attr(des_full, "ms_cycle_info")
if (!is.null(cyc0)) {
  msg("      cycles: %s", paste(sprintf("%s(coef=%.6f)", cyc0$codes, cyc0$coefficients), collapse = ", "))
  if (isTRUE(cyc0$hit_2017_2020)) msg("      2017-March 2020 special case detected (total span %.4g years).", cyc0$total_span)
}

# Two cycle-pooling failure modes audit_design() (shared) does not check for
# a NON-default span it was never told to expect, and are therefore detected
# here instead, at the module/CLI layer, by comparing cyc0's own codes/spans/
# sources -- neither requires modifying _shared/scripts/survey_design.R:
#
#   (a) --cycle-weight-map supplies a span for the 2017-March 2020 code that
#       is not the documented 3.2 years (silently bypasses the standard
#       coefficient the "hit_2017_2020" PMID-citing sentence claims was
#       used -- audit-findings.md).
#   (b) a standalone 2017-2018 code is pooled ALONGSIDE a 2017-March 2020
#       pooled code -- the pre-pandemic file already CONTAINS 2017-2018, so
#       this double-counts those records (audit-findings.md "Overlapping
#       cycles").
#
# Recorded as an attribute on the design actually audited (des_used, set
# below) rather than acted on here, so survey_report.R can suppress the
# PMID-compliance sentence for exactly this design without re-deriving the
# same logic a second time.
cycle_issue <- character(0)
if (!is.null(cyc0) && isTRUE(cyc0$hit_2017_2020)) {
  canon_codes <- vapply(cyc0$codes, .ms_canon_cycle, character(1))
  is_2017_2020 <- canon_codes == "20172020"
  is_2017_2018 <- canon_codes == "20172018"
  if (any(is_2017_2020) && !isTRUE(all.equal(unname(cyc0$spans[is_2017_2020][1]), 3.2)) &&
      identical(unname(cyc0$sources[is_2017_2020][1]), "user")) {
    cycle_issue <- c(cycle_issue, "span_override")
  }
  if (any(is_2017_2018)) {
    cycle_issue <- c(cycle_issue, "overlap")
  }
}

# ------------------------------------------------------------- 2. domain ----
complete_vars <- csv_list(opt[["complete-vars"]])
domain_expr <- opt[["domain"]]
var_labels <- parse_var_labels(opt[["var-labels"]])
des_used <- des_full
if (!is.null(complete_vars) || !is.null(domain_expr)) {
  msg("[2/6] reaching the domain via subset(design, ...) -- never by filtering the data.frame")
  des_used <- safe_domain(des_full, complete_vars = complete_vars, expr = domain_expr,
                          label = opt[["domain-label"]])
  msg("      domain: %s", attr(des_used, "ms_domain_desc"))
  msg("      kept %s row(s), dropped %s row(s)",
      paste(attr(des_used, "ms_domain_n_kept"), collapse = ","),
      paste(attr(des_used, "ms_domain_n_dropped"), collapse = ","))

  # A domain that matches zero rows is never a usable artefact -- previously
  # this came back overall WARN with domain_retention itself reported PASS
  # ("0.0% of the N rows ... are present") and the drafted Methods snippet
  # still wrote out a full subgroup paragraph claiming "n = 0 participants"
  # (audit-findings.md "Degenerate designs"). Fail loudly instead of writing
  # any output.
  n_kept_total <- sum(attr(des_used, "ms_domain_n_kept"))
  if (isTRUE(n_kept_total == 0)) {
    stop(sprintf(paste0(
      "MS_EMPTY_DOMAIN: the requested domain (%s) matches ZERO rows of the data -- there is nothing to audit ",
      "or report. Check --domain/--complete-vars for a typo, or that the intended dataset was passed."),
      attr(des_used, "ms_domain_desc") %||% "unlabelled"), call. = FALSE)
  }

  # GAP-2: without --domain-label, ms_domain_desc (set by safe_domain(),
  # shared) defaults to the raw R expression it was built from --
  # "complete.cases(bmi, ldl, fasting_glucose)" or the literal --domain
  # expression string. Full-text-verified exemplar papers (exemplars/
  # survey-design.md convention 7) describe the analytic restriction in
  # natural language and never print that code literal, so when the caller
  # did not supply --domain-label, replace the description with an
  # auto-drafted plain-language sentence (--complete-vars, using
  # --var-labels/humanized column names) or an explicit TODO placeholder
  # (a bare --domain EXPR, which cannot be auto-translated to English).
  if (is.null(opt[["domain-label"]])) {
    parts <- character(0)
    if (!is.null(complete_vars)) {
      labels <- vapply(complete_vars, label_for_var, character(1), var_labels = var_labels)
      parts <- c(parts, sprintf("complete data on %s", oxford(labels)))
    }
    if (!is.null(domain_expr)) {
      parts <- c(parts, sprintf(
        "the analytic subgroup <!-- TODO: describe this domain in plain language for the manuscript; the audited expression was: %s -->",
        domain_expr))
    }
    attr(des_used, "ms_domain_desc") <- paste(parts, collapse = " and ")
    msg("      domain label auto-drafted (no --domain-label given): %s", attr(des_used, "ms_domain_desc"))
  }
} else {
  msg("[2/6] no --domain / --complete-vars given; auditing the full design")
}
if (length(cycle_issue)) attr(des_used, "ms2_cycle_issue") <- cycle_issue

# ------------------------------------------------ 3. weight_advisor (opt) ----
wa <- NULL
adv_vars <- csv_list(opt[["advise-weight-vars"]])
if (!is.null(adv_vars)) {
  msg("[3/6] weight_advisor(): least-common-denominator weight cross-check")
  wa <- tryCatch(weight_advisor(original_data_for_audit, vars = adv_vars),
                 error = function(e) { msg("      weight_advisor() failed: %s", conditionMessage(e)); NULL })
  if (!is.null(wa)) {
    msg("      recommended weight: %s (status %s)", wa$recommended_weight %||% "NA", wa$status)
    if (!is.na(wa$recommended_weight) && !identical(wa$recommended_weight, opt[["weights"]])) {
      msg("      NOTE: recommendation differs from --weights '%s' -- see the audit report before trusting the chosen weight.", opt[["weights"]])
    }
  }
} else {
  msg("[3/6] --advise-weight-vars not given; skipping the weight_advisor() cross-check")
}

# --------------------------------------------------------- 4. audit_design ---
msg("[4/6] running audit_design()")
cycle_scan_var <- if (identical(opt[["cycle-scan-var"]], "none")) NULL else (opt[["cycle-scan-var"]] %||% "SDDSRVYR")
known_pop_total <- if (!is.null(opt[["known-pop-total"]])) {
  v <- suppressWarnings(as.numeric(opt[["known-pop-total"]]))
  if (!is.finite(v)) stop(sprintf("MS_INVALID_PARAMETER: --known-pop-total must be a number, got %s.", shQuote(opt[["known-pop-total"]])), call. = FALSE)
  v
} else NULL
deff_vars <- csv_list(opt[["deff-vars"]])

 .ms_domain_n <- attr(des_used, "ms_domain_n_kept")
.ms_audit_sets <- if (!mi_input) list(original_data_for_audit) else if (inherits(data_obj, "imputationList")) data_obj$imputations else data_obj
for (.ms_i in seq_along(.ms_audit_sets)) {
  .ms_n0 <- nrow(.ms_audit_sets[[.ms_i]])
  .ms_n1 <- if (is.null(.ms_domain_n)) .ms_n0 else .ms_domain_n[[.ms_i]]
  ms_flow_counts(.ms_n0, .ms_n1, if (mi_input) paste0("survey_audit_imputation_", .ms_i) else "survey_audit",
                 unit = "unweighted records in one imputation (not the sum of imputations)")
}
audit <- audit_design(des_used, original_data = original_data_for_audit,
                      known_pop_total = known_pop_total, deff_vars = deff_vars,
                      cycle_scan_var = cycle_scan_var)

# --------------------------------------------- 4b. checks promoted post-hoc ---
# Two checks below are computed here, at the CLI/module layer, rather than
# inside audit_design() (shared, not modified by this module): both need
# information audit_design() itself never receives (weight_advisor() runs
# separately -- Sec 12.2 -- and is never passed the design's own --weights
# choice; the 2017-2020 span-override/overlap detection above is likewise
# module-level). Adding a named list to audit$checks and recomputing
# audit$status the same way audit_design() itself does is enough for the
# new check to flow into render_audit_md()/write_audit_json() automatically
# -- neither function needs to know this check was computed late.
.recompute_status <- function(checks) {
  statuses <- vapply(checks, function(x) x$status, character(1))
  if (any(statuses == "FAIL")) "FAIL" else if (any(statuses == "WARN")) "WARN" else "PASS"
}

# -- weight_lcd_crosscheck: promote weight_advisor()'s recommendation from an
# md-only [INFO] aside (previously excluded from status aggregation and
# absent from the JSON entirely -- audit-findings.md blocker) into a real,
# aggregated check. WARN when the recommendation differs from --weights
# (spec Sec 7's normative trigger); FAIL when the backtest shows a variable
# no single candidate weight fully covers (mutually exclusive subsamples).
if (!is.null(wa)) {
  chosen <- opt[["weights"]]
  recommended <- wa$recommended_weight
  no_full_cover <- isTRUE(any(wa$var_table$fully_covers %in% FALSE))
  mismatch <- !is.na(recommended) && !identical(recommended, chosen)
  lcd_status <- if (no_full_cover) "FAIL" else if (mismatch) "WARN" else "PASS"
  lcd_note <- if (no_full_cover) {
    sprintf(paste0(
      "weight_advisor() found analysis variable(s) %s not fully covered by ANY single candidate weight ",
      "column (see %s_weight_advisor.csv/_weight_advisor_backtest.csv) -- these look like incompatible/",
      "non-overlapping subsamples that cannot share one weight (Sec 1.1); do not trust estimates from this ",
      "design without resolving that first."),
      paste(sprintf("'%s'", wa$var_table$var[wa$var_table$fully_covers %in% FALSE]), collapse = ", "), prefix)
  } else if (mismatch) {
    sprintf(paste0(
      "weight_advisor()'s least-common-denominator recommendation ('%s') differs from --weights ('%s'): the ",
      "analysis variable with the smallest covering weight population should decide the weight for the whole ",
      "analysis (Sec 1.1). Review %s_weight_advisor.csv before trusting the chosen weight."),
      recommended, chosen, prefix)
  } else if (!is.na(recommended)) {
    sprintf("weight_advisor()'s recommendation ('%s') matches --weights ('%s').", recommended, chosen)
  } else {
    "weight_advisor() could not produce a recommendation for the checked variables; see the note below."
  }
  audit$checks$weight_lcd_crosscheck <- list(
    value = list(chosen_weight = chosen, recommended_weight = recommended %||% NA_character_,
                match = !mismatch, fully_covers_all = !no_full_cover),
    status = lcd_status, note = lcd_note)
}

# -- cycle_combination overrides: a non-standard user-supplied span for the
# 2017-March 2020 code, or a standalone 2017-2018 code pooled alongside it,
# both mean the auto-generated PASS/coefficient text no longer describes
# what NCHS guidance actually sanctions (audit-findings.md).
if (length(cycle_issue) && !is.null(audit$checks$cycle_combination)) {
  extra_note <- character(0)
  if ("span_override" %in% cycle_issue) {
    extra_note <- c(extra_note, sprintf(paste0(
      "OVERRIDE DETECTED: --cycle-weight-map supplied a non-standard span for the 2017-March 2020 code ",
      "(%.4g years, user-supplied) instead of the documented 3.2 years -- the resulting merge coefficient ",
      "does NOT follow NCHS guidance (Akinbami et al., PMID 35593699) despite matching that citation's span-",
      "ratio formula mechanically; do not cite that guidance for this design."),
      unname(cyc0$spans[vapply(cyc0$codes, .ms_canon_cycle, character(1)) == "20172020"][1])))
  }
  if ("overlap" %in% cycle_issue) {
    extra_note <- c(extra_note, paste0(
      "OVERLAP DETECTED: a standalone 2017-2018 cycle code was pooled together with a 2017-March 2020 pooled ",
      "code. The 2017-March 2020 pre-pandemic file already CONTAINS the 2017-2018 data, so pooling both ",
      "double-counts those records. Remove the standalone 2017-2018 code, or verify --cycle-var actually ",
      "distinguishes disjoint row sets."))
  }
  audit$checks$cycle_combination$status <- "FAIL"
  audit$checks$cycle_combination$note <- paste(
    c(audit$checks$cycle_combination$note, extra_note)[nzchar(c(audit$checks$cycle_combination$note, extra_note))],
    collapse = " ")
}

if (length(cycle_issue) || !is.null(wa)) audit$status <- .recompute_status(audit$checks)

msg("      status: %s", audit$status)
lonely_n <- audit$checks$lonely_psu_count$value
if (isTRUE(lonely_n > 0)) {
  msg("      lonely PSU: %d stratum/strata affected -- see %s_lonely_psu_sensitivity.csv", lonely_n, prefix)
}

# --------------------------------------------------------------- 5. write ----
msg("[5/6] writing the design object and audit report")
saveRDS(des_used, file.path(outdir, paste0(prefix, "_design.rds")))

md <- render_audit_md(audit)
if (!svy_nest) {
  md <- c(md, sprintf("## nest_override_reason [INFO]"), "", opt[["nest-reason"]], "")
}
if (!is.null(wa)) {
  # Per-variable detail table backing the aggregated "weight_lcd_crosscheck"
  # check above (rendered by render_audit_md() from audit$checks, which is
  # where the PASS/WARN/FAIL verdict now actually lives -- see 4b). This
  # section is supplementary detail, not itself status-bearing, and now
  # names the weight the user actually passed (previously it appeared only
  # inside per-variable rows, never as an explicit comparison point).
  md <- c(md, "## weight_advisor_detail [INFO]", "",
          sprintf("--weights chosen for this analysis: %s", opt[["weights"]]),
          "(see the weight_lcd_crosscheck field above for the aggregated PASS/WARN/FAIL verdict)", "",
          paste(utils::capture.output(print(wa$var_table, row.names = FALSE)), collapse = "\n"),
          "", wa$note, "")
}
writeLines(enc2utf8(md), file.path(outdir, paste0(prefix, "_design_audit.md")), useBytes = TRUE)

if (requireNamespace("jsonlite", quietly = TRUE)) {
  write_audit_json(audit, file.path(outdir, paste0(prefix, "_design_audit.json")))
} else {
  msg("      jsonlite not installed; skipping %s_design_audit.json (install jsonlite for machine-readable output)", prefix)
}

if (isTRUE(lonely_n > 0)) {
  sens_tab <- audit$checks$adjust_domain_lonely_sensitivity$value
  utils::write.csv(sens_tab, file.path(outdir, paste0(prefix, "_lonely_psu_sensitivity.csv")), row.names = FALSE)
}

if (!is.null(wa)) {
  utils::write.csv(wa$var_table, file.path(outdir, paste0(prefix, "_weight_advisor.csv")), row.names = FALSE)
  if (!is.null(wa$backtest)) {
    utils::write.csv(wa$backtest, file.path(outdir, paste0(prefix, "_weight_advisor_backtest.csv")), row.names = FALSE)
  }
}

# --------------------------------------------------------------- 6. draft ----
msg("[6/6] drafting the Methods snippet")
draft <- survey_methods_snippet(des_used, audit, wa = wa, lang = lang, prefix = prefix)
writeLines(enc2utf8(draft), file.path(outdir, paste0(prefix, "_methods_snippet.md")), useBytes = TRUE)

# ------------------------------------------------------------------- 7. QC ---
# The SD-01..SD-21 guardrail family (scripts/survey_qc.R). Purely additive: it
# reads the audit list, the design objects, and the drafted text this run
# already produced, and writes two new artefacts. It changes nothing above it
# and never withholds output -- the inputs this module refuses were already
# refused upstream with a typed MS_* error.
msg("[qc] evaluating the SD-01..SD-21 design guardrails")
.sd_rep_design <- function(x) if (inherits(x, "svyimputationList")) x$designs[[1]] else x
sd_rep_used <- .sd_rep_design(des_used)
sd_rep_full <- .sd_rep_design(des_full)
qc_ctx <- list(
  audit = audit,
  des_used = des_used, des_full = des_full,
  rep_used = sd_rep_used, rep_full = sd_rep_full,
  is_mi = isTRUE(attr(des_used, "ms_mi")),
  n_imputations = attr(des_used, "ms_n_imputations"),
  weights = opt[["weights"]],
  svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]],
  svy_nest = svy_nest, nest_reason = opt[["nest-reason"]],
  domain_requested = !is.null(complete_vars) || !is.null(domain_expr),
  domain_expr = domain_expr, complete_vars = complete_vars,
  domain_label = opt[["domain-label"]],
  domain_n_kept = attr(des_used, "ms_domain_n_kept"),
  df_full = tryCatch(survey::degf(sd_rep_full), error = function(e) NA_real_),
  df_domain = tryCatch(survey::degf(sd_rep_used), error = function(e) NA_real_),
  cycle_info = cyc0,
  known_pop_total = known_pop_total,
  adv_vars = adv_vars,
  adv_missing = if (is.null(adv_vars)) character(0) else setdiff(adv_vars, names(original_data_for_audit)),
  wa = wa,
  deff_vars_user = deff_vars,
  sens_csv_written = file.exists(file.path(outdir, paste0(prefix, "_lonely_psu_sensitivity.csv"))),
  prefix = prefix, outdir = outdir, lang = lang,
  draft = draft)
qc <- sd_run_qc(qc_ctx)
writeLines(enc2utf8(sd_qc_markdown(qc)), file.path(outdir, paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(qc, file.path(outdir, paste0(prefix, "_qc.csv")), row.names = FALSE)
msg("      %d of %d guardrail(s) flagged; read %s_qc.md for the findings",
    sum(qc$status == "fail"), nrow(qc), prefix)

msg("")
msg("Done. Wrote %d file(s) to %s", length(list.files(outdir)), normalizePath(outdir))
msg("Status: %s. Read %s_design_audit.md first (PASS/WARN/FAIL summary at the top).", audit$status, prefix)

ms_content_finish()
