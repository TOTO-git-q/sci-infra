#!/usr/bin/env Rscript
# run_cmprsk.R -- one-command competing-risks workflow: cause-specific (csHR)
# and Fine-Gray subdistribution (sdHR) hazard models for every event type,
# Aalen-Johansen cumulative incidence with Gray's test, adjusted standardised
# absolute risk, the five silent engine landmines (P1-competing-risks.md sec
# 5.3/5.4/5.5/7.2/7.3) intercepted by construction, and a CR-01..CR-06 QC
# guardrail report.
#
# Usage (direct CLI):
#   Rscript run_cmprsk.R --data d.csv --time etime --status cr_status \
#     --event-labels "1=PCM,2=Death" --objective etiologic \
#     --covariates age,sex,mspike --exposure mspike --treatment hi \
#     --timepoints 60,120,240 --outdir out/
#
# Usage (spec.yaml -- this module's OWN minimal reader, see read_cr_spec()
# below and open_issue #3 in the accompanying report for why it does not go
# through _shared/scripts/spec.R's validate_spec()):
#   Rscript run_cmprsk.R --spec spec.yaml
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(here, "cr_core.R"))
  source(file.path(here, "cr_qc.R"))
  source(file.path(here, "cr_report.R"))
  library(survival)
  library(cmprsk)
  library(prodlim)      # unqualified Hist() below relies on this being attached
  library(tidycmprsk)
  library(riskRegression)
  library(survey)
  library(Hmisc)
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

parse_kv_list <- function(s, pair_sep = ",", kv_sep = "=") {
  if (is.null(s) || !nzchar(s)) return(NULL)
  parts <- trimws(strsplit(s, pair_sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return(NULL)
  keys <- character(length(parts)); vals <- character(length(parts))
  for (i in seq_along(parts)) {
    j <- regexpr(kv_sep, parts[i], fixed = TRUE)
    if (j < 0) .cr_stop("MS_INVALID_PARAMETER", sprintf("could not parse '%s' as key%svalue.", parts[i], kv_sep))
    keys[i] <- trimws(substr(parts[i], 1, j - 1)); vals[i] <- trimws(substr(parts[i], j + 1, nchar(parts[i])))
  }
  stats::setNames(vals, keys)
}

USAGE <- "
Competing-risks workflow (medstat / competing-risks skill)

Required (or supply --spec instead)
  --data PATH             CSV (or .rds), one row per participant
  --time NAME              follow-up time column
  --status NAME            0=censored, 1..k=event-type codes (see cr_status())
  --objective etiologic|prognostic   REQUIRED, no default (P1 sec 2.4: this
                          decides which model family is the PRIMARY analysis
                          and cannot be guessed by the engine)
  --covariates a,b,c       full adjustment set for BOTH model families
  --exposure NAME          the covariate in --covariates used for template
                          wording and picked out of the fitted coefficient
                          table (may be the same as one of --covariates)

Event labelling / triage
  --event-labels '1=CVD death,2=Non-CVD death'
  --event-of-interest CODE   which event drives the >10%% competing-event
                          triage (sec 1.1); default = smallest code present

Timepoints (required, at least one)
  --risk-floor <INT>       0 (default, unchanged) or >=10: truncate CIF/KM display below the unweighted risk floor
  --timepoints 60,120,240   months (or whatever unit --time is in); used for
                          the CIF table and the absolute-risk table

Adjusted absolute risk (optional; skipped if not given)
  --treatment NAME         a 2-level covariate to use as the standardised
                          absolute-risk contrast group (P1 sec 3.3)
  --absrisk-adjust a,b,c   adjustment set for the absolute-risk contrast ONLY;
                          default = --covariates minus --treatment minus
                          --exposure. Override this if --treatment is NOT a
                          discretisation of --exposure and you want the
                          continuous --exposure included as a confounder in
                          the standardisation model (the default excludes it
                          because the common case -- --treatment is a
                          high/low split of --exposure itself -- is collinear
                          with --exposure and silently attenuates the
                          contrast toward null if both are included)

Complex survey design (all three or none)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false        PSU nested in strata (default true when survey given)

Fine-Gray engine
  --engine finegray|tidycmprsk   default 'finegray'; 'tidycmprsk' is refused
                          when a survey design is given (P1 sec 6.3: neither
                          cmprsk nor tidycmprsk accepts weights)

RCS (optional; --exposure must be continuous)
  --rcs                    build a restricted cubic spline basis for
                          --exposure BEFORE any finegray() expansion (P1 sec
                          7.2) and use it in place of the plain linear term
  --rcs-nk N               number of knots (default 4)
  --rcs-knots 'v1,v2,...'  explicit knot locations (overrides --rcs-nk)

Multi-event individual absolute risk (opt-in; off by default, P1 sec 4.3)
  --allow-fg-multi-cif     also compute the total-failure-probability check
                          (qc/total_failure_probability.md) -- ONLY entered
                          when this flag is given

NHANES-style cause-of-death cycle-granularity check (P1 sec 6.2)
  --cycle-var NAME         a cycle-label column; when given, checks whether
                          --raw-cause-var's distinct-value set is constant
                          across cycles
  --raw-cause-var NAME     the (possibly finer-grained) raw cause-of-death
                          column to check; defaults to --status

Reader-facing labels (optional; raw column names/machine ids are used
unchanged when absent -- same convention as assoc-workflow/baseline-table)
  --labels 'a=Label a;b=Label b'   display names for --exposure/--treatment/
                          --covariates columns, substituted into the drafted
                          Methods/Results text, the hazard/absolute-risk/CIF
                          tables, and the CIF figure's legend/risk-table rows
                          (raw column names stay in the .csv for machine
                          reuse). Unmapped columns keep their raw name --
                          this never blocks a run. Event-type display names
                          are --event-labels, not this flag.
  --labels-file PATH       alternative to --labels: a CSV with columns
                          'variable,label'

CR-02 draft-text scan (P1 sec 4.1; see references/qc-rules.md)
  --scan-draft PATH        also feed this file's text through CR-02's
                          sdHR/csHR misreading scan (a plain text/markdown
                          fragment you wrote yourself, e.g. a Discussion
                          paragraph). Without this flag CR-02 conditions 1-2
                          only ever see this engine's own fixed-template
                          text, which never contains a banned phrase --
                          condition 3 (sdHR reported with no absolute-risk
                          companion) is unaffected either way.

QC override
  --force                  produce the draft even if a blocking QC rule
                          triggered (recorded in provenance/)

Input via spec.yaml instead of the flags above
  --spec PATH              this module's OWN minimal YAML reader (see
                          read_cr_spec() in this file) -- any flag also given
                          on the command line overrides the spec's value

General multistate models (several transient states / reversible transitions /
panel data / state occupation probabilities / length of stay)
  --multistate            switch to the multistate engine. Competing risks is
                          the DEGENERATE case of that model (one transient
                          state, several absorbing states, no return), so the
                          two halves share this one command. Run
                            Rscript run_cmprsk.R --multistate --help
                          for the full multistate option list (--engine
                          auto|mstate|msm|flexsurv|survival, --ms-clock
                          forward|reset, --ms-timepoints, --los, --hr-display,
                          --occprob-style, --stack-order, --swimmer, --sankey,
                          --test-markov, ...). None of the options above apply
                          in multistate mode, and none of the multistate
                          options change anything without --multistate.

Output
  --outdir PATH            output directory (default ./cr_output)
  --prefix TEXT            filename prefix (default 'cr')
  --alpha A                significance level (default 0.05)
  --seed N                 random seed (default 20250814)
"

# ------------------------------------------------------------- spec.yaml -----
# read_cr_spec(): a MINIMAL, STANDALONE yaml reader for this module only.
# _shared/scripts/spec.R's validate_spec() rejects a competing_risks: block
# outright (unknown key 'competing_risks', outcome.type not in its
# cox/logistic/linear/poisson whitelist, etc -- verified while building this
# module, matches the P1 report's open_issue #3). Extending validate_spec()
# would mean editing _shared/, which is out of this module's editable scope
# by house rule, so this reads its own small, self-contained schema instead
# (yaml::read_yaml() + a flat field map) rather than depending on spec.R at
# all. This is a DELIBERATE, documented workaround for a recorded open_issue,
# not an oversight -- see references/troubleshooting.md.
read_cr_spec <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    .cr_stop("MS_MISSING_PACKAGE", "the 'yaml' package is required for --spec (install.packages('yaml')).")
  }
  y <- yaml::read_yaml(path)
  args <- character(0)
  add <- function(flag, val) if (!is.null(val) && !(is.character(val) && !nzchar(val))) args <<- c(args, sprintf("--%s", flag), as.character(val))
  addf <- function(flag) if (isTRUE(y[[flag]])) args <<- c(args, sprintf("--%s", flag))

  add("data", y$data)
  out <- y$outcome %||% list()
  add("time", out$time); add("status", out$status)
  if (!is.null(out$event_labels)) {
    pairs <- vapply(names(out$event_labels), function(k) sprintf("%s=%s", k, out$event_labels[[k]]), character(1))
    add("event-labels", paste(pairs, collapse = ","))
  }
  add("event-of-interest", out$event_of_interest)
  cr <- y$competing_risks %||% list()
  add("objective", cr$objective)
  if (!is.null(cr$timepoints)) add("timepoints", paste(unlist(cr$timepoints), collapse = ","))
  add("engine", cr$engine)
  addf_val <- function(nm) if (!is.null(cr[[nm]]) && isTRUE(cr[[nm]])) TRUE else FALSE
  if (isTRUE(cr$allow_fg_multi_cif)) args <- c(args, "--allow-fg-multi-cif")
  exp <- y$exposure %||% list()
  add("exposure", exp$var); add("treatment", exp$treatment)
  if (!is.null(exp$rcs) && isTRUE(exp$rcs)) args <- c(args, "--rcs")
  add("rcs-nk", exp$rcs_nk)
  mdl <- y$models %||% list()
  covars <- mdl$covariates %||% mdl$model3
  if (!is.null(covars)) add("covariates", paste(unlist(covars), collapse = ","))
  svy <- y$survey %||% list()
  add("weights", svy$weights); add("svy-strata", svy$strata); add("svy-psu", svy$psu)
  if (!is.null(svy$nest)) add("nest", if (isTRUE(svy$nest)) "true" else "false")
  add("cycle-var", y$cycle_var); add("raw-cause-var", y$raw_cause_var)
  outp <- y$output %||% list()
  add("outdir", outp$outdir); add("prefix", outp$prefix); add("alpha", outp$alpha); add("seed", outp$seed)
  args
}


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("allow-fg-multi-cif","force","multistate","no-los","rcs")) {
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
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --absrisk-adjust VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --allow-fg-multi-cif true|false  Explicit value; a bare switch means true.\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covariates VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-of-interest VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hr-display VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --los VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ms-clock VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ms-timepoints VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --multistate true|false  Explicit value; a bare switch means true.\n  --nest true|false  Explicit value; a bare switch means true.\n  --objective VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --occprob-style VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --raw-cause-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rcs true|false  Explicit value; a bare switch means true.\n  --rcs-knots VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rcs-nk VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --risk-floor VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sankey VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --scan-draft VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --stack-order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --status VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --swimmer VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --test-markov VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --timepoints VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treatment VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) {
  # `--multistate --help` prints the multistate option list instead; plain
  # `--help` (and a bare invocation) still prints exactly the text above.
  if (.ms_cli_bool(opt_cli[["multistate"]])) {
    source(file.path(here, "ms_core.R")); source(file.path(here, "ms_report.R")); source(file.path(here, "ms_run.R"))
    cat(MS_USAGE)
  } else {
    cat(USAGE)
  }
  quit(status = 0)
}

opt <- opt_cli
# --spec is the competing-risks reader (read_cr_spec() below); it has no
# multistate schema, so the combination is refused HERE, before that reader
# runs and fails with a confusing YAML error instead.
if (.ms_cli_bool(opt_cli[["multistate"]]) && !is.null(opt_cli[["risk-floor"]])) {
  .cr_stop("MS_INVALID_PARAMETER", "--risk-floor applies to the competing-risk CIF/KM route, not --multistate.")
}
if (.ms_cli_bool(opt_cli[["multistate"]]) && !is.null(opt_cli[["spec"]])) {
  .cr_stop("MS_INVALID_PARAMETER",
           "--spec is a legacy (competing-risks) input only; pass the --ms-* flags directly in --multistate mode.")
}
if (!is.null(opt_cli[["spec"]])) {
  spec_args <- read_cr_spec(opt_cli[["spec"]])
  opt_spec <- parse_args(spec_args)
  opt <- utils::modifyList(opt_spec, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

# ------------------------------------------------------------ multistate ----
# --multistate (Phase-5 R2): a GENERAL multistate model -- several transient
# states, reversible transitions, panel/interval-censored data, state
# occupation probabilities and length of stay -- of which the competing-risks
# analysis above is the degenerate special case (one transient state, several
# absorbing states, no return; see acceptance/exemplars/multistate/PACK.md
# appendix A.1).
#
# The branch is taken HERE, before any competing-risks-only required argument
# is validated and before any output directory is created, and it returns
# without falling through. Nothing below this point runs in multistate mode,
# and nothing in ms_core.R/ms_report.R/ms_run.R is reachable without
# --multistate -- which is what makes every legacy command line's output
# byte-identical across this upgrade (tests/run_smoke_test.R section 8 checks
# exactly that against a recorded baseline). The multistate packages are
# require()d lazily inside those files, never attached here, so even
# provenance/session_info.txt is unchanged on the legacy path.
if (.ms_cli_bool(opt[["multistate"]])) {
  source(file.path(here, "ms_core.R"))
  source(file.path(here, "ms_report.R"))
  source(file.path(here, "ms_run.R"))
  ms_main(opt, here)
  quit(status = 0)
}

need <- c("data", "time", "status", "objective", "covariates", "exposure")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  .cr_stop("MS_INVALID_PARAMETER", sprintf("missing required argument(s): %s", paste0("--", missing_req, collapse = ", ")))
}
if (!opt[["objective"]] %in% c("etiologic", "prognostic")) {
  .cr_stop("MS_MISSING_OBJECTIVE", "--objective must be 'etiologic' or 'prognostic' -- P1 sec 2.4: this decides which model family (cause-specific vs Fine-Gray) is the PRIMARY analysis and the engine will not guess it.")
}
tp <- suppressWarnings(as.numeric(csv_list(opt[["timepoints"]])))
if (!length(tp) || anyNA(tp)) .cr_stop("MS_INVALID_PARAMETER", "--timepoints must be at least one comma-separated number.")
tp <- sort(unique(tp))

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
bool_opt <- function(k, default) { if (is.null(opt[[k]])) return(default); tolower(opt[[k]]) %in% c("true", "1", "yes") }

risk_floor <- num_opt("risk-floor", 0)
if (length(risk_floor) != 1L || !is.finite(risk_floor) || risk_floor != floor(risk_floor) ||
    !(risk_floor == 0 || risk_floor >= 10)) .cr_stop("MS_INVALID_PARAMETER", "--risk-floor must be 0 (off) or an integer >=10.")
outdir <- opt[["outdir"]] %||% "cr_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "cr"
ms_run_start(outdir, prefix, module = "competing-risks")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"competing-risks",outdir,prefix)
alpha <- num_opt("alpha", 0.05)
if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) .cr_stop("MS_INVALID_PARAMETER", "--alpha must be a single number strictly between 0 and 1.")
seed <- num_opt("seed", 20250814)
set.seed(seed)
force <- .ms_cli_bool(opt[["force"]])
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------ labels (A dim-2) --
# --labels/--labels-file: same CLI convention and semicolon pair-separator
# as assoc-workflow/baseline-table's own --labels (see run_assoc.R's own
# comment for the rationale) -- this module had NO label mechanism at all
# before this fix (this suite's own acceptance report FAIL-01/FAIL-05:
# raw column names like `mspike` and machine analysis ids like
# `cause_specific_event1` appeared verbatim in every reader-facing artefact).
# Reader-facing display names only -- raw column names are still what every
# .csv carries and what --exposure/--treatment/--covariates take on the
# command line; var_labels only changes what a human READS.
if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
  .cr_stop("MS_INVALID_PARAMETER", "pass either --labels or --labels-file, not both.")
}
var_labels <- NULL
if (!is.null(opt[["labels"]])) {
  var_labels <- parse_kv_list(opt[["labels"]], pair_sep = ";")
} else if (!is.null(opt[["labels-file"]])) {
  if (!file.exists(opt[["labels-file"]])) .cr_stop("MS_FILE_NOT_FOUND", opt[["labels-file"]])
  lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) {
    .cr_stop("MS_INVALID_PARAMETER", "--labels-file must have columns 'variable,label'.")
  }
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}
scan_draft_path <- opt[["scan-draft"]]
if (!is.null(scan_draft_path) && !file.exists(scan_draft_path)) .cr_stop("MS_FILE_NOT_FOUND", scan_draft_path)

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) .cr_stop("MS_FILE_NOT_FOUND", opt[["data"]])
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) .cr_stop("MS_EMPTY_DATA", "the input file has no rows.")

# audit-0902 F-2 companion. Ordinary column names -- `time`, `status`, `event`,
# `start`, `stop` -- are all supported, and the engine's formulas now name the
# user's columns outright instead of reaching for them through get() (see
# .cr_sym() in cr_core.R). The names below are different: they are this engine's
# OWN working columns, written into the analytic frame while it runs, and a user
# column of the same name would be overwritten with no warning and no error.
# That is the one case this module genuinely cannot support, so it is refused
# with a typed code and a name-by-name message rather than left to corrupt a
# result silently.
.CR_RESERVED_COLS <- c(".cr_status_num", ".cr_status_fac", ".cr_id", ".cr_w",
                       ".cr_ev_tmp", ".fgsvyw",
                       paste0(".cr_fg_", c("start", "stop", "status", "wt")))
.cr_reserved_hit <- intersect(names(dat), .CR_RESERVED_COLS)
if (length(.cr_reserved_hit)) {
  .cr_stop("MS_RESERVED_COLUMN", sprintf(paste0(
    "the input carries column(s) named %s, which this engine uses for its own working columns and would ",
    "overwrite without warning. Rename them before re-running. The full reserved list is: %s. Ordinary ",
    "names such as time, status, event, start and stop are NOT reserved and need no renaming."),
    paste(.cr_reserved_hit, collapse = ", "), paste(.CR_RESERVED_COLS, collapse = ", ")))
}

time_var <- opt[["time"]]; status_var <- opt[["status"]]
covariates <- csv_list(opt[["covariates"]])
# covariates_orig: the adjustment set exactly as the user typed it, BEFORE
# --exposure is auto-added below. Used for the absolute-risk contrast's
# adjustment set (adjust_vars, sec 6 below) instead of `covariates` --
# verified as a real bug while building this module: when --treatment is a
# discretisation of --exposure (P1 sec 3.3's own worked example -- a
# high/low split of a continuous biomarker), re-including the continuous
# --exposure in that SAME standardisation model is collinear with
# --treatment and silently washes the adjusted risk contrast toward null
# (13.4% vs 5.7% crude became 9.9% vs 9.2% "adjusted" for exactly this
# reason on this module's own worked example before this fix).
covariates_orig <- covariates
exposure <- opt[["exposure"]]
if (!exposure %in% covariates) covariates <- c(exposure, covariates)
treatment_var <- opt[["treatment"]]
absrisk_adjust <- if (!is.null(opt[["absrisk-adjust"]])) csv_list(opt[["absrisk-adjust"]]) else NULL
engine <- opt[["engine"]] %||% "finegray"

weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
n_svy_given <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy_given > 0 && n_svy_given < 3) {
  .cr_stop("MS_SURVEY_INCOMPLETE", "--weights/--svy-strata/--svy-psu were partially given. A declared complex survey design must be complete (all three) or absent (all three).")
}
svy_nest <- if (n_svy_given == 3) bool_opt("nest", TRUE) else TRUE
weighted_run <- n_svy_given == 3
if (weighted_run && identical(engine, "tidycmprsk")) {
  .cr_stop("MS_INVALID_PARAMETER", "--engine tidycmprsk cannot be used with a complex survey design: neither cmprsk nor tidycmprsk accepts sampling weights (P1 sec 6.3). Fine-Gray is fitted via finegray()+svycoxph() automatically whenever --weights/--svy-strata/--svy-psu are given.")
}

use_rcs <- .ms_cli_bool(opt[["rcs"]])
rcs_nk <- as.integer(num_opt("rcs-nk", 4))
rcs_knots_explicit <- csv_list(opt[["rcs-knots"]])

allow_fg_multi <- .ms_cli_bool(opt[["allow-fg-multi-cif"]])
cycle_var <- opt[["cycle-var"]]
raw_cause_var <- opt[["raw-cause-var"]] %||% status_var

# --------------------------------------------------------- status coding -----
msg("[1/10] canonicalising the event-status column")
event_labels <- parse_kv_list(opt[["event-labels"]])
cr <- cr_status(dat[[status_var]], event_labels = event_labels)
msg("      %s", paste(sprintf("%s=%d", cr$counts$label, cr$counts$n), collapse = "; "))
event_of_interest <- if (!is.null(opt[["event-of-interest"]])) as.integer(opt[["event-of-interest"]]) else min(cr$codes)
triage <- cr_triage(cr, event_of_interest)
msg("      competing events (excluding event %d and censoring) = %.1f%% of all outcomes (n_outcomes=%d; N=%d incl. censored) -- tier: %s",
    event_of_interest, triage$pct_compete, triage$n_outcomes, triage$n_total, triage$tier)

# --------------------------------------------------------- complete-case -----
msg("[2/10] building the complete-case analytic set")
dat[[".cr_status_num"]] <- cr$status_num
dat[[".cr_status_fac"]] <- cr$status_fac
needed <- unique(c(time_var, status_var, covariates, treatment_var, weights, svy_strata, svy_psu, cycle_var, raw_cause_var))
needed <- needed[!is.na(needed) & nzchar(needed)]
miss_cols <- setdiff(needed, names(dat))
if (length(miss_cols)) .cr_stop("MS_MISSING_COLUMNS", paste(miss_cols, collapse = ", "))

if (weighted_run) {
  # WP-F1.1: the design is built ONCE on the full rows; the complete-case set is
  # a DOMAIN of it (safe_domain() = subset()). .cr_cc carries the same
  # complete-case flag as a column of the full data so the Fine-Gray expansion
  # (fit_finegray_weighted()) can run on the full rows and be subset() to the
  # same domain, instead of rebuilding a design on filtered rows.
  cc_vars <- unique(c(needed, ".cr_status_num", ".cr_status_fac"))
  dat[[".cr_cc"]] <- stats::complete.cases(dat[, cc_vars, drop = FALSE])
  des_full <- build_design(dat, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
  des_cc <- safe_domain(des_full, complete_vars = cc_vars,
                        label = "competing-risks complete-case set")
  n_total <- nrow(dat); n_cc <- attr(des_cc, "ms_domain_n_kept")
  if (sum(dat[[".cr_cc"]]) != n_cc) .cr_stop("MS_MODEL_FAILED", "internal: complete-case flag disagrees with the survey domain.")
  d_cc <- des_cc$variables
} else {
  cc <- stats::complete.cases(dat[, unique(c(needed, ".cr_status_num")), drop = FALSE])
  d_cc <- dat[cc, , drop = FALSE]
  n_total <- nrow(dat); n_cc <- nrow(d_cc)
  des_cc <- NULL
}
msg("      n_total=%d n_cc=%d dropped=%d (%.1f%%)", n_total, n_cc, n_total - n_cc, 100 * (n_total - n_cc) / n_total)
ms_flow_input(n_total, analysis_id = "*")
ms_flow_exclude(n_total - n_cc, "Incomplete model variables or survey eligibility", analysis_id = "*")
ms_flow_analysed(n_cc, analysis_id = "*")
cr_cc <- list(status_num = d_cc[[".cr_status_num"]], status_fac = d_cc[[".cr_status_fac"]],
             codes = cr$codes, k = cr$k, labels = cr$labels, counts = cr$counts)

# --------------------------------------------------------------- RCS basis ---
rcs_info <- NULL
model_terms <- covariates
rcs_knot_check_ok <- NA
if (use_rcs) {
  msg("[3/10] building the RCS basis for %s (BEFORE any finegray() expansion, P1 sec 7.2)", exposure)
  xk <- rcs_knots(d_cc[[exposure]], nk = rcs_nk, knots = if (length(rcs_knots_explicit)) as.numeric(rcs_knots_explicit) else NULL)
  basis <- rcs_basis(d_cc[[exposure]], xk)
  d_cc <- cbind(d_cc, as.data.frame(basis))
  if (weighted_run) {
    des_cc$variables <- cbind(des_cc$variables, as.data.frame(basis))
    # the Fine-Gray expansion runs on the full rows, so the basis (knots fixed
    # on the complete-case rows above) is carried there too; rows outside the
    # domain are never used by a fit, their basis cells stay NA.
    basis_full <- matrix(NA_real_, nrow(dat), ncol(basis), dimnames = list(NULL, colnames(basis)))
    basis_full[dat[[".cr_cc"]], ] <- basis
    dat <- cbind(dat, as.data.frame(basis_full))
  }
  model_terms <- c(colnames(basis), setdiff(covariates, exposure))
  rcs_info <- list(knots = xk, basis_cols = colnames(basis))
  # CR-04's job is a BUILD-ORDER guarantee, not a numerical-equality check:
  # this engine's only code path computes the spline basis ONCE, here, on
  # the pre-expansion complete-case set, and cbind()s it in before any
  # finegray() call below -- so the basis actually used for fitting can
  # never be the wrong one. rcs_knot_check_ok is TRUE by construction on
  # this path (recorded for the QC audit trail, not re-derived at runtime).
  #
  # The magnitude of the landmine this sidesteps (P1 sec 7.2) IS worth
  # surfacing as evidence, the same way CR-01 surfaces the 1-KM-vs-CIF gap:
  # knots recomputed on what a finegray()-expanded copy of the exposure
  # column would look like differ from the correct pre-expansion knots.
  # This is EXPECTED (it is the landmine itself, not a bug) and is reported
  # to qc/warnings.md as a diagnostic, never as a "did this run go wrong" flag.
  rcs_knot_check_ok <- TRUE
  fg_probe <- survival::finegray(survival::Surv(t, s) ~ .,
                                 data = data.frame(t = d_cc[[time_var]], s = d_cc[[".cr_status_fac"]],
                                                   x = d_cc[[exposure]]),
                                 etype = as.character(cr$codes[1]))
  xk_post <- tryCatch(rcs_knots(fg_probe$x, nk = rcs_nk), error = function(e) NULL)
  rcs_shift <- if (!is.null(xk_post) && length(xk_post) == length(xk)) max(abs(xk - xk_post)) else NA_real_
  if (is.finite(rcs_shift) && rcs_shift > 1e-9) {
    message(sprintf(paste("MS_NOTE: illustrative only -- knots computed on a finegray()-expanded",
                          "copy of %s would shift by up to %.4g from the correct pre-expansion",
                          "knots actually used (P1 sec 7.2's landmine D). This run used the",
                          "pre-expansion knots throughout; no action needed."), exposure, rcs_shift))
  }
} else {
  msg("[3/10] no --rcs; using the linear term for %s", exposure)
}

# ------------------------------------------------ per-event model fitting ----
msg("[4/10] fitting cause-specific + Fine-Gray models for every event type (%s)", paste(cr$codes, collapse = ","))
et_all <- new_effect_table()
events_res <- list()
zph_by_event <- list()
cs_rows_all <- list(); sd_rows_all <- list()  # for cr_hazard_wide_table() (Table 1, FAIL-07)
for (cd in cr$codes) {
  ev_label <- cr$labels[[as.character(cd)]]
  n_ev <- sum(cr_cc$status_num == cd)
  cs <- fit_cause_specific(d_cc, time_var, cr_cc$status_num, cd, model_terms,
                           design = if (weighted_run) des_cc else NULL)
  if (weighted_run) {
    fg <- fit_finegray_weighted(dat, time_var, cd, model_terms,
                                weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
  } else {
    fg <- fit_finegray_unweighted(d_cc, time_var, cr_cc$status_fac, cd, model_terms, engine = engine)
  }

  # --rcs (P1 sec 7.4/MUST-12, this suite's own FAIL-04): report the joint
  # Overall/Non-linearity Wald tests, never a single spline-basis-column
  # coefficient masquerading as "the" exposure's hazard ratio (the old
  # `rcs_info$basis_cols[1]` -- i.e. rcs_1, the linear basis column -- used
  # to be extracted via cr_hr_rows() exactly like a plain continuous term
  # and printed as if its exp(coef) were the exposure's overall HR, with the
  # other basis columns silently dropped and no joint test recovering them).
  if (use_rcs) {
    cs_rows <- cr_rcs_wald_rows(cs$fit, exposure, rcs_info$basis_cols, "csHR",
                                sprintf("cause_specific_event%d", cd), design_df = cs$design_df,
                                n_unweighted = n_cc, n_events = n_ev, weighted = cs$weighted,
                                test_name = if (cs$weighted) "svycoxph" else "coxph")
    sd_rows <- cr_rcs_wald_rows(fg$fit, exposure, rcs_info$basis_cols, "sdHR",
                                sprintf("finegray_event%d", cd),
                                design_df = if (identical(fg$kind, "tidycmprsk")) NA_real_ else fg$design_df,
                                n_unweighted = n_cc, n_events = n_ev,
                                weighted = isTRUE(fg$weighted),
                                test_name = if (identical(fg$kind, "tidycmprsk")) "tidycmprsk::crr"
                                            else if (isTRUE(fg$weighted)) "svycoxph"
                                            else "coxph (finegray weights, robust SE)")
  } else {
    exposure_terms <- exposure
    cs_rows <- cr_hr_rows(cs$fit, exposure_terms, "csHR", sprintf("cause_specific_event%d", cd), alpha = alpha,
                          design_df = cs$design_df, n_unweighted = n_cc, n_events = n_ev, weighted = cs$weighted,
                          test_name = if (cs$weighted) "svycoxph" else "coxph",
                          notes = "Cause-specific hazard model: other event types are censored.")
    sd_rows <- if (identical(fg$kind, "tidycmprsk")) {
      tt <- as.data.frame(broom::tidy(fg$fit, conf.int = TRUE, conf.level = 1 - alpha))
      hit <- tt[tt$term %in% exposure_terms, ]
      et_tmp <- new_effect_table()
      for (i in seq_len(nrow(hit))) {
        et_tmp <- add_effect_rows(et_tmp, term = hit$term[i], analysis_id = sprintf("finegray_event%d", cd),
                                  effect_type = "sdHR", estimate = exp(hit$estimate[i]),
                                  ci_low = exp(hit$conf.low[i]), ci_high = exp(hit$conf.high[i]), ci_level = round(1 - alpha, 10),
                                  p_value = hit$p.value[i],
                                  n_unweighted = n_cc, n_events = n_ev, weighted = FALSE, test_name = "tidycmprsk::crr",
                                  notes = "Fine-Gray subdistribution hazard model: risk set retains participants who experienced a competing event.", validate = FALSE)
      }
      et_tmp
    } else {
      cr_hr_rows(fg$fit, exposure_terms, "sdHR", sprintf("finegray_event%d", cd), alpha = alpha,
                design_df = fg$design_df, n_unweighted = n_cc, n_events = n_ev, weighted = fg$weighted,
                test_name = if (fg$weighted) "svycoxph" else "coxph (finegray weights, robust SE)",
                notes = "Fine-Gray subdistribution hazard model: risk set retains participants who experienced a competing event.")
    }
  }
  cs_rows_all[[as.character(cd)]] <- cs_rows; sd_rows_all[[as.character(cd)]] <- sd_rows
  # suppressWarnings: effect_type "csHR"/"sdHR" are outside EFFECT_TYPE_VOCAB
  # by design (P1 sec 12.6 open_issue #1 -- accepted as a warning-only, never
  # blocking, gap in the shared schema; _shared/ is read-only for this
  # module). The "zero rows" warning is combine_effect_tables() seeing
  # et_all's own still-empty starting table on the first event type.
  et_all <- suppressWarnings(combine_effect_tables(et_all, cs_rows, sd_rows))

  ms_content_fitted_levels(cs$fit)
  zph <- if (!identical(fg$kind, "tidycmprsk")) cox_zph_fg(fg$fit) else NULL
  zph_global_p <- if (!is.null(zph)) tryCatch(zph$table["GLOBAL", "p"], error = function(e) NA_real_) else NA_real_
  zph_by_event[[as.character(cd)]] <- zph

  rcs_res <- NULL
  cs_row1 <- NULL; sd_row1 <- NULL
  if (use_rcs) {
    rcs_res <- list(cs_overall = cs_rows[cs_rows$level == "Overall (Wald)", ][1, ],
                    cs_nonlin  = cs_rows[cs_rows$level == "Non-linearity (Wald)", ][1, ],
                    sd_overall = sd_rows[sd_rows$level == "Overall (Wald)", ][1, ],
                    sd_nonlin  = sd_rows[sd_rows$level == "Non-linearity (Wald)", ][1, ])
  } else {
    cs_row1 <- cs_rows[cs_rows$term == exposure_terms[1], ][1, ]
    sd_row1 <- sd_rows[sd_rows$term == exposure_terms[1], ][1, ]
  }
  events_res[[as.character(cd)]] <- list(code = cd, label = ev_label, n_events = n_ev,
                                         cshr_row = cs_row1, sdhr_row = sd_row1, rcs = rcs_res,
                                         zph_global_p = zph_global_p, fg_fit = fg, cs_fit = cs)
}
msg("      done (%d event type(s) x 2 model families = %d models)", cr$k, 2 * cr$k)

# ------------------------------------------------------------- CIF + Gray ----
# weights = the sampling-weight column NAME under a declared survey design,
# else NULL -- cif_estimate() dispatches on this internally (P1 sec 6.4: a
# weighted CIF gets a weighted POINT ESTIMATE via survfit(weights=), no CI,
# no Gray's test; see that function's header comment). Passing this through
# is the fix for this module's own blocking defect: an earlier version never
# threaded weights into cif_estimate()/cif_risk_table() at all, so a
# declared survey design produced byte-identical CIF/Gray/risk-table output
# with or without --weights/--svy-strata/--svy-psu while the drafted
# Methods claimed every estimate was weighted.
msg("[5/10] Aalen-Johansen CIF%s + Gray's test", if (weighted_run) " (weighted point estimate, P1 sec 6.4)" else "")
ci_all <- cif_estimate(d_cc, time_var, cr_cc$status_fac, treatment_var, tp, weights = if (weighted_run) weights else NULL,
                       alpha = alpha)
risk_tbl <- cif_risk_table(d_cc, time_var, cr_cc$status_fac, treatment_var, c(0, tp))
km_sum <- km_sum_check(cr_cc, d_cc, time_var, tp)
km_cif_tbl <- km_vs_cif_table(cr_cc, d_cc, time_var, tp)
# km_cif_full: the SAME 1-KM-vs-CIF comparison, but over every observed
# event/censoring time up to the reporting horizon rather than only the
# `--timepoints` values -- figures/*_km_vs_cif.png draws from this (an
# actual curve, not a `--timepoints`-many-point staircase, the same fix as
# the main CIF curve above); qc/*_km_vs_cif.csv keeps using the coarser
# `--timepoints`-only km_cif_tbl, which is what that file is documented to
# be (the exact numeric evidence at the requested reporting times).
km_full_times <- sort(unique(c(0, d_cc[[time_var]][d_cc[[time_var]] <= max(tp)])))
km_cif_full <- if (length(km_full_times) > 1) km_vs_cif_table(cr_cc, d_cc, time_var, km_full_times) else km_cif_tbl

# ---------------------------------------------------- absolute risk + CR-05 --
if (!is.null(treatment_var)) {
  msg("[6/10] adjusted standardised absolute risk (treatment = %s)", treatment_var)
  levs <- sort(unique(as.character(d_cc[[treatment_var]])))
  if (length(levs) != 2) {
    .cr_stop("MS_INVALID_PARAMETER", sprintf("--treatment '%s' must have exactly 2 levels in the complete-case set (found %s).",
                                             treatment_var, paste(levs, collapse = ",")))
  }
  adjust_vars <- absrisk_adjust %||% setdiff(covariates_orig, treatment_var)
  for (cd in cr$codes) {
    ar <- absolute_risk_ate(d_cc, time_var, cr_cc$status_fac, treatment_var, adjust_vars, cd, tp,
                            weighted = weighted_run, weights = weights, alpha = alpha)
    mr <- ar$mean_risk; dr <- ar$diff_risk
    hz <- max(tp)
    row_d <- if (!is.null(dr)) dr[dr$time == hz, ] else NULL
    # levA/levB: read directly from ate()'s OWN diffRisk$A/$B (or the
    # weighted-branch equivalent, which follows the same A/B convention --
    # see cr_core.R::absolute_risk_ate()) instead of re-deriving A/B by
    # sort()-ing the level NAME strings here. Verified as a real bug while
    # building this module: riskRegression::ate()'s diffRisk$A/$B follows
    # the TREATMENT COLUMN'S OWN factor-level order (levs[1] = first level),
    # which only happens to match alphabetical sort() for a character column
    # (R coerces it to a factor with alphabetical levels by default) -- a
    # user's factor column with an explicit non-alphabetical level order
    # (e.g. `factor(hi, levels = c("low","high"))`, a legitimate --data .rds
    # input) makes ate() report A="low"/B="high" while this code's own
    # sort()-based `levs` still said A="high"/B="low", silently flipping
    # every hi_is_2 decision below and, with it, the sign of every reported
    # CI -- producing a point estimate that fell outside its own 95% CI in
    # the drafted text (the table, built by cr_riskdiff_rows() from dr$A/$B
    # directly, was always correct; only this draft-facing branch was wrong).
    levA <- if (!is.null(row_d) && nrow(row_d)) as.character(row_d$A[1]) else levs[1]
    levB <- if (!is.null(row_d) && nrow(row_d)) as.character(row_d$B[1]) else levs[2]
    r1 <- mr[mr$treatment == levA & mr$time == hz, ]  # "A"
    r2 <- mr[mr$treatment == levB & mr$time == hz, ]  # "B"
    # "hi"/"lo" are assigned by ACTUAL RISK MAGNITUDE at the reporting
    # horizon, never by sorting the level NAME strings alphabetically --
    # verified as a real bug while building this module: a --treatment
    # column with literal values "high"/"low" sorts as c("high","low")
    # (h < l), which used to make "high" become sort-position levs[1] and
    # get mislabelled as the LOWER-risk group whenever that was not also the
    # true lower-risk group in the data.
    hi_is_2 <- isTRUE(r2$estimate[1] >= r1$estimate[1])
    row_hi <- if (hi_is_2) r2 else r1; row_lo <- if (hi_is_2) r1 else r2
    group_hi <- if (hi_is_2) levB else levA; group_lo <- if (hi_is_2) levA else levB
    rd_est <- row_hi$estimate[1] - row_lo$estimate[1]
    rd_lo <- NA_real_; rd_hi <- NA_real_
    if (ar$has_ci && !is.null(row_d) && nrow(row_d)) {
      # row_d$estimate = risk(B) - risk(A) (ate()'s own convention).
      if (hi_is_2) { rd_lo <- row_d$lower[1]; rd_hi <- row_d$upper[1] }
      else { rd_lo <- -row_d$upper[1]; rd_hi <- -row_d$lower[1] }  # CI(A-B) = -CI(B-A) reversed
    }
    events_res[[as.character(cd)]]$absrisk <- list(
      horizon = sprintf("t=%s", hz), has_ci = ar$has_ci,
      risk_hi = row_hi$estimate[1], ci_hi_lo = if (ar$has_ci) row_hi$lower[1] else NA_real_,
      ci_hi_hi = if (ar$has_ci) row_hi$upper[1] else NA_real_, group_hi = group_hi,
      risk_lo = row_lo$estimate[1], ci_lo_lo = if (ar$has_ci) row_lo$lower[1] else NA_real_,
      ci_lo_hi = if (ar$has_ci) row_lo$upper[1] else NA_real_, group_lo = group_lo,
      rd = rd_est, rd_lo = rd_lo, rd_hi = rd_hi)
    et_all <- suppressWarnings(combine_effect_tables(et_all, cr_risk_rows(mr, sprintf("adjusted_absrisk_event%d", cd), n_cc,
                                                                          weighted = weighted_run, has_ci = ar$has_ci, alpha = alpha),
                                                     cr_riskdiff_rows(dr, sprintf("adjusted_absrisk_event%d", cd), n_cc,
                                                                      weighted = weighted_run, has_ci = ar$has_ci, alpha = alpha)))
    events_res[[as.character(cd)]]$rare <- all(ci_all$tidy$estimate[ci_all$tidy$outcome == as.character(cd)] < 0.10, na.rm = TRUE)
    cross <- cif_crossing(ci_all$tidy, cd, levs[1], levs[2])
    zp <- events_res[[as.character(cd)]]$zph_global_p
    events_res[[as.character(cd)]]$crossing <- list(trigger = isTRUE(cross$crosses) && is.finite(zp) && zp < 0.001,
                                                     group_a = levs[1], group_b = levs[2], t_cross = cross$time, zph_p = zp)
  }
} else {
  msg("[6/10] no --treatment given; skipping the adjusted absolute-risk table")
  for (cd in cr$codes) { events_res[[as.character(cd)]]$absrisk <- NULL; events_res[[as.character(cd)]]$rare <- FALSE
                         events_res[[as.character(cd)]]$crossing <- NULL }
}

# --------------------------------------------------------------- TFP check ---
tfp_out <- NULL
if (allow_fg_multi && cr$k >= 2) {
  msg("[7/10] total-failure-probability check (--allow-fg-multi-cif, P1 sec 4.3)")
  tfp_out <- tfp_check(d_cc, time_var, cr_cc$status_fac, model_terms, cr$codes, tp, threshold = 1.01)
} else {
  msg("[7/10] --allow-fg-multi-cif not given (or only 1 event type); skipping the TFP check")
}

# --------------------------------------------------------- NHANES CR-03 ------
ucod_out <- NULL
if (!is.null(cycle_var)) {
  msg("[8/10] cause-of-death cycle-granularity check (cycle var = %s)", cycle_var)
  ucod_out <- ucod_granularity_check(d_cc, cycle_var, raw_cause_var)
  utils::write.csv(ucod_out$detail, file.path(outdir, "qc", paste0(prefix, "_ucod_granularity.csv")), row.names = FALSE)
} else {
  msg("[8/10] no --cycle-var given; skipping the cause-of-death cycle-granularity check")
}

# ------------------------------------------------------------ draft + QC -----
msg("[9/10] drafting Methods/Results and running QC (CR-01..CR-06)")
# apply_var_labels(): reader-facing display names (--labels/--labels-file);
# a no-op (falls back to the raw name) when neither was given. cr$labels
# already carries --event-labels (built into cr_status() above), so the
# event-type display name never needed this separate mechanism -- this
# fixes the exposure name and the covariate-adjustment list, the two that
# had NO label mechanism at all before this fix (this suite's own
# acceptance report FAIL-05).
covar_desc <- if (length(covariates)) paste(apply_var_labels(covariates, var_labels), collapse = ", ") else "no covariates (crude models)"
res <- list(exposure = exposure, exposure_label = apply_var_labels(exposure, var_labels), time_var = time_var,
           n_total = n_total, n_cc = n_cc, triage = triage, events = events_res,
           design_mode = if (weighted_run) "survey" else "plain",
           models_desc = covar_desc, engine = if (weighted_run) "finegray" else engine, alpha = alpha)
methods_txt <- methods_en(res)
results_txt <- results_en(res)
legend_txt <- legend_en(res)
# --scan-draft PATH: also feed a user-written prose fragment through CR-02's
# sdHR/csHR misreading scan (P1 sec 4.1's own requirement -- "the engine's
# own text PLUS any draft fragment supplied by the user"). Without this,
# CR-02 conditions 1-2 can only ever see this engine's own fixed-template
# text, which by construction never contains a banned phrase (this suite's
# own audit finding A-6).
scan_draft_txt <- if (!is.null(scan_draft_path)) paste(readLines(scan_draft_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n") else NULL
draft_text_for_scan <- c(methods_txt, results_txt, scan_draft_txt)

sdhr_reported <- any(vapply(events_res, function(e) !is.null(e$sdhr_row) && !is.na(e$sdhr_row$estimate), logical(1)))
absrisk_reported <- any(vapply(events_res, function(e) !is.null(e$absrisk), logical(1)))
first_crossing <- Filter(Negate(is.null), lapply(events_res, function(e) e$crossing))
qc_ctx <- list(km_sum_check = km_sum, draft_text = draft_text_for_scan, sdhr_reported = sdhr_reported,
              absolute_risk_reported = absrisk_reported, ucod_check = ucod_out,
              rcs_used = use_rcs, rcs_knot_check_ok = rcs_knot_check_ok,
              crossing = if (length(first_crossing)) first_crossing[[1]] else NULL,
              cox_zph_global_p = if (length(events_res)) events_res[[1]]$zph_global_p else NA_real_,
              triage = triage)
checks <- run_qc(qc_ctx)
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")

# ----------------------------------------------------------------- output ----
msg("[10/10] writing tables, figures, QC report, draft, provenance")

# analysis_id_disp: human-readable display strings for the machine
# analysis_id every effect_table.R row carries (e.g. "cause_specific_event1"
# -> "Cause-specific: PCM") -- used ONLY for the .md render copy of Table 3
# below (_shared/scripts/render_md.R:208 hard-wires Model = et$analysis_id
# with no label hook of its own, and _shared/ is read-only for this module,
# so this is the one thing this module CAN do: pass an already-human string
# in as the display copy's analysis_id, same precedent as assoc-workflow's
# run_assoc.R's own .analysis_id_disp/mp_disp). The .csv keeps the ORIGINAL
# machine analysis_id (machine-parseable, matches every other skill in the
# suite). Table 1 is built by cr_hazard_wide_table() below instead of
# render_effect_table_md(), so it never needs this map.
analysis_id_disp <- character(0)
for (cd in cr$codes) {
  lbl <- apply_var_labels(as.character(cd), event_labels %||% cr$labels)
  analysis_id_disp[sprintf("cause_specific_event%d", cd)] <- sprintf("Cause-specific: %s", lbl)
  analysis_id_disp[sprintf("finegray_event%d", cd)] <- sprintf("Fine-Gray: %s", lbl)
  analysis_id_disp[sprintf("adjusted_absrisk_event%d", cd)] <- sprintf("Adjusted absolute risk: %s", lbl)
}

hz_footnote <- sprintf(paste("csHR = cause-specific hazard ratio (other event types censored).",
                            "sdHR = Fine-Gray subdistribution hazard ratio (risk set retains participants",
                            "who experienced a competing event; direction only, does not directly quantify",
                            "magnitude -- see Methods). N=%d for every model (shared complete-case set).%s%s",
                            "Software: %s."), n_cc,
                       if (weighted_run) " Estimates are weighted for the complex survey design." else "",
                       if (use_rcs) " --rcs: cells show Overall/Non-linearity joint Wald P values, not a hazard ratio -- see Methods." else "",
                       software_statement(c("survival", "cmprsk", "tidycmprsk", "riskRegression", "survey"), alpha = alpha))
# et_all accumulates hazard-model rows (step 4) AND absolute-risk rows (step
# 6) into one table for internal bookkeeping; hazard_models.csv/.md and
# absolute_risk.csv/.md are separate deliverables (P1 sec 11), so both
# writes below filter by effect_type rather than writing et_all whole --
# verified as a real bug while building this module (the .md write already
# filtered; the .csv write did not, and silently mixed the two tables).
hazard_et <- et_all[et_all$effect_type %in% c("csHR", "sdHR"), ]
utils::write.csv(hazard_et, file.path(outdir, "tables", paste0(prefix, "_hazard_models.csv")), row.names = FALSE)
# Table 1: csHR and sdHR in ADJACENT COLUMNS per event type (never split
# across ROWS keyed by a machine analysis_id -- judge-rubric.md sec 2-1;
# this suite's own acceptance report FAIL-07). Full per-model diagnostic
# detail (n_events/design_df/test_name/notes) stays in the .csv above only.
hazard_wide <- cr_hazard_wide_table(cs_rows_all, sd_rows_all, cr$codes,
                                    event_labels = event_labels %||% cr$labels,
                                    term_labels = var_labels, style = "ama", digits = 2, alpha = alpha)
render_md_table(hazard_wide, title = "Table 1. Cause-specific and Fine-Gray subdistribution hazard ratios",
               footnote = hz_footnote, path = file.path(outdir, "tables", paste0(prefix, "_hazard_models.md")))

cif_tbl <- ci_all$tidy
utils::write.csv(cif_tbl, file.path(outdir, "tables", paste0(prefix, "_cif_timepoints.csv")), row.names = FALSE)
# Table 2: rows = event type x group, columns = time points, cells =
# "xx.x (xx.x-xx.x)" as a percentage -- never the raw tidycmprsk::tidy()
# dump (seven internal diagnostic columns: std.error/n.risk/n.event/
# n.censor/cum.event/cum.censor/time_max stay in the .csv above only;
# judge-rubric.md sec 2-1; this suite's own acceptance report FAIL-07).
cif_disp <- cif_display_table(cif_tbl, cr, tp, event_labels = event_labels %||% cr$labels, group_labels = var_labels)
cif_footnote <- if (isTRUE(ci_all$weighted)) {
  # No Gray's test, no CI under a complex survey design (P1 sec 6.4) --
  # ci_all$note already states this; never silently show a CI-less table
  # with no explanation.
  ci_all$note
} else {
  c(if (!is.null(ci_all$gray_tests)) paste("Gray's test:",
      paste(sprintf("event %s: statistic=%.3f, df=%d, %s", ci_all$gray_tests$event_code,
                   ci_all$gray_tests$statistic, ci_all$gray_tests$df,
                   vapply(ci_all$gray_tests$p_value, fmt_p, character(1))),
           collapse = "; ")) else NULL,
    sprintf("%s computed on the log(-log) scale.", cr_ci_label(alpha)))
}
render_md_table(cif_disp, title = "Table 2. Cumulative incidence (Aalen-Johansen)",
               footnote = cif_footnote, path = file.path(outdir, "tables", paste0(prefix, "_cif_timepoints.md")))
if (!is.null(ci_all$gray_tests)) utils::write.csv(ci_all$gray_tests, file.path(outdir, "tables", paste0(prefix, "_gray_tests.csv")), row.names = FALSE)

if (!is.null(treatment_var)) {
  ar_et <- et_all[et_all$effect_type %in% c("risk", "risk_diff"), ]
  utils::write.csv(ar_et, file.path(outdir, "tables", paste0(prefix, "_absolute_risk.csv")), row.names = FALSE)
  ar_disp <- ar_et
  ar_disp$term <- apply_var_labels(ar_disp$term, var_labels)
  ar_disp$analysis_id <- apply_var_labels(ar_disp$analysis_id, analysis_id_disp)
  render_effect_table_md(ar_disp, title = "Table 3. Adjusted standardised absolute risk",
                         style = "ama", digits = 3,
                         footnote = if (weighted_run) "Weighted analyses: crude (unadjusted) point estimates only, no design-based CI -- see Methods/Limitations." else
                           "riskRegression::CSC() + ate() (G-formula, influence-function-based CI).",
                         path = file.path(outdir, "tables", paste0(prefix, "_absolute_risk.md")))
}

utils::write.csv(km_cif_tbl, file.path(outdir, "qc", paste0(prefix, "_km_vs_cif.csv")), row.names = FALSE)
utils::write.csv(km_sum$table, file.path(outdir, "qc", paste0(prefix, "_km_sum_check.csv")), row.names = FALSE)
utils::write.csv(risk_tbl, file.path(outdir, "tables", paste0(prefix, "_cif_risk_table.csv")), row.names = FALSE)

# qc/<prefix>_cox_zph.csv (P1 MUST-15): per-term + GLOBAL cox.zph() result
# for every Fine-Gray model. Verified as a real gap while building this
# module: cox.zph() WAS being computed (cox_zph_fg(), used for CR-05's
# GLOBAL p) but the full per-term table was never written anywhere -- no run
# produced a qc/ file with a cox.zph table, and `zph_by_event` was a dead
# variable (assigned, never read again) even though the drafted Methods
# advertises the check ("...which additionally allows a proportional
# subdistribution hazards check (cox.zph())").
zph_tbl <- cox_zph_table(zph_by_event, event_labels = event_labels %||% cr$labels)
if (!is.null(zph_tbl)) {
  utils::write.csv(zph_tbl, file.path(outdir, "qc", paste0(prefix, "_cox_zph.csv")), row.names = FALSE)
}

if (!is.null(tfp_out)) {
  tfp_lines <- c("# Total failure probability check (P1-competing-risks.md sec 4.3)", "",
                sprintf("Fine-Gray models were fitted SEPARATELY for %d event types; their predicted cumulative",
                        length(cr$codes)),
                "incidence functions are not constrained to sum to at most 1 for any individual.", "",
                paste(utils::capture.output(print(tfp_out$by_time, row.names = FALSE)), collapse = "\n"), "",
                sprintf(paste("This is a recognised structural property of the Fine-Gray model (Austin, Steyerberg,",
                              "and Putter, Stat Med 2021, PMID 33969508), not a numerical artefact.",
                              "Estimates of absolute risk for participants whose total exceeds 1 should be",
                              "interpreted with caution; the cause-specific route (tables/%s_absolute_risk.md,",
                              "if --treatment was given) does not have this problem."), prefix))
  writeLines(enc2utf8(tfp_lines), file.path(outdir, "qc", paste0(prefix, "_total_failure_probability.md")), useBytes = TRUE)
}

# ---- figures/cif_curves: AJ curves (+ log-log CI ribbon) + risk table -------
# Drawn from ci_all$tidy_full -- the COMPLETE estimation grid (every observed
# event time), never just the `--timepoints` values -- so this is an actual
# curve (Austin 2016 Figure 1's own requirement, quoted in P1 sec 3.1), not a
# `--timepoints`-many-point staircase with a linearly-interpolated CI band.
# `cif_tbl` (the `--timepoints`-only table) is still what tables/*.csv and
# the risk-table tick positions use.
cif_curve_tbl <- ci_all$tidy_full
.ms_cif_support <- cr_curve_risk_support(cif_curve_tbl, d_cc, time_var, treatment_var)
if (risk_floor > 0) {
  .ms_show <- .ms_cif_support >= risk_floor
  cif_curve_tbl <- cif_curve_tbl[.ms_show, , drop = FALSE]
  .ms_cif_support <- .ms_cif_support[.ms_show]
}
utils::write.csv(data.frame(cif_curve_tbl, n_mark = .ms_cif_support),
  file.path(outdir, "tables", paste0(prefix, "_cif_plot_support.csv")), row.names = FALSE)
.ms_risk_cells <- risk_tbl$n_event_free
if (risk_floor > 0) .ms_risk_cells <- .ms_risk_cells[.ms_risk_cells >= risk_floor]
.ms_cif_marks <- c(.ms_cif_support, .ms_risk_cells)
ms_figure_record(paste0("figures/", prefix, "_cif_curves.png"), "cumulative_incidence",
  if (length(.ms_cif_marks)) min(.ms_cif_marks) else NA_integer_,
  paste0("tables/", prefix, "_cif_plot_support.csv:n_mark; unweighted risk sets; risk-floor=", risk_floor,
         "; risk table cells below the enabled floor are masked"))
cif_png <- file.path(outdir, "figures", paste0(prefix, "_cif_curves.png"))
draw_cif <- function() {
  layout(matrix(c(1, 2), nrow = 2), heights = c(3, 1.3))
  par(mar = c(2, 4.5, 3, 1))
  cols <- grDevices::hcl.colors(max(2, cr$k * (if (is.null(treatment_var)) 1 else 2)), palette = "Dark 3")
  plot(NA, xlim = range(c(0, tp)), ylim = c(0, min(1, max(cif_tbl$estimate, na.rm = TRUE) * 1.3 + 0.05)),
      xlab = "", ylab = "Cumulative incidence", main = if(ms_content_p1_active()) NULL else "Aalen-Johansen cumulative incidence")
  ci_i <- 0
  leg_txt <- character(0)
  for (cd in cr$codes) {
    sub <- cif_curve_tbl[cif_curve_tbl$outcome == as.character(cd), ]
    strata_levs <- if ("strata" %in% names(sub)) unique(as.character(sub$strata)) else "Overall"
    for (sl in strata_levs) {
      ci_i <- ci_i + 1
      s2 <- if ("strata" %in% names(sub)) sub[as.character(sub$strata) == sl, ] else sub
      s2 <- s2[order(s2$time), ]
      lines(c(0, s2$time), c(0, s2$estimate), type = "s", col = cols[ci_i], lwd = 2)
      if (all(c("conf.low", "conf.high") %in% names(s2)) && any(!is.na(s2$conf.low))) {
        if(ms_content_p1_active()) ms_content_ci_polygon(s2$time,s2$conf.low,s2$conf.high,
               col=grDevices::adjustcolor(cols[ci_i],alpha.f=.15),border=NA) else
          polygon(c(s2$time, rev(s2$time)), c(s2$conf.low, rev(s2$conf.high)),
               col = grDevices::adjustcolor(cols[ci_i], alpha.f = 0.15), border = NA)
      }
      leg_txt <- c(leg_txt, sprintf("%s (%s)", apply_var_labels(as.character(cd), event_labels %||% cr$labels),
                                    apply_var_labels(sl, var_labels)))
    }
  }
  legend("topleft", legend = leg_txt, col = cols[seq_along(leg_txt)], lwd = 2, bty = "n", cex = 0.8)
  if (!is.null(ci_all$gray_tests)) {
    gt_txt <- paste(sprintf("Gray's test, event %s: %s", ci_all$gray_tests$event_code,
                            vapply(ci_all$gray_tests$p_value, fmt_p, character(1))), collapse = "\n")
    if(!ms_content_p1_active()) mtext(gt_txt, side = 3, line = -1.2, adj = 0.98, cex = 0.7, col = "grey30")
  } else if (isTRUE(ci_all$weighted)) {
    if(!ms_content_p1_active()) mtext("Weighted point estimate; no design-based CI/Gray's test (see Methods)", side = 3, line = -1.2, adj = 0.98,
         cex = 0.65, col = "grey30")
  }
  par(mar = c(if(ms_content_p1_active()) 5.5 else 3, 4.5, 1, 1))
  grps <- unique(risk_tbl$group)
  plot(NA, xlim = range(c(0, tp)), ylim = c(0.5, length(grps) + 0.5), yaxt = "n", xlab = if(ms_content_p1_active()) "" else "Time",
      ylab = "", bty = "n")
  # cif_risk_table_plot_rows(): the SINGLE place deciding which y-row each
  # group's numbers are drawn on -- axis() labels and text() numbers now
  # read the SAME row index from the SAME source, which structurally
  # prevents the two from ever pointing at different groups again (the bug
  # this replaces: axis() used an ascending row index and text() used a
  # descending one, completely swapping two groups' risk-table rows).
  plot_rows <- cif_risk_table_plot_rows(risk_tbl, grps)
  axis(2, at = vapply(plot_rows, function(r) r$y, numeric(1)),
      labels = apply_var_labels(vapply(plot_rows, function(r) r$group, character(1)), var_labels),
      las = 1, cex.axis = 0.8)
  for (r in plot_rows) text(r$time, rep(r$y, length(r$time)), labels = if (risk_floor > 0) ifelse(r$n_event_free < risk_floor, paste0("<", risk_floor), r$n_event_free) else r$n_event_free, cex = 0.8)
  if(ms_content_p1_active()) mtext(ms_content_label(time_var),side=1,line=2.2,cex=.8)
  mtext("Number remaining event-free (unweighted)", side=1,line=if(ms_content_p1_active()) 4 else 2,cex=.8)
}
if(ms_content_p1_active()) {
  attr(draw_cif,"content_title") <- "";attr(draw_cif,"content_caption") <- ""
  attr(draw_cif,"content_variables") <- time_var
  attr(draw_cif,"content_caption_details") <- if(!is.null(ci_all$gray_tests))
    sprintf("Gray's test, event %s: %s",ci_all$gray_tests$event_code,vapply(ci_all$gray_tests$p_value,fmt_p,character(1)))
    else if(isTRUE(ci_all$weighted)) "Weighted point estimate; no design-based CI/Gray's test (see Methods)" else character()
  .ms_content_state$figure_role_inputs <- list(event_labels=as.list(event_labels %||% cr$labels),
    strata_labels=as.list(stats::setNames(apply_var_labels(unique(cif_curve_tbl$strata),var_labels),unique(cif_curve_tbl$strata))))
  attr(draw_cif,"content_reference") <- "Absolute cumulative incidence from time zero; the bands are the existing Aalen-Johansen confidence limits."
  ms_content_base_save(cif_png,sub("\\.png$",".pdf",cif_png),draw_cif,1600/150,1100/150,150)
} else {
  grDevices::png(cif_png,width=1600,height=1100,res=150)
  tryCatch(draw_cif(),error=function(e) message("MS_NOTE: cif_curves.png plotting failed: ",conditionMessage(e)))
  grDevices::dev.off()
}

# ---- figures/km_vs_cif (only when triage tier is warning/high, sec 4.2) ----
if (!identical(triage$tier, "info")) {
  km_png <- file.path(outdir, "figures", paste0(prefix, "_km_vs_cif.png"))
  draw_km_cif <- function() {
    sub <- km_cif_full[km_cif_full$event_code == event_of_interest, ]
    sub <- sub[order(sub$time), ]
    .ms_km_support <- cr_curve_risk_support(sub, d_cc, time_var)
    if (risk_floor > 0) {
      .ms_show <- .ms_km_support >= risk_floor
      sub <- sub[.ms_show, , drop = FALSE]; .ms_km_support <- .ms_km_support[.ms_show]
    }
    ms_figure_record(paste0("figures/", prefix, "_km_vs_cif.png"), "cumulative_incidence",
      if (length(.ms_km_support)) min(.ms_km_support) else NA_integer_,
      paste0("Actual unweighted pre-event risk sets; risk-floor=", risk_floor))
    par(mar = c(7, 4.5, 3, 1))
    plot(NA, xlim = range(c(0, tp)), ylim = c(0, max(c(sub$one_minus_km, sub$cif), na.rm = TRUE) * 1.15 + 0.02),
        xlab = "", ylab = "Cumulative incidence", main = if(ms_content_p1_active()) NULL else "1-KM vs Aalen-Johansen CIF (descriptive)")
    mtext(if(ms_content_p1_active()) ms_content_label(time_var) else "Time", side=1,line=2.2)
    lines(c(0, sub$time), c(0, sub$one_minus_km), type = "s", col = "firebrick", lwd = 2)
    lines(c(0, sub$time), c(0, sub$cif), type = "s", col = "steelblue", lwd = 2)
    legend("topleft", legend = c("1 - Kaplan-Meier (over-estimates)", "Aalen-Johansen CIF (correct)"),
          col = c("firebrick", "steelblue"), lwd = 2, bty = "n")
    # line=4.2+ (below the "Time" axis label at line=2.2) so the caption
    # never overprints the axis title -- verified as a real bug while
    # building this module: both used to sit on/near the same line.
    if(!ms_content_p1_active()) mtext(paste("Kaplan-Meier curves are shown for descriptive purposes only; in the presence of",
               "competing risks the complement of the Kaplan-Meier estimate over-estimates cumulative",
               "incidence (see the CIF figure).", sep = "\n"), side = 1, line = 4.6, cex = 0.65, col = "grey30")
  }
  if(ms_content_p1_active()) {
    attr(draw_km_cif,"content_title") <- "";attr(draw_km_cif,"content_caption") <- ""
    attr(draw_km_cif,"content_variables") <- time_var
    attr(draw_km_cif,"content_reference") <- "Absolute cumulative incidence from time zero. Kaplan-Meier complements are descriptive diagnostics and overestimate risk in the presence of competing events. No confidence intervals were computed for this diagnostic."
    ms_content_base_save(km_png,sub("\\.png$",".pdf",km_png),draw_km_cif,1400/150,1200/150,150)
  } else {
    grDevices::png(km_png,width=1400,height=1200,res=150)
    tryCatch(draw_km_cif(),error=function(e) message("MS_NOTE: km_vs_cif.png plotting failed: ",conditionMessage(e)))
    grDevices::dev.off()
  }
}

qc_lines <- render_qc_md(checks, force = force)
writeLines(enc2utf8(qc_lines), file.path(outdir, "qc", paste0(prefix, "_warnings.md")), useBytes = TRUE)
utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")],
                 file.path(outdir, "qc", paste0(prefix, "_warnings.csv")), row.names = FALSE)

draft <- c(sprintf("# Competing-risks draft -- %s", prefix), "",
          "Numbers below are generated from the fitted models. Edit the wording freely, but",
          "re-run rather than retype if any estimate changes.", "")
if (blocked) {
  draft <- c(draft, "## DRAFT WITHHELD", "",
            "One or more blocking QC rule(s) triggered (see qc/*_warnings.md) and --force was not given.",
            "Methods/Results are NOT included below. Address the finding(s), or re-run with --force.")
} else {
  draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt,
            "", "## Figure legend", "", legend_txt)
}
writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
.yaml_list <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .yaml_sq, character(1)), collapse = ", "))
spec_used <- c(
  "# Replayable spec for this module's OWN --spec reader (read_cr_spec()), not _shared/scripts/spec.R.",
  sprintf("data: %s", .yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  sprintf("outcome: {time: %s, status: %s, event_of_interest: %d}", .yaml_sq(time_var), .yaml_sq(status_var), event_of_interest),
  sprintf("competing_risks: {objective: %s, timepoints: %s, engine: %s, allow_fg_multi_cif: %s}",
         .yaml_sq(opt[["objective"]]), .yaml_list(tp), .yaml_sq(engine), if (allow_fg_multi) "true" else "false"),
  sprintf("exposure: {var: %s%s}", .yaml_sq(exposure), if (!is.null(treatment_var)) sprintf(", treatment: %s", .yaml_sq(treatment_var)) else ""),
  sprintf("models: {covariates: %s}", .yaml_list(covariates)),
  if (weighted_run) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}",
                            .yaml_sq(weights), .yaml_sq(svy_strata), .yaml_sq(svy_psu), if (svy_nest) "true" else "false") else "survey: {}",
  sprintf("output: {outdir: %s, prefix: %s, seed: %d}", .yaml_sq(outdir), .yaml_sq(prefix), as.integer(seed)),
  "",
  sprintf("# force_override_used: %s  (audit trail only)", force))
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))

results_json <- list(n_total = n_total, n_cc = n_cc, event_codes = cr$codes, objective = opt[["objective"]],
                     triage_pct_compete = triage$pct_compete, triage_tier = triage$tier,
                     weighted = weighted_run, engine = engine, qc_triggered = n_trig, qc_blocking_triggered = n_block,
                     draft_blocked = blocked, force_override = force)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_draft.md first, and qc/%s_warnings.md for the guardrail findings.", prefix, prefix)

ms_content_finish()
