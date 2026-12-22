#!/usr/bin/env Rscript
# run_assoc.R -- one-command observational association workflow: Model 1/2/3
# progression (continuous + quartile), P for trend, subgroup forest with a
# design-based P for interaction, a sensitivity-analysis menu, an E-value,
# a QC guardrail report (AW-01..AW-17), and Methods/Results drafts.
#
# Usage (direct CLI):
#   Rscript run_assoc.R --data d.csv --exposure bmi --outcome mortstat \
#     --model cox --time permth_exm --model2 age,sex,race \
#     --model3 age,sex,race,smoke,alcohol --subgroups agegrp,sex \
#     --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
#     --sensitivity trim_1_99,evalue --outcome-rare false --outdir out/
#
# Usage (spec.yaml):
#   Rscript run_assoc.R --spec spec.yaml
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
  source(file.path(shared, "spec.R"))
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "model_diagnostics.R"))
  source(file.path(here, "assoc_core.R"))
  source(file.path(here, "assoc_qc.R"))
  source(file.path(here, "assoc_report.R"))
  source(file.path(here, "assoc_grouped.R"))
  library(survival)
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

# Shared key/value and per-variable level-label parsers.
source(file.path(here, "..", "..", "_shared", "scripts", "level_labels.R"))

# Module-local spec bridge for the eight P3 extension keys. _shared/scripts/
# spec.R validates against a strict unknown-key whitelist and is READ-ONLY for
# this module (teaching it these keys is on the open-issues list in SKILL.md),
# so an extension spec is split here: the eight extension keys are lifted out
# into their CLI-equivalent options and the remainder is handed to read_spec()
# unchanged. A spec with NONE of the eight keys is passed through by path,
# untouched, so every legacy --spec run behaves exactly as it did before.
ASSOC_EXT_SPEC_KEYS <- c(imputation_var = "imputation-var", offset = "offset", rate_unit = "rate-unit",
                         offset_unit_label = "offset-unit-label", count_family = "count-family",
                         cluster = "cluster", cluster_method = "cluster-method",
                         glmm_engine = "glmm-engine", gee_se = "gee-se",
                         # WP-N10: delayed entry and NI / equivalence framing
                         entry_time = "entry-time", time_unit = "time-unit",
                         time_scale_label = "time-scale-label", ni_margin = "ni-margin",
                         ni_direction = "ni-direction", equivalence_margin = "equivalence-margin",
                         margin_rationale = "margin-rationale",
                         # WP-S1.1: --subgroup-cuts 'age=65'
                         subgroup_cuts = "subgroup-cuts",
                         # WP-M3: grouped exposure routes
                         headline_level = "headline-level", level_labels = "level-labels",
                         exposure_type = "exposure-type", exposure_ref = "exposure-ref",
                         exposure_order = "exposure-order", exposure_cuts = "exposure-cuts",
                         exposure_cuts_closed = "exposure-cuts-closed",
                         exposure_missing_level = "exposure-missing-level")

assoc_spec_extension_bridge <- function(path) {
  none <- list(path = path, ext = list())
  if (!file.exists(path) || !requireNamespace("yaml", quietly = TRUE)) return(none)
  raw <- tryCatch(yaml::yaml.load_file(path), error = function(e) NULL)
  if (!is.list(raw) || !length(names(raw))) return(none)
  hit <- intersect(names(ASSOC_EXT_SPEC_KEYS), names(raw))
  if (!length(hit)) return(none)
  ext <- list()
  for (k in hit) {
    v <- raw[[k]]
    if (is.null(v) || (length(v) == 1 && is.na(v))) next
    ext[[unname(ASSOC_EXT_SPEC_KEYS[[k]])]] <- as.character(v)[1]
  }
  keep <- raw[setdiff(names(raw), names(ASSOC_EXT_SPEC_KEYS))]
  tmp <- tempfile(fileext = ".yaml")
  writeLines(yaml::as.yaml(keep), tmp)
  list(path = tmp, ext = ext)
}

USAGE <- "
Observational association workflow (medstat / assoc-workflow skill)

Required (or supply --spec instead)
  --data PATH             CSV (or .rds) with one row per participant
  --exposure NAME         continuous exposure
  --outcome NAME          outcome column (0/1 for logistic and cox, numeric for linear/poisson)
  --model MODEL           cox | logistic | linear | poisson

Cox only
  --time NAME             follow-up time column
  --entry-time NAME       (opt-in) delayed entry / left truncation: the column holding the time at
                          which each participant ENTERED observation, on the same scale and unit as
                          --time (age as the time scale is the usual case). Every Cox fit becomes
                          Surv(entry, time, event). Needs entry >= 0 and entry < time on every row
                          (MS_INVALID_TIME otherwise). Cannot be combined with --with-rcs.
  --time-scale-label T    reader-facing name of the time scale ('age', 'calendar time'); Methods only
  --time-unit U           unit of the time columns ('years'); Methods only. Both need --entry-time.

Models (comma-separated covariate lists; default '' = unadjusted)
  --model1 a,b,c          usually empty (crude)
  --model2 a,b,c          must be a SUBSET of --model3 (hard error otherwise)
  --model3 a,b,c          fully adjusted; drives the subgroup forest and RCS hand-off
  --model2-rationale TEXT --model3-rationale TEXT   one-line justification per tier (AW-06)

Exposure handling
  --quantiles K           number of quantile groups (default 4)
  --qrule RULE            svyquantile() qrule under a survey design (default 'math')
  --trend-score median|mean|rank   group score used for P for trend (default median)
  --exposure-type continuous|binary|categorical   (default continuous = everything above, unchanged)
                          binary: a numeric 0/1 exposure (officially supported); the Model 1/2/3 rows
                          are the exposed-vs-unexposed contrast and the quantile table is suppressed
                          with a one-line note. categorical: a factor exposure -- one row per
                          non-reference level in Model 1/2/3, a joint Wald (survey) / likelihood-ratio
                          P for all level contrasts, no quantile table. A level the user names as a
                          missing category (e.g. 'Not recorded') is a legitimate level: it encodes
                          informative missingness and is NOT imputation.
  --headline-level LEVEL  headline contrast level versus reference; never substitutes another level
  --level-labels VALUE    reader text, e.g. sex:m=Male,f=Female;stage:1=I,2=II
  --exposure-ref LEVEL    categorical: the reference level (default: first level in the --exposure-order,
                          else the factor / sort order; the Methods say which)
  --exposure-order a,b,c  categorical: the pre-specified order of levels; adds a per-step trend term (the
                          position in this list is the score; levels left out enter that model as
                          separate indicators so the rows stay identical)
  --exposure-missing-level LEVEL   categorical: declare LEVEL as a missing-data category (Methods and
                          Results then say it encodes informative missingness; AW-50 otherwise nudges)
  --exposure-cuts a,b     a CONTINUOUS exposure cut at pre-specified points (Methods say 'pre-specified
                          cut points', never quantiles): per-group rows against the lowest group plus a
                          per-grade trend term. Intervals are left-closed [a, b) unless
                          --exposure-cuts-closed right. Mutually exclusive with --quantiles.
  --exposure-cuts-closed left|right   which side of each cut point is closed (default left)
  (categorical / --exposure-cuts runs refuse --sensitivity, --period-interaction, margins,
   --offset/--cluster, --lang cn|both with MS_NOT_IMPLEMENTED; a binary exposure keeps all of them.
   --subgroups IS allowed on these routes, for one declared contrast: it needs --headline-level L and
   --exposure-ref R (on --exposure-cuts R must be the lowest group); see Subgroups / interaction.)

Complex survey design (all three or none)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false       PSU nested in strata (default true when survey given)

Subgroups / interaction
  --subgroups a,b,c       pre-specified subgroup variables, in display order. Every column is
                          checked up front: a continuous column (more than 6 distinct numeric values,
                          e.g. age, bmi) is refused with MS_INVALID_PARAMETER before any model is
                          fitted -- pass a categorical column, or use --subgroup-cuts.
  --subgroup-cuts 'age=65'   split a numeric subgroup variable at a cut into the groups `<65` and
                          `>=65` (levels labelled exactly `<c` / `>=c`; one cut per variable;
                          separate several variables with ';', e.g. 'age=65;bmi=25'). The variable
                          must also be listed in --subgroups; the new column is named <var>_group
                          and the original continuous column is untouched (it can stay in --model3).
  --min-subgroup-n N      flag any subgroup level below this unweighted N (default 100)
  (categorical / --exposure-cuts routes: the forest shows ONE fixed contrast, --headline-level L versus
                          --exposure-ref R, refitted in every subgroup level from Model 3 with the exposure
                          as a factor (a survey stratum is a domain of the full design). P for interaction is
                          the joint test of all exposure-level x subgroup terms; the table also carries
                          p_interaction_contrast, a test of the L-vs-R terms only. A stratum where L or R has no
                          events or too few rows keeps its row with no estimate and a flag; the run succeeds.
                          Benjamini-Hochberg correction across the subgroups is applied automatically on these
                          routes, raw and adjusted P side by side.)
  --period-interaction    also test exposure x cycle interaction (needs --cycle-var)
  --cycle-var NAME        NHANES-cycle column for --period-interaction
  --cycle-rationale TEXT  why these cycles were combined/used (AW-03)

Confounding-structure declarations (QC only, not modelled automatically)
  --mediators a,b         flags overlap with --model3 (AW-07, Table 2 fallacy)
  --collider a,b          flags overlap with any model's covariates (AW-08)
  --design cross-sectional|cohort|case-control   default cross-sectional (AW-05 causal-language scan)

Sensitivity menu (comma list; automated: trim_1_99, unweighted, evalue, cc_vs_mi;
                  everything else in the 11-item menu produces a Methods placeholder)
  --sensitivity trim_1_99,unweighted,evalue,cc_vs_mi,fdr,...
  --outcome-rare true|false   required when --sensitivity has evalue and --model is logistic or cox
  --trim-lo / --trim-hi   trim_1_99 bounds as quantile probabilities (default 0.01/0.99)

Rate outcomes (opt-in; requires --model poisson) -- P3 extension
  --offset NAME           RAW positive exposure-time column (person-days, device-days, ...).
                          The engine adds offset(log(NAME)) exactly once; NEVER pass an
                          already log-transformed denominator.
  --rate-unit N           multiplier for DISPLAYED crude rates only (default 1000). It does
                          not change any IRR or any model fit.
  --offset-unit-label T   reader-facing denominator noun (default 'person-time units'),
                          e.g. 'device-days', 'ventilator-days', 'person-years'
  --count-family F        auto | poisson | quasipoisson | negative-binomial (default auto
                          when --offset is given). auto: Poisson while Pearson dispersion
                          <= 1.50; above that, negative binomial if it converges with finite
                          positive theta and cuts AIC by >= 2, otherwise quasi-Poisson.
                          Those two numbers are reproducible engineering heuristics, not
                          consensus statistical cutoffs.

Clustered binary outcomes (opt-in; requires --model logistic) -- P3 extension
  --cluster NAME          cluster ID column (hospital, ward, school, ...); nominal, never
                          treated as a numeric trend
  --cluster-method M      glmm | gee -- REQUIRED with --cluster, forbidden without it.
                          glmm = random-intercept logistic (cluster-specific/conditional OR,
                          plus latent ICC and median odds ratio); gee = exchangeable logistic
                          GEE (population-averaged/marginal OR, robust sandwich SE).
                          The estimand is a scientific choice: the engine never picks the
                          route with the smaller P value.
  --glmm-engine E         lme4 (default) | GLMMadaptive. A requested-but-unavailable engine
                          is a hard error, never a silent substitution.
  --gee-se T              san.se (default) | jack | j1s | fij -- geepack covariance choices.
                          None of them is Mancl-DeRouen, Fay-Graubard or Kauermann-Carroll.

Non-inferiority / equivalence framing of the Model 3 exposure contrast (opt-in; no new estimator)
  --ni-margin M           non-inferiority margin on the effect scale of --model: a ratio for
                          cox/logistic/poisson (> 1 with higher-is-worse, between 0 and 1 with
                          lower-is-worse), a difference for linear (> 0 / < 0 respectively)
  --ni-direction D        higher-is-worse | lower-is-worse -- REQUIRED with --ni-margin
  --equivalence-margin M  equivalence (TOST) bounds: 1/M and M for a ratio (M > 1), -M and +M for a
                          difference (M > 0). Not combinable with --ni-margin.
  --margin-rationale T    one-line justification of the margin (AW-48 withholds the draft without it)
                          The decision uses the two-sided (1 - 2 x alpha) CI (90% at alpha 0.05).
                          Writes tables/<prefix>_ni.{csv,md}; the Model 1-3 tables are untouched.

RCS hand-off
  --with-rcs              write the equivalent rcs-analysis command (never executes it)

QC override
  --force                 produce the draft even if a high-severity QC rule blocked it
                          (recorded in provenance/)

Input via spec.yaml instead of the flags above
  --spec PATH             _shared/scripts/spec.R reads and translates it; any flag also
                          given on the command line overrides the spec's value

Reader-facing labels (optional; raw column names are used unchanged when absent)
  --labels 'a=Label a;b=Label b'   display names for exposure/outcome/covariate/subgroup
                          columns, substituted into Methods/Results/figure text and the
                          Model 1-3/quantile/sensitivity table columns (raw names stay in
                          the .csv/.json for machine reuse). Unmapped columns keep their
                          raw name -- this never blocks a run.
  --labels-file PATH      alternative to --labels: a CSV with columns 'variable,label'

Output
  --outdir PATH           output directory (default ./assoc_output)
  --prefix TEXT           filename prefix (default 'assoc')
  --lang en|cn|both       language of the drafted Methods/Results (default en)
  --alpha A               significance level (default 0.05)
  --seed N                random seed (default 20250813)
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force","period-interaction","with-rcs")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  if (!is.null(opt[["help"]])) return(opt)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cluster VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cluster-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --collider VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --count-family VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cycle-var VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --entry-time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --equivalence-margin VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-cuts VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-cuts-closed VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-missing-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-ref VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --gee-se VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --glmm-engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --margin-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mediators VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --min-subgroup-n VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model2-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model3 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model3-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --ni-direction VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ni-margin VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --offset VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --offset-unit-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-rare true|false  Explicit value; a bare switch means true.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --period-interaction true|false  Explicit value; a bare switch means true.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --qrule VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --quantiles VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rate-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sensitivity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroup-cuts VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --subgroups VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-scale-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-unit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trend-score VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trim-hi VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trim-lo VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --with-rcs true|false  Explicit value; a bare switch means true.\n")
USAGE <- paste0(USAGE, "\n  --imputation-var COLUMN  Pool completed datasets with Rubin/Barnard-Rubin rules; see MI-EXISTING.md for supported options.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON_OR_FILE  Original label, unit and scale metadata for shared content checks.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  bridged <- assoc_spec_extension_bridge(opt_cli[["spec"]])
  spec <- read_spec(bridged$path)
  spec_args <- spec_to_args(spec, "assoc")
  opt_spec <- parse_args(spec_args)
  # precedence: an explicit CLI flag beats the spec's extension keys, which in
  # turn beat the shared spec.R translation (they cannot collide today, but the
  # order is declared rather than accidental).
  opt <- utils::modifyList(utils::modifyList(opt_spec, bridged$ext), opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

need <- c("data", "exposure", "outcome", "model")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}
if (identical(opt[["model"]], "cox") && is.null(opt[["time"]])) {
  stop("MS_INVALID_PARAMETER: --model cox requires --time.", call. = FALSE)
}

# Opt-in completed-imputation path; no change to the legacy no-flag route.
if (!is.null(opt[["imputation-var"]])) {
  mi_shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(mi_shared, "survey_design.R"))
  source(file.path(mi_shared, "effect_table.R"))
  source(file.path(mi_shared, "mi_existing.R"))
  source(file.path(mi_shared,"content_gate.R"))
  ms_content_init(opt,"assoc-workflow",opt[["outdir"]] %||% "mi_output",opt[["prefix"]] %||% "mi")
  ms_run_existing_mi(opt, "assoc-workflow", mi_shared)
  ms_content_finish()
  quit(status = 0)
}

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
bool_opt <- function(k, default) {
  if (is.null(opt[[k]])) return(default)
  tolower(opt[[k]]) %in% c("true", "1", "yes")
}

outdir <- opt[["outdir"]] %||% "assoc_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}
prefix <- opt[["prefix"]] %||% "assoc"
ms_run_start(outdir, prefix, module = "assoc-workflow")
source(file.path(here, "..", "..", "_shared", "scripts", "content_gate.R"))
.ms_content_opt <- opt
.ms_content_raw <- parse_args(commandArgs(trailingOnly=TRUE))
for (.key in c("labels", "labels-file", "var-meta")) if (!is.null(.ms_content_raw[[.key]])) .ms_content_opt[[.key]] <- .ms_content_raw[[.key]]
ms_content_init(.ms_content_opt, "assoc-workflow", outdir, prefix)

alpha  <- num_opt("alpha", 0.05)
seed   <- num_opt("seed", 20250813)
set.seed(seed)
lang <- opt[["lang"]] %||% "en"

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
# BUG HISTORY (audit-findings.md M8): read.csv()'s default na.strings="NA"
# does NOT treat a blank field as missing -- R's own write.csv(na=""),
# pandas' to_csv() default, and most Excel/SAS/Stata exports all write
# missing values as an EMPTY field, not the literal text "NA". Without
# na.strings=c("NA",""), a blank-encoded missing value in a CHARACTER column
# becomes a fourth category (""), silently defeating the complete-case
# discipline this module's entire design exists to enforce: verified
# end-to-end on the same 360 missing `smoke` values encoded two ways --
# blank-encoded gave "n_complete_case = 3000, dropped = 0 (0.0%)" (the empty
# string entered Model 3 as a dummy variable), "NA"-encoded gave the correct
# "n_complete_case = 2640, dropped = 360 (12.0%)".
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

exposure <- opt[["exposure"]]; outcome_var <- opt[["outcome"]]; outcome_type <- opt[["model"]]
time_var <- opt[["time"]]

# ------------------------------------------------------------ labels (F-4) ----
# --labels/--labels-file: same CLI convention as baseline-table's
# run_table1.R (see that file's own comment for the rationale), reused here
# so a user who already knows it gets it unchanged. Reader-facing display
# names only -- raw column names are still what every .csv/.json carries and
# what --model1/--model2/--model3/--exposure/--outcome/--subgroups take on
# the command line; var_labels only changes what a human READS, never what
# the engine computes or what a machine re-parses.
if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
  stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.", call. = FALSE)
}
var_labels <- NULL
if (!is.null(opt[["labels"]])) {
  var_labels <- parse_kv_list(opt[["labels"]])
} else if (!is.null(opt[["labels-file"]])) {
  if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
  lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) {
    stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
  }
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}

model1 <- csv_list(opt[["model1"]])
model2 <- csv_list(opt[["model2"]])
model3 <- csv_list(opt[["model3"]])
check_model_nesting(model2, model3)

subgroups <- csv_list(opt[["subgroups"]])
mediators <- csv_list(opt[["mediators"]])
collider  <- csv_list(opt[["collider"]])
sens_tok  <- csv_list(opt[["sensitivity"]])
design_type <- opt[["design"]] %||% "cross-sectional"
min_sub_n <- as.integer(num_opt("min-subgroup-n", 100))
quantiles <- as.integer(num_opt("quantiles", 4))
qrule <- opt[["qrule"]] %||% "math"
trend_score_method <- opt[["trend-score"]] %||% "median"
trim_lo <- num_opt("trim-lo", 0.01); trim_hi <- num_opt("trim-hi", 0.99)
outcome_rare <- if (is.null(opt[["outcome-rare"]])) NA else bool_opt("outcome-rare", NA)
cycle_var <- opt[["cycle-var"]]
cycle_rationale <- opt[["cycle-rationale"]]
force <- .ms_cli_bool(opt[["force"]])

# ===== WP-S1.1: every --subgroups column is validated BEFORE any model is fitted ====
# A continuous column (age, bmi, a lab value) used to run through Model 1/2/3 and die
# in the forest plot ("found values equal or less than 0 in lower"). The shared
# classifier decides what a column IS; a numeric column the classifier calls
# continuous AND that has more than 6 distinct values is refused up front. A numeric
# code with 3 to 6 distinct values (region 1/2/3, a stage 1-4) is still read as a
# categorical stratifier exactly as before. --subgroup-cuts 'age=65' creates the
# `<65` / `>=65` groups so the common case needs no preprocessing. With neither a
# continuous column nor --subgroup-cuts, not one line below changes anything.
subgroups_requested <- subgroups
subgroup_cuts <- NULL     # named numeric vector variable -> cut, only with --subgroup-cuts
subgroup_cut_cols <- NULL # named character vector variable -> derived column name
if (!is.null(opt[["subgroup-cuts"]])) {
  .cuts_raw <- parse_kv_list(opt[["subgroup-cuts"]])
  if (is.null(.cuts_raw)) {
    stop("MS_INVALID_PARAMETER: --subgroup-cuts needs 'variable=cut' pairs, e.g. --subgroup-cuts 'age=65' (separate several variables with ';').", call. = FALSE)
  }
  if (anyDuplicated(names(.cuts_raw))) {
    stop(sprintf("MS_INVALID_PARAMETER: --subgroup-cuts takes exactly one cut per variable; got more than one for: %s.",
                 paste(unique(names(.cuts_raw)[duplicated(names(.cuts_raw))]), collapse = ", ")), call. = FALSE)
  }
  subgroup_cuts <- stats::setNames(suppressWarnings(as.numeric(.cuts_raw)), names(.cuts_raw))
  subgroup_cut_cols <- character(0)
  for (cv in names(subgroup_cuts)) {
    cut_v <- subgroup_cuts[[cv]]
    if (!is.finite(cut_v)) {
      stop(sprintf("MS_INVALID_PARAMETER: --subgroup-cuts value for '%s' must be a single finite number (got '%s').", cv, .cuts_raw[[cv]]), call. = FALSE)
    }
    if (!(cv %in% subgroups)) {
      stop(sprintf("MS_INVALID_PARAMETER: --subgroup-cuts names '%s', which is not in --subgroups; list it in --subgroups too (the cut only defines how that subgroup variable is split).", cv), call. = FALSE)
    }
    if (!(cv %in% names(dat))) stop(sprintf("MS_MISSING_COLUMNS: %s", cv), call. = FALSE)
    x_cv <- dat[[cv]]
    if (!is.numeric(x_cv)) {
      stop(sprintf("MS_INVALID_PARAMETER: --subgroup-cuts needs a numeric column; '%s' is not numeric.", cv), call. = FALSE)
    }
    new_cv <- paste0(cv, "_group")
    if (new_cv %in% names(dat)) {
      stop(sprintf("MS_INVALID_PARAMETER: --subgroup-cuts would create the column '%s', but the data already has one; drop --subgroup-cuts and pass that column in --subgroups, or rename it.", new_cv), call. = FALSE)
    }
    cut_lab <- format(cut_v, scientific = FALSE, digits = 15, trim = TRUE)
    lo_lab <- paste0("<", cut_lab); hi_lab <- paste0(">=", cut_lab)
    n_lo <- sum(x_cv < cut_v, na.rm = TRUE); n_hi <- sum(x_cv >= cut_v, na.rm = TRUE)
    if (n_lo == 0 || n_hi == 0) {
      stop(sprintf("MS_INVALID_PARAMETER: --subgroup-cuts '%s=%s' leaves one group empty (%d rows %s, %d rows %s); pick a cut inside the observed range of '%s'.",
                   cv, cut_lab, n_lo, lo_lab, n_hi, hi_lab, cv), call. = FALSE)
    }
    dat[[new_cv]] <- ifelse(is.na(x_cv), NA_character_, ifelse(x_cv < cut_v, lo_lab, hi_lab))
    subgroups[subgroups == cv] <- new_cv
    subgroup_cut_cols[[cv]] <- new_cv
    if (!(new_cv %in% names(var_labels))) {
      var_labels <- c(var_labels, stats::setNames(sprintf("%s (cut at %s)", if (cv %in% names(var_labels)) unname(var_labels[[cv]]) else cv, cut_lab), new_cv))
    }
    msg("      --subgroup-cuts: %s -> %s (%s: %d rows, %s: %d rows)", cv, new_cv, lo_lab, n_lo, hi_lab, n_hi)
  }
}
if (length(subgroups)) {
  .vt <- new.env(parent = globalenv())
  sys.source(file.path(shared, "var_typing.R"), envir = .vt)
  for (sv in subgroups) {
    if (!(sv %in% names(dat))) next   # a missing column keeps failing where it always did
    cl_sv <- tryCatch(.vt$classify_variable(dat[[sv]], sv), error = function(e) NULL)
    if (!is.null(cl_sv) && identical(cl_sv$type, "continuous") && cl_sv$n_unique > 6L) {
      cut_eg <- format(signif(stats::median(dat[[sv]], na.rm = TRUE), 3), scientific = FALSE, trim = TRUE)
      stop(sprintf("MS_INVALID_PARAMETER: --subgroups column '%s' is continuous; subgroup analyses need a categorical column (create it first, e.g. %s_group = ifelse(%s < %s, '<%s', '>=%s'), or pass a column with <= 6 levels). Alternatively let the engine split it: --subgroup-cuts '%s=%s'.",
                   sv, sv, sv, cut_eg, cut_eg, cut_eg, sv, cut_eg), call. = FALSE)
    }
  }
}

weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
svy_fields <- c(weights, svy_strata, svy_psu)
n_svy_given <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy_given > 0 && n_svy_given < 3) {
  stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given. A declared complex survey design must be complete (all three) or absent (all three) -- a silently-unweighted analysis with a stray --svy-strata is the failure mode this guards against.", call. = FALSE)
}
svy_nest <- if (n_svy_given == 3) bool_opt("nest", TRUE) else TRUE

# ================= P3 extension: opt-in rate / clustered-binary flags =======
# research/phase3/P3-assoc-extensions.md sec 4. Every one of the eight flags
# below is absent by default; with none of them present `xt` stays NULL and
# not one line of the legacy pipeline behaves differently.
.msinv <- function(fmt, ...) stop(sprintf(paste0("MS_INVALID_PARAMETER: ", fmt), ...), call. = FALSE)
.need_pkg <- function(pkg, route, remedy) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("MS_MISSING_PACKAGE: package '%s' is required for %s. %s", pkg, route, remedy),
         call. = FALSE)
  }
}
.one_of <- function(value, allowed, flag) {
  if (!is.null(value) && !(value %in% allowed)) {
    .msinv("--%s must be one of %s; got '%s'.", flag, paste(allowed, collapse = "|"), value)
  }
}

offset_var        <- opt[["offset"]]
rate_unit         <- num_opt("rate-unit", 1000)
offset_unit_label <- opt[["offset-unit-label"]] %||% "person-time units"
count_family      <- opt[["count-family"]]
cluster_var       <- opt[["cluster"]]
cluster_method    <- opt[["cluster-method"]]
glmm_engine       <- opt[["glmm-engine"]]
gee_se            <- opt[["gee-se"]]

.one_of(count_family, c("auto", "poisson", "quasipoisson", "negative-binomial"), "count-family")
.one_of(cluster_method, c("glmm", "gee"), "cluster-method")
.one_of(glmm_engine, c("lme4", "GLMMadaptive"), "glmm-engine")
.one_of(gee_se, c("san.se", "jack", "j1s", "fij"), "gee-se")

if (!is.null(offset_var) && !identical(outcome_type, "poisson")) {
  .msinv("--offset names a raw exposure-time denominator and is only meaningful for a count outcome; it requires --model poisson (got --model %s).", outcome_type)
}
if (!is.null(count_family) && is.null(offset_var)) {
  .msinv("--count-family selects among Poisson / quasi-Poisson / negative-binomial rate models and requires --offset. Without --offset the legacy ordinary Poisson route is used unchanged.")
}
if (!is.null(cluster_var) && !identical(outcome_type, "logistic")) {
  .msinv("--cluster is implemented for binary outcomes only in this version; it requires --model logistic (got --model %s).", outcome_type)
}
if (!is.null(cluster_var) && !is.null(offset_var)) {
  .msinv("--cluster and --offset cannot be combined in this version: a clustered rate model is a separate researched contract, not the intersection of these two routes.")
}
if (!is.null(cluster_var) && is.null(cluster_method)) {
  .msinv("--cluster requires --cluster-method glmm|gee. The estimand is a scientific choice (cluster-specific vs population-averaged) and is never inferred from the data.")
}
if (is.null(cluster_var) && !is.null(cluster_method)) {
  .msinv("--cluster-method was given without --cluster; there is no cluster variable to group by.")
}
if (!is.null(glmm_engine) && !identical(cluster_method, "glmm")) {
  .msinv("--glmm-engine is only valid with --cluster-method glmm.")
}
if (!is.null(gee_se) && !identical(cluster_method, "gee")) {
  .msinv("--gee-se is only valid with --cluster-method gee.")
}
if (!is.null(cluster_var) && n_svy_given == 3) {
  .msinv("a complex survey design cannot be combined with --cluster in this version: probability weights are not silently reinterpreted as GLMM prior weights or GEE frequency weights. Run the clustered model unweighted, or the survey model without --cluster.")
}
if (!is.null(offset_var) && n_svy_given == 3 &&
    !is.null(count_family) && !(count_family %in% c("auto", "quasipoisson"))) {
  .msinv("with a complex survey design the primary count family is design-based quasi-Poisson; --count-family %s is not a design-based route (MASS::glm.nb cannot take survey weights). Use --count-family auto or quasipoisson.", count_family)
}
if (!is.null(offset_var) && (!is.finite(rate_unit) || rate_unit <= 0)) {
  .msinv("--rate-unit must be a finite number greater than 0; got '%s'.", opt[["rate-unit"]])
}
for (cn in c(offset_var, cluster_var)) {
  if (!is.null(cn) && !(cn %in% names(dat))) stop(sprintf("MS_MISSING_COLUMNS: %s", cn), call. = FALSE)
}

# ===== WP-N10: delayed entry (--entry-time) and NI / equivalence framing =====
# Both are opt-in; with none of the new flags not one line below does anything.
entry_var         <- opt[["entry-time"]]
time_unit         <- opt[["time-unit"]]
time_scale_label  <- opt[["time-scale-label"]]
ni_margin_raw     <- opt[["ni-margin"]]
eq_margin_raw     <- opt[["equivalence-margin"]]
ni_direction      <- opt[["ni-direction"]]
margin_rationale  <- opt[["margin-rationale"]]
.one_of(ni_direction, c("higher-is-worse", "lower-is-worse"), "ni-direction")

if (!is.null(entry_var)) {
  if (!identical(outcome_type, "cox")) {
    .msinv("--entry-time (delayed entry / left truncation) is defined for --model cox only; got --model %s.", outcome_type)
  }
  if (.ms_cli_bool(opt[["with-rcs"]])) {
    stop("MS_NOT_IMPLEMENTED: --with-rcs cannot be combined with --entry-time: the rcs-analysis hand-off route has no delayed-entry option, so the command it writes would silently drop the entry time. Run without --with-rcs.", call. = FALSE)
  }
  for (cn in c(entry_var, time_var)) {
    if (!(cn %in% names(dat))) stop(sprintf("MS_MISSING_COLUMNS: %s", cn), call. = FALSE)
  }
  if (identical(entry_var, time_var)) {
    .msinv("--entry-time and --time name the same column ('%s'); the entry time must be a separate column.", entry_var)
  }
  .e <- dat[[entry_var]]; .tm <- dat[[time_var]]
  if (!is.numeric(.e) || !is.numeric(.tm)) {
    .msinv("--entry-time ('%s') and --time ('%s') must both be numeric columns on the same scale and unit.", entry_var, time_var)
  }
  .ok <- !is.na(.e) & !is.na(.tm)
  if (any(.e[.ok] < 0)) {
    stop(sprintf("MS_INVALID_TIME: %d row(s) have a negative entry time in '%s'; entry must be >= 0.",
                 sum(.e[.ok] < 0), entry_var), call. = FALSE)
  }
  if (any(.e[.ok] >= .tm[.ok])) {
    stop(sprintf("MS_INVALID_TIME: %d row(s) have entry >= time ('%s' >= '%s'); a participant must be observed for a positive time after entry (entry < time on every row).",
                 sum(.e[.ok] >= .tm[.ok]), entry_var, time_var), call. = FALSE)
  }
  time_var <- .ac_with_entry(time_var, entry_var)
} else if (!is.null(time_unit) || !is.null(time_scale_label)) {
  .msinv("--time-unit / --time-scale-label describe the time scale of a delayed-entry analysis and require --entry-time.")
}

ni_kind <- NULL
ni_margin_val <- NA_real_
if (!is.null(ni_margin_raw) && !is.null(eq_margin_raw)) {
  .msinv("--ni-margin and --equivalence-margin are two different questions (one-sided vs two-sided); pass one of them.")
}
if (!is.null(ni_margin_raw)) {
  ni_kind <- "noninferiority"
  ni_margin_val <- suppressWarnings(as.numeric(ni_margin_raw))
} else if (!is.null(eq_margin_raw)) {
  ni_kind <- "equivalence"
  ni_margin_val <- suppressWarnings(as.numeric(eq_margin_raw))
}
if (!is.null(ni_kind)) {
  .flag <- if (identical(ni_kind, "equivalence")) "equivalence-margin" else "ni-margin"
  if (!is.finite(ni_margin_val)) .msinv("--%s must be a finite number; got '%s'.", .flag, opt[[.flag]])
  if (identical(ni_kind, "noninferiority") && is.null(ni_direction)) {
    .msinv("--ni-margin requires --ni-direction higher-is-worse|lower-is-worse: the verdict depends on which side of the margin is harmful and the direction is never inferred.")
  }
  if (identical(ni_kind, "equivalence") && !is.null(ni_direction)) {
    .msinv("--ni-direction applies to --ni-margin only; equivalence bounds are symmetric around the null.")
  }
  if (!is.finite(alpha) || alpha <= 0 || 2 * alpha >= 1) {
    .msinv("non-inferiority / equivalence framing uses the two-sided (1 - 2 x alpha) interval and needs 0 < --alpha < 0.5; got %s.", format(alpha))
  }
  ni_check_margin(ni_kind, ni_margin_val, ni_direction, ratio = effect_label(outcome_type)$ratio)
} else {
  if (!is.null(ni_direction)) .msinv("--ni-direction was given without --ni-margin.")
  if (!is.null(margin_rationale)) .msinv("--margin-rationale was given without --ni-margin or --equivalence-margin.")
}

# ===== WP-M3: grouped exposure routes (--exposure-type / --exposure-cuts) =====
# NULL (and not one line below changes) unless one of those flags was given.
ag <- ag_validate_options(opt, opt_cli, dat, exposure, outcome_type, subgroups, sens_tok, ni_kind, lang,
                          offset_var, cluster_var)
ag_grouped <- !is.null(ag) && ag$route %in% c("categorical", "cuts")
headline_level <- opt[["headline-level"]]
headline_reference <- ag_validate_headline(headline_level, dat, exposure, ag)
level_labels <- parse_level_labels(opt[["level-labels"]])
ginfo <- NULL

xt <- NULL
xt_prep <- list(offset_removed = 0L, offset_removed_pct = 0,
                cluster_removed = 0L, cluster_removed_pct = 0)
if (!is.null(offset_var)) {
  xt <- list(mode = "rate", offset_var = offset_var, rate_unit = rate_unit,
             offset_unit_label = offset_unit_label,
             requested_family = count_family %||% "auto",
             family = "poisson")
} else if (!is.null(cluster_var)) {
  if (identical(cluster_method, "glmm")) {
    eng <- glmm_engine %||% "lme4"
    if (!identical(eng, "lme4")) {
      .need_pkg(eng, sprintf("--glmm-engine %s", eng),
                "Re-run with --glmm-engine lme4, the installed and documented alternative. The engine is provenance-relevant and is never silently substituted.")
      .msinv("--glmm-engine %s is installed but is not implemented by this engine version; the only supported GLMM route is --glmm-engine lme4. The engine is provenance-relevant and is never silently substituted.", eng)
    }
    .need_pkg("lme4", "--cluster-method glmm", "Install lme4, or use --cluster-method gee (geepack).")
  } else {
    .need_pkg("geepack", "--cluster-method gee", "Install geepack, or use --cluster-method glmm (lme4).")
  }
  xt <- list(mode = "cluster", cluster_var = cluster_var, cluster_method = cluster_method,
             glmm_engine = glmm_engine %||% "lme4", gee_se = gee_se %||% "san.se",
             estimand = cluster_estimand_label(cluster_method))
}

# Row-level validity, applied BEFORE prep_analysis() freezes the analysis set
# (P3 sec 5.1 MUST rule 3) so that offset/cluster exclusions are counted
# separately and so log(0) / log(negative) / a missing cluster can never reach
# a fitter. Invalid values are routed into the ordinary complete-case path by
# being set to NA, exactly like any other missing value.
if (!is.null(xt)) {
  .base_vars <- unique(c(exposure, outcome_var, time_var, model3))
  .base_vars <- .base_vars[!is.na(.base_vars) & nzchar(.base_vars)]
  .base_ok <- stats::complete.cases(dat[, .base_vars, drop = FALSE])
  .n_elig <- sum(.base_ok)
  if (identical(xt$mode, "rate")) {
    .ok_off <- rate_offset_ok(dat, offset_var)
    .n_rm <- sum(.base_ok & !.ok_off)
    xt_prep$offset_removed <- as.integer(.n_rm)
    xt_prep$offset_removed_pct <- if (.n_elig > 0) 100 * .n_rm / .n_elig else 0
    dat[[offset_var]][!.ok_off] <- NA_real_
    rate_outcome_validate(dat, outcome_var, .base_ok & .ok_off)
  } else {
    .bad_cl <- is.na(dat[[cluster_var]])
    if (is.character(dat[[cluster_var]])) .bad_cl <- .bad_cl | !nzchar(dat[[cluster_var]])
    .n_rm <- sum(.base_ok & .bad_cl)
    xt_prep$cluster_removed <- as.integer(.n_rm)
    xt_prep$cluster_removed_pct <- if (.n_elig > 0) 100 * .n_rm / .n_elig else 0
    dat[[cluster_var]][.bad_cl] <- NA
  }
}

msg("[1/9] preparing the Model 3 complete-case analysis set")
# Defense-in-depth alongside the na.strings=c("NA","") fix above (M8): a
# zero-length string level surviving into a covariate/exposure/outcome/
# subgroup column is, in every real dataset this engine has been run
# against, a missing-value encoding that na.strings did not (or could not,
# e.g. a .rds input) catch -- never a genuine intended category. Caught here
# as a hard error rather than silently becoming a dummy variable in Model 3.
.blank_level_cols <- character(0)
for (cn in unique(c(exposure, outcome_var, model1, model2, model3, subgroups))) {
  if (cn %in% names(dat) && is.character(dat[[cn]]) && any(!is.na(dat[[cn]]) & !nzchar(dat[[cn]]))) {
    .blank_level_cols <- c(.blank_level_cols, cn)
  }
}
if (length(.blank_level_cols)) {
  stop(sprintf(
    "MS_BLANK_STRING_LEVEL: column(s) %s contain an empty-string value (\"\"), which this engine treats as a missing-value encoding, not a real category (P0-assoc-workflow.md's complete-case discipline). Re-export the source file with missing values written as a genuinely empty/NA field your CSV reader recognises, or recode \"\" to NA before running.",
    paste(.blank_level_cols, collapse = ", ")), call. = FALSE)
}

prep <- prep_analysis(dat, complete_vars = unique(c(exposure, outcome_var, time_var, entry_var, model3,
                                                    if (!is.null(xt)) c(xt$offset_var, xt$cluster_var))),
                      weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
msg("      n_total = %d ; n_complete_case = %d ; dropped = %d (%.1f%%) ; survey design = %s",
    prep$n_total, prep$n_cc, prep$n_dropped, 100 * prep$n_dropped / prep$n_total, prep$mode == "survey")

eff <- effect_label(outcome_type)
if (!is.null(xt) && identical(xt$mode, "rate")) {
  # P3 sec 5.2 MUST rule 15: an exponentiated count coefficient fitted against a
  # log exposure-time offset is an INCIDENCE RATE RATIO, and every reader-facing
  # surface must say so. effect_label("poisson") returns the generic "rate
  # ratio"/"RR", which is the right word for a count model with no denominator
  # and the wrong one here.
  eff <- list(word = "incidence rate ratio", abbr = "IRR", null = "1.00", ratio = TRUE)
}

# Freeze-time validation the extension routes need (P3 sec 5.3 MUST rules 22/23).
if (!is.null(xt) && identical(xt$mode, "cluster")) {
  .y <- prep$data_cc[[outcome_var]]
  .uy <- unique(.y[!is.na(.y)])
  if (length(.uy) < 2) {
    # RULING (see assoc_qc.R's AW-32 comment): a single observed outcome class
    # is refused here rather than reported as a QC row, because no clustered
    # logistic fit -- and so no QC report built off one -- can exist in that
    # state. The AW-32 message is quoted verbatim so the code is greppable.
    .msinv("[AW-32] The clustered-binary outcome has only one observed class on analysis rows; logistic association estimates are not identifiable. Check the outcome coding and the complete-case exclusions before re-running.")
  }
  .K0 <- length(unique(as.character(prep$data_cc[[cluster_var]])))
  if (.K0 < 2) {
    .msinv("--cluster %s leaves %d nonempty cluster on the analysis rows; at least 2 are mathematically required for any clustered model.", cluster_var, .K0)
  }
}

rate_info <- NULL
if (!is.null(xt) && identical(xt$mode, "rate")) {
  if (identical(xt$requested_family, "auto") || identical(xt$requested_family, "negative-binomial")) {
    .need_pkg("MASS", "the negative-binomial candidate of --count-family",
              "Install MASS, or pin the family with --count-family poisson|quasipoisson.")
  }
  msg("      selecting the primary count family (requested: %s)", xt$requested_family)
  rate_info <- count_family_select(prep, exposure, outcome_var, model3, xt, alpha = alpha)
  xt$family <- rate_info$selected
  msg("      Pearson dispersion = %.4f ; primary family = %s", rate_info$phi, rate_info$selected)
}

if (ag_grouped) {
  msg("[2/9] exposure grouping (%s route)", ag$route)
  ginfo <- ag_build_groups(prep, exposure, ag, outcome_var, outcome_type)
  qinfo <- ginfo
  msg("      levels: %s (reference: %s)", paste(ginfo$levels, collapse = " | "), ginfo$ref)
} else if (!is.null(ag)) {
  msg("[2/9] binary exposure: quantile table suppressed")
  qinfo <- ag_binary_qinfo(prep, exposure, trend_score_method)
} else {
msg("[2/9] quantile grouping (k=%d, trend score = %s)", quantiles, trend_score_method)
qinfo <- quantile_grouping(prep, exposure, quantiles = quantiles, qrule = qrule, trend_score = trend_score_method)
msg("      cut-points: %s", paste(sprintf("%.4g", qinfo$cutpoints), collapse = ", "))
if (!is.null(qinfo$grouping_note) || isTRUE(qinfo$skipped)) {
  .q_note <- if (isTRUE(qinfo$skipped)) qinfo$skip_reason else qinfo$grouping_note
  utils::write.csv(data.frame(requested_groups = quantiles, effective_groups = qinfo$k,
    auxiliary_skipped = isTRUE(qinfo$skipped), note = .q_note),
    file.path(outdir, "qc", paste0(prefix, "_quantile_grouping.csv")), row.names = FALSE)
  msg("      %s", .q_note)
}
}
if (!is.null(rate_info)) {
  rate_info$crude <- crude_incidence_table(
    prep, exposure, outcome_var, qinfo, xt, alpha,
    model_spec_hash(exposure, outcome_var, model3, prep$n_cc, xt_hash_extra(xt)), var_labels)
}

msg("[3/9] fitting Model 1/2/3 (continuous + quantile group + trend score)")
if (ag_grouped) {
  mp <- ag_model_progression(prep, ginfo, exposure, outcome_var, outcome_type, time_var,
                             models = list(model1 = model1, model2 = model2, model3 = model3),
                             alpha = alpha, effect_type = eff$abbr, ratio = eff$ratio)
  mp$diagnostics <- if (outcome_type %in% c("logistic", "cox"))
    tryCatch(ag_fit_diagnostics(mp, prep, exposure, outcome_var, outcome_type), error = function(e) NULL) else NULL
  mp$model_diagnostics <- assoc_model_diagnostics(mp, prep, outcome_type, NULL)
} else {
mp <- model_progression(prep, exposure, outcome_var, outcome_type, time_var,
                        models = list(model1 = model1, model2 = model2, model3 = model3),
                        qinfo = qinfo, alpha = alpha, effect_type = eff$abbr, ratio = eff$ratio,
                        xt = xt)
}
msg("      N is identical across Model 1/2/3: %d", mp$n_cc)

# Cluster diagnostics are read off mp$fits$model3 -- the very object whose
# coefficients fill Table 1, the forest and the draft (P3 sec 5.1 MUST rule 7:
# no refitting solely for prose).
cluster_info <- NULL
xt_packages <- character(0)
if (!is.null(xt) && identical(xt$mode, "cluster")) {
  .f3 <- mp$fits$model3
  .st <- cluster_structure(prep$data_cc, xt$cluster_var, outcome_var, exposure)
  .sep <- cluster_separation_screen(.f3)
  .np <- max(0L, length(.ac_coef_vcov(.f3)$b) - 1L)
  .conv <- NULL; .het <- NULL; .gee <- NULL; .optchk <- NULL
  if (identical(xt$cluster_method, "glmm")) {
    .conv <- glmm_convergence(.f3)
    .het <- glmm_heterogeneity(.f3, alpha = alpha)
    .warned <- (is.finite(.conv$code) && .conv$code != 0) || .conv$n_messages > 0 || isTRUE(.conv$singular)
    if (.warned) {
      msg("      GLMM warned; running the alternative-optimizer comparison (AW-41)")
      .optchk <- glmm_optimizer_check(prep, outcome_var, c(exposure, model3), xt, exposure, .f3)
    }
    xt_packages <- "lme4"
    msg("      GLMM: K=%d clusters, random-intercept SD %.4f, latent ICC %.4f, MOR %.2f",
        .st$K, .het$sd, .het$icc, .het$mor)
  } else {
    .gee <- gee_convergence(.f3, xt$gee_se)
    xt_packages <- "geepack"
    msg("      GEE: K=%d clusters, exchangeable working alpha %.4f, robust SE '%s'",
        .st$K, .gee$alpha_working, xt$gee_se)
  }
  cluster_info <- list(structure = .st, conv = .conv, het = .het, gee = .gee,
                       separation = .sep, optimizer_check = .optchk, n_fixed_params = .np)
}
if (!is.null(rate_info) && any(rate_info$diagnostics$family == "negative-binomial")) {
  xt_packages <- "MASS"
}

sg <- NULL
if (length(subgroups)) {
  msg("[4/9] subgroup forest + P for interaction (%s)", paste(subgroups, collapse = ", "))
  sg <- if (ag_grouped) {
    # categorical / cut exposure: ONE declared contrast (--headline-level versus the reference), never chosen here
    ag_subgroup_forest_table(prep, ginfo, exposure, outcome_var, outcome_type, time_var, model3,
                             subgroups = subgroups, level = headline_level, reference = headline_reference,
                             level_label = apply_level_labels(headline_level, exposure, level_labels),
                             reference_label = apply_level_labels(headline_reference, exposure, level_labels),
                             min_subgroup_n = min_sub_n, alpha = alpha, effect_type = eff$abbr, ratio = eff$ratio)
  } else subgroup_forest_table(prep, exposure, outcome_var, outcome_type, time_var, model3,
                               subgroups = subgroups, min_subgroup_n = min_sub_n, alpha = alpha,
                               effect_type = eff$abbr, ratio = eff$ratio, xt = xt)
  # BUG HISTORY (audit-findings.md B2): --sensitivity ...,fdr used to do
  # NOTHING except switch off AW-02/AW-09 -- p_adjusted was never computed
  # anywhere. Benjamini-Hochberg correction across the K subgroup
  # interaction P values is applied HERE (before sensitivity_menu() and
  # run_qc() are called below, both of which need to see it) whenever "fdr"
  # is in the sensitivity token list, so the raw p_interaction column is
  # never overwritten -- p_adjusted sits alongside it in
  # tables/*_interaction_tests.csv, satisfying P0 sec 10 MUST rule 7's
  # "report both raw and corrected" requirement.
  # A grouped-exposure route refuses --sensitivity, so the "fdr" token can never be asked for there:
  # the same BH correction is applied automatically, raw P kept alongside.
  if (("fdr" %in% sens_tok || ag_grouped) && is.data.frame(sg$interaction_tests) && nrow(sg$interaction_tests)) {
    sg$interaction_tests$p_adjusted <- stats::p.adjust(sg$interaction_tests$p_interaction, method = "BH")
    sg$interaction_tests$p_adj_method <- "BH"
  } else if (is.data.frame(sg$interaction_tests)) {
    sg$interaction_tests$p_adjusted <- NA_real_
    sg$interaction_tests$p_adj_method <- NA_character_
  }
} else {
  msg("[4/9] no --subgroups given, skipping the forest figure")
}

period <- NULL
if (.ms_cli_bool(opt[["period-interaction"]]) && !is.null(cycle_var)) {
  msg("      period interaction: testing %s x cycle (%s)", exposure, cycle_var)
  period <- period_interaction_test(prep, exposure, outcome_var, outcome_type, time_var, model3, cycle_var, xt = xt)
}

primary_row <- mp$effect_table[mp$effect_table$term == exposure & is.na(mp$effect_table$level) &
                               mp$effect_table$analysis_id == "model3", ]
primary <- list(estimate = primary_row$estimate[1], ci_low = primary_row$ci_low[1],
                ci_high = primary_row$ci_high[1], p_value = primary_row$p_value[1],
                n_unweighted = primary_row$n_unweighted[1])
if (ag_grouped) primary$n_unweighted <- prep$n_cc   # no single exposure contrast on this route

# WP-N10: delayed-entry risk-set facts (AW-47) and the NI / equivalence
# reframing of the Model 3 contrast. Both stay NULL without their flags.
entry_info <- NULL
if (!is.null(entry_var)) {
  entry_info <- list(var = entry_var, time_unit = time_unit, scale_label = time_scale_label,
                     risk = entry_risk_check(prep$data_cc, entry_var, time_var, outcome_var))
  entry_info$n_at_risk <- entry_info$risk$n_at_risk
  entry_info$first_event_time <- entry_info$risk$first_event_time
  entry_info$threshold <- entry_info$risk$threshold
  msg("      delayed entry: Surv(%s, %s, %s); %s at risk at the first event time", entry_var, as.character(time_var), outcome_var,
      if (is.finite(entry_info$n_at_risk)) as.character(entry_info$n_at_risk) else "no events -- none")
}
ni_info <- NULL
if (!is.null(ni_kind)) {
  ni_info <- ni_framing(mp$fits$model3, exposure, ratio = eff$ratio, alpha = alpha, design_df = .design_df(prep),
                        kind = ni_kind, margin = ni_margin_val, direction = ni_direction)
  ni_info$rationale <- margin_rationale %||% ""
  ni_info$n_unweighted <- prep$n_cc
  ni_info$n_events <- n_events_of(mp$fits$model3, outcome_type)
  ni_info$weighted <- prep$mode == "survey"
  ni_info$design_df <- .design_df(prep)
  msg("      %s framing: %s", if (identical(ni_kind, "equivalence")) "equivalence" else "non-inferiority", ni_info$verdict)
}

msg("[5/9] sensitivity menu: %s", if (length(sens_tok)) paste(sens_tok, collapse = ", ") else "(none requested)")
# A grouped route accepts only "fdr", already applied to the subgroup interaction tests above; no menu runs.
sens_menu_tok <- if (ag_grouped) setdiff(sens_tok, "fdr") else sens_tok
sens <- if (length(sens_menu_tok)) sensitivity_menu(prep, exposure, outcome_var, outcome_type, time_var, model3,
                                               tokens = sens_menu_tok, primary = primary, effect_type = eff$abbr,
                                               ratio = eff$ratio, alpha = alpha, outcome_rare = outcome_rare,
                                               trim_lo = trim_lo, trim_hi = trim_hi,
                                               interaction_tests = if (!is.null(sg)) sg$interaction_tests else NULL,
                                               xt = xt) else
  data.frame(scenario = character(0), description = character(0), estimate = numeric(0), ci_low = numeric(0),
            ci_high = numeric(0), p_value = numeric(0), n_unweighted = integer(0), automated = logical(0),
            note = character(0), direction_consistent = logical(0), stringsAsFactors = FALSE)

# P3 sec 7.1: the count-family candidates ARE sensitivity analyses of the
# primary rate estimate (MUST rule 20), and a warned GLMM's alternative-
# optimizer comparison is one of the clustered route. Both are appended here,
# before QC reads the table, so AW-16's direction-consistency check sees them.
if (!is.null(rate_info)) {
  .dg <- rate_info$diagnostics
  # BUG HISTORY (acceptance gate 2026-08-23 blocker 3): the offset was
  # interpolated here as the RAW data-frame column name, so a reader-facing
  # Methods paragraph and three rows of *_sensitivity_summary.md printed
  # "log(followup_years)" while the Methods rate template ten lines above
  # correctly printed "log(Follow-up)" from the very same --labels map. P3
  # sec 5.1 MUST rule 5 (identifier/display separation) and exemplar R11
  # (0/8 cards print a database field name) both forbid it.
  .off_lbl_sens <- apply_var_labels(xt$offset_var, var_labels)
  .extra <- do.call(rbind, lapply(seq_len(nrow(.dg)), function(i) data.frame(
    scenario = sprintf("count_family: %s%s", count_family_short(.dg$family[i], rate_info$survey_mode),
                       if (identical(.dg$role[i], "primary")) " (PRIMARY)" else ""),
    description = sprintf("%s fit of the Model 3 rate model, on the same %d analysis rows and with the same log(%s) offset. %s",
                          count_family_long(.dg$family[i], rate_info$survey_mode), prep$n_cc,
                          .off_lbl_sens, .dg$selected_reason[i]),
    estimate = .dg$IRR[i], ci_low = .dg$ci_low[i], ci_high = .dg$ci_high[i],
    p_value = .dg$p_value[i], n_unweighted = as.integer(prep$n_cc), automated = TRUE,
    note = sprintf("role=%s; Pearson dispersion=%s; AIC=%s; theta=%s", .dg$role[i],
                   format(round(.dg$dispersion_phi[i], 4), trim = TRUE),
                   if (is.na(.dg$AIC[i])) "not applicable (quasi-likelihood)" else format(round(.dg$AIC[i], 2), trim = TRUE),
                   if (is.na(.dg$theta[i])) "not applicable" else format(round(.dg$theta[i], 4), trim = TRUE)),
    direction_consistent = NA, stringsAsFactors = FALSE)))
  .pd <- .sens_direction(primary$estimate, eff$ratio)
  .extra$direction_consistent <- ifelse(is.na(.extra$estimate), NA,
                                        .sens_direction(.extra$estimate, eff$ratio) == .pd)
  sens <- rbind(sens[, names(.extra), drop = FALSE], .extra)
}
if (!is.null(cluster_info) && !is.null(cluster_info$optimizer_check) &&
    isTRUE(cluster_info$optimizer_check$available)) {
  .oc <- cluster_info$optimizer_check
  .row <- data.frame(
    scenario = sprintf("glmm_optimizer: %s", .oc$optimizer),
    description = sprintf("The primary bobyqa fit warned, so the random-intercept model was refitted with the %s optimizer as a stability diagnostic; the exposure log-odds ratio moved by %.4f and the random-effect standard deviation by %.1f%%. This is a diagnostic, not a replacement fit.",
                          .oc$optimizer, .oc$beta_delta, .oc$sd_delta_pct),
    estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
    n_unweighted = as.integer(prep$n_cc), automated = TRUE,
    note = "diagnostic only -- the primary estimates remain those of the bobyqa fit",
    direction_consistent = NA, stringsAsFactors = FALSE)
  sens <- rbind(sens[, names(.row), drop = FALSE], .row)
}

res <- list(exposure = exposure, outcome_var = outcome_var, outcome_type = outcome_type, time_var = time_var,
           effect = eff, design_mode = prep$mode, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu,
           n_total = prep$n_total, n_cc = prep$n_cc, n_dropped = prep$n_dropped, needed_vars = prep$needed,
           models = list(model1 = model1, model2 = model2, model3 = model3),
           models_rationale = list(model2 = opt[["model2-rationale"]], model3 = opt[["model3-rationale"]]),
           mp = mp, qinfo = qinfo, subgroups = subgroups, sg = sg, min_subgroup_n = min_sub_n,
           period = period, cycle_var = cycle_var, sensitivity = sens, sensitivity_tokens = sens_tok,
           alpha = alpha, seed = seed, qrule = qrule, trend_score_method = trend_score_method,
           design = design_type, var_labels = var_labels, level_labels = level_labels,
           xt = xt, rate = rate_info, cluster = cluster_info, xt_packages = xt_packages,
           xt_prep = xt_prep, entry = entry_info, ni = ni_info,
           exposure_type = if (is.null(ag)) "continuous" else ag$route,
           grouped = ginfo)

msg("[6/9] drafting Methods/Results")
res_display <- res
if (ag_grouped) {
  for (.k in c("levels", "ref", "order", "outside", "missing_level"))
    res_display$grouped[[.k]] <- apply_level_labels(res_display$grouped[[.k]], exposure, level_labels)
  res_display$mp$effect_table$level <- apply_level_labels(res_display$mp$effect_table$level, exposure, level_labels)
  names(res_display$grouped$n_unweighted) <- apply_level_labels(names(res_display$grouped$n_unweighted), exposure, level_labels)
  names(res_display$grouped$events) <- apply_level_labels(names(res_display$grouped$events), exposure, level_labels)
}
methods_txt <- if (ag_grouped) ag_methods_en(res_display) else methods_en(res)
results_txt <- if (ag_grouped) ag_results_en(res_display) else results_en(res)
legend_txt  <- if (!is.null(sg)) (if (ag_grouped) ag_subgroup_legend_en(res_display) else legend_en(res)) else ""

msg("[7/9] QC guardrail report (AW-01..AW-17)")
qc_ctx <- list(exposure = exposure, qinfo = qinfo, subgroups = subgroups, mediators = mediators, collider = collider,
              sensitivity_tokens = sens_tok, model1 = model1, model2 = model2, model3 = model3,
              fdr_auto = ag_grouped && !is.null(sg),
              model2_rationale = opt[["model2-rationale"]], model3_rationale = opt[["model3-rationale"]],
              design = design_type, cycle_var = cycle_var, cycle_rationale = cycle_rationale,
              interaction_tests = if (!is.null(sg)) sg$interaction_tests else NULL,
              small_n_flags = if (!is.null(sg)) sg$small_n_flags else NULL,
              subgroup_missing = if (!is.null(sg)) sg$subgroup_missing else NULL,
              min_subgroup_n = min_sub_n,
              sensitivity_table = sens, draft_text = c(methods_txt, results_txt))
checks <- run_qc(qc_ctx)

# P3 sec 6: AW-18..AW-43 are appended only when the corresponding extension is
# active, and only then do the legacy rows gain the three extra schema columns
# -- a legacy qc/*_qc.csv keeps its exact original five columns.
ectx <- if (is.null(xt) && !is.null(mp$diagnostics))
  list(mode = "default", diagnostics = mp$diagnostics) else NULL
if (!is.null(xt) && identical(xt$mode, "rate")) {
  .dg <- rate_info$diagnostics
  .bp <- .dg$exposure_beta[.dg$family == "poisson"]
  .bn <- .dg$exposure_beta[.dg$family == "negative-binomial"]
  ectx <- list(mode = "rate",
               offset_removed = xt_prep$offset_removed, offset_removed_pct = xt_prep$offset_removed_pct,
               total_events = sum(prep$data_cc[[outcome_var]], na.rm = TRUE),
               crude = rate_info$crude, phi = rate_info$phi,
               selected_family = rate_info$selected, requested_family = xt$requested_family,
               nb = rate_info$nb,
               beta_poisson = if (length(.bp)) .bp[1] else NA_real_,
               beta_nb = if (length(.bn)) .bn[1] else NA_real_,
               zero_excess = rate_info$zero$excess)
} else if (!is.null(xt)) {
  ectx <- list(mode = "cluster", cluster_method = xt$cluster_method,
               structure = cluster_info$structure, het = cluster_info$het,
               glmm_conv = cluster_info$conv, gee_conv = cluster_info$gee,
               separation = cluster_info$separation,
               optimizer_check = cluster_info$optimizer_check,
               cluster_removed = xt_prep$cluster_removed,
               cluster_removed_pct = xt_prep$cluster_removed_pct,
               n_fixed_params = cluster_info$n_fixed_params)
}
checks_ext <- run_qc_ext(ectx)
# WP-N10: AW-47 (delayed entry) / AW-48 (margin rationale), appended with the other extension rows.
.n10 <- run_qc_n10(list(entry = entry_info, ni = ni_info))
if (!is.null(.n10)) checks_ext <- if (is.null(checks_ext)) .n10 else rbind(checks_ext, .n10)
# WP-M3: AW-49 / AW-50 (grouped exposure routes only).
.g49 <- if (ag_grouped) run_qc_grouped(list(ginfo = ginfo)) else NULL
if (!is.null(.g49)) checks_ext <- if (is.null(checks_ext)) .g49 else rbind(checks_ext, .g49)
# WP-I2: AW-51 (persisted model diagnostics) is appended only when it triggers,
# so a clean run's QC table is unchanged.
.i2 <- run_qc_modeldiag(list(records = mp$model_diagnostics))
if (!is.null(.i2)) checks_ext <- if (is.null(checks_ext)) .i2 else rbind(checks_ext, .i2)
if (!is.null(checks_ext) && nrow(checks_ext)) {
  checks$metric <- NA_real_; checks$threshold <- NA_real_; checks$suggested_action <- ""
  checks <- rbind(checks, checks_ext)
}
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered)
n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")

# ----------------------------------------------------------------- output ----
msg("[8/9] tables, figure, QC report")

# BUG HISTORY (acceptance report blocker): raw data-frame column names
# (model1/model2/model3 machine ids, and any covariate name with no
# --labels entry) used to appear verbatim in every reader-facing artefact
# with no way for a user to fix it. `_disp` copies below are DISPLAY-ONLY --
# every .csv/.json below still writes the original mp$effect_table/
# sg$effect_table/model1/model2/model3 unchanged, so nothing that re-parses
# this run's output as data is affected, only what a human reads.
.analysis_id_disp <- c(model1 = "Model 1", model2 = "Model 2", model3 = "Model 3")
mp_disp <- mp$effect_table
mp_disp$level <- apply_level_labels(mp_disp$level, exposure, level_labels)
mp_disp$term <- apply_var_labels(mp_disp$term, var_labels)
mp_disp$analysis_id <- ifelse(mp_disp$analysis_id %in% names(.analysis_id_disp),
                              unname(.analysis_id_disp[mp_disp$analysis_id]), mp_disp$analysis_id)

render_effect_table_md(mp_disp, title = "Table 1. Model 1-3 progression",
                       style = "ama", digits = 2,
                       footnote = sprintf("Model 1: %s. Model 2: %s%s. Model 3: %s%s. N=%d for every tier (shared complete-case set).",
                                          if (length(model1)) paste(apply_var_labels(model1, var_labels), collapse = ", ") else "unadjusted",
                                          if (length(model2)) paste(apply_var_labels(model2, var_labels), collapse = ", ") else "unadjusted",
                                          if (!is.null(res$models_rationale$model2)) sprintf(" (%s)", res$models_rationale$model2) else "",
                                          if (length(model3)) paste(apply_var_labels(model3, var_labels), collapse = ", ") else "unadjusted",
                                          if (!is.null(res$models_rationale$model3)) sprintf(" (%s)", res$models_rationale$model3) else "",
                                          mp$n_cc),
                       path = file.path(outdir, "tables", paste0(prefix, "_model_progression.md")))
# P3 sec 7.1: in an extension run every machine-readable table carries the
# route that produced it, so a downstream reader can never mistake an IRR for
# an RR or a conditional OR for a marginal one. .xt_cols() is the identity
# function in a legacy run, so no legacy CSV gains an all-NA column.
.xt_cols <- function(df) {
  if (is.null(xt) || is.null(df) || !nrow(df)) return(df)
  if (identical(xt$mode, "rate")) {
    df$offset_variable <- xt$offset_var
    df$offset_logged_by_engine <- TRUE
    df$rate_unit <- xt$rate_unit
    df$offset_unit_label <- xt$offset_unit_label
    df$requested_count_family <- xt$requested_family
    df$selected_count_family <- rate_info$selected
    df$pearson_dispersion <- rate_info$phi
    df$nb_theta <- rate_info$nb$theta
  } else {
    ci <- cluster_info
    df$cluster_variable <- xt$cluster_var
    df$cluster_method <- xt$cluster_method
    df$engine <- if (identical(xt$cluster_method, "glmm")) xt$glmm_engine else "geepack"
    df$gee_se_type <- if (identical(xt$cluster_method, "gee")) xt$gee_se else NA_character_
    df$estimand <- xt$estimand
    df$n_clusters <- ci$structure$K
    df$converged <- if (identical(xt$cluster_method, "glmm"))
      (is.finite(ci$conv$code) && ci$conv$code == 0 && ci$conv$n_messages == 0)
      else isTRUE(ci$gee$error_code == 0)
    df$singular <- if (identical(xt$cluster_method, "glmm")) isTRUE(ci$conv$singular) else NA
  }
  df
}
ms_flow_effects(mp$effect_table, prep$n_total, "participants")
utils::write.csv(.xt_cols(mp$effect_table), file.path(outdir, "tables", paste0(prefix, "_model_progression.csv")), row.names = FALSE)
# WP-I2: persisted model diagnostics, one record per fitted model slot.
if (length(mp$model_diagnostics)) invisible(md_write(mp$model_diagnostics, file.path(outdir, "qc"), "assoc-workflow"))
if (!ag_grouped) utils::write.csv(.xt_cols(mp$trend), file.path(outdir, "tables", paste0(prefix, "_trend_test.csv")), row.names = FALSE)
# BUG HISTORY (audit-findings.md m8/acceptance report major): P for trend is
# now ALSO a row inside tables/*_model_progression.md (added in
# model_progression()), which is the primary fix (every exemplar keeps it
# inside Table 1/2, not a separate never-rendered file); trend_test.csv is
# additionally rendered to .md here so the per-tier trend_estimate (the
# group-score term's own coefficient, not shown in the main table) is not
# machine-readable-only either.
if (!ag_grouped) {
render_md_table(mp$trend, title = "P for trend by model tier (see Table 1 for the same P values inline)",
               footnote = sprintf("trend_estimate is the group-%s score's own coefficient (natural scale); design_df is NA for a non-survey model.", trend_score_method),
               path = file.path(outdir, "tables", paste0(prefix, "_trend_test.md")))
} else {
  # WP-M3: joint test of the level contrasts (always) and the per-step trend (only with an order / cuts).
  utils::write.csv(mp$joint, file.path(outdir, "tables", paste0(prefix, "_joint_test.csv")), row.names = FALSE)
  render_md_table(mp$joint, title = "Joint P for the exposure-level contrasts by model tier (see Table 1 for the same P values inline)",
                  footnote = "method: wald_f_design_df = design-based Wald F (design df); lrt = Cox partial-likelihood ratio; lrt_glm / f_glm = nested-model likelihood ratio / F test. statistic is the chi-square (lrt, lrt_glm) or the F value (wald_f_design_df, f_glm).",
                  path = file.path(outdir, "tables", paste0(prefix, "_joint_test.md")))
  if (!is.null(mp$trend)) {
    utils::write.csv(mp$trend, file.path(outdir, "tables", paste0(prefix, "_trend_test.csv")), row.names = FALSE)
    render_md_table(mp$trend, title = "P for trend by model tier (see Table 1 for the same P values inline)",
                    footnote = "trend_estimate is the coefficient of the ordinal position of the level (per one step), natural scale; design_df is NA for a non-survey model.",
                    path = file.path(outdir, "tables", paste0(prefix, "_trend_test.md")))
  }
}

# B_engine_traps.md item 2/4: quantile_grouping() sets qinfo$skipped = TRUE
# for a binary exposure instead of crashing on an empty quartile group. The
# quantile-detail table still gets written (never silently dropped) -- just
# as a one-row explanation instead of a Q1..Qk breakdown that does not exist
# for this run.
if (ag_grouped) {
  qdet <- ag_levels_table(ginfo, prep$mode == "survey", outcome_type)
} else if (isTRUE(qinfo$skipped)) {
  qdet <- data.frame(quartile = "(not applicable)", note = qinfo$skip_reason, stringsAsFactors = FALSE)
} else {
  qdet <- data.frame(quartile = qinfo$group_var_labels,
                     cutpoint_low = qinfo$cutpoints[seq_len(qinfo$k)],
                     cutpoint_high = qinfo$cutpoints[seq_len(qinfo$k) + 1],
                     n_unweighted = as.integer(qinfo$n_unweighted),
                     weighted_pct = round(qinfo$weighted_pct, 1),
                     trend_score = round(qinfo$scores, 4), stringsAsFactors = FALSE)
  if (!is.null(rate_info)) {
    .cq <- rate_info$crude[match(qdet$quartile, rate_info$crude$stratum_raw), ]
    qdet$events <- .cq$events
    qdet$exposure_time <- .cq$exposure_time
    qdet$incidence_density <- round(.cq$incidence_density, 4)
    qdet$rate_unit <- xt$rate_unit
    qdet$offset_unit_label <- xt$offset_unit_label
  }
  if (!is.null(cluster_info)) {
    # Per exposure group: how many CLUSTERS are represented and how the outcome
    # splits. Raw cluster IDs are counted, never printed (P3 sec 5.1 MUST rule 5).
    .g <- as.character(qinfo$group)
    .cl <- as.character(prep$data_cc[[xt$cluster_var]])
    .y <- prep$data_cc[[outcome_var]]
    qdet$n_clusters_represented <- vapply(qdet$quartile,
      function(lv) length(unique(.cl[!is.na(.g) & .g == lv])), integer(1))
    qdet$events <- vapply(qdet$quartile,
      function(lv) sum(.y[!is.na(.g) & .g == lv] == 1, na.rm = TRUE), integer(1))
    qdet$non_events <- vapply(qdet$quartile,
      function(lv) sum(.y[!is.na(.g) & .g == lv] == 0, na.rm = TRUE), integer(1))
  }
}
qd_stem <- if (ag_grouped) "exposure_levels" else "quantile_detail"
utils::write.csv(qdet, file.path(outdir, "tables", paste0(prefix, "_", qd_stem, ".csv")), row.names = FALSE)
# BUG HISTORY (acceptance gate 2026-08-23 major 5): the extension appended
# seven more machine slugs to this already un-relabelled reader-facing table.
# The CSV keeps the machine names (it is the machine-readable artefact); the
# rendered .md gives the EXTENSION columns the display headers the two tables
# the extension authored itself already use. The six legacy columns are left
# exactly as they were -- relabelling them would change a no-flag legacy run's
# bytes, which P3 sec 5.1 MUST rule 1 forbids; that half is a round-1
# carry-over tracked separately.
qdet_disp <- qdet
if (ag_grouped) qdet_disp$level <- apply_level_labels(qdet_disp$level, exposure, level_labels)
.qd_rename <- function(df, from, to) { i <- match(from, names(df)); if (!is.na(i)) names(df)[i] <- to; df }
if (!is.null(rate_info)) {
  .off_lbl_q <- apply_var_labels(xt$offset_var, var_labels)
  .unit_q <- format(xt$rate_unit, scientific = FALSE, trim = TRUE)
  qdet_disp <- .qd_rename(qdet_disp, "events", "Events")
  qdet_disp <- .qd_rename(qdet_disp, "exposure_time", sprintf("%s, %s", .off_lbl_q, xt$offset_unit_label))
  qdet_disp <- .qd_rename(qdet_disp, "incidence_density",
                          sprintf("Incidence density per %s %s", .unit_q, xt$offset_unit_label))
  qdet_disp <- .qd_rename(qdet_disp, "rate_unit", "Rate multiplier")
  qdet_disp <- .qd_rename(qdet_disp, "offset_unit_label", "Denominator unit")
}
if (!is.null(cluster_info)) {
  qdet_disp <- .qd_rename(qdet_disp, "n_clusters_represented",
                          sprintf("Clusters represented (%s)", apply_var_labels(xt$cluster_var, var_labels)))
  qdet_disp <- .qd_rename(qdet_disp, "events", "Events")
  qdet_disp <- .qd_rename(qdet_disp, "non_events", "Non-events")
}
.ms_content_state$reader_headers[[paste0(prefix, "_", qd_stem, ".csv")]] <- as.list(stats::setNames(names(qdet_disp), names(qdet)))
# The M-09 reader table is regenerated from the CSV; keep the module's own definitional footnote (cut-point closed side, reference).
if (ag_grouped) .ms_content_state$table_notes[[paste0(prefix, "_", qd_stem, ".csv")]] <- ag_levels_footnote(res_display$grouped)
render_md_table(qdet_disp, title = if (ag_grouped) "Table 2. Exposure levels" else "Table 2. Quantile group detail",
               footnote = if (ag_grouped) ag_levels_footnote(res_display$grouped) else if (!is.null(ag)) "A binary exposure has no quantile grouping; see Table 1 for the exposed-versus-unexposed contrast." else sprintf("Cut-points from %s; trend score = group %s.",
                                  if (prep$mode == "survey") sprintf("svyquantile() (qrule='%s')", qrule) else "stats::quantile()",
                                  trend_score_method),
               path = file.path(outdir, "tables", paste0(prefix, "_", qd_stem, ".md")))

sens_disp <- sens
if (nrow(sens_disp)) {
  sens_disp$estimate <- round(sens_disp$estimate, 3); sens_disp$ci_low <- round(sens_disp$ci_low, 3)
  sens_disp$ci_high <- round(sens_disp$ci_high, 3); sens_disp$p_value <- vapply(sens_disp$p_value, format_p, character(1))
}
utils::write.csv(sens, file.path(outdir, "tables", paste0(prefix, "_sensitivity_summary.csv")), row.names = FALSE)
render_md_table(sens_disp, title = "Table 3. Sensitivity analyses",
               footnote = "estimate/ci_low/ci_high are on the natural (exponentiated where applicable) scale of the primary Model 3 exposure term; NA = not automated in this engine version, see the description/note column.",
               path = file.path(outdir, "tables", paste0(prefix, "_sensitivity_summary.md")))

# WP-N10: the NI / equivalence table (written only when a margin was given).
if (!is.null(ni_info)) {
  utils::write.csv(ni_table_df(res), file.path(outdir, "tables", paste0(prefix, "_ni.csv")), row.names = FALSE)
  render_md_table(ni_table_display(res),
                  title = sprintf("Table. %s framing of the Model 3 contrast for %s",
                                  if (identical(ni_info$kind, "equivalence")) "Equivalence" else "Non-inferiority",
                                  apply_var_labels(exposure, var_labels)),
                  footnote = sprintf("Estimate per one unit of the raw exposure from the Model 3 fit (no additional model). The decision interval is the two-sided %s CI (1 - 2 x alpha), not the %s interval of the Model 1-3 table. N = %d.",
                                     .ci_pct_txt(2 * alpha), .ci_pct_txt(alpha), ni_info$n_unweighted),
                  path = file.path(outdir, "tables", paste0(prefix, "_ni.md")))
}

# ================= P3 extension artefacts (written only in extension runs) ==
.ci_pct <- .ci_pct_txt(alpha)
.tbl <- function(stem) file.path(outdir, "tables", paste0(prefix, "_", stem))
if (!is.null(rate_info)) {
  cd <- rate_info$crude
  utils::write.csv(cd, .tbl("crude_incidence_density.csv"), row.names = FALSE)
  .off_lbl <- apply_var_labels(xt$offset_var, var_labels)
  .unit <- format(xt$rate_unit, scientific = FALSE, trim = TRUE)
  cd_disp <- data.frame("Exposure group" = cd$stratum_display, "Events" = cd$events,
                        check.names = FALSE, stringsAsFactors = FALSE)
  cd_disp[[sprintf("%s, %s", .off_lbl, xt$offset_unit_label)]] <-
    formatC(cd$exposure_time, format = "f", digits = 0, big.mark = ",")
  cd_disp[[sprintf("Incidence density per %s %s", .unit, xt$offset_unit_label)]] <-
    ifelse(is.na(cd$incidence_density), "not estimable", sprintf("%.2f", cd$incidence_density))
  cd_disp[[sprintf("Exact %s CI", .ci_pct)]] <-
    ifelse(is.na(cd$ci_low), "not estimable", sprintf("[%.2f, %.2f]", cd$ci_low, cd$ci_high))
  render_md_table(cd_disp,
    title = sprintf("Table 4. Incidence density of %s by %s",
                    apply_var_labels(outcome_var, var_labels), apply_var_labels(exposure, var_labels)),
    footnote = rate_table_note(res), path = .tbl("crude_incidence_density.md"))

  cm <- rate_info$diagnostics
  utils::write.csv(cm, .tbl("count_model_diagnostics.csv"), row.names = FALSE)
  cm_disp <- data.frame(
    "Count family" = vapply(cm$family, function(z) count_family_short(z, rate_info$survey_mode), character(1)),
    "Role" = cm$role,
    "Converged" = ifelse(is.na(cm$converged), "not reported", ifelse(cm$converged, "yes", "no")),
    "N" = cm$n, "Residual df" = cm$residual_df,
    "Pearson chi-square" = round(cm$pearson_chisq, 2),
    "Dispersion (phi)" = round(cm$dispersion_phi, 4),
    "AIC" = ifelse(is.na(cm$AIC), "not applicable", sprintf("%.2f", cm$AIC)),
    "Theta" = ifelse(is.na(cm$theta), "not applicable", sprintf("%.4f", cm$theta)),
    check.names = FALSE, stringsAsFactors = FALSE)
  cm_disp[[sprintf("IRR (%s CI)", .ci_pct)]] <-
    ifelse(is.na(cm$IRR), "not estimable", sprintf("%.2f [%.2f, %.2f]", cm$IRR, cm$ci_low, cm$ci_high))
  cm_disp[["P value"]] <- vapply(cm$p_value, function(z) fmt_p(z, style = "bare"), character(1))
  cm_disp[["Why this row"]] <- cm$selected_reason
  # BUG HISTORY (acceptance gate 2026-08-23 major 6): the per-row dispersion
  # column is each fitted model's OWN Pearson dispersion (the negative-binomial
  # row shows about 1.05 once the extra variance is absorbed into theta),
  # whereas the Methods paragraph quotes the canonical Poisson value the
  # routing rule actually compared against 1.50. Two different quantities, one
  # column heading, no sentence separating them -- so the footnote now says
  # which is which and prints the routing value explicitly.
  render_md_table(cm_disp, title = "Table 5. Count-model family diagnostics",
    footnote = paste0("Exactly one row is the primary family. Quasi-Poisson has no likelihood AIC by ",
                      "construction and never gets an invented one. The dispersion column is each ",
                      "model's own Pearson dispersion, so an overdispersed-family row is expected to ",
                      "sit near 1; the family-selection rule compared the canonical Poisson mean ",
                      "model's dispersion (", format(round(rate_info$phi, 4), trim = TRUE), ") against ",
                      "the threshold. The 1.50 dispersion threshold and ",
                      "the 2-point AIC switch used by --count-family auto are reproducible engineering ",
                      "heuristics for determinism and auditability, not consensus statistical cutoffs."),
    path = .tbl("count_model_diagnostics.md"))
}

if (!is.null(cluster_info)) {
  .st <- cluster_info$structure
  .hash <- model_spec_hash(exposure, outcome_var, model3, prep$n_cc, xt_hash_extra(xt))
  .eng <- if (identical(xt$cluster_method, "glmm")) xt$glmm_engine else "geepack"
  .drows <- list()
  .drow <- function(diagnostic, value, status = "", detail = "") {
    .drows[[length(.drows) + 1]] <<- data.frame(
      method = xt$cluster_method, engine = .eng, diagnostic = diagnostic,
      value = as.character(value), status = status, detail = detail,
      model_spec_hash = .hash, stringsAsFactors = FALSE)
  }
  .drow("n_clusters", .st$K, "ok", "independent higher-level units on the frozen analysis rows")
  .drow("n_rows_analysed", .st$n_rows, "ok", "rows entering every Model 1-3 / quantile / trend / subgroup fit")
  .drow("cluster_size_min", .st$size_min, if (.st$size_min < 5) "flagged" else "ok", "AW-30 threshold is 5")
  .drow("cluster_size_q1", .st$size_q1, "ok", "")
  .drow("cluster_size_median", .st$size_median, "ok", "")
  .drow("cluster_size_q3", .st$size_q3, "ok", "")
  .drow("cluster_size_max", .st$size_max, "ok", "")
  .drow("n_singleton_clusters", .st$n_singleton, if (.st$pct_singleton > 20) "flagged" else "ok",
        sprintf("%.1f%% of clusters; AW-31 threshold is 20%%", .st$pct_singleton))
  .drow("n_events", .st$n_events, "ok", "outcome = 1 on the analysis rows")
  .drow("n_non_events", .st$n_nonevents, "ok", "outcome = 0 on the analysis rows")
  .drow("n_clusters_without_events", .st$n_clusters_no_event, "ok", "")
  .drow("n_clusters_all_events", .st$n_clusters_all_event, "ok", "")
  .drow("n_clusters_both_classes", .st$n_clusters_both,
        if (.st$pct_constant > 50) "flagged" else "ok",
        sprintf("%.1f%% of clusters carry only one outcome class; AW-33 threshold is 50%%", .st$pct_constant))
  .drow("n_clusters_with_exposure_variation", .st$n_clusters_exposure_varies, "ok",
        sprintf("%.1f%% of clusters; a conditional/fixed-effects analysis would use only these",
                .st$pct_clusters_exposure_varies))
  .drow("n_fixed_effect_parameters", cluster_info$n_fixed_params, "ok",
        "excludes the intercept; AW-43 divides the limiting outcome class by this")
  .drow("separation_screen", if (isTRUE(cluster_info$separation$triggered)) "flagged" else "clean",
        if (isTRUE(cluster_info$separation$triggered)) "flagged" else "ok",
        cluster_info$separation$detail)
  if (identical(xt$cluster_method, "glmm")) {
    .cv <- cluster_info$conv
    .drow("optimizer", .cv$optimizer, "ok", "lme4 nAGQ=1, maxfun=200000")
    .drow("optimizer_code", .cv$code, if (is.finite(.cv$code) && .cv$code == 0) "ok" else "flagged", "0 = converged")
    .drow("convergence_messages", if (.cv$n_messages) paste(.cv$messages, collapse = " | ") else "none",
          if (.cv$n_messages) "flagged" else "ok", "")
    .drow("max_scaled_gradient", signif(.cv$max_scaled_gradient, 6),
          if (is.finite(.cv$max_scaled_gradient) && .cv$max_scaled_gradient <= 0.002) "ok" else "flagged",
          "AW-38 threshold is 0.002")
    .drow("hessian_status", .cv$hessian_status,
          if (identical(.cv$hessian_status, "positive-definite")) "ok" else "flagged",
          sprintf("minimum eigenvalue %s", signif(.cv$hessian_min_eigenvalue, 6)))
    .drow("singular_fit", isTRUE(.cv$singular), if (isTRUE(.cv$singular)) "flagged" else "ok",
          "lme4::isSingular(tol = 1e-4)")
    .drow("random_intercept_variance", signif(.cv$random_variance, 6),
          if (is.finite(.cv$random_variance) && .cv$random_variance >= 1e-6) "ok" else "flagged", "")
    .drow("random_effect_profile", if (isTRUE(cluster_info$het$profile_ok)) "succeeded" else "failed",
          if (isTRUE(cluster_info$het$profile_ok)) "ok" else "flagged",
          if (isTRUE(cluster_info$het$profile_ok)) cluster_info$het$ci_method else cluster_info$het$profile_message)
    if (!is.null(cluster_info$optimizer_check)) {
      .oc <- cluster_info$optimizer_check
      .drow("alternative_optimizer", .oc$optimizer, if (isTRUE(.oc$available)) "ok" else "flagged",
            sprintf("exposure log-OR difference %s; random-SD relative difference %s%%",
                    signif(.oc$beta_delta, 4), signif(.oc$sd_delta_pct, 3)))
    }
  } else {
    .ge <- cluster_info$gee
    .drow("geese_error_code", .ge$error_code, if (identical(.ge$error_code, 0) || isTRUE(.ge$error_code == 0)) "ok" else "flagged", "0 = converged")
    .drow("working_correlation_alpha", signif(.ge$alpha_working, 6),
          if (is.finite(.ge$alpha_working) && abs(.ge$alpha_working) < 0.95) "ok" else "flagged",
          "exchangeable working-correlation estimate -- NOT an intraclass correlation coefficient")
    .drow("robust_se_type", .ge$se_type, "ok",
          "a geepack std.err choice; not Mancl-DeRouen, Fay-Graubard or Kauermann-Carroll")
    .drow("robust_se_available", isTRUE(.ge$se_available), if (isTRUE(.ge$se_available)) "ok" else "flagged", "")
    .drow("coefficients_and_covariance_finite", isTRUE(.ge$finite), if (isTRUE(.ge$finite)) "ok" else "flagged", "")
  }
  cdg <- do.call(rbind, .drows)
  utils::write.csv(cdg, .tbl("cluster_diagnostics.csv"), row.names = FALSE)
  render_md_table(data.frame(Diagnostic = cluster_display_label(cdg$diagnostic), Value = cdg$value,
                             Status = cdg$status, Detail = cdg$detail,
                             check.names = FALSE, stringsAsFactors = FALSE),
    title = sprintf("Table 4. Cluster structure and fit diagnostics (%s, %s)",
                    toupper(xt$cluster_method), .eng),
    footnote = cluster_table_note(), path = .tbl("cluster_diagnostics.md"))

  .est <- xt$estimand
  .hrow <- function(metric, est, lo, hi, applicable, method, note) data.frame(
    method = xt$cluster_method, estimand = .est, metric = metric, estimate = est,
    ci_low = lo, ci_high = hi, ci_level = 1 - alpha, ci_method = method,
    applicable = applicable, note = note, model_spec_hash = .hash, stringsAsFactors = FALSE)
  if (identical(xt$cluster_method, "glmm")) {
    .h <- cluster_info$het
    het_tab <- rbind(
      .hrow("random_intercept_sd", .h$sd, .h$sd_low, .h$sd_high, TRUE, .h$ci_method,
            "standard deviation of the normal random intercept on the logit scale"),
      .hrow("random_intercept_variance", .h$variance, .h$variance_low, .h$variance_high, TRUE, .h$ci_method,
            "square of the random-intercept standard deviation and of its profile limits"),
      .hrow("latent_icc", .h$icc, .h$icc_low, .h$icc_high, TRUE, .h$ci_method,
            "variance / (variance + pi^2/3) on the latent propensity scale (Merlo 2006, PMID 16537344)"),
      .hrow("median_odds_ratio", .h$mor, .h$mor_low, .h$mor_high, TRUE, .h$ci_method,
            "exp(qnorm(0.75) * sqrt(2 * variance)); residual between-cluster heterogeneity, not an exposure effect"),
      .hrow("working_correlation_alpha", NA_real_, NA_real_, NA_real_, FALSE, "not applicable",
            "a GEE working-correlation parameter; a random-intercept GLMM has none"))
  } else {
    .g <- cluster_info$gee
    het_tab <- rbind(
      .hrow("working_correlation_alpha", .g$alpha_working, NA_real_, NA_real_, TRUE, "not applicable",
            "exchangeable working-correlation estimate; a working assumption, NOT an intraclass correlation coefficient"),
      .hrow("random_intercept_variance", NA_real_, NA_real_, NA_real_, FALSE, "not applicable",
            "a marginal model estimates no random-effect variance"),
      .hrow("latent_icc", NA_real_, NA_real_, NA_real_, FALSE, "not applicable",
            "not a parameter of a population-averaged model; the working alpha is not a substitute"),
      .hrow("median_odds_ratio", NA_real_, NA_real_, NA_real_, FALSE, "not applicable",
            "derived from a random-intercept variance, which a marginal model does not estimate"))
  }
  utils::write.csv(het_tab, .tbl("cluster_heterogeneity.csv"), row.names = FALSE)
  .fmt_est <- function(v, d = 4) ifelse(is.na(v), "Not applicable", formatC(v, format = "f", digits = d))
  het_disp <- data.frame(
    "Measure" = c("Number of clusters", "Cluster size, median (IQR; range)",
                  cluster_display_label(het_tab$metric)),
    check.names = FALSE, stringsAsFactors = FALSE)
  het_disp[["Estimate"]] <- c(as.character(.st$K),
    sprintf("%g (%g-%g; %d-%d)", .st$size_median, .st$size_q1, .st$size_q3, .st$size_min, .st$size_max),
    .fmt_est(het_tab$estimate))
  het_disp[[sprintf("%s CI", .ci_pct)]] <- c("Not applicable", "Not applicable",
    ifelse(is.na(het_tab$ci_low), "Not applicable", sprintf("[%s, %s]",
      formatC(het_tab$ci_low, format = "f", digits = 4), formatC(het_tab$ci_high, format = "f", digits = 4))))
  het_disp[["Interpretation"]] <- c("Independent higher-level units", "Observations per cluster", het_tab$note)
  render_md_table(het_disp,
    title = sprintf("Table 5. Cluster heterogeneity (%s; %s odds ratios)",
                    toupper(xt$cluster_method), xt$estimand),
    footnote = cluster_table_note(), path = .tbl("cluster_heterogeneity.md"))
}

# P3 sec 7.1: the forest x-axis must name the actual effect measure and
# estimand. Both stay NULL for a legacy run, which is forest_plot()'s own
# default (no axis title, no arrow labels) -- so legacy figures are unchanged.
.xt_xlab <- NULL; .xt_arrow <- NULL
if (!is.null(xt) && identical(xt$mode, "rate")) {
  .xt_xlab <- sprintf("Incidence rate ratio (IRR) (%s CI)", .ci_pct_txt(alpha))
  .xt_arrow <- c("Favours a lower rate", "Favours a higher rate")
} else if (!is.null(xt)) {
  .xt_xlab <- sprintf("%s odds ratio (%s CI)",
                      if (identical(xt$cluster_method, "glmm")) "Conditional" else "Population-averaged",
                      .ci_pct_txt(alpha))
  .xt_arrow <- c("Favours lower odds", "Favours higher odds")
}

if (!is.null(sg)) {
  # Display-only relabelling for the figure (see the mp_disp comment above
  # for the raw-vs-display split rule): `group` names the subgroup VARIABLE
  # on every row of that subgroup's block, and `term` duplicates it on the
  # bold header row only (hdr_idx, matched the same way forest.R's own
  # .infer_row_type() does: p_interaction present, no estimate) -- level
  # rows' `term` is a DATA value (e.g. "Male"), never touched.
  sg_disp <- sg$effect_table
  for (.v in unique(stats::na.omit(sg_disp$group))) {
    # which(): the overall row has group NA, so a logical mask would carry NA into the assignment.
    .idx <- which(!is.na(sg_disp$group) & sg_disp$group == .v & is.na(sg_disp$p_interaction))
    sg_disp$term[.idx] <- apply_level_labels(sg_disp$term[.idx], .v, level_labels)
    sg_disp$level[.idx] <- apply_level_labels(sg_disp$level[.idx], .v, level_labels)
  }
  sg_disp$stratum <- mapply(function(x, v) apply_level_labels(x, v, level_labels), sg_disp$stratum, sg_disp$stratum_var, USE.NAMES = FALSE)
  sg_disp$group <- apply_var_labels(sg_disp$group, var_labels)
  hdr_idx <- !is.na(sg_disp$p_interaction)
  sg_disp$term[hdr_idx] <- apply_var_labels(sg_disp$term[hdr_idx], var_labels)

  .ms_content_active <- length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied)
  # grouped exposure: the contrast and both interaction tests are named in the figure footnote and axis title
  .sg_xlab <- if (ag_grouped) sprintf("%s for %s (%s CI)", eff$abbr, sg$contrast$label, .ci_pct_txt(alpha)) else .xt_xlab
  .sg_extra <- c(if (ag_grouped) ag_subgroup_contrast_text(sg, prep$mode == "survey"),
                 if (nzchar(survey_design_note(prep$mode))) survey_design_note(prep$mode))
  .mk_fp <- function(.xl) forest_plot(sg_disp, preset = "subgroup", ratio = eff$ratio,
                    effect_label = sprintf("%s (%s CI)", eff$abbr, .ci_pct_txt(alpha)),
                    # BUG HISTORY (audit-findings.md M10): svy_design=TRUE
                    # here used to bake "... probability sampling design of
                    # NHANES." into the PNG for ANY complex-survey dataset --
                    # svy_design is forced FALSE and the accurate,
                    # NHANES-free sentence is supplied via `extra` instead,
                    # from survey_design_note() (assoc_report.R), the same
                    # helper legend_en() uses, so the figure and its own
                    # legend can never disagree again.
                    footnote = if (.ms_content_active) NULL else build_forest_footnote(adjustment_vars = apply_var_labels(model3, var_labels), svy_design = FALSE,
                                                     # forest.R only knows the two legacy method names, so an
                                                     # extension run declares "custom" and supplies its own
                                                     # sentence (assoc_report.R::xt_interaction_method_text).
                                                     p_interaction_method = if (!is.null(xt) || ag_grouped) "custom"
                                                                            else if (prep$mode == "survey") "wald_f_design_df" else "lrt_naive",
                                                     custom_method_text = if (!is.null(xt)) xt_interaction_method_text(res)
                                                                          else if (ag_grouped) ag_subgroup_test_text(sg, prep$mode == "survey") else NULL,
                                                     n_subgroups = length(subgroups),
                                                     extra = if (length(.sg_extra)) .sg_extra else NULL),
                    xlab = .xl, arrow_lab = .xt_arrow,
                    title = if (.ms_content_active) NULL else sprintf("Figure 1. Association between %s and %s by subgroup",
                                    apply_var_labels(exposure, var_labels), apply_var_labels(outcome_var, var_labels)))
  # M-09 path: the exposure's full supplied label is the axis title; a long one is wrapped inside the plot
  fp <- if (.ms_content_active) ag_forest_with_axis_title(.mk_fp, eff$abbr, ms_content_label(exposure, contrast = TRUE), alpha = alpha)
        else .mk_fp(.sg_xlab)
  for (.ms_ext in c("png","pdf")) ms_content_save_forest(fp,
    file.path(outdir,"figures",paste0(prefix,"_subgroup_forest.",.ms_ext)),
    effects=sg$effect_table,variables=exposure,
    reference=paste(c(if (eff$ratio) "The reference line at one denotes no relative association." else "The reference line at zero denotes no difference.",
                      if (ag_grouped) sprintf("Every estimate is the contrast %s.", sg$contrast$label)), collapse=" "))
  ms_flow_effects(sg$effect_table, prep$n_total, "participants in each reported subgroup")
  if (ag_grouped) .ms_content_state$table_notes[[paste0(prefix, "_subgroup_detail.csv")]] <- ag_subgroup_note(sg, prep$mode == "survey")
  render_effect_table_md(sg_disp, title = "Subgroup associations", style = "ama", digits = 2,
    footnote = if (ag_grouped) ag_subgroup_note(sg, prep$mode == "survey") else NULL,
    path = file.path(outdir, "tables", paste0(prefix, "_subgroup_detail.md")))
  utils::write.csv(.xt_cols(sg$effect_table), file.path(outdir, "tables", paste0(prefix, "_subgroup_detail.csv")), row.names = FALSE)
  utils::write.csv(.xt_cols(sg$interaction_tests), file.path(outdir, "tables", paste0(prefix, "_interaction_tests.csv")), row.names = FALSE)
}

writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks[, if ("metric" %in% names(checks))
                           c("id", "severity", "triggered", "blocking", "metric", "threshold",
                             "message", "suggested_action")
                         else c("id", "severity", "triggered", "blocking", "message")],
                 file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

rcs_cmd <- NULL
if (.ms_cli_bool(opt[["with-rcs"]])) {
  rcs_script <- normalizePath(file.path(here, "..", "..", "rcs-analysis", "scripts", "run_rcs.R"), mustWork = FALSE)
  rcs_cmd <- rcs_handoff_command(rcs_script, normalizePath(opt[["data"]]), exposure, outcome_var, outcome_type,
                                 time_var, model3, weights, svy_strata, svy_psu, outdir, prefix,
                                 var_labels = var_labels)
  # The file stays exactly ONE line: it is meant to be run verbatim.
  writeLines(as.character(rcs_cmd), file.path(outdir, "draft", paste0(prefix, "_rcs_handoff_command.txt")))
  msg("      RCS hand-off command written to draft/%s_rcs_handoff_command.txt (not executed)", prefix)
  if (!is.null(var_labels) && length(var_labels)) {
    msg("      --labels were translated into rcs-analysis's --exposure-label/--outcome-label/--covar-labels")
  }
  .rcs_lbl_note <- attr(rcs_cmd, "labels_note")
  if (!is.null(.rcs_lbl_note)) msg("      NOTE: %s", .rcs_lbl_note)
}

msg("[9/9] draft text")
draft <- c(sprintf("# Association workflow draft -- %s", prefix), "",
          "Numbers below are generated from the fitted models. Edit the wording freely, but",
          "re-run rather than retype if any estimate changes.", "")
if (blocked) {
  draft <- c(draft, "## DRAFT WITHHELD", "",
            "One or more high-severity QC rules triggered (see qc/*_qc.md) and --force was not given.",
            "Methods/Results are NOT included below. Address the finding(s), or re-run with --force.")
} else {
  draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt)
  if (nzchar(legend_txt)) draft <- c(draft, "", "## Figure legend", "", legend_txt)
  if (identical(lang, "cn") || identical(lang, "both")) {
    draft <- c(draft, "", "## Chinese summary", "",
              methods_cn(res), "", results_cn(res))
  }
}
draft <- c(draft, "", "## Model 1-3 progression", "",
          paste(utils::capture.output(print(mp_disp[, c("term", "level", "analysis_id", "estimate", "ci_low", "ci_high", "p_value", "n_unweighted")], row.names = FALSE)), collapse = "\n"))
if (nrow(sens)) {
  draft <- c(draft, "", "## Sensitivity analyses", "",
            paste(utils::capture.output(print(sens[, c("scenario", "estimate", "ci_low", "ci_high", "automated", "direction_consistent")], row.names = FALSE)), collapse = "\n"))
}
if (!is.null(rcs_cmd)) draft <- c(draft, "", "## RCS hand-off (not executed)", "", "```", rcs_cmd, "```")
writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

# ------------------------------------------------------------- provenance ----
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))

# BUG HISTORY (audit-findings.md M6): this file used to (a) emit unquoted
# bareword scalars, so an outcome column literally named y/n/on/off/yes/no
# parsed as a YAML 1.1 boolean and made read_spec() fail with a confusing
# "'outcome.var' must be a single non-empty string" error; (b) write a
# `force_override_used` key that is not in _shared/scripts/spec.R's known-key
# whitelist, so feeding the file straight back via --spec always failed with
# "unknown key 'force_override_used'"; and (c) omit the entire survey design
# (weights/strata/psu/nest) plus --quantiles/model-rationale/output
# settings, so a repaired replay silently ran UNWEIGHTED and produced a
# materially different estimate (verified: original OR 1.0711663
# (1.0221007-1.1225872) vs replayed-unweighted OR 1.0886301
# (1.0551857-1.1231346)). Every string scalar below is single-quoted (YAML
# single-quoted scalars need no backslash escaping, which matters for a
# literal Windows data path) and only spec.R's actual known-key set is used,
# so this file now both parses AND round-trips the survey design.
#
# Still NOT expressible in this file (a _shared/scripts/spec.R schema gap,
# out of this module's editable scope -- see
# skills/assoc-workflow/tests/audit-resolution.md, "M9"): --qrule (P0 sec
# 2.2 landing-rule 2 makes this mandatory, yet spec.R rejects
# 'exposure.qrule' as an unknown key), --design, --trend-score,
# --min-subgroup-n, --period-interaction/--cycle-var/--cycle-rationale,
# --outcome-rare, --trim-lo/--trim-hi, --with-rcs, --alpha, --collider. If
# this run used any of those non-default, re-supply them as CLI flags
# alongside `--spec <this file>` -- run_assoc.R already lets a CLI flag
# override/augment a --spec value, so `--spec provenance/..._spec_used.yaml
# --qrule midpoint` (etc.) is a full, correct replay today; `--spec` alone
# is not, until spec.R grows those fields.
.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", s, fixed = TRUE))
.yaml_list <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .yaml_sq, character(1)), collapse = ", "))
.model_block <- function(covars, rationale) {
  base <- sprintf("covars: %s", .yaml_list(covars))
  if (!is.null(rationale) && nzchar(rationale)) sprintf("{%s, rationale: %s}", base, .yaml_sq(rationale)) else sprintf("{%s}", base)
}
spec_used <- c(
  "# Replayable analysis spec (see the coverage note above for what is NOT captured here).",
  sprintf("data: %s", .yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  sprintf("exposure: {var: %s, quantiles: %d}", .yaml_sq(exposure), quantiles),
  sprintf("outcome: {var: %s, type: %s%s}", .yaml_sq(outcome_var), .yaml_sq(outcome_type),
         if (!is.null(time_var)) sprintf(", time: %s", .yaml_sq(time_var)) else ""),
  "models:",
  sprintf("  model1: %s", .model_block(model1, NULL)),
  sprintf("  model2: %s", .model_block(model2, opt[["model2-rationale"]])),
  sprintf("  model3: %s", .model_block(model3, opt[["model3-rationale"]])),
  # BUG HISTORY (verified while adding the --spec replay regression test
  # below): R's yaml package parses an empty flow sequence "[]" to list()
  # (an empty untyped list), never character(0) -- there is nothing inside
  # an empty sequence to type-infer from. _shared/scripts/spec.R's
  # validate_spec() requires subgroups/mediators/sensitivity to be
  # is.character() OR absent (NULL); list() satisfies neither, so
  # "mediators: []" made every replay of a run that had no --mediators fail
  # with "MS_INVALID_SPEC: 'mediators' must be a list of strings if given."
  # -- caught by actually running the replay, not just eyeballing the YAML.
  # The fix is to omit the key entirely when empty (NULL, not an empty
  # list, is what validate_spec() accepts); models' `covars: []` does NOT
  # have this problem (that validator only checks length(cv) > 0, not
  # is.character(), so an empty list passes it fine).
  # WP-S1.1: with --subgroup-cuts the REQUESTED variable (age) is written, plus the cuts, so a
  # replay recreates the derived column instead of looking for it in the data.
  if (length(subgroups)) sprintf("subgroups: %s", .yaml_list(subgroups_requested)),
  if (!is.null(subgroup_cuts)) sprintf("subgroup_cuts: %s", .yaml_sq(paste(sprintf("%s=%s", names(subgroup_cuts),
                                       vapply(subgroup_cuts, function(z) format(z, scientific = FALSE, digits = 15, trim = TRUE), character(1))),
                                       collapse = ";"))),
  if (length(mediators)) sprintf("mediators: %s", .yaml_list(mediators)),
  if (length(sens_tok)) sprintf("sensitivity: %s", .yaml_list(sens_tok)),
  if (prep$mode == "survey") sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}",
                                     .yaml_sq(weights), .yaml_sq(svy_strata), .yaml_sq(svy_psu),
                                     if (svy_nest) "true" else "false") else "survey: {}",
  sprintf("output: {outdir: %s, prefix: %s, lang: %s, seed: %d}",
         .yaml_sq(outdir), .yaml_sq(prefix), .yaml_sq(lang), as.integer(seed)),
  # P3 sec 4.3: the extension route replays through this module's own spec
  # bridge (assoc_spec_extension_bridge(), top of this file), which lifts these
  # eight keys out before handing the rest to the shared _shared/scripts/spec.R
  # reader. Explicit defaults are written, never omitted, and the SELECTED
  # family/engine is recorded next to the REQUESTED one.
  if (!is.null(xt) && identical(xt$mode, "rate")) c(
    sprintf("offset: %s", .yaml_sq(xt$offset_var)),
    sprintf("rate_unit: %s", format(xt$rate_unit, scientific = FALSE, trim = TRUE)),
    sprintf("offset_unit_label: %s", .yaml_sq(xt$offset_unit_label)),
    sprintf("count_family: %s", .yaml_sq(xt$requested_family)),
    "",
    "# resolved route (audit trail only -- these are OUTPUTS, not spec inputs)",
    sprintf("# offset_logged_by_engine: true"),
    sprintf("# selected_count_family: %s", rate_info$selected),
    sprintf("# pearson_dispersion: %.6f", rate_info$phi),
    sprintf("# selection_rule_version: assoc-rate-v1")),
  if (!is.null(xt) && identical(xt$mode, "cluster")) c(
    sprintf("cluster: %s", .yaml_sq(xt$cluster_var)),
    sprintf("cluster_method: %s", .yaml_sq(xt$cluster_method)),
    if (identical(xt$cluster_method, "glmm")) sprintf("glmm_engine: %s", .yaml_sq(xt$glmm_engine)),
    if (identical(xt$cluster_method, "gee")) sprintf("gee_se: %s", .yaml_sq(xt$gee_se)),
    "",
    "# resolved route (audit trail only -- these are OUTPUTS, not spec inputs)",
    sprintf("# estimand: %s", xt$estimand),
    sprintf("# n_clusters: %d", cluster_info$structure$K),
    sprintf("# converged: %s", if (identical(xt$cluster_method, "glmm"))
      (is.finite(cluster_info$conv$code) && cluster_info$conv$code == 0 && cluster_info$conv$n_messages == 0)
      else isTRUE(cluster_info$gee$error_code == 0)),
    if (identical(xt$cluster_method, "glmm")) sprintf("# singular: %s", isTRUE(cluster_info$conv$singular))),
  if (!is.null(xt)) sprintf("# model_spec_hash: %s",
                            model_spec_hash(exposure, outcome_var, model3, prep$n_cc, xt_hash_extra(xt))),
  # WP-M3: grouped-exposure flags, replayed through the same bridge.
  if (!is.null(ag) && !identical(ag$route, "cuts")) sprintf("exposure_type: %s", .yaml_sq(ag$route)),
  if (!is.null(headline_level)) sprintf("headline_level: %s", .yaml_sq(headline_level)),
  if (!is.null(opt[["level-labels"]])) sprintf("level_labels: %s", .yaml_sq(opt[["level-labels"]])),
  if (!is.null(headline_level)) sprintf("# headline_reference: %s", .yaml_sq(headline_reference)),
  if (!is.null(ag) && identical(ag$route, "categorical") && (!isTRUE(ag$ref_defaulted) || !is.null(headline_level))) sprintf("exposure_ref: %s", .yaml_sq(ag$ref)),
  if (!is.null(ag) && identical(ag$route, "cuts") && !is.null(opt[["exposure-ref"]])) sprintf("exposure_ref: %s", .yaml_sq(ag$ref)),
  if (!is.null(ag) && length(ag$order)) sprintf("exposure_order: %s", .yaml_sq(paste(ag$order, collapse = ","))),
  if (!is.null(ag) && identical(ag$route, "cuts")) sprintf("exposure_cuts: %s", .yaml_sq(paste(vapply(ag$cuts, ag_num, character(1)), collapse = ","))),
  if (!is.null(ag) && identical(ag$route, "cuts")) sprintf("exposure_cuts_closed: %s", .yaml_sq(ag$closed)),
  if (!is.null(ag) && !is.null(ag$missing_level)) sprintf("exposure_missing_level: %s", .yaml_sq(ag$missing_level)),
  # WP-N10: replayed through the module's own spec bridge (ASSOC_EXT_SPEC_KEYS).
  if (!is.null(entry_var)) sprintf("entry_time: %s", .yaml_sq(entry_var)),
  if (!is.null(time_unit)) sprintf("time_unit: %s", .yaml_sq(time_unit)),
  if (!is.null(time_scale_label)) sprintf("time_scale_label: %s", .yaml_sq(time_scale_label)),
  if (identical(ni_kind, "noninferiority")) sprintf("ni_margin: %s", format(ni_margin_val, scientific = FALSE, trim = TRUE)),
  if (identical(ni_kind, "noninferiority")) sprintf("ni_direction: %s", .yaml_sq(ni_direction)),
  if (identical(ni_kind, "equivalence")) sprintf("equivalence_margin: %s", format(ni_margin_val, scientific = FALSE, trim = TRUE)),
  if (!is.null(ni_kind) && !is.null(margin_rationale)) sprintf("margin_rationale: %s", .yaml_sq(margin_rationale)),
  "",
  sprintf("# force_override_used: %s  (audit trail only -- not a spec.yaml field, --force is a CLI-only flag)", force))
if (!is.null(headline_level)) jsonlite::write_json(
  list(level = headline_level, reference = headline_reference, exposure = exposure),
  file.path(outdir, "provenance", paste0(prefix, "_headline_contrast.json")), auto_unbox = TRUE) else
  unlink(file.path(outdir, "provenance", paste0(prefix, "_headline_contrast.json")))
writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))

results_json <- list(
  exposure = exposure, outcome = outcome_var, model = outcome_type, n_total = prep$n_total,
  n_cc = prep$n_cc, n_dropped = prep$n_dropped, survey_weighted = prep$mode == "survey",
  quantiles = quantiles, cutpoints = qinfo$cutpoints, trend_score_method = trend_score_method,
  model1 = model1, model2 = model2, model3 = model3,
  model3_estimate = primary$estimate, model3_ci_low = primary$ci_low, model3_ci_high = primary$ci_high,
  model3_p = primary$p_value, trend_p_model3 = mp$trend$trend_p[mp$trend$analysis_id == "model3"],
  n_subgroups = length(subgroups), qc_triggered = n_trig, qc_blocking_triggered = n_block,
  draft_blocked = blocked, force_override = force)
# P3 sec 7.4. Unavailable values ride out as R NA and jsonlite's na = "null"
# turns them into JSON null -- never the string "NA".
if (!is.null(rate_info)) {
  results_json$rate_analysis <- list(
    offset_raw_variable = xt$offset_var, offset_logged_by_engine = TRUE,
    rate_unit = xt$rate_unit, offset_unit_label = xt$offset_unit_label,
    requested_family = xt$requested_family, selected_family = rate_info$selected,
    pearson_dispersion = rate_info$phi,
    pearson_chisq = rate_info$pearson_chisq, residual_df = rate_info$residual_df,
    nb_theta = rate_info$nb$theta,
    total_events = as.integer(sum(prep$data_cc[[outcome_var]], na.rm = TRUE)),
    total_exposure_time = sum(prep$data_cc[[xt$offset_var]], na.rm = TRUE),
    crude_rate_overall = rate_info$crude$incidence_density[rate_info$crude$stratum_type == "overall"],
    crude_rate_ci_low = rate_info$crude$ci_low[rate_info$crude$stratum_type == "overall"],
    crude_rate_ci_high = rate_info$crude$ci_high[rate_info$crude$stratum_type == "overall"],
    zero_excess = rate_info$zero$excess,
    offset_rows_removed = xt_prep$offset_removed,
    selection_rule_version = "assoc-rate-v1")
}
if (!is.null(cluster_info)) {
  .isg <- identical(xt$cluster_method, "glmm")
  results_json$cluster_analysis <- list(
    cluster_variable = xt$cluster_var, cluster_method = xt$cluster_method,
    engine = if (.isg) xt$glmm_engine else "geepack",
    gee_se_type = if (.isg) NA_character_ else xt$gee_se,
    estimand = xt$estimand, n_clusters = cluster_info$structure$K,
    cluster_size_min = cluster_info$structure$size_min,
    cluster_size_median = cluster_info$structure$size_median,
    cluster_size_max = cluster_info$structure$size_max,
    n_events = cluster_info$structure$n_events,
    n_non_events = cluster_info$structure$n_nonevents,
    converged = if (.isg) (is.finite(cluster_info$conv$code) && cluster_info$conv$code == 0 &&
                           cluster_info$conv$n_messages == 0)
                else isTRUE(cluster_info$gee$error_code == 0),
    singular = if (.isg) isTRUE(cluster_info$conv$singular) else NA,
    random_intercept_variance = if (.isg) cluster_info$het$variance else NA_real_,
    icc = if (.isg) cluster_info$het$icc else NA_real_,
    icc_ci_low = if (.isg) cluster_info$het$icc_low else NA_real_,
    icc_ci_high = if (.isg) cluster_info$het$icc_high else NA_real_,
    median_odds_ratio = if (.isg) cluster_info$het$mor else NA_real_,
    median_odds_ratio_ci_low = if (.isg) cluster_info$het$mor_low else NA_real_,
    median_odds_ratio_ci_high = if (.isg) cluster_info$het$mor_high else NA_real_,
    working_correlation_alpha = if (.isg) NA_real_ else cluster_info$gee$alpha_working,
    cluster_rows_removed = xt_prep$cluster_removed)
}
if (!is.null(ag)) results_json$exposure_type <- ag$route
if (ag_grouped) {
  for (.k in c("quantiles", "cutpoints", "trend_score_method", "model3_estimate", "model3_ci_low", "model3_ci_high", "model3_p", "trend_p_model3")) results_json[[.k]] <- NULL
  .m3 <- mp$effect_table[mp$effect_table$analysis_id == "model3" & !is.na(mp$effect_table$level) &
                         mp$effect_table$level %in% setdiff(ginfo$levels, ginfo$ref), ]
  .tr3 <- if (!is.null(mp$trend)) mp$trend[mp$trend$analysis_id == "model3", ] else NULL
  results_json$exposure_grouping <- list(
    route = ag$route, reference = ginfo$ref, levels = as.list(ginfo$levels),
    n_per_level = as.list(stats::setNames(as.integer(ginfo$n_unweighted[ginfo$levels]), ginfo$levels)),
    cuts = if (!is.null(ginfo$cuts)) as.list(ginfo$cuts) else NULL, cuts_closed = if (!is.null(ginfo$cuts)) ginfo$closed else NULL,
    order = if (length(ginfo$order)) as.list(ginfo$order) else NULL, missing_level = ginfo$missing_level,
    model3_contrasts = lapply(seq_len(nrow(.m3)), function(i) list(level = .m3$level[i], estimate = .m3$estimate[i],
                              ci_low = .m3$ci_low[i], ci_high = .m3$ci_high[i], p_value = .m3$p_value[i])),
    joint_p_model3 = mp$joint$joint_p[mp$joint$analysis_id == "model3"],
    trend_estimate_model3 = if (!is.null(.tr3) && nrow(.tr3)) .tr3$trend_estimate[1] else NULL,
    trend_p_model3 = if (!is.null(.tr3) && nrow(.tr3)) .tr3$trend_p[1] else NULL)
}
if (ag_grouped && !is.null(sg)) {
  results_json$exposure_grouping$subgroup_contrast <- list(level = sg$contrast$level, reference = sg$contrast$reference,
    p_interaction = as.list(stats::setNames(sg$interaction_tests$p_interaction, sg$interaction_tests$subgroup)),
    p_interaction_contrast = as.list(stats::setNames(sg$interaction_tests$p_interaction_contrast, sg$interaction_tests$subgroup)))
}
if (!is.null(subgroup_cuts)) {
  results_json$subgroup_cuts <- as.list(subgroup_cuts)
  results_json$subgroup_cut_columns <- as.list(subgroup_cut_cols)
}
if (!is.null(entry_info)) {
  results_json$delayed_entry <- list(
    entry_time_variable = entry_var, time_scale_label = time_scale_label, time_unit = time_unit,
    n_at_risk_first_event = entry_info$n_at_risk, first_event_time = entry_info$first_event_time)
}
if (!is.null(ni_info)) {
  results_json$ni_framing <- list(
    framing = ni_info$kind, margin = ni_info$margin, margin_lower = ni_info$margin_lower,
    direction = ni_info$direction, ci_level = ni_info$ci_level, estimate = ni_info$estimate,
    ci_low = ni_info$ci_low, ci_high = ni_info$ci_high, p_noninferiority = ni_info$p_noninferiority,
    p_tost = ni_info$p_tost, verdict = ni_info$verdict, margin_rationale = ni_info$rationale)
}
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.", prefix, prefix)

if (ag_grouped) { .ms_content_state$levels[[exposure]] <- as.list(ginfo$levels) } else if (!isTRUE(qinfo$skipped) && is.factor(qinfo$group)) { .ms_content_state$levels[[exposure]] <- as.list(levels(qinfo$group)) }
.ms_content_state$options$covars <- paste(unique(c(model1,model2,model3)),collapse=",")
ms_content_finish()
