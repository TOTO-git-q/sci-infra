#!/usr/bin/env Rscript
# run_mi.R -- one-command missing-data workup: a missingness description, a
# chained-equations multiple imputation with real convergence diagnostics, the
# complete-case versus multiple-imputation comparison table, an optional
# pattern-mixture delta sensitivity analysis, an MD-01..MD-16 guardrail report,
# Methods/Results drafts, and a reusable imputation object for downstream
# modules.
#
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# Usage (direct CLI):
#   Rscript run_mi.R --data d.csv --vars bmi,pir,crp,smoke \
#     --outcome sbp --outcome-type continuous --exposure bmi \
#     --covars age,sex,race --seed 4321 \
#     --weights WTMEC2YR --svy-strata SDMVSTRA --svy-psu SDMVPSU --outdir out/
#
# Usage (partly from a shared spec.yaml -- see --help for what the shared
# schema can and cannot express for this module):
#   Rscript run_mi.R --spec spec.yaml --vars bmi,pir --seed 4321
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
  source(file.path(here, "mi_core.R"))
  source(file.path(here, "mi_qc.R"))
  source(file.path(here, "mi_report.R"))
  library(mice)
  library(survival)
}))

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

# parse_kv_list(): "a=Label a;b=Label b" -> c(a="Label a", b="Label b").
# Same convention as assoc-workflow/baseline-table's --labels; the separator
# is matched only at the FIRST "=" so a label containing "=" is not truncated.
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

USAGE <- "
Missing-data workup: multiple imputation by chained equations (medstat / missing-data skill)

Required
  --data PATH             CSV (or .rds) with one row per participant
  --vars a,b,c            variables ALLOWED to be imputed. Explicit only: this engine never
                          expands 'every column with a missing value' for you
  --outcome NAME          outcome column (the status column when --outcome-type survival)
  --outcome-type TYPE     continuous | binary | count | survival
  --seed N                imputation seed (mandatory: it is stored inside the imputation
                          object, so a run can be reproduced from its own provenance)

Analysis model (the model both arms of the comparison table are fitted with)
  --exposure NAME         focal exposure; its row is the one quoted in the drafted text
  --covars a,b,c          adjustment variables that are not on the --vars list
  --survival-outcome time,status   time-to-event outcome; adds the event indicator and the
                          Nelson-Aalen cumulative hazard to the imputation model

Imputation
  --m N                   number of imputed datasets (default 20)
  --maxit N               iterations per chain (default 20)
  --method NAME           imputation method for NUMERIC targets (default pmm). Categorical
                          variables are routed automatically to logistic / polytomous /
                          proportional-odds regression and cannot be set here
  --aux a,b,c             auxiliary variables: predictors in the imputation model, excluded
                          from the analysis model
  --factor-vars a,b       numeric columns that are really categorical codes (e.g. race 1..4)
  --impute-outcome        also impute the outcome (default: records with a missing outcome
                          leave the analysis file before imputation)
  --bounds 'crp=0.05,60;alt=1,500'   plausible range for an imputed numeric variable

Complex survey design (all three or none)
  --weights NAME --svy-strata NAME --svy-psu NAME
  --nest true|false       PSU nested in strata (default true when a design is given)
  --domain 'age >= 20'    restrict the analysis population AFTER imputation, on the design
                          object (never by filtering the data frame first)
  --domain-label TEXT     reader-facing description of that restriction, e.g. 'adults aged 20
                          years and older'; used in the drafted Methods sentence instead of
                          the raw expression

Reporting
  --primary cc|mi         which arm the drafted text calls the primary analysis (default cc)
  --mi-threshold PCT      missingness above which QC recommends imputation (default 5)
  --pattern-figure auto|always|never   intersection figure policy (default auto: drawn when
                          there are 6 to 25 distinct missingness patterns)
  --density-figure auto|never          observed-vs-imputed distribution figure (default auto)
  --no-forest             skip the complete-case vs imputed forest figure
  --mnar-delta -1,-0.5,0,0.5,1   pattern-mixture delta sensitivity, in observed standard
                          deviations (default: not run)
  --mnar-target NAME      what the delta shifts: the outcome (default) or the exposure

QC override
  --force                 write the drafts even if a blocking rule triggered (recorded in
                          provenance/)

Input via spec.yaml
  --spec PATH             reads data / survey / exposure / outcome / models.model3 / output
                          from the shared spec schema. That schema has no missing-data block,
                          so --vars, --seed, --m, --maxit, --aux, --method, --primary and
                          --mnar-delta must still be given as CLI flags alongside --spec.
                          Any flag given on the command line overrides the spec.

Reader-facing labels (optional; raw column names are used unchanged when absent)
  --labels 'a=Label a;b=Label b'   display names used in the drafted text, the .md tables and
                          the figures. Every .csv/.json keeps the raw column names.
  --labels-file PATH      alternative: a CSV with columns 'variable,label'
  --var-labels ...        accepted spelling of --labels
  --level-labels 'a=1:Male,2:Female;b=1:Yes,2:No'   display text for the LEVELS of a
                          --factor-vars variable (e.g. numeric codes 1/2/3/4 read from
                          NHANES/CHARLS). Without this, a factor built from a numeric-coded
                          column prints its raw code ('Sex: 2') in every reader-facing table
                          and figure, because factor() has nothing else to name the level.
                          Every .csv/.json keeps the raw level codes either way.

Output
  --outdir PATH           output directory (default ./mi_output)
  --prefix TEXT           optional filename prefix (default: none)
  --lang en|cn|both       language of the drafted text (default en)
  --alpha A               significance level, also the CI width (default 0.05)
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force","impute-outcome","no-forest")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --aux VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --bounds VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --covars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --density-figure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --domain VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --domain-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --factor-vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --impute-outcome true|false  Explicit value; a bare switch means true.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --level-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --m VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --maxit VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mi-threshold VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mnar-delta VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mnar-target VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nest true|false  Explicit value; a bare switch means true.\n  --no-forest true|false  Explicit value; a bare switch means true.\n  --outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-type VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --pattern-figure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --primary VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --survival-outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-psu VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --svy-strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --var-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --vars VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --weights VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  # _shared/scripts/spec.R's spec_to_args() only knows the "rcs" and "assoc"
  # targets and validate_spec() rejects any unknown top-level key, so a
  # `missing:` block cannot be added to the shared schema from inside this
  # module (that file is read-only here). The translation below therefore
  # reads the SHARED keys only. See references/troubleshooting.md,
  # "spec.yaml coverage", for the fields that still need CLI flags.
  spec <- read_spec(opt_cli[["spec"]])
  sa <- list()
  data_path <- spec[["data"]]
  sd_dir <- attr(spec, "spec_dir")
  if (!is.null(sd_dir) && !grepl("^([A-Za-z]:[/\\\\]|/|\\\\)", data_path)) data_path <- file.path(sd_dir, data_path)
  sa[["data"]] <- data_path
  if (!is.null(spec[["exposure"]][["var"]])) sa[["exposure"]] <- spec[["exposure"]][["var"]]
  otype <- spec[["outcome"]][["type"]]
  sa[["outcome"]] <- spec[["outcome"]][["var"]]
  sa[["outcome-type"]] <- switch(otype, linear = "continuous", logistic = "binary",
                                 poisson = "count", cox = "survival", otype)
  if (identical(otype, "cox")) {
    sa[["survival-outcome"]] <- paste(spec[["outcome"]][["time"]], spec[["outcome"]][["var"]], sep = ",")
  }
  m3 <- spec[["models"]][["model3"]]
  cov3 <- if (is.list(m3) && !is.null(m3[["covars"]])) m3[["covars"]] else if (is.character(m3)) m3 else NULL
  if (!is.null(cov3) && length(cov3)) sa[["covars"]] <- paste(unlist(cov3), collapse = ",")
  sv <- spec[["survey"]]
  if (is.list(sv)) {
    if (!is.null(sv[["weights"]])) sa[["weights"]] <- sv[["weights"]]
    if (!is.null(sv[["strata"]]))  sa[["svy-strata"]] <- sv[["strata"]]
    if (!is.null(sv[["psu"]]))     sa[["svy-psu"]] <- sv[["psu"]]
    if (!is.null(sv[["nest"]]))    sa[["nest"]] <- as.character(sv[["nest"]])
  }
  ou <- spec[["output"]]
  if (is.list(ou)) {
    if (!is.null(ou[["outdir"]])) sa[["outdir"]] <- ou[["outdir"]]
    if (!is.null(ou[["prefix"]])) sa[["prefix"]] <- ou[["prefix"]]
    if (!is.null(ou[["lang"]]))   sa[["lang"]] <- ou[["lang"]]
    if (!is.null(ou[["seed"]]))   sa[["seed"]] <- as.character(ou[["seed"]])
  }
  opt <- utils::modifyList(sa, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

need <- c("data", "vars", "outcome", "outcome-type", "seed")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s",
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
bool_opt <- function(k, default) { if (is.null(opt[[k]])) return(default); tolower(opt[[k]]) %in% c("true", "1", "yes") }

outdir <- opt[["outdir"]] %||% "mi_output"
for (sub in c("tables", "figures", "draft", "qc", "objects", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}
prefix <- opt[["prefix"]] %||% ""
ms_run_start(outdir, prefix, module = "missing-data")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"missing-data",outdir,prefix)
# Default file names are exactly the ones the module specification lists
# (tables/missing_summary.csv, ...). --prefix prepends to the BASENAME only,
# so a prefixed run lands beside an unprefixed one in the same directories.
pfx <- function(name) {
  d <- dirname(name); b <- basename(name)
  if (nzchar(prefix)) b <- paste0(prefix, "_", b)
  if (identical(d, ".")) file.path(outdir, b) else file.path(outdir, d, b)
}
alpha <- num_opt("alpha", 0.05)
lang <- opt[["lang"]] %||% "en"
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ----------------------------------------------------------------- inputs ----
if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
# na.strings=c("NA","") because R's own write.csv(na=""), pandas' to_csv() and
# most Excel/SAS/Stata exports write a missing value as an EMPTY field, not
# the literal text "NA". Without this a blank-encoded missing value in a
# character column becomes a fourth category and is never seen as missing at
# all -- which in THIS module would silently under-count missingness in
# every table it produces.
dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
  utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

impute_vars <- csv_list(opt[["vars"]])
covars      <- csv_list(opt[["covars"]])
aux_vars    <- csv_list(opt[["aux"]])
factor_vars <- csv_list(opt[["factor-vars"]])
exposure    <- opt[["exposure"]]
outcome     <- opt[["outcome"]]
outcome_type <- opt[["outcome-type"]]
seed        <- as.integer(num_opt("seed", NA))
m           <- as.integer(num_opt("m", 20))
maxit       <- as.integer(num_opt("maxit", 20))
method      <- opt[["method"]] %||% "pmm"
primary     <- opt[["primary"]] %||% "cc"
mi_threshold <- num_opt("mi-threshold", 5)
pattern_mode <- opt[["pattern-figure"]] %||% "auto"
density_mode <- opt[["density-figure"]] %||% "auto"
draw_forest <- is.null(opt[["no-forest"]])
force       <- .ms_cli_bool(opt[["force"]])
impute_outcome <- .ms_cli_bool(opt[["impute-outcome"]])
domain_expr <- opt[["domain"]]
domain_label <- opt[["domain-label"]]

if (!primary %in% c("cc", "mi")) stop("MS_INVALID_PARAMETER: --primary must be 'cc' or 'mi'.", call. = FALSE)
if (m < 2) stop("MS_INVALID_PARAMETER: --m must be at least 2; Rubin's rules need between-imputation variance.", call. = FALSE)
if (!is.na(seed) && m < 5) {
  msg("      note: --m %d is below the value any published guidance supports; the default is 20.", m)
}

time_var <- NULL; status_var <- NULL
so <- csv_list(opt[["survival-outcome"]])
if (identical(outcome_type, "survival") || length(so)) {
  if (length(so) != 2) {
    stop("MS_INVALID_PARAMETER: a survival outcome needs --survival-outcome time,status.", call. = FALSE)
  }
  outcome_type <- "survival"; time_var <- so[1]; status_var <- so[2]; outcome <- so[2]
}

bounds <- list()
if (!is.null(opt[["bounds"]])) {
  bkv <- parse_kv_list(opt[["bounds"]])
  for (nm in names(bkv)) bounds[[nm]] <- as.numeric(strsplit(bkv[[nm]], ",", fixed = TRUE)[[1]])
}

n_label_flags <- sum(!vapply(list(opt[["labels"]], opt[["labels-file"]], opt[["var-labels"]]), is.null, logical(1)))
if (n_label_flags > 1) {
  stop("MS_INVALID_PARAMETER: pass only one of --labels / --var-labels / --labels-file.", call. = FALSE)
}
var_labels <- NULL
if (!is.null(opt[["labels"]] %||% opt[["var-labels"]])) {
  var_labels <- parse_kv_list(opt[["labels"]] %||% opt[["var-labels"]])
} else if (!is.null(opt[["labels-file"]])) {
  if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
  lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
  if (!all(c("variable", "label") %in% names(lf))) {
    stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
  }
  var_labels <- stats::setNames(as.character(lf$label), lf$variable)
}
level_labels <- parse_level_labels(opt[["level-labels"]])

weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
n_svy <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
if (n_svy > 0 && n_svy < 3) {
  stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given. A declared complex survey design must be complete (all three) or absent (all three).", call. = FALSE)
}
survey_mode <- n_svy == 3
svy_nest <- if (survey_mode) bool_opt("nest", TRUE) else TRUE

# Blank strings in a character column are a missing-value encoding that
# na.strings could not catch (a .rds input, for instance), never a genuine
# category -- caught here rather than becoming a level of its own and
# under-stating the missingness this module exists to quantify.
blank_cols <- character(0)
for (cn in unique(c(outcome, exposure, impute_vars, covars, aux_vars))) {
  if (!is.null(cn) && cn %in% names(dat) && is.character(dat[[cn]]) &&
      any(!is.na(dat[[cn]]) & !nzchar(dat[[cn]]))) blank_cols <- c(blank_cols, cn)
}
if (length(blank_cols)) {
  stop(sprintf("MS_BLANK_STRING_LEVEL: column(s) %s contain an empty-string value (\"\"), which this engine treats as a missing-value encoding, not a real category. Recode \"\" to NA before running.",
               paste(blank_cols, collapse = ", ")), call. = FALSE)
}

# ------------------------------------------------------------- 1. prepare ----
msg("[1/9] preparing the imputation model")
prep <- prep_mi_inputs(dat, outcome = outcome, outcome_type = outcome_type, exposure = exposure,
                       impute_vars = impute_vars, covars = covars, aux_vars = aux_vars,
                       time_var = time_var, status_var = status_var,
                       weights = weights, svy_strata = svy_strata, svy_psu = svy_psu,
                       method = method, impute_outcome = impute_outcome,
                       bounds = bounds, factor_vars = factor_vars)
msg("      n_total = %d ; analysed = %d (outcome missing: %d) ; complete cases = %d (%.1f%%)",
    prep$n_total, prep$n_analysis, prep$n_dropped_outcome, prep$n_cc, 100 * prep$n_cc / prep$n_analysis)
if (length(prep$no_missing_vars)) {
  msg("      note: %s had no missing values, so nothing was imputed for them.",
      paste(prep$no_missing_vars, collapse = ", "))
}

tmap <- term_display_map(prep, var_labels, level_labels)
ms_tab <- missing_summary_table(prep)
pat_tab <- missing_pattern_table(prep)
n_patterns <- attr(pat_tab, "n_patterns")
mech <- missingness_predictors(prep)

# ------------------------------------------------------------- 2. impute -----
msg("[2/9] imputing: m = %d, maxit = %d, seed = %d", m, maxit, seed)
t0 <- Sys.time()
imp <- run_mice(prep, m = m, maxit = maxit, seed = seed)
msg("      done in %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs")))

rhat <- ms_rhat(imp)
rhat <- rhat[rhat$variable %in% prep$imputable, , drop = FALSE]
if (nrow(rhat[!is.na(rhat$rhat), , drop = FALSE])) {
  msg("      largest between-chain Rhat = %.3f (threshold 1.05)", max(rhat$rhat, na.rm = TRUE))
}

# --------------------------------------------------- 3. design + both arms ---
msg("[3/9] fitting the analysis model in both arms")
cmp <- completed_datasets(imp, prep)
il <- mitools::imputationList(cmp)

designs <- NULL; cc_design <- NULL; domain_kept <- NULL; mi_order_ok <- TRUE
if (survey_mode) {
  # The design is built INSIDE each imputed dataset (an imputation list goes
  # into build_design(), never an averaged or stacked frame), and any
  # population restriction is a subset of that design object, never a
  # filtered data frame handed back to svydesign().
  #
  # WP-D2: records dropped for a missing outcome are NOT dropped from the
  # design. They ride along as design-only rows (weight/stratum/PSU, nothing
  # else) and are excluded from the analysis by the domain, in both arms; see
  # ms_design_frame() in mi_core.R for the reasoning and sources.
  designs <- build_mi_designs(cmp, prep, weights = weights, svy_strata = svy_strata,
                              svy_psu = svy_psu, svy_nest = svy_nest,
                              domain_expr = domain_expr, domain_label = domain_expr)
  if (!is.null(domain_expr)) {
    domain_kept <- attr(designs, "ms_domain_n_kept")
    msg("      domain '%s': %s records kept per imputation", domain_expr,
        paste(unique(domain_kept), collapse = "/"))
  }
  cc_design <- build_cc_design(prep, weights = weights, svy_strata = svy_strata,
                               svy_psu = svy_psu, svy_nest = svy_nest, domain_expr = domain_expr)
  aud <- audit_design(designs, original_data = prep$data_used)
  mi_order_ok <- identical(aud$checks$mi_order_check$status, "PASS")
} else {
  aud <- NULL
  if (!is.null(domain_expr)) {
    stop("MS_INVALID_PARAMETER: --domain is a survey-design subset operation and needs a declared design (--weights/--svy-strata/--svy-psu). Restrict the input data before running instead.", call. = FALSE)
  }
}

mi_fit <- fit_mi(imp, prep, designs = designs, alpha = alpha)
cc_fit_res <- fit_cc(prep, cc_design = cc_design, alpha = alpha)
cmp_tab <- build_cc_vs_mi(cc_fit_res, mi_fit, alpha = alpha)

focal_term <- if (!is.null(exposure)) {
  hit <- grep(sprintf("^%s", exposure), cmp_tab$term)
  if (length(hit)) cmp_tab$term[hit[1]] else cmp_tab$term[min(2, nrow(cmp_tab))]
} else cmp_tab$term[min(2, nrow(cmp_tab))]
focal_display <- exposure %||% focal_term

fmi_all <- mi_fit$pooled$fmi
fmi_max <- suppressWarnings(max(fmi_all, na.rm = TRUE))
m_needed <- if (is.finite(fmi_max)) ms_m_needed(fmi_max, m) else NA_integer_
msg("      max FMI = %s ; imputations suggested by the two-stage rule = %s ; used = %d",
    if (is.finite(fmi_max)) sprintf("%.3f", fmi_max) else "not estimable",
    if (is.finite(m_needed)) as.character(m_needed) else "not estimable", m)

# Overall multi-parameter Wald tests for categorical terms with >2 levels.
wald_tab <- NULL
if (!is.null(attr(mi_fit$link, "vcov"))) {
  multi <- character(0)
  for (v in prep$analysis_vars) {
    if (is.factor(prep$work[[v]]) && nlevels(droplevels(prep$work[[v]])) > 2) multi <- c(multi, v)
  }
  rows <- list()
  for (v in multi) {
    # B11b: exact level-name match (a prefix grep pulled in edu_years for edu).
    idx <- which(mi_fit$link$term %in% paste0(v, levels(droplevels(prep$work[[v]]))))
    if (length(idx) < 2) next
    w <- ms_mi_wald(mi_fit$link$estimate, attr(mi_fit$link, "vcov"), mi_fit$link$df, idx)
    rows[[v]] <- data.frame(variable = v, statistic = w$statistic, df1 = w$df1, df2 = w$df2,
                            p_value = w$p_value, df2_source = w$df2_source, stringsAsFactors = FALSE)
  }
  if (length(rows)) { wald_tab <- do.call(rbind, rows); rownames(wald_tab) <- NULL }
}

# ------------------------------------------------------------ 4. MNAR delta --
mnar_tab <- NULL
if (!is.null(opt[["mnar-delta"]]) && nzchar(opt[["mnar-delta"]])) {
  deltas <- as.numeric(csv_list(opt[["mnar-delta"]]))
  target <- opt[["mnar-target"]] %||% prep$outcome
  msg("[4/9] pattern-mixture delta sensitivity on %s: %s SD", target, paste(deltas, collapse = ", "))
  builder <- if (survey_mode) function(imp_d, prep_d) {
    cmp_d <- completed_datasets(imp_d, prep_d)
    build_mi_designs(cmp_d, prep_d, weights = weights, svy_strata = svy_strata,
                     svy_psu = svy_psu, svy_nest = svy_nest,
                     domain_expr = domain_expr, domain_label = domain_expr)
  } else NULL
  mnar_tab <- mnar_delta_analysis(prep, target = target, deltas = deltas, m = m, maxit = maxit,
                                  seed = seed, designs_builder = builder, alpha = alpha,
                                  focal_term = focal_term)
} else {
  msg("[4/9] pattern-mixture delta sensitivity not requested (--mnar-delta), skipping")
}

# ---------------------------------------------------------------- 5. draft ---
msg("[5/9] drafting Methods/Results")
res <- list(prep = prep, m = m, maxit = maxit, seed = seed, alpha = alpha,
            ci_pct = sprintf("%s%%", format(100 * (1 - alpha), trim = TRUE)),
            survey = survey_mode, df_complete = mi_fit$df_complete,
            effect_type = mi_fit$effect_type, ratio = mi_fit$ratio,
            missing_summary = ms_tab, n_patterns = n_patterns, mechanism = mech,
            rhat = rhat, mi = mi_fit, cc = cc_fit_res, cc_vs_mi = cmp_tab,
            focal_term = focal_term, focal_display = focal_display,
            primary = primary, mnar = mnar_tab, wald = wald_tab,
            domain_expr = domain_expr, domain_label = domain_label,
            domain_kept = domain_kept,
            var_labels = var_labels,
            upset_drawn = FALSE, density_drawn = FALSE)

# ----------------------------------------------------------- 6. figures ------
msg("[6/9] figures")
# save_plot() takes a FUNCTION, not an expression: an unevaluated promise is
# forced exactly once, so passing `print(p)` directly would draw into the PNG
# device and leave the PDF empty.
save_plot <- function(draw, base, width = 7, height = 5) {
  if(ms_content_p1_active()) {
    answer <- ms_content_native_pair(draw,
      pfx(file.path("figures",paste0(base,".png"))),pfx(file.path("figures",paste0(base,".pdf"))),
      width,height,"Observed and imputed distributions are compared as a diagnostic; no effect-null line applies.")
    vars <- attr(draw,"content_variables")
    if(!is.null(vars)) {
      stem <- paste0("figures/",if(nzchar(prefix)) paste0(prefix,"_") else "",base)
      .ms_content_state$plots[[stem]]$variables <- as.list(vars)
    }
    return(answer)
  }
  ok <- TRUE
  for (ext in c("png", "pdf")) {
    path <- pfx(file.path("figures", paste0(base, ".", ext)))
    if (ext == "png") grDevices::png(path, width = width, height = height, units = "in", res = 200)
    else grDevices::pdf(path, width = width, height = height)
    ok <- tryCatch({ draw(); TRUE },
                   error = function(e) { message("  figure '", base, "' failed: ", conditionMessage(e)); FALSE })
    grDevices::dev.off()
    if (!ok) { unlink(path); return(FALSE) }
  }
  TRUE
}
plot_data <- prep$data_used[, unique(c(prep$outcome_cols, prep$analysis_vars, prep$aux_vars)), drop = FALSE]
names(plot_data) <- if(ms_content_p1_active()) vapply(names(plot_data),ms_content_label,character(1)) else apply_var_labels(names(plot_data), var_labels)
invisible(save_plot(function() print(naniar::gg_miss_var(plot_data)), "missing_var"))

upset_wanted <- switch(pattern_mode,
                       always = TRUE, never = FALSE,
                       auto = is.finite(n_patterns) && n_patterns >= 6 && n_patterns <= 25,
                       stop("MS_INVALID_PARAMETER: --pattern-figure must be auto, always or never.", call. = FALSE))
if (upset_wanted) {
  # UpSetR emits three ggplot2 deprecation warnings from inside naniar; they
  # belong to that package, not to this run's data, and are silenced so they
  # cannot be mistaken for a problem with the analysis.
  res$upset_drawn <- suppressWarnings(save_plot(function() {
    if(ms_content_p1_active()) {
      display_missing <- naniar::as_shadow_upset(plot_data)
      names(display_missing) <- sub("_NA$"," missing",names(display_missing))
      print(UpSetR::upset(display_missing,order.by="freq"))
    } else print(naniar::gg_miss_upset(plot_data))
  },
                                                "missing_upset", width = 8, height = 5))
}
mi_convergence_display <- function(x) {
  g <- plot(x)
  if(!ms_content_p1_active()) return(g)
  update(g,main=NULL,sub=NULL,layout=c(2,sum(apply(!(is.nan(x$chainMean)|is.na(x$chainMean)),1,all))),
    par.strip.text=list(lines=2.2),
    strip=function(which.given,which.panel,factor.levels,...) {
      if(which.given==1) lattice::panel.rect(0,0,1,1,col="grey95",border="grey70")
      text <- ms_content_text(factor.levels[which.panel[which.given]])
      lattice::panel.text(x=.02,y=if(which.given==1).76 else .26,pos=4,lab=text,cex=.8)
    })
}
convergence_draw <- function() print(mi_convergence_display(imp))
# Same finite-chain selection used by mice::plot.mids, not all model variables.
convergence_observed <- if(length(dim(imp$chainMean))==3L) apply(!(is.nan(imp$chainMean)|is.na(imp$chainMean)),1,all) else logical()
attr(convergence_draw,"content_variables") <- names(convergence_observed)[convergence_observed]
invisible(save_plot(convergence_draw,"mi_convergence",width=if(ms_content_p1_active()) 8 else 7,
  height=if(ms_content_p1_active()) max(5,1.8*sum(convergence_observed)) else 6))
if (!identical(density_mode, "never")) {
  num_imputed <- prep$imputable[vapply(prep$imputable, function(v) is.numeric(prep$work[[v]]) && anyNA(prep$work[[v]]), logical(1))]
  if (length(num_imputed)) {
    res$density_drawn <- suppressWarnings(save_plot(function() print(if(ms_content_p1_active()) ms_content_lattice_labels(mice::densityplot(imp)) else mice::densityplot(imp)),
                                                    "mi_density", width = 7, height = 5))
  }
}

# effect_table.R schema view of the comparison, plus the two module-specific
# extension columns the spec asks for (fmi, n_imputations). Extra columns
# beyond the fixed schema are legal -- combine_effect_tables() takes their
# union -- so this does not need any change to the shared layer.
n_events <- NA_integer_
if (outcome_type %in% c("binary", "survival")) {
  ev <- prep$data_used[[if (outcome_type == "survival") status_var else outcome]]
  n_events <- as.integer(sum(ev %in% c(1, TRUE), na.rm = TRUE))
}
et <- new_effect_table()
et <- add_effect_rows(et, term = cmp_tab$term, analysis_id = "cca", effect_type = mi_fit$effect_type,
                      estimate = cmp_tab$cc_estimate, ci_low = cmp_tab$cc_ci_low, ci_high = cmp_tab$cc_ci_high,
                      ci_level = 1 - alpha, p_value = cmp_tab$cc_p_value,
                      n_unweighted = as.integer(cmp_tab$n_cc), n_events = n_events,
                      design_df = if (survey_mode) cc_fit_res$design_df else NA_real_,
                      weighted = survey_mode, test_name = attr(cc_fit_res$pooled, "test_name"),
                      model_spec_hash = NA_character_, notes = "complete-case arm", validate = FALSE)
et <- add_effect_rows(et, term = cmp_tab$term, analysis_id = "mi", effect_type = mi_fit$effect_type,
                      estimate = cmp_tab$mi_estimate, ci_low = cmp_tab$mi_ci_low, ci_high = cmp_tab$mi_ci_high,
                      ci_level = 1 - alpha, p_value = cmp_tab$mi_p_value,
                      n_unweighted = as.integer(cmp_tab$n_mi), n_events = n_events,
                      design_df = if (survey_mode) as.numeric(mi_fit$df_complete) else NA_real_,
                      weighted = survey_mode, test_name = attr(mi_fit$link, "test_name"),
                      model_spec_hash = NA_character_, notes = "multiple-imputation arm", validate = FALSE)
spec_hash <- mi_spec_hash(prep$impute_vars, prep$method, prep$predictor_matrix, m, maxit, seed)
et$model_spec_hash <- spec_hash
et$fmi <- c(rep(NA_real_, nrow(cmp_tab)), cmp_tab$fmi)
et$n_imputations <- c(rep(NA_integer_, nrow(cmp_tab)), rep(as.integer(m), nrow(cmp_tab)))
et_check <- validate_effect_table(et)

if (draw_forest) {
  fe <- et[!is.na(et$estimate) & et$term != "(Intercept)", , drop = FALSE]
  # forest.R's multi-method preset shows ONE N per model term shared across
  # panels (correct for its usual Model 1/2/3 use, where a differing N would
  # be an accidental sample change to flag) -- so feeding it this module's
  # true per-arm n_unweighted silently collapsed both arms onto the first
  # panel's number (audit F-01 / acceptance T1: the figure printed
  # complete-case n = 1,605 under BOTH series, contradicting the table, the
  # draft text and the figure's own footnote, all of which say 2,340 for
  # multiple imputation). Fixed at the call site (forest.R is read-only for
  # this module): each arm's true N goes into its panel label instead via
  # forest_panel_label() -- which forest.R renders verbatim as the legend
  # text and the panel's own column header -- and n_unweighted is set to NA
  # so the shared N column stays blank rather than showing a number that is
  # wrong for one of the two series. See tests/run_smoke_test.R section 11
  # for the regression check.
  fe$panel <- vapply(fe$analysis_id, forest_panel_label, character(1),
                     n_cc = cmp_tab$n_cc[1], n_mi = cmp_tab$n_mi[1])
  fe$n_unweighted <- NA_integer_
  fe$term <- display_terms(fe$term, tmap)
  ok <- tryCatch({
    # forest_plot() measures its own text on a graphics device, which makes R
    # open a default device and leave an empty Rplots.pdf in whatever
    # directory the run was launched from. A null PDF device, opened BEFORE
    # forest_plot() (not just before save_forest()), absorbs that.
    grDevices::pdf(NULL)
    on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    # n_unweighted is NA for every row now (see above), so forest.R's own
    # "N differs across panels" MS_NOTE has nothing to compare and will not
    # fire; suppressMessages() is kept as a harmless belt-and-suspenders in
    # case a future forest.R revision adds another note on this code path.
    fp <- suppressMessages(forest_plot(fe, preset = "multi-method", ratio = mi_fit$ratio,
                      effect_label = sprintf("%s (%s CI)", mi_fit$effect_type, res$ci_pct),
                      legend_name = "Missing-data approach",
                      title = "Complete-case versus multiply-imputed estimates",
                      footnote = sprintf("Same analysis model in both arms. The two arms deliberately have different sample sizes: complete-case n = %d, multiple imputation n = %d over %d imputed datasets. %s",
                                         cmp_tab$n_cc[1], cmp_tab$n_mi[1], m,
                                         if (survey_mode) "Both arms are design-weighted; the sample sizes are unweighted counts." else "Both arms are unweighted.")))
    save_forest(fp, pfx(file.path("figures", "cc_vs_mi_forest.png")))
    save_forest(fp, pfx(file.path("figures", "cc_vs_mi_forest.pdf")))
    grDevices::dev.off()
    on.exit()
    TRUE
  }, error = function(e) { message("  forest figure failed: ", conditionMessage(e)); FALSE })
  res$forest_drawn <- ok
}

# ---------------------------------------------------------------- 7. QC ------
methods_txt <- methods_en(res)
results_txt <- results_en(res)
legend_txt <- legend_en(res)

msg("[7/9] guardrail report (MD-01..MD-16)")
label_targets <- unique(c(prep$outcome_cols, prep$analysis_vars, prep$aux_vars))
checks <- run_qc(list(prep = prep, imp = imp, rhat = rhat, mi_link = mi_fit$link,
                      missing_summary = ms_tab, cc_vs_mi = cmp_tab, m_needed = m_needed, m = m,
                      mi_threshold = mi_threshold, primary = primary, survey = survey_mode,
                      mi_order_ok = mi_order_ok, alpha = alpha,
                      pattern_info = list(n_patterns = n_patterns, upset_drawn = res$upset_drawn, mode = pattern_mode),
                      density_drawn = res$density_drawn,
                      draft_text = c(methods_txt, results_txt),
                      var_labels = var_labels, label_targets = label_targets,
                      level_labels = level_labels))
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- drafts withheld" else "")

# ------------------------------------------------------------ 8. writing -----
msg("[8/9] tables, diagnostics, drafts")

wt_note <- if (survey_mode)
  "Both arms are design-weighted (sampling weights, stratification and clustering); every sample size shown is an unweighted record count." else
  "This analysis is unweighted: both the estimates and the sample sizes are unweighted."

ms_disp <- data.frame(
  Variable = apply_var_labels(ms_tab$variable, var_labels),
  Role = tools::toTitleCase(ms_tab$role),
  `Missing (n)` = ms_tab$n_missing,
  `Missing (%)` = round(ms_tab$pct_missing, 1),
  `Imputation method` = method_display(ms_tab$imputation_method),
  `Predictor in the imputation model` = ifelse(ms_tab$used_as_predictor, "yes", "no"),
  check.names = FALSE, stringsAsFactors = FALSE)
utils::write.csv(ms_tab, pfx(file.path("tables", "missing_summary.csv")), row.names = FALSE)
render_md_table(ms_disp, title = "Table 1. Missing values by variable",
                footnote = sprintf("Among the %d analysed participants. Auxiliary variables predict the imputations but never enter the analysis model; when they are themselves incomplete they are imputed too, because an incomplete predictor cannot be used. %s",
                                   prep$n_analysis, wt_note),
                path = pfx(file.path("tables", "missing_summary.md")))

pat_disp <- pat_tab
names(pat_disp) <- apply_var_labels(names(pat_disp), var_labels)
utils::write.csv(pat_tab, pfx(file.path("tables", "missing_pattern.csv")), row.names = FALSE)
render_md_table(pat_disp, title = "Table 2. Missingness patterns",
                footnote = sprintf("1 = observed, 0 = missing. %d distinct pattern(s) found%s.",
                                   n_patterns,
                                   if (isTRUE(attr(pat_tab, "truncated")))
                                     sprintf("; the %d most frequent are shown and the rest are collapsed into the final row, because a grid of more than 25 patterns is not readable",
                                             attr(pat_tab, "n_patterns_shown")) else ""),
                path = pfx(file.path("tables", "missing_pattern.md")))

mp_disp <- mech$table
if (nrow(mp_disp)) {
  mp_disp <- data.frame(
    `Incomplete variable` = apply_var_labels(mp_disp$missing_variable, var_labels),
    Predictor = display_terms(mp_disp$predictor, tmap),
    `Odds of being missing` = round(exp(mp_disp$log_odds), 3),
    P = vapply(mp_disp$p_value, format_p, character(1)),
    check.names = FALSE, stringsAsFactors = FALSE)
}
utils::write.csv(mech$table, pfx(file.path("tables", "missingness_predictors.csv")), row.names = FALSE)
render_md_table(mp_disp, title = "Table 3. Predictors of missingness",
                footnote = sprintf("Odds of being missing, per unit of each fully observed analysis variable (unweighted logistic regression). Little's test of the hypothesis that data are missing completely at random: %s. That test can reject complete randomness; it cannot establish that data are missing at random.",
                                   if (is.finite(mech$mcar$p_value))
                                     sprintf("statistic %.1f on %.0f df, %s", mech$mcar$statistic, mech$mcar$df, fmt_p(mech$mcar$p_value))
                                   else mech$mcar$note),
                path = pfx(file.path("tables", "missingness_predictors.md")))
if (!is.null(mech$compare)) {
  utils::write.csv(mech$compare, pfx(file.path("tables", "missingness_group_comparison.csv")), row.names = FALSE)
}

utils::write.csv(cmp_tab, pfx(file.path("tables", "cc_vs_mi.csv")), row.names = FALSE)
# The .csv keeps every term including the intercept (a downstream program may
# want it); the rendered table drops the intercept, which is not an effect
# estimate and is never reported as one.
cmp_disp_src <- cmp_tab[cmp_tab$term != "(Intercept)", , drop = FALSE]
cc_disp <- with(cmp_disp_src, data.frame(
  Term = display_terms(term, tmap),
  `Complete case` = sprintf("%.3f (%s)", cc_estimate, fmt_ci_v(cc_ci_low, cc_ci_high, digits = 3)),
  `P (complete case)` = vapply(cc_p_value, format_p, character(1)),
  `Multiple imputation` = sprintf("%.3f (%s)", mi_estimate, fmt_ci_v(mi_ci_low, mi_ci_high, digits = 3)),
  `P (imputed)` = vapply(mi_p_value, format_p, character(1)),
  FMI = ifelse(is.na(fmi), "--", sprintf("%.1f%%", 100 * fmi)),
  `Change vs effect size (%)` = ifelse(is.na(relative_change_pct), "--", sprintf("%.1f", relative_change_pct)),
  `Same direction` = ifelse(is.na(direction_consistent), "--", ifelse(direction_consistent, "yes", "NO")),
  `Same significance` = ifelse(is.na(significance_consistent), "--", ifelse(significance_consistent, "yes", "NO")),
  check.names = FALSE, stringsAsFactors = FALSE))
render_md_table(cc_disp, title = sprintf("Table 4. Complete-case versus multiple-imputation estimates (%s)", mi_fit$effect_type),
                footnote = sprintf("Complete-case n = %d; multiple imputation n = %d over %d imputed datasets with %d iterations each. Identical analysis model in both arms. FMI is the fraction of missing information. 'Change vs effect size' is the shift from the complete-case to the imputed estimate expressed as a percentage of the complete-case effect size (its distance from the null), so it stays interpretable for a term whose estimate sits close to the null. %s",
                                   cmp_tab$n_cc[1], cmp_tab$n_mi[1], m, maxit, wt_note),
                path = pfx(file.path("tables", "cc_vs_mi.md")))
ms_flow_effects(et, prep$n_total, "participants (not imputed rows)")
utils::write.csv(et, pfx(file.path("tables", "cc_vs_mi_effect_table.csv")), row.names = FALSE)

if (!is.null(mnar_tab)) {
  utils::write.csv(mnar_tab, pfx(file.path("tables", "mnar_delta.csv")), row.names = FALSE)
  mn_disp <- data.frame(
    `Delta (SD)` = mnar_tab$delta_sd,
    `Delta (raw units)` = round(mnar_tab$delta_raw, 3),
    `Marginal mean of the shifted variable` = round(mnar_tab$marginal_mean, 3),
    Estimate = sprintf("%.3f (%s)", mnar_tab$estimate, fmt_ci_v(mnar_tab$ci_low, mnar_tab$ci_high, digits = 3)),
    P = vapply(mnar_tab$p_value, format_p, character(1)),
    `Change vs MAR %` = round(mnar_tab$relative_change_pct, 1),
    `Significance flipped` = ifelse(mnar_tab$flips_significance, "YES", "no"),
    check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(mn_disp, title = sprintf("Table 5. Pattern-mixture delta sensitivity (%s)",
                                           apply_var_labels(unique(mnar_tab$target)[1], var_labels)),
                  footnote = sprintf("Imputed values of the shifted variable were displaced by delta observed standard deviations (1 SD = %.3f). The estimate shown is for %s. %s",
                                     attr(mnar_tab, "sd_target"), apply_var_labels(focal_display, var_labels),
                                     if (is.na(attr(mnar_tab, "tipping_point"))) "Statistical significance did not change anywhere in the range examined."
                                     else sprintf("Statistical significance changed at a shift of %g SD.", attr(mnar_tab, "tipping_point"))),
                  path = pfx(file.path("tables", "mnar_delta.md")))
}

# Diagnostics: convergence, FMI, m adequacy, logged events, the df comparison.
diag_rows <- data.frame(Variable = apply_var_labels(rhat$variable, var_labels),
                        Rhat = round(rhat$rhat, 3),
                        `Effective sample size` = round(rhat$ess_bulk, 1),
                        Iterations = rhat$n_iterations, Chains = rhat$n_chains,
                        check.names = FALSE, stringsAsFactors = FALSE)
utils::write.csv(rhat, pfx(file.path("qc", "mi_diagnostics.csv")), row.names = FALSE)

diag_md <- c("# Imputation diagnostics", "",
             sprintf("Imputations: %d. Iterations per chain: %d. Seed: %d. Specification fingerprint: %s.",
                     m, maxit, seed, spec_hash),
             "",
             "## Convergence (between-chain potential scale reduction factor of the chain means)", "",
             render_md_table(diag_rows, footnote = "Computed from the imputation chain means with posterior::rhat(). Values below 1.05 are conventionally read as converged; a variable with nothing missing has no chain and shows as --."),
             "",
             "## Fraction of missing information and the number of imputations", "",
             sprintf("- Largest fraction of missing information across model terms: %s",
                     if (is.finite(fmi_max)) sprintf("%.3f", fmi_max) else "not estimable"),
             sprintf("- Imputations used: %d. The two-stage rule (5%% coefficient of variation on the standard error) calls for about %s.",
                     m, if (is.finite(m_needed)) as.character(m_needed) else "no more than that"),
             "- m is never raised automatically: doing so mid-run would make two runs of the same specification produce different numbers.",
             "")
if (survey_mode) {
  dfu <- mi_fit$link$df; dfi <- attr(mi_fit$link, "df_default_inf")
  diag_md <- c(diag_md, "## Degrees of freedom used to combine the imputations", "",
               sprintf("- Design degrees of freedom (used as the complete-data df): %.0f", as.numeric(mi_fit$df_complete)),
               sprintf("- Barnard-Rubin df actually reported: %.1f to %.1f", min(dfu), max(dfu)),
               sprintf("- What the unguarded default would have reported: %.1f to %.0f, giving confidence intervals about %.1f%% too narrow.",
                       min(dfi), max(dfi), 100 * (1 - mean(stats::qt(1 - alpha / 2, dfi) / stats::qt(1 - alpha / 2, dfu)))),
               "")
}
if (!is.null(wald_tab)) {
  wd <- data.frame(Variable = apply_var_labels(wald_tab$variable, var_labels),
                   `F` = round(wald_tab$statistic, 3),
                   `df (numerator)` = wald_tab$df1, `df (denominator)` = round(wald_tab$df2, 1),
                   P = vapply(wald_tab$p_value, format_p, character(1)),
                   `Source of the denominator df` = wald_tab$df2_source,
                   check.names = FALSE, stringsAsFactors = FALSE)
  diag_md <- c(diag_md, "## Overall tests for categorical variables with more than two levels", "",
               render_md_table(wd, footnote = "Multi-parameter Wald test on the pooled estimates. There is no multivariate pooled degrees-of-freedom formula for this setting, so the denominator df is the smallest Barnard-Rubin value among the coefficients tested -- the conservative choice, stated in the drafted Methods text."),
               "")
}
le <- imp$loggedEvents
diag_md <- c(diag_md, "## Events logged by the imputation engine", "",
             if (is.null(le) || !nrow(le)) "None: no predictor was dropped automatically." else
               render_md_table(utils::head(le, 50), footnote = "Predictors the engine removed on its own, usually because of collinearity, a constant column, or too few observations in a category."),
             "")
if (!is.null(aud)) {
  diag_md <- c(diag_md, "## Survey design audit", "", render_audit_md(aud), "")
}
if (prep$n_weights_floored > 0) {
  diag_md <- c(diag_md, sprintf("Note: %d record(s) had a non-positive sampling weight. The log-weight predictor uses %.6g for those records (half the smallest positive weight); their weight in the analysis itself is unchanged.",
                                prep$n_weights_floored, prep$weight_floor), "")
}
if (!et_check$ok) {
  diag_md <- c(diag_md, "## Effect-table validation", "",
               paste("-", et_check$errors), "")
}
writeLines(enc2utf8(diag_md), pfx(file.path("qc", "mi_diagnostics.md")), useBytes = TRUE)

writeLines(enc2utf8(render_qc_md(checks, force = force)), pfx(file.path("qc", "warnings.md")), useBytes = TRUE)
utils::write.csv(checks, pfx(file.path("qc", "warnings.csv")), row.names = FALSE)

withheld <- c("# Draft withheld", "",
              "A blocking guardrail rule triggered (see qc/warnings.md) and --force was not given.",
              "Fix the underlying issue, or re-run with --force once you have decided to proceed anyway.")
if (blocked) {
  writeLines(enc2utf8(withheld), pfx(file.path("draft", "methods.md")), useBytes = TRUE)
  writeLines(enc2utf8(withheld), pfx(file.path("draft", "results.md")), useBytes = TRUE)
} else {
  md <- c("# Methods (draft)", "",
          "Numbers below come from the fitted models. Edit the wording freely, but re-run rather than retype if an estimate changes.",
          "", methods_txt)
  if (lang %in% c("cn", "both")) md <- c(md, "", methods_cn(res))
  writeLines(enc2utf8(md), pfx(file.path("draft", "methods.md")), useBytes = TRUE)
  rd <- c("# Results (draft)", "", results_txt, "", "## Figure legends", "", legend_txt)
  if (lang %in% c("cn", "both")) rd <- c(rd, "", results_cn(res))
  writeLines(enc2utf8(rd), pfx(file.path("draft", "results.md")), useBytes = TRUE)
}

# ------------------------------------------------- 9. objects + provenance ---
msg("[9/9] imputation object and provenance")

# The downstream contract. A module that consumes this object must NOT
# impute again: two imputations of the same data are two different analyses,
# and a figure from one next to a table from the other is exactly what
# model_spec_hash exists to make detectable.
obj <- list(
  mids = imp,
  imputation_list = il,
  m = as.integer(m), maxit = as.integer(maxit), seed = as.integer(seed),
  method = prep$method, predictor_matrix = prep$predictor_matrix,
  imputed_vars = prep$impute_vars,
  analysis_vars = prep$analysis_vars,
  outcome = prep$outcome, outcome_type = outcome_type,
  time_var = time_var, status_var = status_var,
  design_vars = list(weights = weights, strata = svy_strata, psu = svy_psu, nest = svy_nest),
  aux_vars = aux_vars,
  cc_flag_col = MS_CC_COL,
  fmi = stats::setNames(mi_fit$pooled$fmi, mi_fit$pooled$term),
  df_complete = if (survey_mode) as.numeric(mi_fit$df_complete) else NA_real_,
  rhat = rhat,
  domain_expr = domain_expr,
  model_spec_hash = spec_hash,
  contract_version = "1.0")
saveRDS(obj, pfx(file.path("objects", "imputations.rds")))

utils::capture.output(print(utils::sessionInfo()), file = pfx(file.path("provenance", "session_info.txt")))

.sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
.lst <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .sq, character(1)), collapse = ", "))
spec_used <- c(
  "# Replayable specification for this run of the missing-data module.",
  "# This file is valid --spec input. It does NOT carry the missing-data",
  "# settings as data, because the shared spec schema has no block for them;",
  "# they are listed as comments at the end, ready to paste onto the command",
  "# line alongside --spec (a CLI flag always overrides a spec value).",
  sprintf("data: %s", .sq(normalizePath(opt[["data"]], mustWork = FALSE))),
  if (!is.null(exposure)) sprintf("exposure: {var: %s}", .sq(exposure)),
  sprintf("outcome: {var: %s, type: %s%s}", .sq(outcome),
          .sq(switch(outcome_type, continuous = "linear", binary = "logistic", count = "poisson", survival = "cox")),
          if (!is.null(time_var)) sprintf(", time: %s", .sq(time_var)) else ""),
  if (length(covars)) c("models:", sprintf("  model3: {covars: %s}", .lst(covars))),
  if (survey_mode) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}",
                           .sq(weights), .sq(svy_strata), .sq(svy_psu), if (svy_nest) "true" else "false") else "survey: {}",
  sprintf("output: {outdir: %s, lang: %s, seed: %d}", .sq(outdir), .sq(lang), as.integer(seed)),
  "",
  # The missing-data settings are written as YAML COMMENTS, not as a
  # `missing:` mapping. _shared/scripts/spec.R's validate_spec() rejects any
  # top-level key outside its whitelist, so a real `missing:` block would make
  # this very file unusable as `--spec` input -- a provenance file that cannot
  # be fed back is worse than one that is honest about its coverage. As
  # comments the file stays valid for `--spec`, and the flags below are the
  # exact ones to re-supply on the command line alongside it.
  "# --- missing-data settings for this run -------------------------------",
  "# Re-supply these as CLI flags alongside --spec; the shared spec schema",
  "# has no missing-data block, so they are recorded here as comments only.",
  sprintf("#   --vars %s", paste(impute_vars, collapse = ",")),
  if (length(aux_vars)) sprintf("#   --aux %s", paste(aux_vars, collapse = ",")),
  if (length(factor_vars)) sprintf("#   --factor-vars %s", paste(factor_vars, collapse = ",")),
  if (!is.null(opt[["level-labels"]])) sprintf("#   --level-labels '%s'", opt[["level-labels"]]),
  sprintf("#   --m %d --maxit %d --seed %d", m, maxit, as.integer(seed)),
  sprintf("#   --method %s --primary %s --mi-threshold %g --pattern-figure %s",
          method, primary, mi_threshold, pattern_mode),
  if (impute_outcome) "#   --impute-outcome",
  if (!is.null(domain_expr)) sprintf("#   --domain '%s'", domain_expr),
  if (!is.null(domain_label)) sprintf("#   --domain-label '%s'", domain_label),
  if (!is.null(mnar_tab)) sprintf("#   --mnar-delta %s --mnar-target %s",
                                  paste(mnar_tab$delta_sd, collapse = ","), unique(mnar_tab$target)[1]),
  sprintf("# model_spec_hash: %s", spec_hash),
  sprintf("# force_override_used: %s  (audit trail only -- --force is a CLI-only flag)", force))
writeLines(spec_used, pfx(file.path("provenance", "spec_used.yaml")))

results_json <- list(
  n_total = prep$n_total, n_analysed = prep$n_analysis, n_dropped_missing_outcome = prep$n_dropped_outcome,
  n_complete_case = prep$n_cc, pct_complete_case = 100 * prep$n_cc / prep$n_analysis,
  n_patterns = n_patterns, imputed_vars = prep$impute_vars,
  m = m, maxit = maxit, seed = seed, method = method,
  max_rhat = if (any(!is.na(rhat$rhat))) max(rhat$rhat, na.rm = TRUE) else NA_real_,
  max_fmi = if (is.finite(fmi_max)) fmi_max else NA_real_, m_needed = m_needed,
  survey_weighted = survey_mode, df_complete = if (survey_mode) as.numeric(mi_fit$df_complete) else NA_real_,
  effect_type = mi_fit$effect_type, focal_term = focal_term,
  cc_estimate = cmp_tab$cc_estimate[match(focal_term, cmp_tab$term)],
  mi_estimate = cmp_tab$mi_estimate[match(focal_term, cmp_tab$term)],
  cc_p = cmp_tab$cc_p_value[match(focal_term, cmp_tab$term)],
  mi_p = cmp_tab$mi_p_value[match(focal_term, cmp_tab$term)],
  fmi_focal = cmp_tab$fmi[match(focal_term, cmp_tab$term)],
  direction_consistent = cmp_tab$direction_consistent[match(focal_term, cmp_tab$term)],
  significance_consistent = cmp_tab$significance_consistent[match(focal_term, cmp_tab$term)],
  mnar_run = !is.null(mnar_tab),
  mnar_tipping_point = if (is.null(mnar_tab)) NA_real_ else attr(mnar_tab, "tipping_point"),
  primary = primary, model_spec_hash = spec_hash,
  qc_triggered = n_trig, qc_blocking_triggered = n_block, draft_blocked = blocked, force_override = force)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
             pfx("mi_results.json"))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read qc/warnings.md first, then tables/cc_vs_mi.md and draft/results.md.")

ms_content_finish()
