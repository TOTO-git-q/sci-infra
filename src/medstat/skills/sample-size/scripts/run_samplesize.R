#!/usr/bin/env Rscript
# run_samplesize.R -- one-command sample size / power calculation, dispatched
# by study design. Wraps verified engines only (pwr, gsDesign, TrialSize,
# presize, pmsampsize/pmvalsampsize -- see scripts/samplesize_engines.R's own
# header and references/formulas.md for what was cross-validated and how).
#
# Usage:
#   Rscript run_samplesize.R --design mean_2sample --mean1 0 --mean2 0.5 \
#     --sd 1 --alpha 0.05 --power 0.8 --dropout 0.1 --outdir out/
#
# Run with --help for the full option list, or see SKILL.md for one example
# per design.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(here, "samplesize_engines.R"))
  source(file.path(here, "samplesize_engines_designs.R"))
  source(file.path(here, "samplesize_qc.R"))
  source(file.path(here, "samplesize_report.R"))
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

csv_num <- function(s) if (is.null(s) || !nzchar(s)) NULL else as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])

# parse_kv_numeric("parameters=30;cstatistic=0.78;lpnormal=-0.5,0.5") -> a
# named list, each value numeric (a vector when it contains a comma) unless
# it fails to parse as numeric, in which case it is kept as a character
# scalar (this is how --pm-args passes `type` through unchanged). Same
# pair/kv separator convention as assoc-workflow's run_assoc.R::
# parse_kv_list() (';' between pairs, first '=' inside a pair), extended here
# to also coerce numerics because pmsampsize/pmvalsampsize's own argument
# names are numeric almost throughout.
parse_kv_numeric <- function(s) {
  if (is.null(s) || !nzchar(s)) return(list())
  parts <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  out <- list()
  for (p in parts) {
    j <- regexpr("=", p, fixed = TRUE)
    if (j < 0) stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' as key=value in --pm-args.", p), call. = FALSE)
    k <- trimws(substr(p, 1, j - 1)); v <- trimws(substr(p, j + 1, nchar(p)))
    if (grepl(",", v, fixed = TRUE)) {
      nv <- suppressWarnings(as.numeric(strsplit(v, ",", fixed = TRUE)[[1]]))
      out[[k]] <- if (!any(is.na(nv))) nv else strsplit(v, ",", fixed = TRUE)[[1]]
    } else {
      nv <- suppressWarnings(as.numeric(v))
      out[[k]] <- if (!is.na(nv)) nv else v
    }
  }
  out
}

DESIGNS <- c("mean_2sample", "mean_paired", "mean_1sample", "mean_2sample_ni",
             "prop_2sample", "prop_1sample", "prop_2sample_ni", "prop_paired_mcnemar",
             "anova", "correlation", "chisq_gof", "chisq_assoc",
             "survival_logrank",
             "diagnostic_sens", "diagnostic_spec", "diagnostic_auc",
             "prediction_model", "prediction_model_validation",
             "mean_2sample_equiv", "prop_2sample_equiv", "cluster_mean", "cluster_prop",
             "repeated_measures", "survival_ni")

USAGE <- sprintf("
Sample size / power calculation (medstat / sample-size skill)

Required
  --design NAME           one of:
                           %s

Common (apply to most designs; a design that ignores one says so)
  --alpha A               significance level (default 0.05)
  --power P               target power, 1-beta (default 0.8)
  --sided two|one         default two
  --ratio R               allocation ratio, group2/group1 (default 1); used by
                          mean_2sample, prop_2sample, mean_2sample_ni,
                          prop_2sample_ni (as k), survival_logrank
  --dropout D             inflate the reported total N by 1/(1-D) for
                          anticipated loss to follow-up/non-response (default
                          none -- the reported N is analysable participants,
                          see the SS-01 guardrail note if omitted)
  --scenarios             write a planning sensitivity table under qc/ by varying
                          --power +-0.05 around the given value; it is not a
                          manuscript table (alpha/power designs only; see SKILL.md)
  --labels MAP            optional reader labels: outcome=...;group1=...;group2=...;
                          assumption_source=...;target_difference_rationale=...
  --outcome-label TEXT    optional primary-outcome label (overrides --labels outcome)
  --group1-label TEXT     optional first-arm label (overrides --labels group1)
  --group2-label TEXT     optional second-arm label (overrides --labels group2)
  --assumption-source TEXT optional source for the key clinical assumption
  --target-difference-rationale TEXT optional rationale for the target difference

Design-specific flags
  mean_2sample             --mean1 --mean2 --sd (or --sd1 --sd2)
  mean_paired               --mean-diff --sd-diff (or --sd1 --sd2 --corr)
  mean_1sample               --mean --mu0 --sd
  mean_2sample_ni            --sigma --margin --delta (assumed true diff, default 0)
                             H0: mu1 - mu2 <= margin (group 1 = test arm; margin < 0 = NI,
                             margin > 0 = superiority); --delta must exceed --margin
  prop_2sample                --p1 --p2
  prop_1sample                  --p --p0
  prop_2sample_ni                 --p1 --p2 --margin (signed)
                                  H0: p1 - p2 <= margin (--p1 = test arm; margin < 0 = NI,
                                  margin > 0 = superiority); p1 - p2 must exceed --margin.
                                  --alpha is ONE-sided for both NI designs (0.025 is conventional)
  prop_paired_mcnemar               --p10 --p01 (discordant-pair proportions; ignores --sided, McNemar has no direction)
  anova                               --k --f (or --means 'm1,m2,..' --sd) (ignores --sided, the F test is omnibus)
  correlation                           --r
  chisq_gof                               --props-null 'p1,p2,..' --props-alt 'p1,p2,..' (ignores --sided, chi-square is omnibus)
  chisq_assoc                               --w --rows --cols (ignores --sided, chi-square is omnibus)
  survival_logrank                            --hr --event-prob (optional; events always computed)
  diagnostic_sens/spec/auc                      --sens|--spec|--auc --prevalence (ignores --sided, precision-based, not a hypothesis test)
                                                 --conf-width (default 0.1) --conf-level (default 0.95)
  prediction_model                                --pm-args 'type=b;parameters=30;cstatistic=0.78;prevalence=0.2' (ignores --sided)
                                                   (keys are pmsampsize's own argument names, passed through as-is)
  prediction_model_validation                     --pm-args 'type=b;prevalence=0.2;cstatistic=0.78;cslope=1;oe=1;lpnormal=-0.5,0.5;cstatci=0.1' (ignores --sided)
                                                   (keys are pmvalsampsize's own argument names)
  mean_2sample_equiv                              --delta (symmetric equivalence margin, > 0; --margin is accepted as an alias) --sd
                                                   --true-diff (assumed true difference mu1 - mu2, default 0) --margin-rationale TEXT (mandatory)
                                                   two one-sided tests (TOST); --alpha is the ONE-sided level of each test (0.05 = 90 CI);
                                                   H0: |mu1 - mu2| >= delta (ignores --sided)
  prop_2sample_equiv                              --p1 --p2 --delta (symmetric margin on p1 - p2; --margin alias) --margin-rationale TEXT (mandatory)
                                                   TOST with the unpooled Wald variance; --alpha is the ONE-sided level of each test
  cluster_mean                                    --mean1 --mean2 --sd (or --sd1 --sd2) --icc and EXACTLY ONE of --cluster-size M
                                                   (solve for clusters per arm) or --n-clusters K (clusters per arm available; solve for
                                                   cluster size, --ratio 1 only); optional --cv-cluster CV (coefficient of variation of cluster size)
  cluster_prop                                    --p1 --p2 --icc and --cluster-size or --n-clusters (as cluster_mean) [--cv-cluster]
  repeated_measures                               --diff (between-arm difference in the mean of the follow-ups) --sd --rho
                                                   --n-post K (follow-up measurements, default 1) --n-baseline T (baseline measurements
                                                   used as ANCOVA covariate, default 1, 0 = none); Frison-Pocock compound-symmetry model
  survival_ni                                     --margin (hazard-ratio margin, e.g. 1.3) --hr (assumed true HR, default 1) --event-prob
                                                   --margin-rationale TEXT (mandatory); H0: HR >= margin; --alpha is ONE-sided (0.025 conventional)

Output
  --outdir PATH           output directory (default ./samplesize_output)
  --prefix TEXT           filename prefix (default 'ss')
", paste(DESIGNS, collapse = ", "))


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
  if (!is.null(opt[["spec"]]) && is.na(suppressWarnings(as.numeric(opt[["spec"]])))) {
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
  for (key in c("force","scenarios")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (!is.null(opt[["data"]])) stop("MS_UNSUPPORTED_OPTION: sample-size accepts design assumptions, not participant data; use --spec for flat assumptions.", call. = FALSE)
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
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
  if (length(map)) opt[["labels"]] <- paste(names(map), map, sep="=", collapse=";")
  opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --assumption-source VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --auc VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cluster-size VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cols VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --conf-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --conf-width VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --corr VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cv-cluster VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  Recognized but unsupported for design-only calculations; use --spec.\n  --delta VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --design VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --diff VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dropout VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-prob VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --f VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --group1-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --group2-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hr VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --icc VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --k VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --margin VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --margin-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean-diff VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --means VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mu0 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-baseline VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-clusters VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-post VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --p VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --p0 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --p01 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --p1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --p10 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --p2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --pm-args VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --power VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prevalence VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --props-alt VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --props-null VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --r VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ratio VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rho VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --rows VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --scenarios true|false  Explicit value; a bare switch means true.\n  --sd VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd-diff VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sens VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sided VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sigma VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH|NUMBER  Flat YAML assumptions; legacy numeric diagnostic specificity is preserved.\n  --target-difference-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --true-diff VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --w VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

if (is.null(opt[["design"]])) {
  cat(USAGE)
  stop("MS_INVALID_PARAMETER: missing required argument --design.", call. = FALSE)
}
design <- opt[["design"]]
if (!design %in% DESIGNS) {
  stop(sprintf("MS_INVALID_PARAMETER: --design '%s' is not recognised. Valid values: %s.",
               design, paste(DESIGNS, collapse = ", ")), call. = FALSE)
}

num_opt <- function(k, default = NULL) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
chr_opt <- function(k, default = NULL) if (is.null(opt[[k]])) default else opt[[k]]

alpha <- num_opt("alpha", 0.05)
power <- num_opt("power", 0.8)
sided <- chr_opt("sided", "two")
ratio <- num_opt("ratio", 1)
dropout <- num_opt("dropout", NULL)
if (!is.null(dropout) && !is.na(dropout) && (dropout < 0 || dropout >= 1)) {
  stop("MS_INVALID_PARAMETER: --dropout must be in [0, 1).", call. = FALSE)
}
scenarios <- .ms_cli_bool(opt[["scenarios"]])
parse_labels <- function(s) {
  out <- list()
  if (is.null(s) || !nzchar(trimws(s))) return(out)
  parts <- strsplit(s, ";", fixed = TRUE)[[1]]
  allowed <- c("outcome", "group1", "group2", "assumption_source", "target_difference_rationale")
  for (part in parts) {
    pos <- regexpr("=", part, fixed = TRUE)
    if (pos < 1) stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' in --labels as key=value.", part), call. = FALSE)
    key <- trimws(substr(part, 1, pos - 1))
    value <- trimws(substr(part, pos + 1, nchar(part)))
    if (!key %in% allowed) stop(sprintf("MS_INVALID_PARAMETER: --labels key '%s' is not recognised.", key), call. = FALSE)
    if (nzchar(value)) out[[key]] <- value
  }
  out
}
labels <- parse_labels(opt[["labels"]])
label_flags <- c(outcome = "outcome-label", group1 = "group1-label", group2 = "group2-label",
                 assumption_source = "assumption-source", target_difference_rationale = "target-difference-rationale")
for (key in names(label_flags)) {
  value <- opt[[label_flags[[key]]]]
  if (!is.null(value) && nzchar(trimws(value))) labels[[key]] <- value
}

outdir <- opt[["outdir"]] %||% "samplesize_output"
prefix <- opt[["prefix"]] %||% "ss"
ms_run_start(outdir, prefix, module = "sample-size")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"sample-size",outdir,prefix)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# effect_from_convention: TRUE when the effect size was entered directly as a
# standardised number (anova's --f without --means/--sd; chisq_assoc's --w,
# which this design always takes directly) -- feeds SS-02.
effect_from_convention <- FALSE

# ------------------------------------------------------------ dispatch ----
# run_design(power_): rebuild the full engine call at a given power (the
# main run uses `power`; --scenarios reuses this at power +- 0.05 so the
# scenario table is never a second, independently-written formula).
run_design <- function(power_) {
  switch(design,
    mean_2sample = ss_mean_2sample(
      mean1 = num_opt("mean1"), mean2 = num_opt("mean2"),
      sd = num_opt("sd"), sd1 = num_opt("sd1"), sd2 = num_opt("sd2"),
      alpha = alpha, power = power_, sided = sided, ratio = ratio),

    mean_paired = ss_mean_paired(
      mean_diff = num_opt("mean-diff"), sd_diff = num_opt("sd-diff"),
      sd1 = num_opt("sd1"), sd2 = num_opt("sd2"), corr = num_opt("corr"),
      alpha = alpha, power = power_, sided = sided),

    mean_1sample = ss_mean_1sample(
      mean = num_opt("mean"), mu0 = num_opt("mu0"), sd = num_opt("sd"),
      alpha = alpha, power = power_, sided = sided),

    mean_2sample_ni = ss_mean_2sample_ni(
      sigma = num_opt("sigma"), margin = num_opt("margin"), delta = num_opt("delta", 0),
      k = ratio, alpha = alpha, power = power_),

    prop_2sample = ss_prop_2sample(
      p1 = num_opt("p1"), p2 = num_opt("p2"), alpha = alpha, power = power_, sided = sided, ratio = ratio),

    prop_1sample = ss_prop_1sample(
      p = num_opt("p"), p0 = num_opt("p0"), alpha = alpha, power = power_, sided = sided),

    prop_2sample_ni = ss_prop_2sample_ni(
      p1 = num_opt("p1"), p2 = num_opt("p2"), margin = num_opt("margin"), k = ratio,
      alpha = alpha, power = power_),

    prop_paired_mcnemar = ss_prop_paired_mcnemar(
      p10 = num_opt("p10"), p01 = num_opt("p01"), alpha = alpha, power = power_),

    anova = ss_anova(
      k = as.integer(num_opt("k")), f = num_opt("f"),
      means = csv_num(opt[["means"]]), sd = num_opt("sd"),
      alpha = alpha, power = power_),

    correlation = ss_correlation(
      r = num_opt("r"), alpha = alpha, power = power_, sided = sided),

    chisq_gof = ss_chisq_gof(
      props_null = csv_num(opt[["props-null"]]), props_alt = csv_num(opt[["props-alt"]]),
      alpha = alpha, power = power_),

    chisq_assoc = ss_chisq_assoc(
      w = num_opt("w"), rows = as.integer(num_opt("rows")), cols = as.integer(num_opt("cols")),
      alpha = alpha, power = power_),

    survival_logrank = ss_survival_logrank(
      hr = num_opt("hr"), alpha = alpha, power = power_, sided = sided, ratio = ratio,
      event_prob = num_opt("event-prob")),

    diagnostic_sens = ss_diagnostic_sens(
      sens = num_opt("sens"), prevalence = num_opt("prevalence"),
      conf_width = num_opt("conf-width", 0.1), conf_level = num_opt("conf-level", 0.95)),

    diagnostic_spec = ss_diagnostic_spec(
      spec = num_opt("spec"), prevalence = num_opt("prevalence"),
      conf_width = num_opt("conf-width", 0.1), conf_level = num_opt("conf-level", 0.95)),

    diagnostic_auc = ss_diagnostic_auc(
      auc = num_opt("auc"), prevalence = num_opt("prevalence"),
      conf_width = num_opt("conf-width", 0.1), conf_level = num_opt("conf-level", 0.95)),

    prediction_model = do.call(ss_prediction_model, parse_kv_numeric(opt[["pm-args"]])),

    prediction_model_validation = do.call(ss_prediction_model_validation, parse_kv_numeric(opt[["pm-args"]])),

    mean_2sample_equiv = ss_mean_2sample_equiv(
      delta = equiv_delta, sd = num_opt("sd"), true_diff = num_opt("true-diff", 0),
      alpha = alpha, power = power_, ratio = ratio, margin_rationale = margin_rationale),

    prop_2sample_equiv = ss_prop_2sample_equiv(
      p1 = num_opt("p1"), p2 = num_opt("p2"), delta = equiv_delta,
      alpha = alpha, power = power_, ratio = ratio, margin_rationale = margin_rationale),

    cluster_mean = ss_cluster_mean(
      mean1 = num_opt("mean1"), mean2 = num_opt("mean2"),
      sd = num_opt("sd"), sd1 = num_opt("sd1"), sd2 = num_opt("sd2"),
      alpha = alpha, power = power_, sided = sided, ratio = ratio, icc = num_opt("icc"),
      cluster_size = num_opt("cluster-size"), n_clusters = num_opt("n-clusters"),
      cv_cluster = num_opt("cv-cluster", 0)),

    cluster_prop = ss_cluster_prop(
      p1 = num_opt("p1"), p2 = num_opt("p2"),
      alpha = alpha, power = power_, sided = sided, ratio = ratio, icc = num_opt("icc"),
      cluster_size = num_opt("cluster-size"), n_clusters = num_opt("n-clusters"),
      cv_cluster = num_opt("cv-cluster", 0)),

    repeated_measures = ss_repeated_measures(
      diff = num_opt("diff"), sd = num_opt("sd"), rho = num_opt("rho"),
      n_post = num_opt("n-post", 1), n_baseline = num_opt("n-baseline", 1),
      alpha = alpha, power = power_, sided = sided, ratio = ratio),

    survival_ni = ss_survival_ni(
      hr = num_opt("hr", 1), margin = num_opt("margin"), alpha = alpha, power = power_, ratio = ratio,
      event_prob = num_opt("event-prob"), margin_rationale = margin_rationale),

    stop(sprintf("MS_UNKNOWN_MODULE: no engine wired for design '%s'.", design), call. = FALSE)
  )
}

need_check <- list(
  mean_2sample = c("mean1", "mean2"), mean_paired = c("mean-diff"), mean_1sample = c("mean", "mu0", "sd"),
  mean_2sample_ni = c("sigma", "margin"), prop_2sample = c("p1", "p2"), prop_1sample = c("p", "p0"),
  prop_2sample_ni = c("p1", "p2", "margin"), prop_paired_mcnemar = c("p10", "p01"),
  anova = c("k"), correlation = c("r"), chisq_gof = c("props-null", "props-alt"),
  chisq_assoc = c("w", "rows", "cols"), survival_logrank = c("hr"),
  diagnostic_sens = c("sens", "prevalence"), diagnostic_spec = c("spec", "prevalence"),
  diagnostic_auc = c("auc", "prevalence"), prediction_model = c("pm-args"),
  prediction_model_validation = c("pm-args"),
  mean_2sample_equiv = c("sd"), prop_2sample_equiv = c("p1", "p2"),
  cluster_mean = c("mean1", "mean2", "icc"), cluster_prop = c("p1", "p2", "icc"),
  repeated_measures = c("diff", "sd", "rho"), survival_ni = c("margin"))
missing_req <- need_check[[design]][!need_check[[design]] %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  stop(sprintf("MS_INVALID_PARAMETER: --design %s requires %s.", design,
               paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}
if (identical(design, "anova") && is.null(opt[["f"]]) && (is.null(opt[["means"]]) || is.null(opt[["sd"]]))) {
  cat(USAGE)
  stop("MS_INVALID_PARAMETER: --design anova requires either --f, or both --means and --sd.", call. = FALSE)
}
# New equivalence designs: the margin is --delta (alias --margin); the NI-style
# --margin means something else for the original designs and is untouched there.
equiv_delta <- NULL
if (design %in% c("mean_2sample_equiv", "prop_2sample_equiv")) {
  d_opt <- num_opt("delta"); m_opt <- num_opt("margin")
  if (is.null(d_opt) && is.null(m_opt)) {
    cat(USAGE)
    stop(sprintf("MS_INVALID_PARAMETER: --design %s requires --delta (the symmetric equivalence margin; --margin is accepted as an alias).", design), call. = FALSE)
  }
  if (!is.null(d_opt) && !is.null(m_opt) && !isTRUE(all.equal(d_opt, m_opt)))
    stop("MS_INVALID_PARAMETER: --delta and --margin were both given with different values; they are aliases for the same equivalence margin.", call. = FALSE)
  equiv_delta <- if (!is.null(d_opt)) d_opt else m_opt
}
margin_rationale <- chr_opt("margin-rationale", NULL)
effect_from_convention <- (identical(design, "anova") && !is.null(opt[["f"]])) || identical(design, "chisq_assoc")

msg("[1/4] design = %s", design)
# `res`'s n1/n2/n_total are always the ANALYSABLE (pre-dropout) numbers.
# Dropout inflation is display-only (recruit_n() below) and never touches
# `events` -- the number of events a survival test needs does not change
# with attrition, only how many participants must be enrolled to observe
# that many does.
res <- run_design(power)
recruit_n <- function(n) if (is.null(dropout) || is.na(dropout) || dropout <= 0 || is.na(n)) NA_integer_ else .ceil1(n / (1 - dropout))
# n1_recruit and n2_recruit are each ceil()'d independently (each arm's own
# recruitment target), so their sum does not always equal recruit_n(n_total)
# computed independently from the (also already-ceilinged) n_total -- e.g.
# n1=n2=463, dropout=0.1 -> n1_recruit=n2_recruit=515 but
# recruit_n(926)=1029, not 1030. This is the same
# ceil-the-components-then-sum defect as ss_diagnostic_auc()'s n1+n2 (see
# samplesize_engines.R): whenever n1/n2 are genuine additive components of
# n_total (true for every two-arm design, and for diagnostic_auc's
# disease-status split, but NOT for a paired design's n1==n2==n_total or
# anova's per-group n1 with n_total = n1*k), n_total_recruit is DEFINED as
# n1_recruit + n2_recruit so the printed components always sum to the
# printed total; otherwise it falls back to recruit_n(n_total) directly.
n1_recruit <- recruit_n(res$n1); n2_recruit <- recruit_n(res$n2)
n1_n2_are_total_components <- !is.na(res$n1) && !is.na(res$n2) && !is.na(res$n_total) && (res$n1 + res$n2) == res$n_total
n_total_recruit <- if (n1_n2_are_total_components && !is.na(n1_recruit) && !is.na(n2_recruit)) {
  n1_recruit + n2_recruit
} else recruit_n(res$n_total)
msg("      %s", .n_phrase(res, dropout = dropout))

qc_alpha_power_designs <- c("mean_2sample", "mean_paired", "mean_1sample", "mean_2sample_ni",
                            "prop_2sample", "prop_1sample", "prop_2sample_ni", "prop_paired_mcnemar",
                            "anova", "correlation", "chisq_gof", "chisq_assoc", "survival_logrank",
                            SS_NEW_DESIGNS)
qc_ctx <- list(design = design, dropout = dropout,
               effect_from_convention = effect_from_convention,
               event_prob = num_opt("event-prob"), ratio = if (design %in% c("mean_2sample", "prop_2sample", "mean_2sample_ni", "prop_2sample_ni", "survival_logrank", SS_NEW_DESIGNS)) ratio else NA,
               power = if (design %in% qc_alpha_power_designs) power else NA,
               alpha = if (design %in% qc_alpha_power_designs) alpha else NA,
               res = res)
checks <- run_qc_ss(qc_ctx)
msg("[2/4] guardrail report (%s..%s)", checks$id[1], utils::tail(checks$id, 1))
n_trig <- sum(checks$triggered)
msg("      %d/%d advisory rule(s) triggered", n_trig, nrow(checks))

msg("[3/4] tables and Methods draft")
effect_value_disp <- if (is.numeric(res$effect$value)) round(res$effect$value, 4) else as.character(res$effect$value)
audit_tbl <- data.frame(
  design = res$design, family = res$family,
  n1 = res$n1, n2 = res$n2, n_total = res$n_total, events = res$events,
  n1_recruit = n1_recruit, n2_recruit = n2_recruit, n_total_recruit = n_total_recruit,
  effect_name = res$effect$name, effect_value = effect_value_disp,
  alpha = res$alpha, power = res$power, sided = res$sided %||% NA, ratio = res$ratio,
  dropout = dropout %||% NA, engine = res$engine, stringsAsFactors = FALSE)
if (!is.null(res$extra)) audit_tbl <- cbind(audit_tbl, as.data.frame(res$extra, stringsAsFactors = FALSE))
# The CSV remains an audit/machine artifact; the Markdown table is a labelled,
# publication-ready assumption matrix with no schema headers or engine string.
ms_flow_counts(1L, 1L, "design", unit = "design scenarios (no observed participant data)")
utils::write.csv(audit_tbl, file.path(outdir, "tables", paste0(prefix, "_sample_size.csv")), row.names = FALSE)
pub_tbl <- publication_sample_size_table(res, dropout = dropout, labels = labels)
render_md_table(pub_tbl, title = "Sample size calculation assumptions and planned enrollment",
                footnote = sprintf("Reference: %s", res$citation),
                path = file.path(outdir, "tables", paste0(prefix, "_sample_size.md")))

if (!is.null(res$results_table)) {
  rt <- as.data.frame(res$results_table)
  rt <- cbind(Criteria = rownames(res$results_table), rt)
  utils::write.csv(rt, file.path(outdir, "tables", paste0(prefix, "_criteria_detail.csv")), row.names = FALSE)
  render_md_table(rt, title = "Criteria detail (pmsampsize/pmvalsampsize)",
                  footnote = "One row per Riley et al. criterion; 'Final'/'Final SS' is the maximum (the binding constraint).",
                  path = file.path(outdir, "tables", paste0(prefix, "_criteria_detail.md")))
}

if (scenarios) {
  if (!design %in% qc_alpha_power_designs) {
    msg("      --scenarios ignored: '%s' is not an alpha/power design (diagnostic_*/prediction_* use confidence width instead).", design)
  } else {
    p_cons <- min(0.99, power + 0.05); p_opt <- max(0.5, power - 0.05)
    res_cons <- run_design(p_cons); res_base <- res; res_opt <- run_design(p_opt)
    scen_tbl <- data.frame(
      scenario = c("conservative (higher power target)", "base (as specified)", "optimistic (lower power target)"),
      power = c(p_cons, power, p_opt),
      n1 = c(res_cons$n1, res_base$n1, res_opt$n1), n2 = c(res_cons$n2, res_base$n2, res_opt$n2),
      n_total = c(res_cons$n_total, res_base$n_total, res_opt$n_total),
      n_total_recruit = c(recruit_n(res_cons$n_total), recruit_n(res_base$n_total), recruit_n(res_opt$n_total)),
      events = c(res_cons$events, res_base$events, res_opt$events), stringsAsFactors = FALSE)
    utils::write.csv(scen_tbl, file.path(outdir, "qc", paste0(prefix, "_scenarios.csv")), row.names = FALSE)
    render_md_table(scen_tbl, title = "Planning sensitivity analysis (not for manuscript table)",
                    footnote = "Planning sensitivity artifact: same design and effect-size assumptions throughout; only the target power varies (+-0.05 around the base value), each solved with the SAME engine call as the base case -- never a separate formula.",
                    path = file.path(outdir, "qc", paste0(prefix, "_scenarios.md")))
  }
}

methods_txt <- draft_methods_en(res, dropout = dropout, labels = labels)
writeLines(enc2utf8(c(sprintf("# Sample size draft -- %s", prefix), "", "## Methods", "", methods_txt)),
           file.path(outdir, "draft", paste0(prefix, "_methods.md")), useBytes = TRUE)

writeLines(enc2utf8(render_qc_md_ss(checks)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks, file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

msg("[4/4] provenance")
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
table_provenance <- c(sprintf("Calculation engine: %s", res$engine))
if (!is.null(res$provenance_note) && nzchar(res$provenance_note)) {
  table_provenance <- c(table_provenance, res$provenance_note)
}
writeLines(table_provenance, file.path(outdir, "provenance", paste0(prefix, "_table_provenance.txt")))
cmd_used <- c(sprintf("# Command used (replay by copying this line back onto Rscript run_samplesize.R):"),
              paste(shQuote(argv), collapse = " "))
writeLines(cmd_used, file.path(outdir, "provenance", paste0(prefix, "_command_used.txt")))

results_json <- list(design = res$design, n1 = res$n1, n2 = res$n2, n_total = res$n_total,
                     n1_recruit = n1_recruit, n2_recruit = n2_recruit, n_total_recruit = n_total_recruit,
                     events = res$events, effect_name = res$effect$name, effect_value = res$effect$value,
                     alpha = res$alpha, power = res$power, sided = res$sided, ratio = res$ratio,
                     dropout = dropout, engine = res$engine, qc_triggered = n_trig)
if (!is.null(res$extra)) results_json <- c(results_json, res$extra)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read tables/%s_sample_size.md for the number, draft/%s_methods.md for the Methods sentence.", prefix, prefix)

ms_content_finish()
