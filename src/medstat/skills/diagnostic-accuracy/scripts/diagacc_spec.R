# diagacc_spec.R -- module-local spec.yaml reader (P2-diagnostic-accuracy.md
# section 8.2 / open_issue #1, route B: this module does NOT go through
# _shared/scripts/spec.R, because that reader's known_top/valid_models
# vocabulary is built around exposure/outcome/models and has no slot for a
# single score vs a single reference standard with a positive class and a
# direction; see the spec's open_issue #1 for the orchestrator-level
# alternative this file deliberately does not attempt to preempt).
# ASCII only on purpose: R on Windows with a non-UTF8 locale mangles UTF-8
# source.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.diagacc_ensure_yaml <- function() {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    message("diagacc_spec.R: package 'yaml' not found, installing from cloud.r-project.org ...")
    utils::install.packages("yaml", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("MS_MISSING_DEPENDENCY: package 'yaml' could not be installed.", call. = FALSE)
  }
}

# read_diagacc_spec(): parse spec.yaml's top-level `data:` and `diagacc:`
# block into a flat named list matching the CLI's own option names (so
# run_diagacc.R can treat "value from spec.yaml" and "value from --flag" the
# same way -- CLI flags win, per spec section 8.1's rule that CLI arguments
# override values already set in spec.yaml).
read_diagacc_spec <- function(path) {
  .diagacc_ensure_yaml()
  raw <- tryCatch(yaml::read_yaml(path), error = function(e) {
    stop(sprintf("MS_INVALID_SPEC: could not parse '%s' as YAML -- %s", path, conditionMessage(e)), call. = FALSE)
  })
  if (is.null(raw$diagacc) || !is.list(raw$diagacc)) {
    stop("MS_INVALID_SPEC: spec.yaml has no top-level 'diagacc:' block.", call. = FALSE)
  }
  d <- raw$diagacc
  out <- list(
    data = raw$data,
    score = d$score, score_label = d$score_label,
    reference = d$reference, positive_class = d$positive_class, direction = d$direction,
    cutpoint = d$cutpoint, cutpoint_source = d$cutpoint_source,
    cutpoints = if (!is.null(d$cutpoints)) as.numeric(unlist(d$cutpoints)) else NULL,
    compare_scores = d$compare_scores,
    pauc = if (!is.null(d$pauc)) as.numeric(unlist(d$pauc)) else NULL,
    pauc_focus = d$pauc_focus,
    prevalence_grid = if (!is.null(d$prevalence_grid)) as.numeric(unlist(d$prevalence_grid)) else NULL,
    ci_method = d$ci_method, conf_level = d$conf_level, boot_n = d$boot_n, seed = d$seed,
    labels = d$labels, internal_validation = d$internal_validation, indeterminate = d$indeterminate,
    subgroups = if (!is.null(d$subgroups)) as.character(unlist(d$subgroups)) else NULL,
    lang = d$lang %||% "en"
  )
  out
}

# spec_value(): CLI opt[[key]] wins over spec[[key]] wins over `default`. `opt`
# is the parsed CLI list (character strings); `spec` is read_diagacc_spec()'s
# output (already typed). Returns a character scalar (the CLI's native type)
# when opt has it, otherwise spec's own typed value, otherwise default -- the
# caller is responsible for any further as.numeric()/strsplit() coercion,
# mirroring run_rcs.R's own opt[[key]] %||% default idiom.
spec_value <- function(opt, spec, key, default = NULL) {
  if (!is.null(opt[[key]])) return(opt[[key]])
  if (!is.null(spec) && !is.null(spec[[key]])) return(spec[[key]])
  default
}
