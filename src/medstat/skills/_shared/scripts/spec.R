# spec.R -- unified analysis-spec (spec.yaml) reader and CLI-argument translator.
#
# read_spec(path)             parse + validate a spec.yaml, return a "medstat_spec" list.
# spec_to_args(spec, module)  translate a validated spec into a CLI argument vector for
#                             one module's Rscript entry point (e.g. run_rcs.R).
#
# Design principle (see ../docs/spec_schema.md): one spec drives multiple modules, so the
# covariate set and the design object are structurally identical across every artefact that
# module produces. This file is the shared translation layer; it never fits a model itself.
#
# Error codes: MS_FILE_NOT_FOUND, MS_YAML_PARSE_ERROR, MS_INVALID_SPEC, MS_UNKNOWN_MODULE.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# Extract the covariate name vector from a models$modelN entry, which may be
# EITHER of two forms that both appear in the wild:
#   - the plain array form from research/landscape/ROADMAP.md sec 4.4:
#       model2: [age, sex, race]
#   - the mapping form from research/phase2/P0-assoc-workflow.md sec 7 (also
#     what AW-06's QC rule requires, since it needs a place to hang
#     `rationale`):
#       model2: {covars: [age, sex, race], rationale: "Tier 2: ..."}
# Returns NULL for a NULL/empty entry, otherwise a character vector.
.ms_spec_model_covars <- function(val) {
  if (is.null(val)) return(NULL)
  if (.ms_is_model_mapping(val)) return(val[["covars"]])
  val
}

# TRUE if `val` is the {covars: [...], rationale: ...} mapping form (has a
# "covars" name), as opposed to a bad mixed-type list like [age, 3] (which
# also is.list()-TRUE after YAML parsing but has no names) -- validate_spec()
# needs to tell these apart to give each one the right error message.
.ms_is_model_mapping <- function(val) {
  is.list(val) && !is.data.frame(val) && !is.null(names(val)) && "covars" %in% names(val)
}

.ensure_yaml <- function() {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    message("spec.R: package 'yaml' not found, installing from cloud.r-project.org ...")
    utils::install.packages("yaml", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("MS_MISSING_DEPENDENCY: package 'yaml' could not be installed.", call. = FALSE)
  }
}

# ---------------------------------------------------------------- read_spec ----

#' Read and validate a spec.yaml file.
#'
#' @param path path to the YAML file.
#' @return a list of class "medstat_spec". Relative paths inside the spec (currently just
#'   `data`) are NOT resolved here -- callers get back exactly what was written, plus an
#'   attribute "spec_dir" (the directory the spec file lives in) so a caller can resolve
#'   `data` relative to the spec rather than the working directory if it wants to.
read_spec <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("MS_FILE_NOT_FOUND: %s", path), call. = FALSE)
  }
  .ensure_yaml()
  spec <- tryCatch(
    yaml::read_yaml(path),
    error = function(e) {
      stop(sprintf("MS_YAML_PARSE_ERROR: %s (%s)", path, conditionMessage(e)), call. = FALSE)
    })
  if (!is.list(spec)) {
    stop(sprintf("MS_YAML_PARSE_ERROR: %s did not parse to a mapping (top-level YAML must be key: value pairs).", path),
         call. = FALSE)
  }
  spec <- validate_spec(spec)
  attr(spec, "spec_dir") <- dirname(normalizePath(path, mustWork = FALSE))
  attr(spec, "spec_path") <- normalizePath(path, mustWork = FALSE)
  class(spec) <- c("medstat_spec", class(spec))
  spec
}

# ------------------------------------------------------------- validate_spec ----

#' Validate a parsed spec list. Called by read_spec(); exported separately so callers that
#' already have a list (e.g. built programmatically, not from a file) can validate it too.
#'
#' @return the spec, unchanged, if valid. Throws MS_INVALID_SPEC otherwise.
validate_spec <- function(spec) {
  errs <- character(0)

  chr1 <- function(x) is.character(x) && length(x) == 1 && nzchar(x)

  if (!chr1(spec[["data"]])) {
    errs <- c(errs, "top-level 'data' must be a single non-empty string (path to a CSV or .rds file).")
  }

  exposure <- spec[["exposure"]]
  if (!is.list(exposure) || !chr1(exposure[["var"]])) {
    errs <- c(errs, "'exposure.var' must be a single non-empty string.")
  }
  if (!is.null(exposure[["type"]]) && !exposure[["type"]] %in% c("continuous", "categorical")) {
    errs <- c(errs, "'exposure.type' must be 'continuous' or 'categorical' if given.")
  }

  outcome <- spec[["outcome"]]
  valid_models <- c("cox", "logistic", "linear", "poisson")
  if (!is.list(outcome) || !chr1(outcome[["var"]])) {
    errs <- c(errs, "'outcome.var' must be a single non-empty string.")
  }
  if (!is.list(outcome) || !chr1(outcome[["type"]]) || !outcome[["type"]] %in% valid_models) {
    errs <- c(errs, sprintf("'outcome.type' must be one of: %s.", paste(valid_models, collapse = ", ")))
  } else if (identical(outcome[["type"]], "cox") && !chr1(outcome[["time"]])) {
    errs <- c(errs, "'outcome.time' is required when outcome.type == 'cox'.")
  }

  models <- spec[["models"]]
  if (!is.null(models)) {
    if (!is.list(models)) {
      errs <- c(errs, "'models' must be a mapping with keys model1/model2/model3.")
    } else {
      for (key in intersect(names(models), c("model1", "model2", "model3"))) {
        val <- models[[key]]
        if (.ms_is_model_mapping(val)) {
          # Mapping form, P0-assoc-workflow.md sec 7: {covars: [...], rationale: "..."}.
          # This is the form AW-06's QC rule needs (it checks for a rationale per
          # model tier), and the form ROADMAP sec 4.4's own worked example (sec 7's
          # "shared spec.yaml", quoting ROADMAP verbatim per that report) actually uses.
          cv <- val[["covars"]]
          if (!is.null(cv) && !is.character(cv) && length(cv) > 0) {
            errs <- c(errs, sprintf("'models.%s.covars' must be a list of covariate name strings (got %s).",
                                     key, class(cv)[1]))
          }
          rat <- val[["rationale"]]
          if (!is.null(rat) && !chr1(rat)) {
            errs <- c(errs, sprintf("'models.%s.rationale' must be a single non-empty string if given.", key))
          }
          unknown_mk <- setdiff(names(val), c("covars", "rationale"))
          if (length(unknown_mk)) {
            errs <- c(errs, sprintf("'models.%s' (mapping form) has unknown key(s): %s -- expected 'covars' and optionally 'rationale'.",
                                     key, paste(unknown_mk, collapse = ", ")))
          }
        } else if (!is.null(val) && !is.character(val) && length(val) > 0) {
          # Only two malformed shapes are actually distinguishable from a valid
          # covariate list after YAML parsing: a numeric/logical scalar
          # (`model2: 3`) and a mixed-type list (`model2: [age, 3]`). A bare
          # single-word scalar (`model2: age`) is NOT distinguishable from the
          # single-covariate array form (`model2: [age]`) -- both parse to an
          # identical length-1 character vector, so that specific typo cannot be
          # caught here; do not claim broader coverage than this (see
          # docs/spec_schema.md rule 5 for the same caveat spelled out for readers).
          errs <- c(errs, sprintf(
            "'models.%s' must be a list of covariate name strings, or a mapping {covars: [...], rationale: ...} (got %s, all list elements must be strings).",
            key, class(val)[1]))
        }
      }
    }
  }

  survey <- spec[["survey"]]
  if (!is.null(survey) && !is.list(survey)) {
    errs <- c(errs, "'survey' must be a mapping (weights/strata/psu/cycles/nest).")
  }

  for (fld in c("subgroups", "mediators", "sensitivity")) {
    val <- spec[[fld]]
    if (!is.null(val) && !is.character(val)) {
      errs <- c(errs, sprintf("'%s' must be a list of strings if given.", fld))
    }
  }

  # -- unknown-key whitelist ------------------------------------------------
  # A silently-ignored typo in a sub-key is worse than a rejected one: e.g.
  # survey$weight (singular) instead of survey$weights silently produces an
  # unweighted analysis with no error anywhere in the pipeline. Closest-match
  # hinting (.ms_key_hint) turns the rejection into a useful message instead
  # of just "unknown key".
  known_top <- c("data", "id", "survey", "exposure", "outcome", "models",
                 "subgroups", "mediators", "sensitivity", "rcs", "output")
  errs <- c(errs, .ms_unknown_key_errs("", spec, known_top))
  if (is.list(survey)) {
    errs <- c(errs, .ms_unknown_key_errs("survey.", survey, c("weights", "strata", "psu", "cycles", "nest")))
  }
  if (is.list(exposure)) {
    errs <- c(errs, .ms_unknown_key_errs("exposure.", exposure, c("var", "type", "transform", "quantiles", "ref")))
  }
  if (is.list(outcome)) {
    errs <- c(errs, .ms_unknown_key_errs("outcome.", outcome, c("var", "type", "time", "event")))
  }
  rcs_fld <- spec[["rcs"]]
  if (is.list(rcs_fld)) {
    errs <- c(errs, .ms_unknown_key_errs("rcs.", rcs_fld, c("knots", "knot_values", "trunc", "threshold", "boot")))
  }
  output_fld <- spec[["output"]]
  if (is.list(output_fld)) {
    errs <- c(errs, .ms_unknown_key_errs("output.", output_fld, c("outdir", "prefix", "lang", "seed")))
  }

  if (length(errs)) {
    stop(sprintf("MS_INVALID_SPEC: %s", paste(errs, collapse = " | ")), call. = FALSE)
  }
  spec
}

# Returns one error string per unknown name in `obj` (a named list), each
# with a closest-match suggestion when one is plausible. `prefix` (e.g.
# "survey.") is prepended to the key name in the message so a nested typo
# reads as "unknown key 'survey.weight'", not just "unknown key 'weight'".
.ms_unknown_key_errs <- function(prefix, obj, known) {
  nms <- names(obj)
  if (is.null(nms)) return(character(0))
  unknown <- setdiff(nms[nzchar(nms)], known)
  if (!length(unknown)) return(character(0))
  vapply(unknown, function(k) sprintf("unknown key '%s%s'.%s", prefix, k, .ms_key_hint(k, known)), character(1))
}

.ms_key_hint <- function(key, known) {
  if (!length(known)) return("")
  d <- utils::adist(key, known)[1, ]
  best <- known[which.min(d)]
  if (min(d) <= max(2, floor(nchar(key) / 2))) sprintf(" Did you mean '%s'?", best) else ""
}

# ------------------------------------------------------------- spec_to_args ----

#' Translate a validated spec into a CLI argument vector for one module.
#'
#' @param spec a medstat_spec (from read_spec(), or any list that passes validate_spec()).
#' @param module which module's CLI to target. "rcs" (rcs-analysis / run_rcs.R) and
#'   "assoc" (assoc-workflow / run_assoc.R) are implemented -- the rest of the suite has
#'   not shipped yet.
#' @param model_tier which of models$model1/model2/model3 becomes --covars for the "rcs"
#'   module (ignored by "assoc", which always emits all three tiers it finds). Default
#'   "model3" (fully adjusted), matching the convention that a published dose-response
#'   curve is normally the fully-adjusted one.
#' @param resolve_data_path if TRUE (default), 'data' is resolved relative to the spec's
#'   own directory (attr(spec, "spec_dir")) rather than passed through as-is. Only takes
#'   effect for specs produced by read_spec(); a hand-built list has no spec_dir and the
#'   'data' field is passed through unchanged either way.
#' @return a character vector, e.g. c("--data", "x.csv", "--exposure", "bmi", ...), suitable
#'   for `system2("Rscript", c("run_rcs.R", spec_to_args(spec, "rcs")))`.
spec_to_args <- function(spec, module, model_tier = "model3", resolve_data_path = TRUE) {
  supported <- c("rcs", "assoc")
  if (!module %in% supported) {
    stop(sprintf("MS_UNKNOWN_MODULE: '%s' is not a module spec_to_args() knows how to target yet. Supported: %s.",
                  module, paste(supported, collapse = ", ")), call. = FALSE)
  }
  validate_spec(spec)

  data_path <- spec[["data"]]
  spec_dir <- attr(spec, "spec_dir")
  if (resolve_data_path && !is.null(spec_dir) && !.is_abs_path(data_path)) {
    data_path <- file.path(spec_dir, data_path)
  }

  if (module == "assoc") return(.ms_spec_to_args_assoc(spec, data_path))

  args <- c("--data", data_path,
            "--exposure", spec[["exposure"]][["var"]],
            "--outcome", spec[["outcome"]][["var"]],
            "--model", spec[["outcome"]][["type"]])

  if (identical(spec[["outcome"]][["type"]], "cox")) {
    args <- c(args, "--time", spec[["outcome"]][["time"]])
  }

  models <- spec[["models"]]
  covars <- NULL
  if (!is.null(models) && length(models)) {
    # If the caller wrote a models: block at all, model_tier had better name
    # a real tier in it -- silently emitting no --covars for a mistyped
    # model_tier (e.g. "model_3") used to look identical to "models: was
    # never written", quietly downgrading what was meant to be a fully
    # adjusted model into an unadjusted one with no error anywhere.
    if (!model_tier %in% names(models)) {
      stop(sprintf("MS_INVALID_SPEC: model_tier='%s' is not present in this spec's 'models' block; available tier(s): %s.",
                   model_tier, paste(names(models), collapse = ", ")), call. = FALSE)
    }
    covars <- .ms_spec_model_covars(models[[model_tier]])
  }
  if (!is.null(covars) && length(covars) && any(nzchar(covars))) {
    args <- c(args, "--covars", paste(covars, collapse = ","))
  }

  ref <- spec[["exposure"]][["ref"]]
  if (!is.null(ref) && is.numeric(ref)) {
    args <- c(args, "--ref", format(ref, scientific = FALSE, trim = TRUE))
  }

  sv <- spec[["survey"]]
  if (!is.null(sv)) {
    if (!is.null(sv[["weights"]]))  args <- c(args, "--weights", sv[["weights"]])
    if (!is.null(sv[["strata"]]))   args <- c(args, "--svy-strata", sv[["strata"]])
    if (!is.null(sv[["psu"]]))      args <- c(args, "--svy-psu", sv[["psu"]])
  }

  rc <- spec[["rcs"]]
  if (!is.null(rc)) {
    if (!is.null(rc[["knots"]]))       args <- c(args, "--knots", as.character(rc[["knots"]]))
    if (!is.null(rc[["knot_values"]])) args <- c(args, "--knot-values", paste(rc[["knot_values"]], collapse = ","))
    if (!is.null(rc[["trunc"]]))       args <- c(args, "--trunc", paste(rc[["trunc"]], collapse = ","))
    if (!is.null(rc[["threshold"]]))   args <- c(args, "--threshold", as.character(rc[["threshold"]]))
    if (!is.null(rc[["boot"]]))        args <- c(args, "--boot", as.character(rc[["boot"]]))
  }

  out <- spec[["output"]]
  if (!is.null(out)) {
    if (!is.null(out[["outdir"]])) args <- c(args, "--outdir", out[["outdir"]])
    if (!is.null(out[["prefix"]])) args <- c(args, "--prefix", out[["prefix"]])
    if (!is.null(out[["lang"]]))   args <- c(args, "--lang", out[["lang"]])
    if (!is.null(out[["seed"]]))   args <- c(args, "--seed", as.character(out[["seed"]]))
  }

  args
}

# Translation branch for module = "assoc" (assoc-workflow / run_assoc.R). Kept as its
# own function rather than inlined into spec_to_args() because it emits a materially
# different flag set (three model tiers at once, subgroups, sensitivity menu) than the
# single-tier "rcs" branch above. This is the extension point
# research/phase2/P0-assoc-workflow.md sec 10 and docs/spec_schema.md (the
# section noting spec_to_args() then only implemented module = "rcs") both
# anticipated; adding it is an
# authorised _shared change (see assoc-workflow/SKILL.md), not a local workaround.
# Flag names are cross-checked against the real run_assoc.R --help output by
# assoc-workflow/tests/run_smoke_test.R (that skill owns the crosscheck; this file
# stays free of a dependency on a sibling skill's script).
.ms_spec_to_args_assoc <- function(spec, data_path) {
  args <- c("--data", data_path,
            "--exposure", spec[["exposure"]][["var"]],
            "--outcome", spec[["outcome"]][["var"]],
            "--model", spec[["outcome"]][["type"]])

  if (identical(spec[["outcome"]][["type"]], "cox")) {
    args <- c(args, "--time", spec[["outcome"]][["time"]])
  }

  ex <- spec[["exposure"]]
  if (!is.null(ex[["quantiles"]])) args <- c(args, "--quantiles", as.character(ex[["quantiles"]]))

  models <- spec[["models"]]
  if (!is.null(models) && length(models)) {
    for (tier in c("model1", "model2", "model3")) {
      if (!tier %in% names(models)) next
      cv <- .ms_spec_model_covars(models[[tier]])
      flag <- paste0("--", tier)
      args <- c(args, flag, if (length(cv) && any(nzchar(cv))) paste(cv, collapse = ",") else "")
      if (.ms_is_model_mapping(models[[tier]])) {
        rat <- models[[tier]][["rationale"]]
        if (!is.null(rat)) args <- c(args, paste0("--", tier, "-rationale"), rat)
      }
    }
  }

  if (!is.null(spec[["subgroups"]]) && length(spec[["subgroups"]])) {
    args <- c(args, "--subgroups", paste(spec[["subgroups"]], collapse = ","))
  }
  if (!is.null(spec[["mediators"]]) && length(spec[["mediators"]])) {
    args <- c(args, "--mediators", paste(spec[["mediators"]], collapse = ","))
  }
  if (!is.null(spec[["sensitivity"]]) && length(spec[["sensitivity"]])) {
    args <- c(args, "--sensitivity", paste(spec[["sensitivity"]], collapse = ","))
  }

  sv <- spec[["survey"]]
  if (!is.null(sv)) {
    if (!is.null(sv[["weights"]]))  args <- c(args, "--weights", sv[["weights"]])
    if (!is.null(sv[["strata"]]))   args <- c(args, "--svy-strata", sv[["strata"]])
    if (!is.null(sv[["psu"]]))      args <- c(args, "--svy-psu", sv[["psu"]])
    if (!is.null(sv[["nest"]]))     args <- c(args, "--nest", if (isTRUE(sv[["nest"]])) "true" else "false")
  }

  out <- spec[["output"]]
  if (!is.null(out)) {
    if (!is.null(out[["outdir"]])) args <- c(args, "--outdir", out[["outdir"]])
    if (!is.null(out[["prefix"]])) args <- c(args, "--prefix", out[["prefix"]])
    if (!is.null(out[["lang"]]))   args <- c(args, "--lang", out[["lang"]])
    if (!is.null(out[["seed"]]))   args <- c(args, "--seed", as.character(out[["seed"]]))
  }

  args
}

.is_abs_path <- function(p) {
  grepl("^(/|[A-Za-z]:[\\\\/])", p)
}
