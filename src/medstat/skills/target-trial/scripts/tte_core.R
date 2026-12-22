# tte_core.R -- target-trial emulation engine core: the seven-component
# protocol gate, the longitudinal data contract, route selection, longitudinal
# IPTW/IPCW weight construction, clone-censor-weight expansion, sequential-trial
# stacking, the weighted pooled-logistic outcome model, standardization, and the
# full-pipeline cluster bootstrap.
#
# Spec: research/phase3/P3-target-trial.md.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# RULING-1 (spec sec 8 vs task line): the executable is scripts/run_tte.R.
#   scripts/run_targettrial.R (the name used in spec sec 8) is a thin argv
#   forwarder so both documented commands work against ONE implementation.
#   Precedent: time-dependent-exposure/scripts/run_tdexp.R.
# RULING-2 (spec sec 3): `ipw` and `TrialEmulation` are absent from the
#   verified R environment. Spec sec 5.2/5.3 state the weight algorithm
#   explicitly, so the numerator/denominator/censoring/pooled-logistic models
#   are implemented module-locally with stats::glm() -- the route spec sec 3
#   itself names as primary for those models. No vendor implementation body is
#   copied. Absent packages are recorded available=false in
#   package_manifest.csv; a route that genuinely needs a missing package stops
#   with MS_MISSING_PACKAGE rather than silently changing the question.
# RULING-3 (spec sec 5.2 "d_it"): time-specific treatment/censoring
#   probabilities come from one pooled model per role carrying a decision-time
#   factor (saturated time intercepts) plus the declared history. This is the
#   clinical-community convention for MSM weight models and is equivalent to
#   separate per-time fits with saturated time terms, while staying estimable
#   when a single decision time has few rows. Diagnostics are still reported
#   per decision time and TT-11 positivity is checked per decision time on the
#   actual fitted risk set.
# RULING-4 (spec TT-09 vs TT-10, same "one decision time" fixture): when the
#   configuration explicitly declares `route: msm` and fewer than two decision
#   times exist, MS_TOO_FEW_DECISIONS fires; when the route is `auto` and the
#   protocol semantics are baseline-only (one decision time and no within-
#   subject treatment change), MS_WRONG_MODULE_BASELINE fires and names the
#   propensity-score module. Both QC rows stay independently fireable.

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L || (length(x) == 1L && is.na(x))) y else x

# --------------------------------------------------------------- conditions --
.tt_stop <- function(code, msg) {
  cond <- structure(
    class = c(code, "medstat_error", "error", "condition"),
    list(message = paste0(code, ": ", msg), call = NULL)
  )
  stop(cond)
}

.tt_warn <- function(code, msg) {
  cond <- structure(
    class = c(code, "medstat_warning", "warning", "condition"),
    list(message = paste0(code, ": ", msg), call = NULL)
  )
  warning(cond)
  invisible(NULL)
}

# Exact public QC messages (spec sec 7), keyed by typed condition so the QC
# ledger and the thrown condition can never drift apart.
TT_MESSAGES <- c(
  MS_MISSING_PROTOCOL       = "A seven-component target-trial protocol table is required.",
  MS_INVALID_PROTOCOL       = "The protocol table must contain exactly the seven required components.",
  MS_NONEXECUTABLE_STRATEGY = "Each treatment strategy must be executable from observed history.",
  MS_TIME_ZERO_MISMATCH     = "Eligibility, assignment, and follow-up must share one time zero.",
  MS_MISSING_LABEL          = "All required data roles must have one explicit column label.",
  MS_INVALID_TIME_ORDER     = "Subject-period intervals must be unique, ordered, and nonoverlapping.",
  MS_INVALID_EVENT_ORDER    = "Event and censoring times violate the declared follow-up ordering.",
  MS_INVALID_TREATMENT      = "Treatment values do not match the declared strategy support.",
  MS_WRONG_MODULE_BASELINE  = "Use the propensity-score module for a baseline-only exposure.",
  MS_TOO_FEW_DECISIONS      = "Longitudinal MSM requires at least two treatment decision times.",
  MS_POSITIVITY_VIOLATION   = "A treatment strategy has no observed support in a fitted risk set.",
  MS_NEAR_POSITIVITY        = "Near-positivity was detected; inspect probability and weight diagnostics.",
  MS_WEIGHT_FAILURE         = "Weights are nonfinite or unsupported by the observed treatment process.",
  MS_EXTREME_WEIGHTS        = "Extreme weights materially influence the primary analysis.",
  MS_LOW_EFFECTIVE_SAMPLE   = "Weighted effective sample size is below the prespecified minimum.",
  MS_RESIDUAL_IMBALANCE     = "Residual covariate imbalance remains after weighting.",
  MS_MISSING_GRACE          = "A CCW initiation-window strategy requires an explicit grace period and unit.",
  MS_FUTURE_INFORMATION     = "Strategy and weight models may use only history available at the decision time.",
  MS_UNDEFINED_COMPETING_EVENT = "The protocol must define how each competing event enters the estimand.",
  MS_INSUFFICIENT_EVENTS    = "Outcome-event support is insufficient for the requested primary inference.",
  MS_TOO_FEW_BOOTSTRAPS     = "Production inference requires at least 500 bootstrap replicates.",
  MS_BOOTSTRAP_FAILURE      = "Fewer than 95% of bootstrap replicates completed successfully.",
  MS_NONPROPORTIONAL_HAZARDS = "The proportional-hazards summary is secondary because proportionality is unsupported.",
  MS_EFFECT_SCHEMA          = "The effect table does not satisfy the canonical suite schema.",
  MS_NUMBER_MISMATCH        = "Reported values are not consistent with the fitted analysis bundle.",
  MS_UNSAFE_LABEL           = "A publication-safe English label is required for every displayed variable.",
  MS_FIGURE_RENDER          = "One or more figures failed render-level validation.",
  MS_OUTPUT_BOUNDARY        = "The run attempted to write outside the explicit output directory.",
  MS_INVALID_EVALUE         = "E-values require an eligible positive ratio-scale estimate.",
  MS_MISSING_PACKAGE        = "The requested analysis route is unavailable in this R environment.",
  MS_INVALID_SEED           = "A reproducible integer seed is required.",
  MS_CLAIM_CEILING          = "The report must describe an observational target-trial emulation without claiming randomization or proof.",
  MS_INVALID_CONFIG         = "The run configuration is invalid: the command line and the configuration file must both satisfy the declared schema.",
  MS_MISSING_DATA_FILE      = "The longitudinal input data file could not be read."
)

.tt_msg <- function(code, extra = NULL) {
  base <- TT_MESSAGES[[code]]
  if (is.null(base)) base <- "Unspecified target-trial failure."
  if (is.null(extra) || !nzchar(extra)) base else paste0(base, " ", extra)
}

.tt_fail <- function(code, extra = NULL) .tt_stop(code, .tt_msg(code, extra))

# --------------------------------------------------------- restricted YAML --
# Spec sec 8: a module-local reader supporting mappings, scalars, and bracketed
# scalar lists (plus bracketed lists of bracketed scalar lists for the
# truncation sensitivity grid). Anchors, aliases, tags, merge keys, duplicate
# keys, tabs, and executable expressions are rejected with MS_INVALID_CONFIG.
# Block sequences are deliberately NOT supported: strategy records are written
# as a nested mapping keyed by strategy_id (see SKILL.md), which keeps the
# reader inside the declared subset instead of growing a general YAML engine.

.tt_yaml_scalar <- function(txt) {
  txt <- trimws(txt)
  if (!nzchar(txt)) return("")
  if (grepl('^".*"$', txt) || grepl("^'.*'$", txt)) {
    return(substr(txt, 2L, nchar(txt) - 1L))
  }
  low <- tolower(txt)
  if (low %in% c("true", "yes")) return(TRUE)
  if (low %in% c("false", "no")) return(FALSE)
  if (low %in% c("null", "~")) return(NA)
  if (grepl("^-?[0-9]+$", txt)) return(as.integer(txt))
  if (grepl("^-?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?$", txt)) return(as.numeric(txt))
  txt
}

.tt_yaml_bracket <- function(txt) {
  inner <- trimws(substr(txt, 2L, nchar(txt) - 1L))
  if (!nzchar(inner)) return(list())
  if (grepl("^\\[", inner)) {
    parts <- character(0)
    depth <- 0L
    cur <- ""
    for (ch in strsplit(inner, "", fixed = TRUE)[[1]]) {
      if (ch == "[") depth <- depth + 1L
      if (ch == "]") depth <- depth - 1L
      if (ch == "," && depth == 0L) { parts <- c(parts, cur); cur <- "" } else cur <- paste0(cur, ch)
    }
    parts <- trimws(c(parts, cur))
    parts <- parts[nzchar(parts)]
    return(lapply(parts, function(p) unlist(.tt_yaml_bracket(p), use.names = FALSE)))
  }
  parts <- trimws(strsplit(inner, ",", fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  vals <- lapply(parts, .tt_yaml_scalar)
  if (length(vals) && all(vapply(vals, function(v) is.numeric(v) && length(v) == 1L, logical(1)))) {
    return(unlist(vals, use.names = FALSE))
  }
  vapply(vals, as.character, character(1))
}

read_tt_config <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    .tt_fail("MS_INVALID_CONFIG", sprintf("Configuration file '%s' was not found.", path %||% ""))
  }
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (any(grepl("\t", raw, fixed = TRUE))) {
    .tt_fail("MS_INVALID_CONFIG", "Tab characters are not permitted in the configuration file.")
  }
  keep <- rep(TRUE, length(raw))
  for (i in seq_along(raw)) {
    l <- raw[i]
    if (!nzchar(trimws(l)) || grepl("^\\s*#", l)) { keep[i] <- FALSE; next }
    if (grepl("(^|[[:space:]])[&*][A-Za-z_]", l) || grepl("(^|[[:space:]])!!?[A-Za-z_]", l) ||
        grepl("<<[[:space:]]*:", l)) {
      .tt_fail("MS_INVALID_CONFIG",
               sprintf("Line %d uses a YAML anchor, alias, tag, or merge key, which this reader rejects.", i))
    }
    if (grepl("`", l, fixed = TRUE)) {
      .tt_fail("MS_INVALID_CONFIG", sprintf("Line %d contains an executable expression.", i))
    }
    if (grepl("^[[:space:]]*-[[:space:]]", l)) {
      .tt_fail("MS_INVALID_CONFIG",
               sprintf("Line %d starts a block sequence; use a nested mapping or a bracketed list instead.", i))
    }
  }
  lines <- raw[keep]
  idx <- which(keep)
  if (!length(lines)) .tt_fail("MS_INVALID_CONFIG", "The configuration file is empty.")

  parse_block <- function(from, to, base_indent) {
    out <- list()
    i <- from
    while (i <= to) {
      l <- lines[i]
      indent <- nchar(sub("^( *).*$", "\\1", l))
      if (indent < base_indent) break
      if (indent > base_indent) { i <- i + 1L; next }
      body <- trimws(l)
      pos <- regexpr(":", body, fixed = TRUE)
      if (pos < 1L) {
        .tt_fail("MS_INVALID_CONFIG", sprintf("Line %d is not a 'key: value' mapping entry.", idx[i]))
      }
      key <- trimws(substr(body, 1L, pos - 1L))
      val <- trimws(substr(body, pos + 1L, nchar(body)))
      val <- sub("[[:space:]]+#.*$", "", val)
      if (!nzchar(key)) .tt_fail("MS_INVALID_CONFIG", sprintf("Line %d has an empty key.", idx[i]))
      if (key %in% names(out)) {
        .tt_fail("MS_INVALID_CONFIG", sprintf("Duplicate key '%s' at line %d.", key, idx[i]))
      }
      if (!nzchar(val)) {
        j <- i + 1L
        while (j <= to && nchar(sub("^( *).*$", "\\1", lines[j])) > base_indent) j <- j + 1L
        if (j == i + 1L) {
          out[key] <- list(list())
        } else {
          child_indent <- nchar(sub("^( *).*$", "\\1", lines[i + 1L]))
          out[[key]] <- parse_block(i + 1L, j - 1L, child_indent)
        }
        i <- j
      } else {
        out[[key]] <- if (grepl("^\\[", val)) .tt_yaml_bracket(val) else .tt_yaml_scalar(val)
        i <- i + 1L
      }
    }
    out
  }

  parse_block(1L, length(lines), nchar(sub("^( *).*$", "\\1", lines[1])))
}

# ---------------------------------------------------- configuration schema ---
# Spec sec 8: "Configuration validation is schema-first. Numeric bounds remain
# numeric, booleans remain logical, lists remain lists, and unknown keys fail."
#
# A silently dropped key is the worst possible failure mode for this module: the
# acceptance gate demonstrated `truncaton_upper: 0.90` (one missing 'i') running
# to completion at the DEFAULT 1/99 truncation while the drafted Methods
# reported the default percentiles as if the user had asked for them. The
# schema below is therefore exhaustive, and every mapping in it declares whether
# its child keys are a closed set or user-defined names.
#
#   character(0)  -- a leaf; no child keys are permitted
#   "*"           -- a mapping whose keys are user-chosen (labels, strategy ids)
#   c(...)        -- a mapping with exactly this closed set of child keys
TT_CONFIG_SCHEMA <- list(
  .root = c("analysis_id", "route", "id", "time_start", "time_stop", "eligible",
            "treatment", "outcome_event", "censor_event", "competing_event", "site",
            "baseline_covariates", "time_varying_confounders", "publication_labels",
            "estimand", "competing_event_action", "treatment_type",
            "secondary_hazard_ratio", "evalue", "weighting", "outcome_model",
            "bootstrap", "sensitivity", "strategies"),
  estimand = c("population", "horizon", "time_unit", "contrast", "primary_measures"),
  weighting = c("stabilized", "truncation_lower", "truncation_upper", "denominator_exclude"),
  outcome_model = c("type", "time_terms", "baseline_adjustment"),
  bootstrap = c("replicates", "confidence_level"),
  sensitivity = c("truncation", "bootstrap", "bootstrap_replicates"),
  publication_labels = "*",
  strategies = "*",
  .strategy_record = c("label", "type", "rule", "grace_value", "grace_unit",
                       "adherence_tolerance", "clinical_rationale"))

#' The unknown-key gate. Walks the parsed configuration against
#' `TT_CONFIG_SCHEMA` and raises `MS_INVALID_CONFIG` naming the full dotted key
#' path of the first unrecognised key, at the top level and inside every nested
#' mapping. Suggests the closest declared key when one is within a small edit
#' distance, because the realistic error is a typo, not an invention.
validate_tt_config_schema <- function(cfg) {
  suggest <- function(key, allowed) {
    if (!length(allowed)) return("")
    d <- utils::adist(key, allowed, ignore.case = TRUE)[1, ]
    i <- which.min(d)
    if (length(i) && is.finite(d[i]) && d[i] <= max(2L, floor(nchar(key) / 4))) {
      sprintf(" Did you mean '%s'?", allowed[i])
    } else ""
  }
  walk <- function(node, allowed, path) {
    if (!is.list(node) || !length(node)) return(invisible(NULL))
    nms <- names(node)
    if (is.null(nms)) return(invisible(NULL))
    if (!identical(allowed, "*")) {
      bad <- setdiff(nms[nzchar(nms)], allowed)
      if (length(bad)) {
        full <- if (nzchar(path)) paste0(path, ".", bad[1]) else bad[1]
        .tt_fail("MS_INVALID_CONFIG",
                 sprintf("Unrecognised configuration key '%s'.%s", full, suggest(bad[1], allowed)))
      }
    }
    for (nm in nms[nzchar(nms)]) {
      child <- node[[nm]]
      if (!is.list(child)) next
      sub_path <- if (nzchar(path)) paste0(path, ".", nm) else nm
      if (identical(path, "strategies")) {
        walk(child, TT_CONFIG_SCHEMA$.strategy_record, sub_path)
      } else if (identical(allowed, "*")) {
        # A user-named mapping (publication_labels) holds scalars only.
        next
      } else if (!is.null(TT_CONFIG_SCHEMA[[nm]])) {
        walk(child, TT_CONFIG_SCHEMA[[nm]], sub_path)
      }
    }
    invisible(NULL)
  }
  walk(cfg, TT_CONFIG_SCHEMA$.root, "")
  invisible(TRUE)
}

# ------------------------------------------------------------ protocol gate --
TT_PROTOCOL_COMPONENTS <- c("eligibility", "strategies", "assignment", "follow_up",
                            "outcome", "causal_contrast", "analysis_plan")
TT_PROTOCOL_COLUMNS <- c("component_id", "target_trial_specification",
                         "observational_mapping", "rationale", "source_or_owner")

.tt_read_delim <- function(path, format = NULL) {
  ext <- tolower(tools::file_ext(path))
  sep <- if (identical(format, "tsv") || ext %in% c("tsv", "tab")) "\t" else ","
  utils::read.table(path, sep = sep, header = TRUE, quote = "\"", comment.char = "",
                    stringsAsFactors = FALSE, check.names = FALSE,
                    fileEncoding = "UTF-8", na.strings = c("NA"))
}

#' Read and gate the seven-component protocol table (spec sec 4.1). Returns the
#' verbatim data.frame in component order.
read_tt_protocol <- function(path, format = NULL) {
  if (is.null(path) || !nzchar(path)) .tt_fail("MS_MISSING_PROTOCOL")
  if (!file.exists(path)) {
    .tt_fail("MS_MISSING_PROTOCOL", sprintf("The path '%s' does not exist.", path))
  }
  pr <- tryCatch(.tt_read_delim(path, format), error = function(e) NULL)
  if (is.null(pr) || !nrow(pr)) .tt_fail("MS_MISSING_PROTOCOL", "The protocol table could not be read.")
  miss <- setdiff(TT_PROTOCOL_COLUMNS, names(pr))
  if (length(miss)) {
    .tt_fail("MS_INVALID_PROTOCOL",
             sprintf("Missing required protocol column(s): %s.", paste(miss, collapse = ", ")))
  }
  for (cl in TT_PROTOCOL_COLUMNS) pr[[cl]] <- trimws(as.character(pr[[cl]]))
  ids <- pr$component_id
  if (any(is.na(ids) | !nzchar(ids))) .tt_fail("MS_INVALID_PROTOCOL", "A component_id cell is blank.")
  if (anyDuplicated(ids)) {
    .tt_fail("MS_INVALID_PROTOCOL",
             sprintf("Duplicate component_id value(s): %s.",
                     paste(unique(ids[duplicated(ids)]), collapse = ", ")))
  }
  unknown <- setdiff(ids, TT_PROTOCOL_COMPONENTS)
  if (length(unknown)) {
    .tt_fail("MS_INVALID_PROTOCOL",
             sprintf("Unknown component_id value(s): %s.", paste(unknown, collapse = ", ")))
  }
  absent <- setdiff(TT_PROTOCOL_COMPONENTS, ids)
  if (length(absent)) {
    .tt_fail("MS_INVALID_PROTOCOL",
             sprintf("Absent component_id value(s): %s.", paste(absent, collapse = ", ")))
  }
  for (cl in c("target_trial_specification", "observational_mapping", "rationale", "source_or_owner")) {
    blank <- ids[is.na(pr[[cl]]) | !nzchar(pr[[cl]])]
    if (length(blank)) {
      .tt_fail("MS_INVALID_PROTOCOL",
               sprintf("Column '%s' is blank for component(s): %s.", cl, paste(blank, collapse = ", ")))
    }
  }
  pr <- pr[match(TT_PROTOCOL_COMPONENTS, pr$component_id), , drop = FALSE]
  rownames(pr) <- NULL
  list(verbatim = pr)
}

.tt_protocol_field <- function(protocol, component, column) {
  r <- protocol$verbatim
  v <- r[[column]][r$component_id == component]
  if (!length(v)) "" else v[1]
}

#' key=value tokens embedded in an observational_mapping cell, e.g.
#' "time_zero=0; competing_event=competing_risk".
.tt_mapping_tokens <- function(txt) {
  if (is.null(txt) || !nzchar(txt)) return(character(0))
  m <- gregexpr("[A-Za-z_][A-Za-z0-9_]*[[:space:]]*=[[:space:]]*[^;,]+", txt, perl = TRUE)
  hits <- regmatches(txt, m)[[1]]
  if (!length(hits)) return(character(0))
  keys <- trimws(sub("=.*$", "", hits))
  vals <- trimws(sub("^[^=]*=", "", hits))
  # A mapping cell is prose, so a token at the end of a sentence carries the
  # full stop with it; strip trailing sentence punctuation before comparing.
  vals <- sub("[.;,]+$", "", vals)
  stats::setNames(vals, keys)
}

#' TT-04: eligibility, strategy assignment, covariate assessment, and follow-up
#' must declare the same time zero, through a `time_zero=<number>` token in the
#' observational_mapping cell. When no component declares one, all default to 0
#' and no mismatch is possible.
check_time_zero_alignment <- function(protocol) {
  comps <- c("eligibility", "strategies", "assignment", "follow_up")
  vals <- list()
  for (cp in comps) {
    tk <- .tt_mapping_tokens(.tt_protocol_field(protocol, cp, "observational_mapping"))
    if ("time_zero" %in% names(tk)) {
      v <- suppressWarnings(as.numeric(tk[["time_zero"]]))
      if (is.na(v)) {
        .tt_fail("MS_TIME_ZERO_MISMATCH",
                 sprintf("Component '%s' declares a non-numeric time_zero value.", cp))
      }
      vals[[cp]] <- v
    }
  }
  if (!length(vals)) return(list(time_zero = 0, declared = character(0)))
  uv <- unique(unlist(vals, use.names = FALSE))
  if (length(uv) > 1L) {
    .tt_fail("MS_TIME_ZERO_MISMATCH",
             sprintf("Declared time zeros differ: %s.",
                     paste(sprintf("%s=%s", names(vals), unlist(vals, use.names = FALSE)),
                           collapse = ", ")))
  }
  list(time_zero = uv, declared = names(vals))
}

#' The protocol's declared competing-event action, if any.
protocol_competing_action <- function(protocol) {
  for (cp in c("follow_up", "outcome", "causal_contrast")) {
    tk <- .tt_mapping_tokens(.tt_protocol_field(protocol, cp, "observational_mapping"))
    if ("competing_event" %in% names(tk)) return(tolower(trimws(tk[["competing_event"]])))
  }
  ""
}

# ---------------------------------------------------------- strategy grammar -
# Declarative operator set (spec open issue 4: arbitrary R evaluation is
# prohibited).
#   always_treat                  sustained treatment from time zero onward
#   never_initiate                no treatment at any decision time
#   initiate_within(<n>)          initiation permitted through decision index n
#   treat_if <var> <op> <number>  dynamic rule on a declared confounder
# <op> is one of >=, >, <=, <, ==.
TT_RELATIVE_WORDS <- c("early", "late", "usual care", "as needed", "standard of care",
                       "prn", "as required", "delayed", "prompt", "conventional")

.tt_looks_relative <- function(txt) {
  if (is.null(txt) || !nzchar(txt)) return(TRUE)
  low <- tolower(txt)
  has_word <- any(vapply(TT_RELATIVE_WORDS, function(w) grepl(w, low, fixed = TRUE), logical(1)))
  has_number <- grepl("[0-9]", low)
  has_word && !has_number
}

TT_FUTURE_TOKENS <- c("lead(", "next_", "future_", "_next", "_lead", "t+1", "tomorrow",
                      "subsequent_", "post_treatment_")

parse_strategy_rule <- function(rule, allowed_vars, forbidden_vars, strategy_id) {
  r <- trimws(as.character(rule %||% ""))
  if (!nzchar(r)) {
    .tt_fail("MS_NONEXECUTABLE_STRATEGY", sprintf("Strategy '%s' has no rule.", strategy_id))
  }
  low <- tolower(r)
  hit <- TT_FUTURE_TOKENS[vapply(TT_FUTURE_TOKENS, function(t) grepl(t, low, fixed = TRUE), logical(1))]
  if (length(hit)) {
    .tt_fail("MS_FUTURE_INFORMATION",
             sprintf("Strategy '%s' rule references '%s'.", strategy_id, hit[1]))
  }
  if (identical(low, "always_treat")) return(list(kind = "always_treat"))
  if (identical(low, "never_initiate")) return(list(kind = "never_initiate"))
  m <- regmatches(low, regexec("^initiate_within\\([[:space:]]*([0-9]+)[[:space:]]*\\)$", low))[[1]]
  if (length(m) == 2L) return(list(kind = "initiate_within", window = as.integer(m[2])))
  m <- regmatches(r, regexec(
    "^treat_if[[:space:]]+([A-Za-z_][A-Za-z0-9_]*)[[:space:]]*(>=|<=|==|>|<)[[:space:]]*(-?[0-9.]+)$", r))[[1]]
  if (length(m) == 4L) {
    v <- m[2]
    if (v %in% forbidden_vars) {
      .tt_fail("MS_FUTURE_INFORMATION",
               sprintf("Strategy '%s' rule references '%s', which is not history available at the decision time.",
                       strategy_id, v))
    }
    if (!v %in% allowed_vars) {
      .tt_fail("MS_NONEXECUTABLE_STRATEGY",
               sprintf("Strategy '%s' rule references '%s', which is not a declared baseline covariate or time-varying confounder.",
                       strategy_id, v))
    }
    return(list(kind = "treat_if", var = v, op = m[3], value = as.numeric(m[4])))
  }
  .tt_fail("MS_NONEXECUTABLE_STRATEGY",
           sprintf("Strategy '%s' rule '%s' is not in the declarative operator set (always_treat, never_initiate, initiate_within(n), treat_if <var> <op> <number>).",
                   strategy_id, r))
}

#' Validate the configuration's strategy records against the protocol's
#' strategies row. Returns an ordered named list of strategy records.
build_strategies <- function(cfg, protocol, allowed_vars, forbidden_vars) {
  spec_txt <- .tt_protocol_field(protocol, "strategies", "target_trial_specification")
  if (.tt_looks_relative(spec_txt)) {
    .tt_fail("MS_NONEXECUTABLE_STRATEGY",
             sprintf("The protocol strategies row ('%s') uses a relative label with no numeric bound, unit, or executable rule.",
                     spec_txt))
  }
  sd <- cfg$strategies
  if (is.null(sd) || !length(sd)) {
    .tt_fail("MS_NONEXECUTABLE_STRATEGY",
             "The configuration declares no strategy records under 'strategies:'.")
  }
  ids <- names(sd)
  if (length(ids) < 2L) {
    .tt_fail("MS_NONEXECUTABLE_STRATEGY",
             "At least two executable treatment strategies are required for a causal contrast.")
  }
  out <- list()
  for (sid in ids) {
    rec <- sd[[sid]]
    if (!is.list(rec)) {
      .tt_fail("MS_NONEXECUTABLE_STRATEGY", sprintf("Strategy '%s' is not a mapping of fields.", sid))
    }
    label <- as.character(rec$label %||% "")
    type <- as.character(rec$type %||% "")
    if (!nzchar(label)) {
      .tt_fail("MS_NONEXECUTABLE_STRATEGY", sprintf("Strategy '%s' has no English label.", sid))
    }
    if (!type %in% c("static", "dynamic", "initiation_window", "never")) {
      .tt_fail("MS_NONEXECUTABLE_STRATEGY",
               sprintf("Strategy '%s' has type '%s'; expected static, dynamic, initiation_window, or never.",
                       sid, type))
    }
    rule_txt <- as.character(rec$rule %||% "")
    if (.tt_looks_relative(label) && !nzchar(rule_txt)) {
      .tt_fail("MS_NONEXECUTABLE_STRATEGY",
               sprintf("Strategy '%s' is named only by a relative label ('%s') and has no executable rule.",
                       sid, label))
    }
    gv <- rec$grace_value
    gu <- as.character(rec$grace_unit %||% "")
    if (identical(type, "initiation_window")) {
      if (is.null(gv) || length(gv) != 1L || !is.numeric(gv) || is.na(gv) || !nzchar(gu)) {
        .tt_fail("MS_MISSING_GRACE", sprintf("Strategy '%s' declares type initiation_window.", sid))
      }
    }
    parsed <- parse_strategy_rule(rule_txt, allowed_vars, forbidden_vars, sid)
    if (is.null(gv) || length(gv) != 1L || !is.numeric(gv) || is.na(gv)) gv <- 0
    if (!nzchar(gu)) gu <- as.character((cfg$estimand %||% list())$time_unit %||% "period")
    tol <- rec$adherence_tolerance
    if (is.null(tol) || !is.numeric(tol) || length(tol) != 1L || is.na(tol)) tol <- 0
    out[[sid]] <- list(strategy_id = sid, label = label, type = type, rule = rule_txt,
                       parsed = parsed, grace_value = as.numeric(gv), grace_unit = gu,
                       adherence_tolerance = as.numeric(tol),
                       clinical_rationale = as.character(rec$clinical_rationale %||% ""))
  }
  out
}

# ------------------------------------------------------- data contract gate --
TT_REQUIRED_ROLES <- c("id", "time_start", "time_stop", "eligible", "treatment", "outcome_event")

read_tt_data <- function(path, format = NULL) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    .tt_fail("MS_MISSING_DATA_FILE", sprintf("The path '%s' does not exist.", path %||% ""))
  }
  d <- tryCatch(.tt_read_delim(path, format), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) .tt_fail("MS_MISSING_DATA_FILE", "The data file is empty or unreadable.")
  d
}

resolve_roles <- function(cfg, data) {
  roles <- list()
  for (r in TT_REQUIRED_ROLES) {
    v <- cfg[[r]]
    if (is.null(v) || !length(v) || !nzchar(as.character(v)[1])) {
      .tt_fail("MS_MISSING_LABEL", sprintf("Role '%s' has no column label in the configuration.", r))
    }
    roles[[r]] <- as.character(v)[1]
  }
  for (r in c("censor_event", "competing_event", "site")) {
    v <- cfg[[r]]
    if (!is.null(v) && length(v) && nzchar(as.character(v)[1]) && !identical(as.character(v)[1], "NA")) {
      roles[[r]] <- as.character(v)[1]
    }
  }
  base_cov <- as.character(cfg$baseline_covariates %||% character(0))
  tv_cov <- as.character(cfg$time_varying_confounders %||% character(0))
  base_cov <- base_cov[nzchar(base_cov)]
  tv_cov <- tv_cov[nzchar(tv_cov)]
  used <- unlist(roles, use.names = FALSE)
  if (anyDuplicated(used)) {
    .tt_fail("MS_MISSING_LABEL",
             sprintf("Column '%s' is assigned to more than one data role.", used[duplicated(used)][1]))
  }
  miss <- setdiff(c(used, base_cov, tv_cov), names(data))
  if (length(miss)) {
    .tt_fail("MS_MISSING_LABEL",
             sprintf("Declared column(s) absent from the data: %s.", paste(miss, collapse = ", ")))
  }
  roles$baseline_covariates <- base_cov
  roles$time_varying_confounders <- tv_cov
  roles
}

.tt_as01 <- function(x) {
  if (is.logical(x)) return(as.integer(x))
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    lx <- tolower(trimws(x))
    return(ifelse(lx %in% c("1", "true", "yes"), 1L,
                  ifelse(lx %in% c("0", "false", "no"), 0L, NA_integer_)))
  }
  v <- suppressWarnings(as.numeric(x))
  ifelse(is.na(v), NA_integer_, ifelse(v == 1, 1L, ifelse(v == 0, 0L, NA_integer_)))
}

#' 0-based within-group sequence for an already-sorted grouping vector.
tt_seq_within <- function(g) {
  n <- length(g)
  r <- integer(n)
  if (!n) return(r)
  cnt <- 0L
  for (i in seq_len(n)) {
    if (i > 1L && identical(g[i], g[i - 1L])) cnt <- cnt + 1L else cnt <- 0L
    r[i] <- cnt
  }
  r
}

#' Enforce the longitudinal data contract (spec sec 4.2) and return the analysis
#' frame with canonical internal column names (.id .t0 .t1 .elig .a .y .cen .cmp
#' .k plus the declared covariate columns under their own names).
validate_tt_data <- function(data, roles, competing_action) {
  d <- data
  id <- as.character(d[[roles$id]])
  if (any(is.na(id) | !nzchar(trimws(id)))) {
    .tt_fail("MS_INVALID_TIME_ORDER", "One or more subject identifiers are missing.")
  }
  t0 <- suppressWarnings(as.numeric(d[[roles$time_start]]))
  t1 <- suppressWarnings(as.numeric(d[[roles$time_stop]]))
  if (any(!is.finite(t0)) || any(!is.finite(t1))) {
    .tt_fail("MS_INVALID_TIME_ORDER", "One or more interval boundaries are missing or nonfinite.")
  }
  if (any(t0 >= t1)) {
    .tt_fail("MS_INVALID_TIME_ORDER",
             sprintf("%d interval(s) have time_start greater than or equal to time_stop.", sum(t0 >= t1)))
  }
  raw_a <- d[[roles$treatment]]
  a <- .tt_as01(raw_a)
  if (any(is.na(a))) {
    bad <- unique(raw_a[is.na(a)])
    .tt_fail("MS_INVALID_TREATMENT",
             sprintf("%d treatment value(s) are missing or outside the declared binary support (e.g. %s).",
                     sum(is.na(a)), paste(utils::head(as.character(bad), 3), collapse = ", ")))
  }
  el <- .tt_as01(d[[roles$eligible]])
  if (any(is.na(el))) .tt_fail("MS_MISSING_LABEL", "One or more eligibility values are missing.")
  y <- .tt_as01(d[[roles$outcome_event]])
  if (any(is.na(y))) .tt_fail("MS_INVALID_EVENT_ORDER", "One or more outcome values are missing.")
  cen <- if (!is.null(roles$censor_event)) .tt_as01(d[[roles$censor_event]]) else rep(0L, nrow(d))
  if (any(is.na(cen))) .tt_fail("MS_INVALID_EVENT_ORDER", "One or more censoring values are missing.")
  cmp <- if (!is.null(roles$competing_event)) .tt_as01(d[[roles$competing_event]]) else rep(0L, nrow(d))
  if (any(is.na(cmp))) .tt_fail("MS_INVALID_EVENT_ORDER", "One or more competing-event values are missing.")

  ana <- data.frame(.id = id, .t0 = t0, .t1 = t1, .elig = el, .a = a,
                    .y = y, .cen = cen, .cmp = cmp, stringsAsFactors = FALSE)
  for (v in unique(c(roles$baseline_covariates, roles$time_varying_confounders))) {
    col <- d[[v]]
    if (any(is.na(col))) {
      .tt_fail("MS_INVALID_TIME_ORDER",
               sprintf("Column '%s' has %d missing value(s); declare a missing-data plan before analysis.",
                       v, sum(is.na(col))))
    }
    if (is.numeric(col) && any(!is.finite(col))) {
      .tt_fail("MS_INVALID_TIME_ORDER", sprintf("Column '%s' contains nonfinite values.", v))
    }
    ana[[v]] <- col
  }
  ana$.site <- if (!is.null(roles$site)) as.character(d[[roles$site]]) else NA_character_

  ana <- ana[order(ana$.id, ana$.t0, ana$.t1), , drop = FALSE]
  rownames(ana) <- NULL

  key <- paste(ana$.id, ana$.t0, sep = "\r")
  if (anyDuplicated(key)) {
    .tt_fail("MS_INVALID_TIME_ORDER",
             sprintf("Duplicate subject-period record(s) for %d id/time_start combination(s).",
                     sum(duplicated(key))))
  }
  sp <- split(seq_len(nrow(ana)), ana$.id)
  for (ix in sp) {
    if (length(ix) >= 2L) {
      st <- ana$.t0[ix]; en <- ana$.t1[ix]
      if (any(st[-1] < en[-length(en)])) {
        .tt_fail("MS_INVALID_TIME_ORDER",
                 sprintf("Subject '%s' has overlapping intervals.", ana$.id[ix[1]]))
      }
    }
    yy <- ana$.y[ix]; cc <- ana$.cmp[ix]; ce <- ana$.cen[ix]
    if (sum(yy == 1L) > 1L) {
      .tt_fail("MS_INVALID_EVENT_ORDER",
               sprintf("Subject '%s' records more than one outcome event.", ana$.id[ix[1]]))
    }
    if (any(yy == 1L & cc == 1L)) {
      .tt_fail("MS_INVALID_EVENT_ORDER",
               sprintf("Subject '%s' records an outcome and a competing event at the same timestamp with no prespecified tie rule.",
                       ana$.id[ix[1]]))
    }
    ex <- which(yy == 1L | cc == 1L | ce == 1L)
    if (length(ex)) {
      first <- min(ex)
      if (first < length(ix)) {
        .tt_fail("MS_INVALID_EVENT_ORDER",
                 sprintf("Subject '%s' has %d record(s) after its first outcome, competing, or censoring event.",
                         ana$.id[ix[1]], length(ix) - first))
      }
    }
  }
  tz <- min(ana$.t0)
  if (any(ana$.y == 1L & ana$.t1 <= tz)) {
    .tt_fail("MS_INVALID_EVENT_ORDER", "An outcome event is recorded at or before time zero.")
  }
  if (any(ana$.cmp == 1L) && (!nzchar(competing_action %||% "") || identical(competing_action, "NA"))) {
    .tt_fail("MS_UNDEFINED_COMPETING_EVENT",
             sprintf("%d competing event(s) are present in the data.", sum(ana$.cmp == 1L)))
  }
  ana$.k <- tt_seq_within(ana$.id)
  ana
}

# ------------------------------------------------------------ route ruling ---
#' Decide MSM / CCW / sequential from protocol semantics (spec MUST 8) and
#' record the ruling and reason. `requested` is the configuration's route value
#' ("auto", "msm", "ccw", "sequential").
select_route <- function(ana, strategies, requested = "auto") {
  requested <- tolower(trimws(as.character(requested %||% "auto")))
  if (!requested %in% c("auto", "msm", "ccw", "sequential")) {
    .tt_fail("MS_INVALID_CONFIG",
             sprintf("route '%s' is not one of auto, msm, ccw, sequential.", requested))
  }
  per_subject <- table(ana$.id)
  n_decision_times <- length(unique(ana$.k))
  changes <- vapply(split(ana$.a, ana$.id), function(v) length(unique(v)) > 1L, logical(1))
  any_change <- any(changes)
  elig_times <- length(unique(ana$.k[ana$.elig == 1L]))
  has_window <- any(vapply(strategies, function(s)
    identical(s$type, "initiation_window") || s$grace_value > 0, logical(1)))

  if (identical(requested, "msm") && n_decision_times < 2L) {
    .tt_fail("MS_TOO_FEW_DECISIONS",
             sprintf("The data contain %d decision time(s).", n_decision_times))
  }
  if (n_decision_times < 2L || !any_change) {
    if (!identical(requested, "sequential") && !identical(requested, "ccw")) {
      .tt_fail("MS_WRONG_MODULE_BASELINE",
               sprintf("Treatment is observed at %d decision time(s) and %s within any subject, so this is a baseline-only exposure; run skills/propensity-score instead.",
                       n_decision_times, if (any_change) "does change" else "never changes"))
    }
  }
  route <- requested
  reason <- ""
  if (identical(requested, "auto")) {
    if (has_window) {
      route <- "ccw"
      reason <- "At least one strategy is an initiation window with a clinically declared grace period, so more than one sustained strategy is compatible with observed history at time zero."
    } else {
      route <- "msm"
      reason <- sprintf("Treatment is reconsidered at %d decision times with time-varying confounders declared, and every strategy resolves at time zero.",
                        n_decision_times)
    }
  } else {
    reason <- switch(route,
      msm = sprintf("A marginal structural model with longitudinal inverse-probability weights was requested; treatment is reconsidered at %d decision times.", n_decision_times),
      ccw = "A clone-censor-weight analysis was requested; eligible individuals are copied into every strategy compatible at time zero and artificially censored at first deviation.",
      sequential = sprintf("A sequential-trial analysis was requested; eligibility recurs at %d decision times.", elig_times))
  }
  if (identical(route, "ccw") && !has_window) {
    reason <- paste(reason, "No strategy declares a nonzero grace period, so cloning uses immediate assignment at time zero.")
  }
  if (identical(route, "sequential") && elig_times < 2L) {
    .tt_warn("MS_NEAR_POSITIVITY",
             "Eligibility recurs at fewer than two decision times; the sequential route reduces to a single emulated trial.")
  }
  list(route = route, requested = requested, reason = reason,
       n_decision_times = n_decision_times, n_eligibility_times = elig_times,
       any_treatment_change = any_change,
       max_periods_per_subject = as.integer(max(per_subject)))
}

# ------------------------------------------------------------- diagnostics ---
kish_ess <- function(w) {
  w <- w[is.finite(w)]
  if (!length(w) || sum(w) <= 0) return(NA_real_)
  sum(w)^2 / sum(w^2)
}

#' Weighted / unweighted standardized mean difference between treated and
#' untreated rows for one covariate. Categorical covariates are handled by
#' comparing each level's prevalence and returning the maximum absolute value.
tt_smd <- function(x, a, w = NULL) {
  if (is.null(w)) w <- rep(1, length(x))
  ok <- is.finite(w) & w > 0
  x <- x[ok]; a <- a[ok]; w <- w[ok]
  if (!length(x) || length(unique(a)) < 2L) return(NA_real_)
  if (is.character(x) || is.factor(x) || is.logical(x)) {
    lv <- sort(unique(as.character(x)))
    if (length(lv) < 2L) return(0)
    vals <- vapply(lv[-length(lv)], function(l) {
      z <- as.numeric(as.character(x) == l)
      .tt_smd_num(z, a, w)
    }, numeric(1))
    return(max(abs(vals), na.rm = TRUE))
  }
  abs(.tt_smd_num(as.numeric(x), a, w))
}

.tt_smd_num <- function(z, a, w) {
  i1 <- a == 1L; i0 <- a == 0L
  if (!any(i1) || !any(i0)) return(NA_real_)
  m1 <- stats::weighted.mean(z[i1], w[i1]); m0 <- stats::weighted.mean(z[i0], w[i0])
  # RULING-8: the pooled standard deviation is always the UNWEIGHTED one
  # (Austin's convention, cobalt's `s.d.denom` default). A weighted denominator
  # would differ between the before- and after-weighting columns of
  # balance_by_time.csv, so the two numbers would not be on one scale and the
  # 0.10 threshold would mean a different thing in each column.
  v1 <- if (sum(i1) > 1L) stats::var(z[i1]) else 0
  v0 <- if (sum(i0) > 1L) stats::var(z[i0]) else 0
  sp <- sqrt((v1 + v0) / 2)
  if (!is.finite(sp) || sp < 1e-12) return(if (abs(m1 - m0) < 1e-12) 0 else NA_real_)
  (m1 - m0) / sp
}

#' Per-decision-time balance table for the declared confounders.
#' `group_col` is the contrast the weights are supposed to balance: the current
#' treatment for the MSM route, the assigned strategy arm for clone-censor-
#' weight and sequential trials. Checking CCW balance across observed treatment
#' would test something the censoring weights were never built to do.
#'
#' RULING-11 (acceptance gate 2026-08-23, Major 2). `times` restricts the panel
#' to a subset of decision times. The clone-censor-weight and sequential routes
#' pass `times = 0` and BASELINE covariates only. Comparing a treatment-affected
#' covariate across the two ASSIGNED arms at t > 0 measures the design, not
#' residual confounding: by then one arm is all-treated and the other
#' all-untreated by construction, so a large difference is expected and the
#' inverse-probability-of-censoring weights were never built to remove it. The
#' untouched CCW acceptance run reported a "residual imbalance" of 5.004 on
#' `daily_severity` at t = 3 for exactly that reason. Time zero, before any
#' deviation can have occurred, is the only point at which the two assigned arms
#' are comparable, and baseline covariates are the only ones not yet affected by
#' assigned treatment.
balance_by_time <- function(df, covars, w, group_col = ".a", times = NULL) {
  rows <- list()
  g <- df[[group_col]]
  ks <- sort(unique(df$.k))
  if (!is.null(times)) ks <- ks[ks %in% times]
  for (k in ks) {
    ix <- df$.k == k
    if (length(unique(g[ix])) < 2L) next
    for (v in covars) {
      rows[[length(rows) + 1L]] <- data.frame(
        decision_time = k, variable = v,
        smd_unweighted = tt_smd(df[[v]][ix], g[ix], NULL),
        smd_weighted = tt_smd(df[[v]][ix], g[ix], w[ix]),
        stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) {
    return(data.frame(decision_time = integer(0), variable = character(0),
                      smd_unweighted = numeric(0), smd_weighted = numeric(0),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

# --------------------------------------------------------- weight machinery --
.tt_rhs <- function(terms) {
  terms <- terms[nzchar(terms)]
  if (!length(terms)) "1" else paste(terms, collapse = " + ")
}

#' Separation detection. A fitted probability that merely rounds to 0 or 1 in
#' printed output is NOT separation -- a well-behaved logistic fit with a
#' continuous predictor reaches 0.9995 routinely. The classic signature is an
#' unbounded coefficient, so the test is a coefficient magnitude above 15 (odds
#' ratio above three million) or a fitted probability at the double-precision
#' boundary.
.tt_is_separated <- function(fit, p) {
  cf <- stats::coef(fit)
  cf <- cf[names(cf) != "(Intercept)"]
  cf <- cf[is.finite(cf)]
  (length(cf) && max(abs(cf)) > 15) || any(p < 1e-10 | p > 1 - 1e-10)
}

#' Detect terms that perfectly (or quasi-perfectly) predict a binary outcome
#' inside a risk set. Used ONLY for censoring models (see RULING-11): in a
#' clone-censor-weight design some covariates are structurally deterministic --
#' a clone that has already initiated inside the grace window cannot deviate by
#' failing to initiate, so prior treatment predicts "remains uncensored" with a
#' zero cell and the logistic coefficient runs away. Dropping the term is the
#' conservative response and is recorded in the model manifest. The same guard
#' is deliberately NOT applied to the TREATMENT models: a covariate that
#' perfectly predicts treatment is a positivity violation, and silently dropping
#' it would hide exactly the failure TT-11/TT-13 exist to surface.
.tt_separating_terms <- function(d, yvar, terms) {
  y <- d[[yvar]]
  dropped <- character(0)
  keep <- character(0)
  for (t in terms) {
    v <- d[[t]]
    sep <- FALSE
    if (is.character(v) || is.factor(v) || is.logical(v) ||
        (is.numeric(v) && length(unique(v)) <= 2L)) {
      tb <- table(as.character(v), y)
      if (ncol(tb) < 2L || any(rowSums(tb > 0) < 2L)) sep <- TRUE
    } else if (is.numeric(v)) {
      r1 <- range(v[y == 1L]); r0 <- range(v[y == 0L])
      if (r1[1] > r0[2] || r0[1] > r1[2]) sep <- TRUE
    }
    if (sep) dropped <- c(dropped, t) else keep <- c(keep, t)
  }
  list(keep = keep, dropped = dropped)
}

#' Drop terms that are constant inside a risk set (they are unidentifiable
#' there and would otherwise make the per-time fit rank-deficient).
.tt_varying_terms <- function(df, terms) {
  keep <- character(0)
  for (t in terms) {
    if (!t %in% names(df)) next
    v <- df[[t]]
    if (length(unique(v[!is.na(v)])) > 1L) keep <- c(keep, t)
  }
  keep
}

#' Time-specific probability of the OBSERVED value of `yvar` (spec sec 5.2:
#' "fit denominator and numerator models only among subjects alive,
#' uncensored, event-free, and eligible for that decision", and "use the
#' probability of the treatment actually observed").
#'
#' RULING-3 (revised): a separate model is fitted inside each decision time's
#' risk set whenever that risk set can support it (at least 10 rows per
#' estimated parameter and both outcome levels present). A risk set too small
#' for its own fit falls back to the pooled model carrying a saturated
#' decision-time factor, and the fallback is recorded per time so the
#' diagnostics never claim a time-specific fit that did not happen. The earlier
#' pooled-only implementation was measurably worse: on the module's own
#' fixture, pooling a shared severity coefficient across decision times left an
#' absolute standardized mean difference of 0.58 at time zero where the
#' time-specific fit leaves 0.02.
.tt_prob_time_specific <- function(df, yvar, terms, label, drop_separating = FALSE) {
  p_obs <- rep(NA_real_, nrow(df))
  p_one <- rep(NA_real_, nrow(df))
  formulas <- character(0)
  fallback <- integer(0)
  degenerate <- integer(0)
  separation <- FALSE
  ks <- sort(unique(df$.k))
  for (k in ks) {
    ix <- which(df$.k == k)
    sub <- df[ix, , drop = FALSE]
    tk <- .tt_varying_terms(sub, terms)
    dropped_here <- character(0)
    if (drop_separating && length(unique(sub[[yvar]])) > 1L) {
      sepres <- .tt_separating_terms(sub, yvar, tk)
      tk <- sepres$keep
      dropped_here <- sepres$dropped
    }
    n_par <- 1L + length(tk) + sum(vapply(tk, function(t)
      if (is.character(sub[[t]]) || is.factor(sub[[t]]))
        max(0L, length(unique(sub[[t]])) - 2L) else 0L, integer(1)))
    # Events-per-variable rule, not rows-per-variable: a rare binary outcome
    # (typically the censoring indicator) has plenty of rows and almost no
    # events, and a per-time fit there is quasi-separated and produces weights
    # in the hundreds. Such a risk set falls back to the pooled model.
    n_minor <- min(sum(sub[[yvar]] == 1L), sum(sub[[yvar]] == 0L))
    if (length(unique(sub[[yvar]])) == 1L) {
      # Degenerate risk set: the modelled event either always or never happens
      # here, so the probability of the value actually observed is 1 and the
      # period contributes a weight ratio of 1. Borrowing a pooled fit would
      # invent variation this risk set does not have. Reached only by the
      # censoring models -- an invariant treatment at a decision time is a
      # positivity violation and is refused before any model is fitted.
      p_one[ix] <- as.numeric(sub[[yvar]][1] == 1L)
      p_obs[ix] <- 1
      degenerate <- c(degenerate, as.integer(k))
      formulas <- c(formulas, sprintf("t=%s: %s is invariant in this risk set; probability of the observed value fixed at 1",
                                      k, yvar))
      next
    }
    ok <- n_minor >= 10L * n_par
    if (ok) {
      f <- stats::as.formula(paste0(yvar, " ~ ", .tt_rhs(tk)))
      fit <- tryCatch(suppressWarnings(stats::glm(f, data = sub, family = stats::binomial())),
                      error = function(e) NULL)
      if (!is.null(fit) && all(is.finite(stats::coef(fit)))) {
        pp <- as.numeric(stats::predict(fit, newdata = sub, type = "response"))
        p_one[ix] <- pp
        p_obs[ix] <- ifelse(sub[[yvar]] == 1L, pp, 1 - pp)
        formulas <- c(formulas, sprintf("t=%s: %s%s", k, paste(deparse(f), collapse = " "),
                                        if (length(dropped_here))
                                          sprintf(" [dropped as separating: %s]",
                                                  paste(dropped_here, collapse = ", ")) else ""))
        if (.tt_is_separated(fit, pp)) separation <- TRUE
        next
      }
    }
    fallback <- c(fallback, as.integer(k))
  }
  need <- is.na(p_obs)
  if (any(need)) {
    # The pooled fallback is fitted on every NON-DEGENERATE risk set (so the
    # small ones borrow strength from the informative ones) but is used only for
    # the rows that had no usable per-time fit. Including a degenerate risk set
    # in the pooled fit would put an invariant decision-time level into
    # factor(.k) and separate the model there -- that was a real failure on the
    # clone-censor-weight route, where the never-initiate arm cannot deviate at
    # period 0 by construction.
    keep <- !(df$.k %in% degenerate)
    fit_df <- df[keep, , drop = FALSE]
    pooled_base <- .tt_varying_terms(fit_df, terms)
    dropped_pooled <- character(0)
    if (drop_separating && length(unique(fit_df[[yvar]])) > 1L) {
      sepres <- .tt_separating_terms(fit_df, yvar, pooled_base)
      pooled_base <- sepres$keep
      dropped_pooled <- sepres$dropped
    }
    pooled_terms <- c(if (length(unique(fit_df$.k)) > 1L) "factor(.k)" else NULL, pooled_base)
    pooled <- .tt_prob_of_observed(fit_df, yvar, pooled_terms, label)
    pf <- pooled$fit
    p1 <- as.numeric(stats::predict(pf, newdata = df[need, , drop = FALSE], type = "response"))
    obs <- df[[yvar]][need]
    p_obs[need] <- ifelse(obs == 1L, p1, 1 - p1)
    p_one[need] <- p1
    formulas <- c(formulas, sprintf("pooled fallback for decision time(s) %s: %s%s",
                                    paste(sort(unique(df$.k[need])), collapse = ", "),
                                    pooled$formula,
                                    if (length(dropped_pooled))
                                      sprintf(" [dropped as separating: %s]",
                                              paste(dropped_pooled, collapse = ", ")) else ""))
    separation <- separation || pooled$separation
  }
  if (any(!is.finite(p_obs))) {
    .tt_fail("MS_WEIGHT_FAILURE", sprintf("The %s model produced nonfinite probabilities.", label))
  }
  list(p_obs = p_obs, p_treat = p_one, separation = separation,
       formula = paste(formulas, collapse = " ; "), fallback_times = fallback)
}

#' Fit one pooled binary model and return the predicted probability of the
#' OBSERVED value of `yvar`. Used as the fallback of .tt_prob_time_specific().
.tt_prob_of_observed <- function(df, yvar, terms, label) {
  f <- stats::as.formula(paste0(yvar, " ~ ", .tt_rhs(terms)))
  fit <- tryCatch(
    suppressWarnings(stats::glm(f, data = df, family = stats::binomial())),
    error = function(e) NULL)
  if (is.null(fit)) {
    .tt_fail("MS_WEIGHT_FAILURE", sprintf("The %s model could not be fitted.", label))
  }
  p1 <- as.numeric(stats::predict(fit, newdata = df, type = "response"))
  obs <- df[[yvar]]
  p <- ifelse(obs == 1L, p1, 1 - p1)
  if (any(!is.finite(p))) {
    .tt_fail("MS_WEIGHT_FAILURE", sprintf("The %s model produced nonfinite probabilities.", label))
  }
  sep <- .tt_is_separated(fit, p1)
  list(fit = fit, p_obs = p, p_treat = p1, separation = sep,
       formula = paste(deparse(f), collapse = " "))
}

#' Longitudinal stabilized treatment (and, when censoring is present,
#' censoring) weights. `df` is one row per decision time under follow-up, in
#' (.id, .k) order, with .a and .cen present. Returns the raw stabilized
#' cumulative weight per row plus all components for audit.
#' `denominator_exclude` names declared confounders that are deliberately kept
#' OUT of the weight denominator while still being reported in the balance
#' table. Two legitimate uses: a negative-control covariate the analyst wants
#' displayed but not adjusted for, and reproducing a published model that
#' omitted a confounder. It is the only way TT-16 can fire on a correctly
#' specified model, because the balance diagnostic is computed from the
#' denominator's own weights and therefore balances whatever the denominator
#' contains (RULING-7).
build_longitudinal_weights <- function(df, baseline_covars, tv_covars,
                                       lag_term = ".a_lag", stabilized = TRUE,
                                       censor = TRUE, id_col = ".id",
                                       treat_col = ".a", positivity = TRUE,
                                       extra_terms = character(0),
                                       denominator_exclude = character(0)) {
  baseline_covars <- setdiff(baseline_covars, denominator_exclude)
  tv_covars <- setdiff(tv_covars, denominator_exclude)
  # Terms carry no time factor: the models are fitted inside each decision
  # time's own risk set, and only the pooled fallback re-introduces
  # factor(.k) (see .tt_prob_time_specific / RULING-3).
  denom_terms <- c(lag_term, extra_terms, baseline_covars, tv_covars)
  num_terms <- c(lag_term, extra_terms, baseline_covars)
  if (!stabilized) num_terms <- character(0)

  # TT-11: both treatment levels must be observed in every fitted risk set.
  if (positivity) {
    for (k in sort(unique(df$.k))) {
      lv <- unique(df[[treat_col]][df$.k == k])
      if (length(lv) < 2L) {
        .tt_fail("MS_POSITIVITY_VIOLATION",
                 sprintf("At decision time %d only treatment level %s is observed among the %d rows at risk.",
                         k, paste(lv, collapse = "/"), sum(df$.k == k)))
      }
    }
  }

  dmod <- .tt_prob_time_specific(df, treat_col, denom_terms, "treatment denominator")
  nmod <- if (stabilized) .tt_prob_time_specific(df, treat_col, num_terms, "treatment numerator") else
    list(p_obs = rep(1, nrow(df)), p_treat = rep(NA_real_, nrow(df)), separation = FALSE,
         formula = "(unstabilized: numerator fixed at 1)", fit = NULL)

  if (any(dmod$p_obs < 1e-3)) {
    .tt_fail("MS_WEIGHT_FAILURE",
             sprintf("The smallest realized treatment denominator probability is %.3g, below the 0.001 operating floor.",
                     min(dmod$p_obs)))
  }
  if (dmod$separation) {
    .tt_fail("MS_WEIGHT_FAILURE",
             "The treatment denominator model shows perfect separation (a fitted probability is numerically 0 or 1).")
  }

  cen_ratio <- rep(1, nrow(df))
  cmod <- NULL
  cnum <- NULL
  has_cen <- censor && any(df$.cen == 1L)
  if (has_cen) {
    df$.uncens <- as.integer(df$.cen == 0L)
    cmod <- .tt_prob_time_specific(df, ".uncens",
                                   c(treat_col, lag_term, extra_terms, baseline_covars, tv_covars),
                                   "censoring denominator", drop_separating = TRUE)
    cnum <- if (stabilized)
      .tt_prob_time_specific(df, ".uncens",
                             c(treat_col, lag_term, extra_terms, baseline_covars),
                             "censoring numerator", drop_separating = TRUE)
    else list(p_obs = rep(1, nrow(df)), p_treat = rep(NA_real_, nrow(df)), separation = FALSE,
              formula = "(unstabilized: numerator fixed at 1)", fit = NULL)
    if (any(cmod$p_obs < 1e-3)) {
      .tt_fail("MS_WEIGHT_FAILURE",
               sprintf("The smallest realized uncensored probability is %.3g, below the 0.001 operating floor.",
                       min(cmod$p_obs)))
    }
    cen_ratio <- cnum$p_obs / cmod$p_obs
  }

  ratio <- (nmod$p_obs / dmod$p_obs) * cen_ratio
  if (any(!is.finite(ratio))) .tt_fail("MS_WEIGHT_FAILURE", "A per-period weight ratio is nonfinite.")
  # .tt_cumprod_by preserves row order; split()/unlist() would silently reorder
  # by factor level and misalign every weight with its row.
  sw <- .tt_cumprod_by(ratio, df[[id_col]])
  if (any(!is.finite(sw)) || any(sw <= 0)) {
    .tt_fail("MS_WEIGHT_FAILURE", "A cumulative stabilized weight is nonfinite or nonpositive.")
  }
  # RULING-7 (balance diagnostics). Balance at decision time t is assessed with
  # the CURRENT-PERIOD unstabilized weight 1 / P(A_t | history at t), not with
  # the cumulative product. Two reasons, both checked on this module's own
  # fixture. (a) Stabilized cumulative weights keep the numerator's dependence
  # on prior treatment, so a marginal standardized mean difference at t > 0 is
  # not expected to be zero even when the weights are exactly right -- the
  # diagnostic would fire on correct weights. (b) The unstabilized CUMULATIVE
  # product over five decision times is so skewed that a handful of rows
  # dominate every weighted mean, which made the diagnostic worse than useless
  # (an absolute standardized mean difference of 0.87 on a covariate that is
  # balanced by construction). The period weight answers exactly the question
  # TT-16's 0.10 threshold asks: did the time-t treatment model balance the
  # time-t history? The analysis itself still uses the stabilized cumulative
  # weights (spec MUST 11).
  # Only the TREATMENT component enters the balance diagnostic: covariate
  # balance across treatment levels is a property of the treatment model, and
  # folding in a rare-event censoring weight injects variance that has nothing
  # to do with the question the diagnostic asks.
  w_unstab <- 1 / dmod$p_obs
  list(w_raw = sw, ratio = ratio, w_unstabilized = w_unstab,
       p_denom = dmod$p_obs, p_num = nmod$p_obs,
       p_treat_denom = dmod$p_treat, p_treat_num = nmod$p_treat,
       p_uncens_denom = if (has_cen) cmod$p_obs else NULL,
       p_uncens_num = if (has_cen) cnum$p_obs else NULL,
       censoring_used = has_cen,
       formulas = c(treatment_denominator = dmod$formula, treatment_numerator = nmod$formula,
                    censoring_denominator = if (has_cen) cmod$formula else NA_character_,
                    censoring_numerator = if (has_cen) cnum$formula else NA_character_))
}

#' Cumulative product within groups, preserving the input row order. The input
#' MUST already be sorted by (group, time) -- validate_tt_data guarantees this.
.tt_cumprod_by <- function(x, g) {
  out <- numeric(length(x))
  acc <- 1
  for (i in seq_along(x)) {
    if (i == 1L || !identical(g[i], g[i - 1L])) acc <- 1
    acc <- acc * x[i]
    out[i] <- acc
  }
  out
}

#' Primary truncation at the pooled lower/upper percentiles among the rows that
#' enter the outcome model (spec sec 5.2). Cut points are ALWAYS estimated from
#' the sample handed in -- inside a bootstrap replicate that is the replicate's
#' own sample (spec pitfall 14).
truncate_weights <- function(w, lower = 0.01, upper = 0.99) {
  if (!is.finite(lower) || !is.finite(upper) || lower < 0 || upper > 1 || lower >= upper) {
    .tt_fail("MS_INVALID_CONFIG",
             sprintf("Truncation percentiles (%s, %s) are not a valid ordered pair inside [0, 1].",
                     format(lower), format(upper)))
  }
  if (lower <= 0 && upper >= 1) {
    return(list(w = w, lo = NA_real_, hi = NA_real_, n_trunc = 0L, pct_trunc = 0))
  }
  q <- stats::quantile(w, probs = c(lower, upper), names = FALSE, type = 7)
  wt <- pmin(pmax(w, q[1]), q[2])
  n_trunc <- sum(w < q[1] | w > q[2])
  list(w = wt, lo = q[1], hi = q[2], n_trunc = as.integer(n_trunc),
       pct_trunc = 100 * n_trunc / length(w))
}

# --------------------------------------------------- pooled-logistic outcome -
#' Build the pooled-logistic outcome design from a weighted analysis frame.
#' `strategy_col` is the 0/1 strategy indicator for the row (current treatment
#' for MSM, assigned strategy for CCW / sequential).
tt_time_terms <- function(time_terms) {
  tt <- as.character(time_terms %||% c("time"))
  out <- character(0)
  for (t in tt) {
    t <- tolower(trimws(t))
    if (t %in% c("time", "linear")) out <- c(out, ".tvar")
    else if (t %in% c("time_squared", "quadratic")) out <- c(out, "I(.tvar^2)")
    else if (t %in% c("time_cubed", "cubic")) out <- c(out, "I(.tvar^3)")
    else if (t %in% c("factor", "saturated", "time_factor")) out <- c(out, "factor(.tvar)")
    else .tt_fail("MS_INVALID_CONFIG",
                  sprintf("outcome_model.time_terms value '%s' is not one of time, time_squared, time_cubed, factor.", t))
  }
  unique(out)
}

#' Fit the single weighted pooled-logistic outcome model for one event type.
fit_pooled_logistic <- function(df, event_col, strategy_col, time_terms,
                                baseline_adjust = character(0), weights_col = ".w",
                                interaction = TRUE) {
  tt <- tt_time_terms(time_terms)
  rhs <- c(strategy_col, tt, baseline_adjust)
  if (interaction && length(tt)) rhs <- c(rhs, paste0(strategy_col, ":", tt[1]))
  f <- stats::as.formula(paste0(event_col, " ~ ", .tt_rhs(rhs)))
  w <- df[[weights_col]]
  fit <- tryCatch(
    suppressWarnings(stats::glm(f, data = df, family = stats::binomial(), weights = w)),
    error = function(e) NULL)
  if (is.null(fit)) {
    .tt_fail("MS_WEIGHT_FAILURE",
             sprintf("The weighted pooled-logistic model for '%s' could not be fitted.", event_col))
  }
  list(fit = fit, formula = paste(deparse(f), collapse = " "), converged = isTRUE(fit$converged))
}

#' C12: two-sided bootstrap P value by inverting the bootstrap distribution, so
#' it always agrees with the percentile interval. With F the empirical CDF of the
#' replicates (type-7 plotting positions, the same quantile definition that
#' stats::quantile(type = 7) uses for the percentile CI), P = 2 * min(F(null),
#' 1 - F(null)), floored at 2 / (B + 1). `null` is 0 for differences and 1 for
#' ratios (set log = TRUE for ratios: the replicates and the null are put on the
#' log scale first; the result is invariant to that monotone transform). A P
#' below alpha then occurs exactly when the (1 - alpha) percentile interval
#' excludes the null -- the Wald-z-from-bootstrap-SD it replaces could disagree
#' with the interval near the threshold.
tt_boot_p <- function(v, null = 0, log = FALSE) {
  v <- v[is.finite(v)]
  if (log) { v <- base::log(v[v > 0]); null <- base::log(null) }
  n <- length(v)
  if (n < 2L) return(NA_real_)
  sv <- sort(v)
  n_le <- sum(sv <= null)              # replicates at or below the null
  n_lt <- sum(sv < null)               # replicates strictly below the null
  # F just above the null (last position with value <= null), type-7 positions
  f_last <- if (n_le == 0L) 0 else if (n_le >= n) 1 else
    (n_le - 1 + (null - sv[n_le]) / (sv[n_le + 1L] - sv[n_le])) / (n - 1)
  # F just below the null (first position with value >= null)
  j <- n_lt + 1L
  f_first <- if (j > n) 1 else if (sv[j] == null) (j - 1) / (n - 1) else if (j == 1L) 0 else
    (j - 2 + (null - sv[j - 1L]) / (sv[j] - sv[j - 1L])) / (n - 1)
  p <- min(2 * f_last, 2 * (1 - f_first))
  min(1, max(p, 2 / (n + 1)))
}

#' C2: mean cumulative incidence over people, from per-person discrete-time
#' hazards. `hm` is an n (people) x T (periods) matrix of outcome hazards, `hcm`
#' the same for the competing event (or NULL). For each person i:
#'   S_i(t) = prod_{k<=t} (1 - h_ik - hc_ik),  CIF_i(t) = sum_{k<=t} h_ik * S_i(k-1)
#' and the standardised risk is the mean of CIF_i(t) over i. With one shared
#' hazard row this reduces to the usual cumprod / cumsum recursion.
tt_standardized_cif <- function(hm, hcm = NULL) {
  hm <- as.matrix(hm)
  if (is.null(hcm)) hcm <- matrix(0, nrow(hm), ncol(hm))
  hcm <- as.matrix(hcm)
  tot <- pmin(pmax(hm + hcm, 0), 1)
  # per-person recursion, vectorised over people: S_prev is each person's own
  # survival to the start of period k, never a mean-hazard survival
  S_prev <- rep(1, nrow(hm))
  cif <- numeric(ncol(hm))
  acc <- 0
  for (k in seq_len(ncol(hm))) {
    acc <- acc + mean(hm[, k] * S_prev)
    cif[k] <- acc
    S_prev <- S_prev * (1 - tot[, k])
  }
  cif
}

#' Standardize predicted discrete-time hazards to strategy-specific cumulative
#' risk. Averages over the empirical baseline covariate distribution (one row
#' per original subject) at every horizon period. When `competing` is supplied,
#' the cumulative incidence function is built from both cause-specific hazards
#' (never 1 - Kaplan-Meier).
standardize_risk <- function(outcome_fit, base_rows, strategy_col, horizon_periods,
                             competing_fit = NULL) {
  grid <- base_rows[rep(seq_len(nrow(base_rows)), times = length(horizon_periods)), , drop = FALSE]
  grid$.tvar <- rep(horizon_periods, each = nrow(base_rows))
  out <- list()
  for (s in c(0L, 1L)) {
    g <- grid
    g[[strategy_col]] <- s
    h <- as.numeric(stats::predict(outcome_fit$fit, newdata = g, type = "response"))
    hm <- matrix(h, nrow = nrow(base_rows))
    hcm <- NULL
    if (!is.null(competing_fit)) {
      hcv <- as.numeric(stats::predict(competing_fit$fit, newdata = g, type = "response"))
      hcm <- matrix(hcv, nrow = nrow(base_rows))
    }
    # C2 (2026-10): standardise on the RISK scale -- each person's own survival is
    # compounded from that person's hazards, and only then averaged over people
    # (Hernan & Robins, What If, ch. 17). Averaging the hazards first and
    # compounding the mean hazard is not the same thing once baseline covariates
    # make hazards differ between people (Jensen's inequality).
    cif <- tt_standardized_cif(hm, hcm)
    out[[as.character(s)]] <- pmin(pmax(cif, 0), 1)
  }
  list(time = horizon_periods, risk0 = out[["0"]], risk1 = out[["1"]])
}

# --------------------------------------------------------------- CCW route ---
#' Determine, for one subject's observed treatment path, whether each strategy
#' remains compatible at each decision index, and the index of first deviation
#' (NA if the subject never deviates within observed follow-up).
ccw_deviation_index <- function(a_path, strategy) {
  p <- strategy$parsed
  n <- length(a_path)
  if (identical(p$kind, "never_initiate")) {
    dev <- which(a_path == 1L)
    return(if (length(dev)) dev[1] - 1L else NA_integer_)
  }
  if (identical(p$kind, "always_treat")) {
    dev <- which(a_path == 0L)
    return(if (length(dev)) dev[1] - 1L else NA_integer_)
  }
  if (identical(p$kind, "initiate_within")) {
    g <- p$window
    started <- which(a_path == 1L) - 1L          # 0-based indices with treatment
    in_grace <- started[started <= g]
    if (!length(in_grace)) {
      # Never initiated inside the grace window. The clone deviates at the first
      # period AFTER the window in which it is still untreated -- but only if
      # such a period was actually observed. IMMORTAL-TIME TRAP (spec pitfall 7,
      # and a real bug caught on this module's own CCW fixture): clamping the
      # deviation index to the last observed period censors a clone whose
      # follow-up simply ENDED inside the grace window, which deletes exactly
      # the periods that carry its events and manufactures separation in the
      # censoring model at period 0.
      if ((n - 1L) > g) return(as.integer(g + 1L))
      return(NA_integer_)
    }
    s0 <- min(in_grace)
    if (s0 + 1L <= n - 1L) {
      after <- seq.int(s0 + 1L, n - 1L)
      stop_ix <- after[a_path[after + 1L] == 0L]
      if (length(stop_ix)) return(as.integer(stop_ix[1]))
    }
    return(NA_integer_)
  }
  NA_integer_
}

#' Compatible at time zero? (spec sec 4.3: clone only into strategies compatible
#' with the observed history at time zero.)
ccw_compatible_at_zero <- function(a0, strategy) {
  p <- strategy$parsed
  if (identical(p$kind, "never_initiate")) return(a0 == 0L)
  if (identical(p$kind, "always_treat")) return(a0 == 1L)
  if (identical(p$kind, "initiate_within")) {
    if (p$window <= 0L) return(a0 == 1L)
    return(TRUE)
  }
  TRUE
}

#' Expand the analysis frame into clones, one per compatible strategy, with
#' artificial-censoring indicators. Returns the expanded frame plus a clone-flow
#' accounting table.
build_clones <- function(ana, strategies) {
  sids <- names(strategies)
  if (length(sids) != 2L) {
    .tt_fail("MS_NONEXECUTABLE_STRATEGY",
             sprintf("The clone-censor-weight route compares exactly two strategies; %d were declared.",
                     length(sids)))
  }
  sp <- split(seq_len(nrow(ana)), ana$.id)
  pieces <- list()
  flow <- list()
  for (uid in names(sp)) {
    ix <- sp[[uid]]
    if (ana$.elig[ix[1]] != 1L) next
    a_path <- ana$.a[ix]
    for (si in seq_along(sids)) {
      sid <- sids[si]
      if (!ccw_compatible_at_zero(a_path[1], strategies[[sid]])) {
        flow[[length(flow) + 1L]] <- data.frame(original_id = uid, strategy_id = sid,
                                                compatible = FALSE, n_periods = 0L,
                                                artificially_censored = NA,
                                                deviation_period = NA_integer_,
                                                outcome_event = 0L, competing_event = 0L,
                                                stringsAsFactors = FALSE)
        next
      }
      dev <- ccw_deviation_index(a_path, strategies[[sid]])
      last <- if (is.na(dev)) length(ix) - 1L else dev
      keep <- ix[seq_len(last + 1L)]
      pc <- ana[keep, , drop = FALSE]
      pc$.original_id <- uid
      pc$.clone_id <- paste0(uid, "__", sid)
      pc$.strategy_id <- sid
      pc$.assigned <- as.integer(si - 1L)
      pc$.artcens <- 0L
      if (!is.na(dev)) {
        # the clone is artificially censored at the boundary of the deviating
        # interval: events inside that interval do not contribute (spec 5.3.4)
        pc$.artcens[nrow(pc)] <- 1L
        pc$.y[nrow(pc)] <- 0L
        pc$.cmp[nrow(pc)] <- 0L
      }
      pieces[[length(pieces) + 1L]] <- pc
      flow[[length(flow) + 1L]] <- data.frame(
        original_id = uid, strategy_id = sid, compatible = TRUE,
        n_periods = nrow(pc), artificially_censored = !is.na(dev),
        deviation_period = if (is.na(dev)) NA_integer_ else as.integer(dev),
        outcome_event = as.integer(sum(pc$.y)), competing_event = as.integer(sum(pc$.cmp)),
        stringsAsFactors = FALSE)
    }
  }
  if (!length(pieces)) {
    .tt_fail("MS_POSITIVITY_VIOLATION",
             "No eligible individual is compatible with any declared strategy at time zero.")
  }
  out <- do.call(rbind, pieces)
  out <- out[order(out$.clone_id, out$.k), , drop = FALSE]
  rownames(out) <- NULL
  list(clones = out, flow = do.call(rbind, flow))
}

# -------------------------------------------------------- sequential trials --
#' Stack one emulated trial per declared eligibility time. Non-initiators are
#' censored when they initiate; initiators are censored if they stop.
build_sequential_trials <- function(ana) {
  sp <- split(seq_len(nrow(ana)), ana$.id)
  starts <- sort(unique(ana$.k[ana$.elig == 1L]))
  pieces <- list()
  flow <- list()
  for (t0 in starts) {
    for (uid in names(sp)) {
      ix <- sp[[uid]]
      pos <- which(ana$.k[ix] == t0)
      if (!length(pos)) next
      if (ana$.elig[ix[pos]] != 1L) next
      if (pos > 1L && any(ana$.a[ix[seq_len(pos - 1L)]] == 1L)) next  # already initiated
      assigned <- ana$.a[ix[pos]]
      tail_ix <- ix[seq.int(pos, length(ix))]
      a_tail <- ana$.a[tail_ix]
      dev <- if (assigned == 1L) which(a_tail == 0L) else which(a_tail == 1L)
      last <- if (length(dev)) dev[1] - 1L else length(tail_ix)
      keep <- tail_ix[seq_len(max(last, 1L))]
      pc <- ana[keep, , drop = FALSE]
      pc$.original_id <- uid
      pc$.trial_id <- paste0("trial_", t0)
      pc$.trial_start <- t0
      pc$.clone_id <- paste0(uid, "__t", t0)
      pc$.assigned <- as.integer(assigned)
      pc$.strategy_id <- if (assigned == 1L) "initiate_now" else "do_not_initiate_now"
      pc$.artcens <- 0L
      if (length(dev)) {
        pc$.artcens[nrow(pc)] <- 1L
        pc$.y[nrow(pc)] <- 0L
        pc$.cmp[nrow(pc)] <- 0L
      }
      pc$.k <- seq_len(nrow(pc)) - 1L
      pieces[[length(pieces) + 1L]] <- pc
      flow[[length(flow) + 1L]] <- data.frame(
        trial_id = paste0("trial_", t0), trial_start = t0, original_id = uid,
        assigned = as.integer(assigned), n_periods = nrow(pc),
        artificially_censored = length(dev) > 0L,
        outcome_event = as.integer(sum(pc$.y)), stringsAsFactors = FALSE)
    }
  }
  if (!length(pieces)) {
    .tt_fail("MS_POSITIVITY_VIOLATION", "No emulated trial contains an eligible individual.")
  }
  out <- do.call(rbind, pieces)
  out <- out[order(out$.clone_id, out$.k), , drop = FALSE]
  rownames(out) <- NULL
  list(trials = out, flow = do.call(rbind, flow))
}

# ---------------------------------------------------------- lagged treatment -
add_lag_treatment <- function(df, id_col = ".id") {
  g <- df[[id_col]]
  lag <- integer(nrow(df))
  for (i in seq_len(nrow(df))) {
    lag[i] <- if (i == 1L || !identical(g[i], g[i - 1L])) 0L else df$.a[i - 1L]
  }
  df$.a_lag <- lag
  df
}

# ------------------------------------- artificial-censoring weights (CCW) ----
#' Stabilized inverse-probability-of-artificial-censoring weights for cloned
#' data (spec sec 5.3 steps 5-6). Numerator conditions on assigned strategy and
#' baseline covariates; denominator adds the declared time-varying confounders.
#' Natural censoring, when present, contributes a second multiplicative
#' component so the artificial and natural exits stay distinct (MUST 15).
build_censoring_weights <- function(df, baseline_covars, tv_covars,
                                    id_col = ".clone_id", stabilized = TRUE) {
  df$.remain <- as.integer(df$.artcens == 0L)
  ratio <- rep(1, nrow(df))
  # RULING-10 (CCW censoring models): artificial-censoring models are fitted
  # SEPARATELY WITHIN EACH CLONED ARM, following the published CCW tutorials
  # (Maringe 2020, PMID 32386426). Pooling the arms makes the assigned strategy
  # a perfect predictor of who can deviate at all in some periods -- a clone
  # assigned an initiation window with a one-period grace cannot deviate at
  # period 0, so `.assigned` separates the censoring indicator exactly and the
  # fit is unusable. Within an arm the assigned strategy is constant, so the
  # separation cannot arise.
  arm_fit <- function(yv, terms, label) {
    p_o <- rep(NA_real_, nrow(df))
    fs <- character(0)
    seps <- FALSE
    for (arm in sort(unique(df$.assigned))) {
      jx <- which(df$.assigned == arm)
      r <- .tt_prob_time_specific(df[jx, , drop = FALSE], yv, terms,
                                  sprintf("%s (strategy arm %s)", label, arm),
                                  drop_separating = TRUE)
      p_o[jx] <- r$p_obs
      fs <- c(fs, sprintf("arm %s -- %s", arm, r$formula))
      seps <- seps || r$separation
    }
    list(p_obs = p_o, separation = seps, formula = paste(fs, collapse = " ; "))
  }
  formulas <- c(artificial_censoring_denominator = NA_character_,
                artificial_censoring_numerator = NA_character_,
                natural_censoring_denominator = NA_character_,
                natural_censoring_numerator = NA_character_)
  p_denom <- rep(1, nrow(df))
  p_num <- rep(1, nrow(df))
  if (any(df$.artcens == 1L)) {
    dmod <- arm_fit(".remain", c(".a_lag", baseline_covars, tv_covars),
                    "artificial-censoring denominator")
    nmod <- if (stabilized)
      arm_fit(".remain", baseline_covars, "artificial-censoring numerator")
    else list(p_obs = rep(1, nrow(df)), separation = FALSE,
              formula = "(unstabilized: numerator fixed at 1)")
    if (any(dmod$p_obs < 1e-3)) {
      .tt_fail("MS_WEIGHT_FAILURE",
               sprintf("The smallest realized probability of remaining uncensored is %.3g, below the 0.001 operating floor.",
                       min(dmod$p_obs)))
    }
    if (dmod$separation) {
      .tt_fail("MS_WEIGHT_FAILURE",
               "The artificial-censoring denominator model shows perfect separation (a fitted probability is numerically 0 or 1).")
    }
    p_denom <- dmod$p_obs
    p_num <- nmod$p_obs
    ratio <- ratio * (p_num / p_denom)
    formulas[["artificial_censoring_denominator"]] <- dmod$formula
    formulas[["artificial_censoring_numerator"]] <- nmod$formula
  }
  natural <- any(df$.cen == 1L)
  if (natural) {
    df$.uncens <- as.integer(df$.cen == 0L)
    dmod <- arm_fit(".uncens", c(".a_lag", baseline_covars, tv_covars),
                    "natural-censoring denominator")
    nmod <- if (stabilized)
      arm_fit(".uncens", baseline_covars, "natural-censoring numerator")
    else list(p_obs = rep(1, nrow(df)), separation = FALSE,
              formula = "(unstabilized: numerator fixed at 1)")
    ratio <- ratio * (nmod$p_obs / dmod$p_obs)
    formulas[["natural_censoring_denominator"]] <- dmod$formula
    formulas[["natural_censoring_numerator"]] <- nmod$formula
  }
  sw <- .tt_cumprod_by(ratio, df[[id_col]])
  if (any(!is.finite(sw)) || any(sw <= 0)) {
    .tt_fail("MS_WEIGHT_FAILURE", "A cumulative artificial-censoring weight is nonfinite or nonpositive.")
  }
  w_unstab <- 1 / p_denom
  list(w_raw = sw, ratio = ratio, w_unstabilized = w_unstab, p_denom = p_denom, p_num = p_num,
       censoring_used = TRUE, natural_censoring_used = natural, formulas = formulas)
}

# ---------------------------------------------------------------- E-value ----
#' VanderWeele-Ding E-value for a positive ratio-scale estimate (spec sec 5.6).
tt_evalue <- function(rr, lo = NA_real_, hi = NA_real_) {
  if (!is.finite(rr) || rr <= 0) {
    .tt_fail("MS_INVALID_EVALUE", sprintf("The supplied ratio estimate is %s.", format(rr)))
  }
  ev <- function(x) {
    if (!is.finite(x) || x <= 0) return(NA_real_)
    if (x < 1) x <- 1 / x
    x + sqrt(x * (x - 1))
  }
  bound <- NA_real_
  if (is.finite(lo) && is.finite(hi)) {
    bound <- if (lo > 1) ev(lo) else if (hi < 1) ev(hi) else 1
  }
  list(point = ev(rr), bound = bound)
}
