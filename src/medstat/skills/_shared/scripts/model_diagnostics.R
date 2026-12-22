# model_diagnostics.R -- persisted fit diagnostics (WP-I2).
# ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# One record per fitted model slot, written to qc/model_diagnostics.json and
# qc/model_diagnostics.csv, so that a downstream reader (a human, the MCP
# publication review, an automation) never has to refit a model just to learn
# whether it converged, was full rank, had finite standard errors, or was
# separated. Nothing here changes a fit, an estimate or a default: the records
# are read off the fitted objects the module already produced.
#
#   md_fit_record(fit, analysis_id, data, outcome_type, survey, n, warnings,
#                 cluster, lp_cap)           -> one record (named list)
#   md_records_table(records)                -> flat data.frame (CSV shape)
#   md_problems(records)                     -> data.frame(analysis_id, issue)
#   md_write(records, qc_dir, module)        -> writes the two files
#
# Separation (logistic only): the signed-design feasibility LP. Let
# s_i = x_i * (2 y_i - 1) over the distinct rows. A beta with s_i' beta >= 0 for
# every row and sum_i s_i' beta >= 1 exists exactly when the data are completely
# or quasi-completely separated (Albert & Anderson 1984; Konis 2007, the
# linear-programming check implemented in the detectseparation package).
# beta is split into non-negative parts so lpSolve's default bounds apply. If
# lpSolve is missing, the design is too large for the cap, or the solver
# returns an unverifiable status, the field is NULL/NA with a stated reason --
# never a guess.
#
# Covariate-pattern fields are produced only when EVERY right-hand-side
# variable is categorical or binary (then a pattern is a cell of the design);
# otherwise they are NA with the reason stated.

MD_SCHEMA_VERSION <- "medstat.model-diagnostics.v1"
MD_LP_CAP <- 10000L   # lpSolve on ~41k distinct rows (continuous covariates) ran past the 25-min engine timeout; above the cap separation is NA with the reason stated
MD_CELL_FLOOR <- 10L
MD_MAX_WARNINGS <- 20L

.md_na <- function(x) if (is.null(x) || !length(x)) NA else x

.md_family <- function(fit) {
  tryCatch({
    if (inherits(fit, "coxph")) return("cox (partial likelihood)")
    if (inherits(fit, "merMod")) {
      fam <- fit@resp$family
      return(sprintf("%s GLMM (%s link)", fam$family, fam$link))
    }
    if (inherits(fit, "geeglm")) {
      return(sprintf("%s GEE (%s link)", fit$family$family, fit$family$link))
    }
    if (inherits(fit, "glm")) return(sprintf("%s (%s link)", fit$family$family, fit$family$link))
    if (inherits(fit, "lm")) return("gaussian (identity link)")
    class(fit)[1]
  }, error = function(e) class(fit)[1])
}

.md_coef_vcov <- function(fit) {
  if (inherits(fit, "merMod")) {
    return(list(b = lme4::fixef(fit), V = as.matrix(stats::vcov(fit))))
  }
  V <- stats::vcov(fit)
  if (!is.matrix(V)) V <- as.matrix(V)
  list(b = stats::coef(fit), V = V)
}

.md_converged <- function(fit, warns) {
  tryCatch({
    if (inherits(fit, "merMod")) {
      code <- as.numeric(fit@optinfo$conv$opt)
      msgs <- fit@optinfo$conv$lme4$messages
      return(if (!length(code) || !is.finite(code)) NA else code == 0 && !length(msgs))
    }
    if (inherits(fit, "geeglm")) {
      e <- fit$geese$error
      return(if (is.null(e)) NA else isTRUE(as.numeric(e) == 0))
    }
    if (inherits(fit, "coxph")) {
      # survival signals non-convergence (and a coefficient heading to
      # infinity) only through warnings; the fit object carries no flag.
      return(!any(grepl("converge|Ran out of iterations", warns, ignore.case = TRUE)))
    }
    if (inherits(fit, "glm")) {
      cv <- fit$converged
      return(if (is.null(cv)) NA else isTRUE(cv))
    }
    if (inherits(fit, "lm")) return(TRUE)
    NA
  }, error = function(e) NA)
}

.md_is_categorical <- function(x) {
  if (is.factor(x) || is.character(x) || is.logical(x)) return(TRUE)
  is.numeric(x) && length(unique(x[!is.na(x)])) <= 2L
}

# 0/1 numeric response from a model frame, or NULL when the response is not a
# plain binary outcome.
.md_binary_response <- function(fit) {
  y <- tryCatch(stats::model.response(stats::model.frame(fit)), error = function(e) NULL)
  if (is.null(y) || is.matrix(y)) return(NULL)
  if (is.logical(y)) y <- as.numeric(y)
  else if (is.factor(y)) { if (nlevels(y) != 2L) return(NULL); y <- as.numeric(y) - 1 }
  else y <- as.numeric(y)
  if (any(is.na(y)) || !all(y %in% c(0, 1))) return(NULL)
  y
}

.md_separation <- function(fit, mm, lp_cap) {
  if (is.null(mm)) return(list(value = NA, reason = "the design matrix could not be extracted"))
  y <- .md_binary_response(fit)
  if (is.null(y)) return(list(value = NA, reason = "the response is not a plain 0/1 outcome"))
  if (length(y) != nrow(mm)) return(list(value = NA, reason = "response and design matrix differ in length"))
  if (!requireNamespace("lpSolve", quietly = TRUE)) {
    return(list(value = NA, reason = "package lpSolve is not installed on this platform"))
  }
  signed <- unique(mm * (2 * y - 1))
  if (nrow(signed) > lp_cap) {
    return(list(value = NA, reason = sprintf("%d distinct design rows exceed the LP size cap of %d",
                                             nrow(signed), lp_cap)))
  }
  mat <- cbind(signed, -signed)
  lp <- tryCatch(lpSolve::lp("min", rep(0, ncol(mat)), rbind(mat, colSums(mat)),
                             c(rep(">=", nrow(mat)), ">="), c(rep(0, nrow(mat)), 1)),
                 error = function(e) NULL)
  if (is.null(lp)) return(list(value = NA, reason = "the LP solver raised an error"))
  sep <- if (lp$status == 0) TRUE else if (lp$status == 2) FALSE else NA
  if (identical(sep, TRUE)) {
    margin <- as.vector(mat %*% lp$solution)
    if (min(margin) < -1e-7 || sum(margin) < 1 - 1e-7) sep <- NA
  }
  if (is.na(sep)) {
    return(list(value = NA, reason = sprintf("the LP solver returned status %s, which cannot be verified", lp$status)))
  }
  list(value = sep, reason = NA_character_)
}

.md_patterns <- function(fit, lp_floor = MD_CELL_FLOOR) {
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  y <- .md_binary_response(fit)
  if (is.null(mf) || is.null(y)) {
    return(list(all_both = NA, any_below = NA, reason = "the model frame or a plain 0/1 response is unavailable"))
  }
  labels <- attr(stats::terms(fit), "term.labels")
  if (!length(labels)) {
    return(list(all_both = NA, any_below = NA, reason = "the model has no right-hand-side variable"))
  }
  if (!all(labels %in% names(mf))) {
    return(list(all_both = NA, any_below = NA,
                reason = "the model has terms that are not single variables (interactions or transformations)"))
  }
  d <- mf[, labels, drop = FALSE]
  cat_ok <- vapply(d, .md_is_categorical, logical(1))
  if (!all(cat_ok)) {
    return(list(all_both = NA, any_below = NA,
                reason = sprintf("not every right-hand-side variable is categorical or binary (continuous: %s)",
                                 paste(names(d)[!cat_ok], collapse = ", "))))
  }
  patterns <- interaction(d, drop = TRUE, lex.order = TRUE)
  ct <- table(patterns, factor(y, levels = c(0, 1)))
  list(all_both = all(ct > 0), any_below = any(ct < lp_floor), reason = NA_character_)
}

#' One diagnostics record for one fitted model slot.
#'
#' fit            the fitted object (glm, svyglm, coxph, svycoxph, lm, glmer, geeglm)
#' analysis_id    the slot name ("model1", "model3", "rcs_primary", ...)
#' outcome_type   "logistic" | "cox" | "linear" | "poisson" | other label
#' survey         TRUE for a design-weighted fit (separation and pattern
#'                counts are then NA with a stated reason)
#' n              analysed rows (NA when unknown)
#' warnings       fit-time warning messages captured by the caller
#' cluster        TRUE for a clustered (GLMM / GEE) fit
md_fit_record <- function(fit, analysis_id, data = NULL, outcome_type = NA_character_,
                          survey = FALSE, n = NA_integer_, warnings = character(0),
                          cluster = FALSE, lp_cap = MD_LP_CAP) {
  cv <- tryCatch(.md_coef_vcov(fit), error = function(e) NULL)
  b <- if (is.null(cv)) numeric(0) else cv$b
  se <- if (is.null(cv)) numeric(0) else suppressWarnings(sqrt(diag(cv$V)))
  mm <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  if (!is.matrix(mm) || !ncol(mm) || !nrow(mm)) mm <- NULL
  if (!is.null(mm)) {
    parameters <- ncol(mm); rank <- qr(mm)$rank
  } else {
    parameters <- length(b); rank <- sum(is.finite(b))
  }
  logistic <- identical(outcome_type, "logistic") && inherits(fit, "glm") &&
    !inherits(fit, c("geeglm", "negbin")) &&
    isTRUE(fit$family$family %in% c("binomial", "quasibinomial"))

  sep <- list(value = NA, reason = NA_character_)
  pat <- list(all_both = NA, any_below = NA, reason = NA_character_)
  if (!logistic) {
    why <- "defined for plain logistic (binomial) fits only"
    sep$reason <- why; pat$reason <- why
  } else if (isTRUE(survey)) {
    why <- "survey-weighted fit: not defined for a design-weighted pseudo-likelihood"
    sep$reason <- why; pat$reason <- why
  } else if (isTRUE(cluster)) {
    why <- "clustered fit: not defined for this route"
    sep$reason <- why; pat$reason <- why
  } else {
    sep <- .md_separation(fit, mm, lp_cap)
    pat <- .md_patterns(fit)
  }
  warns <- unique(substr(as.character(warnings), 1L, 300L))
  if (length(warns) > MD_MAX_WARNINGS) {
    warns <- c(warns[seq_len(MD_MAX_WARNINGS)],
               sprintf("... %d further distinct warning(s) omitted", length(warns) - MD_MAX_WARNINGS))
  }
  list(
    analysis_id = analysis_id,
    n = if (length(n) && is.finite(suppressWarnings(as.numeric(n)))) as.integer(n) else NA_integer_,
    outcome_model_family = .md_family(fit),
    survey_weighted = isTRUE(survey),
    converged = .md_converged(fit, warns),
    rank = as.integer(rank),
    parameters = as.integer(parameters),
    full_rank = isTRUE(rank == parameters),
    finite_coefficients = length(b) > 0 && all(is.finite(b)),
    finite_standard_errors = length(se) > 0 && all(is.finite(se)),
    warnings = warns,
    complete_or_quasi_separation = sep$value,
    separation_reason = sep$reason,
    all_covariate_patterns_have_events_and_nonevents = pat$all_both,
    any_covariate_pattern_cell_below10 = pat$any_below,
    covariate_pattern_reason = pat$reason
  )
}

md_records_table <- function(records) {
  if (!length(records)) return(data.frame())
  rows <- lapply(records, function(r) {
    r$warnings <- if (length(r$warnings)) paste(r$warnings, collapse = " | ") else NA_character_
    as.data.frame(lapply(r, function(v) if (is.null(v) || !length(v)) NA else v),
                  stringsAsFactors = FALSE, check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Problems worth a QC finding: one row per (slot, issue).
md_problems <- function(records) {
  out <- list()
  add <- function(id, issue) out[[length(out) + 1L]] <<- data.frame(analysis_id = id, issue = issue,
                                                                  stringsAsFactors = FALSE)
  for (r in records) {
    id <- r$analysis_id
    if (isFALSE(r$converged)) add(id, "the fit did not converge")
    if (isFALSE(r$full_rank)) add(id, sprintf("the design is rank deficient (rank %s of %s parameters)", r$rank, r$parameters))
    if (isFALSE(r$finite_coefficients)) add(id, "at least one coefficient is not finite")
    if (isFALSE(r$finite_standard_errors)) add(id, "at least one standard error is not finite")
    if (isTRUE(r$complete_or_quasi_separation)) add(id, "complete or quasi-complete separation was detected (linear-programming check)")
  }
  if (!length(out)) return(data.frame(analysis_id = character(0), issue = character(0), stringsAsFactors = FALSE))
  do.call(rbind, out)
}

#' Write qc/model_diagnostics.json and qc/model_diagnostics.csv under `qc_dir`.
#' Returns the written paths (JSON is skipped, with a note, if jsonlite is absent).
md_write <- function(records, qc_dir, module) {
  dir.create(qc_dir, showWarnings = FALSE, recursive = TRUE)
  tab <- md_records_table(records)
  csv_path <- file.path(qc_dir, "model_diagnostics.csv")
  utils::write.csv(tab, csv_path, row.names = FALSE, na = "")
  paths <- list(csv = csv_path, json = NA_character_)
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    lp_version <- if (requireNamespace("lpSolve", quietly = TRUE))
      as.character(utils::packageVersion("lpSolve")) else NA_character_
    doc <- list(schema_version = MD_SCHEMA_VERSION, module = module,
                separation_method = "signed-design feasibility LP (lpSolve)",
                lpsolve_version = lp_version, lp_row_cap = MD_LP_CAP,
                cell_floor = MD_CELL_FLOOR, records = unname(records))
    json_path <- file.path(qc_dir, "model_diagnostics.json")
    writeLines(jsonlite::toJSON(doc, auto_unbox = TRUE, digits = 8, pretty = TRUE,
                                null = "null", na = "null"), json_path)
    paths$json <- json_path
  }
  paths
}
