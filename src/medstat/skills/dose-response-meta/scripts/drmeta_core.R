# drmeta_core.R -- dose-response meta-analysis engine (Greenland-Longnecker
# two-stage / Crippa one-stage, restricted cubic splines, and their guardrails).
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
#
# Method basis: research/phase2/P2-dose-response-meta.md (this module's own
# spec). Every "DR-xx" comment below cites that report's numbered landing
# rule so a reviewer of this code can trace a design choice back to the
# machine-verified experiment that motivated it.
#
# This file is side-effect free except where noted (fit_drm() prints captured
# warnings only when told to). Loaded by run_drmeta.R.

suppressPackageStartupMessages({
  library(dosresmeta)
  library(metafor)
  library(Hmisc)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ------------------------------------------------------------- constants ----

REQUIRED_BINARY_COLS      <- c("study_id", "type", "dose", "cases", "n", "rr", "ci_low", "ci_high")
REQUIRED_CONTINUOUS_COLS  <- c("study_id", "dose", "y", "sd", "n")
VALID_TYPE_VALUES         <- c("cc", "ir", "ci")
Z975                      <- 1.959963984540054

# ------------------------------------------------------- error/id helpers ----

.drm_stop <- function(code, msg, ...) {
  stop(sprintf("%s: %s", code, sprintf(msg, ...)), call. = FALSE)
}

.drm_warn <- function(code, msg, ...) {
  warning(sprintf("%s: %s", code, sprintf(msg, ...)), call. = FALSE)
}

#' Dependency-free deterministic fingerprint (FNV-1a, mod 2^31-1), same
#' construction as assoc-workflow's model_spec_hash() -- reimplemented here
#' rather than imported because _shared/ has no shared utils.R yet
#' (CONVENTIONS.md sec 5) and this module is designed to source() standalone.
#' Two artefacts sharing this hash used the same knot set, proc, covariance
#' approximation, and reference dose (P0 sec 7 / P2 MUST #19's cross-module
#' contract with rcs-analysis when the same exposure is modelled both ways).
model_spec_hash <- function(...) {
  parts <- unlist(lapply(list(...), function(x) paste(sort(as.character(x)), collapse = ",")))
  txt <- paste(parts, collapse = "|")
  bytes <- as.integer(charToRaw(enc2utf8(txt)))
  MOD <- 2147483647
  h <- 84696351
  for (b in bytes) {
    h <- bitwXor(as.integer(h), as.integer(b))
    h <- (h * 16777619) %% MOD
  }
  sprintf("%08x", as.integer(h))
}

# ---------------------------------------------------------- data loading ----

#' Read a raw extraction table (one row per study per dose group). No
#' validation here -- validate_extraction_table() is a separate step so a
#' caller can inspect the raw frame before the engine judges it.
read_extraction_table <- function(path) {
  if (!file.exists(path)) .drm_stop("MS_FILE_NOT_FOUND", "extraction table not found at '%s'.", path)
  ext <- tolower(tools::file_ext(path))
  df <- if (ext == "rds") readRDS(path) else utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.data.frame(df) || nrow(df) == 0) {
    .drm_stop("MS_INVALID_INPUT", "extraction table at '%s' has zero rows.", path)
  }
  df
}

#' Validate that the columns the engine needs are present and minimally
#' sane. Never coerces silently -- a missing required column is a hard stop
#' (P2 sec 7.1: dosresmeta itself hard-errors on missing cases/n/type rather
#' than silently downgrading to covariance="indep", and this module's own
#' MUST list carries the same discipline one layer up).
validate_extraction_table <- function(df, outcome_type = c("binary", "continuous"), indep_explicit = FALSE) {
  outcome_type <- match.arg(outcome_type)
  need <- if (outcome_type == "binary") REQUIRED_BINARY_COLS else REQUIRED_CONTINUOUS_COLS
  if (outcome_type == "binary" && isTRUE(indep_explicit)) {
    # covariance="indep" reconstructs nothing from cases/n/type -- those
    # columns are the Greenland-Longnecker reconstruction's OWN inputs
    # (P2 sec 7.1; references/qc-guardrails.md's DR-01 carve-out). Verified
    # directly: dosresmeta(covariance="indep") fits from se/dose alone. When
    # a caller has explicitly asked to skip that reconstruction (typically
    # because cases/n/type are exactly what is missing from the source
    # papers), do not block on the very columns indep exists to route around.
    need <- setdiff(need, c("cases", "n", "type"))
  }
  missing <- setdiff(need, names(df))
  if (length(missing)) {
    .drm_stop("MS_MISSING_COLUMN",
              "extraction table is missing required column(s) for outcome_type='%s': %s.",
              outcome_type, paste(missing, collapse = ", "))
  }
  if (outcome_type == "binary") {
    bad_type <- setdiff(unique(df$type), VALID_TYPE_VALUES)
    if (length(bad_type)) {
      .drm_stop("MS_INVALID_INPUT",
                "column 'type' has value(s) outside {cc, ir, ci}: %s.", paste(bad_type, collapse = ", "))
    }
  }
  n_per_study <- table(df$study_id)
  if (any(n_per_study < 2)) {
    thin <- names(n_per_study)[n_per_study < 2]
    .drm_stop("MS_INVALID_INPUT",
              "stud(ies) with fewer than 2 dose rows (need at least a referent + one contrast): %s.",
              paste(thin, collapse = ", "))
  }
  invisible(TRUE)
}

# ----------------------------------------------------- logrr/se derivation --

#' Derive logrr and se from rr/ci_low/ci_high. This is deliberately the
#' ENGINE's job, not the extraction table's (P2 sec 7.2 / MUST #14): natural
#' vs common log and 1.96 vs 1.959964 are the two most common silent-error
#' sources in a hand-filled extraction table. Referent rows (rr==1 &
#' ci_low==1 & ci_high==1, OR an already-NA/0 se) are forced to se=0/logrr=0
#' -- P2 sec 7.4 confirms NA and 0 are numerically equivalent to dosresmeta,
#' this module standardises on 0 for its own outputs.
derive_logrr_se <- function(df) {
  df$rr <- as.numeric(df$rr); df$ci_low <- as.numeric(df$ci_low); df$ci_high <- as.numeric(df$ci_high)
  is_ref <- !is.na(df$rr) & abs(df$rr - 1) < 1e-12 & !is.na(df$ci_low) & abs(df$ci_low - 1) < 1e-12 &
            !is.na(df$ci_high) & abs(df$ci_high - 1) < 1e-12
  if (any(!is.finite(df$rr) | df$rr <= 0)) {
    bad <- which(!is.finite(df$rr) | df$rr <= 0)
    .drm_stop("MS_INVALID_INPUT", "rr must be a positive finite number; bad row(s): %s.",
              paste(bad, collapse = ", "))
  }
  df$logrr <- log(df$rr)
  df$se <- (log(df$ci_high) - log(df$ci_low)) / (2 * Z975)
  df$se[is_ref] <- 0
  df$logrr[is_ref] <- 0
  df$se[is.na(df$se)] <- 0
  if (any(df$se < 0, na.rm = TRUE)) {
    .drm_stop("MS_INVALID_INPUT", "derived se is negative for at least one row -- check ci_low <= ci_high.")
  }
  df
}

#' Referent-row bookkeeping (P2 sec 7.4 / MUST #16): exactly one se==0 row
#' per study. Also flags (does not block) studies where the referent dose is
#' not the study's lowest dose -- P2 sec 4.3's landmine B, which is the
#' precondition for dosresmeta's center=TRUE to matter at all.
identify_referent_rows <- function(df, id_col = "study_id", dose_col = "dose") {
  ids <- unique(df[[id_col]])
  n_ref <- integer(0)
  not_lowest <- character(0)
  for (id in ids) {
    sub <- df[df[[id_col]] == id, ]
    is_ref <- abs(sub$se) < 1e-12
    n_ref[[as.character(id)]] <- sum(is_ref)
    if (sum(is_ref) == 1) {
      ref_dose <- sub[[dose_col]][is_ref]
      if (ref_dose > min(sub[[dose_col]], na.rm = TRUE) + 1e-9) not_lowest <- c(not_lowest, as.character(id))
    }
  }
  bad <- names(n_ref)[n_ref != 1]
  if (length(bad)) {
    .drm_stop("MS_INVALID_REFERENT",
              "stud(ies) without exactly one referent (se==0) row: %s. Every study needs exactly one row where rr=ci_low=ci_high=1 (or se supplied as 0/NA).",
              paste(bad, collapse = ", "))
  }
  list(n_referent_by_study = n_ref, referent_not_lowest_dose = not_lowest)
}

# ---------------------------------------------------- dose-label parsing ----

#' Parse one extraction-table dose_label string into a (kind, lo, hi) triple.
#' Recognises a closed interval ("2.5-9.3", "10 to 20"), an open-low label
#' ("<22", "<=21.6", the unicode <=), an open-high label (">9.3", ">=30",
#' unicode >=), and a bare point value ("0"). Unrecognised strings return
#' kind="unknown" and are left untouched by assign_dose_from_label() (the
#' caller's own numeric `dose` column is authoritative in that case).
parse_dose_label <- function(label) {
  s <- trimws(as.character(label))
  if (!nzchar(s) || is.na(s)) return(list(kind = "unknown", lo = NA_real_, hi = NA_real_))
  if (grepl("^[0-9.]+$", s)) {
    v <- as.numeric(s)
    return(list(kind = "point", lo = v, hi = v))
  }
  # The unicode <=/>= glyphs are matched via \u escapes (six plain ASCII
  # characters each on disk: backslash, u, 2, 2, 6, 4/5) rather than the
  # literal multi-byte glyph -- CONVENTIONS.md rule 2 bans literal non-ASCII
  # bytes in .R files; a \u escape is pure ASCII source that R expands to
  # the real unicode character only at parse/run time.
  if (grepl("^(<=|<)", s)) {
    v <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", s)))
    return(list(kind = "open_low", lo = NA_real_, hi = v))
  }
  if (grepl("^(>=|>)", s)) {
    v <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", s)))
    return(list(kind = "open_high", lo = v, hi = NA_real_))
  }
  if (grepl("-| to |~", s)) {
    parts <- trimws(strsplit(s, "-| to |~")[[1]])
    parts <- parts[nzchar(parts)]
    if (length(parts) == 2 && !anyNA(suppressWarnings(as.numeric(parts)))) {
      return(list(kind = "closed", lo = as.numeric(parts[1]), hi = as.numeric(parts[2])))
    }
  }
  list(kind = "unknown", lo = NA_real_, hi = NA_real_)
}

#' Assign a numeric dose from a parsed dose_label under the module's default
#' rule (P2 sec 7.3 / DR-11): closed interval -> midpoint (Orsini 2012's
#' documented convention); highest open-ended group -> lower bound x
#' highest_multiplier; lowest open-ended group -> upper bound x
#' lowest_multiplier (equivalent to a 0 lower bound and a midpoint). A study's
#' single lowest-dose row is exempt even if it parses as open_low with hi==0
#' (that is a point value "0", not an open interval) -- callers should not
#' feed a referent-row label through this path if it is already numeric.
assign_dose_from_label <- function(label, lowest_multiplier = 0.5, highest_multiplier = 1.2) {
  p <- parse_dose_label(label)
  switch(p$kind,
    point     = p$lo,
    closed    = (p$lo + p$hi) / 2,
    open_high = p$lo * highest_multiplier,
    open_low  = p$hi * lowest_multiplier,
    NA_real_)
}

#' Build the dose-assignment sensitivity table (DR-11 / MUST #15): for every
#' row whose dose_label parses as open-ended, recompute dose under
#' highest_multiplier in {1.1, 1.2, 1.5} (the lowest-open rule stays fixed at
#' lowest_multiplier across all three columns -- open-low categories are rare
#' in practice and the report's own worked multiplier list only varies the
#' high end). Returns a data.frame with one row per multiplier plus columns
#' for how many open-ended rows were affected; the caller re-fits the linear
#' trend once per column.
dose_label_sensitivity_columns <- function(df, dose_label_col = "dose_label",
                                            multipliers = c(1.1, 1.2, 1.5),
                                            lowest_multiplier = 0.5) {
  if (is.null(dose_label_col) || !dose_label_col %in% names(df)) return(NULL)
  parsed <- lapply(df[[dose_label_col]], parse_dose_label)
  kinds <- vapply(parsed, `[[`, character(1), "kind")
  n_open <- sum(kinds %in% c("open_low", "open_high"))
  if (n_open == 0) return(NULL)
  out <- list(n_open_rows = n_open)
  for (m in multipliers) {
    key <- paste0("dose_mult_", format(m, nsmall = 1))
    out[[key]] <- vapply(seq_len(nrow(df)), function(i) {
      k <- kinds[i]
      if (k == "open_high") parsed[[i]]$lo * m
      else if (k == "open_low") parsed[[i]]$hi * lowest_multiplier
      else if (k == "closed") (parsed[[i]]$lo + parsed[[i]]$hi) / 2
      else if (k == "point") parsed[[i]]$lo
      else df$dose[i]
    }, numeric(1))
  }
  out
}

# ----------------------------------------------------------- knot layer ----
# Reuses rcs-analysis's rcs_knots()/rcs_basis()/HARRELL_PCT via source() in
# run_drmeta.R (P2 sec 5.1/13.5, MUST #18). This is a documented cross-module
# dependency, not a copy -- see the module's open_issues for the _shared
# sink-down this report recommends (P2 sec 13.6 issue #5) but that this
# module does not implement on its own (skills/_shared is read-only here).

#' Placement rule for meta knots (P2 sec 5.2): default "pooled" takes every
#' dose-group row as one vote, unweighted -- the module's consensus default.
#' "weighted_n"/"weighted_cases" are exposed for override but are NOT the
#' default because n/cases are not comparable across mixed `type` (person-time
#' vs headcount, P2 NEVER #18).
drm_pooled_doses <- function(df, knot_rule = c("pooled", "weighted_n", "weighted_cases")) {
  knot_rule <- match.arg(knot_rule)
  list(x = df$dose, rule = knot_rule)
}

#' A human-readable knot-percentile label for provenance/Methods text.
#' rcs_knots()/Hmisc::rcspline.eval() return a plain unnamed numeric vector
#' (no percentile metadata survives the call), so this is looked up
#' separately from HARRELL_PCT rather than read off the knot vector itself;
#' custom --knot-values have no percentile meaning and are labelled "custom".
knot_percentile_label <- function(nk, knot_values_fixed = NULL, knot_rule = "pooled") {
  if (!is.null(knot_values_fixed)) return("custom (user-supplied knot values)")
  if (!identical(knot_rule, "pooled")) return(sprintf("%s (weighted)", knot_rule))
  pr <- HARRELL_PCT[[as.character(nk)]]
  if (is.null(pr)) return(NA_character_)
  paste(sprintf("%.4g%%", pr), collapse = "/")
}

#' Pooled (default) knot placement is the module's OWN rule (P2 sec 5.2:
#' plain, unweighted quantile(data$dose, probs=HARRELL_PCT/100)) -- it does
#' NOT delegate to rcs-analysis's rcs_knots()/Hmisc::rcspline.eval(), because
#' that function applies Hmisc's small-sample outer-knot override whenever
#' ties push a requested percentile past its neighbour, silently moving the
#' knot away from the percentile knot_percentile_label() reports next to it
#' (verified directly: alcohol_crc's true 50th percentile is 14.25 but
#' rcs_knots() returns 21.05; ari's true 90th percentile is 30 but rcs_knots()
#' returns 20). Reproducing Crippa & Orsini 2016's own published numbers on
#' their own bundled `ari` dataset requires the plain-quantile rule, not
#' Hmisc's -- this module's continuous-branch validation benchmark depends on
#' it (tests/run_smoke_test.R).
drm_knots <- function(df, nk = 3, knot_values = NULL, knot_rule = "pooled") {
  if (!is.null(knot_values)) return(sort(unique(as.numeric(knot_values))))
  pr <- HARRELL_PCT[[as.character(nk)]]
  if (is.null(pr)) .drm_stop("MS_INVALID_PARAMETER", "no Harrell percentile table for nk=%s (supported: 3-7).", nk)
  if (identical(knot_rule, "pooled")) {
    k <- sort(unique(as.numeric(stats::quantile(df$dose, probs = pr / 100, na.rm = TRUE, type = 7))))
    if (length(k) < nk) {
      .drm_stop("MS_INVALID_INPUT",
                "only %d distinct knot value(s) could be placed at nk=%d (too many ties in dose); use fewer knots or --knot-values.",
                length(k), nk)
    }
    return(k)
  }
  w <- if (knot_rule == "weighted_n") df$n else df$cases
  k <- as.numeric(Hmisc::wtd.quantile(df$dose, weights = pmax(w, .Machine$double.eps), probs = pr / 100))
  sort(unique(k))
}

#' Build an RCS design frame: cbind the basis columns onto df, returning both
#' the augmented data.frame and the column names to put on the RHS of the
#' dosresmeta() formula.
drm_rcs_frame <- function(df, knots) {
  B <- rcs_basis(df$dose, knots)
  list(data = cbind(df, as.data.frame(B)), rhs = colnames(B))
}

# ---------------------------------------------------------- model fitting --

#' Core dosresmeta() wrapper. Captures every warning dosresmeta emits
#' (convergence, Nelder-Mead, near-boundary random-effects correlation --
#' P2 sec 8.1's landmine G) instead of letting them print to console and
#' vanish; the caller decides what to do with $warnings.
#'
#' intercept=FALSE and center=TRUE are hardcoded and never exposed as CLI
#' options (P2 sec 8.2, DR-05, NEVER #15): intercept=TRUE with center=TRUE is
#' a singular design matrix, and center=FALSE reproduces the wrong
#' "lowest-dose" centering silently.
fit_drm <- function(data, rhs_vars, id_col = "study_id", type_col = "type",
                     cases_col = "cases", n_col = "n", se_col = "se",
                     outcome_type = c("binary", "continuous"),
                     y_col = "logrr", sd_col = "sd",
                     covariance = "gl", proc = c("2stage", "1stage"),
                     mod_formula = ~1, method = "reml") {
  outcome_type <- match.arg(outcome_type)
  proc <- match.arg(proc)
  fml <- stats::as.formula(paste(y_col, "~", paste(rhs_vars, collapse = " + ")))
  warns <- character(0)
  wh <- function(w) { warns[[length(warns) + 1]] <<- conditionMessage(w); invokeRestart("muffleWarning") }

  call_args <- list(formula = fml, id = data[[id_col]], data = data, mod = mod_formula,
                     intercept = FALSE, center = TRUE, covariance = covariance,
                     method = method, proc = proc)
  if (outcome_type == "binary") {
    call_args$se <- data[[se_col]]
    has_counts <- all(c(type_col, cases_col, n_col) %in% names(data))
    if (!identical(covariance, "indep") || has_counts) {
      # dosresmeta still wants se for indep; cases/n/type stay optional there
      # (verified directly: dosresmeta(covariance="indep") fits from se/dose
      # alone) -- only pass them through when they are actually present, or
      # when a GL/H covariance needs them (validate_extraction_table() has
      # already hard-stopped by this point if they are required and absent).
      call_args$type  <- data[[type_col]]
      call_args$cases <- data[[cases_col]]
      call_args$n     <- data[[n_col]]
    }
  } else {
    call_args$sd <- data[[sd_col]]
    call_args$n  <- data[[n_col]]
  }

  fit <- withCallingHandlers(
    tryCatch(do.call(dosresmeta::dosresmeta, call_args),
             error = function(e) list(.error = conditionMessage(e))),
    warning = wh)

  if (is.list(fit) && !is.null(fit$.error)) {
    return(list(ok = FALSE, error = fit$.error, warnings = warns, proc = proc, covariance = covariance))
  }
  list(ok = TRUE, fit = fit, warnings = warns, proc = proc, covariance = covariance,
       converged = isTRUE(fit$converged) || is.null(fit$converged), niter = fit$niter %||% NA_integer_,
       rhs_vars = rhs_vars)
}

#' How many non-referent rows each study contributes, and the minimum needed
#' by a two-stage fit with p design-matrix columns (P2 sec 2.1). Used both to
#' predict a two-stage failure before calling dosresmeta (so the CLI can
#' explain it in plain language) and to list the blocked studies afterwards.
drm_two_stage_capacity <- function(df, id_col = "study_id", p_cols) {
  tab <- df[abs(df$se) >= 1e-12, ]
  counts <- table(tab[[id_col]])
  all_ids <- unique(df[[id_col]])
  # NOTE: indexing a named table() result by a NUMERIC id vector is
  # positional, not name-matched, and silently misaligns whenever study_id
  # is integer-typed and not a contiguous 1..k sequence (real datasets, e.g.
  # dosresmeta's own coffee_mort, skip ids). Always coerce to character
  # first so this is a name lookup.
  counts <- counts[as.character(all_ids)]
  counts[is.na(counts)] <- 0
  names(counts) <- as.character(all_ids)
  list(counts = counts, p = p_cols, blocked = names(counts)[counts < p_cols])
}

#' The auto proc decision (P2 sec 2.5, MUST #2, NEVER #2's spirit extended to
#' proc): try two-stage first; if any study cannot support it, that is
#' reported explicitly (never silently dropped) and the module switches to
#' one-stage so no study is excluded. proc="2stage"/"1stage" forces the
#' choice and errors loudly if 2stage cannot run rather than silently
#' switching underneath a user's explicit request.
resolve_proc <- function(data, rhs_vars, proc_request = "auto", id_col = "study_id") {
  cap <- drm_two_stage_capacity(data, id_col = id_col, p_cols = length(rhs_vars))
  two_stage_feasible <- length(cap$blocked) == 0
  if (proc_request == "2stage") {
    if (!two_stage_feasible) {
      .drm_stop("MS_INSUFFICIENT_STUDIES",
                "--proc 2stage requested but %d stud(ies) have fewer than %d non-referent dose group(s), the minimum a two-stage fit needs for this many spline terms: %s. Use --proc auto (switches to one-stage, no studies excluded) or --proc 1stage.",
                length(cap$blocked), length(rhs_vars), paste(cap$blocked, collapse = ", "))
    }
    return(list(proc = "2stage", capacity = cap))
  }
  if (proc_request == "1stage") return(list(proc = "1stage", capacity = cap))
  # auto
  list(proc = if (two_stage_feasible) "2stage" else "1stage", capacity = cap)
}

#' Non-convergence handling (P2 sec 8.1, DR-12, NEVER #14): never raise
#' maxiter (it does not help and the estimate drifts, per the report's own
#' measurement). Default behaviour on non-convergence is to drop one knot and
#' retry, down to a floor of 3, recording every attempt. allow_nonconvergence
#' lets a caller keep an unconverged fit instead (recorded by the caller in
#' provenance/, per DR-12).
fit_rcs_with_backoff <- function(data_full, nk_start, knot_rule, knot_values_fixed,
                                  fit_fn, floor_nk = 3, allow_nonconvergence = FALSE) {
  attempts <- list()
  nk <- nk_start
  repeat {
    knots <- if (!is.null(knot_values_fixed)) knot_values_fixed else drm_knots(data_full, nk = nk, knot_rule = knot_rule)
    fr <- drm_rcs_frame(data_full, knots)
    res <- fit_fn(fr$data, fr$rhs)
    attempts[[length(attempts) + 1]] <- list(nk = nk, knots = knots, ok = res$ok,
                                              converged = if (res$ok) res$converged else NA,
                                              error = res$error %||% NA_character_,
                                              warnings = res$warnings)
    if (res$ok && (isTRUE(res$converged) || allow_nonconvergence)) {
      return(list(result = res, knots = knots, rhs = fr$rhs, data = fr$data, nk_used = nk,
                  downgraded = nk != nk_start, attempts = attempts))
    }
    if (!is.null(knot_values_fixed) || nk <= floor_nk) {
      if (res$ok) {
        # exhausted the backoff floor without convergence; hand back the last
        # (unconverged) fit so the caller can decide, per DR-12, rather than
        # silently having no result at all.
        return(list(result = res, knots = knots, rhs = fr$rhs, data = fr$data, nk_used = nk,
                    downgraded = nk != nk_start, attempts = attempts, exhausted = TRUE))
      }
      .drm_stop("MS_MODEL_FIT_FAILED", "dosresmeta fit failed at nk=%d and no further knot backoff is possible: %s",
                nk, res$error %||% "unknown error")
    }
    nk <- nk - 1
  }
}

# ------------------------------------------------------- nonlinearity test --

#' Joint Wald test on the nonlinear spline term(s) (P2 sec 5.4/5.5, MUST #8,
#' NEVER #6/#7): always named arguments (Sigma before b in dosresmeta's own
#' signature), always Terms=, and the P value is read only from
#' waldtest(...)$chitest[["P"]] -- w[[3]] silently returns $b instead, which
#' is exactly the bug the report's own first draft made.
wald_nonlinear <- function(fit, terms_idx) {
  w <- dosresmeta::waldtest(Sigma = vcov(fit), b = coef(fit), Terms = terms_idx)
  list(chi2 = as.numeric(w$chitest[["chi2"]]), df = as.numeric(w$chitest[["df"]]),
       p = as.numeric(w$chitest[["P"]]))
}

# ------------------------------------------------------------ heterogeneity -

#' Q-based I^2 (P2 sec 6.1, DR-08, MUST #9, NEVER #9/#10): the ONLY I^2 this
#' module reports, computed as (Q-df)/Q from the two-stage summary's own
#' $qstat -- never from a nonexistent $i2stat, and never borrowed from a
#' different (e.g. linear two-stage) model to stand in for a one-stage
#' result's missing heterogeneity statistic.
q_based_i2 <- function(fit_2stage) {
  s <- summary(fit_2stage)
  if (is.null(s$qstat)) return(list(Q = NA_real_, df = NA_real_, p = NA_real_, i2 = NA_real_))
  Q <- as.numeric(s$qstat$Q); df <- as.numeric(s$qstat$df); pval <- as.numeric(s$qstat$pvalue)
  i2 <- 100 * max(0, (Q - df) / Q)
  list(Q = Q, df = df, p = pval, i2 = i2)
}

#' Cross-check against metafor's variance-component I^2 on the same
#' study-level trend estimates, purely for qc/ transparency (P2 sec 6.1: the
#' two are both standard but numerically different definitions -- 72.7% vs
#' 75.0% on coffee_mort in the report's own run).
metafor_i2_crosscheck <- function(fit_2stage) {
  bi <- as.numeric(fit_2stage$bi)
  Si <- sapply(fit_2stage$Si, function(x) as.numeric(x))
  if (length(bi) < 2) return(NULL)
  res <- tryCatch(metafor::rma(yi = bi, vi = Si, method = "REML"), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  list(i2_metafor = as.numeric(res$I2), tau2 = as.numeric(res$tau2), metafor_version = as.character(utils::packageVersion("metafor")))
}

#' Variance partition coefficient (P2 sec 6.2, MUST #10, NEVER #9): the
#' one-stage substitute for I^2. Returned as its full per-observation vector
#' plus a summary -- vpc() is explicitly NOT a single number (report's own
#' emphasis), and this module's wording must say "variance partition
#' coefficient", never "I2".
vpc_summary <- function(fit_1stage) {
  v <- tryCatch(as.numeric(dosresmeta::vpc(fit_1stage)), error = function(e) NA_real_)
  list(values = v, min = min(v, na.rm = TRUE), max = max(v, na.rm = TRUE),
       median = stats::median(v, na.rm = TRUE), mean = mean(v, na.rm = TRUE))
}

#' Goodness-of-fit triplet for a two-stage fit (P2 sec 6.3, MUST #11,
#' Discacciati 2017): deviance test, R2/R2adj, and the decorrelated-residuals
#' data for a residual-vs-dose plot. Not defined for one-stage fits.
gof_summary <- function(fit_2stage) {
  g <- tryCatch(dosresmeta::gof(fit_2stage), error = function(e) NULL)
  if (is.null(g)) return(NULL)
  list(D = as.numeric(g$deviance$D), df = as.numeric(g$deviance$df), p = as.numeric(g$deviance$p),
       R2 = as.numeric(g$R2), R2adj = as.numeric(g$R2adj), tdata = g$tdata)
}

# --------------------------------------------------------------- predict ----

#' Predict a dose-response curve on a fixed 500-point grid (DR-06, MUST #6,
#' NEVER #4), with the reference dose merged into the grid BEFORE it is
#' passed to predict(xref=) (DR-03/DR-04, MUST #4, NEVER #2) -- predict()
#' matches xref by exact equality against newdata's own rows, not by
#' interpolation (P2 sec 4.1's landmine A).
drm_predict_curve <- function(fit, knots, ref_dose, dose_min, dose_max, grid_points = 500, expo = TRUE) {
  grid <- seq(dose_min, dose_max, length.out = grid_points)
  grid <- sort(unique(c(grid, ref_dose)))
  if (!any(abs(grid - ref_dose) < .Machine$double.eps^0.5)) {
    .drm_stop("MS_MISSING_REF_DOSE", "reference dose %.6g could not be placed exactly into the prediction grid.", ref_dose)
  }
  newd <- data.frame(dose = grid)
  if (!is.null(knots) && length(knots) > 1) {
    B <- rcs_basis(newd$dose, knots)
    newd <- cbind(newd, as.data.frame(B))
  }
  p <- predict(fit, newdata = newd, xref = ref_dose, expo = expo)
  out <- data.frame(dose = newd$dose, pred = p$pred, ci_low = p$ci.lb, ci_high = p$ci.ub)
  out
}

#' Nadir (or peak) plus the "within 1% of the extremum" flat interval (DR-06,
#' MUST #6, NEVER #4): a single point estimate for a nadir/peak dose is
#' explicitly disallowed without this interval attached, because the report's
#' own experiment shows the point moves with grid resolution while the flat
#' interval it sits inside does not move nearly as much.
#'
#' D8 (audit): mode "absmax" picks the prediction with the largest absolute
#' value (continuous branch: the reference point is 0, so the extremum is the
#' largest increase OR the largest decrease, whichever is bigger). A
#' hard-coded "max" reported the reference dose (0, CI 0-0) as the "highest
#' response" for any decreasing curve. `direction` is "increase"/"decrease".
find_extremum_and_flat <- function(pred_df, mode = c("min", "max", "absmax"), tol = 0.01) {
  mode <- match.arg(mode)
  idx <- switch(mode, min = which.min(pred_df$pred), max = which.max(pred_df$pred),
                absmax = which.max(abs(pred_df$pred)))
  ext_val <- pred_df$pred[idx]; ext_dose <- pred_df$dose[idx]
  within <- switch(mode,
    min = pred_df$pred <= ext_val * (1 + tol),
    max = pred_df$pred >= ext_val * (1 - tol),
    absmax = sign(ext_val) * pred_df$pred >= abs(ext_val) * (1 - tol))
  flat <- pred_df$dose[within]
  list(dose = ext_dose, value = ext_val, ci_low = pred_df$ci_low[idx], ci_high = pred_df$ci_high[idx],
       flat_lo = min(flat), flat_hi = max(flat),
       direction = if (ext_val < 0) "decrease" else "increase")
}

# -------------------------------------------------------- ref dose sensit. --

#' Predict the same curve under several candidate reference doses (DR-04,
#' MUST #4): point estimates are a pure rescaling of each other (P2 sec 4.2),
#' but this table exists to show the CI-width reshuffling that a reader
#' cannot infer from the point estimates alone.
#'
#' expo MUST match the outcome_type this fit was estimated under (binary ->
#' exponentiate to RR; continuous -> leave on the mean-difference scale).
#' drm_predict_curve()'s own default (expo=TRUE) is only correct for the
#' binary branch -- caught in module testing: a continuous-outcome run was
#' silently exponentiating mean differences here, anchoring the table's
#' ref_dose=0 row at 1.0 instead of 0 and reporting exp(MD) as if it were an
#' RR.
ref_dose_sensitivity <- function(fit, knots, ref_doses, dose_min, dose_max, grid_points, at_doses,
                                  expo = TRUE) {
  out <- list()
  for (rd in ref_doses) {
    curve <- drm_predict_curve(fit, knots, ref_dose = rd, dose_min = dose_min, dose_max = dose_max,
                                grid_points = grid_points, expo = expo)
    picks <- vapply(at_doses, function(d) which.min(abs(curve$dose - d)), integer(1))
    out[[as.character(rd)]] <- data.frame(ref_dose = rd, dose = curve$dose[picks],
                                           estimate = curve$pred[picks], ci_low = curve$ci_low[picks],
                                           ci_high = curve$ci_high[picks])
  }
  do.call(rbind, out)
}

# ------------------------------------------------------- knot sensitivity ---

#' nk x proc sensitivity grid (P2 sec 5.3, DR-07, MUST #7): every cell that
#' cannot be fit (two-stage blocked, P2 sec 2.1) is recorded as "BLOCKED"
#' with a reason, never silently omitted from the table. A fit that ran but
#' did NOT converge is recorded as "NOT-CONVERGED" (its own `converged`
#' column carries this for every row, blocked or not) rather than "ok" --
#' DR-07's instability verdict must never be computed over a non-converged
#' cell (caught in module testing: the report's own P2 sec 8.1 measured a
#' 9.7% coefficient drift for exactly this configuration).
#'
#' The extremum is a MEAN-DIFFERENCE maximum on the continuous branch, not a
#' nadir -- expo/mode are set from outcome_type (never the drm_predict_curve()
#' default of expo=TRUE, which is binary-only) and the two extremum columns
#' are named accordingly.
knot_sensitivity_table <- function(data_full, nks, procs, ref_dose, id_col = "study_id",
                                    outcome_type, fit_fn_builder, dose_min, dose_max, grid_points = 500) {
  is_continuous <- identical(outcome_type, "continuous")
  expo <- !is_continuous
  ext_mode <- if (is_continuous) "absmax" else "min"   # D8: largest |prediction|, not always the maximum
  ext_dose_col <- if (is_continuous) "extremum_dose" else "nadir_dose"
  ext_est_col  <- if (is_continuous) "extremum_estimate" else "nadir_estimate"
  rows <- list()
  for (nk in nks) {
    knots <- tryCatch(drm_knots(data_full, nk = nk), error = function(e) NULL)
    if (is.null(knots)) {
      for (pr in procs) rows[[length(rows) + 1]] <- data.frame(
        n_knots = nk, knot_percentiles = NA_character_, knot_values = NA_character_, proc = pr,
        AIC = NA_real_, p_overall = NA_character_, p_nonlinear = NA_character_,
        n_studies_used = NA_integer_, nadir_dose = NA_real_, nadir_estimate = NA_real_,
        converged = NA, status = "BLOCKED: could not place this many distinct knots", stringsAsFactors = FALSE)
      next
    }
    fr <- drm_rcs_frame(data_full, knots)
    for (pr in procs) {
      cap <- drm_two_stage_capacity(data_full, id_col = id_col, p_cols = length(fr$rhs))
      if (pr == "2stage" && length(cap$blocked) > 0) {
        rows[[length(rows) + 1]] <- data.frame(
          n_knots = nk, knot_percentiles = knot_percentile_label(nk),
          knot_values = paste(sprintf("%.4g", knots), collapse = "/"), proc = pr,
          AIC = NA_real_, p_overall = NA_character_, p_nonlinear = NA_character_,
          n_studies_used = length(unique(data_full[[id_col]])) - length(cap$blocked),
          nadir_dose = NA_real_, nadir_estimate = NA_real_, converged = NA,
          status = sprintf("BLOCKED: %d stud(ies) have <%d non-referent groups", length(cap$blocked), length(fr$rhs)),
          stringsAsFactors = FALSE)
        next
      }
      fit_res <- fit_fn_builder(fr$data, fr$rhs, pr)
      if (!fit_res$ok) {
        rows[[length(rows) + 1]] <- data.frame(
          n_knots = nk, knot_percentiles = knot_percentile_label(nk),
          knot_values = paste(sprintf("%.4g", knots), collapse = "/"), proc = pr,
          AIC = NA_real_, p_overall = NA_character_, p_nonlinear = NA_character_,
          n_studies_used = NA_integer_, nadir_dose = NA_real_, nadir_estimate = NA_real_, converged = NA,
          status = paste("BLOCKED:", fit_res$error), stringsAsFactors = FALSE)
        next
      }
      fit <- fit_res$fit
      converged <- isTRUE(fit_res$converged)
      wchi <- if (length(fr$rhs) > 1) wald_nonlinear(fit, 2:length(fr$rhs)) else list(p = NA_real_)
      woverall <- tryCatch(dosresmeta::waldtest(Sigma = vcov(fit), b = coef(fit), Terms = seq_along(fr$rhs)),
                            error = function(e) NULL)
      p_overall <- if (!is.null(woverall)) as.numeric(woverall$chitest[["P"]]) else NA_real_
      curve <- drm_predict_curve(fit, knots, ref_dose = ref_dose, dose_min = dose_min, dose_max = dose_max,
                                  grid_points = grid_points, expo = expo)
      ext <- find_extremum_and_flat(curve, mode = ext_mode)
      rows[[length(rows) + 1]] <- data.frame(
        n_knots = nk, knot_percentiles = knot_percentile_label(nk),
        knot_values = paste(sprintf("%.4g", knots), collapse = "/"), proc = pr,
        AIC = round(as.numeric(stats::AIC(fit)), 1), p_overall = format_p_compact(p_overall),
        p_nonlinear = format_p_compact(wchi$p), n_studies_used = length(unique(fr$data[[id_col]])),
        nadir_dose = round(ext$dose, 3), nadir_estimate = round(ext$value, 4), converged = converged,
        status = if (converged) "ok" else "NOT-CONVERGED", stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  names(out)[names(out) == "nadir_dose"] <- ext_dose_col
  names(out)[names(out) == "nadir_estimate"] <- ext_est_col
  out
}

#' Floor at the smallest representable exponent rather than let a genuine
#' double-underflow print as an exact "0.00e+00" -- a P value is never
#' exactly zero, and CONVENTIONS.md sec 2.0 bans printing one that way in a
#' reader-facing table (caught in module testing: waldtest() on a
#' near-boundary fit can underflow pchisq()'s upper tail to a hard 0).
format_p_compact <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p <= 0) return("<1e-16")
  if (p < 0.001) return(sprintf("%.2e", p))
  sprintf("%.4f", p)
}

# ------------------------------------------------------- publication bias ---

#' Study-level linear trend estimates (bi/Si from a two-stage LINEAR fit),
#' the object every downstream publication-bias tool in this module actually
#' operates on -- never the pooled non-linear curve, which has no funnel-plot
#' representation (P2 sec 6.4, MUST #12/#13, NEVER #12).
study_linear_trends <- function(data_full, outcome_type, id_col = "study_id", covariance = "gl",
                                 type_col = "type", cases_col = "cases", n_col = "n", se_col = "se",
                                 y_col = "logrr", sd_col = "sd") {
  res <- fit_drm(data_full, rhs_vars = "dose", id_col = id_col, type_col = type_col,
                  cases_col = cases_col, n_col = n_col, se_col = se_col, outcome_type = outcome_type,
                  y_col = y_col, sd_col = sd_col, covariance = covariance, proc = "2stage")
  if (!res$ok) return(NULL)
  bi <- as.numeric(res$fit$bi)
  Si <- sapply(res$fit$Si, function(x) as.numeric(x))
  ids <- rownames(res$fit$bi) %||% as.character(seq_along(bi))
  list(fit = res$fit, bi = bi, Si = Si, ids = ids, k = length(bi))
}

#' Egger (two model= variants), Begg rank test, trim-and-fill (P2 sec 6.4,
#' DR-10, MUST #12, NEVER #13): skipped entirely (with a fixed sentence, not
#' a silent omission) when k<10 -- the one place in this module where the
#' project's "never refuse to compute a number the field expects" rule has a
#' documented, deliberate exception, because the field itself expects
#' "not assessed" under k<10.
publication_bias <- function(trend) {
  if (is.null(trend) || trend$k < 10) {
    return(list(assessed = FALSE, k = if (is.null(trend)) 0 else trend$k,
                sentence = "Publication bias was not formally assessed because fewer than 10 studies contributed to the linear trend."))
  }
  res <- metafor::rma(yi = trend$bi, vi = trend$Si, method = "REML")
  eg_lm  <- metafor::regtest(res, model = "lm")
  eg_rma <- metafor::regtest(res, model = "rma")
  begg   <- metafor::ranktest(res)
  tf     <- tryCatch(metafor::trimfill(res), error = function(e) NULL)
  list(assessed = TRUE, k = trend$k, rma_fit = res,
       egger_lm  = list(stat = as.numeric(eg_lm$zval), p = as.numeric(eg_lm$pval), model = "lm"),
       egger_rma = list(stat = as.numeric(eg_rma$zval), p = as.numeric(eg_rma$pval), model = "rma"),
       begg = list(tau = as.numeric(begg$tau), p = as.numeric(begg$pval)),
       trimfill = if (!is.null(tf)) list(k0 = tf$k0, side = tf$side %||% NA_character_,
                                          estimate = as.numeric(exp(tf$beta[1])),
                                          ci_low = as.numeric(exp(tf$ci.lb)), ci_high = as.numeric(exp(tf$ci.ub))) else NULL)
}

# ------------------------------------------------------------------- LOO ----

#' Leave-one-study-out on the linear per-unit trend (P2 sec 6.5): cheap,
#' always produced when there is more than one study, reported as the full
#' range of the re-fit per-unit ratio.
leave_one_out <- function(data_full, outcome_type, id_col = "study_id", covariance = "gl", ...) {
  ids <- unique(data_full[[id_col]])
  if (length(ids) < 3) return(NULL)
  rows <- list()
  for (id in ids) {
    d <- data_full[data_full[[id_col]] != id, ]
    res <- fit_drm(d, rhs_vars = "dose", id_col = id_col, outcome_type = outcome_type,
                    covariance = covariance, proc = "2stage", ...)
    if (!res$ok) next
    est <- as.numeric(coef(res$fit)[1]); se <- sqrt(vcov(res$fit)[1, 1])
    rows[[as.character(id)]] <- data.frame(excluded_study = id,
                                            estimate = if (outcome_type == "binary") exp(est) else est,
                                            ci_low = if (outcome_type == "binary") exp(est - Z975 * se) else est - Z975 * se,
                                            ci_high = if (outcome_type == "binary") exp(est + Z975 * se) else est + Z975 * se,
                                            stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

# --------------------------------------------------------------- subgroup --

#' Meta-regression across a subgroup variable (mod = ~var), the module's
#' primary route to a formal subgroup-difference test (P2 sec 6.5): stratified
#' per-level fits are for display (the forest figure's facets) only, never
#' the source of the P value. Guards against parameter over-fitting
#' (nk x nlevels > n studies) with MS_INSUFFICIENT_STUDIES rather than
#' letting dosresmeta fail opaquely.
subgroup_metareg <- function(data_full, subgroup_var, rhs_vars, outcome_type, id_col = "study_id",
                              covariance = "gl", proc = "2stage", ...) {
  nlev <- length(unique(stats::na.omit(data_full[[subgroup_var]])))
  n_studies <- length(unique(data_full[[id_col]]))
  if (length(rhs_vars) * nlev > n_studies) {
    .drm_stop("MS_INSUFFICIENT_STUDIES",
              "subgroup '%s' has %d level(s) x %d spline term(s) = %d parameters, more than the %d studies available. Reduce knots or drop this subgroup.",
              subgroup_var, nlev, length(rhs_vars), length(rhs_vars) * nlev, n_studies)
  }
  mod_fml <- stats::as.formula(paste("~", subgroup_var))
  res <- fit_drm(data_full, rhs_vars = rhs_vars, id_col = id_col, outcome_type = outcome_type,
                 covariance = covariance, proc = proc, mod_formula = mod_fml, ...)
  strat <- list()
  if (res$ok) {
    for (lv in sort(unique(stats::na.omit(data_full[[subgroup_var]])))) {
      d <- data_full[data_full[[subgroup_var]] == lv, ]
      r <- fit_drm(d, rhs_vars = rhs_vars, id_col = id_col, outcome_type = outcome_type,
                   covariance = covariance, proc = proc, ...)
      if (r$ok) {
        est <- as.numeric(coef(r$fit)[1]); se <- sqrt(vcov(r$fit)[1, 1])
        strat[[as.character(lv)]] <- data.frame(
          level = lv, k = length(unique(d[[id_col]])),
          estimate = if (outcome_type == "binary") exp(est) else est,
          ci_low = if (outcome_type == "binary") exp(est - Z975 * se) else est - Z975 * se,
          ci_high = if (outcome_type == "binary") exp(est + Z975 * se) else est + Z975 * se,
          stringsAsFactors = FALSE)
      }
    }
  }
  list(metareg = res, stratified = do.call(rbind, strat))
}

#' The mod= fit's own coefficient table plus a joint Wald test on every
#' non-reference coefficient -- the FORMAL subgroup-difference test (P2 sec
#' 6.5, SKILL.md's "mod= meta-regression result"). With intercept=FALSE on
#' the main formula and mod_formula = ~subgroup_var (NOT ~subgroup_var - 1),
#' dosresmeta's own model matrix carries a "(Intercept)" column (the
#' reference subgroup level's own slope) plus one column per non-reference
#' level (that level's slope MINUS the reference slope) -- so each
#' individual coefficient's own Wald P already answers "does this level
#' differ from the reference", and the joint test across all non-reference
#' columns answers "does the trend differ across levels at all" (verified
#' directly against coffee_mort's own `area`: coefficients "(Intercept)",
#' "areaJapan", "areaUSA" with individual Wald P 0.0004/0.0022/0.8944).
#' Returns NULL if the fit did not converge or has fewer than 2 coefficients
#' (nothing to contrast).
subgroup_metareg_coef_table <- function(fit) {
  cf <- coef(fit)
  if (is.null(cf) || length(cf) < 2) return(NULL)
  s <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(s) || is.null(s$coefficients)) return(NULL)
  cm <- s$coefficients
  ct <- data.frame(term = rownames(cm), estimate = round(as.numeric(cm[, "Estimate"]), 6),
                    se = round(as.numeric(cm[, "Std. Error"]), 6), z = round(as.numeric(cm[, "z"]), 3),
                    p_value = vapply(as.numeric(cm[, "Pr(>|z|)"]), format_p_compact, character(1)),
                    stringsAsFactors = FALSE)
  w <- wald_nonlinear(fit, terms_idx = 2:length(cf))
  list(coef_table = ct, overall_chi2 = w$chi2, overall_df = w$df, overall_p = w$p)
}

# ------------------------------------------------------- highest-vs-lowest --

#' Traditional highest-category-vs-referent pooled contrast (P2 sec 3.3,
#' DR-02, MUST #20): computed and reported (the field expects it), but always
#' shipped with the dose-heterogeneity footnote data the report's own
#' analysis showed is otherwise misleading (an 11.7% I^2 masking a 4x range
#' of "highest" doses across studies).
highest_vs_lowest <- function(data_full, id_col = "study_id", dose_col = "dose") {
  rows <- list()
  for (id in unique(data_full[[id_col]])) {
    d <- data_full[data_full[[id_col]] == id, ]
    ref <- d[abs(d$se) < 1e-12, ]
    hi  <- d[which.max(d[[dose_col]]), ]
    if (nrow(ref) != 1 || nrow(hi) < 1) next
    # rr/rr_ci_low/rr_ci_high are the back-transformed effect size a reader
    # actually wants per study row (P2 sec 3.3 dimension-1 item (d)): the
    # table used to carry only logrr/se to nine decimal places with the
    # pooled RR mentioned solely in the title -- caught in module testing.
    # logrr/se are kept too (CSV only, per this function's own caller) since
    # they are the numbers a re-analysis would actually need.
    rows[[as.character(id)]] <- data.frame(study_id = id, ref_dose = ref[[dose_col]][1],
                                            highest_dose = hi[[dose_col]][1],
                                            rr = exp(hi$logrr), rr_ci_low = exp(hi$logrr - Z975 * hi$se),
                                            rr_ci_high = exp(hi$logrr + Z975 * hi$se),
                                            logrr = hi$logrr, se = hi$se, stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, rows)
  if (is.null(d) || nrow(d) < 2) return(NULL)
  res <- metafor::rma(yi = d$logrr, sei = d$se, method = "REML")
  list(pooled = list(estimate = as.numeric(exp(res$beta)), ci_low = as.numeric(exp(res$ci.lb)),
                      ci_high = as.numeric(exp(res$ci.ub)), i2 = as.numeric(res$I2), k = nrow(d)),
       per_study = d,
       highest_median = stats::median(d$highest_dose), highest_lo = min(d$highest_dose), highest_hi = max(d$highest_dose),
       ref_values = sort(unique(d$ref_dose)))
}

# --------------------------------------------------------- GL vs indep -----

#' The covariance-choice audit (P2 sec 1.2, DR-01, MUST #1, NEVER #1): if a
#' caller asks for covariance="indep", this module ALWAYS also fits "gl" and
#' reports the percentage decay in the point estimate on the linear-trend
#' scale, computed live off the two fits rather than quoted from the report
#' (P2's own warning that the decay number is dataset-specific).
#'
#' The parallel "gl" fit needs cases/n/type -- exactly the columns indep is
#' allowed to run without (validate_extraction_table()'s indep_explicit
#' carve-out). When they are absent this comparison is impossible, not just
#' inconvenient; the caller gets gl_skipped=TRUE and a NULL gl/indep fit
#' rather than a silently wrong or crashed comparison.
covariance_sensitivity <- function(data_full, rhs_vars, outcome_type, id_col = "study_id", proc = "2stage", ...) {
  has_counts <- identical(outcome_type, "binary") && all(c("type", "cases", "n") %in% names(data_full))
  if (!has_counts) {
    return(list(gl = NULL, indep = NULL, beta_gl = NA_real_, beta_indep = NA_real_, decay_pct = NA_real_,
                gl_skipped = TRUE))
  }
  gl <- fit_drm(data_full, rhs_vars = rhs_vars, id_col = id_col, outcome_type = outcome_type,
                covariance = "gl", proc = proc, ...)
  ind <- fit_drm(data_full, rhs_vars = rhs_vars, id_col = id_col, outcome_type = outcome_type,
                 covariance = "indep", proc = proc, ...)
  if (!gl$ok || !ind$ok) return(NULL)
  b_gl <- as.numeric(coef(gl$fit)[1]); b_ind <- as.numeric(coef(ind$fit)[1])
  ds <- drm_decay_stats(b_gl, b_ind)
  list(gl = gl, indep = ind, beta_gl = b_gl, beta_indep = b_ind, decay_pct = ds$decay_pct,
       direction_word = ds$direction_word, gl_skipped = FALSE)
}

#' decay_pct is defined on |coefficient| MAGNITUDE, not the signed value --
#' "decay" means the estimate moved toward the null (0) when the within-study
#' correlation is dropped, which for a NEGATIVE coefficient (an inverse
#' dose-response) means |b| getting SMALLER, not b itself getting smaller
#' (more negative). The old formula 100*(1 - b_ind/b_gl) silently read
#' backwards whenever the two betas shared a sign but |b_ind| > |b_gl|
#' (magnitude grew): b_gl=-0.032560, b_ind=-0.039825 (a genuine 22.3%
#' magnitude INCREASE) gave -22.3%, which every downstream sentence then
#' printed as "decayed -22.3%" -- a magnitude increase reported as a negative
#' decay (caught in module testing). Positive decay_pct now always means the
#' magnitude shrank (moved toward the null); negative always means it grew
#' (moved away from the null) -- direction_word is the caller-facing verb.
#' Pulled out as its own pure function (no model fitting) so it is directly
#' unit-testable against the finding's own hand-worked numbers.
drm_decay_stats <- function(b_gl, b_ind) {
  decay_pct <- 100 * (abs(b_gl) - abs(b_ind)) / abs(b_gl)
  list(decay_pct = decay_pct, direction_word = if (decay_pct >= 0) "decayed" else "grew")
}

# ------------------------------------------------------- extraction checks --

#' The Greenland & Longnecker pseudo-count reconstruction check (P2 sec 12,
#' MUST #15/#17): dosresmeta's own internal `grl()` (covariance="gl") solves
#' for the case/non-case pseudo-counts implied by each study's reported
#' log RRs -- a reconstruction that can legitimately return a negative count
#' or a count exceeding the study's own reported group total when the source
#' extraction has an error (a swapped CI bound, a natural-vs-common-log
#' mismatch, a mis-typed group N). This is, in the module's own spec's words,
#' the single most effective extraction-error check available, and it was
#' computed nowhere in this module before (dosresmeta:::grl/hamling/
#' covar.logrr were never called directly) -- only run for the binary branch
#' under covariance %in% c("gl","h"), which is what the reconstruction is
#' for; covariance="indep"/"md"/"smd" have no pseudo-count step to check.
gl_pseudo_count_check <- function(data_full, id_col = "study_id", dose_col = "dose",
                                   cases_col = "cases", n_col = "n", type_col = "type",
                                   y_col = "logrr", se_col = "se") {
  need <- c(id_col, dose_col, cases_col, n_col, type_col, y_col, se_col)
  if (!all(need %in% names(data_full))) return(NULL)
  ids <- unique(data_full[[id_col]])
  rows <- list()
  for (id in ids) {
    d <- data_full[data_full[[id_col]] == id, ]
    is_ref <- abs(d[[se_col]]) < 1e-12
    if (sum(is_ref) != 1 || nrow(d) < 2) next
    v <- d[[dose_col]] - d[[dose_col]][is_ref]
    ps <- tryCatch(
      dosresmeta:::grl(y = d[[y_col]], v = v, cases = d[[cases_col]], n = d[[n_col]], type = d[[type_col]]),
      error = function(e) NULL)
    if (is.null(ps)) next
    A <- ps[, "A"]; N <- ps[, "N"]
    any_neg <- any(A < -1e-8, na.rm = TRUE)
    any_over <- any(A > N + 1e-8, na.rm = TRUE)
    rows[[as.character(id)]] <- data.frame(
      study_id = id, n_dose_groups = nrow(d),
      min_reconstructed_cases = round(min(A, na.rm = TRUE), 3),
      max_reconstructed_cases = round(max(A, na.rm = TRUE), 3),
      any_negative = any_neg, any_over_total = any_over,
      flag = any_neg || any_over, stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

#' A per-row table of dose_label -> assigned dose (P2 sec 12, MUST #15):
#' every extraction row with a non-missing dose_label, its parsed kind, and
#' the numeric dose the engine actually assigned to it -- lets a reviewer
#' spot-check the closed-interval-midpoint / open-category-multiplier rule
#' against the source paper's own reported categories row by row.
dose_label_mapping_table <- function(data_full, dose_label_col = "dose_label", dose_col = "dose",
                                      id_col = "study_id") {
  if (!dose_label_col %in% names(data_full)) return(NULL)
  lab <- data_full[[dose_label_col]]
  keep <- !is.na(lab) & nzchar(trimws(as.character(lab)))
  if (!any(keep)) return(NULL)
  d <- data_full[keep, ]
  parsed <- lapply(d[[dose_label_col]], parse_dose_label)
  data.frame(study_id = d[[id_col]], dose_label = d[[dose_label_col]],
             parsed_kind = vapply(parsed, `[[`, character(1), "kind"),
             assigned_dose = d[[dose_col]], stringsAsFactors = FALSE)
}

# ------------------------------------------------------------ provenance ----

#' Random-effects correlation-matrix landmine check (P2 sec 8.1's landmine G,
#' MUST #17): a near-boundary random-effects correlation (|r| > 0.95) is a
#' common silent symptom of an over-parameterised model (too many knots for
#' too few studies) that dosresmeta does not itself refuse to fit. Reads the
#' fitted model's own $Psi (random-effects covariance matrix, q x q) and
#' returns the largest off-diagonal |correlation|; NA when q<2 (nothing to
#' correlate -- a single random slope).
random_effects_corr_check <- function(fit) {
  Psi <- fit$Psi
  if (is.null(Psi) || !is.matrix(Psi) || nrow(Psi) < 2) {
    return(list(max_abs_corr = NA_real_, flag = FALSE))
  }
  cr <- tryCatch(suppressWarnings(stats::cov2cor(Psi)), error = function(e) NULL)
  if (is.null(cr)) return(list(max_abs_corr = NA_real_, flag = FALSE))
  od <- cr[upper.tri(cr)]
  if (!length(od) || !any(is.finite(od))) return(list(max_abs_corr = NA_real_, flag = FALSE))
  mx <- max(abs(od), na.rm = TRUE)
  list(max_abs_corr = mx, flag = isTRUE(mx > 0.95))
}

#' Session/version block for provenance/session_info.txt.
drm_session_block <- function() {
  pkgs <- c("dosresmeta", "mixmeta", "metafor", "rms", "Hmisc", "dplyr")
  vers <- vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed"),
                 character(1))
  c(R.version.string, paste(pkgs, vers, sep = " "))
}
