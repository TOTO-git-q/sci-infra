# longitudinal_core.R -- core statistical engine for longitudinal-change.
# ASCII only on purpose (Windows R under a GBK locale mangles UTF-8 source;
# see _shared/docs/CONVENTIONS.md rule 2).
#
# Implements research/phase2/P2-longitudinal-change.md: two subtypes (trial
# MMRM / cohort LMM), a GEE branch, a survey-weighted branch, estimated
# marginal means + a per-timepoint difference table + a group-by-time
# interaction test, and the engine landmines section 7 documents (geepack
# segfault guard, isSingular() under-reporting, emmeans df ceiling,
# adjust=/by= interaction, clubSandwich cluster-size limitation).
#
# This file assumes _shared/scripts/survey_design.R and effect_table.R have
# already been source()'d by the caller (run_longitudinal.R does this once,
# in that order, before sourcing this file).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.lc_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)

csv_list <- function(v) {
  if (is.null(v) || !nzchar(v)) return(character(0))
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}

# =========================================================== 1. structure ===

#' check_longitudinal(): P2 sec 10 -- every id must appear more than once, or
#' this is a repeated CROSS-SECTION (trend-analysis's job), not a repeated
#' MEASURE (this module's job).
check_longitudinal <- function(data, subject) {
  tab <- table(data[[subject]])
  if (all(tab <= 1)) {
    .lc_stop("MS_NOT_LONGITUDINAL", sprintf(
      "every value of --subject '%s' appears at most once in the data (%d rows, %d unique ids). This looks like repeated CROSS-SECTIONS (a different set of people each time), which is trend-analysis's job, not repeated MEASURES on the same people. If this really is longitudinal data, check --subject points at the participant id column, not a row id.",
      subject, nrow(data), length(tab)))
  }
  invisible(TRUE)
}

#' scan_waves(): map each distinct value of `time` to an integer index
#' (1..K, by sort order unless `time_levels` gives an explicit order), then
#' classify each subject's observed index SET as "monotone" (a prefix of
#' 1..K, i.e. {1}, {1,2}, {1,2,3}, ... -- normal dropout, including no
#' dropout) or "non-monotone" (any other subset, e.g. {1,3,4} or {2,3,4} --
#' an intermittent or left-truncated gap). P2 sec 7.3: this exact distinction
#' is what determines whether geepack::geeglm(corstr="unstructured", waves=)
#' is safe to call or will segfault the R process.
scan_waves <- function(data, subject, time, time_levels = NULL) {
  time_levels <- time_levels %||% sort(unique(data[[time]]))
  idx <- match(data[[time]], time_levels)
  if (anyNA(idx)) {
    .lc_stop("MS_INVALID_PARAMETER", "scan_waves(): a --time value was not found in the inferred/declared time_levels; this should be unreachable.")
  }
  by_subj <- split(idx, data[[subject]])
  is_prefix <- function(v) {
    v <- sort(unique(v))
    identical(v, seq_len(length(v)))
  }
  monotone_flags <- vapply(by_subj, is_prefix, logical(1))
  list(time_levels = time_levels,
       time_index = idx,
       monotone = all(monotone_flags),
       n_non_monotone = sum(!monotone_flags),
       non_monotone_ids = names(by_subj)[!monotone_flags])
}

# ========================================================== 2. data prep ===

#' prep_longitudinal(): the ONE analysis set every model in a run shares.
#' Complete-case discipline is defined at TWO different grains on purpose
#' (P2 sec 10 / P2-longitudinal-change.md open_issue #4, resolved here as a
#' documented module decision, not silently): a missing COVARIATE (group,
#' baseline, adjustment covariate) drops the entire SUBJECT -- letting a
#' subject enter the model with covariates missing on only some of their
#' rows would let a random-effects/covariance-structure model see the same
#' person as if they were two different people. A missing OUTCOME drops only
#' that ROW -- this is the entire point of a likelihood-based MMRM/LMM under
#' MAR: it does not need outcome-complete subjects, and dropping the whole
#' subject would silently degrade it to a complete-case analysis and throw
#' away the reason to use MMRM/LMM at all.
prep_longitudinal <- function(data, subject, time, outcome, group,
                               baseline = NULL, covars = character(0),
                               time_levels = NULL) {
  covar_vars <- unique(c(group, baseline, covars))
  covar_vars <- covar_vars[!is.na(covar_vars) & nzchar(covar_vars)]
  needed <- unique(c(subject, time, outcome, covar_vars))
  miss_cols <- setdiff(needed, names(data))
  if (length(miss_cols)) {
    .lc_stop("MS_MISSING_COLUMNS", paste(miss_cols, collapse = ", "))
  }

  n_subjects_total <- length(unique(data[[subject]]))
  n_rows_total <- nrow(data)

  # subject-level: any missing value on group/baseline/covars anywhere in
  # that subject's rows drops the WHOLE subject.
  bad_subject_rows <- !stats::complete.cases(data[, covar_vars, drop = FALSE])
  bad_subjects <- unique(data[[subject]][bad_subject_rows])
  keep_subject <- !(data[[subject]] %in% bad_subjects)

  # row-level: a missing outcome or time drops only that row (subject stays).
  keep_row <- keep_subject & !is.na(data[[outcome]]) & !is.na(data[[time]])

  d <- data[keep_row, , drop = FALSE]
  d[[subject]] <- as.character(d[[subject]])

  tl <- time_levels %||% sort(unique(d[[time]]))
  if (length(tl) < 2) {
    .lc_stop("MS_INVALID_PARAMETER", sprintf(
      "only %d distinct value(s) of --time remain after complete-case filtering; a longitudinal group-by-time model needs at least 2 timepoints.", length(tl)))
  }

  wv <- scan_waves(d, subject, time, time_levels = tl)
  d$.lc_time_index <- wv$time_index
  # Always present (not just when --time-type continuous is requested): a
  # numeric recoding of `time`, used by the continuous-time cohort LMM branch
  # and by the UN-covariance sensitivity gls() fallback. Computed ONCE here,
  # on prep$data itself, rather than inside a downstream engine function's
  # local copy of the data -- emmeans's recover_data() re-derives the
  # reference grid by re-reading whatever data.frame is handed to it later
  # (lc_emm_and_tests() always passes prep$data explicitly), so a column
  # added only to a local copy inside one engine function would silently be
  # invisible to that later step ("undefined columns selected").
  # suppressWarnings(): tl is frequently NOT a numeric-looking vector (an
  # ADaM-style AVISIT column, "Week 4"/"Week 8"/...) -- as.numeric() on that
  # is an EXPECTED, harmless coercion-to-NA (this column is only actually
  # used downstream when --time-type continuous; the factor-time branch
  # computes it unconditionally, per the comment above, but never reads it).
  # Left unsuppressed, this was a real console warning ("NAs introduced by
  # coercion") on essentially every non-numeric-time run.
  d$.lc_time_c <- suppressWarnings(as.numeric(tl)[wv$time_index])
  d <- d[order(d[[subject]], d$.lc_time_index), , drop = FALSE]

  # Lock the raw `time` column itself to the SAME chronological order (tl)
  # just established for scan_waves()/.lc_time_index/.lc_time_c. Without
  # this, every downstream `factor(prep$time)` term inside a model formula
  # (fit_trial_mmrm/fit_cohort_lmm/fit_gee/fit_survey all build one) falls
  # back to R's default factor() behaviour -- alphabetical order of the
  # unique values present -- which silently undoes a caller-supplied
  # --time-levels order (or a numerically-but-not-alphabetically sortable
  # set of labels) for the one thing that actually needs it: the fitted
  # model's own factor levels, which is what emmeans' reference grid (and
  # therefore every table row order and the trajectory figure's x-axis) is
  # read back from. This is what makes --time-levels actually take effect,
  # not just silently succeed at CLI parsing.
  d[[time]] <- factor(d[[time]], levels = tl)

  # WP-F3.1: the FULL rows, carried alongside the analysis rows so the
  # survey engine can build its design on every sampled row and reach the
  # analysis set through subset() (_shared/docs/survey_design.md sec 1).
  # `.lc_keep` flags the analysis rows (exactly the rows of `d`, apart from
  # a row whose time value is outside `tl`, which has no factor level and so
  # is never a model row). prep$data itself is UNCHANGED -- every non-survey
  # engine (mmrm/lmer/gee) keeps reading the filtered rows, byte-frozen.
  d_full <- data
  d_full[[subject]] <- as.character(d_full[[subject]])
  d_full[[time]] <- factor(d_full[[time]], levels = tl)
  d_full$.lc_keep <- keep_row & !is.na(d_full[[time]])

  list(data = d, data_full = d_full, subject = subject, time = time, outcome = outcome,
       group = group, baseline = baseline, covars = covars,
       time_levels = tl, k_time = length(tl), monotone = wv$monotone,
       n_non_monotone = wv$n_non_monotone,
       n_subjects_total = n_subjects_total, n_rows_total = n_rows_total,
       n_subjects_used = length(unique(d[[subject]])), n_rows_used = nrow(d),
       n_subjects_dropped = length(bad_subjects))
}

# model_spec_hash(): same convention as assoc-workflow -- a short hash of the
# covariate set + complete-case set, so a table and a figure from the same
# run can be machine-checked as coming from the same model spec.
model_spec_hash <- function(prep, extra = character(0)) {
  key <- paste(c(prep$group, prep$baseline, prep$covars, extra,
                 sort(unique(prep$data[[prep$subject]]))), collapse = "|")
  substr(digest_fallback(key), 1, 12)
}
digest_fallback <- function(s) {
  if (requireNamespace("digest", quietly = TRUE)) return(digest::digest(s, algo = "crc32"))
  sprintf("%08x", sum(utf8ToInt(paste0(s, nchar(s)))) * 2654435761 %% (2^31))
}

# ========================================================= 3. trial MMRM ===

# Fallback chain for --covariance: heteroscedastic structures are kept to
# the END of the chain on purpose (P2 sec 5.3/8 -- dropping to a homoscedastic
# structure inflates KR df roughly 3x because it shares one variance across
# all timepoints; that is a much bigger silent change than dropping a
# correlation parameter, so it is the last resort, not the first).
.LC_COV_CHAIN <- c("us", "toeph", "csh", "ar1h", "toep", "ad", "adh", "cs", "ar1")

#' fit_trial_mmrm(): the canonical trial MMRM (P2 sec 1.1's 7-component
#' recipe): group*visit fixed effects, baseline + baseline:visit covariates
#' (ANCOVA-type, P2 sec 6.6), an unstructured covariance by default, and
#' Kenward-Roger denominator df. `covariance` is only a STARTING point; the
#' chain only steps down on an actual fit failure/non-convergence, never
#' pre-emptively (P2 sec 8(1): mmrm's UN converges far more often than SAS
#' PROC MIXED folklore suggests).
fit_trial_mmrm <- function(prep, covariance = "us", df_method = "Kenward-Roger",
                           baseline_by_time = TRUE, covars = character(0)) {
  d <- prep$data
  time_f <- sprintf("factor(%s)", prep$time)
  fixed <- sprintf("%s * %s", prep$group, time_f)
  if (!is.null(prep$baseline)) {
    fixed <- c(fixed, prep$baseline)
    if (isTRUE(baseline_by_time)) fixed <- c(fixed, sprintf("%s:%s", prep$baseline, time_f))
  }
  if (length(covars)) fixed <- c(fixed, covars)

  chain_start <- match(covariance, .LC_COV_CHAIN)
  chain <- if (is.na(chain_start)) unique(c(covariance, .LC_COV_CHAIN)) else .LC_COV_CHAIN[chain_start:length(.LC_COV_CHAIN)]

  fallback_log <- character(0)
  fit <- NULL
  used_cov <- NA_character_
  last_form <- NULL
  for (cs in chain) {
    cov_term <- sprintf("%s(%s | %s)", cs, time_f, prep$subject)
    form <- stats::as.formula(paste(prep$outcome, "~", paste(c(fixed, cov_term), collapse = " + ")))
    last_form <- form
    res <- tryCatch(list(model = mmrm::mmrm(form, data = d, method = df_method)),
                    error = function(e) list(error = conditionMessage(e)),
                    warning = function(w) list(warn = conditionMessage(w)))
    if (!is.null(res$model)) { fit <- res$model; used_cov <- cs; break }
    fallback_log <- c(fallback_log, sprintf("%s: %s", cs, res$error %||% res$warn %||% "unknown failure"))
  }
  if (is.null(fit)) {
    .lc_stop("MS_MODEL_FIT_FAILED", sprintf(
      "mmrm could not fit with any covariance structure in the fallback chain (%s). Last error(s): %s",
      paste(chain, collapse = " -> "), paste(utils::tail(fallback_log, 2), collapse = " | ")))
  }
  list(model = fit, engine = "mmrm", covariance_requested = covariance,
       covariance_used = used_cov, df_method = df_method,
       fallback_log = fallback_log, formula = last_form,
       fallback_triggered = !identical(used_cov, covariance))
}

# ======================================================== 4. cohort LMM ====

.lc_singular <- function(m) {
  sing <- tryCatch(lme4::isSingular(m, tol = 1e-4), error = function(e) NA)
  vc <- tryCatch(as.data.frame(lme4::VarCorr(m)), error = function(e) NULL)
  high_corr <- FALSE
  if (!is.null(vc) && "var2" %in% names(vc)) {
    corr_rows <- vc[!is.na(vc$var2), , drop = FALSE]
    if (nrow(corr_rows)) high_corr <- any(abs(corr_rows$sdcor) > 0.99, na.rm = TRUE)
  }
  conv_msgs <- tryCatch(m@optinfo$conv$lme4$messages, error = function(e) NULL)
  conv_bad <- length(conv_msgs) > 0
  list(degenerate = isTRUE(sing) || isTRUE(high_corr) || conv_bad,
       is_singular = isTRUE(sing), high_corr = isTRUE(high_corr),
       conv_messages = conv_msgs %||% character(0))
}

.lc_fit_lmer <- function(form, data) {
  msgs <- character(0)
  m <- withCallingHandlers(
    lmerTest::lmer(form, data = data, REML = TRUE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(model = m, warnings = msgs)
}

#' fit_cohort_lmm(): P2 sec 1.2/4.4's processing flow (rule LC-03).
#' `time_type` "factor" -> P2's "writeup A" (each visit its own dummy, random
#' intercept is the default unless the caller explicitly asks for a random
#' slope). "continuous" -> "writeup B" (a numeric time trend, random slope is
#' the auto default once K > 2, with the fallback chain below).
fit_cohort_lmm <- function(prep, time_type = "factor", random_effects = "auto",
                           baseline_handling = "none", covars = character(0)) {
  d <- prep$data
  k <- prep$k_time
  time_term <- if (time_type == "continuous") ".lc_time_c" else sprintf("factor(%s)", prep$time)

  fixed <- sprintf("%s * %s", prep$group, time_term)
  if (identical(baseline_handling, "ancova") && !is.null(prep$baseline)) fixed <- c(fixed, prep$baseline)
  if (length(covars)) fixed <- c(fixed, covars)
  fixed_rhs <- paste(fixed, collapse = " + ")

  re_req <- random_effects
  if (identical(re_req, "auto")) {
    re_req <- if (identical(time_type, "continuous") && k > 2) "intercept_slope" else "intercept"
  }
  if (identical(re_req, "intercept_slope") && k <= 2) {
    .lc_stop("MS_INVALID_RANDOM_EFFECTS", sprintf(
      "a random slope needs at least 3 timepoints to be identifiable (2 points per subject leave zero residual df to separate a subject-specific slope from a subject-specific intercept plus residual error). K = %d here. Use --random-effects intercept, or --time-type factor.", k))
  }
  k3_warning <- (k == 3) && identical(re_req, "intercept_slope")

  re_var <- time_term
  fallback_log <- character(0)
  re_structure <- NA_character_
  sensitivity_gls <- NULL

  if (identical(re_req, "intercept")) {
    form <- stats::as.formula(paste(prep$outcome, "~", fixed_rhs, "+ (1 |", prep$subject, ")"))
    r1 <- .lc_fit_lmer(form, d)
    fit <- r1$model; re_structure <- "intercept"; fallback_log <- r1$warnings
  } else {
    form1 <- stats::as.formula(paste(prep$outcome, "~", fixed_rhs, "+ (1 +", re_var, "|", prep$subject, ")"))
    r1 <- .lc_fit_lmer(form1, d)
    deg1 <- .lc_singular(r1$model)
    if (!deg1$degenerate) {
      fit <- r1$model; re_structure <- "intercept_slope"; fallback_log <- r1$warnings
    } else {
      fallback_log <- c(r1$warnings, sprintf("(1 + %s | subject) degenerate: %s", re_var,
                        paste(c(if (deg1$is_singular) "isSingular", if (deg1$high_corr) "|corr|>0.99",
                               deg1$conv_messages), collapse = "; ")))
      form2 <- stats::as.formula(paste(prep$outcome, "~", fixed_rhs, "+ (1 +", re_var, "||", prep$subject, ")"))
      r2 <- .lc_fit_lmer(form2, d)
      deg2 <- .lc_singular(r2$model)
      if (!deg2$degenerate) {
        fit <- r2$model; re_structure <- "intercept_slope_uncorrelated"; fallback_log <- c(fallback_log, r2$warnings)
      } else {
        fallback_log <- c(fallback_log, sprintf("(1 + %s || subject) also degenerate: %s", re_var,
                          paste(c(if (deg2$is_singular) "isSingular", deg2$conv_messages), collapse = "; ")))
        form3 <- stats::as.formula(paste(prep$outcome, "~", fixed_rhs, "+ (1 |", prep$subject, ")"))
        r3 <- .lc_fit_lmer(form3, d)
        fit <- r3$model; re_structure <- "intercept_fallback"; fallback_log <- c(fallback_log, r3$warnings)
        # LC-03: a forced fallback to random-intercept-only must ALSO run an
        # unstructured-covariance sensitivity fit -- P2 sec 4.4 shows a case
        # where the fallback random-effects models all agree (P~0.051) while
        # UN disagrees (P=0.033), and NOT showing the UN number amounts to
        # hiding a legitimate alternative analysis that changes the conclusion.
        # gls() needs TIME AS A FACTOR in the mean formula regardless of
        # time_type (an unstructured covariance is only defined over a finite
        # set of occasions), so re_var (possibly ".lc_time_c") is swapped for
        # factor(time) here.
        un_time_f <- sprintf("factor(%s)", prep$time)
        gls_form <- stats::as.formula(paste(prep$outcome, "~", gsub(re_var, un_time_f, fixed_rhs, fixed = TRUE)))
        sensitivity_gls <- tryCatch(
          nlme::gls(gls_form, data = d,
                   correlation = nlme::corSymm(form = stats::as.formula(paste("~ .lc_time_index |", prep$subject))),
                   weights = nlme::varIdent(form = stats::as.formula(paste("~ 1 |", un_time_f)))),
          error = function(e) { fallback_log <<- c(fallback_log, sprintf("UN sensitivity gls() also failed: %s", conditionMessage(e))); NULL })
      }
    }
  }

  final_deg <- .lc_singular(fit)
  list(model = fit, engine = "lmer", time_type = time_type, re_structure = re_structure,
       re_requested = re_req, degenerate = final_deg$degenerate, k3_warning = k3_warning,
       fallback_log = fallback_log, sensitivity_gls = sensitivity_gls,
       fallback_triggered = !identical(re_structure, re_req) && !identical(re_req, "intercept"))
}

# =============================================================== 5. GEE ====

#' fit_gee(): P2 sec 7.3's non-negotiable guard (rule LC-06) sits BEFORE any
#' call to geepack::geeglm() with corstr="unstructured" -- that combination,
#' with waves supplied and a non-monotone missingness pattern, segfaults the
#' R process (exit code 139 / 0xC0000005), not merely errors. Never remove
#' this check to "try it anyway".
fit_gee <- function(prep, corstr = "exchangeable", covars = character(0),
                    family = stats::gaussian(),
                    small_cluster_correction = "auto") {
  d <- prep$data
  if (identical(corstr, "unstructured") && !prep$monotone) {
    .lc_stop("MS_INVALID_CORSTR", sprintf(
      "corstr='unstructured' with waves= and a NON-monotone missingness pattern (%d subject(s) have a gap that is not a simple dropout, e.g. {1,3,4} instead of {1,2,3}) is known to crash geepack::geeglm() (R process segfault, not a catchable error -- P2-longitudinal-change.md sec 7.3). Use one of: (a) --gee-corstr exchangeable; (b) --engine mmrm or --engine lmer (a likelihood-based model handles non-monotone missingness natively); (c) --engine glmmTMB.",
      prep$n_non_monotone))
  }
  need_waves <- corstr %in% c("ar1", "unstructured")

  time_f <- sprintf("factor(%s)", prep$time)
  fixed <- c(sprintf("%s * %s", prep$group, time_f))
  # Match fit_survey()'s existing baseline handling (P2 sec 1.1's ANCOVA-type
  # baseline covariate) so an alternate-engine sensitivity comparison (rule
  # LC-04) re-fits the SAME analysis, not a baseline-unadjusted model
  # labelled as if it were only an engine change -- a baseline-unadjusted
  # GEE can flip the sign of the group effect relative to a baseline-
  # adjusted MMRM/LMM under baseline imbalance, exactly the LC-01 landmine
  # this module otherwise guards against.
  if (!is.null(prep$baseline)) fixed <- c(fixed, prep$baseline)
  if (length(covars)) fixed <- c(fixed, covars)
  form <- stats::as.formula(paste(prep$outcome, "~", paste(fixed, collapse = " + ")))

  # geepack::geeglm() needs `id` to behave as a clean, densely-coded cluster
  # index. A non-numeric --subject id (the normal clinical case: "S001",
  # "P001", a UUID, ...) passed straight through has been observed to
  # silently corrupt geepack's internal cluster map (its own diagnostic:
  # "diff(as.numeric(id)): NAs introduced by coercion", followed by
  # "Negative variance estimate obtained!") -- the call still returns an
  # object, so nothing here catches it as an error; it just ships zero-width
  # CIs and p_value == 0 downstream. `d` is already sorted by
  # (subject, .lc_time_index) at this point (prep_longitudinal()), so
  # recoding subject id to a dense integer via its own first-appearance
  # order preserves the required "one subject's rows are contiguous" layout
  # exactly, with no dependence on whatever type/format --subject happened
  # to be.
  id_vec <- as.integer(factor(d[[prep$subject]], levels = unique(d[[prep$subject]])))
  args <- list(formula = form, id = id_vec, data = d, family = family, corstr = corstr)
  if (need_waves) args$waves <- d$.lc_time_index
  fit <- do.call(geepack::geeglm, args)

  n_clusters <- length(unique(d[[prep$subject]]))
  robust <- list(method = "sandwich_z")
  cc_log <- character(0)
  # IMPORTANT SCOPE NOTE (recorded honestly rather than silently claimed):
  # clubSandwich::coef_test() returns a small-sample-corrected (CR2) test
  # PER MODEL COEFFICIENT (e.g. "grpB", "grpB:visit_f3"), not per
  # emmeans::contrast() row (the group difference AT each timepoint) -- the
  # two are not the same quantity once treatment coding is involved, and
  # turning one into the other correctly needs a coefficient-combination
  # step this engine version does not implement. So CR2 here is surfaced as
  # an informational coefficient-level table (LC-07), NOT substituted into
  # tables/*_differences_by_timepoint.csv -- that table's SE/df/P for a
  # <40-cluster GEE run still come from geeglm's own sandwich estimator,
  # which P2-longitudinal-change.md sec 3.3/5.2 shows is anti-conservative
  # by up to 3.6x in exactly this situation. LC-07 states this explicitly
  # every time it applies, rather than a bare "correction applied" that
  # would overstate what actually reached the primary table.
  if (identical(small_cluster_correction, "auto") && n_clusters < 40 ||
      identical(small_cluster_correction, "CR2")) {
    cr2 <- tryCatch(
      clubSandwich::coef_test(fit, vcov = "CR2", cluster = d[[prep$subject]], test = "Satterthwaite"),
      error = function(e) { cc_log <<- c(cc_log, sprintf("clubSandwich CR2 on geeglm failed: %s", conditionMessage(e))); NULL })
    if (!is.null(cr2)) {
      robust <- list(method = "CR2_geeglm_coefficient_level", cr2 = cr2)
    } else {
      # P2 sec 7.4: clubSandwich's targetVariance.geeglm() cannot rebuild an
      # unequal-cluster-length working correlation matrix. The documented
      # workaround is glm(family, independence-equivalent) + CR2, at the
      # cost of the working-correlation efficiency gain.
      glm_fit <- stats::glm(form, data = d, family = family)
      cr2b <- tryCatch(
        clubSandwich::coef_test(glm_fit, vcov = "CR2", cluster = d[[prep$subject]], test = "Satterthwaite"),
        error = function(e) { cc_log <<- c(cc_log, sprintf("glm()+CR2 fallback also failed: %s", conditionMessage(e))); NULL })
      if (!is.null(cr2b)) {
        robust <- list(method = "CR2_glm_fallback_coefficient_level", cr2 = cr2b, glm_model = glm_fit)
      } else {
        cc_log <- c(cc_log, "small-cluster correction unavailable at any level; using uncorrected GEE sandwich z (anti-conservative for <40 clusters, P2 sec 3.3/5.2).")
      }
    }
  }
  if (n_clusters < 40) {
    cc_log <- c(cc_log, sprintf(
      "%d clusters (<40): a coefficient-level CR2 small-sample correction (method=%s) is provided for reference in tables/*_gee_small_cluster_robust.csv, but this engine version does NOT yet propagate it into the per-timepoint contrast table -- tables/*_differences_by_timepoint.csv's SE/df/P for this run still come from geeglm's uncorrected sandwich estimator, which P2-longitudinal-change.md sec 3.3/5.2 found anti-conservative by up to 3.6x in a comparable small-cluster GEE fit. Treat this run's per-timepoint P values with that in mind.",
      n_clusters, robust$method))
  }
  list(model = fit, engine = "gee", corstr = corstr, waves_used = need_waves,
       n_clusters = n_clusters, robust = robust, cc_log = cc_log)
}

# =========================================================== 6. survey =====

#' fit_survey(): weighted longitudinal cohorts (HRS/CHARLS/ELSA-style panels
#' -- P2 sec 9). survey has no likelihood-based mixed model; the sanctioned
#' route is svyglm(), which is algebraically a design-based GEE-independence
#' fit (P2 sec 9(2), verified to 2.8e-14 against geeglm(corstr="independence")
#' in the unweighted case).
fit_survey <- function(prep, weights, svy_strata = NULL, svy_psu = NULL, svy_nest = TRUE,
                       covars = character(0), family = stats::gaussian()) {
  d <- prep$data
  time_f <- sprintf("factor(%s)", prep$time)
  fixed <- c(sprintf("%s * %s", prep$group, time_f))
  if (!is.null(prep$baseline)) fixed <- c(fixed, prep$baseline)
  if (length(covars)) fixed <- c(fixed, covars)
  form <- stats::as.formula(paste(prep$outcome, "~", paste(fixed, collapse = " + ")))

  # WP-F3.1: build the design ONCE on the FULL rows (prep$data_full), then
  # reach the analysis rows by subset() (safe_domain()). Row-filtering first
  # and calling svydesign() on the survivors loses the stratum/PSU
  # bookkeeping of every PSU whose rows were dropped by missingness, which
  # mis-states the SE (_shared/docs/survey_design.md sec 1/3).
  # A row outside the analysis domain that has NO design information
  # (missing weight/stratum/PSU) cannot be placed in the design at all and
  # contributes no PSU bookkeeping either; only those rows are removed
  # before the design is built. A domain row with missing design information
  # is left in, so svydesign()'s own refusal fires exactly as before.
  full <- prep$data_full
  des_cols <- unique(c(weights, svy_strata, svy_psu))
  des_cols <- des_cols[!is.na(des_cols) & nzchar(des_cols)]
  miss_cols <- setdiff(des_cols, names(full))
  if (length(miss_cols)) .lc_stop("MS_MISSING_COLUMNS", paste(miss_cols, collapse = ", "))
  no_design_info <- !stats::complete.cases(full[, des_cols, drop = FALSE])
  full <- full[!(no_design_info & !full$.lc_keep), , drop = FALSE]
  des_full <- build_design(full, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
  des <- safe_domain(des_full, expr = ".lc_keep", label = "longitudinal analysis rows (outcome/time present, covariate-complete subjects)")
  design_df <- tryCatch(survey::degf(des), error = function(e) NA_real_)
  # Lonely-PSU handling follows the shared library's documented default
  # (attr ms_lonely_psu_default, "adjust") for the svyglm() call below, and
  # the option is restored on exit (survey_design.md sec 4.3).
  old_lonely <- getOption("survey.lonely.psu")
  options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
  on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
  # A model that needs more parameters than the design has degrees of
  # freedom cannot estimate every contrast -- svyglm() itself does not
  # refuse this; it silently returns a fit whose covariance solve() is
  # singular (stderr: "system is computationally singular", easy to miss),
  # which then surfaces downstream as EVERY per-timepoint CI/P coming back
  # "not estimable" with zero QC rules triggered and exit 0 -- a genuinely
  # silent degradation, not a message a user would see. Counting parameters
  # off the same formula/data the fit itself uses keeps this check from
  # drifting out of sync with what actually gets fit.
  n_params <- tryCatch(ncol(stats::model.matrix(form, data = d)), error = function(e) NA_integer_)
  if (!is.na(design_df) && !is.na(n_params) && design_df < n_params) {
    .lc_stop("MS_DESIGN_DF_INSUFFICIENT", sprintf(
      "the complex survey design has only %.0f design degree(s) of freedom (from --svy-strata/--svy-psu), fewer than the %d parameter(s) this model needs to estimate (%s). Every contrast would come back not estimable (svyglm's own covariance solve() would be singular). Reduce the model (fewer --covars, coarser --time grouping) or check --svy-strata/--svy-psu are not over-specified for how many PSUs this data actually has.",
      design_df, n_params, paste(deparse(form), collapse = " ")))
  }
  fit <- survey::svyglm(form, design = des, family = family)
  list(model = fit, engine = "svyglm", design = des, design_df = design_df, n_params = n_params)
}

# ================================================ 7. emm / interaction =====

#' lc_emm_and_tests(): the shared post-fit extraction every engine funnels
#' through -- estimated marginal means, the omnibus interaction test, and
#' the per-timepoint group contrast, ALL from emmeans::joint_tests()/
#' contrast() rather than a mix of anova()/emmeans() (P2 sec 7.5: those two
#' do not agree on df for the same model). Sets pbkrtest.limit/lmerTest.limit
#' to nrow(data) first (rule LC-08) so emmeans never silently falls back to
#' an asymptotic df past its internal n=3000 default, then reads the actual
#' df back out and asserts it is not silently Inf when a finite-sample method
#' was requested.
lc_emm_and_tests <- function(fit_result, prep, df_method_declared, multiplicity = "none", alpha = 0.05,
                             outcome_type = "continuous") {
  m <- fit_result$model
  n_rows <- nrow(prep$data)
  ci_level <- 1 - alpha
  emmeans::emm_options(pbkrtest.limit = max(n_rows, 3000), lmerTest.limit = max(n_rows, 3000))
  # Defect C10: for an lmer fit, emmeans picks its df method from lmer.df
  # (default Kenward-Roger), NOT from --df-method, so a run that declared
  # Satterthwaite silently computed Kenward-Roger. The declared method is now
  # passed to every emmeans()/joint_tests() call.
  lmer_df <- lc_lmer_df(fit_result, df_method_declared)
  emm_extra <- if (is.null(lmer_df)) list() else list(lmer.df = lmer_df)
  # WP-N6: an engine may carry extra emmeans arguments (the glmm engine's
  # offset = 0, i.e. rates per ONE unit of exposure). Absent for every other
  # engine, so their calls are unchanged.
  emm_extra <- c(emm_extra, fit_result$emm_args %||% list())

  # For a non-continuous outcome, emm_df (the TABLE/FIGURE of levels) is
  # reported on the response scale (a probability/rate emmeans derives via
  # type="response") -- comparing that against an observed proportion later
  # (the EMM-vs-observed sanity figure) on a common scale. Contrasts stay on
  # the LINK scale (the default) so the group difference is a log-OR/log-IRR
  # that this file's callers exponentiate into an OR/IRR; averaging on the
  # response scale first and differencing after would not be the same number.
  emm_type <- if (identical(outcome_type, "continuous")) "link" else "response"

  group_f <- prep$group
  # A model fit with time_type="continuous" (lmer cohort, writeup B) carries
  # the timepoint as ".lc_time_c", not `prep$time` itself -- the reference
  # grid must be requested on the model's own term name, evaluated AT the
  # actual observed timepoint values, or emmeans has no variable of that name
  # to build a grid over ("No variable named <time> in the reference grid").
  # data = prep$data is passed EXPLICITLY to every emmeans/joint_tests() call
  # below. Without it, emmeans's recover_data() tries to re-evaluate the
  # model's own stored data= argument expression in the model's formula
  # environment -- which fails ("We are unable to reconstruct the data")
  # whenever the model was fit inside a helper function (every engine
  # function in this file IS one), because that expression's home
  # environment is the helper's own call frame, not this function's.
  # Verified with a minimal repro before writing this comment: identical
  # failure whether the helper's data argument is named "data" or something
  # else entirely -- passing data= explicitly here is the actual fix, not a
  # naming workaround.
  uses_time_c <- identical(fit_result$time_type, "continuous") && identical(fit_result$engine, "lmer")
  if (uses_time_c) {
    time_form <- stats::as.formula(sprintf("~ %s | .lc_time_c", group_f))
    emm <- do.call(emmeans::emmeans, c(list(m, time_form, at = list(.lc_time_c = as.numeric(prep$time_levels)),
                                            data = prep$data), emm_extra))
  } else {
    time_form <- stats::as.formula(sprintf("~ %s | %s", group_f, prep$time))
    emm <- do.call(emmeans::emmeans, c(list(m, time_form, data = prep$data), emm_extra))
  }
  # `emm` itself stays on the LINK scale (contrast() below needs that for a
  # correct OR/IRR); emm_df (the table/figure of LEVELS) is a separate
  # summary() call with type= applied, so a binary/count outcome's EMM table
  # reports a probability/rate, not a raw log-odds/log-rate. level= wires
  # --alpha through to the actual interval width (not just its printed
  # label) -- ci_level = 1 - alpha, computed once above.
  emm_df <- as.data.frame(summary(emm, type = emm_type, level = ci_level))
  if (uses_time_c) names(emm_df)[names(emm_df) == ".lc_time_c"] <- prep$time

  jt <- tryCatch(do.call(emmeans::joint_tests, c(list(m, data = prep$data), emm_extra)),
                 error = function(e) NULL)

  ct <- emmeans::contrast(emm, "revpairwise")
  # adjust="none" is NOT the default for a "revpairwise" contrast object --
  # emmeans::summary()'s own default for a pairwise-family contrast is
  # adjust="tukey", applied within each `by` group (here, within each
  # timepoint). Leaving that implicit silently Tukey-adjusts the table this
  # module documents and drafts as "raw" (unadjusted) P and CI -- inert with
  # exactly 2 groups (a single contrast per timepoint has nothing to adjust
  # for), wrong as soon as a third arm exists. adjust="none" here is what
  # actually makes "raw" true.
  ct_raw <- as.data.frame(summary(ct, adjust = "none", infer = c(TRUE, TRUE), level = ci_level))
  ct_adj <- if (!identical(multiplicity, "none")) {
    as.data.frame(summary(ct, by = NULL, adjust = multiplicity, infer = c(TRUE, TRUE), level = ci_level))
  } else NULL
  if (uses_time_c) {
    names(ct_raw)[names(ct_raw) == ".lc_time_c"] <- prep$time
    if (!is.null(ct_adj)) names(ct_adj)[names(ct_adj) == ".lc_time_c"] <- prep$time
  }

  # Guard against a fully-degenerate contrast set reaching a draft as if it
  # were a real result (e.g. a survey design with fewer design df than model
  # parameters, or a corrupted cluster id): if EVERY contrast has both a
  # non-finite P value and a non-finite CI, this is not an estimable model,
  # regardless of engine. fit_survey() also stops proactively on the design-
  # df-vs-parameter-count version of this; this is the engine-agnostic
  # backstop for any other route into the same failure mode.
  p_finite <- is.finite(ct_raw$p.value)
  ct_lo <- ct_raw$lower.CL %||% ct_raw$asymp.LCL
  ct_hi <- ct_raw$upper.CL %||% ct_raw$asymp.UCL
  ci_finite <- is.finite(ct_lo) & is.finite(ct_hi)
  if (nrow(ct_raw) && !any(p_finite) && !any(ci_finite)) {
    .lc_stop("MS_NOT_ESTIMABLE", sprintf(
      "every one of the %d per-timepoint contrast(s) came back with a non-finite P value AND a non-finite confidence interval -- this is a degenerate fit (e.g. too few design/model degrees of freedom, or a corrupted subject/cluster id), not a real result. A draft built from these numbers would report every timepoint as 'not estimable', which is not a finding.",
      nrow(ct_raw)))
  }
  # Defense against the id-coercion failure mode directly: a contrast whose
  # standard error is exactly zero/NaN, or whose P value is exactly 0, is
  # not a legitimate Wald/t-based result (P == 0 exactly only happens when
  # the SE collapsed to 0, driving the test statistic to +/-Inf). This is
  # the specific signature a non-numeric --subject id silently breaking
  # geepack's cluster map leaves behind.
  se_col <- if ("SE" %in% names(ct_raw)) ct_raw$SE else rep(NA_real_, nrow(ct_raw))
  bad_se <- !is.na(se_col) & (se_col <= 0 | !is.finite(se_col))
  bad_p0 <- !is.na(ct_raw$p.value) & ct_raw$p.value <= 0
  if (any(bad_se) || any(bad_p0)) {
    .lc_stop("MS_DEGENERATE_CONTRAST", sprintf(
      "%d contrast(s) have a zero/non-finite standard error and/or a P value of exactly 0 -- not a legitimate result. This is the signature of a broken cluster/subject id map (e.g. a non-numeric --subject id silently corrupting geepack's id handling) or another degenerate fit. Check --subject '%s' identifies the same clusters the model was actually fit on before trusting any number from this run.",
      sum(bad_se | bad_p0), prep$subject))
  }

  # LC-08 consistency check: if a finite-sample df method was declared but
  # emmeans reports every df as (effectively) infinite, it silently switched
  # to the asymptotic approximation (P2 sec 7.5's n>3000 pbkrtest.limit/
  # lmerTest.limit ceiling) -- the pbkrtest.limit/lmerTest.limit set above
  # should prevent this outright; this is a belt-and-braces readback.
  df_col <- if ("df" %in% names(ct_raw)) ct_raw$df else NA_real_
  if (df_method_declared %in% c("Kenward-Roger", "Satterthwaite", "Between-Within", "Residual") &&
      length(df_col) && all(is.infinite(df_col) | is.na(df_col))) {
    .lc_stop("MS_DF_METHOD_MISMATCH", sprintf(
      "df_method='%s' was declared but emmeans returned Inf/NA degrees of freedom for every contrast -- it silently fell back to an asymptotic approximation. This should not happen given the pbkrtest.limit/lmerTest.limit set on this data (n=%d); if it does, the model object itself may not carry df information (check the engine).",
      df_method_declared, n_rows))
  }

  list(emm = emm, emm_df = emm_df, joint_tests = jt, contrast_raw = ct_raw,
       contrast_adjusted = ct_adj, df_actual = unique(df_col[is.finite(df_col)]),
       ci_level = ci_level)
}

#' C10: map the reader-facing --df-method to emmeans' lmer.df token. NULL for
#' any non-lmer engine (mmrm carries its df method inside the fit itself).
#' Only Kenward-Roger and Satterthwaite exist for an lmer fit in emmeans.
lc_lmer_df <- function(fit_result, df_method_declared) {
  if (!identical(fit_result$engine, "lmer")) return(NULL)
  tok <- switch(df_method_declared %||% "",
                "Kenward-Roger" = "kenward-roger",
                "Satterthwaite" = "satterthwaite",
                NULL)
  if (is.null(tok)) {
    .lc_stop("MS_INVALID_PARAMETER", sprintf(
      "--df-method '%s' is not available for --engine lmer; use Kenward-Roger or Satterthwaite (Residual and Between-Within are mmrm-only).",
      df_method_declared))
  }
  tok
}

#' C11: baseline imbalance on ONE row per subject. Baseline is constant
#' within subject; testing it on all visit rows multiplies n by K and gives a
#' pseudo-replicated (too small) P value.
lc_baseline_imbalance <- function(data, subject, baseline, group) {
  d1 <- data[!duplicated(data[[subject]]), , drop = FALSE]
  bym <- stats::aggregate(d1[[baseline]], by = list(g = d1[[group]]), FUN = mean, na.rm = TRUE)
  if (nrow(bym) != 2) return(NULL)
  tt <- tryCatch(stats::t.test(d1[[baseline]] ~ d1[[group]]), error = function(e) NULL)
  list(mean_by_group = stats::setNames(bym$x, bym$g), diff = bym$x[2] - bym$x[1],
       p_value = if (!is.null(tt)) tt$p.value else NA_real_, n_subjects = nrow(d1))
}

# ============================================== 8. effect_table builders ===

#' Effect-scale label for outcome_type, mirroring assoc-workflow's
#' effect_label() but scoped to what this module fits (no cox time-to-event
#' branch -- a longitudinal survival endpoint is a different model family).
lc_effect_label <- function(outcome_type, engine) {
  if (identical(outcome_type, "continuous")) return(list(abbr = "mean_diff", ratio = FALSE, scope = NA_character_))
  ratio_type <- if (identical(outcome_type, "binary")) "OR" else "IRR"
  scope <- if (engine %in% c("gee", "svyglm")) "population-averaged" else "subject-specific"
  list(abbr = ratio_type, ratio = TRUE, scope = scope)
}

# ------------------------------------------------- reader-facing labels ----
# Display-name maps for the internal engine/schema tokens this file passes
# around (covariance-structure codes, GEE working-correlation codes, the
# effect_type abbreviation, and the internal df_method_for_report string) --
# these tokens are the right vocabulary for code and for provenance/, but
# were previously interpolated as-is into reader-facing tables/prose (e.g.
# "using a us covariance structure", a Table 2 header literally reading
# "mean_diff", a footnote reading "df method: robust_sandwich_or_CR2"). Any
# code not in a map below falls back to itself, so an unrecognised future
# code still prints something rather than erroring.

.LC_COVARIANCE_LABELS <- c(
  us    = "unstructured",
  toeph = "heterogeneous Toeplitz",
  csh   = "heterogeneous compound symmetry",
  ar1h  = "heterogeneous first-order autoregressive",
  toep  = "Toeplitz",
  ad    = "ante-dependence",
  adh   = "heterogeneous ante-dependence",
  cs    = "compound symmetry",
  ar1   = "first-order autoregressive")
lc_covariance_label <- function(code) unname(.LC_COVARIANCE_LABELS[code] %||% code)

.LC_GEE_CORSTR_LABELS <- c(
  exchangeable = "exchangeable",
  ar1          = "first-order autoregressive",
  unstructured = "unstructured",
  independence = "independence")
lc_corstr_label <- function(code) unname(.LC_GEE_CORSTR_LABELS[code] %||% code)

#' Friendly text for the estimate-column header of a between-group effect
#' (Table 2). OR/IRR are already the field's own conventional abbreviations,
#' so they pass through unchanged; only the internal schema token
#' "mean_diff" needs translating.
lc_effect_display_label <- function(abbr) {
  switch(abbr, mean_diff = "Mean difference", abbr)
}

#' Friendly text for the estimate-column header of an EMM (level) row
#' (Table 1), by outcome scale.
lc_emm_display_label <- function(outcome_type) {
  switch(outcome_type,
    continuous = "Estimated marginal mean",
    binary = "Estimated marginal probability",
    count = "Estimated marginal rate",
    "Estimated marginal mean")
}

#' Friendly text for the internal df_method_for_report token used in
#' footnotes (this is NOT the same string as --df-method for mmrm/lmer,
#' which is already reader-facing, e.g. "Kenward-Roger").
.LC_DF_METHOD_LABELS <- c(
  robust_sandwich_or_CR2 = "robust sandwich (or small-sample CR2 where available; see qc/*_warnings.md rule LC-07)",
  design_df = "complex survey design degrees of freedom",
  wald_asymptotic = "Wald z tests (asymptotic; no finite-sample degrees-of-freedom correction)")
lc_df_method_label <- function(code) unname(.LC_DF_METHOD_LABELS[code] %||% code)

#' emm_table(): EMM (level) rows for the effect_table -- effect_type "emmean"
#' (P2-longitudinal-change.md open_issue #1: n_unweighted for an EMM row is
#' filled with the observed N in that group*time cell, the documented
#' pragmatic default while the cross-module semantics is undecided).
#' emm_df is already on the reporting scale by the time it reaches here (raw
#' mean for a continuous outcome; probability/rate for binary/count, via
#' lc_emm_and_tests()'s summary(emm, type="response") -- see that function's
#' own comment). No further exp() here: that would double-transform a
#' response-scale binary/count row, which is a real bug this file had until
#' a synthetic-binary-outcome smoke run showed a 1.96 SD gap between the
#' "EMM" line and the observed proportions on the same figure.
emm_effect_rows <- function(emm_df, prep, group, time, analysis_id, ratio, hash, ci_level = 0.95) {
  n_cell <- stats::aggregate(stats::as.formula(sprintf("%s ~ %s + %s", prep$outcome, group, time)),
                             data = prep$data, FUN = length)
  names(n_cell)[3] <- "n_cell"
  merged <- merge(emm_df, n_cell, by = c(group, time), all.x = TRUE)
  # merge.data.frame's default sort=TRUE re-sorts its "by" columns
  # ALPHABETICALLY even when they are factors with a deliberate custom level
  # order (verified: a `week` factor leveled Week2<Week4<Week6<Week12 comes
  # back out of merge() as Week12,Week2,Week4,Week6) -- this is what was
  # still silently undoing a correct --time-levels order downstream of a
  # perfectly correctly-ordered `emm_df`. Re-impose the real order
  # explicitly rather than relying on merge()'s.
  merged <- merged[order(merged[[group]],
                         match(as.character(merged[[time]]), as.character(prep$time_levels))), , drop = FALSE]
  est <- merged$emmean %||% merged$response %||% merged$prob %||% merged$rate
  se_col <- if ("SE" %in% names(merged)) merged$SE else NA_real_
  ci_lo <- merged$lower.CL %||% merged$asymp.LCL
  ci_hi <- merged$upper.CL %||% merged$asymp.UCL
  out <- add_effect_rows(
    term = as.character(merged[[group]]), level = as.character(merged[[time]]),
    analysis_id = analysis_id, effect_type = "emmean",
    estimate = est, ci_low = ci_lo, ci_high = ci_hi,
    ci_level = ci_level, n_unweighted = as.integer(merged$n_cell),
    design_df = if ("df" %in% names(merged)) merged$df else NA_real_,
    weighted = FALSE, model_spec_hash = hash,
    notes = "EMM at the model's reference covariate values (see Methods); n_unweighted is the observed group x time cell count, not the model's effective sample size.",
    validate = FALSE)
  # `se` is a module-specific extension column (not part of
  # EFFECT_TABLE_SCHEMA, which validate_effect_table()/combine_effect_tables()
  # both tolerate) -- carried alongside the schema columns so the EMM table
  # (tables/*_emm_by_timepoint.{csv,md}) can report SE(SE)/CI the way the
  # trajectory figure's own +/- SE error bars do, rather than an SE-less
  # table next to an SE-bearing figure. `merged` and `out` share row order
  # (out is exactly new_rows here, since add_effect_rows() was called with
  # et = NULL), so a plain positional assignment is safe.
  out$se <- se_col
  out
}

#' diff_effect_rows(): per-timepoint group-difference rows -- effect_type
#' mean_diff/OR/IRR depending on outcome_type, with BOTH raw and (if
#' requested) multiplicity-adjusted P alongside each other (rule LC-09;
#' P0-assoc-workflow.md's "never let p_adjusted overwrite p_value" rule
#' applies here identically).
diff_effect_rows <- function(ct_raw, ct_adj, time, analysis_id, ratio, hash, effect_type = "mean_diff",
                             adjust_method = NA_character_, ci_level = 0.95,
                             prep = NULL, group = NULL) {
  est <- ct_raw$estimate
  ci_lo <- ct_raw$lower.CL %||% ct_raw$asymp.LCL
  ci_hi <- ct_raw$upper.CL %||% ct_raw$asymp.UCL
  if (ratio) { est <- exp(est); ci_lo <- exp(ci_lo); ci_hi <- exp(ci_hi) }
  p_adj <- rep(NA_real_, nrow(ct_raw))
  p_meth <- rep(NA_character_, nrow(ct_raw))
  if (!is.null(ct_adj)) {
    # Join on (contrast, timepoint), NOT timepoint alone -- with >2 groups,
    # more than one contrast row shares a timepoint, and matching by
    # timepoint only hands every contrast at that timepoint the FIRST
    # contrast's adjusted P (silently wrong for every row after the first).
    key_raw <- paste(ct_raw$contrast, ct_raw[[time]], sep = "\r")
    key_adj <- paste(ct_adj$contrast, ct_adj[[time]], sep = "\r")
    ord <- match(key_raw, key_adj)
    if (anyNA(ord)) {
      .lc_stop("MS_SCHEMA_INTERNAL", "diff_effect_rows(): could not match every raw contrast row to its multiplicity-adjusted counterpart by (contrast, timepoint) -- the adjusted-P join would be unsafe to use.")
    }
    p_adj <- ct_adj$p.value[ord]
    p_meth <- rep(adjust_method, nrow(ct_raw))
    # Sanity check: every documented multiplicity correction (bonferroni/
    # holm/sidak/...) can only ever inflate a P value, never shrink it -- if
    # the join above assigned a row the WRONG contrast's adjusted P, this is
    # a cheap, always-true invariant to catch it against (a strict rank-order
    # check was tried here first and rejected: capping at 1 legitimately
    # collapses several DIFFERENT raw P values to the SAME adjusted P, which
    # breaks strict order() agreement even in a correct implementation).
    ok_idx <- !is.na(ct_raw$p.value) & !is.na(p_adj)
    if (any(ok_idx) && any(p_adj[ok_idx] < ct_raw$p.value[ok_idx] - 1e-8)) {
      .lc_stop("MS_SCHEMA_INTERNAL", "diff_effect_rows(): a multiplicity-adjusted P value is SMALLER than its own raw P value after the (contrast, timepoint) join -- every documented correction can only inflate P, so this means the join assigned some row the wrong contrast's adjusted P.")
    }
  }
  # n_unweighted for a difference row: the timepoint's COMBINED two-group
  # cell count (P2-longitudinal-change.md sec 14.6 open_issue #1's settled
  # decision) -- the EMM table already fills this (emm_effect_rows()); the
  # difference table shipped it as NA/"--" on every row with no reference
  # documenting the gap, which is the actual defect (not that N is hard to
  # compute -- the same aggregate() emm_effect_rows() already uses answers
  # it directly).
  n_uw <- rep(NA_integer_, nrow(ct_raw))
  if (!is.null(prep) && !is.null(group)) {
    n_cell <- stats::aggregate(stats::as.formula(sprintf("%s ~ %s + %s", prep$outcome, group, time)),
                               data = prep$data, FUN = length)
    names(n_cell)[3] <- "n_cell"
    # emmeans's default "revpairwise" contrast label is "LevelB - LevelA"
    # (the two group levels being differenced, joined by " - "); recover
    # them to look up each level's cell count at this row's timepoint.
    get_n <- function(contrast_lbl, tp) {
      parts <- trimws(strsplit(as.character(contrast_lbl), " - ", fixed = TRUE)[[1]])
      if (length(parts) != 2) return(NA_integer_)
      rows <- n_cell[as.character(n_cell[[group]]) %in% parts & as.character(n_cell[[time]]) == as.character(tp), , drop = FALSE]
      if (!nrow(rows)) return(NA_integer_)
      as.integer(sum(rows$n_cell))
    }
    n_uw <- vapply(seq_len(nrow(ct_raw)), function(i) get_n(ct_raw$contrast[i], ct_raw[[time]][i]), integer(1))
  }
  # emmeans' default "revpairwise" contrast label always joins the two group
  # levels with " - " ("LevelB - LevelA"), which reads as a subtraction --
  # correct convention for a difference-scale contrast (mean_diff), but the
  # field's convention for a RATIO-scale contrast (OR/IRR) is "vs", not "-"
  # (nothing is actually subtracted on a ratio scale). Only the display
  # term is touched; ct_raw$contrast itself (used for the by-(contrast,
  # timepoint) join above) is untouched.
  term_disp <- if (ratio) gsub(" - ", " vs ", ct_raw$contrast, fixed = TRUE) else ct_raw$contrast
  add_effect_rows(
    term = term_disp, level = as.character(ct_raw[[time]]),
    analysis_id = analysis_id, effect_type = effect_type,
    estimate = est, ci_low = ci_lo, ci_high = ci_hi, ci_level = ci_level,
    p_value = ct_raw$p.value, p_adjusted = p_adj, p_adj_method = p_meth,
    n_unweighted = n_uw, design_df = if ("df" %in% names(ct_raw)) ct_raw$df else NA_real_,
    weighted = FALSE, model_spec_hash = hash, validate = FALSE)
}

#' interaction_effect_rows(): the omnibus test rows (group / time / group:time)
#' straight from emmeans::joint_tests(), so this table and the per-timepoint
#' difference table always share one df method (rule LC-08).
interaction_effect_rows <- function(jt, analysis_id, hash) {
  if (is.null(jt) || !nrow(jt)) return(new_effect_table())
  jt <- as.data.frame(jt)
  out <- add_effect_rows(
    term = jt$`model term`, analysis_id = analysis_id, effect_type = "other",
    estimate = jt$F.ratio, p_value = jt$p.value,
    n_unweighted = NA_integer_, design_df = jt$df2, weighted = FALSE,
    model_spec_hash = hash,
    notes = sprintf("F(%s,%s)", jt$df1, jt$df2), validate = FALSE)
  # `df1` is a module-specific extension column, same rationale as `se` in
  # emm_effect_rows(): design_df already carries df2, so this is the
  # numerator df, kept as a real numeric column rather than only inside the
  # free-text `notes` string -- a reader-facing Table 3 needs df1/df2 as
  # actual columns, not text to parse back out.
  out$df1 <- jt$df1
  out
}
