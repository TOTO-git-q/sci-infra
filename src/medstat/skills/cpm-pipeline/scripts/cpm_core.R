# cpm_core.R -- computational engine for cpm-pipeline (clinical prediction
# model workup: sample size, variable selection + suppression-variable scan,
# model fit, discrimination, calibration, DCA, bootstrap internal validation,
# nomogram). ASCII only on purpose (see _shared/docs/CONVENTIONS.md sec 2).
#
# Method basis: research/phase2/P2-cpm-pipeline.md (TRIPOD+AI 2024, PMID
# 38626948; Van Calster 2019, PMID 31842878; Steyerberg 2001, PMID 11470385;
# Vickers 2019, PMID 31592444; Riley 2019/2020; Heinze 2018, PMID 29292533).
# Every "land mine" comment below cites the P2 report section that measured
# it (its own scratchpad experiments, cpm_exp1..cpm_exp9b).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

suppressPackageStartupMessages({
  .cpm_need <- c("rms", "Hmisc", "survival", "glmnet", "dcurves", "pmsampsize", "CalibrationCurves")
  for (pkg in .cpm_need) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf(paste0("MS_MISSING_PACKAGE: package '%s' is required by cpm-pipeline. Install with ",
                          "install.packages('%s', repos='https://cloud.r-project.org')."), pkg, pkg), call. = FALSE)
    }
  }
  library(rms)
  library(survival)
})

# =============================================================================
# 1. Data I/O and complete-case discipline
# =============================================================================

cpm_read_data <- function(path) {
  if (!file.exists(path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", path), call. = FALSE)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) return(readRDS(path))
  # na.strings=c("NA","") -- see assoc-workflow/scripts/run_assoc.R's BUG
  # HISTORY comment (M8): a blank CSV field is the common real-world missing
  # encoding and read.csv()'s own default does not treat it as NA.
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
}

#' Restrict to rows complete on every variable in `vars`. Returns the
#' complete-case data.frame plus the accounting numbers every TRIPOD+AI
#' item-11 sentence needs (n_total/n_cc/n_dropped).
cpm_complete_case <- function(dat, vars) {
  vars <- unique(vars)
  miss_cols <- vars[!vars %in% names(dat)]
  if (length(miss_cols)) {
    stop(sprintf("MS_MISSING_COLUMN: column(s) not found in data: %s", paste(miss_cols, collapse = ", ")), call. = FALSE)
  }
  # Defense-in-depth against a blank-string level surviving into a character
  # column that na.strings did not catch (e.g. an .rds input) -- same rule
  # assoc-workflow's run_assoc.R enforces (MS_BLANK_STRING_LEVEL).
  blank_cols <- character(0)
  for (cn in vars) {
    if (is.character(dat[[cn]]) && any(!is.na(dat[[cn]]) & !nzchar(dat[[cn]]))) blank_cols <- c(blank_cols, cn)
  }
  if (length(blank_cols)) {
    stop(sprintf(paste0("MS_BLANK_STRING_LEVEL: column(s) %s contain an empty-string value, treated as ",
                        "missing, not a real category. Recode \"\" to NA before running."),
                paste(blank_cols, collapse = ", ")), call. = FALSE)
  }
  n_total <- nrow(dat)
  keep <- stats::complete.cases(dat[vars])
  list(data = dat[keep, , drop = FALSE], n_total = n_total, n_cc = sum(keep),
       n_dropped = n_total - sum(keep), vars = vars)
}

cpm_validate_outcome_support <- function(task, dat, event_var, time_var = NULL) {
  y <- dat[[event_var]]
  u <- sort(unique(y[!is.na(y)]))
  if (!all(u %in% c(0, 1)) || length(u) != 2L) {
    stop(sprintf(
      "MS_INVALID_OUTCOME_CODING: %s outcome '%s' must contain both binary classes 0 and 1 on complete-case analysis rows; observed values were %s.",
      task, event_var, if (length(u)) paste(u, collapse = ",") else "none"), call. = FALSE)
  }
  if (identical(task, "prognostic")) {
    tm <- suppressWarnings(as.numeric(dat[[time_var]]))
    if (any(!is.finite(tm) | tm <= 0)) {
      stop("MS_INVALID_TIME: prognostic complete-case follow-up times must be finite and > 0 before model fitting.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# =============================================================================
# 2. model_spec_hash -- one fit shared by nomogram/calibration/DCA (P2 sec
# 11.2 "three skills three models" failure mode; MUST rule 15)
# =============================================================================

cpm_spec_hash <- function(predictors, task, time_var, event_var, n_cc) {
  key <- paste(c(sort(predictors), task, time_var %||% "", event_var, n_cc), collapse = "|")
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(key, algo = "crc32"))
  }
  # Fallback with no extra dependency: not cryptographic, only needs to be a
  # stable fingerprint of the same key across a session.
  raw <- utf8ToInt(key)
  sprintf("%08x", sum(raw * seq_along(raw)) %% (2^31 - 1))
}

# =============================================================================
# 3. Formula construction and the units() land mine (P2 sec 9.3 mine B)
# =============================================================================

cpm_formula <- function(task, event_var, time_var, predictors) {
  rhs <- paste(predictors, collapse = " + ")
  if (identical(task, "prognostic")) {
    stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, event_var, rhs))
  } else {
    stats::as.formula(sprintf("%s ~ %s", event_var, rhs))
  }
}

#' MUST rule 2 (P2 sec 13.3): units() must be set on the FINAL complete-case
#' data's time column, immediately before fitting -- not on the pre-subset
#' data.frame. Verified by hand (cpm-pipeline-probe1.R): setting units()
#' before subsetting is silently lost by `dat[keep, ]`; rms::cph()/
#' rms::calibrate() then default to "Day" (rms's own hard-coded default) and
#' print "Using Cox survival estimates at 5 Days" on data that is actually in
#' years, with no error or warning.
cpm_apply_time_unit <- function(dat, time_var, time_unit) {
  if (!nzchar(time_unit %||% "")) {
    stop("MS_MISSING_PARAMETER: --time-unit is required for task=prognostic (P2 sec 9.3 mine B).", call. = FALSE)
  }
  units(dat[[time_var]]) <- time_unit
  dat
}

# =============================================================================
# 4. Sample size (Riley via pmsampsize) -- TRIPOD+AI item 10, P2 sec 3
# =============================================================================

#' cpm_sample_size(): wraps pmsampsize::pmsampsize(). `assumed_source` is
#' mandatory (P2 sec 3's closing paragraph: the assumed C-statistic/R2 is "an
#' easily-abused knob" and must be traceable in provenance/).
cpm_sample_size <- function(task, n_predictors, assumed_source,
                             assumed_cstatistic = NA, prevalence = NA, shrinkage = 0.9,
                             rate = NA, timepoint = NA, meanfup = NA, csrsquared = NA) {
  if (!nzchar(assumed_source %||% "")) {
    stop(paste("MS_MISSING_PARAMETER: --sample-size-source is required (TRIPOD+AI item 10 requires the",
              "assumed C-statistic/R-squared to be traceable to a source; P2 sec 3)."), call. = FALSE)
  }
  if (identical(task, "diagnostic")) {
    if (is.na(prevalence)) stop("MS_MISSING_PARAMETER: --sample-size-prevalence is required for task=diagnostic.", call. = FALSE)
    if (is.na(assumed_cstatistic)) stop("MS_MISSING_PARAMETER: --sample-size-cstatistic is required for task=diagnostic.", call. = FALSE)
    res <- pmsampsize::pmsampsize(type = "b", parameters = n_predictors, shrinkage = shrinkage,
                                  prevalence = prevalence, cstatistic = assumed_cstatistic)
  } else if (identical(task, "prognostic")) {
    if (any(is.na(c(rate, timepoint, meanfup)))) {
      stop(paste("MS_MISSING_PARAMETER: task=prognostic sample size requires --sample-size-rate,",
                "--sample-size-timepoint, --sample-size-meanfup (event rate/time unit, prediction",
                "horizon, mean follow-up, all in the same time unit as --time-unit)."), call. = FALSE)
    }
    if (is.na(csrsquared)) {
      stop("MS_MISSING_PARAMETER: --sample-size-csrsquared (assumed Cox-Snell R-squared) is required for task=prognostic.", call. = FALSE)
    }
    res <- pmsampsize::pmsampsize(type = "s", parameters = n_predictors, shrinkage = shrinkage,
                                  rate = rate, timepoint = timepoint, meanfup = meanfup, csrsquared = csrsquared)
  } else {
    stop(sprintf("MS_INVALID_PARAMETER: unknown task '%s'.", task), call. = FALSE)
  }
  list(result = res, assumed_source = assumed_source,
       sample_size = res$sample_size, events = res$events %||% NA_real_,
       final_shrinkage = res$final_shrinkage, results_table = res$results_table)
}

# =============================================================================
# 5. Coefficient extraction helper (used by the suppression scan and the
# model-coefficients table). For a multi-level factor, the "representative"
# coefficient is the dummy with the largest |beta| -- a documented heuristic,
# not a claim that a whole factor reduces to one number.
# =============================================================================

#' E4 (verified defect): predictor-to-coefficient matching used
#' startsWith(nm, predictor), so predictor "x1" also captured the coefficients
#' of "x10"/"x11" ("age" vs "age_group"), and the representative-|beta| rule
#' then silently returned another variable's coefficient. Coefficient names
#' are now resolved EXACTLY: for glm/coxph fits through the design matrix's
#' "assign" attribute against the terms' term.labels (this handles factor
#' dummies such as "gradeB" without any name arithmetic); when the term cannot
#' be resolved that way (rms fits, whose names look like "grade=B"), by exact
#' name or by the "<predictor>=" level separator, never by a bare prefix.
.cpm_term_coef_names <- function(fit, predictor, coef_names = names(stats::coef(fit))) {
  mm <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  tl <- tryCatch(attr(stats::terms(fit), "term.labels"), error = function(e) NULL)
  if (!is.null(mm) && !is.null(attr(mm, "assign")) && length(tl)) {
    k <- match(predictor, tl)
    if (!is.na(k)) {
      cols <- colnames(mm)[attr(mm, "assign") == k]
      return(intersect(cols, coef_names))
    }
  }
  setdiff(coef_names[coef_names == predictor | startsWith(coef_names, paste0(predictor, "="))], "Intercept")
}

.cpm_beta_for <- function(fit_coef, predictor, fit = NULL) {
  nm <- names(fit_coef)
  hit <- if (!is.null(fit)) .cpm_term_coef_names(fit, predictor, nm) else
    nm[nm == predictor | startsWith(nm, paste0(predictor, "="))]  # E4: exact / "pred=level", never a bare prefix
  hit <- setdiff(hit, "Intercept")
  if (!length(hit)) return(NA_real_)
  vals <- fit_coef[hit]
  vals[which.max(abs(vals))]
}

#' Same "representative dummy" selection as .cpm_beta_for(), but also returns
#' that dummy's own SE (from the fit's vcov) -- used by the suppression scan
#' below to gate on statistical distinguishability-from-zero, not raw beta
#' magnitude/ratio alone (CPM-03's magnitude floor).
.cpm_beta_se_for <- function(fit_coef, fit_vcov, predictor, fit = NULL) {
  nm <- names(fit_coef)
  hit <- if (!is.null(fit)) .cpm_term_coef_names(fit, predictor, nm) else
    nm[nm == predictor | startsWith(nm, paste0(predictor, "="))]  # E4: exact / "pred=level", never a bare prefix
  hit <- setdiff(hit, "Intercept")
  if (!length(hit)) return(list(beta = NA_real_, se = NA_real_))
  vals <- fit_coef[hit]
  sel <- names(vals)[which.max(abs(vals))]
  se <- tryCatch(sqrt(fit_vcov[sel, sel]), error = function(e) NA_real_)
  list(beta = unname(vals[sel]), se = unname(se))
}

# =============================================================================
# 6. Suppression-variable scan (CPM-03, P2 sec 4.4's "must automatically
# run" diagnostic; mechanises the Sun 1996 failure mode from P2 sec 4.3)
# =============================================================================

#' For every candidate predictor: marginal beta (univariable fit) vs
#' conditional beta (from the FULL candidate-set model). Flags a sign flip or
#' |conditional| > 2*|marginal| -- the machine-checkable signature of a
#' suppressed/confounded predictor that univariable P<alpha screening cannot
#' see (P2 sec 4.3's x1/x2 worked example).
#' `min_z`: magnitude/precision floor (CPM-03 acceptance finding) -- a sign
#' flip or >2x magnitude jump between two coefficients that are BOTH
#' indistinguishable from zero (e.g. marginal_beta=5.8e-05 vs
#' conditional_beta=-6.7e-06, a "sign flip" between two numerically-zero
#' estimates) is noise, not the Sun 1996 suppression pattern this scan exists
#' to catch. Flags only when at least one of |marginal_beta|/se_marginal or
#' |conditional_beta|/se_conditional reaches `min_z` (default 1, i.e. at
#' least one of the two estimates is at least 1 SE from zero) -- a
#' deliberately loose floor (not a significance test) that still screens out
#' the two-numerically-zero-coefficients case without also screening out a
#' real, if imprecisely estimated, suppression signature.
cpm_suppression_scan <- function(dat, predictors, task, time_var, event_var, min_z = 1) {
  full_f <- cpm_formula(task, event_var, time_var, predictors)
  full_fit <- if (identical(task, "prognostic")) {
    survival::coxph(full_f, data = dat)
  } else {
    stats::glm(full_f, data = dat, family = stats::binomial())
  }
  cond_coef <- stats::coef(full_fit)
  cond_vcov <- stats::vcov(full_fit)

  out <- data.frame(predictor = predictors, marginal_beta = NA_real_, conditional_beta = NA_real_,
                    sign_flip = FALSE, magnitude_ratio = NA_real_, above_precision_floor = FALSE,
                    flagged = FALSE, stringsAsFactors = FALSE)
  for (i in seq_along(predictors)) {
    p <- predictors[i]
    uni_f <- cpm_formula(task, event_var, time_var, p)
    uni_fit <- tryCatch(
      if (identical(task, "prognostic")) survival::coxph(uni_f, data = dat) else stats::glm(uni_f, data = dat, family = stats::binomial()),
      error = function(e) NULL)
    m <- if (is.null(uni_fit)) list(beta = NA_real_, se = NA_real_) else .cpm_beta_se_for(stats::coef(uni_fit), stats::vcov(uni_fit), p, fit = uni_fit)
    cnd <- .cpm_beta_se_for(cond_coef, cond_vcov, p, fit = full_fit)  # E4: exact term->coefficient mapping
    mb <- m$beta; cb <- cnd$beta
    out$marginal_beta[i] <- mb
    out$conditional_beta[i] <- cb
    if (!is.na(mb) && !is.na(cb) && mb != 0) {
      z_marginal <- if (!is.na(m$se) && m$se > 0) abs(mb) / m$se else NA_real_
      z_conditional <- if (!is.na(cnd$se) && cnd$se > 0) abs(cb) / cnd$se else NA_real_
      above_floor <- isTRUE(z_marginal >= min_z) || isTRUE(z_conditional >= min_z)
      out$above_precision_floor[i] <- above_floor
      out$sign_flip[i] <- sign(mb) != sign(cb) && abs(cb) > 1e-8
      out$magnitude_ratio[i] <- abs(cb) / abs(mb)
      out$flagged[i] <- above_floor && (out$sign_flip[i] || (!is.na(out$magnitude_ratio[i]) && out$magnitude_ratio[i] > 2))
    }
  }
  out
}

# =============================================================================
# 7. Variable selection (P2 sec 4.4's decision table)
# =============================================================================

#' univariable screen: alpha default 0.20, NOT 0.05 (P2 sec 4.3/4.4 -- the
#' realised default here is the report's headline recalibration of the
#' Chinese-language-teaching convention, not a rejection of it).
cpm_univariable_screen <- function(dat, predictors, task, time_var, event_var, alpha = 0.20) {
  rows <- lapply(predictors, function(p) {
    f <- cpm_formula(task, event_var, time_var, p)
    fit <- tryCatch(
      if (identical(task, "prognostic")) survival::coxph(f, data = dat) else stats::glm(f, data = dat, family = stats::binomial()),
      error = function(e) NULL)
    pv <- if (is.null(fit)) NA_real_ else {
      s <- summary(fit)
      cf <- if (identical(task, "prognostic")) s$coefficients else s$coefficients
      # Drop the (Intercept) row BEFORE which.max(): a glm (task=diagnostic)
      # fit's coefficient matrix has an intercept row with no counterpart in
      # a coxph fit, and which.max(abs(cf[,1])) on the UNFILTERED matrix
      # regularly picks the intercept's own |beta| as the largest, silently
      # returning the intercept's Wald P instead of the predictor's (P2/
      # acceptance finding: 5 of 6 predictors on a probe data set returned
      # exactly their fit's (Intercept) P, e.g. 0.002623 reported as x1's
      # univariable P when the TRUE value was 0.127 -- both pure-noise
      # columns were then wrongly retained at alpha=0.20). The Cox path
      # (survival::coxph) has no intercept row and was never affected.
      cf <- cf[!(rownames(cf) %in% c("(Intercept)", "Intercept")), , drop = FALSE]
      if (!nrow(cf)) NA_real_ else cf[which.max(abs(cf[, 1])), ncol(cf)]
    }
    data.frame(predictor = p, p_value = pv, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$selected <- !is.na(out$p_value) & out$p_value < alpha
  out
}

#' LASSO screen: default lambda.1se, NOT lambda.min (P2 sec 4.2/4.4 --
#' lambda.min absorbed 2.3-4.5x more pure-noise variables in the report's own
#' re-run experiment).
cpm_lasso_select <- function(dat, predictors, task, time_var, event_var, lambda_choice = "lambda.1se", seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  mm_full <- stats::model.matrix(stats::as.formula(paste("~", paste(predictors, collapse = " + "))), data = dat)
  # E4: map every design column (incl. factor dummies) to its predictor through
  # the "assign" attribute, instead of prefix-matching names (x1 vs x10).
  col_pred <- stats::setNames(c(NA_character_, predictors)[attr(mm_full, "assign") + 1L], colnames(mm_full))
  col_pred <- col_pred[names(col_pred) != "(Intercept)"]
  x <- mm_full[, -1, drop = FALSE]
  if (identical(task, "prognostic")) {
    y <- survival::Surv(dat[[time_var]], dat[[event_var]])
    cvfit <- glmnet::cv.glmnet(x, y, family = "cox", alpha = 1, cox.ties = "breslow")
  } else {
    y <- dat[[event_var]]
    cvfit <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 1)
  }
  lam <- if (identical(lambda_choice, "lambda.min")) cvfit$lambda.min else cvfit$lambda.1se
  co <- as.matrix(stats::coef(cvfit, s = lam))
  co <- co[rownames(co) != "(Intercept)", , drop = FALSE]
  nz_dummy <- rownames(co)[abs(co[, 1]) > 1e-10]
  selected <- predictors[predictors %in% unname(col_pred[nz_dummy])]  # E4: exact, assign-based
  list(selected = selected, cvfit = cvfit, lambda_used = lam, lambda_choice = lambda_choice,
       coef_table = data.frame(term = rownames(co), coef = co[, 1],
                               predictor = unname(col_pred[rownames(co)]),
                               row.names = NULL, stringsAsFactors = FALSE))
}

#' backward (AIC): fastbw() on the full-candidate fit, rule="aic" (Heinze
#' 2018's "prefer BE over FS", P2 sec 4.4). Returns the set fastbw() kept;
#' the same rule is re-applied INSIDE every bootstrap resample by
#' rms::validate(bw=TRUE, rule="aic") in cpm_bootstrap_validate() below, so
#' this initial call is only for reporting/nomogram purposes, not the
#' optimism estimate itself.
cpm_backward_select <- function(full_fit) {
  fb <- rms::fastbw(full_fit, rule = "aic")
  list(selected = fb$names.kept, fastbw = fb)
}

#' select_predictors(): dispatch across the four methods; always ALSO runs
#' the suppression scan and, per CPM-03, refuses (unless force=TRUE) to hand
#' back a univariable-screened set when a suppression signature was found --
#' P2 sec 4.3's failure mode is exactly "univariable screening cannot see
#' this", so the gate has to sit here, upstream of the screen being trusted.
cpm_select_predictors <- function(dat, predictors, method, task, time_var, event_var,
                                   alpha = 0.20, lasso_lambda = "lambda.1se", seed = NULL, force = FALSE) {
  supp <- cpm_suppression_scan(dat, predictors, task, time_var, event_var)
  supp_hit <- supp$predictor[supp$flagged]

  detail <- NULL
  if (identical(method, "prespecified")) {
    selected <- predictors
  } else if (identical(method, "univariable")) {
    if (length(supp_hit) && !isTRUE(force)) {
      stop(sprintf(paste0("MS_SUPPRESSION_DETECTED: variable(s) %s show a marginal-vs-conditional ",
                          "coefficient sign flip or a >2x magnitude jump (CPM-03; P2 sec 4.3). ",
                          "Univariable screening is documented to miss exactly this pattern (a ",
                          "suppressed/confounded predictor). Use --selection prespecified, lasso, or ",
                          "backward instead, or pass --force-selection to proceed anyway (recorded in provenance/)."),
                  paste(supp_hit, collapse = ", ")), call. = FALSE)
    }
    detail <- cpm_univariable_screen(dat, predictors, task, time_var, event_var, alpha = alpha)
    selected <- detail$predictor[detail$selected]
  } else if (identical(method, "lasso")) {
    ls <- cpm_lasso_select(dat, predictors, task, time_var, event_var, lambda_choice = lasso_lambda, seed = seed)
    selected <- ls$selected
    detail <- ls$coef_table
  } else if (identical(method, "backward")) {
    full_f <- cpm_formula(task, event_var, time_var, predictors)
    full_fit <- if (identical(task, "prognostic")) {
      rms::cph(full_f, data = dat, x = TRUE, y = TRUE)
    } else {
      rms::lrm(full_f, data = dat, x = TRUE, y = TRUE)
    }
    bw <- cpm_backward_select(full_fit)
    selected <- bw$selected
  } else {
    stop(sprintf("MS_INVALID_PARAMETER: unknown --selection '%s' (prespecified|univariable|lasso|backward).", method), call. = FALSE)
  }
  if (!length(selected)) {
    stop("MS_EMPTY_SELECTION: variable selection retained zero predictors -- widen --alpha-select or use --selection prespecified.", call. = FALSE)
  }
  list(selected = selected, method = method, suppression = supp, suppression_hits = supp_hit, detail = detail)
}

# =============================================================================
# 8. Final model fit
# =============================================================================

#' cpm_fit(): the ONE fit shared by discrimination/calibration/DCA/nomogram
# (MUST rule 15). Sets units() first (mine B), then rms::lrm/rms::cph with
# x=TRUE,y=TRUE (validate() needs these) and, for cph, surv=TRUE plus
# time.inc=primary_horizon (calibrate()/nomogram() need these).
cpm_fit <- function(dat, task, time_var, event_var, predictors, time_unit = NULL, primary_horizon = NULL) {
  f <- cpm_formula(task, event_var, time_var, predictors)
  if (identical(task, "prognostic")) {
    dat <- cpm_apply_time_unit(dat, time_var, time_unit)
    fit <- rms::cph(f, data = dat, x = TRUE, y = TRUE, surv = TRUE, time.inc = primary_horizon)
  } else {
    fit <- rms::lrm(f, data = dat, x = TRUE, y = TRUE)
  }
  fit
}

#' Assign a datadist to the R global environment and point rms's option at
#' it by name -- the standard workaround for rms functions (nomogram(),
#' Survival(), summary.rms()) being called from inside another function
#' rather than at the top level, where `dd <- datadist(x); options(datadist=
#' "dd")` would already put `dd` in globalenv() automatically. Only needed
#' immediately before nomogram()/Survival() -- ordinary fitting, predict(),
#' validate() and calibrate() do not consult datadist.
cpm_set_datadist <- function(dat, name = ".cpm_dd") {
  assign(name, rms::datadist(dat), envir = .GlobalEnv)
  options(datadist = name)
  invisible(name)
}

# =============================================================================
# 9. Discrimination -- Harrell's C (primary) and Uno's C (Cox only, MUST 14:
# label which one is reported, P2 sec 9.1's 0.015 gap on the same model)
# =============================================================================

#' cpm_lp(): linear predictor for `dat` from an already-fit model (works for
#' rms::lrm/rms::cph and for a bootstrap-refit copy of either).
cpm_lp <- function(fit, newdata = NULL) {
  if (is.null(newdata)) stats::predict(fit, type = "lp") else stats::predict(fit, newdata = newdata, type = "lp")
}

#' Harrell's C via Hmisc::rcorr.cens. Sign convention verified by hand
#' (cpm-pipeline-probe1.R): rcorr.cens() wants a score where HIGHER = LONGER
#' survival / LOWER risk. A Cox linear predictor is the opposite (higher lp =
#' higher hazard), so it must be negated; a binary risk probability already
#' points the right way (higher p = more likely the event) and must NOT be
#' negated. Passing the wrong sign silently returns 1-C with no error.
cpm_harrell_c <- function(task, score, y_time = NULL, y_event = NULL, y_binary = NULL) {
  if (identical(task, "prognostic")) {
    rc <- Hmisc::rcorr.cens(-score, survival::Surv(y_time, y_event))
  } else {
    rc <- Hmisc::rcorr.cens(score, y_binary)
  }
  list(C = unname(rc["C Index"]), se = unname(rc["S.D."]) / 2, n = unname(rc["n"]))
}

#' Uno's C (IPCW), Cox only. survival::concordance()'s `reverse=TRUE` matches
#' rcorr.cens's sign convention for a hazard-scale lp (P2 sec 9.1).
cpm_uno_c <- function(lp, y_time, y_event) {
  cc <- tryCatch(
    survival::concordance(survival::Surv(y_time, y_event) ~ lp, reverse = TRUE, timewt = "n/G2"),
    error = function(e) NULL)
  if (is.null(cc)) return(list(C = NA_real_, se = NA_real_))
  list(C = unname(cc$concordance), se = unname(sqrt(cc$var)))
}

# =============================================================================
# 10. Calibration -- CITL (offset glm, MUST rule 6), slope, moderate curve
# =============================================================================

#' Calibration-in-the-large, computed the way P2 sec 5.3 requires (never read
#' off rms::val.prob()'s "Intercept", which is a DIFFERENT quantity -- the
#' slope-free logistic-calibration-line intercept, not CITL; the two differed
#' by 83% on that report's own validation set even though neither engine
#' warns). For task=prognostic there is no single "intercept" in a Cox
#' partial-likelihood model, so the survival-analogue reported is the
#' observed/expected event-count ratio at the primary horizon (O/E = 1 means
#' perfectly calibrated on average); this distinction is stated in the
#' Methods draft, not silently substituted.
cpm_citl <- function(task, lp, y_binary = NULL, y_time = NULL, y_event = NULL, horizon = NULL, surv_fn = NULL) {
  if (identical(task, "diagnostic")) {
    m <- stats::glm(y_binary ~ offset(lp), family = stats::binomial())
    list(kind = "citl_logit_intercept", value = unname(stats::coef(m)[1]), se = unname(summary(m)$coefficients[1, 2]))
  } else {
    observed <- 1 - summary(survival::survfit(survival::Surv(y_time, y_event) ~ 1), times = horizon)$surv
    observed <- observed[1] %||% NA_real_
    expected <- mean(1 - surv_fn(horizon, lp), na.rm = TRUE)
    list(kind = "oe_ratio", value = observed / expected, observed = observed, expected = expected)
  }
}

#' Calibration slope: regress the OUTCOME on the model's own lp on a
#' (possibly different) dataset. A model evaluated on the SAME data it was
#' fit on always gives slope == 1 exactly (that is what MLE means) -- the
#' whole reason a slope is informative is when `dat` differs from the
#' training data (a bootstrap test sample, or a genuine external cohort).
#' Returns list(slope, se) -- the SE (from the SAME refit) lets a caller
#' build a real CI (cpm_z_ci()) instead of reporting the slope bare (P2/
#' acceptance finding: tables/performance.csv's external calibration-slope
#' row had ci_low/ci_high = NA even though the coxph/glm refit that produces
#' the slope always has a standard error available for free).
cpm_cal_slope <- function(task, lp, dat, y_binary_col = NULL, time_var = NULL, event_var = NULL) {
  if (identical(task, "diagnostic")) {
    m <- stats::glm(dat[[y_binary_col]] ~ lp, family = stats::binomial())
    cf <- summary(m)$coefficients
    list(slope = unname(cf[2, 1]), se = unname(cf[2, 2]))
  } else {
    m <- survival::coxph(survival::Surv(dat[[time_var]], dat[[event_var]]) ~ lp)
    cf <- summary(m)$coefficients
    list(slope = unname(cf[1, 1]), se = unname(cf[1, "se(coef)"]))
  }
}

#' Moderate calibration curve data (loess-smoothed observed vs predicted),
#' the "weak calibration is not enough" tier of Van Calster's hierarchy (P2
#' sec 5.1). CPM-07 (P2 sec 5.4): caller should skip this and report only
#' intercept+slope when events or non-events < 200 in the evaluated set.
#' WP-F3.6: the loess band half-width is qnorm(1 - alpha / 2) * se.fit (it was
#' a literal 1.96 whatever --alpha said), consistent with cpm_z_ci() and the
#' KM-based curve's own alpha handling.
cpm_moderate_calibration <- function(p, y, alpha = 0.05) {
  ok <- is.finite(p) & !is.na(y)
  p <- p[ok]; y <- y[ok]
  lo <- stats::loess(y ~ p, degree = 1)
  grid <- seq(max(0, min(p)), min(1, max(p)), length.out = 100)
  pr <- stats::predict(lo, newdata = data.frame(p = grid), se = TRUE)
  z <- stats::qnorm(1 - alpha / 2)
  data.frame(predicted = grid, observed = pr$fit, se = pr$se.fit,
            lower = pmax(0, pr$fit - z * pr$se.fit), upper = pmin(1, pr$fit + z * pr$se.fit))
}

#' cpm_moderate_calibration_km(): the prognostic-task moderate calibration
#' curve, via rms::calibrate(cmethod="KM") (build spec sec 5.4/9.1's mandated
#' engine), NOT a loess smooth of a naive "event observed by horizon"
#' indicator that silently codes everyone censored before the horizon as
#' event-free. The naive indicator systematically understated observed risk
#' (a 28.8% gap on this module's own acceptance data, at odds with the very
#' O/E ratio the same run's Results paragraph reported) -- rms::calibrate()
#' groups subjects by predicted risk and estimates OBSERVED risk within each
#' group from a group-specific Kaplan-Meier curve, so censored subjects
#' contribute their at-risk time instead of being scored as non-events.
#' Returns the SAME shape as cpm_moderate_calibration() (predicted/observed/
#' lower/upper, all on the RISK scale) so the ggplot code in run_cpm.R does
#' not need a task-specific branch. Reports the APPARENT (not bootstrap-
#' corrected) KM curve, matching this module's existing "apparent curve,
#' separately bootstrap-corrected slope" design (rms::calibrate()'s `B`
#' resamples are only used here to obtain the Lower/Upper band, not to swap
#' in `KM.corrected` for the plotted line).
cpm_moderate_calibration_km <- function(fit, time_var, event_var, horizon, m = 150, B = 100, alpha = 0.05) {
  cal <- tryCatch(
    rms::calibrate(fit, cmethod = "KM", u = horizon, m = m, B = B, conf.int = 1 - alpha, pr = FALSE),
    error = function(e) NULL)
  if (is.null(cal)) return(NULL)
  cal <- unclass(cal)
  # Confidence band on the OBSERVED KM probability itself, built from KM's
  # own std.err column -- NOT from rms::calibrate()'s Lower/Upper columns
  # (P2/acceptance finding). Those two columns are confidence limits on the
  # bootstrap-corrected CALIBRATION ERROR (mean.corrected, centred near 0 by
  # construction), a completely different quantity from a band around the
  # plotted KM point: on the module's own acceptance run, row 1 had KM=0.2065
  # but Lower=-0.0239/Upper=0.1081 (bracketing 0, not 0.2065), and after the
  # 1-x risk flip the resulting "band" sat entirely above the curve and ran
  # past probability 1.0 in 17 of 19 rows. Build a normal-approximation band
  # on log S (KM*exp(+/-z*std.err); see E5 below), clip to [0,1]
  # on the survival scale, THEN flip to the risk scale -- mirroring exactly
  # what is done to the point estimate two lines below.
  z <- stats::qnorm(1 - alpha / 2)
  surv_km <- cal[, "KM"]
  surv_se <- cal[, "std.err"]
  # E5 (verified defect): rms::calibrate(cmethod="KM")'s std.err is the SE of
  # log S (rms groupkm builds km*exp(+/-z*se)), NOT of S, so KM +/- z*se was on
  # the wrong scale (group KM 0.221, std.err 0.1649 gave +/-0.32 instead of
  # ~+/-0.07). Log-scale band: lower = KM*exp(-z*se), upper = min(1, KM*exp(z*se)).
  surv_lower <- pmax(0, surv_km * exp(-z * surv_se))
  surv_upper <- pmin(1, surv_km * exp(z * surv_se))
  # Risk scale (1 - survival), consistent with p_for_curve/DCA elsewhere in
  # this module; flipping a monotone decreasing transform reverses which
  # column is the lower vs upper bound.
  data.frame(predicted = 1 - cal[, "mean.predicted"], observed = 1 - surv_km,
            lower = 1 - surv_upper, upper = 1 - surv_lower,
            n = cal[, "n"], stringsAsFactors = FALSE)
}

#' cpm_hl_km(): a Hosmer-Lemeshow-style goodness-of-fit statistic computed on
#' the SAME censoring-aware (KM-grouped) predicted/observed pairs the
#' prognostic calibration curve uses, instead of hoslem.test() on the naive
#' "event by horizon" 0/1 indicator (which has the identical censoring-blind
#' problem as the curve it used to share code with). Classic HL formula
#' applied to already-grouped data: chisq = sum(n_g*(obs_g-exp_g)^2 /
#' (exp_g*(1-exp_g))), df = g-2 (Hosmer & Lemeshow 2000 ch.5's own g-group
#' statistic, here with the groups rms::calibrate() already built rather than
#' deciles of a linear predictor).
cpm_hl_km <- function(km_curve) {
  if (is.null(km_curve) || !nrow(km_curve)) return(NULL)
  g <- nrow(km_curve)
  if (g <= 2) return(NULL)
  n_g <- km_curve$n; exp_g <- km_curve$predicted; obs_g <- km_curve$observed
  ok <- is.finite(n_g) & is.finite(exp_g) & is.finite(obs_g) & exp_g > 0 & exp_g < 1
  n_g <- n_g[ok]; exp_g <- exp_g[ok]; obs_g <- obs_g[ok]
  if (length(n_g) <= 2) return(NULL)
  chisq <- sum(n_g * (obs_g - exp_g)^2 / (exp_g * (1 - exp_g)))
  df <- length(n_g) - 2
  list(statistic = chisq, df = df, p.value = stats::pchisq(chisq, df, lower.tail = FALSE), g = length(n_g))
}

#' CalibrationCurves::val.prob.ci.2 -- used ONLY for its numeric stats table
#' (Brier, Emax, Eavg, C-index cross-check), never for its own Intercept as
#' CITL (see cpm_citl() above) and never for its own plot (this module builds
#' its own themed ggplot so every figure in the suite looks consistent).
cpm_calibration_stats <- function(p, y) {
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  vc <- tryCatch(CalibrationCurves::val.prob.ci.2(p, y, pl = FALSE),
                 error = function(e) NULL)
  if (is.null(vc)) return(NULL)
  list(stats = vc$stats, slope_apparent = unname(vc$Calibration$Slope["Point estimate"]),
       intercept_apparent = unname(vc$Calibration$Intercept["Point estimate"]))
}

#' E9 (verified defect): the prognostic Brier score was taken from
#' CalibrationCurves::val.prob.ci.2() on a horizon-specific 0/1 "event by
#' horizon" indicator in which every subject censored before the horizon was
#' coded as a non-event (it is NOT excluded; only the O/E and 200/200 counts
#' exclude them). That ignores censoring. cpm_ipcw_brier() returns the
#' inverse-probability-of-censoring-weighted Brier score at `horizon` (Graf
#' 1999) through riskRegression::Score() (marginal Kaplan-Meier censoring
#' model) from the supplied horizon-specific RISK (1 - S(horizon)). Returns
#' NULL when riskRegression is not installed or the computation fails; the
#' caller then WITHHOLDS the Brier row instead of reporting the naive value.
cpm_ipcw_brier <- function(risk, time, event, horizon) {
  if (!requireNamespace("riskRegression", quietly = TRUE)) return(NULL)
  d <- data.frame(.t = as.numeric(time), .e = as.integer(event))
  ok <- is.finite(d$.t) & is.finite(d$.e) & is.finite(risk)
  d <- d[ok, , drop = FALSE]; r <- as.numeric(risk)[ok]
  if (nrow(d) < 10) return(NULL)
  # Score() recognises the response by the bare name Surv(), not survival::Surv().
  f_ipcw <- stats::as.formula("Surv(.t, .e) ~ 1")
  environment(f_ipcw) <- list2env(list(Surv = survival::Surv), parent = baseenv())
  val <- tryCatch({
    sc <- riskRegression::Score(list(model = matrix(r, ncol = 1)), formula = f_ipcw,
                                data = d, times = horizon, metrics = "brier", null.model = FALSE,
                                conf.int = FALSE, progress.bar = NULL)
    as.numeric(sc$Brier$score$Brier[1])
  }, error = function(e) NA_real_)
  if (!is.finite(val)) return(NULL)
  list(value = val, engine = "riskRegression::Score (IPCW, marginal Kaplan-Meier censoring model; Graf 1999)")
}

# =============================================================================
# 11. Bootstrap internal validation (P2 sec 6 -- B >= 200, default 1000,
# NEVER rms::validate()'s default B=40; selection re-run inside the loop
# when selection != prespecified, MUST rules 3-5)
# =============================================================================

#' Prespecified or backward-AIC selection: rms::validate() already implements
#' exactly the right bootstrap-optimism procedure (and, with bw=TRUE, re-runs
#' fastbw() inside every resample) -- reuse it rather than reinventing it.
.cpm_validate_rms <- function(fit, B, bw = FALSE, alpha = 0.05) {
  v <- rms::validate(fit, method = "boot", B = B, bw = bw, rule = "aic", conf.int = 1 - alpha)
  # rownames differ slightly between validate.lrm (has a "Dxy" row keyed by
  # index.orig et al.) and validate.cph -- both expose the same row set used
  # here (Dxy, Slope), verified by hand for both fit classes.
  dxy_row <- v["Dxy", ]
  slope_row <- v["Slope", ]
  has_ci <- all(c("Lower", "Upper") %in% names(dxy_row))
  # rms::validate(conf.int=)'s own Lower/Upper apply to EVERY row, including
  # Slope -- previously read off Dxy only and discarded for Slope, leaving
  # the boot_corrected calibration_slope row in tables/performance.csv with
  # ci_low/ci_high = NA (P2/acceptance finding: build spec sec 12 Table 3
  # requires a CI on every performance metric).
  has_slope_ci <- all(c("Lower", "Upper") %in% names(slope_row))
  list(apparent_C = unname(dxy_row["index.orig"]) / 2 + 0.5,
       optimism_C = unname(dxy_row["optimism"]) / 2,
       corrected_C = unname(dxy_row["index.corrected"]) / 2 + 0.5,
       ci_low = if (has_ci) unname(dxy_row["Lower"]) / 2 + 0.5 else NA_real_,
       ci_high = if (has_ci) unname(dxy_row["Upper"]) / 2 + 0.5 else NA_real_,
       apparent_slope = unname(slope_row["index.orig"]),
       optimism_slope = unname(slope_row["optimism"]),
       corrected_slope = unname(slope_row["index.corrected"]),
       slope_ci_low = if (has_slope_ci) unname(slope_row["Lower"]) else NA_real_,
       slope_ci_high = if (has_slope_ci) unname(slope_row["Upper"]) else NA_real_,
       raw = v, engine = if (bw) "rms::validate(bw=TRUE, rule=aic)" else "rms::validate(bw=FALSE)")
}

#' Hand-rolled Harrell optimism bootstrap for selection methods rms::validate
#' cannot run inside its own loop (univariable P<alpha screening, LASSO).
#' Algorithm (Harrell 2015 ch.5, the same one rms::validate() implements):
#'   apparent  = selection+fit on the full data, evaluated on the full data
#'   for b in 1..B: resample with replacement; re-run selection+fit on the
#'     resample; evaluate that model BOTH on the resample it was built from
#'     (its own "apparent") and on the ORIGINAL data (its "test"); optimism_b
#'     = boot-apparent - boot-test
#'   corrected = apparent - mean(optimism_b)
.cpm_validate_custom <- function(dat, task, time_var, event_var, predictors, method,
                                  alpha, lasso_lambda, B, seed, force_selection, ci_alpha = 0.05) {
  set.seed(seed)
  n <- nrow(dat)

  .fit_and_eval <- function(train, test) {
    sel <- cpm_select_predictors(train, predictors, method, task, time_var, event_var,
                                  alpha = alpha, lasso_lambda = lasso_lambda, force = force_selection)
    fit <- if (identical(task, "prognostic")) {
      rms::cph(cpm_formula(task, event_var, time_var, sel$selected), data = train, x = TRUE, y = TRUE)
    } else {
      rms::lrm(cpm_formula(task, event_var, time_var, sel$selected), data = train, x = TRUE, y = TRUE)
    }
    lp_train <- cpm_lp(fit)
    lp_test <- tryCatch(cpm_lp(fit, newdata = test), error = function(e) rep(NA_real_, nrow(test)))
    if (identical(task, "prognostic")) {
      c_train <- cpm_harrell_c(task, lp_train, y_time = train[[time_var]], y_event = train[[event_var]])$C
      c_test <- if (all(is.na(lp_test))) NA_real_ else cpm_harrell_c(task, lp_test, y_time = test[[time_var]], y_event = test[[event_var]])$C
      slope_test <- if (all(is.na(lp_test))) NA_real_ else tryCatch(
        unname(stats::coef(survival::coxph(survival::Surv(test[[time_var]], test[[event_var]]) ~ lp_test))[1]),
        error = function(e) NA_real_)
    } else {
      c_train <- cpm_harrell_c(task, lp_train, y_binary = train[[event_var]])$C
      c_test <- if (all(is.na(lp_test))) NA_real_ else cpm_harrell_c(task, lp_test, y_binary = test[[event_var]])$C
      slope_test <- if (all(is.na(lp_test))) NA_real_ else tryCatch(
        unname(stats::coef(stats::glm(test[[event_var]] ~ lp_test, family = stats::binomial()))[2]),
        error = function(e) NA_real_)
    }
    list(c_apparent = c_train, c_test = c_test, slope_apparent = 1.0, slope_test = slope_test,
        n_selected = length(sel$selected), selected = sel$selected)
  }

  app <- .fit_and_eval(dat, dat)
  apparent_C <- app$c_apparent
  apparent_slope <- 1.0

  opt_c <- numeric(0); opt_slope <- numeric(0); n_sel <- integer(0); n_fail <- 0L
  # Per-predictor bootstrap inclusion count (Table 5's "bootstrap inclusion
  # frequency" column, build spec sec 12 -- previously computed nowhere):
  # tallied over the SAME successful resamples opt_c/opt_slope use, from the
  # selection step .fit_and_eval() already re-runs inside the loop.
  incl_count <- stats::setNames(integer(length(predictors)), predictors)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    boot <- dat[idx, , drop = FALSE]
    res <- tryCatch(.fit_and_eval(boot, dat), error = function(e) NULL)
    if (is.null(res) || is.na(res$c_test) || is.na(res$slope_test)) { n_fail <- n_fail + 1L; next }
    opt_c <- c(opt_c, res$c_apparent - res$c_test)
    opt_slope <- c(opt_slope, res$slope_apparent - res$slope_test)
    n_sel <- c(n_sel, res$n_selected)
    incl_count[res$selected] <- incl_count[res$selected] + 1L
  }
  if (!length(opt_c)) stop("MS_BOOTSTRAP_FAILED: every bootstrap resample failed to fit/evaluate; check predictor variance and B.", call. = FALSE)
  # Percentile CI for the corrected estimate: each replicate's own
  # apparent-minus-that-replicate's-optimism gives one draw from the
  # corrected-C distribution; a plain bootstrap-percentile interval over
  # those draws (not Harrell's own analytic CI, which this hand-rolled
  # engine does not reproduce) -- adequate for reporting, disclosed as such
  # in tables/performance.md's footnote. The SAME construction gives a
  # percentile CI for the corrected calibration slope (P2/acceptance
  # finding: this row had no CI at all before).
  corrected_c_reps <- apparent_C - opt_c
  ci <- stats::quantile(corrected_c_reps, c(ci_alpha / 2, 1 - ci_alpha / 2), na.rm = TRUE, names = FALSE)
  corrected_slope_reps <- apparent_slope - opt_slope
  slope_ci <- stats::quantile(corrected_slope_reps, c(ci_alpha / 2, 1 - ci_alpha / 2), na.rm = TRUE, names = FALSE)
  inclusion_freq <- 100 * incl_count / length(opt_c)
  list(apparent_C = apparent_C, optimism_C = mean(opt_c), corrected_C = apparent_C - mean(opt_c),
       ci_low = ci[1], ci_high = ci[2],
       apparent_slope = apparent_slope, optimism_slope = mean(opt_slope),
       corrected_slope = apparent_slope - mean(opt_slope),
       slope_ci_low = slope_ci[1], slope_ci_high = slope_ci[2],
       inclusion_freq = inclusion_freq,
       B_used = length(opt_c), B_failed = n_fail, mean_n_selected = mean(n_sel),
       engine = sprintf("custom Harrell bootstrap (selection-in-loop: %s; percentile CI)", method))
}

#' cpm_bootstrap_validate(): dispatches to the rms-native engine for
#' prespecified/backward, the custom engine for univariable/lasso. B has a
#' hard floor of 200 (CPM-05); the caller (run_cpm.R) is expected to have
#' already enforced --boot-B >= 200 via the QC layer, this function itself
#' still refuses below the floor so it can never be called any other way.
cpm_bootstrap_validate <- function(fit, dat, task, time_var, event_var, predictors, method,
                                    alpha = 0.20, lasso_lambda = "lambda.1se", B = 1000, seed = 20250813,
                                    force_selection = FALSE, ci_alpha = 0.05) {
  if (B < 200) stop("MS_INVALID_PARAMETER: --boot-B must be >= 200 (P2 sec 6.3's hard floor; the 3rd decimal of C is Monte Carlo noise below that).", call. = FALSE)
  if (method %in% c("prespecified", "backward")) {
    .cpm_validate_rms(fit, B = B, bw = identical(method, "backward"), alpha = ci_alpha)
  } else {
    .cpm_validate_custom(dat, task, time_var, event_var, predictors, method, alpha, lasso_lambda, B, seed, force_selection, ci_alpha = ci_alpha)
  }
}

#' cpm_z_ci(): normal-approximation CI for a point estimate + SE at the
#' requested significance level (--alpha; default 0.05 -> the familiar
#' +/-1.96*SE, but now an actual function of --alpha instead of a literal
#' 1.96 baked into every call site). Used for Harrell's/Uno's C (both come
#' with an SE already) and any other estimate+SE pair in this file.
cpm_z_ci <- function(estimate, se, alpha = 0.05) {
  z <- stats::qnorm(1 - alpha / 2)
  c(low = unname(estimate - z * se), high = unname(estimate + z * se))
}

# =============================================================================
# 12. DCA (P2 sec 7)
# =============================================================================

#' cpm_dca(): thresholds MUST be supplied by the caller (CPM-08 -- P2 sec 7.3
#' rule 1, "This reverses the relationship between threshold probability and
#' evaluation of a model."), never inferred by scanning the curve for a
#' maximum. The full curve (0.01-0.99) is still computed and returned for the
#' figure; `highlight_range` is the pre-specified clinically-relevant window
#' that Results text is allowed to discuss. Returns model/Treat-All/Treat-None
#' rows; the caller strips Treat-None from any TABLE (CPM-09/P2 sec 7.1's
#' "nper=100 gives huge negative numbers" note) but keeps it for the figure.
cpm_dca <- function(task, dat, risk_col, time_var = NULL, event_var = NULL, horizon = NULL,
                    thresholds = seq(0.01, 0.99, by = 0.01), harm = NULL, prevalence = NULL) {
  # dcurves::dca()'s own default is prevalence=NULL ("use the observed
  # pos_rate"); a bare NA_real_ (what a CLI numeric option defaults to when
  # --dca-prevalence is not given) is NOT the same thing and silently makes
  # every net_benefit column all-NA with no warning from dcurves itself --
  # caught by hand while smoke-testing this module (Scenario B produced an
  # entirely-NA DCA table/figure). Sanitize both optional numeric args here,
  # once, rather than at every call site.
  if (!is.null(prevalence) && length(prevalence) == 1 && is.na(prevalence)) prevalence <- NULL
  if (!is.null(harm) && length(harm) == 1 && is.na(harm)) harm <- NULL
  y_col <- if (identical(task, "prognostic")) event_var else event_var
  vals <- dat[[event_var]]
  u <- sort(unique(stats::na.omit(vals)))
  if (identical(task, "diagnostic") && !all(u %in% c(0, 1))) {
    stop(sprintf("MS_INVALID_OUTCOME_CODING: --outcome must be coded 0/1 with 1=event for DCA (CPM-09); observed values were %s.",
                paste(u, collapse = ",")), call. = FALSE)
  }
  message(sprintf("MS_NOTE (CPM-09 explicit assertion): DCA event coding asserted as 1=event, 0=non-event for outcome column '%s'.", event_var))
  if (identical(task, "prognostic")) {
    f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, event_var, risk_col))
    out <- dcurves::dca(f, data = dat, time = horizon, thresholds = thresholds, harm = harm, prevalence = prevalence)
  } else {
    f <- stats::as.formula(sprintf("%s ~ %s", event_var, risk_col))
    out <- dcurves::dca(f, data = dat, thresholds = thresholds, harm = harm, prevalence = prevalence)
  }
  out$dca
}

#' cpm_dca_ylim(): the DCA figure's y-axis range. CLIPS rather than expands:
#' Treat-All's net benefit diverges to large negative values as the
#' threshold approaches 1 (NB_all = prevalence - (1-prevalence)*threshold/
#' (1-threshold)), and the figure previously used
#' min(-0.05, min(net_benefit)) -- which always picks the MORE negative of
#' the two, i.e. always expands to whatever the Treat-All tail reaches, so
#' the Model curve rendered as a flat line at zero on every run (this
#' module's own acceptance finding, reproduced on both a pathological and a
#' well-behaved run). The lower bound is a fixed -0.05 (below that is not
#' clinically informative -- both curves are already worse than treating
#' nobody); the upper bound is the largest net benefit actually reached by
#' the Model or Treat-All rows (never Treat-None, which is 0 by
#' construction), with a 10% margin, floored at 0.05 so a near-flat set of
#' curves still gets a sane range.
cpm_dca_ylim <- function(dca_plot_df) {
  y_hi <- suppressWarnings(max(dca_plot_df$net_benefit[dca_plot_df$row_kind %in% c("Model", "Treat All")], na.rm = TRUE))
  if (!is.finite(y_hi)) y_hi <- 0.05
  y_hi <- max(y_hi, 0.05) * 1.1
  c(-0.05, y_hi)
}

# =============================================================================
# 13. Nomogram (P2 sec 8 -- nint=50 default, never rms's own nint=10;
# fidelity check on the FULL analytic sample, monotonicity audit)
# =============================================================================

#' .cpm_fun_at_grid(): a small (<=9-point) "nice" grid of outcome-axis tick
#' values within the range actually achieved by the model's own predictions,
#' passed as rms::nomogram()'s `fun.at`. Fixes the outcome-probability axis
#' becoming an illegible smear of overprinted digits at nint=50 (P2/CPM-02
#' acceptance finding): rms::nomogram()'s own default `fun.at` (evaluated at
#' `nint`-many lp.at points when not given explicitly) inherits the SAME
#' density as the continuous-predictor axes, but the function axis and the
#' predictor axes are independently controllable -- `fun.at` sets a small
#' explicit label grid for the outcome axis WITHOUT touching `nint` (which
#' still governs the fine interpolation grid cpm_nomogram_fidelity() reads).
.cpm_fun_at_grid <- function(vals, n = 8) {
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(NULL)
  rng <- range(vals)
  if (!is.finite(diff(rng)) || diff(rng) < 1e-6) return(NULL)
  brks <- pretty(rng, n = n)
  brks <- brks[brks > 0 & brks < 1]
  if (length(brks) < 3) return(NULL)
  # Bracket the model's own predicted range explicitly: pretty()'s "nice"
  # breaks routinely fall short of the true min/max (P2/acceptance finding:
  # predicted range [0.2194, 0.9742] printed as labels 0.2..0.9, leaving
  # 78.2% of analytic-sample subjects OUTSIDE the printed axis range) --
  # rms::nomogram()'s own approx(rule=2) then silently CLAMPS any subject
  # outside that range to the nearest labelled endpoint instead of erroring.
  # Round outward to 2 decimals (not exactly to rng's own value) so a bound
  # sitting on 0/1 does not get filtered back out by the 0<x<1 test above.
  lo <- max(0.001, floor(rng[1] * 100) / 100)
  hi <- min(0.999, ceiling(rng[2] * 100) / 100)
  if (lo < min(brks)) brks <- c(lo, brks)
  if (hi > max(brks)) brks <- c(brks, hi)
  sort(unique(brks))
}

#' .cpm_predictor_grid(): a small "nice" (pretty()) tick-value grid for a
#' single CONTINUOUS predictor axis, meant to be passed to rms::nomogram()'s
#' own `<var> = <values>` mechanism (see ?nomogram) -- the identical fix
#' .cpm_fun_at_grid() already applies to the outcome axis, now applied to
#' the predictor axes too (P2/acceptance finding, build spec sec 2.1: at the
#' spec-mandated nint=50, a continuous predictor axis with no explicit label
#' grid renders as a solid, unlabelled tick smear -- e.g. "Age at diagnosis,
#' years" printed as four crammed labels over a ~17-point span, and a
#' single-square axis for another variable). This is a PRINT-only decision:
#' it must never be applied to the nomogram object cpm_nomogram_fidelity()
#' reads (that object needs the fine, nint-dependent default grid to measure
#' real discretization error) -- see cpm_nomogram()'s own `label_predictor_axes`
#' argument and run_cpm.R's separate nom_obj/nom_plot_obj construction.
.cpm_predictor_grid <- function(vals, n = 6) {
  if (!is.numeric(vals)) return(NULL)
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(NULL)
  rng <- range(vals)
  if (!is.finite(diff(rng)) || diff(rng) < 1e-9) return(NULL)
  ## Binary / few-valued numeric predictors (0/1 indicators coded as numbers):
  ## label the observed values only, never a 0.2/0.4/0.6/0.8 continuum
  ## (2026-08-22 figure audit: "Menopausal status" drawn as a 0.2..0.8 axis).
  u <- sort(unique(vals))
  if (length(u) <= 3) return(u)
  brks <- pretty(rng, n = n)
  pad <- diff(rng) * 0.02
  brks <- brks[brks >= rng[1] - pad & brks <= rng[2] + pad]
  if (length(brks) < 3) return(NULL)
  brks
}

#' cpm_nomogram(): builds the nomogram at nint=50 (CPM-10 threshold is keyed
#' to this; rms's own default of 10 gave a 3.5-percentage-point max read-off
#' error on a spline model in P2 sec 8.2's own re-run). For task=prognostic,
#' one funlabel axis per horizon; for diagnostic, a single probability axis.
#' `fun.at` is always set explicitly (see .cpm_fun_at_grid()) so the outcome
#' axis stays a small, legible grid regardless of `nint`.
#'
#' `vnames`: "names" (default) keys the returned list by the RAW predictor
#' name, which is what cpm_nomogram_fidelity() and every other internal
#' caller in this file indexes by -- do not change the default without also
#' updating those call sites. Pass vnames="labels" only when building a
#' second, display-only copy for plot() (see run_cpm.R's nomogram step);
#' rms::nomogram() picks up a predictor's label from Hmisc::label() set on
#' the FITTING data (cpm_apply_var_labels(), called before cpm_fit()), not
#' from `dat` here, so vnames="labels" is a no-op unless labels were applied
#' before the shared fit was built.
#'
#' `label_predictor_axes`: FALSE (default) builds every continuous predictor
#' axis at rms::nomogram()'s own default (dense, nint-resolution) tick grid
#' -- REQUIRED for cpm_nomogram_fidelity()'s read-off simulation, which needs
#' the fine nint-dependent grid to measure real discretization error, and for
#' the monotonicity/points-span audit. Pass TRUE only for a second,
#' PRINT/PLOT-only copy (run_cpm.R's nom_plot_obj): every numeric predictor
#' gets an explicit small `<var> = <values>` grid (.cpm_predictor_grid())
#' passed straight to rms::nomogram(), so the PRINTED axis stays legible at
#' nint=50 without touching nint itself (still governs the interpolation
#' grid) -- the identical decoupling .cpm_fun_at_grid() already applies to
#' the outcome axis. Never pass TRUE for an object handed to
#' cpm_nomogram_fidelity() -- it would silently coarsen the fidelity
#' computation back down to a handful of points per predictor.
cpm_nomogram <- function(fit, dat, task, horizon = NULL, nint = 50, time_unit = NULL, vnames = "names",
                          label_predictor_axes = FALSE, range_only = character(0)) {
  cpm_set_datadist(dat)
  unit_word <- tolower(time_unit %||% "unit")
  extra_grids <- list()
  if (isTRUE(label_predictor_axes)) {
    predictor_names <- fit$Design$name %||% character(0)
    for (p in predictor_names) {
      if (p %in% names(dat)) {
        g <- .cpm_predictor_grid(dat[[p]])
        ## Negligible-span predictors (CPM-13): the axis is a few points
        ## wide, so even two labels overprint -- print the minimum only; the
        ## legend discloses the negligible span (CPM-13).
        if (p %in% range_only && is.numeric(dat[[p]])) g <- min(dat[[p]][is.finite(dat[[p]])])
        if (!is.null(g)) extra_grids[[p]] <- g
      }
    }
  }
  if (identical(task, "prognostic")) {
    sfn <- rms::Survival(fit)
    lp <- cpm_lp(fit, newdata = dat)
    funs <- lapply(horizon, function(h) { force(h); function(lp) sfn(h, lp) })
    labs <- sprintf("%s-%s survival probability", horizon, unit_word)
    fun_at <- lapply(horizon, function(h) .cpm_fun_at_grid(sfn(h, lp)) %||% seq(0.1, 0.9, by = 0.1))
    if (length(horizon) == 1) fun_at <- fun_at[[1]]
    nom <- do.call(rms::nomogram, c(list(fit, fun = funs, funlabel = labs, fun.at = fun_at, lp = TRUE,
                                         nint = nint, vnames = vnames), extra_grids))
  } else {
    p_dev <- stats::predict(fit, type = "fitted")
    fa <- .cpm_fun_at_grid(p_dev) %||% seq(0.1, 0.9, by = 0.1)
    nom <- do.call(rms::nomogram, c(list(fit, fun = function(x) 1 / (1 + exp(-x)), funlabel = "Predicted risk",
                                         fun.at = fa, lp = TRUE, nint = nint, vnames = vnames), extra_grids))
  }
  nom
}

#' Per-subject read-off fidelity check (P2 sec 8.2's cpm_exp9/9b method):
#' simulate a clinician reading the printed nomogram (interpolate each
#' predictor's own points axis, sum, read the total-points axis back to a
#' linear predictor, then apply the model's own exact outcome function) and
#' compare against the model's own exact predict(). Returns per-subject
#' absolute error plus each axis's monotonicity (P2 sec 8.3).
#'
#' Reads total points back to a linear predictor via nom[["lp"]] (built by
#' cpm_nomogram()'s lp=TRUE) -- NOT via the funlabel/outcome axis (fun_at's
#' own small, deliberately nint-INDEPENDENT label grid; see
#' .cpm_fun_at_grid()'s own comment). The "lp" axis is built at the SAME
#' nint-dependent resolution as the predictor points axes themselves
#' (verified by hand: nint=10/50/200 give an "lp" axis of 10/42/205 points
#' respectively), so reading through it makes this fidelity check actually
#' sensitive to --nomogram-nint, which reading through the outcome axis
#' never was (P2/acceptance finding: max error identical -- 0.09995 -- at
#' nint=10/50/200/1000, because the outcome axis fun.at grid the OLD code
#' read through never changed size with nint). Applying the model's own
#' exact fun() (survival function / plogis) to the reconstructed lp, rather
#' than interpolating through the outcome axis's own coarse label grid, also
#' means this check no longer inherits that axis's range-clipping problem
#' (see .cpm_fun_at_grid()'s comment).
#'
#' `primary_horizon`: which horizon the fidelity check is audited at
#' (prognostic only) -- defaults to `horizon[1]` only when not supplied, but
#' every OTHER artefact in this module (calibration, DCA, the figure legend)
#' is keyed to --primary-horizon, which need not be horizon[1] (P2/acceptance
#' finding: an audit silently pinned to the 1-year axis while every other
#' figure in the SAME run used --primary-horizon 5).
cpm_nomogram_fidelity <- function(nom, fit, dat, task, predictors, horizon = NULL, primary_horizon = NULL) {
  eval_horizon <- primary_horizon %||% horizon[1]

  .interp_points <- function(varname) {
    ax <- nom[[varname]]
    if (is.null(ax)) return(function(v) rep(NA_real_, length(v)))
    xvals <- ax[[varname]]
    pts <- ax$points %||% (ax$Xbeta * attr(nom, "info")$sc)
    if (is.numeric(xvals) || is.integer(xvals)) {
      function(v) stats::approx(xvals, pts, xout = as.numeric(v), rule = 2)$y
    } else {
      function(v) pts[match(as.character(v), as.character(xvals))]
    }
  }
  interpolators <- stats::setNames(lapply(predictors, .interp_points), predictors)

  total_pts <- rep(0, nrow(dat))
  for (p in predictors) total_pts <- total_pts + interpolators[[p]](dat[[p]])
  lp_axis <- nom[["lp"]]
  lp_reconstructed <- stats::approx(lp_axis$x, lp_axis$x.real, xout = total_pts, rule = 2)$y

  lp_true <- cpm_lp(fit, newdata = dat)
  if (identical(task, "prognostic")) {
    sfn <- rms::Survival(fit)
    true_val <- sfn(eval_horizon, lp_true)
    read_off <- sfn(eval_horizon, lp_reconstructed)
  } else {
    true_val <- stats::predict(fit, newdata = dat, type = "fitted")
    read_off <- 1 / (1 + exp(-lp_reconstructed))
  }
  err <- abs(read_off - true_val)

  mono <- data.frame(predictor = character(0), n_points = integer(0), monotonic = logical(0),
                     points_range = character(0), n_turning_points = integer(0),
                     points_span = numeric(0), negligible_span = logical(0), stringsAsFactors = FALSE)
  for (p in predictors) {
    ax <- nom[[p]]
    if (is.null(ax)) next
    pts <- ax$points %||% (ax$Xbeta * attr(nom, "info")$sc)
    d <- diff(pts)
    d <- d[abs(d) > 1e-9]
    turns <- sum(diff(sign(d)) != 0)
    span <- max(pts) - min(pts)
    # Build spec sec 8.4: a points-axis span < 5 (out of a 0-100 total-points
    # scale) triggers an info-level note -- the axis is so close to flat that
    # it prints as an unreadable dot/bar and contributes almost nothing to
    # the total score; see CPM-13 in cpm_qc.R.
    mono <- rbind(mono, data.frame(predictor = p, n_points = length(pts), monotonic = turns == 0,
                                   points_range = sprintf("[%.1f, %.1f]", min(pts), max(pts)),
                                   n_turning_points = turns, points_span = span,
                                   negligible_span = span < 5, stringsAsFactors = FALSE))
  }
  list(abs_error = err, max_error = max(err, na.rm = TRUE), mean_error = mean(err, na.rm = TRUE),
       p95_error = stats::quantile(err, 0.95, na.rm = TRUE, names = FALSE), monotonicity = mono, n = length(err))
}

# =============================================================================
# 14. Model coefficients table (P2 sec 8.4 MUST rule 11 -- the nomogram is
# never the only record of the model; effect_table.R rows for OR/HR)
# =============================================================================

#' `alpha`: significance level for the coefficient CIs (--alpha, default
#' 0.05). Was hard-coded to 1.96 (95% CI) regardless of --alpha; z is now
#' derived from the requested alpha (qnorm(1 - alpha/2)) so a user-requested
#' --alpha actually changes the printed interval instead of only the header
#' text implying it did.
cpm_coefficients_table <- function(fit, task, predictors, n_cc, n_events = NA_integer_, model_hash = NA_character_, alpha = 0.05) {
  cf <- stats::coef(fit)
  se <- sqrt(diag(stats::vcov(fit)))
  nm <- names(cf)
  keep <- nm != "Intercept"
  terms <- nm[keep]
  z <- stats::qnorm(1 - alpha / 2)
  est <- exp(cf[keep])
  lo <- exp(cf[keep] - z * se[keep])
  hi <- exp(cf[keep] + z * se[keep])
  pv <- 2 * stats::pnorm(-abs(cf[keep] / se[keep]))
  eff_type <- if (identical(task, "prognostic")) "HR" else "OR"
  data.frame(term = terms, estimate = unname(est), ci_low = unname(lo), ci_high = unname(hi),
            p_value = unname(pv), effect_type = eff_type,
            n_unweighted = n_cc, n_events = n_events, model_spec_hash = model_hash,
            ci_level = 1 - alpha, stringsAsFactors = FALSE)
}

#' cpm_apply_var_labels(): stamps Hmisc::label() on the predictor columns of
#' `dat` that have a --labels/--labels-file entry, so any rms fit built from
#' this data.frame (and rms::nomogram()'s default vnames="labels") picks the
#' label up automatically. Must run BEFORE cpm_fit(), because rms::nomogram()
#' reads the label off the fit's own captured Design info, not off whatever
#' data.frame happens to be passed to nomogram() itself (verified by hand:
#' relabeling a copy of the data AFTER fitting and re-running datadist() on
#' the copy did NOT change nomogram()'s axis names -- only labeling before
#' the original fit call does). Harmless no-op when var_labels is NULL/empty
#' or a predictor has no entry.
cpm_apply_var_labels <- function(dat, predictors, var_labels) {
  if (is.null(var_labels) || !length(var_labels)) return(dat)
  for (p in predictors) {
    if (p %in% names(var_labels) && p %in% names(dat)) {
      Hmisc::label(dat[[p]]) <- unname(var_labels[[p]])
    }
  }
  dat
}

# =============================================================================
# 15. External validation (apparent-only: same fit, new data; MUST rule 15
# -- same fit, no re-fitting on the external cohort)
# =============================================================================

cpm_external_eval <- function(fit, task, ext_dat, time_var = NULL, event_var, horizon = NULL, ci_alpha = 0.05) {
  lp <- cpm_lp(fit, newdata = ext_dat)
  if (identical(task, "prognostic")) {
    c_ext <- cpm_harrell_c(task, lp, y_time = ext_dat[[time_var]], y_event = ext_dat[[event_var]])
    slope_ext <- cpm_cal_slope(task, lp, ext_dat, time_var = time_var, event_var = event_var)
    sfn <- rms::Survival(fit)
    p_ext <- 1 - sfn(horizon[1], lp)
    citl_ext <- cpm_citl(task, lp, y_time = ext_dat[[time_var]], y_event = ext_dat[[event_var]],
                         horizon = horizon[1], surv_fn = sfn)
  } else {
    c_ext <- cpm_harrell_c(task, lp, y_binary = ext_dat[[event_var]])
    slope_ext <- cpm_cal_slope(task, lp, ext_dat, y_binary_col = event_var)
    p_ext <- 1 / (1 + exp(-lp))
    citl_ext <- cpm_citl(task, lp, y_binary = ext_dat[[event_var]])
  }
  # Real CI on the external calibration slope, from the SAME refit's own SE
  # (cpm_cal_slope() now returns list(slope, se) for exactly this) -- P2/
  # acceptance finding: this row's ci_low/ci_high were NA in
  # tables/performance.csv even though build spec sec 12 Table 3 requires a
  # CI on every performance metric, and the SE was already computed and then
  # discarded by the OLD bare-numeric cpm_cal_slope().
  slope_ci <- cpm_z_ci(slope_ext$slope, slope_ext$se, alpha = ci_alpha)
  list(C = c_ext, slope = slope_ext$slope,
      slope_ci_low = unname(slope_ci["low"]), slope_ci_high = unname(slope_ci["high"]),
      citl = citl_ext, risk = p_ext, lp = lp,
      n = nrow(ext_dat), n_events = sum(ext_dat[[event_var]] == 1, na.rm = TRUE))
}
