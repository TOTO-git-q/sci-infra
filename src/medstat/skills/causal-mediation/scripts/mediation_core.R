# mediation_core.R -- the estimation layer of the causal-mediation skill.
# ASCII only on purpose (_shared/docs/CONVENTIONS.md rule 2).
#
# Everything here is spec'd by research/phase2/P1-causal-mediation.md. The
# short version of what this file is defending against:
#
#   * regmedint::coef() returns SIX log-scale quantities plus `pm`, which is
#     ALREADY a proportion. exp() on the whole vector silently turns a PM of
#     0.502 into "1.652", a number that looks exactly like a plausible HR
#     (P1 sec 3.4). Nothing here ever exponentiates the pm element.
#   * PM explodes when the total effect sits near the null: P1 sec 4.3
#     measured PM = -5904.9% and a 95% CI of (-574%, +3386%) with regmedint
#     emitting no warning at all. pm_guard() below is the interception.
#   * regmedint and CMAverse are two independent implementations of the same
#     Valeri-VanderWeele closed form; P1 sec 3.2 measured agreement to 4
#     decimal places. cross_check_estimates() re-runs the analysis with a
#     second implementation and hard-errors on disagreement, so a
#     mis-specified contrast (m_cde/c_cond given on a different scale in the
#     two calls) cannot pass silently. WHICH second implementation is not a
#     free choice -- see the long note above cross_check_estimates() for the
#     CMAverse defect measured while building this module.
#   * neither regmedint nor CMAverse accepts survey weights at all
#     (P1 sec 5.1: `regmedint(weights=)` is an unused-argument error;
#     `cmest(data = svydesign(...))` cannot coerce the design to a
#     data.frame), and feeding NHANES-magnitude weights to glm(weights=)
#     with a binomial family diverges to coefficients of order 1e15 while
#     mediation::mediate() reports plausible-looking garbage (P1 sec 5.2).
#     normalize_weights() + assert_no_divergence() below are the guards.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

csv_list <- function(s) {
  if (is.null(s) || !nzchar(s)) return(character(0))
  v <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
  v[nzchar(v)]
}

# ----------------------------------------------------------- display names --
# Requirement from the previous acceptance round: no raw data-frame column
# name, R function name or internal file name may appear in a reader-facing
# artefact. --var-labels/--labels supplies the mapping; prettify_name() is
# the fallback for columns the user did not map (underscores become spaces,
# the first letter is capitalised, an all-caps token such as BMI or CRP is
# left alone). Machine-readable .csv/.json output always keeps the RAW name.
prettify_name <- function(x) {
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return(s)
    if (grepl("^[A-Z0-9_.]+$", s)) s2 <- s else s2 <- s
    s2 <- gsub("[_.]+", " ", s2)
    s2 <- trimws(gsub("\\s+", " ", s2))
    if (!nzchar(s2)) return(s)
    # leave an acronym-looking token (all caps / caps+digits) untouched
    if (grepl("^[A-Z0-9 ]+$", s2)) return(s2)
    paste0(toupper(substring(s2, 1, 1)), substring(s2, 2))
  }, character(1), USE.NAMES = FALSE)
}

apply_var_labels <- function(x, labels = NULL) {
  out <- as.character(x)
  pretty <- prettify_name(out)
  if (!is.null(labels) && length(labels)) {
    hit <- out %in% names(labels)
    pretty[hit] <- unname(labels[out[hit]])
  }
  pretty[is.na(out)] <- NA_character_
  pretty
}

# --------------------------------------------------------------- model maps --

# regmedint mreg is restricted to {linear, logistic} and yreg to
# {linear, logistic, loglinear, poisson, negbin, survCox, survAFT_exp,
# survAFT_weibull} (verified from regmedint:::validate_args on R 4.6.0).
MEDIATION_YREG <- c("linear", "logistic", "loglinear", "poisson", "negbin",
                    "survCox", "survAFT_exp", "survAFT_weibull")
MEDIATION_MREG <- c("linear", "logistic")

# CMAverse uses its own spelling for the same models; this is the bridge used
# by the cross-check and by the imputation-estimator fallback.
.CMAVERSE_YREG <- c(linear = "linear", logistic = "logistic", loglinear = "loglinear",
                    poisson = "poisson", negbin = "negbin", survCox = "coxph",
                    survAFT_exp = "aft_exp", survAFT_weibull = "aft_weibull")

#' Effect-measure scale implied by an outcome model.
#' Returns list(effect_type, ratio, label, ratio_note).
effect_scale <- function(yreg) {
  switch(yreg,
    logistic = list(effect_type = "OR", ratio = TRUE, label = "odds ratio", note = NA_character_),
    loglinear = list(effect_type = "RR", ratio = TRUE, label = "risk ratio", note = NA_character_),
    poisson = list(effect_type = "IRR", ratio = TRUE, label = "incidence rate ratio", note = NA_character_),
    negbin = list(effect_type = "IRR", ratio = TRUE, label = "incidence rate ratio", note = NA_character_),
    survCox = list(effect_type = "HR", ratio = TRUE, label = "hazard ratio", note = NA_character_),
    linear = list(effect_type = "beta", ratio = FALSE, label = "mean difference", note = NA_character_),
    survAFT_exp = list(effect_type = "other", ratio = TRUE, label = "time ratio",
                       note = "Accelerated failure time model; effects are time ratios, not hazard ratios."),
    survAFT_weibull = list(effect_type = "other", ratio = TRUE, label = "time ratio",
                           note = "Accelerated failure time model; effects are time ratios, not hazard ratios."),
    stop(sprintf("MS_INVALID_PARAMETER: unsupported outcome model '%s'. Supported: %s.",
                 yreg, paste(MEDIATION_YREG, collapse = ", ")), call. = FALSE))
}

#' Infer mreg from the mediator column, using the shared variable-typing
#' helper when it is available (var_typing.R is sourced by run_mediation.R).
#'
#' WP-F3.3: classify_variable() returns its verdict in the field `type` (not
#' `var_type`; the old code read a field that never exists, so the shared
#' typing helper was silently never consulted). Routing: binary -> logistic;
#' a numeric-coded mediator with 3+ distinct values -> linear, because
#' classify_variable() never guesses that numeric codes are categories
#' (var_typing.R header; the CLI's --mreg only offers linear/logistic); a
#' character/factor mediator with 3+ levels -> typed refusal, since neither
#' regression can take it and the engines otherwise die with a raw R error.
infer_mreg <- function(x, var_name = NULL) {
  u <- unique(stats::na.omit(x))
  if (length(u) <= 2) return("logistic")
  if (exists("classify_variable", mode = "function")) {
    cl <- try(classify_variable(x, var_name = var_name), silent = TRUE)
    if (!inherits(cl, "try-error") && !is.null(cl$type)) {
      if (identical(cl$type, "binary")) return("logistic")
      if (cl$type %in% c("categorical", "ordinal")) {
        stop(sprintf(paste0("MS_INVALID_PARAMETER: the mediator%s is a non-numeric variable with %d levels. The mediator model ",
                            "is linear or logistic only, so a multi-category mediator must be recoded to a numeric score ",
                            "(or to a 0/1 indicator for one level) before running."),
                     if (is.null(var_name) || is.na(var_name)) "" else sprintf(" '%s'", var_name), length(u)), call. = FALSE)
      }
    }
  }
  "linear"
}

# ------------------------------------------------------------ data prepping --

#' Expand character/factor covariates into 0/1 dummy columns.
#' regmedint refuses factors outright ("Factors are not allowed! Use numeric
#' variables only.") and requires c_cond to be numeric with one entry per
#' cvar, so the expansion has to happen before the engine is called, not
#' inside it. Returns list(data, cvar, expanded = named list raw -> dummies).
expand_covariates <- function(dat, covars) {
  if (!length(covars)) return(list(data = dat, cvar = character(0), expanded = list()))
  miss <- setdiff(covars, names(dat))
  if (length(miss)) {
    stop(sprintf("MS_MISSING_COLUMN: covariate(s) not found in the data: %s.",
                 paste(miss, collapse = ", ")), call. = FALSE)
  }
  cvar <- character(0); expanded <- list()
  for (cn in covars) {
    v <- dat[[cn]]
    if (is.numeric(v) && !is.factor(v)) {
      cvar <- c(cvar, cn); next
    }
    f <- factor(v)
    lv <- levels(f)
    if (length(lv) < 2) {
      stop(sprintf("MS_INVALID_PARAMETER: covariate '%s' has a single level after complete-case selection and cannot enter the models.", cn),
           call. = FALSE)
    }
    dummies <- character(0)
    for (l in lv[-1]) {
      nm <- make.names(paste0(cn, "_", l))
      while (nm %in% names(dat)) nm <- paste0(nm, "_")
      dat[[nm]] <- as.numeric(f == l)
      dummies <- c(dummies, nm)
    }
    cvar <- c(cvar, dummies)
    expanded[[cn]] <- dummies
  }
  list(data = dat, cvar = cvar, expanded = expanded)
}

#' Complete-case analysis set + N accounting. One set, computed once from the
#' union of every variable any model tier needs, so a per-mediator or
#' per-model-tier comparison is never a comparison of two different samples.
prep_mediation_data <- function(dat, needed) {
  needed <- unique(needed[!is.na(needed) & nzchar(needed)])
  miss <- setdiff(needed, names(dat))
  if (length(miss)) {
    stop(sprintf("MS_MISSING_COLUMN: column(s) not found in the data: %s.",
                 paste(miss, collapse = ", ")), call. = FALSE)
  }
  n_total <- nrow(dat)
  keep <- stats::complete.cases(dat[, needed, drop = FALSE])
  out <- dat[keep, , drop = FALSE]
  rownames(out) <- NULL
  list(data = out, needed = needed, n_total = n_total, n_cc = nrow(out),
       n_dropped = n_total - nrow(out), keep = keep)
}

#' WP-D3 -- the survey design is built on the FULL sampled rows, and the
#' complete-case analysis set is reached as a DOMAIN (subpopulation) of it.
#'
#' The previous code called build_design() on the complete-case rows `d`. A
#' row dropped for a missing mediator/outcome/covariate then took its PSU (and,
#' when every row of a stratum's PSUs but one was dropped, its stratum) out of
#' the variance calculation, which mis-states every design-based SE downstream
#' (svyglm vcov -> mediation::mediate() simulation intervals, and the a-path
#' SE). The standard (West, Berglund & Heeringa, Stata J 2008; Lumley, Complex
#' Surveys, 2010; Heeringa, West & Berglund, Applied Survey Data Analysis, 2nd
#' ed., 2017) is subpopulation analysis: keep every sampled row in the design
#' and restrict with subset().
#'
#' `dat` = all input rows, `d` = the analysis rows after covariate expansion
#' (rows of `dat[keep, ]` in the same order, plus appended dummy columns),
#' `w_norm` = the module's mean-1 normalised weight of the DOMAIN rows
#' (normalize_weights() on the complete-case rows, unchanged ruling P1 sec
#' 5.2). Out-of-domain rows keep their ORIGINAL sampling weight: they add zero
#' to the domain estimating equations, so the value does not move any point
#' estimate, but their PSU and stratum stay on the books for the variance. A
#' row whose weight, stratum or PSU is itself missing cannot be placed in any
#' design and is left out (counted in `n_outside_design`).
#' Returns list(design = <domain survey.design>, n_design, n_domain,
#' n_outside_design). Requires survey_design.R (build_design / safe_domain).
build_mediation_domain_design <- function(dat, d, keep, w_norm, weights_var,
                                          svy_strata, svy_psu, svy_nest = TRUE) {
  if (length(keep) != nrow(dat) || sum(keep) != nrow(d) || length(w_norm) != nrow(d)) {
    stop("MS_MODEL_FAILED: internal -- the complete-case flag does not line up with the analysis rows.", call. = FALSE)
  }
  w_all <- suppressWarnings(as.numeric(dat[[weights_var]]))
  design_ok <- keep | (is.finite(w_all) & w_all >= 0 &
                         !is.na(dat[[svy_strata]]) & !is.na(dat[[svy_psu]]))
  full <- dat[design_ok, , drop = FALSE]
  rownames(full) <- NULL
  in_dom <- keep[design_ok]
  for (cn in setdiff(names(d), names(full))) {
    v <- d[[cn]]
    col <- v[rep(NA_integer_, nrow(full))]
    col[in_dom] <- v
    full[[cn]] <- col
  }
  full$.ms_wnorm <- w_all[design_ok]
  full$.ms_wnorm[in_dom] <- w_norm
  full$.ms_in_domain <- in_dom
  des <- build_design(full, weights = ".ms_wnorm", svy_strata = svy_strata,
                      svy_psu = svy_psu, svy_nest = svy_nest)
  dom <- safe_domain(des, expr = ".ms_in_domain",
                     label = "complete-case analysis set (subpopulation of the full design)")
  list(design = dom, n_design = nrow(full), n_domain = sum(in_dom),
       n_outside_design = sum(!design_ok))
}

# -------------------------------------------------------------- weights ------

#' Normalise sampling weights to mean 1 and record the before/after scale.
#' P1 sec 5.2 is the reason this is not optional: NHANES-magnitude weights
#' (mean ~ 4000) handed to glm(family = binomial/quasibinomial, weights = w)
#' are read as TRIAL COUNTS, the IRLS diverges to coefficients of order 1e15,
#' and mediation::mediate() then reports a complete set of plausible-looking
#' numbers (measured: TE 0.031 / PM 0.130 against the correct 0.156 / 0.443).
#' After normalisation the coefficients matched svyglm's to every printed
#' digit.
normalize_weights <- function(w) {
  if (!is.numeric(w)) stop("MS_INVALID_PARAMETER: the weight column must be numeric.", call. = FALSE)
  if (any(!is.finite(w))) stop("MS_INVALID_PARAMETER: the weight column contains non-finite values.", call. = FALSE)
  if (any(w < 0)) stop("MS_INVALID_PARAMETER: the weight column contains negative values.", call. = FALSE)
  if (mean(w) <= 0) stop("MS_INVALID_PARAMETER: the weight column has a non-positive mean.", call. = FALSE)
  list(w = w / mean(w),
       record = data.frame(
         stage = c("as supplied", "normalised to mean 1"),
         min = c(min(w), min(w) / mean(w)), max = c(max(w), max(w) / mean(w)),
         mean = c(mean(w), 1), sum = c(sum(w), sum(w) / mean(w)),
         stringsAsFactors = FALSE))
}

#' Hard divergence check on a fitted regression (P1 sec 5.2 / MUST 9).
#' B5 fix (defect: the check ran on every coefficient INCLUDING the intercept
#' and on unweighted lm fits, so an SBP-scale outcome with an intercept near
#' 100 aborted with MS_MODEL_DIVERGED). Its documented purpose is to catch
#' un-normalised sampling weights read as binomial trial counts, so it now
#' applies only to binomial/quasibinomial fits and skips "(Intercept)"; the
#' limit stays 50 on the logit scale.
assert_no_divergence <- function(fit, what, limit = 50) {
  fam <- tryCatch(stats::family(fit)$family, error = function(e) NA_character_)
  if (is.null(fam) || length(fam) != 1L || is.na(fam) ||
      !grepl("binomial", fam, fixed = TRUE)) return(invisible(TRUE))
  cf <- tryCatch(stats::coef(fit), error = function(e) NULL)
  if (is.null(cf) || !length(cf)) return(invisible(TRUE))
  cf <- cf[names(cf) != "(Intercept)"]
  cf <- cf[is.finite(cf)]
  if (length(cf) && max(abs(cf)) > limit) {
    stop(sprintf(paste0("MS_MODEL_DIVERGED: the %s model produced a coefficient of magnitude %.3g ",
                        "(limit %g). This is the signature of un-normalised sampling weights being read ",
                        "as trial counts by a binomial family; the fit is meaningless even though the ",
                        "mediation estimates computed from it would look plausible."),
                 what, max(abs(cf)), limit), call. = FALSE)
  }
  invisible(TRUE)
}

# ------------------------------------------------------- primary estimation --

.reg_quantities <- c("cde", "pnde", "tnie", "tnde", "pnie", "te", "pm")

#' Mediator-outcome (b) path, evaluated at a stated exposure level.
#'
#' With an exposure x mediator interaction term in the outcome model, the
#' mediator's main-effect coefficient ALONE is the mediator-outcome
#' association AT EXPOSURE = 0. For a continuous exposure whose observed
#' range does not include 0 (P1's own worked example: BMI, observed range
#' roughly 18-45), that is an extrapolation outside the data, and the
#' resulting number can carry a different sign from the indirect effect that
#' comes from the SAME fitted model (round-2 acceptance audit, measured on
#' the module's own default configuration: b = -0.703, P = 0.22 printed next
#' to a positive indirect effect of 1.42; refitting without the interaction
#' term gives b = +0.7655, the sign the indirect effect implies). This
#' function evaluates the coefficient at `a_eval` instead -- the module
#' always passes a0, the reference level of the declared exposure contrast,
#' which is inside the observed range by construction (CM-12 refuses to run
#' without it) -- via the delta method on the fitted model's own covariance
#' matrix, so the mediator x interaction covariance term is not dropped:
#'   Var(b_hat + a_eval * theta3_hat)
#'     = Var(b_hat) + a_eval^2 * Var(theta3_hat) + 2 * a_eval * Cov(b_hat, theta3_hat)
#' The conditioning value is written into the row's own label so a reader can
#' never quote this number without also seeing what it is conditioned on.
#' Falls back to the model's own reported SE (matching the previous,
#' uncombined behaviour) when there is no interaction term, or when vcov()
#' is unavailable for the fitted model type.
b_path_at <- function(yfit, avar, mvar, a_eval, alpha = 0.05) {
  co <- try(stats::coef(summary(yfit)), silent = TRUE)
  if (inherits(co, "try-error") || is.null(co) || !mvar %in% rownames(co)) return(NULL)
  inter <- paste0(avar, ":", mvar)
  has_int <- inter %in% rownames(co)
  est <- co[mvar, 1]; se <- co[mvar, 2]
  if (has_int) {
    vc <- try(stats::vcov(yfit), silent = TRUE)
    if (!inherits(vc, "try-error") && !is.null(vc) &&
        all(c(mvar, inter) %in% rownames(vc)) && all(c(mvar, inter) %in% colnames(vc))) {
      t3 <- co[inter, 1]
      est <- co[mvar, 1] + a_eval * t3
      v <- vc[mvar, mvar] + a_eval^2 * vc[inter, inter] + 2 * a_eval * vc[mvar, inter]
      if (is.finite(v) && v >= 0) se <- sqrt(v)
    }
  }
  z <- stats::qnorm(1 - alpha / 2)
  p <- 2 * stats::pnorm(-abs(est / se))
  a_txt <- if (!is.finite(a_eval)) "0"
    else if (abs(a_eval - round(a_eval)) < 1e-9) sprintf("%d", as.integer(round(a_eval)))
    else sprintf("%.4g", a_eval)
  lbl <- if (has_int) sprintf("Mediator -> outcome (adjusted for exposure, at exposure = %s)", a_txt)
    else "Mediator -> outcome (adjusted for exposure)"
  data.frame(path = "b", path_label = lbl, term = mvar, estimate = est, se = se,
             ci_low = est - z * se, ci_high = est + z * se, p_value = p, stringsAsFactors = FALSE)
}

#' Fit one exposure -> mediator -> outcome decomposition with regmedint.
#'
#' Returns a list with:
#'   effects  data.frame(quantity, est_raw, se, z, p, lo_raw, hi_raw,
#'                       estimate, ci_low, ci_high)  -- `estimate`/`ci_*` are
#'                       on the REPORTING scale (exponentiated for a ratio
#'                       model, untouched for a difference model); `pm` is
#'                       NEVER exponentiated regardless of scale.
#'   path     data.frame(path, term, estimate, se, ci_low, ci_high, p_value)
#'   plus the specification echoed back for the Methods draft.
fit_regmedint_one <- function(d, yvar, avar, mvar, cvar, yreg, mreg, eventvar = NULL,
                              a0, a1, m_cde, c_cond, interaction = TRUE,
                              casecontrol = FALSE, alpha = 0.05) {
  if (!requireNamespace("regmedint", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: the regmedint package is required. install.packages('regmedint', repos='https://cloud.r-project.org').",
         call. = FALSE)
  }
  fit <- regmedint::regmedint(data = d, yvar = yvar, avar = avar, mvar = mvar,
                              cvar = if (length(cvar)) cvar else NULL,
                              eventvar = eventvar, a0 = a0, a1 = a1, m_cde = m_cde,
                              c_cond = if (length(cvar)) c_cond else NULL,
                              mreg = mreg, yreg = yreg, interaction = interaction,
                              casecontrol = casecontrol)
  sm <- summary(fit, level = 1 - alpha)$summary_myreg
  sc <- effect_scale(yreg)
  eff <- data.frame(quantity = rownames(sm), est_raw = sm[, "est"], se = sm[, "se"],
                    z = sm[, "Z"], p_value = sm[, "p"], lo_raw = sm[, "lower"],
                    hi_raw = sm[, "upper"], stringsAsFactors = FALSE)
  rownames(eff) <- NULL
  # THE exp() TRAP (P1 sec 3.4 / NEVER 2): the first six rows are on the log
  # scale for a ratio model, `pm` is already a proportion. exp(coef(fit))
  # would render pm = 0.502 as 1.652.
  is_pm <- eff$quantity == "pm"
  eff$estimate <- eff$est_raw; eff$ci_low <- eff$lo_raw; eff$ci_high <- eff$hi_raw
  if (sc$ratio) {
    eff$estimate[!is_pm] <- exp(eff$est_raw[!is_pm])
    eff$ci_low[!is_pm]  <- exp(eff$lo_raw[!is_pm])
    eff$ci_high[!is_pm] <- exp(eff$hi_raw[!is_pm])
  }

  # ----- a path (exposure -> mediator) and b path (mediator -> outcome | exposure)
  # AGReMA Item 18: "authors should always report relevant estimates for the
  # exposure-mediator and mediator-outcome relationships" (PMID 34546296).
  mco <- stats::coef(summary(fit$mreg_fit))
  yco <- stats::coef(summary(fit$yreg_fit))
  zq <- stats::qnorm(1 - alpha / 2)
  grab <- function(co, want, path_id, path_label) {
    if (!want %in% rownames(co)) return(NULL)
    est <- co[want, 1]; se <- co[want, 2]; p <- co[want, ncol(co)]
    data.frame(path = path_id, path_label = path_label, term = want,
               estimate = est, se = se, ci_low = est - zq * se, ci_high = est + zq * se,
               p_value = p, stringsAsFactors = FALSE)
  }
  path <- do.call(rbind, Filter(Negate(is.null), list(
    grab(mco, avar, "a", "Exposure -> mediator"),
    b_path_at(fit$yreg_fit, avar, mvar, a_eval = a0, alpha = alpha),
    grab(yco, avar, "c_prime", "Exposure -> outcome (adjusted for mediator)"),
    if (interaction) grab(yco, paste0(avar, ":", mvar), "a_x_m", "Exposure x mediator") else NULL)))

  n_events <- if (!is.null(eventvar)) sum(d[[eventvar]] == 1, na.rm = TRUE) else
    if (identical(yreg, "logistic")) sum(d[[yvar]] == 1, na.rm = TRUE) else NA_integer_

  list(fit = fit, effects = eff, path = path, scale = sc, n = nrow(d),
       n_events = as.integer(n_events %||% NA_integer_),
       yvar = yvar, avar = avar, mvar = mvar, cvar = cvar, yreg = yreg, mreg = mreg,
       eventvar = eventvar, a0 = a0, a1 = a1, m_cde = m_cde, c_cond = c_cond,
       interaction = interaction, casecontrol = casecontrol, alpha = alpha,
       engine = "regmedint", estimator = "a closed-form estimator with delta-method standard errors")
}

#' Pull one quantity off a fit_regmedint_one()/cmest bundle.
eff_row <- function(res, quantity) {
  r <- res$effects[res$effects$quantity == quantity, , drop = FALSE]
  if (!nrow(r)) return(NULL)
  as.list(r[1, ])
}

# -------------------------------------------------------- CMAverse bridging --

.cmest_call <- function(d, yvar, avar, mvar, cvar, yreg, mreg, eventvar, a0, a1,
                        m_cde, c_cond, interaction, estimation, inference,
                        nboot = 200, alpha = 0.05, yprevalence = NULL, casecontrol = FALSE) {
  cy <- .CMAVERSE_YREG[[yreg]]
  # cmest wants `mediator`/`basec` as plain character vectors and
  # `mreg`/`mval`/`basecval` as lists; passing a named numeric for basecval
  # fails with an opaque "invalid subscript type 'list'", so names are
  # stripped here rather than left to chance.
  args <- list(data = d, model = "rb", outcome = yvar, exposure = avar,
               mediator = unname(as.character(mvar)),
               basec = if (length(cvar)) unname(as.character(cvar)) else NULL,
               EMint = interaction, yreg = cy,
               mreg = as.list(rep(mreg, length(mvar))),
               astar = a0, a = a1, mval = as.list(unname(as.numeric(m_cde))),
               estimation = estimation, inference = inference)
  if (length(cvar)) args$basecval <- as.list(unname(as.numeric(c_cond)))
  if (!is.null(eventvar)) args$event <- eventvar
  if (identical(inference, "bootstrap")) args$nboot <- nboot
  if (isTRUE(casecontrol)) { args$casecontrol <- TRUE; args$yprevalence <- yprevalence }
  # the bootstrap route prints a progress bar straight to the console, which
  # buries the run log; captured rather than left to scroll past
  out <- NULL
  invisible(utils::capture.output(out <- do.call(CMAverse::cmest, args), type = "output"))
  out
}

#' MUST 1 of P1 sec 11: whenever the primary analysis is the closed form,
#' re-run the identical specification through a second, independent
#' implementation and assert the seven quantities agree.
#'
#' WHICH comparator is used is not a free choice, because of a package defect
#' measured while building this module (it is NOT in the P1 report, whose
#' two-package agreement experiment used a BINARY exposure):
#'
#'   exposure   interaction   regmedint vs CMAverse paramfunc
#'   binary     TRUE/FALSE    agree to machine precision
#'   continuous FALSE         agree to machine precision
#'   continuous TRUE          DISAGREE by a constant factor on the log scale
#'                            (measured: PNDE 1.48299 vs 1.21605, TNDE 1.70649
#'                            vs 1.39932, TE 2.74372 vs 2.24986 -- the same
#'                            18.0% relative gap on all three, PM 0.723 vs
#'                            0.827; CDE, TNIE and PNIE agree exactly)
#'
#' Two independent arbitrations put regmedint on the correct side: the
#' Valeri-VanderWeele closed form written out by hand from the published
#' expression reproduces regmedint to eight significant figures, and
#' CMAverse's OWN Monte-Carlo (imputation) estimator -- which uses no closed
#' form at all -- returns PNDE 1.48983, TNDE 1.70743, TE 2.74028, PM 0.719,
#' i.e. regmedint's answer, not its own paramfunc answer.
#'
#' So in the continuous-exposure-with-interaction case the closed-form
#' comparator is dropped and the Monte-Carlo estimator is used instead, with
#' a tolerance appropriate to a simulation-based estimate. The check is never
#' silently skipped, and the mode used is recorded in the returned object and
#' in provenance/.
#' Valeri-VanderWeele closed form written out directly from the published
#' expression, for a linear mediator model. This is the comparator used where
#' the second package's own closed form is known to be wrong (see above).
#'
#' For a ratio-scale outcome model (logistic, log-linear, Poisson, negative
#' binomial, Cox) the direct effects carry the two terms that come from
#' integrating the log link over the mediator's residual distribution
#' (theta2 * sigma^2 inside the bracket, and 0.5 * theta3^2 * sigma^2 *
#' (a1^2 - a0^2)); for a linear outcome model they drop out. Verified against
#' regmedint on simulated data for logistic, linear, Poisson and Cox outcome
#' models with a continuous exposure and an interaction term: agreement to
#' machine precision (relative difference of order 1e-16) in all four.
vv_closed_form <- function(res) {
  if (!identical(res$mreg, "linear")) return(NULL)
  fit <- res$fit
  if (is.null(fit) || is.null(fit$mreg_fit) || is.null(fit$yreg_fit)) return(NULL)
  b <- stats::coef(fit$mreg_fit)
  s2 <- summary(fit$mreg_fit)$sigma^2
  th <- stats::coef(fit$yreg_fit)
  av <- res$avar; mv <- res$mvar; cvv <- res$cvar
  if (!av %in% names(b) || !av %in% names(th) || !mv %in% names(th)) return(NULL)
  b0 <- if ("(Intercept)" %in% names(b)) b[["(Intercept)"]] else 0
  b1 <- b[[av]]
  b2c <- if (length(cvv) && all(cvv %in% names(b))) sum(b[cvv] * res$c_cond) else 0
  t1 <- th[[av]]; t2 <- th[[mv]]
  inm <- paste0(av, ":", mv)
  t3 <- if (inm %in% names(th)) th[[inm]] else 0
  a0 <- res$a0; a1 <- res$a1
  ratio <- isTRUE(res$scale$ratio)
  q <- if (ratio) t2 * s2 else 0
  quad <- if (ratio) 0.5 * t3^2 * s2 * (a1^2 - a0^2) else 0
  cde  <- (t1 + t3 * res$m_cde) * (a1 - a0)
  pnde <- (t1 + t3 * (b0 + b1 * a0 + b2c + q)) * (a1 - a0) + quad
  tnde <- (t1 + t3 * (b0 + b1 * a1 + b2c + q)) * (a1 - a0) + quad
  tnie <- (t2 * b1 + t3 * b1 * a1) * (a1 - a0)
  pnie <- (t2 * b1 + t3 * b1 * a0) * (a1 - a0)
  te <- pnde + tnie
  out <- c(cde = cde, pnde = pnde, tnie = tnie, tnde = tnde, pnie = pnie, te = te)
  if (ratio) {
    e <- exp(out)
    pm <- (e[["pnde"]] * (e[["tnie"]] - 1)) / (e[["pnde"]] * e[["tnie"]] - 1)
    c(e, pm = pm)
  } else {
    c(out, pm = tnie / te)
  }
}

cross_check_estimates <- function(res, d, tol = 1e-3, exposure_continuous = FALSE, nboot = 20) {
  # ---- comparator selection (see the note above this function) ----
  needs_alt <- isTRUE(exposure_continuous) && isTRUE(res$interaction)
  if (needs_alt && identical(res$mreg, "linear")) {
    vv <- vv_closed_form(res)
    if (!is.null(vv)) {
      qs <- c("cde", "pnde", "tnie", "tnde", "pnie", "te", "pm")
      cmp <- data.frame(quantity = qs, primary = NA_real_, cross_check = unname(vv[qs]),
                        rel_diff = NA_real_, tolerance = 1e-6,
                        comparator = "independent closed-form re-derivation",
                        stringsAsFactors = FALSE)
      for (i in seq_along(qs)) {
        p1 <- res$effects$estimate[res$effects$quantity == qs[i]]
        cmp$primary[i] <- if (length(p1)) p1 else NA_real_
        cmp$rel_diff[i] <- abs(cmp$primary[i] - cmp$cross_check[i]) / max(abs(cmp$primary[i]), 1e-8)
      }
      bad <- cmp[is.finite(cmp$rel_diff) & cmp$rel_diff > 1e-6, , drop = FALSE]
      if (nrow(bad)) {
        stop(sprintf(paste0("MS_MEDIATION_ENGINE_MISMATCH: the primary estimates and an independent ",
                            "re-derivation of the same closed-form expression disagree on %s (relative ",
                            "difference up to %.3g). Re-check the exposure contrast, the mediator level ",
                            "the controlled direct effect is fixed at, and the covariate conditioning ",
                            "values."), paste(bad$quantity, collapse = ", "), max(bad$rel_diff)),
             call. = FALSE)
      }
      return(list(ran = TRUE, ok = TRUE, mode = "independent closed-form re-derivation",
                  reason = NA_character_, table = cmp, cmest = NULL))
    }
  }
  if (!requireNamespace("CMAverse", quietly = TRUE)) {
    return(list(ran = FALSE, ok = NA, mode = NA_character_,
                reason = "the second implementation used for the internal check is not installed, so the re-computation was skipped.",
                table = NULL))
  }
  use_mc <- needs_alt
  mode <- if (use_mc) "monte-carlo" else "closed-form"
  # A Monte-Carlo comparator does not use the rare-outcome approximation the
  # closed form does, so for a ratio-scale outcome model the two differ
  # systematically by an amount that grows with the outcome frequency
  # (measured on the same specification: 0.7% at a 0.5% prevalence, 4.0% at
  # 7.3%). The tolerance is therefore wide enough to absorb that but far
  # narrower than a mis-specified contrast, which moves the estimates by
  # tens of percent.
  if (use_mc) tol <- max(tol, 0.10)
  cm <- try(suppressWarnings(.cmest_call(d, res$yvar, res$avar, res$mvar, res$cvar, res$yreg,
                                         res$mreg, res$eventvar, res$a0, res$a1, res$m_cde,
                                         res$c_cond, res$interaction,
                                         estimation = if (use_mc) "imputation" else "paramfunc",
                                         inference = if (use_mc) "bootstrap" else "delta",
                                         nboot = nboot,
                                         alpha = res$alpha, casecontrol = res$casecontrol)),
            silent = TRUE)
  if (inherits(cm, "try-error")) {
    return(list(ran = FALSE, ok = NA, mode = mode,
                reason = sprintf("the independent re-computation could not be run for this specification (%s).",
                                 trimws(conditionMessage(attr(cm, "condition")))),
                table = NULL))
  }
  sdf <- try(summary(cm)$summarydf, silent = TRUE)
  if (inherits(sdf, "try-error") || is.null(sdf)) {
    return(list(ran = FALSE, ok = NA, mode = mode,
                reason = "the independent re-computation returned no summary table.", table = NULL))
  }
  map <- c(cde = "Rcde", pnde = "Rpnde", tnie = "Rtnie", tnde = "Rtnde",
           pnie = "Rpnie", te = "Rte", pm = "pm")
  if (!res$scale$ratio) map <- c(cde = "cde", pnde = "pnde", tnie = "tnie", tnde = "tnde",
                                 pnie = "pnie", te = "te", pm = "pm")
  cmp <- data.frame(quantity = names(map), primary = NA_real_, cross_check = NA_real_,
                    rel_diff = NA_real_, tolerance = tol, comparator = mode,
                    stringsAsFactors = FALSE)
  for (i in seq_len(nrow(cmp))) {
    q <- cmp$quantity[i]; rn <- map[[q]]
    p1 <- res$effects$estimate[res$effects$quantity == q]
    p2 <- if (rn %in% rownames(sdf)) sdf[rn, "Estimate"] else NA_real_
    cmp$primary[i] <- if (length(p1)) p1 else NA_real_
    cmp$cross_check[i] <- p2
    denom <- max(abs(cmp$primary[i]), 1e-8)
    cmp$rel_diff[i] <- abs(cmp$primary[i] - p2) / denom
  }
  bad <- cmp[is.finite(cmp$rel_diff) & cmp$rel_diff > tol, , drop = FALSE]
  if (nrow(bad)) {
    stop(sprintf(paste0("MS_MEDIATION_ENGINE_MISMATCH: the primary estimates and the %s re-computation ",
                        "disagree on %s (relative difference up to %.3g, tolerance %g). The usual cause is ",
                        "the mediator level and covariate values the controlled direct effect is ",
                        "conditioned on not being identical in the two calls. Re-check --m-cde and the ",
                        "covariate conditioning values."),
                 mode, paste(bad$quantity, collapse = ", "), max(bad$rel_diff), tol), call. = FALSE)
  }
  list(ran = TRUE, ok = TRUE, mode = mode, reason = NA_character_, table = cmp, cmest = cm)
}

#' Monte-Carlo (imputation) estimator, used as the primary route when the
#' outcome is too common for the closed-form rare-outcome approximation
#' (P1 sec 4.5) and as the paired comparison in the 10-15% band.
fit_cmest_one <- function(d, yvar, avar, mvar, cvar, yreg, mreg, eventvar = NULL,
                          a0, a1, m_cde, c_cond, interaction = TRUE, alpha = 0.05,
                          nboot = 200, casecontrol = FALSE, yprevalence = NULL,
                          estimation = "imputation", inference = "bootstrap") {
  if (!requireNamespace("CMAverse", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: the CMAverse package is required for this estimator. It is NOT on CRAN: remotes::install_github('BS1125/CMAverse', upgrade='never', build_vignettes=FALSE).",
         call. = FALSE)
  }
  cm <- suppressWarnings(.cmest_call(d, yvar, avar, mvar, cvar, yreg, mreg, eventvar,
                                     a0, a1, m_cde, c_cond, interaction,
                                     estimation = estimation, inference = inference,
                                     nboot = nboot, alpha = alpha,
                                     casecontrol = casecontrol, yprevalence = yprevalence))
  sdf <- summary(cm)$summarydf
  sc <- effect_scale(yreg)
  pick <- if (sc$ratio) c(cde = "Rcde", pnde = "Rpnde", tnie = "Rtnie", tnde = "Rtnde",
                          pnie = "Rpnie", te = "Rte", pm = "pm")
          else c(cde = "cde", pnde = "pnde", tnie = "tnie", tnde = "tnde",
                 pnie = "pnie", te = "te", pm = "pm")
  eff <- do.call(rbind, lapply(names(pick), function(q) {
    rn <- pick[[q]]
    if (!rn %in% rownames(sdf)) return(NULL)
    data.frame(quantity = q, est_raw = NA_real_, se = sdf[rn, 2], z = NA_real_,
               p_value = sdf[rn, ncol(sdf)], lo_raw = NA_real_, hi_raw = NA_real_,
               estimate = sdf[rn, 1], ci_low = sdf[rn, 3], ci_high = sdf[rn, 4],
               stringsAsFactors = FALSE)
  }))
  n_events <- if (!is.null(eventvar)) sum(d[[eventvar]] == 1, na.rm = TRUE) else
    if (identical(yreg, "logistic")) sum(d[[yvar]] == 1, na.rm = TRUE) else NA_integer_
  list(fit = cm, effects = eff, path = NULL, scale = sc, n = nrow(d),
       n_events = as.integer(n_events %||% NA_integer_), summarydf = sdf,
       yvar = yvar, avar = avar, mvar = mvar, cvar = cvar, yreg = yreg, mreg = mreg,
       eventvar = eventvar, a0 = a0, a1 = a1, m_cde = m_cde, c_cond = c_cond,
       interaction = interaction, casecontrol = casecontrol, alpha = alpha,
       engine = "cmaverse",
       estimator = if (identical(estimation, "imputation"))
         sprintf("a Monte-Carlo (imputation-based) estimator with %d nonparametric bootstrap resamples", nboot)
       else "a closed-form estimator with delta-method standard errors")
}

#' Exposure-mediator (a) and mediator-outcome (b) estimates fitted directly,
#' for the estimators that do not hand them back. AGReMA Item 18 asks for
#' these always, and they rest on weaker assumptions than the direct and
#' indirect effects do, so they are never optional here.
path_coefficients <- function(d, yvar, avar, mvar, cvar, yreg, mreg, eventvar = NULL,
                              interaction = TRUE, alpha = 0.05, weights = NULL, design = NULL,
                              a_eval = 0) {
  rhs <- if (length(cvar)) paste0(" + ", paste(cvar, collapse = " + ")) else ""
  f_m <- stats::as.formula(sprintf("%s ~ %s%s", mvar, avar, rhs))
  yleft <- if (!is.null(eventvar)) sprintf("survival::Surv(%s, %s)", yvar, eventvar) else yvar
  f_y <- stats::as.formula(sprintf("%s ~ %s + %s%s%s", yleft, avar, mvar,
                                   if (interaction) sprintf(" + %s:%s", avar, mvar) else "", rhs))
  if (!is.null(design)) {
    # survey_design.R sec 4.3: the suite-wide lonely-PSU setting, restored on exit
    old_lonely <- options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(old_lonely), add = TRUE)
  }
  fit_m <- if (!is.null(design)) survey::svyglm(f_m, design = design,
      family = if (identical(mreg, "logistic")) stats::quasibinomial() else stats::gaussian())
    else if (!is.null(weights)) { d$.ms_w <- weights
      stats::glm(f_m, data = d, weights = d$.ms_w,
                 family = if (identical(mreg, "logistic")) stats::quasibinomial() else stats::gaussian()) }
    else if (identical(mreg, "logistic")) stats::glm(f_m, data = d, family = stats::binomial())
    else stats::lm(f_m, data = d)
  # WP-D3 follow-up: the outcome-path rows (b, c_prime, a_x_m) use exactly the
  # same weighting / design object as the a-path above. Before, only the a-path
  # was weighted and the AGReMA path table mixed weighted and unweighted fits.
  # Quasi families, as for the a-path and fit_mediation_pkg(): a weighted
  # binomial/poisson fit must not read weights as counts. The unweighted route
  # (design and weights both NULL) and the Cox route are unchanged.
  y_quasi <- if (yreg %in% c("poisson", "negbin", "loglinear")) stats::quasipoisson() else stats::quasibinomial()
  y_fam <- if (identical(yreg, "linear")) stats::gaussian() else y_quasi
  fit_y <- if (!is.null(eventvar)) survival::coxph(f_y, data = d)
    else if (!is.null(design)) survey::svyglm(f_y, design = design, family = y_fam)
    else if (!is.null(weights)) { d$.ms_w <- weights
      stats::glm(f_y, data = d, weights = d$.ms_w, family = y_fam) }
    else if (identical(yreg, "linear")) stats::lm(f_y, data = d)
    else if (yreg %in% c("poisson", "negbin", "loglinear")) stats::glm(f_y, data = d, family = stats::poisson())
    else stats::glm(f_y, data = d, family = stats::binomial())
  z <- stats::qnorm(1 - alpha / 2)
  grab <- function(co, want, id, label) {
    if (!want %in% rownames(co)) return(NULL)
    est <- co[want, 1]; se <- co[want, 2]; p <- co[want, ncol(co)]
    data.frame(path = id, path_label = label, term = want, estimate = est, se = se,
               ci_low = est - z * se, ci_high = est + z * se, p_value = p, stringsAsFactors = FALSE)
  }
  mco <- stats::coef(summary(fit_m)); yco <- stats::coef(summary(fit_y))
  do.call(rbind, Filter(Negate(is.null), list(
    grab(mco, avar, "a", "Exposure -> mediator"),
    b_path_at(fit_y, avar, mvar, a_eval = a_eval, alpha = alpha),
    grab(yco, avar, "c_prime", "Exposure -> outcome (adjusted for mediator)"),
    if (interaction) grab(yco, paste0(avar, ":", mvar), "a_x_m", "Exposure x mediator") else NULL)))
}

#' Four-way decomposition (P1 sec 3.2): only CMAverse produces it.
four_way_table <- function(cm) {
  sdf <- summary(cm)$summarydf
  want <- c("ERcde", "ERintref", "ERintmed", "ERpnie",
            "ERcde(prop)", "ERintref(prop)", "ERintmed(prop)", "ERpnie(prop)")
  want <- want[want %in% rownames(sdf)]
  if (!length(want)) return(NULL)
  lbl <- c(ERcde = "Excess relative risk due to the controlled direct effect",
           ERintref = "Reference interaction",
           ERintmed = "Mediated interaction",
           ERpnie = "Pure indirect effect",
           `ERcde(prop)` = "Proportion attributable to the controlled direct effect",
           `ERintref(prop)` = "Proportion attributable to reference interaction",
           `ERintmed(prop)` = "Proportion attributable to mediated interaction",
           `ERpnie(prop)` = "Proportion attributable to the pure indirect effect")
  data.frame(component = want, description = unname(lbl[want]),
             estimate = sdf[want, 1], ci_low = sdf[want, 3], ci_high = sdf[want, 4],
             p_value = sdf[want, ncol(sdf)], stringsAsFactors = FALSE, row.names = NULL)
}

# ------------------------------------------------------- mediation package ---

#' mediation::mediate() route. This is the ONLY one of the three packages
#' that accepts weights at all (P1 sec 5.1), and it is the de-facto standard
#' in the NHANES literature this module serves -- but it decomposes on a
#' DIFFERENT SCALE from regmedint/CMAverse: P1 sec 3.3 measured PM = 0.394
#' here against 0.636 there on identical data, a factor of 1.62. That is not
#' a precision problem, so the two are never mixed in one set of output
#' (CM-14).
fit_mediation_pkg <- function(d, yvar, avar, mvar, cvar, yreg, mreg, alpha = 0.05,
                              sims = 1000, boot = FALSE, boot_ci_type = "perc",
                              weights = NULL, design = NULL, seed = NULL,
                              a0 = 0, a1 = 1, interaction = FALSE) {
  if (!requireNamespace("mediation", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: the mediation package is required for --engine mediation. install.packages('mediation', repos='https://cloud.r-project.org').",
         call. = FALSE)
  }
  rhs <- paste(c(avar, cvar), collapse = " + ")
  f_m <- stats::as.formula(sprintf("%s ~ %s", mvar, rhs))
  # B4 fix (defect: --engine mediation never fitted the exposure x mediator
  # term although outputs claimed it): when interaction = TRUE the outcome
  # model carries avar:mvar, which mediation::mediate() detects (INT = TRUE).
  # The result's `interaction` is still read back from md$INT so every label
  # follows the model that was actually fitted.
  f_y <- stats::as.formula(sprintf("%s ~ %s + %s%s%s", yvar, avar, mvar,
                                   if (isTRUE(interaction)) sprintf(" + %s:%s", avar, mvar) else "",
                                   if (length(cvar)) paste0(" + ", paste(cvar, collapse = " + ")) else ""))
  if (!is.null(design)) {
    old_lonely <- options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(old_lonely), add = TRUE)
    m_fit <- survey::svyglm(f_m, design = design,
                            family = if (identical(mreg, "logistic")) stats::quasibinomial() else stats::gaussian())
    y_fit <- survey::svyglm(f_y, design = design,
                            family = if (identical(yreg, "linear")) stats::gaussian() else stats::quasibinomial())
  } else if (!is.null(weights)) {
    d$.ms_w <- weights
    m_fit <- stats::glm(f_m, data = d, weights = d$.ms_w,
                        family = if (identical(mreg, "logistic")) stats::quasibinomial() else stats::gaussian())
    y_fit <- stats::glm(f_y, data = d, weights = d$.ms_w,
                        family = if (identical(yreg, "linear")) stats::gaussian() else stats::quasibinomial())
  } else {
    m_fit <- if (identical(mreg, "logistic"))
      stats::glm(f_m, data = d, family = stats::binomial()) else stats::lm(f_m, data = d)
    y_fit <- if (identical(yreg, "linear"))
      stats::lm(f_y, data = d) else stats::glm(f_y, data = d, family = stats::binomial())
  }
  assert_no_divergence(m_fit, "mediator")
  assert_no_divergence(y_fit, "outcome")
  if (!is.null(seed)) set.seed(seed)
  # control.value/treat.value default to 0 and 1, which for a continuous
  # exposure silently decomposes a one-unit contrast no matter what contrast
  # the run asked for -- the same failure the closed-form route guards
  # against with --a0/--a1.
  md <- mediation::mediate(m_fit, y_fit, treat = avar, mediator = mvar,
                           sims = sims, boot = boot, boot.ci.type = boot_ci_type,
                           conf.level = 1 - alpha,
                           control.value = a0, treat.value = a1)
  # ACME(control)/ACME(treated) are the mediation-package names for PNIE/TNIE;
  # ADE(control)/ADE(treated) for PNDE/TNDE. There is no counterfactual
  # estimand corresponding to the package's "(average)" rows -- they are a
  # convenience output of this package alone (P1 sec 3.3).
  mk <- function(q, est, ci, p) data.frame(quantity = q, est_raw = NA_real_, se = NA_real_,
                                           z = NA_real_, p_value = p, lo_raw = NA_real_,
                                           hi_raw = NA_real_, estimate = est,
                                           ci_low = ci[1], ci_high = ci[2], stringsAsFactors = FALSE)
  eff <- rbind(
    mk("pnie", md$d0, md$d0.ci, md$d0.p), mk("tnie", md$d1, md$d1.ci, md$d1.p),
    mk("pnde", md$z0, md$z0.ci, md$z0.p), mk("tnde", md$z1, md$z1.ci, md$z1.p),
    mk("te", md$tau.coef, md$tau.ci, md$tau.p),
    mk("nie_average", md$d.avg, md$d.avg.ci, md$d.avg.p),
    mk("nde_average", md$z.avg, md$z.avg.ci, md$z.avg.p),
    mk("pm", md$n.avg, md$n.avg.ci, md$n.avg.p))
  list(fit = md, m_fit = m_fit, y_fit = y_fit, effects = eff, path = NULL,
       # This framework decomposes on the outcome's own additive scale,
       # marginalised over the observed covariate distribution -- a risk
       # difference for a binary outcome, a mean difference otherwise. It is
       # NOT the ratio scale the closed-form route uses, which is why the two
       # give proportions mediated differing by a factor of 1.6.
       scale = list(effect_type = if (identical(yreg, "linear")) "mean_diff" else "prop_diff",
                    ratio = FALSE,
                    label = if (identical(yreg, "linear")) "mean difference" else "risk difference",
                    note = "Marginalised over the observed covariate distribution."),
       n = nrow(d), n_events = if (identical(yreg, "logistic")) as.integer(sum(d[[yvar]] == 1, na.rm = TRUE)) else NA_integer_,
       yvar = yvar, avar = avar, mvar = mvar, cvar = cvar, yreg = yreg, mreg = mreg,
       interaction = isTRUE(md$INT), alpha = alpha, engine = "mediation",
       estimator = if (isTRUE(boot))
         sprintf("a nonparametric bootstrap with %d resamples (%s intervals)", sims, boot_ci_type)
       else sprintf("a quasi-Bayesian Monte Carlo approximation with %d simulations", sims))
}

# ------------------------------------------------------------- PM guardrail --

#' P1 sec 4.3. Three tiers, all measured on real regmedint output:
#'   * total effect CI crosses the null  -> PM is NOT reported (measured
#'     PM = -5904.9% with a 95% CI of (-574%, +3386%) and no package warning)
#'   * sign(NIE) != sign(TE)             -> reported, but re-framed as
#'     suppression/masking, following the published convention (PMID 41027195)
#'   * |PM| > 1                          -> reported with the over-100% caveat
#' Returns list(report, status, reason, note).
pm_guard <- function(pm, pm_lo, pm_hi, te_est, te_lo, te_hi, nie_est, ratio, te_se = NA_real_) {
  null_v <- if (ratio) 1 else 0
  te_crosses <- is.finite(te_lo) && is.finite(te_hi) && (te_lo - null_v) * (te_hi - null_v) <= 0
  te_dir <- sign(te_est - null_v)
  nie_dir <- sign(nie_est - null_v)
  status <- "ok"; note <- NA_character_; report <- TRUE
  reason <- "The total effect was distinguishable from the null and the direct and indirect effects act in the same direction."
  if (te_crosses) {
    report <- FALSE; status <- "not_reported"
    reason <- "Proportion mediated is not reported because the total effect was not statistically distinguishable from the null."
    note <- reason
  } else if (is.finite(nie_dir) && is.finite(te_dir) && nie_dir != 0 && te_dir != 0 && nie_dir != te_dir) {
    status <- "suppression"
    note <- "Inconsistent (suppression) mediation: the indirect and direct effects act in opposite directions."
    reason <- note
  } else if (is.finite(pm) && abs(pm) > 1) {
    status <- "over_100"
    note <- "Proportion mediated exceeds 100%, indicating that the direct and indirect effects act in opposite directions or that the total effect is imprecisely estimated; the indirect effect itself should be the primary quantity interpreted."
    reason <- note
  }
  unstable <- is.finite(te_se) && te_se > 0 && abs(te_est - null_v) < 0.5 * te_se
  list(report = report, status = status, reason = reason, note = note, unstable_warning = unstable)
}

# ---------------------------------------------------------------- E-values ---

#' Outcome frequency, and the rare-outcome tier it lands in (P1 sec 4.5).
outcome_frequency <- function(d, yvar, yreg, eventvar = NULL) {
  p <- NA_real_; kind <- NA_character_
  if (!is.null(eventvar) && eventvar %in% names(d)) {
    p <- mean(d[[eventvar]] == 1, na.rm = TRUE); kind <- "event rate"
  } else if (identical(yreg, "logistic")) {
    p <- mean(d[[yvar]] == 1, na.rm = TRUE); kind <- "prevalence"
  }
  tier <- if (!is.finite(p)) "not_applicable" else if (p < 0.10) "rare" else if (p <= 0.15) "borderline" else "common"
  list(p = p, kind = kind, tier = tier)
}

#' E-value table for TE / NDE / NIE (P1 sec 6.3 layer 1 and layer 2).
#' `rare` is never guessed: evalues.OR()/evalues.HR() themselves refuse a
#' missing `rare=`, and P1 sec 6.1 measured the same OR of 1.4177 giving
#' E = 2.187 read as an RR versus E = 1.667 read as a non-rare OR -- a 31%
#' overstatement of robustness.
#' B2 fix (defect: linear-outcome E-value double-counted the exposure
#' contrast): r$estimate / r$se are ALREADY the effects for the a0 -> a1
#' contrast, so evalues.OLS() must be called with delta = 1. Passing
#' delta = a1 - a0 rescaled an already-rescaled effect (bmi 20 -> 35 gave a
#' TE E-value of 783,797,313 instead of ~6.9). `contrast` is kept only so
#' older callers do not break; it is deliberately ignored.
evalue_table <- function(res, rare, outcome_sd = NA_real_, contrast = NULL) {
  if (!requireNamespace("EValue", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: the EValue package is required for --evalue true. install.packages('EValue', repos='https://cloud.r-project.org').",
         call. = FALSE)
  }
  want <- c(te = "Total effect", pnde = "Natural direct effect", tnie = "Natural indirect effect")
  et <- res$scale$effect_type
  rows <- list()
  for (q in names(want)) {
    r <- eff_row(res, q)
    if (is.null(r)) next
    ev <- try({
      if (et == "OR") EValue::evalues.OR(r$estimate, lo = r$ci_low, hi = r$ci_high, rare = rare)
      else if (et == "HR") EValue::evalues.HR(r$estimate, lo = r$ci_low, hi = r$ci_high, rare = rare)
      else if (et %in% c("RR", "IRR")) EValue::evalues.RR(r$estimate, lo = r$ci_low, hi = r$ci_high)
      else if (et == "beta" && is.finite(outcome_sd) && is.finite(r$se))
        EValue::evalues.OLS(r$estimate, se = r$se, sd = outcome_sd, delta = 1)
      else NULL
    }, silent = TRUE)
    if (inherits(ev, "try-error") || is.null(ev)) next
    evr <- ev[rownames(ev) == "E-values", , drop = FALSE]
    ci_ev <- suppressWarnings(c(evr[1, "lower"], evr[1, "upper"]))
    ci_ev <- ci_ev[is.finite(ci_ev)]
    rows[[q]] <- data.frame(
      quantity = q, effect = unname(want[q]), effect_type = et,
      estimate = r$estimate, ci_low = r$ci_low, ci_high = r$ci_high,
      evalue_point = evr[1, "point"],
      evalue_ci = if (length(ci_ev)) ci_ev[1] else NA_real_,
      rare_outcome_assumed = if (et %in% c("OR", "HR")) rare else NA,
      approach = "VanderWeele & Ding E-value (PMID 28693043) on the reported scale",
      stringsAsFactors = FALSE)
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

#' Layer 3 (P1 sec 6.3): the mediational E-value of Smith & VanderWeele,
#' Epidemiology 2019;30:835-837 (PMID 31348008, DOI 10.1097/EDE.0000000000001064).
#' Neither CMAverse nor EValue implements it, so it is computed here.
#'
#' What is computed, stated precisely so nobody has to guess: the bias factor
#' has the standard form B = (RR_UY * RR_MU) / (RR_UY + RR_MU - 1), so the
#' minimum common strength that would explain away an effect of magnitude RR
#' is E = RR + sqrt(RR * (RR - 1)) (an estimate below the null is inverted
#' first). What Smith & VanderWeele contribute -- and what makes this the
#' MEDIATIONAL version rather than a re-run of the ordinary E-value -- is the
#' parameterisation of those two arms: per the paper's own abstract, the
#' method "describes the strength of the confounder-outcome relationship and
#' the approximate strength of the confounder-mediator relationship that,
#' together, would be required to explain away a direct or indirect effect."
#' It is an approximate bound (the paper's numerical search found it held in
#' over 99% of simulated scenarios), which is why the output labels it as
#' approximate rather than exact.
mediational_evalue <- function(rr) {
  if (!is.finite(rr) || rr <= 0) return(NA_real_)
  x <- if (rr < 1) 1 / rr else rr
  if (x <= 1) return(1)
  x + sqrt(x * (x - 1))
}

#' Convert a reported effect to the risk-ratio scale the E-value formula
#' assumes. Rare outcome: OR ~ RR / HR ~ RR. Non-rare: the square-root
#' approximations used by EValue::evalues.OR/HR.
to_rr_scale <- function(est, effect_type, rare) {
  if (!is.finite(est) || est <= 0) return(NA_real_)
  if (effect_type %in% c("RR", "IRR")) return(est)
  if (effect_type == "OR") return(if (isTRUE(rare)) est else sqrt(est))
  if (effect_type == "HR") return(if (isTRUE(rare)) est else (1 - 0.5^sqrt(est)) / (1 - 0.5^sqrt(1 / est)))
  NA_real_
}

mediational_evalue_table <- function(res, rare) {
  et <- res$scale$effect_type
  if (!et %in% c("OR", "HR", "RR", "IRR")) return(NULL)
  want <- c(pnde = "Natural direct effect", tnie = "Natural indirect effect")
  rows <- list()
  for (q in names(want)) {
    r <- eff_row(res, q); if (is.null(r)) next
    rr_est <- to_rr_scale(r$estimate, et, rare)
    lim <- if (is.finite(r$ci_low) && is.finite(r$ci_high)) {
      if (r$estimate >= 1) max(r$ci_low, .Machine$double.eps) else r$ci_high
    } else NA_real_
    rr_lim <- to_rr_scale(lim, et, rare)
    # B3 fix (defect: a CI crossing the null had its limit inverted by
    # mediational_evalue(), giving a CI E-value > 1): by the EValue
    # convention the CI-based E-value is 1 whenever the CI limit nearest the
    # null lies on the other side of (or on) the null from the estimate.
    ev_ci <- if (is.finite(rr_lim) && is.finite(rr_est) && (rr_lim - 1) * (rr_est - 1) <= 0) 1 else
      mediational_evalue(rr_lim)
    rows[[q]] <- data.frame(
      quantity = q, effect = unname(want[q]),
      estimate = r$estimate, ci_low = r$ci_low, ci_high = r$ci_high,
      rr_scale_estimate = rr_est,
      mediational_evalue_point = mediational_evalue(rr_est),
      mediational_evalue_ci = ev_ci,
      assumption_targeted = "No unmeasured mediator-outcome confounding",
      rare_outcome_assumed = rare,
      approach = "Approximate bound of Smith & VanderWeele (PMID 31348008); the two arms are the confounder-outcome and confounder-mediator associations",
      stringsAsFactors = FALSE)
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

# ------------------------------------------------------- legacy Baron-Kenny --

#' P1 sec 4.6: kept because "Baron and Kenny" / "Sobel test" still appears in
#' 369 PubMed titles/abstracts 2020-2025, and Chinese-language methodological
#' reviews that ask authors to stop using the causal-steps procedure
#' explicitly recommend the bootstrap test of the a*b product instead -- so
#' the default here is the bootstrap product test, with Sobel reported
#' alongside for readers who expect it. Supplementary material only; these
#' numbers never share a table with the counterfactual estimates.
legacy_baron_kenny <- function(d, yvar, avar, mvar, cvar, yreg, mreg,
                               nboot = 1000, alpha = 0.05, boot_ci_type = "perc", seed = NULL) {
  if (!requireNamespace("boot", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: the boot package is required for --legacy-baron-kenny.", call. = FALSE)
  }
  rhs <- if (length(cvar)) paste0(" + ", paste(cvar, collapse = " + ")) else ""
  f_c <- stats::as.formula(sprintf("%s ~ %s%s", yvar, avar, rhs))
  f_a <- stats::as.formula(sprintf("%s ~ %s%s", mvar, avar, rhs))
  f_cp <- stats::as.formula(sprintf("%s ~ %s + %s%s", yvar, avar, mvar, rhs))
  yfam <- if (identical(yreg, "linear")) NULL else stats::binomial()
  fit_y <- function(f, data) if (is.null(yfam)) stats::lm(f, data = data) else stats::glm(f, data = data, family = yfam)
  fit_m <- function(f, data) if (identical(mreg, "logistic")) stats::glm(f, data = data, family = stats::binomial()) else stats::lm(f, data = data)

  co_c <- stats::coef(summary(fit_y(f_c, d)))
  co_a <- stats::coef(summary(fit_m(f_a, d)))
  co_cp <- stats::coef(summary(fit_y(f_cp, d)))
  z <- stats::qnorm(1 - alpha / 2)
  get <- function(co, term) c(est = co[term, 1], se = co[term, 2], p = co[term, ncol(co)])
  cc <- get(co_c, avar); aa <- get(co_a, avar); bb <- get(co_cp, mvar); cp <- get(co_cp, avar)
  mk <- function(id, label, v) data.frame(path = id, description = label, estimate = v[["est"]],
                                          se = v[["se"]], ci_low = v[["est"]] - z * v[["se"]],
                                          ci_high = v[["est"]] + z * v[["se"]], p_value = v[["p"]],
                                          stringsAsFactors = FALSE)
  steps <- rbind(mk("c", "Total association of the exposure with the outcome", cc),
                 mk("a", "Association of the exposure with the mediator", aa),
                 mk("b", "Association of the mediator with the outcome, adjusted for the exposure", bb),
                 mk("c_prime", "Association of the exposure with the outcome, adjusted for the mediator", cp))
  sobel_z <- (aa[["est"]] * bb[["est"]]) /
    sqrt(bb[["est"]]^2 * aa[["se"]]^2 + aa[["est"]]^2 * bb[["se"]]^2)
  sobel_p <- 2 * stats::pnorm(-abs(sobel_z))
  if (!is.null(seed)) set.seed(seed)
  stat <- function(data, idx) {
    dd <- data[idx, , drop = FALSE]
    a <- stats::coef(fit_m(f_a, dd))[[avar]]
    b <- stats::coef(fit_y(f_cp, dd))[[mvar]]
    a * b
  }
  bt <- boot::boot(d, stat, R = nboot)
  ci_type <- if (identical(boot_ci_type, "bca")) "bca" else "perc"
  ci <- try(boot::boot.ci(bt, conf = 1 - alpha, type = ci_type), silent = TRUE)
  ab_lo <- NA_real_; ab_hi <- NA_real_
  if (!inherits(ci, "try-error") && !is.null(ci)) {
    v <- if (ci_type == "bca") ci$bca else ci$percent
    if (!is.null(v)) { ab_lo <- v[1, ncol(v) - 1]; ab_hi <- v[1, ncol(v)] }
  }
  list(steps = steps,
       product = data.frame(
         quantity = c("a*b (product of coefficients)", "Sobel test"),
         estimate = c(aa[["est"]] * bb[["est"]], sobel_z),
         ci_low = c(ab_lo, NA_real_), ci_high = c(ab_hi, NA_real_),
         p_value = c(NA_real_, sobel_p),
         method = c(sprintf("%s bootstrap, %d resamples", if (ci_type == "bca") "bias-corrected accelerated" else "percentile", nboot),
                    "Sobel first-order standard error"),
         stringsAsFactors = FALSE),
       nboot = nboot, ci_type = ci_type)
}
