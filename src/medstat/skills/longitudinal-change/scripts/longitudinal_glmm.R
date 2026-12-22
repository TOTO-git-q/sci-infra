# longitudinal_glmm.R -- the subject-specific (conditional) GLMM route of
# longitudinal-change, WP-N6. ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# Scope: --engine glmm with --outcome-type binary|count. A random-intercept
# (default) or random-intercept + random-time-slope GLMM fitted with
# lme4::glmer() (binomial / poisson, bobyqa, nAGQ = 1 by default), or, for a
# count outcome with --family nbinom2, with glmmTMB::glmmTMB(). The fit then
# funnels through lc_emm_and_tests() like every other engine: estimated
# marginal means and group x time contrasts are taken on the LINK scale and
# back-transformed (OR / IRR) by diff_effect_rows(); the omnibus interaction
# comes from emmeans::joint_tests() on the same model.
#
# Estimand: these are SUBJECT-SPECIFIC (conditional) effects -- a comparison
# between groups for subjects who share the same random effects. For a
# non-linear link they are NOT numerically interchangeable with the
# population-averaged (marginal) effects of --engine gee (the conditional OR is
# further from 1 than the marginal OR). The EMM table/figure therefore shows
# probabilities / rates for a subject whose random effects are zero.
#
# This file is sourced by run_longitudinal.R after longitudinal_core.R
# (needs %||%, .lc_stop, .lc_singular is NOT reused: the GLMM convergence
# judgement differs, see lc_glmm_assess()).

.LC_GLMM_NAGQ_MAX <- 25L

#' lc_pkg_present(): requireNamespace() with a test hook. The environment
#' variable MEDSTAT_SIMULATE_MISSING_PKG (comma-separated package names)
#' makes a package look absent, so the typed MS_MISSING_PACKAGE refusal can be
#' exercised on a machine where the package is installed.
lc_pkg_present <- function(pkg) {
  sim <- Sys.getenv("MEDSTAT_SIMULATE_MISSING_PKG", "")
  if (nzchar(sim) && pkg %in% trimws(strsplit(sim, ",", fixed = TRUE)[[1]])) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

#' lc_glmm_check_flags_non_glmm(): the glmm-only flags are refused loudly on any
#' other engine rather than silently ignored (a --nagq 15 that does nothing
#' reads as if it had been honoured).
lc_glmm_check_flags_non_glmm <- function(engine, random = NULL, nagq = NULL, offset = NULL, family = NULL) {
  bad <- c(if (!is.null(random)) "--random", if (!is.null(nagq)) "--nagq", if (!is.null(family)) "--family")
  if (length(bad)) {
    .lc_stop("MS_INVALID_PARAMETER", sprintf(
      "%s only apply(ies) to --engine glmm (the subject-specific GLMM route); --engine is '%s' here. Add --engine glmm, or drop the flag(s).",
      paste(bad, collapse = "/"), engine))
  }
  if (!is.null(offset)) {
    .lc_stop("MS_NOT_IMPLEMENTED", sprintf(
      "--offset is only implemented for --engine glmm (a Poisson / negative-binomial GLMM with a log-exposure offset); --engine is '%s' here, and its population-averaged route has no offset support in this engine version.",
      engine))
  }
  invisible(TRUE)
}

#' lc_glmm_validate(): normalise and validate every glmm flag BEFORE any model
#' is fitted (and before any scientific artifact is written).
lc_glmm_validate <- function(outcome_type, random = NULL, nagq = NULL, offset = NULL, family = NULL,
                             time_type = "factor", random_effects = NULL) {
  if (!outcome_type %in% c("binary", "count")) {
    .lc_stop("MS_INVALID_PARAMETER", sprintf(
      "--engine glmm is the subject-specific route for a BINARY or COUNT outcome; --outcome-type is '%s'. For a continuous outcome use --engine lmer (cohort) or --engine mmrm (trial) -- for a Gaussian model the conditional and marginal effects coincide.",
      outcome_type))
  }
  if (identical(time_type, "continuous")) {
    .lc_stop("MS_NOT_IMPLEMENTED", "--time-type continuous is not implemented for --engine glmm (visit is fitted as a factor so that group x time contrasts exist at every visit). A random time slope (--random slope) is available on factor-time fixed effects.")
  }
  # "auto" is the lmer default that spec_used.yaml always records, so a replayed
  # glmm spec carries it; only an explicit lmer choice is a mistake here.
  if (!is.null(random_effects) && !identical(random_effects, "auto")) {
    .lc_stop("MS_INVALID_PARAMETER", "--random-effects belongs to --engine lmer; for --engine glmm use --random intercept|slope.")
  }
  random <- random %||% "intercept"
  if (!random %in% c("intercept", "slope")) {
    .lc_stop("MS_INVALID_PARAMETER", sprintf("--random must be 'intercept' or 'slope', got '%s'.", random))
  }
  nagq_n <- 1L
  if (!is.null(nagq)) {
    v <- suppressWarnings(as.numeric(nagq))
    if (length(v) != 1 || is.na(v) || v != round(v) || v < 1 || v > .LC_GLMM_NAGQ_MAX) {
      .lc_stop("MS_INVALID_PARAMETER", sprintf("--nagq must be a whole number between 1 and %d, got '%s'.", .LC_GLMM_NAGQ_MAX, nagq))
    }
    nagq_n <- as.integer(v)
  }
  fam_default <- if (identical(outcome_type, "binary")) "binomial" else "poisson"
  fam_ok <- if (identical(outcome_type, "binary")) "binomial" else c("poisson", "nbinom2")
  family <- family %||% fam_default
  if (!family %in% fam_ok) {
    .lc_stop("MS_INVALID_PARAMETER", sprintf(
      "--family '%s' is not available for a %s outcome under --engine glmm (allowed: %s).",
      family, outcome_type, paste(fam_ok, collapse = ", ")))
  }
  if (nagq_n > 1L && identical(random, "slope")) {
    .lc_stop("MS_INVALID_PARAMETER", "--nagq > 1 needs a single scalar random effect (a random intercept only): lme4::glmer() cannot do adaptive Gauss-Hermite quadrature with a random slope. Use --random intercept, or leave --nagq at 1 (Laplace).")
  }
  if (nagq_n > 1L && identical(family, "nbinom2")) {
    .lc_stop("MS_INVALID_PARAMETER", "--nagq does not apply to --family nbinom2 (glmmTMB uses the Laplace approximation only).")
  }
  if (!is.null(offset) && identical(outcome_type, "binary")) {
    .lc_stop("MS_INVALID_PARAMETER", "--offset (log exposure) applies to a COUNT outcome only; a binary outcome has no exposure offset.")
  }
  if (identical(family, "nbinom2") && !lc_pkg_present("glmmTMB")) {
    .lc_stop("MS_MISSING_PACKAGE", "package 'glmmTMB' is required for --engine glmm --family nbinom2 (a negative-binomial GLMM). Install it with install.packages('glmmTMB'), or use the default Poisson GLMM (--family poisson). No analysis was run and no scientific output was written.")
  }
  list(random = random, nagq = nagq_n, offset = offset, family = family)
}

#' Reader-facing description of the family/link, used by Methods and the legend.
lc_glmm_family_label <- function(outcome_type, family) {
  if (identical(outcome_type, "binary")) return("binomial family with a logit link")
  if (identical(family, "nbinom2")) return("negative-binomial (type 2, variance mu + mu^2/theta) family with a log link")
  "Poisson family with a log link"
}

#' lc_glmm_assess(): the convergence / singularity judgement for a glmer or
#' glmmTMB fit.
#'  - converged: optimizer code 0, no lme4 convergence message, no captured
#'    warning about convergence / identifiability / Hessian. A "boundary
#'    (singular) fit" message is NOT non-convergence (it is reported by
#'    `singular`, rule LC-12).
#'  - singular: lme4::isSingular(tol = 1e-4) OR an estimated random-effect
#'    correlation with |r| > 0.99 (isSingular() misses -0.99995, P2 sec 7.7).
lc_glmm_assess <- function(m, fitter, msgs) {
  nonconv_pat <- "converge|unidentifiable|degenerate hessian|hessian|eigenvalue|gradient"
  if (identical(fitter, "glmer")) {
    conv <- tryCatch(m@optinfo$conv, error = function(e) NULL)
    opt_code <- suppressWarnings(as.numeric(conv$opt %||% 0))
    lme4_msgs <- as.character(conv$lme4$messages %||% character(0))
    lme4_msgs <- lme4_msgs[!grepl("singular", lme4_msgs, ignore.case = TRUE)]
    conv_txt <- c(lme4_msgs, msgs[grepl(nonconv_pat, msgs, ignore.case = TRUE)])
    converged <- (is.na(opt_code) || opt_code == 0) && !length(conv_txt)
    sing <- isTRUE(tryCatch(lme4::isSingular(m, tol = 1e-4), error = function(e) NA))
    vc <- tryCatch(as.data.frame(lme4::VarCorr(m)), error = function(e) NULL)
    sds <- if (!is.null(vc)) vc$sdcor[is.na(vc$var2) & !is.na(vc$var1) & vc$var1 != "Residual"] else numeric(0)
    corr <- if (!is.null(vc) && "var2" %in% names(vc)) vc$sdcor[!is.na(vc$var2)] else numeric(0)
    code_txt <- sprintf("optimizer code %s", format(opt_code))
  } else {
    conv_ok <- tryCatch(isTRUE(m$sdr$pdHess) && identical(as.integer(m$fit$convergence), 0L), error = function(e) FALSE)
    conv_txt <- c(if (!conv_ok) "glmmTMB: the Hessian is not positive definite or the optimizer did not report convergence",
                  msgs[grepl(nonconv_pat, msgs, ignore.case = TRUE)])
    converged <- conv_ok && !length(msgs[grepl(nonconv_pat, msgs, ignore.case = TRUE)])
    vcl <- tryCatch(glmmTMB::VarCorr(m)$cond, error = function(e) NULL)
    sds <- numeric(0); corr <- numeric(0)
    if (!is.null(vcl) && length(vcl)) {
      v1 <- vcl[[1]]
      sds <- as.numeric(attr(v1, "stddev"))
      cm <- attr(v1, "correlation")
      if (!is.null(cm) && length(cm) > 1) corr <- cm[lower.tri(cm)]
    }
    sing <- length(sds) > 0 && any(!is.finite(sds) | sds < 1e-4)
    code_txt <- sprintf("glmmTMB convergence code %s, pdHess %s",
                        format(tryCatch(m$fit$convergence, error = function(e) NA)),
                        format(tryCatch(m$sdr$pdHess, error = function(e) NA)))
  }
  high_corr <- length(corr) > 0 && any(abs(corr) > 0.99, na.rm = TRUE)
  list(converged = isTRUE(converged), conv_messages = unique(conv_txt),
       is_singular = isTRUE(sing), high_corr = isTRUE(high_corr),
       singular = isTRUE(sing) || isTRUE(high_corr),
       re_sd = sds, re_corr = corr, code_txt = code_txt)
}

#' lc_glmm_overdispersion(): Pearson chi-square / residual df of a Poisson
#' glmer fit (the GLMM-FAQ statistic; conditional Pearson residuals). NA when
#' the fit is not a Poisson glmer (a negative-binomial fit models the extra
#' variance itself).
lc_glmm_overdispersion <- function(m, fitter, family) {
  if (!identical(fitter, "glmer") || !identical(family, "poisson")) return(NA_real_)
  rp <- tryCatch(stats::residuals(m, type = "pearson"), error = function(e) NULL)
  rdf <- tryCatch(stats::df.residual(m), error = function(e) NA_real_)
  if (is.null(rp) || !is.finite(rdf) || rdf <= 0) return(NA_real_)
  sum(rp^2) / rdf
}

#' fit_glmm(): the subject-specific GLMM. `validated` is the list returned by
#' lc_glmm_validate(). Fixed effects mirror fit_gee()/fit_survey() exactly
#' (group * factor(time) [+ baseline] [+ covars]) so that a conditional and a
#' population-averaged fit of the same data differ in the estimand only.
fit_glmm <- function(prep, outcome_type, validated, covars = character(0)) {
  d <- prep$data
  k <- prep$k_time
  random <- validated$random
  if (identical(random, "slope") && k <= 2) {
    .lc_stop("MS_INVALID_RANDOM_EFFECTS", sprintf(
      "a random time slope needs at least 3 timepoints to be identifiable (2 points per subject cannot separate a subject-specific slope from a subject-specific intercept). K = %d here. Use --random intercept.", k))
  }
  y <- d[[prep$outcome]]
  if (identical(outcome_type, "binary")) {
    yy <- if (is.logical(y)) as.numeric(y) else suppressWarnings(as.numeric(as.character(y)))
    if (anyNA(yy) || !all(yy %in% c(0, 1))) {
      .lc_stop("MS_INVALID_PARAMETER", sprintf("--outcome '%s' must be coded 0/1 (or TRUE/FALSE) for --outcome-type binary under --engine glmm.", prep$outcome))
    }
    d[[prep$outcome]] <- yy
  } else {
    yy <- suppressWarnings(as.numeric(y))
    if (anyNA(yy) || any(yy < 0) || any(abs(yy - round(yy)) > 1e-8)) {
      .lc_stop("MS_INVALID_PARAMETER", sprintf("--outcome '%s' must be a non-negative whole-number count for --outcome-type count under --engine glmm.", prep$outcome))
    }
    d[[prep$outcome]] <- yy
  }
  off_term <- character(0)
  if (!is.null(validated$offset)) {
    if (!validated$offset %in% names(d)) .lc_stop("MS_MISSING_COLUMNS", validated$offset)
    ov <- suppressWarnings(as.numeric(d[[validated$offset]]))
    if (anyNA(ov) || any(ov <= 0)) {
      .lc_stop("MS_INVALID_PARAMETER", sprintf(
        "--offset '%s' must hold a strictly positive exposure (e.g. person-time) on every analysis row; the engine takes log() of it. Found %d missing/non-positive value(s).",
        validated$offset, sum(is.na(ov) | ov <= 0)))
    }
    d[[validated$offset]] <- ov
    off_term <- sprintf("offset(log(%s))", validated$offset)
  }
  # Random time slope on the follow-up time rescaled to [0, 1]: the correlated
  # (unstructured) intercept-slope model is invariant to a shift/rescale of the
  # slope variable, and the rescale keeps the optimizer well conditioned. Uses
  # the numeric time values when --time is numeric, else the visit index.
  if (identical(random, "slope")) {
    tn <- d$.lc_time_c
    if (is.null(tn) || anyNA(tn)) tn <- d$.lc_time_index
    d$.lc_time_s <- (tn - min(tn)) / (max(tn) - min(tn))
  }
  time_f <- sprintf("factor(%s)", prep$time)
  fixed <- c(sprintf("%s * %s", prep$group, time_f))
  if (!is.null(prep$baseline)) fixed <- c(fixed, prep$baseline)
  if (length(covars)) fixed <- c(fixed, covars)
  re_term <- if (identical(random, "slope")) sprintf("(1 + .lc_time_s | %s)", prep$subject) else sprintf("(1 | %s)", prep$subject)
  form <- stats::as.formula(paste(prep$outcome, "~", paste(c(fixed, off_term, re_term), collapse = " + ")))

  family <- validated$family
  fitter <- if (identical(family, "nbinom2")) "glmmTMB" else "glmer"
  nagq <- validated$nagq
  msgs <- character(0)
  collect <- list(
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { msgs <<- c(msgs, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
  fit <- tryCatch(
    withCallingHandlers({
      if (identical(fitter, "glmer")) {
        fam <- if (identical(outcome_type, "binary")) stats::binomial() else stats::poisson()
        lme4::glmer(form, data = d, family = fam, nAGQ = nagq,
                    control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
      } else {
        glmmTMB::glmmTMB(form, data = d, family = glmmTMB::nbinom2())
      }
    }, warning = collect$warning, message = collect$message),
    error = function(e) .lc_stop("MS_MODEL_FAILED", sprintf(
      "the %s GLMM fit failed outright (%s). Typical causes: complete separation of a binary outcome in a group x visit cell, a cell with no events, or too few subjects for the random-effects structure -- try --random intercept, drop --covars, or collapse sparse levels.",
      fitter, conditionMessage(e))))

  asm <- lc_glmm_assess(fit, fitter, msgs)
  od <- lc_glmm_overdispersion(fit, fitter, family)
  list(model = fit, engine = "glmm", fitter = fitter, family = family,
       outcome_type = outcome_type, random = random, nagq = nagq,
       offset = validated$offset, formula = form,
       time_type = "factor", re_structure = if (identical(random, "slope")) "glmm_intercept_slope" else "glmm_intercept",
       re_requested = random,
       converged = asm$converged, conv_messages = asm$conv_messages,
       singular = asm$singular, is_singular = asm$is_singular, high_corr = asm$high_corr,
       re_sd = asm$re_sd, re_corr = asm$re_corr, code_txt = asm$code_txt,
       overdispersion = od, fallback_log = unique(msgs),
       # emmeans: an offset is evaluated at 0 (log 1), i.e. rates are reported
       # per ONE unit of the exposure variable; group ratios are unaffected.
       emm_args = if (!is.null(validated$offset)) list(offset = 0) else list())
}
