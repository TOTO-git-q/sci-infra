# rcs_core.R -- Restricted cubic spline engine for epidemiological regression.
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
# Loaded by run_rcs.R; every function here is side-effect free except the plotters.
#
# Design follows Discacciati et al., Int J Epidemiol 2025;54(4):dyaf088 and its
# companion code (github.com/andreabellavia/RCSplines): fit with plain
# glm/coxph/lm, then form the log-ratio curve as an explicit contrast against a
# referent value. That keeps weights, robust SE and survey designs usable, which
# rms::Predict() does not.

suppressPackageStartupMessages({
  library(Hmisc)
  library(survival)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ---------------------------------------------------------------- basis ----

# Harrell's default knot percentiles. Hardcoded so the numbers can be reported
# in Methods without re-deriving them, and so a caller can see what they got.
HARRELL_PCT <- list(
  "3" = c(10, 50, 90),
  "4" = c(5, 35, 65, 95),
  "5" = c(5, 27.5, 50, 72.5, 95),
  "6" = c(5, 23, 41, 59, 77, 95),
  "7" = c(2.5, 18.33, 34.17, 50, 65.83, 81.67, 97.5)
)

rcs_knots <- function(x, nk = 4, knots = NULL) {
  x <- x[is.finite(x)]
  if (!is.null(knots)) return(sort(unique(as.numeric(knots))))
  k <- as.numeric(Hmisc::rcspline.eval(x, nk = nk, knots.only = TRUE))
  if (length(unique(k)) < nk) {
    stop(sprintf(paste0("RCS_KNOT_COLLAPSE: %d distinct knots requested but the exposure has too many ties ",
                        "to place them (got %d distinct). Use fewer knots or supply --knot-values."),
                 nk, length(unique(k))))
  }
  sort(k)
}

# Basis WITHOUT the linear term is never what we want here: the first column is
# x itself, so coefficient 1 is the linear part and 2..(k-1) are the nonlinear
# parts. That split is exactly what the two P values test.
rcs_basis <- function(x, knots) {
  b <- Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE)
  b <- as.matrix(b)
  colnames(b) <- paste0("rcs_", seq_len(ncol(b)))
  b
}

# --------------------------------------------------------------- testing ----

# Joint Wald test on a block of coefficients. Equivalent to aod::wald.test but
# without the dependency.
wald_block <- function(b, V, idx, ddf = Inf) {
  bb <- b[idx]
  VV <- V[idx, idx, drop = FALSE]
  inv <- tryCatch(solve(VV), error = function(e) MASS::ginv(VV))
  chisq <- as.numeric(t(bb) %*% inv %*% bb)
  df <- length(idx)
  # Under a complex survey design the residual degrees of freedom are roughly
  # (PSUs - strata), often only tens. Referring the statistic to a chi-square
  # (ddf = Inf) then understates the P value; survey's own regTermTest uses an F.
  p <- if (is.finite(ddf) && ddf > 0) {
    stats::pf(chisq / df, df1 = df, df2 = ddf, lower.tail = FALSE)
  } else {
    stats::pchisq(chisq, df, lower.tail = FALSE)
  }
  list(chisq = chisq, df = df, ddf = ddf, p = p)
}

# Row and event counts as the model actually used them.
.fitted_n <- function(fit, fallback) {
  n <- tryCatch({
    if (!is.null(fit[["n"]])) fit[["n"]][1]   # [[ ]] : `$` partial-matches (glm has no $n -> matched $null.deviance)
    else if (!is.null(stats::nobs(fit))) stats::nobs(fit)
    else fallback
  }, error = function(e) fallback)
  if (is.null(n) || !is.finite(n)) fallback else as.integer(n)
}
.fitted_events <- function(fit, model, d, outcome) {
  if (model == "cox") {
    ne <- tryCatch(fit$nevent, error = function(e) NULL)
    if (!is.null(ne) && is.finite(ne)) return(as.integer(ne))
    y <- tryCatch(fit$y, error = function(e) NULL)
    if (!is.null(y)) return(as.integer(sum(y[, ncol(y)] == 1, na.rm = TRUE)))
  }
  if (model == "logistic") {
    yv <- d[[outcome]]
    if (is.factor(yv))  return(as.integer(sum(as.integer(yv) == 2L, na.rm = TRUE)))
    if (is.logical(yv)) return(as.integer(sum(yv, na.rm = TRUE)))
    return(as.integer(sum(yv == max(yv, na.rm = TRUE), na.rm = TRUE)))
  }
  NA_integer_
}

fmt_p <- function(p, eps = 1e-3) {
  if (is.null(p) || is.na(p)) return("NA")
  if (p < eps) return(sprintf("<%s", format(eps, scientific = FALSE)))
  sprintf("%.3f", p)
}

# Dependency-free fingerprint of the fitted specification and exact
# complete-case row set.  This is provenance only: it does not participate in
# estimation and therefore cannot change an estimate or a default.
rcs_model_spec_hash <- function(obj) {
  knot_text <- format(as.numeric(obj$knots), digits = 17, scientific = TRUE,
                      trim = TRUE)
  key <- paste(c(
    obj$exposure, obj$outcome, obj$model, obj$time %||% "",
    sort(as.character(obj$covars)), knot_text,
    obj$weights_col %||% "", as.character(isTRUE(obj$robust)),
    as.character(isTRUE(obj$quasi)), as.character(isTRUE(obj$survey)),
    obj$svy_strata %||% "", obj$svy_psu %||% "",
    as.character(isTRUE(obj$has_offset)),
    paste(as.integer(obj$complete_case_index), collapse = ",")
  ), collapse = "|")
  bytes <- as.integer(charToRaw(enc2utf8(key)))
  modulus <- 2147483647
  hash <- 84696351
  for (byte in bytes) {
    hash <- bitwXor(as.integer(hash), as.integer(byte))
    hash <- (hash * 16777619) %% modulus
  }
  sprintf("%08x", as.integer(hash))
}

# ---------------------------------------------------------------- fitting ----

# Returns everything downstream code needs: the fit, the knots, the indices of
# the spline coefficients inside coef(), and both P values.
fit_rcs <- function(data, exposure, outcome, model = c("cox", "logistic", "linear", "poisson"),
                    time = NULL, covars = character(0), nk = 4, knot_values = NULL,
                    weights = NULL, robust = FALSE, offset = NULL, family = NULL,
                    svy_strata = NULL, svy_psu = NULL, svy_nest = TRUE) {
  model <- match.arg(model)
  quasi <- identical(family, "quasipoisson") || identical(family, "quasibinomial")
  # Any weight column routes through the survey package. Feeding raw sampling
  # weights (hundreds to thousands) to a bare glm makes IRLS diverge - a
  # validation run produced coefficients of order 1e14 and a draft full of "Inf"
  # while still exiting 0 - whereas svyglm normalises them and returns
  # design-based standard errors. Without strata/PSU this is simply ids = ~1.
  # For true frequency weights (aggregated rows), expand the rows instead.
  use_survey <- !is.null(weights)
  if (use_survey && !requireNamespace("survey", quietly = TRUE)) {
    stop(paste0("RCS_MISSING_PACKAGE: --weights needs the survey package ",
                "(install.packages('survey')); a bare glm cannot be trusted with sampling weights."))
  }

  needed <- unique(c(exposure, outcome, time, covars, weights, offset, svy_strata, svy_psu))
  needed <- needed[!is.na(needed) & nzchar(needed)]
  miss <- setdiff(needed, names(data))
  if (length(miss)) stop(sprintf("RCS_MISSING_COLUMNS: %s", paste(miss, collapse = ", ")))

  cc <- stats::complete.cases(data[, needed, drop = FALSE])
  d <- data[cc, , drop = FALSE]
  if (nrow(d) < 50) stop(sprintf("RCS_TOO_FEW_ROWS: %d complete cases; need at least 50.", nrow(d)))

  x <- as.numeric(d[[exposure]])
  if (!all(is.finite(x))) stop("RCS_NONNUMERIC_EXPOSURE: exposure must be numeric and finite.")
  if (length(unique(x)) < 10) {
    warning(sprintf("Exposure has only %d distinct values; splines are meant for continuous covariates.",
                    length(unique(x))))
  }

  knots <- rcs_knots(x, nk = nk, knots = knot_values)
  nk <- length(knots)
  B <- rcs_basis(x, knots)
  spline_names <- colnames(B)
  # Drop any basis columns left over from a previous fit on the same frame.
  # Without this, cbind() creates duplicate names and the model formula silently
  # resolves each rcs_j to the FIRST (stale) column, so a refit with a different
  # knot count would be estimated on the old basis.
  d <- d[, setdiff(names(d), spline_names), drop = FALSE]
  d <- cbind(d, as.data.frame(B))

  rhs <- paste(c(spline_names, covars), collapse = " + ")
  # glm()/coxph() evaluate `weights` and `offset` inside `data` first, so a local
  # variable named wt is shadowed by any column of the same name - and `wt` is a
  # very common column name. Copy into reserved names that cannot collide.
  d[[".rcs_wt"]] <- if (!is.null(weights)) d[[weights]] else NULL
  d[[".rcs_off"]] <- if (!is.null(offset)) d[[offset]] else NULL
  has_wt <- !is.null(weights); has_off <- !is.null(offset)

  # Complex survey path. NHANES-style analyses that weight the main regression
  # but not the spline curve end up reporting a figure from a different model
  # than the one in the tables, which is the single most common defect in this
  # literature. Keep them on the same design.
  if (use_survey) {
    # Build the design from the FULL data, then reach the complete cases as a
    # domain via subset(). Deleting incomplete rows before svydesign() discards
    # the stratum/PSU bookkeeping of the removed records; when missingness
    # clusters within PSUs (instrument failures, lab batches), the rebuilt
    # design mis-states the SE by tens of percent in a direction that depends on
    # the lonely-PSU setting. Rows lacking the design variables themselves can
    # belong to no design and are excluded up front.
    svy_ok <- stats::complete.cases(data[, unique(c(weights, svy_strata, svy_psu)), drop = FALSE])
    dfull <- data[svy_ok, setdiff(names(data), spline_names), drop = FALSE]
    Bfull <- matrix(NA_real_, nrow(dfull), length(spline_names),
                    dimnames = list(NULL, spline_names))
    Bfull[cc[svy_ok], ] <- B
    dfull <- cbind(dfull, as.data.frame(Bfull))
    dfull[[".rcs_cc"]] <- cc[svy_ok]
    des_full <- survey::svydesign(
      ids     = if (is.null(svy_psu))    ~1 else stats::as.formula(paste0("~", svy_psu)),
      strata  = if (is.null(svy_strata)) NULL else stats::as.formula(paste0("~", svy_strata)),
      weights = stats::as.formula(paste0("~", weights)),
      nest    = svy_nest, data = dfull)
    des <- subset(des_full, .rcs_cc)
    # A stratum with a single PSU in the raw design would otherwise abort every
    # variance computation; centring it on the sample mean is the conventional
    # recovery. (Complete-case filtering can no longer create such strata: the
    # excluded rows stay in the design's bookkeeping through subset() above.)
    old_lonely <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = "adjust")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    if (model == "cox") {
      if (is.null(time)) stop("RCS_MISSING_TIME: --time is required for a Cox model.")
      form  <- stats::as.formula(sprintf("Surv(%s, %s) ~ %s", time, outcome, rhs))
      form0 <- stats::as.formula(sprintf("Surv(%s, %s) ~ %s", time, outcome,
                                         paste(c(spline_names[1], covars), collapse = " + ")))
      fit  <- survey::svycoxph(form,  design = des)
      fit0 <- survey::svycoxph(form0, design = des)
    } else {
      fam <- switch(model, logistic = stats::quasibinomial(), poisson = stats::quasipoisson(),
                    linear = stats::gaussian())
      form  <- stats::as.formula(sprintf("%s ~ %s", outcome, rhs))
      form0 <- stats::as.formula(sprintf("%s ~ %s", outcome,
                                         paste(c(spline_names[1], covars), collapse = " + ")))
      fit  <- survey::svyglm(form,  design = des, family = fam)
      fit0 <- survey::svyglm(form0, design = des, family = fam)
    }
  } else if (model == "cox") {
    if (is.null(time)) stop("RCS_MISSING_TIME: --time is required for a Cox model.")
    form <- stats::as.formula(sprintf("Surv(%s, %s) ~ %s", time, outcome, rhs))
    form0 <- stats::as.formula(sprintf("Surv(%s, %s) ~ %s", time, outcome,
                                       paste(c(spline_names[1], covars), collapse = " + ")))
    fit  <- survival::coxph(form,  data = d, robust = robust, x = TRUE, y = TRUE)
    fit0 <- survival::coxph(form0, data = d, robust = robust, x = TRUE, y = TRUE)
  } else {
    fam <- if (quasi) {
      switch(model, poisson = stats::quasipoisson(), logistic = stats::quasibinomial(),
             stop("RCS_INVALID_PARAMETER: --family quasipoisson/quasibinomial applies to poisson or logistic models only."))
    } else {
      switch(model, logistic = stats::binomial(), poisson = stats::poisson(), linear = stats::gaussian())
    }
    off_txt <- if (has_off) " + offset(.rcs_off)" else ""
    form  <- stats::as.formula(sprintf("%s ~ %s%s", outcome, rhs, off_txt))
    form0 <- stats::as.formula(sprintf("%s ~ %s%s", outcome,
                                       paste(c(spline_names[1], covars), collapse = " + "), off_txt))
    fit  <- stats::glm(form,  data = d, family = fam)
    fit0 <- stats::glm(form0, data = d, family = fam)
  }

  # A diverged fit must not reach the draft text as "Inf (95% CI Inf-Inf)".
  if (inherits(fit, "glm") && isFALSE(fit$converged)) {
    stop(paste0("RCS_MODEL_DID_NOT_CONVERGE: the model failed to converge. Common causes are complete ",
                "separation, an outcome that is not 0/1, or extreme covariate scaling. Check the outcome ",
                "coding and consider fewer knots."))
  }
  if (!all(is.finite(stats::coef(fit)))) {
    stop("RCS_NONFINITE_ESTIMATES: the fit produced non-finite coefficients; results would be meaningless.")
  }

  b <- stats::coef(fit)
  V <- stats::vcov(fit)

  # coxph honours robust= itself. glm does not, so asking for a sandwich estimator
  # on a glm used to be silently ignored while the drafted Methods still claimed
  # one had been used. Either deliver it or refuse.
  robust_applied <- FALSE
  if (robust && !use_survey && model != "cox") {
    if (requireNamespace("sandwich", quietly = TRUE)) {
      V <- sandwich::vcovHC(fit, type = "HC0"); robust_applied <- TRUE
    } else {
      stop(paste0("RCS_MISSING_PACKAGE: --robust on a ", model, " model needs the sandwich package ",
                  "(install.packages('sandwich')). Re-run without --robust, or use --weights with ",
                  "--svy-strata/--svy-psu for a design-based variance."))
    }
  } else if (robust && model == "cox") {
    robust_applied <- TRUE
  }

  sp_idx <- match(spline_names, names(b))
  if (anyNA(sp_idx)) {
    stop("RCS_RANK_DEFICIENT: some spline terms were dropped by the model fit, usually because the exposure is too sparse between knots. Try fewer knots.")
  }

  # Two different questions, two different coefficient blocks. Overall = is there
  # any association at all; nonlinearity = does it depart from a straight line.
  ddf <- if (use_survey) tryCatch(survey::degf(des), error = function(e) Inf) else Inf
  p_overall <- wald_block(b, V, sp_idx, ddf = ddf)
  p_nl_wald <- if (nk > 2) wald_block(b, V, sp_idx[-1], ddf = ddf) else list(chisq = NA, df = 0, ddf = ddf, p = NA)

  # LRT is what most applied papers report for nonlinearity. It is unavailable
  # under weighting, robust SE, or a quasi-likelihood family, where the likelihood
  # is not a real likelihood.
  lrt_ok <- !has_wt && !robust_applied && !use_survey && !quasi
  p_nl_lrt <- list(chisq = NA_real_, df = NA_integer_, p = NA_real_)
  if (lrt_ok && nk > 2) {
    ll1 <- as.numeric(stats::logLik(fit)); ll0 <- as.numeric(stats::logLik(fit0))
    chisq <- 2 * (ll1 - ll0); dfd <- nk - 2
    p_nl_lrt <- list(chisq = chisq, df = dfd, p = pchisq(chisq, dfd, lower.tail = FALSE))
  }

  list(fit = fit, fit_linear = fit0, data = d, data_full = data, x = x,
       exposure = exposure, outcome = outcome,
       time = time, covars = covars, model = model, knots = knots, nk = nk,
       spline_names = spline_names, sp_idx = sp_idx, b = b, V = V,
       weights_col = weights, robust = robust_applied, survey = use_survey, design_df = ddf,
       # The analysis design (full-data design subset to complete cases); its
       # rows align one-to-one with $data. NULL outside the survey path.
       design = if (use_survey) des else NULL,
       quasi = quasi, has_offset = has_off,
       svy_strata = svy_strata, svy_psu = svy_psu,
       complete_case_index = which(cc),
       n_dropped = nrow(data) - .fitted_n(fit, nrow(d)),
       # Take n and the event count from the FITTED model, not the data frame.
       # With the survival convention of 1 = censored / 2 = event, counting
       # `== 1` returns the censored rows while Surv() silently drops others, so
       # the drafted Methods claimed 25 events for a model that used 161.
       n = .fitted_n(fit, nrow(d)),
       n_events = .fitted_events(fit, model, d, outcome),
       p_overall = p_overall, p_nonlinear_wald = p_nl_wald, p_nonlinear_lrt = p_nl_lrt,
       # AIC has no meaning for a pseudo-likelihood fit under a survey design.
       aic = if (use_survey) NA_real_ else tryCatch(stats::AIC(fit), error = function(e) NA_real_),
       knots_auto = is.null(knot_values),
       # Report the nominal Harrell percentiles when the knots came from them.
       # Recomputing empirically returns things like 5.001 because of ties, and a
       # Methods section that says "the 5.001th percentile" looks like an error.
       knot_pct = if (is.null(knot_values) && !is.null(HARRELL_PCT[[as.character(nk)]])) {
         HARRELL_PCT[[as.character(nk)]]
       } else {
         round(sapply(knots, function(v) 100 * mean(x <= v)), 1)
       })
}

# ------------------------------------------------- reference distribution --

# R6 fix (audit): under a survey design the curve, point-contrast and threshold
# intervals/P values used qnorm/pnorm while P-overall/P-nonlinear (wald_block)
# referred to F(df, design df). With only tens of design degrees of freedom the
# normal reference gives intervals that are too narrow and P values that are
# too small, and the two halves of one results table disagreed. In survey mode
# every single-coefficient interval and P now uses t(design df); otherwise the
# normal reference is unchanged.
.rcs_ref_df <- function(obj) {
  ddf <- suppressWarnings(as.numeric(obj$design_df))
  if (isTRUE(obj$survey) && length(ddf) == 1L && is.finite(ddf) && ddf > 0) ddf else Inf
}
.rcs_crit <- function(obj, conf = 0.95) {
  df <- .rcs_ref_df(obj)
  if (is.finite(df)) stats::qt(1 - (1 - conf) / 2, df) else stats::qnorm(1 - (1 - conf) / 2)
}
.rcs_p2 <- function(obj, stat) {
  df <- .rcs_ref_df(obj)
  if (is.finite(df)) 2 * stats::pt(-abs(stat), df) else 2 * stats::pnorm(-abs(stat))
}

# ------------------------------------------------------------ curve data ----

# log-ratio(x) = [B(x) - B(ref)]' beta, Var = L V L'. Because the referent row is
# subtracted, the CI is exactly zero at the referent -- that is the construction
# the IJE paper asks for, not a numerical accident.
rcs_curve <- function(obj, ref = NULL, grid_n = 300, trunc = c(0.01, 0.99), conf = 0.95) {
  x <- obj$x
  lo <- unname(stats::quantile(x, trunc[1], na.rm = TRUE))
  hi <- unname(stats::quantile(x, trunc[2], na.rm = TRUE))
  grid <- seq(lo, hi, length.out = grid_n)
  ref <- ref %||% stats::median(x, na.rm = TRUE)

  Bg <- rcs_basis(grid, obj$knots)
  Br <- rcs_basis(ref,  obj$knots)
  L  <- sweep(Bg, 2, as.numeric(Br), FUN = "-")

  bb <- obj$b[obj$sp_idx]
  VV <- obj$V[obj$sp_idx, obj$sp_idx, drop = FALSE]
  est <- as.numeric(L %*% bb)
  se  <- sqrt(pmax(0, rowSums((L %*% VV) * L)))
  z <- .rcs_crit(obj, conf)  # R6: t(design df) under a survey design

  ratio <- obj$model != "linear"
  out <- data.frame(x = grid, log_est = est, se = se,
                    log_lower = est - z * se, log_upper = est + z * se)
  if (ratio) {
    out$estimate <- exp(out$log_est); out$lower <- exp(out$log_lower); out$upper <- exp(out$log_upper)
  } else {
    out$estimate <- out$log_est; out$lower <- out$log_lower; out$upper <- out$log_upper
  }
  attr(out, "ref") <- ref
  attr(out, "ratio") <- ratio
  attr(out, "trunc_range") <- c(lo, hi)
  attr(out, "effect_label") <- switch(obj$model,
    cox = "Hazard ratio", logistic = "Odds ratio", poisson = "Rate ratio", linear = "Mean difference")
  out
}

# Absolute scale. Ratios answer "compared with the referent"; absolute risk
# answers "what happens to a person", and reviewers increasingly ask for both.
rcs_absolute <- function(obj, at = NULL, times = NULL, grid_n = 200,
                         trunc = c(0.01, 0.99), conf = 0.95) {
  x <- obj$x
  lo <- unname(stats::quantile(x, trunc[1], na.rm = TRUE))
  hi <- unname(stats::quantile(x, trunc[2], na.rm = TRUE))
  grid <- seq(lo, hi, length.out = grid_n)
  d <- obj$data
  z <- .rcs_crit(obj, conf)  # R6: t(design df) under a survey design

  # Hold covariates at a typical person: mean for numeric, modal level otherwise.
  nd <- as.data.frame(rcs_basis(grid, obj$knots))
  for (cv in obj$covars) {
    v <- d[[cv]]
    nd[[cv]] <- if (is.numeric(v)) {
      if (!is.null(at) && !is.null(at[[cv]])) at[[cv]] else mean(v, na.rm = TRUE)
    } else {
      lv <- names(sort(table(v), decreasing = TRUE))[1]
      if (!is.null(at) && !is.null(at[[cv]])) at[[cv]] else factor(lv, levels = levels(factor(v)))
    }
  }

  if (obj$model == "cox") {
    if (is.null(times)) stop("RCS_MISSING_TIMES: absolute risk from a Cox model needs --risk-times.")
    if (isTRUE(obj$survey)) {
      stop(paste0("RCS_UNSUPPORTED: survey has no survfit method for svycoxph, so a design-based ",
                  "absolute-risk curve cannot be produced here. Report the weighted HR curve, and if ",
                  "absolute risk is needed use a design-based direct-standardisation approach ",
                  "(e.g. svyby over predicted risks) or an unweighted sensitivity analysis, stating which."))
    }
    sf <- survival::survfit(obj$fit, newdata = nd, se.fit = TRUE, conf.type = "log-log", conf.int = conf)
    sm <- summary(sf, times = times, extend = TRUE)
    res <- do.call(rbind, lapply(seq_along(times), function(i) {
      idx <- i
      data.frame(time = times[i], x = grid,
                 estimate = 1 - as.numeric(sm$surv[idx, ]),
                 # 1 - S is decreasing in S, so the risk lower bound comes from the
                 # survival UPPER bound. The companion code mislabels this; do not copy it.
                 lower = 1 - as.numeric(sm$upper[idx, ]),
                 upper = 1 - as.numeric(sm$lower[idx, ]))
    }))
    attr(res, "scale") <- "Event probability"
    res
  } else {
    pr <- stats::predict(obj$fit, newdata = nd, type = "link", se.fit = TRUE)
    # svyglm returns a svystat object; glm returns a list with $fit/$se.fit.
    if (inherits(pr, "svystat")) {
      pfit <- as.numeric(pr); pse <- as.numeric(survey::SE(pr))
    } else {
      pfit <- as.numeric(pr$fit); pse <- as.numeric(pr$se.fit)
    }
    linkinv <- stats::family(obj$fit)$linkinv
    res <- data.frame(x = grid,
                      estimate = linkinv(pfit),
                      lower = linkinv(pfit - z * pse),
                      upper = linkinv(pfit + z * pse))
    # Any monotone-decreasing link would flip these; be defensive rather than clever.
    flip <- res$lower > res$upper
    if (any(flip)) { tmp <- res$lower[flip]; res$lower[flip] <- res$upper[flip]; res$upper[flip] <- tmp }
    attr(res, "scale") <- if (obj$model == "logistic") "Predicted probability" else "Predicted mean"
    res
  }
}

# ----------------------------------------------------------- shape logic ----

# Naming a curve "U-shaped" is a claim, so derive it from the fitted values
# rather than from eyeballing, and record the evidence used.
classify_shape <- function(curve, p_nonlinear, alpha = 0.05, ratio = TRUE) {
  x <- curve$x; y <- curve$log_est
  n <- length(x)
  inner <- x >= stats::quantile(x, .15) & x <= stats::quantile(x, .85)
  ref_level <- 0  # log scale: 0 == no difference from referent

  if (is.na(p_nonlinear) || p_nonlinear >= alpha) {
    slope <- stats::coef(stats::lm(y ~ x))[2]
    return(list(shape = "linear",
                label = if (slope >= 0) "linear (positive)" else "linear (inverse)",
                evidence = sprintf("P-nonlinear = %s (>= %.2f); fitted curve treated as a straight line.",
                                   fmt_p(p_nonlinear), alpha),
                nadir = NA_real_, peak = NA_real_))
  }

  i_min <- which.min(y); i_max <- which.max(y)
  min_interior <- inner[i_min]; max_interior <- inner[i_max]
  span <- diff(range(y))
  # Depth of the interior extremum relative to the ends, on the log scale.
  end_rise_min <- min(y[1], y[n]) - y[i_min]
  end_drop_max <- y[i_max] - max(y[1], y[n])
  meaningful <- 0.15 * span

  if (min_interior && end_rise_min > meaningful && (y[1] - y[i_min]) > 0.4 * span * 0.5 &&
      (y[n] - y[i_min]) > 0.4 * span * 0.5) {
    shape <- "U-shaped"
  } else if (max_interior && end_drop_max > meaningful &&
             (y[i_max] - y[1]) > 0.2 * span && (y[i_max] - y[n]) > 0.2 * span) {
    shape <- "inverted U-shaped"
  } else {
    # Monotone-ish: compare the average slope of the two halves.
    h <- floor(n / 2)
    s1 <- (y[h] - y[1]) / (x[h] - x[1])
    s2 <- (y[n] - y[h]) / (x[n] - x[h])
    rising <- (y[n] - y[1]) >= 0
    flatten <- abs(s2) < 0.35 * abs(s1)
    steepen <- abs(s2) > 2.5 * abs(s1)
    shape <- if (flatten) {
      if (rising) "L-shaped (saturation)" else "inverse L-shaped (saturation)"
    } else if (steepen) {
      if (rising) "J-shaped" else "inverse J-shaped"
    } else if (min_interior && end_rise_min > 0) "U-shaped (shallow)"
    else if (rising) "monotonic increasing (non-linear)" else "monotonic decreasing (non-linear)"
  }

  list(shape = shape, label = shape,
       evidence = sprintf(paste0("P-nonlinear = %s; extremum of the fitted curve at x = %.3g ",
                                 "(%s); half-slopes %.4g vs %.4g on the log scale."),
                          fmt_p(p_nonlinear),
                          if (grepl("inverted", shape)) x[i_max] else x[i_min],
                          if (min_interior || max_interior) "interior" else "boundary",
                          (y[floor(n/2)] - y[1]) / (x[floor(n/2)] - x[1]),
                          (y[n] - y[floor(n/2)]) / (x[n] - x[floor(n/2)])),
       nadir = x[i_min], peak = x[i_max],
       nadir_value = if (ratio) exp(y[i_min]) else y[i_min],
       peak_value  = if (ratio) exp(y[i_max]) else y[i_max])
}

# ------------------------------------------------- threshold / two-piece ----

# Continuous piecewise-linear ("broken stick"): y ~ x + (x-c)+ . The hinge
# coefficient IS the change in slope, so its CI and P value are exactly the
# "effect difference" row that threshold tables report.
# The piecewise models must be estimated under the SAME design as the spline
# model. Fitting them with a bare glm while the main analysis is survey-weighted
# produced an inflection-point interval 46 times too narrow in validation.
.rcs_design <- function(obj, d) {
  # Reuse the design fit_rcs() built (full data subset to complete cases): its
  # rows align one-to-one with obj$data, so swapping in d's columns keeps the
  # full design's stratum/PSU bookkeeping. Rebuilding from d alone would
  # reintroduce the filter-then-svydesign defect. The bootstrap resamples rows
  # and clears obj$design to reach the rebuild below instead.
  if (!is.null(obj$design) && nrow(d) == nrow(obj$design$variables)) {
    des <- obj$design
    des$variables <- d
    return(des)
  }
  survey::svydesign(
    ids     = if (is.null(obj$svy_psu))    ~1 else stats::as.formula(paste0("~", obj$svy_psu)),
    strata  = if (is.null(obj$svy_strata)) NULL else stats::as.formula(paste0("~", obj$svy_strata)),
    weights = ~.rcs_wt, nest = TRUE, data = d)
}

.fit_rhs <- function(obj, d, rhs) {
  if (isTRUE(obj$survey)) {
    des <- .rcs_design(obj, d)
    if (obj$model == "cox") {
      survey::svycoxph(stats::as.formula(sprintf("Surv(%s, %s) ~ %s", obj$time, obj$outcome, rhs)),
                       design = des)
    } else {
      fam <- switch(obj$model, logistic = stats::quasibinomial(), poisson = stats::quasipoisson(),
                    linear = stats::gaussian())
      survey::svyglm(stats::as.formula(sprintf("%s ~ %s", obj$outcome, rhs)), design = des, family = fam)
    }
  } else if (obj$model == "cox") {
    survival::coxph(stats::as.formula(sprintf("Surv(%s, %s) ~ %s", obj$time, obj$outcome, rhs)),
                    data = d, robust = obj$robust)
  } else {
    fam <- if (isTRUE(obj$quasi)) {
      switch(obj$model, poisson = stats::quasipoisson(), logistic = stats::quasibinomial(),
             stats::gaussian())
    } else {
      switch(obj$model, logistic = stats::binomial(), poisson = stats::poisson(),
             linear = stats::gaussian())
    }
    off_txt <- if (isTRUE(obj$has_offset)) " + offset(.rcs_off)" else ""
    f <- stats::glm(stats::as.formula(sprintf("%s ~ %s%s", obj$outcome, rhs, off_txt)),
                    data = d, family = fam)
    # Match the primary fit's variance estimator, or the threshold intervals come
    # out narrower than every other interval in the paper.
    if (isTRUE(obj$robust) && requireNamespace("sandwich", quietly = TRUE)) {
      attr(f, ".rcs_robust_V") <- sandwich::vcovHC(f, type = "HC0")
    }
    f
  }
}

# vcov() that honours the robust attribute stamped on by .fit_rhs().
.rcs_vcov <- function(f) {
  rv <- attr(f, ".rcs_robust_V")
  if (!is.null(rv)) rv else stats::vcov(f)
}

.fit_piecewise <- function(obj, cut) {
  d <- obj$data
  d$.x <- obj$x
  d$.hinge <- pmax(obj$x - cut, 0)
  .fit_rhs(obj, d, paste(c(".x", ".hinge", obj$covars), collapse = " + "))
}

.fit_single_line <- function(obj) {
  d <- obj$data; d$.x <- obj$x
  .fit_rhs(obj, d, paste(c(".x", obj$covars), collapse = " + "))
}

.loglik <- function(f) as.numeric(stats::logLik(f))

# Objective for the cut-point scan. logLik() is undefined for svycoxph and
# meaningless for quasi-likelihood svyglm, which silently made every candidate
# score -Inf and aborted the whole threshold analysis. Under a design, scan on
# the design-based Wald statistic of the hinge term instead: it is maximised at
# the same place a likelihood would be, and it is valid for the design.
.scan_score <- function(obj, f) {
  if (!isTRUE(obj$survey)) {
    v <- tryCatch(.loglik(f), error = function(e) NA_real_)
    if (is.finite(v)) return(v)
  }
  pl <- tryCatch(f$loglik[length(f$loglik)], error = function(e) NA_real_)
  if (is.finite(pl) && !isTRUE(obj$survey)) return(pl)
  b <- tryCatch(stats::coef(f), error = function(e) NULL)
  V <- tryCatch(stats::vcov(f), error = function(e) NULL)
  if (is.null(b) || is.null(V)) return(-Inf)
  i <- match(".hinge", names(b))
  if (is.na(i)) return(-Inf)
  st <- abs(b[i] / sqrt(V[i, i]))
  if (is.finite(st)) as.numeric(st) else -Inf
}

# Everything the threshold row reports GIVEN a cut-point: the two segment
# slopes, their difference, the single-line comparator, and the LRT against it.
# Factored out of threshold_analysis() so the same estimates can be recomputed
# at a cut-point that did not come from the grid scan -- see
# threshold_refit_at_cut(). Before this existed, a caller that changed the
# reported cut left slope1/slope2/effect_difference describing a DIFFERENT
# break-point than the one printed beside them.
.threshold_estimates <- function(obj, cut, conf = 0.95) {
  f2 <- .fit_piecewise(obj, cut)
  f1 <- .fit_single_line(obj)
  b <- stats::coef(f2); V <- .rcs_vcov(f2)
  i_x <- match(".x", names(b)); i_h <- match(".hinge", names(b))

  # R6: the piecewise refits use the same design as the spline fit, so they
  # share its design df; t(design df) under a survey design, normal otherwise.
  z <- .rcs_crit(obj, conf)
  s1 <- b[i_x]; se1 <- sqrt(V[i_x, i_x])
  s2 <- b[i_x] + b[i_h]; se2 <- sqrt(V[i_x, i_x] + V[i_h, i_h] + 2 * V[i_x, i_h])
  sd_ <- b[i_h]; se_d <- sqrt(V[i_h, i_h])

  # The cut-point was chosen from the data, so this LRT is anti-conservative.
  # Report it because the field expects it; flag it in the write-up. Under a
  # survey design there is no real likelihood, so the LRT is not merely optimistic
  # but undefined - the design-based Wald test on the hinge coefficient (the
  # effect-difference row) is the valid substitute.
  if (isTRUE(obj$survey)) {
    lrt_chisq <- NA_real_; lrt_p <- NA_real_
  } else {
    lrt_chisq <- 2 * (.loglik(f2) - .loglik(f1))
    lrt_p <- pchisq(lrt_chisq, df = 1, lower.tail = FALSE)
  }

  bcoef <- stats::coef(f1)
  i_s <- match(".x", names(bcoef))
  Vs <- .rcs_vcov(f1)
  s_all <- bcoef[i_s]; se_all <- sqrt(Vs[i_s, i_s])

  ratio <- obj$model != "linear"
  tf <- function(e, se) {
    v <- c(est = e, lo = e - z * se, hi = e + z * se)
    if (ratio) exp(v) else v
  }

  list(single = tf(s_all, se_all),
       single_p = .rcs_p2(obj, s_all / se_all),
       slope1 = tf(s1, se1), slope1_p = .rcs_p2(obj, s1 / se1),
       slope2 = tf(s2, se2), slope2_p = .rcs_p2(obj, s2 / se2),
       diff   = tf(sd_, se_d), diff_p = .rcs_p2(obj, sd_ / se_d),
       lrt_chisq = lrt_chisq, lrt_p = lrt_p, ratio = ratio)
}

# Move the reported cut-point to `cut` and rebuild every quantity that depends
# on it, so one threshold row never mixes two estimands. The grid scan's own
# products (ll_profile, grid_cut, cut_at_search_edge) are carried through
# unchanged: they stay as the audit trail for how the search behaved, they are
# what RC-09 reads, and they are no longer the reported estimate.
# Returns NULL rather than a half-updated list if the refit fails, so a caller
# can keep the original coherent row instead of publishing slopes from one
# cut-point beside another cut-point.
threshold_refit_at_cut <- function(obj, thr, cut, conf = 0.95) {
  if (!is.finite(cut) || cut <= min(obj$x, na.rm = TRUE) || cut >= max(obj$x, na.rm = TRUE)) return(NULL)
  est <- tryCatch(.threshold_estimates(obj, cut, conf = conf), error = function(e) NULL)
  if (is.null(est) || !all(is.finite(c(est$slope1, est$slope2, est$diff)))) return(NULL)
  thr[names(est)] <- est
  thr$cut <- unname(cut)
  thr
}

threshold_analysis <- function(obj, search = c(0.10, 0.90), n_candidates = 100,
                               boot = 0, conf = 0.95, seed = 20250813) {
  x <- obj$x
  cand <- unique(stats::quantile(x, seq(search[1], search[2], length.out = n_candidates), na.rm = TRUE))
  cand <- cand[cand > min(x) & cand < max(x)]

  # "Recursive algorithm maximizing the log-likelihood" in the literature is
  # exactly this scan; doing it explicitly makes the claim auditable.
  ll <- vapply(cand, function(cc) tryCatch(.scan_score(obj, .fit_piecewise(obj, cc)),
                                           error = function(e) -Inf), numeric(1))
  if (all(!is.finite(ll))) stop("RCS_THRESHOLD_FAILED: no candidate cut-point produced a convergent model.")
  i_best <- which.max(ll)
  cut <- unname(cand[i_best])

  # An argmax sitting on the first or last candidate means the scan wanted to
  # keep going and the [P10, P90] window stopped it: the "maximiser" is a
  # boundary value, not an interior optimum, and it is systematically biased
  # toward the window edge. Flagged rather than silently reported.
  cut_at_search_edge <- length(cand) > 1 && (i_best == 1L || i_best == length(cand))

  est <- .threshold_estimates(obj, cut, conf = conf)

  boot_ci <- c(NA_real_, NA_real_)
  if (boot > 0) {
    set.seed(seed)
    d0 <- obj$data
    cuts <- rep(NA_real_, boot)
    for (i in seq_len(boot)) {
      idx <- sample.int(nrow(d0), nrow(d0), replace = TRUE)
      o2 <- obj; o2$data <- d0[idx, , drop = FALSE]; o2$x <- obj$x[idx]
      o2$design <- NULL  # resampled rows no longer line up with the stored design
      lli <- vapply(cand, function(cc) tryCatch(.scan_score(o2, .fit_piecewise(o2, cc)),
                                                error = function(e) -Inf), numeric(1))
      if (any(is.finite(lli))) cuts[i] <- cand[which.max(lli)]
    }
    cuts <- cuts[is.finite(cuts)]
    if (length(cuts) >= 20) boot_ci <- unname(stats::quantile(cuts, c((1 - conf) / 2, 1 - (1 - conf) / 2)))
    attr(boot_ci, "n_ok") <- length(cuts)
  }
  ci_source <- if (all(is.finite(boot_ci))) "bootstrap" else "none"

  c(list(cut = cut, cut_ci = boot_ci, ci_source = ci_source, n_boot = boot,
         # grid_cut is the scan's own answer, kept even when the reported cut
         # later moves to segmented's psi (run_rcs.R, --boot 0 path): it is the
         # audit artefact behind cut_at_search_edge and ll_profile.
         grid_cut = cut, cut_at_search_edge = cut_at_search_edge,
         search_lo = unname(min(cand)), search_hi = unname(max(cand))),
    est,
    list(ll_profile = data.frame(cut = cand, loglik = ll)))
}

# ------------------------------------------------------ knot sensitivity ----

# The paper treats this as a normal part of the analysis, not an extra, because
# a shape that only appears at one knot count is not a finding.
# The applied literature expects a verdict sentence ("sensitivity analyses
# confirmed the association was robust"), not a bare AIC column left for the
# reader to interpret. Derive it from a pre-specified, auditable rule instead
# of writing the adjective by hand each time: robust when the AIC range across
# knot counts is small in either an absolute (<=2, the conventional
# "practically indistinguishable" cutoff) or a relative (<1% of the smallest
# AIC) sense.
knot_sensitivity_verdict <- function(tbl, aic_delta = 2, aic_pct = 0.01) {
  if (is.null(tbl) || !nrow(tbl) || !all(is.finite(tbl$AIC))) {
    return(list(verdict = NA_character_, aic_range = NA_real_, aic_range_pct = NA_real_))
  }
  rng <- diff(range(tbl$AIC))
  pct <- if (min(abs(tbl$AIC)) > 0) rng / min(abs(tbl$AIC)) else NA_real_
  robust <- (is.finite(rng) && rng <= aic_delta) || (is.finite(pct) && pct < aic_pct)
  list(verdict = if (isTRUE(robust)) "robust" else "sensitive",
       aic_range = rng, aic_range_pct = pct)
}

knot_sensitivity <- function(obj, nks = 3:7, ref = NULL, trunc = c(0.01, 0.99)) {
  # Refit from the ORIGINAL full-row frame (fit_rcs redoes the complete-case
  # split, and the survey path needs the excluded rows to build its design),
  # WITHOUT the primary fit's basis columns; see the note in fit_rcs(). Passing
  # obj$data directly produced curves that diverged by tens of units at the
  # boundary and an AIC table that argued against robustness that was in fact
  # present.
  full <- if (is.null(obj$data_full)) obj$data else obj$data_full
  clean <- full[, setdiff(names(full), obj$spline_names), drop = FALSE]
  base_args <- list(data = clean, exposure = obj$exposure, outcome = obj$outcome,
                    model = obj$model, time = obj$time, covars = obj$covars,
                    weights = obj$weights_col, robust = obj$robust,
                    svy_strata = obj$svy_strata, svy_psu = obj$svy_psu)
  rows <- list(); curves <- list()
  for (k in nks) {
    o <- tryCatch(do.call(fit_rcs, c(base_args, list(nk = k))), error = function(e) NULL)
    if (is.null(o)) next
    cv <- rcs_curve(o, ref = ref, trunc = trunc)
    cv$nk <- k
    curves[[as.character(k)]] <- cv
    pnl <- if (is.na(o$p_nonlinear_lrt$p)) o$p_nonlinear_wald$p else o$p_nonlinear_lrt$p
    rows[[as.character(k)]] <- data.frame(
      n_knots = k,
      knot_percentiles = paste(sub("\\.0$", "", sprintf("%.1f", o$knot_pct)), collapse = "/"),
      knot_values = paste(sprintf("%.4g", o$knots), collapse = "/"),
      AIC = round(o$aic, 1),
      p_overall = fmt_p(o$p_overall$p),
      p_nonlinear = fmt_p(pnl),
      stringsAsFactors = FALSE)
  }
  tbl <- do.call(rbind, rows)
  vd <- knot_sensitivity_verdict(tbl)
  list(table = tbl, curves = do.call(rbind, curves),
       verdict = vd$verdict, aic_range = vd$aic_range, aic_range_pct = vd$aic_range_pct)
}

# ------------------------------------------------------------- reporting ----

# Percent phrasing is a known error source in the literature (papers write
# "decreased by 35% (HR 1.35)"). Derive the direction from the estimate.
pct_phrase <- function(ratio_est) {
  if (!is.finite(ratio_est)) return("NA")
  if (ratio_est < 1) sprintf("%.0f%% lower", (1 - ratio_est) * 100)
  else sprintf("%.0f%% higher", (ratio_est - 1) * 100)
}

fmt_eff <- function(v, digits = 2) sprintf("%.*f (%.*f-%.*f)", digits, v[1], digits, v[2], digits, v[3])

# ------------------------------------------------------- point contrasts ----

# A figure is the estimate, but reviewers still ask "what is the effect size?".
# These are the defensible single numbers: named percentiles versus the referent,
# plus the interquartile-range contrast Harrell recommends.
#
# exposure_label is presentation only (falls back to the raw column name) and
# only changes the "comparison" text column, never the numbers.
point_contrasts <- function(obj, ref = NULL, at = NULL, percentiles = c(10, 25, 75, 90),
                            conf = 0.95, exposure_label = NULL) {
  x <- obj$x
  ref <- ref %||% stats::median(x, na.rm = TRUE)
  exposure_label <- exposure_label %||% obj$exposure
  at_mode <- !is.null(at)
  pts <- if (at_mode) {
    data.frame(label = sprintf("%.4g", at), value = as.numeric(at),
               kind = "value", stringsAsFactors = FALSE)
  } else {
    data.frame(label = sprintf("P%s", percentiles),
               value = as.numeric(stats::quantile(x, percentiles / 100, na.rm = TRUE)),
               kind = "percentile", stringsAsFactors = FALSE)
  }
  iqr <- as.numeric(stats::quantile(x, c(.25, .75), na.rm = TRUE))

  bb <- obj$b[obj$sp_idx]; VV <- obj$V[obj$sp_idx, obj$sp_idx, drop = FALSE]
  z <- .rcs_crit(obj, conf)  # R6: t(design df) under a survey design
  contrast_one <- function(a, b0) {
    L <- rcs_basis(a, obj$knots) - rcs_basis(b0, obj$knots)
    e <- as.numeric(L %*% bb); s <- sqrt(as.numeric(L %*% VV %*% t(L)))
    c(est = e, se = s, lo = e - z * s, hi = e + z * s, p = .rcs_p2(obj, e / s))
  }
  rows <- lapply(seq_len(nrow(pts)), function(i) contrast_one(pts$value[i], ref))
  out <- as.data.frame(do.call(rbind, rows))
  # --contrast-at used to set label == value (both sprintf("%.4g", at)), so the
  # comparison text printed the same number twice with no name attached ("20
  # (20) vs referent (28.9)"). Lead with the exposure label instead so the
  # number appears exactly once. The default percentile path is unaffected --
  # "P10 (22.28)" was never a duplicate.
  comp <- if (at_mode) {
    sprintf("%s %s vs referent (%.4g)", exposure_label, pts$label, ref)
  } else {
    sprintf("%s (%.4g) vs referent (%.4g)", pts$label, pts$value, ref)
  }
  out <- cbind(comparison = comp, label = pts$label, value = pts$value,
              kind = pts$kind, out, stringsAsFactors = FALSE)

  iqr_row <- contrast_one(iqr[2], iqr[1])
  out <- rbind(out, cbind(comparison = sprintf("IQR contrast: %s %.4g vs %.4g", exposure_label, iqr[2], iqr[1]),
                          label = "IQR", value = iqr[2], kind = "iqr",
                          as.data.frame(t(iqr_row)), stringsAsFactors = FALSE))

  ratio <- obj$model != "linear"
  if (ratio) {
    out$estimate <- exp(out$est); out$lower <- exp(out$lo); out$upper <- exp(out$hi)
  } else {
    out$estimate <- out$est; out$lower <- out$lo; out$upper <- out$hi
  }
  out$p_value <- out$p
  out <- out[, c("comparison", "label", "value", "kind", "estimate", "lower", "upper", "p_value")]
  # Attributes set before this final subsetting do not survive `[.data.frame`
  # (verified: a data.frame's custom attributes are dropped by column
  # selection), so they must be attached to the object actually returned.
  attr(out, "ratio") <- ratio
  attr(out, "ref") <- ref
  attr(out, "at_mode") <- at_mode
  attr(out, "exposure_label") <- exposure_label
  out
}

# ------------------------------------------------------------ diagnostics ----

# Events per parameter and the proportional-hazards check are the two questions
# a Cox+spline paper is asked almost every time. Compute them up front so the
# write-up can answer before being asked.
rcs_diagnostics <- function(obj) {
  n_par <- length(obj$b)
  denom <- if (obj$model %in% c("cox", "logistic")) obj$n_events else obj$n
  epp <- denom / n_par
  out <- list(n = obj$n, n_events = obj$n_events, n_dropped = obj$n_dropped,
              n_parameters = n_par, events_per_parameter = epp,
              epp_ok = is.finite(epp) && epp >= 15,
              skewness = local({
                z <- (obj$x - mean(obj$x)) / stats::sd(obj$x); mean(z^3)
              }),
              tail_ratio = unname(stats::quantile(obj$x, .99) / stats::median(obj$x)),
              ph_global_p = NA_real_, ph_spline_p = NA_real_,
              dispersion = NA_real_)
  # Count models are routinely overdispersed, and model-based Poisson SEs are then
  # far too small: on one validation dataset the dispersion was 7.1, the SEs were
  # 2.7x too narrow, and a completely spurious "significant U-shape" resulted.
  if (obj$model == "poisson" && !isTRUE(obj$survey)) {
    disp <- tryCatch({
      pr <- stats::residuals(obj$fit, type = "pearson")
      sum(pr^2, na.rm = TRUE) / stats::df.residual(obj$fit)
    }, error = function(e) NA_real_)
    out$dispersion <- disp
  }
  # cox.zph() on a svycoxph fit returns numbers that look valid but are not, and
  # they were being written into the drafted Methods as a conclusion.
  if (obj$model == "cox" && !isTRUE(obj$survey)) {
    zp <- tryCatch(survival::cox.zph(obj$fit), error = function(e) NULL)
    if (!is.null(zp)) {
      tb <- zp$table
      out$ph_global_p <- unname(tb["GLOBAL", "p"])
      sp <- intersect(rownames(tb), obj$spline_names)
      if (length(sp)) out$ph_spline_p <- min(tb[sp, "p"], na.rm = TRUE)
    }
  }
  out
}

# Davies (1987) two-sided upper bound for the maximum of the standardised
# hinge process, exactly as segmented::davies.test (daviesGLM) computes it:
#   p = 2 * (pnorm(-M) + V * exp(-M^2/2) / sqrt(8*pi)),
#   M = max|t|, V = total variation of the SIGNED t process.
# R7 fix (audit): the previous inline fallback added V*exp(-M^2/2)*sqrt(2/pi),
# twice the correct two-sided term 2*V*exp(-M^2/2)/sqrt(8*pi) = V*exp(..)/sqrt(2*pi),
# and computed V on |t|, which hides sign changes of the process. Exposed as a
# function so the smoke test can check it against segmented on a glm.
.davies_p_two_sided <- function(stats_t) {
  stats_t <- as.numeric(stats_t)
  stats_t <- stats_t[is.finite(stats_t)]
  if (!length(stats_t)) return(NA_real_)
  M <- max(abs(stats_t))
  Vtot <- sum(abs(diff(stats_t)))
  min(1, 2 * (stats::pnorm(-M) + Vtot * exp(-M^2 / 2) / sqrt(8 * pi)))
}

# Davies test for a change in slope. The naive LRT after searching for the
# cut-point is anti-conservative because the cut-point is not identified under
# the null; Davies gives a P value that accounts for the search.
davies_threshold_test <- function(obj, search = c(0.10, 0.90), k = 20) {
  if (!requireNamespace("segmented", quietly = TRUE)) return(list(p = NA_real_, note = "segmented not installed"))
  if (isTRUE(obj$survey)) {
    return(list(p = NA_real_, note = paste0(
      "Not computed: the Davies test has no design-based form, and running it unweighted would ",
      "describe a different population from the rest of the analysis.")))
  }
  d <- obj$data; d$.x <- obj$x
  rhs <- paste(c(".x", obj$covars), collapse = " + ")
  base <- tryCatch({
    if (obj$model == "cox") {
      survival::coxph(stats::as.formula(sprintf("Surv(%s, %s) ~ %s", obj$time, obj$outcome, rhs)), data = d)
    } else {
      fam <- switch(obj$model, logistic = stats::binomial(), poisson = stats::poisson(), linear = stats::gaussian())
      stats::glm(stats::as.formula(sprintf("%s ~ %s", obj$outcome, rhs)), data = d, family = fam)
    }
  }, error = function(e) NULL)
  if (is.null(base)) return(list(p = NA_real_, note = "base model failed"))
  rng <- unname(stats::quantile(obj$x, search, na.rm = TRUE))
  # davies.test has no coxph method. Reproduce it on the same partial-likelihood
  # scale: scan candidate cut-points, take the largest |t| for the hinge term,
  # and apply Davies' (1987) upper bound for the maximum of a Gaussian process,
  # which is the correction the naive LRT is missing.
  dt <- tryCatch(segmented::davies.test(base, seg.Z = ~.x, k = k, alternative = "two.sided"),
                 error = function(e) NULL)
  if (is.null(dt)) {
    cand <- unique(stats::quantile(obj$x, seq(search[1], search[2], length.out = k), na.rm = TRUE))
    stats_t <- vapply(cand, function(cc) {
      f <- tryCatch(.fit_piecewise(obj, cc), error = function(e) NULL)
      if (is.null(f)) return(NA_real_)
      b <- stats::coef(f); V <- stats::vcov(f); i <- match(".hinge", names(b))
      if (is.na(i)) return(NA_real_)
      # R7: keep the SIGNED statistic; V is the total variation of the signed
      # process (segmented::davies.test), not of |t|.
      as.numeric(b[i] / sqrt(V[i, i]))
    }, numeric(1))
    stats_t <- stats_t[is.finite(stats_t)]
    if (!length(stats_t)) return(list(p = NA_real_, note = "davies approximation failed"))
    M <- max(abs(stats_t))
    p_adj <- .davies_p_two_sided(stats_t)
    return(list(p = p_adj, statistic = M, best_at = NA_real_,
                note = "Davies upper bound computed directly (segmented has no coxph method)."))
  }
  list(p = unname(dt$p.value), statistic = unname(dt$statistic),
       best_at = tryCatch(unname(dt$estimate[1]), error = function(e) NA_real_),
       note = "Davies test: P for the existence of a change in slope, adjusted for the unknown cut-point.")
}

# segmented() gives a model-based CI for the break-point that is much cheaper
# than the bootstrap and is what most reviewers will recognise.
#
# `seed` is not optional in practice. segmented()'s default control has
# n.boot = 10 bootstrap restarts, which draw from the R RNG; without a seed set
# immediately before the call, the same data gave a slightly different psi and a
# slightly different CI on every run, and nothing downstream could reproduce the
# interval it was quoting. Defaults to the engine-wide seed so a caller that
# forgets to plumb --seed still gets a deterministic answer.
segmented_breakpoint <- function(obj, psi_start = NULL, seed = 20250813) {
  if (!requireNamespace("segmented", quietly = TRUE)) return(NULL)
  # segmented() ignores the survey design; an unweighted break-point CI beside a
  # weighted point estimate is worse than no CI at all. Use --boot instead, which
  # resamples the dataset the engine actually fitted.
  if (isTRUE(obj$survey)) return(NULL)
  d <- obj$data; d$.x <- obj$x
  rhs <- paste(c(".x", obj$covars), collapse = " + ")
  base <- tryCatch({
    if (obj$model == "cox") {
      survival::coxph(stats::as.formula(sprintf("Surv(%s, %s) ~ %s", obj$time, obj$outcome, rhs)), data = d)
    } else {
      fam <- switch(obj$model, logistic = stats::binomial(), poisson = stats::poisson(), linear = stats::gaussian())
      stats::glm(stats::as.formula(sprintf("%s ~ %s", obj$outcome, rhs)), data = d, family = fam)
    }
  }, error = function(e) NULL)
  if (is.null(base)) return(NULL)
  psi <- psi_start %||% unname(stats::median(obj$x, na.rm = TRUE))
  if (is.finite(seed)) set.seed(as.integer(seed))
  sg <- tryCatch(segmented::segmented(base, seg.Z = ~.x, psi = psi), error = function(e) NULL)
  if (is.null(sg) || is.null(sg$psi)) return(NULL)
  ci <- tryCatch(segmented::confint.segmented(sg)[1, ], error = function(e) rep(NA_real_, 3))
  list(psi = unname(sg$psi[1, "Est."]), se = unname(sg$psi[1, "St.Err"]),
       ci = unname(c(ci[2], ci[3])))
}
