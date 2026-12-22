# gam_core.R -- penalised thin-plate spline engine (mgcv) for `run_rcs.R --engine gam`.
# ASCII only on purpose (see rcs_core.R). Estimation only: prose, tables and figures
# live in gam_report.R, the driver in gam_run.R. Sourced lazily by run_rcs.R, so a
# machine without mgcv still runs the default restricted-cubic-spline engine.
#
# Design: the exposure enters as s(x, bs = "tp", k = K) fitted by REML with mgcv::gam().
# The curve is a contrast against the SAME reference value the rcs engine uses,
# built from the linear-predictor matrix (type = "lpmatrix") so that the band is
# exactly zero-width at the reference, as in rcs_curve(). Shape classification is
# NOT re-implemented here: classify_shape() from rcs_core.R is called on the
# predicted curve.

# ------------------------------------------------------------- refusals ----

.gam_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)

gam_require_mgcv <- function() {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    .gam_stop("MS_MISSING_PACKAGE",
              paste0("--engine gam needs the mgcv package (install.packages('mgcv')). No result was written. ",
                     "The default engine (--engine rcs) does not need it."))
  }
  invisible(TRUE)
}

# Everything that can be refused from the command line alone, BEFORE the output
# directory exists, so a refusal never leaves a scientific artefact behind.
gam_preflight <- function(opt) {
  if (!is.null(opt[["weights"]]) || !is.null(opt[["svy-strata"]]) || !is.null(opt[["svy-psu"]])) {
    .gam_stop("MS_NOT_IMPLEMENTED",
              paste0("--engine gam has no design-based variance. mgcv::gam() with sampling weights is a weighted ",
                     "penalised fit, not a survey estimate: its standard errors ignore strata and clustering. ",
                     "Drop --weights/--svy-strata/--svy-psu, or use the default --engine rcs, which fits ",
                     "survey::svyglm / svycoxph under the full design."))
  }
  if (!is.null(opt[["robust"]])) {
    .gam_stop("MS_NOT_IMPLEMENTED",
              "--robust (sandwich / robust Cox variance) is not available with --engine gam; use --engine rcs.")
  }
  if (!is.null(opt[["family"]])) {
    .gam_stop("MS_NOT_IMPLEMENTED",
              paste0("--family ", opt[["family"]], " is not available with --engine gam (the smooth is fitted with ",
                     "the model's standard family); use --engine rcs for quasi-likelihood fits."))
  }
  if (tolower(opt[["lang"]] %||% "en") != "en") {
    .gam_stop("MS_NOT_IMPLEMENTED", "--engine gam drafts English text only; --lang must be 'en'.")
  }
  k <- suppressWarnings(as.numeric(opt[["gam-k"]] %||% 10))
  if (!is.finite(k) || k != round(k) || k < 4) {
    .gam_stop("MS_INVALID_PARAMETER", sprintf("--gam-k must be a whole number >= 4, got %s.", shQuote(opt[["gam-k"]])))
  }
  if (!file.exists(opt[["data"]])) .gam_stop("MS_INVALID_PARAMETER", sprintf("--data file not found: %s", opt[["data"]]))
  model <- opt[["model"]]
  if (!model %in% c("cox", "logistic", "linear", "poisson")) {
    .gam_stop("MS_INVALID_PARAMETER", sprintf("--model must be cox, logistic, linear or poisson, got %s.", shQuote(model)))
  }
  if (identical(model, "cox") && is.null(opt[["time"]])) {
    .gam_stop("MS_INVALID_PARAMETER", "--time is required for a Cox model.")
  }
  if (!is.null(opt[["offset"]]) && !identical(model, "poisson")) {
    .gam_stop("MS_INVALID_PARAMETER", "--offset applies to --model poisson only.")
  }
  thr <- opt[["threshold"]] %||% "auto"
  if (!thr %in% c("auto", "no", "yes", "TRUE", "FALSE")) {
    .gam_stop("MS_INVALID_PARAMETER", sprintf("--threshold must be auto or no, got %s.", shQuote(thr)))
  }
  gam_require_mgcv()
  invisible(TRUE)
}

# ---------------------------------------------------------------- fitting ----

.GAM_BASE_FAMILY <- function(model) {
  switch(model, linear = stats::gaussian(), logistic = stats::binomial(), poisson = stats::poisson())
}

# Fit the penalised model and its linear-term comparator on the same complete cases.
# Returns everything downstream code needs, in the same spirit as fit_rcs().
fit_gam <- function(data, exposure, outcome, model = c("cox", "logistic", "linear", "poisson"),
                    time = NULL, covars = character(0), k = 10L, offset = NULL) {
  gam_require_mgcv()
  model <- match.arg(model)
  k <- as.integer(k)
  needed <- unique(c(exposure, outcome, time, covars, offset))
  needed <- needed[!is.na(needed) & nzchar(needed)]
  miss <- setdiff(needed, names(data))
  if (length(miss)) .gam_stop("MS_MISSING_COLUMNS", paste(miss, collapse = ", "))

  cc <- stats::complete.cases(data[, needed, drop = FALSE])
  d <- data[cc, , drop = FALSE]
  if (nrow(d) < 50) .gam_stop("MS_INVALID_PARAMETER", sprintf("%d complete cases; need at least 50.", nrow(d)))
  x <- suppressWarnings(as.numeric(d[[exposure]]))
  if (!all(is.finite(x))) .gam_stop("MS_INVALID_PARAMETER", "the exposure must be numeric and finite.")
  n_unique <- length(unique(x))
  if (n_unique < k) {
    .gam_stop("MS_INVALID_PARAMETER",
              sprintf(paste0("the exposure has only %d distinct values, fewer than the basis dimension --gam-k %d; ",
                             "mgcv cannot place the basis. Lower --gam-k or use a coarser-valued exposure model."),
                      n_unique, k))
  }
  d[[exposure]] <- x

  yv <- d[[outcome]]
  if (model %in% c("logistic", "cox")) {
    if (is.logical(yv)) yv <- as.integer(yv)
    yn <- suppressWarnings(as.numeric(as.character(yv)))
    if (anyNA(yn) || !all(yn %in% c(0, 1))) {
      .gam_stop("MS_INVALID_PARAMETER",
                sprintf(paste0("the %s outcome '%s' must be coded 0/1 for --engine gam (mgcv::cox.ph takes the event ",
                               "indicator as weights, so a 1/2 coding would double-weight events); recode it first."),
                        model, outcome))
    }
    d[[outcome]] <- yn
  } else {
    yn <- suppressWarnings(as.numeric(yv))
    if (anyNA(yn)) .gam_stop("MS_INVALID_PARAMETER", sprintf("the outcome '%s' must be numeric.", outcome))
    if (model == "poisson" && (any(yn < 0) || any(abs(yn - round(yn)) > 1e-8))) {
      .gam_stop("MS_INVALID_PARAMETER", sprintf("the Poisson outcome '%s' must be non-negative counts.", outcome))
    }
    d[[outcome]] <- yn
  }
  if (model == "cox") {
    tv <- suppressWarnings(as.numeric(d[[time]]))
    if (anyNA(tv) || any(tv < 0)) .gam_stop("MS_INVALID_PARAMETER", sprintf("the time column '%s' must be numeric and >= 0.", time))
    d[[time]] <- tv
  }
  for (cv in covars) if (is.character(d[[cv]])) d[[cv]] <- factor(d[[cv]])
  d[[".gam_off"]] <- if (!is.null(offset)) d[[offset]] else NULL
  d[[".gam_wt"]]  <- if (model == "cox") d[[outcome]] else NULL

  smooth_term <- sprintf("s(%s, bs = \"tp\", k = %d)", exposure, k)
  off_txt <- if (!is.null(offset)) " + offset(.gam_off)" else ""
  lhs <- if (model == "cox") time else outcome
  form_s <- stats::as.formula(paste0(lhs, " ~ ", paste(c(smooth_term, covars), collapse = " + "), off_txt))
  form_l <- stats::as.formula(paste0(lhs, " ~ ", paste(c(exposure, covars), collapse = " + "), off_txt))

  fit_one <- function(form) {
    if (model == "cox") {
      mgcv::gam(form, family = mgcv::cox.ph(), data = d, weights = .gam_wt, method = "REML")
    } else {
      mgcv::gam(form, family = .GAM_BASE_FAMILY(model), data = d, method = "REML")
    }
  }
  fit <- tryCatch(fit_one(form_s), error = function(e) {
    .gam_stop("MS_MODEL_FAILED", paste0("mgcv::gam failed: ", conditionMessage(e)))
  })
  fit0 <- tryCatch(fit_one(form_l), error = function(e) {
    .gam_stop("MS_MODEL_FAILED", paste0("the linear comparator failed: ", conditionMessage(e)))
  })
  if (isFALSE(fit$converged)) {
    .gam_stop("MS_MODEL_FAILED", "mgcv::gam did not converge; check the outcome coding and consider a smaller --gam-k.")
  }
  b <- stats::coef(fit)
  if (!all(is.finite(b))) .gam_stop("MS_MODEL_FAILED", "mgcv::gam returned non-finite coefficients.")

  st <- summary(fit)$s.table
  stat_col <- intersect(c("Chi.sq", "F"), colnames(st))[1]
  p_overall <- list(stat = unname(st[1, stat_col]), stat_name = stat_col, edf = unname(st[1, "edf"]),
                    ref_df = unname(st[1, "Ref.df"]), p = unname(st[1, "p-value"]))
  nl <- gam_nonlinearity_test(fit, fit0, model)

  Vc_used <- !is.null(fit$Vc)
  V <- tryCatch(stats::vcov(fit, unconditional = Vc_used), error = function(e) fit$Vp)

  list(fit = fit, fit_linear = fit0, data = d, data_full = data, x = x,
       exposure = exposure, outcome = outcome, time = time, covars = covars, model = model,
       k = k, offset = offset, b = b, V = V, vcov_unconditional = Vc_used,
       n = nrow(d), n_dropped = nrow(data) - nrow(d),
       n_events = if (model %in% c("cox", "logistic")) as.integer(sum(d[[outcome]] == 1)) else NA_integer_,
       complete_case_index = which(cc),
       edf = p_overall$edf, edf_total = sum(fit$edf),
       p_overall = p_overall, p_nonlinear = nl,
       aic = tryCatch(stats::AIC(fit), error = function(e) NA_real_),
       reml_score = tryCatch(as.numeric(fit$gcv.ubre), error = function(e) NA_real_),
       n_unique_x = n_unique)
}

# P for non-linearity. Ruling (references/method-notes.md, "Penalised engine"):
# the nested-model approximate test mgcv documents for this purpose,
# anova(gam_linear, gam_smooth, test = ...), i.e. the penalised smooth against the
# same model with the exposure entered linearly. Known-scale families (binomial,
# Poisson, Cox) use the chi-square form, the Gaussian family the F form because its
# scale is estimated. The reference degrees of freedom are the difference in
# effective degrees of freedom and are floored at 1: a smooth that has collapsed
# to a straight line (EDF about 1) has a nonlinear component of ~0 df, and a
# chi-square reference with ~0 df puts nearly all its mass at zero, which would
# turn a deviance difference of 0.001 into a "significant" P.
gam_nonlinearity_test <- function(fit, fit0, model) {
  tst <- if (model == "linear") "F" else "Chisq"
  an <- tryCatch(suppressWarnings(stats::anova(fit0, fit, test = tst)), error = function(e) NULL)
  out <- list(test = if (tst == "F") "F test" else "chi-square test", p = NA_real_, stat = NA_real_,
              df = NA_real_, df_used = NA_real_, floored = FALSE)
  if (is.null(an) || nrow(an) < 2) return(out)
  dev <- suppressWarnings(as.numeric(an$Deviance[2])); df <- suppressWarnings(as.numeric(an$Df[2]))
  if (!is.finite(dev) || !is.finite(df)) return(out)
  dev <- max(dev, 0)
  df_used <- max(abs(df), 1)
  out$df <- abs(df); out$df_used <- df_used; out$floored <- abs(df) < 1
  p_anova <- suppressWarnings(as.numeric(an[2, ncol(an)]))
  if (!out$floored && is.finite(p_anova)) {
    # Normal case: anova.gam's own statistic and P, unchanged.
    out$stat <- if (tst == "Chisq") dev else suppressWarnings(as.numeric(an$F[2]))
    out$p <- p_anova
  } else if (tst == "Chisq") {
    out$stat <- dev
    out$p <- stats::pchisq(dev, df_used, lower.tail = FALSE)
  } else {
    # F = (Deviance / df) / scale, scale from the larger (smooth) model.
    f <- (dev / df_used) / fit$sig2
    out$stat <- f
    out$p <- stats::pf(f, df_used, fit$df.residual, lower.tail = FALSE)
  }
  out
}

# ------------------------------------------------------------ curve data ----

.gam_lpmatrix <- function(g, x_new) {
  nd <- g$data[rep(1L, length(x_new)), , drop = FALSE]
  nd[[g$exposure]] <- x_new
  predict(g$fit, newdata = nd, type = "lpmatrix")
}

# Link-scale contrast of exposure values `x_new` against the reference value.
# Returns est/se per x (log-ratio for cox/logistic/poisson, mean difference for linear).
.gam_contrast <- function(g, x_new, ref, V = g$V) {
  Lx <- .gam_lpmatrix(g, x_new)
  Lr <- .gam_lpmatrix(g, rep(ref, 1L))
  L <- sweep(Lx, 2, as.numeric(Lr[1, ]), "-")
  est <- as.numeric(L %*% g$b)
  se <- sqrt(pmax(0, rowSums((L %*% V) * L)))
  list(est = est, se = se, L = L)
}

# Same data-frame layout and attributes as rcs_curve(), so classify_shape(),
# plot_rcs_curve() and the CSV readers need no special case.
gam_curve <- function(g, ref = NULL, grid_n = 300, trunc = c(0.01, 0.99), conf = 0.95) {
  x <- g$x
  lo <- unname(stats::quantile(x, trunc[1], na.rm = TRUE))
  hi <- unname(stats::quantile(x, trunc[2], na.rm = TRUE))
  grid <- seq(lo, hi, length.out = grid_n)
  ref <- ref %||% stats::median(x, na.rm = TRUE)
  cc <- .gam_contrast(g, grid, ref)
  z <- stats::qnorm(1 - (1 - conf) / 2)
  ratio <- g$model != "linear"
  out <- data.frame(x = grid, log_est = cc$est, se = cc$se,
                    log_lower = cc$est - z * cc$se, log_upper = cc$est + z * cc$se)
  if (ratio) {
    out$estimate <- exp(out$log_est); out$lower <- exp(out$log_lower); out$upper <- exp(out$log_upper)
  } else {
    out$estimate <- out$log_est; out$lower <- out$log_lower; out$upper <- out$log_upper
  }
  attr(out, "ref") <- ref
  attr(out, "ratio") <- ratio
  attr(out, "trunc_range") <- c(lo, hi)
  attr(out, "effect_label") <- switch(g$model,
    cox = "Hazard ratio", logistic = "Odds ratio", poisson = "Rate ratio", linear = "Mean difference")
  attr(out, "L") <- cc$L
  out
}

# Same columns as point_contrasts() so format_points_table()/md_table() are reused.
gam_point_contrasts <- function(g, ref = NULL, at = NULL, percentiles = c(10, 25, 75, 90),
                                conf = 0.95, exposure_label = NULL) {
  x <- g$x
  ref <- ref %||% stats::median(x, na.rm = TRUE)
  exposure_label <- exposure_label %||% g$exposure
  at_mode <- !is.null(at)
  pts <- if (at_mode) {
    data.frame(label = sprintf("%.4g", at), value = as.numeric(at), kind = "value", stringsAsFactors = FALSE)
  } else {
    data.frame(label = sprintf("P%s", percentiles),
               value = as.numeric(stats::quantile(x, percentiles / 100, na.rm = TRUE)),
               kind = "percentile", stringsAsFactors = FALSE)
  }
  iqr <- as.numeric(stats::quantile(x, c(.25, .75), na.rm = TRUE))
  z <- stats::qnorm(1 - (1 - conf) / 2)
  cc <- .gam_contrast(g, pts$value, ref)
  # IQR contrast: difference of two rows of the lpmatrix.
  Li <- .gam_lpmatrix(g, iqr)
  Ld <- matrix(Li[2, ] - Li[1, ], nrow = 1)
  e_i <- as.numeric(Ld %*% g$b); s_i <- sqrt(as.numeric(Ld %*% g$V %*% t(Ld)))
  est <- c(cc$est, e_i); se <- c(cc$se, s_i)
  comp <- if (at_mode) {
    sprintf("%s %s vs referent (%.4g)", exposure_label, pts$label, ref)
  } else {
    sprintf("%s (%.4g) vs referent (%.4g)", pts$label, pts$value, ref)
  }
  comp <- c(comp, sprintf("IQR contrast: %s %.4g vs %.4g", exposure_label, iqr[2], iqr[1]))
  ratio <- g$model != "linear"
  lo <- est - z * se; hi <- est + z * se
  out <- data.frame(comparison = comp, label = c(pts$label, "IQR"), value = c(pts$value, iqr[2]),
                    kind = c(pts$kind, "iqr"),
                    estimate = if (ratio) exp(est) else est,
                    lower = if (ratio) exp(lo) else lo,
                    upper = if (ratio) exp(hi) else hi,
                    p_value = 2 * stats::pnorm(-abs(est / se)),
                    stringsAsFactors = FALSE)
  attr(out, "ratio") <- ratio
  attr(out, "ref") <- ref
  attr(out, "at_mode") <- at_mode
  attr(out, "exposure_label") <- exposure_label
  out
}

# ------------------------------------------------------- turning point -----

# The turning point of the fitted curve (minimum for a U shape, maximum for an
# inverted U), with an interval from posterior draws of the smooth coefficients:
# for each draw the curve is evaluated on the plotting grid and its extremum
# located; the interval is the 2.5th-97.5th percentile of those locations.
# classify_shape() (rcs_core.R) decides whether there is an interior extremum at
# all; nothing about shape is re-derived here.
gam_turning_point <- function(g, curve, shape, nsim = 1000L, seed = 20250813) {
  kind <- if (shape$shape %in% c("U-shaped", "U-shaped (shallow)")) "minimum"
          else if (identical(shape$shape, "inverted U-shaped")) "maximum" else NA_character_
  if (is.na(kind)) return(NULL)
  L <- attr(curve, "L")
  x <- curve$x
  loc <- if (kind == "minimum") shape$nadir else shape$peak
  set.seed(seed)
  B <- mgcv::rmvn(nsim, g$b, g$V)
  M <- L %*% t(B)
  idx <- apply(M, 2, if (kind == "minimum") which.min else which.max)
  draws <- x[idx]
  at_edge <- mean(idx == 1L | idx == length(x))
  ci <- as.numeric(stats::quantile(draws, c(0.025, 0.975)))
  list(kind = kind, location = loc, ci = ci, nsim = nsim, share_at_boundary = at_edge,
       value = if (kind == "minimum") shape$nadir_value else shape$peak_value)
}

# --------------------------------------------------- basis sensitivity -----

# Refit at each basis dimension, same reference, and read mgcv's k.check() (the
# k-index of gam.check(), without gam.check()'s diagnostic plots, which would open
# a graphics device). Robust = at every grid point the curve at each k agrees with
# the primary curve within the wider of the two pointwise 95% CIs -- the same
# agreement rule as the cross-engine check, so the module has one definition of
# "the curves are not distinguishable".
gam_basis_sensitivity <- function(g, curve, ks = c(5, 10, 20), ref = NULL, trunc = c(0.01, 0.99), seed = 20250813) {
  full <- g$data_full
  rows <- list(); curves <- list()
  for (kk in ks) {
    gk <- if (kk == g$k) g else tryCatch(
      fit_gam(full, g$exposure, g$outcome, g$model, time = g$time, covars = g$covars, k = kk, offset = g$offset),
      error = function(e) structure(list(msg = conditionMessage(e)), class = "gam_fail"))
    if (inherits(gk, "gam_fail")) {
      rows[[as.character(kk)]] <- data.frame(k = kk, k_prime = NA_real_, edf = NA_real_, k_index = NA_real_,
                                            k_index_p = NA_real_, p_overall = NA_real_, p_nonlinear = NA_real_,
                                            AIC = NA_real_, max_diff_vs_primary = NA_real_,
                                            agree_all = NA, note = "not fitted", stringsAsFactors = FALSE)
      next
    }
    cv <- gam_curve(gk, ref = ref, trunc = trunc)
    cv$k <- kk
    curves[[as.character(kk)]] <- cv
    set.seed(seed)
    kc <- tryCatch(mgcv::k.check(gk$fit), error = function(e) NULL)
    wider <- pmax(curve$log_upper - curve$log_est, cv$log_upper - cv$log_est)
    dif <- abs(cv$log_est - curve$log_est)
    rows[[as.character(kk)]] <- data.frame(
      k = kk,
      k_prime = if (!is.null(kc)) unname(kc[1, "k'"]) else NA_real_,
      edf = gk$edf,
      k_index = if (!is.null(kc)) unname(kc[1, "k-index"]) else NA_real_,
      k_index_p = if (!is.null(kc)) unname(kc[1, "p-value"]) else NA_real_,
      p_overall = gk$p_overall$p, p_nonlinear = gk$p_nonlinear$p,
      AIC = gk$aic,
      max_diff_vs_primary = max(dif),
      agree_all = all(dif <= wider + 1e-9),
      note = "", stringsAsFactors = FALSE)
  }
  tbl <- do.call(rbind, rows); rownames(tbl) <- NULL
  fitted_ok <- !is.na(tbl$edf)
  verdict <- if (sum(fitted_ok) < 2) NA_character_
             else if (all(tbl$agree_all[fitted_ok], na.rm = TRUE)) "robust" else "sensitive"
  pr <- tbl[tbl$k == g$k, , drop = FALSE]
  k_flag <- nrow(pr) == 1 && is.finite(pr$k_index) && is.finite(pr$k_index_p) && is.finite(pr$k_prime) &&
            pr$k_index < 1 && pr$k_index_p < 0.05 && pr$edf >= 0.8 * pr$k_prime
  list(table = tbl, curves = do.call(rbind, curves), verdict = verdict, k_flag = isTRUE(k_flag))
}

# ------------------------------------------------------ cross-engine check -

# Fit the default restricted-cubic-spline engine on the same rows and compare the
# two curves, relative to the SAME reference, at five quantiles of the exposure
# (P10, P25, P50, P75, P90). Agreement at a point: the difference of the two link-
# scale estimates is no larger than the wider of the two 95% CI half-widths. When
# the reference coincides with a probe both curves are 0 there by construction, so
# that probe agrees trivially (recorded in `at_reference`); the >= 4-of-5 rule is
# applied as specified. RC-21 fires below 4 of 5.
gam_cross_engine <- function(g, rcs_obj, ref, probs = c(0.10, 0.25, 0.50, 0.75, 0.90), min_agree = 4L) {
  if (is.null(rcs_obj)) {
    return(list(available = FALSE, reason = "the restricted-cubic-spline comparator could not be fitted",
                n_agree = NA_integer_, n_points = length(probs), min_agree = min_agree,
                table = NULL))
  }
  xp <- as.numeric(stats::quantile(g$x, probs))
  gc <- .gam_contrast(g, xp, ref)
  rc <- point_contrasts(rcs_obj, ref = ref, at = xp, exposure_label = g$exposure)
  rc <- rc[rc$kind == "value", , drop = FALSE]
  ratio <- g$model != "linear"
  r_est <- if (ratio) log(rc$estimate) else rc$estimate
  r_hw <- if (ratio) (log(rc$upper) - log(rc$lower)) / 2 else (rc$upper - rc$lower) / 2
  z <- stats::qnorm(0.975)
  g_hw <- z * gc$se
  wider <- pmax(r_hw, g_hw)
  dif <- abs(gc$est - r_est)
  agree <- dif <= wider + 1e-9
  tab <- data.frame(percentile = paste0("P", probs * 100), x = xp,
                    gam_estimate = if (ratio) exp(gc$est) else gc$est,
                    rcs_estimate = if (ratio) exp(r_est) else r_est,
                    abs_diff_link = dif, wider_halfwidth_link = wider,
                    at_reference = abs(xp - ref) < 1e-9 * max(1, abs(ref)),
                    agree = agree, stringsAsFactors = FALSE)
  list(available = TRUE, reason = "", n_agree = sum(agree), n_points = length(probs), min_agree = min_agree,
       table = tab, n_knots = rcs_obj$nk)
}

# --------------------------------------------------------- diagnostics -----

gam_diagnostics <- function(g, rcs_obj = NULL) {
  denom <- if (g$model %in% c("cox", "logistic")) g$n_events else g$n
  epp <- denom / g$edf_total
  out <- list(n = g$n, n_events = g$n_events, n_dropped = g$n_dropped, n_parameters = g$edf_total,
              events_per_parameter = epp, epp_ok = is.finite(epp) && epp >= 15,
              ph_global_p = NA_real_, dispersion = NA_real_)
  if (g$model == "poisson") {
    pr <- tryCatch(stats::residuals(g$fit, type = "pearson"), error = function(e) NULL)
    if (!is.null(pr)) out$dispersion <- sum(pr^2, na.rm = TRUE) / max(g$n - g$edf_total, 1)
  }
  if (g$model == "cox" && !is.null(rcs_obj)) {
    out$ph_global_p <- tryCatch(rcs_diagnostics(rcs_obj)$ph_global_p, error = function(e) NA_real_)
  }
  out
}

# Fit the RCS comparator; NULL (with the reason attached) rather than an error,
# because a knot-placement failure on a heavily tied exposure must not take the
# penalised analysis down with it.
gam_fit_rcs_comparator <- function(data, g, nk = 4L, knot_values = NULL) {
  tryCatch(fit_rcs(data = data, exposure = g$exposure, outcome = g$outcome, model = g$model,
                   time = g$time, covars = g$covars, nk = nk, knot_values = knot_values, offset = g$offset),
           error = function(e) { attr(e, "gam_reason") <- conditionMessage(e); NULL })
}
