#!/usr/bin/env Rscript
# rp_core.R -- estimation core for the Royston-Parmar (flexible parametric)
# SECOND ENGINE of the survival-nonph module (--engine rp). ASCII only on
# purpose (_shared/docs/CONVENTIONS.md rule 2).
#
# Three branches, one engine (acceptance/exemplars/flexparam-survival/PACK.md
# section 0):
#   (1) RP baseline      -- restricted cubic splines on the log cumulative
#                           hazard (rstpm2::stpm2), continuous HR(t), smooth
#                           baseline hazard, extrapolatable survival
#   (2) relative / net   -- (1) + bhazard() background mortality  -> excess
#       survival            hazard ratios; plus the non-parametric
#                           relsurv::rs.surv route (Ederer I/II, Pohar-Perme)
#   (3) cure             -- mixture / non-mixture cure models
#                           (flexsurvcure), cure fraction, uncured survival,
#                           time to cure, cure prevalence
#
# Nothing in this file is reachable unless --engine rp|flexparam was given;
# the module's default engine never sources it.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# stpm2 objects are S4 (mle2 family). The stats:: coef/confint/summary generics called
# with their package prefix bypass S4 dispatch and land in coef.default, which
# errors with "$ operator not defined for this S4 class" -- the same family of
# trap as PACK anchor-1's note that logLik() has no method here and -2logL has
# to be read from fit@details$value. These three helpers dispatch explicitly
# when an S4 method exists and fall through to the base generic otherwise, so
# the same call works on an stpm2, a coxph and a flexsurvreg object alike.
.rp_dispatch <- function(generic, object) {
  m <- tryCatch(methods::selectMethod(generic, class(object)[1], optional = TRUE), error = function(e) NULL)
  if (!is.null(m)) m else get(generic, envir = asNamespace("stats"))
}
.rp_coef <- function(object, ...) .rp_dispatch("coef", object)(object, ...)
.rp_confint <- function(object, ...) .rp_dispatch("confint", object)(object, ...)
.rp_summary <- function(object, ...) {
  m <- tryCatch(methods::selectMethod("summary", class(object)[1], optional = TRUE), error = function(e) NULL)
  if (!is.null(m)) m(object, ...) else base::summary(object, ...)
}
.rp_predict <- function(object, ...) {
  m <- tryCatch(methods::selectMethod("predict", class(object)[1], optional = TRUE), error = function(e) NULL)
  if (!is.null(m)) m(object, ...) else stats::predict(object, ...)
}

RP_SCALES <- c("hazard", "odds", "normal")
# rstpm2 link.type names for the three modelling scales in flexsurv's Table 2
# (verbatim/C01 anchor-2): log cumulative hazard / log cumulative odds /
# inverse normal CDF.
RP_LINK_TYPE <- c(hazard = "PH", odds = "PO", normal = "probit")

# ---------------------------------------------------------------- df rules --
#' rp_default_dftvc(): PACK V-2 -- the time-varying effect ALWAYS gets fewer
#' knots than the baseline (Lambert & Royston 2009, verbatim/M01 sec M1.2;
#' A-layer 5/5 unanimous). Default = baseline df - 2, floored at 1.
rp_default_dftvc <- function(df) max(1, df - 2)

#' rp_check_df(): appendix D rules 1-3. df > 4 is a WARNING, never a block
#' (PACK's "explicitly not admitted" list: R&P 2002 call df>4 "potentially
#' unstable", which is not a prohibition, and L&R 2009's default table runs to
#' df=10).
rp_check_df <- function(df, dftvc) {
  notes <- character(0)
  if (df < 1 || df > 9) {
    stop(sprintf("MS_INVALID_PARAMETER: --df must be between 1 and 9, got %s (PACK V-1).", df), call. = FALSE)
  }
  if (df > 4) {
    notes <- c(notes, sprintf(paste("--df %d exceeds the default of 4. Royston & Parmar (2002) did not entertain",
                                    "d.f. > 4 because the resulting curves are potentially unstable; this is a",
                                    "warning, not a restriction -- inspect the fitted baseline hazard."), df))
  }
  if (!is.na(dftvc) && dftvc > 0 && dftvc >= df) {
    notes <- c(notes, sprintf(paste("--dftvc %d is not smaller than the baseline --df %d. Lambert & Royston (2009)",
                                    "give fewer knots to time-dependent effects because the baseline hazard's shape",
                                    "is generally more complex than any departure from it; A-layer exemplars are",
                                    "5/5 unanimous on this."), dftvc, df))
  }
  if (df == 1) {
    notes <- c(notes, "--df 1 reduces the Royston-Parmar model to a Weibull proportional-hazards model (Lambert & Royston 2009).")
  }
  notes
}

# --------------------------------------------------------------- RP fitting --
#' rp_fit(): one Royston-Parmar fit. Every downstream artefact of branch (1)
#' and (2) is derived from the object this returns -- never from a second,
#' independently refitted model (PACK C-1).
#'
#' @param bhazard_col name of a per-row expected (background) hazard column;
#'   non-NULL switches the fit to a RELATIVE SURVIVAL (excess hazard) model,
#'   whose ratios must be called excess hazard ratios (PACK V-6, rule 8).
#' @param exposure_terms the model terms that CARRY the exposure. For a binary
#'   or continuous exposure this is just `exposure`. For a multi-level exposure
#'   it is the set of 0/1 indicator columns rp_expand_exposure() built, one per
#'   non-reference level -- which is what makes a categorical exposure a set of
#'   stratum contrasts instead of the "one unit up the numeric code" slope S3
#'   caught the engine silently reporting.
#' @param level_map named list: exposure level -> the values `exposure_terms`
#'   take for a subject at that level. Every prediction helper reads it, so one
#'   object decides what "level X" means everywhere.
rp_fit <- function(data, time, event, exposure, covars = character(0),
                   df = 4, dftvc = NULL, tvc_vars = NULL, scale = "hazard",
                   bhazard_col = NULL, cure = FALSE,
                   exposure_terms = NULL, level_map = NULL) {
  scale <- match.arg(scale, RP_SCALES)
  if (is.null(dftvc)) dftvc <- rp_default_dftvc(df)
  ex_terms <- exposure_terms %||% exposure
  rhs <- paste(c(ex_terms, covars), collapse = " + ")
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time, event, rhs))
  tvc <- NULL
  if (!is.na(dftvc) && dftvc > 0) {
    vars <- tvc_vars %||% ex_terms
    tvc <- stats::setNames(as.list(rep(dftvc, length(vars))), vars)
  }
  args <- list(formula = f, data = data, df = df, link.type = unname(RP_LINK_TYPE[[scale]]))
  if (!is.null(tvc)) args$tvc <- tvc
  if (!is.null(bhazard_col)) args$bhazard <- data[[bhazard_col]]
  if (isTRUE(cure)) args$cure <- TRUE
  fit <- tryCatch(do.call(rstpm2::stpm2, args), error = function(e) {
    stop(sprintf("MS_MODEL_FAILED: the Royston-Parmar fit did not converge (df=%s, dftvc=%s, scale=%s): %s",
                 df, dftvc, scale, conditionMessage(e)), call. = FALSE)
  })
  structure(list(fit = fit, df = df, dftvc = dftvc, tvc_vars = if (is.null(tvc)) character(0) else names(tvc),
                 scale = scale, exposure = exposure, exposure_terms = ex_terms,
                 level_map = level_map, covars = covars, time = time, event = event,
                 relative = !is.null(bhazard_col), bhazard_col = bhazard_col),
            class = "rp_fit")
}

#' rp_expand_exposure(): turn a multi-level exposure into the indicator set a
#' Royston-Parmar fit can carry a separate time-dependent spline on.
#'
#' Two S3 findings live here. (1) `tvc = list(stage = 2)` handed to
#' rstpm2::stpm2 with a FACTOR exposure dies with "contrasts can be applied
#' only to factors with 2 or more levels" plus "NAs introduced by coercion",
#' because the tvc machinery coerces its variables to numeric. (2) The same
#' exposure supplied as a numeric code fits happily and silently reports a
#' per-code SLOPE. Indicator columns named the way R names factor coefficients
#' (`stageRegional`) avoid both: the fit is a set of contrasts against the
#' reference level, and the coefficient names a reader sees are unchanged.
rp_expand_exposure <- function(data, exposure, levels_all = NULL) {
  lv <- levels_all %||% sort(unique(data[[exposure]]))
  lv <- as.character(lv)
  ref <- lv[1]; others <- lv[-1]
  clean <- gsub("[^A-Za-z0-9]", "", others)
  nm <- paste0(exposure, clean)
  dup <- duplicated(nm) | nm %in% names(data)
  if (any(dup)) nm[dup] <- paste0(nm[dup], "_", seq_len(sum(dup)))
  for (i in seq_along(others)) {
    data[[nm[i]]] <- as.integer(as.character(data[[exposure]]) == others[i])
  }
  level_map <- stats::setNames(lapply(lv, function(l) {
    v <- stats::setNames(rep(0, length(nm)), nm)
    if (l != ref) v[[nm[match(l, others)]]] <- 1
    v
  }), lv)
  list(data = data, terms = nm, level_map = level_map, levels = lv,
       reference = ref, term_level = stats::setNames(others, nm))
}

#' rp_m2loglik(): stpm2 objects are mle2-family S4 objects -- logLik() has no
#' applicable method for them, and -2 log L must be read off
#' fit@details$value (which IS the minimised negative log-likelihood). This
#' is the exact trap PACK anchor-1 calls out; every -2logL in this engine
#' goes through this one function.
rp_m2loglik <- function(rpf) {
  o <- if (inherits(rpf, "rp_fit")) rpf$fit else rpf
  2 * o@details$value
}
rp_aic <- function(rpf) {
  o <- if (inherits(rpf, "rp_fit")) rpf$fit else rpf
  rp_m2loglik(o) + 2 * length(.rp_coef(o))
}
rp_bic <- function(rpf, n) {
  o <- if (inherits(rpf, "rp_fit")) rpf$fit else rpf
  rp_m2loglik(o) + log(n) * length(.rp_coef(o))
}

#' rp_coef_table(): time-invariant (proportional) ratios on the exponentiated
#' scale, for the exposure and every Model 3 covariate. Under a relative
#' survival fit these are EXCESS hazard ratios (rule 8) -- the caller decides
#' the label, this function only reports the numbers.
#'
#' WP-F2 F2.4: the interval is the WALD interval exp(coef +/- z * se) from the
#' SAME summary() that supplies the P value (z = qnorm(1 - alpha/2)). It used
#' to come from confint(), which for an stpm2 (mle2 family) resolves to the
#' PROFILE-likelihood interval -- a profile CI next to a Wald P, two different
#' inferential references in one row.
rp_coef_table <- function(rpf, alpha = 0.05) {
  o <- rpf$fit
  cs <- .rp_coef(.rp_summary(o))
  # Drop every internal spline term, including the time-dependent interaction
  # terms (which arrive as "as.numeric(x):nsx(log(time), df = 2)1"): those are
  # basis coefficients, not effects, and a reader-facing table must never carry
  # them. The time-dependent effect reaches the reader as the HR(t) curve and
  # its fixed-time slices, which is exactly PACK V-4's ruling.
  keep <- rownames(cs)[!grepl("nsx", rownames(cs), fixed = TRUE) & rownames(cs) != "(Intercept)"]
  z <- stats::qnorm(1 - alpha / 2)
  data.frame(term = keep,
             loghr = cs[keep, 1], se = cs[keep, 2],
             hr = exp(cs[keep, 1]),
             ci_low = exp(cs[keep, 1] - z * cs[keep, 2]), ci_high = exp(cs[keep, 1] + z * cs[keep, 2]),
             p_value = cs[keep, 4], stringsAsFactors = FALSE, row.names = NULL)
}

#' rp_select_df(): --knots-by aic|bic. Refits over a df grid and returns the
#' whole comparison table plus the winner (PACK V-1's documented alternative
#' to a fixed df; the "chosen by AIC/BIC" variant is 4/12 of the A layer).
rp_select_df <- function(data, time, event, exposure, covars, criterion = "aic",
                         grid = 1:6, dftvc = NULL, scale = "hazard", bhazard_col = NULL,
                         exposure_terms = NULL, level_map = NULL, tvc_vars = NULL) {
  n <- nrow(data)
  rows <- lapply(grid, function(k) {
    r <- tryCatch(rp_fit(data, time, event, exposure, covars, df = k,
                         dftvc = if (is.null(dftvc)) rp_default_dftvc(k) else dftvc,
                         tvc_vars = tvc_vars, scale = scale, bhazard_col = bhazard_col,
                         exposure_terms = exposure_terms, level_map = level_map), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    data.frame(df = k, m2loglik = rp_m2loglik(r), n_par = length(.rp_coef(r$fit)),
               aic = rp_aic(r), bic = rp_bic(r, n), stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(tab) || !nrow(tab)) stop("MS_MODEL_FAILED: no df in the search grid produced a converged fit.", call. = FALSE)
  best <- tab$df[which.min(tab[[criterion]])]
  list(table = tab, best_df = best, criterion = criterion)
}

# ------------------------------------------------------------------- HR(t) --
#' rp_hr_curve(): the continuous hazard-ratio curve with its 95% CI band --
#' this engine's signature output (PACK F-1, V-4, rule 4). ONE predict() call
#' feeds the figure, the fixed-time-point slice table, and the drafted
#' sentences (PACK C-1); nothing downstream refits or re-predicts.
#'
#' Under a relative survival fit this is the EXCESS hazard ratio curve.
rp_hr_curve <- function(rpf, level_hi = 1, level_lo = 0, n_grid = 200,
                        t_min = NULL, t_max = NULL, newdata_covars = NULL, level = 0.95) {
  o <- rpf$fit
  d <- o@data
  tv <- rpf$time
  tt <- d[[tv]]
  lo <- t_min %||% max(min(tt[tt > 0], na.rm = TRUE), 1e-8)
  hi <- t_max %||% max(tt, na.rm = TRUE)
  grid <- seq(lo, hi, length.out = n_grid)
  nd <- .rp_newdata(rpf, grid, level_lo, newdata_covars)
  ex <- .rp_exposed_fun(rpf, level_hi)
  pr <- .rp_predict(o, newdata = nd, type = "hr", exposed = ex, se.fit = TRUE, level = level)
  out <- data.frame(time = grid, hr = pr[[1]], ci_low = pr[[2]], ci_high = pr[[3]], stringsAsFactors = FALSE)
  attr(out, "relative") <- rpf$relative
  attr(out, "level_hi") <- level_hi
  attr(out, "level_lo") <- level_lo
  out
}

#' rp_hr_slices(): the fixed time points the Results text reports (PACK W-5:
#' "HR(t) in the body text is only ever reported as slices at fixed time
#' points"). Read off the SAME model, at exactly the requested times.
rp_hr_slices <- function(rpf, times, level_hi = 1, level_lo = 0,
                         newdata_covars = NULL, level = 0.95, max_observed = NULL) {
  o <- rpf$fit
  times <- sort(unique(times[is.finite(times) & times > 0]))
  if (!length(times)) return(NULL)
  nd <- .rp_newdata(rpf, times, level_lo, newdata_covars)
  ex <- .rp_exposed_fun(rpf, level_hi)
  pr <- .rp_predict(o, newdata = nd, type = "hr", exposed = ex, se.fit = TRUE, level = level)
  mo <- max_observed %||% max(o@data[[rpf$time]], na.rm = TRUE)
  data.frame(time = times, hr = pr[[1]], ci_low = pr[[2]], ci_high = pr[[3]],
             is_projection = times > mo, stringsAsFactors = FALSE)
}

#' rp_contrast_set(): the list of contrasts a run reports. A binary or
#' continuous exposure has exactly one (hi vs lo); a multi-level exposure has
#' one per non-reference level, each tied to the model TERM that carries it, so
#' every downstream table row can be matched to its own HR(t) slice instead of
#' the S3 failure mode where row 1 was filled with the last level's numbers.
rp_contrast_set <- function(rpf, level_hi, level_lo) {
  if (is.null(rpf$level_map)) {
    return(list(list(term = rpf$exposure, level = level_hi, reference = level_lo)))
  }
  lv <- names(rpf$level_map)
  ref <- lv[1]
  lapply(lv[-1], function(l) {
    v <- rpf$level_map[[l]]
    list(term = names(v)[which(v == 1)[1]], level = l, reference = ref)
  })
}

#' rp_hr_curve_multi() / rp_hr_slices_multi(): the same two predict routes run
#' once per contrast, stacked with `term` and `level` columns. One contrast
#' reproduces the single-contrast output exactly (same predict call, same
#' numbers), so the binary path is unchanged.
rp_hr_curve_multi <- function(rpf, contrasts, ...) {
  do.call(rbind, lapply(contrasts, function(cs) {
    out <- rp_hr_curve(rpf, level_hi = cs$level, level_lo = cs$reference, ...)
    out$term <- cs$term; out$level <- as.character(cs$level); out
  }))
}
rp_hr_slices_multi <- function(rpf, times, contrasts, ...) {
  do.call(rbind, lapply(contrasts, function(cs) {
    out <- rp_hr_slices(rpf, times, level_hi = cs$level, level_lo = cs$reference, ...)
    if (is.null(out)) return(NULL)
    out$term <- cs$term; out$level <- as.character(cs$level); out
  }))
}

#' rp_surv_curve(): model-based survival by exposure level. Under a relative
#' survival fit this is the RELATIVE survival (equivalently the net survival
#' when the model targets it) -- naming is the caller's job (PACK V-5).
rp_surv_curve <- function(rpf, levels, n_grid = 200, t_min = NULL, t_max = NULL,
                          newdata_covars = NULL, level = 0.95, max_observed = NULL) {
  o <- rpf$fit
  tt <- o@data[[rpf$time]]
  lo <- t_min %||% max(min(tt[tt > 0], na.rm = TRUE), 1e-8)
  hi <- t_max %||% max(tt, na.rm = TRUE)
  mo <- max_observed %||% max(tt, na.rm = TRUE)
  grid <- seq(lo, hi, length.out = n_grid)
  rows <- lapply(levels, function(lv) {
    nd <- .rp_newdata(rpf, grid, lv, newdata_covars)
    pr <- .rp_predict(o, newdata = nd, type = "surv", se.fit = TRUE, level = level)
    data.frame(level = as.character(lv), time = grid, surv = pr[[1]],
               ci_low = pr[[2]], ci_high = pr[[3]], is_projection = grid > mo, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' rp_surv_slices(): survival at named time points, for the results table.
rp_surv_slices <- function(rpf, times, levels, newdata_covars = NULL, level = 0.95, max_observed = NULL) {
  o <- rpf$fit
  mo <- max_observed %||% max(o@data[[rpf$time]], na.rm = TRUE)
  rows <- lapply(levels, function(lv) {
    nd <- .rp_newdata(rpf, times, lv, newdata_covars)
    pr <- .rp_predict(o, newdata = nd, type = "surv", se.fit = TRUE, level = level)
    data.frame(level = as.character(lv), time = times, surv = pr[[1]],
               ci_low = pr[[2]], ci_high = pr[[3]], is_projection = times > mo, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' rp_baseline_hazard(): the smooth baseline hazard function -- the thing a
#' Cox model cannot give you (PACK section 0, branch 1).
rp_baseline_hazard <- function(rpf, level_lo = 0, n_grid = 200, newdata_covars = NULL, level = 0.95) {
  o <- rpf$fit
  tt <- o@data[[rpf$time]]
  grid <- seq(max(min(tt[tt > 0], na.rm = TRUE), 1e-8), max(tt, na.rm = TRUE), length.out = n_grid)
  nd <- .rp_newdata(rpf, grid, level_lo, newdata_covars)
  pr <- .rp_predict(o, newdata = nd, type = "hazard", se.fit = TRUE, level = level)
  data.frame(time = grid, hazard = pr[[1]], ci_low = pr[[2]], ci_high = pr[[3]], stringsAsFactors = FALSE)
}

.rp_newdata <- function(rpf, times, level_lo, newdata_covars = NULL) {
  d <- rpf$fit@data
  if (!is.null(rpf$level_map)) {
    # multi-level exposure: "level" means a pattern over the indicator columns
    vals <- rpf$level_map[[as.character(level_lo)]]
    if (is.null(vals)) stop(sprintf("MS_INVALID_ARM: level '%s' is not in the fitted exposure's level map.", level_lo), call. = FALSE)
    nd <- as.data.frame(lapply(vals, function(v) rep(v, length(times))), stringsAsFactors = FALSE)
    names(nd) <- names(vals)
  } else {
    nd <- data.frame(x = rep(level_lo, length(times)), stringsAsFactors = FALSE)
    names(nd) <- rpf$exposure
    if (is.factor(d[[rpf$exposure]])) nd[[rpf$exposure]] <- factor(as.character(level_lo), levels = levels(d[[rpf$exposure]]))
  }
  nd[[rpf$time]] <- times
  for (cv in rpf$covars) {
    v <- d[[cv]]
    nd[[cv]] <- if (!is.null(newdata_covars) && cv %in% names(newdata_covars)) newdata_covars[[cv]]
                else if (is.numeric(v)) mean(v, na.rm = TRUE)
                else if (is.factor(v)) factor(levels(v)[1], levels = levels(v))
                else sort(unique(v))[1]
  }
  if (rpf$relative && !is.null(rpf$bhazard_col) && rpf$bhazard_col %in% names(d)) {
    nd[[rpf$bhazard_col]] <- stats::median(d[[rpf$bhazard_col]], na.rm = TRUE)
  }
  nd
}
.rp_exposed_fun <- function(rpf, level_hi) {
  force(rpf); force(level_hi)
  lmap <- rpf$level_map
  exposure <- rpf$exposure
  function(dd) {
    if (!is.null(lmap)) {
      vals <- lmap[[as.character(level_hi)]]
      for (k in names(vals)) dd[[k]] <- vals[[k]]
      return(dd)
    }
    if (is.factor(dd[[exposure]])) dd[[exposure]] <- factor(as.character(level_hi), levels = levels(dd[[exposure]]))
    else dd[[exposure]] <- as.numeric(level_hi)
    dd
  }
}

# ------------------------------------------------------- self-consistency ----
#' rp_check_tvc_degenerate(): PACK C-0 gap 2's substitute for a printed HR(t)
#' anchor. With dftvc = 0 there is no time-varying term, so HR(t) must be
#' IDENTICALLY the time-invariant hazard ratio at every t (relative
#' difference < 1e-8). Measured on this machine: 1.6e-16.
rp_check_tvc_degenerate <- function(data, time, event, exposure, covars = character(0),
                                    df = 4, scale = "hazard", bhazard_col = NULL, tol = 1e-8,
                                    exposure_terms = NULL, level_map = NULL,
                                    level_hi = 1, level_lo = 0) {
  rpf0 <- rp_fit(data, time, event, exposure, covars, df = df, dftvc = 0, scale = scale,
                 bhazard_col = bhazard_col, exposure_terms = exposure_terms, level_map = level_map)
  cs <- rp_contrast_set(rpf0, level_hi, level_lo)
  # every contrast must degenerate, not just the first -- with a multi-level
  # exposure the S3 run reported "[n/a] subscript out of bounds" here because
  # the check indexed the coefficient vector by the exposure NAME, which no
  # longer exists once the exposure is carried by indicator terms.
  rows <- lapply(cs, function(k) {
    co <- .rp_coef(rpf0$fit)
    if (!k$term %in% names(co)) return(NULL)
    hr_const <- exp(unname(co[[k$term]]))
    cur <- rp_hr_curve(rpf0, level_hi = k$level, level_lo = k$reference, n_grid = 25)
    data.frame(term = k$term, hr_const = hr_const,
               max_rel_diff = max(abs(cur$hr - hr_const)) / hr_const, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(tab) || !nrow(tab)) {
    return(list(passed = NA, reason = "no exposure coefficient was found in the proportional (dftvc=0) fit."))
  }
  rel <- max(tab$max_rel_diff)
  list(passed = rel < tol, max_rel_diff = rel, hr_const = tab$hr_const[1],
       table = tab, tol = tol, n_contrasts = nrow(tab))
}

#' .rp_ph_counterpart(): the dftvc = 0 (proportional) version of a fit. Both
#' cross-engine checks below compare PROPORTIONAL models, because that is what
#' every printed anchor is: anchor-1 (stpm2 df=4 vs coxph), anchor-2
#' (flexsurvspline k=1 vs coxph) and anchor-5 (stpm2 df(5) vs stcox) all fit a
#' constant ratio. Comparing a time-varying RP fit's main coefficient against a
#' Cox constant hazard ratio compares two different quantities and would fail
#' by construction on any real non-proportional data -- measured on this
#' module's own smoke fixture (engineered HR 1.00 -> 0.55): 60% apparent
#' disagreement, entirely an artefact of the comparison.
.rp_ph_counterpart <- function(rpf, data) {
  if (identical(rpf$dftvc, 0) || rpf$dftvc == 0) return(rpf)
  tryCatch(rp_fit(data, rpf$time, rpf$event, rpf$exposure, rpf$covars, df = rpf$df, dftvc = 0,
                  scale = rpf$scale, bhazard_col = rpf$bhazard_col,
                  exposure_terms = rpf$exposure_terms, level_map = rpf$level_map),
           error = function(e) NULL)
}

#' rp_check_vs_cox(): PACK anchor-1b/2/5 -- swapping the engine must not swap
#' the answer. The tolerance is PACK anchor-2's own printed one, an ABSOLUTE
#' log-ratio difference below 0.01 (flexsurvspline 0.8345 vs coxph 0.8401 on
#' the bc data), because that is the loosest of the three anchors and the only
#' one stated for data where the proportional-hazards assumption is not
#' actually guaranteed. Under genuine proportional hazards the agreement is far
#' tighter -- 4.7e-5 relative on anchor-1, four decimal places on anchor-5 --
#' and the smoke test asserts anchor-1 at that tighter figure directly rather
#' than through this general-purpose check. Not run for a relative survival
#' fit, where the Cox model estimates a different quantity.
rp_check_vs_cox <- function(rpf, data, tol = 0.01) {
  if (isTRUE(rpf$relative)) {
    return(list(passed = NA, reason = "not applicable: an excess-hazard (relative survival) fit and a Cox all-cause fit estimate different quantities."))
  }
  ph <- .rp_ph_counterpart(rpf, data)
  if (is.null(ph)) return(list(passed = NA, reason = "the proportional (dftvc=0) counterpart model did not fit."))
  rhs <- paste(c(rpf$exposure_terms %||% rpf$exposure, rpf$covars), collapse = " + ")
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", rpf$time, rpf$event, rhs))
  cx <- tryCatch(survival::coxph(f, data = data), error = function(e) NULL)
  if (is.null(cx)) return(list(passed = NA, reason = "the Cox comparison model did not fit."))
  nm <- intersect(names(.rp_coef(cx)), names(.rp_coef(ph$fit)))
  if (!length(nm)) return(list(passed = NA, reason = "no shared coefficient name between the Royston-Parmar and Cox fits."))
  lhr_rp <- .rp_coef(ph$fit)[nm]; lhr_cx <- .rp_coef(cx)[nm]
  d <- abs(lhr_rp - lhr_cx)
  rel <- abs(exp(lhr_rp) - exp(lhr_cx)) / exp(lhr_cx)
  list(passed = all(d < tol), max_abs_diff = max(d), max_rel_diff = max(rel), terms = nm,
       hr_rp = exp(lhr_rp), hr_cox = exp(lhr_cx), tol = tol,
       time_varying = length(rpf$tvc_vars) > 0)
}

#' rp_check_second_engine(): PACK V-10's "two independent R packages compute
#' each other's logarithms" -- flexsurv::flexsurvspline fits the same model
#' family through an entirely separate implementation (anchor-2 is its
#' printed output). Same k = df - 1 internal knots, same scale, and the same
#' proportional-model restriction as rp_check_vs_cox().
rp_check_second_engine <- function(rpf, data, tol = 0.01) {
  ph <- .rp_ph_counterpart(rpf, data)
  if (is.null(ph)) return(list(passed = NA, reason = "the proportional (dftvc=0) counterpart model did not fit."))
  if (isTRUE(rpf$relative)) {
    return(list(passed = NA, reason = "not applicable: flexsurvspline has no bhazard() counterpart to the excess-hazard fit."))
  }
  k <- max(0, rpf$df - 1)
  rhs <- paste(c(rpf$exposure_terms %||% rpf$exposure, rpf$covars), collapse = " + ")
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", rpf$time, rpf$event, rhs))
  fs <- tryCatch(flexsurv::flexsurvspline(f, data = data, k = k, scale = rpf$scale),
                 error = function(e) NULL)
  if (is.null(fs)) return(list(passed = NA, reason = "flexsurv::flexsurvspline did not fit on this data."))
  nm <- intersect(rownames(fs$res), names(.rp_coef(ph$fit)))
  if (!length(nm)) return(list(passed = NA, reason = "no shared coefficient name between rstpm2 and flexsurv."))
  a <- .rp_coef(ph$fit)[nm]; b <- fs$res[nm, "est"]
  list(passed = max(abs(a - b)) < tol, max_abs_diff = max(abs(a - b)), terms = nm,
       loghr_rstpm2 = a, loghr_flexsurv = b, tol = tol, k = k)
}

#' rp_check_piecewise_consistency(): appendix B-3 point 3 -- the continuous
#' HR(t) curve and the DEFAULT engine's piecewise HR table may appear in the
#' same report, and when they do their numbers have to agree: each piecewise
#' segment's HR must lie inside the range HR(t) takes over that same segment
#' (widened by the segment's own CI, since the two are different estimators of
#' the same quantity, not the same estimator twice).
rp_check_piecewise_consistency <- function(hr_curve, pw) {
  if (is.null(pw) || !nrow(pw)) return(list(passed = NA, reason = "no piecewise table to compare against."))
  bounds <- attr(pw, "period_bounds")
  rows <- lapply(seq_len(nrow(pw)), function(i) {
    lo <- bounds[i]; hi <- bounds[i + 1]
    seg <- hr_curve[hr_curve$time >= lo & hr_curve$time <= hi, ]
    if (!nrow(seg) || is.na(pw$hr[i])) return(NULL)
    rng <- range(seg$hr)
    inside <- pw$hr[i] >= rng[1] && pw$hr[i] <= rng[2]
    overlap <- !is.na(pw$ci_low[i]) && !is.na(pw$ci_high[i]) &&
      pw$ci_high[i] >= rng[1] && pw$ci_low[i] <= rng[2]
    data.frame(period = as.character(pw$period[i]), piecewise_hr = pw$hr[i],
               hrt_min = rng[1], hrt_max = rng[2], inside_range = inside,
               ci_overlaps_range = overlap, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(tab)) return(list(passed = NA, reason = "no comparable period."))
  list(passed = all(tab$ci_overlaps_range), table = tab)
}

# --------------------------------------------------- background mortality ----
#' rp_lifetable_bhazard(): turn a population life table into the two things a
#' relative survival analysis needs, per subject:
#'   * bhazard -- the expected (background) hazard at the subject's ATTAINED
#'     age and calendar year at exit, which is what rstpm2's bhazard() wants;
#'   * expected survival S*(t) on a time grid, obtained by walking each
#'     subject forward one time unit at a time through the table
#'     (S*_i(t) = exp(-sum of the yearly rates they pass through)) and
#'     averaging over ALL subjects of the cohort, whether or not they are
#'     still under observation at t -- the Ederer I expected survival
#'     (cohort average; relsurv JSS, verbatim/M01 sec M1.4). Ederer II would
#'     average over the subjects still at risk at t instead; this is NOT that
#'     quantity (WP-F2 F2.6 corrected the earlier label).
#'
#' The life table is a long data frame with one rate per (age, year[, sex...])
#' cell, i.e. the popmort shape shipped with rstpm2. `match_map` maps life
#' table column -> data column.
rp_lifetable_bhazard <- function(data, lifetable, match_map, rate_col = "rate",
                                 age_col = "age", year_col = "year", time_var = NULL,
                                 time_scale = 1) {
  miss <- setdiff(names(match_map), names(lifetable))
  if (length(miss)) {
    stop(sprintf("MS_MISSING_COLUMNS: the life table has no column(s) %s (its columns are: %s).",
                 paste(miss, collapse = ", "), paste(names(lifetable), collapse = ", ")), call. = FALSE)
  }
  miss2 <- setdiff(unname(unlist(match_map)), names(data))
  if (length(miss2)) {
    stop(sprintf("MS_MISSING_COLUMNS: --bhazard-match refers to data column(s) not present: %s.",
                 paste(miss2, collapse = ", ")), call. = FALSE)
  }
  if (!rate_col %in% names(lifetable)) {
    stop(sprintf("MS_MISSING_COLUMNS: the life table has no rate column '%s'.", rate_col), call. = FALSE)
  }
  if (!age_col %in% names(match_map) || !year_col %in% names(match_map)) {
    stop(sprintf("MS_INVALID_PARAMETER: --bhazard-match must map both '%s' and '%s' (age, sex and calendar year are the minimum matching set every relative survival exemplar declares -- PACK V-7).",
                 age_col, year_col), call. = FALSE)
  }
  # index the table as a lookup keyed on every matching variable
  key_cols <- names(match_map)
  lt <- lifetable[, c(key_cols, rate_col), drop = FALSE]
  lt$.rp_key <- do.call(paste, c(lapply(key_cols, function(k) as.character(lt[[k]])), sep = "\r"))
  lt <- lt[!duplicated(lt$.rp_key), ]
  rate_lookup <- stats::setNames(lt[[rate_col]], lt$.rp_key)

  age0 <- as.numeric(data[[match_map[[age_col]]]])
  yr0 <- as.numeric(data[[match_map[[year_col]]]])
  other <- setdiff(key_cols, c(age_col, year_col))
  other_vals <- lapply(other, function(k) as.character(data[[match_map[[k]]]]))
  names(other_vals) <- other

  .rate_at <- function(elapsed) {
    a <- floor(age0 + elapsed); y <- floor(yr0 + elapsed)
    parts <- list()
    for (k in key_cols) {
      parts[[k]] <- if (identical(k, age_col)) as.character(a)
                    else if (identical(k, year_col)) as.character(y)
                    else other_vals[[k]]
    }
    key <- do.call(paste, c(parts[key_cols], sep = "\r"))
    unname(rate_lookup[key])
  }

  exit_elapsed <- if (is.null(time_var)) rep(0, nrow(data)) else as.numeric(data[[time_var]]) / time_scale
  bh <- .rate_at(exit_elapsed) / time_scale
  n_unmatched <- sum(is.na(bh))
  if (n_unmatched == length(bh)) {
    stop(paste("MS_INVALID_PARAMETER: no row matched the supplied life table -- check --bhazard-match and the",
               "units of the age/year columns (the life table is keyed on ATTAINED age and calendar year)."), call. = FALSE)
  }
  if (n_unmatched > 0) bh[is.na(bh)] <- stats::median(bh, na.rm = TRUE)
  # The fallback rate used when a whole cohort-year walks off the end of the
  # table. Taken at entry (elapsed 0), where every study by construction has
  # matching cells, so it never degenerates to NA the way median(all-NA) does.
  rate0 <- .rate_at(rep(0, nrow(data)))
  rate0_med <- if (any(is.finite(rate0))) stats::median(rate0, na.rm = TRUE) else NA_real_

  #' expected_surv(): Ederer I expected survival on a grid (cohort average:
  #' every selected subject is walked forward through the table from entry
  #' whether or not he or she is still at risk at t; Ederer II would drop the
  #' subjects already lost to death/censoring from the average).
  #'
  #' TIME SCALE. `grid` arrives in the DATA's time unit; the life table is
  #' keyed on attained age and calendar YEAR, so the walk forward has to happen
  #' in table units. Dividing by `time_scale` here is the whole fix for the S3
  #' finding that `--bhazard-time-scale 365.241` (time column in days) produced
  #' 199 NA rows out of 200 and still self-reported PASS: without it,
  #' `floor(tt)` counted DAYS as YEARS, walked every subject 1000+ years up the
  #' age axis, missed every table cell, and returned NA.
  #'
  #' The returned object carries n_na so the caller can refuse to certify a
  #' grid that is mostly missing (rp_check_expected_surv() below).
  #' @param subset optional logical vector selecting the subjects to average
  #'   over. The Ederer I expected survival is a mean over a COHORT, so comparing it
  #'   against one exposure group's survival requires the same group's expected
  #'   survival -- averaging over everybody while the numerator covers one
  #'   stratum is a mismatch, not a check.
  expected_surv <- function(grid, subset = NULL) {
    sel <- if (is.null(subset)) rep(TRUE, nrow(data)) else {
      s <- as.logical(subset); s[is.na(s)] <- FALSE; s
    }
    if (!any(sel)) sel <- rep(TRUE, nrow(data))
    vapply(grid, function(tt_raw) {
      tt <- tt_raw / time_scale
      if (!is.finite(tt) || tt <= 0) return(1)
      whole <- floor(tt); frac <- tt - whole
      cum <- rep(0, nrow(data))
      .step <- function(u, wgt) {
        r <- .rate_at(u)
        if (all(is.na(r))) r[] <- rate0_med else r[is.na(r)] <- stats::median(r, na.rm = TRUE)
        wgt * r
      }
      if (whole >= 1) for (u in 0:(whole - 1)) cum <- cum + .step(u, 1)
      if (frac > 0) cum <- cum + .step(whole, frac)
      mean(exp(-cum[sel]))
    }, numeric(1))
  }
  list(bhazard = bh, n_unmatched = n_unmatched, expected_surv = expected_surv,
       time_scale = time_scale,
       match_vars = unname(unlist(match_map)), key_cols = key_cols)
}

#' rp_check_expected_surv(): the guardrail S3 asked for by name. An expected
#' survival curve that is mostly NA, non-monotone, or outside (0, 1] is a
#' broken life-table merge, not a result -- and the previous version of the
#' identity check certified exactly that as PASS ("max relative difference
#' 1.11e-16 over 1 grid points"). One usable grid point is not a curve.
rp_check_expected_surv <- function(sexp, min_points = 10L, max_na_frac = 0.05) {
  n <- length(sexp)
  ok_v <- is.finite(sexp) & sexp > 0 & sexp <= 1 + 1e-9
  n_ok <- sum(ok_v); na_frac <- if (n > 0) 1 - n_ok / n else 1
  mono <- if (n_ok >= 2) all(diff(sexp[ok_v]) <= 1e-9) else NA
  passed <- n_ok >= min_points && na_frac <= max_na_frac && isTRUE(mono)
  list(passed = passed, n = n, n_usable = n_ok, na_frac = na_frac,
       monotone = mono, min_points = min_points, max_na_frac = max_na_frac,
       reason = if (passed) "" else sprintf(
         "expected survival S*(t) is unusable on %d of %d grid points (%.1f%% missing/out of range, monotone=%s); check --bhazard-time-scale and the life table's age/year units.",
         n - n_ok, n, 100 * na_frac, if (is.na(mono)) "n/a" else mono))
}

#' rp_km_surv(): Kaplan-Meier all-cause survival on an arbitrary grid, with its
#' pointwise 95% band. Deliberately NON-parametric and computed from the DATA
#' alone -- it is the independent S(t) the R = S/S* wiring check needs, and the
#' one series in that check that no Royston-Parmar fit can influence.
rp_km_surv <- function(data, time, event, grid, subset = NULL, level = 0.95) {
  d <- if (is.null(subset)) data else data[subset, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ 1", time, event))
  km <- tryCatch(survival::survfit(f, data = d, conf.int = level), error = function(e) NULL)
  if (is.null(km)) return(NULL)
  st <- c(0, km$time); sv <- c(1, km$surv)
  lo <- c(1, km$lower %||% rep(NA_real_, length(km$time)))
  hi <- c(1, km$upper %||% rep(NA_real_, length(km$time)))
  nr <- c(km$n.risk[1], km$n.risk)
  idx <- findInterval(grid, st)
  idx[idx < 1] <- 1
  data.frame(time = grid, surv = sv[idx], ci_low = lo[idx], ci_high = hi[idx],
             n_risk = nr[idx], stringsAsFactors = FALSE)
}

#' rp_check_R_identity(): the ALGEBRAIC half of PACK C-0 gap 1 -- given three
#' series that are supposed to satisfy Nelson 2007's R(t) = S(t)/S*(t), does
#' the arithmetic hold? This is a pure comparator over a grid the caller
#' supplies, and the smoke test exercises it on synthetic grids where the
#' answer is known both ways.
#'
#' It is NOT the production wiring check, and S3 was right that using it as one
#' was vacuous: the engine used to build surv_all_cause as
#' surv_relative * surv_expected, which reduces this function to x == x. The
#' production check is rp_check_relsurv_wiring() below, whose three series come
#' from three different computations.
rp_check_R_identity <- function(grid_df, tol = 1e-8) {
  need <- c("surv_all_cause", "surv_expected", "surv_relative")
  if (!all(need %in% names(grid_df))) {
    return(list(passed = NA, reason = "the shared grid does not carry all three series."))
  }
  ok_rows <- is.finite(grid_df$surv_expected) & grid_df$surv_expected > 0
  lhs <- grid_df$surv_relative[ok_rows]
  rhs <- grid_df$surv_all_cause[ok_rows] / grid_df$surv_expected[ok_rows]
  rel <- max(abs(lhs - rhs) / pmax(abs(rhs), 1e-12))
  list(passed = rel < tol, max_rel_diff = rel, tol = tol, n = sum(ok_rows))
}

#' rp_check_relsurv_wiring(): PACK C-0 gap 1's REAL substitute for the missing
#' digit-by-digit parametric relative survival anchor, wired to three
#' independent sources so that it can go red:
#'
#'   * surv_relative   R(t)  -- the excess-hazard Royston-Parmar fit;
#'   * surv_expected   S*(t) -- the life table, walked forward independently;
#'   * surv_all_cause  S(t)  -- a Kaplan-Meier estimate from the DATA, which no
#'                              model touches.
#'
#' CHECKED OBJECT (recorded here on purpose, because this is the third
#' always-true assertion this suite has had to repair): the parametric R(t)
#' against the non-parametric ratio S(t)/S*(t). Perturb the life table, the fit, or the
#' data and exactly one side of the comparison moves -- which is what the old
#' wiring, `surv_all_cause <- surv_relative * surv_expected`, made impossible.
#'
#' TOLERANCE, stated plainly rather than borrowed. An exact identity cannot
#' hold between three independent estimators, and the criterion cannot be "the
#' parametric curve lies inside the non-parametric 95% band" either: a
#' Royston-Parmar excess-hazard model has R(t) = exp(-cumulative excess
#' hazard), which is bounded ABOVE by 1, while an Ederer relative survival
#' ratio is not a survival function and routinely exceeds 1 (appendix D rule 11
#' exists precisely because it does). A registry stratum with no excess
#' mortality therefore sits outside the band by construction, and a band
#' criterion would be red on correct input -- the mirror image of the defect
#' this check is replacing. The criterion is a RELATIVE agreement tolerance,
#' loose enough to admit that estimator gap (measured at 0.12 on this module's
#' own registry demo) and far tighter than any real wiring fault: the S3 defect
#' -- a life table walked in the wrong time unit -- moves S*(t) by orders of
#' magnitude, not by 25%. Band coverage is still computed and reported, as
#' information rather than as the gate.
rp_check_relsurv_wiring <- function(grid_df, min_points = 10L, tol = 0.25,
                                    min_coverage = 0.95, min_risk = 20L) {
  need <- c("surv_relative", "surv_expected", "surv_all_cause", "km_low", "km_high")
  if (!all(need %in% names(grid_df))) {
    return(list(passed = NA, reason = "the shared grid does not carry all three independent series."))
  }
  ok <- is.finite(grid_df$surv_expected) & grid_df$surv_expected > 0 &
    is.finite(grid_df$surv_all_cause) & grid_df$surv_all_cause > 0 &
    is.finite(grid_df$surv_relative) & is.finite(grid_df$km_low) & is.finite(grid_df$km_high) &
    grid_df$time > 0
  if ("n_risk" %in% names(grid_df)) ok <- ok & is.finite(grid_df$n_risk) & grid_df$n_risk >= min_risk
  n_ok <- sum(ok)
  if (n_ok < min_points) {
    return(list(passed = NA, n = n_ok, min_points = min_points,
                reason = sprintf("only %d grid point(s) carry all three series with at least %d at risk; too few to certify.",
                                 n_ok, min_risk)))
  }
  r_model <- grid_df$surv_relative[ok]
  r_emp <- grid_df$surv_all_cause[ok] / grid_df$surv_expected[ok]
  band_lo <- grid_df$km_low[ok] / grid_df$surv_expected[ok]
  band_hi <- grid_df$km_high[ok] / grid_df$surv_expected[ok]
  inside <- r_model >= band_lo - 1e-12 & r_model <= band_hi + 1e-12
  cov <- mean(inside)
  rel <- max(abs(r_model - r_emp) / pmax(abs(r_emp), 1e-12))
  list(passed = is.finite(rel) && rel <= tol, coverage = cov, n = n_ok, n_inside = sum(inside),
       max_rel_diff = rel, tol = tol, min_coverage = min_coverage, min_risk = min_risk)
}

#' rp_check_ehr_direction(): appendix D rule 9 / PACK V-6 anchor-5b. Fit the
#' SAME model with and without bhazard(); every excess hazard ratio must come
#' out at or below its all-cause counterpart, because the all-cause ratio also
#' carries mortality from other causes. Printed evidence: 4/4 age groups in
#' Lambert & Royston 2009 (1.116->1.051, 1.284->1.073, 1.980->1.412,
#' 4.155->2.651).
#'
#' WP-F2 F2.5: BOTH sides are PROPORTIONAL (dftvc = 0) refits. In a model that
#' also carries time-dependent spline terms the exposure main effect is the log
#' ratio at the spline basis origin, not the hazard ratio (the engine's own rule,
#' see the rpf_report comment in rp_engine.R), so comparing those main effects
#' compared two numbers that are not hazard ratios. `rpf_excess_const`: an
#' already-fitted proportional excess-hazard model of the same specification
#' (the engine's rpf_const); when NULL it is refitted here.
rp_check_ehr_direction <- function(rpf_excess, data, tol = 1e-6, rpf_excess_const = NULL) {
  if (!isTRUE(rpf_excess$relative)) {
    return(list(passed = NA, reason = "not a relative survival fit; no all-cause counterpart to compare."))
  }
  .refit0 <- function(bh) tryCatch(rp_fit(data, rpf_excess$time, rpf_excess$event, rpf_excess$exposure,
                                          rpf_excess$covars, df = rpf_excess$df, dftvc = 0,
                                          scale = rpf_excess$scale, bhazard_col = bh,
                                          exposure_terms = rpf_excess$exposure_terms,
                                          level_map = rpf_excess$level_map), error = function(e) NULL)
  rpf_ex0 <- if (!is.null(rpf_excess_const)) rpf_excess_const else
    if (isTRUE(rpf_excess$dftvc == 0)) rpf_excess else .refit0(rpf_excess$bhazard_col)
  if (is.null(rpf_ex0)) return(list(passed = NA, reason = "the proportional excess-hazard counterpart model did not fit."))
  rpf_all <- .refit0(NULL)
  if (is.null(rpf_all)) return(list(passed = NA, reason = "the all-cause counterpart model did not fit."))
  nm <- intersect(names(.rp_coef(rpf_all$fit)), names(.rp_coef(rpf_ex0$fit)))
  nm <- nm[!grepl("nsx", nm, fixed = TRUE) & nm != "(Intercept)"]
  if (!length(nm)) return(list(passed = NA, reason = "no shared covariate coefficient."))
  hr <- exp(.rp_coef(rpf_all$fit)[nm]); ehr <- exp(.rp_coef(rpf_ex0$fit)[nm])
  tab <- data.frame(term = nm, hr_all_cause = unname(hr), ehr_excess = unname(ehr),
                    ehr_below_hr = unname(ehr) <= unname(hr) + tol, stringsAsFactors = FALSE)
  list(passed = all(tab$ehr_below_hr), table = tab, n_terms = nrow(tab), basis = "proportional (dftvc = 0) refits")
}

#' rp_check_ratio_estimable(): a ratio and its interval are only reportable
#' when 0 < lower <= estimate <= upper and the interval has width. Anything
#' else is a fit sitting on a boundary, not a result.
#'
#' Added by S4 alongside the multi-level exposure work (S3 R-03), because
#' contrasts make a boundary reachable that a single numeric slope hid: if the
#' REFERENCE stratum has no excess mortality at all -- a registry stratum whose
#' relative survival exceeds 100%, which appendix D rule 11 says is normal --
#' then its fitted excess hazard is pushed to zero and every excess hazard
#' ratio against it diverges. The engine used to print those divergent numbers
#' (and delta-method intervals with NEGATIVE bounds on a ratio scale) as if
#' they were estimates. The criterion is structural, not a magnitude threshold:
#' it asks whether the interval is an interval.
rp_check_ratio_estimable <- function(coef_tab, terms = NULL, slices = NULL) {
  rows <- list()
  .row <- function(what, term, est, lo, hi) data.frame(
    source = what, term = as.character(term), estimate = est, ci_low = lo, ci_high = hi,
    # STRICT containment: a usable interval has the estimate strictly inside
    # it. An upper bound that equals the point estimate is the optimiser
    # reporting a boundary, not a 95% CI.
    ok = is.finite(est) && is.finite(lo) && is.finite(hi) && lo > 0 &&
      lo < est * (1 - 1e-9) && est * (1 + 1e-9) < hi,
    stringsAsFactors = FALSE)
  sel <- if (is.null(terms)) coef_tab$term else intersect(terms, coef_tab$term)
  for (tm in sel) {
    r <- coef_tab[coef_tab$term == tm, , drop = FALSE]
    if (nrow(r)) rows[[length(rows) + 1]] <- .row("constant", tm, r$hr[1], r$ci_low[1], r$ci_high[1])
  }
  if (!is.null(slices) && nrow(slices)) {
    for (i in seq_len(nrow(slices))) {
      rows[[length(rows) + 1]] <- .row(sprintf("t=%s", format(slices$time[i])),
                                       slices$term[i] %||% "exposure",
                                       slices$hr[i], slices$ci_low[i], slices$ci_high[i])
    }
  }
  if (!length(rows)) return(list(passed = NA, reason = "no exposure ratio to certify."))
  tab <- do.call(rbind, rows)
  list(passed = all(tab$ok), table = tab, n = nrow(tab), n_bad = sum(!tab$ok),
       reason = if (all(tab$ok)) "" else paste(
         sprintf("%d of %d reported ratios do not have an estimable positive 95%% CI (e.g. %s: %.4g [%.4g, %.4g]).",
                 sum(!tab$ok), nrow(tab), tab$term[!tab$ok][1], tab$estimate[!tab$ok][1],
                 tab$ci_low[!tab$ok][1], tab$ci_high[!tab$ok][1]),
         "This is a boundary fit: check whether the REFERENCE level has any excess mortality at all",
         "(a stratum with relative survival at or above 100% has none, and every excess hazard ratio",
         "against it diverges). Choose a reference level with events attributable to the disease, or",
         "report absolute relative survival by stratum instead of ratios."))
}

#' RP_EHR_DIRECTION_NOTE: the mechanism sentence that travels with every
#' rule-9 finding. Main-session ruling of 2026-08-28 (revising PACK appendix D
#' rule 9 after the S3 report's remark 1): the rule is a TYPED WARNING, not a
#' hard assertion, because it only follows when the exposure and background
#' mortality move together. It stays a hard assertion in the smoke test's
#' anchor-5 setting, where the exposure IS an age group.
RP_EHR_DIRECTION_NOTE <- paste(
  "EHR < HR is expected when the exposure is positively correlated with background mortality;",
  "when the covariate is unrelated to, or inversely related to, background mortality an EHR above",
  "its all-cause counterpart can be a real finding rather than an error -- the 4/4 example in",
  "Lambert & Royston (2009) uses age groups, a special case in which background mortality rises",
  "steeply with the exposure itself. Inspect the exposure's relation to the life table before",
  "treating this as a defect.")

# ----------------------------------------------- non-parametric relative -----
#' rp_relsurv_nonparam(): the non-parametric route. method="ederer2"/"ederer1"
#' estimate a RELATIVE SURVIVAL ratio; method="pohar-perme" estimates NET
#' survival. PACK V-5 makes the estimator, not the journal, decide the word --
#' rp_rs_label() below is the single place that mapping lives.
rp_relsurv_nonparam <- function(data, time, event, group = NULL, ratetable, rmap,
                                method = "ederer2", times = NULL, add_times = NULL,
                                run_diff = TRUE) {
  rhs <- if (is.null(group)) "1" else group
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time, event, rhs))
  # rs.surv() and rs.diff() both do rmap <- substitute(rmap) internally, so
  # rmap has to arrive as an UNEVALUATED list(...) call. do.call() -- even with
  # quote = TRUE -- forces the promise and hands rformulate() a plain list,
  # which it rejects with "Invalid rcall argument". Building the call and
  # eval()-ing it is the only route that survives the substitute().
  rmap_call <- .rp_rmap_call(rmap)
  .rs_call <- function(fn, extra = list()) {
    cl <- as.call(c(list(fn, formula = f, data = quote(.rp_data), ratetable = quote(.rp_rt),
                         rmap = rmap_call), extra))
    eval(cl, list(.rp_data = data, .rp_rt = ratetable), parent.frame())
  }
  fit <- .rs_call(quote(relsurv::rs.surv),
                  c(list(method = method), if (!is.null(add_times)) list(add.times = add_times) else NULL))
  sm <- if (!is.null(times)) summary(fit, times = times) else summary(fit)
  strat <- if (!is.null(sm$strata)) as.character(sm$strata) else rep("Overall", length(sm$time))
  tab <- data.frame(group = strat, time = sm$time, n_risk = sm$n.risk, n_event = sm$n.event,
                    surv = sm$surv, std_err = sm$std.err,
                    ci_low = sm$lower, ci_high = sm$upper, stringsAsFactors = FALSE)
  dif <- NULL
  if (isTRUE(run_diff) && !is.null(group)) {
    dif <- tryCatch({
      rd <- .rs_call(quote(relsurv::rs.diff))
      # relsurv names the statistic test.stat (NOT chisq -- PACK S1 appendix)
      list(statistic = rd$test.stat, df = rd$df,
           p_value = as.numeric(1 - stats::pchisq(rd$test.stat, rd$df)))
    }, error = function(e) NULL)
  }
  list(fit = fit, table = tab, diff = dif, method = method,
       curve = data.frame(group = .rs_curve_group(fit), time = fit$time, surv = fit$surv,
                          ci_low = fit$lower %||% NA_real_, ci_high = fit$upper %||% NA_real_,
                          n_risk = fit$n.risk, stringsAsFactors = FALSE))
}
#' .rp_rmap_call(): accept either an already-built list(...) call or a named
#' list/character vector mapping ratetable dimension -> data column, and
#' return the list(...) CALL rs.surv()/rs.diff() insist on.
.rp_rmap_call <- function(rmap) {
  if (is.call(rmap)) return(rmap)
  syms <- lapply(rmap, function(v) if (is.name(v)) v else as.name(as.character(v)))
  as.call(c(list(as.name("list")), syms))
}

.rs_curve_group <- function(fit) {
  if (is.null(fit$strata)) rep("Overall", length(fit$time)) else rep(names(fit$strata), fit$strata)
}

#' rp_rs_label(): appendix D rule 7 / PACK V-5, written down once. The
#' estimator decides the noun, and the two exemplars that violate this
#' (37603334, 40527482 -- Pohar-Perme results labelled "relative survival")
#' are recorded in the PACK as the failure mode, not as a pattern to copy.
rp_rs_label <- function(method) {
  m <- tolower(method %||% "ederer2")
  if (grepl("pohar", m)) {
    list(noun = "net survival", short = "NS", estimator = "Pohar-Perme estimator",
         ratio_noun = "net survival")
  } else {
    list(noun = "relative survival", short = "RS",
         estimator = if (grepl("ederer1", m)) "Ederer I method" else "Ederer II method",
         ratio_noun = "relative survival ratio")
  }
}

#' RP_RATIONALE_SENTENCE: the one sentence in this engine that deliberately
#' names both nouns, copied verbatim from 42580674 (IJE 2026) and reachable
#' only through --rs-rationale registry. PACK V-5 keeps it on record without
#' adopting it, so it is opt-in; because it CONTRASTS the two terms rather
#' than mislabelling a quantity, rp_check_rs_wording() excises it before
#' scanning -- otherwise the flag would block its own output.
RP_RATIONALE_SENTENCE <- paste(
  "Accordingly, relative rather than net survival is reported, as it is more appropriate for",
  "population-based registry data in which the cause-of-death information is incomplete.")

#' rp_check_rs_wording(): mechanical enforcement of rule 7 -- the drafted text
#' must never carry the OTHER estimator's noun for the same quantity.
rp_check_rs_wording <- function(text, method) {
  lab <- rp_rs_label(method)
  other <- if (identical(lab$noun, "net survival")) "relative survival" else "net survival"
  blob <- paste(text, collapse = " ")
  blob <- gsub(RP_RATIONALE_SENTENCE, "", blob, fixed = TRUE)
  hits <- grepl(other, blob, fixed = TRUE)
  list(passed = !hits, forbidden_term = other, used_term = lab$noun, method = method)
}

# ------------------------------------------------------------ cure models ----
#' rp_cure_fit(): PACK V-8 -- mixture is the default (4/5 of the cure
#' exemplars), non-mixture is a switch. flexsurvcure is the engine PACK
#' anchor-4 is printed from.
#'
#' WP-F2 F2.3: `bhazard_col` (name of the per-row expected-hazard column) switches
#' the fit to the NET-survival (excess hazard) likelihood, exactly as rp_fit()
#' does for the Royston-Parmar model; the cure fraction is then a STATISTICAL cure
#' fraction. NULL (default) keeps the all-cause fit. flexsurvcure()'s summary()
#' never reads bhazard (bhazard enters the likelihood only), so
#' summary(fit, type = "survival"/"hazard") on a bhazard fit returns the modelled
#' excess-hazard (net) survival -- see references/rp-engine.md.
rp_cure_fit <- function(data, time, event, exposure, covars = character(0),
                        dist = "weibullPH", link = "logistic", mixture = TRUE, bhazard_col = NULL) {
  rhs <- paste(c(exposure, covars), collapse = " + ")
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time, event, rhs))
  .fail <- function(e) stop(sprintf("MS_MODEL_FAILED: the cure model did not converge (dist=%s, link=%s, mixture=%s%s): %s",
                                    dist, link, mixture, if (is.null(bhazard_col)) "" else ", with bhazard",
                                    conditionMessage(e)), call. = FALSE)
  fit <- if (is.null(bhazard_col)) {
    tryCatch(flexsurvcure::flexsurvcure(f, data = data, dist = dist, link = link, mixture = mixture),
             error = .fail)
  } else {
    if (!bhazard_col %in% names(data)) {
      stop(sprintf("MS_MISSING_COLUMNS: the background-hazard column '%s' is not in the data.", bhazard_col), call. = FALSE)
    }
    args <- list(formula = f, data = data, bhazard = data[[bhazard_col]], dist = dist, link = link, mixture = mixture)
    tryCatch(do.call(flexsurvcure::flexsurvcure, args), error = .fail)
  }
  structure(list(fit = fit, mixture = mixture, dist = dist, link = link,
                 exposure = exposure, covars = covars, time = time, event = event,
                 bhazard_col = bhazard_col, net = !is.null(bhazard_col)),
            class = "rp_cure")
}

.cure_link_inv <- function(link) switch(link, logistic = stats::plogis,
                                        loglog = function(x) exp(-exp(x)),
                                        identity = function(x) x, stats::plogis)

#' rp_cure_fraction(): the cure fraction per exposure level, with a 95% CI
#' from the delta method on the LINEAR PREDICTOR scale (so the interval is
#' inside [0,1] by construction). The reference level's value is checked
#' against flexsurvcure's own printed theta row, which is anchor-4.
#'
#' C1: flexsurvcure puts EVERY formula covariate on theta, so the cure fraction
#' of a profile x is pi(x) = linkinv(theta + x'beta). It is evaluated here at
#' the SAME covariate profile .cure_newdata() hands to summary() for the
#' survival curves (numeric covariates at their mean, categorical at their
#' first level), with the delta method over theta AND every covariate
#' coefficient -- an earlier version used theta plus the exposure coefficient
#' only (every other covariate implicitly at 0) and then combined that cure
#' fraction with curves evaluated at the covariate means, so the two could
#' disagree wildly (audit example: CF 0.014 vs 0.449 at the mean age).
rp_cure_fraction <- function(cf_obj, levels, level = 0.95) {
  fit <- cf_obj$fit
  co <- .rp_coef(fit); V <- fit$cov
  linkinv <- .cure_link_inv(cf_obj$link)
  z <- stats::qnorm(1 - (1 - level) / 2)
  nd <- .cure_newdata(cf_obj, levels)
  mm <- .cure_theta_design(cf_obj, nd)
  miss <- setdiff(colnames(mm), names(co))
  if (length(miss)) {
    stop(sprintf("MS_INTERNAL: cure-fraction design column(s) not among the fitted coefficients: %s (coefficients: %s).",
                 paste(miss, collapse = ", "), paste(names(co), collapse = ", ")), call. = FALSE)
  }
  rows <- lapply(seq_along(levels), function(i) {
    lv <- levels[i]
    g <- rep(0, length(co)); names(g) <- names(co)
    g[["theta"]] <- 1
    if (ncol(mm)) g[colnames(mm)] <- mm[i, ]
    lp <- sum(g * co)
    v <- as.numeric(t(g) %*% V %*% g)
    se <- sqrt(max(v, 0))
    data.frame(level = as.character(lv), cf = linkinv(lp),
               ci_low = linkinv(lp - z * se), ci_high = linkinv(lp + z * se),
               lp = lp, se_lp = se, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  # loglog is monotonically DECREASING in the linear predictor, so the two
  # bounds arrive in reverse order -- the flexsurvcure vignette prints them
  # reversed too (C01 anchor-4's note). Order them for a reader-facing table
  # rather than "quietly correcting" the model.
  swap <- out$ci_low > out$ci_high
  if (any(swap)) {
    tmp <- out$ci_low[swap]; out$ci_low[swap] <- out$ci_high[swap]; out$ci_high[swap] <- tmp
  }
  out
}
#' .cure_theta_design(): the design-matrix row of each profile in `nd` for the
#' theta side (columns named like the fitted coefficients: "grp", "age",
#' "groupMedium", ...), built the way the fit's own model frame was.
.cure_theta_design <- function(cf_obj, nd) {
  d <- cf_obj$fit$data$m
  vars <- c(cf_obj$exposure, cf_obj$covars)
  for (v in intersect(vars, names(nd))) {
    ref <- if (v %in% names(d)) d[[v]] else NULL
    if (is.numeric(ref) || is.logical(ref)) {
      nd[[v]] <- as.numeric(as.character(nd[[v]]))
    } else if (is.factor(ref)) {
      nd[[v]] <- factor(as.character(nd[[v]]), levels = levels(ref))
    } else if (!is.null(ref)) {
      nd[[v]] <- factor(as.character(nd[[v]]), levels = sort(unique(as.character(ref))))
    }
  }
  mm <- stats::model.matrix(stats::as.formula(paste("~", paste(vars, collapse = " + "))), data = nd)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}
.cure_theta_covnames <- function(cf_obj, levels) vapply(levels, function(lv) .cure_level_coefname(cf_obj, lv) %||% "", character(1))
.cure_level_coefname <- function(cf_obj, lv) {
  nms <- names(.rp_coef(cf_obj$fit))
  cand <- paste0(cf_obj$exposure, as.character(lv))
  if (cand %in% nms) return(cand)
  cand2 <- cf_obj$exposure
  if (cand2 %in% nms && as.numeric(lv) == 1) return(cand2)
  NULL
}

#' rp_cure_curves(): overall and UNCURED survival on one grid, plus the cure
#' prevalence P(cured | alive at t). For a mixture model
#' S(t) = pi + (1 - pi) S_u(t), so the uncured survival is
#' (S(t) - pi) / (1 - pi) and the cure prevalence is pi / S(t) -- both read
#' off the SAME summary() call the cure-fraction table uses, which is what
#' makes the dashed cure-fraction line in the figure and the CF column in the
#' table incapable of disagreeing (PACK C-1 third bullet, F-4).
rp_cure_curves <- function(cf_obj, levels, cf_table, n_grid = 200, t_max = NULL, level = 0.95) {
  fit <- cf_obj$fit
  tmax <- t_max %||% max(fit$data$Y[, "stop"] %||% fit$data$Y[, 1], na.rm = TRUE)
  grid <- seq(0, tmax, length.out = n_grid)
  nd <- .cure_newdata(cf_obj, levels)
  sm <- summary(fit, newdata = nd, t = grid, type = "survival", tidy = TRUE, ci = TRUE)
  lvcol <- if (cf_obj$exposure %in% names(sm)) cf_obj$exposure else utils::tail(names(sm), 1)
  sm$level <- as.character(sm[[lvcol]])
  sm <- sm[, c("level", "time", "est", "lcl", "ucl")]
  names(sm) <- c("level", "time", "surv", "ci_low", "ci_high")
  sm$cf <- cf_table$cf[match(sm$level, cf_table$level)]
  if (isTRUE(cf_obj$mixture)) {
    sm$surv_uncured <- pmax(0, pmin(1, (sm$surv - sm$cf) / (1 - sm$cf)))
  } else {
    # non-mixture (bounded cure) parameterisation: S(t) = pi^F0(t), so the
    # "uncured" survival is not separately identified in the mixture sense;
    # report the conditional survival among those not yet cured as NA rather
    # than inventing a curve.
    sm$surv_uncured <- NA_real_
  }
  sm$cure_prevalence <- ifelse(sm$surv > 0, pmin(1, sm$cf / sm$surv), NA_real_)
  # PACK F-4's paired panel needs the hazard on the same grid, from the same
  # fit. For a mixture model the uncured hazard follows in closed form from the
  # two series already here: f = h S and S_u = (S - pi)/(1 - pi), so
  # h_u = f / (S - pi) = h S / (S - pi). The band is the overall hazard's band
  # carried through the same factor, i.e. it propagates the uncertainty in h
  # only -- stated in the figure legend, not implied.
  hz <- tryCatch(summary(fit, newdata = nd, t = grid, type = "hazard", tidy = TRUE, ci = TRUE),
                 error = function(e) NULL)
  if (!is.null(hz)) {
    hz$level <- as.character(hz[[lvcol]])
    key <- paste(sm$level, sm$time); hkey <- paste(hz$level, hz$time)
    j <- match(key, hkey)
    sm$hazard <- hz$est[j]; sm$hazard_low <- hz$lcl[j]; sm$hazard_high <- hz$ucl[j]
    if (isTRUE(cf_obj$mixture)) {
      fac <- ifelse(sm$surv - sm$cf > 1e-8, sm$surv / (sm$surv - sm$cf), NA_real_)
      sm$hazard_uncured <- sm$hazard * fac
      sm$hazard_uncured_low <- sm$hazard_low * fac
      sm$hazard_uncured_high <- sm$hazard_high * fac
    } else {
      sm$hazard_uncured <- NA_real_; sm$hazard_uncured_low <- NA_real_; sm$hazard_uncured_high <- NA_real_
    }
  } else {
    sm$hazard <- NA_real_; sm$hazard_low <- NA_real_; sm$hazard_high <- NA_real_
    sm$hazard_uncured <- NA_real_; sm$hazard_uncured_low <- NA_real_; sm$hazard_uncured_high <- NA_real_
  }
  # the uncured survival's own band, obtained by the mixture identity applied
  # to the overall band (again, uncertainty in S only -- pi is held at its
  # point estimate, which is what the exemplar figure's band is too)
  if (isTRUE(cf_obj$mixture)) {
    sm$surv_uncured_low <- pmax(0, pmin(1, (sm$ci_low - sm$cf) / (1 - sm$cf)))
    sm$surv_uncured_high <- pmax(0, pmin(1, (sm$ci_high - sm$cf) / (1 - sm$cf)))
  } else {
    sm$surv_uncured_low <- NA_real_; sm$surv_uncured_high <- NA_real_
  }
  sm
}
.cure_newdata <- function(cf_obj, levels) {
  d <- cf_obj$fit$data$m
  nd <- data.frame(v = levels, stringsAsFactors = FALSE); names(nd) <- cf_obj$exposure
  if (cf_obj$exposure %in% names(d) && is.factor(d[[cf_obj$exposure]])) {
    nd[[cf_obj$exposure]] <- factor(as.character(levels), levels = levels(d[[cf_obj$exposure]]))
  }
  for (cv in cf_obj$covars) {
    v <- d[[cv]]
    nd[[cv]] <- if (is.numeric(v)) mean(v, na.rm = TRUE)
                else if (is.factor(v)) factor(levels(v)[1], levels = levels(v))
                else sort(unique(v))[1]
  }
  nd
}

#' rp_time_to_cure(): PACK T-4 / W-4's AJE definition, verbatim -- the time at
#' which 5-year conditional net survival first exceeds 95%. When that never
#' happens inside follow-up the exemplar convention is to print ">{horizon}",
#' never a number and never NA (PACK T-4 first bullet).
rp_time_to_cure <- function(curves, window = 5, threshold = 0.95, horizon = NULL) {
  hz <- horizon %||% max(curves$time, na.rm = TRUE)
  levels <- unique(curves$level)
  rows <- lapply(levels, function(lv) {
    g <- curves[curves$level == lv, ]; g <- g[order(g$time), ]
    s_at <- stats::approxfun(g$time, g$surv, rule = 2)
    cand <- g$time[g$time + window <= max(g$time)]
    cond <- vapply(cand, function(t0) { s0 <- s_at(t0); if (s0 <= 0) NA_real_ else s_at(t0 + window) / s0 }, numeric(1))
    hit <- which(is.finite(cond) & cond > threshold)
    ttc <- if (length(hit)) cand[hit[1]] else NA_real_
    data.frame(level = as.character(lv),
               ttc = ttc,
               ttc_display = if (is.na(ttc)) sprintf(">%s", .rp_trim_num(hz)) else .rp_trim_num(ttc),
               reached = !is.na(ttc), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
#' rp_cure_aac(): PACK T-5's `AAC_S, %/y (95% CI)` column -- the annual average
#' change in standardized survival over the reported window, as a percentage
#' point per time unit. Reported as a DECLINE (A07 prints 0.71 / 0.74 / 0.57,
#' all positive, for curves that fall).
#'
#' The interval is a parametric bootstrap over the fitted model's asymptotic
#' covariance (flexsurv::normboot.flexsurvreg), because AAC_S is a function of
#' the survival curve at TWO time points and the two are strongly correlated --
#' combining the two printed endpoint intervals would give a wrong width in a
#' direction this module cannot sign. Seeded by the caller, so a rerun of the
#' same command reproduces the same interval.
rp_cure_aac <- function(cf_obj, levels, t_from, t_to, level = 0.95, B = 1000) {
  fit <- cf_obj$fit
  span <- t_to - t_from
  if (!is.finite(span) || span <= 0) return(NULL)
  nd <- .cure_newdata(cf_obj, levels)
  pt <- tryCatch(summary(fit, newdata = nd, t = c(t_from, t_to), type = "survival",
                         tidy = TRUE, ci = FALSE), error = function(e) NULL)
  if (is.null(pt)) return(NULL)
  sim <- tryCatch(flexsurv::normboot.flexsurvreg(fit, B = B, newdata = nd), error = function(e) NULL)
  a <- (1 - level) / 2
  rows <- lapply(seq_along(levels), function(i) {
    lv <- as.character(levels[i])
    sub <- pt[seq((i - 1) * 2 + 1, i * 2), ]
    s1 <- sub$est[sub$time == t_from][1]; s2 <- sub$est[sub$time == t_to][1]
    point <- 100 * (s1 - s2) / span
    lo <- NA_real_; hi <- NA_real_
    if (!is.null(sim) && length(sim) >= i) {
      pm <- sim[[i]]
      draws <- apply(pm, 1, function(pr) {
        sv <- 1 - do.call(fit$dfns$p, c(list(c(t_from, t_to)), as.list(unname(pr))))
        100 * (sv[1] - sv[2]) / span
      })
      draws <- draws[is.finite(draws)]
      if (length(draws) >= 20) { q <- stats::quantile(draws, c(a, 1 - a), names = FALSE); lo <- q[1]; hi <- q[2] }
    }
    data.frame(level = lv, t_from = t_from, t_to = t_to, aac = point,
               ci_low = lo, ci_high = hi, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.rp_trim_num <- function(x) {
  if (!is.finite(x)) return(NA_character_)
  if (abs(x - round(x)) < 1e-8) as.character(as.integer(round(x))) else formatC(x, format = "f", digits = 1)
}

#' rp_check_cure_plateau(): PACK C-1 third bullet -- the dashed cure-fraction
#' line in figure F-4 sits at the CF point estimate from the table, because
#' both come from this one call chain. Also asserts the mixture model's own
#' algebra: survival must stay at or above the cure fraction.
rp_check_cure_plateau <- function(curves, cf_table, tol = 1e-8) {
  m <- merge(unique(curves[, c("level", "cf")]), cf_table[, c("level", "cf")], by = "level", suffixes = c("_fig", "_tbl"))
  same <- max(abs(m$cf_fig - m$cf_tbl))
  above <- min(curves$surv - curves$cf, na.rm = TRUE)
  list(passed = same < tol && above >= -1e-6, max_abs_diff = same, min_surv_minus_cf = above, tol = tol)
}

# ------------------------------------------------------- effect table glue ---
rp_to_effect_table <- function(et, coef_tab, analysis_id, effect_type, n_unweighted,
                               n_events = NA_integer_, model_spec_hash = NA_character_, notes = NA_character_) {
  for (i in seq_len(nrow(coef_tab))) {
    et <- add_effect_rows(et, term = coef_tab$term[i], analysis_id = analysis_id, effect_type = effect_type,
                          estimate = coef_tab$hr[i], ci_low = coef_tab$ci_low[i], ci_high = coef_tab$ci_high[i],
                          p_value = coef_tab$p_value[i], n_unweighted = n_unweighted, n_events = n_events,
                          model_spec_hash = model_spec_hash, notes = notes)
  }
  et
}
