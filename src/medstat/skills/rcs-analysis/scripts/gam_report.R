# gam_report.R -- tables and drafted prose for `run_rcs.R --engine gam`.
# ASCII only (see rcs_core.R). Every number in the prose is read from the fitted
# objects; nothing is retyped. Helpers (.pfmt, .peq, .ci, .smart_round, .oxford,
# .ordinal, .effect_word, md_table, ...) come from rcs_report.R, which run_rcs.R
# always sources before this file.

.gam_mname <- function(model) {
  switch(model, cox = "Cox proportional hazards", logistic = "logistic", poisson = "Poisson", linear = "linear")
}

.gam_pe <- function(p) if (is.null(p) || !is.finite(p)) "not estimable" else .pfmt(p)

# -------------------------------------------------------------- tables -----

# The smooth-term table: what the penalised fit estimated and what was tested.
gam_smooth_table <- function(g) {
  po <- g$p_overall; nl <- g$p_nonlinear
  data.frame(
    Quantity = c("Effective degrees of freedom of the smooth (EDF)",
                 sprintf("P-overall (approximate Wald-type %s test of the smooth term)",
                         if (identical(po$stat_name, "F")) "F" else "chi-square"),
                 sprintf("P-non-linearity (nested %s, smooth vs linear term)", nl$test)),
    Estimate = c(sprintf("%.2f (basis dimension k = %d)", g$edf, g$k),
                 sprintf("%s = %.2f on %.2f df", if (identical(po$stat_name, "F")) "F" else "chi-square", po$stat, po$ref_df),
                 if (is.finite(nl$stat)) sprintf("%s = %.2f on %.2f df", if (nl$test == "F test") "F" else "chi-square",
                                                 nl$stat, nl$df_used) else "not estimable"),
    P_value = c("", .pbare(po$p), .pbare(nl$p)),
    stringsAsFactors = FALSE, check.names = FALSE)
}

gam_sensitivity_display <- function(tbl) {
  data.frame(
    `Basis dimension k` = tbl$k,
    EDF = ifelse(is.finite(tbl$edf), sprintf("%.2f", tbl$edf), "not fitted"),
    `k-index` = ifelse(is.finite(tbl$k_index), sprintf("%.2f", tbl$k_index), "NA"),
    `k-index P` = vapply(tbl$k_index_p, .pbare, character(1)),
    `P-overall` = vapply(tbl$p_overall, .pbare, character(1)),
    `P-non-linearity` = vapply(tbl$p_nonlinear, .pbare, character(1)),
    AIC = ifelse(is.finite(tbl$AIC), sprintf("%.1f", tbl$AIC), "NA"),
    `Max difference from primary curve (link scale)` = ifelse(is.finite(tbl$max_diff_vs_primary),
                                                             sprintf("%.3f", tbl$max_diff_vs_primary), "NA"),
    check.names = FALSE, stringsAsFactors = FALSE)
}

gam_cross_display <- function(cross) {
  if (!isTRUE(cross$available) || is.null(cross$table)) return(NULL)
  t <- cross$table
  data.frame(
    Percentile = t$percentile,
    `Exposure value` = sprintf("%.4g", t$x),
    `Penalised spline` = sprintf("%.3f", t$gam_estimate),
    `Restricted cubic spline` = sprintf("%.3f", t$rcs_estimate),
    Agree = ifelse(t$agree, ifelse(t$at_reference, "yes (reference point)", "yes"), "NO"),
    check.names = FALSE, stringsAsFactors = FALSE)
}

gam_turning_table <- function(g, tp, labels) {
  if (is.null(tp)) return(NULL)
  data.frame(
    Term = c(sprintf("Turning point of the fitted curve (%s of %s)", tp$kind, labels$exposure),
             sprintf("95%% interval from %d posterior draws", tp$nsim),
             "Draws whose extremum fell on the edge of the plotted range"),
    Estimate = c(sprintf("%s", .smart_round(tp$location, g$x)),
                 sprintf("%s to %s", .smart_round(tp$ci[1], g$x), .smart_round(tp$ci[2], g$x)),
                 sprintf("%.1f%%", 100 * tp$share_at_boundary)),
    stringsAsFactors = FALSE, check.names = FALSE)
}

# --------------------------------------------------------------- prose -----

gam_methods <- function(g, curve, tp = NULL, diag = NULL, sens = NULL, cross = NULL,
                        ref_basis = "the median", labels = NULL, alpha = 0.05) {
  labels <- labels %||% list(exposure = g$exposure, outcome = g$outcome, covars = g$covars)
  ref <- attr(curve, "ref"); rng <- attr(curve, "trunc_range")
  cov_txt <- if (length(labels$covars)) .oxford(labels$covars) else "no additional covariates"
  extra <- character(0)
  if (g$model == "cox") {
    extra <- c(extra, paste0("The Cox model was fitted by penalised partial likelihood (mgcv::cox.ph, with Peto's ",
                             "correction for tied event times), the event indicator being supplied as the model weights."))
  }
  if (!is.null(g$offset)) {
    extra <- c(extra, sprintf("The logarithm of %s was entered as an offset.", g$offset))
  }
  band_txt <- if (isTRUE(g$vcov_unconditional)) {
    "Bayesian credible intervals that incorporate smoothing-parameter uncertainty"
  } else {
    "Bayesian credible intervals conditional on the estimated smoothing parameter"
  }
  p <- character(0)
  p <- c(p, sprintf(paste0(
    "The dose-response relationship between %s and %s was modelled flexibly with a penalised thin-plate regression ",
    "spline (basis dimension k = %d) within a multivariable %s regression model fitted with the mgcv package. The ",
    "smoothing parameter was estimated by restricted maximum likelihood (REML), so that the amount of curvature was ",
    "determined by the data rather than by a pre-specified number of knots; the complexity of the fitted curve is ",
    "reported as its effective degrees of freedom (EDF), where an EDF of 1 corresponds to a straight line. %s",
    "%s of %s (%s) was set as the reference value, at which the %s equals %s. Models were adjusted for %s. ",
    "Pointwise 95%% confidence bands are %s."),
    labels$exposure, labels$outcome, g$k, .gam_mname(g$model),
    if (length(extra)) paste0(paste(extra, collapse = " "), " ") else "",
    .ucfirst(ref_basis), labels$exposure, sprintf("%.4g", ref), .effect_word(g$model), .null_value(g$model),
    cov_txt, band_txt))

  nl <- g$p_nonlinear
  nl_txt <- if (nl$test == "F test") "F test" else "chi-square test"
  floor_txt <- if (isTRUE(nl$floored)) {
    paste0(" The difference in EDF between the two models was below 1 (", sprintf("%.2f", nl$df),
           "), so the reference distribution used one degree of freedom.")
  } else ""
  p <- c(p, sprintf(paste0(
    "Two P values are reported. P-overall is the approximate Wald-type test that the smooth term is zero, using ",
    "the effective degrees of freedom of the fit, and tests whether any association is present. P-non-linearity ",
    "compares the penalised smooth with the same model in which %s enters linearly, using a nested-model %s on ",
    "the difference in deviance referred to the difference in effective degrees of freedom (%.2f);%s it tests ",
    "departure from linearity, and does not test for the existence of a threshold or locate one."),
    labels$exposure, nl_txt, nl$df_used, floor_txt))

  if (!is.null(sens) && !is.null(sens$table)) {
    ks <- sens$table$k[is.finite(sens$table$edf)]
    p <- c(p, sprintf(paste0(
      "Sensitivity to the basis dimension was examined by refitting the model with k = %s and by reading the ",
      "k-index of mgcv's basis-dimension check, which compares the residual variability of neighbouring observations ",
      "with that of randomly paired ones."), .oxford(as.character(ks))))
    if (!is.null(sens$verdict) && !is.na(sens$verdict)) {
      p <- c(p, if (identical(sens$verdict, "robust")) {
        paste0("At every point of the plotted range the curves from the alternative basis dimensions agreed with the ",
               "primary curve within the wider of the two pointwise confidence intervals, indicating that the fitted ",
               "shape was robust to the choice of basis dimension.")
      } else {
        paste0("The curves from the alternative basis dimensions did not agree with the primary curve within the ",
               "wider of the two pointwise confidence intervals at every point of the plotted range, so the fitted ",
               "shape should be interpreted with caution with respect to the basis dimension.")
      })
    }
    if (isTRUE(sens$k_flag)) {
      p <- c(p, paste0("The k-index of the primary fit was below 1 with a small P value while the EDF approached the ",
                       "maximum available (k - 1), suggesting that the basis dimension may be too low; the larger-k ",
                       "fits should be read alongside the primary curve."))
    }
  }

  if (!is.null(tp)) {
    p <- c(p, sprintf(paste0(
      "The turning point was taken as the exposure value at which the fitted curve reaches its %s; its interval is ",
      "the 2.5th to 97.5th percentile of that location across %d draws from the posterior distribution of the smooth ",
      "coefficients. It describes the fitted curve and is not the result of a threshold test."),
      tp$kind, tp$nsim))
  }

  if (!is.null(cross) && isTRUE(cross$available)) {
    p <- c(p, sprintf(paste0(
      "As a cross-check on the choice of smoother, the penalised fit was compared with a restricted cubic spline fit ",
      "(%d knots at Harrell's percentiles) by evaluating both curves, against the same reference value, at the 10th, ",
      "25th, 50th, 75th and 90th percentiles of %s; the two were taken to agree at a point when their difference ",
      "did not exceed the wider of the two 95%% confidence intervals."),
      cross$n_knots, labels$exposure))
  }

  if (!is.null(diag)) {
    dd <- character(0)
    if (g$model == "cox" && is.finite(diag$ph_global_p)) {
      dd <- c(dd, sprintf(paste0("The proportional hazards assumption was assessed with scaled Schoenfeld residuals ",
                                 "on the comparable restricted cubic spline model (global P %s)"), .pfmt(diag$ph_global_p)))
    }
    if (is.finite(diag$events_per_parameter)) {
      dd <- c(dd, sprintf("the penalised model used about %.1f effective parameters for %d %s (%.1f per parameter)",
                          diag$n_parameters, if (is.na(diag$n_events)) diag$n else diag$n_events,
                          if (is.na(diag$n_events)) "observations" else "events", diag$events_per_parameter))
    }
    if (length(dd)) p <- c(p, paste0(.ucfirst(paste(dd, collapse = "; ")), "."))
  }

  p <- c(p, sprintf(paste0(
    "Curves are displayed between the %s and %s percentiles of %s (%.4g to %.4g). Analyses were performed in R %s.%s ",
    "using the mgcv, survival, Hmisc and ggplot2 packages; a two-sided P < %.2f was considered statistically significant."),
    .ordinal(1), .ordinal(99), labels$exposure, rng[1], rng[2], R.version$major, R.version$minor, alpha))
  paste(p, collapse = " ")
}

gam_results <- function(g, curve, shape, tp = NULL, points = NULL, sens = NULL, cross = NULL,
                        alpha = 0.05, labels = NULL) {
  labels <- labels %||% list(exposure = g$exposure, outcome = g$outcome, covars = g$covars)
  effw <- .effect_word(g$model)
  p_ov <- g$p_overall$p; p_nl <- g$p_nonlinear$p
  ov_sig <- is.finite(p_ov) && p_ov < alpha
  out <- character(0)

  if (!is.finite(p_nl) || p_nl >= alpha) {
    out <- c(out, sprintf(paste0(
      "In the fully adjusted model there was %s between %s and %s (P-overall %s; EDF = %.2f), with no statistical ",
      "evidence of departure from linearity (P-non-linearity %s); the penalised spline curve was approximately ",
      "monotonic across the observed range (Figure 1)."),
      if (ov_sig) "a significant overall association" else "no significant overall association",
      labels$exposure, labels$outcome, .gam_pe(p_ov), g$edf, .gam_pe(p_nl)))
  } else {
    inverted <- grepl("inverted", shape$shape)
    turn <- .smart_round(if (inverted) shape$peak else shape$nadir, g$x)
    outcome_word <- switch(g$model, cox = "risk", poisson = "rate", logistic = "odds",
                           linear = sprintf("value of %s", labels$outcome))
    extremum <- if (!is.null(tp)) {
      sprintf(paste0("the fitted curve reached its %s %s at %s of %s (95%% interval %s to %s), a description of the ",
                     "fitted curve rather than the result of a threshold test"),
              if (inverted) "highest" else "lowest", outcome_word, labels$exposure, turn,
              .smart_round(tp$ci[1], g$x), .smart_round(tp$ci[2], g$x))
    } else {
      sprintf("the %s %s was observed at %s of approximately %s",
              if (inverted) "highest" else "lowest", outcome_word, labels$exposure, turn)
    }
    out <- c(out, sprintf(paste0(
      "In the fully adjusted model, the penalised thin-plate spline analysis showed %s between %s and %s (P-overall ",
      "%s; EDF = %.2f) that departed significantly from linearity (P-non-linearity %s), describing %s %s ",
      "dose-response relationship (Figure 1); %s."),
      if (ov_sig) "a significant overall association" else "an overall association that did not reach significance",
      labels$exposure, labels$outcome, .gam_pe(p_ov), g$edf, .gam_pe(p_nl), .an(shape$shape), shape$shape, extremum))
    if (!is.null(tp)) {
      if (tp$share_at_boundary > 0.05) {
        out <- c(out, sprintf(paste0("In %.0f%% of the posterior draws the extremum fell on the edge of the plotted ",
                                     "range, so the location of the turning point is poorly determined."),
                              100 * tp$share_at_boundary))
      }
    }
  }

  if (!is.null(points) && nrow(points)) {
    pr <- points[1, ]
    ref_val <- attr(curve, "ref")
    at_mode <- isTRUE(attr(points, "at_mode"))
    contrast_phrase <- if (at_mode) {
      sprintf("%s %s of %s", .an(labels$exposure), labels$exposure, pr$label)
    } else {
      pctnum <- .pct_num_from_label(pr$label)
      if (is.finite(pctnum)) sprintf("the %s percentile of %s (%.4g)", .ordinal(pctnum), labels$exposure, pr$value)
      else sprintf("%s of %s (%.4g)", pr$label, labels$exposure, pr$value)
    }
    out <- c(out, sprintf("Compared with the reference value of %s %.4g, %s corresponded to %s %s of %.2f (95%% CI %s).",
                          labels$exposure, ref_val, contrast_phrase, .an(effw), effw,
                          pr$estimate, .ci(pr$lower, pr$upper)))
    iq <- points[points$kind == "iqr", ]
    if (nrow(iq)) {
      out <- c(out, sprintf("Across the interquartile range of %s, the %s was %.2f (95%% CI %s).",
                            labels$exposure, effw, iq$estimate[1], .ci(iq$lower[1], iq$upper[1])))
    }
  }

  if (!is.null(sens) && !is.null(sens$verdict) && !is.na(sens$verdict)) {
    out <- c(out, if (identical(sens$verdict, "robust")) {
      "The fitted curve was robust to the basis dimension (Supplementary table)."
    } else {
      paste0("The fitted curve was sensitive to the basis dimension: curves from the alternative values of k did not ",
             "agree within the pointwise confidence intervals across the plotted range (Supplementary table).")
    })
  }

  if (!is.null(cross) && isTRUE(cross$available)) {
    out <- c(out, if (cross$n_agree >= cross$min_agree) {
      sprintf(paste0("The restricted cubic spline fit agreed with the penalised fit at %d of %d evaluation points ",
                     "across the distribution of %s."), cross$n_agree, cross$n_points, labels$exposure)
    } else {
      sprintf(paste0("The restricted cubic spline fit agreed with the penalised fit at only %d of %d evaluation points ",
                     "across the distribution of %s, so the conclusion about the shape of the association depends on ",
                     "the smoother used and should be reported as such."),
              cross$n_agree, cross$n_points, labels$exposure)
    })
  } else if (!is.null(cross)) {
    out <- c(out, sprintf("The cross-check against a restricted cubic spline fit could not be made (%s).", cross$reason))
  }
  paste(out, collapse = " ")
}

gam_legend <- function(g, curve, tp = NULL, layout = "overlay", labels = NULL, show_hist = TRUE) {
  labels <- labels %||% list(exposure = g$exposure, outcome = g$outcome, covars = g$covars)
  ref <- attr(curve, "ref"); rng <- attr(curve, "trunc_range")
  effw <- .effect_word(g$model)
  ratio <- isTRUE(attr(curve, "ratio"))
  tp_txt <- if (!is.null(tp)) sprintf(" The red vertical dashed line marks the turning point of the fitted curve (%s).",
                                      .smart_round(tp$location, g$x)) else ""
  sprintf(paste0(
    "Figure 1. Multivariable-adjusted penalised thin-plate spline curve for the association between %s and %s. ",
    "The solid line represents the adjusted %s and the shaded area the pointwise 95%% confidence band (a Bayesian ",
    "credible interval). The spline had basis dimension k = %d and its smoothing parameter was estimated by REML ",
    "(effective degrees of freedom = %.2f). The reference value was %s %s (%s = %s, horizontal dashed line), ",
    "at which the band has zero width by construction; the vertical dashed line marks the reference value.%s ",
    "%s%sThe x-axis is truncated at the ",
    "1st and 99th percentiles (%.4g to %.4g). Models were adjusted for %s. %s; %s. ",
    "Abbreviations: CI, confidence interval; EDF, effective degrees of freedom%s."),
    labels$exposure, labels$outcome, effw, g$k, g$edf,
    labels$exposure, sprintf("%.4g", ref), .effect_abbr(g$model), .null_value(g$model), tp_txt,
    if (isTRUE(show_hist)) sprintf("The distribution of %s in the study population is shown as a histogram %s. ", labels$exposure,
                                   if (layout == "overlay") "against the secondary y-axis" else "in the lower panel") else "",
    if (ratio) "The y-axis is on a logarithmic scale. " else "",
    rng[1], rng[2],
    if (length(labels$covars)) .oxford(labels$covars) else "no additional covariates",
    .peq(g$p_overall$p, "P-overall"), .peq(g$p_nonlinear$p, "P-non-linearity"),
    if (g$model == "cox") "; HR, hazard ratio" else if (g$model == "logistic") "; OR, odds ratio" else "")
}
