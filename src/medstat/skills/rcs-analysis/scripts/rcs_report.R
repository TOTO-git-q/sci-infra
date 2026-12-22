# rcs_report.R -- turn a fitted RCS analysis into Methods / Results / legend text.
# ASCII only (see rcs_core.R).
#
# The point of generating prose here rather than leaving it to the model is that
# the sentences must agree with the numbers, and the two most common errors in
# the published literature are exactly disagreements: a "35% decrease" next to
# HR 1.35, and a knot count that does not match the list of percentiles. Both
# are impossible if the sentence is built from the fitted object.

.pfmt <- function(p) {
  if (is.null(p) || is.na(p)) return("not estimable")
  if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)
}
.pbare <- function(p) {
  if (is.null(p) || is.na(p)) return("NA")
  if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}
# "P = <0.001" is a formatting bug that appears in a lot of submitted manuscripts.
# Emit either "P < 0.001" or "P = 0.0xx", never a mixture.
.peq <- function(p, prefix = "P") {
  if (is.null(p) || is.na(p)) return(sprintf("%s not estimable", prefix))
  if (p < 0.001) sprintf("%s < 0.001", prefix) else sprintf("%s = %.3f", prefix, p)
}
.ucfirst <- function(s) if (!nzchar(s)) s else paste0(toupper(substring(s, 1, 1)), substring(s, 2))
# "an U-shaped" is wrong: the article follows pronunciation, not spelling, and
# "U" is said "you". Same for "uni-"/"eu-" words.
.an <- function(word) {
  if (grepl("^[Uu]-", word) || grepl("^(uni|use|eu)", word, ignore.case = TRUE)) return("a")
  if (grepl("^[aeiouAEIOU]", word)) "an" else "a"
}
# "-2.80--1.32" is unreadable. Use an en-dash range only when both bounds are
# positive; otherwise spell out "to".
.ci <- function(lo, hi, digits = 2) {
  if (lo < 0 || hi < 0) sprintf("%.*f to %.*f", digits, lo, digits, hi)
  else sprintf("%.*f-%.*f", digits, lo, digits, hi)
}

# Round a cut-point to the precision the measurement actually has, instead of
# printing 9.104 for something measured to one decimal.
.smart_round <- function(v, x) {
  spread <- diff(range(x, na.rm = TRUE))
  digits <- if (spread > 500) 0 else if (spread > 50) 1 else if (spread > 5) 2 else 3
  round(v, digits)
}

.effect_word <- function(model) switch(model,
  cox = "hazard ratio", logistic = "odds ratio", poisson = "rate ratio", linear = "mean difference")
.effect_abbr <- function(model) switch(model,
  cox = "HR", logistic = "OR", poisson = "RR", linear = "beta")
# The null value is 1 on a ratio scale and 0 on a difference scale. Hardcoding
# "1.00" made the linear-model legend contradict the figure it described.
.null_value <- function(model) if (model == "linear") "0" else "1.00"

.knot_sentence <- function(obj, exposure_label = NULL) {
  exposure_label <- exposure_label %||% obj$exposure
  # Guarantee the count and the percentile list can never disagree.
  sprintf("%d knots placed at the %s percentiles of the %s distribution (corresponding to %s)",
          obj$nk,
          .oxford(sprintf("%s", .ordinal(obj$knot_pct))),
          exposure_label,
          paste(sprintf("%.4g", obj$knots), collapse = ", "))
}
# Percentile labels from point_contrasts() look like "P10"; recover the bare
# number so prose can say "the 10th percentile" instead of repeating "P10".
.pct_num_from_label <- function(lb) suppressWarnings(as.numeric(sub("^P", "", lb)))

# A fixed "%.1f%%" rounds a genuinely small-but-nonzero AIC range percentage
# (e.g. 0.044%) down to the misleading "0.0%", which reads as "no
# difference at all" when there was a 7-point difference driving the
# sentence. Use enough decimals to keep at least one significant figure
# visible instead of a fixed count that erases small values.
.pct_disp <- function(p, digits = 1) {
  if (is.na(p)) return("NA")
  v <- 100 * p
  if (v > 0 && v < 10^(-digits)) digits <- ceiling(-log10(v)) + 1
  sprintf("%.*f%%", digits, v)
}

#' Render a data.frame as a GitHub-flavoured markdown pipe table. Every column
#' is coerced to character first (numeric columns are formatted as a whole
#' vector so decimal alignment matches what print.data.frame would have shown)
#' so a Markdown viewer -- GitHub, VS Code preview, a submission system's rich
#' text box -- renders aligned columns instead of console output collapsed
#' into one run-on paragraph.
md_table <- function(df) {
  if (is.null(df) || !nrow(df)) return("(no rows)")
  cols <- names(df)
  body <- do.call(cbind, lapply(df, function(v) {
    if (is.numeric(v)) format(v, trim = TRUE) else as.character(v)
  }))
  header <- paste0("| ", paste(cols, collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", length(cols)), collapse = " | "), " |")
  rows <- apply(body, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  paste(c(header, sep, rows), collapse = "\n")
}

#' A presentation-only copy of the point-contrasts table for the draft. The
#' CSV (rcs_point_contrasts.csv) keeps full machine precision -- this is the
#' formatting step the threshold table already got (fmt_eff()/.pfmt()) but the
#' point-contrast block never did, so "2.119496 / 7.181557e-13" sat next to a
#' threshold table already printed as "1.019 (1.009 to 1.029) / <0.001" in the
#' same draft.
format_points_table <- function(points, ratio) {
  digits <- if (ratio) 2 else 3
  data.frame(
    Comparison = points$comparison,
    Estimate = sprintf("%.*f", digits, points$estimate),
    `95% CI` = mapply(function(lo, hi) .ci(lo, hi, digits), points$lower, points$upper),
    `P value` = vapply(points$p_value, .pbare, character(1)),
    check.names = FALSE, stringsAsFactors = FALSE)
}
.ordinal <- function(p) {
  s <- ifelse(abs(p - round(p)) < 1e-8, sprintf("%d", round(p)), sprintf("%.1f", p))
  n <- suppressWarnings(as.integer(round(p)))
  suf <- ifelse(n %% 100 %in% 11:13, "th",
         ifelse(n %% 10 == 1, "st", ifelse(n %% 10 == 2, "nd", ifelse(n %% 10 == 3, "rd", "th"))))
  paste0(s, suf)
}
.oxford <- function(v) {
  if (length(v) == 1) return(v)
  if (length(v) == 2) return(paste(v, collapse = " and "))
  paste0(paste(v[-length(v)], collapse = ", "), ", and ", v[length(v)])
}

#' Methods paragraph, English.
#'
#' labels: optional list(exposure=, outcome=, covars=) of human-readable
#' display names; falls back to the raw column names in obj when NULL (with
#' no warning here -- run_rcs.R is the layer that warns, once, at the CLI
#' boundary).
#'
#' prose_verbosity: "terse" (default) matches the applied literature's own
#' convention -- practically no published RCS paper prints the inflection
#' point's CI or a full sentence on the Davies test in Methods/Results, even
#' though every reviewed paper reports the CI and the test in a table. Terse
#' mode keeps every number in _results.json/_threshold_table.csv (nothing is
#' dropped or hidden) and only shortens the PROSE. "full" restores the
#' inline repetition for anyone who wants it.
methods_en <- function(obj, curve, thr = NULL, diag = NULL, sens = NULL,
                       ref_basis = "the median", software = NULL, alpha = 0.05,
                       labels = NULL, prose_verbosity = c("terse", "full")) {
  prose_verbosity <- match.arg(prose_verbosity)
  labels <- labels %||% list(exposure = obj$exposure, outcome = obj$outcome, covars = obj$covars)
  ref <- attr(curve, "ref"); rng <- attr(curve, "trunc_range")
  eff <- .effect_abbr(obj$model)
  # #2: a bare paste(..., collapse=", ") never inserts "and" before the last
  # item ("age, sex, smoking" instead of "age, sex, and smoking"). .oxford()
  # already existed and was already used for the knot-percentile list; it was
  # just never called here.
  cov_txt <- if (length(labels$covars)) .oxford(labels$covars) else "no additional covariates"
  mname <- switch(obj$model, cox = "Cox proportional hazards", logistic = "logistic",
                  poisson = "Poisson", linear = "linear")

  p <- character(0)
  ref_ci_clause <- if (prose_verbosity == "full") {
    " and the confidence interval has zero width by construction"
  } else ""
  p <- c(p, sprintf(paste0(
    "Restricted cubic splines (RCS) were used to model the dose-response relationship between %s and %s ",
    "flexibly within a multivariable %s regression model. Splines were fitted with %s. ",
    "The number and location of knots were pre-specified following Harrell's recommendations and were not ",
    "selected on the basis of model fit to the outcome. %s of %s (%s) was set as the reference value, at which the ",
    "%s equals %s%s. Models were adjusted for %s."),
    labels$exposure, labels$outcome, mname, .knot_sentence(obj, labels$exposure),
    .ucfirst(ref_basis), labels$exposure, sprintf("%.4g", ref), .effect_word(obj$model),
    .null_value(obj$model), ref_ci_clause, cov_txt))

  nl_method <- if (is.finite(obj$p_nonlinear_lrt$p)) {
    "a likelihood ratio test comparing the spline model with the corresponding model containing only the linear term"
  } else {
    "a joint Wald test of the non-linear spline terms (a likelihood ratio test is not available under the weighted/robust variance estimator)"
  }
  p <- c(p, sprintf(paste0(
    "Two P values are reported. P-overall comes from a joint Wald test of all %d spline terms (%d degrees of ",
    "freedom) and tests whether any association is present. P-non-linearity comes from %s (%d degrees of freedom) ",
    "and tests departure from linearity; it does not test for the existence of a threshold and does not locate one."),
    obj$nk - 1, obj$nk - 1, nl_method, obj$nk - 2))

  if (!is.null(sens) && !is.null(sens$table)) {
    p <- c(p, sprintf(paste0(
      "Robustness to the spline specification was examined by refitting the model with %s knots and comparing ",
      "the resulting curves and Akaike information criterion values."),
      .oxford(as.character(sens$table$n_knots))))
    # #4b: the applied literature always closes a sensitivity analysis with a
    # verdict sentence ("...remained robust"), never just a bare AIC column.
    # The verdict itself comes from a pre-specified rule in
    # knot_sensitivity_verdict() (rcs_core.R), not a judgment call made here.
    if (!is.null(sens$verdict) && !is.na(sens$verdict)) {
      p <- c(p, if (identical(sens$verdict, "robust")) {
        sprintf(paste0(
          "The Akaike information criterion ranged by %.1f points (%s of the smallest value) across knot ",
          "counts, indicating the fitted shape was robust to the choice of knot number."),
          sens$aic_range, if (is.finite(sens$aic_range_pct)) .pct_disp(sens$aic_range_pct) else "not computable")
      } else {
        sprintf(paste0(
          "The Akaike information criterion ranged by %.1f points (%s of the smallest value) across knot ",
          "counts; because this exceeds the pre-specified robustness threshold, the fitted shape should be ",
          "interpreted with caution with respect to the choice of knot number."),
          sens$aic_range, if (is.finite(sens$aic_range_pct)) .pct_disp(sens$aic_range_pct) else "not computable")
      })
    }
  }

  if (!is.null(thr)) {
    seg <- switch(obj$model, cox = "two-piecewise Cox proportional hazards",
                  logistic = "segmented logistic", poisson = "segmented Poisson",
                  linear = "two-piecewise linear")
    davies_clause <- if (is.finite(thr$davies_p %||% NA)) {
      if (prose_verbosity == "full") {
        paste0(". Because the cut-point was estimated from the data, the existence of a change in slope was ",
              "additionally assessed with the Davies test, which accounts for the unidentified cut-point ",
              "under the null hypothesis.")
      } else {
        # Terse: a subordinate clause rather than a standalone sentence -- no
        # published full-text example in this suite's evidence set gives the
        # Davies test its own sentence in Methods; it rides along on the one
        # that describes the threshold model.
        paste0("; because the cut-point was estimated from the data, a Davies test (which accounts for the ",
              "unidentified cut-point under the null hypothesis) was additionally used to assess the change ",
              "in slope.")
      }
    } else "."
    src <- thr$ci_source %||% "none"
    # Methods must name the estimator that produced the number the paper prints.
    # When the reported cut comes from the segmented fit, describing it as the
    # maximiser of a log-likelihood scan is simply the wrong method sentence --
    # the scan only supplied the starting value.
    if (src == "segmented") {
      s <- sprintf(paste0(
        "Because the association departed from linearity, a threshold analysis was performed. The inflection point ",
        "was estimated by segmented regression (Muggeo's iterative method), initialized from a scan of candidate ",
        "turning points between the %s and %s percentiles of %s. A %s regression model was then fitted on either ",
        "side of the estimated inflection point, and a log-likelihood ratio test compared this model with the ",
        "corresponding single-line model%s"),
        .ordinal(10), .ordinal(90), labels$exposure, seg, davies_clause)
    } else {
      s <- sprintf(paste0(
        "Because the association departed from linearity, a threshold analysis was performed. The inflection point ",
        "was located by a recursive algorithm that scanned candidate turning points between the %s and %s percentiles ",
        "of %s and selected the value maximizing the model log-likelihood. A %s regression model was then fitted on ",
        "either side of the inflection point, and a log-likelihood ratio test compared this model with the ",
        "corresponding single-line model%s"),
        .ordinal(10), .ordinal(90), labels$exposure, seg, davies_clause)
    }
    if (all(is.finite(thr$cut_ci)) && src == "bootstrap") {
      s <- paste(s, sprintf("A 95%% confidence interval for the inflection point was obtained from %d bootstrap resamples.",
                            thr$n_boot))
    } else if (all(is.finite(thr$cut_ci)) && src == "segmented") {
      s <- paste(s, paste0("A 95% confidence interval for the inflection point was obtained from the same ",
                           "segmented fit (Muggeo's method)."))
    }
    p <- c(p, s)
  }

  if (!is.null(diag)) {
    dd <- character(0)
    if (obj$model == "cox" && is.finite(diag$ph_global_p)) {
      dd <- c(dd, sprintf("The proportional hazards assumption was assessed with scaled Schoenfeld residuals (global P %s)",
                          .pfmt(diag$ph_global_p)))
    }
    if (is.finite(diag$events_per_parameter)) {
      dd <- c(dd, sprintf("the full model estimated %d parameters from %d %s (%.1f per parameter)",
                          diag$n_parameters, if (is.na(diag$n_events)) diag$n else diag$n_events,
                          if (is.na(diag$n_events)) "observations" else "events",
                          diag$events_per_parameter))
    }
    if (length(dd)) p <- c(p, paste0(paste(dd, collapse = "; "), "."))
  }

  p <- c(p, sprintf(paste0(
    "Curves are displayed between the %s and %s percentiles of %s (%.4g to %.4g); estimates outside this range rely on ",
    "the linearity constraint imposed on the spline tails and are not interpreted. %s"),
    .ordinal(1), .ordinal(99), labels$exposure, rng[1], rng[2],
    software %||% sprintf("Analyses were performed in R %s.%s using the Hmisc, survival and ggplot2 packages; a two-sided P < %.2f was considered statistically significant.",
                          R.version$major, R.version$minor, alpha)))

  if (isTRUE(obj$survey)) {
    # Name only the design elements this run actually received: claiming strata/
    # PSUs on a weights-only design is a false Methods statement (RC-13's target,
    # validate-survey BUG-09 pattern).
    els <- c("sampling weights",
             if (!is.null(obj$svy_strata)) "strata",
             if (!is.null(obj$svy_psu)) "primary sampling units")
    els_txt <- if (length(els) == 1L) els else
      paste0(paste(els[-length(els)], collapse = ", "), " and ", els[length(els)])
    p <- c(p, paste0("All estimates, including the spline curve, incorporate the complex survey design ",
                     "(", els_txt, "), so that the figure and the ",
                     "regression tables come from the same weighted model."))
  }
  paste(p, collapse = " ")
}

#' Results paragraph, English. Shape wording and the sign of every percentage
#' are derived from the estimates, never asserted.
#'
#' labels / prose_verbosity: see methods_en().
results_en <- function(obj, curve, shape, thr = NULL, points = NULL, alpha = 0.05,
                       labels = NULL, prose_verbosity = c("terse", "full")) {
  prose_verbosity <- match.arg(prose_verbosity)
  labels <- labels %||% list(exposure = obj$exposure, outcome = obj$outcome, covars = obj$covars)
  eff <- .effect_abbr(obj$model); effw <- .effect_word(obj$model)
  ratio <- isTRUE(attr(curve, "ratio"))
  p_ov <- obj$p_overall$p
  p_nl <- if (is.finite(obj$p_nonlinear_lrt$p)) obj$p_nonlinear_lrt$p else obj$p_nonlinear_wald$p
  out <- character(0)

  # Whether the association is "significant" is read off P-overall, not assumed.
  ov_sig <- is.finite(p_ov) && p_ov < alpha
  if (is.finite(p_nl) && p_nl >= alpha) {
    # Deliberately does NOT say "the association was linear": failing to reject is
    # not evidence of linearity, and reviewers do call this out.
    out <- c(out, sprintf(paste0(
      "In the fully adjusted model there was %s between %s and %s (P-overall %s), ",
      "with no statistical evidence of departure from linearity (P-non-linearity %s); the spline curve was ",
      "approximately monotonic across the observed range (Figure 1)."),
      if (ov_sig) "a significant overall association" else "no significant overall association",
      labels$exposure, labels$outcome, .pfmt(p_ov), .pfmt(p_nl)))
  } else {
    inverted <- grepl("inverted", shape$shape)
    turn <- .smart_round(if (inverted) shape$peak else shape$nadir, obj$x)
    outcome_word <- switch(obj$model,
                           cox = "risk", poisson = "rate", logistic = "odds",
                           linear = sprintf("value of %s", labels$outcome))
    extremum <- sprintf("the %s %s was observed at %s of approximately %s",
                        if (inverted) "highest" else "lowest", outcome_word,
                        labels$exposure, turn)
    out <- c(out, sprintf(paste0(
      "In the fully adjusted model, the restricted cubic spline analysis showed %s ",
      "between %s and %s (P-overall %s) that departed significantly from linearity (P-non-linearity %s), describing ",
      "%s %s dose-response relationship (Figure 1); %s."),
      if (ov_sig) "a significant overall association" else "an overall association that did not reach significance",
      labels$exposure, labels$outcome, .pfmt(p_ov), .pfmt(p_nl), .an(shape$shape), shape$shape, extremum))
  }

  if (!is.null(points) && nrow(points)) {
    pr <- points[1, ]
    ref_val <- attr(curve, "ref")
    # #6: --contrast-at used to leave "20 (20)" here (label and value were the
    # same number with no name attached). Build the phrase from the label/
    # value/kind columns point_contrasts() now returns instead of parsing the
    # "comparison" text column, so a value contrast reads "a BMI of 20" and a
    # percentile contrast reads "the 10th percentile of BMI (22.28)" -- the
    # number appears exactly once either way, always attached to a name.
    at_mode <- isTRUE(attr(points, "at_mode"))
    contrast_phrase <- if (at_mode) {
      sprintf("%s %s of %s", .an(labels$exposure), labels$exposure, pr$label)
    } else {
      pctnum <- .pct_num_from_label(pr$label)
      if (is.finite(pctnum)) {
        sprintf("the %s percentile of %s (%.4g)", .ordinal(pctnum), labels$exposure, pr$value)
      } else {
        sprintf("%s of %s (%.4g)", pr$label, labels$exposure, pr$value)
      }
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

  if (!is.null(thr)) {
    cut <- .smart_round(thr$cut, obj$x)
    # #3+#5: no full-text-verified paper in this suite's evidence set repeats
    # the inflection point's CI inline in Results (it lives in the threshold
    # table). Terse (default) matches that; --prose-verbosity full restores
    # it. The number itself is never dropped -- it is always in
    # _results.json and _threshold_table.csv regardless of this setting.
    ci_txt <- if (prose_verbosity == "full" && all(is.finite(thr$cut_ci))) sprintf("95%% CI %s to %s; ",
                    .smart_round(thr$cut_ci[1], obj$x), .smart_round(thr$cut_ci[2], obj$x)) else ""
    lrt_ok <- is.finite(thr$lrt_p)
    # Under a design the likelihood ratio test does not exist; the design-based
    # Wald test on the slope difference is what decides significance there.
    sig <- if (lrt_ok) thr$lrt_p < alpha else (is.finite(thr$diff_p) && thr$diff_p < alpha)
    lead <- if (sig) "Threshold analysis identified an inflection point"
            else "Exploratory threshold analysis suggested a potential inflection point"
    test_txt <- if (lrt_ok) sprintf("P for log-likelihood ratio test %s", .pfmt(thr$lrt_p))
                else sprintf("design-based Wald P for a change in slope %s", .pfmt(thr$diff_p))
    out <- c(out, sprintf("%s at %s = %s (%s%s; Table 2).",
                          lead, labels$exposure, cut, ci_txt, test_txt))

    # Ratio and difference scales need different sentences, not a shared skeleton
    # with a phrase slotted in: "a a change of 0.0814 risk of weight" was the result
    # of trying. Direction words are derived from the estimate either way, so
    # "35% lower" can never sit next to a ratio above 1.
    seg_clause <- function(v, p, position) {
      if (ratio) {
        sprintf("%s each 1-unit increment in %s was associated with %s %s %s of %s (%s %.2f, 95%% CI %s; %s)",
                position, labels$exposure, .an(pct_phrase(v[1])), pct_phrase(v[1]),
                switch(obj$model, cox = "risk", poisson = "rate", logistic = "odds", "value"),
                labels$outcome, eff, v[1], .ci(v[2], v[3]), .peq(p))
      } else {
        sprintf("%s each 1-unit increment in %s was associated with a change of %+.3g in %s (95%% CI %s; %s)",
                position, labels$exposure, v[1], labels$outcome, .ci(v[2], v[3], 3), .peq(p))
      }
    }
    out <- c(out, sprintf("%s, whereas %s.",
                          .ucfirst(seg_clause(thr$slope1, thr$slope1_p, "below the inflection point,")),
                          seg_clause(thr$slope2, thr$slope2_p, "above it,")))

    dif_sig <- is.finite(thr$diff_p) && thr$diff_p < alpha
    out <- c(out, sprintf("The difference in slope on either side of the inflection point was %s (%s %.3f, 95%% CI %s; %s).",
                          if (dif_sig) "statistically significant" else "not statistically significant",
                          if (ratio) "ratio of the two slopes" else "difference between the two slopes",
                          thr$diff[1], .ci(thr$diff[2], thr$diff[3], 3), .peq(thr$diff_p)))

    # The spline turning point and the two-piecewise break-point are different
    # estimands and routinely differ. Saying so pre-empts the reviewer who spots
    # two different "turning points" in the same paragraph. Use the peak for an
    # inverted-U curve; the nadir there is a boundary value and means nothing.
    #
    # #10: the gate below used to divide by diff(range(obj$x)) -- the FULL,
    # untruncated data range, which extreme outliers can inflate well past the
    # truncated 1st-99th-percentile range everything else in the output (the
    # plot, "Curves are displayed between the..." in Methods) is drawn on.
    # An inflated denominator raises the 5% threshold and can suppress this
    # explanatory sentence exactly when two visibly different turning-point
    # numbers appear in the same paragraph with no note that they are
    # different estimands. Gate on the truncated range instead, so the
    # threshold tracks what the reader is actually looking at.
    inv <- grepl("inverted", shape$shape)
    turn_v <- if (inv) shape$peak else shape$nadir
    trunc_rng <- attr(curve, "trunc_range")
    if (is.finite(turn_v) && abs(turn_v - thr$cut) > 0.05 * diff(trunc_rng)) {
      out <- c(out, sprintf(paste0(
        "The %s point of the spline curve (%s) and the inflection point of the two-piecewise model (%s) are ",
        "different quantities: the former is the %s of a smooth curve, the latter the point at which two ",
        "straight lines meet. Their divergence reflects the curvature of the association rather than a contradiction."),
        if (inv) "highest" else "lowest", .smart_round(turn_v, obj$x), cut,
        if (inv) "maximum" else "minimum"))
    }
    if (!sig) {
      out <- c(out, sprintf(paste0("Because the %s did not reach conventional statistical significance, ",
                                   "this inflection point should be regarded as preliminary and hypothesis-generating, ",
                                   "and requires external validation before any clinical application."),
                            if (lrt_ok) "likelihood ratio test" else "design-based test for a change in slope"))
    }
    if (!lrt_ok) {
      out <- c(out, paste0("Under the complex survey design the likelihood ratio test is not defined, so the ",
                           "change in slope at the inflection point was tested with a design-based Wald test; ",
                           "the inflection point itself remains a data-derived quantity."))
    }
    if (is.finite(thr$davies_p %||% NA) && thr$davies_p >= alpha && sig) {
      out <- c(out, sprintf(paste0("The Davies test, which accounts for the fact that the cut-point was estimated from ",
                                   "the data, did not support the existence of a change in slope (P %s); the threshold ",
                                   "result is therefore reported as exploratory."), .pfmt(thr$davies_p)))
    }
  }
  paste(out, collapse = " ")
}

#' Figure legend covering the eight elements reviewers check for.
legend_en <- function(obj, curve, thr = NULL, layout = "overlay", knot_style = "tick", labels = NULL, show_hist = TRUE) {
  labels <- labels %||% list(exposure = obj$exposure, outcome = obj$outcome, covars = obj$covars)
  ref <- attr(curve, "ref"); rng <- attr(curve, "trunc_range")
  effw <- .effect_word(obj$model)
  p_ov <- obj$p_overall$p
  p_nl <- if (is.finite(obj$p_nonlinear_lrt$p)) obj$p_nonlinear_lrt$p else obj$p_nonlinear_wald$p
  cut_txt <- if (!is.null(thr)) sprintf(" The red vertical dashed line marks the inflection point identified in the threshold analysis (%s).",
                                        .smart_round(thr$cut, obj$x)) else ""
  ratio <- isTRUE(attr(curve, "ratio"))
  sprintf(paste0(
    "Figure 1. Multivariable-adjusted restricted cubic spline curve for the association between %s and %s. ",
    "The solid line represents the adjusted %s and the shaded area the corresponding 95%% confidence interval. ",
    "Restricted cubic splines with %s were used. %s was set as the reference value (%s = %s, horizontal dashed line), ",
    "at which the confidence interval has zero width by construction; the vertical dashed line marks the reference value ",
    "and %s.%s%s ",
    "%sThe x-axis is truncated at the 1st and 99th percentiles (%.4g to %.4g). Models were adjusted for %s.%s ",
    "%s; %s. Abbreviations: CI, confidence interval%s."),
    labels$exposure, labels$outcome, effw, .knot_sentence(obj, labels$exposure), sprintf("%.4g", ref),
    .effect_abbr(obj$model), .null_value(obj$model),
    switch(knot_style,
           tick = "the short tick marks on the lower axis mark the knot positions",
           line = "the vertical dotted lines mark the knots",
           none = sprintf("the knots are located at %s", paste(sprintf("%.4g", obj$knots), collapse = ", "))),
    cut_txt,
    if (isTRUE(show_hist)) sprintf(" The distribution of %s in the study population is shown as a histogram %s.", labels$exposure,
                                   if (layout == "overlay") "against the secondary y-axis" else "in the lower panel") else "",
    if (ratio) "The y-axis is on a logarithmic scale. " else "",
    rng[1], rng[2],
    # #2: this was the second of the two un-oxford'd paste(collapse=", ")
    # call sites (the other is methods_en's cov_txt).
    if (length(labels$covars)) .oxford(labels$covars) else "no additional covariates",
    if (isTRUE(obj$survey)) " Estimates are weighted to account for the complex survey design." else "",
    .peq(p_ov, "P-overall"), .peq(p_nl, "P-non-linearity"),
    if (obj$model == "cox") "; HR, hazard ratio" else if (obj$model == "logistic") "; OR, odds ratio" else "")
}

#' Threshold-effect table in the layout used by the applied literature.
threshold_table <- function(obj, thr, labels = NULL) {
  labels <- labels %||% list(exposure = obj$exposure)
  eff <- .effect_abbr(obj$model)
  cut <- .smart_round(thr$cut, obj$x)
  ci  <- if (all(is.finite(thr$cut_ci))) sprintf("%s to %s", .smart_round(thr$cut_ci[1], obj$x),
                                                 .smart_round(thr$cut_ci[2], obj$x)) else "not estimated"
  f <- function(v) sprintf("%.3f (%.3f to %.3f)", v[1], v[2], v[3])
  data.frame(
    # #9: the applied literature (2/2 full-text-verified exemplars) writes the
    # cut-point value directly into the row label ("UHR < 10.23"), not a
    # placeholder symbol the reader has to look up on another row ("bmi < K").
    # The value itself still gets its own row too (with its CI), so nothing is
    # lost -- the symbol is just gone.
    Term = c(sprintf("Fitting by standard linear model: %s, per 1-unit increment", labels$exposure),
             "Fitting by two-piecewise model",
             "  Inflection point",
             sprintf("  %s < %s, per 1-unit increment", labels$exposure, cut),
             sprintf("  %s >= %s, per 1-unit increment", labels$exposure, cut),
             if (obj$model == "linear") "  Effect difference (slope2 - slope1)" else "  Effect ratio (slope2 / slope1)",
             "P for log-likelihood ratio test",
             "P for Davies test (cut-point-adjusted)"),
    Estimate = c(f(thr$single), "", sprintf("%s (95%% CI %s)", cut, ci),
                 f(thr$slope1), f(thr$slope2), f(thr$diff), "", ""),
    P_value = c(.pbare(thr$single_p), "", "", .pbare(thr$slope1_p), .pbare(thr$slope2_p),
                .pbare(thr$diff_p), .pbare(thr$lrt_p), .pbare(thr$davies_p %||% NA)),
    stringsAsFactors = FALSE, check.names = FALSE)
}

#' Chinese Methods/Results. Written out rather than machine-translated because
#' the Chinese-language convention has its own fixed phrasing.
#'
#' labels: same optional list(exposure=, outcome=, covars=) as the English
#' generators; the covariate list keeps the existing Chinese enumeration-comma
#' convention (gap report SS6 item 4: two styles are both common in NHANES
#' papers, not a defect either way), just applied to the display names.
methods_cn <- function(obj, curve, thr = NULL, labels = NULL) {
  labels <- labels %||% list(exposure = obj$exposure, outcome = obj$outcome, covars = obj$covars)
  ref <- attr(curve, "ref"); rng <- attr(curve, "trunc_range")
  pct <- paste(sub("\\.0$", "", sprintf("%.1f", obj$knot_pct)), collapse = "、")
  s <- sprintf(paste0(
    "采用限制性立方样条（restricted cubic spline，RCS）拟合 %s 与 %s 的剂量-反应关系，",
    "节点数取 %d，位置为 %s 分布的第 %s 百分位数（对应取值 %s），",
    "节点数与位置均为事前指定。以 %s = %.4g 为参照值，在该点处效应量恒为 %s 且置信区间宽度为 0（构造性结果）。",
    "模型校正 %s。同时报告两个 P 值：P-overall（全部 %d 个样条项的联合 Wald 检验，",
    "df = %d）与 P-non-linearity（%s，df = %d）。后者检验的是是否偏离线性，",
    "它不检验阈值是否存在，也不定位拐点。曲线绘制范围截至第 1~99 百分位数（%.4g~%.4g）。"),
    labels$exposure, labels$outcome, obj$nk, labels$exposure, pct,
    paste(sprintf("%.4g", obj$knots), collapse = "、"),
    labels$exposure, ref, .null_value(obj$model),
    if (length(labels$covars)) paste(labels$covars, collapse = "、") else "无额外协变量",
    obj$nk - 1, obj$nk - 1,
    if (is.finite(obj$p_nonlinear_lrt$p)) "似然比检验，比较样条模型与仅含线性项的模型" else "非线性样条项的联合 Wald 检验",
    obj$nk - 2, rng[1], rng[2])
  if (!is.null(thr)) {
    s <- if (isTRUE(obj$survey)) {
      paste0(s, "当提示非线性时，进一步拟合两段式回归模型（同样纳入抽样设计），拐点由递归算法在第 10~90 百分位数",
             "区间内搜索确定；加权条件下对数似然比检验与 Davies 检验均不成立，斜率变化改用基于设计的 Wald 检验。")
    } else {
      paste0(s, "当提示非线性时，进一步拟合两段式回归模型，拐点由递归算法在第 10~90 百分位数区间内搜索对数似然",
             "最大值确定，并用对数似然比检验比较两段式模型与单一线性模型；因切点由数据估计得到，另报告 Davies ",
             "检验与拐点的 95% 置信区间。")
    }
  }
  if (isTRUE(obj$survey)) {
    s <- paste0(s, "全部估计（含样条曲线与阈值分析）均纳入复杂抽样设计（抽样权重、分层与初级抽样单元），",
                "因此图与表来自同一个加权模型；加权条件下似然比检验不成立，非线性检验改用基于设计的 Wald 检验。")
  }
  s
}

results_cn <- function(obj, curve, shape, thr = NULL, alpha = 0.05, labels = NULL) {
  labels <- labels %||% list(exposure = obj$exposure, outcome = obj$outcome, covars = obj$covars)
  p_ov <- obj$p_overall$p
  p_nl <- if (is.finite(obj$p_nonlinear_lrt$p)) obj$p_nonlinear_lrt$p else obj$p_nonlinear_wald$p
  shape_cn <- c("linear" = "近似单调", "U-shaped" = "U 形",
                "U-shaped (shallow)" = "浅 U 形", "inverted U-shaped" = "倒 U 形",
                "J-shaped" = "J 形", "inverse J-shaped" = "反 J 形",
                "L-shaped (saturation)" = "L 形（饱和效应）",
                "inverse L-shaped (saturation)" = "反 L 形（饱和效应）",
                "monotonic increasing (non-linear)" = "非线性单调上升",
                "monotonic decreasing (non-linear)" = "非线性单调下降",
                "linear (positive)" = "近似线性上升",
                "linear (inverse)" = "近似线性下降")
  sw <- unname(shape_cn[shape$shape])
  if (is.na(sw)) sw <- shape$shape
  ov_sig <- is.finite(p_ov) && p_ov < alpha
  if (is.finite(p_nl) && p_nl >= alpha) {
    s <- sprintf(paste0("调整全部协变量后，%s 与 %s %s（P-overall %s）；",
                        "未观察到偏离线性的统计学证据（P-non-linearity %s），样条曲线在观测范围内%s（图 1）。"),
                 labels$exposure, labels$outcome,
                 if (ov_sig) "存在显著的总体关联" else "的总体关联未达统计学显著",
                 .peq(p_ov, "P-overall"), .peq(p_nl, "P-non-linearity"), sw)
  } else {
    inv <- grepl("inverted", shape$shape)
    turn <- .smart_round(if (inv) shape$peak else shape$nadir, obj$x)
    s <- sprintf(paste0("调整全部协变量后，%s 与 %s 呈非线性关联（P-overall %s，P-non-linearity %s），",
                        "曲线呈%s，%s约在 %s = %s（图 1）。"),
                 labels$exposure, labels$outcome, .pbare(p_ov), .pbare(p_nl), sw,
                 if (inv) "最高点" else "最低点", labels$exposure, turn)
  }
  if (!is.null(thr)) {
    lrt_ok <- is.finite(thr$lrt_p)
    sig <- if (lrt_ok) thr$lrt_p < alpha else (is.finite(thr$diff_p) && thr$diff_p < alpha)
    s <- paste0(s, sprintf(paste0("两段式回归提示拐点位于 %s = %s%s（%s）。",
                                  "拐点以下每增加 1 个单位，效应量为 %.3f（95%%CI %.3f~%.3f）；拐点以上为 %.3f（95%%CI %.3f~%.3f）。%s"),
                           labels$exposure, .smart_round(thr$cut, obj$x),
                           if (all(is.finite(thr$cut_ci))) sprintf("（95%%CI %s~%s）", .smart_round(thr$cut_ci[1], obj$x), .smart_round(thr$cut_ci[2], obj$x)) else "",
                           if (lrt_ok) paste0("对数似然比检验 ", .peq(thr$lrt_p))
                           else paste0("基于设计的斜率变化 Wald 检验 ", .peq(thr$diff_p)),
                           thr$slope1[1], thr$slope1[2], thr$slope1[3],
                           thr$slope2[1], thr$slope2[2], thr$slope2[3],
                           if (!sig) "因该检验未达到统计学显著性，该拐点仅作为探索性结果，不得写入摘要结论。" else ""))
  }
  s
}
