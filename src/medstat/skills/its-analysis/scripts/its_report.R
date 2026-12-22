# its_report.R -- QC guardrail report (IT-01..IT-20) and Methods/Results/
# Limitations/figure-legend draft assembly for its-analysis. ASCII only on
# purpose (CONVENTIONS.md sec 2). Requires report_engine.R/render_md.R
# already source()'d (declares fmt_p/fmt_ci/declare_template/fill).
#
# Every IT-xx row cites the P2-its-analysis.md section it comes from.
# IT-01/IT-02 are enforced UPSTREAM as hard MS_* stops (its_core.R); their
# rows here are compliance confirmations, mirroring dose-response-meta's
# DR-03/DR-04 convention -- a reviewer reading qc/*_qc.md should not see a
# gap where a rule was checked but never mentioned.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

fmt_est_ci <- function(est, lo, hi, digits = 3) sprintf("%.*f (%s)", digits, est, fmt_ci(lo, hi, digits = digits))

.IT_BLOCKING_IDS <- character(0)  # only MS_* hard stops block; every IT-xx is high/low/info (P2 sec 10.4)

.it_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && severity == "high",
             message = message, stringsAsFactors = FALSE)
}

#' Build the IT-01..IT-20 guardrail table. `ctx` is a named list assembled
#' by run_its.R from the run it just performed.
build_qc <- function(ctx) {
  rows <- list()

  rows$IT01 <- .it_row("IT-01", "error", FALSE, sprintf(
    "The intervention time (resolved to time index %d of %d) lies inside the observed series with observations on both sides -- enforced upstream as MS_INVALID_INTERVENTION_TIME if not.", ctx$tp, ctx$n))

  rows$IT02 <- .it_row("IT-02", "error", FALSE, sprintf(
    "Both segments have >= 3 time points and the fitted model's residual degrees of freedom are > 0 (pre=%d, post=%d, residual df=%s) -- enforced upstream as MS_INSUFFICIENT_TIMEPOINTS if not.",
    ctx$n_pre, ctx$n_post, ctx$resid_df %||% "NA"))

  min_seg <- min(ctx$n_pre, ctx$n_post)
  trig03_high <- min_seg >= 3 && min_seg <= 7
  trig03_low <- min_seg >= 8 && min_seg <= 11
  rows$IT03 <- .it_row("IT-03", if (trig03_high) "high" else "low", trig03_high || trig03_low, if (trig03_high || trig03_low) sprintf(
    "The smaller segment has %d time points. A minimum of 8 before and 8 after is the commonly cited requirement (Penfold & Zhang 2013, PMID 24268083); simulation work suggests OLS is preferable to autocorrelation-corrected methods below 12 points (Turner 2021, PMID 34454418).", min_seg)
    else sprintf("Not triggered: the smaller segment has %d time points (>= 12).", min_seg))

  bal <- ctx$n_pre / max(ctx$n_post, 1)
  trig04 <- bal > 3 || bal < (1 / 3)
  rows$IT04 <- .it_row("IT-04", "low", trig04, if (trig04) sprintf(
    "The series is unbalanced (%d pre vs %d post). Unbalanced designs have lower power (Zhang 2011, PMID 21640554).", ctx$n_pre, ctx$n_post)
    else sprintf("Not triggered: pre/post balance is %d vs %d.", ctx$n_pre, ctx$n_post))

  trig05 <- ctx$n_gaps > 0 || ctx$n_dup > 0
  rows$IT05 <- .it_row("IT-05", "high", trig05, if (trig05) sprintf(
    "The series is not equally spaced: %d gap(s) at %s, modal interval %s%s. Time was recoded as a sequential counter; AR(1) structures were fitted with form = ~time so that gaps are respected.",
    ctx$n_gaps, if (length(ctx$gap_list)) paste(ctx$gap_list, collapse = "; ") else "(none)", format(ctx$modal_interval),
    if (ctx$n_dup > 0) sprintf("; %d duplicate time value(s) detected", ctx$n_dup) else "")
    else "Not triggered: the series is equally spaced with no duplicate time values.")

  rows$IT06 <- .it_row("IT-06", "info", !ctx$impact_model_user_specified, if (!ctx$impact_model_user_specified) sprintf(
    "No impact model was specified; the default %s model was used and recorded as not pre-specified. Specifying the impact model a priori is recommended (Lopez Bernal 2018, PMID 29885427).", ctx$impact_model)
    else sprintf("Not triggered: --impact-model %s was pre-specified by the user.", ctx$impact_model))

  ac_present <- isTRUE(ctx$autocorr_present)
  sev07 <- if (identical(ctx$se_method, "ols")) "high" else "info"
  rows$IT07 <- .it_row("IT-07", sev07, ac_present, if (ac_present) sprintf(
    "Residual autocorrelation detected (Durbin-Watson %.4f [%s], first-order autocorrelation %.4f).",
    ctx$diag$dw_stat, fmt_p(ctx$diag$dw_p, style = "full"), ctx$diag$rho1)
    else sprintf("Not triggered: no residual autocorrelation detected by the combined DW/ACF/Breusch-Godfrey rule (DW=%.4f).", ctx$diag$dw_stat %||% NA_real_))

  trig08 <- ctx$n < 24
  rows$IT08 <- .it_row("IT-08", "info", trig08, if (trig08) sprintf(
    "With %d time points the Durbin-Watson test has low power; a non-significant result does not establish the absence of autocorrelation (Turner 2021, PMID 34454418).", ctx$n)
    else sprintf("Not triggered: n=%d (>=24).", ctx$n))

  rows$IT09 <- .it_row("IT-09", "info", identical(ctx$hac_lag_source, "rule"), sprintf(
    "The Newey-West maximum lag was set to %d %s (%s). Automatic bandwidth selection (bwNeweyWest/bwAndrews) was never used.",
    ctx$hac_lag, ctx$time_unit_plural, switch(ctx$hac_lag_source, rule = "the conventional 4(n/100)^(2/9) rule", user = "pre-specified by the user", period = "the seasonal period")))

  rows$IT10 <- .it_row("IT-10", "high", isTRUE(ctx$se_disagree), if (isTRUE(ctx$se_disagree)) sprintf(
    "Estimation methods disagree on statistical significance at alpha = %s: %s. Both are reported (Turner 2021, PMID 34174809).",
    format(ctx$alpha), ctx$se_disagree_txt %||% "") else "Not triggered: the level/slope-change significance verdict agrees across the OLS/HAC/Prais-Winsten/GLS routes that were computed for this run.")

  disp <- ctx$dispersion
  trig11 <- !is.null(disp) && is.finite(disp) && disp > 1.2 && identical(ctx$family_requested, "poisson")
  rows$IT11 <- .it_row("IT-11", "high", trig11, if (trig11) sprintf(
    "Residual dispersion is %.4f; plain Poisson standard errors would be too small by a factor of %.4f if left unadjusted. Because --family poisson was explicitly requested, this run was fit as plain Poisson WITHOUT a quasi-Poisson scale adjustment (the default --family quasipoisson applies that adjustment automatically). See qc/*_family_comparison.md for a direct comparison of the two model-native intervals; note that if --se-method hac (the default) is in use, the reported interval is dispersion-invariant and is the same for either family regardless of this finding.",
    disp, sqrt(disp))
    else if (!is.null(disp) && is.finite(disp)) sprintf("Not triggered (or not applicable): dispersion=%.4f, family requested=%s.", disp, ctx$family_requested %||% "NA")
    else "Not applicable: continuous (Gaussian) outcome -- dispersion is not defined.")

  trig12 <- !is.null(disp) && is.finite(disp) && disp < 0.8
  rows$IT12 <- .it_row("IT-12", "low", trig12, if (trig12) sprintf(
    "Residual dispersion is %.4f (under-dispersion); the quasi-Poisson scale adjustment was NOT applied downwards, because scaling standard errors down would narrow the confidence intervals.", disp)
    else "Not triggered.")

  trig13 <- identical(ctx$outcome_type, "count") && !isTRUE(ctx$has_denominator) || (identical(ctx$outcome_type, "rate") && !isTRUE(ctx$has_denominator))
  rows$IT13 <- .it_row("IT-13", "high", trig13, if (trig13) paste(
    "No denominator column was supplied; counts were modelled without an offset. Estimates are for counts, not rates, and are sensitive to changes in the underlying population.")
    else if (identical(ctx$outcome_type, "continuous")) "Not applicable: continuous outcome." else "Not triggered: a denominator column was supplied and used as an offset.")

  trig14 <- isTRUE(ctx$season_resid_autocorr)
  rows$IT14 <- .it_row("IT-14", "high", trig14, if (trig14) sprintf(
    "Residual autocorrelation remains after seasonal adjustment (largest |ACF| = %.4f at lag %d). An ARIMA specification may fit this series better (Schaffer 2021, PMID 33752604).",
    ctx$season_resid_max_acf %||% NA_real_, ctx$season_resid_max_acf_lag %||% NA_integer_)
    else "Not triggered: no residual autocorrelation remains after seasonal adjustment (or no seasonal term was fitted).")

  trig15 <- isTRUE(ctx$dummies_df_pct_gt25)
  rows$IT15 <- .it_row("IT-15", "high", trig15, if (trig15) sprintf(
    "Month indicators consume %d of %d residual degrees of freedom (%.1f%%). Fourier terms achieve a comparable dispersion reduction at a fraction of the cost.",
    ctx$dummies_df_used %||% NA_integer_, ctx$df0 %||% NA_integer_, ctx$dummies_df_pct %||% NA_real_)
    else "Not triggered: seasonal indicator terms (if used at all) do not consume more than 25% of residual degrees of freedom.")

  trig16 <- isTRUE(ctx$horizon_extrapolates)
  rows$IT16 <- .it_row("IT-16", "high", trig16, if (trig16) sprintf(
    "Horizon %s extrapolates the pre-intervention trend beyond the observed pre-intervention period (%d); the counterfactual confidence band widens from %s to %s.",
    ctx$horizon_extrapolates_which %||% "", ctx$n_pre, ctx$cf_width_first %||% "NA", ctx$cf_width_last %||% "NA")
    else "Not triggered: all requested horizons fall within the observed pre-intervention span used to anchor the counterfactual.")

  trig17 <- isTRUE(ctx$placebo_any_significant)
  rows$IT17 <- .it_row("IT-17", "high", trig17, if (trig17) sprintf(
    "A placebo interruption at %s was statistically significant (%s); the observed change may reflect an ongoing pattern rather than the intervention.",
    ctx$placebo_sig_which %||% "", ctx$placebo_sig_p_txt %||% "") else "Not triggered: no placebo interruption date reached statistical significance.")

  trig18 <- isTRUE(ctx$sens_grid_unstable)
  rows$IT18 <- .it_row("IT-18", "high", trig18, if (trig18) sprintf(
    "The estimate is sensitive to the assumed lag/transition period (range %s to %s across the grid).",
    ctx$sens_grid_lo %||% "NA", ctx$sens_grid_hi %||% "NA") else "Not triggered: the level-change estimate does not cross statistical significance or change sign across the lag/washout sensitivity grid.")

  trig19 <- is.null(ctx$intervention_rationale) || !nzchar(ctx$intervention_rationale %||% "")
  rows$IT19 <- .it_row("IT-19", "low", trig19, if (trig19) paste(
    "No rationale was recorded for the interruption date. If the date was chosen by inspecting the outcome series, this is a joinpoint analysis, not an interrupted time series; use the trend-analysis module instead.")
    else sprintf("Not triggered: rationale recorded (\"%s\").", ctx$intervention_rationale))

  trig20 <- length(ctx$missing_labels %||% character(0)) > 0
  rows$IT20 <- .it_row("IT-20", "high", trig20, if (trig20) sprintf(
    "Raw column name(s) would appear in reader-facing output because label(s) were not supplied: %s.",
    paste(ctx$missing_labels, collapse = ", ")) else "Not triggered: every reader-facing label was supplied.")

  do.call(rbind, rows)
}

render_qc_md <- function(qc, path = NULL, extra_notes = character(0)) {
  sev_order <- c("error", "high", "low", "info")
  qc <- qc[order(match(qc$severity, sev_order), qc$id), ]
  lines <- c("# QC guardrail report (IT-01..IT-20)", "",
             "Rules are grouped by severity. `[TRIGGERED]` high-severity rows require --allow-qc-override",
             "to produce the final draft (P2 sec 10.4); low/info rows are always reported, never blocking.", "")
  for (sev in sev_order) {
    sub <- qc[qc$severity == sev, ]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", toupper(sev)), "")
    for (i in seq_len(nrow(sub))) {
      tag <- if (sub$triggered[i]) "[TRIGGERED]" else "[ok]"
      lines <- c(lines, sprintf("- **%s** %s -- %s", sub$id[i], tag, sub$message[i]))
    }
    lines <- c(lines, "")
  }
  if (length(extra_notes)) lines <- c(lines, "## Additional notes", "", paste0("- ", extra_notes), "")
  if (!is.null(path)) writeLines(enc2utf8(lines), path, useBytes = TRUE)
  invisible(lines)
}

# ------------------------------------------------------------- templates ----

.its_register_templates <- function() {
  if (!exists("declare_template", mode = "function")) {
    stop("MS_MISSING_DEPENDENCY: report_engine.R must be source()'d before its_report.R.", call. = FALSE)
  }
  declare_template("its.table2_footnote",
    "Estimates are from a single segmented {{family}} regression model fitted to {{n_total}} {{time_unit_plural}}; {{se_short}}. The intervention is coded as taking effect in the first {{time_unit}} after {{intervention_date}}.",
    list(family = "text", n_total = "number", time_unit_plural = "text", se_short = "text", time_unit = "text", intervention_date = "text"), overwrite = TRUE)

  declare_template("its.table4_footnote",
    "Ordinary least squares and Newey-West share the same point estimates because the Newey-West correction changes only the variance; Prais-Winsten and generalised least squares re-estimate the coefficients and therefore give different point estimates. The primary analysis uses {{se_method_label}}; the other rows are sensitivity analyses.",
    list(se_method_label = "text"), overwrite = TRUE)

  declare_template("its.table7_footnote",
    "Placebo dates were placed within the pre-intervention period only. A placebo date located after the true interruption absorbs part of the genuine post-intervention trend into the level term and can therefore produce a larger apparent effect than the true date; such dates are not informative as a falsification test.",
    list(), overwrite = TRUE)

  declare_template("its.single_series_limitation",
    "This was an uncontrolled interrupted time series in a single {{unit_word}}; although the design adjusts for the pre-existing trend, it cannot exclude confounding by co-interventions or other events occurring at the same time as {{intervention_label}}.",
    list(unit_word = "text", intervention_label = "text"), overwrite = TRUE)

  invisible(TRUE)
}

# --------------------------------------------------------- draft assembly --

seasonality_sentence <- function(kind, n_harmonics, season_period, time_unit_plural, season_unit_plural) {
  switch(kind,
    harmonic = sprintf("Seasonality was controlled for with %d %s of Fourier (sine and cosine) terms with a period of %d %s.",
                        n_harmonics, if (identical(n_harmonics, 1L) || identical(n_harmonics, 1)) "pair" else "pairs", season_period, time_unit_plural),
    dummies = sprintf("Seasonality was controlled for with indicator variables for each of the %d %s.", season_period, season_unit_plural),
    none = sprintf("Seasonality was not modelled because the series spans fewer than two complete %d-%s cycles.", season_period, sub("s$", "", time_unit_plural)))
}

se_sentence <- function(se_method, hac_lag, hac_lag_source, time_unit_plural, gaussian = FALSE) {
  # D12: state the inference convention (t on residual df for Gaussian fits).
  conv <- if (isTRUE(gaussian)) " Confidence intervals and P values use the t distribution on the residual degrees of freedom (n minus the number of fitted coefficients), following Bernal et al. 2017."
          else " Confidence intervals and P values use the normal (Wald) approximation on the log rate-ratio scale."
  paste0(se_sentence_core(se_method, hac_lag, hac_lag_source, time_unit_plural), conv)
}

se_sentence_core <- function(se_method, hac_lag, hac_lag_source, time_unit_plural) {
  src <- switch(hac_lag_source, rule = "the conventional 4(n/100)^(2/9) rule", user = "pre-specified", period = "the seasonal period")
  hac_txt <- sprintf("Standard errors and confidence intervals were computed with the Newey-West heteroskedasticity- and autocorrelation-consistent estimator with a maximum lag of %d %s (%s); Prais-Winsten and AR(1) generalised least squares estimates are reported alongside as sensitivity analyses.",
                      hac_lag, time_unit_plural, src)
  switch(se_method,
    hac = hac_txt,
    ols = sprintf("Standard errors and confidence intervals were computed with ordinary least squares standard errors (primary analysis); Newey-West HAC, Prais-Winsten, and AR(1) generalised least squares estimates are reported alongside as sensitivity analyses (%s HAC lag %d %s).", src, hac_lag, time_unit_plural),
    prais = "Standard errors and confidence intervals were computed with the Prais-Winsten AR(1) generalised-least-squares estimator (primary analysis); ordinary least squares, Newey-West HAC, and AR(1) generalised least squares (REML) estimates are reported alongside as sensitivity analyses.",
    gls = "Standard errors and confidence intervals were computed with AR(1) generalised least squares (REML) (primary analysis); ordinary least squares, Newey-West HAC, and Prais-Winsten estimates are reported alongside as sensitivity analyses.")
}

build_methods_draft <- function(ctx) {
  tu <- ctx$time_unit %||% "period"; tup <- ctx$time_unit_plural %||% "periods"
  p1 <- sprintf("We used an interrupted time series design to evaluate the effect of %s, implemented on %s, on %s. %d consecutive %s of data were available, %d before and %d after the intervention.",
                ctx$intervention_label, ctx$intervention_date, ctx$outcome_label, ctx$n, tup, ctx$n_pre, ctx$n_post)
  context_sentences <- c(
    if (nzchar(ctx$data_source %||% "")) sprintf("Data source: %s.", ctx$data_source) else "",
    if (nzchar(ctx$setting %||% "")) sprintf("Study setting: %s.", ctx$setting) else "",
    if (nzchar(ctx$outcome_definition %||% "")) sprintf("Outcome definition: %s.", ctx$outcome_definition) else "")
  p_context <- paste(Filter(nzchar, context_sentences), collapse = " ")

  p2 <- sprintf(
    "Segmented %s regression was used to analyse %s. The model was Y(t) = beta0 + beta1 t + beta2 I(t) + beta3 P(t), where t is the sequential %s counter, I(t) is an indicator taking the value 1 from the first %s after %s onwards, and P(t) is the number of %s since the intervention (0 before it). The coefficients beta1, beta2 and beta3 estimate the pre-intervention trend, the immediate change in level, and the change in slope after the intervention, respectively. %s Residual autocorrelation was assessed with the Durbin-Watson statistic, the Breusch-Godfrey test and inspection of the residual autocorrelation and partial autocorrelation functions. %s %s",
    if (identical(ctx$outcome_type, "continuous")) "linear" else "Poisson", ctx$outcome_label, tu, tu, ctx$intervention_date, tup,
    seasonality_sentence(ctx$season_kind, ctx$n_harmonics %||% 2L, ctx$season_period, tup, ctx$season_unit_plural %||% "months"),
    se_sentence(ctx$se_method, ctx$hac_lag, ctx$hac_lag_source, tup, gaussian = identical(ctx$outcome_type, "continuous")),
    ctx$software_pkgs_txt)

  p3 <- if (!identical(ctx$outcome_type, "continuous")) {
    # Offset/rate-scale clause: only claim the rate scale (and print an
    # offset denominator) when a denominator was actually supplied and used
    # -- a previous version made this claim unconditionally, so a run with
    # NO denominator (IT-13) still told the reader its counts were "on the
    # rate scale". Also drops the hard-coded "Monthly": the time unit is
    # whatever --time-unit says, already established in Methods paragraph 1.
    offset_clause <- if (isTRUE(ctx$has_denominator)) sprintf(
      "Counts of %s were modelled with segmented Poisson regression with log(%s) as an offset, so that estimates are expressed on the rate scale (per %s %s).",
      ctx$outcome_label, ctx$denominator_label %||% "the denominator", format(ctx$rate_multiplier %||% 1, big.mark = ",", scientific = FALSE), ctx$denominator_unit %||% "unit")
    else sprintf(
      "Counts of %s were modelled with segmented Poisson regression without an offset (no denominator column was supplied); estimates are for counts, not rates, and are sensitive to changes in the underlying population size.",
      ctx$outcome_label)
    # Dispersion clause: describe what the primary_family actually IS,
    # rather than an unconditional "a quasi-Poisson scale adjustment was
    # applied" that read as "a no (...) scale adjustment was applied" when
    # dispersion_scaled was FALSE, and stayed wrong (claiming an adjustment
    # that provably did not happen) whenever --family poisson was explicit.
    dispersion_clause <- if (identical(ctx$primary_family, "quasipoisson")) sprintf(
      "Because the residual dispersion was %.4f (Pearson chi-square divided by its degrees of freedom), a quasi-Poisson scale adjustment to the standard errors was used.", ctx$dispersion %||% NA_real_)
    else if (identical(ctx$primary_family, "poisson")) sprintf(
      "The residual dispersion was %.4f (Pearson chi-square divided by its degrees of freedom); plain Poisson standard errors were used, without a quasi-Poisson scale adjustment.", ctx$dispersion %||% NA_real_)
    else if (identical(ctx$primary_family, "negbin")) sprintf(
      "The residual dispersion was %.4f (Pearson chi-square divided by its degrees of freedom); a negative binomial model was fitted as the PRIMARY family to accommodate overdispersion directly, rather than applying a quasi-Poisson scale adjustment.", ctx$dispersion %||% NA_real_)
    else ""
    # Newey-West HAC is dispersion-invariant (this module's own gate testing:
    # --family poisson and the quasipoisson default gave a byte-identical
    # level-change CI under the default --se-method hac) -- say so explicitly
    # rather than leaving the dispersion clause above implying it changed the
    # reported interval when the primary SE route was HAC all along.
    hac_caveat <- if (identical(ctx$se_method, "hac")) " Standard errors and confidence intervals for this analysis were computed with the Newey-West HAC estimator (above), which is dispersion-invariant, so this family/dispersion choice does not by itself change the reported interval; see qc/*_family_comparison.md for the model-native comparison that does show the difference." else ""
    negbin_clause <- if (isTRUE(ctx$negbin_reported)) " A negative binomial model is reported as a sensitivity analysis (Table 4c)." else " A negative binomial sensitivity model did not converge for this series and is not reported."
    sprintf("%s %s%s%s Level and slope changes are reported as rate ratios (RR) with 95%% confidence intervals.",
            offset_clause, dispersion_clause, hac_caveat, negbin_clause)
  } else ""

  p4 <- "This design is single-site and uncontrolled; the interruption date was pre-specified from the intervention's known implementation date, never chosen by inspecting the outcome series (Lopez Bernal et al. 2018, PMID 29885427)."

  parts <- Filter(function(x) nzchar(trimws(x)), c(p1, p_context, p2, p3, p4))
  paste(c("## Methods", parts), collapse = "\n\n")
}

horizon_sentence <- function(h) {
  sprintf("At %d %s after the intervention, the model predicted %s %s compared with %s %s (%s) expected in the absence of the intervention, an absolute difference of %s %s (%s; %s) and a relative difference of %s%% (%s).",
          h$H, h$time_unit_plural, fmt_num_generic(h$fitted_val, digits = h$digits), h$outcome_unit, fmt_num_generic(h$cf_val, digits = h$digits), h$outcome_unit, fmt_ci(h$cf_lo, h$cf_hi, digits = h$digits),
          fmt_num_generic(h$abs_diff, digits = h$digits), h$outcome_unit, fmt_ci(h$abs_diff_lo, h$abs_diff_hi, digits = h$digits), fmt_p(h$abs_diff_p, style = "full"),
          sprintf("%.1f", h$rel_diff * 100), fmt_ci(h$rel_diff_lo * 100, h$rel_diff_hi * 100, digits = 1))
}
fmt_num_generic <- function(x, digits = 3) if (is.na(x)) "NA" else sprintf("%.*f", digits, x)

#' Table 2's row labels (P2 sec 9.6's own table shell) -- effect_table.R's
#' internal machine term IDs (pre_trend/level_change/slope_change/
#' change_at_{H}) are never reader-facing on their own (MUST-19's spirit
#' extended to term names, not just column names); this maps them to the
#' spec's exact wording. Any term not in this list (should not happen for
#' Table 2, defensive only) passes through unchanged rather than erroring.
its_table2_term_label <- function(term, time_unit, time_unit_plural) {
  vapply(term, function(t) {
    if (identical(t, "pre_trend")) sprintf("Pre-intervention trend (per %s)", time_unit)
    else if (identical(t, "level_change")) "Immediate change in level"
    else if (identical(t, "slope_change")) sprintf("Change in slope (per %s)", time_unit)
    else if (grepl("^change_at_[0-9]+$", t)) sprintf("Total difference at %s %s", sub("^change_at_", "", t), time_unit_plural)
    else t
  }, character(1), USE.NAMES = FALSE)
}

build_results_draft <- function(ctx) {
  tu <- ctx$time_unit %||% "period"; tup <- ctx$time_unit_plural %||% "periods"
  ratio <- !identical(ctx$outcome_type, "continuous")
  eff <- ctx$eff  # list with b1/b2/b3 estimate/ci_low/ci_high/p_value

  if (ratio) {
    p_core <- sprintf("The pre-intervention trend in %s was %s per %s (%s; %s). %s was associated with an immediate change in level of %s (%s; %s) and a change in slope of %s per %s (%s; %s).",
      ctx$outcome_label, fmt_num_generic(eff$b1$estimate, digits = 4), tu, fmt_ci(eff$b1$ci_low, eff$b1$ci_high, digits = 4), fmt_p(eff$b1$p_value, style = "full"),
      ucfirst(ctx$intervention_label), fmt_num_generic(eff$b2$estimate, digits = 4), fmt_ci(eff$b2$ci_low, eff$b2$ci_high, digits = 4), fmt_p(eff$b2$p_value, style = "full"),
      fmt_num_generic(eff$b3$estimate, digits = 4), tu, fmt_ci(eff$b3$ci_low, eff$b3$ci_high, digits = 4), fmt_p(eff$b3$p_value, style = "full"))
  } else {
    p_core <- sprintf("Before %s, %s was changing by %s %s per %s (%s; %s). Immediately after the intervention there was a change in level of %s %s (%s; %s), and the trend changed by %s %s per %s (%s; %s) relative to the pre-intervention trend.",
      ctx$intervention_label, ctx$outcome_label, fmt_num_generic(eff$b1$estimate), ctx$outcome_unit, tu, fmt_ci(eff$b1$ci_low, eff$b1$ci_high), fmt_p(eff$b1$p_value, style = "full"),
      fmt_num_generic(eff$b2$estimate), ctx$outcome_unit, fmt_ci(eff$b2$ci_low, eff$b2$ci_high), fmt_p(eff$b2$p_value, style = "full"),
      fmt_num_generic(eff$b3$estimate), ctx$outcome_unit, tu, fmt_ci(eff$b3$ci_low, eff$b3$ci_high), fmt_p(eff$b3$p_value, style = "full"))
  }

  p_horizons <- paste(vapply(ctx$horizon_sentences %||% list(), function(x) x, character(1)), collapse = " ")

  agreement_word <- if (isTRUE(ctx$se_disagree)) "sensitive" else "materially unchanged"
  routes_txt <- if (ratio) "ordinary least squares and Newey-West standard errors (Prais-Winsten and AR(1) generalised least squares are Gaussian-only methods and are not applicable to this count/rate outcome)" else "ordinary least squares, Newey-West, Prais-Winsten and AR(1) generalised least squares standard errors"
  p_autocorr <- sprintf("The Durbin-Watson statistic was %.4f (%s) and the estimated first-order autocorrelation was %.4f; level and slope change estimates were %s across %s (Table %s).",
    ctx$diag$dw_stat %||% NA_real_, fmt_p(ctx$diag$dw_p %||% NA_real_, style = "full"), ctx$diag$rho1 %||% NA_real_, agreement_word, routes_txt, ctx$t_autocorr_ref %||% "4")
  if (isTRUE(ctx$se_disagree)) {
    p_autocorr <- paste(p_autocorr, sprintf(
      "Statistical significance at the %s level differed between estimation methods (Newey-West %s vs AR(1) generalised least squares %s); this is reported explicitly because the choice of method for handling autocorrelation can change the conclusion of an interrupted time series analysis.",
      format(ctx$alpha %||% 0.05), fmt_p(ctx$se_disagree_p_hac %||% NA_real_, style = "full"), fmt_p(ctx$se_disagree_p_gls %||% NA_real_, style = "full")))
  }

  parts <- Filter(function(x) nzchar(trimws(x)), c(p_core, p_horizons, p_autocorr))
  paste(c("## Results", parts), collapse = "\n\n")
}

season_short_phrase <- function(kind, n_harmonics, season_period) {
  switch(kind,
    harmonic = sprintf("%d Fourier harmonic %s (period %d)", n_harmonics, if (identical(n_harmonics, 1L) || identical(n_harmonics, 1)) "pair" else "pairs", season_period),
    dummies = sprintf("%d seasonal indicator terms", season_period),
    none = "no seasonal term")
}

figure_legend_counterfactual <- function(ctx) {
  washout_clause <- if (isTRUE(ctx$washout > 0)) sprintf("; the shaded vertical band is the %d-%s transition period, which was plotted but excluded from the model", ctx$washout, ctx$time_unit) else ""
  # cf_width_first/last are the counterfactual band width at the FIRST and
  # LAST REQUESTED --horizons value (references/reporting-templates.md's own
  # documented contract), never "the first post-intervention period" -- a
  # previous version's wording claimed the latter while the number behind it
  # was the former, and self-contradicted outright ("X versus X") whenever
  # only one horizon was requested.
  cf_note <- if (isTRUE(ctx$multi_horizon)) sprintf(
    "The counterfactual confidence band widens with distance from the intervention (%s %s at %d %s after the intervention versus %s %s at %d %s), so differences far from the intervention are estimated less precisely.",
    ctx$cf_width_first %||% "NA", ctx$outcome_unit, ctx$H_start %||% 0L, ctx$time_unit_plural, ctx$cf_width_last %||% "NA", ctx$outcome_unit, ctx$H_end %||% 0L, ctx$time_unit_plural) else sprintf(
    "The counterfactual confidence band is %s %s wide at %d %s after the intervention.",
    ctx$cf_width_last %||% "NA", ctx$outcome_unit, ctx$H_end %||% 0L, ctx$time_unit_plural)
  sprintf("**Figure 1. Interrupted time series of %s, %s to %s.** Points are the observed %s in each %s; points are not joined so that the underlying variability remains visible. Solid lines are the fitted segmented regression trends before and after %s; the dashed line is the counterfactual trend, that is the pre-intervention trend extrapolated into the post-intervention period, with its %d%% confidence band shaded. The vertical dotted line marks %s, when %s took effect%s. The model included %s and %s standard errors. %s",
    ctx$outcome_label, ctx$date_start, ctx$date_end, ctx$outcome_unit, ctx$time_unit, ctx$intervention_label,
    round(100 * (ctx$ci_level %||% 0.95)), ctx$intervention_date, ctx$intervention_label, washout_clause,
    season_short_phrase(ctx$season_kind, ctx$n_harmonics %||% 2L, ctx$season_period),
    ctx$se_method_label %||% ctx$se_method, cf_note)
}

build_limitations_draft <- function(ctx) {
  items <- c(fill("its.single_series_limitation", list(unit_word = ctx$unit_word %||% "site", intervention_label = ctx$intervention_label)))
  if (isTRUE(ctx$it03_triggered)) items <- c(items, sprintf(
    "With %d pre-intervention and %d post-intervention %s, the analysis has limited power to detect a small effect, and estimates should be interpreted with caution.",
    ctx$n_pre, ctx$n_post, ctx$time_unit_plural))
  if (isTRUE(ctx$it18_triggered)) items <- c(items, sprintf(
    "The estimate was sensitive to the assumed lag between the intervention and its effect (Table %s); the primary analysis assumed a lag of %d %s, specified a priori.",
    ctx$t_sens_ref %||% "6", ctx$lag %||% 0L, ctx$time_unit_plural))
  if (isTRUE(ctx$it14_triggered)) items <- c(items,
    "Residual autocorrelation remained after adjustment for seasonality; an ARIMA model may be a more appropriate specification for this series.")
  if (isTRUE(ctx$it16_triggered)) items <- c(items, sprintf(
    "Counterfactual estimates at %s %s extrapolate the pre-intervention trend well beyond the observed pre-intervention period and should be regarded as illustrative.",
    ctx$horizon_extrapolates_which %||% "", ctx$time_unit_plural))
  paste(c("## Limitations", "", paste0("- ", items)), collapse = "\n")
}
