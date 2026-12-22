# nonph_report.R -- Methods/Results drafting for survival-nonph, in the
# A2/Fujiwara-2026 narrative order this module's own spec settled on (P2
# sec 3.5): diagnosis -> shape (piecewise HR) -> absolute rates (milestone)
# -> one number (RMST). Templates registered under the "nonph." prefix
# (P2 sec 13.5). ASCII only (see _shared/docs/CONVENTIONS.md rule 2).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# C5: the confidence level printed in prose follows --alpha. methods_nonph() /
# results_nonph() / legend_nonph() / methods_preamble_nonph() each set it from
# res$alpha on entry; the default (no res$alpha) stays 95.
.nonph_report_state <- new.env(parent = emptyenv())
.nonph_set_ci <- function(alpha) {
  a <- suppressWarnings(as.numeric(alpha %||% 0.05))
  if (!is.finite(a) || a <= 0 || a >= 1) a <- 0.05
  assign("ci_pct", format(round(100 * (1 - a), 6), trim = TRUE), envir = .nonph_report_state)
  invisible(a)
}
.nonph_ci_lab <- function() get0("ci_pct", envir = .nonph_report_state, ifnotfound = "95")

# ------------------------------------------------------ display labels -----
# apply_var_labels(): map raw data-frame column names to reader-facing
# display names, falling back to the raw name for anything not in the map
# (so an unlabelled column never disappears or errors -- same shape and
# fallback behaviour as assoc-workflow's own apply_var_labels(), copied
# rather than shared so this module stays runnable standalone). Deliberately
# NOT applied to level/category VALUES (a factor level like "1"/"Q2" is data
# content a reader already understands, not the machine column-name problem
# this exists to fix).
apply_var_labels <- function(x, var_labels) {
  if (is.null(var_labels) || !length(var_labels) || !length(x)) return(x)
  x <- as.character(x)
  hit <- !is.na(x) & x %in% names(var_labels)
  x[hit] <- unname(var_labels[x[hit]])
  x
}

.nonph_declare_templates <- function() {
  declare_template("nonph.sample",
    "Of {{n_total}} participants, {{n_cc}} ({{pct_cc}}) had complete data on the exposure, outcome, and Model 3 covariates and were analysed ({{n_dropped}} excluded, {{pct_dropped}}); {{n_events}} events were observed during follow-up.",
    list(n_total = list(type = "number", fmt = "%d"), n_cc = list(type = "number", fmt = "%d"),
        pct_cc = "text", n_dropped = list(type = "number", fmt = "%d"), pct_dropped = "text",
        n_events = list(type = "number", fmt = "%d")),
    overwrite = TRUE)

  declare_template("nonph.zph.small",
    "Schoenfeld-residual testing ({{transform}} transform) found no evidence against the proportional hazards assumption for {{exposure}} (global P {{global_p}}; {{exposure}} P {{term_p}}).",
    list(transform = "text", exposure = "text", global_p = list(type = "p", style = "eq"), term_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.zph.violated",
    paste("Schoenfeld-residual testing ({{transform}} transform) indicated a violation of the proportional",
          "hazards assumption for {{exposure}} (global P {{global_p}}; {{exposure}} P {{term_p}}). The",
          "scaled Schoenfeld residual slope implied an end-to-end change in the log hazard ratio of",
          "{{delta_loghr}} over follow-up (implied hazard ratio {{hr_start}} early versus {{hr_end}} late){{severity_note}}."),
    list(transform = "text", exposure = "text", global_p = list(type = "p", style = "eq"), term_p = list(type = "p", style = "eq"),
        delta_loghr = list(type = "number", fmt = "%.3f"), hr_start = list(type = "number", fmt = "%.2f"),
        hr_end = list(type = "number", fmt = "%.2f"), severity_note = list(type = "text", allow_empty = TRUE)),
    overwrite = TRUE)

  # Used instead of nonph.zph.violated when the GLOBAL test and the residual
  # slope both indicate a violation but the TERM-SPECIFIC Schoenfeld P for
  # the exposure itself is NOT significant -- acceptance report blocker: the
  # unconditional template asserted "a violation... for {{exposure}}" from
  # both P values in the same sentence even when the term-specific P was
  # null, reading as a direct contradiction in the same parenthesis.
  declare_template("nonph.zph.violated.slope_led",
    paste("Schoenfeld-residual testing ({{transform}} transform) gave a significant GLOBAL test (P {{global_p}})",
          "although the term-specific test for {{exposure}} alone was not significant (P {{term_p}}); because the",
          "scaled Schoenfeld residual slope for {{exposure}} implied an end-to-end change in the log hazard ratio",
          "of {{delta_loghr}} over follow-up (implied hazard ratio {{hr_start}} early versus {{hr_end}} late),",
          "exceeding the pre-specified magnitude threshold, we treat {{exposure}} as showing evidence of a",
          "non-proportional effect."),
    list(transform = "text", exposure = "text", global_p = list(type = "p", style = "eq"), term_p = list(type = "p", style = "eq"),
        delta_loghr = list(type = "number", fmt = "%.3f"), hr_start = list(type = "number", fmt = "%.2f"),
        hr_end = list(type = "number", fmt = "%.2f")),
    overwrite = TRUE)

  declare_template("nonph.zph.svy_screen",
    paste("Under the complex survey design, a design-unweighted Schoenfeld-residual screening test",
          "({{transform}} transform, cox.zph() on a coxph() re-fit that uses the sampling weights rescaled to mean 1",
          "as case weights, with no strata/PSU structure -- never on the svycoxph object",
          "itself, which returns an uninformative result even on a real violation) suggested {{screen_verdict}}",
          "for {{exposure}} (global P {{global_p}}; {{exposure}} P {{term_p}}). The formal, design-based judgment",
          "is the Wald test on period dummies below."),
    list(transform = "text", exposure = "text", screen_verdict = "text", global_p = list(type = "p", style = "eq"), term_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.zph.design_wald",
    "The formal design-based test for a proportional-hazards violation (a joint Wald test on {{exposure}} x period-dummy interactions, {{design_df}} design degrees of freedom) gave P {{p_value}}.",
    list(exposure = "text", design_df = list(type = "number", fmt = "%d"), p_value = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.piecewise.violated",
    paste("Because the effect of {{exposure}} on {{outcome}} was not constant over follow-up, we fitted a",
          "piecewise Cox model splitting follow-up at {{cutpoints}} (a period-stratified baseline hazard,",
          "period-specific hazard ratios estimated jointly). The hazard ratio for {{exposure}} was",
          "{{period_effects}} (P for interaction with time {{interaction_p}})."),
    list(exposure = "text", outcome = "text", cutpoints = "text", period_effects = "text", interaction_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  # Used instead of nonph.piecewise.violated when the PH diagnostic found no
  # (or only a low-magnitude) departure -- the piecewise/landmark table is
  # part of this module's unconditional four-item default output (P2 sec
  # 3.5), fitted regardless of the PH verdict, so the Methods text must not
  # assert a non-constant effect it did not itself find (acceptance report
  # blocker: this exact contradiction -- "no evidence against PH" followed
  # immediately by "because the effect was not constant" -- appeared in
  # consecutive paragraphs of the same draft).
  declare_template("nonph.piecewise.routine",
    paste("As part of this module's default non-proportional-hazards workup, we additionally fitted a piecewise",
          "Cox model splitting follow-up at {{cutpoints}} (a period-stratified baseline hazard, period-specific",
          "hazard ratios estimated jointly), regardless of the PH diagnostic result above, to describe the shape",
          "of the {{exposure}}-{{outcome}} association over time. The hazard ratio for {{exposure}} was",
          "{{period_effects}} (P for interaction with time {{interaction_p}})."),
    list(exposure = "text", outcome = "text", cutpoints = "text", period_effects = "text", interaction_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.landmark",
    paste("In a landmark analysis conditional on being event-free at {{landmark}} (n={{n_landmark}},",
          "{{events_landmark}} subsequent events), in which a Cox model with the same covariates was re-fitted",
          "among those still at risk, the hazard ratio for {{exposure}} was {{hr_ci}}. This coincides with",
          "the last segment of the piecewise model above only when the model has no covariates, because the",
          "piecewise model shares its covariate coefficients across follow-up."),
    list(landmark = "text", n_landmark = list(type = "number", fmt = "%d"),
        events_landmark = list(type = "number", fmt = "%d"), exposure = "text", hr_ci = "text"),
    overwrite = TRUE)

  declare_template("nonph.rmst.primary",
    paste("Over a pre-specified {{tau}} horizon ({{tau_rationale}}), the restricted mean event-free",
          "survival time was {{rmst1}} in the {{group1}} group versus {{rmst0}} in the {{group0}} group,",
          "an unadjusted difference of {{diff_ci}} (P {{diff_p}}); the restricted mean survival time ratio was",
          "{{ratio_ci}}."),
    # rmst1/rmst0 are "text" (pre-formatted by the caller), not "number" --
    # major fix: --time-unit was documented as appending the unit word after
    # every bare time number in prose, but a "number" slot's fmt="%.2f" has
    # no way to carry a trailing unit string, so these two numbers (and every
    # other time-valued slot below) rendered unitless regardless of
    # --time-unit. The caller formats "81.10 months" itself and hands it in
    # as a finished string.
    list(tau = "text", tau_rationale = list(type = "text", allow_empty = TRUE),
        rmst1 = "text", rmst0 = "text",
        group1 = "text", group0 = "text", diff_ci = "text", diff_p = list(type = "p", style = "eq"), ratio_ci = "text"),
    overwrite = TRUE)

  # Adjusted RMST sentence -- acceptance report blocker: the adjusted RMST
  # (computed on every --adjust run) never reached ANY sentence before; the
  # engine computed it, and then it existed only in the machine-readable
  # effect table.
  declare_template("nonph.rmst.adjusted",
    "The covariate-adjusted restricted mean event-free survival time difference for {{exposure}} ({{method}}) over the same {{tau}} horizon was {{diff_ci}} (P {{diff_p}}).",
    list(exposure = "text", method = "text", tau = "text", diff_ci = "text", diff_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  # Multilevel-exposure RMST sentence (major fix): for a >=3-level/quantile
  # exposure, rmst_multigroup() (eventglm::rmeanglm) is computed and tabled
  # (tables/*_rmst_multigroup.{csv,md}) but never reached ANY drafted
  # sentence before -- a reader following SKILL.md Step 3 ("read the draft")
  # would not know the module's headline quantity, RMST, had even been
  # computed for this run.
  declare_template("nonph.rmst.multilevel",
    "Because {{exposure}} has more than two levels, the restricted mean event-free survival time over a pre-specified {{tau}} horizon ({{tau_rationale}}) was compared across levels against the reference level with eventglm::rmeanglm(): {{contrasts}}.",
    list(exposure = "text", tau = "text", tau_rationale = list(type = "text", allow_empty = TRUE), contrasts = "text"),
    overwrite = TRUE)

  declare_template("nonph.rmst.primary.weighted",
    paste("Under the complex survey design, the design-based restricted mean event-free survival",
          "time difference for {{exposure}} over a pre-specified {{tau}} horizon ({{tau_rationale}}) was",
          "{{diff_ci}} (P {{diff_p}}), estimated from pseudo-observations on the unweighted",
          "Kaplan-Meier curve, regressed with the sampling weights, strata, and primary sampling units",
          "(design degrees of freedom)."),
    list(exposure = "text", tau = "text",
        tau_rationale = list(type = "text", allow_empty = TRUE), diff_ci = "text", diff_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.rmst.tau",
    "Supplementary Table 1 reports the restricted mean survival time difference across {{n_taus}} values of tau spanning {{tau_lo}} to {{tau_hi}}, produced unconditionally regardless of the pre-specified value, as an explicit check against post hoc tau selection.",
    list(n_taus = list(type = "number", fmt = "%d"), tau_lo = "text", tau_hi = "text"),
    overwrite = TRUE)

  declare_template("nonph.milestone",
    "At {{milestone}}, the estimated event-free survival rate was {{surv1}} in the {{group1}} group versus {{surv0}} in the {{group0}} group, a crude (unadjusted) absolute difference of {{diff_ci}} (P {{diff_p}}).",
    list(milestone = "text", surv1 = "text", surv0 = "text", group1 = "text", group0 = "text",
        diff_ci = "text", diff_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.milestone.adjusted",
    "After adjustment for the Model 3 covariates, the analogous risk difference at {{milestone}} for {{group1}} versus {{group0}} was {{diff_ci}} (P {{diff_p}}).",
    list(milestone = "text", group1 = "text", group0 = "text", diff_ci = "text", diff_p = list(type = "p", style = "eq")),
    overwrite = TRUE)

  declare_template("nonph.milestone.weighted",
    "At {{milestone}}, the design-based risk difference for {{exposure}} was {{diff_ci}} (P {{diff_p}}), from the same pseudo-observation + svyglm() route as the weighted restricted mean survival time above.",
    list(milestone = "text", exposure = "text", diff_ci = "text", diff_p = list(type = "p", style = "eq")), overwrite = TRUE)

  declare_template("nonph.weighted.limitation",
    paste("All complex-survey estimates in this section incorporate the sampling weights, strata, and",
          "primary sampling units of the survey design. The weighted restricted mean survival time and",
          "milestone risk differences were obtained from pseudo-observations constructed on the unweighted",
          "Kaplan-Meier estimator and regressed under the design with svyglm() (design degrees of freedom);",
          "this is a pragmatic approximation rather than an asymptotically rigorous design-based estimator,",
          "consistent with current practice in this literature. The confidence intervals and the P values of",
          "these two quantities share one reference distribution, a t distribution on the design degrees of",
          "freedom."),
    list(), overwrite = TRUE)

  declare_template("nonph.crossing.warning",
    "The survival curves for {{exposure}} cross within the {{tau}} follow-up horizon; a single hazard ratio is not interpreted as a valid overall summary here, and the restricted mean survival time difference is reported instead as the primary single-number summary.",
    list(exposure = "text", tau = "text"), overwrite = TRUE)

  # major fix: this caveat used to instruct the reader how to interpret
  # "the hazard ratio for {{exposure}}" -- but this module never fits or
  # tables a single OVERALL Cox hazard ratio anywhere (it only ever reports
  # PERIOD-SPECIFIC hazard ratios, Table 2's piecewise HRs, deliberately,
  # because a single HR is not a valid summary once PH is violated). The
  # caveat now points the reader at the number this report actually
  # contains and at where an outside single HR (e.g. from a separate,
  # non-stratified Cox model run elsewhere) would need the same caveat.
  declare_template("nonph.primary.average_hr_caveat",
    "Because the proportional hazards assumption was not met, {{exposure}} does not have a single valid summary hazard ratio here: this report deliberately reports the period-specific hazard ratios in Table 2 above instead of an overall one, and any single, non-period-stratified hazard ratio for {{exposure}} quoted from elsewhere (e.g. a plain Cox model without the period stratification used in this report) should be interpreted as a hazard averaged over follow-up, not a constant instantaneous effect.",
    list(exposure = "text"), overwrite = TRUE)

  declare_template("nonph.weighted_logrank",
    "As a {{status}} sensitivity analysis, {{n_tests}} Fleming-Harrington weighted log-rank test(s) were run ({{tests}}); see tables/weighted_logrank.md for the test statistics and P values.",
    list(status = "text", n_tests = list(type = "number", fmt = "%d"), tests = "text"), overwrite = TRUE)

  invisible(TRUE)
}
.nonph_declare_templates()

# ------------------------------------------------------------- helpers -----

#' .hr_ci_txt(): `unit` (default "", i.e. unitless -- for a ratio/HR) appends
#' a time-unit word after both the point estimate and the CI bounds (major
#' fix: --time-unit previously reached only the three figure axis labels,
#' never a single drafted number -- an RMST DIFFERENCE is a time quantity
#' and must carry the same unit the axis does).
.hr_ci_txt <- function(hr, lo, hi, digits = 2, unit = "") {
  u <- if (nzchar(unit)) paste0(" ", unit) else ""
  sprintf("%.*f%s (%s%% CI %s%s)", digits, hr, u, .nonph_ci_lab(), fmt_ci(lo, hi, digits), u)
}
#' .hr_ci_or_ne(): the piecewise-HR display wrapper -- a period with zero
#' events has NA hr/ci_low/ci_high (survival::coxph() cannot estimate a
#' hazard ratio with no events), and printing raw "NA (95% CI NA to NA)"
#' straight into reader-facing prose is exactly the defect class HARNESS.md
#' sec 2.0 bans for P values, extended here to the HR itself (major fix,
#' sparse-data guardrail).
.hr_ci_or_ne <- function(hr, lo, hi, digits = 2, note = NA_character_) {
  # C6: the reason comes from the engine ("no events in one arm", coxph
  # non-convergence), falling back to the old zero-events wording.
  if (is.na(hr)) return(note %||% "not estimable (no events in this period)")
  .hr_ci_txt(hr, lo, hi, digits = digits)
}
.surv_pct_txt <- function(p, lo, hi) sprintf("%.1f%% (%s%% CI %s)", 100 * p, .nonph_ci_lab(), fmt_ci(100 * lo, 100 * hi, 1))
.pp_ci_txt <- function(diff, lo, hi) sprintf("%.1f pp (%s%% CI %s)", 100 * diff, .nonph_ci_lab(), fmt_ci(100 * lo, 100 * hi, 1))
#' .tu_txt(): append res$time_unit after a bare time number (tau, a cut
#' point, a landmark or milestone time) in prose -- the general-purpose
#' counterpart of run_nonph.R's own .tu() (which only ever touched a figure
#' axis label).
.tu_txt <- function(x, unit) if (!is.null(unit) && nzchar(unit)) paste(x, unit) else as.character(x)

#' methods_preamble_nonph(): a genuine Methods preamble -- software/package
#' statement, covariate sets, significance level, and a plain-language
#' description of each analysis's estimator/CI method -- prepended to
#' methods_nonph()'s narrative (major fix, P2 sec 12/13.5). Before this,
#' draft/methods.md was the estimate-heavy narrative alone: no software or
#' package-version statement, no stated covariate sets, no estimator/CI
#' description, and no section headers -- `grep -rn "software_statement|
#' survey_weighting_statement" scripts/*.R` returned nothing even though
#' both are _shared integration points this module never called.
methods_preamble_nonph <- function(res) {
  .nonph_set_ci(res$alpha)
  lbl <- function(x) apply_var_labels(x, res$var_labels)
  pkgs <- c("survival", "survRM2", "eventglm")
  if (isTRUE(res$svy_declared)) pkgs <- c(pkgs, "survey")
  if (isTRUE(res$used_adjustedCurves)) pkgs <- c(pkgs, "adjustedCurves")
  lines <- c("### Design and software", "",
            sprintf("%s All models used a complete-case sample restricted to participants with non-missing %s, %s, and Model 3 covariates.",
                    software_statement(pkgs, alpha = res$alpha %||% 0.05), lbl(res$exposure_label), lbl(res$outcome_label)))
  if (isTRUE(res$svy_declared)) lines <- c(lines, "", survey_weighting_statement(artifacts = "the design-based estimates in this report"))
  if (!is.null(res$time_origin)) {
    # WP-M3 --time-origin: stated only when the flag was used.
    tu <- trimws(as.character(res$time_unit %||% ""))
    origin_noun <- if (!nzchar(tu)) "time" else sub("s$", "", tu)
    origin_txt <- format(res$time_origin, scientific = FALSE, trim = TRUE)
    lines <- c(lines, "", sprintf(
      "Time was measured from %s %s: %s was subtracted from every follow-up time before any analysis, so the piecewise cut points, the landmark, the RMST horizon (tau), the tau-sensitivity grid and the milestone times are all expressed on this shifted axis.%s",
      origin_noun, origin_txt, origin_txt,
      if (isTRUE((res$n_before_origin %||% 0L) > 0L)) sprintf(
        " %d participant(s) with a recorded follow-up time at or before %s %s were not at risk after the origin and were excluded before analysis.",
        as.integer(res$n_before_origin), origin_noun, origin_txt) else ""))
  }
  cov_txt <- if (length(res$model3 %||% character(0))) {
    sprintf("Model 3 (the covariate set used throughout this report's diagnostics/piecewise/RMST/milestone models): %s.", paste(lbl(res$model3), collapse = ", "))
  } else {
    "No covariates were specified (Model 3 is empty); all models below are unadjusted."
  }
  lines <- c(lines, "", cov_txt, "",
            "### PH assessment",
            "",
            sprintf(paste("Proportional hazards was assessed with Schoenfeld-residual (cox.zph) testing across the km/rank/identity/log",
                          "transforms of time, classified for %s at the %s transform by BOTH the global/term P value and",
                          "the end-to-end change in the log hazard ratio implied by the fitted residual slope, against a %.2f",
                          "magnitude threshold (an engineering default, not a literature value)."),
                    lbl(res$exposure_label), res$zph_transform %||% "km", res$zph_magnitude_threshold %||% 0.20),
            "",
            "### Time-segmented HR",
            "",
            "A piecewise Cox model (survival::survSplit() at the pre-specified cut points, period-stratified baseline hazard, period-specific hazard ratios estimated jointly) was fitted regardless of the PH verdict, to describe the shape of the association over follow-up; a piecewise period in which either exposure arm has no events is reported as not estimable. A landmark analysis, when requested, is a separate Cox model re-fitted among participants still at risk at the landmark time with the same covariates; it coincides with the last piecewise segment only when the model has no covariates.",
            "",
            "### RMST",
            "",
            sprintf("Restricted mean survival time (RMST) to a pre-specified tau was estimated with survRM2::rmst2() (two-group) or eventglm::rmeanglm() (>=3 groups/quantile exposure); the confidence interval is the estimator's own analytic %s%% interval. tau-sensitivity across %s of the pre-specified value is reported unconditionally as a check against post hoc tau selection.",
                    .nonph_ci_lab(), "{0.25, 0.5, 0.75, 1.0}"),
            "",
            "### Milestone survival",
            "",
            "Milestone survival rates are nonparametric product-limit point estimates (survival::survfit()) with log-log confidence intervals; the paired absolute risk difference is the coefficient of a cumulative-incidence GLM (eventglm::cumincglm()), crude and (when Model 3 is non-empty) adjusted for the Model 3 covariates, on separate rows so the two are never merged.",
            "",
            "### Sensitivity analyses")
  paste(lines, collapse = "\n")
}

#' methods_nonph(): the Methods paragraph, in sample -> diagnosis -> shape ->
#' absolute rate -> one-number order.
methods_nonph <- function(res) {
  .nonph_set_ci(res$alpha)
  paras <- character(0)
  lbl <- function(x) apply_var_labels(x, res$var_labels)
  tu <- function(x) .tu_txt(x, res$time_unit)

  if (!is.null(res$n_total) && !is.null(res$n_cc)) {
    paras <- c(paras, fill("nonph.sample", list(
      n_total = res$n_total, n_cc = res$n_cc,
      pct_cc = sprintf("%.1f%%", 100 * res$n_cc / res$n_total),
      n_dropped = res$n_dropped %||% (res$n_total - res$n_cc),
      pct_dropped = sprintf("%.1f%%", 100 * (res$n_dropped %||% (res$n_total - res$n_cc)) / res$n_total),
      n_events = res$n_events %||% NA_integer_)))
  }

  zc <- res$zph_classification
  if (!is.null(zc)) {
    if (isTRUE(res$svy_declared)) {
      screen_verdict <- if (zc$severity %in% c("none", "low")) "no evidence against proportional hazards" else
        "a possible violation of proportional hazards"
      paras <- c(paras, fill("nonph.zph.svy_screen", list(
        transform = res$zph_transform, exposure = lbl(res$exposure_label), screen_verdict = screen_verdict,
        global_p = zc$p_global, term_p = zc$p_term)))
      if (!is.null(res$svy_wald)) {
        paras <- c(paras, fill("nonph.zph.design_wald", list(
          exposure = lbl(res$exposure_label), design_df = res$svy_wald$design_df %||% NA_integer_,
          p_value = res$svy_wald$p_value)))
      }
    } else if (zc$severity %in% c("none", "low")) {
      paras <- c(paras, fill("nonph.zph.small", list(transform = res$zph_transform, exposure = lbl(res$exposure_label),
                                                      global_p = zc$p_global, term_p = zc$p_term)))
    } else if (zc$severity %in% c("high", "unassessed")) {
      row1 <- res$zph_diag_row
      if (identical(zc$severity, "high") && !is.na(zc$p_term) && zc$p_term >= 0.05) {
        paras <- c(paras, fill("nonph.zph.violated.slope_led", list(
          transform = res$zph_transform, exposure = lbl(res$exposure_label), global_p = zc$p_global, term_p = zc$p_term,
          delta_loghr = zc$delta_loghr %||% 0, hr_start = row1$hr_start %||% NA_real_, hr_end = row1$hr_end %||% NA_real_)))
      } else {
        sev_note <- if (identical(zc$severity, "high")) "; this exceeded the pre-specified magnitude threshold" else ""
        paras <- c(paras, fill("nonph.zph.violated", list(
          transform = res$zph_transform, exposure = lbl(res$exposure_label), global_p = zc$p_global, term_p = zc$p_term,
          delta_loghr = zc$delta_loghr %||% 0, hr_start = row1$hr_start %||% NA_real_, hr_end = row1$hr_end %||% NA_real_,
          severity_note = sev_note)))
      }
    }
  }

  ph_violated <- !is.null(zc) && zc$severity %in% c("high", "unassessed")
  if (!is.null(res$piecewise)) {
    pw <- res$piecewise$table
    period_txt <- paste(sprintf("%s in %s", vapply(seq_len(nrow(pw)), function(i)
      .hr_ci_or_ne(pw$hr[i], pw$ci_low[i], pw$ci_high[i], note = if ("note" %in% names(pw)) pw$note[i] else NA_character_),
      character(1)), pw$period), collapse = "; ")
    tpl <- if (ph_violated) "nonph.piecewise.violated" else "nonph.piecewise.routine"
    paras <- c(paras, fill(tpl, list(
      exposure = lbl(res$exposure_label), outcome = lbl(res$outcome_label),
      cutpoints = tu(paste(res$cuts, collapse = ", ")),
      period_effects = period_txt, interaction_p = res$piecewise$interaction_p)))
  }

  if (!is.null(res$landmark)) {
    lm <- res$landmark
    paras <- c(paras, fill("nonph.landmark", list(
      landmark = tu(lm$time), n_landmark = lm$n, events_landmark = lm$events, exposure = lbl(res$exposure_label),
      hr_ci = .hr_ci_or_ne(lm$hr, lm$ci_low, lm$ci_high, note = lm$note %||% NA_character_))))
  }

  if (!is.null(res$rmst) && isTRUE(res$rmst$weighted)) {
    r <- res$rmst
    paras <- c(paras, fill("nonph.rmst.primary.weighted", list(
      exposure = lbl(res$exposure_label), tau = tu(r$tau),
      tau_rationale = res$tau_rationale %||% "", diff_ci = .hr_ci_txt(r$diff, r$diff_lo, r$diff_hi, digits = 2, unit = res$time_unit %||% ""),
      diff_p = r$diff_p)))
    if (!is.null(res$tau_sensitivity)) {
      ts <- res$tau_sensitivity
      paras <- c(paras, fill("nonph.rmst.tau", list(n_taus = nrow(ts), tau_lo = tu(min(ts$tau)),
                                                     tau_hi = tu(max(ts$tau)))))
    }
  } else if (!is.null(res$rmst) && isTRUE(res$rmst$multilevel)) {
    # Major fix: the multilevel-exposure RMST result (headline quantity) is
    # computed and tabled (tables/*_rmst_multigroup.{csv,md}) but used to
    # never reach the draft at all.
    ctr <- res$rmst$contrasts
    contrast_txt <- paste(vapply(seq_len(nrow(ctr)), function(i)
      sprintf("%s %s", lbl(ctr$term[i]), .hr_ci_txt(ctr$estimate[i], ctr$ci_low[i], ctr$ci_high[i], unit = res$time_unit %||% "")),
      character(1)), collapse = "; ")
    paras <- c(paras, fill("nonph.rmst.multilevel", list(
      exposure = lbl(res$exposure_label), tau = tu(res$rmst$tau),
      tau_rationale = res$tau_rationale %||% "", contrasts = contrast_txt)))
    if (!is.null(res$tau_sensitivity)) {
      ts <- res$tau_sensitivity
      paras <- c(paras, fill("nonph.rmst.tau", list(n_taus = length(unique(ts$tau)), tau_lo = tu(min(ts$tau)),
                                                     tau_hi = tu(max(ts$tau)))))
    }
  } else if (!is.null(res$rmst)) {
    r <- res$rmst
    paras <- c(paras, fill("nonph.rmst.primary", list(
      tau = tu(r$tau), tau_rationale = res$tau_rationale %||% "",
      rmst1 = tu(sprintf("%.2f", r$rmst1)), rmst0 = tu(sprintf("%.2f", r$rmst0)),
      group1 = lbl(res$group1_label %||% "exposed"), group0 = lbl(res$group0_label %||% "reference"),
      diff_ci = .hr_ci_txt(r$diff, r$diff_lo, r$diff_hi, digits = 2, unit = res$time_unit %||% ""), diff_p = r$diff_p,
      ratio_ci = .hr_ci_txt(r$ratio, r$ratio_lo, r$ratio_hi, digits = 3))))
    if (!is.null(r$adjusted)) {
      ad <- r$adjusted
      paras <- c(paras, fill("nonph.rmst.adjusted", list(
        exposure = lbl(res$exposure_label), method = ad$method %||% "adjusted",
        tau = tu(r$tau), diff_ci = .hr_ci_txt(ad$diff, ad$diff_lo, ad$diff_hi, digits = 2, unit = res$time_unit %||% ""), diff_p = ad$diff_p)))
    }
    if (!is.null(res$tau_sensitivity)) {
      ts <- res$tau_sensitivity
      paras <- c(paras, fill("nonph.rmst.tau", list(n_taus = nrow(ts), tau_lo = tu(min(ts$tau)),
                                                     tau_hi = tu(max(ts$tau)))))
    }
  }

  if (!is.null(res$milestones)) {
    for (m in res$milestones) {
      if (isTRUE(m$weighted)) {
        paras <- c(paras, fill("nonph.milestone.weighted", list(
          milestone = tu(m$time), exposure = lbl(res$exposure_label),
          diff_ci = .pp_ci_txt(m$diff, m$diff_lo, m$diff_hi), diff_p = m$diff_p)))
      } else {
        paras <- c(paras, fill("nonph.milestone", list(
          milestone = tu(m$time),
          surv1 = .surv_pct_txt(m$surv1, m$surv1_lo, m$surv1_hi), surv0 = .surv_pct_txt(m$surv0, m$surv0_lo, m$surv0_hi),
          group1 = lbl(m$group1 %||% res$group1_label %||% "exposed"), group0 = lbl(m$group0 %||% res$group0_label %||% "reference"),
          diff_ci = .pp_ci_txt(m$diff, m$diff_lo, m$diff_hi), diff_p = m$diff_p)))
        if (!is.null(m$diff_adj)) {
          paras <- c(paras, fill("nonph.milestone.adjusted", list(
            milestone = tu(m$time), group1 = lbl(m$group1 %||% res$group1_label %||% "exposed"),
            group0 = lbl(m$group0 %||% res$group0_label %||% "reference"),
            diff_ci = .pp_ci_txt(m$diff_adj, m$diff_adj_lo, m$diff_adj_hi), diff_p = m$diff_adj_p)))
        }
      }
    }
  }

  if (!is.null(res$weighted_logrank)) {
    wlr <- res$weighted_logrank
    paras <- c(paras, fill("nonph.weighted_logrank", list(
      status = if (isTRUE(wlr$prespecified)) "pre-specified" else "post hoc",
      n_tests = length(wlr$tests %||% character(0)), tests = paste(wlr$tests %||% character(0), collapse = ", "))))
  }

  if (isTRUE(res$svy_declared)) {
    paras <- c(paras, fill("nonph.weighted.limitation", list()))
  }

  if (isTRUE(res$crossing_detected)) {
    paras <- c(paras, fill("nonph.crossing.warning", list(exposure = lbl(res$exposure_label), tau = tu(res$rmst$tau %||% ""))))
  } else if (identical(res$primary, "cox") && !is.null(zc) && zc$severity %in% c("high")) {
    paras <- c(paras, fill("nonph.primary.average_hr_caveat", list(exposure = lbl(res$exposure_label))))
  }

  paste(paras, collapse = "\n\n")
}

#' results_nonph(): a genuine Results-section rendering -- estimates only, in
#' past tense, no model-construction narrative ("we fitted...", "splitting
#' follow-up at..." stay in Methods). Deliberately built from the SAME `res`
#' list as methods_nonph() (so the two sections read off the same numbers by
#' construction) but with its OWN, separate wording -- acceptance report
#' major: an earlier version was literally `results_nonph <- function(res)
#' methods_nonph(res)`, so "## Results" carried model-fitting language
#' ("we fitted a piecewise Cox model...") that belongs under "## Methods".
results_nonph <- function(res) {
  .nonph_set_ci(res$alpha)
  paras <- character(0)
  lbl <- function(x) apply_var_labels(x, res$var_labels)
  tu <- function(x) .tu_txt(x, res$time_unit)

  zc <- res$zph_classification
  if (!is.null(zc)) {
    verdict <- if (zc$severity %in% c("none", "low")) "found no evidence against" else "found evidence against"
    paras <- c(paras, sprintf("The proportional hazards assumption test %s the proportionality of %s's effect (%s P %s).",
                              verdict, lbl(res$exposure_label), if (isTRUE(res$svy_declared)) "design-based Wald" else "global",
                              fmt_p(if (isTRUE(res$svy_declared)) res$svy_wald$p_value %||% zc$p_global else zc$p_global, style = "eq")))
  }

  if (!is.null(res$piecewise)) {
    pw <- res$piecewise$table
    period_txt <- paste(sprintf("%s in %s", vapply(seq_len(nrow(pw)), function(i)
      .hr_ci_or_ne(pw$hr[i], pw$ci_low[i], pw$ci_high[i], note = if ("note" %in% names(pw)) pw$note[i] else NA_character_),
      character(1)), pw$period), collapse = "; ")
    paras <- c(paras, sprintf("The period-specific hazard ratio for %s was %s (P for interaction with time %s).",
                              lbl(res$exposure_label), period_txt, fmt_p(res$piecewise$interaction_p, style = "eq")))
  }

  if (!is.null(res$landmark)) {
    lm <- res$landmark
    paras <- c(paras, sprintf("Conditional on being event-free at %s (n=%d, %d subsequent events), the hazard ratio for %s in a Cox model re-fitted among those still at risk (same covariates) was %s.",
                              tu(lm$time), lm$n, lm$events, lbl(res$exposure_label),
                              .hr_ci_or_ne(lm$hr, lm$ci_low, lm$ci_high, note = lm$note %||% NA_character_)))
  }

  if (!is.null(res$rmst) && isTRUE(res$rmst$weighted)) {
    r <- res$rmst
    paras <- c(paras, sprintf("The design-based restricted mean event-free survival time difference over %s was %s (P %s).",
                              tu(r$tau), .hr_ci_txt(r$diff, r$diff_lo, r$diff_hi, unit = res$time_unit %||% ""), fmt_p(r$diff_p, style = "eq")))
  } else if (!is.null(res$rmst) && isTRUE(res$rmst$multilevel)) {
    ctr <- res$rmst$contrasts
    contrast_txt <- paste(vapply(seq_len(nrow(ctr)), function(i)
      sprintf("%s: %s (P %s)", lbl(ctr$term[i]), .hr_ci_txt(ctr$estimate[i], ctr$ci_low[i], ctr$ci_high[i], unit = res$time_unit %||% ""),
              fmt_p(ctr$p_value[i], style = "eq")), character(1)), collapse = "; ")
    paras <- c(paras, sprintf("The restricted mean event-free survival time difference for %s versus the reference level, at %s, was: %s.",
                              lbl(res$exposure_label), tu(res$rmst$tau), contrast_txt))
  } else if (!is.null(res$rmst)) {
    r <- res$rmst
    paras <- c(paras, sprintf("The restricted mean event-free survival time was %s versus %s at %s (unadjusted difference %s, P %s; ratio %s).",
                              tu(sprintf("%.2f", r$rmst1)), tu(sprintf("%.2f", r$rmst0)), tu(r$tau),
                              .hr_ci_txt(r$diff, r$diff_lo, r$diff_hi, unit = res$time_unit %||% ""), fmt_p(r$diff_p, style = "eq"),
                              .hr_ci_txt(r$ratio, r$ratio_lo, r$ratio_hi, digits = 3)))
    if (!is.null(r$adjusted)) {
      ad <- r$adjusted
      paras <- c(paras, sprintf("After covariate adjustment (%s), the difference was %s (P %s).",
                                ad$method %||% "adjusted", .hr_ci_txt(ad$diff, ad$diff_lo, ad$diff_hi, unit = res$time_unit %||% ""), fmt_p(ad$diff_p, style = "eq")))
    }
  }

  if (!is.null(res$milestones)) {
    for (m in res$milestones) {
      if (isTRUE(m$weighted)) {
        paras <- c(paras, sprintf("At %s, the design-based risk difference was %s (P %s).",
                                  tu(m$time), .pp_ci_txt(m$diff, m$diff_lo, m$diff_hi), fmt_p(m$diff_p, style = "eq")))
      } else {
        # major fix: group identification was entirely absent from this
        # sentence (three consecutive milestone sentences for a multilevel
        # exposure all started identically with "At 60, survival was ..."
        # and no way to tell which levels were being compared) -- group1/
        # group0 are always present on a milestone entry (see run_nonph.R),
        # so they cost nothing to include here.
        paras <- c(paras, sprintf("At %s, survival in the %s group was %.1f%% versus %.1f%% in the %s group (crude difference %s, P %s).",
                                  tu(m$time), lbl(m$group1 %||% res$group1_label %||% "exposed"), 100 * m$surv1, 100 * m$surv0,
                                  lbl(m$group0 %||% res$group0_label %||% "reference"),
                                  .pp_ci_txt(m$diff, m$diff_lo, m$diff_hi), fmt_p(m$diff_p, style = "eq")))
        if (!is.null(m$diff_adj)) {
          paras <- c(paras, sprintf("The adjusted risk difference at %s was %s (P %s).",
                                    tu(m$time), .pp_ci_txt(m$diff_adj, m$diff_adj_lo, m$diff_adj_hi), fmt_p(m$diff_adj_p, style = "eq")))
        }
      }
    }
  }

  if (isTRUE(res$crossing_detected)) {
    paras <- c(paras, sprintf("The survival curves for %s crossed within the %s follow-up horizon; the restricted mean survival time difference above, not the hazard ratio, is the primary summary.",
                              lbl(res$exposure_label), tu(res$rmst$tau %||% "")))
  }

  paste(paras, collapse = "\n\n")
}

#' legend_nonph(): figure legend text, built ONLY from what run_nonph.R
#' reports it actually drew (res$figures, a list of logicals/flags set at
#' the point each ggsave() call happens) -- acceptance report blocker: an
#' earlier version was three hardcoded panel-description strings that did
#' not match the actual figures (called a crude KM plot "covariate-adjusted",
#' described a slope bar chart as a residual-vs-time scatter, claimed a
#' shaded RMST area that was never drawn, and could print a literal
#' "tau=NA").
legend_nonph <- function(res) {
  .nonph_set_ci(res$alpha)
  lbl <- function(x) apply_var_labels(x, res$var_labels)
  fg <- res$figures %||% list()
  tau_txt <- if (is.null(res$rmst$tau) || is.na(res$rmst$tau)) "the pre-specified tau" else .tu_txt(res$rmst$tau, res$time_unit)
  panel <- 0L
  lines <- c(sprintf("Figure. Non-proportional-hazards diagnostics for %s and %s.", lbl(res$exposure_label), lbl(res$outcome_label)))

  if (isTRUE(fg$ph_diagnostic)) {
    panel <- panel + 1L
    lines <- c(lines, sprintf("(%s) Scaled Schoenfeld residuals versus transformed time, one panel per covariate at the primary transform, with a loess smoother and the fitted slope and end-to-end hazard-ratio change annotated (falls back to a bar chart of the fitted slope if the residual scatter could not be rebuilt for the figure).",
                              LETTERS[panel]))
  }
  if (isTRUE(fg$timevarying_hr)) {
    panel <- panel + 1L
    lines <- c(lines, sprintf("(%s) Time-varying hazard ratio from tt() (default form log(t+1)) with a %s%% confidence ribbon, and the piecewise hazard ratios overlaid as a step function.",
                              LETTERS[panel], .nonph_ci_lab()))
  }
  if (isTRUE(fg$km_rmst)) {
    panel <- panel + 1L
    # Group-count-aware wording (major fix): the old text unconditionally
    # claimed "the area between the two curves ... shaded" -- the shading
    # ribbon is only ever drawn for a 2-group (binary) exposure (see
    # run_nonph.R's `if (length(strata_lv) == 2)` guard); a multilevel
    # exposure's figure has >=3 unshaded curves, so a legend that describes
    # shading there is a false statement about the figure's own content.
    if (isTRUE(fg$km_rmst_weighted)) {
      # major fix (P2 sec 8.3): under a declared survey design the curve is
      # the design-based svykm() point estimate, not the crude unweighted
      # KM curve -- the legend must say so, and must not claim a
      # design-based CI band that was never drawn.
      lines <- c(lines, sprintf("(%s) Design-based Kaplan-Meier (svykm) survival curves by %s, with the tau=%s cutoff marked and the area between the two curves up to tau shaded (the restricted mean survival time difference); no confidence band is shown (design-based variance for the curve itself is not available from this route). Numbers at risk in the caption are unweighted raw counts.",
                                LETTERS[panel], lbl(res$exposure_label), tau_txt))
    } else if (identical(res$exposure_type, "multilevel")) {
      lines <- c(lines, sprintf("(%s) Crude (unadjusted) Kaplan-Meier survival curves by %s, with the tau=%s cutoff marked (one curve per level; no shading, since a pairwise restricted-mean-survival-time area is not defined for more than two curves).",
                                LETTERS[panel], lbl(res$exposure_label), tau_txt))
    } else {
      lines <- c(lines, sprintf("(%s) Crude (unadjusted) Kaplan-Meier survival curves by %s, with the tau=%s cutoff marked and the area between the two curves up to tau shaded (the restricted mean survival time difference).",
                                LETTERS[panel], lbl(res$exposure_label), tau_txt))
    }
  }
  if (isTRUE(fg$adjusted_curves)) {
    panel <- panel + 1L
    lines <- c(lines, sprintf("(%s) Covariate-adjusted survival curves (G-formula, an exposure-stratified outcome model, bootstrap confidence band).",
                              LETTERS[panel]))
  }
  if (isTRUE(fg$piecewise_forest)) {
    panel <- panel + 1L
    lines <- c(lines, sprintf("(%s) Forest plot of the piecewise hazard ratio for %s by period, with the P for interaction with time.",
                              LETTERS[panel], lbl(res$exposure_label)))
  }
  paste(lines, collapse = "\n")
}
