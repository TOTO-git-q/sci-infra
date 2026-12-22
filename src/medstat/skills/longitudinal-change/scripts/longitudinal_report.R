# longitudinal_report.R -- Methods/Results prose for longitudinal-change.
# ASCII only (_shared/docs/CONVENTIONS.md rule 2). English only, by this
# module's own house rule (P2-longitudinal-change.md sec 11's landing rule:
# "longitudinal-change's deliverables are English-only"; --lang exists only
# for interface parity with the rest of the suite and currently accepts
# nothing but 'en').
#
# Follows assoc_report.R's stated convention (docs/report_engine.md):
# ordinary sprintf() + conditional character(0) accumulation for a paragraph
# with many optional clauses, reserving declare_template()/fill() for a few
# genuinely reusable sentences (borrowed from _shared's built-in skeleton).

.ci_pct_txt <- function(alpha) sprintf("%d%%", round(100 * (1 - alpha)))

#' methods_en(): the P2 sec 1.1 7-component recipe for a trial MMRM, or the
#' cohort LMM equivalent, plus GEE/svyglm branches. `res` is the bundle
#' run_longitudinal.R assembles (see that file's own comment for the shape).
methods_en <- function(res) {
  ci_txt <- .ci_pct_txt(res$alpha)
  d <- res$design

  # Oxford-joined --covars clause, shared by every engine branch below --
  # --covars are fitted regardless of engine, so every branch's fixed-effects
  # sentence must say so (P2 sec 14.3 MUST-4: all sec-1.1 components,
  # including additional adjustment covariates, stated explicitly).
  covars_clause <- if (length(res$covars)) sprintf(", adjusted for %s", oxford(res$covars)) else ""

  # time_levels_txt names WHICH reader-facing axis the timepoint list below
  # belongs to (res$time_label), not just the bare list of values -- without
  # this, --time-label was accepted by the CLI and used only on the figure's
  # x-axis, never in Methods/Results prose (a real, previously-shipped gap:
  # the option's own --help text promised "reader-facing labels for
  # Methods/Results/figure text").
  time_levels_txt <- sprintf("%s: %s", res$time_label, paste(res$time_levels, collapse = ", "))

  # design_para branches on ENGINE, not design: a GEE/svyglm fit has no
  # random effects at all, and describing one anyway (because --design
  # happened to be "cohort", which used to select the LMM sentence
  # unconditionally) is a real, previously-shipped defect, not a stylistic
  # choice -- see fix history for rule LC-* random-effects wording.
  design_para <- if (identical(res$engine, "mmrm")) {
    cov_label <- lc_covariance_label(res$covariance_used)
    main <- sprintf(paste(
      "This was a %s-design longitudinal analysis of %s over %d timepoints (%s) in %d subjects",
      "(%d observations after excluding subjects with missing group/baseline/covariate data;",
      "outcome-missing rows were retained under the model's missing-at-random likelihood, not",
      "listwise-deleted). A mixed model for repeated measures (MMRM) was fit with treatment",
      "group, visit (as a factor), and their interaction as fixed effects%s%s, using %s %s",
      "covariance structure%s to model the within-subject correlation, and %s denominator",
      "degrees of freedom, based on observed cases only (no imputation of missing values)."),
      d, res$outcome_label, res$k_time, time_levels_txt,
      res$n_subjects_used, res$n_rows_used,
      if (identical(res$baseline_handling, "ancova")) sprintf(", the baseline %s value%s as covariate(s)",
        res$baseline_label, if (isTRUE(res$baseline_by_time)) " and its interaction with visit" else "") else "",
      covars_clause,
      an(cov_label), cov_label,
      if (!identical(res$covariance_used, res$covariance_requested))
        sprintf(" (the requested '%s' structure did not converge; the engine fell back through %s)",
                lc_covariance_label(res$covariance_requested), lc_covariance_label(res$covariance_used)) else "",
      res$df_method)
    # A --force'd trial run with --baseline-handling none is the exact naive,
    # baseline-unadjusted specification rule LC-01 exists to flag -- without
    # this clause, its Methods paragraph is silent about the choice (the
    # baseline clause above is emitted ONLY when baseline_handling=="ancova")
    # and reads as an ordinary ANCOVA MMRM, indistinguishable from the safe
    # default. State it explicitly whenever a trial run did not use baseline
    # as a covariate, --force'd or not.
    if (identical(d, "trial") && !identical(res$baseline_handling, "ancova")) paste(main,
      "Baseline was NOT included as a covariate in this model (a naive, baseline-unadjusted",
      "repeated-measures specification, --baseline-handling none); under baseline imbalance,",
      "this specification can bias the treatment-effect estimate and can even flip its sign",
      "(P2-longitudinal-change.md sec 6.3; see qc/*_warnings.md rule LC-01).") else main
  } else if (res$engine %in% c("gee", "svyglm")) {
    sprintf(paste(
      "This was a %s-design longitudinal analysis of %s over %d timepoints (%s) in %d subjects",
      "(%d observations after excluding subjects with missing group/baseline/covariate data;",
      "outcome-missing rows were retained under the model's missing-at-random likelihood, not",
      "listwise-deleted). The model was fit with %s, visit (as a factor), and their interaction",
      "as fixed effects%s%s. This engine fits no random effects; within-subject correlation over",
      "time is instead handled by %s (see below)."),
      d, res$outcome_label, res$k_time, time_levels_txt,
      res$n_subjects_used, res$n_rows_used, res$group_label,
      if (identical(res$baseline_handling, "ancova")) sprintf(", adjusting for baseline %s", res$baseline_label) else "",
      covars_clause,
      if (identical(res$engine, "gee")) "a GEE working correlation structure" else "the complex survey design")
  } else if (identical(res$engine, "glmm")) {
    # WP-N6: the subject-specific (conditional) GLMM route. Built from the fit's
    # own settings (res$glmm), never retyped.
    g <- res$glmm
    re_desc <- if (identical(g$random, "slope"))
      "a random intercept and a random slope on follow-up time (rescaled to the unit interval) per subject, with an unstructured intercept-slope correlation"
      else "a random intercept per subject"
    est_desc <- if (identical(g$fitter, "glmer")) sprintf(
      "maximum likelihood (lme4::glmer, bobyqa optimizer) with %s",
      if (g$nagq > 1) sprintf("adaptive Gauss-Hermite quadrature (%d nodes)", g$nagq) else "the Laplace approximation (nAGQ = 1)")
      else "maximum likelihood (glmmTMB) with the Laplace approximation"
    sprintf(paste(
      "This was a %s-design longitudinal analysis of %s over %d timepoints (%s) in %d subjects",
      "(%d observations after excluding subjects with missing group/baseline/covariate data;",
      "outcome-missing rows were retained under the model's missing-at-random likelihood, not",
      "listwise-deleted). A generalised linear mixed model (GLMM, %s) was fit by %s, with %s,",
      "visit (as a factor), and their interaction as fixed effects%s%s, and %s.%s Inference used",
      "Wald z tests (asymptotic; a GLMM has no Kenward-Roger or Satterthwaite finite-sample",
      "correction). The estimated marginal %s reported for each group and visit",
      "are model-based values for a subject whose random effects are zero, not population averages."),
      d, res$outcome_label, res$k_time, time_levels_txt,
      res$n_subjects_used, res$n_rows_used,
      lc_glmm_family_label(res$outcome_type, g$family), est_desc, res$group_label,
      if (identical(res$baseline_handling, "ancova")) sprintf(", adjusted for baseline %s", res$baseline_label) else "",
      covars_clause, re_desc,
      if (!is.null(g$offset)) sprintf(" The log of '%s' entered the model as an offset, so rates are per one unit of that exposure.", g$offset) else "",
      if (identical(res$outcome_type, "binary")) "probabilities" else "rates")
  } else {
    time_desc <- if (identical(res$time_type, "continuous")) "a continuous time trend" else "visit (as a factor)"
    re_desc <- switch(res$re_structure %||% "intercept",
      intercept = if (isTRUE(res$degenerate))
        "a random intercept per subject only (this fit is flagged degenerate by this engine's 3-criteria union -- isSingular(), |RE corr| > 0.99, or a non-empty lme4 convergence message; the between-subject variance component is at or near zero. See qc/convergence.md and qc/*_warnings.md rule LC-03b before treating this model's estimates as stable)"
        else "a random intercept per subject",
      intercept_slope = sprintf("a random intercept and slope on %s per subject, allowed to correlate", time_desc),
      intercept_slope_uncorrelated = sprintf("a random intercept and slope on %s per subject, constrained to be uncorrelated (the correlated version did not converge to a non-degenerate fit)", time_desc),
      intercept_fallback = "a random intercept per subject only (both a correlated and an uncorrelated random-slope model were degenerate on this data -- see qc/convergence.md; a sensitivity fit with an unstructured residual covariance and no random effects is reported alongside the primary result, P2-longitudinal-change.md sec 4.4)")
    sprintf(paste(
      "This was a %s-design longitudinal analysis of %s over %d timepoints (%s) in %d subjects",
      "(%d observations after excluding subjects with missing group/baseline/covariate data;",
      "outcome-missing rows were retained under the model's missing-at-random likelihood, not",
      "listwise-deleted). A linear mixed model was fit with group, %s, and their interaction as",
      "fixed effects%s%s, with %s, using %s degrees of freedom for inference.%s"),
      d, res$outcome_label, res$k_time, time_levels_txt,
      res$n_subjects_used, res$n_rows_used, time_desc,
      if (identical(res$baseline_handling, "ancova")) sprintf(", adjusted for baseline %s (an explicit, non-default choice for an observational cohort; P2-longitudinal-change.md sec 6.5)", res$baseline_label) else "",
      covars_clause,
      re_desc, res$df_method,
      if (isTRUE(res$k3_warning)) " A random slope with only 3 timepoints is technically identifiable but carries little information beyond the random-intercept model; interpret the two with that in mind." else "")
  }

  gee_para <- if (identical(res$engine, "gee")) sprintf(paste(
    "Generalized estimating equations (GEE) were used instead of a mixed model, so all",
    "coefficients below are POPULATION-AVERAGED (marginal) effects, not subject-specific",
    "(conditional) effects -- the two are not numerically interchangeable for a non-linear",
    "link function (P2-longitudinal-change.md sec 3.1). %s %s working correlation structure was",
    "used%s. %s"),
    ucfirst(an(lc_corstr_label(res$gee_corstr))), lc_corstr_label(res$gee_corstr),
    if (isTRUE(res$gee_waves_used)) ", with an explicit visit-index waves= argument (required for this correlation structure to be identified correctly under missing/unbalanced follow-up)" else "",
    if (!is.na(res$gee_n_clusters %||% NA) && res$gee_n_clusters < 40)
      sprintf("The analysis had %d clusters (subjects), below the 40-cluster threshold at which the asymptotic sandwich variance estimator becomes anti-conservative (P2-longitudinal-change.md sec 3.3/5.2, up to 3.6x in a comparable worked example); the per-timepoint contrasts below still use the sandwich estimator, so P values for this run should be read with that caveat in mind. A coefficient-level small-sample-corrected (CR2) fit is provided separately for reference (tables/*_gee_small_cluster_robust.csv).", res$gee_n_clusters)
      else sprintf("The asymptotic sandwich (robust) variance estimator was used (%d clusters, at or above the 40-cluster threshold below which small-cluster bias becomes a concern).", res$gee_n_clusters %||% NA)) else ""

  svy_para <- if (identical(res$engine, "svyglm")) sprintf(paste(
    "All estimates incorporate the complex survey design (sampling weights%s%s), fit via",
    "design-based generalized estimating equations (survey::svyglm(), the algebraic equivalent",
    "of a design-weighted GEE with an independence working correlation; the survey package has",
    "no likelihood-based mixed-model estimator, P2-longitudinal-change.md sec 9). Coefficients",
    "are POPULATION-AVERAGED effects."),
    if (!is.null(res$svy_strata)) sprintf(", strata %s", res$svy_strata) else "",
    if (!is.null(res$svy_psu)) sprintf(", primary sampling units %s", res$svy_psu) else "") else ""

  interaction_para <- sprintf(paste(
    "The group-by-time interaction, and each timepoint's between-group difference, were both",
    "estimated from the same fitted model using the prespecified degrees-of-freedom method.",
    "Estimated marginal means (model-based, not raw observed means) are plotted and tabulated;",
    "raw observed means would be biased by informative dropout under this model's missingness",
    "assumption."))

  mult_para <- if (!identical(res$multiplicity, "none")) sprintf(
    "Per-timepoint P values were corrected for multiple comparisons across all timepoints jointly using the %s method; both the raw and the adjusted P are reported.",
    res$multiplicity) else "No correction for multiple comparisons across timepoints was applied (raw P values only); this is standard when a single primary timepoint was pre-specified, but not when all timepoints are being screened for significance."

  eff_para <- if (res$engine %in% c("gee") && !identical(res$outcome_type, "continuous")) sprintf(
    "The effect measure reported is a population-averaged %s.", res$effect_label$abbr) else
    if (identical(res$engine, "lmer") && !identical(res$outcome_type, "continuous")) sprintf(
    "The effect measure reported is a subject-specific %s.", res$effect_label$abbr) else
    if (identical(res$engine, "glmm")) sprintf(paste(
    "The effect measures reported are subject-specific (conditional) %s from a generalised linear mixed model:",
    "they compare groups for subjects who share the same random effects, and are not numerically",
    "interchangeable with population-averaged (marginal) %s from generalised estimating equations,",
    "which lie closer to the null for the same data."),
    if (identical(res$outcome_type, "binary")) "odds ratios" else "incidence rate ratios",
    if (identical(res$outcome_type, "binary")) "odds ratios" else "incidence rate ratios") else ""

  soft <- software_statement(res$packages, alpha = res$alpha)

  paste(c(design_para, gee_para, svy_para, interaction_para, mult_para, eff_para, soft), collapse = " ")
}

#' results_en(): numbers pulled straight from res$diff_table/res$jt_p, never
#' retyped.
results_en <- function(res) {
  ci_txt <- .ci_pct_txt(res$alpha)
  jt_txt <- if (!is.na(res$jt_p)) sprintf(
    "The group-by-time interaction was %s (P %s).",
    if (res$jt_p < res$alpha) "statistically significant" else "not statistically significant",
    fmt_p(res$jt_p, style = "eq")) else "The group-by-time interaction test could not be computed."

  dt <- res$diff_table
  ratio <- isTRUE(res$effect_label$ratio)
  tp_lines <- character(0)
  if (is.data.frame(dt) && nrow(dt)) {
    for (i in seq_len(nrow(dt))) {
      lbl <- if (ratio) sprintf("%s = %.2f (%s CI %s)", res$effect_label$abbr, dt$estimate[i], ci_txt, fmt_ci(dt$ci_low[i], dt$ci_high[i]))
             else sprintf("mean difference = %.2f (%s CI %s)", dt$estimate[i], ci_txt, fmt_ci(dt$ci_low[i], dt$ci_high[i]))
      padj <- if (!is.na(dt$p_adjusted[i])) sprintf(", %s-adjusted %s", dt$p_adj_method[i], fmt_p(dt$p_adjusted[i], style = "full")) else ""
      tp_lines <- c(tp_lines, sprintf("At %s %s, %s: %s (%s%s).", res$time_label, dt$level[i], dt$term[i], lbl, fmt_p(dt$p_value[i], style = "full"), padj))
    }
  }

  conflict_note <- if (!is.na(res$jt_p) && res$jt_p >= res$alpha && is.data.frame(dt) && any(!is.na(dt$p_value) & dt$p_value < res$alpha)) paste(
    "The omnibus interaction did not reach significance while at least one individual timepoint did;",
    "see qc/warnings.md (rule LC-05) before treating the single-timepoint result as the primary finding.") else ""

  # --time-type continuous's own primary estimand -- how much FASTER one
  # group changed than the other -- is the slope DIFFERENCE (emtrends'
  # revpairwise contrast), not the per-timepoint contrasts above (those
  # answer a different question, "how much difference at each visit").
  # Previously computed (tables/*_slopes_by_group.md) but never mentioned in
  # Results at all, so a continuous-time run's stated purpose (SKILL.md:
  # "how much faster did one group change") never actually reached the
  # drafted prose.
  slope_note <- if (is.data.frame(res$slope_diff_table) && nrow(res$slope_diff_table)) {
    sdt <- res$slope_diff_table
    lines <- vapply(seq_len(nrow(sdt)), function(i) sprintf(
      "The linear rate of change in %s over %s differed between %s: slope difference = %.2f (%s CI %s) (%s).",
      res$outcome_label, res$time_label, sdt$contrast[i], sdt$estimate[i], ci_txt,
      fmt_ci(sdt$ci_low[i], sdt$ci_high[i]), fmt_p(sdt$p_value[i], style = "full")), character(1))
    paste(lines, collapse = " ")
  } else ""

  sens_note <- if (isTRUE(res$sensitivity_written)) {
    reasons <- res$sensitivity_reasons %||% character(0)
    why <- oxford(c(
      if ("borderline_p" %in% reasons) "one or more per-timepoint P values fell in the [0.01, 0.10] band (rule LC-04)",
      if ("random_effects_fallback" %in% reasons) "the random-effects structure was forced to fall back to a random-intercept-only model (rule LC-03)"))
    sprintf("An alternate-engine/structure sensitivity comparison is reported in tables/*_engine_sensitivity.md, triggered because %s.", why)
  } else ""

  paste(c(sprintf("Analysis was based on %d subjects (%d observations).", res$n_subjects_used, res$n_rows_used),
         jt_txt, tp_lines, slope_note, conflict_note, sens_note), collapse = " ")
}

legend_en <- function(res) {
  # model_desc branches on ENGINE, not design -- a GEE/svyglm run is not a
  # "linear mixed model" just because --design happened to be "cohort" (the
  # same defect fixed in methods_en()'s design_para; the legend had its own
  # separate, unbranched copy of this hard-coded design->text mapping).
  model_desc <- switch(res$engine,
    mmrm = "MMRM", lmer = "linear mixed model", glmm = "generalised linear mixed model",
    gee = "GEE model", svyglm = "design-based (survey-weighted) GEE model",
    "model")
  # The plotted quantity is the EMM (a group*time LEVEL, on the outcome's
  # own reporting scale), not the between-group CONTRAST -- res$effect_label
  # $abbr (mean_diff/OR/IRR) describes the latter, and printing it here
  # ("Estimated marginal means (mean_diff) of ...") was simply the wrong
  # scale word for what the figure shows.
  emm_scale_txt <- switch(res$outcome_type,
    continuous = "raw outcome scale", binary = "probability scale", count = "rate scale",
    "model scale")
  leg <- sprintf(paste(
    "Figure 1. Estimated marginal means (%s) of %s by %s over time, from the %s described in Methods.",
    "Error bars are %s. n_unweighted per point is the observed group x time cell count (not the",
    "model's effective sample size); see tables/*_emm_by_timepoint.csv."),
    emm_scale_txt, res$outcome_label, res$group_label, model_desc, "+/- SE")
  if (identical(res$engine, "glmm")) {
    leg <- paste(leg, "Values are for a subject whose random effects are zero (conditional on the random effects), not population averages.")
  }
  leg
}
