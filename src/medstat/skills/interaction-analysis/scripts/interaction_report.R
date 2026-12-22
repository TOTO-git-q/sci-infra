# interaction_report.R -- Methods/Results/knol-table-footnote prose for
# interaction-analysis. ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# Uses _shared/scripts/report_engine.R's formatting primitives (fmt_ci,
# fmt_p, alpha_phrase, software_statement, survey_weighting_statement,
# pkg_phrase) directly rather than the slot-fill template registry -- this
# module's paragraphs are heavily conditional on mode/recode/scale/ci-method
# in a way that is clearer as plain sprintf() built on top of those
# primitives than as a fixed template string; the primitives are what
# actually prevents the "P = <0.001" / mismatched-CI-dash class of bug
# (P0-assoc-workflow.md's own reporting-templates.md notes both routes are
# legitimate as long as the primitives are used, not hand-rolled sprintf on
# raw numbers).
#
# `res` (built by run_interaction.R) is expected to carry at least:
#   exposure_a, exposure_b, outcome_var, outcome_type, mode, sampling,
#   covars, covars_b, weighted (logical), alpha, ci_method, scale,
#   recoded (logical), flip_a, flip_b, min_cell_pre,
#   labels_a, labels_b (list(low=, high=) -- the CURRENT low/high level
#     labels, i.e. already reflecting any Knol recode; see check_binary01()
#     and run_interaction.R's cur_low_a/cur_high_a/cur_low_b/cur_high_b),
#   fourcell (data.frame), knol_strata (data.frame),
#   delta (delta_measures() output), mover (mover_reri() output or NULL),
#   reri_est_used, reri_ci_used, reri_ci_method_used (the ONE RERI point
#     estimate/CI/method-label every reader-facing product must render --
#     see tests/audit-findings.md B-01: this is delta's unless
#     ci_method=="mover", in which case it is mover's; never derive a second,
#     independently-branching copy of this decision elsewhere),
#   mult (multiplicative_measures() output), mult_p_method,
#   prevalence, scale_sensitivity (list or NULL), rr_sens_status
#     ("ran"|"cox_not_supported"|"scale_or_forced"|"attempted_failed"|
#     "low_prevalence" -- see tests/audit-findings.md B-02),
#   n_cc, design_df, var_labels (named character vector or NULL), report_p

.ci_percent <- function(alpha) format(100 * (1 - (alpha %||% 0.05)), trim = TRUE, scientific = FALSE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

#' apply_var_labels()-equivalent for this module (kept local rather than
#' sourced from assoc-workflow's assoc_core.R so this module stays runnable
#' standalone). MUST be vectorized: called with res$covars/res$covars_b,
#' which are frequently length > 1 -- an early implementation used a scalar
#' is.na(name) inside an if(), which throws "the condition has length > 1"
#' on R >= 4.3 the first time --labels is combined with more than one
#' covariate; caught and fixed while building this module's own smoke test.
.disp <- function(name, var_labels) {
  if (is.null(var_labels) || !length(var_labels) || !length(name)) return(name)
  out <- as.character(name)
  hit <- !is.na(out) & out %in% names(var_labels)
  out[hit] <- unname(var_labels[out[hit]])
  out
}

#' The AP sentence -- fixed wording per P1 sec 2.3's documented systematic
#' misreading (two real NHANES papers say "X% of [outcome] cases were
#' caused by the interaction", which is wrong: AP's denominator is cases
#' among the DOUBLY EXPOSED, not all cases). Never generate any other AP
#' sentence shape from this engine.
#'
#' A NEGATIVE AP is a distinct third shape (in addition to "not computable"
#' and the normal 0-1 case): AP < 0 means the joint effect is SUB-additive,
#' not that a negative percentage of cases is "attributable" to anything (a
#' bare "-493.7% of the ... risk is attributable to their interaction" was
#' reproduced during this module's audit on a sparse-cell fixture --
#' tests/audit-findings.md B-05). Knol & VanderWeele's own attributable-
#' proportion interpretation only applies for AP in (0, 1].
ap_sentence <- function(ap_est, outcome_lbl, a_lbl, b_lbl) {
  if (!is.finite(ap_est)) {
    return(sprintf("AP was not computable for this model (see notes on the SI/AP computability gate)."))
  }
  if (ap_est < 0) {
    return(sprintf(
      "AP = %.3f is negative, indicating a sub-additive (less-than-additive) joint effect of %s and %s on %s risk among participants exposed to both, rather than a positive interaction; per Knol & VanderWeele (Int J Epidemiol 2012;41:514-20), AP is only interpreted as a percentage of attributable risk when it falls in the (0, 1] range.",
      ap_est, a_lbl, b_lbl, outcome_lbl))
  }
  sprintf("AP = %.3f indicates that %.1f%% of the %s risk among participants exposed to BOTH %s and %s is attributable to their interaction.",
          ap_est, 100 * ap_est, outcome_lbl, a_lbl, b_lbl)
}

#' The distribution two_sided_p() actually referred the Wald statistic to
#' (interaction_core.R::two_sided_p()): a t distribution with the design
#' degrees of freedom under a weighted/survey fit with a finite design_df,
#' a standard normal distribution otherwise. Used by BOTH methods_en()'s
#' p_note and knol_table_footnote()'s per-cell P sentence so the two always
#' describe the SAME formula the engine actually used (tests/audit-
#' findings.md B-06: the engine's own P was always t-distribution-correct,
#' but earlier text unconditionally described the normal-distribution
#' formula, off by a factor of about 6.5x at typical design df).
.p_dist_phrase <- function(res) {
  if (isTRUE(res$weighted) && is.finite(res$design_df) && res$design_df > 0) {
    sprintf("a t distribution with %d design degrees of freedom", as.integer(res$design_df))
  } else {
    "a standard normal distribution"
  }
}

.ci_method_label <- function(ci_method) {
  switch(ci_method,
         delta = "the delta method (Hosmer & Lemeshow, Epidemiology 1992;3:452-6)",
         mover = "MOVER (Zou, Am J Epidemiol 2008;168:212-24)",
         both = "both the delta method (Hosmer & Lemeshow, Epidemiology 1992;3:452-6) and MOVER (Zou, Am J Epidemiol 2008;168:212-24)",
         "the delta method")
}

#' methods_en(): four paragraphs -- Interaction model / Reference-category
#' and recoding / Additive-scale measures and CIs / Multiplicative-scale
#' test / Software (P1 sec 9's draft/methods.md spec, verbatim section
#' order).
#' B6: the adjustment set every model was fitted on (union of --covars and
#' --covars-b); falls back to that union when an older res lacks covars_fit.
.fitted_covars <- function(res) {
  res$covars_fit %||% unique(c(res$covars, res$covars_b))
}

methods_en <- function(res) {
  a_lbl <- .disp(res$exposure_a, res$var_labels); b_lbl <- .disp(res$exposure_b, res$var_labels)
  out_lbl <- .disp(res$outcome_var, res$var_labels)
  eff_word <- switch(res$outcome_type, logistic = "odds ratio", cox = "hazard ratio", "ratio")

  mode_txt <- if (identical(res$mode, "interaction")) {
    sprintf("Because interest was in intervening on both %s and %s, this was analyzed as a genuine statistical interaction (not effect modification), so the adjustment set above includes the confounders specified for each exposure (Knol & VanderWeele, Int J Epidemiol 2012;41:514-20).", a_lbl, b_lbl)
  } else {
    sprintf("Because interest was in identifying which stratum of %s the effect of %s was strongest in, this was analyzed as effect modification: only %s's confounder set was required to be controlled for (Knol & VanderWeele, Int J Epidemiol 2012;41:514-20).", b_lbl, a_lbl, a_lbl)
  }
  # B6 fix: state the adjustment set that was ACTUALLY fitted (the union of
  # --covars and --covars-b); the old "additionally considered adjusted for"
  # sentence described covariates that never entered the model.
  adj_set <- .fitted_covars(res)
  covars_txt <- if (length(adj_set)) paste(.disp(adj_set, res$var_labels), collapse = ", ") else NULL
  adj_clause <- if (!is.null(covars_txt)) sprintf("adjusted for %s", covars_txt) else "with no additional covariates"
  covars_b_txt <- ""
  m1 <- sprintf(
    "The joint effect of %s and %s on %s was modeled with a single %s regression containing both main-effect terms and their product term (%s x %s), %s.%s %s%s",
    a_lbl, b_lbl, out_lbl,
    switch(res$outcome_type, logistic = "logistic", cox = "Cox proportional-hazards", res$outcome_type),
    a_lbl, b_lbl, adj_clause, covars_b_txt, mode_txt,
    if (isTRUE(res$weighted)) paste0(" ", survey_weighting_statement(artifacts = "the four-cell table, the additive-scale measures, and the multiplicative-scale test")) else "")

  # Rule 5's template (P1 sec 6.5): "... the common reference category
  # ([A]=[a], [B]=[b]) ...", naming the two levels explicitly. Uses the
  # CURRENT (post-recode) low labels, res$labels_a$low/res$labels_b$low, so
  # the sentence names the actual new reference category rather than leaving
  # a reader to infer it from a bare "recoded" statement (tests/audit-
  # findings.md B-03/B-04: the direction of an auto-recode, and the original
  # coding of a non-0/1 exposure like a 1/2-coded variable, used to appear
  # in NO output product at all).
  m2 <- if (isTRUE(res$recoded)) {
    flip_txt <- if (isTRUE(res$flip_a) && isTRUE(res$flip_b)) sprintf("both %s and %s", a_lbl, b_lbl) else if (isTRUE(res$flip_a)) a_lbl else b_lbl
    new_ref_txt <- sprintf("(%s = %s, %s = %s)", a_lbl, res$labels_a$low %||% "0", b_lbl, res$labels_b$low %||% "0")
    sprintf("Because the doubly-unexposed category was not the observed lowest-risk category, %s %s recoded so that the stratum with the lowest fitted risk served as the common reference category %s, as required for the relative excess risk due to interaction to be interpretable (Knol et al., Eur J Epidemiol 2011;26:433-8).",
            flip_txt, if (isTRUE(res$flip_a) && isTRUE(res$flip_b)) "were" else "was", new_ref_txt)
  } else {
    "The doubly-unexposed category was already the observed lowest-risk category, so no exposure recoding was needed (Knol et al., Eur J Epidemiol 2011;26:433-8)."
  }

  # scale_note is driven by the SINGLE fact res$rr_sens_status (set by
  # run_interaction.R from the same variable that actually decided whether
  # tables/*_scale_sensitivity.csv was written), never a second,
  # independently-derived guess about prevalence here -- this is the fix for
  # tests/audit-findings.md B-02, where a Cox run with 47.4% event
  # prevalence had this sentence unconditionally say "did not exceed 20%"
  # while the SAME run's QC report claimed the sensitivity table had been
  # added. No internal file path or CLI flag is named in this prose (those
  # belong in qc/ and provenance/, not in Methods -- B-blocker "A dimension
  # 2" in tests/audit-findings.md).
  prev_word <- if (isTRUE(res$weighted)) "survey-weighted outcome prevalence" else "outcome prevalence"
  scale_note <- if (identical(res$scale, "rr")) {
    sprintf("Primary additive-scale measures were computed from %ss. %s", eff_word,
            switch(res$rr_sens_status %||% "attempted_failed",
              ran = "A risk-ratio-scale sensitivity analysis (Poisson regression) was additionally performed at the user's request.",
              cox_not_supported = "The requested risk-ratio-scale sensitivity analysis is not implemented for a Cox (time-to-event) outcome and was not performed.",
              "The requested risk-ratio-scale sensitivity analysis (Poisson regression) could not be fitted and is not reported."))
  } else {
    switch(res$rr_sens_status %||% "low_prevalence",
      ran = sprintf("Additive-scale measures were computed from %ss; because %s exceeded 20%%, a rate-ratio-scale sensitivity analysis (Poisson regression) was additionally performed, because odds ratios can exaggerate additive-interaction measures once the outcome is not rare (Knol & VanderWeele, Int J Epidemiol 2012;41:514-20).", eff_word, prev_word),
      cox_not_supported = sprintf("Additive-scale measures were computed from %ss; a rate-ratio-scale sensitivity analysis was not performed because this engine version does not implement one for a Cox (time-to-event) outcome, regardless of outcome prevalence.", eff_word),
      scale_or_forced = sprintf("Additive-scale measures were computed from %ss, per user specification (the odds-ratio/hazard-ratio scale was requested for the primary analysis); no rate-ratio-scale sensitivity analysis was performed.", eff_word),
      attempted_failed = sprintf("Additive-scale measures were computed from %ss; a rate-ratio-scale sensitivity analysis was attempted because %s exceeded 20%% but the sensitivity model failed to fit.", eff_word, prev_word),
      sprintf("Additive-scale measures were computed from %ss; %s did not exceed 20%%, so no rate-ratio-scale sensitivity analysis was triggered.", eff_word, prev_word))
  }
  p_note <- if (isTRUE(res$report_p)) {
    sprintf("Additive-scale P values are two-sided, from %s, never the one-sided value some third-party software packages compute by default.", .p_dist_phrase(res))
  } else {
    sprintf("Additive-scale P values were not reported by default (confidence intervals only, matching Knol & VanderWeele's own template); when reported, they are always two-sided, from %s, never the one-sided value some third-party software packages compute by default.", .p_dist_phrase(res))
  }
  m3 <- sprintf(
    "The relative excess risk due to interaction (RERI), the attributable proportion due to interaction (AP), and the synergy index (SI) were computed with confidence intervals from %s. %s %s SI was set to not estimable whenever the doubly-unexposed category was not (after any recoding) the lowest-risk category, per the same computability condition Knol et al. (2011) describe.",
    .ci_method_label(res$ci_method), scale_note, p_note)

  design_df_txt <- if (isTRUE(res$weighted) && is.finite(res$design_df)) sprintf(" = %d", as.integer(res$design_df)) else ""
  mult_test_txt <- if (isTRUE(res$weighted)) {
    sprintf("a design-based Wald test (F reference distribution, design degrees of freedom%s) on the product term", design_df_txt)
  } else {
    "a two-sided Wald test on the product term's coefficient"
  }
  m4 <- sprintf(
    "Multiplicative-scale interaction (the ratio of %ss, mathematically equal to the exponentiated %s x %s product-term coefficient) was tested with %s.",
    eff_word, a_lbl, b_lbl, mult_test_txt)

  # Only names packages this run actually used (assoc-workflow's own
  # documented house rule, BUG HISTORY M6 in that module) -- sandwich is
  # named only when the non-survey RR-scale sensitivity actually used its
  # robust vcov (fit_rr_scale() falls back to the model-based Poisson vcov,
  # with a message(), if sandwich could not be loaded).
  pkgs <- unique(c(if (isTRUE(res$weighted)) "survey" else NULL,
                    if (identical(res$outcome_type, "cox")) "survival" else NULL, "msm",
                    if (isTRUE(res$ran_rr_sensitivity) && !isTRUE(res$weighted) && isTRUE(res$rr_used_sandwich)) "sandwich" else NULL))
  m5 <- software_statement(pkgs, alpha = res$alpha)

  c(m1, "", m2, "", m3, "", m4, "", m5)
}

#' results_en(): four paragraphs -- cell effects / within-strata effects /
#' additive-scale / multiplicative-scale (P1 sec 9's draft/results.md spec).
results_en <- function(res) {
  a_lbl <- .disp(res$exposure_a, res$var_labels); b_lbl <- .disp(res$exposure_b, res$var_labels)
  out_lbl <- .disp(res$outcome_var, res$var_labels)
  eff <- toupper(switch(res$outcome_type, logistic = "OR", cox = "HR", "ratio"))
  fc <- res$fourcell

  cell <- function(av, bv) fc[fc$a_level == av & fc$b_level == bv, , drop = FALSE]
  c10 <- cell(1, 0); c01 <- cell(0, 1); c11 <- cell(1, 1); c00 <- cell(0, 0)
  r1 <- sprintf(
    "Compared with participants exposed to neither %s nor %s (n = %d with, %d without %s), the %s was %s for %s alone (n = %d with, %d without %s), %s for %s alone (n = %d with, %d without %s), and %s for both %s and %s together (n = %d with, %d without %s).",
    a_lbl, b_lbl, c00$n_with_outcome, c00$n_without_outcome, out_lbl, eff,
    format_ci(c10$estimate, c10$ci_low, c10$ci_high), a_lbl, c10$n_with_outcome, c10$n_without_outcome, out_lbl,
    format_ci(c01$estimate, c01$ci_low, c01$ci_high), b_lbl, c01$n_with_outcome, c01$n_without_outcome, out_lbl,
    format_ci(c11$estimate, c11$ci_low, c11$ci_high), a_lbl, b_lbl, c11$n_with_outcome, c11$n_without_outcome, out_lbl)

  st <- res$knol_strata
  r2 <- if (identical(res$mode, "interaction")) {
    sprintf("Within strata of %s = 0, the %s for %s was %s; within strata of %s = 1, it was %s. Within strata of %s = 0, the %s for %s was %s; within strata of %s = 1, it was %s.",
            b_lbl, eff, a_lbl, format_ci(st$estimate[1], st$ci_low[1], st$ci_high[1]),
            b_lbl, format_ci(st$estimate[2], st$ci_low[2], st$ci_high[2]),
            a_lbl, eff, b_lbl, format_ci(st$estimate[3], st$ci_low[3], st$ci_high[3]),
            a_lbl, format_ci(st$estimate[4], st$ci_low[4], st$ci_high[4]))
  } else {
    sprintf("Within strata of %s = 0, the %s for %s was %s; within strata of %s = 1, it was %s.",
            b_lbl, eff, a_lbl, format_ci(st$estimate[1], st$ci_low[1], st$ci_high[1]),
            b_lbl, format_ci(st$estimate[2], st$ci_low[2], st$ci_high[2]))
  }

  d <- res$delta
  ci_method_txt <- res$ci_method
  # res$reri_est_used/res$reri_ci_used are the SINGLE source of truth for
  # which RERI point estimate/CI this run reports (delta's, unless
  # --ci-method mover, in which case mover's) -- computed ONCE in
  # run_interaction.R and read here, in knol_table_footnote(), in
  # results.json, and in the effect table, so the four can never again print
  # four different numbers for the same RERI (tests/audit-findings.md B-01).
  # format_ci(estimate, lo, hi) already embeds the point estimate in its
  # returned string ("3.74 (-1.84, 9.32)") -- it must NOT be wrapped in a
  # second "X = %.3f (%s)" sprintf() around it, which would silently double
  # the estimate ("RERI = 3.740 (3.74 (-1.84, 9.32))"); reproduced and fixed
  # during this module's own build (see tests/run_smoke_test.R).
  p_txt <- function(p) if (isTRUE(res$report_p) && is.finite(p)) sprintf(" (%s)", fmt_p(p)) else ""
  reri_txt <- paste0(format_ci(res$reri_est_used, res$reri_ci_used[1], res$reri_ci_used[2]), p_txt(d$RERI_p))
  ap_txt <- paste0(format_ci(d$AP, d$AP_ci[1], d$AP_ci[2]), p_txt(d$AP_p))
  si_txt <- if (is.finite(d$SI)) sprintf("SI = %s%s", format_ci(d$SI, d$SI_ci[1], d$SI_ci[2]), p_txt(d$SI_p)) else
    "SI was not estimable (the doubly-unexposed category was not the lowest-risk category, or a main-effect OR was below 1; see Methods)"
  r3 <- sprintf(
    "On the additive scale, RERI = %s and AP = %s; %s. %s%s",
    reri_txt, ap_txt, si_txt,
    ap_sentence(d$AP, out_lbl, a_lbl, b_lbl),
    if (!is.null(res$mover) && identical(ci_method_txt, "both")) sprintf(" MOVER gave RERI %s%% CI %s, as a sensitivity check.", .ci_percent(res$alpha), format_ci(res$mover$RERI, res$mover$ci[1], res$mover$ci[2])) else "")

  m <- res$mult
  r4 <- sprintf("On the multiplicative scale, the ratio of %ss was %s%s.",
                eff, format_ci(m$estimate, m$ci[1], m$ci[2]),
                if (is.finite(m$p_value)) sprintf(" (%s)", fmt_p(m$p_value)) else "")

  c(r1, "", r2, "", r3, "", r4)
}

#' Knol table footnote -- the three lines P1 sec 1.3 requires verbatim
#' (measure of interaction on additive scale; on multiplicative scale;
#' confounder list -- step 4), plus the "counts are raw, do not recompute
#' the effect estimate from them" caveat P1 sec 1.4's worked example shows
#' is necessary.
knol_table_footnote <- function(res) {
  a_lbl <- .disp(res$exposure_a, res$var_labels); b_lbl <- .disp(res$exposure_b, res$var_labels)
  d <- res$delta; m <- res$mult
  eff <- switch(res$outcome_type, logistic = "OR", cox = "HR", "ratio")
  p_txt <- function(p) if (isTRUE(res$report_p) && is.finite(p)) sprintf("; %s", fmt_p(p)) else ""
  si_txt <- if (is.finite(d$SI)) sprintf("SI (%s%% CI) = %s%s", .ci_percent(res$alpha), format_ci(d$SI, d$SI_ci[1], d$SI_ci[2]), p_txt(d$SI_p)) else "SI = not estimable"
  interaction_word <- if (identical(res$mode, "interaction")) "interaction" else "effect modification"
  # RERI: reads res$reri_est_used/res$reri_ci_used, the SAME single source of
  # truth results_en()/results.json/the effect table read (see that block's
  # comment) -- this footnote used to hard-code d$RERI/d$RERI_ci (always
  # delta's), so a --ci-method mover run printed a DIFFERENT RERI CI here
  # than in draft/results.md and tables/*_interaction_measures.csv, while
  # draft/methods.md correctly said "MOVER" (tests/audit-findings.md B-01).
  # Under --ci-method both, reri_est_used/reri_ci_used still read delta (the
  # primary row), so the MOVER sensitivity CI is named explicitly here too,
  # rather than silently going unmentioned in the one product most likely to
  # be read on its own.
  both_mover_txt <- if (identical(res$ci_method, "both") && !is.null(res$mover))
    sprintf(" (delta method; MOVER sensitivity RERI %s%% CI %s in tables/*_interaction_measures.csv)", .ci_percent(res$alpha), format_ci(res$mover$RERI, res$mover$ci[1], res$mover$ci[2])) else ""
  l1 <- sprintf("Measure of %s on additive scale: RERI (%s%% CI) = %s%s%s; AP (%s%% CI) = %s%s; %s.",
                interaction_word, .ci_percent(res$alpha), format_ci(res$reri_est_used, res$reri_ci_used[1], res$reri_ci_used[2]), p_txt(d$RERI_p), both_mover_txt,
                .ci_percent(res$alpha), format_ci(d$AP, d$AP_ci[1], d$AP_ci[2]), p_txt(d$AP_p), si_txt)
  l2 <- sprintf("Measure of %s on multiplicative scale: ratio of %ss (%s%% CI) = %s%s.",
                interaction_word, eff, .ci_percent(res$alpha), format_ci(m$estimate, m$ci[1], m$ci[2]),
                if (is.finite(m$p_value)) sprintf("; %s", fmt_p(m$p_value)) else "")
  adj_set <- .fitted_covars(res)  # B6: the union actually fitted
  covars_txt <- if (length(adj_set)) paste(.disp(adj_set, res$var_labels), collapse = ", ") else NULL
  l3 <- sprintf("%ss are %s.", eff, if (!is.null(covars_txt)) sprintf("adjusted for %s", covars_txt) else "unadjusted")
  l4 <- sprintf("N with/without outcome are unweighted raw counts; the effect estimates are model-adjusted and cannot be recomputed directly from these counts (Knol & VanderWeele, Int J Epidemiol 2012;41:514-20). Each cell's P value is from a two-sided Wald test referred to %s.", .p_dist_phrase(res))
  # Names the actual new reference category (the CURRENT low labels), same
  # rule-5 template as methods_en()'s m2 -- see that block's comment for why
  # (tests/audit-findings.md B-03/B-04).
  l5 <- if (isTRUE(res$recoded)) {
    sprintf("%s and/or %s were recoded so that the lowest-risk cell (%s = %s, %s = %s) is the reference (Knol et al., Eur J Epidemiol 2011;26:433-8); see provenance/*_spec_used.yaml for the original coding.",
            a_lbl, b_lbl, a_lbl, res$labels_a$low %||% "0", b_lbl, res$labels_b$low %||% "0")
  } else NULL
  c(l1, l2, l3, l4, l5)
}

# ---------------------------------------------------------- CN (compact) ----
# Compact, numerically-real Chinese summary (same convention as
# assoc-workflow's methods_cn/results_cn: not a full parallel translation,
# a short summary with the same numbers -- CLI --lang cn|both is offered
# for parity with the sibling modules, but every deliverable this suite
# promises only needs to exist in English). ASCII-only source per
# _shared/docs/CONVENTIONS.md rule 2: Chinese characters are written as
# \uXXXX escapes (R interprets these as UTF-8 at parse time; the rendered
# OUTPUT is genuine Chinese text, only the .R SOURCE stays pure ASCII bytes),
# same convention as assoc-workflow/scripts/assoc_report.R's own .ZH table.
#' methods_cn()/results_cn() route every reader-facing name through .disp()
#' exactly like methods_en()/results_en() do -- the Chinese summary used to
#' read res$exposure_a/res$exposure_b/res$covars directly, so it printed raw
#' database column names (and an R function name, "regTermTest(...)") even
#' on a run that supplied full --labels and got a clean English Methods
#' section (tests/audit-findings.md B-blocker "A dimension 2"). Neither
#' function is a full parallel translation of the English draft -- see the
#' file-header comment -- but the labels/wording discipline is the same.
methods_cn <- function(res) {
  a_lbl <- .disp(res$exposure_a, res$var_labels); b_lbl <- .disp(res$exposure_b, res$var_labels)
  adj_set <- .fitted_covars(res)  # B6: the union actually fitted
  covars_cn <- if (length(adj_set)) paste(.disp(adj_set, res$var_labels), collapse = ",") else "\u65e0\u534f\u53d8\u91cf"
  sprintf("[CN] %s x %s \u7684\u8054\u5408\u4f5c\u7528\u4ee5%s\u56de\u5f52(%s x %s\u4e58\u79ef\u9879)\u5efa\u6a21, \u8c03\u6574%s%s\u3002\u53c2\u7167\u683c%s\u3002\u52a0\u6cd5\u5c3a\u5ea6\u7528%s\u8ba1\u7b97CI, \u9ed8\u8ba4\u4e0d\u62a5P\u503c\u3002\u4e58\u6cd5\u5c3a\u5ea6\u7528%s\u68c0\u9a8c\u3002",
          a_lbl, b_lbl, switch(res$outcome_type, logistic = "logistic", cox = "Cox", res$outcome_type),
          a_lbl, b_lbl, covars_cn,
          if (isTRUE(res$weighted)) ", \u7eb3\u5165\u590d\u6742\u62bd\u6837\u8bbe\u8ba1" else "",
          if (isTRUE(res$recoded)) "\u5df2\u6309\u6700\u4f4e\u98ce\u9669\u683c\u91cd\u65b0\u7f16\u7801" else "\u4e3a\u53cc\u672a\u66b4\u9732\u683c(\u672a\u91cd\u7f16\u7801)",
          .ci_method_label(res$ci_method), if (isTRUE(res$weighted)) "\u57fa\u4e8e\u8bbe\u8ba1\u81ea\u7531\u5ea6\u7684Wald\u68c0\u9a8c(F\u5206\u5e03)" else "Wald\u68c0\u9a8c")
}
results_cn <- function(res) {
  d <- res$delta; m <- res$mult
  sprintf("[CN] RERI = %.3f (%.3f to %.3f), AP = %.3f (%.3f to %.3f), %s\u3002\u4e58\u6cd5\u5c3a\u5ea6\u6bd4\u503c = %.3f (%.3f to %.3f)%s\u3002",
          res$reri_est_used, res$reri_ci_used[1], res$reri_ci_used[2], d$AP, d$AP_ci[1], d$AP_ci[2],
          if (is.finite(d$SI)) sprintf("SI = %.3f (%.3f to %.3f)", d$SI, d$SI_ci[1], d$SI_ci[2]) else "SI\u4e0d\u53ef\u4f30\u8ba1",
          m$estimate, m$ci[1], m$ci[2], if (is.finite(m$p_value)) sprintf(", P = %.3f", m$p_value) else "")
}
