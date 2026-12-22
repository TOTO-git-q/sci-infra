# ps_report.R -- Methods/Results/figure-legend drafting for
# propensity-score. ASCII only (CONVENTIONS.md rule 2). Assumes
# report_engine.R has already been source()'d.
#
# The target-population caveat is stated once in Methods and once in the
# effect-table note. Repeating it in Results, robustness prose, and figure
# legends obscures the estimates rather than helping the reader.

TARGET_POP_SENTENCE <- paste(
  "Propensity-score matching, inverse probability of treatment weighting and overlap weighting",
  "estimate effects in different target populations (the matched subset, the declared ATT/ATE",
  "population, and the population with clinical equipoise, respectively). Differences between",
  "the estimates therefore do not by themselves indicate a lack of robustness.")

.method_label <- c(psm = "1:1 nearest-neighbour propensity-score matching",
                   iptw = "inverse probability of treatment weighting",
                   overlap = "overlap weighting")

.estimand_pop <- c(ATT = "the average treatment effect in the treated (ATT)",
                   ATE = "the average treatment effect in the overall population (ATE)",
                   ATO = "the average treatment effect in the population with clinical equipoise (ATO)")

#' How a treatment LEVEL (res$level1/res$level0, raw values such as "1"/"0"
#' or "SGLT2 inhibitor") should read in reader-facing prose. Three routes,
#' in priority order:
#'   1. --treated-label / --control-label, if given -- a clean arm name with
#'      no machine token in it at all.
#'   2. Otherwise, the raw level is ALWAYS qualified by the (labelled, if
#'      --labels covers it) exposure variable name, e.g. "sglt2i = 1" or,
#'      with --labels "sglt2i=SGLT2 inhibitor", "SGLT2 inhibitor = 1" -- so a
#'      bare, unqualified "1" or "0" can never reach the draft (B1 in the
#'      acceptance report: the exposure was never named anywhere in the
#'      Methods/Results/legend even when a full --labels map was supplied).
#' This intentionally does NOT special-case --labels entries keyed by the
#' raw level value (e.g. --labels "1=...;0=...") -- that undocumented trick
#' contradicted apply_var_labels()'s own contract comment (ps_core.R:36-46:
#' "never applied to data VALUES"); --treated-label/--control-label is the
#' documented, contract-respecting replacement for it.
.level_disp <- function(res, level_raw) {
  treated <- identical(as.character(level_raw), as.character(res$level1))
  explicit <- if (treated) res$treated_label else res$control_label
  if (!is.null(explicit) && nzchar(explicit)) return(explicit)
  treatment_lbl <- apply_var_labels(res$treatment %||% "treatment", res$var_labels, fallback = "the exposure")
  sprintf("%s = %s", treatment_lbl, level_raw)
}

#' res: the list assembled by run_ps.R (see that file's `res <- list(...)`)
methods_en <- function(res) {
  lbl <- function(x) apply_var_labels(x, res$var_labels, fallback = "the covariate")
  d1 <- .level_disp(res, res$level1); d0 <- .level_disp(res, res$level0)
  p <- character(0)

  p <- c(p, sprintf(
    "Participants classified as %s (n = %d) were compared with those classified as %s (n = %d) on %s%s using propensity-score methods. The propensity score for %s (versus %s) was estimated with a logistic-regression model regressing treatment status on %s%s (Brookhart et al. 2006, PMID 16624967).",
    d1, res$n_treated, d0, res$n_control, apply_var_labels(res$outcome_var, res$var_labels, fallback = "the outcome"),
    if (res$outcome_type == "cox") sprintf(" (time to event, %s)", apply_var_labels(res$time_var, res$var_labels, fallback = "the follow-up time")) else "",
    d1, d0, oxford(lbl(res$confounders)),
    if (res$standardized) sprintf(" (continuous covariates %s were z-standardised before model fitting because the design-matrix condition number exceeded 1000; the fitted propensity score is numerically unchanged)", oxford(lbl(res$cont_vars_standardized))) else ""))

  if (isTRUE(res$n_dropped > 0)) {
    p <- c(p, missing_data_statement(lbl(names(res$missing_by_var %||% character(0))),
                                     res$n_dropped, res$n_total %||% (res$n_dropped + res$n_cc)))
  }

  p <- c(p, sprintf(
    "Overlap of the propensity-score distributions was assessed before any method was selected (Hashimoto & Yasunaga 2025, PMID 40697798): the common support region covered %.1f%% of the analytic sample.",
    res$overlap$summary$value[res$overlap$summary$stat == "coverage_pct"]))

  if ("psm" %in% res$methods) {
    p <- c(p, sprintf(
      "Participants were matched on the logit of the propensity score using a caliper of %.1f standard deviations (Austin 2011, PMID 20925139), with %s matching (ratio %d:1, %s), yielding %d matched participants (%d treated).",
      res$caliper, res$match_method, res$ratio, if (res$replace) "with replacement" else "without replacement",
      res$psm$n_matched, res$psm$n_treated_matched))
  }
  if ("iptw" %in% res$methods) {
    p <- c(p, sprintf(
      "Inverse probability of treatment weights targeting %s%s were constructed as %s.",
      .estimand_pop[[res$iptw$estimand]], if (res$stabilize) " (stabilised)" else "",
      if (res$iptw$estimand == "ATE") "1/PS for the treated and 1/(1-PS) for the untreated" else "1 for the treated and PS/(1-PS) for the untreated"))
  }
  if ("overlap" %in% res$methods) {
    p <- c(p, paste(
      "Overlap weights (1-PS for the treated, PS for the untreated) were constructed to target the population with clinical equipoise (Li, Thomas & Li 2019, PMID 30189042); this weighting scheme guarantees exact balance of every covariate entering the propensity-score model, verified numerically after fitting (Zeng, Li, Wang & Li 2021, PMID 33174296)."))
  }

  p <- c(p, sprintf(
    "Covariate balance was assessed with standardised mean differences (pooled-SD denominator, binary covariates standardised rather than reported as raw proportion differences), variance ratios and Kolmogorov-Smirnov statistics (Austin 2009, PMID 19757444), computed with the cobalt package; balance was judged by these statistics, never by hypothesis-test P values on the matched/weighted sample, because such P values conflate imbalance with sample size (Austin 2009). Standardised mean differences below %.2f were considered well balanced and below %.2f acceptable.",
    res$smd_threshold, res$smd_acceptable))
  if (isTRUE(res$has_survey)) {
    p <- c(p, "Under the declared complex survey design, covariate balance was assessed with survey-weighted standardised mean differences (propensity-score weight combined with the sampling weight); the propensity-score-weight-only (non-survey-weighted) reference is reported in the QC report (PS-SVY-SMD), because the two are different estimands.")
  }

  var_bits <- c(
    "Effects on the matched sample used cluster-robust variance with matched-pair membership as the clustering variable; effects on the weighted samples used heteroscedasticity-consistent (HC0) robust variance",
    if (res$has_survey) "or, under the declared complex survey design, survey-weighted (svyglm/svycoxph) variance combining the propensity-score weight with the sampling weight" else NULL,
    "(Hashimoto & Yasunaga 2025, PMID 40697798); naive model-based variance was not used for any matched or weighted estimate.")
  p <- c(p, paste(var_bits, collapse = " "))
  if (isTRUE(res$has_survey)) {
    p <- c(p, "Under the declared complex survey design, the analysis rows of each estimate (complete cases, matched units or units kept after trimming) were treated as a subpopulation of the design built on all sampled rows, so that the strata and primary sampling units of excluded rows stay in the variance calculation.")
  }
  if (isTRUE(res$has_survey) && "psm" %in% res$methods) {
    p <- c(p, "The matched sample's variance under the declared complex survey design was computed with the matched units as that subpopulation (strata and primary sampling units of all sampled rows included); matched-pair membership was not additionally layered on as a further clustering level, a disclosed simplification relative to full pair-plus-design variance (see SKILL.md Known limitations).")
  }

  if (identical(res$outcome_type, "cox") && "psm" %in% res$methods) {
    p <- c(p, "The matched Cox model reports the marginal hazard ratio (cluster-robust variance clustered on matched pair), not the conditional within-pair hazard ratio, consistent with the ATT interpretation of matching (Austin's simulation comparison, see references/troubleshooting.md).")
  }

  p <- c(p, sprintf(
    "An unadjusted comparison and a multivariable-regression-adjusted comparison (covariates: %s) were additionally reported as reference rows, because propensity-score methods are not necessarily superior to conventional covariate adjustment (Elze et al. 2017, PMID 28104076).",
    oxford(lbl(res$regression_covars))))

  if (!is.null(res$caliper_sensitivity)) {
    p <- c(p, "As a sensitivity analysis, matching was repeated at calipers of 0.1, 0.2, 0.3 and 0.5 standard deviations of the logit propensity score.")
  }
  if (!is.null(res$trim_sensitivity)) {
    p <- c(p, "As a sensitivity analysis, four propensity-score trimming rules (Crump; symmetric 5th/95th percentile; Sturmer asymmetric; 1st/99th weight percentile) were applied before re-fitting the ATE-targeted weighted model; trimmed estimates do not correspond to the same causal parameter as the untrimmed estimate (Sturmer et al. 2010, PMID 20716704) and are reported as a sensitivity check only.")
  }

  p <- c(p, TARGET_POP_SENTENCE)
  p <- c(p, software_statement(res$packages, alpha = res$alpha))
  paste(p, collapse = " ")
}

results_en <- function(res) {
  lbl <- function(x) apply_var_labels(x, res$var_labels, fallback = "the covariate")
  d1 <- .level_disp(res, res$level1); d0 <- .level_disp(res, res$level0)
  et <- res$effect_table
  eff <- res$effect
  p <- character(0)

  p <- c(p, sprintf("%d participants (%d treated, %d untreated) were analysed.", res$n_cc, res$n_treated, res$n_control))

  un <- et[et$analysis_id == "Unadjusted", ]
  ra <- et[et$analysis_id == "Regression-adjusted", ]
  if (nrow(un)) p <- c(p, sprintf("Unadjusted, the %s for %s associated with %s (versus %s) was %.2f (%s%% CI %s, %s).",
                                  eff$word, apply_var_labels(res$outcome_var, res$var_labels, fallback = "the outcome"), d1, d0, un$estimate[1],
                                  .ci_pct(res$alpha), fmt_ci(un$ci_low[1], un$ci_high[1]), fmt_p(un$p_value[1])))
  if (nrow(ra)) p <- c(p, sprintf("After multivariable regression adjustment, the %s was %.2f (%s%% CI %s, %s).",
                                  eff$word, ra$estimate[1], .ci_pct(res$alpha), fmt_ci(ra$ci_low[1], ra$ci_high[1]), fmt_p(ra$p_value[1])))

  for (m in c("PSM", "IPTW", "Overlap weighting")) {
    row <- et[et$analysis_id == m, ]
    if (!nrow(row)) next
    bal <- res$balance_verdicts[[m]]
    smd_num <- bal$max_smd %||% NA_real_
    smd_txt <- if (!is.na(smd_num) && abs(smd_num) < 0.001) "<0.001" else sprintf("%.3f", smd_num)
    p <- c(p, sprintf("%s (n = %d): %s = %.2f (%s%% CI %s, %s); maximum absolute standardised mean difference = %s (%s).",
                      m, row$n_unweighted[1], eff$word, row$estimate[1], .ci_pct(res$alpha),
                      fmt_ci(row$ci_low[1], row$ci_high[1]), fmt_p(row$p_value[1]),
                      smd_txt,
                      switch(bal$tier %||% "unknown", pass = "well balanced", warn = "acceptable balance",
                            high = "poorly balanced, excluded from primary-analysis eligibility", "balance not summarised")))
  }

  p <- c(p, sprintf("The declared primary estimand was %s (role: %s); the primary-analysis row above is %s.",
                    res$estimand, res$role, res$primary_method %||% "not determined"))
  if (!is.null(res$caliper_sensitivity)) {
    cs <- res$caliper_sensitivity
    p <- c(p, sprintf("Across calipers 0.1-0.5 standard deviations, the matched estimate ranged from %.2f to %.2f (n matched %d-%d), maximum |SMD| ranged from %.3f to %.3f.",
                      min(cs$estimate, na.rm = TRUE), max(cs$estimate, na.rm = TRUE),
                      min(cs$n_matched, na.rm = TRUE), max(cs$n_matched, na.rm = TRUE),
                      min(cs$max_abs_smd, na.rm = TRUE), max(cs$max_abs_smd, na.rm = TRUE)))
  }
  paste(p, collapse = " ")
}

legend_en <- function(res) {
  d1 <- .level_disp(res, res$level1); d0 <- .level_disp(res, res$level0)
  c(sprintf("Figure. Effect of %s (versus %s) on %s across propensity-score methods, alongside unadjusted and regression-adjusted reference rows.",
           d1, d0, apply_var_labels(res$outcome_var, res$var_labels, fallback = "the outcome")),
   sprintf("Point size is proportional to inverse-variance; %s%% confidence intervals shown.", .ci_pct(res$alpha)))
}

.ci_pct <- function(alpha) sprintf("%s", format(100 * (1 - alpha), trim = TRUE))

#' Auto-generated robustness paragraph: compares the primary-eligible
#' methods' point estimates and states, in one place, whether the sign and
#' approximate magnitude agree -- never phrased as "not robust" purely
#' because different-estimand methods disagree in magnitude (P2 sec 1.3).
#' When the point estimates disagree in sign but every method's interval
#' still crosses the null, that is explicitly NOT the same claim as a real
#' sign conflict (two null-spanning estimates are both compatible with "no
#' difference"), so the wording says so rather than reading as a needless
#' alarm (minor 15 in the acceptance report).
robustness_paragraph <- function(res) {
  et <- res$effect_table
  rows <- et[et$analysis_id %in% c("PSM", "IPTW", "Overlap weighting"), ]
  rows <- rows[!is.na(rows$estimate), ]
  if (nrow(rows) < 2) return("Fewer than two propensity-score methods produced a usable estimate; a cross-method robustness statement is not made.")
  null_v <- if (isTRUE(res$effect$ratio)) 1 else 0
  same_sign <- length(unique(sign(rows$estimate - null_v))) == 1
  all_span_null <- all(rows$ci_low <= null_v & rows$ci_high >= null_v, na.rm = TRUE)
  eligible <- rows$analysis_id[vapply(rows$analysis_id, function(m) {
    tier <- res$balance_verdicts[[m]]$tier %||% "unknown"
    tier %in% c("pass", "warn")
  }, logical(1))]
  direction_txt <- if (same_sign) {
    "same"
  } else if (all_span_null) {
    "nominally opposite, but every method's interval crosses the null value -- this is compatible with no difference between methods, not a genuine sign conflict"
  } else {
    "opposite (or mixed)"
  }
  sprintf(
    "%d of %d methods were balance-eligible for primary-analysis interpretation (%s). Across those, the estimates pointed in the %s direction relative to the null.",
    length(eligible), nrow(rows), if (length(eligible)) paste(eligible, collapse = ", ") else "none",
    direction_txt)
}

#' Auto-generated Limitations paragraph, produced only when there is
#' something to say (a method's own PS-BAL message promises "must be named
#' in Limitations", but nothing previously wrote that section -- minor 10 in
#' the acceptance report). Returns NULL (not an empty string) when no method
#' triggered warn/high balance, so run_ps.R can skip the whole section.
limitations_en <- function(res) {
  bv <- res$balance_verdicts %||% list()
  bad <- names(bv)[vapply(bv, function(x) (x$tier %||% "unknown") %in% c("warn", "high"), logical(1))]
  if (!length(bad)) return(NULL)
  parts <- vapply(bad, function(m) {
    t <- bv[[m]]$tier; mx <- bv[[m]]$max_smd
    sprintf("%s (max|SMD| = %.3g, %s)", m, mx,
           if (identical(t, "high")) "poorly balanced, excluded from primary-analysis eligibility" else "acceptable but not well balanced")
  }, character(1))
  sprintf(
    "Covariate balance after adjustment was not ideal for %s. Residual imbalance on the measured covariates may still confound the corresponding estimate(s), and no propensity-score method can rule out unmeasured confounding.",
    oxford(parts))
}

# ------------------------------------------------------------- Chinese -----
# NOT provided for this module, on purpose. P2-propensity-score.md sec 10's
# landing rule is explicit: "propensity-score de chanchu zhi yao Yingwen"
# (this module's deliverables are English-only) -- unlike assoc-workflow,
# which does draft a Chinese summary, this module's own spec says Chinese
# terminology is for this skill's own documentation and for talking to a
# user, never for a delivered artefact. run_ps.R accordingly only ever
# calls methods_en()/results_en() regardless of --lang.
