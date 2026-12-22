# assoc_report.R -- Methods/Results/figure-legend prose for assoc-workflow.
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# Consumes the "res" bundle run_assoc.R assembles (see run_assoc.R's
# comment block over the `res <- list(...)` construction for the exact
# shape) and _shared/scripts/report_engine.R's primitives/built-in
# templates. Numbers are read straight off the fitted-model tables passed
# in; nothing here re-derives an estimate.
#
# This file follows rcs_report.R's own convention (per docs/report_engine.md:
# "the two layers [primitives, declare_template()/fill()] are not mandatory;
# a paragraph with many optional clauses is often better served by ordinary
# sprintf() plus conditional character(0) accumulation") rather than
# registering slot-fill templates for every sentence -- Methods/Results here
# have exactly that shape (subgroups may or may not be declared, a survey
# design may or may not apply, RCS hand-off may or may not be offered).

# -------------------------------------------------------- Chinese summary --
# _shared/docs/CONVENTIONS.md rule 2 requires .R source files to be pure
# ASCII, including any string literal, not just comments (rcs-analysis's own
# rcs_report.R predates that rule and is UTF-8 -- not a precedent to follow
# here; see assoc-workflow/references/troubleshooting.md for the note).
# --lang cn/both is therefore served with a COMPACT summary, not a full
# parallel translation of methods_en()/results_en() -- every Chinese
# character below is a \uXXXX escape (still 100% ASCII bytes on disk), built
# once with utf8ToInt() against a plain-text source list and pasted in as a
# mechanical, round-trip-verified conversion, not typed by hand. See
# references/troubleshooting.md for the conversion recipe if this list ever
# needs to grow.
.ZH <- list(
  design_lead1 = "\u8fd9\u662f\u4e00\u9879",
  design_lead2 = "\u8bbe\u8ba1\u7684\u5173\u8054\u6027\u5206\u6790\uff0c\u7eb3\u5165",
  # BUG HISTORY (audit-findings.md M11): the old n_lead read "...NNNN
  # \u540d\u57fa\u7ebf\u6570\u636e\u5b8c\u6574\u7684\u53c2\u4e0e\u8005..."
  # ("NNNN participants with complete baseline data") attached to n_total,
  # which is nrow(data) -- everyone, including rows later dropped for
  # missing exposure/outcome/covariates. That claim is flatly false
  # whenever anything is missing (the ENGLISH Methods had the identical bug
  # -- see methods_en() below). n_lead2 makes no completeness claim at all;
  # the correct "complete-case set" claim is attached to n_cc via n_cc_lead
  # a few tokens later, which was already accurate.
  n_lead2      = "\u540d\u53c2\u4e0e\u8005\u7684\u6570\u636e\u96c6\uff0c\u5bf9\u66b4\u9732\u53d8\u91cf",
  vs_outcome   = "\u4e0e\u7ed3\u5c40\u53d8\u91cf",
  models_lead  = "\u7684\u5173\u7cfb\u8fdb\u884c\u4e86\u6a21\u578b1-3\u4e09\u5c42\u9012\u8fdb\u8c03\u6574\uff08\u6a21\u578b1\u672a\u8c03\u6574\uff1b\u6a21\u578b2\u8c03\u6574\u4e86",
  m3_lead      = "\uff1b\u6a21\u578b3\u8c03\u6574\u4e86",
  n_cc_lead    = "\uff09\u3002\u4e09\u4e2a\u6a21\u578b\u4f7f\u7528\u5b8c\u5168\u4e00\u81f4\u7684\u5b8c\u6574\u75c5\u4f8b\u5206\u6790\u96c6\uff08N=",
  close_paren  = "\uff09\u3002",
  survey_note  = "\u590d\u6742\u62bd\u6837\u8bbe\u8ba1\u6743\u91cd\u5df2\u88ab\u7eb3\u5165\u6240\u6709\u4f30\u8ba1\u3002",
  quant_lead   = "\u66b4\u9732\u53d8\u91cf\u6309",
  quant_mid    = "\u5206\u4e3a",
  quant_tail   = "\u7ec4\uff0c\u7ec4\u4e2d\u4f4d\u6570\u4f5c\u4e3a\u8fde\u7eed\u53d8\u91cf\u7528\u4e8e\u8d8b\u52bf\u68c0\u9a8c\u3002",
  res_lead     = "\u5728\u5b8c\u5168\u8c03\u6574\u6a21\u578b\uff08\u6a21\u578b3\uff09\u4e2d\uff0c",
  per_unit     = "\u6bcf\u589e\u52a01\u4e2a\u5355\u4f4d\uff0c",
  poss1        = "\u7684",
  eq1          = "\u4e3a",
  # ci_open is combined with a run-time-computed percentage (e.g. "95%",
  # "90%") rather than a hard-coded "95%CI" -- see BUG HISTORY on
  # .ci_pct_txt() above (M2: --alpha changes the interval but every label
  # used to still say "95% CI", including this one).
  ci_open      = "\uff08",
  comma_close  = "\uff09\uff0c",
  # Quantile-noun pieces for the top-group sentence, keyed by k (see
  # .quantile_noun() above for the English equivalent and its BUG HISTORY:
  # M1, "Q4"/"quartile" hard-coded regardless of --quantiles).
  tertile_cn   = "\u4e09\u5206\u4f4d",
  quartile_cn  = "\u56db\u5206\u4f4d",
  quintile_cn  = "\u4e94\u5206\u4f4d",
  q_highest    = "\u6700\u9ad8\u7ec4\uff08",
  q_vs_lowest_a = "\uff09\u76f8\u5bf9\u6700\u4f4e\u7ec4\uff08",
  q_vs_lowest_b = "\uff0c\u53c2\u7167\u7ec4\uff09\u7684",
  eq2          = "\u4e3a",
  trend_lead   = "\uff09\uff0c\u8d8b\u52bf\u68c0\u9a8c",
  period       = "\u3002",
  sig          = "\u5dee\u5f02\u6709\u7edf\u8ba1\u5b66\u610f\u4e49",
  nonsig       = "\u5dee\u5f02\u65e0\u7edf\u8ba1\u5b66\u610f\u4e49",
  scope_note   = "\u672c\u6a21\u5757\u4ea7\u51fa\u7684\u4e2d\u6587\u6587\u5b57\u4e3a\u7cbe\u7b80\u6458\u8981\uff0c\u975e\u5b8c\u6574\u65b9\u6cd5\u5b66/\u7ed3\u679c\u6bb5\u843d\uff1b\u5b8c\u6574\u82f1\u6587\u7a3f\u89c1\u4e0a\u6587\u3002"
)

#' Chinese noun for a K-group quantile split -- Chinese counterpart of
#' .quantile_noun() above, same k-keyed logic (falls back to "K\u5206\u4f4d"
#' for an unsupported k rather than silently mislabelling it).
.quantile_noun_cn <- function(k) {
  z <- .ZH
  switch(as.character(k), "3" = z$tertile_cn, "4" = z$quartile_cn, "5" = z$quintile_cn,
        sprintf("%d\u5206\u4f4d", k))
}

methods_cn <- function(res) {
  z <- .ZH
  exposure_lbl <- .lbl(res, res$exposure); outcome_lbl <- .lbl(res, res$outcome_var)
  m2v <- .lbl(res, res$models$model2); m3v <- .lbl(res, res$models$model3)
  m2 <- if (length(m2v)) paste(m2v, collapse = "/") else "0"
  m3 <- if (length(m3v)) paste(m3v, collapse = "/") else "0"
  qmethod <- if (identical(res$design_mode, "survey")) "svyquantile" else "quantile"
  # BUG HISTORY (audit-findings.md m4/minor): the literal string
  # "svyquantile/quantile" used to be pasted in unconditionally regardless
  # of which one this run actually used.
  paste0(z$design_lead1, res$design, z$design_lead2, res$n_total, z$n_lead2, exposure_lbl, z$vs_outcome,
        outcome_lbl, z$models_lead, m2, z$m3_lead, m3, z$n_cc_lead, res$mp$n_cc, z$close_paren,
        if (identical(res$design_mode, "survey")) z$survey_note else "",
        z$quant_lead, qmethod, z$quant_mid, res$qinfo$k, z$quant_tail, " ", z$scope_note)
}

results_cn <- function(res) {
  z <- .ZH
  exposure_lbl <- .lbl(res, res$exposure); outcome_lbl <- .lbl(res, res$outcome_var)
  et <- res$mp$effect_table
  top_label <- utils::tail(res$qinfo$group_var_labels, 1)
  m3c <- et[et$term == res$exposure & is.na(et$level) & et$analysis_id == "model3", ]
  qtop <- et[!is.na(et$level) & et$level == top_label & et$analysis_id == "model3", ]
  trend3 <- res$mp$trend[res$mp$trend$analysis_id == "model3", ]
  trend_word <- if (!is.na(trend3$trend_p[1]) && trend3$trend_p[1] < res$alpha) z$sig else z$nonsig
  ci_txt <- sprintf("%s%s CI", z$ci_open, .ci_pct_txt(res$alpha))
  paste0(z$res_lead, exposure_lbl, z$per_unit, outcome_lbl, z$poss1, res$effect$abbr, z$eq1,
        sprintf("%.2f", m3c$estimate[1]), ci_txt, " ", fmt_ci(m3c$ci_low[1], m3c$ci_high[1]), z$comma_close,
        fmt_p(m3c$p_value[1]),
        if (nrow(qtop)) paste0(z$period, .quantile_noun_cn(res$qinfo$k), z$q_highest, top_label,
                               z$q_vs_lowest_a, "Q1", z$q_vs_lowest_b,
                               res$effect$abbr, z$eq2, sprintf("%.2f", qtop$estimate[1]), ci_txt,
                               " ", fmt_ci(qtop$ci_low[1], qtop$ci_high[1]), z$trend_lead, trend_word) else "",
        z$period)
}

.join_clauses <- function(...) {
  parts <- c(...)
  parts <- parts[nzchar(parts)]
  paste(parts, collapse = " ")
}

#' Reader-facing label for a raw data-frame column name, via the
#' --labels/--labels-file map run_assoc.R attaches at res$var_labels; falls
#' back to the raw name when unmapped (including when --labels was never
#' given at all -- apply_var_labels(), defined in assoc_core.R, is a no-op
#' on a NULL/empty map). Every place below that used to interpolate
#' res$exposure/res$outcome_var/a covariate vector directly into prose now
#' goes through this first -- acceptance-report blocker: raw column names
#' (agegrp, pir, htn, egfr, ...) were appearing verbatim in Methods,
#' Results, the figure title, the figure footnote, and every table column,
#' with no way for a user to fix it.
.lbl <- function(res, x) apply_var_labels(x, res$var_labels)

#' Noun for a K-group quantile split, derived from the ACTUAL k (P0 sec 2.3
#' documents 3/4/5 as all supported). BUG HISTORY (audit-findings.md M1):
#' this used to be hard-coded "quartile" everywhere regardless of
#' --quantiles, so a --quantiles 5 run called its 4th-of-5 group "the
#' highest quartile (Q4)" (Q5, the actual highest group, was never
#' mentioned) and a --quantiles 3 run lost the entire quartile paragraph
#' (no Q4 row exists) while the caveat sentence that depends on it survived
#' unconditionally.
.quantile_noun <- function(k) {
  switch(as.character(k), "3" = "tertile", "4" = "quartile", "5" = "quintile",
        sprintf("%d-group quantile", k))
}

#' "95%" (or "90%", "97.5%", ...) derived from the actual --alpha in effect,
#' never a hard-coded "95%". BUG HISTORY (audit-findings.md M2): every CI
#' label in every artefact (Results, the figure legend, the figure's own
#' column header, the Chinese summary, and the effect-table's ci_level
#' column before the add_effect_rows() fix in assoc_core.R) said "95% CI"
#' unconditionally even when --alpha 0.10 was in effect and the interval
#' being labelled really was a 90% interval -- a self-contradictory Methods
#' paragraph that also correctly stated "P < 0.1 was considered
#' statistically significant" two sentences away.
.ci_pct_txt <- function(alpha) sprintf("%s%%", format(100 * (1 - alpha), trim = TRUE))

#' The one place the "estimates are survey-weighted" sentence is composed,
#' so the figure legend (legend_en(), below) and the baked-in PNG footnote
#' (run_assoc.R's build_forest_footnote() call) can share it and never
#' drift apart. BUG HISTORY (audit-findings.md M10): _shared/scripts/
#' forest.R's build_forest_footnote(svy_design = TRUE) hard-codes "...
#' probability sampling design of NHANES." -- a fabricated data-provenance
#' claim for any non-NHANES complex-survey dataset (KNHANES, CHARLS,
#' JSTAR, a Japanese health-checkup cohort, ...), and it disagreed with
#' this module's own figure legend for the exact same run, which correctly
#' omitted "of NHANES". forest.R is in _shared/ and out of scope for this
#' module to edit (see tests/audit-resolution.md), so run_assoc.R instead
#' calls build_forest_footnote(svy_design = FALSE, extra = survey_design_note(...))
#' and gets the accurate, NHANES-free sentence from here -- the same
#' function legend_en() uses, so the two texts can never say different
#' things again.
survey_design_note <- function(design_mode) {
  if (identical(design_mode, "survey"))
    "Estimates are weighted to account for the complex, multistage probability sampling design." else ""
}

#' P0-assoc-workflow.md sec 2.2's exact weighted-quantile sentence, only
#' emitted when a survey design was declared (unweighted quantiles use
#' stats::quantile() and get the corresponding plain sentence instead).
#' `noun` is this run's actual quantile noun (.quantile_noun(qinfo$k)), not
#' a hard-coded "quartile" -- see that function's BUG HISTORY note.
.trend_score_clause <- function(method, noun = "quartile") {
  switch(method,
    median = sprintf("the median value of each %s was entered as a continuous variable to test for a linear trend across categories (P for trend)", noun),
    mean   = sprintf("the mean value of each %s was entered as a continuous variable to test for a linear trend across categories (P for trend)", noun),
    rank   = sprintf("the ordinal %s rank was entered as a continuous variable to test for a linear trend across categories (P for trend)", noun),
    sprintf("the group score was entered as a continuous variable to test for a linear trend across categories (P for trend)"))
}

# ================================================================ Methods ==

methods_en <- function(res) {
  eff <- res$effect
  exposure_lbl <- .lbl(res, res$exposure); outcome_lbl <- .lbl(res, res$outcome_var)
  noun <- .quantile_noun(res$qinfo$k)
  skip_q <- isTRUE(res$qinfo$skipped)
  is_bin <- identical(res$exposure_type, "binary")   # WP-M3 --exposure-type binary; NULL on every legacy run
  # BUG HISTORY (acceptance/reports/assoc-workflow-acceptance.md, not
  # audit-findings.md M6 -- that M6 is a different finding, about
  # provenance/*_spec_used.yaml): "survey" and "forestploter" used to
  # be listed unconditionally -- a run with no --weights (plain complete-case
  # path) and no --subgroups (nothing drawn with forestploter) still claimed
  # both packages were used, a false statement about software provenance
  # that would go straight into a submitted manuscript. survival/EValue were
  # already correctly conditioned; survey/forestploter were not.
  # res$xt_packages is the list of packages the P3 rate/cluster route ACTUALLY
  # loaded on this run, computed in run_assoc.R from what was fitted, not from
  # what the flags might have implied (P3 sec 5.1 MUST rule 42: an auto route
  # that retained Poisson must not claim MASS; a GEE run must not claim lme4).
  pkgs <- unique(c(if (identical(res$design_mode, "survey")) "survey",
                   if (res$outcome_type == "cox") "survival",
                   if (length(res$subgroups)) "forestploter",
                   if ("evalue" %in% res$sensitivity_tokens) "EValue",
                   res$xt_packages))
  pkgs <- pkgs[!is.na(pkgs)]
  if (!length(pkgs)) pkgs <- "stats"

  # BUG HISTORY (audit-findings.md M11): this sentence used to read "...N
  # participants with non-missing data on <exposure> and <outcome>", where N
  # was n_total = nrow(data), i.e. EVERYONE in the input file, including
  # rows later dropped for missing exposure/outcome/covariates -- a claim
  # that is false whenever anything is missing. n_total is now described as
  # what it actually is (the input dataset's size); the accurate
  # non-missing/complete-case claim is missing_data_statement()'s job
  # (n_excluded of n_total, unchanged and already correct).
  p_study <- .join_clauses(
    sprintf("This was a %s analysis based on an input dataset of %d participants.",
            res$design, res$n_total),
    missing_data_statement(variables = .lbl(res, res$needed_vars), n_excluded = res$n_dropped, n_total = res$n_total),
    "The same complete-case analysis set was used for every adjustment tier (Model 1, 2, and 3) so that N is identical across models and any change in the estimate across tiers reflects adjustment, not sample turnover.")

  p_survey <- if (identical(res$design_mode, "survey")) {
    survey_weighting_statement(artifacts = if (skip_q) "the Model 1-3 table and the subgroup forest figure" else "the Model 1-3 table, the quantile table, and the subgroup forest figure",
                               scope = sprintf(" for %s", exposure_lbl))
  } else ""

  model_clause <- function(tier_name, covars, rationale) {
    if (!length(covars)) {
      if (identical(tier_name, "Model 1")) "Model 1 was not adjusted for any covariates."
      else sprintf("%s was not adjusted for any additional covariates.", tier_name)
    } else {
      rat <- if (!is.null(rationale) && nzchar(rationale)) sprintf(" (%s)", rationale) else ""
      sprintf("%s was adjusted for %s%s.", tier_name, oxford(.lbl(res, covars)), rat)
    }
  }
  p_models <- if (!is.null(res$xt)) xt_methods_paragraph(res) else .join_clauses(
    model_clause("Model 1", res$models$model1, NULL),
    model_clause("Model 2", res$models$model2, res$models_rationale$model2),
    model_clause("Model 3", res$models$model3, res$models_rationale$model3),
    "Model 2's covariate set is a subset of Model 3's by construction.",
    if (is_bin) sprintf("The exposure (%s) was binary (1 = exposed, 0 = unexposed); the %s was estimated as the contrast of exposed versus unexposed participants, and no quantile table was produced.",
                        exposure_lbl, eff$word)
    else if (skip_q) sprintf("The %s for %s was estimated per one unit of the raw exposure.", eff$word, exposure_lbl)
    else sprintf("The %s for %s was estimated per one unit of the raw exposure and, separately, across exposure %ss.",
           eff$word, exposure_lbl, noun))

  # A skipped split has no group models or trend test to describe. Merged
  # splits do not imply equal shares of either the sample or population.
  p_quantile <- if (is_bin) "" else if (skip_q) res$qinfo$skip_reason else {
    grp_pct <- 100 / res$qinfo$k
    qtl_wt <- if (!is.null(res$qinfo$grouping_note)) .join_clauses(
      res$qinfo$grouping_note,
      if (identical(res$design_mode, "survey")) sprintf(
        "Cut-points for %s were calculated from the survey-weighted distribution using svyquantile() (qrule = '%s').", exposure_lbl, res$qrule)
      else sprintf("Cut-points for %s were calculated from the unweighted empirical distribution (stats::quantile(), type 7).", exposure_lbl))
    else if (identical(res$design_mode, "survey")) sprintf(
      "%s cut-points for %s were calculated from the weighted distribution using svyquantile() (qrule = '%s'), so that each category represents approximately %s%% of the survey-weighted population, not %s%% of the unweighted sample.",
      tools::toTitleCase(noun), exposure_lbl, res$qrule, format(grp_pct, trim = TRUE), format(grp_pct, trim = TRUE)) else sprintf(
      "%s cut-points for %s were calculated from the unweighted empirical distribution (stats::quantile(), type 7).", tools::toTitleCase(noun), exposure_lbl)
    .join_clauses(qtl_wt, sprintf("For the test for trend, %s.", .trend_score_clause(res$trend_score_method, noun)))
  }

  # BUG HISTORY (audit-findings.md M5): the design-df t/F reference used for
  # EVERY Wald CI/P in this run (Model 1-3 coefficients, quantile contrasts,
  # P for trend, subgroup-specific forest estimates) was previously declared
  # ONLY for the interaction test, never for the coefficient-level estimates
  # that fill Table 1/the quantile table/the forest figure -- P0 sec 3.1
  # point 2 requires the skill to state which df basis is used, and this is
  # a real, non-default choice (the `survey` package's own summary()/
  # confint() default is a smaller df.residual = degf(design) + 1 -
  # n_params, not the raw design df; see references/troubleshooting.md).
  # This is a defensible, spec-mandated choice (P0 sec 3.1 point 2), but note
  # A8: degf(design) is the Stata/SUDAAN design-df convention and it is LESS
  # conservative than the package default (df.residual = degf - p + 1 is the
  # smaller df, so wider intervals and larger P); it just was not being declared.
  ddf_used <- if (identical(res$design_mode, "survey")) {
    v <- res$mp$effect_table$design_df[!is.na(res$mp$effect_table$design_df)]
    if (length(v)) v[1] else NA_real_
  } else NA_real_
  p_df <- if ((is_bin || skip_q) && identical(res$design_mode, "survey") && !is.na(ddf_used)) sprintf(
    "Confidence intervals and P values for every coefficient estimate under the complex survey design used a Wald t/F reference with the survey design degrees of freedom (degf(design) = %d), the same reference distribution used for P for interaction.",
    as.integer(round(ddf_used))) else if (identical(res$design_mode, "survey") && !is.na(ddf_used)) sprintf(
    "Confidence intervals and P values for every coefficient estimate under the complex survey design (the Model 1-3 continuous and %s-contrast terms, the P-for-trend term, and the subgroup-specific forest estimates) used a Wald t/F reference with the survey design degrees of freedom (degf(design) = %d), the same reference distribution used for P for interaction; this is the Stata/SUDAAN design degrees-of-freedom convention and is less conservative than the survey package's own default df.residual (degf(design) + 1 minus the number of model parameters) for an individual coefficient (see references/troubleshooting.md).",
    noun, as.integer(round(ddf_used))) else ""

  # method_txt is needed by both the subgroup paragraph AND the period-
  # interaction paragraph, and the two are independent CLI features
  # (--subgroups vs --period-interaction/--cycle-var) -- computing it once
  # up front (rather than nesting the period sentence inside `if
  # (length(res$subgroups))`, as an earlier draft did) means
  # --period-interaction without --subgroups still gets its sentence. A real
  # test run caught the nested version silently dropping the period-
  # interaction Methods sentence whenever no --subgroups were given.
  # An extension run's joint test is neither of the two legacy ones (a
  # quasi-Poisson F test on the scaled deviance, a GLMM nested LRT, or a GEE
  # robust joint Wald), and calling a GEE test a likelihood ratio test would be
  # a false statement about the method (P3 sec 9 landmine 12).
  method_txt <- if (!is.null(res$xt)) xt_interaction_method_phrase(res)
  else if (identical(res$design_mode, "survey"))
    "a design-based Wald test (F reference, design degrees of freedom) comparing models with and without the exposure x subgroup interaction term"
  else "a likelihood ratio test comparing models with and without the exposure x subgroup interaction term"

  fdr_applied <- is.data.frame(res$sg$interaction_tests) && "p_adjusted" %in% names(res$sg$interaction_tests) &&
    any(!is.na(res$sg$interaction_tests$p_adjusted))
  p_subgroup <- if (length(res$subgroups)) .join_clauses(
      sprintf("Pre-specified subgroup analyses were conducted for %s, in the order listed.", oxford(.lbl(res, res$subgroups))),
      "Within each subgroup analysis, the stratifying variable itself was excluded from its own adjustment set (it has zero within-stratum variance there and cannot be estimated).",
      sprintf("P for interaction was derived from %s.", method_txt),
      if (fdr_applied) "Because multiple subgroup interaction tests were run, Benjamini-Hochberg false discovery rate correction was additionally applied across them; both the raw and the FDR-adjusted P for interaction are reported." else "") else ""

  p_period <- if (!is.null(res$period) && !is.null(res$period$p)) sprintf(
    "An additional exposure x cycle interaction term ('%s') was tested, using %s, to assess temporal stability of the association (%s).",
    .lbl(res, res$cycle_var), method_txt, fmt_p(res$period$p)) else ""

  sens_desc <- if (is.data.frame(res$sensitivity) && nrow(res$sensitivity)) {
    autos <- res$sensitivity[res$sensitivity$automated, , drop = FALSE]
    ph <- res$sensitivity[!res$sensitivity$automated, , drop = FALSE]
    # BUG HISTORY (acceptance gate 2026-08-23 blocker 4): the count-family
    # candidates are appended to the sensitivity table (P3 sec 7.1 MUST rule
    # 20) with a machine `description` + `selected_reason` pair, and this
    # paragraph pasted them verbatim into Methods -- three verbless fragments
    # ("canonical Poisson mean model (dispersion basis; ...)") plus a second,
    # duplicate telling of the dispersion/AIC routing story that the Methods
    # rate template has already told properly a few paragraphs above. Those
    # rows keep their own row in Table 3, their own Table 5 and their own
    # Diagnostics sentence; Methods gets one written sentence instead.
    cf <- grepl("^count_family: ", autos$scenario)
    cf_rows <- autos[cf, , drop = FALSE]
    autos <- autos[!cf, , drop = FALSE]
    parts <- character(0)
    if (nrow(autos)) parts <- c(parts, paste(autos$description, collapse = " "))
    if (nrow(cf_rows)) parts <- c(parts, sprintf(
      "The %s %s of the same Model 3 rate model %s additionally retained as sensitivity estimates alongside the primary family; each model's convergence, dispersion, information criterion and exposure estimate, and the reason it holds its role, are reported in the count-model family diagnostics table.",
      oxford(sub("^count_family: ", "", sub(" \\(PRIMARY\\)$", "", cf_rows$scenario))),
      if (nrow(cf_rows) == 1) "fit" else "fits",
      if (nrow(cf_rows) == 1) "was" else "were"))
    if (nrow(ph)) parts <- c(parts, sprintf(
      "The following sensitivity analyses were planned but require manual completion outside this engine (see qc/*_qc.md and references/troubleshooting.md): %s.",
      paste(ph$scenario, collapse = ", ")))
    paste(parts, collapse = " ")
  } else ""

  p_soft <- software_statement(pkgs, alpha = res$alpha)

  p_xt_lim <- xt_limitations_en(res)
  # WP-N10: both are "" (and filtered out below) unless --entry-time / a margin was given.
  p_entry <- entry_methods_en(res)
  p_ni <- ni_methods_en(res)
  parts <- c(p_study, p_survey, p_models, p_entry, p_quantile, p_df, p_subgroup, p_period, sens_desc,
             p_ni, p_xt_lim, p_soft)
  paste(parts[nzchar(parts)], collapse = "\n\n")
}

# ================================================================ Results ==

results_en <- function(res) {
  eff <- res$effect
  et <- res$mp$effect_table
  exposure_lbl <- .lbl(res, res$exposure); outcome_lbl <- .lbl(res, res$outcome_var)
  ci_pct <- .ci_pct_txt(res$alpha)
  noun <- .quantile_noun(res$qinfo$k)
  # BUG HISTORY (audit-findings.md M1): top_label used to be the literal
  # "Q4" -- correct only when --quantiles is the default 4. For
  # --quantiles 5, Q4 is the SECOND-highest group, not the highest (Q5 is,
  # and was never mentioned); for --quantiles 3, no "Q4" row exists at all
  # so this whole paragraph used to silently vanish while the caveat below
  # it (which does not itself gate on nrow(m3_top)) survived, leaving a
  # "statistically significant trend" claim with no statistic anywhere in
  # Results.
  top_label <- utils::tail(res$qinfo$group_var_labels, 1)
  m3_cont <- et[et$term == res$exposure & is.na(et$level) & et$analysis_id == "model3", ]
  m3_top <- et[!is.na(et$level) & et$level == top_label & et$analysis_id == "model3", ]
  trend3 <- res$mp$trend[res$mp$trend$analysis_id == "model3", ]

  n_ev_txt <- if (!is.na(m3_cont$n_events[1])) sprintf(" (%d events)", m3_cont$n_events[1]) else ""
  p_sample <- sprintf("The Model 3 complete-case analysis set comprised %d participants%s.",
                      m3_cont$n_unweighted[1], n_ev_txt)

  # Direction is computed separately for each estimate -- the continuous
  # per-unit term and the top-vs-Q1 contrast can legitimately point opposite
  # ways (e.g. a positive linear trend with a noisy top group), and
  # reusing one estimate's direction word for the other would silently
  # mislabel it (the null value is 1 on the ratio scale, 0 on the
  # difference scale -- eff$ratio picks which).
  null_v <- if (eff$ratio) 1 else 0
  # P3 sec 8.2/8.6/8.7 replace this one sentence, because the extension routes
  # must name the count family (rate) or the estimand (cluster) that produced
  # the interval -- the generic wording cannot carry either.
  p_main <- if (!is.null(res$xt) && identical(res$xt$mode, "rate")) rate_adjusted_sentence(res)
    else if (!is.null(res$xt)) cluster_results_en(res)
    else if (identical(res$exposure_type, "binary")) sprintf(
    "In the fully adjusted model, the %s for %s (exposed versus unexposed) was %.2f (%s CI %s, %s).",
    eff$word, exposure_lbl, m3_cont$estimate[1], ci_pct, fmt_ci(m3_cont$ci_low[1], m3_cont$ci_high[1]),
    fmt_p(m3_cont$p_value[1]))
    else sprintf(
    "In the fully adjusted model, the %s for %s (per one-unit increment) was %.2f (%s CI %s, %s).",
    eff$word, exposure_lbl, m3_cont$estimate[1], ci_pct, fmt_ci(m3_cont$ci_low[1], m3_cont$ci_high[1]),
    fmt_p(m3_cont$p_value[1]))
  p_crude <- if (!is.null(res$xt) && identical(res$xt$mode, "rate")) rate_overall_sentence(res) else ""
  p_rate_diag <- if (!is.null(res$xt) && identical(res$xt$mode, "rate")) rate_diagnostics_sentence(res) else ""

  p_quart <- if (!is.null(res$xt) && identical(res$xt$mode, "rate") && nrow(m3_top)) .join_clauses(
    rate_contrast_sentence(res),
    sprintf("The test for trend across exposure groups (group-%s scoring) was %s.",
            res$trend_score_method, fmt_p(trend3$trend_p[1])))
    else if (nrow(m3_top)) sprintf(
    "Compared with the lowest %s (Q1, reference), participants in the highest %s (%s) had a %s of %.2f (%s CI %s, %s), indicating a %s risk/outcome relative to the reference group. The test for trend across %ss (group-%s scoring) was %s.",
    noun, noun, top_label, eff$word, m3_top$estimate[1], ci_pct, fmt_ci(m3_top$ci_low[1], m3_top$ci_high[1]), fmt_p(m3_top$p_value[1]),
    fmt_direction_word(m3_top$estimate[1], null_value = null_v),
    noun, res$trend_score_method, fmt_p(trend3$trend_p[1])) else ""

  trend_caveat <- if (!is.na(trend3$trend_p[1]) && trend3$trend_p[1] < res$alpha) sprintf(
    "This indicates a statistically significant linear trend across %ss under group-median scoring; it does not by itself establish that the association is monotonic or a linear dose-response shape (a symmetric U- or inverted-U-shaped association can produce a null P for trend, and a plateauing association can produce a spuriously significant one -- see references/reporting-templates.md).", noun) else if (!is.na(trend3$trend_p[1])) sprintf(
    "The absence of a significant linear trend does not establish that %s is unrelated to %s; a non-monotonic association would not be captured by this test.", exposure_lbl, outcome_lbl) else ""

  p_sub <- if (length(res$subgroups) && is.data.frame(res$sg$interaction_tests) && nrow(res$sg$interaction_tests)) {
    ov <- res$sg$effect_table[res$sg$effect_table$term == "Overall", ]
    ov_txt <- if (nrow(ov)) sprintf("The overall association (%s %.2f, %s CI %s) was consistent with the primary Model 3 estimate.",
                                    eff$abbr, ov$estimate[1], ci_pct, fmt_ci(ov$ci_low[1], ov$ci_high[1])) else ""
    it <- res$sg$interaction_tests
    it$subgroup_lbl <- .lbl(res, it$subgroup)
    # BUG HISTORY (audit-findings.md B2/P0 sec 10 MUST rule 7 errata): when
    # FDR correction was requested and actually applied (p_adjusted
    # populated by run_assoc.R before this draft is generated), BOTH the
    # raw and the FDR-adjusted P for interaction must be reported, not just
    # one -- sig/nonsig below are still classified on the RAW P (FDR does
    # not change which comparisons were pre-specified), but the adjusted P
    # is appended in parentheses whenever it is available.
    has_adj <- "p_adjusted" %in% names(it) && any(!is.na(it$p_adjusted))
    p_txt <- function(i) if (has_adj && !is.na(it$p_adjusted[i]))
      sprintf("%s; FDR-adjusted P = %s", fmt_p(it$p_interaction[i], style = "bare"), fmt_p(it$p_adjusted[i], style = "bare"))
      else fmt_p(it$p_interaction[i], style = "bare")
    sig <- which(!is.na(it$p_interaction) & it$p_interaction < res$alpha)
    nonsig <- which(is.na(it$p_interaction) | it$p_interaction >= res$alpha)
    sig_txt <- if (length(sig)) paste0("Effect modification was suggested for ",
      paste(sprintf("%s (P for interaction %s)", it$subgroup_lbl[sig], vapply(sig, p_txt, character(1))), collapse = "; "),
      ".") else ""
    nonsig_txt <- if (length(nonsig)) sprintf(
      "No significant effect modification was observed for %s (all raw P for interaction %s %s)%s.",
      oxford(it$subgroup_lbl[nonsig]), ">=", format(res$alpha, scientific = FALSE, trim = TRUE),
      if (has_adj) "; FDR-adjusted P values are reported alongside the raw values in tables/*_interaction_tests.csv" else "") else ""
    .join_clauses(ov_txt, sig_txt, nonsig_txt)
  } else ""

  sens_txt <- if (is.data.frame(res$sensitivity) && nrow(res$sensitivity)) {
    autos <- res$sensitivity[res$sensitivity$automated & !is.na(res$sensitivity$estimate), , drop = FALSE]
    if (nrow(autos)) {
      bits <- vapply(seq_len(nrow(autos)), function(i) {
        cons <- autos$direction_consistent[i]
        word <- if (isTRUE(cons)) "directionally consistent with" else if (isFALSE(cons)) "in the OPPOSITE direction from" else "not comparable to"
        sprintf("%s (%s %.2f, %s CI %s) was %s the primary estimate", autos$scenario[i], eff$abbr,
               autos$estimate[i], ci_pct, fmt_ci(autos$ci_low[i], autos$ci_high[i]), word)
      }, character(1))
      sprintf("In sensitivity analyses, %s.", paste(bits, collapse = "; "))
    } else ""
  } else ""

  ev_row <- if (is.data.frame(res$sensitivity)) res$sensitivity[res$sensitivity$scenario == "evalue", ] else NULL
  ev_txt <- if (!is.null(ev_row) && nrow(ev_row)) ev_row$description[1] else ""

  fdr_row <- if (is.data.frame(res$sensitivity)) res$sensitivity[res$sensitivity$scenario == "fdr", ] else NULL
  fdr_txt <- if (!is.null(fdr_row) && nrow(fdr_row)) fdr_row$description[1] else ""

  all_parts <- c(p_sample, p_crude, p_main, p_quart, trend_caveat, p_sub, fdr_txt, sens_txt, ev_txt,
                 p_rate_diag, ni_results_en(res))
  paste(all_parts[nzchar(all_parts)], collapse = "\n\n")
}

# ========================================================== figure legend ==

legend_en <- function(res) {
  # P3 sec 8.4 / 8.9: an extension run's figure legend must name the count
  # family and its offset, or the estimand and its interaction-test kind --
  # the generic legend below can say neither.
  if (!is.null(res$xt)) {
    return(if (identical(res$xt$mode, "rate")) rate_legend_en(res) else cluster_legend_en(res))
  }
  eff <- res$effect
  adj <- oxford(.lbl(res, res$models$model3))
  # BUG HISTORY (audit-findings.md M10): this sentence is the one legend_en()
  # already got right (it never said "of NHANES"); it is now built from the
  # SAME survey_design_note() helper run_assoc.R's forest-figure footnote
  # uses, so the two texts are structurally incapable of disagreeing again
  # (previously the figure's own baked-in PNG footnote, built by
  # _shared/scripts/forest.R's build_forest_footnote(svy_design=TRUE), said
  # "... of NHANES" while this legend said just "...sampling design.",
  # for the identical run).
  svy_note <- survey_design_note(res$design_mode)
  svy <- if (nzchar(svy_note)) paste0(" ", svy_note) else ""
  method_txt <- if (identical(res$design_mode, "survey"))
    "P for interaction was derived from a design-based Wald test (F reference, design degrees of freedom)."
  else "P for interaction was derived from a likelihood ratio test."
  sprintf(paste0(
    "Figure. Association between %s and %s across pre-specified subgroups. Squares (levels) and the ",
    "diamond (Overall) represent %s%s with %s CI; area is proportional to precision. Adjusted for %s, ",
    "except the stratifying variable, which was not adjusted for in its own analysis.%s %s N is the ",
    "unweighted analytic sample size.%s"),
    .lbl(res, res$exposure), .lbl(res, res$outcome_var), eff$abbr, if (eff$ratio) " (log scale)" else "",
    .ci_pct_txt(res$alpha), adj, svy, method_txt,
    if (!is.na(res$mp$effect_table$n_events[1])) " Events are the unweighted event count." else "")
}

# ============ P3 extension: rate and clustered-binary reporting templates ====
#
# research/phase3/P3-assoc-extensions.md sec 8, transcribed as written. Every
# placeholder is a DECLARED FIELD read off the fitted objects run_assoc.R
# assembles into `res$xt` / `res$rate` / `res$cluster`; a missing required
# field blocks the sentence rather than being guessed. Nothing here re-derives
# an estimate (P3 sec 5.1 MUST rule 7).

#' "no covariates" / "age, sex, and smoking status" for one adjustment tier.
.xt_tier_text <- function(res, covars, empty = "no covariates") {
  if (!length(covars)) empty else oxford(.lbl(res, covars))
}

#' Model 1 / Model 2-additional / Model 3-additional covariate phrases shared
#' by the rate, GLMM and GEE Methods templates.
.xt_model_texts <- function(res) {
  m1 <- res$models$model1; m2 <- res$models$model2; m3 <- res$models$model3
  list(m1 = .xt_tier_text(res, m1),
       m2 = .xt_tier_text(res, setdiff(m2, m1), "no further covariates"),
       m3 = .xt_tier_text(res, setdiff(m3, m2), "no further covariates"))
}

# ------------------------------------------------------------------- rate ---

#' P3 sec 8.1's {FAMILY_SELECTION_SENTENCE}: one of five fixed sentences,
#' chosen by the route the engine actually took. Never a free-text summary.
rate_family_selection_sentence <- function(res) {
  rt <- res$rate
  if (isTRUE(rt$survey_mode)) {
    return("The complex survey design was fitted with design-based quasi-Poisson regression; negative-binomial likelihood comparisons were not used.")
  }
  if (!identical(res$xt$requested_family, "auto")) {
    return(sprintf("The %s family was prespecified; Poisson dispersion diagnostics were retained as a model check.",
                   count_family_short(res$xt$requested_family)))
  }
  switch(rt$selected,
    "poisson" = "Because dispersion did not exceed the prespecified engineering threshold of 1.50, Poisson was retained.",
    "negative-binomial" = "Because dispersion exceeded 1.50, candidate quasi-Poisson and negative-binomial fits were examined; negative binomial was selected because it converged with finite theta and reduced AIC by at least 2 relative to Poisson.",
    "quasipoisson" = "Because dispersion exceeded 1.50 and the negative-binomial route did not satisfy the convergence/AIC criteria, quasi-Poisson was selected.",
    sprintf("The %s family was used.", count_family_short(rt$selected)))
}

rate_methods_en <- function(res) {
  xt <- res$xt; rt <- res$rate; mt <- .xt_model_texts(res)
  sprintf(paste0(
    "We analyzed %s event counts using %s with a log link and log(%s) as an offset; %s contained raw ",
    "positive %s and was log-transformed once by the analysis engine. Models used the same %d complete ",
    "observations for progressive adjustment. Model 1 included %s; Model 2 additionally included %s; ",
    "and Model 3 additionally included %s. Exponentiated coefficients are reported as incidence rate ",
    "ratios (IRRs) with %s confidence intervals. Pearson dispersion from the Model 3 Poisson mean model ",
    "was %.4f. %s Crude incidence densities were calculated as total events divided by total %s, ",
    "multiplied by %s, with exact Poisson confidence intervals."),
    .lbl(res, res$outcome_var), count_family_long(rt$selected, rt$survey_mode),
    .lbl(res, xt$offset_var), .lbl(res, xt$offset_var), xt$offset_unit_label,
    res$mp$n_cc, mt$m1, mt$m2, mt$m3, .ci_pct_txt(res$alpha), rt$phi,
    rate_family_selection_sentence(res), xt$offset_unit_label,
    format(xt$rate_unit, scientific = FALSE, trim = TRUE))
}

#' P3 sec 8.2's overall crude-rate sentence. Denominator context (the numeric
#' rate unit AND the English unit label) appears here as it does in every other
#' place a crude rate is printed (MUST rule 18).
rate_overall_sentence <- function(res) {
  xt <- res$xt
  ov <- res$rate$crude[res$rate$crude$stratum_type == "overall", ][1, ]
  # Person-time is a measured quantity, not a count: it is printed at one
  # decimal with a thousands separator, never at whatever precision the raw
  # column happened to carry.
  sprintf(paste0("During %s %s, %s events occurred, corresponding to an incidence density of %.2f per ",
                 "%s %s (exact %s CI %.2f to %.2f)."),
          formatC(ov$exposure_time, format = "f", digits = 1, big.mark = ","), xt$offset_unit_label,
          formatC(ov$events, format = "d", big.mark = ","),
          ov$incidence_density, format(xt$rate_unit, scientific = FALSE, trim = TRUE),
          xt$offset_unit_label, .ci_pct_txt(res$alpha), ov$ci_low, ov$ci_high)
}

#' P3 sec 8.2's adjusted continuous-exposure sentence (replaces the generic
#' Model 3 sentence in a rate run, because it must name the count family that
#' produced the interval).
rate_adjusted_sentence <- function(res) {
  et <- res$mp$effect_table
  r <- et[et$term == res$exposure & is.na(et$level) & et$analysis_id == "model3", ]
  if (!nrow(r)) return("")
  sprintf(paste0("In Model 3, each one-unit higher %s was associated with an incidence rate ratio of ",
                 "%.2f (%s CI %s; %s) using %s regression."),
          .lbl(res, res$exposure), r$estimate[1], .ci_pct_txt(res$alpha),
          fmt_ci(r$ci_low[1], r$ci_high[1]), fmt_p(r$p_value[1]),
          count_family_short(res$rate$selected, res$rate$survey_mode))
}

#' P3 sec 8.2's categorical contrast sentence, for the top exposure group.
rate_contrast_sentence <- function(res) {
  et <- res$mp$effect_table
  top <- utils::tail(res$qinfo$group_var_labels, 1)
  r <- et[!is.na(et$level) & et$level == top & et$analysis_id == "model3", ]
  if (!nrow(r)) return("")
  sprintf(paste0("Compared with the lowest exposure group (Q1, reference), the incidence rate was %.2f ",
                 "times as high in %s (IRR %.2f, %s CI %s; %s)."),
          r$estimate[1], top, r$estimate[1], .ci_pct_txt(res$alpha),
          fmt_ci(r$ci_low[1], r$ci_high[1]), fmt_p(r$p_value[1]))
}

#' P3 sec 8.2's diagnostics sentence.
rate_diagnostics_sentence <- function(res) {
  rt <- res$rate
  interp <- if (!is.finite(rt$phi)) "Dispersion could not be estimated."
    else if (rt$phi > 1.50) "This exceeds the prespecified engineering threshold of 1.50, so the Poisson variance assumption understates uncertainty; the threshold is an auditability device, not a statistical law."
    else if (rt$phi < 0.75) "This is below 0.75, indicating underdispersion; an underdispersed count family is outside the scope of this analysis."
    else "This does not exceed the prespecified engineering threshold of 1.50, so the Poisson variance assumption was retained; the threshold is an auditability device, not a statistical law."
  sprintf(paste0("Pearson dispersion was %.4f. %s The Poisson, quasi-Poisson, and negative-binomial ",
                 "sensitivity estimates are shown in the count-model diagnostics table; these models make ",
                 "different mean-variance assumptions. Repeated events within the same unit are not ",
                 "modelled: an offset corrects exposure time, not within-unit recurrent-event correlation, ",
                 "and zero-inflated or hurdle mechanisms were not fitted."),
          rt$phi, interp)
}

#' P3 sec 8.3's crude-rate table note.
rate_table_note <- function(res) {
  xt <- res$xt
  sprintf(paste0("Note: Incidence density equals total events divided by total %s, multiplied by %s. ",
                 "Confidence intervals are exact Poisson intervals for crude rates. Adjusted IRRs are ",
                 "reported separately and are not exact intervals."),
          xt$offset_unit_label, format(xt$rate_unit, scientific = FALSE, trim = TRUE))
}

#' P3 sec 8.4's forest legend.
rate_legend_en <- function(res) {
  im <- res$sg$interaction_tests$method[1]
  im_txt <- switch(as.character(im),
    "wald_f_design_df_quasipoisson_offset" = "a design-based Wald test with the survey design degrees of freedom",
    "f_test_quasipoisson_offset" = "a nested-model F test on the scaled deviance (quasi-Poisson has no likelihood)",
    "a nested-model likelihood ratio test")
  sprintf(paste0("Figure. Points show adjusted incidence rate ratios and horizontal lines show %s ",
                 "confidence intervals from %s models containing log(%s) as an offset. The vertical line ",
                 "at IRR=1 indicates no rate association. Subgroup interaction P values use %s; estimates ",
                 "share the primary family and analysis-row contract."),
          .ci_pct_txt(res$alpha), count_family_short(res$rate$selected, res$rate$survey_mode),
          .lbl(res, res$xt$offset_var), im_txt)
}

# ---------------------------------------------------------------- cluster ---

#' The reader-facing P-for-interaction sentence baked into an extension run's
#' forest footnote. _shared/scripts/forest.R's build_forest_footnote() only
#' knows the two legacy method names, so an extension run passes
#' p_interaction_method = "custom" and supplies this text -- rather than
#' letting a GEE figure inherit the words "likelihood ratio test"
#' (P3 sec 9 landmine 12).
xt_interaction_method_phrase <- function(res) {
  if (is.null(res$xt)) return(NULL)
  if (identical(res$xt$mode, "rate")) {
    if (identical(res$design_mode, "survey")) {
      return(paste("a design-based Wald test (F reference, design degrees of freedom) on the",
                   "exposure-by-subgroup term, from quasi-Poisson models that all carry the same",
                   "log offset"))
    }
    if (identical(res$rate$selected, "quasipoisson")) {
      return(paste("a nested-model F test on the scaled deviance (quasi-Poisson has no likelihood),",
                   "from models that all carry the same log offset"))
    }
    return(sprintf("a nested-model likelihood ratio test between %s models that all carry the same log offset",
                   count_family_short(res$rate$selected)))
  }
  if (identical(res$xt$cluster_method, "glmm")) {
    return(paste("a likelihood ratio test between nested random-intercept models with identical",
                 "random structure and analysis rows"))
  }
  paste("a robust joint Wald test on the exchangeable GEE sandwich covariance, which is not a",
        "likelihood ratio test")
}

xt_interaction_method_text <- function(res) {
  ph <- xt_interaction_method_phrase(res)
  if (is.null(ph)) return(NULL)
  sprintf("P for interaction was derived from %s.", ph)
}

#' Reader-facing names for the cluster diagnostic keys and heterogeneity
#' metrics. The .csv keeps the machine key (a downstream script parses it);
#' the .md, the figures and the prose never show one -- that was the #1
#' finding of the 2026-08-22 literature audit.
.CLUSTER_LABELS <- c(
  n_clusters = "Number of clusters",
  n_rows_analysed = "Rows analysed",
  cluster_size_min = "Cluster size, minimum",
  cluster_size_q1 = "Cluster size, 25th percentile",
  cluster_size_median = "Cluster size, median",
  cluster_size_q3 = "Cluster size, 75th percentile",
  cluster_size_max = "Cluster size, maximum",
  n_singleton_clusters = "Singleton clusters",
  n_events = "Events",
  n_non_events = "Non-events",
  n_clusters_without_events = "Clusters with no events",
  n_clusters_all_events = "Clusters where every observation is an event",
  n_clusters_both_classes = "Clusters containing both outcome classes",
  n_clusters_with_exposure_variation = "Clusters in which the exposure varies",
  n_fixed_effect_parameters = "Fixed-effect parameters",
  separation_screen = "Separation / sparsity screen",
  optimizer = "Optimizer",
  optimizer_code = "Optimizer convergence code",
  convergence_messages = "Optimizer convergence messages",
  max_scaled_gradient = "Maximum scaled gradient",
  hessian_status = "Hessian status",
  singular_fit = "Singular fit",
  random_intercept_variance = "Random-intercept variance",
  random_effect_profile = "Random-effect profile interval",
  alternative_optimizer = "Alternative-optimizer check",
  geese_error_code = "GEE solver error code",
  working_correlation_alpha = "Exchangeable working correlation (alpha)",
  robust_se_type = "Robust standard-error type",
  robust_se_available = "Robust standard errors available",
  coefficients_and_covariance_finite = "Coefficients and covariance finite",
  random_intercept_sd = "Random-intercept standard deviation",
  latent_icc = "Latent-scale ICC",
  median_odds_ratio = "Median odds ratio")

cluster_display_label <- function(x) {
  x <- as.character(x)
  hit <- x %in% names(.CLUSTER_LABELS)
  x[hit] <- unname(.CLUSTER_LABELS[x[hit]])
  x
}

#' P3 sec 8.8's method-selection sentence. GLMM and GEE are never selected or
#' ranked by statistical significance -- they are different nonlinear-model
#' estimands (P3 sec 1.2 / sec 9 landmine 10).
cluster_method_sentence <- function(res) {
  meth <- res$xt$cluster_method
  nm <- if (identical(meth, "glmm")) "random-intercept GLMM" else "exchangeable logistic GEE"
  est <- if (identical(meth, "glmm"))
    "association between two otherwise comparable observations in the same latent cluster context, with cluster heterogeneity itself of interest"
    else "average association over the population of clusters, with robust marginal inference as the primary target"
  sprintf(paste0("The %s route was selected a priori because the target was the %s; GLMM and GEE ",
                 "estimates were not selected or ranked by statistical significance because they ",
                 "represent different nonlinear-model estimands."), nm, est)
}

glmm_methods_en <- function(res) {
  mt <- .xt_model_texts(res)
  cvg <- res$cluster$conv
  warned <- (is.finite(cvg$code %||% NA_real_) && (cvg$code %||% 0) != 0) || length(cvg$messages %||% character(0)) > 0 ||
    isTRUE(cvg$singular)
  conv_sentence <- if (warned) sprintf(
      "The fit produced the following diagnostic warning(s): %s; inferential prose was withheld pending review.",
      paste(c(if (isTRUE(cvg$singular)) "singular random-intercept fit", cvg$messages), collapse = "; "))
    else "The optimizer converged without derivative or singular-fit warnings."
  paste(
    sprintf(paste0(
      "Because observations were clustered within %s, we fitted random-intercept logistic regression ",
      "using %s. The model included a normally distributed random intercept for %s and estimated ",
      "cluster-specific (conditional) odds ratios. All Model 1-3, exposure-group, trend, subgroup, and ",
      "interaction fits used the same %d observations in %d clusters. Model 1 included %s; Model 2 ",
      "additionally included %s; and Model 3 additionally included %s. Fixed-effect odds ratios use Wald ",
      "%s confidence intervals. Cluster heterogeneity was summarized by the random-intercept variance, ",
      "the latent-scale intraclass correlation coefficient, and the median odds ratio; heterogeneity ",
      "confidence intervals were obtained by transforming the profile-likelihood interval for the ",
      "random-intercept standard deviation. %s"),
      .lbl(res, res$xt$cluster_var), res$xt$glmm_engine, .lbl(res, res$xt$cluster_var),
      res$mp$n_cc, res$cluster$structure$K, mt$m1, mt$m2, mt$m3,
      .ci_pct_txt(res$alpha), conv_sentence),
    cluster_method_sentence(res), sep = " ")
}

gee_methods_en <- function(res) {
  mt <- .xt_model_texts(res)
  K <- res$cluster$structure$K
  se_desc <- switch(res$xt$gee_se,
    "san.se" = "the ordinary robust sandwich covariance estimator (geepack std.err = 'san.se')",
    "jack" = "geepack's approximate jackknife covariance (std.err = 'jack')",
    "j1s" = "geepack's one-step jackknife covariance (std.err = 'j1s')",
    "fij" = "geepack's fully iterated jackknife covariance (std.err = 'fij')",
    sprintf("geepack std.err = '%s'", res$xt$gee_se))
  small <- if (K < 40) sprintf(paste0(
      "Only %d clusters were available; ordinary robust-sandwich inference can be anticonservative in ",
      "finite samples, and no named finite-sample correction was implemented, so polished inferential ",
      "text was withheld unless explicitly forced."), K) else ""
  paste(
    sprintf(paste0(
      "Because observations were clustered within %s, we fitted logistic generalized estimating equations ",
      "using geepack with an exchangeable working correlation and %s. The coefficients estimate ",
      "population-averaged (marginal) odds ratios. All Model 1-3, exposure-group, trend, subgroup, and ",
      "interaction fits used the same %d observations in %d clusters. Model 1 included %s; Model 2 ",
      "additionally included %s; and Model 3 additionally included %s. The working correlation parameter ",
      "was reported as a diagnostic and was not interpreted as an ICC. %s"),
      .lbl(res, res$xt$cluster_var), se_desc, res$mp$n_cc, K, mt$m1, mt$m2, mt$m3, small),
    cluster_method_sentence(res), sep = " ")
}

#' P3 sec 8.6 / 8.7's Results sentences: the exposure sentence, then (GLMM
#' only) the heterogeneity sentence, whose second form is used verbatim when
#' the random-effect profile failed.
cluster_results_en <- function(res) {
  et <- res$mp$effect_table
  r <- et[et$term == res$exposure & is.na(et$level) & et$analysis_id == "model3", ]
  contrast <- sprintf("each one-unit higher %s", .lbl(res, res$exposure))
  ci_pct <- .ci_pct_txt(res$alpha)
  if (identical(res$xt$cluster_method, "glmm")) {
    het <- res$cluster$het
    s1 <- if (nrow(r)) sprintf(
      "In the random-intercept model, %s was associated with a cluster-specific odds ratio of %.2f (%s CI %s; %s).",
      contrast, r$estimate[1], ci_pct, fmt_ci(r$ci_low[1], r$ci_high[1]), fmt_p(r$p_value[1])) else ""
    s2 <- if (isTRUE(het$profile_ok)) sprintf(paste0(
        "The estimated between-%s random-intercept variance was %.4f (SD %.4f), corresponding to a ",
        "latent-scale ICC of %.4f (%s CI %.4f to %.4f) and a median odds ratio of %.2f (%s CI %.2f to ",
        "%.2f). The MOR describes residual heterogeneity between two otherwise comparable observations ",
        "drawn from lower- and higher-risk clusters; it is not an exposure effect."),
        .lbl(res, res$xt$cluster_var), het$variance, het$sd, het$icc, ci_pct, het$icc_low, het$icc_high,
        het$mor, ci_pct, het$mor_low, het$mor_high)
      else sprintf(paste0(
        "The estimated between-%s random-intercept variance was %.4f (SD %.4f), corresponding to a ",
        "latent-scale ICC of %.4f and a median odds ratio of %.2f; confidence limits for these ",
        "heterogeneity measures were not reported because the random-effect profile interval failed (%s)."),
        .lbl(res, res$xt$cluster_var), het$variance, het$sd, het$icc, het$mor,
        if (nzchar(het$profile_message %||% "")) het$profile_message else "the profile did not return a usable interval")
    return(.join_clauses(s1, s2))
  }
  gee <- res$cluster$gee
  s1 <- if (nrow(r)) sprintf(
    "In the exchangeable GEE, %s was associated with a population-averaged odds ratio of %.2f (%s CI %s; %s).",
    contrast, r$estimate[1], ci_pct, fmt_ci(r$ci_low[1], r$ci_high[1]), fmt_p(r$p_value[1])) else ""
  s2 <- sprintf(paste0("The estimated exchangeable working correlation was %.4f; ICC and median odds ratio ",
                       "are not parameters of this marginal model and were not reported."),
                gee$alpha_working)
  .join_clauses(s1, s2)
}

#' P3 sec 8.9's forest legends -- one per estimand, never interchangeable.
cluster_legend_en <- function(res) {
  ci_pct <- .ci_pct_txt(res$alpha)
  if (identical(res$xt$cluster_method, "glmm")) {
    sprintf(paste0("Figure. Points show cluster-specific adjusted odds ratios from random-intercept ",
                   "logistic models; horizontal lines show %s confidence intervals. The vertical line at ",
                   "OR=1 indicates no association. P for interaction is from nested-model likelihood-ratio ",
                   "testing with identical random-intercept structure and analysis rows."), ci_pct)
  } else {
    sprintf(paste0("Figure. Points show population-averaged adjusted odds ratios from exchangeable ",
                   "logistic GEE; horizontal lines show robust %s confidence intervals. The vertical line ",
                   "at OR=1 indicates no association. P for interaction is a robust joint Wald test; it is ",
                   "not a likelihood-ratio test."), ci_pct)
  }
}

#' P3 sec 8.9's cluster table note.
cluster_table_note <- function() {
  paste0("Note: Nonapplicable cells are shown as \"Not applicable\", not zero. GLMM odds ratios are ",
         "cluster-specific; GEE odds ratios are population-averaged. The GEE working correlation is a ",
         "working-correlation estimate, not an intraclass correlation coefficient.")
}

#' P3 sec 5.1 MUST rule 47 -- the limitation sentences that must accompany
#' every extension run's Methods.
xt_limitations_en <- function(res) {
  if (is.null(res$xt)) return("")
  if (identical(res$xt$mode, "rate")) {
    return(paste0("Limitations of this rate analysis: an offset corrects for differing exposure time, ",
                  "not for correlation between repeated events in the same unit, and no zero-inflated or ",
                  "hurdle mechanism was modelled. The dispersion threshold and AIC switch used to choose ",
                  "the count family are reproducible engineering heuristics, not consensus cutoffs."))
  }
  if (identical(res$xt$cluster_method, "glmm")) {
    return(paste0("Limitations of this clustered analysis: the random intercept is assumed normally ",
                  "distributed and independent of the covariates, the reported odds ratios are ",
                  "cluster-specific rather than population-averaged, and a pure within-cluster ",
                  "(conditional/fixed-effects) estimator would answer a different question -- it controls ",
                  "every stable cluster characteristic but cannot estimate a cluster-invariant exposure, ",
                  "and it was not fitted here."))
  }
  paste0("Limitations of this clustered analysis: the exchangeable working correlation is a working ",
         "assumption rather than an estimated variance component, robust sandwich inference is ",
         "asymptotic in the number of clusters, and no named finite-sample correction (Mancl-DeRouen, ",
         "Fay-Graubard, Kauermann-Carroll) was implemented. A pure within-cluster (conditional/",
         "fixed-effects) estimator would answer a different question -- it controls every stable cluster ",
         "characteristic but cannot estimate a cluster-invariant exposure, and it was not fitted here.")
}

#' The Methods paragraph that REPLACES the legacy model-tier paragraph in an
#' extension run (it already carries the Model 1/2/3 progression text).
xt_methods_paragraph <- function(res) {
  if (identical(res$xt$mode, "rate")) return(rate_methods_en(res))
  if (identical(res$xt$cluster_method, "glmm")) return(glmm_methods_en(res))
  gee_methods_en(res)
}

# ============ WP-N10: delayed entry and NI / equivalence reporting ==============
#
# Every sentence is composed from fitted numbers (res$entry, res$ni); nothing is
# retyped. Both functions return "" when their route is not active.

entry_methods_en <- function(res) {
  en <- res$entry
  if (is.null(en)) return("")
  e_lbl <- .lbl(res, en$var)
  t_lbl <- .lbl(res, res$time_var)
  scale_txt <- if (!is.null(en$scale_label) && nzchar(en$scale_label))
    sprintf("with %s as the time scale", en$scale_label)
  else sprintf("with the time scale defined by %s", t_lbl)
  unit_txt <- if (!is.null(en$time_unit) && nzchar(en$time_unit)) sprintf(" (time measured in %s)", en$time_unit) else ""
  sprintf("Follow-up was treated as left-truncated at %s (delayed entry): a participant contributed to a risk set only from that time onward, so every Cox model in this analysis (%s) used the counting-process form Surv(entry, exit, event), taking %s as the entry time and %s as the exit time, %s%s.",
          e_lbl,
          if (isTRUE(res$qinfo$skipped)) "Models 1 to 3, the subgroup models and the sensitivity refits"
          else "Models 1 to 3, the quantile and trend models, the subgroup models and the sensitivity refits",
          e_lbl, t_lbl, scale_txt, unit_txt)
}

.ni_num <- function(v) {
  if (!is.finite(v)) return("not estimable")
  a <- abs(v)
  sprintf("%.*f", if (a != 0 && a < 0.1) 3L else 2L, v)
}
.ni_ci <- function(lo, hi) sprintf("%s to %s", .ni_num(lo), .ni_num(hi))

ni_methods_en <- function(res) {
  ni <- res$ni
  if (is.null(ni)) return("")
  ex <- .lbl(res, res$exposure)
  eff <- res$effect
  scale <- if (isTRUE(ni$ratio)) "ratio" else "difference"
  rat <- if (!is.null(ni$rationale) && nzchar(ni$rationale)) sprintf(" Rationale supplied for the margin: %s.", sub("[.]+$", "", ni$rationale)) else ""
  ci_nm <- .ci_pct_txt(2 * ni$alpha)
  ci_primary <- .ci_pct_txt(ni$alpha)
  a_txt <- format(ni$alpha, scientific = FALSE, trim = TRUE)
  tail_txt <- sprintf("The decision interval is the two-sided %s confidence interval (a 1 - 2 x alpha interval, the convention that matches a one-sided test at level %s), not the %s interval reported in the Model 1-3 table. No additional model was fitted: the contrast is the Model 3 coefficient for %s (per one-unit increment).",
                      ci_nm, a_txt, ci_primary, ex)
  if (identical(ni$kind, "noninferiority")) {
    hiw <- identical(ni$direction, "higher-is-worse")
    sprintf("The Model 3 contrast for %s was also framed as a non-inferiority question on the %s scale (%s) with a margin of %s, where %s values are worse.%s Non-inferiority was tested with a %s of the null hypothesis that the %s is %s the margin, at a one-sided significance level of %s; non-inferiority is concluded only when the %s limit of the %s interval lies %s the margin. %s",
            ex, scale, eff$word, .ni_num(ni$margin), if (hiw) "higher" else "lower", rat, ni$test, eff$abbr,
            if (hiw) "greater than or equal to" else "less than or equal to", a_txt,
            if (hiw) "upper" else "lower", ci_nm, if (hiw) "below" else "above", tail_txt)
  } else {
    sprintf("The Model 3 contrast for %s was also framed as an equivalence question on the %s scale (%s) with equivalence bounds of %s and %s.%s Equivalence was tested by two one-sided tests (TOST) against the two bounds, each a %s at a one-sided significance level of %s, and the TOST P value is the larger of the two one-sided P values; equivalence is concluded only when the whole %s interval lies inside the bounds. %s",
            ex, scale, eff$word, .ni_num(ni$margin_lower), .ni_num(ni$margin), rat, ni$test, a_txt, ci_nm, tail_txt)
  }
}

ni_results_en <- function(res) {
  ni <- res$ni
  if (is.null(ni)) return("")
  ex <- .lbl(res, res$exposure)
  eff <- res$effect
  ci_nm <- .ci_pct_txt(2 * ni$alpha)
  est_txt <- sprintf("%s %s (%s CI %s; two-sided 1 - 2 x alpha interval)", eff$abbr, .ni_num(ni$estimate), ci_nm, .ni_ci(ni$ci_low, ni$ci_high))
  if (identical(ni$kind, "noninferiority")) {
    hiw <- identical(ni$direction, "higher-is-worse")
    head_txt <- sprintf("Non-inferiority framing: the Model 3 estimate for %s (per one-unit increment) was %s, against a non-inferiority margin of %s (%s values are worse); the one-sided non-inferiority %s.",
                        ex, est_txt, .ni_num(ni$margin), if (hiw) "higher" else "lower", fmt_p(ni$p_noninferiority))
    lim <- sprintf("the %s limit of the %s CI (%s)", ni$bound_name, ci_nm, .ni_num(ni$bound_used))
    verdict_txt <- switch(ni$verdict_code,
      demonstrated = paste0("Non-inferiority was demonstrated: ", lim, " lay ", if (hiw) "below" else "above", " the margin (", .ni_num(ni$margin), ").",
                            if (isTRUE(ni$harmful_side_excluded)) sprintf(" The interval also excluded the null value (%s) on the harmful side, so the estimate differed from no difference although the excess stayed within the margin.", .ni_num(ni$null)) else ""),
      inferior = paste0("The contrast was inferior: the ", ci_nm, " CI excluded the null value (", .ni_num(ni$null), ") on the harmful side and ", lim, " did not lie ", if (hiw) "below" else "above", " the margin (", .ni_num(ni$margin), ")."),
      inconclusive = paste0("The result was inconclusive: ", lim, " did not lie ", if (hiw) "below" else "above", " the margin (", .ni_num(ni$margin), "), and the interval did not exclude the null value on the harmful side."))
    paste(head_txt, verdict_txt)
  } else {
    head_txt <- sprintf("Equivalence framing: the Model 3 estimate for %s (per one-unit increment) was %s, against equivalence bounds of %s and %s; the TOST %s (lower-bound test %s, upper-bound test %s).",
                        ex, est_txt, .ni_num(ni$margin_lower), .ni_num(ni$margin), fmt_p(ni$p_tost),
                        fmt_p(ni$p_lower_bound, style = "eq"), fmt_p(ni$p_upper_bound, style = "eq"))
    verdict_txt <- switch(ni$verdict_code,
      demonstrated = sprintf("Equivalence was demonstrated: the %s CI lay entirely inside the bounds.", ci_nm),
      "not-equivalent" = sprintf("The contrast was not equivalent: the %s CI lay entirely beyond one of the bounds.", ci_nm),
      inconclusive = sprintf("The result was inconclusive: the %s CI extended beyond at least one bound, so equivalence was not demonstrated.", ci_nm))
    paste(head_txt, verdict_txt)
  }
}

#' Machine-readable one-row NI / equivalence table (the .csv).
ni_table_df <- function(res) {
  ni <- res$ni
  data.frame(
    framing = if (identical(ni$kind, "equivalence")) "equivalence" else "non-inferiority",
    term = res$exposure, outcome = res$outcome_var, model = "Model 3",
    effect_type = res$effect$abbr, scale = if (isTRUE(ni$ratio)) "ratio" else "difference",
    estimate = ni$estimate, ci_low = ni$ci_low, ci_high = ni$ci_high, ci_level = ni$ci_level,
    alpha = ni$alpha, margin = ni$margin, margin_lower = ni$margin_lower,
    direction = if (is.null(ni$direction)) NA_character_ else ni$direction,
    test = ni$test, p_noninferiority = ni$p_noninferiority, p_lower_bound = ni$p_lower_bound,
    p_upper_bound = ni$p_upper_bound, p_tost = ni$p_tost, verdict = ni$verdict,
    margin_rationale = if (nzchar(ni$rationale %||% "")) ni$rationale else NA_character_,
    n_unweighted = ni$n_unweighted, n_events = ni$n_events, weighted = ni$weighted,
    design_df = ni$design_df,
    notes = "per one unit of the raw exposure; decision interval is the two-sided (1 - 2 alpha) CI, not the primary 1 - alpha CI",
    stringsAsFactors = FALSE)
}

#' Reader-facing rendering of the same row (the .md).
ni_table_display <- function(res) {
  ni <- res$ni
  ci_nm <- .ci_pct_txt(2 * ni$alpha)
  eq <- identical(ni$kind, "equivalence")
  out <- data.frame(Framing = if (eq) "Equivalence (TOST)" else "Non-inferiority", stringsAsFactors = FALSE)
  out[[sprintf("%s per one unit", res$effect$abbr)]] <- .ni_num(ni$estimate)
  out[[sprintf("%s CI", ci_nm)]] <- .ni_ci(ni$ci_low, ni$ci_high)
  out[[if (eq) "Equivalence bounds" else "Margin"]] <-
    if (eq) sprintf("%s and %s", .ni_num(ni$margin_lower), .ni_num(ni$margin)) else
      sprintf("%s (%s values are worse)", .ni_num(ni$margin), if (identical(ni$direction, "higher-is-worse")) "higher" else "lower")
  out[[if (eq) "TOST P" else "One-sided P"]] <- fmt_p(if (eq) ni$p_tost else ni$p_noninferiority, style = "bare")
  out[["Verdict"]] <- ni$verdict
  out[["Margin rationale"]] <- if (nzchar(ni$rationale %||% "")) ni$rationale else "not given"
  out
}
