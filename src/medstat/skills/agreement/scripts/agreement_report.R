#!/usr/bin/env Rscript
# agreement_report.R -- English Methods and Results drafts for the medstat
# `agreement` module.
#
# Every sentence structure marked "verbatim" below is transcribed from
# P3-agreement.md section 7 and MUST NOT be paraphrased: only the braces are
# replaced, and only with formatted values taken from the canonical result
# object. Slot shapes are checked at declaration time by the shared
# report_engine (declare_template/fill), so a P-value slot cannot silently
# receive a pre-formatted string.
#
# Scope ruling enforced here and re-checked by the release scan in
# run_agreement.R: an agreement coefficient is never described as validity or
# accuracy, and a Bland-Altman analysis without prespecified clinical limits
# never uses "agree", "interchangeable", or "clinically acceptable".
#
# ASCII only on purpose.

# The templates say "95% CI" literally. When --confidence-level is left at its
# 0.95 default that literal is correct; at any other level the percentage is
# substituted, because printing "95% CI" over a 90% interval would misreport
# the estimand. This is the only place a brace-free part of a verbatim template
# is touched, and it is a correctness requirement rather than a rewording.
ag_ci_label <- function(conf_level) {
  sprintf("%s%% CI", formatC(round(100 * conf_level), format = "d"))
}

ag_declare_templates <- function() {
  d <- function(...) declare_template(..., overwrite = TRUE)

  # ------- 7.1 Cohen kappa (verbatim) -------
  d(id = "agreement.results.cohen_kappa",
    text = paste0("Agreement between {{rater_1}} and {{rater_2}} was {{observed_agreement}}% ",
                  "({{agreement_count}}/{{n}}). Cohen's unweighted kappa was {{kappa}} ",
                  "({{ci_label}} {{ci_lower}} to {{ci_upper}}; {{interpretation_scheme}}: ",
                  "{{interpretation}}). The interpretation band is a convention rather than a ",
                  "universal clinical threshold."),
    slots = list(rater_1 = "text", rater_2 = "text",
                 observed_agreement = list(type = "number", fmt = "%.1f"),
                 agreement_count = list(type = "number", fmt = "%.0f"),
                 n = list(type = "number", fmt = "%.0f"),
                 kappa = list(type = "number", fmt = "%.2f"),
                 ci_label = "text",
                 ci_lower = list(type = "number", fmt = "%.2f"),
                 ci_upper = list(type = "number", fmt = "%.2f"),
                 interpretation_scheme = "text", interpretation = "text"))

  # ------- 7.2 Kappa paradox (verbatim) -------
  d(id = "agreement.results.kappa_paradox",
    text = paste0("Although observed agreement was {{observed_agreement}}%, Cohen's kappa was ",
                  "{{kappa}}. The imbalanced marginals met the prespecified medstat kappa-paradox ",
                  "rule (prevalence index {{prevalence_index}}; bias index {{bias_index}}). PABAK ",
                  "was {{pabak}} and is reported as a sensitivity companion, not as a replacement ",
                  "for Cohen's kappa."),
    slots = list(observed_agreement = list(type = "number", fmt = "%.1f"),
                 kappa = list(type = "number", fmt = "%.2f"),
                 prevalence_index = list(type = "number", fmt = "%.2f"),
                 bias_index = list(type = "number", fmt = "%.2f"),
                 pabak = list(type = "number", fmt = "%.2f")))

  # ------- 7.3 Weighted kappa (verbatim) -------
  d(id = "agreement.results.weighted_kappa",
    text = paste0("With categories ordered as {{level_order}}, linear weighted kappa was ",
                  "{{linear_kappa}} ({{ci_label}} {{linear_lower}} to {{linear_upper}}); quadratic ",
                  "weighted kappa was {{quadratic_kappa}} ({{ci_label2}} {{quadratic_lower}} to ",
                  "{{quadratic_upper}}) as a sensitivity estimate. Weighting and interpretation ",
                  "conventions are named because different choices can materially change the result."),
    slots = list(level_order = "text", ci_label = "text", ci_label2 = "text",
                 linear_kappa = list(type = "number", fmt = "%.2f"),
                 linear_lower = list(type = "number", fmt = "%.2f"),
                 linear_upper = list(type = "number", fmt = "%.2f"),
                 quadratic_kappa = list(type = "number", fmt = "%.2f"),
                 quadratic_lower = list(type = "number", fmt = "%.2f"),
                 quadratic_upper = list(type = "number", fmt = "%.2f")))

  # ------- 7.4 Fleiss kappa (verbatim) -------
  d(id = "agreement.results.fleiss_kappa",
    text = paste0("Across {{rater_count}} raters and {{subject_count}} subjects, Fleiss' kappa was ",
                  "{{kappa}} (subject-bootstrap {{ci_label}} {{ci_lower}} to {{ci_upper}}; ",
                  "{{bootstrap_reps}} successful replicates). This coefficient describes agreement ",
                  "under the stated multi-rater design and does not establish rating validity."),
    slots = list(rater_count = list(type = "number", fmt = "%.0f"),
                 subject_count = list(type = "number", fmt = "%.0f"),
                 kappa = list(type = "number", fmt = "%.2f"),
                 ci_label = "text",
                 ci_lower = list(type = "number", fmt = "%.2f"),
                 ci_upper = list(type = "number", fmt = "%.2f"),
                 bootstrap_reps = list(type = "number", fmt = "%.0f")))

  # ------- 7.5 ICC (verbatim) -------
  d(id = "agreement.results.icc",
    text = paste0("Reliability was estimated as {{icc_form}}, a {{model_description}} model for ",
                  "{{definition}} using {{unit_description}}. The ICC was {{icc}} ({{ci_label}} ",
                  "{{ci_lower}} to {{ci_upper}}; {{subject_count}} subjects, {{rater_count}} ",
                  "raters). The model, definition, and unit are part of the estimand and should not ",
                  "be omitted."),
    slots = list(icc_form = "text", model_description = "text", definition = "text",
                 unit_description = "text", ci_label = "text",
                 icc = list(type = "number", fmt = "%.2f"),
                 ci_lower = list(type = "number", fmt = "%.2f"),
                 ci_upper = list(type = "number", fmt = "%.2f"),
                 subject_count = list(type = "number", fmt = "%.0f"),
                 rater_count = list(type = "number", fmt = "%.0f")))

  # ------- 7.6 Bland-Altman without clinical limits (verbatim) -------
  d(id = "agreement.results.bland_altman_nolimits",
    text = paste0("For differences defined as {{difference_direction}}, the mean difference was ",
                  "{{bias}} {{units}} ({{ci_label}} {{bias_lower}} to {{bias_upper}}), with 95% ",
                  "limits of agreement from {{loa_lower}} to {{loa_upper}} {{units2}}. No clinical ",
                  "acceptability limits were prespecified, so these descriptive results do not ",
                  "establish interchangeability."),
    slots = list(difference_direction = "text", units = "text", units2 = "text", ci_label = "text",
                 bias = list(type = "number", fmt = "%.2f"),
                 bias_lower = list(type = "number", fmt = "%.2f"),
                 bias_upper = list(type = "number", fmt = "%.2f"),
                 loa_lower = list(type = "number", fmt = "%.2f"),
                 loa_upper = list(type = "number", fmt = "%.2f")))

  # ------- 7.7 Bland-Altman with clinical limits (verbatim) -------
  d(id = "agreement.results.bland_altman_limits",
    text = paste0("For differences defined as {{difference_direction}}, the estimated 95% limits of ",
                  "agreement were {{loa_lower}} to {{loa_upper}} {{units}}. Relative to the ",
                  "prespecified acceptable interval of {{clinical_lower}} to {{clinical_upper}} ",
                  "{{units2}}, the observed limits and their uncertainty were ",
                  "{{compatibility_statement}}. This conclusion is specific to the declared ",
                  "population and measurement design."),
    slots = list(difference_direction = "text", units = "text", units2 = "text",
                 compatibility_statement = "text",
                 loa_lower = list(type = "number", fmt = "%.2f"),
                 loa_upper = list(type = "number", fmt = "%.2f"),
                 clinical_lower = list(type = "number", fmt = "%.2f"),
                 clinical_upper = list(type = "number", fmt = "%.2f")))

  # ------- 7.8 QBA (verbatim) -------
  d(id = "agreement.results.qba",
    text = paste0("The observed {{effect_measure}} was {{observed_estimate}}. Under the specified ",
                  "{{differential_status}} outcome-misclassification assumptions ",
                  "({{assumption_summary}}), the bias-adjusted {{effect_measure2}} was ",
                  "{{adjusted_estimate}} ({{interval_label}} {{interval_lower}} to ",
                  "{{interval_upper}}). This is a sensitivity analysis conditional on the stated ",
                  "assumptions, not an estimate known to be the true effect."),
    slots = list(effect_measure = "text", effect_measure2 = "text",
                 differential_status = "text", assumption_summary = "text",
                 interval_label = "text",
                 observed_estimate = list(type = "number", fmt = "%.2f"),
                 adjusted_estimate = list(type = "number", fmt = "%.2f"),
                 interval_lower = list(type = "number", fmt = "%.2f"),
                 interval_upper = list(type = "number", fmt = "%.2f")))

  # Deterministic variant. Ruling: template 7.8 requires an interval, and
  # MUST-11 forbids manufacturing one from point sensitivity and specificity
  # values. A single deterministic scenario therefore uses the same sentence
  # with the parenthetical replaced by an explicit statement that no interval
  # exists, rather than filling the braces with a fabricated range.
  d(id = "agreement.results.qba_deterministic",
    text = paste0("The observed {{effect_measure}} was {{observed_estimate}}. Under the specified ",
                  "{{differential_status}} outcome-misclassification assumptions ",
                  "({{assumption_summary}}), the bias-adjusted {{effect_measure2}} was ",
                  "{{adjusted_estimate}}; a single deterministic scenario carries no interval, so ",
                  "none is reported. This is a sensitivity analysis conditional on the stated ",
                  "assumptions, not an estimate known to be the true effect."),
    slots = list(effect_measure = "text", effect_measure2 = "text",
                 differential_status = "text", assumption_summary = "text",
                 observed_estimate = list(type = "number", fmt = "%.2f"),
                 adjusted_estimate = list(type = "number", fmt = "%.2f")))

  # ------- 7.9 Typed refusal (verbatim) -------
  d(id = "agreement.results.refusal",
    text = paste0("The requested {{analysis_family}} result was not estimated because ",
                  "{{typed_reason}}. No substitute estimand or silent data deletion was used. ",
                  "Required action: {{action}}."),
    slots = list(analysis_family = "text", typed_reason = "text", action = "text"))

  invisible(TRUE)
}

ag_refusal_text <- function(family_label, reason, action) {
  fill("agreement.results.refusal",
       list(analysis_family = family_label, typed_reason = reason, action = action))
}

# ------------------------------------------------------------------ Methods --

ag_methods_md <- function(ctx) {
  est <- ctx$estimand
  L <- character(0)
  add <- function(...) L <<- c(L, ...)

  add(sprintf("# Methods draft: %s", ctx$family_label), "")
  add("## Design and estimand", "")
  add(paste0("We assessed ", ctx$estimand_sentence), "")
  add(paste0("Agreement describes whether measurements coincide under the design stated above. ",
             "It is a different question from whether either measurement is correct: a high ",
             "coefficient does not establish that either source is right, and a low chance-corrected ",
             "coefficient can coexist with high raw agreement when one category dominates. ",
             "No result in this report is presented as evidence about the correctness of a measurement."),
      "")

  add("## Statistical analysis", "")
  add(ctx$methods_analysis, "")

  add("## Software", "")
  pk <- Filter(function(p) identical(p$status, "available"), ctx$packages)
  pk_txt <- if (length(pk)) paste(vapply(pk, function(p) sprintf("%s %s", p$name, p$version), character(1)), collapse = ", ") else "none"
  miss <- Filter(function(p) identical(p$status, "missing"), ctx$packages)
  add(sprintf("Analyses were run in %s using %s.", ctx$r_version, pk_txt))
  if (length(miss)) {
    add(sprintf("The following declared packages were not available in this R library and the routes they serve were refused rather than approximated: %s.",
                paste(vapply(miss, function(p) p$name, character(1)), collapse = ", ")))
  }
  if (!is.null(ctx$fallback_note)) add(ctx$fallback_note)
  add(sprintf("Analysis identifier `%s`; estimand hash `%s`. Every table, figure, and number in the Results draft is rendered from one canonical result object carrying this hash.",
              ctx$analysis_id, ctx$estimand_hash))
  add("")
  paste(L, collapse = "\n")
}

# ------------------------------------------------------------------ Results --

ag_results_md <- function(ctx) {
  L <- character(0)
  add <- function(...) L <<- c(L, ...)
  add(sprintf("# Results draft: %s", ctx$family_label), "")
  add(sprintf("Design and estimand: %s", ctx$estimand_sentence), "")
  add("## Participants and data analysed", "")
  add(ctx$flow_sentence, "")
  add("## Agreement results", "")
  for (p in ctx$result_paragraphs) add(p, "")
  if (length(ctx$caveats)) {
    add("## Guardrails that fired", "")
    for (p in ctx$caveats) add(sprintf("- %s", p))
    add("")
  }
  add("## Table titles", "")
  for (t in ctx$table_titles) add(sprintf("- **%s.** %s", t$id, t$title))
  add("")
  if (length(ctx$figure_legends)) {
    add("## Figure legends", "")
    for (f in ctx$figure_legends) add(sprintf("**%s.** %s", f$id, f$legend), "")
  }
  add("## Scope of the claim", "")
  add(ctx$scope_sentence, "")
  paste(L, collapse = "\n")
}
