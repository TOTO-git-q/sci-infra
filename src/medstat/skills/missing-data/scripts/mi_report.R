#!/usr/bin/env Rscript
# mi_report.R -- Methods / Results prose for the missing-data module.
#
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# Two hard constraints shape everything here:
#
#  1. Every sentence corresponds to something the run actually did. Optional
#     clauses (auxiliary variables, survey design, survival cumulative
#     hazard, bounded imputations, the delta sensitivity analysis) are
#     assembled from the run's own state, never from a fixed paragraph with
#     blanks. If the analysis did not do it, the draft does not say it.
#  2. The complete-case and the multiply-imputed numbers always appear
#     together. "Results were similar" with no numbers is the single most
#     common reporting failure in this literature (Mainzer 2024, PMID
#     39232661: 68 of 69 studies with a secondary missing-data analysis gave
#     no clear justification), and this file has no code path that can
#     produce that sentence.
#
# Template ids are registered under this module's own "missing." prefix.
# The specification asked for them under the shared "ms.methods.*" family in
# _shared/scripts/report_engine.R, but that file is read-only for this task
# and report_engine.md reserves the "ms." prefix for the shared skeleton --
# see references/troubleshooting.md, "Template prefix", for the migration
# note.

.declare_mi_templates <- function() {
  # overwrite = TRUE makes sourcing this file twice in one R session
  # idempotent (the test harness does exactly that) rather than an error.
  declare_template(
    id = "missing.methods.mi",
    text = paste0(
      "Missing values in {{variables}} (ranging from {{pct_min}} to {{pct_max}} of the analysed ",
      "participants) were multiply imputed by chained equations, generating {{m}} imputed datasets ",
      "with {{maxit}} iterations each. The imputation model included every variable in the analysis ",
      "model{{aux_clause}}, and the outcome was included as a predictor. Estimates were combined ",
      "across the imputed datasets using Rubin's rules."),
    slots = list(
      variables = list(type = "list"),
      pct_min = list(type = "number", fmt = "%.1f%%"),
      pct_max = list(type = "number", fmt = "%.1f%%"),
      m = list(type = "number", fmt = "%d"),
      maxit = list(type = "number", fmt = "%d"),
      aux_clause = list(type = "text", allow_empty = TRUE)),
    overwrite = TRUE)

  declare_template(
    id = "missing.methods.mi_survey",
    text = paste0(
      "The complex survey design was applied within each imputed dataset, the model was fitted ",
      "within each dataset, and the estimates were combined using Rubin's rules with the design ",
      "degrees of freedom ({{design_df}}) as the complete-data degrees of freedom. The fraction of ",
      "missing information for {{focal_term}} was {{fmi}}."),
    slots = list(
      design_df = list(type = "number", fmt = "%d"),
      focal_term = list(type = "text"),
      fmi = list(type = "number", fmt = "%.1f%%")),
    overwrite = TRUE)

  # B8: variant used when the fraction of missing information is not estimable.
  declare_template(
    id = "missing.methods.mi_survey_nofmi",
    text = paste0(
      "The complex survey design was applied within each imputed dataset, the model was fitted ",
      "within each dataset, and the estimates were combined using Rubin's rules with the design ",
      "degrees of freedom ({{design_df}}) as the complete-data degrees of freedom. The fraction of ",
      "missing information for {{focal_term}} was not estimable."),
    slots = list(
      design_df = list(type = "number", fmt = "%d"),
      focal_term = list(type = "text")),
    overwrite = TRUE)

  declare_template(
    id = "missing.methods.cc_vs_mi",
    text = paste0(
      "The {{primary_label}} results are reported as the primary analysis and the ",
      "{{secondary_label}} results as a sensitivity analysis; for {{focal_term}} the two estimates ",
      "were {{consistency_word}} ({{primary_effect}} versus {{secondary_effect}})."),
    slots = list(
      primary_label = list(type = "text"), secondary_label = list(type = "text"),
      focal_term = list(type = "text"), consistency_word = list(type = "text"),
      primary_effect = list(type = "text"), secondary_effect = list(type = "text")),
    overwrite = TRUE)

  declare_template(
    id = "missing.methods.mnar",
    text = paste0(
      "Departures from the missing-at-random assumption were examined with a pattern-mixture ",
      "(delta-adjustment) sensitivity analysis, in which imputed {{target}} values were shifted by ",
      "{{deltas}} standard deviations of the observed distribution; the association ",
      "{{conclusion_word}} across the range examined."),
    slots = list(target = list(type = "text"), deltas = list(type = "text"),
                 conclusion_word = list(type = "text")),
    overwrite = TRUE)
}
.declare_mi_templates()

# ------------------------------------------------------------- small utils ----

.lbl <- function(v, res) apply_var_labels(v, res$var_labels)

.eff_txt <- function(row, res, digits = 2) {
  sprintf("%s %s (%s CI %s)", res$effect_type,
          formatC(row$estimate, format = "f", digits = digits),
          res$ci_pct, fmt_ci(row$ci_low, row$ci_high, digits = digits))
}

.consistency_word <- function(r) {
  if (isTRUE(is.na(r$direction_consistent)) || isTRUE(is.na(r$significance_consistent)))
    return("not directly comparable (one arm did not estimate this term)")
  if (!isTRUE(r$direction_consistent)) return("opposite in direction")
  if (!isTRUE(r$significance_consistent)) return("consistent in direction but not in statistical significance")
  if (is.finite(r$relative_change_pct) && abs(r$relative_change_pct) < 10) return("materially similar")
  "consistent in direction and statistical significance"
}

.primary_label <- function(primary) if (identical(primary, "mi")) "multiple-imputation" else "complete-case"
.secondary_label <- function(primary) if (identical(primary, "mi")) "complete-case" else "multiple-imputation"

# ------------------------------------------------------------------ Methods ---

methods_en <- function(res) {
  p <- res$prep
  ms <- res$missing_summary
  imputed <- ms[ms$variable %in% p$impute_vars & ms$n_missing > 0, , drop = FALSE]
  paras <- character(0)

  # 1. Analysis set and what left it.
  set_txt <- sprintf(
    "Of %d records, %d were analysed.",
    p$n_total, p$n_analysis)
  if (p$n_dropped_outcome > 0) {
    set_txt <- sprintf(
      "Of %d records, %d (%.1f%%) were excluded because the outcome was not recorded, leaving %d participants in the analysis file.",
      p$n_total, p$n_dropped_outcome, 100 * p$n_dropped_outcome / p$n_total, p$n_analysis)
    # WP-D2: with a declared survey design those records are out of the analysis
    # DOMAIN but still in the design, so every sampled cluster keeps contributing
    # to the variance estimate. Said here because a reader cannot infer it.
    if (isTRUE(res$survey) && !is.null(p$design_only_rows) && nrow(p$design_only_rows) > 0) {
      set_txt <- paste(set_txt, sprintf(
        "These records were not deleted before the survey design was built: they stayed in the design as records outside the analysis domain, so that every sampled stratum and cluster still contributes to the variance estimate%s.",
        if (p$n_design_only_unplaceable > 0)
          sprintf(" (%d of them had a missing weight, stratum or cluster identifier and could not be kept)", p$n_design_only_unplaceable) else ""))
    }
  }
  set_txt <- paste(set_txt, sprintf(
    "Among these, %d participants (%.1f%%) had complete data on every analysis variable.",
    p$n_cc, 100 * p$n_cc / p$n_analysis))
  paras <- c(paras, set_txt)

  # The population restriction, if there was one. Imputation is done on the
  # FULL file and the restriction is applied afterwards as a subset of the
  # design object, so the imputation model can still use information carried
  # by records outside the analysis population -- stated here because the
  # order matters and a reader cannot infer it.
  if (!is.null(res$domain_expr)) {
    kept <- res$domain_kept
    kept_txt <- if (is.null(kept)) "" else sprintf(" (%s participants)",
      if (length(unique(kept)) == 1) format(unique(kept)[1], big.mark = "") else
        sprintf("%s to %s, depending on the imputed dataset", min(kept), max(kept)))
    paras <- c(paras, sprintf(
      "Imputation was carried out on the whole file; the analysis was then restricted to %s%s, as a subset of the survey design object rather than by filtering the data before the design was built.",
      res$domain_label %||% sprintf("records satisfying %s", res$domain_expr), kept_txt))
  }

  # 2. The imputation itself. Per-variable percentages belong in the Results
  # paragraph; the Methods sentence gives the range, so the two do not repeat
  # the same nine numbers.
  if (nrow(imputed)) {
    aux_clause <- if (length(p$aux_vars))
      sprintf(", together with %s, %s used solely as %s to improve prediction and excluded from the analysis model",
              oxford(.lbl(p$aux_vars, res)),
              if (length(p$aux_vars) == 1) "which was" else "which were",
              if (length(p$aux_vars) == 1) "an auxiliary variable" else "auxiliary variables") else ""
    paras <- c(paras, fill("missing.methods.mi", list(
      variables = .lbl(imputed$variable, res),
      pct_min = min(imputed$pct_missing), pct_max = max(imputed$pct_missing),
      m = res$m, maxit = res$maxit, aux_clause = aux_clause)))
  }

  # 3. Clauses that exist only when the run actually did the thing.
  extra <- character(0)
  if (res$survey) {
    extra <- c(extra, "The stratum indicator and the sampling weight (on the log scale) were included as predictors in the imputation model, and no design variable was itself imputed.")
  }
  if (isTRUE(p$used_nelson_aalen)) {
    extra <- c(extra, "Because the outcome is a time-to-event endpoint, the event indicator and the Nelson-Aalen estimate of the cumulative hazard were included as predictors in the imputation model.")
  }
  if (length(p$bounded_vars)) {
    extra <- c(extra, sprintf("Imputed values of %s were constrained to their pre-specified plausible range.",
                              oxford(.lbl(p$bounded_vars, res))))
  }
  if (length(p$aux_imputed)) {
    one <- length(p$aux_imputed) == 1
    extra <- c(extra, sprintf("%s %s itself incomplete and %s therefore imputed within the same procedure, since an incomplete variable cannot serve as a predictor; %s excluded from the analysis model.",
                              ucfirst(oxford(.lbl(p$aux_imputed, res))),
                              if (one) "was" else "were",
                              if (one) "was" else "were",
                              if (one) "it remains" else "they remain"))
  }
  # B8: the method sentence is built from the methods actually used (the
  # run's --method, per-variable overrides, categorical auto-routing), not
  # hard-coded to predictive mean matching.
  used_m <- p$method[nzchar(p$method)]
  if (length(used_m)) {
    is_num <- vapply(names(used_m), function(v) is.numeric(p$work[[v]]), logical(1))
    num_m <- unique(unname(used_m[is_num]))
    cat_m <- unique(unname(used_m[!is_num]))
    sent <- character(0)
    if (length(num_m)) {
      obs_only <- all(num_m %in% c("pmm", "midastouch", "sample"))
      sent <- c(sent, sprintf("Continuous variables were imputed by %s%s.",
                              oxford(method_display(num_m)),
                              if (obs_only) ", which draws only from observed values and therefore cannot produce an out-of-range value" else ""))
    }
    if (length(cat_m)) {
      sent <- c(sent, sprintf("Categorical variables were imputed by %s, so no imputed categorical value required rounding.",
                              oxford(method_display(cat_m))))
    }
    if (length(sent)) extra <- c(extra, paste(sent, collapse = " "))
  }
  if (length(extra)) paras <- c(paras, paste(extra, collapse = " "))

  # 4. Convergence.
  rh <- res$rhat
  rh_ok <- rh[!is.na(rh$rhat), , drop = FALSE]
  if (nrow(rh_ok)) {
    paras <- c(paras, sprintf(
      "Convergence of the imputation chains was assessed with the between-chain potential scale reduction factor of the chain means; the largest value across imputed variables was %.2f (values below 1.05 are conventionally taken as convergence).",
      max(rh_ok$rhat)))
  }

  # 5. Pooling / inference.
  if (res$survey) {
    i <- match(res$focal_term, res$mi$pooled$term)
    focal_fmi <- if (is.na(i) || is.na(res$mi$pooled$fmi[i])) NA_real_ else res$mi$pooled$fmi[i]
    # design_df goes in as an integer: the slot renders with "%d", and a
    # double there is a sprintf error, not a rounding.
    # B8: an NA fraction of missing information must not print as 0%.
    if (is.na(focal_fmi)) {
      paras <- c(paras, fill("missing.methods.mi_survey_nofmi", list(
        design_df = as.integer(round(res$df_complete)),
        focal_term = .lbl(res$focal_display, res))))
    } else {
      paras <- c(paras, fill("missing.methods.mi_survey", list(
        design_df = as.integer(round(res$df_complete)),
        focal_term = .lbl(res$focal_display, res),
        fmi = 100 * focal_fmi)))
    }
  } else {
    paras <- c(paras, "Estimates were combined with Rubin's rules using the Barnard-Rubin adjusted degrees of freedom, with the complete-data degrees of freedom taken from the fitted analysis model.")
  }
  if (!is.null(res$wald) && nrow(res$wald)) {
    paras <- c(paras, "For categorical variables with more than two levels, an overall multi-parameter Wald test was used; because no multivariate pooled degrees-of-freedom formula exists for this setting, the denominator degrees of freedom were taken as the smallest Barnard-Rubin value among the coefficients being tested, which is the conservative choice.")
  }

  # 6. Mechanism assumption and the tests that were run.
  mech <- "The imputation model assumes that data are missing at random conditional on the variables it contains."
  mc <- res$mechanism$mcar
  if (is.finite(mc$p_value)) {
    mech <- paste(mech, sprintf(
      "Little's test %s the hypothesis that data were missing completely at random (%s); this test can reject that hypothesis but cannot establish that data are missing at random.",
      if (mc$p_value < 0.05) "rejected" else "did not reject", fmt_p(mc$p_value)))
  }
  paras <- c(paras, mech)

  # 7. Which arm is primary.
  fr <- res$cc_vs_mi[match(res$focal_term, res$cc_vs_mi$term), ]
  if (nrow(fr) == 1 && !is.na(fr$cc_estimate) && !is.na(fr$mi_estimate)) {
    cc_txt <- .eff_txt(list(estimate = fr$cc_estimate, ci_low = fr$cc_ci_low, ci_high = fr$cc_ci_high), res)
    mi_txt <- .eff_txt(list(estimate = fr$mi_estimate, ci_low = fr$mi_ci_low, ci_high = fr$mi_ci_high), res)
    prim <- if (identical(res$primary, "mi")) mi_txt else cc_txt
    sec <- if (identical(res$primary, "mi")) cc_txt else mi_txt
    paras <- c(paras, fill("missing.methods.cc_vs_mi", list(
      primary_label = .primary_label(res$primary), secondary_label = .secondary_label(res$primary),
      focal_term = .lbl(res$focal_display, res), consistency_word = .consistency_word(fr),
      primary_effect = prim, secondary_effect = sec)))
  }

  # 8. Delta sensitivity, only if it ran.
  if (!is.null(res$mnar) && nrow(res$mnar)) {
    concl <- if (any(res$mnar$flips_significance)) "changed its statistical significance" else "retained its direction and statistical significance"
    paras <- c(paras, fill("missing.methods.mnar", list(
      target = .lbl(unique(res$mnar$target)[1], res),
      deltas = paste(formatC(res$mnar$delta_sd, format = "g"), collapse = ", "),
      conclusion_word = concl)))
  }

  # 9. Weighting scope, stated once and unambiguously.
  paras <- c(paras, if (res$survey)
    "All estimates in the comparison table, in both the complete-case and the multiply-imputed arm, incorporate the complex survey design (sampling weights, stratification and clustering); every sample size reported alongside them is the unweighted count of records." else
    "No sampling weights were applied: all estimates and all sample sizes reported here are unweighted.")

  # 10. Software.
  pkgs <- c("mice", if (res$survey) "survey", if (res$survey) "mitools", "posterior")
  paras <- c(paras, software_statement(pkgs, alpha = res$alpha))

  paste(paras, collapse = "\n\n")
}

# ------------------------------------------------------------------ Results ---

results_en <- function(res) {
  p <- res$prep
  ms <- res$missing_summary
  imputed <- ms[ms$variable %in% p$impute_vars & ms$n_missing > 0, , drop = FALSE]
  paras <- character(0)

  if (nrow(imputed)) {
    paras <- c(paras, sprintf(
      "Missing data affected %s. %d of %d participants (%.1f%%) had at least one missing analysis variable, and %d distinct missingness patterns were observed.",
      oxford(sprintf("%s (%.1f%%)", .lbl(imputed$variable, res), imputed$pct_missing)),
      p$n_analysis - p$n_cc, p$n_analysis, 100 * (p$n_analysis - p$n_cc) / p$n_analysis,
      res$n_patterns))
  } else {
    paras <- c(paras, sprintf("No analysis variable had missing values; all %d participants were complete cases.", p$n_analysis))
  }

  paras <- c(paras, sprintf(
    "%d imputed datasets were generated with %d iterations each%s.",
    res$m, res$maxit,
    if (nrow(res$rhat[!is.na(res$rhat$rhat), , drop = FALSE]))
      sprintf(" (largest between-chain potential scale reduction factor %.2f)",
              max(res$rhat$rhat, na.rm = TRUE)) else ""))

  fr <- res$cc_vs_mi[match(res$focal_term, res$cc_vs_mi$term), ]
  if (nrow(fr) == 1 && !is.na(fr$cc_estimate) && !is.na(fr$mi_estimate)) {
    cc_txt <- .eff_txt(list(estimate = fr$cc_estimate, ci_low = fr$cc_ci_low, ci_high = fr$cc_ci_high), res)
    mi_txt <- .eff_txt(list(estimate = fr$mi_estimate, ci_low = fr$mi_ci_low, ci_high = fr$mi_ci_high), res)
    paras <- c(paras, sprintf(
      "For %s, the complete-case analysis (n = %d) gave %s, %s, and the multiple-imputation analysis (n = %d) gave %s, %s; the two estimates were %s%s. The fraction of missing information for this term was %s.",
      .lbl(res$focal_display, res), fr$n_cc, cc_txt, fmt_p(fr$cc_p_value),
      fr$n_mi, mi_txt, fmt_p(fr$mi_p_value), .consistency_word(fr),
      if (is.finite(fr$relative_change_pct)) sprintf(" (a %.1f%% change in the point estimate on moving from the complete-case to the imputed analysis)", fr$relative_change_pct) else "",
      if (is.na(fr$fmi)) "not estimable" else sprintf("%.1f%%", 100 * fr$fmi)))
  }

  if (!is.null(res$mnar) && nrow(res$mnar)) {
    tp <- attr(res$mnar, "tipping_point")
    rng <- range(res$mnar$estimate)
    paras <- c(paras, sprintf(
      "Under the pattern-mixture sensitivity analysis, shifting imputed %s values from %g to %g observed standard deviations moved the estimate between %.3f and %.3f, a maximum change of %.1f%% relative to the unshifted estimate, and %s.",
      .lbl(unique(res$mnar$target)[1], res), min(res$mnar$delta_sd), max(res$mnar$delta_sd),
      rng[1], rng[2], max(abs(res$mnar$relative_change_pct)),
      if (is.na(tp)) "statistical significance was unchanged throughout" else
        sprintf("statistical significance changed at a shift of %g standard deviations", tp)))
  }

  paste(paras, collapse = "\n\n")
}

legend_en <- function(res) {
  ls <- character(0)
  ls <- c(ls, sprintf("Figure 1. Proportion of missing values by variable, among the %d analysed participants.", res$prep$n_analysis))
  if (isTRUE(res$upset_drawn)) {
    ls <- c(ls, sprintf("Supplementary Figure. Co-occurrence of missing values across variables (%d distinct missingness patterns).", res$n_patterns))
  }
  ls <- c(ls, sprintf("Supplementary Figure. Convergence of the imputation chains: the mean and standard deviation of each imputed variable across %d iterations in each of %d chains.", res$maxit, res$m))
  if (isTRUE(res$density_drawn)) {
    ls <- c(ls, "Supplementary Figure. Distribution of observed values (thick line) and imputed values (thin lines, one per imputed dataset) for each imputed continuous variable.")
  }
  paste(ls, collapse = "\n\n")
}

# ----------------------------------------------------------------- Chinese ----
# Deliberately a compact, numerically-real summary rather than a parallel
# translation of the English draft -- same convention as rcs-analysis and
# assoc-workflow (see report_engine.md's closing note on why the Chinese
# text is hand-written and does not share the English slot structure).
#
# Every Chinese string lives here as \uXXXX escapes so this file stays pure
# ASCII (_shared/docs/CONVENTIONS.md rule 2: a GBK-locale R session mangles
# UTF-8 punctuation inside .R files). The escapes were produced by a
# mechanical round-tripped conversion, not typed by hand -- see
# references/troubleshooting.md, "Adding Chinese text", for the recipe.
.ZH <- list(
  hdr_methods  = "## \u4e2d\u6587\u8981\u70b9(\u65b9\u6cd5)",
  hdr_results  = "## \u4e2d\u6587\u8981\u70b9(\u7ed3\u679c)",
  set_line     = "- \u5206\u6790\u4eba\u7fa4 %d \u4eba\uff0c\u5176\u4e2d\u5b8c\u5168\u75c5\u4f8b %d \u4eba\uff08%.1f%%\uff09\u3002",
  imp_line     = "- \u5bf9 %s \u7b49 %d \u4e2a\u53d8\u91cf\u505a\u94fe\u5f0f\u65b9\u7a0b\u591a\u91cd\u63d2\u8865\uff0c\u751f\u6210 %d \u5957\u63d2\u8865\u6570\u636e\u3001\u6bcf\u5957\u8fed\u4ee3 %d \u6b21\uff1b\u7ed3\u5c40\u53d8\u91cf\u4f5c\u4e3a\u9884\u6d4b\u56e0\u5b50\u8fdb\u5165\u63d2\u8865\u6a21\u578b\u3002",
  svy_line     = "- \u590d\u6742\u62bd\u6837\u8bbe\u8ba1\u5efa\u5728\u6bcf\u4e2a\u63d2\u8865\u96c6\u5185\u90e8\uff1bRubin \u5408\u5e76\u65f6\u4ee5\u8bbe\u8ba1\u81ea\u7531\u5ea6 %.0f \u4f5c\u4e3a\u5b8c\u6574\u6570\u636e\u81ea\u7531\u5ea6\u3002",
  conv_line    = "- \u6536\u655b\u8bca\u65ad\uff1a\u5404\u63d2\u8865\u53d8\u91cf\u94fe\u95f4 Rhat \u6700\u5927 %.2f\uff08\u9608\u503c 1.05\uff09\u3002",
  wt_line      = "- \u8868\u4e2d\u4e24\u7ec4\u4f30\u8ba1\u5747\u4e3a\u52a0\u6743\u4f30\u8ba1\uff0c\u6837\u672c\u91cf\u4e3a\u672a\u52a0\u6743\u8ba1\u6570\u3002",
  unwt_line    = "- \u672c\u6b21\u5206\u6790\u672a\u4f7f\u7528\u62bd\u6837\u6743\u91cd\uff0c\u6240\u6709\u4f30\u8ba1\u4e0e\u6837\u672c\u91cf\u5747\u4e3a\u672a\u52a0\u6743\u3002",
  eff_line     = "- %s\uff1a\u5b8c\u5168\u75c5\u4f8b %s = %.3f\uff08%.3f, %.3f\uff09\uff1b\u591a\u91cd\u63d2\u8865 %s = %.3f\uff08%.3f, %.3f\uff09\u3002",
  cons_line    = "- \u4e24\u8005\u65b9\u5411%s\u3001\u663e\u8457\u6027%s\uff1b\u8be5\u9879\u7f3a\u5931\u4fe1\u606f\u6bd4\u4f8b\uff08FMI\uff09= %s\u3002",
  same         = "\u4e00\u81f4",
  diff         = "\u4e0d\u4e00\u81f4",
  na_txt       = "\u672a\u4f30\u8ba1",
  sep          = "\u3001",
  mnar_line    = "- MNAR delta \u654f\u611f\u6027\u5206\u6790\uff1a\u4f4d\u79fb\u8303\u56f4 %g ~ %g \u4e2a\u6807\u51c6\u5dee\uff0c\u4f30\u8ba1\u503c\u5728 %.3f ~ %.3f \u4e4b\u95f4%s\u3002",
  flip_yes     = "\uff0c\u4e14\u663e\u8457\u6027\u53d1\u751f\u7ffb\u8f6c",
  flip_no      = "\uff0c\u663e\u8457\u6027\u672a\u7ffb\u8f6c")

methods_cn <- function(res) {
  z <- .ZH
  p <- res$prep
  ms <- res$missing_summary
  imputed <- ms[ms$variable %in% p$impute_vars & ms$n_missing > 0, , drop = FALSE]
  ls <- c(z$hdr_methods, "",
          sprintf(z$set_line, p$n_analysis, p$n_cc, 100 * p$n_cc / p$n_analysis))
  if (nrow(imputed)) {
    ls <- c(ls, sprintf(z$imp_line,
                        paste(.lbl(utils::head(imputed$variable, 3), res), collapse = z$sep),
                        nrow(imputed), res$m, res$maxit))
  }
  if (res$survey) ls <- c(ls, sprintf(z$svy_line, as.numeric(res$df_complete)))
  rh <- res$rhat[!is.na(res$rhat$rhat), , drop = FALSE]
  if (nrow(rh)) ls <- c(ls, sprintf(z$conv_line, max(rh$rhat)))
  ls <- c(ls, if (res$survey) z$wt_line else z$unwt_line)
  paste(ls, collapse = "\n")
}

results_cn <- function(res) {
  z <- .ZH
  fr <- res$cc_vs_mi[match(res$focal_term, res$cc_vs_mi$term), ]
  ls <- c(z$hdr_results, "")
  if (nrow(fr) == 1 && !is.na(fr$cc_estimate) && !is.na(fr$mi_estimate)) {
    ls <- c(ls, sprintf(z$eff_line, .lbl(res$focal_display, res), res$effect_type,
                        fr$cc_estimate, fr$cc_ci_low, fr$cc_ci_high, res$effect_type,
                        fr$mi_estimate, fr$mi_ci_low, fr$mi_ci_high),
            sprintf(z$cons_line,
                    if (isTRUE(fr$direction_consistent)) z$same else z$diff,
                    if (isTRUE(fr$significance_consistent)) z$same else z$diff,
                    if (is.na(fr$fmi)) z$na_txt else sprintf("%.1f%%", 100 * fr$fmi)))
  }
  if (!is.null(res$mnar) && nrow(res$mnar)) {
    rng <- range(res$mnar$estimate)
    ls <- c(ls, sprintf(z$mnar_line, min(res$mnar$delta_sd), max(res$mnar$delta_sd),
                        rng[1], rng[2],
                        if (any(res$mnar$flips_significance)) z$flip_yes else z$flip_no))
  }
  paste(ls, collapse = "\n")
}
