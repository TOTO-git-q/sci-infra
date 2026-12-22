# trend_report.R -- Methods / Results / figure legend text for a trend
# analysis, numbers taken straight from the fitted objects. ASCII only.
#
# Loaded by run_trend.R after trend_core.R. Uses the shared report_engine.R
# primitives (fmt_p, fmt_ci, oxford, alpha_statement, ...) rather than
# reimplementing P-value/CI formatting or list-joining a third time in this
# suite.

.pfmt2 <- function(p) fmt_p(p, style = "full", prefix = "P")
.pbare2 <- function(p) fmt_p(p, style = "bare")

.outcome_word <- function(outcome_type) if (outcome_type == "binary") "prevalence" else "mean level"

# "95%" / "90%" / ... derived from alpha, never hardcoded -- a non-default
# --alpha used to produce a correctly-computed interval that every label
# still called "95% CI" (tests/audit-findings.md B4).
.ci_pct_label <- function(alpha) sprintf("%g%%", 100 * (1 - alpha))

# "1 joinpoint" / "2 joinpoints", not the literal unfilled template
# placeholder "(s)" the engine used to print (acceptance-report finding:
# "the drafted text and modules templates ... 0 occurrences of a fixed
# idiom", machine-artefact class).
.plural <- function(n, word) sprintf("%s %s%s", n, word, if (isTRUE(n == 1)) "" else "s")

.ucfirst_local <- function(s) if (!nzchar(s)) s else paste0(toupper(substring(s, 1, 1)), substring(s, 2))

# --------------------------------------------------------------- Methods ----
methods_en <- function(tt, cycles, cycle_years, outcome_label, outcome_type, covar_labels,
                       age_std_used, std_pop_source, jp, aapc_primary = "clegg",
                       weighted, alpha = 0.05, age_std_info = NULL) {
  n_cyc <- length(cycles)
  cov_txt <- if (length(covar_labels)) oxford(covar_labels) else "no additional covariates"

  p1 <- sprintf(paste0(
    "We used %d consecutive survey cycles (%s to %s) to estimate the temporal trend in %s of %s. ",
    "%s"),
    n_cyc, cycles[1], cycles[n_cyc], .outcome_word(outcome_type), outcome_label,
    if (weighted) "All estimates incorporated the complex, multistage survey design using the supplied sampling weight, primary sampling unit, and stratification variables; cycles were combined using span-proportional merge coefficients (weight x cycle span / total span), including the NCHS-mandated 3.2/5.2 coefficients if the 2017-March 2020 pre-pandemic cycle was present."
    else "Estimates were unweighted (no sampling-weight column was supplied); cycle codes were still screened against the NCHS cycle-merging rules, including the prohibition on treating the 2019-March 2020 component of the pre-pandemic file as a standalone cycle.")

  # BUGFIX (tests/audit-findings.md M4 / acceptance report): renormalization
  # of the standard-population weights was previously computed and flagged
  # in the CSV but never disclosed in the drafted Methods, which always
  # cited the full 19-group standard population even when only some of the
  # groups were actually used.
  p2 <- if (age_std_used) {
    n_total <- age_std_info$n_total %||% 19L
    renorm_txt <- if (isTRUE(age_std_info$renormalized)) {
      sprintf(paste0(
        " Because the analytic sample did not span all %d standard age groups, the standard-population ",
        "weights were renormalized to the %d groups present in these data; the resulting age-standardized ",
        "estimates are therefore not directly comparable with estimates standardized against the full ",
        "%d-group standard population."), n_total, age_std_info$n_used %||% NA_integer_, n_total)
    } else ""
    sprintf(paste0(
      "Cycle-specific %s was age-standardized by the direct method using the %s ",
      "The age-standardization weights are given in the accompanying table.%s"),
      .outcome_word(outcome_type), std_pop_source, renorm_txt)
  } else {
    "Cycle-specific estimates were not age-standardized; crude weighted estimates are reported."
  }
  # fable audit T1/T2a: state the per-cycle CI and standardized-variance
  # methods the engine actually uses (Korn-Graubard / t on design df; full
  # covariance of the age-group estimates).
  ci_txt <- paste0(
    if (outcome_type == "binary") {
      "Confidence intervals for crude cycle-specific prevalence were computed with the Korn-Graubard method."
    } else {
      "Confidence intervals for crude cycle-specific means used a t critical value on the design degrees of freedom."
    },
    if (age_std_used) {
      paste0(" The variance of each age-standardized estimate used the full design-based covariance matrix ",
             "of the age-group estimates (standard-population weights treated as fixed), with a Wald ",
             "interval on the design degrees of freedom.")
    } else "")
  p2 <- paste(p2, ci_txt)

  p3 <- sprintf(paste0(
    "Temporal trends were evaluated three ways on the same model: a linear trend across cycles ",
    "(cycle entered as a continuous index, 1 degree of freedom), an orthogonal-polynomial ",
    "decomposition (the linear contrast, plus a quadratic term testing for curvature beyond the ",
    "straight-line trend), and an omnibus test of any difference among cycles (cycle entered as an ",
    "unordered factor, %d degrees of freedom, tested with a design-based %s). %s was used for %s ",
    "outcomes and %s for %s outcomes, adjusted for %s."),
    tt$k - 1,
    if (weighted) "Wald test (survey::regTermTest)" else "F test",
    if (identical(tt$model, "quasibinomial")) "Quasibinomial" else "Gaussian",
    if (identical(tt$model, "quasibinomial")) "binary" else "continuous",
    if (identical(tt$model, "quasibinomial")) "gaussian" else "quasibinomial",
    if (identical(tt$model, "quasibinomial")) "continuous" else "binary",
    cov_txt)

  p4 <- if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
    sprintf(paste0(
      "Joinpoint regression was fit to the %s cycle-level series (inverse-variance ",
      "weighted, %s scale) using the `segmented` R package (version %s), with the number of ",
      "joinpoints selected by BIC (`selgmented(type=\"bic\")`, maximum %d joinpoints given the ",
      "number of cycles). The annual percent change (APC) was estimated for each segment, and the ",
      "average annual percent change (AAPC) across the full study period was calculated two ways: ",
      "the conventional NCI/Clegg et al. (2009) formula, which treats joinpoint locations as fixed ",
      "and weights each segment's slope variance by its squared share of the study period; and the ",
      "`segmented::aapc()` joint delta method (Muggeo, 2010), which additionally propagates ",
      "joinpoint-location uncertainty. The two do not in general agree and both are reported; the ",
      "%s formula is treated as primary in the Results below."),
      if (age_std_used) "age-standardized" else "crude weighted",
      if (isTRUE(jp$use_log)) "log/percent-change" else "raw (non-percent)",
      as.character(utils::packageVersion("segmented")),
      jp$kmax_used %||% jp$n_breaks,
      if (identical(aapc_primary, "muggeo")) "segmented::aapc() joint delta-method" else "Clegg et al. (2009)")
  } else {
    sprintf("Joinpoint segmentation was not performed: %s", jp$reason %||% "an insufficient number of cycles were available.")
  }

  paste(p1, p2, p3, p4, alpha_statement(alpha), sep = "\n\n")
}

# --------------------------------------------------------------- Results ----
results_en <- function(astab, tt, jp, outcome_label, outcome_type, age_std_used,
                       aapc_primary = "clegg", alpha = 0.05) {
  n_cyc <- nrow(astab)
  first <- astab[1, ]; last <- astab[n_cyc, ]
  pct <- outcome_type == "binary"
  mult <- if (pct) 100 else 1
  unit <- if (pct) "%" else ""
  ci_pct <- .ci_pct_label(alpha)

  dir_first_last <- if (last$std_est > first$std_est) "increased" else if (last$std_est < first$std_est) "decreased" else "did not change"

  # BUGFIX (tests/audit-findings.md B2/B3): the age-standardized/crude-
  # weighted noun phrase is now taken from age_std_used, not hardcoded, so
  # the sentence cannot assert standardization happened on a path where it
  # did not (or vice versa). The "P for trend" wording matches the field's
  # conventional idiom (acceptance report finding: the phrase appeared 0
  # times anywhere in the module); the raw model-scale coefficient
  # (log-odds for a binary outcome) is deliberately NOT printed here
  # unlabeled (acceptance report finding on scale disclosure) -- it remains
  # available, scale clearly noted, in *_effect_table.csv.
  p1 <- sprintf(paste0(
    "The %s %s of %s %s from %.1f%s (%s CI %s) in %s to %.1f%s (%s CI %s) in %s (%s). ",
    "The omnibus test for any difference among the %d cycles was %s."),
    if (age_std_used) "age-standardized" else "crude weighted",
    .outcome_word(outcome_type), outcome_label, dir_first_last,
    first$std_est * mult, unit, ci_pct, fmt_ci(first$std_lo * mult, first$std_hi * mult, digits = 1), first$cycle,
    last$std_est * mult, unit, ci_pct, fmt_ci(last$std_lo * mult, last$std_hi * mult, digits = 1), last$cycle,
    fmt_p(tt$linear$p, style = "full", prefix = "P for trend"),
    tt$k, .pfmt2(tt$omnibus$p))

  # BUGFIX (tests/audit-findings.md M3): the quadratic (curvature) term from
  # the orthogonal-polynomial decomposition used to be fit and then
  # discarded -- Methods described "an orthogonal-polynomial decomposition"
  # whose result never reached any output. Report it here.
  p1b <- if (!is.null(tt$poly_quad) && is.finite(tt$poly_quad$p)) {
    sig <- tt$poly_quad$p < alpha
    sprintf("A quadratic (curvature) term beyond the linear trend was %s (%s), %s.",
           if (sig) "statistically significant" else "not statistically significant",
           .pfmt2(tt$poly_quad$p),
           if (sig) "consistent with a pattern that deviates from a straight line" else "consistent with no detectable deviation from a straight-line trend beyond what the linear term already captures")
  } else NULL

  p2 <- if (isTRUE(tt$discordant)) {
    paste0(
      "The linear trend term alone was not statistically significant (", fmt_p(tt$linear$p, prefix = "P for trend"), "), but the ",
      "omnibus test across cycles was (", .pfmt2(tt$omnibus$p), "), indicating a real, non-monotonic pattern ",
      "that a single-slope summary would miss; see the joinpoint segmentation below for where the direction changed.")
  } else NULL

  p3 <- if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
    use_log <- isTRUE(jp$use_log)
    # BUGFIX (tests/audit-findings.md B8/M8): a segment's apc/apc_lo/apc_hi
    # are a genuine percent change only on the log-scale path; on the raw-
    # scale fallback they are the outcome's own units per year and must
    # not carry a "%" sign (evidence: draft previously printed "the APC
    # was %.2f%% per year" even on the raw-scale path).
    seg_txt <- vapply(seq_len(nrow(jp$segments)), function(i) {
      s <- jp$segments[i, ]
      if (use_log) {
        sprintf("from %.1f to %.1f, the APC was %.2f%% per year (%s CI %s; %s)",
                s$year_start, s$year_end, s$apc, ci_pct, fmt_ci(s$apc_lo, s$apc_hi, digits = 2), .pfmt2(s$p_value))
      } else {
        sprintf("from %.1f to %.1f, the trend was %.3g units per year, not a percent change (%s CI %s; %s)",
                s$year_start, s$year_end, s$apc, ci_pct, fmt_ci(s$apc_lo, s$apc_hi, digits = 3), .pfmt2(s$p_value))
      }
    }, character(1))
    bp_txt <- oxford(sprintf("%.1f", jp$breakpoints$year))
    aapc_use <- if (identical(aapc_primary, "muggeo")) jp$aapc_muggeo else jp$aapc_clegg
    aapc_other <- if (identical(aapc_primary, "muggeo")) jp$aapc_clegg else jp$aapc_muggeo
    aapc_word <- if (use_log) "average annual percent change (AAPC)" else "average annual change (AAC, raw units per year, not a percent)"
    aapc_cell <- function(v) if (use_log) sprintf("%.2f%% per year", v) else sprintf("%.3g units per year", v)
    aapc_digits <- if (use_log) 2 else 3
    sprintf(paste0(
      "Joinpoint analysis identified %s at %s. %s. The overall %s across the study period was ",
      "%s (%s CI %s; %s formula); the alternative variance formula gave %s (%s CI %s; %s formula) -- ",
      "both point estimates agree, and the confidence intervals differ because the two formulas make ",
      "different assumptions about joinpoint-location uncertainty (see Methods)."),
      .plural(jp$n_breaks, "joinpoint"), bp_txt, .ucfirst_local(paste(seg_txt, collapse = "; ")),
      aapc_word,
      aapc_cell(aapc_use$estimate), ci_pct, fmt_ci(aapc_use$ci_low, aapc_use$ci_high, digits = aapc_digits),
      if (identical(aapc_primary, "muggeo")) "Muggeo joint delta-method" else "Clegg et al. 2009",
      aapc_cell(aapc_other$estimate), ci_pct, fmt_ci(aapc_other$ci_low, aapc_other$ci_high, digits = aapc_digits),
      if (identical(aapc_primary, "muggeo")) "Clegg et al. 2009" else "Muggeo joint delta-method")
  } else {
    sprintf("No joinpoint segmentation was performed (%s); the single linear trend above is the only trend estimate available.",
           jp$reason %||% "insufficient cycles")
  }

  paste(c(p1, p1b, p2, p3), collapse = "\n\n")
}

# Compact markdown rendering of astab for the draft (Cycle | Crude, % (CI) |
# Age-standardized, % (CI) | with P for trend as a footnote, since markdown
# has no merged/spanning cell to carry one series-level P down every row).
# Replaces a raw print(astab) dump, which mixed internal diagnostic columns
# (SE, n_age_groups_used, renormalized) into the reader-facing draft at
# unlabeled 7-decimal precision with no P-for-trend anywhere (acceptance
# report finding). Full-precision numbers, including the diagnostic
# columns, remain available in *_age_std_table.csv.
cycle_table_md <- function(astab, outcome_type, tt, alpha, age_std_used) {
  pct <- outcome_type == "binary"
  mult <- if (pct) 100 else 1
  cell <- function(est, lo, hi) sprintf("%.1f (%s)", est * mult, fmt_ci(lo * mult, hi * mult, digits = 1))
  crude_cells <- mapply(cell, astab$crude_est, astab$crude_lo, astab$crude_hi)
  ci_pct <- .ci_pct_label(alpha)
  hdr_crude <- if (pct) sprintf("Crude, %% (%s CI)", ci_pct) else sprintf("Crude (%s CI)", ci_pct)
  if (age_std_used) {
    std_cells <- mapply(cell, astab$std_est, astab$std_lo, astab$std_hi)
    hdr_std <- if (pct) sprintf("Age-standardized, %% (%s CI)", ci_pct) else sprintf("Age-standardized (%s CI)", ci_pct)
    header <- sprintf("| Cycle | %s | %s |", hdr_crude, hdr_std)
    sep    <- "|---|---|---|"
    rows   <- sprintf("| %s | %s | %s |", astab$cycle, crude_cells, std_cells)
  } else {
    header <- sprintf("| Cycle | %s |", hdr_crude)
    sep    <- "|---|---|"
    rows   <- sprintf("| %s | %s |", astab$cycle, crude_cells)
  }
  footnote <- sprintf("%s; omnibus test across %d cycles %s.",
                      fmt_p(tt$linear$p, style = "full", prefix = "P for trend (linear)"),
                      tt$k, .pfmt2(tt$omnibus$p))
  c(header, sep, rows, "", footnote)
}

# ------------------------------------------------------------ figure legend --
legend_en <- function(outcome_label, cycles, std_pop_source, age_std_used, jp,
                      alpha = 0.05, age_std_info = NULL) {
  ci_pct <- .ci_pct_label(alpha)
  pop_txt <- if (age_std_used) {
    if (isTRUE(age_std_info$renormalized)) {
      sprintf(" (2000 U.S. standard population, restricted and renormalized to the %d age groups present in these data, of %d total)",
             age_std_info$n_used %||% NA_integer_, age_std_info$n_total %||% 19L)
    } else {
      sprintf(" (%s)", STD_POP_SOURCE_SHORT)
    }
  } else ""
  jp_txt <- if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
    verb <- if (jp$n_breaks == 1) "marks" else "mark"
    sprintf(paste0(
      "The red line shows the fitted %s, with the number of joinpoints selected by BIC; ",
      "%s %s the estimated %s, with the %s confidence interval shown as the horizontal ",
      "bar below each, where estimable."),
      .plural(jp$n_breaks + 1L, "segment"),
      .plural(jp$n_breaks, "dashed vertical line"), verb,
      .plural(jp$n_breaks, "joinpoint"), ci_pct)
  } else "No joinpoint segments are shown; too few cycles were available for segmentation, or none was selected."
  sprintf(paste0(
    "**Figure.** Temporal trend in %s, %s to %s. Points and error bars show cycle-specific %s ",
    "with %s confidence intervals%s. %s"),
    outcome_label, cycles[1], cycles[length(cycles)],
    if (age_std_used) "age-standardized estimates (direct method)" else "crude weighted estimates",
    ci_pct, pop_txt, jp_txt)
}

# Dedicated legend for the --strata-var side-by-side figure. Previously
# there was no separate caption for this figure at all (acceptance report
# finding: nothing in the draft named the stratification variable), so a
# reader had no way to know trend_trend_stratified.png even existed, let
# alone how its panels were built or whether any statistical test backed a
# between-panel difference.
legend_stratified_en <- function(outcome_label, strata_var, strata_levels, age_std_used,
                                 std_pop_source, panel_jp, alpha = 0.05, age_std_info = NULL) {
  ci_pct <- .ci_pct_label(alpha)
  pop_txt <- if (age_std_used) {
    if (isTRUE(age_std_info$renormalized)) {
      sprintf(" (2000 U.S. standard population, restricted and renormalized to the %d age groups present in these data)", age_std_info$n_used %||% NA_integer_)
    } else sprintf(" (%s)", STD_POP_SOURCE_SHORT)
  } else ""
  any_jp <- any(vapply(panel_jp, function(j) isTRUE(j$applicable) && (j$n_breaks %||% 0L) > 0, logical(1)))
  jp_txt <- if (any_jp) {
    sprintf(paste0(
      "Where a panel shows a red joinpoint line, that segmentation was fit independently within that ",
      "%s level (BIC-selected number of joinpoints); joinpoint segmentation was not necessarily ",
      "performed for every panel -- see the per-stratum joinpoint segment table and the console log ",
      "for which levels had too few cycles or no BIC-selected joinpoint. No formal statistical test of ",
      "whether the trend differs BETWEEN levels of %s was performed; this figure is descriptive."),
      strata_var, strata_var)
  } else {
    sprintf(paste0(
      "No joinpoint segments are shown for any panel (too few cycles within each %s level, or none was ",
      "selected). No formal statistical test of whether the trend differs between levels of %s was ",
      "performed; this figure is descriptive."), strata_var, strata_var)
  }
  sprintf(paste0(
    "**Figure.** Temporal trend in %s, stratified by %s (%s). Each panel shows cycle-specific %s ",
    "with %s confidence intervals%s, computed (and, where applicable, joinpoint-segmented) separately ",
    "within that panel's %s level; panels share a common y-axis for direct visual comparison. %s"),
    outcome_label, strata_var, oxford(as.character(strata_levels)),
    if (age_std_used) "age-standardized estimates (direct method)" else "crude weighted estimates",
    ci_pct, pop_txt, strata_var, jp_txt)
}

# ------------------------------------------------------------ Chinese (brief) --
methods_cn <- function(tt, cycles, outcome, age_std_used, jp, weighted) {
  paste0(
    sprintf("\u672c\u7814\u7a76\u7eb3\u5165 %d \u4e2a\u8fde\u7eed\u8c03\u67e5\u5468\u671f\uff08%s \u81f3 %s\uff09\uff0c\u4f30\u8ba1 %s \u7684\u65f6\u95f4\u8d8b\u52bf\u3002",
            length(cycles), cycles[1], cycles[length(cycles)], outcome),
    if (weighted) "\u6240\u6709\u4f30\u8ba1\u5747\u7eb3\u5165\u590d\u6742\u62bd\u6837\u8bbe\u8ba1\uff08\u6743\u91cd\u3001\u5206\u5c42\u3001PSU\uff09\uff0c\u591a\u5468\u671f\u5408\u5e76\u91c7\u7528\u4e0e\u5468\u671f\u8de8\u5ea6\u6210\u6bd4\u4f8b\u7684\u5408\u5e76\u7cfb\u6570\u3002" else "\u672c\u6b21\u5206\u6790\u672a\u52a0\u6743\u3002",
    if (age_std_used) "\u5404\u5468\u671f\u4f30\u8ba1\u91c7\u7528\u76f4\u63a5\u6cd5\u6309\u6807\u51c6\u4eba\u53e3\u8fdb\u884c\u5e74\u9f84\u6807\u5316\u3002" else "\u5404\u5468\u671f\u62a5\u544a\u7684\u662f\u672a\u6807\u5316\u7684\u52a0\u6743\u4f30\u8ba1\u3002",
    sprintf("\u8d8b\u52bf\u68c0\u9a8c\u540c\u65f6\u7ed9\u51fa\u7ebf\u6027\u8d8b\u52bf\u9879\uff081 \u81ea\u7531\u5ea6\uff09\u4e0e\u65e0\u5e8f\u56e0\u5b50\u7684 omnibus \u68c0\u9a8c\uff08%d \u81ea\u7531\u5ea6\uff0c\u8bbe\u8ba1\u57fa Wald \u68c0\u9a8c\uff09\u3002", tt$k - 1),
    if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
      "\u5bf9\u5e74\u9f84\u6807\u5316\u540e\u7684\u5468\u671f\u5e8f\u5217\u8fdb\u884c joinpoint \u5206\u6bb5\u56de\u5f52\uff08segmented \u5305\uff0cBIC \u9009\u65ad\u70b9\u6570\uff09\uff0c\u5e76\u6309 Clegg 2009 \u4e0e segmented::aapc() \u4e24\u5957\u516c\u5f0f\u5206\u522b\u7ed9\u51fa AAPC \u53ca\u5176\u7f6e\u4fe1\u533a\u95f4\u3002"
    } else "\u7531\u4e8e\u5468\u671f\u6570\u4e0d\u8db3\u6216\u672a\u8bc6\u522b\u5230\u65ad\u70b9\uff0c\u672a\u8fdb\u884c joinpoint \u5206\u6bb5\uff0c\u4ec5\u62a5\u544a\u7ebf\u6027\u8d8b\u52bf\u3002")
}

results_cn <- function(astab, tt, jp, outcome, age_std_used,
                       aapc_primary = "clegg", alpha = 0.05) {
  n_cyc <- nrow(astab)
  first <- astab[1, ]; last <- astab[n_cyc, ]
  dir_word <- if (last$std_est > first$std_est) "\u4e0a\u5347" else if (last$std_est < first$std_est) "\u4e0b\u964d" else "\u65e0\u660e\u663e\u53d8\u5316"
  estimate_name <- if (isTRUE(age_std_used)) "\u5e74\u9f84\u6807\u51c6\u5316\u4f30\u8ba1" else "\u7c97\u4f30\u8ba1"
  base <- sprintf("%s\u7684%s\u4ece %s \u5468\u671f\u7684 %.3f \u53d8\u4e3a %s \u5468\u671f\u7684 %.3f\uff0c\u603b\u4f53\u5448%s\u8d8b\u52bf\uff08\u7ebf\u6027\u8d8b\u52bf %s\uff1b%d \u81ea\u7531\u5ea6 omnibus \u68c0\u9a8c %s\uff09\u3002",
                  outcome, estimate_name, first$cycle, first$std_est, last$cycle, last$std_est, dir_word,
                  .pfmt2(tt$linear$p), tt$k - 1, .pfmt2(tt$omnibus$p))
  jp_txt <- if (isTRUE(jp$applicable) && jp$n_breaks > 0) {
    use_log <- isTRUE(jp$use_log)
    primary <- if (identical(aapc_primary, "muggeo")) jp$aapc_muggeo else jp$aapc_clegg
    alternative <- if (identical(aapc_primary, "muggeo")) jp$aapc_clegg else jp$aapc_muggeo
    primary_name <- if (identical(aapc_primary, "muggeo")) "Muggeo joint delta-method" else "Clegg 2009"
    alternative_name <- if (identical(aapc_primary, "muggeo")) "Clegg 2009" else "Muggeo joint delta-method"
    metric_name <- if (use_log) "AAPC" else "AAC\uff08\u539f\u59cb\u5355\u4f4d/\u5e74\uff0c\u975e\u767e\u5206\u6bd4\uff09"
    value_cell <- function(v) if (use_log) sprintf("%.2f%%/\u5e74", v) else sprintf("%.3g \u5355\u4f4d/\u5e74", v)
    digits <- if (use_log) 2 else 3
    sprintf(paste0(
      "joinpoint \u5206\u6790\u8bc6\u522b\u5230 %d \u4e2a\u65ad\u70b9\uff0c\u5e74\u4efd\u5206\u522b\u4e3a %s\uff1b",
      "\u5168\u7814\u7a76\u671f\u7684%s\u4e3a %s\uff08%s CI %s\uff1b%s \u516c\u5f0f\uff09\uff0c",
      "\u5907\u9009\u65b9\u5dee\u516c\u5f0f\u7ed9\u51fa %s\uff08%s CI %s\uff1b%s \u516c\u5f0f\uff09\u3002"),
      jp$n_breaks, paste(sprintf("%.1f", jp$breakpoints$year), collapse = "\u3001"),
      metric_name, value_cell(primary$estimate), .ci_pct_label(alpha),
      fmt_ci(primary$ci_low, primary$ci_high, digits = digits), primary_name,
      value_cell(alternative$estimate), .ci_pct_label(alpha),
      fmt_ci(alternative$ci_low, alternative$ci_high, digits = digits), alternative_name)
  } else "\u672a\u8fdb\u884c joinpoint \u5206\u6bb5\u3002"
  paste(base, jp_txt)
}

# Machine-check the reporting contract that once diverged from the English
# Results section (tests/audit-findings.md M6).  This deliberately checks the
# rendered text, rather than merely re-checking the inputs, so TR-15 will fire
# if a future template edit drops or hardcodes one of the required labels.
cn_results_contract_errors <- function(text, tt, jp, age_std_used,
                                       aapc_primary = "clegg", alpha = 0.05) {
  errors <- character()
  if (length(text) != 1L || is.na(text) || !nzchar(text)) {
    return("missing_results_text")
  }

  df_token <- sprintf("%d \u81ea\u7531\u5ea6", tt$k - 1L)
  if (!grepl(df_token, text, fixed = TRUE)) errors <- c(errors, "omnibus_df")

  estimate_token <- if (isTRUE(age_std_used)) "\u5e74\u9f84\u6807\u51c6\u5316\u4f30\u8ba1" else "\u7c97\u4f30\u8ba1"
  if (!grepl(estimate_token, text, fixed = TRUE)) errors <- c(errors, "estimate_scale")

  jp_active <- !is.null(jp) && isTRUE(jp$applicable) && isTRUE(jp$n_breaks > 0)
  if (jp_active) {
    clegg <- "Clegg 2009"
    muggeo <- "Muggeo joint delta-method"
    clegg_pos <- regexpr(clegg, text, fixed = TRUE)[1]
    muggeo_pos <- regexpr(muggeo, text, fixed = TRUE)[1]
    if (clegg_pos < 1L || muggeo_pos < 1L) {
      errors <- c(errors, "dual_aapc_formulas")
    } else {
      primary_pos <- if (identical(aapc_primary, "muggeo")) muggeo_pos else clegg_pos
      alternative_pos <- if (identical(aapc_primary, "muggeo")) clegg_pos else muggeo_pos
      if (primary_pos >= alternative_pos) errors <- c(errors, "aapc_primary_order")
    }

    ci_token <- paste(.ci_pct_label(alpha), "CI")
    if (!grepl(ci_token, text, fixed = TRUE)) errors <- c(errors, "ci_level")

    if (isTRUE(jp$use_log)) {
      if (!grepl("AAPC", text, fixed = TRUE)) errors <- c(errors, "aapc_metric")
    } else if (!grepl("AAC", text, fixed = TRUE) ||
               !grepl("\u539f\u59cb\u5355\u4f4d/\u5e74", text, fixed = TRUE)) {
      errors <- c(errors, "raw_scale_metric")
    }
  }

  unique(errors)
}
