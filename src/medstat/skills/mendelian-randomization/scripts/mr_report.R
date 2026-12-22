# mr_report.R -- pooled effect table, diagnostics table, IV-assumption
# statements, QC guardrails, and the STROBE-MR-informed Methods/Results
# draft. ASCII only on purpose (see mr_core.R).
#
# Requires _shared/scripts/effect_table.R and report_engine.R to already be
# source()'d by the caller (run_mr.R does this once, up front), the same
# convention assoc-workflow's assoc_report.R follows.

# -------------------------------------------------------- pooled table -----

# mr_pooled_effect_table(): the four-estimator effect table (IVW/MR-Egger/
# weighted median/weighted mode), in effect_table.R's canonical schema so it
# renders through render_md.R/render_docx.R like every other skill's table.
# effect_scale = "beta" reports the natural-log/linear scale every method
# above is fit on; "OR" exponentiates estimate and CI (appropriate when the
# outcome GWAS beta is a log-odds ratio).
mr_pooled_effect_table <- function(fits, exposure_label, effect_scale = "beta", alpha = 0.05) {
  et <- new_effect_table()
  order <- c("IVW", "MR-Egger", "Weighted median", "Weighted mode")
  # D11 fix: `term` is the estimator name, not the exposure label -- the
  # reader-facing renderer drops analysis_id, so with term = exposure_label
  # all four Table 1 rows were indistinguishable. analysis_id is kept for
  # machine readers.
  for (nm in order) {
    f <- fits[[nm]]
    if (is.null(f)) next
    beta <- f$beta; se <- f$se
    if (is.na(beta) || is.na(se)) {
      et <- add_effect_rows(et, term = nm, analysis_id = nm,
                            effect_type = if (identical(effect_scale, "OR")) "OR" else "beta",
                            estimate = NA_real_, n_unweighted = f$n_snp %||% NA_integer_,
                            weighted = FALSE, notes = f$note %||% "Not estimable with the supplied instruments.")
      next
    }
    # MR-Egger: t(n-2) critical value, matching its t-based P (D-b1); others: normal.
    z <- mr_ci_crit(f, alpha)
    lo <- beta - z * se; hi <- beta + z * se
    if (identical(effect_scale, "OR")) {
      est_disp <- exp(beta); lo_disp <- exp(lo); hi_disp <- exp(hi)
    } else {
      est_disp <- beta; lo_disp <- lo; hi_disp <- hi
    }
    et <- add_effect_rows(et, term = nm, analysis_id = nm,
                          effect_type = if (identical(effect_scale, "OR")) "OR" else "beta",
                          estimate = est_disp, ci_low = lo_disp, ci_high = hi_disp,
                          ci_level = 1 - alpha, p_value = f$p_value,
                          n_unweighted = f$n_snp, weighted = FALSE,
                          test_name = switch(nm, "IVW" = "ivw_fit", "MR-Egger" = "mr_egger_fit",
                                             "Weighted median" = "weighted_median_fit", "weighted_mode_fit"))
  }
  et
}

# ------------------------------------------------------- diagnostics table --

# mr_diagnostics_table(): F-statistics, Cochran's Q heterogeneity, the
# MR-Egger intercept pleiotropy test, and the Steiger directionality test
# (when computed) -- ONE row per diagnostic, tidy, so it renders through
# render_md_table() like any other data.frame (this is not an effect_table.R
# object; these are not all on the same estimator scale as a beta/OR row,
# which is exactly why effect_table.R's schema does not try to hold them).
#
# Columns are pre-formatted, display-ready character strings (Title Case
# headers, P values through render_md.R::format_p() at this suite's
# "generic" table style -- the same style Table 1 renders at) rather than
# raw numerics -- render_md_table() does not round or reinterpret numbers,
# it only lays out whatever character cells it is handed, so a mixed-
# precision numeric column here (e.g. a 2-decimal F-statistic next to a
# 4-decimal Steiger R2 difference) previously printed with every value
# padded to the WIDEST column's decimal count ("88.82000") once the whole
# column round-tripped through data.frame printing; pre-formatting each row
# independently avoids that.
mr_diagnostics_table <- function(fstats, ivw, egger, steiger, f_threshold = 10) {
  rows <- list(
    data.frame(Diagnostic = "Instrument strength (mean F-statistic)",
               Value = sprintf("%.2f", mean(fstats$f_statistic)),
               Detail = sprintf("min F = %.2f; %d/%d instrument(s) F < %g", min(fstats$f_statistic),
                                sum(fstats$weak), nrow(fstats), f_threshold),
               P = NA_character_, stringsAsFactors = FALSE),
    data.frame(Diagnostic = "Heterogeneity (Cochran's Q, IVW)",
               Value = sprintf("%.2f", ivw$Q),
               Detail = sprintf("df = %d; I^2 = %.1f%%", ivw$Q_df, ivw$I2),
               P = format_p(ivw$Q_p, style = "generic"), stringsAsFactors = FALSE))
  if (!is.na(egger$intercept)) {
    rows[[length(rows) + 1]] <- data.frame(
      Diagnostic = "Directional pleiotropy (MR-Egger intercept)",
      Value = sprintf("%.4g", egger$intercept),
      Detail = sprintf("SE = %.4g", egger$se_intercept),
      P = format_p(egger$p_intercept, style = "generic"), stringsAsFactors = FALSE)
  } else {
    rows[[length(rows) + 1]] <- data.frame(
      Diagnostic = "Directional pleiotropy (MR-Egger intercept)", Value = NA_character_,
      Detail = egger$note %||% "Not estimable.", P = NA_character_, stringsAsFactors = FALSE)
  }
  if (isTRUE(steiger$computed)) {
    rows[[length(rows) + 1]] <- data.frame(
      # "F-statistic-based approximation": this test is NOT a byte-for-byte
      # port of TwoSampleMR::mr_steiger() -- see references/troubleshooting.md
      # and references/reporting-templates.md's closing section for the exact
      # caveat wording; the difference must not be silently dropped from the
      # one table a reader is most likely to cite this test from.
      Diagnostic = "Steiger directionality test (F-statistic-based approximation)",
      Value = sprintf("%.4f", steiger$r2_exposure - steiger$r2_outcome),
      Detail = sprintf("R2_exposure=%.4f, R2_outcome=%.4f, direction %s the assumed exposure -> outcome path",
                       steiger$r2_exposure, steiger$r2_outcome,
                       if (isTRUE(steiger$correct_direction)) "supports" else "does NOT support"),
      P = format_p(steiger$p_value, style = "generic"), stringsAsFactors = FALSE)
  } else {
    rows[[length(rows) + 1]] <- data.frame(
      Diagnostic = "Steiger directionality test", Value = NA_character_,
      Detail = steiger$reason, P = NA_character_, stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

# --------------------------------------------------------- IV assumptions --

# iv_assumption_statements(): the three standard instrumental-variable
# assumption statements every MR paper states, each followed by the specific
# evidence this run actually produced for or against it -- never a bare
# textbook definition with no numbers attached, and never a claim the run
# did not test (e.g. assumption 2 cannot be verified from summary data
# alone, and the text says so instead of implying it was).
iv_assumption_statements <- function(fstats, egger, ivw, steiger, n_snp, f_threshold = 10) {
  a1 <- sprintf(paste(
    "(i) Relevance: the genetic instruments are robustly associated with the exposure.",
    "Evidence: mean F-statistic = %.2f across %d instrument(s) (F < %g conventionally flags a weak",
    "instrument; %d instrument(s) fell below this threshold here)."),
    mean(fstats$f_statistic), n_snp, f_threshold, sum(fstats$weak))

  a2 <- paste(
    "(ii) Independence: the genetic instruments are not associated with any confounder of the",
    "exposure-outcome association. This assumption is not testable from the summary-level",
    "association statistics used here and rests on the instrument-selection process (e.g. a",
    "genome-wide-significant, LD-clumped SNP set from a GWAS of the exposure) rather than on any",
    "number this run computed; it should be justified qualitatively with reference to the source GWAS.")

  # Cochran's Q reading is deliberately ONE-DIRECTIONAL: a significant Q is
  # consistent with (not proof of) some instruments being invalid, but a
  # NON-significant Q is not evidence against invalid instruments -- balanced
  # pleiotropy (invalid instruments whose pleiotropic effects cancel out)
  # produces no detectable heterogeneity at all. references/
  # reporting-templates.md states this same one-directional reading; a
  # round-2 acceptance finding caught this sentence using an is/is-not
  # toggle that treated a non-significant Q as if it were evidence FOR valid
  # instruments, which is not a defensible inference.
  q_clause <- if (!is.na(ivw$Q_p) && ivw$Q_p < 0.05) {
    sprintf("Cochran's Q indicated significant heterogeneity across instrument-specific estimates (Q=%.2f, df=%d, %s), which is consistent with some instruments being invalid",
           ivw$Q, ivw$Q_df, fmt_p(ivw$Q_p))
  } else {
    sprintf("Cochran's Q did not indicate significant heterogeneity across instrument-specific estimates (Q=%.2f, df=%d, %s), which does not exclude invalid instruments whose pleiotropic effects are balanced (no heterogeneity is exactly what balanced pleiotropy produces)",
           ivw$Q, ivw$Q_df, fmt_p(ivw$Q_p))
  }
  a3 <- if (is.na(egger$intercept)) {
    sprintf(paste(
      "(iii) Exclusion restriction: the genetic instruments affect the outcome only through the",
      "exposure (no horizontal pleiotropy). The MR-Egger intercept test, this run's primary",
      "quantitative check of this assumption, could not be estimated (fewer than 3 instruments).",
      "%s."), q_clause)
  } else {
    sprintf(paste(
      "(iii) Exclusion restriction: the genetic instruments affect the outcome only through the",
      "exposure (no horizontal pleiotropy). Evidence: the MR-Egger intercept test%s (intercept =",
      "%.4g, %s), and %s."),
      if (egger$p_intercept < 0.05) " suggested directional pleiotropy" else " did not indicate directional pleiotropy",
      egger$intercept, fmt_p(egger$p_intercept), q_clause)
  }
  list(relevance = a1, independence = a2, exclusion_restriction = a3)
}

# ------------------------------------------------------------------- QC -----

# mr_qc(): a small, MR-specific guardrail set (not the 17-rule AW-* system --
# a different analysis object with different failure modes). MR-01 (weak
# instruments) is the only rule that withholds the draft by default, because
# it is the one failure mode the field treats as invalidating the whole
# analysis rather than a caveat to state (Burgess & Thompson 2011 and every
# STROBE-MR-aligned journal checklist since).
mr_qc <- function(fstats, egger, ivw, n_snp, steiger, f_threshold = 10) {
  checks <- list()
  add <- function(id, severity, blocking, triggered, message) {
    checks[[length(checks) + 1]] <<- data.frame(id = id, severity = severity, blocking = blocking,
                                                triggered = triggered, message = message, stringsAsFactors = FALSE)
  }
  weak_mean <- mean(fstats$f_statistic) < f_threshold
  # Two-sample weak-instrument bias is toward the NULL (worsening with
  # exposure/outcome sample overlap, Burgess, Davies & Thompson 2016), not
  # toward the confounded observational estimate -- that is the one-sample-MR
  # bias direction, a different design this module does not implement. See
  # references/iv-benchmarks.md (which already stated this correctly) and
  # SKILL.md's "The one thing to internalise" section.
  add("MR-01", "high", TRUE, weak_mean,
     if (weak_mean) sprintf("[TRIGGERED] MR-01: mean F-statistic (%.2f) is below the weak-instrument threshold of %g -- weak-instrument bias in this two-sample design (assuming no exposure/outcome sample overlap) is toward the null; overlap shifts that bias toward the confounded observational estimate in proportion to its degree (Burgess, Davies & Thompson 2016); see references/iv-benchmarks.md.", mean(fstats$f_statistic), f_threshold)
     else sprintf("[pass] MR-01: mean F-statistic (%.2f) is at or above the weak-instrument threshold of %g.", mean(fstats$f_statistic), f_threshold))

  few <- n_snp < 3
  add("MR-02", "high", FALSE, few,
     if (few) sprintf("[TRIGGERED] MR-02: only %d instrument(s) supplied -- MR-Egger's intercept/slope are not estimable (need >=3), and the weighted median/mode's robustness-to-invalid-instruments property has little power with this few SNPs.", n_snp)
     else "[pass] MR-02: 3 or more instruments were supplied.")

  het <- !is.na(ivw$Q_p) && ivw$Q_p < 0.05
  add("MR-03", "moderate", FALSE, het,
     if (het) sprintf("[TRIGGERED] MR-03: Cochran's Q indicates heterogeneity across instrument-specific estimates (Q=%.2f, df=%d, %s) -- consistent with some instruments being invalid; the multiplicative random-effects IVW SE used here already inflates for this, but MR-Egger/weighted-median/weighted-mode should be read alongside IVW, not instead of it.", ivw$Q, ivw$Q_df, fmt_p(ivw$Q_p))
     else "[pass] MR-03: no evidence of heterogeneity across instrument-specific estimates (Cochran's Q P >= .05).")

  pleio <- !is.na(egger$p_intercept) && egger$p_intercept < 0.05
  add("MR-04", "high", FALSE, pleio,
     if (pleio) sprintf("[TRIGGERED] MR-04: the MR-Egger intercept differs from zero (%s), suggesting average directional (horizontal) pleiotropy across instruments -- the IVW estimate may be biased; MR-Egger's slope is the more robust point estimate under the InSIDE assumption, at the cost of statistical power.", fmt_p(egger$p_intercept))
     else if (is.na(egger$p_intercept)) "[pass] MR-04: not evaluable (MR-Egger intercept not estimable)."
     else "[pass] MR-04: MR-Egger intercept does not differ from zero (P >= .05); no evidence of average directional pleiotropy from this test.")

  # `triggered` previously only tracked steiger_missing, so a computed-but-
  # wrong-direction Steiger result (the message text's own second branch)
  # never set triggered = TRUE -- the human-readable qc/*_qc.md said
  # "[TRIGGERED]" while the machine-readable qc/*_qc.csv and results.json's
  # qc_triggered count both silently disagreed (round-2 acceptance finding).
  # Severity is bumped to "high" specifically for the reverse-causation case
  # (it inverts the causal claim the whole draft rests on); the plain
  # "not computed" case stays "low" (an assumption stated, not contradicted).
  steiger_missing <- !isTRUE(steiger$computed)
  steiger_wrong_direction <- isTRUE(steiger$computed) && !isTRUE(steiger$correct_direction)
  mr05_triggered <- steiger_missing || steiger_wrong_direction
  mr05_severity <- if (steiger_wrong_direction) "high" else "low"
  add("MR-05", mr05_severity, FALSE, mr05_triggered,
     if (steiger_missing) sprintf("[TRIGGERED] MR-05: Steiger directionality test not computed (%s) -- causal direction (exposure -> outcome, not the reverse) is assumed, not verified, in this run.", steiger$reason)
     else if (steiger_wrong_direction) sprintf("[TRIGGERED] MR-05: the Steiger test suggests the instruments explain MORE variance in the outcome than in the exposure (R2_out=%.4f > R2_exp=%.4f) -- reverse causation or outcome-driven instrument selection should be considered.", steiger$r2_outcome, steiger$r2_exposure)
     else "[pass] MR-05: the Steiger test supports the assumed exposure -> outcome direction.")

  # references/iv-benchmarks.md: cross-estimator agreement is weaker evidence
  # with a small instrument set than with a large one. MR-02 only fires below
  # 3 instruments (the mechanical floor for MR-Egger's df); a 3-5 instrument
  # run passed MR-02 cleanly while the Results draft still claimed unqualified
  # corroboration -- MR-06 flags that gap explicitly (non-blocking: this is
  # an interpretation caveat, not an invalidating condition).
  low_n <- n_snp < 6
  add("MR-06", "low", FALSE, low_n,
     if (low_n) sprintf("[TRIGGERED] MR-06: only %d instrument(s) were used -- with this few, treat agreement across the sensitivity estimators (MR-Egger/weighted median/weighted mode) as weaker evidence than the same agreement would be with a larger instrument set (see references/iv-benchmarks.md).", n_snp)
     else "[pass] MR-06: 6 or more instruments were used; cross-estimator agreement is more informative at this instrument count.")

  do.call(rbind, checks)
}

qc_blocks_draft <- function(checks, force = FALSE) {
  any(checks$triggered & checks$blocking) && !isTRUE(force)
}

render_qc_md <- function(checks, force = FALSE) {
  lines <- c("# QC guardrail report (MR-01..MR-06)", "")
  if (any(checks$triggered & checks$blocking)) {
    lines <- c(lines, if (force)
      "**A blocking rule triggered but --force was given; the draft below was produced anyway (see provenance/).**"
      else "**A blocking rule triggered. The Methods/Results draft was withheld -- see below, or re-run with --force.**", "")
  }
  for (i in seq_len(nrow(checks))) lines <- c(lines, sprintf("- %s", checks$message[i]))
  lines
}

# ------------------------------------------------------------ draft text ----

# strobe_mr_methods(): STROBE-MR (Skrivankova et al. 2021)-aligned Methods
# paragraph. Numbers are filled from the actual run; nothing here is
# boilerplate with blanks left for the user to fill by hand.
mr_methods_en <- function(res) {
  fstats <- res$fstats; ivw <- res$fits[["IVW"]]; egger <- res$fits[["MR-Egger"]]
  p1 <- sprintf(paste(
    "Two-sample Mendelian randomization was performed using %d genetic instrument(s) for %s to",
    "estimate its causal effect on %s, following the STROBE-MR reporting guideline (Skrivankova et",
    "al. 2021). Instrument strength was assessed with the F-statistic (mean F = %.2f, minimum F =",
    "%.2f; F < %g conventionally indicates a weak instrument, %d/%d instrument(s) met that criterion",
    "here)."),
    res$n_snp, res$exposure_label, res$outcome_label,
    mean(fstats$f_statistic), min(fstats$f_statistic), res$f_threshold %||% 10, sum(fstats$weak), nrow(fstats))

  p2 <- sprintf(paste(
    "The primary analysis used the inverse-variance-weighted (IVW) method under a multiplicative",
    "random-effects model (dispersion parameter floored at 1). MR-Egger regression, the weighted",
    "median, and the weighted mode-based estimator were fitted as sensitivity analyses, each robust",
    "to a different pattern of instrument invalidity: MR-Egger allows every instrument to be",
    "pleiotropic provided the pleiotropic effect is independent of the instrument-exposure",
    "association (InSIDE assumption) and was fitted after the sign-orientation step of Bowden et al.",
    "(2015); the weighted median is consistent if at least 50%% of the analysis weight comes from",
    "valid instruments (Bowden et al. 2016); the weighted mode-based estimator is consistent under",
    "the zero modal pleiotropy assumption (ZEMPA), i.e. that the most common instrument-specific",
    "estimate is unbiased, using an adaptive (Silverman's-rule) kernel bandwidth (phi = %.2f) (Hartwig",
    "et al. 2017). The standard error of the weighted median was obtained from a %d-iteration",
    "parametric bootstrap that resampled both the exposure- and outcome-arm effect estimates; the",
    "standard error of the weighted mode was the median absolute deviation of %d parametric-bootstrap",
    "modes, each recomputed after redrawing every instrument's Wald ratio from a normal distribution",
    "with its first-order standard error (Hartwig et al. 2017); its P value and confidence interval",
    "use the normal distribution."), res$mode_phi, res$nboot, res$nboot)

  # STROBE-MR item 16 puts heterogeneity/pleiotropy RESULTS (Q, df, P, I^2,
  # Egger intercept/SE/P) under Results, not Methods -- this paragraph states
  # only the PROCEDURE (which tests were used), and mr_results_en() below
  # states the numbers. A round-2 acceptance finding caught this paragraph
  # reporting the numeric values here with nothing left for Results to say.
  p3 <- paste(
    "Heterogeneity across instrument-specific estimates was assessed with Cochran's Q.",
    "Directional (horizontal) pleiotropy was assessed with the MR-Egger intercept test.")

  # The caveat clause below is not optional prose polish -- SKILL.md, this
  # module's own references/troubleshooting.md and references/
  # reporting-templates.md all disclose that this is an F-statistic-based
  # approximation, not TwoSampleMR::mr_steiger() itself; the Methods
  # paragraph is exactly the sentence most likely to be copied verbatim into
  # a manuscript, so it is the one place this caveat cannot be silently
  # dropped.
  p4 <- if (isTRUE(res$steiger$computed)) sprintf(paste(
    "Causal direction was assessed with a Steiger directionality test, approximating each arm's",
    "variance explained from its own per-SNP F-statistic (the same underlying Fisher r-to-z logic",
    "Hemani et al. (2017) use, but not a byte-for-byte port of TwoSampleMR::mr_steiger(), which",
    "typically derives variance explained from allele frequencies instead), comparing the aggregate",
    "instrument-explained variance in the exposure (R2=%.4f, n=%d) against the outcome (R2=%.4f,",
    "n=%d; z=%.3f, %s)."),
    res$steiger$r2_exposure, res$steiger$n_exposure, res$steiger$r2_outcome, res$steiger$n_outcome,
    res$steiger$z, fmt_p(res$steiger$p_value)) else
    sprintf("A Steiger directionality test was not performed: %s", res$steiger$reason)

  # Note: the three IV-assumption statements (res$iv$...) are NOT repeated
  # here -- run_mr.R already renders them as their own bulleted section
  # immediately before "## Methods" in the draft, and duplicating the same
  # three sentences a second time as a Methods paragraph produced exactly
  # that: the same text twice in one draft, caught while eyeballing a real
  # run's output.
  # When harmonized=TRUE, state the full merge-and-drop cascade (STROBE-MR
  # expects this, and the drafted Methods previously said nothing about it at
  # all even though tables/*_harmonisation_log.csv had the numbers).
  # res[["harm"]] (NOT res$harm): with `$`, R's partial-name matching means
  # "harm" would silently resolve to the list element "harmonized" whenever
  # "harm" itself is absent -- and "harmonized" is a length-1 logical (TRUE),
  # so !is.null(res$harm) passed even with no harmonisation object attached,
  # and TRUE$n_input_exposure crashed downstream (round-2 acceptance
  # blocker). `[[` with a full, exact name has no such ambiguity.
  harm <- res[["harm"]]
  p5 <- if (isTRUE(res$harmonized) && !is.null(harm)) sprintf(paste(
      "This is a local-data analysis: instrument-exposure and instrument-outcome association",
      "statistics were harmonised from two separate exposure/outcome extract files by this run",
      "(%d exposure-file SNP(s), %d outcome-file SNP(s) -> %d merged on rsID -> %d retained as",
      "analysis instruments after dropping %d SNP(s) during harmonisation -- present in only one",
      "file, mismatched alleles, or an unresolved palindromic strand; see",
      "tables/*_harmonisation_log.csv for the name and reason behind every dropped SNP). No live",
      "database query was made or is available in this run (see references/troubleshooting.md)."),
      harm$n_input_exposure, harm$n_input_outcome, harm$n_merged, harm$n_kept,
      nrow(harm$dropped)) else
    sprintf(paste(
      "This is a local-data analysis: instrument-exposure and instrument-outcome association",
      "statistics were supplied directly (%s) rather than queried live from a GWAS-summary-statistics",
      "database (e.g. OpenGWAS); no such network query was made or is available in this run (see",
      "references/troubleshooting.md)."),
      if (isTRUE(res$harmonized)) "harmonised from two separate exposure/outcome extract files by this run" else "as a single pre-harmonised instrument file")

  paste(p1, p2, p3, p4, p5, sep = "\n\n")
}

.mr_fmt_num <- function(v, x, digits = NULL) {
  d <- if (!is.null(digits)) digits else smart_round_digits(x)
  sprintf("%.*f", d, v)
}

mr_results_en <- function(res) {
  ivw <- res$fits[["IVW"]]; egger <- res$fits[["MR-Egger"]]
  med <- res$fits[["Weighted median"]]; mode <- res$fits[["Weighted mode"]]
  z <- stats::qnorm(1 - res$alpha / 2)
  # effect_scale = "OR": Results prose must exponentiate and say "OR", the
  # same rule Table 1 (mr_pooled_effect_table()), the forest figure, and the
  # leave-one-out figure already follow -- previously only those three
  # respected --effect-scale and the prose stayed on the raw log-odds beta.
  scale_or <- identical(res$effect_scale, "OR")
  xf <- if (scale_or) exp else identity
  eff_word <- if (scale_or) "OR" else "beta"
  fmt1 <- function(f, lbl) {
    if (is.null(f) || is.na(f$beta)) return(sprintf("%s was not estimable (%s).", lbl, f$note %||% "insufficient instruments"))
    zf <- mr_ci_crit(f, res$alpha)  # MR-Egger uses t(n-2), same as its P (D-b1)
    lo <- f$beta - zf * f$se; hi <- f$beta + zf * f$se
    sprintf("%s %s = %s (%s CI %s), %s.", lbl, eff_word,
           .mr_fmt_num(xf(f$beta), xf(c(f$beta, lo, hi)), digits = 3),
           .ci_pct_txt(res$alpha), fmt_ci(xf(lo), xf(hi), digits = 3), fmt_p(f$p_value))
  }
  ivw_lo <- ivw$beta - z * ivw$se; ivw_hi <- ivw$beta + z * ivw$se
  r1 <- sprintf(paste("Using %d genetic instrument(s), the IVW estimate of the effect of %s on %s was",
                      "%s = %s (%s CI %s), %s."),
               res$n_snp, res$exposure_label, res$outcome_label, eff_word,
               .mr_fmt_num(xf(ivw$beta), xf(c(ivw$beta, ivw_lo, ivw_hi)), digits = 3),
               .ci_pct_txt(res$alpha), fmt_ci(xf(ivw_lo), xf(ivw_hi), digits = 3),
               fmt_p(ivw$p_value))
  r2 <- paste(fmt1(egger, "MR-Egger"), fmt1(med, "The weighted median"), fmt1(mode, "The weighted mode-based estimator"))

  # Heterogeneity/pleiotropy RESULTS (STROBE-MR item 16) live here, not in
  # Methods -- mr_methods_en() states only the procedure. A round-2
  # acceptance finding caught these numbers appearing only in Methods with
  # Results silent on Q/I^2/the Egger intercept entirely.
  het_word <- if (!is.na(ivw$Q_p) && ivw$Q_p < 0.05) "significant" else "no significant"
  r_het <- sprintf(paste(
    "Cochran's Q indicated %s heterogeneity across instrument-specific estimates (Q=%.2f, df=%d,",
    "%s, I^2=%.1f%%)."), het_word, ivw$Q, ivw$Q_df, fmt_p(ivw$Q_p), ivw$I2)
  r_pleio <- if (!is.na(egger$intercept)) {
    pleio_word <- if (egger$p_intercept < 0.05) "evidence of" else "no evidence of"
    sprintf(paste(
      "The MR-Egger intercept test indicated %s directional (horizontal) pleiotropy",
      "(intercept=%.4g, SE=%.4g, %s)."),
      pleio_word, egger$intercept, egger$se_intercept, fmt_p(egger$p_intercept))
  } else {
    "The MR-Egger intercept test for directional pleiotropy was not estimable (fewer than 3 instruments)."
  }
  r_diag <- paste(r_het, r_pleio)

  estimable <- Filter(Negate(is.null), list(egger, med, mode))
  estimable <- Filter(function(f) !is.na(f$beta), estimable)
  n_estimable <- length(estimable)
  n_agree <- sum(vapply(estimable, function(f) sign(f$beta) == sign(ivw$beta), logical(1)))
  # references/iv-benchmarks.md: with a small instrument set, agreement
  # across estimators is weaker evidence than the same agreement with a
  # larger set -- an unqualified "all agreed" sentence overclaims when n_snp
  # is small (matches MR-06's threshold in mr_qc()).
  low_n_caveat <- if (isTRUE(res$n_snp < 6)) " With this few instruments, treat this agreement as weaker evidence than the same finding would be with a larger instrument set." else ""
  r3 <- if (n_estimable == 0) {
    "No sensitivity estimator (MR-Egger/weighted median/weighted mode) was estimable with the supplied instruments; the IVW result above should not be read as corroborated."
  } else if (n_agree == n_estimable) {
    sprintf("All %d estimable sensitivity estimator(s) agreed in direction with the primary IVW effect.%s", n_estimable, low_n_caveat)
  } else {
    sprintf("%d of %d estimable sensitivity estimator(s) agreed in direction with the primary IVW effect; at least one reversed direction -- interpret the IVW result with caution.%s", n_agree, n_estimable, low_n_caveat)
  }
  paste(r1, r2, r_diag, r3, sep = "\n\n")
}

.ci_pct_txt <- function(alpha) sprintf("%d%%", round(100 * (1 - alpha)))

# mr_summary_cn(): a compact Chinese summary (key numbers only), not a full
# parallel translation of the English Methods/Results -- same convention
# assoc-workflow's methods_cn()/results_cn() follow (see that module's
# references/troubleshooting.md for why a full parallel translation is not
# attempted).
# Chinese text below is written as \uXXXX escapes rather than literal UTF-8
# bytes, per CONVENTIONS.md rule 2 (a GBK-locale R session on Windows can
# mangle literal non-ASCII source bytes; \uXXXX escapes are parsed by R's
# lexer before any locale-dependent byte interpretation happens, matching
# assoc-workflow/scripts/assoc_report.R's own methods_cn()/results_cn()).
mr_summary_cn <- function(res) {
  ivw <- res$fits[["IVW"]]; egger <- res$fits[["MR-Egger"]]
  fstats <- res$fstats
  z <- stats::qnorm(1 - res$alpha / 2)
  scale_or <- identical(res$effect_scale, "OR")
  xf <- if (scale_or) exp else identity
  lo <- ivw$beta - z * ivw$se; hi <- ivw$beta + z * ivw$se
  l1 <- sprintf("\u4e24\u6837\u672c\u5b5f\u5fb7\u5c14\u968f\u673a\u5316(MR)\u5206\u6790\uff1a%d \u4e2a\u5de5\u5177\u53d8\u91cf\uff0c\u66b4\u9732\u4e3a %s\uff0c\u7ed3\u5c40\u4e3a %s\u3002\u5e73\u5747 F \u7edf\u8ba1\u91cf = %.2f\uff08%d/%d \u4e2a\u5de5\u5177 F<%g\uff09\u3002",
                res$n_snp, res$exposure_label, res$outcome_label,
                mean(fstats$f_statistic), sum(fstats$weak), nrow(fstats), res$f_threshold %||% 10)
  l2 <- if (scale_or) {
    sprintf("\u4e3b\u5206\u6790 IVW: OR = %s\uff08%s CI %s\uff0c%s\uff09\u3002",
           .mr_fmt_num(xf(ivw$beta), xf(c(ivw$beta, lo, hi)), digits = 3), .ci_pct_txt(res$alpha),
           fmt_ci(xf(lo), xf(hi), digits = 3), fmt_p(ivw$p_value))
  } else {
    sprintf("\u4e3b\u5206\u6790 IVW: beta = %s\uff08%s CI %s\uff0c%s\uff09\u3002",
           .mr_fmt_num(ivw$beta, c(ivw$beta, lo, hi), digits = 3), .ci_pct_txt(res$alpha),
           fmt_ci(lo, hi, digits = 3), fmt_p(ivw$p_value))
  }
  # \u6c34\u5e73\u591a\u6548\u6027 ("horizontal pleiotropy") is the field's
  # actual term; \u591a\u5411\u6027 ("multi-directionality") is not.
  l3 <- if (!is.na(egger$intercept)) {
    sprintf("MR-Egger \u622a\u8ddd\u68c0\u9a8c\uff08\u6c34\u5e73\u591a\u6548\u6027\u63d0\u793a\uff09: intercept=%.4g, %s\u3002",
           egger$intercept, fmt_p(egger$p_intercept))
  } else "MR-Egger \u622a\u8ddd\u68c0\u9a8c\u672a\u80fd\u4f30\u8ba1\uff08\u5de5\u5177\u53d8\u91cf\u5c11\u4e8e 3 \u4e2a\uff09\u3002"
  l4 <- if (isTRUE(res$steiger$computed)) {
    sprintf("Steiger \u65b9\u5411\u6027\u68c0\u9a8c: %s\uff0c%s\u3002",
           if (res$steiger$correct_direction) "\u652f\u6301\u66b4\u9732->\u7ed3\u5c40\u65b9\u5411" else "\u672a\u652f\u6301\u9884\u8bbe\u65b9\u5411",
           fmt_p(res$steiger$p_value))
  } else "Steiger \u65b9\u5411\u6027\u68c0\u9a8c\u672a\u8ba1\u7b97\uff08\u672a\u63d0\u4f9b\u4e24\u4e2a\u6837\u672c\u91cf\uff09\u3002"
  paste(l1, l2, l3, l4, sep = "\n\n")
}
