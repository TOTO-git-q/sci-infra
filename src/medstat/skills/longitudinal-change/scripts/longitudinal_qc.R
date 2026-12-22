# longitudinal_qc.R -- the LC-01..LC-10 guardrail engine from
# research/phase2/P2-longitudinal-change.md sec 14.3/14.4. ASCII only (see
# _shared/docs/CONVENTIONS.md rule 2).
#
# run_qc(ctx) -> a data.frame, one row per LC rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds draft/methods.md + draft/results.md
#   unless --force), message (the exact warning prose).
#
# Rule numbering follows the source report's own IDs exactly, including the
# gaps: LC-02 does not name a QC-report rule in the source report (LC-01/
# LC-03..LC-10 are the ones that do); LC-06 (the geepack segfault guard) is
# enforced as a hard MS_INVALID_CORSTR stop inside longitudinal_core.R's
# fit_gee() itself, before any model is fit, so it never reaches this table
# as a "triggered" row -- a run that got this far never hit it. LC-02 and
# LC-06 are both documented in references/qc-rules.md so a reader does not
# go looking for a row that cannot exist.
#
# Blocking-rule policy: only LC-01 blocks the draft by default. This mirrors
# assoc-workflow's AW-* precedent (a small, named blocking set, not "every
# high-severity rule blocks") and matches this report's own emphasis: sec
# 6.3's baseline-handling choice is "the one choice that flips the sign of
# the result", the single defect serious enough to withhold prose rather
# than merely flag it.

# LC-11 (GLMM non-convergence, WP-N6) is the second blocking rule; it exists
# only on a --engine glmm run (see run_qc()), so no other engine is affected.
.LC_BLOCKING_IDS <- c("LC-01", "LC-11")

.lc_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
            blocking = isTRUE(triggered) && id %in% .LC_BLOCKING_IDS,
            message = message, stringsAsFactors = FALSE)
}

#' ctx fields (all optional unless noted; missing = rule does not trigger):
#'   design                 "trial" | "cohort"    (required for LC-01)
#'   baseline_handling       "ancova" | "clda" | "none"
#'   baseline_imbalance     list(mean_by_group, diff, p_value) or NULL
#'   k_time                 integer, number of distinct timepoints
#'   re_structure, re_requested, k3_warning, degenerate, fallback_log  (from fit_cohort_lmm())
#'   diff_table             data.frame with columns level/p_value (per-timepoint contrasts)
#'   interaction_p           numeric, the omnibus group:time P (NA if not computed)
#'   engine_sensitivity_run TRUE if rule LC-04's alternate-engine re-fit ran
#'   gee_cc_log              character vector from fit_gee()$cc_log
#'   df_method, df_actual    the declared df method and the numeric df(s) actually used
#'   multiplicity            "none" | a method name
#'   group_variance_ratio, dropout_diff_pp  numerics for LC-10 (mmrm/UN only)
#'   glmm                   TRUE on a --engine glmm run (switches LC-11..LC-13 on);
#'   glmm_converged, glmm_conv_messages, glmm_singular, glmm_random,
#'   glmm_overdispersion, glmm_family, glmm_outcome_type,
#'   glmm_nbinom_available   the glmm fit's own diagnostics (fit_glmm())
run_qc <- function(ctx) {
  rows <- list()
  alpha <- ctx$alpha %||% 0.05

  # LC-01: RCT with baseline_handling == "none" -- the naive repeated-
  # measures analysis P2 sec 6.3 shows can flip the SIGN of the treatment
  # effect under baseline imbalance (verified: +2-unit imbalance flipped all
  # four timepoints). BLOCKING.
  lc01_trig <- identical(ctx$design, "trial") && identical(ctx$baseline_handling, "none")
  bi <- ctx$baseline_imbalance
  bi_txt <- if (is.list(bi) && !is.null(bi$diff)) sprintf(
    " This run's own data: baseline group means differ by %.3f (P = %s for the baseline group comparison) -- do not read that P value as license to skip adjustment (Vickers & Altman 2001, PMID 11701584: baseline P-testing is itself not the right question); the point is that ANY nonzero baseline difference, tested or not, biases an unadjusted repeated-measures comparison.",
    bi$diff, if (is.null(bi$p_value) || is.na(bi$p_value)) "NA" else formatC(bi$p_value, digits = 4, format = "f")) else ""
  rows$LC01 <- .lc_row("LC-01", "high", lc01_trig, if (lc01_trig) sprintf(
    "--baseline-handling none was requested for a trial design. This engine fit the model anyway, but a naive repeated-measures analysis (baseline left in the outcome vector with a treatment main effect, no baseline covariate) systematically biases the treatment effect toward the null under baseline imbalance and can flip its sign (P2-longitudinal-change.md sec 6.3; Vickers & Altman 2001, PMID 11701584). Use --baseline-handling ancova (the default for trials) instead.%s",
    bi_txt) else if (identical(ctx$design, "trial"))
    sprintf("Not triggered: --baseline-handling '%s' was used (not 'none').", ctx$baseline_handling %||% "ancova")
    else "Not triggered: design is not 'trial' (baseline adjustment is an RCT-specific convention, P2 sec 6.5).")

  # LC-03: a random slope was fit (or attempted) with exactly K=3 timepoints
  # -- technically identifiable but with almost no residual information
  # (P2 sec 4.2's K-lower-bound table).
  lc03_trig <- isTRUE(ctx$k3_warning)
  rows$LC03 <- .lc_row("LC-03", "medium", lc03_trig, if (lc03_trig)
    "A random slope was requested/fit with exactly K=3 timepoints. This is identifiable but leaves very little information to separate the slope variance from residual noise (P2-longitudinal-change.md sec 4.2); treat the random-slope-vs-random-intercept comparison on this run with caution and prefer the reported UN sensitivity fit if the two disagree." else
    "Not triggered: either K > 3 timepoints, or no random slope was fit.")

  # LC-03b: the final random-effects model (after the (1+t|id) -> (1+t||id)
  # -> (1|id) fallback chain) is STILL degenerate by the 3-criteria union
  # (isSingular() OR |RE corr| > 0.99 OR a non-empty lme4 convergence
  # message) -- isSingular() alone under-reports this (P2 sec 7.7).
  lc03b_trig <- isTRUE(ctx$degenerate)
  rows$LC03b <- .lc_row("LC-03b", "high", lc03b_trig, if (lc03b_trig) sprintf(
    "Even after falling back to a random-intercept-only model, the fit is still flagged degenerate by at least one of the three criteria this engine checks (lme4::isSingular(), a random-effect correlation > 0.99, or a non-empty lme4 convergence message -- P2 sec 7.7 shows isSingular() alone misses a fit with |corr| = 0.99995). See qc/convergence.md for the exact fallback log. Results from this model should be treated as unstable.%s",
    if (length(ctx$fallback_log)) sprintf(" Fallback log: %s", paste(utils::tail(ctx$fallback_log, 2), collapse = " || ")) else "") else
    "Not triggered: the final random-effects model is not flagged degenerate by any of the three criteria (see qc/convergence.md for the full fallback log, if any fallback happened at all).")

  # LC-04: a per-timepoint P value fell inside [0.01, 0.10] -- P2 sec 7.2's
  # empirically-derived "the choice of engine/covariance/df-method changes
  # the conclusion in this band" zone. This engine auto-reruns an alternate
  # engine whenever it fires (see run_longitudinal.R); this row only
  # documents that it happened and where the comparison table is.
  dt <- ctx$diff_table
  borderline <- if (is.data.frame(dt) && "p_value" %in% names(dt)) dt$p_value[!is.na(dt$p_value) & dt$p_value >= 0.01 & dt$p_value <= 0.10] else numeric(0)
  lc04_trig <- length(borderline) > 0
  rows$LC04 <- .lc_row("LC-04", "medium", lc04_trig, if (lc04_trig && isTRUE(ctx$glmm)) sprintf(
    "%d per-timepoint P value(s) fall in [0.01, 0.10], the band where P2-longitudinal-change.md sec 7.2's own worked example shows the choice of engine/covariance structure/df method alone moves a result across the 0.05 line. No alternate-engine re-fit is run for a GLMM: the only comparable engine, --engine gee, estimates a population-averaged (marginal) effect, a different quantity from this subject-specific (conditional) one, so its odds/rate ratios are expected to lie closer to 1 and would not be a like-for-like check. Treat the borderline result with extra caution; probe it instead with --nagq (random-intercept binary models), --random intercept, or --family nbinom2 (count outcomes).",
    length(borderline)) else if (lc04_trig) sprintf(
    "%d per-timepoint P value(s) fall in [0.01, 0.10], the band where P2-longitudinal-change.md sec 7.2's own worked example shows the choice of engine/covariance structure/df method alone moves a result across the 0.05 line. An alternate-engine sensitivity fit was%s run automatically -- see tables/*_engine_sensitivity.md.",
    length(borderline), if (isTRUE(ctx$engine_sensitivity_run)) "" else " NOT (engine sensitivity fit failed or was skipped; treat the borderline result with extra caution)")
    else "Not triggered: no per-timepoint P value fell in the [0.01, 0.10] band.")

  # LC-05: the omnibus group:time interaction is NOT significant, but at
  # least one per-timepoint difference IS -- P2 sec 2.3's real conflict; the
  # engine reports both numbers and refuses to pick a side.
  it_p <- ctx$interaction_p
  sig_tp <- if (is.data.frame(dt) && "p_value" %in% names(dt)) sum(!is.na(dt$p_value) & dt$p_value < alpha) else 0L
  lc05_trig <- !is.na(it_p) && it_p >= alpha && sig_tp > 0
  rows$LC05 <- .lc_row("LC-05", "medium", lc05_trig, if (lc05_trig) sprintf(
    "The omnibus group-by-time interaction is NOT significant (P = %s) but %d per-timepoint contrast(s) are (P < %s, the declared --alpha). P2-longitudinal-change.md sec 2.3: whether a single pre-specified timepoint's result is reportable without a significant omnibus interaction is a real, unsettled disagreement between fields (trial: yes, if that timepoint was the pre-specified primary endpoint; classic ANOVA gatekeeping: no). This engine computes both and does not decide for you -- state which convention this analysis follows in Methods.",
    format_p_qc(it_p), sig_tp, format(alpha, scientific = FALSE, trim = TRUE)) else if (is.na(it_p))
    "Not triggered: the omnibus interaction test could not be computed." else
    "Not triggered: either the omnibus interaction was significant, or no per-timepoint contrast was.")

  # LC-07: GEE's small-cluster correction (CR2) fell back or was unavailable.
  gcl <- ctx$gee_cc_log %||% character(0)
  lc07_trig <- length(gcl) > 0
  rows$LC07 <- .lc_row("LC-07", "medium", lc07_trig, if (lc07_trig) sprintf(
    "GEE small-cluster correction: %s", paste(gcl, collapse = " || ")) else
    "Not triggered: --engine gee was not used, cluster count was >= 40, or the CR2 correction succeeded on geeglm directly.")

  # LC-08: df method used, read back and stated explicitly (P2 sec 5.3: the
  # SAME covariance-structure choice changes KR df by ~3x; a bare "we used
  # Kenward-Roger" without the actual df number is not a full account).
  rows$LC08 <- .lc_row("LC-08", "low", FALSE, sprintf(
    "df method declared: %s; actual df read back from emmeans: %s. (Informational -- this row never triggers; a real mismatch raises MS_DF_METHOD_MISMATCH and stops the run before reaching this report.)",
    ctx$df_method %||% "NA",
    if (length(ctx$df_actual)) paste(sprintf("%.1f", ctx$df_actual), collapse = ", ") else "NA"))

  # LC-09: multiplicity correction, confirmed applied via summary(ct, by=NULL,
  # adjust=...) rather than the by=time form that silently no-ops (P2 sec 7.6).
  mult <- ctx$multiplicity %||% "none"
  rows$LC09 <- .lc_row("LC-09", "low", FALSE, if (!identical(mult, "none")) sprintf(
    "Multiplicity correction '%s' was applied across all per-timepoint contrasts jointly (summary(ct, by=NULL, adjust='%s')), not per-timepoint (P2 sec 7.6: adjust= inside by=time is a documented silent no-op in emmeans). Both raw and adjusted P are in tables/*_differences_by_timepoint.csv.",
    mult, mult) else "Not triggered: --multiplicity none (raw P only, no correction requested).")

  # LC-10: group-level variance/dropout heterogeneity under a common (UN+KR)
  # covariance matrix -- Gosho & Maruo 2018 (PMID 29978944): a shared UN
  # across groups under-covers when the groups' variances actually differ.
  gv <- ctx$group_variance_ratio; dd <- ctx$dropout_diff_pp
  lc10_trig <- (!is.null(gv) && !is.na(gv) && gv > 2) || (!is.null(dd) && !is.na(dd) && dd > 15)
  rows$LC10 <- .lc_row("LC-10", "low", lc10_trig, if (lc10_trig) sprintf(
    "Group-level heterogeneity detected (outcome variance ratio %s, dropout-rate difference %s percentage points) under a single shared covariance matrix across groups. Gosho & Maruo 2018 (PMID 29978944) found a common UN covariance under-covers in this situation. This engine version has no --covariance-by-group flag to fit one automatically; consider re-running separate models per group, or fitting a group-specific covariance structure by hand, as a manual sensitivity check.",
    if (is.null(gv) || is.na(gv)) "NA" else sprintf("%.2f", gv),
    if (is.null(dd) || is.na(dd)) "NA" else sprintf("%.1f", dd))
    else "Not triggered: no material group-level variance or dropout-rate heterogeneity detected.")

  # LC-11..LC-13: the subject-specific GLMM route (WP-N6). Only emitted on a
  # --engine glmm run, so the QC table of every other engine is unchanged.
  if (isTRUE(ctx$glmm)) {
    # LC-11 (BLOCKING): the optimizer did not converge, or lme4/glmmTMB raised a
    # convergence / identifiability warning. Such estimates are not a result.
    lc11_trig <- identical(ctx$glmm_converged, FALSE)
    cm <- ctx$glmm_conv_messages %||% character(0)
    rows$LC11 <- .lc_row("LC-11", "high", lc11_trig, if (lc11_trig) sprintf(
      "The GLMM did not converge cleanly (%s). Fixed-effect estimates, standard errors and the group-by-time P values from a non-converged fit are not reliable and the draft is withheld. Typical causes: complete or quasi-complete separation of a binary outcome in a group x visit cell, a cell with (almost) no events, too few subjects for the random-effects structure, or a very large random-effect variance. Try --random intercept, drop --covars, collapse sparse visits, or (for a binary random-intercept model) raise --nagq; re-run with --force only if you have deliberately decided to report this fit.",
      if (length(cm)) paste(utils::head(cm, 3), collapse = " || ") else "no detail captured") else
      "Not triggered: the GLMM converged (optimizer code 0, no convergence/identifiability warning).")

    # LC-12 (warning): a singular random-effects estimate (a variance at the
    # boundary, or a random-effect correlation with |r| > 0.99).
    lc12_trig <- isTRUE(ctx$glmm_singular)
    slope_fit <- identical(ctx$glmm_random, "slope")
    rows$LC12 <- .lc_row("LC-12", "medium", lc12_trig, if (lc12_trig) {
      if (slope_fit) "The random-effects estimate is singular (a variance at the boundary and/or an intercept-slope correlation of |r| > 0.99): the data cannot support a random time slope. Refit with --random intercept (the random-intercept model is the simpler, estimable alternative) and report that fit; the slope variance is not distinguishable from zero here."
      else "The random-intercept variance is estimated at (or indistinguishable from) zero: subjects do not differ beyond what the binomial/Poisson error already allows, so the conditional (subject-specific) and marginal (population-averaged) effects coincide here. The model is still valid, but --engine gee or an ordinary GLM would give essentially the same answer without the boundary estimate."
    } else "Not triggered: the random-effects estimate is not singular.")

    # LC-13 (warning): Poisson overdispersion on the fitted GLMM.
    od <- ctx$glmm_overdispersion
    lc13_trig <- identical(ctx$glmm_outcome_type, "count") && identical(ctx$glmm_family, "poisson") &&
      !is.null(od) && is.finite(od) && od > 1.5
    nb_note <- if (isTRUE(ctx$glmm_nbinom_available)) "re-run with --engine glmm --family nbinom2 (glmmTMB is installed)"
               else "a negative-binomial GLMM needs the glmmTMB package, which is not installed here (install.packages('glmmTMB')), after which --engine glmm --family nbinom2 is available"
    rows$LC13 <- .lc_row("LC-13", "medium", lc13_trig, if (lc13_trig) sprintf(
      "Overdispersion: the Pearson chi-square / residual degrees of freedom of the Poisson GLMM is %.2f (> 1.5), so the Poisson variance assumption is too tight even after the random intercept; standard errors and P values are likely too small. Consider a negative-binomial GLMM: %s.",
      od, nb_note) else if (identical(ctx$glmm_outcome_type, "count") && !is.null(od) && is.finite(od))
      sprintf("Not triggered: Pearson chi-square / residual df = %.2f (<= 1.5).", od) else
      "Not triggered: not a Poisson GLMM count outcome (overdispersion ratio not applicable).")
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

format_p_qc <- function(p) {
  if (is.null(p) || length(p) == 0 || is.na(p)) return("NA")
  if (p < 0.001) "< 0.001" else sprintf("%.3f", p)
}

#' TRUE if any triggered row is a blocking one and `force` was not given.
qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

#' Render the QC report to markdown lines (write with writeLines()).
render_qc_md <- function(checks, force = FALSE) {
  sev_order <- c("high", "medium", "low")
  glmm_rules <- any(checks$id %in% c("LC-11", "LC-12", "LC-13"))
  lines <- c(sprintf("# QC guardrail report (LC-01, LC-03 .. LC-%s)", if (glmm_rules) "13" else "10"), "",
            "Source: research/phase2/P2-longitudinal-change.md sec 14.3/14.4. LC-02 is reserved (the source report's own numbering has a gap there -- no check is attached to it) and LC-06 (the geepack non-monotone-missingness + corstr=unstructured segfault guard) is enforced as a hard stop before a model is ever fit; neither appears as a row here -- see references/qc-rules.md.", "")

  blocking_hit <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(blocking_hit)) {
    lines <- c(lines, "## BLOCKING", "",
              if (isTRUE(force))
                "The following high-severity rule(s) triggered but the draft was produced anyway because --force was given. This override is recorded in provenance/."
              else
                "The following high-severity rule(s) triggered. The Methods/Results sections of draft/<prefix>_draft.md were WITHHELD (the file is still written, with a DRAFT WITHHELD notice in place of Methods/Results). Address the finding(s) below, or re-run with --force to proceed anyway (the override is recorded in provenance/).",
              "")
    for (i in seq_len(nrow(blocking_hit))) {
      lines <- c(lines, sprintf("- **%s**: %s", blocking_hit$id[i], blocking_hit$message[i]))
    }
    lines <- c(lines, "")
  }

  for (sev in sev_order) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", tools::toTitleCase(sev)), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (sub$triggered[i]) "TRIGGERED" else "pass"
      blk <- if (sub$triggered[i] && sub$blocking[i]) " (blocking)" else ""
      lines <- c(lines, sprintf("- [%s]%s **%s**: %s", mark, blk, sub$id[i], sub$message[i]))
    }
    lines <- c(lines, "")
  }
  lines
}
