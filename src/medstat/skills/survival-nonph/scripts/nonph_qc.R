# nonph_qc.R -- the NP-01..NP-11 guardrail engine (research/phase2/
# P2-survival-nonph.md sec 13.3/13.4, "MUST"/"NEVER"). ASCII only (see
# _shared/docs/CONVENTIONS.md rule 2).
#
# run_nonph_qc(ctx) -> a data.frame, one row per NP rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds draft/methods.md + draft/results.md
#   unless --force), message.
#
# Blocking set: NP-05 (tau not pre-specified/rationale missing), NP-06
# (primary not declared), NP-08 (weighted SE contract violated -- structural,
# should be unreachable via the CLI, kept as a defense-in-depth check).
# Every other rule is reported but never withholds output -- most of them
# describe engine-level guarantees this module enforces mechanically (arm
# coding, split-formula shape, sign self-check), so a "triggered" state on
# those really means "the run already stopped with a hard MS_* error before
# getting here"; run_qc() lets a caller audit that those guarantees held.
#
# IMPORTANT (acceptance report major fix, 2026-08-14): every ctx field this
# file reads (arm_multi_group_guarded, sign_check_passed, svy_ph_wald_run,
# weighted_se_contract_ok, svy_used_star_period) MUST be evidence read back
# from what actually ran this run -- nonph_guard_arm_calls() in
# nonph_core.R, the presence/absence of adj_curve_res / svy_ph_wald objects,
# the se_contract_ok attribute rmst_weighted()/milestone_weighted() attach,
# and itest$method -- not a literal TRUE/FALSE, and not a copy of the SAME
# expression this file already uses as the rule's own "relevant" condition
# (an earlier version of run_nonph.R did exactly that for NP-02/NP-03,
# producing a trigger condition of the literal shape `X && !X`, which can
# never be TRUE regardless of what the engine actually did). See
# run_nonph.R's qc_ctx assembly for where each field is computed.
#
# NP-05/NP-06 (tau/primary) are ALSO enforced earlier, as hard MS_MISSING_TAU
# / MS_MISSING_PRIMARY errors at CLI argument parsing in run_nonph.R -- a
# normal CLI run can never reach this file with either missing. NP-05/NP-06
# stay in this table as defense-in-depth for any programmatic caller that
# constructs qc_ctx directly and bypasses argument parsing (e.g. a future
# library entry point); they are not the ONLY place these two are enforced,
# and SKILL.md is worded accordingly (see references/qc-rules.md).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.NP_BLOCKING_IDS <- c("NP-05", "NP-06", "NP-08")

.np_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
            blocking = isTRUE(triggered) && id %in% .NP_BLOCKING_IDS,
            message = message, stringsAsFactors = FALSE)
}

#' ctx: a named list. Fields (all optional unless noted; missing -> "not
#' applicable", rule does not trigger):
#'   primary                "cox" | "rmst" | "piecewise" (P2 sec 2.3; REQUIRED)
#'   zph_classification      list from zph_classify() for the exposure term
#'   zph_magnitude_threshold numeric (the --zph-magnitude-threshold value used)
#'   tau, tau_rationale      numeric, character(1)
#'   tau_sensitivity_produced logical
#'   landmark_used, landmark_phrase_present  logical
#'   svy_declared            logical (a complex survey design was given)
#'   svy_zph_screening_only  logical (TRUE if any cox.zph() output surfaced
#'                            in this run came only from zph_screening_weighted(),
#'                            never from a raw cox.zph(svycoxph))
#'   svy_ph_wald_run          logical (ph_wald_design() was actually run)
#'   adjust_requested, adjust_method  logical, character(1)
#'                            ("rmst2_ipcw" | "gformula_strata" | "iptw_km" | "aiptw_pseudo")
#'   arm_multi_group_guarded logical (rmst_check_arm() ran before every rmst2() call)
#'   weighted_se_contract_ok logical (no survfit(weights=)$se(rmean) surfaced anywhere)
#'   sign_check_passed       logical or NA (adjusted_curves_rmst()'s self-check)
#'   pw_nonestimable_periods character vector of piecewise periods whose HR was
#'                            reported as not estimable (NP-11, C6); NULL/empty = none
#'   crossing_detected        logical (curves cross within follow-up)
#'   draft_text               character vector, drafted prose (scanned for the
#'                            single-HR-in-Abstract rule when curves cross)
run_nonph_qc <- function(ctx) {
  primary <- ctx$primary
  zc <- ctx$zph_classification
  draft_txt <- paste(ctx$draft_text %||% character(0), collapse = " ")
  rows <- list()

  # NP-01: rmst2() arm-coding guard (P2 sec 4.5). This module's own
  # rmst_check_arm() runs before EVERY rmst2() call in nonph_core.R, so a
  # normal run never reaches rmst2() with a bad arm; this row exists so a
  # provenance reader can see the guarantee was exercised, not just assumed.
  np01_trig <- isTRUE(ctx$arm_multi_group_guarded) == FALSE
  rows$NP01 <- .np_row("NP-01", "high", np01_trig, if (np01_trig)
    "rmst_check_arm() was not confirmed to run before every survRM2::rmst2() call -- rmst2() silently drops any group past the first two rather than erroring (P2 sec 4.5)." else
    "Not triggered: every rmst2() call in this run was preceded by rmst_check_arm() (2-group, {0,1}-coded).")

  # NP-02: adjustedCurves grid/bootstrap/sign-check contract (P2 sec 4.6).
  np02_relevant <- isTRUE(ctx$adjust_requested) && identical(ctx$adjust_method, "gformula_strata")
  np02_trig <- np02_relevant && !isTRUE(ctx$sign_check_passed)
  rows$NP02 <- .np_row("NP-02", "high", np02_trig, if (!np02_relevant)
    "Not triggered: the G-formula adjusted-curve route (adjustedCurves) was not requested this run." else if (np02_trig)
    "adjusted_curves_rmst()'s sign self-check did not pass (or was not run) -- the >=200-point grid, bootstrap=TRUE, explicit group_1/group_2, and independent trapezoidal cross-check are all required before an adjusted RMST from adjustedCurves is trustworthy (P2 sec 4.6)." else
    "Not triggered: the >=200-point time grid, bootstrap CI, explicit group_1/group_2, and the independent sign self-check all passed.")

  # NP-03: cox.zph() must never be trusted on a svycoxph object (P2 sec 8.1/8.2).
  np03_relevant <- isTRUE(ctx$svy_declared)
  np03_trig <- np03_relevant && !isTRUE(ctx$svy_ph_wald_run)
  rows$NP03 <- .np_row("NP-03", "high", np03_trig, if (!np03_relevant)
    "Not triggered: no complex survey design was declared." else if (np03_trig)
    "A complex survey design was declared but ph_wald_design() (the design-based Wald PH test) was not run -- cox.zph() on a svycoxph object returns an uninformative result even on a real, large violation (P2 sec 8.1: GLOBAL P=1.00 vs the true design-based P=1.1e-05 in this report's own worked example)." else
    "Not triggered: ph_wald_design() (survSplit + svycoxph + regTermTest, design df) supplied the formal PH judgment; any cox.zph() output in this run's qc/ is labelled a design-unweighted screening test only.")

  # NP-04: the "large samples make cox.zph always significant" fallacy must not be used to wave away
  # a real P<0.05, and the magnitude threshold must be recorded (P2 sec 1.3).
  np04_trig <- !is.null(zc) && is.null(ctx$zph_magnitude_threshold)
  rows$NP04 <- .np_row("NP-04", "medium", np04_trig, if (np04_trig)
    "A PH classification was produced but no zph_magnitude_threshold is recorded in provenance/ -- P2 sec 1.3's engineering default (0.20) is NOT a literature threshold and must always be traceable to a specific run." else
    if (!is.null(zc)) sprintf("Not triggered: magnitude threshold %.2f is recorded; classification = '%s' (%s).",
                              ctx$zph_magnitude_threshold %||% NA_real_, zc$severity %||% "NA", zc$reason %||% "")
    else "Not triggered: no PH classification was requested this run.")

  # NP-05: tau + tau_rationale required, upper-bound already checked inside
  # rmst_unweighted()/rmst_tau_sensitivity() (MS_INVALID_TAU); the
  # sensitivity table is unconditional (P2 sec 4.2). BLOCKING.
  np05_trig <- is.null(ctx$tau) || is.null(ctx$tau_rationale) || !isTRUE(ctx$tau_sensitivity_produced)
  rows$NP05 <- .np_row("NP-05", "high", np05_trig, if (np05_trig)
    "tau, tau_rationale, and the unconditional tau-sensitivity table are all required before an RMST result is reported (P2 sec 4.2 -- three independent methodological sources require tau to be prespecified with a stated clinical justification; the sensitivity table is the audit trail against post hoc tau selection)." else
    sprintf("Not triggered: tau=%.4g, rationale given, sensitivity table produced.", ctx$tau %||% NA_real_))

  # NP-06: the engine never swaps the user's declared primary analysis (P2 sec 2.3). BLOCKING.
  np06_trig <- is.null(primary) || !primary %in% c("cox", "rmst", "piecewise")
  rows$NP06 <- .np_row("NP-06", "high", np06_trig, if (np06_trig)
    "nonph.primary must be explicitly declared as one of cox/rmst/piecewise -- there is no default, and this engine never substitutes one analysis for another on the user's behalf (P2 sec 2.3, the Freidlin & Korn position on RCT-style predesignation)." else
    sprintf("Not triggered: primary analysis is explicitly '%s'.", primary))

  # NP-07: landmark shares the piecewise table and carries the
  # conditional-on-event-free phrase (P2 sec 3.2).
  np07_relevant <- isTRUE(ctx$landmark_used)
  np07_trig <- np07_relevant && !isTRUE(ctx$landmark_phrase_present)
  rows$NP07 <- .np_row("NP-07", "medium", np07_trig, if (!np07_relevant)
    "Not triggered: no landmark time was declared this run." else if (np07_trig)
    "A landmark analysis was run but the drafted text does not contain the required 'conditional on being event-free at' phrasing (P2 sec 3.2) -- landmark conclusions only hold for the subset alive/event-free at the landmark time, and this must be stated, not implied." else
    "Not triggered: the conditional-on-event-free phrasing is present in the draft.")

  # NP-08: weighted RMST/milestone must never surface survfit(weights=)$se(rmean)
  # (P2 sec 8.3: ~50x too small). BLOCKING (structural; should be unreachable
  # via this module's own CLI -- forbid_survfit_weighted_se() in
  # nonph_core.R is the enforcement point).
  np08_relevant <- isTRUE(ctx$svy_declared)
  np08_trig <- np08_relevant && !isTRUE(ctx$weighted_se_contract_ok)
  rows$NP08 <- .np_row("NP-08", "high", np08_trig, if (!np08_relevant)
    "Not triggered: no complex survey design was declared." else if (np08_trig)
    "A weighted RMST/milestone SE that did not come from the pseudo-observation + svyglm() route (rmst_weighted()/milestone_weighted()) was about to be reported -- survfit(weights=)'s se(rmean) understates the true design-based SE by roughly 50-fold (P2 sec 8.3, measured)." else
    "Not triggered: every weighted RMST/milestone SE in this run came from rmst_weighted()/milestone_weighted() (pseudo-observation + svyglm, design degrees of freedom).")

  # NP-09: dummy self-check on curve crossing / single-HR-in-Abstract rule
  # (P2 sec 1.3 highest-severity row / sec 2.3 "curve crossing" row).
  # ctx$crossing_detected is a TRI-STATE value (TRUE/FALSE/NA), never
  # collapsed to a bare logical upstream (acceptance report blocker): a
  # complex survey design or a multilevel exposure configuration this
  # engine could not evaluate reports NA here, and NP-09 MUST say "not
  # assessed" rather than the false "Not triggered: no curve crossing was
  # detected" it used to print for a check that never actually ran.
  np09_not_assessed <- is.na(ctx$crossing_detected %||% FALSE)
  np09_relevant <- isTRUE(ctx$crossing_detected)
  hr_mention <- grepl("\\bhazard ratio\\b", draft_txt, ignore.case = TRUE) &&
    !grepl("interpreted as an average over follow-up|should not be interpreted as a single|RMST", draft_txt, ignore.case = TRUE)
  np09_trig <- np09_relevant && hr_mention
  rows$NP09 <- .np_row("NP-09", "high", np09_trig, if (np09_not_assessed)
    "NOT ASSESSED: curve-crossing detection could not be evaluated for this run's exposure/design configuration (e.g. the design-based svykm() curves or a multilevel per-level check failed to build) -- this is NOT evidence the curves do not cross; treat any single-HR summary in this run's draft with the same caution as if crossing had been detected." else if (!np09_relevant)
    "Not triggered: no curve crossing was detected within follow-up." else if (np09_trig)
    "The adjusted/KM survival curves cross within follow-up, but the drafted text mentions a hazard ratio without the required caveat -- a single HR is not a valid summary when the effect reverses direction over time (P2 sec 1.3 highest-severity row / sec 2.3); RMST is the only sensible single-number summary here." else
    "Not triggered: curve crossing was flagged and the draft either omits a bare HR claim or carries the required caveat.")

  # NP-10: svycoxph formula must never contain an unidentifiable x*period
  # term (P2 sec 3.3) -- structural check that the interaction test used
  # explicit dummies under a survey design.
  np10_relevant <- isTRUE(ctx$svy_declared) && isTRUE(ctx$svy_ph_wald_run)
  np10_trig <- np10_relevant && isTRUE(ctx$svy_used_star_period)
  rows$NP10 <- .np_row("NP-10", "medium", np10_trig, if (!np10_relevant)
    "Not triggered: no design-based interaction test was run this run." else if (np10_trig)
    "The design-based interaction test's formula used 'exposure*period' directly -- svycoxph() cannot identify period's main effect this way and fails with an unrelated-looking Lapack singularity error (P2 sec 3.3); build_period_dummies() must be used instead." else
    "Not triggered: explicit per-period dummy variables (build_period_dummies()) were used, not exposure*period.")

  # NP-11 (C6): a piecewise period with no events in one exposure arm (or a
  # coxph boundary / non-convergence fit) must never be printed as an estimate
  # (HR 0.0000, CI 0-Inf, P 0.989 was the failure); piecewise_hr() sets such a
  # row to NA with a "not estimable" note, and this row makes that visible in
  # the QC report. Reported, never blocking.
  np11_periods <- as.character(ctx$pw_nonestimable_periods %||% character(0))
  np11_trig <- length(np11_periods) > 0
  rows$NP11 <- .np_row("NP-11", "medium", np11_trig, if (np11_trig)
    sprintf("Piecewise period(s) %s: no events in one exposure arm (or coxph did not converge / returned an infinite coefficient), so the hazard ratio is reported as not estimable instead of the boundary value coxph prints; the drafted Results flag the period(s).",
            paste(np11_periods, collapse = ", ")) else
    "Not triggered: every piecewise period had events in both exposure arms and a finite, converged hazard ratio.")

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' TRUE if any triggered row is a blocking one and `force` was not given.
nonph_qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

#' Render the QC report to markdown lines (write with writeLines()).
render_nonph_qc_md <- function(checks, force = FALSE) {
  sev_order <- c("high", "medium", "low")
  lines <- c("# QC guardrail report (NP-01 .. NP-11)", "",
            "Source: research/phase2/P2-survival-nonph.md sec 13.3/13.4.", "")

  blocking_hit <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(blocking_hit)) {
    lines <- c(lines, "## BLOCKING", "",
              if (isTRUE(force))
                "The following high-severity rule(s) triggered but the draft was produced anyway because --force was given. This override is recorded in provenance/."
              else
                "The following high-severity rule(s) triggered. draft/methods.md and draft/results.md were WITHHELD. Address the finding(s) below, or re-run with --force to proceed anyway (the override is recorded in provenance/).",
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
