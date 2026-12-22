# interaction_qc.R -- the IA-01..IA-13 guardrail engine from
# research/phase2/P1-interaction-analysis.md section 10's QC rule table.
# ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# run_qc(ctx) -> a data.frame, one row per IA rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds draft/methods.md + draft/results.md
#   unless --force), message.
#
# Blocking set: P1 sec 10's QC table marks IA-01 and IA-02 explicitly as
# withholding the draft by default -- every other rule is "high"/"medium"
# severity but non-blocking (reported, never silently dropped), mirroring
# assoc-workflow's own documented resolution of the same ambiguity
# (assoc-workflow/references/qc-rules.md: "the blocking set is exactly the
# rules the source report explicitly calls blocking, not every 'high'
# severity row"). IA-13 (sparse/separated Knol cell) was added after the
# module's own build-time audit found NO rule caught a converged-but-exploded
# fit (an OR in the millions with an infinite CI bound reaching straight into
# the draft with no numeric warning anywhere); it is blocking for the same
# reason IA-01/IA-02 are -- the number the model produced is not a precise-
# but-legitimate estimate, it is an artifact of near-empty data.
#
# IA-04 (covars_b required in interaction mode) is enforced as a hard
# MS_MISSING_FIELD error in run_interaction.R BEFORE this file ever runs
# (P1 sec 10 says so explicitly this must be an error, not a warning); its
# row here additionally checks that every covars_b variable is in the
# fitted adjustment set (B6).

.IA_BLOCKING_IDS <- c("IA-01", "IA-02", "IA-13")

.ia_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .IA_BLOCKING_IDS,
             message = message, stringsAsFactors = FALSE)
}

#' ctx fields (all optional unless noted; missing = "not applicable"):
#'   exposure_a, exposure_b, outcome    character(1)
#'   mode                               "interaction" | "em"
#'   covars_b                           character vector (mode=="interaction" only)
#'   covars_fit                         character vector: the adjustment set actually fitted (IA-04)
#'   additive_ok                        logical -- did delta_measures() produce a real result
#'   recoded, recode_setting            logical, "auto"|"never"
#'   min_cell                           "ref"|"a"|"b"|"ab" (POST any recode)
#'   si_gate                            list(ok, denom, unstable) from si_gate()
#'   prevalence                         numeric in [0,1] or NA
#'   sampling                           "cross_sectional"|"cohort"|"case_control"|"incidence_density"
#'   outcome_type                       "logistic"|"cox" -- drives IA-05's effect-word ("odds
#'                                       ratios" vs "hazard ratios") so the QC text matches the
#'                                       model actually fit
#'   rr_sens_status                     "ran"|"cox_not_supported"|"scale_or_forced"|
#'                                       "attempted_failed"|"low_prevalence" -- the ONE fact that
#'                                       drives IA-05's sensitivity-table sentence, methods_en()'s
#'                                       scale_note, AND the console message in run_interaction.R,
#'                                       so the three can never again disagree about whether
#'                                       tables/*_scale_sensitivity.csv actually exists
#'   reri, ap, si, reri_ci, ap_ci, si_ci  point estimates + 2-vectors (natural/log-collapsed scale
#'                                       already applied so 0/1 is the shared null-crossing test)
#'   sparse_gate                        list(triggered, reasons) from sparse_or_separation_gate()
#'                                       (IA-13)
#'   draft_text                         character vector, the engine's OWN generated Methods +
#'                                       Results (kept for provenance; IA-08..11 do NOT scan this,
#'                                       see scan_text below and B-09 in tests/audit-findings.md)
#'   scan_text                          character(1) or NULL -- a USER-SUPPLIED draft (from
#'                                       --scan-draft PATH), the only text IA-08..11 actually scan
#'   assoc_model_spec_hash              character(1) or NULL -- optional cross-module IA-12 check
#'   this_model_spec_hash               character(1) or NULL
run_qc <- function(ctx) {
  mode <- ctx$mode %||% "interaction"
  prev <- ctx$prevalence %||% NA_real_
  sampling <- ctx$sampling %||% "cross_sectional"
  draft_txt <- paste(ctx$draft_text %||% character(0), collapse = " ")
  gate <- ctx$si_gate %||% list(ok = NA, denom = NA_real_, unstable = NA)

  rows <- list()

  # IA-01: additive scale could not be computed at all (a true engine
  # failure -- delta_measures() always attempts both scales by construction,
  # so this is a safety net, not the normal path; P1 MUST rule 1).
  ia01_trig <- isFALSE(ctx$additive_ok)
  rows$IA01 <- .ia_row("IA-01", "high", ia01_trig, if (ia01_trig)
    "The additive-scale measures (RERI/AP/SI) could not be computed for this model (see the console log for the underlying error). Knol & VanderWeele (2012) step 3 requires BOTH scales to be reported; the draft is withheld until this is fixed." else
    "Not triggered: both the multiplicative and additive scales were computed.")

  # IA-02: doubly-unexposed cell is not the lowest-risk cell, and the user
  # explicitly disabled auto-recode (Knol et al. 2011; P1 sec 6.2's
  # demonstrated sign flip: RERI -0.26 -> +0.74 on the SAME data).
  ia02_trig <- !is.null(ctx$min_cell) && !identical(ctx$min_cell, "ref") && identical(ctx$recode_setting, "never")
  rows$IA02 <- .ia_row("IA-02", "high", ia02_trig, if (ia02_trig)
    "The doubly-unexposed (reference) cell is NOT the lowest-risk of the four cells, and --recode never was given. RERI/AP as reported are not interpretable on this reference category (Knol et al., Eur J Epidemiol 2011;26:433-8) -- the estimates can even change SIGN once correctly recoded. Re-run with --recode auto (the default), or state explicitly why the current reference was kept." else
    "Not triggered: either the doubly-unexposed cell was already the lowest-risk cell, or auto-recode was applied.")

  # IA-03: SI's own denominator is close to zero -- numerically unstable
  # even when technically computable (Knol's own worked example has this:
  # SI=5.38 in the paper's Table 4, P1 sec 1.4).
  ia03_trig <- isTRUE(gate$unstable)
  rows$IA03 <- .ia_row("IA-03", "medium", ia03_trig, if (ia03_trig) sprintf(
    "SI's denominator, (OR10-1)+(OR01-1) = %.4g, is close to zero. SI is technically computable but numerically unstable (small changes in either main-effect OR produce large swings in SI) -- report RERI/AP as the primary additive-scale measures and treat SI as supplementary, per the precedent in Knol & VanderWeele's own worked example (Int J Epidemiol 2012;41:514-20, Table 4, where SI=5.38 is not itself reported in their prose).", gate$denom %||% NA_real_)
    else "Not triggered: SI's denominator is not close to zero (or SI was not computable at all, see IA-02/SI notes).")

  # IA-04: covars_b required in interaction mode (a missing --covars-b is a
  # hard MS_MISSING_FIELD stop in run_interaction.R). B6 fix: this row is now
  # a REAL check -- it triggers if any --covars-b variable is absent from the
  # adjustment set the models were actually fitted on (ctx$covars_fit), which
  # is exactly the defect that used to go unnoticed (covars_b was recorded
  # but never entered the model).
  cb <- ctx$covars_b %||% character(0)
  cfit <- ctx$covars_fit
  ia04_missing <- if (is.null(cfit)) cb else setdiff(cb, cfit)
  ia04_trig <- identical(mode, "interaction") && length(ia04_missing) > 0
  rows$IA04 <- .ia_row("IA-04", "high", ia04_trig,
    if (ia04_trig) sprintf(
      "--covars-b variable(s) %s were declared as confounders of the second exposure but are NOT in the adjustment set the interaction model was fitted on. Knol & VanderWeele (2012) step 4 requires both exposures' confounders to be controlled for in an interaction analysis; the reported RERI/AP/SI are not adjusted for them.",
      paste(ia04_missing, collapse = ", "))
    else if (identical(mode, "interaction"))
      "Not triggered: every --covars-b variable is in the fitted adjustment set (the models are fitted on the union of --covars and --covars-b), as Knol & VanderWeele 2012 step 4 requires for an interaction analysis."
    else "Not applicable: --mode em (effect modification) only requires the primary exposure's confounder set (Knol & VanderWeele 2012 step 4).")

  # IA-05 / IA-06: OR-for-RR bias tiers (P1 sec 5.4). IA-05's sentence about
  # whether a risk-ratio-scale sensitivity table exists is driven by the
  # SINGLE fact ctx$rr_sens_status (set by run_interaction.R from the same
  # variable that actually decided whether the table was written) -- never a
  # second, independently-derived guess about prevalence/scale here. This is
  # the fix for the audit's B-02: IA-05 used to unconditionally claim the
  # table "has been added" even for a Cox run or a user-forced --scale or run
  # where it was never generated at all, and the same run's Methods draft
  # would separately (and wrongly) say prevalence "did not exceed 20%".
  ia05_trig <- is.finite(prev) && prev > 0.20 && !identical(sampling, "incidence_density")
  ia06_trig <- is.finite(prev) && prev > 0.10 && prev <= 0.20 && !identical(sampling, "incidence_density")
  exempt_txt <- if (identical(sampling, "incidence_density")) " (exempt: --sampling incidence_density -- Knol & VanderWeele 2012's case-control-with-incidence-density-sampling exemption applies; the OR is interpretable as a rate ratio here.)" else ""
  eff_word_qc <- if (identical(ctx$outcome_type, "cox")) "hazard ratios" else "odds ratios"
  rr_status <- ctx$rr_sens_status %||% NA_character_
  sens_txt <- switch(rr_status %||% "",
    ran = "A risk-ratio-scale sensitivity analysis (Poisson with design-based/sandwich variance) has been added as tables/*_scale_sensitivity.csv; report it alongside the primary analysis, or state explicitly why the OR/HR scale is the estimand of interest.",
    cox_not_supported = "A risk-ratio-scale sensitivity analysis was NOT generated: this engine version does not implement a Poisson rate-ratio sensitivity fit for a Cox (time-to-event) outcome, regardless of prevalence. Interpret the hazard ratio directly, and note the high event rate as a limitation.",
    scale_or_forced = "A risk-ratio-scale sensitivity analysis was NOT generated because --scale or forced the primary-scale-only analysis; re-run with --scale auto or --scale rr to obtain one.",
    attempted_failed = "A risk-ratio-scale sensitivity analysis was ATTEMPTED but the Poisson sensitivity model failed to fit (see the console log); interpret the primary-scale estimate with this in mind.",
    "A risk-ratio-scale sensitivity analysis was not generated for this run.")
  rows$IA05 <- .ia_row("IA-05", "high", ia05_trig, if (ia05_trig) sprintf(
    "The outcome prevalence is %.1f%% (survey-weighted where applicable). RERI/AP/S were computed from %s, which is the field convention, but Knol & VanderWeele (Int J Epidemiol 2012;41:514-20) warn that \"when the outcome is common, [ORs and RRs] may diverge and using ORs may exaggerate interaction measures\". %s", 100 * prev, eff_word_qc, sens_txt)
    else if (is.finite(prev) && prev > 0.20) sprintf("Not triggered: prevalence is %.1f%% but --sampling incidence_density was declared%s.", 100 * prev, exempt_txt)
    # NOTE: this branch is a bare string, never passed through sprintf(), so
    # it must use a single "%" -- "%%" here would print literally as two
    # percent signs (a real bug caught and fixed while building this
    # module's own smoke test: the sprintf() branches above correctly need
    # "%%" because sprintf() itself unescapes it, but a plain string does not
    # go through sprintf() and must not double-escape).
    else "Not triggered: outcome prevalence is <=20% (or not computable).")
  rows$IA06 <- .ia_row("IA-06", "medium", ia06_trig, if (ia06_trig) sprintf(
    "The outcome prevalence is %.1f%% (survey-weighted where applicable), in the 10-20%% range where the OR begins to diverge modestly from the RR. Interpret RERI/AP/S with this in mind; see tables/*_scale_sensitivity.csv if it was requested.", 100 * prev)
    else "Not triggered: outcome prevalence is outside the 10-20% range (or not computable, or exempt).")

  # IA-07: the three additive measures disagree on statistical significance
  # (P1 sec 2.4's two real published examples: PMID 39373628, PMID 37069558).
  reri_ci <- ctx$reri_ci %||% c(NA_real_, NA_real_)
  ap_ci <- ctx$ap_ci %||% c(NA_real_, NA_real_)
  si_ci <- ctx$si_ci %||% c(NA_real_, NA_real_)
  sig_reri <- if (all(is.finite(reri_ci))) !(reri_ci[1] <= 0 && reri_ci[2] >= 0) else NA
  sig_ap <- if (all(is.finite(ap_ci))) !(ap_ci[1] <= 0 && ap_ci[2] >= 0) else NA
  sig_si <- if (all(is.finite(si_ci)) && all(si_ci > 0)) !(si_ci[1] <= 1 && si_ci[2] >= 1) else NA
  sig_vals <- c(sig_reri, sig_ap, sig_si)
  sig_vals <- sig_vals[!is.na(sig_vals)]
  ia07_trig <- length(sig_vals) >= 2 && length(unique(sig_vals)) > 1
  rows$IA07 <- .ia_row("IA-07", "high", ia07_trig, if (ia07_trig) sprintf(
    "RERI/AP/SI disagree on statistical significance (RERI %s, AP %s, SI %s). All three are different parameterisations of the same additive-interaction null hypothesis and should agree in direction; a real published example of this exact pattern (PMID 39373628) states \"significant synergistic effect\" while RERI's own CI crosses 0. Do not selectively report the one measure that reached significance -- state the disagreement explicitly.",
    if (is.na(sig_reri)) "not estimable" else if (sig_reri) "significant" else "not significant",
    if (is.na(sig_ap)) "not estimable" else if (sig_ap) "significant" else "not significant",
    if (is.na(sig_si)) "not estimable" else if (sig_si) "significant" else "not significant")
    else "Not triggered: RERI/AP/SI agree on statistical significance (or too few are estimable to compare).")

  # IA-08/09/10/11: drafted-text language scans (P1 sec 10; IA-08/09/10
  # sourced from the clinical-skills O14 review probe, P1 sec 8).
  #
  # These scan ctx$scan_text (a USER-SUPPLIED manuscript draft, from
  # --scan-draft PATH), NEVER ctx$draft_text (the engine's own generated
  # Methods/Results). The module's own build-time audit found these four
  # rules structurally could never trigger: the engine's fixed generator
  # never writes "synergy", and its methods_en() unconditionally writes "The
  # joint effect of ..." in paragraph 1 AND "relative excess risk due to
  # interaction (RERI)" in paragraph 3 of the SAME text -- so IA-09's own
  # "no RERI mention nearby" guard was permanently defeated by the engine's
  # own prose, not by a real absence of the RERI concept. All four rules are
  # written for scanning an AUTHOR'S manuscript for these known misreadings
  # (see references/reporting-templates.md), not for auditing this engine's
  # own fixed-wording output, which is why they now require --scan-draft.
  scan_txt <- paste(ctx$scan_text %||% character(0), collapse = " ")
  scan_avail <- nzchar(scan_txt)
  na_scan_txt <- "Not applicable: no user-supplied draft was scanned for this pattern (the engine's own generated Methods/Results text is written to satisfy this module's own house style and can never itself trigger this rule -- see tests/audit-findings.md B-09). Pass --scan-draft PATH with your own manuscript text to check it against this rule."

  has_synergy_words <- scan_avail && grepl("\\b(synerg(y|istic)|biological interaction)\\b", scan_txt, ignore.case = TRUE)
  ia08_trig <- has_synergy_words && isFALSE(ctx$additive_ok)
  rows$IA08 <- .ia_row("IA-08", "high", ia08_trig, if (ia08_trig)
    "The scanned draft uses synergy/synergistic language, but the additive-scale measures were not successfully computed (see IA-01). A synergy claim on a biological (sufficient-cause) framework is an ADDITIVE-scale statement (RERI/AP/S), not a multiplicative one -- see clinical-skills' analyze-stats O14 probe."
    else if (!scan_avail) na_scan_txt
    else "Not triggered: no synergy/synergistic language was found without a computed additive-scale result nearby.")

  ia09_trig <- scan_avail && grepl("\\b(joint effect|combined effect)\\b", scan_txt, ignore.case = TRUE) && !grepl("\\bRERI\\b", scan_txt)
  rows$IA09 <- .ia_row("IA-09", "high", ia09_trig,
    if (ia09_trig) "The scanned draft describes a joint/combined-exposure effect (e.g. OR11 vs the reference) without mentioning RERI nearby. A joint-category effect estimate is NOT the same statement as an interaction -- see clinical-skills' analyze-stats O14 probe (\"'Joint association' via a combined multi-level exposure shows joint categories, not interaction\"); a real published example of this conflation is PMID 38680942."
    else if (!scan_avail) na_scan_txt
    else "Not triggered: no 'joint effect'/'combined effect' language was found unaccompanied by a RERI mention.")

  ia10_pat <- "significant in [^.]*but not (significant )?in [^.]*"
  ia10_trig <- FALSE
  ia10_hits <- character(0)
  if (scan_avail) {
    mm <- gregexpr(ia10_pat, scan_txt, ignore.case = TRUE, perl = TRUE)
    hits <- regmatches(scan_txt, mm)[[1]]
    for (h in hits) if (!grepl("interaction", h, ignore.case = TRUE)) { ia10_trig <- TRUE; ia10_hits <- c(ia10_hits, h) }
  }
  rows$IA10 <- .ia_row("IA-10", "high", ia10_trig, if (ia10_trig) sprintf(
    "A within-stratum significance contrast is stated in the scanned draft without a formal interaction test nearby: %s. This is the difference-in-significance fallacy -- report the formal RERI/AP/S or multiplicative test, not two separate stratum P values.",
    paste(shQuote(ia10_hits), collapse = ", "))
    else if (!scan_avail) na_scan_txt
    else "Not triggered: no bare within-stratum significance contrast (lacking a nearby interaction-test mention) was found.")

  ia11_trig <- scan_avail && grepl("of all cases|cases were caused by the interaction", scan_txt, ignore.case = TRUE)
  rows$IA11 <- .ia_row("IA-11", "high", ia11_trig, if (ia11_trig)
    "The AP sentence in the scanned draft reads as if AP applies to ALL cases in the sample. AP is defined only among participants exposed to BOTH A and B (Knol & VanderWeele 2012); the systematic misreading \"X% of [outcome] cases were caused by the interaction\" appears verbatim in at least two published NHANES papers (see references/reporting-templates.md for the correct sentence)."
    else if (!scan_avail) na_scan_txt
    else "Not triggered: no over-generalised AP sentence was found in the scanned draft.")

  # IA-12: this run's model_spec_hash vs a companion assoc-workflow run's,
  # if the caller supplied one (P1 sec 7 B2). Purely informational unless a
  # comparison hash was actually provided.
  ah <- ctx$assoc_model_spec_hash; th <- ctx$this_model_spec_hash
  if (is.null(ah)) {
    rows$IA12 <- .ia_row("IA-12", "high", FALSE,
      "Not checked: no --assoc-model-spec-hash was supplied to compare against a companion assoc-workflow run. If this analysis and an assoc-workflow run on the same exposure/outcome are meant to share one complete-case set and covariate list (P1 sec 7 B2), pass that run's model_spec_hash explicitly to enable this check.")
  } else {
    ia12_trig <- !identical(ah, th)
    rows$IA12 <- .ia_row("IA-12", "high", ia12_trig, if (ia12_trig) sprintf(
      "This run's model_spec_hash (%s) does NOT match the supplied companion assoc-workflow hash (%s). The two analyses used different covariate sets and/or complete-case rows -- the interaction four-cell table and the companion subgroup forest are not on the same analysis set (P1 sec 7 B2).", th %||% "NA", ah)
      else sprintf("Not triggered: model_spec_hash matches the supplied companion run (%s).", ah))
  }

  # IA-13: sparse Knol cell / near-separation (sparse_or_separation_gate() in
  # interaction_core.R). Added after the module's own build-time audit found
  # NO existing rule caught a converged-but-exploded fit (OR=1496931.28,
  # CI (0.00, Inf), RERI=-2015353.03, all written straight into the draft
  # with QC only flagging the non-blocking IA-05/IA-07). Blocking, same
  # rationale as IA-01/IA-02: the number is not a precise-but-legitimate
  # estimate, it is an artifact of near-empty data.
  gate13 <- ctx$sparse_gate %||% list(triggered = FALSE, reasons = character(0))
  ia13_trig <- isTRUE(gate13$triggered)
  rows$IA13 <- .ia_row("IA-13", "high", ia13_trig, if (ia13_trig) sprintf(
    "At least one Knol-table cell is too sparse, or the fit is close enough to complete/quasi-complete separation, that its point estimate cannot be trusted: %s. A converged glm()/coxph() fit does not rule this out. The draft is withheld until the sparse cell is addressed (collapse or drop the offending stratum, gather more data, or re-run with --force to proceed anyway and report the instability explicitly).",
    paste(gate13$reasons, collapse = "; "))
    else "Not triggered: no Knol-table cell is empty or has fewer than 10 total participants, all confidence-interval bounds are finite, and no fitted ratio exceeds 1e3 (or is below its reciprocal 1e-3).")

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' TRUE if any triggered row is a blocking one and `force` was not given.
qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

#' Render the QC report to markdown lines (write with writeLines()).
render_qc_md <- function(checks, force = FALSE) {
  sev_order <- c("high", "medium", "low")
  lines <- c("# QC guardrail report (IA-01 .. IA-13)", "",
             "Source: research/phase2/P1-interaction-analysis.md section 10.", "")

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
