# cr_qc.R -- the CR-01..CR-06 guardrail engine from
# research/phase2/P1-competing-risks.md. ASCII only (see
# _shared/docs/CONVENTIONS.md rule 2).
#
# run_qc(ctx) -> a data.frame, one row per CR rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds draft/methods.md + draft/results.md
#   unless --force), message (the exact warning prose).
#
# Blocking set: CR-02 (sdHR/csHR misreading scan, sec 4.1: "this cannot be
# turned off, only explicitly overridden") and CR-03 (NHANES cause-of-death
# cycle-granularity collapse, sec 6.2: pools an inconsistently-defined
# outcome across cycles with no visible symptom in the numbers). Every other
# rule is reported but never withholds output -- CR-01/CR-06 are evidence/
# triage rows the report explicitly says must NOT refuse to run (sec 1.1/1.3:
# "these are purely mechanical checks", not "reasons to stop"); CR-04 is a
# structural build-order guarantee this engine enforces by construction, not
# a runtime data condition; CR-05 changes the WORDING of the sdHR sentence
# (handled in cr_report.R) rather than withholding the whole draft.

.CR_BLOCKING_IDS <- c("CR-02", "CR-03")

.cr_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
            blocking = isTRUE(triggered) && id %in% .CR_BLOCKING_IDS,
            message = message, stringsAsFactors = FALSE)
}

#' ctx: a named list.
#'   km_sum_check       list from cr_core.R::km_sum_check() (CR-01)
#'   draft_text         character vector, the full drafted Methods/Results prose (CR-02)
#'   sdhr_reported      logical -- TRUE if any sdHR row was produced this run
#'   absolute_risk_reported  logical -- TRUE if the absolute-risk table was produced
#'   ucod_check         list from cr_core.R::ucod_granularity_check(), or NULL if not applicable
#'   rcs_used           logical -- TRUE if a spline basis was built this run
#'   rcs_knot_check_ok  logical or NA -- result of the pre/post-expansion knot-equality assertion
#'   crossing           list from cr_core.R::cif_crossing(), or NULL
#'   cox_zph_global_p   numeric or NA -- GLOBAL p from cox.zph() on the Fine-Gray model
#'   triage             list from cr_core.R::cr_triage() (CR-06)
run_qc <- function(ctx) {
  rows <- list()

  # ---- CR-01: sum of per-event 1-KM curves exceeds 1 (sec 1.3) ----------
  ksc <- ctx$km_sum_check
  cr01_trig <- !is.null(ksc) && is.finite(ksc$first_km_sum_over_1)
  rows$CR01 <- .cr_row("CR-01", "low", cr01_trig, if (cr01_trig) sprintf(
    "The sum of the per-event 1-KM ('1 minus Kaplan-Meier') curves exceeds 1 by t=%s in THIS dataset (a proper CIF sum never exceeds 1). This is direct evidence -- not an abstract argument -- that 1-KM must not be used to report cumulative incidence here; see the comparison table this run wrote to qc/.",
    format(ksc$first_km_sum_over_1)) else if (!is.null(ksc))
    "Not triggered: within the requested time horizon, the sum of per-event 1-KM curves never exceeded 1 (it still over-estimates the true CIF pointwise -- see the km_vs_cif comparison table -- but the >1 threshold was not crossed in this window)."
    else "Not evaluated: fewer than 2 event types.")

  # ---- CR-02: sdHR/csHR wording-misuse scan (sec 4.1) --------------------
  txt <- paste(ctx$draft_text %||% character(0), collapse = " ")
  bad_pat <- "(-fold|times the risk|times higher risk|risk ratio|relative risk|\\bRR\\b)"
  bad_hits <- character(0)
  if (nzchar(txt)) {
    m <- gregexpr(bad_pat, txt, ignore.case = TRUE, perl = TRUE)
    bad_hits <- unique(regmatches(txt, m)[[1]])
  }
  csh_incidence_pat <- "(cumulative incidence|absolute risk|\\bprobability\\b)"
  csh_bad <- FALSE
  if (nzchar(txt)) {
    # Only a concern in the immediate vicinity of a cause-specific mention;
    # a full-text hit list would false-positive on the Methods definition
    # sentence itself (which legitimately explains what a csHR does NOT
    # mean). Approximated by requiring "cause-specific" within 120 chars.
    idxs <- gregexpr("cause-specific hazard ratio", txt, ignore.case = TRUE, perl = TRUE)[[1]]
    if (idxs[1] > 0) {
      for (i in idxs) {
        window <- substr(txt, max(1, i - 20), min(nchar(txt), i + 140))
        if (grepl(csh_incidence_pat, window, ignore.case = TRUE, perl = TRUE) &&
            !grepl("does not|not directly|not imply", window, ignore.case = TRUE)) csh_bad <- TRUE
      }
    }
  }
  sdhr_no_absrisk <- isTRUE(ctx$sdhr_reported) && !isTRUE(ctx$absolute_risk_reported)
  cr02_trig <- length(bad_hits) > 0 || csh_bad || sdhr_no_absrisk
  cr02_msg <- character(0)
  if (length(bad_hits)) cr02_msg <- c(cr02_msg, sprintf(
    "sdHR-adjacent risk-ratio language found: %s. A subdistribution hazard ratio is not a risk ratio at any single time point (P1 sec 4.1: the true risk ratio moves with time, sdHR is a single constant).",
    paste(shQuote(bad_hits), collapse = ", ")))
  if (csh_bad) cr02_msg <- c(cr02_msg,
    "A cause-specific hazard ratio appears near cumulative-incidence/absolute-risk/probability language without the required disclaimer. csHR direction/significance says nothing about the direction/significance of the effect on CIF (Austin 2017).")
  if (sdhr_no_absrisk) cr02_msg <- c(cr02_msg,
    "A subdistribution hazard ratio (sHR) is reported without an accompanying absolute-risk (CIF) number at a specified time point. P1 sec 4.1's rule cr.sdhr.absolute is mandatory whenever any sdHR is reported.")
  rows$CR02 <- .cr_row("CR-02", "high", cr02_trig, if (cr02_trig) paste(cr02_msg, collapse = " ")
    else "Not triggered: no risk-ratio-style misreading of an sdHR was found, no unqualified csHR-to-incidence claim was found, and every reported sdHR is accompanied by an absolute-risk number.")

  # ---- CR-03: NHANES UCOD_LEADING cycle-granularity collapse (sec 6.2) ---
  uc <- ctx$ucod_check
  cr03_trig <- !is.null(uc) && isTRUE(uc$triggered)
  rows$CR03 <- .cr_row("CR-03", "high", cr03_trig, if (cr03_trig) sprintf(
    "Cause-of-death code granularity is NOT constant across cycles: cycle(s) %s are missing at least one code seen in another pooled cycle (%d distinct code(s) seen overall: %s). Pooling these cycles under one cause-of-death definition silently reclassifies events differently by cycle (P1 sec 6.2 -- the canonical case is NHANES 2015-2018's Linked Mortality File collapsing UCOD_LEADING to {001,002,010}). Redefine the outcome so it is realisable in every pooled cycle (e.g. heart disease alone), or restrict to the cycles with full granularity. See qc/*_ucod_granularity.csv for the exact code set observed in each cycle.",
    paste(uc$collapsed_cycles, collapse = ", "), uc$max_codes_seen, paste(uc$all_codes, collapse = ","))
    else if (!is.null(uc)) sprintf(
    "Not triggered: every pooled cycle shows the same set of %d distinct cause-of-death code(s) -- the outcome definition is realisable consistently across cycles.", uc$max_codes_seen)
    else "Not evaluated: no --cycle-var was given (single-cycle or cycle-naive analysis; this check needs a cycle column to compare across).")

  # ---- CR-04: RCS/quantile basis built before finegray() expansion -------
  # This engine's own code path (run_cmprsk.R) NEVER calls finegray() before
  # rcs_basis()/quantile cut-points are computed and cbind()-ed in -- there
  # is no CLI flag that could reorder this. rcs_knot_check_ok, when supplied,
  # is a runtime double-check (pre- vs post-expansion knot equality) rather
  # than the only line of defense.
  rk <- ctx$rcs_knot_check_ok
  cr04_applicable <- isTRUE(ctx$rcs_used)
  cr04_trig <- cr04_applicable && isFALSE(rk)
  rows$CR04 <- .cr_row("CR-04", "high", cr04_trig, if (cr04_trig)
    "RCS knots recomputed on the finegray()-expanded risk set differ from the ones locked in on the pre-expansion analysis set (P1 sec 7.2: this silently shifts every knot and can move the nonlinear coefficient by double digits with no error). This should be unreachable through this CLI -- if seen, treat it as an engine bug, not a data issue."
    else if (cr04_applicable) "Not triggered: the spline basis was built on the pre-finegray()-expansion analysis set (this run's only code path), and the pre/post-expansion knot-equality assertion passed."
    else "Not applicable: no RCS spline basis was used in this run.")

  # ---- CR-05: CIF crossing + proportional-subdistribution-hazards violation
  cross <- ctx$crossing
  zp <- ctx$cox_zph_global_p
  cr05_trig <- !is.null(cross) && isTRUE(cross$crosses) && is.finite(zp) && zp < 0.001
  rows$CR05 <- .cr_row("CR-05", "high", cr05_trig, if (cr05_trig) sprintf(
    "The cumulative incidence functions being compared cross at approximately t=%s AND the proportional subdistribution hazards assumption is strongly violated (cox.zph GLOBAL P=%s). A single sdHR is a time-weighted average across a period where the effect direction itself reverses and does not summarise the association adequately (P1 sec 8.2). The Results draft below reports cumulative incidence at the prespecified time points instead of a single sdHR for this contrast.",
    format(cross$time), format.pval(zp, digits = 2))
    else if (!is.null(cross)) "Not triggered: no CIF crossing was detected, or the proportional subdistribution hazards assumption was not strongly violated (cox.zph GLOBAL P >= 0.001)."
    else "Not evaluated: crossing/PH diagnostics were not requested for this contrast.")

  # ---- CR-06: Austin >10% competing-event triage (sec 1.1) --------------
  tri <- ctx$triage
  cr06_sev <- if (is.null(tri)) "low" else switch(tri$tier, high = "high", warning = "medium", "low")
  cr06_trig <- !is.null(tri) && tri$tier != "info"
  rows$CR06 <- .cr_row("CR-06", cr06_sev, cr06_trig, if (is.null(tri)) "Not evaluated." else sprintf(
    "Competing events are %.1f%% of all outcomes for the nominated event of interest (n_compete=%d of n_outcomes=%d [n_event=%d + n_compete=%d]; N=%d participants total, including censored). %s",
    tri$pct_compete, tri$n_compete, tri$n_outcomes, tri$n_event, tri$n_compete, tri$n_total,
    if (tri$tier == "high") "This exceeds Austin's >10% threshold (Circulation 2016, PMID 26858290): careful attention to endpoint/method choice is required, and any 1-KM-based product for this outcome is blocked pending an explicit override."
    else if (tri$tier == "warning") "This is in the 5-10% range: proceeding normally, but a sensitivity comparison against the competing-risks-naive (1-KM) estimate is recommended in the write-up."
    else "This is below 5%: 1-KM and CIF are expected to differ only slightly here."))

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
  lines <- c("# QC guardrail report (CR-01 .. CR-06)", "",
            "Source: research/phase2/P1-competing-risks.md.", "")

  blocking_hit <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(blocking_hit)) {
    lines <- c(lines, "## BLOCKING", "",
              if (isTRUE(force))
                "The following rule(s) triggered but the draft was produced anyway because --force was given. This override is recorded in provenance/."
              else
                "The following rule(s) triggered. draft/methods.md and draft/results.md were WITHHELD. Address the finding(s) below, or re-run with --force to proceed anyway (the override is recorded in provenance/).",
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
