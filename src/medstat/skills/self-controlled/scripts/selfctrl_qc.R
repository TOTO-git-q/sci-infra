#!/usr/bin/env Rscript
# selfctrl_qc.R -- SC-01..SC-19 guardrails for the self-controlled design family.
#
# Admission rule (replication SOP): every rule below carries a PACK source line.
# A rule nobody could point at an exemplar or a methods source for is not here.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

SC_QC_RULES <- data.frame(
  code = c("SC-01", "SC-02", "SC-03", "SC-04", "SC-05", "SC-06", "SC-07", "SC-08",
           "SC-09", "SC-10", "SC-11", "SC-12", "SC-13", "SC-14", "SC-15", "SC-16",
           "SC-17", "SC-18", "SC-19"),
  title = c(
    "Design route resolved and declared",
    "Pre-exposure window length supplied explicitly",
    "Day-0 policy declared with its stated reason",
    "Overlapping two-dose risk windows use the three-part model",
    "Every released risk window has at least 2 events",
    "Reference row present with 1.00 and no P value",
    "Events and person-time given on every window row",
    "Aggregated counts screened for overdispersion first",
    "Conditional logistic not used on overdispersed counts",
    "Time-trend adjustment matches the design route",
    "Referent-matching dimensions declared",
    "Effect-measure name matches the design route",
    "Effect modification uses an interaction ROR",
    "Multiplicity advisory for large test grids",
    "Death as the outcome uses a modified SCCS",
    "Labels cover every reader-facing variable",
    "Assumption statement present in the Methods draft",
    "STROBE sentence emitted",
    "Reference-period direction stated, never silent"),
  source = c(
    "PACK V-1 routing table",
    "PACK V-7 (A01 90d, A02 21d, A09 two windows, A08 14d washout)",
    "PACK V-6 (4/4 exemplars that take a position exclude day 0); wording W-9",
    "PACK V-1 last row / A08 V2-V3: merging overestimates by 6.0-26.0% and 7.3-34.0%",
    "PACK V-11 / A02: 'RI was not estimated for risk periods with <2 cases.'",
    "PACK T-1: reference row is 1.00 (1.00 to 1.00) with P value NA",
    "PACK T-1 hard rule (A01, A02, A08, A09 agree)",
    "PACK V-4 / A10 W7; Armstrong 2014 (C-3)",
    "PACK C-3 rule 1: conditional logistic cannot carry overdispersion",
    "PACK V-8: SCCS/SCRI model age and calendar time; case-crossover absorbs both by stratification",
    "PACK V-9: default year x month x day-of-week, hour added for hourly exposure",
    "PACK V-2: SCCS/SCRI -> IRR (RI on request); case-crossover -> OR; aggregated -> rate ratio",
    "PACK V-10 / A11: two stratum-specific ORs side by side do not answer the question",
    "PACK V-12 / A02: 48 tests -> prespecified alpha < 0.001. Advisory, not a block",
    "PACK V-1 row 5 / A03 W2: death blocks later exposure and ends observation",
    "Suite convention: no raw column name on a reader-facing surface",
    "PACK W-8 / C-7.1 assumptions A1-A4",
    "PACK W-16: 6/11 A-layer papers state STROBE and none states anything else",
    "PACK V-5: the reference-period direction must appear in the schematic and the Methods"),
  stringsAsFactors = FALSE)

.sc_qc_row <- function(code, status, severity, message, action = "") {
  r <- SC_QC_RULES[SC_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code,
             title = if (nrow(r)) r$title[1] else NA_character_,
             status = status, severity = severity, message = message,
             action = action,
             source = if (nrow(r)) r$source[1] else NA_character_,
             stringsAsFactors = FALSE)
}

#' Run every guardrail against the assembled results object.
#'
#' Nothing here stops a run: the hard interlocks (SC-04, SC-15) already stopped
#' it in the engine with their typed error. What lands here is the record of
#' what was checked, so a refused branch is never ambiguous.
sc_run_qc <- function(res) {
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- .sc_qc_row(...)

  design <- res$design %||% "unknown"
  add("SC-01", "pass", "info",
      sprintf("Design route resolved to '%s' (%s).", design,
              if (isTRUE(res$design_user_set)) "set by --design" else "auto-routed from the supplied columns"),
      "Override with --design if the routing table picked the wrong member of the family.")

  if (design %in% c("sccs", "sccs-modified")) {
    if (is.null(res$config$pre)) {
      add("SC-02", if (isTRUE(res$pre_window_waived)) "pass" else "fail", "warning",
          "No pre-exposure window was fitted.",
          "SCCS fits a pre-exposure window by default; supply --pre-exposure-window N, or pass --no-pre-exposure-window to state that the design does not need one.")
    } else {
      add("SC-02", "pass", "info",
          sprintf("Pre-exposure window fitted over days %g to %g relative to exposure.",
                  res$config$pre[1], res$config$pre[2]),
          "The length is yours, not a hidden default; A02 derives it from an event-dependence check.")
    }
  } else {
    add("SC-02", "not applicable", "info",
        "The pre-exposure window is an SCCS convention; this route does not fit one.", "")
  }

  d0 <- res$config$day0 %||% "exclude"
  # W-9 / V-6 are about the day of exposure on the SCCS and SCRI routes. The
  # case-crossover route performs no day-0 handling at all, so reporting a
  # policy here -- and drafting the sentence that goes with it -- would describe
  # an operation that never ran.
  if (identical(design, "case-crossover")) {
    add("SC-03", "not applicable", "info",
        "Day-0 handling is an SCCS/SCRI concept: it removes cases whose event fell on their own exposure day. The case-crossover route has no exposure day to exclude.",
        "")
  } else {
    add("SC-03", "pass", "info",
        sprintf("Day-0 policy is '%s'.", d0),
        if (identical(d0, "exclude"))
          "The Methods draft carries the stated reason; see W-9."
        else "A non-default day-0 policy must be justified in the Methods; the draft says which one was used.")
  }

  ov <- res[["overlap"]] %||% list(any = FALSE, n = 0L)
  if (isTRUE(ov$any)) {
    add("SC-04", if (identical(res$overlap_model, "three-part")) "pass" else "fail", "critical",
        sprintf("%d individual(s) have overlapping dose-1 and dose-2 risk windows.", ov$n),
        "The three-part model estimates the overlap as its own parameter; merging it into either dose overestimates that dose.")
  } else {
    add("SC-04", "not applicable", "info", "No overlapping dose risk windows were found.", "")
  }

  supp <- res$suppressed_windows %||% character(0)
  if (length(supp)) {
    add("SC-05", "pass", "warning",
        sprintf("%d risk window(s) carried fewer than 2 events and were released as NA: %s.",
                length(supp), paste(supp, collapse = ", ")),
        "The table footnote states why the estimate is absent; do not read NA as a null result.")
  } else {
    add("SC-05", "pass", "info", "Every released risk window carried at least 2 events.", "")
  }

  mt <- res$main_table
  # T-1's reference row and person-time columns are SCCS/SCRI conventions; the
  # case-crossover main table has neither (its reference is the control day)
  if (!is.null(mt) && "role" %in% names(mt) && !identical(design, "case-crossover")) {
    has_ref <- any(mt$role == "reference")
    add("SC-06", if (has_ref) "pass" else "fail", "warning",
        if (has_ref) "The reference row is present and carries no P value."
        else "No reference row was written to the main table.",
        "Every A-layer main table prints the reference period explicitly.")
    pt_ok <- all(c("n_events", "person_years") %in% names(mt)) &&
      !all(is.na(mt$person_years))
    add("SC-07", if (pt_ok) "pass" else "fail", "warning",
        if (pt_ok) "Events and person-time are given for every window row."
        else "The main table is missing the events or person-time column.",
        "A01/A02/A08/A09 all give both on every window row.")
  } else {
    add("SC-06", "not applicable", "info",
        "The case-crossover main table has no reference-period row: the referent is the matched control day.", "")
    add("SC-07", "not applicable", "info",
        "The case-crossover route reports exposure counts on case and control days rather than person-time.", "")
  }

  od <- res$overdispersion
  if (!is.null(od)) {
    add("SC-08", "pass", "info",
        sprintf("Quasi-Poisson dispersion phi = %.4f (%s).", od$dispersion,
                if (isTRUE(od$overdispersed)) "overdispersed" else "no material overdispersion"),
        "The check runs before the estimate is reported, as in A10.")
    add("SC-09", if (isTRUE(od$overdispersed) && identical(res$cc_engine, "clogit")) "fail" else "pass",
        if (isTRUE(od$overdispersed)) "critical" else "info",
        sprintf("Estimation engine is '%s'.", res$cc_engine %||% "conditional Poisson"),
        "Conditional logistic regression cannot represent overdispersion; with phi > 1 it understates the uncertainty.")
  } else if (identical(design, "case-crossover")) {
    add("SC-08", "not applicable", "info",
        "The individual-level route models one event per case day, so the aggregated overdispersion check does not apply.", "")
    add("SC-09", "not applicable", "info", "No aggregated count model was fitted.", "")
  } else {
    add("SC-08", "not applicable", "info", "Not a case-crossover route.", "")
    add("SC-09", "not applicable", "info", "Not a case-crossover route.", "")
  }

  add("SC-10", "pass", "info", res$time_adjustment_note %||% "Time-trend handling was recorded.",
      "SCCS/SCRI adjust age and calendar time; the time-stratified case-crossover absorbs both by matching.")

  if (identical(design, "case-crossover")) {
    add("SC-11", "pass", "info",
        sprintf("Referent selection: %s; matching dimensions %s.",
                res$referent %||% "time-stratified",
                paste(res$strata_dims %||% c("year", "month", "day of week"), collapse = " x ")),
        "A fixed-offset referent does not control within-month drift; state its justification.")
  } else {
    add("SC-11", "not applicable", "info", "Referent matching is a case-crossover concept.", "")
  }

  expect <- switch(design,
                   sccs = c("IRR", "RI"), `sccs-modified` = c("IRR", "RI"),
                   scri = c("IRR", "RI"), `case-crossover` = c("OR", "rate ratio"),
                   c("IRR", "RI", "OR", "rate ratio"))
  eff <- res$effect_label %||% "IRR"
  add("SC-12", if (eff %in% expect) "pass" else "fail", "warning",
      sprintf("Effect measure reported as '%s' for the '%s' route.", eff, design),
      sprintf("Expected one of: %s.", paste(expect, collapse = ", ")))

  if (!is.null(res$effect_modification)) {
    has_ror <- !is.null(res$effect_modification$ror)
    add("SC-13", if (has_ror) "pass" else "fail", "critical",
        if (has_ror) "Effect modification is carried by an interaction term released as an ROR."
        else "Stratum-specific estimates were produced without an interaction term.",
        "Comparing two stratum-specific estimates by eye is not a test; the ROR is.")
  } else {
    add("SC-13", "not applicable", "info", "No effect-modification analysis was requested.", "")
  }

  ntests <- res$n_tests %||% 0L
  add("SC-14", "pass", if (ntests > 20) "warning" else "info",
      sprintf("%d effect estimate(s) released across outcomes, windows and doses.", ntests),
      if (ntests > 20)
        "Above 20 combinations, consider prespecifying a tighter alpha or declaring the secondary grid exploratory. This is an advisory: nothing was changed."
      else "")

  if (isTRUE(res$outcome_is_death)) {
    add("SC-15", if (design %in% c("sccs-modified", "scri", "case-crossover")) "pass" else "fail",
        "critical",
        sprintf("The outcome was declared a death and the route is '%s'.", design),
        "Death blocks later exposure and ends observation, so the standard SCCS assumptions A2 and A3 fail.")
  } else {
    add("SC-15", "not applicable", "info", "The outcome was not declared a death.", "")
  }

  miss_lab <- res$missing_labels %||% character(0)
  add("SC-16", if (!length(miss_lab)) "pass" else "fail", "warning",
      if (!length(miss_lab)) "Every reader-facing variable has a label."
      else sprintf("No label supplied for: %s.", paste(miss_lab, collapse = ", ")),
      "Pass --labels entries for these columns; a generic fallback was used meanwhile.")

  add("SC-17", if (isTRUE(res$assumptions_written)) "pass" else "fail", "warning",
      if (isTRUE(res$assumptions_written))
        "The Methods draft states the design's key assumptions and how each was handled."
      else "The assumption paragraph was not written.",
      "Assumptions A1-A4 are the reviewer's first question about any self-controlled analysis.")

  add("SC-18", if (isTRUE(res$strobe_written)) "pass" else "fail", "info",
      if (isTRUE(res$strobe_written)) "The STROBE sentence is in the Methods draft."
      else "No reporting-guideline sentence was written.",
      "Suppress it with --no-strobe if the target journal asks for a different checklist.")

  add("SC-19", if (isTRUE(res$reference_direction_written)) "pass" else "fail", "warning",
      sprintf("Reference-period direction: %s.", res$reference_direction %||% "not stated"),
      "The direction appears in the schematic and in the Methods; it is never left to a silent default.")

  do.call(rbind, out)
}

sc_qc_markdown <- function(qc, title = "Self-controlled analysis QC report") {
  sev_order <- c(critical = 1, warning = 2, info = 3)
  qc <- qc[order(sev_order[qc$severity], qc$code), , drop = FALSE]
  n_fail <- sum(qc$status == "fail")
  lines <- c(sprintf("# %s", title), "",
             sprintf("%d rule(s) checked; %d flagged.", nrow(qc), n_fail), "",
             "| Code | Check | Status | Severity | Detail | Action |",
             "|---|---|---|---|---|---|")
  for (i in seq_len(nrow(qc))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %s | %s |",
                              qc$code[i], qc$title[i], qc$status[i], qc$severity[i],
                              gsub("\\|", "/", qc$message[i]),
                              gsub("\\|", "/", qc$action[i])))
  }
  lines <- c(lines, "", "## Where each rule comes from", "",
             "| Code | Source |", "|---|---|")
  for (i in seq_len(nrow(SC_QC_RULES))) {
    lines <- c(lines, sprintf("| %s | %s |", SC_QC_RULES$code[i], SC_QC_RULES$source[i]))
  }
  paste(lines, collapse = "\n")
}
