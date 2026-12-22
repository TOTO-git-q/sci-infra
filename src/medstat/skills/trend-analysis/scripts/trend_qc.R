# trend_qc.R -- the TR-01 .. TR-16 guardrail family for the medstat
# `trend-analysis` module. ASCII only on purpose (see trend_core.R's header).
#
# run_qc(ctx) -> a data.frame with one row per rule and columns:
#   id                  "TR-01" ...
#   severity            "high" / "medium" / "low"
#   triggered           logical
#   blocking            logical -- ALWAYS FALSE in this module, see below
#   metric              the observed number the rule compared (NA when none)
#   threshold           the number it was compared against (NA when none)
#   message             what fired (or why it did not), in one paragraph
#   suggested_action    what the analyst should do about it
#
# render_qc_md(checks) -> character vector, write with writeLines().
#
# EVERY rule below turns an ALREADY-DOCUMENTED risk into a mechanical check.
# The per-rule provenance table is references/qc-rules.md; the short form is
# in each rule's comment here. Nothing in this file is a speculative "this
# might go wrong" interception: the sources are this module's own SKILL.md
# Hard rules, references/method-notes.md, references/troubleshooting.md,
# references/reporting-templates.md, tests/audit-findings.md,
# tests/audit-resolution.md and acceptance/reports/trend-analysis-acceptance.md.
#
# WHY THERE IS NO BLOCKING SET. Sibling modules (assoc-workflow, competing-
# risks) withhold the drafted text when a high-severity rule fires, and offer
# --force to override. This module has no --force flag, and this QC family was
# added as a purely ADDITIVE product: it must not change, withhold or reorder
# anything the engine already wrote. `blocking` is therefore kept in the
# schema so a downstream consumer written against the AW/CR shape still parses
# this file's CSV, and is always FALSE. Severity still ranks the findings.

.tr_or <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.TR_IDS <- sprintf("TR-%02d", 1:16)

.tr_row <- function(id, severity, triggered, message, suggested_action = "",
                    metric = NA_real_, threshold = NA_real_) {
  if (!id %in% .TR_IDS) {
    stop(sprintf("MS_INVALID_PARAMETER: '%s' is not a documented TR rule code.", id), call. = FALSE)
  }
  if (!severity %in% c("high", "medium", "low")) {
    stop(sprintf("MS_INVALID_PARAMETER: severity must be high/medium/low, got '%s'.", severity), call. = FALSE)
  }
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered), blocking = FALSE,
             metric = as.numeric(metric), threshold = as.numeric(threshold),
             message = message, suggested_action = suggested_action,
             stringsAsFactors = FALSE)
}

.tr_fmt <- function(x, digits = 3) {
  if (is.null(x) || length(x) == 0 || !is.finite(x)) return("NA")
  trimws(formatC(x, digits = digits, format = "g"))
}

#' ctx: a named list. Every field is optional; a rule whose inputs are absent
#' reports "Not evaluated" rather than erroring.
#'
#'   tt                 the weighted_trend_test() object                 (TR-01)
#'   alpha              significance level                          (TR-01/09)
#'   age_std_used       logical                                      (TR-02/03)
#'   age_std_info       list(renormalized, n_used, n_total)             (TR-03)
#'   jp                 the pooled run_joinpoint() object   (TR-04..09, 16)
#'   run_jp             logical -- was joinpoint requested at all   (TR-04/16)
#'   year_mid           numeric vector of cycle mid-years, any order   (TR-05)
#'   jp_warnings        character vector of warnings raised while the
#'                      joinpoint step ran (NOT muffled -- collected)   (TR-06)
#'   astab              the cycle-level estimate table                  (TR-10)
#'   n_analytic         harmonized complete-case N                      (TR-10)
#'   outcome_type       resolved "binary"/"continuous"                  (TR-11)
#'   outcome_type_given logical -- was --outcome-type supplied           (TR-11)
#'   outcome_n_levels   distinct non-missing outcome values             (TR-11)
#'   unknown_flags      character vector of unrecognised --flags        (TR-12)
#'   strata_var         name or NULL                                    (TR-13)
#'   strata_levels      character vector                                (TR-13)
#'   panel_jp           list of per-level run_joinpoint() objects        (TR-13)
#'   auto_span_codes    cycle codes auto-defaulted to a 1-year span     (TR-14)
#'   lang               "en"/"cn"/"both"                                (TR-15)
#'   cn_contract_evaluated logical -- rendered CN text was checked          (TR-15)
#'   cn_contract_errors character vector of rendered-contract failures      (TR-15)
#'   n_cycles           number of cycles                                (TR-16)
run_qc <- function(ctx) {
  rows <- list()
  alpha <- .tr_or(ctx$alpha, 0.05)
  jp <- ctx$jp
  jp_fitted <- !is.null(jp) && isTRUE(jp$applicable) && (.tr_or(jp$n_breaks, 0L) > 0)

  # ---- TR-01: linear trend and omnibus test disagree ----------------------
  # Source: SKILL.md "The one thing to internalize" + Hard rule 1; method-
  # notes.md "Why three trend-test encodings, not one" (S1.2: linear P=0.849
  # while the 9-df omnibus is P=1.6e-19 on a symmetric rise-then-fall series).
  tt <- ctx$tt
  tr01_eval <- !is.null(tt)
  tr01 <- tr01_eval && isTRUE(tt$discordant)
  rows$TR01 <- .tr_row("TR-01", "high", tr01,
    if (tr01) sprintf(paste0(
      "The linear trend term is not significant (P = %s) while the %s-df omnibus test across cycles is ",
      "(P = %s). A single linear 'P for trend' would print 'no trend' for a pattern that did change ",
      "-- this is the exact discordance SKILL.md's opening section and method-notes.md S1.2 are about."),
      .tr_fmt(tt$linear$p), .tr_or(tt$k, NA) - 1, .tr_fmt(tt$omnibus$p))
    else if (tr01_eval) sprintf(
      "Not triggered: the linear (P = %s) and omnibus (P = %s) tests agree at alpha = %s.",
      .tr_fmt(tt$linear$p), .tr_fmt(tt$omnibus$p), .tr_fmt(alpha))
    else "Not evaluated: no trend-test object was supplied.",
    suggested_action = paste0(
      "Report the linear term AND the omnibus test, say in the text that they disagree, and point the ",
      "reader at the joinpoint segmentation for where the direction changed (SKILL.md Hard rule 1; the ",
      "ready-made sentence is in references/reporting-templates.md, 'Discordant linear-vs-omnibus result')."),
    metric = if (tr01_eval) tt$linear$p else NA_real_, threshold = alpha)

  # ---- TR-02: crude, unstandardized cycle series --------------------------
  # Source: SKILL.md Hard rule 2 and Step 3 ("Age standardization is not
  # optional decoration"); method-notes.md S2.2 -- a constructed zero-true-
  # change scenario in which the unstandardized rate still moved 3.15
  # percentage points, 71% of it pure age-structure drift.
  age_std_used <- isTRUE(ctx$age_std_used)
  rows$TR02 <- .tr_row("TR-02", "high", !age_std_used,
    if (!age_std_used) paste0(
      "No age standardization was performed (no --age-var, or --age-std off), so every cycle-level ",
      "estimate in the table, the figure and the joinpoint fit is a CRUDE weighted estimate. ",
      "method-notes.md S2.2 built two cycles whose true age-specific rates were identical by ",
      "construction and let only the sampled age structure drift: the crude rate still moved +3.15 ",
      "percentage points, of which 71% was age-structure drift alone.")
    else "Not triggered: cycle-level estimates were age-standardized by the direct method.",
    suggested_action = paste0(
      "Either re-run with --age-var so the series is standardized, or keep the drafted Methods sentence ",
      "that says the estimates are crude and never describe them as age-standardized (SKILL.md Hard rule 2)."))

  # ---- TR-03: standard-population weights renormalized --------------------
  # Source: SKILL.md Step 3 ("report that footnote"); method-notes.md
  # ("the distinction belongs in the Methods, not just the CSV footnote");
  # troubleshooting.md's renormalized = TRUE entry; audit-findings.md M4.
  asi <- ctx$age_std_info
  tr03 <- age_std_used && isTRUE(asi$renormalized)
  rows$TR03 <- .tr_row("TR-03", "medium", tr03,
    if (tr03) sprintf(paste0(
      "The analytic sample spans only %s of the %s standard age groups, so the standard-population ",
      "weights were renormalized to the groups present. A renormalized age-standardized estimate ",
      "answers 'how did this restricted population's age-structure-adjusted rate change', and is NOT ",
      "numerically comparable with an estimate standardized against the full standard population."),
      .tr_fmt(asi$n_used, 3), .tr_fmt(.tr_or(asi$n_total, 19), 3))
    else if (age_std_used) "Not triggered: the data span all 19 standard age groups; no renormalization was needed."
    else "Not evaluated: no age standardization was performed in this run.",
    suggested_action = paste0(
      "Keep the renormalization sentence the engine put in Methods and the figure legend; do not compare ",
      "this number against a published full-standard-population rate without saying so."),
    metric = if (tr03) as.numeric(.tr_or(asi$n_used, NA)) else NA_real_,
    threshold = if (age_std_used) as.numeric(.tr_or(asi$n_total, 19)) else NA_real_)

  # ---- TR-04: joinpoint confidence interval not estimable -----------------
  # Source: SKILL.md Step 3 + Hard rule 3 -- "segmented() does not error, it
  # silently hands back a point estimate with a NaN confidence interval"
  # (S3.2's four-point example); troubleshooting.md joinpoint case 3;
  # method-notes.md "Segment-count ceiling".
  reason_txt <- as.character(.tr_or(jp$reason, ""))
  bp <- if (!is.null(jp)) jp$breakpoints else NULL
  n_nonfinite <- if (!is.null(bp) && nrow(bp)) sum(!is.finite(bp$ci_low) | !is.finite(bp$ci_high)) else 0L
  backed_off <- grepl("confidence interval was not estimable", reason_txt, fixed = TRUE)
  tr04_eval <- !is.null(jp)
  tr04 <- tr04_eval && (n_nonfinite > 0 || backed_off)
  rows$TR04 <- .tr_row("TR-04", "high", tr04,
    if (tr04 && n_nonfinite > 0) sprintf(paste0(
      "%d of %d reported joinpoint(s) came back with a non-finite (NaN/Inf) confidence interval. ",
      "segmented() does NOT error on a segment with too few residual degrees of freedom -- it returns a ",
      "clean-looking point estimate whose confint() is NaN (SKILL.md Step 3, S3.2's four-point example). ",
      "A cut-point year with no interval is unidentifiable, not merely imprecise."),
      n_nonfinite, nrow(bp))
    else if (tr04) paste0(
      "Every candidate joinpoint count that was tried produced a non-estimable (NaN) confidence interval, ",
      "so the engine backed off to a straight-line fit rather than publish an unbounded cut-point. ",
      "Reason recorded by the engine: '", reason_txt, "'.")
    else if (tr04_eval && !is.null(bp) && nrow(bp)) sprintf(
      "Not triggered: all %d joinpoint confidence interval(s) are finite.", nrow(bp))
    else if (tr04_eval) "Not triggered: no joinpoint was reported, and the reason given was not a non-estimable confidence interval."
    else "Not evaluated: the joinpoint step did not run.",
    suggested_action = paste0(
      "Never publish a joinpoint whose CI could not be estimated as if it were a clean point estimate ",
      "(SKILL.md Hard rule 3). Do not force it back with a larger --joinpoint-kmax: troubleshooting.md is ",
      "explicit that a NaN interval on a forced fit is an unidentifiable breakpoint, not a hidden trend."),
    metric = if (tr04_eval) as.numeric(n_nonfinite) else NA_real_, threshold = 0)

  # ---- TR-05: the joinpoint year is not localized -------------------------
  # Source: acceptance report F15 (still open) -- the reference run's second
  # breakpoint was reported "at 2015.5" while its 95% CI ran 2011.62-2019.38:
  # 7.8 years, nearly four cycles wide, with the upper bound past the last
  # observed year (2018.5); audit-findings.md M9 (the CI never reaches any
  # drafted sentence); SKILL.md Hard rule 6 (precision beyond what the cycle
  # spacing supports).
  # Threshold: the CI is compared against TWO cycle spacings, i.e. one cycle
  # on either side of the point estimate -- the coarsest resolution at which
  # a stated joinpoint year still identifies a cycle.
  yrs <- sort(as.numeric(.tr_or(ctx$year_mid, numeric(0))))
  spacing <- if (length(yrs) >= 2) stats::median(diff(yrs)) else NA_real_
  tr05_eval <- jp_fitted && !is.null(bp) && nrow(bp) > 0 && is.finite(spacing)
  widths <- if (tr05_eval) (bp$ci_high - bp$ci_low) else numeric(0)
  max_width <- if (any(is.finite(widths))) max(widths[is.finite(widths)]) else NA_real_
  wide <- if (tr05_eval) sum(is.finite(widths) & widths >= 2 * spacing) else 0L
  outside <- if (tr05_eval) sum((is.finite(bp$ci_low) & bp$ci_low < min(yrs) - 1e-6) |
                                (is.finite(bp$ci_high) & bp$ci_high > max(yrs) + 1e-6)) else 0L
  tr05 <- tr05_eval && (wide > 0 || outside > 0)
  rows$TR05 <- .tr_row("TR-05", "high", tr05,
    if (tr05) sprintf(paste0(
      "%d joinpoint confidence interval(s) span at least two cycle intervals (widest = %s years against a ",
      "%s-year cycle spacing) and %d extend beyond the observed period (%s to %s). The drafted Results ",
      "prints the joinpoint YEAR only -- the interval never reaches any sentence (audit-findings.md M9, ",
      "acceptance F15, both still open) -- so a reader sees a precise-looking year that the data do not ",
      "localize to a cycle."),
      max(wide, outside), .tr_fmt(max_width, 3), .tr_fmt(spacing, 3),
      outside, .tr_fmt(min(yrs), 6), .tr_fmt(max(yrs), 6))
    else if (tr05_eval) sprintf(
      "Not triggered: every joinpoint CI is narrower than two cycle intervals (%s years) and lies inside the observed period.",
      .tr_fmt(2 * spacing, 3))
    else "Not evaluated: no joinpoint with an estimable interval was fitted, or fewer than 2 cycles.",
    suggested_action = paste0(
      "Carry the joinpoint's confidence interval into the Results sentence (this module's own template in ",
      "references/reporting-templates.md requires 'at [year(s)] (95% CI, [a]-[b])'), take the interval from ",
      "*_joinpoint_breakpoints.csv, and do not state the year to more precision than the cycle spacing ",
      "supports (SKILL.md Hard rule 6)."),
    metric = if (tr05_eval) max_width else NA_real_,
    threshold = if (is.finite(spacing)) 2 * spacing else NA_real_)

  # ---- TR-06: numerically unstable segmented fit --------------------------
  # Source: audit-findings.md MINOR 9 -- the reference run emits
  # "Warning: Breakpoint estimate(s) outdistanced to allow finite estimates
  # and st.errs" and pins both breakpoints exactly onto observed data points
  # (2005.5, 2015.5); that signal reaches the console only, "not in
  # _results.json, not in the draft". acceptance F15 asks for it to be
  # surfaced as an artefact field.
  warn_txt <- as.character(.tr_or(ctx$jp_warnings, character(0)))
  outdist <- sum(grepl("outdistanced", warn_txt, ignore.case = TRUE))
  pinned <- if (jp_fitted && !is.null(bp) && nrow(bp) && length(yrs)) {
    sum(vapply(bp$year, function(b) any(abs(yrs - b) < 1e-6), logical(1)))
  } else 0L
  tr06_eval <- jp_fitted
  tr06 <- tr06_eval && (outdist > 0 || pinned > 0)
  rows$TR06 <- .tr_row("TR-06", "medium", tr06,
    if (tr06) sprintf(paste0(
      "The segmented fit shows the documented instability signature: %d 'outdistanced' warning(s) from ",
      "segmented, and %d of %d joinpoint(s) sitting exactly on an observed cycle mid-year. These are the ",
      "console-only signals audit-findings.md MINOR 9 recorded on the reference run, where the fit still ",
      "reported a clean-looking year and APC."),
      outdist, pinned, nrow(bp))
    else if (tr06_eval) "Not triggered: segmented raised no 'outdistanced' warning and no joinpoint was pinned exactly onto an observed cycle mid-year."
    else "Not evaluated: no joinpoint was fitted.",
    suggested_action = paste0(
      "Read the console log and *_joinpoint_breakpoints.csv before quoting the year: an outdistanced/pinned ",
      "breakpoint means the optimizer hit the edge of what the series can resolve. Consider reporting the ",
      "segment APCs with an explicit statement that the joinpoint location is not well identified, or ",
      "constraining --joinpoint-kmax to a count the series supports."),
    metric = if (tr06_eval) as.numeric(outdist + pinned) else NA_real_, threshold = 0)

  # ---- TR-07: the two AAPC formulas ---------------------------------------
  # Source: SKILL.md Hard rule 4 ("never report only one of the two when both
  # were computed"); troubleshooting.md, "The two AAPC numbers in *_aapc.csv
  # do not match" -- the POINT ESTIMATES should be numerically identical or
  # extremely close, "if the point estimates themselves differ by more than
  # rounding, something upstream is wrong". Tolerance 0.05 matches the
  # module's own long-standing smoke-test assertion.
  ac <- if (!is.null(jp)) jp$aapc_clegg else NULL
  am <- if (!is.null(jp)) jp$aapc_muggeo else NULL
  tr07_eval <- jp_fitted
  gap <- if (tr07_eval && !is.null(ac) && !is.null(am)) abs(ac$estimate - am$estimate) else NA_real_
  missing_one <- tr07_eval && (is.null(ac) || is.null(am))
  tr07 <- tr07_eval && (missing_one || (is.finite(gap) && gap > 0.05))
  rows$TR07 <- .tr_row("TR-07", "high", tr07,
    if (tr07 && missing_one) sprintf(paste0(
      "Only one of the two AAPC variance formulas is available this run (%s is missing). SKILL.md Hard ",
      "rule 4 forbids reporting one AAPC interval without the other when both are supposed to be computed."),
      if (is.null(ac)) "Clegg et al. 2009" else "segmented::aapc() / Muggeo")
    else if (tr07) sprintf(paste0(
      "The two AAPC POINT estimates differ by %s (Clegg %s vs Muggeo %s), past the %s rounding tolerance. ",
      "The intervals are expected to differ -- that is the whole reason both are reported -- but both point ",
      "estimates are the same segment-length-weighted average of the same fitted slopes, so a real gap ",
      "means something upstream is wrong (troubleshooting.md, 'The two AAPC numbers ... do not match')."),
      .tr_fmt(gap), .tr_fmt(ac$estimate), .tr_fmt(am$estimate), .tr_fmt(0.05))
    else if (tr07_eval) sprintf(
      "Not triggered: the two AAPC point estimates agree to %s (both formulas present, both written to *_aapc.csv).",
      .tr_fmt(gap))
    else "Not evaluated: no joinpoint segmentation was fitted, so no AAPC exists.",
    suggested_action = paste0(
      "Report both AAPC intervals and name the formula that produced each (SKILL.md Hard rule 4). If the ",
      "POINT estimates disagree, do not pick one -- check that both were computed from the same fit before ",
      "using either number."),
    metric = gap, threshold = 0.05)

  # ---- TR-08: raw-scale joinpoint fallback --------------------------------
  # Source: SKILL.md's complex-survey section ("or the raw scale with a
  # warning if any estimate is non-positive"); method-notes.md; audit-
  # findings.md B8/M8 -- on this path apc/aapc are outcome units per year and
  # were previously printed with a percent sign everywhere.
  tr08_eval <- jp_fitted
  tr08 <- tr08_eval && isFALSE(jp$use_log)
  rows$TR08 <- .tr_row("TR-08", "medium", tr08,
    if (tr08) paste0(
      "At least one cycle-level estimate is non-positive, so the joinpoint regression fell back from the ",
      "log scale to the RAW scale. Every 'APC'/'AAPC' number from this run is therefore the outcome's own ",
      "units per year, NOT a percent change (audit-findings.md B8/M8). The engine labels this in the ",
      "`scale` column of *_joinpoint_segments.csv and *_aapc.csv and raised MS_JOINPOINT_RAW_SCALE.")
    else if (tr08_eval) "Not triggered: every cycle-level estimate was positive, so the fit is on the log scale and the APC/AAPC are genuine percent changes per year."
    else "Not evaluated: no joinpoint segmentation was fitted.",
    suggested_action = paste0(
      "Do not attach a percent sign to any APC/AAPC from this run, and say in the text that the trend is in ",
      "outcome units per year. Read the `scale` column of *_joinpoint_segments.csv / *_aapc.csv before ",
      "copying a number into prose."))

  # ---- TR-09: segment CI and P value disagree on significance -------------
  # Source: audit-findings.md M1 -- the segment CI used a z quantile while
  # p_value used t on the segment fit's residual df, so "CI excludes 0" and
  # "P < alpha" disagreed in 105/856 (12.3%) of scanned segments, with both
  # numbers printed in the same table row. Fixed in audit-resolution.md M1
  # (qt for both); this rule is the runtime regression guard.
  seg <- if (!is.null(jp)) jp$segments else NULL
  tr09_eval <- !is.null(seg) && nrow(seg) > 0
  n_mismatch <- if (tr09_eval) {
    sum(((seg$apc_lo > 0) | (seg$apc_hi < 0)) != (seg$p_value < alpha), na.rm = TRUE)
  } else 0L
  tr09 <- tr09_eval && n_mismatch > 0
  rows$TR09 <- .tr_row("TR-09", "high", tr09,
    if (tr09) sprintf(paste0(
      "%d of %d joinpoint segments have a confidence interval and a P value that disagree about ",
      "significance at alpha = %s -- the same table row says one thing with its interval and the opposite ",
      "with its P. This is audit-findings.md M1's defect (CI on a z quantile, P on t); it was fixed by ",
      "putting both on the same t reference distribution, so a trigger here means that fix has regressed."),
      n_mismatch, nrow(seg), .tr_fmt(alpha))
    else if (tr09_eval) sprintf(
      "Not triggered: all %d segment(s) agree between 'CI excludes 0' and 'P < alpha'.", nrow(seg))
    else "Not evaluated: no joinpoint segments were produced.",
    suggested_action = paste0(
      "Treat this as an engine defect, not a data issue: the segment CI and P value must come from the same ",
      "reference distribution (qt on fit2$df.residual). Do not report either number until it is resolved."),
    metric = if (tr09_eval) as.numeric(n_mismatch) else NA_real_, threshold = 0)

  # ---- TR-10: one complete-case set behind every product ------------------
  # Source: SKILL.md's final Hard rule ("Never let the figure, the tables, and
  # the drafted text come from differently specified models ... different
  # complete-case sets"); audit-findings.md M5 (svyglm listwise-deleted to
  # 7500 rows while the plotted series used all 9000, with no N column
  # anywhere); audit-resolution.md M5 (single safe_domain()).
  astab <- ctx$astab
  n_an <- suppressWarnings(as.numeric(.tr_or(ctx$n_analytic, NA_real_)))
  tr10_eval <- !is.null(astab) && "n_unweighted" %in% names(astab) && is.finite(n_an)
  n_series <- if (tr10_eval) sum(astab$n_unweighted, na.rm = TRUE) else NA_real_
  tr10 <- tr10_eval && abs(n_series - n_an) > 0.5
  rows$TR10 <- .tr_row("TR-10", "high", tr10,
    if (tr10) sprintf(paste0(
      "The cycle-level series sums to N = %s while the harmonized complete-case analytic set is N = %s ",
      "(difference %s). The figure/table and the trend test would then describe different populations -- ",
      "exactly the divergence audit-findings.md M5 measured (7500 vs 9000 rows, silently), and a direct ",
      "breach of SKILL.md's final Hard rule."),
      .tr_fmt(n_series, 9), .tr_fmt(n_an, 9), .tr_fmt(n_series - n_an, 9))
    else if (tr10_eval) sprintf(
      "Not triggered: the cycle-level series and the trend test share one complete-case domain (N = %s).",
      .tr_fmt(n_an, 9))
    else "Not evaluated: no cycle-level table with an N column, or no analytic N was supplied.",
    suggested_action = paste0(
      "Treat this as an engine defect: every product must be driven from the single safe_domain() built in ",
      "run_trend.R. Do not reconcile it by hand in the manuscript."),
    metric = n_series, threshold = n_an)

  # ---- TR-11: a two-valued outcome auto-typed as continuous ---------------
  # Source: audit-findings.md MINOR 11 -- "A 1/2-coded binary outcome is
  # silently auto-typed continuous, reported as a 'mean level' with a
  # log-scale APC on values in [1,2]. No warning that a 2-level variable was
  # not treated as binary." Auto-detection only accepts 0/1.
  ot_given <- isTRUE(ctx$outcome_type_given)
  n_lev <- suppressWarnings(as.numeric(.tr_or(ctx$outcome_n_levels, NA_real_)))
  tr11_eval <- is.finite(n_lev)
  tr11 <- tr11_eval && !ot_given && n_lev == 2 && identical(ctx$outcome_type, "continuous")
  rows$TR11 <- .tr_row("TR-11", "high", tr11,
    if (tr11) paste0(
      "The outcome has exactly 2 distinct non-missing values but was auto-typed CONTINUOUS, because ",
      "auto-detection only recognises a 0/1 coding. A 1/2-coded (or 'yes'/'no'-recoded-to-1/2) binary ",
      "variable is then reported as a 'mean level' with a log-scale APC computed on values in [1,2] ",
      "(audit-findings.md MINOR 11).")
    else if (tr11_eval && n_lev == 2 && ot_given) sprintf(
      "Not triggered: the outcome has 2 distinct values and --outcome-type was supplied explicitly ('%s'), so nothing was guessed.",
      .tr_or(ctx$outcome_type, "?"))
    else if (tr11_eval) sprintf("Not triggered: the outcome has %s distinct non-missing values.", .tr_fmt(n_lev, 9))
    else "Not evaluated: the outcome's distinct-value count was not supplied.",
    suggested_action = "Re-run with --outcome-type binary after recoding the outcome to 0/1, or state --outcome-type continuous explicitly if a 2-level score really is meant to be averaged.",
    metric = if (tr11_eval) n_lev else NA_real_, threshold = 2)

  # ---- TR-12: unrecognised command-line flags -----------------------------
  # Source: audit-findings.md MINOR 1 -- "Unknown CLI flags are silently
  # ignored. `--age_var age` (underscore typo) parses into an unread key and
  # the run proceeds with no age standardization; no MS_INVALID_PARAMETER."
  uf <- as.character(.tr_or(ctx$unknown_flags, character(0)))
  tr12 <- length(uf) > 0
  rows$TR12 <- .tr_row("TR-12", "high", tr12,
    if (tr12) sprintf(paste0(
      "%d command-line flag(s) were parsed but never read by this engine: %s. An unread flag changes ",
      "nothing and reports nothing -- audit-findings.md MINOR 1's worked example is '--age_var age' ",
      "(underscore instead of hyphen), which silently produces an entire run with no age standardization ",
      "while looking like a standardized one."),
      length(uf), paste(sprintf("--%s", uf), collapse = ", "))
    else "Not triggered: every supplied flag is one this engine reads.",
    suggested_action = "Check the spelling against `Rscript scripts/run_trend.R --help` and re-run; do not assume an ignored flag was a no-op.",
    metric = as.numeric(length(uf)), threshold = 0)

  # ---- TR-13: per-stratum joinpoint multiplicity --------------------------
  # Source: SKILL.md Step 4 -- "If multiple subgroups are each getting their
  # own joinpoint run (via --strata-var or repeated calls), remember that more
  # subgroups mechanically raises the chance one of them shows a spurious
  # breakpoint by luck; route the P values through this suite's shared
  # p_adjust.R component if that matters for the claim being made (S7 pitfall #5)."
  pj <- ctx$panel_jp
  n_lv_fit <- if (!is.null(pj)) sum(vapply(pj, function(j) isTRUE(j$applicable) && (.tr_or(j$n_breaks, 0L) > 0), logical(1))) else 0L
  n_lv <- length(.tr_or(ctx$strata_levels, character(0)))
  tr13_eval <- !is.null(ctx$strata_var)
  tr13 <- tr13_eval && n_lv >= 2 && n_lv_fit >= 2
  rows$TR13 <- .tr_row("TR-13", "medium", tr13,
    if (tr13) sprintf(paste0(
      "%d of %d levels of '%s' each got their own independent joinpoint run. Every extra subgroup ",
      "mechanically raises the chance that one of them shows a breakpoint by luck alone (SKILL.md Step 4, ",
      "S7 pitfall #5); none of the segment P values in *_joinpoint_segments_by_%s.csv is adjusted for that."),
      n_lv_fit, n_lv, ctx$strata_var, ctx$strata_var)
    else if (tr13_eval) sprintf(
      "Not triggered: %s level(s) of '%s' produced a joinpoint fit, so there is no multi-subgroup selection to correct.",
      n_lv_fit, ctx$strata_var)
    else "Not evaluated: no --strata-var was given.",
    suggested_action = paste0(
      "If a claim rests on which subgroup bent, route the per-stratum segment P values through the suite's ",
      "shared p_adjust.R before making it, and say in the text that the stratified figure is descriptive ",
      "(no between-stratum test is run)."),
    metric = as.numeric(n_lv_fit), threshold = 2)

  # ---- TR-14: guessed merge spans on an unevenly spaced annual series -----
  # Source: audit-findings.md B7 / audit-resolution.md B7 (the plain-4-digit-
  # year auto-default) and troubleshooting.md's plain-year entry: "If the
  # annual rounds are NOT equal-span (e.g., a gap year with no survey round),
  # override with --cycle-weight-map ... naming the true span per code."
  auto_codes <- as.character(.tr_or(ctx$auto_span_codes, character(0)))
  gaps <- if (length(yrs) >= 2) diff(yrs) else numeric(0)
  uneven <- length(gaps) > 0 && (max(gaps) - min(gaps)) > 1e-9
  tr14_eval <- length(auto_codes) > 0
  tr14 <- tr14_eval && uneven
  rows$TR14 <- .tr_row("TR-14", "medium", tr14,
    if (tr14) sprintf(paste0(
      "%d plain-4-digit-year cycle code(s) were auto-defaulted to a 1-year merge span, but the cycle ",
      "mid-years are NOT evenly spaced (gaps range %s to %s years) -- a gap year, a suspended round, or a ",
      "genuinely multi-year round. troubleshooting.md's plain-year entry says to override the span per code ",
      "in that situation rather than accept the 1-year guess."),
      length(auto_codes), .tr_fmt(min(gaps), 3), .tr_fmt(max(gaps), 3))
    else if (tr14_eval) sprintf(
      "Not triggered: %d cycle code(s) took the auto 1-year span and the mid-years are evenly spaced (%s-year gaps), consistent with an annual survey.",
      length(auto_codes), .tr_fmt(if (length(gaps)) gaps[1] else NA_real_, 3))
    else "Not evaluated: no cycle code took the automatic 1-year merge span (spans came from NCHS rules or from --cycle-weight-map).",
    suggested_action = "Supply --cycle-weight-map \"code=span,...\" naming each round's true span in years, then re-run.",
    metric = if (length(gaps)) max(gaps) - min(gaps) else NA_real_, threshold = 0)

  # ---- TR-15: rendered Chinese Results contract regressed ------------------
  # Source: audit-findings.md M6.  The generator was fixed; this rule now
  # examines its rendered-contract result so requesting Chinese output is not
  # itself an error, while a future df/formula/alpha/scale regression is loud.
  lang <- as.character(.tr_or(ctx$lang, "en"))
  tr15_eval <- lang %in% c("cn", "both") && isTRUE(ctx$cn_contract_evaluated)
  tr15_errors <- as.character(.tr_or(ctx$cn_contract_errors, character()))
  tr15 <- tr15_eval && length(tr15_errors) > 0L
  rows$TR15 <- .tr_row("TR-15", "high", tr15,
    if (tr15) sprintf(
      "The rendered Chinese Results section failed its reporting contract: %s.",
      paste(tr15_errors, collapse = ", "))
    else if (tr15_eval) paste0(
      "Not triggered: the rendered Chinese Results section passed the omnibus-df, estimate-scale, ",
      "dual-AAPC, primary-formula, confidence-level, and metric-label checks.")
    else if (lang %in% c("cn", "both"))
      "Not evaluated: Chinese output was requested but no rendered-contract result was supplied to run_qc()."
    else "Not evaluated: no Chinese draft was requested (--lang en).",
    suggested_action = paste0(
      "Stop publication release and investigate results_cn() or its caller; regenerate rather than ",
      "hand-editing the draft after restoring df = k-1, both AAPC formulas, the selected primary ",
      "formula, the actual confidence level, and the correct percent/raw-scale unit."))

  # ---- TR-16: joinpoint attempted below the real cycle floor --------------
  # Source: audit-findings.md MINOR 2 -- SKILL.md and run_trend.R's USAGE both
  # say segmentation is attempted with >=4 cycles, but kmax_feasible =
  # floor((n-4)/2) means no breakpoint is ever attempted below 6 cycles
  # (verified there: n=4 and n=5 both return 0 breaks). troubleshooting.md
  # states the >=6 floor correctly; the other two do not.
  n_cyc <- suppressWarnings(as.numeric(.tr_or(ctx$n_cycles, NA_real_)))
  tr16_eval <- isTRUE(ctx$run_jp) && is.finite(n_cyc)
  tr16 <- tr16_eval && n_cyc < 6
  rows$TR16 <- .tr_row("TR-16", "medium", tr16,
    if (tr16) sprintf(paste0(
      "Joinpoint segmentation was requested with %s cycles, but the engine's segment-count ceiling ",
      "(floor((n-4)/2)) allows 0 breakpoints below 6 cycles, so none was ever attempted. SKILL.md and the ",
      "CLI USAGE both say '>=4 cycles', which is the documented-vs-implemented gap recorded in ",
      "audit-findings.md MINOR 2; troubleshooting.md states the >=6 floor correctly. A '0 joinpoints' ",
      "result here is a design constraint, not evidence that the series does not bend."),
      .tr_fmt(n_cyc, 9))
    else if (tr16_eval) sprintf("Not triggered: %s cycles, at or above the 6-cycle floor at which a breakpoint can be attempted.", .tr_fmt(n_cyc, 9))
    else "Not evaluated: joinpoint segmentation was not requested for this run.",
    suggested_action = "Do not report '0 joinpoints' as a finding at fewer than 6 cycles; say instead that the series was too short for segmentation and report the linear trend only.",
    metric = if (is.finite(n_cyc)) n_cyc else NA_real_, threshold = 6)

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Render the QC report to markdown lines (write with writeLines()).
render_qc_md <- function(checks) {
  sev_order <- c("high", "medium", "low")
  n_trig <- sum(checks$triggered)
  lines <- c(
    "# QC guardrail report (TR-01 .. TR-16)",
    "",
    "Every rule below turns a risk this module had already documented into a mechanical check.",
    "Per-rule provenance: `references/qc-rules.md`.",
    "",
    sprintf("**%d of %d rules triggered on this run.** No rule withholds output: this module has no",
            n_trig, nrow(checks)),
    "`--force` flag and the QC report is an additive product, so `blocking` is always FALSE and",
    "severity is the only ranking. Read the triggered rules before copying any number into prose.",
    "")
  for (sev in sev_order) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", .tr_title_case(sev)), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (sub$triggered[i]) "TRIGGERED" else "pass"
      lines <- c(lines, sprintf("- [%s] **%s**: %s", mark, sub$id[i], sub$message[i]))
      if (sub$triggered[i] && nzchar(sub$suggested_action[i])) {
        lines <- c(lines, sprintf("  - What to do: %s", sub$suggested_action[i]))
      }
      if (sub$triggered[i] && is.finite(sub$metric[i])) {
        lines <- c(lines, sprintf("  - Observed %s against a threshold of %s.",
                                  .tr_fmt(sub$metric[i], 6), .tr_fmt(sub$threshold[i], 6)))
      }
    }
    lines <- c(lines, "")
  }
  lines
}

.tr_title_case <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))
