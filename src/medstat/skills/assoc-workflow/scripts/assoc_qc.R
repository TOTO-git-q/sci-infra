# assoc_qc.R -- the AW-01..AW-17 guardrail engine from
# research/phase2/P0-assoc-workflow.md sec 5 (itself built off the PLOS
# Biology 2025 critique of formulaic NHANES papers, PMID 40338847). ASCII
# only (see _shared/docs/CONVENTIONS.md rule 2).
#
# run_qc(ctx) -> a data.frame, one row per AW rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds draft/methods.md + draft/results.md
#   unless --force), message (the exact warning prose).
#
# Blocking-rule note: P0 sec 5's closing paragraph names five rules as
# "high severity, default-blocking" (AW-02/05/07/10/16); the AW-09 blocking
# behaviour is separately spelled out in sec 10 MUST rule 7 (subgroups >= 4
# without an explicit FDR opt-in withholds the draft). The report's per-rule
# severity table marks several OTHER rules "high" too (AW-03/04/08/15)
# without listing them in either blocking sentence -- that is a real
# ambiguity in the source report, not something this file invents. The
# resolution taken here (documented, not silent) is: the blocking set is
# exactly {AW-02, AW-05, AW-07, AW-09, AW-10, AW-16}; every other rule,
# "high" severity or not, is reported in qc/warnings.md but never withholds
# output. See references/qc-rules.md for the full rationale.

.AW_BLOCKING_IDS <- c("AW-02", "AW-05", "AW-07", "AW-09", "AW-10", "AW-16")

.aw_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
            blocking = isTRUE(triggered) && id %in% .AW_BLOCKING_IDS,
            message = message, stringsAsFactors = FALSE)
}

#' ctx: a named list. Every field below is optional except where noted;
#' missing fields are treated as "not applicable" (rule does not trigger).
#'
#'   exposure               character(1), required for message text
#'   subgroups               character vector
#'   mediators                character vector
#'   collider                character vector
#'   sensitivity_tokens      character vector (the --sensitivity list)
#'   fdr_auto                TRUE when the route applied the BH correction itself (grouped exposure routes)
#'   model1, model2, model3  character vectors of covariate names
#'   model2_rationale, model3_rationale  character(1) or NULL
#'   design                  "cross-sectional" | "cohort" | "case-control"
#'   cycle_var, cycle_rationale  character(1) or NULL
#'   interaction_tests       data.frame(subgroup, p_interaction, df, method[, p_adjusted, p_adj_method])
#'   small_n_flags           data.frame(subgroup, level, n)
#'   subgroup_missing        data.frame(subgroup, n_overall, n_stratified_sum, n_missing) --
#'                           subgroup_forest_table()'s per-subgroup missing-data tally (AW-04)
#'   min_subgroup_n          integer
#'   sensitivity_table       data.frame with a direction_consistent column
#'   draft_text              character vector, the full drafted prose (scanned
#'                           for causal language / bare subgroup contrasts)
run_qc <- function(ctx) {
  subgroups   <- ctx$subgroups %||% character(0)
  mediators   <- ctx$mediators %||% character(0)
  collider    <- ctx$collider %||% character(0)
  sens_tok    <- ctx$sensitivity_tokens %||% character(0)
  model3      <- ctx$model3 %||% character(0)
  design      <- ctx$design %||% "cross-sectional"
  draft_txt   <- paste(ctx$draft_text %||% character(0), collapse = " ")
  it          <- ctx$interaction_tests
  small_n     <- ctx$small_n_flags
  min_n       <- ctx$min_subgroup_n %||% 100L

  rows <- list()

  # AW-01: single exposure, no subgroups/mediators declared, and a thin
  # Model 3 -- a plausibly multifactorial outcome analysed with almost no
  # adjustment or effect-modification exploration.
  aw01_trig <- length(subgroups) == 0 && length(mediators) == 0 && length(model3) < 5
  rows$AW01 <- .aw_row("AW-01", "medium", aw01_trig, if (aw01_trig)
    "This is a single-exposure analysis of a plausibly multifactorial outcome. Confirm the exposure set and adjustment set reflect a pre-specified causal question, not a convenience search." else
    sprintf("Not triggered: %s.", if (length(subgroups) > 0) "--subgroups was declared"
           else if (length(mediators) > 0) "--mediators was declared"
           else sprintf("Model 3 has %d >= 5 covariates", length(model3))))

  # AW-02: many interaction tests run with no multiplicity correction.
  # BUG HISTORY (audit-findings.md M7): this rule used ONE message string for
  # both the triggered and not-triggered state, so a run that DID pass
  # --sensitivity ...,fdr still printed "[pass] K=N interaction tests were
  # run without multiplicity correction. Re-run with --sensitivity
  # ...,fdr" -- a false statement about a run that had already done exactly
  # that. The other twelve rules always used if/else; this one, AW-09,
  # AW-10, AW-17 (and AW-01, fixed above) did not.
  k_sub <- length(subgroups)
  # A grouped-exposure route refuses --sensitivity, so it applies the BH correction itself (fdr_auto).
  fdr_on <- "fdr" %in% sens_tok || isTRUE(ctx$fdr_auto)
  fdr_how <- if (isTRUE(ctx$fdr_auto)) "Benjamini-Hochberg correction was applied automatically on this exposure route" else "--sensitivity ...,fdr was given"
  aw02_trig <- k_sub > 5 && !fdr_on
  rows$AW02 <- .aw_row("AW-02", "high", aw02_trig, if (aw02_trig) sprintf(
    "K=%d interaction tests were run without multiplicity correction. Re-run with --sensitivity ...,fdr; PLOS Biology 2025 (PMID 40338847) found FDR correction reduced significant NHANES associations from 28 to 13 in a comparable re-analysis.", k_sub)
    else if (k_sub <= 5) sprintf("Not triggered: only K=%d subgroup interaction test(s) were run (threshold is K>5).", k_sub)
    else sprintf("Not triggered: K=%d subgroup interaction tests were run and %s (see tables/*_interaction_tests.csv for the raw and BH-adjusted P values).", k_sub, fdr_how))

  # AW-03: cycles combined/subset with no stated rationale.
  aw03_trig <- !is.null(ctx$cycle_var) && (is.null(ctx$cycle_rationale) || !nzchar(ctx$cycle_rationale %||% ""))
  rows$AW03 <- .aw_row("AW-03", "high", aw03_trig, if (aw03_trig) sprintf(
    "A cycle variable ('%s') is in use without a stated --cycle-rationale. State why (assay changed, questionnaire revised, variable introduced in a later cycle) or drop the cycle-based analysis.",
    ctx$cycle_var) else if (is.null(ctx$cycle_var))
    "Not triggered: no --cycle-var was declared (single-cycle or cycle-naive analysis)." else
    "Not triggered: --cycle-rationale was given.")

  # AW-04: every domain restriction this engine performs carries a label
  # (prep_subset()'s `label` argument is never optional in the call sites
  # that matter) -- but that is a DIFFERENT claim from "the Overall row and
  # every subgroup stratum come from the same analysis set", and this rule
  # used to assert the second while only ever checking the first.
  # BUG HISTORY (audit-findings.md M4): a subgroup variable NOT in Model 3
  # (the usual case) can have its own missingness; prep_analysis()'s
  # complete-case set never accounts for it, so the forest figure's Overall
  # row (N = Model 3 complete cases) and that subgroup's strata (N = Model 3
  # complete cases AND non-missing on the subgroup variable) can silently
  # sit on different analysis sets with no row, note, or flag -- while this
  # rule printed "there is no code path in this CLI that drops rows without
  # one [a recorded label]", which is true of the LABEL but says nothing
  # about the N mismatch. Now actually computed from
  # subgroup_forest_table()'s subgroup_missing data.frame (subgroup,
  # n_overall, n_stratified_sum, n_missing), which run_assoc.R passes
  # through ctx$subgroup_missing.
  sgm <- ctx$subgroup_missing
  aw04_hits <- if (is.data.frame(sgm) && nrow(sgm)) sgm[sgm$n_missing > 0, , drop = FALSE] else
    data.frame(subgroup = character(0), n_missing = integer(0), n_overall = integer(0))
  aw04_trig <- nrow(aw04_hits) > 0
  rows$AW04 <- .aw_row("AW-04", "high", aw04_trig, if (aw04_trig) sprintf(
    "Subgroup variable(s) %s have missing values that are NOT part of the Model 3 adjustment set: %s. Those participants are included in the Overall estimate but silently excluded from every stratum of the affected subgroup(s) -- the Overall diamond and that subgroup's squares in the forest figure are not on the same analysis set. See the header row's own note in tables/*_subgroup_detail.csv, or add the variable to a covariate list if it should drive complete-case exclusion.",
    paste(aw04_hits$subgroup, collapse = ", "),
    paste(sprintf("%s (%d of %d, %.1f%%)", aw04_hits$subgroup, aw04_hits$n_missing, aw04_hits$n_overall,
                 100 * aw04_hits$n_missing / aw04_hits$n_overall), collapse = "; "))
    else if (is.data.frame(sgm) && nrow(sgm))
    "Not triggered: every declared --subgroups variable had zero missing values within the Model 3 complete-case set, so the Overall row and every stratum share the same N. (Every subsetting step this engine performs is also called with an explicit label recorded in provenance/.)"
    else
    "Not triggered: no --subgroups were declared, so there is no Overall-vs-stratum N to compare. (Every subsetting step this engine performs is called with an explicit label recorded in provenance/.)")

  # AW-05: cross-sectional design + causal verbs in the drafted text.
  # `causes?` (built to catch "causes"/"caused"/"causing" as a VERB) also
  # matches the bare noun "cause" as it appears in two extremely common,
  # non-causal epidemiological outcome names: "all-cause mortality" and
  # "cause-specific mortality". BUG HISTORY: introduced-by-feature -- the
  # --labels feature (F-4, acceptance report blocker) lets a user's own
  # display label ("All-cause mortality" is the standard label for a
  # mortstat-type outcome) flow straight into this scan via
  # missing_data_statement()'s variable list, and a hyphen ("All-cause")
  # is a word boundary where an underscore in a raw column name would not
  # be -- so labelling the single most common survival outcome in the
  # field the way every NHANES paper actually writes it would otherwise
  # falsely block every run's draft. Stripped from a SCANNING COPY only;
  # the real draft_txt (and therefore the draft itself) is untouched.
  scan_txt <- draft_txt
  if (nzchar(scan_txt)) {
    scan_txt <- gsub("\\ball-cause\\b", "", scan_txt, ignore.case = TRUE, perl = TRUE)
    scan_txt <- gsub("\\bcause-specific\\b", "", scan_txt, ignore.case = TRUE, perl = TRUE)
  }
  causal_pat <- "\\b(causes?|causing|caused|leads? to|led to|results? in|resulted in)\\b"
  causal_hits <- character(0)
  if (identical(design, "cross-sectional") && nzchar(scan_txt)) {
    m <- gregexpr(causal_pat, scan_txt, ignore.case = TRUE, perl = TRUE)
    causal_hits <- unique(regmatches(scan_txt, m)[[1]])
  }
  aw05_trig <- length(causal_hits) > 0
  rows$AW05 <- .aw_row("AW-05", "high", aw05_trig, if (aw05_trig) sprintf(
    "Causal language detected in a cross-sectional analysis: %s. Replace with association language ('associated with', 'X was linked to a higher/lower Y') unless a causal identification strategy is declared.",
    paste(shQuote(causal_hits), collapse = ", ")) else
    "Not triggered: no causal verb was found in the drafted text (or design is not cross-sectional).")

  # AW-06: no stated rationale per adjustment tier.
  miss_rat <- character(0)
  if (length(ctx$model2 %||% character(0)) && is.null(ctx$model2_rationale)) miss_rat <- c(miss_rat, "Model 2")
  if (length(model3) && is.null(ctx$model3_rationale)) miss_rat <- c(miss_rat, "Model 3")
  aw06_trig <- length(miss_rat) > 0
  rows$AW06 <- .aw_row("AW-06", "medium", aw06_trig, if (aw06_trig) sprintf(
    "%s adjustment set has no stated rationale. Add --model2-rationale/--model3-rationale (e.g. 'Tier 2: sociodemographic confounders per DAG node X').",
    paste(miss_rat, collapse = " and ")) else "Not triggered: a rationale was given for every non-empty adjustment tier.")

  # AW-07: a declared mediator sits inside the Model 3 adjustment set --
  # the Table 2 fallacy (Westreich & Greenland).
  overlap_med <- intersect(mediators, model3)
  aw07_trig <- length(overlap_med) > 0
  rows$AW07 <- .aw_row("AW-07", "high", aw07_trig, if (aw07_trig) sprintf(
    "Variable(s) %s appear in both the Model 3 adjustment set and the declared mediator list. Adjusting for a mediator blocks part of the causal effect and biases interpretation (Westreich & Greenland's Table 2 fallacy). Consider mediation analysis instead of adjustment.",
    paste(overlap_med, collapse = ", ")) else "Not triggered: no declared mediator overlaps the Model 3 adjustment set.")

  # AW-08: a declared collider sits inside any model's adjustment set.
  overlap_col <- intersect(collider, unique(c(ctx$model1 %||% character(0), ctx$model2 %||% character(0), model3)))
  aw08_trig <- length(overlap_col) > 0
  rows$AW08 <- .aw_row("AW-08", "high", aw08_trig, if (aw08_trig) sprintf(
    "Variable(s) %s are flagged as potential colliders and appear in an adjustment set. Adjusting for a collider can induce a spurious association.",
    paste(overlap_col, collapse = ", ")) else "Not triggered: no declared collider overlaps any adjustment set.")

  # AW-09: subgroup count crosses the false-positive-inflation threshold
  # (P0 sec 6: k=4 subgroup interaction tests already inflate the
  # family-wise false-positive rate under the null to ~19.8%).
  # BUG HISTORY (audit-findings.md M7): same single-message bug as AW-02 --
  # a run with K=6 subgroups AND --sensitivity ...,fdr printed "[pass] ...
  # Apply FDR (--sensitivity ...,fdr)" even though FDR had already been
  # applied (see tables/*_interaction_tests.csv's p_adjusted column).
  aw09_trig <- k_sub >= 4 && !fdr_on
  fwer_pct <- if (k_sub > 0) sprintf("%.1f%%", 100 * (1 - (1 - 0.05)^k_sub)) else "0%"
  rows$AW09 <- .aw_row("AW-09", "high", aw09_trig, if (aw09_trig) sprintf(
    "%d subgroup interaction tests inflate the family-wise false-positive rate to approximately %s under the null. Apply FDR (--sensitivity ...,fdr) or pre-register a primary subgroup hypothesis.",
    k_sub, fwer_pct)
    else if (k_sub < 4) sprintf("Not triggered: only %d subgroup interaction test(s) were run (threshold is K>=4, family-wise false-positive rate %s under the null).", k_sub, fwer_pct)
    else sprintf("Not triggered: %d subgroup interaction tests were run (family-wise false-positive rate %s under the null) and %s -- see tables/*_interaction_tests.csv for the raw and BH-adjusted P values.", k_sub, fwer_pct, fdr_how))

  # AW-10: a bare cross-subgroup significance contrast with no nearby
  # P-for-interaction citation. This engine's own results_en() never writes
  # that sentence shape without citing P-interaction next to it, so this is
  # a safety net over the generated text, not the primary control.
  # BUG HISTORY (audit-findings.md M7): the [pass] row used to print the
  # ALARM text unconditionally ("A within-subgroup significance contrast is
  # stated without a formal interaction P value nearby") even when the scan
  # found no such contrast at all.
  aw10_pat <- "significant in [^.]*but not (significant )?in [^.]*"
  aw10_trig <- FALSE
  aw10_hits <- character(0)
  if (nzchar(draft_txt)) {
    mm <- gregexpr(aw10_pat, draft_txt, ignore.case = TRUE, perl = TRUE)
    hits <- regmatches(draft_txt, mm)[[1]]
    for (h in hits) if (!grepl("interaction", h, ignore.case = TRUE)) { aw10_trig <- TRUE; aw10_hits <- c(aw10_hits, h) }
  }
  rows$AW10 <- .aw_row("AW-10", "high", aw10_trig, if (aw10_trig) sprintf(
    "A within-subgroup significance contrast is stated without a formal interaction P value nearby: %s. Effect modification can only be claimed from a significant P for interaction, not from comparing two subgroups' own P values.",
    paste(shQuote(aw10_hits), collapse = ", "))
    else "Not triggered: no bare cross-subgroup significance contrast (lacking a nearby P-for-interaction citation) was found in the drafted text.")

  # AW-11: informational nudge when an interaction actually came out
  # nominally significant -- never blocks.
  sig_mods <- if (is.data.frame(it) && nrow(it)) it$subgroup[!is.na(it$p_interaction) & it$p_interaction < 0.05] else character(0)
  aw11_trig <- length(sig_mods) > 0
  rows$AW11 <- .aw_row("AW-11", "medium", aw11_trig, if (aw11_trig) sprintf(
    "A nominally significant interaction was found for %s. Before interpreting, confirm this subgroup was pre-specified (not one of many explored) and has a stated biological rationale (Sun X et al., BMJ 2010, PMID 20354011; ICEMAN criteria, Schandelmaier et al., CMAJ 2020, DOI 10.1503/cmaj.200077).",
    paste(sig_mods, collapse = ", ")) else "Not triggered: no subgroup interaction test reached nominal significance (P < 0.05).")

  # AW-12: continuous subgroup variables dichotomized at an unstated
  # cut-off. Out of scope for this engine (subgroup columns must already be
  # categorical in the input data -- see references/troubleshooting.md) --
  # recorded as never-triggered-by-this-tool rather than silently omitted.
  rows$AW12 <- .aw_row("AW-12", "medium", FALSE,
    "Not checked by this engine: subgroup columns are consumed as-is (already categorical). If any subgroup was hand-dichotomized upstream of this run, confirm the cut-off is a stated clinical threshold, not an arbitrary median split.")

  # AW-13: informational -- multiplicative vs additive interaction scale.
  aw13_trig <- k_sub > 0
  rows$AW13 <- .aw_row("AW-13", "low", aw13_trig,
    "Only multiplicative-scale interaction (the OR/HR/RR ratio) was tested. For additive-scale interaction (RERI/AP/S), route to the interaction-analysis module.")

  # AW-14: a subgroup level's unweighted N fell under the declared floor.
  aw14_trig <- is.data.frame(small_n) && nrow(small_n) > 0
  rows$AW14 <- .aw_row("AW-14", "medium", aw14_trig, if (aw14_trig) sprintf(
    "Subgroup level(s) below the N=%d floor: %s. The estimate is shown with a wide CI; consider merging categories or noting low precision explicitly in the caption.",
    min_n, paste(sprintf("%s='%s' (N=%d)", small_n$subgroup, small_n$level, small_n$n), collapse = "; ")) else
    sprintf("Not triggered: every subgroup level met the N=%d floor.", min_n))

  # AW-15: surface auxiliary grouping limitations even though they do not
  # block the continuous main models or the draft.
  qi <- ctx$qinfo
  aw15_trig <- isTRUE(qi$skipped) || !is.null(qi$grouping_note)
  rows$AW15 <- .aw_row("AW-15", "high", aw15_trig,
    if (isTRUE(qi$skipped)) paste("Auxiliary grouping skipped:", qi$skip_reason)
    else if (!is.null(qi$grouping_note)) qi$grouping_note
    else "Not triggered: no auxiliary grouping merge or skip was recorded; the Methods draft states the scoring method when a trend test is fitted.")

  # AW-16: a sensitivity scenario disagreed in direction with the primary
  # analysis. This engine's report generator only ever writes 'materially
  # unchanged'/'directionally consistent' when direction_consistent is
  # actually TRUE (see assoc_report.R), so this rule mostly guards against
  # a scenario that could not be automated cleanly, not a lying sentence.
  st <- ctx$sensitivity_table
  aw16_trig <- is.data.frame(st) && any(!is.na(st$direction_consistent) & !st$direction_consistent)
  rows$AW16 <- .aw_row("AW-16", "high", aw16_trig, if (aw16_trig) sprintf(
    "Sensitivity scenario(s) %s show an effect estimate in the opposite direction from the primary analysis. Reconcile before finalizing; do not describe results as unchanged.",
    paste(st$scenario[!is.na(st$direction_consistent) & !st$direction_consistent], collapse = ", ")) else
    "Not triggered: every automated sensitivity scenario with a computable estimate agreed in direction with the primary analysis.")

  # AW-17: no E-value requested.
  # BUG HISTORY (audit-findings.md M7): a run that DID request and compute an
  # E-value still printed "[pass] AW-17: No E-value was requested" -- the
  # exact opposite of what that run did.
  aw17_trig <- !("evalue" %in% sens_tok)
  rows$AW17 <- .aw_row("AW-17", "medium", aw17_trig, if (aw17_trig)
    "No E-value was requested (--sensitivity ...,evalue). Observational associations are now routinely expected to report an unmeasured-confounding sensitivity analysis (VanderWeele & Ding 2017)." else
    "Not triggered: an E-value was requested (--sensitivity ...,evalue) and is reported in the sensitivity table.")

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
  # The heading and the source line widen only when a P3 extension rule
  # (AW-18..AW-43) is actually present, so a legacy run's qc/*_qc.md is
  # byte-for-byte what it was before the extension existed.
  has_ext <- any(checks$id %in% sprintf("AW-%02d", 18:43))
  # P1 item 6: the default-path fit diagnostics (AW-44..AW-46) appear only on a
  # default logistic or Cox run, never together with the opt-in routes.
  has_default <- any(checks$id %in% sprintf("AW-%02d", 44:46))
  n10_ids <- intersect(c("AW-47", "AW-48"), checks$id)
  m3_ids <- intersect(c("AW-49", "AW-50"), checks$id)
  i2_ids <- intersect("AW-51", checks$id)
  lines <- if (has_ext)
    c("# QC guardrail report (AW-01 .. AW-43)", "",
      "Source: research/phase2/P0-assoc-workflow.md sec 5 (PLOS Biology 2025, PMID 40338847);",
      "AW-18..AW-43 from research/phase3/P3-assoc-extensions.md sec 6 (rate and clustered-binary routes).", "")
  else if (has_default)
    c("# QC guardrail report (AW-01 .. AW-17, AW-44 .. AW-46)", "",
      "Source: research/phase2/P0-assoc-workflow.md sec 5 (PLOS Biology 2025, PMID 40338847);",
      "AW-44..AW-46 are report-only fit diagnostics of the Model 3 fit (events per parameter, separation, proportional hazards); they never withhold the draft.", "")
  else
    c("# QC guardrail report (AW-01 .. AW-17)", "",
      "Source: research/phase2/P0-assoc-workflow.md sec 5 (PLOS Biology 2025, PMID 40338847).", "")

  # WP-N10: AW-47 (delayed entry) / AW-48 (NI or equivalence margin rationale)
  # widen the heading only when one of them is present.
  if (length(n10_ids)) {
    lines[1] <- sub("\\)$", paste0(", ", paste(n10_ids, collapse = ", "), ")"), lines[1])
    lines <- append(lines, c(
      "AW-47/AW-48 are the delayed-entry and non-inferiority/equivalence rules (WP-N10); they appear only when --entry-time or --ni-margin/--equivalence-margin is given."),
      after = length(lines) - 1L)
  }

  # WP-M3: AW-49 / AW-50 (grouped exposure routes) widen the heading only when present.
  if (length(m3_ids)) {
    lines[1] <- sub("\\)$", paste0(", ", paste(m3_ids, collapse = ", "), ")"), lines[1])
    lines <- append(lines, c(
      "AW-49/AW-50 are the grouped-exposure rules (WP-M3: thin exposure level, undeclared missing-data level); they appear only with --exposure-type categorical or --exposure-cuts and never withhold the draft."),
      after = length(lines) - 1L)
  }

  # WP-I2: AW-51 (persisted model diagnostics) is present only when it triggered.
  if (length(i2_ids)) {
    lines[1] <- sub("\\)$", paste0(", ", paste(i2_ids, collapse = ", "), ")"), lines[1])
    lines <- append(lines, c(
      "AW-51 reports non-convergence, rank deficiency, non-finite coefficients or standard errors, or detected separation in qc/model_diagnostics.*; it never withholds the draft."),
      after = length(lines) - 1L)
  }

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

# ================== P3 extension: AW-18 .. AW-43 (rate + clustered binary) ===
#
# research/phase3/P3-assoc-extensions.md sec 6. AW-01..AW-17 above keep their
# codes, their severities, their blocking set and their exact legacy prose --
# nothing in this block runs unless run_assoc.R passed --offset or --cluster.
#
# These rows carry three columns the legacy seventeen do not (`metric`,
# `threshold`, `suggested_action`, per the spec's schema). run_assoc.R only
# widens the legacy rows to match when at least one extension row exists, so a
# legacy qc/*_qc.csv keeps its exact original five columns.
#
# Blocking is declared PER RULE here (the legacy .AW_BLOCKING_IDS set is a
# fixed vector because AW-01..AW-17's blocking status is fixed); three of the
# new rules are conditionally blocking, which a fixed id list cannot express:
#   AW-22 blocks only if no supported primary family survived,
#   AW-24 blocks only when negative binomial was explicitly requested,
#   AW-19/AW-26/... block unconditionally as tabled in the spec.

.aw_ext_row <- function(id, severity, triggered, blocking, message,
                        metric = NA_real_, threshold = NA_real_, suggested_action = "") {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && isTRUE(blocking),
             message = message, metric = as.numeric(metric),
             threshold = as.numeric(threshold),
             suggested_action = suggested_action, stringsAsFactors = FALSE)
}

.fmt_n <- function(x, d = 4) if (!is.finite(x)) "not estimable" else format(round(x, d), scientific = FALSE, trim = TRUE)

#' ectx: the extension QC context run_assoc.R assembles. See run_assoc.R's
#' `ectx <- list(...)` construction for the exact shape. Returns a data.frame
#' with one row per extension rule that applies to this run's mode; a pass row
#' always states the observed value and why it passed, never the alarm wording.
run_qc_ext <- function(ectx) {
  if (is.null(ectx)) return(NULL)
  if (is.null(ectx$mode)) return(NULL)
  rows <- list()
  add <- function(...) rows[[length(rows) + 1]] <<- .aw_ext_row(...)

  if (identical(ectx$mode, "default")) {
    for (r in qc_default_path_rows(ectx$diagnostics)) add(r$id, r$severity, r$triggered, FALSE, r$message,
                                                          metric = r$metric, threshold = r$threshold,
                                                          suggested_action = r$suggested_action)
  }

  if (identical(ectx$mode, "rate")) {
    # ---- AW-18: rows lost solely to an unusable exposure-time denominator ---
    n_rm <- ectx$offset_removed %||% 0L
    pct_rm <- ectx$offset_removed_pct %||% 0
    add("AW-18", "medium", pct_rm > 5, FALSE,
        if (pct_rm > 5) sprintf("Offset validity removed %d rows (%.1f%%); rate estimates use only positive finite exposure time.", n_rm, pct_rm)
        else sprintf("Not triggered: offset validity removed %d of the otherwise eligible rows (%.1f%%), at or below the 5%% threshold.", n_rm, pct_rm),
        metric = pct_rm, threshold = 5,
        suggested_action = "Check how the exposure-time denominator was derived; zero, negative and nonfinite person-time cannot enter a log offset.")

    # ---- AW-19: no events at all on the frozen rate rows -------------------
    tot_ev <- ectx$total_events %||% NA_real_
    add("AW-19", "high", is.finite(tot_ev) && tot_ev == 0, TRUE,
        if (is.finite(tot_ev) && tot_ev == 0) "No events remain on the rate-analysis rows; adjusted IRRs are not estimable."
        else sprintf("Not triggered: %s events remain on the rate-analysis rows.", .fmt_n(tot_ev, 0)),
        metric = tot_ev, threshold = 0,
        suggested_action = "Confirm the outcome column holds event COUNTS, not a 0/1 indicator that was filtered to non-cases.")

    # ---- AW-20 / AW-21: sparse crude strata --------------------------------
    ev <- if (is.data.frame(ectx$crude)) ectx$crude$events[ectx$crude$stratum_type != "overall"] else numeric(0)
    n_zero <- sum(ev == 0); n_thin <- sum(ev >= 1 & ev <= 4)
    add("AW-20", "low", n_zero > 0, FALSE,
        if (n_zero > 0) sprintf("%d crude-rate stratum/strata have zero events; exact Poisson upper limits are reported and no stratum was dropped.", n_zero)
        else sprintf("Not triggered: every one of the %d displayed crude-rate strata has at least one event.", length(ev)),
        metric = n_zero, threshold = 0,
        suggested_action = "A zero-event stratum is reported as rate 0 with a one-sided exact upper limit; no continuity correction is added.")
    add("AW-21", "medium", n_thin > 0, FALSE,
        if (n_thin > 0) sprintf("%d crude-rate stratum/strata have fewer than 5 events; exact intervals are expected to be wide.", n_thin)
        else sprintf("Not triggered: every displayed crude-rate stratum with events has at least 5 of them (%d strata checked).", length(ev)),
        metric = n_thin, threshold = 5,
        suggested_action = "Consider fewer exposure groups (--quantiles 3) if the intervals are too wide to interpret.")

    # ---- AW-22 / AW-23: dispersion ----------------------------------------
    phi <- ectx$phi %||% NA_real_
    sel <- ectx$selected_family %||% "unknown"
    supported <- sel %in% c("poisson", "quasipoisson", "negative-binomial")
    add("AW-22", "high", is.finite(phi) && phi > 1.50, !supported,
        if (is.finite(phi) && phi > 1.50)
          sprintf("Pearson dispersion was %s (>1.50); Poisson uncertainty may be understated. Primary family: %s; see count-model diagnostics.", .fmt_n(phi), sel)
        else sprintf("Not triggered: Pearson dispersion was %s, at or below the 1.50 engineering threshold; %s remained the primary family.", .fmt_n(phi), sel),
        metric = phi, threshold = 1.50,
        suggested_action = "Compare the Poisson, quasi-Poisson and negative-binomial rows in tables/*_count_model_diagnostics.csv before quoting a single IRR.")
    add("AW-23", "medium", is.finite(phi) && phi < 0.75, FALSE,
        if (is.finite(phi) && phi < 0.75)
          sprintf("Pearson dispersion was %s (<0.75); the auto route retained Poisson because an underdispersed family is outside this extension.", .fmt_n(phi))
        else sprintf("Not triggered: Pearson dispersion was %s, at or above the 0.75 underdispersion flag.", .fmt_n(phi)),
        metric = phi, threshold = 0.75,
        suggested_action = "Underdispersion usually means the counts are not independent Poisson draws; a conditional or generalised-Poisson model is a separate analysis.")

    # ---- AW-24: negative-binomial instability ------------------------------
    nb <- ectx$nb %||% list(attempted = FALSE, ok = FALSE, reason = "", theta = NA_real_)
    nb_bad <- isTRUE(nb$attempted) && !isTRUE(nb$ok)
    explicit_nb <- identical(ectx$requested_family, "negative-binomial")
    fallback <- if (explicit_nb) "the negative-binomial family was explicitly requested, so no fallback was applied"
                else sprintf("%s was used as the primary family instead", sel)
    add("AW-24", "high", nb_bad, explicit_nb,
        if (nb_bad) sprintf("Negative-binomial fitting was unstable (%s); %s.",
                            if (nzchar(nb$reason %||% "")) nb$reason else "theta was not finite and positive, or the fit did not converge", fallback)
        else if (isTRUE(nb$attempted)) sprintf("Not triggered: the negative-binomial candidate converged with theta = %s.", .fmt_n(nb$theta))
        else "Not triggered: no negative-binomial fit was needed (dispersion did not exceed 1.50 and negative binomial was not explicitly requested).",
        metric = nb$theta %||% NA_real_, threshold = 0,
        suggested_action = "Use --count-family quasipoisson when the negative-binomial likelihood will not settle.")

    # ---- AW-25: Poisson vs negative-binomial disagreement ------------------
    bp <- ectx$beta_poisson %||% NA_real_; bn <- ectx$beta_nb %||% NA_real_
    delta <- if (is.finite(bp) && is.finite(bn)) abs(bp - bn) else NA_real_
    opposite <- is.finite(bp) && is.finite(bn) && sign(bp) * sign(bn) < 0
    aw25 <- is.finite(delta) && (delta > 0.25 || opposite)
    add("AW-25", "high", aw25, TRUE,
        if (aw25) sprintf("Poisson and negative-binomial exposure estimates differed materially (absolute log-IRR difference %s); inspect the variance model before drafting conclusions.", .fmt_n(delta))
        else if (is.finite(delta)) sprintf("Not triggered: the Poisson and negative-binomial exposure log-IRRs agree in sign and differ by %s (threshold 0.25).", .fmt_n(delta))
        else "Not triggered: no converged negative-binomial fit exists to compare against Poisson.",
        metric = delta, threshold = 0.25,
        suggested_action = "A large gap means the mean model, not just the variance model, is sensitive to the count family; report both.")

    # ---- AW-26: excess zeros ----------------------------------------------
    zx <- ectx$zero_excess %||% NA_real_
    add("AW-26", "high", is.finite(zx) && zx > 0.10, TRUE,
        if (is.finite(zx) && zx > 0.10)
          sprintf("Observed zeros exceeded the Poisson expectation by %s; a zero-generating mechanism may be present, but zero-inflated/hurdle models are outside this extension.", .fmt_n(zx, 3))
        else sprintf("Not triggered: the observed zero fraction exceeds the mean Poisson-predicted zero probability by %s, at or below the 0.10 threshold.", .fmt_n(zx, 3)),
        metric = zx, threshold = 0.10,
        suggested_action = "Route a genuine zero-inflation question to a dedicated zero-inflated/hurdle count analysis; this module does not fit one.")
  }

  if (identical(ectx$mode, "cluster")) {
    st <- ectx$structure
    K <- st$K
    meth <- ectx$cluster_method
    is_glmm <- identical(meth, "glmm")
    het <- ectx$het; cvg <- ectx$glmm_conv; gee <- ectx$gee_conv

    # ---- AW-27 / AW-28 / AW-29 / AW-30 / AW-31: cluster count and shape ----
    add("AW-27", "high", K < 10, TRUE,
        if (K < 10) sprintf("Only %d clusters remain; frequentist clustered-binary inference and heterogeneity estimates are unreliable in small-cluster simulations.", K)
        else sprintf("Not triggered: %d clusters remain, at or above the 10-cluster floor (Austin 2010, PMID 20949128).", K),
        metric = K, threshold = 10,
        suggested_action = "With fewer than 10 clusters, treat every clustered estimate as descriptive; a Bayesian or permutation approach is the usual alternative.")
    add("AW-28", "high", !is_glmm && K >= 10 && K < 40, TRUE,
        if (!is_glmm && K >= 10 && K < 40)
          sprintf("GEE used %d clusters; the ordinary robust sandwich can be biased downward with fewer than 40 clusters. No named finite-sample correction was implemented.", K)
        else if (!is_glmm) sprintf("Not triggered: GEE used %d clusters, at or above the 40-cluster small-sample boundary.", K)
        else sprintf("Not triggered: this run used the GLMM route, so the GEE small-sample sandwich boundary does not apply (%d clusters).", K),
        metric = K, threshold = 40,
        suggested_action = "geepack's jack/j1s/fij options are NOT implementations of Mancl-DeRouen, Fay-Graubard or Kauermann-Carroll; do not relabel them as such.")
    add("AW-29", "medium", is_glmm && K >= 10 && K < 50, FALSE,
        if (is_glmm && K >= 10 && K < 50)
          sprintf("The GLMM used %d clusters; random-effect variance, ICC, and MOR may be imprecise. The 50-cluster flag is a conservative simulation-based rule, not a universal cutoff.", K)
        else if (is_glmm) sprintf("Not triggered: the GLMM used %d clusters, at or above the conservative 50-cluster reporting flag.", K)
        else sprintf("Not triggered: this run used the GEE route, which estimates no random-effect variance (%d clusters).", K),
        metric = K, threshold = 50,
        suggested_action = "Moineddin 2007 (PMID 17634107) recommends at least 50 groups in its simulated conditions; later work warns against generic rules.")
    add("AW-30", "high", st$size_min < 5, TRUE,
        if (st$size_min < 5) sprintf("At least one cluster has fewer than 5 observations (minimum %d); random-effect variance estimation is fragile in small-cluster simulations.", st$size_min)
        else sprintf("Not triggered: the smallest cluster holds %d observations, at or above 5.", st$size_min),
        metric = st$size_min, threshold = 5,
        suggested_action = "Consider whether very small clusters are real higher-level units or a coding artefact.")
    add("AW-31", "medium", st$pct_singleton > 20, FALSE,
        if (st$pct_singleton > 20) sprintf("%.1f%% of clusters are singletons; they add little within-cluster correlation information.", st$pct_singleton)
        else sprintf("Not triggered: %.1f%% of clusters are singletons, at or below the 20%% threshold (%d of %d).", st$pct_singleton, st$n_singleton, K),
        metric = st$pct_singleton, threshold = 20,
        suggested_action = "Singleton clusters contribute to the fixed effects but carry no within-cluster contrast.")

    # ---- AW-32: outcome classes -------------------------------------------
    # RULING: a single observed outcome class is caught in run_assoc.R's
    # preflight as a hard MS_INVALID_PARAMETER that quotes this rule's exact
    # message, because no clustered logistic fit -- and therefore no QC report
    # built off one -- can exist in that state. This row is consequently
    # always a pass in a run that got far enough to produce a QC report; the
    # triggered branch is exercised by the preflight error's own test.
    add("AW-32", "high", FALSE, TRUE,
        sprintf("Not triggered: both outcome classes are present on the analysis rows (%d events, %d non-events). A single observed class is refused earlier, in preflight, with the AW-32 message.",
                st$n_events, st$n_nonevents),
        metric = min(st$n_events, st$n_nonevents), threshold = 1,
        suggested_action = "")

    # ---- AW-33: constant-outcome clusters ----------------------------------
    add("AW-33", "medium", st$pct_constant > 50, FALSE,
        if (st$pct_constant > 50) sprintf("%.1f%% of clusters contain only one outcome class; within-cluster information is sparse and method assumptions need review.", st$pct_constant)
        else sprintf("Not triggered: %.1f%% of clusters contain only one outcome class, at or below the 50%% threshold (%d of %d clusters contain both).", st$pct_constant, st$n_clusters_both, K),
        metric = st$pct_constant, threshold = 50,
        suggested_action = "A conditional/fixed-effects analysis would discard every constant cluster entirely; that is a different estimand, not a repair.")

    # ---- AW-34: separation / sparsity --------------------------------------
    sep <- ectx$separation %||% list(triggered = FALSE, detail = "not evaluated")
    add("AW-34", "high", isTRUE(sep$triggered), TRUE,
        if (isTRUE(sep$triggered)) sprintf("Extreme or nonfinite logistic estimates suggest separation/sparsity (%s); do not interpret the OR without remediation.", sep$detail)
        else sprintf("Not triggered: %s.", sep$detail),
        metric = NA_real_, threshold = 10,
        suggested_action = "Firth penalisation (Heinze 2002, PMID 12210625) is the standard remedy, and is a separate analysis from this module.")

    # ---- AW-35 / AW-36: GEE-only rules -------------------------------------
    gee_bad <- !is_glmm && (!is.finite(gee$error_code %||% NA_real_) || (gee$error_code %||% 1) != 0 ||
                            !isTRUE(gee$finite) || !isTRUE(gee$se_available))
    gee_detail <- if (is_glmm) "" else paste(c(
      sprintf("geese error code %s", .fmt_n(gee$error_code, 0)),
      if (!isTRUE(gee$finite)) "nonfinite coefficients or covariance",
      if (!isTRUE(gee$se_available)) sprintf("the requested std.err='%s' matrix was not computed", gee$se_type)),
      collapse = "; ")
    add("AW-35", "high", gee_bad, TRUE,
        if (gee_bad) sprintf("GEE did not produce a valid robust fit (%s); clustered marginal inference is withheld.", gee_detail)
        else if (!is_glmm) sprintf("Not triggered: %s, all coefficients and the robust covariance are finite.", gee_detail)
        else "Not triggered: this run used the GLMM route, so no GEE robust fit was attempted.",
        metric = if (is_glmm) NA_real_ else gee$error_code %||% NA_real_, threshold = 0,
        suggested_action = "Re-check the cluster ID coding; geepack needs contiguous IDs, which this engine enforces by sorting.")
    aw <- if (is_glmm) NA_real_ else gee$alpha_working %||% NA_real_
    add("AW-36", "high", is.finite(aw) && abs(aw) >= 0.95, TRUE,
        if (is.finite(aw) && abs(aw) >= 0.95)
          sprintf("The exchangeable working correlation was at/near a boundary (alpha=%s); inspect cluster coding and model stability.", .fmt_n(aw))
        else if (!is_glmm) sprintf("Not triggered: the exchangeable working correlation was %s, inside its feasible range and away from the 0.95 boundary. It is a working-correlation estimate, not an ICC.", .fmt_n(aw))
        else "Not triggered: this run used the GLMM route, which has no working correlation parameter.",
        metric = aw, threshold = 0.95,
        suggested_action = "An alpha at the boundary usually means one enormous cluster or an ID column that is really a row identifier.")

    # ---- AW-37 .. AW-41: GLMM-only rules -----------------------------------
    code <- if (is_glmm) cvg$code %||% NA_real_ else NA_real_
    msgs <- if (is_glmm) cvg$messages %||% character(0) else character(0)
    aw37 <- is_glmm && ((is.finite(code) && code != 0) || length(msgs) > 0)
    add("AW-37", "high", aw37, TRUE,
        if (aw37) sprintf("The GLMM optimizer reported nonconvergence (%s); estimates remain diagnostic only.",
                          paste(c(sprintf("optimizer code %s", .fmt_n(code, 0)), msgs), collapse = "; "))
        else if (is_glmm) sprintf("Not triggered: the %s optimizer returned code %s with no convergence message.", cvg$optimizer %||% "primary", .fmt_n(code, 0))
        else "Not triggered: this run used the GEE route, which has no lme4 optimizer to audit.",
        metric = code, threshold = 0,
        suggested_action = "Rescale continuous covariates before blaming the optimizer; lme4's own advice is to check predictor scaling first.")
    gr <- if (is_glmm) cvg$max_scaled_gradient %||% NA_real_ else NA_real_
    hs <- if (is_glmm) cvg$hessian_status %||% "unavailable" else "not applicable"
    aw38 <- is_glmm && ((is.finite(gr) && gr > 0.002) || !identical(hs, "positive-definite"))
    add("AW-38", "high", aw38, TRUE,
        if (aw38) sprintf("GLMM derivative diagnostics failed (max scaled gradient %s; Hessian %s).", .fmt_n(gr, 6), hs)
        else if (is_glmm) sprintf("Not triggered: maximum scaled gradient was %s (threshold 0.002) and the Hessian is %s.", .fmt_n(gr, 6), hs)
        else "Not triggered: this run used the GEE route, which has no likelihood derivatives to audit.",
        metric = gr, threshold = 0.002,
        suggested_action = "A large scaled gradient means the reported maximum is not a maximum; do not quote the ICC from such a fit.")
    sing <- if (is_glmm) isTRUE(cvg$singular) else FALSE
    vv <- if (is_glmm) cvg$random_variance %||% NA_real_ else NA_real_
    aw39 <- is_glmm && (sing || (is.finite(vv) && vv < 1e-6))
    add("AW-39", "high", aw39, TRUE,
        if (aw39) "The random-intercept fit is singular/on the variance boundary; ICC and MOR do not support a stable heterogeneity claim."
        else if (is_glmm) sprintf("Not triggered: isSingular(tol=1e-4) is FALSE and the random-intercept variance is %s.", .fmt_n(vv, 6))
        else "Not triggered: this run used the GEE route, which estimates no random-intercept variance.",
        metric = vv, threshold = 1e-6,
        suggested_action = "A variance pinned at zero means the data carry no detectable between-cluster heterogeneity at this sample size.")
    aw40 <- is_glmm && !isTRUE(het$profile_ok)
    add("AW-40", "medium", aw40, FALSE,
        if (aw40) sprintf("The random-effect profile interval failed (%s); ICC/MOR point estimates are shown without confidence limits.",
                          if (nzchar(het$profile_message %||% "")) het$profile_message else "the profile did not return a usable interval")
        else if (is_glmm) sprintf("Not triggered: the profile-likelihood interval for the random-intercept SD returned monotone finite endpoints (%s to %s).",
                                  .fmt_n(het$sd_low, 4), .fmt_n(het$sd_high, 4))
        else "Not triggered: this run used the GEE route, for which no ICC/MOR interval is defined.",
        metric = NA_real_, threshold = NA_real_,
        suggested_action = "An unlabelled Wald interval is never substituted for a failed profile.")
    oc <- ectx$optimizer_check
    bd <- if (!is.null(oc)) oc$beta_delta %||% NA_real_ else NA_real_
    sdd <- if (!is.null(oc)) oc$sd_delta_pct %||% NA_real_ else NA_real_
    aw41 <- !is.null(oc) && isTRUE(oc$available) && ((is.finite(bd) && bd > 0.10) || (is.finite(sdd) && sdd > 20))
    add("AW-41", "high", aw41, TRUE,
        if (aw41) sprintf("GLMM estimates were optimizer-sensitive (log-OR difference %s; random-SD relative difference %s%%); conclusions are withheld.", .fmt_n(bd), .fmt_n(sdd, 1))
        else if (!is.null(oc) && isTRUE(oc$available)) sprintf("Not triggered: refitting with %s moved the exposure log-OR by %s (threshold 0.10) and the random-effect SD by %s%% (threshold 20%%).", oc$optimizer, .fmt_n(bd), .fmt_n(sdd, 1))
        else if (is_glmm) "Not triggered: the primary optimizer produced no warning, so no alternative-optimizer comparison was required."
        else "Not triggered: this run used the GEE route, which has no lme4 optimizer to compare.",
        metric = bd, threshold = 0.10,
        suggested_action = "Optimizer sensitivity is a symptom of a flat likelihood, usually from too few clusters or a near-boundary variance.")

    # ---- AW-42: rows lost solely to a missing cluster ID -------------------
    n_rm <- ectx$cluster_removed %||% 0L
    pct_rm <- ectx$cluster_removed_pct %||% 0
    add("AW-42", "medium", pct_rm > 5, FALSE,
        if (pct_rm > 5) sprintf("Missing cluster IDs removed %d rows (%.1f%%); cluster membership is required for all fitted rows.", n_rm, pct_rm)
        else sprintf("Not triggered: missing cluster IDs removed %d of the otherwise eligible rows (%.1f%%), at or below the 5%% threshold.", n_rm, pct_rm),
        metric = pct_rm, threshold = 5,
        suggested_action = "A row with no cluster cannot contribute to a within-cluster contrast and is never imputed into one.")

    # ---- AW-43: events per fixed-effect parameter --------------------------
    # Computed by events_per_parameter() (assoc_core.R), shared with AW-44.
    np <- ectx$n_fixed_params %||% NA_real_
    .epv43 <- events_per_parameter(st$n_events, st$n_nonevents, np, "logistic")
    limiting <- .epv43$limiting
    ratio <- .epv43$ratio
    add("AW-43", "high", is.finite(ratio) && ratio < 10, TRUE,
        if (is.finite(ratio) && ratio < 10)
          sprintf("There are fewer than 10 %s per fixed-effect parameter (%s); sparse-event bias and unstable inference are likely.", limiting, .fmt_n(ratio, 2))
        else sprintf("Not triggered: there are %s %s per fixed-effect parameter (%d %s over %s parameters), at or above 10.",
                     .fmt_n(ratio, 2), limiting, min(st$n_events, st$n_nonevents), limiting, .fmt_n(np, 0)),
        metric = ratio, threshold = 10,
        suggested_action = "Drop covariates, or report the analysis as exploratory; a random intercept does not rescue a sparse fixed-effect design.")
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ============ P1 item 6: default-path fit diagnostics (AW-44 .. AW-46) ======
#
# research/p1-0927/PLAN.md item 6. Report-only rows for the DEFAULT logistic
# and Cox paths, built from default_fit_diagnostics() (assoc_core.R). They
# reuse the logic of AW-43 (events per parameter), AW-34 (separation) and
# rcs-analysis RC-15 (proportional hazards), but carry their own ids because
# the cluster-route rules block the draft and these never do. AW-46 exists
# only on a Cox run. See references/qc-rules.md.

.fmt_p <- function(p) format.pval(p, digits = 3, eps = 1e-4)

qc_default_path_rows <- function(dg) {
  if (is.null(dg)) return(list())
  is_cox <- identical(dg$outcome_type, "cox")
  ratio_word <- if (is_cox) "hazard ratio" else "odds ratio"
  err_all <- dg$errors$all
  rows <- list()
  row <- function(id, severity, triggered, message, metric = NA_real_, threshold = NA_real_,
                  suggested_action = "") {
    rows[[length(rows) + 1]] <<- list(id = id, severity = severity, triggered = isTRUE(triggered),
                                      message = message, metric = metric, threshold = threshold,
                                      suggested_action = suggested_action)
  }

  # ---- AW-44: events per parameter (AW-43 logic) --------------------------
  e <- dg$epv
  if (is.null(e) || !is.finite(e$ratio)) {
    row("AW-44", "medium", FALSE,
        sprintf("Not assessed: events per parameter could not be computed for Model 3 (%s).",
                dg$errors$epv %||% err_all %||% "no parameter count was available"),
        threshold = 10)
  } else {
    unw <- if (isTRUE(dg$survey)) " (unweighted counts)" else ""
    denom <- if (is_cox) sprintf("%d events over %d parameters%s", as.integer(e$count), as.integer(e$n_params), unw)
             else sprintf("%d %s over %d parameters excluding the intercept%s", as.integer(e$count), e$limiting,
                          as.integer(e$n_params), unw)
    qnote <- if (is.finite(e$ratio_quantile))
      sprintf(" The quartile version of Model 3 has %s per parameter.", .fmt_n(e$ratio_quantile, 1)) else ""
    trig <- e$ratio < 10
    row("AW-44", "medium", trig,
        if (trig) sprintf("Model 3 has %s %s per parameter (%s), below 10. Adjusted estimates may be biased away from the null and their confidence intervals unreliable (Peduzzi et al. 1995, PMID 8543964; 1996, PMID 8970487).%s",
                          .fmt_n(e$ratio, 1), e$limiting, denom, qnote)
        else sprintf("Not triggered: Model 3 has %s %s per parameter (%s), at or above 10.%s",
                     .fmt_n(e$ratio, 1), e$limiting, denom, qnote),
        metric = e$ratio, threshold = 10,
        suggested_action = if (trig) "Use a smaller pre-specified adjustment set, or describe the adjusted estimates as imprecise. Ten per parameter is a rough guide, not a validity threshold (Vittinghoff and McCulloch 2007, PMID 17182981)." else "")
  }

  # ---- AW-45: separation screen (AW-34 logic) -----------------------------
  s <- dg$separation
  if (is.null(s) || !isTRUE(s$ok)) {
    row("AW-45", "high", !is.null(s),
        if (!is.null(s)) "Model 3 coefficients could not be extracted, so separation could not be ruled out."
        else sprintf("Not assessed: the separation screen could not be run on Model 3 (%s).",
                     dg$errors$separation %||% err_all %||% "unknown error"),
        threshold = 10)
  } else {
    parts <- c(
      if (isTRUE(s$big)) sprintf("absolute coefficient above 10 on the log scale for %s (largest %s)",
                                 paste(s$big_terms, collapse = ", "), .fmt_n(s$maxb, 2)),
      if (isTRUE(s$bad_se)) sprintf("nonfinite standard error for %s", paste(s$bad_se_terms, collapse = ", ")),
      if (isTRUE(s$extreme_fit)) "every fitted probability at 0 or 1",
      if (length(s$quantile_levels_bad)) sprintf("extreme or non-estimable %s for %s group(s) %s",
                                                 ratio_word, dg$group_noun %||% "quartile", paste(s$quantile_levels_bad, collapse = ", ")))
    trig <- length(parts) > 0
    what <- if (is_cox) "separation (monotone likelihood)" else "separation"
    row("AW-45", "high", trig,
        if (trig) sprintf("Model 3 shows signs of %s: %s. The affected estimates cannot be interpreted as reported. This usually means a covariate level or exposure group in which (almost) every participant %s. A large coefficient can also be genuine when a covariate is on a very small measurement scale.",
                          what, paste(parts, collapse = "; "),
                          if (is_cox) "has the event, or none does" else "has the same outcome")
        else sprintf("Not triggered: the largest absolute Model 3 coefficient is %s (threshold 10 on the log scale), every standard error is finite%s, and every %s %s is finite.",
                     .fmt_n(s$maxb, 2), if (is_cox) "" else ", fitted probabilities are not all at 0 or 1",
                     if (is.null(dg$group_noun)) "quartile-group" else "exposure-level", ratio_word),
        metric = s$maxb, threshold = 10,
        suggested_action = if (!trig) "" else if (is_cox)
          "Merge sparse categories, or fit a Firth-penalised Cox model (Heinze and Schemper 2001, PMID 11252585); that is a separate analysis from this module."
          else "Merge sparse categories, or fit Firth-penalised logistic regression (Heinze and Schemper 2002, PMID 12210625); that is a separate analysis from this module.")
  }

  # ---- AW-46: proportional hazards (rcs-analysis RC-15 logic), Cox only ----
  if (is_cox) {
    ph <- dg$ph
    if (is.null(ph)) {
      row("AW-46", "high", FALSE,
          sprintf("Not assessed: the proportional hazards test could not be run on Model 3 (%s).",
                  dg$errors$ph %||% err_all %||% "unknown error"),
          threshold = 0.05)
    } else if (!isTRUE(ph$assessed) && identical(ph$reason, "survey")) {
      row("AW-46", "high", TRUE,
          "The proportional hazards assumption was not assessed. cox.zph() is not valid on a survey-weighted Cox fit (on a validation run it returned a global P of exactly 1.000 where the unweighted fit gave 0.289), so it is not run here. Do not state in Methods that proportional hazards was checked.",
          threshold = 0.05,
          suggested_action = "Assess proportional hazards under the same design, for example with a time interaction or a stratified model (see survival-nonph), and say in Methods which was done.")
    } else if (!isTRUE(ph$assessed)) {
      row("AW-46", "high", FALSE,
          sprintf("Not assessed: cox.zph() did not return a result for Model 3 (%s).", ph$reason),
          threshold = 0.05)
    } else {
      gp <- ph$global_p
      viol_txt <- if (length(ph$violating)) {
        tv <- ph$terms[ph$terms$term %in% ph$violating, , drop = FALSE]
        paste(sprintf("%s (P = %s)", tv$term, .fmt_p(tv$p)), collapse = ", ")
      } else ""
      exp_hit <- !is.null(dg$exposure) && dg$exposure %in% ph$violating
      trig <- is.finite(gp) && gp < 0.05
      row("AW-46", "high", trig,
          if (trig) sprintf("The proportional hazards assumption is questionable for Model 3: global scaled-Schoenfeld P = %s (< 0.05). %s A single hazard ratio averages an effect that changes over follow-up.",
                            .fmt_p(gp),
                            if (nzchar(viol_txt)) sprintf("Covariates with P < 0.05: %s%s.", viol_txt,
                                                          if (exp_hit) sprintf("; this includes the exposure (%s)", dg$exposure) else "")
                            else "No single covariate reached P < 0.05; the departure is spread across terms.")
          else if (is.finite(gp) && nzchar(viol_txt))
            sprintf("Not triggered: global scaled-Schoenfeld P = %s. Individual covariates with P < 0.05: %s%s.",
                    .fmt_p(gp), viol_txt,
                    if (exp_hit) sprintf(" (this includes the exposure, %s; consider survival-nonph)", dg$exposure) else "")
          else if (is.finite(gp)) sprintf("Not triggered: global scaled-Schoenfeld P = %s; no covariate had P < 0.05.", .fmt_p(gp))
          else "Not triggered: the proportional hazards test did not return a global P value.",
          metric = gp, threshold = 0.05,
          suggested_action = if (trig) "Stratify on the offending covariate, add a time interaction, or report a time-varying analysis (see survival-nonph)." else "")
    }
  }
  rows
}

# ======= WP-I2: AW-51 (persisted model diagnostics) =======
#
# Report-only (never blocks), appended only when it triggers, like AW-44..AW-46.
# The records come from _shared/scripts/model_diagnostics.R (md_fit_record):
# non-convergence, a rank-deficient design, non-finite coefficients or standard
# errors, or complete/quasi-complete separation found by the signed-design
# feasibility LP. Sources: Albert A, Anderson JA. Biometrika 1984;71:1-10 (when
# a logistic MLE exists); Konis K. DPhil thesis, University of Oxford, 2007
# (the linear-programming check); Heinze G, Schemper M. Stat Med
# 2002;21:2409-19 (consequences of separation); R help(glm.control) and
# help(coxph.control) for the convergence flags.
run_qc_modeldiag <- function(ctx) {
  recs <- ctx$records
  if (!length(recs)) return(NULL)
  pr <- md_problems(recs)
  if (!nrow(pr)) return(NULL)
  detail <- paste(sprintf("%s: %s", pr$analysis_id, pr$issue), collapse = "; ")
  out <- .aw_ext_row("AW-51", "high", TRUE, FALSE,
    sprintf(paste0("Model fit diagnostics flagged a problem (%s). Estimates from an affected model are unreliable: ",
                   "see qc/model_diagnostics.csv for the full record and report the fit as unstable rather than quoting its interval."),
            detail),
    metric = nrow(pr), threshold = 0,
    suggested_action = "Simplify the model, collapse sparse levels, or use a penalised (Firth) fit; do not report the affected estimate as if it were stable.")
  rownames(out) <- NULL
  out
}

# ======= WP-N10: AW-47 (delayed entry) and AW-48 (NI / equivalence margin) =======
#
# Both rows use the extension schema (metric / threshold / suggested_action), so
# run_assoc.R widens the legacy rows to match whenever one of them is present.
# The spec asked for AW-18 / AW-19; those ids already belong to the rate route
# (AW-18..AW-26) and the cluster route (AW-27..AW-46), so the next free ids are
# used instead.
run_qc_n10 <- function(ctx) {
  rows <- list()
  add <- function(...) rows[[length(rows) + 1]] <<- .aw_ext_row(...)
  en <- ctx$entry
  if (!is.null(en)) {
    nr <- en$n_at_risk; thr <- en$threshold %||% 10
    if (!is.finite(nr)) {
      add("AW-47", "medium", FALSE, FALSE,
          "Not assessed: the analysis set has no events, so there is no first event time at which to count the risk set.",
          threshold = thr)
    } else {
      trig <- nr < thr
      add("AW-47", "medium", trig, FALSE,
          if (trig) sprintf("Only %d participant(s) were at risk at the first event time (%s) once delayed entry is respected, below %d. The earliest hazard estimates rest on a very thin risk set; hazard ratios are driven by the later part of follow-up.",
                            as.integer(nr), format(signif(en$first_event_time, 6), trim = TRUE), as.integer(thr))
          else sprintf("Not triggered: %d participants were at risk at the first event time (%s) under delayed entry, at or above %d.",
                       as.integer(nr), format(signif(en$first_event_time, 6), trim = TRUE), as.integer(thr)),
          metric = nr, threshold = thr,
          suggested_action = if (trig) "Consider starting the analysis at a time with an adequate risk set (an entry window), and say so in Methods; a handful of subjects at risk at the first event time is a known source of unstable left-truncated Cox estimates." else "")
    }
  }
  ni <- ctx$ni
  if (!is.null(ni)) {
    trig <- !nzchar(trimws(ni$rationale %||% ""))
    flag <- if (identical(ni$kind, "equivalence")) "--equivalence-margin" else "--ni-margin"
    add("AW-48", "high", trig, TRUE,
        if (trig) sprintf("%s was given without --margin-rationale. A non-inferiority or equivalence margin is a clinical judgement that must be justified (for example by the effect of the active comparator versus placebo, or by the smallest difference that matters); a margin without a stated rationale cannot be assessed by a reader. The draft is withheld until a rationale is supplied or --force is given.", flag)
        else sprintf("Not triggered: a rationale for the margin was supplied (%s).", ni$rationale),
        suggested_action = if (trig) "Re-run with --margin-rationale \"...\" stating how the margin was chosen (ICH E9 / CONSORT non-inferiority extension)." else "")
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
