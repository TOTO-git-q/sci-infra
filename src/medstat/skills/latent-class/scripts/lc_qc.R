# lc_qc.R -- the LC-01..LC-13 guardrail engine from
# research/phase2/P2-latent-class.md sec 13.3 (MUST rules) / 13.4 (NEVER
# rules). ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# LC-01, LC-02, LC-03, LC-04, LC-05, LC-06, LC-07, LC-08, LC-09, LC-10, LC-12
# are individually named with that exact code in P2-latent-class.md. LC-11
# and LC-13 are NOT individually numbered in the source report -- it only
# says "the report runs LC-01..LC-13" (sec 12's deliverables table) without
# spelling out every code. This file's LC-11 (analytic-N stability across k,
# MUST-1/MUST-3) and LC-13 (trajectory local-maxima reproducibility, MUST-4)
# are this module's own honest operationalization of two MUST items the
# source report left uncoded, chosen to fill the declared 01-13 range rather
# than invented from nothing -- documented here rather than silently
# presented as a verbatim citation.
#
# run_qc(ctx) -> a data.frame, one row per LC rule: id, severity
#   ("high"/"medium"/"low"), triggered (logical), blocking (logical --
#   withholds draft/methods.md + draft/results.md unless --force), message.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.LC_BLOCKING_IDS <- c("LC-02", "LC-06", "LC-08", "LC-09")

.lc_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .LC_BLOCKING_IDS,
             message = message, stringsAsFactors = FALSE)
}

#' ctx fields (all optional unless noted; absent = rule does not trigger):
#'   model_selection_table   data.frame from build_model_selection_table()
#'   ic_at_upper_bound       named logical, from detect_ic_at_upper_bound()
#'   k_selected              integer, user-declared selected k
#'   k_rationale             character(1) or NULL
#'   class_adequacy          data.frame from class_adequacy()
#'   entropy_selected        the entropy of the k_selected row
#'   entropy_floor           numeric (default 0.50)
#'   draft_text              character vector, full drafted Methods+Results prose
#'   blrt_requested          logical
#'   blrt_table              data.frame with blrt_p_display/blrt_nboot, or NULL
#'   salsa                   data.frame from salsa_detector()
#'   survey_declared         logical
#'   weights_statement_present logical
#'   table1_block_a          data.frame (class-defining indicators block); a
#'                           non-NA p_value column here is the violation
#'   class_labels            character vector of declared class labels
#'   label_occurrences       character vector, every class-label string that
#'                           actually appears across all written artifacts
#'   n_analytic_by_k         integer vector, one per fitted k (same run)
#'   k1_present              logical
#'   mode                    "cross_sectional" | "trajectory"
#'   reproducibility_rate    numeric in [0,1] or NA (trajectory mode only)
#'   small_class_flags       list from small_class_check()
run_qc <- function(ctx) {
  ms   <- ctx$model_selection_table
  ic_ub <- ctx$ic_at_upper_bound
  ca   <- ctx$class_adequacy
  draft_txt <- paste(ctx$draft_text %||% character(0), collapse = " ")
  rows <- list()

  # LC-01 (P2 sec 2.2): IC minimum sits at the largest k actually tested ->
  # "take the minimum" cannot answer the k question.
  lc01_hit <- isTRUE(any(ic_ub %||% FALSE, na.rm = TRUE))
  # names(x)[isTRUE(x) & ...] is a bug: isTRUE() on a length>1 vector is
  # always scalar FALSE, so cols_hit was always character(0) regardless of
  # which IC(s) actually hit the boundary. Index with the logical vector
  # itself (NA-safe), not isTRUE() of it.
  cols_hit <- if (!is.null(ic_ub)) names(ic_ub)[!is.na(ic_ub) & ic_ub] else character(0)
  is_traj_lc01 <- identical(ctx$mode, "trajectory")
  # ctx$ic_expansion_attempted (cross-sectional only): whether the FIRST
  # detection (against the originally-requested --k-range, before any LC-01
  # auto-expansion) hit the upper bound. `ic_ub`/`lc01_hit` above are always
  # computed against the FINAL (possibly expanded) table, so when expansion
  # resolved the boundary problem lc01_hit is now FALSE -- reporting that as
  # a plain "[pass] Not triggered" would contradict the ic_elbow.png figure
  # this run actually wrote and the k_range that was silently widened. This
  # case is reported as remediated, not as never-having-happened.
  expansion_attempted <- isTRUE(ctx$ic_expansion_attempted)
  lc01_remediated <- expansion_attempted && !lc01_hit && !is_traj_lc01
  lc01_msg <- if (lc01_hit) sprintf(
    "Information criteria (%s) reach their minimum at the largest k tested. 'Take the minimum BIC' cannot answer the k question here (Lennon 2018, PMID 29982203: 'the BIC value might not always provide the optimum selection criteria'). %s k_selected must be justified in k_rationale by elbow shape + minimum class size + interpretability, not by which.min(BIC).",
    paste(cols_hit, collapse = ", "),
    if (is_traj_lc01) "This module does not auto-expand k_max or produce an IC elbow plot in trajectory mode (cross-sectional-only feature) -- re-run with a wider --k-range instead."
    else "k_max was auto-expanded by 2 once (see model_selection.csv for the added rows) and figures/ic_elbow.png was produced if any fit at the new k converged.")
  else if (lc01_remediated) sprintf(
    "Remediated: the information criteria originally reached their minimum at the tested k upper bound for the requested --k-range %s. k_max was auto-expanded by 2 (tested range is now %s, see model_selection.csv for the added rows) and figures/*_ic_elbow.png was written; after expansion the IC minimum sits at an interior k. k_selected must still be justified in k_rationale by elbow shape + minimum class size + interpretability, not by which.min(BIC).",
    ctx$k_range_requested %||% "?", ctx$k_range_tested %||% "?")
  else "Not triggered: the tested k range's information-criterion minima sit at an interior k, not the upper bound."
  rows$LC01 <- .lc_row("LC-01", "high", lc01_hit || lc01_remediated, lc01_msg)

  # LC-02 (P2 sec 2.3/5.1/3.4): disqualification -- empty/near-empty class,
  # APPA<0.70, or entropy<0.50. Blocks class->outcome inference by default.
  # An OCC < 5.0 class (Lennon 2018's third written-down adequacy criterion,
  # PMID 29982203, verified in PMC6042544: "OCC values greater than 5.0")
  # is folded into this SAME rule as a WARNING arm -- triggered (so it is
  # visible and disclosed) but never blocking on its own; only the hard
  # disqualification criteria (min class %, min APPA, entropy, empty class)
  # withhold the draft.
  disq_rows <- if (is.data.frame(ms)) ms[ms$disqualified & !is.na(ms$disqualified), , drop = FALSE] else NULL
  lc02_hard_hit <- is.data.frame(disq_rows) && nrow(disq_rows) > 0 &&
    isTRUE(ctx$k_selected %in% disq_rows$k)
  occ_low_classes <- if (is.data.frame(ca) && "occ" %in% names(ca)) ca$class[!is.na(ca$occ) & ca$occ < 5.0] else integer(0)
  lc02_occ_hit <- length(occ_low_classes) > 0
  lc02_hit <- lc02_hard_hit || lc02_occ_hit
  lc02_msg <- if (lc02_hard_hit) sprintf(
    "k_selected = %s is disqualified: %s. The DRAFTED PROSE (draft/*_draft.md) is withheld on a disqualified solution (Lennon 2018 table 3's worked BIC-selects-a-garbage-model example, PMID 29982203) -- the underlying class-to-outcome tables/*_class_outcome.{csv,md} and figures/*_class_outcome_forest.png are still written in full for expert review, only the reader-facing narrative text is suppressed. Either choose a different k_selected, or override explicitly with --force and fill 'small_class_rationale' (recorded in provenance/).%s",
    ctx$k_selected, disq_rows$notes[disq_rows$k == ctx$k_selected][1],
    if (lc02_occ_hit) sprintf(" In addition, class(es) %s have OCC below 5.0 (see below).", paste(occ_low_classes, collapse = ", ")) else "")
  else if (lc02_occ_hit) sprintf(
    "k_selected = %s is NOT hard-disqualified (min class %% >= floor, min APPA >= 0.70, entropy >= floor, no empty class), but class(es) %s have an odds of correct classification (OCC) below 5.0 (Lennon 2018's adequacy threshold, PMID 29982203). This is a caution, not a disqualification -- draft/ is still produced, but report the low-OCC class(es) as a limitation.",
    ctx$k_selected, paste(occ_low_classes, collapse = ", "))
  else "Not triggered: the selected k is not flagged disqualified (min class % >= floor, min APPA >= 0.70, entropy >= floor, no empty class), and every class's OCC is >= 5.0."
  rows$LC02 <- data.frame(id = "LC-02", severity = "high", triggered = isTRUE(lc02_hit),
                           blocking = isTRUE(lc02_hard_hit), message = lc02_msg, stringsAsFactors = FALSE)

  # LC-03 (P2 sec 3.2/8.3): |pct_modal - pct_model| > 5 percentage points.
  lc03_hits <- if (is.data.frame(ca)) ca[abs(ca$mismatch_pp) > 5 & !is.na(ca$mismatch_pp), , drop = FALSE] else NULL
  lc03_hit <- is.data.frame(lc03_hits) && nrow(lc03_hits) > 0
  rows$LC03 <- .lc_row("LC-03", "medium", lc03_hit, if (lc03_hit) sprintf(
    "Class(es) %s: modal-classification prevalence differs from model-estimated prevalence by more than 5 percentage points (%s). Report both numbers ('modal assignment X%% [model-estimated Y%%]') rather than only the modal figure.",
    paste(lc03_hits$class, collapse = ", "),
    paste(sprintf("class %d: %.1f pp", lc03_hits$class, lc03_hits$mismatch_pp), collapse = "; "))
    else "Not triggered: every class's modal and model-estimated prevalence agree within 5 percentage points.")

  # LC-04 (P2 sec 3.4): entropy used as a model-selection or goodness-of-fit
  # criterion in the drafted prose -- wording scan, cannot be turned off.
  lc04_pat <- "(highest entropy|selected .*because.*entropy|entropy.*goodness.of.fit|entropy.*(model|indicates?) fit)"
  lc04_hit <- nzchar(draft_txt) && grepl(lc04_pat, draft_txt, ignore.case = TRUE, perl = TRUE)
  rows$LC04 <- .lc_row("LC-04", "high", lc04_hit, if (lc04_hit)
    "Drafted text appears to use entropy as a model-selection or fit criterion (e.g. 'selected because it had the highest entropy'). Sinha 2021 (PMID 33165028): 'the absolute values of entropy should not be used as a metric'; this module's own experiment found the highest-entropy structure had the WORST classification accuracy against a known grouping (P2 sec 3.3). Entropy describes classification uncertainty only." else
    "Not triggered: no entropy-as-selection-criterion phrasing detected in the drafted text.")

  # LC-05 (P2 sec 4.2): BLRT p at the bootstrap floor must be displayed as
  # '<1/(B+1)', with B (blrt_nboot) reported alongside.
  bt <- ctx$blrt_table
  lc05_ok <- !is.data.frame(bt) || (all(c("blrt_p_display", "blrt_nboot") %in% names(bt)))
  lc05_hit <- isTRUE(ctx$blrt_requested) && !lc05_ok
  rows$LC05 <- .lc_row("LC-05", "medium", lc05_hit, if (lc05_hit)
    "BLRT was requested but the output table is missing blrt_p_display/blrt_nboot -- a bootstrap p-value at the floor (1/(nboot+1)) must never be printed as an exact decimal (Sinha 2021, PMID 33165028: 'the BLMR consistently favours k classes over k-1 class ... to the point of being of limited value')." else
    if (isTRUE(ctx$blrt_requested)) "Not triggered: blrt_p_display and blrt_nboot are both present in the BLRT table." else
    "Not triggered: BLRT was not requested for this run (blrt: never, or auto-gated off by cost -- see Methods).")

  # LC-06 (P2 sec 4.3, NEVER-4): naive 1-pchisq(2*deltaLL, df) reported as
  # THE class-count test p-value (as opposed to shown alongside the
  # bootstrap p purely for contrast, which is allowed).
  lc06_pat <- "\\bchi-square (test|p.?value) for (the )?(class|k)\\b|pchisq\\("
  lc06_hit <- nzchar(draft_txt) && grepl(lc06_pat, draft_txt, ignore.case = TRUE, perl = TRUE) &&
    !grepl("bootstrap", draft_txt, ignore.case = TRUE)
  rows$LC06 <- .lc_row("LC-06", "high", lc06_hit, if (lc06_hit)
    "Drafted text appears to report a naive chi-square p-value for the number-of-classes test. The boundary-parameter LRT is not chi-square distributed (P2 sec 4.3's counter-example: bootstrap-null 95th percentile 10.79 vs chi-square-8 95th percentile 15.51 on the same fit). Use the bootstrap LRT p-value (blrt_p_display); the naive chi-square figure may be SHOWN for contrast but never substituted." else
    "Satisfied by construction: this module's own drafting templates (lc_report.R's fixed sentence shapes) never emit chi-square/pchisq class-count phrasing, so this scan of the ENGINE-GENERATED draft cannot currently fire -- it exists as a safety net for a hand-edited draft.md, which this run did not produce. LC-02 is the only LC rule that can actually withhold a draft on a real, data-driven condition in this module's current implementation.")

  # LC-07 (P2 sec 5.3): Salsa effect -- a pair of classes differing mainly in
  # overall level, not shape. Never blocks (a level-only split can still be
  # clinically meaningful), only requires disclosure. ctx$salsa is only
  # supplied in cross-sectional mode (it needs a class-means-by-indicator
  # matrix this module does not compute for trajectory models) -- when it is
  # absent, the check was never EVALUATED and must say so, not report a
  # substantive "pass" for something it never looked at (HARNESS sec 9).
  sal <- ctx$salsa
  lc07_evaluated <- is.data.frame(sal)
  lc07_hit <- lc07_evaluated && nrow(sal) > 0 && any(isTRUE(sal$flagged) | sal$flagged, na.rm = TRUE)
  sal_hits <- if (lc07_evaluated) sal[isTRUE(sal$flagged) | sal$flagged, , drop = FALSE] else NULL
  lc07_msg <- if (lc07_hit) sprintf(
    "Class pair(s) %s show near-total sign concordance across indicators (the 'Salsa effect', Sinha 2021: profiles that 'roughly form a set of parallel lines'). These classes differ mainly in overall level, not shape -- report this explicitly when describing/naming the classes. Not a blocking finding -- level-only classes (e.g. 'mild/moderate/severe') can still be clinically useful. (The Results draft automatically states this level-only profile pattern when the rule triggers; the profile figure is not recoloured.)",
    paste(sprintf("%d-%d", sal_hits$class_a, sal_hits$class_b), collapse = ", "))
  else if (lc07_evaluated) "Not triggered: no class pair shows near-total (>=90-100%, threshold depends on indicator count) sign concordance across indicators."
  else "Not evaluated in this mode: the Salsa-effect check needs a class-means-by-indicator matrix that this module only computes in cross-sectional mode."
  rows$LC07 <- data.frame(id = "LC-07", severity = "medium", triggered = isTRUE(lc07_hit), blocking = FALSE,
                           message = lc07_msg, stringsAsFactors = FALSE)

  # LC-08 (P2 sec 8.3): a declared complex survey design requires the
  # unweighted-fitting / weighted-third-arm Methods statement.
  lc08_hit <- isTRUE(ctx$survey_declared) && !isTRUE(ctx$weights_statement_present)
  rows$LC08 <- .lc_row("LC-08", "high", lc08_hit, if (lc08_hit)
    "A complex survey design was declared but the Methods draft is missing the required unweighted-fitting statement (no R finite-mixture engine accepts non-integer survey weights, P2 sec 8.1: poLCA/glca/mclust/tidyLPA/lcmm::hlme have no weights= argument; flexmix's weights= exists but rejects non-integer weights). Class prevalence must be reported both unweighted (modal, the sample actually fitted) and survey-weighted (extrapolated to the population)." else
    if (isTRUE(ctx$survey_declared)) "Satisfied by construction: run_lca.R emits the lc.methods.weights sentence unconditionally whenever a complex survey design is declared, so this check cannot currently fire against the engine's own drafted text (it exists as a safety net for a hand-edited draft.md). LC-02 is the only LC rule that can actually withhold a draft on a real, data-driven condition in this module's current implementation." else
    "Not triggered: no complex survey design was declared for this run.")

  # LC-09 (P2 sec 9.2): class-defining indicators must never carry a P-value
  # in table1_by_class (Sinha 2021: 'there is a circularity ... finding that
  # the classes differ on most variables is, therefore, uninformative').
  t1a <- ctx$table1_block_a
  lc09_hit <- is.data.frame(t1a) && "p_value" %in% names(t1a) && any(!is.na(t1a$p_value))
  rows$LC09 <- .lc_row("LC-09", "high", lc09_hit, if (lc09_hit)
    "Block A (class-defining indicators) of table1_by_class carries a non-NA p_value for at least one row. These variables defined the classes; a between-class difference on them is constructive, not a finding (Sinha 2021, PMID 33165028). Report standardized differences / conditional probabilities instead, and rank by between-class divergence for naming (sec 9.4), never a P-value." else
    "Satisfied by construction: lc_report.R::table1_by_class() hard-sets block A's p_value column to NA regardless of what was computed, so this check cannot currently fire against this module's own output (it exists as a safety net for a hand-edited table1_by_class.csv). LC-02 is the only LC rule that can actually withhold a draft on a real, data-driven condition in this module's current implementation.")

  # LC-10 (P2 sec 9.4): class labels must be used identically, verbatim,
  # everywhere they appear (Lennon 2018 itself used two different labels for
  # the same class in the same paper -- text vs a table header).
  lbl <- ctx$class_labels %||% character(0)
  occ <- ctx$label_occurrences %||% character(0)
  bad_labels <- lbl[!lbl %in% occ & nzchar(lbl)]
  # if occ was never supplied, there is nothing to compare against
  lc10_hit <- length(lbl) > 0 && length(occ) > 0 && length(bad_labels) > 0
  rows$LC10 <- .lc_row("LC-10", "medium", lc10_hit, if (lc10_hit) sprintf(
    "Class label(s) declared in provenance/class_labels.json do not appear verbatim in every artifact that names classes: %s. Lennon 2018 (PMID 29982203) itself drifted between 'rapid early obesity' (text) and 'Rapid increase to obese' (table header) for the same class in the same paper -- this rule exists specifically to catch that pattern.",
    paste(shQuote(bad_labels), collapse = ", "))
    else "Not triggered: every declared class label appears identically wherever classes are named (or no labels were declared for this run).")

  # LC-11 (this module's operationalization of MUST-1/MUST-3): the analytic
  # N must be identical across every k fitted in one run, and k=1 must be in
  # the table (P2 sec 6.4's poLCA N-vs-Nobs landmine; sec 5.2's "k=1 must be
  # visible to judge whether there is any class structure at all").
  nvec <- ctx$n_analytic_by_k
  lc11_n_ok <- is.null(nvec) || length(unique(stats::na.omit(nvec))) <= 1
  lc11_k1_ok <- isTRUE(ctx$k1_present)
  lc11_hit <- !lc11_n_ok || !lc11_k1_ok
  rows$LC11 <- .lc_row("LC-11", "high", lc11_hit, if (lc11_hit) paste(c(
    if (!lc11_n_ok) sprintf("n_analytic is NOT constant across k in this run (%s) -- the same missing-value strategy and analysis set must be used for every k, or the model-selection table is comparing different samples.", paste(unique(stats::na.omit(nvec)), collapse = ", ")),
    if (!lc11_k1_ok) "k=1 is missing from the model-selection table -- a 1-class baseline is required to judge whether the data have any class structure at all (P2 sec 5.2)."),
    collapse = " ") else "Not triggered: n_analytic is constant across every k, and k=1 is present in the table.")

  # LC-12 (P2 sec 1.2): first mention of the fitted model in Methods must
  # spell out full name + abbreviation together with the setting that
  # actually disambiguates the term. Mode-aware: the three-piece
  # full-name+abbreviation+RANDOM-EFFECTS statement only makes sense for a
  # trajectory model (that is what the ambiguity is ABOUT, per Nguena
  # Nguefack 2020); requiring a random-effects clause in a cross-sectional
  # LCA/LPA sentence is meaningless and made this rule fire on the module's
  # OWN reference-approved cross-sectional wording (references/
  # reporting-templates.md's example sentence). Cross-sectional mode instead
  # requires full name + abbreviation + the indicator scale.
  is_traj_lc12 <- identical(ctx$mode, "trajectory")
  lc12_needed <- nzchar(draft_txt) && grepl("\\b(LCA|LPA|LCGA|GBTM|GMM)\\b", draft_txt)
  if (is_traj_lc12) {
    full_abbrev_pat <- "\\((LCA|LPA|LCGA|GBTM|GMM)\\b[^)]*random[- ]effects?[^)]*\\)"
    lc12_hit <- lc12_needed && !grepl(full_abbrev_pat, draft_txt, ignore.case = TRUE, perl = TRUE)
    lc12_req_desc <- "full name + abbreviation + random-effects setting in one parenthetical (e.g. 'latent class growth analysis (LCGA; a group-based trajectory model with no within-class random effects)')"
  } else {
    full_name_pat <- "\\b(latent class analysis|latent profile analysis)\\b[^.]{0,20}\\((LCA|LPA)\\)"
    scale_pat <- "\\((binary|ordinal|continuous|mixed)\\)"
    lc12_hit <- lc12_needed && !(grepl(full_name_pat, draft_txt, ignore.case = TRUE, perl = TRUE) &&
                                    grepl(scale_pat, draft_txt, ignore.case = TRUE, perl = TRUE))
    lc12_req_desc <- "full name immediately followed by its abbreviation (e.g. 'latent class analysis (LCA)'), together with the indicator scale stated in parentheses (e.g. '(binary)') -- a random-effects clause is meaningless for a cross-sectional model and is not required here"
  }
  rows$LC12 <- .lc_row("LC-12", "medium", lc12_hit,
    if (lc12_hit) sprintf("Drafted text uses a latent-class-family abbreviation (LCA/LPA/LCGA/GBTM/GMM) without, at its first appearance, giving the %s. Nguena Nguefack 2020 (PMID 33154677): these terms 'are used inconsistently and often interchangeably in the available scientific literature'.", lc12_req_desc) else
    "Not triggered: the drafted text either does not use a bare LCA/LPA/LCGA/GBTM/GMM abbreviation, or gives the mode-appropriate full-name+abbreviation statement at first mention.")

  # LC-13 (this module's operationalization of MUST-4, trajectory mode
  # only): best-solution reproducibility rate across gridsearch + extra
  # random starts must be reported, and a rate below 20% is a high-severity
  # signal that the reported solution may not be the global optimum (P2
  # sec 6.5's conv=1-does-not-mean-global-optimum finding).
  is_traj <- identical(ctx$mode, "trajectory")
  rr <- ctx$reproducibility_rate
  lc13_hit <- is_traj && (is.null(rr) || is.na(rr) || rr < 0.20)
  rows$LC13 <- .lc_row("LC-13", "high", lc13_hit, if (lc13_hit) sprintf(
    "Trajectory mode: best-solution reproducibility across independent starts is %s (< 20%%). lcmm::hlme()'s conv=1 ('normal convergence') does NOT mean the global optimum was found (P2 sec 6.5: five converged starts on the same data spanned a 34.9-unit BIC range). Increase --gridsearch-rep/--extra-starts, or report this rate explicitly as a limitation.",
    if (is.null(rr) || is.na(rr)) "not computable" else sprintf("%.0f%%", 100 * rr))
    else if (!is_traj) "Not triggered: cross-sectional mode (gridsearch/local-maxima reproducibility only applies to trajectory models)." else
    sprintf("Not triggered: best-solution reproducibility is %.0f%% (>= 20%%).", 100 * rr))

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

render_qc_md <- function(checks, force = FALSE) {
  sev_order <- c("high", "medium", "low")
  lines <- c("# QC guardrail report (LC-01 .. LC-13)", "",
             "Source: research/phase2/P2-latent-class.md sec 13.3/13.4.", "")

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
      # A check whose message starts "Not evaluated" (e.g. LC-07 in
      # trajectory mode, where the required inputs were never computed) is
      # reported as [not evaluated], never as [pass] -- HARNESS sec 9
      # forbids presenting an unevaluated check as a substantive pass.
      mark <- if (sub$triggered[i] && startsWith(sub$message[i], "Remediated:")) "remediated"
              else if (sub$triggered[i]) "TRIGGERED"
              else if (startsWith(sub$message[i], "Not evaluated")) "not evaluated"
              else if (startsWith(sub$message[i], "Satisfied by construction")) "satisfied by construction"
              else "pass"
      blk <- if (sub$triggered[i] && sub$blocking[i]) " (blocking)" else ""
      lines <- c(lines, sprintf("- [%s]%s **%s**: %s", mark, blk, sub$id[i], sub$message[i]))
    }
    lines <- c(lines, "")
  }
  lines
}
