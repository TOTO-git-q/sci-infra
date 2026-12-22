#!/usr/bin/env Rscript
# baseline_qc.R -- the BT-01..BT-23 guardrail engine for baseline-table.
# ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# run_bt_qc(ctx) -> a data.frame, one row per BT rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical), message (the exact prose written to the report).
#
# The schema matches the sibling QC engines (assoc_qc.R, interaction_qc.R,
# ...) so a downstream pipeline can read any module's qc CSV the same way.
#
# ---------------------------------------------------------------- provenance
# EVERY rule below traces to one of five source classes, named per rule in
# references/qc-rules.md and repeated in this file's per-rule comments:
#   (a) this module's SKILL.md "Hard rules" / "When this is the wrong tool";
#   (b) research/phase2/P0-baseline-table.md sec 6 (the ten documented Table 1
#       reviewer errors, each with its own citation) and sec 8.3 (MUST/NEVER);
#   (c) tests/audit-findings.md defects that tests/audit-resolution.md did NOT
#       close (m2, m3, m4, m5, m8 are still open) -- a QC row is the only
#       runtime warning an open, out-of-scope defect can have;
#   (d) acceptance/reports/baseline-table-acceptance.md findings, and
#       SUITE.md sec 4.6 (14 literature-anchored FAILs, all one class: raw
#       variable/machine names leaking to the reader-facing surface);
#   (e) references/method-notes.md + references/troubleshooting.md, which
#       document engine behaviour a caller has to be told about at run time.
# No rule here is a speculative interception invented for coverage.
#
# --------------------------------------------------- the blocking decision
# baseline-table has no draft-withholding architecture and no --force flag:
# every artifact is written unconditionally into a flat output directory, and
# the Table 1 itself is the deliverable, not a generated argument that could
# be withheld. So the blocking set here is EMPTY BY DESIGN -- .BT_BLOCKING_IDS
# is character(0), the `blocking` column exists for schema parity with the
# sibling engines and is always FALSE, and this report is advisory. That is a
# deliberate difference from assoc_qc.R's .AW_BLOCKING_IDS, not an oversight;
# see references/qc-rules.md for the full rationale. Changing it is one line
# plus a --force flag, if a future revision decides a Table 1 should ever
# refuse to be written.

.BT_BLOCKING_IDS <- character(0)

# Canonical rule order, also the CSV row order. Kept as an explicit vector so
# a rule that fails to be constructed is caught (run_bt_qc() checks the built
# set against this list) rather than silently vanishing from the report.
.BT_QC_IDS <- sprintf("BT-%02d", 1:23)

.bt_or <- function(a, b) if (is.null(a) || length(a) == 0) b else a

.bt_qc_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .BT_BLOCKING_IDS,
             message = message, stringsAsFactors = FALSE)
}

# .bt_qc_list(): render a character vector into report prose without letting a
# 60-variable table produce a 60-name sentence.
.bt_qc_list <- function(x, max_n = 6) {
  x <- as.character(x)
  if (!length(x)) return("(none)")
  if (length(x) <= max_n) return(paste(x, collapse = ", "))
  sprintf("%s (+%d more)", paste(x[seq_len(max_n)], collapse = ", "), length(x) - max_n)
}

.bt_qc_num <- function(x, d = 3) {
  if (!length(x) || !is.finite(x)) return("not computable")
  format(round(x, d), scientific = FALSE, trim = TRUE)
}

# .bt_qc_var_p(): per-variable P value, read off the label row of the
# gtsummary table body (the same row table1_to_display() puts the P cell on).
# NULL when no P column exists on this run.
.bt_qc_var_p <- function(bt) {
  tb <- bt$table_body
  if (is.null(tb) || !"p.value" %in% names(tb)) return(NULL)
  keep <- tb$row_type == "label" & !is.na(tb$p.value)
  if (!any(keep)) return(NULL)
  stats::setNames(as.numeric(tb$p.value[keep]), as.character(tb$variable[keep]))
}

# Which display columns hold group statistics (as opposed to the row label,
# the SMD column, or a P column). Used by the two rules that scan the RENDERED
# table body rather than the model objects.
.bt_qc_p_cols <- function(disp) {
  nm <- names(disp)
  nm[grepl("^\\*?[Pp]\\*?$", nm) | grepl("-adjusted \\*?[Pp]\\*?$", nm) | grepl("^\\*?[Pp]\\*? for trend$", nm)]
}
.bt_qc_body_cols <- function(disp) {
  setdiff(names(disp), c("Characteristic", "SMD", .bt_qc_p_cols(disp)))
}

# Survey-design column-name detection for BT-12. Deliberately narrow: it
# matches NHANES-shaped weight names (WTMEC2YR, WTINT2YR, WTSAF2YR, WTDRD1,
# SDMVSTRA, SDMVPSU) and explicitly design-y compound names, and it does NOT
# match a plain "weight"/"wt_kg"/"birth_weight" column, because body weight is
# an ordinary Table 1 row in exactly the health-checkup data this module is
# used on. The exact criterion is stated in references/qc-rules.md so a
# false negative is auditable rather than mysterious.
.BT_WEIGHT_NAME_PAT <- "^(wt[a-z0-9]{3,}|(sampling|survey|svy|probability|design)[._]?weights?|[a-z0-9]+[._](sampling|survey|svy|probability|design)[._]?weights?|pweight|perweight)$"
.BT_DESIGN_NAME_PAT <- "^(sdmvstra|sdmvpsu|[a-z0-9]+[._]?(psu|strata|stratum)|psu|strata)$"

.bt_qc_weightish <- function(data, pattern) {
  nm <- names(data)
  hit <- nm[grepl(pattern, tolower(nm))]
  # A weight is numeric and positive; a character/factor column with a
  # weight-shaped name is something else.
  hit[vapply(hit, function(v) {
    x <- data[[v]]
    is.numeric(x) && any(is.finite(x)) && all(x[is.finite(x)] > 0)
  }, logical(1))]
}

#' run_bt_qc(ctx): evaluate every BT rule against one completed run.
#'
#' ctx is a named list assembled by run_table1.R immediately after the table,
#' footnote and Methods draft exist:
#'   bt              build_table1() output (meta/test_log/classifications/
#'                   missing/smd/dichotomized/n_unweighted/group_labels/
#'                   n_strata_dropped/table_body)
#'   raw_data        the data.frame as read from --data (pre strata-NA drop,
#'                   pre level-relabeling) -- BT-05 and BT-12 need the raw
#'                   column types and names
#'   display         table1_to_display() output (the rendered table)
#'   footnote        character vector, the footnote actually written
#'   factor_vars     --factor-vars
#'   var_labels      --labels/--labels-file map, or NULL
#'   level_labels    --level-labels map, or NULL
#'   weights_col     --weights, or NULL
#'   overall         --overall (logical)
#'   no_smd_flag     TRUE only when --no-smd was given explicitly
#'   p_adjust_method --p-adjust, or NULL
#'   prefix          --prefix (for pointing at the right filenames)
run_bt_qc <- function(ctx) {
  bt        <- ctx$bt
  meta      <- bt$meta
  tl        <- bt$test_log
  cls       <- bt$classifications
  miss      <- bt$missing
  disp      <- ctx$display
  fn        <- paste(.bt_or(ctx$footnote, character(0)), collapse = " ")
  raw       <- ctx$raw_data
  prefix    <- .bt_or(ctx$prefix, "table1")
  fvars     <- .bt_or(ctx$factor_vars, character(0))
  vars      <- .bt_or(meta$vars, character(0))
  strata    <- meta$strata
  survey    <- isTRUE(meta$survey)
  do_test   <- isTRUE(meta$do_test)
  smd_on    <- isTRUE(meta$smd) && !is.null(bt$smd)
  n_groups  <- .bt_or(meta$n_groups, 1L)
  n_analytic <- as.integer(.bt_or(bt$n_unweighted[["Overall"]], nrow(raw)))
  var_p     <- .bt_qc_var_p(bt)
  smd_avg   <- if (smd_on) bt$smd$average else NULL

  rows <- list()

  # -- BT-01 -----------------------------------------------------------------
  # Source: SKILL.md hard rule 1; P0 sec 6 #1 and sec 8.3 MUST/NEVER; CONSORT
  # 2010 Item 15 ("superfluous and can mislead"); Assmann et al. Lancet 2000
  # (PMID 10744093); the Table 1 Fallacy audit of 765 oncology RCTs
  # (Eur J Cancer 2023, PMID 37827064). Invariant guard over --rct: the engine
  # suppresses the P column, this rule verifies the suppression held all the
  # way into the rendered table.
  p_cols <- .bt_qc_p_cols(disp)
  bt01_trig <- isTRUE(meta$rct) && length(p_cols) > 0
  rows$BT01 <- .bt_qc_row("BT-01", "high", bt01_trig, if (bt01_trig) sprintf(
    "--rct was given but the rendered table still carries a P-value column (%s). CONSORT 2010 Item 15 calls baseline significance testing in a randomized trial superfluous and potentially misleading; remove the column rather than reporting it.",
    .bt_qc_list(p_cols))
    else if (isTRUE(meta$rct))
      "Not triggered: --rct is on and no P-value column reached the rendered table; balance is reported by SMD only, per CONSORT 2010 Item 15."
    else if (!do_test)
      "Not triggered: no between-group test was run on this table, so there is no baseline P column to suppress."
    else
      "Not triggered: --rct was not given, so this table is not declared a randomized comparison. If the grouping variable IS a randomized allocation, re-run with --rct -- CONSORT 2010 Item 15 asks for SMD, not P values, on an RCT baseline table.")

  # -- BT-02 -----------------------------------------------------------------
  # Source: SKILL.md hard rule 2; P0 sec 6 #3 (Lancet 2024 statistical
  # reporting recommendations, doi:10.1016/S0140-6736(24)00139-9) and sec 8.3
  # MUST ("statistic and test are coupled"); method-notes.md deviation 1
  # (gtsummary's bare add_p() routes EVERY continuous variable to wilcox.test
  # regardless of distribution). Safety net over the one mismatch this whole
  # module exists to prevent.
  para_alias <- c("t.test", "oneway.test", "svy.t.test", "bt_svy_wald_test")
  rank_alias <- c("wilcox.test", "kruskal.test", "svy.wilcox.test", "svy.kruskal.test")
  cont <- tl[tl$var_type == "continuous" & !is.na(tl$test_alias_used), , drop = FALSE]
  bt02_bad <- character(0)
  if (nrow(cont)) {
    bad_i <- (cont$summary_stat == "mean_sd" & cont$test_alias_used %in% rank_alias) |
             (cont$summary_stat == "median_iqr" & cont$test_alias_used %in% para_alias)
    bt02_bad <- sprintf("%s (%s + %s)", cont$variable[bad_i],
                        cont$summary_stat[bad_i], cont$test_alias_used[bad_i])
  }
  bt02_trig <- length(bt02_bad) > 0
  rows$BT02 <- .bt_qc_row("BT-02", "high", bt02_trig, if (bt02_trig) sprintf(
    "Summary statistic and test disagree for %s. A median [Q1, Q3] row must pair with a rank-based test and a mean (SD) row with a parametric one; the mismatch is an internal inconsistency a statistical reviewer returns the manuscript on. Check %s_test_log.csv and re-run.",
    .bt_qc_list(bt02_bad), prefix)
    else if (!nrow(cont))
      "Not triggered: no continuous variable was tested on this run."
    else sprintf("Not triggered: all %d tested continuous variable(s) pair mean (SD) with a parametric test and median [Q1, Q3] with a rank-based test.", nrow(cont)))

  # -- BT-03 -----------------------------------------------------------------
  # Source: P0 sec 6 #5 (chi-square asymptotics fail below expected count 5;
  # Petrie & Sabin decision tree) and sec 8.3 MUST ("expected count < 5 forces
  # Fisher"); SKILL.md's chi-square/Fisher decision tree. Unweighted path only
  # -- the survey path has no exact test and is BT-04's job.
  # B3 fix (audit): BT-03 also fires, on either path, when a tested variable
  # came back with no P value at all. gtsummary turns a test error (e.g.
  # FEXACT's workspace error on an r x c Fisher table) into an NA p.value and
  # carries on, so the old rule reported "routed to Fisher ... as required"
  # while the table showed a blank P cell.
  sparse <- tl[is.finite(tl$expected_min) & tl$expected_min < 5 & !is.na(tl$test_alias_used), , drop = FALSE]
  bt03_bad <- if (!survey && nrow(sparse)) sparse$variable[sparse$test_alias_used == "chisq.test"] else character(0)
  bt03_fail <- .bt_or(bt$p_failed, character(0))
  bt03_trig <- length(bt03_bad) > 0 || length(bt03_fail) > 0
  bt03_msg <- c(
    if (length(bt03_bad)) sprintf(
      "%s has a smallest expected cell count below 5 but was tested with the chi-squared test; the asymptotic approximation does not hold there. Add the variable to --exact-vars to force Fisher's exact test.",
      .bt_qc_list(bt03_bad)),
    if (length(bt03_fail)) sprintf(
      "The between-group test FAILED for %s, so no P value was computed (error: %s). The table marks the cell as not computed rather than leaving it blank; collapse sparse categories or report the comparison another way before the table is used.",
      .bt_qc_list(names(bt03_fail)), paste(unique(unname(bt03_fail)), collapse = "; ")))
  rows$BT03 <- .bt_qc_row("BT-03", "high", bt03_trig, if (bt03_trig) paste(bt03_msg, collapse = " ")
    else if (survey)
      "Not triggered: this is a survey run, where no design-based exact test exists -- see BT-04 for the sparse-table finding that applies instead."
    else if (!nrow(sparse))
      "Not triggered: every tested contingency table has a smallest expected cell count of at least 5."
    else sprintf("Not triggered: %d sparse table(s) (%s) were routed to Fisher's exact test, as the decision tree requires.",
                 nrow(sparse), .bt_qc_list(sparse$variable)))

  # -- BT-04 -----------------------------------------------------------------
  # Source: SKILL.md "Complex survey data", closing paragraph ("There is no
  # design-based Fisher's exact equivalent ... sparse categorical variables
  # under a survey design still use the Rao-Scott F test, with the unweighted
  # expected-cell-count noted in the test log so the caveat is not lost, only
  # inapplicable"); method-notes.md test-map row `fisher_exact` -> survey;
  # P0 sec 1.3.
  bt04_bad <- if (survey && nrow(sparse)) sparse$variable[sparse$test_alias_used == "svy.chisq.test"] else character(0)
  bt04_trig <- length(bt04_bad) > 0
  rows$BT04 <- .bt_qc_row("BT-04", "medium", bt04_trig, if (bt04_trig) sprintf(
    "%s would have been routed to Fisher's exact test on an unweighted analysis (smallest unweighted expected cell count below 5), but survey inference is asymptotic by construction and gtsummary offers no design-based exact test -- the Rao-Scott second-order F test was used instead. State that limitation where the P value is reported, or collapse the sparse categories.",
    .bt_qc_list(bt04_bad))
    else if (!survey)
      "Not triggered: this is not a survey run; sparse-table routing is BT-03's job here."
    else "Not triggered: no tested contingency table under this survey design had a smallest unweighted expected cell count below 5.")

  # -- BT-05 -----------------------------------------------------------------
  # Source: SKILL.md Step 1 bullet 1 and hard rule 3; P0 sec 8.3 NEVER ("do
  # not guess a variable's type from unique_count <= 5"). The engine must NOT
  # auto-convert -- var_typing.R only infers `binary` from exactly two distinct
  # values, so a 1-4 stage code is silently continuous -- so a warning is the
  # only correct treatment.
  bt05_bad <- character(0)
  for (v in vars) {
    cv <- cls[[v]]
    if (is.null(cv) || !identical(cv$type, "continuous")) next
    if (v %in% fvars) next
    if (is.null(raw) || !v %in% names(raw)) next
    x <- raw[[v]]
    if (!is.numeric(x)) next
    u <- unique(x[is.finite(x)])
    if (length(u) >= 3 && length(u) <= 5 && all(u == round(u))) {
      bt05_bad <- c(bt05_bad, sprintf("%s (%d integer values: %s)", v, length(u),
                                      paste(sort(u), collapse = "/")))
    }
  }
  bt05_trig <- length(bt05_bad) > 0
  rows$BT05 <- .bt_qc_row("BT-05", "medium", bt05_trig, if (bt05_trig) sprintf(
    "%s is being summarised as a CONTINUOUS variable but holds only a handful of whole-number codes. If those are category codes (stage 1-4, education 1-5), pass them in --factor-vars; type detection never guesses this, by design, because a genuinely continuous variable with few observed values would be misclassified by the same heuristic.",
    .bt_qc_list(bt05_bad))
    else "Not triggered: no continuous-typed variable looks like an undeclared numeric category code (3-5 distinct whole-number values).")

  # -- BT-06 -----------------------------------------------------------------
  # Source: SKILL.md hard rule 4; P0 sec 1.2 and sec 8.3 NEVER (Shapiro/KS
  # must not route normality at Table 1 sample sizes); tests/audit-findings.md
  # M4 / audit-resolution.md finding 10 -- the whole reason the log carries
  # skewness/filliben_r/shapiro_p is that this is the question a reviewer asks.
  cont_all <- tl[tl$var_type == "continuous", , drop = FALSE]
  bt06_bad <- character(0)
  if (nrow(cont_all)) {
    hit <- cont_all$summary_stat == "mean_sd" & is.finite(cont_all$shapiro_p) & cont_all$shapiro_p < 0.05
    bt06_bad <- sprintf("%s (skewness %s, Shapiro P %s)", cont_all$variable[hit],
                        vapply(cont_all$skewness[hit], .bt_qc_num, character(1), d = 2),
                        vapply(cont_all$shapiro_p[hit], .bt_qc_num, character(1), d = 4))
  }
  bt06_trig <- length(bt06_bad) > 0
  rows$BT06 <- .bt_qc_row("BT-06", "medium", bt06_trig, if (bt06_trig) sprintf(
    "%s was routed to mean (SD) on the |skewness| <= 1 criterion while Shapiro-Wilk rejects normality. That is the documented, intended behaviour (Shapiro rejects visibly-normal data once n exceeds a few hundred), not a defect -- but be ready to show the reviewer the numbers, which are in %s_test_log.csv.",
    .bt_qc_list(bt06_bad), prefix)
    else if (!nrow(cont_all))
      "Not triggered: no continuous variable in this table."
    else "Not triggered: no mean (SD) routing decision is contradicted by its own Shapiro-Wilk P.")

  # -- BT-07 -----------------------------------------------------------------
  # Source: SKILL.md "When this is the wrong tool" bullet 3 (an ordered trend
  # test has no gtsummary alias; the module falls back to chi-square/Fisher
  # and records the fallback rather than silently losing power); P0 sec 1.3.
  bt07_bad <- if (nrow(tl)) tl$variable[grepl("no gtsummary alias for recommend_test", tl$notes, fixed = TRUE)] else character(0)
  bt07_trig <- length(bt07_bad) > 0
  rows$BT07 <- .bt_qc_row("BT-07", "medium", bt07_trig, if (bt07_trig) sprintf(
    "%s was routed by recommend_test() to a test gtsummary has no alias for (an ordered/trend test) and fell back to chi-squared or Fisher, which ignores the ordering and loses power. If an ordered trend across the groups is the intended comparison, run it in trend-analysis and report that P instead.",
    .bt_qc_list(bt07_bad))
    else "Not triggered: every tested variable was routed to a test gtsummary implements directly; no ordered-test fallback occurred. (Reachable only when an ORDERED factor reaches build_table1(), which the CLI's read.csv path cannot produce and --factor-vars forces to unordered categorical.)")

  # -- BT-08 -----------------------------------------------------------------
  # Source: P0 sec 6 #2 (at large n every variable reaches P < 0.001 and the
  # significance is not the effect; Lin, Lucas & Shmueli, Inf Syst Res 2013,
  # doi:10.1287/isre.2013.0480) and sec 2.3 (why SMD, not P, after PS
  # matching/weighting).
  bt08_bad <- character(0)
  if (do_test && n_analytic >= 1000 && !is.null(var_p)) {
    for (v in names(var_p)) {
      if (!is.finite(var_p[[v]]) || var_p[[v]] >= 0.001) next
      s <- if (!is.null(smd_avg) && v %in% names(smd_avg)) abs(smd_avg[[v]]) else NA_real_
      if (is.na(s)) bt08_bad <- c(bt08_bad, sprintf("%s (P < 0.001, no SMD)", v))
      else if (s < 0.1) bt08_bad <- c(bt08_bad, sprintf("%s (P < 0.001, SMD %s)", v, .bt_qc_num(s, 3)))
    }
  }
  bt08_trig <- length(bt08_bad) > 0
  rows$BT08 <- .bt_qc_row("BT-08", "medium", bt08_trig, if (bt08_trig) sprintf(
    "At n = %d, %s reaches P < 0.001 while its standardized mean difference is below the 0.1 negligible-imbalance threshold. Describe these as statistically detectable but negligible differences, and lead with the effect size; a P value at this sample size is as much a function of n as of the difference.",
    n_analytic, .bt_qc_list(bt08_bad))
    else if (!do_test) "Not triggered: no between-group test was run."
    else if (n_analytic < 1000) sprintf("Not triggered: analytic n = %d is below the 1000 threshold at which the large-sample P value problem is flagged.", n_analytic)
    else sprintf("Not triggered: at n = %d no variable pairs P < 0.001 with an SMD below 0.1.", n_analytic))

  # -- BT-09 -----------------------------------------------------------------
  # Source: P0 sec 6 #4 (3+ group comparisons without a multiplicity
  # correction, or corrected without the raw P alongside). The module's house
  # rule keeps --p-adjust off by default and always reports the raw P next to
  # the adjusted one, so this is a nudge, never an automatic change.
  bt09_trig <- do_test && n_groups >= 3 && is.null(ctx$p_adjust_method)
  rows$BT09 <- .bt_qc_row("BT-09", "medium", bt09_trig, if (bt09_trig) sprintf(
    "This table compares %d groups with no multiplicity adjustment. Re-run with --p-adjust bonferroni or --p-adjust BH if the group comparisons are being interpreted; the adjusted column is added alongside the raw P, never in its place.",
    n_groups)
    else if (!do_test) "Not triggered: no between-group test was run."
    else if (n_groups < 3) sprintf("Not triggered: only %d group(s) are compared; the multiple-comparison concern starts at 3.", n_groups)
    else sprintf("Not triggered: %d groups compared with --p-adjust %s, reported alongside the raw P.", n_groups, ctx$p_adjust_method))

  # -- BT-10 -----------------------------------------------------------------
  # Source: SKILL.md hard rule 7; P0 sec 3.1 and sec 8.3 MUST; blocker
  # tests/audit-findings.md B1 / acceptance F-1 and F-2 (the survey table body
  # printed weighted population totals under a footnote promising unweighted
  # n). Safety net over the rendered table, not over the engine's intent.
  bt10_hits <- character(0)
  if (survey) {
    body_cols <- .bt_qc_body_cols(disp)
    for (cn in body_cols) {
      cells <- as.character(disp[[cn]])
      bad <- grepl("[0-9],[0-9]{3},[0-9]{3}", cells)
      if (any(bad)) bt10_hits <- c(bt10_hits, sprintf("%s: %s", cn, .bt_qc_list(cells[bad], 3)))
    }
  }
  bt10_trig <- length(bt10_hits) > 0
  rows$BT10 <- .bt_qc_row("BT-10", "high", bt10_trig, if (bt10_trig) sprintf(
    "A weighted population total appears in the survey table body (%s) while the footnote claims unweighted n (weighted %%). The two cannot both be right; the convention this module is built on is unweighted n with weighted percentages.",
    .bt_qc_list(bt10_hits, 3))
    else if (!survey) "Not triggered: this is not a survey run, so no weighted population total can leak into the body."
    else "Not triggered: no cell in the survey table body carries a 7-or-more-digit weighted population total; the body holds unweighted counts, as the footnote states.")

  # -- BT-11 -----------------------------------------------------------------
  # Source: SKILL.md hard rule 6; P0 sec 3.3 (the single most important
  # correctness finding of that report) and sec 6 #9; blocker
  # tests/audit-findings.md B2 / audit-resolution.md finding 7; acceptance F-8
  # (the exclusion clause in the Methods draft).
  n_drop <- as.integer(.bt_or(bt$n_strata_dropped, 0L))
  bt11_trig <- n_drop > 0
  rows$BT11 <- .bt_qc_row("BT-11", "medium", bt11_trig, if (bt11_trig) sprintf(
    "%d row(s) were excluded for a missing '%s' value%s. State the exclusion and its reason in the participant-flow text, and confirm that missingness on the grouping variable is not itself informative -- the analytic sample here is not the source population.",
    n_drop, .bt_or(strata, "grouping variable"),
    if (survey) " (the survey design was built on the full data and the analytic domain reached with safe_domain()'s subset(), never by pre-filtering before svydesign())" else "")
    else if (is.null(strata)) "Not triggered: no --strata was given, so no grouping-variable exclusion applies."
    else sprintf("Not triggered: every row has a non-missing '%s'; the analytic set is the full input.", strata))

  # -- BT-12 -----------------------------------------------------------------
  # Source: P0 sec 6 #8 (unweighted descriptive statistics on complex-survey
  # data, or weighting without declaring strata and PSU -- analyze-stats
  # survey_weighted.md "Common Reviewer Flags" #1-2) and sec 8.3 MUST.
  bt12_w <- if (is.null(ctx$weights_col) && !is.null(raw)) .bt_qc_weightish(raw, .BT_WEIGHT_NAME_PAT) else character(0)
  bt12_d <- if (is.null(ctx$weights_col) && !is.null(raw)) .bt_qc_weightish(raw, .BT_DESIGN_NAME_PAT) else character(0)
  bt12_trig <- length(bt12_w) > 0
  rows$BT12 <- .bt_qc_row("BT-12", "medium", bt12_trig, if (bt12_trig) sprintf(
    "The input carries what looks like a sampling-weight column (%s)%s but --weights was not given, so every statistic in this table is unweighted. If these data come from a complex survey, re-run with --weights/--svy-strata/--svy-psu; unweighted descriptive statistics do not describe the target population and unclustered variances understate the standard errors.",
    .bt_qc_list(bt12_w),
    if (length(bt12_d)) sprintf(" alongside design-shaped column(s) (%s)", .bt_qc_list(bt12_d)) else "")
    else if (!is.null(ctx$weights_col)) sprintf("Not triggered: --weights %s is in use and the whole table runs on the design-based path.", ctx$weights_col)
    else "Not triggered: no NHANES-shaped sampling-weight column was found in the input.")

  # -- BT-13 -----------------------------------------------------------------
  # Source: P0 sec 8.3 MUST, both SMD bullets ("the 0.1 threshold's source is
  # never omitted from the footnote"; "with 3+ groups the footnote must say
  # whether SMD is the pairwise average or a generalized multivariate SMD");
  # method-notes.md sec "SMD formulas"; sec 2.2 (Normand 2001 PMID 11297888 /
  # Austin 2009 doi:10.1002/sim.3697).
  bt13_gaps <- character(0)
  if (smd_on) {
    if (!grepl("0.1", fn, fixed = TRUE)) bt13_gaps <- c(bt13_gaps, "the 0.1 negligible-imbalance threshold")
    if (!grepl("Normand", fn, fixed = TRUE) || !grepl("Austin", fn, fixed = TRUE))
      bt13_gaps <- c(bt13_gaps, "the threshold's provenance (Normand 2001 / Austin 2009)")
    if (identical(bt$smd$type, "pairwise_avg") && !grepl("pairwise-average", fn, fixed = TRUE))
      bt13_gaps <- c(bt13_gaps, "the statement that a 3+-group SMD is the pairwise average, not a generalized multivariate SMD")
  }
  bt13_trig <- length(bt13_gaps) > 0
  rows$BT13 <- .bt_qc_row("BT-13", "medium", bt13_trig, if (bt13_trig) sprintf(
    "The SMD column is shown but its footnote does not state %s. 'SMD' on its own is ambiguous; write the threshold, its source, and (at 3 or more groups) which SMD it is before the table goes into a manuscript.",
    .bt_qc_list(bt13_gaps, 3))
    else if (!smd_on) "Not triggered: no SMD column on this table."
    else sprintf("Not triggered: the footnote states the 0.1 threshold with its provenance%s.",
                 if (identical(bt$smd$type, "pairwise_avg")) " and identifies the 3+-group SMD as the pairwise average" else ""))

  # -- BT-14 -----------------------------------------------------------------
  # Source: tests/audit-findings.md m8 -- STILL OPEN (audit-resolution.md
  # closes findings 1-11; m2/m3/m4/m5/m8 are not among them). Verified by hand
  # in that audit: a multi-level categorical variable's SMD is
  # sqrt(T' ginv(S) T) on the (k-1)-vector of proportion differences (the Yang
  # & Dalton multinomial form) while continuous/binary rows use the Cohen
  # form, and both are read against the same 0.1 threshold. Also
  # method-notes.md; P0 sec 2.1.
  multi_lvl <- character(0); simple_lvl <- character(0)
  if (smd_on) {
    for (v in names(smd_avg)) {
      cv <- cls[[v]]
      if (is.null(cv)) next
      if (cv$type %in% c("categorical", "ordinal") && .bt_or(cv$n_unique, 0L) >= 3) multi_lvl <- c(multi_lvl, v)
      else if (cv$type %in% c("continuous", "binary")) simple_lvl <- c(simple_lvl, v)
    }
  }
  bt14_trig <- length(multi_lvl) > 0 && length(simple_lvl) > 0
  rows$BT14 <- .bt_qc_row("BT-14", "medium", bt14_trig, if (bt14_trig) sprintf(
    "The SMD column mixes two different statistics under one 0.1 threshold: %s (3 or more levels) get the multinomial SMD computed on the vector of proportion differences, while %s get the ordinary Cohen-type SMD. Say so in the footnote before a reader compares one against the other.",
    .bt_qc_list(multi_lvl), .bt_qc_list(simple_lvl))
    else if (!smd_on) "Not triggered: no SMD column on this table."
    else if (!length(multi_lvl)) "Not triggered: no multi-level categorical variable carries an SMD, so every SMD in this column is the same Cohen-type statistic."
    else "Not triggered: every SMD in this column comes from a multi-level categorical variable, so the column is internally homogeneous.")

  # -- BT-15 -----------------------------------------------------------------
  # Source: SKILL.md Step 1 bullet 4 ("picking which level to hide on data
  # this tool has not seen is a real correctness risk"); .bt_pick_level()'s own
  # note; troubleshooting.md ("the rule is the last level in factor/sorted-value
  # order"); the M1/F-5 history of the shown level being unrecorded.
  dich <- .bt_or(bt$dichotomized, character(0))
  bt15_trig <- isTRUE(meta$dichotomize) && length(dich) > 0
  rows$BT15 <- .bt_qc_row("BT-15", "medium", bt15_trig, if (bt15_trig) sprintf(
    "--dichotomize collapsed %s to a single displayed level. The level is chosen mechanically (last in factor/sorted-value order), not clinically -- confirm each one is the level the paper means to show, and relevel the column before re-running if not.",
    .bt_qc_list(sprintf("%s -> '%s'", names(dich), unname(dich))))
    else if (!isTRUE(meta$dichotomize)) "Not triggered: --dichotomize was not given; binary variables show both levels."
    else "Not triggered: --dichotomize was given but no binary variable qualified for collapsing.")

  # -- BT-16 -----------------------------------------------------------------
  # Source: SUITE.md sec 4.6 -- the literature-anchored acceptance wave found
  # 14 FAILs across the suite and every one of them was the same class, a raw
  # variable/machine name reaching the reader-facing surface; acceptance F-4
  # (this module had no label mechanism at all until that wave);
  # audit-resolution.md finding 4 (the --labels family that closed it).
  labelled <- names(.bt_or(ctx$var_labels, character(0)))
  reader_rows <- c(vars, if (!is.null(strata)) strata else character(0))
  bt16_bad <- setdiff(reader_rows, labelled)
  bt16_trig <- length(bt16_bad) > 0
  rows$BT16 <- .bt_qc_row("BT-16", "medium", bt16_trig, if (bt16_trig) sprintf(
    "%d of %d reader-facing row/column name(s) are printed as the raw data column name: %s. Supply --labels (or --labels-file) for anything a reader should not see spelled the way the CSV spells it, and --level-labels for the level text; a raw machine name in a rendered table is the single most common finding in this suite's literature-anchored acceptance.",
    length(bt16_bad), length(reader_rows), .bt_qc_list(bt16_bad, 8))
    else sprintf("Not triggered: every one of the %d reader-facing row/column name(s) has a --labels entry.", length(reader_rows)))

  # -- BT-17 -----------------------------------------------------------------
  # Source: SKILL.md "When this is the wrong tool" bullets 2 and 4 (no
  # --paired; the SMD path assumes independent groups and a matched design
  # needs matching-aware variance); P0 sec 6 #6 (paired data analysed with
  # independent-samples tests).
  bt17_trig <- do_test || smd_on
  rows$BT17 <- .bt_qc_row("BT-17", "low", bt17_trig, if (bt17_trig) paste0(
    "Every comparison on this table assumes INDEPENDENT groups. If the grouping is paired or matched -- pre/post on the same people, matched pairs, or a propensity-score-MATCHED set -- these P values need a paired test (McNemar / paired t / Friedman) and this SMD needs the matched-set, matching-aware form. Both are outside this module; the SMD shown here is correct for propensity-score WEIGHTING and for an unmatched balance check.")
    else "Not triggered: no between-group test and no SMD on this table, so no independence assumption is being made.")

  # -- BT-18 -----------------------------------------------------------------
  # Source: P0 sec 6 #10 (a missing Missing row while the text claims a
  # complete-case analysis) and sec 3.4.
  miss_hit <- if (is.data.frame(miss) && nrow(miss)) miss[miss$n_missing > 0, , drop = FALSE] else NULL
  bt18_trig <- !is.null(miss_hit) && nrow(miss_hit) > 0
  rows$BT18 <- .bt_qc_row("BT-18", "medium", bt18_trig, if (bt18_trig) sprintf(
    "%d variable(s) have missing values (worst: %s). Each variable's own cells and its test therefore rest on its own non-missing subset, so the table's rows do not all share one denominator -- the per-variable counts are in %s_missing.csv and the table's Missing rows. Do not describe this table as a complete-case analysis unless the analysis set really was restricted to complete cases upstream.",
    nrow(miss_hit),
    .bt_qc_list(sprintf("%s %s%%", miss_hit$variable[order(-miss_hit$pct_missing)],
                        vapply(sort(miss_hit$pct_missing, decreasing = TRUE), .bt_qc_num, character(1), d = 1)), 4),
    prefix)
    else "Not triggered: no analysis variable has a missing value; every row of the table shares one denominator.")

  # -- BT-19 -----------------------------------------------------------------
  # Source: tests/audit-findings.md m4 -- STILL OPEN (an all-missing column
  # renders `0 (NA%)` cells plus FALSE/TRUE levels invented by read.csv()'s
  # typing of an empty column); troubleshooting.md "Constant / near-constant
  # columns" (a constant column is excluded from testing and SMD by design).
  const_v <- character(0); allna_v <- character(0)
  for (v in vars) {
    cv <- cls[[v]]
    if (is.null(cv) || !identical(cv$type, "constant")) next
    if (.bt_or(cv$n_unique, 0L) == 0) allna_v <- c(allna_v, v) else const_v <- c(const_v, v)
  }
  bt19_trig <- length(const_v) > 0 || length(allna_v) > 0
  rows$BT19 <- .bt_qc_row("BT-19", "medium", bt19_trig, if (bt19_trig) sprintf(
    "%s%s%s",
    if (length(allna_v)) sprintf("%s has NO non-missing value at all; its rendered cells are '0 (NA%%)' and any FALSE/TRUE levels shown are artefacts of read.csv() typing an empty column as logical, not levels of anything. Drop the column from --vars. ", .bt_qc_list(allna_v)) else "",
    if (length(const_v)) sprintf("%s has a single distinct value, so it is described but excluded from testing and SMD (no between-group comparison exists on a variable with no variation). ", .bt_qc_list(const_v)) else "",
    "Check the affected rows before the table is submitted.")
    else "Not triggered: every analysis variable has at least two distinct non-missing values.")

  # -- BT-20 -----------------------------------------------------------------
  # Source: tests/audit-findings.md m2 -- STILL OPEN. table1_to_display()
  # builds the Overall header as sprintf("Overall (N = %s)",
  # bt$n_unweighted[["Overall"]]); when a strata LEVEL is literally named
  # "Overall", [[ resolves to that group's n and the per-group loop then
  # overwrites the identically-named column, so the real Overall column
  # disappears from the rendered table while the tidy CSV keeps both.
  bt20_trig <- isTRUE(ctx$overall) && "Overall" %in% .bt_or(bt$group_labels, character(0))
  rows$BT20 <- .bt_qc_row("BT-20", "medium", bt20_trig, if (bt20_trig) paste0(
    "--overall was given AND one of the strata levels is literally named 'Overall'. The two columns collide by name: the rendered table shows a single 'Overall' column carrying that GROUP's numbers and its N, and the true overall column is gone (the tidy ", prefix, "_table1_data.csv still has both, so the two artifacts disagree). Rename the level, or drop --overall.")
    else if (!isTRUE(ctx$overall)) "Not triggered: --overall was not given."
    else "Not triggered: --overall was given and no strata level is named 'Overall', so there is no column-name collision.")

  # -- BT-21 -----------------------------------------------------------------
  # Source: tests/audit-findings.md m3 -- STILL OPEN; acceptance F-9 (one
  # header row, two N conventions). table1_to_display() adds the "unweighted "
  # qualifier inside the per-group loop only, so the Overall header omits it.
  bt21_trig <- isTRUE(ctx$overall) && survey
  rows$BT21 <- .bt_qc_row("BT-21", "low", bt21_trig, if (bt21_trig) paste0(
    "Under a survey design, --overall produces a header row with two N conventions: the per-group headers read 'unweighted N = ...' and the Overall header reads plain 'N = ...', although both are unweighted counts. Add the qualifier by hand, or state the convention once in the footnote, before submission.")
    else if (!isTRUE(ctx$overall)) "Not triggered: --overall was not given."
    else "Not triggered: this is not a survey run, so no unweighted/weighted N qualifier is in play.")

  # -- BT-22 -----------------------------------------------------------------
  # Source: tests/audit-findings.md m5 -- STILL OPEN. --rct forcing SMD on is
  # documented; discarding an explicit contrary flag with no message is not.
  bt22_trig <- isTRUE(meta$rct) && isTRUE(ctx$no_smd_flag)
  rows$BT22 <- .bt_qc_row("BT-22", "low", bt22_trig, if (bt22_trig) paste0(
    "--rct and --no-smd were both given. --rct wins and the SMD column IS shown; the explicit --no-smd was discarded. That is intended (an RCT baseline table reports balance by effect size, not by P), but it is being recorded here because the flag was silently overridden rather than refused.")
    else if (!isTRUE(meta$rct)) "Not triggered: --rct was not given, so nothing overrides an --smd/--no-smd choice."
    else "Not triggered: --rct was given without a contradicting --no-smd.")

  # -- BT-23 -----------------------------------------------------------------
  # Source: SKILL.md hard rule 8 ("never write P = 0.000; the shared renderer
  # emits < 0.001 / <.001"). Safety net over the rendered P column.
  bt23_hits <- character(0)
  for (cn in p_cols) {
    cells <- as.character(disp[[cn]])
    bad <- grepl("^0?\\.0+$", cells)
    if (any(bad)) bt23_hits <- c(bt23_hits, sprintf("%s: %s", cn, .bt_qc_list(unique(cells[bad]), 3)))
  }
  bt23_trig <- length(bt23_hits) > 0
  rows$BT23 <- .bt_qc_row("BT-23", "high", bt23_trig, if (bt23_trig) sprintf(
    "A P value rendered as an exact zero (%s). No P value is ever exactly zero; the correct rendering is '< 0.001' (or '<.001' in AMA/NEJM style).",
    .bt_qc_list(bt23_hits, 3))
    else if (!length(p_cols)) "Not triggered: no P column on this table."
    else "Not triggered: no P cell renders as an exact zero; small P values are rendered as a documented '< threshold' string.")

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  # Fail loudly if a rule fell out of the report rather than shipping a
  # silently-shorter one (the failure mode a fixed id list exists to catch).
  missing_ids <- setdiff(.BT_QC_IDS, out$id)
  if (length(missing_ids)) {
    stop(sprintf("MS_INTERNAL: run_bt_qc() produced no row for %s.", paste(missing_ids, collapse = ", ")),
         call. = FALSE)
  }
  out[match(.BT_QC_IDS, out$id), , drop = FALSE]
}

#' Render the QC report to markdown lines (write with writeLines()).
#' Mirrors assoc_qc.R::render_qc_md()'s shape so the reports read the same
#' across the suite; the BLOCKING section it grows is absent here by design
#' (see .BT_BLOCKING_IDS above).
render_bt_qc_md <- function(checks, prefix = "table1", family = "BT-01 .. BT-23") {
  sev_order <- c("high", "medium", "low")
  lines <- c(
    sprintf("# QC guardrail report (%s)", family), "",
    "Sources: this module's SKILL.md hard rules; research/phase2/P0-baseline-table.md",
    "sec 6 (documented Table 1 reviewer errors) and sec 8.3 (MUST/NEVER); the still-open",
    "defects in tests/audit-findings.md; acceptance/reports/baseline-table-acceptance.md",
    "and SUITE.md sec 4.6. Per-rule provenance: references/qc-rules.md.", "",
    "No rule in this family withholds output: every artifact of this run was written",
    "regardless of what triggered below. Read the triggered rows before the table goes",
    "into a manuscript.", "")
  n_trig <- sum(checks$triggered)
  lines <- c(lines, sprintf("Triggered: %d of %d rule(s).", n_trig, nrow(checks)), "")
  for (sev in sev_order) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", tools::toTitleCase(sev)), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (sub$triggered[i]) "TRIGGERED" else "pass"
      lines <- c(lines, sprintf("- [%s] **%s**: %s", mark, sub$id[i], sub$message[i]))
    }
    lines <- c(lines, "")
  }
  lines <- c(lines, sprintf("Machine-readable form: `%s_qc.csv` (id, severity, triggered, blocking, message).", prefix))
  lines
}
