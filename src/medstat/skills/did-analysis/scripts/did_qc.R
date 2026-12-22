#!/usr/bin/env Rscript
# did_qc.R -- DD-01..DD-13 guardrails for the did-analysis module.
#
# Admission rule: every rule below carries a source line. A rule nobody could
# point at a methods source or a stated module contract for is not here.
# Blocking rules stop the run unless --force is given: DD-01 (event study with
# fewer than two pre-periods), DD-03 (staggered adoption without a
# heterogeneity-robust estimator) and DD-06 (too few treated or comparison
# units). DD-13 is recorded here pass or fail; its refusals happen in the
# argument layer (typed MS_INVALID_PARAMETER) before anything is fitted.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

DD_QC_RULES <- data.frame(
  code = sprintf("DD-%02d", 1:13),
  title = c(
    "Event study has at least two pre-treatment periods",
    "Pre-trends: the lead coefficients do not reject parallel trends",
    "Staggered adoption is analysed with a heterogeneity-robust estimator",
    "Enough clusters for cluster-robust inference",
    "Panel is balanced",
    "Enough treated and comparison units",
    "Outcome scale and functional form disclosed",
    "Complete-case exclusions disclosed with counts",
    "Weights are analytic weights, not a design-based analysis",
    "Placebo tests do not reject",
    "Several rows per unit and period",
    "Labels cover every reader-facing variable",
    "Treatment definition and clustering declared"),
  severity = c("blocking", "warning", "blocking", "warning", "warning", "blocking", "info",
               "warning", "warning", "warning", "info", "warning", "info"),
  source = c(
    "WP-N5 spec; Roth 2022 AER Insights 4:305 (the pre-period coefficients are the only empirical window on parallel trends); Roth et al. 2023 J Econometrics 235:2218",
    "WP-N5 spec; Roth 2022 AER Insights 4:305 (a non-rejection is weak evidence: low power); Kahn-Lang and Lang 2020 J Bus Econ Stat 38:613",
    "WP-N5 spec; Goodman-Bacon 2021 J Econometrics 225:254; Callaway and Sant'Anna 2021 J Econometrics 225:200; de Chaisemartin and D'Haultfoeuille 2020 AER 110:2964; Sun and Abraham 2021 J Econometrics 225:175",
    "WP-N5 spec; Bertrand, Duflo and Mullainathan 2004 QJE 119:249; Cameron, Gelbach and Miller 2008 Rev Econ Stat 90:414 (wild cluster bootstrap); Cameron and Miller 2015 J Hum Resour 50:317",
    "Callaway and Sant'Anna 2021 (unbalanced panels need an explicit assumption about who is missing when); suite convention",
    "Conley and Taber 2011 Rev Econ Stat 93:113 (cluster-robust inference is unreliable with few treated groups); Bertrand, Duflo and Mullainathan 2004",
    "WP-N5 spec (linear probability model primary for a binary outcome, quasi-Poisson for a count); Angrist and Pischke 2009 sec. 3.4.2; Ai and Norton 2003 Econ Lett 80:123; Wooldridge 2023 Econometrics J 26:C31",
    "suite convention (_shared/scripts/report_engine.R missing_data_statement)",
    "WP-N5 spec; Solon, Haider and Wooldridge 2015 J Hum Resour 50:301 (what weighting estimates); no strata or PSU machinery in this module",
    "WP-N5 spec; Roth et al. 2023 J Econometrics 235:2218 (falsification tests); Kahn-Lang and Lang 2020",
    "Bertrand, Duflo and Mullainathan 2004 (treatment varies at the unit-period level, outcomes may be finer); WP-N5 spec",
    "suite convention: no raw column name on a reader-facing surface (compare OR-07 in ordinal-regression)",
    "Roth et al. 2023 J Econometrics 235:2218 (state the treatment timing, the comparison group and the level of clustering)"),
  stringsAsFactors = FALSE)

.dd_qc_row <- function(code, triggered, status, message, action = "", blocking = FALSE) {
  r <- DD_QC_RULES[DD_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code, title = r$title[1], triggered = isTRUE(triggered), status = status,
             severity = r$severity[1], blocking = isTRUE(blocking), message = message,
             action = action, source = r$source[1], stringsAsFactors = FALSE)
}

.dd_fp <- function(p) if (!is.finite(p)) "P not estimable" else if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)

#' Run the rules against the results object.
#'
#' stage "pre" evaluates what is known before any model is fitted (DD-01, DD-03,
#' DD-06, DD-13); stage "all" evaluates every rule.
dd_run_qc <- function(res, stage = c("all", "pre")) {
  stage <- match.arg(stage)
  out <- list(); add <- function(...) out[[length(out) + 1]] <<- .dd_qc_row(...)
  f <- res$facts; force <- isTRUE(res$force); alpha <- res$alpha
  type <- f$outcome_type

  # ---- DD-01 ---------------------------------------------------------------
  if (!isTRUE(res$with_event)) {
    add("DD-01", FALSE, "pass", "No event study requested; the check applies to --event-study.")
  } else if (f$n_pre_min < 2) {
    msg <- sprintf("Only %d pre-treatment period%s before the first treatment: the event study has a reference period (-1) and no lead to test.",
                   f$n_pre_min, if (f$n_pre_min == 1) "" else "s")
    if (force) add("DD-01", TRUE, "warn", paste(msg, "The run was forced; the pre-trend test will not be available."),
                   "Do not describe parallel trends as examined.")
    else add("DD-01", TRUE, "fail", paste("Refused:", msg),
             "Add earlier periods, or drop --event-study and say that parallel trends could not be examined. --force runs without a lead test.",
             blocking = TRUE)
  } else {
    add("DD-01", FALSE, "pass", sprintf("%d pre-treatment periods are available before the first treatment (%s).",
                                        f$n_pre_min, format(f$first_adoption_time)))
  }

  # ---- DD-03 ---------------------------------------------------------------
  if (!isTRUE(f$staggered)) {
    add("DD-03", FALSE, "pass", sprintf("A single treatment period (%s): adoption is not staggered, so the two-way fixed-effects estimate is a plain comparison of changes.",
                                        format(f$first_adoption_time)))
  } else if (isTRUE(res$can_cs)) {
    add("DD-03", FALSE, "pass", sprintf("Adoption is staggered (%d cohorts: %s). The Callaway-Sant'Anna estimator (did %s) is the primary estimate and the two-way fixed-effects estimate is reported for comparison only.",
                                        length(f$cohorts), paste(format(f$cohort_periods), collapse = ", "), res$did_version %||% ""))
  } else {
    why <- if (identical(type, "count")) "the Callaway-Sant'Anna route is implemented for continuous and binary outcomes only, and this outcome is a count"
           else "the 'did' package (Callaway and Sant'Anna) is not installed"
    msg <- sprintf("Adoption is staggered (%d cohorts: %s) and %s.", length(f$cohorts), paste(format(f$cohort_periods), collapse = ", "), why)
    if (force) add("DD-03", TRUE, "warn", paste(msg, "The run was forced: only the two-way fixed-effects estimate is reported, and it can be biased under heterogeneous effects (Goodman-Bacon 2021), even with the wrong sign."),
                   "Treat the estimate as a descriptive weighted average of two-by-two comparisons, not a causal effect.")
    else add("DD-03", TRUE, "fail", paste("Refused:", msg, "A two-way fixed-effects estimate under staggered timing mixes already-treated units into the comparison group."),
             if (identical(type, "count")) "Re-run with --force for the two-way fixed-effects estimate alone, or analyse a continuous or binary outcome."
             else "Install the 'did' package (install.packages('did')), or re-run with --force for the two-way fixed-effects estimate alone.",
             blocking = TRUE)
  }

  # ---- DD-06 ---------------------------------------------------------------
  few_t <- f$n_treated_units < 2
  few_c <- f$n_comparison_units < 2 && !isTRUE(f$staggered)
  if (few_t || few_c) {
    msg <- sprintf("%d treated unit(s) and %d never-treated comparison unit(s): cluster-robust inference needs at least two of each (Conley and Taber 2011).",
                   f$n_treated_units, f$n_comparison_units)
    if (force) add("DD-06", TRUE, "warn", paste(msg, "The run was forced."), "Read the interval as indicative only; consider a synthetic-control or case-study design (not implemented here).")
    else add("DD-06", TRUE, "fail", paste("Refused:", msg), "Add units, or re-run with --force and report the limitation.", blocking = TRUE)
  } else {
    add("DD-06", FALSE, "pass", sprintf("%d treated unit(s) and %d never-treated comparison unit(s)%s.",
                                        f$n_treated_units, f$n_comparison_units,
                                        if (!f$has_never_treated) "; with no never-treated unit the comparison group is the not-yet-treated units" else ""))
  }

  # ---- DD-13 ---------------------------------------------------------------
  add("DD-13", FALSE, "pass", sprintf("Treatment defined by %s; %d unit(s) in %d period(s); standard errors clustered by %s (%d cluster%s).",
                                      switch(f$mode, treated_post = "a treated-group indicator and a post-period indicator",
                                             treated_time = "a treated-group indicator and one common treatment period",
                                             treatment_time = "a per-unit treatment period"),
                                      f$n_units, f$n_periods, if (isTRUE(f$cluster_is_unit)) "unit" else "the declared cluster variable",
                                      f$n_clusters, if (f$n_clusters == 1) "" else "s"))

  if (identical(stage, "pre")) return(do.call(rbind, out))

  # ---- DD-02 ---------------------------------------------------------------
  pt <- res$pretrend
  if (!isTRUE(res$with_event)) {
    add("DD-02", FALSE, "info", "Parallel trends were not examined: no --event-study was requested. The assumption is untestable in the post-period and the pre-period coefficients are the only empirical window on it.",
        "Re-run with --event-study before interpreting the estimate causally.")
  } else if (is.null(pt) || !isTRUE(pt$ok)) {
    add("DD-02", TRUE, "warn", sprintf("The joint test of the pre-treatment coefficients could not be computed (%s).",
                                       (if (is.null(pt)) NULL else pt$note) %||% "no test available"),
        "Inspect the individual lead coefficients in the event-study table; do not describe parallel trends as supported.")
  } else if (is.finite(pt$p_value) && pt$p_value < alpha) {
    add("DD-02", TRUE, "warn", sprintf("Pre-trends detected: the %d pre-treatment coefficients reject zero jointly (%s test %.2f on %s, %s; %s). The parallel-trends assumption is not supported.",
                                       pt$n_leads %||% pt$q, pt$stat_name, pt$stat,
                                       if (identical(pt$stat_name, "F")) sprintf("%d and %d df", as.integer(pt$df1), as.integer(pt$df2)) else sprintf("%d df", as.integer(pt$df1)),
                                       .dd_fp(pt$p_value), pt$estimator),
        "Do not give the difference-in-differences estimate a causal reading without addressing the diverging pre-trends (different comparison group, group-specific trends as a sensitivity analysis, or a design that does not rely on parallel trends).")
  } else {
    add("DD-02", FALSE, "pass", sprintf("No evidence against parallel trends (%s test %.2f, %s; %s). A non-rejection is weak evidence: the test has limited power (Roth 2022).",
                                        pt$stat_name, pt$stat, .dd_fp(pt$p_value), pt$estimator))
  }

  # ---- DD-04 ---------------------------------------------------------------
  G <- f$n_clusters
  if (G < 20) {
    bp <- res$main_rows[vapply(res$main_rows, function(r) !is.null(r$boot) && isTRUE(r$boot$ok), logical(1))]
    prim <- Filter(function(r) identical(r$estimator, "twfe") && !identical(r$id, "twfe_logit"), res$main_rows)
    bt <- if (length(prim) && !is.null(prim[[1]]$boot) && isTRUE(prim[[1]]$boot$ok)) sprintf(" The wild cluster bootstrap P for the two-way fixed-effects estimate is %s (B = %d, seed %d).",
                                                                                       .dd_fp(prim[[1]]$boot$p_value), prim[[1]]$boot$B, res$seed) else ""
    add("DD-04", TRUE, "warn", sprintf("Only %d clusters: cluster-robust standard errors are too small and Wald tests over-reject when clusters are few (fewer than about 20-30).%s",
                                       G, bt),
        "Report the wild cluster bootstrap P next to the Wald P and base the conclusion on the more conservative of the two.")
  } else {
    add("DD-04", FALSE, "pass", sprintf("%d clusters (at least 20).", G))
  }

  # ---- DD-05 ---------------------------------------------------------------
  if (!isTRUE(f$balanced)) {
    add("DD-05", TRUE, "warn", sprintf("The panel is unbalanced: %d of %d units lack at least one period. Two-way fixed-effects uses every available row; the Callaway-Sant'Anna route allows the unbalanced panel.",
                                       f$n_unbalanced_units, f$n_units),
        "Say who is missing and when; attrition related to treatment biases the estimate. See the missing-data module.")
  } else {
    add("DD-05", FALSE, "pass", "Every unit is observed in every period.")
  }

  # ---- DD-07 ---------------------------------------------------------------
  main1 <- res$main_rows[[1]]
  desc <- switch(type,
    continuous = "Continuous outcome: the estimate is a difference in mean changes on the outcome's own scale.",
    binary = "Binary outcome: the primary estimate is a linear probability model (a difference in risk changes, in proportion units); the logistic interaction odds ratio is reported as a secondary estimate on a different scale and answers a different question.",
    count = "Count outcome: quasi-Poisson regression with a log link; the estimate is a ratio of rate ratios (a multiplicative effect on the outcome rate).")
  rare <- identical(type, "binary") && {m <- mean(res$y_all); m < 0.05 || m > 0.95}
  add("DD-07", isTRUE(rare), if (isTRUE(rare)) "warn" else "info", paste(desc, if (isTRUE(rare)) "The outcome is rare (or nearly universal): a linear probability model fits the tails poorly; rely on the logistic secondary estimate as a check." else ""),
      "")

  # ---- DD-08 ---------------------------------------------------------------
  nx <- f$n_input - f$n_complete
  add("DD-08", nx > 0, if (nx > 0) "warn" else "pass",
      sprintf("%d of %d rows were excluded for a missing analysis value (complete-case analysis).", nx, f$n_input),
      if (nx > 0) "The drafted Methods states the count. Missing rows can unbalance the panel (DD-05)." else "")

  # ---- DD-09 ---------------------------------------------------------------
  if (isTRUE(f$weighted)) {
    add("DD-09", TRUE, "warn", "Weights enter the regression as analytic weights (weighted least squares / weighted quasi-likelihood) with cluster-robust standard errors; strata and primary sampling units are not used, so the intervals are not design-based.",
        "State that the sampling design was not fully modelled. For a design-based analysis use survey-design with a svyglm formulation of the same model.")
  } else {
    add("DD-09", FALSE, "pass", "No weights were declared.")
  }

  # ---- DD-10 ---------------------------------------------------------------
  pl <- res$placebo
  prow <- Filter(Negate(is.null), list(pl$time, pl$outcome))
  if (!length(prow)) {
    add("DD-10", FALSE, "info", "No placebo test was requested (--placebo-time, --placebo-outcome).", "A placebo treatment time in the pre-period or an outcome the policy cannot affect strengthens the design.")
  } else {
    rej <- Filter(function(r) is.finite(r$p_value) && r$p_value < alpha, prow)
    if (length(rej)) {
      add("DD-10", TRUE, "warn", sprintf("Placebo estimate(s) distinguishable from zero: %s. A placebo effect points to a violated identifying assumption.",
                                         paste(vapply(rej, function(r) sprintf("%s (%s)", r$label, .dd_fp(r$p_value)), character(1)), collapse = "; ")),
          "Do not interpret the main estimate causally until the placebo result is explained.")
    } else {
      add("DD-10", FALSE, "pass", sprintf("%d placebo test(s) run; none distinguishable from zero at alpha = %s.", length(prow), format(alpha)))
    }
  }

  # ---- DD-11 ---------------------------------------------------------------
  if (isTRUE(f$repeated_rows)) {
    add("DD-11", FALSE, "info", sprintf("Up to %d rows share a unit and period. Two-way fixed-effects uses every row (weighted by row); standard errors are clustered at the unit level, which is where treatment is assigned.%s",
                                        f$max_rows_per_cell,
                                        if (isTRUE(res$use_cs)) " The Callaway-Sant'Anna route uses unit-period cell means." else ""),
        "")
  } else {
    add("DD-11", FALSE, "pass", "One row per unit and period.")
  }

  # ---- DD-12 ---------------------------------------------------------------
  ml <- res$missing_labels
  add("DD-12", length(ml) > 0, if (length(ml)) "warn" else "pass",
      if (length(ml)) sprintf("No label was supplied for: %s; a tidied column name was used.", paste(ml, collapse = ", "))
      else "Every reader-facing variable has a label.",
      if (length(ml)) "Pass --labels 'column=Reader-facing label;...' so that tables and prose never show a raw column name." else "")

  do.call(rbind, out)
}

dd_qc_blocking <- function(qc) any(qc$triggered & qc$blocking)

dd_qc_markdown <- function(qc) {
  lines <- c("# QC report: did-analysis", "",
             "| Rule | Status | Severity | Message | Action |", "| --- | --- | --- | --- | --- |")
  esc <- function(x) gsub("|", "\\|", gsub("\n", " ", x, fixed = TRUE), fixed = TRUE)
  for (i in seq_len(nrow(qc))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %s |", qc$code[i], qc$status[i], qc$severity[i],
                              esc(qc$message[i]), esc(qc$action[i])))
  }
  lines <- c(lines, "", "## Rule sources", "")
  for (i in seq_len(nrow(qc))) lines <- c(lines, sprintf("- **%s** %s. Source: %s.", qc$code[i], qc$title[i], qc$source[i]))
  lines
}
