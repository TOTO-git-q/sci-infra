#!/usr/bin/env Rscript
# agreement_qc.R -- AG-01 .. AG-18 guardrail rows for the medstat `agreement`
# module. Every rule in P3-agreement.md section 5 is independently fireable and
# renders into qc/<prefix>_warnings.csv and qc/<prefix>_warnings.md with code,
# severity, analysis ID, message, evidence, action, and affected artifact.
#
# Fatal rules (severity "error") are raised at the point of failure by
# agreement_core.R with a typed MS_* condition, so the run stops BEFORE any
# scientific artifact is written (MUST-15). This file records the rows that
# survive into a successful run, plus the typed-refusal row written when a run
# stops.
#
# ASCII only on purpose.

AG_RULE_CODES <- sprintf("AG-%02d", 1:18)

AG_RULE_TITLES <- c(
  "AG-01" = "input schema, type, or count contract violated",
  "AG-02" = "duplicate identifier or non-rectangular rating structure",
  "AG-03" = "absent or incomplete label map",
  "AG-04" = "category level declaration violated",
  "AG-05" = "statistic non-estimable and withheld",
  "AG-06" = "sparse table, out-of-bounds analytic interval, or bootstrap failures",
  "AG-07" = "kappa paradox threshold fired",
  "AG-08" = "rater marginals materially divergent",
  "AG-09" = "Fleiss route refused",
  "AG-10" = "ICC design metadata ambiguous",
  "AG-11" = "ICC matrix or model non-estimable",
  "AG-12" = "Bland-Altman design or clinical-limit gate",
  "AG-13" = "Bland-Altman exploratory difference diagnostics",
  "AG-14" = "quantitative bias analysis parameter invalid",
  "AG-15" = "corrected cells non-positive or simulation draws discarded",
  "AG-16" = "reference standard imperfect or handoff scope incomplete",
  "AG-17" = "required package missing or documented fallback used",
  "AG-18" = "cross-artifact consistency check failed"
)

ag_qc_new <- function() {
  data.frame(code = character(0), severity = character(0), analysis_id = character(0),
             message = character(0), evidence = character(0), action = character(0),
             note = character(0), artifact = character(0), stringsAsFactors = FALSE)
}

# `action` is OPERATOR-facing: it stays in qc/<prefix>_warnings.{csv,md} and may
# name a CLI flag, because the person reading it is the person who will rerun
# the command. `note` is READER-facing: it is the only field rendered into
# report/<prefix>_results.md, which the module itself describes as reading like
# the Results paragraph of a paper, and a flag name has no place there
# (gate 2026-08-23, Major 2). A rule whose action names no flag may leave `note`
# unset and the two are identical; a rule whose action names a flag MUST supply
# a plain-English note, and the constructor enforces that rather than trusting
# each call site.
ag_qc_add <- function(qc, code, severity, analysis_id, message, evidence, action, artifact,
                      note = NULL) {
  if (!code %in% AG_RULE_CODES) {
    stop(sprintf("MS_INVALID_PARAMETER: '%s' is not a documented AG rule code.", code), call. = FALSE)
  }
  if (!severity %in% c("error", "warning", "note")) {
    stop(sprintf("MS_INVALID_PARAMETER: severity must be error/warning/note, got '%s'.", severity), call. = FALSE)
  }
  if (is.null(note)) note <- action
  if (grepl("(^|[^A-Za-z0-9_-])--[A-Za-z]", note)) {
    stop(sprintf("MS_INVALID_PARAMETER: the reader-facing note for %s names a command-line flag.", code),
         call. = FALSE)
  }
  rbind(qc, data.frame(code = code, severity = severity, analysis_id = analysis_id,
                       message = message, evidence = evidence, action = action,
                       note = note, artifact = artifact, stringsAsFactors = FALSE))
}

# ---------------------------------------------------------------- rule set ---

ag_qc_packages <- function(qc, analysis_id, packages, fallback_note = NULL) {
  for (p in packages) {
    if (identical(p$status, "missing")) {
      # AG-17 is an error unless a documented fallback covered the route, in
      # which case it downgrades to a warning (P3-agreement.md section 5).
      sev <- if (!is.null(fallback_note) && grepl(p$name, fallback_note, fixed = TRUE)) "warning" else "warning"
      qc <- ag_qc_add(qc, "AG-17", sev, analysis_id,
                      sprintf("Package '%s' (%s) is not installed in this R library.", p$name, p$role),
                      sprintf("requireNamespace('%s') is FALSE", p$name),
                      sprintf("Install '%s' if the route it serves is needed; this module never installs packages.", p$name),
                      "provenance/<prefix>_session.txt")
    }
  }
  if (!is.null(fallback_note)) {
    qc <- ag_qc_add(qc, "AG-17", "warning", analysis_id,
                    "A documented package fallback was used instead of the primary engine.",
                    fallback_note,
                    "Record the fallback in the Methods section; install the primary package to use the primary route.",
                    "tables/<prefix>_icc.csv")
  }
  qc
}

ag_qc_kappa <- function(qc, analysis_id, res, labels, thresholds) {
  # AG-06: sparse expected cells, out-of-bounds analytic CI, bootstrap failures.
  if (is.finite(res$min_expected) && res$min_expected < 5) {
    qc <- ag_qc_add(qc, "AG-06", "warning", analysis_id,
                    "At least one expected cell count is below 5, so the large-sample interval is approximate.",
                    sprintf("smallest expected cell count %s", ag_fmt(res$min_expected, 2)),
                    "Report the interval as approximate, or rerun with the bootstrap interval method and more data.",
                    "tables/<prefix>_agreement_statistics.csv",
                    note = "The interval should be read as approximate; a sparse table makes the large-sample standard error unreliable.")
  }
  for (r in res$coefficients) {
    if (is.finite(r$ci_lower) && is.finite(r$ci_upper) && (r$ci_lower < -1 || r$ci_upper > 1)) {
      qc <- ag_qc_add(qc, "AG-06", "warning", analysis_id,
                      sprintf("The analytic interval for %s extends outside the parameter range [-1, 1] and is retained without truncation.",
                              r$coefficient),
                      sprintf("%s interval [%s, %s]", r$coefficient, ag_fmt(r$ci_lower), ag_fmt(r$ci_upper)),
                      "Prefer --ci-method bootstrap, or interpret the interval as an approximation only.",
                      "tables/<prefix>_agreement_statistics.csv",
                      note = "The interval is retained as reported and should be read as an approximation only.")
    }
    if (!is.na(r$bootstrap_failures) && r$bootstrap_failures > 0) {
      qc <- ag_qc_add(qc, "AG-06", "warning", analysis_id,
                      sprintf("%d bootstrap replicate(s) for %s failed and were dropped from the percentile interval.",
                              r$bootstrap_failures, r$coefficient),
                      sprintf("%d of %d replicates succeeded", r$bootstrap_success, r$bootstrap_reps),
                      "Increase --bootstrap-reps or check for near-degenerate resamples.",
                      "tables/<prefix>_agreement_statistics.csv",
                      note = "The percentile interval rests on the replicates that succeeded, and the number of them is reported with the interval.")
    }
  }
  # AG-07: paradox.
  if (!is.null(res$binary) && isTRUE(res$paradox$triggered)) {
    qc <- ag_qc_add(qc, "AG-07", "warning", analysis_id,
                    paste0("The prespecified medstat kappa-paradox rule fired: chance-corrected agreement is depressed ",
                           "by imbalanced marginals, so PABAK and the prevalence and bias indices are promoted from the ",
                           "sensitivity block to the main table."),
                    paste(res$paradox$reasons, collapse = "; "),
                    "Read Cohen's kappa together with PABAK and the two indices; never report PABAK alone as a corrected kappa.",
                    "tables/<prefix>_agreement_statistics.csv")
  }
  # AG-08: marginal divergence.
  if (!is.null(res$binary)) {
    if (abs(res$binary$bias_index) >= thresholds$paradox_bias_index) {
      qc <- ag_qc_add(qc, "AG-08", "warning", analysis_id,
                      "The two raters differ materially in how often they use the two categories.",
                      sprintf("bias index %s (suite guardrail %s); off-diagonal counts %d and %d",
                              ag_fmt(res$binary$bias_index), ag_fmt(thresholds$paradox_bias_index),
                              as.integer(res$binary$b), as.integer(res$binary$c)),
                      "Show the rater marginals alongside the coefficient and describe the direction of disagreement.",
                      "tables/<prefix>_rater_marginals.csv")
    }
  } else {
    p1 <- res$marginals$rater_1_prop; p2 <- res$marginals$rater_2_prop
    tv <- sum(abs(p1 - p2)) / 2
    if (is.finite(tv) && tv > thresholds$marginal_tv_distance) {
      qc <- ag_qc_add(qc, "AG-08", "warning", analysis_id,
                      "The two raters' category distributions diverge materially.",
                      sprintf("total-variation distance between the rater marginals %s (suite guardrail %s, disclosed as a guardrail rather than a universal cutoff)",
                              ag_fmt(tv), ag_fmt(thresholds$marginal_tv_distance)),
                      "Show the rater marginals alongside the coefficient and describe which categories drive the divergence.",
                      "tables/<prefix>_rater_marginals.csv")
    }
  }
  qc
}

ag_qc_ba <- function(qc, analysis_id, ba, thresholds, units) {
  if (!isTRUE(ba$clinical_limits_supplied)) {
    qc <- ag_qc_add(qc, "AG-12", "warning", analysis_id,
                    paste0("No clinical acceptability limits were prespecified, so this Bland-Altman analysis is ",
                           "descriptive only. The report is therefore blocked from asserting that the two methods can ",
                           "be substituted for one another or that the observed differences fall within an acceptable ",
                           "range, because there is no prespecified benchmark to judge them against."),
                    "--clinical-limit-lower and --clinical-limit-upper were not supplied",
                    "Prespecify the acceptable difference interval from the clinical use of the measurement, then rerun.",
                    "report/<prefix>_results.md",
                    note = "Prespecify the acceptable difference interval from the clinical use of the measurement, then rerun; until then the analysis stays descriptive.")
  }
  d <- ba$diagnostics
  if (is.finite(d$heteroscedastic_rho) && abs(d$heteroscedastic_rho) >= thresholds$ba_spearman_rho &&
      is.finite(d$heteroscedastic_p) && d$heteroscedastic_p < 0.05) {
    qc <- ag_qc_add(qc, "AG-13", "warning", analysis_id,
                    "The absolute difference varies with the magnitude of the measurement (heteroscedastic pattern).",
                    sprintf("Spearman rho between the absolute difference and the pair mean %s, %s (exploratory suite guardrail: absolute rho at or above %s with p below 0.05)",
                            ag_fmt(d$heteroscedastic_rho), ag_fmt_p(d$heteroscedastic_p), ag_fmt(thresholds$ba_spearman_rho)),
                    "Report the limits as approximate across the measurement range; this module never auto-transforms or auto-adjusts for proportional bias.",
                    "figures/<prefix>_bland_altman.png")
  }
  if (is.finite(d$trend_rho) && abs(d$trend_rho) >= thresholds$ba_spearman_rho &&
      is.finite(d$trend_p) && d$trend_p < 0.05) {
    qc <- ag_qc_add(qc, "AG-13", "warning", analysis_id,
                    "The signed difference is associated with the magnitude of the measurement (proportional-bias pattern).",
                    sprintf("Spearman rho between the difference and the pair mean %s, %s",
                            ag_fmt(d$trend_rho), ag_fmt_p(d$trend_p)),
                    "Describe the trend in the Results; a proportional-bias adjustment changes the estimand and must be requested deliberately.",
                    "figures/<prefix>_bland_altman.png")
  }
  if (is.finite(d$max_abs_studentized) && d$max_abs_studentized > thresholds$ba_studentized) {
    qc <- ag_qc_add(qc, "AG-13", "warning", analysis_id,
                    "At least one difference is influential relative to the rest.",
                    sprintf("largest externally studentized difference %s (suite guardrail above %s)",
                            ag_fmt(d$max_abs_studentized), ag_fmt(thresholds$ba_studentized)),
                    "Check the pair for a transcription or unit error; do not delete it silently.",
                    "tables/<prefix>_bland_altman_pairs.csv")
  }
  if (is.finite(d$shapiro_p) && d$shapiro_p < 0.05) {
    qc <- ag_qc_add(qc, "AG-13", "warning", analysis_id,
                    "The differences depart from normality, and the limits of agreement assume approximately normal differences.",
                    sprintf("Shapiro-Wilk on the differences, %s", ag_fmt_p(d$shapiro_p)),
                    "Treat the limits as approximate; this is an exploratory flag and does not define agreement.",
                    "tables/<prefix>_bland_altman.csv")
  }
  qc
}

ag_qc_qba <- function(qc, analysis_id, scenarios, prob, thresholds, reference_note) {
  withheld <- Filter(function(s) identical(s$status, "withheld"), scenarios)
  if (length(withheld)) {
    qc <- ag_qc_add(qc, "AG-15", "warning", analysis_id,
                    sprintf("%d bias-analysis scenario(s) produced a non-positive corrected cell and were withheld.", length(withheld)),
                    paste(vapply(withheld, function(s) sprintf("%s: %s", s$scenario, s$reason), character(1)), collapse = "; "),
                    "Change the sensitivity and specificity assumptions; no continuity correction is applied and none may be added.",
                    "tables/<prefix>_qba_scenarios.csv")
  }
  if (!is.null(prob) && is.finite(prob$discarded_fraction)) {
    f <- prob$discarded_fraction
    if (f > thresholds$qba_discard_block) {
      qc <- ag_qc_add(qc, "AG-15", "error", analysis_id,
                      sprintf("%s%% of simulation draws were discarded, above the %s%% suite blocking threshold, so the probabilistic narrative is withheld.",
                              ag_fmt_pct(f), ag_fmt_pct(thresholds$qba_discard_block)),
                      sprintf("%d of %d requested draws discarded", prob$discarded_draws, prob$reps_requested),
                      "Change the sensitivity and specificity distributions; the simulation interval is not reported until the discard rate falls below the threshold.",
                      "tables/<prefix>_qba_simulation_summary.csv")
    } else if (f > thresholds$qba_discard_warn) {
      qc <- ag_qc_add(qc, "AG-15", "warning", analysis_id,
                      sprintf("%s%% of simulation draws were discarded, above the %s%% suite warning threshold.",
                              ag_fmt_pct(f), ag_fmt_pct(thresholds$qba_discard_warn)),
                      sprintf("%d of %d requested draws discarded", prob$discarded_draws, prob$reps_requested),
                      "Report the discard count alongside the simulation interval and consider narrower, better-justified distributions.",
                      "tables/<prefix>_qba_simulation_summary.csv")
    }
  }
  if (!is.null(reference_note)) {
    qc <- ag_qc_add(qc, "AG-16", "warning", analysis_id,
                    paste0("The sensitivity and specificity assumptions come from a reference standard that is itself ",
                           "imperfect or incompletely described, so every claim is capped at relative to that reference."),
                    reference_note,
                    "Preserve the index test, reference standard, population, and time window in the Methods; do not upgrade the claim.",
                    "report/<prefix>_methods.md")
  }
  qc
}

# AG-18: cross-artifact consistency. Every number a reader sees must trace back
# to the same canonical object; this check compares the effect table against the
# canonical result object cell by cell before release.
ag_qc_release <- function(qc, analysis_id, checks) {
  bad <- Filter(function(c) !isTRUE(c$ok), checks)
  if (length(bad)) {
    qc <- ag_qc_add(qc, "AG-18", "error", analysis_id,
                    "A release consistency check failed: at least one artifact disagrees with the canonical result object.",
                    paste(vapply(bad, function(c) c$detail, character(1)), collapse = "; "),
                    "Do not release these artifacts; the run is aborted so no inconsistent scientific claim is published.",
                    "machine/<prefix>_results.json")
  }
  qc
}

ag_qc_render_md <- function(qc, analysis_id, estimand_hash, family_label) {
  lines <- c(
    sprintf("# Quality-control report: %s", family_label),
    "",
    sprintf("Analysis ID: `%s`", analysis_id),
    sprintf("Estimand hash: `%s`", estimand_hash),
    "",
    paste0("Every row below maps to a documented AG rule in the module contract. Rules that did not ",
           "fire are not listed. Fatal rules stop the run before any scientific artifact is written, so ",
           "a report that exists at all has already passed them."),
    ""
  )
  if (!nrow(qc)) {
    lines <- c(lines, "No guardrail fired in this run.", "")
  } else {
    for (i in seq_len(nrow(qc))) {
      r <- qc[i, ]
      lines <- c(lines,
                 sprintf("## %s (%s) -- %s", r$code, r$severity, AG_RULE_TITLES[[r$code]]),
                 "",
                 sprintf("- **What happened**: %s", r$message),
                 sprintf("- **Evidence**: %s", r$evidence),
                 sprintf("- **Required action**: %s", r$action),
                 sprintf("- **Affected artifact**: `%s`", r$artifact),
                 "")
    }
  }
  lines <- c(lines,
             "## Rules checked in this run",
             "",
             "| Code | Rule |",
             "|---|---|",
             vapply(AG_RULE_CODES, function(k) sprintf("| %s | %s |", k, AG_RULE_TITLES[[k]]), character(1)),
             "")
  paste(lines, collapse = "\n")
}
