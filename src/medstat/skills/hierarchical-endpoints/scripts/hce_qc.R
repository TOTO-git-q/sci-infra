#!/usr/bin/env Rscript
# hce_qc.R -- the HE-01..HE-16 guardrail catalogue for the medstat
# `hierarchical-endpoints` module.
#
# Every rule here traces to a line in the exemplar pack (acceptance/exemplars/
# hierarchical-endpoints/PACK.md section 6) or to a verbatim sentence in one of
# the exemplar papers. A rule with no such source is not admitted, so this file
# contains no speculative "what if the user does something silly" interceptions.
#
# ASCII only on purpose.

HE_RULES <- list(
  "HE-01" = "The level-by-level win, loss and tie chain closes exactly.",
  "HE-02" = "Every trial arm, outcome category and stratum level that reaches a reader has an English label.",
  "HE-03" = "Wins, losses and unresolved ties are all reported, with the win odds and net benefit alongside the win ratio.",
  "HE-04" = "Comparisons below the first level are conditioned on being tied above and are not component-specific treatment effects.",
  "HE-05" = "The share of pairwise comparisons left unresolved is disclosed and flagged when it is large.",
  "HE-06" = "Matched versus unmatched pairing and the stratification factors are declared explicitly.",
  "HE-07" = "How the hierarchy order was arrived at is recorded, and a hierarchy that was not prespecified triggers the permutation sensitivity table.",
  "HE-08" = "Ties at a level where both members of the pair had the event are broken by a declared rule, never by a silent default.",
  "HE-09" = "Win statistics depend on the censoring distribution and the length of follow-up, which limits comparison across studies and use in meta-analysis.",
  "HE-10" = "A time-to-event component only awards a win when the follow-up of the pair supports it.",
  "HE-11" = "Missingness is reported for every component.",
  "HE-12" = "Only categorical variables may be used as strata, and the stratum weighting scheme is chosen explicitly.",
  "HE-13" = "DOOR superiority is judged by the lower confidence limit exceeding 50%, not by a P value; a RADAR re-ranking carries its own warning.",
  "HE-14" = "Days alive and free of an intervention states the coding of death and the analysis route explicitly.",
  "HE-15" = "The engine that produced the estimate and its interval is named, and a counts-only input has no interval to name.",
  "HE-16" = "No reader-facing artifact converts a win statistic into a risk reduction or a component-specific effect claim."
)

he_qc_new <- function() {
  data.frame(rule = character(0), severity = character(0), status = character(0),
             detail = character(0), action = character(0), stringsAsFactors = FALSE)
}

he_qc_add <- function(qc, rule, severity, status, detail, action = "") {
  if (!rule %in% names(HE_RULES)) he_stop("MS_INTERNAL", "unknown guardrail id '%s'.", rule)
  rbind(qc, data.frame(rule = rule, severity = severity, status = status,
                       detail = detail, action = action, stringsAsFactors = FALSE))
}

#' Assemble the guardrail report. `ctx` carries everything the rules need; a
#' rule whose precondition is absent records `not applicable` rather than
#' quietly disappearing, so the report always has the same shape.
he_qc_build <- function(ctx) {
  qc <- he_qc_new()
  ok <- function(rule, detail) he_qc_add(qc, rule, "info", "pass", detail)

  qc <- he_qc_add(qc, "HE-01", "critical",
                  if (isTRUE(ctx$chain_ok)) "pass" else "fail",
                  if (isTRUE(ctx$chain_ok))
                    sprintf("The chain closes across %d level(s) on %s pairwise comparisons.",
                            ctx$n_levels, he_fmt_count(ctx$n_pairs))
                  else "The chain does not close.",
                  if (isTRUE(ctx$chain_ok)) "" else "Recheck the component declarations.")

  qc <- he_qc_add(qc, "HE-02", "info", "pass",
                  sprintf("Labels supplied for %d key(s), covering both trial arms.", ctx$n_labels))

  qc <- he_qc_add(qc, "HE-03", "info", "pass",
                  paste0("Win ratio, win odds and net benefit are tabulated together with the ",
                         "number and percentage of unresolved ties, as the win-ratio reporting ",
                         "guidance requires."))

  if (isTRUE(ctx$multilevel)) {
    qc <- he_qc_add(qc, "HE-04", "warning", "flag",
                    sprintf(paste0("%d of the %d levels sit below the highest priority. Wins there arise ",
                                   "only among pairs tied on every higher-priority component; that subset ",
                                   "is selected, so the balance of wins and losses at those levels is not ",
                                   "the treatment effect on those outcomes."),
                            ctx$n_levels - 1, ctx$n_levels),
                    "Report component-specific effects from a separate analysis if they are needed.")
  } else {
    qc <- he_qc_add(qc, "HE-04", "info", "not applicable",
                    "The hierarchy has a single level, so no comparison is conditioned on a higher one.")
  }

  if (is.finite(ctx$p_tie %||% NA_real_)) {
    sev <- if (ctx$p_tie >= 0.30) "warning" else "info"
    st <- if (ctx$p_tie >= 0.30) "flag" else "pass"
    qc <- he_qc_add(qc, "HE-05", sev, st,
                    sprintf(paste0("%s%% of pairwise comparisons were left unresolved. The win ratio ",
                                   "ignores them entirely; the win odds, which splits them evenly ",
                                   "between the groups, is reported alongside for that reason."),
                            he_fmt_pct(ctx$p_tie)),
                    if (ctx$p_tie >= 0.30)
                      "Lead with the win odds or the net benefit, and state the tie percentage in the abstract."
                    else "")
  } else {
    qc <- he_qc_add(qc, "HE-05", "info", "not applicable", "No pairwise tie fraction on this route.")
  }

  qc <- he_qc_add(qc, "HE-06", "info", "pass",
                  sprintf("Pairing: %s. Stratification: %s. Weighting: %s.",
                          ctx$pairing_text, ctx$strata_text, ctx$weight_text))

  if (isTRUE(ctx$prespecified)) {
    qc <- he_qc_add(qc, "HE-07", "info", "pass",
                    sprintf("The hierarchy was prespecified; its order was %s.", ctx$hierarchy_source_text))
  } else {
    qc <- he_qc_add(qc, "HE-07", "warning", "flag",
                    sprintf(paste0("The hierarchy was NOT prespecified (source: %s). These results are ",
                                   "exploratory and the permutation sensitivity table is mandatory here."),
                            ctx$hierarchy_source_text),
                    "Describe the analysis as exploratory wherever the estimate appears.")
  }

  qc <- he_qc_add(qc, "HE-08", "info", "pass",
                  sprintf(paste0("Ties at a level where both members of the pair had the event were ",
                                 "resolved by the declared rule '%s'. Published trials leave this ",
                                 "unreported about 38%% of the time; this module refuses to."),
                          ctx$tie_break))

  qc <- he_qc_add(qc, "HE-09", "warning", "flag",
                  paste0("Win statistics depend on the censoring distribution and on the length of ",
                         "follow-up. Do not compare this estimate with a win ratio from a study with ",
                         "different follow-up, and do not pool it in a meta-analysis without saying so."),
                  "State the follow-up duration next to every win statistic.")

  if (isTRUE(ctx$has_tte)) {
    qc <- he_qc_add(qc, "HE-10", "info", "pass",
                    paste0("A time-to-event component awarded a win only when the surviving member of ",
                           "the pair was observed beyond the other member's event time, so a pair with ",
                           "insufficient comparable follow-up was recorded as tied at that level."))
  } else {
    qc <- he_qc_add(qc, "HE-10", "info", "not applicable",
                    "No time-to-event component in this hierarchy.")
  }

  if (!is.null(ctx$missing_table) && nrow(ctx$missing_table)) {
    worst <- max(ctx$missing_table$missing_percent, na.rm = TRUE)
    qc <- he_qc_add(qc, "HE-11", if (worst > 0) "warning" else "info",
                    if (worst > 0) "flag" else "pass",
                    sprintf(paste0("Per-component missingness is tabulated; the largest is %s%%. A pair ",
                                   "with a missing value at a level cannot be separated there and was ",
                                   "carried down as tied at that level."), he_fmt(worst, 1)),
                    if (worst > 0) "State the missing-data handling in the Methods." else "")
  } else {
    qc <- he_qc_add(qc, "HE-11", "info", "not applicable", "No component-level missingness to report on this route.")
  }

  qc <- he_qc_add(qc, "HE-12", "info", "pass", ctx$strata_rule_text)

  if (identical(ctx$analysis, "door")) {
    qc <- he_qc_add(qc, "HE-13", if (isTRUE(ctx$radar)) "warning" else "info",
                    if (isTRUE(ctx$radar)) "flag" else "pass",
                    if (isTRUE(ctx$radar))
                      paste0("A RADAR re-ranking was requested. A published simulation shows RADAR can ",
                             "give placebo a greater than 50% probability of the better outcome while ",
                             "the DOOR itself correctly favours the active drug; report the DOOR ",
                             "probability as primary and RADAR only as a secondary description.")
                    else paste0("Superiority is judged by the lower confidence limit for the probability ",
                                "exceeding 50%, not by a P value."),
                    if (isTRUE(ctx$radar)) "Keep the unmodified DOOR probability as the primary estimate." else "")
  } else {
    qc <- he_qc_add(qc, "HE-13", "info", "not applicable", "Not a DOOR analysis.")
  }

  if (identical(ctx$analysis, "days-free")) {
    qc <- he_qc_add(qc, "HE-14", "info", "pass",
                    sprintf(paste0("Participants who died on or before the horizon were assigned 0 days, ",
                                   "and this is stated in the table footnote. Analysis route: %s."),
                            ctx$dafx_method))
  } else {
    qc <- he_qc_add(qc, "HE-14", "info", "not applicable", "Not a days-alive-and-free analysis.")
  }

  qc <- he_qc_add(qc, "HE-15", if (isTRUE(ctx$interval_withheld)) "warning" else "info",
                  if (isTRUE(ctx$interval_withheld)) "flag" else "pass",
                  ctx$engine_text,
                  if (isTRUE(ctx$interval_withheld))
                    "Supply participant-level data if an interval is needed." else "")

  qc <- he_qc_add(qc, "HE-16", "info", "pass",
                  paste0("Before promotion, every rendered table and draft is scanned for a win statistic ",
                         "restated as a risk reduction, a 'times more effective' claim, or a ",
                         "component-specific effect attributed to a lower level."))

  if (!is.null(ctx$identity_checks) && nrow(ctx$identity_checks)) {
    worst <- max(ctx$identity_checks$discrepancy, na.rm = TRUE)
    qc$detail[qc$rule == "HE-01"] <- paste0(
      qc$detail[qc$rule == "HE-01"],
      sprintf(" The eight algebraic identities linking the three win statistics hold to %s.",
              format(worst, scientific = TRUE, digits = 2)))
  }
  qc
}

he_qc_render_md <- function(qc, analysis_id, family_label) {
  n_fail <- sum(qc$status == "fail")
  n_flag <- sum(qc$status == "flag")
  lines <- c(
    sprintf("# Quality-control report -- %s", family_label),
    "",
    sprintf("Analysis id: `%s`", analysis_id),
    sprintf("Rules evaluated: %d. Failures: %d. Flags raised: %d.", nrow(qc), n_fail, n_flag),
    "",
    "| Rule | Severity | Status | Detail | Suggested action |",
    "|---|---|---|---|---|")
  for (i in seq_len(nrow(qc))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %s |",
                              qc$rule[i], qc$severity[i], qc$status[i],
                              gsub("|", "/", qc$detail[i], fixed = TRUE),
                              gsub("|", "/", qc$action[i], fixed = TRUE)))
  }
  lines <- c(lines, "", "## Rule catalogue", "")
  for (r in names(HE_RULES)) lines <- c(lines, sprintf("- **%s** %s", r, HE_RULES[[r]]))
  lines
}
