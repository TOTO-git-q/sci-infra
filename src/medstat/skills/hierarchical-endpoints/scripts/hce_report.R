#!/usr/bin/env Rscript
# hce_report.R -- English Methods / Results / Limitations drafts for the medstat
# `hierarchical-endpoints` module.
#
# The wording follows the verbatim exemplar sentences collected in
# acceptance/exemplars/hierarchical-endpoints/PACK.md section 3 (W1..W7): past
# tense, first person active in Methods, the effect written as
# "total wins -> win ratio (CI; P) -> level-by-level win percentages".
#
# Output is English only. Numbers are never retyped here: every value arrives
# already formatted from the same object the tables render from.
#
# ASCII only on purpose.

# Phrases that must never appear in a reader-facing artifact. Each traces to
# the banned-wording list in PACK section 3 (W7), which in turn hangs off the
# JAMA win-ratio guide's rules 1, 2 and 4.
HE_BANNED_PATTERNS <- c(
  "(?i)reduc(ed|es|ing) the risk of [^.]{0,60} by [0-9.]+ ?%",
  "(?i)\\b[0-9.]+ times more effective\\b",
  "(?i)\\bwin ratio\\b[^.]{0,40}\\brisk reduction\\b",
  "(?i)\\brelative risk reduction of [0-9.]+ ?%[^.]{0,40}\\bwin\\b",
  "(?i)\\bhazard ratio of [0-9.]+[^.]{0,20}\\bwin ratio\\b"
)

he_scan_banned <- function(text) {
  hits <- HE_BANNED_PATTERNS[vapply(HE_BANNED_PATTERNS,
                                    function(p) grepl(p, text, perl = TRUE), logical(1))]
  hits
}

.he_oxford <- function(v) {
  v <- v[nzchar(v)]
  n <- length(v)
  if (n == 0) return("")
  if (n == 1) return(v)
  if (n == 2) return(paste(v, collapse = " and "))
  paste0(paste(v[-n], collapse = ", "), ", and ", v[n])
}

HE_HIERARCHY_SOURCES <- c("clinical-severity", "published-guidance", "expert-committee",
                          "patient-involvement", "other")

he_hierarchy_source_text <- function(src, note) {
  base <- switch(src,
    "clinical-severity" = "ordered by clinical severity",
    "published-guidance" = "derived from published guidance",
    "expert-committee" = "defined by an expert committee",
    "patient-involvement" = "informed by patient and public involvement",
    "other" = "established by another documented process")
  if (nzchar(note %||% "")) paste0(base, " (", note, ")") else base
}

# ------------------------------------------------------------------ W1/W2/W3 -

he_methods_win_ratio <- function(x) {
  comp <- .he_oxford(x$components)
  pair_sentence <- if (isTRUE(x$matched)) {
    sprintf(paste0("Each participant assigned to %s was compared with each participant assigned to %s ",
                   "within the same matched set, giving %s pairs in total."),
            x$trt, x$con, he_fmt_count(x$n_pairs))
  } else {
    sprintf(paste0("Each participant assigned to %s was compared with each participant assigned to %s ",
                   "-- an unmatched comparison, so the total number of pairs was %s x %s = %s."),
            x$trt, x$con, he_fmt_count(x$n_t), he_fmt_count(x$n_c), he_fmt_count(x$n_pairs))
  }
  tie_sentence <- switch(x$tie_break,
    "time" = paste0("Where both members of a pair reached the same component, the participant whose ",
                    "event occurred later was declared the winner at that level."),
    "next-level" = paste0("Where both members of a pair reached the same component, no winner was ",
                          "declared at that level and the pair was carried down to the next component."),
    "tie" = paste0("Where both members of a pair reached the same component, the pair was recorded as ",
                   "tied and was not carried down to any lower component."))
  tte_sentence <- if (isTRUE(x$has_tte)) {
    paste0(" For time-to-event components, a winner was declared only on the basis of similar ",
           "observation time, so that a pair was recorded as tied at that level when the follow-up of ",
           "one participant was shorter than the event time of the other.")
  } else ""
  thr_sentence <- if (length(x$threshold_text)) {
    sprintf(" A difference was counted only when it %s: %s.",
            if (identical(x$threshold_rule, "inclusive")) "reached the prespecified minimum"
            else "exceeded the prespecified minimum",
            .he_oxford(x$threshold_text))
  } else ""
  strat_sentence <- if (nzchar(x$strata_join %||% "")) {
    sprintf(paste0(" The analysis was stratified by %s; stratum-specific results were combined using ",
                   "%s weights."), x$strata_join, x$weight_word)
  } else ""
  miss_sentence <- if (isTRUE(x$any_missing)) {
    paste0(" A pair whose members could not be separated at a level because a component value was ",
           "missing was recorded as tied at that level; no values were imputed.")
  } else ""

  c(
    sprintf(paste0("The primary end point was a hierarchical composite of, in order of decreasing ",
                   "clinical priority, %s, assessed at %s. The hierarchy was %s, and was %s."),
            comp, x$timepoint, if (isTRUE(x$prespecified))
              "prespecified in the protocol and statistical analysis plan"
            else "established post hoc, and these results are therefore exploratory",
            x$hierarchy_source_text),
    "",
    paste0(sprintf(paste0("The end point was analysed by the win ratio method, a generalized pairwise ",
                          "comparison approach. %s Within each pair, components were evaluated ",
                          "sequentially from the highest priority, and the comparison terminated as soon ",
                          "as a winner was established; if no winner could be established at any level, ",
                          "the pair was recorded as a tie. %s"), pair_sentence, tie_sentence),
           tte_sentence, thr_sentence, miss_sentence),
    "",
    paste0(sprintf(paste0("The win ratio was calculated as the total number of %s wins divided by the ",
                          "total number of %s wins; ties do not enter this ratio. We therefore also ",
                          "report the win odds, which allocates half of the tied pairs to each group, ",
                          "and the net benefit (win difference), an absolute measure, together with the ",
                          "number and percentage of unresolved ties."), x$trt, x$con),
           strat_sentence,
           sprintf(" Confidence intervals were obtained from %s.", x$ci_sentence),
           # PACK W1 keeps the interval and the test in two separate sentences,
           # and names the test. x$p_test_sentence is empty only on the counts
           # route, where no test was run at all.
           if (nzchar(x$p_test_sentence %||% "")) paste0(" ", x$p_test_sentence) else ""),
    "",
    sprintf("All analyses were performed using %s.", x$software)
  )
}

he_methods_door <- function(x) {
  c(
    sprintf(paste0("The primary outcome was a desirability of outcome ranking (DOOR) at %s, comprising ",
                   "%d ordered categories: %s. Each participant contributed exactly one rank."),
            x$timepoint, length(x$rank_labels), .he_oxford(x$rank_labels)),
    "",
    sprintf(paste0("The treatment difference was summarised as the probability that a randomly selected ",
                   "participant assigned to %s would have a more desirable DOOR than a randomly selected ",
                   "participant assigned to %s, with tied ranks contributing one half. Superiority was ",
                   "concluded if the lower limit of the two-sided %s confidence interval for this ",
                   "probability exceeded 50%%. The interval was obtained from %s."),
            x$trt, x$con, x$conf_pct, x$ci_sentence),
    "",
    sprintf("All analyses were performed using %s.", x$software)
  )
}

he_methods_days_free <- function(x) {
  route <- if (identical(x$dafx_method, "median-difference")) {
    sprintf(paste0("comparing medians, with a percentile bootstrap %s confidence interval for the ",
                   "difference in medians and a Wilcoxon rank-sum test"), x$conf_pct)
  } else {
    paste0("proportional-odds ordinal logistic regression, reporting the odds ratio for a higher ",
           "number of days alive and free of the intervention")
  }
  c(
    sprintf(paste0("The primary outcome was the number of days alive and free of %s through %s. ",
                   "Participants who died on or before that day were assigned 0 days."),
            x$intervention, x$timepoint),
    "",
    sprintf("The outcome was analysed by %s.", route),
    "",
    sprintf("All analyses were performed using %s.", x$software)
  )
}

# --------------------------------------------------------------------- W4/W5 -

he_results_win_ratio <- function(x) {
  lvl_bits <- vapply(seq_along(x$components), function(k) {
    sprintf("%s%% versus %s%%", he_fmt_pct(x$level_p_t[k], x$digits_pct),
            he_fmt_pct(x$level_p_c[k], x$digits_pct))
  }, character(1))
  lvl_sentence <- if (length(lvl_bits) == 1) {
    sprintf("Wins at the only level (%s) were %s for %s versus %s.",
            x$components[1], he_fmt_pct(x$level_p_t[1], x$digits_pct), x$trt,
            paste0(he_fmt_pct(x$level_p_c[1], x$digits_pct), "% for ", x$con))
  } else {
    paste0(sprintf("Wins at the first level (%s) were %s%% for %s versus %s%% for %s",
                   x$components[1], he_fmt_pct(x$level_p_t[1], x$digits_pct), x$trt,
                   he_fmt_pct(x$level_p_c[1], x$digits_pct), x$con),
           paste0(vapply(seq_along(x$components)[-1], function(k)
             sprintf("; at the %s level (%s), %s", .he_ordinal(k), x$components[k], lvl_bits[k]),
             character(1)), collapse = ""),
           ".")
  }
  resolved <- x$p_treatment + x$p_control
  # x$p_treatment / x$p_control / x$p_tie are the RAW shares of all pairwise
  # comparisons, so that every count in this paragraph and the percentage
  # beside it come from the same denominator and the level percentages add up
  # to the total (PACK section 1, T2 self-consistency; anchor D). A stratified
  # estimator is built on weighted win proportions instead, which are quoted
  # here once, named as weighted, next to the statistics they produced.
  weighted_clause <- if (isTRUE(x$props_weighted)) {
    sprintf(paste0(" These stratified statistics are computed from %s-weighted win proportions (%s%% for ",
                   "%s and %s%% for %s), not from the raw percentages of all pairs given above."),
            x$weight_word, he_fmt_pct(x$weighted_p_treatment, x$digits_pct), x$trt,
            he_fmt_pct(x$weighted_p_control, x$digits_pct), x$con)
  } else ""
  c(
    sprintf(paste0("Among %s randomised participants, %s pairwise comparisons were made. There were %s ",
                   "wins (%s%%) in the %s group and %s wins (%s%%) in the %s group, with %s pairs ",
                   "(%s%%) remaining tied."),
            he_fmt_count(x$n_t + x$n_c), he_fmt_count(x$n_pairs),
            he_fmt_count(x$wins), he_fmt_pct(x$p_treatment, x$digits_pct), x$trt,
            he_fmt_count(x$losses), he_fmt_pct(x$p_control, x$digits_pct), x$con,
            he_fmt_count(x$ties), he_fmt_pct(x$p_tie, x$digits_pct)),
    "",
    paste0(sprintf("The %swin ratio was %s (%s CI, %s%s%s%s); the win odds was %s (%s CI, %s%s%s) and the net benefit was %s percentage points (%s CI, %s%s%s).",
                   if (nzchar(x$strata_join %||% "")) "stratified " else "",
                   he_fmt(x$win_ratio, x$digits_win), x$conf_pct,
                   he_fmt(x$win_ratio_ci[1], x$digits_win), x$ci_sep, he_fmt(x$win_ratio_ci[2], x$digits_win),
                   if (is.finite(x$p_value)) sprintf("; %s", .he_p_phrase(x$p_value, x$p_style)) else "",
                   he_fmt(x$win_odds, x$digits_win), x$conf_pct,
                   he_fmt(x$win_odds_ci[1], x$digits_win), x$ci_sep, he_fmt(x$win_odds_ci[2], x$digits_win),
                   he_fmt(100 * x$net_benefit, x$digits_pct), x$conf_pct,
                   he_fmt(100 * x$net_benefit_ci[1], x$digits_pct), x$ci_sep,
                   he_fmt(100 * x$net_benefit_ci[2], x$digits_pct)),
           weighted_clause),
    "",
    paste0(lvl_sentence,
           sprintf(" The hierarchy resolved %s%% of all pairwise comparisons.", he_fmt_pct(resolved, x$digits_pct)),
           sprintf(paste0(" For a randomly chosen %s-%s pair with a winner, the probability that the %s ",
                          "participant was the winner was %s%%."),
                   x$trt, x$con, x$trt, he_fmt_pct(x$p_win_given_untied, x$digits_pct)))
  )
}

he_results_sensitivity <- function(x) {
  if (is.null(x$sens) || !nrow(x$sens)) return(character(0))
  bits <- sprintf("%s (win ratio %s)", tolower(x$sens$analysis), he_fmt(x$sens$win_ratio, x$digits_win))
  c(sprintf(paste0("Results were consistent across rearrangements of the hierarchy: %s, against a main ",
                   "analysis win ratio of %s."),
            .he_oxford(bits), he_fmt(x$win_ratio, x$digits_win)))
}

he_results_door <- function(x) {
  crit <- if (is.finite(x$ci[1]) && x$ci[1] > 0.5) "achieved" else "did not achieve"
  c(sprintf(paste0("The probability that the DOOR outcome was more desirable with %s than with %s was ",
                   "%s%% (%s CI, %s%%%s%s%%), which %s the prespecified criterion for superiority."),
            x$trt, x$con, he_fmt_pct(x$probability, x$digits_pct), x$conf_pct,
            he_fmt_pct(x$ci[1], x$digits_pct), x$ci_sep, he_fmt_pct(x$ci[2], x$digits_pct), crit))
}

he_results_days_free <- function(x) {
  eff <- if (identical(x$dafx_method, "median-difference")) {
    sprintf("a difference in medians of %s days (%s CI, %s%s%s)",
            he_fmt(x$estimate, 1), x$conf_pct, he_fmt(x$ci[1], 1), x$ci_sep, he_fmt(x$ci[2], 1))
  } else {
    sprintf("a proportional odds ratio of %s (%s CI, %s%s%s) for a higher number of free days",
            he_fmt(x$estimate, x$digits_win), x$conf_pct,
            he_fmt(x$ci[1], x$digits_win), x$ci_sep, he_fmt(x$ci[2], x$digits_win))
  }
  c(sprintf(paste0("The median number of days alive and free of %s was %s (IQR %s%s%s) in the %s group ",
                   "and %s (IQR %s%s%s) in the %s group, %s."),
            x$intervention, he_fmt(x$median_t, 1), he_fmt(x$iqr_t[1], 1), x$ci_sep, he_fmt(x$iqr_t[2], 1),
            x$trt, he_fmt(x$median_c, 1), he_fmt(x$iqr_c[1], 1), x$ci_sep, he_fmt(x$iqr_c[2], 1),
            x$con, eff))
}

# ------------------------------------------------------------------------ W7 -

he_limitations <- function(x) {
  out <- c(
    sprintf(paste0("First, the win ratio is a relative measure that excludes tied pairs; in this ",
                   "analysis %s%% of pairwise comparisons remained unresolved, and the win odds is ",
                   "reported alongside for that reason."), he_fmt_pct(x$p_tie, x$digits_pct)),
    paste0("Second, comparisons at levels below the first are made only among pairs that were tied on ",
           "all higher-priority components. That subset is selected, so the balance of wins and losses ",
           "at those levels should not be read as the treatment effect on those component outcomes; ",
           "component-specific effects require separate analyses."),
    paste0("Third, win statistics depend on the censoring distribution and the length of follow-up, ",
           "which limits comparability of the estimate across studies with different follow-up and its ",
           "use in meta-analysis."))
  if (!isTRUE(x$prespecified)) {
    out <- c(out, "Fourth, the hierarchy was not prespecified, and these results are exploratory.")
  }
  out
}

.he_ordinal <- function(k) {
  words <- c("first", "second", "third", "fourth", "fifth", "sixth", "seventh",
             "eighth", "ninth", "tenth")
  if (k <= length(words)) words[k] else sprintf("%dth", k)
}

.he_p_phrase <- function(p, style) {
  s <- he_fmt_p(p, style)
  if (startsWith(s, "<")) sprintf("P %s", s) else sprintf("P = %s", s)
}

# ------------------------------------------------------- assembled documents -

he_methods_md <- function(ctx) {
  # The interpretation guard belongs to the win-ratio route alone. PACK section
  # 6 rule 1 hangs it on "the win/loss balance at level 2 and below", and the
  # DOOR route (one ranking) and the days-alive-and-free route (one measure)
  # have no second level for it to be about; PACK W2 and W3 carry no such
  # paragraph. Printing it there described a hierarchy that does not exist.
  guard <- if (isTRUE(ctx$has_hierarchy)) {
    c("## Interpretation of the hierarchy", "",
      paste0("Only the balance of wins and losses at the highest-priority level can be read ",
             "quantitatively as a treatment effect on that component. Every lower-priority comparison is ",
             "made among pairs that were tied on all components above it, which is a selected subset."),
      "")
  } else NULL
  c(sprintf("# Methods -- %s", ctx$family_label), "",
    "## Statistical analysis", "",
    ctx$methods_body, "",
    guard,
    sprintf("_Analysis id: %s. Produced with %s._", ctx$analysis_id, ctx$r_version))
}

he_results_md <- function(ctx) {
  c(sprintf("# Results -- %s", ctx$family_label), "",
    ctx$results_body, "",
    if (length(ctx$sensitivity_body)) c("## Sensitivity analyses", "", ctx$sensitivity_body, "") else NULL,
    "## Limitations", "",
    ctx$limitations, "",
    "## Table titles", "",
    ctx$table_titles, "",
    "## Figure legends", "",
    ctx$figure_legends, "",
    sprintf("_Analysis id: %s._", ctx$analysis_id))
}
