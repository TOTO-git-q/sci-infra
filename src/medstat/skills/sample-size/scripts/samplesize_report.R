# samplesize_report.R -- Methods-paragraph drafting for the sample-size
# skill. ASCII only on purpose (CONVENTIONS.md rule 2).
#
# English only: this module's deliverables are English-only by house rule
# (unlike assoc-workflow, which offers --lang cn/both), so there is no
# methods_cn()/results_cn() pair here.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.fmt_num <- function(x, digits = 3) {
  if (is.null(x) || (length(x) == 1 && is.na(x))) return("NA")
  if (length(x) > 1) return(paste(vapply(x, .fmt_num, character(1), digits = digits), collapse = ", "))
  trimws(formatC(x, format = "g", digits = digits, width = 1))
}
.pct <- function(x) if (is.null(x) || is.na(x)) "NA" else sprintf("%.0f%%", 100 * x)

# Reader-facing labels are optional context, never data-column names. Missing
# labels deliberately fall back to generic phrases so the draft/table cannot
# expose an internal variable name.
.reader_label <- function(labels, key, fallback) {
  x <- labels[[key]]
  if (is.null(x) || length(x) == 0 || is.na(x) || !nzchar(trimws(x))) return(fallback)
  gsub("[[:space:]]+", " ", trimws(x))
}

.is_two_arm_design <- function(design) {
  design %in% c("mean_2sample", "mean_2sample_ni", "prop_2sample", "prop_2sample_ni", "survival_logrank")
}

# .assumption_phrase(res): a design-specific sentence fragment describing the
# raw-scale assumptions that produced the effect size. One case per design
# (kept in this single switch rather than 18 separate functions, since each
# branch is 1-3 lines and the shared structure -- "assuming X (effect = Y)"
# -- is the same throughout).
.assumption_phrase <- function(res, labels = list()) {
  outcome <- .reader_label(labels, "outcome", "the outcome")
  group1 <- .reader_label(labels, "group1", "group 1")
  group2 <- .reader_label(labels, "group2", "group 2")
  a <- res$assumptions
  switch(res$design,
    mean_2sample = sprintf("for %s, assuming %s and %s means of %s and %s with a %s (Cohen's d = %s)",
                            outcome, group1, group2, .fmt_num(a$mean1), .fmt_num(a$mean2),
                            sprintf("pooled SD of %s", .fmt_num(a$sd_pooled)), .fmt_num(res$effect$value)),    mean_paired = sprintf("assuming a mean paired difference of %s with an SD of the differences of %s (Cohen's d = %s)",
                           .fmt_num(a$mean_diff), .fmt_num(a$sd_diff), .fmt_num(res$effect$value)),
    mean_1sample = sprintf("assuming a sample mean of %s against a reference value of %s with an SD of %s (Cohen's d = %s)",
                            .fmt_num(a$mean), .fmt_num(a$mu0), .fmt_num(a$sd), .fmt_num(res$effect$value)),
    # Defect E3: the signed direction convention is stated in the draft.
    mean_2sample_ni = sprintf("assuming a pooled SD of %s, a true mean difference (group 1 minus group 2) of %s, and a non-inferiority/superiority margin of %s (%s)",
                               .fmt_num(a$sigma), .fmt_num(a$assumed_true_difference), .fmt_num(a$margin), res$hypothesis),
    prop_2sample = sprintf("for %s, assuming %s and %s proportions of %s and %s (Cohen's h = %s)",
                            outcome, group1, group2, .fmt_num(a$p1), .fmt_num(a$p2), .fmt_num(res$effect$value)),    prop_1sample = sprintf("assuming a sample proportion of %s against a reference value of %s (Cohen's h = %s)",
                            .fmt_num(a$p), .fmt_num(a$p0), .fmt_num(res$effect$value)),
    prop_2sample_ni = sprintf("assuming proportions of %s (p1, group 1) and %s (p2, group 2) (an assumed true difference p1 - p2 of %s) and a non-inferiority/superiority margin of %s (%s)",
                               .fmt_num(a$p1), .fmt_num(a$p2), .fmt_num(res$effect$value), .fmt_num(a$margin), res$hypothesis),
    prop_paired_mcnemar = sprintf("assuming discordant-pair proportions of p10 = %s and p01 = %s",
                                   .fmt_num(a$p10), .fmt_num(a$p01)),
    anova = sprintf("assuming %d groups with Cohen's f = %s%s", a$k, .fmt_num(res$effect$value),
                     if (!is.null(a$means)) sprintf(" (derived from group means %s and a common SD of %s)", .fmt_num(a$means), .fmt_num(a$sd)) else ""),
    correlation = sprintf("assuming a population correlation of r = %s", .fmt_num(res$effect$value)),
    chisq_gof = sprintf("comparing a null distribution of (%s) against an alternative of (%s) across %d categories (Cohen's w = %s)",
                         .fmt_num(a$props_null), .fmt_num(a$props_alt), a$df + 1, .fmt_num(res$effect$value)),
    chisq_assoc = sprintf("assuming Cohen's w = %s for a %d x %d contingency table (df = %d)",
                           .fmt_num(res$effect$value), a$rows, a$cols, a$df),
    survival_logrank = sprintf("assuming a hazard ratio of %s%s", .fmt_num(res$effect$value),
                                if (!is.null(a$event_prob) && !is.na(a$event_prob))
                                  sprintf(" and an anticipated pooled event probability of %s over the planned follow-up", .pct(a$event_prob)) else ""),
    diagnostic_sens = sprintf("assuming a true sensitivity of %s at a disease prevalence of %s, targeting a %s-wide %s%% confidence interval",
                               .fmt_num(a$sens), .pct(a$prevalence), .fmt_num(a$conf_width), .fmt_num(100 * a$conf_level, 4)),
    diagnostic_spec = sprintf("assuming a true specificity of %s at a disease prevalence of %s, targeting a %s-wide %s%% confidence interval",
                               .fmt_num(a$spec), .pct(a$prevalence), .fmt_num(a$conf_width), .fmt_num(100 * a$conf_level, 4)),
    diagnostic_auc = sprintf("assuming a true AUC of %s at a disease prevalence of %s, targeting a %s-wide %s%% confidence interval",
                              .fmt_num(a$auc), .pct(a$prevalence), .fmt_num(a$conf_width), .fmt_num(100 * a$conf_level, 4)),
    prediction_model = sprintf("following the Riley et al. minimum sample size criteria for a %s outcome prediction model (%s)",
                                switch(as.character(res$effect$value), b = "binary", c = "continuous", s = "time-to-event", as.character(res$effect$value)),
                                paste(sprintf("%s = %s", names(a), vapply(a, .fmt_num, character(1))), collapse = ", ")),
    prediction_model_validation = sprintf("following the Riley/Archer external-validation sample size criteria for a %s outcome prediction model (%s)",
                                           switch(as.character(res$effect$value), b = "binary", c = "continuous", s = "time-to-event", as.character(res$effect$value)),
                                           paste(sprintf("%s = %s", names(a), vapply(a, .fmt_num, character(1))), collapse = ", ")),
    sprintf("using the stated design assumptions")
  )
}

.gcd <- function(a, b) { while (b != 0) { t <- b; b <- a %% b; a <- t }; a }

# .ratio_phrase(n1, n2, ratio): the allocation-ratio clause, PREFERABLY
# derived from the ACTUAL computed arm sizes reduced to the smallest integer
# pair with the same ratio (e.g. n1=104, n2=208 -> "1:2"), so it is incapable
# of disagreeing with the arm sizes printed a few words later in the same
# sentence -- it is built from the same two numbers, not a second source.
#
# That reduction is only trustworthy when n1/n2 were built as one arm THEN
# the other scaled by --ratio (n2 = ceil(n1 * ratio), as every two-arm engine
# now does). A design that instead derives both arms independently from a
# shared total (e.g. a total split as n1 = ceil(total/(1+ratio)), n2 = total
# - n1) can land on a co-prime pair purely from rounding even when the
# intended ratio is a clean "1:2" -- reducing THAT pair via GCD prints a
# nonsensical "124:123" or "313:625" instead. When the reduced pair is not
# itself small (<=10 either side) or the arms are nearly equal by rounding
# alone (|n2/n1 - 1| < 0.05, not worth a ratio clause), this falls back to
# describing the DECLARED --ratio instead -- the number the investigator
# actually asked for, which by construction cannot disagree with itself --
# or suppresses the clause entirely when no such ratio is available.
.ratio_phrase <- function(n1, n2, ratio = NULL, labels = list()) {
  group1 <- .reader_label(labels, "group1", "group 1")
  group2 <- .reader_label(labels, "group2", "group 2")
  if (is.na(n1) || is.na(n2) || n1 <= 0 || n2 <= 0 || n1 == n2) return("")
  g <- .gcd(n1, n2)
  r1 <- n1 %/% g; r2 <- n2 %/% g
  near_balanced <- abs(n2 / n1 - 1) < 0.05
  if (r1 <= 10 && r2 <= 10 && !near_balanced) {
    return(sprintf(", with a %d:%d allocation ratio (%s:%s)", r1, r2, group1, group2))
  }
  if (is.null(ratio) || is.na(ratio) || ratio <= 0 || abs(ratio - 1) < 0.05) return("")
  if (ratio >= 1) sprintf(", with a declared 1:%s allocation ratio (%s:%s)", .fmt_num(ratio), group1, group2)
  else sprintf(", with a declared %s:1 allocation ratio (%s:%s)", .fmt_num(1 / ratio), group1, group2)
}

#' .n_phrase(res, dropout): `res`'s n1/n2/n_total are always the ANALYSABLE
#' (pre-dropout) numbers -- this function itself computes and reports the
#' dropout-inflated recruitment target when `dropout` is given, so a caller
#' never has to choose between passing pre- or post-inflation numbers in.
#' The per-arm detail noun is design-specific (pairs / per group / with
#' disease vs without disease), not inferred from NA-ness alone, so a paired
#' design never gets "83 (83 per group)" (implying 166 people) instead of
#' "83 pairs", and a diagnostic design never gets a bare "group 1"/"group 2"
#' label on what are actually disease-status strata.
.n_phrase <- function(res, dropout = NULL, labels = list()) {
  if (res$design %in% SS_NEW_DESIGNS) return(.n_phrase_new(res, dropout, labels))
  has_dropout <- !is.null(dropout) && !is.na(dropout) && dropout > 0
  n_totr <- if (has_dropout && !is.na(res$n_total)) ceiling(res$n_total / (1 - dropout)) else NA_integer_

  parts <- character(0)
  if (!is.na(res$events)) parts <- c(parts, sprintf("%d events", res$events))

  if (!is.na(res$n_total)) {
    is_pairs <- identical(res$design, "mean_paired") || identical(res$design, "prop_paired_mcnemar")
    unit <- if (is_pairs) "pairs" else "participants"

    detail <- switch(res$design,
      anova = sprintf("%d per group", res$n1),
      diagnostic_sens = sprintf("%d diseased", res$n1),
      diagnostic_spec = sprintf("%d without disease", res$n1),
      diagnostic_auc = sprintf("%d with disease, %d without disease", res$n1, res$n2),
      NULL)
    if (is.null(detail) && !is_pairs && !is.na(res$n1) && !is.na(res$n2)) {
      group1 <- .reader_label(labels, "group1", "group 1")
      group2 <- .reader_label(labels, "group2", "group 2")
      detail <- if (res$n1 != res$n2) sprintf("%d in %s, %d in %s", res$n1, group1, res$n2, group2) else sprintf("%d per group", res$n1)
    }

    # "The required sample size was a total sample size of N" stacked the
    # word "sample size" twice in one sentence; and the old dropout
    # parenthetical ("(416 per group; analysable; recruit 925 after ...)")
    # buried a dangling "analysable" fragment inside parentheses meant for
    # the per-arm detail. Always naming the base number "analysable" (rather
    # than only when --dropout is given) matches what SS-01 already tells
    # the reader is true of n_total in every run, dropout or not; the
    # recruitment target -- when present -- is its own clause after a
    # semicolon, not squeezed into the same parenthetical as the arm split.
    base_phrase <- sprintf("%d analysable %s", res$n_total, unit)
    if (!is.null(detail)) base_phrase <- sprintf("%s (%s)", base_phrase, detail)
    core <- if (has_dropout) {
      sprintf("%s; allowing for %s anticipated dropout/non-response, %d will be enrolled",
              base_phrase, .pct(dropout), n_totr)
    } else base_phrase
    parts <- c(parts, core)
  } else if (is.na(res$n_total) && !is.na(res$events)) {
    parts <- c(parts, "the total sample size was not computed (see the SS-04 guardrail note)")
  }

  if (length(parts) == 0) {
    parts <- "the required sample size could not be computed for the given inputs (see the QC guardrail report)"
  }
  paste(parts, collapse = "; ")
}

.decap <- function(s) paste0(tolower(substr(s, 1, 1)), substr(s, 2, nchar(s)))  # lowercase only the FIRST letter, so proper nouns elsewhere in the string (e.g. "Riley criteria") are untouched -- family strings that themselves START with a proper noun (e.g. an eponym) are worded lower-case-first at the source instead (see ss_correlation()'s "correlation (Pearson's r)") rather than special-cased here

publication_sample_size_table <- function(res, dropout = NULL, labels = list()) {
  if (res$design %in% SS_NEW_DESIGNS) return(publication_table_new(res, dropout, labels))
  outcome <- .reader_label(labels, "outcome", "the outcome")
  group1 <- .reader_label(labels, "group1", "group 1")
  group2 <- .reader_label(labels, "group2", "group 2")
  source <- .reader_label(labels, "assumption_source", "")
  rationale <- .reader_label(labels, "target_difference_rationale", "")
  rows <- data.frame(Item = c("Primary outcome", "Calculation design"),
                     Value = c(outcome, res$family), stringsAsFactors = FALSE)
  if (.is_two_arm_design(res$design)) {
    rows <- rbind(rows, data.frame(Item = "Comparison", Value = sprintf("%s vs %s", group1, group2), stringsAsFactors = FALSE))
  }
  a <- res$assumptions
  if (identical(res$design, "mean_2sample")) {
    rows <- rbind(rows,
                  data.frame(Item = "Target difference", Value = sprintf("%s mean minus %s mean = %s", group2, group1, .fmt_num(a$mean2 - a$mean1)), stringsAsFactors = FALSE),
                  data.frame(Item = "Assumed standard deviation", Value = .fmt_num(a$sd_pooled), stringsAsFactors = FALSE))
  } else if (identical(res$design, "prop_2sample")) {
    rows <- rbind(rows, data.frame(Item = "Target difference", Value = sprintf("%s proportion minus %s proportion = %s", group2, group1, .fmt_num(a$p2 - a$p1)), stringsAsFactors = FALSE))
  } else {
    rows <- rbind(rows, data.frame(Item = "Design assumptions", Value = sub("^for [^,]+, ", "", .assumption_phrase(res, labels)), stringsAsFactors = FALSE))
  }
  if (!is.na(res$alpha)) rows <- rbind(rows, data.frame(Item = "Significance level", Value = .fmt_num(res$alpha), stringsAsFactors = FALSE))
  if (!is.na(res$power)) rows <- rbind(rows, data.frame(Item = "Target power", Value = .pct(res$power), stringsAsFactors = FALSE))
  if (.is_two_arm_design(res$design) && !is.na(res$ratio)) {
    rows <- rbind(rows, data.frame(Item = "Allocation", Value = sprintf("%s:%s = 1:%s", group1, group2, .fmt_num(res$ratio)), stringsAsFactors = FALSE))
  }
  rows <- rbind(rows, data.frame(Item = "Analyzable sample size", Value = .n_phrase(res, dropout = NULL, labels = labels), stringsAsFactors = FALSE))
  if (!is.null(dropout) && !is.na(dropout) && dropout > 0) {
    rows <- rbind(rows,
                  data.frame(Item = "Anticipated attrition", Value = .pct(dropout), stringsAsFactors = FALSE),
                  data.frame(Item = "Planned enrollment", Value = .n_phrase(res, dropout = dropout, labels = labels), stringsAsFactors = FALSE))
  }
  if (nzchar(rationale)) rows <- rbind(rows, data.frame(Item = "Target-difference rationale", Value = rationale, stringsAsFactors = FALSE))
  if (nzchar(source)) rows <- rbind(rows, data.frame(Item = "Assumption source", Value = source, stringsAsFactors = FALSE))
  rows
}

draft_methods_en <- function(res, dropout = NULL, labels = list()) {
  if (res$design %in% SS_NEW_DESIGNS) return(draft_methods_new(res, dropout, labels))
  # anova (F test), chisq_gof/chisq_assoc (chi-square test) are omnibus
  # tests with no "direction" -- pwr.anova.test()/pwr.chisq.test() do not
  # even take an alternative= argument -- so "two-sided"/"one-sided" is not
  # a meaningful qualifier for their significance level and should not be
  # printed as if --sided had been honoured.
  no_sidedness <- res$design %in% c("anova", "chisq_gof", "chisq_assoc")
  sided_txt <- if (!is.null(res$sided) && identical(res$sided, "one")) "one-sided" else "two-sided"
  is_diagnostic <- res$design %in% c("diagnostic_sens", "diagnostic_spec", "diagnostic_auc")
  ab_txt <- if (!is.na(res$alpha) && !is.na(res$power)) {
    if (no_sidedness) {
      sprintf(" A significance level of %.3g and %s%% power were specified%s.",
              res$alpha, .fmt_num(100 * res$power, 4), .ratio_phrase(res$n1, res$n2, res$ratio, labels))
    } else {
      sprintf(" A %s significance level of %.3g and %s%% power were specified%s.",
              sided_txt, res$alpha, .fmt_num(100 * res$power, 4), .ratio_phrase(res$n1, res$n2, res$ratio, labels))
    }
  } else if (!is.na(res$alpha) && !is_diagnostic) {
    sprintf(" A %s%% confidence interval was targeted.", .fmt_num(100 * (1 - res$alpha), 4))
  } else ""
  source <- .reader_label(labels, "assumption_source", "")
  rationale <- .reader_label(labels, "target_difference_rationale", "")
  context_txt <- character(0)
  if (!identical(.reader_label(labels, "outcome", "the outcome"), "the outcome")) {
    context_txt <- c(context_txt, sprintf("The primary outcome was %s.", .reader_label(labels, "outcome", "the outcome")))
  }
  if (nzchar(rationale)) context_txt <- c(context_txt, sprintf("The target difference was selected because %s.", rationale))
  if (nzchar(source)) context_txt <- c(context_txt, sprintf("The key clinical assumption was informed by %s.", source))
  sprintf("%s Sample size for %s was calculated %s, using %s.%s The required sample size was %s. Reference: %s",
          paste(context_txt, collapse = " "), .decap(res$family), .assumption_phrase(res, labels), res$engine, ab_txt,
          .n_phrase(res, dropout, labels), res$citation)
}

# ---------------------------------------------------------------------------
# WP-N4 designs: mean/prop equivalence (TOST), cluster-randomised, repeated
# measures, survival non-inferiority. Kept in separate functions so the wording
# of the original 18 designs cannot change. "+/-" is ASCII on purpose.
# ---------------------------------------------------------------------------
.margin_clause <- function(res) {
  r <- res$margin_rationale
  if (is.null(r) || !nzchar(r)) return("")
  r <- sub("[.]$", "", r)
  mg <- switch(res$design,
    mean_2sample_equiv = , prop_2sample_equiv = sprintf("equivalence margin of +/-%s", .fmt_num(res$assumptions$delta)),
    survival_ni = sprintf("non-inferiority margin of a hazard ratio of %s", .fmt_num(res$assumptions$margin)),
    "margin")
  sprintf(" The %s was justified as follows: %s.", mg, r)
}

.cluster_split <- function(k1, k2, g1, g2) {
  if (k1 == k2) sprintf("%d per group", k1) else sprintf("%d in %s, %d in %s", k1, g1, k2, g2)
}

.n_phrase_new <- function(res, dropout = NULL, labels = list()) {
  g1 <- .reader_label(labels, "group1", "group 1"); g2 <- .reader_label(labels, "group2", "group 2")
  has_dropout <- !is.null(dropout) && !is.na(dropout) && dropout > 0
  parts <- character(0)
  if (!is.na(res$events)) parts <- c(parts, sprintf("%d events", res$events))
  if (!is.na(res$n_total)) {
    base <- sprintf("%d analysable participants (%s)", res$n_total, .cluster_split(res$n1, res$n2, g1, g2))
    ex <- res$extra
    if (res$design %in% c("cluster_mean", "cluster_prop")) {
      base <- sprintf("%s in %d clusters (%s, %s participants per cluster)", base, ex$n_clusters_total,
                      .cluster_split(ex$n_clusters_arm1, ex$n_clusters_arm2, g1, g2), .fmt_num(ex$cluster_size))
    }
    if (has_dropout) {
      n_enr <- ceiling(res$n1 / (1 - dropout)) + ceiling(res$n2 / (1 - dropout))
      base <- sprintf("%s; allowing for %s anticipated dropout/non-response of individual participants, %d will be enrolled",
                      base, .pct(dropout), n_enr)
    }
    parts <- c(parts, base)
  } else if (!is.na(res$events)) {
    parts <- c(parts, "the total sample size was not computed (see the SS-04 guardrail note)")
  }
  if (length(parts) == 0) parts <- "the required sample size could not be computed for the given inputs (see the QC guardrail report)"
  paste(parts, collapse = "; ")
}

.assumption_phrase_new <- function(res, labels = list()) {
  outcome <- .reader_label(labels, "outcome", "the outcome")
  g1 <- .reader_label(labels, "group1", "group 1"); g2 <- .reader_label(labels, "group2", "group 2")
  a <- res$assumptions; ex <- res$extra
  cluster_tail <- function() {
    de_txt <- if (a$cv_cluster == 0) sprintf("the design effect 1 + (m - 1) x ICC = %s", .fmt_num(a$design_effect, 4)) else
      sprintf("the design effect 1 + ((cv^2 + 1) x m - 1) x ICC = %s with a coefficient of variation of cluster size of %s", .fmt_num(a$design_effect, 4), .fmt_num(a$cv_cluster))
    if (identical(a$solved_for, "n_clusters")) {
      sprintf(", an intracluster correlation coefficient of %s and a mean cluster size of %s; the individually randomised sample size (%s) was multiplied by %s and the number of clusters per group obtained by dividing by the cluster size and rounding up",
              .fmt_num(a$icc), .fmt_num(a$cluster_size), .cluster_split(ex$n_individual_arm1, ex$n_individual_arm2, g1, g2), de_txt)
    } else {
      sprintf(", an intracluster correlation coefficient of %s and %d clusters available per group; the cluster size was the smallest whole number for which the participants per group meet the individually randomised requirement (%d per group) multiplied by %s (mean cluster size %s)",
              .fmt_num(a$icc), ex$n_clusters_arm1, ex$n_individual_arm1, de_txt, .fmt_num(a$cluster_size))
    }
  }
  switch(res$design,
    mean_2sample_equiv = sprintf("for %s, assuming a common SD of %s, a true mean difference (%s minus %s) of %s and an equivalence margin of +/-%s (%s)",
                                 outcome, .fmt_num(a$sd), g1, g2, .fmt_num(a$true_diff), .fmt_num(a$delta), res$hypothesis),
    prop_2sample_equiv = sprintf("for %s, assuming proportions of %s (%s) and %s (%s) (an assumed true difference p1 - p2 of %s) and an equivalence margin of +/-%s (%s)",
                                 outcome, .fmt_num(a$p1), g1, .fmt_num(a$p2), g2, .fmt_num(a$true_diff), .fmt_num(a$delta), res$hypothesis),
    cluster_mean = sprintf("for %s, assuming %s and %s means of %s and %s with a pooled SD of %s%s",
                           outcome, g1, g2, .fmt_num(a$mean1), .fmt_num(a$mean2), .fmt_num(a$sd_pooled), cluster_tail()),
    cluster_prop = sprintf("for %s, assuming %s and %s proportions of %s and %s (Cohen's h = %s)%s",
                           outcome, g1, g2, .fmt_num(a$p1), .fmt_num(a$p2), .fmt_num(res$effect$value), cluster_tail()),
    repeated_measures = sprintf("for %s, assuming a between-group difference of %s in the mean of %d follow-up measurement%s, an SD of %s per measurement and a common correlation of %s between any two measurements, analysed by analysis of covariance %s (variance factor %s relative to comparing single measurements)",
                                outcome, .fmt_num(a$diff), a$n_post, if (a$n_post == 1) "" else "s", .fmt_num(a$sd), .fmt_num(a$rho),
                                if (a$n_baseline == 0) "without baseline adjustment" else if (a$n_baseline == 1) "adjusted for the baseline measurement" else sprintf("adjusted for the mean of %d baseline measurements", a$n_baseline),
                                .fmt_num(a$variance_factor, 4)),
    survival_ni = sprintf("assuming a true hazard ratio of %s (test versus control) and a non-inferiority margin of a hazard ratio of %s (%s)%s",
                          .fmt_num(a$hr), .fmt_num(a$margin), res$hypothesis,
                          if (!is.null(a$event_prob) && !is.na(a$event_prob)) sprintf(" and an anticipated pooled event probability of %s over the planned follow-up", .pct(a$event_prob)) else ""),
    "using the stated design assumptions")
}

publication_table_new <- function(res, dropout = NULL, labels = list()) {
  outcome <- .reader_label(labels, "outcome", "the outcome")
  g1 <- .reader_label(labels, "group1", "group 1"); g2 <- .reader_label(labels, "group2", "group 2")
  source <- .reader_label(labels, "assumption_source", "")
  rationale <- .reader_label(labels, "target_difference_rationale", "")
  add <- function(rows, item, value) rbind(rows, data.frame(Item = item, Value = value, stringsAsFactors = FALSE))
  rows <- data.frame(Item = c("Primary outcome", "Calculation design"), Value = c(outcome, res$family), stringsAsFactors = FALSE)
  rows <- add(rows, "Comparison", sprintf("%s vs %s", g1, g2))
  rows <- add(rows, "Design assumptions", sub("^for [^,]+, ", "", .assumption_phrase_new(res, labels)))
  if (!is.null(res$margin_rationale)) rows <- add(rows, "Margin rationale", res$margin_rationale)
  if (res$design %in% c("mean_2sample_equiv", "prop_2sample_equiv"))
    rows <- add(rows, "Significance level (each one-sided test)", .fmt_num(res$alpha))
  else if (identical(res$design, "survival_ni")) rows <- add(rows, "Significance level (one-sided)", .fmt_num(res$alpha))
  else rows <- add(rows, "Significance level", .fmt_num(res$alpha))
  rows <- add(rows, "Target power", .pct(res$power))
  if (!is.na(res$ratio)) rows <- add(rows, "Allocation", sprintf("%s:%s = 1:%s", g1, g2, .fmt_num(res$ratio)))
  rows <- add(rows, "Analyzable sample size", .n_phrase_new(res, dropout = NULL, labels = labels))
  if (!is.null(dropout) && !is.na(dropout) && dropout > 0) {
    rows <- add(rows, "Anticipated attrition", .pct(dropout))
    rows <- add(rows, "Planned enrollment", .n_phrase_new(res, dropout = dropout, labels = labels))
  }
  if (nzchar(rationale)) rows <- add(rows, "Target-difference rationale", rationale)
  if (nzchar(source)) rows <- add(rows, "Assumption source", source)
  rows
}

draft_methods_new <- function(res, dropout = NULL, labels = list()) {
  g1 <- .reader_label(labels, "group1", "group 1"); g2 <- .reader_label(labels, "group2", "group 2")
  source <- .reader_label(labels, "assumption_source", "")
  rationale <- .reader_label(labels, "target_difference_rationale", "")
  context_txt <- character(0)
  if (!identical(.reader_label(labels, "outcome", "the outcome"), "the outcome"))
    context_txt <- c(context_txt, sprintf("The primary outcome was %s.", .reader_label(labels, "outcome", "the outcome")))
  if (nzchar(rationale)) context_txt <- c(context_txt, sprintf("The target difference was selected because %s.", rationale))
  if (nzchar(source)) context_txt <- c(context_txt, sprintf("The key clinical assumption was informed by %s.", source))
  ratio_txt <- .ratio_phrase(res$n1, res$n2, res$ratio, labels)
  ab_txt <- switch(res$design,
    mean_2sample_equiv = , prop_2sample_equiv = sprintf(
      " Equivalence was assessed with two one-sided tests, each at a one-sided significance level of %.3g (equivalent to requiring the %s%% confidence interval for the difference to lie within the margin), and %s%% power was specified%s.",
      res$alpha, .fmt_num(100 * (1 - 2 * res$alpha), 4), .fmt_num(100 * res$power, 4), ratio_txt),
    survival_ni = sprintf(
      " A one-sided significance level of %.3g and %s%% power were specified for the test of non-inferiority%s.",
      res$alpha, .fmt_num(100 * res$power, 4), ratio_txt),
    sprintf(" A %s significance level of %.3g and %s%% power were specified%s.",
            if (identical(res$sided, "one")) "one-sided" else "two-sided", res$alpha, .fmt_num(100 * res$power, 4), ratio_txt))
  txt <- sprintf("%s Sample size for %s was calculated %s, using %s.%s%s The required sample size was %s. Reference: %s",
                 paste(context_txt, collapse = " "), .decap(res$family), .assumption_phrase_new(res, labels), res$engine,
                 ab_txt, .margin_clause(res), .n_phrase_new(res, dropout, labels), res$citation)
  trimws(txt)
}
