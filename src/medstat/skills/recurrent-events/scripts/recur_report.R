#!/usr/bin/env Rscript
# recur_report.R -- tables (PACK T-1..T-6), figures (PACK F-1..F-8) and drafted
# English text (PACK W-1..W-11) for the recurrent-event family.
#
# Every number on every surface comes from the single results object the engine
# built; nothing here refits a model or recomputes an estimate.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

# ------------------------------------------------------------ markdown IO ----

re_md_table <- function(df, align = NULL, footnotes = character(0), title = NULL) {
  cols <- names(df)
  if (is.null(align)) align <- c("left", rep("right", length(cols) - 1))
  sep <- vapply(align, function(a) switch(a, left = "---", right = "---:", "---"), character(1))
  lines <- character(0)
  if (!is.null(title)) lines <- c(lines, title, "")
  lines <- c(lines,
             paste0("| ", paste(cols, collapse = " | "), " |"),
             paste0("| ", paste(sep, collapse = " | "), " |"))
  # indexed by POSITION, not by name: T-1 legitimately repeats a header (each arm
  # gets its own "Events per 100 py" column) and df[[name]] would print the first
  # of the pair twice
  for (i in seq_len(nrow(df))) {
    cells <- vapply(seq_along(cols), function(j) {
      v <- df[[j]][i]
      if (length(v) != 1 || is.na(v)) "" else gsub("\\|", "/", as.character(v))
    }, character(1))
    lines <- c(lines, paste0("| ", paste(cells, collapse = " | "), " |"))
  }
  if (length(footnotes)) lines <- c(lines, "", footnotes)
  paste(lines, collapse = "\n")
}

# The interval without its own parentheses, for the "(RR, 0.67 [95% CI,
# 0.51-0.89])" form the A-layer prose uses.
.re_ci_bare <- function(lo, hi, sep = "-", digits = 2, thousands = "none", minus = "ascii") {
  sub("^\\(", "", sub("\\)$", "", re_fmt_ci(lo, hi, sep, digits, thousands, minus)))
}

#' Square brackets are the PROSE form ("HR, 0.77 [95% CI, 0.60, 0.98]", W-7
#' verbatim). Every one of the five table skeletons T-1..T-5 uses round
#' parentheses in the table body, and the only square brackets any of them
#' carries are in "1.0 [Reference]". This helper is therefore for drafted text
#' only; a table cell uses re_fmt_est_ci().
.re_est_ci_bracket <- function(est, lo, hi, fmt, digits = 2) {
  sprintf("%s [%s]", re_fmt_num(est, digits, fmt$thousands, fmt$minus),
          .re_ci_bare(lo, hi, fmt$ci_sep, digits, fmt$thousands, fmt$minus))
}

#' The order the arm columns are printed in, across every table in one run.
#'
#' PACK T-1 ({{Arm1}} is empagliflozin), T-3 ({{Exposure}} | {{Comparator}}) and
#' T-5 ({{Drug}} | {{Placebo}}) all put the intervention or exposure first and
#' the reference last, so that is the single order used everywhere. `res$arms`
#' itself stays in model order (reference first), because the figures key their
#' colours off it.
.re_col_order <- function(res) {
  n <- nrow(res$arms)
  if (n < 2) return(seq_len(n))
  c(seq_len(n)[-1], 1L)
}

.re_indent <- function(x) paste0("&nbsp;&nbsp;", x)

#' Turn a model coefficient name back into something a reader can read.
#'
#' A factor contributes coefficients like "chemoTreated" and "dukesD", which are
#' the column name with the level glued on. Printing those is exactly the "no raw
#' column name on a reader-facing surface" failure, so the group's coefficients
#' become the arm label and a covariate's become "Covariate label: level".
.re_term_label <- function(res, term) {
  lv <- res$arms$level
  for (i in seq_along(lv)) {
    if (identical(term, paste0(res$group, lv[i]))) return(res$arms$label[i])
  }
  covs <- res$covariates %||% character(0)
  hit <- covs[vapply(covs, function(k) startsWith(term, k), logical(1))]
  if (length(hit)) {
    k <- hit[which.max(nchar(hit))]
    lvl <- substring(term, nchar(k) + 1)
    base <- re_label(res$labels, k)
    if (!nzchar(lvl)) return(base)
    return(sprintf("%s: %s", base, re_label(res$labels, sprintf("%s:%s", k, lvl), lvl)))
  }
  re_label(res$labels, term)
}

# ================================================================== tables ====

#' T-1 -- the dual-block table: time to first event above, total number of
#' events below, in the SAME columns.
#'
#' PACK T-1 rules, all from PMID 38581389 Figure 2 read verbatim:
#'   1. the effect column header names both measures when the two blocks use
#'      different ones, because the column really does carry both;
#'   2. `N events` means two different things in the two blocks and footnote *
#'      is what disambiguates it;
#'   3. the two blocks keep the same row order so they can be read across;
#'   4. rates to 1 decimal, ratios to 2, P to 3.
#' Footnotes * and dagger are reproduced word for word; the third is generated
#' from the models that were actually fitted, because naming a negative binomial
#' model in a run that fitted an Andersen-Gill model would be a fabrication.
re_table_dual <- function(res, fmt) {
  arms <- res$arms
  ord <- .re_col_order(res)
  ci_lab <- re_ci_label(res$alpha)
  hdr <- c("Variable")
  for (i in ord) {
    hdr <- c(hdr, sprintf("%s (n=%s)<br>N events*", arms$label[i],
                          re_fmt_count(arms$n[i], fmt$thousands)),
             sprintf("Events/<br>%s py%s", re_fmt_count(res$per, "none"), .RE_DAGGER))
  }
  measures <- unique(c(if (!is.null(res$first)) "hazard ratio",
                       if (!is.null(res$total_row)) res$effect_name))
  eff_hdr <- if (length(measures) > 1) paste0("Hazard ratio or rate ratio", .RE_DDAGGER) else
    paste0(.re_ucfirst(measures[1] %||% "Effect estimate"), .RE_DDAGGER)
  hdr <- c(hdr, eff_hdr, "p-value")

  mk <- function(label, cells, eff, p) c(label, cells, eff, p)
  rows <- list()
  rows[[length(rows) + 1]] <- mk(sprintf("**%s**", .re_ucfirst(res$outcome_family)),
                                 rep("", 2 * nrow(arms)), "", "")

  if (!is.null(res$first)) {
    cells <- character(0)
    for (i in ord) {
      cells <- c(cells, re_fmt_count(res$first_counts$n_with_event[i], fmt$thousands),
                 re_fmt_num(res$first_counts$rate[i], 1, fmt$thousands, fmt$minus))
    }
    fr <- res$first_row
    rows[[length(rows) + 1]] <- mk(
      sprintf("Time to first %s", res$event_noun), cells,
      if (is.null(fr)) "" else re_fmt_est_ci(fr$estimate, fr$ci_low, fr$ci_high,
                                             fmt$ci_sep, 2, fmt$thousands, fmt$minus),
      if (is.null(fr)) "" else re_fmt_p(fr$p_value, fmt$p_style))
  }
  if (!is.null(res$total_row)) {
    cells <- character(0)
    for (i in ord) {
      cells <- c(cells, re_fmt_count(res$total_counts$n_events[i], fmt$thousands),
                 re_fmt_num(res$total_counts$rate[i], 1, fmt$thousands, fmt$minus))
    }
    tr <- res$total_row
    rows[[length(rows) + 1]] <- mk(
      sprintf("Total number of %s", res$event_noun_plural), cells,
      re_fmt_est_ci(tr$estimate, tr$ci_low, tr$ci_high, fmt$ci_sep, 2,
                    fmt$thousands, fmt$minus),
      re_fmt_p(tr$p_value, fmt$p_style))
  }
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  attr(df, "footnotes") <- re_dual_footnotes(res)
  df
}

#' The three T-1 footnotes. The first two are the PACK's verbatim text with the
#' rate denominator and the total-event model substituted; the third states
#' which model produced which half of the effect column.
re_dual_footnotes <- function(res) {
  per <- re_fmt_count(res$per, "none")
  total_model <- re_model_name(res$estimator)
  first_model <- "Cox proportional hazards model"
  adj <- if (isTRUE(res$total_rate_adjusted))
    sprintf("adjusted number of events per %s patient-years (on the basis of %s)", per, total_model)
  else sprintf("observed number of events per %s patient-years", per)
  c(sprintf(paste0("\\* Number of patients with events for time to first event end points and number of ",
                   "events for total number of events end points.")),
    sprintf(paste0(.RE_DAGGER, " Number of patients with events per %s patient-years for time to first event ",
                   "end points and %s for total number of events end points."), per, adj),
    sprintf(paste0(.RE_DDAGGER, " Hazard ratio (%s), P value on the basis of %s for time to first event end ",
                   "points, %s (%s) on the basis of %s for total number of events end points."),
            re_ci_label(res$alpha), first_model,
            if (identical(res$effect_name, "rate ratio")) "event rate ratio" else res$effect_name,
            re_ci_label(res$alpha), total_model))
}

#' T-2 -- the BMJ shape: one block of first events, one block of recurrent
#' events, SAME effect measure in both, so no two-meanings footnote is needed.
#' This is the table the F-5 forest plot is drawn from.
re_table_first_vs_recurrent <- function(res, fmt) {
  ci_lab <- re_ci_label(res$alpha)
  arms <- res$arms
  # V-3: T-2's source (PMID 40803836) can head the effect column with a single
  # measure because BOTH of its blocks are incidence rate ratios. Here the first
  # block is a Cox hazard ratio and the second is whatever the total-event
  # estimator reports, so when those differ the header names both, exactly as
  # T-1 rule 1 does -- putting a Cox hazard ratio under a header that says "Rate
  # ratio" mislabels the estimate.
  measures <- unique(c(if (!is.null(res$first_row)) "hazard ratio",
                       if (!is.null(res$total_row)) res$effect_name))
  eff_hdr <- if (length(measures) > 1)
    sprintf("Hazard ratio or rate ratio (%s)", ci_lab)
  else sprintf("%s (%s)", .re_ucfirst(measures[1] %||% res$effect_name), ci_lab)
  hdr <- c(sprintf("%s *v* %s", arms$label[2], arms$label[1]),
           sprintf("%s<br>incidence rate", arms$label[2]),
           sprintf("%s<br>incidence rate", arms$label[1]),
           eff_hdr)
  rows <- list()
  push <- function(a, b, c_, d) rows[[length(rows) + 1]] <<- c(a, b, c_, d)
  push("**First events**", "", "", "")
  fr <- res$first_row
  push(.re_indent(.re_ucfirst(res$outcome_label)),
       re_fmt_num(res$first_counts$rate[2], 1, fmt$thousands, fmt$minus),
       re_fmt_num(res$first_counts$rate[1], 1, fmt$thousands, fmt$minus),
       if (is.null(fr)) "" else re_fmt_est_ci(fr$estimate, fr$ci_low, fr$ci_high,
                                              fmt$ci_sep, 2, fmt$thousands, fmt$minus))
  push("**Recurrent events**", "", "", "")
  tr <- res$total_row
  push(.re_indent(.re_ucfirst(res$outcome_label)),
       re_fmt_num(res$total_counts$rate[2], 1, fmt$thousands, fmt$minus),
       re_fmt_num(res$total_counts$rate[1], 1, fmt$thousands, fmt$minus),
       if (is.null(tr)) "" else re_fmt_est_ci(tr$estimate, tr$ci_low, tr$ci_high,
                                              fmt$ci_sep, 2, fmt$thousands, fmt$minus))
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  attr(df, "footnotes") <- c(
    sprintf("Incidence rates were calculated per %s person years.", re_fmt_count(res$per, "none")),
    sprintf("First events: %s. Recurrent events: %s.",
            "Cox proportional hazards model", re_model_name(res$estimator)))
  df
}

#' C3: one NNT cell. A finite pair when the rate-difference interval excludes the
#' null; "NNTB x (NNTB lo to infinity to NNTH hi)" when it spans the null
#' (Altman, BMJ 1998). B = benefit = fewer events in the exposed arm.
.re_nnt_text <- function(ct, i, fmt) {
  if (!is.finite(ct$nnt[i])) return("NA")
  dg <- re_nnt_digits(ct$nnt)
  f1 <- function(x) re_fmt_num(x, dg, fmt$thousands, fmt$minus)
  if (isTRUE(ct$nnt_spans[i])) {
    dirn <- if (ct$rate_difference[i] < 0) "NNTB" else "NNTH"
    lo <- if (is.finite(ct$nnt_low[i])) f1(ct$nnt_low[i]) else NULL
    hi <- if (is.finite(ct$nnt_high[i])) f1(ct$nnt_high[i]) else NULL
    ci <- paste0(if (!is.null(lo)) paste0("NNTB ", lo, " to ") else "",
                 "infinity",
                 if (!is.null(hi)) paste0(" to NNTH ", hi) else "")
    return(sprintf("%s %s (%s)", dirn, f1(ct$nnt[i]), ci))
  }
  re_fmt_est_ci(ct$nnt[i], ct$nnt_low[i], ct$nnt_high[i], fmt$ci_sep, dg,
                fmt$thousands, fmt$minus)
}

#' T-3 -- the seven-row recurrent-event count table, one column per level of the
#' exposure. The order of the seven rows is fixed by the PACK: patients, events,
#' mean follow-up, rate, rate ratio, rate difference, NNT.
re_table_counts <- function(res, fmt) {
  ct <- res$count_table
  ref <- attr(ct, "reference")
  ci_lab <- re_ci_label(res$alpha)
  arms <- res$arms
  lab_of <- function(l) arms$label[match(l, arms$level)]
  # T-3's skeleton is "| {{Exposure}} | {{Comparator}} |": the exposure column
  # comes first and the reference last, which is also the order T-1 and T-5 use.
  # re_count_table() returns its rows reference-first, so they are re-indexed
  # here rather than being printed in whichever order the model happened to use.
  oi <- c(which(ct$level != ref), which(ct$level == ref))
  ct <- ct[oi, , drop = FALSE]
  lv <- ct$level
  hdr <- c("", vapply(lv, lab_of, character(1)))
  rows <- list()
  push <- function(...) rows[[length(rows) + 1]] <<- c(...)
  push(sprintf("**%s (primary outcome)**", .re_ucfirst(res$outcome_label)), rep("", length(lv)))
  push("No of patients", re_fmt_count(ct$n_patients, fmt$thousands))
  push("No of events", re_fmt_count(ct$n_events, fmt$thousands))
  push(sprintf("Mean follow-up (%s)", res$rate_time_label),
       re_fmt_num(ct$mean_followup, 2, fmt$thousands, fmt$minus))
  push(sprintf("Incidence rate per %s person %s", re_fmt_count(res$per, "none"),
               res$rate_time_label),
       re_fmt_num(ct$rate, 1, fmt$thousands, fmt$minus))
  eff <- vapply(lv, function(l) {
    if (identical(l, ref)) return("1.0 (reference)")
    r <- res$effect_by_level[[l]]
    if (is.null(r)) return("NA")
    re_fmt_est_ci(r$estimate, r$ci_low, r$ci_high, fmt$ci_sep, 2, fmt$thousands, fmt$minus)
  }, character(1))
  push(sprintf("%s (%s)", .re_ucfirst(res$effect_name), ci_lab), eff)
  rd <- vapply(seq_along(lv), function(i) {
    if (identical(lv[i], ref)) return("Reference")
    re_fmt_est_ci(ct$rate_difference[i], ct$rd_low[i], ct$rd_high[i],
                  fmt$ci_sep, 0, fmt$thousands, fmt$minus)
  }, character(1))
  push(sprintf("Rate difference (%s)", ci_lab), rd)
  nnt <- vapply(seq_along(lv), function(i) {
    if (identical(lv[i], ref)) return("Reference")
    .re_nnt_text(ct, i, fmt)
  }, character(1))
  push(sprintf("NNT (%s)", ci_lab), nnt)
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  foot <- c(paste0("Incidence rates in this table are observed: events divided by person-time. The ",
                   "adjusted (model-based) rates are in the first-and-total table, where the footnote ",
                   "names the model they come from."),
            sprintf("Rate difference and NNT are per %s person %s.",
                    re_fmt_count(res$per, "none"), res$rate_time_label),
            sprintf("The %s comes from the %s; it is not the quotient of the two printed rates.",
                    res$effect_name, re_model_name(res$estimator)),
            # C3: say which variance the interval carries
            paste0("The rate-difference interval uses a robust (subject-level) variance, which allows for ",
                   "correlation between a participant's events; it is not a Poisson interval. The NNT ",
                   "interval is the reciprocal of the rate-difference interval."))
  if (any(ct$nnt_spans %in% TRUE)) {
    foot <- c(foot, paste0("The rate-difference interval spans the null, so the NNT interval is given as ",
                           "NNTB (number needed to treat to benefit) to infinity to NNTH (number needed to ",
                           "treat to harm), after Altman (BMJ 1998); it is not a finite range. This is not a ",
                           "null result."))
  }
  if (re_ci_sep_fell_back(ct$rd_low, ct$rd_high, fmt$ci_sep)) {
    foot <- c(foot, paste0("Intervals containing a negative bound are separated by 'to' rather than by a ",
                           "hyphen, which would be unreadable between two negative numbers."))
  }
  attr(df, "footnotes") <- foot
  df
}

#' T-4 -- the joint frailty table: a recurrent-event block, then the two
#' parameter rows that are the model's entire information gain, then a terminal
#' event block.
re_table_joint <- function(res, fmt) {
  j <- res$joint
  ci_lab <- re_ci_label(res$alpha)
  hdr <- c("Joint frailty model risk factor", sprintf("HR (%s)", ci_lab), "P value")
  rows <- list()
  push <- function(...) rows[[length(rows) + 1]] <<- c(...)
  lab <- function(term) .re_term_label(res, term)
  # audit-0902 F-1. A model that stopped rather than converged has no estimates,
  # so this table keeps its SHAPE -- the reader still sees which terms were in
  # the model, and T-4's two parameter rows are still named -- and prints "--"
  # in every cell that would otherwise carry a number. Printing the optimiser's
  # stopping point formatted as an estimate is what put HR 1.65 (1.65-1.65),
  # P<0.001 into a finished table six times over.
  ok <- re_model_converged(res, "joint-frailty")
  DASH <- "--"
  est_cell <- function(e, lo, hi) if (!ok) DASH else
    re_fmt_est_ci(e, lo, hi, fmt$ci_sep, 2, fmt$thousands, fmt$minus)
  p_cell <- function(p) if (!ok) DASH else re_fmt_p(p, fmt$p_style)
  push(sprintf("**Recurrent %s**", res$event_noun_plural), "", "")
  rec <- j$rows[j$rows$block == "recurrent", , drop = FALSE]
  push(.re_indent(sprintf("%s (reference)", res$arms$label[1])), "1.0 [Reference]", "NA")
  for (i in seq_len(nrow(rec))) {
    push(.re_indent(lab(rec$term[i])),
         est_cell(rec$estimate[i], rec$ci_low[i], rec$ci_high[i]),
         p_cell(rec$p_value[i]))
  }
  p <- j$parameters
  push(sprintf("Patient-to-patient heterogeneity, estimate (%s)", ci_lab),
       est_cell(p$estimate[1], p$ci_low[1], p$ci_high[1]),
       p_cell(p$p_value[1]))
  push(sprintf("Parameter indicating association between recurrent %s and %s, estimate (%s)",
               res$event_noun_plural, res$terminal_label, ci_lab),
       est_cell(p$estimate[2], p$ci_low[2], p$ci_high[2]),
       p_cell(p$p_value[2]))
  push(sprintf("**%s**", .re_ucfirst(res$terminal_label)), "", "")
  ter <- j$rows[j$rows$block == "terminal", , drop = FALSE]
  push(.re_indent(sprintf("%s (reference)", res$arms$label[1])), "1.0 [Reference]", "NA")
  for (i in seq_len(nrow(ter))) {
    push(.re_indent(lab(ter$term[i])),
         est_cell(ter$estimate[i], ter$ci_low[i], ter$ci_high[i]),
         p_cell(ter$p_value[i]))
  }
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  # PACK T-4's footnote is reproduced word for word except for the threshold in
  # its third sentence. Its source reads "Parameters greater than 1 reflect the
  # association"; frailtypack writes the terminal hazard as u^alpha * lambda_0 *
  # exp(X gamma), so in the model this table actually reports, the value at
  # which the two processes are unrelated is 0, not 1. Printing the source's
  # threshold against our own estimate would state something untrue of the
  # fitted model, so the threshold is the fitted model's own, stated explicitly
  # -- and the P column, this footnote and the sentence in the Results all read
  # it from the same field (parameters$null_value).
  nullv <- re_fmt_num(p$null_value[2] %||% 0, 0)
  attr(df, "footnotes") <- c(sprintf(paste0(
    "A joint frailty model was constructed to allow inference on whether patients who are frailer tend to ",
    "experience more %s, which in turn are positively (or negatively) associated with faster %s times. ",
    "Parameters greater than %s reflect the association between recurrent %s and %s. After accounting for ",
    "patient-to-patient heterogeneity (frailty >0) and the parameter in this model, inference on all other ",
    "risk factors (time-fixed or time-dependent covariates) is by means of a Cox proportional hazards ",
    "regression model."),
    res$event_noun_plural, res$terminal_label, nullv, res$event_noun_plural, res$terminal_label),
    sprintf(paste0(
      "In this parameterisation the hazard of %s is multiplied by the frailty raised to the power of the ",
      "association parameter, so %s is the value at which the recurrent and terminal processes are ",
      "unrelated. The P values and the confidence intervals in the two parameter rows are both stated ",
      "against a null of %s; the P values in the covariate rows test a hazard ratio of 1."),
      res$terminal_label, nullv, nullv),
    sprintf("Baseline hazard: %s. Fitted with the frailtypack package.", j$hazard))
  if (!ok) {
    attr(df, "footnotes") <- c(
      sprintf(paste0(
        "Model did not converge: frailtypack returned istop = %s. Every estimate cell reads %s because the ",
        "values the optimiser stopped on are not estimates of anything; they are not reported here and they ",
        "are not interpreted in the Results. See the QC report, rule RE-21."),
        if (is.null(j$istop) || is.na(j$istop)) "an unknown code" else as.character(j$istop), DASH),
      attr(df, "footnotes"))
  }
  df
}

#' T-5 -- the respiratory shape: an annualised-rate block and a time-to-first
#' block in one table, with the comparator's effect cell written as an ellipsis
#' rather than left blank.
re_table_annualised <- function(res, fmt) {
  arms <- res$arms
  hdr <- c("Endpoint",
           sprintf("%s (n=%s)", arms$label[2], re_fmt_count(arms$n[2], fmt$thousands)),
           sprintf("%s (n=%s)", arms$label[1], re_fmt_count(arms$n[1], fmt$thousands)))
  rows <- list()
  push <- function(...) rows[[length(rows) + 1]] <<- c(...)
  # T-5's source reads "Annualized rate of severe COPD exacerbations over the
  # 52-week treatment period": the block header is PLURAL, and it matches the
  # "Total number of ..." row directly beneath it.
  push(sprintf("**Annualized rate of %s over the %s**", res$event_noun_plural, res$period_label),
       "", "")
  push(.re_indent(sprintf("Total number of %s", res$event_noun_plural)),
       re_fmt_count(res$total_counts$n_events[2], fmt$thousands),
       re_fmt_count(res$total_counts$n_events[1], fmt$thousands))
  push(.re_indent(if (isTRUE(res$total_rate_adjusted)) "Adjusted rate" else "Observed rate"),
       re_fmt_num(res$annual_rate[2], 2, fmt$thousands, fmt$minus),
       re_fmt_num(res$annual_rate[1], 2, fmt$thousands, fmt$minus))
  tr <- res$total_row
  push(.re_indent(sprintf("%s %s vs %s (%s)",
                          if (isTRUE(res$total_rate_adjusted)) "Adjusted" else "Observed",
                          res$effect_name, arms$label[1], re_ci_label(res$alpha))),
       sprintf("%s %s",
               re_fmt_est_ci(tr$estimate, tr$ci_low, tr$ci_high, fmt$ci_sep, 2,
                             fmt$thousands, fmt$minus),
               re_p_label(tr$p_value, fmt$p_style)),
       .RE_ELLIPSIS)
  if (!is.null(res$first_row)) {
    push(sprintf("**Time to first %s during the %s**", res$event_noun, res$period_label), "", "")
    push(.re_indent(sprintf("Median (%s), %s", re_ci_label(res$alpha), res$rate_time_label)),
         res$median_first[2], res$median_first[1])
    fr <- res$first_row
    push(.re_indent(sprintf("Hazard ratio vs %s (%s)", arms$label[1], re_ci_label(res$alpha))),
         sprintf("%s %s",
                 re_fmt_est_ci(fr$estimate, fr$ci_low, fr$ci_high, fmt$ci_sep, 2,
                               fmt$thousands, fmt$minus),
                 re_p_label(fr$p_value, fmt$p_style)),
         .RE_ELLIPSIS)
  }
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  attr(df, "footnotes") <- c(
    "NE indicates not estimable.",
    sprintf("Rates are events per person-year. %s",
            if (isTRUE(res$total_rate_adjusted))
              sprintf("Adjusted rates are marginal predictions from the %s.",
                      re_model_name(res$estimator))
            else "Rates are observed."))
  df
}

#' T-6 -- Wei-Lin-Weissfeld by event order, with the consistency test as its own
#' closing row. Rows are labelled with the cumulative ">= k events" wording, not
#' with "the k-th event".
re_table_wlw <- function(res, fmt) {
  w <- res$wlw
  arms <- res$arms
  ci_lab <- re_ci_label(res$alpha)
  # Same column order as T-1, T-3 and T-5: intervention first, reference last.
  # The by-order counts carry exactly two columns (the contrast the WLW fit is
  # built on), so this table is two-armed whatever the group has, and the order
  # is fixed to that pair rather than taken from the full column order.
  ord <- if (nrow(arms) >= 2) c(2L, 1L) else c(1L, 1L)
  hdr <- c("Variable",
           sprintf("%s (n=%s)<br>Number of patients (%%)", arms$label[ord[1]],
                   re_fmt_count(arms$n[ord[1]], fmt$thousands)),
           sprintf("%s (n=%s)<br>Number of patients (%%)", arms$label[ord[2]],
                   re_fmt_count(arms$n[ord[2]], fmt$thousands)),
           sprintf("Hazard ratio (%s)", ci_lab), "p-value")
  rows <- list()
  push <- function(...) rows[[length(rows) + 1]] <<- c(...)
  push(sprintf("**Time to %s by number of events (Wei-Lin-Weissfeld model)**",
               res$event_noun), "", "", "", "")
  cnt <- res$wlw_counts
  pct <- function(n, N) {
    p <- 100 * n / N
    if (is.finite(p) && p > 0 && p < 0.1) return(sprintf("%s (<0.1)", re_fmt_count(n, fmt$thousands)))
    sprintf("%s (%s)", re_fmt_count(n, fmt$thousands), re_fmt_num(p, 1, fmt$thousands, fmt$minus))
  }
  n_by_col <- list(cnt$n1, cnt$n2)
  for (i in seq_len(nrow(w$rows))) {
    k <- w$rows$order[i]
    push(sprintf("%s%g event%s", .RE_GE, k, if (k > 1) "s" else ""),
         pct(n_by_col[[ord[1]]][cnt$order == k], arms$n[ord[1]]),
         pct(n_by_col[[ord[2]]][cnt$order == k], arms$n[ord[2]]),
         re_fmt_est_ci(w$rows$estimate[i], w$rows$ci_low[i], w$rows$ci_high[i],
                       fmt$ci_sep, 2, fmt$thousands, fmt$minus),
         re_fmt_p(w$rows$p_value[i], fmt$p_style))
  }
  cs <- w$consistency
  push(sprintf("Test for consistency, %s", re_p_label(cs$p_value, fmt$p_style, "*p*", tight = TRUE)), "", "", "", "")
  df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(df) <- hdr
  foot <- sprintf(paste0(
    "Wei-Lin-Weissfeld marginal models give one hazard ratio per event order. The test for consistency is ",
    "a Wald test of the %d order-specific coefficients being equal (chi-square %s on %d df)."),
    w$k, re_fmt_num(cs$statistic, 2, fmt$thousands, fmt$minus), cs$df)
  empty <- w$orders_empty %||% numeric(0)
  if (length(empty)) {
    foot <- c(foot, sprintf(paste0(
      "NA indicates not estimable: event order(s) %s carried no events, so no marginal model exists for ",
      "them. They are excluded from the fit and from the consistency test; the remaining orders are ",
      "estimated as usual."), paste(sprintf("%g", empty), collapse = ", ")))
  }
  attr(df, "footnotes") <- foot
  df
}

# vectorised on purpose: it is called on whole label columns as well as on
# single strings
.re_ucfirst <- function(s) {
  if (!length(s)) return(s)
  ok <- !is.na(s) & nzchar(s)
  out <- s
  out[ok] <- paste0(toupper(substring(s[ok], 1, 1)), substring(s[ok], 2))
  out
}

# ================================================================= figures ====

.RE_ARM_COL <- c("#C0392B", "#1F5FA9", "#5B8C5A", "#7E6BA8", "#B58900")
.RE_GREY <- "#8C8C8C"

.re_open_null_device <- function() {
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); return(TRUE) }
  FALSE
}

re_save_plot <- function(g, path, width = 9, height = 5.2, dpi = 300) {
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, plot = g, width = width, height = height, dpi = dpi,
                  bg = "white", limitsize = FALSE)
  invisible(path)
}

.re_theme <- function(base = 11) {
  ggplot2::theme_classic(base_size = base) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title = ggplot2::element_text(size = base, face = "bold", hjust = 0,
                                         margin = ggplot2::margin(b = 6)),
      plot.caption = ggplot2::element_text(size = base - 3, hjust = 0, colour = "grey20"),
      legend.position = "none",
      plot.margin = ggplot2::margin(8, 26, 6, 10))
}

#' The numbers-at-risk strip that F-1, F-2 and F-6 all carry along the bottom,
#' in the same colours as the curves above it.
#'
#' Counted here rather than pre-tabulated in the engine, because the x-axis
#' break positions are chosen by the figure and a strip whose columns do not sit
#' under the axis ticks is worse than no strip at all.
.re_risk_strip <- function(fu, arms, xbreaks, xlim, cols, title = "Patients at risk") {
  d <- do.call(rbind, lapply(seq_len(nrow(arms)), function(i) {
    v <- fu$fu[as.character(fu$stratum) == arms$level[i]]
    data.frame(stratum = arms$label[i], time = xbreaks,
               n_risk = vapply(xbreaks, function(t) sum(v >= t), numeric(1)),
               stringsAsFactors = FALSE)
  }))
  d$stratum <- factor(d$stratum, levels = rev(arms$label))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = time, y = stratum, label = n_risk)) +
    ggplot2::geom_text(ggplot2::aes(colour = stratum), size = 2.9) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = xbreaks, expand = c(0.02, 0)) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      axis.text.y = ggplot2::element_text(hjust = 1, size = 8, colour = "grey15",
                                          margin = ggplot2::margin(r = 7)),
      plot.title = ggplot2::element_text(size = 8.5, face = "bold", hjust = 0,
                                         margin = ggplot2::margin(b = 3)),
      legend.position = "none",
      plot.margin = ggplot2::margin(2, 26, 6, 10))
  g
}

#' Stack a curve panel over its numbers-at-risk strip, and optionally place two
#' such stacks side by side. Uses grid directly so the module carries no layout
#' package as a dependency.
.re_grid_png <- function(path, panels, width = 2700, height = 1500, res = 300) {
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
    return(ms_content_save_grid_panels(path,panels,width,height,res))
  grDevices::png(path, width = width, height = height, res = res, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  ncol <- length(panels)
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, ncol)))
  for (j in seq_len(ncol)) {
    vp <- grid::viewport(layout.pos.row = 1, layout.pos.col = j)
    grid::pushViewport(vp)
    p <- panels[[j]]
    if (is.null(p$risk)) {
      # no strip to reserve room for: the curve gets the whole column, instead of
      # the bottom fifth being left blank
      print(p$curve, vp = grid::viewport())
    } else {
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1,
                                                                  heights = grid::unit(c(4, 1), "null"))))
      print(p$curve, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
      print(p$risk, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
      grid::popViewport()
    }
    grid::popViewport()
  }
  grid::popViewport()
  invisible(path)
}

.re_xbreaks <- function(xmax, n = 9) {
  raw <- xmax / n
  mag <- 10^floor(log10(max(raw, 1e-9)))
  step <- c(1, 2, 2.5, 5, 10)[which(c(1, 2, 2.5, 5, 10) * mag >= raw)[1]] * mag
  seq(0, ceiling(xmax / step) * step, by = step)
}

#' F-1 -- the signature figure: left panel the cumulative incidence of the FIRST
#' event, right panel the mean cumulative function of ALL events, on identical
#' geometry. Only the y-axis quantity and the in-plot effect estimate change,
#' which is the whole point: the reader compares the same two arms twice.
re_fig_dual_panel <- function(res, path, fmt) {
  re_require(c("ggplot2", "grid"))
  cur <- res$first_curve$curve
  mcf <- res$mcf_by_arm
  if (is.null(cur) || !nrow(cur) || is.null(mcf) || !nrow(mcf)) return(invisible(FALSE))
  xmax <- max(c(cur$time, mcf$time), na.rm = TRUE)
  br <- .re_xbreaks(xmax)
  # F-1 tags each curve with its group name at the curve's own right-hand end
  # instead of a legend box, so the panel needs room past the last break for the
  # longest of those names; both panels and both risk strips take the SAME
  # padded limits, or the numbers at risk stop sitting under their ticks.
  xlim <- c(0, max(br) * (1 + 0.022 * max(nchar(res$arms$label))))
  arms <- res$arms
  cols <- stats::setNames(.RE_ARM_COL[seq_len(nrow(arms))], arms$label)
  cur$stratum <- arms$label[match(cur$stratum, arms$level)]
  mcf$stratum <- arms$label[match(mcf$stratum, arms$level)]

  ann <- function(txt, xr, yr) {
    ggplot2::annotate("text", x = xr, y = yr, label = txt, hjust = 0, vjust = 1,
                      size = 3.0, colour = "grey10")
  }
  end_labels <- function(d, ycol) {
    e <- do.call(rbind, lapply(split(d, d$stratum), function(s) s[which.max(s$time), ]))
    e
  }

  fr <- res$first_row
  a_txt <- if (is.null(fr)) "" else sprintf("HR: %s (%s: %s)\n%s",
                                            re_fmt_num(fr$estimate, 2, fmt$thousands, fmt$minus),
                                            re_ci_label(res$alpha),
                                            .re_ci_bare(fr$ci_low, fr$ci_high, fmt$ci_sep, 2,
                                                        fmt$thousands, fmt$minus),
                                            re_p_label(fr$p_value, fmt$p_style, "p", tight = TRUE))
  # Panel A is a percentage axis: the 1.25 annotation headroom must never push
  # the axis past 100% (a sparse tail can step the KM curve to 100 exactly).
  ymaxA <- min(max(cur$cuminc, na.rm = TRUE) * 1.25, 100)
  eA <- end_labels(cur, "cuminc")
  gA <- ggplot2::ggplot(cur, ggplot2::aes(x = time, y = cuminc, colour = stratum)) +
    ggplot2::geom_step(linewidth = 0.7) +
    ggplot2::geom_text(data = eA, ggplot2::aes(label = stratum), hjust = 0, nudge_x = xmax * 0.01,
                       size = 3.0, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = br, expand = c(0.02, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, ymaxA)) +
    ann(a_txt, xlim[1] + 0.02 * xmax, ymaxA) +
    ggplot2::labs(x = res$time_axis_label, y = "Probability of event (%)", title = "A") +
    .re_theme()

  tr <- res$total_row
  b_txt <- if (is.null(tr)) "" else sprintf("%s: %s (%s: %s)\n%s",
                                            re_effect_abbrev(res$estimator),
                                            re_fmt_num(tr$estimate, 2, fmt$thousands, fmt$minus),
                                            re_ci_label(res$alpha),
                                            .re_ci_bare(tr$ci_low, tr$ci_high, fmt$ci_sep, 2,
                                                        fmt$thousands, fmt$minus),
                                            re_p_label(tr$p_value, fmt$p_style, "p", tight = TRUE))
  ymaxB <- max(mcf$mcf, na.rm = TRUE) * 1.25
  eB <- end_labels(mcf, "mcf")
  gB <- ggplot2::ggplot(mcf, ggplot2::aes(x = time, y = mcf, colour = stratum)) +
    ggplot2::geom_step(linewidth = 0.7) +
    ggplot2::geom_text(data = eB, ggplot2::aes(label = stratum), hjust = 0, nudge_x = xmax * 0.01,
                       size = 3.0, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = br, expand = c(0.02, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, ymaxB)) +
    ann(b_txt, xlim[1] + 0.02 * xmax, ymaxB) +
    ggplot2::labs(x = res$time_axis_label,
                  y = if (identical(res$mcf_estimator, "Ghosh-Lin")) "Cumulative mean count"
                  else "Mean cumulative function",
                  title = "B") +
    .re_theme()

  rA <- .re_risk_strip(res$fu_by_subject, arms, br, xlim, cols)
  rB <- .re_risk_strip(res$fu_by_subject, arms, br, xlim, cols)
  .re_grid_png(path, list(list(curve = gA, risk = rA), list(curve = gB, risk = rB)),
               width = 3000, height = 1500)
  invisible(TRUE)
}

#' F-2 / F-3 -- the mean cumulative function on its own, with a confidence band
#' per arm. The legend names the estimator, which is the one hard rule V-6
#' attaches to this figure.
re_fig_mcf <- function(res, path, fmt) {
  re_require(c("ggplot2", "grid"))
  d <- res$mcf_by_arm
  if (is.null(d) || !nrow(d)) return(invisible(FALSE))
  arms <- res$arms
  cols <- stats::setNames(.RE_ARM_COL[seq_len(nrow(arms))], arms$label)
  d$stratum <- arms$label[match(d$stratum, arms$level)]
  xmax <- max(d$time, na.rm = TRUE)
  br <- .re_xbreaks(xmax); xlim <- c(0, max(br))
  band <- d[is.finite(d$ci_low) & is.finite(d$ci_high), , drop = FALSE]
  g <- ggplot2::ggplot(d, ggplot2::aes(x = time, y = mcf, colour = stratum, fill = stratum))
  if (nrow(band)) {
    g <- g + ggplot2::geom_ribbon(data = band,
                                  ggplot2::aes(ymin = ci_low, ymax = ci_high),
                                  alpha = 0.16, colour = NA)
  }
  g <- g + ggplot2::geom_step(linewidth = 0.75) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::scale_fill_manual(values = cols) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = br, expand = c(0.02, 0)) +
    ggplot2::labs(x = res$time_axis_label,
                  y = sprintf("Cumulative %s, mean No.", res$event_noun_plural),
                  title = sprintf("Mean cumulative number of %s", res$event_noun_plural),
                  caption = sprintf("%s estimator with %s%s.", res$mcf_estimator,
                                    re_ci_label(res$alpha),
                                    if (identical(res$mcf_estimator, "Ghosh-Lin"))
                                      sprintf(", treating %s as a competing risk", res$terminal_label)
                                    else "")) +
    .re_theme() +
    ggplot2::theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
                   legend.title = ggplot2::element_blank(),
                   legend.background = ggplot2::element_rect(fill = "white", colour = "grey70"),
                   legend.key.size = grid::unit(0.9, "lines"))
  .re_grid_png(path, list(list(curve = g,
                               risk = .re_risk_strip(res$fu_by_subject, arms, br, xlim, cols,
                                                     "No. at risk"))),
               width = 2200, height = 1500)
  invisible(TRUE)
}

#' F-5 -- the dual-block forest: one bold block header per analysis, the same
#' outcomes in the same order inside each, a reference line at 1.
re_fig_dual_forest <- function(res, path, fmt) {
  re_require("ggplot2")
  rows <- res$forest_rows
  if (is.null(rows) || !nrow(rows)) return(invisible(FALSE))
  # F-5's block headers are bold and the outcome rows under them are indented.
  # ggtext renders that directly; without it the bold is dropped and the
  # indentation alone carries the block structure, which is a degradation the
  # legend does not have to apologise for.
  has_md <- requireNamespace("ggtext", quietly = TRUE)
  # leading spaces would be read as a markdown code block, so the indent is an
  # entity in the ggtext branch and real spaces in the plain one
  indent <- if (has_md) "&nbsp;&nbsp;&nbsp;&nbsp;" else "    "
  rows$ylab <- ifelse(rows$is_header,
                      if (has_md) sprintf("**%s**", rows$label) else rows$label,
                      sprintf("%s%s", indent, .re_ucfirst(rows$label)))
  rows$y <- rev(seq_len(nrow(rows)))
  d <- rows[!rows$is_header & is.finite(rows$estimate), , drop = FALSE]
  xmax <- max(c(rows$ci_high, 1), na.rm = TRUE)
  xmin <- min(c(rows$ci_low, 1), na.rm = TRUE)
  rows$txt <- ifelse(rows$is_header, "",
                     re_fmt_est_ci(rows$estimate, rows$ci_low, rows$ci_high, fmt$ci_sep,
                                   2, fmt$thousands, fmt$minus))
  # T-1 rule 1 applied to the figure: the axis names both measures when the two
  # blocks really do carry different ones.
  measures <- unique(c(if (!is.null(res$first_row)) "hazard ratio",
                       if (!is.null(res$total_row)) res$effect_name))
  axis_name <- sprintf("%s (%s), log scale",
                       if (length(measures) > 1) "Hazard ratio or rate ratio"
                       else .re_ucfirst(measures[1]), re_ci_label(res$alpha))
  g <- ggplot2::ggplot(rows, ggplot2::aes(y = y)) +
    ggplot2::geom_vline(xintercept = 1, colour = "#C0392B", linewidth = 0.5) +
    ggplot2::geom_errorbar(data = d, ggplot2::aes(xmin = ci_low, xmax = ci_high, y = y),
                           orientation = "y", width = 0.14, linewidth = 0.55,
                           colour = "#1F5FA9") +
    ggplot2::geom_point(data = d, ggplot2::aes(x = estimate, y = y), size = 2.6,
                        shape = 22, fill = "#1F5FA9", colour = "#123C6B") +
    ggplot2::geom_text(ggplot2::aes(x = xmax * 1.5, label = txt), hjust = 0, size = 3.0) +
    ggplot2::scale_x_continuous(trans = "log", limits = c(xmin * 0.8, xmax * 3.0),
                                breaks = .re_log_breaks(xmin, xmax), name = axis_name) +
    ggplot2::scale_y_continuous(breaks = rows$y, labels = rows$ylab,
                                expand = ggplot2::expansion(add = 0.55)) +
    ggplot2::labs(y = NULL,
                  title = sprintf("First and recurrent %s: %s versus %s",
                                  res$event_noun_plural, res$arms$label[2], res$arms$label[1])) +
    .re_theme() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank())
  g <- g + if (has_md) {
    ggplot2::theme(axis.text.y = ggtext::element_markdown(hjust = 0, size = 9.5))
  } else {
    ggplot2::theme(axis.text.y = ggplot2::element_text(hjust = 0, size = 9.5))
  }
  re_save_plot(g, path, width = 8.6, height = max(2.6, 0.42 * nrow(rows) + 1.5))
  invisible(TRUE)
}

.re_log_breaks <- function(lo, hi) {
  cand <- c(0.1, 0.2, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 8, 16)
  cand[cand >= lo * 0.6 & cand <= hi * 1.6]
}

#' F-6 -- the respiratory pair: a bar chart of the adjusted annualised rate with
#' the relative change written between the bars, and the cumulative NUMBER of
#' events (not the per-patient mean) as a step curve.
re_fig_rate_bar <- function(res, path, fmt) {
  re_require(c("ggplot2", "grid"))
  arms <- res$arms
  ar <- data.frame(label = factor(arms$label, levels = arms$label),
                   rate = res$annual_rate,
                   lo = res$annual_rate_low, hi = res$annual_rate_high,
                   stringsAsFactors = FALSE)
  if (!any(is.finite(ar$rate))) return(invisible(FALSE))
  tr <- res$total_row
  pct <- if (is.null(tr)) "" else sprintf("%s%.0f%%",
                                          if (tr$estimate < 1) .RE_MINUS else "+",
                                          abs(100 * (tr$estimate - 1)))
  cap <- if (is.null(tr)) "" else sprintf("%s   %s", pct, re_p_label(tr$p_value, fmt$p_style))
  ymax <- max(c(ar$hi, ar$rate), na.rm = TRUE) * 1.3
  gA <- ggplot2::ggplot(ar, ggplot2::aes(x = label, y = rate, fill = label)) +
    ggplot2::geom_col(width = 0.55) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.12, linewidth = 0.5,
                           colour = "grey25", na.rm = TRUE) +
    ggplot2::geom_text(ggplot2::aes(y = rate / 2,
                                    label = re_fmt_est_ci(rate, lo, hi, ", ", 2, fmt$thousands,
                                                          fmt$minus)),
                       colour = "white", size = 3.0, fontface = "bold") +
    ggplot2::annotate("text", x = 1.5, y = ymax * 0.95, label = cap, size = 3.2) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(.RE_GREY, .RE_ARM_COL[2]), arms$label)) +
    ggplot2::scale_y_continuous(limits = c(0, ymax)) +
    ggplot2::labs(x = NULL,
                  y = sprintf(if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) "%s annualized rate\nEstimate (%s)" else "%s annualized event rate, estimate (%s)",
                              if (isTRUE(res$total_rate_adjusted)) "Adjusted" else "Observed",
                              re_ci_label(res$alpha)),
                  title = "A") +
    .re_theme()

  cc <- res$cumulative_count
  gB <- NULL
  if (!is.null(cc) && nrow(cc)) {
    cc$stratum <- arms$label[match(cc$stratum, arms$level)]
    br <- .re_xbreaks(max(cc$time)); xlim <- c(0, max(br))
    gB <- ggplot2::ggplot(cc, ggplot2::aes(x = time, y = n_cum, colour = stratum)) +
      ggplot2::geom_step(linewidth = 0.75) +
      ggplot2::scale_colour_manual(values = stats::setNames(c(.RE_GREY, .RE_ARM_COL[2]),
                                                            arms$label)) +
      ggplot2::scale_x_continuous(limits = xlim, breaks = br, expand = c(0.02, 0)) +
      ggplot2::labs(x = res$time_axis_label, y = if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) "Cumulative event count" else "Cumulative number of events", title = "B") +
      .re_theme() +
      ggplot2::theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
                     legend.title = ggplot2::element_blank())
  }
  panels <- list(list(curve = gA, risk = NULL))
  if (!is.null(gB)) panels[[2]] <- list(curve = gB, risk = NULL)
  .re_grid_png(path, panels, width = if (is.null(gB)) 1700 else 3000, height = 1350)
  invisible(TRUE)
}

#' F-8 -- how many events each subject had. The bedrock of the whole module:
#' if this histogram has almost nothing to the right of 1, a recurrent-event
#' analysis is not going to say anything a first-event analysis did not.
re_fig_event_distribution <- function(res, path, fmt) {
  re_require("ggplot2")
  s <- res$subj
  arms <- res$arms
  d <- data.frame(arm = arms$label[match(as.character(s[[res$group]]), arms$level)],
                  k = pmin(s$n_events, 4), stringsAsFactors = FALSE)
  tab <- as.data.frame(table(d$arm, d$k), stringsAsFactors = FALSE)
  names(tab) <- c("arm", "k", "n")
  tab$k <- factor(tab$k, levels = as.character(0:4),
                  labels = c("0", "1", "2", "3", paste0(.RE_GE, "4")))
  tab$arm <- factor(tab$arm, levels = arms$label)
  g <- ggplot2::ggplot(tab, ggplot2::aes(x = k, y = n, fill = arm)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.68) +
    ggplot2::geom_text(ggplot2::aes(label = n),
                       position = ggplot2::position_dodge(width = 0.75),
                       vjust = -0.4, size = 2.9) +
    ggplot2::scale_fill_manual(values = stats::setNames(.RE_ARM_COL[seq_len(nrow(arms))],
                                                        arms$label)) +
    ggplot2::labs(x = sprintf("Number of %s during follow-up", res$event_noun_plural),
                  y = "Number of patients",
                  title = sprintf("Distribution of total %s by number of events during study follow-up",
                                  res$event_noun_plural)) +
    .re_theme() +
    ggplot2::theme(legend.position = "top", legend.title = ggplot2::element_blank())
  re_save_plot(g, path, width = 8.0, height = 4.6)
  invisible(TRUE)
}

# ================================================================== drafts ====

# V-3: "RR" also means relative risk in epidemiology, so a rate ratio is spelled
# out the FIRST time it appears in a draft and abbreviated afterwards. "HR" needs
# no expansion and never gets one -- which is exactly what W-7's verbatim
# sentence does ("HR, 0.77 ... rate ratio [RR], 0.67").
.RE_SEEN <- new.env(parent = emptyenv())
.re_reset_expansion <- function() {
  rm(list = ls(.RE_SEEN), envir = .RE_SEEN)
  invisible(NULL)
}
.re_first_use <- function(abbrev) {
  if (is.null(abbrev) || !nzchar(abbrev)) return(FALSE)
  if (!is.null(.RE_SEEN[[abbrev]])) return(FALSE)
  assign(abbrev, TRUE, envir = .RE_SEEN)
  TRUE
}

#' Does this effect row's interval exclude no difference?
#'
#' The single place the drafts ask that question, so the verb in the Results
#' sentence, the W-9 disagreement sentence and RE-16 cannot disagree with each
#' other. A ratio's null is 1; a missing bound is never treated as significant.
.re_excludes_null <- function(row, null_value = 1) {
  if (is.null(row)) return(FALSE)
  lo <- row$ci_low[1]; hi <- row$ci_high[1]
  is.finite(lo) && is.finite(hi) && (lo > null_value || hi < null_value)
}

.re_eff_sentence <- function(row, name, fmt, alpha, abbrev = NULL, expand = TRUE) {
  lab <- if (is.null(abbrev)) name else
    if (expand && identical(abbrev, "RR") && .re_first_use(abbrev))
      sprintf("%s [%s]", name, abbrev) else abbrev
  sprintf("%s, %s [%s, %s]; P%s%s", lab,
          re_fmt_num(row$estimate, 2, fmt$thousands, fmt$minus),
          re_ci_label(alpha),
          .re_ci_bare(row$ci_low, row$ci_high, fmt$ci_sep, 2, fmt$thousands, fmt$minus),
          if (row$p_value < 0.001) "" else "=", re_fmt_p(row$p_value, fmt$p_style))
}

#' Methods. W-1 is unconditional, W-2 puts the two models side by side, W-4
#' states the terminal-event decision that was actually taken, W-5 says what the
#' chosen estimator estimates, and W-6 appears only when a negative binomial
#' model was fitted.
re_draft_methods <- function(res, fmt) {
  .re_reset_expansion()
  p <- character(0)
  p <- c(p, "## Methods (statistical analysis)", "")

  # W-1: the one sentence that defines the design
  p <- c(p, sprintf(paste0(
    "In these recurrent event analyses, follow-up was not censored at the occurrence of the outcomes, ",
    "allowing us to study the rates of recurrent events over time while otherwise applying the same ",
    "criteria for determining the end of follow-up as in the main analysis. A total of %s %s%s were ",
    "observed among %s participants over %s %s of follow-up."),
    re_fmt_count(res$event_account$n_events, fmt$thousands), res$event_noun_plural,
    "", re_fmt_count(res$event_account$n_subjects, fmt$thousands),
    re_fmt_num(res$total_followup, 1, fmt$thousands, fmt$minus), res$rate_time_label), "")

  # C3: how the observed rate difference and NNT intervals were obtained
  p <- c(p, paste0(
    "Observed incidence rates were events divided by person-time. Confidence intervals for rate ",
    "differences used a robust (subject-level) variance, which allows for correlation between events ",
    "within a participant, and the interval for the number needed to treat was taken as the reciprocal ",
    "of the rate-difference interval."), "")

  # W-2: the two models, one covariate set
  if (identical(res$events_released, "both")) {
    p <- c(p, sprintf(paste0(
      "Comparison between the %s and %s groups for time to first event end points was performed using a Cox ",
      "proportional hazards model%s. Data for patients who did not have an event were censored on the last ",
      "day they were known to be free of the outcome. For comparison of total (first and recurrent) events, ",
      "differences between %s and %s were assessed using %s%s."),
      res$arms$label[2], res$arms$label[1], res$covariate_phrase,
      res$arms$label[2], res$arms$label[1],
      .re_article(re_model_name(res$estimator)),
      if (identical(res$estimator, "negbin"))
        " including the same covariates that were used for the time to first event analyses and including the logarithm of time as an adjustment for observation time"
      else " including the same covariates that were used for the time to first event analyses"), "")
  } else {
    p <- c(p, sprintf(paste0(
      "Total (first and recurrent) %s were compared between %s and %s using %s%s."),
      res$event_noun_plural, res$arms$label[2], res$arms$label[1],
      .re_article(re_model_name(res$estimator)), res$covariate_phrase), "")
  }

  # W-5: what the chosen estimator estimates
  p <- c(p, re_estimator_semantics(res), "")

  # W-6: the three things a negative binomial model must declare
  if (!is.null(res$negbin)) {
    p <- c(p, sprintf(paste0(
      "Adjusted annualized event rates were derived using a negative binomial model with the total number of ",
      "%s over the observation period as the response variable and log-transformed follow-up time as an ",
      "offset variable. Negative binomial models accounted for potential overdispersion without the strong ",
      "assumption of the Poisson model, where the mean is assumed to be always equal to the variance. The ",
      "estimated overdispersion parameter was %s (likelihood-ratio test against the Poisson model, ",
      "chi-square %s on 1 df, P%s%s), a positive value that supports the choice of the negative binomial ",
      "model over Poisson regression."),
      res$event_noun_plural, re_fmt_num(res$negbin$overdispersion, 3, fmt$thousands, fmt$minus),
      re_fmt_num(res$negbin$lr_vs_poisson, 1, fmt$thousands, fmt$minus),
      if (res$negbin$p_lr < 0.001) "" else "=", re_fmt_p(res$negbin$p_lr, fmt$p_style)), "")
  }

  # W-4: the terminal-event decision, stated in the branch that was taken
  p <- c(p, re_terminal_paragraph(res, fmt), "")

  if (!is.null(res$wlw)) {
    p <- c(p, sprintf(paste0(
      "Total %s were further assessed in a time-to-event analysis using the Wei-Lin-Weissfeld model, which ",
      "produces estimated relative treatment effects in terms of the hazard ratio for the individual first ",
      "and recurrent events by the order in which they occur. This model also includes a test of the ",
      "consistency of the treatment estimates across the individual order of sequential events."),
      res$event_noun_plural), "")
  }
  if (!is.null(res$pwp)) {
    p <- c(p, sprintf(paste0(
      "Because the risk of a %s may depend on how many have already occurred, the Prentice-Williams-Peterson ",
      "%s model was also fitted, stratifying the baseline hazard by event order."),
      res$event_noun, if (identical(res$pwp$timescale, "gap")) "gap time" else "total time"), "")
  }
  if (isTRUE(res$mcf_drawn)) {
    p <- c(p, sprintf(paste0(
      "The mean cumulative number of %s over time was estimated with the %s estimator%s."),
      res$event_noun_plural, res$mcf_estimator,
      if (identical(res$mcf_estimator, "Ghosh-Lin"))
        sprintf(", which treats %s as a competing risk", res$terminal_label) else ""), "")
  }
  p <- c(p, sprintf("All estimates are reported with %s%% confidence intervals; tests were two-sided.",
                    re_ci_pct(res$alpha)))
  if (isTRUE(res$strobe)) {
    p <- c(p, "", "This report follows the STROBE reporting guideline for observational studies.")
  }
  paste(p, collapse = "\n")
}

.re_article <- function(x) sprintf("%s %s", if (grepl("^[aeiouAEIOU]", x)) "an" else "a", x)

#' W-5 verbatim-shaped semantics, one paragraph per estimator family. Written
#' out because the three model families answer different questions and the PACK
#' forbids writing only "HR".
re_estimator_semantics <- function(res) {
  switch(res$estimator,
    negbin = sprintf(paste0(
      "The negative binomial model estimates a rate ratio [RR]: the ratio of the mean number of %s per unit ",
      "of observation time between the two groups. It is not a hazard ratio and does not describe the timing ",
      "of events within a participant."), res$event_noun_plural),
    ag = sprintf(paste0(
      "The Andersen-Gill recurrent event model is a generalization of the Cox proportional hazards regression ",
      "model that models the intensity or rate of %s over time. Robust sandwich variance estimation was used ",
      "to account for multiple %s in the same individual%s."),
      res$event_noun_plural, res$event_noun_plural,
      if (isTRUE(res$prior_event_covariate))
        sprintf(", and the model was further adjusted for previous %s as a time-varying cumulative count covariate",
                res$event_noun_plural) else ""),
    lwyy = sprintf(paste0(
      "The semiparametric proportional-rates model described by Lin, Wei, Yang and Ying (LWYY) was used. ",
      "This is an extension of the proportional hazards model that leaves the dependence between a ",
      "participant's own %s unspecified; the LWYY model uses a robust standard error estimator to account for ",
      "the interdependence of events within an individual, and the resulting estimate is a rate ratio [RR] ",
      "rather than a hazard ratio."), res$event_noun_plural),
    `pwp-total` = paste0(
      "The Prentice-Williams-Peterson total-time model stratifies the baseline hazard by event order, so the ",
      "hazard ratio it reports is conditional on having already experienced the preceding events; the clock ",
      "runs from study entry."),
    `pwp-gap` = paste0(
      "The Prentice-Williams-Peterson gap-time model stratifies the baseline hazard by event order and ",
      "restarts the clock at each event, so the hazard ratio it reports describes the time between ",
      "consecutive events rather than the time since study entry."),
    wlw = paste0(
      "The Wei-Lin-Weissfeld model fits one marginal proportional hazards model per event order and reports ",
      "a hazard ratio for each, with a test of whether those order-specific effects are consistent."),
    `joint-frailty` = sprintf(paste0(
      "The joint frailty model allows a distinct effect to be estimated for each of the individual outcomes ",
      "(%s and %s) while taking account of the association between the two through a common frailty term. ",
      "First, it considers the possibility that different individuals experience different numbers of %s ",
      "owing to varying levels of frailty (also called patient-to-patient heterogeneity); second, ",
      "conditional on the frailty, the usual Cox proportional hazards regression framework applies."),
      res$event_noun_plural, res$terminal_label, res$event_noun_plural),
    sprintf("The %s was used to estimate the effect on total events.", re_model_name(res$estimator)))
}

#' W-4 -- the terminal-event paragraph, in whichever of the three branches the
#' run actually took. V-5's ruling is that not writing one is not a third option.
re_terminal_paragraph <- function(res, fmt) {
  switch(res$terminal_event,
    # audit-0902 F-1: the last sentence quotes the two frailty parameters. On a
    # run that did not converge those are the optimiser's start values, so the
    # sentence is replaced -- not deleted: the Methods still say what was
    # attempted, which is what W-4 asks for, and say plainly that it failed.
    joint_frailty = sprintf(paste0(
      "To assess the possible effect of %s as a competing risk, we fitted a joint frailty model with a %s ",
      "baseline hazard for the total number of %s, considering %s as a terminal event. As noted by Cook and ",
      "Lawless, when a terminal event prevents us from observing a recurrent event process, it is possible ",
      "that the two events are correlated, so joint modelling of the two events may be necessary. %s"),
      res$terminal_label, res$joint$hazard %||% "Weibull", res$event_noun_plural, res$terminal_label,
      if (!re_model_converged(res, "joint-frailty"))
        "This model did not converge, and no estimates from it are reported."
      else sprintf("The frailty variance was %s and the parameter linking the recurrent and terminal processes was %s.",
        re_fmt_est_ci(res$joint$parameters$estimate[1], res$joint$parameters$ci_low[1],
                      res$joint$parameters$ci_high[1], fmt$ci_sep, 2, fmt$thousands, fmt$minus),
        re_fmt_est_ci(res$joint$parameters$estimate[2], res$joint$parameters$ci_low[2],
                      res$joint$parameters$ci_high[2], fmt$ci_sep, 2, fmt$thousands, fmt$minus))),
    composite = sprintf(paste0(
      "%s was handled by including it in the endpoint: the analysed outcome is the composite of total ",
      "(first and recurrent) %s and %s, so a participant who died contributes that death as their final ",
      "event rather than being censored at it. %s such terminal events entered the composite."),
      .re_ucfirst(res$terminal_label), res$event_noun_plural, res$terminal_label,
      re_fmt_count(res$n_terminal %||% 0, fmt$thousands)),
    # PACK W-4(c)'s exemplar can write "or death (no deaths occurred)" because it
    # OBSERVED death. When no terminal-event column was supplied, death was not
    # ascertained at all, and writing "(0 such events occurred)" would report a
    # count of something that was never counted. The two situations are written
    # differently, and neither mentions a CLI flag or "this module": a Methods
    # section describes an analysis, not the tool that ran it.
    if (isTRUE(res$terminal_observed)) {
      sprintf(paste0(
        "We censored participants at the end of follow-up or at %s, whichever came first (%s such events ",
        "occurred). Treating %s as censoring assumes it is independent of the recurrent event process ",
        "conditional on the covariates; where that assumption is doubtful, a joint frailty model that ",
        "estimates the recurrent and terminal processes together would relax it."),
        res$terminal_label, re_fmt_count(res$n_terminal %||% 0, fmt$thousands), res$terminal_label)
    } else {
      sprintf(paste0(
        "Follow-up ended at the administrative end of the observation period. %s was not recorded in the ",
        "analysis data set, so it could not be treated as a terminal event; the analysis therefore assumes ",
        "that whatever ended a participant's observation is independent of their %s rate conditional on the ",
        "covariates. Where that assumption is doubtful, a joint frailty model fitted on data that ascertain ",
        "the terminal event would relax it."),
        .re_ucfirst(res$terminal_label), res$event_noun)
    })
}

#' W-10: why two estimators of the same quantity give different numbers.
#'
#' The PACK's reason -- "joint frailty is conditional on the frailty, LWYY is
#' marginal" -- is true of a marginal x conditional pair and of nothing else.
#' Printing it for two marginal models (a negative binomial primary with an LWYY
#' sensitivity analysis, say) asserts a property of a frailty model that was
#' never fitted, which is a fabricated statistical justification. The reason is
#' therefore chosen from the classes of the models actually in the comparison.
.re_sensitivity_reason <- function(res) {
  names_fitted <- unique(c(res$estimator, names(res$sensitivity_rows %||% list())))
  cls <- unique(vapply(names_fitted, re_model_class, character(1)))
  tail_txt <- " The difference is reported rather than reconciled."
  if ("conditional-frailty" %in% cls && length(setdiff(cls, "conditional-frailty"))) {
    return(paste0(
      "These models are not expected to give the same number: a model conditional on an individual frailty ",
      "and a marginal model answer different questions.", tail_txt))
  }
  if ("conditional-history" %in% cls && length(setdiff(cls, "conditional-history"))) {
    return(paste0(
      "These models are not expected to give the same number: one conditions on how many events a ",
      "participant has already had and the other averages over the whole cohort.", tail_txt))
  }
  if (length(cls) == 1L && identical(cls, "conditional-frailty")) {
    return(paste0("Both estimates come from the same frailty-conditional model family.", tail_txt))
  }
  paste0(
    "These models are not expected to give the same number even though both are marginal: they summarise ",
    "the same events through different likelihoods and different time metrics, a count model comparing ",
    "mean numbers of events per unit of observation time while a proportional-rates model compares ",
    "instantaneous rates and so is sensitive to when in follow-up the events fell.", tail_txt)
}

#' Results. W-7 puts the two endpoints in one sentence in a fixed order, W-8 is
#' the event account, W-9 fires only when the two disagree, W-10 reports both
#' estimators rather than choosing.
re_draft_results <- function(res, fmt) {
  .re_reset_expansion()
  p <- c("## Results", "")
  ea <- res$event_account
  # W-8: the event account, three numbers
  p <- c(p, sprintf(paste0(
    "Overall, %s (%s%%) patients had at least one %s, and %s (%s%%) subsequently had a recurrent event, ",
    "with a total of %s %s."),
    re_fmt_count(ea$n_with_any, fmt$thousands), re_fmt_num(ea$pct_any, 2, fmt$thousands, fmt$minus),
    res$event_noun, re_fmt_count(ea$n_with_recurrence, fmt$thousands),
    re_fmt_num(ea$pct_recurrence, 1, fmt$thousands, fmt$minus),
    re_fmt_count(ea$n_events, fmt$thousands), res$event_noun_plural), "")

  # W-7: both endpoints in one sentence, fixed order.
  #
  # W-7's verbatim template says "were significantly reduced" because in its
  # source BOTH intervals excluded the null. The verb therefore has to be chosen
  # from the intervals in hand, not copied: two intervals that both contain 1
  # cannot support "reduced" in any form, and W-9's whole rule is that the two
  # endpoints disagreeing is a result to be written, not smoothed over. The
  # significance test is the same one RE-16 and the disagreement flag use -- the
  # interval excluding the null value of 1 -- so the sentence and the QC record
  # can never contradict each other.
  fr <- res$first_row; tr <- res$total_row
  if (!is.null(fr) && !is.null(tr)) {
    f_sig <- .re_excludes_null(fr)
    t_sig <- .re_excludes_null(tr)
    f_dir <- if (fr$estimate < 1) "lower" else "higher"
    t_dir <- if (tr$estimate < 1) "lower" else "higher"
    dirn <- if (tr$estimate < 1) "reduced" else "increased"
    lead <- if (f_sig && t_sig && identical(f_dir, t_dir)) {
      sprintf("The risks of first %s and the total number of %s were significantly %s with %s compared with %s",
              res$event_noun, res$event_noun_plural, dirn, res$arms$label[2], res$arms$label[1])
    } else if (f_sig && t_sig) {
      sprintf(paste0("The risk of first %s and the total number of %s moved in opposite directions with %s ",
                     "compared with %s, both intervals excluding no difference"),
              res$event_noun, res$event_noun_plural, res$arms$label[2], res$arms$label[1])
    } else if (!f_sig && !t_sig) {
      sprintf(paste0("Neither the risk of first %s nor the total number of %s differed significantly ",
                     "between %s and %s"),
              res$event_noun, res$event_noun_plural, res$arms$label[2], res$arms$label[1])
    } else if (t_sig) {
      sprintf(paste0("The total number of %s was significantly %s with %s compared with %s, while the ",
                     "interval for the risk of first %s included no difference"),
              res$event_noun_plural, t_dir, res$arms$label[2], res$arms$label[1], res$event_noun)
    } else {
      sprintf(paste0("The risk of first %s was significantly %s with %s compared with %s, while the ",
                     "interval for the total number of %s included no difference"),
              res$event_noun, f_dir, res$arms$label[2], res$arms$label[1], res$event_noun_plural)
    }
    p <- c(p, sprintf("%s (%s versus %s patients with events; %s for first %s and %s versus %s events; %s for total %s).",
      lead,
      re_fmt_count(res$first_counts$n_with_event[2], fmt$thousands),
      re_fmt_count(res$first_counts$n_with_event[1], fmt$thousands),
      .re_eff_sentence(fr, "hazard ratio", fmt, res$alpha, "HR"), res$event_noun,
      re_fmt_count(res$total_counts$n_events[2], fmt$thousands),
      re_fmt_count(res$total_counts$n_events[1], fmt$thousands),
      .re_eff_sentence(tr, res$effect_name, fmt, res$alpha, re_effect_abbrev(res$estimator)),
      res$event_noun_plural), "")
  } else if (!is.null(tr)) {
    t_sig <- .re_excludes_null(tr)
    p <- c(p, sprintf("The total number of %s %s with %s compared with %s (%s versus %s events; %s).",
                      res$event_noun_plural,
                      if (!t_sig) "did not differ significantly"
                      else sprintf("was significantly %s", if (tr$estimate < 1) "lower" else "higher"),
                      res$arms$label[2], res$arms$label[1],
                      re_fmt_count(res$total_counts$n_events[2], fmt$thousands),
                      re_fmt_count(res$total_counts$n_events[1], fmt$thousands),
                      .re_eff_sentence(tr, res$effect_name, fmt, res$alpha,
                                       re_effect_abbrev(res$estimator))), "")
  }

  ct <- res$count_table
  if (!is.null(ct) && nrow(ct) >= 2) {
    i <- 2
    p <- c(p, sprintf(paste0(
      "The incidence rate was %s per %s person %s with %s and %s per %s person %s with %s, a rate difference ",
      "of %s per %s person %s%s."),
      re_fmt_num(ct$rate[i], 1, fmt$thousands, fmt$minus), re_fmt_count(res$per, "none"),
      res$rate_time_label, res$arms$label[2],
      re_fmt_num(ct$rate[1], 1, fmt$thousands, fmt$minus), re_fmt_count(res$per, "none"),
      res$rate_time_label, res$arms$label[1],
      re_fmt_est_ci(ct$rate_difference[i], ct$rd_low[i], ct$rd_high[i], fmt$ci_sep, 0,
                    fmt$thousands, fmt$minus),
      re_fmt_count(res$per, "none"), res$rate_time_label,
      if (is.finite(ct$nnt[i]))
        sprintf(", corresponding to a number needed to treat of %s",
                .re_nnt_text(ct, i, fmt))
      else ""), "")
  }

  # W-9: a disagreement is a result
  d <- res$disagreement
  if (!is.null(d) && isTRUE(d$disagree)) {
    p <- c(p, sprintf(paste0(
      "The estimate for first occurrence of %s was %s; however, when we considered recurrent events, %s was ",
      "%s associated with %s rate of %s. Both estimates are reported; the difference between them is itself ",
      "a finding."),
      res$outcome_label,
      if (isTRUE(d$first_significant)) "statistically significant" else "not statistically significant",
      res$arms$label[2],
      if (isTRUE(d$total_significant)) "statistically" else "not statistically",
      if (!is.null(tr) && tr$estimate < 1) "a reduced" else "an increased",
      res$event_noun_plural), "")
  }

  # W-10: two estimators, both reported
  if (length(res$sensitivity_rows %||% list())) {
    parts <- vapply(names(res$sensitivity_rows), function(k) {
      r <- res$sensitivity_rows[[k]]
      sprintf("%s from the %s", .re_eff_sentence(r, re_effect_name(k), fmt, res$alpha,
                                                 re_effect_abbrev(k), expand = FALSE),
              re_model_name(k))
    }, character(1))
    p <- c(p, sprintf("Alternative estimators of the same quantity gave %s. %s",
                      paste(parts, collapse = "; and "),
                      .re_sensitivity_reason(res)), "")
  }

  if (!is.null(res$wlw)) {
    cs <- res$wlw$consistency
    # An event order that carried no events has no estimate, and the string "NA"
    # is not something to print in a manuscript paragraph: the sentence names the
    # orders that were actually estimated, and says so when some were not.
    est <- res$wlw$rows[is.finite(res$wlw$rows$estimate), , drop = FALSE]
    ord_txt <- function(i) sprintf("%s for event order %g",
                                   re_fmt_est_ci(est$estimate[i], est$ci_low[i], est$ci_high[i],
                                                 fmt$ci_sep, 2, fmt$thousands, fmt$minus),
                                   est$order[i])
    if (nrow(est)) {
      take <- seq_len(min(2L, nrow(est)))
      empty <- res$wlw$orders_empty %||% numeric(0)
      p <- c(p, sprintf(paste0(
        "In the Wei-Lin-Weissfeld model the hazard ratio for %s was %s%s%s."),
        res$event_noun_plural,
        paste(vapply(take, ord_txt, character(1)), collapse = " and "),
        if (is.finite(cs$p_value))
          sprintf(", with a test for consistency across event orders giving P%s%s",
                  if (cs$p_value < 0.001) "" else "=", re_fmt_p(cs$p_value, fmt$p_style))
        else ", and a single estimable event order leaves nothing for the consistency test to compare",
        if (length(empty))
          sprintf("; event order %s carried no events and could not be estimated",
                  paste(sprintf("%g", empty), collapse = ", ")) else ""),
        "")
    }
  }
  if (!is.null(res$joint) && !re_model_converged(res, "joint-frailty")) {
    # audit-0902 F-1: the sentence that used to stand here read the two
    # parameter rows and asserted a direction for the association between the
    # recurrent and terminal processes. On a run that did not converge those
    # rows are the optimiser's start values, and the sentence stated a finding
    # the data never produced. W-template style: say what happened, claim
    # nothing.
    p <- c(p, "The joint frailty model did not converge; estimates are not reported.", "")
  } else if (!is.null(res$joint)) {
    jp <- res$joint$parameters
    # R-09: one null value for this parameter, read from the engine, used by the
    # P value, by the T-4 footnote and by this sentence. The direction is
    # asserted only when the interval excludes that null; before this, the
    # sentence claimed a direction from the point estimate alone, next to a table
    # whose interval contained the null.
    nullv <- jp$null_value[2] %||% 0
    a_lo <- jp$ci_low[2]; a_hi <- jp$ci_high[2]
    excl <- is.finite(a_lo) && is.finite(a_hi) && (a_lo > nullv || a_hi < nullv)
    tail_txt <- if (!excl) {
      sprintf(paste0(
        "; its %s interval includes %s, so these data do not establish an association between the two ",
        "processes"), re_ci_label(res$alpha), re_fmt_num(nullv, 0))
    } else if (jp$estimate[2] > nullv) {
      ", indicating that participants prone to more events were also more likely to experience the terminal event sooner"
    } else {
      ", indicating that participants prone to more events were less likely to experience the terminal event sooner"
    }
    p <- c(p, sprintf(paste0(
      "In the joint frailty model the patient-to-patient heterogeneity was %s and the parameter linking ",
      "recurrent %s to %s was %s%s."),
      re_fmt_est_ci(jp$estimate[1], jp$ci_low[1], jp$ci_high[1], fmt$ci_sep, 2, fmt$thousands, fmt$minus),
      res$event_noun_plural, res$terminal_label,
      re_fmt_est_ci(jp$estimate[2], jp$ci_low[2], jp$ci_high[2], fmt$ci_sep, 2, fmt$thousands, fmt$minus),
      tail_txt), "")
  }
  paste(p, collapse = "\n")
}

re_draft_limitations <- function(res) {
  p <- c("## Limitations", "")
  add <- function(x) p <<- c(p, sprintf("- %s", x))
  # W-11 is about proportionality, which is an assumption of the rate and
  # intensity models and NOT of the negative binomial; asserting it of the wrong
  # model is a fabricated limitation
  add(sprintf(paste0(
    "The analytic procedures reported here are valid when their model assumptions are met. In ",
    "particular, %s"),
    if (identical(res$estimator, "negbin"))
      paste0("the negative binomial model estimates one constant rate ratio over the whole ",
             "observation period, so an effect that appears or fades during follow-up is averaged ",
             "away rather than shown.")
    else sprintf(paste0("the %s assumes that the two curves would be proportional over the entire ",
                        "study period."), re_model_name(res$estimator))))
  if (identical(res$terminal_event, "censored")) {
    add(if (isTRUE(res$terminal_observed))
      sprintf(paste0(
        "%s was treated as censoring. If participants who reached it were also those most prone to %s, this ",
        "assumption is violated and the rate of events is underestimated; a joint frailty model estimating ",
        "the recurrent and terminal processes together would relax it."),
        .re_ucfirst(res$terminal_label), res$event_noun_plural)
    else
      sprintf(paste0(
        "No terminal event was ascertained in these data, so the end of each participant's observation was ",
        "treated as independent censoring. If observation ended for a reason related to a participant's own ",
        "%s rate (%s being the obvious one), that assumption is violated and the rate of events is ",
        "underestimated; a joint frailty model fitted on data that record the terminal event would relax it."),
        res$event_noun, res$terminal_label))
  }
  if (identical(res$estimator, "negbin")) {
    add(paste0(
      "The negative binomial model uses only each participant's total count and total observation time, so ",
      "it carries no information about when within follow-up the events occurred, and it cannot express a ",
      "treatment effect that changes over time."))
  }
  if (identical(res$estimator, "ag")) {
    add(paste0(
      "The Andersen-Gill model assumes that, given the covariates, a participant's events are independent ",
      "increments of a counting process. Unmodelled within-person dependence is absorbed only by the robust ",
      "variance, not by the point estimate."))
  }
  if (!is.null(res$ph_test) && is.finite(res$ph_test$p_value) && res$ph_test$p_value < 0.05) {
    add(sprintf(paste0(
      "The global test of proportional hazards on the first-event model was rejected (P = %.3f), so the ",
      "hazard ratio for the first event should be read as an average over follow-up."), res$ph_test$p_value))
  }
  if (res$event_account$n_with_recurrence < 20) {
    add(sprintf(paste0(
      "Only %d participants had more than one event, so the recurrent-event analysis adds little information ",
      "beyond the first-event analysis and its intervals are correspondingly wide."),
      res$event_account$n_with_recurrence))
  }
  add(paste0(
    "No subgroup or effect-modification analysis is produced here; a treatment effect that differs across ",
    "strata would not be visible in these tables."))
  paste(p, collapse = "\n")
}

re_draft_legends <- function(res, figs) {
  p <- c("## Figure legends", "")
  if (!is.null(figs$dual)) {
    p <- c(p, sprintf(paste0(
      "**Figure 1.** (A) Cumulative incidence of the first %s and (B) mean cumulative number of all %s, by ",
      "study group. Both panels use the same time axis, so the two analyses of the same participants can be ",
      "read across. The effect estimate printed in each panel is the one reported in the corresponding block ",
      "of the main table. Panel B is plotted using the %s method%s."),
      res$event_noun, res$event_noun_plural, res$mcf_estimator,
      if (identical(res$mcf_estimator, "Ghosh-Lin"))
        sprintf(", with %s as a competing risk", res$terminal_label) else ""), "")
  }
  if (!is.null(figs$mcf)) {
    p <- c(p, sprintf(paste0(
      "**Figure 2.** Mean number of %s as a function of time since study entry, by study group (%s method), ",
      "with %s shown as shaded bands. Numbers at risk are given below the axis."),
      res$event_noun_plural, res$mcf_estimator, re_ci_label(res$alpha)), "")
  }
  if (!is.null(figs$forest)) {
    # the left-hand block is a hazard ratio and the right-hand block need not be,
    # so the legend names both rather than one for the pair (T-1 rule 1)
    both <- !is.null(res$first_row) && !is.null(res$total_row) &&
      !identical(res$effect_name, "hazard ratio")
    p <- c(p, sprintf(paste0(
      "**Figure 3.** %s, %s versus %s. The two blocks list the same outcome in the same order; the ",
      "vertical line marks no difference."),
      if (both) sprintf("Hazard ratio for first events and %s for recurrent events", res$effect_name)
      else sprintf("%s for first events and for recurrent events", .re_ucfirst(res$effect_name)),
      res$arms$label[2], res$arms$label[1]), "")
  }
  if (!is.null(figs$rate_bar)) {
    p <- c(p, sprintf(paste0(
      "**Figure 4.** (A) %s annualized rate of %s with %s, and the relative difference between groups. ",
      "(B) Cumulative number of events (not the per-patient mean) over follow-up."),
      if (isTRUE(res$total_rate_adjusted)) "Adjusted" else "Observed",
      res$event_noun_plural, re_ci_label(res$alpha)), "")
  }
  if (!is.null(figs$distribution)) {
    p <- c(p, sprintf(paste0(
      "**Figure 5.** Distribution of total %s by number of events during study follow-up, by study group."),
      res$event_noun_plural), "")
  }
  paste(p, collapse = "\n")
}

re_draft_abstract_lines <- function(res, fmt) {
  .re_reset_expansion()
  tr <- res$total_row; fr <- res$first_row
  p <- c("## Abstract lines", "")
  if (!is.null(fr)) {
    p <- c(p, sprintf("- First %s: %s.", res$event_noun,
                      .re_eff_sentence(fr, "hazard ratio", fmt, res$alpha, "HR")))
  }
  if (!is.null(tr)) {
    p <- c(p, sprintf("- Total %s: %s.", res$event_noun_plural,
                      .re_eff_sentence(tr, res$effect_name, fmt, res$alpha,
                                       re_effect_abbrev(res$estimator))))
  }
  ea <- res$event_account
  p <- c(p, sprintf("- %s participants contributed %s %s; %s had more than one.",
                    re_fmt_count(ea$n_subjects, fmt$thousands),
                    re_fmt_count(ea$n_events, fmt$thousands), res$event_noun_plural,
                    re_fmt_count(ea$n_with_recurrence, fmt$thousands)))
  paste(p, collapse = "\n")
}

re_draft_table_shells <- function(res) {
  p <- c("## Table shells", "",
         "The tables this run produced, and the PACK skeleton each one follows:", "",
         "| File | PACK skeleton | What it is for |", "|---|---|---|",
         "| `dual_block` | T-1 | First-event and total-event results in one column set, with the three footnotes that disambiguate it |",
         "| `first_vs_recurrent` | T-2 | The same two analyses with one effect measure throughout; the source of the forest figure |",
         "| `recurrent_counts` | T-3 | Patients, events, follow-up, rate, rate ratio, rate difference, NNT |",
         "| `annualized_rate` | T-5 | The respiratory shape: annualized rate block over a time-to-first block |",
         "| `wlw_by_order` | T-6 | One hazard ratio per event order, closed by the consistency test |",
         "| `joint_frailty` | T-4 | Recurrent block, the two frailty parameters, terminal block |")
  paste(p, collapse = "\n")
}
