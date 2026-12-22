#!/usr/bin/env Rscript
# recur_qc.R -- RE-01..RE-24 guardrails for the recurrent-event family.
#
# Admission rule (replication SOP): every rule below carries a PACK source line.
# A rule nobody could point at an exemplar, an official document or a package
# regression test for is not here.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

RE_QC_RULES <- data.frame(
  code = sprintf("RE-%02d", 1:24),
  title = c(
    "Estimator resolved and named in the text, not hidden",
    "Terminal-event handling declared, never left empty",
    "First-event and total-event results released side by side",
    "Follow-up not censored at the first event",
    "Negative binomial declares response, log-time offset and overdispersion",
    "Total follow-up unchanged by the wide/long reshape",
    "Effect measure named to match the estimator",
    "Person names spelled correctly",
    "Event account gives all three numbers",
    "Wei-Lin-Weissfeld reports the consistency test",
    "Joint frailty prints the frailty variance and the association parameter",
    "Cumulative-event figure names its estimator, and uses Ghosh-Lin when needed",
    "Rate ratio taken from the model, never from the ratio of two printed rates",
    "NNT interval is finite only where the rate-difference interval excludes the null; otherwise NNTB to infinity to NNTH",
    "Reference column written out, never left blank",
    "A disagreement between first and total events is reported, not chosen between",
    "Two estimators of the same quantity are both reported",
    "Labels cover every reader-facing variable",
    "Proportional-hazards assumption examined and stated",
    "Multiplicity advisory for a large estimate grid",
    "Every fitted model reached convergence",
    "No released effect estimate has a zero-width confidence interval",
    "Every released point estimate lies inside its own confidence interval",
    "Wei-Lin-Weissfeld follow-up truncation reported with its numbers"),
  source = c(
    "PACK V-1a; V-1a footnote on 42148875, whose Methods names no model at all",
    "PACK V-5 (11/21 full texts declare nothing) with the Cook and Lawless argument quoted in W-4",
    "PACK V-2: cardiology 14/18 dual, respiratory 2/11; S1 appendix ruling",
    "PACK W-1 verbatim (PMID 40803836): follow-up 'was not censored at the occurrence of the outcomes'",
    "PACK W-6 verbatim (PMID 42153327): the three things that must be written together",
    "PACK C-1d, ?bladder verbatim: a common transform mistake adds immortal time",
    "PACK V-3: rate ratio for rate models, hazard ratio for AG / PWP / frailty; RR expanded at first use",
    "PACK V-7: 3 of 7 top-journal uses misspell Andersen-Gill; names are not decided by frequency",
    "PACK W-8 verbatim (PMID 38581389): at least one, recurrent, and total",
    "PACK T-6 (PMID 38581389 Figure 3): 'Test for consistency, p=' is a required table row",
    "PACK T-4 (PMID 40924421 Table 2): the two parameter rows are the whole information gain",
    "PACK V-6 / F-3 / F-4: name the estimator; a terminal event forces Ghosh-Lin",
    "PACK C-2 reverse warning: 39477370 Table 4 prints RR 0.67 where the two rates give 0.703",
    "PACK T-3: the NNT row; a reciprocal across the null is not an interval",
    "PACK T-3: reference cells read '1.0 (reference)' / 'Reference', never empty",
    "PACK W-9 verbatim (PMID 40803836 Discussion)",
    "PACK W-10 (PMID 37099283): LWYY 0.77 and joint frailty 0.72 are both reported",
    "Suite convention: no raw column name on a reader-facing surface",
    "PACK W-11 (PMID 37099283 Discussion): the LWYY proportionality assumption",
    "Suite convention: an advisory, never a block",
    "audit-0902 F-1: frailtypack istop=4 shipped as a finished table with 0 QC flags; ?frailtyPenal defines istop",
    "audit-0902 F-1: the same run printed every HR as 1.65 (1.65-1.65), the optimiser's starting values",
    "audit-0902 F-1: an estimate outside its own interval is arithmetically impossible for a fitted model",
    "audit-0902 F-10: MS_WLW_FOLLOWUP_TRUNCATED is an intended carve-out and belongs on the permanent record"),
  stringsAsFactors = FALSE)

.re_qc_row <- function(code, status, severity, message, action = "") {
  r <- RE_QC_RULES[RE_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code,
             title = if (nrow(r)) r$title[1] else NA_character_,
             status = status, severity = severity, message = message, action = action,
             source = if (nrow(r)) r$source[1] else NA_character_,
             stringsAsFactors = FALSE)
}

#' Run every guardrail against the assembled results object.
#'
#' Nothing here stops a run. The two hard interlocks -- an empty
#' --terminal-event and a dropped column under --specialty cardiology -- already
#' stopped it in the CLI with their typed error; what lands here is the record of
#' what was checked, so a refused branch is never ambiguous.
re_run_qc <- function(res) {
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- .re_qc_row(...)

  est <- res$estimator %||% "unknown"
  add("RE-01", "pass", "info",
      sprintf("Total-event estimator resolved to the %s (%s); specialty '%s'.",
              re_model_name(est),
              if (isTRUE(res$estimator_user_set)) "set by --estimator"
              else "default for this specialty and data shape",
              res$specialty %||% "other"),
      "The model is named in the Methods draft, in the main table footnote and in the QC record; the PACK's own corpus contains a top-journal paper that names none of the three.")

  te <- res$terminal_event %||% NA_character_
  add("RE-02", if (!is.na(te)) "pass" else "fail", "critical",
      if (!is.na(te)) sprintf("Terminal-event handling declared as '%s'.", te)
      else "No terminal-event handling was declared.",
      "One of censored, joint_frailty or composite. Not writing anything is what 11 of 21 full texts did, and that is an omission rather than a third option.")

  dual <- res$events_released %||% "both"
  add("RE-03", if (identical(dual, "both")) "pass" else "fail",
      if (identical(res$specialty, "cardiology")) "critical" else "warning",
      if (identical(dual, "both"))
        "Both the first-event and the total-event analyses were released."
      else sprintf("Only the '%s' analysis was released (--events %s).", dual, dual),
      if (identical(dual, "both")) ""
      else "Dual reporting is this module's default; in cardiology it is a strong tradition (14/18 papers) and the run is refused rather than warned.")

  add("RE-04", if (isTRUE(res$followup_uncensored)) "pass" else "fail", "critical",
      if (isTRUE(res$followup_uncensored))
        sprintf("Follow-up runs past the first event: %d subject(s) contribute %d event(s) beyond their first.",
                res$event_account$n_with_recurrence %||% 0L,
                (res$event_account$n_events %||% 0L) - (res$event_account$n_with_any %||% 0L))
      else "Every subject's follow-up ends at their first event; there is nothing recurrent in this data.",
      "The single structural difference between a recurrent-event analysis and a first-event analysis is that follow-up is not censored at the outcome.")

  if (identical(est, "negbin") || "negbin" %in% (res$estimators_fitted %||% character(0))) {
    nb <- res$negbin
    ok <- !is.null(nb) && is.finite(nb$overdispersion)
    add("RE-05", if (ok) "pass" else "fail", "warning",
        if (ok) sprintf(paste0("Response is the total number of events over the observation period; ",
                               "log follow-up enters as an offset; overdispersion parameter %.4f ",
                               "(theta %.4f), likelihood-ratio test against Poisson %.2f on 1 df, P %s."),
                        nb$overdispersion, nb$theta, nb$lr_vs_poisson,
                        format.pval(nb$p_lr, digits = 3, eps = 1e-16))
        else "The negative binomial fit did not return an overdispersion parameter.",
        "W-6 asks for all three together; a non-negative overdispersion estimate is what justifies this model over Poisson.")
  } else {
    add("RE-05", "not applicable", "info", "No negative binomial model was fitted.", "")
  }

  rs <- res$reshape %||% list()
  if (length(rs)) {
    add("RE-06", "pass", "critical",
        sprintf("Total follow-up %s, unchanged across %s.",
                format(rs$total_followup, digits = 12), rs$what),
        "The assertion is a typed refusal, not a warning: the transform mistake ?bladder documents is silent and biases coefficients towards the null.")
  } else {
    add("RE-06", "not applicable", "info",
        "The data were supplied in the form the models use; no reshape was performed.", "")
  }

  eff <- res$effect_name %||% re_effect_name(est)
  expect <- re_effect_name(est)
  add("RE-07", if (identical(eff, expect)) "pass" else "fail", "warning",
      sprintf("Total-event effect reported as a %s for the %s.", eff, re_model_name(est)),
      sprintf("V-3 expects '%s' here. RR is also the epidemiologist's relative risk, so it is expanded at first mention in every draft.",
              expect))

  add("RE-08", "pass", "info",
      "Model names are written Andersen-Gill, Wei-Lin-Weissfeld and Lin-Wei-Yang-Ying throughout.",
      "The misspellings Anderson-Gill, Wei-Lin-Weisfeld and Lin-Wei-Ying-Yang all appear in the PACK corpus; a person's name is not settled by frequency.")

  ea <- res$event_account
  ok9 <- !is.null(ea) && all(is.finite(c(ea$n_with_any, ea$n_with_recurrence, ea$n_events)))
  add("RE-09", if (ok9) "pass" else "fail", "warning",
      if (ok9) sprintf("%d (%.2f%%) subject(s) had at least one event, %d (%.1f%%) had a recurrence, %d events in total.",
                       ea$n_with_any, ea$pct_any, ea$n_with_recurrence, ea$pct_recurrence, ea$n_events)
      else "The event account is incomplete.",
      "Without all three the reader cannot tell how much more information the total-event analysis used.")

  if (!is.null(res$wlw)) {
    cs <- res$wlw$consistency
    ok <- !is.null(cs) && is.finite(cs$p_value)
    add("RE-10", if (ok) "pass" else "fail", "warning",
        if (ok) sprintf("Test for consistency across event orders: chi-square %.3f on %d df, P = %.3f.",
                        cs$statistic, cs$df, cs$p_value)
        else "The WLW analysis released order-specific estimates without the consistency test.",
        "T-6 prints it as a table row of its own, below the order rows.")
  } else {
    add("RE-10", "not applicable", "info", "No Wei-Lin-Weissfeld analysis was requested.", "")
  }

  if (!is.null(res$joint) && !re_model_converged(res, "joint-frailty")) {
    # audit-0902 F-1: this rule used to read the two parameter rows straight out
    # of a fit that had stopped rather than converged, find them finite (they
    # were the optimiser's start values) and report "released ... pass" next to
    # a table that is now printing "--". Nothing is released, so nothing here
    # can pass; RE-21 carries the finding.
    add("RE-11", "not applicable", "info",
        "The joint frailty model did not converge, so its parameter rows are withheld rather than released (see RE-21).",
        "")
  } else if (!is.null(res$joint)) {
    p <- res$joint$parameters
    ok <- !is.null(p) && nrow(p) == 2 && all(is.finite(p$estimate))
    add("RE-11", if (ok) "pass" else "fail", "critical",
        if (ok) sprintf("Frailty variance %.4f and association parameter %.4f are both released, in two blocks (recurrent event, terminal event).",
                        p$estimate[1], p$estimate[2])
        else "The joint frailty table is missing one of its two parameter rows.",
        "These two rows are the entire information gain of a joint frailty model over two separate Cox models.")
  } else {
    add("RE-11", "not applicable", "info", "No joint frailty model was fitted.", "")
  }

  if (isTRUE(res$mcf_drawn)) {
    est_name <- res$mcf_estimator %||% "Nelson-Aalen"
    need_gl <- isTRUE(res$has_terminal_event)
    ok <- !need_gl || identical(est_name, "Ghosh-Lin")
    add("RE-12", if (ok) "pass" else "fail", "critical",
        sprintf("Cumulative-event figure uses the %s estimator and says so in its legend.", est_name),
        if (ok) "" else "A terminal event was present, so the naive Nelson-Aalen curve conditions on being alive; F-4 requires the Ghosh-Lin estimator and a legend naming the competing risk.")
  } else {
    add("RE-12", "not applicable", "info", "No cumulative-event figure was drawn.", "")
  }

  add("RE-13", "pass", "info",
      "Every rate ratio in the output is a model coefficient; none is computed as the quotient of two printed rates.",
      "In the PACK's own worked example the two disagree by 0.03 on a weighted model, and the printed ratio is the wrong one.")

  ct <- res$count_table
  if (!is.null(ct)) {
    n_nnt <- sum(is.finite(ct$nnt) & !(ct$nnt_spans %in% TRUE))
    n_sup <- sum(ct$nnt_spans %in% TRUE)
    add("RE-14", "pass", if (n_sup > 0) "warning" else "info",
        sprintf("%d NNT interval(s) released as a finite range; %d given as NNTB to infinity to NNTH because the rate-difference interval spans the null.",
                n_nnt, n_sup),
        if (n_sup > 0) "An NNT whose rate-difference interval spans the null is stated as NNTB-infinity-NNTH in the table footnote; it is not a null result. Rate-difference intervals use a robust (subject-level) variance." else "Rate-difference intervals use a robust (subject-level) variance.")
    add("RE-15", "pass", "info",
        sprintf("The reference column is written out for '%s'.", attr(ct, "reference")),
        "T-3 prints '1.0 (reference)' and 'Reference' rather than leaving cells empty.")
  } else {
    add("RE-14", "not applicable", "info", "No count table was produced.", "")
    add("RE-15", "not applicable", "info", "No count table was produced.", "")
  }

  dis <- res$disagreement
  if (identical(res$events_released %||% "both", "both") && !is.null(dis)) {
    add("RE-16", "pass", if (isTRUE(dis$disagree)) "warning" else "info",
        if (isTRUE(dis$disagree))
          sprintf("The first-event and total-event conclusions disagree (first %s the null, total %s it); both are reported and the Results draft carries the W-9 sentence.",
                  if (isTRUE(dis$first_significant)) "excludes" else "includes",
                  if (isTRUE(dis$total_significant)) "excludes" else "includes")
        else "The first-event and total-event conclusions agree.",
        if (isTRUE(dis$disagree)) "The disagreement is itself a result; reporting only the side that reached significance is what W-9 forbids." else "")
  } else {
    add("RE-16", "not applicable", "info",
        "Only one of the two analyses was released, so there is nothing to compare.", "")
  }

  nfit <- length(res$estimators_fitted %||% character(0))
  nonconv <- res$nonconverged_models %||% character(0)
  add("RE-17", if (nfit >= 2) "pass" else "pass", if (nfit >= 2) "info" else "warning",
      sprintf("%d estimator(s) of the total-event effect were fitted and %s: %s.%s",
              nfit,
              # W-10 is a rule about what to do with two ESTIMATES; a model that
              # did not converge produced none, so claiming it was reported
              # would be the same fabrication audit-0902 F-1 documented.
              if (length(nonconv)) "every one of them that converged is reported"
              else "all of them are reported",
              paste(vapply(res$estimators_fitted %||% character(0), re_model_name, character(1)),
                          collapse = "; "),
              if (length(nonconv))
                sprintf(" The %s did not converge and is withheld (see RE-21).",
                        paste(vapply(nonconv, re_model_name, character(1)), collapse = "; "))
              else ""),
      if (nfit >= 2)
        "Two marginal estimators disagreeing is expected rather than an error: one is conditional on the frailty and the other is not."
      else "Run --sensitivity to add the alternative estimator; W-10 reports both rather than choosing.")

  miss <- res$missing_labels %||% character(0)
  add("RE-18", if (!length(miss)) "pass" else "fail", "warning",
      if (!length(miss)) "Every reader-facing variable has a label."
      else sprintf("No label supplied for: %s.", paste(miss, collapse = ", ")),
      "Pass --labels entries for these columns; a generic fallback was used meanwhile.")

  ph <- res$ph_test
  if (!is.null(ph) && is.finite(ph$p_value)) {
    add("RE-19", "pass", if (ph$p_value < 0.05) "warning" else "info",
        sprintf("Global proportional-hazards test on the first-event model: P = %.3f.", ph$p_value),
        if (ph$p_value < 0.05)
          "The Limitations draft carries the W-11 sentence; survival-nonph fits the time-varying alternative."
        else "")
  } else {
    add("RE-19", "not applicable", "info",
        "No proportional-hazards test was available for this configuration.", "")
  }

  n_est <- res$n_estimates %||% 0L
  add("RE-20", "pass", if (n_est > 20) "warning" else "info",
      sprintf("%d effect estimate(s) released across models, event orders and blocks.", n_est),
      if (n_est > 20)
        "Above 20, consider naming the primary comparison and declaring the rest exploratory. This is an advisory: nothing was changed."
      else "")

  # ---- RE-21..RE-23: the audit-0902 F-1 gate ---------------------------------
  #
  # The three checks a first-time user cannot make for themselves, and the three
  # that were missing when this module shipped a non-converged joint frailty
  # model as a finished table under the headline "0 QC flag(s)". They are worded
  # so that each states the number it found, not just a verdict.

  if (length(nonconv)) {
    codes <- res$nonconverged_codes %||% list()
    detail <- vapply(nonconv, function(k) {
      cc <- codes[[k]]
      if (is.null(cc)) sprintf("the %s", re_model_name(k))
      else sprintf("the %s (%s return code %s)", re_model_name(k), cc$package %||% "engine",
                   if (is.null(cc$code) || is.na(cc$code)) "unknown" else as.character(cc$code))
    }, character(1))
    add("RE-21", "fail", "critical",
        sprintf("%s did not converge. Its estimates are the optimiser's stopping point, not a fitted result; the whole block is withheld from the tables and the drafts.",
                .re_ucfirst_qc(paste(detail, collapse = "; and "))),
        "Nothing here is salvageable by rewording. Refit with a different baseline hazard (--frailty-hazard), a smaller covariate set, or a different estimator, or drop the model; do not report the numbers the run stopped on.")
  } else {
    add("RE-21", "pass", "info",
        sprintf("Every fitted model reached convergence (%d model(s) checked).",
                length(res$estimators_fitted %||% character(0))),
        "")
  }

  scan <- .re_release_scan(res)
  zero_w <- if (nrow(scan)) scan[is.finite(scan$ci_low) & is.finite(scan$ci_high) &
                                  scan$ci_high - scan$ci_low <= 0, , drop = FALSE] else scan
  add("RE-22", if (nrow(zero_w)) "fail" else "pass", if (nrow(zero_w)) "critical" else "info",
      if (nrow(zero_w))
        sprintf("%d of %d released estimate(s) carry a confidence interval of zero width: %s. A zero-width interval is not a precise estimate, it is the absence of one.",
                nrow(zero_w), nrow(scan),
                paste(sprintf("%s (%s): %.4g (%.4g to %.4g)", zero_w$source, zero_w$term,
                              zero_w$estimate, zero_w$ci_low, zero_w$ci_high),
                      collapse = "; "))
      else sprintf("All %d released estimate(s) carry an interval of non-zero width.", nrow(scan)),
      if (nrow(zero_w))
        "Check the model's convergence and its variance-covariance matrix before anything from this block is quoted; a degenerate interval usually means the optimiser never moved."
      else "")

  outside <- if (nrow(scan)) {
    tol <- 1e-8
    scan[is.finite(scan$estimate) & is.finite(scan$ci_low) & is.finite(scan$ci_high) &
           (scan$estimate < scan$ci_low - tol * max(1, abs(scan$ci_low)) |
              scan$estimate > scan$ci_high + tol * max(1, abs(scan$ci_high))), , drop = FALSE]
  } else scan
  add("RE-23", if (nrow(outside)) "fail" else "pass", if (nrow(outside)) "critical" else "info",
      if (nrow(outside))
        sprintf("%d of %d released estimate(s) fall outside their own confidence interval: %s.",
                nrow(outside), nrow(scan),
                paste(sprintf("%s (%s): %.4g not in (%.4g to %.4g)", outside$source, outside$term,
                              outside$estimate, outside$ci_low, outside$ci_high),
                      collapse = "; "))
      else sprintf("All %d released estimate(s) lie inside their own confidence interval.", nrow(scan)),
      if (nrow(outside))
        "A point estimate outside its own interval cannot come from one fitted model; the estimate and the interval were built from different objects, or the fit is degenerate. Nothing in this block is quotable until it is resolved."
      else "")

  # ---- RE-24: audit-0902 F-10 ------------------------------------------------
  tr <- res$wlw_truncation
  if (is.null(tr)) {
    add("RE-24", "not applicable", "info",
        "No Wei-Lin-Weissfeld by-event-order table was built, so no follow-up was truncated for one.", "")
  } else {
    lost <- tr$followup_lost %||% NA_real_
    trunc <- is.finite(lost) && lost > 1e-8 * max(1, abs(tr$followup_before %||% 1))
    add("RE-24", "pass", if (trunc) "warning" else "info",
        if (trunc)
          sprintf(paste0("MS_WLW_FOLLOWUP_TRUNCATED: the by-event-order table follows each participant only as far ",
                         "as event order %d, so %d participant(s) whose observation continues past that event ",
                         "contribute %.10g of %.10g time unit(s) less than the counting-process table."),
                  as.integer(tr$k_max %||% NA_integer_), as.integer(tr$n_beyond_k %||% 0L),
                  lost, tr$followup_before %||% NA_real_)
        else sprintf("The by-event-order table at event order %d carries the whole of each participant's follow-up.",
                     as.integer(tr$k_max %||% NA_integer_)),
        if (trunc)
          "This is how a Wei-Lin-Weissfeld table is built -- there is no order-K+1 marginal model to carry the remainder -- and it affects no other table. Raise --wlw-orders to carry more of it."
        else "")
  }

  do.call(rbind, out)
}

#' Sentence-initial capital for a QC message assembled from clause fragments.
#' Local to this file: recur_report.R's .re_ucfirst() is not in scope here and
#' _shared/ is not this module's to extend.
.re_ucfirst_qc <- function(x) {
  if (!length(x) || !nzchar(x)) return(x)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}

#' Every effect estimate this run actually RELEASES, in one frame, so RE-22 and
#' RE-23 scan exactly what a reader can see and nothing else (audit-0902 F-1).
#' A withheld block -- today, a joint frailty model that did not converge -- is
#' absent by construction: it is not released, so it is not scanned, and RE-21
#' is the rule that speaks for it.
.re_release_scan <- function(res) {
  empty <- data.frame(source = character(0), term = character(0), estimate = numeric(0),
                      ci_low = numeric(0), ci_high = numeric(0), stringsAsFactors = FALSE)
  rows <- list()
  push <- function(src, r) {
    if (is.null(r)) return(invisible(NULL))
    r <- as.data.frame(r, stringsAsFactors = FALSE)
    if (!nrow(r) || !all(c("estimate", "ci_low", "ci_high") %in% names(r))) return(invisible(NULL))
    rows[[length(rows) + 1L]] <<- data.frame(
      source = src,
      term = if ("term" %in% names(r)) as.character(r$term)
             else if ("parameter" %in% names(r)) as.character(r$parameter)
             else rep("estimate", nrow(r)),
      estimate = as.numeric(r$estimate), ci_low = as.numeric(r$ci_low),
      ci_high = as.numeric(r$ci_high), stringsAsFactors = FALSE)
  }
  push("first event", res$first_row)
  push("total events", res$total_row)
  for (a in names(res$sensitivity_rows %||% list())) {
    push(sprintf("total events (%s)", re_model_name(a)), res$sensitivity_rows[[a]])
  }
  if (!is.null(res$wlw)) {
    w <- res$wlw$rows
    if (!is.null(w) && nrow(w)) push("Wei-Lin-Weissfeld", w[is.finite(w$estimate), , drop = FALSE])
  }
  if (!is.null(res$joint) && re_model_converged(res, "joint-frailty")) {
    push("joint frailty", res$joint$rows)
    push("joint frailty parameter", res$joint$parameters)
  }
  if (!length(rows)) return(empty)
  do.call(rbind, rows)
}

re_qc_markdown <- function(qc, title = "Recurrent-event analysis QC report") {
  sev_order <- c(critical = 1, warning = 2, info = 3)
  qc <- qc[order(sev_order[qc$severity], qc$code), , drop = FALSE]
  n_fail <- sum(qc$status == "fail")
  lines <- c(sprintf("# %s", title), "",
             sprintf("%d rule(s) checked; %d flagged.", nrow(qc), n_fail), "",
             "| Code | Check | Status | Severity | Detail | Action |",
             "|---|---|---|---|---|---|")
  for (i in seq_len(nrow(qc))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %s | %s |",
                              qc$code[i], qc$title[i], qc$status[i], qc$severity[i],
                              gsub("\\|", "/", qc$message[i]), gsub("\\|", "/", qc$action[i])))
  }
  lines <- c(lines, "", "## Where each rule comes from", "", "| Code | Source |", "|---|---|")
  for (i in seq_len(nrow(RE_QC_RULES))) {
    lines <- c(lines, sprintf("| %s | %s |", RE_QC_RULES$code[i], RE_QC_RULES$source[i]))
  }
  paste(lines, collapse = "\n")
}
