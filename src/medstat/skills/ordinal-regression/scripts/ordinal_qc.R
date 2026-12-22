#!/usr/bin/env Rscript
# ordinal_qc.R -- OR-01..OR-11 guardrails for the ordinal-regression module.
#
# Admission rule: every rule below carries a source line. A rule nobody could
# point at a methods source or a stated module contract for is not here.
# Blocking rules stop the run unless --force is given (OR-01 is the only one).
# OR-04 and OR-11 refuse in the argument layer (typed MS_INVALID_PARAMETER); they
# are recorded here, pass or fail, so the QC report is a complete record.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

OR_QC_RULES <- data.frame(
  code = sprintf("OR-%02d", 1:11),
  title = c(
    "Outcome has at least three observed categories",
    "Every outcome category holds at least 10 observations",
    "Proportional odds holds for every covariate",
    "Outcome order declared by the investigator",
    "Two estimation engines agree",
    "Complete-case exclusions disclosed with counts",
    "Labels cover every reader-facing variable",
    "Multinomial effects are relative risk ratios, not odds ratios against all other categories",
    "Survey route: scope of the design-based diagnostics",
    "Predicted probabilities are conditional on fixed covariate values",
    "Covariate tiers are nested and declared"),
  severity = c("blocking", "warning", "warning", "blocking", "warning", "warning", "warning",
               "info", "warning", "info", "blocking"),
  source = c(
    "WP-N1 spec; two observed levels is the binary logistic model (assoc-workflow); Bath et al. 2007 Stroke 38:1911 (ordinal versus dichotomised functional outcomes); Altman and Royston 2006 BMJ 332:1080",
    "WP-N1 spec; thresholds for an empty or near-empty category are weakly identified (Agresti, Categorical Data Analysis 3e, ch. 8)",
    "Peterson and Harrell 1990 Appl Stat 39:205 (partial proportional odds); Brant 1990 Biometrics 46:1171; Christensen, ordinal::nominal_test",
    "McCullagh 1980 JRSS B 42:109 (the model presupposes an order); WP-N1 spec: the order is a scientific declaration",
    "WP-N1 spec: clm versus MASS::polr within 1e-4 on the log-odds; MS suite two-engine convention",
    "suite convention (_shared/scripts/report_engine.R missing_data_statement)",
    "suite convention: no raw column name on a reader-facing surface (compare SC-16 in self-controlled)",
    "Agresti, Categorical Data Analysis 3e, sec. 8.1 (baseline-category logit); WP-N1 spec",
    "Lumley, Complex Surveys 2010; survey::svyolr documentation; WP-N1 spec (multinomial under survey is not implemented)",
    "WP-N1 spec: predicted probabilities at Model 3 covariate means and reference levels, not marginal standardisation",
    "assoc-workflow convention (Model 2 must be a subset of Model 3); WP-N1 spec"),
  stringsAsFactors = FALSE)

# Rules OR-12..OR-15 (WP-M1) exist only for runs that ask for the matching
# option, so the default QC report keeps its 11 rows.
OR_QC_RULES_EXT <- data.frame(
  code = sprintf("OR-%02d", 12:15),
  title = c(
    "Bootstrap interval for the marginal probabilities: at least 90% of resamples converged",
    "Trend test: the log-linear score form is adequate, else level contrasts are primary",
    "Subgroup analyses: every stratum estimable, exploratory scope",
    "E-values: scale conversion and scope"),
  severity = c("warning", "warning", "warning", "info"),
  source = c(
    "WP-M1 spec (90% rule); Efron and Tibshirani 1993, An Introduction to the Bootstrap, ch. 13 (percentile interval); Muller and MacLehose 2014 Int J Epidemiol 43:962 (marginal standardisation)",
    "WP-M1 spec; Agresti, Categorical Data Analysis 3e, ch. 8 (score-based trend versus the saturated factor model)",
    "WP-M1 spec; Benjamini and Hochberg 1995 JRSS B 57:289; Sun et al. 2014 CMAJ 186:E201 (credibility of subgroup analyses)",
    "VanderWeele and Ding 2017 Ann Intern Med 167:268 (E-value; square-root conversion for a common outcome)"),
  stringsAsFactors = FALSE)

.or_qc_row <- function(code, triggered, status, message, action = "", blocking = FALSE, title = NULL) {
  r <- rbind(OR_QC_RULES, OR_QC_RULES_EXT)
  r <- r[r$code == code, , drop = FALSE]
  if (!is.null(title)) r$title <- title
  data.frame(code = code, title = r$title[1], triggered = isTRUE(triggered), status = status,
             severity = r$severity[1], blocking = isTRUE(blocking), message = message,
             action = action, source = r$source[1], stringsAsFactors = FALSE)
}

#' Run the rules against the results object.
#'
#' stage "pre" evaluates what is known before any model is fitted (OR-01,
#' OR-02, OR-04, OR-11); stage "all" evaluates every rule.
or_run_qc <- function(res, stage = c("all", "pre")) {
  stage <- match.arg(stage)
  out <- list(); add <- function(...) out[[length(out) + 1]] <<- .or_qc_row(...)
  force <- isTRUE(res$force)
  nominal <- identical(res$outcome_type, "nominal")
  cnt <- res$counts

  # ---- OR-01 ---------------------------------------------------------------
  n_lv <- sum(cnt > 0)
  if (n_lv < 3) {
    if (force) {
      add("OR-01", TRUE, "warn", sprintf(
        "The outcome has only %d observed categor%s among the analysed participants; the run was forced.",
        n_lv, if (n_lv == 1) "y" else "ies"),
        "A two-category outcome is a binary logistic regression; the ordinal and multinomial machinery adds nothing.")
    } else {
      add("OR-01", TRUE, "fail", sprintf(
        "The outcome has only %d observed categor%s among the analysed participants. Refused: this is a binary (or constant) outcome, not an ordinal or multinomial one.",
        n_lv, if (n_lv == 1) "y" else "ies"),
        "Use the assoc-workflow module with --model logistic, or re-run with --force to fit the two-category model here.",
        blocking = TRUE)
    }
  } else {
    add("OR-01", FALSE, "pass", sprintf("%d outcome categories are observed.", n_lv))
  }

  # ---- OR-02 ---------------------------------------------------------------
  small <- names(cnt)[cnt < 10]
  if (length(small)) {
    add("OR-02", TRUE, "warn", sprintf(
      "Category%s with fewer than 10 observations: %s (n = %s). Sparse categories make the thresholds%s unstable.",
      if (length(small) > 1) "ies" else "y", paste(small, collapse = ", "),
      paste(as.integer(cnt[small]), collapse = ", "),
      if (nominal) " and the relative risk ratios" else ""),
      "Consider collapsing adjacent categories on substantive grounds. This module never collapses automatically.")
  } else {
    add("OR-02", FALSE, "pass", "Every outcome category holds at least 10 observations.")
  }

  # ---- OR-04 ---------------------------------------------------------------
  if (nominal) {
    add("OR-04", FALSE, "pass", sprintf("Nominal outcome; reference category '%s' (%s).",
                                        res$ref_level, res$ref_rule))
  } else {
    unused <- res$unused_levels
    add("OR-04", length(unused) > 0, if (length(unused)) "warn" else "pass",
        sprintf("Outcome order declared as %s%s.", paste(res$levels_declared %||% res$levels, collapse = " < "),
                if (length(unused)) sprintf("; declared level(s) with no observations were dropped: %s",
                                            paste(unused, collapse = ", ")) else ""),
        if (length(unused)) "Check that the empty level is genuinely absent rather than mistyped." else "")
  }

  # ---- OR-11 ---------------------------------------------------------------
  add("OR-11", FALSE, "pass", sprintf("Covariate tiers: %s.", res$tier_text %||% "Model 1 only"))

  if (identical(stage, "pre")) return(do.call(rbind, out))

  # ---- OR-03 ---------------------------------------------------------------
  po <- res$po
  if (nominal) {
    add("OR-03", FALSE, "pass", "Not applicable to a nominal outcome.")
  } else if (is.null(po) || (!isTRUE(po$lrt$ok) && !isTRUE(po$brant$ok))) {
    add("OR-03", TRUE, "warn", sprintf(
      "The proportional odds assumption could not be assessed (%s).",
      po$not_assessed_reason %||% "no test was available"),
      "Do not interpret the common odds ratio as established; install the ordinal and brant packages or fit a multinomial model as a check.")
  } else if (length(res$flagged_ids)) {
    fitted <- isTRUE(res$ppo$ok)
    add("OR-03", TRUE, "warn", sprintf(
      "Proportional odds is rejected (P < %s) for: %s. %s",
      format(res$alpha, scientific = FALSE), paste(res$flagged_labels, collapse = ", "),
      if (fitted) "The threshold-specific estimates are reported alongside; the common odds ratio is shown as well, never in its place."
      else sprintf("The threshold-specific model could not be fitted (%s); the common odds ratio is shown with this caveat.",
                   res$ppo$note %||% "no reason recorded")),
      "Report the threshold-specific odds ratios for these covariates next to the common odds ratio, and say which one answers the question.")
  } else {
    add("OR-03", FALSE, "pass", sprintf(
      "No covariate rejects proportional odds at P < %s.", format(res$alpha, scientific = FALSE)))
  }

  # ---- OR-05 ---------------------------------------------------------------
  ec <- res$engine_check
  if (nominal || is.null(ec)) {
    add("OR-05", FALSE, "pass", if (nominal) "Single engine (nnet::multinom)." else
      sprintf("No second engine was available (%s).", res$check_reason %||% "not applicable"))
  } else if (is.finite(ec$max_abs) && ec$max_abs <= ec$tol) {
    add("OR-05", FALSE, "pass", sprintf(
      "%s and %s agree: largest absolute difference in the log odds ratios %.2g (tolerance %.0e).",
      ec$primary, ec$second, ec$max_abs, ec$tol))
  } else {
    add("OR-05", TRUE, "warn", sprintf(
      "%s and %s differ by %.3g on the log odds scale (tolerance %.0e).", ec$primary, ec$second,
      ec$max_abs, ec$tol),
      "Inspect convergence; a difference this size usually means a nearly separated or sparse category.")
  }

  # ---- OR-06 ---------------------------------------------------------------
  nx <- res$n_input - res$n_complete
  add("OR-06", nx > 0, if (nx > 0) "warn" else "pass",
      sprintf("%d of %d participants were excluded for a missing outcome, exposure or covariate (complete-case analysis).",
              nx, res$n_input),
      if (nx > 0) "The drafted Methods states the count. Consider whether the data are plausibly missing at random; see the missing-data module." else "")

  # ---- OR-07 ---------------------------------------------------------------
  ml <- res$missing_labels
  add("OR-07", length(ml) > 0, if (length(ml)) "warn" else "pass",
      if (length(ml)) sprintf("No label was supplied for: %s; a tidied column name was used.", paste(ml, collapse = ", "))
      else "Every reader-facing variable has a label.",
      if (length(ml)) "Pass --labels 'column=Reader-facing label;...' so that tables and prose never show a raw column name." else "")

  # ---- OR-08 ---------------------------------------------------------------
  add("OR-08", FALSE, if (nominal) "info" else "pass",
      if (nominal) "The drafted Methods states that the effects are relative risk ratios against the reference category, not odds ratios against all other categories."
      else "Not applicable to an ordinal outcome.")

  # ---- OR-09 ---------------------------------------------------------------
  if (isTRUE(res$survey)) {
    add("OR-09", TRUE, "warn", paste0(
      "Design-based proportional odds model (survey::svyolr) with design degrees of freedom. The likelihood-ratio ",
      "test of nominal effects is not design-valid and is shown as a screening result on the unweighted data; ",
      "where it flags a covariate, the threshold-specific odds ratios come from design-based quasi-binomial models, one per cumulative split."),
      "Multinomial models under a complex survey design are not implemented in this module.")
  } else {
    add("OR-09", FALSE, "pass", "No complex survey design was declared.")
  }

  # ---- OR-10 ---------------------------------------------------------------
  marginal <- identical(res$pred$standardize, "marginal")
  if (marginal) {
    add("OR-10", FALSE, "info", paste0(
      "Predicted probabilities are marginally standardised: every analysed participant's exposure was set to each stated ",
      "value in turn, the model's category probabilities were predicted at the participant's own covariate values and ",
      "averaged over the analysed participants", if (isTRUE(res$survey)) " (weighted by the survey weights)" else "", "."),
      title = "Predicted probabilities are marginally standardised over the analysis rows")
  } else {
    add("OR-10", FALSE, "info", paste0(
      "Predicted probabilities are for the stated exposure values with every other covariate at its mean (continuous) ",
      "or reference level (categorical); they are conditional predictions, not marginally standardised ones."))
  }

  # ---- OR-12 (marginal bootstrap) ------------------------------------------
  if (marginal && identical(res$pred$method, "bootstrap")) {
    nb <- res$pred$n_boot; ok <- res$pred$n_boot_ok
    if (isTRUE(res$pred$ci_refused)) {
      add("OR-12", TRUE, "warn", sprintf(
        "Only %d of %d bootstrap resamples converged (%.1f%%, below the 90%% floor). The interval is REFUSED; the point estimates are reported without one.",
        ok, nb, 100 * ok / nb),
        "Check for sparse outcome categories or sparse covariate levels; collapse them on substantive grounds or simplify the model, then re-run.")
    } else {
      add("OR-12", FALSE, "pass", sprintf("%d of %d bootstrap resamples converged (%.1f%%).", ok, nb, 100 * ok / nb))
    }
  }

  # ---- OR-13 (trend test) ---------------------------------------------------
  if (!is.null(res$trend)) {
    tt <- res$trend[res$trend$tier == res$primary, , drop = FALSE][1, ]
    if (is.finite(tt$lrt_departure_p) && tt$lrt_departure_p < res$alpha) {
      add("OR-13", TRUE, "warn", sprintf(
        "The likelihood-ratio test rejects a log-linear trend in %s (chi-square %.1f on %d df, %s). The level contrasts are the primary result; the per-level ratio is a summary only.",
        sub("^model", "Model ", res$primary), tt$lrt_departure_chisq, as.integer(tt$lrt_departure_df), fmt_p(tt$lrt_departure_p, style = "full")),
        "Report the level contrasts as the main estimates and say the per-level ratio is an average summary.")
    } else {
      add("OR-13", FALSE, "pass", sprintf(
        "No clear departure from a log-linear trend in %s (chi-square %.1f on %d df, %s).",
        sub("^model", "Model ", res$primary), tt$lrt_departure_chisq, as.integer(tt$lrt_departure_df), fmt_p(tt$lrt_departure_p, style = "full")))
    }
  }

  # ---- OR-14 (subgroups) ----------------------------------------------------
  if (!is.null(res$subgroups)) {
    sg <- res$subgroups
    bad <- unique(sg$strata[!is.na(sg$strata$note), c("subgroup", "level", "note"), drop = FALSE])
    ibad <- sg$interaction[!is.na(sg$interaction$note), , drop = FALSE]
    if (nrow(bad) || nrow(ibad)) {
      msg <- c(if (nrow(bad)) sprintf("stratum %s = %s: %s", bad$subgroup, bad$level, bad$note),
               if (nrow(ibad)) sprintf("interaction test for %s: %s", ibad$subgroup, ibad$note))
      add("OR-14", TRUE, "warn", paste0("Not every subgroup estimate is clean. ", paste(msg, collapse = "; "), "."),
          "Treat a stratum flagged here as not estimable or unstable; the interaction P values are exploratory and Benjamini-Hochberg adjusted across the subgroup variables.")
    } else {
      add("OR-14", FALSE, "pass", sprintf(
        "Every stratum of the %d subgroup variable(s) was estimated; interaction P values are likelihood-ratio tests, Benjamini-Hochberg adjusted across the subgroup variables, and exploratory.",
        nrow(sg$interaction)))
    }
  }

  # ---- OR-15 (E-values) -----------------------------------------------------
  if (!is.null(res$evalues)) {
    add("OR-15", FALSE, "info", paste0(
      if (isTRUE(res$evalue_rare)) "Each odds ratio was used as an approximate risk ratio (outcome declared rare). "
      else "Each odds ratio was converted to an approximate risk ratio by the square root (outcome declared not rare). ",
      "E-values were computed with ", res$evalue_engine, " for the primary-model exposure contrasts only; ",
      if (identical(res$outcome_type, "ordinal")) "for a proportional odds ratio the conversion is a heuristic extension of the binary-outcome result. "
      else "for a relative risk ratio the conversion treats the contrast as that of a binary outcome between the two categories. ",
      "An E-value is a sensitivity statement about unmeasured confounding, not a test."))
  }

  do.call(rbind, out)
}

or_qc_blocking <- function(qc) any(qc$triggered & qc$blocking)

or_qc_markdown <- function(qc) {
  lines <- c("# QC report: ordinal-regression", "",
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
