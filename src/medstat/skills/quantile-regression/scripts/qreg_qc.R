#!/usr/bin/env Rscript
# qreg_qc.R -- QR-01..QR-12 guardrails for the quantile-regression module.
#
# Admission rule: every rule below carries a source line. A rule nobody could
# point at a methods source or a stated module contract for is not here.
# Blocking rules stop the run unless --force is given (QR-01, QR-04, QR-12).
# QR-01 and QR-04 are decided before any model is fitted; QR-12 needs the
# fitted coefficients, so it stops the run after estimation and before any
# table, figure or draft is written.
# QR-09 and QR-11 refuse in the argument layer (typed MS_INVALID_PARAMETER and
# MS_SURVEY_INCOMPLETE); they are recorded here, pass or fail, so the QC
# report is a complete record.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

QR_QC_RULES <- data.frame(
  code = sprintf("QR-%02d", 1:12),
  title = c(
    "Every quantile level has enough observations in its tail (n >= 30 / min(tau, 1 - tau))",
    "The coefficient does not differ across the outcome distribution",
    "No single outcome value holds more than 20% of the observations",
    "The outcome takes at least 10 distinct values",
    "Complete-case exclusions disclosed with counts",
    "Labels cover every reader-facing variable",
    "Inference scope: standard-error method, bootstrap size and number of clusters",
    "Estimated quantile curves do not cross",
    "Covariate tiers are nested and declared",
    "The solver reported no non-uniqueness or degeneracy warning",
    "Survey / cluster declaration is complete",
    "The fitted solution is not a degenerate linear-programming vertex (exposure coefficient ~0 at every tau, or all-integer coefficients on a coarse integer outcome)"),
  severity = c("blocking", "warning", "warning", "blocking", "warning", "warning", "warning",
               "warning", "blocking", "warning", "blocking", "blocking"),
  source = c(
    "WP-N9 spec (rule of thumb: at least 30 observations beyond the quantile); Chernozhukov 2005 Ann Stat 33:806 (extremal quantile regression needs a growing tail count)",
    "Koenker and Bassett 1982 Econometrica 50:43 (equality of slopes across quantiles); WP-N9 spec; implemented as a bootstrap Wald test with common random numbers, see references/method-notes.md",
    "WP-N9 spec; Machado and Santos Silva 2005 JASA 100:1226 (quantiles with a discrete or zero-inflated outcome); Koenker 2005 ch. 2 (non-uniqueness of sample quantiles)",
    "Koenker 2005 ch. 2 (the check-function solution is not unique on a coarse outcome); Machado and Santos Silva 2005 JASA 100:1226",
    "suite convention (_shared/scripts/report_engine.R missing_data_statement)",
    "suite convention: no raw column name on a reader-facing surface (compare QR-like rule OR-07 in ordinal-regression)",
    "Hagemann 2017 JASA 112:446 (cluster-robust bootstrap, few clusters); Lumley and Scott 2017 Stat Sci 32:265 (weighted estimating equations are not a full design-based variance); WP-N9 spec",
    "Chernozhukov, Fernandez-Val and Galichon 2010 Econometrica 78:1093 (quantile curves fitted tau by tau can cross); Koenker 2005 sec. 2.5",
    "assoc-workflow convention (Model 2 must be a subset of Model 3); WP-N9 spec",
    "Koenker 2005 ch. 6 (computation; sample quantile regression can have a non-unique solution); quantreg documentation (rq.fit.br)",
    "WP-N9 spec: a design needs weights AND a PSU (strata alone cannot be bootstrapped); Hagemann 2017 JASA 112:446",
    "Koenker 2005 ch. 2 and 6 (the check-function minimiser is attained at a vertex of the LP; with an integer outcome and integer covariates that vertex can be exactly integer and the sample quantile is not unique); Machado and Santos Silva 2005 JASA 100:1226 (jittering a count outcome so that quantile regression is well posed)"),
  stringsAsFactors = FALSE)

.qr_qc_row <- function(code, triggered, status, message, action = "", blocking = FALSE) {
  r <- QR_QC_RULES[QR_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code, title = r$title[1], triggered = isTRUE(triggered), status = status,
             severity = r$severity[1], blocking = isTRUE(blocking), message = message,
             action = action, source = r$source[1], stringsAsFactors = FALSE)
}

# smallest n that satisfies the QR-01 rule for one quantile level
qr_min_n <- function(tau) as.integer(ceiling(round(30 / min(tau, 1 - tau), 6)))

# QR-12 constants: a coefficient this close to zero (or to an integer) is a
# numerical artefact of a vertex solution, not an estimate; "few" distinct
# values is the band just above the QR-04 refusal (fewer than 10).
QR_DEGEN_TOL <- 1e-8
QR_DEGEN_FEW_DISTINCT <- 20L

#' Look for an LP-vertex (degenerate) solution in one covariate tier.
#'
#' betas / ses: one named coefficient vector per quantile level (same order as
#' taus); exposure_cols: names of the exposure coefficient(s). Two signatures:
#'  (A) an exposure coefficient with |beta| < tol at EVERY fitted tau although
#'      its standard error is positive and finite;
#'  (B) an integer-valued outcome with few distinct values and, at some tau,
#'      every coefficient (intercept included) an exact integer.
#' A tier without a covariate is not examined: with one group indicator the
#' coefficient is a difference of sample quantiles of an integer outcome, which
#' is legitimately an integer or zero.
qr_degeneracy_tier <- function(betas, ses, exposure_cols, taus, y_integer, n_distinct, tol = QR_DEGEN_TOL) {
  B <- do.call(cbind, betas); S <- do.call(cbind, ses)
  rownames(B) <- names(betas[[1]]); rownames(S) <- names(ses[[1]])
  slopes <- setdiff(rownames(B), "(Intercept)")
  out <- list(examined = length(setdiff(slopes, exposure_cols)) > 0, zero_cols = character(0),
              integer_taus = numeric(0), exposure_zero = FALSE, integer_vertex = FALSE)
  if (!out$examined) return(out)
  for (cn in intersect(exposure_cols, rownames(B))) {
    se_ok <- all(is.finite(S[cn, ]) & S[cn, ] > 0)
    if (all(abs(B[cn, ]) < tol) && se_ok) out$zero_cols <- c(out$zero_cols, cn)
  }
  out$exposure_zero <- length(out$zero_cols) > 0
  if (isTRUE(y_integer) && n_distinct <= QR_DEGEN_FEW_DISTINCT) {
    is_int <- apply(B, 2, function(b) all(abs(b - round(b)) < tol))
    out$integer_taus <- taus[is_int]
    out$integer_vertex <- any(is_int)
  }
  out
}

#' Run the rules against the results object.
#'
#' stage "pre" evaluates what is known before any model is fitted (QR-01,
#' QR-03, QR-04, QR-09, QR-11); stage "all" evaluates every rule.
qr_run_qc <- function(res, stage = c("all", "pre")) {
  stage <- match.arg(stage)
  out <- list(); add <- function(...) out[[length(out) + 1]] <<- .qr_qc_row(...)
  force <- isTRUE(res$force)
  n <- res$n_complete

  # ---- QR-01 ---------------------------------------------------------------
  need <- vapply(res$taus, qr_min_n, integer(1))
  sparse <- res$taus[n < need]
  if (length(sparse)) {
    msg <- sprintf("%d analysed participants are too few for tau = %s (the rule needs at least %s, that is 30 / min(tau, 1 - tau)).",
                   n, paste(format(sparse, trim = TRUE), collapse = ", "),
                   paste(need[n < need], collapse = ", "))
    if (force) {
      add("QR-01", TRUE, "warn", paste(msg, "The run was forced."),
          "Treat the estimates at these quantile levels as unstable; the bootstrap interval will be unreliable in this thin tail.")
    } else {
      add("QR-01", TRUE, "fail", paste("Refused:", msg),
          "Drop the extreme quantile level(s) from --tau / --tau-grid, collect more data, or re-run with --force and report the limitation.",
          blocking = TRUE)
    }
  } else {
    add("QR-01", FALSE, "pass", sprintf(
      "Every quantile level (%s) has enough observations: n = %d against a required maximum of %d.",
      paste(format(res$taus, trim = TRUE), collapse = ", "), n, max(need)))
  }

  # ---- QR-03 ---------------------------------------------------------------
  tie <- res$ties
  if (isTRUE(tie$share > 0.20)) {
    add("QR-03", TRUE, "warn", sprintf(
      "%.1f%% of the analysed outcome values equal %s; a quantile level inside that mass is not uniquely determined and the quantile coefficients there are unstable.",
      100 * tie$share, format(tie$value, trim = TRUE, digits = 8)),
      "Consider a two-part model (a binary model for the probability of this value, then a quantile regression among the other observations), or restrict the quantile levels to those above the mass.")
  } else {
    add("QR-03", FALSE, "pass", sprintf("The most frequent outcome value holds %.1f%% of the observations (limit 20%%).", 100 * (tie$share %||% 0)))
  }

  # ---- QR-04 ---------------------------------------------------------------
  nd <- res$n_distinct
  if (nd < 10) {
    if (force) {
      add("QR-04", TRUE, "warn", sprintf("The outcome has only %d distinct values; the run was forced.", nd),
          "Quantile regression on a coarse outcome is ill-posed; consider ordinal-regression or a binary model.")
    } else {
      add("QR-04", TRUE, "fail", sprintf(
        "The outcome has only %d distinct values among the analysed participants. Refused: quantile regression needs a (nearly) continuous outcome.", nd),
        "Use the ordinal-regression module for a graded scale or assoc-workflow for a binary outcome, or re-run with --force.",
        blocking = TRUE)
    }
  } else {
    add("QR-04", FALSE, "pass", sprintf("The outcome takes %d distinct values.", nd))
  }

  # ---- QR-09 ---------------------------------------------------------------
  add("QR-09", FALSE, "pass", sprintf("Covariate tiers: %s.", res$tier_text %||% "Model 1 only"))

  # ---- QR-11 ---------------------------------------------------------------
  add("QR-11", FALSE, "pass", if (isTRUE(res$survey)) sprintf(
    "Survey declaration complete: sampling weight, primary sampling unit%s; the PSU is the bootstrap cluster.",
    if (isTRUE(res$has_strata)) " and strata" else "")
    else if (isTRUE(res$cluster_on)) "A cluster id was declared (--cluster); no sampling weights."
    else "No survey design and no cluster id were declared.")

  if (identical(stage, "pre")) return(do.call(rbind, out))

  # ---- QR-02 ---------------------------------------------------------------
  eq <- res$equality
  if (is.null(eq) || !isTRUE(eq$exposure$ok)) {
    add("QR-02", FALSE, "info", sprintf(
      "The equality of the exposure coefficient across quantile levels was not assessed (%s).",
      if (length(res$taus) < 2) "only one quantile level was fitted; use --tau-grid" else (eq$exposure$note %||% "the test could not be computed")),
      if (length(res$taus) < 2) "Fit a grid of quantile levels to see whether the median effect represents the whole distribution." else "")
  } else if (is.finite(eq$exposure$p_value) && eq$exposure$p_value < res$alpha) {
    add("QR-02", TRUE, "warn", sprintf(
      "The association differs across the outcome distribution; %s (equality of the exposure coefficient across tau: chi-square %.1f on %d df, P %s).",
      if (!isTRUE(res$has_median)) "a single quantile's effect does not describe it"
      else if (isTRUE(eq$understates)) "a single median effect understates it"
      else "a single median effect misrepresents it",
      eq$exposure$chi2, as.integer(eq$exposure$df), .qr_pfmt(eq$exposure$p_value)),
      "Report the coefficient at several quantile levels (the process plot), not only the median.")
  } else {
    add("QR-02", FALSE, "pass", sprintf(
      "No evidence that the exposure coefficient differs across quantile levels (chi-square %.1f on %d df, P %s).",
      eq$exposure$chi2, as.integer(eq$exposure$df), .qr_pfmt(eq$exposure$p_value)))
  }

  # ---- QR-05 ---------------------------------------------------------------
  nx <- res$n_input - res$n_complete
  add("QR-05", nx > 0, if (nx > 0) "warn" else "pass",
      sprintf("%d of %d participants were excluded for a missing outcome, exposure or covariate%s (complete-case analysis).",
              nx, res$n_input, if (isTRUE(res$survey)) " or a zero sampling weight" else ""),
      if (nx > 0) "The drafted Methods states the count. Consider whether the data are plausibly missing at random; see the missing-data module." else "")

  # ---- QR-06 ---------------------------------------------------------------
  ml <- res$missing_labels
  add("QR-06", length(ml) > 0, if (length(ml)) "warn" else "pass",
      if (length(ml)) sprintf("No label was supplied for: %s; a tidied column name was used.", paste(ml, collapse = ", "))
      else "Every reader-facing variable has a label.",
      if (length(ml)) "Pass --labels 'column=Reader-facing label;...' so that tables and prose never show a raw column name." else "")

  # ---- QR-07 ---------------------------------------------------------------
  issues <- character(0)
  if (identical(res$se, "boot") && res$n_boot < 200) {
    issues <- c(issues, sprintf("only %d bootstrap replicates were drawn (at least 200 are advisable; the default is 500)", res$n_boot))
  }
  if (isTRUE(res$survey) || isTRUE(res$cluster_on)) {
    if (is.finite(res$n_clusters) && res$n_clusters < 30) {
      issues <- c(issues, sprintf("only %d clusters were available to the cluster bootstrap (fewer than 30 makes its standard errors unreliable)", res$n_clusters))
    }
  }
  if (isTRUE(res$survey)) {
    issues <- c(issues, paste0("the survey route is a weighted estimator with a PSU-cluster bootstrap standard error; it is not a full design-based variance ",
                               "(strata, finite-population corrections and the design degrees of freedom are not used)"))
  }
  if (identical(res$se, "rank")) {
    issues <- c(issues, "rank-inversion intervals are asymmetric; the P value shown is the Wald P implied by the interval half-width")
  }
  se_name <- switch(res$se, boot = if (isTRUE(res$survey) || isTRUE(res$cluster_on)) "cluster bootstrap (Hagemann 2017)" else "xy-pairs bootstrap",
                    nid = "nid sandwich (Hall-Sheather bandwidth)", rank = "heteroskedasticity-robust rank inversion")
  if (length(issues)) {
    add("QR-07", TRUE, "warn", sprintf("Inference: %s. Caveat%s: %s.", se_name, if (length(issues) > 1) "s" else "",
                                       paste(issues, collapse = "; ")),
        if (isTRUE(res$survey)) "State in the manuscript that the weighted estimator with cluster-bootstrap SE was used instead of a design-based variance."
        else "Increase --n-boot, or use more clusters, before relying on the intervals.")
  } else {
    add("QR-07", FALSE, "pass", sprintf("Inference: %s%s.", se_name,
                                        if (identical(res$se, "boot")) sprintf(", %d replicates (seed %d)", res$n_boot, as.integer(res$seed)) else ""))
  }

  # ---- QR-08 ---------------------------------------------------------------
  cr <- res$crossing
  if (is.null(cr) || length(res$taus) < 2) {
    add("QR-08", FALSE, "info", "Quantile crossing was not assessed (only one quantile level was fitted).")
  } else if (cr$n_cross > 0) {
    add("QR-08", TRUE, "warn", sprintf(
      "The fitted quantile curves cross for %d of %d analysed rows (%.2f%%) between adjacent quantile levels; a conditional quantile cannot decrease as tau increases.",
      cr$n_cross, cr$n, 100 * cr$n_cross / cr$n),
      "Crossing signals a mis-specified or data-thin tail. Simplify the model, drop the extreme quantile levels, or rearrange the curves (Chernozhukov et al. 2010) before reading predictions across tau.")
  } else {
    add("QR-08", FALSE, "pass", sprintf("The fitted quantile curves do not cross for any of the %d analysed rows.", cr$n))
  }

  # ---- QR-10 ---------------------------------------------------------------
  sn <- res$solver_notes
  serious <- sn[!grepl("nonunique|non-unique", sn, ignore.case = TRUE)]
  benign <- setdiff(sn, serious)
  add("QR-10", length(serious) > 0, if (length(serious)) "warn" else if (length(benign)) "info" else "pass",
      if (length(serious)) sprintf("The solver reported: %s.", paste(serious, collapse = "; "))
      else if (length(benign)) "The solver noted that a sample quantile solution may be non-unique (routine when the model is nearly saturated by categorical predictors, or the outcome has ties); the estimates are one of several equally good solutions and are unaffected beyond that."
      else "No solver warning was raised.",
      if (length(serious)) "Inspect the model for a degenerate design (an empty cell, a near-constant predictor) before relying on the intervals." else "")

  # ---- QR-12 ---------------------------------------------------------------
  dg <- res$degeneracy
  hit <- Filter(function(z) isTRUE(z$exposure_zero) || isTRUE(z$integer_vertex), dg$tiers)
  if (length(hit)) {
    what <- vapply(names(hit), function(tn) {
      z <- hit[[tn]]; parts <- character(0)
      if (isTRUE(z$exposure_zero)) parts <- c(parts, sprintf(
        "the exposure coefficient is below %s in absolute value at every fitted tau (%s) although its standard error is positive",
        format(QR_DEGEN_TOL, scientific = TRUE), paste(format(res$taus, trim = TRUE), collapse = ", ")))
      if (isTRUE(z$integer_vertex)) parts <- c(parts, sprintf(
        "the outcome is integer-valued with only %d distinct values and every coefficient is an exact integer at tau = %s",
        dg$n_distinct, paste(format(z$integer_taus, trim = TRUE), collapse = ", ")))
      sprintf("%s: %s", sub("^model", "Model ", tn), paste(parts, collapse = "; and "))
    }, character(1))
    msg <- sprintf(paste0(
      "The quantile-regression solution for %s is a degenerate linear-programming vertex, not an estimate (%s). ",
      "On an integer-valued outcome the check-function minimiser sits at a vertex of the LP that can fit the data exactly, ",
      "driving the exposure coefficient to ~1e-15 while the bootstrap standard error stays positive, so the result would read as P ~ 1."),
      qr_label(res$labels, res$exposure), paste(what, collapse = " | "))
    act <- paste0("Jitter the outcome (dither: add U(0, 1) noise to the count, as in Machado and Santos Silva 2005, and refit over several jitter draws), ",
                  "or fit a count or ordinal model (ordinal-regression for a graded scale), or use assoc-workflow for the exposure-outcome association.")
    if (force) {
      add("QR-12", TRUE, "warn", paste(msg, "The run was forced."), act)
    } else {
      add("QR-12", TRUE, "fail", paste("Refused:", msg), paste(act, "Or re-run with --force and report the limitation."), blocking = TRUE)
    }
  } else {
    add("QR-12", FALSE, "pass", if (is.null(dg) || !length(dg$tiers)) "No covariate-adjusted tier was examined for a degenerate vertex solution."
        else "No degenerate vertex solution was detected: the exposure coefficient is not ~0 at every tau and no tau returns an all-integer coefficient vector on a coarse integer outcome.")
  }

  do.call(rbind, out)
}

.qr_pfmt <- function(p) if (!is.finite(p)) "NA" else if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)

qr_qc_blocking <- function(qc) any(qc$triggered & qc$blocking)

qr_qc_markdown <- function(qc) {
  lines <- c("# QC report: quantile-regression", "",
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
