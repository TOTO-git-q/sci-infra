#!/usr/bin/env Rscript
# dtameta_qc.R -- DM-01..DM-10 guardrails for the dta-meta module.
#
# Admission rule: every rule below carries a source line. A rule nobody could
# point at a methods source or a stated module contract for is not here.
# DM-01 is the only blocking rule; it stops the run unless --force is given
# (recorded as a warning in the QC report). Everything else warns or informs.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 1).

DM_QC_RULES <- data.frame(
  code = sprintf("DM-%02d", 1:10),
  title = c(
    "At least four studies contribute to the bivariate model",
    "Threshold effect across studies (Spearman, logit sensitivity vs logit false-positive rate)",
    "Zero cells in the 2 x 2 counts",
    "Meta-regression covariate with fewer than ten studies",
    "Two estimation engines agree on the pooled logit sensitivity and specificity",
    "Bivariate fit is regular (converged, no boundary estimate)",
    "Heterogeneity is described by variance components and the prediction region, not by I-squared",
    "Study names are unique and the covariate is labelled",
    "Meta-regression covariate is observed for every study",
    "SROC curve scope: observed range of false-positive rates only"),
  severity = c("blocking", "warning", "warning", "warning", "warning", "warning", "info", "warning", "warning", "info"),
  source = c(
    "WP-N12 spec; Cochrane Handbook for DTA Reviews ch. 10 (Deeks et al.); Reitsma 2005 J Clin Epidemiol 58:982 (five or fewer studies give an unstable correlation)",
    "WP-N12 spec (|rho| > 0.6); Deville et al. 2002 BMC Med Res Methodol 2:9; Cochrane Handbook for DTA Reviews ch. 10 (a threshold effect makes the SROC curve, not a single summary point, the summary)",
    "WP-N12 spec; Chu and Cole 2006 J Clin Epidemiol 59:1331 (the exact binomial likelihood needs no correction); Cochrane Handbook for DTA Reviews ch. 10 (0.5 added to a study with a zero cell for display)",
    "WP-N12 spec; Cochrane Handbook for DTA Reviews ch. 10 (about ten studies per covariate); Higgins and Thompson 2004 Stat Med 23:1663 (spurious findings from meta-regression)",
    "WP-N12 spec: mada::reitsma() against the lme4::glmer() exact binomial GLMM within 0.05 on the logit scale; MS suite two-engine convention",
    "lme4 convergence and singularity documentation (isSingular); Bates et al. 2015 J Stat Softw 67(1) (parsimonious mixed models)",
    "WP-N12 spec; Zhou and Dendukuri 2014 Stat Med 33 (I-squared is not appropriate for DTA); Cochrane Handbook for DTA Reviews ch. 10 (report the prediction region)",
    "suite convention: no raw column name on a reader-facing surface (compare OR-07 in ordinal-regression)",
    "suite convention: complete-case disclosure (compare OR-06 in ordinal-regression); WP-N12 spec (covariate added to both equations)",
    "Harbord et al. 2007 Biostatistics 8:239 (the HSROC curve is not extrapolated beyond the data); Cochrane Handbook for DTA Reviews ch. 10"),
  stringsAsFactors = FALSE)

.dm_qc_row <- function(code, triggered, status, message, action = "", blocking = FALSE) {
  r <- DM_QC_RULES[DM_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code, title = r$title[1], triggered = isTRUE(triggered), status = status,
             severity = r$severity[1], blocking = isTRUE(blocking), message = message,
             action = action, source = r$source[1], stringsAsFactors = FALSE)
}

#' Run the rules against the results object.
#'
#' stage "pre" evaluates what is known before any model is fitted (DM-01, DM-03,
#' DM-04, DM-07, DM-08, DM-09); stage "all" evaluates every rule.
dm_run_qc <- function(res, stage = c("all", "pre")) {
  stage <- match.arg(stage)
  out <- list(); add <- function(...) out[[length(out) + 1]] <<- .dm_qc_row(...)
  force <- isTRUE(res$force)
  K <- res$n_studies
  d <- res$data

  # ---- DM-01 ---------------------------------------------------------------
  if (K < 4) {
    if (force) {
      add("DM-01", TRUE, "warn", sprintf(
        "Only %d studies; the run was forced. With so few studies the between-study correlation and the prediction region are not estimable in any meaningful sense.", K),
        "Report the pooled estimates as exploratory, or use meta-engine for a univariate summary of each measure.")
    } else {
      add("DM-01", TRUE, "fail", sprintf(
        "Only %d studies (fewer than 4). Refused: a bivariate model with a free between-study correlation is not estimable from so few studies.", K),
        "Pool sensitivity and specificity separately in meta-engine, or re-run with --force to fit the bivariate model anyway.",
        blocking = TRUE)
    }
  } else {
    add("DM-01", FALSE, "pass", sprintf("%d studies contribute to the model.", K))
  }

  # ---- DM-03 ---------------------------------------------------------------
  zc <- d$study[d$zero_cell]
  add("DM-03", length(zc) > 0, if (length(zc)) "warn" else "pass",
      if (length(zc)) sprintf(
        "%d stud%s with a zero cell: %s. For the per-study display (forest plot, study table, threshold check) 0.5 is added to all four cells of these studies. The glmer fit uses the exact counts and never receives a continuity correction%s.",
        length(zc), if (length(zc) == 1) "y" else "ies", paste(utils::head(zc, 6), collapse = ", "),
        if (identical(res$engine_primary, "mada")) "; the mada engine adds 0.5 to those studies internally (correction.control = 'single'), which is part of its normal approximation"
        else "") else "No study has a zero cell.",
      if (length(zc)) "State in the Methods that the correction applies to the display only; consider the glmer estimates as the reference when several studies have zero cells." else "")

  # ---- DM-04 ---------------------------------------------------------------
  if (!is.null(res$covariate)) {
    small_grp <- res$cov_groups[res$cov_groups < 3]
    add("DM-04", res$n_metareg < 10 || length(small_grp) > 0, if (res$n_metareg < 10 || length(small_grp) > 0) "warn" else "pass",
        sprintf("Meta-regression on '%s' rests on %d stud%s (%s)%s.", dm_label(res$labels, res$covariate), res$n_metareg,
                if (res$n_metareg == 1) "y" else "ies",
                paste(sprintf("%s: %d", names(res$cov_groups), res$cov_groups), collapse = "; "),
                if (res$n_metareg < 10) ", fewer than ten; the covariate effect is exploratory, with low power and a risk of spurious findings"
                else if (length(small_grp)) ", and one group has fewer than three studies" else ""),
        if (res$n_metareg < 10 || length(small_grp) > 0) "Describe the meta-regression as hypothesis-generating; do not draw subgroup conclusions from it." else "")
  } else {
    add("DM-04", FALSE, "pass", "No meta-regression covariate was requested.")
  }

  # ---- DM-07 ---------------------------------------------------------------
  add("DM-07", FALSE, "info", paste0(
    "I-squared is not reported: it presumes one effect size with a within-study variance independent of the parameter, which a pair of correlated proportions violates ",
    "(and the diagnostic threshold itself produces heterogeneity). Heterogeneity is described by the between-study variances and correlation and by the 95% prediction region."))

  # ---- DM-08 ---------------------------------------------------------------
  nm_issue <- length(res$duplicated_names) > 0
  lab_issue <- !is.null(res$covariate) && !(res$covariate %in% names(res$labels))
  add("DM-08", nm_issue || lab_issue, if (nm_issue || lab_issue) "warn" else "pass",
      paste(c(if (nm_issue) sprintf("Duplicated study name(s) made unique with a numeric suffix: %s.", paste(res$duplicated_names, collapse = ", ")),
              if (lab_issue) sprintf("No label was supplied for the covariate '%s'; a tidied column name was used.", res$covariate),
              if (!nm_issue && !lab_issue) "Study names are unique and every reader-facing variable has a label."), collapse = " "),
      if (nm_issue || lab_issue) "Give every study a unique name; pass --labels 'column=Reader-facing label;...' so that tables and prose never show a raw column name." else "")

  # ---- DM-09 ---------------------------------------------------------------
  if (!is.null(res$covariate)) {
    nd <- res$n_covariate_missing
    add("DM-09", nd > 0, if (nd > 0) "warn" else "pass",
        if (nd > 0) sprintf("%d of %d studies have no value for the covariate and were left out of the meta-regression only (they remain in the main pooled model).", nd, K)
        else "The covariate is observed for every study.",
        if (nd > 0) "The drafted Methods states the count." else "")
  } else {
    add("DM-09", FALSE, "pass", "No meta-regression covariate was requested.")
  }

  if (identical(stage, "pre")) return(do.call(rbind, out))

  # ---- DM-02 ---------------------------------------------------------------
  th <- res$threshold
  if (!is.finite(th$rho)) {
    add("DM-02", FALSE, "pass", "The Spearman correlation could not be computed (too few distinct values).")
  } else if (isTRUE(th$flagged)) {
    add("DM-02", TRUE, "warn", sprintf(
      "Spearman rho = %.2f (P = %s, %d studies) between logit sensitivity and logit false-positive rate; |rho| exceeds %.1f. %s",
      th$rho, formatC(th$p, format = "g", digits = 2), th$n, th$cutoff,
      if (th$rho > 0) "This is the threshold-effect pattern: studies that call more participants positive gain sensitivity and lose specificity, so one summary point misrepresents the test."
      else "A strong NEGATIVE rank correlation is not the threshold pattern (it points to a data or definition problem, for example mixed index tests); check the extraction."),
      if (th$rho > 0) "Report the SROC curve as the primary summary; present the summary point as secondary and only for a stated threshold range."
      else "Check that every study evaluates the same index test and target condition.")
  } else {
    add("DM-02", FALSE, "pass", sprintf("Spearman rho = %.2f (P = %s, %d studies); |rho| does not exceed %.1f.", th$rho,
                                        formatC(th$p, format = "g", digits = 2), th$n, th$cutoff))
  }

  # ---- DM-05 ---------------------------------------------------------------
  ec <- res$engine_check
  if (is.null(ec)) {
    add("DM-05", FALSE, "pass", sprintf("Single engine (%s); no second engine was available to cross-check (%s).", res$engine_primary,
                                        res$check_reason %||% "not applicable"))
  } else if (is.finite(ec$max_abs) && ec$max_abs <= ec$tol) {
    add("DM-05", FALSE, "pass", sprintf(
      "%s and %s agree: largest absolute difference in the pooled logit sensitivity and specificity %.3f (tolerance %.2f).",
      ec$primary, ec$second, ec$max_abs, ec$tol))
  } else {
    add("DM-05", TRUE, "warn", sprintf(
      "%s and %s differ by %.3f on the pooled logit scale (tolerance %.2f).", ec$primary, ec$second, ec$max_abs, ec$tol),
      "A difference this size usually means sparse data, extreme sensitivity or specificity, or a boundary fit. The exact binomial (glmer) estimates are the more defensible; report both and say which is primary.")
  }

  # ---- DM-06 ---------------------------------------------------------------
  pf <- res$fit_primary
  rho_edge <- is.finite(res$pooled$rho) && abs(res$pooled$rho) > 0.99
  issues <- c(if (!isTRUE(pf$converged)) "the optimiser reported a convergence problem",
              if (isTRUE(pf$singular) || rho_edge) "a variance component or the correlation sits on its boundary (singular fit)")
  add("DM-06", length(issues) > 0, if (length(issues)) "warn" else "pass",
      if (length(issues)) sprintf("Primary fit (%s): %s.%s", pf$engine, paste(issues, collapse = "; "),
                                  if (length(pf$warnings)) paste0(" Messages: ", paste(utils::head(pf$warnings, 2), collapse = " | ")) else "")
      else sprintf("The %s fit converged and no variance component or correlation is on its boundary.", pf$engine),
      if (length(issues)) "The prediction region and the SROC curve are unreliable when the fit is singular; consider a simpler model (common correlation, fixed specificity) only with a statistician, and say so." else "")

  # ---- DM-10 ---------------------------------------------------------------
  if (is.null(res$curve)) {
    add("DM-10", TRUE, "warn", "The HSROC curve could not be drawn: a between-study variance is estimated at (almost) zero, so the slope of the curve is undefined.",
        "Report the summary point with its confidence and prediction regions only.")
  } else {
    add("DM-10", FALSE, "info", sprintf(
      "The HSROC curve is drawn only over the observed false-positive rates (%.2f to %.2f); the area under it is not reported because it depends on extrapolation to the unobserved corners of ROC space.",
      res$fpr_range[1], res$fpr_range[2]))
  }

  out <- do.call(rbind, out)
  out[order(out$code), , drop = FALSE]
}

dm_qc_blocking <- function(qc) any(qc$triggered & qc$blocking)

dm_qc_markdown <- function(qc) {
  lines <- c("# QC report: dta-meta", "",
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
