#!/usr/bin/env Rscript
# corrstruct_qc.R -- CS-01..CS-17 guardrails for the corr-structure module.
#
# Admission rule: every rule below carries a source line. A rule nobody could
# point at a methods source or a stated module contract for is not here.
# CS-03 is the only blocking rule and it blocks only when --efa was requested
# (the WP-N11 spec); --force overrides it and the override is recorded. The
# argument layer refuses the unusable inputs (fewer than three items, a
# constant item, a non-numeric item) before any rule runs.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

CS_QC_RULES <- data.frame(
  code = sprintf("CS-%02d", 1:17),
  title = c(
    "Every item correlates with the rest of the scale (corrected item-total r >= 0.30)",
    "Alpha is not so high that items are redundant (alpha <= 0.95)",
    "Sampling adequacy: KMO >= 0.50 before an exploratory factor analysis",
    "Listwise deletion discards no more than 10% of the rows",
    "No unreversed negatively keyed item",
    "Bartlett's test rejects an identity correlation matrix",
    "The correlation matrix is positive definite",
    "Items have enough response categories for Pearson correlations",
    "Sample size is adequate for the number of items",
    "No improper (Heywood) factor solution",
    "Survey route: intervals are not design-based",
    "The item set is unidimensional when a single alpha is reported",
    "No near-duplicate items (|r| >= 0.95)",
    "Two alpha engines agree",
    "Labels cover every reader-facing item",
    "Reversal rule disclosed",
    "Every requested estimate was produced"),
  severity = c("warning", "warning", "blocking", "warning", "warning", "warning", "warning", "warning",
               "warning", "warning", "warning", "warning", "warning", "warning", "warning", "info", "warning"),
  source = c(
    "WP-N11 spec; Nunnally and Bernstein, Psychometric Theory 3e (1994): items with corrected item-total correlation below about 0.30 add little to a scale",
    "WP-N11 spec; Streiner 2003 J Pers Assess 80:99 (very high alpha signals redundant items, not a better scale)",
    "WP-N11 spec; Kaiser 1974 Psychometrika 39:31 and Kaiser and Rice 1974 Educ Psychol Meas 34:111 (KMO below 0.5 is unacceptable for factor analysis)",
    "WP-N11 spec; listwise deletion is unbiased only under missingness completely at random (Little and Rubin, Statistical Analysis with Missing Data 3e, 2019)",
    "Streiner 2003 J Pers Assess 80:99; psych::alpha documentation (negative item-total correlation: probable reverse-keyed item); WP-N11 spec: never auto-reverse",
    "Bartlett 1954 J R Stat Soc B 16:296; Tabachnick and Fidell, Using Multivariate Statistics 7e (2019) ch. 13",
    "Wothke 1993 in Bollen and Long (eds), Testing Structural Equation Models (non-positive-definite matrices); psych::cor.smooth documentation",
    "Flora and Curran 2004 Psychol Methods 9:466; Zumbo, Gadermann and Zeisser 2007 J Mod Appl Stat Methods 6:21 (ordinal alpha)",
    "MacCallum, Widaman, Zhang and Hong 1999 Psychol Methods 4:84 (sample size depends on communalities; small n and low n:p are risky); Comrey and Lee, A First Course in Factor Analysis 2e (1992)",
    "Bollen 1989, Structural Equations with Latent Variables (improper solutions); psych::fa Heywood warnings",
    "WP-N11 spec (design-based point estimates only); Lumley, Complex Surveys (2010)",
    "Cortina 1993 J Appl Psychol 78:98; Sijtsma 2009 Psychometrika 74:107 (alpha is not a measure of unidimensionality); McDonald, Test Theory (1999)",
    "Tabachnick and Fidell, Using Multivariate Statistics 7e (2019) ch. 4 (multicollinearity and singularity); the precision matrix behind the partial correlations is unstable at |r| near 1",
    "suite two-engine convention (compare OR-05 in ordinal-regression): psych::alpha versus covariance formulas coded in this module",
    "suite convention: no raw column name on a reader-facing surface (compare OR-07 in ordinal-regression)",
    "WP-N11 spec: document the (max + min) - x rule used for --reverse-items",
    "suite convention: a component that could not be computed is stated, never silently dropped"),
  stringsAsFactors = FALSE)

.cs_qc_row <- function(code, triggered, status, message, action = "", blocking = FALSE) {
  r <- CS_QC_RULES[CS_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code, title = r$title[1], triggered = isTRUE(triggered), status = status,
             severity = r$severity[1], blocking = isTRUE(blocking), message = message,
             action = action, source = r$source[1], stringsAsFactors = FALSE)
}

.cs_lab_list <- function(res, idx) {
  paste(sprintf("%s", vapply(res$items[idx], cs_label, character(1), labels = res$labels)), collapse = ", ")
}

#' Run the rules against the results object.
#'
#' stage "pre" evaluates what is known before the estimation blocks run
#' (CS-03, CS-04, CS-08, CS-09, CS-13, CS-16); stage "all" evaluates every rule.
cs_run_qc <- function(res, stage = c("all", "pre")) {
  stage <- match.arg(stage)
  out <- list(); add <- function(...) out[[length(out) + 1]] <<- .cs_qc_row(...)
  force <- isTRUE(res$force)
  p <- length(res$items)
  R <- res$mat$R

  # ---- CS-03 -----------------------------------------------------------------
  fa <- res$fact
  if (is.null(fa) || !isTRUE(fa$ok)) {
    add("CS-03", FALSE, "pass", "Not assessed: the structure route was not requested, or KMO could not be computed.")
  } else if (is.finite(fa$kmo) && fa$kmo < 0.5) {
    if (isTRUE(res$efa) && !force) {
      add("CS-03", TRUE, "fail", sprintf(
        "Overall KMO is %.2f (below 0.50). Refused: an exploratory factor analysis of a correlation matrix this sparse is not interpretable.", fa$kmo),
        "Drop items with the lowest per-item MSA (see the factorability table), or re-run with --force and report the KMO value next to the factors.",
        blocking = TRUE)
    } else if (isTRUE(res$efa)) {
      add("CS-03", TRUE, "warn", sprintf("Overall KMO is %.2f (below 0.50); the run was forced.", fa$kmo),
          "Report the KMO value next to the factor solution and treat it as exploratory only.")
    } else {
      add("CS-03", TRUE, "warn", sprintf(
        "Overall KMO is %.2f (below 0.50). No factor analysis was requested, so the run was not blocked; the component and common-axis results are descriptive only.", fa$kmo),
        "Do not read the components as latent factors.")
    }
  } else {
    add("CS-03", FALSE, "pass", sprintf("Overall KMO is %.2f.", fa$kmo))
  }

  # ---- CS-04 -----------------------------------------------------------------
  if (identical(res$missing, "listwise")) {
    pct <- 100 * (res$n_input - res$n_used) / res$n_input
    if (pct > 10) {
      add("CS-04", TRUE, "warn", sprintf(
        "Listwise deletion removed %d of %d rows (%.1f%%), more than 10%%.", res$n_input - res$n_used, res$n_input, pct),
        "Consider --missing pairwise as a sensitivity analysis, or build imputations with the missing-data module first.")
    } else {
      add("CS-04", FALSE, "pass", sprintf("Listwise deletion removed %d of %d rows (%.1f%%).", res$n_input - res$n_used, res$n_input, pct))
    }
  } else {
    add("CS-04", FALSE, "pass", sprintf("Pairwise deletion: the number of observations per pair ranged from %d to %d.",
                                        as.integer(min(res$mat$N)), as.integer(max(res$mat$N))))
  }

  # ---- CS-08 -----------------------------------------------------------------
  few <- which(res$prep$distinct <= 5)
  if (length(few) && identical(res$method, "pearson")) {
    add("CS-08", TRUE, "warn", sprintf(
      "%d item(s) have five or fewer distinct values (%s); Pearson correlations and alpha treat them as continuous and understate the associations of coarse ordinal items.",
      length(few), .cs_lab_list(res, few)),
      "Report the result as Pearson-based, and consider Spearman correlations (--method spearman) or ordinal (polychoric-based) alpha and omega outside this module as a sensitivity analysis.")
  } else {
    add("CS-08", FALSE, "pass", if (length(few)) "Items with few categories were analysed with Spearman correlations." else "Every item has at least six distinct values.")
  }

  # ---- CS-09 -----------------------------------------------------------------
  n_eff <- res$mat$n_fit
  if (n_eff < 100 || n_eff < 5 * p) {
    add("CS-09", TRUE, "warn", sprintf(
      "The effective sample size is %s for %d items (%.1f per item). Intervals will be wide and factor solutions unstable.",
      format(round(n_eff), big.mark = ","), p, n_eff / p),
      "Treat structure results as exploratory; report the sample size next to every coefficient.")
  } else {
    add("CS-09", FALSE, "pass", sprintf("The effective sample size is %s for %d items (%.1f per item).",
                                        format(round(n_eff), big.mark = ","), p, n_eff / p))
  }

  # ---- CS-13 -----------------------------------------------------------------
  ap <- abs(R[upper.tri(R)])
  idx <- which(upper.tri(R), arr.ind = TRUE)[ap >= 0.95, , drop = FALSE]
  if (nrow(idx)) {
    pairs <- sprintf("%s / %s", vapply(res$items[idx[, 1]], cs_label, character(1), labels = res$labels),
                     vapply(res$items[idx[, 2]], cs_label, character(1), labels = res$labels))
    add("CS-13", TRUE, "warn", sprintf("%d pair(s) of items correlate at |r| >= 0.95: %s.", nrow(idx), paste(pairs, collapse = "; ")),
        "Drop or combine one item of each pair; near-duplicates inflate alpha and make the partial-correlation network unstable.")
  } else {
    add("CS-13", FALSE, "pass", "No pair of items correlates at |r| >= 0.95.")
  }

  # ---- CS-16 -----------------------------------------------------------------
  rt <- res$prep$reverse_table
  if (is.null(rt)) {
    add("CS-16", FALSE, "pass", "No item was reverse-scored.")
  } else {
    obs <- rt$source == "observed range of the item"
    add("CS-16", TRUE, "info", sprintf(
      "Reverse-scored with x' = (max + min) - x: %s. %s",
      paste(sprintf("%s (min %s, max %s; %s)", vapply(rt$item, cs_label, character(1), labels = res$labels),
                    format(rt$lo), format(rt$hi), rt$source), collapse = "; "),
      if (any(obs)) "The observed range was used where --scale-range was not declared; if the full scale was not used, declare it." else ""),
      if (any(obs)) "Pass --scale-range min,max when the instrument range is known." else "")
  }

  if (identical(stage, "pre")) return(do.call(rbind, out))

  rel <- res$rel
  a <- if (!is.null(rel)) rel$alpha else NULL

  # ---- CS-01 -----------------------------------------------------------------
  if (is.null(a)) {
    add("CS-01", FALSE, "pass", "Not assessed: the reliability route was not requested.")
  } else {
    low <- which(a$r_drop < 0.30)
    if (length(low)) {
      add("CS-01", TRUE, "warn", sprintf("%d item(s) with a corrected item-total correlation below 0.30: %s.", length(low),
                                        paste(sprintf("%s (%.2f)", vapply(res$items[low], cs_label, character(1), labels = res$labels), a$r_drop[low]), collapse = ", ")),
          "Inspect the wording or keying of these items. This module never drops an item automatically; the alpha-if-item-deleted column shows what dropping would do.")
    } else {
      add("CS-01", FALSE, "pass", sprintf("Every corrected item-total correlation is at least 0.30 (lowest %.2f).", min(a$r_drop)))
    }
  }

  # ---- CS-02 -----------------------------------------------------------------
  if (is.null(a)) {
    add("CS-02", FALSE, "pass", "Not assessed: the reliability route was not requested.")
  } else if (is.finite(a$raw) && max(a$raw, a$std, na.rm = TRUE) > 0.95) {
    add("CS-02", TRUE, "warn", sprintf("Cronbach's alpha is %.2f (raw) / %.2f (standardised), above 0.95: the items are probably redundant.", a$raw, a$std),
        "Consider whether some items repeat each other; a longer scale is not a better scale. No item was dropped.")
  } else {
    add("CS-02", FALSE, "pass", if (is.null(a)) "" else sprintf("Cronbach's alpha is %.2f (raw), not above 0.95.", a$raw))
  }

  # ---- CS-05 -----------------------------------------------------------------
  if (is.null(a)) {
    add("CS-05", FALSE, "pass", "Not assessed: the reliability route was not requested.")
  } else {
    neg <- which(a$r_drop < 0 & !(res$items %in% res$reverse_given))
    if (length(neg)) {
      add("CS-05", TRUE, "warn", sprintf("%d item(s) correlate negatively with the rest of the scale and were not reverse-scored: %s.", length(neg),
                                        .cs_lab_list(res, neg)),
          "If these items are keyed in the opposite direction, re-run with --reverse-items. The module never reverses an item automatically.")
    } else {
      add("CS-05", FALSE, "pass", "No item has a negative corrected item-total correlation.")
    }
  }

  # ---- CS-06 -----------------------------------------------------------------
  if (is.null(fa) || !isTRUE(fa$ok)) {
    add("CS-06", FALSE, "pass", "Not assessed: the structure route was not requested.")
  } else if (is.finite(fa$bartlett_p) && fa$bartlett_p >= res$alpha) {
    add("CS-06", TRUE, "warn", sprintf("Bartlett's test of sphericity does not reject an identity matrix (chi-square %.1f on %d df, P = %.3f).",
                                      fa$bartlett_chisq, as.integer(fa$bartlett_df), fa$bartlett_p),
        "The correlations are indistinguishable from zero as a set; no components or factors are warranted.")
  } else {
    add("CS-06", FALSE, "pass", sprintf("Bartlett's test of sphericity rejects an identity matrix (P %s).",
                                        if (is.finite(fa$bartlett_p) && fa$bartlett_p < 0.001) "< 0.001" else sprintf("= %.3f", fa$bartlett_p)))
  }

  # ---- CS-07 -----------------------------------------------------------------
  if (isTRUE(res$smoothed)) {
    add("CS-07", TRUE, "warn", sprintf(
      "The correlation matrix is not positive definite (smallest eigenvalue %.2g); psych::cor.smooth was applied before the factor, component and partial-correlation steps.", res$min_eig),
      "Common with pairwise deletion or near-collinear items. Compare with --missing listwise.")
  } else {
    add("CS-07", FALSE, "pass", sprintf("The correlation matrix is positive definite (smallest eigenvalue %.3g).", res$min_eig))
  }

  # ---- CS-10 -----------------------------------------------------------------
  hey <- isTRUE(res$efa_fit$heywood) || isTRUE(res$common$fits$one$heywood)
  hey_k <- isTRUE(res$common$fits$k$heywood)
  add("CS-10", hey, if (hey) "warn" else "pass",
      if (hey) "A factor solution has a communality at or above 0.995 or a uniqueness below 0.005 (Heywood case); the estimates for that solution are unreliable."
      else if (hey_k) sprintf("The %d-factor comparison model reached a boundary solution (a communality at the upper limit), which is common when more factors are fitted than the data support; its fit indices are shown in the comparison but it is not offered as a solution.", res$common$k_alt)
      else "No improper factor solution was found.",
      if (hey) "Check for near-duplicate items or too many factors; try --fa-method minres or fewer factors." else "")

  # ---- CS-11 -----------------------------------------------------------------
  if (isTRUE(res$survey)) {
    add("CS-11", TRUE, "warn", paste0(
      "Design-based covariance matrix (survey::svyvar); every correlation and reliability coefficient is a design-based point estimate. ",
      "Confidence intervals and P values use Fisher or Feldt formulas with the Kish effective sample size (", format(round(res$mat$n_eff), big.mark = ","),
      ") and ignore stratification and clustering, so they are approximate and not design-based. The row bootstrap was not run."),
      "Report point estimates; treat the intervals as indicative.")
  } else {
    add("CS-11", FALSE, "pass", "No complex survey design was declared.")
  }

  # ---- CS-12 -----------------------------------------------------------------
  pa <- res$pa
  if (is.null(rel) || is.null(pa) || !isTRUE(pa$ok)) {
    add("CS-12", FALSE, "pass", "Not assessed.")
  } else if (pa$k_raw >= 2) {
    add("CS-12", TRUE, "warn", sprintf(
      "Parallel analysis retains %d components, so the item set is not unidimensional. A single alpha (%.2f) mixes domains and is not interpretable as one scale's reliability.",
      pa$k_raw, rel$alpha$raw),
      "Run the reliability route separately on the items of each domain (see the component loadings), or report hierarchical omega with its group factors.")
  } else {
    add("CS-12", FALSE, "pass", sprintf("Parallel analysis retains %d component; the item set behaves as one dimension.", pa$k_raw))
  }

  # ---- CS-14 -----------------------------------------------------------------
  if (is.null(rel)) {
    add("CS-14", FALSE, "pass", "Not assessed: the reliability route was not requested.")
  } else if (!is.finite(rel$engine_diff)) {
    add("CS-14", FALSE, "pass", "Design-based covariance formulas (psych::alpha cannot take design weights); no second engine.")
  } else if (rel$engine_diff <= 1e-6) {
    add("CS-14", FALSE, "pass", sprintf("psych::alpha and the covariance formulas agree: largest absolute difference %.2g.", rel$engine_diff))
  } else {
    add("CS-14", TRUE, "warn", sprintf("psych::alpha and the covariance formulas differ by %.3g.", rel$engine_diff),
        "Inspect the data for pairwise-deletion artefacts.")
  }

  # ---- CS-15 -----------------------------------------------------------------
  ml <- res$missing_labels
  add("CS-15", length(ml) > 0, if (length(ml)) "warn" else "pass",
      if (length(ml)) sprintf("No label was supplied for: %s; a tidied column name was used.", paste(ml, collapse = ", "))
      else "Every item has a label.",
      if (length(ml)) "Pass --labels 'column=Reader-facing label;...' so that tables and prose never show a raw column name." else "")

  # ---- CS-17 -----------------------------------------------------------------
  miss <- character(0)
  if (!is.null(rel)) {
    if (!isTRUE(rel$omega$ok)) miss <- c(miss, sprintf("McDonald's omega (%s)", rel$omega$note %||% "no reason recorded"))
    if (!isTRUE(rel$split$ok)) miss <- c(miss, sprintf("split-half reliability (%s)", rel$split$note %||% "no reason recorded"))
    if (!is.null(rel$ci_note)) miss <- c(miss, rel$ci_note)
  }
  if (!is.null(pa) && !isTRUE(pa$ok)) miss <- c(miss, sprintf("parallel analysis (%s)", pa$note %||% "no reason recorded"))
  if (isTRUE(res$efa) && !isTRUE(res$efa_fit$ok)) miss <- c(miss, sprintf("the exploratory factor analysis (%s)", res$efa_fit$note %||% "no reason recorded"))
  if (!is.null(res$efa_note)) miss <- c(miss, res$efa_note)
  if (!is.null(res$common) && length(res$common$notes)) miss <- c(miss, paste0("common-axis comparison: ", res$common$notes))
  add("CS-17", length(miss) > 0, if (length(miss)) "warn" else "pass",
      if (length(miss)) paste("Not produced:", paste(miss, collapse = "; "), ".") else "Every requested estimate was produced.",
      if (length(miss)) "The drafted text says what is missing; nothing was imputed in its place." else "")

  out <- do.call(rbind, out)
  out[order(out$code), , drop = FALSE]
}

cs_qc_blocking <- function(qc) any(qc$triggered & qc$blocking)

cs_qc_markdown <- function(qc) {
  lines <- c("# QC report: corr-structure", "",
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
