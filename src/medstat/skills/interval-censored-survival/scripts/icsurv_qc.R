#!/usr/bin/env Rscript
# icsurv_qc.R -- IC-01..IC-12 guardrails for the interval-censored-survival module.
#
# Admission rule: every rule below carries a source line. A rule nobody could
# point at a methods source or a stated module contract for is not here.
# Blocking rules stop the run: IC-01 always (an invalid interval has no
# meaning to force), IC-05 unless --force is given. The two stages mirror the
# ordinal-regression module: "pre" is what is known before any model is fitted
# (IC-01, IC-05, IC-02), "all" evaluates every rule.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

IC_QC_RULES <- data.frame(
  code = sprintf("IC-%02d", 1:12),
  title = c(
    "Every observation is a valid interval or a valid entry-exit pair",
    "Observation intervals are not mostly wide",
    "The risk set at the first event is not thin (delayed entry)",
    "Midpoint imputation is reported as a sensitivity, never as the analysis",
    "Genuine interval or delayed-entry information is present",
    "Two engines agree on the non-parametric estimate",
    "The Weibull distribution is not clearly the worst-fitting family",
    "Survival at the reported times is identified by the data",
    "Enough events per estimated parameter",
    "Complete-case exclusions disclosed with counts",
    "Labels cover every reader-facing variable",
    "Engine availability and the group-test route are recorded"),
  severity = c("blocking", "warning", "warning", "info", "blocking", "warning", "warning", "warning",
               "warning", "warning", "warning", "info"),
  source = c(
    "WP-N7 spec; Sun 2006 (The Statistical Analysis of Interval-censored Failure Time Data) ch. 1: the observation is (L, R] with 0 <= L <= R; Therneau, survival::Surv documentation",
    "WP-N7 spec; wide intervals leave the survival function weakly identified (Turnbull 1976; Sun 2006 ch. 2)",
    "WP-N7 spec; Therneau and Grambsch 2000 sec. 3.7 (late entry and the risk set); Klein and Moeschberger 2003 sec. 4.6 (left truncation)",
    "WP-N7 spec; Lindsey and Ryan 1998 Stat Med 17:219 (midpoint imputation underestimates the standard error and can bias the hazard ratio); Law and Brookmeyer 1992 Stat Med 11:1569",
    "WP-N7 spec; with every time exact or right-censored the data are an ordinary survival data set (survival-nonph); delayed entry needs at least one entry time above zero",
    "WP-N7 spec; two-engine convention of the suite: own Turnbull EM versus survival::survfit (open-left endpoints matched), tolerance 1e-3 on cumulative mass",
    "Burnham and Anderson 2002, Model Selection and Multimodel Inference 2e, sec. 2.6 (delta AIC above 2 is not negligible); Collett, Modelling Survival Data in Medical Research 3e, sec. 6.4",
    "Turnbull 1976 JRSS B 38:290 (the NPMLE is determined only up to its innermost intervals); Sun 2006 ch. 2",
    "Peduzzi et al. 1995 J Clin Epidemiol 48:1503 (events per variable); Vittinghoff and McCulloch 2007 Am J Epidemiol 165:710",
    "suite convention (_shared/scripts/report_engine.R missing_data_statement)",
    "suite convention: no raw column name on a reader-facing surface (compare OR-07 in ordinal-regression)",
    "WP-N7 spec: fallback chain interval::ictest, then the built-in generalised log-rank score test with a permutation reference, then a permutation test on the NPMLE; Fay and Shih 1998 Biometrics 54:1093"),
  stringsAsFactors = FALSE)

.ic_qc_row <- function(code, triggered, status, message, action = "", blocking = FALSE) {
  r <- IC_QC_RULES[IC_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code, title = r$title[1], triggered = isTRUE(triggered), status = status,
             severity = r$severity[1], blocking = isTRUE(blocking), message = message,
             action = action, source = r$source[1], stringsAsFactors = FALSE)
}

#' Run the rules against the results object.
#'
#' stage "pre" evaluates IC-01, IC-05 and IC-02 from the data alone; stage
#' "all" evaluates every rule.
ic_run_qc <- function(res, stage = c("all", "pre")) {
  stage <- match.arg(stage)
  out <- list(); add <- function(...) out[[length(out) + 1]] <<- .ic_qc_row(...)
  force <- isTRUE(res$force)
  interval <- identical(res$mode, "interval")
  raw <- res$raw          # list(L, R) or list(time, event, entry) on the rows that enter QC

  # ---- IC-01 ---------------------------------------------------------------
  if (interval) {
    bad <- is.na(raw$L) | raw$L < 0 | raw$L > raw$R | raw$R <= 0 | is.na(raw$R)
    nb <- sum(bad)
    msg_bad <- sprintf("%d of %d observations are not valid intervals (a left end below 0, left above right, or a right end at or below 0).",
                       nb, length(bad))
  } else {
    bad <- is.na(raw$entry) | raw$entry < 0 | raw$time <= raw$entry | is.na(raw$time)
    nb <- sum(bad)
    msg_bad <- sprintf("%d of %d observations have an entry time below 0 or an exit time that is not after the entry time.",
                       nb, length(bad))
  }
  if (nb > 0) {
    add("IC-01", TRUE, "fail", paste(msg_bad, "Refused: an invalid interval has no likelihood, so this rule cannot be overridden with --force."),
        "Correct the input; for a left-censored time code L = 0, for a right-censored time leave R empty (or Inf).", blocking = TRUE)
  } else {
    add("IC-01", FALSE, "pass", if (interval) "Every observation satisfies 0 <= L <= R and R > 0."
                                else "Every observation has 0 <= entry < exit.")
  }

  # ---- IC-05 ---------------------------------------------------------------
  info_ok <- if (interval) any(ic_row_type(raw$L, raw$R)[!bad] %in% c("interval", "left")) else any(raw$entry[!bad] > 0)
  if (!info_ok) {
    msg <- if (interval) "Every time is either exact or right-censored: there is no interval-censored or left-censored observation, so these are ordinary survival data."
           else "No observation has a delayed entry time above 0, so there is no left truncation to model."
    if (force) {
      add("IC-05", TRUE, "warn", paste(msg, "The run was forced."),
          "Kaplan-Meier and Cox regression (survival-nonph or assoc-workflow) are the usual tools for these data.")
    } else {
      add("IC-05", TRUE, "fail", paste(msg, "Refused."),
          "Use the survival-nonph module (or assoc-workflow --model cox) for exact and right-censored times, or re-run with --force to fit this module's models anyway.",
          blocking = TRUE)
    }
  } else {
    add("IC-05", FALSE, "pass", if (interval) "At least one observation is interval-censored or left-censored."
                                else "At least one observation enters the risk set after time 0.")
  }

  # ---- IC-02 ---------------------------------------------------------------
  if (interval && nb == 0) {
    ty <- ic_row_type(raw$L, raw$R)
    wid <- (raw$R - raw$L)[ty == "interval"]
    if (length(wid) >= 5) {
      med <- stats::median(wid); frac <- mean(wid > 3 * med)
      add("IC-02", frac > 0.30, if (frac > 0.30) "warn" else "pass", sprintf(
        "%.1f%% of the finite intervals are wider than 3 times the median interval width (median %.3g); threshold 30%%.",
        100 * frac, med),
        if (frac > 0.30) "A large share of very wide intervals leaves the survival function weakly identified; check for missed visits and report the interval-width distribution." else "")
    } else {
      add("IC-02", FALSE, "pass", "Fewer than five finite intervals; the width rule is not informative.")
    }
  } else {
    add("IC-02", FALSE, "pass", "Not applicable to this data layout.")
  }

  if (identical(stage, "pre")) { r <- do.call(rbind, out); return(r[order(r$code), , drop = FALSE]) }

  # ---- IC-03 ---------------------------------------------------------------
  if (!interval && !is.null(res$risk_first)) {
    nr <- res$risk_first$n_risk
    add("IC-03", nr < 10, if (nr < 10) "warn" else "pass", sprintf(
      "%d participant%s at risk at the first event time (%s); threshold 10.", nr, if (nr == 1) " is" else "s are",
      format(res$risk_first$time, digits = 4)),
      if (nr < 10) "A thin risk set at the first event makes the earliest hazard estimates unstable; consider starting the analysis at a later time." else "")
  } else {
    add("IC-03", FALSE, "pass", "Not applicable: no delayed-entry route in this run.")
  }

  # ---- IC-04 ---------------------------------------------------------------
  if (interval) {
    mc <- res$midpoint_cmp
    if (!is.null(mc) && nrow(mc)) mc <- mc[order(-(mc$tier == res$primary)), , drop = FALSE]
    add("IC-04", FALSE, "info", if (!is.null(mc) && nrow(mc)) sprintf(
      "Midpoint-imputation Cox model fitted as a sensitivity: exposure HR %.2f versus %.2f from the interval-censored %s model, with a standard error that is %.0f%% of the interval-censored one. It is reported beside, never instead of, the interval-censored estimate.",
      mc$mid_ratio[1], mc$ic_ratio[1], mc$engine_short[1], 100 * mc$mid_se[1] / mc$ic_se[1])
      else "Midpoint-imputation sensitivity could not be fitted.",
      "")
  } else {
    add("IC-04", FALSE, "info", "Delayed-entry route: the sensitivity comparison is the Cox model that ignores delayed entry, not midpoint imputation.")
  }

  # ---- IC-06 ---------------------------------------------------------------
  cc <- res$crosscheck
  if (!interval) {
    add("IC-06", FALSE, "pass", "Not applicable: no Turnbull estimate in the delayed-entry route.")
  } else if (is.null(cc) || !isTRUE(cc$ok)) {
    add("IC-06", TRUE, "warn", sprintf("The second engine (survival::survfit) could not be compared: %s.", cc$note %||% "not run"),
        "The Turnbull estimate rests on the built-in EM alone for this run.")
  } else if (cc$max_abs <= 1e-3) {
    add("IC-06", FALSE, "pass", sprintf("The built-in Turnbull EM and survival::survfit agree: largest absolute difference in cumulative mass %.2g (tolerance 1e-03).", cc$max_abs))
  } else {
    add("IC-06", TRUE, "warn", sprintf("The built-in Turnbull EM and survival::survfit differ by %.3g in cumulative mass (tolerance 1e-03).", cc$max_abs),
        "Inspect convergence and ties among the interval end points; do not quote the survival estimate until the two engines agree.")
  }

  # ---- IC-07 ---------------------------------------------------------------
  aic <- res$aic
  if (interval && !is.null(aic) && nrow(aic)) {
    pa <- aic[aic$tier == res$primary, , drop = FALSE]
    wb <- pa$aic[pa$dist == "weibull"]; best <- min(pa$aic)
    if (length(wb) && is.finite(wb) && wb - best > 2) {
      add("IC-07", TRUE, "warn", sprintf("In %s the %s model has the lowest AIC; the Weibull AIC is %.1f higher (%.1f versus %.1f). The Weibull hazard ratio assumes a family the data disfavour.",
                                         sub("^model", "Model ", res$primary), IC_DIST_PROSE[[pa$dist[which.min(pa$aic)]]],
                                         wb - best, wb, best),
          "Prefer the semi-parametric hazard ratio (no distributional assumption) where it is available; otherwise report the better-fitting AFT time ratio as well.")
    } else {
      add("IC-07", FALSE, "pass", "The Weibull model is within 2 AIC units of the best-fitting family (or no parametric fit was available).")
    }
  } else {
    add("IC-07", FALSE, "pass", "Not applicable to this route.")
  }

  # ---- IC-08 ---------------------------------------------------------------
  tb <- res$npmle$table
  if (interval && !is.null(tb) && nrow(tb)) {
    wd <- max(tb$bound_high - tb$bound_low, na.rm = TRUE)
    add("IC-08", wd > 0.05, if (wd > 0.05) "warn" else "pass", sprintf(
      "The widest identified bound on a reported survival probability is %.3f (the data fix survival at a time inside a Turnbull interval only between the lower and upper bound); threshold 0.05.", wd),
      if (wd > 0.05) "The table shows the bounds beside the estimate; quote survival at times that fall on a visit, or quote the bounds." else "")
  } else {
    add("IC-08", FALSE, "pass", "Not applicable to this route.")
  }

  # ---- IC-09 ---------------------------------------------------------------
  npar <- res$npar_primary; ne <- res$n_events
  if (!is.null(npar) && !is.null(ne)) {
    epv <- ne / npar
    add("IC-09", epv < 10, if (epv < 10) "warn" else "pass", sprintf(
      "%d event%s for %d estimated covariate parameter%s in %s: %.1f events per parameter; threshold 10.",
      ne, if (ne == 1) "" else "s", npar, if (npar == 1) "" else "s", sub("^model", "Model ", res$primary), epv),
      if (epv < 10) "Estimates from so few events per parameter are unstable; reduce the covariate list or treat the model as exploratory." else "")
  } else {
    add("IC-09", FALSE, "pass", "Events per parameter could not be assessed.")
  }

  # ---- IC-10 ---------------------------------------------------------------
  nx <- res$n_input - res$n_complete
  add("IC-10", nx > 0, if (nx > 0) "warn" else "pass",
      sprintf("%d of %d participants were excluded for a missing time, entry or covariate value (complete-case analysis).", nx, res$n_input),
      if (nx > 0) "The drafted Methods states the count. Consider whether the data are plausibly missing at random; see the missing-data module." else "")

  # ---- IC-11 ---------------------------------------------------------------
  ml <- res$missing_labels
  add("IC-11", length(ml) > 0, if (length(ml)) "warn" else "pass",
      if (length(ml)) sprintf("No label was supplied for: %s; a tidied column name was used.", paste(ml, collapse = ", "))
      else "Every reader-facing variable has a label.",
      if (length(ml)) "Pass --labels 'column=Reader-facing label;...' so that tables and prose never show a raw column name." else "")

  # ---- IC-12 ---------------------------------------------------------------
  notes <- c(res$engine_notes, res$group_test$notes)
  add("IC-12", length(notes) > 0, if (length(notes)) "warn" else "info",
      if (length(notes)) paste(notes, collapse = " | ")
      else sprintf("All requested engines ran. Group test: %s.", res$group_test$link %||% "not requested (single curve)"),
      if (length(notes)) "A typed note means an optional engine was not available and the next route in the chain was used; the drafted Methods names the route actually taken." else "")

  r <- do.call(rbind, out)
  r[order(r$code), , drop = FALSE]
}

ic_qc_blocking <- function(qc) any(qc$triggered & qc$blocking)

ic_qc_markdown <- function(qc) {
  lines <- c("# QC report: interval-censored-survival", "",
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
