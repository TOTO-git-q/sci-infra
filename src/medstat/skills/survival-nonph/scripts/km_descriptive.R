# km_descriptive.R -- WP-N3: the descriptive Kaplan-Meier route of survival-nonph
# (`run_nonph.R --primary descriptive`). Sourced and called by run_nonph.R ONLY
# when that route is requested; every other route never reaches this file, which
# is what keeps them byte-frozen. ASCII only on purpose (CONVENTIONS rule 2).
#
# What a clinical "Table 2 / Figure 1" survival bundle needs and the module did
# not give: Kaplan-Meier curves by group with a number-at-risk block, median
# survival with a CI per group (NR when not reached), survival at fixed times
# with a CI, incidence rates, RMST to tau, the log-rank test with the Peto-Peto
# companion, and the CRUDE Cox hazard ratio. No covariates: the route is
# descriptive and says so.
#
# Reused, never reimplemented: rmst_unweighted()/rmst_weighted() (RMST),
# zph_diagnostics()/zph_classify()/zph_screening_weighted()/ph_wald_design()
# (the PH screen), detect_survival_curve_crossing() (the crossing check),
# nonph_prepare_design()/nonph_cc_domain() + safe_domain() (ONE survey design on
# the full rows, WP-F2 rule), nonph_risk_at() and rp_risk_block() (the
# numbers-at-risk block shared with the Royston-Parmar survival figure), and
# nonph_qc_blocks_draft() (the --force contract).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

KM_CI_METHODS <- c("log-log", "log", "plain")
KM_RULE_IDS <- c("KM-01", "KM-02", "KM-03")
KM_PALETTE <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#999999", "#F0E442")
KM_COLS <- c(group = "kmd_group", ind = "kmd_ind", rel = "kmd_rel")

# ------------------------------------------------------------------ format ----
# Times (a median and its limits): NR whenever the quantity was not reached or is
# not finite -- never a number, never "NA", never "Inf" (rule KM-01).
.kmd_t <- function(x) {
  vapply(x, function(v) {
    if (is.null(v) || is.na(v) || !is.finite(v)) return("NR")
    if (abs(v) >= 100) sprintf("%.0f", v) else if (abs(v) >= 10) sprintf("%.1f", v) else sprintf("%.2f", v)
  }, character(1))
}
.kmd_g <- function(x, na = "--") {
  vapply(x, function(v) {
    if (is.null(v) || is.na(v) || !is.finite(v)) return(na)
    if (abs(v) >= 100) sprintf("%.0f", v) else if (abs(v) >= 10) sprintf("%.1f", v) else sprintf("%.2f", v)
  }, character(1))
}
.kmd_pct <- function(x, na = "NE") vapply(x, function(v) if (is.na(v)) na else sprintf("%.1f", 100 * v), character(1))
.kmd_p <- function(p) vapply(p, function(x) fmt_p(x, style = "bare"), character(1))
.kmd_ratio <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) return("--")
    if (v == 0) return("0.000")
    xr <- signif(v, 4)
    dec <- max(0, min(4, 4 - floor(log10(abs(xr))) - 1))
    formatC(xr, format = "f", digits = dec)
  }, character(1))
}
# machine-readable time cell: full precision, or the string NR
.kmd_csv_t <- function(x) ifelse(is.finite(x), format(x, digits = 10, trim = TRUE, scientific = FALSE), "NR")
.kmd_tcol <- function(t) paste0("s", gsub("[^0-9A-Za-z]+", "_", format(t, trim = TRUE)))

# ----------------------------------------------------------------- numerics ---
.kmd_step_eval <- function(time, y, t) {
  idx <- findInterval(t, time)
  ifelse(idx == 0, 1, y[pmax(idx, 1)])
}
.kmd_step_xy <- function(t, y) {
  n <- length(t)
  data.frame(time = c(rbind(t, c(t[-1], t[n]))), y = rep(y, each = 2))
}

#' .kmd_band(): pointwise limits for a survival curve from its variance on the
#' log scale (`varlog`), on the requested transformation. log-log is the default
#' (survfit's own conf.type here); S = 0 and S = 1 have a degenerate band.
.kmd_band <- function(surv, varlog, q, method) {
  se_log <- sqrt(pmax(varlog, 0))
  lo <- hi <- surv
  if (method == "log-log") {
    ok <- is.finite(surv) & surv > 0 & surv < 1
    se_ll <- ifelse(ok, se_log / abs(log(ifelse(ok, surv, 0.5))), 0)
    lo <- ifelse(ok, surv^exp(q * se_ll), surv)
    hi <- ifelse(ok, surv^exp(-q * se_ll), surv)
  } else if (method == "log") {
    lo <- surv * exp(-q * se_log)
    hi <- pmin(1, surv * exp(q * se_log))
  } else {
    se_s <- surv * se_log
    lo <- pmax(0, surv - q * se_s)
    hi <- pmin(1, surv + q * se_s)
  }
  list(lo = lo, hi = hi)
}

# survey's print methods can fire inside svycoxph()/svylogrank(); keep stdout clean
.kmd_quiet <- function(expr) { out <- NULL; utils::capture.output(out <- expr); out }

.kmd_first_le <- function(time, y, p) {
  i <- which(y <= p + 1e-12)
  if (length(i)) time[i[1]] else NA_real_
}

#' .kmd_design_group(): the design-based Kaplan-Meier fit of ONE group. `des_g`
#' is a safe_domain() of the complete-case domain of the ONE full design (never
#' a re-built design). survey::svykm(se = TRUE) gives the weighted product-limit
#' curve and its linearisation variance on the log scale; limits use the t
#' reference on the domain's design df. The median and its limits are read off
#' the curve and its band (Brookmeyer-Crowley inversion).
.kmd_design_group <- function(des_g, f_surv, alpha, ci_method) {
  sk <- survey::svykm(f_surv, design = des_g, se = TRUE)
  ddf <- tryCatch(survey::degf(des_g), error = function(e) NA_real_)
  q <- if (is.finite(ddf) && ddf > 0) stats::qt(1 - alpha / 2, df = ddf) else stats::qnorm(1 - alpha / 2)
  cur <- data.frame(time = sk$time, surv = sk$surv, varlog = sk$varlog)
  b <- .kmd_band(cur$surv, cur$varlog, q, ci_method)
  cur$lo <- b$lo; cur$hi <- b$hi
  list(curve = cur, design_df = ddf, q = q,
       median = .kmd_first_le(cur$time, cur$surv, 0.5),
       median_lo = .kmd_first_le(cur$time, cur$lo, 0.5),
       median_hi = .kmd_first_le(cur$time, cur$hi, 0.5))
}

# ---------------------------------------------------------------------- QC ----
#' run_km_qc(): KM-01..KM-03. ctx fields are evidence read back from the run:
#'   nr_groups           display names of the groups whose median was not reached
#'   nr_printed_ok       TRUE when every median cell of those groups printed NR
#'   events_by_group     named integer vector of event counts
#'   ph_p, ph_label      the PH screen P value and what produced it (NA = not assessed)
#'   crossing            list from detect_survival_curve_crossing() or NULL
.km_row <- function(id, severity, triggered, blocking, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && isTRUE(blocking), message = message, stringsAsFactors = FALSE)
}
run_km_qc <- function(ctx) {
  nr <- as.character(ctx$nr_groups %||% character(0))
  nr_trig <- length(nr) > 0 || identical(ctx$nr_printed_ok, FALSE)
  # An unreached median is routine (a low-event group), and the fixed-time survival, RMST and
  # log-rank test stay reportable, so KM-01 is a WARNING and never withholds the draft. The one
  # case that still blocks is an integrity failure of this module itself: a numeric median cell
  # printed for a group whose median was not reached (cannot happen through the CLI).
  audit_fail <- identical(ctx$nr_printed_ok, FALSE)
  r1 <- .km_row("KM-01", if (audit_fail) "high" else "medium", nr_trig, audit_fail, if (audit_fail) {
    "A group whose median survival was not reached still carries a numeric median cell; the median must print NR, never a number."
  } else if (length(nr)) {
    sprintf(paste("Median survival was not reached in %s: the survival curve stays above 50%% over the observed follow-up.",
                  "The tables print NR for that median and for any limit that was not reached (never a number), and a",
                  "difference in medians cannot be stated; use survival at fixed times, RMST and the log-rank test instead.",
                  "This is a warning, not a blocker: the drafted Methods/Results are produced, print the median as not reached (NR)",
                  "and give the survival at the reported fixed times beside it."),
            paste(nr, collapse = ", "))
  } else {
    "Not triggered: a median survival time was reached in every group."
  })
  ev <- ctx$events_by_group
  low <- if (length(ev)) names(ev)[!is.na(ev) & ev < 10] else character(0)
  r2 <- .km_row("KM-02", "medium", length(low) > 0, FALSE, if (length(low)) {
    sprintf("Fewer than 10 events in %s (%s): medians, survival at fixed times and the crude hazard ratio are imprecise or unstable; read the intervals, not the point estimates.",
            paste(low, collapse = ", "), paste(ev[low], collapse = ", "))
  } else {
    "Not triggered: every group has at least 10 events."
  })
  php <- ctx$ph_p
  ph_trig <- !is.null(php) && is.finite(php) && php < 0.05
  cr <- ctx$crossing
  r3 <- .km_row("KM-03", "medium", ph_trig, FALSE, if (ph_trig) {
    sprintf(paste("The proportional-hazards screen (%s) gave %s: the hazard ratio may change over follow-up and the curves may cross%s.",
                  "The log-rank P is reported together with the Peto-Peto companion, a single hazard ratio should be read with that in mind,",
                  "and the other routes of this module (--primary rmst, piecewise, cox; --engine rp) describe the shape over time."),
            ctx$ph_label %||% "Schoenfeld residuals", fmt_p(php, style = "full"),
            if (!is.null(cr) && isTRUE(cr$crosses)) " (the Kaplan-Meier curves were found to cross within follow-up)" else "")
  } else if (is.null(php) || !is.finite(php)) {
    "Not triggered: the proportional-hazards screen could not be assessed for this run."
  } else {
    sprintf("Not triggered: the proportional-hazards screen (%s) gave %s.", ctx$ph_label %||% "Schoenfeld residuals", fmt_p(php, style = "full"))
  })
  out <- rbind(r1, r2, r3)
  rownames(out) <- NULL
  out
}

render_km_qc_md <- function(checks, force = FALSE) {
  lines <- c("# QC guardrail report (KM-01 .. KM-03)", "",
             "Descriptive Kaplan-Meier route of survival-nonph. All three rules are warnings; none withholds the drafted Methods/Results (KM-01 withholds them only in the internal-audit case that a not-reached median printed as a number).", "")
  blk <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(blk)) {
    lines <- c(lines, "## BLOCKING", "",
               if (isTRUE(force)) "The following rule triggered but the draft was produced anyway because --force was given. The override is recorded in provenance/."
               else "The following rule triggered. draft/methods.md and draft/results.md were WITHHELD. Address the finding, or re-run with --force (the override is recorded in provenance/).",
               "")
    for (i in seq_len(nrow(blk))) lines <- c(lines, sprintf("- **%s**: %s", blk$id[i], blk$message[i]))
    lines <- c(lines, "")
  }
  for (sev in c("high", "medium", "low")) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", tools::toTitleCase(sev)), "")
    for (i in seq_len(nrow(sub))) {
      lines <- c(lines, sprintf("- [%s]%s **%s**: %s", if (sub$triggered[i]) "TRIGGERED" else "pass",
                                if (sub$triggered[i] && sub$blocking[i]) " (blocking)" else "", sub$id[i], sub$message[i]))
    }
    lines <- c(lines, "")
  }
  lines
}

# ------------------------------------------------------------------ figure ----
#' km_fig_curves(): Kaplan-Meier curves on a percent axis, optional step CI
#' bands, censor marks, an optional log-rank annotation, and the numbers-at-risk
#' block drawn by rp_risk_block() (the routine the Royston-Parmar survival figure
#' uses) at the SAME break vector as the x axis. Returns invisible(ggplot).
km_fig_curves <- function(curves, cens, risk_tab, brks, lv, display, ci_bands = FALSE,
                          annotate_text = NULL, title = NULL, subtitle = NULL, time_unit = "",
                          y_label = "Survival probability, %") {
  df <- curves
  df$level_lbl <- factor(unname(display[as.character(df$group)]), levels = unname(display[lv]))
  cols <- stats::setNames(rep_len(KM_PALETTE, length(lv)), unname(display[lv]))
  x_hi <- max(df$time, na.rm = TRUE)
  span <- max(x_hi, 1e-9)
  .lbl <- function(v) unname(display[as.character(v)])
  p <- ggplot2::ggplot(df, ggplot2::aes(x = time, y = 100 * surv, colour = level_lbl, group = level_lbl))
  if (isTRUE(ci_bands) && all(c("lo", "hi") %in% names(df)) && any(is.finite(df$lo))) {
    bd <- do.call(rbind, lapply(split(df, df$level_lbl), function(g) {
      g <- g[order(g$time), ]
      a <- .kmd_step_xy(g$time, g$lo); b <- .kmd_step_xy(g$time, g$hi)
      data.frame(time = a$time, lo = a$y, hi = b$y, level_lbl = g$level_lbl[1])
    }))
    p <- p + ggplot2::geom_ribbon(data = bd, ggplot2::aes(x = time, ymin = 100 * lo, ymax = 100 * hi, fill = level_lbl, group = level_lbl),
                                  inherit.aes = FALSE, alpha = 0.15, colour = NA, show.legend = FALSE)
  }
  p <- p + ggplot2::geom_step(linewidth = 0.8)
  if (!is.null(cens) && nrow(cens)) {
    cens$level_lbl <- factor(unname(display[as.character(cens$group)]), levels = unname(display[lv]))
    p <- p + ggplot2::geom_point(data = cens, ggplot2::aes(x = time, y = 100 * surv, colour = level_lbl),
                                 shape = 3, size = 1.5, inherit.aes = FALSE, show.legend = FALSE)
  }
  p <- p + ggplot2::expand_limits(x = 0) +
    ggplot2::scale_x_continuous(breaks = brks, expand = ggplot2::expansion(mult = c(0.02, 0.03))) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_fill_manual(values = cols, guide = "none")
  if (!is.null(annotate_text) && nzchar(annotate_text)) {
    p <- p + ggplot2::annotate("text", x = 0.02 * span, y = 6, label = annotate_text, hjust = 0, vjust = 0.5, size = 3.2)
  }
  blk <- rp_risk_block(p, risk_tab, brks, lv, .lbl, 100, span)
  p <- blk$p
  p <- p + ggplot2::annotate("segment", x = -Inf, xend = -Inf, y = 0, yend = 100, colour = "black")
  ybrk <- pretty(c(0, 100), n = 5); ybrk <- ybrk[ybrk >= 0 & ybrk <= 100 + 1e-9]
  p <- p + ggplot2::coord_cartesian(ylim = c(blk$ylow, 100), clip = "off") +
    ggplot2::scale_y_continuous(breaks = ybrk) +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = if (nzchar(time_unit)) sprintf("Time (%s)", time_unit) else "Time", y = y_label) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "top", panel.grid = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(), axis.ticks.length.y = ggplot2::unit(2, "pt"),
                   plot.subtitle = ggplot2::element_text(size = 9),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.margin = ggplot2::margin(7, 12, 7, blk$left_pt))
  attr(p, "km_axis") <- list(x_breaks = brks, risk_times = brks, y_breaks = ybrk)
  invisible(p)
}

# ------------------------------------------------------------------- prose ----
.km_ci <- function(lo, hi, f = .kmd_g) sprintf("%s to %s", f(lo), f(hi))

km_methods_text <- function(res) {
  ci <- res$ci_pct; tu <- res$time_unit
  pkgs <- "survival"
  if (!is.na(res$tau) && !isTRUE(res$svy_declared)) pkgs <- c(pkgs, "survRM2")
  if (isTRUE(res$svy_declared)) pkgs <- c(pkgs, "survey")
  if (isTRUE(res$svy_declared) && !is.na(res$tau)) pkgs <- c(pkgs, "eventglm")
  lines <- c("### Design and software", "",
             sprintf("%s This descriptive analysis is unadjusted: no covariates entered any estimate. It used the %d participants with non-missing follow-up time, event status and %s.",
                     software_statement(pkgs, alpha = res$alpha), res$n_cc, res$exposure_label))
  if (isTRUE(res$svy_declared)) lines <- c(lines, "", survey_weighting_statement(artifacts = "the design-based estimates in this report"))
  lines <- c(lines, "", "### Kaplan-Meier description", "")
  unit_txt <- if (nzchar(tu)) tu else "time units"
  p1 <- sprintf(paste("Survival was estimated by group (%s) with the Kaplan-Meier product-limit estimator%s.",
                      "Median survival is the smallest time at which the estimated survival falls to 50%% or below; its %s%% confidence interval is the",
                      "Brookmeyer-Crowley interval on the %s scale, and a median or limit that the curve never reaches is reported as NR (not reached).",
                      "Survival at %s is reported with %s%% confidence intervals on the %s scale; a time beyond the last observation of a group is reported as NE (not estimable).",
                      "Incidence rates are events divided by person-time, per 1000 person-%s, with an exact Poisson interval%s."),
                res$exposure_label,
                if (isTRUE(res$svy_declared)) " weighted by the sampling weights (survey::svykm())" else "",
                ci, res$ci_method,
                paste(vapply(res$surv_times, function(x) if (nzchar(tu)) paste(x, tu) else as.character(x), character(1)), collapse = ", "),
                ci, res$ci_method, unit_txt,
                if (isTRUE(res$svy_declared)) " replaced, under the declared design, by the ratio of weighted event and person-time totals with a linearisation interval on the log scale" else "")
  lines <- c(lines, p1)
  if (!is.na(res$tau)) {
    lines <- c(lines, "", sprintf("Restricted mean survival time (RMST) up to %s was %s%s.", if (nzchar(tu)) paste(res$tau, tu) else res$tau,
                                  if (isTRUE(res$svy_declared)) "estimated by the pseudo-observation regression of the module (eventglm pseudo-observations, survey::svyglm() under the design; a pragmatic approximation, not an asymptotically exact design-based estimator)"
                                  else "estimated per group with survRM2::rmst2()",
                                  if (nzchar(res$tau_rationale %||% "")) paste0(" (", res$tau_rationale, ")") else ""))
  }
  p2 <- if (isTRUE(res$svy_declared)) {
    sprintf(paste("Groups were compared with the design-based log-rank test (survey::svylogrank(), rho = 0) as the primary comparison and the Peto-Peto test (rho = 1) alongside it;",
                  "the crude hazard ratio is from a design-based Cox model with the group as its only term (survey::svycoxph(), Wald %s%% interval)."), ci)
  } else {
    sprintf(paste("Groups were compared with the log-rank test (survival::survdiff(), rho = 0) as the primary comparison and the Peto-Peto test (rho = 1) alongside it;",
                  "the crude hazard ratio is from a Cox model with the group as its only term (Wald %s%% interval)."), ci)
  }
  lines <- c(lines, "", p2, "",
             sprintf("Proportional hazards was screened on the crude Cox model (%s); a P value below %s flags that the log-rank P and the single hazard ratio should be read as averages over follow-up that may hide crossing curves.",
                     res$ph_method_txt, format(res$alpha)))
  paste(lines, collapse = "\n")
}

km_results_text <- function(res) {
  ci <- res$ci_pct; tu <- res$time_unit
  G <- res$groups; S <- res$surv_long
  unit <- function(x) if (nzchar(tu)) paste(x, tu) else as.character(x)
  paras <- character(0)
  paras <- c(paras, sprintf("Of %d participants, %d (%.1f%%) had complete data on follow-up time, event status and %s and were analysed (%d excluded, %.1f%%); %d events were observed.",
                            res$n_total, res$n_cc, 100 * res$n_cc / res$n_total, res$exposure_label, res$n_dropped,
                            100 * res$n_dropped / res$n_total, res$n_events))
  per_group <- vapply(seq_len(nrow(G)), function(i) {
    g <- G[i, ]
    med <- if (is.finite(g$median)) {
      sprintf("median survival was %s (%s%% CI %s to %s)", unit(.kmd_t(g$median)), ci, .kmd_t(g$median_lo), .kmd_t(g$median_hi))
    } else if (is.finite(g$median_lo) || is.finite(g$median_hi)) {
      sprintf("median survival was not reached (NR; %s%% CI %s to %s)", ci, .kmd_t(g$median_lo), .kmd_t(g$median_hi))
    } else "median survival was not reached (NR)"
    s_g <- S[S$level == g$level, , drop = FALSE]
    s_txt <- if (nrow(s_g)) paste(vapply(seq_len(nrow(s_g)), function(j) {
      if (is.na(s_g$surv[j])) sprintf("not estimable at %s (NE)", unit(s_g$time[j]))
      else sprintf("%s%% (%s%% CI %s to %s) at %s", .kmd_pct(s_g$surv[j]), ci, .kmd_pct(s_g$lo[j]), .kmd_pct(s_g$hi[j]), unit(s_g$time[j]))
    }, character(1)), collapse = "; ") else ""
    sprintf("%s (%d participants, %d events; %s per 1000 person-%s, %s%% CI %s): %s%s%s%s.",
            g$label, g$n, g$events, .kmd_g(g$rate), if (nzchar(tu)) tu else "time units", ci, .km_ci(g$rate_lo, g$rate_hi),
            med, if (nzchar(s_txt)) "; survival was " else "", s_txt,
            if (!is.na(res$tau) && is.finite(g$rmst)) sprintf("; RMST up to %s was %s (%s%% CI %s)", unit(res$tau), unit(.kmd_g(g$rmst)), ci, .km_ci(g$rmst_lo, g$rmst_hi)) else "")
  }, character(1))
  paras <- c(paras, paste(per_group, collapse = " "))
  nr_lbl <- G$label[!is.finite(G$median)]
  if (length(nr_lbl)) {
    paras <- c(paras, sprintf("Median survival was not reached in %s, so a difference in medians is not stated; the groups are compared through survival at the reported times%s and the log-rank test.",
                              paste(nr_lbl, collapse = ", "), if (!is.na(res$tau)) ", restricted mean survival time" else ""))
  }
  Tt <- res$tests
  lr <- Tt[Tt$test == "Log-rank (rho = 0)", ][1, ]
  pp <- Tt[Tt$test == "Peto-Peto (rho = 1)", ][1, ]
  hr <- res$cox_rows
  cmp <- sprintf("The %slog-rank test gave %s (chi-square %.2f on %d degree%s of freedom).",
                 if (isTRUE(res$svy_declared)) "design-based " else "", fmt_p(lr$p_value, style = "full"), lr$statistic, lr$df, if (lr$df == 1) "" else "s")
  if (isTRUE(res$ph_flag)) {
    cmp <- paste(cmp, sprintf("The Peto-Peto test, which weights early differences more, gave %s.", fmt_p(pp$p_value, style = "full")))
  }
  hr_txt <- vapply(seq_len(nrow(hr)), function(i) {
    if (is.na(hr$hr[i])) sprintf("the crude hazard ratio for %s versus %s was not estimable (%s)", hr$label[i], res$ref_label, hr$note[i])
    else sprintf("the crude hazard ratio for %s versus %s was %s (%s%% CI %s; Wald %s)", hr$label[i], res$ref_label, .kmd_ratio(hr$hr[i]), ci,
                 sprintf("%s to %s", .kmd_ratio(hr$ci_low[i]), .kmd_ratio(hr$ci_high[i])), fmt_p(hr$p_value[i], style = "full"))
  }, character(1))
  paras <- c(paras, paste(cmp, paste0(toupper(substr(hr_txt[1], 1, 1)), substring(hr_txt[1], 2), if (length(hr_txt) > 1) paste0("; ", paste(hr_txt[-1], collapse = "; ")) else "", ".")))
  if (isTRUE(res$ph_flag)) {
    paras <- c(paras, sprintf(paste("The proportional-hazards screen (%s) gave %s, so the hazard ratio may change over follow-up and the curves may cross%s;",
                                    "the crude hazard ratio is therefore an average over follow-up, and the Peto-Peto test is reported as the companion to the log-rank test."),
                              res$ph_method_txt, fmt_p(res$ph_p, style = "full"),
                              if (isTRUE(res$crossing$crosses)) " (the Kaplan-Meier curves were found to cross within follow-up)" else ""))
  } else if (is.finite(res$ph_p)) {
    paras <- c(paras, sprintf("The proportional-hazards screen (%s) gave %s.", res$ph_method_txt, fmt_p(res$ph_p, style = "full")))
  }
  paste(paras, collapse = "\n\n")
}

km_legend_text <- function(res) {
  sprintf(paste("Kaplan-Meier survival curves by %s%s. Step lines are the %s product-limit estimates; plus signs mark censored observations%s.",
                "The numbers at risk (%s) are shown beneath the time axis at the axis ticks.%s"),
          res$exposure_label, if (isTRUE(res$svy_declared)) " (design-based, survey::svykm())" else "",
          if (isTRUE(res$svy_declared)) "weighted" else "unweighted",
          if (isTRUE(res$ci_bands)) sprintf("; shaded bands are %s%% confidence intervals (%s scale)", res$ci_pct, res$ci_method) else "",
          if (isTRUE(res$svy_declared)) "unweighted counts of participants still under observation" else "participants still under observation",
          if (isTRUE(res$annotate_p)) sprintf(" The %slog-rank P is printed on the panel.", if (isTRUE(res$svy_declared)) "design-based " else "") else "")
}

# --------------------------------------------------------------------- main ---
km_desc_main <- function(opt, here) {
  msg <- function(...) cat(sprintf(...), "\n", sep = "")
  suppressWarnings(source(file.path(here, "rp_report.R")))   # rp_risk_block(): the shared numbers-at-risk drawing
  num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
  bool_opt <- function(k, default) if (is.null(opt[[k]])) default else tolower(opt[[k]]) %in% c("true", "1", "yes")

  # ---- refusals: anything this descriptive route would silently ignore -------
  if ((opt[["engine"]] %||% "cox") %in% c("rp", "flexparam")) {
    stop("MS_INVALID_PARAMETER: --primary descriptive is a route of the default engine; it cannot be combined with --engine rp.", call. = FALSE)
  }
  not_here <- intersect(c("model1", "model2", "model3", "cuts", "landmark", "milestones", "adjust", "adjust-method", "n-boot",
                          "tau-sensitivity", "weighted-logrank", "weighted-logrank-prespecified"), names(opt))
  if (length(not_here)) {
    stop(sprintf(paste("MS_INVALID_PARAMETER: --primary descriptive is unadjusted and takes no covariates, cut points, milestones or adjusted/weighted-test options;",
                       "remove %s (use --primary cox|rmst|piecewise for those)."), paste0("--", not_here, collapse = ", ")), call. = FALSE)
  }
  need <- c("data", "time", "event", "exposure")
  miss <- need[!need %in% names(opt)]
  if (length(miss)) stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s", paste0("--", miss, collapse = ", ")), call. = FALSE)
  exposure_type <- opt[["exposure-type"]] %||% "auto"
  if (!exposure_type %in% c("auto", "binary", "multilevel")) {
    stop(sprintf("MS_INVALID_PARAMETER: --exposure-type must be binary|multilevel, got '%s'.", exposure_type), call. = FALSE)
  }
  ci_method <- opt[["ci-method"]] %||% "log-log"
  if (!ci_method %in% KM_CI_METHODS) {
    stop(sprintf("MS_INVALID_PARAMETER: --ci-method must be log-log|log|plain, got '%s'.", ci_method), call. = FALSE)
  }
  ci_bands <- bool_opt("ci-bands", FALSE)
  annotate_p <- bool_opt("annotate-p", FALSE)
  alpha <- num_opt("alpha", 0.05)
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop(sprintf("MS_INVALID_PARAMETER: --alpha must be strictly between 0 and 1, got '%s'.", opt[["alpha"]] %||% alpha), call. = FALSE)
  }
  ci_pct <- .nonph_ci_pct(alpha)
  seed <- num_opt("seed", 20250814); set.seed(seed)
  zph_transform <- opt[["zph-transform"]] %||% "km"
  if (!zph_transform %in% ZPH_TRANSFORMS) {
    stop(sprintf("MS_INVALID_PARAMETER: --zph-transform must be km|rank|identity|log, got '%s'.", zph_transform), call. = FALSE)
  }
  zph_thresh <- num_opt("zph-magnitude-threshold", 0.20)
  tau <- if (is.null(opt[["tau"]])) NA_real_ else as.numeric(opt[["tau"]])
  if (!is.null(opt[["tau"]]) && (!is.finite(tau) || tau <= 0)) {
    stop(sprintf("MS_INVALID_PARAMETER: --tau must be a positive number, got '%s'.", opt[["tau"]]), call. = FALSE)
  }
  tau_rationale <- opt[["tau-rationale"]] %||% ""
  surv_times_opt <- csv_num(opt[["surv-times"]])
  if (!is.null(opt[["surv-times"]]) && (!length(surv_times_opt) || any(!is.finite(surv_times_opt)) || any(surv_times_opt <= 0))) {
    stop("MS_INVALID_PARAMETER: --surv-times must be positive numbers, e.g. 12,36,60.", call. = FALSE)
  }
  force_flag <- !is.null(opt[["force"]])
  outdir <- opt[["outdir"]] %||% "nonph_output"
  prefix <- opt[["prefix"]] %||% "nonph"
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
  ms_run_start(outdir, prefix, module = "survival-nonph")
  source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
  ms_content_init(opt,"survival-nonph",outdir,prefix)

  # ---- data ------------------------------------------------------------------
  if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
  dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
    utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
  if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)
  time_var <- opt[["time"]]; event_var <- opt[["event"]]; exposure <- opt[["exposure"]]
  miss_cols <- setdiff(c(time_var, event_var, exposure), names(dat))
  if (length(miss_cols)) stop(sprintf("MS_MISSING_COLUMNS: %s", paste(miss_cols, collapse = ", ")), call. = FALSE)
  clash <- intersect(unname(KM_COLS), names(dat))
  if (length(clash)) stop(sprintf("MS_INVALID_PARAMETER: the data already has column(s) %s that this route reserves for its own helper columns; rename them.", paste(clash, collapse = ", ")), call. = FALSE)
  if (!is.numeric(dat[[time_var]])) stop(sprintf("MS_INVALID_PARAMETER: the follow-up time column '%s' must be numeric.", time_var), call. = FALSE)
  cc <- stats::complete.cases(dat[, c(time_var, event_var, exposure), drop = FALSE])
  dat_full <- dat
  n_total <- nrow(dat); dat <- dat[cc, , drop = FALSE]; n_cc <- nrow(dat); n_dropped <- n_total - n_cc
  if (n_cc == 0) stop("MS_EMPTY_DATA: no row has complete follow-up time, event status and group.", call. = FALSE)
  ev_vals <- dat[[event_var]]
  if (is.logical(ev_vals)) { dat[[event_var]] <- as.integer(ev_vals); dat_full[[event_var]] <- as.integer(dat_full[[event_var]]) }
  if (!is.numeric(dat[[event_var]]) || !all(dat[[event_var]] %in% c(0, 1))) {
    stop(sprintf("MS_INVALID_PARAMETER: the event column '%s' must be coded 1 = event, 0 = censored.", event_var), call. = FALSE)
  }
  ms_flow_input(n_total, analysis_id = "*")
  ms_flow_exclude(n_dropped, "Incomplete follow-up time, event or group", analysis_id = "*")
  ms_flow_analysed(n_cc, analysis_id = "*", n_events = sum(dat[[event_var]] == 1))
  msg("[1/6] --primary descriptive  n_total=%d n_complete_case=%d dropped=%d (%.1f%%)", n_total, n_cc, n_dropped, 100 * n_dropped / n_total)
  n_neg <- sum(dat[[time_var]] < 0, na.rm = TRUE)
  if (n_neg > 0) {
    stop(sprintf("MS_INVALID_TIME: %d row(s) have a negative follow-up time (%s < 0) -- a data-integrity error, not an edge case this module papers over.", n_neg, time_var), call. = FALSE)
  }
  n_zero_time <- sum(dat[[time_var]] == 0, na.rm = TRUE)
  if (n_zero_time > 0) {
    eps <- min(dat[[time_var]][dat[[time_var]] > 0], na.rm = TRUE) / 1000
    if (!is.finite(eps) || eps <= 0) eps <- 1e-6
    dat[[time_var]][dat[[time_var]] == 0] <- eps
    dat_full[[time_var]][cc][dat_full[[time_var]][cc] == 0] <- eps
    msg("      NOTE: %d row(s) had %s == 0 -- nudged to an infinitesimal positive value (%.3g); event/censoring status unchanged.", n_zero_time, time_var, eps)
  }

  # ---- groups ----------------------------------------------------------------
  raw <- dat[[exposure]]
  lv_raw <- if (is.factor(raw)) levels(droplevels(raw)) else sort(unique(raw))
  lv <- as.character(lv_raw)
  k <- length(lv)
  if (k < 2) stop(sprintf("MS_INVALID_ARM: %s has fewer than two groups among the complete rows.", exposure), call. = FALSE)
  if (exposure_type == "binary" && k != 2) {
    stop(sprintf("MS_INVALID_ARM: --exposure-type binary expects exactly two groups; %s has {%s}. Pass --exposure-type multilevel for three or more.", exposure, paste(lv, collapse = ",")), call. = FALSE)
  }
  dat_full[[KM_COLS[["group"]]]] <- factor(as.character(dat_full[[exposure]]), levels = lv)
  dat_full[[KM_COLS[["ind"]]]] <- if (k == 2) as.integer(dat_full[[KM_COLS[["group"]]]] == lv[2]) else NA_integer_
  dat[[KM_COLS[["group"]]]] <- factor(as.character(dat[[exposure]]), levels = lv)
  dat[[KM_COLS[["ind"]]]] <- if (k == 2) as.integer(dat[[KM_COLS[["group"]]]] == lv[2]) else NA_integer_
  GRP <- KM_COLS[["group"]]; IND <- KM_COLS[["ind"]]
  n_by <- table(dat[[GRP]])
  if (any(n_by == 0)) stop("MS_INVALID_ARM: a group has no complete rows.", call. = FALSE)

  # ---- labels ----------------------------------------------------------------
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
    stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.", call. = FALSE)
  }
  var_labels <- NULL
  if (!is.null(opt[["labels"]])) {
    var_labels <- parse_kv_list(opt[["labels"]])
  } else if (!is.null(opt[["labels-file"]])) {
    if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
    lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
    if (!all(c("variable", "label") %in% names(lf))) stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
    var_labels <- stats::setNames(as.character(lf$label), lf$variable)
  }
  level_labels <- if (!is.null(opt[["level-labels"]])) parse_kv_list(opt[["level-labels"]]) else NULL
  time_unit <- opt[["time-unit"]] %||% ""
  exposure_label <- if (!is.null(var_labels) && exposure %in% names(var_labels)) unname(var_labels[[exposure]]) else "the exposure"
  display <- stats::setNames(vapply(lv, function(code) {
    if (!is.null(level_labels) && code %in% names(level_labels)) unname(level_labels[[code]]) else paste("Group", code)
  }, character(1)), lv)
  if (anyDuplicated(unname(display))) stop("MS_INVALID_PARAMETER: --level-labels gives two groups the same display name.", call. = FALSE)

  # ---- survey design: ONE design on the full rows (WP-F2 rule 7) --------------
  weights <- opt[["weights"]]; svy_strata <- opt[["svy-strata"]]; svy_psu <- opt[["svy-psu"]]
  n_svy_given <- sum(!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1)))
  if (n_svy_given > 0 && n_svy_given < 3) {
    stop("MS_SURVEY_INCOMPLETE: --weights/--svy-strata/--svy-psu were partially given; a declared complex survey design must be complete (all three) or absent (all three).", call. = FALSE)
  }
  svy <- n_svy_given == 3
  svy_nest <- if (svy) bool_opt("nest", TRUE) else TRUE
  des_full <- NULL; des_cc <- NULL
  if (svy) {
    des_full <- nonph_prepare_design(dat_full, cc, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
    options(survey.lonely.psu = attr(des_full, "ms_lonely_psu_default") %||% "adjust")
    des_cc <- nonph_cc_domain(des_full)
    if (!identical(as.integer(attr(des_cc, "ms_domain_n_kept")), as.integer(n_cc))) {
      stop(sprintf("MS_DESIGN_MISMATCH: the complete-case domain of the full design has %s rows but the analysis frame has %d.", attr(des_cc, "ms_domain_n_kept"), n_cc), call. = FALSE)
    }
    if (any(n_by > 3000)) {
      msg("      NOTE: survey::svykm(se = TRUE) is quadratic in the group size; a group of %d rows can take minutes.", max(n_by))
    }
  }

  # ---- time points and tau ------------------------------------------------------
  max_time_by <- tapply(dat[[time_var]], dat[[GRP]], max)
  common_max <- min(max_time_by)
  if (!is.na(tau) && tau > common_max) {
    stop(sprintf(paste("MS_INVALID_TAU: tau=%.4g exceeds the smallest group's maximum observed time (%.4g); RMST is not estimable beyond it.",
                       "Maximum observed time by group: %s."), tau, common_max,
                 paste(sprintf("%s=%.4g", lv, as.numeric(max_time_by[lv])), collapse = ", ")), call. = FALSE)
  }
  surv_times <- sort(unique(surv_times_opt))
  surv_times_defaulted <- FALSE
  if (!length(surv_times)) {
    ref_t <- if (!is.na(tau)) tau else common_max
    surv_times <- sort(unique(signif(ref_t * c(0.25, 0.5, 0.75), 2)))
    surv_times <- surv_times[surv_times > 0]
    surv_times_defaulted <- TRUE
    msg("      no --surv-times given; defaulting to 25/50/75%% of %s (%s): %s",
        if (!is.na(tau)) "tau" else "the smallest group's maximum follow-up", format(ref_t, digits = 4), paste(surv_times, collapse = ", "))
  }
  msg("[2/6] Kaplan-Meier fits by group (%s, ci=%s%s)", if (svy) "design-based svykm()" else "survfit()", ci_method, if (svy) "" else "")

  # ---- per-group estimation ------------------------------------------------------
  ev1 <- dat[[event_var]] == 1
  n_g <- as.integer(n_by[lv]); ev_g <- as.integer(tapply(ev1, dat[[GRP]], sum)[lv])
  pt_g <- as.numeric(tapply(dat[[time_var]], dat[[GRP]], sum)[lv])
  f_grp <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, event_var, GRP))
  f_one <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ 1", time_var, event_var))
  zq <- stats::qnorm(1 - alpha / 2)
  G <- data.frame(level = lv, label = unname(display[lv]), n = n_g, events = ev_g, person_time = pt_g,
                  rate = NA_real_, rate_lo = NA_real_, rate_hi = NA_real_,
                  median = NA_real_, median_lo = NA_real_, median_hi = NA_real_,
                  rmst = NA_real_, rmst_lo = NA_real_, rmst_hi = NA_real_, stringsAsFactors = FALSE)
  S_rows <- list(); curves <- list(); cens_rows <- list()
  design_df_by <- stats::setNames(rep(NA_real_, k), lv)

  if (!svy) {
    sf <- survival::survfit(f_grp, data = dat, conf.type = ci_method, conf.int = 1 - alpha)
    tb <- summary(sf)$table
    if (is.null(dim(tb))) tb <- matrix(tb, nrow = 1, dimnames = list(NULL, names(tb)))
    lcl <- grep("LCL$", colnames(tb)); ucl <- grep("UCL$", colnames(tb))
    for (i in seq_len(k)) {
      G$median[i] <- tb[i, "median"]; G$median_lo[i] <- tb[i, lcl[1]]; G$median_hi[i] <- tb[i, ucl[1]]
      pt <- stats::poisson.test(ev_g[i], pt_g[i], conf.level = 1 - alpha)
      G$rate[i] <- 1000 * ev_g[i] / pt_g[i]; G$rate_lo[i] <- 1000 * pt$conf.int[1]; G$rate_hi[i] <- 1000 * pt$conf.int[2]
    }
    sm <- summary(sf, times = surv_times, extend = TRUE)
    sm_lv <- sub(paste0("^", GRP, "="), "", as.character(sm$strata))
    S_long <- data.frame(level = sm_lv, time = sm$time, surv = sm$surv, lo = sm$lower, hi = sm$upper, stringsAsFactors = FALSE)
    idx_s <- rep(seq_along(sf$strata), sf$strata)
    for (i in seq_len(k)) {
      ii <- which(idx_s == i)
      curves[[i]] <- data.frame(group = lv[i], time = c(0, sf$time[ii]), surv = c(1, sf$surv[ii]),
                                lo = c(1, sf$lower[ii]), hi = c(1, sf$upper[ii]), stringsAsFactors = FALSE)
      cc_i <- ii[sf$n.censor[ii] > 0]
      if (length(cc_i)) cens_rows[[length(cens_rows) + 1]] <- data.frame(group = lv[i], time = sf$time[cc_i], surv = sf$surv[cc_i], stringsAsFactors = FALSE)
    }
  } else {
    S_long <- NULL
    for (i in seq_len(k)) {
      des_g <- .nonph_slim_call(safe_domain(des_cc, expr = sprintf("as.character(`%s`) == %s", GRP, deparse(lv[i])),
                                            label = sprintf("group %s of the complete-case set", lv[i])))
      fit <- .kmd_design_group(des_g, f_one, alpha, ci_method)
      design_df_by[i] <- fit$design_df
      G$median[i] <- fit$median; G$median_lo[i] <- fit$median_lo; G$median_hi[i] <- fit$median_hi
      # design-based incidence rate: ratio of weighted event to weighted person-time totals
      rt <- tryCatch(survey::svyratio(stats::as.formula(sprintf("~%s", event_var)), stats::as.formula(sprintf("~%s", time_var)), design = des_g),
                     error = function(e) NULL)
      if (!is.null(rt)) {
        r <- unname(stats::coef(rt)); se <- unname(survey::SE(rt))
        G$rate[i] <- 1000 * r
        if (r > 0 && is.finite(se)) { G$rate_lo[i] <- 1000 * r * exp(-fit$q * se / r); G$rate_hi[i] <- 1000 * r * exp(fit$q * se / r) }
      }
      cur <- fit$curve
      st <- data.frame(level = lv[i], time = surv_times, stringsAsFactors = FALSE)
      j <- findInterval(surv_times, cur$time)
      st$surv <- ifelse(j == 0, 1, cur$surv[pmax(j, 1)])
      st$lo <- ifelse(j == 0, 1, cur$lo[pmax(j, 1)]); st$hi <- ifelse(j == 0, 1, cur$hi[pmax(j, 1)])
      S_long <- rbind(S_long, st)
      curves[[i]] <- data.frame(group = lv[i], time = c(0, cur$time), surv = c(1, cur$surv), lo = c(1, cur$lo), hi = c(1, cur$hi), stringsAsFactors = FALSE)
      vv <- des_g$variables
      wv <- as.numeric(weights(des_g, "sampling"))
      cs <- as.character(vv[[GRP]]) == lv[i] & vv[[event_var]] == 0 & is.finite(wv) & wv > 0 & as.logical(vv[[NONPH_CC_COL]])
      if (any(cs)) {
        ct <- sort(unique(vv[[time_var]][cs]))
        cens_rows[[length(cens_rows) + 1]] <- data.frame(group = lv[i], time = ct, surv = .kmd_step_eval(cur$time, cur$surv, ct), stringsAsFactors = FALSE)
      }
    }
  }
  # survival at a time beyond the group's last observation is not estimable
  S_long$note <- NA_character_
  for (i in seq_len(nrow(S_long))) {
    if (S_long$time[i] > max_time_by[[S_long$level[i]]] + 1e-12) {
      S_long$surv[i] <- NA_real_; S_long$lo[i] <- NA_real_; S_long$hi[i] <- NA_real_
      S_long$note[i] <- "NE: the time exceeds the group's last observation"
    }
  }
  S_long$label <- unname(display[S_long$level])
  nr_obs <- nonph_risk_at(dat, time_var, GRP, lv, S_long$time[S_long$level == lv[1]], as_chr = TRUE)
  S_long$n_risk <- vapply(seq_len(nrow(S_long)), function(i) nr_obs$n_risk[nr_obs$level == S_long$level[i] & abs(nr_obs$time - S_long$time[i]) < 1e-12][1], numeric(1))
  S_long <- S_long[order(match(S_long$level, lv), S_long$time), ]
  rownames(S_long) <- NULL

  # ---- RMST (module's existing functions) ----------------------------------------
  if (!is.na(tau)) {
    msg("[3/6] RMST up to tau = %s per group (%s)", format(tau), if (svy) "rmst_weighted()" else "rmst_unweighted()")
    if (!svy) {
      for (i in seq_len(k)) {
        if (i == 1) {
          pair <- dat[dat[[GRP]] %in% c(lv[1], lv[2]), , drop = FALSE]
          arm <- as.integer(pair[[GRP]] == lv[2])
          r <- rmst_unweighted(pair[[time_var]], pair[[event_var]], arm, tau = tau, alpha = alpha)
          v <- r$unadjusted$RMST.arm0$rmst
        } else {
          pair <- dat[dat[[GRP]] %in% c(lv[1], lv[i]), , drop = FALSE]
          arm <- as.integer(pair[[GRP]] == lv[i])
          r <- rmst_unweighted(pair[[time_var]], pair[[event_var]], arm, tau = tau, alpha = alpha)
          v <- r$unadjusted$RMST.arm1$rmst
        }
        G$rmst[i] <- v[["Est."]]; G$rmst_lo[i] <- v[[.rm2col(v, "lower")]]; G$rmst_hi[i] <- v[[.rm2col(v, "upper")]]
      }
    } else {
      for (i in seq_len(k)) {
        d_i <- des_full
        d_i$variables[[KM_COLS[["rel"]]]] <- factor(as.character(d_i$variables[[GRP]]), levels = c(lv[i], setdiff(lv, lv[i])))
        rw <- .kmd_quiet(rmst_weighted(d_i, time_var, event_var, KM_COLS[["rel"]], tau = tau, alpha = alpha))
        row <- rw[rw$term == "(Intercept)", ][1, ]
        G$rmst[i] <- row$estimate; G$rmst_lo[i] <- row$ci_low; G$rmst_hi[i] <- row$ci_high
      }
    }
  } else {
    msg("[3/6] no --tau given: RMST columns omitted")
  }

  # ---- comparisons ---------------------------------------------------------------
  msg("[4/6] log-rank / Peto-Peto / crude Cox / PH screen")
  tests <- data.frame(test = character(0), statistic = numeric(0), df = numeric(0), p_value = numeric(0), stringsAsFactors = FALSE)
  for (rho in c(0, 1)) {
    nm <- if (rho == 0) "Log-rank (rho = 0)" else "Peto-Peto (rho = 1)"
    if (!svy) {
      sd <- survival::survdiff(f_grp, data = dat, rho = rho)
      dfk <- sum(sd$n > 0) - 1
      tests <- rbind(tests, data.frame(test = nm, statistic = sd$chisq, df = dfk, p_value = stats::pchisq(sd$chisq, df = dfk, lower.tail = FALSE), stringsAsFactors = FALSE))
    } else {
      sl <- .kmd_quiet(survey::svylogrank(f_grp, design = des_cc, rho = rho))
      tests <- rbind(tests, data.frame(test = nm, statistic = unname(sl[[2]]["Chisq"]), df = k - 1, p_value = unname(sl[[2]]["p"]), stringsAsFactors = FALSE))
    }
  }
  # crude Cox: group is the ONLY term
  f_cox <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, event_var, GRP))
  cox_rows <- data.frame(level = lv[-1], label = unname(display[lv[-1]]), hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                         p_value = NA_real_, note = NA_character_, stringsAsFactors = FALSE)
  cox_overall_p <- NA_real_
  if (any(ev_g == 0)) {
    cox_rows$note <- "no events in at least one group"
  } else {
    bad <- FALSE
    .trap <- function(expr) withCallingHandlers(expr, warning = function(w) {
      if (grepl("infinite|did not converge", conditionMessage(w), ignore.case = TRUE)) { bad <<- TRUE; invokeRestart("muffleWarning") }
    })
    fit_cox <- if (!svy) .trap(eval(bquote(survival::coxph(.(f_cox), data = .(dat))))) else .trap(.kmd_quiet(survey::svycoxph(f_cox, design = des_cc)))
    if (bad) {
      cox_rows$note <- "coxph did not converge or a coefficient is infinite"
    } else {
      s <- .kmd_quiet(summary(fit_cox, conf.int = 1 - alpha))
      cm <- s$coefficients
      p_col <- if ("Pr(>|z|)" %in% colnames(cm)) "Pr(>|z|)" else tail(colnames(cm), 1)
      for (i in seq_len(nrow(cox_rows))) {
        tn <- paste0(GRP, cox_rows$level[i])
        if (tn %in% rownames(s$conf.int)) {
          cox_rows$hr[i] <- unname(s$conf.int[tn, 1]); cox_rows$ci_low[i] <- unname(s$conf.int[tn, 3])
          cox_rows$ci_high[i] <- unname(s$conf.int[tn, 4]); cox_rows$p_value[i] <- unname(cm[tn, p_col])
        } else cox_rows$note[i] <- "coefficient could not be estimated"
      }
      if (k > 2) {
        cox_overall_p <- if (!svy) unname(s$waldtest["pvalue"]) else tryCatch(unname(.kmd_quiet(survey::regTermTest(fit_cox, GRP))$p), error = function(e) NA_real_)
      }
    }
  }

  # ---- PH screen (the module's own diagnostics) ---------------------------------
  zph_diag <- NULL; zph_cl <- NULL; ph_p <- NA_real_; ph_label <- NA_character_; ph_method_txt <- NA_character_
  svy_wald <- NULL
  # one single-df indicator per non-reference group, so every term has a slope and the
  # module's zph_diagnostics() (which indexes coefficients by name) works for k > 2
  ph_terms <- if (k == 2) IND else paste0("kmd_ph", seq_len(k - 1))
  if (k > 2) for (j in seq_len(k - 1)) dat[[ph_terms[j]]] <- as.integer(dat[[GRP]] == lv[j + 1])
  f_ph <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, event_var, paste(ph_terms, collapse = " + ")))
  ph_term <- ph_terms[1]
  trs <- c(zph_transform, setdiff(ZPH_TRANSFORMS, zph_transform))
  zph_diag <- tryCatch({
    if (!svy) zph_diagnostics(eval(bquote(survival::coxph(.(f_ph), data = .(dat)))), transforms = trs)
    else zph_screening_weighted(f_ph, dat, weights_var = weights, transforms = trs)
  }, error = function(e) { msg("      NOTE: the Schoenfeld screen could not be computed (%s)", conditionMessage(e)); NULL })
  if (!is.null(zph_diag)) {
    zph_cl <- tryCatch(zph_classify(zph_diag, ph_term, primary_transform = zph_transform, magnitude_threshold = zph_thresh), error = function(e) NULL)
    ph_p <- if (!is.null(zph_cl)) zph_cl$p_global else NA_real_
    ph_label <- sprintf("Schoenfeld residuals, %s time transform%s", zph_transform, if (svy) ", design-unweighted screening" else "")
    ph_method_txt <- sprintf("Schoenfeld-residual test of the crude Cox model, %s time transform%s", zph_transform,
                             if (svy) "; with a declared design this is a screening test on the sampling weights rescaled to mean 1" else "")
  }
  if (svy && k == 2) {
    ev_times <- dat[[time_var]][ev1]
    cut1 <- stats::median(ev_times, na.rm = TRUE)
    svy_wald <- tryCatch(.kmd_quiet(ph_wald_design(des_full, time_var, event_var, IND, cuts = cut1, covars = character(0), alpha = alpha)),
                         error = function(e) { msg("      NOTE: the design-based Wald PH test could not be computed (%s)", conditionMessage(e)); NULL })
    if (!is.null(svy_wald)) {
      ph_p <- svy_wald$interaction_test$p_value[1]
      ph_label <- sprintf("design-based Wald test for an interaction of the group with follow-up period, cut at %s", format(cut1, digits = 4))
      ph_method_txt <- sprintf("design-based Wald test of the group by follow-up-period interaction (one cut at the median event time, %s)", format(cut1, digits = 4))
    }
  }
  if (is.na(ph_method_txt)) ph_method_txt <- "the Schoenfeld screen could not be assessed"
  ph_flag <- is.finite(ph_p) && ph_p < 0.05

  # ---- curve-crossing check (two groups; reuses the module's detector) -----------
  crossing <- NULL
  if (k == 2) {
    cdf <- do.call(rbind, curves)
    crossing <- tryCatch(detect_survival_curve_crossing(cdf, group1 = lv[2], group0 = lv[1], tau = common_max, group_col = "group"),
                         error = function(e) list(crosses = NA, reason = conditionMessage(e)))
  }

  # ---- QC ------------------------------------------------------------------------
  nr_idx <- which(!is.finite(G$median))
  summary_median_cells <- .kmd_t(G$median)
  qc_ctx <- list(nr_groups = G$label[nr_idx],
                 nr_printed_ok = if (length(nr_idx)) all(summary_median_cells[nr_idx] == "NR") else TRUE,
                 events_by_group = stats::setNames(G$events, G$label), ph_p = ph_p, ph_label = ph_label, crossing = crossing)
  checks <- run_km_qc(qc_ctx)
  blocked <- nonph_qc_blocks_draft(checks, force = force_flag)
  n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
  msg("[5/6] QC: %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
      if (n_block && force_flag) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")
  writeLines(enc2utf8(render_km_qc_md(checks, force = force_flag)), file.path(outdir, "qc", paste0(prefix, "_km_warnings.md")), useBytes = TRUE)
  utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")], file.path(outdir, "qc", paste0(prefix, "_km_warnings.csv")), row.names = FALSE)
  if (!is.null(zph_diag)) utils::write.csv(zph_diag, file.path(outdir, "qc", paste0(prefix, "_km_ph_diagnostics.csv")), row.names = FALSE)

  # ---- tables --------------------------------------------------------------------
  msg("[6/6] tables, figure, draft, provenance")
  unit_word <- if (nzchar(time_unit)) time_unit else "time units"
  scol <- .kmd_tcol(surv_times)
  csv <- data.frame(group = G$label, n = G$n, events = G$events, person_time = G$person_time,
                    rate_per_1000 = G$rate, rate_lo = G$rate_lo, rate_hi = G$rate_hi,
                    median = .kmd_csv_t(G$median), median_lo = .kmd_csv_t(G$median_lo), median_hi = .kmd_csv_t(G$median_hi),
                    stringsAsFactors = FALSE)
  for (j in seq_along(surv_times)) {
    sj <- S_long[abs(S_long$time - surv_times[j]) < 1e-12, ]
    sj <- sj[match(lv, sj$level), ]
    csv[[scol[j]]] <- sj$surv; csv[[paste0(scol[j], "_lo")]] <- sj$lo; csv[[paste0(scol[j], "_hi")]] <- sj$hi
  }
  if (!is.na(tau)) { csv$rmst <- G$rmst; csv$rmst_lo <- G$rmst_lo; csv$rmst_hi <- G$rmst_hi }
  utils::write.csv(csv, file.path(outdir, "tables", paste0(prefix, "_km_summary.csv")), row.names = FALSE)
  utils::write.csv(S_long[, c("level", "label", "time", "surv", "lo", "hi", "n_risk", "note")],
                   file.path(outdir, "tables", paste0(prefix, "_km_survival.csv")), row.names = FALSE)
  disp <- data.frame(Group = G$label, Participants = G$n, Events = G$events,
                     `Person-time` = .kmd_g(G$person_time),
                     stringsAsFactors = FALSE, check.names = FALSE)
  disp[[sprintf("Incidence rate per 1000 person-%s (%s%% CI)", unit_word, ci_pct)]] <-
    sprintf("%s (%s)", .kmd_g(G$rate), .km_ci(G$rate_lo, G$rate_hi))
  disp[[sprintf("Median survival, %s (%s%% CI)", unit_word, ci_pct)]] <-
    sprintf("%s (%s to %s)", .kmd_t(G$median), .kmd_t(G$median_lo), .kmd_t(G$median_hi))
  for (j in seq_along(surv_times)) {
    sj <- S_long[abs(S_long$time - surv_times[j]) < 1e-12, ]; sj <- sj[match(lv, sj$level), ]
    disp[[sprintf("Survival at %s, %% (%s%% CI)", if (nzchar(time_unit)) paste(surv_times[j], time_unit) else surv_times[j], ci_pct)]] <-
      ifelse(is.na(sj$surv), "NE", sprintf("%s (%s to %s)", .kmd_pct(sj$surv), .kmd_pct(sj$lo), .kmd_pct(sj$hi)))
  }
  if (!is.na(tau)) {
    disp[[sprintf("RMST to %s (%s%% CI)", if (nzchar(time_unit)) paste(tau, time_unit) else tau, ci_pct)]] <-
      sprintf("%s (%s to %s)", .kmd_g(G$rmst), .kmd_g(G$rmst_lo), .kmd_g(G$rmst_hi))
  }
  foot <- c("Unadjusted (no covariates).",
            sprintf("Median survival is the first time the curve falls to 50%% or below, with a Brookmeyer-Crowley %s%% interval (%s scale); NR = not reached, never a number.", ci_pct, ci_method),
            "NE = not estimable (the time exceeds the group's last observation).",
            if (svy) paste("Declared complex survey design: participants and events are unweighted counts; person-time is unweighted; the incidence rate is the design-based ratio of weighted events to weighted person-time",
                           "(linearisation interval on the log scale, t reference on the design df); medians and survival come from survey::svykm().",
                           if (!is.na(tau)) "RMST is the module's pseudo-observation regression (a pragmatic approximation)." else "")
            else "Incidence rate: events / person-time with an exact Poisson interval.",
            if (n_zero_time > 0) sprintf("%d row(s) had a follow-up time of exactly 0 and were nudged to an infinitesimal positive value.", n_zero_time) else NULL)
  render_md_table(disp, title = "Table 2. Kaplan-Meier summary by group", footnote = paste(foot, collapse = " "),
                  path = file.path(outdir, "tables", paste0(prefix, "_km_summary.md")))

  tests_csv <- rbind(
    data.frame(test = tests$test, comparison = "all groups", statistic = tests$statistic, df = tests$df,
               estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = tests$p_value, note = NA_character_, stringsAsFactors = FALSE),
    data.frame(test = "Crude Cox hazard ratio (Wald)", comparison = sprintf("%s vs %s", cox_rows$label, display[[lv[1]]]), statistic = NA_real_,
               df = 1, estimate = cox_rows$hr, ci_low = cox_rows$ci_low, ci_high = cox_rows$ci_high, p_value = cox_rows$p_value,
               note = cox_rows$note, stringsAsFactors = FALSE))
  if (k > 2) tests_csv <- rbind(tests_csv, data.frame(test = "Crude Cox model, overall Wald test", comparison = "all groups", statistic = NA_real_, df = k - 1,
                                                       estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = cox_overall_p, note = NA_character_, stringsAsFactors = FALSE))
  utils::write.csv(tests_csv, file.path(outdir, "tables", paste0(prefix, "_km_tests.csv")), row.names = FALSE)
  td <- data.frame(Test = tests_csv$test, Comparison = tests_csv$comparison,
                   Statistic = ifelse(is.na(tests_csv$statistic), "--", sprintf("%.2f", tests_csv$statistic)),
                   `Hazard ratio (CI)` = ifelse(is.na(tests_csv$estimate), "--",
                                                sprintf("%s (%s to %s)", .kmd_ratio(tests_csv$estimate), .kmd_ratio(tests_csv$ci_low), .kmd_ratio(tests_csv$ci_high))),
                   `P value` = .kmd_p(tests_csv$p_value), stringsAsFactors = FALSE, check.names = FALSE)
  td[["Comparison"]] <- ifelse(is.na(tests_csv$note), td[["Comparison"]], paste0(td[["Comparison"]], " (not estimable: ", tests_csv$note, ")"))
  tfoot <- c("The log-rank test (rho = 0) is the primary comparison; the Peto-Peto test (rho = 1) weights early differences more and is the companion when curves may cross.",
             "The hazard ratio is crude (group as the only term); it is an average over follow-up and is read as such when hazards are not proportional.",
             if (svy) "Declared complex survey design: svylogrank() and svycoxph() on the one full design." else NULL,
             sprintf("Proportional-hazards screen: %s; %s.%s", ph_method_txt,
                     if (is.finite(ph_p)) fmt_p(ph_p, style = "full") else "not assessed",
                     if (ph_flag) " The screen flags non-proportionality (P < 0.05): read the log-rank P together with the Peto-Peto companion, and see the other routes of this module (--primary rmst, piecewise, cox; --engine rp) for the shape over time."
                     else ""))
  render_md_table(td, title = "Table 3. Group comparison", footnote = paste(tfoot, collapse = " "),
                  path = file.path(outdir, "tables", paste0(prefix, "_km_tests.md")))

  # ---- figure --------------------------------------------------------------------
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  cdf <- do.call(rbind, curves)
  cens <- if (length(cens_rows)) do.call(rbind, cens_rows) else NULL
  x_hi <- max(cdf$time, na.rm = TRUE)
  brks <- pretty(c(0, x_hi), n = 5)
  brks <- sort(unique(c(0, brks[brks >= 0 & brks <= x_hi + 1e-9])))
  risk_tab <- nonph_risk_at(dat, time_var, GRP, lv, brks, as_chr = TRUE)
  utils::write.csv(data.frame(group = unname(display[risk_tab$level]), level = risk_tab$level, time = risk_tab$time, n_at_risk = risk_tab$n_risk),
                   file.path(outdir, "tables", paste0(prefix, "_km_risk_table.csv")), row.names = FALSE)
  utils::write.csv(cdf, file.path(outdir, "tables", paste0(prefix, "_km_curves.csv")), row.names = FALSE)
  ann <- if (annotate_p) sprintf("%slog-rank %s", if (svy) "Design-based " else "", fmt_p(tests$p_value[1], style = "full")) else NULL
  if (!is.null(ann) && !svy) ann <- sub("^log-rank", "Log-rank", ann)
  sub_txt <- paste(c(if (svy) "Design-based (svykm) estimates; numbers at risk are unweighted counts" else NULL,
                     if (ci_bands) sprintf("Shaded bands: %s%% CI (%s)", ci_pct, ci_method) else NULL), collapse = ". ")
  # M09 displays confidence limits already computed in cdf; this does not fit
  # or recompute any interval. Preserve the caller's original analysis options.
  display_ci_bands <- ci_bands || ms_content_p1_active()
  fig <- km_fig_curves(cdf, cens, risk_tab, brks, lv, display, ci_bands = display_ci_bands, annotate_text = ann,
                       title = sprintf("Kaplan-Meier survival by %s", exposure_label),
                       subtitle = if (nzchar(sub_txt)) sub_txt else NULL, time_unit = time_unit,
                       y_label = if (svy) "Survival probability, % (design-weighted)" else "Survival probability, %")
  if(ms_content_p1_active()) {
    fig <- fig + ggplot2::labs(x=ms_content_label(time_var),
      y=paste("Survival probability, %",ms_content_label(event_var),sep="\n"))
    attr(fig,"content_variables") <- c(time_var,event_var)
  }
  fig_h <- 6.2 + 0.28 * max(0, k - 2)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_km_curves.png")), fig, width = 7, height = fig_h, dpi = 300, bg = "white")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_km_curves.pdf")), fig, width = 7, height = fig_h)

  # ---- effect table --------------------------------------------------------------
  et <- new_effect_table()
  mh <- format(sum(utf8ToInt(paste(c(exposure, "km_descriptive"), collapse = "|"))) %% 1e8)
  ddf_all <- if (svy) suppressWarnings(min(design_df_by, na.rm = TRUE)) else NA_real_
  if (!is.finite(ddf_all)) ddf_all <- NA_real_
  for (i in seq_len(k)) {
    et <- add_effect_rows(et, term = exposure, level = G$label[i], analysis_id = "km_median", effect_type = "other",
                          estimate = if (is.finite(G$median[i])) G$median[i] else NA_real_,
                          ci_low = if (is.finite(G$median_lo[i])) G$median_lo[i] else NA_real_,
                          ci_high = if (is.finite(G$median_hi[i])) G$median_hi[i] else NA_real_, ci_level = 1 - alpha,
                          n_unweighted = G$n[i], n_events = G$events[i], weighted = svy, design_df = design_df_by[[lv[i]]],
                          model_spec_hash = mh, test_name = if (svy) "svykm" else "survfit",
                          notes = if (is.finite(G$median[i])) "median survival (Brookmeyer-Crowley interval)" else "NR: median survival not reached; any limit not reached is also NR")
    et <- add_effect_rows(et, term = exposure, level = G$label[i], analysis_id = "km_incidence_rate", effect_type = "other",
                          estimate = G$rate[i], ci_low = G$rate_lo[i], ci_high = G$rate_hi[i], ci_level = 1 - alpha,
                          n_unweighted = G$n[i], n_events = G$events[i], weighted = svy, design_df = design_df_by[[lv[i]]], model_spec_hash = mh,
                          test_name = if (svy) "svyratio" else "poisson.test", notes = sprintf("events per 1000 person-%s", unit_word))
    if (!is.na(tau)) {
      et <- add_effect_rows(et, term = exposure, level = G$label[i], analysis_id = "km_rmst", effect_type = "other",
                            estimate = G$rmst[i], ci_low = G$rmst_lo[i], ci_high = G$rmst_hi[i], ci_level = 1 - alpha,
                            n_unweighted = G$n[i], n_events = G$events[i], weighted = svy, design_df = design_df_by[[lv[i]]], model_spec_hash = mh,
                            test_name = if (svy) "rmst_weighted" else "rmst2", notes = sprintf("RMST up to tau = %s", format(tau)))
    }
    for (j in seq_along(surv_times)) {
      sj <- S_long[S_long$level == lv[i] & abs(S_long$time - surv_times[j]) < 1e-12, ][1, ]
      et <- add_effect_rows(et, term = exposure, level = sprintf("%s; t=%s", G$label[i], format(surv_times[j])), analysis_id = "km_survival_at_time",
                            effect_type = "other", estimate = sj$surv, ci_low = sj$lo, ci_high = sj$hi, ci_level = 1 - alpha,
                            n_unweighted = G$n[i], n_events = G$events[i], weighted = svy, design_df = design_df_by[[lv[i]]], model_spec_hash = mh,
                            test_name = if (svy) "svykm" else "survfit",
                            notes = if (is.na(sj$surv)) "NE: time exceeds the group's last observation" else "survival probability")
    }
  }
  for (r in seq_len(nrow(tests))) {
    et <- add_effect_rows(et, term = exposure, level = "all groups", analysis_id = if (r == 1) "km_logrank" else "km_peto_peto", effect_type = "other",
                          estimate = tests$statistic[r], p_value = tests$p_value[r], n_unweighted = n_cc, n_events = sum(ev_g), weighted = svy,
                          design_df = ddf_all, model_spec_hash = mh, test_name = if (svy) "svylogrank" else "survdiff",
                          notes = sprintf("chi-square statistic, %d df", as.integer(tests$df[r])))
  }
  for (i in seq_len(nrow(cox_rows))) {
    et <- add_effect_rows(et, term = exposure, level = sprintf("%s vs %s", cox_rows$label[i], display[[lv[1]]]), analysis_id = "km_crude_hr", effect_type = "HR",
                          estimate = cox_rows$hr[i], ci_low = cox_rows$ci_low[i], ci_high = cox_rows$ci_high[i], ci_level = 1 - alpha,
                          p_value = cox_rows$p_value[i], n_unweighted = n_cc, n_events = sum(ev_g), weighted = svy, design_df = ddf_all,
                          model_spec_hash = mh, test_name = if (svy) "svycoxph" else "coxph",
                          notes = if (is.na(cox_rows$note[i])) "crude (unadjusted) hazard ratio, group as the only term" else paste("not estimable:", cox_rows$note[i]))
  }
  v <- validate_effect_table(et)
  if (!v$ok) {
    msg("      WARNING: effect table failed validation: %s", paste(v$errors, collapse = "; "))
    writeLines(enc2utf8(c("# Effect-table validation failure", "", paste0("- ", v$errors))),
               file.path(outdir, "qc", paste0(prefix, "_effect_table_validation.txt")), useBytes = TRUE)
  }
  ms_flow_effects(et, n_total, "input participants; descriptive group and risk-set membership")
  utils::write.csv(et, file.path(outdir, paste0(prefix, "_km_effect_table.csv")), row.names = FALSE)

  # ---- drafts --------------------------------------------------------------------
  res <- list(ci_pct = ci_pct, alpha = alpha, time_unit = time_unit, svy_declared = svy, exposure_label = exposure_label,
              ci_method = ci_method, ci_bands = ci_bands, annotate_p = annotate_p, surv_times = surv_times, tau = tau,
              tau_rationale = tau_rationale, n_total = n_total, n_cc = n_cc, n_dropped = n_dropped, n_events = sum(ev_g),
              groups = G, surv_long = S_long, tests = tests, cox_rows = cox_rows, ref_label = unname(display[[lv[1]]]),
              ph_p = ph_p, ph_flag = ph_flag, ph_method_txt = ph_method_txt, crossing = crossing)
  methods_txt <- km_methods_text(res)
  results_txt <- km_results_text(res)
  legend_txt <- km_legend_text(res)
  draft <- c(sprintf("# survival-nonph descriptive Kaplan-Meier draft -- %s", prefix), "",
             "Numbers below come from the fitted objects. Edit wording freely, but re-run rather than retype if any estimate changes.", "")
  if (blocked) {
    draft <- c(draft, "## DRAFT WITHHELD", "",
               "KM-01 failed its internal audit (a median that was not reached printed as a number) and --force was not given.",
               "Methods/Results are NOT included below. Read qc/*_km_warnings.md, or re-run with --force.")
  } else {
    draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt, "", "## Figure legend", "", legend_txt)
  }
  writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_km_draft.md")), useBytes = TRUE)
  if (!blocked) {
    writeLines(enc2utf8(c("# Methods", "", methods_txt)), file.path(outdir, "draft", "methods.md"), useBytes = TRUE)
    writeLines(enc2utf8(c("# Results", "", results_txt)), file.path(outdir, "draft", "results.md"), useBytes = TRUE)
  }

  # ---- provenance ----------------------------------------------------------------
  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
  .sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
  .lst <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .sq, character(1)), collapse = ", "))
  spec_used <- c("# Replayable spec for --primary descriptive (survival-nonph, descriptive Kaplan-Meier route).",
    sprintf("data: %s", .sq(normalizePath(opt[["data"]], mustWork = FALSE))),
    sprintf("exposure: {var: %s}", .sq(exposure)),
    sprintf("outcome: {time: %s, event: %s}", .sq(time_var), .sq(event_var)),
    "nonph:",
    "  primary: 'descriptive'",
    if (!is.na(tau)) sprintf("  tau: %s", format(tau, digits = 15)),
    if (!is.na(tau) && nzchar(tau_rationale)) sprintf("  tau_rationale: %s", .sq(tau_rationale)),
    sprintf("  surv_times: %s", .lst(as.character(surv_times))),
    sprintf("  ci_method: %s", .sq(ci_method)),
    sprintf("  ci_bands: %s", if (ci_bands) "true" else "false"),
    sprintf("  annotate_p: %s", if (annotate_p) "true" else "false"),
    sprintf("  alpha: %s", format(alpha, digits = 15)),
    sprintf("  zph_transform: %s", .sq(zph_transform)),
    sprintf("  zph_magnitude_threshold: %s", format(zph_thresh, digits = 15)),
    if (!is.null(var_labels)) sprintf("  labels: {%s}", paste(sprintf("%s: %s", names(var_labels), .sq(var_labels)), collapse = ", ")),
    if (nzchar(time_unit)) sprintf("  time_unit: %s", .sq(time_unit)),
    if (!is.null(level_labels)) sprintf("  level_labels: {%s}", paste(sprintf("%s: %s", names(level_labels), .sq(level_labels)), collapse = ", ")),
    if (svy) sprintf("survey: {weights: %s, strata: %s, psu: %s, nest: %s}", .sq(weights), .sq(svy_strata), .sq(svy_psu), if (svy_nest) "true" else "false")
    else "survey: {}",
    sprintf("output: {outdir: %s, prefix: %s, seed: %d}", .sq(outdir), .sq(prefix), as.integer(seed)),
    "", sprintf("# force_override_used: %s  (audit trail only)", force_flag))
  spec_used <- spec_used[!vapply(spec_used, is.null, logical(1))]
  writeLines(unlist(spec_used), file.path(outdir, "provenance", paste0(prefix, "_km_spec_used.yaml")))
  results_json <- list(engine = "descriptive_km", exposure = exposure, time = time_var, event = event_var, primary = "descriptive",
                       n_total = n_total, n_cc = n_cc, n_dropped = n_dropped, survey_weighted = svy, n_groups = k,
                       ci_method = ci_method, tau = if (is.na(tau)) NULL else tau, surv_times = surv_times,
                       median_reached = stats::setNames(as.list(is.finite(G$median)), G$label),
                       logrank_p = tests$p_value[1], peto_peto_p = tests$p_value[2], ph_p = if (is.finite(ph_p)) ph_p else NULL,
                       ph_flagged = ph_flag, crossing_detected = if (!is.null(crossing)) crossing$crosses else NULL,
                       qc_triggered = n_trig, qc_blocking_triggered = n_block, draft_blocked = blocked, force_override = force_flag)
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
               file.path(outdir, paste0(prefix, "_km_results.json")))
  }
  msg("")
  msg("Done (--primary descriptive). Wrote files to %s", normalizePath(outdir))
  msg("Read draft/%s_km_draft.md first, and qc/%s_km_warnings.md for the guardrail findings.", prefix, prefix)
  ms_content_finish()
  invisible(TRUE)
}
