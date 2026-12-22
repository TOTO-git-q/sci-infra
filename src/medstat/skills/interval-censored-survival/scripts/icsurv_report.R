#!/usr/bin/env Rscript
# icsurv_report.R -- tables, figures and drafted prose for interval-censored-survival.
#
# Every number in the drafted Methods and Results is read from the results
# object `res` that the estimation layer filled; nothing is typed by hand.
# Reader-facing text is English only. ASCII only on purpose.
#
# Shared helpers expected to be sourced before this file: render_md.R
# (format_p, render_md_table), report_engine.R (fmt_p, oxford, software_statement,
# missing_data_statement), forest.R (forest_plot, save_forest), effect_table.R.

# ------------------------------------------------------------- formatting ---

.ic_n <- function(x, digits = 2) {
  vapply(x, function(v) if (!is.finite(v)) "NA" else formatC(v, format = "f", digits = digits), character(1))
}
.ic_ci <- function(lo, hi, digits = 2) {
  ifelse(is.finite(lo) & is.finite(hi), sprintf("%s to %s", .ic_n(lo, digits), .ic_n(hi, digits)), "NA")
}
.ic_est_ci <- function(est, lo, hi, digits = 2) {
  ifelse(is.finite(est), sprintf("%s (%s)", .ic_n(est, digits), .ic_ci(lo, hi, digits)), "NA")
}
.ic_pct <- function(p, digits = 1) {
  vapply(p, function(v) if (!is.finite(v)) "NA" else sprintf("%.*f%%", digits, 100 * v), character(1))
}
.ic_pct_ci <- function(est, lo, hi, digits = 1) {
  ifelse(is.finite(est),
         ifelse(is.finite(lo) & is.finite(hi),
                sprintf("%s (%s to %s)", .ic_pct(est, digits), .ic_pct(lo, digits), .ic_pct(hi, digits)),
                sprintf("%s (CI not estimable)", .ic_pct(est, digits))), "NA")
}
.ic_pp <- function(p) vapply(p, fmt_p, character(1), style = "full")
.ic_pbare <- function(p) format_p(p, style = "generic")

IC_ENGINE_LABEL <- c(
  sp = "Semi-parametric proportional hazards (icenReg::ic_sp)",
  weibull_ph = "Weibull proportional hazards",
  weibull_aft = "Weibull accelerated failure time",
  lognormal = "Lognormal accelerated failure time",
  loglogistic = "Loglogistic accelerated failure time",
  midpoint = "Cox model on midpoint-imputed times",
  cox_entry = "Cox model with delayed entry",
  cox_naive = "Cox model ignoring delayed entry")
IC_ENGINE_SHORT <- c(sp = "Semi-parametric PH", weibull_ph = "Weibull PH", weibull_aft = "Weibull AFT",
                     lognormal = "Lognormal AFT", loglogistic = "Loglogistic AFT", midpoint = "Midpoint Cox",
                     cox_entry = "Cox, delayed entry", cox_naive = "Cox, entry ignored")
IC_HR_ENGINES <- c("sp", "weibull_ph", "midpoint", "cox_entry", "cox_naive")
IC_AFT_ENGINES <- c("weibull_aft", "lognormal", "loglogistic")

.ic_unit <- function(res) res$time_unit

# ------------------------------------------------------------ row labels ---

ic_row_label <- function(vm, var, level, labels) {
  k <- match(var, vm$var); lab <- ic_label(labels, var)
  if (is.na(k)) return(lab)
  if (identical(vm$type[k], "continuous")) sprintf("%s (per 1-unit increase)", lab)
  else sprintf("%s: %s vs %s", lab, level, vm$ref[k])
}

# Long table of every engine and tier with display labels attached.
ic_tidy_all <- function(res) {
  parts <- list()
  for (tn in names(res$tiers)) {
    for (tt in res$tiers[[tn]]$tidy) if (!is.null(tt) && nrow(tt)) parts[[length(parts) + 1]] <- tt
  }
  if (!length(parts)) return(NULL)
  t <- do.call(rbind, parts)
  t$label <- mapply(function(v, l) ic_row_label(res$varmap, v, l, res$labels), t$var, t$level)
  t$exposure <- t$var == res$exposure
  t$engine_label <- unname(IC_ENGINE_SHORT[t$engine])
  t
}

.ic_model_name <- function(tn) sub("^model", "Model ", tn)

# ---------------------------------------------------------------- tables ---

# Survival at fixed times: interval-censored (Turnbull) or delayed-entry (Kaplan-Meier).
ic_table_survival <- function(res, digits = 1) {
  if (identical(res$mode, "interval")) {
    tb <- res$npmle$table
    disp <- data.frame(Group = tb$group,
                       Time = sprintf("%s %s", format(tb$time, trim = TRUE), .ic_unit(res)),
                       N = format(tb$n, big.mark = ","),
                       `Survival (CI)` = .ic_pct_ci(tb$surv, tb$ci_low, tb$ci_high, digits),
                       `Identified bounds` = ifelse(abs(tb$bound_high - tb$bound_low) < 5e-4, "point-identified",
                                                    sprintf("%s to %s", .ic_pct(tb$bound_low, digits), .ic_pct(tb$bound_high, digits))),
                       check.names = FALSE, stringsAsFactors = FALSE)
    names(disp)[4] <- sprintf("Survival (%s%% CI)", ic_ci_pct(res$alpha))
    csv <- tb
  } else {
    tb <- res$km$table
    disp <- data.frame(Group = tb$group,
                       Time = sprintf("%s %s", format(tb$time, trim = TRUE), .ic_unit(res)),
                       `At risk` = format(tb$n_risk, big.mark = ","),
                       `Survival (CI)` = .ic_pct_ci(tb$surv, tb$ci_low, tb$ci_high, digits),
                       check.names = FALSE, stringsAsFactors = FALSE)
    names(disp)[4] <- sprintf("Survival (%s%% CI)", ic_ci_pct(res$alpha))
    csv <- tb
  }
  list(csv = csv, disp = disp)
}

ic_survival_footnote <- function(res) {
  if (identical(res$mode, "interval")) {
    c("Turnbull non-parametric maximum likelihood estimate. A survival probability at a time that falls inside a Turnbull interval is not determined by the data; the lower and upper bound are shown and the estimate uses the mass at the interval midpoint.",
      sprintf("Confidence intervals are pointwise percentile bootstrap intervals (%d resamples, seed %d). The nonparametric bootstrap is not guaranteed to be consistent for the Turnbull estimator; treat the intervals as descriptive.",
              res$n_boot, res$seed),
      if (!is.null(res$npmle$note)) res$npmle$note)
  } else {
    c("Kaplan-Meier estimate with delayed entry: a participant is in the risk set only from the entry time onwards.",
      "At risk = participants with entry before, and exit at or after, the stated time.")
  }
}

# Hazard ratios (and, for the delayed-entry route, the entry-ignored comparison).
ic_table_hr <- function(res, digits = 2) {
  t <- res$tidy_all
  t <- t[t$engine %in% IC_HR_ENGINES, , drop = FALSE]
  if (!nrow(t)) return(NULL)
  t <- t[order(match(t$tier, names(res$tiers)), match(t$engine, IC_HR_ENGINES)), , drop = FALSE]
  disp <- data.frame(Model = .ic_model_name(t$tier), Engine = t$engine_label, Variable = t$label,
                     `HR (CI)` = .ic_est_ci(t$ratio, t$ci_low, t$ci_high, digits),
                     P = .ic_pbare(t$p_value), check.names = FALSE, stringsAsFactors = FALSE)
  names(disp)[4] <- sprintf("HR (%s%% CI)", ic_ci_pct(res$alpha))
  list(csv = t[, c("tier", "engine", "var", "level", "label", "exposure", "est", "se", "ratio", "ci_low", "ci_high", "p_value")],
       disp = disp)
}

ic_hr_footnote <- function(res) {
  c("HR = hazard ratio for the event; above 1 means a higher hazard, that is an earlier event. CI = confidence interval.",
    if (identical(res$mode, "interval")) {
      c("Weibull PH: hazard ratio = exp(-coefficient / scale) from the accelerated failure time parameterisation, with a delta-method interval.",
        if (isTRUE(res$sp_ran)) sprintf("Semi-parametric PH: bootstrap standard error (%d resamples), Wald interval on the log scale.", res$n_boot)
        else "The semi-parametric engine was not run (see the QC report).",
        "Midpoint Cox: event time imputed at the interval midpoint; its standard error is too small, see the comparison table.")
    } else {
      "Cox model with delayed entry uses the counting-process form Surv(entry, exit, event); the entry-ignored model is a sensitivity analysis that treats the entry time as time zero and is expected to be biased."
    })
}

# Accelerated failure time (time-ratio) models.
ic_table_aft <- function(res, digits = 2) {
  t <- res$tidy_all
  if (is.null(t)) return(NULL)
  t <- t[t$engine %in% IC_AFT_ENGINES, , drop = FALSE]
  if (!nrow(t)) return(NULL)
  t <- t[order(match(t$tier, names(res$tiers)), match(t$engine, IC_AFT_ENGINES)), , drop = FALSE]
  disp <- data.frame(Model = .ic_model_name(t$tier), Distribution = sub(" accelerated failure time", "", IC_ENGINE_LABEL[t$engine]),
                     Variable = t$label, `Time ratio (CI)` = .ic_est_ci(t$ratio, t$ci_low, t$ci_high, digits),
                     P = .ic_pbare(t$p_value), check.names = FALSE, stringsAsFactors = FALSE)
  names(disp)[4] <- sprintf("Time ratio (%s%% CI)", ic_ci_pct(res$alpha))
  list(csv = t[, c("tier", "engine", "var", "level", "label", "exposure", "est", "se", "ratio", "ci_low", "ci_high", "p_value")],
       disp = disp)
}

ic_aft_footnote <- function(res) {
  c("Time ratio (acceleration factor) = exp(coefficient). Above 1 means a LATER event, that is longer survival; this is the opposite direction to a hazard ratio above 1.",
    "Estimated by maximum likelihood on the interval-censored likelihood (survival::survreg).")
}

ic_table_aic <- function(res) {
  a <- res$aic
  if (is.null(a) || !nrow(a)) return(NULL)
  a <- a[order(match(a$tier, names(res$tiers)), a$aic), , drop = FALSE]
  a$delta_aic <- stats::ave(a$aic, a$tier, FUN = function(x) x - min(x))
  disp <- data.frame(Model = .ic_model_name(a$tier), Distribution = unname(IC_DISTS[a$dist]),
                     `Log-likelihood` = .ic_n(a$loglik, 1), Parameters = a$npar, AIC = .ic_n(a$aic, 1),
                     `Delta AIC` = .ic_n(a$delta_aic, 1), Scale = .ic_n(a$scale, 3),
                     check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = a, disp = disp)
}

ic_table_midpoint <- function(res, digits = 2) {
  m <- res$midpoint_cmp
  if (is.null(m) || !nrow(m)) return(NULL)
  disp <- data.frame(
    Model = .ic_model_name(m$tier), Exposure = m$label,
    `Interval-censored estimate` = sprintf("%s: %s", m$engine_short, .ic_est_ci(m$ic_ratio, m$ic_low, m$ic_high, digits)),
    `Midpoint Cox` = .ic_est_ci(m$mid_ratio, m$mid_low, m$mid_high, digits),
    `SE of log HR, interval-censored` = .ic_n(m$ic_se, 3), `SE of log HR, midpoint` = .ic_n(m$mid_se, 3),
    `SE ratio (midpoint / interval-censored)` = .ic_n(m$mid_se / m$ic_se, 2),
    check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = m, disp = disp)
}

ic_midpoint_footnote <- function(res) {
  c("Midpoint imputation treats an interval-censored time as if it had been observed exactly at the interval midpoint. It understates the standard error and can bias the hazard ratio (Lindsey and Ryan 1998); it is shown as a sensitivity analysis only.",
    "Where the midpoint standard error is smaller than the interval-censored one, the extra precision is an artefact of the imputation, not information in the data.")
}

ic_table_group_test <- function(res) {
  g <- res$group_test
  if (is.null(g)) return(NULL)
  csv <- data.frame(method = g$method, link = g$link, statistic = g$statistic, df = g$df, p_value = g$p_value,
                    p_asymptotic = g$p_asymptotic, n_perm = g$n_perm, n = g$n, groups = g$groups, stringsAsFactors = FALSE)
  disp <- data.frame(Test = ucfirst(g$method),
                     Statistic = if (is.finite(g$statistic)) .ic_n(g$statistic, 2) else "NA",
                     `Degrees of freedom` = if (is.finite(g$df)) as.character(g$df) else "--",
                     P = .ic_pbare(g$p_value), stringsAsFactors = FALSE, check.names = FALSE)
  list(csv = csv, disp = disp)
}

ic_table_risk <- function(res) {
  r <- res$risk_table
  if (is.null(r) || !nrow(r)) return(NULL)
  disp <- data.frame(Group = r$group, Time = format(r$time, trim = TRUE), `At risk after entry` = format(r$n_risk, big.mark = ","),
                     check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = r, disp = disp)
}

# ------------------------------------------------------------ effect table ---

ic_effect_table <- function(res) {
  et <- NULL
  t <- res$tidy_all
  if (is.null(t)) .ic_stop("MS_MODEL_FAILED", "no model produced an estimate.")
  for (i in seq_len(nrow(t))) {
    eng <- t$engine[i]
    is_hr <- eng %in% IC_HR_ENGINES
    nev <- res$n_events
    et <- add_effect_rows(
      et, term = t$var[i], analysis_id = paste(t$tier[i], eng, sep = "_"),
      effect_type = if (is_hr) "HR" else "other",
      estimate = t$ratio[i], level = t$level[i], ci_low = t$ci_low[i], ci_high = t$ci_high[i],
      ci_level = 1 - res$alpha, p_value = t$p_value[i], n_unweighted = as.integer(res$n_complete),
      n_events = as.integer(nev), weighted = FALSE,
      test_name = switch(eng, sp = "icenReg::ic_sp (bootstrap SE)", weibull_ph = "survival::survreg weibull (PH re-parameterisation)",
                         weibull_aft = "survival::survreg weibull (AFT)", lognormal = "survival::survreg lognormal (AFT)",
                         loglogistic = "survival::survreg loglogistic (AFT)", midpoint = "survival::coxph on midpoint times",
                         cox_entry = "survival::coxph (delayed entry)", cox_naive = "survival::coxph (entry ignored)"),
      model_spec_hash = res$tiers[[t$tier[i]]]$hash,
      notes = switch(eng,
                     sp = "hazard ratio, semi-parametric proportional hazards, interval-censored likelihood",
                     weibull_ph = "hazard ratio from the Weibull PH re-parameterisation exp(-coef/scale), delta-method CI",
                     weibull_aft = "time ratio exp(coef) above 1 = longer survival",
                     lognormal = "time ratio exp(coef) above 1 = longer survival",
                     loglogistic = "time ratio exp(coef) above 1 = longer survival",
                     midpoint = "sensitivity analysis: midpoint imputation understates the SE (Lindsey and Ryan 1998)",
                     cox_entry = "hazard ratio with delayed entry (left truncation) handled in the risk set",
                     cox_naive = "sensitivity analysis: delayed entry ignored; expected to be biased"),
      contrast = switch(eng, sp = "ph_semiparametric", weibull_ph = "ph_weibull", midpoint = "ph_midpoint_sensitivity",
                        cox_entry = "ph_cox_delayed_entry", cox_naive = "ph_cox_entry_ignored", "time_ratio"),
      validate = FALSE)
  }
  v <- validate_effect_table(et)
  if (!isTRUE(v$ok)) {
    .ic_stop("MS_SCHEMA_INVALID", paste("the effect table failed validation:", paste(v$errors, collapse = "; ")))
  }
  et
}

# --------------------------------------------------------------- figures ---

# Rectangles (Turnbull intervals), flat segments and vertical drops for the
# step curve of one NPMLE fit.
ic_turnbull_geoms <- function(f, xmax, group) {
  o <- order(f$q, f$r); q <- f$q[o]; r <- f$r[o]; p <- f$mass[o]
  k <- p > 1e-8
  q <- q[k]; r <- r[k]; p <- p[k]
  cum <- cumsum(p); s_before <- 1 - c(0, cum[-length(cum)]); s_after <- 1 - cum
  segs <- list(); rects <- list(); verts <- list(); x0 <- 0
  for (j in seq_along(q)) {
    if (q[j] > x0) segs[[length(segs) + 1]] <- data.frame(x = x0, xend = q[j], y = s_before[j], group = group)
    rr <- if (is.finite(r[j])) r[j] else xmax
    if (rr > q[j]) {
      rects[[length(rects) + 1]] <- data.frame(xmin = q[j], xmax = rr, ymin = s_after[j], ymax = s_before[j], group = group)
    } else {
      verts[[length(verts) + 1]] <- data.frame(x = q[j], y = s_before[j], yend = s_after[j], group = group)
    }
    x0 <- rr
  }
  if (length(s_after) && x0 < xmax) segs[[length(segs) + 1]] <- data.frame(x = x0, xend = xmax, y = s_after[length(s_after)], group = group)
  bind <- function(l) if (length(l)) do.call(rbind, l) else NULL
  list(segs = bind(segs), rects = bind(rects), verts = bind(verts))
}

ic_fig_turnbull <- function(res, path) {
  fits <- res$npmle$fits
  fin <- unlist(lapply(fits, function(f) c(f$q, f$r[is.finite(f$r)])))
  xmax <- max(fin) * 1.02
  geoms <- lapply(names(fits), function(g) ic_turnbull_geoms(fits[[g]], xmax, g))
  gather <- function(nm) { l <- lapply(geoms, `[[`, nm); l <- l[!vapply(l, is.null, logical(1))]; if (length(l)) do.call(rbind, l) else NULL }
  segs <- gather("segs"); rects <- gather("rects"); verts <- gather("verts")
  lv <- names(fits)
  pal <- stats::setNames(grDevices::hcl.colors(max(3, length(lv)), "Dark 3")[seq_along(lv)], lv)
  mk <- function(x) { if (!is.null(x)) x$group <- factor(x$group, levels = lv); x }
  segs <- mk(segs); rects <- mk(rects); verts <- mk(verts)
  g <- ggplot2::ggplot()
  if (!is.null(rects)) g <- g + ggplot2::geom_rect(data = rects, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = group, colour = group),
                                                    alpha = 0.20, linewidth = 0.4)
  if (!is.null(segs)) g <- g + ggplot2::geom_segment(data = segs, ggplot2::aes(x = x, xend = xend, y = y, yend = y, colour = group), linewidth = 0.9)
  if (!is.null(verts)) g <- g + ggplot2::geom_segment(data = verts, ggplot2::aes(x = x, xend = x, y = y, yend = yend, colour = group), linewidth = 0.9)
  g <- g +
    ggplot2::scale_colour_manual(values = pal, name = if (length(lv) > 1) ic_label(res$labels, res$exposure) else NULL, drop = FALSE) +
    ggplot2::scale_fill_manual(values = pal, guide = "none", drop = FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(v) sprintf("%d%%", round(100 * v)), expand = c(0.01, 0)) +
    ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, xmax)) +
    ggplot2::labs(x = sprintf("Time (%s)", .ic_unit(res)), y = "Survival probability",
                  title = "Turnbull non-parametric survival estimate",
                  caption = paste0("Shaded rectangles are the Turnbull intervals: the data say how much probability lies inside each, not where.\n",
                                   "The curve is flat outside them and is not drawn through them.")) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = if (length(lv) > 1) "right" else "none",
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8, colour = "grey30"))
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, plot = g, width = 7.2, height = 4.6, dpi = 300, bg = "white")
  invisible(g)
}

# Kaplan-Meier with delayed entry and the number-at-risk table beneath it.
# The time axis starts at the earliest entry time (on an age scale the curve
# is not informative before anyone has entered), and the at-risk numbers are
# printed at the axis breaks, so the table lines up with the curves.
ic_fig_km_entry <- function(res, path) {
  cv <- res$km$curves
  lv <- res$km$levels
  pal <- stats::setNames(grDevices::hcl.colors(max(3, length(lv)), "Dark 3")[seq_along(lv)], lv)
  cv$group <- factor(cv$group, levels = lv)
  x0 <- res$entry_min; x1 <- max(cv$time)
  brk <- pretty(c(x0, x1), n = 6); brk <- brk[brk >= x0 & brk <= x1]
  g <- ggplot2::ggplot(cv, ggplot2::aes(x = time, y = surv, colour = group)) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = pal, name = if (length(lv) > 1) ic_label(res$labels, res$exposure) else NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = function(v) sprintf("%d%%", round(100 * v))) +
    ggplot2::scale_x_continuous(breaks = brk) +
    ggplot2::coord_cartesian(xlim = c(x0, x1)) +
    ggplot2::labs(x = sprintf("Time (%s)", .ic_unit(res)), y = "Survival probability",
                  title = "Kaplan-Meier estimate with delayed entry",
                  caption = "Participants enter the risk set at their entry time; the numbers at risk below count the risk set after entry.") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = if (length(lv) > 1) "right" else "none",
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8, colour = "grey30"))
  rt <- res$risk_table
  if (!is.null(rt) && nrow(rt) && ic_pkg_ok("patchwork")) {
    rt$group <- factor(rt$group, levels = rev(lv))
    tb <- ggplot2::ggplot(rt, ggplot2::aes(x = time, y = group, label = n_risk)) +
      ggplot2::geom_text(size = 3.2) +
      ggplot2::scale_x_continuous(breaks = brk) +
      ggplot2::coord_cartesian(xlim = c(x0, x1)) +
      ggplot2::labs(x = NULL, y = NULL, title = "Number at risk after entry") +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 9))
    comb <- patchwork::wrap_plots(g, tb, ncol = 1, heights = c(3.2, 0.5 + 0.35 * length(lv)))
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, plot = comb, width = 7.2, height = 5.0 + 0.2 * length(lv), dpi = 300, bg = "white")
  } else {
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, plot = g, width = 7.2, height = 4.6, dpi = 300, bg = "white")
  }
  invisible(g)
}

ic_fig_forest <- function(res, path) {
  t <- res$tidy_all
  t <- t[t$tier == res$primary & t$engine %in% IC_HR_ENGINES & !is.na(t$ratio), , drop = FALSE]
  if (!nrow(t)) stop("no hazard ratio to draw")
  lv <- unique(t$engine_label)
  d <- data.frame(term = t$label, label = t$label, estimate = t$ratio, ci_low = t$ci_low, ci_high = t$ci_high,
                  n_unweighted = as.integer(res$n_complete), row_type = "level", panel = factor(t$engine_label, levels = lv),
                  stringsAsFactors = FALSE)
  cv <- setdiff(res$tiers[[res$primary]]$vars, res$exposure)
  fp <- forest_plot(d, preset = "multi-model", ratio = TRUE, effect_label = "HR (95% CI)",
                    title = sprintf("Hazard ratios, %s", .ic_model_name(res$primary)),
                    legend_name = "Engine", legend_position = if (length(lv) > 1) "right" else "none",
                    first_col_header = "Predictor", xlab = sprintf("Hazard ratio (%s%% CI)", ic_ci_pct(res$alpha)),
                    footnote = sprintf("%s adjusted for %s. HR above 1: higher hazard (earlier event).", .ic_model_name(res$primary),
                                       if (length(cv)) oxford(vapply(cv, ic_label, character(1), labels = res$labels)) else "no covariates"))
  save_forest(fp, path)
  invisible(fp)
}

# ---------------------------------------------------------------- prose ---

.ic_ref_text <- function(res) {
  vm <- res$varmap[res$varmap$type == "factor", , drop = FALSE]
  if (!nrow(vm)) return(NULL)
  sprintf("Reference categories were %s.", oxford(sprintf("%s for %s", vm$ref, vapply(vm$var, ic_label, character(1), labels = res$labels))))
}

.ic_tier_text <- function(res) {
  vapply(names(res$tiers), function(tn) {
    cv <- setdiff(res$tiers[[tn]]$vars, res$exposure)
    sprintf("%s (%s)", .ic_model_name(tn),
            if (length(cv)) paste0("exposure plus ", oxford(vapply(cv, ic_label, character(1), labels = res$labels)))
            else "exposure only, unadjusted")
  }, character(1))
}

ic_draft_methods <- function(res, digits = 2) {
  ex_lab <- ic_label(res$labels, res$exposure)
  unit <- .ic_unit(res)
  p <- character(0)
  if (identical(res$mode, "interval")) {
    ct <- res$row_counts
    p <- c(p, sprintf(paste0("The event time was interval-censored: for each participant the event was known only to have occurred between two examination times, (L, R], ",
                             "because the event status was assessed at scheduled visits and not continuously. Of %s participants, %s had an event time known to lie in an interval, ",
                             "%s were left-censored (event before the first visit), %s were right-censored (no event at the last visit) and %s had an exactly observed event time. ",
                             "A hazard ratio above 1 indicates a higher hazard, that is an earlier event."),
                      format(res$n_complete, big.mark = ","), format(ct[["interval"]], big.mark = ","), format(ct[["left"]], big.mark = ","),
                      format(ct[["right"]], big.mark = ","), format(ct[["exact"]], big.mark = ",")))
    p <- c(p, sprintf(paste0("Survival was estimated non-parametrically with the Turnbull non-parametric maximum likelihood estimator, computed by the self-consistency (EM) algorithm on the innermost ",
                             "intervals and cross-checked against survival::survfit%s. Because the estimator places probability inside the Turnbull intervals but not at a particular time, ",
                             "the curves are drawn as step functions with the Turnbull intervals shaded, and survival at a fixed time that falls inside an interval is reported with its identified lower and upper bound. ",
                             "Pointwise %s%% confidence intervals are percentile intervals from %d bootstrap resamples (seed %d)."),
                      if (isTRUE(res$crosscheck$ok)) sprintf(" (largest absolute difference in cumulative probability %.1g)", res$crosscheck$max_abs) else "",
                      ic_ci_pct(res$alpha), res$n_boot, res$seed))
    if (!is.null(res$group_test)) {
      p <- c(p, sprintf("Survival in the groups defined by %s was compared with the %s; %s",
                        ex_lab, res$group_test$method,
                        if (grepl("permutation", res$group_test$link, fixed = TRUE))
                          sprintf("the P value comes from %d random permutations of the group labels, which assumes that the inspection process is the same in every group.", res$group_test$n_perm)
                        else "the P value is the one the routine reports."))
    }
    p <- c(p, sprintf(paste0("The exposure was %s. Hazard ratios were estimated with a Weibull proportional hazards model fitted by maximum likelihood to the interval-censored likelihood ",
                             "(survival::survreg); the hazard ratio is exp(-b/scale) from the accelerated failure time parameterisation, with delta-method confidence intervals. ",
                             "Lognormal and loglogistic accelerated failure time models were fitted in the same way and are reported as time ratios (above 1: longer survival), ",
                             "and the three families were compared by Akaike's information criterion. %s",
                             "Midpoint imputation sensitivity: a Cox proportional hazards model was also fitted to event times imputed at the midpoint of each interval ",
                             "(the left end for right-censored times); it is shown beside the interval-censored estimates only to illustrate that midpoint imputation understates the standard error and can bias the hazard ratio."),
                      ex_lab,
                      if (isTRUE(res$sp_ran)) sprintf("The semi-parametric proportional hazards model (icenReg::ic_sp), which leaves the baseline hazard unspecified, was fitted with bootstrap standard errors (%d resamples, seed %d). ", res$n_boot, res$seed)
                      else "The semi-parametric proportional hazards model could not be fitted because the icenReg package was not available, so the Weibull model is the primary hazard ratio. "))
  } else {
    p <- c(p, sprintf(paste0("Follow-up started at an entry time that differed between participants (delayed entry, left truncation), so each participant contributed to the risk set only from their entry time ",
                             "to their exit time; time was measured on %s. Survival was estimated with the Kaplan-Meier method for delayed entry (survival::survfit with the ",
                             "counting-process form Surv(entry, exit, event)), and the number at risk after entry is reported at each evaluation time. Hazard ratios come from a Cox proportional hazards ",
                             "model in the same counting-process form (Efron handling of ties). As a sensitivity analysis the Cox model was refitted ignoring the entry times, which is expected to be biased."),
                      res$time_scale_text))
    if (!is.null(res$group_test)) {
      p <- c(p, sprintf("Groups were compared with the %s.", res$group_test$method))
    }
    p <- c(p, sprintf("The exposure was %s.", ex_lab))
  }
  p <- c(p, sprintf("The models were: %s.", paste(.ic_tier_text(res), collapse = "; ")), .ic_ref_text(res))
  p <- c(p, sprintf("Wald %s%% confidence intervals and two-sided P values are reported.", ic_ci_pct(res$alpha)))
  if (res$n_input - res$n_complete > 0) {
    p <- c(p, missing_data_statement(vapply(c(res$exposure, setdiff(res$varmap$var, res$exposure)), ic_label, character(1), labels = res$labels),
                                     res$n_input - res$n_complete, res$n_input))
  } else {
    p <- c(p, sprintf("There were no missing values in the %s analysed participants.", format(res$n_input, big.mark = ",")))
  }
  pk <- c("survival", if (isTRUE(res$sp_ran)) "icenReg", "ggplot2")
  p <- c(p, software_statement(pk, res$alpha))
  c("## Statistical methods", "", paste(p[nzchar(p)], collapse = " "), "")
}

.ic_dir <- function(est, lo, hi, hi_word, lo_word) {
  if (is.finite(lo) && is.finite(hi) && lo > 1) hi_word
  else if (is.finite(lo) && is.finite(hi) && hi < 1) lo_word
  else "with an interval that includes 1, so no clear difference"
}

ic_draft_results <- function(res, digits = 2) {
  ex_lab <- ic_label(res$labels, res$exposure)
  unit <- .ic_unit(res)
  par <- character(0)
  t <- res$tidy_all
  k <- match(res$exposure, res$varmap$var)
  per_unit <- identical(res$varmap$type[k], "continuous")
  ex_rows <- function(engine, tier = res$primary) {
    x <- t[t$tier == tier & t$engine == engine & t$var == res$exposure, , drop = FALSE]
    if (nrow(x)) x else NULL
  }
  contrast <- function(i, rows) {
    if (per_unit) sprintf("each 1-unit increase in %s", ex_lab)
    else sprintf("%s = %s compared with %s", ex_lab, rows$level[i], res$varmap$ref[k])
  }
  sentence_for <- function(engine, name) {
    r <- ex_rows(engine)
    if (is.null(r)) return(NULL)
    paste(vapply(seq_len(nrow(r)), function(i) {
      sprintf("In %s (%s), %s was associated with %s hazard of the event (HR %s, %s%% CI %s; %s)",
              .ic_model_name(res$primary), name, contrast(i, r),
              if (is.finite(r$ci_low[i]) && r$ci_low[i] > 1) "a higher" else if (is.finite(r$ci_high[i]) && r$ci_high[i] < 1) "a lower" else "no clearly different",
              .ic_n(r$ratio[i], digits), ic_ci_pct(res$alpha), .ic_ci(r$ci_low[i], r$ci_high[i], digits), .ic_pp(r$p_value[i]))
    }, character(1)), collapse = ". ")
  }
  if (identical(res$mode, "interval")) {
    ct <- res$row_counts
    par <- c(par, sprintf("%s participants contributed to the analysis%s; %s had an event known to lie in an interval or before the first visit, %s were right-censored and %s had an exact event time.",
                          format(res$n_complete, big.mark = ","),
                          if (res$n_input > res$n_complete) sprintf(" (%s of %s excluded for missing data)",
                                                                  format(res$n_input - res$n_complete, big.mark = ","), format(res$n_input, big.mark = ",")) else "",
                          format(ct[["interval"]] + ct[["left"]], big.mark = ","), format(ct[["right"]], big.mark = ","), format(ct[["exact"]], big.mark = ",")))
    tb <- res$npmle$table
    if (!is.null(tb) && nrow(tb)) {
      tt <- res$npmle$report_time
      sel <- tb[abs(tb$time - tt) < 1e-9, , drop = FALSE]
      if (nrow(sel)) {
        par <- c(par, sprintf("The Turnbull estimate of survival at %s %s was %s.", format(tt), unit,
                              paste(sprintf("%s in %s", .ic_pct_ci(sel$surv, sel$ci_low, sel$ci_high), sel$group), collapse = "; ")))
      }
    }
    gt <- res$group_test
    if (!is.null(gt)) {
      par <- c(par, sprintf("The groups differed %s (%s%s).",
                            if (is.finite(gt$p_value) && gt$p_value < res$alpha) "in survival" else "no more than chance would explain",
                            .ic_pp(gt$p_value), if (is.finite(gt$statistic) && is.finite(gt$df)) sprintf("; generalised log-rank statistic %.2f on %d df", gt$statistic, gt$df) else ""))
    }
    s1 <- sentence_for("sp", "semi-parametric")
    s2 <- sentence_for("weibull_ph", "Weibull proportional hazards")
    par <- c(par, paste0(c(s1, s2)[!vapply(c(s1, s2), is.null, logical(1))], collapse = ". "))
    par[length(par)] <- paste0(par[length(par)], ".")
    a <- res$aic
    if (!is.null(a) && nrow(a)) {
      pa <- a[a$tier == res$primary, , drop = FALSE]
      pa <- pa[order(pa$aic), , drop = FALSE]
      par <- c(par, sprintf("By Akaike's information criterion the %s distribution fitted best in %s (AIC %s); the Weibull model had AIC %s.",
                            IC_DIST_PROSE[[pa$dist[1]]], .ic_model_name(res$primary), .ic_n(pa$aic[1], 1),
                            .ic_n(pa$aic[pa$dist == "weibull"], 1)))
    }
    mc <- res$midpoint_cmp
    if (!is.null(mc) && nrow(mc)) {
      m1 <- mc[1, ]
      par <- c(par, sprintf("The midpoint-imputation Cox model gave an exposure hazard ratio of %s (%s%% CI %s) against %s (%s) from the interval-censored %s model, with a standard error of the log hazard ratio of %s against %s (ratio %s); midpoint imputation therefore %s, and it is shown as a sensitivity analysis only.",
                            .ic_n(m1$mid_ratio, digits), ic_ci_pct(res$alpha), .ic_ci(m1$mid_low, m1$mid_high, digits),
                            .ic_n(m1$ic_ratio, digits), .ic_ci(m1$ic_low, m1$ic_high, digits), m1$engine_short,
                            .ic_n(m1$mid_se, 3), .ic_n(m1$ic_se, 3), .ic_n(m1$mid_se / m1$ic_se, 2),
                            if (m1$mid_se < m1$ic_se) "understated the uncertainty" else "did not understate the uncertainty in this data set"))
    }
  } else {
    par <- c(par, sprintf("%s participants contributed to the analysis%s, with %s events; %s had an entry time above zero.",
                          format(res$n_complete, big.mark = ","),
                          if (res$n_input > res$n_complete) sprintf(" (%s of %s excluded for missing data)",
                                                                  format(res$n_input - res$n_complete, big.mark = ","), format(res$n_input, big.mark = ",")) else "",
                          format(res$n_events, big.mark = ","), format(res$n_delayed, big.mark = ",")))
    if (!is.null(res$risk_first)) {
      par <- c(par, sprintf("%d participants were at risk at the first event time (%s %s).", res$risk_first$n_risk, format(res$risk_first$time, digits = 4), unit))
    }
    tb <- res$km$table
    if (!is.null(tb) && nrow(tb)) {
      tt <- res$km$report_time
      sel <- tb[abs(tb$time - tt) < 1e-9, , drop = FALSE]
      if (nrow(sel)) par <- c(par, sprintf("Kaplan-Meier survival with delayed entry at %s %s was %s.", format(tt), unit,
                                           paste(sprintf("%s in %s", .ic_pct_ci(sel$surv, sel$ci_low, sel$ci_high), sel$group), collapse = "; ")))
    }
    s1 <- sentence_for("cox_entry", "delayed entry handled in the risk set")
    if (!is.null(s1)) par <- c(par, paste0(s1, "."))
    r2 <- ex_rows("cox_naive"); r1 <- ex_rows("cox_entry")
    if (!is.null(r1) && !is.null(r2)) {
      par <- c(par, sprintf("Ignoring the entry times gave an exposure hazard ratio of %s (%s%% CI %s) compared with %s with delayed entry handled correctly.",
                            .ic_n(r2$ratio[1], digits), ic_ci_pct(res$alpha), .ic_ci(r2$ci_low[1], r2$ci_high[1], digits), .ic_n(r1$ratio[1], digits)))
    }
    gt <- res$group_test
    if (!is.null(gt)) par <- c(par, sprintf("The score (log-rank) test with delayed entry gave %s.", .ic_pp(gt$p_value)))
  }
  c("## Results", "", paste(par[nzchar(par)], collapse = " "), "")
}
