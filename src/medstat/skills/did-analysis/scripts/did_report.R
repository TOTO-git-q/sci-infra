#!/usr/bin/env Rscript
# did_report.R -- tables, figures and drafted prose for did-analysis.
#
# Every number in the drafted Methods and Results is read from the results
# object `res` that the estimation layer filled; nothing is typed by hand.
# Reader-facing text is English only. ASCII only on purpose.
#
# Shared helpers expected to be sourced before this file: render_md.R
# (format_p, render_md_table), report_engine.R (fmt_p, oxford, software_statement,
# missing_data_statement), effect_table.R.

# ------------------------------------------------------------- formatting ---

.dd_n <- function(x, digits = 2) {
  vapply(x, function(v) if (!is.finite(v)) "NA" else formatC(v, format = "f", digits = digits), character(1))
}
.dd_ci <- function(lo, hi, digits = 2) {
  ifelse(is.finite(lo) & is.finite(hi), sprintf("%s to %s", .dd_n(lo, digits), .dd_n(hi, digits)), "NA")
}
.dd_est_ci <- function(est, lo, hi, digits = 2) {
  ifelse(is.finite(est), sprintf("%s (%s)", .dd_n(est, digits), .dd_ci(lo, hi, digits)), "NA")
}
.dd_pp <- function(p) vapply(p, fmt_p, character(1), style = "full")   # prose: "P < 0.001" / "P = 0.034"
.dd_pbare <- function(p) format_p(p, style = "generic")                 # tables

# digits for an estimate: a proportion difference needs one more place
.dd_dig <- function(row, digits) if (identical(row$effect_type, "prop_diff")) digits + 1 else digits

.dd_scale_name <- function(row) {
  switch(row$effect_type, beta = "difference", prop_diff = "difference in proportions",
         OR = "ratio of odds ratios", IRR = "ratio of rate ratios", "estimate")
}

# --------------------------------------------------------------- the table ---

dd_table_main <- function(res, digits = 2) {
  rows <- res$main_rows
  one <- function(r) {
    bp <- if (!is.null(r$boot) && isTRUE(r$boot$ok)) r$boot$p_value else NA_real_
    data.frame(
      analysis_id = r$id, analysis = r$label, estimator = r$estimator, role = r$role,
      outcome_type = r$outcome_type, effect_type = r$effect_type,
      estimate = r$estimate, se = r$se, se_scale = if (identical(r$scale, "ratio")) "log" else "coefficient",
      ci_low = r$ci_low, ci_high = r$ci_high, ci_level = 1 - res$alpha, p_value = r$p_value,
      p_wild_bootstrap = bp, wild_bootstrap_reps = if (is.finite(bp)) r$boot$B else NA_integer_,
      n_obs = r$n_obs, n_units = r$n_units, n_treated_units = r$n_treated_units,
      n_periods = r$n_periods, n_clusters = r$n_clusters, se_type = r$se_type,
      notes = paste(r$notes, collapse = "; "), stringsAsFactors = FALSE)
  }
  csv <- do.call(rbind, lapply(rows, one)); rownames(csv) <- NULL
  disp <- data.frame(
    Analysis = sprintf("%s%s", csv$analysis, ifelse(csv$role == "primary", " [primary]", ifelse(csv$role == "comparison", " [comparison]", ""))),
    Effect = vapply(seq_len(nrow(csv)), function(i) switch(csv$effect_type[i], beta = "Difference", prop_diff = "Difference in proportions",
                                                           OR = "Ratio of odds ratios", IRR = "Ratio of rate ratios", "Estimate"), character(1)),
    check.names = FALSE, stringsAsFactors = FALSE)
  disp[[sprintf("Estimate (%s%% CI)", dd_ci_pct(res$alpha))]] <- vapply(seq_len(nrow(csv)), function(i) {
    r <- rows[[i]]; .dd_est_ci(csv$estimate[i], csv$ci_low[i], csv$ci_high[i], .dd_dig(r, digits))
  }, character(1))
  disp$P <- .dd_pbare(csv$p_value)
  disp[["Wild-bootstrap P"]] <- ifelse(is.finite(csv$p_wild_bootstrap), .dd_pbare(csv$p_wild_bootstrap), "--")
  disp[["Units (treated)"]] <- sprintf("%d (%d)", csv$n_units, csv$n_treated_units)
  disp$Periods <- csv$n_periods
  disp$Clusters <- csv$n_clusters
  disp[["Standard errors"]] <- csv$se_type
  list(csv = csv, disp = disp)
}

dd_main_footnote <- function(res) {
  f <- res$facts
  c(sprintf("CI = confidence interval. The estimates are from %s rows of %s units over %d periods%s.",
            format(f$n_complete, big.mark = ","), format(f$n_units, big.mark = ","), f$n_periods,
            if (f$n_input > f$n_complete) sprintf(" (%s rows excluded for missing data)", format(f$n_input - f$n_complete, big.mark = ",")) else ""),
    "Ratio estimates are exp(coefficient); the standard error column of the CSV is on the log scale for those rows.",
    if (isTRUE(res$use_cs)) "Adoption is staggered: the Callaway-Sant'Anna estimate is primary; the two-way fixed-effects estimate is a comparison and can be biased under heterogeneous effects.",
    if (isTRUE(f$weighted)) "Analytic weights were used; strata and primary sampling units were not modelled.")
}

dd_table_event <- function(res, digits = 2) {
  ev <- res$event
  if (is.null(ev)) return(NULL)
  one <- function(tab, est_name, scale) {
    data.frame(estimator = est_name, event_time = tab$k, label = tab$label, binned = tab$binned,
               estimate = tab$estimate, se = tab$se, se_scale = if (identical(scale, "ratio")) "log" else "coefficient",
               ci_low = tab$ci_low, ci_high = tab$ci_high, p_value = tab$p_value,
               reference = tab$k == -1L & is.na(tab$se), stringsAsFactors = FALSE)
  }
  parts <- list()
  if (!is.null(ev$cs)) parts[[1]] <- one(ev$cs$event, "Callaway-Sant'Anna", "difference")
  parts[[length(parts) + 1]] <- one(ev$twfe$table, if (isTRUE(res$use_cs)) "Two-way fixed effects (comparison)" else "Two-way fixed effects", ev$twfe$scale)
  csv <- do.call(rbind, parts); rownames(csv) <- NULL
  ratio <- identical(ev$twfe$scale, "ratio")
  dg <- if (identical(res$outcome_type, "binary")) digits + 1 else digits
  disp <- data.frame(Estimator = csv$estimator, `Period relative to treatment` = csv$label, check.names = FALSE, stringsAsFactors = FALSE)
  disp[[sprintf("%s (%s%% CI)", if (ratio) "Rate ratio" else "Difference", dd_ci_pct(res$alpha))]] <-
    ifelse(csv$reference, "0 (reference)" , .dd_est_ci(csv$estimate, csv$ci_low, csv$ci_high, dg))
  if (ratio) disp[[2 + 1]][csv$reference] <- "1 (reference)"
  disp$P <- ifelse(csv$reference, "--", .dd_pbare(csv$p_value))
  list(csv = csv, disp = disp)
}

dd_event_footnote <- function(res) {
  ev <- res$event
  jt <- function(t, nm) {
    if (isTRUE(t$ok)) sprintf("Joint test of the %d pre-treatment coefficients (%s): %s %.2f, %s.", t$n_leads %||% t$q, nm, t$stat_name, t$stat, .dd_pp(t$p_value))
    else sprintf("Joint test of the pre-treatment coefficients (%s) not available: %s.", nm, t$note %||% "no test")
  }
  c(sprintf("Period -1 is the reference; period 0 is the first treated period. Coefficients at periods before -1 are the parallel-trends diagnostic.%s",
            if (isTRUE(ev$twfe$binned_lo) || isTRUE(ev$twfe$binned_hi))
              sprintf(" End points of the two-way fixed-effects event study are binned (%s%s%s).",
                      if (isTRUE(ev$twfe$binned_lo)) sprintf("periods before %d are pooled", as.integer(ev$twfe$k_lo)) else "",
                      if (isTRUE(ev$twfe$binned_lo) && isTRUE(ev$twfe$binned_hi)) "; " else "",
                      if (isTRUE(ev$twfe$binned_hi)) sprintf("periods after %d are pooled", as.integer(ev$twfe$k_hi)) else "") else ""),
    if (!is.null(res$pretrend)) jt(res$pretrend, res$pretrend$estimator),
    if (!is.null(res$pretrend_twfe)) jt(res$pretrend_twfe, res$pretrend_twfe$estimator),
    if (isTRUE(res$use_cs)) "Callaway-Sant'Anna estimates are pointwise intervals; event times outside --max-lead/--max-lag are dropped, not pooled.")
}

dd_table_placebo <- function(res, digits = 2) {
  pl <- Filter(Negate(is.null), list(res$placebo$time, res$placebo$outcome))
  if (!length(pl)) return(NULL)
  csv <- do.call(rbind, lapply(pl, function(r) data.frame(
    analysis_id = r$id, analysis = r$label, effect_type = r$effect_type, estimate = r$estimate, se = r$se,
    ci_low = r$ci_low, ci_high = r$ci_high, ci_level = 1 - res$alpha, p_value = r$p_value,
    p_wild_bootstrap = if (!is.null(r$boot) && isTRUE(r$boot$ok)) r$boot$p_value else NA_real_,
    n_obs = r$n_obs, n_units = r$n_units, n_periods = r$n_periods, n_clusters = r$n_clusters,
    stringsAsFactors = FALSE)))
  rownames(csv) <- NULL
  disp <- data.frame(Placebo = csv$analysis, stringsAsFactors = FALSE)
  disp[[sprintf("Estimate (%s%% CI)", dd_ci_pct(res$alpha))]] <- vapply(seq_len(nrow(csv)), function(i)
    .dd_est_ci(csv$estimate[i], csv$ci_low[i], csv$ci_high[i], .dd_dig(pl[[i]], digits)), character(1))
  disp$P <- .dd_pbare(csv$p_value)
  disp[["Wild-bootstrap P"]] <- ifelse(is.finite(csv$p_wild_bootstrap), .dd_pbare(csv$p_wild_bootstrap), "--")
  disp[["Rows"]] <- csv$n_obs
  list(csv = csv, disp = disp)
}

# ---------------------------------------------------------- effect table ---

dd_effect_table <- function(res) {
  et <- NULL
  f <- res$facts
  hash <- dd_hash(list(f$n_complete, f$n_units, f$periods, f$outcome_type))
  tname <- function(r) switch(r$estimator, twfe = if (identical(r$outcome_type, "count")) "stats::glm quasipoisson + sandwich::vcovCL (HC1)"
                                              else "stats::lm + sandwich::vcovCL (HC1)",
                              twfe_logit = "stats::glm quasibinomial + sandwich::vcovCL (HC1)",
                              callaway_santanna = "did::att_gt + did::aggte", "did-analysis")
  add_row <- function(et, r, term, level = NA_character_, analysis_id = r$id, contrast, notes) {
    add_effect_rows(et, term = term, analysis_id = analysis_id, effect_type = r$effect_type, estimate = r$estimate,
                    level = level, ci_low = r$ci_low, ci_high = r$ci_high, ci_level = 1 - res$alpha, p_value = r$p_value,
                    n_unweighted = as.integer(r$n_obs), n_events = r$n_events, design_df = NA_real_,
                    weighted = isTRUE(f$weighted), test_name = tname(r), model_spec_hash = hash,
                    notes = notes, contrast = contrast, validate = FALSE)
  }
  for (r in res$main_rows) {
    et <- add_row(et, r, "Difference-in-differences", contrast = "did_att",
                  notes = paste(c(r$label, r$notes), collapse = "; "))
  }
  for (pr in Filter(Negate(is.null), list(res$placebo$time, res$placebo$outcome))) {
    et <- add_row(et, pr, "Placebo difference-in-differences", contrast = "placebo", notes = pr$label)
  }
  if (!is.null(res$event)) {
    add_ev <- function(et, tab, est_id, scale, tn, n_obs, n_ev) {
      tab <- tab[!is.na(tab$se), , drop = FALSE]
      for (i in seq_len(nrow(tab))) {
        r <- list(effect_type = if (identical(scale, "ratio")) "IRR" else if (identical(res$outcome_type, "binary")) "prop_diff" else "beta",
                  estimate = tab$estimate[i], ci_low = tab$ci_low[i], ci_high = tab$ci_high[i], p_value = tab$p_value[i],
                  n_obs = n_obs, n_events = n_ev, estimator = tn, outcome_type = res$outcome_type)
        et <- add_row(et, r, "Event time", level = tab$label[i], analysis_id = est_id, contrast = "event_time",
                      notes = "event-study coefficient relative to period -1")
      }
      et
    }
    n_ev <- if (identical(res$outcome_type, "binary")) as.integer(round(sum(res$y_all))) else NA_integer_
    et <- add_ev(et, res$event$twfe$table, "event_study_twfe", res$event$twfe$scale, "twfe", res$event$n_obs %||% res$event$twfe$n_obs, n_ev)
    if (!is.null(res$event$cs)) et <- add_ev(et, res$event$cs$event, "event_study_cs", "difference", "callaway_santanna", res$event$cs$n_cells, n_ev)
  }
  v <- validate_effect_table(et)
  if (!isTRUE(v$ok)) .dd_stop("MS_SCHEMA_INVALID", paste("the effect table failed validation:", paste(v$errors, collapse = "; ")))
  et
}

# --------------------------------------------------------------- figures ---

.dd_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption.position = "plot", plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
}

dd_fig_event <- function(res, path) {
  ev <- res$event
  if (is.null(ev)) return(invisible(NULL))
  ratio <- identical(ev$twfe$scale, "ratio")
  parts <- list()
  if (!is.null(ev$cs)) parts[[1]] <- data.frame(estimator = "Callaway-Sant'Anna", k = ev$cs$event$k, est = ev$cs$event$estimate,
                                                lo = ev$cs$event$ci_low, hi = ev$cs$event$ci_high, stringsAsFactors = FALSE)
  nm2 <- if (isTRUE(res$use_cs)) "Two-way fixed effects (comparison)" else "Two-way fixed effects"
  tw <- ev$twfe$table
  parts[[length(parts) + 1]] <- data.frame(estimator = nm2, k = tw$k, est = tw$estimate, lo = tw$ci_low, hi = tw$ci_high, stringsAsFactors = FALSE)
  dd <- do.call(rbind, parts)
  dd$estimator <- factor(dd$estimator, levels = unique(dd$estimator))
  null_v <- if (ratio) 1 else 0
  pos <- ggplot2::position_dodge(width = if (nlevels(dd$estimator) > 1) 0.5 else 0)
  cols <- c("#0072B2", "#D55E00")[seq_len(nlevels(dd$estimator))]
  g <- ggplot2::ggplot(dd, ggplot2::aes(x = k, y = est, colour = estimator)) +
    ggplot2::geom_hline(yintercept = null_v, colour = "grey45", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = -0.5, colour = "grey45", linetype = "dashed", linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.18, linewidth = 0.5, position = pos, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.2, position = pos) +
    ggplot2::scale_colour_manual(values = stats::setNames(cols, levels(dd$estimator)), name = NULL) +
    ggplot2::scale_x_continuous(breaks = function(l) seq(ceiling(l[1]), floor(l[2]), by = max(1, ceiling((l[2] - l[1]) / 14)))) +
    ggplot2::labs(x = "Periods relative to the first treated period (reference: -1)",
                  y = if (ratio) sprintf("Rate ratio vs period -1 (%s%% CI)", dd_ci_pct(res$alpha))
                      else sprintf("Difference vs period -1 (%s%% CI)", dd_ci_pct(res$alpha)),
                  title = sprintf("Event study: %s", dd_label(res$labels, res$outcome)),
                  caption = paste(strwrap("Coefficients before period -1 are the parallel-trends diagnostic; the dashed line separates pre- and post-treatment periods.", 80), collapse = "\n")) +
    .dd_theme()
  if (ratio) g <- g + ggplot2::scale_y_log10()
  if (nlevels(dd$estimator) < 2) g <- g + ggplot2::theme(legend.position = "none")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 7, height = 4.6, dpi = 300, bg = "white")
  invisible(g)
}

dd_fig_trends <- function(res, path) {
  gm <- res$group_means
  f <- res$facts
  gm$group <- factor(gm$group, levels = unique(gm$group))
  grp <- levels(gm$group)
  pal <- if (!f$staggered) stats::setNames(c("#D55E00", "#0072B2")[match(grp, c("Treated", "Comparison"))], grp)
         else stats::setNames(grDevices::hcl.colors(length(grp), "Dark 3"), grp)
  vl <- if (!f$staggered) data.frame(x = f$first_adoption_time - 0.5 * (f$first_adoption_time - f$periods[f$first_adoption_idx - 1]),
                                     g = NA_character_)
        else data.frame(x = f$cohort_periods - 0.5 * (f$cohort_periods - f$periods[f$cohorts - 1]), g = NA_character_)
  meas <- attr(gm, "measure") %||% "mean"
  g <- ggplot2::ggplot(gm, ggplot2::aes(x = time, y = mean, colour = group, group = group)) +
    ggplot2::geom_vline(data = vl, ggplot2::aes(xintercept = x), colour = "grey45", linetype = "dashed", linewidth = 0.4, inherit.aes = FALSE) +
    ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 1.8) +
    ggplot2::scale_colour_manual(values = pal, name = NULL) +
    ggplot2::scale_x_continuous(breaks = if (all(abs(f$periods - round(f$periods)) < 1e-8) && length(f$periods) <= 40) f$periods[seq(1, length(f$periods), by = max(1, ceiling(length(f$periods) / 12)))] else ggplot2::waiver()) +
    ggplot2::labs(x = dd_label(res$labels, res$time_var), y = sprintf("%s (%s)", dd_label(res$labels, res$outcome), meas),
                  title = sprintf("Group trends: %s", dd_label(res$labels, res$outcome)),
                  caption = paste(strwrap(sprintf("Dashed line%s: treatment start%s. Parallel pre-treatment trends are the identifying assumption; the post-treatment gap is not the estimate (see the main table).",
                                                  if (nrow(vl) > 1) "s" else "", if (nrow(vl) > 1) "s" else ""), 85), collapse = "\n")) +
    .dd_theme()
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 7, height = 4.6, dpi = 300, bg = "white")
  invisible(g)
}

# ---------------------------------------------------------- drafted prose ---

.dd_primary <- function(res) res$main_rows[[1]]

.dd_outcome_phrase <- function(res) dd_label(res$labels, res$outcome)

dd_draft_methods <- function(res, digits = 2) {
  f <- res$facts; type <- res$outcome_type
  out_lab <- .dd_outcome_phrase(res)
  p <- character(0)
  tim <- if (!f$staggered) sprintf("treatment began at period %s for the %d treated units", format(f$first_adoption_time), f$n_treated_units)
         else sprintf("treatment timing was staggered across %d cohorts (first treated in periods %s)", length(f$cohorts), paste(format(f$cohort_periods), collapse = ", "))
  p <- c(p, sprintf(paste0("The effect of the intervention on %s was estimated with a difference-in-differences design on a panel of %s units (%d treated, %d %s) ",
                           "observed over %d periods (%s to %s); %s. The identifying assumption is that, in the absence of the intervention, the treated and comparison units ",
                           "would have followed parallel trends in the outcome."),
                    out_lab, format(f$n_units, big.mark = ","), f$n_treated_units, f$n_comparison_units,
                    if (f$has_never_treated) "never-treated comparison" else "comparison (the not-yet-treated units serve as the comparison group)",
                    f$n_periods, format(f$periods[1]), format(f$periods[f$n_periods]), tim))
  cl <- if (isTRUE(f$cluster_is_unit)) "unit" else sprintf("%s (the declared cluster variable)", dd_label(res$labels, res$cluster_var))
  infer <- if (identical(type, "count")) "Wald z statistics" else sprintf("t statistics with %d degrees of freedom (the number of clusters minus one)", f$n_clusters - 1)
  p <- c(p, sprintf(paste0("The primary estimator was a two-way fixed-effects regression with unit and period fixed effects and a treatment indicator ",
                           "(treated unit in a post-treatment period); its coefficient is the difference-in-differences estimate. Standard errors are cluster-robust ",
                           "(HC1 sandwich estimator, sandwich::vcovCL), clustered by %s with %d cluster%s, and confidence intervals and P values use %s."),
                    cl, f$n_clusters, if (f$n_clusters == 1) "" else "s", infer))
  p <- c(p, switch(type,
    continuous = "The outcome was modelled as continuous and the estimate is the difference between the treated and comparison groups in the change of the mean outcome, on the outcome's own scale.",
    binary = paste0("The outcome is binary. The primary model is a linear probability model, so the estimate is a difference in the change of the outcome probability (a risk difference, ",
                    "reported as a proportion). A logistic model with group and period effects and a treatment-by-post indicator is reported as a secondary analysis; its odds ratio is the ratio of ",
                    "odds ratios and is a multiplicative interaction on the odds scale, not the difference-in-differences of probabilities. Unit fixed effects were not used in the logistic model ",
                    "because of the incidental-parameters problem."),
    count = sprintf(paste0("The outcome is a count. A quasi-Poisson regression with a log link and unit and period fixed effects was fitted%s; the exponentiated treatment coefficient is the ratio of rate ratios ",
                           "(the multiplicative change in the outcome rate in treated relative to comparison units after the intervention). Units with no events in any period carry no information on ",
                           "the Poisson fixed-effects likelihood and were dropped from that model."),
                    if (isTRUE(f$has_offset)) sprintf(" with the logarithm of %s as an offset", dd_label(res$labels, res$offset_var)) else " without an exposure offset (counts per unit-period)")))
  if (isTRUE(f$weighted)) {
    p <- c(p, sprintf("Observations were weighted by %s (analytic weights in a weighted least-squares or weighted quasi-likelihood fit); sampling strata and primary sampling units were not modelled, so the intervals are not design-based.",
                      dd_label(res$labels, res$weights_var)))
  }
  if (isTRUE(res$with_event)) {
    ev <- res$event$twfe
    p <- c(p, sprintf(paste0("Parallel trends were examined with an event study: the outcome was regressed on indicators for each period relative to the first treated period (reference period -1) ",
                             "in addition to the unit and period effects%s. The pre-treatment coefficients were tested jointly (%s) as the parallel-trends diagnostic; a non-rejection is weak evidence for parallel trends because the test has limited power."),
                      if (isTRUE(ev$binned_lo) || isTRUE(ev$binned_hi)) sprintf("; periods beyond %s were pooled into end-point bins",
                                                                              paste(c(if (isTRUE(ev$binned_lo)) sprintf("%d before", as.integer(ev$k_lo)), if (isTRUE(ev$binned_hi)) sprintf("%d after", as.integer(ev$k_hi))), collapse = " and ")) else "",
                      if (isTRUE(res$use_cs)) "Callaway-Sant'Anna leads, Wald chi-square from the influence functions" else if (identical(type, "count")) "Wald chi-square test" else "Wald F test with cluster-robust covariance"))
  } else {
    p <- c(p, "Parallel trends were not examined empirically because no event study was requested.")
  }
  if (isTRUE(res$use_cs)) {
    p <- c(p, sprintf(paste0("Because treatment timing differed across units, the two-way fixed-effects estimate can be biased under heterogeneous treatment effects (it uses already-treated units as comparisons). ",
                             "The primary estimator was therefore the Callaway-Sant'Anna group-time average treatment effect (R package did, version %s) with %s units as the comparison group, a universal base period, ",
                             "outcome regression without covariates (unconditional parallel trends) and %s standard errors, aggregated to event time (average over post-treatment event times) and to a simple overall effect. ",
                             "The two-way fixed-effects estimate is reported for comparison."),
                      res$cs$version, if (identical(res$cs$control_group, "nevertreated")) "never-treated" else "not-yet-treated",
                      if (isTRUE(res$cs$coarse)) "multiplier-bootstrap clustered" else "analytic influence-function"))
    if (isTRUE(res$cs$uses_cell_means)) p <- c(p, "Where several rows shared a unit and period, the Callaway-Sant'Anna estimator was applied to unit-period cell means.")
  } else if (isTRUE(f$staggered)) {
    p <- c(p, "Treatment timing was staggered but a heterogeneity-robust estimator was not used (the run was forced); the two-way fixed-effects estimate is a weighted average of two-by-two comparisons that includes already-treated units as controls and should not be read as a causal effect.")
  }
  pl <- res$placebo
  if (!is.null(pl$time)) p <- c(p, sprintf("A placebo analysis assigned a fake treatment at period %s to the ever-treated units using only the periods before the first real treatment.", format(res$placebo_time)))
  if (!is.null(pl$outcome)) p <- c(p, sprintf("As a second falsification test the same model was fitted to the placebo outcome (%s), an outcome the intervention should not affect.", dd_label(res$labels, res$placebo_outcome_var)))
  if (isTRUE(res$wild)) {
    bm <- Filter(function(r) !is.null(r$boot) && isTRUE(r$boot$ok), res$main_rows)
    meth <- if (length(bm)) bm[[1]]$boot$method else "wild cluster bootstrap"
    p <- c(p, sprintf("With %d clusters, a %s (Rademacher weights, %d replications, seed %d) was computed alongside the cluster-robust P value.",
                      f$n_clusters, meth, res$boot_reps, res$seed))
  }
  if (f$n_input - f$n_complete > 0) {
    p <- c(p, missing_data_statement(vapply(c(res$outcome, res$time_var, res$unit_var), dd_label, character(1), labels = res$labels),
                                     f$n_input - f$n_complete, f$n_input))
  } else {
    p <- c(p, sprintf("There were no missing values in the %s analysed rows.", format(f$n_input, big.mark = ",")))
  }
  pk <- unique(c("sandwich", if (isTRUE(res$use_cs)) "did", "ggplot2"))
  p <- c(p, software_statement(pk, res$alpha))
  c("## Statistical methods", "", paste(p[nzchar(p)], collapse = " "), "")
}

.dd_dir_text <- function(r) {
  null <- if (identical(r$scale, "ratio")) 1 else 0
  if (is.finite(r$ci_low) && is.finite(r$ci_high) && r$ci_low > null) "above"
  else if (is.finite(r$ci_low) && is.finite(r$ci_high) && r$ci_high < null) "below"
  else "includes"
}

dd_draft_results <- function(res, digits = 2) {
  f <- res$facts; type <- res$outcome_type
  out_lab <- .dd_outcome_phrase(res)
  par <- character(0)
  par <- c(par, sprintf("The analysis used %s rows from %s units (%d treated, %d comparison) over %d periods%s.",
                        format(f$n_complete, big.mark = ","), format(f$n_units, big.mark = ","), f$n_treated_units, f$n_comparison_units, f$n_periods,
                        if (f$n_input > f$n_complete) sprintf("; %s of %s rows were excluded for missing data", format(f$n_input - f$n_complete, big.mark = ","), format(f$n_input, big.mark = ",")) else ""))
  r <- .dd_primary(res); dg <- .dd_dig(r, digits)
  ci_txt <- sprintf("%s%% CI %s", dd_ci_pct(res$alpha), .dd_ci(r$ci_low, r$ci_high, dg))
  dirw <- .dd_dir_text(r)
  if (identical(r$estimator, "twfe") || identical(r$estimator, "callaway_santanna")) {
    est_name <- if (identical(r$estimator, "callaway_santanna")) "Callaway-Sant'Anna average treatment effect on the treated" else "two-way fixed-effects difference-in-differences estimate"
    if (identical(r$scale, "ratio")) {
      par <- c(par, sprintf("The %s for %s was a ratio of rate ratios of %s (%s; %s)%s.", est_name, out_lab, .dd_n(r$estimate, dg), ci_txt, .dd_pp(r$p_value),
                            switch(dirw, above = ", an interval entirely above 1: the outcome rate rose more in treated than in comparison units after the intervention",
                                   below = ", an interval entirely below 1: the outcome rate fell more in treated than in comparison units after the intervention",
                                   ", an interval that includes 1, so there is no clear difference between the groups' changes")))
    } else {
      unit_txt <- if (identical(type, "binary")) " (a difference in probability)" else ""
      par <- c(par, sprintf("The %s for %s was %s%s (%s; %s)%s.", est_name, out_lab, .dd_n(r$estimate, dg), unit_txt, ci_txt, .dd_pp(r$p_value),
                            switch(dirw, above = ", an interval entirely above zero: the outcome rose more in treated than in comparison units after the intervention",
                                   below = ", an interval entirely below zero: the outcome fell more in treated than in comparison units after the intervention",
                                   ", an interval that includes zero, so there is no clear difference between the groups' changes")))
    }
    if (identical(type, "binary") && identical(r$estimator, "twfe") && !is.null(res$main_rows$twfe_logit)) {
      l <- res$main_rows$twfe_logit
      par <- c(par, sprintf("The logistic secondary analysis gave a ratio of odds ratios of %s (%s%% CI %s; %s).",
                            .dd_n(l$estimate, 2), dd_ci_pct(res$alpha), .dd_ci(l$ci_low, l$ci_high, 2), .dd_pp(l$p_value)))
    }
  }
  if (isTRUE(res$use_cs)) {
    tw <- res$main_rows$twfe
    s <- res$main_rows$cs_simple
    if (!is.null(s)) par <- c(par, sprintf("The Callaway-Sant'Anna simple overall effect was %s (%s%% CI %s; %s).", .dd_n(s$estimate, dg), dd_ci_pct(res$alpha), .dd_ci(s$ci_low, s$ci_high, dg), .dd_pp(s$p_value)))
    par <- c(par, sprintf("For comparison, the two-way fixed-effects estimate was %s (%s%% CI %s; %s); with staggered adoption it is a weighted average of comparisons that includes already-treated units and can differ from the heterogeneity-robust estimate in size and even in sign.",
                          .dd_n(tw$estimate, if (identical(tw$scale, "ratio")) 2 else dg), dd_ci_pct(res$alpha), .dd_ci(tw$ci_low, tw$ci_high, if (identical(tw$scale, "ratio")) 2 else dg), .dd_pp(tw$p_value)))
  } else if (isTRUE(f$staggered)) {
    par <- c(par, "Because adoption was staggered and no heterogeneity-robust estimator was used, this estimate is descriptive and should not be given a causal reading.")
  }
  if (f$n_clusters < 20) {
    bm <- Filter(function(x) identical(x$estimator, "twfe") && !is.null(x$boot) && isTRUE(x$boot$ok), res$main_rows)
    if (length(bm)) {
      b <- bm[[1]]
      par <- c(par, sprintf("With only %d clusters, the wild cluster bootstrap P value for the two-way fixed-effects estimate was %s (%d replications), against %s from the cluster-robust Wald test; the more conservative of the two should guide inference.",
                            f$n_clusters, .dd_pp(b$boot$p_value), b$boot$B, .dd_pp(b$p_value)))
    } else {
      par <- c(par, sprintf("With only %d clusters the cluster-robust P value may be too small; no bootstrap was available for this specification.", f$n_clusters))
    }
  }
  # parallel trends
  if (isTRUE(res$with_event)) {
    pt <- res$pretrend
    ev <- res$event$twfe$table
    if (!is.null(pt) && isTRUE(pt$ok)) {
      if (is.finite(pt$p_value) && pt$p_value < res$alpha) {
        par <- c(par, sprintf("Pre-trends were detected: the %d pre-treatment event-study coefficients were jointly different from zero (%s %s, %s; %s), so the parallel-trends assumption is not supported and the estimate should not be read as a causal effect without further justification.",
                              pt$n_leads %||% pt$q, pt$stat_name, .dd_n(pt$stat, 2), .dd_pp(pt$p_value), pt$estimator))
      } else {
        par <- c(par, sprintf("The %d pre-treatment event-study coefficients were not jointly different from zero (%s %s, %s; %s); this does not prove that trends were parallel, because the test has limited power.",
                              pt$n_leads %||% pt$q, pt$stat_name, .dd_n(pt$stat, 2), .dd_pp(pt$p_value), pt$estimator))
      }
    } else {
      par <- c(par, sprintf("The joint test of the pre-treatment coefficients could not be computed (%s); the parallel-trends assumption could not be examined formally.",
                            (if (is.null(pt)) NULL else pt$note) %||% "no test available"))
    }
    shown <- if (!is.null(res$event$cs)) res$event$cs$event else ev
    post <- shown[shown$k >= 0 & is.finite(shown$se), , drop = FALSE]
    if (nrow(post)) {
      pg <- if (identical(res$event$twfe$scale, "ratio")) 2 else dg
      par <- c(par, sprintf("The post-treatment event-study estimates ranged from %s at period %d to %s at period %d.",
                            .dd_n(post$estimate[1], pg), post$k[1], .dd_n(post$estimate[nrow(post)], pg), post$k[nrow(post)]))
    }
  } else {
    par <- c(par, "Parallel trends were not examined empirically; the estimate depends entirely on the assumption.")
  }
  pl <- res$placebo
  if (!is.null(pl$time)) {
    q <- pl$time
    par <- c(par, sprintf("The placebo treatment at period %s gave %s (%s%% CI %s; %s)%s.", format(res$placebo_time),
                          .dd_n(q$estimate, .dd_dig(q, digits)), dd_ci_pct(res$alpha), .dd_ci(q$ci_low, q$ci_high, .dd_dig(q, digits)), .dd_pp(q$p_value),
                          if (is.finite(q$p_value) && q$p_value < res$alpha) ", which is distinguishable from the null and casts doubt on the design" else ", which is not distinguishable from the null"))
  }
  if (!is.null(pl$outcome)) {
    q <- pl$outcome
    par <- c(par, sprintf("The placebo outcome gave %s (%s%% CI %s; %s)%s.", .dd_n(q$estimate, .dd_dig(q, digits)), dd_ci_pct(res$alpha),
                          .dd_ci(q$ci_low, q$ci_high, .dd_dig(q, digits)), .dd_pp(q$p_value),
                          if (is.finite(q$p_value) && q$p_value < res$alpha) ", which is distinguishable from the null and casts doubt on the design" else ", which is not distinguishable from the null"))
  }
  c("## Results", "", paste(par, collapse = " "), "")
}
