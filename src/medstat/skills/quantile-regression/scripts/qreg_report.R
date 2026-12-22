#!/usr/bin/env Rscript
# qreg_report.R -- tables, figures and drafted prose for quantile-regression.
#
# Every number in the drafted Methods and Results is read from the results
# object `res` that the estimation layer filled; nothing is typed by hand.
# Reader-facing text is English only. ASCII only on purpose.
#
# Shared helpers expected to be sourced before this file: render_md.R
# (format_p, render_md_table), report_engine.R (fmt_p, oxford, software_statement,
# missing_data_statement), effect_table.R.

# ------------------------------------------------------------- formatting ---

# Decimals chosen from the outcome's spread so that a difference prints with
# about two significant figures; --digits overrides.
qr_auto_digits <- function(y) {
  s <- stats::sd(y, na.rm = TRUE)
  if (!is.finite(s) || s <= 0) return(2L)
  as.integer(max(0, min(4, 2 - floor(log10(s)))))
}

.qr_n <- function(x, digits = 2) {
  vapply(x, function(v) if (!is.finite(v)) "NA" else formatC(v, format = "f", digits = digits, big.mark = ""), character(1))
}
.qr_ci <- function(lo, hi, digits = 2) {
  ifelse(is.finite(lo) & is.finite(hi), sprintf("%s to %s", .qr_n(lo, digits), .qr_n(hi, digits)), "NA")
}
.qr_est_ci <- function(est, lo, hi, digits = 2) {
  ifelse(is.finite(est), sprintf("%s (%s)", .qr_n(est, digits), .qr_ci(lo, hi, digits)), "NA")
}
.qr_pp <- function(p) vapply(p, fmt_p, character(1), style = "full")   # prose: "P < 0.001" / "P = 0.034"
.qr_pbare <- function(p) format_p(p, style = "generic")                # tables: "<0.001" / "0.03"
.qr_cap <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))

# ------------------------------------------------------------ row labels ---

qr_row_label <- function(vm, var, level, labels) {
  k <- match(var, vm$var); lab <- qr_label(labels, var)
  if (is.na(k)) return(lab)
  if (identical(vm$type[k], "continuous")) sprintf("%s (per 1-unit increase)", lab)
  else sprintf("%s: %s vs %s", lab, level, vm$ref[k])
}

qr_stat_label <- function(tau, mean_label = "Mean (OLS)") {
  if (is.na(tau)) mean_label else .qr_cap(qr_tau_name(tau))
}

# Long, tier-stacked coefficient table (quantile fits and OLS fits) with display labels.
qr_tidy_all <- function(res) {
  t <- do.call(rbind, lapply(res$tiers, function(x) rbind(x$tidy, x$ols_tidy)))
  t$label <- mapply(function(v, l) qr_row_label(res$varmap, v, l, res$labels), t$var, t$level)
  t$exposure <- t$var == res$exposure
  rownames(t) <- NULL
  t
}

# ---------------------------------------------------------------- tables ---

# Primary tier, every predictor, one block of columns per quantile level (and
# the OLS mean last).
qr_table_coef <- function(res, digits = 2) {
  t <- res$tidy_all
  prim <- t[t$tier == res$primary, , drop = FALSE]
  key <- unique(prim[prim$stat == "quantile", c("var", "level", "label", "exposure")])
  csv_long <- prim[, c("tier", "stat", "tau", "var", "level", "label", "est", "se", "ci_low", "ci_high", "p_value")]
  names(csv_long)[names(csv_long) == "est"] <- "estimate"
  disp <- data.frame(Predictor = key$label, stringsAsFactors = FALSE)
  cl <- sprintf("%s%% CI", qr_ci_pct(res$alpha))
  for (tau in res$taus) {
    q <- prim[prim$stat == "quantile" & abs(prim$tau - tau) < 1e-9, , drop = FALSE]
    m <- match(paste(key$var, key$level), paste(q$var, q$level))
    nm <- qr_stat_label(tau)
    disp[[sprintf("%s (%s)", nm, cl)]] <- ifelse(is.na(m), "--", .qr_est_ci(q$est[m], q$ci_low[m], q$ci_high[m], digits))
    disp[[sprintf("%s P", nm)]] <- ifelse(is.na(m), "--", .qr_pbare(q$p_value[m]))
  }
  o <- prim[prim$stat == "mean", , drop = FALSE]
  m <- match(paste(key$var, key$level), paste(o$var, o$level))
  ml <- res$mean_name
  disp[[sprintf("%s (%s)", ml, cl)]] <- ifelse(is.na(m), "--", .qr_est_ci(o$est[m], o$ci_low[m], o$ci_high[m], digits))
  disp[[sprintf("%s P", ml)]] <- ifelse(is.na(m), "--", .qr_pbare(o$p_value[m]))
  list(csv = csv_long, disp = disp)
}

# Exposure coefficient: every tier x (OLS mean, each quantile level).
qr_table_exposure <- function(res, digits = 2) {
  t <- res$tidy_all
  ex <- t[t$exposure, , drop = FALSE]
  ex$tier_label <- sub("^model", "Model ", ex$tier)
  ex$stat_label <- vapply(ex$tau, qr_stat_label, character(1), mean_label = res$mean_name)
  ord <- order(match(ex$tier, names(res$tiers)), ex$label, ifelse(is.na(ex$tau), -1, ex$tau))
  ex <- ex[ord, , drop = FALSE]
  csv <- ex[, c("tier", "stat", "tau", "var", "level", "label", "est", "se", "ci_low", "ci_high", "p_value")]
  names(csv)[names(csv) == "est"] <- "estimate"
  disp <- data.frame(Model = ex$tier_label, Term = ex$label, Statistic = ex$stat_label,
                     check.names = FALSE, stringsAsFactors = FALSE)
  disp[[sprintf("Difference (%s%% CI)", qr_ci_pct(res$alpha))]] <- .qr_est_ci(ex$est, ex$ci_low, ex$ci_high, digits)
  disp$P <- .qr_pbare(ex$p_value)
  if (length(res$tiers) == 1) disp$Model <- NULL
  list(csv = csv, disp = disp)
}

qr_table_equality <- function(res) {
  eq <- res$equality
  if (is.null(eq)) return(NULL)
  rows <- list()
  add <- function(term, test, df, stat, p) rows[[length(rows) + 1]] <<- data.frame(
    term = term, test = test, df = df, statistic = stat, p_value = p, stringsAsFactors = FALSE)
  ex_lab <- qr_label(res$labels, res$exposure)
  if (!is.null(eq$exposure)) add(ex_lab, "Bootstrap Wald test of equal coefficients across tau (primary)",
                                 eq$exposure$df, eq$exposure$chi2, eq$exposure$p_value)
  if (!is.null(eq$all)) add("All covariates jointly", "Bootstrap Wald test of equal coefficients across tau",
                            eq$all$df, eq$all$chi2, eq$all$p_value)
  an <- eq$anova
  if (!is.null(an) && isTRUE(an$ok)) {
    pe <- an$per[an$per$coef %in% res$exposure_coefs, , drop = FALSE]
    for (i in seq_len(nrow(pe))) {
      sp <- qr_split_coef(pe$coef[i], res$varmap)
      add(qr_row_label(res$varmap, sp$var, sp$level, res$labels), "Koenker-Bassett test, anova.rq (cross-check)",
          pe$df[i], pe$f_value[i], pe$p_value[i])
    }
    add("All covariates jointly", "Koenker-Bassett joint test, anova.rq(joint = TRUE) (cross-check)",
        an$joint$df, an$joint$f_value, an$joint$p_value)
  }
  if (!length(rows)) return(NULL)
  csv <- do.call(rbind, rows)
  disp <- data.frame(Term = csv$term, Test = csv$test, df = csv$df,
                     Statistic = .qr_n(csv$statistic, 2), P = .qr_pbare(csv$p_value),
                     stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

qr_table_pred <- function(res, digits = 2) {
  pr <- res$pred$table
  if (is.null(pr)) return(NULL)
  csv <- pr[, c("scenario_label", "tau", "estimate", "ci_low", "ci_high")]
  names(csv)[1] <- "exposure_value"
  disp <- data.frame(Exposure = pr$scenario_label, Quantile = vapply(pr$tau, qr_stat_label, character(1)),
                     `Predicted quantile` = .qr_n(pr$estimate, digits), check.names = FALSE,
                     stringsAsFactors = FALSE)
  disp[[sprintf("%s%% CI", qr_ci_pct(res$alpha))]] <- .qr_ci(pr$ci_low, pr$ci_high, digits)
  list(csv = csv, disp = disp)
}

qr_pred_footnote <- function(res) {
  c(sprintf("Predicted conditional quantiles of %s from the %s quantile regression; every covariate other than %s is held at its mean (continuous) or reference level (categorical), so these are conditional rather than marginally standardised predictions.",
            qr_label(res$labels, res$outcome), sub("^model", "Model ", res$primary), qr_label(res$labels, res$exposure)),
    if (identical(res$se, "rank")) "Intervals use the nid sandwich covariance of the coefficients (the rank method gives no covariance matrix)."
    else "Intervals are Wald intervals from the coefficient covariance matrix of the chosen standard-error method.")
}

qr_table_outcome <- function(res, digits = 2) {
  o <- res$outcome_summary
  qs <- o$quantiles
  csv <- data.frame(statistic = c("n", "mean", "sd", "min", paste0("quantile_", format(res$taus, trim = TRUE)), "max"),
                    value = c(o$n, o$mean, o$sd, o$min, unname(qs), o$max), stringsAsFactors = FALSE)
  nm <- c("N analysed", "Mean", "Standard deviation", "Minimum",
          paste0(vapply(res$taus, function(t) .qr_cap(qr_tau_name(t)), character(1)), " (empirical)"), "Maximum")
  disp <- data.frame(Statistic = nm,
                     Value = c(formatC(o$n, format = "d", big.mark = ","), .qr_n(csv$value[-1], digits)),
                     stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

# ---------------------------------------------------------- effect table ---

qr_effect_table <- function(res) {
  et <- NULL
  tt <- res$tidy_all
  for (i in seq_len(nrow(tt))) {
    r <- tt[i, ]
    is_q <- identical(r$stat, "quantile")
    et <- add_effect_rows(
      et, term = r$var, analysis_id = if (is_q) r$tier else paste0(r$tier, "_ols"),
      effect_type = if (is_q) "beta" else "mean_diff",
      estimate = r$est, level = if (is_q) qr_tau_key(r$tau) else "mean (OLS)",
      ci_low = r$ci_low, ci_high = r$ci_high, ci_level = 1 - res$alpha, p_value = r$p_value,
      n_unweighted = as.integer(res$n_complete), weighted = isTRUE(res$survey),
      stratum_var = if (is.na(r$level)) NA_character_ else "factor_level",
      stratum = r$level,
      test_name = if (is_q) sprintf("quantreg::rq (%s)", res$se_label) else res$ols[[r$tier]]$method,
      model_spec_hash = res$tiers[[r$tier]]$hash,
      notes = if (is_q) sprintf("difference in the %s of the outcome (outcome units), %s", qr_tau_name(r$tau),
                                if (is.na(r$level)) "per 1-unit increase" else sprintf("level '%s' versus the reference level", r$level))
              else sprintf("difference in the outcome mean (outcome units), %s",
                           if (is.na(r$level)) "per 1-unit increase" else sprintf("level '%s' versus the reference level", r$level)),
      contrast = if (is_q) "quantile_difference" else "mean_difference_ols",
      validate = FALSE)
  }
  v <- validate_effect_table(et)
  if (!isTRUE(v$ok)) {
    .qr_stop("MS_SCHEMA_INVALID", paste("the effect table failed validation:", paste(v$errors, collapse = "; ")))
  }
  et
}

# --------------------------------------------------------------- figures ---

# Quantile process plot: the exposure coefficient against tau with its
# confidence band, the OLS mean difference as a dashed reference line with its
# own band. One panel per exposure coefficient (a categorical exposure has
# several). Needs at least two quantile levels.
qr_fig_process <- function(res, path) {
  if (length(res$taus) < 2) return(invisible(NULL))
  t <- res$tidy_all
  q <- t[t$exposure & t$tier == res$primary & t$stat == "quantile", , drop = FALSE]
  o <- t[t$exposure & t$tier == res$primary & t$stat == "mean", , drop = FALSE]
  q$label <- factor(q$label, levels = unique(q$label)); o$label <- factor(o$label, levels = levels(q$label))
  qlab <- sprintf("Quantile regression (%s%% CI)", qr_ci_pct(res$alpha))
  olab <- sprintf("%s (%s%% CI)", res$mean_name, qr_ci_pct(res$alpha))
  q$series <- qlab; o$series <- olab
  g <- ggplot2::ggplot(q, ggplot2::aes(x = tau, y = est)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_rect(data = o, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = ci_low, ymax = ci_high, fill = series),
                       inherit.aes = FALSE, alpha = 0.2) +
    ggplot2::geom_hline(data = o, ggplot2::aes(yintercept = est, colour = series), linetype = "dashed", linewidth = 0.7) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high, fill = series), alpha = 0.3) +
    ggplot2::geom_line(ggplot2::aes(colour = series), linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(colour = series), size = 2.2) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("#1f5f8b", "#c0504d"), c(qlab, olab)), name = NULL) +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#1f5f8b", "#c0504d"), c(qlab, olab)), name = NULL) +
    ggplot2::scale_x_continuous(breaks = res$taus, labels = format(res$taus, trim = TRUE, scientific = FALSE),
                                expand = ggplot2::expansion(mult = 0.04)) +
    ggplot2::facet_wrap(~label, scales = "free_y") +
    ggplot2::labs(x = "Quantile level (tau)",
                  y = sprintf("Difference in %s", qr_label(res$labels, res$outcome)),
                  title = paste(strwrap(sprintf("Association of %s with %s across the outcome distribution",
                                                qr_label(res$labels, res$exposure), qr_label(res$labels, res$outcome)), 70), collapse = "\n"),
                  caption = paste(strwrap(sprintf("%s quantile regression; the dashed line is the mean difference (%s) with its band.%s",
                                                  sub("^model", "Model ", res$primary), res$mean_name,
                                                  if (isTRUE(res$equality$exposure$ok) && is.finite(res$equality$exposure$p_value))
                                                    sprintf(" Equality of the coefficient across tau: %s.", .qr_pp(res$equality$exposure$p_value)) else ""), 90),
                                   collapse = "\n")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption.position = "plot", legend.position = "bottom",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.grid.minor = ggplot2::element_blank())
  np <- length(levels(q$label))
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = max(6.5, 3.6 * min(np, 3) + 1), height = 3.6 * ceiling(np / 3) + 1.6, dpi = 300, bg = "white")
  invisible(g)
}

# ---------------------------------------------------------- drafted prose ---

.qr_tier_text <- function(res) {
  vapply(names(res$tiers), function(tn) {
    cv <- setdiff(res$tiers[[tn]]$vars, res$exposure)
    sprintf("%s (%s)", sub("^model", "Model ", tn),
            if (length(cv)) paste0("adjusted for ", oxford(vapply(cv, qr_label, character(1), labels = res$labels)))
            else "unadjusted")
  }, character(1))
}

.qr_ref_text <- function(res) {
  vm <- res$varmap[res$varmap$type == "factor", , drop = FALSE]
  if (!nrow(vm)) return(NULL)
  sprintf("Reference categories were %s.",
          oxford(sprintf("%s for %s", vm$ref, vapply(vm$var, qr_label, character(1), labels = res$labels))))
}

.qr_tau_list <- function(taus) {
  nm <- vapply(taus, qr_tau_name, character(1))
  sprintf("tau = %s (%s)", paste(format(taus, trim = TRUE, scientific = FALSE), collapse = ", "), paste(nm, collapse = ", "))
}

qr_draft_methods <- function(res, digits = 2) {
  out_lab <- qr_label(res$labels, res$outcome)
  ex_lab <- qr_label(res$labels, res$exposure)
  taus <- res$taus
  single <- length(taus) == 1
  p <- character(0)
  is_cont <- identical(res$varmap$type[match(res$exposure, res$varmap$var)], "continuous")
  contrast_txt <- if (is_cont) sprintf("for each 1-unit increase in %s", ex_lab)
                  else sprintf("for each level of %s compared with its reference level", ex_lab)
  p <- c(p, sprintf(paste0("The outcome, %s, is a continuous measure whose distribution is not assumed to be symmetric, so the association with %s was ",
                           "estimated with quantile regression (Koenker and Bassett, 1978), which models a chosen quantile of the outcome conditional on the covariates ",
                           "instead of its mean. Models were fitted with quantreg::rq at %s %s. %s"),
                    out_lab, ex_lab, if (single) "the quantile level" else "the quantile levels", .qr_tau_list(taus),
                    if (single) sprintf("Each coefficient is the difference in the conditional %s of %s, in the units of the outcome, %s%s.",
                                        qr_tau_name(taus), out_lab, contrast_txt,
                                        if (abs(taus - 0.5) < 1e-12) " (the effect on the median)" else "")
                    else sprintf("Each coefficient is the difference, in the units of the outcome, in the conditional quantile of %s at the stated level, %s.",
                                 out_lab, contrast_txt)))
  p <- c(p, sprintf("The models were: %s.", paste(.qr_tier_text(res), collapse = "; ")), .qr_ref_text(res))
  # ---- inference --------------------------------------------------------
  p <- c(p, switch(res$se,
    boot = if (isTRUE(res$survey) || isTRUE(res$cluster_on))
      sprintf(paste0("Standard errors were obtained with the cluster bootstrap for quantile regression (Hagemann, 2017), %d replicates (seed %d), ",
                     "with %s as the cluster (%d clusters); the same resampling draws were used at every quantile level."),
              res$n_boot, as.integer(res$seed),
              if (isTRUE(res$survey)) sprintf("the primary sampling unit (%s)", qr_label(res$labels, res$svy_psu_name))
              else qr_label(res$labels, res$cluster_name), res$n_clusters)
    else sprintf(paste0("Standard errors were obtained with the xy-pairs bootstrap, %d replicates (seed %d), using the same resampling draws at every ",
                        "quantile level."), res$n_boot, as.integer(res$seed)),
    nid = "Standard errors were obtained from the Hendricks-Koenker sandwich estimator (the nid method, Hall-Sheather bandwidth), which allows the error density to depend on the covariates.",
    rank = paste0("Confidence intervals were obtained by inverting the rank score test (Koenker, 1994) in its heteroskedasticity-robust form; the P values are the ",
                  "Wald P values implied by the half-width of those intervals.")))
  p <- c(p, sprintf("Wald %s%% confidence intervals and two-sided P values are reported.", qr_ci_pct(res$alpha)))
  if (isTRUE(res$survey)) {
    p <- c(p, sprintf(paste0("Sampling weights (%s) entered the quantile regression as observation weights, and the primary sampling unit was the cluster of the bootstrap. ",
                             "This is a weighted estimator with a cluster-bootstrap standard error; it is not a full design-based variance estimator (strata and ",
                             "finite-population corrections were not used)."),
                      qr_label(res$labels, res$weights_name)))
  }
  # ---- equality test ----------------------------------------------------
  if (!single) {
    p <- c(p, sprintf(paste0("Whether the coefficient for %s differed across the outcome distribution was tested with a Wald test of equality of the coefficient ",
                             "across the %d quantile levels (adjacent-level contrasts, %d degrees of freedom), with the covariance matrix taken from the bootstrap draws%s."),
                      ex_lab, length(taus), as.integer(res$equality$exposure$df %||% NA),
                      if (isTRUE(res$equality$anova$ok)) "; the Koenker-Bassett test of equal slopes (anova.rq) was computed as a cross-check" else ""))
  }
  p <- c(p, sprintf("For comparison, the difference in the mean of %s was estimated by %s.", out_lab, res$ols[[res$primary]]$method))
  if (!is.null(res$pred$table)) {
    p <- c(p, sprintf("Predicted conditional quantiles of %s were computed for %s, with every other covariate held at its mean (continuous) or reference level (categorical).",
                      out_lab, if (!is.null(res$predict_at)) sprintf("%s = %s", ex_lab, paste(res$pred$labels, collapse = ", "))
                               else if (identical(res$varmap$type[match(res$exposure, res$varmap$var)], "continuous"))
                                 sprintf("the 25th and 75th percentiles of %s", ex_lab) else sprintf("each level of %s", ex_lab)))
  }
  if (res$n_input - res$n_complete > 0) {
    p <- c(p, missing_data_statement(vapply(c(res$outcome, res$varmap$var), qr_label, character(1), labels = res$labels),
                                     res$n_input - res$n_complete, res$n_input))
  } else {
    p <- c(p, sprintf("There were no missing values in the %s analysed participants.", format(res$n_input, big.mark = ",")))
  }
  pk <- unique(c("quantreg", if (isTRUE(res$survey)) "survey", "ggplot2"))
  p <- c(p, software_statement(pk, res$alpha))
  c("## Statistical methods", "", paste(p[nzchar(p)], collapse = " "), "")
}

qr_draft_results <- function(res, digits = 2) {
  out_lab <- qr_label(res$labels, res$outcome)
  ex_lab <- qr_label(res$labels, res$exposure)
  o <- res$outcome_summary
  par <- character(0)
  par <- c(par, sprintf("%s participants contributed to the analysis%s. The median of %s was %s (interquartile range %s to %s; mean %s, standard deviation %s).",
                        format(res$n_complete, big.mark = ","),
                        if (res$n_input > res$n_complete) sprintf(" (%s of %s excluded for missing data)",
                                                                  format(res$n_input - res$n_complete, big.mark = ","),
                                                                  format(res$n_input, big.mark = ",")) else "",
                        out_lab, .qr_n(o$median, digits), .qr_n(o$q25, digits), .qr_n(o$q75, digits), .qr_n(o$mean, digits), .qr_n(o$sd, digits)))
  t <- res$tidy_all
  prim_name <- sub("^model", "Model ", res$primary)
  k <- match(res$exposure, res$varmap$var)
  per_unit <- identical(res$varmap$type[k], "continuous")
  ex_levels <- unique(t$level[t$exposure & t$tier == res$primary & t$stat == "quantile"])
  tau_main <- res$tau_main
  dir_txt <- function(lo, hi) {
    if (is.finite(lo) && is.finite(hi) && lo > 0) "higher"
    else if (is.finite(lo) && is.finite(hi) && hi < 0) "lower"
    else NA_character_
  }
  for (lv in ex_levels) {
    sel <- function(tier, stat, tau = NA_real_) {
      s <- t[t$exposure & t$tier == tier & t$stat == stat &
               ((is.na(t$level) & is.na(lv)) | (!is.na(t$level) & !is.na(lv) & t$level == lv)), , drop = FALSE]
      if (identical(stat, "quantile")) s <- s[abs(s$tau - tau) < 1e-9, , drop = FALSE]
      s
    }
    contrast <- if (per_unit) sprintf("each 1-unit increase in %s", ex_lab) else sprintf("%s = %s compared with %s", ex_lab, lv, res$varmap$ref[k])
    m <- sel(res$primary, "quantile", tau_main)
    dw <- dir_txt(m$ci_low, m$ci_high)
    par <- c(par, sprintf("In %s, %s was associated with a difference of %s (%s%% CI %s; %s) in the %s of %s%s.",
                          prim_name, contrast, .qr_n(m$est, digits), qr_ci_pct(res$alpha), .qr_ci(m$ci_low, m$ci_high, digits),
                          .qr_pp(m$p_value), qr_tau_name(tau_main), out_lab,
                          if (is.na(dw)) "; the interval includes 0, so there is no clear difference"
                          else sprintf("; the interval excludes 0, indicating a %s %s", dw, qr_tau_name(tau_main))))
    others <- setdiff(res$taus, tau_main)
    if (length(others)) {
      seg <- vapply(others, function(tu) {
        q <- sel(res$primary, "quantile", tu)
        sprintf("%s at the %s (%s%% CI %s)", .qr_n(q$est, digits), qr_tau_name(tu), qr_ci_pct(res$alpha), .qr_ci(q$ci_low, q$ci_high, digits))
      }, character(1))
      par <- c(par, sprintf("The corresponding difference was %s.", paste(seg, collapse = "; ")))
    }
    ol <- sel(res$primary, "mean")
    par <- c(par, sprintf("The difference in the mean from the least-squares reference fit was %s (%s%% CI %s; %s).",
                          .qr_n(ol$est, digits), qr_ci_pct(res$alpha), .qr_ci(ol$ci_low, ol$ci_high, digits), .qr_pp(ol$p_value)))
    if (length(res$tiers) > 1) {
      oth <- setdiff(names(res$tiers), res$primary)
      txt <- vapply(oth, function(tn) {
        q <- sel(tn, "quantile", tau_main)
        sprintf("%s %s (%s%% CI %s)", sub("^model", "Model ", tn), .qr_n(q$est, digits), qr_ci_pct(res$alpha), .qr_ci(q$ci_low, q$ci_high, digits))
      }, character(1))
      par <- c(par, sprintf("The differences in the %s in the other models were %s.", qr_tau_name(tau_main), paste(txt, collapse = "; ")))
    }
  }
  eq <- res$equality
  if (length(res$taus) >= 2) {
    if (isTRUE(eq$exposure$ok)) {
      ex_all <- t[t$exposure & t$tier == res$primary & t$stat == "quantile", , drop = FALSE]
      rng <- vapply(ex_levels, function(lv) {
        q <- ex_all[(is.na(ex_all$level) & is.na(lv)) | (!is.na(ex_all$level) & !is.na(lv) & ex_all$level == lv), , drop = FALSE]
        sprintf("%s ranged from %s to %s", if (per_unit) "the coefficient" else sprintf("the coefficient for %s = %s compared with %s", ex_lab, lv, res$varmap$ref[k]),
                .qr_n(min(q$est), digits), .qr_n(max(q$est), digits))
      }, character(1))
      if (is.finite(eq$exposure$p_value) && eq$exposure$p_value < res$alpha) {
        par <- c(par, sprintf("The exposure coefficient%s for %s differed across the outcome distribution (chi-square %s on %d df, %s): %s across the quantile levels; the effect on the median alone does not describe the association.",
                              if (length(ex_levels) > 1) "s" else "", ex_lab, .qr_n(eq$exposure$chi2, 1), as.integer(eq$exposure$df), .qr_pp(eq$exposure$p_value),
                              paste(rng, collapse = ", and ")))
      } else {
        par <- c(par, sprintf("There was no evidence that the coefficient for %s differed across the quantile levels (chi-square %s on %d df, %s).",
                              ex_lab, .qr_n(eq$exposure$chi2, 1), as.integer(eq$exposure$df), .qr_pp(eq$exposure$p_value)))
      }
    } else {
      par <- c(par, sprintf("The equality of the coefficient across quantile levels could not be assessed (%s).", eq$exposure$note %||% "no reason recorded"))
    }
  }
  pr <- res$pred$table
  if (!is.null(pr)) {
    pt <- res$pred$taus_shown
    seg <- vapply(pt, function(tu) {
      q <- pr[abs(pr$tau - tu) < 1e-9, , drop = FALSE]
      sprintf("%s was %s", paste0("the predicted ", qr_tau_name(tu)),
              paste(sprintf("%s (%s%% CI %s) for %s", .qr_n(q$estimate, digits), qr_ci_pct(res$alpha),
                            .qr_ci(q$ci_low, q$ci_high, digits), q$scenario_label), collapse = "; "))
    }, character(1))
    par <- c(par, sprintf("With the other covariates at their mean or reference level, %s.", paste(seg, collapse = ", and ")))
  }
  c("## Results", "", paste(par, collapse = " "), "")
}
