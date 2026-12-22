#!/usr/bin/env Rscript
# ordinal_report.R -- tables, figures and drafted prose for ordinal-regression.
#
# Every number in the drafted Methods and Results is read from the results
# object `res` that the estimation layer filled; nothing is typed by hand.
# Reader-facing text is English only. ASCII only on purpose.
#
# Shared helpers expected to be sourced before this file: render_md.R
# (format_p, render_md_table), report_engine.R (fmt_p, oxford, software_statement,
# missing_data_statement), forest.R (forest_plot, save_forest), effect_table.R.

# ------------------------------------------------------------- formatting ---

.or_n <- function(x, digits = 2) {
  vapply(x, function(v) if (!is.finite(v)) "NA" else formatC(v, format = "f", digits = digits), character(1))
}
.or_ci <- function(lo, hi, digits = 2) {
  ifelse(is.finite(lo) & is.finite(hi), sprintf("%s to %s", .or_n(lo, digits), .or_n(hi, digits)), "NA")
}
# "0.65 (0.56 to 0.74)"
.or_est_ci <- function(est, lo, hi, digits = 2) {
  ifelse(is.finite(est), sprintf("%s (%s)", .or_n(est, digits), .or_ci(lo, hi, digits)), "NA")
}
.or_pct <- function(p, digits = 1) {
  vapply(p, function(v) if (!is.finite(v)) "NA" else sprintf("%.*f%%", digits, 100 * v), character(1))
}
.or_pp <- function(p) vapply(p, fmt_p, character(1), style = "full")   # prose: "P < 0.001" / "P = 0.034"
.or_pbare <- function(p) format_p(p, style = "generic")  # tables: "<0.001" / "0.03"

.or_effect_abbr <- function(res) if (identical(res$outcome_type, "nominal")) "RRR" else "OR"

# ------------------------------------------------------------ row labels ---

or_row_label <- function(vm, var, level, labels) {
  k <- match(var, vm$var); lab <- or_label(labels, var)
  if (is.na(k)) return(lab)
  if (identical(vm$type[k], "continuous")) sprintf("%s (per 1-unit increase)", lab)
  else sprintf("%s: %s vs %s", lab, level, vm$ref[k])
}

# ---------------------------------------------------------------- tables ---

# Long, tier-stacked coefficient table with display labels attached.
or_tidy_all <- function(res) {
  t <- do.call(rbind, lapply(res$tiers, function(x) x$tidy))
  t$label <- mapply(function(v, l) or_row_label(res$varmap, v, l, res$labels), t$var, t$level)
  t$exposure <- t$var == res$exposure
  t
}

or_table_main <- function(res, digits = 2) {
  t <- res$tidy_all
  nom <- identical(res$outcome_type, "nominal")
  tier_names <- names(res$tiers)
  vm <- res$varmap
  # row order: category (nominal), then predictors in declared order, levels in model-matrix order
  last <- res$tiers[[length(res$tiers)]]$tidy
  key <- unique(last[, c("category", "var", "level")])
  key$label <- mapply(function(v, l) or_row_label(vm, v, l, res$labels), key$var, key$level)
  key$exposure <- key$var == res$exposure
  if (nom) key <- key[order(match(key$category, setdiff(res$levels, res$ref_level)), seq_len(nrow(key))), ]
  csv <- key[, c(if (nom) "category", "var", "level", "label", "exposure"), drop = FALSE]
  disp <- data.frame(Variable = key$label, stringsAsFactors = FALSE)
  if (nom) disp <- cbind(data.frame(`Outcome category` = key$category, check.names = FALSE,
                                    stringsAsFactors = FALSE), disp)
  abbr <- .or_effect_abbr(res)
  for (tn in tier_names) {
    tt <- res$tiers[[tn]]$tidy
    m <- match(paste(key$category, key$var, key$level), paste(tt$category, tt$var, tt$level))
    csv[[paste0(tn, "_ratio")]] <- tt$ratio[m]
    csv[[paste0(tn, "_ci_low")]] <- tt$ci_low[m]
    csv[[paste0(tn, "_ci_high")]] <- tt$ci_high[m]
    csv[[paste0(tn, "_p_value")]] <- tt$p_value[m]
    ttl <- sub("^model", "Model ", tn)
    disp[[sprintf("%s %s (%s%% CI)", ttl, abbr, or_ci_pct(res$alpha))]] <-
      ifelse(is.na(m), "--", .or_est_ci(tt$ratio[m], tt$ci_low[m], tt$ci_high[m], digits))
    disp[[sprintf("%s P", ttl)]] <- ifelse(is.na(m), "--", .or_pbare(tt$p_value[m]))
  }
  list(csv = csv, disp = disp)
}

or_main_footnote <- function(res) {
  tier_txt <- vapply(names(res$tiers), function(tn) {
    v <- res$tiers[[tn]]$vars
    cv <- setdiff(v, res$exposure)
    sprintf("%s: %s", sub("^model", "Model ", tn),
            if (length(cv)) paste0("exposure plus ", oxford(vapply(cv, or_label, character(1), labels = res$labels)))
            else "exposure only (unadjusted)")
  }, character(1))
  abbr <- .or_effect_abbr(res)
  c(if (identical(res$outcome_type, "ordinal"))
      sprintf("OR = common (proportional odds) odds ratio for a higher category of the outcome; CI = confidence interval. %s.",
              paste(tier_txt, collapse = "; "))
    else sprintf("RRR = relative risk ratio against the reference category '%s' (not an odds ratio against all other categories); CI = confidence interval. %s.",
                 res$ref_level, paste(tier_txt, collapse = "; ")),
    sprintf("All models were fitted to the same %s participants with complete data on every variable.",
            format(res$n_complete, big.mark = ",")),
    if (isTRUE(res$survey)) sprintf("Estimates are design-based; confidence intervals and P values use the design degrees of freedom (%g).", res$design_df))
}

or_table_po <- function(res, digits = 2) {
  po <- res$po
  rows <- NULL
  if (!is.null(po$lrt$table)) {
    t <- po$lrt$table
    rows <- rbind(rows, data.frame(
      variable = vapply(t$var, or_label, character(1), labels = res$labels),
      test = if (isTRUE(res$survey)) "Likelihood-ratio test of a nominal effect (unweighted screening only)"
             else "Likelihood-ratio test of a nominal effect",
      level = NA_character_, df = t$df, statistic = t$lrt, p_value = t$p_value,
      flagged = t$p_value < res$alpha, stringsAsFactors = FALSE))
  }
  if (!is.null(po$brant$table)) {
    b <- po$brant$table
    rows <- rbind(rows, data.frame(
      variable = ifelse(b$var == "Omnibus", "Omnibus (all covariates)",
                        vapply(b$var, function(v) if (v == "Omnibus") "Omnibus" else or_label(res$labels, v), character(1))),
      test = "Brant test", level = b$level, df = b$df, statistic = b$stat, p_value = b$p_value,
      flagged = NA, stringsAsFactors = FALSE))
  }
  if (is.null(rows)) return(NULL)
  disp <- data.frame(Variable = ifelse(is.na(rows$level), rows$variable, sprintf("%s (%s)", rows$variable, rows$level)),
                     Test = rows$test, df = rows$df,
                     `Test statistic` = .or_n(rows$statistic, 2), P = .or_pbare(rows$p_value),
                     check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = rows, disp = disp)
}

or_table_ppo <- function(res, digits = 2) {
  pp <- res$ppo
  if (is.null(pp) || is.null(pp$table) || !nrow(pp$table)) return(NULL)
  t <- pp$table
  lv <- res$levels
  t$variable <- vapply(t$var, or_label, character(1), labels = res$labels)
  t$term <- mapply(function(v, l) or_row_label(res$varmap, v, l, res$labels), t$var, t$level)
  t$split <- vapply(strsplit(t$threshold, "|", fixed = TRUE),
                    function(p) sprintf("%s or lower vs %s or higher", p[1], p[2]), character(1))
  csv <- data.frame(variable = t$variable, term = t$term, level = t$level, threshold = t$threshold,
                    split = t$split, ratio = t$ratio, ci_low = t$ci_low, ci_high = t$ci_high,
                    p_value = t$p_value, method = pp$method, stringsAsFactors = FALSE)
  disp <- data.frame(Variable = t$term, Split = t$split,
                     `OR (95% CI)` = .or_est_ci(t$ratio, t$ci_low, t$ci_high, digits),
                     P = .or_pbare(t$p_value), check.names = FALSE, stringsAsFactors = FALSE)
  names(disp)[3] <- sprintf("OR (%s%% CI)", or_ci_pct(res$alpha))
  list(csv = csv, disp = disp)
}

or_table_pred <- function(res, digits = 1) {
  pr <- res$pred$table
  if (is.null(pr)) return(NULL)
  csv <- pr[, c("scenario_label", "category", "probability", "ci_low", "ci_high")]
  names(csv)[1] <- "exposure_value"
  if (identical(res$pred$standardize, "marginal")) {
    csv$standardization <- "marginal"
    if (identical(res$pred$method, "bootstrap")) { csv$n_boot <- res$pred$n_boot; csv$n_boot_ok <- res$pred$n_boot_ok }
  }
  disp <- data.frame(Exposure = pr$scenario_label, `Outcome category` = pr$category,
                     `Predicted probability` = .or_pct(pr$probability, digits),
                     check.names = FALSE, stringsAsFactors = FALSE)
  disp[[sprintf("%s%% CI", or_ci_pct(res$alpha))]] <- ifelse(
    is.finite(pr$ci_low), sprintf("%s to %s", sprintf("%.*f", digits, 100 * pr$ci_low),
                                  sprintf("%.*f", digits, 100 * pr$ci_high)), "NA")
  list(csv = csv, disp = disp)
}

or_pred_footnote <- function(res) {
  if (identical(res$pred$standardize, "marginal")) {
    return(c(
      sprintf("Marginally standardised probabilities from the %s %s model: for each value of %s every analysed participant's exposure was set to that value, the category probabilities were predicted at the participant's observed covariate values, and the predictions were averaged over the %s analysed participants%s.",
              sub("^model", "Model ", res$primary),
              if (identical(res$outcome_type, "ordinal")) "proportional odds" else "multinomial logit",
              or_label(res$labels, res$exposure), format(res$n_complete, big.mark = ","),
              if (isTRUE(res$survey)) " (weighted by the survey weights)" else ""),
      if (identical(res$pred$method, "bootstrap")) {
        if (isTRUE(res$pred$ci_refused))
          sprintf("The bootstrap interval was refused (OR-12): only %d of %d resamples converged, below the 90%% floor.", res$pred$n_boot_ok, res$pred$n_boot)
        else sprintf("Intervals are percentile intervals from %d nonparametric bootstrap resamples (seed %d); the model was refitted in each resample and %d of %d refits converged.",
                     res$pred$n_boot, res$seed, res$pred$n_boot_ok, res$pred$n_boot)
      } else "Intervals use the delta method on the logit scale."))
  }
  c(sprintf("Predicted probabilities from the %s %s model; every covariate other than %s is held at its mean (continuous) or reference level (categorical), so these are conditional rather than marginally standardised predictions.",
            sub("^model", "Model ", res$primary),
            if (identical(res$outcome_type, "ordinal")) "proportional odds" else "multinomial logit",
            or_label(res$labels, res$exposure)),
    if (identical(res$pred$method, "bootstrap"))
      sprintf("Intervals are percentile intervals from %d parametric bootstrap draws (seed %d).", res$pred$boot, res$seed)
    else "Intervals use the delta method on the logit scale.")
}

or_table_dist <- function(res) {
  cnt <- res$counts
  csv <- data.frame(category = names(cnt), n = as.integer(cnt), proportion = as.numeric(cnt) / sum(cnt),
                    stringsAsFactors = FALSE)
  disp <- data.frame(Category = csv$category, N = formatC(csv$n, format = "d", big.mark = ","),
                     `Percent` = .or_pct(csv$proportion, 1), check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

# ---------------------------------------------------------- effect table ---

or_effect_table <- function(res) {
  et <- NULL
  nom <- identical(res$outcome_type, "nominal")
  for (tn in names(res$tiers)) {
    tt <- res$tiers[[tn]]$tidy
    for (i in seq_len(nrow(tt))) {
      et <- add_effect_rows(
        et, term = tt$var[i], analysis_id = tn, effect_type = if (nom) "other" else "OR",
        estimate = tt$ratio[i], level = tt$level[i], ci_low = tt$ci_low[i], ci_high = tt$ci_high[i],
        ci_level = 1 - res$alpha, p_value = tt$p_value[i], n_unweighted = as.integer(res$n_complete),
        design_df = if (isTRUE(res$survey)) res$design_df else NA_real_,
        weighted = isTRUE(res$survey),
        stratum_var = if (nom) "outcome_category" else NA_character_,
        stratum = if (nom) tt$category[i] else NA_character_,
        test_name = switch(res$engine_primary, clm = "ordinal::clm", polr = "MASS::polr",
                           svyolr = "survey::svyolr", multinom = "nnet::multinom"),
        model_spec_hash = res$tiers[[tn]]$hash,
        notes = if (nom) sprintf("relative risk ratio versus reference category '%s' (RRR)", res$ref_level)
                else "common (proportional odds) odds ratio for a higher outcome category",
        contrast = if (nom) "multinomial_RRR" else "proportional_odds",
        validate = FALSE)
    }
  }
  if (!is.null(res$ppo$table) && nrow(res$ppo$table)) {
    p <- res$ppo$table
    for (i in seq_len(nrow(p))) {
      et <- add_effect_rows(
        et, term = p$var[i], analysis_id = paste0(res$primary, "_ppo"), effect_type = "OR",
        estimate = p$ratio[i], level = p$level[i], ci_low = p$ci_low[i], ci_high = p$ci_high[i],
        ci_level = 1 - res$alpha, p_value = p$p_value[i], n_unweighted = as.integer(res$n_complete),
        design_df = if (isTRUE(res$survey)) res$design_df else NA_real_, weighted = isTRUE(res$survey),
        stratum_var = "threshold", stratum = p$threshold[i],
        test_name = if (isTRUE(res$survey)) "survey::svyglm (quasibinomial)" else "ordinal::clm (nominal)",
        model_spec_hash = res$tiers[[res$primary]]$hash,
        notes = "threshold-specific odds ratio for a higher outcome category (partial proportional odds)",
        contrast = "threshold_specific", validate = FALSE)
    }
  }
  et <- or_effect_rows_ext(et, res)
  v <- validate_effect_table(et)
  if (!isTRUE(v$ok)) {
    .or_stop("MS_SCHEMA_INVALID", paste("the effect table failed validation:", paste(v$errors, collapse = "; ")))
  }
  et
}

# --------------------------------------------------------------- figures ---

or_fig_forest <- function(res, path) {
  nom <- identical(res$outcome_type, "nominal")
  tt <- res$tiers[[res$primary]]$tidy
  tt$label <- mapply(function(v, l) or_row_label(res$varmap, v, l, res$labels), tt$var, tt$level)
  d <- data.frame(term = tt$label, label = tt$label, estimate = tt$ratio, ci_low = tt$ci_low,
                  ci_high = tt$ci_high, n_unweighted = as.integer(res$n_complete),
                  row_type = "level", stringsAsFactors = FALSE)
  xl <- sprintf("%s (%s%% CI)", if (nom) "Relative risk ratio" else "Common odds ratio", or_ci_pct(res$alpha))
  ttl <- sprintf("%s: %s", if (nom) "Multinomial model" else "Proportional odds model",
                 or_label(res$labels, res$outcome))
  d$panel <- if (nom) tt$category else sub("^model", "Model ", res$primary)
  fp <- forest_plot(d, preset = "multi-model", ratio = TRUE,
                    effect_label = if (nom) "RRR (95% CI)" else "OR (95% CI)", title = ttl,
                    legend_name = if (nom) sprintf("Outcome category vs %s", res$ref_level) else "Model",
                    legend_position = if (nom) "right" else "none",
                    first_col_header = "Predictor", xlab = xl,
                    footnote = if (nom) NULL else sprintf("%s adjusted for %s.", sub("^model", "Model ", res$primary),
                                                          if (length(setdiff(res$tiers[[res$primary]]$vars, res$exposure)))
                                                            oxford(vapply(setdiff(res$tiers[[res$primary]]$vars, res$exposure), or_label,
                                                                          character(1), labels = res$labels)) else "no covariates"))
  save_forest(fp, path)
  invisible(fp)
}

or_fig_predicted <- function(res, path) {
  pr <- res$pred$table
  if (is.null(pr)) return(invisible(NULL))
  K <- length(res$levels)
  pal <- if (identical(res$outcome_type, "ordinal")) grDevices::hcl.colors(K, "YlGnBu", rev = TRUE)
         else grDevices::hcl.colors(K, "Dark 3")
  pr$category <- factor(pr$category, levels = res$levels)
  pr$scenario_label <- factor(pr$scenario_label, levels = unique(pr$scenario_label))
  pr$lab <- ifelse(pr$probability >= 0.05, sprintf("%.0f%%", 100 * pr$probability), "")
  lum <- vapply(pal, function(h) { v <- grDevices::col2rgb(h)[, 1]; (0.299 * v[1] + 0.587 * v[2] + 0.114 * v[3]) / 255 }, numeric(1))
  pr$txtcol <- ifelse(lum[as.integer(pr$category)] < 0.55, "white", "grey10")
  g <- ggplot2::ggplot(pr, ggplot2::aes(x = scenario_label, y = probability, fill = category)) +
    ggplot2::geom_col(width = 0.7, colour = "white", linewidth = 0.3,
                      position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_text(ggplot2::aes(label = lab, colour = txtcol), position = ggplot2::position_stack(vjust = 0.5, reverse = TRUE),
                       size = 3, show.legend = FALSE) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(values = stats::setNames(pal, res$levels),
                               name = or_label(res$labels, res$outcome)) +
    ggplot2::scale_y_continuous(labels = function(x) sprintf("%.0f%%", 100 * x), expand = c(0, 0)) +
    ggplot2::labs(x = or_label(res$labels, res$exposure), y = "Predicted probability",
                  title = paste(strwrap(sprintf("Predicted probability of each category: %s", or_label(res$labels, res$outcome)), 48), collapse = "
"),
                  caption = paste(strwrap(sprintf("%s (%s); %s.",
                                                  sub("^model", "Model ", res$primary),
                                                  if (identical(res$outcome_type, "ordinal")) "proportional odds" else "multinomial logit",
                                                  if (identical(res$pred$standardize, "marginal")) "marginally standardised over the analysed participants"
                                                  else "other covariates at mean or reference level"), 60), collapse = "
")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption.position = "plot",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   legend.position = "right")
  if (exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    g <- ggplot2::ggplot(pr,ggplot2::aes(x=scenario_label,y=probability))+
      ggplot2::geom_col(width=.6,fill="#1B5E9B")+
      ggplot2::geom_errorbar(ggplot2::aes(ymin=ci_low,ymax=ci_high),width=.15)+
      ggplot2::facet_wrap(~category,ncol=3)+
      ggplot2::scale_y_continuous(labels=function(x)sprintf("%.0f%%",100*x),limits=c(0,1))+
      ggplot2::labs(x=or_label(res$labels,res$exposure),
        y=paste("Predicted probability:",or_label(res$labels,res$outcome)))+
      ggplot2::theme_bw(base_size=11)
  }
  w <- max(5, 1.3 * length(unique(pr$scenario_label)) + 3)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = w + 1, height = 5, dpi = 300, bg = "white")
  invisible(g)
}

# ---------------------------------------------------------- drafted prose ---

.or_tier_text <- function(res) {
  vapply(names(res$tiers), function(tn) {
    cv <- setdiff(res$tiers[[tn]]$vars, res$exposure)
    sprintf("%s (%s)", sub("^model", "Model ", tn),
            if (length(cv)) paste0("adjusted for ", oxford(vapply(cv, or_label, character(1), labels = res$labels)))
            else "unadjusted")
  }, character(1))
}

.or_exposure_phrase <- function(res) {
  k <- match(res$exposure, res$varmap$var)
  lab <- or_label(res$labels, res$exposure)
  if (identical(res$varmap$type[k], "continuous")) sprintf("each 1-unit increase in %s", lab)
  else NULL
}

.or_ref_text <- function(res) {
  vm <- res$varmap[res$varmap$type == "factor", , drop = FALSE]
  if (!nrow(vm)) return(NULL)
  sprintf("Reference categories were %s.",
          oxford(sprintf("%s for %s", vm$ref, vapply(vm$var, or_label, character(1), labels = res$labels))))
}

or_draft_methods <- function(res, digits = 2) {
  nom <- identical(res$outcome_type, "nominal")
  out_lab <- or_label(res$labels, res$outcome)
  ex_lab <- or_label(res$labels, res$exposure)
  K <- length(res$levels)
  p <- character(0)
  if (!nom) {
    p <- c(p, sprintf(paste0("The outcome, %s, has %d ordered categories (%s; the order was declared by the investigators). ",
                             "It was analysed with a proportional odds (cumulative logit) model, which estimates one common odds ratio ",
                             "for each predictor across the %d cumulative splits of the outcome. An odds ratio above 1 indicates higher ",
                             "odds of being in a higher category of the outcome. %s"),
                      out_lab, K, paste(res$levels, collapse = " < "), K - 1,
                      switch(res$engine_primary,
                             clm = "The model was fitted with cumulative link models (ordinal::clm) and cross-checked against MASS::polr; the two engines were required to agree to within 1e-4 on the log odds scale.",
                             polr = "The model was fitted with MASS::polr (the ordinal package was not available, so no second engine was used).",
                             svyolr = "The model was fitted with survey::svyolr, which is a proportional odds model with a design-based covariance matrix.")))
  } else {
    p <- c(p, sprintf(paste0("The outcome, %s, has %d unordered categories. A multinomial (baseline-category) logit model was fitted with ",
                             "nnet::multinom, with '%s' as the reference category (%s). Each coefficient is reported as a relative risk ratio ",
                             "(RRR): the multiplicative change in the ratio of the probability of an outcome category to the probability of ",
                             "the reference category. Relative risk ratios are not odds ratios against all other categories combined, and ",
                             "they do not describe a shift in the whole outcome distribution. Confidence intervals are Wald intervals from ",
                             "the observed information matrix."),
                      out_lab, K, res$ref_level, res$ref_rule))
  }
  ex_phr <- .or_exposure_phrase(res)
  p <- c(p, sprintf("The exposure was %s%s. The models were: %s.", ex_lab,
                    if (!is.null(ex_phr)) sprintf(", entered as a linear term (effects are given per 1-unit increase)") else "",
                    paste(.or_tier_text(res), collapse = "; ")),
         .or_ref_text(res))
  p <- c(p, sprintf("Wald %s%% confidence intervals and two-sided P values are reported%s.", or_ci_pct(res$alpha),
                    if (isTRUE(res$survey)) sprintf(" using the design degrees of freedom (%g) from the declared sampling weights, strata and primary sampling units", res$design_df) else ""))
  if (isTRUE(res$survey)) {
    p <- c(p, survey_weighting_statement("the tables and figures"))
  }
  if (!nom) {
    if (isTRUE(res$survey)) {
      p <- c(p, paste0("The proportional odds assumption was screened with likelihood-ratio tests of nominal effects for each covariate on the unweighted data, ",
                       "which are not design-based; where it was violated, threshold-specific odds ratios were obtained from design-based ",
                       "quasi-binomial logistic models, one for each cumulative split, and reported alongside the common odds ratio."))
    } else {
      p <- c(p, paste0("The proportional odds assumption was assessed with likelihood-ratio tests of nominal effects for each covariate; ",
                       "where it was violated, a partial proportional odds model was fitted."))
      if (isTRUE(res$po$brant$ok)) {
        p <- c(p, "The Brant test was also computed.")
      } else if (!is.null(res$po$brant$note)) {
        p <- c(p, "The Brant test was not computed because the brant package was not available.")
      }
    }
  }
  if (!is.null(res$pred$table) && identical(res$pred$standardize, "marginal")) {
    p <- c(p, sprintf(paste0("Predicted probabilities of each outcome category were marginally standardised: for each %s every analysed participant's exposure was set to that value, ",
                             "the category probabilities were predicted from the %s model at the participant's observed covariate values, and the predictions were averaged over the %s analysed participants%s. %s"),
                      if (length(res$pred$labels) == 2 && grepl("percentile", res$pred$labels[1])) "value (the 25th and 75th percentiles of the exposure)" else "level of the exposure",
                      sub("^model", "Model ", res$primary), format(res$n_complete, big.mark = ","),
                      if (isTRUE(res$survey)) ", weighting each participant by the survey weight" else "",
                      if (identical(res$pred$method, "bootstrap")) {
                        if (isTRUE(res$pred$ci_refused))
                          sprintf("A percentile bootstrap interval was attempted with %d resamples (the model was refitted in each), but only %d converged, below the 90%% floor, so no interval is reported.", res$pred$n_boot, res$pred$n_boot_ok)
                        else sprintf("Intervals are percentile intervals from %d nonparametric bootstrap resamples (seed %d), refitting the model in each resample; %d of %d refits converged.", res$pred$n_boot, res$seed, res$pred$n_boot_ok, res$pred$n_boot)
                      } else "Intervals were obtained with the delta method on the logit scale."))
  } else if (!is.null(res$pred$table)) {
    p <- c(p, sprintf("Predicted probabilities of each outcome category were computed for %s, with every other covariate held at its mean (continuous) or reference level (categorical); intervals %s.",
                      if (length(res$pred$labels) == 2 && grepl("percentile", res$pred$labels[1]))
                        sprintf("the 25th and 75th percentiles of %s", ex_lab) else sprintf("each level of %s", ex_lab),
                      if (identical(res$pred$method, "bootstrap"))
                        sprintf("are percentile intervals from %d parametric bootstrap draws (seed %d)", res$pred$boot, res$seed)
                      else "were obtained with the delta method on the logit scale"))
  }
  p <- c(p, or_draft_ext_methods(res))
  vars_used <- res$varmap$var
  if (res$n_input - res$n_complete > 0) {
    p <- c(p, missing_data_statement(vapply(c(res$outcome, vars_used), or_label, character(1), labels = res$labels),
                                     res$n_input - res$n_complete, res$n_input))
  } else {
    p <- c(p, sprintf("There were no missing values in the %s analysed participants.", format(res$n_input, big.mark = ",")))
  }
  pk <- unique(c(switch(res$engine_primary, clm = "ordinal", polr = "MASS", svyolr = "survey", multinom = "nnet"),
                 if (identical(res$engine_primary, "clm")) "MASS",
                 if (isTRUE(res$po$brant$ok)) "brant", "ggplot2"))
  p <- c(p, software_statement(pk, res$alpha))
  c("## Statistical methods", "", paste(p[nzchar(p)], collapse = " "), "")
}

.or_range_text <- function(x, digits = 2) {
  if (!length(x)) return("")
  sprintf("%s to %s", .or_n(min(x), digits), .or_n(max(x), digits))
}

or_draft_results <- function(res, digits = 2) {
  nom <- identical(res$outcome_type, "nominal")
  out_lab <- or_label(res$labels, res$outcome)
  ex_lab <- or_label(res$labels, res$exposure)
  abbr <- .or_effect_abbr(res)
  cnt <- res$counts
  par <- character(0)
  dist <- paste(sprintf("%s (n = %s, %s)", names(cnt), formatC(as.integer(cnt), format = "d", big.mark = ","),
                        .or_pct(as.numeric(cnt) / sum(cnt), 1)), collapse = "; ")
  par <- c(par, sprintf("%s participants contributed to the analysis%s. The distribution of %s was: %s.",
                        format(res$n_complete, big.mark = ","),
                        if (res$n_input > res$n_complete) sprintf(" (%s of %s excluded for missing data)",
                                                                  format(res$n_input - res$n_complete, big.mark = ","),
                                                                  format(res$n_input, big.mark = ",")) else "",
                        out_lab, dist))
  prim <- res$tiers[[res$primary]]$tidy
  ex_rows <- prim[prim$var == res$exposure, , drop = FALSE]
  k <- match(res$exposure, res$varmap$var)
  per_unit <- identical(res$varmap$type[k], "continuous")
  contrast <- function(i) {
    if (per_unit) sprintf("each 1-unit increase in %s", ex_lab)
    else sprintf("%s = %s compared with %s", ex_lab, ex_rows$level[i], res$varmap$ref[k])
  }
  dirword <- function(r, lo, hi, hi_word, lo_word) {
    if (is.finite(lo) && is.finite(hi) && lo > 1) hi_word
    else if (is.finite(lo) && is.finite(hi) && hi < 1) lo_word
    else "includes 1, so there is no clear difference"
  }
  prim_name <- sub("^model", "Model ", res$primary)
  if (!nom) {
    for (i in seq_len(nrow(ex_rows))) {
      r <- ex_rows[i, ]
      par <- c(par, sprintf(
        "In %s, %s was associated with a common odds ratio of %s (%s%% CI %s; %s) for being in a higher category of %s; the interval %s.",
        prim_name, contrast(i), .or_n(r$ratio, digits), or_ci_pct(res$alpha), .or_ci(r$ci_low, r$ci_high, digits),
        .or_pp(r$p_value), out_lab,
        dirword(r$ratio, r$ci_low, r$ci_high, "excludes 1, indicating higher odds of a higher category", "excludes 1, indicating lower odds of a higher category")))
      if (length(res$tiers) > 1) {
        others <- setdiff(names(res$tiers), res$primary)
        txt <- vapply(others, function(tn) {
          q <- res$tiers[[tn]]$tidy; q <- q[q$var == res$exposure, , drop = FALSE][i, ]
          sprintf("%s %s (%s%% CI %s)", sub("^model", "Model ", tn), .or_n(q$ratio, digits), or_ci_pct(res$alpha),
                  .or_ci(q$ci_low, q$ci_high, digits))
        }, character(1))
        par <- c(par, sprintf("The odds ratios in the other models were %s.", paste(txt, collapse = "; ")))
      }
    }
  } else {
    for (cat in setdiff(res$levels, res$ref_level)) {
      rr <- ex_rows[ex_rows$category == cat, , drop = FALSE]
      for (i in seq_len(nrow(rr))) {
        r <- rr[i, ]
        par <- c(par, sprintf(
          "In %s, %s was associated with a relative risk ratio of %s (%s%% CI %s; %s) for '%s' versus the reference category '%s'; the interval %s.",
          prim_name,
          if (per_unit) sprintf("each 1-unit increase in %s", ex_lab) else sprintf("%s = %s compared with %s", ex_lab, r$level, res$varmap$ref[k]),
          .or_n(r$ratio, digits), or_ci_pct(res$alpha), .or_ci(r$ci_low, r$ci_high, digits), .or_pp(r$p_value), cat, res$ref_level,
          dirword(r$ratio, r$ci_low, r$ci_high, "excludes 1, indicating a higher relative probability of this category", "excludes 1, indicating a lower relative probability of this category")))
      }
    }
    par <- c(par, "These are relative risk ratios against the reference category, not odds ratios against all other categories combined.")
  }
  # ---- proportional odds assessment ---------------------------------------
  if (!nom) {
    po <- res$po
    if (is.null(po) || (!isTRUE(po$lrt$ok) && !isTRUE(po$brant$ok))) {
      par <- c(par, sprintf("The proportional odds assumption could not be assessed (%s); the common odds ratio should not be treated as established.",
                            po$not_assessed_reason %||% "no test was available"))
    } else {
      t <- po$lrt$table
      if (length(res$flagged_ids)) {
        if (!is.null(t)) {
          ft <- t[t$id %in% res$flagged_ids, , drop = FALSE]
          chunk <- sprintf("%s (likelihood-ratio chi-square %s on %d df, %s)",
                           vapply(ft$var, or_label, character(1), labels = res$labels),
                           .or_n(ft$lrt, 1), as.integer(ft$df), .or_pp(ft$p_value))
        } else {
          bt <- po$brant$table; bt <- bt[bt$var != "Omnibus", , drop = FALSE]
          fv <- res$varmap$var[match(res$flagged_ids, res$varmap$id)]
          chunk <- vapply(fv, function(v) {
            q <- bt[bt$var == v, , drop = FALSE]; q <- q[which.min(q$p_value), , drop = FALSE]
            sprintf("%s (Brant chi-square %s on %d df, %s)", or_label(res$labels, v), .or_n(q$stat, 1),
                    as.integer(q$df), .or_pp(q$p_value))
          }, character(1))
        }
        par <- c(par, sprintf("The proportional odds assumption was rejected for %s.%s", oxford(chunk),
                              if (isTRUE(res$survey)) " This screening test is not design-based." else ""))
        pp <- res$ppo
        if (isTRUE(pp$ok) && !is.null(pp$table) && nrow(pp$table)) {
          for (vv in unique(pp$table$var)) {
            q <- pp$table[pp$table$var == vv, , drop = FALSE]
            lvls <- unique(q$level)
            for (lv in lvls) {
              qq <- if (is.na(lv)) q[is.na(q$level), ] else q[!is.na(q$level) & q$level == lv, ]
              lab <- or_row_label(res$varmap, vv, if (is.na(lv)) NA_character_ else lv, res$labels)
              com <- prim[prim$var == vv & ((is.na(prim$level) & is.na(lv)) | (!is.na(prim$level) & !is.na(lv) & prim$level == lv)), , drop = FALSE]
              par <- c(par, sprintf(
                "%s the odds ratio for %s ranged from %s (threshold %s) to %s (threshold %s) across the %d thresholds%s.",
                if (isTRUE(res$survey)) "In the design-based cut-specific models," else "In the partial proportional odds model,",
                lab, .or_n(min(qq$ratio), digits), qq$threshold[which.min(qq$ratio)],
                .or_n(max(qq$ratio), digits), qq$threshold[which.max(qq$ratio)], nrow(qq),
                if (nrow(com)) sprintf(", against the common odds ratio of %s in the proportional odds model", .or_n(com$ratio[1], digits)) else ""))
            }
          }
          par <- c(par, "Both sets of estimates are reported (Table: partial proportional odds); the common odds ratio is an average over thresholds and should be read with that in mind.")
        } else {
          par <- c(par, sprintf("The partial proportional odds model could not be fitted (%s); the proportional odds estimates are shown without a threshold-specific alternative and should be interpreted with caution.",
                                pp$note %||% "no reason recorded"))
        }
      } else if (is.null(t)) {
        par <- c(par, "No covariate showed evidence against proportional odds in the Brant test.")
      } else if (!is.null(t)) {
        par <- c(par, sprintf("No covariate showed evidence against proportional odds (smallest likelihood-ratio %s%s).",
                              .or_pp(min(t$p_value, na.rm = TRUE)),
                              if (isTRUE(res$survey)) "; a screening test on the unweighted data, not design-based" else ""))
      }
      b <- po$brant
      if (isTRUE(b$ok)) {
        om <- b$table[b$table$var == "Omnibus", , drop = FALSE]
        if (nrow(om)) par <- c(par, sprintf("The Brant omnibus test gave chi-square %s on %d df (%s).",
                                            .or_n(om$stat, 1), as.integer(om$df), .or_pp(om$p_value)))
      }
    }
  }
  # ---- predicted probabilities ---------------------------------------------
  pr <- res$pred$table
  if (!is.null(pr)) {
    sc <- res$pred$labels
    cats <- if (nom) res$levels else res$levels[c(1, length(res$levels))]
    txt <- character(0)
    for (cat in unique(cats)) {
      q <- pr[pr$category == cat, , drop = FALSE]
      seg <- sprintf("%s for %s (%s%% CI %s)", .or_pct(q$probability, 1), q$scenario_label, or_ci_pct(res$alpha),
                     ifelse(is.finite(q$ci_low), sprintf("%s to %s", sprintf("%.1f%%", 100 * q$ci_low), sprintf("%.1f%%", 100 * q$ci_high)), "NA"))
      txt <- c(txt, sprintf("%s was %s", if (length(txt)) sprintf("that of category '%s'", cat) else sprintf("category '%s'", cat),
                            paste(seg, collapse = " and ")))
    }
    if (identical(res$pred$standardize, "marginal")) {
      if (!any(is.finite(pr$ci_low))) {
        txt <- character(0)
        for (cat in unique(cats)) {
          q <- pr[pr$category == cat, , drop = FALSE]
          txt <- c(txt, sprintf("%s was %s", if (length(txt)) sprintf("that of category '%s'", cat) else sprintf("category '%s'", cat),
                                paste(sprintf("%s for %s", .or_pct(q$probability, 1), q$scenario_label), collapse = " and ")))
        }
      }
      par <- c(par, sprintf("After marginal standardisation over the analysed participants, the predicted probability of %s.",
                            paste(txt, collapse = "; ")))
    } else {
    par <- c(par, sprintf("With the other covariates at their mean or reference level, the predicted probability of %s.",
                          paste(txt, collapse = "; ")))
    }
  }
  par <- c(par, or_draft_ext_results(res, digits))
  c("## Results", "", paste(par, collapse = " "), "")
}

# ======================================================================== #
# WP-M1 extensions (2026-10-04): trend test, subgroup, E-value tables and
# figure, effect-table rows and drafted prose. Nothing here runs unless the
# matching option was given.
# ======================================================================== #

.or_ext_abbr <- function(res) if (identical(res$outcome_type, "nominal")) "RRR" else "OR"

# "Outcome category" prefix columns for a nominal table
.or_cat_col <- function(res, x) if (identical(res$outcome_type, "nominal")) x else NULL

or_table_trend <- function(res, digits = 2) {
  t <- res$trend
  nom <- identical(res$outcome_type, "nominal")
  abbr <- .or_ext_abbr(res)
  csv <- t
  csv$tier <- t$tier
  disp <- data.frame(Model = sub("^model", "Model ", t$tier), stringsAsFactors = FALSE)
  if (nom) disp[["Outcome category"]] <- t$category
  disp[[sprintf("Per-level %s (%s%% CI)", abbr, or_ci_pct(res$alpha))]] <- .or_est_ci(t$ratio, t$ci_low, t$ci_high, digits)
  disp[["P (Wald)"]] <- .or_pbare(t$p_value)
  disp[["Departure from log-linear trend: chi-square (df)"]] <- sprintf("%s (%d)", .or_n(t$lrt_departure_chisq, 1), as.integer(t$lrt_departure_df))
  disp[["P (departure)"]] <- .or_pbare(t$lrt_departure_p)
  list(csv = csv, disp = disp)
}

or_trend_footnote <- function(res) {
  c(sprintf("The exposure %s was entered as an integer score 1 to %d (order: %s) in place of its level indicators, in the same %s participants; the departure test compares the factor model with the score model by a likelihood-ratio test.",
            or_label(res$labels, res$exposure), length(res$exposure_order), paste(res$exposure_order, collapse = " < "),
            format(res$n_complete, big.mark = ",")),
    "When the departure test rejects a log-linear trend the level contrasts are primary and the per-level ratio is a summary only.")
}

or_table_subgroup <- function(res, digits = 2) {
  s <- res$subgroups$strata
  nom <- identical(res$outcome_type, "nominal")
  abbr <- .or_ext_abbr(res)
  csv <- s
  csv$subgroup_label <- vapply(s$subgroup, or_label, character(1), labels = res$labels)
  disp <- data.frame(Subgroup = csv$subgroup_label, Level = s$level, N = formatC(s$n_stratum, format = "d", big.mark = ","),
                     stringsAsFactors = FALSE)
  if (nom) disp[["Outcome category"]] <- s$category
  disp[[sprintf("%s (%s%% CI)", abbr, or_ci_pct(res$alpha))]] <- ifelse(is.finite(s$ratio), .or_est_ci(s$ratio, s$ci_low, s$ci_high, digits), "NA")
  disp[["P"]] <- ifelse(is.finite(s$p_value), .or_pbare(s$p_value), "NA")
  list(csv = csv, disp = disp)
}

or_table_subgroup_inter <- function(res) {
  i <- res$subgroups$interaction
  csv <- i
  csv$subgroup_label <- vapply(i$subgroup, or_label, character(1), labels = res$labels)
  disp <- data.frame(Subgroup = csv$subgroup_label, N = formatC(i$n, format = "d", big.mark = ","),
                     `Chi-square (df)` = ifelse(is.finite(i$lrt_chisq), sprintf("%s (%d)", .or_n(i$lrt_chisq, 1), as.integer(i$lrt_df)), "NA"),
                     `P interaction` = .or_pbare(i$p_interaction), `P (BH-adjusted)` = .or_pbare(i$p_bh),
                     check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

or_subgroup_footnote <- function(res) {
  sg <- res$subgroups
  c(sprintf("Within each stratum the %s model was refitted without the stratifying variable; the ratio is for %s. P for interaction is a likelihood-ratio test of exposure by subgroup%s; Benjamini-Hochberg adjusted across the %d subgroup variable(s).",
            sub("^model", "Model ", res$primary), sg$exposure_text,
            if (identical(res$outcome_type, "nominal")) sprintf(" (%d df per subgroup level beyond the first)", length(res$levels) - 1) else "",
            nrow(sg$interaction)),
    "These analyses are exploratory.")
}

or_table_evalue <- function(res, digits = 2) {
  e <- res$evalues
  nom <- identical(res$outcome_type, "nominal")
  csv <- e
  disp <- data.frame(Contrast = e$contrast, stringsAsFactors = FALSE)
  if (nom) disp <- cbind(data.frame(`Outcome category` = e$category, check.names = FALSE, stringsAsFactors = FALSE), disp)
  disp[[sprintf("%s (%s%% CI)", .or_ext_abbr(res), or_ci_pct(res$alpha))]] <- .or_est_ci(e$estimate, e$ci_low, e$ci_high, digits)
  disp[["E-value (point)"]] <- .or_n(e$evalue_point, 2)
  disp[["E-value (CI limit)"]] <- .or_n(e$evalue_ci, 2)
  list(csv = csv, disp = disp)
}

or_evalue_footnote <- function(res) {
  c(if (isTRUE(res$evalue_rare)) "Each odds ratio was used as an approximate risk ratio (outcome declared rare)."
    else "Each odds ratio was converted to an approximate risk ratio by the square root (outcome declared not rare).",
    sprintf("E-values (VanderWeele and Ding 2017) were computed with %s; the CI limit is the limit closer to the null (1 when the interval includes the null).", res$evalue_engine))
}

# rows added to the effect table for the trend and subgroup options
or_effect_rows_ext <- function(et, res) {
  nom <- identical(res$outcome_type, "nominal")
  if (!is.null(res$trend)) {
    t <- res$trend
    for (i in seq_len(nrow(t))) {
      et <- add_effect_rows(
        et, term = res$exposure, analysis_id = paste0(t$tier[i], "_trend"), effect_type = if (nom) "other" else "OR",
        estimate = t$ratio[i], level = "per level (integer score)", ci_low = t$ci_low[i], ci_high = t$ci_high[i],
        ci_level = 1 - res$alpha, p_value = t$p_value[i], n_unweighted = as.integer(res$n_complete),
        weighted = FALSE, stratum_var = if (nom) "outcome_category" else NA_character_,
        stratum = if (nom) t$category[i] else NA_character_,
        test_name = if (nom) "nnet::multinom" else switch(res$engine_primary, clm = "ordinal::clm", polr = "MASS::polr"),
        model_spec_hash = res$tiers[[t$tier[i]]]$hash,
        notes = if (nom) sprintf("per-level relative risk ratio from the integer-score model (reference category '%s'); departure from log-linear trend LRT P = %s",
                                 res$ref_level, .or_pbare(t$lrt_departure_p[i]))
                else sprintf("per-level common odds ratio from the integer-score model; departure from log-linear trend LRT P = %s",
                             .or_pbare(t$lrt_departure_p[i])),
        contrast = if (nom) "trend_score_RRR" else "trend_score_OR", validate = FALSE)
    }
  }
  if (!is.null(res$subgroups)) {
    s <- res$subgroups$strata
    s <- s[is.finite(s$ratio), , drop = FALSE]
    for (i in seq_len(nrow(s))) {
      et <- add_effect_rows(
        et, term = res$exposure, analysis_id = paste0(res$primary, "_subgroup"), effect_type = if (nom) "other" else "OR",
        estimate = s$ratio[i], level = sprintf("%s = %s", s$subgroup[i], s$level[i]), ci_low = s$ci_low[i], ci_high = s$ci_high[i],
        ci_level = 1 - res$alpha, p_value = s$p_value[i], n_unweighted = as.integer(s$n_stratum[i]),
        weighted = FALSE, stratum_var = if (nom) "outcome_category" else s$subgroup[i],
        stratum = if (nom) s$category[i] else s$level[i],
        test_name = if (nom) "nnet::multinom" else switch(res$engine_primary, clm = "ordinal::clm", polr = "MASS::polr"),
        model_spec_hash = res$tiers[[res$primary]]$hash,
        notes = sprintf("within-stratum ratio for %s", res$subgroups$exposure_text),
        contrast = if (nom) "subgroup_stratum_RRR" else "subgroup_stratum_OR", validate = FALSE)
    }
  }
  et
}

# forest of the within-stratum ratios, one dodged series per outcome category
or_fig_subgroup <- function(res, path) {
  sg <- res$subgroups
  nom <- identical(res$outcome_type, "nominal")
  panels <- if (nom) setdiff(res$levels, res$ref_level) else sub("^model", "Model ", res$primary)
  rows <- list()
  push <- function(term, label, group, row_type, p_int, est, lo, hi, n, panel) {
    rows[[length(rows) + 1]] <<- data.frame(term = term, label = label, group = group, row_type = row_type, p_interaction = p_int,
                                            estimate = est, ci_low = lo, ci_high = hi, n_unweighted = as.integer(n),
                                            panel = panel, stringsAsFactors = FALSE)
  }
  if (!is.null(sg$overall)) {
    for (pn in panels) {
      o <- if (nom) sg$overall[sg$overall$category == pn, , drop = FALSE] else sg$overall
      if (nrow(o)) push("Overall", "Overall", NA_character_, "overall", NA_real_, o$ratio, o$ci_low, o$ci_high, res$n_complete, pn)
    }
  }
  for (sv in sg$interaction$subgroup) {
    lab <- or_label(res$labels, sv)
    pint <- sg$interaction$p_interaction[sg$interaction$subgroup == sv]
    push(paste0("hdr:", sv), lab, lab, "header", pint, NA_real_, NA_real_, NA_real_, NA_integer_, panels[1])
    ss <- sg$strata[sg$strata$subgroup == sv, , drop = FALSE]
    for (lv in unique(ss$level)) {
      for (pn in panels) {
        q <- if (nom) ss[ss$level == lv & ss$category == pn, , drop = FALSE] else ss[ss$level == lv, , drop = FALSE]
        if (!nrow(q)) next
        push(paste0(sv, "=", lv), paste0("  ", lv), lab, "level", NA_real_, q$ratio[1], q$ci_low[1], q$ci_high[1], q$n_stratum[1], pn)
      }
    }
  }
  d <- do.call(rbind, rows)
  d$panel <- factor(d$panel, levels = panels)
  xl <- sprintf("%s (%s%% CI), %s", if (nom) "Relative risk ratio" else "Common odds ratio", or_ci_pct(res$alpha), sg$exposure_text)
  fp <- forest_plot(d, preset = "multi-model", ratio = TRUE,
                    effect_label = sprintf("%s (%s%% CI)", .or_ext_abbr(res), or_ci_pct(res$alpha)),
                    title = sprintf("Subgroup analysis: %s", or_label(res$labels, res$outcome)),
                    legend_name = if (nom) sprintf("Outcome category vs %s", res$ref_level) else "Model",
                    legend_position = if (nom) "right" else "none",
                    first_col_header = "Subgroup", xlab = xl,
                    footnote = sprintf("P = likelihood-ratio test of exposure by subgroup interaction (unadjusted for multiplicity; adjusted P in the table). Each stratum: %s model without the stratifying variable.",
                                       sub("^model", "Model ", res$primary)))
  save_forest(fp, path)
  invisible(fp)
}

or_draft_ext_methods <- function(res) {
  p <- character(0)
  nom <- identical(res$outcome_type, "nominal")
  abbr <- .or_ext_abbr(res)
  ex_lab <- or_label(res$labels, res$exposure)
  if (!is.null(res$trend)) {
    K <- length(res$exposure_order)
    p <- c(p, sprintf(paste0("To examine whether the association was log-linear across the %d ordered levels of %s (%s), the exposure was also entered as an integer score ",
                             "(1 to %d) in place of the level indicators in every covariate tier, fitted to the same participants. The factor and score models were compared with a ",
                             "likelihood-ratio test of departure from a log-linear trend (%s degrees of freedom). The per-level %s from the score model is reported as a summary; ",
                             "where the test rejected a log-linear trend, the level contrasts are the primary result and the per-level %s is a summary only."),
                      K, ex_lab, paste(res$exposure_order, collapse = " < "), K,
                      if (nom) sprintf("(%d - 2) x (%d - 1) = %d", K, length(res$levels), (K - 2) * (length(res$levels) - 1)) else sprintf("%d - 2 = %d", K, K - 2),
                      abbr, abbr))
  }
  if (!is.null(res$subgroups)) {
    sg <- res$subgroups
    vl <- oxford(vapply(sg$interaction$subgroup, or_label, character(1), labels = res$labels))
    p <- c(p, sprintf(paste0("Pre-specified subgroup analyses were performed by %s. Within each stratum the %s model was refitted without the stratifying variable, with the exposure entered as %s. ",
                             "Heterogeneity was tested with a likelihood-ratio test of the exposure-by-subgroup interaction (%s); the P values were adjusted across the %d subgroup variable(s) ",
                             "with the Benjamini-Hochberg procedure. These analyses are exploratory."),
                      vl, sub("^model", "Model ", res$primary), sg$exposure_text,
                      if (nom) "(levels - 1) x (outcome categories - 1) degrees of freedom" else "levels - 1 degrees of freedom",
                      nrow(sg$interaction)))
  }
  if (!is.null(res$evalues)) {
    p <- c(p, sprintf(paste0("Sensitivity to unmeasured confounding was summarised with E-values (VanderWeele and Ding 2017) for the %s exposure contrasts and for the confidence limit closer to the null, ",
                             "computed with %s. %s"),
                      sub("^model", "Model ", res$primary), res$evalue_engine,
                      if (isTRUE(res$evalue_rare)) "The outcome was declared rare, so each odds ratio was used as an approximate risk ratio."
                      else "The outcome was declared not rare, so each ratio was converted to an approximate risk ratio by its square root before the E-value was computed."))
  }
  p
}

or_draft_ext_results <- function(res, digits = 2) {
  par <- character(0)
  nom <- identical(res$outcome_type, "nominal")
  abbr <- .or_ext_abbr(res)
  ex_lab <- or_label(res$labels, res$exposure)
  prim_name <- sub("^model", "Model ", res$primary)
  if (!is.null(res$trend)) {
    t <- res$trend[res$trend$tier == res$primary, , drop = FALSE]
    t1 <- t[1, ]
    rej <- is.finite(t1$lrt_departure_p) && t1$lrt_departure_p < res$alpha
    par <- c(par, sprintf("In %s, the likelihood-ratio test of departure from a log-linear trend across the levels of %s gave a chi-square of %s on %d df (%s)%s.",
                          prim_name, ex_lab, .or_n(t1$lrt_departure_chisq, 1), as.integer(t1$lrt_departure_df), .or_pp(t1$lrt_departure_p),
                          if (rej) "; the level contrasts are therefore the primary result and the per-level ratio is a summary only"
                          else "; there was no clear departure, and the per-level ratio is given as a summary alongside the level contrasts"))
    for (i in seq_len(nrow(t))) {
      par <- c(par, sprintf("The per-level %s was %s (%s%% CI %s; %s)%s.", abbr, .or_n(t$ratio[i], digits), or_ci_pct(res$alpha),
                            .or_ci(t$ci_low[i], t$ci_high[i], digits), .or_pp(t$p_value[i]),
                            if (nom) sprintf(" for '%s' versus '%s'", t$category[i], res$ref_level) else ""))
    }
  }
  if (!is.null(res$subgroups)) {
    sg <- res$subgroups$interaction
    chunk <- sprintf("%s (%s; Benjamini-Hochberg adjusted %s)", vapply(sg$subgroup, or_label, character(1), labels = res$labels),
                     .or_pp(sg$p_interaction), .or_pp(sg$p_bh))
    par <- c(par, sprintf("In the pre-specified subgroup analyses the likelihood-ratio P values for interaction with the exposure were: %s.", paste(chunk, collapse = "; ")))
  }
  if (!is.null(res$evalues)) {
    e <- res$evalues
    chunk <- sprintf("%s%s: E-value %s (confidence limit %s)", if (nom) sprintf("'%s' versus '%s', ", e$category, res$ref_level) else "",
                     e$contrast, .or_n(e$evalue_point, 2), .or_n(e$evalue_ci, 2))
    par <- c(par, sprintf("For the %s exposure contrasts, the E-values for the point estimate (and for the confidence limit closer to the null) were: %s.",
                          prim_name, paste(chunk, collapse = "; ")))
  }
  par
}
