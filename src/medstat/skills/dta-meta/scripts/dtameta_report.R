#!/usr/bin/env Rscript
# dtameta_report.R -- tables, figures, effect table and drafted prose for the
# dta-meta module. Every number in a drafted sentence is formatted from the
# fitted results object; nothing is retyped.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 1).

.dm_f <- function(x, digits = 2) formatC(x, format = "f", digits = digits)
.dm_ci <- function(est, lo, hi, digits = 2) sprintf("%s (%s to %s)", .dm_f(est, digits), .dm_f(lo, digits), .dm_f(hi, digits))
.dm_pct <- function(alpha) { v <- 100 * (1 - alpha); if (abs(v - round(v)) < 1e-9) sprintf("%d", round(v)) else sprintf("%.1f", v) }
.dm_p <- function(p) if (!is.finite(p)) "not estimable" else if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)
.dm_pcell <- function(p) if (!is.finite(p)) NA_character_ else if (p < 0.001) "<0.001" else sprintf("%.3f", p)

.dm_test_lab <- function(res) dm_label(res$labels, "index_test", "the index test")
.dm_cond_lab <- function(res) dm_label(res$labels, "target_condition", "the target condition")

.dm_engine_name <- function(e) switch(e, mada = "mada::reitsma()", glmer = "lme4::glmer()", e)

# ---------------------------------------------------------------- tables ----

dm_table_pooled <- function(res, digits = 2) {
  p <- res$pooled; pc <- .dm_pct(res$alpha)
  m <- c("Pooled sensitivity", "Pooled specificity", "Positive likelihood ratio", "Negative likelihood ratio", "Diagnostic odds ratio")
  est <- c(p$sens, p$spec, p$lr_pos, p$lr_neg, p$dor)
  lo <- c(p$sens_ci[1], p$spec_ci[1], p$lr_pos_ci[1], p$lr_neg_ci[1], p$dor_ci[1])
  hi <- c(p$sens_ci[2], p$spec_ci[2], p$lr_pos_ci[2], p$lr_neg_ci[2], p$dor_ci[2])
  pil <- c(p$sens_pi[1], p$spec_pi[1], NA, NA, NA); pih <- c(p$sens_pi[2], p$spec_pi[2], NA, NA, NA)
  csv <- data.frame(measure = m, estimate = est, ci_low = lo, ci_high = hi, pi_low = pil, pi_high = pih,
                    stringsAsFactors = FALSE)
  disp <- data.frame(Measure = m, Estimate = .dm_ci(est, lo, hi, digits), stringsAsFactors = FALSE)
  disp[[sprintf("%s%% prediction interval", pc)]] <- ifelse(is.na(pil), NA_character_,
                                                           sprintf("%s to %s", .dm_f(pil, digits), .dm_f(pih, digits)))
  names(disp)[2] <- sprintf("Estimate (%s%% CI)", pc)
  list(csv = csv, disp = disp)
}

dm_table_variance <- function(res, digits = 2) {
  p <- res$pooled; hs <- p$hsroc
  prm <- c("Between-study variance of logit sensitivity", "Between-study variance of logit specificity",
           "Between-study SD of logit sensitivity", "Between-study SD of logit specificity",
           "Correlation of logit sensitivity and logit specificity (between studies)",
           "HSROC accuracy parameter (Lambda)", "HSROC threshold parameter (Theta)", "HSROC shape parameter (beta)",
           "HSROC variance of accuracy (sigma^2 alpha)", "HSROC variance of threshold (sigma^2 theta)")
  val <- c(p$tau2_sens, p$tau2_spec, p$tau_sens, p$tau_spec, p$rho, hs$lambda, hs$theta, hs$beta, hs$var_alpha, hs$var_theta)
  grp <- c(rep("Bivariate", 5), rep("HSROC equivalent (Harbord 2007)", 5))
  csv <- data.frame(group = grp, parameter = prm, estimate = val, stringsAsFactors = FALSE)
  disp <- data.frame(Group = grp, Parameter = prm, Estimate = ifelse(is.finite(val), .dm_f(val, max(digits, 2)), NA_character_),
                     stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

dm_table_studies <- function(res, digits = 2) {
  s <- res$study_table
  note <- ifelse(s$continuity_corrected, "0.5 added to each cell for display", NA_character_)
  csv <- data.frame(study = s$study, year = s$year, tp = s$tp, fp = s$fp, fn = s$fn, tn = s$tn,
                    sensitivity = s$sens, sens_ci_low = s$sens_lo, sens_ci_high = s$sens_hi,
                    specificity = s$spec, spec_ci_low = s$spec_lo, spec_ci_high = s$spec_hi,
                    continuity_corrected = s$continuity_corrected, stringsAsFactors = FALSE)
  pc <- .dm_pct(res$alpha)
  disp <- data.frame(Study = s$study, TP = s$tp, FP = s$fp, FN = s$fn, TN = s$tn,
                     Sens = .dm_ci(s$sens, s$sens_lo, s$sens_hi, digits),
                     Spec = .dm_ci(s$spec, s$spec_lo, s$spec_hi, digits), stringsAsFactors = FALSE)
  names(disp)[6:7] <- c(sprintf("Sensitivity (%s%% CI)", pc), sprintf("Specificity (%s%% CI)", pc))
  if (any(is.finite(s$year))) disp <- cbind(disp[1], Year = ifelse(is.finite(s$year), sprintf("%d", as.integer(s$year)), NA_character_), disp[-1])
  if (any(s$continuity_corrected)) disp$Note <- note
  list(csv = csv, disp = disp)
}

dm_table_threshold <- function(res, digits = 2) {
  th <- res$threshold
  csv <- data.frame(comparison = "Logit sensitivity vs logit false-positive rate", rho = th$rho, p_value = th$p,
                    n_studies = th$n, flagged = th$flagged, stringsAsFactors = FALSE)
  if (!is.null(th$extra)) {
    ex <- th$extra; ex$flagged <- NA
    csv <- rbind(csv, ex[, names(csv)])
  }
  disp <- data.frame(Comparison = csv$comparison, `Spearman rho` = .dm_f(csv$rho, digits),
                     `P value` = vapply(csv$p_value, .dm_pcell, character(1)), `No. of studies` = csv$n_studies,
                     check.names = FALSE, stringsAsFactors = FALSE)
  disp$Interpretation <- c(if (is.finite(th$rho)) (if (isTRUE(th$flagged)) "Threshold effect suspected" else "No threshold effect suggested") else "Not estimable",
                           rep("Descriptive", nrow(csv) - 1))[seq_len(nrow(csv))]
  list(csv = csv, disp = disp)
}

dm_table_metareg <- function(res, digits = 2) {
  mr <- res$metareg
  if (is.null(mr)) return(NULL)
  pc <- .dm_pct(res$alpha)
  g <- mr$groups; df <- mr$diffs; co <- mr$coefs
  csv <- do.call(rbind, lapply(c("Sensitivity", "Specificity"), function(me) {
    a <- g[g$measure == me & g$group == mr$ref, ]; b <- g[g$measure == me & g$group == mr$other, ]
    dd <- df[df$measure == me, ]; cc <- co[co$outcome == me, ]
    data.frame(measure = me, covariate = mr$covariate, reference_group = mr$ref, comparison_group = mr$other,
               n_studies_reference = mr$n_ref, n_studies_comparison = mr$n_other,
               estimate_reference = a$estimate, ci_low_reference = a$ci_low, ci_high_reference = a$ci_high,
               estimate_comparison = b$estimate, ci_low_comparison = b$ci_low, ci_high_comparison = b$ci_high,
               difference = dd$difference, diff_ci_low = dd$ci_low, diff_ci_high = dd$ci_high,
               odds_ratio = cc$or, or_ci_low = cc$or_lo, or_ci_high = cc$or_hi, p_value = cc$p_value,
               p_joint_both_equations = mr$p_joint, stringsAsFactors = FALSE)
  }))
  cl <- dm_label(res$labels, mr$covariate)
  disp <- data.frame(Measure = csv$measure,
                     A = .dm_ci(csv$estimate_reference, csv$ci_low_reference, csv$ci_high_reference, digits),
                     B = .dm_ci(csv$estimate_comparison, csv$ci_low_comparison, csv$ci_high_comparison, digits),
                     C = .dm_ci(csv$difference, csv$diff_ci_low, csv$diff_ci_high, digits),
                     D = .dm_ci(csv$odds_ratio, csv$or_ci_low, csv$or_ci_high, digits),
                     E = vapply(csv$p_value, .dm_pcell, character(1)), stringsAsFactors = FALSE)
  names(disp) <- c("Measure", sprintf("%s = %s (%s%% CI)", cl, mr$ref, pc), sprintf("%s = %s (%s%% CI)", cl, mr$other, pc),
                   sprintf("Difference (%s%% CI)", pc), sprintf("Odds ratio (%s%% CI)", pc), "P value")
  list(csv = csv, disp = disp)
}

# ------------------------------------------------------------ effect table ---

dm_effect_table <- function(res) {
  p <- res$pooled; N <- as.integer(res$n_participants); D <- as.integer(res$n_diseased)
  hash <- res$spec_hash; cl <- 1 - res$alpha
  tn <- switch(res$engine_primary, mada = "mada::reitsma", glmer = "lme4::glmer")
  et <- NULL
  add1 <- function(et, term, type, est, lo, hi, note, ana = "bivariate", role = "pooled", n = N, ev = D, test = tn, level = NA_character_, pv = NA_real_, contrast = NULL) {
    add_effect_rows(et, term = term, analysis_id = ana, effect_type = type, estimate = est, level = level,
                    ci_low = lo, ci_high = hi, ci_level = cl, p_value = pv, n_unweighted = n, n_events = ev,
                    weighted = FALSE, test_name = test, model_spec_hash = hash, notes = note,
                    row_role = role, contrast = contrast, validate = FALSE)
  }
  et <- add1(et, "Pooled sensitivity", "sensitivity", p$sens, p$sens_ci[1], p$sens_ci[2], "bivariate random-effects pooled sensitivity (logit-scale Wald interval)")
  et <- add1(et, "Pooled specificity", "specificity", p$spec, p$spec_ci[1], p$spec_ci[2], "bivariate random-effects pooled specificity (logit-scale Wald interval)")
  sim <- sprintf("derived from the pooled sensitivity and specificity; interval from %d parametric draws (seed %d)", p$B, p$seed)
  et <- add1(et, "Positive likelihood ratio", "lr_pos", p$lr_pos, p$lr_pos_ci[1], p$lr_pos_ci[2], sim, test = "parametric simulation")
  et <- add1(et, "Negative likelihood ratio", "lr_neg", p$lr_neg, p$lr_neg_ci[1], p$lr_neg_ci[2], sim, test = "parametric simulation")
  et <- add1(et, "Diagnostic odds ratio", "dor", p$dor, p$dor_ci[1], p$dor_ci[2], sim, test = "parametric simulation")
  s <- res$study_table
  for (i in seq_len(nrow(s))) {
    nt <- if (s$continuity_corrected[i]) "per-study value; 0.5 added to each cell (zero cell), Wilson interval" else "per-study value; Wilson interval"
    et <- add1(et, "Sensitivity", "sensitivity", s$sens[i], s$sens_lo[i], s$sens_hi[i], nt, ana = "per_study", role = "study",
               n = as.integer(s$n_dis[i] + s$n_nodis[i]), ev = as.integer(s$n_dis[i]), test = "Wilson score", level = s$study[i])
    et <- add1(et, "Specificity", "specificity", s$spec[i], s$spec_lo[i], s$spec_hi[i], nt, ana = "per_study", role = "study",
               n = as.integer(s$n_dis[i] + s$n_nodis[i]), ev = as.integer(s$n_dis[i]), test = "Wilson score", level = s$study[i])
  }
  mr <- res$metareg
  if (!is.null(mr)) {
    n_mr <- as.integer(sum(res$data$n[!is.na(res$data$covariate)])); d_mr <- as.integer(sum(res$data$n_dis[!is.na(res$data$covariate)]))
    for (i in seq_len(nrow(mr$coefs))) {
      cc <- mr$coefs[i, ]
      et <- add1(et, sprintf("%s: %s vs %s", dm_label(res$labels, mr$covariate), mr$other, mr$ref), "OR", cc$or, cc$or_lo, cc$or_hi,
                 sprintf("meta-regression: odds ratio for %s in the %s equation", tolower(cc$outcome), tolower(cc$outcome)),
                 ana = "metareg", role = NULL, n = n_mr, ev = d_mr, test = paste0(tn, " (covariate in both equations)"),
                 level = cc$outcome, pv = cc$p_value, contrast = "vs_reference")
    }
  }
  v <- validate_effect_table(et)
  if (!isTRUE(v$ok)) .dm_stop("MS_SCHEMA_INVALID", paste("the effect table failed validation:", paste(v$errors, collapse = "; ")))
  et
}

# --------------------------------------------------------------- figures ---

dm_fig_sroc <- function(res, path) {
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  p <- res$pooled; s <- res$study_table; pc <- .dm_pct(res$alpha)
  mu <- c(p$logit_sens, p$logit_spec)
  conf <- dm_region(mu, p$V, res$alpha); conf$kind <- sprintf("%s%% confidence region", pc)
  pred <- dm_region(mu, p$V + p$Sigma, res$alpha); pred$kind <- sprintf("%s%% prediction region", pc)
  paths <- rbind(conf, pred)
  lt <- c("solid", "dashed", "dotted"); names(lt) <- c("HSROC curve", conf$kind[1], pred$kind[1])
  if (!is.null(res$curve)) { cv <- res$curve; cv$kind <- "HSROC curve"; paths <- rbind(cv, paths) }
  paths$kind <- factor(paths$kind, levels = names(lt))
  pts <- data.frame(fpr = 1 - s$spec, sens = s$sens, n = s$n_dis + s$n_nodis)
  summ <- data.frame(fpr = 1 - p$spec, sens = p$sens, kind = "Summary estimate")
  g <- ggplot2::ggplot() +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey85") +
    ggplot2::geom_point(data = pts, ggplot2::aes(x = fpr, y = sens, size = n), shape = 1, colour = "grey35", stroke = 0.7) +
    ggplot2::geom_path(data = paths, ggplot2::aes(x = fpr, y = sens, linetype = kind), colour = "#1f4e79", linewidth = 0.7) +
    ggplot2::geom_point(data = summ, ggplot2::aes(x = fpr, y = sens, shape = kind), size = 4, fill = "#1f4e79", colour = "#1f4e79") +
    ggplot2::scale_linetype_manual(values = lt, breaks = names(lt), drop = FALSE, name = NULL) +
    ggplot2::scale_shape_manual(values = c("Summary estimate" = 23), name = NULL) +
    ggplot2::scale_size_continuous(range = c(1.5, 5), name = "Participants") +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = ggplot2::expansion(mult = 0.01)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = "1 - Specificity (false-positive rate)", y = "Sensitivity",
                  title = sprintf("Summary ROC curve: %s", .dm_test_lab(res)),
                  caption = paste(strwrap(paste0(
                    "Bivariate random-effects model (", .dm_engine_name(res$engine_primary), "); HSROC curve drawn over the observed false-positive rates. ",
                    if (isTRUE(res$threshold$flagged)) "A threshold effect is suspected: read the curve, not the summary point." else ""), 70), collapse = "\n")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption.position = "plot", plot.caption = ggplot2::element_text(hjust = 0, size = 8),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   legend.position = "right", panel.grid.minor = ggplot2::element_blank())
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 8, height = 5.8, dpi = 300, bg = "white")
  invisible(g)
}

dm_fig_forest <- function(res, path, digits = 2) {
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  s <- res$study_table; p <- res$pooled; K <- nrow(s); pc <- .dm_pct(res$alpha)
  lab <- ifelse(is.finite(s$year), sprintf("%s (%d)", s$study, as.integer(s$year)), s$study)
  pool_lab <- "Pooled (bivariate model)"
  ord <- c(lab, pool_lab)
  mk <- function(measure, est, lo, hi, cnt) data.frame(
    measure = measure, label = ord, est = c(est, NA), lo = c(lo, NA), hi = c(hi, NA), stringsAsFactors = FALSE)
  se <- mk("Sensitivity", s$sens, s$sens_lo, s$sens_hi)
  se[K + 1, c("est", "lo", "hi")] <- c(p$sens, p$sens_ci)
  sp <- mk("Specificity", s$spec, s$spec_lo, s$spec_hi)
  sp[K + 1, c("est", "lo", "hi")] <- c(p$spec, p$spec_ci)
  se$cnt <- c(sprintf("%d/%d", s$tp, s$n_dis), sprintf("%d/%d", sum(s$tp), sum(s$n_dis)))
  sp$cnt <- c(sprintf("%d/%d", s$tn, s$n_nodis), sprintf("%d/%d", sum(s$tn), sum(s$n_nodis)))
  d <- rbind(se, sp)
  d$txt <- sprintf("%s  %s (%s to %s)", d$cnt, .dm_f(d$est, digits), .dm_f(d$lo, digits), .dm_f(d$hi, digits))
  d$label <- factor(d$label, levels = rev(ord))
  d$pooled <- d$label == pool_lab
  d$measure <- factor(d$measure, levels = c("Sensitivity", "Specificity"))
  g <- ggplot2::ggplot(d, ggplot2::aes(y = label)) +
    ggplot2::geom_segment(ggplot2::aes(x = lo, xend = hi, yend = label, colour = pooled), linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(x = est, shape = pooled, size = pooled, colour = pooled), fill = "#1f4e79") +
    ggplot2::geom_text(ggplot2::aes(x = 1.04, label = txt), hjust = 0, size = 2.7) +
    ggplot2::geom_hline(yintercept = 1.5, colour = "grey80") +
    ggplot2::scale_colour_manual(values = c("FALSE" = "grey30", "TRUE" = "#1f4e79"), guide = "none") +
    ggplot2::scale_shape_manual(values = c("FALSE" = 15, "TRUE" = 23), guide = "none") +
    ggplot2::scale_size_manual(values = c("FALSE" = 1.8, "TRUE" = 3.6), guide = "none") +
    ggplot2::scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0", "0.25", "0.5", "0.75", "1"),
                                limits = c(0, 2.05), expand = c(0, 0)) +
    ggplot2::facet_wrap(~measure, ncol = 2) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = if (exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
                    sprintf("Estimate (%s%% CI)", pc) else
                    sprintf("Estimate (%s%% CI); events/total at left of each estimate", pc), y = NULL,
                  title = sprintf("Study-level sensitivity and specificity: %s", .dm_test_lab(res)),
                  caption = if (any(s$continuity_corrected)) "Studies with a zero cell are shown with 0.5 added to each cell (display only)." else NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 10.5), plot.title.position = "plot",
                   plot.caption.position = "plot", plot.caption = ggplot2::element_text(hjust = 0, size = 8),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"), panel.spacing.x = ggplot2::unit(0.4, "lines"))
  attr(g$layers[[1]],"medstat_confidence_interval") <- "horizontal"
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 12.5, height = max(3.2, 0.3 * (K + 1) + 1.8), dpi = 300, bg = "white", limitsize = FALSE)
  invisible(g)
}

# ---------------------------------------------------------------- drafts ---

.dm_pkg_ver <- function(pkg) as.character(utils::packageVersion(pkg))

dm_draft_methods <- function(res, digits = 2) {
  p <- res$pooled; ec <- res$engine_check; pc <- .dm_pct(res$alpha); K <- res$n_studies
  tl <- .dm_test_lab(res); cl <- .dm_cond_lab(res)
  out <- character(0)
  out <- c(out, sprintf(
    "Per-study two-by-two counts (true positives, false positives, false negatives and true negatives) for %s against %s were taken from %d studies (%s participants, of whom %s had the target condition).",
    tl, cl, K, format(res$n_participants, big.mark = ","), format(res$n_diseased, big.mark = ",")))
  if (identical(res$engine_primary, "mada")) {
    out <- c(out, sprintf(paste0(
      "Pooled sensitivity and specificity were estimated with a bivariate random-effects model (Reitsma et al. 2005), fitted by restricted maximum likelihood with mada::reitsma(). ",
      "The model pools the logit-transformed sensitivity and specificity of the studies and estimates their between-study variances and their between-study correlation. ",
      "As a cross-check the same model was fitted in its exact binomial form (Chu and Cole 2006) with lme4::glmer(), using one row per study and measure and correlated random effects for sensitivity and specificity; ",
      "%s"),
      if (!is.null(ec)) sprintf("the largest absolute difference between the two fits in the pooled logit sensitivity and specificity was %s (prespecified tolerance 0.05).", .dm_f(ec$max_abs, 3))
      else "the cross-check fit did not converge and is reported as not available."))
  } else {
    out <- c(out, sprintf(paste0(
      "Pooled sensitivity and specificity were estimated with a bivariate random-effects model (Reitsma et al. 2005) fitted in its exact binomial form (Chu and Cole 2006) as a generalised linear mixed model with lme4::glmer(): ",
      "one row per study and measure, a binomial likelihood with a logit link, and correlated random effects for sensitivity and specificity with an unstructured covariance. ",
      "The mada package (mada::reitsma()) was not used because %s, so the exact binomial model is the primary analysis."),
      res$engine_reason %||% "it was not available"))
  }
  out <- c(out, sprintf("Confidence intervals for the pooled sensitivity and specificity are Wald intervals on the logit scale, back-transformed (%s%% level).", pc))
  nz <- sum(res$data$zero_cell)
  out <- c(out, if (nz > 0) sprintf(
    paste0("No continuity correction was applied in the exact binomial fit. %d stud%s had a zero cell; in the study-level display (forest plot, study table and the threshold check) 0.5 was added to all four cells of %s.%s"),
    nz, if (nz == 1) "y" else "ies", if (nz == 1) "that study" else "those studies",
    if (identical(res$engine_primary, "mada")) " The mada engine adds 0.5 to the same studies internally as part of its normal approximation." else "")
    else "No study had a zero cell, so no continuity correction was needed.")
  out <- c(out, sprintf(paste0(
    "Positive and negative likelihood ratios and the diagnostic odds ratio were computed from the pooled sensitivity and specificity. Their %s%% confidence intervals are percentile intervals from %s parametric draws ",
    "from the bivariate normal sampling distribution of the pooled logit estimates (random seed %d)."),
    pc, format(p$B, big.mark = ","), res$seed))
  out <- c(out, sprintf(paste0(
    "A hierarchical summary receiver operating characteristic (HSROC) curve was derived from the bivariate parameters using the equivalence of Harbord et al. (2007): the curve passes through the summary point with a slope on the logit scale equal to the ratio of the between-study standard deviations of sensitivity and of the false-positive rate. ",
    "It was drawn only over the observed range of false-positive rates. The summary point is shown with its %s%% confidence region (from the covariance matrix of the pooled logit estimates) and %s%% prediction region (from that matrix plus the between-study covariance matrix)."),
    pc, pc))
  out <- c(out, paste0(
    "Heterogeneity was not summarised with the I-squared statistic, which is not appropriate for diagnostic accuracy data; it was described by the between-study variances, the between-study correlation and the prediction region (Deeks et al., Cochrane Handbook for DTA Reviews)."))
  th <- res$threshold
  out <- c(out, sprintf("A threshold effect was assessed with the Spearman rank correlation between the logit of sensitivity and the logit of the false-positive rate across studies; an absolute coefficient above %.1f was taken to suggest a threshold effect, in which case the SROC curve rather than the summary point is the primary summary.", th$cutoff))
  mr <- res$metareg
  if (!is.null(mr)) {
    out <- c(out, sprintf(paste0(
      "The effect of the study-level binary covariate %s (%s versus %s) was examined by adding it to both the sensitivity and the specificity equation of the model (%s). ",
      "Group-specific pooled estimates, the odds ratio for the covariate in each equation with a Wald P value, and the joint Wald test of both coefficients are reported%s."),
      dm_label(res$labels, mr$covariate), mr$other, mr$ref, .dm_engine_name(mr$engine),
      if (mr$n_dropped > 0) sprintf("; %d stud%s without a covariate value %s left out of this analysis only", mr$n_dropped, if (mr$n_dropped == 1) "y" else "ies", if (mr$n_dropped == 1) "was" else "were") else ""))
  }
  pk <- paste(c(sprintf("R %s", paste(R.version$major, R.version$minor, sep = ".")),
                sprintf("lme4 %s", .dm_pkg_ver("lme4")),
                if (identical(res$engine_primary, "mada") || !is.null(ec) && identical(ec$primary, "mada::reitsma")) sprintf("mada %s", .dm_pkg_ver("mada")),
                sprintf("ggplot2 %s", .dm_pkg_ver("ggplot2"))), collapse = ", ")
  out <- c(out, sprintf("Analyses were run in %s. Two-sided %s%% confidence intervals and a two-sided significance level of %s were used.",
                        pk, pc, format(res$alpha, scientific = FALSE)))
  out
}

dm_draft_results <- function(res, digits = 2) {
  p <- res$pooled; pc <- .dm_pct(res$alpha); K <- res$n_studies
  tl <- .dm_test_lab(res); cl <- .dm_cond_lab(res)
  out <- character(0)
  out <- c(out, sprintf(
    "%d studies (%s participants; %s with and %s without %s) contributed to the analysis%s.",
    K, format(res$n_participants, big.mark = ","), format(res$n_diseased, big.mark = ","),
    format(res$n_participants - res$n_diseased, big.mark = ","), cl,
    if (sum(res$data$zero_cell) > 0) sprintf(", %d of them with a zero cell", sum(res$data$zero_cell)) else ""))
  out <- c(out, sprintf(
    "Under the bivariate random-effects model, pooled sensitivity of %s was %s (%s%% CI %s to %s) and pooled specificity was %s (%s%% CI %s to %s). The corresponding %s%% prediction intervals were %s to %s for sensitivity and %s to %s for specificity. The pooled positive likelihood ratio was %s (%s%% CI %s to %s), the pooled negative likelihood ratio %s (%s%% CI %s to %s) and the diagnostic odds ratio %s (%s%% CI %s to %s).",
    tl, .dm_f(p$sens, digits), pc, .dm_f(p$sens_ci[1], digits), .dm_f(p$sens_ci[2], digits),
    .dm_f(p$spec, digits), pc, .dm_f(p$spec_ci[1], digits), .dm_f(p$spec_ci[2], digits),
    pc, .dm_f(p$sens_pi[1], digits), .dm_f(p$sens_pi[2], digits), .dm_f(p$spec_pi[1], digits), .dm_f(p$spec_pi[2], digits),
    .dm_f(p$lr_pos, digits), pc, .dm_f(p$lr_pos_ci[1], digits), .dm_f(p$lr_pos_ci[2], digits),
    .dm_f(p$lr_neg, digits), pc, .dm_f(p$lr_neg_ci[1], digits), .dm_f(p$lr_neg_ci[2], digits),
    .dm_f(p$dor, digits), pc, .dm_f(p$dor_ci[1], digits), .dm_f(p$dor_ci[2], digits)))
  out <- c(out, sprintf(
    "On the logit scale the between-study variance was %s for sensitivity and %s for specificity, with a between-study correlation of %s between the two. The %s%% prediction region in the summary ROC plot (Figure 1) shows where the sensitivity and specificity of a new study would be expected to fall. I-squared is not reported because it is not appropriate for diagnostic accuracy data.",
    .dm_f(p$tau2_sens, max(digits, 2)), .dm_f(p$tau2_spec, max(digits, 2)),
    if (is.finite(p$rho)) .dm_f(p$rho, digits) else "not estimable", pc))
  th <- res$threshold
  out <- c(out, if (is.finite(th$rho)) sprintf(
    "The Spearman correlation between logit sensitivity and logit false-positive rate across studies was %s (%s). %s",
    .dm_f(th$rho, digits), .dm_p(th$p),
    if (isTRUE(th$flagged) && th$rho > 0) "This suggests a threshold effect, so the summary ROC curve, not the single summary point, is the primary summary of accuracy."
    else if (isTRUE(th$flagged)) "A strong negative rank correlation is not the threshold pattern and calls for a check of the extracted data."
    else "This does not suggest a threshold effect.")
    else "The Spearman correlation between logit sensitivity and logit false-positive rate could not be computed.")
  mr <- res$metareg
  if (!is.null(mr)) {
    g <- mr$groups; df <- mr$diffs; co <- mr$coefs
    cl2 <- dm_label(res$labels, mr$covariate)
    gs <- function(me, grp) { r <- g[g$measure == me & g$group == grp, ]; sprintf("%s (%s%% CI %s to %s)", .dm_f(r$estimate, digits), pc, .dm_f(r$ci_low, digits), .dm_f(r$ci_high, digits)) }
    out <- c(out, sprintf(
      "In the meta-regression on %s (%d studies with %s = %s, %d with %s = %s), pooled sensitivity was %s versus %s (odds ratio %s, %s) and pooled specificity was %s versus %s (odds ratio %s, %s); the joint test of both coefficients gave %s.",
      cl2, mr$n_ref, cl2, mr$ref, mr$n_other, cl2, mr$other,
      gs("Sensitivity", mr$other), gs("Sensitivity", mr$ref), .dm_f(co$or[1], digits), .dm_p(co$p_value[1]),
      gs("Specificity", mr$other), gs("Specificity", mr$ref), .dm_f(co$or[2], digits), .dm_p(co$p_value[2]),
      .dm_p(mr$p_joint)))
  }
  fl <- res$qc[res$qc$triggered & res$qc$status == "warn", "code"]
  if (length(fl)) out <- c(out, sprintf("Quality-control flags raised for this analysis: %s (see the QC report).", paste(fl, collapse = ", ")))
  out
}
