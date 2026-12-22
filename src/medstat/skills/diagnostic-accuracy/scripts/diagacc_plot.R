# diagacc_plot.R -- figures for the diagnostic-accuracy module
# (P2-diagnostic-accuracy.md section 9: figures 1-4). ASCII only on purpose:
# R on Windows with a non-UTF8 locale mangles UTF-8 source.
#
# Every plot_*() function below returns invisible(ggplot object) and never
# calls plot()/print() itself (MUST #20 / DA-M07): a bare top-level call in
# an Rscript auto-prints and leaks Rplots.pdf into the process cwd with the
# device left open. save_diagacc_plot() is the one place a device is opened,
# used, and closed. Any grid-measuring step (none needed here beyond
# ggplot2::ggsave, which manages its own device) is wrapped defensively with
# the pdf(NULL) guard anyway, per CONVENTIONS.md's graphics-device-hygiene
# section, because ggplot_build()/ggplot_gtable() can trigger grid measurement
# even before ggsave() opens its own device.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.diagacc_pdf_guard <- function(expr) {
  opened <- FALSE
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); opened <- TRUE }
  on.exit(if (opened) grDevices::dev.off(), add = TRUE)
  force(expr)
}

# save_diagacc_plot(): the ONE call site that opens a real device, draws, and
# closes it (DA-M07). Writes both a PNG (default) and, when pdf_too = TRUE,
# a PDF alongside it (spec section 9: every figure ships as {png,pdf}).
save_diagacc_plot <- function(g, path_stub, width = 6.0, height = 4.6, dpi = 300, pdf_too = TRUE) {
  png_path <- paste0(path_stub, ".png")
  (if (exists("ms_content_ggsave", mode="function")) ms_content_ggsave else ggplot2::ggsave)(png_path, plot = g, width = width, height = height, dpi = dpi, limitsize = FALSE,
                  bg = 'white')
  if (isTRUE(pdf_too)) {
    pdf_path <- paste0(path_stub, ".pdf")
    (if (exists("ms_content_ggsave", mode="function")) ms_content_ggsave else ggplot2::ggsave)(pdf_path, plot = g, width = width, height = height, device = grDevices::cairo_pdf,
                    limitsize = FALSE)
  }
  invisible(png_path)
}

# Figure-only typography normalisation. Keep source ASCII-only while emitting
# publication-standard symbols into the rendered graphics.
.figure_text <- function(x) {
  micro <- intToUtf8(0x00b5)
  en_dash <- intToUtf8(0x2013)
  x <- gsub("ug/L", paste0(micro, "g/L"), x, fixed = TRUE)
  x <- gsub("umol/L", paste0(micro, "mol/L"), x, fixed = TRUE)
  gsub("GOS ([0-9]+)-([0-9]+)", paste0("GOS \\1", en_dash, "\\2"), x, perl = TRUE)
}

.roc_axis_label <- function() paste("1", intToUtf8(0x2212), "Specificity")

.gos_figure_note <- function(x) {
  if (any(grepl("\\bGOS\\b", x, perl = TRUE))) "GOS = Glasgow Outcome Scale." else NULL
}

# .roc_curve_points(): full ROC curve as a data.frame(fpr, sensitivity),
# sorted for a clean line -- the ONE call site coords(x="all", ...) is used
# for the plotted curve, kept separate from roc_counts_at()/roc_best_cutoff()
# (diagacc_core.R) which are the call sites for the tabulated 2x2 numbers, so
# a plotting change can never silently touch a reported number.
.roc_curve_points <- function(r) {
  out <- as.data.frame(pROC::coords(r, x = "all", ret = c("specificity", "sensitivity"), transpose = FALSE))
  out <- out[order(out$specificity, decreasing = TRUE), , drop = FALSE]
  out$fpr <- 1 - out$specificity
  out
}

# plot_roc_curve(): figure 1. ROC line + shaded sensitivity CI band (ci.se,
# stratified bootstrap) + chance diagonal + primary cut-off marker + legend
# text carrying "AUC (95% CI)" (MUST #5: conventional orientation, x = 1 -
# specificity, y = sensitivity, plus a chance diagonal).
plot_roc_curve <- function(r, index_label, auc_est, auc_lo, auc_hi, conf_level = 0.95,
                            cutpoint_sens = NA_real_, cutpoint_spec = NA_real_,
                            cutpoint_label = NULL, boot_n = 2000, seed) {
  if (is.null(seed) || !is.finite(seed)) stop("MS_MISSING_SEED: plot_roc_curve() requires --seed for its CI band.", call. = FALSE)
  .diagacc_pdf_guard({
    curve <- .roc_curve_points(r)
    set.seed(seed)
    se_band <- pROC::ci.se(r, specificities = seq(0, 1, by = 0.02), boot.n = boot_n,
                           conf.level = conf_level)
    band <- data.frame(fpr = 1 - as.numeric(rownames(se_band)),
                       lo = se_band[, 1], hi = se_band[, 3])
    band <- band[order(band$fpr), , drop = FALSE]

    g <- ggplot2::ggplot() +
      ggplot2::geom_ribbon(data = band, ggplot2::aes(x = fpr, ymin = lo, ymax = hi),
                           fill = "#00798c", alpha = 0.18) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      ggplot2::geom_line(data = curve, ggplot2::aes(x = fpr, y = sensitivity), color = "#00798c", linewidth = 0.9) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(x = .roc_axis_label(), y = "Sensitivity",
                    title = .figure_text(index_label),
                    subtitle = sprintf("AUC %.2f (%d%% CI [%.2f, %.2f])", auc_est,
                                       round(100 * conf_level), auc_lo, auc_hi)) +
      ggplot2::theme_bw(base_size = 11)

    if (!is.na(cutpoint_sens) && !is.na(cutpoint_spec)) {
      pt <- data.frame(fpr = 1 - cutpoint_spec, sensitivity = cutpoint_sens)
      g <- g + ggplot2::geom_point(data = pt, ggplot2::aes(x = fpr, y = sensitivity),
                                   color = "#d1495b", size = 2.6) +
        ggplot2::annotate("text", x = min(1, pt$fpr + 0.03), y = max(0, pt$sensitivity - 0.04),
                          label = .figure_text(cutpoint_label %||% "cut-off"), hjust = 0, size = 3, color = "#d1495b")
      g <- g + ggplot2::labs(caption = sprintf("Shaded band: %d%% CI; red point: selected cut-off.",
                                                round(100 * conf_level)))
    }
    g
  })
}

# plot_roc_comparison(): figure 2 (conditional on --compare-score). Two or
# more ROC curves overlaid, with a DeLong P-value annotation for each pair
# supplied. `curves` is a named list of pROC::roc objects; `p_labels` is an
# optional character vector of "A vs B: P = ..." lines drawn as a caption.
plot_roc_comparison <- function(curves, colors = NULL, p_labels = character(0)) {
  .diagacc_pdf_guard({
    nm <- .figure_text(names(curves))
    colors <- colors %||% rep(c("#00798c", "#d1495b", "#edae49", "#66a182", "#2e4057"), length.out = length(curves))
    dat <- do.call(rbind, lapply(seq_along(curves), function(i) {
      d <- .roc_curve_points(curves[[i]]); d$series <- nm[i]; d
    }))
    dat$series <- factor(dat$series, levels = nm)
    g <- ggplot2::ggplot(dat, ggplot2::aes(x = fpr, y = sensitivity, color = series)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      ggplot2::geom_line(linewidth = 0.9) +
      ggplot2::scale_color_manual(values = stats::setNames(colors, nm), name = NULL) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(x = .roc_axis_label(), y = "Sensitivity",
                    caption = if (length(p_labels)) paste(.figure_text(p_labels), collapse = "\n") else NULL) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(legend.position = "bottom")
    g
  })
}

# plot_score_distribution(): figure 3. Index-test values split by reference
# standard, with the primary cut-off marked as a vertical line (STARD 23's
# "or their distribution"). Falls back from a density curve to a
# boxplot+jitter when the score is coarse (few distinct values), since a
# kernel density estimate over e.g. a 0/1 score is meaningless.
plot_score_distribution <- function(score, reference, index_label, negative_label, positive_label,
                                     cutpoint = NA_real_, cutpoint_label = NULL) {
  .diagacc_pdf_guard({
    d <- data.frame(score = score, group = reference, stringsAsFactors = FALSE)
    d <- d[!is.na(d$score) & !is.na(d$group), , drop = FALSE]
    d$group <- .figure_text(d$group)
    group_levels <- unique(d$group)
    group_n <- table(d$group)
    group_labels <- paste0(names(group_n), " (n = ", as.integer(group_n), ")")
    names(group_labels) <- names(group_n)
    group_colors <- stats::setNames(rep(c("#66a182", "#d1495b"), length.out = length(group_levels)), group_levels)
    n_unique <- length(unique(d$score))
    use_density <- n_unique >= 10
    if (use_density) {
      g <- ggplot2::ggplot(d, ggplot2::aes(x = score, fill = group, color = group)) +
        ggplot2::geom_density(alpha = 0.35) +
        ggplot2::labs(x = .figure_text(index_label), y = "Density (kernel estimate)")
    } else if(exists(".ms_content_state") && length(.ms_content_state$meta)>0L && isTRUE(.ms_content_state$supplied)) {
      g <- ggplot2::ggplot(d,ggplot2::aes(x=score,fill=group,color=group)) +
        ggplot2::geom_histogram(position="identity",alpha=.35,bins=max(1L,n_unique)) +
        ggplot2::labs(x=.figure_text(index_label),y="Participants")
    } else {
      g <- ggplot2::ggplot(d, ggplot2::aes(x = group, y = score, fill = group)) +
        ggplot2::geom_boxplot(alpha = 0.5, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.12, height = 0, alpha = 0.5, size = 1.2) +
        ggplot2::labs(x = NULL, y = .figure_text(index_label))
    }
    figure_note <- c("Density-only view; group sample sizes are shown in the legend.",
                     .gos_figure_note(group_levels))
    g <- g + ggplot2::scale_fill_manual(values = group_colors, name = NULL,
                                        breaks = group_levels, labels = group_labels) +
      ggplot2::scale_color_manual(values = group_colors, name = NULL,
                                  breaks = group_levels, guide = "none") +
      ggplot2::labs(caption = paste(figure_note[!is.na(figure_note)], collapse = " ")) +
      ggplot2::theme_bw(base_size = 11)
    if (!is.na(cutpoint) && use_density) {
      g <- g + ggplot2::geom_vline(xintercept = cutpoint, linetype = "dashed", color = "grey20") +
        ggplot2::annotate("text", x = cutpoint, y = Inf, label = .figure_text(cutpoint_label %||% "cut-off"),
                          vjust = 1.5, hjust = -0.05, size = 3)
    } else if (!is.na(cutpoint)) {
      g <- g + ggplot2::geom_hline(yintercept = cutpoint, linetype = "dashed", color = "grey20")
    }
    g
  })
}

# plot_pauc_region(): figure 4 (conditional on --pauc). Full ROC curve with
# the evaluated partial-AUC region shaded.
plot_pauc_region <- function(r, pauc_range, pauc_focus, index_label) {
  .diagacc_pdf_guard({
    curve <- .roc_curve_points(r)
    lo <- min(pauc_range); hi <- max(pauc_range)
    if (identical(pauc_focus, "specificity")) {
      band <- data.frame(xmin = 1 - hi, xmax = 1 - lo, ymin = 0, ymax = 1)
    } else {
      band <- data.frame(xmin = 0, xmax = 1, ymin = lo, ymax = hi)
    }
    g <- ggplot2::ggplot() +
      ggplot2::geom_rect(data = band, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                         fill = "#edae49", alpha = 0.35) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
      ggplot2::geom_line(data = curve, ggplot2::aes(x = fpr, y = sensitivity), color = "#00798c", linewidth = 0.9) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(x = .roc_axis_label(), y = "Sensitivity", title = .figure_text(index_label),
                    subtitle = sprintf("Partial AUC over %s %.2f-%.2f", pauc_focus, lo, hi)) +
      ggplot2::theme_bw(base_size = 11)
    g
  })
}
# plot_participant_flow(): STARD item 19 figure, built only from the same
# participant_flow() object rendered in tables/participant_flow.{csv,md}.
# This keeps the diagram and auditable companion table on one accounting
# source, rather than recomputing any counts for display.
plot_participant_flow <- function(flow, target_condition) {
  .diagacc_pdf_guard({
    target_condition <- .figure_text(target_condition)
    exclusions <- c(
      "missing index test" = flow$n_excl_missing_index,
      "missing reference standard" = flow$n_excl_missing_reference,
      "index test indeterminate" = flow$n_excl_indeterminate_index,
      "reference standard indeterminate" = flow$n_excl_indeterminate_reference,
      "other" = flow$n_excl_other)
    exclusions <- exclusions[exclusions > 0]
    exclusion_label <- if (length(exclusions)) {
      paste(c(sprintf("Excluded\nn = %d", sum(exclusions)),
              sprintf("%d %s", exclusions, names(exclusions))), collapse = "\n")
    } else "Excluded\nn = 0"
    boxes <- data.frame(
      x = c(0, -1.7, 1.7), y = c(1.55, -0.25, -0.25),
      label = c(
        sprintf("Participants assessed\nn = %d", flow$n_input),
        exclusion_label,
        sprintf("Analysed\nn = %d\n%d with %s\n%d without %s", flow$n_analysed,
                flow$n_positive, target_condition, flow$n_negative, target_condition)),
      stringsAsFactors = FALSE)
    ggplot2::ggplot(boxes, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_segment(data = data.frame(x = c(-0.25, 0.25), y = c(1.12, 1.12),
                                                xend = c(-1.15, 1.15), yend = c(0.12, 0.12)),
                            ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                            inherit.aes = FALSE,
                            arrow = grid::arrow(length = grid::unit(0.15, "inches"))) +
      ggplot2::geom_label(ggplot2::aes(label = label), size = 3.4, lineheight = 0.95,
                           linewidth = 0.35, fill = "white") +
      ggplot2::coord_cartesian(xlim = c(-2.8, 2.8), ylim = c(-1.05, 2.25), clip = "off") +
      ggplot2::labs(title = "Participant flow", caption = .gos_figure_note(target_condition)) +
      ggplot2::theme_void(base_size = 11) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                     plot.caption = ggplot2::element_text(hjust = 0.5),
                     plot.margin = ggplot2::margin(8, 16, 8, 16))
  })
}
