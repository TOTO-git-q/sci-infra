# rcs_plot.R -- publication figures for restricted cubic spline models.
# ASCII only (see rcs_core.R for why).
#
# The one non-obvious thing in here: ratio curves are drawn as log(estimate) on a
# LINEAR axis whose breaks are labelled with exp(), rather than with
# scale_y_continuous(trans = "log"). Both look identical, but the transformed
# axis makes sec_axis() evaluate log() of the secondary mapping, which returns
# NaN and aborts the plot. Drawing in log space keeps the histogram's secondary
# axis a plain linear rescale. This is also what the IJE companion code does.

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

RCS_PALETTE <- c(curve = "#00798c", ribbon = "#00798c", hist = "grey78",
                 refline = "grey30", knot = "grey45", cut = "#d1495b")

.nice_ratio_breaks <- function(lo, hi) {
  cand <- c(0.05, 0.1, 0.15, 0.2, 0.25, 0.33, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 2.5,
            3, 4, 5, 6, 8, 10, 15, 20, 30, 50)
  b <- cand[cand >= lo * 0.95 & cand <= hi * 1.05]
  if (length(b) < 3) b <- signif(exp(pretty(log(c(lo, hi)), 5)), 2)
  unique(sort(c(b, 1)))
}

#' Main exposure-response figure.
#'
#' layout = "overlay"  single panel, histogram on a secondary axis (NHANES house style)
#' layout = "stacked"  curve panel over a separate histogram panel (needs patchwork)
plot_rcs_curve <- function(curve, raw_x, obj = NULL, threshold = NULL, shape = NULL,
                           x_label = NULL, y_label = NULL, layout = c("overlay", "stacked"),
                           knot_style = c("tick", "line", "none"), show_ref = TRUE, hist_bins = 30,
                           hist_share = 0.28, p_overall = NA, p_nonlinear = NA,
                           annotate_p = TRUE, base_size = 11, show_hist = TRUE) {
  layout <- match.arg(layout); knot_style <- match.arg(knot_style)
  ratio  <- isTRUE(attr(curve, "ratio"))
  ref    <- attr(curve, "ref")
  rng    <- attr(curve, "trunc_range")
  eff    <- attr(curve, "effect_label") %||% "Effect"
  x_label <- x_label %||% (if (!is.null(obj)) obj$exposure else "Exposure")
  y_label <- y_label %||% sprintf("%s (95%% CI)", eff)

  # Work on the log scale for ratios so both the axis and the secondary axis stay linear.
  cd <- data.frame(x = curve$x,
                   y = if (ratio) curve$log_est else curve$estimate,
                   lo = if (ratio) curve$log_lower else curve$lower,
                   hi = if (ratio) curve$log_upper else curve$upper)
  null_line <- if (ratio) 0 else 0

  sub <- raw_x[raw_x >= rng[1] & raw_x <= rng[2] & is.finite(raw_x)]
  ylim <- range(c(cd$lo, cd$hi, null_line), finite = TRUE)
  pad <- 0.06 * diff(ylim)
  ylim <- c(ylim[1] - pad, ylim[2] + pad)

  y_scale <- if (ratio) {
    brks <- .nice_ratio_breaks(exp(ylim[1]), exp(ylim[2]))
    list(breaks = log(brks), labels = sprintf("%.2f", brks))
  } else {
    list(breaks = waiver(), labels = waiver())
  }

  # Knot positions have to be disclosed, but four full-height dotted lines plus a
  # referent line plus an inflection line turns the panel into a picket fence.
  # Short ticks on the axis say the same thing and leave the curve readable.
  knot_layer <- NULL
  if (knot_style != "none" && !is.null(obj)) {
    kn <- obj$knots[obj$knots >= rng[1] & obj$knots <= rng[2]]
    if (length(kn)) {
      knot_layer <- if (knot_style == "line") {
        geom_vline(xintercept = kn, linetype = 3, colour = RCS_PALETTE["knot"], linewidth = .35)
      } else {
        annotate("segment", x = kn, xend = kn,
                 y = ylim[1], yend = ylim[1] + 0.035 * diff(ylim),
                 colour = RCS_PALETTE["knot"], linewidth = .55)
      }
    }
  }
  ref_layer <- if (show_ref && ref >= rng[1] && ref <= rng[2]) {
    geom_vline(xintercept = ref, linetype = 2, colour = RCS_PALETTE["refline"], linewidth = .4)
  } else NULL
  cut_layer <- if (!is.null(threshold)) {
    geom_vline(xintercept = threshold$cut, linetype = 2, colour = RCS_PALETTE["cut"], linewidth = .5)
  } else NULL

  p_lab <- NULL
  if (annotate_p && (is.finite(p_overall) || is.finite(p_nonlinear))) {
    p_lab <- paste(c(
      if (is.finite(p_overall))   sprintf("P-overall %s",   .p_disp(p_overall)),
      if (is.finite(p_nonlinear)) sprintf("P-nonlinear %s", .p_disp(p_nonlinear))
    ), collapse = "\n")
  }

  core <- function(g) {
    g +
      geom_hline(yintercept = null_line, linetype = 2, colour = RCS_PALETTE["refline"], linewidth = .4) +
      knot_layer + ref_layer + cut_layer +
      geom_ribbon(data = cd, aes(x = x, ymin = lo, ymax = hi),
                  fill = RCS_PALETTE["ribbon"], alpha = .22, inherit.aes = FALSE) +
      geom_line(data = cd, aes(x = x, y = y), colour = RCS_PALETTE["curve"],
                linewidth = 1.0, inherit.aes = FALSE) +
      labs(y = y_label) +
      theme_bw(base_size = base_size) +
      theme(panel.grid.minor = element_blank(),
            panel.grid.major = element_line(linewidth = .25, colour = "grey92"))
  }

  if (layout == "overlay" && !isTRUE(show_hist)) {
    # --show-hist FALSE: the curve with its confidence band only. No exposure-distribution strip, no secondary axis,
    # so no mark on the figure stands for a small group of people (topic-exchange figure rule D4).
    g <- core(ggplot()) +
      scale_y_continuous(breaks = y_scale$breaks, labels = y_scale$labels) +
      coord_cartesian(xlim = rng, ylim = ylim, expand = FALSE) +
      labs(x = x_label)
    if (!is.null(p_lab)) {
      g <- g + annotate("text", x = rng[2], y = ylim[2], hjust = 1.02, vjust = 1.3,
                        size = base_size / 3.2, label = p_lab)
    }
    return(g)
  }

  if (layout == "overlay") {
    h <- hist(sub, breaks = hist_bins, plot = FALSE)
    sf <- (hist_share * diff(ylim)) / max(h$counts)
    hs <- data.frame(mid = h$mids, w = diff(h$breaks)[1], cnt = h$counts)
    g <- ggplot() +
      geom_rect(data = hs, aes(xmin = mid - w / 2, xmax = mid + w / 2,
                               ymin = ylim[1], ymax = ylim[1] + cnt * sf),
                fill = RCS_PALETTE["hist"], colour = "white", linewidth = .12)
    g <- core(g) +
      scale_y_continuous(breaks = y_scale$breaks, labels = y_scale$labels,
                         sec.axis = sec_axis(~ (. - ylim[1]) / sf, name = "No. of participants")) +
      coord_cartesian(ylim = ylim, expand = FALSE) +
      labs(x = x_label)
    if (!is.null(p_lab)) {
      g <- g + annotate("text", x = rng[2], y = ylim[2], hjust = 1.02, vjust = 1.3,
                        size = base_size / 3.2, label = p_lab)
    }
    return(g)
  }

  # stacked
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("RCS_MISSING_PACKAGE: layout='stacked' needs the patchwork package; use --layout overlay instead.")
  }
  g1 <- core(ggplot()) +
    scale_y_continuous(breaks = y_scale$breaks, labels = y_scale$labels) +
    coord_cartesian(ylim = ylim, expand = FALSE) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), plot.margin = margin(5, 8, 1, 5))
  if (!is.null(p_lab)) {
    g1 <- g1 + annotate("text", x = rng[2], y = ylim[2], hjust = 1.02, vjust = 1.3,
                        size = base_size / 3.2, label = p_lab)
  }
  if (!isTRUE(show_hist)) {
    return(g1 + labs(x = x_label) +
             theme(axis.title.x = element_text(), axis.text.x = element_text(), axis.ticks.x = element_line(),
                   plot.margin = margin(5, 8, 5, 5)) +
             coord_cartesian(xlim = rng, ylim = ylim, expand = FALSE))
  }
  g2 <- ggplot(data.frame(v = sub), aes(x = v)) +
    geom_histogram(bins = hist_bins, fill = RCS_PALETTE["hist"], colour = "white", linewidth = .12) +
    scale_y_continuous(breaks = scales::pretty_breaks(3)) +
    labs(x = x_label, y = "No.") +
    theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = .25, colour = "grey92"),
          plot.margin = margin(0, 8, 5, 5))
  g2 <- g2 + coord_cartesian(xlim = rng, expand = FALSE)
  g1 <- g1 + coord_cartesian(xlim = rng, ylim = ylim, expand = FALSE)
  patchwork::wrap_plots(g1, g2, ncol = 1, heights = c(3.2, 1))
}

.p_disp <- function(p) if (is.na(p)) "= NA" else if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)

#' Knot-count sensitivity overlay: one curve per knot count, same referent.
plot_knot_sensitivity <- function(curves, ratio = TRUE, x_label = "Exposure",
                                  y_label = "Effect", base_size = 11, legend_title = "No. of knots") {
  curves$yy <- if (ratio) curves$log_est else curves$estimate
  brks <- if (ratio) {
    b <- .nice_ratio_breaks(exp(min(curves$yy)), exp(max(curves$yy)))
    list(breaks = log(b), labels = sprintf("%.2f", b))
  } else list(breaks = waiver(), labels = waiver())
  ggplot(curves, aes(x = x, y = yy, colour = factor(nk))) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey30", linewidth = .4) +
    geom_line(linewidth = .9) +
    scale_y_continuous(breaks = brks$breaks, labels = brks$labels) +
    scale_colour_manual(values = c("#00798c", "#d1495b", "#edae49", "#66a182", "#2e4057", "#8d5524")) +
    labs(x = x_label, y = y_label, colour = legend_title) +
    theme_bw(base_size = base_size) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = .25, colour = "grey92"))
}

#' Absolute-risk figure (predicted probability / event probability).
plot_absolute <- function(abs_df, x_label = "Exposure", y_label = NULL,
                          by_time = FALSE, base_size = 11) {
  y_label <- y_label %||% sprintf("%s (95%% CI)", attr(abs_df, "scale") %||% "Predicted value")
  g <- if (by_time && "time" %in% names(abs_df)) {
    ggplot(abs_df, aes(x = x, y = estimate, ymin = lower, ymax = upper,
                       colour = factor(time), fill = factor(time))) +
      geom_ribbon(alpha = .20, colour = NA) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c("#00798c", "#d1495b", "#edae49", "#66a182", "#2e4057")) +
      scale_fill_manual(values = c("#00798c", "#d1495b", "#edae49", "#66a182", "#2e4057")) +
      labs(colour = "Time horizon", fill = "Time horizon")
  } else {
    ggplot(abs_df, aes(x = x, y = estimate, ymin = lower, ymax = upper)) +
      geom_ribbon(fill = "#00798c", alpha = .20) +
      geom_line(colour = "#00798c", linewidth = 1)
  }
  # Only probabilities belong on a percent axis. Applying it to a predicted mean
  # renders 84.5 kg as "8450.0%".
  sc <- attr(abs_df, "scale") %||% ""
  g <- g + if (grepl("probab", sc, ignore.case = TRUE)) {
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1))
  } else {
    scale_y_continuous(labels = scales::label_number())
  }
  g + labs(x = x_label, y = y_label) +
    theme_bw(base_size = base_size) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = .25, colour = "grey92"))
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
