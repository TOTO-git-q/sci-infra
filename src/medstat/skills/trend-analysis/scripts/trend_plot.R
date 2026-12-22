# trend_plot.R -- the trend figure: weighted point estimates with 95% CI,
# joinpoint segments overlaid, breakpoints marked. ASCII only on purpose.
#
# Loaded by run_trend.R after trend_core.R.

suppressPackageStartupMessages({
  library(ggplot2)
})

# Single-panel trend plot. `astab` is one age_standardize_table() output
# (one row per cycle); `jp` is one run_joinpoint() output or NULL.
# y_limits = c(low, high) (already on the plotted/pct_scale-adjusted scale)
# forces a shared y-axis across a set of panels -- used by the --strata-var
# figure so panels are directly visually comparable (tests/audit-findings.md
# B6/acceptance-report finding: panels previously each auto-scaled to their
# own data range, defeating a side-by-side comparison).
plot_trend_panel <- function(astab, jp = NULL, y_label = "Estimate", title = NULL,
                             use_standardized = TRUE, pct_scale = FALSE, y_limits = NULL) {
  est_col <- if (use_standardized) "std_est" else "crude_est"
  lo_col  <- if (use_standardized) "std_lo"  else "crude_lo"
  hi_col  <- if (use_standardized) "std_hi"  else "crude_hi"
  df <- data.frame(year = astab$year_mid, est = astab[[est_col]],
                   lo = astab[[lo_col]], hi = astab[[hi_col]])
  mult <- if (pct_scale) 100 else 1

  g <- ggplot2::ggplot(df, ggplot2::aes(x = year, y = est * mult)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo * mult, ymax = hi * mult), width = 0, linewidth = 0.4, color = "grey40") +
    ggplot2::geom_point(size = 2, color = "#2C6E8E") +
    ggplot2::labs(x = "Survey cycle (mid-year)", y = y_label, title = title) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold"))

  # Only ONE coord_cartesian() call survives to the final plot -- ggplot2
  # coordinate systems replace, not merge, on a later `+`, so a shared
  # y_limits set here would otherwise be silently discarded by the
  # breakpoint-CI-bar branch's own coord_cartesian(clip="off") call below
  # (which used to always run with no ylim, snapping every panel back to
  # its own auto-scaled range regardless of y_limits). Decide the final
  # ylim/clip once, after all branches have had a chance to ask for
  # clip="off", and apply it exactly once at the end.
  need_clip_off <- FALSE
  ybar <- NA_real_

  if (!is.null(jp) && isTRUE(jp$applicable) && !is.null(jp$fit)) {
    yr_seq <- seq(min(df$year), max(df$year), length.out = 200)
    pred <- tryCatch(stats::predict(jp$fit, newdata = data.frame(yr = yr_seq)), error = function(e) NULL)
    if (!is.null(pred)) {
      pred_y <- if (isTRUE(jp$use_log)) exp(pred) else pred
      seg_df <- data.frame(year = yr_seq, y = pred_y * mult)
      g <- g + ggplot2::geom_line(data = seg_df, ggplot2::aes(x = year, y = y),
                                  color = "#B3423E", linewidth = 0.7, inherit.aes = FALSE)
    }
    if (!is.null(jp$breakpoints) && nrow(jp$breakpoints)) {
      g <- g + ggplot2::geom_vline(data = jp$breakpoints, ggplot2::aes(xintercept = year),
                                   linetype = "dashed", color = "#B3423E", linewidth = 0.4,
                                   inherit.aes = FALSE)
      if (all(is.finite(jp$breakpoints$ci_low)) && all(is.finite(jp$breakpoints$ci_high))) {
        yrange0 <- if (!is.null(y_limits) && all(is.finite(y_limits))) y_limits else range(df$est * mult, df$lo * mult, df$hi * mult)
        ybar <- yrange0[1] - 0.06 * diff(yrange0)
        g <- g + ggplot2::geom_segment(
          data = jp$breakpoints,
          ggplot2::aes(x = ci_low, xend = ci_high, y = ybar, yend = ybar),
          color = "#B3423E", linewidth = 0.6, inherit.aes = FALSE)
        need_clip_off <- TRUE
      }
    }
  }

  if (need_clip_off || (!is.null(y_limits) && all(is.finite(y_limits)))) {
    ylim_final <- if (!is.null(y_limits) && all(is.finite(y_limits))) {
      if (is.finite(ybar)) c(min(y_limits[1], ybar), y_limits[2]) else y_limits
    } else NULL
    g <- g + ggplot2::coord_cartesian(ylim = ylim_final, clip = "off")
  }
  g
}

# Stratified figure: one panel per stratum level, patchwork side by side
# (S5.1: "用 patchwork 并排小图，不要把多条线叠在同一张图里造成断点标注冲突").
plot_trend_stratified <- function(panels, ncol = NULL) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: stratified trend figures need the patchwork package (install.packages('patchwork')).")
  }
  ncol <- ncol %||% min(length(panels), 3)
  Reduce(`+`, panels) + patchwork::plot_layout(ncol = ncol, guides = "collect")
}
