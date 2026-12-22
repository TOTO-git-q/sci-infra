#!/usr/bin/env Rscript
# agreement_plot.R -- figures for the medstat `agreement` module.
#
# Every figure renders from the canonical result object only (MUST-04); no
# figure recomputes an estimate. Devices are opened explicitly and always
# closed, so no Rplots.pdf is ever left behind (_shared/docs/CONVENTIONS.md
# "graphics device hygiene").
#
# Figure conventions (2026-08-22 suite figure audit): opaque white background,
# axis titles naming the measure and its interval, commas inside intervals
# ("[0.41, 1.26]"), reader-language legend titles, no in-panel caption block
# that can overprint data.
#
# ASCII only on purpose.

# Ruling: the QBA scenario figure is drawn with ggplot2 rather than the shared
# forest_plot() helper. forest_plot() implements the P0-assoc-workflow section
# 3.3 subgroup/multi-model forest grammar (a "Subgroup" first column, per-row
# N/events columns, a Favours axis). A bias-analysis scenario plot has none of
# those: deterministic scenarios carry no interval at all, and the reader needs
# the assumption grid, not a subgroup ladder. Reusing the forest renderer here
# would misrepresent the estimand.

ag_open_png <- function(path, width_px = 1800, height_px = 1350, res = 200) {
  grDevices::png(filename = path, width = width_px, height = height_px, res = res,
                 type = if (capabilities("cairo")) "cairo" else "windows", bg = "white")
}

ag_save_plot <- function(plot, png_path, pdf_path, width_in = 9, height_in = 6.75, res = 200) {
  if (exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    ms_content_ggsave(png_path,plot,width=width_in,height=height_in,dpi=res,bg="white")
    ms_content_ggsave(pdf_path,plot,width=width_in,height=height_in,bg="white",device=grDevices::cairo_pdf)
    return(invisible(c(png_path,pdf_path)))
  }
  ag_open_png(png_path, width_px = round(width_in * res), height_px = round(height_in * res), res = res)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
  grDevices::dev.off()
  on.exit()
  grDevices::pdf(file = pdf_path, width = width_in, height = height_in, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
  grDevices::dev.off()
  on.exit()
  invisible(c(png_path, pdf_path))
}

# Long subtitles are wrapped rather than clipped: a subtitle that runs off the
# right edge of the device loses exactly the numbers it exists to carry.
ag_wrap <- function(txt, width = 105) {
  if (is.null(txt) || !nzchar(txt)) return(txt)
  paste(strwrap(txt, width = width), collapse = "
")
}

ag_theme <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey92"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.key = ggplot2::element_rect(fill = "white", colour = NA),
      legend.position = "right",
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(size = base_size - 1, colour = "grey25"),
      plot.margin = ggplot2::margin(12, 16, 10, 12)
    )
}

# --------------------------------------------------------------- heatmap -----

# Generic count heatmap: rows and columns keep their DECLARED order (never
# alphabetised), each cell carries the count and the row percentage.
ag_plot_heatmap_matrix <- function(tab, row_labels, col_labels, y_title, x_title,
                                   png_path, pdf_path, title, subtitle) {
  rs <- rowSums(tab)
  df <- expand.grid(row = seq_along(row_labels), col = seq_along(col_labels))
  df$count <- as.numeric(tab[cbind(df$row, df$col)])
  df$row_pct <- ifelse(rs[df$row] > 0, 100 * df$count / rs[df$row], NA_real_)
  df$row_label <- factor(row_labels[df$row], levels = rev(row_labels))
  df$col_label <- factor(col_labels[df$col], levels = col_labels)
  df$text <- ifelse(is.na(df$row_pct),
                    formatC(df$count, format = "d"),
                    sprintf("%s\n%s%%", formatC(df$count, format = "d"),
                            formatC(round(df$row_pct, 1), format = "f", digits = 1)))
  df$is_diag <- identical(row_labels, col_labels) & (df$row == df$col)

  g <- ggplot2::ggplot(df, ggplot2::aes(x = .data$col_label, y = .data$row_label)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$row_pct), colour = "white", linewidth = 0.9) +
    ggplot2::geom_text(ggplot2::aes(label = .data$text,
                                    fontface = ifelse(.data$is_diag, "bold", "plain")),
                       size = 3.6, colour = "grey10", lineheight = 0.95) +
    ggplot2::scale_fill_gradient(low = "#f4f7fb", high = "#8fb4d9", na.value = "grey95",
                                 limits = c(0, 100),
                                 name = "Percent of\nrow total") +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::labs(
      title = ag_wrap(title, 78),
      subtitle = ag_wrap(subtitle),
      x = x_title,
      y = y_title
    ) +
    ag_theme() +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   axis.text.x.top = ggplot2::element_text(vjust = 0))
  ag_save_plot(g, png_path, pdf_path, width_in = 8.5, height_in = 6.4)
  invisible(g)
}

# ---------------------------------------------------------- Bland-Altman -----

ag_plot_bland_altman <- function(ba, method_labels, units, png_path, pdf_path,
                                 title, subtitle) {
  pairs <- ba$pairs
  unit_sfx <- if (nzchar(units)) sprintf(" (%s)", units) else ""
  ci_pct <- formatC(round(100 * ba$ci_level), format = "d")

  ref <- data.frame(
    y = c(ba$bias, ba$loa_lower, ba$loa_upper, 0),
    lo = c(ba$bias_ci_lower, ba$loa_lower_ci_lower, ba$loa_upper_ci_lower, NA_real_),
    hi = c(ba$bias_ci_upper, ba$loa_lower_ci_upper, ba$loa_upper_ci_upper, NA_real_),
    line = c("Mean difference (bias)", "95% limits of agreement", "95% limits of agreement",
             "Zero difference"),
    stringsAsFactors = FALSE
  )
  if (isTRUE(ba$clinical_limits_supplied)) {
    ref <- rbind(ref, data.frame(y = c(ba$clinical_lower, ba$clinical_upper),
                                 lo = NA_real_, hi = NA_real_,
                                 line = "Prespecified acceptable limits",
                                 stringsAsFactors = FALSE))
  }
  lev <- c("Mean difference (bias)", "95% limits of agreement", "Zero difference",
           "Prespecified acceptable limits")
  lev <- lev[lev %in% ref$line]
  ref$line <- factor(ref$line, levels = lev)
  cols <- c("Mean difference (bias)" = "#1f4e79",
            "95% limits of agreement" = "#b8542a",
            "Zero difference" = "grey45",
            "Prespecified acceptable limits" = "#2e7d4f")[lev]
  ltys <- c("Mean difference (bias)" = "solid",
            "95% limits of agreement" = "dashed",
            "Zero difference" = "dotted",
            "Prespecified acceptable limits" = "longdash")[lev]

  band <- ref[!is.na(ref$lo), , drop = FALSE]
  xr <- range(pairs$pair_mean)
  pad <- diff(xr) * 0.06
  if (!is.finite(pad) || pad == 0) pad <- 1
  band$xmin <- xr[1] - pad; band$xmax <- xr[2] + pad
  yr <- range(c(pairs$difference, ref$y, ref$lo, ref$hi), na.rm = TRUE)
  ypad <- diff(yr) * 0.07
  if (!is.finite(ypad) || ypad == 0) ypad <- 1

  g <- ggplot2::ggplot(pairs, ggplot2::aes(x = .data$pair_mean, y = .data$difference)) +
    ggplot2::geom_rect(data = band,
                       ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                    ymin = .data$lo, ymax = .data$hi, fill = .data$line),
                       inherit.aes = FALSE, alpha = 0.11, show.legend = FALSE) +
    ggplot2::geom_hline(data = ref,
                        ggplot2::aes(yintercept = .data$y, colour = .data$line, linetype = .data$line),
                        linewidth = 0.8) +
    ggplot2::geom_point(shape = 21, size = 2.6, fill = "white", colour = "grey20", stroke = 0.8) +
    ggplot2::scale_colour_manual(values = cols, name = "Reference lines", drop = FALSE) +
    ggplot2::scale_linetype_manual(values = ltys, name = "Reference lines", drop = FALSE) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    # expand = FALSE removes the default panel padding, which would otherwise be
    # the only thing keeping an extreme difference from sitting on the panel
    # edge; the y range is therefore padded explicitly so no observation is
    # clipped by the reference-line bands.
    ggplot2::coord_cartesian(xlim = c(xr[1] - pad, xr[2] + pad),
                             ylim = c(yr[1] - ypad, yr[2] + ypad), expand = FALSE) +
    ggplot2::labs(
      title = ag_wrap(title, 78),
      subtitle = ag_wrap(subtitle),
      x = sprintf("Mean of %s and %s%s", method_labels[1], method_labels[2], unit_sfx),
      y = sprintf("Difference, %s%s", ba$direction_text, unit_sfx),
      caption = sprintf("Shaded bands are %s%% confidence intervals for the mean difference and for each limit of agreement.", ci_pct)
    ) +
    ag_theme() +
    ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 9, colour = "grey30"))
  ag_save_plot(g, png_path, pdf_path, width_in = 9.2, height_in = 6.4)
  invisible(g)
}

# ------------------------------------------------------- QBA sensitivity -----

ag_plot_qba <- function(scenarios, prob, observed, measure_label, png_path, pdf_path,
                        title, subtitle, ci_level) {
  rows <- list()
  for (s in scenarios) {
    if (!identical(s$status, "ok")) next
    est <- if (identical(measure_label, "Risk ratio")) s$adjusted_rr else s$adjusted_or
    rows[[length(rows) + 1L]] <- data.frame(
      label = s$scenario, estimate = est, lo = NA_real_, hi = NA_real_,
      kind = "Deterministic scenario", stringsAsFactors = FALSE)
  }
  if (!is.null(prob)) {
    med <- if (identical(measure_label, "Risk ratio")) prob$valid_rr_median else prob$valid_or_median
    ci <- if (identical(measure_label, "Risk ratio")) prob$valid_rr_ci else prob$valid_or_ci
    rows[[length(rows) + 1L]] <- data.frame(
      label = sprintf("Probabilistic (%s draws)", formatC(prob$valid_draws, format = "d", big.mark = ",")),
      estimate = med, lo = ci[1], hi = ci[2],
      kind = "Probabilistic median", stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, rows)
  if (is.null(df) || !nrow(df)) return(invisible(NULL))
  df$label <- factor(df$label, levels = rev(df$label))
  kind_levels <- c("Deterministic scenario", "Probabilistic median")
  df$kind <- factor(df$kind, levels = kind_levels[kind_levels %in% df$kind])

  ci_pct <- formatC(round(100 * ci_level), format = "d")
  has_interval <- any(is.finite(df$lo))
  vlines <- data.frame(
    x = c(observed, 1),
    line = c(sprintf("Observed %s", tolower(measure_label)), "No association (1.0)"),
    stringsAsFactors = FALSE)
  vlines$line <- factor(vlines$line, levels = vlines$line)

  xs <- c(df$estimate, df$lo, df$hi, observed, 1)
  xs <- xs[is.finite(xs) & xs > 0]
  lim <- range(xs)
  lim <- c(lim[1] / 1.35, lim[2] * 1.35)

  g <- ggplot2::ggplot(df, ggplot2::aes(x = .data$estimate, y = .data$label)) +
    ggplot2::geom_vline(data = vlines,
                        ggplot2::aes(xintercept = .data$x, colour = .data$line, linetype = .data$line),
                        linewidth = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lo, xmax = .data$hi),
                           orientation = "y", width = 0.16, linewidth = 0.7,
                           colour = "grey20", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$kind), size = 2.9, fill = "white",
                        colour = "grey10", stroke = 0.9) +
    ggplot2::scale_shape_manual(values = c("Deterministic scenario" = 21, "Probabilistic median" = 23),
                                name = "Bias-analysis result", drop = TRUE) +
    ggplot2::scale_colour_manual(values = c("#1f4e79", "grey45"), name = "Reference lines") +
    ggplot2::scale_linetype_manual(values = c("solid", "dotted"), name = "Reference lines") +
    ggplot2::scale_x_continuous(transform = "log", limits = lim,
                                # The "No association" reference line is drawn at
                                # 1.0, so 1.0 must carry a tick: a labelled
                                # reference line floating between two ticks is a
                                # figure defect (gate 2026-08-23, Minor 12).
                                breaks = scales_log_breaks(lim, anchor = 1),
                                labels = function(v) formatC(v, format = "f", digits = 2)) +
    ggplot2::labs(
      title = ag_wrap(title, 78),
      subtitle = ag_wrap(subtitle),
      x = if (has_interval)
            sprintf("Bias-adjusted %s (%s%% simulation interval where estimated)", tolower(measure_label), ci_pct)
          else sprintf("Bias-adjusted %s", tolower(measure_label)),
      y = "Outcome-misclassification assumption",
      caption = if (has_interval)
            "Deterministic scenarios carry no interval; only the probabilistic row has a simulation interval."
          else "A deterministic scenario carries no interval: a single assumed pair of values has no uncertainty to summarise."
    ) +
    ag_theme() +
    ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 9, colour = "grey30"))
  # Height follows the number of scenario rows: a fixed tall panel holding two
  # rows reads as a plotting accident, and the PNG floor keeps the emitted
  # image above the contract minimum of 1600 x 1200 at 200 dpi.
  h <- max(6.0, min(9.5, 2.4 + 0.52 * nrow(df)))
  ag_save_plot(g, png_path, pdf_path, width_in = 9.6, height_in = h)
  invisible(g)
}

# Log-axis breaks thinned so adjacent tick LABELS cannot collide: candidates
# closer than a factor of 1.55 to the last kept break are dropped. An axis whose
# labels overprint each other is a figure defect, not a cosmetic preference.
# `anchor`, when it falls inside the range, is always kept and the thinning
# walks outward from it in both directions, so a reference line drawn at the
# anchor is guaranteed a tick.
scales_log_breaks <- function(lim, anchor = NA_real_) {
  cand <- c(0.1, 0.15, 0.2, 0.25, 0.33, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8,
            10, 15, 20, 30, 50, 100)
  b <- cand[cand >= lim[1] & cand <= lim[2]]
  if (length(b) < 3) b <- signif(exp(seq(log(lim[1]), log(lim[2]), length.out = 5)), 2)
  if (is.finite(anchor) && anchor > 0 && anchor >= lim[1] && anchor <= lim[2]) {
    keep <- anchor
    last <- anchor
    for (v in rev(b[b < anchor])) if (last / v >= 1.55) { keep <- c(v, keep); last <- v }
    last <- anchor
    for (v in b[b > anchor]) if (v / last >= 1.55) { keep <- c(keep, v); last <- v }
  } else {
    keep <- numeric(0)
    for (v in b) if (!length(keep) || v / keep[length(keep)] >= 1.55) keep <- c(keep, v)
  }
  if (length(keep) < 2) keep <- b
  sort(unique(keep))
}
