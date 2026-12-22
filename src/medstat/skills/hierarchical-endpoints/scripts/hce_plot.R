#!/usr/bin/env Rscript
# hce_plot.R -- figures F1..F7 for the medstat `hierarchical-endpoints` module.
#
# The forest figures are drawn in this module rather than through
# _shared/scripts/forest.R. That helper hard-codes the right-most column as
# "P for interaction" and renders it only on category-header rows, and it has
# no place for the two arm-specific "wins, No." columns that the exemplar win
# ratio forests (PEERLESS Figure 1A, EMPULSE Figures 4-5) put to the left of
# the plotting band. Nothing in _shared/ is modified.
#
# Every figure is written on a white background: a transparent PNG renders
# black in a dark-mode viewer and in image-based review systems.
#
# ASCII only on purpose.

HE_COL_TRT <- "#1B5E9B"
HE_COL_CON <- "#B03A2E"
HE_COL_TIE <- "#9E9E9E"

he_need_ggplot <- function() {
  if (!he_pkg_available("ggplot2")) {
    he_stop("MS_PACKAGE_MISSING", "drawing a figure requires the 'ggplot2' package.")
  }
}

he_save_plot <- function(g, stem, width = 9, height = 5) {
  he_need_ggplot()
  # A long caption or subtitle is a single line unless it is wrapped, and a
  # single line runs off the right edge of the device. Wrap it to the width
  # this figure is actually going to be written at.
  ncol_fit <- max(40, floor(width / 0.075))
  for (slot in c("caption", "subtitle")) {
    v <- g$labels[[slot]]
    if (!is.null(v) && is.character(v) && nzchar(v) && !grepl("\n", v, fixed = TRUE)) {
      g$labels[[slot]] <- paste(strwrap(v, width = ncol_fit), collapse = "\n")
    }
  }
  png <- paste0(stem, ".png"); pdf <- paste0(stem, ".pdf")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(png, plot = g, width = width, height = height, dpi = 300, bg = "white", limitsize = FALSE)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(pdf, plot = g, width = width, height = height, bg = "white", limitsize = FALSE)
  c(png, pdf)
}

.he_theme <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.caption = ggplot2::element_text(hjust = 0, size = base_size - 2, colour = "grey25"))
}

# --------------------------------------------------------------- F1/F2/F7 ---

#' A forest panel laid out the way the exemplar win-ratio figures are: text
#' columns to the left, the plotting band in the middle on a log scale, the
#' effect column and the P column to the right, and a direction bar with
#' "Favours ..." on both sides underneath.
#'
#' `df` needs: label, left1, left2, estimate, ci_low, ci_high, effect_text,
#' p_text, is_summary.
he_forest_panel <- function(df, xlab, label_header, left1_header, left2_header, effect_header,
                            favours_left, favours_right, title = NULL, caption = NULL,
                            ratio = TRUE, ref = 1) {
  he_need_ggplot()
  n <- nrow(df)
  tr <- function(v) if (ratio) log(v) else v
  fin <- c(df$ci_low, df$ci_high, df$estimate, ref)
  fin <- fin[is.finite(fin) & (!ratio | fin > 0)]
  if (!length(fin)) he_stop("MS_EMPTY_DATA", "the forest figure has no finite estimate to draw.")
  lo <- min(fin); hi <- max(fin)
  if (ratio) {
    pad <- max(0.12, 0.08 * (log(hi) - log(lo)))
    lo <- exp(log(lo) - pad); hi <- exp(log(hi) + pad)
  } else {
    pad <- max(0.05 * (hi - lo), 1e-6); lo <- lo - pad; hi <- hi + pad
  }
  span <- tr(hi) - tr(lo)
  if (!is.finite(span) || span <= 0) { hi <- lo * 2 + 1; span <- tr(hi) - tr(lo) }
  pos <- function(v) ifelse(is.finite(v), (tr(v) - tr(lo)) / span, NA_real_)

  # nice tick values inside the band
  ticks <- if (ratio) {
    cand <- c(0.05, 0.1, 0.2, 0.25, 0.33, 0.5, 0.67, 1, 1.5, 2, 3, 5, 10, 20, 50, 100)
    cand[cand >= lo & cand <= hi]
  } else pretty(c(lo, hi), 5)
  if (length(ticks) < 2) ticks <- if (ratio) exp(seq(log(lo), log(hi), length.out = 4)) else seq(lo, hi, length.out = 4)

  wrap <- function(s, w) vapply(s, function(z) paste(strwrap(z, width = w), collapse = "\n"),
                                character(1), USE.NAMES = FALSE)
  df$label <- wrap(df$label, 26)
  X_LABEL <- -1.20; X_L1 <- -0.50; X_L2 <- -0.06; X_EFF <- 1.06; X_P <- 1.52
  y <- rev(seq_len(n))
  d <- data.frame(y = y, x = pos(df$estimate), xlo = pos(df$ci_low), xhi = pos(df$ci_high),
                  stringsAsFactors = FALSE)
  header_y <- n + 0.55
  bar_y <- -0.60

  g <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = pos(ref), linetype = "dashed", colour = "grey35", linewidth = 0.4) +
    ggplot2::geom_segment(data = d[is.finite(d$xlo) & is.finite(d$xhi), , drop = FALSE],
                          ggplot2::aes(x = xlo, xend = xhi, y = y, yend = y),
                          linewidth = 0.5, colour = "black") +
    ggplot2::geom_point(data = d[is.finite(d$x), , drop = FALSE],
                        ggplot2::aes(x = x, y = y),
                        shape = ifelse(df$is_summary[is.finite(d$x)], 18, 15),
                        size = ifelse(df$is_summary[is.finite(d$x)], 3.6, 2.6), colour = "black")

  txt <- function(x, lab, hjust, ys = y, face = "plain", size = 3.0, vjust = 0.5) {
    ggplot2::annotate("text", x = x, y = ys, label = lab, hjust = hjust, vjust = vjust,
                      size = size, fontface = face, lineheight = 0.92)
  }
  # Headers are anchored at their BOTTOM edge so a wrapped two-line header
  # grows upward into the margin instead of downward into the first data row.
  hd <- function(x, lab, hjust) txt(x, wrap(lab, 12), hjust, ys = header_y, face = "bold",
                                    size = 2.9, vjust = 0)
  g <- g +
    txt(X_LABEL, df$label, 0, face = ifelse(df$is_summary, "bold", "plain")) +
    txt(X_L1, df$left1, 1) + txt(X_L2, df$left2, 1) +
    txt(X_EFF, df$effect_text, 0, face = ifelse(df$is_summary, "bold", "plain")) +
    txt(X_P, df$p_text, 0) +
    hd(X_LABEL, label_header, 0) + hd(X_L1, left1_header, 1) + hd(X_L2, left2_header, 1) +
    hd(X_EFF, effect_header, 0) + hd(X_P, "P value", 0) +
    ggplot2::annotate("segment", x = pos(ref), xend = 0.02, y = bar_y, yend = bar_y,
                      arrow = grid::arrow(length = grid::unit(0.10, "inches")), colour = "grey30") +
    ggplot2::annotate("segment", x = pos(ref), xend = 0.98, y = bar_y, yend = bar_y,
                      arrow = grid::arrow(length = grid::unit(0.10, "inches")), colour = "grey30") +
    ggplot2::annotate("text", x = 0, y = bar_y - 0.22, label = wrap(favours_left, 18),
                      hjust = 0, vjust = 1, size = 2.7, lineheight = 0.92) +
    ggplot2::annotate("text", x = 1, y = bar_y - 0.22, label = wrap(favours_right, 18),
                      hjust = 1, vjust = 1, size = 2.7, lineheight = 0.92) +
    ggplot2::scale_x_continuous(name = xlab, breaks = pos(ticks),
                                labels = formatC(ticks, format = "fg", digits = 3),
                                limits = c(X_LABEL - 0.03, X_P + 0.50)) +
    ggplot2::scale_y_continuous(limits = c(bar_y - 1.05, header_y + 1.75), expand = c(0, 0)) +
    ggplot2::labs(title = title, caption = caption) +
    .he_theme() +
    ggplot2::theme(axis.title.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.line.x = ggplot2::element_line(colour = "black", linewidth = 0.4),
                   axis.ticks.x = ggplot2::element_line(colour = "black", linewidth = 0.4))
  g
}

# ------------------------------------------------------------------- F3 -----

#' Level-by-level win / loss / remaining-tie cascade, as a percentage of all
#' pairwise comparisons. This is the figure that shows WHICH level drove the
#' result, which is precisely what the win ratio on its own cannot say.
he_plot_cascade <- function(components, level_wins, level_losses, ties_after, n_pairs,
                            trt_label, con_label, headline, title = NULL, caption = NULL) {
  he_need_ggplot()
  K <- length(components)
  lv <- factor(c(components, "Unresolved"), levels = c(components, "Unresolved"))
  wins <- c(level_wins, 0)
  losses <- c(level_losses, 0)
  ties <- c(rep(0, K), ties_after[K])
  d <- data.frame(
    level = rep(lv, 3),
    part = factor(rep(c(trt_label, con_label, "Remaining tied"), each = K + 1),
                  levels = c(trt_label, con_label, "Remaining tied")),
    count = c(wins, losses, ties), stringsAsFactors = FALSE)
  d$pct <- 100 * d$count / n_pairs
  d <- d[d$count > 0, , drop = FALSE]
  # A segment thinner than a couple of percent cannot hold a legible label; the
  # number is in Table 2 either way, so the label is dropped rather than
  # printed on top of the bar next to it.
  d$lab <- ifelse(d$pct >= 2.5, sprintf("%s (%s%%)", he_fmt_count(d$count), he_fmt(d$pct, 1)), "")
  cols <- stats::setNames(c(HE_COL_TRT, HE_COL_CON, HE_COL_TIE),
                          c(trt_label, con_label, "Remaining tied"))
  ggplot2::ggplot(d, ggplot2::aes(x = level, y = pct, fill = part)) +
    ggplot2::geom_col(width = 0.66, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_text(ggplot2::aes(label = lab), position = ggplot2::position_stack(vjust = 0.5, reverse = TRUE),
                       size = 2.9, colour = "white") +
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::scale_y_continuous(name = "Percentage of all pairwise comparisons",
                                limits = c(0, 100), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, title = title,
                  subtitle = headline,
                  caption = caption) +
    .he_theme() +
    ggplot2::theme(legend.position = "top",
                   axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
                   panel.grid.major.y = ggplot2::element_line(colour = "grey92"))
}

# ------------------------------------------------------------------- F6 -----

he_plot_door <- function(levels_label, n_t, n_c, trt_label, con_label,
                         probability, ci, title = NULL, caption = NULL) {
  he_need_ggplot()
  K <- length(levels_label)
  d <- data.frame(
    arm = factor(rep(c(trt_label, con_label), each = K), levels = c(trt_label, con_label)),
    rank = factor(rep(levels_label, 2), levels = rev(levels_label)),
    n = c(n_t, n_c), stringsAsFactors = FALSE)
  d$pct <- 100 * d$n / stats::ave(d$n, d$arm, FUN = sum)
  d$lab <- ifelse(d$pct >= 4, sprintf("%d (%s%%)", as.integer(d$n), he_fmt(d$pct, 1)), "")
  # The ramp runs from the MOST desirable rank to the least, so it is named in
  # that order: the first declared rank is the favourable end of the scale.
  pal <- grDevices::colorRampPalette(c("#1B5E9B", "#7FB3D5", "#F5CBA7", "#B03A2E"))(K)
  names(pal) <- levels_label
  ggplot2::ggplot(d, ggplot2::aes(x = arm, y = pct, fill = rank)) +
    ggplot2::geom_col(width = 0.55) +
    ggplot2::geom_text(ggplot2::aes(label = lab), position = ggplot2::position_stack(vjust = 0.5),
                       size = 2.9, colour = "white") +
    ggplot2::scale_fill_manual(values = pal, name = "DOOR rank",
                               breaks = levels_label) +
    ggplot2::scale_y_continuous(name = "Percentage of participants", limits = c(0, 100), expand = c(0, 0)) +
    ggplot2::labs(x = NULL, title = title,
                  subtitle = sprintf("Probability of a more desirable outcome with %s: %s%% (95%% CI %s%%%s%s%%)",
                                     trt_label, he_fmt(100 * probability, 1),
                                     he_fmt(100 * ci[1], 1), HE_ENDASH, he_fmt(100 * ci[2], 1)),
                  caption = caption) +
    .he_theme() +
    ggplot2::theme(legend.position = "right",
                   panel.grid.major.y = ggplot2::element_line(colour = "grey92"))
}

# ------------------------------------------------------------------- F5 -----

#' Win statistic as a function of the administrative censoring time. Win
#' statistics depend on the length of follow-up, so a trajectory is the honest
#' way to show how much of the estimate is a follow-up artefact.
he_plot_trajectory <- function(traj, statistic_label, title = NULL, caption = NULL, ref = 1) {
  he_need_ggplot()
  g <- ggplot2::ggplot(traj, ggplot2::aes(x = time, y = estimate)) +
    ggplot2::geom_hline(yintercept = ref, linetype = "dashed", colour = "grey35", linewidth = 0.4)
  if (all(is.finite(traj$ci_low)) && all(is.finite(traj$ci_high))) {
    g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high),
                                  fill = HE_COL_TRT, alpha = 0.16)
  }
  g +
    ggplot2::geom_line(colour = HE_COL_TRT, linewidth = 0.7) +
    ggplot2::geom_point(colour = HE_COL_TRT, size = 1.6) +
    ggplot2::labs(x = "Administrative censoring time (study time units)",
                  y = statistic_label, title = title, caption = caption) +
    .he_theme() +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(colour = "grey92"))
}

# ------------------------------------------------------------------- F4 -----

#' The maraca plot: cumulative event curves for the time-to-event levels laid
#' out along a shared axis whose width is the share of the population reaching
#' each level, followed by the distribution of the single continuous level.
#' Only defined for a hierarchy of one or more time-to-event levels ending in
#' exactly one continuous level.
he_maraca_frame <- function(preps, arm, treat_label, control_label, horizon) {
  K <- length(preps)
  tte_idx <- which(vapply(preps, function(p) identical(p$kind, "tte"), logical(1)))
  if (!length(tte_idx) || !all(tte_idx == seq_along(tte_idx)) || tte_idx[length(tte_idx)] != K - 1) {
    he_stop("MS_FIGURE_NOT_APPLICABLE",
            paste0("the maraca figure needs a hierarchy of one or more time-to-event levels followed by ",
                   "exactly one continuous level; this hierarchy is not of that shape."))
  }
  last <- preps[[K]]
  if (!identical(last$spec$type, "continuous")) {
    he_stop("MS_FIGURE_NOT_APPLICABLE", "the maraca figure needs the final level to be continuous.")
  }
  n <- length(arm)
  group <- rep(NA_character_, n); value <- rep(NA_real_, n)
  for (k in tte_idx) {
    p <- preps[[k]]
    hit <- is.na(group) & !p$missing & p$status == 1 & p$time <= horizon
    group[hit] <- p$spec$name
    value[hit] <- p$time[hit]
  }
  rest <- is.na(group)
  group[rest] <- last$spec$name
  # the continuous level was direction-normalised to larger-is-better; undo
  # that for display so the axis reads in the original measurement units
  v <- last$value
  if (identical(last$spec$direction, "lower-better")) v <- -v
  value[rest] <- v[rest]
  keep <- !is.na(value)
  data.frame(SUBJID = seq_len(n)[keep], GROUP = group[keep], TRTP = as.character(arm)[keep],
             AVAL0 = value[keep], stringsAsFactors = FALSE)
}

he_plot_maraca <- function(frame, step_outcomes, last_outcome, treat_label, control_label,
                           horizon, title = NULL) {
  if (!he_pkg_available("maraca")) {
    he_stop("MS_PACKAGE_MISSING", "the maraca figure requires the 'maraca' package.")
  }
  mar <- tryCatch(
    maraca::maraca(frame, step_outcomes = step_outcomes, last_outcome = last_outcome,
                   arm_levels = c(active = treat_label, control = control_label),
                   column_names = c(outcome = "GROUP", arm = "TRTP", value = "AVAL0"),
                   fixed_followup_days = horizon, compute_win_odds = TRUE),
    error = function(e) he_stop("MS_ENGINE_FAILED", "maraca::maraca() failed: %s", conditionMessage(e)))
  g <- tryCatch(plot(mar, density_plot_type = "default", vline_type = "median"),
                error = function(e) he_stop("MS_ENGINE_FAILED", "plotting the maraca object failed: %s",
                                            conditionMessage(e)))
  if (!is.null(title)) g <- g + ggplot2::labs(title = title)
  list(plot = g, win_odds = mar$win_odds)
}
