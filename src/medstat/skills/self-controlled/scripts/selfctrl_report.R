#!/usr/bin/env Rscript
# selfctrl_report.R -- tables (PACK T-1..T-9), figures (PACK F-1..F-4) and
# drafted English text (PACK W-1..W-16) for the self-controlled design family.
#
# Every number on every surface comes from the single results object the engine
# built; nothing here recomputes an estimate.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

# ------------------------------------------------------------ markdown IO ----

sc_md_table <- function(df, align = NULL, footnotes = character(0), title = NULL) {
  cols <- names(df)
  if (is.null(align)) align <- c("left", rep("right", length(cols) - 1))
  sep <- vapply(align, function(a) switch(a, left = "---", right = "---:", "---"), character(1))
  lines <- character(0)
  if (!is.null(title)) lines <- c(lines, title, "")
  lines <- c(lines,
             paste0("| ", paste(cols, collapse = " | "), " |"),
             paste0("| ", paste(sep, collapse = " | "), " |"))
  for (i in seq_len(nrow(df))) {
    cells <- vapply(cols, function(k) {
      v <- df[[k]][i]
      if (is.na(v)) "" else gsub("\\|", "/", as.character(v))
    }, character(1))
    lines <- c(lines, paste0("| ", paste(cells, collapse = " | "), " |"))
  }
  if (length(footnotes)) lines <- c(lines, "", footnotes)
  paste(lines, collapse = "\n")
}

# The interval WITHOUT its parentheses, for the "(IRR, 1.71; 95% CI, 1.46-2.02)"
# form the A-layer prose uses. sc_fmt_ci() supplies its own parentheses, so
# wrapping its output in another pair is how "((1.00-1.01))" got printed.
.sc_ci_bare <- function(lo, hi, sep = "-", digits = 2, thousands = "none") {
  sub("^\\(", "", sub("\\)$", "", sc_fmt_ci(lo, hi, sep, digits, thousands)))
}

#' The long form of an effect-measure abbreviation, or NULL when the label is
#' already spelled out. V-2 names the aggregated case-crossover measure "rate
#' ratio", which is NOT an incidence rate ratio and must not be expanded into
#' one; it needs no expansion at all.
sc_effect_long <- function(eff) {
  switch(eff, IRR = "incidence rate ratio", RI = "relative incidence",
         OR = "odds ratio", ROR = "relative odds ratio", NULL)
}

#' The run's primary contrast: the first risk window the user actually asked for
#' (a pre-exposure window, a separated day of exposure and an auto-named gap all
#' sort before it), or the exposure row on the case-crossover routes.
.sc_primary_row <- function(res) {
  mt <- res$main_table
  if (is.null(mt) || !nrow(mt)) return(NULL)
  i <- which(grepl("^risk", mt$id))[1]
  if (is.na(i)) i <- which(mt$role != "reference")[1]
  if (is.na(i)) return(NULL)
  mt[i, , drop = FALSE]
}

#' Did the primary contrast point DOWNWARD? Used to keep the healthy-user
#' limitation (W-15 item 2, written for a fall in the rate) from asserting the
#' opposite of the table beside it.
.sc_primary_below_one <- function(res) {
  r <- .sc_primary_row(res)
  !is.null(r) && is.finite(r$estimate[1]) && r$estimate[1] < 1
}

sc_write_text <- function(txt, path) {
  con <- file(path, open = "wt", encoding = "UTF-8")
  on.exit(close(con))
  writeLines(txt, con)
  invisible(path)
}

# ------------------------------------------------------------- T-0 design ----

#' Configuration echo. Not one of the PACK's nine table skeletons: it exists so
#' the run states, in words, what the schematic draws.
sc_table_design <- function(res) {
  w <- sc_window_frame(res$config)
  data.frame(
    Window = w$label,
    `Days relative to exposure` = ifelse(is.finite(w$start),
                                         sprintf("%g to %g", w$start, w$end),
                                         "All remaining observation time"),
    Role = c(risk = "Risk", washout = "Washout", reference = "Reference")[w$role],
    check.names = FALSE, stringsAsFactors = FALSE)
}

# ---------------------------------------------------- T-1 SCCS main table ----

#' PACK T-1 (A01 Table 3). Column headers are the exemplar's, verbatim, with
#' the effect-measure name and the confidence level substituted.
sc_table_main_sccs <- function(res, fmt) {
  rows <- res$main_table
  eff <- res$effect_label
  ci_lab <- sc_ci_label(res$alpha)
  rate_txt <- ifelse(is.finite(rows$rate),
                     paste0(sc_fmt_num(rows$rate, 2, fmt$thousands), " ",
                            sc_fmt_ci(rows$rate_low, rows$rate_high, fmt$ci_sep, 2, fmt$thousands)),
                     "NA")
  eff_txt <- character(nrow(rows))
  p_txt <- character(nrow(rows))
  for (i in seq_len(nrow(rows))) {
    if (identical(rows$role[i], "reference")) {
      eff_txt[i] <- sprintf("1.00 (1.00%s1.00)", fmt$ci_sep)
      p_txt[i] <- "NA"
    } else if (!is.finite(rows$estimate[i])) {
      eff_txt[i] <- "NA"
      p_txt[i] <- "NA"
    } else {
      eff_txt[i] <- sc_fmt_est_ci(rows$estimate[i], rows$ci_low[i], rows$ci_high[i],
                                  fmt$ci_sep, 2, fmt$thousands)
      p_txt[i] <- sc_fmt_p(rows$p_value[i], fmt$p_style)
    }
  }
  out <- data.frame(
    Results = rows$label,
    `No. of events` = sc_fmt_count(rows$n_events, fmt$thousands),
    `Patient years` = sc_fmt_num(rows$person_years, 2, fmt$thousands),
    x_rate = rate_txt,
    x_eff = eff_txt,
    `P value` = p_txt,
    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[4] <- sprintf("Crude incidence per 100 person years (%s)", ci_lab)
  names(out)[5] <- sprintf("Adjusted %s (%s)", eff, ci_lab)
  out
}

#' PACK T-2 (A02/A03, the relative-incidence school). The reference row carries
#' counts and person-time but no estimate, which is what A02 prints.
sc_table_main_ri <- function(res, fmt) {
  rows <- res$main_table
  eff <- res$effect_label
  ci_lab <- sc_ci_label(res$alpha)
  est <- character(nrow(rows)); p <- character(nrow(rows))
  for (i in seq_len(nrow(rows))) {
    if (identical(rows$role[i], "reference")) { est[i] <- "--"; p[i] <- "--" }
    else if (!is.finite(rows$estimate[i])) { est[i] <- "NA"; p[i] <- "NA" }
    else {
      est[i] <- sc_fmt_est_ci(rows$estimate[i], rows$ci_low[i], rows$ci_high[i],
                              fmt$ci_sep, 2, fmt$thousands)
      p[i] <- sc_fmt_p(rows$p_value[i], fmt$p_style)
    }
  }
  out <- data.frame(
    `Exposure status` = rows$label,
    `Interval (days)` = ifelse(is.finite(rows$start), sprintf("%g to %g", rows$start, rows$end), "--"),
    `Case count` = sc_fmt_count(rows$n_events, fmt$thousands),
    `Person years` = sc_fmt_num(rows$person_years, 2, fmt$thousands),
    x_eff = est,
    `P value` = p,
    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[5] <- sprintf("%s (%s)", eff, ci_lab)
  out
}

#' PACK T-5 (A04 Table 1): the case-crossover main table doubles as the
#' subgroup table, so the overall row and every stratum row share one column
#' structure. The aggregated-count route additionally carries the percentage
#' change, because a rate ratio of 1.0034 rounds to 1.00 at the two decimal
#' places T-9 fixes for an effect measure, while A10's own convention -- a
#' percentage with the interval also in percent -- keeps the estimate readable.
sc_table_main_cc <- function(res, fmt) {
  rows <- res$main_table
  eff <- res$effect_label
  ci_lab <- sc_ci_label(res$alpha)
  est <- ifelse(is.finite(rows$estimate),
                sc_fmt_est_ci(rows$estimate, rows$ci_low, rows$ci_high, fmt$ci_sep, 2, fmt$thousands),
                "NA")
  agg <- identical(res$cc_data_form, "aggregate")
  if (agg) {
    out <- data.frame(
      Variable = rows$label,
      Events = sc_fmt_count(rows$n_events, fmt$thousands),
      Strata = rows$control_text,
      x_eff = est,
      # A10 verbatim writes a percentage interval with a comma: "2.0%
      # (95% CI: 1.3%, 2.6%)". A hyphen cannot be used here because a negative
      # lower bound would read as a range of two hyphens.
      x_pct = sc_fmt_est_ci(100 * (rows$estimate - 1), 100 * (rows$ci_low - 1),
                            100 * (rows$ci_high - 1), ", ", 2, fmt$thousands,
                            suffix = "%"),
      `P value` = ifelse(is.finite(rows$p_value), sc_fmt_p(rows$p_value, fmt$p_style), "NA"),
      check.names = FALSE, stringsAsFactors = FALSE)
    names(out)[4] <- sprintf("%s (%s)", eff, ci_lab)
    names(out)[5] <- sprintf("Change in rate (%s)", ci_lab)
    return(out)
  }
  out <- data.frame(
    Characteristic = rows$label,
    `Case days, No. (%)` = rows$case_text,
    `Control days, No. (%)` = rows$control_text,
    x_eff = est,
    `P value` = ifelse(is.finite(rows$p_value), sc_fmt_p(rows$p_value, fmt$p_style), "NA"),
    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[4] <- sprintf("%s (%s)", eff, ci_lab)
  out
}

#' PACK T-4 (A02 Table 4): the attributable-risk table the vaccine-safety
#' cluster prints next to its main table.
sc_table_attributable <- function(ar, fmt, ci_lab, unit_label = "vaccinations") {
  out <- data.frame(
    Exposure = ar$window,
    `Events in risk period` = sc_fmt_count(ar$n_events, fmt$thousands),
    RI = sc_fmt_num(ar$ri, 2, fmt$thousands),
    `Attributable fraction` = sc_fmt_num(ar$attributable_fraction, 2, fmt$thousands),
    `Attributable cases` = sc_fmt_num(ar$attributable_cases, 1, fmt$thousands),
    Doses = sc_fmt_count(ar$doses, fmt$thousands),
    x_ar = sc_fmt_est_ci(ar$attributable_risk, ar$attributable_risk_low,
                         ar$attributable_risk_high, fmt$ci_sep, 2, fmt$thousands),
    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[7] <- sprintf("Attributable risk per million %s (%s)", unit_label, ci_lab)
  out
}

#' PACK T-6 (A11 Table 4): the effect-modification table. The last column is the
#' interaction-term ROR, never a ratio of two separately printed odds ratios.
sc_table_effect_mod <- function(em, fmt, ci_lab, eff = "OR") {
  rows <- em$strata
  out <- data.frame(
    Stratum = rows$label,
    `No. of cases` = sc_fmt_count(rows$n_events, fmt$thousands),
    x_eff = sc_fmt_est_ci(rows$estimate, rows$ci_low, rows$ci_high, fmt$ci_sep, 2, fmt$thousands),
    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[3] <- sprintf("%s (%s)", eff, ci_lab)
  ror <- em$ror
  out$x_ror <- c(rep("Reference", 1), rep("", max(0, nrow(out) - 1)))
  if (!is.null(ror)) {
    out$x_ror[nrow(out)] <- sc_fmt_est_ci(ror$estimate, ror$ci_low, ror$ci_high,
                                          fmt$ci_sep, 2, fmt$thousands)
  }
  names(out)[4] <- sprintf("Relative odds ratio (%s)", ci_lab)
  out$`P value` <- ""
  if (!is.null(ror)) out$`P value`[nrow(out)] <- sc_fmt_p(ror$p_value, fmt$p_style)
  out
}

#' PACK T-1 hard rule 3 + T-6, for the SCCS and SCRI routes.
#'
#' "A stratified block repeats the COMPLETE set of window rows, not a single
#' summary estimate per stratum (A01)." So each stratum gets a bold header row
#' and then the same six columns the main table uses, rendered by the SAME
#' function. The last column is T-6's relative effect, and it comes from the
#' exposure-by-modifier interaction term: it sits on the contrast stratum's rows
#' because that is the group the term contrasts.
sc_table_effect_mod_blocks <- function(res, fmt, renderer) {
  em <- res$effect_modification
  sw <- em$strata_windows
  if (is.null(sw) || !nrow(sw)) return(NULL)
  ci_lab <- sc_ci_label(res$alpha)
  levs <- unique(sw$stratum)
  out <- NULL
  for (k in seq_along(levs)) {
    rows <- sw[sw$stratum == levs[k], , drop = FALSE]
    tb <- renderer(list(main_table = rows, effect_label = res$effect_label,
                        alpha = res$alpha), fmt)
    ror_txt <- rep("", nrow(tb))
    for (i in seq_len(nrow(rows))) {
      if (identical(rows$role[i], "reference")) next
      if (k == 1L) { ror_txt[i] <- "Reference"; next }
      rr <- em$ror_rows
      if (is.null(rr)) next
      hit <- rr[rr$window == rows$id[i], , drop = FALSE]
      if (!nrow(hit)) next
      ror_txt[i] <- sc_fmt_est_ci(hit$estimate[1], hit$ci_low[1], hit$ci_high[1],
                                  fmt$ci_sep, 2, fmt$thousands)
    }
    tb$x_ror <- ror_txt
    hdr <- tb[1, , drop = FALSE]
    for (j in seq_along(hdr)) hdr[[j]][1] <- ""
    n_lab <- rows$n_unweighted[1]
    hdr[[1]][1] <- sprintf("**%s (n=%s)**", rows$stratum_label[1],
                           if (is.finite(n_lab)) sc_fmt_count(n_lab, fmt$thousands) else "NA")
    out <- rbind(out, hdr, tb)
  }
  names(out)[ncol(out)] <- sprintf("Relative %s (%s)", res$effect_label, ci_lab)
  rownames(out) <- NULL
  out
}

# ================================================================ figures =====

.sc_open_null_device <- function() {
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    return(TRUE)
  }
  FALSE
}

sc_save_plot <- function(g, path, width = 9, height = 5.2, dpi = 300) {
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, plot = g, width = width, height = height, dpi = dpi,
                  bg = "white", limitsize = FALSE)
  invisible(path)
}

.SC_FILL <- c("#3B6EA5", "#C8553D", "#5B8C5A", "#7E6BA8", "#B58900", "#4C7C7C")

#' PACK F-1 -- the design schematic, this module's signature figure.
#'
#' Built from the window-configuration object, so it doubles as a configuration
#' echo: if the picture is wrong, the model is wrong. The one visual device the
#' PACK singles out as mandatory is reproduced literally -- risk-related windows
#' are drawn ABOVE the time axis and the reference period BELOW it, so a reader
#' sees at a glance which stretch of time is being compared with which
#' (40306941 BMJ Fig 1, PACK F-1 and figures/SOURCES.md G-1).
sc_fig_design <- function(cfg, path, exposure_label = "exposure",
                          event_label = "event", alpha = 0.05,
                          subtitle = NULL, time_unit = "days") {
  sc_require("ggplot2")
  w <- sc_window_frame(cfg)
  risk <- w[w$role %in% c("risk", "washout") & is.finite(w$start), , drop = FALSE]
  # F-1 is a configuration echo, so the observation period it draws has to
  # CONTAIN every window the configuration defines. Taking the axis extent from
  # the risk windows alone left the SCRI control interval (days 57 to 112, a
  # window with role "reference") hanging off the end of the arrow, so the
  # picture contradicted its own subtitle. Every window with a finite extent
  # counts towards the axis, whatever its role.
  wfin <- w[is.finite(w$start), , drop = FALSE]
  win_max <- max(c(wfin$end, 1))
  win_min <- min(c(wfin$start, 0))
  design <- cfg$design

  if (design %in% c("sccs", "sccs-modified")) {
    span <- win_max - win_min
    e1 <- max(60, ceiling(span * 0.8))
    e2 <- e1 + max(120, ceiling(span * 1.8))
    obs_start <- 0
    obs_end <- e2 + max(win_max, 0) + max(60, ceiling(span * 0.7))
    exposures <- c(e1, e2)
    exp_names <- c(sprintf("Start of %s", exposure_label),
                   sprintf("Start of subsequent %s", exposure_label))
  } else if (identical(design, "scri")) {
    e1 <- 0
    obs_start <- min(win_min, 0) - 5
    obs_end <- win_max + 10
    exposures <- e1
    exp_names <- sprintf("%s", exposure_label)
  } else {
    e1 <- 0
    obs_start <- min(c(wfin$start, -1)) - 3
    obs_end <- win_max + 3
    exposures <- e1
    exp_names <- "Case day"
  }

  blocks <- do.call(rbind, lapply(seq_along(exposures), function(k) {
    e <- exposures[k]
    data.frame(xmin = e + risk$start, xmax = e + risk$end + 1,
               id = risk$id, label = risk$label, episode = k,
               idx = seq_len(nrow(risk)), stringsAsFactors = FALSE)
  }))
  blocks <- blocks[blocks$xmin >= obs_start & blocks$xmax <= obs_end + 1, , drop = FALSE]

  # the reference period is everything the risk windows do not claim
  ref_rows <- NULL
  if (any(w$role == "reference" & !is.finite(w$start))) {
    cuts <- sort(unique(c(obs_start, obs_end + 1,
                          as.numeric(blocks$xmin), as.numeric(blocks$xmax))))
    for (i in seq_len(length(cuts) - 1)) {
      a <- cuts[i]; b <- cuts[i + 1]
      mid <- (a + b) / 2
      covered <- any(blocks$xmin <= mid & blocks$xmax > mid)
      if (!covered && b > a) {
        ref_rows <- rbind(ref_rows, data.frame(xmin = a, xmax = b, stringsAsFactors = FALSE))
      }
    }
  } else {
    cw <- w[w$role == "reference" & is.finite(w$start), , drop = FALSE]
    if (nrow(cw)) {
      ref_rows <- data.frame(xmin = exposures[1] + cw$start[1],
                             xmax = exposures[1] + cw$end[1] + 1, stringsAsFactors = FALSE)
    }
  }

  pal <- rep(.SC_FILL, length.out = nrow(risk))
  blocks$fill <- pal[blocks$idx]
  blocks$num <- as.character(blocks$idx)

  ytop <- c(0.10, 0.55)
  ybot <- c(-0.55, -0.10)

  g <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = blocks,
                       ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ytop[1], ymax = ytop[2]),
                       fill = blocks$fill, colour = "grey20", linewidth = 0.3)
  if (!is.null(ref_rows) && nrow(ref_rows)) {
    g <- g + ggplot2::geom_rect(data = ref_rows,
                                ggplot2::aes(xmin = xmin, xmax = xmax,
                                             ymin = ybot[1], ymax = ybot[2]),
                                fill = "grey82", colour = "grey30", linewidth = 0.3)
    g <- g + ggplot2::annotate("text",
                               x = (ref_rows$xmin[which.max(ref_rows$xmax - ref_rows$xmin)] +
                                      ref_rows$xmax[which.max(ref_rows$xmax - ref_rows$xmin)]) / 2,
                               y = mean(ybot), label = "Reference period",
                               size = 3.1, colour = "grey15")
  }
  # a one-day window (a separated day of exposure, say) is too narrow to carry
  # its number legibly, so its label sits just above the block instead
  span <- (obs_end + 1) - obs_start
  wide <- (blocks$xmax - blocks$xmin) > span * 0.02
  if (any(wide)) {
    g <- g + ggplot2::geom_text(data = blocks[wide, , drop = FALSE],
                                ggplot2::aes(x = (xmin + xmax) / 2, y = mean(ytop), label = num),
                                colour = "white", fontface = "bold", size = 3.4)
  }
  if (any(!wide)) {
    g <- g + ggplot2::geom_text(data = blocks[!wide, , drop = FALSE],
                                ggplot2::aes(x = (xmin + xmax) / 2, y = ytop[2] + 0.07, label = num),
                                colour = "grey15", fontface = "bold", size = 3.0)
  }
  g <- g +
    ggplot2::annotate("segment", x = obs_start, xend = obs_end + 1, y = 0, yend = 0,
                      linewidth = 1.2, colour = "black",
                      arrow = ggplot2::arrow(length = ggplot2::unit(0.18, "cm"), type = "closed"))

  # A label centred on an exposure line that sits against the panel edge gets
  # its leading half clipped away ("sles-mumps-rubella vaccination"). Anchor it
  # to the inside of the panel instead, and break a long name over two lines so
  # the anchoring does not just move the overflow to the other end.
  axis_span <- (obs_end + 1) - obs_start
  exp_names <- vapply(exp_names, function(s)
    paste(strwrap(s, width = 30), collapse = "\n"), character(1), USE.NAMES = FALSE)
  for (k in seq_along(exposures)) {
    frac <- (exposures[k] - obs_start) / axis_span
    h <- if (frac < 0.18) 0 else if (frac > 0.82) 1 else 0.5
    g <- g +
      ggplot2::annotate("segment", x = exposures[k], xend = exposures[k],
                        y = 0, yend = ytop[2] + 0.22, linewidth = 0.4,
                        colour = "grey25", linetype = "22") +
      ggplot2::annotate("text", x = exposures[k], y = ytop[2] + 0.34,
                        label = exp_names[k], size = 3.0, hjust = h, vjust = 0.5,
                        lineheight = 0.95)
  }

  # draw the event inside the first window the user actually asked for, not in a
  # pre-exposure window or a named gap, so the illustration matches the question
  ev_i <- which(grepl("^risk", blocks$id))[1]
  if (is.na(ev_i)) ev_i <- 1L
  ev_x <- if (nrow(blocks)) (blocks$xmin[ev_i] + blocks$xmax[ev_i]) / 2 else
    (obs_start + obs_end) / 2
  g <- g +
    ggplot2::annotate("point", x = ev_x, y = 0, size = 3.2, shape = 21,
                      fill = "black", colour = "black") +
    ggplot2::annotate("segment", x = ev_x, xend = ev_x, y = -0.02, yend = ybot[1] - 0.10,
                      linewidth = 0.3, colour = "grey25") +
    ggplot2::annotate("text", x = ev_x, y = ybot[1] - 0.18,
                      label = sprintf("Incident %s*", event_label), size = 3.0, hjust = 0.5) +
    # the observation period's own end points, marked on the axis itself
    ggplot2::annotate("segment", x = c(obs_start, obs_end + 1), xend = c(obs_start, obs_end + 1),
                      y = -0.05, yend = 0.05, linewidth = 0.8, colour = "black") +
    ggplot2::annotate("text", x = obs_start, y = ybot[1] - 0.40,
                      label = "Start of observation period", size = 2.9, hjust = 0) +
    ggplot2::annotate("text", x = obs_end + 1, y = ybot[1] - 0.40,
                      label = "End of observation period", size = 2.9, hjust = 1)

  legend_txt <- paste(sprintf("%d = %s", seq_len(nrow(risk)), risk$label), collapse = "    ")
  cap <- paste0(legend_txt, "\n*Event can happen at any time throughout the observation period.")
  ttl <- switch(cfg$design,
                sccs = "Self-controlled case series study design",
                `sccs-modified` = "Modified self-controlled case series study design",
                scri = "Self-controlled risk interval study design",
                `case-crossover` = "Case-crossover study design",
                "Self-controlled study design")

  g <- g +
    ggplot2::scale_x_continuous(name = sprintf("Time (%s)", time_unit),
                                expand = ggplot2::expansion(mult = c(0.04, 0.04))) +
    ggplot2::scale_y_continuous(
      limits = c(ybot[1] - 0.58,
                 ytop[2] + 0.42 + 0.16 * max(vapply(strsplit(exp_names, "\n", fixed = TRUE),
                                                    length, integer(1))))) +
    ggplot2::labs(title = sprintf("%s: timeline for a single hypothetical participant", ttl),
                  subtitle = subtitle, caption = cap) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      axis.text.x = ggplot2::element_text(size = 8.5, colour = "grey25"),
      axis.title.x = ggplot2::element_text(size = 9, colour = "grey25",
                                           margin = ggplot2::margin(t = 4)),
      axis.line.x = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = 11.5, face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(size = 9.5, colour = "grey25"),
      plot.caption = ggplot2::element_text(size = 8.3, hjust = 0, colour = "grey15"),
      plot.margin = ggplot2::margin(10, 14, 8, 14))

  if(exists("ms_content_variables",mode="function")) attr(g,"content_variables") <- ms_content_variables(exp_names)
  sc_save_plot(g, path, width = 9.5, height = 5.0)
  # the drawn axis extent, so a caller (the smoke test) can assert that the
  # picture really does contain every window the configuration defines
  attr(g, "sc_axis") <- c(obs_start, obs_end + 1)
  attr(g, "sc_window_extent") <- c(min(c(wfin$start, 0)), win_max)
  invisible(g)
}

#' PACK F-2 -- the forest plot.
#'
#' The shared renderer is tried first. It hard-codes a hyphen between the
#' interval bounds, so when the run asked for a different separator the module
#' draws its own rather than let a figure and a table disagree about the same
#' number (CONVENTIONS 7.2: one artifact, one rounding and formatting rule).
sc_fig_forest <- function(rows, path, eff_label, alpha, fmt, title = NULL,
                          shared_forest = TRUE, interaction = FALSE,
                          return_plot = FALSE) {
  ci_lab <- sc_ci_label(alpha)
  # The shared subgroup preset always builds a "P for interaction" column. On a
  # figure with no effect-modification analysis that column is a header over an
  # empty strip, so this route is taken only when the caller actually has
  # interaction content to put in it. The shared renderer is not modified.
  use_shared <- shared_forest && isTRUE(interaction) && identical(fmt$ci_sep, "-") &&
    exists("forest_plot", mode = "function") &&
    requireNamespace("forestploter", quietly = TRUE)
  if (use_shared) {
    d <- data.frame(term = rows$label, estimate = rows$estimate,
                    ci_low = rows$ci_low, ci_high = rows$ci_high,
                    n_unweighted = rows$n_unweighted, n_events = rows$n_events,
                    row_type = ifelse(rows$role == "reference", "reference", "level"),
                    stringsAsFactors = FALSE)
    if (!is.null(rows$group)) d$group <- rows$group
    if (!is.null(rows$p_interaction)) d$p_interaction <- rows$p_interaction
    if (!is.null(rows$row_type)) d$row_type <- rows$row_type
    ok <- tryCatch({
      opened <- .sc_open_null_device()
      on.exit(if (opened) grDevices::dev.off(), add = TRUE)
      # the same V-11 footnote the module's own renderer carries, so a
      # suppressed row means the same thing on either figure
      foot <- if (any(!is.finite(d$estimate) & d$row_type != "header"))
        sprintf(paste0("NA indicates not available: the risk period contained fewer than %d events in at ",
                       "least one stratum, so no estimate is given for it."), SC_MIN_EVENTS) else NULL
      p <- forest_plot(d, preset = "subgroup", ratio = TRUE,
                       effect_label = sprintf("%s (%s)", eff_label, ci_lab),
                       first_col_header = "Risk window", title = title,
                       footnote = foot)
      if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
        save_forest(p,path)
      } else {
      grDevices::png(path, width = 2400, height = max(700, 190 * nrow(d)), res = 300,
                     bg = "white")
      on.exit(grDevices::dev.off(), add = FALSE)
      print(p)
      grDevices::dev.off()
      }
      TRUE
    }, error = function(e) FALSE)
    if (isTRUE(ok) && file.exists(path)) return(invisible(TRUE))
  }
  sc_require("ggplot2")
  # V-11 / A05: a window suppressed for too few events keeps its ROW and prints
  # NA with the reason in the legend. Dropping it makes the figure look as if
  # the window was never fitted, and an absent row is read as a null result.
  d <- rows[rows$role != "reference", , drop = FALSE]
  # category header rows exist only for the shared renderer's grouped layout;
  # this renderer draws a flat list, so they would appear as empty NA rows
  if (!is.null(d$row_type)) d <- d[d$row_type != "header", , drop = FALSE]
  if (!nrow(d) || !any(is.finite(d$estimate))) return(invisible(FALSE))
  # this renderer draws a flat list, so a grouped table's repeated level labels
  # ("Sex: Female" once per risk window) have to carry their category with them;
  # factor levels must also be unique or the axis cannot be built at all
  if (!is.null(d$group)) d$label <- sprintf("%s -- %s", d$group, d$label)
  d$label <- make.unique(as.character(d$label), sep = " ")
  d$label <- factor(d$label, levels = rev(d$label))
  d$txt <- sc_fmt_est_ci(d$estimate, d$ci_low, d$ci_high, fmt$ci_sep, 2, fmt$thousands)
  n_na <- sum(!is.finite(d$estimate))
  ok_rows <- d[is.finite(d$estimate), , drop = FALSE]
  xmax <- max(ok_rows$ci_high, 1, na.rm = TRUE)
  xmin <- min(ok_rows$ci_low, 1, na.rm = TRUE) * 0.75
  cap <- if (n_na)
    sprintf(paste0("NA indicates not available: the risk period contained fewer than %d events, ",
                   "so no estimate is given for it."), SC_MIN_EVENTS) else NULL
  g <- ggplot2::ggplot(d, ggplot2::aes(x = estimate, y = label)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "22", colour = "grey40") +
    ggplot2::geom_errorbarh(data = ok_rows,
                            ggplot2::aes(xmin = ci_low, xmax = ci_high, y = label),
                            height = 0.16, linewidth = 0.5, colour = "grey15",
                            inherit.aes = FALSE) +
    ggplot2::geom_point(data = ok_rows, ggplot2::aes(x = estimate, y = label),
                        size = 2.4, shape = 22, fill = .SC_FILL[1], colour = "grey10",
                        inherit.aes = FALSE) +
    ggplot2::geom_text(ggplot2::aes(x = xmax * 1.35, label = txt), hjust = 0, size = 3.1) +
    ggplot2::scale_x_continuous(trans = "log", breaks = .sc_log_breaks(ok_rows),
                                limits = c(xmin, xmax * 3.2),
                                name = sprintf("%s (%s), log scale", eff_label, ci_lab)) +
    # pinned, not trained: the point layer carries fewer rows than the label
    # layer (a suppressed window has no point), and a scale trained layer by
    # layer would append the NA rows after the ones that have estimates,
    # putting the figure out of the table's order
    ggplot2::scale_y_discrete(limits = levels(d$label)) +
    ggplot2::labs(y = NULL, title = title, caption = cap) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      # a two-line title needs room for its descenders; the default margin
      # clipped the bottom of the second line
      plot.title = ggplot2::element_text(size = 11, face = "bold", lineheight = 1.15,
                                         margin = ggplot2::margin(b = 7)),
      plot.caption = ggplot2::element_text(size = 8.3, hjust = 0, colour = "grey20",
                                           margin = ggplot2::margin(t = 6)),
      plot.margin = ggplot2::margin(10, 14, 10, 12))
  sc_save_plot(g, path, width = 8.6,
               height = max(3.0, 0.55 * nrow(d) + 1.8 + if (n_na) 0.25 else 0))
  if (isTRUE(return_plot)) return(invisible(g))
  invisible(TRUE)
}

.sc_log_breaks <- function(d) {
  lo <- min(c(d$ci_low, d$estimate), na.rm = TRUE)
  hi <- max(c(d$ci_high, d$estimate), na.rm = TRUE)
  cand <- c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64)
  cand[cand >= lo * 0.5 & cand <= hi * 2]
}

#' PACK F-6 -- the selection flow diagram.
#'
#' A05 Figure 2, A06 Fig 3, A07 Figure 1 and A11's flow diagram all print the
#' same thing: a vertical spine of counts with a side box naming the number
#' removed at each prespecified exclusion, and the reasons in words. It is drawn
#' from the counts the engine already carries, so it cannot disagree with the
#' tables; a step the route does not perform simply has no box.
#'
#' @param spine character vector, one entry per box on the vertical spine.
#' @param excl  data.frame(after = integer, text = character); each row draws a
#'   side box on the arrow that leaves spine box `after`.
sc_fig_selection_flow <- function(spine, excl, path, title = NULL, subtitle = NULL) {
  sc_require("ggplot2")
  spine <- as.character(spine)
  k <- length(spine)
  if (k < 2) return(invisible(FALSE))
  # an explicit newline in the caller's text is a deliberate break (the count
  # goes on its own line); only the runs between them are re-wrapped
  wrap <- function(s, w) {
    parts <- strsplit(s, "\n", fixed = TRUE)[[1]]
    paste(vapply(parts, function(x) paste(strwrap(x, width = w), collapse = "\n"),
                 character(1), USE.NAMES = FALSE), collapse = "\n")
  }
  ys <- -1.9 * (seq_len(k) - 1)
  bx <- 0.30; bw <- 0.52; bh <- 0.55
  ex <- 0.82; ew <- 0.46
  boxes <- data.frame(xmin = bx - bw / 2, xmax = bx + bw / 2,
                      ymin = ys - bh, ymax = ys + bh,
                      label = vapply(spine, wrap, character(1), w = 42),
                      x = bx, y = ys, stringsAsFactors = FALSE)
  g <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = boxes,
                       ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       fill = "white", colour = "grey25", linewidth = 0.4) +
    ggplot2::geom_text(data = boxes, ggplot2::aes(x = x, y = y, label = label),
                       size = 3.1, colour = "grey10", lineheight = 1.05)
  for (i in seq_len(k - 1)) {
    g <- g + ggplot2::annotate("segment", x = bx, xend = bx,
                               y = ys[i] - bh, yend = ys[i + 1] + bh + 0.02,
                               linewidth = 0.4, colour = "grey25",
                               arrow = ggplot2::arrow(length = ggplot2::unit(0.16, "cm"),
                                                      type = "closed"))
  }
  if (!is.null(excl) && nrow(excl)) {
    for (i in seq_len(nrow(excl))) {
      a <- excl$after[i]
      if (!is.finite(a) || a < 1 || a >= k) next
      mid <- (ys[a] - bh + ys[a + 1] + bh) / 2
      txt <- wrap(excl$text[i], 38)
      nl <- length(strsplit(txt, "\n", fixed = TRUE)[[1]])
      eh <- 0.30 + 0.22 * nl
      g <- g +
        ggplot2::annotate("segment", x = bx, xend = ex - ew / 2, y = mid, yend = mid,
                          linewidth = 0.4, colour = "grey25",
                          arrow = ggplot2::arrow(length = ggplot2::unit(0.16, "cm"),
                                                 type = "closed")) +
        ggplot2::annotate("rect", xmin = ex - ew / 2, xmax = ex + ew / 2,
                          ymin = mid - eh, ymax = mid + eh,
                          fill = "grey96", colour = "grey35", linewidth = 0.35) +
        ggplot2::annotate("text", x = ex, y = mid, label = txt, size = 2.9,
                          colour = "grey10", lineheight = 1.05)
    }
  }
  g <- g +
    ggplot2::scale_x_continuous(limits = c(-0.01, 1.08)) +
    ggplot2::scale_y_continuous(limits = c(min(ys) - bh - 0.30, max(ys) + bh + 0.30)) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.title = ggplot2::element_text(size = 11, face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(size = 9.3, colour = "grey25", hjust = 0),
      plot.margin = ggplot2::margin(10, 12, 10, 12))
  sc_save_plot(g, path, width = 7.8, height = max(2.8, 1.25 * k + 0.8))
  invisible(TRUE)
}

#' PACK F-3 -- lag pattern (environmental cluster). Discrete points with
#' intervals, the A10 Figure 2 form; the curve form arrives with a DLNM fit.
sc_fig_lag <- function(lag_rows, path, eff_label, alpha, fmt, smooth = FALSE, title = NULL) {
  sc_require("ggplot2")
  ci_lab <- sc_ci_label(alpha)
  g <- ggplot2::ggplot(lag_rows, ggplot2::aes(x = lag, y = estimate)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "22", colour = "grey40")
  if (smooth) {
    g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high),
                                  fill = .SC_FILL[1], alpha = 0.18) +
      ggplot2::geom_line(linewidth = 0.7, colour = .SC_FILL[1])
  } else {
    g <- g + ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high),
                                    width = 0.12, linewidth = 0.5, colour = "grey15") +
      ggplot2::geom_point(size = 2.3, shape = 21, fill = .SC_FILL[1], colour = "grey10")
  }
  g <- g +
    ggplot2::scale_x_continuous(breaks = unique(lag_rows$lag), name = "Lag") +
    ggplot2::labs(y = sprintf("%s (%s)", eff_label, ci_lab), title = title) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.title = ggplot2::element_text(size = 11, face = "bold"))
  sc_save_plot(g, path, width = 7.6, height = 4.4)
  invisible(g)
}

#' PACK F-4 -- exposure-response curve accumulated over the lag period, with the
#' reference exposure marked by a vertical dashed line (A04 Figure 2).
sc_fig_exposure_response <- function(er, path, eff_label, alpha, ref_value,
                                     exposure_label = "Exposure", title = NULL) {
  sc_require("ggplot2")
  ci_lab <- sc_ci_label(alpha)
  g <- ggplot2::ggplot(er, ggplot2::aes(x = x, y = estimate)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "22", colour = "grey40") +
    ggplot2::geom_vline(xintercept = ref_value, linetype = "22", colour = "grey55") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high),
                         fill = .SC_FILL[1], alpha = 0.18) +
    ggplot2::geom_line(linewidth = 0.7, colour = .SC_FILL[1]) +
    ggplot2::labs(x = exposure_label, y = sprintf("Cumulative %s (%s)", eff_label, ci_lab),
                  title = title) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.title = ggplot2::element_text(size = 11, face = "bold"))
  sc_save_plot(g, path, width = 7.6, height = 4.4)
  invisible(g)
}

# ================================================================== drafts ====
# Every paragraph below is the PACK's W-section template with the slots filled
# from the results object. Tense and voice follow the A-layer convention:
# Methods in the past tense, first person plural; a design's generic properties
# in the present tense.

sc_draft_methods <- function(res, fmt) {
  cfg <- res$config
  eff <- res$effect_label
  ci_lab <- sc_ci_label(res$alpha)
  exp_l <- res$exposure_label
  out_l <- res$outcome_label
  w <- sc_window_frame(cfg)
  risk_w <- w[w$role == "risk" & is.finite(w$start), , drop = FALSE]

  design_para <- switch(res$design,
    sccs = sprintf(paste0(
      "We used the self-controlled case series design to investigate the association between %s and %s. ",
      "The self-controlled case series design includes patients who have the outcome and the exposure of interest ",
      "within a prespecified period. Included patients serve as their own controls. The major advantage of this ",
      "design is that all time constant confounders are removed, whether measured or unmeasured, which vary ",
      "between individuals. %s were derived by comparing the incidence rate of events during risk periods with ",
      "that during the reference period. Furthermore, we adjusted for time varying factors, including %s, which ",
      "potentially affect %s and the risk of %s."),
      exp_l, out_l,
      if (identical(eff, "RI")) "Relative incidences" else "Incidence rate ratios",
      res$time_adjust_phrase, exp_l, out_l),
    `sccs-modified` = sprintf(paste0(
      "We used a modified self-controlled case series design. With %s as the event of interest, the key ",
      "assumptions of a standard self-controlled case series are violated, as %s precludes subsequent exposures ",
      "and observation periods. This modified self-controlled case series compares the risk of %s during a ",
      "predefined risk period following %s to a reference period, defined as all observation time during which ",
      "subsequent exposures could have occurred. This makes the end of the observation period independent of ",
      "events. The model parameters are estimated by iteratively reweighting observations to align with a ",
      "counterfactual scenario in which no exposures can occur after %s."),
      out_l, out_l, out_l, exp_l, out_l),
    scri = sprintf(paste0(
      "We used a self-controlled risk interval design that included individuals with records of both %s and at ",
      "least one of the predefined outcomes. This design allowed us to minimise the impact of time-invariant ",
      "confounders and exposure misclassification by comparing the risk between specific time periods within ",
      "individuals who experienced an outcome, rather than between different individuals. Given the challenges ",
      "in selecting appropriate comparator groups, the self-controlled risk interval design can complement the ",
      "limitations of cohort designs and serve as an alternative approach."),
      exp_l),
    `case-crossover` = sprintf(paste0(
      "This observational study has a %scase-crossover design, which is a case-only approach that uses each case ",
      "as its own control. Thus, this design could effectively control for confounders that are time invariant or ",
      "exhibit stability within a short period, such as comorbid, demographic, and behavioural risk factors. In ",
      "the case-crossover design, each participant acts as their own control. This approach inherently eliminates ",
      "confounding factors that remain constant among individuals. However, one must be cautious about bias ",
      "arising from temporal changes in disease severity."),
      if (identical(res$referent, "time-stratified")) "time-stratified " else ""),
    "")

  window_para <- if (res$design %in% c("sccs", "sccs-modified")) {
    sprintf(paste0(
      "We divided patient time into %d discrete windows: %s; and the reference period (the person time that ",
      "falls outside of the %d other categories).%s"),
      nrow(w), paste(tolower(risk_w$label), collapse = "; "), nrow(w) - 1,
      if (!is.null(cfg$pre)) sprintf(paste0(
        " A risk window of %g days before exposure was added to account for the possibility that the event may ",
        "affect the likelihood of exposure, which in turn may introduce bias into the risk estimate during the ",
        "exposure period."), abs(cfg$pre[1]) - abs(cfg$pre[2]) + 1) else "")
  } else if (identical(res$design, "scri")) {
    sprintf(paste0(
      "The risk interval was defined as days %g to %g after %s, while the control interval was defined as days ",
      "%g to %g after %s, with day 0 defined as the day of %s.%s%s"),
      cfg$risk[1], cfg$risk[2], exp_l, cfg$control[1], cfg$control[2], exp_l, exp_l,
      if (!is.null(cfg$washout)) sprintf(paste0(
        " Additionally, we implemented a %g-day washout interval between the risk and control intervals to ",
        "address the possibility that events occurring beyond the predefined risk interval might be influenced ",
        "by prior exposure."), cfg$washout[2] - cfg$washout[1] + 1) else "",
      if (identical(cfg$day0, "exclude")) sprintf(
        " We excluded outcomes that occurred on the day of %s to account for the possibility of reverse causation.",
        exp_l) else "")
  } else {
    if (identical(res$referent, "time-stratified")) {
      sprintf(paste0(
        "The day of %s onset was defined as the case day. For every case day, the matching process ensued, ",
        "encompassing control days characterised by identical attributes of the same %s, thereby controlling for ",
        "long-term variations, seasonality and weekly rhythms."),
        out_l, paste(res$strata_dims, collapse = ", "))
    } else {
      sprintf(paste0(
        "The control day was defined as %g days prior to the case day. This interval was selected to capture the ",
        "acute nature of the association while minimising confounding from acute health deteriorations unrelated ",
        "to %s. This interval also controls for confounding by seasonality and day of the week."),
        res$referent_offset, exp_l)
    }
  }

  # W-9 / V-6 are about how the SCCS and SCRI routes treat the DAY OF EXPOSURE.
  # The case-crossover route never performs a day-0 exclusion -- that code lives
  # in the sccs_route branch of the runner -- so it must not claim one. A drafted
  # Methods sentence describes what the run did; nothing else earns a sentence.
  day0_para <- if (!res$design %in% c("sccs", "sccs-modified", "scri")) {
    ""
  } else if (identical(cfg$day0, "exclude")) {
    # SCRI already states this inside its own window paragraph (A05 verbatim),
    # so only the SCCS family adds it here
    if (identical(res$design, "scri")) "" else sprintf(paste0(
      "Individuals whose event occurred on the day of %s were excluded to avoid outcome misclassification, ",
      "because such events might be attributed to factors before exposure and could be incorrectly assigned to ",
      "the risk period."), exp_l)
  } else if (identical(cfg$day0, "separate")) {
    "The day of exposure was analysed as a separate interval rather than pooled with the risk window."
  } else if (identical(cfg$day0, "include")) {
    sprintf("Day 0 (the day of %s) was included in the risk interval.", exp_l)
  } else ""

  analysis_para <- switch(res$design,
    `case-crossover` = sprintf(paste0(
      "The association between %s and %s was analysed through the application of %s. %s A two sided significance ",
      "level of %g%% was used in all statistical analyses. Analyses were conducted in R version %s."),
      exp_l, out_l,
      if (identical(res$cc_engine, "clogit")) "a conditional logistic regression model"
      else "a conditional Poisson regression model",
      # Defect C4: say how matched sets were formed and how repeated case
      # events of one person were handled.
      if (identical(res$cc_engine, "clogit"))
        paste0("Each case event formed its own matched set with its referent days.",
               if (isTRUE(res$cc_repeated_ids))
                 sprintf(paste0(" Because some of the %d individuals contributed more than one case event, ",
                                "standard errors were clustered on the individual (robust sandwich variance)."),
                         as.integer(res$cc_n_persons)) else "")
      else if (!is.null(res$overdispersion))
        sprintf(paste0("We tested for overdispersion in the outcome by running a quasi-Poisson model (dispersion ",
                       "parameter %.2f)%s"), res$overdispersion$dispersion,
                if (isTRUE(res$overdispersion$overdispersed))
                  ", and retained the overdispersed specification for inference."
                else ", detected none, and thus proceeded with a traditional Poisson model.")
      else "",
      100 * res$alpha, getRversion()),
    sprintf(paste0(
      "The association between %s and %s was calculated by comparing the incidence of %s during the different ",
      "risk periods with that during the reference period. Adjusted %s and the corresponding %ss were estimated ",
      "using conditional Poisson regression, adjusted for %s. A two sided significance level of %g%% was used in ",
      "all statistical analyses. Analyses were conducted in R version %s."),
      exp_l, out_l, out_l,
      if (identical(eff, "RI")) "relative incidences" else "incidence rate ratios",
      ci_lab, res$time_adjust_phrase, 100 * res$alpha, getRversion()))

  assum_para <- sc_draft_assumptions(res)

  strobe <- if (isTRUE(res$strobe)) paste0(
    "This study followed the Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) ",
    "reporting guideline.") else ""

  ref_dir <- sprintf("The reference period was %s.", res$reference_direction)

  paste(c("## Methods (draft)", "",
          "### Study design", "", design_para, "",
          "### Exposure and risk windows", "", window_para,
          if (nzchar(day0_para)) c("", day0_para) else NULL,
          "", ref_dir, "",
          "### Statistical analysis", "", analysis_para, "",
          "### Assumptions", "", assum_para,
          if (nzchar(strobe)) c("", "### Reporting", "", strobe) else NULL),
        collapse = "\n")
}

#' PACK W-8: four assumption paragraphs, chosen by what the run actually did.
#' The methodological labels A1-A4 come from PACK C-7.1 (the SCCS monograph,
#' open access); the wording comes from the exemplars.
sc_draft_assumptions <- function(res) {
  exp_l <- res$exposure_label; out_l <- res$outcome_label
  if (identical(res$design, "case-crossover")) {
    return(sprintf(paste0(
      "The case-crossover design assumes that exposure is exchangeable over time within an individual, that the ",
      "exposure is transient and the outcome acute, and that the control periods are unrelated to %s. ",
      "%s"), out_l,
      if (identical(res$referent, "time-stratified"))
        paste0("Time-stratified referent selection was used, which conditions on the stratum rather than sampling ",
               "referents, and therefore does not require exposure to be free of long-term or seasonal trend.")
      else paste0("A fixed-offset referent was used; it controls seasonality and day of the week but does not ",
                  "remove drift within the interval between the case day and the control day.")))
  }
  if (identical(res$design, "sccs-modified")) {
    return(sprintf(paste0(
      "With %s as the event of interest, the key assumptions of a standard self-controlled case series are ",
      "violated, as %s precludes subsequent exposures and observation periods (assumptions A2 and A3). The ",
      "modified model estimates parameters by iteratively reweighting observations to align with a counterfactual ",
      "scenario in which no exposures can occur after the event, so that the end of the observation period is ",
      "independent of events."), out_l, out_l))
  }
  # W-3 / W-8: A05 calls its own design the self-controlled risk interval design
  # throughout. A1-A4 come from the SCCS monograph, but the paragraph has to keep
  # calling the design by the name the rest of the draft uses.
  base <- if (identical(res$design, "scri")) paste0(
    "The self-controlled risk interval design inherits the four assumptions of the self-controlled case series ",
    "family: that events arise independently within an individual or, if non-recurrent, are uncommon (A1); that ",
    "the occurrence of an event does not influence the subsequent period of observation (A2); that the ",
    "occurrence of an event does not influence subsequent exposures (A3); and that exposures do not influence ",
    "the ascertainment of events (A4).")
  else paste0(
    "The self-controlled case series design rests on four assumptions: that events arise independently within an ",
    "individual or, if non-recurrent, are uncommon (A1); that the occurrence of an event does not influence the ",
    "subsequent period of observation (A2); that the occurrence of an event does not influence subsequent ",
    "exposures (A3); and that exposures do not influence the ascertainment of events (A4).")
  handling <- if (!is.null(res$config$pre)) {
    sprintf(paste0(
      " A key assumption is that the exposure and the event are independent, which is violated if %s is deferred ",
      "after an event until recovery (short-term event dependence), or if subsequent exposures are ",
      "contraindicated after an event (long-term event dependence). The model accounted for short-term ",
      "dependence through a pre-exposure period of %g days."),
      exp_l, abs(res$config$pre[1]) - abs(res$config$pre[2]) + 1)
  } else if (identical(res$event_dependent, "exposure")) {
    " Assumption A3 does not hold because the event contraindicates subsequent exposure; the model was therefore corrected for event-dependent exposure."
  } else if (identical(res$event_dependent, "observation")) {
    " Assumption A2 does not hold because the event itself raises short-term mortality; the model was therefore corrected for an event-dependent observation period."
  } else {
    " No correction for event-dependent exposure or an event-dependent observation period was applied; if either assumption is doubtful in this setting, the corresponding corrected model should be fitted as a sensitivity analysis."
  }
  paste0(base, handling)
}

sc_draft_results <- function(res, fmt) {
  eff <- res$effect_label
  ci_lab <- sc_ci_label(res$alpha)
  rows <- res$main_table
  out_l <- res$outcome_label; exp_l <- res$exposure_label
  risk_rows <- rows[rows$role != "reference", , drop = FALSE]
  ref_row <- rows[rows$role == "reference", , drop = FALSE]

  if (identical(res$design, "case-crossover")) {
    # The first row of the main table is the exposure; every row after it is an
    # adjustment term. Only the exposure row may be described as the association.
    e1 <- risk_rows$estimate[1]; l1 <- risk_rows$ci_low[1]; h1 <- risk_rows$ci_high[1]
    spans_null <- is.finite(l1) && is.finite(h1) && l1 <= 1 && h1 >= 1
    # W-12, A04 verbatim order: window, then measure and value, then interval.
    # "evident" is a statement about the interval, not about the point estimate.
    lead_head <- sprintf(paste0(
      "A total of %s case %s were included. The association between %s and %s was %sevident at the concurrent ",
      "period of exposure (%s, %s; %s, %s)"),
      sc_fmt_count(res$n_cases, fmt$thousands),
      if (identical(res$cc_data_form, "aggregate")) "periods" else "days",
      exp_l, out_l, if (spans_null) "not " else "",
      eff, sc_fmt_num(e1, 2, fmt$thousands), ci_lab,
      .sc_ci_bare(l1, h1, fmt$ci_sep, 2, fmt$thousands))
    # A04's attenuation clause exists only when a distributed lag model was
    # fitted, and it is read off the lag table. Reading it off the last row of
    # the main table quotes a covariate coefficient and calls it a lag estimate.
    tail_clause <- if (!is.null(res$lag_rows) && nrow(res$lag_rows) > 1) {
      lr <- res$lag_rows[nrow(res$lag_rows), , drop = FALSE]
      sprintf(", attenuated over time, and at the longest lag examined (lag %g) reached %s %s.",
              lr$lag[1], sc_fmt_num(lr$estimate[1], 2, fmt$thousands),
              sc_fmt_ci(lr$ci_low[1], lr$ci_high[1], fmt$ci_sep, 2, fmt$thousands))
    } else ", which was the prespecified primary contrast."
    lead <- paste0(lead_head, tail_clause)
    # The templates below supply their own article; a generic fallback label of
    # "the outcome" would otherwise print "the the outcome rate".
    out_l <- sub("^the ", "", out_l)
    pct <- 100 * (e1 - 1)
    pct_lo <- 100 * (l1 - 1); pct_hi <- 100 * (h1 - 1)
    absol <- if (spans_null) {
      sprintf(paste0(
        "On the scale readers use to weigh the size of the effect, a null result was shown for the change in ",
        "the %s rate on exposed days compared with unexposed days (%s%%; %s: %s%%, %s%%)."),
        out_l, sc_fmt_num(pct, 2, fmt$thousands), ci_lab,
        sc_fmt_num(pct_lo, 2, fmt$thousands), sc_fmt_num(pct_hi, 2, fmt$thousands))
    } else {
      sprintf(paste0(
        "On the scale readers use to weigh the size of the effect, the %s rate was, on average, %s%% (%s: %s%%, ",
        "%s%%) %s on exposed days compared with unexposed days."),
        out_l, sc_fmt_num(abs(pct), 2, fmt$thousands), ci_lab,
        sc_fmt_num(pct_lo, 2, fmt$thousands), sc_fmt_num(pct_hi, 2, fmt$thousands),
        if (pct >= 0) "higher" else "lower")
    }
    body <- c(lead, "", absol)
  } else {
    counts <- paste(sprintf("%s occurred in the %s",
                            sc_fmt_count(risk_rows$n_events, fmt$thousands),
                            tolower(risk_rows$label)), collapse = ", ")
    lead <- sprintf(paste0("Of the %s individuals included in the analysis, %s events of %s were recorded. ",
                           "%s, and %s took place in the reference period."),
                    sc_fmt_count(res$n_cases, fmt$thousands),
                    sc_fmt_count(sum(rows$n_events, na.rm = TRUE), fmt$thousands),
                    tolower(out_l),
                    paste0(toupper(substring(counts, 1, 1)), substring(counts, 2)),
                    if (nrow(ref_row)) sc_fmt_count(ref_row$n_events, fmt$thousands) else "0")
    rates <- sprintf("The incidence rate of %s per 100 person years was %s.", tolower(out_l),
                     paste(sprintf("%s %s in the %s",
                                   sc_fmt_num(rows$rate, 2, fmt$thousands),
                                   sc_fmt_ci(rows$rate_low, rows$rate_high, fmt$ci_sep, 2, fmt$thousands),
                                   tolower(rows$label)), collapse = ", "))
    ests <- character(0)
    for (i in seq_len(nrow(risk_rows))) {
      if (!is.finite(risk_rows$estimate[i])) {
        ests <- c(ests, sprintf("No estimate is given for the %s because it contained fewer than %d events.",
                                tolower(risk_rows$label[i]), SC_MIN_EVENTS))
        next
      }
      lo_i <- risk_rows$ci_low[i]; hi_i <- risk_rows$ci_high[i]
      if (is.finite(lo_i) && is.finite(hi_i) && lo_i <= 1 && hi_i >= 1) {
        # W-12, A05 verbatim: an interval that contains 1 is a null result and
        # has its own sentence. Writing "increased" off a point estimate the
        # interval does not support is the direction word doing work the data
        # has not done.
        ests <- c(ests, sprintf("A null result was shown for the %s (%s, %s; %s, %s).",
                                tolower(risk_rows$label[i]), eff,
                                sc_fmt_num(risk_rows$estimate[i], 2, fmt$thousands), ci_lab,
                                .sc_ci_bare(lo_i, hi_i, fmt$ci_sep, 2, fmt$thousands)))
        next
      }
      dir <- if (risk_rows$estimate[i] >= 1) "increased" else "decreased"
      ests <- c(ests, sprintf("Risk of %s was %s during the %s (adjusted %s %s) when compared with the reference period.",
                              tolower(out_l), dir, tolower(risk_rows$label[i]), eff,
                              sc_fmt_est_ci(risk_rows$estimate[i], risk_rows$ci_low[i],
                                            risk_rows$ci_high[i], fmt$ci_sep, 2, fmt$thousands)))
    }
    body <- c(lead, "", rates, "", paste(ests, collapse = " "))
  }

  em <- ""
  if (!is.null(res$effect_modification) && !is.null(res$effect_modification$ror)) {
    r <- res$effect_modification$ror
    ror_ci <- .sc_ci_bare(r$ci_low, r$ci_high, fmt$ci_sep, 2, fmt$thousands)
    emod <- res$effect_modification
    cc_route <- identical(res$design, "case-crossover")
    spans <- is.finite(r$ci_low) && is.finite(r$ci_high) && r$ci_low <= 1 && r$ci_high >= 1
    dir_w <- if (r$estimate >= 1) "higher" else "lower"
    est_txt <- sc_fmt_num(r$estimate, 2, fmt$thousands)
    if (cc_route) {
      # A11 verbatim shape, with A05's null-result sentence when the interval
      # spans 1 rather than a direction word the interval does not support
      em <- if (spans) sprintf(paste0(
        "A null result was shown for effect modification by %s: compared with %s, those in the %s stratum ",
        "showed no difference in the relative odds of %s on exposed days (ROR, %s; %s, %s)."),
        emod$modifier_label %||% "the modifier", emod$reference_label, emod$contrast_label,
        out_l, est_txt, ci_lab, ror_ci)
      else sprintf(paste0(
        "Compared with %s, those in the %s stratum were associated with significantly %s relative odds of %s ",
        "on exposed days (ROR, %s; %s, %s)."),
        emod$reference_label, emod$contrast_label, dir_w, out_l, est_txt, ci_lab, ror_ci)
    } else {
      # V-2: an ROR is a ratio of odds ratios. On SCCS and SCRI the interaction
      # term is a ratio of incidence rate ratios, and it is named as such.
      eff_long <- sc_effect_long(eff) %||% eff
      wlab <- emod$ror_window_label
      where <- if (!is.null(wlab)) sprintf(" during the %s", tolower(wlab)) else ""
      em <- if (spans) sprintf(paste0(
        "A null result was shown for effect modification by %s: the %s for %s%s did not differ between %s ",
        "and %s (relative %s, %s; %s, %s)."),
        emod$modifier_label %||% "the modifier", eff_long, tolower(out_l), where,
        emod$reference_label, emod$contrast_label, eff, est_txt, ci_lab, ror_ci)
      else sprintf(paste0(
        "Compared with %s, the %s stratum had a significantly %s %s for %s%s (relative %s, %s; %s, %s)."),
        emod$reference_label, emod$contrast_label, dir_w, eff_long, tolower(out_l), where,
        eff, est_txt, ci_lab, ror_ci)
    }
    if (!is.null(res$effect_modification$z_test)) {
      zt <- res$effect_modification$z_test
      em <- paste0(em, sprintf(
        " The z test comparing the two stratum-specific estimates on the log scale gives P = %s.",
        sc_fmt_p(zt$p_value, fmt$p_style)))
    }
  }

  ar <- ""
  if (!is.null(res$attributable) && nrow(res$attributable)) {
    a <- res$attributable[1, ]
    ar <- sprintf(paste0(
      "Attributable cases in the risk interval were estimated from the attributable fraction AF = (%s - 1)/%s = ",
      "%s multiplied by the number of cases in that interval, giving %s attributable cases and an attributable ",
      "risk of %s per million exposures."),
      eff, eff, sc_fmt_num(a$attributable_fraction, 2, fmt$thousands),
      sc_fmt_num(a$attributable_cases, 1, fmt$thousands),
      sc_fmt_num(a$attributable_risk, 2, fmt$thousands))
  }

  paste(c("## Results (draft)", "", body,
          if (nzchar(em)) c("", em) else NULL,
          if (nzchar(ar)) c("", ar) else NULL), collapse = "\n")
}

#' PACK W-14 and W-15: the strengths sentence and the six limitations that
#' belong to a self-controlled design specifically. The week-of-trend objection
#' (PACK C-8) is offered only when the run used a time-stratified referent, and
#' is labelled as the preprint-level, non-consensus argument it is.
sc_draft_limitations <- function(res) {
  out_l <- res$outcome_label; exp_l <- res$exposure_label
  strengths <- switch(res$design,
    `case-crossover` = paste0(
      "The study used a self-controlled design that inherently eliminates time-invariant confounding. ",
      "Characteristics such as sex, race or geographic location do not differ between an individual's case day ",
      "and self-matched control day, and therefore cannot bias the exposure-outcome association."),
    scri = paste0(
      "The risk interval design, focusing solely on exposed individuals, reduces bias from unmeasured ",
      "differences that may exist between exposed and unexposed individuals, a limitation of the cohort design."),
    paste0(
      "The nature of the self-controlled case series design allowed for controlling for time invariant ",
      "confounders by comparisons within individuals. Time varying confounders were also adjusted in the ",
      "conditional Poisson regression models."))

  lims <- c(
    sprintf(paste0(
      "While the self-controlled analysis inherently eliminated time constant confounders, and we further ",
      "included certain time varying confounders in the regression models for adjustment, it is important to ",
      "acknowledge the potential for residual confounding owing to time varying indications for %s."), exp_l),
    # W-15 item 2 (A03) is written for a run whose rate FELL after exposure.
    # V-14 makes the healthy-user prompt conditional, so when this run's primary
    # risk window is raised the sentence is put in the conditional rather than
    # asserting the opposite of the table beside it.
    sprintf(paste0(
      "%s %s rate shortly after %s can be partly attributed to a time-varying healthy user effect, such ",
      "as the tendency for exposures to be administered during periods without illness. This unmeasured ",
      "time-varying confounding is not fully addressed in self-controlled designs and point estimates should ",
      "therefore be interpreted with some caution."),
      if (isTRUE(.sc_primary_below_one(res))) "The lower" else "Any lowering of the",
      tolower(out_l), exp_l),
    paste0(
      "The self-controlled design involves only exposed cases, which might underestimate risk due to potential ",
      "selection bias from including only individuals eligible for exposure, and limits what can be said about ",
      "the wider population."),
    paste0(
      "We attempted to set plausible lengths of the risk, washout and control intervals by considering ",
      "physiological mechanisms, but these operational definitions may have led to outcome misclassification."),
    sprintf(paste0(
      "These results may reflect that individuals could have been more likely to seek health care after %s. An ",
      "increased tendency to seek health care would increase the likelihood of being registered with %s after ",
      "exposure compared with before exposure."), exp_l, tolower(out_l)),
    paste0(
      "We applied a within-individual design, so the individual baseline risk should not affect our results and ",
      "conclusion; this would only affect statistical power rather than the interpretation of the result."))

  optional <- character(0)
  if (identical(res$design, "case-crossover") && identical(res$referent, "time-stratified")) {
    optional <- c(optional, paste0(
      "OPTIONAL (include only if the reviewer or the target journal expects it): it has been argued that a ",
      "time-stratified referent scheme controls the year and month trend but not the within-week trend, leaving ",
      "residual weekly trend as a source of overlap bias. This argument is a preprint-level position rather than ",
      "a consensus, and the simulation evidence favouring the time-stratified scheme is the reason it is the ",
      "default here."))
  }
  if (identical(res$design, "sccs") && is.null(res$config$pre)) {
    optional <- c(optional, paste0(
      "OPTIONAL: no pre-exposure window was fitted, so short-term event-dependent exposure was not assessed. ",
      "If the event could plausibly defer or contraindicate the exposure, state this as a limitation."))
  }

  paste(c("## Strengths and limitations (draft)", "", "### Strengths", "", strengths, "",
          "### Limitations", "",
          paste(sprintf("%d. %s", seq_along(lims), lims), collapse = "\n\n"),
          if (length(optional)) c("", "### Optional limitations", "",
                                  paste(optional, collapse = "\n\n")) else NULL),
        collapse = "\n")
}

#' PACK F-7 fixes the order of the default figure set: design schematic,
#' selection flow, main forest, subgroup forest, then the lag pair. The numbers
#' are assigned in that order so no two legends can claim the same figure.
sc_draft_legends <- function(res, figs) {
  exp_l <- res$exposure_label; out_l <- res$outcome_label
  eff <- res$effect_label; ci_lab <- sc_ci_label(res$alpha)
  L <- character(0)
  fig_no <- function() length(L) + 1L
  if ("design" %in% names(figs)) {
    L <- c(L, sprintf(paste0(
      "**Figure %d.** %s study design. Illustration of the study design and timeline for a single hypothetical ",
      "participant. Risk-related windows are drawn above the time axis and the reference period below it. ",
      "*Event can happen at any time throughout the observation period."),
      fig_no(),
      switch(res$design, sccs = "Self-controlled case series",
             `sccs-modified` = "Modified self-controlled case series",
             scri = "Self-controlled risk interval", "Case-crossover")))
  }
  if ("selection" %in% names(figs)) {
    L <- c(L, sprintf(paste0(
      "**Figure %d.** Flow diagram of the %s that entered the analysis, with the number removed at each ",
      "prespecified exclusion step."), fig_no(),
      if (identical(res$cc_data_form, "aggregate")) "unit-periods" else "study participants"))
  }
  if ("forest" %in% names(figs)) {
    # V-2: the aggregated case-crossover measure IS a rate ratio; expanding it
    # into "incidence rate ratio" renames the quantity. A label that is already
    # spelled out gets no abbreviation line at all.
    long <- sc_effect_long(eff)
    abbr <- if (is.null(long)) "CI = confidence interval."
    else sprintf("%s = %s; CI = confidence interval.", eff, long)
    L <- c(L, sprintf(paste0(
      "**Figure %d.** Forest plot summarising the adjusted %ss for %s associated with %s, by risk window. ",
      "%s Estimates are shown with %ss on a logarithmic scale; the vertical reference line is at 1."),
      fig_no(), eff, out_l, exp_l, abbr, ci_lab))
  }
  if ("subgroup_forest" %in% names(figs)) {
    em <- res$effect_modification
    L <- c(L, sprintf(paste0(
      "**Figure %d.** Subgroup analysis of %s associated with %s, by %s. Each stratum carries its own complete ",
      "set of risk windows. The relative %s comes from the exposure-by-%s interaction term, not from dividing ",
      "one stratum estimate by the other. NA indicates not available (the model did not converge, or the ",
      "stratum contained too few outcomes)."),
      fig_no(), out_l, exp_l,
      tolower(em$modifier_label %||% "the modifier"),
      if (identical(res$design, "case-crossover")) "odds ratio" else "incidence rate ratio",
      tolower(em$modifier_label %||% "modifier")))
  }
  if ("lag" %in% names(figs)) {
    L <- c(L, sprintf(paste0(
      "**Figure %d.** Lag pattern for the association between %s and %s. Points indicate the %s; bars, %ss."),
      fig_no(), exp_l, out_l, eff, ci_lab))
  }
  if ("exposure_response" %in% names(figs)) {
    L <- c(L, sprintf(paste0(
      "**Figure %d.** Exposure-response curve for the association between %s and %s accumulated over the lag ",
      "period. The curved line indicates the cumulative %s; the shaded area, the %s. The vertical dashed line ",
      "marks the reference exposure."), fig_no(), exp_l, out_l, eff, ci_lab))
  }
  paste(c("## Figure legends (draft)", "", paste(L, collapse = "\n\n")), collapse = "\n")
}

sc_draft_abstract_lines <- function(res) {
  design_line <- switch(res$design,
    sccs = "A population based self-controlled case series study.",
    `sccs-modified` = "A population based modified self-controlled case series study.",
    scri = "A population based study using a self-controlled risk interval design.",
    `case-crossover` = sprintf("This %scase-crossover study was conducted using the study data source.",
                               if (identical(res$referent, "time-stratified")) "time-stratified " else ""))
  measures <- if (identical(res$design, "case-crossover")) {
    sprintf(paste0(
      "Associations between %s and %s were analysed using %s. %s"),
      res$exposure_label, res$outcome_label,
      if (identical(res$cc_engine, "clogit")) "conditional logistic regression"
      else "conditional Poisson regression",
      if (isTRUE(res$dlnm)) "The distributed lag non-linear model was used to describe the lag structure." else "")
  } else {
    sprintf(paste0(
      "Crude incidence rates of %s in the different risk periods and the reference period were calculated. ",
      "Conditional Poisson regression derived the %s and %ss to evaluate the risk of %s in the different risk ",
      "periods, compared with the reference period for each individual."),
      res$outcome_label,
      if (identical(res$effect_label, "RI")) "relative incidence" else "incidence rate ratio",
      sc_ci_label(res$alpha), res$outcome_label)
  }
  paste(c("## Abstract fragments (draft)", "",
          "**Design.** ", design_line, "",
          "**Main outcome measures.** ", measures), collapse = "\n")
}

sc_draft_table_shells <- function(res) {
  eff <- res$effect_label; ci_lab <- sc_ci_label(res$alpha)
  shells <- if (res$design %in% c("sccs", "sccs-modified", "scri")) c(
    sprintf(paste0("**Table 1.** Results from the main study analyses, summarising the adjusted %ss for {outcome} ",
                   "associated with {exposure}, by risk window."), eff),
    sprintf(paste0("Columns: Results | No. of events | Patient years | Crude incidence per 100 person years (%s) ",
                   "| Adjusted %s (%s) | P value."), ci_lab, eff, ci_lab),
    "Footnote: the reference row carries 1.00 and no P value; every window row gives both events and person time.")
  else c(
    "**Table 1.** Summary of the associations between {outcome} and {exposure}.",
    sprintf("Columns: Characteristic | Case, No. (%%) | Control, No. (%%) | %s (%s) | P value.", eff, ci_lab),
    "Footnote: case days and control days each carry their own exposure counts.")
  paste(c("## Table shells (draft)", "", paste(shells, collapse = "\n\n")), collapse = "\n")
}
