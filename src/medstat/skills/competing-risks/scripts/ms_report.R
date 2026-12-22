# ms_report.R -- render layer for the multistate engine: the four tables
# (T-1..T-4), the five figures (F-1/F-2/F-4/F-5/F-6), the drafted Methods and
# Results, and the G-1..G-10 guard report. ASCII only on purpose
# (_shared/docs/CONVENTIONS.md rule 2).
#
# Sourced ONLY from run_cmprsk.R's --multistate branch, after cr_core.R and
# ms_core.R. Every table skeleton, wording rule and figure convention below
# carries its source in acceptance/exemplars/multistate/PACK.md; the section
# references in the comments (T-1, F-2, V-6, G-4, ...) are that document's.

# =========================================================================
# T-1 -- transition counts
# =========================================================================

# PACK T-1 skeleton: destination columns, then "No event (censored)", then
# "Total entering"; cells are "n (row %)" of the number entering that state.
# Row identity sum(destinations) + censored = total entering is asserted
# before rendering (G-9).
ms_table_transitions <- function(tc, states, state_labels = NULL) {
  disp <- apply_var_labels(states, state_labels)
  if (tc$kind == "panel") {
    df <- data.frame(`From:` = sprintf("From: %s", disp), check.names = FALSE, stringsAsFactors = FALSE)
    for (j in seq_along(states)) {
      df[[sprintf("To: %s", disp[j])]] <- vapply(seq_along(states), function(i)
        ms_fmt_n_pct(tc$counts[i, j], tc$total[i]), character(1))
    }
    df[["Total observation pairs"]] <- ms_fmt_count(tc$total)
    return(df)
  }
  df <- data.frame(`From:` = sprintf("From: %s", disp), check.names = FALSE, stringsAsFactors = FALSE)
  for (j in seq_along(states)) {
    df[[sprintf("To: %s", disp[j])]] <- vapply(seq_along(states), function(i) {
      if (i == j) "--" else ms_fmt_n_pct(tc$counts[i, j], tc$total[i])
    }, character(1))
  }
  df[["No event (censored)"]] <- vapply(seq_along(states), function(i)
    ms_fmt_n_pct(tc$censored[i], tc$total[i]), character(1))
  df[["Total entering"]] <- ms_fmt_count(tc$total)
  df
}

ms_transitions_footnote <- function(tc, msd, excluded, exclude_reason, state_labels = NULL) {
  f <- character(0)
  if (tc$kind == "panel") {
    f <- c(f, paste("Cells are counts of consecutive observation pairs (an observation in the row state",
                    "followed by the next observation of the same participant); percentages are row",
                    "percentages. The diagonal counts pairs with no change of state between visits."))
    f <- c(f, sprintf("%s participants contributed %s observation pairs.",
                      ms_fmt_count(tc$n_subjects), ms_fmt_count(tc$n_pairs)))
  } else {
    f <- c(f, paste("Percentages are row percentages of the number of individuals entering that state.",
                    "Each row satisfies sum(destinations) + no event = total entering. For an absorbing",
                    "state the No event column counts everyone who entered it, since it cannot be left."))
    f <- c(f, sprintf("%s participants contributed %s observation intervals and %s observed transitions.",
                      ms_fmt_count(tc$n_subjects), ms_fmt_count(tc$n_observations),
                      ms_fmt_count(tc$n_transitions)))
  }
  if (!is.null(excluded)) {
    lab <- apply_var_labels(excluded$from, state_labels)
    lab2 <- apply_var_labels(excluded$to, state_labels)
    f <- c(f, sprintf("Transitions %s were observed but were not permitted in the model%s.",
                      paste(sprintf("%s to %s (n = %s)", lab, lab2, ms_fmt_count(excluded$n)), collapse = ", "),
                      if (!is.null(exclude_reason) && nzchar(exclude_reason)) paste(", because", exclude_reason) else ""))
  }
  f
}

# =========================================================================
# T-2 -- transition-specific hazard ratios (wide: covariates as rows,
#        transitions as columns, grouped by origin state)
# =========================================================================

# PACK T-2's verbatim points, all reproduced here:
#   - transitions are COLUMNS, grouped by origin state under a TWO-LEVEL
#     header: an upper row of "Transition from {origin} to:" spanning cells and
#     a lower row of destination names. PACK T-2's skeleton writes the span in
#     MultiMarkdown's own `|||` form, which ms_render_hr_md() below emits
#     literally -- the earlier flattened "From X to Y" header plus a footnote
#     sentence was a paraphrase of a verbatim requirement (R-9);
#   - the reference category is written out in full as "Reference", never
#     "1.00 (ref)";
#   - a continuous covariate gets its own row named "{Var} (per {unit})";
#   - the footnote carries three mandatory sentences.
ms_table_hr_wide <- function(hr, msd, covars, subj_cov, term_labels = NULL, state_labels = NULL,
                             ci_sep = "dash") {
  if (!nrow(hr)) return(NULL)
  ord <- ms_transition_order(msd)
  cols <- ord$label
  head_disp <- sprintf("From %s to %s", apply_var_labels(ord$from, state_labels),
                       apply_var_labels(ord$to, state_labels))
  rows <- list()
  add_row <- function(term, cells) rows[[length(rows) + 1]] <<- c(list(Term = term), cells)
  empty <- stats::setNames(as.list(rep("", length(cols))), head_disp)
  for (cv in covars) {
    x <- if (!is.null(subj_cov) && cv %in% names(subj_cov)) subj_cov[[cv]] else NULL
    lab <- apply_var_labels(cv, term_labels)
    is_fac <- !is.null(x) && (is.factor(x) || is.character(x) || is.logical(x))
    sub <- hr[hr$covariate == cv, , drop = FALSE]
    if (!nrow(sub)) next
    if (!is_fac) {
      add_row(sprintf("**%s (per 1 unit)**", lab), ms_hr_cells(sub, ord, head_disp, ci_sep))
      next
    }
    add_row(sprintf("**%s**", lab), empty)
    levs <- levels(factor(x))
    ref <- levs[1]
    add_row(ref, stats::setNames(as.list(rep("Reference", length(cols))), head_disp))
    for (lv in levs[-1]) {
      # The engines name a factor level's coefficient after make.names() has
      # been applied to "<covariate><level>" ("age>40" -> "age.40",
      # "drmatchNo gender mismatch" -> "drmatchNo.gender.mismatch"), so a
      # literal level-string comparison silently matches nothing and prints a
      # table of dashes. Compare the sanitised forms.
      s2 <- sub[sub$level == lv | make.names(paste0(cv, lv)) == paste0(cv, sub$level), , drop = FALSE]
      if (!nrow(s2)) s2 <- sub[grepl(lv, sub$level, fixed = TRUE), , drop = FALSE]
      add_row(lv, ms_hr_cells(s2, ord, head_disp, ci_sep))
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind.data.frame, c(lapply(rows, function(r) as.data.frame(r, check.names = FALSE,
                                                                            stringsAsFactors = FALSE)),
                                     list(stringsAsFactors = FALSE, make.row.names = FALSE)))
  # Carried to the renderer so it can rebuild the two-level header (R-9).
  attr(out, "ms_origin") <- apply_var_labels(ord$from, state_labels)
  attr(out, "ms_dest") <- apply_var_labels(ord$to, state_labels)
  out
}

ms_hr_cells <- function(sub, ord, head_disp, ci_sep) {
  vals <- vapply(seq_len(nrow(ord)), function(i) {
    h <- sub[sub$from == ord$from[i] & sub$to == ord$to[i], , drop = FALSE]
    if (!nrow(h)) return("--")
    # degrade = "dash": a transition whose Cox fit did not converge comes back
    # as estimate 1.4e-07 with ci_low 0 and ci_high Inf. The old fallback
    # printed the point estimate alone -- "0.000" -- which reads as the most
    # precise cell in the table when it is the least trustworthy one (R-3).
    ms_fmt_ci(h$estimate[1], h$ci_low[1], h$ci_high[1], ci_sep, degrade = "dash")
  }, character(1))
  stats::setNames(as.list(vals), head_disp)
}

# ms_render_hr_md(): T-2's own renderer. _shared/render_md.R's render_md_table()
# lays out a single header row by design (it takes any data.frame and knows
# nothing about column groups), so the two-level header lives here rather than
# by widening the shared renderer for one caller. Everything else -- the bolded
# title line, the two-space footnote suffix, enc2utf8/useBytes writing -- is
# kept identical to render_md_table() so the two files' output cannot drift.
ms_render_hr_md <- function(df, origin, dest, title = NULL, footnote = NULL, na_string = "--",
                            path = NULL) {
  term_col <- names(df)[1]
  cells <- lapply(df, function(col) {
    v <- if (is.character(col)) col else as.character(col)
    v <- ifelse(is.na(v), na_string, v)
    gsub("|", "\\|", v, fixed = TRUE)
  })
  # Upper header row: one "Transition from {origin} to:" per run of columns
  # sharing an origin, spanning that run with MultiMarkdown's extra pipes.
  runs <- rle(as.character(origin))
  top <- sprintf("| %s |", term_col)
  for (k in seq_along(runs$values)) {
    top <- paste0(top, sprintf(" Transition from %s to: ", runs$values[k]),
                  paste(rep("|", runs$lengths[k]), collapse = ""))
  }
  low <- paste0("| ", paste(c("", dest), collapse = " | "), " |")
  sep <- paste0("|", paste(rep(" --- ", ncol(df)), collapse = "|"), "|")
  rows <- if (nrow(df) == 0) character(0) else vapply(seq_len(nrow(df)), function(i) {
    paste0("| ", paste(vapply(cells, `[`, character(1), i), collapse = " | "), " |")
  }, character(1))
  out <- character(0)
  if (!is.null(title)) out <- c(out, paste0("**", title, "**"), "")
  out <- c(out, top, low, sep, rows)
  if (!is.null(footnote) && length(footnote)) out <- c(out, "", paste0(footnote, "  "))
  if (!is.null(path)) writeLines(enc2utf8(out), path, useBytes = TRUE)
  invisible(out)
}

ms_transition_order <- function(msd) {
  out <- list()
  for (i in seq_len(nrow(msd$tmat))) for (j in seq_len(ncol(msd$tmat))) {
    if (!is.na(msd$tmat[i, j])) out[[length(out) + 1]] <- data.frame(
      k = msd$tmat[i, j], from = msd$states[i], to = msd$states[j],
      label = ms_trans_label(msd$states[i], msd$states[j]), stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, out)
  d[order(match(d$from, msd$states), match(d$to, msd$states)), , drop = FALSE]
}

# ms_hr_footnote(): PACK T-2's three mandatory sentences, plus G-3 (sparse
# transitions) and G-4 (transitions out of an intermediate state are
# conditional on a post-baseline variable) whenever those apply.
ms_hr_footnote <- function(msd, covars, exposure, term_labels, state_labels, sparse, intermediate,
                           engine, software, degenerate = NULL) {
  # R-11b: the covariate of primary interest is not also an item in the list it
  # is being adjusted "for" -- "with deprivation as the covariate of primary
  # interest, adjusted for sex, deprivation, age" counted it twice.
  adj <- setdiff(covars, exposure)
  cov_all <- paste(apply_var_labels(covars, term_labels), collapse = ", ")
  st <- paste(apply_var_labels(msd$states, state_labels), collapse = ", ")
  lead <- if (length(exposure))
    sprintf(paste("Multistate model results showing hazard ratios and 95%% confidence intervals for",
                  "transitions between %s. All estimates are from multivariable models, with %s as the",
                  "covariate(s) of primary interest, adjusted for %s."),
            st, paste(apply_var_labels(exposure, term_labels), collapse = " and "),
            if (length(adj)) paste(apply_var_labels(adj, term_labels), collapse = ", ")
            else "no further covariates")
  else
    sprintf(paste("Multistate model results showing hazard ratios and 95%% confidence intervals for",
                  "transitions between %s. All estimates are from multivariable models mutually adjusted",
                  "for %s; no single covariate was nominated as the exposure of primary interest."),
            st, cov_all)
  f <- c(lead,
         paste("Confidence intervals are not adjusted for multiple comparisons; interpretation should focus",
               "on overall patterns rather than isolated significant findings."),
         paste("The header groups the columns by origin state: the upper row names the origin, the lower row",
               "the destination, so each column is one permitted transition."))
  if (!is.null(sparse) && nrow(sparse)) {
    f <- c(f, sprintf(paste("Due to the relatively small number of participants making the %s transition(s),",
                            "the CIs for those transition HRs are wide, and no clear patterns are observed",
                            "for them."),
                      paste(sprintf("%s (n = %s)", sparse$label, ms_fmt_count(sparse$n)), collapse = ", ")))
  }
  if (!is.null(degenerate) && length(degenerate)) {
    f <- c(f, sprintf(paste("Cells shown as -- are transitions for which the model did not return a bounded",
                            "hazard ratio (%s); the estimate is not identified and no value is printed. See",
                            "the quality-control report for the fitting warning."),
                      paste(degenerate, collapse = ", ")))
  }
  if (length(intermediate)) {
    f <- c(f, sprintf(paste("It should be recalled that the transition-specific hazard ratios for transitions",
                            "out of %s are conditional on a post-baseline variable (having reached that state),",
                            "and they should be interpreted with caution."),
                      paste(apply_var_labels(intermediate, state_labels), collapse = ", ")))
  }
  f <- c(f, sprintf("HR = hazard ratio; CI = confidence interval. Engine: %s. %s",
                    engine, software_statement(software)))
  f
}

# =========================================================================
# T-3 -- state occupation / transition probabilities
# =========================================================================

# PACK T-3 skeleton, including the explicitly printed **Total** row: the row
# sum is 1 by construction and printing it puts the structural identity in
# front of the reader (PACK's own recommendation).
ms_table_occupation <- function(occ, states, times, state_labels = NULL, ci_sep = "dash",
                                time_units = "", absorbing = character(0)) {
  tl <- if (nzchar(time_units)) sprintf("%s %s", format(times, trim = TRUE), time_units) else
    format(times, trim = TRUE)
  froms <- unique(occ$from_state)
  # An absorbing starting state produces a degenerate block (1.00 in itself at
  # every time); it stays in the .csv but is left out of the reader-facing
  # table, which is about where people GO from the states they can leave.
  if (length(absorbing) && length(setdiff(froms, absorbing))) froms <- setdiff(froms, absorbing)
  rows <- list()
  for (fs in froms) {
    fs_disp <- apply_var_labels(fs, state_labels)
    first <- TRUE
    for (st in states) {
      cells <- vapply(times, function(tt) {
        h <- occ[occ$from_state == fs & occ$state == st & abs(occ$time - tt) < 1e-9, , drop = FALSE]
        if (!nrow(h)) return("--")
        ms_fmt_ci(h$prob[1], h$conf.low[1], h$conf.high[1], ci_sep, fmt = ms_fmt_prob)
      }, character(1))
      rows[[length(rows) + 1]] <- c(list(`Starting state` = if (first) fs_disp else "",
                                         `State at t` = apply_var_labels(st, state_labels)),
                                    stats::setNames(as.list(cells), tl))
      first <- FALSE
    }
    tot <- vapply(times, function(tt) {
      h <- occ[occ$from_state == fs & abs(occ$time - tt) < 1e-9, , drop = FALSE]
      if (!nrow(h)) return("--")
      formatC(sum(h$prob), format = "f", digits = 2)
    }, character(1))
    rows[[length(rows) + 1]] <- c(list(`Starting state` = "", `State at t` = "**Total**"),
                                  stats::setNames(as.list(sprintf("**%s**", tot)), tl))
  }
  do.call(rbind.data.frame, c(lapply(rows, function(r) as.data.frame(r, check.names = FALSE,
                                                                     stringsAsFactors = FALSE)),
                              list(stringsAsFactors = FALSE, make.row.names = FALSE)))
}

# =========================================================================
# T-4 -- restricted expected length of stay
# =========================================================================

# PACK T-4's skeleton column head is `{Group A} ({stat}, 95% CI)` and its cells
# are `{v} ({l}, {u})`, including the Difference column -- so the interval is
# part of the table, not an optional extra (R-2). `diff_ci` carries the
# bootstrap interval for the between-group difference, which cannot be built
# from the two groups' own intervals.
ms_table_los <- function(los_by_group, states, horizon, time_units = "", state_labels = NULL,
                         ci_sep = "dash", diff_ci = NULL) {
  grps <- names(los_by_group)
  has_ci <- function(l) all(c("ci_low", "ci_high") %in% names(l)) && any(is.finite(l$ci_low))
  df <- data.frame(State = apply_var_labels(states, state_labels), check.names = FALSE,
                   stringsAsFactors = FALSE)
  head_of <- function(g) sprintf("%s (mean%s)", g, if (has_ci(los_by_group[[g]])) ", 95% CI" else "")
  for (g in grps) {
    l <- los_by_group[[g]]
    df[[head_of(g)]] <- vapply(states, function(s) {
      h <- l[l$state == s, , drop = FALSE]
      if (!nrow(h)) return("--")
      ms_fmt_ci(h$los[1], h$ci_low[1] %||% NA_real_, h$ci_high[1] %||% NA_real_, ci_sep, fmt = ms_fmt_time)
    }, character(1))
  }
  diff_head <- NULL
  if (length(grps) == 2) {
    a <- los_by_group[[grps[1]]]; b <- los_by_group[[grps[2]]]
    diff_head <- sprintf("Difference (%s - %s)%s", grps[1], grps[2],
                         if (!is.null(diff_ci)) " (95% CI)" else "")
    df[[diff_head]] <- vapply(states, function(s) {
      x <- a$los[a$state == s]; y <- b$los[b$state == s]
      if (!length(x) || !length(y)) return("--")
      d <- x[1] - y[1]
      if (is.null(diff_ci)) return(ms_fmt_time(d))
      h <- diff_ci[diff_ci$state == s, , drop = FALSE]
      ms_fmt_ci(d, if (nrow(h)) h$ci_low[1] else NA_real_, if (nrow(h)) h$ci_high[1] else NA_real_,
                ci_sep, fmt = ms_fmt_time)
    }, character(1))
  }
  tot <- as.list(rep("", ncol(df) - 1))
  names(tot) <- names(df)[-1]
  for (g in grps) tot[[head_of(g)]] <- sprintf("**%s**", ms_fmt_time(sum(los_by_group[[g]]$los)))
  if (!is.null(diff_head)) tot[[diff_head]] <- "**0.0**"
  df <- rbind(df, as.data.frame(c(list(State = sprintf("**Total (= %s%s)**", ms_fmt_time(horizon),
                                                       if (nzchar(time_units)) paste0(" ", time_units) else "")), tot),
                                check.names = FALSE, stringsAsFactors = FALSE))
  df
}

ms_los_footnote <- function(horizon, time_units, caliber, engine, from_state, state_labels = NULL,
                            boot = NULL) {
  cal <- if (identical(caliber, "full"))
    paste("Time after entry into an absorbing state is accrued to that absorbing state, so the state-wise",
          "times sum exactly to the restriction horizon.")
  else
    paste("The clock stops at entry into an absorbing state, so the state-wise times sum to the restricted",
          "mean survival time rather than to the restriction horizon.")
  # PACK T-4's footnote slot is "CIs from {bootstrap, n = {B}}" and W1 M-6 is
  # verbatim that "CIs of all these estimands [were obtained by] bootstrapping"
  # -- so the number of resamples is stated, and when there are none the
  # footnote says WHICH step is missing rather than blaming the engine (R-2).
  ci_line <- if (is.null(boot) || !isTRUE(boot$n > 0))
    paste("No confidence intervals are shown for the mean length of stay: this estimand has no closed-form",
          "variance here and its interval comes from a subject-level bootstrap, which was not requested",
          "(--los-boot 0).")
  else if (isTRUE(boot$ok > 0))
    sprintf(paste("95%% CIs are percentile intervals from a subject-level bootstrap with n = %d resamples",
                  "(%d converged)."), boot$n, boot$ok)
  else
    sprintf(paste("No confidence intervals are shown: none of the %d requested bootstrap resamples produced",
                  "a usable refit of this model."), boot$n)
  c(sprintf("Restricted to the interval from time zero to %s%s, starting from %s.", ms_fmt_time(horizon),
            if (nzchar(time_units)) paste0(" ", time_units) else "",
            apply_var_labels(from_state, state_labels)),
    sprintf("Values are the mean time spent in each state, obtained by integrating the state occupation probability curve (%s).", engine),
    cal, ci_line,
    paste("This quantity is the rigorous multistate counterpart of a days-alive-and-free-of-X endpoint;",
          "see the hierarchical-endpoints module for win ratio / DOOR style composites of the same data."))
}

# =========================================================================
# Figures
# =========================================================================

# ms_arrow_label_offset(): where the count label for the arrow from box `ca` to
# box `cb` is written (R-8). Extracted from ms_fig_statefig() so the placement
# rule can be asserted directly rather than by eyeballing a PNG.
#
# The offset runs along the NORMAL of the arrow's own direction of travel, so a
# reversible pair A->B / B->A gets equal and opposite offsets and the two counts
# cannot land on the same coordinate -- which is what they used to do, since the
# old rule added the same scalar to the shared midpoint's y for both directions.
# A non-adjacent transition (span > 1) is drawn by statefig() as an arc bowing
# to the far side of the box row, so its label takes the opposite normal and a
# larger offset that grows with the span.
ms_arrow_label_offset <- function(ca, cb, span) {
  dx <- cb[1] - ca[1]; dy <- cb[2] - ca[2]
  len <- sqrt(dx^2 + dy^2)
  if (!is.finite(len) || len <= 0) { nx <- 0; ny <- 1 } else { nx <- -dy / len; ny <- dx / len }
  if (span > 1) { nx <- -nx; ny <- -ny }
  off <- if (span <= 1) 0.042 else (0.105 + 0.042 * (span - 2))
  c(mean(c(ca[1], cb[1])) + nx * off, mean(c(ca[2], cb[2])) + ny * off)
}

.ms_png <- function(path, width = 1600, height = 1100, res = 150) {
  grDevices::png(path, width = width, height = height, res = res, bg = "white")
}

# ------------------------------------------------------- F-1 state figure ---
# survival::statefig() is the official primitive (PACK F-1's own technical
# note): cmat element 1 = straight arrow, 1.6 = curved, alty = per-arrow line
# type. It returns the box centres, which is what lets the transition counts be
# written onto the arrows (--arrow-counts, default ON -- PACK's single
# deliberate departure from the corpus majority, justified there by all three
# R packages treating the transition-count table as a standard diagnostic).
ms_fig_statefig <- function(msd, tc, path, reverse_style = "arrow", arrow_counts = TRUE,
                            arrow_rates = FALSE, state_colors = NULL, person_time = NULL,
                            state_labels = NULL, title = NULL) {
  states <- msd$states
  fig_order <- c(msd$transient, msd$absorbing)
  pos <- stats::setNames(seq_along(fig_order), fig_order)
  layout_v <- c(rep(1L, length(msd$transient)), if (length(msd$absorbing)) length(msd$absorbing) else NULL)
  nS <- length(states)
  cm <- matrix(0, nS, nS, dimnames = list(fig_order, fig_order))
  alty <- numeric(0); arrows <- list()
  for (a in seq_along(fig_order)) for (b in seq_along(fig_order)) {
    i <- match(fig_order[a], states); j <- match(fig_order[b], states)
    if (is.na(msd$tmat[i, j])) next
    cm[a, b] <- if (abs(pos[[fig_order[b]]] - pos[[fig_order[a]]]) == 1) 1 else 1.6
  }
  for (a in seq_along(fig_order)) for (b in seq_along(fig_order)) {
    if (cm[a, b] == 0) next
    backward <- pos[[fig_order[b]]] < pos[[fig_order[a]]]
    alty <- c(alty, if (backward && identical(reverse_style, "dashed")) 2 else 1)
    arrows[[length(arrows) + 1]] <- c(a, b)
  }
  # 640 rather than 900: statefig() draws its single row of boxes on the middle
  # band of the device and its curved arcs just below, so the taller canvas was
  # about a third blank above and a fifth blank below the diagram (R-8's second
  # half). Everything scales with the device, so the arcs are compressed with
  # the rest rather than clipped.
  .ms_png(path, width = 1600, height = 640)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(2, 1, if (is.null(title)) 1 else 2.4, 1))
  # statefig() has no box-FILL argument, and re-drawing filled rectangles over
  # its boxes needs their exact half-width, which it does not expose -- an
  # earlier attempt produced visibly mis-sized blocks behind the labels.
  # --state-colors therefore colours the box BORDERS (bcol), which statefig
  # does accept and recycles per box.
  bcol <- if (is.null(state_colors)) 1 else
    vapply(fig_order, function(s) as.character(state_colors[[s]] %||% "grey30"), character(1))
  cent <- survival::statefig(layout_v, cm, alty = alty, cex = 0.95, bcol = bcol, lwd = 1.4)
  if (arrow_counts || arrow_rates) {
    # R-8. A REVERSIBLE pair (A->B and B->A) shares one midpoint, so a label
    # placed at "midpoint + a scalar vertical offset" put both counts on the
    # same coordinate and they overprinted into an unreadable smudge -- with
    # --arrow-counts on by default and reversibility the whole point of this
    # upgrade (V-7), that is two defaults colliding.
    #
    # The offset is now taken along the NORMAL of each arrow's own direction of
    # travel, so the two directions of a reversible pair separate by
    # construction: for a left-to-right arrow the left normal points up, for
    # the right-to-left partner it points down.
    #
    # Non-adjacent transitions are drawn by statefig() as arcs that bow to the
    # far side of the box row, so their labels take the OPPOSITE normal and a
    # larger offset that grows with the span, keeping skip-1 / skip-2 / skip-3
    # labels apart from each other and off the boxes.
    for (ar in arrows) {
      a <- ar[1]; b <- ar[2]
      i <- match(fig_order[a], states); j <- match(fig_order[b], states)
      n <- tc$counts[i, j]
      lab <- if (arrow_counts) ms_fmt_n_pct(n, tc$total[i]) else ""
      if (arrow_rates && !is.null(person_time)) {
        pt <- person_time[[states[i]]] %||% NA_real_
        if (is.finite(pt) && pt > 0) lab <- paste0(lab, sprintf(" [%.1f]", 1000 * n / pt))
      }
      if (!nzchar(lab)) next
      span <- abs(pos[[fig_order[b]]] - pos[[fig_order[a]]])
      d <- ms_arrow_label_offset(cent[a, ], cent[b, ], span)
      graphics::text(d[1], d[2], lab, cex = 0.68, col = "grey20")
    }
  }
  if (arrow_counts) {
    graphics::mtext(paste("Arrow labels: number of observed transitions (row % of those entering the origin state)",
                          if (arrow_rates) "; [ ] = rate per 1000 person-time units" else ""),
                    side = 1, line = 0.4, cex = 0.68, col = "grey30")
  }
  if (!is.null(title)) graphics::title(main = title, cex.main = 1.0)
  invisible(cent)
}

# --------------------------------------------- F-2 occupation probability ---
# PACK F-2's authoritative semantics (40315144 Fig 3, verbatim): "At each time
# point, the difference between two adjacent lines represents the probability
# of being in a particular state." Bands are stacked worst-state-at-the-bottom
# by default and the order is user-controllable, because a deliberate order
# lets adjacent bands be read as a composite cumulative incidence (38762731).
ms_fig_occupation <- function(occ_by_group, states, path, stack_order = NULL, layout = "stacked",
                              style = "stacked", state_labels = NULL, time_units = "",
                              time_zero = "baseline", title = NULL, palette = NULL,
                              group_n = NULL) {
  grps <- names(occ_by_group)
  ord <- stack_order %||% rev(states)
  ord <- c(ord[ord %in% states], setdiff(states, ord))
  # PACK F-2: a single-hue sequential ramp, dark = worst. hcl.colors()'s own
  # light end is close enough to white to vanish against the page, so the ramp
  # stops at a mid tint instead of running to white.
  cols <- palette %||% grDevices::colorRampPalette(c("#0b3d64", "#8fc0e0"))(length(ord))
  names(cols) <- ord
  ng <- length(grps)
  h <- if (ng > 1 && !identical(layout, "mirrored")) 1100 else 800
  .ms_png(path, width = 1500, height = h)
  on.exit(grDevices::dev.off(), add = TRUE)
  # PACK F-2: "legend along the bottom in one row, titled with the state
  # variable's name". A bottom strip also survives any number of facets, where
  # a right-hand legend is clipped by the device edge.
  legend_strip <- function() {
    # A reserved strip across the bottom 11% of the device: legend("bottom")
    # on a full-device plot.new() puts the swatches ON the device edge and the
    # labels below it, where they are clipped away entirely.
    graphics::par(fig = c(0, 1, 0, 0.11), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    graphics::plot.new()
    labs <- apply_var_labels(ord, state_labels)
    # Build the key arguments as a list rather than passing fill=/col=/lwd=
    # with NA or NULL placeholders: legend() given both a fill and a NA-width
    # line reserves space for both keys and silently drops the label text
    # (observed: a row of colour swatches with no words next to them).
    args <- list(x = "center", legend = labs, horiz = TRUE, bty = "n", cex = 0.85,
                 title = "State", xpd = NA)
    if (style %in% c("lines", "contrast")) {
      args$col <- unname(cols[ord]); args$lwd <- 2
    } else {
      args$fill <- unname(cols[ord]); args$border <- "white"
    }
    do.call(graphics::legend, args)
  }
  xlab <- sprintf("Time since %s%s", time_zero, if (nzchar(time_units)) sprintf(" (%s)", time_units) else "")
  if (identical(style, "contrast")) {
    if (ng != 2) .ms_stop("MS_INVALID_PARAMETER",
      "--occprob-style contrast needs exactly two groups (--ms-group with a 2-level column).")
    graphics::par(mar = c(4.5, 4.5, if (is.null(title)) 2 else 3.5, 1), oma = c(3.2, 0, 0, 0), xpd = FALSE)
    a <- occ_by_group[[grps[1]]]; b <- occ_by_group[[grps[2]]]
    tt <- sort(unique(c(a$time, b$time)))
    dif <- lapply(states, function(s)
      .ms_step_at(a[a$state == s, , drop = FALSE], tt) - .ms_step_at(b[b$state == s, , drop = FALSE], tt))
    # F-3 / 42424304 verbatim: "Difference in probabilities AND ASSOCIATED 95%
    # CONFIDENCE INTERVAL of being in each health state". The two groups are
    # fitted on disjoint subjects, so the variance of the difference is the sum
    # of the two variances -- which needs the standard errors themselves, not
    # the two (asymmetric) intervals, which is why occ carries `se` (R-2).
    zq <- stats::qnorm(0.975)
    sed <- lapply(states, function(s) {
      sa <- .ms_step_at(a[a$state == s, , drop = FALSE], tt, "se")
      sb <- .ms_step_at(b[b$state == s, , drop = FALSE], tt, "se")
      sqrt(sa^2 + sb^2)
    })
    # The band is drawn only when the estimator supplies a standard error along
    # the WHOLE curve (mstate/survival do; msm/flexsurv return simulation-based
    # intervals at the reported times only, and stepping three points across a
    # continuous curve would draw a band that is mostly an artefact).
    has_band <- mean(is.finite(unlist(sed))) > 0.5
    rng <- unlist(dif)
    if (has_band) rng <- c(rng, unlist(lapply(seq_along(states), function(i)
      c(dif[[i]] - zq * sed[[i]], dif[[i]] + zq * sed[[i]]))))
    # A fixed [-1,1] axis is technically the full range of a probability
    # difference but leaves a real contrast as a flat line near zero; the axis
    # is scaled to the data instead, kept symmetric about 0 and never smaller
    # than +/-0.1 so a genuinely null contrast still reads as null.
    m <- max(0.1, max(abs(rng), na.rm = TRUE) * 1.15)
    graphics::plot(NA, xlim = range(tt), ylim = c(-m, m), xlab = xlab,
                   ylab = sprintf("Difference in probability (%s - %s)", grps[1], grps[2]))
    if (has_band) {
      for (i in seq_along(states)) {
        se_i <- sed[[i]]
        ok <- is.finite(se_i) & is.finite(dif[[i]])
        if (sum(ok) < 2) next
        graphics::polygon(c(tt[ok], rev(tt[ok])),
                          c(dif[[i]][ok] - zq * se_i[ok], rev(dif[[i]][ok] + zq * se_i[ok])),
                          col = grDevices::adjustcolor(cols[[states[i]]], alpha.f = 0.18), border = NA)
      }
    }
    graphics::abline(h = 0, col = "grey60")
    for (i in seq_along(states)) graphics::lines(tt, dif[[i]], col = cols[[states[i]]], lwd = 2, type = "s")
    graphics::mtext(if (has_band)
      "Shaded bands are 95% normal-approximation intervals for the difference (see legend)." else
      "No confidence band is drawn: this engine returned no standard error for the occupation probability.",
      side = 3, line = 0.2, cex = 0.7, col = "grey35")
    if (!is.null(title)) graphics::title(main = title, cex.main = 1.0)
    legend_strip()
    return(invisible(NULL))
  }
  if (identical(layout, "mirrored") && ng == 2) {
    graphics::par(mar = c(4.5, 6.2, if (is.null(title)) 2 else 3.5, 1), oma = c(3.2, 0, 0, 0), xpd = FALSE)
    a <- occ_by_group[[grps[1]]]; b <- occ_by_group[[grps[2]]]
    tt <- sort(unique(c(a$time, b$time)))
    graphics::plot(NA, xlim = range(tt), ylim = c(-1, 1), xlab = xlab, ylab = "", yaxt = "n")
    graphics::axis(2, at = seq(-1, 1, by = 0.25), labels = sprintf("%.2f", abs(seq(-1, 1, by = 0.25))), las = 1)
    .ms_stack_bands(a, tt, ord, cols, states, sign = 1, style = style)
    .ms_stack_bands(b, tt, ord, cols, states, sign = -1, style = style)
    graphics::abline(h = 0, col = "grey30", lwd = 1.2)
    # The two group names sit where a y-axis label normally would, so
    # "Probability" moves one line further out rather than printing on top of
    # them.
    mlab <- function(g) {
      n <- if (!is.null(group_n) && !is.null(group_n[[g]])) group_n[[g]] else NULL
      if (is.null(n)) g else sprintf("%s (n = %s)", g, ms_fmt_count(n))
    }
    graphics::mtext(mlab(grps[1]), side = 2, line = 3.4, at = 0.5, cex = 0.85)
    graphics::mtext(mlab(grps[2]), side = 2, line = 3.4, at = -0.5, cex = 0.85)
    graphics::mtext("Probability", side = 2, line = 4.9, cex = 0.9)
    if (!is.null(title)) graphics::title(main = title, cex.main = 1.0)
    legend_strip()
    return(invisible(NULL))
  }
  graphics::par(mfrow = c(ng, 1), mar = c(4.2, 4.5, 2.4, 1),
                oma = c(3.2, 0, if (is.null(title)) 0 else 2, 0), xpd = FALSE)
  # PACK F-2, panel-title row (source 40901918): "A. {label} (n={n})" -- the
  # letter AND the sample size, neither of which the bare group name carried
  # (R-12).
  panel_title <- function(g, k) {
    n <- if (!is.null(group_n) && !is.null(group_n[[g]])) group_n[[g]] else NULL
    sprintf("%s. %s%s", LETTERS[k], g, if (is.null(n)) "" else sprintf(" (n = %s)", ms_fmt_count(n)))
  }
  for (k in seq_along(grps)) {
    g <- grps[k]
    a <- occ_by_group[[g]]
    tt <- sort(unique(a$time))
    graphics::plot(NA, xlim = range(tt), ylim = c(0, 1), xlab = xlab, ylab = "Probability",
                   main = if (ng > 1) panel_title(g, k) else "", cex.main = 0.95, yaxt = "n")
    # PACK F-2: the y axis runs 0.00 to 1.00 with ticks every 0.25 (or 0.1).
    # R's default `pretty()` stops at 0.8 on this range, which hides the top
    # of a probability axis that is 1 by construction.
    graphics::axis(2, at = seq(0, 1, by = 0.25), labels = sprintf("%.2f", seq(0, 1, by = 0.25)), las = 1)
    .ms_stack_bands(a, tt, ord, cols, states, sign = 1, style = style)
  }
  if (!is.null(title)) graphics::mtext(title, outer = TRUE, cex = 1.0)
  legend_strip()
  invisible(NULL)
}

.ms_step_at <- function(d, tt, col = "prob") {
  fill <- if (identical(col, "prob")) 0 else NA_real_
  if (!nrow(d) || !col %in% names(d)) return(rep(fill, length(tt)))
  d <- d[order(d$time), , drop = FALSE]
  v <- d[[col]]
  vapply(tt, function(x) {
    ix <- which(d$time <= x + 1e-12)
    if (!length(ix)) fill else v[ix[length(ix)]]
  }, numeric(1))
}

.ms_stack_bands <- function(a, tt, ord, cols, states, sign = 1, style = "stacked") {
  if (identical(style, "lines")) {
    for (s in states) {
      p <- .ms_step_at(a[a$state == s, , drop = FALSE], tt)
      graphics::lines(tt, sign * p, col = cols[[s]], lwd = 2, type = "s")
    }
    return(invisible(NULL))
  }
  low <- rep(0, length(tt))
  for (s in ord) {
    p <- .ms_step_at(a[a$state == s, , drop = FALSE], tt)
    hi <- low + p
    graphics::polygon(c(tt, rev(tt)), sign * c(low, rev(hi)), col = cols[[s]], border = "white", lwd = 0.4)
    low <- hi
  }
  invisible(NULL)
}

# ------------------------------------------------------------ F-5 forest ----
ms_fig_forest <- function(hr, msd, path, term_labels = NULL, state_labels = NULL, title = NULL) {
  if (!nrow(hr)) return(invisible(NULL))
  ord <- ms_transition_order(msd)
  dests <- unique(ord$to)
  np <- length(dests)
  nc <- min(3, np); nr <- ceiling(np / nc)
  .ms_png(path, width = 500 * nc + 250, height = 340 * nr + 120)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(nr, nc), mar = c(4, 11, 3, 1), oma = c(0, 0, if (is.null(title)) 0 else 2, 0))
  for (d in dests) {
    sub <- hr[hr$to == d, , drop = FALSE]
    if (!nrow(sub)) { graphics::plot.new(); next }
    sub$lab <- sprintf("%s: %s [%s]", apply_var_labels(sub$covariate, term_labels), sub$level,
                       apply_var_labels(sub$from, state_labels))
    sub <- sub[order(sub$from, sub$covariate), , drop = FALSE]
    # A single degenerate transition (a handful of events, a hazard ratio in
    # the hundreds of thousands) otherwise flattens every other estimate in
    # the panel onto the axis. The window is taken from the estimates that
    # are inside a plausible range; anything outside is drawn at the boundary
    # with an arrowhead so it is visible but does not set the scale.
    IN <- 50
    plaus <- sub$estimate[is.finite(sub$estimate) & sub$estimate <= IN & sub$estimate >= 1 / IN]
    xr <- if (length(plaus)) range(c(plaus, 1)) else range(c(sub$estimate, 1), na.rm = TRUE)
    xr <- c(max(xr[1] / 2, 1e-3), xr[2] * 2)
    graphics::plot(NA, xlim = log(xr), ylim = c(0.5, nrow(sub) + 0.5), yaxt = "n", xaxt = "n",
                   xlab = "Hazard ratio (95% CI), log scale", ylab = "",
                   main = sprintf("To %s", apply_var_labels(d, state_labels)), cex.main = 1.0)
    tk <- pretty(xr, 4); tk <- tk[tk > 0]
    graphics::axis(1, at = log(tk), labels = tk, cex.axis = 0.8)
    graphics::axis(2, at = seq_len(nrow(sub)), labels = sub$lab, las = 1, cex.axis = 0.7)
    graphics::abline(v = 0, col = "grey60", lty = 2)
    clip_lo <- log(xr[1]); clip_hi <- log(xr[2])
    for (i in seq_len(nrow(sub))) {
      lo <- max(log(sub$ci_low[i]), clip_lo); hi <- min(log(sub$ci_high[i]), clip_hi)
      if (is.finite(lo) && is.finite(hi) && hi > lo) {
        graphics::segments(lo, i, hi, i, lwd = 2, col = "grey25")
        if (log(sub$ci_high[i]) > clip_hi)
          graphics::arrows(hi - 1e-6, i, hi, i, length = 0.06, col = "grey25", lwd = 2)
        if (log(sub$ci_low[i]) < clip_lo)
          graphics::arrows(lo + 1e-6, i, lo, i, length = 0.06, col = "grey25", lwd = 2)
      }
      e <- min(max(log(sub$estimate[i]), clip_lo), clip_hi)
      graphics::points(e, i, pch = if (log(sub$estimate[i]) > clip_hi || log(sub$estimate[i]) < clip_lo) 5 else 15,
                       cex = 1.1, col = "steelblue4")
    }
  }
  if (!is.null(title)) graphics::mtext(title, outer = TRUE, cex = 1.0)
  invisible(NULL)
}

# ----------------------------------------------------------- F-4 swimmer ----
# PACK F-4 line-type grammar, verbatim from 40315144 Fig 2: dotted = before
# entering the target state, solid = in it, dashed = after leaving it; blue
# point = entry, red point = exit, black point = terminal event.
MS_SWIMMER_N <- 40L

# ms_legend_above(): draw a legend in the TOP MARGIN, wholly outside the data
# region, and return its rectangle.
#
# legend("top") places the box inside the plot region, where on the swimmer plot
# it covered the top two participants' trajectories outright -- with 40 of 900
# subjects sampled, hiding two of them is real information loss. Making the box
# translucent is not a fix either: a dotted line running through the legend text
# is as unreadable as the line being hidden.
#
# The box is measured first with plot = FALSE (legend() returns its rect in user
# coordinates without drawing), then anchored so its BOTTOM edge sits at the top
# of the data region plus a small pad, with xpd = NA so it may draw into the
# margin. The caller must leave enough top margin; ms_fig_swimmer() does.
# Returns the rect invisibly so the placement is mechanically checkable.
ms_legend_above <- function(args, pad_frac = 0.02) {
  usr <- graphics::par("usr")
  span <- usr[4] - usr[3]
  args[["x"]] <- usr[1]
  args[["y"]] <- usr[4]
  args[["xpd"]] <- NA
  if (is.null(args[["bty"]])) args[["bty"]] <- "n"
  sz <- do.call(graphics::legend, c(args, list(plot = FALSE)))
  args[["y"]] <- usr[4] + span * pad_frac + sz$rect$h
  out <- do.call(graphics::legend, args)
  invisible(out$rect)
}

ms_fig_swimmer <- function(msd, path, target_state = NULL, state_labels = NULL, time_units = "",
                           group = NULL, title = NULL, seed = 20250814) {
  if (msd$shape == "panel") {
    d <- msd$panel
    ids <- unique(d$id)
  } else {
    d <- msd$cp
    ids <- unique(d$id)
  }
  set.seed(seed)
  if (length(ids) > MS_SWIMMER_N) ids <- sort(sample(ids, MS_SWIMMER_N))
  target <- target_state %||% (if (length(msd$transient) > 1) msd$transient[2] else msd$transient[1])
  ti <- match(target, msd$states)
  .ms_png(path, width = 1500, height = 1000)
  on.exit(grDevices::dev.off(), add = TRUE)
  # The top margin holds the legend (2 rows at ncol = 3) and, above it, the
  # title. The legend used to be drawn INSIDE the plot region by legend("top"),
  # where it sat on top of the last two participants' tracks; ylim also carried
  # a +1.5 slack that existed only to make room for it and is no longer needed.
  graphics::par(mar = c(6.2, 6, if (is.null(title)) 4.6 else 6.2, 1))
  tmax <- if (msd$shape == "panel") max(d$time, na.rm = TRUE) else max(d$tstop, na.rm = TRUE)
  graphics::plot(NA, xlim = c(0, tmax), ylim = c(0.5, length(ids) + 0.5), yaxt = "n",
                 xlab = sprintf("Time since baseline%s", if (nzchar(time_units)) sprintf(" (%s)", time_units) else ""),
                 ylab = "", main = "")
  if (!is.null(title)) graphics::mtext(title, side = 3, line = 4.4, cex = 1.1, font = 2)
  graphics::axis(2, at = seq_along(ids), labels = as.character(ids), las = 1, cex.axis = 0.55)
  for (k in seq_along(ids)) {
    if (msd$shape == "panel") {
      b <- d[d$id == ids[k], , drop = FALSE]
      b <- b[order(b$time), , drop = FALSE]
      if (nrow(b) < 2) next
      for (i in seq_len(nrow(b) - 1)) {
        inn <- b$state[i] == ti
        seen <- any(b$state[seq_len(i)] == ti)
        lty <- if (inn) 1 else if (seen) 2 else 3
        graphics::segments(b$time[i], k, b$time[i + 1], k, lty = lty, lwd = 1.5, col = "grey25")
      }
      ent <- which(b$state == ti)[1]
      if (!is.na(ent)) graphics::points(b$time[ent], k, pch = 16, col = "steelblue3", cex = 0.8)
      graphics::points(b$time[nrow(b)], k, pch = 16, col = "black", cex = 0.8)
    } else {
      b <- d[d$id == ids[k], , drop = FALSE]
      b <- b[order(b$tstart), , drop = FALSE]
      seen <- FALSE
      for (i in seq_len(nrow(b))) {
        inn <- b$istate[i] == ti
        lty <- if (inn) 1 else if (seen) 2 else 3
        if (inn) seen <- TRUE
        graphics::segments(b$tstart[i], k, b$tstop[i], k, lty = lty, lwd = 1.5, col = "grey25")
      }
      ent <- which(b$ev == ti)
      if (length(ent)) graphics::points(b$tstop[ent[1]], k, pch = 16, col = "steelblue3", cex = 0.8)
      ex <- which(b$istate == ti & b$ev > 0)
      if (length(ex)) graphics::points(b$tstop[ex[1]], k, pch = 16, col = "firebrick", cex = 0.8)
      last <- nrow(b)
      if (b$ev[last] > 0 && msd$states[b$ev[last]] %in% msd$absorbing)
        graphics::points(b$tstop[last], k, pch = 16, col = "black", cex = 0.8)
    }
  }
  ms_legend_above(list(
    cex = 0.7, ncol = 3,
    legend = c(sprintf("dotted: before %s", apply_var_labels(target, state_labels)),
               sprintf("solid: in %s", apply_var_labels(target, state_labels)),
               sprintf("dashed: after leaving %s", apply_var_labels(target, state_labels)),
               "blue: entry", "red: exit", "black: terminal event"),
    lty = c(3, 1, 2, NA, NA, NA), pch = c(NA, NA, NA, 16, 16, 16),
    col = c("grey25", "grey25", "grey25", "steelblue3", "firebrick", "black")))
  graphics::mtext(sprintf("Each horizontal line is the follow-up of one participant (%d of %s shown).",
                          length(ids), ms_fmt_count(msd$n_subjects)), side = 1, line = 4.6, cex = 0.7,
                  col = "grey30")
  invisible(NULL)
}

# ------------------------------------------------------------ F-6 sankey ----
# PACK F-6, verbatim from 41706754 S4 Fig: "The width of each flow is
# proportional to the number of patients transitioning between states."
ms_fig_sankey <- function(msd, tc, path, state_labels = NULL, title = NULL, palette = NULL) {
  states <- msd$states
  m <- tc$counts
  if (tc$kind == "panel") diag(m) <- 0L
  tot <- sum(m)
  if (tot == 0) return(invisible(NULL))
  cols <- palette %||% grDevices::hcl.colors(length(states), palette = "Dark 3")
  names(cols) <- states
  .ms_png(path, width = 1300, height = 900)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(3, 1, if (is.null(title)) 2 else 3.5, 8), xpd = FALSE)
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
                 main = title %||% "")
  src <- rowSums(m); dst <- colSums(m)
  gap <- 0.02
  ytop_s <- 1; ytop_d <- 1
  ys <- list(); yd <- list()
  for (s in states) {
    hgt <- src[s] / tot * (1 - gap * length(states))
    ys[[s]] <- c(ytop_s - hgt, ytop_s); ytop_s <- ytop_s - hgt - gap
    hgt2 <- dst[s] / tot * (1 - gap * length(states))
    yd[[s]] <- c(ytop_d - hgt2, ytop_d); ytop_d <- ytop_d - hgt2 - gap
  }
  cur_s <- vapply(states, function(s) ys[[s]][2], numeric(1))
  cur_d <- vapply(states, function(s) yd[[s]][2], numeric(1))
  names(cur_s) <- states; names(cur_d) <- states
  for (i in seq_along(states)) for (j in seq_along(states)) {
    n <- m[i, j]
    if (n <= 0) next
    h <- n / tot * (1 - gap * length(states))
    y1a <- cur_s[[states[i]]]; y1b <- y1a - h
    y2a <- cur_d[[states[j]]]; y2b <- y2a - h
    xx <- seq(0.16, 0.84, length.out = 40)
    w <- (1 - cos(pi * (xx - 0.16) / 0.68)) / 2
    up <- y1a + (y2a - y1a) * w
    lo <- y1b + (y2b - y1b) * w
    graphics::polygon(c(xx, rev(xx)), c(up, rev(lo)),
                      col = grDevices::adjustcolor(cols[[states[i]]], alpha.f = 0.45), border = NA)
    cur_s[[states[i]]] <- y1b; cur_d[[states[j]]] <- y2b
  }
  for (s in states) {
    graphics::rect(0.10, ys[[s]][1], 0.16, ys[[s]][2], col = cols[[s]], border = NA)
    graphics::rect(0.84, yd[[s]][1], 0.90, yd[[s]][2], col = cols[[s]], border = NA)
  }
  graphics::text(0.13, 1.03, "Start state", cex = 0.85)
  graphics::text(0.87, 1.03, "End state", cex = 0.85)
  graphics::par(xpd = TRUE)
  graphics::legend(0.95, 1, legend = apply_var_labels(states, state_labels), fill = cols[states],
                   bty = "n", cex = 0.8, title = "State", xjust = 0, yjust = 1)
  graphics::mtext("Flow width is proportional to the number of participants making that transition.",
                  side = 1, line = 0.5, cex = 0.72, col = "grey30")
  invisible(NULL)
}

# =========================================================================
# Guards G-1..G-10 (PACK V-12; every rule carries its source there)
# =========================================================================

.ms_guard <- function(id, severity, triggered, blocking, message)
  data.frame(id = id, severity = severity, triggered = triggered, blocking = blocking,
             message = message, stringsAsFactors = FALSE)

ms_guards <- function(ctx) {
  g <- list()
  rs <- ctx$rowsum
  g[[1]] <- .ms_guard("G-1", if (rs$ok) "info" else "critical", !rs$ok, TRUE,
    sprintf(paste("State occupation probabilities must sum to 1 at every (starting state, time);",
                  "%d row(s) checked, largest deviation %.3g (tolerance %.0e). %s"),
            rs$n_checked, rs$max_dev, rs$tol,
            if (rs$ok) "Identity holds." else "IDENTITY VIOLATED -- the engine output is wrong, not merely imprecise."))
  ex <- ctx$excluded
  g[[2]] <- .ms_guard("G-2", "warning", !is.null(ex) && !nzchar(ctx$exclude_reason %||% ""), FALSE,
    if (is.null(ex)) "Every observed transition is part of the fitted model; nothing was excluded."
    else sprintf(paste("%d transition type(s) observed in the data are not permitted in the model (%s).",
                       "%s"), nrow(ex),
                 paste(sprintf("%s to %s, n = %s", ex$from, ex$to, ms_fmt_count(ex$n)), collapse = "; "),
                 if (nzchar(ctx$exclude_reason %||% "")) sprintf("Reason recorded: %s", ctx$exclude_reason)
                 else "No reason was recorded -- pass --ms-exclude-reason so the Methods sentence can state why."))
  sp <- ctx$sparse
  dg <- ctx$degenerate
  g3msg <- if (is.null(sp) || !nrow(sp))
    sprintf("No permitted transition has fewer than %d observed events.", ctx$sparse_threshold)
  else sprintf(paste("Sparse transition(s): %s. Their hazard-ratio confidence intervals are wide;",
                     "the table footnote and the Results subsection for that origin state both say so,",
                     "and no pattern should be read into them."),
               paste(sprintf("%s (n = %s)", sp$label, ms_fmt_count(sp$n)), collapse = ", "))
  # R-3: the coxph fit for a degenerate transition succeeds with a WARNING, so
  # nothing downstream knew the cell was unusable. Record both the transition
  # and the fitting warning here, and print "--" rather than a point estimate.
  if (!is.null(dg) && length(dg)) {
    g3msg <- paste(g3msg, sprintf(paste("Non-identified transition(s): %s -- the model returned an",
                                        "unbounded confidence interval, so the table prints -- instead of a",
                                        "point estimate.%s"),
                                  paste(dg, collapse = ", "),
                                  if (length(ctx$fit_warnings %||% character(0)))
                                    sprintf(" Fitting warning(s): %s",
                                            paste(ctx$fit_warnings, collapse = "; ")) else ""))
  }
  g[[3]] <- .ms_guard("G-3", "warning",
    (!is.null(sp) && nrow(sp) > 0) || (!is.null(dg) && length(dg) > 0), FALSE, g3msg)
  im <- ctx$intermediate
  g[[4]] <- .ms_guard("G-4", "warning", length(im) > 0, FALSE,
    if (!length(im)) "No transition starts from an intermediate state; no post-baseline conditioning applies."
    else sprintf(paste("Transitions out of %s are conditional on a post-baseline variable (having reached",
                       "that state). The hazard ratios for them are not randomisation-preserving and the",
                       "table footnote and Results text say so."), paste(im, collapse = ", ")))
  g[[5]] <- .ms_guard("G-5", "info", FALSE, FALSE,
    paste("Multiple comparisons: no correction is applied across transitions. The statement appears once in",
          "the Methods text and once in the hazard-ratio table footnote, as required."))
  si <- ctx$simultaneous
  g[[6]] <- .ms_guard("G-6", if (si$n > 0) "warning" else "info", si$n > 0, FALSE,
    if (si$n == 0) "No simultaneous (same-time) transitions were detected."
    else sprintf(paste("%s simultaneous transition record(s) detected (same participant, same time).",
                       "The Methods text states the handling rule; review whether they should be excluded",
                       "instead of modelled."), ms_fmt_count(si$n)))
  gp <- ctx$gaps
  g[[7]] <- .ms_guard("G-7", if (isTRUE(is.finite(gp$max_gap)) && gp$n_gaps > 0) "warning" else "info",
    gp$n_gaps > 0, FALSE,
    if (gp$n_gaps == 0) "No follow-up gaps were detected between observation intervals."
    else sprintf(paste("%s follow-up gap(s) detected (median %.3g, maximum %.3g time units). State occupancy",
                       "across a gap is carried forward; state the rule and any censoring cut-off in Methods."),
                 ms_fmt_count(gp$n_gaps), gp$median_gap, gp$max_gap))
  g[[8]] <- .ms_guard("G-8", "info", FALSE, FALSE,
    sprintf(paste("Time scale declared as %s (%s). This is the model's main assumption and appears in the",
                  "drafted Methods paragraph."), ctx$clock,
            if (identical(ctx$clock, "forward")) "clock-forward / Markov: the hazard depends on time since baseline"
            else "clock-reset / semi-Markov: the hazard depends on time since entering the current state"))
  ok9 <- isTRUE(ctx$counts_identity_ok)
  g[[9]] <- .ms_guard("G-9", if (ok9) "info" else "critical", !ok9, TRUE,
    if (ok9) "Transition-count table row identity holds for every origin state."
    else "Transition-count table row identity FAILED: destinations + no event does not equal total entering.")
  g[[10]] <- .ms_guard("G-10", "info", FALSE, FALSE,
    paste("Scope: this module fits multistate models to PARTICIPANT-LEVEL data. Cost-effectiveness /",
          "decision-analytic Markov COHORT SIMULATIONS (a transition-probability matrix cycled over a",
          "hypothetical cohort) are a different exercise and are out of scope -- use a health-economic",
          "modelling tool for those."))
  do.call(rbind, g)
}

ms_render_guards_md <- function(guards, force = FALSE, extra = NULL) {
  out <- c("# Multistate guardrail report (PACK V-12: G-1..G-10)", "",
           "Every rule below is traceable to the exemplar corpus; see",
           "`acceptance/exemplars/multistate/PACK.md` section 4 (V-12) for the source line of each.", "")
  for (i in seq_len(nrow(guards))) {
    st <- if (guards$triggered[i]) (if (guards$blocking[i]) "BLOCKING" else "TRIGGERED") else "ok"
    out <- c(out, sprintf("## %s [%s] %s", guards$id[i], guards$severity[i], st), "",
             guards$message[i], "")
  }
  if (!is.null(extra) && length(extra)) out <- c(out, "## Notes", "", extra, "")
  if (any(guards$triggered & guards$blocking)) {
    out <- c(out, if (force) "A blocking rule triggered and --force was given; the draft was produced anyway."
             else "A blocking rule triggered; the draft was withheld.", "")
  }
  out
}

ms_guards_block <- function(guards, force = FALSE) any(guards$triggered & guards$blocking) && !force

# =========================================================================
# W -- Methods / Results / figure legends
# =========================================================================

# W-1: the five elements a multistate Methods paragraph cannot omit (states
# and their type; permitted transitions and which were excluded, with counts;
# the time scale; how the baseline hazards were specified; software plus the
# estimands produced). W-2: past tense, active voice, first person plural.
ms_methods_en <- function(res) {
  msd <- res$msd; sl <- res$state_labels
  st <- apply_var_labels(msd$states, sl)
  tr <- apply_var_labels(msd$transient, sl)
  ab <- apply_var_labels(msd$absorbing, sl)
  # W1 M-1 verbatim: "The model allowed {T} transitions: {list}." -- the count
  # alone is not the sentence the corpus writes (R-11a).
  ord <- ms_transition_order(msd)
  tr_list <- paste(sprintf("%s to %s", apply_var_labels(ord$from, sl), apply_var_labels(ord$to, sl)),
                   collapse = ", ")
  p1 <- sprintf(paste("We fitted a multistate model with %d states (%d transient: %s; %d absorbing: %s).",
                      "The model allowed %d transitions: %s."),
                length(st), length(tr), paste(tr, collapse = ", "), length(ab),
                if (length(ab)) paste(ab, collapse = ", ") else "none", msd$n_trans, tr_list)
  if (!is.null(res$excluded)) {
    p1 <- paste(p1, sprintf(paste("Direct transitions %s were excluded from the model%s."),
                            paste(sprintf("between %s and %s (n = %s)",
                                          apply_var_labels(res$excluded$from, sl),
                                          apply_var_labels(res$excluded$to, sl),
                                          ms_fmt_count(res$excluded$n)), collapse = ", "),
                            if (nzchar(res$exclude_reason %||% "")) paste(", as", res$exclude_reason) else ""))
  }
  p2 <- sprintf(paste("The model used a %s time scale: %s. %s"),
                if (identical(res$clock, "forward")) "clock-forward (Markov)" else "clock-reset (semi-Markov)",
                if (identical(res$clock, "forward"))
                  "transition hazards were indexed by time since study entry"
                else "transition hazards were indexed by time since entry into the current state",
                if (identical(res$clock, "forward"))
                  paste("State occupation probabilities remain consistently estimated by the Aalen-Johansen",
                        "estimator even if the Markov assumption is violated, whereas transition",
                        "probabilities conditional on occupying an intermediate state do not; we therefore",
                        "report state occupation probabilities as the primary absolute-risk quantity.")
                else
                  paste("A clock-reset formulation was adopted because it assumes the time scale depends on",
                        "the time spent in the previous state, which is a clinically interpretable and",
                        "parsimonious relaxation of the Markov assumption."))
  # V-4 ruling 3 (R-1): when the test is actually run, the corpus's only
  # precedent (42640878, quoted verbatim in PACK section 4) reports the verdict
  # AND states the response. The clock-reset justification sentence therefore
  # belongs to the REJECTED branch; before this fix it was emitted
  # unconditionally by --ms-clock reset and never by the test at all.
  mk <- res$markov_test
  if (!is.null(mk)) {
    p2 <- paste(p2, ms_markov_sentence(mk, res$time_units))
  }
  p3 <- sprintf(paste("Baseline transition hazards were %s. %s"), res$baseline_desc, res$estimator_desc)
  p4 <- if (length(res$covars))
    sprintf(paste("Covariate effects on each transition were estimated as transition-specific hazard ratios",
                  "with 95%% confidence intervals, adjusted for %s. Confidence intervals were not adjusted",
                  "for multiple comparisons; interpretation should focus on overall patterns rather than",
                  "isolated significant findings."),
            paste(apply_var_labels(res$covars, res$term_labels), collapse = ", "))
  else "No covariates were modelled; the analysis is descriptive."
  # G-7 (R-4). The guard fired on the demo data and told the user to "state the
  # rule ... in Methods", and then no such sentence was written anywhere. G-6
  # is stated whether or not it triggers; G-7 now behaves the same way.
  p_gap <- ms_gap_sentence(res$gaps, res$time_units)
  # W-1 element 5 requires the software statement to NAME THE ESTIMANDS
  # PRODUCED. The list used to be a fixed sentence, so a run with no covariates
  # claimed transition-specific hazard ratios it had not estimated, one
  # sentence after saying "No covariates were modelled" (R-5).
  est <- c("the number of observed transitions between states")
  if (isTRUE(res$has_hr)) est <- c(est, "transition-specific hazard ratios")
  est <- c(est, sprintf("the probability of occupying each state at %s%s",
                        paste(format(res$times, trim = TRUE), collapse = ", "),
                        if (nzchar(res$time_units)) paste0(" ", res$time_units) else ""))
  if (isTRUE(res$has_los)) est <- c(est, sprintf(
    "the expected time spent in each state over the interval from time zero to %s%s",
    ms_fmt_time(res$horizon), if (nzchar(res$time_units)) paste0(" ", res$time_units) else ""))
  est_txt <- if (length(est) == 1) est else
    paste0(paste(est[-length(est)], collapse = ", "), " and ", est[length(est)])
  p5 <- sprintf("We estimated %s. %s %s", est_txt, res$simult_sentence,
                software_statement(res$software))
  paste(c(p1, p2, p3, p4, p_gap, p5), collapse = " ")
}

# ms_markov_sentence(): V-4 ruling 3, the 42640878 wording kept word for word
# in the rejected branch (PACK section 4 orders this one copied verbatim).
ms_markov_sentence <- function(mk, time_units = "") {
  u <- if (nzchar(time_units)) paste0(" ", time_units) else ""
  head <- sprintf(paste("The Markovian property was assessed using the AUC.test (from the R package",
                        "markovMSM) at %s%s"),
                  paste(format(mk$times, trim = TRUE), collapse = ", "), u)
  if (isTRUE(is.na(mk$holds)) || !length(mk$p_values)) {
    return(paste0(head, " but returned no usable test statistic, so the assumption could not be judged."))
  }
  if (isTRUE(mk$holds)) {
    return(sprintf(paste("%s and held (smallest local test P = %s across %d comparisons; null hypothesis:",
                         "the next state to be visited and the time that occurs only depend on the present",
                         "state and not on any of the previous states visited or the time spent in previous",
                         "states). We therefore retained the Markov ('clock-forward') formulation."),
                   head, format_p(mk$min_p), mk$n_tests))
  }
  sprintf(paste("%s and did not hold (smallest local test P = %s across %d comparisons; null hypothesis:",
                "the next state to be visited and the time that occurs only depend on the present state and",
                "not on any of the previous states visited or the time spent in previous states). Because",
                "the Markov assumption did not hold, we adopted semi-Markov ('clock-reset') models as a",
                "clinically interpretable and parsimonious extension that assumes that the time scale",
                "depends on the time spent in the previous state."),
          head, format_p(mk$min_p), mk$n_tests)
}

# ms_gap_sentence(): G-7's source (41706754) states the carry-forward rule and
# its censoring cut-off in Methods. We state the rule this engine actually
# applied -- carry forward, no cut-off -- rather than a cut-off nobody set.
ms_gap_sentence <- function(gaps, time_units = "") {
  if (is.null(gaps)) return(character(0))
  u <- if (nzchar(time_units)) paste0(" ", time_units) else " time units"
  # A gap is not a length of stay: it is routinely two orders of magnitude
  # smaller than the follow-up unit, and ms_fmt_time()'s one decimal turns a
  # real 0.05-year gap into "0.0 years", which reads as no gap at all. Three
  # significant figures keeps the magnitude visible whatever the time unit is.
  # format(trim = TRUE), not formatC(format = "g"): the latter right-pads to a
  # common width and writes "   2 years" into the middle of a sentence.
  gfmt <- function(x) if (!is.finite(x)) "--" else
    format(signif(x, 3), trim = TRUE, scientific = FALSE)
  if (identical(gaps$kind, "panel")) {
    if (!gaps$n_gaps) return("Every participant contributed a single observation, so no between-visit interval arose.")
    return(sprintf(paste("Observations were made at intervals (median %s%s, maximum %s%s); the state recorded",
                         "at a visit was carried forward until the next recorded state, and no participant was",
                         "censored at a gap."),
                   gfmt(gaps$median_gap), u, gfmt(gaps$max_gap), u))
  }
  if (!gaps$n_gaps) return("No follow-up gaps were detected between a participant's observation intervals.")
  sprintf(paste("%s follow-up gap(s) between a participant's observation intervals were detected (median",
                "%s%s, maximum %s%s); for these gaps the previous state was carried forward until the next",
                "recorded state, and no censoring cut-off was applied."),
          ms_fmt_count(gaps$n_gaps), gfmt(gaps$median_gap), u, gfmt(gaps$max_gap), u)
}

# W-3: two mutually exclusive effect-size sentence shapes; the default is the
# narrative (PLoS Med / Lancet) form because the corpus density is highest
# there (11/28). They must never be mixed inside one manuscript.
ms_effect_sentence <- function(row, phrasing, ci_sep, state_labels = NULL, term_labels = NULL,
                               ref_levels = NULL, first = TRUE) {
  fs <- apply_var_labels(row$from, state_labels); ts <- apply_var_labels(row$to, state_labels)
  cv <- apply_var_labels(row$covariate, term_labels)
  if (identical(phrasing, "juxtaposed")) {
    # R-7. Two things PACK W-3 is explicit about and the old template dropped:
    #   (a) the JAMA sentence names WHICH contrast the HR belongs to -- the
    #       source (41670997) carries the exposure in the caption; a bare
    #       "transition from A to B: HR, 0.68" leaves the reader unable to say
    #       whose hazard ratio it is;
    #   (b) write "hazard ratio [HR]" in full on first mention, then "HR".
    ref <- if (!is.null(ref_levels)) ref_levels[[row$covariate]] %||% NULL else NULL
    subj <- if (identical(row$level, "(per 1 unit)") || !nzchar(row$level %||% ""))
      sprintf("%s (per 1 unit)", cv)
    else if (is.null(ref)) sprintf("%s %s", cv, row$level)
    else sprintf("%s %s vs %s", cv, row$level, ref)
    lab <- if (isTRUE(first)) "hazard ratio [HR]" else "HR"
    return(sprintf("%s, transition from %s to %s: %s, %s; 95%% CI, %s%s%s", subj, fs, ts, lab,
                   ms_fmt_hr(row$estimate), ms_fmt_hr(row$ci_low), ms_ci_sep(ci_sep),
                   ms_fmt_hr(row$ci_high)))
  }
  pct <- abs(row$estimate - 1) * 100
  dir <- if (row$estimate >= 1) "higher" else "lower"
  # The "X% higher hazard rate" narrative form is only readable while the
  # ratio is near 1. Beyond a two-fold change in either direction the
  # percentage stops carrying meaning ("a 35848878% higher hazard rate" was a
  # real output of this template on a 4-event transition), so the sentence
  # falls back to reporting the ratio itself.
  if (!is.finite(pct) || row$estimate > 3 || row$estimate < 1 / 3) {
    return(sprintf(paste("The hazard rate of the transition from %s to %s in the %s %s group was %s times",
                         "that of the reference group (HR %s, 95%% CI [%s,%s])"),
                   fs, ts, cv, row$level, ms_fmt_hr(row$estimate), ms_fmt_hr(row$estimate),
                   ms_fmt_hr(row$ci_low), ms_fmt_hr(row$ci_high)))
  }
  # "a 8% higher" / "a 18% higher" are wrong in the one place this template is
  # meant to read like the source sentence; the article follows the SPOKEN form
  # of the number (8, 11, 18, 80-89 take "an").
  art <- if (grepl("^(8|11|18|8[0-9])$", sprintf("%.0f", pct))) "an" else "a"
  sprintf(paste("Those in the %s %s group had %s %.0f%% %s hazard rate (HR %s, 95%% CI [%s,%s]) of the",
                "transition from %s to %s than the reference group"),
          cv, row$level, art, pct, dir, ms_fmt_hr(row$estimate), ms_fmt_hr(row$ci_low),
          ms_fmt_hr(row$ci_high), fs, ts)
}

# W-4: one Results subsection per origin state, in the corpus's own order
# (transitions first, then probabilities, then time spent).
ms_results_en <- function(res) {
  sl <- res$state_labels; tc <- res$tc; msd <- res$msd
  out <- character(0)
  out <- c(out, "### Observed transitions", "")
  if (tc$kind == "exact") {
    lines <- character(0)
    for (i in seq_along(msd$states)) {
      if (tc$total[i] == 0) next
      dests <- which(tc$counts[i, ] > 0)
      if (!length(dests)) next
      lines <- c(lines, sprintf("Of the %s participants entering %s, %s.", ms_fmt_count(tc$total[i]),
                                apply_var_labels(msd$states[i], sl),
                                paste(sprintf("%s (%s) moved to %s", ms_fmt_count(tc$counts[i, dests]),
                                              # R-11c: PACK W-5's "<1%" rule is a
                                              # property of the number, not of the
                                              # table -- the same count was written
                                              # "1 (<1%)" in T-1 and "1 (0.2%)" here.
                                              ms_fmt_pct_w5(tc$counts[i, dests] / tc$total[i]),
                                              apply_var_labels(msd$states[dests], sl)), collapse = ", ")))
    }
    out <- c(out, paste(lines, collapse = " "), "")
  } else {
    out <- c(out, sprintf(paste("%s participants contributed %s consecutive observation pairs; the observed",
                                "transitions between states are shown in the transition-count table."),
                          ms_fmt_count(tc$n_subjects), ms_fmt_count(tc$n_pairs)), "")
  }
  pr <- ms_progression_sentence(tc, msd, sl)
  if (length(pr)) out <- c(out, pr, "")
  if (nrow(res$hr)) {
    n_written <- 0L
    for (fs in unique(res$hr$from)) {
      out <- c(out, sprintf("### Rates of transition from %s", apply_var_labels(fs, sl)), "")
      full <- res$hr[res$hr$from == fs, , drop = FALSE]
      sub <- full
      # Sparse transitions (guard G-3) are kept out of the highlighted
      # sentences: they have the largest |log HR| almost by construction and
      # would otherwise always be the three estimates the Results paragraph
      # picks out, which is the opposite of what G-3 asks for.
      sparse_here <- character(0)
      if (length(res$sparse_transitions)) {
        keep <- !(sub$transition %in% res$sparse_transitions)
        sparse_here <- unique(sub$transition[!keep])
        if (any(keep)) sub <- sub[keep, , drop = FALSE]
      }
      degen_here <- unique(full$transition[full$degenerate %in% TRUE])
      sub <- sub[!(sub$degenerate %in% TRUE), , drop = FALSE]
      sub <- sub[order(-abs(log(pmax(sub$estimate, 1e-12)))), , drop = FALSE]
      if (nrow(sub)) {
        sent <- vapply(seq_len(min(3, nrow(sub))), function(i) {
          s <- ms_effect_sentence(sub[i, ], res$effect_phrasing, res$ci_sep, sl, res$term_labels,
                                  res$ref_levels, first = (n_written + i) == 1L)
          s
        }, character(1))
        n_written <- n_written + length(sent)
        out <- c(out, paste0(paste(sent, collapse = ". "), "."), "")
      }
      # R-10a. W2 R-3 marks this sentence copy-verbatim and PACK V-12 G-3 requires it
      # in the Results subsection for the origin state concerned, not only in
      # the table footnote. Silently dropping the sparse transition from the
      # highlighted sentences is right; saying nothing about it is not.
      drop_list <- unique(c(sparse_here, setdiff(degen_here, sparse_here)))
      if (length(drop_list)) {
        out <- c(out, sprintf(paste("Due to the relatively small number of participants making the %s",
                                    "transition(s), the CIs for the transition HRs are wide, and no clear",
                                    "patterns are observed for them (see Table 2)."),
                              paste(drop_list, collapse = ", ")), "")
      }
      if (fs %in% res$intermediate) {
        out <- c(out, paste("These hazard ratios are conditional on a post-baseline variable (having reached",
                            "this state) and should be interpreted with caution."), "")
      }
    }
  }
  out <- c(out, sprintf("### Probability of being in each state over %s%s", ms_fmt_time(res$horizon),
                        if (nzchar(res$time_units)) paste0(" ", res$time_units) else ""), "")
  fs0 <- res$primary_from
  hz <- max(res$times)
  pr <- res$occ[res$occ$from_state == fs0 & abs(res$occ$time - hz) < 1e-9, , drop = FALSE]
  if (nrow(pr)) {
    out <- c(out, sprintf(paste("Among participants starting in %s, the estimated probability of being in each",
                                "state at %s%s was %s. These probabilities sum to 1 at every time point by",
                                "construction."), apply_var_labels(fs0, sl), format(hz, trim = TRUE),
                          if (nzchar(res$time_units)) paste0(" ", res$time_units) else "",
                          paste(sprintf("%s %s", ms_fmt_pct(pr$prob), apply_var_labels(pr$state, sl)),
                                collapse = ", ")), "")
  }
  if (!is.null(res$los_by_group)) {
    out <- c(out, "### Time spent in each state", "")
    l1 <- res$los_by_group[[1]]
    out <- c(out, sprintf(paste("Over the interval from time zero to %s%s, starting from %s, participants",
                                "spent on average %s. %s"),
                          ms_fmt_time(res$horizon), if (nzchar(res$time_units)) paste0(" ", res$time_units) else "",
                          apply_var_labels(fs0, sl),
                          paste(sprintf("%s%s in %s", ms_fmt_time(l1$los),
                                        if (nzchar(res$time_units)) paste0(" ", res$time_units) else "",
                                        apply_var_labels(l1$state, sl)), collapse = ", "),
                          # R-5: the same fixed sentence promised hazard ratios
                          # in a run that had none.
                          if (isTRUE(res$has_hr))
                            paste("Because absolute measures such as state occupation probabilities and mean",
                                  "length of stay do not depend on a proportional-hazards assumption, they are",
                                  "reported alongside the transition-specific hazard ratios rather than in",
                                  "place of them.")
                          else
                            paste("Absolute measures such as state occupation probabilities and mean length of",
                                  "stay do not depend on a proportional-hazards assumption, which is why they",
                                  "carry this descriptive analysis on their own.")), "")
  }
  paste(out, collapse = "\n")
}

# ms_progression_sentence(): W2 R-1 (41670997, verbatim) reports PROGRESSION and
# REVERSION separately, with counts, shares and the most common transition of
# each -- the structure a reversible model needs and the one this module's two
# demo shapes both have. The old paragraph enumerated origin states flatly and
# said nothing about direction (R-10b). Direction is read off the state order,
# which PACK F-1 already defines as increasing severity.
ms_progression_sentence <- function(tc, msd, state_labels = NULL) {
  m <- tc$counts
  if (tc$kind == "panel") diag(m) <- 0L
  nS <- length(msd$states)
  if (nS < 2) return(character(0))
  idx <- which(m > 0, arr.ind = TRUE)
  if (!nrow(idx)) return(character(0))
  idx <- idx[idx[, 1] != idx[, 2], , drop = FALSE]
  if (!nrow(idx)) return(character(0))
  n <- m[idx]
  fwd <- idx[, 2] > idx[, 1]
  tot <- sum(n)
  lab <- function(k) sprintf("%s to %s", apply_var_labels(msd$states[idx[k, 1]], state_labels),
                             apply_var_labels(msd$states[idx[k, 2]], state_labels))
  # "n (p%)" without nesting a second pair of parentheses inside the first.
  npct <- function(x) sprintf("%s, %s", ms_fmt_count(x), ms_fmt_pct_w5(x / tot))
  top <- function(sel) {
    if (!any(sel)) return(NULL)
    k <- which(sel)[which.max(n[sel])]
    sprintf("%s (%s)", lab(k), npct(n[k]))
  }
  unit <- if (tc$kind == "panel") "observation pairs that changed state" else "observed transitions"
  parts <- character(0)
  if (any(fwd)) {
    parts <- c(parts, sprintf("Progression events accounted for %s of the %s %s%s",
                              npct(sum(n[fwd])), ms_fmt_count(tot), unit,
                              if (!is.null(top(fwd))) sprintf(", most commonly %s", top(fwd)) else ""))
  }
  if (any(!fwd)) {
    parts <- c(parts, sprintf("reversions to a less severe state for %s%s",
                              npct(sum(n[!fwd])),
                              if (!is.null(top(!fwd))) sprintf(", most commonly %s", top(!fwd)) else ""))
  } else {
    parts <- c(parts, "no reversion to a less severe state was observed")
  }
  paste0(paste(parts, collapse = ", and "), ".")
}

# R-6. The legend generator used to emit exactly two captions, and the second
# one recited 40315144's STACKED-plot definition whatever --occprob-style had
# actually drawn -- so a difference curve was captioned as a stacked area plot.
# Every figure the run can produce now has its own caption, taken from the
# verbatim/W3 template for that figure type.
ms_legends_en <- function(res) {
  sl <- res$state_labels
  st <- paste(apply_var_labels(res$msd$states, sl), collapse = ", ")
  n <- 0L
  fig <- function(txt) { n <<- n + 1L; sprintf("**Figure %d. %s", n, txt) }
  out <- fig(sprintf(paste("State transition diagram.** Boxes are the model's states (%s); arrows are the",
                           "%d permitted transitions. %sStates are ordered left to right by increasing",
                           "severity with the absorbing state(s) on the right."), st, res$msd$n_trans,
                     if (res$arrow_counts) "Numbers on the arrows are the observed transition counts (row percentages of those entering the origin state). " else ""))
  ord <- res$stack_order
  # PACK F-2's own reason for making --stack-order user-controllable is that a
  # deliberate order lets adjacent bands be read as a composite quantity
  # (38762731), and 41247715 Fig 3 shows the caption sentence that says so by
  # name. Without an explicit order there is no composite to name, so the
  # generic sentence stays.
  composite <- if (length(ord) >= 2) {
    d <- apply_var_labels(ord, sl)
    sprintf(paste("The bands are stacked in the order %s, so the combined height of %s and %s is the",
                  "probability of being in either state."), paste(d, collapse = ", "), d[1], d[2])
  } else {
    "Adjacent bands may be read together as the probability of the corresponding composite state."
  }
  occ <- switch(res$occprob_style,
    lines = paste("State occupation probabilities.** Each line is the probability of being in one state at",
                  "each follow-up time. The lines are not stacked: at any time point they sum to 1 across",
                  "all states."),
    contrast = sprintf(paste("Contrast in state occupation probabilities.** Difference in probabilities and",
                             "associated 95%% confidence interval of being in each health state for %s versus",
                             "%s (reference). A difference of zero means the two groups occupy that state",
                             "with equal probability. The shaded difference band is a normal approximation:",
                             "it combines the standard errors of the two groups' occupation probabilities",
                             "(difference +/- 1.96 x the square root of the summed squared standard errors),",
                             "and where an engine reports only a simulation interval for each group, each",
                             "group's standard error is back-derived from that interval's width."),
                       res$contrast_groups[1] %||% "group A", res$contrast_groups[2] %||% "group B"),
    paste("Stacked state occupation probabilities.** A stacked probability plot represents the repartition",
          "of each state throughout the entire follow-up. At each time point, the difference between two",
          "adjacent lines represents the probability of being in a particular state; the bands sum to 1 at",
          "every time point.", composite))
  out <- c(out, fig(occ))
  if (isTRUE(res$has_forest)) {
    out <- c(out, fig(paste("Transition-specific hazard ratios.** Each panel shows the hazard ratios for the",
                            "transitions INTO one destination state, labelled by covariate, level and origin",
                            "state. Estimated HRs are shown by filled squares, with the associated 95% CIs",
                            "represented by horizontal bands on a logarithmic axis; an open diamond with an",
                            "out-of-range bar marks an estimate the model could not bound.")))
  }
  if (isTRUE(res$has_swimmer)) {
    out <- c(out, fig(sprintf(paste("Individual state trajectories.** Each horizontal line corresponds to the",
                                    "possible follow-up for one participant. The dotted line represents the",
                                    "follow-up period before entering %s, the solid line the period in it, and",
                                    "the dashed line the period after leaving it. The blue point marks entry,",
                                    "the red point marks exit, and the black point marks a final event."),
                              apply_var_labels(res$swimmer_target %||% res$msd$transient[1], sl))))
  }
  if (isTRUE(res$has_sankey)) {
    out <- c(out, fig(paste("Sankey diagram showing the start and end states of all consecutive",
                            "transitions.** The width of each flow is proportional to the number of",
                            "participants transitioning between states.")))
  }
  out
}
