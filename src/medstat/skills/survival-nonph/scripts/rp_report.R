#!/usr/bin/env Rscript
# rp_report.R -- rendering layer for the Royston-Parmar second engine:
# tables (PACK section T), figures (section F), drafted prose (section W) and
# the appendix-D rule guardrail report (RP-01..RP-12). ASCII only on purpose.
#
# Every table skeleton, every figure element and every sentence in this file
# is copied from acceptance/exemplars/flexparam-survival/PACK.md, which copied
# them from the 12 A-layer exemplars. Nothing here is invented wording.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ------------------------------------------------------- number formatting ---
# PACK T-7, measured on the A layer and copied verbatim:
#   HR / EHR and their CI   -> 2 decimals
#   survival / relative survival / net survival / cure fraction -> 1 decimal
#                              PERCENT (never a proportion; the R packages
#                              return proportions, so x100 happens here)
#   P values                -> no leading zero (JAMA / IJE house style)
#   thousands separator     -> a narrow space, never a comma
rp_fmt_ratio <- function(x, digits = 2) {
  vapply(x, function(v) if (!is.finite(v)) "--" else formatC(v, format = "f", digits = digits), character(1))
}
rp_fmt_pct <- function(x, digits = 1) {
  vapply(x, function(v) if (!is.finite(v)) "--" else formatC(100 * v, format = "f", digits = digits), character(1))
}
#' rp_fmt_p(): "P < .05" / "P = .03" -- no leading zero, the house style of
#' every A-layer journal that printed a P value at all (PACK T-7).
rp_fmt_p <- function(p, eq = TRUE) {
  vapply(p, function(v) {
    if (!is.finite(v)) return("--")
    if (v < 0.001) return(if (eq) "P < .001" else "<.001")
    s <- sub("^0\\.", ".", formatC(v, format = "f", digits = 3))
    if (eq) paste0("P = ", s) else s
  }, character(1))
}
#' rp_fmt_n(): a narrow space as the thousands separator (PACK T-7:
#' "171 609", "1 490 829"; four-digit numbers take no separator at all).
rp_fmt_n <- function(n) {
  vapply(n, function(v) {
    if (!is.finite(v)) return("--")
    v <- as.integer(round(v))
    if (abs(v) < 10000) return(as.character(v))
    s <- formatC(v, format = "d", big.mark = " ")
    s
  }, character(1))
}
#' rp_ci(): PACK V-9 -- the separator is a per-journal switch, never a hard
#' rule (the exemplars disagree inside a single journal and even inside a
#' single paper), so S3 may not open a revision item about it.
rp_ci <- function(lo, hi, fmt = rp_fmt_ratio, sep = "dash", brackets = "round", label = TRUE, digits = 2,
                  suffix = "") {
  s <- switch(sep, to = " to ", comma = ", ", "-")
  open <- if (identical(brackets, "square")) "[" else "("
  close <- if (identical(brackets, "square")) "]" else ")"
  lab <- if (label) "95% CI" else ""
  inner <- paste0(fmt(lo, digits), suffix, s, fmt(hi, digits), suffix)
  if (nzchar(lab)) {
    if (identical(sep, "comma")) paste0(open, lab, " ", inner, close)
    else paste0(open, lab, ", ", inner, close)
  } else paste0(open, inner, close)
}
#' rp_ci_bare(): the same interval with its outermost brackets removed, for
#' sentences that supply their own parentheses (PACK W-5's
#' "({t} year: {HR}, {L}-{U})" slice form). Both brackets have to come off --
#' stripping only the first is how the drafted prose ended up with a stray
#' closing parenthesis after every interval.
rp_ci_bare <- function(...) {
  x <- rp_ci(...)
  # NOT a bracket expression: POSIX ERE (which sub() uses without perl=TRUE)
  # gives backslash no special meaning INSIDE [...], so "[)\\]]$" parses as the
  # class {')', '\'} followed by a literal ']' and never matches anything --
  # which is how a stray closing parenthesis survived into every interval in
  # the drafted prose. Alternation outside a class behaves as intended.
  sub("\\)$|\\]$", "", sub("^\\(|^\\[", "", x))
}

#' rp_curve_shape(): the SHAPE noun for the W-5 sentence. PACK W-5's
#' vocabulary supplies exactly three shape nouns -- L-shaped, U-shaped
#' parabola, bell-shaped parabola -- and this function returns one of those or
#' "essentially flat"; it never invents a fourth. The two remaining entries in
#' W-5's vocabulary ("plateaued but remained elevated", "plateaued thereafter
#' with increasingly degrading precision") are not shapes, they are the
#' PLATEAU CLAUSE, so they live in rp_plateau_phrase() below rather than being
#' returned from here.
#' .rp_shape_interior(): the part of an HR(t) curve a shape word may be read
#' off. A Royston-Parmar CI band widens without bound as t approaches the first
#' event time, and the point estimate is unstable with it -- S3 measured a
#' monotone L-shaped decay (true HR(t) = 2.6 exp(-0.45t)) being called
#' "bell-shaped parabola" purely because of the first TWO of 200 grid points
#' (t = 0.01, HR 2.07, CI 0.55-7.76). The figure already refuses to scale
#' itself on that segment (rp_fig_hrt(), PACK F-1 rule 7, quantile 0.03); this
#' applies the SAME cut to the word, so the picture and the sentence describe
#' the same curve.
.rp_shape_interior <- function(curve, q = 0.03, width_factor = 5) {
  n <- nrow(curve)
  if (is.null(n) || n < 10) return(curve)
  keep <- curve$time >= stats::quantile(curve$time, q, na.rm = TRUE)
  if (all(c("ci_low", "ci_high") %in% names(curve))) {
    w <- curve$ci_high - curve$ci_low
    med <- stats::median(w[is.finite(w)], na.rm = TRUE)
    if (is.finite(med) && med > 0) keep <- keep & is.finite(w) & w <= width_factor * med
  }
  if (sum(keep) < 10) return(curve)
  curve[keep, , drop = FALSE]
}

rp_curve_shape <- function(curve) {
  curve <- .rp_shape_interior(curve)
  h <- curve$hr
  if (!length(h) || any(!is.finite(h))) return("time-dependent")
  n <- length(h); first <- h[1]; last <- h[n]; mx <- which.max(h); mn <- which.min(h)
  early <- mean(h[seq_len(max(1, floor(n / 3)))])
  late <- mean(h[seq(ceiling(2 * n / 3), n)])
  if (mx > 1 && mx < n && h[mx] > max(first, last) * 1.05) return("bell-shaped parabola")
  if (mn > 1 && mn < n && h[mn] < min(first, last) * 0.95) return("U-shaped parabola")
  if (early > late * 1.1 || early * 1.1 < late) return("L-shaped")
  "essentially flat"
}

#' .rp_shape_adj(): the ATTRIBUTIVE form of a shape noun, for the
#' "generally {X} aHR curves" slot. W-5 uses "parabola" as a NOUN ("with a
#' U-shaped parabola, but 95% CIs included the null"), not as a modifier, so
#' putting the full noun phrase in front of "curves" produces the
#' ungrammatical "generally bell-shaped parabola aHR curves". The vocabulary
#' itself is unchanged -- only the grammatical slot differs.
.rp_shape_adj <- function(shape) sub(" parabola$", "", shape)

#' rp_plateau_phrase(): W-5's two plateau clauses, and a real fork between
#' them. The exemplar writes "plateaued but remained elevated thereafter" for
#' preeclampsia, whose CI band stays tight, and "plateaued thereafter with
#' increasingly degrading precision" for stillbirth, whose band visibly widens
#' as events run out. The distinguishing feature is therefore the CI WIDTH over
#' late follow-up, not the point estimate -- which is why this is a separate
#' function from rp_curve_shape() and reads different columns.
#' A THIRD input, added by S4 on S3 finding R-12: whether the late interval
#' still excludes the null. "remained elevated" is a claim about the interval,
#' not about the point estimate, and W-5 only ever writes it for preeclampsia,
#' whose CI excludes 1. The stillbirth curve, whose late slice is
#' 1.10 (0.80-1.53), gets the degrading-precision clause instead. S3 measured
#' this engine writing "plateaued but remained elevated" over a 10-year slice
#' of 1.10 (0.80-1.53) -- the exemplar's own counter-example, verbatim.
rp_plateau_phrase <- function(curve, widen_factor = 1.5, null_value = 1, slices = NULL) {
  fallback <- "plateaued but remained elevated"
  degrading <- "plateaued thereafter with increasingly degrading precision"
  if (is.null(curve) || !nrow(curve) || !all(c("ci_low", "ci_high") %in% names(curve))) return(fallback)
  n <- nrow(curve)
  if (n < 6) return(fallback)
  w <- curve$ci_high - curve$ci_low
  mid <- w[seq(ceiling(n / 3), floor(2 * n / 3))]
  late <- w[seq(ceiling(2 * n / 3), n)]
  # the interval the READER is shown at the end of follow-up: the last reported
  # slice when there is one, otherwise the curve's own end point
  end_lo <- utils::tail(curve$ci_low, 1); end_hi <- utils::tail(curve$ci_high, 1)
  if (!is.null(slices) && nrow(slices) && all(c("ci_low", "ci_high") %in% names(slices))) {
    j <- which.max(slices$time)
    end_lo <- slices$ci_low[j]; end_hi <- slices$ci_high[j]
  }
  crosses_null <- is.finite(end_lo) && is.finite(end_hi) && end_lo <= null_value && end_hi >= null_value
  if (crosses_null) return(degrading)
  if (!all(is.finite(c(mid, late))) || !length(mid) || !length(late)) return(fallback)
  if (mean(mid) > 0 && mean(late) > widen_factor * mean(mid)) degrading else fallback
}

# =============================================================== T tables ====

#' rp_table_main(): PACK T-1 -- the most complete main table in the A layer
#' (42440318 Table 3): the constant ratio, whether it is time-varying, and
#' the absolute-scale contrast at fixed follow-up times, side by side.
#' Under a relative survival fit the ratio column head becomes "EHR"
#' (appendix D rule 8 / PACK V-6).
#' @param term_labels named character vector mapping a model term to the name a
#'   reader sees. SKILL.md advertises --labels for "prose, figures and table
#'   term columns", and S3 caught the term column printing raw column names
#'   (`trt`, `stagecode`) under a title that already said "Adjuvant therapy".
#' @param slices may now carry a `term` column. Every exposure contrast fills
#'   ITS OWN row: with a four-level exposure the S3 build wrote the last
#'   level's time slices into row 1, so the `stageRegional` row showed the
#'   `stageMissing` number.
rp_table_main <- function(coef_tab, slices, ratio_label, ci_opts, time_unit = "",
                          time_varying = FALSE, exposure_label = "the exposure",
                          term_labels = NULL) {
  .lab <- function(x) if (is.null(term_labels)) x else
    vapply(as.character(x), function(k) term_labels[[k]] %||% k, character(1), USE.NAMES = FALSE)
  ratio_txt <- paste0(rp_fmt_ratio(coef_tab$hr), " ",
                      rp_ci(coef_tab$ci_low, coef_tab$ci_high, sep = ci_opts$sep, brackets = ci_opts$brackets, label = FALSE))
  se_txt <- rp_fmt_ratio(coef_tab$se, 2)
  has_sl <- !is.null(slices) && nrow(slices)
  sl_term <- if (has_sl && "term" %in% names(slices)) as.character(slices$term) else
    rep(coef_tab$term[1], if (has_sl) nrow(slices) else 0)
  # PACK T-1's most-worth-copying convention: a term WITH a time-varying ratio
  # does not get a single point estimate -- it gets a RANGE, and the
  # main-effect SE of a model that also carries time-dependent spline terms
  # does not describe that range, so it is left blank.
  if (isTRUE(time_varying) && has_sl) {
    for (i in seq_len(nrow(coef_tab))) {
      k <- sl_term == coef_tab$term[i]
      if (!any(k)) next
      ratio_txt[i] <- sprintf("Time-varying (range %s-%s)",
                              rp_fmt_ratio(min(slices$hr[k])), rp_fmt_ratio(max(slices$hr[k])))
      se_txt[i] <- "--"
    }
  }
  out <- data.frame(Term = .lab(coef_tab$term),
                    `Estimate (95% CI)` = ratio_txt,
                    SE = se_txt,
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[2] <- sprintf("%s, Estimate (95%% CI)", ratio_label$abbr)
  if (has_sl) {
    for (tt in sort(unique(slices$time))) {
      proj <- any(slices$is_projection[slices$time == tt])
      cn <- sprintf("%s%s", .rp_unit(tt, time_unit), if (proj) " (projection)" else "")
      out[[cn]] <- vapply(seq_len(nrow(coef_tab)), function(i) {
        r <- slices[slices$time == tt & sl_term == coef_tab$term[i], , drop = FALSE]
        if (!nrow(r)) return("--")
        paste0(rp_fmt_ratio(r$hr[1]), " ",
               rp_ci(r$ci_low[1], r$ci_high[1], sep = ci_opts$sep,
                     brackets = ci_opts$brackets, label = FALSE))
      }, character(1))
    }
  }
  out
}

#' rp_table_timevarying(): PACK T-2 (42440318 Table 2) -- the companion
#' summary that sorts terms into "time-varying" and "non-time-varying
#' increased" columns and gives a RANGE for the former.
rp_table_timevarying <- function(exposure_label, time_varying, slices, itest_p, ratio_label) {
  rng <- if (!is.null(slices) && nrow(slices)) sprintf("%s-%s", rp_fmt_ratio(min(slices$hr)), rp_fmt_ratio(max(slices$hr))) else "--"
  data.frame(
    Exposure = exposure_label,
    `Terms with time-varying association` = if (time_varying) exposure_label else "None",
    `Terms with non-time-varying association` = if (time_varying) "None" else exposure_label,
    `Range, hazard ratios` = rng,
    `P for time-varying association` = rp_fmt_p(itest_p, eq = FALSE),
    check.names = FALSE, stringsAsFactors = FALSE)[, , drop = FALSE] -> out
  names(out)[4] <- sprintf("Range, %s", tolower(ratio_label$long_plural))
  out
}

#' rp_table_survival(): PACK T-3 -- the population-registry relative / net
#' survival table. Percentages, one decimal, values above 100 reported as
#' they come (appendix D rule 11), "Missing" kept as its own row when the
#' data has one.
rp_table_survival <- function(slices, ci_opts, label, level_names = NULL, n_by_level = NULL, time_unit = "") {
  lv <- unique(slices$level)
  times <- sort(unique(slices$time))
  disp_lv <- if (is.null(level_names)) lv else vapply(lv, function(x) level_names[[as.character(x)]] %||% as.character(x), character(1))
  out <- data.frame(Stratum = disp_lv, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(n_by_level)) out[["No. of cases"]] <- rp_fmt_n(n_by_level[as.character(lv)])
  for (tt in times) {
    proj <- any(slices$is_projection[slices$time == tt])
    cn <- sprintf("%s, %% (95%% CI)%s", .rp_unit(tt, time_unit),
                  if (proj) " [projection]" else "")
    vals <- vapply(lv, function(l) {
      r <- slices[slices$level == l & slices$time == tt, ]
      if (!nrow(r)) return("--")
      paste0(rp_fmt_pct(r$surv[1]), " ",
             rp_ci(r$ci_low[1], r$ci_high[1], fmt = function(x, d) rp_fmt_pct(x, 1),
                   sep = ci_opts$sep, brackets = ci_opts$brackets, label = FALSE))
    }, character(1))
    out[[cn]] <- vals
  }
  attr(out, "label") <- label
  out
}

#' rp_table_relsurv_nonparam(): PACK T-3 applied to the NON-parametric route.
#' The S3 build shipped this as a long table (`Stratum | Time | No. at risk |
#' No. of events | RS%`) whose strata printed as `stagecode=3`, in the same run
#' whose model-based Table 3 printed `Missing` -- two tables, one data set, two
#' names for the same row. T-3's skeleton is one row per stratum with the time
#' points as COLUMNS, and --level-labels applies here exactly as it does there.
rp_table_relsurv_nonparam <- function(np_tab, ci_opts, label, exposure = NULL,
                                      level_names = NULL, n_by_level = NULL, time_unit = "") {
  raw <- as.character(np_tab$group)
  # relsurv names its strata "<var>=<level>"; the level is what --level-labels
  # is keyed on, so the prefix comes off before the lookup
  lvl <- sub("^[^=]*=", "", raw)
  lvl <- trimws(lvl)
  keys <- unique(raw)
  disp <- vapply(keys, function(k) {
    l <- trimws(sub("^[^=]*=", "", k))
    if (identical(k, "Overall")) return("Overall")
    if (!is.null(level_names) && !is.null(level_names[[l]])) unname(level_names[[l]]) else l
  }, character(1), USE.NAMES = FALSE)
  out <- data.frame(Stratum = disp, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(n_by_level)) {
    lv_keys <- trimws(sub("^[^=]*=", "", keys))
    n_v <- suppressWarnings(as.integer(n_by_level[lv_keys]))
    if (any(is.finite(n_v))) out[["No. of cases"]] <- rp_fmt_n(n_v)
  }
  times <- sort(unique(np_tab$time))
  for (tt in times) {
    cn <- sprintf("%s, %% (95%% CI)", .rp_unit(tt, time_unit))
    out[[cn]] <- vapply(keys, function(k) {
      r <- np_tab[raw == k & np_tab$time == tt, , drop = FALSE]
      if (!nrow(r)) return("--")
      paste0(rp_fmt_pct(r$surv[1]), " ",
             rp_ci(r$ci_low[1], r$ci_high[1], fmt = function(x, d) rp_fmt_pct(x, 1),
                   sep = ci_opts$sep, brackets = ci_opts$brackets, label = FALSE))
    }, character(1), USE.NAMES = FALSE)
  }
  cn_risk <- sprintf("No. at risk at %s", .rp_unit(max(times), time_unit))
  out[[cn_risk]] <- vapply(keys, function(k) {
    r <- np_tab[raw == k & np_tab$time == max(times), , drop = FALSE]
    if (!nrow(r)) "--" else rp_fmt_n(r$n_risk[1])
  }, character(1), USE.NAMES = FALSE)
  attr(out, "label") <- label
  out
}

#' rp_table_cure(): PACK T-5 (40991150) -- N, survival (at mean covariate values) at the
#' reporting times, and the cure fraction with its CI. Long-term time points
#' beyond observed follow-up carry an explicit projection marker
#' (appendix D rule 12).
rp_table_cure <- function(cf_table, surv_slices, ci_opts, n_by_level, level_names = NULL,
                          time_unit = "", max_observed = Inf, aac = NULL) {
  lv <- cf_table$level
  disp_lv <- if (is.null(level_names)) lv else vapply(lv, function(x) level_names[[as.character(x)]] %||% as.character(x), character(1))
  out <- data.frame(Group = disp_lv, N = rp_fmt_n(n_by_level[as.character(lv)]),
                    stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(surv_slices) && nrow(surv_slices)) {
    for (tt in sort(unique(surv_slices$time))) {
      proj <- tt > max_observed
      # T-5's skeleton head is "{SS} 1-y, % (95% CI)" and T-1's requirement is
      # "every number carries a 95% CI". S3 caught these three columns shipping
      # as bare percentages while cure_curves.csv already held the bounds.
      has_ci <- all(c("ci_low", "ci_high") %in% names(surv_slices))
      cn <- sprintf("SS %s, %%%s%s", .rp_unit(tt, time_unit),
                    if (has_ci) " (95% CI)" else "",
                    if (proj) " [projection]" else "")
      out[[cn]] <- vapply(lv, function(l) {
        r <- surv_slices[surv_slices$level == as.character(l) & surv_slices$time == tt, ]
        if (!nrow(r)) return("--")
        if (!has_ci || !is.finite(r$ci_low[1]) || !is.finite(r$ci_high[1])) return(rp_fmt_pct(r$surv[1]))
        paste0(rp_fmt_pct(r$surv[1]), " ",
               rp_ci(r$ci_low[1], r$ci_high[1], fmt = function(x, d) rp_fmt_pct(x, 1),
                     sep = ci_opts$sep, brackets = ci_opts$brackets, label = FALSE))
      }, character(1))
    }
  }
  if (!is.null(aac) && nrow(aac)) {
    # T-5's AAC_S column: 2 decimals, per PACK T-7's "annual average change"
    # row (A07 prints 0.71 / 0.74 / 0.57)
    out[[sprintf("AAC_S, %%/%s (95%% CI)", if (nzchar(time_unit)) sub("s$", "", time_unit) else "unit")]] <-
      vapply(lv, function(l) {
        r <- aac[aac$level == as.character(l), , drop = FALSE]
        if (!nrow(r) || !is.finite(r$aac[1])) return("--")
        if (!is.finite(r$ci_low[1]) || !is.finite(r$ci_high[1])) return(rp_fmt_ratio(r$aac[1]))
        paste0(rp_fmt_ratio(r$aac[1]), " ",
               rp_ci(r$ci_low[1], r$ci_high[1], sep = ci_opts$sep, brackets = ci_opts$brackets, label = TRUE))
      }, character(1))
  }
  out[["CF, % (95% CI)"]] <- paste0(rp_fmt_pct(cf_table$cf), " ",
                                    rp_ci(cf_table$ci_low, cf_table$ci_high,
                                          fmt = function(x, d) rp_fmt_pct(x, 1),
                                          sep = ci_opts$sep, brackets = ci_opts$brackets, label = TRUE))
  out
}

#' rp_table_cure_extras(): PACK T-4 Table C -- time to cure and cure
#' prevalence. TTC beyond the horizon prints ">{horizon}", never NA
#' (T-4 first bullet).
rp_table_cure_extras <- function(ttc, prevalence, level_names = NULL, time_unit = "") {
  lv <- ttc$level
  disp_lv <- if (is.null(level_names)) lv else vapply(lv, function(x) level_names[[as.character(x)]] %||% as.character(x), character(1))
  out <- data.frame(Group = disp_lv,
                    `TTC` = ttc$ttc_display, stringsAsFactors = FALSE, check.names = FALSE)
  names(out)[2] <- sprintf("TTC%s", if (nzchar(time_unit)) sprintf(", %s", time_unit) else "")
  if (!is.null(prevalence) && nrow(prevalence)) {
    for (tt in sort(unique(prevalence$time))) {
      cn <- sprintf("Cure prevalence among those alive at %s, %%", .rp_unit(tt, time_unit))
      out[[cn]] <- vapply(lv, function(l) {
        r <- prevalence[prevalence$level == as.character(l) & prevalence$time == tt, ]
        if (!nrow(r)) "--" else rp_fmt_pct(r$cure_prevalence[1])
      }, character(1))
    }
  }
  out
}

.rp_num <- function(x) {
  vapply(x, function(v) if (!is.finite(v)) "--" else if (abs(v - round(v)) < 1e-8) as.character(as.integer(round(v)))
         else formatC(v, format = "f", digits = 1), character(1))
}
#' .rp_unit(): a time value with its unit word attached, de-pluralised at 1
#' ("1 year", not "1 years"). Every place a bare time number reaches a reader
#' -- table column heads, Methods, Results, figure captions -- goes through
#' this one function, so a run cannot say "1 years" in one artefact and
#' "1 year" in the next.
.rp_unit <- function(x, unit) {
  n <- .rp_num(x)
  if (is.null(unit) || !nzchar(unit)) return(n)
  vapply(seq_along(n), function(i) {
    u <- unit
    if (is.finite(x[i]) && abs(x[i] - 1) < 1e-9 && grepl("s$", u)) u <- sub("s$", "", u)
    paste(n[i], u)
  }, character(1))
}
#' .rp_unit_adj(): the ATTRIBUTIVE form -- "5-year conditional survival", not
#' "5 years conditional survival". English hyphenates and singularises a
#' measurement used as a modifier; PACK W-4 quotes it that way ("5-year
#' conditional net survival").
.rp_unit_adj <- function(x, unit) {
  n <- .rp_num(x)
  if (is.null(unit) || !nzchar(unit)) return(sprintf("%s-unit", n))
  sprintf("%s-%s", n, sub("s$", "", unit))
}

# =============================================================== F figures ===

#' .rp_wrap(): a long subtitle is wrapped, never allowed to run off the right
#' edge of the canvas. Measured defect: "Royston-Parmar model, 4 d.f. baseline
#' / 2 d.f. time-dependent; adjusted for age and sex" was clipped mid-word on
#' the 7-inch survival figure, which has a wide left margin for the
#' numbers-at-risk row labels.
.rp_wrap <- function(s, width = 72) {
  if (is.null(s) || !length(s) || !nzchar(s)) return(s)
  paste(strwrap(s, width = width), collapse = "\n")
}

#' rp_fig_hrt(): PACK F-1, the signature figure. Element by element:
#'   1. y axis titled "Hazard Ratio" (or "Excess Hazard Ratio"), NO
#'      "log scale" in the title even when the scale is a ratio scale;
#'   2. ratio-type tick spacing by default (0.1 steps below 1.0, 0.2 above --
#'      IJE 39191479), --hr-axis linear switches to even spacing (AJE);
#'   3. a dashed HR = 1 reference line running the whole width, ALWAYS drawn;
#'   4. a semi-transparent CI band with NO drawn upper/lower edge lines;
#'   5. NO risk table -- all three A-layer HR(t) figures omit it (rule 6);
#'   6. no grid lines (IJE/AJE house style).
#'   7. rule 12: when the curve runs past the observed follow-up, the
#'      extrapolation start carries the SAME vertical dotted line and an
#'      in-panel "Projection" label the survival figure uses. S3 found the
#'      survival figure marked and the HR(t) figure unmarked in the same run,
#'      because the marker was keyed on whether a reported SLICE was a
#'      projection rather than on where the CURVE ends.
#'   8. a multi-level exposure draws one curve per contrast, coloured, with the
#'      levels named in a bottom legend (a single contrast keeps the plain
#'      black curve and no legend, so the binary figure is unchanged).
rp_fig_hrt <- function(curve, exposure_label, y_label, hr_axis = "ratio", time_unit = "",
                       slices = NULL, projection_start = NULL, subtitle = NULL,
                       level_names = NULL) {
  df <- curve
  multi <- "level" %in% names(df) && length(unique(df$level)) > 1
  if (multi) {
    .lbl <- function(v) if (is.null(level_names)) as.character(v) else
      vapply(as.character(v), function(x) level_names[[x]] %||% x, character(1))
    lv_order <- unique(as.character(df$level))
    df$level_lbl <- factor(.lbl(df$level), levels = unname(.lbl(lv_order)))
    p <- ggplot2::ggplot(df, ggplot2::aes(x = time, y = hr, group = level_lbl)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high, fill = level_lbl),
                           alpha = 0.15, colour = NA) +
      ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "grey20") +
      ggplot2::geom_line(ggplot2::aes(colour = level_lbl), linewidth = 0.8)
  } else {
    p <- ggplot2::ggplot(df, ggplot2::aes(x = time, y = hr)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high), alpha = 0.18, fill = "steelblue", colour = NA) +
      ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "grey20") +
      ggplot2::geom_line(linewidth = 0.8, colour = "black")
  }
  if (!is.null(slices) && nrow(slices)) {
    p <- p + ggplot2::geom_point(data = slices, ggplot2::aes(x = time, y = hr), inherit.aes = FALSE,
                                 size = 1.6, shape = 21, fill = "white", colour = "black")
  }
  if (!is.null(projection_start) && is.finite(projection_start) && projection_start < max(df$time)) {
    # rule 12 / PACK F-4's JCO variant: the extrapolation start is marked with
    # a vertical dashed line so a reader can see where the data stop, and the
    # segment to its right is named in words on the panel.
    p <- p + ggplot2::geom_vline(xintercept = projection_start, linetype = 3, colour = "grey40") +
      ggplot2::annotate("text", x = projection_start, y = Inf, label = " Projection",
                        hjust = 0, vjust = 1.4, size = 2.8, colour = "grey40")
  }
  # PACK F-1 rule 7: where the CI band overflows, CLIP it -- do not rescale
  # the whole y axis for one excursion (A01's Stillbirth panel lets the band
  # run off the top of the canvas). A Royston-Parmar CI band widens without
  # bound as t approaches the first event time, so the limits are taken from
  # the band over the INTERIOR of the follow-up and coord_cartesian() clips
  # rather than drops the excursion.
  keep <- df$time >= stats::quantile(df$time, 0.03, na.rm = TRUE)
  ylim_src <- c(df$ci_low[keep], df$ci_high[keep], 1)
  ylim <- range(ylim_src[is.finite(ylim_src) & ylim_src > 0], na.rm = TRUE)
  ylim <- c(ylim[1] * 0.95, ylim[2] * 1.05)
  brks <- if (identical(hr_axis, "ratio")) .rp_ratio_breaks(ylim) else ggplot2::waiver()
  p <- p + ggplot2::scale_y_continuous(breaks = brks) +
    ggplot2::coord_cartesian(ylim = ylim) +
    ggplot2::labs(title = sprintf("Time-dependent association of %s", exposure_label),
                  subtitle = .rp_wrap(subtitle),
                  x = if (nzchar(time_unit)) sprintf("Time since entry (%s)", time_unit) else "Time since entry",
                  y = y_label) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.subtitle = ggplot2::element_text(size = 9),
                   legend.position = if (multi) "bottom" else "none",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA))
  if (multi) p <- p + ggplot2::labs(colour = NULL, fill = NULL)
  invisible(p)
}
#' .rp_ratio_breaks(): the A01 (IJE) tick convention -- 0.1 steps below 1.0,
#' 0.2 steps above, i.e. unequal spacing on a ratio scale.
#' The 0.1/0.2 grid only makes sense while the ratio axis stays inside a
#' reader-scale range. An excess hazard ratio measured against a reference
#' group with almost no excess mortality can run to five or six figures (a real
#' demo run reached 7.7e5), where seq(1.2, hi, by = 0.2) is first absurd and
#' then an error ("'by' argument is much too small"). Past ~40 ticks the
#' function hands the axis back to pretty().
.rp_ratio_breaks <- function(rng) {
  if (!all(is.finite(rng)) || rng[2] <= 0) return(ggplot2::waiver())
  hi <- ceiling(rng[2] * 5) / 5
  if ((hi - 1) / 0.2 > 40) return(pretty(rng, n = 6))
  lo <- max(0.1, floor(rng[1] * 10) / 10)
  below <- seq(lo, min(1, hi), by = 0.1)
  above <- if (hi > 1) seq(1.2, hi, by = 0.2) else numeric(0)
  sort(unique(round(c(below, 1, above), 2)))
}

#' rp_risk_block(): the numbers-at-risk block drawn INSIDE the panel's
#' coordinate system (negative y, clip off), one row per group, one column per
#' x-axis tick. Lifted verbatim out of rp_fig_survival() (WP-N3) so that figure
#' and the descriptive Kaplan-Meier figure share ONE drawing routine. `p` is the
#' plot so far, `rt` the risk table (level / time / n_risk, e.g. from
#' nonph_risk_at()), `brks` the axis breaks, `lv_order` the group order,
#' `.lbl` the level-to-display-name function, `ytop` the top of the y range
#' (100 on a percent axis) and `span` the x range. Returns the plot with the
#' block added plus the lower y limit and left margin (points) it needs.
rp_risk_block <- function(p, rt, brks, lv_order, .lbl, ytop, span) {
    lv_r <- unique(as.character(rt$level))
    lv_r <- lv_r[order(match(lv_r, lv_order))]
    step <- 0.075 * ytop
    rows <- do.call(rbind, lapply(seq_along(lv_r), function(i) {
      g <- rt[as.character(rt$level) == lv_r[i], ]
      data.frame(x = brks, y = -step * (i + 0.4),
                 lab = vapply(brks, function(tt) {
                   r <- g[abs(g$time - tt) < 1e-8, ]
                   if (!nrow(r)) "--" else rp_fmt_n(r$n_risk[1])
                 }, character(1)), stringsAsFactors = FALSE)
    }))
    # the group names go in the LEFT MARGIN, not at the first tick: putting
    # them at the first tick collides with that tick's own number
    # far enough left that the group name clears the t = 0 column's own number
    # (which is centred on the axis origin), and the left margin is sized from
    # the longest name so the name itself is never clipped
    x_lab <- -0.065 * span
    names_df <- data.frame(x = x_lab, y = -step * (seq_along(lv_r) + 0.4),
                           lab = unname(.lbl(lv_r)), stringsAsFactors = FALSE)
    p <- p +
      ggplot2::annotate("segment", x = -Inf, xend = Inf, y = 0, yend = 0,
                        colour = "black", linewidth = 0.4) +
      ggplot2::annotate("text", x = x_lab, y = -step * 0.6, label = "No. at risk",
                        hjust = 1, vjust = 0.5, size = 3, fontface = "bold") +
      ggplot2::geom_text(data = rows, ggplot2::aes(x = x, y = y, label = lab), inherit.aes = FALSE,
                         size = 3, vjust = 0.5, hjust = 0.5) +
      ggplot2::geom_text(data = names_df, ggplot2::aes(x = x, y = y, label = lab), inherit.aes = FALSE,
                         size = 3, vjust = 0.5, hjust = 1)
    ylow <- -step * (length(lv_r) + 1.1)
    left_pt <- 22 + 4.6 * max(c(nchar(names_df$lab), 10))
  list(p = p, ylow = ylow, left_pt = left_pt)
}
#' rp_fig_survival(): PACK F-3, the relative / net survival figure. Element by
#' element:
#'   1. y axis "??urvival probability, %" with a range that may exceed 100
#'      (appendix D rule 11 -- never truncated);
#'   2. a fine DOTTED horizontal line at 100% (not the dashed style F-1 uses);
#'   3. curve ends labelled in place, no legend box;
#'   4. semi-transparent CI bands;
#'   5. a "No. at risk" block under the axis -- this is the exact point where
#'      F-3 and F-1 diverge (rule 6), so it is on by default here.
#'   6. the numbers-at-risk block sits ON the x-axis ticks, one row per group.
#'      S3's build printed it as a left-aligned monospace caption at time
#'      points taken from --surv-times, so the columns landed nowhere near the
#'      axis; F-3 section 5 says "one row per group, columns aligned with the x
#'      axis ticks". The block is therefore drawn inside the panel's coordinate
#'      system with clipping off, at the SAME break vector the axis uses, and
#'      `risk_at` recomputes the counts at those breaks.
rp_fig_survival <- function(curves, label, risk_table = NULL, time_unit = "", level_names = NULL,
                            projection_start = NULL, subtitle = NULL, show_risk_table = TRUE,
                            risk_at = NULL) {
  df <- curves
  lv_order <- sort(unique(as.character(df$level)))
  .lbl <- function(v) if (is.null(level_names)) as.character(v) else
    vapply(as.character(v), function(x) level_names[[x]] %||% x, character(1))
  df$level_lbl <- factor(.lbl(df$level), levels = unname(.lbl(lv_order)))

  # ------------------------------------------------------------------ F-1 --
  # A probability axis stops at 100. The old rule padded every figure to at
  # least 120, so demo runs whose curves never approach 100 drew an axis with a
  # 120 tick on it. The axis goes ABOVE 100 only when a curve actually does,
  # which is rule 11's case and rule 11's alone -- and then it is not truncated.
  top_pt <- 100 * max(c(df$surv, 1), na.rm = TRUE)
  above100 <- top_pt > 100 + 1e-9
  ytop <- if (above100) {
    band <- 100 * max(c(df$surv, df$ci_high, 1), na.rm = TRUE)
    ceiling(band * 1.02 / 5) * 5
  } else 100

  # ------------------------------------------------------------------ F-2 --
  # Follow-up starts at 0, so the axis and the numbers-at-risk block start at
  # 0. The curve's first grid point is the first event time (18.26 days in one
  # registry demo), and taking the break vector from the DATA range therefore
  # dropped both the 0 tick and the baseline N -- every published survival
  # figure reports the risk set from t = 0.
  x_hi <- max(df$time, na.rm = TRUE)
  brks <- pretty(c(0, x_hi), n = 5)
  brks <- sort(unique(c(0, brks[brks >= 0 & brks <= x_hi + 1e-9])))
  span <- max(x_hi, 1e-9)

  # ------------------------------------------------------------------ F-4 --
  # End-of-curve labels: pushed apart vertically so four dense curves do not
  # overprint each other, and lifted off the axis line so the lowest one does
  # not sit on it. Two well-separated curves are left exactly where they were.
  ends <- do.call(rbind, lapply(split(df, df$level_lbl), function(g) g[which.max(g$time), ]))
  ends <- ends[order(-ends$surv), , drop = FALSE]
  ylab <- 100 * ends$surv
  if (length(ylab) > 1) {
    gap <- 0.055 * ytop
    for (i in seq_along(ylab)[-1]) {
      if (ylab[i] > ylab[i - 1] - gap) ylab[i] <- ylab[i - 1] - gap
    }
    floor_y <- 0.03 * ytop
    if (ylab[length(ylab)] < floor_y) {
      ylab[length(ylab)] <- floor_y
      for (i in rev(seq_along(ylab))[-1]) {
        if (ylab[i] < ylab[i + 1] + gap) ylab[i] <- ylab[i + 1] + gap
      }
    }
  } else {
    ylab <- pmax(ylab, 0.03 * ytop)
  }
  ends$y_lab <- ylab
  lab_chars <- max(c(nchar(as.character(ends$level_lbl)), 1))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = time, y = 100 * surv, group = level_lbl)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = 100 * ci_low, ymax = 100 * ci_high, fill = level_lbl),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_hline(yintercept = 100, linetype = 3, linewidth = 0.35, colour = "grey35") +
    ggplot2::geom_line(ggplot2::aes(colour = level_lbl), linewidth = 0.8) +
    ggplot2::geom_text(data = ends, ggplot2::aes(x = time, y = y_lab, label = level_lbl, colour = level_lbl),
                       hjust = 0, nudge_x = 0.015 * span, vjust = 0.5, size = 3, show.legend = FALSE) +
    ggplot2::expand_limits(x = 0) +
    ggplot2::scale_x_continuous(breaks = brks, expand = ggplot2::expansion(mult = c(0.02, 0.03)))
  if (!is.null(projection_start) && is.finite(projection_start) && projection_start < max(df$time)) {
    p <- p + ggplot2::geom_vline(xintercept = projection_start, linetype = 3, colour = "grey40") +
      ggplot2::annotate("text", x = projection_start, y = ytop, label = " Projection",
                        hjust = 0, vjust = 1.2, size = 2.8, colour = "grey40")
  }
  rt <- risk_table
  if (isTRUE(show_risk_table) && is.function(risk_at)) rt <- risk_at(brks)
  drew_block <- FALSE
  ylow <- 0; left_pt <- 7
  if (isTRUE(show_risk_table) && !is.null(rt) && nrow(rt)) {
    # WP-N3: the block itself is rp_risk_block() (below), shared with the
    # descriptive Kaplan-Meier figure; the layers and their order are unchanged.
    blk <- rp_risk_block(p, rt, brks, lv_order, .lbl, ytop, span)
    p <- blk$p; ylow <- blk$ylow; left_pt <- blk$left_pt
    drew_block <- TRUE
  }
  ybrk <- pretty(c(0, ytop), n = 5); ybrk <- ybrk[ybrk >= 0 & ybrk <= ytop + 1e-9]
  if (drew_block) {
    # the y axis line is drawn by hand so that it stops at the top of the data
    # region instead of running down through the numbers-at-risk block
    p <- p + ggplot2::annotate("segment", x = -Inf, xend = -Inf, y = 0, yend = ytop, colour = "black")
  }
  # F-4: the end labels live in the right margin (clip = "off"), so the margin
  # is sized from the longest label rather than from a fixed x expansion that
  # was tuned on a two-curve figure.
  right_pt <- 12 + 5.2 * lab_chars
  # F-3: a long subtitle is WRAPPED rather than allowed to run off the canvas.
  p <- p + ggplot2::coord_cartesian(ylim = c(ylow, ytop), clip = "off") +
    ggplot2::scale_y_continuous(breaks = ybrk) +
    ggplot2::labs(title = sprintf("%s", .rp_ucfirst(label$noun)), subtitle = .rp_wrap(subtitle),
                  x = if (nzchar(time_unit)) sprintf("Follow-up, %s", time_unit) else "Follow-up",
                  y = sprintf("%s probability, %%", .rp_ucfirst(label$noun)),
                  colour = NULL, fill = NULL) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "none", panel.grid = ggplot2::element_blank(),
                   axis.line.y = if (drew_block) ggplot2::element_blank() else ggplot2::element_line(),
                   axis.ticks.length.y = ggplot2::unit(2, "pt"),
                   plot.subtitle = ggplot2::element_text(size = 9),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   plot.margin = ggplot2::margin(7, right_pt, 7, left_pt))
  # what the mechanical checks read, so an axis regression is caught by an
  # assertion rather than by a human looking at a PNG
  attr(p, "rp_axis") <- list(y_top = ytop, y_breaks = ybrk, x_breaks = brks,
                             risk_times = if (drew_block) brks else numeric(0),
                             above_100 = above100, label_y = ylab)
  invisible(p)
}
.rp_ucfirst <- function(s) if (!nzchar(s)) s else paste0(toupper(substring(s, 1, 1)), substring(s, 2))

#' rp_fig_cure(): PACK F-4 (40991150 Fig 3). Overall cases and uncured cases
#' on one panel, and a horizontal BLACK DASHED line at the cure fraction --
#' whose height is cf_table's point estimate, arriving here through the same
#' rp_cure_curves() call the table is built from (PACK C-1 third bullet).
#' S4 additions, all three from PACK F-4's own element list and all three
#' missing from the S3 build: a CI BAND on both curves (the bounds were already
#' sitting in cure_curves.csv), the PAIRED hazard panel beside the survival
#' panel, and the cure fraction as a LEGEND ENTRY on the bottom row rather than
#' as a caption sentence in the corner.
rp_fig_cure <- function(curves, cf_table, level_names = NULL, time_unit = "", subtitle = NULL) {
  # Panels follow the EXPOSURE LEVEL order, not the alphabetical order of the
  # display labels -- otherwise "0=Standard;1=Intensive" renders Intensive
  # first, which no reader expects and which disagrees with every table in
  # the same run.
  lv_order <- sort(unique(as.character(curves$level)))
  .lbl <- function(v) if (is.null(level_names)) as.character(v) else
    vapply(as.character(v), function(x) level_names[[x]] %||% x, character(1))
  lvl_levels <- unname(.lbl(lv_order))
  df <- curves
  df$level_lbl <- factor(.lbl(df$level), levels = lvl_levels)
  cf <- cf_table
  cf$level_lbl <- factor(.lbl(cf$level), levels = lvl_levels)
  PANEL_S <- "Survival at mean covariate values, %"
  PANEL_H <- "Hazard"
  has_h <- "hazard" %in% names(df) && any(is.finite(df$hazard))
  .blk <- function(y, lo, hi, series, panel) data.frame(
    level_lbl = df$level_lbl, time = df$time, y = y, ymin = lo, ymax = hi,
    series = series, panel = factor(panel, levels = c(PANEL_S, PANEL_H)), stringsAsFactors = FALSE)
  long <- rbind(
    .blk(100 * df$surv, 100 * df$ci_low, 100 * df$ci_high, "Overall cases", PANEL_S),
    .blk(100 * df$surv_uncured, 100 * (df$surv_uncured_low %||% NA_real_),
         100 * (df$surv_uncured_high %||% NA_real_), "Uncured cases", PANEL_S))
  if (has_h) {
    long <- rbind(long,
      .blk(df$hazard, df$hazard_low, df$hazard_high, "Overall cases", PANEL_H),
      .blk(df$hazard_uncured, df$hazard_uncured_low, df$hazard_uncured_high, "Uncured cases", PANEL_H))
  }
  long <- long[is.finite(long$y), ]
  cf$panel <- factor(PANEL_S, levels = c(PANEL_S, PANEL_H))
  # Preserve reviewed confidence-field names in the display-only long frame.
  long$ci_low <- long$ymin; long$ci_high <- long$ymax
  p <- ggplot2::ggplot(long, ggplot2::aes(x = time, y = y, colour = series)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high, fill = series),
                         alpha = 0.15, colour = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.8) +
    # the cure fraction becomes a legend key by being MAPPED, not annotated
    ggplot2::geom_hline(data = cf, ggplot2::aes(yintercept = 100 * cf, linetype = "Cure fraction"),
                        colour = "black", linewidth = 0.5, inherit.aes = FALSE) +
    ggplot2::scale_colour_manual(values = c("Overall cases" = "#2166ac", "Uncured cases" = "#b2182b"), name = NULL) +
    ggplot2::scale_fill_manual(values = c("Overall cases" = "#2166ac", "Uncured cases" = "#b2182b"), guide = "none") +
    ggplot2::scale_linetype_manual(values = c("Cure fraction" = 2), name = NULL) +
    ggplot2::labs(title = "Survival and cure fraction", subtitle = .rp_wrap(subtitle),
                  x = if (nzchar(time_unit)) sprintf("Time since entry (%s)", time_unit) else "Time since entry",
                  y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1),
                    linetype = ggplot2::guide_legend(order = 2)) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal",
                   panel.grid = ggplot2::element_blank(),
                   plot.subtitle = ggplot2::element_text(size = 9),
                   strip.background = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA))
  p <- if (has_h) p + ggplot2::facet_grid(panel ~ level_lbl, scales = "free_y", switch = "y")
       else p + ggplot2::facet_wrap(~level_lbl) +
              ggplot2::scale_y_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 100))
  invisible(p)
}

#' rp_fig_baseline_hazard(): the smooth baseline hazard branch (1) produces
#' and a Cox model cannot (PACK section 0). Plain, no reference line -- a
#' hazard has no null value.
rp_fig_baseline_hazard <- function(bh, time_unit = "", subtitle = NULL) {
  p <- ggplot2::ggplot(bh, ggplot2::aes(x = time, y = hazard)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high), alpha = 0.18, fill = "steelblue", colour = NA) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::labs(title = "Smoothed baseline hazard", subtitle = .rp_wrap(subtitle),
                  x = if (nzchar(time_unit)) sprintf("Time since entry (%s)", time_unit) else "Time since entry",
                  y = "Hazard") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA))
  invisible(p)
}

# =============================================================== W prose =====

#' rp_methods_rp(): PACK W-1, copied from 39191479 (IJE 2024) with the
#' numbers turned into slots, plus W-2's degrees-of-freedom sentence and the
#' A-layer's mandatory closing software sentence.
rp_methods_rp <- function(res) {
  ex <- res$exposure_label; oc <- res$outcome_label
  cov_txt <- if (length(res$model3)) .rp_oxford(res$model3) else "no additional covariates"
  s <- character(0)
  s <- c(s, sprintf(paste("We used Royston-Parmar models, a form of flexible parametric survival analysis, to estimate",
                          "the time-varying association between %s and incidence of %s."), ex, oc))
  s <- c(s, sprintf(paste("We used restricted cubic splines to model the baseline hazard and time-varying effect with",
                          "%d and %s internal knots, respectively."),
                    max(0, res$df - 1),
                    if (res$dftvc > 0) as.character(max(0, res$dftvc - 1)) else "no"))
  if (identical(res$knots_by, "aic") || identical(res$knots_by, "bic")) {
    s <- c(s, sprintf(paste("Due to the use of cubic restricted splines, degrees of freedom were chosen based on the",
                            "%s; we used %d degrees of freedom for the baseline hazard, and %d for the time-dependent term."),
                      if (identical(res$knots_by, "aic")) "Akaike information criterion" else "Bayesian information criterion",
                      res$df, res$dftvc))
  } else {
    s <- c(s, sprintf(paste("We used %d degrees of freedom for the baseline hazard, and %d for the time-dependent term,",
                            "with knots placed at quantiles of the distribution of uncensored log event times."),
                      res$df, res$dftvc))
  }
  if (res$df == 1) {
    s <- c(s, "With 1 degree of freedom the model reduces to a Weibull proportional-hazards model.")
  }
  if (isTRUE(res$ph_test_done)) {
    s <- c(s, paste("A combination of graphical plots, Schoenfeld residuals, and likelihood ratio testing (comparing",
                    "proportional and non-proportional hazards models) was used to assess the proportional hazards",
                    "assumption before the flexible parametric model was fitted; those diagnostics are reported in the",
                    "supplementary material."))
  }
  # the survival noun here is the one the ESTIMATOR licenses (appendix D rule
  # 7): "relative survival" / "net survival" only when a background hazard was
  # actually supplied, plain "survival" otherwise.
  surv_noun <- if (isTRUE(res$has_relative)) res$rs_label$noun else "survival function"
  s <- c(s, sprintf(paste("We first estimated the %s and 95%% CIs by exposure group, followed by the %s and 95%% CIs",
                          "controlling for %s."),
                    surv_noun, tolower(res$ratio_label$long), cov_txt))
  if (isTRUE(res$tvc_fitted)) {
    s <- c(s, sprintf(paste("Because the %s was allowed to vary with time, it is plotted with 95%% CIs as a function of",
                            "time rather than summarised by a single number, and a likelihood-ratio test compared the",
                            "time-dependent model against the constant-ratio model (%s)."),
                      tolower(res$ratio_label$long), rp_fmt_p(res$itest_p %||% NA_real_)))
  }
  s <- c(s, rp_software_sentence(res))
  paste(s, collapse = " ")
}

#' rp_methods_relative(): PACK W-3, copied from 42012828 (JNO 2026) and
#' 42580674 (IJE 2026). Appendix D rule 10 makes the life table declaration
#' mandatory, so this sentence can never be empty.
rp_methods_relative <- function(res) {
  lab <- res$rs_label
  s <- character(0)
  s <- c(s, sprintf("We estimated %s to %s after entry using the %s and background mortality data from %s.",
                    lab$noun, .rp_unit(max(res$surv_times), res$time_unit), lab$estimator, res$bhazard_source))
  s <- c(s, sprintf("Expected mortality was obtained from %s life tables stratified by %s.",
                    res$bhazard_source, paste(res$bhazard_strata, collapse = ", ")))
  # The A08 sentence, with its noun kept neutral. The exemplar wrote "Relative
  # survival models split each person's hazard...", but that phrase names the
  # MODEL CLASS, not the estimand, and printing it inside a Pohar-Perme
  # analysis puts the forbidden noun in the same paragraph as the quantity it
  # must never label (appendix D rule 7). "Excess hazard models" is the same
  # model class under the name that carries no estimand claim, which keeps the
  # rule mechanically enforceable instead of merely aspirational.
  s <- c(s, paste("Excess hazard models split each person's hazard of dying into a background hazard of dying based",
                  "on demographic variables and an excess hazard of dying, without relying on information on the cause",
                  "of death."))
  if (isTRUE(res$has_model)) {
    # same neutral-noun discipline as the sentence above: this describes the
    # MODEL, so it says "excess hazard model", not the estimand's noun
    s <- c(s, paste("In this excess hazard model the covariate ratios are excess hazard ratios rather than",
                    "hazard ratios: an all-cause hazard ratio also incorporates mortality due to other causes."))
  }
  if (identical(res$rs_rationale, "registry")) {
    # PACK V-5 records this sentence as something exemplars wrote (42580674)
    # and explicitly does NOT adopt it as a default -- hence the opt-in flag.
    # It is the one sentence in this module that names both nouns on purpose,
    # to contrast them, so RP-07's mechanical scan skips it (see
    # RP_RATIONALE_SENTENCE below); scanning it would make the flag
    # self-blocking and the opt-in unusable.
    s <- c(s, RP_RATIONALE_SENTENCE)
  }
  if (isTRUE(res$bg_sensitivity)) {
    s <- c(s, paste("To evaluate the impact of the used background hazards on the excess mortality estimate,",
                    "sensitivity analyses were performed with alternative rate tables."))
  }
  paste(s, collapse = " ")
}

#' rp_methods_cure(): PACK W-4, copied from 40991150 (EJE 2026), 39378385
#' (JCO 2025) and 38629583 (AJE 2024).
#'
#' WP-F2 F2.3: the wording follows the likelihood actually fitted. With a background
#' hazard (res$cure_net) the cure fraction is a statistical cure fraction on the
#' net-survival scale and the PACK sentences stand; without one the model is an
#' ALL-CAUSE cure model, "cured" means no further risk of death from any cause over
#' the modelled horizon, and neither "excess mortality" nor "net survival" may be
#' claimed (QC rule RP-13 warns about the population-based reading).
rp_methods_cure <- function(res) {
  s <- character(0)
  net <- isTRUE(res$cure_net)
  # the noun the run's estimator licenses (RP-07: one noun per run, never both)
  surv_noun <- if (net && !is.null(res$rs_label$noun)) res$rs_label$noun else "net survival"
  mix_txt <- if (isTRUE(res$cure_mixture)) "Mixture" else "Non-mixture"
  if (net) {
    s <- c(s, sprintf(paste("%s cure models were used to estimate the cure fraction (CF), defined as the proportion of",
                            "patients who are no longer at risk of dying, and the survival function of the remaining",
                            "not-cured patients."), mix_txt))
    s <- c(s, paste("The cure models were fitted to the excess hazard, with the expected hazard from the background",
                    "mortality tables entering the likelihood as a known offset, so the cure fraction and the survival",
                    sprintf("curves are on the %s scale.", surv_noun)))
  } else {
    s <- c(s, sprintf(paste("%s cure models were used to estimate the cure fraction (CF), defined as the proportion of",
                            "patients with no further risk of death from any cause over the modelled horizon, and the",
                            "survival function of the remaining not-cured patients. These are all-cause cure models: no",
                            "background mortality was used."), mix_txt))
  }
  if (isTRUE(res$cure_mixture)) {
    s <- c(s, if (net) paste("In a mixture cure model, patients are classified at an aggregate level in mutually exclusive and",
                             "unobservable cured and uncured subgroups, with cured patients having no excess mortality compared",
                             "with the general population.")
              else paste("In a mixture cure model, patients are classified at an aggregate level in mutually exclusive and",
                         "unobservable cured and uncured subgroups, with cured patients having no further risk of death from",
                         "any cause."))
  }
  if (isTRUE(res$cure_extras)) {
    s <- c(s, sprintf(paste("Time to cure was calculated as the time to reach a %s conditional %s of more",
                            "than %s%%, and cure prevalence as the proportion of those still alive who %s."),
                      .rp_unit_adj(res$ttc_window, res$time_unit %||% ""),
                      if (net) surv_noun else "survival", .rp_num(100 * res$ttc_threshold),
                      if (net) "will not die of the disease" else "are already cured"))
  }
  s <- c(s, sprintf("Cure models were fitted with a %s baseline distribution and a %s link for the cure fraction.",
                    res$cure_dist, res$cure_link))
  # C1: say which covariate profile the reported CF and curves belong to.
  s <- c(s, paste("The cure fraction and the survival curves are evaluated at the same covariate profile (numeric",
                  "covariates at their mean, categorical covariates at their reference level)."))
  paste(s, collapse = " ")
}

rp_software_sentence <- function(res) {
  sprintf(paste("All analyses were conducted in R, version %s, using the %s packages; two-sided P values below %s were",
                "considered statistically significant."),
          paste0(R.version$major, ".", R.version$minor),
          .rp_oxford(res$packages), sub("^0\\.", ".", format(res$alpha)))
}
.rp_oxford <- function(v) {
  v <- unique(v)
  if (length(v) <= 1) return(paste(v, collapse = ""))
  if (length(v) == 2) return(paste(v, collapse = " and "))
  paste0(paste(v[-length(v)], collapse = ", "), ", and ", v[length(v)])
}

#' rp_results_hrt(): PACK W-5, the single most important paragraph in this
#' module -- copied verbatim from 39191479 with the numbers slotted, using its
#' shape vocabulary and its "({t} year: {HR}, {L}-{U})" slice convention (the
#' first slice carries the full label, later ones do not).
rp_results_hrt <- function(res) {
  sl <- res$slices; ci <- res$ci_opts
  if (is.null(sl) || !nrow(sl)) return("")
  word <- res$association_word
  ratio_abbr <- res$ratio_label$abbr
  tu <- function(x) .rp_unit(x, res$time_unit)
  #' one reported slice. `labelled` gives it W-5's full first-use label;
  #' `with_time` controls whether the label repeats the time point, which it
  #' must NOT do when the surrounding sentence already names that same single
  #' time ("largest at 1 year (aHR, 95% CI at 1 year: ...)"). W-5's own example
  #' names a RANGE outside and a point inside, so there both halves carry a
  #' time and neither repeats the other.
  .slice <- function(i, labelled, with_time = TRUE) {
    val <- sprintf("%s, %s%s", rp_fmt_ratio(sl$hr[i]),
                   rp_ci_bare(sl$ci_low[i], sl$ci_high[i], sep = ci$sep, brackets = ci$brackets, label = FALSE),
                   if (isTRUE(sl$is_projection[i])) " [projection]" else "")
    if (!labelled) return(sprintf("%s: %s", tu(sl$time[i]), val))
    if (with_time) sprintf("(%s, 95%% CI at %s: %s)", ratio_abbr, tu(sl$time[i]), val)
    else sprintf("(%s, 95%% CI: %s)", ratio_abbr, val)
  }
  null_incl <- all(sl$ci_low <= 1 & sl$ci_high >= 1)
  s <- character(0)
  if (!isTRUE(res$time_varying)) {
    # No supported time-dependence: PACK T-1's convention is that a constant
    # ratio is reported as a point estimate, and the curve is still shown.
    #
    # The number in the parentheses must be THE ONE THE SENTENCE CLAIMS: the
    # constant estimate from Table 1's proportional fit. S3 caught this branch
    # saying "the constant estimate is reported in Table 1 (EHR ... 13.12)"
    # beside a Table 1 whose constant EHR was 2.60 -- the 13.12 was the
    # time-dependent model's slice at t = 365.2, a different estimand.
    ce <- res$constant_estimate
    const_txt <- if (!is.null(ce) && is.finite(ce$hr)) {
      sprintf("(%s, 95%% CI: %s, %s)", ratio_abbr, rp_fmt_ratio(ce$hr),
              rp_ci_bare(ce$ci_low, ce$ci_high, sep = ci$sep, brackets = ci$brackets, label = FALSE))
    } else .slice(1, TRUE)
    s <- c(s, sprintf(paste("The %s for %s did not vary detectably over follow-up; the constant estimate is reported in",
                            "Table %s and the fitted curve with its 95%% CI in Figure %s %s."),
                      tolower(res$ratio_label$long), res$exposure_label,
                      res$tab_main %||% "1", res$fig_hrt %||% "1", const_txt))
  } else {
    s <- c(s, sprintf(paste("%s was associated with %s in a time-dependent manner with generally %s %s curves as a",
                            "function of time since entry."),
                      .rp_ucfirst(res$exposure_label), res$outcome_label,
                      .rp_shape_adj(res$curve_shape), ratio_abbr))
    # PACK W-5's sentence shape, copied structurally:
    #   "aHRs were largest between {birth} and {3} years (aHR, 95% CI at {1}
    #    year: {1.22}, {1.09}-{1.36}) and plateaued but remained elevated
    #    thereafter ({5} years: {1.14}, ...; {10} years: {1.13}, ...)"
    # The WINDOW (a range) goes outside the parentheses and the labelled slice
    # goes inside, so the two never restate the same time point -- an earlier
    # version put the peak time in both halves and read "largest at 5 years
    # (HR, 95% CI at 5 years: ...)".
    n_sl <- nrow(sl)
    lhr <- abs(log(pmax(sl$hr, 1e-8)))
    pk <- which.max(lhr)
    in_win <- lhr >= 0.9 * lhr[pk]
    lo_i <- pk; while (lo_i > 1 && in_win[lo_i - 1]) lo_i <- lo_i - 1
    hi_i <- pk; while (hi_i < n_sl && in_win[hi_i + 1]) hi_i <- hi_i + 1
    single_pt <- lo_i == hi_i
    window_txt <- if (single_pt) sprintf("at %s", tu(sl$time[lo_i]))
                  else sprintf("between %s and %s", .rp_num(sl$time[lo_i]), tu(sl$time[hi_i]))
    # the FIRST slice inside the window carries the full label; every other
    # reported slice drops it (W-5's own convention)
    after <- seq_len(n_sl)[seq_len(n_sl) > hi_i]
    before <- seq_len(n_sl)[seq_len(n_sl) < lo_i]
    tail_txt <- ""
    if (length(before)) {
      # The window sits mid-follow-up (a bell/U shape), so "thereafter" would
      # be wrong for the points that precede it: report every out-of-window
      # slice once, in time order, under one neutral connective.
      rest <- sort(c(before, after))
      tail_txt <- sprintf(" and were lower at the other reported time points (%s)",
                          paste(vapply(rest, .slice, character(1), labelled = FALSE), collapse = "; "))
    } else if (length(after)) {
      # W-5's own form. The phrase "plateaued thereafter with increasingly
      # degrading precision" already carries its own "thereafter"; appending a
      # second one produced "...degrading precision thereafter".
      ph <- res$plateau_phrase %||% "plateaued but remained elevated"
      conn <- if (grepl("thereafter", ph, fixed = TRUE)) ph else paste(ph, "thereafter")
      tail_txt <- sprintf(" and %s (%s)", conn,
                          paste(vapply(after, .slice, character(1), labelled = FALSE), collapse = "; "))
    }
    s <- c(s, sprintf("%ss were largest %s %s%s.", ratio_abbr, window_txt,
                      .slice(lo_i, TRUE, with_time = !single_pt), tail_txt))
  }
  if (null_incl) {
    s <- c(s, sprintf(paste("Across every reported time point the 95%% CIs included the null, so this %s is not",
                            "statistically distinguishable from no association."), word))
  }
  if (any(sl$is_projection)) {
    s <- c(s, "Estimates at time points beyond the observed follow-up are model-based projections and are labelled as such.")
  }
  paste(s, collapse = " ")
}

#' rp_results_survival(): PACK W-6, copied from 42012828 and 42580674.
rp_results_survival <- function(res) {
  sl <- res$surv_slices; ci <- res$ci_opts
  # appendix D rule 7 again: without a background hazard this is plain survival
  lab <- if (isTRUE(res$has_relative)) res$rs_label else list(noun = "survival")
  if (is.null(sl) || !nrow(sl)) return("")
  lv <- unique(sl$level)
  parts <- vapply(sort(unique(sl$time)), function(tt) {
    r <- sl[sl$level == lv[1] & sl$time == tt, ]
    if (!nrow(r)) return("")
    # PACK W-6 verbatim: "88.5% (95% CI, 86.6%-90.5%)" -- the percent sign is
    # on the point estimate AND on both interval bounds.
    sprintf("%s%% (%s) at %s%s", rp_fmt_pct(r$surv[1]),
            rp_ci_bare(r$ci_low[1], r$ci_high[1], fmt = function(x, d) rp_fmt_pct(x, 1),
                       sep = ci$sep, brackets = ci$brackets, label = TRUE, suffix = "%"),
            .rp_unit(tt, res$time_unit),
            if (isTRUE(r$is_projection[1])) " [projection]" else "")
  }, character(1))
  parts <- parts[nzchar(parts)]
  s <- sprintf("%s was %s.", .rp_ucfirst(lab$noun), .rp_oxford(parts))
  above <- sl[sl$surv > 1, ]
  if (nrow(above)) {
    s <- c(s, sprintf(paste("%s greater than 100%% was observed at %s; %s proportions greater than 100%% represent better",
                            "survival compared with the general population and are reported without truncation."),
                      .rp_ucfirst(lab$noun),
                      .rp_oxford(unique(.rp_unit(above$time, res$time_unit))),
                      lab$noun))
  }
  if (!is.null(res$rs_diff) && is.finite(res$rs_diff$p_value)) {
    s <- c(s, sprintf("The %s curves differed across groups (test statistic %s on %s df, %s).",
                      lab$noun, formatC(res$rs_diff$statistic, format = "f", digits = 3),
                      res$rs_diff$df, rp_fmt_p(res$rs_diff$p_value)))
  }
  paste(s, collapse = " ")
}

#' rp_results_cure(): PACK W-7, copied from 40991150 and 38629583.
rp_results_cure <- function(res) {
  cf <- res$cf_table; ci <- res$ci_opts
  if (is.null(cf) || !nrow(cf)) return("")
  lvn <- res$level_names
  nm <- function(l) if (is.null(lvn)) as.character(l) else (lvn[[as.character(l)]] %||% as.character(l))
  parts <- vapply(seq_len(nrow(cf)), function(i)
    sprintf("%s%% %s for %s", rp_fmt_pct(cf$cf[i]),
            rp_ci(cf$ci_low[i], cf$ci_high[i], fmt = function(x, d) rp_fmt_pct(x, 1),
                  sep = ci$sep, brackets = ci$brackets, label = TRUE, suffix = "%"),
            nm(cf$level[i])), character(1))
  s <- sprintf("An overall cure fraction of %s was estimated.", .rp_oxford(parts))
  if (!is.null(res$uncured_note) && nzchar(res$uncured_note)) s <- c(s, res$uncured_note)
  if (!is.null(res$ttc) && nrow(res$ttc)) {
    unit_txt <- if (nzchar(res$time_unit)) paste0(" ", res$time_unit) else ""
    tt <- vapply(seq_len(nrow(res$ttc)), function(i)
      sprintf("%s%s for %s", res$ttc$ttc_display[i], unit_txt, nm(res$ttc$level[i])), character(1))
    s <- c(s, sprintf("Time to cure was %s.", .rp_oxford(tt)))
  }
  paste(s, collapse = " ")
}

#' rp_discussion(): PACK W-8's methodological self-defence sentence, copied
#' from 39191479 and 40794818. The word "effect" is deliberately NOT used --
#' a PLoS Med reviewer objected to it in writing and the authors changed it to
#' "association" (PACK W-8), which is why --effect-word exists at all.
rp_discussion <- function(res) {
  s <- paste("Our study applies flexible parametric survival analysis to capture variations in risk over time.",
             "This nuance has been largely overlooked due to methods that assume a uniform association over time",
             "(i.e. proportional hazards) or arbitrarily partition follow-up time.")
  if (isTRUE(res$time_varying)) {
    s <- paste(s, sprintf(paste("%s had a significant time-dependent %s, and it is an oversimplification to report a",
                                "single numeric %s."),
                          .rp_ucfirst(res$exposure_label), res$association_word, tolower(res$ratio_label$long)))
  }
  s
}

#' rp_legend(): PACK F-6's three-sentence figure legend, plus F-3's extra
#' reference-population sentence for the relative survival figure.
#' Every figure a run writes gets a legend, and the numbers are the run's own
#' consecutive numbers. S3 found demo1 shipping three figures and one legend,
#' and demo3 numbering its output "Table 1 / Table 3 / Table 5 / Table 6,
#' Figure 1 / Figure 3" because the numbers were hard-wired to SLOTS rather
#' than counted. res$fig_* / res$tab_* carry the counted numbers.
rp_legend <- function(res) {
  l <- character(0)
  proj_note <- if (isTRUE(res$has_projection))
    " The vertical dotted line marks the end of observed follow-up; estimates to its right are model-based projections." else ""
  l <- c(l, sprintf(paste("Figure %s. Time-dependent association of %s and %s. %s Shaded areas represent 95%% CIs;",
                          "the dashed line marks no association (%s = 1).%s"),
                    res$fig_hrt %||% "1", res$exposure_label, res$outcome_label,
                    if (length(res$model3)) sprintf("Adjusted models controlled for %s.", .rp_oxford(res$model3)) else "Models were unadjusted.",
                    res$ratio_label$abbr, proj_note))
  if (!is.null(res$fig_baseline_hazard)) {
    l <- c(l, sprintf(paste("Figure %s. Smoothed baseline hazard from the same Royston-Parmar model, for the reference",
                            "group with continuous covariates held at their means. %s Shaded areas represent 95%% CIs.",
                            "A hazard has no null value, so no reference line is drawn."),
                      res$fig_baseline_hazard,
                      if (length(res$model3)) sprintf("Adjusted models controlled for %s.", .rp_oxford(res$model3)) else "Models were unadjusted."))
  }
  if (!is.null(res$fig_survival)) {
    noun <- if (isTRUE(res$has_relative)) res$rs_label$noun else "survival"
    if (isTRUE(res$has_relative)) {
      # same discipline as the table footnote: the >100% clause is a statement
      # about the curves actually drawn, so it appears only when one of them
      # goes above 100%
      l <- c(l, sprintf(paste("Figure %s. %s over follow-up. %s was estimated relative to the expected mortality of the",
                              "general population obtained from %s life tables stratified by %s. Shaded areas represent",
                              "95%% CIs and the numbers below the axis are the numbers still at risk.%s%s"),
                        res$fig_survival, .rp_ucfirst(noun), .rp_ucfirst(noun), res$bhazard_source,
                        paste(res$bhazard_strata, collapse = ", "),
                        if (isTRUE(res$rs_above_100))
                          sprintf(" %s proportions greater than 100%% represent better survival compared with the general population.", .rp_ucfirst(noun))
                        else "",
                        proj_note))
    } else {
      l <- c(l, sprintf(paste("Figure %s. Model-based survival by %s. Shaded areas represent 95%% CIs and the numbers",
                              "below the axis are the numbers still at risk at each tick.%s"),
                        res$fig_survival, res$exposure_label, proj_note))
    }
  }
  if (!is.null(res$fig_cure)) {
    l <- c(l, sprintf(paste("Figure %s. Survival of overall and uncured cases at the mean covariate values (numeric",
                            "covariates at their mean, categorical at their reference level), with the paired hazard",
                            "panel, by %s. The horizontal dashed line is drawn at the cure fraction point estimate",
                            "reported in Table %s. Shaded areas represent 95%% CIs; the uncured series is derived from",
                            "the fitted mixture, so its band propagates the uncertainty of the overall curve at the",
                            "estimated cure fraction."),
                      res$fig_cure, res$exposure_label, res$tab_cure %||% "5"))
  }
  paste(l, collapse = "\n\n")
}

# ============================================================== QC rules =====

#' run_rp_qc(): the appendix-D rule set, one QC row per rule, each carrying
#' the PACK provenance line that admitted it. Blocking rules are the two the
#' PACK states as hard errors (rule 10's missing life table source is caught
#' at the command line instead) plus the wording rule that the PACK calls the
#' easiest place in this module to crash.
RP_RULES <- list(
  list(id = "RP-01", rule = "Baseline spline df default 4 (3 internal knots at the 25/50/75 percentiles)",
       src = "stpm2 default table (M01 sec M1.2) + Royston & Parmar 2002 Table I + A-layer median", blocking = FALSE),
  list(id = "RP-02", rule = "The time-varying effect must use fewer degrees of freedom than the baseline",
       src = "Lambert & Royston 2009 (M01 sec M1.2); A layer 5/5 unanimous", blocking = FALSE),
  list(id = "RP-03", rule = "df = 1 must reduce to a Weibull model",
       src = "Lambert & Royston 2009, explicit", blocking = FALSE),
  list(id = "RP-04", rule = "A time-varying ratio must never be reported as a single number; the HR(t) curve is mandatory",
       src = "L&R 2009 'it is generally best to plot it'; PLoS Med 40794818 'an oversimplification'", blocking = TRUE),
  list(id = "RP-05", rule = "The HR(t) figure must carry the null reference line and a CI band",
       src = "A layer 3/3 HR(t) figures (39191479, 39198871)", blocking = FALSE),
  list(id = "RP-06", rule = "HR(t) figures carry no risk table; survival / relative survival figures must",
       src = "39191479, 39198871 vs 42012828 (F01/F07 vs F06)", blocking = FALSE),
  list(id = "RP-07", rule = "Pohar-Perme -> 'net survival'; Ederer -> 'relative survival'; never mixed for one quantity",
       src = "relsurv JSS definitions (M01 sec M1.4) + Ederer group 4/4, PP group 7/9", blocking = TRUE),
  list(id = "RP-08", rule = "With bhazard(), every ratio must be called an excess hazard ratio",
       src = "Lambert & Royston 2009, explicit", blocking = FALSE),
  # Main-session ruling 2026-08-28 (revising appendix D rule 9 after the S3
  # report's remark 1): a TYPED WARNING, never a defect claim. The direction
  # only follows when the exposure and background mortality move together;
  # the printed 4/4 evidence is an age-group special case. The direction stays
  # a HARD assertion in the smoke test's anchor-5 setting, where the exposure
  # is an age group by construction.
  list(id = "RP-09", rule = "Excess hazard ratios above their all-cause counterparts are flagged for inspection",
       src = "L&R 2009 printed output, 4/4 age groups (anchor-5b); scope limited by the main-session ruling of 2026-08-28",
       blocking = FALSE, severity = "warning"),
  list(id = "RP-10", rule = "Relative survival without a declared background-mortality source is an error",
       src = "12/12 relative survival exemplars declare it (V-7); relsurv JSS lists it as an assumption", blocking = TRUE),
  list(id = "RP-11", rule = "Relative survival above 100% is reported as it stands, never truncated",
       src = "42012828 reports 106.6%/107.0%; relsurv JSS 'there is no reason why this curve could not also increase'", blocking = FALSE),
  list(id = "RP-12", rule = "Estimates beyond observed follow-up must be labelled projection / extrapolation",
       src = "40991150 'for long-term projections at 10-year and 15-years'; 39378385 marks it on the figure", blocking = FALSE),
  # WP-F2 F2.3. A warning, never a block: an all-cause cure model is a legitimate
  # analysis outside a population-based setting, but its cure fraction is then an
  # all-cause "no further death" fraction, not a statistical cure.
  list(id = "RP-13", rule = "A cure model fitted without background mortality is an all-cause cure model; its cure fraction is not a statistical cure fraction",
       src = "Lambert PC, Thompson JR, Weston CL, Dickman PW. Biostatistics 2007;8:576-594 (statistical cure is defined on the excess hazard)",
       blocking = FALSE, severity = "warning")
)

run_rp_qc <- function(ctx) {
  rows <- lapply(RP_RULES, function(r) {
    ev <- switch(r$id,
      "RP-01" = if (identical(ctx$knots_by, "fixed") && ctx$df != 4)
        list(TRUE, sprintf("Baseline df is %d, not the default 4. Knots stay at the 25/50/75 percentiles of uncensored log event times.", ctx$df))
        else list(FALSE, sprintf("Baseline df = %d (%s).", ctx$df, if (identical(ctx$knots_by, "fixed")) "module default" else sprintf("chosen by %s", toupper(ctx$knots_by)))),
      "RP-02" = if (ctx$dftvc > 0 && ctx$dftvc >= ctx$df)
        list(TRUE, sprintf("The time-varying term uses %d d.f., which is not fewer than the baseline's %d.", ctx$dftvc, ctx$df))
        else list(FALSE, sprintf("Time-varying d.f. = %d versus baseline %d.", ctx$dftvc, ctx$df)),
      "RP-03" = if (ctx$df == 1)
        list(FALSE, "df = 1: the fitted model is a Weibull proportional-hazards model, as intended.")
        else list(FALSE, "Not applicable (df > 1)."),
      "RP-04" = if (isTRUE(ctx$tvc_fitted) && !isTRUE(ctx$hrt_figure))
        list(TRUE, "A time-dependent term was fitted but no HR(t) figure was produced.")
        else list(FALSE, if (isTRUE(ctx$time_varying))
          "The likelihood-ratio test supports a time-dependent association, so the ratio is reported as a range over follow-up plus the continuous HR(t) curve, never as a single number."
          else if (isTRUE(ctx$tvc_fitted))
          "A time-dependent term was fitted but the likelihood-ratio test did not support time-dependence, so the constant ratio is reported alongside the HR(t) curve."
          else "No time-dependent term was requested; the constant ratio is reported."),
      "RP-05" = if (isTRUE(ctx$hrt_figure) && !isTRUE(ctx$hrt_refline_and_band))
        list(TRUE, "The HR(t) figure is missing its null reference line or its CI band.")
        else list(FALSE, if (isTRUE(ctx$hrt_figure)) "The HR(t) figure carries the null reference line and the CI band." else "No HR(t) figure in this run."),
      "RP-06" = if (isTRUE(ctx$hrt_figure) && isTRUE(ctx$hrt_has_risk_table))
        list(TRUE, "The HR(t) figure carries a numbers-at-risk table; the exemplars never do.")
        else if (isTRUE(ctx$surv_figure) && !isTRUE(ctx$surv_has_risk_table))
        list(TRUE, "The survival figure has no numbers-at-risk block; the exemplars always show one.")
        else list(FALSE, "Risk-table placement follows the exemplar split (none on HR(t), one under the survival curve)."),
      "RP-07" = if (isTRUE(ctx$rs_run) && !isTRUE(ctx$rs_wording_ok))
        list(TRUE, sprintf("The drafted text uses '%s' while the estimator is the %s.", ctx$rs_forbidden_term, ctx$rs_estimator))
        else list(FALSE, if (isTRUE(ctx$rs_run)) sprintf("The %s is reported throughout as %s.", ctx$rs_estimator, ctx$rs_noun) else "No relative / net survival estimate in this run."),
      "RP-08" = if (isTRUE(ctx$relative_model) && !isTRUE(ctx$ehr_wording_ok))
        list(TRUE, "A background hazard was supplied but the ratios are still labelled hazard ratios.")
        else list(FALSE, if (isTRUE(ctx$relative_model)) "Ratios from the relative survival model are labelled excess hazard ratios." else "No background hazard was supplied; ratios are all-cause hazard ratios."),
      "RP-09" = if (isTRUE(ctx$relative_model) && identical(ctx$ehr_direction, FALSE))
        list(TRUE, sprintf("WARNING (not blocking): %d of %d excess hazard ratios exceed their all-cause counterpart. %s",
                           ctx$ehr_n_violations %||% NA_integer_, ctx$ehr_n_terms %||% NA_integer_,
                           RP_EHR_DIRECTION_NOTE))
        else list(FALSE, if (isTRUE(ctx$relative_model)) sprintf("All %s excess hazard ratios are at or below their all-cause counterparts.", ctx$ehr_n_terms %||% "0") else "Not applicable."),
      "RP-10" = if (isTRUE(ctx$rs_run) && !isTRUE(ctx$bhazard_source_declared))
        list(TRUE, "Relative survival was estimated with no declared background-mortality source.")
        else list(FALSE, if (isTRUE(ctx$rs_run)) sprintf("Background mortality source declared: %s (stratified by %s).", ctx$bhazard_source, paste(ctx$bhazard_strata, collapse = ", ")) else "Not applicable."),
      "RP-11" = if (isTRUE(ctx$rs_above_100))
        list(FALSE, "At least one estimate exceeds 100% and is reported without truncation, with the explanatory sentence in Results.")
        else list(FALSE, "No estimate exceeded 100%."),
      "RP-12" = if (isTRUE(ctx$has_projection) && !isTRUE(ctx$projection_labelled))
        list(TRUE, "Estimates beyond the observed follow-up are reported without a projection label.")
        else list(FALSE, if (isTRUE(ctx$has_projection)) "Time points beyond the observed follow-up are labelled as projections in the table, the figure and the text." else "No estimate goes beyond observed follow-up."),
      "RP-13" = if (isTRUE(ctx$cure_run) && !isTRUE(ctx$cure_has_bhazard))
        list(TRUE, paste("WARNING (not blocking): cure model fitted without background mortality; in a population-based setting",
                         "the cure fraction is not interpretable as statistical cure. It is reported, and worded, as an all-cause",
                         "cure fraction."))
        else list(FALSE, if (isTRUE(ctx$cure_run)) "The cure model was fitted with the background hazard (net survival scale); the cure fraction is a statistical cure fraction." else "No cure model in this run."),
      list(FALSE, "not evaluated"))
    data.frame(id = r$id, severity = r$severity %||% (if (r$blocking) "high" else "medium"),
               triggered = isTRUE(ev[[1]]), blocking = r$blocking,
               rule = r$rule, source = r$src, message = ev[[2]],
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

rp_qc_blocks_draft <- function(checks, force = FALSE) {
  if (isTRUE(force)) return(FALSE)
  any(checks$triggered & checks$blocking)
}

render_rp_qc_md <- function(checks, force = FALSE, extra = NULL) {
  out <- c("# survival-nonph (--engine rp) QC guardrail report", "",
           "Rules RP-01..RP-12 are appendix D of the flexparam-survival exemplar pack and RP-13 was added by WP-F2;",
           "every rule carries the exemplar or methodological source that admitted it. A rule with no source does not exist here.", "")
  n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
  out <- c(out, sprintf("%d of %d rule(s) triggered; %d blocking%s.", n_trig, nrow(checks), n_block,
                        if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else ""), "")
  out <- c(out, "| Rule | Severity | Triggered | Finding | Source |", "|---|---|---|---|---|")
  for (i in seq_len(nrow(checks))) {
    out <- c(out, sprintf("| %s. %s | %s | %s | %s | %s |", checks$id[i], checks$rule[i], checks$severity[i],
                          if (checks$triggered[i]) "YES" else "no", checks$message[i], checks$source[i]))
  }
  if (!is.null(extra) && length(extra)) out <- c(out, "", "## Numerical self-consistency", "", extra)
  c(out, "")
}
