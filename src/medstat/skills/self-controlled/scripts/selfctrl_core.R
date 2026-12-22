#!/usr/bin/env Rscript
# selfctrl_core.R -- estimation kernel for the self-controlled design family
# (SCCS / SCRI / case-crossover).
#
# Spec: acceptance/exemplars/self-controlled/PACK.md (S1-frozen).
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# What lives here: argument plumbing, the window-configuration object that
# drives BOTH the models and the design schematic (F-1), the three estimation
# routes, and the numeric formatters that every reader-facing surface goes
# through.

# ------------------------------------------------------------------ errors ---

.sc_stop <- function(code, msg) {
  stop(structure(class = c("selfctrl_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      selfctrl_code = code)))
}

.sc_warn <- function(code, msg) {
  warning(sprintf("%s: %s", code, msg), call. = FALSE)
  invisible(NULL)
}

.sc_num <- function(x) suppressWarnings(as.numeric(x))

# eventdepenexp() reports its sample size as the string "566 cases" rather than
# a bare integer, so every read of $n/$nevent goes through this
.sc_int <- function(x) {
  if (is.null(x) || !length(x)) return(NA_integer_)
  v <- suppressWarnings(as.integer(gsub("[^0-9]", "", as.character(x)[1])))
  if (length(v)) v else NA_integer_
}

.sc_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)),
             collapse = "|")
  sprintf("%08x", sum(strtoi(charToRaw(s), 16L) * seq_along(charToRaw(s))) %% 4294967296)
}

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# --------------------------------------------------------------- arguments ---

sc_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .sc_stop("MS_INVALID_PARAMETER",
               sprintf("unexpected positional argument '%s'; every input must be a --flag.", a))
    }
    key <- sub("^--", "", a); val <- NULL
    if (grepl("=", key, fixed = TRUE)) {
      j <- regexpr("=", key, fixed = TRUE)
      val <- substr(key, j + 1, nchar(key)); key <- substr(key, 1, j - 1); i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      val <- argv[i + 1]; i <- i + 2
    } else { val <- "TRUE"; i <- i + 1 }
    if (key %in% seen) {
      .sc_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

sc_csv_list <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}

sc_parse_kv <- function(x) {
  v <- sc_csv_list(x)
  if (!length(v)) return(NULL)
  parts <- strsplit(v, "=", fixed = TRUE)
  bad <- vapply(parts, function(p) length(p) != 2, logical(1))
  if (any(bad)) {
    .sc_stop("MS_INVALID_PARAMETER",
             "expected a comma-separated list of key=value pairs, for example \"a=Label a,b=Label b\".")
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

# Labels are mandatory on every reader-facing surface. A generic fallback keeps
# a run alive for a column nobody named, but the QC layer still reports it.
sc_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) {
    .sc_stop("MS_MISSING_LABEL",
             "--labels is required; pass a CSV with variable,label columns or an inline 'a=Label a;b=Label b' string.")
  }
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .sc_stop("MS_MISSING_LABEL", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  if (!length(v)) .sc_stop("MS_MISSING_LABEL", "--labels resolved to nothing.")
  parts <- strsplit(v, "=", fixed = TRUE)
  if (any(vapply(parts, function(p) length(p) != 2, logical(1)))) {
    .sc_stop("MS_MISSING_LABEL", "inline --labels must look like 'a=Label a;b=Label b'.")
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

# A label that does not exist is a generic fallback, never a raw column name on
# a reader-facing surface.
sc_label <- function(labels, key, fallback = NULL) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  if (!is.null(fallback)) return(fallback)
  paste0(toupper(substring(gsub("[_.]+", " ", key), 1, 1)),
         substring(gsub("[_.]+", " ", key), 2))
}

# -------------------------------------------------------------- formatting ---
# PACK T-9. The separator is a journal-family habit, not a statistical rule
# (V-3: A09 uses " to " inside its table and commas in its prose), so it is a
# rendering option and never a QC refusal.

# the en dash is built from its code point so this file stays pure ASCII
.SC_CI_SEP <- c(hyphen = "-", to = " to ", comma = ", ",
                endash = intToUtf8(8211L))

sc_ci_sep <- function(style) {
  style <- style %||% "hyphen"
  if (!style %in% names(.SC_CI_SEP)) {
    .sc_stop("MS_INVALID_PARAMETER",
             sprintf("--ci-sep must be one of %s.", paste(names(.SC_CI_SEP), collapse = ", ")))
  }
  unname(.SC_CI_SEP[[style]])
}

# T-9: BMJ and the JAMA family separate thousands with a space (10 002); PLoS
# Medicine and EJE use a comma (1,651). The space is a non-breaking space,
# built from its code point so this file stays pure ASCII.
.SC_NBSP <- intToUtf8(160L)

.sc_big_mark <- function(thousands) {
  switch(thousands, space = .SC_NBSP, comma = ",", "")
}

sc_fmt_num <- function(x, digits = 2, thousands = "none") {
  if (length(x) == 0) return(character(0))
  big <- .sc_big_mark(thousands)
  vapply(x, function(v) {
    if (!is.finite(v)) return("NA")
    formatC(v, format = "f", digits = digits, big.mark = big)
  }, character(1))
}

sc_fmt_count <- function(x, thousands = "none") {
  big <- .sc_big_mark(thousands)
  vapply(x, function(v) {
    if (!is.finite(v)) return("NA")
    formatC(round(v), format = "d", big.mark = big)
  }, character(1))
}

sc_fmt_est <- function(x, digits = 2, thousands = "none") sc_fmt_num(x, digits, thousands)

sc_fmt_ci <- function(lo, hi, sep = "-", digits = 2, thousands = "none", suffix = "") {
  ok <- is.finite(lo) & is.finite(hi)
  out <- rep("NA", length(lo))
  out[ok] <- sprintf("(%s%s%s%s%s)",
                     paste0(sc_fmt_num(lo[ok], digits, thousands), suffix), sep,
                     paste0(sc_fmt_num(hi[ok], digits, thousands), suffix), "", "")
  out
}

sc_fmt_est_ci <- function(est, lo, hi, sep = "-", digits = 2, thousands = "none", suffix = "") {
  ok <- is.finite(est)
  out <- rep("NA", length(est))
  out[ok] <- paste0(sc_fmt_num(est[ok], digits, thousands), suffix, " ",
                    sc_fmt_ci(lo[ok], hi[ok], sep, digits, thousands, suffix))
  out
}

# T-9: BMJ/PLoS/EJE keep the leading zero; the JAMA family drops it. Neither
# style ever prints P = 0.000 or P = 1.000.
sc_fmt_p <- function(p, style = "plain") {
  vapply(p, function(v) {
    if (!is.finite(v)) return("NA")
    if (style == "jama") {
      if (v < 0.001) return("<.001")
      if (v > 0.99) return(">.99")
      s <- formatC(v, format = "f", digits = if (v < 0.01) 3 else 2)
      return(sub("^0", "", s))
    }
    if (v < 0.001) return("<0.001")
    if (v > 0.99) return(">0.99")
    formatC(v, format = "f", digits = if (v < 0.01) 3 else 2)
  }, character(1))
}

sc_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}

sc_ci_label <- function(alpha) sprintf("%s%% CI", sc_ci_pct(alpha))

sc_z <- function(alpha) stats::qnorm(1 - alpha / 2)

# ---------------------------------------------------------- window config ----
# The window configuration is a first-class object because F-1 (the design
# schematic) is generated FROM it. That is what makes the schematic double as a
# configuration echo: if the picture is wrong, the model is wrong.

sc_parse_window <- function(txt, what) {
  if (is.null(txt) || !nzchar(txt)) return(NULL)
  s <- gsub("\\s+", "", txt)
  s <- gsub("to", "-", s, fixed = TRUE)
  m <- regmatches(s, regexec("^(-?[0-9.]+)[-:,](-?[0-9.]+)$", s))[[1]]
  if (length(m) != 3) {
    .sc_stop("MS_INVALID_PARAMETER",
             sprintf("%s must look like 'a-b' (days relative to the exposure day, day 0 = exposure day); got '%s'.",
                     what, txt))
  }
  v <- as.numeric(m[2:3])
  if (!all(is.finite(v)) || v[2] < v[1]) {
    .sc_stop("MS_INVALID_PARAMETER", sprintf("%s must be an increasing pair; got '%s'.", what, txt))
  }
  v
}

#' Build the canonical window configuration.
#'
#' Every window is expressed in days relative to the exposure day (day 0 = the
#' day of exposure), which is the convention every A-layer exemplar uses.
sc_window_config <- function(design, risk, risk_split = numeric(0), pre = NULL,
                             washout = NULL, control = NULL, day0 = "exclude",
                             post = NULL) {
  if (is.null(risk)) {
    .sc_stop("MS_INVALID_PARAMETER", "--risk-window is required (for example '1-42').")
  }
  wins <- list()
  add <- function(id, label, start, end, role) {
    wins[[length(wins) + 1]] <<- list(id = id, label = label, start = start,
                                      end = end, role = role)
  }
  if (!is.null(pre)) {
    add("pre", sprintf("%g days before exposure", abs(pre[1]) - abs(pre[2]) + 1), pre[1], pre[2], "risk")
  }
  if (identical(day0, "separate")) {
    add("day0", "Day of exposure", 0, 0, "risk")
  }
  # --risk-split names the days a sub-window STARTS on, on the same day-0-is-the
  # -exposure-day clock as --risk-window; it is not a set of offsets from the
  # risk window's own start
  rs <- sort(unique(c(risk[1], risk_split[risk_split > risk[1] & risk_split <= risk[2]])))
  ends <- c(rs[-1] - 1, risk[2])
  for (k in seq_along(rs)) {
    add(sprintf("risk%d", k), sprintf("Days %g to %g after exposure", rs[k], ends[k]),
        rs[k], ends[k], "risk")
  }
  if (!is.null(post)) {
    add("post", sprintf("Days %g to %g after the exposure period", post[1], post[2]),
        post[1], post[2], "risk")
  }
  if (!is.null(washout)) {
    add("washout", sprintf("Washout, days %g to %g", washout[1], washout[2]),
        washout[1], washout[2], "washout")
  }
  if (!is.null(control)) {
    add("control", sprintf("Control interval, days %g to %g", control[1], control[2]),
        control[1], control[2], "reference")
  } else {
    add("reference", "Reference period", NA_real_, NA_real_, "reference")
  }
  # Overlap inside one dose is a specification error, not a modelling choice.
  risk_w <- Filter(function(w) w$role == "risk" && is.finite(w$start), wins)
  # SCRI intervals are inclusive day ranges (the interval builder uses
  # ``end - start + 1``). A risk/control intersection would therefore count
  # the same person-time as both exposed and reference; reject it before fit.
  if (identical(design, "scri") && !is.null(control)) {
    overlap <- vapply(risk_w, function(w) w$start <= control[2] && control[1] <= w$end,
                      logical(1))
    if (any(overlap)) {
      hit <- risk_w[[which(overlap)[1]]]
      .sc_stop("MS_WINDOW_OVERLAP", sprintf(
        "SCRI risk interval '%s' (%g-%g) and control interval (%g-%g) overlap under inclusive day-window semantics.",
        hit$id, hit$start, hit$end, control[1], control[2]))
    }
  }
  if (length(risk_w) > 1) {
    ord <- order(vapply(risk_w, function(w) w$start, numeric(1)))
    risk_w <- risk_w[ord]
    for (k in seq_len(length(risk_w) - 1)) {
      if (risk_w[[k]]$end >= risk_w[[k + 1]]$start) {
        .sc_stop("MS_WINDOW_OVERLAP",
                 sprintf("windows '%s' and '%s' overlap within a single exposure; risk windows for one exposure must be disjoint.",
                         risk_w[[k]]$id, risk_w[[k + 1]]$id))
      }
    }
    # A gap between two named windows is not empty in the fitted model: the
    # SCCS parameterisation is contiguous, so those days would be absorbed into
    # whichever neighbour happens to be adjacent, silently. Naming the gap keeps
    # the schematic, the table and the model describing the same partition. The
    # commonest case is a pre-exposure window ending on day -1 with a risk
    # window starting on day 1, which leaves the day of exposure unclaimed.
    fill <- list()
    for (k in seq_len(length(risk_w) - 1)) {
      a <- risk_w[[k]]$end + 1; b <- risk_w[[k + 1]]$start - 1
      if (b >= a) {
        lbl <- if (a == 0 && b == 0) "Day of exposure" else
          sprintf("Days %g to %g relative to exposure", a, b)
        fill[[length(fill) + 1]] <- list(id = sprintf("gap%d", k), label = lbl,
                                         start = a, end = b, role = "risk")
      }
    }
    if (length(fill)) {
      wins <- c(wins, fill)
      keys <- vapply(wins, function(w) if (is.finite(w$start)) w$start else Inf, numeric(1))
      wins <- wins[order(keys)]
    }
  }
  list(design = design, windows = wins, risk = risk, risk_split = risk_split,
       pre = pre, washout = washout, control = control, day0 = day0, post = post)
}

sc_window_frame <- function(cfg) {
  do.call(rbind, lapply(cfg$windows, function(w) {
    data.frame(id = w$id, label = w$label, start = w$start, end = w$end,
               role = w$role, stringsAsFactors = FALSE)
  }))
}

# --------------------------------------------------- overlapping two doses ---
# V-1 last row / A08: merging an overlapping second-dose risk window into either
# side overestimates that side's RI by 6.0-26.0% (dose 1) or 7.3-34.0% (dose 2).
# This is a hard interlock with a citation, not a guess about user error.

sc_detect_overlap <- function(dat, dose_cols, cfg) {
  if (length(dose_cols) < 2) return(list(any = FALSE, n = 0L, ids = character(0)))
  risk <- cfg$risk
  d1 <- suppressWarnings(as.numeric(dat[[dose_cols[1]]]))
  d2 <- suppressWarnings(as.numeric(dat[[dose_cols[2]]]))
  ok <- is.finite(d1) & is.finite(d2)
  if (!any(ok)) return(list(any = FALSE, n = 0L, ids = character(0)))
  a1 <- d1[ok] + risk[1]; b1 <- d1[ok] + risk[2]
  a2 <- d2[ok] + risk[1]; b2 <- d2[ok] + risk[2]
  hit <- (a2 <= b1) & (a1 <= b2)
  list(any = any(hit), n = sum(hit), ids = as.character(dat[[1]][ok][hit]))
}

# ------------------------------------------------------------ SCCS engine ----

sc_require <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    .sc_stop("MS_MISSING_PACKAGE",
             sprintf("required package(s) not available: %s. Install them or run the module in an environment that has them.",
                     paste(miss, collapse = ", ")))
  }
  invisible(TRUE)
}

#' Normalise any SCCS-package fit into one tidy frame.
#'
#' standardsccs()/semisccs() return an object of class summary.coxph, so coef()
#' silently yields NULL. Coefficients and standard errors are read from
#' $coefficients and the interval is rebuilt at the requested alpha (the
#' package's own $conf.int is hard-coded at 95%).
sc_tidy_sccs <- function(fit, alpha = 0.05, effect_type = "IRR", analysis_id = "sccs") {
  cm <- fit$coefficients
  if (is.null(cm)) {
    .sc_stop("MS_ENGINE_OUTPUT",
             "the SCCS fit carried no coefficient matrix; the model did not converge.")
  }
  if (is.null(dim(cm))) cm <- matrix(cm, nrow = 1, dimnames = list(names(fit$coefficients), NULL))
  co <- cm[, 1]
  se <- if (ncol(cm) >= 3) cm[, 3] else rep(NA_real_, length(co))
  # eventdepenobs()/robust fits carry a robust se in column 4
  if (!is.null(colnames(cm)) && "robust se" %in% colnames(cm)) se <- cm[, "robust se"]
  z <- sc_z(alpha)
  p <- if (ncol(cm) >= 5) cm[, ncol(cm)] else 2 * stats::pnorm(-abs(co / se))
  data.frame(term = rownames(cm), analysis_id = analysis_id, effect_type = effect_type,
             coef = as.numeric(co), se = as.numeric(se),
             estimate = exp(as.numeric(co)),
             ci_low = exp(as.numeric(co) - z * as.numeric(se)),
             ci_high = exp(as.numeric(co) + z * as.numeric(se)),
             p_value = as.numeric(p),
             n_unweighted = .sc_int(fit$n),
             n_events = .sc_int(fit$nevent),
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Events and person-time per exposure window, taken from the same chopped
#' data the model was fitted on (T-1/T-2 require both on every window row).
sc_window_counts <- function(chop, drug_col, time_unit_days = 365.25) {
  if (is.null(chop) || !nrow(chop)) return(NULL)
  if (!drug_col %in% names(chop)) return(NULL)
  g <- factor(chop[[drug_col]])
  ev <- tapply(chop$event, g, sum)
  pt <- tapply(chop$interval, g, sum)
  data.frame(window_level = as.integer(as.character(levels(g))),
             n_events = as.integer(ev),
             person_days = as.numeric(pt),
             person_years = as.numeric(pt) / time_unit_days,
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Exact Poisson crude incidence per 100 person-years.
sc_crude_rate <- function(events, person_years, alpha = 0.05, per = 100) {
  out <- data.frame(rate = rep(NA_real_, length(events)),
                    rate_low = NA_real_, rate_high = NA_real_)
  for (i in seq_along(events)) {
    if (!is.finite(events[i]) || !is.finite(person_years[i]) || person_years[i] <= 0) next
    if (events[i] == 0) {
      hi <- stats::qchisq(1 - alpha / 2, 2 * (events[i] + 1)) / 2
      out$rate[i] <- 0
      out$rate_low[i] <- 0
      out$rate_high[i] <- per * hi / person_years[i]
      next
    }
    lo <- stats::qchisq(alpha / 2, 2 * events[i]) / 2
    hi <- stats::qchisq(1 - alpha / 2, 2 * (events[i] + 1)) / 2
    out$rate[i] <- per * events[i] / person_years[i]
    out$rate_low[i] <- per * lo / person_years[i]
    out$rate_high[i] <- per * hi / person_years[i]
  }
  out
}

# V-11: A02 states "RI was not estimated for risk periods with <2 cases".
SC_MIN_EVENTS <- 2L

#' Assemble the T-1 window rows from one SCCS fit.
#'
#' One row per fitted risk window plus the reference row, each carrying the
#' event count, the person-time, the crude incidence and the effect estimate.
#' Shared by the overall analysis and by every stratum of an effect-modification
#' analysis, because T-1's third hard rule wants the stratified block to repeat
#' the COMPLETE set of window rows, and two code paths would drift.
#' The suppressed-window ids ride back as an attribute.
sc_build_window_table <- function(tidy, counts, win_ids, win_labels, win_starts, win_ends,
                                  drug_col, alpha = 0.05, n_unweighted = NA_integer_) {
  n_win <- length(win_ids)
  main <- data.frame(
    id = c(win_ids, "reference"),
    label = c(win_labels, "Reference period"),
    start = c(win_starts, NA_real_),
    end = c(win_ends, NA_real_),
    role = c(rep("risk", n_win), "reference"),
    stringsAsFactors = FALSE)
  main$n_events <- NA_integer_; main$person_years <- NA_real_
  if (!is.null(counts)) {
    for (i in seq_len(n_win)) {
      r <- counts[counts$window_level == i, , drop = FALSE]
      if (nrow(r)) { main$n_events[i] <- r$n_events[1]; main$person_years[i] <- r$person_years[1] }
    }
    r0 <- counts[counts$window_level == 0, , drop = FALSE]
    if (nrow(r0)) {
      main$n_events[n_win + 1] <- r0$n_events[1]
      main$person_years[n_win + 1] <- r0$person_years[1]
    }
  }
  cr <- sc_crude_rate(main$n_events, main$person_years, alpha)
  main <- cbind(main, cr)
  main$estimate <- NA_real_; main$ci_low <- NA_real_; main$ci_high <- NA_real_
  main$p_value <- NA_real_; main$coef <- NA_real_; main$se <- NA_real_
  for (i in seq_len(n_win)) {
    term <- sprintf("%s%d", drug_col, i)
    r <- tidy[tidy$term == term, , drop = FALSE]
    if (nrow(r)) {
      main$estimate[i] <- r$estimate[1]; main$ci_low[i] <- r$ci_low[1]
      main$ci_high[i] <- r$ci_high[1]; main$p_value[i] <- r$p_value[1]
      main$coef[i] <- r$coef[1]; main$se[i] <- r$se[1]
    }
  }
  # V-11: a window with fewer than 2 events is released as NA with a footnote.
  supp <- main$id[seq_len(n_win)][is.finite(main$n_events[seq_len(n_win)]) &
                                    main$n_events[seq_len(n_win)] < SC_MIN_EVENTS]
  for (s in supp) {
    i <- which(main$id == s)
    main$estimate[i] <- NA_real_; main$ci_low[i] <- NA_real_
    main$ci_high[i] <- NA_real_; main$p_value[i] <- NA_real_
  }
  main$n_unweighted <- n_unweighted
  attr(main, "suppressed_windows") <- as.character(supp)
  main
}

sc_apply_min_events <- function(tidy, counts_map, min_events = SC_MIN_EVENTS) {
  if (is.null(tidy) || !nrow(tidy)) return(tidy)
  tidy$suppressed <- FALSE
  for (i in seq_len(nrow(tidy))) {
    n <- counts_map[[tidy$term[i]]]
    if (!is.null(n) && is.finite(n) && n < min_events) {
      tidy$estimate[i] <- NA_real_; tidy$ci_low[i] <- NA_real_
      tidy$ci_high[i] <- NA_real_; tidy$p_value[i] <- NA_real_
      tidy$suppressed[i] <- TRUE
    }
  }
  tidy
}

# ------------------------------------------------------------ SCRI engine ----
# SCRI cannot be expressed as a standardsccs() call whenever a washout interval
# is declared: the package's observation period is contiguous, so washout time
# would silently fall into the reference and inflate the control interval's
# person-time. The intervals are therefore built here and fitted with the same
# estimator standardsccs() uses internally -- an exact conditional likelihood
# stratified on the individual with log(interval length) as an offset -- which
# the smoke test pins against standardsccs() on a washout-free configuration.

sc_scri_intervals <- function(exposure, event, obs_start, obs_end, cfg, ids,
                              age_cut = NULL) {
  wins <- Filter(function(w) is.finite(w$start), cfg$windows)
  keep <- vapply(wins, function(w) w$role %in% c("risk", "reference"), logical(1))
  wins <- wins[keep]
  rows <- list()
  for (i in seq_along(exposure)) {
    e <- exposure[i]
    if (!is.finite(e)) next
    for (w in wins) {
      a <- e + w$start; b <- e + w$end
      a <- max(a, obs_start[i]); b <- min(b, obs_end[i])
      if (!is.finite(a) || !is.finite(b) || b < a) next
      len <- b - a + 1
      ev <- is.finite(event[i]) && event[i] >= a && event[i] <= b
      band <- if (is.null(age_cut)) NA_character_ else
        as.character(cut((a + b) / 2, breaks = c(-Inf, age_cut, Inf), labels = FALSE))
      rows[[length(rows) + 1]] <- data.frame(
        id = as.character(ids[i]), window = w$id, window_label = w$label,
        role = w$role, start = a, end = b, len = len,
        event = as.integer(ev), age_band = band, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) {
    .sc_stop("MS_EMPTY_DATA",
             "no case contributed a risk or control interval; check --risk-window and --control-window.")
  }
  out <- do.call(rbind, rows)
  # a case with no event inside the retained intervals carries no information
  # in a conditional likelihood and is dropped, with the count reported
  keep_id <- unique(out$id[out$event == 1L])
  attr(out, "dropped_ids") <- setdiff(unique(out$id), keep_id)
  out[out$id %in% keep_id, , drop = FALSE]
}

sc_fit_scri <- function(iv, ref_window, alpha = 0.05, effect_type = "IRR",
                        analysis_id = "scri_main") {
  sc_require("survival")
  iv$window <- stats::relevel(factor(iv$window), ref = ref_window)
  rhs <- "window"
  if (!all(is.na(iv$age_band)) && length(unique(iv$age_band[!is.na(iv$age_band)])) > 1) {
    iv$age_band <- factor(iv$age_band)
    rhs <- paste(rhs, "age_band", sep = " + ")
  }
  f <- stats::as.formula(sprintf(
    "survival::Surv(rep(1, nrow(iv)), event) ~ %s + strata(id) + offset(log(len))", rhs))
  fit <- sc_guard_fit(survival::coxph(f, data = iv, method = "exact"),
                      engine = "SCRI conditional likelihood")
  # coxph can return an object after exhausting iterations or producing an
  # aliased/non-finite coefficient.  That object is diagnostic evidence, not
  # a result that may be formatted into a table or draft.
  if (!sc_model_converged(fit)) {
    .sc_stop("MS_MODEL_DID_NOT_CONVERGE",
             "the SCRI conditional likelihood did not converge to finite estimable coefficients.")
  }
  cm <- summary(fit)$coefficients
  z <- sc_z(alpha)
  data.frame(term = rownames(cm), analysis_id = analysis_id, effect_type = effect_type,
             coef = cm[, 1], se = cm[, 3],
             estimate = exp(cm[, 1]),
             ci_low = exp(cm[, 1] - z * cm[, 3]),
             ci_high = exp(cm[, 1] + z * cm[, 3]),
             p_value = 2 * stats::pnorm(-abs(cm[, 1] / cm[, 3])),
             n_unweighted = nrow(iv), n_events = sum(iv$event),
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Return whether a fitted model is safe to turn into a publication result.
#'
#' Different engines expose convergence differently, so use their explicit
#' flag/failure field when supplied and require finite estimable coefficients
#' in every case.  This deliberately does not infer convergence from a
#' successfully constructed data frame.
sc_model_converged <- function(fit) {
  if (is.null(fit)) return(FALSE)
  flag <- fit$converged
  if (!is.null(flag) && (!length(flag) || !isTRUE(flag[1]))) return(FALSE)
  failure <- fit$fail
  if (!is.null(failure) && length(failure) && any(nzchar(as.character(failure)))) return(FALSE)
  co <- fit$coefficients
  if (is.null(co)) co <- tryCatch(stats::coef(fit), error = function(e) NULL)
  is.numeric(co) && length(co) > 0L && all(is.finite(co))
}

#' Evaluate one model fit and turn convergence warnings into a typed refusal.
#'
#' coxph/clogit signal an iteration limit by warning rather than by retaining a
#' usable `converged` field.  A finite intermediate coefficient is not enough
#' to make that a reportable result, so retain the warning long enough to let
#' the fit return, then stop before any table or draft can be written.
sc_guard_fit <- function(expr, engine = "model") {
  fit_expr <- substitute(expr)
  convergence_warning <- character(0)
  fit <- withCallingHandlers(
    eval.parent(fit_expr),
    warning = function(w) {
      msg <- conditionMessage(w)
      if (grepl("did not converge|ran out of iterations|coefficient may be infinite",
                msg, ignore.case = TRUE)) {
        convergence_warning <<- c(convergence_warning, msg)
      }
    })
  if (length(convergence_warning) || !sc_model_converged(fit)) {
    detail <- if (length(convergence_warning)) paste(unique(convergence_warning), collapse = "; ") else
      "the fitted object did not expose finite estimable coefficients"
    .sc_stop("MS_MODEL_DID_NOT_CONVERGE",
             sprintf("the %s did not converge to finite estimable coefficients (%s).", engine, detail))
  }
  fit
}

# ------------------------------------------------ case-crossover machinery ---

#' Time-stratified referent selection (V-9).
#'
#' The default stratum is year x month x day-of-week -- the majority convention
#' -- with hour added automatically for an hourly exposure and any extra
#' dimension (a spatial unit) appended on request.
sc_time_strata <- function(dates, hours = NULL, extra = NULL, referent = "time-stratified") {
  if (referent == "fixed-offset") {
    .sc_stop("MS_INVALID_PARAMETER",
             "sc_time_strata() is only for the time-stratified referent; the fixed-offset referent builds its control days directly.")
  }
  key <- paste(format(dates, "%Y"), format(dates, "%m"), format(dates, "%u"), sep = ":")
  if (!is.null(hours)) key <- paste(key, sprintf("%02d", as.integer(hours)), sep = ":")
  if (!is.null(extra)) key <- paste(key, as.character(extra), sep = ":")
  factor(key)
}

#' Overdispersion pre-check (V-4 / A10 / Armstrong 2014).
#'
#' Conditional logistic regression cannot represent overdispersion, so the
#' aggregated-count route must know the dispersion before it reports an
#' interval. This is a mandatory pre-step, not an option.
sc_overdispersion_check <- function(formula, data, stratum, alpha = 0.05) {
  sc_require("gnm")
  # the eliminate= expression is evaluated inside the model frame, so the
  # stratum has to travel as a COLUMN of `data` -- referring to it as
  # `data$...` from the calling frame makes gnm() resolve `data` to the base
  # function of that name
  data$.sc_stratum <- factor(stratum)
  m <- gnm::gnm(formula, data = data, family = stats::quasipoisson,
                eliminate = .sc_stratum)
  phi <- summary(m)$dispersion
  list(dispersion = as.numeric(phi),
       overdispersed = is.finite(phi) && phi > 1.2,
       model = m)
}

#' Expand individual case days into a matched case/control set.
sc_expand_case_control <- function(case_dates, ids, referent = "time-stratified",
                                   offset_days = 14, hours = NULL, extra = NULL) {
  rows <- list()
  for (i in seq_along(case_dates)) {
    cd <- case_dates[i]
    if (is.na(cd)) next
    if (referent == "fixed-offset") {
      ctrl <- cd - offset_days
    } else {
      mon <- as.integer(format(cd, "%m")); yr <- as.integer(format(cd, "%Y"))
      first <- as.Date(sprintf("%04d-%02d-01", yr, mon))
      last <- seq(first, by = "month", length.out = 2)[2] - 1
      all_d <- seq(first, last, by = "day")
      ctrl <- all_d[format(all_d, "%u") == format(cd, "%u") & all_d != cd]
    }
    ctrl <- ctrl[!is.na(ctrl)]
    if (!length(ctrl)) next
    # Defect C4 (merged matched sets): the matched set is the CASE EVENT, not
    # the person. Keying it on the id alone pooled every case day of a person
    # who had more than one event into a single stratum with several cases.
    # One set per case row; .sc_id keeps the person for cluster-robust SEs.
    rows[[length(rows) + 1]] <- data.frame(
      .sc_set = paste(as.character(ids[i]), i, sep = ":"),
      .sc_id = as.character(ids[i]),
      .sc_date = c(cd, ctrl),
      .sc_case = c(1L, rep(0L, length(ctrl))),
      .sc_hour = if (is.null(hours)) NA_integer_ else as.integer(hours[i]),
      .sc_extra = if (is.null(extra)) NA_character_ else as.character(extra[i]),
      stringsAsFactors = FALSE)
  }
  if (!length(rows)) {
    .sc_stop("MS_EMPTY_DATA", "no case day produced a usable control day.")
  }
  do.call(rbind, rows)
}

#' Standard-error column of a clogit/coxph coefficient matrix: the robust
#' (cluster) SE when the model carries one, the model SE otherwise (C4).
sc_se_col <- function(cm) {
  if ("robust se" %in% colnames(cm)) "robust se" else colnames(cm)[3]
}

#' Relative odds ratio for effect modification (V-10).
#'
#' The comparison of two strata is answered by an interaction term, never by
#' eyeballing two stratum-specific odds ratios side by side.
sc_ror <- function(fit, term, alpha = 0.05) {
  cm <- summary(fit)$coefficients
  if (!term %in% rownames(cm)) return(NULL)
  co <- cm[term, 1]; se <- cm[term, if ("robust se" %in% colnames(cm)) "robust se" else 3]
  z <- sc_z(alpha)
  list(estimate = exp(co), ci_low = exp(co - z * se), ci_high = exp(co + z * se),
       p_value = 2 * stats::pnorm(-abs(co / se)), coef = co, se = se)
}

#' V-11, applied to the interaction terms.
#'
#' A window that carried too few events to be estimated in one stratum still
#' produces an interaction coefficient, and it is nonsense: an SE of 200 on the
#' log scale prints an interval spanning 400 orders of magnitude. The row is
#' kept but released as NA, which is what A05's figure legend prescribes --
#' "NA indicates not available (model did not converge due to an insufficient
#' number of outcomes)" -- rather than dropped, so the reader sees the window.
sc_suppress_ror <- function(ror_rows, strat_tables) {
  if (is.null(ror_rows) || !nrow(ror_rows)) return(ror_rows)
  estimable <- Reduce(intersect, lapply(strat_tables, function(tb) {
    tb$id[tb$role == "risk" & is.finite(tb$estimate) & is.finite(tb$se)]
  }))
  bad <- !(ror_rows$window %in% estimable)
  if (any(bad)) {
    for (cl in c("estimate", "ci_low", "ci_high", "p_value", "coef", "se")) {
      ror_rows[[cl]][bad] <- NA_real_
    }
  }
  ror_rows
}

#' Two-stratum z test on the log scale (A04 / A07 wording), reported alongside
#' the interaction-term ROR so both conventions are available.
sc_z_test <- function(coef1, se1, coef2, se2) {
  d <- coef1 - coef2
  s <- sqrt(se1^2 + se2^2)
  z <- d / s
  list(z = z, p_value = 2 * stats::pnorm(-abs(z)),
       ratio = exp(d), se = s)
}

# --------------------------------------------------------- attributable AR ---
# T-4 / W-13, A02 verbatim: AF = (RI - 1)/RI; attributable cases = AF x events
# in that interval; attributable risk = attributable cases / doses.

sc_attributable <- function(ri, ri_low, ri_high, events, doses, per = 1e6) {
  af <- (ri - 1) / ri
  cases <- af * events
  out <- data.frame(ri = ri, attributable_fraction = af, attributable_cases = cases,
                    doses = doses, attributable_risk = per * cases / doses,
                    stringsAsFactors = FALSE)
  out$attributable_risk_low <- per * ((ri_low - 1) / ri_low) * events / doses
  out$attributable_risk_high <- per * ((ri_high - 1) / ri_high) * events / doses
  out
}

# ------------------------------------------------------------------ misc -----

sc_read_data <- function(path) {
  if (!file.exists(path)) .sc_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else if (grepl("\\.dta$", path, ignore.case = TRUE)) {
    sc_require("haven")
    as.data.frame(haven::read_dta(path))
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = TRUE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!nrow(d)) .sc_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d)
}

#' Turn a date-like or numeric column into the analysis clock (days).
sc_as_day <- function(x, origin = NULL) {
  if (is.numeric(x)) return(as.numeric(x))
  d <- suppressWarnings(as.Date(as.character(x)))
  if (all(is.na(d))) {
    .sc_stop("MS_INVALID_PARAMETER",
             "a time column was neither numeric nor parseable as a date (expected YYYY-MM-DD).")
  }
  if (is.null(origin)) origin <- min(d, na.rm = TRUE)
  as.numeric(d - origin)
}

sc_mkdir <- function(...) {
  p <- file.path(...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

sc_write_csv <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8", na = "NA")
  invisible(path)
}
