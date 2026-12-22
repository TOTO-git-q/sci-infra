#!/usr/bin/env Rscript
# recur_core.R -- estimation kernel for the recurrent-event family:
# negative binomial annualised rates, Andersen-Gill, Prentice-Williams-Peterson
# (total time and gap time), Lin-Wei-Yang-Ying proportional rates,
# Wei-Lin-Weissfeld by event order, and the joint frailty model for a terminal
# event.
#
# Spec: acceptance/exemplars/recurrent-events/PACK.md (S1-frozen, 2026-08-28).
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# What lives here: argument plumbing, the wide<->long reshape with its
# total-follow-up invariance assertion (PACK C-1d), every estimator, the mean
# cumulative function and its Ghosh-Lin counterpart, and the rate arithmetic
# behind T-3.

# ------------------------------------------------------------------ errors ---

.re_stop <- function(code, msg) {
  stop(structure(class = c("recur_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      recur_code = code)))
}

.re_warn <- function(code, msg) {
  warning(sprintf("%s: %s", code, msg), call. = FALSE)
  invisible(NULL)
}

.re_num <- function(x) suppressWarnings(as.numeric(x))

.re_int <- function(x) {
  if (is.null(x) || !length(x)) return(NA_integer_)
  v <- suppressWarnings(as.integer(gsub("[^0-9]", "", as.character(x)[1])))
  if (length(v)) v else NA_integer_
}

# Defined unconditionally, with no exists() guard: base R >= 4.4 ships a
# narrower %||% and a guard silently degrades this file's semantics depending on
# source() order (_shared/docs/CONVENTIONS.md section 5).
`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# --------------------------------------------------------------- arguments ---

re_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .re_stop("MS_INVALID_PARAMETER",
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
      .re_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

re_csv_list <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}

# Labels are mandatory on every reader-facing surface.
re_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) {
    .re_stop("MS_MISSING_LABEL",
             "--labels is required; pass a CSV with variable,label columns or an inline 'a=Label a;b=Label b' string.")
  }
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .re_stop("MS_MISSING_LABEL", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  if (!length(v)) .re_stop("MS_MISSING_LABEL", "--labels resolved to nothing.")
  parts <- strsplit(v, "=", fixed = TRUE)
  if (any(vapply(parts, function(p) length(p) != 2, logical(1)))) {
    .re_stop("MS_MISSING_LABEL", "inline --labels must look like 'a=Label a;b=Label b'.")
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

re_label <- function(labels, key, fallback = NULL) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  if (!is.null(fallback)) return(fallback)
  paste0(toupper(substring(gsub("[_.]+", " ", key), 1, 1)),
         substring(gsub("[_.]+", " ", key), 2))
}

re_require <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    .re_stop("MS_MISSING_PACKAGE",
             sprintf("required package(s) not available: %s.", paste(miss, collapse = ", ")))
  }
  invisible(TRUE)
}

# -------------------------------------------------------------- formatting ---
# PACK V-4. The separator and the P-value style are journal-family habits, not
# statistical rules, so they are rendering options and never a QC refusal.

# built from code points so this file stays pure ASCII
.RE_CI_SEP <- c(hyphen = "-", to = " to ", comma = ", ", endash = intToUtf8(8211L))
.RE_NBSP <- intToUtf8(160L)
.RE_MINUS <- intToUtf8(8722L)
# Typographic marks the PACK's table skeletons use verbatim, built from their
# code points so every .R file in this module stays pure ASCII.
.RE_DAGGER <- intToUtf8(8224L)
.RE_DDAGGER <- intToUtf8(8225L)
.RE_GE <- intToUtf8(8805L)
.RE_ELLIPSIS <- intToUtf8(8230L)

re_ci_sep <- function(style) {
  style <- style %||% "hyphen"
  if (!style %in% names(.RE_CI_SEP)) {
    .re_stop("MS_INVALID_PARAMETER",
             sprintf("--ci-sep must be one of %s.", paste(names(.RE_CI_SEP), collapse = ", ")))
  }
  unname(.RE_CI_SEP[[style]])
}

.re_big_mark <- function(thousands) switch(thousands, space = .RE_NBSP, comma = ",", "")

# T-3: BMJ sets a negative sign as U+2212, not as an ASCII hyphen. That is a
# rendering habit, so it rides on --minus rather than on a statistical rule.
re_fmt_num <- function(x, digits = 2, thousands = "none", minus = "ascii") {
  if (length(x) == 0) return(character(0))
  big <- .re_big_mark(thousands)
  vapply(x, function(v) {
    if (!is.finite(v)) return("NA")
    s <- formatC(v, format = "f", digits = digits, big.mark = big)
    if (identical(minus, "unicode")) s <- sub("^-", .RE_MINUS, s)
    s
  }, character(1))
}

re_fmt_count <- function(x, thousands = "none") {
  big <- .re_big_mark(thousands)
  vapply(x, function(v) {
    if (!is.finite(v)) return("NA")
    formatC(round(v), format = "d", big.mark = big)
  }, character(1))
}

#' A plain hyphen cannot separate two negative bounds: "(-12758--706)" is not
#' readable, which is exactly why BMJ -- the source of T-3, the one skeleton with
#' a negative row -- sets both the separator as " to " and the sign as U+2212.
#' The separator therefore falls back to " to " for a negative bound, and the
#' table that triggers it says so in a footnote.
re_fmt_ci <- function(lo, hi, sep = "-", digits = 2, thousands = "none", minus = "ascii") {
  ok <- is.finite(lo) & is.finite(hi)
  out <- rep("NA", length(lo))
  eff_sep <- rep(sep, length(lo))
  if (identical(sep, "-")) eff_sep[ok & (lo < 0 | hi < 0)] <- " to "
  out[ok] <- sprintf("(%s%s%s)", re_fmt_num(lo[ok], digits, thousands, minus), eff_sep[ok],
                     re_fmt_num(hi[ok], digits, thousands, minus))
  out
}

#' Whether re_fmt_ci() had to fall back for these bounds, so the caller can add
#' the footnote rather than leaving the reader to notice a mixed convention.
re_ci_sep_fell_back <- function(lo, hi, sep) {
  identical(sep, "-") && any(is.finite(lo) & is.finite(hi) & (lo < 0 | hi < 0))
}

#' NNT is printed as a whole number in T-3 (20, 19, 63), but a value below 10
#' rounds to something the reader cannot use, so small values keep one decimal.
re_nnt_digits <- function(x) if (any(is.finite(x) & abs(x) < 10)) 1 else 0

re_fmt_est_ci <- function(est, lo, hi, sep = "-", digits = 2, thousands = "none",
                          minus = "ascii") {
  ok <- is.finite(est)
  out <- rep("NA", length(est))
  out[ok] <- paste0(re_fmt_num(est[ok], digits, thousands, minus), " ",
                    re_fmt_ci(lo[ok], hi[ok], sep, digits, thousands, minus))
  out
}

# V-4: the JAMA family drops the leading zero, BMJ and Circulation keep it.
#
# The number of decimals is not a house style, it is PACK T-1 rule 4: "P values
# to 3 decimals". Every printed P in the exemplar tables obeys it (T-1 0.031 /
# 0.006 / 0.032, T-6 0.032 / 0.021 / 0.117 / 0.290), so the plain style prints
# three. The JAMA style keeps its own habit -- T-4's source prints .03 and <.001
# -- and is left alone.
re_fmt_p <- function(p, style = "plain") {
  vapply(p, function(v) {
    if (!is.finite(v)) return("NA")
    if (identical(style, "jama")) {
      if (v < 0.001) return("<.001")
      if (v > 0.99) return(">.99")
      s <- formatC(v, format = "f", digits = if (v < 0.01) 3 else 2)
      return(sub("^0", "", s))
    }
    if (v < 0.001) return("<0.001")
    if (v > 0.999) return(">0.999")
    formatC(v, format = "f", digits = 3)
  }, character(1))
}

#' Join a P-value label to its formatted value without doubling the operator:
#' re_fmt_p() already carries "<"/">" at the thresholds, so gluing it after a
#' literal "=" prints "P = <.001". The exemplars print "P<.001" / "P = .04",
#' never "= <".
re_p_label <- function(p, style = "plain", prefix = "P", tight = FALSE) {
  vapply(p, function(v) {
    s <- re_fmt_p(v, style)
    cmp <- substr(s, 1, 1)
    if (cmp %in% c("<", ">")) {
      if (tight) paste0(prefix, cmp, substring(s, 2))
      else paste(prefix, cmp, substring(s, 2))
    } else {
      if (tight) paste0(prefix, "=", s) else paste(prefix, "=", s)
    }
  }, character(1))
}

#' Lower-case a reader-facing label for use inside a sentence, WITHOUT
#' destroying the case the user typed.
#'
#' PACK T-5's source (PMID 42148875) prints "severe COPD exacerbation events"
#' verbatim, and SKILL.md step 4 says every reader-facing surface uses the
#' caller's labels. An unconditional tolower() turns COPD into copd, ED into ed
#' and ICU into icu, which is not a style choice, it is a corrupted acronym.
#'
#' The rule is deliberately narrow: a token is demoted only when it looks like a
#' sentence-cased ordinary word, i.e. it carries no upper-case letter anywhere
#' except possibly the first position. Anything with an internal capital (COPD,
#' FEV1, McArdle) is an acronym or a proper name and is left exactly as typed.
re_lower_label <- function(s) {
  if (!length(s)) return(s)
  vapply(s, function(x) {
    if (is.na(x) || !nzchar(x)) return(x)
    w <- strsplit(x, " ", fixed = TRUE)[[1]]
    paste(vapply(w, function(tok) {
      if (!nzchar(tok)) return(tok)
      if (grepl("[A-Z]", substring(tok, 2))) return(tok)
      paste0(tolower(substring(tok, 1, 1)), substring(tok, 2))
    }, character(1)), collapse = " ")
  }, character(1), USE.NAMES = FALSE)
}

re_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}
re_ci_label <- function(alpha) sprintf("%s%% CI", re_ci_pct(alpha))
re_z <- function(alpha) stats::qnorm(1 - alpha / 2)

# ------------------------------------------------------------------ io -------

re_read_data <- function(path) {
  if (!file.exists(path)) .re_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else if (grepl("\\.dta$", path, ignore.case = TRUE)) {
    re_require("haven")
    as.data.frame(haven::read_dta(path))
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = TRUE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!nrow(d)) .re_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d)
}

re_mkdir <- function(...) {
  p <- file.path(...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

re_write_csv <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8", na = "NA")
  invisible(path)
}

re_write_text <- function(txt, path) {
  con <- file(path, open = "wt", encoding = "UTF-8")
  on.exit(close(con))
  writeLines(txt, con)
  invisible(path)
}

# ============================================================== reshaping =====
# PACK C-1d, quoting ?bladder verbatim: "in transforming from the WLW to the AG
# style data set there is a quite common programming mistake that leads to extra
# follow-up time for 12 subjects ... it results in the addition of a small amount
# of immortal time bias and shrinks the fitted coefficients towards zero."
# Every reshape in this module therefore ends in re_assert_followup().

RE_FU_TOL <- 1e-8

#' Total observed follow-up implied by a counting-process (long) table.
re_total_followup_long <- function(d, start = "start", stop = "stop") {
  sum(as.numeric(d[[stop]]) - as.numeric(d[[start]]), na.rm = TRUE)
}

#' Total observed follow-up implied by a wide (WLW) table: each subject
#' contributes the largest time on any of their rows, once.
re_total_followup_wide <- function(d, id = "id", time = "time") {
  sum(tapply(as.numeric(d[[time]]), as.character(d[[id]]), max, na.rm = TRUE))
}

#' The invariance assertion itself. Called after every reshape; a mismatch is a
#' typed error, never a warning, because the failure mode it guards is silent.
re_assert_followup <- function(before, after, what = "reshape") {
  if (!is.finite(before) || !is.finite(after)) {
    .re_stop("MS_FOLLOWUP_NOT_INVARIANT",
             sprintf("%s produced a non-finite total follow-up time.", what))
  }
  if (abs(before - after) > RE_FU_TOL * max(1, abs(before))) {
    .re_stop("MS_FOLLOWUP_NOT_INVARIANT", sprintf(paste0(
      "%s changed the total observed follow-up from %.10g to %.10g. ?bladder records this as a common ",
      "programming mistake that adds immortal time and shrinks the fitted coefficients towards zero, so ",
      "the reshape is refused rather than reported."), what, before, after))
  }
  invisible(TRUE)
}

#' Wide (WLW, one row per subject per event order) -> long (Andersen-Gill
#' counting process, one row per (start, stop] interval).
#'
#' Rows are read in event-order sequence: each row carrying event = 1 closes an
#' interval at its time, and the subject's largest recorded time closes the
#' final open interval only when it lies strictly beyond the last event. That
#' last condition is the whole of C-1d: an unconditional trailing interval is
#' the extra follow-up ?bladder warns about.
re_wide_to_long <- function(d, id, time, event, enum = NULL, keep = character(0)) {
  d <- d[order(as.character(d[[id]]), if (is.null(enum)) d[[time]] else d[[enum]]), , drop = FALSE]
  before <- re_total_followup_wide(d, id, time)
  sp <- split(seq_len(nrow(d)), as.character(d[[id]]))
  out <- vector("list", length(sp))
  for (k in seq_along(sp)) {
    idx <- sp[[k]]
    tt <- as.numeric(d[[time]][idx]); ee <- as.numeric(d[[event]][idx])
    o <- order(tt, -ee)
    tt <- tt[o]; ee <- ee[o]
    ev <- tt[ee == 1]
    fin <- max(tt)
    starts <- c(0, ev); n_ev <- length(ev)
    st <- numeric(0); sp2 <- numeric(0); ev2 <- numeric(0)
    if (n_ev) {
      st <- starts[seq_len(n_ev)]; sp2 <- ev; ev2 <- rep(1, n_ev)
    }
    last <- if (n_ev) max(ev) else 0
    if (fin > last) { st <- c(st, last); sp2 <- c(sp2, fin); ev2 <- c(ev2, 0) }
    if (!length(st)) next
    row1 <- idx[o][1]
    base <- d[rep(row1, length(st)), keep, drop = FALSE]
    out[[k]] <- cbind(data.frame(.id = d[[id]][row1], start = st, stop = sp2,
                                 event = ev2, enum = seq_along(st),
                                 stringsAsFactors = FALSE),
                      base)
  }
  lg <- do.call(rbind, out)
  if (is.null(lg) || !nrow(lg)) {
    .re_stop("MS_EMPTY_DATA", "the wide-to-long reshape produced no intervals.")
  }
  names(lg)[names(lg) == ".id"] <- id
  rownames(lg) <- NULL
  re_assert_followup(before, re_total_followup_long(lg), "the wide-to-long reshape")
  lg
}

#' Long (Andersen-Gill) -> wide (WLW). One row per subject per event order
#' 1..K: time is the k-th event time when it occurred and the end of follow-up
#' otherwise, with event 1 or 0 to match.
#'
#' `invariance` decides WHICH assertion this reshape has to satisfy, because the
#' two things this function is used for are not the same operation:
#'
#'   "strict"          -- the reshape is a lossless re-expression of the same
#'                        follow-up (the wide <-> long round trip). Total
#'                        follow-up must be identical in both directions. This
#'                        is PACK C-1d as written.
#'   "non-increasing"  -- the reshape builds the Wei-Lin-Weissfeld by-order
#'                        table, which is a REPLICATION of each subject across K
#'                        marginal models, not a re-expression of their
#'                        follow-up. A subject who reached the K-th event and was
#'                        then followed further contributes nothing past that
#'                        event, because there is no (K+1)-th marginal model to
#'                        contribute it to; that shortfall is correct WLW, not
#'                        the ?bladder mistake. What must still be impossible is
#'                        follow-up being ADDED, which is the direction that
#'                        creates immortal time, so the assertion keeps that half
#'                        and reports the shortfall as a typed warning instead of
#'                        refusing the table.
#'
#' Before this split, --wlw at its default K was refused by the module's own
#' invariant on any cohort where somebody reached K events and stayed in
#' follow-up, i.e. on almost every real cohort; bladder passed only because no
#' subject there has follow-up beyond their 4th recurrence.
re_long_to_wide <- function(d, id, start, stop, event, k_max = NULL, keep = character(0),
                            invariance = c("strict", "non-increasing")) {
  invariance <- match.arg(invariance)
  before <- re_total_followup_long(d, start, stop)
  sp <- split(seq_len(nrow(d)), as.character(d[[id]]))
  n_ev <- vapply(sp, function(i) sum(as.numeric(d[[event]][i]) == 1), numeric(1))
  K <- k_max %||% max(1, max(n_ev))
  K <- max(1L, as.integer(K))
  out <- vector("list", length(sp))
  for (j in seq_along(sp)) {
    idx <- sp[[j]]
    o <- order(as.numeric(d[[stop]][idx]))
    idx <- idx[o]
    tt <- as.numeric(d[[stop]][idx]); ee <- as.numeric(d[[event]][idx])
    ev <- tt[ee == 1]
    fin <- max(tt)
    times <- numeric(K); evs <- numeric(K)
    for (k in seq_len(K)) {
      if (k <= length(ev)) { times[k] <- ev[k]; evs[k] <- 1 } else { times[k] <- fin; evs[k] <- 0 }
    }
    base <- d[rep(idx[1], K), keep, drop = FALSE]
    out[[j]] <- cbind(data.frame(.id = d[[id]][idx[1]], enum = seq_len(K),
                                 time = times, event = evs, stringsAsFactors = FALSE),
                      base)
  }
  w <- do.call(rbind, out)
  names(w)[names(w) == ".id"] <- id
  rownames(w) <- NULL
  after <- re_total_followup_wide(w, id, "time")
  # Subjects whose observation continues past their K-th event: the wide table
  # cannot carry that tail, and the amount it cannot carry is reported rather
  # than silently dropped.
  n_beyond <- sum(vapply(seq_along(sp), function(j) {
    idx <- sp[[j]]
    tt <- sort(as.numeric(d[[stop]][idx]))
    ee <- as.numeric(d[[event]][idx])[order(as.numeric(d[[stop]][idx]))]
    ev <- tt[ee == 1]
    length(ev) >= K && max(tt) > ev[K]
  }, logical(1)))
  n_trunc <- sum(n_ev > K)
  if (identical(invariance, "strict")) {
    # A truncated K loses the tail of a subject's follow-up, so the strict
    # invariance is asserted only when K covers every observed event order.
    if (n_trunc == 0) {
      re_assert_followup(before, after, "the long-to-wide reshape")
    }
  } else {
    # Only the immortal-time direction is refused here.
    if (!is.finite(before) || !is.finite(after) ||
        after > before + RE_FU_TOL * max(1, abs(before))) {
      .re_stop("MS_FOLLOWUP_NOT_INVARIANT", sprintf(paste0(
        "the by-event-order (Wei-Lin-Weissfeld) reshape ADDED follow-up, from %.10g to %.10g. ?bladder ",
        "records this as a common programming mistake that adds immortal time and shrinks the fitted ",
        "coefficients towards zero, so the reshape is refused rather than reported."), before, after))
    }
    if (before - after > RE_FU_TOL * max(1, abs(before))) {
      .re_warn("MS_WLW_FOLLOWUP_TRUNCATED", sprintf(paste0(
        "the by-event-order (Wei-Lin-Weissfeld) table follows each participant only as far as their event ",
        "order %d, so %d participant(s) with observation continuing past that event contribute %.10g of ",
        "%.10g time unit(s) less than the counting-process table. This is how a Wei-Lin-Weissfeld table is ",
        "built (there is no order-%d marginal model to carry the remainder) and it does not affect any other ",
        "table; raise --wlw-orders to carry more of it."),
        K, n_beyond, before - after, before, K + 1L))
    }
  }
  attr(w, "k_max") <- K
  attr(w, "n_truncated") <- as.integer(n_trunc)
  attr(w, "n_beyond_k") <- as.integer(n_beyond)
  attr(w, "followup_before") <- before
  attr(w, "followup_after") <- after
  w
}

#' One row per subject: event count, follow-up time, and the first value of
#' every covariate. The response and offset of the negative binomial model.
re_subject_frame <- function(d, id, start, stop, event, keep = character(0)) {
  sp <- split(seq_len(nrow(d)), as.character(d[[id]]))
  rows <- lapply(sp, function(idx) {
    base <- d[idx[1], keep, drop = FALSE]
    cbind(data.frame(.id = d[[id]][idx[1]],
                     n_events = sum(as.numeric(d[[event]][idx]) == 1),
                     followup = sum(as.numeric(d[[stop]][idx]) - as.numeric(d[[start]][idx])),
                     stringsAsFactors = FALSE),
          base)
  })
  s <- do.call(rbind, rows)
  names(s)[names(s) == ".id"] <- id
  rownames(s) <- NULL
  re_assert_followup(re_total_followup_long(d, start, stop), sum(s$followup),
                     "the per-subject aggregation")
  s
}

#' PACK W-8: the three numbers the event account needs, plus the distribution
#' behind F-8.
re_event_account <- function(subj, group = NULL) {
  n <- nrow(subj)
  ge1 <- sum(subj$n_events >= 1)
  ge2 <- sum(subj$n_events >= 2)
  tot <- sum(subj$n_events)
  dist <- table(pmin(subj$n_events, 4))
  list(n_subjects = n, n_with_any = ge1, n_with_recurrence = ge2, n_events = tot,
       pct_any = 100 * ge1 / n, pct_recurrence = 100 * ge2 / n,
       max_events = max(subj$n_events),
       distribution = data.frame(n_events = names(dist),
                                 n_subjects = as.integer(dist),
                                 stringsAsFactors = FALSE))
}

# ============================================================== estimators ====

#' Normalise a coxph()/glm() fit into one tidy frame at the requested alpha.
#' Robust standard errors are used whenever the fit carries them, because every
#' marginal recurrent-event model in the PACK is fitted with cluster(id).
re_tidy_fit <- function(fit, alpha = 0.05, effect_type = "HR", analysis_id = "fit",
                        terms = NULL, robust = TRUE) {
  co <- stats::coef(fit)
  if (is.null(co) || !length(co)) {
    .re_stop("MS_ENGINE_OUTPUT", "the model carried no coefficients; it did not converge.")
  }
  # vcov.coxph() returns the ROBUST matrix once cluster() is in play, so a
  # model-based standard error has to be read from $naive.var by name
  V <- if (isTRUE(robust) && !is.null(fit$var)) as.matrix(fit$var)
  else if (!isTRUE(robust) && !is.null(fit$naive.var)) as.matrix(fit$naive.var)
  else as.matrix(stats::vcov(fit))
  se <- sqrt(diag(V))
  if (length(se) != length(co)) se <- sqrt(diag(as.matrix(stats::vcov(fit))))
  z <- re_z(alpha)
  keep <- if (is.null(terms)) seq_along(co) else which(names(co) %in% terms)
  if (!length(keep)) {
    .re_stop("MS_ENGINE_OUTPUT",
             sprintf("none of the requested terms (%s) is in the fitted model.",
                     paste(terms, collapse = ", ")))
  }
  data.frame(term = names(co)[keep], analysis_id = analysis_id, effect_type = effect_type,
             coef = as.numeric(co[keep]), se = as.numeric(se[keep]),
             estimate = exp(as.numeric(co[keep])),
             ci_low = exp(as.numeric(co[keep]) - z * as.numeric(se[keep])),
             ci_high = exp(as.numeric(co[keep]) + z * as.numeric(se[keep])),
             p_value = 2 * stats::pnorm(-abs(as.numeric(co[keep]) / as.numeric(se[keep]))),
             n_unweighted = .re_int(fit$n %||% stats::nobs(fit)),
             n_events = .re_int(fit$nevent),
             stringsAsFactors = FALSE, row.names = NULL)
}

.re_rhs <- function(group, covariates) {
  paste(c(group, covariates), collapse = " + ")
}

#' Andersen-Gill / Lin-Wei-Yang-Ying.
#'
#' The two share an estimating equation; they differ in what the coefficient is
#' taken to MEAN (AG models the intensity of the counting process, LWYY the
#' marginal rate) and therefore in what the estimate is CALLED -- PACK V-3 puts
#' AG under hazard ratio and LWYY under rate ratio. AG additionally offers the
#' time-varying cumulative prior-event count covariate that PMID 37552480 fits
#' by name; LWYY never carries it, because conditioning on the past is exactly
#' the intensity interpretation the marginal model declines to make.
re_fit_ag <- function(d, id, start, stop, event, group, covariates = character(0),
                      alpha = 0.05, prior_event_covariate = FALSE, analysis_id = "ag",
                      effect_type = "HR") {
  re_require("survival")
  dd <- d
  rhs <- .re_rhs(group, covariates)
  if (isTRUE(prior_event_covariate)) {
    dd$.prior_events <- re_prior_event_count(dd, id, start, event)
    rhs <- paste(rhs, "+ .prior_events")
  }
  # coxph() evaluates `cluster` inside `data` first, so the identifier has to be
  # a COLUMN of the frame it is given; passing d[[id]] from the calling frame
  # makes it re-index the data by its own contents.
  dd$.cluster_id <- as.character(dd[[id]])
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s, %s) ~ %s", start, stop, event, rhs))
  fit <- survival::coxph(f, data = dd, cluster = .cluster_id, ties = "breslow", model = TRUE)
  list(fit = fit, tidy = re_tidy_fit(fit, alpha, effect_type, analysis_id),
       prior_event_covariate = isTRUE(prior_event_covariate))
}

re_fit_lwyy <- function(d, id, start, stop, event, group, covariates = character(0),
                        alpha = 0.05, analysis_id = "lwyy") {
  out <- re_fit_ag(d, id, start, stop, event, group, covariates, alpha,
                   prior_event_covariate = FALSE, analysis_id = analysis_id,
                   effect_type = "RR")
  out
}

#' The time-varying cumulative count of a subject's own previous events, aligned
#' to the interval that STARTS after them (PMID 37552480 fits exactly this).
re_prior_event_count <- function(d, id, start, event) {
  out <- numeric(nrow(d))
  sp <- split(seq_len(nrow(d)), as.character(d[[id]]))
  for (idx in sp) {
    o <- idx[order(as.numeric(d[[start]][idx]))]
    ev <- as.numeric(d[[event]][o])
    out[o] <- c(0, cumsum(ev)[-length(ev)])
  }
  out
}

#' Prentice-Williams-Peterson, on either time scale.
#'
#' `timescale = "total"` keeps the clock at time since study entry;
#' `"gap"` restarts it at each event. PACK C-1c pins the pair: on bladder2
#' stratum 2 the same data gives rx = -0.424214 on total time and -0.259112 on
#' gap time, so an engine that returns one number for both has the time scales
#' crossed.
#'
#' Two things come back. The stratified fit shares one coefficient across event
#' orders; `per_stratum` additionally refits each event order on its own, which
#' is the parameterisation the C-1c anchor is stated in.
re_fit_pwp <- function(d, id, start, stop, event, group, covariates = character(0),
                       alpha = 0.05, timescale = c("total", "gap"),
                       enum = "enum", per_stratum = TRUE, analysis_id = NULL,
                       stratum_entry = c("prior-event", "study-entry")) {
  re_require("survival")
  timescale <- match.arg(timescale)
  stratum_entry <- match.arg(stratum_entry)
  analysis_id <- analysis_id %||% sprintf("pwp_%s", timescale)
  rhs <- .re_rhs(group, covariates)
  dd <- d
  if (!enum %in% names(dd)) dd[[enum]] <- re_event_order(dd, id, start)
  surv <- if (identical(timescale, "total")) {
    sprintf("survival::Surv(%s, %s, %s)", start, stop, event)
  } else {
    dd$.gap <- as.numeric(dd[[stop]]) - as.numeric(dd[[start]])
    sprintf("survival::Surv(.gap, %s)", event)
  }
  dd$.cluster_id <- as.character(dd[[id]])
  f <- stats::as.formula(sprintf("%s ~ %s + strata(%s)", surv, rhs, enum))
  fit <- survival::coxph(f, data = dd, cluster = .cluster_id, ties = "breslow")
  strata_rows <- NULL
  if (isTRUE(per_stratum)) {
    ks <- sort(unique(as.numeric(dd[[enum]])))
    # On the total-time scale the two entry conventions are genuinely different
    # models, not a coding detail:
    #   "prior-event"  -- delayed entry at the previous event, so a subject is at
    #                     risk for their k-th event only after their (k-1)-th.
    #                     This is the Prentice-Williams-Peterson total-time model
    #                     as specified in the method papers, and it is what the
    #                     pooled stratified fit above uses, so it is the default.
    #   "study-entry"  -- every subject in the stratum enters at time zero. This
    #                     is the parameterisation of survival's own regression
    #                     test (tests/bladder.R, "Prentice fits"), which is where
    #                     the module's published C-1c anchor numbers are stated,
    #                     and the smoke test pins them through this branch.
    surv_k <- if (identical(timescale, "total") && identical(stratum_entry, "study-entry")) {
      sprintf("survival::Surv(%s, %s)", stop, event)
    } else surv
    f2 <- stats::as.formula(sprintf("%s ~ %s", surv_k, rhs))
    for (k in ks) {
      sub <- dd[as.numeric(dd[[enum]]) == k, , drop = FALSE]
      if (sum(as.numeric(sub[[event]]) == 1) < 2) next
      fk <- try(survival::coxph(f2, data = sub, ties = "breslow"), silent = TRUE)
      if (inherits(fk, "try-error")) next
      tk <- re_tidy_fit(fk, alpha, if (identical(timescale, "total")) "HR" else "HR",
                        sprintf("%s_k%g", analysis_id, k), robust = FALSE)
      tk$stratum <- k
      tk$timescale <- timescale
      strata_rows <- rbind(strata_rows, tk)
    }
  }
  list(fit = fit, timescale = timescale, stratum_entry = stratum_entry,
       tidy = re_tidy_fit(fit, alpha, "HR", analysis_id),
       strata = strata_rows)
}

#' Event order (1, 2, 3, ...) within each subject, on the long table.
re_event_order <- function(d, id, start) {
  out <- integer(nrow(d))
  sp <- split(seq_len(nrow(d)), as.character(d[[id]]))
  for (idx in sp) {
    o <- idx[order(as.numeric(d[[start]][idx]))]
    out[o] <- seq_along(o)
  }
  out
}

#' Wei-Lin-Weissfeld: one marginal model per event order, fitted jointly by
#' interacting every covariate with strata(order) and then contrasting back to
#' the order-specific coefficients (Wei, Lin and Weissfeld, JASA 1989, eqn 3.2 --
#' the contrast Therneau's tests/bladder.R performs, which PACK C-1b pins).
#'
#' The consistency test in T-6 is the Wald test of the K order-specific
#' coefficients being equal, on K-1 degrees of freedom.
re_fit_wlw <- function(w, id, time, event, group, covariates = character(0),
                       enum = "enum", alpha = 0.05, analysis_id = "wlw",
                       group_term = NULL) {
  re_require("survival")
  rhs <- .re_rhs(group, covariates)
  # An event order in which nobody had an event carries no information, and a
  # Cox model containing such a stratum returns NA for EVERY coefficient in the
  # fit -- one degenerate order otherwise takes the whole of T-6, the
  # consistency test and the effect table down with it. The empty orders are
  # dropped from the fit and printed as NA rows of their own; every other order
  # is estimated normally.
  all_orders <- sort(unique(as.numeric(w[[enum]])))
  ev_by_order <- tapply(as.numeric(w[[event]]), as.numeric(w[[enum]]), sum)
  empty_orders <- as.numeric(names(ev_by_order))[!is.finite(ev_by_order) | ev_by_order == 0]
  if (length(empty_orders)) {
    if (length(setdiff(all_orders, empty_orders)) < 1) {
      .re_stop("MS_ENGINE_OUTPUT", paste0(
        "no event order carried any event, so no Wei-Lin-Weissfeld model can be fitted. Lower ",
        "--wlw-orders, or drop --wlw."))
    }
    .re_warn("MS_EMPTY_EVENT_ORDER", sprintf(paste0(
      "event order(s) %s carried no events and were dropped from the Wei-Lin-Weissfeld fit; %d order(s) ",
      "were fitted. The dropped orders are printed as NA rows rather than being allowed to turn every ",
      "order's estimate into NA."),
      paste(sprintf("%g", empty_orders), collapse = ", "),
      length(setdiff(all_orders, empty_orders))))
    w <- w[!(as.numeric(w[[enum]]) %in% empty_orders), , drop = FALSE]
  }
  fitted_orders <- sort(unique(as.numeric(w[[enum]])))
  w$.cluster_id <- as.character(w[[id]])
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ (%s) * strata(%s)",
                                 time, event, rhs, enum))
  fit <- survival::coxph(f, data = w, cluster = .cluster_id, ties = "breslow")
  nm <- names(stats::coef(fit))
  # A factor exposure contributes one coefficient per non-reference level
  # ("armthiotepa"); a numeric one contributes the bare column name ("rx", which
  # is what the C-1b anchor is stated on). The order-specific contrast is built
  # for ONE of them, and with more than two levels the caller is told which.
  if (is.null(group_term)) {
    cand <- nm[!grepl(":", nm, fixed = TRUE) & startsWith(nm, group)]
    if (length(cand) > 1) {
      .re_warn("MS_INVALID_PARAMETER", sprintf(paste0(
        "the Wei-Lin-Weissfeld by-order table is built for the '%s' contrast only; %s has more than two ",
        "levels and the remaining contrasts do not appear in it."), cand[1], group))
    }
    group_term <- cand[1]
  }
  main <- which(nm == group_term)
  if (!length(main)) {
    .re_stop("MS_ENGINE_OUTPUT",
             sprintf("the WLW fit has no main effect for '%s'; is it constant within an event order?", group))
  }
  inter <- grep(sprintf("^%s:strata\\(%s\\)", .re_esc(group_term), .re_esc(enum)), nm)
  idx <- c(main, inter)
  K <- length(idx)
  cmat <- diag(K); cmat[1, ] <- 1
  beta <- drop(stats::coef(fit)[idx] %*% cmat)
  V <- t(cmat) %*% as.matrix(fit$var)[idx, idx, drop = FALSE] %*% cmat
  se <- sqrt(diag(V))
  z <- re_z(alpha)
  # The main effect belongs to the FIRST stratum actually fitted, which is not
  # necessarily order 1 once an empty order has been dropped.
  orders <- c(fitted_orders[1], as.numeric(sub(".*=", "", nm[inter])))
  rows <- data.frame(
    term = sprintf("order%g", orders), analysis_id = analysis_id, effect_type = "HR",
    order = orders, coef = beta, se = se, estimate = exp(beta),
    ci_low = exp(beta - z * se), ci_high = exp(beta + z * se),
    p_value = 2 * stats::pnorm(-abs(beta / se)),
    n_unweighted = .re_int(fit$n), n_events = .re_int(fit$nevent),
    fitted = TRUE,
    stringsAsFactors = FALSE, row.names = NULL)
  cons <- re_consistency_test(beta, V)
  if (length(empty_orders)) {
    na_rows <- data.frame(
      term = sprintf("order%g", empty_orders), analysis_id = analysis_id, effect_type = "HR",
      order = empty_orders, coef = NA_real_, se = NA_real_, estimate = NA_real_,
      ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
      n_unweighted = .re_int(fit$n), n_events = 0L, fitted = FALSE,
      stringsAsFactors = FALSE, row.names = NULL)
    rows <- rbind(rows, na_rows)
    rows <- rows[order(rows$order), , drop = FALSE]
    rownames(rows) <- NULL
  }
  list(fit = fit, rows = rows, coef_by_order = beta, vcov_by_order = V,
       consistency = cons, k = K, group_term = group_term,
       orders_fitted = orders, orders_empty = empty_orders)
}

.re_esc <- function(x) gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", x)

#' T-6's `Test for consistency` row: H0 that every order-specific coefficient is
#' the same, as a Wald chi-square on K-1 df.
re_consistency_test <- function(beta, V) {
  K <- length(beta)
  if (K < 2) return(list(statistic = NA_real_, df = 0L, p_value = NA_real_))
  C <- cbind(rep(-1, K - 1), diag(K - 1))
  d <- drop(C %*% beta)
  W <- C %*% V %*% t(C)
  st <- tryCatch(drop(t(d) %*% solve(W) %*% d), error = function(e) NA_real_)
  list(statistic = st, df = as.integer(K - 1),
       p_value = if (is.finite(st)) stats::pchisq(st, K - 1, lower.tail = FALSE) else NA_real_)
}

#' Negative binomial annualised rate. PACK W-6 names three things that must
#' appear together: the response is the total number of events over the period,
#' the log of the observation time is an offset, and the overdispersion
#' parameter is reported as the reason for choosing this model over Poisson.
re_fit_negbin <- function(subj, group, covariates = character(0), alpha = 0.05,
                          followup = "followup", response = "n_events",
                          analysis_id = "negbin") {
  re_require("MASS")
  if (any(!is.finite(subj[[followup]])) || any(subj[[followup]] <= 0)) {
    .re_stop("MS_INVALID_PARAMETER",
             "negative binomial regression needs a strictly positive follow-up time for every subject.")
  }
  rhs <- .re_rhs(group, covariates)
  f <- stats::as.formula(sprintf("%s ~ %s + offset(log(%s))", response, rhs, followup))
  fit <- suppressWarnings(MASS::glm.nb(f, data = subj))
  fp <- stats::as.formula(sprintf("%s ~ %s + offset(log(%s))", response, rhs, followup))
  pois <- stats::glm(fp, family = stats::poisson, data = subj)
  lr <- 2 * (as.numeric(stats::logLik(fit)) - as.numeric(stats::logLik(pois)))
  tidy <- re_tidy_fit(fit, alpha, "RR", analysis_id, robust = FALSE)
  tidy$n_unweighted <- nrow(subj)
  tidy$n_events <- sum(subj[[response]])
  list(fit = fit, poisson = pois, tidy = tidy,
       theta = as.numeric(fit$theta), se_theta = as.numeric(fit$SE.theta),
       # MASS parameterises Var = mu + mu^2/theta, so the overdispersion
       # parameter W-6 asks to be shown as non-negative is 1/theta
       overdispersion = 1 / as.numeric(fit$theta),
       lr_vs_poisson = lr,
       p_lr = stats::pchisq(max(lr, 0), 1, lower.tail = FALSE))
}

#' Adjusted (model-based) event rate per unit time for each level of the group,
#' with every covariate held at its observed distribution (marginal
#' standardisation). This is the "Adjusted rate" row of T-5 and the "Events per
#' 100 py (adjusted)" column of T-1.
#' `time_unit_years` is how many input time units make a year (365.25 for days),
#' so the predicted count for ONE input time unit is multiplied by it to reach a
#' rate per person-year -- dividing here was a real bug that shrank every
#' adjusted rate by a factor of 365.
#' The interval comes from the delta method on the same standardisation, NOT
#' from the crude Poisson interval for the observed counts: pairing a
#' model-based point estimate with a design-based interval produced a bar whose
#' printed interval did not contain its own point estimate.
re_adjusted_rates <- function(nb, subj, group, per = 100, time_unit_years = 1,
                              followup = "followup", alpha = 0.05) {
  lv <- levels(factor(subj[[group]]))
  out <- data.frame(level = lv, adjusted_rate = NA_real_, se = NA_real_,
                    ci_low = NA_real_, ci_high = NA_real_, stringsAsFactors = FALSE)
  V <- try(as.matrix(stats::vcov(nb$fit)), silent = TRUE)
  z <- re_z(alpha)
  for (i in seq_along(lv)) {
    nd <- subj
    nd[[group]] <- factor(lv[i], levels = lv)
    nd[[followup]] <- 1
    mu <- try(stats::predict(nb$fit, newdata = nd, type = "response"), silent = TRUE)
    if (inherits(mu, "try-error")) next
    k <- per * time_unit_years
    out$adjusted_rate[i] <- k * mean(mu)
    X <- try(stats::model.matrix(stats::delete.response(stats::terms(nb$fit)), data = nd),
             silent = TRUE)
    if (inherits(X, "try-error") || inherits(V, "try-error") ||
        ncol(X) != nrow(V) || !length(mu)) next
    # d(mean mu)/d(beta) = mean_i(mu_i * x_i); the rate is a positive quantity so
    # the interval is built on the log scale
    g <- as.numeric(crossprod(X, mu)) / length(mu)
    se <- sqrt(as.numeric(t(g) %*% V %*% g))
    m <- mean(mu)
    if (!is.finite(se) || m <= 0) next
    out$se[i] <- k * se
    out$ci_low[i] <- k * m * exp(-z * se / m)
    out$ci_high[i] <- k * m * exp(z * se / m)
  }
  out
}

#' The joint frailty model (frailtypack). PACK T-4: the table needs the frailty
#' variance and the association parameter as two named rows, and the covariate
#' effects in two blocks (recurrent event, terminal event).
#'
#' frailtypack stores the frailty variance as the square of its parameter, so
#' its standard error comes back through the delta method; the association
#' parameter alpha and every regression coefficient are on their own scale. The
#' ordering of varH is (sqrt-theta, alpha, recurrent betas, terminal betas).
re_fit_joint <- function(d, id, start, stop, event, death, group,
                         covariates = character(0), terminal_covariates = NULL,
                         alpha = 0.05, hazard = "Weibull", analysis_id = "joint_frailty") {
  re_require("frailtypack")
  # attached, not just namespaced: frailtyPenal() resolves cluster() and
  # terminal() out of the search path while building its model frame
  suppressWarnings(suppressPackageStartupMessages(
    library("frailtypack", character.only = TRUE)))
  terminal_covariates <- terminal_covariates %||% c(group, covariates)
  rhs <- .re_rhs(group, covariates)
  f <- stats::as.formula(sprintf(
    "survival::Surv(%s, %s, %s) ~ cluster(%s) + %s + terminal(%s)",
    start, stop, event, id, rhs, death))
  ft <- stats::as.formula(sprintf("~ %s", paste(terminal_covariates, collapse = " + ")))
  fit <- frailtypack::frailtyPenal(f, formula.terminalEvent = ft, data = d,
                                   recurrentAG = TRUE, hazard = hazard)
  # frailtypack's own ?frailtyPenal documents istop as "1 if convergence is
  # reached, 2 if convergence is not reached, 3 if the hessian matrix is not
  # positive definite, 4 if a numerical problem has occurred in the likelihood
  # calculation". Anything but 1 means the numbers below are wherever the
  # optimiser stopped -- on the blind-audit data (audit-0902 F-1) istop = 4
  # left every coefficient at its starting value, so all six covariates came
  # back as HR 1.65 (1.65-1.65) with P < 0.001 and the frailty variance and
  # association parameter sat exactly on their 0.25 / 1.00 initial values.
  # The flag is carried OUT of this function, not merely warned about: the
  # table, the drafts and the QC ledger all have to know.
  istop <- if (is.null(fit$istop)) NA_integer_ else as.integer(fit$istop)[1]
  converged <- is.na(istop) || identical(istop, 1L)
  if (!converged) {
    .re_warn("MS_MODEL_NONCONVERGED",
             sprintf(paste0("the %s did not converge: frailtypack returned istop = %d (%s). Its estimates are ",
                            "the optimiser's stopping point, not a fitted result, and are withheld from the ",
                            "tables and the drafts."),
                     re_model_name("joint-frailty"), istop, .re_istop_meaning(istop)))
  }
  V <- as.matrix(fit$varH)
  co <- as.numeric(fit$coef)
  nm <- names(fit$coef)
  n_rec <- as.integer(fit$nvarRec); n_end <- as.integer(fit$nvarEnd)
  z <- re_z(alpha)
  se_beta <- sqrt(diag(V))[seq.int(3, 2 + n_rec + n_end)]
  block <- c(rep("recurrent", n_rec), rep("terminal", n_end))
  rows <- data.frame(
    term = nm, block = block, analysis_id = analysis_id, effect_type = "HR",
    coef = co, se = se_beta, estimate = exp(co),
    ci_low = exp(co - z * se_beta), ci_high = exp(co + z * se_beta),
    p_value = 2 * stats::pnorm(-abs(co / se_beta)),
    stringsAsFactors = FALSE, row.names = NULL)
  theta <- as.numeric(fit$theta)
  # delta method on theta = b^2
  se_theta <- 2 * sqrt(max(theta, 0)) * sqrt(V[1, 1])
  a <- as.numeric(fit$alpha)
  se_alpha <- sqrt(V[2, 2])
  # The null hypothesis of each parameter row, carried WITH the row so that the
  # test, the footnote and the sentence in the Results all read it from the same
  # place instead of each assuming its own threshold.
  #
  # frailtypack writes the terminal hazard as lambda_i(t) = u_i^alpha *
  # lambda_0(t) * exp(X gamma), so alpha = 0 -- not 1 -- is the value at which
  # the terminal process does not depend on the frailty, and `alpha_p.value` is
  # the Wald test against 0 (verified against a hand-computed Wald statistic on
  # the package's own readmission data: 5.338884e-13 versus the shipped
  # 5.339063e-13). theta is a variance, whose null is likewise 0.
  params <- data.frame(
    parameter = c("frailty_variance", "association"),
    label = c("Patient-to-patient heterogeneity, estimate",
              "Parameter indicating association between recurrent events and death, estimate"),
    estimate = c(theta, a),
    se = c(se_theta, se_alpha),
    ci_low = c(theta - z * se_theta, a - z * se_alpha),
    ci_high = c(theta + z * se_theta, a + z * se_alpha),
    p_value = c(as.numeric(fit$theta_p.value %||% NA_real_),
                as.numeric(fit$alpha_p.value %||% NA_real_)),
    null_value = c(0, 0),
    stringsAsFactors = FALSE)
  list(fit = fit, rows = rows, parameters = params, hazard = hazard,
       converged = converged, istop = istop,
       n_recurrent = .re_int(fit$n.events), n_terminal = .re_int(fit$n.deaths),
       n_subjects = .re_int(fit$groups))
}

#' frailtypack's own wording for each istop value (?frailtyPenal, "Convergence
#' indicator"), so the typed warning quotes the package rather than paraphrasing
#' it.
.re_istop_meaning <- function(istop) {
  switch(as.character(istop),
         "2" = "convergence is not reached",
         "3" = "the hessian matrix is not positive definite",
         "4" = "a numerical problem has occurred in the likelihood calculation",
         "an undocumented convergence code")
}

#' Time to FIRST event: an ordinary Cox model on the interval that ends at each
#' subject's first event, or at the end of follow-up when there was none. This
#' is the upper block of T-1 and the left panel of F-1.
re_fit_first <- function(d, id, start, stop, event, group, covariates = character(0),
                         alpha = 0.05, analysis_id = "first") {
  re_require("survival")
  fe <- re_first_event_frame(d, id, start, stop, event,
                             keep = unique(c(group, covariates)))
  rhs <- .re_rhs(group, covariates)
  f <- stats::as.formula(sprintf("survival::Surv(time, event) ~ %s", rhs))
  fit <- survival::coxph(f, data = fe, ties = "breslow")
  ph <- try(survival::cox.zph(fit), silent = TRUE)
  list(fit = fit, data = fe,
       tidy = re_tidy_fit(fit, alpha, "HR", analysis_id, robust = FALSE),
       ph = if (inherits(ph, "try-error")) NULL else ph)
}

re_first_event_frame <- function(d, id, start, stop, event, keep = character(0)) {
  sp <- split(seq_len(nrow(d)), as.character(d[[id]]))
  rows <- lapply(sp, function(idx) {
    o <- idx[order(as.numeric(d[[stop]][idx]))]
    tt <- as.numeric(d[[stop]][o]); ee <- as.numeric(d[[event]][o])
    hit <- which(ee == 1)
    t1 <- if (length(hit)) tt[hit[1]] else max(tt)
    e1 <- if (length(hit)) 1 else 0
    cbind(data.frame(.id = d[[id]][o[1]], time = t1, event = e1, stringsAsFactors = FALSE),
          d[o[1], keep, drop = FALSE])
  })
  fe <- do.call(rbind, rows)
  names(fe)[names(fe) == ".id"] <- id
  rownames(fe) <- NULL
  fe
}

# =========================================================== MCF / Ghosh-Lin ==

#' Nelson-Aalen mean cumulative function with the Lawless-Nadeau robust
#' variance. PACK F-3: the figure legend has to name the estimator, so the
#' estimator is named here and carried through to the legend.
#'
#' Deliberately implemented in closed form rather than delegated: the smoke test
#' cross-checks it against reda::mcf() and survival::survfit()$cumhaz, and three
#' independent implementations agreeing is the anchor PACK C-3 asks for in place
#' of a printed standard answer.
re_mcf <- function(start, stop, event, id, alpha = 0.05) {
  start <- as.numeric(start); stop <- as.numeric(stop); event <- as.numeric(event)
  ids <- as.character(id)
  ts <- sort(unique(stop[event == 1]))
  if (!length(ts)) {
    return(data.frame(time = numeric(0), n_risk = numeric(0), n_event = numeric(0),
                      mcf = numeric(0), se = numeric(0), ci_low = numeric(0),
                      ci_high = numeric(0)))
  }
  d <- vapply(ts, function(t) sum(event == 1 & stop == t), numeric(1))
  y <- vapply(ts, function(t) sum(start < t & stop >= t), numeric(1))
  inc <- d / y
  mcf <- cumsum(inc)
  # Lawless-Nadeau: the subject-level influence of each event time, summed.
  u <- unique(ids)
  contrib <- matrix(0, nrow = length(u), ncol = length(ts))
  for (j in seq_along(ts)) {
    t <- ts[j]
    at_risk <- start < t & stop >= t
    ev <- event == 1 & stop == t
    # a subject can hold more than one row; aggregate to the subject
    ar <- tapply(as.numeric(at_risk), ids, max)[u]
    ee <- tapply(as.numeric(ev), ids, sum)[u]
    ar[is.na(ar)] <- 0; ee[is.na(ee)] <- 0
    contrib[, j] <- (ar / y[j]) * (ee - inc[j] * ar)
  }
  cum <- t(apply(contrib, 1, cumsum))
  if (length(ts) == 1) cum <- matrix(contrib[, 1], ncol = 1)
  v <- colSums(cum^2)
  se <- sqrt(v)
  z <- re_z(alpha)
  lo <- rep(NA_real_, length(ts)); hi <- lo
  ok <- mcf > 0 & is.finite(se)
  lo[ok] <- mcf[ok] * exp(-z * se[ok] / mcf[ok])
  hi[ok] <- mcf[ok] * exp(z * se[ok] / mcf[ok])
  data.frame(time = ts, n_risk = y, n_event = d, mcf = mcf, se = se,
             ci_low = lo, ci_high = hi, stringsAsFactors = FALSE)
}

#' Ghosh-Lin cumulative mean function in the presence of a terminal event.
#'
#' PACK F-4 / V-6: when death removes a subject from ever having another event,
#' the naive Nelson-Aalen MCF answers a question nobody asked, because it
#' conditions on remaining alive. The Ghosh-Lin estimator weights each
#' increment by the probability of still being alive:
#'   mu(t) = sum_{s <= t} S(s-) * dN(s) / Y(s)
#' with S the Kaplan-Meier estimator of the terminal event.
#' The interval comes from a subject-level bootstrap; the analytic variance of
#' this estimator is not implemented here and the figure says so.
re_ghosh_lin <- function(start, stop, event, death, id, alpha = 0.05, boot = 0,
                         seed = 20260828) {
  gl <- .re_ghosh_lin_point(start, stop, event, death, id)
  if (boot > 0 && nrow(gl)) {
    set.seed(seed)
    u <- unique(as.character(id))
    grid <- gl$time
    B <- matrix(NA_real_, nrow = boot, ncol = length(grid))
    for (b in seq_len(boot)) {
      pick <- sample(u, length(u), replace = TRUE)
      idx <- unlist(lapply(seq_along(pick), function(k) which(as.character(id) == pick[k])))
      nid <- unlist(lapply(seq_along(pick),
                           function(k) rep(sprintf("b%d", k), sum(as.character(id) == pick[k]))))
      gb <- try(.re_ghosh_lin_point(start[idx], stop[idx], event[idx], death[idx], nid),
                silent = TRUE)
      if (inherits(gb, "try-error") || !nrow(gb)) next
      B[b, ] <- stats::approx(c(0, gb$time), c(0, gb$mcf), xout = grid,
                              method = "constant", f = 0, rule = 2)$y
    }
    gl$ci_low <- apply(B, 2, stats::quantile, probs = alpha / 2, na.rm = TRUE)
    gl$ci_high <- apply(B, 2, stats::quantile, probs = 1 - alpha / 2, na.rm = TRUE)
    gl$boot <- boot
  }
  gl
}

.re_ghosh_lin_point <- function(start, stop, event, death, id) {
  start <- as.numeric(start); stop <- as.numeric(stop)
  event <- as.numeric(event); death <- as.numeric(death)
  ids <- as.character(id)
  ts <- sort(unique(stop[event == 1]))
  if (!length(ts)) {
    return(data.frame(time = numeric(0), n_risk = numeric(0), n_event = numeric(0),
                      mcf = numeric(0), ci_low = numeric(0), ci_high = numeric(0)))
  }
  # KM of the terminal event, from one row per subject
  sp <- split(seq_along(ids), ids)
  tt <- vapply(sp, function(i) max(stop[i]), numeric(1))
  dd <- vapply(sp, function(i) max(death[i]), numeric(1))
  dt <- sort(unique(tt[dd == 1]))
  surv_at <- function(x) {
    if (!length(dt)) return(rep(1, length(x)))
    s <- 1; km_t <- numeric(0); km_s <- numeric(0)
    for (t in dt) {
      n_at <- sum(tt >= t); n_d <- sum(tt == t & dd == 1)
      s <- s * (1 - n_d / n_at)
      km_t <- c(km_t, t); km_s <- c(km_s, s)
    }
    vapply(x, function(v) { k <- sum(km_t < v); if (k == 0) 1 else km_s[k] }, numeric(1))
  }
  d <- vapply(ts, function(t) sum(event == 1 & stop == t), numeric(1))
  y <- vapply(ts, function(t) sum(start < t & stop >= t), numeric(1))
  w <- surv_at(ts)
  data.frame(time = ts, n_risk = y, n_event = d, mcf = cumsum(w * d / y),
             ci_low = NA_real_, ci_high = NA_real_, stringsAsFactors = FALSE)
}

#' Kaplan-Meier cumulative incidence of the FIRST event, for the left panel of
#' F-1, plus the numbers-at-risk strip both panels carry.
re_first_cuminc <- function(fe, group, alpha = 0.05, times = NULL) {
  re_require("survival")
  f <- stats::as.formula(sprintf("survival::Surv(time, event) ~ %s", group))
  sf <- survival::survfit(f, data = fe, conf.int = 1 - alpha)
  st <- if (is.null(sf$strata)) rep(group, length(sf$time)) else
    rep(names(sf$strata), sf$strata)
  cur <- data.frame(stratum = sub("^[^=]*=", "", st), time = sf$time,
                    cuminc = 100 * (1 - sf$surv), n_risk = sf$n.risk,
                    stringsAsFactors = FALSE)
  list(curve = cur, fit = sf)
}

# ============================================================== arithmetic ====
# PACK C-2. The identities are stated as identities and the engine computes them
# that way: rate = events / (N * mean follow-up) * per; NNT = per / |rate
# difference|. The reverse -- reading a rate ratio off two printed rates -- is
# explicitly NOT done: on an adjusted or weighted model the two do not agree
# (39477370 Table 4: 122.4/174.1 = 0.703 against a printed RR of 0.67).

#' Crude incidence rate with an exact Poisson interval.
re_crude_rate <- function(events, person_time, alpha = 0.05, per = 1000) {
  out <- data.frame(rate = rep(NA_real_, length(events)), rate_low = NA_real_,
                    rate_high = NA_real_)
  for (i in seq_along(events)) {
    if (!is.finite(events[i]) || !is.finite(person_time[i]) || person_time[i] <= 0) next
    if (events[i] == 0) {
      out$rate[i] <- 0; out$rate_low[i] <- 0
      out$rate_high[i] <- per * (stats::qchisq(1 - alpha / 2, 2) / 2) / person_time[i]
      next
    }
    lo <- stats::qchisq(alpha / 2, 2 * events[i]) / 2
    hi <- stats::qchisq(1 - alpha / 2, 2 * (events[i] + 1)) / 2
    out$rate[i] <- per * events[i] / person_time[i]
    out$rate_low[i] <- per * lo / person_time[i]
    out$rate_high[i] <- per * hi / person_time[i]
  }
  out
}

#' Rate difference and NNT between one level and the reference level.
#'
#' C3 (2026-10): the interval uses a robust (subject-level) variance, not a
#' Poisson one. Inputs are the SUBJECT-level event counts y and follow-up times
#' T of each arm; the arm rate is r = sum(y) / sum(T) and its ratio-estimator
#' variance is sum((y_i - r * T_i)^2) / sum(T)^2. The Poisson variance e / t^2
#' assumes a subject's events are independent, which recurrent events are not;
#' it understated the SE (frailtypack readmission: Poisson RD CI -230 to -83
#' per 1000 py vs robust -302 to -11).
#' NNT = per / |RD|. When the RD interval excludes zero the NNT interval is the
#' reciprocal pair; when it spans zero the reciprocal runs through infinity and
#' the interval is reported as "NNTB x to infinity to NNTH y" (Altman, BMJ 1998;
#' 317:1309): nnt_spans = TRUE, nnt_low = 1 / |lower RD bound| (benefit side),
#' nnt_high = 1 / upper RD bound (harm side). Benefit means fewer events in the
#' exposed arm (RD < 0).
re_rate_difference <- function(y1, t1, y0, t0, alpha = 0.05, per = 1000) {
  arm <- function(y, tt) {
    ok <- is.finite(y) & is.finite(tt)
    y <- y[ok]; tt <- tt[ok]
    T <- sum(tt)
    r <- sum(y) / T
    list(r = r, v = sum((y - r * tt)^2) / T^2)
  }
  a1 <- arm(y1, t1); a0 <- arm(y0, t0)
  r1 <- per * a1$r; r0 <- per * a0$r
  rd <- r1 - r0
  se <- per * sqrt(a1$v + a0$v)
  z <- re_z(alpha)
  lo <- rd - z * se; hi <- rd + z * se
  nnt <- nnt_lo <- nnt_hi <- NA_real_
  spans <- FALSE
  if (is.finite(rd) && abs(rd) > 0 && is.finite(lo) && is.finite(hi)) {
    nnt <- per / abs(rd)
    if (lo * hi > 0) {
      b <- sort(c(per / abs(lo), per / abs(hi)))
      nnt_lo <- b[1]; nnt_hi <- b[2]
    } else {
      spans <- TRUE
      nnt_lo <- if (lo < 0) per / abs(lo) else Inf
      nnt_hi <- if (hi > 0) per / hi else Inf
    }
  }
  list(rate_exposed = r1, rate_reference = r0, rate_difference = rd, se = se,
       ci_low = lo, ci_high = hi, nnt = nnt, nnt_low = nnt_lo, nnt_high = nnt_hi,
       nnt_spans = spans, per = per)
}

#' The seven rows of T-3, one column per level of the group.
re_count_table <- function(subj, group, reference, alpha = 0.05, per = 1000,
                           time_unit_years = 1) {
  lv <- levels(factor(subj[[group]]))
  if (!reference %in% lv) {
    .re_stop("MS_INVALID_PARAMETER",
             sprintf("--reference '%s' is not a level of %s (levels: %s).",
                     reference, group, paste(lv, collapse = ", ")))
  }
  lv <- c(reference, setdiff(lv, reference))
  out <- NULL
  for (l in lv) {
    s <- subj[as.character(subj[[group]]) == l, , drop = FALSE]
    py <- sum(s$followup) / time_unit_years
    ev <- sum(s$n_events)
    cr <- re_crude_rate(ev, py, alpha, per)
    out <- rbind(out, data.frame(
      level = l, n_patients = nrow(s), n_events = ev,
      mean_followup = mean(s$followup) / time_unit_years,
      person_time = py, rate = cr$rate, rate_low = cr$rate_low, rate_high = cr$rate_high,
      stringsAsFactors = FALSE))
  }
  ref <- out[out$level == reference, ]
  out$rate_difference <- NA_real_; out$rd_low <- NA_real_; out$rd_high <- NA_real_
  out$nnt <- NA_real_; out$nnt_low <- NA_real_; out$nnt_high <- NA_real_
  out$nnt_spans <- FALSE
  # C3: the rate-difference interval needs subject-level counts and follow-up
  sub_of <- function(l) {
    s <- subj[as.character(subj[[group]]) == l, , drop = FALSE]
    list(y = s$n_events, t = s$followup / time_unit_years)
  }
  s0 <- sub_of(reference)
  for (i in seq_len(nrow(out))) {
    if (identical(out$level[i], reference)) next
    s1 <- sub_of(out$level[i])
    rd <- re_rate_difference(s1$y, s1$t, s0$y, s0$t, alpha, per)
    out$rate_difference[i] <- rd$rate_difference
    out$rd_low[i] <- rd$ci_low; out$rd_high[i] <- rd$ci_high
    out$nnt[i] <- rd$nnt; out$nnt_low[i] <- rd$nnt_low; out$nnt_high[i] <- rd$nnt_high
    out$nnt_spans[i] <- rd$nnt_spans
  }
  attr(out, "reference") <- reference
  attr(out, "per") <- per
  out
}

# ------------------------------------------------------------------- misc -----

RE_TIME_UNITS <- c(days = 365.25, weeks = 365.25 / 7, months = 12, years = 1)

#' Follow-up expressed in years, given the unit the input times are on.
re_time_unit_years <- function(unit) {
  if (!unit %in% names(RE_TIME_UNITS)) {
    .re_stop("MS_INVALID_PARAMETER",
             sprintf("--time-unit must be one of %s.", paste(names(RE_TIME_UNITS), collapse = ", ")))
  }
  unname(RE_TIME_UNITS[[unit]])
}

#' V-3: what the effect estimate of a given estimator is CALLED. Names are not
#' interchangeable here -- a rate model reports a rate ratio and an intensity or
#' hazard model reports a hazard ratio, and the PACK counts 12 papers using the
#' second name for exactly the AG / PWP / frailty family.
RE_EFFECT_NAME <- c(negbin = "rate ratio", lwyy = "rate ratio",
                    ag = "hazard ratio", `pwp-total` = "hazard ratio",
                    `pwp-gap` = "hazard ratio", wlw = "hazard ratio",
                    `joint-frailty` = "hazard ratio", first = "hazard ratio")
RE_EFFECT_ABBREV <- c(`rate ratio` = "RR", `hazard ratio` = "HR")

#' V-7: the three names whose spelling is not decided by frequency. The PACK
#' counts 3 of 7 top-journal uses misspelling Andersen as Anderson and one
#' reversing Yang and Ying; a person's name has an objectively correct spelling
#' and the majority does not get a vote.
RE_MODEL_NAME <- c(
  negbin = "negative binomial model",
  ag = "Andersen-Gill model",
  lwyy = "Lin-Wei-Yang-Ying proportional-rates model",
  `pwp-total` = "Prentice-Williams-Peterson total-time model",
  `pwp-gap` = "Prentice-Williams-Peterson gap-time model",
  wlw = "Wei-Lin-Weissfeld model",
  `joint-frailty` = "joint frailty model",
  first = "Cox proportional hazards model")

#' W-10: what KIND of quantity each estimator targets, so that a sentence
#' explaining why two of them disagree can name a reason that is actually true
#' of the pair in front of it.
#'
#' The PACK's own explanation ("joint frailty is conditional on the frailty,
#' LWYY is marginal") is a statement about a marginal x conditional pair. Two
#' marginal models disagreeing need a different reason, and printing the frailty
#' one for them states a fact about a model that was never fitted.
RE_MODEL_CLASS <- c(
  negbin = "marginal-count",
  lwyy = "marginal-rate",
  ag = "marginal-intensity",
  `pwp-total` = "conditional-history",
  `pwp-gap` = "conditional-history",
  wlw = "marginal-by-order",
  `joint-frailty` = "conditional-frailty",
  first = "marginal-first-event")

re_model_class <- function(estimator) unname(RE_MODEL_CLASS[[estimator]] %||% "marginal-rate")

#' Did `estimator` converge on this run? The single source of truth for
#' audit-0902 F-1, read identically by the table writer, the drafts and the QC
#' ledger so a block can never be withheld in one place and released in another.
#'
#' The verdict is stored ONLY as a list of names on `res$nonconverged_models`,
#' never as a sibling flag next to the fit itself: `res$joint` is looked up with
#' `$`, which partial-matches, so a `res$joint_converged` field would silently
#' capture every `res$joint` lookup on a run with no joint model at all and turn
#' it into a logical (verified: "$ operator is invalid for atomic vectors" on
#' every non-frailty run).
re_model_converged <- function(res, estimator) {
  !(estimator %in% (res$nonconverged_models %||% character(0)))
}

#' A model that did not converge can be WITHHELD when it is a sensitivity
#' analysis; when it is the PRIMARY estimator there is nothing left to withhold
#' it in favour of, and the run stops.
#'
#' Without this the audit-0902 F-1 defect survives one flag: with
#' `--estimator joint-frailty` the same non-converged fit supplies
#' `res$total_row`, i.e. the headline number in T-1, the forest figure, the
#' abstract line and effect_table.csv. This module already stops for exactly
#' this reason elsewhere (re_tidy_fit's "the model carried no coefficients; it
#' did not converge"), so a stop is the established response, not a new one.
re_assert_primary_converged <- function(primary_name, nonconverged_models,
                                        nonconverged_codes = list()) {
  if (!(primary_name %in% (nonconverged_models %||% character(0)))) return(invisible(TRUE))
  cc <- nonconverged_codes[[primary_name]]
  .re_stop("MS_MODEL_NONCONVERGED", sprintf(paste0(
    "the %s is the primary estimator for this run and it did not converge%s. Every headline number ",
    "-- the main table, the forest figure, the abstract line and the shared effect table -- would ",
    "come from the optimiser's stopping point rather than from a fitted model, so the run is refused ",
    "rather than reported. Choose a different --estimator, a different --frailty-hazard, or a smaller ",
    "covariate set."),
    re_model_name(primary_name),
    if (is.null(cc)) "" else sprintf(" (%s return code %s)", cc$package %||% "engine",
                                     if (is.null(cc$code) || is.na(cc$code)) "unknown"
                                     else as.character(cc$code))))
}

re_effect_name <- function(estimator) unname(RE_EFFECT_NAME[[estimator]] %||% "hazard ratio")
re_effect_abbrev <- function(estimator) {
  unname(RE_EFFECT_ABBREV[[re_effect_name(estimator)]] %||% "HR")
}
re_model_name <- function(estimator) unname(RE_MODEL_NAME[[estimator]] %||% estimator)

RE_ESTIMATORS <- c("negbin", "ag", "lwyy", "pwp-total", "pwp-gap", "wlw", "joint-frailty")

#' V-1a: the specialty decides the default estimator, because three independent
#' traditions grew up separately. Respiratory medicine is 10 of 11 explicit
#' negative binomial with no runner-up; cardiology splits negative binomial and
#' LWYY with joint frailty as a sensitivity analysis; nothing else has a
#' majority, so the data shape decides.
RE_SPECIALTY_DEFAULT <- list(
  respiratory = "negbin",
  cardiology = "negbin",
  nephrology = NA_character_,
  other = NA_character_)

re_default_estimator <- function(specialty, data_form, has_group_time_varying = FALSE) {
  d <- RE_SPECIALTY_DEFAULT[[specialty]] %||% NA_character_
  if (!is.na(d)) return(d)
  if (identical(data_form, "count")) return("negbin")
  "ag"
}
