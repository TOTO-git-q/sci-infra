# ms_core.R -- general multistate engine (Phase-5 R2 upgrade of this module).
# ASCII only on purpose (Windows R under a GBK locale mangles UTF-8 source;
# see _shared/docs/CONVENTIONS.md rule 2).
#
# This file is sourced ONLY from run_cmprsk.R's --multistate branch, AFTER
# cr_core.R (whose %||%, csv_list(), apply_var_labels(), .cr_stop() are reused
# here rather than redefined) and AFTER _shared/scripts/{survey_design,
# effect_table,report_engine,render_md}.R. Nothing in this file is reachable
# from a legacy (non---multistate) command line, which is what keeps the
# legacy CLI's output byte-identical across this upgrade.
#
# Built against acceptance/exemplars/multistate/PACK.md (S1-frozen 2026-08-28):
#   T-1 transition counts (PACK sec 1), T-2 transition-specific hazard ratios,
#   T-3 state occupation probabilities, T-4 restricted expected length of stay,
#   V-2 data-shape engine routing (mstate/msm/flexsurv/survival), V-3 forced
#   time-scale declaration, V-4 optional Markov test, V-12 guards G-1..G-10.
#
# Relationship to the competing-risks half of this module (PACK appendix A.1):
# competing risks IS the degenerate multistate model (one transient state, k
# absorbing states, no return). The engines are shared rather than duplicated:
#   - the Aalen-Johansen estimator behind cr_core.R's cif_estimate() and the
#     state-occupation probabilities below are the same estimator family (the
#     smoke test asserts they agree numerically on a competing-risks-shaped
#     input -- PACK appendix A.1's own "the two must be on the same scale"
#     check);
#   - the effect-table schema, markdown renderer, P/CI formatters, label
#     mechanism and software statement all come from _shared/ exactly as the
#     competing-risks path uses them.

# ---------------------------------------------------------------- errors ----
.ms_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)
.ms_note <- function(...) message(sprintf(...))

# ------------------------------------------------------------- formatting ---
# W-5 (PACK sec 3): hazard ratios get 2 decimals, but 3 whenever the value is
# small (<0.10), large (>10) or sits close enough to 1 that 2 decimals would
# hide the effect (PACK's own example: `age (per year)` written as 0.974).
ms_hr_digits <- function(x) {
  if (!is.finite(x)) return(2L)
  if (x < 0.10 || x > 10 || abs(x - 1) < 0.05) 3L else 2L
}

# All ms_fmt_* helpers are VECTORISED: they are called both on single numbers
# (sentence slots) and on whole columns (table cells), and a scalar-only
# version silently takes the first element of a vector under if().
ms_fmt_hr <- function(x) {
  vapply(x, function(v) if (!is.finite(v)) "--" else formatC(v, format = "f", digits = ms_hr_digits(v)),
         character(1), USE.NAMES = FALSE)
}

# V-9: CI separator is a switch because the convention is journal-bound
# (11/19 dash, 4/19 "to", 4/19 comma). Default dash.
ms_ci_sep <- function(ci_sep = "dash") {
  switch(ci_sep, dash = "-", to = " to ", comma = ", ",
         .ms_stop("MS_INVALID_PARAMETER", "--ci-sep must be one of dash, to, comma."))
}

# ms_fmt_ci(): `degrade` decides what a cell looks like when the interval is
# NOT usable, and the right answer differs by quantity:
#   "point"  the interval was never computed for this quantity on this engine
#            (a probability whose CI pipeline is switched off) -- printing the
#            point estimate alone is honest, and the footnote says why.
#   "dash"   the MODEL failed to bound the estimate (a non-convergent or
#            degenerate transition: ci_low = 0 and ci_high = Inf). Printing the
#            point estimate alone would dress the least trustworthy number in
#            the table up as the most precise one -- PACK T-2's cell is always
#            `{hr}({l},{u})`, and V-12 G-3 says a sparse transition must be
#            flagged, not quietly rounded to 0.000. So the whole cell is "--"
#            and the degenerate transition is recorded in qc/ (R-3).
ms_fmt_ci <- function(est, lo, hi, ci_sep = "dash", fmt = ms_fmt_hr, degrade = "point") {
  n <- max(length(est), length(lo), length(hi))
  est <- rep_len(est, n); lo <- rep_len(lo, n); hi <- rep_len(hi, n)
  sep <- ms_ci_sep(ci_sep)
  vapply(seq_len(n), function(i) {
    if (!is.finite(est[i])) return("--")
    if (!is.finite(lo[i]) || !is.finite(hi[i])) {
      return(if (identical(degrade, "dash")) "--" else fmt(est[i]))
    }
    # A hyphen next to a minus sign is unreadable ("-0.2--0.1"), and the T-4
    # Difference column is the one quantity here that can be negative. The
    # journal-bound default (PACK V-9) still governs everything else.
    s <- if (identical(sep, "-") && (lo[i] < 0 || hi[i] < 0)) " to " else sep
    sprintf("%s (%s%s%s)", fmt(est[i]), fmt(lo[i]), s, fmt(hi[i]))
  }, character(1), USE.NAMES = FALSE)
}

# ms_hr_degenerate(): the R-3 test. A transition-specific hazard ratio is
# unusable when the estimate or either interval endpoint leaves the open
# positive line -- coxph's "beta may be infinite" case gives estimate 1.4e-07
# with ci_low 0 and ci_high Inf, which the old formatter printed as "0.000".
ms_hr_degenerate <- function(est, lo, hi) {
  !is.finite(est) | est <= 0 | !is.finite(lo) | lo <= 0 | !is.finite(hi)
}

ms_fmt_prob <- function(x) vapply(x, function(v) if (!is.finite(v)) "--" else
  formatC(v, format = "f", digits = 2), character(1), USE.NAMES = FALSE)
ms_fmt_time <- function(x) vapply(x, function(v) if (!is.finite(v)) "--" else
  formatC(v, format = "f", digits = 1), character(1), USE.NAMES = FALSE)
ms_fmt_pct <- function(x) vapply(x, function(v) if (!is.finite(v)) "--" else
  sprintf("%.1f%%", 100 * v), character(1), USE.NAMES = FALSE)

# ms_fmt_pct_w5(): the same quantity under PACK W-5's "<1%" rule, which the
# tables already followed and the drafted text did not (R-11c): the SAME count
# was printed "1 (<1%)" in T-1 and "1 (0.2%)" in the Results paragraph.
ms_fmt_pct_w5 <- function(x) vapply(x, function(v) if (!is.finite(v)) "--" else
  if (100 * v < 1) "<1%" else sprintf("%.1f%%", 100 * v), character(1), USE.NAMES = FALSE)
ms_fmt_count <- function(x) vapply(as.numeric(x), function(v) if (!is.finite(v)) "--" else
  formatC(v, format = "d", big.mark = ","), character(1), USE.NAMES = FALSE)

# ms_fmt_n_pct(): PACK W-5 -- counts carry a row percentage, and a share below
# 1% is written "<1%" rather than "0.0%".
ms_fmt_n_pct <- function(n, denom) {
  k <- max(length(n), length(denom))
  n <- rep_len(n, k); denom <- rep_len(denom, k)
  vapply(seq_len(k), function(i) {
    if (!is.finite(n[i])) return("--")
    if (n[i] == 0) return("0")
    if (!is.finite(denom[i]) || denom[i] <= 0) return(ms_fmt_count(n[i]))
    p <- 100 * n[i] / denom[i]
    sprintf("%s (%s)", ms_fmt_count(n[i]), if (p < 1) "<1%" else sprintf("%.1f%%", p))
  }, character(1), USE.NAMES = FALSE)
}

# =========================================================================
# 1. Input reading and canonical representation
# =========================================================================

# ms_read(): turn the user's data frame plus the --ms-* column flags into the
# ONE canonical representation every engine below consumes.
#
# Three accepted input shapes (PACK V-2's routing depends on exactly this
# distinction -- flexsurv's own vignette: "panel data are not considered here
# ... Multi-state models for that type of data ... can be fitted with the msm
# package ... Knowing the exact event times enables much more flexible models"):
#
#   "cp"    counting-process / survival-native: one row per (id, interval),
#           --ms-tstart/--ms-tstop/--ms-event/--ms-istate
#   "long"  mstate::msprep-shaped: one row per (id, interval, candidate
#           transition), --ms-tstart/--ms-tstop/--ms-status/--ms-from/--ms-to
#   "panel" msm-shaped snapshots: --ms-time/--ms-state
#
# "cp" and "long" are inter-convertible without loss and BOTH are built here,
# so an exact-time dataset can be handed to any of mstate/flexsurv/survival.
# Panel data can only go to msm.
ms_read <- function(dat, cols, state_order = NULL) {
  id_var <- cols$id
  if (is.null(id_var)) .ms_stop("MS_MS_MISSING_COLUMNS", "--ms-id is required in --multistate mode.")
  if (!id_var %in% names(dat)) .ms_stop("MS_MISSING_COLUMNS", id_var)

  has_interval <- !is.null(cols$tstart) && !is.null(cols$tstop)
  shape <- if (has_interval && !is.null(cols$from) && !is.null(cols$to) && !is.null(cols$status)) "long"
           else if (has_interval && !is.null(cols$event)) "cp"
           else if (!is.null(cols$time) && !is.null(cols$state)) "panel"
           else .ms_stop("MS_MS_MISSING_COLUMNS", paste(
             "could not work out the input shape. Give ONE of:",
             "(a) --ms-tstart --ms-tstop --ms-status --ms-from --ms-to   [mstate long form];",
             "(b) --ms-tstart --ms-tstop --ms-event --ms-istate          [counting-process form];",
             "(c) --ms-time --ms-state                                   [panel / snapshot form]."))

  wanted <- unlist(cols[c("id", "tstart", "tstop", "status", "from", "to", "event", "istate", "time", "state")])
  wanted <- unique(wanted[!is.na(wanted) & nzchar(wanted)])
  miss <- setdiff(wanted, names(dat))
  if (length(miss)) .ms_stop("MS_MISSING_COLUMNS", paste(miss, collapse = ", "))

  msd <- list(shape = shape, id_var = id_var)
  if (shape == "panel") {
    p <- data.frame(id = dat[[id_var]], time = as.numeric(dat[[cols$time]]),
                    state_raw = dat[[cols$state]], stringsAsFactors = FALSE)
    if (anyNA(p$time) || anyNA(p$state_raw)) .ms_stop("MS_MS_INVALID_DATA",
      "the panel input has missing --ms-time or --ms-state values; drop or impute them before running.")
    states <- ms_order_states(unique(as.character(p$state_raw)), state_order)
    p$state <- match(as.character(p$state_raw), states)
    p <- p[order(p$id, p$time), , drop = FALSE]
    msd$panel <- p
    msd$states <- states
    msd$n_subjects <- length(unique(p$id))
    msd$tmat <- ms_tmat_from_panel(p, length(states), states)
  } else if (shape == "long") {
    lg <- data.frame(id = dat[[id_var]], Tstart = as.numeric(dat[[cols$tstart]]),
                     Tstop = as.numeric(dat[[cols$tstop]]),
                     from_raw = dat[[cols$from]], to_raw = dat[[cols$to]],
                     status = as.integer(dat[[cols$status]]), stringsAsFactors = FALSE)
    states <- ms_order_states(unique(c(as.character(lg$from_raw), as.character(lg$to_raw))), state_order)
    lg$from <- match(as.character(lg$from_raw), states)
    lg$to <- match(as.character(lg$to_raw), states)
    lg$time <- lg$Tstop - lg$Tstart
    lg <- lg[order(lg$id, lg$Tstart, lg$to), , drop = FALSE]
    msd$states <- states
    msd$tmat <- ms_tmat_from_pairs(lg$from, lg$to, length(states), states)
    lg$trans <- msd$tmat[cbind(lg$from, lg$to)]
    msd$long <- lg
    msd$cp <- ms_long_to_cp(lg, states)
    msd$n_subjects <- length(unique(lg$id))
  } else {
    cp <- data.frame(id = dat[[id_var]], tstart = as.numeric(dat[[cols$tstart]]),
                     tstop = as.numeric(dat[[cols$tstop]]),
                     event_raw = as.character(dat[[cols$event]]),
                     istate_raw = as.character(dat[[cols$istate]]), stringsAsFactors = FALSE)
    cens <- cols$censor_label %||% "(censored)"
    ev_states <- setdiff(unique(cp$event_raw), c(cens, "0", "censored", "(censored)", NA))
    states <- ms_order_states(unique(c(cp$istate_raw, ev_states)), state_order)
    cp$istate <- match(cp$istate_raw, states)
    cp$ev <- match(cp$event_raw, states)
    cp$ev[is.na(cp$ev)] <- 0L
    cp <- cp[order(cp$id, cp$tstart), , drop = FALSE]
    msd$states <- states
    obs <- cp$ev > 0
    msd$tmat <- ms_tmat_from_pairs(cp$istate[obs], cp$ev[obs], length(states), states)
    msd$cp <- cp[, c("id", "tstart", "tstop", "istate", "ev")]
    msd$long <- ms_cp_to_long(msd$cp, msd$tmat, states)
    msd$n_subjects <- length(unique(cp$id))
  }
  msd$absorbing <- states[apply(msd$tmat, 1, function(r) all(is.na(r)))]
  msd$transient <- setdiff(states, msd$absorbing)
  msd$n_trans <- sum(!is.na(msd$tmat))
  msd
}

# ms_order_states(): PACK F-1 -- states are laid out left to right by
# increasing severity with the absorbing state last, so the ORDER matters and
# is user-controllable (--ms-states). Without it, states sort alphabetically.
ms_order_states <- function(observed, state_order) {
  observed <- unique(observed[!is.na(observed)])
  if (is.null(state_order) || !length(state_order)) return(sort(observed))
  extra <- setdiff(observed, state_order)
  if (length(extra)) .ms_stop("MS_MS_INVALID_DATA",
    sprintf("--ms-states does not list every state present in the data (missing: %s).",
            paste(extra, collapse = ", ")))
  state_order[state_order %in% observed]
}

# ms_tmat_from_pairs(): mstate-style transition matrix -- NA where the
# transition is not part of the model, else the transition number, numbered
# row-wise (mstate::transMat's own convention).
ms_tmat_from_pairs <- function(from, to, nS, states) {
  tm <- matrix(NA_integer_, nS, nS, dimnames = list(from = states, to = states))
  ok <- !is.na(from) & !is.na(to) & from != to
  pairs <- unique(cbind(from[ok], to[ok]))
  if (!nrow(pairs)) .ms_stop("MS_MS_INVALID_DATA", "no state-to-state transition is present in the data.")
  pairs <- pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  for (k in seq_len(nrow(pairs))) tm[pairs[k, 1], pairs[k, 2]] <- k
  tm
}

ms_tmat_from_panel <- function(p, nS, states) {
  sp <- split(p$state, p$id)
  fr <- unlist(lapply(sp, function(v) if (length(v) < 2) integer(0) else v[-length(v)]), use.names = FALSE)
  to <- unlist(lapply(sp, function(v) if (length(v) < 2) integer(0) else v[-1]), use.names = FALSE)
  ms_tmat_from_pairs(fr, to, nS, states)
}

# ms_long_to_cp(): collapse the mstate long form (one row per candidate
# transition) to one row per (id, interval). The event is the `to` state of
# the row whose status is 1 in that block, else censored.
ms_long_to_cp <- function(lg, states) {
  key <- paste(lg$id, lg$Tstart, lg$Tstop, lg$from, sep = "\r")
  keep <- !duplicated(key)
  cp <- data.frame(id = lg$id[keep], tstart = lg$Tstart[keep], tstop = lg$Tstop[keep],
                   istate = lg$from[keep], ev = 0L, stringsAsFactors = FALSE)
  ev <- stats::setNames(rep(0L, sum(keep)), key[keep])
  hit <- lg$status == 1L & !is.na(lg$to)
  if (any(hit)) ev[key[hit]] <- as.integer(lg$to[hit])
  cp$ev <- unname(ev)
  cp[order(cp$id, cp$tstart), , drop = FALSE]
}

# ms_cp_to_long(): the inverse -- expand each (id, interval) into one row per
# transition allowed out of that interval's current state (status 1 for the
# one actually taken). This is what mstate::msprep() produces and what the
# mstate/flexsurv engines below consume.
ms_cp_to_long <- function(cp, tmat, states) {
  nS <- length(states)
  tos_list <- lapply(seq_len(nS), function(s) which(!is.na(tmat[s, ])))
  n_out <- vapply(tos_list, length, integer(1))
  reps <- n_out[cp$istate]
  keep <- reps > 0
  if (!any(keep)) .ms_stop("MS_MS_INVALID_DATA", "the counting-process input produced no modelled transitions.")
  cp <- cp[keep, , drop = FALSE]
  reps <- reps[keep]
  idx <- rep(seq_len(nrow(cp)), reps)
  to <- unlist(tos_list[cp$istate], use.names = FALSE)
  from <- cp$istate[idx]
  lg <- data.frame(id = cp$id[idx], from = from, to = to,
                   trans = as.integer(tmat[cbind(from, to)]),
                   Tstart = cp$tstart[idx], Tstop = cp$tstop[idx],
                   time = cp$tstop[idx] - cp$tstart[idx],
                   status = as.integer(to == cp$ev[idx]),
                   from_raw = states[from], to_raw = states[to], stringsAsFactors = FALSE)
  lg[order(lg$id, lg$Tstart, lg$to), , drop = FALSE]
}

# ms_tmat_from_q(): when --ms-qmatrix is supplied (msm), the MODEL's permitted
# transitions are the ones with a non-zero initial intensity, not simply the
# ones observed at least once in the data. The two differ on purpose in the
# msm package's own worked example (the cav data observe 44 State1->State3 and
# 4 State3->State1 moves that the manual's Q deliberately forbids), and that
# difference is exactly what guard G-2 exists to surface.
ms_tmat_from_q <- function(Q, states) {
  nS <- length(states)
  tm <- matrix(NA_integer_, nS, nS, dimnames = list(from = states, to = states))
  k <- 0L
  for (i in seq_len(nS)) for (j in seq_len(nS)) {
    if (i != j && is.finite(Q[i, j]) && Q[i, j] != 0) { k <- k + 1L; tm[i, j] <- k }
  }
  if (k == 0) .ms_stop("MS_INVALID_PARAMETER", "--ms-qmatrix has no non-zero off-diagonal entry.")
  tm
}

# ms_subject_covars(): one row per subject, carrying the baseline value of
# every --ms-covariates / --ms-group column (first row per id).
ms_subject_covars <- function(dat, id_var, vars) {
  vars <- unique(vars[!is.na(vars) & nzchar(vars)])
  if (!length(vars)) return(NULL)
  miss <- setdiff(vars, names(dat))
  if (length(miss)) .ms_stop("MS_MISSING_COLUMNS", paste(miss, collapse = ", "))
  keep <- !duplicated(dat[[id_var]])
  out <- dat[keep, c(id_var, vars), drop = FALSE]
  names(out)[1] <- "id"
  rownames(out) <- NULL
  out
}

# =========================================================================
# 2. T-1 -- transition counts (PACK sec 1, guards G-9/G-1)
# =========================================================================

# ms_transition_counts(): the "who became whom, and how many" table every one
# of survival::survcheck(), mstate::events() and msm::statetable.msm() produces
# as its standard diagnostic (PACK T-1's own sourcing). Two shapes, because
# the two data shapes carry different information:
#
#   exact  -> survcheck()'s transitions table: destinations + "(censored)",
#             one row per origin state. Row identity: sum(destinations) +
#             censored = total entering (G-9).
#   panel  -> statetable.msm()'s consecutive-observation table, which INCLUDES
#             the diagonal (an observation followed by an observation in the
#             same state). Row identity: sum(row) = observation pairs starting
#             in that state.
#
# `entering_check` reports the SECOND identity in PACK T-1 (total entering
# state k = transitions into k + subjects starting in k). It is reported, not
# enforced: survcheck()'s own flags (gaps, overlaps, zero-length final
# intervals) legitimately break it by a handful of subjects on real data --
# verified on the survival package's own NAFLD example (anchor D), where it is
# off by 4/1/1 subjects out of 17,549 with the transitions table itself exact.
ms_transition_counts <- function(msd) {
  states <- msd$states; nS <- length(states)
  if (msd$shape == "panel") {
    p <- msd$panel
    sp <- split(p$state, p$id)
    fr <- unlist(lapply(sp, function(v) if (length(v) < 2) integer(0) else v[-length(v)]), use.names = FALSE)
    to <- unlist(lapply(sp, function(v) if (length(v) < 2) integer(0) else v[-1]), use.names = FALSE)
    m <- matrix(0L, nS, nS, dimnames = list(from = states, to = states))
    tb <- table(factor(fr, levels = seq_len(nS)), factor(to, levels = seq_len(nS)))
    m[] <- as.integer(tb)
    total <- rowSums(m)
    return(list(kind = "panel", counts = m, total = total, censored = NULL,
                identity_ok = all(rowSums(m) == total),
                n_pairs = sum(m), n_subjects = msd$n_subjects,
                entering_check = NULL))
  }
  cp <- msd$cp
  cp <- cp[order(cp$id, cp$tstart), , drop = FALSE]
  m <- matrix(0L, nS, nS, dimnames = list(from = states, to = states))
  cens <- integer(nS); names(cens) <- states
  # Subject-aware, exactly like survcheck(): an interval that ends because the
  # subject's follow-up ends counts once as censored in that subject's current
  # state; interval splits inside the same state do not.
  hit <- cp$ev > 0L
  if (any(hit)) {
    tb <- table(factor(cp$istate[hit], levels = seq_len(nS)), factor(cp$ev[hit], levels = seq_len(nS)))
    m[] <- as.integer(tb)
  }
  last <- !duplicated(cp$id, fromLast = TRUE)
  cl <- last & cp$ev == 0L
  if (any(cl)) cens[] <- as.integer(table(factor(cp$istate[cl], levels = seq_len(nS))))
  into <- colSums(m)
  # An absorbing state is never the `istate` of any interval in a
  # counting-process input (nothing happens after it), so a purely row-based
  # count would print an all-zero row for it. mstate::events() instead reports
  # everyone who entered an absorbing state under "no event"/"total entering",
  # which is the reading a reader expects; the row identity is preserved
  # because an absorbing state has no destinations.
  absorb <- which(rowSums(m) == 0L & into > 0L & apply(msd$tmat, 1, function(r) all(is.na(r))))
  if (length(absorb)) cens[absorb] <- cens[absorb] + into[absorb]
  total <- rowSums(m) + cens
  starts <- integer(nS); names(starts) <- states
  f1 <- cp[!duplicated(cp$id), , drop = FALSE]
  starts[] <- as.integer(table(factor(f1$istate, levels = seq_len(nS))))
  ec <- data.frame(state = states, total_entering = as.integer(total),
                   starting_in_state = as.integer(starts), transitions_into_state = as.integer(into),
                   discrepancy = as.integer(total) - as.integer(starts) - as.integer(into),
                   stringsAsFactors = FALSE)
  list(kind = "exact", counts = m, total = total, censored = cens,
       identity_ok = all(rowSums(m) + cens == total),
       n_transitions = sum(m), n_subjects = msd$n_subjects,
       n_observations = nrow(cp), entering_check = ec)
}

# ms_excluded_transitions(): G-2 -- transitions observed in the raw data but
# NOT part of the fitted model, with their observed counts. PACK G-2's own
# source (41706754) reports exactly this: "(n = 32) ... were excluded from the
# model, as they accounted for less than 1% of all observed transitions."
ms_excluded_transitions <- function(msd, tc) {
  if (tc$kind == "panel") {
    m <- tc$counts
    diag(m) <- 0L
  } else {
    m <- tc$counts
  }
  out <- list()
  for (i in seq_len(nrow(m))) for (j in seq_len(ncol(m))) {
    if (i == j) next
    if (m[i, j] > 0 && is.na(msd$tmat[i, j])) {
      out[[length(out) + 1]] <- data.frame(from = msd$states[i], to = msd$states[j],
                                           n = m[i, j], stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# ms_simultaneous_transitions(): G-6 -- same-day / zero-duration transitions.
# PACK G-6's sources exclude them explicitly and say so; we detect and count
# them so the Methods sentence can state the handling rule.
ms_simultaneous_transitions <- function(msd) {
  if (msd$shape == "panel") {
    p <- msd$panel
    dup <- duplicated(paste(p$id, p$time, sep = "\r"))
    return(list(n = sum(dup), rule = "panel"))
  }
  cp <- msd$cp
  zero <- sum(cp$tstop <= cp$tstart & cp$ev > 0)
  tie <- sum(duplicated(paste(cp$id, cp$tstop, sep = "\r")) & cp$ev > 0)
  list(n = as.integer(zero + tie), rule = "exact", n_zero_length = as.integer(zero), n_tied = as.integer(tie))
}

# ms_followup_gaps(): G-7 -- gaps between a subject's intervals (exact data) or
# between consecutive observations (panel data). PACK G-7's source states a
# carry-forward rule with an explicit cut-off, so the size of the gaps has to
# be reportable before that sentence can be written honestly.
ms_followup_gaps <- function(msd) {
  if (msd$shape == "panel") {
    p <- msd$panel
    g <- unlist(lapply(split(p$time, p$id), function(v) if (length(v) < 2) numeric(0) else diff(v)), use.names = FALSE)
    if (!length(g)) return(list(n_gaps = 0L, max_gap = NA_real_, median_gap = NA_real_, kind = "panel"))
    return(list(n_gaps = length(g), max_gap = max(g), median_gap = stats::median(g), kind = "panel"))
  }
  cp <- msd$cp
  cp <- cp[order(cp$id, cp$tstart), , drop = FALSE]
  n <- nrow(cp)
  g <- numeric(0)
  if (n > 1) {
    same <- cp$id[-1] == cp$id[-n]
    d <- cp$tstart[-1] - cp$tstop[-n]
    g <- d[same & d > 0]
  }
  list(n_gaps = length(g), max_gap = if (length(g)) max(g) else NA_real_,
       median_gap = if (length(g)) stats::median(g) else NA_real_, kind = "exact")
}

# =========================================================================
# 3. V-2 engine routing
# =========================================================================

MS_ENGINES <- c("auto", "mstate", "msm", "flexsurv", "survival")

# ms_route_engine(): PACK V-2's decision, made explicit and printed. The
# application layer of the corpus is a 9:9:4 three-way tie, so the PACK
# escalated to the methods layer and routed BY DATA SHAPE instead of picking a
# winner (flexsurv's own vignette draws the line: panel data -> msm; exact
# event times -> everything else).
ms_route_engine <- function(msd, requested, clock) {
  requested <- requested %||% "auto"
  if (!requested %in% MS_ENGINES) {
    .ms_stop("MS_INVALID_PARAMETER", sprintf("--engine must be one of %s in --multistate mode.",
                                             paste(MS_ENGINES, collapse = ", ")))
  }
  exact <- msd$shape %in% c("cp", "long")
  if (requested == "auto") {
    eng <- if (exact) "mstate" else "msm"
    reason <- if (exact)
      paste("exact transition times are available (--ms-tstart/--ms-tstop present), so the",
            "non-parametric Aalen-Johansen + transition-stratified Cox route is used (mstate).")
    else
      paste("the input is panel data (--ms-time/--ms-state snapshots, exact transition times unknown),",
            "so a continuous-time Markov model on intermittently observed data is used (msm).")
    if (exact && identical(clock, "reset")) {
      eng <- "flexsurv"
      reason <- paste("exact transition times are available AND --ms-clock reset (semi-Markov) was declared;",
                      "mstate's probtrans() is a clock-forward (Markov) estimator, so the clock-reset route",
                      "goes to flexsurv's parametric simulation (pmatrix.simfs).")
    }
    return(list(engine = eng, reason = paste("auto:", reason), auto = TRUE))
  }
  if (requested == "msm" && exact) {
    .ms_stop("MS_MS_ENGINE_SHAPE", paste(
      "--engine msm needs panel data (--ms-time/--ms-state). This input carries exact transition times;",
      "use --engine mstate (default), flexsurv or survival, or re-shape the data as snapshots."))
  }
  if (requested != "msm" && !exact) {
    .ms_stop("MS_MS_ENGINE_SHAPE", sprintf(paste(
      "--engine %s needs exact transition times (--ms-tstart/--ms-tstop). This input is panel data;",
      "use --engine msm (the only engine for intermittently observed data -- flexsurv's own vignette:",
      "'Multi-state models for that type of data ... can be fitted with the msm package')."), requested))
  }
  list(engine = requested, reason = sprintf("requested explicitly via --engine %s.", requested), auto = FALSE)
}

# =========================================================================
# 4. Engines -- state occupation probabilities and transition-specific HRs
# =========================================================================

# Every engine returns the SAME two shapes, so the render layer never branches
# on which engine ran:
#   occ  data.frame(from_state, time, state, prob, se, conf.low, conf.high)
#   hr   data.frame(covariate, level, from, to, transition, estimate,
#                   ci_low, ci_high, p_value, reference, degenerate)
# `se` is carried alongside the interval because the F-3 contrast figure needs
# the two groups' standard errors to draw a band on their DIFFERENCE, which
# cannot be recovered from a pair of asymmetric intervals.
ms_new_occ <- function() data.frame(from_state = character(0), time = numeric(0), state = character(0),
                                    prob = numeric(0), se = numeric(0),
                                    conf.low = numeric(0), conf.high = numeric(0),
                                    stringsAsFactors = FALSE)
ms_new_hr <- function() data.frame(covariate = character(0), level = character(0), from = character(0),
                                   to = character(0), transition = character(0), estimate = numeric(0),
                                   ci_low = numeric(0), ci_high = numeric(0), p_value = numeric(0),
                                   reference = logical(0), degenerate = logical(0),
                                   stringsAsFactors = FALSE)

ms_trans_label <- function(from, to) sprintf("%s -> %s", from, to)

.ms_grid <- function(horizon, n = 100) sort(unique(c(0, seq(0, horizon, length.out = n))))

# .ms_occ_from_matrix(): turn a from-state x to-state probability matrix at a
# single time into occ rows. The standard error is back-derived from the
# engine's own 95% interval as (hi - lo) / (2 * qnorm(0.975)) (WP-F1.3): the
# simulation engines that reach this function (flexsurv, msm) return their
# interval at the fixed 95% level and the multistate runner has no --alpha, so
# the divisor is the 95% critical value by construction -- it is not a free
# alpha. The se only feeds the F-3 contrast-figure difference band, whose
# legend (ms_legends_en()) says it is a normal approximation.
.ms_occ_from_matrix <- function(P, states, t, lower = NULL, upper = NULL) {
  n <- length(states)
  do.call(rbind, lapply(seq_len(n), function(i) {
    lo <- if (is.null(lower)) NA_real_ else as.numeric(lower[i, ])
    hi <- if (is.null(upper)) NA_real_ else as.numeric(upper[i, ])
    data.frame(
      from_state = states[i], time = t, state = states,
      prob = as.numeric(P[i, ]),
      se = if (is.null(lower) || is.null(upper)) NA_real_ else (hi - lo) / (2 * stats::qnorm(0.975)),
      conf.low = lo, conf.high = hi,
      stringsAsFactors = FALSE)
  }))
}

# .ms_ci_merge(): graft a CI computed only at the REPORTED times onto the
# (dense, CI-free) occupation curve. The dense grid exists for the figure and
# recomputing a simulation-based interval at every one of its 60-100 points
# would cost two orders of magnitude more for a curve nobody reads a number
# off. PACK T-3 asks for intervals in the TABLE.
.ms_ci_merge <- function(occ_curve, ci_rows) {
  if (is.null(ci_rows) || !nrow(ci_rows)) return(occ_curve)
  key <- function(d) paste(d$from_state, sprintf("%.12g", d$time), d$state, sep = "\r")
  ix <- match(key(occ_curve), key(ci_rows))
  hit <- !is.na(ix)
  occ_curve$se[hit] <- ci_rows$se[ix[hit]]
  occ_curve$conf.low[hit] <- ci_rows$conf.low[ix[hit]]
  occ_curve$conf.high[hit] <- ci_rows$conf.high[ix[hit]]
  occ_curve
}

# ------------------------------------------------------------- mstate -------
ms_fit_mstate <- function(msd, covars, subj_cov, times, horizon, clock) {
  if (!requireNamespace("mstate", quietly = TRUE)) .ms_stop("MS_MISSING_PACKAGE", "install.packages('mstate')")
  if (identical(clock, "reset")) {
    .ms_stop("MS_MS_CLOCK_ENGINE", paste(
      "--ms-clock reset (semi-Markov) is not available for --engine mstate: mstate::probtrans() is a",
      "clock-forward (Markov) estimator. Use --engine flexsurv, which fits clock-reset transition",
      "distributions and simulates the transition probabilities (pmatrix.simfs)."))
  }
  lg <- msd$long
  states <- msd$states
  lg$Tstart <- lg$Tstart; lg$Tstop <- lg$Tstop
  # Zero-length intervals break coxph's counting-process input; nudge Tstop by
  # a value far below any real resolution rather than dropping the transition.
  bad <- lg$Tstop <= lg$Tstart
  if (any(bad)) {
    eps <- max(1e-9, 1e-9 * max(lg$Tstop, na.rm = TRUE))
    lg$Tstop[bad] <- lg$Tstart[bad] + eps
  }
  c0 <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ survival::strata(trans),
                        data = lg, method = "breslow")
  msf <- mstate::msfit(c0, trans = msd$tmat)
  pt <- mstate::probtrans(msf, predt = 0)
  # summary.probtrans() returns a list INDEXED BY STARTING STATE, filled only
  # at the positions named in `from` -- summary(pt, from = 2)[[1]] is empty and
  # [[2]] is the block, which is why it is asked for every state at once and
  # indexed by i below.
  pts <- tryCatch(summary(pt, from = seq_along(states)), error = function(e) NULL)
  occ_curve <- ms_new_occ()
  for (i in seq_along(states)) {
    # The RAW probtrans object carries `time`, `pstate*` and `se*` only -- it
    # has no `lower`/`upper` at all, so grepping it for them yielded an
    # all-NA interval that the render layer then reported to the reader as
    # "this engine does not return confidence intervals for this quantity".
    # summary.probtrans() is the accessor that adds them (ANCHORS section B3
    # prints exactly `summary(probtrans(msf2, predt = 0), from = 1)`, whose
    # columns are time / pstate1..4 / se1..4 / lower1..4 / upper1..4), and its
    # pstate values are bit-identical to the raw object's. An ABSORBING
    # starting state makes summary() return an empty frame, so the raw block
    # is the fallback there -- it is the degenerate 1.00 row anyway.
    d <- if (!is.null(pts) && length(pts) >= i) pts[[i]] else NULL
    if (is.null(d) || !is.data.frame(d) || !nrow(d) || !length(grep("^pstate", names(d)))) d <- pt[[i]]
    if (is.null(d) || !nrow(d)) next
    pcols <- grep("^pstate", names(d), value = TRUE)
    scols <- grep("^se", names(d), value = TRUE)
    lcols <- grep("^lower", names(d), value = TRUE)
    ucols <- grep("^upper", names(d), value = TRUE)
    for (j in seq_along(pcols)) {
      occ_curve <- rbind(occ_curve, data.frame(
        from_state = states[i], time = d$time, state = states[j], prob = d[[pcols[j]]],
        se = if (length(scols) >= j) d[[scols[j]]] else NA_real_,
        conf.low = if (length(lcols) >= j) d[[lcols[j]]] else NA_real_,
        conf.high = if (length(ucols) >= j) d[[ucols[j]]] else NA_real_,
        stringsAsFactors = FALSE))
    }
  }
  hr <- ms_new_hr()
  hr_notes <- character(0)
  if (length(covars)) {
    h <- .ms_hr_mstate(msd, covars, subj_cov)
    hr <- h$hr; hr_notes <- h$warnings
  }
  list(engine = "mstate", occ_curve = occ_curve, hr = hr, hr_warnings = hr_notes,
       extra = list(n_long_rows = nrow(lg), n_events = sum(lg$status)),
       software = c("survival", "mstate"),
       ci_method = paste("log-transformed Aalen-Johansen (Greenwood) intervals returned by",
                         "mstate::summary.probtrans()"),
       estimator = "Aalen-Johansen (non-parametric, transition-stratified Cox baseline hazards)")
}

.ms_hr_mstate <- function(msd, covars, subj_cov) {
  lg <- msd$long
  if (is.null(subj_cov)) .ms_stop("MS_MISSING_COLUMNS", "--ms-covariates given but no covariate columns were found.")
  lg <- merge(lg, subj_cov, by = "id", all.x = TRUE, sort = FALSE)
  lg <- lg[order(lg$id, lg$Tstart, lg$to), , drop = FALSE]
  bad <- lg$Tstop <= lg$Tstart
  if (any(bad)) lg$Tstop[bad] <- lg$Tstart[bad] + max(1e-9, 1e-9 * max(lg$Tstop, na.rm = TRUE))
  lg$trans <- as.integer(lg$trans)
  cls <- lg[stats::complete.cases(lg[, covars, drop = FALSE]), , drop = FALSE]
  ms_lg <- cls
  class(ms_lg) <- c("msdata", "data.frame")
  attr(ms_lg, "trans") <- msd$tmat
  ex <- mstate::expand.covs(ms_lg, covars, append = TRUE, longnames = TRUE)
  newc <- setdiff(names(ex), names(cls))
  if (!length(newc)) .ms_stop("MS_MS_INVALID_DATA", "expand.covs() produced no transition-specific covariate columns.")
  fml <- stats::as.formula(sprintf("survival::Surv(Tstart, Tstop, status) ~ %s + survival::strata(trans)",
                                   paste(sprintf("`%s`", newc), collapse = " + ")))
  # coxph's "Loglik converged before variable k; beta may be infinite" is a
  # WARNING, so the fit succeeds and the caller never hears about it -- yet it
  # is the single most important thing to know about the cell it produced
  # (R-3). Collect it so guard G-3 and qc/ can report it by name.
  wmsgs <- character(0)
  fit <- withCallingHandlers(
    survival::coxph(fml, data = ex, method = "breslow"),
    warning = function(w) {
      wmsgs <<- c(wmsgs, trimws(conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  list(hr = .ms_hr_from_expanded(fit, newc, covars, msd), warnings = unique(wmsgs))
}

# .ms_hr_from_expanded(): expand.covs(longnames=TRUE) names a column
# "<covariate><level>.<transition>" for a factor and "<covariate>.<transition>"
# for a numeric one. Split the suffix back off to recover (covariate, level,
# transition) so the T-2 wide table can be laid out with transitions as columns.
.ms_hr_from_expanded <- function(fit, newc, covars, msd) {
  s <- summary(fit)
  cf <- s$coefficients; ci <- s$conf.int
  out <- ms_new_hr()
  tr_from <- character(0); tr_to <- character(0)
  for (i in seq_len(nrow(msd$tmat))) for (j in seq_len(ncol(msd$tmat))) {
    k <- msd$tmat[i, j]
    if (!is.na(k)) { tr_from[as.character(k)] <- msd$states[i]; tr_to[as.character(k)] <- msd$states[j] }
  }
  for (nm in rownames(cf)) {
    raw <- gsub("`", "", nm, fixed = TRUE)
    m <- regmatches(raw, regexec("^(.*)\\.([0-9]+)$", raw))[[1]]
    if (length(m) != 3) next
    body <- m[2]; k <- m[3]
    cvar <- covars[which(vapply(covars, function(v) startsWith(body, v), logical(1)))]
    cvar <- if (length(cvar)) cvar[which.max(nchar(cvar))] else body
    lev <- substring(body, nchar(cvar) + 1)
    out <- rbind(out, data.frame(
      covariate = cvar, level = if (nzchar(lev)) lev else "(per 1 unit)",
      from = tr_from[[k]] %||% NA_character_, to = tr_to[[k]] %||% NA_character_,
      transition = ms_trans_label(tr_from[[k]] %||% NA, tr_to[[k]] %||% NA),
      estimate = unname(ci[nm, "exp(coef)"]), ci_low = unname(ci[nm, "lower .95"]),
      ci_high = unname(ci[nm, "upper .95"]), p_value = unname(cf[nm, ncol(cf)]),
      reference = FALSE,
      degenerate = ms_hr_degenerate(unname(ci[nm, "exp(coef)"]), unname(ci[nm, "lower .95"]),
                                    unname(ci[nm, "upper .95"])),
      stringsAsFactors = FALSE))
  }
  out
}

# ------------------------------------------------------------- survival -----
ms_fit_survival <- function(msd, covars, subj_cov, times, horizon, clock) {
  if (identical(clock, "reset")) {
    .ms_stop("MS_MS_CLOCK_ENGINE", paste(
      "--ms-clock reset (semi-Markov) is not available for --engine survival: survfit()'s multistate",
      "Aalen-Johansen estimator is clock-forward. Use --engine flexsurv for a clock-reset model."))
  }
  states <- msd$states
  cp <- ms_survival_frame(msd)
  occ_curve <- ms_new_occ()
  fallback <- FALSE
  for (i in seq_along(states)) {
    if (states[i] %in% msd$absorbing) next
    p0 <- rep(0, length(states)); p0[i] <- 1
    sf <- tryCatch(survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, data = cp,
                                     id = id, istate = istate, p0 = p0),
                   error = function(e) e)
    if (inherits(sf, "error")) { fallback <- TRUE; next }
    occ_curve <- rbind(occ_curve, .ms_occ_from_survfit(sf, states[i], states))
  }
  if (!nrow(occ_curve)) {
    sf <- survival::survfit(survival::Surv(tstart, tstop, event) ~ 1, data = cp, id = id, istate = istate)
    occ_curve <- .ms_occ_from_survfit(sf, "Cohort (observed baseline state mix)", states)
    fallback <- TRUE
  }
  hr <- ms_new_hr()
  hr_notes <- character(0)
  if (length(covars)) {
    h <- .ms_hr_survival(msd, cp, covars, subj_cov)
    hr <- h$hr; hr_notes <- h$warnings
  }
  ck <- survival::survcheck(survival::Surv(tstart, tstop, event) ~ 1, data = cp, id = id, istate = istate)
  list(engine = "survival", occ_curve = occ_curve, hr = hr, hr_warnings = hr_notes,
       extra = list(survcheck = ck, p0_fallback = fallback),
       software = c("survival"),
       ci_method = "log-transformed Aalen-Johansen (Greenwood) intervals returned by survival::survfit()",
       estimator = "Aalen-Johansen (survival::survfit multistate, clock-forward)")
}

ms_survival_frame <- function(msd) {
  states <- msd$states
  cp <- msd$cp
  lab <- rep("(censored)", nrow(cp))
  hit <- cp$ev > 0
  lab[hit] <- states[cp$ev[hit]]
  out <- data.frame(id = cp$id, tstart = cp$tstart, tstop = cp$tstop,
                    istate = factor(states[cp$istate], levels = states),
                    event = factor(lab, levels = c("(censored)", states)),
                    stringsAsFactors = FALSE)
  bad <- out$tstop <= out$tstart
  if (any(bad)) out$tstop[bad] <- out$tstart[bad] + max(1e-9, 1e-9 * max(out$tstop, na.rm = TRUE))
  out[order(out$id, out$tstart), , drop = FALSE]
}

.ms_occ_from_survfit <- function(sf, from_state, states) {
  ps <- sf$pstate
  colnames(ps) <- sf$states
  # survfit()'s multistate object DOES carry `lower`/`upper`/`std.err`
  # matrices with the same shape as `pstate` (R-2): the earlier hard-coded
  # NA_real_ threw them away and the T-3 footnote then blamed the engine.
  pick <- function(nm) {
    m <- sf[[nm]]
    if (is.null(m) || !is.matrix(m) || !identical(dim(m), dim(ps))) return(NULL)
    colnames(m) <- sf$states
    m
  }
  lo <- pick("lower"); hi <- pick("upper"); se <- pick("std.err")
  do.call(rbind, lapply(states, function(s) {
    if (!s %in% colnames(ps)) return(NULL)
    data.frame(from_state = from_state, time = sf$time, state = s, prob = ps[, s],
               se = if (is.null(se)) NA_real_ else se[, s],
               conf.low = if (is.null(lo)) NA_real_ else lo[, s],
               conf.high = if (is.null(hi)) NA_real_ else hi[, s], stringsAsFactors = FALSE)
  }))
}

.ms_hr_survival <- function(msd, cp, covars, subj_cov) {
  d <- merge(cp, subj_cov, by = "id", all.x = TRUE, sort = FALSE)
  d <- d[order(d$id, d$tstart), , drop = FALSE]
  d <- d[stats::complete.cases(d[, covars, drop = FALSE]), , drop = FALSE]
  fml <- stats::as.formula(sprintf("survival::Surv(tstart, tstop, event) ~ %s",
                                   paste(sprintf("`%s`", covars), collapse = " + ")))
  wmsgs <- character(0)
  fit <- withCallingHandlers(
    survival::coxph(fml, data = d, id = id, istate = istate),
    warning = function(w) {
      wmsgs <<- c(wmsgs, trimws(conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  s <- summary(fit)
  cf <- s$coefficients; ci <- s$conf.int
  out <- ms_new_hr()
  for (nm in rownames(cf)) {
    m <- regmatches(nm, regexec("^(.*)_([0-9]+):([0-9]+)$", nm))[[1]]
    if (length(m) != 4) next
    body <- m[2]; fi <- as.integer(m[3]); ti <- as.integer(m[4])
    cvar <- covars[which(vapply(covars, function(v) startsWith(body, v), logical(1)))]
    cvar <- if (length(cvar)) cvar[which.max(nchar(cvar))] else body
    lev <- substring(body, nchar(cvar) + 1)
    fs <- fit$states[fi]; ts <- fit$states[ti]
    out <- rbind(out, data.frame(
      covariate = cvar, level = if (nzchar(lev)) lev else "(per 1 unit)",
      from = fs, to = ts, transition = ms_trans_label(fs, ts),
      estimate = unname(ci[nm, "exp(coef)"]), ci_low = unname(ci[nm, "lower .95"]),
      ci_high = unname(ci[nm, "upper .95"]), p_value = unname(cf[nm, ncol(cf)]),
      reference = FALSE,
      degenerate = ms_hr_degenerate(unname(ci[nm, "exp(coef)"]), unname(ci[nm, "lower .95"]),
                                    unname(ci[nm, "upper .95"])),
      stringsAsFactors = FALSE))
  }
  list(hr = out, warnings = unique(wmsgs))
}

# ------------------------------------------------------------------ msm ----
# MS_CI_B: draws used by the SIMULATION-based interval routines (msm's
# ci = "normal", flexsurv's ci = TRUE). Both resample the fitted parameters
# from their asymptotic normal distribution; 200 draws put the Monte-Carlo
# error on a 95% interval endpoint well below the second decimal a probability
# table prints, at a cost of well under a second for msm. The number is
# reported in the T-3 footnote rather than left implicit.
MS_CI_B <- 200L

ms_fit_msm <- function(msd, covars, subj_cov, times, horizon, clock, qmatrix = NULL,
                       deathexact = NULL, grid_n = 100, want_ci = TRUE) {
  if (!requireNamespace("msm", quietly = TRUE)) .ms_stop("MS_MISSING_PACKAGE", "install.packages('msm')")
  if (identical(clock, "reset")) {
    .ms_stop("MS_MS_CLOCK_ENGINE", paste(
      "--ms-clock reset (semi-Markov) is not available for --engine msm: msm fits time-homogeneous",
      "(or piecewise-constant) Markov intensities on intermittently observed data. Declare",
      "--ms-clock forward, or supply exact transition times and use --engine flexsurv."))
  }
  p <- msd$panel
  nS <- length(msd$states)
  allowed <- !is.na(msd$tmat)
  if (is.null(qmatrix)) {
    Qi <- matrix(0, nS, nS)
    Qi[allowed] <- 1
    q <- tryCatch(msm::crudeinits.msm(state ~ time, id, data = p, qmatrix = Qi),
                  error = function(e) NULL)
    Q <- if (is.null(q)) { Qi[allowed] <- 0.25; Qi } else q
  } else {
    Q <- qmatrix
  }
  if (!is.null(subj_cov) && length(covars)) {
    p <- merge(p, subj_cov, by = "id", all.x = TRUE, sort = FALSE)
    p <- p[order(p$id, p$time), , drop = FALSE]
    p <- p[stats::complete.cases(p[, covars, drop = FALSE]), , drop = FALSE]
  }
  args <- list(formula = stats::as.formula("state ~ time"), subject = p$id, data = p, qmatrix = Q)
  if (!is.null(deathexact)) args$deathexact <- deathexact
  if (length(covars)) args$covariates <- stats::as.formula(paste("~", paste(sprintf("`%s`", covars), collapse = " + ")))
  fit <- do.call(msm::msm, args)
  tg <- .ms_grid(horizon, grid_n)
  tg <- sort(unique(c(tg, times)))
  occ_curve <- do.call(rbind, lapply(tg, function(tt) {
    if (tt <= 0) {
      P <- diag(1, nS)
    } else {
      P <- unclass(msm::pmatrix.msm(fit, t = tt))
    }
    .ms_occ_from_matrix(P, msd$states, tt)
  }))
  # R-2: msm's own pmatrix.msm(ci = "normal") returns L / U alongside the same
  # point estimates (verified bit-identical). It is computed at the REPORTED
  # times only -- see .ms_ci_merge().
  ci_rows <- NULL
  if (isTRUE(want_ci)) {
    ci_rows <- do.call(rbind, lapply(times[times > 0], function(tt) {
      pc <- tryCatch(msm::pmatrix.msm(fit, t = tt, ci = "normal", B = MS_CI_B), error = function(e) NULL)
      if (is.null(pc) || is.null(pc$L) || is.null(pc$U)) return(NULL)
      .ms_occ_from_matrix(unclass(pc$estimates), msd$states, tt, unclass(pc$L), unclass(pc$U))
    }))
  }
  occ_curve <- .ms_ci_merge(occ_curve, ci_rows)
  hr <- ms_new_hr()
  if (length(covars)) hr <- .ms_hr_msm(fit, msd)
  soj <- tryCatch(msm::sojourn.msm(fit), error = function(e) NULL)
  tot <- tryCatch(msm::totlos.msm(fit), error = function(e) NULL)
  qm <- tryCatch(unclass(msm::qmatrix.msm(fit, ci = "none")), error = function(e) NULL)
  list(engine = "msm", occ_curve = occ_curve, hr = hr, hr_warnings = character(0),
       extra = list(minus2loglik = fit$minus2loglik, sojourn = soj, totlos = tot, qmatrix = qm,
                    statetable = NULL),
       software = c("msm"),
       ci_method = sprintf(paste("normal-approximation simulation from the fitted intensities",
                                 "(msm::pmatrix.msm, ci = \"normal\", n = %d draws)"), MS_CI_B),
       estimator = "continuous-time Markov transition intensities (msm), panel / intermittently observed data")
}

.ms_hr_msm <- function(fit, msd) {
  hz <- tryCatch(msm::hazard.msm(fit), error = function(e) NULL)
  if (is.null(hz)) return(ms_new_hr())
  out <- ms_new_hr()
  for (cv in names(hz)) {
    m <- hz[[cv]]
    for (rn in rownames(m)) {
      k <- regmatches(rn, regexec("^State ([0-9]+) - State ([0-9]+)$", rn))[[1]]
      if (length(k) != 3) next
      fs <- msd$states[as.integer(k[2])]; ts <- msd$states[as.integer(k[3])]
      out <- rbind(out, data.frame(
        covariate = cv, level = "(per 1 unit / vs reference)", from = fs, to = ts,
        transition = ms_trans_label(fs, ts), estimate = unname(m[rn, "HR"]),
        ci_low = unname(m[rn, "L"]), ci_high = unname(m[rn, "U"]), p_value = NA_real_,
        reference = FALSE,
        degenerate = ms_hr_degenerate(unname(m[rn, "HR"]), unname(m[rn, "L"]), unname(m[rn, "U"])),
        stringsAsFactors = FALSE))
    }
  }
  out
}

# ------------------------------------------------------------- flexsurv ----
ms_fit_flexsurv <- function(msd, covars, subj_cov, times, horizon, clock, dist = "weibull",
                            grid_n = 60, sim_m = 1000, seed = 20250814, want_ci = TRUE) {
  if (!requireNamespace("flexsurv", quietly = TRUE)) .ms_stop("MS_MISSING_PACKAGE", "install.packages('flexsurv')")
  lg <- msd$long
  if (!is.null(subj_cov) && length(covars)) {
    lg <- merge(lg, subj_cov, by = "id", all.x = TRUE, sort = FALSE)
    lg <- lg[order(lg$id, lg$Tstart, lg$to), , drop = FALSE]
    lg <- lg[stats::complete.cases(lg[, covars, drop = FALSE]), , drop = FALSE]
  }
  bad <- lg$Tstop <= lg$Tstart
  if (any(bad)) lg$Tstop[bad] <- lg$Tstart[bad] + max(1e-9, 1e-9 * max(lg$Tstop, na.rm = TRUE))
  lg$time <- lg$Tstop - lg$Tstart
  lg$trans <- factor(lg$trans)
  anc <- setdiff(flexsurv::flexsurv.dists[[dist]]$pars, flexsurv::flexsurv.dists[[dist]]$location)
  lhs <- if (identical(clock, "reset")) "survival::Surv(time, status)" else "survival::Surv(Tstart, Tstop, status)"
  # The REPORTED times get their own pmatrix call, in exactly the form the
  # flexsurv vignette uses (anchor C: `pmatrix.fs(cfwei, t = c(5, 10), trans =
  # tmat)`). Folding them into the dense figure grid instead shifts the ODE
  # solver's path and moves the seventh decimal, which is inside the estimator
  # but outside the PACK's 1e-6 probability tolerance.
  tg_fig <- .ms_grid(horizon, grid_n)
  tg_fig <- setdiff(tg_fig[tg_fig > 0], times)
  tg <- times[times > 0]
  set.seed(seed)
  if (!length(covars)) {
    # No covariates: the JOINT model `~ trans + <anc>(trans)` is the exact form
    # of the flexsurv vignette's own clock-forward Weibull example (anchor C).
    # A per-transition fmsm refit is mathematically equivalent but only agrees
    # to optimiser tolerance (~1e-5), which would miss the anchor's 1e-6
    # probability tolerance -- so the joint model is used whenever it applies.
    rhs <- paste(c("trans", if (length(anc)) sprintf("%s(trans)", anc)), collapse = " + ")
    fit <- flexsurv::flexsurvreg(stats::as.formula(paste(lhs, "~", rhs)), data = lg, dist = dist)
    if (identical(clock, "reset")) {
      P <- lapply(tg, function(tt) flexsurv::pmatrix.simfs(fit, trans = msd$tmat, t = tt, M = sim_m))
      Pf <- lapply(tg_fig, function(tt) flexsurv::pmatrix.simfs(fit, trans = msd$tmat, t = tt, M = sim_m))
    } else {
      P <- flexsurv::pmatrix.fs(fit, t = tg, trans = msd$tmat)
      if (length(tg) == 1) P <- list(P)
      Pf <- if (length(tg_fig)) flexsurv::pmatrix.fs(fit, t = tg_fig, trans = msd$tmat) else list()
      if (length(tg_fig) == 1) Pf <- list(Pf)
    }
    hr <- ms_new_hr()
  } else {
    ks <- sort(unique(as.integer(as.character(lg$trans))))
    mods <- lapply(ks, function(k) {
      sub <- lg[as.integer(as.character(lg$trans)) == k, , drop = FALSE]
      flexsurv::flexsurvreg(stats::as.formula(paste(lhs, "~", paste(sprintf("`%s`", covars), collapse = " + "))),
                            data = sub, dist = dist)
    })
    fit <- do.call(flexsurv::fmsm, c(mods, list(trans = msd$tmat)))
    nd <- .ms_reference_newdata(lg, covars)
    if (identical(clock, "reset")) {
      P <- lapply(tg, function(tt) flexsurv::pmatrix.simfs(fit, trans = msd$tmat, t = tt, M = sim_m, newdata = nd))
      Pf <- lapply(tg_fig, function(tt) flexsurv::pmatrix.simfs(fit, trans = msd$tmat, t = tt, M = sim_m, newdata = nd))
    } else {
      P <- lapply(tg, function(tt) flexsurv::pmatrix.fs(fit, t = tt, trans = msd$tmat, newdata = nd))
      Pf <- lapply(tg_fig, function(tt) flexsurv::pmatrix.fs(fit, t = tt, trans = msd$tmat, newdata = nd))
    }
    hr <- .ms_hr_flexsurv(mods, ks, msd, covars)
  }
  occ_curve <- do.call(rbind, c(
    list(.ms_occ_from_matrix(diag(1, length(msd$states)), msd$states, 0)),
    lapply(seq_along(tg_fig), function(i) .ms_occ_from_matrix(as.matrix(Pf[[i]]), msd$states, tg_fig[i])),
    lapply(seq_along(tg), function(i) .ms_occ_from_matrix(as.matrix(P[[i]]), msd$states, tg[i]))))
  occ_curve <- occ_curve[order(occ_curve$from_state, occ_curve$state, occ_curve$time), , drop = FALSE]
  # R-2: the intervals are harvested by a SEPARATE ci = TRUE call rather than
  # by adding ci = TRUE to the call above, so the point estimates keep the
  # exact call form the vignette (and anchor C) use -- the S2 worklog's
  # defect 2 is the standing evidence that touching that call's shape moves
  # the seventh decimal.
  ci_rows <- NULL
  if (isTRUE(want_ci) && length(tg)) {
    ci_rows <- do.call(rbind, lapply(seq_along(tg), function(i) {
      pc <- tryCatch({
        if (identical(clock, "reset")) {
          if (length(covars)) flexsurv::pmatrix.simfs(fit, trans = msd$tmat, t = tg[i], M = sim_m,
                                                      newdata = nd, ci = TRUE, B = MS_CI_B)
          else flexsurv::pmatrix.simfs(fit, trans = msd$tmat, t = tg[i], M = sim_m, ci = TRUE, B = MS_CI_B)
        } else if (length(covars)) {
          flexsurv::pmatrix.fs(fit, t = tg[i], trans = msd$tmat, newdata = nd, ci = TRUE, B = MS_CI_B)
        } else {
          flexsurv::pmatrix.fs(fit, t = tg[i], trans = msd$tmat, ci = TRUE, B = MS_CI_B)
        }
      }, error = function(e) NULL)
      if (is.null(pc)) return(NULL)
      m <- if (is.list(pc) && !is.matrix(pc)) pc[[1]] else pc
      lo <- attr(m, "lower"); hi <- attr(m, "upper")
      if (is.null(lo) || is.null(hi)) return(NULL)
      .ms_occ_from_matrix(as.matrix(unclass(m)), msd$states, tg[i], lo, hi)
    }))
  }
  occ_curve <- .ms_ci_merge(occ_curve, ci_rows)
  list(engine = "flexsurv", occ_curve = occ_curve, hr = hr, hr_warnings = character(0),
       extra = list(dist = dist, clock = clock, sim_m = if (identical(clock, "reset")) sim_m else NA_integer_),
       software = c("flexsurv"),
       ci_method = sprintf(paste("normal-approximation simulation from the fitted transition",
                                 "distributions (flexsurv, ci = TRUE, n = %d draws)"), MS_CI_B),
       estimator = sprintf("flexible parametric %s transition distributions (flexsurv, clock-%s)", dist, clock))
}

# .ms_reference_newdata(): the covariate profile the flexsurv covariate route
# predicts at (WP-F1.4): the mean of each numeric covariate and the first level
# of each factor, taken over SUBJECTS (the first long-format row of each id),
# not over long-format rows -- a subject with several transition rows would
# otherwise count several times in the mean. Covariates are subject-level
# (they are merged in by id), so the first row carries the subject's value.
.ms_reference_newdata <- function(lg, covars) {
  if ("id" %in% names(lg)) lg <- lg[!duplicated(lg$id), , drop = FALSE]
  nd <- lapply(covars, function(v) {
    x <- lg[[v]]
    if (is.numeric(x)) mean(x, na.rm = TRUE) else factor(levels(factor(x))[1], levels = levels(factor(x)))
  })
  names(nd) <- covars
  as.data.frame(nd, stringsAsFactors = FALSE)
}

.ms_hr_flexsurv <- function(mods, ks, msd, covars) {
  out <- ms_new_hr()
  tr_from <- character(0); tr_to <- character(0)
  for (i in seq_len(nrow(msd$tmat))) for (j in seq_len(ncol(msd$tmat))) {
    k <- msd$tmat[i, j]
    if (!is.na(k)) { tr_from[as.character(k)] <- msd$states[i]; tr_to[as.character(k)] <- msd$states[j] }
  }
  for (a in seq_along(ks)) {
    k <- as.character(ks[a]); m <- mods[[a]]
    cf <- m$res.t
    keep <- setdiff(rownames(cf), m$dlist$pars)
    for (nm in keep) {
      raw <- gsub("`", "", nm, fixed = TRUE)
      cvar <- covars[which(vapply(covars, function(v) startsWith(raw, v), logical(1)))]
      cvar <- if (length(cvar)) cvar[which.max(nchar(cvar))] else raw
      lev <- substring(raw, nchar(cvar) + 1)
      out <- rbind(out, data.frame(
        covariate = cvar, level = if (nzchar(lev)) lev else "(per 1 unit)",
        from = tr_from[[k]], to = tr_to[[k]], transition = ms_trans_label(tr_from[[k]], tr_to[[k]]),
        estimate = exp(unname(cf[nm, "est"])), ci_low = exp(unname(cf[nm, "L95%"])),
        ci_high = exp(unname(cf[nm, "U95%"])), p_value = NA_real_,
        reference = FALSE,
        degenerate = ms_hr_degenerate(exp(unname(cf[nm, "est"])), exp(unname(cf[nm, "L95%"])),
                                      exp(unname(cf[nm, "U95%"]))),
        stringsAsFactors = FALSE))
    }
  }
  out
}

# =========================================================================
# 5. Derived quantities
# =========================================================================

# ms_occ_at(): read the occupation-probability curve at the requested times.
# Step curves (Aalen-Johansen) are read by carrying the last value forward;
# smooth parametric curves are evaluated on a grid that already contains the
# requested times exactly, so the same "last value at or before t" rule is
# exact for them too.
ms_occ_at <- function(occ_curve, times) {
  out <- ms_new_occ()
  for (fs in unique(occ_curve$from_state)) {
    a <- occ_curve[occ_curve$from_state == fs, , drop = FALSE]
    for (st in unique(a$state)) {
      b <- a[a$state == st, , drop = FALSE]
      b <- b[order(b$time), , drop = FALSE]
      for (tt in times) {
        ix <- which(b$time <= tt + 1e-12)
        if (!length(ix)) {
          out <- rbind(out, data.frame(from_state = fs, time = tt, state = st,
                                       prob = if (identical(st, fs)) 1 else 0, se = NA_real_,
                                       conf.low = NA_real_, conf.high = NA_real_, stringsAsFactors = FALSE))
          next
        }
        i <- ix[length(ix)]
        out <- rbind(out, data.frame(from_state = fs, time = tt, state = st, prob = b$prob[i],
                                     se = b$se[i], conf.low = b$conf.low[i], conf.high = b$conf.high[i],
                                     stringsAsFactors = FALSE))
      }
    }
  }
  out
}

# ms_rowsum_check(): G-1 -- at any (starting state, time) the probabilities of
# being in each state must sum to 1. Structural identity, tolerance 1e-9
# (PACK sec 5's tolerance table: "this is a structural identity, not an
# estimate; if it does not hold the engine is wrong").
ms_rowsum_check <- function(occ, tol = 1e-9) {
  key <- paste(occ$from_state, occ$time, sep = "\r")
  s <- tapply(occ$prob, key, sum)
  dev <- abs(s - 1)
  list(max_dev = if (length(dev)) max(dev, na.rm = TRUE) else 0, ok = all(dev <= tol, na.rm = TRUE),
       n_checked = length(s), tol = tol)
}

# ms_los(): T-4 -- restricted expected length of stay, the integral of each
# state's occupation-probability curve over [0, horizon].
#
# Caliber declaration (PACK T-4 makes this mandatory: "S2 must explicitly
# declare the convention chosen and state it in the footnote -- both are found
# in the corpus, and not declaring it is the common source of numbers that do
# not add up"): time after entry into an ABSORBING state is accrued to that
# absorbing state, so the state-wise times sum to the horizon exactly. The
# alternative convention (stop the clock at absorption, so the times sum to
# the restricted mean survival) is available as --los-caliber alive.
ms_los <- function(occ_curve, horizon, from_state, caliber = "full", absorbing = character(0),
                   step = TRUE) {
  a <- occ_curve[occ_curve$from_state == from_state, , drop = FALSE]
  states <- unique(a$state)
  res <- data.frame(state = states, los = NA_real_, stringsAsFactors = FALSE)
  for (i in seq_along(states)) {
    b <- a[a$state == states[i], , drop = FALSE]
    b <- b[order(b$time), , drop = FALSE]
    b <- b[b$time <= horizon + 1e-12, , drop = FALSE]
    # The integral must start at time 0, not at the first time the estimator
    # happens to return. survfit()'s multistate curve begins at the first
    # observed event time, and integrating only from there silently drops the
    # whole interval [0, t_first] -- which breaks the sum-to-horizon identity
    # (verified: it lost 19.7 of 80 units on the survival package's own NAFLD
    # example, whose time scale is age). At time 0 everyone is in the starting
    # state by construction.
    ind <- if (identical(states[i], from_state)) 1 else 0
    tt <- c(0, b$time, horizon)
    pp <- c(ind, b$prob, if (nrow(b)) b$prob[nrow(b)] else ind)
    o <- order(tt); tt <- tt[o]; pp <- pp[o]
    keep <- !duplicated(tt)
    tt <- tt[keep]; pp <- pp[keep]
    if (length(tt) < 2) { res$los[i] <- 0; next }
    dt <- diff(tt)
    # `step` (Aalen-Johansen, mstate/survival): the curve is piecewise
    # constant between jump times, so the left-constant rule is EXACT.
    # Trapezoid on the same curve would smear each jump backwards -- harmless
    # when the jumps are dense, badly wrong across one long jump-free stretch
    # such as [0, first event time]. `!step` (msm/flexsurv): the curve is
    # smooth and evaluated on a regular grid, where trapezoid is the better
    # rule. Either rule preserves the sum-to-horizon identity exactly, because
    # both are linear in p and the state-wise probabilities sum to 1 at every
    # evaluated time.
    res$los[i] <- if (step) sum(dt * pp[-length(pp)]) else sum(dt * (pp[-length(pp)] + pp[-1]) / 2)
  }
  if (identical(caliber, "alive")) res <- res[!res$state %in% absorbing, , drop = FALSE]
  res
}

# ms_markov_test(): V-4 -- optional, never forced. The corpus tests the Markov
# assumption in exactly 1 of 28 papers (42640878, markovMSM::AUC.test, which
# REJECTED it), so the PACK's ruling is "do not force the test, but force the
# time-scale declaration and provide the switch". markovMSM is not on CRAN's
# default install path here, so the switch gives a typed refusal that names the
# package and the fallback rather than silently skipping.
ms_markov_test <- function(msd, times) {
  if (!requireNamespace("markovMSM", quietly = TRUE)) {
    .ms_stop("MS_MISSING_PACKAGE", paste(
      "--test-markov needs the 'markovMSM' package (AUC.test), which is not installed:",
      "install.packages('markovMSM'). This is the only implementation with a worked precedent in this",
      "module's exemplar corpus (PMID 42640878). Without it, declare the time scale with --ms-clock and",
      "note that state OCCUPATION probabilities -- this module's default figure -- stay consistent even",
      "when the Markov assumption fails, while TRANSITION probabilities from an intermediate state do",
      "not (PMID 40315144)."))
  }
  if (is.null(msd$long) || !nrow(msd$long)) {
    .ms_stop("MS_MS_ENGINE_SHAPE", paste(
      "--test-markov needs exact transition times: markovMSM::AUC.test compares the Aalen-Johansen",
      "estimator with its landmark version, both of which are built from a mstate long-format table.",
      "Panel data (--ms-time/--ms-state) cannot supply one."))
  }
  lg <- msd$long
  # Three things AUC.test needs that a bare data.frame does not have, all read
  # off its own source:
  #  1. class(data)[1] == "msdata" and attr(data, "trans") -- its first line is
  #     `if (class(db_long)[1] != "msdata") stop(...)`, and every internal call
  #     (LMAJ2, msfit) reads the trans attribute. .ms_hr_mstate() already sets
  #     both; this branch used to hand over a plain data.frame and died.
  #  2. `to` is the NUMBER OF STATES, not a transition number: the function
  #     slices `resAJf[, 2:(j + 1)]`, i.e. pstate1..pstate_j. The old
  #     max(tmat) + 1 happened to be a transition count plus one.
  #  3. subject ids 1..n: the bootstrap inside AUC.test draws
  #     `pos <- sample.int(n1, n1, replace = TRUE)` and then subsets with
  #     `db_long$id %in% pos2[i4]`, so any other id labelling silently
  #     resamples nothing.
  db <- data.frame(id = match(lg$id, unique(lg$id)), from = lg$from, to = lg$to, trans = lg$trans,
                   Tstart = lg$Tstart, Tstop = lg$Tstop, time = lg$time, status = lg$status)
  db <- db[order(db$id, db$Tstart, db$to), , drop = FALSE]
  rownames(db) <- NULL
  class(db) <- c("msdata", "data.frame")
  attr(db, "trans") <- msd$tmat
  ts <- sort(unique(times[times > 0 & times < max(db$Tstop, na.rm = TRUE)]))
  if (!length(ts)) .ms_stop("MS_INVALID_PARAMETER", paste(
    "--test-markov needs at least one --ms-timepoints value strictly inside the follow-up range;",
    "the landmark estimator has nothing to compare against outside it."))
  res <- markovMSM::AUC.test(data = db, times = ts, from = 1, to = length(msd$states),
                             type = "local", replicas = 10, tmat = msd$tmat)
  lt <- res$localTest
  pv <- if (is.null(lt)) numeric(0) else suppressWarnings(as.numeric(unlist(lt[, -1, drop = FALSE])))
  pv <- pv[is.finite(pv)]
  list(result = res, times = ts, p_values = pv,
       min_p = if (length(pv)) min(pv) else NA_real_,
       n_tests = length(pv),
       # V-4 ruling 3: the corpus's only worked precedent (42640878) REJECTED
       # the assumption and said so in one sentence. "Rejected" here means any
       # local test at the conventional 5% level, which is the same reading
       # AUC.test's own print method invites.
       holds = if (length(pv)) all(pv >= 0.05) else NA)
}

# ms_resample(): draw a subject-level bootstrap replicate. PACK W1 M-6 is
# explicit that the intervals on occupation probabilities and mean length of
# stay come from "bootstrapping", and the unit resampled is the SUBJECT -- so a
# subject drawn twice must appear twice, under two distinct ids. Subsetting
# with `id %in% sample(...)` (which is what ms_subset() does, correctly, for
# group splitting) would silently collapse the duplicates and produce a
# subsample rather than a bootstrap.
.ms_dup_rows <- function(df, ids, id_col = "id") {
  by_id <- split(seq_len(nrow(df)), df[[id_col]])
  key <- as.character(ids)
  keep <- key %in% names(by_id)
  key <- key[keep]
  if (!length(key)) return(df[0, , drop = FALSE])
  idx <- by_id[key]
  out <- df[unlist(idx, use.names = FALSE), , drop = FALSE]
  out[[id_col]] <- rep(seq_along(key), lengths(idx))
  rownames(out) <- NULL
  out
}

ms_resample <- function(msd, ids) {
  out <- msd
  if (!is.null(msd$panel)) {
    out$panel <- .ms_dup_rows(msd$panel, ids)
    out$panel <- out$panel[order(out$panel$id, out$panel$time), , drop = FALSE]
  }
  if (!is.null(msd$cp)) {
    out$cp <- .ms_dup_rows(msd$cp, ids)
    out$cp <- out$cp[order(out$cp$id, out$cp$tstart), , drop = FALSE]
  }
  if (!is.null(msd$long)) {
    out$long <- .ms_dup_rows(msd$long, ids)
    out$long <- out$long[order(out$long$id, out$long$Tstart, out$long$to), , drop = FALSE]
  }
  out$n_subjects <- length(ids)
  out
}

# ms_is_competing_risks(): PACK appendix A.1 -- competing risks IS the
# degenerate multistate structure (a single transient state, every other state
# absorbing, no return). Detected so the guard report can point the user at
# the csHR/sdHR half of this same module instead of leaving them to discover
# that the two halves overlap.
ms_is_competing_risks <- function(msd) {
  length(msd$transient) == 1 && length(msd$absorbing) >= 2 && msd$n_trans == length(msd$absorbing)
}
