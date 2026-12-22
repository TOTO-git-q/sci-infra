# tde_ms.R -- multi-state route (state occupation, attributable excess length
# of stay) and the population attributable fraction route for the
# time-dependent-exposure module.
#
# Spec: research/phase3/P3-time-dependent-exposure.md sections 7.6 and 7.7.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# House rulings taken where the spec left a choice (each marked RULING):
#   RULING-5  The standardized no-exposure risk R_0(t) of the association PAF
#             is the Aalen-Johansen death probability of the SAME fitted
#             multi-state history with the admission-to-exposure transition
#             deleted, i.e.
#                 S0(t)  = prod_{u<=t} (1 - dA_02(u) - dA_03(u))
#                 R_0(t) = sum_{u<=t} S0(u-) dA_03(u)
#             computed from the Nelson-Aalen increments etm already returns in
#             $delta.na. This is the multi-state attributable-fraction
#             construction of Schumacher 2007 / von Cube 2019, it preserves the
#             observed covariate distribution by being marginal and
#             nonparametric, and it is NOT an HR substituted into a
#             baseline-exposure PAF formula (spec sec 10's landmine).
#             The `AF` and `graphPAF` packages are absent in the verified
#             environment and are documented conceptual comparators only; they
#             are never silently substituted (spec sec 3 and MUST note in 7.7).
#   RULING-6  Causal PAF uses discrete update intervals of one declared time
#             unit. Stabilized inverse-probability-of-censoring weights come
#             from two pooled logistic models for the per-interval hazard of
#             acquiring the exposure (numerator: time only; denominator: time
#             plus the declared time-varying confounders and baseline
#             covariates), and the no-exposure risk is a weighted
#             Aalen-Johansen death probability on the censor-at-exposure data.
#   RULING-7  etm's $delta.na array carries no dimnames, so transitions are
#             indexed POSITIONALLY against the state-name vector passed to
#             etm() (verified: 4-state c("0","1","2","3") gives 0->2 at [1,3,]
#             and 0->3 at [1,4,]). Never index it by character.

# ============================================================================
# 1. Multi-state transition data in etm long format (RULING-2 in tde_core.R)
# ============================================================================

#' Build etm long-format transition rows from the frozen base cohort.
#' Four-state topology (cause-specific mode):
#'   0 admission/unexposed -> 1 complication/exposed
#'   0 -> 2 discharge alive, 0 -> 3 death, 1 -> 2, 1 -> 3
#' Three-state topology (collapsed terminal mode):
#'   0 -> 1 complication, 0 -> 2 exit, 1 -> 2 exit
#' No backward transition is ever emitted.
#' `horizon` administratively censors the multi-state history at the requested
#' time BEFORE any transition row is emitted: a stay still in hospital at the
#' horizon exits as censored, and an onset after the horizon never happened.
#' Passing the horizon only to the Methods sentence, and never to the
#' estimator, made --los-horizon a silent no-op (gate blocker 3).
tde_apply_horizon <- function(base, horizon) {
  if (is.null(horizon) || !is.finite(horizon) || horizon <= 0) return(base)
  if (horizon >= max(base$t_exit, na.rm = TRUE)) return(base)
  b <- base
  late_onset <- is.finite(b$t_onset) & b$t_onset > horizon
  b$t_onset[late_onset] <- NA_real_
  b$exposure_class[late_onset & b$exposure_class == "incident"] <- "never"
  b$ever_exposed <- as.integer(b$exposure_class == "incident")
  cut <- b$t_exit > horizon
  b$t_exit[cut] <- horizon
  b$terminal_code[cut] <- 0L
  b$death[cut] <- 0L
  b$discharge[cut] <- 0L
  b$exit_any[cut] <- 0L
  b
}

tde_ms_long <- function(base, terminal_mode, horizon = NULL) {
  base <- tde_apply_horizon(base, horizon)
  # Prevalent (day-0) exposure is excluded from the incident-exposure
  # multi-state, cLOS and time-dependent PAF branches (spec sec 1.1). Keeping
  # such a stay would silently enter it in state 0 as if it had never been
  # exposed, which is exactly the misclassification this module exists to
  # prevent (a real defect found while building this: the prevalent stays were
  # being counted as never exposed in the cLOS topology).
  base <- base[base$exposure_class != "prevalent", , drop = FALSE]
  four <- identical(terminal_mode, "cause_specific")
  ids <- character(0); from <- character(0); to <- character(0); tm <- numeric(0)
  inc <- is.finite(base$t_onset) & base$exposure_class == "incident"
  # 0 -> 1 rows
  if (any(inc)) {
    ids <- c(ids, base$id[inc]); from <- c(from, rep("0", sum(inc)))
    to <- c(to, rep("1", sum(inc))); tm <- c(tm, base$t_onset[inc])
  }
  # terminal rows
  fr <- ifelse(inc, "1", "0")
  if (four) {
    tostate <- ifelse(base$terminal_code == 0L, "cens",
                      ifelse(base$terminal_code == 1L, "3", "2"))
  } else {
    tostate <- ifelse(base$terminal_code == 0L, "cens", "2")
  }
  ids <- c(ids, base$id); from <- c(from, fr); to <- c(to, tostate); tm <- c(tm, base$t_exit)
  lf <- data.frame(id = ids, from = from, to = to, time = tm, stringsAsFactors = FALSE)
  lf <- lf[order(lf$id, lf$time), , drop = FALSE]
  rownames(lf) <- NULL
  states <- if (four) c("0", "1", "2", "3") else c("0", "1", "2")
  lf$from <- factor(lf$from, levels = utils::head(states, 2L))
  lf$to <- factor(lf$to, levels = c(states[-1], "cens"))
  attr(lf, "states") <- states
  lf
}

tde_ms_tra <- function(states) {
  k <- length(states)
  tra <- matrix(FALSE, k, k)
  tra[1, 2:k] <- TRUE
  tra[2, 3:k] <- TRUE
  tra
}

#' The horizon is applied upstream in tde_ms_long(); this function fits the
#' estimator on whatever history it is handed.
tde_etm_fit <- function(lf) {
  states <- attr(lf, "states")
  tra <- tde_ms_tra(states)
  # delta.na is left at the etm default (TRUE): clos() requires the
  # Nelson-Aalen increments and refuses to run without them, and this matches
  # the package's own clos() example exactly.
  tp <- tryCatch(etm::etm(lf, states, tra, "cens", s = 0), error = function(e) e)
  if (inherits(tp, "error")) return(list(ok = FALSE, error = conditionMessage(tp)))
  list(ok = TRUE, etm = tp, states = states, tra = tra)
}

# ============================================================================
# 2. State occupation and absolute (Aalen-Johansen) probabilities
# ============================================================================

tde_state_occupation <- function(fit, state_labels) {
  tp <- fit$etm; states <- fit$states
  tms <- tp$time
  rows <- lapply(states, function(s) {
    p <- as.numeric(etm::trprob(tp, paste("0", s), tms))
    data.frame(time = tms, state = s, state_label = state_labels[[s]],
               probability = p, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Complementary log-log interval for a state-occupation probability, with a
#' clipped Wald fallback at the boundaries where log(-log(p)) is undefined.
.tde_prob_ci <- function(p, v, z) {
  lo <- rep(NA_real_, length(p)); hi <- lo
  good <- is.finite(p) & is.finite(v) & v > 0 & p > 0 & p < 1
  if (any(good)) {
    se <- sqrt(v[good]) / (p[good] * abs(log(p[good])))
    ll <- log(-log(p[good]))
    a <- exp(-exp(ll + z * se)); b <- exp(-exp(ll - z * se))
    lo[good] <- pmin(a, b); hi[good] <- pmax(a, b)
  }
  wald <- !good & is.finite(p) & is.finite(v) & v >= 0
  if (any(wald)) {
    lo[wald] <- pmax(0, p[wald] - z * sqrt(v[wald]))
    hi[wald] <- pmin(1, p[wald] + z * sqrt(v[wald]))
  }
  list(lo = lo, hi = hi)
}

#' Aalen-Johansen probability of each state at requested time points, with the
#' interval every exemplar prints alongside a point-in-time absolute risk
#' (etm::trcov() on the same fitted object; exemplar divergence 1).
tde_absolute_probabilities <- function(fit, timepoints, state_labels, alpha = 0.05) {
  tp <- fit$etm; states <- fit$states; tms <- tp$time
  z <- stats::qnorm(1 - alpha / 2)
  rows <- list()
  for (t in timepoints) {
    i <- suppressWarnings(max(which(tms <= t)))
    for (s in states) {
      tr <- paste("0", s)
      p <- if (is.finite(i) && i >= 1) as.numeric(etm::trprob(tp, tr, tms))[i] else NA_real_
      v <- if (is.finite(i) && i >= 1)
        suppressWarnings(tryCatch(as.numeric(etm::trcov(tp, tr, tms))[i],
                                  error = function(e) NA_real_)) else NA_real_
      ci <- .tde_prob_ci(p, v, z)
      rows[[length(rows) + 1]] <- data.frame(
        time = t, state = s, state_label = state_labels[[s]],
        probability = p, ci_low = ci$lo, ci_high = ci$hi,
        variance = v, stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

tde_at_risk_counts <- function(fit, timepoints) {
  tp <- fit$etm; tms <- tp$time
  nr <- tp$n.risk
  vapply(timepoints, function(t) {
    i <- suppressWarnings(max(which(tms <= t)))
    if (!is.finite(i) || i < 1) return(NA_integer_)
    as.integer(sum(nr[i, ]))
  }, integer(1))
}

# ============================================================================
# 3. Attributable excess length of stay (cLOS) with whole-patient bootstrap
# ============================================================================

tde_clos_point <- function(fit) {
  cl <- tryCatch(etm::clos(fit$etm), error = function(e) e)
  if (inherits(cl, "error")) return(list(ok = FALSE, error = conditionMessage(cl)))
  four <- length(fit$states) == 4L
  list(ok = TRUE, total = as.numeric(cl$e.phi),
       discharge = if (four) as.numeric(cl$e.phi2) else NA_real_,
       death = if (four) as.numeric(cl$e.phi3) else NA_real_,
       obj = cl)
}

# ---- whole-patient resampling (MUST-24) -------------------------------------
# Resample IDs with replacement and give every draw a unique bootstrap ID, so a
# patient selected twice keeps two complete, separately identified event
# histories. Resampling long rows would destroy within-patient ordering
# (spec sec 10).
#
# The row indices of each patient are precomputed once. The first version
# rescanned the whole cohort for every draw (which(base$id == draw[j]) inside a
# loop over N ids), which is quadratic in N per replicate and made a production
# 1000-replicate run take tens of minutes on 400 patients.
tde_boot_index <- function(base) split(seq_len(nrow(base)), base$id)

tde_boot_draw <- function(base, idx_by_id, ids) {
  draw <- sample(ids, length(ids), replace = TRUE)
  picked <- idx_by_id[draw]
  idx <- unlist(picked, use.names = FALSE)
  bb <- base[idx, , drop = FALSE]
  # the ORIGINAL id is kept alongside the unique bootstrap id so a measured
  # time-varying confounder history can still be looked up for a patient drawn
  # more than once
  bb$.src_id <- bb$id
  bb$id <- rep(sprintf("b%06d", seq_along(draw)), lengths(picked))
  bb
}

tde_clos_boot <- function(base, terminal_mode, B, seed, horizon = NULL) {
  set.seed(seed)
  ids <- unique(base$id)
  idx_by_id <- tde_boot_index(base)
  tot <- rep(NA_real_, B); dis <- rep(NA_real_, B); dea <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    bb <- tde_boot_draw(base, idx_by_id, ids)
    lf <- tde_ms_long(bb, terminal_mode, horizon)
    f <- tde_etm_fit(lf)
    if (!isTRUE(f$ok)) next
    cl <- tryCatch(etm::clos(f$etm), error = function(e) NULL)
    if (is.null(cl)) next
    tot[b] <- as.numeric(cl$e.phi)
    if (length(f$states) == 4L) { dis[b] <- as.numeric(cl$e.phi2); dea[b] <- as.numeric(cl$e.phi3) }
  }
  ok_n <- sum(is.finite(tot))
  list(requested = B, successful = ok_n, seed = seed,
       total = tot, discharge = dis, death = dea,
       ci_method = "nonparametric percentile (2.5th, 97.5th)")
}

tde_boot_ci <- function(v, level = 0.95) {
  v <- v[is.finite(v)]
  if (!length(v)) return(c(NA_real_, NA_real_))
  a <- (1 - level) / 2
  unname(stats::quantile(v, probs = c(a, 1 - a), type = 7, na.rm = TRUE))
}

#' TD-16: bootstrap stability gate. Fewer than 80% finite replicates, or a
#' non-ordered interval, releases no confidence interval at all.
tde_check_bootstrap <- function(boot, label, qc, code = "TD-16", level = 0.95) {
  ok <- boot$successful >= ceiling(0.8 * boot$requested)
  ci <- tde_boot_ci(boot$total, level)
  ordered_ok <- all(is.finite(ci)) && ci[1] <= ci[2]
  if (!ok || !ordered_ok) {
    tde_qc_add(qc, code, "STOP", TRUE,
               sprintf("Only %d/%d bootstrap replicates were valid; no confidence interval was released.",
                       boot$successful, boot$requested),
               sprintf("The %s confidence interval is withheld; the point estimate is retained.", label),
               "MS_BOOTSTRAP_UNSTABLE")
    return(FALSE)
  }
  tde_qc_add(qc, code, "STOP", FALSE,
             sprintf("%d/%d bootstrap replicates were valid; the percentile confidence interval was released.",
                     boot$successful, boot$requested),
             sprintf("Whole-patient resampling, seed %s, %s.", format(boot$seed), boot$ci_method))
  TRUE
}

#' TD-15: administrative tail support at the requested cLOS horizon.
tde_check_los_horizon <- function(fit, horizon, base, time_unit, qc) {
  tms <- fit$etm$time
  n_at <- tde_at_risk_counts(fit, horizon)
  beyond <- horizon > max(tms, na.rm = TRUE)
  censored_tail <- mean(base$terminal_code == 0L)
  if (beyond || (is.finite(n_at) && n_at < 10) || censored_tail > 0.5) {
    tde_qc_add(qc, "TD-15", "WARN", TRUE,
               sprintf("The cLOS horizon %s has sparse or censored tail support; the estimate is reported with a support warning.",
                       format(horizon)),
               sprintf("%s stay(s) are still in the risk set at the last transition time at or before the horizon, and %d of the %d analysed stays (%.1f%%) end in administrative censoring rather than in a terminal event.",
                       if (is.finite(n_at)) format(n_at) else "0",
                       sum(base$terminal_code == 0L), nrow(base), 100 * censored_tail),
               "MS_LOS_TAIL_UNSUPPORTED")
    return(FALSE)
  }
  tde_qc_add(qc, "TD-15", "WARN", FALSE,
             sprintf("The cLOS horizon %s %s has adequate tail support (%s patient(s) still under observation).",
                     format(horizon), time_unit, format(n_at)),
             "No action required.", "MS_LOS_TAIL_UNSUPPORTED")
  TRUE
}

#' MUST-14: the immortal-time-biased comparator. Kept, labelled, never primary.
tde_naive_los <- function(base, covariates, time_unit, alpha = 0.05) {
  d <- base[base$exposure_class != "prevalent", , drop = FALSE]
  crude <- mean(d$t_exit[d$ever_exposed == 1L]) - mean(d$t_exit[d$ever_exposed == 0L])
  adj <- NA_real_; adj_lo <- NA_real_; adj_hi <- NA_real_
  if (length(covariates)) {
    fml <- stats::as.formula(sprintf("t_exit ~ ever_exposed + %s", paste(covariates, collapse = " + ")))
    fit <- tryCatch(stats::lm(fml, data = d), error = function(e) NULL)
    if (!is.null(fit) && "ever_exposed" %in% rownames(summary(fit)$coefficients)) {
      cf <- summary(fit)$coefficients["ever_exposed", ]
      adj <- unname(cf[1])
      zq <- stats::qnorm(1 - alpha / 2)
      adj_lo <- adj - zq * unname(cf[2]); adj_hi <- adj + zq * unname(cf[2])
    }
  }
  data.frame(
    comparator = "Biased baseline classification comparator",
    measure = sprintf("Difference in observed total length of stay (%s)", time_unit),
    n_ever_exposed = sum(d$ever_exposed == 1L), n_never_exposed = sum(d$ever_exposed == 0L),
    crude_difference = crude, adjusted_difference = adj,
    adjusted_ci_low = adj_lo, adjusted_ci_high = adj_hi,
    interpretation = "Immortal-time-biased; classification by eventual exposure status. Not an attributable effect.",
    stringsAsFactors = FALSE)
}

# ============================================================================
# 4. Population attributable fraction
# ============================================================================

#' Observed and standardized no-exposure death risk from one fitted etm object
#' (RULING-5 / RULING-7).
tde_paf_risks <- function(fit, timepoints) {
  tp <- fit$etm; tms <- tp$time
  four <- length(fit$states) == 4L
  if (!four) return(NULL)
  d02 <- as.numeric(tp$delta.na[1, 3, ])   # 0 -> 2 discharge alive
  d03 <- as.numeric(tp$delta.na[1, 4, ])   # 0 -> 3 in-hospital death
  s0 <- cumprod(1 - d02 - d03)
  s0_minus <- c(1, utils::head(s0, -1))
  r0_path <- cumsum(s0_minus * d03)
  robs_path <- as.numeric(etm::trprob(tp, "0 3", tms))
  vapply(timepoints, function(t) {
    i <- suppressWarnings(max(which(tms <= t)))
    if (!is.finite(i) || i < 1) return(c(NA_real_, NA_real_))
    c(robs_path[i], r0_path[i])
  }, numeric(2))
}

#' Association-scale time-dependent PAF (spec sec 7.7). Negative estimates are
#' retained, never clipped (MUST-18).
tde_paf_association <- function(base, terminal_mode, timepoints, B, seed, qc, alpha = 0.05) {
  if (!identical(terminal_mode, "cause_specific")) {
    tde_qc_add(qc, "TD-14b", "STOP", TRUE,
               "The event history does not support the requested multi-state topology: terminal cause is not recorded, so a mortality population attributable fraction cannot be identified.",
               "The PAF branch is refused.", "MS_TERMINAL_TYPE_MISSING")
    return(list(ok = FALSE, reason = "MS_TERMINAL_TYPE_MISSING"))
  }
  lf <- tde_ms_long(base, terminal_mode)
  f <- tde_etm_fit(lf)
  if (!isTRUE(f$ok)) return(list(ok = FALSE, reason = "MS_INVALID_MULTISTATE_TOPOLOGY"))
  rr <- tde_paf_risks(f, timepoints)
  robs <- rr[1, ]; r0 <- rr[2, ]
  zero <- !is.finite(robs) | robs <= 0
  if (all(zero)) {
    tde_qc_add(qc, "TD-18", "STOP", TRUE,
               sprintf("PAF is not identified at %s: the observed in-hospital death risk is zero at every requested time point.",
                       paste(format(timepoints), collapse = ", ")),
               "The association PAF branch is refused; no substituted zero or clipped value is returned.",
               "MS_PAF_ZERO_DENOMINATOR")
    return(list(ok = FALSE, reason = "MS_PAF_ZERO_DENOMINATOR"))
  }
  paf <- (robs - r0) / robs
  paf[zero] <- NA_real_

  set.seed(seed)
  ids <- unique(base$id)
  idx_by_id <- tde_boot_index(base)
  bmat <- matrix(NA_real_, nrow = B, ncol = length(timepoints))
  for (b in seq_len(B)) {
    bb <- tde_boot_draw(base, idx_by_id, ids)
    fb <- tde_etm_fit(tde_ms_long(bb, terminal_mode))
    if (!isTRUE(fb$ok)) next
    rb <- tryCatch(tde_paf_risks(fb, timepoints), error = function(e) NULL)
    if (is.null(rb)) next
    ro <- rb[1, ]; rz <- rb[2, ]
    v <- ifelse(is.finite(ro) & ro > 0, (ro - rz) / ro, NA_real_)
    bmat[b, ] <- v
  }
  succ <- colSums(is.finite(bmat))
  ci <- t(apply(bmat, 2, tde_boot_ci, level = 1 - alpha))
  bad <- succ < ceiling(0.8 * B)
  if (any(bad)) {
    tde_qc_add(qc, "TD-16b", "STOP", TRUE,
               sprintf("Only %d/%d bootstrap replicates were valid; no confidence interval was released.",
                       min(succ), B),
               "The association PAF confidence interval is withheld at the affected time points; point estimates are retained.",
               "MS_BOOTSTRAP_UNSTABLE")
    ci[bad, ] <- NA_real_
  } else {
    tde_qc_add(qc, "TD-16b", "STOP", FALSE,
               sprintf("%d/%d bootstrap replicates were valid at every requested time point; percentile confidence intervals were released.",
                       min(succ), B),
               sprintf("Whole-patient resampling, seed %s.", format(seed)))
  }
  tde_qc_add(qc, "TD-18", "STOP", FALSE,
             "PAF is identified at every requested time point: the observed in-hospital death risk is above zero and the standardized no-exposure risk is estimable.",
             "No action required.", "MS_PAF_ZERO_DENOMINATOR")
  list(ok = TRUE, estimand = "association", time = timepoints,
       observed_risk = robs, standardized_risk = r0, paf = paf,
       ci_low = ci[, 1], ci_high = ci[, 2],
       boot_successful = succ, boot_requested = B, seed = seed,
       hash = .tde_hash(list(t = timepoints, n = nrow(base), s = "assoc")))
}

# --------------------------------------------------------------- causal PAF --

.TDE_ASSUMPTION_FIELDS <- c("intervention", "consistency", "sequential_exchangeability",
                            "positivity", "informative_censoring", "model_adequacy")

# ============================================================================
# 4a. Measured time-varying confounder history (spec sec 1.5 / 7.7)
# ============================================================================

#' Read and validate the long-format confounder history supplied by
#' --tvc-data. One row per (id, time); `time` is elapsed time since admission
#' in the declared --time-unit.
tde_read_tvc_history <- function(path, id_col, tvc, time_unit) {
  if (!file.exists(path)) .tde_stop("MS_FILE_NOT_FOUND", path)
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = TRUE,
                       na.strings = c("NA", ""), fileEncoding = "UTF-8")
  need <- c(id_col, "time", tvc)
  miss <- setdiff(need, names(d))
  if (length(miss)) {
    .tde_stop("MS_MISSING_COLUMNS",
              sprintf("--tvc-data must contain the id column, a numeric 'time' column, and every declared time-varying confounder; missing: %s.",
                      paste(miss, collapse = ", ")))
  }
  out <- data.frame(id = trimws(as.character(d[[id_col]])),
                    time = suppressWarnings(as.numeric(d[["time"]])),
                    stringsAsFactors = FALSE)
  for (v in tvc) out[[v]] <- suppressWarnings(as.numeric(d[[v]]))
  bad <- !is.finite(out$time) | out$time < 0
  if (any(bad)) {
    .tde_stop("MS_INVALID_TIME_ORDER",
              sprintf("--tvc-data has %d row(s) whose 'time' is missing, negative, or not a finite number of %s since admission.",
                      sum(bad), time_unit))
  }
  out <- out[stats::complete.cases(out), , drop = FALSE]
  out <- out[order(out$id, out$time), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' MUST-16 / spec sec 1.5 sub-check: a declared time-varying confounder must
#' actually vary within a patient, and must not duplicate a baseline covariate.
#' Declaring a single baseline value per stay and calling it a time-varying
#' confounder fits the same column twice and leaves the weights degenerate
#' (gate major 6), so the causal branch is refused instead.
tde_tvc_history_check <- function(tvc, base, covariates, tvc_long = NULL) {
  if (!length(tvc)) {
    return(list(ok = FALSE, invariant = character(0), duplicated = character(0),
                reason = "no time-varying confounder was declared"))
  }
  invariant <- character(0)
  if (is.null(tvc_long) || !nrow(tvc_long)) {
    invariant <- tvc
  } else {
    for (v in tvc) {
      nd <- tapply(tvc_long[[v]], tvc_long$id, function(z) length(unique(z)))
      if (!any(is.finite(nd) & nd > 1)) invariant <- c(invariant, v)
    }
  }
  dup <- character(0)
  baseline <- if (!is.null(tvc_long) && nrow(tvc_long))
    tvc_long[!duplicated(tvc_long$id), , drop = FALSE] else NULL
  for (v in tvc) {
    bv <- if (!is.null(baseline) && v %in% names(baseline))
      baseline[[v]][match(base$id, baseline$id)] else base[[v]]
    if (is.null(bv)) next
    for (cv in covariates) {
      if (identical(cv, v)) next
      if (!cv %in% names(base)) next
      # only a numeric column can duplicate a numeric confounder; coercing a
      # factor here produced a "NAs introduced by coercion" warning
      if (!is.numeric(base[[cv]])) next
      if (isTRUE(all.equal(as.numeric(bv), as.numeric(base[[cv]]),
                           check.attributes = FALSE))) {
        dup <- c(dup, sprintf("%s duplicates the baseline covariate %s", v, cv))
      }
    }
  }
  ok <- !length(invariant) && !length(dup)
  reason <- paste(c(
    if (length(invariant))
      sprintf("no within-patient variation in %s", paste(invariant, collapse = ", ")),
    if (length(dup)) paste(unique(dup), collapse = "; ")), collapse = "; ")
  list(ok = ok, invariant = invariant, duplicated = unique(dup), reason = reason)
}

#' Precompute the last-observation-carried-forward value of every declared
#' confounder for every patient at every discrete update interval, once. The
#' bootstrap resamples whole patients, so this grid is invariant across
#' replicates and must never be rebuilt inside the loop.
tde_tvc_grid <- function(base, tvc_long, tvc, kmax) {
  ids <- base$id
  mat <- list()
  idx <- split(seq_len(nrow(tvc_long)), tvc_long$id)
  for (v in tvc) {
    m <- matrix(NA_real_, nrow = length(ids), ncol = kmax)
    for (i in seq_along(ids)) {
      rows <- idx[[ids[i]]]
      if (is.null(rows)) next
      tt <- tvc_long$time[rows]; vv <- tvc_long[[v]][rows]
      j <- findInterval(seq_len(kmax), tt)
      j[j < 1L] <- 1L
      m[i, ] <- vv[j]
    }
    mat[[v]] <- m
  }
  list(ids = ids, mat = mat, kmax = kmax)
}

#' TD-17 gate. Returns the parsed declaration or refuses the causal branch.
tde_causal_gate <- function(assumptions, intervention, time_varying_confounders, qc,
                            history = NULL) {
  a <- assumptions %||% list()
  if (!is.null(intervention) && nzchar(intervention)) a$intervention <- intervention
  missing <- .TDE_ASSUMPTION_FIELDS[vapply(.TDE_ASSUMPTION_FIELDS, function(f) {
    v <- a[[f]]
    is.null(v) || !nzchar(trimws(paste(as.character(v), collapse = " ")))
  }, logical(1))]
  if (!length(time_varying_confounders)) missing <- unique(c(missing, "time_varying_confounders"))
  if (length(missing)) {
    tde_qc_add(qc, "TD-17", "STOP", TRUE,
               "Causal PAF requires a specified intervention and declarations for consistency, sequential exchangeability, positivity, censoring, and model adequacy.",
               sprintf("Missing declaration(s): %s. The causal PAF branch is refused; the association route continues if requested.",
                       paste(missing, collapse = ", ")),
               "MS_PAF_CAUSAL_ASSUMPTIONS_MISSING")
    return(list(ok = FALSE, missing = missing))
  }
  if (!is.null(history) && !isTRUE(history$ok)) {
    named <- unique(c(history$invariant,
                      sub(" .*$", "", history$duplicated)))
    msg <- sprintf("A declared time-varying confounder must have a measured within-patient history: %s.",
                   history$reason)
    tde_qc_add(qc, "TD-17b", "STOP", TRUE, msg,
               sprintf("The causal PAF branch is refused for %s; supply the measured history with --tvc-data, or drop the variable from --time-varying-confounders and request only the association estimand. The association route continues if requested.",
                       paste(named, collapse = ", ")),
               "MS_PAF_TIME_INVARIANT_CONFOUNDERS")
    return(list(ok = FALSE, missing = character(0), history = history,
                typed = "MS_PAF_TIME_INVARIANT_CONFOUNDERS"))
  }
  tde_qc_add(qc, "TD-17", "STOP", FALSE,
             "Causal PAF requires a specified intervention and declarations for consistency, sequential exchangeability, positivity, censoring, and model adequacy.",
             "All required declarations were supplied and are recorded in provenance.",
             "MS_PAF_CAUSAL_ASSUMPTIONS_MISSING")
  tde_qc_add(qc, "TD-17b", "STOP", FALSE,
             sprintf("Every declared time-varying confounder (%s) has a measured within-patient history and duplicates no baseline covariate.",
                     paste(time_varying_confounders, collapse = ", ")),
             "No action required.", "MS_PAF_TIME_INVARIANT_CONFOUNDERS")
  list(ok = TRUE, declarations = a[.TDE_ASSUMPTION_FIELDS],
       hash = .tde_hash(a[.TDE_ASSUMPTION_FIELDS]))
}

#' Stabilized inverse-probability-of-censoring weights for the censor-at-
#' exposure emulation (RULING-6).
tde_ipcw <- function(base, covariates, tvc, horizon, truncation = c(0.01, 0.99),
                     tvc_grid = NULL) {
  grid <- seq_len(max(1L, ceiling(horizon)))
  rows <- list()
  for (k in grid) {
    lo <- k - 1; hi <- k
    at_risk <- base$t_exit > lo & (is.na(base$t_onset) | base$t_onset > lo) &
      base$exposure_class != "prevalent"
    if (!any(at_risk)) next
    d <- base[at_risk, , drop = FALSE]
    d$.k <- k
    d$.censor_now <- as.integer(is.finite(d$t_onset) & d$t_onset > lo & d$t_onset <= hi)
    rows[[length(rows) + 1]] <- d
  }
  if (!length(rows)) return(list(ok = FALSE, reason = "no at-risk intervals"))
  st <- do.call(rbind, rows)
  # The measured confounder history overwrites the baseline carry-forward: the
  # denominator model must see the value in force during interval (k-1, k].
  if (!is.null(tvc_grid) && length(tvc)) {
    key <- if (".src_id" %in% names(st)) st$.src_id else st$id
    ri <- match(key, tvc_grid$ids)
    kk <- pmin(st$.k, tvc_grid$kmax)
    for (v in tvc) st[[v]] <- tvc_grid$mat[[v]][cbind(ri, kk)]
    if (any(!is.finite(st[[tvc[1]]]))) {
      keep_rows <- Reduce(`&`, lapply(tvc, function(v) is.finite(st[[v]])))
      st <- st[keep_rows, , drop = FALSE]
      if (!nrow(st)) return(list(ok = FALSE, reason = "no confounder history covers the at-risk intervals"))
    }
  }
  den_terms <- unique(c(covariates, tvc))
  fnum <- stats::as.formula(".censor_now ~ log(.k)")
  fden <- stats::as.formula(sprintf(".censor_now ~ log(.k) + %s", paste(den_terms, collapse = " + ")))
  mnum <- tryCatch(stats::glm(fnum, data = st, family = stats::binomial()), error = function(e) NULL)
  mden <- tryCatch(stats::glm(fden, data = st, family = stats::binomial()), error = function(e) NULL)
  if (is.null(mnum) || is.null(mden)) return(list(ok = FALSE, reason = "weight models did not converge"))
  st$.pnum <- as.numeric(stats::predict(mnum, newdata = st, type = "response"))
  st$.pden <- as.numeric(stats::predict(mden, newdata = st, type = "response"))
  if (any(!is.finite(st$.pden)) || any(st$.pden >= 1 - 1e-10)) {
    return(list(ok = FALSE, reason = "structural nonpositivity in the denominator model"))
  }
  st$.contrib <- (1 - st$.pnum) / (1 - st$.pden)
  # cumulative weight per patient per interval
  st <- st[order(st$id, st$.k), , drop = FALSE]
  st$.w <- unlist(lapply(split(st$.contrib, st$id), cumprod), use.names = FALSE)
  raw <- st$.w
  lim <- unname(stats::quantile(raw, probs = truncation, na.rm = TRUE))
  st$.w_trunc <- pmin(pmax(raw, lim[1]), lim[2])
  # Effective sample size is a PATIENT-level quantity: TD-18 compares it with
  # 25% of the eligible patients, so it must be computed from each patient's
  # final weight, not from every person-interval row (a real defect found here:
  # the person-interval ESS was ~5x the patient count and the positivity gate
  # could never fire).
  last_w <- vapply(split(st$.w_trunc, st$id), function(z) z[length(z)], numeric(1))
  ess <- sum(last_w)^2 / sum(last_w^2)
  qs <- unname(stats::quantile(raw, probs = c(0.01, 0.05, 0.5, 0.95, 0.99), na.rm = TRUE))
  list(ok = TRUE, table = st, ess = ess, mean = mean(raw), max = max(raw),
       quantiles = qs, truncation = truncation, truncation_limits = lim,
       numerator_model = paste(deparse(fnum), collapse = " "),
       denominator_model = paste(deparse(fden), collapse = " "))
}

#' Weighted Aalen-Johansen death risk on the censor-at-exposure data.
tde_weighted_aj_death <- function(base, w_table, timepoints) {
  d <- base[base$exposure_class != "prevalent", , drop = FALSE]
  cens_at_exposure <- is.finite(d$t_onset) & d$t_onset < d$t_exit
  d$stop <- ifelse(cens_at_exposure, d$t_onset, d$t_exit)
  d$death_c <- as.integer(d$death == 1L & !cens_at_exposure)
  d$disch_c <- as.integer(d$discharge == 1L & !cens_at_exposure)
  ev_times <- sort(unique(d$stop[d$death_c == 1L | d$disch_c == 1L]))
  if (!length(ev_times)) return(rep(NA_real_, length(timepoints)))

  # Weight in force for patient i over interval (k-1, k], as a patient-by-
  # interval matrix. Unfilled cells stay at 1, exactly as the earlier
  # per-lookup implementation did. Building the matrix once turns a named-list
  # lookup per patient per event time into one column read per event time; the
  # earlier version dominated the causal-PAF bootstrap.
  kmax <- max(1L, max(w_table$.k))
  W <- matrix(1, nrow = nrow(d), ncol = kmax)
  ri <- match(w_table$id, d$id)
  keep <- !is.na(ri) & is.finite(w_table$.w_trunc)
  if (any(keep)) W[cbind(ri[keep], w_table$.k[keep])] <- w_table$.w_trunc[keep]

  surv <- 1; risk <- 0
  path_t <- numeric(0); path_r <- numeric(0)
  for (u in ev_times) {
    k <- max(1L, as.integer(ceiling(u)))
    w <- if (k > kmax) rep(1, nrow(d)) else W[, k]
    at <- d$stop >= u
    if (!any(at)) next
    nrisk <- sum(w[at])
    if (!is.finite(nrisk) || nrisk <= 0) next
    w_d <- sum(w[d$stop == u & d$death_c == 1L])
    w_c <- sum(w[d$stop == u & d$disch_c == 1L])
    risk <- risk + surv * (w_d / nrisk)
    surv <- surv * (1 - (w_d + w_c) / nrisk)
    path_t <- c(path_t, u); path_r <- c(path_r, risk)
  }
  vapply(timepoints, function(t) {
    i <- suppressWarnings(max(which(path_t <= t)))
    if (!is.finite(i) || i < 1) 0 else path_r[i]
  }, numeric(1))
}

tde_paf_causal <- function(base, terminal_mode, covariates, tvc, timepoints, horizon,
                           B, seed, truncation, gate, qc, tvc_grid = NULL, alpha = 0.05) {
  if (!identical(terminal_mode, "cause_specific")) {
    return(list(ok = FALSE, reason = "MS_TERMINAL_TYPE_MISSING"))
  }
  w <- tde_ipcw(base, covariates, tvc, horizon, truncation, tvc_grid)
  if (!isTRUE(w$ok)) {
    tde_qc_add(qc, "TD-18b", "STOP", TRUE,
               sprintf("PAF is not identified at %s: %s.", paste(format(timepoints), collapse = ", "), w$reason),
               "The causal PAF branch is refused; no substituted zero or clipped value is returned.",
               "MS_PAF_POSITIVITY_VIOLATION")
    return(list(ok = FALSE, reason = "MS_PAF_POSITIVITY_VIOLATION", detail = w$reason))
  }
  eligible_n <- sum(base$exposure_class != "prevalent")
  if (w$ess < 0.25 * eligible_n) {
    tde_qc_add(qc, "TD-18b", "STOP", TRUE,
               sprintf("PAF is not identified at %s: the weight effective sample size (%.1f) is below 25%% of the %d eligible patients.",
                       paste(format(timepoints), collapse = ", "), w$ess, eligible_n),
               "The causal PAF branch is refused; weight truncation is a sensitivity choice, not a cure for structural positivity failure.",
               "MS_PAF_POSITIVITY_VIOLATION")
    return(list(ok = FALSE, reason = "MS_PAF_POSITIVITY_VIOLATION", weights = w))
  }
  lf <- tde_ms_long(base, terminal_mode)
  f <- tde_etm_fit(lf)
  if (!isTRUE(f$ok)) return(list(ok = FALSE, reason = "MS_INVALID_MULTISTATE_TOPOLOGY"))
  robs <- tde_paf_risks(f, timepoints)[1, ]
  r0 <- tde_weighted_aj_death(base, w$table, timepoints)
  if (all(!is.finite(robs) | robs <= 0)) {
    tde_qc_add(qc, "TD-18b", "STOP", TRUE,
               sprintf("PAF is not identified at %s: the observed in-hospital death risk is zero.",
                       paste(format(timepoints), collapse = ", ")),
               "The causal PAF branch is refused.", "MS_PAF_ZERO_DENOMINATOR")
    return(list(ok = FALSE, reason = "MS_PAF_ZERO_DENOMINATOR"))
  }
  paf <- ifelse(is.finite(robs) & robs > 0, (robs - r0) / robs, NA_real_)

  set.seed(seed + 1L)
  ids <- unique(base$id)
  idx_by_id <- tde_boot_index(base)
  bmat <- matrix(NA_real_, nrow = B, ncol = length(timepoints))
  for (b in seq_len(B)) {
    bb <- tde_boot_draw(base, idx_by_id, ids)
    wb <- tryCatch(tde_ipcw(bb, covariates, tvc, horizon, truncation, tvc_grid), error = function(e) list(ok = FALSE))
    if (!isTRUE(wb$ok)) next
    fb <- tde_etm_fit(tde_ms_long(bb, terminal_mode))
    if (!isTRUE(fb$ok)) next
    rob <- tryCatch(tde_paf_risks(fb, timepoints)[1, ], error = function(e) NULL)
    if (is.null(rob)) next
    r0b <- tryCatch(tde_weighted_aj_death(bb, wb$table, timepoints), error = function(e) NULL)
    if (is.null(r0b)) next
    bmat[b, ] <- ifelse(is.finite(rob) & rob > 0, (rob - r0b) / rob, NA_real_)
  }
  succ <- colSums(is.finite(bmat))
  ci <- t(apply(bmat, 2, tde_boot_ci, level = 1 - alpha))
  if (any(succ < ceiling(0.8 * B))) {
    tde_qc_add(qc, "TD-16c", "STOP", TRUE,
               sprintf("Only %d/%d bootstrap replicates were valid; no confidence interval was released.", min(succ), B),
               "The causal PAF confidence interval is withheld; point estimates are retained.",
               "MS_BOOTSTRAP_UNSTABLE")
    ci[succ < ceiling(0.8 * B), ] <- NA_real_
  } else {
    tde_qc_add(qc, "TD-16c", "STOP", FALSE,
               sprintf("%d/%d bootstrap replicates were valid at every requested time point; percentile confidence intervals were released.", min(succ), B),
               sprintf("Whole-patient resampling, seed %s.", format(seed + 1L)))
  }
  tde_qc_add(qc, "TD-18b", "STOP", FALSE,
             "PAF is identified at every requested time point: observed death risk is above zero, weights are finite, and the effective sample size clears 25% of the eligible cohort.",
             "No action required.", "MS_PAF_POSITIVITY_VIOLATION")
  list(ok = TRUE, estimand = "causal", time = timepoints,
       observed_risk = robs, standardized_risk = r0, paf = paf,
       ci_low = ci[, 1], ci_high = ci[, 2],
       boot_successful = succ, boot_requested = B, seed = seed + 1L,
       weights = w, assumptions_hash = gate$hash,
       hash = .tde_hash(list(t = timepoints, n = nrow(base), s = "causal")))
}

#' Weight diagnostics table, including the mandatory untruncated and
#' 5/95 sensitivity rows (MUST-17).
tde_weight_diagnostics <- function(base, covariates, tvc, horizon, tvc_grid = NULL) {
  rows <- list()
  for (tr in list(c(0, 1), c(0.01, 0.99), c(0.05, 0.95))) {
    w <- tryCatch(tde_ipcw(base, covariates, tvc, horizon, tr, tvc_grid), error = function(e) list(ok = FALSE))
    if (!isTRUE(w$ok)) next
    rows[[length(rows) + 1]] <- data.frame(
      truncation = sprintf("%g/%g", tr[1], tr[2]),
      mean_weight = mean(w$table$.w_trunc), max_weight = max(w$table$.w_trunc),
      q01 = w$quantiles[1], q05 = w$quantiles[2], q50 = w$quantiles[3],
      q95 = w$quantiles[4], q99 = w$quantiles[5],
      effective_sample_size = w$ess,
      numerator_model = w$numerator_model, denominator_model = w$denominator_model,
      stringsAsFactors = FALSE)
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
