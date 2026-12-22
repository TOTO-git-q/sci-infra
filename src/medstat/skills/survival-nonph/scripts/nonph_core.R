# nonph_core.R -- survival-nonph computational engine: PH diagnostics
# (cox.zph + slope), piecewise/landmark HR, tt() time-varying coefficients,
# RMST (unadjusted / IPCW-adjusted / multi-group / G-formula-adjusted-curve),
# milestone survival, and the complex-survey variants of all of the above.
#
# Method basis: research/phase2/P2-survival-nonph.md (P2 below). Every MUST/
# NEVER rule cited in a comment here is that document's section number.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

ZPH_TRANSFORMS <- c("km", "rank", "identity", "log")

# C5 (alpha != 0.05 crash): survRM2::rmst2() names its interval columns after
# alpha ("lower .95" at alpha = 0.05, "lower .90" at alpha = 0.10), so every
# read of them goes through this prefix selector, never a hard-coded level.
.rm2col <- function(x, which = c("lower", "upper")) {
  which <- match.arg(which)
  nm <- if (!is.null(dim(x))) colnames(x) else names(x)
  hit <- grep(paste0("^", which), nm, value = TRUE)
  if (!length(hit)) {
    stop(sprintf("MS_INTERNAL: no '%s*' interval column in the rmst2() result (columns: %s).", which, paste(nm, collapse = ", ")), call. = FALSE)
  }
  hit[1]
}
# The percentage a reader sees for the confidence level, e.g. alpha 0.1 -> "90".
.nonph_ci_pct <- function(alpha) format(round(100 * (1 - alpha), 6), trim = TRUE)

#' nonph_risk_at(): numbers at risk (rows still under observation, time >= t)
#' per group at each requested time. WP-N3: moved out of rp_engine.R's local
#' risk_at() closure so the Royston-Parmar survival figure and the descriptive
#' Kaplan-Meier figure count their risk sets with ONE function. Output is
#' ordered times-outer / levels-inner, exactly as the closure returned it.
#' `as_chr = TRUE` compares the group column as character (the expanded
#' multilevel exposure of --engine rp); FALSE compares it as stored.
nonph_risk_at <- function(data, time_var, group_var, levels, times, as_chr = FALSE) {
  do.call(rbind, lapply(times, function(tt) {
    do.call(rbind, lapply(levels, function(lv) {
      keep <- if (isTRUE(as_chr)) as.character(data[[group_var]]) == as.character(lv) else data[[group_var]] == lv
      data.frame(level = as.character(lv), time = tt,
                 n_risk = sum(keep & data[[time_var]] >= tt), stringsAsFactors = FALSE)
    }))
  }))
}

# =============================================================================
# 0. Guard-state tracker for the QC self-audit (acceptance report majors:
# NP-01/NP-02/NP-03/NP-08/NP-10 were hardcoded literals in run_nonph.R that
# could never disagree with their own trigger condition -- they measured
# nothing. The functions below record, in a per-process environment, whether
# the guard they are named for actually ran in THIS run, so run_nonph.R can
# read real evidence into qc_ctx instead of restating the condition.
# =============================================================================
.nonph_guard_state <- new.env(parent = emptyenv())
nonph_guard_reset <- function() {
  assign("arm_guard_calls", 0L, envir = .nonph_guard_state)
}
nonph_guard_reset()
nonph_guard_arm_calls <- function() get0("arm_guard_calls", envir = .nonph_guard_state, ifnotfound = 0L)

# =============================================================================
# 1. PH diagnostics (P2 sec 1)
# =============================================================================

# .zph_slope_row(): one term's slope / end-to-end log-HR / HR-start / HR-end
# from a single cox.zph() object at a single transform (P2 sec 1.4's four-line
# algorithm, verbatim). df>1 terms get slope=NA, multi_df=TRUE (P2 sec 1.4's
# MUST rule: "size" (a df=2 factor term) has no single meaningful line to fit;
# never silently pick one column and pretend it is the whole term).
.zph_slope_row <- function(z, term, coef_val) {
  tbl <- z$table
  df_row <- tbl[term, "df"]
  if (is.na(df_row) || df_row > 1) {
    return(list(slope = NA_real_, delta_loghr = NA_real_, hr_start = NA_real_,
                hr_end = NA_real_, multi_df = TRUE))
  }
  y_col <- z$y[, term]
  x_vals <- z$x
  # Non-finite x (e.g. transform="log" on a time of 0 -> log(0) = -Inf, which
  # is routine in NHANES linked-mortality files where permth_exm=0 means
  # "died in the exam month") must never reach lm.fit() -- it dies on
  # NA/NaN/Inf in x with no useful message and halts the entire run before
  # any artefact is written. Drop the non-finite rows (and the matching y)
  # and fit on what remains; report how many were dropped so the caller can
  # surface it in qc/ instead of it being silent.
  finite_idx <- is.finite(x_vals) & is.finite(y_col)
  n_dropped <- sum(!finite_idx)
  x_vals_fit <- x_vals[finite_idx]
  y_col_fit <- y_col[finite_idx]
  if (length(unique(x_vals_fit)) < 2) {
    return(list(slope = NA_real_, delta_loghr = NA_real_, hr_start = NA_real_,
                hr_end = NA_real_, multi_df = FALSE, n_nonfinite_x = n_dropped))
  }
  fit <- stats::lm(y_col_fit ~ x_vals_fit)
  sl <- stats::coef(fit)[2]
  x_vals <- x_vals_fit
  span <- diff(range(x_vals))
  delta <- unname(sl) * span
  hr_start <- exp(coef_val + unname(sl) * (min(x_vals) - mean(x_vals)))
  hr_end   <- exp(coef_val + unname(sl) * (max(x_vals) - mean(x_vals)))
  list(slope = unname(sl), delta_loghr = unname(delta), hr_start = unname(hr_start),
       hr_end = unname(hr_end), multi_df = FALSE, n_nonfinite_x = n_dropped)
}

#' zph_diagnostics(): the four-transform PH diagnostic table (P2 sec 1.2/1.4).
#' `fit` MUST be an already-fitted coxph() object -- NEVER a svycoxph object
#' (P2 sec 8.1 / NP-03: cox.zph() on svycoxph silently returns an
#' uninformative GLOBAL P near 1.0 on real violations). Use
#' zph_screening_weighted() for the complex-survey screening variant and
#' ph_wald_design() for the design-based PH test.
#' Returns one row per (transform, term), including a GLOBAL row per transform.
zph_diagnostics <- function(fit, transforms = ZPH_TRANSFORMS) {
  if (inherits(fit, "svycoxph")) {
    stop(paste("MS_INVALID_MODEL: zph_diagnostics() must not be called on a svycoxph object --",
               "cox.zph() silently returns an uninformative result on a design-weighted fit",
               "(P2 sec 8.1: GLOBAL chisq ~0.005, P~1.00 on data with a real, large violation).",
               "Use zph_screening_weighted() for a design-unweighted screening test, and",
               "ph_wald_design() for the formal design-based PH test."), call. = FALSE)
  }
  if (!inherits(fit, "coxph")) {
    stop("MS_INVALID_MODEL: zph_diagnostics() expects a coxph() fit.", call. = FALSE)
  }
  coefs <- stats::coef(fit)
  rows <- list()
  for (tr in transforms) {
    z <- survival::cox.zph(fit, transform = tr)
    tbl <- as.data.frame(z$table)
    terms <- rownames(tbl)
    for (term in terms) {
      is_global <- identical(term, "GLOBAL")
      # WP-M3: a factor / character covariate has no coefficient NAMED after its term (genderM,
      # race_catBlack, ...); `coefs[[term]]` raised "subscript out of bounds" there, so a Model 3 with
      # any text covariate could not run. Such a term gets NA here (its slope row is multi-df or has no
      # single coefficient), exactly what the `%||% NA_real_` above always intended.
      cv <- if (is_global) NA_real_ else (if (term %in% names(coefs)) coefs[[term]] else NA_real_)
      sl_info <- if (is_global) {
        list(slope = NA_real_, delta_loghr = NA_real_, hr_start = NA_real_, hr_end = NA_real_, multi_df = FALSE)
      } else {
        .zph_slope_row(z, term, cv)
      }
      rows[[length(rows) + 1]] <- data.frame(
        transform = tr, term = term, chisq = tbl[term, "chisq"], df = tbl[term, "df"],
        p = tbl[term, "p"], slope = sl_info$slope, delta_loghr = sl_info$delta_loghr,
        hr_start = sl_info$hr_start, hr_end = sl_info$hr_end, multi_df = sl_info$multi_df,
        is_global = is_global, n_nonfinite_x = sl_info$n_nonfinite_x %||% 0L, stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' zph_classify(): the four-tier severity decision from P2 sec 1.3, applied to
#' ONE term at the primary transform (default "km", P2 sec 1.2's landing
#' rule). NEVER uses P alone (P2 sec 13.3 MUST rule 2 / 13.4 NEVER rule 1-2):
#' the P triggers the check, the end-to-end log-HR change (|delta_loghr|)
#' decides severity. magnitude_threshold defaults to 0.20 (P2 sec 1.3's
#' engineering default, NOT a literature threshold -- must be recorded in
#' provenance/ whenever used, see run_nonph.R).
zph_classify <- function(diag, term, primary_transform = "km", magnitude_threshold = 0.20) {
  sub <- diag[diag$transform == primary_transform & !diag$is_global, ]
  row <- sub[sub$term == term, ]
  global_row <- diag[diag$transform == primary_transform & diag$is_global, ]
  if (!nrow(row)) {
    stop(sprintf("MS_INVALID_PARAMETER: term '%s' not found in the zph_diagnostics() table (transform='%s').",
                 term, primary_transform), call. = FALSE)
  }
  if (!nrow(global_row)) {
    stop(sprintf("MS_INVALID_PARAMETER: no GLOBAL row at transform='%s'.", primary_transform), call. = FALSE)
  }
  p_global <- global_row$p[1]
  p_term <- row$p[1]
  delta <- abs(row$delta_loghr[1])
  if (isTRUE(row$multi_df[1])) {
    return(list(severity = "unassessed", p_global = p_global, p_term = p_term, delta_loghr = NA_real_,
                reason = "multi-df term: chisq/P reported, no single slope; magnitude not assessable by this algorithm (P2 sec 1.4)."))
  }
  if (p_global >= 0.05 && p_term >= 0.05) {
    return(list(severity = "none", p_global = p_global, p_term = p_term, delta_loghr = row$delta_loghr[1],
                reason = sprintf("GLOBAL P=%.3g and %s P=%.3g are both >= 0.05.", p_global, term, p_term)))
  }
  if (is.na(delta) || delta < magnitude_threshold) {
    return(list(severity = "low", p_global = p_global, p_term = p_term, delta_loghr = row$delta_loghr[1],
                reason = sprintf(paste("P<0.05 (GLOBAL P=%.3g) but the %s end-to-end log-HR change is %.3f,",
                                       "below the %.2f magnitude threshold -- a statistically detectable but",
                                       "small departure (P2 sec 1.3)."),
                                 p_global, term, delta, magnitude_threshold)))
  }
  list(severity = "high", p_global = p_global, p_term = p_term, delta_loghr = row$delta_loghr[1],
       reason = sprintf("P<0.05 (GLOBAL P=%.3g) and end-to-end log-HR change |%.3f| >= %.2f threshold (P2 sec 1.3).",
                        p_global, delta, magnitude_threshold))
}

#' zph_screening_weighted(): the ONLY sanctioned way to run a Schoenfeld-style
#' screen under a complex survey design (P2 sec 8.1/8.2, NP-03). Fits
#' coxph(weights = w/mean(w)) (never svycoxph, never a raw-scale frequency
#' weight -- both are demonstrated broken in P2 sec 8.1) and labels the
#' result "design-unweighted screening test" -- it is NOT the formal PH
#' judgment, which is ph_wald_design() below.
zph_screening_weighted <- function(formula, data, weights_var, transforms = ZPH_TRANSFORMS) {
  w <- data[[weights_var]]
  if (is.null(w)) stop(sprintf("MS_MISSING_COLUMNS: weights column '%s' not found.", weights_var), call. = FALSE)
  # cox.zph() (called inside zph_diagnostics() below) reconstructs the model
  # frame from the fit's STORED call, evaluated in environment(fit$terms) --
  # i.e. wherever `formula` itself was originally created, NOT this
  # function's own execution frame. If `formula` was built at top level (the
  # normal case, e.g. run_nonph.R's f_main), a coxph(formula, data = data,
  # weights = ...) call literally stores the symbol `data`; re-evaluating
  # that symbol later in the top-level environment does not find THIS
  # function's local `data` argument, and R's base::data() function (a name
  # that collides on the search path) is what gets found instead --
  # confirmed failure: "'data' must be a data.frame, environment, or list".
  # bquote() splices the actual objects into the call so it is
  # self-contained, exactly as adjusted_curves_rmst() does above for the
  # same reason.
  w_scaled <- w / mean(w, na.rm = TRUE)
  fit <- eval(bquote(survival::coxph(.(formula), data = .(data), weights = .(w_scaled))))
  diag <- zph_diagnostics(fit, transforms = transforms)
  diag$screening_only <- TRUE
  attr(diag, "label") <- "design-unweighted screening test (P2 sec 8.1) -- NOT the formal PH judgment"
  diag
}

# =============================================================================
# 2. Piecewise HR / landmark (P2 sec 3)
# =============================================================================

.period_labels <- function(cuts) {
  bounds <- c(0, sort(cuts), Inf)
  n <- length(bounds) - 1
  vapply(seq_len(n), function(i) {
    lo <- bounds[i]; hi <- bounds[i + 1]
    # ">=lo" for the open-ended final period, not "[lo,inf)" -- applied
    # papers write ">=7" or "7+", never a literal "inf" (acceptance report
    # minor).
    if (is.infinite(hi)) sprintf(">=%s", format(lo, trim = TRUE))
    else sprintf("[%s,%s)", format(lo, trim = TRUE), format(hi, trim = TRUE))
  }, character(1))
}

#' piecewise_split(): the ONE survSplit() call every piecewise result in this
#' module goes through (P2 sec 3.1/3.2). C8: a landmark analysis is NOT simply
#' the last segment of the piecewise model -- see landmark_cox() below; the two
#' coincide only when the model has no covariates. Keeps survSplit()'s own
#' column names (a new "tstart", the original time/event columns unchanged,
#' plus "period" as an integer 1..K) -- verified in P2 sec 3.1 and this
#' module's own probe. `id_col` must not already exist in `data`.
piecewise_split <- function(data, time, event, cuts, id_col = "nonph_id") {
  if (id_col %in% names(data)) {
    stop(sprintf("MS_INVALID_PARAMETER: id_col '%s' already exists in data; pass a different name.", id_col), call. = FALSE)
  }
  cuts <- sort(unique(cuts))
  # survival::survSplit() recognizes its LHS by literal call name -- it must
  # be the unqualified "Surv(...)" (verified: "survival::Surv(...) ~ ."
  # errors "left hand side not recognized"), unlike coxph()/svycoxph() below,
  # which are fine with the namespace-qualified form.
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: package 'survival' is required.", call. = FALSE)
  }
  form <- stats::as.formula(sprintf("Surv(%s, %s) ~ .", time, event))
  n0 <- nrow(data)
  # blocker fix: survival::survSplit()'s time origin defaults to zero=0, and
  # it hard-errors ("'zero' parameter must be less than any observed times")
  # the instant any follow-up time equals 0 -- routine in NHANES linked-
  # mortality files (permth_exm=0, "died in the exam month"). A subject with
  # a genuinely zero-length follow-up has no interval width to assign to a
  # period; the pragmatic, widely used convention (rather than dropping the
  # row, which would silently discard a real death) is to nudge it to an
  # infinitesimally small positive value so it is assigned to period 1 with
  # essentially zero duration, preserving the event. n_zero_time is recorded
  # as an attribute so callers can disclose the nudge (see run_nonph.R's
  # Table 1/Table 2 footnotes) rather than it happening silently.
  n_zero_time <- sum(data[[time]] <= 0, na.rm = TRUE)
  if (n_zero_time > 0) {
    eps <- min(data[[time]][data[[time]] > 0], na.rm = TRUE) / 1000
    if (!is.finite(eps) || eps <= 0) eps <- 1e-6
    data[[time]][data[[time]] <= 0] <- eps
  }
  ds <- survival::survSplit(form, data = data, cut = cuts, episode = "period", id = id_col)
  # NP-09 self-check: row count must increase (P2 sec 3.1 MUST rule 7) and the
  # id column must exist -- both indicate the split actually ran on the
  # counting-process form, not silently on Surv(time,status) alone.
  if (nrow(ds) <= n0 || !(id_col %in% names(ds))) {
    stop("MS_SPLIT_FAILED: survSplit() did not increase the row count or is missing the id column -- the counting-process split did not happen as expected.", call. = FALSE)
  }
  labels <- .period_labels(cuts)
  ds$period <- factor(ds$period, levels = seq_along(labels), labels = labels)
  attr(ds, "period_labels") <- labels
  attr(ds, "cuts") <- cuts
  attr(ds, "n_zero_time") <- n_zero_time
  attr(ds, "time") <- time
  attr(ds, "event") <- event
  attr(ds, "id_col") <- id_col
  ds
}

#' piecewise_hr(): fit the strata(period) piecewise Cox model (P2 sec 3.1)
#' and return one row per period with HR/CI/P plus n_at_risk_at_start and
#' n_events (P2 sec 3.2 MUST rule: landmark and piecewise share one table,
#' and at-risk/event counts must be reported alongside, not just the HR).
#' `design`: NULL for an unweighted coxph fit, or a survey.design object
#' built on the SAME split data (with the ORIGINAL ids/strata, P2 sec 8.2)
#' for a svycoxph fit.
piecewise_hr <- function(ds, exposure, covars = character(0), design = NULL, alpha = 0.05) {
  time <- attr(ds, "time"); event <- attr(ds, "event")
  labels <- attr(ds, "period_labels")
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f <- stats::as.formula(sprintf("survival::Surv(tstart, %s, %s) ~ %s:strata(period)%s",
                                 time, event, exposure, covar_txt))
  # C6: trap coxph's "coefficient may be infinite / did not converge" warnings
  # instead of letting the boundary fit print as a real estimate (HR 0.0000,
  # CI 0-Inf, P 0.989). The warning text names the offending column index(es),
  # which is mapped back to the model term below.
  warns <- character(0)
  .trap <- function(expr) withCallingHandlers(expr, warning = function(w) {
    if (grepl("infinite|did not converge", conditionMessage(w), ignore.case = TRUE)) {
      warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")
    }
  })
  fit <- if (is.null(design)) {
    .trap(survival::coxph(f, data = ds))
  } else {
    .trap(survey::svycoxph(f, design = design))
  }
  s <- summary(fit, conf.int = 1 - alpha)
  term_names <- paste0(exposure, ":strata(period)", labels)
  ci <- s$conf.int
  coefmat <- s$coefficients
  bad_terms <- character(0); bad_all <- FALSE
  if (length(warns)) {
    wt <- .coxph_warn_terms(warns, names(stats::coef(fit)))
    bad_terms <- wt$terms; bad_all <- wt$unmapped
    # a warning that names only a covariate leaves the exposure terms alone, but
    # it must not be swallowed: hand it back to the caller's console.
    if (!bad_all && !length(intersect(bad_terms, term_names))) warning(paste(unique(warns), collapse = " | "), call. = FALSE)
  }
  # C6: events per exposure level within each period. A period in which one
  # arm has no events has no estimable contrast (the partial likelihood is
  # monotone), whatever the total event count of the period is.
  lv_exp <- sort(unique(ds[[exposure]]))
  ev_tab <- tapply(ds[[event]], list(factor(ds$period, levels = labels), factor(ds[[exposure]], levels = lv_exp)),
                   function(v) sum(v == 1, na.rm = TRUE))
  ev_tab[is.na(ev_tab)] <- 0
  rows <- lapply(seq_along(labels), function(i) {
    tn <- term_names[i]
    ev_i <- ev_tab[i, ]
    ev_txt <- paste(sprintf("%s=%d", lv_exp, as.integer(ev_i)), collapse = "; ")
    no_arm <- if (length(lv_exp) == 2) any(ev_i == 0) else sum(ev_i > 0) < 2
    note <- NA_character_
    if (no_arm) {
      note <- if (sum(ev_i) == 0) "not estimable (no events in one arm; zero events in this period)" else
        "not estimable (no events in one arm)"
    } else if (bad_all || tn %in% bad_terms) {
      note <- "not estimable (coxph did not converge or the coefficient is infinite)"
    } else if (!tn %in% rownames(ci)) {
      note <- "not estimable (coefficient could not be estimated)"
    }
    if (!is.na(note)) {
      return(data.frame(period = labels[i], term = tn, hr = NA_real_, ci_low = NA_real_,
                        ci_high = NA_real_, p_value = NA_real_, note = note,
                        events_by_exposure = ev_txt, stringsAsFactors = FALSE))
    }
    p_col <- if ("Pr(>|z|)" %in% colnames(coefmat)) "Pr(>|z|)" else if ("p" %in% colnames(coefmat)) "p" else tail(colnames(coefmat), 1)
    data.frame(period = labels[i], term = tn, hr = unname(ci[tn, 1]),
              ci_low = unname(ci[tn, 3]), ci_high = unname(ci[tn, 4]),
              p_value = unname(coefmat[tn, p_col]), note = NA_character_,
              events_by_exposure = ev_txt, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  at_risk <- .piecewise_at_risk(ds, time, event)
  out <- merge(out, at_risk, by = "period", sort = FALSE)
  out <- out[match(labels, out$period), ]
  rownames(out) <- NULL
  out$n_unweighted <- nrow(ds[!duplicated(ds[[attr(ds, "id_col")]]), ])
  if (length(warns)) attr(out, "coxph_warnings") <- unique(warns)
  out
}

#' .coxph_warn_terms(): C6 -- which model terms a coxph "coefficient may be
#' infinite" / "did not converge" warning refers to. The message names the
#' offending column index(es) ("Loglik converged before variable 2,3 ;
#' coefficient may be infinite."); they are mapped to coefficient names. A
#' message with no parseable index (a plain non-convergence) is `unmapped`,
#' which the caller treats as implicating every period term.
.coxph_warn_terms <- function(warns, coef_names) {
  idx <- unlist(lapply(regmatches(warns, regexpr("variable[s]?[ ]+[0-9, ]+", warns)), function(x)
    as.integer(strsplit(gsub("[^0-9,]", "", x), ",")[[1]])))
  idx <- idx[!is.na(idx) & idx >= 1 & idx <= length(coef_names)]
  list(terms = coef_names[idx], unmapped = !length(idx) && length(warns) > 0)
}

#' landmark_cox(): C8 -- a TRUE landmark analysis. Subjects still under
#' observation beyond `landmark` (time > landmark) are re-fitted in their own
#' Cox model with the SAME covariates, and that HR is the landmark row. It is
#' NOT the last piecewise segment: the piecewise model shares one set of
#' covariate coefficients across all of follow-up, so the two coincide only
#' when the model has no covariates (an audit example with --model3 age,sex and
#' a cut at 10 gave 1.058 for the segment versus 1.094 for the landmark fit).
#' `design`: NULL (unweighted coxph), or the complete-case DOMAIN design
#' (safe_domain() of the full design built ONCE by nonph_prepare_design()). The
#' landmark risk set is reached by a further subset() of that design -- the
#' design is never re-built from filtered rows (WP-F2 F2.1), so the stratum/PSU
#' bookkeeping of every excluded row is retained. `data` must be the same
#' complete-case rows (it is used for the at-risk / event counts).
landmark_cox <- function(data, time, event, exposure, landmark, covars = character(0), alpha = 0.05, design = NULL) {
  sub <- data[data[[time]] > landmark, , drop = FALSE]
  n <- nrow(sub); events <- sum(sub[[event]] == 1, na.rm = TRUE)
  out <- list(time = landmark, n = n, events = events, hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
              p_value = NA_real_, covariates = covars, note = NA_character_)
  ev_by <- tapply(sub[[event]] == 1, factor(sub[[exposure]]), sum)
  lv_n <- length(ev_by)
  if (n == 0 || events == 0 || lv_n < 2 || (lv_n == 2 && any(ev_by == 0)) || (lv_n > 2 && sum(ev_by > 0) < 2)) {
    out$note <- "not estimable (no events in one arm)"
    return(out)
  }
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s%s", time, event, exposure, covar_txt))
  bad <- FALSE
  .trap <- function(expr) withCallingHandlers(expr, warning = function(w) {
    if (grepl("infinite|did not converge", conditionMessage(w), ignore.case = TRUE)) {
      bad <<- TRUE; invokeRestart("muffleWarning")
    }
  })
  fit <- if (is.null(design)) {
    .trap(survival::coxph(f, data = sub))
  } else {
    .nonph_need_design_api()
    old_lp <- .nonph_lonely_psu(design); on.exit(options(old_lp), add = TRUE)
    sub_des <- .nonph_slim_call(safe_domain(design, expr = sprintf("`%s` > %s", time, format(landmark, digits = 17)),
                           label = sprintf("landmark risk set (%s > %s)", time, format(landmark, digits = 17))))
    .trap(survey::svycoxph(f, design = sub_des))
  }
  s <- summary(fit, conf.int = 1 - alpha)
  if (bad || !exposure %in% rownames(s$conf.int)) {
    out$note <- "not estimable (coxph did not converge or the coefficient is infinite)"
    return(out)
  }
  cm <- s$coefficients
  p_col <- if ("Pr(>|z|)" %in% colnames(cm)) "Pr(>|z|)" else if ("p" %in% colnames(cm)) "p" else tail(colnames(cm), 1)
  out$hr <- unname(s$conf.int[exposure, 1]); out$ci_low <- unname(s$conf.int[exposure, 3])
  out$ci_high <- unname(s$conf.int[exposure, 4]); out$p_value <- unname(cm[exposure, p_col])
  out
}

# n_at_risk_at_start (rows entering that period) and n_events (events within
# it), from the split data itself -- P2 sec 3.2's "share one table" rule.
.piecewise_at_risk <- function(ds, time, event) {
  agg <- stats::aggregate(list(n_at_risk_at_start = ds$tstart), by = list(period = ds$period), FUN = length)
  ev <- stats::aggregate(list(n_events = ds[[event]]), by = list(period = ds$period), FUN = sum)
  merge(agg, ev, by = "period")
}

#' piecewise_interaction_p(): "P for interaction with time" (P2 sec 3.3).
#' Unweighted: LRT of x*strata(period) vs x+strata(period). Weighted: joint
#' design-based Wald test on explicit per-period dummy variables (x*period is
#' NOT identifiable in svycoxph -- P2 sec 3.3's NEVER rule; period's main
#' effect is absorbed by strata() / the counting-process baseline).
#' `dummy_prefix` columns (period-2 .. period-K dummies, exposure * indicator
#' of that period) must already exist in `ds` for the weighted branch -- see
#' build_period_dummies() below, and MUST be added to ds BEFORE the survey
#' design is built (verified failure mode: added after -> "all variables must
#' be in design= argument").
piecewise_interaction_p <- function(ds, exposure, covars = character(0), design = NULL, dummy_cols = NULL) {
  time <- attr(ds, "time"); event <- attr(ds, "event")
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  if (is.null(design)) {
    f0 <- stats::as.formula(sprintf("survival::Surv(tstart, %s, %s) ~ %s + strata(period)%s", time, event, exposure, covar_txt))
    f2 <- stats::as.formula(sprintf("survival::Surv(tstart, %s, %s) ~ %s * strata(period)%s", time, event, exposure, covar_txt))
    m0 <- survival::coxph(f0, data = ds)
    m2 <- survival::coxph(f2, data = ds)
    a <- stats::anova(m0, m2)
    list(method = "lrt", chisq = a[2, "Chisq"], df = a[2, "Df"], p_value = a[2, "Pr(>|Chi|)"])
  } else {
    if (is.null(dummy_cols) || !length(dummy_cols)) {
      stop("MS_INVALID_PARAMETER: piecewise_interaction_p() under a survey design needs dummy_cols (see build_period_dummies()).", call. = FALSE)
    }
    f <- stats::as.formula(sprintf("survival::Surv(tstart, %s, %s) ~ %s + %s%s", time, event, exposure,
                                   paste(dummy_cols, collapse = " + "), covar_txt))
    m <- survey::svycoxph(f, design = design)
    rt <- survey::regTermTest(m, stats::as.formula(paste("~", paste(dummy_cols, collapse = " + "))),
                              df = survey::degf(design))
    list(method = "wald_f_design_df", f_stat = unname(rt$Ftest[1]), df1 = unname(rt$df),
        df2 = unname(rt$ddf), p_value = unname(rt$p))
  }
}

#' build_period_dummies(): the explicit `exposure * I(period==k)` dummy
#' columns the weighted interaction test needs (P2 sec 3.3). Reference period
#' is the first level. Call BEFORE building the survey design on `ds`.
build_period_dummies <- function(ds, exposure) {
  labels <- attr(ds, "period_labels")
  cols <- character(0)
  for (i in seq_along(labels)[-1]) {
    cn <- sprintf("nonph_dummy_p%d", i)
    ds[[cn]] <- ds[[exposure]] * as.integer(ds$period == labels[i])
    cols <- c(cols, cn)
  }
  attr(ds, "dummy_cols") <- cols
  ds
}

# =============================================================================
# 3. tt() time-varying coefficient (P2 sec 3.4)
# =============================================================================

.TT_FORMS <- list(
  "log(t+1)" = function(x, t, ...) x * log(t + 1),
  "t"        = function(x, t, ...) x * t,
  "sqrt(t)"  = function(x, t, ...) x * sqrt(t))

#' tt_forms(): fit tt() under three functional forms (log(t+1)/t/sqrt(t), P2
#' sec 3.4 MUST rule) and return the coefficients/P for each, plus the
#' implied HR(t) curve at `eval_times` for the figure (default form used for
#' the plot is "log(t+1)", per that section).
tt_forms <- function(data, time, event, exposure, covars = character(0), eval_times = NULL, alpha = 0.05) {
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s + tt(%s)%s", time, event, exposure, exposure, covar_txt))
  if (is.null(eval_times)) {
    rng <- range(data[[time]][data[[event]] == 1], na.rm = TRUE)
    eval_times <- seq(rng[1], rng[2], length.out = 8)
  }
  out <- list(); curves <- list()
  for (form_name in names(.TT_FORMS)) {
    fit <- survival::coxph(f, data = data, tt = .TT_FORMS[[form_name]])
    cf <- stats::coef(fit); se <- sqrt(diag(stats::vcov(fit)))
    b0 <- cf[[exposure]]
    tt_name <- grep("^tt\\(", names(cf), value = TRUE)[1]
    b1 <- cf[[tt_name]]
    p_val <- 2 * stats::pnorm(-abs(b1 / se[[tt_name]]))
    out[[form_name]] <- data.frame(form = form_name, coef_main = b0, coef_tt = b1,
                                   se_tt = se[[tt_name]], p_tt = p_val, stringsAsFactors = FALSE)
    g <- .TT_FORMS[[form_name]]
    # Delta-method CI for the implied HR(t) curve (P2 sec 12 Figure 2's MUST
    # element: the tt() time-varying HR curve plus its CI -- previously the
    # curve was drawn with no interval at all). log HR(t) = b0 + b1*gt(t); its variance comes
    # straight off the fitted model's own vcov(), no extra assumptions.
    vc <- stats::vcov(fit)
    var_b0 <- vc[exposure, exposure]; var_b1 <- vc[tt_name, tt_name]; cov01 <- vc[exposure, tt_name]
    gt <- g(1, eval_times) - g(0, eval_times)
    loghr <- b0 + b1 * gt
    var_loghr <- pmax(var_b0 + gt^2 * var_b1 + 2 * gt * cov01, 0)
    se_loghr <- sqrt(var_loghr)
    hr_t <- exp(loghr)
    # C5: the interval honours --alpha (was a hard-coded qnorm(0.975)).
    zcrit <- stats::qnorm(1 - alpha / 2)
    hr_lo <- exp(loghr - zcrit * se_loghr)
    hr_hi <- exp(loghr + zcrit * se_loghr)
    curves[[form_name]] <- data.frame(form = form_name, time = eval_times, hr = hr_t,
                                      hr_lo = hr_lo, hr_hi = hr_hi, stringsAsFactors = FALSE)
  }
  list(summary = do.call(rbind, out), curves = do.call(rbind, curves), default_form = "log(t+1)")
}

# =============================================================================
# 4. RMST (P2 sec 4)
# =============================================================================

#' rmst_check_arm(): the NP-01 guard (P2 sec 4.5). survRM2::rmst2() silently
#' drops any group beyond the first two -- never errors, never warns. This
#' MUST run before every rmst2() call in this module.
rmst_check_arm <- function(arm) {
  u <- sort(unique(stats::na.omit(arm)))
  if (length(u) != 2 || !all(u %in% c(0, 1))) {
    stop(paste("MS_INVALID_ARM: survRM2::rmst2() requires arm to be exactly two groups coded {0,1}; got",
               sprintf("{%s}", paste(u, collapse = ",")),
               "-- rmst2() does NOT error on more groups, it silently drops every group past the",
               "first two (P2 sec 4.5). Use rmst_multigroup() (eventglm::rmeanglm) for >=3 groups",
               "or a quantile exposure."), call. = FALSE)
  }
  assign("arm_guard_calls", nonph_guard_arm_calls() + 1L, envir = .nonph_guard_state)
  invisible(TRUE)
}

#' rmst_tau_upper_bound(): P2 sec 4.2's automatic upper-bound check
#' (min of each arm's max OBSERVED time, not max event time).
rmst_tau_upper_bound <- function(time, arm) {
  u <- sort(unique(stats::na.omit(arm)))
  maxes <- vapply(u, function(g) max(time[arm == g], na.rm = TRUE), numeric(1))
  min(maxes)
}

#' rmst_unweighted(): unadjusted RMST (always) + IPCW-ANCOVA adjusted RMST
#' (when covariates given) -- TWO separate rmst2() calls, because
#' covariates= makes unadjusted.result NULL in a single call (P2 sec 4.1's
#' documented mine). tau MUST already have passed rmst_tau_upper_bound().
rmst_unweighted <- function(time, status, arm, tau, covariates = NULL, alpha = 0.05) {
  rmst_check_arm(arm)
  ub <- rmst_tau_upper_bound(time, arm)
  if (tau > ub) {
    mx_ev <- vapply(sort(unique(arm)), function(g) max(time[arm == g & status == 1], na.rm = TRUE), numeric(1))
    stop(sprintf(paste("MS_INVALID_TAU: tau=%.4g exceeds the smaller of the two arms' max observed time",
                       "(%.4g). Max observed time per arm: %s. Max EVENT time per arm: %s (P2 sec 4.2:",
                       "the bound is on observed time including censoring, not event time)."),
                tau, ub, paste(sprintf("%.4g", vapply(sort(unique(arm)), function(g) max(time[arm == g], na.rm = TRUE), numeric(1))), collapse = "/"),
                paste(sprintf("%.4g", mx_ev), collapse = "/")), call. = FALSE)
  }
  unadj <- survRM2::rmst2(time, status, arm, tau = tau, alpha = alpha)
  out <- list(tau = tau, unadjusted = unadj, adjusted = NULL)
  if (!is.null(covariates)) {
    out$adjusted <- survRM2::rmst2(time, status, arm, tau = tau, covariates = covariates, alpha = alpha)
  }
  out
}

#' rmst_tau_sensitivity(): the unconditional tau-sensitivity table (P2 sec
#' 4.2 MUST rule -- always produced regardless of the pre-specified tau,
#' this is the "did you pick tau after seeing P" self-audit).
rmst_tau_sensitivity <- function(time, status, arm, tau, grid_mult = c(0.25, 0.5, 0.75, 1.0), alpha = 0.05) {
  rmst_check_arm(arm)
  ub <- rmst_tau_upper_bound(time, arm)
  taus <- sort(unique(pmin(tau * grid_mult, ub)))
  rows <- lapply(taus, function(tt) {
    r <- survRM2::rmst2(time, status, arm, tau = tt, alpha = alpha)
    u <- r$unadjusted.result
    data.frame(tau = tt, rmst_arm1 = r$RMST.arm1$rmst[1], rmst_arm0 = r$RMST.arm0$rmst[1],
              diff = u["RMST (arm=1)-(arm=0)", "Est."], diff_lo = u["RMST (arm=1)-(arm=0)", .rm2col(u, "lower")],
              diff_hi = u["RMST (arm=1)-(arm=0)", .rm2col(u, "upper")], diff_p = u["RMST (arm=1)-(arm=0)", "p"],
              ratio = u["RMST (arm=1)/(arm=0)", "Est."], ratio_p = u["RMST (arm=1)/(arm=0)", "p"],
              is_prespecified_tau = isTRUE(all.equal(tt, tau)), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' rmst_multigroup(): the mandated route for >=3 exposure groups or a
#' quantile-coded exposure (P2 sec 4.5 / sec 9's assoc-workflow boundary
#' rule). Uses eventglm::rmeanglm(), which does not have rmst2()'s
#' group-dropping bug and supports covariates.
rmst_multigroup <- function(data, time, event, arm_var, tau, covars = character(0)) {
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ factor(%s)%s", time, event, arm_var, covar_txt))
  fit <- eventglm::rmeanglm(f, time = tau, data = data)
  s <- summary(fit)$coefficients
  data.frame(term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"],
            p_value = s[, "Pr(>|z|)"], tau = tau, stringsAsFactors = FALSE)
}

# =============================================================================
# 5. Adjusted survival curves + adjusted RMST via G-formula (P2 sec 4.4/4.6)
# =============================================================================

#' adjusted_curves_rmst(): the ONLY sanctioned route to an "adjusted survival
#' curve" figure (P2 sec 4.4's Monte Carlo verdict: an unstratified outcome
#' Cox model standardized through adjustedCurves gives +86% bias under real
#' non-PH; strata(exposure) drops the bias to ~1 MC SE). The outcome model is
#' built INSIDE this function with strata() forced -- there is no argument
#' that lets a caller pass an unstratified one.
#'
#' NP-02 (P2 sec 4.6): times grid >=200 points (engine-generated, never a
#' caller-supplied coarse grid), bootstrap=TRUE hard default, group_1/group_2
#' explicit, and a sign self-check comparing "which curve is higher at tau"
#' against the sign of the returned diff -- mismatch raises MS_SIGN_MISMATCH.
adjusted_curves_rmst <- function(data, time, event, exposure, covars, tau,
                                 n_boot = 500, min_gap = NULL, conf_level = 0.95) {
  lv <- sort(unique(as.character(data[[exposure]])))
  if (length(lv) != 2) {
    stop(sprintf("MS_INVALID_PARAMETER: adjusted_curves_rmst() expects a 2-level exposure; got {%s}. Run it once per pairwise contrast for >2 levels.",
                paste(lv, collapse = ",")), call. = FALSE)
  }
  ef <- paste0(exposure, "_f")
  data[[ef]] <- factor(as.character(data[[exposure]]), levels = lv)
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  om_formula <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ strata(%s)%s", time, event, ef, covar_txt))
  # adjustedCurves' bootstrap path calls update() on the fitted outcome_model,
  # which re-evaluates its STORED call -- if that call holds the symbol
  # `om_formula` (as coxph(om_formula, ...) would store it), update() fails
  # once it runs in a frame where the local variable om_formula no longer
  # exists ("object 'om_formula' not found", confirmed by this module's own
  # smoke test). bquote() splices the formula OBJECT into the call instead
  # of the symbol, so the stored call is self-contained.
  outcome_model <- eval(bquote(survival::coxph(.(om_formula), data = data, x = TRUE)))

  gap <- min_gap %||% (tau / 200)
  n_pts <- max(200, ceiling(tau / gap))
  times_grid <- seq(0, tau, length.out = n_pts)

  adjsurv <- adjustedCurves::adjustedsurv(data = data, variable = ef, ev_time = time, event = event,
                                          method = "direct", outcome_model = outcome_model,
                                          conf_int = TRUE, times = times_grid,
                                          bootstrap = TRUE, n_boot = n_boot, conf_level = conf_level)

  r <- adjustedCurves::adjusted_rmst(adjsurv, to = tau, conf_int = TRUE, contrast = "diff",
                                     group_1 = lv[2], group_2 = lv[1], conf_level = conf_level)
  if (!"ci_lower" %in% names(r)) {
    stop("MS_INVALID_OUTCOME_MODEL: adjusted_rmst() returned no bootstrap CI (adjustedsurv() was not fit with bootstrap=TRUE, or bootstrap failed) -- refusing to report a point estimate with no interval (P2 sec 4.6 mine B-3).", call. = FALSE)
  }

  # Sign self-check (NP-02, P2 sec 4.6 mine B-2: adjusted_rmst()'s default
  # contrast direction is reference-minus-exposed, and a wrong group_1/
  # group_2 pairing gives a same-magnitude, opposite-sign, equally
  # plausible-looking number). A single point at t=tau is NOT a valid check
  # here (the two curves can legitimately cross inside [0,tau], so the sign
  # of the curve gap AT tau need not match the sign of the AREA between the
  # curves over [0,tau] -- verified against a zero-early-effect DGP during
  # this module's own testing). The robust check is to independently
  # trapezoidal-integrate each group's adjusted survival curve from
  # adjsurv$adj (the raw curve data adjusted_rmst() itself is built from) and
  # compare that manual RMST difference to the one adjusted_rmst() returned
  # -- matched to <1% in every case tested; a real group_1/group_2 mix-up
  # flips the sign outright, which this catches unambiguously.
  .trapz_rmst <- function(adj_df, g, to) {
    sub <- adj_df[as.character(adj_df$group) == g & adj_df$time <= to, ]
    sub <- sub[order(sub$time), ]
    if (!nrow(sub)) return(NA_real_)
    tt <- c(sub$time, to); ss <- c(sub$surv, sub$surv[nrow(sub)])
    sum(diff(tt) * (utils::head(ss, -1) + utils::tail(ss, -1)) / 2)
  }
  adj_df <- adjsurv$adj
  manual_diff <- .trapz_rmst(adj_df, lv[2], tau) - .trapz_rmst(adj_df, lv[1], tau)
  rel_gap <- if (abs(r$diff) > 1e-8) abs(manual_diff - r$diff) / max(abs(r$diff), abs(manual_diff)) else abs(manual_diff - r$diff)
  if (sign(manual_diff) != sign(r$diff) && abs(manual_diff) > 1e-6 && abs(r$diff) > 1e-6) {
    stop(sprintf(paste("MS_SIGN_MISMATCH: adjusted_rmst() returned diff=%.4f but independently",
                       "trapezoidal-integrating the same adjusted curves gives %.4f -- opposite sign.",
                       "This is the contrast-direction mine in P2 sec 4.6 (adjusted_rmst()'s default is",
                       "reference-minus-exposed); re-check group_1='%s'/group_2='%s' before trusting this number."),
                r$diff, manual_diff, lv[2], lv[1]), call. = FALSE)
  }
  if (rel_gap > 0.10) {
    warning(sprintf("MS_SIGN_MISMATCH_CHECK_LOOSE: adjusted_rmst() diff=%.4f vs manually integrated %.4f differ by %.1f%% -- within tolerance for grid discretization but worth a second look.",
                    r$diff, manual_diff, 100 * rel_gap), call. = FALSE)
  }

  list(tau = tau, times_grid = times_grid, adjsurv = adjsurv, rmst_diff = r,
       group_1 = lv[2], group_2 = lv[1], n_boot = n_boot, n_grid = n_pts)
}

# =============================================================================
# 6. Milestone survival (P2 sec 5)
# =============================================================================

#' milestone_survival(): per-group KM rate, plus a CRUDE cumincglm() risk
#' difference (unadjusted -- always computed, and always the one paired with
#' the crude KM rates above so the two can never point opposite directions),
#' plus, when `covars` is non-empty, a SEPARATE adjusted cumincglm() risk
#' difference under its own list element (never merged into the same column
#' as the crude one -- P2 sec 5, acceptance report blocker: an earlier
#' version fitted only the adjusted model and paired its coefficient with
#' the crude KM rates, so the printed "absolute difference" could have the
#' opposite sign from (and a different magnitude than) surv1-surv0 in the
#' same sentence/row).
#'
#' `exposure_type = "multilevel"` wraps the exposure in factor() in both the
#' KM formula (so survfit() strata by level, not treat it as a numeric
#' covariate) and the cumincglm() formula (so the fitted contrasts are
#' per-LEVEL indicator coefficients versus the reference level, not a single
#' per-one-unit slope) -- acceptance report blocker: an earlier version left
#' a >=3-level exposure NUMERIC in the milestone model, so only two of the
#' levels' KM rates ever got paired with a contrast, and that contrast was
#' the wrong quantity (a per-unit slope, not a level-vs-reference risk
#' difference).
#'
#' Uses eventglm::cumincglm(), whose coefficient IS the risk difference
#' (1 - S), verified in P2 sec 5 to match 1-KM to 4 decimal places.
milestone_survival <- function(data, time, event, exposure, milestones, covars = character(0),
                               exposure_type = c("binary", "multilevel"), alpha = 0.05) {
  exposure_type <- match.arg(exposure_type)
  is_ml <- identical(exposure_type, "multilevel")
  exposure_term <- if (is_ml) sprintf("factor(%s)", exposure) else exposure
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f_km <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time, event, exposure_term))
  # C9: the Methods text says "log-log confidence intervals", so the interval
  # is requested as log-log (survfit's own default is "log"); C5: at 1 - alpha.
  sf <- survival::survfit(f_km, data = data, conf.int = 1 - alpha, conf.type = "log-log")

  .diff_rows <- function(fit, t) {
    s <- summary(fit)$coefficients
    exp_rows <- s[rownames(s) != "(Intercept)", , drop = FALSE]
    if (!nrow(exp_rows)) return(NULL)
    data.frame(milestone = t, term = rownames(exp_rows),
              risk_diff = -unname(exp_rows[, "Estimate"]), se = unname(exp_rows[, "Std. Error"]),
              ci_low = -unname(exp_rows[, "Estimate"]) - stats::qnorm(1 - alpha / 2) * unname(exp_rows[, "Std. Error"]),
              ci_high = -unname(exp_rows[, "Estimate"]) + stats::qnorm(1 - alpha / 2) * unname(exp_rows[, "Std. Error"]),
              p_value = unname(exp_rows[, "Pr(>|z|)"]), stringsAsFactors = FALSE)
  }

  rows <- lapply(milestones, function(t) {
    sm <- summary(sf, times = t, extend = TRUE)
    km_df <- data.frame(milestone = t, group = as.character(sm$strata), surv = sm$surv,
                        surv_lo = sm$lower, surv_hi = sm$upper, n_risk = sm$n.risk, stringsAsFactors = FALSE)
    f_crude <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time, event, exposure_term))
    fit_crude <- eventglm::cumincglm(f_crude, time = t, data = data, model.censoring = "independent")
    rd_crude <- .diff_rows(fit_crude, t)
    rd_adj <- NULL
    if (length(covars)) {
      f_adj <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s%s", time, event, exposure_term, covar_txt))
      fit_adj <- eventglm::cumincglm(f_adj, time = t, data = data, model.censoring = "independent")
      rd_adj <- .diff_rows(fit_adj, t)
    }
    list(km = km_df, risk_diff_crude = rd_crude, risk_diff_adjusted = rd_adj)
  })
  list(km = do.call(rbind, lapply(rows, `[[`, "km")),
      risk_diff_crude = do.call(rbind, lapply(rows, `[[`, "risk_diff_crude")),
      risk_diff_adjusted = if (length(covars)) do.call(rbind, lapply(rows, `[[`, "risk_diff_adjusted")) else NULL)
}
# NOTE on sign: cumincglm() models cumulative INCIDENCE (P(event by t)); its
# coefficient is a risk (incidence) difference. This module reports a
# SURVIVAL difference (S = 1 - cuminc), so risk_diff above is negated: a
# positive risk_diff here means "the [level] group has HIGHER survival than
# the reference level", matching the sign convention of the KM survival
# rates in the same table.

# =============================================================================
# 6b. Survival-curve crossing detection (P2 sec 1.3 highest-severity row /
# sec 2.3) -- inspects the curves themselves, not an implied-HR heuristic.
# =============================================================================

#' detect_survival_curve_crossing(): evaluate two groups' step-function
#' survival curves on a common grid over [0, tau] (built from the union of
#' their own observed jump times, never a caller-supplied coarse grid) and
#' report whether the sign of the pairwise difference changes -- i.e. the
#' curves genuinely cross, in EITHER direction.
#'
#' Replaces an earlier "crossing_detected" heuristic that was one-directional
#' by construction (required delta_loghr<0 AND hr_start>1 AND hr_end<1,
#' i.e. only "protective early, harmful late") and so silently missed the
#' mirror-image reversal, and missed real crossings entirely whenever the
#' implied end-to-end hazard ratio never crossed 1 even though the actual
#' curves did (acceptance report blocker).
#'
#' `df` needs columns time/`surv_col`/`group_col` (works directly on the
#' data.frame built for the KM figure, or on adjustedCurves' adjsurv$adj).
#'
#' `min_gap`/`min_share` (acceptance report blocker): a bare sign change of
#' the pairwise difference, however small, used to count as "crosses" --
#' with no magnitude or duration floor, floating-point-scale noise (measured:
#' 0.0222 = 2.2 absolute percentage points of survival, on an exactly
#' proportional, HR=1.00-by-construction dataset) fired the crossing rule
#' and demoted the user's declared --primary cox in Methods/Results, with no
#' gate at all -- unlike zph_classify()'s own magnitude_threshold, which IS
#' gated and recorded in provenance/. A sign only counts toward "crosses" if
#' the gap reaches `min_gap` (default 0.02, i.e. 2 percentage points of
#' survival probability) AND that sign holds over at least `min_share`
#' (default 0.10 = 10%) of total follow-up time [0, tau] -- both signs must
#' clear the floor for a genuine, non-trivial crossing. Share is
#' TIME-weighted (integrated over the grid), not counted by grid point,
#' since KM/adjusted-curve jump times are not evenly spaced.
detect_survival_curve_crossing <- function(df, group1, group0, tau,
                                           time_col = "time", surv_col = "surv", group_col = "group",
                                           min_gap = 0.02, min_share = 0.10) {
  g1 <- df[as.character(df[[group_col]]) == as.character(group1), , drop = FALSE]
  g0 <- df[as.character(df[[group_col]]) == as.character(group0), , drop = FALSE]
  g1 <- g1[order(g1[[time_col]]), ]; g0 <- g0[order(g0[[time_col]]), ]
  if (!nrow(g1) || !nrow(g0)) {
    return(list(crosses = NA, reason = "one or both groups have no rows in the survival-curve data."))
  }
  grid <- sort(unique(pmin(c(0, g1[[time_col]], g0[[time_col]], tau), tau)))
  if (length(grid) < 2) {
    return(list(crosses = FALSE, grid = grid, diff = numeric(0), group1 = group1, group0 = group0,
                min_gap = min_gap, min_share = min_share,
                reason = "fewer than 2 distinct time points in [0, tau]; no crossing evaluated."))
  }
  step_at <- function(g, t) {
    idx <- findInterval(t, g[[time_col]])
    ifelse(idx == 0, 1, g[[surv_col]][pmin(pmax(idx, 1), nrow(g))])
  }
  d <- step_at(g1, grid) - step_at(g0, grid)
  seg_w <- diff(grid)                      # time-width of interval (grid[i], grid[i+1]]
  seg_sign <- sign(d[-1])                  # sign of the diff holding over that interval
  seg_big <- abs(d[-1]) >= min_gap
  total_t <- max(grid) - min(grid)
  w_pos <- sum(seg_w[seg_big & seg_sign > 0])
  w_neg <- sum(seg_w[seg_big & seg_sign < 0])
  share_pos <- if (total_t > 0) w_pos / total_t else 0
  share_neg <- if (total_t > 0) w_neg / total_t else 0
  crosses <- total_t > 0 && share_pos >= min_share && share_neg >= min_share
  list(crosses = isTRUE(crosses), grid = grid, diff = d, group1 = group1, group0 = group0,
      min_gap = min_gap, min_share = min_share, share_pos = share_pos, share_neg = share_neg,
      reason = sprintf(paste("share of follow-up with %s ahead by >=%.3f: %.1f%%; share with %s ahead",
                             "by >=%.3f: %.1f%% (a non-trivial crossing requires >=%.0f%% in BOTH directions)."),
                       group1, min_gap, 100 * share_pos, group0, min_gap, 100 * share_neg, 100 * min_share))
}

# =============================================================================
# 6b. Survey-design plumbing (WP-F2 F2.1): ONE full design, domains by subset()
# =============================================================================
# Every design-based helper below receives a design that was built ONCE, on
# the FULL input rows, by nonph_prepare_design() (the shared build_design()),
# and reaches its analysis set through safe_domain()/subset(). No helper calls
# survey::svydesign() on filtered rows: that drops the stratum/PSU bookkeeping
# of every excluded row and can silently shrink a standard error when a
# stratum is thinned (assoc-workflow P0 sec 1.2's "decisive experiment").
NONPH_CC_COL <- ".nonph_cc"

.nonph_need_design_api <- function() {
  if (!exists("build_design", mode = "function") || !exists("safe_domain", mode = "function")) {
    stop("MS_INVALID_PARAMETER: _shared/scripts/survey_design.R (build_design()/safe_domain()) must be source()d before the design-based helpers are used.", call. = FALSE)
  }
  invisible(TRUE)
}

# Lonely-PSU handling exactly as survey_design.R documents: the library's own
# default (attribute ms_lonely_psu_default, "adjust") is set for the duration of
# the calling helper. Returns the previous option list; the caller restores it
# with on.exit(options(old)).
.nonph_lonely_psu <- function(design) {
  lp <- attr(design, "ms_lonely_psu_default")
  if (is.null(lp)) lp <- "adjust"
  options(survey.lonely.psu = lp)
}

.nonph_design_info <- function(design) {
  w <- attr(design, "ms_weight_var")
  if (is.null(w)) {
    stop("MS_INVALID_PARAMETER: 'design' was not built by build_design() (no ms_weight_var attribute); build it with nonph_prepare_design().", call. = FALSE)
  }
  list(weights = w, strata = attr(design, "ms_svy_strata"), psu = attr(design, "ms_svy_psu"),
       nest = isTRUE(attr(design, "ms_svy_nest")))
}

# The design's own row data without the bookkeeping columns build_design() /
# safe_domain() add (".ms_weight", ".ms_keep"), so a re-split of those rows can
# be handed to build_design() again without name clashes.
.nonph_design_data <- function(design) {
  v <- design$variables
  v[, !grepl("^\\.ms_(weight|keep)", names(v)), drop = FALSE]
}

# subset() stores its whole call -- which embeds the full design and its data --
# in the result, and survey's print method echoes that call on every svycoxph();
# keep the domain's recorded call short (provenance of the domain is in the
# ms_domain_desc attribute safe_domain() sets).
.nonph_slim_call <- function(des) {
  des$call <- call("subset", as.name("design"), as.name(".nonph_domain"))
  des
}

# rbind() that fills the columns `b` lacks with typed NA (factor levels kept).
.nonph_rbind_fill <- function(a, b) {
  for (cn in setdiff(names(a), names(b))) b[[cn]] <- a[[cn]][rep(NA_integer_, nrow(b))]
  b <- b[, names(a), drop = FALSE]
  rownames(a) <- NULL; rownames(b) <- NULL
  rbind(a, b)
}

# Attach per-row pseudo-values to the FULL design: `fn(dcc)` is evaluated on the
# complete-case rows and must return one value per row; excluded rows get NA.
# Returns the complete-case DOMAIN of that augmented full design.
.nonph_attach_pseudo <- function(design, cc_col, col, fn) {
  vars <- design$variables
  idx <- which(as.logical(vars[[cc_col]]))
  dcc <- .nonph_design_data(design)[idx, , drop = FALSE]
  po <- fn(dcc)
  if (length(po) != length(idx)) {
    stop(sprintf("MS_MODEL_FAILED: pseudo-observation step returned %d values for %d complete-case rows.", length(po), length(idx)), call. = FALSE)
  }
  design$variables[[col]] <- NA_real_
  design$variables[[col]][idx] <- po
  .nonph_slim_call(safe_domain(design, expr = cc_col, label = "complete-case set (pseudo-observation regression)"))
}

#' nonph_prepare_design(): build the survey design ONCE on the FULL input rows
#' (all rows, including those with incomplete model variables) and return it
#' with the logical complete-case column `cc_col`. Reach the analysis set with
#' safe_domain(des, expr = cc_col) (see nonph_cc_domain()). Rows with a missing
#' weight/stratum/PSU AND an incomplete model-variable set cannot carry any
#' design information and are left out of the design; a missing design value
#' on an analysable row is a typed refusal.
nonph_prepare_design <- function(data, cc, weights, svy_strata, svy_psu, svy_nest = TRUE,
                                 cc_col = NONPH_CC_COL) {
  .nonph_need_design_api()
  data[[cc_col]] <- as.logical(cc)
  dcols <- c(weights, svy_strata, svy_psu)
  miss <- setdiff(dcols, names(data))
  if (length(miss)) stop(sprintf("MS_MISSING_COLUMNS: %s", paste(miss, collapse = ", ")), call. = FALSE)
  bad <- !stats::complete.cases(data[, dcols, drop = FALSE])
  if (any(bad & data[[cc_col]])) {
    stop(sprintf("MS_SURVEY_INCOMPLETE: %d analysable row(s) have a missing weight / stratum / PSU value; a declared design must be complete on every row that enters the analysis.",
                 sum(bad & data[[cc_col]])), call. = FALSE)
  }
  data <- data[!bad, , drop = FALSE]
  build_design(data, weights = weights, svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
}

#' nonph_cc_domain(): the complete-case domain of a nonph_prepare_design() design.
nonph_cc_domain <- function(design, cc_col = NONPH_CC_COL) {
  .nonph_need_design_api()
  .nonph_slim_call(safe_domain(design, expr = cc_col, label = "complete-case set (exposure + time + event + Model 3 covariates)"))
}

# =============================================================================
# 7. Complex-survey PH test (P2 sec 8.1/8.2)
# =============================================================================

#' ph_wald_design(): the formal design-based PH judgment under a complex
#' survey design (P2 sec 8.2). Splits at `cuts`, rebuilds the survey design
#' on the split data with the ORIGINAL ids/strata/weights (never ids=~id,
#' P2 sec 8.2 MUST rule), and runs a joint design-based Wald test on the
#' period dummies. degf() before/after the split MUST match -- asserted here.
#'
#' WP-F2 F2.1: `design` is the FULL design from nonph_prepare_design() (all
#' input rows, a logical complete-case column `cc_col`). A counting-process
#' split changes the row set, so the split design has to be constructed once
#' more -- through the sanctioned build_design() on the split complete-case rows
#' PLUS every excluded row carried through unsplit (so the stratum/PSU
#' bookkeeping of the excluded rows is retained) -- and the analysis is then
#' reached by safe_domain() on that column, never by filtering first.
ph_wald_design <- function(design, time, event, exposure, cuts, covars = character(0),
                           alpha = 0.05, cc_col = NONPH_CC_COL) {
  .nonph_need_design_api()
  old_lp <- .nonph_lonely_psu(design); on.exit(options(old_lp), add = TRUE)
  info <- .nonph_design_info(design)
  vars <- .nonph_design_data(design)
  cc <- as.logical(vars[[cc_col]])
  des_cc <- safe_domain(design, expr = cc_col, label = "complete-case set (unsplit)")
  ds <- piecewise_split(vars[cc, , drop = FALSE], time, event, cuts)
  ds <- build_period_dummies(ds, exposure)
  ds_all <- .nonph_rbind_fill(ds, vars[!cc, , drop = FALSE])
  des_split_full <- build_design(ds_all, weights = info$weights, svy_strata = info$strata,
                                 svy_psu = info$psu, svy_nest = info$nest)
  des_split <- .nonph_slim_call(safe_domain(des_split_full, expr = cc_col, label = "complete-case set (period-split)"))
  if (survey::degf(des_cc) != survey::degf(des_split)) {
    stop(sprintf("MS_DESIGN_MISMATCH: degf() before split (%d) != after split (%d) -- the split design was not rebuilt on the original ids/strata (P2 sec 8.2).",
                survey::degf(des_cc), survey::degf(des_split)), call. = FALSE)
  }
  itest <- piecewise_interaction_p(ds, exposure, covars = covars, design = des_split,
                                   dummy_cols = attr(ds, "dummy_cols"))
  pw <- piecewise_hr(ds, exposure, covars = covars, design = des_split, alpha = alpha)
  list(interaction_test = itest, piecewise_hr = pw, design_df = survey::degf(des_split), split_data = ds)
}

# =============================================================================
# 8. Weighted RMST / milestone via pseudo-observations + svyglm (P2 sec 8.3/8.4)
# =============================================================================

#' rmst_weighted(): the ONLY sanctioned route to a design-based weighted
#' RMST (P2 sec 8.3 -- survfit(weights=)$se(rmean) is banned, MS_INVALID_SE;
#' see the NEVER list). Pseudo-observations from an UNWEIGHTED KM (via
#' eventglm::rmeanglm) are regressed with svyglm() under the real design, so
#' the point estimate is weight-aware and the SE is design-based. This is a
#' pragmatic approximation, not an asymptotically rigorous design-based RMST
#' estimator (P2 sec 8.3's honest caveat) -- MUST be stated in Methods.
#'
#' WP-F2 F2.1: `design` is the FULL design from nonph_prepare_design() (all input
#' rows plus a logical complete-case column `cc_col`). The pseudo-values are
#' computed on the complete-case rows only and attached to the FULL design as
#' a column (NA on excluded rows); the regression then runs on safe_domain() of
#' that column, so the design is never rebuilt from filtered rows.
rmst_weighted <- function(design, time, event, exposure, tau,
                          covars = character(0), alpha = 0.05, cc_col = NONPH_CC_COL) {
  .nonph_need_design_api()
  old_lp <- .nonph_lonely_psu(design); on.exit(options(old_lp), add = TRUE)
  f_po <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ 1", time, event))
  des <- .nonph_attach_pseudo(design, cc_col, ".nonph_po", function(dcc)
    as.numeric(eventglm::rmeanglm(f_po, time = tau, data = dcc, model.censoring = "independent")$y))
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f <- stats::as.formula(sprintf(".nonph_po ~ %s%s", exposure, covar_txt))
  m <- survey::svyglm(f, design = des)
  # C7: the interval and the P value must share ONE reference distribution.
  # confint(ddf = degf(des)) is a t interval on the design df, while
  # summary(m) reports P on svyglm's residual df -- two different references,
  # so a CI could exclude 0 while P > alpha. P is therefore recomputed here
  # from the same t(degf(design)) distribution the interval uses.
  ddf <- survey::degf(des)
  ci <- stats::confint(m, ddf = ddf, level = 1 - alpha)
  s <- summary(m)$coefficients
  p_ddf <- 2 * stats::pt(-abs(s[, "Estimate"] / s[, "Std. Error"]), df = ddf)
  out <- data.frame(term = rownames(s), estimate = s[, "Estimate"], se = s[, "Std. Error"],
                    ci_low = ci[, 1], ci_high = ci[, 2], p_value = unname(p_ddf), design_df = ddf,
                    tau = tau, method = "pseudo_observation_svyglm", stringsAsFactors = FALSE)
  # Evidence tag for the NP-08 QC self-audit (P2 sec 8.3): this SE came from
  # the sanctioned pseudo-observation + svyglm() route, never from
  # survfit(weights=)$se(rmean) -- forbid_survfit_weighted_se() is the
  # enforcement point for the banned route, so reaching here without that
  # stop() firing IS the positive evidence. run_nonph.R reads this attribute
  # into qc_ctx instead of a hardcoded literal.
  attr(out, "se_contract_ok") <- TRUE
  out
}

#' milestone_weighted(): same pseudo-observation approach, cumincglm() in
#' place of rmeanglm() (P2 sec 8.4).
#' Same FULL-design + complete-case-column contract as rmst_weighted() (F2.1).
milestone_weighted <- function(design, time, event, exposure, milestone,
                               covars = character(0), alpha = 0.05, cc_col = NONPH_CC_COL) {
  .nonph_need_design_api()
  old_lp <- .nonph_lonely_psu(design); on.exit(options(old_lp), add = TRUE)
  f_po <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ 1", time, event))
  des <- .nonph_attach_pseudo(design, cc_col, ".nonph_po_ci", function(dcc)
    as.numeric(eventglm::cumincglm(f_po, time = milestone, data = dcc, model.censoring = "independent")$y))
  covar_txt <- if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""
  f <- stats::as.formula(sprintf(".nonph_po_ci ~ %s%s", exposure, covar_txt))
  m <- survey::svyglm(f, design = des)
  # C7: P from the same t(degf(design)) reference as the interval (see rmst_weighted()).
  ddf <- survey::degf(des)
  ci <- stats::confint(m, ddf = ddf, level = 1 - alpha)
  s <- summary(m)$coefficients
  p_ddf <- 2 * stats::pt(-abs(s[, "Estimate"] / s[, "Std. Error"]), df = ddf)
  # negate for the survival-difference sign convention (see milestone_survival note above)
  out <- data.frame(term = rownames(s), risk_diff = -s[, "Estimate"], se = s[, "Std. Error"],
                    ci_low = -ci[, 2], ci_high = -ci[, 1], p_value = unname(p_ddf), design_df = ddf,
                    milestone = milestone, method = "pseudo_observation_svyglm", stringsAsFactors = FALSE)
  attr(out, "se_contract_ok") <- TRUE  # see rmst_weighted()'s comment
  out
}

# MS_INVALID_SE guard: call this instead of ever reading summary(survfit(...,
# weights=w))$table's se(rmean) column (P2 sec 8.3: 50.6x too small).
forbid_survfit_weighted_se <- function() {
  stop(paste("MS_INVALID_SE: survfit(weights = <sampling weight>)'s se(rmean) treats the sampling weight",
             "as a frequency weight and understates the true design-based SE by roughly 50-fold",
             "(P2 sec 8.3, measured). Use rmst_weighted() instead."), call. = FALSE)
}

# =============================================================================
# 9. Opt-in weighted log-rank (P2 sec 6) -- never in the default run
# =============================================================================

#' weighted_logrank_fh(): Fleming-Harrington (rho,gamma) weighted log-rank
#' tests via nphRCT::wlrt(). Opt-in only (--weighted-logrank); never part of
#' the four-item default output (P2 sec 6's verdict). nphRCT 0.1.1 has no
#' maxcombo() export -- do not attempt to call it (P2 sec 0.2's mine).
weighted_logrank_fh <- function(data, time, event, exposure, specs) {
  if (!requireNamespace("nphRCT", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: package 'nphRCT' is required for --weighted-logrank (install.packages('nphRCT')).", call. = FALSE)
  }
  f <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time, event, exposure))
  rows <- lapply(specs, function(sp) {
    # wlrt() returns a one-row data.frame(u, v_u, z, trt_group) -- no p
    # column of its own (verified by this module's own testing); z is the
    # standardized weighted log-rank statistic, two-sided P from pnorm().
    r <- nphRCT::wlrt(formula = f, data = data, method = "fh", rho = sp$rho, gamma = sp$gamma)
    data.frame(test = sprintf("FH(rho=%s,gamma=%s)", sp$rho, sp$gamma), z = r$z[1],
              p_value = 2 * stats::pnorm(-abs(r$z[1])), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# =============================================================================
# 10. effect_table.R row builders (P2 sec 13.5's mapping)
# =============================================================================

#' piecewise_to_effect_table(): P2 sec 13.5's mapping for the piecewise-HR
#' table (effect_type="HR", level=period label) plus a final row for the
#' overall interaction P (effect_type="other").
piecewise_to_effect_table <- function(et, pw, itest, exposure, analysis_id = "piecewise_hr",
                                      model_spec_hash = NA_character_, weighted = FALSE, design_df = NA_real_,
                                      ci_level = 0.95) {
  .add_rows_ci <- function(...) add_effect_rows(..., ci_level = ci_level)
  for (i in seq_len(nrow(pw))) {
    # major fix (sparse-data guardrail): a period with zero events has
    # estimate=NA by construction (coxph() cannot fit a hazard ratio with no
    # events in a stratum) -- validate_effect_table()'s documented exception
    # for a genuinely-not-estimable estimate requires `notes` to say why, or
    # it is rejected as MS_SCHEMA_INVALID ("required column 'estimate' is
    # NA/empty"). An earlier version left notes NA here, so every zero-event
    # period failed effect-table validation with no explanation attached.
    #
    # C6: the not-estimable reason now comes from piecewise_hr()'s own `note`
    # (no events in one arm / coxph non-convergence), not only the
    # zero-total-events case.
    ne_note <- if (!is.null(pw$note) && !is.na(pw$note[i])) pw$note[i] else
      if (isTRUE(is.na(pw$n_events[i])) ) NA_character_ else
      if (isTRUE(pw$n_events[i] == 0)) "not estimable: zero events in this period" else NA_character_
    et <- .add_rows_ci(et, term = exposure, level = pw$period[i], analysis_id = analysis_id,
                          effect_type = "HR", estimate = pw$hr[i], ci_low = pw$ci_low[i], ci_high = pw$ci_high[i],
                          p_value = pw$p_value[i], n_unweighted = pw$n_unweighted[i], n_events = pw$n_events[i],
                          weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                          test_name = "coxph_strata_period", notes = ne_note)
  }
  et <- .add_rows_ci(et, term = exposure, level = "P for interaction with time", analysis_id = analysis_id,
                        effect_type = "other", estimate = itest$p_value, n_unweighted = pw$n_unweighted[1],
                        weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                        test_name = itest$method, p_value = itest$p_value)
  et
}

#' rmst_to_effect_table(): diff / ratio / RMTL-ratio rows (P2 sec 13.5 vocab:
#' rmst_diff / rmst_ratio / rmtl_ratio -- accepted by validate_effect_table()
#' with a warning only, see open_issue #3). `rmst_obj` is the list returned
#' by rmst_unweighted() (tau / unadjusted / adjusted). Field names below are
#' rmst2()'s own, verified in P2 sec 4.1: the no-covariates call returns
#' `unadjusted.result` (one data.frame, three rows: diff/ratio/RMTL-ratio);
#' the covariates= call returns three SEPARATE data.frames instead
#' (RMST.difference.adjusted / RMST.ratio.adjusted / RMTL.ratio.adjusted),
#' each with an "arm" row on the coef/se/z/p/lower/upper scale of a GLM --
#' the two shapes are not interchangeable, so this function branches on
#' whether `adjusted` was requested rather than trying to unify them.
#' rmst_to_effect_table(): ALWAYS writes the unadjusted diff/ratio/RMTL-ratio
#' rows plus the per-group RMST rows (P2 sec 12 Table 3 requires per-group
#' RMST with CI, not just the contrast). When `rmst_obj$adjusted` is present
#' (an --adjust run), the adjusted diff/ratio/RMTL-ratio rows are written
#' TOO, under a distinct analysis_id ("<analysis_id>_adjusted") -- this
#' function never returns early after writing only one of the two blocks
#' (acceptance report blocker: an earlier version wrote ONLY the adjusted
#' block on an --adjust run, so the adjusted RMST never reached the same
#' effect_table row the unadjusted number always got, and Table 3 / the
#' drafted prose -- which read off the unadjusted route -- silently diverged
#' from the machine-readable table on both sign and significance).
rmst_to_effect_table <- function(et, rmst_obj, analysis_id, n_unweighted, n_events = NA_integer_,
                                 model_spec_hash = NA_character_, weighted = FALSE, design_df = NA_real_,
                                 ci_level = 0.95) {
  .add_rows_ci <- function(...) add_effect_rows(..., ci_level = ci_level)
  u <- rmst_obj$unadjusted$unadjusted.result
  et <- .add_rows_ci(et, term = "exposure", analysis_id = analysis_id, effect_type = "rmst_diff",
                        estimate = u["RMST (arm=1)-(arm=0)", "Est."], ci_low = u["RMST (arm=1)-(arm=0)", .rm2col(u, "lower")],
                        ci_high = u["RMST (arm=1)-(arm=0)", .rm2col(u, "upper")], p_value = u["RMST (arm=1)-(arm=0)", "p"],
                        n_unweighted = n_unweighted, n_events = n_events,
                        weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                        notes = "unadjusted RMST difference (survRM2::rmst2)")
  et <- .add_rows_ci(et, term = "exposure", analysis_id = analysis_id, effect_type = "rmst_ratio",
                        estimate = u["RMST (arm=1)/(arm=0)", "Est."], ci_low = u["RMST (arm=1)/(arm=0)", .rm2col(u, "lower")],
                        ci_high = u["RMST (arm=1)/(arm=0)", .rm2col(u, "upper")], p_value = u["RMST (arm=1)/(arm=0)", "p"],
                        n_unweighted = n_unweighted, n_events = n_events,
                        weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                        notes = "unadjusted RMST ratio")
  et <- .add_rows_ci(et, term = "exposure", analysis_id = analysis_id, effect_type = "rmtl_ratio",
                        estimate = u["RMTL (arm=1)/(arm=0)", "Est."], ci_low = u["RMTL (arm=1)/(arm=0)", .rm2col(u, "lower")],
                        ci_high = u["RMTL (arm=1)/(arm=0)", .rm2col(u, "upper")], p_value = u["RMTL (arm=1)/(arm=0)", "p"],
                        n_unweighted = n_unweighted, n_events = n_events,
                        weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                        notes = "unadjusted RMTL ratio")
  r1 <- rmst_obj$unadjusted$RMST.arm1$rmst; r0 <- rmst_obj$unadjusted$RMST.arm0$rmst
  et <- .add_rows_ci(et, term = "exposure", level = "arm=1", analysis_id = analysis_id, effect_type = "rmst",
                        estimate = r1[["Est."]], ci_low = r1[[.rm2col(r1, "lower")]], ci_high = r1[[.rm2col(r1, "upper")]],
                        n_unweighted = n_unweighted, n_events = n_events, weighted = weighted, design_df = design_df,
                        model_spec_hash = model_spec_hash, notes = "per-group RMST, arm=1")
  et <- .add_rows_ci(et, term = "exposure", level = "arm=0", analysis_id = analysis_id, effect_type = "rmst",
                        estimate = r0[["Est."]], ci_low = r0[[.rm2col(r0, "lower")]], ci_high = r0[[.rm2col(r0, "upper")]],
                        n_unweighted = n_unweighted, n_events = n_events, weighted = weighted, design_df = design_df,
                        model_spec_hash = model_spec_hash, notes = "per-group RMST, arm=0")

  if (!is.null(rmst_obj$adjusted)) {
    ad <- rmst_obj$adjusted
    .arm_row <- function(df) df[rownames(df) == "arm", , drop = FALSE]
    dd <- .arm_row(ad$RMST.difference.adjusted)
    # RMST.ratio.adjusted / RMTL.ratio.adjusted are the SAME model on a log
    # link: "coef"/"se(coef)"/"z" are log-scale, but their OWN "exp(coef)"/
    # "lower .95"/"upper .95" columns are already back-transformed (verified
    # by this module's own test: lower/upper bracket exp(coef) directly).
    # Re-exponentiating lower/upper here (an earlier version of this
    # function did exactly that) silently produced an estimate outside its
    # own CI -- caught by validate_effect_table()'s self-consistency check.
    rr <- .arm_row(ad$RMST.ratio.adjusted)
    tt <- .arm_row(ad$RMTL.ratio.adjusted)
    adj_id <- paste0(analysis_id, "_adjusted")
    et <- .add_rows_ci(et, term = "exposure", analysis_id = adj_id, effect_type = "rmst_diff",
                          estimate = dd[1, "coef"], ci_low = dd[1, .rm2col(dd, "lower")], ci_high = dd[1, .rm2col(dd, "upper")],
                          p_value = dd[1, "p"], n_unweighted = n_unweighted, n_events = n_events,
                          weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                          notes = "IPCW-ANCOVA adjusted RMST difference (survRM2::rmst2 covariates=)")
    et <- .add_rows_ci(et, term = "exposure", analysis_id = adj_id, effect_type = "rmst_ratio",
                          estimate = rr[1, "exp(coef)"], ci_low = rr[1, .rm2col(rr, "lower")], ci_high = rr[1, .rm2col(rr, "upper")],
                          p_value = rr[1, "p"], n_unweighted = n_unweighted, n_events = n_events,
                          weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                          notes = "IPCW-ANCOVA adjusted RMST ratio")
    et <- .add_rows_ci(et, term = "exposure", analysis_id = adj_id, effect_type = "rmtl_ratio",
                          estimate = tt[1, "exp(coef)"], ci_low = tt[1, .rm2col(tt, "lower")], ci_high = tt[1, .rm2col(tt, "upper")],
                          p_value = tt[1, "p"], n_unweighted = n_unweighted, n_events = n_events,
                          weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                          notes = "IPCW-ANCOVA adjusted RMTL ratio")
  }
  et
}

#' milestone_to_effect_table(): surv_prob rows (per group, per milestone) +
#' CRUDE risk_diff rows (analysis_id, P2 sec 13.5 vocab) + ADJUSTED risk_diff
#' rows under "<analysis_id>_adjusted" when ms$risk_diff_adjusted is present
#' -- kept on a separate analysis_id from the crude rows so a machine reader
#' can never mix the two (acceptance report blocker: the crude KM group
#' rates and an adjusted risk difference used to land in the same row).
milestone_to_effect_table <- function(et, ms, n_unweighted, analysis_id = "milestone", model_spec_hash = NA_character_,
                                      weighted = FALSE, design_df = NA_real_, ci_level = 0.95) {
  .add_rows_ci <- function(...) add_effect_rows(..., ci_level = ci_level)
  km <- ms$km
  for (i in seq_len(nrow(km))) {
    et <- .add_rows_ci(et, term = "exposure", level = km$group[i], analysis_id = analysis_id,
                          effect_type = "surv_prob", estimate = km$surv[i], ci_low = km$surv_lo[i],
                          ci_high = km$surv_hi[i], n_unweighted = km$n_risk[i], weighted = weighted,
                          design_df = design_df, model_spec_hash = model_spec_hash,
                          notes = sprintf("milestone=%s", km$milestone[i]))
  }
  rd <- ms$risk_diff_crude
  for (i in seq_len(nrow(rd))) {
    et <- .add_rows_ci(et, term = rd$term[i], level = sprintf("milestone=%s", rd$milestone[i]),
                          analysis_id = analysis_id, effect_type = "risk_diff", estimate = rd$risk_diff[i],
                          ci_low = rd$ci_low[i], ci_high = rd$ci_high[i], p_value = rd$p_value[i],
                          n_unweighted = n_unweighted,
                          weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                          test_name = "cumincglm", notes = "crude (unadjusted)")
  }
  ra <- ms$risk_diff_adjusted
  if (!is.null(ra) && nrow(ra)) {
    for (i in seq_len(nrow(ra))) {
      et <- .add_rows_ci(et, term = ra$term[i], level = sprintf("milestone=%s", ra$milestone[i]),
                            analysis_id = paste0(analysis_id, "_adjusted"), effect_type = "risk_diff",
                            estimate = ra$risk_diff[i], ci_low = ra$ci_low[i], ci_high = ra$ci_high[i],
                            p_value = ra$p_value[i], n_unweighted = n_unweighted,
                            weighted = weighted, design_df = design_df, model_spec_hash = model_spec_hash,
                            test_name = "cumincglm", notes = "covariate-adjusted")
    }
  }
  et
}

#' zph_to_effect_table(): PH diagnostic rows (effect_type="other",
#' test_name="Grambsch-Therneau", estimate=GLOBAL chisq, P2 sec 13.5's mapping).
zph_to_effect_table <- function(et, diag, n_unweighted, analysis_id = "ph_diagnostics", model_spec_hash = NA_character_) {
  for (i in seq_len(nrow(diag))) {
    r <- diag[i, ]
    et <- add_effect_rows(et, term = r$term, level = r$transform, analysis_id = analysis_id,
                          effect_type = "other", estimate = r$chisq, p_value = r$p,
                          n_unweighted = n_unweighted,
                          test_name = "Grambsch-Therneau", model_spec_hash = model_spec_hash,
                          notes = if (isTRUE(r$multi_df)) "multi-df term: slope not assessable" else
                            sprintf("slope=%.5g; end-to-end log-HR change=%.4f; HR %.3f -> %.3f",
                                   r$slope %||% NA_real_, r$delta_loghr %||% NA_real_, r$hr_start %||% NA_real_, r$hr_end %||% NA_real_))
  }
  et
}
