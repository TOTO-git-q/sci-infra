# rcs_qc.R -- the RC-01..RC-20 guardrail engine for the rcs-analysis module.
# ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# Every rule below is derived from a RECORDED finding in this module's own
# audit/validation corpus or from a Hard rule in SKILL.md. Nothing here is a
# speculative interception; the per-rule provenance is tabulated in
# references/qc-rules.md and repeated in the comment above each check.
#
# run_rcs_qc(ctx) -> a data.frame, one row per RC rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds the Methods/Results/legend body of
#   <prefix>_draft.md unless --force), metric (the observed number, NA when the
#   rule is not numeric), threshold (the number it was compared against),
#   message (the exact warning prose), suggested_action (what to do next).
#
# The wider six-column schema is used from the start here (unlike
# assoc-workflow, which had to widen an existing CSV): a triggered row states
# the observed number, the number it was compared against, and the next step.

# Blocking set. A rule blocks only when a triggered row means the drafted text
# would be actively WRONG rather than merely under-qualified:
#   RC-02  knots outside the observed range -> the spline is degenerate and the
#          Methods sentence describes a model that does not exist
#          (audit-robustness B-04: "silently produces publishable but
#          completely wrong text").
#   RC-08  the inflection-point CI excludes its own point estimate -- a plain
#          statistical reporting error (audit-robustness B-11, audit-code-review
#          M-5, validate-survey BUG-10).
#   RC-10  the shape word contradicts the two-piecewise slopes (SKILL.md Step 3:
#          "If the word and the slopes disagree, the word is wrong").
#   RC-13  --weights without a design -> the drafted Methods asserts strata and
#          primary sampling units that this run does not have (the
#          validate-survey BUG-09 "the declaration is false" pattern, recurring
#          on the current engine).
#   RC-14  Poisson overdispersion -> "a complete finding built on SEs that are
#          2.7x too small" (validate-linear-poisson M4).
#   RC-19  the drafted text contradicts its own numbers (SKILL.md Hard rules 4
#          and 5; validate-linear-poisson C3).
# RC-01 is deliberately NOT blocking even though it is high severity: the
# measurement recorded in references/qc-rules.md shows ordinary tied clinical
# exposures (pbc bilirubin) land 6 percentile points off the nominal Harrell
# values, and refusing those runs would be wrong. See that file for the data.
.RC_BLOCKING_IDS <- c("RC-02", "RC-08", "RC-10", "RC-13", "RC-14", "RC-19")

.rc_row <- function(id, severity, triggered, message,
                    metric = NA_real_, threshold = NA_real_, suggested_action = "") {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .RC_BLOCKING_IDS,
             metric = as.numeric(metric), threshold = as.numeric(threshold),
             message = message, suggested_action = suggested_action,
             stringsAsFactors = FALSE)
}

# Percentile drift tolerance for RC-01, in percentage points. Chosen by
# measurement, not by taste -- see references/qc-rules.md "How the RC-01
# tolerance was chosen".
.RC_KNOT_PCT_TOL <- 5

# EPP floor. SKILL.md Step 1 ("roughly 15 events (or observations, for
# continuous outcomes) per parameter"); rcs_diagnostics() applies the same 15.
.RC_EPP_MIN <- 15

# Pearson dispersion ceiling, matching rcs_diagnostics()/run_rcs.R's own
# console warning and validate-linear-poisson M4.
.RC_DISP_MAX <- 1.5

#' ctx: a named list. Every field is optional; a missing field makes the
#' dependent rule report "not applicable" rather than triggering.
#'
#'   exposure, outcome, model     character(1)
#'   x                            numeric, the analysed exposure vector
#'   knots, knot_pct              numeric, the placed knots and their REPORTED percentiles
#'   knots_auto                   logical, TRUE when the nominal Harrell percentiles were used
#'   ref                          numeric(1), the reference value
#'   trunc_range                  numeric(2), the plotted (truncated) x range
#'   outcome_values               the distinct non-missing values of the raw outcome column
#'   diag                         rcs_diagnostics() output
#'   p_nl, p_overall, alpha       numeric(1)
#'   p_nonlinear_lrt              numeric(1), NA when the LRT was not available
#'   thr, thr_mode                threshold_analysis() output (+ davies_p/ci_source), and the --threshold mode
#'   shape                        classify_shape() output
#'   sens                         knot_sensitivity() output
#'   weights_col, svy_strata, svy_psu, survey
#'   labels_missing               character vector of "exposure"/"outcome"/"covars"
#'   stale_files                  character vector of pre-existing <prefix>_* files in outdir
#'   draft_text                   character vector, the drafted prose (scanned by RC-19)
#'   absolute_produced            logical; covars character vector
run_rcs_qc <- function(ctx) {
  `%or%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
  alpha <- ctx$alpha %or% 0.05
  model <- ctx$model %or% ""
  thr   <- ctx$thr
  shp   <- ctx$shape
  dg    <- ctx$diag
  rows  <- list()

  # -- RC-01 -----------------------------------------------------------------
  # Source: audit-statistics B07. Hmisc::rcspline.eval() falls back to "interior
  # values" when the exposure has few unique values; it warns but returns nk
  # distinct knots, so rcs_knots()'s collapse guard does not fire and fit_rcs()
  # still labels them with the hardcoded HARRELL_PCT list. The Methods paragraph
  # then asserts a knot placement false by 26 to 45 percentile points, in a
  # module whose stated purpose is that the sentence must agree with the numbers.
  # Also SKILL.md Hard rule 2.
  x <- ctx$x; kn <- ctx$knots; kp <- ctx$knot_pct
  rc01_drift <- NA_real_
  if (is.numeric(x) && length(x) && is.numeric(kn) && length(kn) &&
      is.numeric(kp) && length(kp) == length(kn) && isTRUE(ctx$knots_auto)) {
    xf <- x[is.finite(x)]
    emp <- vapply(kn, function(v) 100 * mean(xf <= v), numeric(1))
    rc01_drift <- max(abs(emp - kp))
  }
  rc01 <- is.finite(rc01_drift) && rc01_drift > .RC_KNOT_PCT_TOL
  rows$RC01 <- .rc_row("RC-01", "high", rc01,
    if (rc01) sprintf(paste0("The Methods sentence will quote the nominal Harrell percentiles (%s), but the knots ",
                             "actually sit at the %s percentiles of %s -- a drift of %.1f percentage points. This is ",
                             "the Hmisc 'interior values' fallback that fires when the exposure has few distinct ",
                             "values; it warns but still returns %d knots, so the collapse guard does not catch it."),
                      paste(sprintf("%.1f", kp), collapse = "/"),
                      paste(sprintf("%.1f", vapply(kn, function(v) 100 * mean(x[is.finite(x)] <= v), numeric(1))), collapse = "/"),
                      ctx$exposure %or% "the exposure", rc01_drift, length(kn))
    else if (!isTRUE(ctx$knots_auto)) "Not triggered: knots were supplied with --knot-values, so the reported percentiles are already the empirical ones and cannot disagree."
    else if (is.finite(rc01_drift)) sprintf("Not triggered: the placed knots sit within %.1f percentage points of the nominal Harrell percentiles (tolerance %d).", rc01_drift, .RC_KNOT_PCT_TOL)
    else "Not triggered: the knot percentiles could not be recomputed from the exposure.",
    metric = rc01_drift, threshold = .RC_KNOT_PCT_TOL,
    suggested_action = if (rc01) "Use fewer knots, supply --knot-values, or quote the empirical percentiles in Methods instead of the nominal ones." else "")

  # -- RC-02 -----------------------------------------------------------------
  # Source: audit-robustness B-04. --knot-values with values entirely outside the
  # data range was accepted silently and produced a full draft asserting a
  # significant non-linear "L-shaped (saturation)" relationship, while every knot
  # sat outside the data and the spline had degenerated to something close to a
  # straight line. Exit 0, ten files, no warning.
  rc02_out <- character(0); rc02_n <- NA_real_
  if (is.numeric(x) && length(x) && is.numeric(kn) && length(kn)) {
    xf <- x[is.finite(x)]
    rng <- range(xf)
    bad <- kn < rng[1] | kn > rng[2]
    rc02_n <- sum(bad)
    if (any(bad)) rc02_out <- sprintf("%.4g", kn[bad])
  }
  rc02 <- length(rc02_out) > 0
  rows$RC02 <- .rc_row("RC-02", "high", rc02,
    if (rc02) sprintf(paste0("Knot(s) %s lie outside the observed range of %s (%.4g to %.4g). A knot with no data on ",
                             "one side of it contributes nothing but extrapolation; the spline is degenerate and any ",
                             "shape claim built on it is not interpretable."),
                      paste(rc02_out, collapse = ", "), ctx$exposure %or% "the exposure",
                      min(x[is.finite(x)]), max(x[is.finite(x)]))
    else if (is.finite(rc02_n)) sprintf("Not triggered: all %d knots lie inside the observed range of the exposure.", length(kn))
    else "Not triggered: the knots could not be compared with the exposure range.",
    metric = rc02_n, threshold = 0,
    suggested_action = if (rc02) "Drop --knot-values (let the engine place Harrell percentiles), or supply knots inside the observed range." else "")

  # -- RC-03 -----------------------------------------------------------------
  # Source: audit-robustness B-06 (--ref 1000 on an exposure ranging 0.3-28 was
  # accepted; every HR became a contrast against a point outside the data, with
  # no warning) and validate-logistic section 5 ("with --ref 15, below the 1st
  # percentile, the reference line is correctly not drawn, but the generated
  # legend still asserts 'the vertical dashed line marks the reference value'").
  # The plotted (truncated) range is the right comparison because that is exactly
  # the window in which rcs_plot.R draws the reference line.
  tr <- ctx$trunc_range; rf <- ctx$ref
  rc03 <- is.numeric(rf) && length(rf) == 1 && is.finite(rf) &&
          is.numeric(tr) && length(tr) == 2 && all(is.finite(tr)) &&
          (rf < tr[1] || rf > tr[2])
  rows$RC03 <- .rc_row("RC-03", "medium", rc03,
    if (rc03) sprintf(paste0("The reference value (%.4g) lies outside the plotted range of %s (%.4g to %.4g). Every ",
                             "ratio on the curve is then a contrast against a point the figure does not show, and the ",
                             "figure legend's 'the vertical dashed line marks the reference value' describes a line that ",
                             "is not drawn."),
                      rf, ctx$exposure %or% "the exposure", tr[1], tr[2])
    else if (is.numeric(rf) && is.numeric(tr) && length(tr) == 2) sprintf("Not triggered: the reference value (%.4g) lies inside the plotted range (%.4g to %.4g).", rf, tr[1], tr[2])
    else "Not triggered: the reference value or plotted range was not available.",
    metric = if (length(rf) == 1) as.numeric(rf) else NA_real_,
    suggested_action = if (rc03) "Choose a reference inside the plotted range (the median, or a guideline cut-off that the data actually cover), or widen --trunc." else "")

  # -- RC-04 -----------------------------------------------------------------
  # Source: audit-statistics B02, audit-code-review M-2, audit-robustness B-01,
  # validate-logistic B4 -- four independent findings on the same input. Surv()
  # accepts BOTH 0/1 and 1/2 status coding, and 1/2 is the default in packaged
  # datasets (survival::lung, pbc) and in a great deal of exported registry data.
  # The engine now takes the event count from the fitted model (.fitted_events),
  # so the NUMBERS are right; what remains is that the user is never told which
  # of the two values Surv() is treating as the event. audit-code-review M-2's
  # own recommended fix is exactly this check.
  ov <- ctx$outcome_values
  rc04 <- FALSE; rc04_desc <- ""
  if (model %in% c("cox", "logistic") && !is.null(ov) && length(ov)) {
    ovn <- suppressWarnings(as.numeric(as.character(ov)))
    rc04 <- anyNA(ovn) || !all(ovn %in% c(0, 1))
    rc04_desc <- paste(utils::head(as.character(ov), 6), collapse = ", ")
  }
  rows$RC04 <- .rc_row("RC-04", "high", rc04,
    if (rc04) sprintf(paste0("The %s outcome '%s' is not coded 0/1; its distinct values are {%s}. Surv() also accepts ",
                             "1 = censored / 2 = event, so the run may be valid, but nothing in the output states which ",
                             "value is being treated as the event. Confirm it against %s_model_summary.txt before ",
                             "quoting the event count."),
                      model, ctx$outcome %or% "?", rc04_desc, ctx$prefix %or% "<prefix>")
    else if (model %in% c("cox", "logistic")) "Not triggered: the outcome column is coded 0/1, so the event is unambiguous."
    else sprintf("Not applicable: a %s model has no event/non-event coding to check.", if (nzchar(model)) model else "non-binary"),
    metric = if (rc04) length(ov) else NA_real_,
    suggested_action = if (rc04) "Recode the outcome to 0 = censored / 1 = event, or verify the event count against the model summary." else "")

  # -- RC-05 -----------------------------------------------------------------
  # Source: SKILL.md Step 1 ("Check that the model as a whole keeps roughly 15
  # events (or observations, for continuous outcomes) per parameter... if it is
  # short, drop to 3 knots rather than pressing on") and audit-robustness B-16,
  # which showed the console WARNING never reached the draft: a run with 1.6
  # events per parameter produced "there was a significant overall association"
  # and an HR of 17.69 (95% CI 1.97-159.10) with no sentence anywhere saying the
  # sample was too small to support it. See also audit-statistics B09 on the
  # difference between this ratio and the Peduzzi EPV.
  epp <- if (!is.null(dg)) suppressWarnings(as.numeric(dg$events_per_parameter)) else NA_real_
  rc05 <- length(epp) == 1 && is.finite(epp) && epp < .RC_EPP_MIN
  rows$RC05 <- .rc_row("RC-05", "high", rc05,
    if (rc05) sprintf(paste0("Only %.1f %s per estimated parameter (%d parameters). Below %d the spline is at high risk ",
                             "of overfitting and the curve's shape should be reported as exploratory; the console warning ",
                             "alone does not reach the manuscript."),
                      epp, if (model %in% c("cox", "logistic")) "events" else "observations",
                      as.integer(dg$n_parameters %or% NA), .RC_EPP_MIN)
    else if (length(epp) == 1 && is.finite(epp)) sprintf("Not triggered: %.1f %s per estimated parameter (threshold %d).", epp, if (model %in% c("cox", "logistic")) "events" else "observations", .RC_EPP_MIN)
    else "Not triggered: events per parameter could not be computed.",
    metric = if (length(epp) == 1) epp else NA_real_, threshold = .RC_EPP_MIN,
    suggested_action = if (rc05) "Drop to 3 knots, or add a Limitations sentence stating the curve's shape is exploratory at this sample size." else "")

  # -- RC-06 -----------------------------------------------------------------
  # Source: audit-robustness B-07. With --threshold yes on a null exposure, one
  # draft.md contained "Because the association departed from linearity, a
  # threshold analysis was performed" in Methods and "no statistical evidence of
  # departure from linearity (P-non-linearity = 0.231)" in Results. The forced
  # mode is legitimate (validate-logistic section 6 confirms all three modes
  # behave as documented) -- it just has to be declared as pre-specified rather
  # than justified by a non-linearity test that did not fire.
  p_nl <- suppressWarnings(as.numeric(ctx$p_nl %or% NA_real_))
  rc06 <- identical(ctx$thr_mode, "yes") && length(p_nl) == 1 && is.finite(p_nl) && p_nl >= alpha
  rows$RC06 <- .rc_row("RC-06", "medium", rc06,
    if (rc06) sprintf(paste0("Threshold analysis was forced with --threshold yes although P-non-linearity = %.3f (>= %.2f). ",
                             "The Methods rationale must say the threshold analysis was pre-specified, not that the ",
                             "association departed from linearity -- the same document says it did not."),
                      p_nl, alpha)
    else if (identical(ctx$thr_mode, "yes")) "Not triggered: --threshold yes was given and P-non-linearity is below alpha, so the forced run and the automatic one agree."
    else sprintf("Not triggered: --threshold mode is '%s', not the forced 'yes'.", ctx$thr_mode %or% "auto"),
    metric = if (length(p_nl) == 1) p_nl else NA_real_, threshold = alpha,
    suggested_action = if (rc06) "State in Methods that the threshold analysis was pre-specified irrespective of the test for non-linearity." else "")

  # -- RC-07 -----------------------------------------------------------------
  # Source: audit-statistics B05 + section 4b. The cut-point is chosen by
  # maximising the likelihood on the same data, so the nominal 1-df LRT is
  # anti-conservative: measured type I error 0.134 (Cox, n=400) and 0.172
  # (linear, n=300) at nominal 0.05, i.e. 2.7x to 3.4x too many rejections in
  # 500 null replicates. Davies' test accounts for the unidentified cut-point.
  # SKILL.md Step 4 and Hard rule 6 both turn on this distinction.
  lrt_p <- if (!is.null(thr)) suppressWarnings(as.numeric(thr$lrt_p)) else NA_real_
  dav_p <- if (!is.null(thr)) suppressWarnings(as.numeric(thr$davies_p)) else NA_real_
  rc07 <- !is.null(thr) && length(lrt_p) == 1 && is.finite(lrt_p) && lrt_p < alpha &&
          !(length(dav_p) == 1 && is.finite(dav_p) && dav_p < alpha)
  rows$RC07 <- .rc_row("RC-07", "high", rc07,
    if (rc07) sprintf(paste0("The post-search likelihood ratio test is significant (P = %s) but the Davies test is %s. ",
                             "Because the cut-point was selected by maximising the likelihood on these data, the naive ",
                             "1-df LRT is anti-conservative (measured type I error 13.4%% for Cox and 17.2%% for linear ",
                             "at a nominal 5%%). The inflection point is exploratory and hypothesis-generating: it does ",
                             "not belong in the abstract and it is not a clinical cut-off."),
                      format.pval(lrt_p, digits = 3, eps = 1e-4),
                      if (length(dav_p) == 1 && is.finite(dav_p)) sprintf("not (P = %s)", format.pval(dav_p, digits = 3, eps = 1e-4)) else "not available")
    else if (is.null(thr)) "Not triggered: no threshold analysis was run."
    else if (length(lrt_p) == 1 && is.finite(lrt_p) && lrt_p >= alpha) sprintf("Not triggered: the post-search LRT is itself not significant (P = %s), so no threshold claim is being made.", format.pval(lrt_p, digits = 3, eps = 1e-4))
    else if (length(dav_p) == 1 && is.finite(dav_p)) sprintf("Not triggered: the search-corrected Davies test agrees with the LRT (Davies P = %s).", format.pval(dav_p, digits = 3, eps = 1e-4))
    else "Not triggered: the likelihood ratio test was not estimable (a survey design has no real likelihood), so there is no anti-conservative LRT to over-read.",
    metric = if (length(dav_p) == 1) dav_p else NA_real_, threshold = alpha,
    suggested_action = if (rc07) "Report the cut-point as exploratory; keep it out of the abstract and out of any clinical-cut-off claim." else "")

  # -- RC-08 -----------------------------------------------------------------
  # Source: audit-robustness B-11, audit-code-review M-5, validate-survey BUG-10
  # -- three independent findings. thr$cut is the maximiser of the log-likelihood
  # grid scan; when the bootstrap CI is unavailable the interval is taken from
  # segmented_breakpoint(), which is Muggeo's iterative estimator and returns a
  # DIFFERENT point estimate. Observed: cut 2.247 with CI [2.249, 3.271], and
  # cut 28.93 with CI [23.88, 26.04]. The JSON a downstream script consumes is
  # then self-contradictory.
  rc08 <- FALSE; rc08_gap <- NA_real_
  if (!is.null(thr) && is.numeric(thr$cut) && length(thr$cut) == 1 && is.finite(thr$cut) &&
      is.numeric(thr$cut_ci) && length(thr$cut_ci) == 2 && all(is.finite(thr$cut_ci))) {
    lo <- min(thr$cut_ci); hi <- max(thr$cut_ci)
    rc08 <- thr$cut < lo || thr$cut > hi
    rc08_gap <- if (rc08) max(lo - thr$cut, thr$cut - hi) else 0
  }
  rows$RC08 <- .rc_row("RC-08", "high", rc08,
    if (rc08) sprintf(paste0("The inflection point (%.4g) lies outside its own 95%% CI (%.4g to %.4g), missing it by %.4g. ",
                             "The point estimate is the maximiser of the log-likelihood scan while the interval came from ",
                             "the '%s' estimator, which fits its own break-point -- two different estimands printed as one row."),
                      thr$cut, min(thr$cut_ci), max(thr$cut_ci), rc08_gap, thr$ci_source %or% "unknown")
    else if (is.null(thr)) "Not triggered: no threshold analysis was run."
    else if (is.numeric(thr$cut_ci) && all(is.finite(thr$cut_ci))) sprintf("Not triggered: the inflection point (%.4g) lies inside its 95%% CI (%.4g to %.4g), interval source '%s'.", thr$cut, min(thr$cut_ci), max(thr$cut_ci), thr$ci_source %or% "unknown")
    else "Not triggered: no finite CI was estimated for the inflection point, so there is no interval to contradict it.",
    metric = rc08_gap, threshold = 0,
    suggested_action = if (rc08) "Re-run with --boot 1000 for a bootstrap CI on the scanned cut-point, or report the interval as a segmented refit shown for reference only." else "")

  # -- RC-09 -----------------------------------------------------------------
  # Source: SKILL.md's own "What gets produced" table, which describes
  # <prefix>_loglik_profile.csv as "fit at each candidate cut-point; a flat
  # profile means the inflection point is not identified, however tight its CI
  # looks". The criterion is the standard profile-likelihood one: if every
  # candidate in the search window is within qchisq(0.95, 1)/2 = 1.92 log-
  # likelihood units of the best, the 95% profile interval for the cut-point
  # spans the entire window and no cut-point is distinguishable from any other.
  # Not applied under a survey design, where the "log-likelihood" is a
  # pseudo-likelihood and the calibration does not hold (validate-survey BUG-03).
  rc09_range <- NA_real_
  crit <- stats::qchisq(0.95, 1) / 2
  if (!is.null(thr) && !isTRUE(ctx$survey) && is.data.frame(thr$ll_profile) && nrow(thr$ll_profile) > 1) {
    llv <- thr$ll_profile$loglik
    llv <- llv[is.finite(llv)]
    if (length(llv) > 1) rc09_range <- max(llv) - min(llv)
  }
  rc09 <- is.finite(rc09_range) && rc09_range < crit
  rows$RC09 <- .rc_row("RC-09", "high", rc09,
    if (rc09) sprintf(paste0("The log-likelihood profile over the candidate cut-points is flat: its total range is %.3f, ",
                             "below the %.3f (= qchisq(0.95,1)/2) that separates a distinguishable cut-point from an ",
                             "indistinguishable one. The 95%% profile interval for the inflection point therefore covers ",
                             "the whole search window; the reported CI is tighter than the data support."),
                      rc09_range, crit)
    else if (is.null(thr)) "Not triggered: no threshold analysis was run."
    else if (isTRUE(ctx$survey)) "Not applicable: under a complex survey design the profiled quantity is a pseudo-likelihood, so the profile-interval calibration does not hold."
    else if (is.finite(rc09_range)) sprintf("Not triggered: the log-likelihood profile spans %.3f units, above the %.3f needed for the cut-point to be identified.", rc09_range, crit)
    else "Not triggered: no usable log-likelihood profile was produced.",
    metric = rc09_range, threshold = crit,
    suggested_action = if (rc09) "Report that the inflection point is not identified; do not quote its CI as a precise location." else "")

  # -- RC-10 -----------------------------------------------------------------
  # Source: SKILL.md Step 3, verbatim: "Shape words must agree with the
  # two-piecewise slopes. U-shaped means one negative and one positive slope.
  # L-shaped/saturation means one significant and one that flattens to null. If
  # the word and the slopes disagree, the word is wrong." The shape label goes
  # into the Results paragraph as a substantive scientific claim, and
  # audit-statistics B08 measured how fragile the classifier that produces it is
  # (L-shaped recovered in 27.5% of replicates; a symmetric U with its nadir at
  # the 30th percentile labelled J-shaped in 35/40).
  rc10 <- FALSE; rc10_msg_bits <- ""
  if (!is.null(thr) && !is.null(shp) && is.numeric(thr$slope1) && is.numeric(thr$slope2) &&
      length(thr$slope1) >= 1 && length(thr$slope2) >= 1) {
    ratio <- isTRUE(thr$ratio)
    null_v <- if (ratio) 1 else 0
    s1 <- unname(thr$slope1[1]); s2 <- unname(thr$slope2[1])
    p1 <- suppressWarnings(as.numeric(thr$slope1_p)); p2 <- suppressWarnings(as.numeric(thr$slope2_p))
    lab <- shp$shape %or% ""
    if (is.finite(s1) && is.finite(s2)) {
      if (grepl("U-shaped", lab, fixed = TRUE)) {
        same_sign <- ((s1 > null_v) == (s2 > null_v))
        if (same_sign) {
          rc10 <- TRUE
          rc10_msg_bits <- sprintf(paste0("the curve is labelled '%s', which requires one slope below and one slope above ",
                                          "the null, but both piecewise slopes sit on the same side of it (%.4g and %.4g, ",
                                          "null = %g)"), lab, s1, s2, null_v)
        }
      } else if (grepl("L-shaped (saturation)", lab, fixed = TRUE)) {
        both_sig <- length(p1) == 1 && length(p2) == 1 && is.finite(p1) && is.finite(p2) && p1 < alpha && p2 < alpha
        if (both_sig) {
          rc10 <- TRUE
          rc10_msg_bits <- sprintf(paste0("the curve is labelled '%s', which requires one slope to flatten to the null, ",
                                          "but both piecewise slopes are significant (P = %s and P = %s)"),
                                   lab, format.pval(p1, digits = 3, eps = 1e-4), format.pval(p2, digits = 3, eps = 1e-4))
        }
      }
    }
  }
  rows$RC10 <- .rc_row("RC-10", "high", rc10,
    if (rc10) sprintf("Shape label and two-piecewise slopes disagree: %s. SKILL.md Step 3: if the word and the slopes disagree, the word is wrong.", rc10_msg_bits)
    else if (is.null(thr) || is.null(shp)) "Not triggered: the shape label and the two-piecewise slopes are not both available, so they cannot be cross-checked."
    else if (!grepl("U-shaped|L-shaped \\(saturation\\)", shp$shape %or% "")) sprintf("Not triggered: shape '%s' carries no slope-sign requirement that this rule can check.", shp$shape %or% "?")
    else sprintf("Not triggered: shape '%s' agrees with the two-piecewise slopes.", shp$shape %or% "?"),
    suggested_action = if (rc10) "Re-read the figure and the threshold table together; use the shape word the slopes support, or drop the shape word." else "")

  # -- RC-11 -----------------------------------------------------------------
  # Source: audit-statistics section 6 ("nadir is returned as x[which.min(y)]
  # even for an inverted-U, where it is just the left edge of the truncation
  # window... any other consumer of shape$nadir -- including rcs_results.json,
  # which exports both nadir and peak unconditionally -- will pick up a boundary
  # artefact"), audit-robustness's clean-run note ("the lowest risk was observed
  # at bili of approximately 0.4 -- that point is the LEFT ENDPOINT of the
  # plotting window, not a meaningful minimum"), and validate-linear-poisson M2.
  # results_en() guards its own sentence; this rule guards the JSON.
  ev <- if (!is.null(shp)) (shp$evidence %or% "") else ""
  rc11 <- is.character(ev) && length(ev) == 1 && grepl("(boundary)", ev, fixed = TRUE)
  rows$RC11 <- .rc_row("RC-11", "medium", rc11,
    if (rc11) sprintf(paste0("The extremum of the fitted curve sits on the boundary of the plotting window, not at an ",
                             "interior turning point. 'nadir' (%s) and 'peak' (%s) in %s_results.json are then truncation ",
                             "endpoints rather than meaningful minima or maxima -- do not write 'the lowest risk was ",
                             "observed at ...' from them."),
                      if (is.null(shp$nadir) || !is.finite(shp$nadir)) "NA" else sprintf("%.4g", shp$nadir),
                      if (is.null(shp$peak) || !is.finite(shp$peak)) "NA" else sprintf("%.4g", shp$peak),
                      ctx$prefix %or% "<prefix>")
    else if (!nzchar(ev)) "Not triggered: no shape evidence string was available."
    else "Not triggered: the fitted curve's extremum is interior to the plotting window.",
    suggested_action = if (rc11) "Describe the direction of the curve over the observed range instead of naming a turning point." else "")

  # -- RC-12 -----------------------------------------------------------------
  # Source: SKILL.md Step 5 ("a shape that only appears at one knot count is not
  # a finding") and validate-linear-poisson C1, which showed what a contaminated
  # sensitivity analysis looks like when it goes wrong. The verdict itself comes
  # from knot_sensitivity_verdict()'s pre-specified, auditable rule (AIC range
  # <= 2 absolute or < 1% relative).
  sv <- if (!is.null(ctx$sens)) (ctx$sens$verdict %or% NA_character_) else NA_character_
  rc12 <- length(sv) == 1 && !is.na(sv) && identical(as.character(sv), "sensitive")
  # Severity is "medium": the rule's own remedy is to qualify the shape claim
  # (SKILL.md Step 5), the numbers are right, and it never blocks. It was "high",
  # which the MCP envelope reports as "error" -- inconsistent with non-blocking.
  rows$RC12 <- .rc_row("RC-12", "medium", rc12,
    if (rc12) sprintf(paste0("The knot-sensitivity verdict is 'sensitive': AIC ranges over %.1f units (%.2f%% of the ",
                             "smallest AIC) across the knot counts tried. A shape that only appears at one knot count ",
                             "is not a finding -- report the sensitivity curves alongside the primary one and temper the ",
                             "shape claim."),
                      suppressWarnings(as.numeric(ctx$sens$aic_range %or% NA)),
                      100 * suppressWarnings(as.numeric(ctx$sens$aic_range_pct %or% NA)))
    else if (is.null(ctx$sens)) "Not triggered: the knot-sensitivity analysis was not run (--no-sensitivity)."
    else if (length(sv) == 1 && !is.na(sv)) sprintf(paste0("Not triggered: the knot-sensitivity verdict is 'robust'. AIC ranges over %.1f units across knot counts, ",
                                                           "which clears knot_sensitivity_verdict()'s rule (robust when the range is <= 2 units ABSOLUTE or < 1%% ",
                                                           "RELATIVE to the smallest AIC; here the relative range is %.3f%%)."),
                                                    suppressWarnings(as.numeric(ctx$sens$aic_range %or% NA)),
                                                    100 * suppressWarnings(as.numeric(ctx$sens$aic_range_pct %or% NA)))
    else "Not triggered: no knot-sensitivity verdict could be computed.",
    metric = suppressWarnings(as.numeric((ctx$sens$aic_range %or% NA_real_))), threshold = 2,
    suggested_action = if (rc12) "Put the knot-sensitivity figure in the supplement and say in Results that the shape depends on the knot count." else "")

  # -- RC-13 -----------------------------------------------------------------
  # Source history matters here, because the engine moved under the audit.
  #
  # validate-survey BUG-02 (2026-08-13) found that --weights WITHOUT
  # strata/PSU took a bare-glm path that diverged into "odds ratio of Inf
  # (95% CI Inf-Inf)" while exiting 0, with the weighting never disclosed. Its
  # recommended fix -- degrade to svydesign(ids = ~1, weights = ~w) -- HAS since
  # landed: fit_rcs() now sets use_survey <- !is.null(weights), so weights-only
  # runs are design-based, do not diverge, and do disclose the weighting. That
  # original defect is therefore NOT what this rule detects; re-verified
  # 2026-08-28 on the current engine.
  #
  # What the widened use_survey introduced instead is a new instance of the
  # pattern validate-survey BUG-09 named ("the declaration exists, but it is
  # false"): methods_en() emits, unconditionally on isTRUE(obj$survey),
  #   "All estimates ... incorporate the complex survey design (sampling
  #    weights, strata and primary sampling units) ..."
  # On a weights-only run there are no strata and no primary sampling units, so
  # that sentence is false in the drafted Methods. Reproduced on the current
  # engine (rcs_report.R's survey block).
  #
  # The design is also ids = ~1, i.e. independent sampling: the design degrees
  # of freedom are n-1 rather than (PSUs - strata). validate-survey BUG-07
  # measured what an over-large denominator df does to the P values here --
  # 1.57e-29 against 3.81e-06 on the same model, and NHANES cycles typically
  # carry degf of only 15-31.
  rc13 <- !is.null(ctx$weights_col) && nzchar(ctx$weights_col %or% "") &&
          is.null(ctx$svy_strata) && is.null(ctx$svy_psu)
  rows$RC13 <- .rc_row("RC-13", "high", rc13,
    if (rc13) sprintf(paste0("--weights '%s' was given without --svy-strata or --svy-psu, so the design is ids = ~1: ",
                             "independent sampling, no clustering, no stratification. Two consequences. (1) The drafted ",
                             "Methods states that the analysis incorporates 'sampling weights, strata and primary ",
                             "sampling units' -- on this run there were no strata and no PSUs, so that sentence is false. ",
                             "(2) The design degrees of freedom are n-1 instead of (PSUs - strata); on a real clustered ",
                             "survey that understates every standard error (a validation run moved P from 3.81e-06 to ",
                             "1.57e-29 on the same model)."),
                      ctx$weights_col)
    else if (!is.null(ctx$weights_col) && nzchar(ctx$weights_col %or% "")) "Not triggered: --weights was combined with --svy-strata/--svy-psu, so the design carries the clustering and stratification the Methods sentence claims."
    else "Not triggered: no --weights column was supplied.",
    suggested_action = if (rc13) "Pass --svy-strata and --svy-psu (NHANES: SDMVSTRA/SDMVPSU). If the data genuinely carry weights only, edit the Methods sentence to say so before submitting." else "")

  # -- RC-14 -----------------------------------------------------------------
  # Source: validate-linear-poisson M4. rotterdam$nodes has mean 2.71 and
  # variance 19.22 (Pearson dispersion 7.06); the model-based SEs were 2.7x too
  # small and the tool reported P-overall < 0.001, a "U-shaped dose-response
  # relationship", a significant inflection point and a significant Davies test,
  # where the quasipoisson P-overall is 0.402. The 1.5 ceiling matches
  # rcs_diagnostics()/run_rcs.R's own console warning.
  disp <- if (!is.null(dg)) suppressWarnings(as.numeric(dg$dispersion)) else NA_real_
  rc14 <- length(disp) == 1 && is.finite(disp) && disp > .RC_DISP_MAX
  rows$RC14 <- .rc_row("RC-14", "high", rc14,
    if (rc14) sprintf(paste0("Pearson dispersion is %.2f (> %.1f). Model-based Poisson standard errors are therefore too ",
                             "small and every P value, CI and significance claim above is anti-conservative -- on the ",
                             "validation case a dispersion of 7.06 turned a P-overall of 0.402 into one below 0.001, ",
                             "complete with a spurious U-shape and a significant inflection point."),
                      disp, .RC_DISP_MAX)
    else if (length(disp) == 1 && is.finite(disp)) sprintf("Not triggered: Pearson dispersion is %.2f (ceiling %.1f).", disp, .RC_DISP_MAX)
    else "Not applicable: dispersion is only computed for an unweighted Poisson model.",
    metric = if (length(disp) == 1) disp else NA_real_, threshold = .RC_DISP_MAX,
    suggested_action = if (rc14) "Re-run with --family quasipoisson or --robust before believing any P value in this run." else "")

  # -- RC-15 -----------------------------------------------------------------
  # Source: validate-survey BUG-08. cox.zph() on a svycoxph fit returns
  # statistics that collapse to zero (GLOBAL P = 1.000 where the unweighted fit
  # gives 0.289), and that number was being written into Methods as a
  # conclusion. rcs_diagnostics() now refuses to run cox.zph under a design, so
  # the PH claim simply has no evidence behind it and the draft must say so
  # rather than stay silent. The non-survey branch is the ordinary violation.
  php <- if (!is.null(dg)) suppressWarnings(as.numeric(dg$ph_global_p)) else NA_real_
  rc15_viol <- identical(model, "cox") && !isTRUE(ctx$survey) && length(php) == 1 && is.finite(php) && php < 0.05
  rc15_unas <- identical(model, "cox") && isTRUE(ctx$survey)
  rc15 <- rc15_viol || rc15_unas
  rows$RC15 <- .rc_row("RC-15", "high", rc15,
    if (rc15_viol) sprintf(paste0("The proportional hazards assumption is questionable: global scaled-Schoenfeld P = %s ",
                                  "(< 0.05). A hazard ratio that changes over follow-up is not summarised by the single ",
                                  "curve this module draws."),
                           format.pval(php, digits = 3, eps = 1e-4))
    else if (rc15_unas) paste0("The proportional hazards assumption was NOT assessed: cox.zph() on a survey-weighted Cox fit ",
                               "returns statistics that collapse toward zero (a validation run gave a global P of exactly ",
                               "1.000 where the unweighted fit gave 0.289), so it is deliberately not run here. Do not let ",
                               "the draft imply PH was checked.")
    else if (!identical(model, "cox")) "Not applicable: the proportional hazards assumption only concerns a Cox model."
    else if (length(php) == 1 && is.finite(php)) sprintf("Not triggered: global scaled-Schoenfeld P = %s.", format.pval(php, digits = 3, eps = 1e-4))
    else "Not triggered: the proportional hazards test did not return a global P value.",
    metric = if (length(php) == 1) php else NA_real_, threshold = 0.05,
    suggested_action = if (rc15_viol) "Stratify on the offending covariate, add a time interaction, or report a time-varying analysis (see survival-nonph)."
                       else if (rc15_unas) "Assess PH by stratifying or adding a time interaction under the same design, and say in Methods which was done." else "")

  # -- RC-16 -----------------------------------------------------------------
  # Source: SKILL.md's "Complex survey data" section, which records the measured
  # asymmetry: "with few events the Wald test can overstate significance
  # substantially (a validation run found Wald chi-square 60.1 against LR 42.4
  # on the same model). Prefer the LRT whenever the design allows it".
  # validate-survey section 2.4 confirms the fallback is honestly disclosed in
  # Methods; this row makes it visible in the QC report too.
  plrt <- suppressWarnings(as.numeric(ctx$p_nonlinear_lrt %or% NA_real_))
  rc16 <- !(length(plrt) == 1 && is.finite(plrt))
  why <- paste(c(if (isTRUE(ctx$survey)) "a complex survey design",
                 if (!is.null(ctx$weights_col) && nzchar(ctx$weights_col %or% "")) "sampling weights",
                 if (isTRUE(ctx$robust)) "a robust variance estimator",
                 if (isTRUE(ctx$quasi)) "a quasi-likelihood family"), collapse = " + ")
  rows$RC16 <- .rc_row("RC-16", "medium", rc16,
    if (rc16) sprintf(paste0("P-non-linearity comes from the joint Wald test, not the likelihood ratio test, because %s ",
                             "leaves no real likelihood to compare. The Wald test can overstate significance when events ",
                             "are few (a validation run found Wald chi-square 60.1 against LR 42.4 on the same model), so ",
                             "read the P value as approximate."),
                      if (nzchar(why)) why else "this fit")
    else "Not triggered: the likelihood ratio test was available and is what P-non-linearity reports.",
    suggested_action = if (rc16) "If the design allows an unweighted sensitivity fit, compare its LRT against this Wald P before leaning on the P value." else "")

  # -- RC-17 -----------------------------------------------------------------
  # Source: SKILL.md Step 2, verbatim: "A raw column name in Methods/Results/a
  # figure legend is not a word a submitted manuscript uses - it is the single
  # most common defect this skill's own consensus audit found in its first-built
  # version."
  lm_ <- ctx$labels_missing %or% character(0)
  rc17 <- length(lm_) > 0
  rows$RC17 <- .rc_row("RC-17", "high", rc17,
    if (rc17) sprintf(paste0("No display label was supplied for: %s. The drafted Methods, Results, figure legend and ",
                             "tables therefore contain raw column names, which is the single most common defect this ",
                             "module's own consensus audit found in its first-built version."),
                      paste(lm_, collapse = ", "))
    else "Not triggered: display labels were supplied for the exposure, the outcome and every covariate.",
    metric = length(lm_), threshold = 0,
    suggested_action = if (rc17) sprintf("Re-run with %s.", paste(sprintf("--%s-label", setdiff(lm_, "covars")), collapse = " ")) else "")

  # -- RC-18 -----------------------------------------------------------------
  # Source: audit-robustness B-09, rated major and described as "the direct path
  # to putting the wrong table in the paper": the output directory is never
  # cleaned, so a threshold table written by an earlier run survives a later run
  # in which non-linearity was not significant and no threshold analysis was
  # performed. The author then reads a table that does not belong to the results
  # beside it.
  st <- ctx$stale_files %or% character(0)
  rc18 <- length(st) > 0
  rows$RC18 <- .rc_row("RC-18", "medium", rc18,
    if (rc18) sprintf(paste0("%d artefact(s) from an earlier run were already in the output directory before this run ",
                             "started: %s. Any of them that this run did not overwrite still describe the previous ",
                             "settings -- a threshold table left behind by a run in which non-linearity WAS significant ",
                             "will sit beside results in which it was not."),
                      length(st), paste(utils::head(st, 8), collapse = ", "))
    else "Not triggered: the output directory held no artefacts from a previous run with this prefix.",
    metric = length(st), threshold = 0,
    suggested_action = if (rc18) "Use a clean --outdir (or a distinct --prefix) per run, and check the timestamps of any file you carry into the manuscript." else "")

  # -- RC-19 -----------------------------------------------------------------
  # Safety net over the generated prose, covering three SKILL.md Hard rules that
  # a text scan can actually enforce:
  #   Hard rule 4: never write "P = 0.000"; use "P < 0.001".
  #   Hard rule 5: never conclude "the association was linear" from
  #                P-non-linearity >= 0.05.
  #   validate-linear-poisson C3: the draft asserted "a significant overall
  #                association" next to "P-overall = 0.651" because the word
  #                was hardcoded rather than branched on the P value.
  # The generators have since been fixed; this is a net under them, in the same
  # spirit as assoc-workflow's AW-10.
  txt <- paste(ctx$draft_text %or% character(0), collapse = " ")
  p_ov <- suppressWarnings(as.numeric(ctx$p_overall %or% NA_real_))
  hits <- character(0)
  if (nzchar(txt)) {
    if (grepl("P\\s*[=<]\\s*0\\.000(?![0-9])", txt, perl = TRUE))
      hits <- c(hits, "a P value written as 0.000 instead of '< 0.001' (Hard rule 4)")
    if (length(p_nl) == 1 && is.finite(p_nl) && p_nl >= alpha &&
        grepl("(association|relationship)\\s+(was|is)\\s+linear", txt, ignore.case = TRUE, perl = TRUE))
      hits <- c(hits, sprintf("the association called linear on the strength of P-non-linearity = %.3f (>= %.2f), which is absence of evidence, not evidence of linearity (Hard rule 5)", p_nl, alpha))
    if (length(p_ov) == 1 && is.finite(p_ov) && p_ov >= alpha &&
        grepl("was\\s+a\\s+significant\\s+overall\\s+association", txt, ignore.case = TRUE, perl = TRUE))
      hits <- c(hits, sprintf("a 'significant overall association' asserted while P-overall = %.3f (>= %.2f)", p_ov, alpha))
  }
  rc19 <- length(hits) > 0
  rows$RC19 <- .rc_row("RC-19", "high", rc19,
    if (rc19) sprintf("The drafted text contradicts its own numbers: %s.", paste(hits, collapse = "; "))
    else if (!nzchar(txt)) "Not triggered: no drafted text was available to scan."
    else "Not triggered: the drafted text makes no significance or linearity claim that its own P values contradict, and contains no 'P = 0.000'.",
    metric = length(hits), threshold = 0,
    suggested_action = if (rc19) "This indicates a generator defect, not just a wording slip -- fix the sentence and report it before using the draft." else "")

  # -- RC-20 -----------------------------------------------------------------
  # Source: SKILL.md's "What gets produced" section ("It is conditional,
  # evaluated at the mean of numeric covariates and the modal level of
  # categorical ones, which is a profile that may describe nobody; say so, or
  # compute a population-standardised curve instead") and validate-logistic
  # section 4, which found the gap concretely: "covariates are silently held at
  # the arithmetic mean, including mean(male) = 0.46, i.e. the curve describes a
  # '46%-male person'. Nothing in the draft, legend or JSON says so."
  cvs <- ctx$covars %or% character(0)
  rc20 <- isTRUE(ctx$absolute_produced) && length(cvs) > 0
  rows$RC20 <- .rc_row("RC-20", "low", rc20,
    if (rc20) sprintf(paste0("The absolute-risk figure is conditional on a single covariate profile -- numeric covariates ",
                             "at their mean and categorical ones at their modal level (%s). A binary covariate held at its ",
                             "mean describes nobody (a '46%%-male person' in the validation case). Say so in the legend, or ",
                             "report a population-standardised curve instead."),
                      paste(cvs, collapse = ", "))
    else if (!isTRUE(ctx$absolute_produced)) "Not triggered: no absolute-risk figure was produced."
    else "Not triggered: the model has no covariates, so the absolute-risk curve is not conditional on a covariate profile.",
    metric = length(cvs),
    suggested_action = if (rc20) "Add the covariate profile to the figure legend." else "")

  do.call(rbind, rows)
}

#' TRUE if any triggered row is a blocking one and `force` was not given.
rcs_qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

#' Render the QC report to markdown lines (write with writeLines()).
render_rcs_qc_md <- function(checks, force = FALSE, title = "QC guardrail report (RC-01 .. RC-20)") {
  if (identical(title, "QC guardrail report (RC-01 .. RC-20)") && "RC-22" %in% checks$id) {
    title <- "QC guardrail report (RC-01 .. RC-20, RC-22)"   # WP-I2: present only when triggered
  }
  lines <- c(paste0("# ", title), "",
             "Every rule below is derived from a recorded finding in this module's own audit and",
             "validation corpus (tests/audit-statistics.md, tests/audit-robustness.md,",
             "tests/audit-code-review.md, tests/validate-survey.md, tests/validate-logistic.md,",
             "tests/validate-linear-poisson.md) or from a Hard rule in SKILL.md. Per-rule",
             "provenance: references/qc-rules.md.", "")

  blocking_hit <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(blocking_hit)) {
    lines <- c(lines, "## BLOCKING", "",
               if (isTRUE(force))
                 "The following high-severity rule(s) triggered but the Methods/Results/legend text was produced anyway because --force was given."
               else
                 "The following high-severity rule(s) triggered. The Methods/Results/legend body of the draft was WITHHELD. Address the finding(s) below, or re-run with --force to proceed anyway.",
               "")
    for (i in seq_len(nrow(blocking_hit))) {
      lines <- c(lines, sprintf("- **%s**: %s", blocking_hit$id[i], blocking_hit$message[i]))
      if (nzchar(blocking_hit$suggested_action[i]))
        lines <- c(lines, sprintf("  - Next: %s", blocking_hit$suggested_action[i]))
    }
    lines <- c(lines, "")
  }

  for (sev in c("high", "medium", "low")) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    sev_title <- paste0(toupper(substring(sev, 1, 1)), substring(sev, 2))
    lines <- c(lines, sprintf("## %s severity", sev_title), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (sub$triggered[i]) "TRIGGERED" else "pass"
      blk <- if (sub$triggered[i] && sub$blocking[i]) " (blocking)" else ""
      num <- if (is.finite(sub$metric[i]) && is.finite(sub$threshold[i]))
               sprintf(" [observed %s vs threshold %s]", format(sub$metric[i], digits = 4), format(sub$threshold[i], digits = 4))
             else if (is.finite(sub$metric[i])) sprintf(" [observed %s]", format(sub$metric[i], digits = 4))
             else ""
      lines <- c(lines, sprintf("- [%s]%s **%s**%s: %s", mark, blk, sub$id[i], num, sub$message[i]))
      if (sub$triggered[i] && nzchar(sub$suggested_action[i]))
        lines <- c(lines, sprintf("  - Next: %s", sub$suggested_action[i]))
    }
    lines <- c(lines, "")
  }
  lines
}

# ---------------------------------------------------------------------------
# RC-21 and the penalised-spline (--engine gam) rule set.
#
# The default engine's RC-01..RC-20 are untouched. The gam engine reuses the
# subset of them that still describe its fit and adds RC-21, which has no audit
# precedent in this module: it exists because a penalised and a restricted cubic
# spline are two different smoothers, and a shape claim that survives only one
# of them is a claim about the smoother (WP-N8 spec; references/method-notes.md).
#   kept: RC-03 reference inside the plotted range; RC-04 outcome coding; RC-05
#         events per effective parameter; RC-14 Poisson overdispersion; RC-15
#         proportional hazards (Cox, read from the comparator fit); RC-17 display
#         labels; RC-18 stale artefacts; RC-19 prose scan.
#   dropped (they describe knots, the two-piecewise threshold, the knot-count
#   sensitivity, survey weights or the LRT, none of which exist under gam): RC-01,
#   RC-02, RC-06..RC-13, RC-16, RC-20.
# RC-21 is a warning, never blocking.
# ---------------------------------------------------------------------------
# ---- RC-22 (WP-I2): persisted model diagnostics --------------------------------
# Report-only (never blocks) and appended only when it triggers. Records come
# from _shared/scripts/model_diagnostics.R: non-convergence, a rank-deficient
# design, non-finite coefficients or standard errors, or complete/quasi-complete
# separation found by the signed-design feasibility LP. Sources: Albert A,
# Anderson JA. Biometrika 1984;71:1-10; Konis K. DPhil thesis, University of
# Oxford, 2007 (the LP check); Heinze G, Schemper M. Stat Med 2002;21:2409-19;
# R help(glm.control) and help(coxph.control) for the convergence flags.
rc22_row <- function(records) {
  if (!length(records)) return(NULL)
  pr <- md_problems(records)
  if (!nrow(pr)) return(NULL)
  detail <- paste(sprintf("%s: %s", pr$analysis_id, pr$issue), collapse = "; ")
  .rc_row("RC-22", "high", TRUE,
    sprintf(paste0("Model fit diagnostics flagged a problem (%s). The fitted spline model is unstable, so its curve, ",
                   "intervals and non-linearity test should not be quoted as if the fit were sound; see ",
                   "qc/model_diagnostics.csv for the full record."), detail),
    metric = nrow(pr), threshold = 0,
    suggested_action = "Use fewer knots, collapse sparse exposure or covariate levels, or use a penalised (Firth) fit; state the instability in Results.")
}

.RC_GAM_KEEP <- c("RC-03", "RC-04", "RC-05", "RC-14", "RC-15", "RC-17", "RC-18", "RC-19")

rc21_row <- function(cross) {
  avail <- !is.null(cross) && isTRUE(cross$available)
  n_agree <- if (avail) cross$n_agree else NA_integer_
  n_pts <- if (avail) cross$n_points else NA_integer_
  min_agree <- if (avail) cross$min_agree else 4L
  trig <- avail && is.finite(n_agree) && n_agree < min_agree
  .rc_row("RC-21", "medium", trig,
    if (trig) sprintf(paste0("The restricted cubic spline fit and the penalised thin-plate fit agree (difference no larger ",
                             "than the wider of the two 95%% CIs) at only %d of %d evaluation points (rule: at least %d). ",
                             "The conclusion about the shape of the association therefore depends on the smoother; report ",
                             "it as such rather than as a property of the data."),
                      n_agree, n_pts, min_agree)
    else if (avail) sprintf("Not triggered: the two smoothers agree at %d of %d evaluation points (rule: at least %d).",
                            n_agree, n_pts, min_agree)
    else "Not triggered: the cross-engine check could not be run (the restricted-cubic-spline comparator was not fitted).",
    metric = n_agree, threshold = min_agree,
    suggested_action = if (trig) "State in Results that the shape depends on the smoother; examine the cross-engine table and the basis-dimension sensitivity before interpreting the curve." else "")
}

#' ctx as for run_rcs_qc(), plus `cross` (gam_cross_engine() output).
run_gam_qc <- function(ctx) {
  base <- run_rcs_qc(ctx)
  base <- base[base$id %in% .RC_GAM_KEEP, , drop = FALSE]
  out <- rbind(base, rc21_row(ctx$cross))
  rownames(out) <- NULL
  out
}
