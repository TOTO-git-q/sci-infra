# samplesize_engines.R -- computation layer for the sample-size skill.
# ASCII only on purpose: R on Windows with a GBK locale mangles non-ASCII
# source (see _shared/docs/CONVENTIONS.md rule 2).
#
# Every engine below WRAPS a package that has been cross-validated against R
# base functions, an official/textbook worked example, or an independent
# authoritative package -- never a hand-rederived closed-form formula. This
# is a direct response to the audit finding (research/phase2/
# audit3p-sample-size.md) that three independent third-party skills each
# hand-wrote the log-rank/Schoenfeld event-count formula and each dropped the
# same allocation factor (x4), silently under-estimating events to ~25-50% of
# the correct value. The rule this file follows: if a verified package
# exists for a design, call it; only glue code (effect-size derivation,
# dropout inflation, ratio search) is original to this file, and every piece
# of glue is either a standard textbook definition (Cohen's d/h/f/w) or a
# binary search over an ALREADY-VERIFIED power function (never a new formula
# for n itself).
#
#   pwr        (CRAN, cross-validated against R base power.prop.test/
#                power.t.test in this module's own smoke test)     -- equality
#                designs: two/one/paired-sample t, two/one-sample proportion,
#                one-way ANOVA, correlation, chi-square
#   gsDesign   (CRAN, FDA-submission-grade)                        -- survival
#                log-rank (Schoenfeld), authoritative per the audit
#   TrialSize  (CRAN, companion package to Chow/Shao/Wang "Sample Size
#                Calculations in Clinical Research" -- every function's
#                worked example below reproduces a published textbook number)
#                                                                   -- non-
#                inferiority/superiority (mean, proportion), McNemar paired
#   presize    (CRAN, precision/CI-width based, Wilson-score proportions)
#                                                                   -- diagnostic
#                accuracy (sensitivity, specificity, AUC)
#   pmsampsize / pmvalsampsize (CRAN, Riley et al. reference implementation,
#                verified verbatim against the audit's own re-run)  --
#                prediction-model development / external validation
#
# See references/formulas.md for the full citation list and the exact
# audit cross-checks each engine passed before being wired in here.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.load_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("MS_MISSING_PACKAGE: package '%s' is required for this design and is not installed. Install with install.packages('%s').", pkg, pkg), call. = FALSE)
  }
  invisible(TRUE)
}

.sided_alt <- function(sided) {
  sided <- tolower(sided %||% "two")
  if (sided %in% c("two", "two.sided", "2")) "two.sided"
  else if (sided %in% c("one", "one.sided", "1", "greater")) "greater"
  else stop(sprintf("MS_INVALID_PARAMETER: --sided must be 'two' or 'one', got '%s'.", sided), call. = FALSE)
}
.sided_n <- function(sided) if (identical(.sided_alt(sided), "two.sided")) 2 else 1

.ceil1 <- function(x) as.integer(ceiling(x))

# ---------------------------------------------------------------------------
# Shared input-domain guards, called at the top of every engine. Round-1 only
# guarded a handful of zero-effect degeneracies (p1==p2, p==p0, r==0,
# hr==1/hr<=0); everything else -- a negative --sd, an out-of-range
# proportion/correlation, --power >= 1 -- either shipped a nonsense answer at
# exit 0 or died deep inside uniroot/atanh/asin with a raw R traceback
# instead of this module's own MS_INVALID_PARAMETER convention. These are the
# single shared implementation every engine below calls, so a fix here fixes
# every design at once rather than needing 18 hand-written duplicates.
.check_alpha_power <- function(alpha, power) {
  if (!is.null(alpha) && !is.na(alpha) && (alpha <= 0 || alpha >= 1))
    stop(sprintf("MS_INVALID_PARAMETER: --alpha must be strictly between 0 and 1, got %s.", alpha), call. = FALSE)
  if (!is.null(power) && !is.na(power) && (power <= 0 || power >= 1))
    stop(sprintf("MS_INVALID_PARAMETER: --power must be strictly between 0 and 1 (a power of 1, or 100%%, implies an infinite sample size -- there is no finite N that guarantees certainty), got %s.", power), call. = FALSE)
}
.check_prop01 <- function(x, name) {
  if (is.null(x) || length(x) == 0 || any(is.na(x)) || any(x <= 0) || any(x >= 1))
    stop(sprintf("MS_INVALID_PARAMETER: --%s must be strictly between 0 and 1, got %s.",
                 name, if (is.null(x) || length(x) == 0) "NULL" else paste(x, collapse = ",")), call. = FALSE)
}
.check_corr <- function(x, name) {
  if (is.null(x) || is.na(x) || x <= -1 || x >= 1)
    stop(sprintf("MS_INVALID_PARAMETER: --%s must be strictly between -1 and 1, got %s.", name, if (is.null(x)) "NULL" else x), call. = FALSE)
}
.check_pos <- function(x, name) {
  if (is.null(x) || is.na(x) || x <= 0)
    stop(sprintf("MS_INVALID_PARAMETER: --%s must be a positive number, got %s.", name, if (is.null(x)) "NULL" else x), call. = FALSE)
}

# Binary-search n1 (group 1 size) so that a two-arm design with
# n2 = ratio * n1 reaches at least `target_power`, using an ALREADY-VALIDATED
# power(n1, n2, ...) function (never a new closed-form n formula). Monotone
# non-decreasing in n1 for every design pwr exposes an *2n.test for, so
# bisection is exact up to integer rounding.
.bisect_n1 <- function(power_at, target_power, lo = 2, hi = 200000) {
  if (power_at(hi) < target_power) {
    stop("MS_COMPUTE_FAILED: target power is not reachable for n1 up to 200000 at this effect size/ratio -- check the effect size and allocation ratio.", call. = FALSE)
  }
  while (hi - lo > 1) {
    mid <- floor((lo + hi) / 2)
    if (power_at(mid) >= target_power) hi <- mid else lo <- mid
  }
  hi
}

# ============================================================================
# 1. Two independent means (t-test)
# ============================================================================
ss_mean_2sample <- function(mean1, mean2, sd = NULL, sd1 = NULL, sd2 = NULL,
                             alpha = 0.05, power = 0.8, sided = "two", ratio = 1) {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  if (isTRUE(all.equal(mean1, mean2))) stop("MS_INVALID_PARAMETER: --mean1 and --mean2 are equal; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  sd_pooled <- if (!is.null(sd)) sd else if (!is.null(sd1) && !is.null(sd2)) sqrt((sd1^2 + sd2^2) / 2) else
    stop("MS_INVALID_PARAMETER: mean_2sample needs --sd (common SD) or both --sd1 and --sd2.", call. = FALSE)
  if (!is.null(sd)) .check_pos(sd, "sd") else { .check_pos(sd1, "sd1"); .check_pos(sd2, "sd2") }
  d <- abs(mean1 - mean2) / sd_pooled
  alt <- .sided_alt(sided)
  if (abs(ratio - 1) < 1e-9) {
    r <- pwr::pwr.t.test(d = d, sig.level = alpha, power = power, type = "two.sample", alternative = alt)
    n1 <- .ceil1(r$n); n2 <- n1
  } else {
    power_at <- function(n1) pwr::pwr.t2n.test(n1 = n1, n2 = ceiling(n1 * ratio), d = d, sig.level = alpha, alternative = alt)$power
    n1 <- .bisect_n1(power_at, power); n2 <- .ceil1(n1 * ratio)
  }
  list(design = "mean_2sample", family = "Two independent means (t-test)",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "Cohen's d", value = d), alpha = alpha, power = power,
       sided = sided, ratio = ratio,
       assumptions = list(mean1 = mean1, mean2 = mean2, sd_pooled = sd_pooled),
       engine = "pwr::pwr.t.test (type='two.sample')" ,
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 2. Paired means (paired t-test)
# ============================================================================
ss_mean_paired <- function(mean_diff, sd_diff = NULL, sd1 = NULL, sd2 = NULL, corr = NULL,
                            alpha = 0.05, power = 0.8, sided = "two") {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  if (isTRUE(all.equal(mean_diff, 0))) stop("MS_INVALID_PARAMETER: --mean-diff is 0; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  if (!is.null(corr)) .check_corr(corr, "corr")
  sdd <- if (!is.null(sd_diff)) sd_diff else if (!is.null(sd1) && !is.null(sd2) && !is.null(corr))
    sqrt(sd1^2 + sd2^2 - 2 * corr * sd1 * sd2) else
    stop("MS_INVALID_PARAMETER: mean_paired needs --sd-diff, or all of --sd1/--sd2/--corr.", call. = FALSE)
  if (!is.null(sd_diff)) .check_pos(sd_diff, "sd-diff") else { .check_pos(sd1, "sd1"); .check_pos(sd2, "sd2") }
  if (is.na(sdd) || sdd <= 0) stop(sprintf("MS_INVALID_PARAMETER: the derived SD of the differences (sqrt(sd1^2+sd2^2-2*corr*sd1*sd2)) is not a positive number (got %s) -- check --sd1/--sd2/--corr are consistent.", sdd), call. = FALSE)
  d <- abs(mean_diff) / sdd
  alt <- .sided_alt(sided)
  r <- pwr::pwr.t.test(d = d, sig.level = alpha, power = power, type = "paired", alternative = alt)
  n <- .ceil1(r$n)
  list(design = "mean_paired", family = "Paired means (paired t-test)",
       n1 = n, n2 = n, n_total = n, events = NA_integer_,
       effect = list(name = "Cohen's d (paired)", value = d), alpha = alpha, power = power,
       sided = sided, ratio = 1,
       assumptions = list(mean_diff = mean_diff, sd_diff = sdd),
       engine = "pwr::pwr.t.test (type='paired')",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 3. One-sample mean
# ============================================================================
ss_mean_1sample <- function(mean, mu0, sd, alpha = 0.05, power = 0.8, sided = "two") {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  .check_pos(sd, "sd")
  if (isTRUE(all.equal(mean, mu0))) stop("MS_INVALID_PARAMETER: --mean and --mu0 are equal; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  d <- abs(mean - mu0) / sd
  alt <- .sided_alt(sided)
  r <- pwr::pwr.t.test(d = d, sig.level = alpha, power = power, type = "one.sample", alternative = alt)
  n <- .ceil1(r$n)
  list(design = "mean_1sample", family = "One-sample mean (one-sample t-test)",
       n1 = n, n2 = NA_integer_, n_total = n, events = NA_integer_,
       effect = list(name = "Cohen's d", value = d), alpha = alpha, power = power,
       sided = sided, ratio = NA_real_,
       assumptions = list(mean = mean, mu0 = mu0, sd = sd),
       engine = "pwr::pwr.t.test (type='one.sample')",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 4. Two-sample mean, non-inferiority / superiority
# ============================================================================
ss_mean_2sample_ni <- function(sigma, margin, delta = 0, k = 1, alpha = 0.05, power = 0.8) {
  .load_pkg("TrialSize")
  .check_alpha_power(alpha, power)
  .check_pos(sigma, "sigma")
  # TrialSize's own formula puts (delta-margin)^2 -- i.e. (our CLI's
  # assumed-true-difference minus the NI/superiority margin), squared -- in
  # the denominator. When the assumed true difference sits exactly ON the
  # margin, that denominator is 0 and .ceil1(Inf) silently becomes NA (a
  # bare coercion warning), completing the whole run at exit 0 with an
  # all-NA table and a broken Methods sentence. No finite N attains the
  # requested power in that situation (the margin is defined as the
  # smallest detectable difference; a true difference exactly on it needs
  # infinite N), so this is a real MS_INVALID_PARAMETER, not a computation
  # this module failed to perform.
  if (isTRUE(all.equal(delta, margin)))
    stop("MS_INVALID_PARAMETER: --delta (the assumed true difference) equals --margin (the non-inferiority/superiority threshold); the TrialSize formula's denominator is zero and no finite sample size attains the requested power when the true difference sits exactly on the margin.", call. = FALSE)
  # Defect E3 (audit 2026-10), direction convention shared with
  # prop_2sample_ni: H0: mu1 - mu2 <= margin vs H1: mu1 - mu2 > margin
  # (group 1 = test arm; a negative margin is a non-inferiority margin, a
  # positive one a superiority margin). An assumed true difference INSIDE H0
  # (delta < margin) has power below alpha at every N; the squared TrialSize
  # denominator would still return a finite, meaningless N, so it is refused.
  if (delta < margin)
    stop(sprintf("MS_INVALID_PARAMETER: the assumed true difference --delta %s lies below --margin %s, i.e. inside H0: mu1 - mu2 <= margin; no sample size can reject H0 in that case. Check the direction convention (group 1 = test arm; a non-inferiority margin is negative).", format(delta), format(margin)), call. = FALSE)
  # TrialSize::TwoSampleMean.NIS(alpha, beta, sigma, k, delta, margin):
  # delta = the non-inferiority/superiority MARGIN (threshold); margin = the
  # assumed TRUE mean difference (mu_test - mu_control), usually 0. This is
  # the Arguments-section definition, verified against the package's own
  # worked example (TwoSampleMean.NIS(0.05,0.2,0.1,1,-0.05,0) -> 50, see
  # references/formulas.md) -- note the package's Description-block prose
  # names delta/margin the other way round and disagrees with its own
  # Arguments section; the Arguments section is what was verified to
  # reproduce the documented answer, so it is what this wrapper trusts. Our
  # own --margin/--delta CLI names follow the conventional clinical-trial
  # meaning (margin = NI/superiority threshold, delta = assumed true
  # difference), so this call deliberately swaps them into TrialSize's
  # (delta=threshold, margin=true-difference) argument slots.
  # TrialSize::TwoSampleMean.NIS()'s k parameter is n1/n2 (verified by reading
  # the package's source: it always `return(n1)`, computed internally as
  # n1 <- k * n2). This module's OWN --ratio/`k` argument here follows every
  # other two-arm design's convention instead (ratio = n2/n1, "allocation
  # ratio, group2/group1" -- see run_samplesize.R's --help text), so the two
  # meanings are reciprocals of each other. Passing our `k` (=ratio) directly
  # into TrialSize's k slot -- what this file used to do -- silently builds
  # n1 = ratio*n2 instead of the documented n2 = ratio*n1 (a --ratio 2 request
  # for twice as many controls as cases silently doubled the CASE arm
  # instead). Fix: pass TrialSize k = 1/ratio, and treat its return value
  # (always n1, per the source) as OUR n1; n2 is then derived as n1 * ratio,
  # matching every other two-arm design's n2-from-n1 construction exactly.
  n1 <- TrialSize::TwoSampleMean.NIS(alpha = alpha, beta = 1 - power, sigma = sigma, k = 1 / k,
                                      delta = margin, margin = delta)
  n1 <- .ceil1(n1); n2 <- .ceil1(n1 * k)
  list(design = "mean_2sample_ni", family = "Two-sample mean, non-inferiority/superiority",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "margin/sigma", value = margin / sigma), alpha = alpha, power = power,
       sided = "one", ratio = k,
       assumptions = list(sigma = sigma, margin = margin, assumed_true_difference = delta, k = k),
       hypothesis = sprintf("H0: mu1 - mu2 <= %s versus H1: mu1 - mu2 > %s", format(margin), format(margin)),
       engine = "TrialSize::TwoSampleMean.NIS",
       citation = "Chow SC, Shao J, Wang H. Sample Size Calculation in Clinical Research. New York: Marcel Dekker, 2003.")
}

# ============================================================================
# 5. Two independent proportions
# ============================================================================
ss_prop_2sample <- function(p1, p2, alpha = 0.05, power = 0.8, sided = "two", ratio = 1) {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  .check_prop01(p1, "p1"); .check_prop01(p2, "p2")
  if (isTRUE(all.equal(p1, p2))) stop("MS_INVALID_PARAMETER: --p1 and --p2 are equal; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  # abs() here, exactly as ss_mean_2sample() abs()'s Cohen's d: direction is
  # carried by alternative= (from --sided), not by the arbitrary sign that
  # falls out of which proportion was typed first as --p1 vs --p2. Feeding a
  # signed h into pwr::pwr.2p.test()/pwr.2p2n.test() with a one-sided
  # alternative crashes uniroot whenever the sign of h disagrees with the
  # alternative's direction (h<0 with alternative='greater'); it also matches
  # the reporting convention (Cohen's h is conventionally reported unsigned).
  h <- abs(pwr::ES.h(p1, p2))
  alt <- .sided_alt(sided)
  if (abs(ratio - 1) < 1e-9) {
    r <- pwr::pwr.2p.test(h = h, sig.level = alpha, power = power, alternative = alt)
    n1 <- .ceil1(r$n); n2 <- n1
  } else {
    power_at <- function(n1) pwr::pwr.2p2n.test(h = h, n1 = n1, n2 = ceiling(n1 * ratio), sig.level = alpha, alternative = alt)$power
    n1 <- .bisect_n1(power_at, power); n2 <- .ceil1(n1 * ratio)
  }
  list(design = "prop_2sample", family = "Two independent proportions",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "Cohen's h (arcsine)", value = h), alpha = alpha, power = power,
       sided = sided, ratio = ratio,
       assumptions = list(p1 = p1, p2 = p2),
       engine = "pwr::pwr.2p.test / pwr.2p2n.test (arcsine-transform h, Cohen 1988)",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 6. One proportion vs. a reference
# ============================================================================
ss_prop_1sample <- function(p, p0, alpha = 0.05, power = 0.8, sided = "two") {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  .check_prop01(p, "p"); .check_prop01(p0, "p0")
  if (isTRUE(all.equal(p, p0))) stop("MS_INVALID_PARAMETER: --p and --p0 are equal; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  # abs() -- see the identical comment in ss_prop_2sample() above.
  h <- abs(pwr::ES.h(p, p0))
  alt <- .sided_alt(sided)
  r <- pwr::pwr.p.test(h = h, sig.level = alpha, power = power, alternative = alt)
  n <- .ceil1(r$n)
  list(design = "prop_1sample", family = "One proportion vs. a reference value",
       n1 = n, n2 = NA_integer_, n_total = n, events = NA_integer_,
       effect = list(name = "Cohen's h (arcsine)", value = h), alpha = alpha, power = power,
       sided = sided, ratio = NA_real_,
       assumptions = list(p = p, p0 = p0),
       engine = "pwr::pwr.p.test",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 7. Two-sample proportion, non-inferiority / superiority
# ============================================================================
ss_prop_2sample_ni <- function(p1, p2, margin, k = 1, alpha = 0.05, power = 0.8) {
  .load_pkg("TrialSize")
  .check_alpha_power(alpha, power)
  .check_prop01(p1, "p1"); .check_prop01(p2, "p2")
  # Defect E3 (audit 2026-10): the old code required a positive margin and
  # used delta = |p1 - p2|, discarding the sign of the true difference. With
  # --p1 0.85 --p2 0.80 --margin -0.10 (a standard non-inferiority design) it
  # refused, and with a positive margin it silently returned the N for the
  # wrong hypothesis. Chow, Shao & Wang (2003) section 4.2 and
  # TrialSize::TwoSampleProportion.NIS(alpha, beta, p1, p2, k, delta, margin)
  # use the SIGNED (delta - margin) with delta = p1 - p2. Direction convention
  # (same as mean_2sample_ni): H0: p1 - p2 <= margin vs H1: p1 - p2 > margin,
  # group 1 = test arm; a negative margin is a non-inferiority margin and a
  # positive margin a superiority margin. Oracle:
  # TwoSampleProportion.NIS(0.05,0.2,0.85,0.80,1,0.05,-0.10) -> 79 per group.
  if (is.null(margin) || is.na(margin) || !is.finite(margin))
    stop("MS_INVALID_PARAMETER: --margin must be a finite number (negative for non-inferiority, positive for superiority).", call. = FALSE)
  delta <- p1 - p2
  # Same zero-denominator degeneracy as ss_mean_2sample_ni() above -- see the
  # comment there. Here the "assumed true difference" is derived (delta =
  # p1 - p2) rather than a separate CLI flag.
  if (isTRUE(all.equal(delta, margin)))
    stop("MS_INVALID_PARAMETER: --p1 - --p2 equals --margin (the non-inferiority/superiority threshold); the TrialSize formula's denominator is zero and no finite sample size attains the requested power when the assumed true difference sits exactly on the margin.", call. = FALSE)
  if (delta < margin)
    stop(sprintf("MS_INVALID_PARAMETER: the assumed true difference p1 - p2 = %s lies below --margin %s, i.e. inside H0: p1 - p2 <= margin; no sample size can reject H0 in that case. Check the direction convention (--p1 = test arm; a non-inferiority margin is negative; for an outcome where lower is better, enter the control arm as --p1).", format(delta), format(margin)), call. = FALSE)
  # Same k = n1/n2 vs. our ratio = n2/n1 reciprocal fix as ss_mean_2sample_ni()
  # above -- see the comment there for the full explanation and the source
  # evidence (TrialSize::TwoSampleProportion.NIS() also always returns n1).
  n1 <- TrialSize::TwoSampleProportion.NIS(alpha = alpha, beta = 1 - power, p1 = p1, p2 = p2,
                                            k = 1 / k, delta = delta, margin = margin)
  n1 <- .ceil1(n1); n2 <- .ceil1(n1 * k)
  list(design = "prop_2sample_ni", family = "Two-sample proportion, non-inferiority/superiority",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "p1 - p2", value = delta), alpha = alpha, power = power,
       sided = "one", ratio = k,
       assumptions = list(p1 = p1, p2 = p2, margin = margin, k = k),
       hypothesis = sprintf("H0: p1 - p2 <= %s versus H1: p1 - p2 > %s", format(margin), format(margin)),
       engine = "TrialSize::TwoSampleProportion.NIS",
       citation = "Chow SC, Shao J, Wang H. Sample Size Calculation in Clinical Research. New York: Marcel Dekker, 2003.")
}

# ============================================================================
# 8. Paired proportions (McNemar)
# ============================================================================
ss_prop_paired_mcnemar <- function(p10, p01, alpha = 0.05, power = 0.8) {
  .load_pkg("TrialSize")
  .check_alpha_power(alpha, power)
  .check_prop01(p10, "p10"); .check_prop01(p01, "p01")
  # TrialSize::McNemar.Test(alpha, beta, psai, paid): psai = p01/p10,
  # paid = p10+p01 -- verified against the package's own worked example
  # (McNemar.Test(0.05,0.2,0.2/0.5,.7) -> 59, i.e. p10=0.5, p01=0.2; see
  # references/formulas.md).
  psai <- p01 / p10
  paid <- p10 + p01
  n <- TrialSize::McNemar.Test(alpha = alpha, beta = 1 - power, psai = psai, paid = paid)
  n <- .ceil1(n)
  list(design = "prop_paired_mcnemar", family = "Paired proportions (McNemar test)",
       n1 = n, n2 = n, n_total = n, events = NA_integer_,
       effect = list(name = "p01 (discordant)", value = p01), alpha = alpha, power = power,
       sided = "two", ratio = NA_real_,
       assumptions = list(p10 = p10, p01 = p01),
       engine = "TrialSize::McNemar.Test",
       citation = "Chow SC, Shao J, Wang H. Sample Size Calculation in Clinical Research. New York: Marcel Dekker, 2003; Connor RJ. Sample size for testing differences in proportions for the paired-sample design. Biometrics 1987;43(1):207-211.")
}

# ============================================================================
# 9. One-way ANOVA
# ============================================================================
ss_anova <- function(k, f = NULL, means = NULL, sd = NULL, alpha = 0.05, power = 0.8) {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  if (is.null(f)) {
    if (is.null(means) || is.null(sd)) stop("MS_INVALID_PARAMETER: anova needs --f directly, or --means (comma list) and --sd.", call. = FALSE)
    if (length(means) != k) stop(sprintf("MS_INVALID_PARAMETER: --means has %d values but --k=%d groups.", length(means), k), call. = FALSE)
    .check_pos(sd, "sd")
    grand <- mean(means)
    f <- sqrt(mean((means - grand)^2)) / sd
  }
  if (isTRUE(all.equal(f, 0))) stop("MS_INVALID_PARAMETER: Cohen's f is 0 (--f 0, or --means are all equal); the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  r <- pwr::pwr.anova.test(k = k, f = f, sig.level = alpha, power = power)
  n_per <- .ceil1(r$n)
  list(design = "anova", family = "One-way ANOVA (k groups)",
       n1 = n_per, n2 = NA_integer_, n_total = n_per * k, events = NA_integer_,
       effect = list(name = "Cohen's f", value = f), alpha = alpha, power = power,
       sided = "two", ratio = NA_real_,
       assumptions = list(k = k, means = means, sd = sd),
       engine = "pwr::pwr.anova.test",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 10. Correlation (Pearson r)
# ============================================================================
ss_correlation <- function(r, alpha = 0.05, power = 0.8, sided = "two") {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  .check_corr(r, "r")
  if (isTRUE(all.equal(r, 0))) stop("MS_INVALID_PARAMETER: --r is 0; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  alt <- .sided_alt(sided)
  # pwr::pwr.r.test() needs a magnitude, not a signed r, once alternative=
  # is one-sided ('greater'): a negative r with alternative='greater' crashes
  # uniroot the same way a wrong-signed Cohen's h does above. Unlike h, the
  # REPORTED r keeps its original sign below (assumptions$r / effect$value)
  # -- a population correlation's sign is a real, meaningful part of the
  # assumption being stated, not an artefact of argument order the way a
  # Cohen's-convention letter's sign is.
  res <- pwr::pwr.r.test(r = abs(r), sig.level = alpha, power = power, alternative = alt)
  n <- .ceil1(res$n)
  list(design = "correlation", family = "correlation (Pearson's r)",
       n1 = n, n2 = NA_integer_, n_total = n, events = NA_integer_,
       effect = list(name = "r", value = r), alpha = alpha, power = power,
       sided = sided, ratio = NA_real_,
       assumptions = list(r = r),
       engine = "pwr::pwr.r.test",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 11. Chi-square, goodness of fit
# ============================================================================
ss_chisq_gof <- function(props_null, props_alt, alpha = 0.05, power = 0.8) {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  if (length(props_null) != length(props_alt)) stop("MS_INVALID_PARAMETER: --props-null and --props-alt must have the same number of categories.", call. = FALSE)
  if (any(is.na(props_null)) || any(props_null < 0) || any(props_null > 1)) stop("MS_INVALID_PARAMETER: --props-null values must all be in [0, 1].", call. = FALSE)
  if (any(is.na(props_alt)) || any(props_alt < 0) || any(props_alt > 1)) stop("MS_INVALID_PARAMETER: --props-alt values must all be in [0, 1].", call. = FALSE)
  if (abs(sum(props_null) - 1) > 1e-6) stop("MS_INVALID_PARAMETER: --props-null must sum to 1.", call. = FALSE)
  if (abs(sum(props_alt) - 1) > 1e-6) stop("MS_INVALID_PARAMETER: --props-alt must sum to 1.", call. = FALSE)
  if (all(abs(props_null - props_alt) < 1e-9)) stop("MS_INVALID_PARAMETER: --props-null and --props-alt are identical; the effect size is zero and no finite sample size reaches the requested power.", call. = FALSE)
  w <- pwr::ES.w1(P0 = props_null, P1 = props_alt)
  df <- length(props_null) - 1
  r <- pwr::pwr.chisq.test(w = w, df = df, sig.level = alpha, power = power)
  n <- .ceil1(r$N)
  list(design = "chisq_gof", family = "Chi-square goodness-of-fit",
       n1 = n, n2 = NA_integer_, n_total = n, events = NA_integer_,
       effect = list(name = "Cohen's w", value = w), alpha = alpha, power = power,
       sided = "two", ratio = NA_real_,
       assumptions = list(props_null = props_null, props_alt = props_alt, df = df),
       engine = "pwr::ES.w1 + pwr::pwr.chisq.test",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.")
}

# ============================================================================
# 12. Chi-square, test of association (r x c table)
# ============================================================================
ss_chisq_assoc <- function(w, rows, cols, alpha = 0.05, power = 0.8) {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power)
  if (is.null(w) || is.na(w) || w <= 0) stop(sprintf("MS_INVALID_PARAMETER: --w (Cohen's w) must be a positive number, got %s.", if (is.null(w)) "NULL" else w), call. = FALSE)
  if (is.null(rows) || is.na(rows) || rows < 2 || is.null(cols) || is.na(cols) || cols < 2)
    stop("MS_INVALID_PARAMETER: --rows and --cols must both be integers >= 2.", call. = FALSE)
  df <- (rows - 1) * (cols - 1)
  r <- pwr::pwr.chisq.test(w = w, df = df, sig.level = alpha, power = power)
  n <- .ceil1(r$N)
  list(design = "chisq_assoc", family = "Chi-square test of association (r x c table)",
       n1 = n, n2 = NA_integer_, n_total = n, events = NA_integer_,
       effect = list(name = "Cohen's w", value = w), alpha = alpha, power = power,
       sided = "two", ratio = NA_real_,
       assumptions = list(rows = rows, cols = cols, df = df),
       engine = "pwr::pwr.chisq.test",
       citation = "Cohen J. Statistical Power Analysis for the Behavioral Sciences. 2nd ed. 1988.",
       # provenance_note: an internal CLI usage tip, never a citation -- kept
       # out of `citation` so it cannot leak into the paste-ready Methods
       # sentence (draft_methods_en() only ever reads `citation`); shown
       # instead in the sample-size table's footnote (run_samplesize.R).
       provenance_note = "Use pwr::ES.w2() on your full expected-proportions table to derive w if you do not already have it.")
}

# ============================================================================
# 13. Survival (two-group log-rank / Schoenfeld)
# ============================================================================
ss_survival_logrank <- function(hr, alpha = 0.05, power = 0.8, sided = "two", ratio = 1,
                                 event_prob = NULL) {
  .load_pkg("gsDesign")
  .check_alpha_power(alpha, power)
  .check_pos(ratio, "ratio")
  if (is.null(hr) || is.na(hr) || hr <= 0) stop("MS_INVALID_PARAMETER: --hr must be a positive number.", call. = FALSE)
  if (isTRUE(all.equal(hr, 1))) stop("MS_INVALID_PARAMETER: --hr is 1 (no effect); no finite number of events reaches the requested power against a null of no difference.", call. = FALSE)
  events <- .ceil1(gsDesign::nEvents(hr = hr, alpha = alpha, sided = .sided_n(sided),
                                      beta = 1 - power, ratio = ratio))
  # Build the per-arm split the SAME way every other two-arm design does:
  # n1 first (the smaller/reference arm, from the raw pre-ceiling total),
  # then n2 = ceil(n1 * ratio) -- never n_total - n1. Building n2 as a
  # remainder made n1/n2 co-prime by construction whenever the raw total was
  # odd (e.g. 247 events, ratio=1 -> 124/123), so the allocation-ratio phrase
  # derived from them (samplesize_report.R's .ratio_phrase()) reduced to a
  # nonsensical "124:123" instead of the intended "1:1"/"1:2"/etc. n_total is
  # then DEFINED as n1+n2 (never computed independently), the same
  # ceil-the-components-then-sum discipline used everywhere else two related
  # totals are printed side by side (see run_samplesize.R's recruit_n and
  # ss_diagnostic_auc below) -- so the printed total can never disagree with
  # the printed arm sizes a few words later in the same sentence. This can
  # round n_total up by at most 1-2 participants versus events/event_prob
  # exactly; that is conservative (more, not fewer, participants than the
  # minimum), never a correctness problem.
  if (!is.null(event_prob) && (is.na(event_prob) || event_prob <= 0 || event_prob > 1))
    stop("MS_INVALID_PARAMETER: --event-prob must be in (0, 1].", call. = FALSE)
  n_total_target <- if (!is.null(event_prob)) events / event_prob else NA_real_
  n1 <- if (!is.na(n_total_target)) .ceil1(n_total_target / (1 + ratio)) else NA_integer_
  n2 <- if (!is.na(n_total_target)) .ceil1(n1 * ratio) else NA_integer_
  n_total <- if (!is.na(n_total_target)) n1 + n2 else NA_integer_
  list(design = "survival_logrank", family = "Two-group survival (log-rank test, Schoenfeld events)",
       n1 = n1, n2 = n2, n_total = n_total, events = events,
       effect = list(name = "hazard ratio", value = hr), alpha = alpha, power = power,
       sided = sided, ratio = ratio,
       assumptions = list(hr = hr, event_prob = event_prob),
       engine = "gsDesign::nEvents (Schoenfeld 1981)",
       citation = "Schoenfeld DA. The asymptotic properties of nonparametric tests for comparing survival distributions. Biometrika 1981;68(1):316-319.",
       # provenance_note: build-process/audit provenance, never a citation --
       # kept out of `citation` so it cannot leak into the paste-ready
       # Methods sentence; written instead under provenance/ by run_samplesize.R.
       provenance_note = "Cross-validated in this module's audit (research/phase2/audit3p-sample-size.md) against 3 independent third-party implementations that all omitted the allocation factor and under-estimated events ~4-fold.")
}

# ============================================================================
# 14/15/16. Diagnostic accuracy (precision-based: sensitivity, specificity, AUC)
# ============================================================================
.check_diagnostic_common <- function(prevalence, conf_width, conf_level) {
  .check_prop01(prevalence, "prevalence")
  .check_pos(conf_width, "conf-width")
  .check_prop01(conf_level, "conf-level")
}
ss_diagnostic_sens <- function(sens, prevalence, conf_width = 0.1, conf_level = 0.95) {
  .load_pkg("presize")
  .check_prop01(sens, "sens")
  .check_diagnostic_common(prevalence, conf_width, conf_level)
  r <- presize::prec_sens(sens = sens, prev = prevalence, conf.width = conf_width, conf.level = conf_level, method = "wilson")
  list(design = "diagnostic_sens", family = "Diagnostic accuracy: sensitivity precision",
       n1 = .ceil1(r$n), n2 = NA_integer_, n_total = .ceil1(r$ntot), events = NA_integer_,
       effect = list(name = "sensitivity", value = sens), alpha = 1 - conf_level, power = NA_real_,
       sided = "two", ratio = NA_real_,
       assumptions = list(sens = sens, prevalence = prevalence, conf_width = conf_width, conf_level = conf_level),
       engine = "presize::prec_sens (Wilson score CI)",
       citation = "Buderer NM. Statistical methodology: I. Incorporating the prevalence of disease into the sample size calculation for sensitivity and specificity. Acad Emerg Med 1996;3(9):895-900.")
}
ss_diagnostic_spec <- function(spec, prevalence, conf_width = 0.1, conf_level = 0.95) {
  .load_pkg("presize")
  .check_prop01(spec, "spec")
  .check_diagnostic_common(prevalence, conf_width, conf_level)
  r <- presize::prec_spec(spec = spec, prev = prevalence, conf.width = conf_width, conf.level = conf_level, method = "wilson")
  list(design = "diagnostic_spec", family = "Diagnostic accuracy: specificity precision",
       n1 = .ceil1(r$n), n2 = NA_integer_, n_total = .ceil1(r$ntot), events = NA_integer_,
       effect = list(name = "specificity", value = spec), alpha = 1 - conf_level, power = NA_real_,
       sided = "two", ratio = NA_real_,
       assumptions = list(spec = spec, prevalence = prevalence, conf_width = conf_width, conf_level = conf_level),
       engine = "presize::prec_spec (Wilson score CI)",
       citation = "Buderer NM. Statistical methodology: I. Incorporating the prevalence of disease into the sample size calculation for sensitivity and specificity. Acad Emerg Med 1996;3(9):895-900.")
}
ss_diagnostic_auc <- function(auc, prevalence, conf_width = 0.1, conf_level = 0.95) {
  .load_pkg("presize")
  .check_prop01(auc, "auc")
  .check_diagnostic_common(prevalence, conf_width, conf_level)
  r <- presize::prec_auc(auc = auc, prev = prevalence, conf.width = conf_width, conf.level = conf_level)
  # prec_auc()'s column layout is the OPPOSITE of prec_sens()/prec_spec():
  # here "n" is already the total, and "n1"/"n2" are the disease-positive /
  # disease-negative sub-counts (verified by inspecting the returned
  # data.frame directly, not assumed from prec_sens()'s naming).
  #
  # n1 and n2 are ceilinged INDEPENDENTLY (each is its own precision
  # requirement); r$n is presize's own SEPARATELY-rounded total, so
  # ceil(r$n1) + ceil(r$n2) does not always equal ceil(r$n) (e.g. auc=0.78,
  # prevalence=0.2, conf.width=0.06, conf.level=0.9 -> n1=249.50, n2=998.01,
  # n=1247.51 -> ceil(n1)+ceil(n2)=1249 but ceil(n)=1248, so the drafted
  # sentence's own "with disease"+"without disease" no longer summed to the
  # "total sample size" printed beside them). n_total is therefore DEFINED as
  # the sum of the two already-ceilinged components, never taken from r$n
  # directly -- the same discipline as ss_survival_logrank() above and
  # run_samplesize.R's recruit_n().
  n1 <- .ceil1(r$n1); n2 <- .ceil1(r$n2)
  list(design = "diagnostic_auc", family = "Diagnostic accuracy: AUC precision",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "AUC", value = auc), alpha = 1 - conf_level, power = NA_real_,
       sided = "two", ratio = NA_real_,
       assumptions = list(auc = auc, prevalence = prevalence, conf_width = conf_width, conf_level = conf_level),
       engine = "presize::prec_auc",
       # prec_auc() implements Hanley & McNeil (1982), NOT Obuchowski (2000)
       # -- verified by reading the package's own Rd (tools::Rd_db("presize")
       # [["prec_auc.Rd"]]): "following Hanley and McNeil (1982)", with the
       # References section citing Radiology 143, 29-36. Obuchowski (2000) is
       # a real, correctly-formatted citation, but it is a multi-reader ROC
       # power-table paper for comparing two imaging techniques, not the
       # single-AUC CI-width calculation this engine performs -- citing it
       # here would misattribute the calculation actually run. Confirmed
       # against PubMed (PMID 7063747, DOI 10.1148/radiology.143.1.7063747).
       citation = "Hanley JA, McNeil BJ. The meaning and use of the area under a receiver operating characteristic (ROC) curve. Radiology 1982;143(1):29-36.")
}

# ============================================================================
# 17/18. Prediction model development / external validation (Riley criteria)
# ============================================================================
ss_prediction_model <- function(type, ...) {
  .load_pkg("pmsampsize")
  args <- list(type = type, ...)
  args <- args[!vapply(args, is.null, logical(1))]
  r <- do.call(pmsampsize::pmsampsize, args)
  list(design = "prediction_model", family = "Prediction model development (Riley criteria)",
       n1 = NA_integer_, n2 = NA_integer_, n_total = .ceil1(r$sample_size), events = if (!is.null(r$events)) .ceil1(r$events) else NA_integer_,
       effect = list(name = "type", value = type), alpha = NA_real_, power = NA_real_,
       sided = NA_character_, ratio = NA_real_,
       assumptions = args[names(args) != "type"],
       results_table = r$results_table,
       engine = "pmsampsize::pmsampsize",
       citation = "Riley RD, Snell KIE, Ensor J, et al. Minimum sample size for developing a multivariable prediction model: PART II - binary and time-to-event outcomes. Stat Med 2019;38(7):1276-1296 (PMID 30357870). Riley RD, Ensor J, Snell KIE, et al. Calculating the sample size required for developing a clinical prediction model. BMJ 2020;368:m441 (PMID 32188600).")
}
ss_prediction_model_validation <- function(type, ...) {
  .load_pkg("pmvalsampsize")
  args <- list(type = type, ...)
  args <- args[!vapply(args, is.null, logical(1))]
  # pmvalsampsize() itself reports progress chatter (e.g. "Normal LP
  # distribution with parameters - mean=..., sd=...") as a side effect of
  # the simulation it runs internally, via message() (stderr) -- captured
  # and discarded here (suppressMessages() for the message()-based lines,
  # capture.output() as a second layer for anything written with cat()) so
  # it does not leak into the runner's own [1/4]..[4/4] progress lines. It
  # carries no information the results_table below doesn't already state
  # more precisely.
  out_capture <- utils::capture.output(r <- suppressMessages(do.call(pmvalsampsize::pmvalsampsize, args)))
  list(design = "prediction_model_validation", family = "Prediction model external validation (Riley criteria)",
       n1 = NA_integer_, n2 = NA_integer_, n_total = .ceil1(r$sample_size), events = if (!is.null(r$events)) .ceil1(r$events) else NA_integer_,
       effect = list(name = "type", value = type), alpha = NA_real_, power = NA_real_,
       sided = NA_character_, ratio = NA_real_,
       assumptions = args[names(args) != "type"],
       results_table = r$results_table,
       engine = "pmvalsampsize::pmvalsampsize",
       # Collins GS, Ogundimu EO, Altman DG (Stat Med 2016;35(2):214-226,
       # PMID 26553135) was cited here in an earlier version of this module.
       # It is a real, correctly-formatted citation, but it is a RESAMPLING
       # STUDY whose own conclusion is a "100 events, ideally 200+" rule of
       # thumb -- it is not the method pmvalsampsize() actually implements.
       # pmvalsampsize's own Rd \references (tools::Rd_db("pmvalsampsize")
       # [["pmvalsampsize.Rd"]]) names only Archer et al. 2020 (continuous)
       # and Riley et al. 2021 (binary) -- verified against PubMed: Riley et
       # al., Stat Med 2021;40(19):4230-4251, DOI 10.1002/sim.9025, PMID
       # 34031906, whose abstract describes exactly the O/E, calibration-
       # slope, C-statistic and net-benefit criteria this engine renders into
       # `tables/*_criteria_detail.md`; Archer et al., Stat Med
       # 2021;40(1):133-146, DOI 10.1002/sim.8766, PMID 33150684, the
       # matching continuous-outcome (type='c') criteria. This is the same
       # class of mistake this module already fixed once for diagnostic_auc/
       # Obuchowski (see ss_diagnostic_auc() above) -- citing a real,
       # correctly-formatted paper for the wrong method.
       citation = "Riley RD, Debray TPA, Collins G, Archer L, Ensor J, van Smeden M, Snell KIE. Minimum sample size for external validation of a clinical prediction model with a binary outcome. Stat Med 2021;40(19):4230-4251 (PMID 34031906). Archer L, Snell KIE, Ensor J, Hudda MT, Collins GS, Riley RD. Minimum sample size for external validation of a clinical prediction model with a continuous outcome. Stat Med 2021;40(1):133-146 (PMID 33150684).")
}
