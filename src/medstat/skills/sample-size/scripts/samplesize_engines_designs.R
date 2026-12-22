# samplesize_engines_designs.R -- six additional designs for the sample-size
# skill (WP-N4): two-sample equivalence for means and proportions (TOST),
# cluster-randomised trials, repeated measures (Frison-Pocock ANCOVA) and
# survival non-inferiority. ASCII only on purpose (CONVENTIONS.md rule 2).
#
# Sourced by run_samplesize.R AFTER samplesize_engines.R, whose helpers it
# reuses (.load_pkg, .check_*, .bisect_n1, .sided_n, ss_mean_2sample,
# ss_prop_2sample). Nothing in samplesize_engines.R was changed for these
# designs, so the 18 original designs stay byte-identical.
#
# Engine policy (same as the original file): call a verified package where one
# computes the quantity; otherwise use a documented closed form / numerical
# identity and cross-check it against an independent route inside the run.
#
#   mean_2sample_equiv  TOSTER::power_t_TOST (exact TOST power, Owen's Q) when
#                       installed; otherwise an exact numerical integral of the
#                       same power function (Phillips 1990 / Diletti 1991).
#                       Both are always cross-checked when TOSTER is present.
#   prop_2sample_equiv  exact normal-approximation TOST power with the same
#                       unpooled Wald variance prop_2sample_ni uses; cross-
#                       checked against TrialSize::TwoSampleProportion.Equiv-
#                       alence (identical at a zero true difference, an upper
#                       bound otherwise) and TwoSampleProportion.NIS (lower
#                       bound).
#   cluster_mean/prop   ss_mean_2sample / ss_prop_2sample inflated by the
#                       design effect (Donner & Klar 2000; Eldridge 2006).
#   repeated_measures   Frison & Pocock (1992) ANCOVA variance factor, cross-
#                       checked against a generalised-least-squares matrix
#                       computation and a t-test power calculation.
#   survival_ni         gsDesign::nEvents(hr0 = margin) (Schoenfeld events for
#                       a non-unit null hazard ratio), cross-checked against
#                       the closed form.

SS_NEW_DESIGNS <- c("mean_2sample_equiv", "prop_2sample_equiv", "cluster_mean", "cluster_prop",
                    "repeated_measures", "survival_ni")
SS_MARGIN_DESIGNS <- c("mean_2sample_equiv", "prop_2sample_equiv", "survival_ni")

# ceiling with a tolerance so 120.00000000000001 does not become 121.
.ceil_tol <- function(x) as.integer(ceiling(x - 1e-9))

.check_alpha_onesided <- function(alpha) {
  if (!is.null(alpha) && !is.na(alpha) && alpha >= 0.5)
    stop(sprintf("MS_INVALID_PARAMETER: --alpha is the ONE-sided level of each test for this design and must be below 0.5, got %s.", alpha), call. = FALSE)
}

.check_margin_rationale <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(trimws(x)) || identical(trimws(x), "TRUE"))
    stop("MS_INVALID_PARAMETER: --margin-rationale is mandatory for equivalence and non-inferiority designs: state in words why this margin is the largest difference (or hazard ratio) that is clinically irrelevant (e.g. --margin-rationale \"half the minimal clinically important difference of the reference trial\").", call. = FALSE)
  gsub("[[:space:]]+", " ", trimws(x))
}

.finite_or <- function(v, alt = 0) if (length(v) != 1 || !is.finite(v)) alt else v

# ============================================================================
# 1. Two independent means, equivalence (TOST)
# ============================================================================
# Exact power of the two one-sided t-tests (Schuirmann 1987) for equal-variance
# independent groups. Conditional on the pooled SD s the two test statistics
# are independent normals, so
#   power = E_s[ max(0, Phi((delta - t*s*c - d)/(sd*c)) - Phi((t*s*c - delta - d)/(sd*c))) ]
# with c = sqrt(1/n1 + 1/n2), t = qt(1 - alpha, n1 + n2 - 2) and nu*s^2/sd^2
# ~ chi-square(nu); the integrand is zero once s exceeds delta/(t*c).
.tost_t_power <- function(n1, n2, delta, sd, true_diff, alpha) {
  nu <- n1 + n2 - 2
  if (nu < 1) return(0)
  cc <- sqrt(1 / n1 + 1 / n2)
  tc <- stats::qt(1 - alpha, nu)
  xmax <- nu * (delta / (tc * cc * sd))^2
  a <- stats::qchisq(1e-13, nu); b <- min(xmax, stats::qchisq(1 - 1e-13, nu))
  if (!is.finite(b) || b <= a) return(0)
  f <- function(x) {
    s <- sd * sqrt(x / nu)
    hi <- (delta - tc * s * cc - true_diff) / (sd * cc)
    lo <- (tc * s * cc - delta - true_diff) / (sd * cc)
    pmax(0, stats::pnorm(hi) - stats::pnorm(lo)) * stats::dchisq(x, nu)
  }
  .finite_or(stats::integrate(f, a, b, rel.tol = 1e-10, subdivisions = 1000L)$value, 0)
}

ss_mean_2sample_equiv <- function(delta, sd, true_diff = 0, alpha = 0.05, power = 0.8, ratio = 1,
                                  margin_rationale = NULL) {
  .check_alpha_power(alpha, power); .check_alpha_onesided(alpha)
  .check_pos(delta, "delta"); .check_pos(sd, "sd"); .check_pos(ratio, "ratio")
  rationale <- .check_margin_rationale(margin_rationale)
  if (is.null(true_diff) || is.na(true_diff) || !is.finite(true_diff))
    stop("MS_INVALID_PARAMETER: --true-diff must be a finite number.", call. = FALSE)
  if (abs(true_diff) >= delta)
    stop(sprintf("MS_INVALID_PARAMETER: the assumed true difference --true-diff %s lies on or outside the equivalence margin +-%s, i.e. inside H0: |mu1 - mu2| >= margin; no sample size can establish equivalence in that case.", format(true_diff), format(delta)), call. = FALSE)
  pw_fb <- function(n1) .tost_t_power(n1, ceiling(n1 * ratio), delta, sd, true_diff, alpha)
  n1_fb <- .bisect_n1(pw_fb, power)
  have_toster <- requireNamespace("TOSTER", quietly = TRUE)
  n1_pk <- NA_integer_
  if (have_toster) {
    pw_pk <- function(n1) .finite_or(tryCatch(
      TOSTER::power_t_TOST(n = c(n1, ceiling(n1 * ratio)), delta = true_diff, sd = sd, eqb = delta,
                           alpha = alpha, type = "two.sample")$power, error = function(e) 0), 0)
    n1_pk <- .bisect_n1(pw_pk, power)
    if (abs(n1_pk - n1_fb) > 1)
      stop(sprintf("MS_COMPUTE_FAILED: TOSTER::power_t_TOST (n1 = %d) and the independent numerical TOST power (n1 = %d) disagree by more than 1 per group; refusing to report a sample size the two routes do not corroborate.", n1_pk, n1_fb), call. = FALSE)
  }
  n1 <- if (have_toster) n1_pk else n1_fb
  n2 <- .ceil1(n1 * ratio)
  list(design = "mean_2sample_equiv", family = "Two independent means, equivalence (two one-sided tests)",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "equivalence margin", value = delta), alpha = alpha, power = power,
       sided = "one", ratio = ratio,
       assumptions = list(delta = delta, sd = sd, true_diff = true_diff),
       hypothesis = sprintf("H0: |mu1 - mu2| >= %s versus H1: |mu1 - mu2| < %s", format(delta), format(delta)),
       margin_rationale = rationale,
       extra = list(equiv_margin = delta, true_diff = true_diff, sd = sd, margin_rationale = rationale),
       engine = if (have_toster) "TOSTER::power_t_TOST (exact power of two one-sided t-tests)" else
         "exact power of two one-sided t-tests by numerical integration (Phillips 1990; TOSTER not installed)",
       citation = "Schuirmann DJ. A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. J Pharmacokinet Biopharm 1987;15(6):657-680. Phillips KF. Power of the two one-sided tests procedure in bioequivalence. J Pharmacokinet Biopharm 1990;18(2):137-144. Julious SA. Tutorial in biostatistics: sample sizes for clinical trials with normal data. Stat Med 2004;23(12):1921-1986.",
       provenance_note = sprintf("Cross-check: TOSTER::power_t_TOST n1 = %s; independent numerical TOST power n1 = %d (agreement within 1 per group is required).",
                                 if (have_toster) as.character(n1_pk) else "not run (package not installed)", n1_fb))
}

# ============================================================================
# 2. Two independent proportions, equivalence (TOST, Wald variance)
# ============================================================================
# Normal-approximation power of two one-sided Wald tests with the unpooled
# variance evaluated at the assumed proportions (the variance prop_2sample_ni
# uses): power = Phi((delta - d)/se - z_a) + Phi((delta + d)/se - z_a) - 1.
.tost_prop_power <- function(n1, n2, p1, p2, delta, alpha) {
  d <- p1 - p2
  se <- sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
  za <- stats::qnorm(1 - alpha)
  max(0, stats::pnorm((delta - d) / se - za) + stats::pnorm((delta + d) / se - za) - 1)
}

ss_prop_2sample_equiv <- function(p1, p2, delta, alpha = 0.05, power = 0.8, ratio = 1,
                                  margin_rationale = NULL) {
  .check_alpha_power(alpha, power); .check_alpha_onesided(alpha)
  .check_prop01(p1, "p1"); .check_prop01(p2, "p2"); .check_pos(delta, "delta"); .check_pos(ratio, "ratio")
  rationale <- .check_margin_rationale(margin_rationale)
  d <- p1 - p2
  if (abs(d) >= delta)
    stop(sprintf("MS_INVALID_PARAMETER: the assumed true difference p1 - p2 = %s lies on or outside the equivalence margin +-%s, i.e. inside H0: |p1 - p2| >= margin; no sample size can establish equivalence in that case.", format(d), format(delta)), call. = FALSE)
  n1 <- .bisect_n1(function(n1) .tost_prop_power(n1, ceiling(n1 * ratio), p1, p2, delta, alpha), power)
  n2 <- .ceil1(n1 * ratio)
  # Independent cross-checks (TrialSize, Chow, Shao & Wang 2003, section 4.2).
  # Equivalence formula: n = (z_a + z_{b/2})^2 V / (delta - |d|)^2, exact at a
  # zero true difference and CONSERVATIVE otherwise (it spends beta/2 on the
  # near margin although the far margin's miss probability is negligible);
  # NIS formula with z_b is the one-sided (near-margin) requirement and a
  # lower bound. The exact TOST N must sit between them (+-2 for the rounding
  # of the second arm).
  n_chow <- NA_integer_; n_bind <- NA_integer_
  if (requireNamespace("TrialSize", quietly = TRUE)) {
    n_chow <- .ceil1(TrialSize::TwoSampleProportion.Equivalence(
      alpha = alpha, beta = 1 - power, p1 = p1, p2 = p2, k = 1 / ratio, delta = d, margin = delta))
    n_bind <- .ceil1(TrialSize::TwoSampleProportion.NIS(
      alpha = alpha, beta = 1 - power, p1 = p1, p2 = p2, k = 1 / ratio, delta = d,
      margin = if (d >= 0) delta else -delta))
    if (n1 > n_chow + 2 || n1 < n_bind - 2)
      stop(sprintf("MS_COMPUTE_FAILED: the exact TOST sample size (n1 = %d) falls outside the bracket given by TrialSize's one-sided (n1 = %d) and textbook equivalence (n1 = %d) formulas; refusing to report an uncorroborated number.", n1, n_bind, n_chow), call. = FALSE)
    if (abs(d) < 1e-12 && abs(n1 - n_chow) > 1)
      stop(sprintf("MS_COMPUTE_FAILED: at a zero true difference the exact TOST sample size (n1 = %d) must equal TrialSize::TwoSampleProportion.Equivalence (n1 = %d) within 1.", n1, n_chow), call. = FALSE)
  }
  list(design = "prop_2sample_equiv", family = "Two independent proportions, equivalence (two one-sided tests)",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "equivalence margin", value = delta), alpha = alpha, power = power,
       sided = "one", ratio = ratio,
       assumptions = list(p1 = p1, p2 = p2, delta = delta, true_diff = d),
       hypothesis = sprintf("H0: |p1 - p2| >= %s versus H1: |p1 - p2| < %s", format(delta), format(delta)),
       margin_rationale = rationale,
       extra = list(equiv_margin = delta, true_diff = d, n1_textbook_formula = n_chow, margin_rationale = rationale),
       engine = "exact normal-approximation power of two one-sided Wald tests (unpooled variance), cross-checked against TrialSize",
       citation = "Blackwelder WC. 'Proving the null hypothesis' in clinical trials. Control Clin Trials 1982;3(4):345-353. Chow SC, Shao J, Wang H. Sample Size Calculation in Clinical Research. New York: Marcel Dekker, 2003. Julious SA, Campbell MJ. Tutorial in biostatistics: sample sizes for parallel group clinical trials with binary data. Stat Med 2012;31(24):2904-2936.",
       provenance_note = sprintf("Cross-check: TrialSize equivalence formula (textbook, conservative when the true difference is non-zero) n1 = %s; TrialSize one-sided formula (lower bound) n1 = %s; the exact TOST n1 = %d must lie between them.",
                                 if (is.na(n_chow)) "not run" else as.character(n_chow),
                                 if (is.na(n_bind)) "not run" else as.character(n_bind), n1))
}

# ============================================================================
# 3. Cluster-randomised trials (design-effect inflation)
# ============================================================================
# DE = 1 + ((cv^2 + 1) * m - 1) * icc  (Eldridge 2006; cv = 0 gives Donner &
# Klar's 1 + (m - 1) * icc). With a FIXED number of clusters per arm k the
# cluster size solves k * m = n_I * DE(m):
#   m = n_I * (1 - icc) / (k - n_I * (cv^2 + 1) * icc),
# feasible only when k > n_I * (cv^2 + 1) * icc (Hemming 2011).
.cluster_design_effect <- function(m, icc, cv = 0) 1 + ((cv^2 + 1) * m - 1) * icc

.cluster_inflate <- function(base, design, family, icc, cluster_size, n_clusters, cv_cluster, ratio) {
  if (is.null(icc) || is.na(icc) || icc < 0 || icc >= 1)
    stop(sprintf("MS_INVALID_PARAMETER: --icc must be in [0, 1), got %s.", if (is.null(icc)) "NULL" else icc), call. = FALSE)
  if (is.null(cv_cluster) || is.na(cv_cluster) || cv_cluster < 0)
    stop("MS_INVALID_PARAMETER: --cv-cluster must be a non-negative number.", call. = FALSE)
  has_m <- !is.null(cluster_size) && !is.na(cluster_size)
  has_k <- !is.null(n_clusters) && !is.na(n_clusters)
  if (has_m == has_k)
    stop("MS_INVALID_PARAMETER: give exactly one of --cluster-size (solve for the number of clusters) or --n-clusters (clusters per arm available; solve for the cluster size).", call. = FALSE)
  nI1 <- base$n1; nI2 <- base$n2
  if (has_m) {
    if (cluster_size < 1) stop("MS_INVALID_PARAMETER: --cluster-size must be at least 1.", call. = FALSE)
    m <- cluster_size
    de <- .cluster_design_effect(m, icc, cv_cluster)
    k1 <- .ceil_tol(.ceil_tol(nI1 * de) / m); k2 <- .ceil_tol(.ceil_tol(nI2 * de) / m)
    mode <- "n_clusters"
  } else {
    if (abs(ratio - 1) > 1e-9)
      stop("MS_INVALID_PARAMETER: --n-clusters (fixed number of clusters, solve for cluster size) is only supported with equal allocation (--ratio 1).", call. = FALSE)
    if (n_clusters < 2 || abs(n_clusters - round(n_clusters)) > 1e-9)
      stop("MS_INVALID_PARAMETER: --n-clusters must be a whole number of clusters per arm, at least 2.", call. = FALSE)
    k1 <- k2 <- as.integer(round(n_clusters))
    kmin <- nI1 * (cv_cluster^2 + 1) * icc
    if (k1 <= kmin)
      stop(sprintf("MS_INVALID_PARAMETER: %d clusters per arm cannot reach the requested power at any cluster size: the individually randomised requirement is %d per arm and the number of clusters per arm must exceed n_I x (cv^2 + 1) x ICC = %.3f (Hemming et al. 2011); recruit more clusters or lower the target.", k1, nI1, kmin), call. = FALSE)
    m <- max(1L, .ceil_tol(nI1 * (1 - icc) / (k1 - kmin)))
    de <- .cluster_design_effect(m, icc, cv_cluster)
    mode <- "cluster_size"
  }
  n1 <- .ceil_tol(k1 * m); n2 <- .ceil_tol(k2 * m)
  base$design <- design; base$family <- family
  base$n1 <- n1; base$n2 <- n2; base$n_total <- n1 + n2
  base$extra <- list(icc = icc, cluster_size = m, cv_cluster = cv_cluster, design_effect = de,
                     n_clusters_arm1 = k1, n_clusters_arm2 = k2, n_clusters_total = k1 + k2,
                     n_individual_arm1 = nI1, n_individual_arm2 = nI2, solved_for = mode)
  base$assumptions$icc <- icc; base$assumptions$cluster_size <- m
  base$assumptions$cv_cluster <- cv_cluster; base$assumptions$design_effect <- de
  base$assumptions$solved_for <- mode
  base$engine <- paste0(base$engine, " with design-effect inflation")
  base$citation <- paste0(base$citation, " Donner A, Klar N. Design and Analysis of Cluster Randomization Trials in Health Research. London: Arnold, 2000. Hemming K, Girling AJ, Sitch AJ, Marsh J, Lilford RJ. Sample size calculations for cluster randomised controlled trials with a fixed number of clusters. BMC Med Res Methodol 2011;11:102. Eldridge SM, Ashby D, Kerry S. Sample size for cluster randomized trials: effect of coefficient of variation of cluster size and analysis method. Int J Epidemiol 2006;35(5):1292-1300.")
  base$provenance_note <- NULL
  base
}

ss_cluster_mean <- function(mean1, mean2, sd = NULL, sd1 = NULL, sd2 = NULL, alpha = 0.05, power = 0.8,
                            sided = "two", ratio = 1, icc = NULL, cluster_size = NULL, n_clusters = NULL,
                            cv_cluster = 0) {
  base <- ss_mean_2sample(mean1 = mean1, mean2 = mean2, sd = sd, sd1 = sd1, sd2 = sd2, alpha = alpha,
                          power = power, sided = sided, ratio = ratio)
  .cluster_inflate(base, "cluster_mean", "Cluster-randomised trial, two means (two-sample N x design effect)",
                   icc, cluster_size, n_clusters, cv_cluster, ratio)
}

ss_cluster_prop <- function(p1, p2, alpha = 0.05, power = 0.8, sided = "two", ratio = 1, icc = NULL,
                            cluster_size = NULL, n_clusters = NULL, cv_cluster = 0) {
  base <- ss_prop_2sample(p1 = p1, p2 = p2, alpha = alpha, power = power, sided = sided, ratio = ratio)
  .cluster_inflate(base, "cluster_prop", "Cluster-randomised trial, two proportions (two-sample N x design effect)",
                   icc, cluster_size, n_clusters, cv_cluster, ratio)
}

# ============================================================================
# 4. Repeated measures: mean of k follow-ups, baseline-adjusted (ANCOVA)
# ============================================================================
# Frison & Pocock (1992): unit-variance compound symmetry (common correlation
# rho between any two measurements, baseline included), t baseline measures
# averaged and used as the ANCOVA covariate, k follow-up measurements averaged
# into the response. The variance of the treatment contrast is
#   Var = (2 sigma^2 / n) * lambda,
#   lambda = (1 + (k - 1) rho) / k  -  t rho^2 / (1 + (t - 1) rho)
# (the second term is absent without a baseline, t = 0).
.rm_lambda <- function(k, t, rho) {
  (1 + (k - 1) * rho) / k - if (t > 0) t * rho^2 / (1 + (t - 1) * rho) else 0
}

# Independent check by generalised least squares on the stacked (t + k)-visit
# model: common baseline mean in both arms, free follow-up means, a treatment
# effect on every follow-up; the contrast is the mean of the follow-up effects.
.rm_lambda_gls <- function(k, t, rho) {
  m <- k + t
  S <- matrix(rho, m, m); diag(S) <- 1
  Si <- solve(S)
  post <- rbind(matrix(0, t, k), diag(k))
  base_col <- if (t > 0) matrix(c(rep(1, t), rep(0, k)), ncol = 1) else NULL
  X0 <- cbind(base_col, post, matrix(0, m, k))
  X1 <- cbind(base_col, post, post)
  V <- solve(t(X0) %*% Si %*% X0 + t(X1) %*% Si %*% X1)
  idx <- (ncol(X0) - k + 1):ncol(X0)
  w <- rep(1 / k, k)
  as.numeric(t(w) %*% V[idx, idx, drop = FALSE] %*% w) / 2
}

ss_repeated_measures <- function(diff, sd, rho, n_post = 1, n_baseline = 1, alpha = 0.05, power = 0.8,
                                 sided = "two", ratio = 1) {
  .load_pkg("pwr")
  .check_alpha_power(alpha, power); .check_pos(sd, "sd"); .check_pos(ratio, "ratio")
  if (is.null(diff) || is.na(diff) || !is.finite(diff) || abs(diff) < 1e-12)
    stop("MS_INVALID_PARAMETER: --diff (the between-arm difference in the mean of the follow-up measurements) must be a non-zero number.", call. = FALSE)
  if (is.null(rho) || is.na(rho) || rho < 0 || rho >= 1)
    stop(sprintf("MS_INVALID_PARAMETER: --rho must be in [0, 1) (common within-subject correlation), got %s.", if (is.null(rho)) "NULL" else rho), call. = FALSE)
  k <- n_post; t <- n_baseline
  if (is.null(k) || is.na(k) || k < 1 || abs(k - round(k)) > 1e-9)
    stop("MS_INVALID_PARAMETER: --n-post must be a whole number of follow-up measurements, at least 1.", call. = FALSE)
  if (is.null(t) || is.na(t) || t < 0 || abs(t - round(t)) > 1e-9)
    stop("MS_INVALID_PARAMETER: --n-baseline must be a whole number of baseline measurements, 0 (no baseline adjustment) or more.", call. = FALSE)
  k <- as.integer(round(k)); t <- as.integer(round(t))
  lambda <- .rm_lambda(k, t, rho)
  lambda_gls <- .rm_lambda_gls(k, t, rho)
  if (!is.finite(lambda) || lambda <= 0 || abs(lambda - lambda_gls) > 1e-8)
    stop(sprintf("MS_COMPUTE_FAILED: the closed-form Frison-Pocock variance factor (%s) and the generalised-least-squares computation (%s) disagree; refusing to size the trial.", format(lambda), format(lambda_gls)), call. = FALSE)
  zs <- stats::qnorm(1 - alpha / .sided_n(sided)) + stats::qnorm(power)
  n1 <- .ceil_tol(lambda * sd^2 * (1 + 1 / ratio) * zs^2 / diff^2)
  n1 <- max(n1, 2L)
  n2 <- .ceil1(n1 * ratio)
  # t-test cross-check: the same contrast analysed with the effective SD
  # sd * sqrt(lambda); differs from the normal-approximation N only by the
  # usual t-versus-z allowance (recorded, not enforced).
  d_eff <- abs(diff) / (sd * sqrt(lambda)); alt <- .sided_alt(sided)
  n_t <- if (abs(ratio - 1) < 1e-9) .ceil1(pwr::pwr.t.test(d = d_eff, sig.level = alpha, power = power, type = "two.sample", alternative = alt)$n) else
    .bisect_n1(function(n1) pwr::pwr.t2n.test(n1 = n1, n2 = ceiling(n1 * ratio), d = d_eff, sig.level = alpha, alternative = alt)$power, power)
  list(design = "repeated_measures", family = "Repeated measures, mean of follow-ups adjusted for baseline (ANCOVA)",
       n1 = n1, n2 = n2, n_total = n1 + n2, events = NA_integer_,
       effect = list(name = "standardised difference", value = abs(diff) / sd), alpha = alpha, power = power,
       sided = sided, ratio = ratio,
       assumptions = list(diff = diff, sd = sd, rho = rho, n_post = k, n_baseline = t, variance_factor = lambda),
       extra = list(rho = rho, n_post = k, n_baseline = t, variance_factor = lambda, n1_t_test_check = n_t),
       engine = "Frison-Pocock ANCOVA variance factor, normal approximation (cross-checked by generalised least squares and a t-test)",
       citation = "Frison L, Pocock SJ. Repeated measures in clinical trials: analysis using mean summary statistics and its implications for design. Stat Med 1992;11(13):1685-1704. Borm GF, Fransen J, Lemmens WAJG. A simple sample size formula for analysis of covariance in randomized clinical trials. J Clin Epidemiol 2007;60(12):1234-1238.",
       provenance_note = sprintf("Variance factor lambda = %.6f (closed form) = %.6f (generalised least squares). t-test cross-check n1 = %d versus normal-approximation n1 = %d per group.",
                                 lambda, lambda_gls, n_t, n1))
}

# ============================================================================
# 5. Survival non-inferiority on the hazard ratio (Schoenfeld events)
# ============================================================================
ss_survival_ni <- function(hr = 1, margin, alpha = 0.025, power = 0.8, ratio = 1, event_prob = NULL,
                           margin_rationale = NULL) {
  .load_pkg("gsDesign")
  .check_alpha_power(alpha, power); .check_alpha_onesided(alpha); .check_pos(ratio, "ratio")
  rationale <- .check_margin_rationale(margin_rationale)
  if (is.null(hr) || is.na(hr) || hr <= 0) stop("MS_INVALID_PARAMETER: --hr (the assumed true hazard ratio, test arm / control arm) must be a positive number.", call. = FALSE)
  if (is.null(margin) || is.na(margin) || margin <= 0) stop("MS_INVALID_PARAMETER: --margin (the hazard-ratio margin) must be a positive number; a non-inferiority margin is above 1 (e.g. 1.3).", call. = FALSE)
  if (hr >= margin)
    stop(sprintf("MS_INVALID_PARAMETER: the assumed true hazard ratio --hr %s is not below --margin %s, i.e. it lies inside H0: HR >= margin; no number of events can reject H0 in that case. Convention: HR = hazard in the test arm / hazard in the control arm; lower is better.", format(hr), format(margin)), call. = FALSE)
  if (!is.null(event_prob) && (is.na(event_prob) || event_prob <= 0 || event_prob > 1))
    stop("MS_INVALID_PARAMETER: --event-prob must be in (0, 1].", call. = FALSE)
  ev_raw <- gsDesign::nEvents(hr = hr, alpha = alpha, beta = 1 - power, ratio = ratio, sided = 1, hr0 = margin)
  ev_closed <- (stats::qnorm(1 - alpha) + stats::qnorm(power))^2 * (1 + ratio)^2 / ratio / (log(hr) - log(margin))^2
  if (!is.finite(ev_raw) || abs(ev_raw - ev_closed) > 1e-6 * max(1, ev_closed))
    stop(sprintf("MS_COMPUTE_FAILED: gsDesign::nEvents (%s) and the closed-form Schoenfeld non-inferiority events (%s) disagree.", format(ev_raw), format(ev_closed)), call. = FALSE)
  events <- .ceil_tol(ev_raw)
  n_total_target <- if (!is.null(event_prob)) events / event_prob else NA_real_
  n1 <- if (!is.na(n_total_target)) .ceil_tol(n_total_target / (1 + ratio)) else NA_integer_
  n2 <- if (!is.na(n_total_target)) .ceil1(n1 * ratio) else NA_integer_
  n_total <- if (!is.na(n_total_target)) n1 + n2 else NA_integer_
  list(design = "survival_ni", family = "Two-group survival, non-inferiority on the hazard ratio (Schoenfeld events)",
       n1 = n1, n2 = n2, n_total = n_total, events = events,
       effect = list(name = "hazard ratio", value = hr), alpha = alpha, power = power,
       sided = "one", ratio = ratio,
       assumptions = list(hr = hr, margin = margin, event_prob = event_prob),
       hypothesis = sprintf("H0: HR >= %s versus H1: HR < %s", format(margin), format(margin)),
       margin_rationale = rationale,
       extra = list(hr_margin = margin, margin_rationale = rationale),
       engine = "gsDesign::nEvents with a non-unit null hazard ratio (Schoenfeld 1981)",
       citation = "Schoenfeld DA. The asymptotic properties of nonparametric tests for comparing survival distributions. Biometrika 1981;68(1):316-319. Jung SH, Kang SJ, McCall LM, Blumenstein B. Sample size computation for two-sample noninferiority log-rank test. J Biopharm Stat 2005;15(6):969-979. Chow SC, Shao J, Wang H. Sample Size Calculation in Clinical Research. New York: Marcel Dekker, 2003.",
       provenance_note = sprintf("Cross-check: closed form (z_a + z_b)^2 (1 + r)^2 / (r (log HR - log HR0)^2) = %.4f events versus gsDesign::nEvents = %.4f.", ev_closed, ev_raw))
}
