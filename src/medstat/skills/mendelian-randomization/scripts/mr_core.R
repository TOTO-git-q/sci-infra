# mr_core.R -- two-sample summary-data Mendelian randomization engine.
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
#
# Origin: this file is a from-scratch R re-implementation, not a port, of the
# 672-line Python engine reviewed in
# research/phase2/audit3p-mendelian-randomization.md (verdict: wrap). That
# review cross-validated the IVW and (after a fix) MR-Egger point
# estimates/SEs against CRAN `MendelianRandomization` 0.10.0 to 6 decimal
# places; the closed-form algebra below reproduces those same two
# cross-checked results, and independently fixes the four other defects the
# review found in the Python original (see the comment above each function
# for which defect it replaces):
#   1. Flexible instrument-file column names (audit sec 2.1.1: the shipped
#      engine's --instruments path 100% crashed on the exact field names its
#      own SKILL.md documented).
#   2. F-statistic always computed from beta_exposure/se_exposure, never
#      merely transcribed from an input field (audit sec 2.1.2).
#   3. MR-Egger applies the Bowden (2015) sign-orientation step before
#      fitting (audit sec 2.1.3: omitting it understated SE ~2x).
#   4. Weighted median bootstraps BOTH beta_exposure and beta_outcome, not
#      outcome only (audit sec 2.1.4).
#   5. Weighted mode uses an adaptive (Silverman's-rule) bandwidth times a
#      user-settable phi, not a hard-coded absolute constant, and its SE
#      comes from a parametric bootstrap of the per-SNP Wald ratios with
#      SE = mad(boot) (Hartwig 2017 / mr_mbe; D1 fix), not an undocumented
#      closed-form guess (audit sec 2.1.5 / 2.1.6).
#   6. Steiger directionality only runs when the caller supplies
#      n_exposure/n_outcome (a real sample-size input, per Hemani et al.
#      2017); when they are absent the function returns an explicit
#      "not computed" result instead of a number with no statistical basis
#      (audit sec 2.1.7 -- the Python original had NO sample-size field at
#      all and could not have implemented the method it cited).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ------------------------------------------------------------- column names --

# Canonical instrument-table column set this engine computes on. Values are
# case-/separator-insensitive alias lists a user's file is matched against.
MR_COLUMN_ALIASES <- list(
  snp            = c("snp", "rsid", "rs_id", "variant", "variant_id", "marker"),
  effect_allele  = c("effect_allele", "ea", "a1", "eff_allele", "allele1"),
  other_allele   = c("other_allele", "oa", "a2", "ref_allele", "allele2", "noneffect_allele"),
  # NOTE: "maf" (minor allele frequency) is deliberately NOT an alias for
  # eaf here. A MAF is <=0.5 on both arms by construction, so if it were
  # accepted as an eaf substitute, harmonize_two_arm_data()'s palindromic
  # strand-flip test (abs(eaf-eaf_outcome) vs abs(eaf-(1-eaf_outcome))) would
  # always see two numbers <=0.5 close together, silently conclude
  # "aligned" for every palindromic SNP, and keep genuinely strand-flipped
  # ones with the wrong sign -- with no warning (round 2 acceptance finding).
  # A file with only a MAF column should be re-derived to a true
  # effect-allele-frequency column, or its palindromic SNPs will need manual
  # review.
  eaf            = c("eaf", "effect_allele_freq", "eaf_exposure", "af"),
  # "beta"/"se"/"pval" (bare, no _exposure/_outcome suffix) are included so a
  # single-trait GWAS extract file (used by harmonize_two_arm_data() for
  # BOTH the exposure and outcome file, one at a time, before the outcome
  # file's canonical names are suffixed with _outcome) is recognised without
  # requiring the user to pre-rename columns.
  beta_exposure  = c("beta_exposure", "beta.exposure", "b_exp", "beta_exp", "bx", "beta"),
  se_exposure    = c("se_exposure", "se.exposure", "se_exp", "sx", "se"),
  pval_exposure  = c("pval_exposure", "pval.exposure", "p_exp", "p_exposure", "pval"),
  beta_outcome   = c("beta_outcome", "beta.outcome", "b_out", "beta_out", "by"),
  se_outcome     = c("se_outcome", "se.outcome", "se_out", "sy"),
  pval_outcome   = c("pval_outcome", "pval.outcome", "p_out", "p_outcome")
)

.norm_name <- function(s) tolower(gsub("[^a-z0-9]", "", tolower(s)))

# normalize_instrument_columns(): renames whatever headers the user's file
# has onto the canonical names above, matching case- and separator-
# insensitively. Fixes audit sec 2.1.1 (the shipped engine required an exact,
# undocumented lower-case key set and crashed on the very field names its own
# SKILL.md told users to supply). Required columns missing after aliasing
# raise MS_MISSING_COLUMNS naming exactly what is absent, not a bare
# constructor TypeError.
normalize_instrument_columns <- function(df, required = c("snp", "beta_exposure", "se_exposure",
                                                            "beta_outcome", "se_outcome")) {
  raw_names <- names(df)
  norm_raw <- .norm_name(raw_names)
  out <- df
  found <- character(0)
  for (canon in names(MR_COLUMN_ALIASES)) {
    aliases <- .norm_name(MR_COLUMN_ALIASES[[canon]])
    hit <- which(norm_raw %in% aliases)
    if (length(hit)) {
      names(out)[hit[1]] <- canon
      found <- c(found, canon)
    }
  }
  missing <- setdiff(required, found)
  if (length(missing)) {
    stop(sprintf(
      "MS_MISSING_COLUMNS: instrument file is missing required column(s): %s. Accepted header spellings: %s",
      paste(missing, collapse = ", "),
      paste(sprintf("%s = {%s}", names(MR_COLUMN_ALIASES)[names(MR_COLUMN_ALIASES) %in% missing],
                    vapply(MR_COLUMN_ALIASES[missing], paste, character(1), collapse = "/")), collapse = "; ")),
      call. = FALSE)
  }
  if (!"snp" %in% names(out)) stop("MS_MISSING_COLUMNS: no SNP identifier column found.", call. = FALSE)
  out$snp <- as.character(out$snp)
  for (nc in c("eaf", "beta_exposure", "se_exposure", "pval_exposure",
               "beta_outcome", "se_outcome", "pval_outcome")) {
    if (nc %in% names(out)) out[[nc]] <- suppressWarnings(as.numeric(out[[nc]]))
  }
  out
}

# --------------------------------------------------------------- validation --

# validate_instruments(): hard checks that make downstream formulas
# meaningless if violated. Never silently drops a row -- an unusable row is
# reported by name in the error, matching this suite's "never silently
# discard a number the field expects" rule (the user fixes the file or
# explicitly removes the row themselves).
validate_instruments <- function(inst) {
  if (!nrow(inst)) stop("MS_EMPTY_DATA: instrument table has zero rows.", call. = FALSE)
  if (anyDuplicated(inst$snp)) {
    dup <- unique(inst$snp[duplicated(inst$snp)])
    stop(sprintf("MS_DUPLICATE_SNP: instrument(s) appear more than once: %s. One row per SNP is required (already harmonised/clumped input).",
                 paste(dup, collapse = ", ")), call. = FALSE)
  }
  bad_se <- inst$se_exposure <= 0 | inst$se_outcome <= 0 | is.na(inst$se_exposure) | is.na(inst$se_outcome)
  if (any(bad_se)) {
    stop(sprintf("MS_INVALID_INPUT: se_exposure/se_outcome must be positive and non-missing; violated for SNP(s): %s",
                 paste(inst$snp[bad_se], collapse = ", ")), call. = FALSE)
  }
  bad_bx <- is.na(inst$beta_exposure) | inst$beta_exposure == 0
  if (any(bad_bx)) {
    stop(sprintf("MS_INVALID_INPUT: beta_exposure must be non-zero and non-missing (it is the MR ratio denominator); violated for SNP(s): %s",
                 paste(inst$snp[bad_bx], collapse = ", ")), call. = FALSE)
  }
  bad_by <- is.na(inst$beta_outcome)
  if (any(bad_by)) {
    stop(sprintf("MS_INVALID_INPUT: beta_outcome must be non-missing (a routine GWAS-merge artefact, e.g. a SNP absent from the outcome GWAS); violated for SNP(s): %s. Drop these SNP(s) from the instrument file, or re-check the merge that produced it.",
                 paste(inst$snp[bad_by], collapse = ", ")), call. = FALSE)
  }
  if (nrow(inst) < 3) {
    warning(sprintf("MS_FEW_INSTRUMENTS: only %d instrument(s) supplied. MR-Egger needs >=3 to fit an intercept and slope with a positive residual df, and its result below is NA with a note when n<3.", nrow(inst)), call. = FALSE)
  }
  invisible(inst)
}

# ---------------------------------------------------------- F-statistics ----

# instrument_strength(): F-statistic ALWAYS computed here from
# beta_exposure/se_exposure, per SNP -- never merely transcribed from an
# input field (audit sec 2.1.2: the Python original read a user-supplied
# f_statistic field that defaulted to 0.0 when absent, and its own
# documented "Required Fields" table did not even list that field, so any
# user who supplied strong instruments in the documented format got every
# one of them misclassified as weak).
instrument_strength <- function(inst, threshold = 10) {
  f <- (inst$beta_exposure / inst$se_exposure)^2
  data.frame(snp = inst$snp, f_statistic = f, weak = f < threshold, stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------- IVW ----

# ivw_fit(): fixed-effect-weighted (weights = 1/se_outcome^2) regression of
# beta_outcome on beta_exposure through the origin, with a multiplicative
# random-effects dispersion floor (phi = max(1, Q/(n-1))) -- this is the
# formula the audit cross-validated against CRAN MendelianRandomization to 6
# decimal places (audit sec 2.1 preamble: the IVW weighted-regression closed
# form was confirmed to match CRAN MendelianRandomization digit-for-digit).
ivw_fit <- function(bx, by, sy) {
  n <- length(bx)
  w <- 1 / sy^2
  beta <- sum(w * bx * by) / sum(w * bx^2)
  resid <- by - beta * bx
  Q <- sum(w * resid^2)
  Q_df <- n - 1
  Q_p <- if (Q_df > 0) stats::pchisq(Q, df = Q_df, lower.tail = FALSE) else NA_real_
  I2 <- if (Q > 0) max(0, (Q - Q_df) / Q) * 100 else 0
  phi <- if (Q_df > 0) max(1, Q / Q_df) else 1
  se_fe <- sqrt(1 / sum(w * bx^2))
  se <- sqrt(phi / sum(w * bx^2))
  z <- beta / se
  p <- 2 * stats::pnorm(-abs(z))
  list(beta = beta, se = se, se_fixed_effect = se_fe, phi = phi,
       Q = Q, Q_df = Q_df, Q_p = Q_p, I2 = I2, p_value = p, n_snp = n)
}

# ------------------------------------------------------------- MR-Egger ----

# mr_egger_fit(): weighted-least-squares regression of beta_outcome on
# beta_exposure WITH an intercept, weights = 1/se_outcome^2, after applying
# the Bowden et al. (2015) sign-orientation step that InSIDE-assumption-based
# MR-Egger requires (every SNP's beta_exposure forced positive,
# beta_outcome's sign flipped along with it) -- omitting this step is exactly
# the audit sec 2.1.3 defect (SE understated ~2x, P off by ~40 orders of
# magnitude on the audit's own cross-check data, confirmed against CRAN
# MendelianRandomization::mr_egger()). A residual dispersion floor
# (phi = max(1, RSS/df)) is applied the same way as ivw_fit(), matching the
# audit's description of the reusable Python egger() function's
# "phi=max(1,.)" floor.
mr_egger_fit <- function(bx, by, sy) {
  n <- length(bx)
  if (n < 3) {
    return(list(beta = NA_real_, se = NA_real_, p_value = NA_real_,
                intercept = NA_real_, se_intercept = NA_real_, p_intercept = NA_real_,
                phi = NA_real_, df = NA_integer_, n_snp = n,
                note = "MR-Egger requires >=3 instruments to fit an intercept and slope with positive residual df; not computed."))
  }
  flip <- sign(bx)
  flip[flip == 0] <- 1
  bx_o <- abs(bx)
  by_o <- flip * by
  w <- 1 / sy^2

  sw <- sum(w); swx <- sum(w * bx_o); swy <- sum(w * by_o)
  swxx <- sum(w * bx_o^2); swxy <- sum(w * bx_o * by_o)
  denom <- sw * swxx - swx^2
  if (!is.finite(denom) || abs(denom) < .Machine$double.eps) {
    stop("MS_SINGULAR_FIT: MR-Egger's weighted design matrix is singular (near-zero spread in beta_exposure after sign orientation) -- cannot fit slope and intercept.", call. = FALSE)
  }
  slope <- (sw * swxy - swx * swy) / denom
  intercept <- (swy - slope * swx) / sw

  resid <- by_o - intercept - slope * bx_o
  df <- n - 2
  RSS <- sum(w * resid^2)
  phi <- max(1, RSS / df)

  # WLS covariance: phi * (X'WX)^-1, X = [1, bx_o]
  inv11 <- swxx / denom; inv22 <- sw / denom; inv12 <- -swx / denom
  se_intercept <- sqrt(phi * inv11)
  se_slope <- sqrt(phi * inv22)

  t_slope <- slope / se_slope
  t_int <- intercept / se_intercept
  p_slope <- 2 * stats::pt(-abs(t_slope), df = df)
  p_int <- 2 * stats::pt(-abs(t_int), df = df)

  list(beta = slope, se = se_slope, p_value = p_slope,
       intercept = intercept, se_intercept = se_intercept, p_intercept = p_int,
       phi = phi, df = df, n_snp = n, inference = "t", note = NA_character_)
}

# mr_ci_crit(): the critical value every CI built from a fit's (beta, se)
# pair must use, so that CI and P value always come from the SAME reference
# distribution (D-b1, research/p1-0927/VERIFIED_DISCREPANCIES_b.md: the
# MR-Egger CI used qnorm while its P used t(n-2), so near the boundary the CI
# could exclude the null while P > 0.05). MR-Egger is a weighted least-squares
# regression with an estimated intercept; its slope P is t(n-2) (this is what
# confint.lm() gives for the equivalent WLS fit and what CRAN
# MendelianRandomization::mr_egger(distribution = "t-dist") reports), so its CI
# uses qt(1 - alpha/2, n - 2). IVW (regression through the origin with a
# multiplicative dispersion floor; package default is normal) and the
# bootstrap-SE estimators keep the normal quantile.
mr_ci_crit <- function(f, alpha = 0.05) {
  if (identical(f$inference, "t") && !is.null(f$df) && is.finite(f$df) && f$df > 0) {
    stats::qt(1 - alpha / 2, df = f$df)
  } else {
    stats::qnorm(1 - alpha / 2)
  }
}

# --------------------------------------------------------- weighted median --

# .weighted_median_scalar(): Bowden et al. (2016)'s interpolated weighted
# median of the per-SNP Wald ratios -- the standard reference algorithm
# (order the ratios, walk the half-corrected cumulative weight, linearly
# interpolate the crossing of 0.5).
.weighted_median_scalar <- function(ratios, weights) {
  ord <- order(ratios)
  r <- ratios[ord]; w <- weights[ord] / sum(weights)
  cw <- cumsum(w) - 0.5 * w
  below <- suppressWarnings(max(which(cw < 0.5)))
  if (!is.finite(below) || below < 1) return(r[1])
  if (below >= length(r)) return(r[length(r)])
  r[below] + (r[below + 1] - r[below]) * (0.5 - cw[below]) / (cw[below + 1] - cw[below])
}

# weighted_median_fit(): point estimate from .weighted_median_scalar(); SE
# from a parametric bootstrap that perturbs BOTH beta_exposure (sd =
# se_exposure) and beta_outcome (sd = se_outcome) at every draw, not outcome
# only -- fixes audit sec 2.1.4 (Python original perturbed by_boot only,
# understating SE by ~7% on the audit's own cross-check data against CRAN
# MendelianRandomization::mr_median(weighting="weighted")). Weights are the
# standard IVW-style ratio weight w_i = (beta_exposure_i / se_outcome_i)^2,
# held fixed at their point-estimate value across bootstrap draws (Bowden
# 2016's own algorithm; only the ratio itself is redrawn each iteration).
weighted_median_fit <- function(bx, by, sx, sy, nboot = 1000, seed = NULL) {
  ratios <- by / bx
  w <- (bx / sy)^2
  beta <- .weighted_median_scalar(ratios, w)
  if (!is.null(seed)) set.seed(seed)
  n <- length(bx)
  boot <- numeric(nboot)
  for (i in seq_len(nboot)) {
    bx_b <- stats::rnorm(n, mean = bx, sd = sx)
    by_b <- stats::rnorm(n, mean = by, sd = sy)
    boot[i] <- .weighted_median_scalar(by_b / bx_b, w)
  }
  se <- stats::sd(boot)
  z <- beta / se
  p <- 2 * stats::pnorm(-abs(z))
  list(beta = beta, se = se, p_value = p, n_snp = n, nboot = nboot)
}

# ----------------------------------------------------------- weighted mode --

# .mode_kde_scalar(): weighted-KDE mode of the per-SNP Wald ratios using an
# ADAPTIVE bandwidth (Silverman's rule of thumb on the ratio distribution's
# own scale, times a user-settable phi multiplier) -- fixes audit sec 2.1.5
# (Python original: a hard-coded ABSOLUTE bandwidth of 0.5, which the audit's
# own stress test showed collapses the mode's outlier-robustness entirely at
# a common published effect-size scale: true 0.05 + 20% contamination at
# 0.30 gave a "robust" weighted-mode estimate of 0.0883, statistically
# indistinguishable from the outlier-contaminated IVW estimate of 0.0917,
# because the correct Silverman bandwidth on that data was ~0.00000, five
# hundred million times smaller than the hard-coded constant).
.mode_kde_scalar <- function(ratios, weights, phi = 1) {
  n <- length(ratios)
  s <- stats::sd(ratios)
  m <- stats::mad(ratios)
  spread <- if (is.finite(m) && m > 0) min(s, m) else s
  if (!is.finite(spread) || spread <= 0) spread <- max(abs(ratios)) * 1e-3 + 1e-8
  bw <- phi * 0.9 * spread * n^(-1 / 5)
  if (!is.finite(bw) || bw <= 0) bw <- 1e-6
  wn <- weights / sum(weights)
  grid <- seq(min(ratios) - 3 * bw, max(ratios) + 3 * bw, length.out = 512)
  dens <- vapply(grid, function(x) sum(wn * stats::dnorm((ratios - x) / bw)), numeric(1))
  list(mode = grid[which.max(dens)], bandwidth = bw)
}

# weighted_mode_fit(): point estimate from .mode_kde_scalar() (adaptive
# bandwidth, Hartwig et al. 2017), weights w_i = (beta_exposure_i /
# se_outcome_i)^2 = 1 / se_ratio_i^2 with the first-order ("simple") ratio SE
# se_ratio_i = se_outcome_i / |beta_exposure_i|.
#
# SE (D1 fix, research/p1-0927 audit): the earlier version drew
# beta_exposure* ~ N(bx, sx) and beta_outcome* ~ N(by, sy) and formed
# by*/bx*, so any draw of bx* near zero produced an enormous ratio, and
# sd() of the bootstrap distribution exploded (SE 10406.7, P 0.998 on the
# MendelianRandomization ldlc/chdlodds data where mr_mbe() gives SE 0.361).
# The reference algorithm (Hartwig, Davey Smith & Bowden 2017; TwoSampleMR
# mr_weighted_mode; MendelianRandomization::mr_mbe) instead draws each
# per-SNP Wald ratio directly, ratio_i* ~ N(ratio_i, se_ratio_i), recomputes
# the mode (bandwidth re-derived on the draw, weights held fixed), and takes
# SE = mad() of the bootstrap modes. This is exactly mr_mbe(weighting =
# "weighted", stderror = "simple"). Inference is normal (mr_mbe's default
# distribution = "normal"); `inference = "normal"` makes mr_ci_crit() build
# the CI from the same reference distribution as the P value.
weighted_mode_fit <- function(bx, by, sx, sy, phi = 1, nboot = 1000, seed = NULL) {
  ratios <- by / bx
  se_ratio <- sy / abs(bx)
  w <- 1 / se_ratio^2
  fit0 <- .mode_kde_scalar(ratios, w, phi = phi)
  if (!is.null(seed)) set.seed(seed)
  n <- length(bx)
  boot <- numeric(nboot)
  for (i in seq_len(nboot)) {
    ratio_b <- stats::rnorm(n, mean = ratios, sd = se_ratio)
    boot[i] <- .mode_kde_scalar(ratio_b, w, phi = phi)$mode
  }
  se <- stats::mad(boot)
  z <- fit0$mode / se
  p <- 2 * stats::pnorm(-abs(z))
  list(beta = fit0$mode, se = se, p_value = p, bandwidth = fit0$bandwidth, n_snp = n, nboot = nboot,
       inference = "normal", se_method = "mad_ratio_bootstrap")
}

# --------------------------------------------------------- leave-one-out ----

# leave_one_out(): re-fits IVW with each SNP removed in turn, for the
# standard MR leave-one-out diagnostic figure/table.
leave_one_out <- function(inst) {
  n <- nrow(inst)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    sub <- inst[-i, ]
    f <- ivw_fit(sub$beta_exposure, sub$beta_outcome, sub$se_outcome)
    out[[i]] <- data.frame(excluded_snp = inst$snp[i], estimate = f$beta,
                           se = f$se, p_value = f$p_value, n_snp = f$n_snp, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# ------------------------------------------------------------- Steiger ------

# steiger_directionality(): Fisher r-to-z test of whether the instruments
# explain more variance in the exposure than in the outcome (Hemani et al.
# 2017's directionality logic), computed from a real sample-size input --
# fixes audit sec 2.1.7 (the Python original's Steiger function had NO
# sample-size variable anywhere in its 672 lines; `grep -c
# "n_exposure|n_outcome|sample_size"` returned 0; its se_diff formula
# multiplied by an undocumented constant 0.01 with no derivation, and could
# not, by construction, implement the sample-size-dependent method it cited).
#
# Per-SNP variance explained is approximated from each arm's own F-statistic
# (r2_i = F_i / (F_i + n - 2), the standard relationship between a
# single-regressor F-statistic and its R2) rather than requiring an EAF
# column, so this only needs what every instrument file already has
# (beta/se on both arms) plus the two sample sizes -- summed across
# instruments under the standard MR precondition that instruments are
# LD-independent (clumped), the same precondition instrument SELECTION
# already assumes. This is NOT a byte-for-byte port of
# TwoSampleMR::mr_steiger()'s internals (which take r_exp/r_out directly,
# typically derived from EAF+sample size); it applies the same underlying
# Fisher r-to-z logic from the same cited paper to inputs this engine
# actually has. See references/troubleshooting.md for the exact caveat text.
#
# Returns computed = FALSE (not a fabricated result) when n_exposure/
# n_outcome are not both supplied.
steiger_directionality <- function(inst, n_exposure = NULL, n_outcome = NULL) {
  if (is.null(n_exposure) || is.null(n_outcome) || is.na(n_exposure) || is.na(n_outcome)) {
    return(list(computed = FALSE,
               reason = "n_exposure and/or n_outcome were not supplied (--n-exposure/--n-outcome); the Fisher r-to-z directionality test needs both GWAS sample sizes and is not estimable without them."))
  }
  f_exp <- (inst$beta_exposure / inst$se_exposure)^2
  f_out <- (inst$beta_outcome / inst$se_outcome)^2
  r2_exp_i <- f_exp / (f_exp + n_exposure - 2)
  r2_out_i <- f_out / (f_out + n_outcome - 2)
  R2_exp <- min(sum(r2_exp_i), 0.999)
  R2_out <- min(sum(r2_out_i), 0.999)
  r_exp <- sqrt(R2_exp); r_out <- sqrt(R2_out)
  if (n_exposure <= 3 || n_outcome <= 3) {
    return(list(computed = FALSE, reason = "n_exposure/n_outcome must exceed 3 for the Fisher r-to-z variance term (1/(n-3)) to be defined."))
  }
  z <- (atanh(r_exp) - atanh(r_out)) / sqrt(1 / (n_exposure - 3) + 1 / (n_outcome - 3))
  p <- 2 * stats::pnorm(-abs(z))
  list(computed = TRUE, r2_exposure = R2_exp, r2_outcome = R2_out,
       correct_direction = R2_exp > R2_out, z = z, p_value = p,
       n_exposure = n_exposure, n_outcome = n_outcome)
}

# ------------------------------------------------------- harmonization ------

# harmonize_two_arm_data(): joins a per-trait exposure GWAS extract and a
# per-trait outcome GWAS extract on SNP, aligns beta_outcome onto
# beta_exposure's effect allele, and flags/drops palindromic SNPs whose
# strand cannot be resolved from allele frequency alone. This is the
# "local-data mode" harmonization step described in this module's SKILL.md
# -- it does not query any online database (no OpenGWAS/IEU credential is
# needed or used); the input is two already-downloaded/extracted summary
# statistics files.
harmonize_two_arm_data <- function(exp_df, out_df, palindrome_eaf_margin = 0.08) {
  exp_df <- normalize_instrument_columns(exp_df, required = c("snp", "effect_allele", "other_allele", "beta_exposure", "se_exposure"))
  out_names <- names(out_df)
  # the outcome file uses the SAME generic aliases (beta/se/effect_allele/...)
  # as a single-trait extract; rename its beta/se columns to the *_outcome
  # canonical names after the normal alias pass picks up beta_exposure/
  # se_exposure from this file's own perspective.
  out_df2 <- normalize_instrument_columns(out_df, required = c("snp", "effect_allele", "other_allele", "beta_exposure", "se_exposure"))
  names(out_df2)[names(out_df2) == "beta_exposure"] <- "beta_outcome"
  names(out_df2)[names(out_df2) == "se_exposure"] <- "se_outcome"
  names(out_df2)[names(out_df2) == "pval_exposure"] <- "pval_outcome"
  names(out_df2)[names(out_df2) == "effect_allele"] <- "effect_allele_outcome"
  names(out_df2)[names(out_df2) == "other_allele"] <- "other_allele_outcome"
  if ("eaf" %in% names(out_df2)) names(out_df2)[names(out_df2) == "eaf"] <- "eaf_outcome"

  m <- merge(exp_df, out_df2, by = "snp", suffixes = c("", ""))
  if (!nrow(m)) stop("MS_EMPTY_DATA: no overlapping SNPs between exposure and outcome files after merging on 'snp'.", call. = FALSE)

  # merge(by = "snp") is an inner join: a SNP present in only one of the two
  # files is silently absent from `m` and, before this fix, appeared in
  # neither the kept instrument set NOR the dropped log -- SKILL.md's claim
  # that "every dropped SNP is accounted for by name and reason" was false
  # for exactly these rows. Log them explicitly with their own action label.
  exp_only <- setdiff(exp_df$snp, out_df2$snp)
  out_only <- setdiff(out_df2$snp, exp_df$snp)
  unmatched <- data.frame(
    snp = c(exp_only, out_only),
    harmonization_action = c(rep("no_outcome_match", length(exp_only)), rep("no_exposure_match", length(out_only))),
    stringsAsFactors = FALSE)

  comp <- c(A = "T", T = "A", C = "G", G = "C")
  is_palindromic <- toupper(m$effect_allele) == unname(comp[toupper(m$other_allele)])

  same <- toupper(m$effect_allele) == toupper(m$effect_allele_outcome) &
    toupper(m$other_allele) == toupper(m$other_allele_outcome)
  swapped <- toupper(m$effect_allele) == toupper(m$other_allele_outcome) &
    toupper(m$other_allele) == toupper(m$effect_allele_outcome)

  action <- ifelse(same, "aligned", ifelse(swapped, "flipped", "mismatched_alleles"))
  if (any(is_palindromic)) {
    # When eaf/eaf_outcome is absent from BOTH files entirely (no eaf-alias
    # column matched on either side -- e.g. after this fix, a file with only
    # a `maf` column), m$eaf/m$eaf_outcome are NULL, not an NA-filled
    # length-n vector. is.na(NULL) is logical(0), and `&`-ing a length-n
    # vector against a length-0 one yields length-0 (R's zero-length
    # recycling rule) -- every guarded assignment below then indexes with a
    # zero-length logical and becomes a silent no-op, so a palindromic SNP's
    # `action` is left at its initial "aligned"/"flipped" default from the
    # `same`/`swapped` comparison instead of ever being downgraded to
    # "palindromic_ambiguous". Filling NULL to a proper NA-of-length-n first
    # keeps `can_infer` a real length-n FALSE vector in that case, so the
    # "palindromic_ambiguous" branch actually fires as intended.
    if (is.null(m$eaf)) m$eaf <- rep(NA_real_, nrow(m))
    if (is.null(m$eaf_outcome)) m$eaf_outcome <- rep(NA_real_, nrow(m))
    can_infer <- is_palindromic & !is.na(m$eaf) & !is.na(m$eaf_outcome) &
      (abs(m$eaf - 0.5) > palindrome_eaf_margin) & (abs(m$eaf_outcome - 0.5) > palindrome_eaf_margin)
    strand_flip_needed <- is_palindromic & can_infer & (abs(m$eaf - m$eaf_outcome) > abs(m$eaf - (1 - m$eaf_outcome)))
    action[is_palindromic & can_infer & strand_flip_needed] <- "flipped"
    action[is_palindromic & can_infer & !strand_flip_needed] <- "aligned"
    action[is_palindromic & !can_infer] <- "palindromic_ambiguous"
  }

  m$beta_outcome_aligned <- ifelse(action == "flipped", -m$beta_outcome, m$beta_outcome)
  m$harmonization_action <- action

  dropped <- rbind(m[action %in% c("mismatched_alleles", "palindromic_ambiguous"), c("snp", "harmonization_action")],
                   unmatched)
  kept <- m[action %in% c("aligned", "flipped"), ]

  # Optional columns (eaf, pval_exposure, pval_outcome) may be entirely
  # absent from one or both input files -- `kept$col` is then NULL, which
  # data.frame() cannot recycle against the required (always-present)
  # columns above ("arguments imply differing number of rows"). Fill with
  # NA of the right length instead of assuming every optional field exists.
  .opt_col <- function(df, name, n) if (is.null(df[[name]])) rep(NA_real_, n) else df[[name]]
  n_kept_rows <- nrow(kept)
  out <- data.frame(
    snp = kept$snp, effect_allele = kept$effect_allele, other_allele = kept$other_allele,
    eaf = .opt_col(kept, "eaf", n_kept_rows), beta_exposure = kept$beta_exposure, se_exposure = kept$se_exposure,
    pval_exposure = .opt_col(kept, "pval_exposure", n_kept_rows), beta_outcome = kept$beta_outcome_aligned,
    se_outcome = kept$se_outcome, pval_outcome = .opt_col(kept, "pval_outcome", n_kept_rows),
    harmonization_action = kept$harmonization_action, stringsAsFactors = FALSE)
  list(instruments = out, dropped = dropped, n_input_exposure = nrow(exp_df),
       n_input_outcome = nrow(out_df), n_merged = nrow(m), n_kept = nrow(out))
}
