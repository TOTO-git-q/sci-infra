# trend_core.R -- weighted trend tests, age standardization, and joinpoint
# segmentation for continuous cross-sectional survey data (NHANES-style).
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
# Loaded by run_trend.R; every function here is side-effect free except the
# plotters in trend_plot.R.
#
# Method basis: research/phase2/P0-trend-analysis.md (this skill's own scoping
# report). Section references below (S1, S2, S3...) point at that report.

suppressPackageStartupMessages({
  library(survey)
  library(segmented)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ===================================================== 0. shared-layer glue ===
# The engine never hand-rolls svydesign()/cycle merging -- it always goes
# through _shared/scripts/survey_design.R so the 2017-March 2020 hard stop and
# the merge-coefficient math live in exactly one place in the whole suite.
.load_shared_survey_design <- function(here) {
  p <- file.path(here, "..", "..", "_shared", "scripts", "survey_design.R")
  if (!file.exists(p)) {
    stop(sprintf("MS_MISSING_PACKAGE: shared survey_design.R not found at %s", p))
  }
  source(p)
}

# Guard the 2017-March 2020 rule even when the analysis has no --weights at
# all (an unweighted secondary series, or e-Stat/NHNS-style pre-aggregated
# input). nchs_cycle_span() is the shared, single-source-of-truth check;
# calling it here for its side effect (it stop()s on the forbidden split) is
# cheaper than duplicating the rule.
guard_cycle_codes <- function(codes) {
  codes <- unique(as.character(codes))
  codes <- codes[!is.na(codes) & nzchar(codes)]
  for (cd in codes) nchs_cycle_span(cd)
  invisible(TRUE)
}

# ============================================== 1. 2000 US standard population =
# 19 age groups, SEER stdpop.19ages.txt (code 203), cross-checked against NCHS
# Statistical Note 20 (Klein & Schoenborn, 2001) at 4 spot-check points -- see
# P0-trend-analysis.md S2.1. Hardcoded here (not re-parsed from the raw fixed
# width file) so the skill has no network/file dependency at run time.
STD_POP_2000_19 <- data.frame(
  label = c("<1", "1-4", "5-9", "10-14", "15-19", "20-24", "25-29", "30-34",
            "35-39", "40-44", "45-49", "50-54", "55-59", "60-64", "65-69",
            "70-74", "75-79", "80-84", "85+"),
  age_low  = c(0, 1, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85),
  age_high = c(1, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, Inf),
  pop = c(3794901, 15191619, 19919840, 20056779, 19819518, 18257225, 17722067,
          19511370, 22179956, 22479229, 19805793, 17224359, 13307234, 10654272,
          9409940, 8725574, 7414559, 4900234, 4259173),
  stringsAsFactors = FALSE
)
STD_POP_2000_19$weight <- STD_POP_2000_19$pop / sum(STD_POP_2000_19$pop)
STD_POP_SOURCE <- paste0(
  "2000 U.S. standard population, 19 age groups (SEER stdpop.19ages.txt, code 203; ",
  "cross-checked against Klein RJ, Schoenborn CA. Age Adjustment Using the 2000 ",
  "Projected U.S. Population. Healthy People 2010 Statistical Notes No. 20. ",
  "National Center for Health Statistics; 2001).")
# Short inline form for the figure legend/table footnotes, where the full
# citation has already appeared once in Methods.
STD_POP_SOURCE_SHORT <- "2000 U.S. standard population, 19 age groups"

# Assign each age value to one of the 19 standard groups (or a custom table
# with the same age_low/age_high/weight columns via std_pop=).
#
# BUGFIX (tests/audit-findings.md B1): the previous implementation called
# findInterval(..., all.inside = TRUE), which clamps the returned index to
# 1:(nrow(std_pop)-1) -- so index 19 ("85+", the open-ended top group) was
# mathematically unreachable and every respondent aged >=85 was silently
# folded into "80-84". all.inside = FALSE is the correct call here:
# findInterval() already returns nrow(std_pop) for x >= the last breakpoint
# (85), which is exactly the open top group; only x below the very first
# breakpoint (age_low[1] = 0, i.e. a negative age) needs the manual clamp
# to group 1 so those rows are not silently dropped (index 0) from the
# standardization sum.
assign_age_group <- function(age, std_pop = STD_POP_2000_19) {
  labs <- std_pop$label
  idx <- findInterval(age, std_pop$age_low, rightmost.closed = FALSE, all.inside = FALSE)
  idx[!is.na(idx) & idx == 0L] <- 1L
  factor(labs[idx], levels = labs)
}

# =========================================== 2. weighted trend test (S1) =====
# Three encodings of "cycle" answer three different questions (S1.1):
#   linear      -- svyglm(y ~ cycle_idx + covars), 1 df: is there a straight
#                  line trend, and what is its slope
#   poly        -- orthogonal-polynomial factor; .L term is the linear
#                  contrast (same substantive answer as the continuous coding,
#                  different scaling); higher-order terms flag curvature
#   omnibus     -- unordered factor(cycle) + regTermTest, k-1 df: is there ANY
#                  difference between cycles, without presupposing direction
#                  or shape (S1.2 shows a symmetric-U example where the linear
#                  term is null at P=0.85 but the omnibus test is P=1.6e-19)
#
# family is hardcoded (quasibinomial for binary, gaussian for continuous) per
# S1.3: under a design object, binomial() and quasibinomial() give identical
# point estimates and SEs (design-based variance dominates), quasibinomial
# only avoids a noisy non-integer-successes warning. Not exposed as an option
# so there is one fewer harmless-but-question-inviting knob.
weighted_trend_test <- function(design, outcome, cycle_var, cycle_levels_ordered,
                                covars = character(0), outcome_type = c("continuous", "binary"),
                                alpha = 0.05) {
  outcome_type <- match.arg(outcome_type)
  fam <- if (outcome_type == "binary") stats::quasibinomial() else stats::gaussian()
  vdf <- design$variables
  vdf[[cycle_var]] <- factor(as.character(vdf[[cycle_var]]), levels = cycle_levels_ordered)
  cycle_idx <- as.integer(vdf[[cycle_var]])
  idx_col <- ".ms_cycle_idx"
  vdf[[idx_col]] <- cycle_idx
  design$variables <- vdf

  rhs_covars <- if (length(covars)) paste(covars, collapse = " + ") else NULL

  old_lonely <- getOption("survey.lonely.psu")
  options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
  on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)

  # -- linear (continuous cycle index) --------------------------------------
  f_lin <- stats::as.formula(sprintf("%s ~ %s%s", outcome, idx_col,
                                     if (!is.null(rhs_covars)) paste0(" + ", rhs_covars) else ""))
  fit_lin <- survey::svyglm(f_lin, design = design, family = fam)
  cf <- summary(fit_lin)$coefficients
  # BUGFIX (fable audit T2b): the CI used qnorm while P (summary.svyglm) is a
  # t test on fit$df.residual, so "CI excludes 0" and "P < alpha" could
  # disagree. Both now come from t on the same residual df.
  lin_df <- fit_lin$df.residual
  lin <- list(estimate = unname(cf[idx_col, 1]), se = unname(cf[idx_col, 2]),
             p = unname(cf[idx_col, 4]), df = lin_df,
             ci = unname(cf[idx_col, 1] + c(-1, 1) * stats::qt(1 - alpha / 2, df = lin_df) * cf[idx_col, 2]))

  # -- orthogonal polynomial --------------------------------------------------
  k <- length(cycle_levels_ordered)
  vdf2 <- design$variables
  cyc_f <- factor(as.character(vdf2[[cycle_var]]), levels = cycle_levels_ordered)
  stats::contrasts(cyc_f) <- stats::contr.poly(k)
  poly_col <- ".ms_cycle_poly"
  vdf2[[poly_col]] <- cyc_f
  design_poly <- design
  design_poly$variables <- vdf2
  f_poly <- stats::as.formula(sprintf("%s ~ %s%s", outcome, poly_col,
                                      if (!is.null(rhs_covars)) paste0(" + ", rhs_covars) else ""))
  fit_poly <- survey::svyglm(f_poly, design = design_poly, family = fam)
  cf_poly <- summary(fit_poly)$coefficients
  lin_term <- grep(paste0("^", poly_col, "\\.L$"), rownames(cf_poly), value = TRUE)
  # BUGFIX (fable audit T2b): every svyglm coefficient row carries its own
  # t-based CI on fit_poly$df.residual, matching the summary.svyglm P value.
  poly_df <- fit_poly$df.residual
  poly_tcrit <- stats::qt(1 - alpha / 2, df = poly_df)
  poly_linear <- if (length(lin_term) == 1) {
    list(estimate = unname(cf_poly[lin_term, 1]), se = unname(cf_poly[lin_term, 2]),
        p = unname(cf_poly[lin_term, 4]), df = poly_df,
        ci = unname(cf_poly[lin_term, 1] + c(-1, 1) * poly_tcrit * cf_poly[lin_term, 2]))
  } else NULL
  # Quadratic (curvature) contrast: the polynomial decomposition's actual
  # deviation-from-a-straight-line signal (method-notes.md: "S1.1 treats the
  # quadratic term as the deviation-from-linearity signal"). Only exists
  # when k >= 3 cycles (contr.poly(k) has no .Q term for k < 3).
  quad_term <- grep(paste0("^", poly_col, "\\.Q$"), rownames(cf_poly), value = TRUE)
  poly_quad <- if (length(quad_term) == 1) {
    list(estimate = unname(cf_poly[quad_term, 1]), se = unname(cf_poly[quad_term, 2]),
        p = unname(cf_poly[quad_term, 4]), df = poly_df,
        ci = unname(cf_poly[quad_term, 1] + c(-1, 1) * poly_tcrit * cf_poly[quad_term, 2]))
  } else NULL
  poly_omnibus <- tryCatch({
    rt <- survey::regTermTest(fit_poly, stats::as.formula(paste0("~", poly_col)), method = "Wald")
    list(stat = unname(rt$Ftest), df = unname(rt$df), ddf = unname(rt$ddf), p = as.numeric(rt$p))
  }, error = function(e) list(stat = NA_real_, df = NA_real_, ddf = NA_real_, p = NA_real_))

  # -- unordered factor omnibus ("any difference at all") -------------------
  fac_col <- ".ms_cycle_factor"
  vdf3 <- design$variables
  vdf3[[fac_col]] <- factor(as.character(vdf3[[cycle_var]]), levels = cycle_levels_ordered)
  design_fac <- design
  design_fac$variables <- vdf3
  f_fac <- stats::as.formula(sprintf("%s ~ %s%s", outcome, fac_col,
                                     if (!is.null(rhs_covars)) paste0(" + ", rhs_covars) else ""))
  fit_fac <- survey::svyglm(f_fac, design = design_fac, family = fam)
  omni <- tryCatch({
    rt <- survey::regTermTest(fit_fac, stats::as.formula(paste0("~", fac_col)), method = "Wald")
    list(stat = unname(rt$Ftest), df = unname(rt$df), ddf = unname(rt$ddf), p = as.numeric(rt$p))
  }, error = function(e) list(stat = NA_real_, df = NA_real_, ddf = NA_real_, p = NA_real_))

  # S1.2: linear P >= alpha but omnibus P < alpha means a real, non-monotonic
  # pattern is being hidden by the single-slope summary. Surface it as a flag
  # rather than a computed sentence; trend_report.R turns it into prose.
  discordant <- is.finite(lin$p) && is.finite(omni$p) && lin$p >= alpha && omni$p < alpha

  list(model = if (outcome_type == "binary") "quasibinomial" else "gaussian",
      k = k, cycle_levels = cycle_levels_ordered,
      linear = lin, poly_linear = poly_linear, poly_quad = poly_quad, poly_omnibus = poly_omnibus,
      omnibus = omni, discordant = discordant, alpha = alpha)
}

# ========================================== 3a. per-cycle crude estimate =====
# BUGFIX (fable audit T2a): per-cycle crude CIs were est +/- qnorm * se for
# both outcome types. For a binary (prevalence) outcome the CI is now the
# Korn-Graubard interval (svyciprop(method = "beta"), as required by the NCHS
# Data Presentation Standards for Proportions); for a continuous outcome it is
# est +/- qt(1 - alpha/2, degf(design)) * se (design degrees of freedom).
# Shared by age_standardize_cycle() and run_trend.R's crude-only fallbacks so
# every crude series in every product comes from one formula.
crude_cycle_estimate <- function(design, outcome, outcome_type = c("continuous", "binary"),
                                 alpha = 0.05) {
  outcome_type <- match.arg(outcome_type)
  form <- stats::as.formula(paste0("~", outcome))
  if (outcome_type == "binary") {
    cr <- survey::svyciprop(form, design, method = "beta", level = 1 - alpha, na.rm = TRUE)
    ci <- as.numeric(stats::confint(cr))
    list(estimate = as.numeric(cr), se = as.numeric(survey::SE(cr)), ci = ci,
         ci_method = "Korn-Graubard (svyciprop beta)")
  } else {
    cr <- survey::svymean(form, design, na.rm = TRUE)
    est <- as.numeric(cr); se <- as.numeric(survey::SE(cr))
    df <- survey::degf(design)
    tcrit <- if (is.finite(df) && df >= 1) stats::qt(1 - alpha / 2, df = df) else NA_real_
    list(estimate = est, se = se, ci = est + c(-1, 1) * tcrit * se,
         ci_method = "t on design df")
  }
}

# =============================================== 3. age standardization (S2) =
# Direct method: standardized rate = sum_a(observed rate_a * std pop_a) / sum(std pop).
# Variance (S2.2): standard-population weights treated as known constants, and
# the sampling variance of the vector of age-group estimates is propagated in
# full:
#   Var(standardized) = w' V w,  V = design-based covariance of the age-group
#                                    estimates (svyby(..., covmat = TRUE))
# BUGFIX (fable audit T1): this previously used sum_a w_a^2 * Var(rate_a),
# i.e. only the diagonal of V. Under a complex design the age-group estimates
# share PSUs and are correlated, so dropping the off-diagonal terms is wrong
# (audit example: SE 0.01014 vs 0.01376). The full-covariance form is what
# survey::svystandardize() and SUDAAN's DIRECT standardization compute; the
# earlier comment claiming the diagonal form was "the same convention NCHS
# uses" was incorrect and has been removed. Treating the standard-population
# weights as fixed constants is still the conventional assumption.
# The standardized CI is Wald on the t scale with degf(design) df (there is
# no Korn-Graubard analogue for a weighted sum of domain proportions).
age_standardize_cycle <- function(design, outcome, age_var, outcome_type = c("continuous", "binary"),
                                  alpha = 0.05, std_pop = STD_POP_2000_19) {
  outcome_type <- match.arg(outcome_type)
  vdf <- design$variables
  ag_col <- ".ms_age_group"
  vdf[[ag_col]] <- assign_age_group(vdf[[age_var]], std_pop)
  design$variables <- vdf

  present_levels <- levels(vdf[[ag_col]])[levels(vdf[[ag_col]]) %in% unique(as.character(vdf[[ag_col]][!is.na(vdf[[ag_col]])]))]
  if (!length(present_levels)) stop("MS_EMPTY_DATA: no rows with a non-missing age group for standardization.")
  sp <- std_pop[std_pop$label %in% present_levels, , drop = FALSE]
  renormalized <- !setequal(std_pop$label, present_levels)
  sp$weight_used <- sp$weight / sum(sp$weight)

  form <- stats::as.formula(paste0("~", outcome))
  by_form <- stats::as.formula(paste0("~", ag_col))

  old_lonely <- getOption("survey.lonely.psu")
  options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
  on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)

  # BUGFIX (tests/audit-findings.md B5): subset(design, get(ag_col) %in% ...)
  # is NSE evaluated against design$variables first -- if the user's data
  # happens to contain a column literally named "ag_col" it silently
  # shadows this function's own local variable. Compute the keep vector
  # with `[[` (never NSE) against user data, then index the design
  # directly; survey::[.survey.design2 is equivalent to subset() here (both
  # return a modified copy, not a fresh construction) but carries no
  # column-name collision risk.
  keep <- vdf[[ag_col]] %in% sp$label
  sub <- design[keep, ]
  # BUGFIX (fable audit T1): svymean for BOTH outcome types (for a 0/1
  # outcome the mean is the proportion; svyciprop cannot return a covariance
  # matrix) with covmat = TRUE so the cross-group covariance is available.
  by_tab <- tryCatch(
    survey::svyby(form, by_form, sub, survey::svymean, covmat = TRUE,
                  na.rm = TRUE, drop.empty.groups = TRUE),
    error = function(e) NULL)
  if (is.null(by_tab)) stop("MS_MODEL_FAILED: age-group svyby() failed (too few PSUs per group?).")

  V <- stats::vcov(by_tab)
  grp <- as.character(by_tab[[ag_col]])
  # vcov() row names are the group labels in by_tab row order; align by name.
  if (is.null(rownames(V)) || !setequal(rownames(V), grp)) {
    stop("MS_MODEL_FAILED: age-group covariance matrix labels do not match the svyby() groups.")
  }
  rates <- stats::setNames(as.numeric(stats::coef(by_tab)), rownames(V))[grp]
  ses   <- stats::setNames(sqrt(diag(V)), rownames(V))[grp]

  w <- stats::setNames(sp$weight_used, sp$label)
  common <- grp[grp %in% names(w)]
  w_c <- as.numeric(w[common])
  std_est <- sum(rates[common] * w_c)
  std_var <- as.numeric(t(w_c) %*% V[common, common, drop = FALSE] %*% w_c)
  std_se  <- sqrt(std_var)
  std_df <- survey::degf(sub)
  std_tcrit <- if (is.finite(std_df) && std_df >= 1) stats::qt(1 - alpha / 2, df = std_df) else NA_real_

  crude <- tryCatch(crude_cycle_estimate(sub, outcome, outcome_type = outcome_type, alpha = alpha),
                    error = function(e) list(estimate = NA_real_, se = NA_real_, ci = c(NA_real_, NA_real_)))

  list(
    n_groups_used = length(common), groups_used = common, renormalized = renormalized,
    per_group = data.frame(age_group = names(rates), rate = as.numeric(rates), se = as.numeric(ses),
                           std_weight = as.numeric(w[names(rates)]), row.names = NULL),
    crude = list(estimate = crude$estimate, se = crude$se, ci = crude$ci),
    standardized = list(estimate = std_est, se = std_se, df = std_df,
                        ci = std_est + c(-1, 1) * std_tcrit * std_se))
}

# Runs age_standardize_cycle() once per cycle and returns a tidy table.
age_standardize_table <- function(design, outcome, age_var, cycle_var, cycle_levels_ordered,
                                  cycle_years, outcome_type = c("continuous", "binary"),
                                  alpha = 0.05, std_pop = STD_POP_2000_19) {
  outcome_type <- match.arg(outcome_type)
  rows <- lapply(seq_along(cycle_levels_ordered), function(i) {
    cyc <- cycle_levels_ordered[i]
    # BUGFIX (tests/audit-findings.md B5): see age_standardize_cycle() above
    # for why get(cycle_var) == cyc is never safe against user data (a
    # column literally named "cycle_var" or, e.g., "cyc" would shadow the
    # loop variable and silently return the pooled estimate for every
    # cycle). Index with an explicitly-computed logical vector instead.
    keep <- design$variables[[cycle_var]] == cyc
    sub <- design[keep, ]
    r <- age_standardize_cycle(sub, outcome, age_var, outcome_type = outcome_type, alpha = alpha, std_pop = std_pop)
    data.frame(cycle = cyc, year_mid = cycle_years[[cyc]],
              n_unweighted = sum(keep),
              crude_est = r$crude$estimate, crude_se = r$crude$se,
              crude_lo = r$crude$ci[1], crude_hi = r$crude$ci[2],
              std_est = r$standardized$estimate, std_se = r$standardized$se,
              std_lo = r$standardized$ci[1], std_hi = r$standardized$ci[2],
              n_age_groups_used = r$n_groups_used, renormalized = r$renormalized,
              stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$year_mid), ]
  rownames(out) <- NULL
  out
}

# ==================================================== 4. joinpoint (S3) =====
# Operates on the per-cycle summary series (age-standardized or crude point
# estimate + SE), not on individual-level microdata -- this mirrors how the
# NCI Joinpoint software itself is normally driven (annual rate + SE as
# input) and sidesteps the fact that no weighted/design-based extension of
# segmented regression exists (S3 found no such method in segmented 2.2.1).
# The regression is inverse-variance weighted (1/se_log^2) on the log scale
# when values are positive (percent-change / APC interpretation); falls back
# to the raw scale with a warning when any estimate is <= 0.
#
# Guardrails encoded here (S7 pitfall list):
#   #1 -- refuse a breakpoint count whose segments would have < 2 residual
#         degrees of freedom (segmented() will fit it silently and hand back
#         a point estimate with a NaN CI otherwise -- S3.2's 4-point example).
#   #6 -- selgmented(type="score"/"davies") is not used for Kmax>2 (it errors
#         or silently returns NA psi -- S3.2); default is always type="bic".
run_joinpoint <- function(year_mid, estimate, se, kmax = NULL, alpha = 0.05, min_periods = 4) {
  ord <- order(year_mid)
  yr <- year_mid[ord]; y <- estimate[ord]; s <- se[ord]
  n <- length(yr)

  if (n < min_periods) {
    return(list(applicable = FALSE, kmax_used = NA_integer_,
               reason = sprintf("only %d periods (< %d): joinpoint segmentation is not attempted; reporting the linear trend only, per S3.2/S7 pitfall #1.", n, min_periods)))
  }

  use_log <- all(is.finite(y)) && all(y > 0)
  if (!use_log) {
    # SKILL.md / method-notes.md promise a warning on this fallback (M8);
    # trend_core.R previously had the comment but never actually called
    # warning().
    warning(paste0(
      "MS_JOINPOINT_RAW_SCALE: at least one cycle-level estimate is non-positive, so joinpoint ",
      "regression falls back to the raw scale instead of the log/percent-change scale. Segment ",
      "slopes and the AAPC are then in the outcome's own units per year, NOT a percent change -- ",
      "see the 'scale' field on the returned object and do not label them with a percent sign."),
      call. = FALSE)
  }
  yt <- if (use_log) log(y) else y
  # delta method: Var(log y) ~= Var(y) / y^2
  st <- if (use_log) s / y else s
  w <- 1 / pmax(st^2, .Machine$double.eps)

  kmax_feasible <- max(0L, floor((n - 4) / 2))
  kmax_use <- as.integer(min(kmax %||% kmax_feasible, kmax_feasible))

  fit0 <- stats::lm(yt ~ yr, weights = w)
  lin_only <- list(
    slope = unname(stats::coef(fit0)["yr"]),
    se    = unname(summary(fit0)$coefficients["yr", 2]),
    p     = unname(summary(fit0)$coefficients["yr", 4]))

  if (kmax_use < 1) {
    return(list(applicable = TRUE, n_breaks = 0L, use_log = use_log, kmax_used = kmax_use,
               reason = sprintf("%d periods support at most 0 joinpoints under the >=2-residual-df-per-segment rule; reporting the linear trend only.", n),
               segments = NULL, breakpoints = NULL, aapc_clegg = NULL, aapc_muggeo = NULL,
               fit = fit0, linear_only = lin_only, year_range = range(yr)))
  }

  # BUGFIX (tests/audit-findings.md M2): track *why* the loop below ends
  # with k_used %in% c(NA, 0) so joinpoint.reason can distinguish "BIC
  # legitimately picked a straight line" (not a failure) from "a breakpoint
  # was tried but its CI was NaN" (S3.2's failure mode) from an outright
  # fitting error -- the previous single fixed message misreported the
  # first case as the second (a false Methods statement, pasted verbatim
  # into the draft; see troubleshooting.md's promise that these are
  # distinguished).
  k_used <- NA_integer_; fit2 <- NULL; sel <- NULL; zero_reason <- NULL
  for (k_try in kmax_use:0) {
    if (k_try == 0) { k_used <- 0L; zero_reason <- zero_reason %||% "kmax_exhausted"; break }
    sel_try <- tryCatch(
      segmented::selgmented(fit0, seg.Z = ~yr, type = "bic", Kmax = k_try, msg = FALSE),
      error = function(e) NULL)
    if (is.null(sel_try)) { zero_reason <- zero_reason %||% "selgmented_failed"; next }
    k_sel <- if (is.null(sel_try$psi)) 0L else nrow(sel_try$psi)
    if (k_sel == 0L) { k_used <- 0L; zero_reason <- "bic_selected_zero"; break }
    fit_try <- tryCatch(segmented::segmented(fit0, seg.Z = ~yr, npsi = k_sel), error = function(e) NULL)
    if (is.null(fit_try)) { zero_reason <- zero_reason %||% "segmented_fit_failed"; next }
    ci_try <- tryCatch(stats::confint(fit_try, level = 1 - alpha), error = function(e) NULL)
    if (!is.null(ci_try) && all(is.finite(as.matrix(ci_try)))) { k_used <- k_sel; fit2 <- fit_try; sel <- sel_try; break }
    # confint is NaN (S3.2 pitfall #1/#6): back off to fewer breakpoints
    # rather than publish an unbounded cut-point.
    zero_reason <- "confint_not_estimable"
  }
  if (is.na(k_used) || k_used == 0L) {
    reason_txt <- switch(zero_reason %||% "unknown",
      bic_selected_zero = "BIC selected 0 breakpoints (a straight-line fit was preferred to any segmented alternative); reporting the linear trend only.",
      confint_not_estimable = "a breakpoint was fit at every candidate count tried, but its confidence interval was not estimable (NaN); reporting the linear trend only.",
      selgmented_failed = "breakpoint selection (selgmented) failed to run at every candidate breakpoint count tried; reporting the linear trend only.",
      segmented_fit_failed = "the segmented refit failed at every candidate breakpoint count tried; reporting the linear trend only.",
      kmax_exhausted = "no breakpoint could be selected within the allowed maximum; reporting the linear trend only.",
      "no breakpoint could be fit; reporting the linear trend only.")
    return(list(applicable = TRUE, n_breaks = 0L, use_log = use_log, kmax_used = kmax_use,
               reason = reason_txt,
               segments = NULL, breakpoints = NULL, aapc_clegg = NULL, aapc_muggeo = NULL,
               fit = fit0, linear_only = lin_only, year_range = range(yr)))
  }

  sl <- segmented::slope(fit2)$yr
  z <- stats::qnorm(1 - alpha / 2)
  # BUGFIX (tests/audit-findings.md M1): the segment CI previously used a
  # normal (z) critical value while its own p_value column used a t
  # distribution on fit2's residual df -- with the 4-8 residual df typical
  # of a 10-14-cycle series the two diverge enough that "CI excludes 0" and
  # "P < 0.05" disagree in ~12% of segments. Both must come from the same
  # reference distribution; the segment-level fit has a genuine, known
  # residual df (unlike the AAPC below, which combines multiple segments'
  # variances and has no single df to attach a t quantile to -- qnorm
  # there matches the documented Clegg convention and is left as is).
  tcrit <- stats::qt(1 - alpha / 2, df = fit2$df.residual)
  seg_bounds <- c(min(yr), sort(fit2$psi[, "Est."]), max(yr))
  seg_len <- diff(seg_bounds)
  segments <- data.frame(
    segment = seq_len(nrow(sl)),
    year_start = round(seg_bounds[-length(seg_bounds)], 1),
    year_end   = round(seg_bounds[-1], 1),
    slope = sl[, "Est."], slope_se = sl[, "St.Err."],
    apc = (exp(sl[, "Est."]) - 1) * 100,
    apc_lo = (exp(sl[, "Est."] - tcrit * sl[, "St.Err."]) - 1) * 100,
    apc_hi = (exp(sl[, "Est."] + tcrit * sl[, "St.Err."]) - 1) * 100,
    p_value = 2 * stats::pt(-abs(sl[, "t value"]), df = fit2$df.residual),
    row.names = NULL)
  if (!use_log) {
    segments$apc <- sl[, "Est."]; segments$apc_lo <- sl[, "Est."] - tcrit * sl[, "St.Err."]
    segments$apc_hi <- sl[, "Est."] + tcrit * sl[, "St.Err."]
  }
  # apc/apc_lo/apc_hi are a genuine percent change only on the log-scale
  # path; on the raw-scale fallback (use_log = FALSE) they are the
  # outcome's own units per year, not percent (S7/M8) -- disclose that in
  # the table itself rather than only in a code comment, since a bare
  # column named "apc" otherwise implies percent unconditionally.
  segments$scale <- if (use_log) "log_pct_per_year" else "raw_units_per_year"

  bp_ci <- tryCatch(stats::confint(fit2, level = 1 - alpha), error = function(e) NULL)
  breakpoints <- data.frame(
    breakpoint = seq_len(nrow(fit2$psi)),
    year = fit2$psi[, "Est."],
    ci_low  = if (!is.null(bp_ci)) bp_ci[, 2] else NA_real_,
    ci_high = if (!is.null(bp_ci)) bp_ci[, 3] else NA_real_,
    row.names = NULL)

  # AAPC, two variance formulas side by side (S3.3 -- always show both,
  # never silently pick one; a 2.2x CI-width gap between them is expected,
  # documented, and not a bug in either).
  # BUGFIX (tests/audit-findings.md B8): segmented:::aapc() returns 3
  # elements (Est., CI.l, CI.u) when exp.it = TRUE but 4 (Est., St.Err,
  # CI.l, CI.u) when exp.it = FALSE -- positional indexing a[1]/a[2]/a[3]
  # therefore silently read the standard error as the CI lower bound and
  # the true lower bound as the upper bound on the raw-scale (use_log =
  # FALSE) path, putting the point estimate outside its own reported
  # interval. Index by name instead (the "CI(<level>%).l"/".u" names
  # depend on conf.level, hence the pattern match rather than an exact
  # string) so this is correct regardless of exp.it or --alpha.
  aapc_muggeo <- tryCatch({
    a <- segmented::aapc(fit2, parm = "yr", exp.it = use_log, conf.level = 1 - alpha)
    nm <- names(a)
    est_i <- which(nm == "Est.")
    lo_i  <- grep("^CI.*\\.l$", nm)
    hi_i  <- grep("^CI.*\\.u$", nm)
    if (length(est_i) != 1 || length(lo_i) != 1 || length(hi_i) != 1) {
      stop("unexpected segmented::aapc() output shape/names")
    }
    list(estimate = if (use_log) unname(a[est_i]) * 100 else unname(a[est_i]),
        ci_low  = if (use_log) unname(a[lo_i]) * 100 else unname(a[lo_i]),
        ci_high = if (use_log) unname(a[hi_i]) * 100 else unname(a[hi_i]),
        note = "segmented::aapc() joint delta method (Muggeo 2010, PMID 20680988): incorporates breakpoint-location uncertainty and its covariance with the segment slopes.")
  }, error = function(e) NULL)

  w_seg <- seg_len / sum(seg_len)
  aapc_log <- sum(w_seg * sl[, "Est."])
  aapc_var <- sum((w_seg^2) * (sl[, "St.Err."]^2))
  aapc_se  <- sqrt(aapc_var)
  aapc_clegg <- if (use_log) {
    list(estimate = (exp(aapc_log) - 1) * 100,
        ci_low  = (exp(aapc_log - z * aapc_se) - 1) * 100,
        ci_high = (exp(aapc_log + z * aapc_se) - 1) * 100,
        note = "Clegg et al. 2009 (PMID 19856324) delta method: treats breakpoint locations as fixed, weights each segment's slope variance by squared segment-length share.")
  } else {
    list(estimate = aapc_log, ci_low = aapc_log - z * aapc_se, ci_high = aapc_log + z * aapc_se,
        note = "Clegg et al. 2009 (PMID 19856324) delta method: treats breakpoint locations as fixed, weights each segment's slope variance by squared segment-length share.")
  }

  list(applicable = TRUE, n_breaks = k_used, use_log = use_log, kmax_used = kmax_use,
      reason = NULL, segments = segments, breakpoints = breakpoints,
      aapc_clegg = aapc_clegg, aapc_muggeo = aapc_muggeo,
      fit = fit2, linear_only = lin_only, year_range = range(yr))
}
