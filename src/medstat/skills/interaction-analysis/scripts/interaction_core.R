# interaction_core.R -- core statistical engine for interaction-analysis.
# ASCII only on purpose (Windows R under a GBK locale mangles UTF-8 source;
# see _shared/docs/CONVENTIONS.md rule 2).
#
# Implements research/phase2/P1-interaction-analysis.md: Knol & VanderWeele
# (2012)'s two-scale interaction report (RERI/AP/SI on the additive scale,
# ratio-of-ratios on the multiplicative scale), with the delta method
# (Hosmer & Lemeshow 1992) as the default CI, MOVER (Zou 2008) as an
# explicit sensitivity CI, an auto-recode-to-lowest-risk-reference step
# (Knol et al., Eur J Epidemiol 2011), and an SI computability gate.
#
# Deliberately does NOT call interactionR or epiR (see references/
# troubleshooting.md for the six/two landmines this sidesteps). Every
# coefficient is pulled by EXACT name match, never grep -- both exposures
# are enforced binary numeric 0/1 (never a factor with a level suffix), so
# a coefficient named e.g. "alc" can never collide with a covariate named
# "alcohol_freq" the way interactionR's unanchored grep(exposure_names=)
# does (P1 sec 3.7 landmine 2).
#
# This file assumes _shared/scripts/survey_design.R and effect_table.R have
# already been source()'d by the caller (run_interaction.R does this once,
# before sourcing this file).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

csv_list <- function(v) {
  if (is.null(v) || !nzchar(v)) return(character(0))
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}

.ic_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)

# =========================================================== 1. exposure ====

#' check_binary01(): verify a column is a clean two-level exposure and
#' return it recoded to numeric 0/1, with the original low/high labels kept
#' for provenance/Methods text. Multi-category exposures are refused with a
#' clear pointer (P1 sec 9's "multi-category extension" is documented as a
#' net-new capability this engine does not implement in v1 -- see
#' references/troubleshooting.md -- rather than silently collapsed or
#' mis-coded).
check_binary01 <- function(x, name) {
  xc <- x[!is.na(x)]
  u <- sort(unique(xc))
  if (length(u) != 2) {
    .ic_stop("MS_INVALID_PARAMETER", sprintf(
      "%s has %d distinct non-missing value(s) (%s); interaction-analysis requires a BINARY exposure (Knol & VanderWeele 2012's two-by-two/two-by-four framework). A multi-category exposure needs the Knol Appendix pairwise extension, not implemented in this engine version -- see references/troubleshooting.md for the manual pairwise-contrast workaround.",
      name, length(u), paste(utils::head(u, 6), collapse = ", ")))
  }
  lo <- u[1]; hi <- u[2]
  out <- ifelse(is.na(x), NA_real_, ifelse(x == hi, 1, 0))
  list(x01 = out, low_label = as.character(lo), high_label = as.character(hi),
       was_01_already = isTRUE(all.equal(sort(as.numeric(u)), c(0, 1))))
}

# ==================================================== 2. cell bookkeeping ===

#' Unweighted N with/without outcome in each of the 4 (a,b) cells, on
#' whatever rows are handed in (the caller passes the complete-case
#' analysis rows). Knol & VanderWeele 2012's step-1 "encouraged" cell counts
#' (P1 sec 1.1) -- computed from raw counts, which the module's footnote
#' MUST explicitly say do not recompute the model's adjusted OR (P1 sec 1.4
#' MUST rule 7: the paper's own Table 2 worked example shows the crude OR
#' from these same counts can even have the opposite SIGN from the adjusted
#' estimate).
four_cell_counts <- function(data, a, b, outcome_var) {
  av <- data[[a]]; bv <- data[[b]]; yv <- data[[outcome_var]]
  cells <- expand.grid(a_level = c(0, 1), b_level = c(0, 1))
  cells$n_with_outcome <- NA_integer_
  cells$n_without_outcome <- NA_integer_
  for (i in seq_len(nrow(cells))) {
    idx <- !is.na(av) & !is.na(bv) & !is.na(yv) & av == cells$a_level[i] & bv == cells$b_level[i]
    cells$n_with_outcome[i] <- sum(yv[idx] == 1, na.rm = TRUE)
    cells$n_without_outcome[i] <- sum(yv[idx] == 0, na.rm = TRUE)
  }
  cells$n_total <- cells$n_with_outcome + cells$n_without_outcome
  cells$crude_risk <- ifelse(cells$n_total > 0, cells$n_with_outcome / cells$n_total, NA_real_)
  cells
}

#' Weighted cell prevalence (svyby) -- optional, only meaningful under a
#' declared survey design; used for tables/cell_risks.csv, never for the
#' reference-cell decision (which is model-OR based, matching P1 sec 6.5
#' rule 1: "fit the model, THEN find the min-risk cell from OR10/OR01/OR11",
#' not from raw/weighted marginal risk, which can disagree with the
#' adjusted-model risk ordering once covariates are in the model).
weighted_cell_risk <- function(design, a, b, outcome_var) {
  grp <- ".ia_cellgrp"
  design$variables[[grp]] <- interaction(design$variables[[a]], design$variables[[b]], sep = "_", drop = TRUE)
  form <- stats::as.formula(paste0("~", outcome_var))
  tryCatch({
    sb <- survey::svyby(form, stats::as.formula(paste0("~", grp)), design, survey::svymean, na.rm = TRUE)
    # svyby()'s own column-naming convention for the SE is NOT uniform: with
    # exactly one dependent variable in `form` the column is literally "se"
    # (verified empirically); with two or more it is "se.<varname>" for
    # each. Caught by actually reading this function's own output during
    # this module's build (an earlier version hard-coded "se.<outcome_var>"
    # and silently produced a 4-row/0-row dimension mismatch, swallowed by
    # this function's own tryCatch into a quiet NULL -- no cell_risks.csv
    # was ever written for a survey-mode run, with no error anywhere).
    se_col <- if ("se" %in% names(sb)) "se" else paste0("se.", outcome_var)
    data.frame(cell = as.character(sb[[grp]]), weighted_risk = sb[[outcome_var]],
               se = sb[[se_col]], stringsAsFactors = FALSE)
  }, error = function(e) NULL)
}

# ============================================================ 3. fitting ====

#' Fit the single saturated-in-the-exposures model this whole module runs
#' off: outcome ~ a*b + covars. One model, refit only when (i) auto-recode
#' actually flips a/b, or (ii) the >20% prevalence RR-scale sensitivity
#' branch swaps the family -- never a second "dummy four-level factor"
#' refit for the Knol table (P1 sec 4's proven equivalence: the four-level
#' dummy coding and the product-term coding give numerically IDENTICAL
#' RERI/se under a saturated parameterisation, so fitting twice would only
#' risk two different model_spec_hash values for the same analysis).
fit_interaction_model <- function(mode, data_or_design, a, b, outcome_var, time_var, covars,
                                   outcome_type = "logistic", family_override = NULL) {
  rhs <- paste(c(sprintf("%s*%s", a, b), covars), collapse = " + ")
  if (mode == "survey") {
    des <- data_or_design
    old_lonely <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    if (identical(outcome_type, "cox")) {
      form <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, outcome_var, rhs))
      fit <- survey::svycoxph(form, design = des)
    } else {
      fam <- family_override %||% stats::quasibinomial()
      form <- stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs))
      fit <- survey::svyglm(form, design = des, family = fam)
    }
  } else {
    d <- data_or_design
    if (identical(outcome_type, "cox")) {
      form <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, outcome_var, rhs))
      fit <- survival::coxph(form, data = d, x = TRUE, y = TRUE)
    } else {
      fam <- family_override %||% stats::binomial()
      form <- stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs))
      fit <- stats::glm(form, data = d, family = fam)
    }
  }
  if (inherits(fit, "glm") && isFALSE(fit$converged)) {
    .ic_stop("MS_MODEL_DID_NOT_CONVERGE",
             "the interaction model failed to converge. Common causes: a sparse cell (see tables/knol_cells.csv), complete separation, or extreme covariate scaling.")
  }
  fit
}

# ================================================ 4. coefficient pull =======

#' Pull b1 (term `a`), b2 (term `b`), b3 (term `a:b`) and their 3x3
#' covariance submatrix by EXACT coefficient name -- never grep (P1 sec 3.7
#' landmine 2: interactionR's exposure_names= is an unanchored, case-
#' insensitive grep that silently matches the wrong covariate). Both
#' exposures are enforced binary-numeric-0/1 upstream (check_binary01()),
#' so R's model.matrix() always names these terms exactly `a`, `b`, `a:b`
#' -- never `aLevel`/`a:bLevel` the way a factor exposure would.
get_b123V <- function(fit, a, b) {
  bhat <- stats::coef(fit)
  V <- stats::vcov(fit)
  nm3 <- c(a, b, paste0(a, ":", b))
  miss <- setdiff(nm3, names(bhat))
  if (length(miss)) {
    .ic_stop("MS_INTERNAL", sprintf(
      "expected coefficient(s) %s not found in the fitted model (found: %s). This should be unreachable given check_binary01() -- please report as a bug.",
      paste(miss, collapse = ", "), paste(names(bhat), collapse = ", ")))
  }
  list(b1 = unname(bhat[nm3[1]]), b2 = unname(bhat[nm3[2]]), b3 = unname(bhat[nm3[3]]),
       V = V[nm3, nm3, drop = FALSE])
}

# ===================================================== 5. critical values ===

crit_value <- function(alpha, design_df = NA_real_) {
  if (is.finite(design_df) && design_df > 0) stats::qt(1 - alpha / 2, df = design_df) else stats::qnorm(1 - alpha / 2)
}

#' Two-sided P from a Wald z (non-survey) or Wald t with design df (survey).
#' MUST rule 5 (P1 sec 10): additive-scale P values, when computed at all,
#' are ALWAYS this two-sided formula -- never interactionR's one-sided
#' `1 - pnorm(est/se)` (P1 sec 3.7 landmine 1, which silently halves every
#' additive-scale P and can print p~1.00 on a row whose own CI excludes the
#' null).
two_sided_p <- function(est, se, design_df = NA_real_) {
  if (!is.finite(se) || se <= 0) return(NA_real_)
  z <- est / se
  if (is.finite(design_df) && design_df > 0) 2 * stats::pt(-abs(z), df = design_df) else 2 * stats::pnorm(-abs(z))
}

# ============================================ 6. additive-scale measures ====

#' Cell odds/hazard/rate ratios from the three coefficients -- pure algebra,
#' not a model refit.
cell_ratios <- function(b1, b2, b3) {
  list(OR10 = exp(b1), OR01 = exp(b2), OR11 = exp(b1 + b2 + b3))
}

#' find_min_cell(): which of the four cells {ref=1, a=OR10, b=OR01, ab=OR11}
#' has the lowest fitted risk. Ties resolve toward "ref" (already the
#' reference; nothing to recode).
find_min_cell <- function(OR10, OR01, OR11) {
  cells <- c(ref = 1, a = OR10, b = OR01, ab = OR11)
  names(cells)[which.min(cells)]
}

#' si_gate(): the SI computability check (Knol 2011; P1 sec 6.3's proof that
#' epiR and interactionR give two DIFFERENT wrong non-NA answers when this
#' is violated -- epiR returns a positive-looking S from a negative/negative
#' ratio, interactionR returns NaN with a swallowed warning). MUST rule 3
#' (P1 sec 10): violate this and SI is ALWAYS NA with a `notes` explanation,
#' never a number.
si_gate <- function(OR10, OR01, OR11) {
  denom <- (OR10 - 1) + (OR01 - 1)
  ok <- is.finite(OR11) && OR11 >= 1 && is.finite(denom) && denom > 0
  unstable <- is.finite(denom) && abs(denom) < 0.2
  list(ok = ok, denom = denom, unstable = unstable)
}

#' delta_measures(): Hosmer & Lemeshow (1992) delta-method SE for
#' RERI/AP/ln(SI), via msm::deltamethod (the one real reason to depend on
#' msm -- P1 sec 3.4's documented near-miss: a hand-written AP gradient with
#' the two main-effect partials swapped is wrong by only ~1%, invisible on
#' inspection, and interactionR itself avoids this by symbolic
#' differentiation). Falls back to the hand-derived, report-verified
#' gradient (P1 sec 3.4) if msm is genuinely unavailable and cannot be
#' installed.
delta_measures <- function(b1, b2, b3, V, alpha, design_df = NA_real_) {
  cr <- cell_ratios(b1, b2, b3)
  RERI <- cr$OR11 - cr$OR10 - cr$OR01 + 1
  AP <- RERI / cr$OR11
  gate <- si_gate(cr$OR10, cr$OR01, cr$OR11)
  crit <- crit_value(alpha, design_df)

  have_msm <- requireNamespace("msm", quietly = TRUE)
  if (!have_msm) {
    message("delta_measures: package 'msm' not found, installing from cloud.r-project.org ...")
    tryCatch(utils::install.packages("msm", repos = "https://cloud.r-project.org"), error = function(e) NULL)
    have_msm <- requireNamespace("msm", quietly = TRUE)
  }

  if (have_msm) {
    se_RERI <- msm::deltamethod(~ exp(x1 + x2 + x3) - exp(x1) - exp(x2) + 1, mean = c(b1, b2, b3), cov = V)
    se_AP <- msm::deltamethod(~ (exp(x1 + x2 + x3) - exp(x1) - exp(x2) + 1) / exp(x1 + x2 + x3), mean = c(b1, b2, b3), cov = V)
    se_lnSI <- if (gate$ok) msm::deltamethod(~ log(exp(x1 + x2 + x3) - 1) - log(exp(x1) + exp(x2) - 2), mean = c(b1, b2, b3), cov = V) else NA_real_
  } else {
    # Hand-derived gradient (P1 sec 3.4), verified against msm to 6 decimal
    # places on the OCdata fixture during this module's build -- kept ONLY
    # as a last-resort fallback when msm cannot be installed at all.
    gR <- c(cr$OR11 - cr$OR10, cr$OR11 - cr$OR01, cr$OR11)
    se_RERI <- sqrt(as.numeric(t(gR) %*% V %*% gR))
    gAP <- c(exp(-b1 - b3) - exp(-b1 - b2 - b3), exp(-b2 - b3) - exp(-b1 - b2 - b3),
             exp(-b2 - b3) + exp(-b1 - b3) - exp(-b1 - b2 - b3))
    se_AP <- sqrt(as.numeric(t(gAP) %*% V %*% gAP))
    if (gate$ok) {
      gS <- c(cr$OR11 / (cr$OR11 - 1) - cr$OR10 / gate$denom, cr$OR11 / (cr$OR11 - 1) - cr$OR01 / gate$denom, cr$OR11 / (cr$OR11 - 1))
      se_lnSI <- sqrt(as.numeric(t(gS) %*% V %*% gS))
    } else se_lnSI <- NA_real_
  }

  lnSI <- if (gate$ok) log(cr$OR11 - 1) - log(gate$denom) else NA_real_
  SI <- if (gate$ok) exp(lnSI) else NA_real_

  list(
    RERI = RERI, se_RERI = se_RERI, RERI_ci = c(RERI - crit * se_RERI, RERI + crit * se_RERI),
    RERI_p = two_sided_p(RERI, se_RERI, design_df),
    AP = AP, se_AP = se_AP, AP_ci = c(AP - crit * se_AP, AP + crit * se_AP),
    AP_p = two_sided_p(AP, se_AP, design_df),
    SI = SI, se_lnSI = se_lnSI,
    SI_ci = if (gate$ok) c(exp(lnSI - crit * se_lnSI), exp(lnSI + crit * se_lnSI)) else c(NA_real_, NA_real_),
    SI_p = if (gate$ok) two_sided_p(lnSI, se_lnSI, design_df) else NA_real_,
    si_gate = gate, cr = cr, method = "delta (Hosmer and Lemeshow 1992)"
  )
}

#' mover_reri(): Zou (2008)/Newcombe MOVER confidence limits for
#' RERI = OR11 - OR10 - OR01 + 1, recovered from each ratio's own Wald CI
#' plus the pairwise correlations implied by the coefficient covariance
#' matrix. Verified during this module's build to reproduce the OCdata
#' canonical example to 6 decimal places: (-11.429725, 21.872158) -- see
#' tests/run_smoke_test.R. AP and SI have NO separate MOVER formula in the
#' source literature (interactionR's own "mover" branch silently falls back
#' to the delta CI for SI, P1 sec 3.3); this function returns RERI's MOVER
#' CI only, and the caller is expected to keep delta's AP/SI CI alongside it
#' -- never fabricate a MOVER number for AP/SI.
mover_reri <- function(b1, b2, b3, V, alpha, design_df = NA_real_) {
  cr <- cell_ratios(b1, b2, b3)
  RERI <- cr$OR11 - cr$OR10 - cr$OR01 + 1
  crit <- crit_value(alpha, design_df)

  v1 <- V[1, 1]; v2 <- V[2, 2]; v3 <- V[3, 3]
  c12 <- V[1, 2]; c13 <- V[1, 3]; c23 <- V[2, 3]
  v123 <- v1 + v2 + v3 + 2 * (c12 + c13 + c23)  # Var(b1+b2+b3) = Var(log OR11)

  se_A <- sqrt(v123); se_B <- sqrt(v1); se_C <- sqrt(v2)
  A <- cr$OR11; B <- cr$OR10; C <- cr$OR01
  lA <- exp((b1 + b2 + b3) - crit * se_A); uA <- exp((b1 + b2 + b3) + crit * se_A)
  lB <- exp(b1 - crit * se_B); uB <- exp(b1 + crit * se_B)
  lC <- exp(b2 - crit * se_C); uC <- exp(b2 + crit * se_C)

  rho_AB <- (v1 + c12 + c13) / sqrt(v1 * v123)
  rho_AC <- (c12 + v2 + c23) / sqrt(v2 * v123)
  rho_BC <- c12 / sqrt(v1 * v2)

  Lterm <- sqrt((A - lA)^2 + (uB - B)^2 + (uC - C)^2
                - 2 * rho_AB * (A - lA) * (uB - B)
                - 2 * rho_AC * (A - lA) * (uC - C)
                + 2 * rho_BC * (uB - B) * (uC - C))
  Uterm <- sqrt((uA - A)^2 + (B - lB)^2 + (C - lC)^2
                - 2 * rho_AB * (uA - A) * (B - lB)
                - 2 * rho_AC * (uA - A) * (C - lC)
                + 2 * rho_BC * (B - lB) * (C - lC))
  list(RERI = RERI, ci = c(RERI - Lterm, RERI + Uterm), method = "MOVER (Zou 2008)")
}

#' boot_ap(): non-parametric case-resampling bootstrap CI for AP ONLY.
#' MUST-NEVER rule 6 (P1 sec 10): never use percentile bootstrap as the
#' default (or offered-at-all) CI for RERI or SI -- the OCdata fixture's own
#' RERI bootstrap upper bound reaches 5.3e6 and SI's bootstrap lower bound
#' goes negative (a value outside SI's (0, Inf) domain), both reproduced
#' during this module's research phase (P1 sec 3.4). AP is well-behaved
#' (bounded in [-1, 1] by construction) and is the only measure this
#' function will compute a bootstrap CI for; forced to a 90% (not 95%)
#' percentile interval and always flagged `unstable = TRUE` in the caller,
#' per the same section's finding that even AP's bootstrap distribution is
#' heavier-tailed than its delta-method counterpart.
boot_ap <- function(mode, data_or_design, a, b, outcome_var, covars, outcome_type = "logistic",
                     R = 1000, seed = 20250813) {
  if (!identical(mode, "plain")) {
    return(list(ok = FALSE, reason = "bootstrap CI is only implemented for a non-survey (unweighted) fit in this engine version; a design-based replicate-weight bootstrap is out of scope -- see references/troubleshooting.md."))
  }
  d <- data_or_design
  set.seed(seed)
  n <- nrow(d)
  ap_rep <- rep(NA_real_, R)
  for (r in seq_len(R)) {
    idx <- sample.int(n, n, replace = TRUE)
    fit_r <- tryCatch(fit_interaction_model("plain", d[idx, , drop = FALSE], a, b, outcome_var, NULL, covars, outcome_type = outcome_type),
                       error = function(e) NULL)
    if (is.null(fit_r)) next
    bb <- tryCatch(get_b123V(fit_r, a, b), error = function(e) NULL)
    if (is.null(bb)) next
    cr <- cell_ratios(bb$b1, bb$b2, bb$b3)
    ap_rep[r] <- (cr$OR11 - cr$OR10 - cr$OR01 + 1) / cr$OR11
  }
  ap_rep <- ap_rep[is.finite(ap_rep)]
  n_ok <- length(ap_rep)
  if (n_ok < R * 0.5) {
    return(list(ok = FALSE, reason = sprintf("only %d of %d bootstrap replicates converged; bootstrap CI not reported.", n_ok, R)))
  }
  qs <- stats::quantile(ap_rep, probs = c(0.05, 0.95), na.rm = TRUE)
  list(ok = TRUE, ci = unname(qs), n_ok = n_ok, R = R, method = "non-parametric case-resampling bootstrap, 90% percentile (forced; see MUST-NEVER rule 6)")
}

# ==================================================== 7. recode-to-lowest ===

#' Decide whether the doubly-unexposed cell is the lowest-risk cell and, if
#' not, which of a/b needs flipping. Pure decision -- does not touch data;
#' see recode_apply() for the actual flip.
recode_decision <- function(OR10, OR01, OR11) {
  mc <- find_min_cell(OR10, OR01, OR11)
  list(min_cell = mc, flip_a = mc %in% c("a", "ab"), flip_b = mc %in% c("b", "ab"), needed = mc != "ref")
}

#' Apply a decided flip to the 0/1 exposure columns (1 - x), returning a new
#' data.frame/design. Refit is the caller's responsibility (this keeps
#' "decide" and "act" separately testable, matching effect_table.R's
#' construction/validation split convention).
recode_apply <- function(mode, data_or_design, a, b, flip_a, flip_b) {
  if (!flip_a && !flip_b) return(data_or_design)
  if (mode == "survey") {
    des <- data_or_design
    if (flip_a) des$variables[[a]] <- 1 - des$variables[[a]]
    if (flip_b) des$variables[[b]] <- 1 - des$variables[[b]]
    des
  } else {
    d <- data_or_design
    if (flip_a) d[[a]] <- 1 - d[[a]]
    if (flip_b) d[[b]] <- 1 - d[[b]]
    d
  }
}

# ============================================== 8. multiplicative scale =====

#' Ratio-of-ratios (mult. interaction) is exactly exp(b3) -- OR11/(OR10*OR01)
#' collapses to exp(b1+b2+b3)/(exp(b1)*exp(b2)) = exp(b3) algebraically, so
#' no separate contrast/refit is needed; its Wald CI/P come straight off b3.
multiplicative_measures <- function(b3, se3, alpha, design_df = NA_real_) {
  crit <- crit_value(alpha, design_df)
  list(estimate = exp(b3), ci = c(exp(b3 - crit * se3), exp(b3 + crit * se3)),
       p_value = two_sided_p(b3, se3, design_df))
}

#' Multiplicative-interaction P value under a survey design: the SAME call
#' assoc-workflow uses for its own P-for-interaction (P0 sec 3.1's MUST
#' rule, restated as this module's MUST rule 11, P1 sec 10 / sec 7 B1) --
#' regTermTest(fit, ~a:b, method="Wald", df=degf(design)). Non-survey models
#' use the Wald z/t on b3 (multiplicative_measures()'s own p_value), which
#' is numerically the same test for a single-df interaction term (both
#' exposures are enforced binary, so a:b is always exactly 1 df here).
multiplicative_p_survey <- function(fit, a, b, design) {
  tt <- tryCatch(survey::regTermTest(fit, stats::as.formula(paste0("~", a, ":", b)),
                                      method = "Wald", df = survey::degf(design)),
                 error = function(e) NULL)
  if (is.null(tt)) return(list(p = NA_real_, df = NA_real_, method = "regTermTest(Wald, F, design df)"))
  list(p = as.numeric(tt$p[1]), df = tt$df %||% NA_real_, method = "regTermTest(Wald, F, design df)")
}

# ======================================= 9. prevalence / scale sensitivity ==

#' Weighted (or plain) outcome prevalence, feeding the >10%/>20% OR-vs-RR
#' warning tiers (P1 sec 5.4).
outcome_prevalence <- function(mode, data_or_design, outcome_var) {
  if (mode == "survey") {
    des <- data_or_design
    m <- tryCatch(survey::svymean(stats::as.formula(paste0("~", outcome_var)), des, na.rm = TRUE), error = function(e) NULL)
    if (is.null(m)) return(NA_real_)
    unname(stats::coef(m)[1])
  } else {
    mean(data_or_design[[outcome_var]], na.rm = TRUE)
  }
}

#' Refit on the RR (rate-ratio) scale for the >20%-prevalence sensitivity
#' table (P1 sec 5.4): quasipoisson under a survey design (already
#' design-robust), poisson + sandwich::vcovHC otherwise (log-binomial is
#' numerically identical when it converges but frequently does not at high
#' baseline risk -- P1 sec 5.4's own convergence-failure reproduction --
#' so quasipoisson/poisson is this engine's only automated RR path).
fit_rr_scale <- function(mode, data_or_design, a, b, outcome_var, covars) {
  if (mode == "survey") {
    fit <- fit_interaction_model("survey", data_or_design, a, b, outcome_var, NULL, covars,
                                  outcome_type = "logistic", family_override = stats::quasipoisson())
    bb <- get_b123V(fit, a, b)
    list(fit = fit, b123V = bb, robust = FALSE)
  } else {
    fit <- fit_interaction_model("plain", data_or_design, a, b, outcome_var, NULL, covars,
                                  outcome_type = "logistic", family_override = stats::poisson())
    bb <- get_b123V(fit, a, b)
    if (requireNamespace("sandwich", quietly = TRUE)) {
      Vr <- sandwich::vcovHC(fit, type = "HC0")
      nm3 <- c(a, b, paste0(a, ":", b))
      bb$V <- Vr[nm3, nm3, drop = FALSE]
    } else {
      message("fit_rr_scale: package 'sandwich' not found; using the model-based (non-robust) Poisson vcov instead of a sandwich estimator.")
    }
    list(fit = fit, b123V = bb, robust = requireNamespace("sandwich", quietly = TRUE))
  }
}

# ======================================================= 10. Knol table ====

#' build_knol_cells(): the 4-cell body of the Knol table -- N with/without
#' outcome (raw, unweighted; P1 sec 1.4 MUST rule 7) plus the fitted
#' OR(95% CI); P for that cell versus the single global reference.
build_knol_cells <- function(fourcell, b1, b2, b3, V, alpha, design_df, ratio_label = "OR") {
  cr <- cell_ratios(b1, b2, b3)
  crit <- crit_value(alpha, design_df)
  se1 <- sqrt(V[1, 1]); se2 <- sqrt(V[2, 2]); se123 <- sqrt(V[1, 1] + V[2, 2] + V[3, 3] + 2 * (V[1, 2] + V[1, 3] + V[2, 3]))
  rows <- data.frame(
    a_level = c(0, 1, 0, 1), b_level = c(0, 0, 1, 1),
    is_reference = c(TRUE, FALSE, FALSE, FALSE),
    estimate = c(1, cr$OR10, cr$OR01, cr$OR11),
    ci_low = c(NA_real_, exp(b1 - crit * se1), exp(b2 - crit * se2), exp((b1 + b2 + b3) - crit * se123)),
    ci_high = c(NA_real_, exp(b1 + crit * se1), exp(b2 + crit * se2), exp((b1 + b2 + b3) + crit * se123)),
    p_value = c(NA_real_, two_sided_p(b1, se1, design_df), two_sided_p(b2, se2, design_df), two_sided_p(b1 + b2 + b3, se123, design_df)),
    stringsAsFactors = FALSE)
  # merge() is a value-based join, not a positional bind -- it is safe
  # regardless of `rows`'/`fourcell`'s own row order because both are keyed
  # by the actual (a_level, b_level) values, never by position. Downstream
  # renderers must look cells up by a_level/b_level value (never by row
  # index) for the same reason; merge()'s own default sort (ascending on
  # a_level then b_level) is kept as-is since it is not load-bearing.
  merge(fourcell[, c("a_level", "b_level", "n_with_outcome", "n_without_outcome")], rows, by = c("a_level", "b_level"))
}

#' build_knol_strata(): the 4 within-strata contrasts Knol's Table 3 needs
#' for an INTERACTION write-up (step 2, P1 sec 1.2): a within strata of b
#' (at b=0 this is OR10 itself; at b=1 it is exp(b1+b3)), and b within
#' strata of a (at a=0 this is OR01; at a=1 it is exp(b2+b3)).
build_knol_strata <- function(b1, b2, b3, V, alpha, design_df) {
  crit <- crit_value(alpha, design_df)
  se1 <- sqrt(V[1, 1]); se2 <- sqrt(V[2, 2])
  se13 <- sqrt(V[1, 1] + V[3, 3] + 2 * V[1, 3])  # Var(b1+b3)
  se23 <- sqrt(V[2, 2] + V[3, 3] + 2 * V[2, 3])  # Var(b2+b3)
  data.frame(
    contrast = c("A within B=0 (i.e. OR10)", "A within B=1", "B within A=0 (i.e. OR01)", "B within A=1"),
    estimate = c(exp(b1), exp(b1 + b3), exp(b2), exp(b2 + b3)),
    ci_low = c(exp(b1 - crit * se1), exp((b1 + b3) - crit * se13), exp(b2 - crit * se2), exp((b2 + b3) - crit * se23)),
    ci_high = c(exp(b1 + crit * se1), exp((b1 + b3) + crit * se13), exp(b2 + crit * se2), exp((b2 + b3) + crit * se23)),
    p_value = c(two_sided_p(b1, se1, design_df), two_sided_p(b1 + b3, se13, design_df),
                two_sided_p(b2, se2, design_df), two_sided_p(b2 + b3, se23, design_df)),
    stringsAsFactors = FALSE)
}

# ============================================ 11b. sparse / separation gate =

#' sparse_or_separation_gate(): IA-13's numeric detector for a cell too thin,
#' or a fit too close to complete/quasi-complete separation, to trust a point
#' estimate from. A converged glm/coxph fit ($converged == TRUE) does NOT
#' rule this out -- a single near-empty cell can print an OR in the millions
#' with an infinite CI bound, which then propagates straight into RERI/AP
#' with no numeric warning anywhere upstream (reproduced during this
#' module's audit: OR11=1496931.28, CI (0.00, Inf), RERI=-2015353.03).
#'
#' Checked on:
#'   - the four RAW Knol cells' n_with_outcome/n_without_outcome (never the
#'     model-adjusted risk -- same rule as four_cell_counts());
#'   - every fitted CI bound this run actually produced (Knol cells,
#'     within-strata contrasts, the multiplicative ratio) for a non-finite
#'     endpoint;
#'   - every fitted ratio (OR10/OR01/OR11, the within-strata ratios, the
#'     multiplicative ratio) for a value more extreme than 1e3 either way
#'     (a ratio OR a reciprocal-OR blow-up are the same underlying failure).
#'
#' Returns list(triggered, reasons = character vector, one human-readable
#' reason per condition that actually fired; empty if not triggered).
sparse_or_separation_gate <- function(knol_cells, knol_strata, mult) {
  reasons <- character(0)

  thin <- knol_cells$n_with_outcome == 0 | knol_cells$n_without_outcome == 0 |
    (knol_cells$n_with_outcome + knol_cells$n_without_outcome) < 10
  if (any(thin)) {
    for (i in which(thin)) {
      reasons <- c(reasons, sprintf(
        "cell (a=%d, b=%d): %d with / %d without outcome (n=%d)",
        knol_cells$a_level[i], knol_cells$b_level[i],
        knol_cells$n_with_outcome[i], knol_cells$n_without_outcome[i],
        knol_cells$n_with_outcome[i] + knol_cells$n_without_outcome[i]))
    }
  }

  # The reference cell's own CI is ALWAYS NA by design (build_knol_cells()
  # sets it to 1.0 [Reference] with no CI) -- that is not a sparsity signal
  # and must be excluded here, or every run would trigger this rule.
  ref_ci_bounds <- c(knol_cells$ci_low[!knol_cells$is_reference], knol_cells$ci_high[!knol_cells$is_reference])
  ci_bounds <- c(ref_ci_bounds, knol_strata$ci_low, knol_strata$ci_high, mult$ci)
  if (any(!is.finite(ci_bounds))) {
    reasons <- c(reasons, "at least one confidence-interval bound is non-finite (0 or Inf)")
  }

  ratios <- c(knol_cells$estimate[!knol_cells$is_reference], knol_strata$estimate, mult$estimate)
  if (any(is.finite(ratios) & (ratios > 1e3 | ratios < 1e-3))) {
    reasons <- c(reasons, "at least one fitted ratio is more extreme than 1e3 (or its reciprocal 1e-3) -- a hallmark of complete/quasi-complete separation")
  }

  list(triggered = length(reasons) > 0, reasons = reasons)
}

# ============================================== 11. lightweight fingerprint =

#' Dependency-free FNV-1a fingerprint (same algorithm as assoc-workflow's
#' model_spec_hash(); not sourced from it so this module stays runnable
#' standalone -- see run_assoc.R's own comment for the same rationale on
#' parse_kv_list()). Used for provenance and IA-12's optional cross-module
#' comparison.
model_spec_hash <- function(exposure_a, exposure_b, outcome_var, covars, n_cc) {
  txt <- paste(c(exposure_a, exposure_b, outcome_var, sort(covars), as.character(n_cc)), collapse = "|")
  bytes <- as.integer(charToRaw(enc2utf8(txt)))
  MOD <- 2147483647
  h <- 84696351
  for (byte in bytes) {
    h <- bitwXor(as.integer(h), as.integer(byte))
    h <- (h * 16777619) %% MOD
  }
  sprintf("%08x", as.integer(h))
}
