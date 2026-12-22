# ps_qc.R -- the PS-01..PS-11 + PS-LONELY guardrail engine from
# research/phase2/P2-propensity-score.md sec 14.3/14.4. ASCII only (see
# _shared/docs/CONVENTIONS.md rule 2).
#
# Several PS-xx rules from the source report are HARD STOPS raised earlier
# in ps_core.R/run_ps.R (mediator/confounder overlap, the caliper-scale
# assertion, the overlap exact-balance assertion, non-convergence) -- by
# the time run_qc() below executes, those have either already halted the
# run or already passed, so this file reports them as non-triggered
# confirmation rows rather than re-deriving them. The rows that CAN
# meaningfully trigger here are the ones that depend on comparing several
# already-computed numbers (overlap coverage tier, balance tier per method,
# the PS-09 SE cross-check, estimand/method pairing, lonely-PSU re-audit).
#
# run_qc(ctx) -> a data.frame, one row per PS rule, with columns:
#   id, severity ("high"/"medium"/"low"), triggered (logical),
#   blocking (logical -- withholds draft/methods+results unless --force),
#   message.
#
# Unlike assoc-workflow's assoc_qc.R (which derives `blocking` from a
# static id whitelist), several rules here are BLOCKING ONLY UNDER A
# CONDITION (e.g. PS-06 blocks only when the poor-overlap method is also
# the declared primary estimand's method) -- so `blocking` is computed
# per-row by the caller of .ps_row(), not looked up from a fixed set.

.ps_row <- function(id, severity, triggered, blocking, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
            blocking = isTRUE(triggered) && isTRUE(blocking), message = message,
            stringsAsFactors = FALSE)
}

#' ctx fields (all optional unless noted):
#'   estimand ("ATT"/"ATE"/"ATO"), role ("primary"/"sensitivity")  -- required upstream
#'   methods                 character vector of methods actually run
#'   exposure_only_dropped   character vector of exposure_only covariates that were excluded
#'   overlap_tier, overlap_message   from overlap_diagnostics()
#'   effective_caliper       numeric, only if psm run
#'   ow_worst_relative_diff  numeric, only if overlap weighting run (PS-05)
#'   kappa, standardized, cont_vars_standardized   from fit_ps_model()
#'   s_weights_range         numeric(2) or NULL, from fit_ps_model()
#'   ps09                    data.frame(method, se, se_ref, ratio) -- one row per method
#'   balance_verdicts        named list of list(tier, max_smd), names = method labels
#'   primary_method          character(1), which method's row is being treated as primary
#'   n_by_method             named integer vector, n_unweighted per method (for PS-METHODN)
#'   lonely_psu_count        integer or NULL (only when matching was run under a complex survey design)
#'   exposure_was_continuous logical
#'   outcome_type             "cox"|"logistic"|"linear"|"poisson"
#'   n_dropped, n_total, missing_by_var   complete-case restriction bookkeeping, from prep_ps_data() (PS-MISS)
#'   level1, level0, n_treated, n_control, treated_level_explicit   which value was coerced to "treated" (PS-TRTLVL)
#'   unweighted_smd_ref       named numeric vector (method -> max|SMD|), PS-weight-only reference under a survey design (PS-SVY-SMD)
run_qc <- function(ctx) {
  rows <- list()

  # PS-01: exposure_only covariates dropped by default -----------------------
  eo <- ctx$exposure_only_dropped %||% character(0)
  rows$PS01 <- .ps_row("PS-01", "medium", length(eo) > 0, FALSE, if (length(eo))
    sprintf("Covariate(s) declared exposure_only (%s) were excluded from the PS model by default (Brookhart 2006, PMID 16624967: variables related to exposure but not outcome only increase variance). Override with --keep-exposure-only if this was not intended.",
           paste(eo, collapse = ", ")) else "No exposure_only covariates were declared.")

  # PS-MISS: complete-case restriction, made visible instead of console-only --
  n_dropped <- ctx$n_dropped %||% 0L
  n_total <- ctx$n_total %||% NA_integer_
  pct_dropped <- if (!is.na(n_total) && n_total > 0) 100 * n_dropped / n_total else NA_real_
  miss_vars <- ctx$missing_by_var %||% character(0)
  rows$PSMISS <- .ps_row("PS-MISS", if (isTRUE(pct_dropped > 10)) "medium" else "low",
    n_dropped > 0, FALSE, if (n_dropped > 0)
      sprintf("Complete-case restriction dropped %d of %d participants (%.1f%%) for missingness on treatment/outcome/PS-model covariate(s)%s (STROBE item 13). See draft Methods for the reader-facing sentence; consider the missing-data module for a multiple-imputation sensitivity analysis when this exceeds ~10%%.",
             n_dropped, n_total %||% NA_integer_, pct_dropped %||% NA_real_,
             if (length(miss_vars)) sprintf(" (%s)", paste(sprintf("%s: %d missing", names(miss_vars), miss_vars), collapse = ", ")) else "")
    else "No missing data on the treatment/outcome/PS-model covariates -- the complete-case set equals the input data.")

  # PS-02: caliper scale (informational -- MS_INVALID_CALIPER would already have stopped the run) --
  rows$PS02 <- if ("psm" %in% (ctx$methods %||% character(0))) {
    .ps_row("PS-02", "low", FALSE, FALSE, sprintf(
      "Matching used distance='glm', link='linear.logit' (logit(PS) scale) with std.caliper=TRUE; effective caliper = %.5f (0.2 x SD(logit PS), verified at runtime).",
      ctx$effective_caliper %||% NA_real_))
  } else .ps_row("PS-02", "low", FALSE, FALSE, "Matching was not requested.")

  # PS-03: cobalt convention (structural guarantee) ---------------------------
  rows$PS03 <- .ps_row("PS-03", "low", FALSE, FALSE,
    "Balance was computed with cobalt::bal.tab(binary='std', s.d.denom='pooled') -- never cobalt's default (binary='raw', s.d.denom='treated'), which the source report shows can move a single covariate's reported balance by up to 2.6x (P2-propensity-score.md sec 4.2).")

  # PS-04: no P-values in the post-adjustment balance table -------------------
  rows$PS04 <- .ps_row("PS-04", "low", FALSE, FALSE,
    "tables/balance.csv (post-match/post-weight) reports SMD, variance ratio and KS only -- no P values (Austin 2009, PMID 19757444: balance P values conflate sample size with imbalance). The pre-adjustment baseline table (if produced via baseline-table) may still carry P values, per observational-study convention.")

  # PS-05: overlap-weighting exact balance (informational; a failure is a hard stop upstream) --
  if ("overlap" %in% (ctx$methods %||% character(0))) {
    rows$PS05 <- .ps_row("PS-05", "low", FALSE, FALSE, sprintf(
      "Overlap weighting's exact-balance property held: worst covariate-SD-relative weighted-mean difference = %.3g (threshold 1e-6).",
      ctx$ow_worst_relative_diff %||% NA_real_))
  }

  # PS-06: overlap / positivity tier -------------------------------------------
  tier <- ctx$overlap_tier %||% "normal"
  ate_relies_on_iptw <- identical(ctx$estimand, "ATE") && identical(ctx$role, "primary") && ("iptw" %in% (ctx$methods %||% character(0)))
  rows$PS06 <- .ps_row("PS-06", if (tier == "high") "high" else if (tier == "warn") "medium" else "low",
                       tier != "normal", tier == "high" && ate_relies_on_iptw,
                       ctx$overlap_message %||% "")

  # PS-07: marginal Cox (never strata(subclass) by default) -------------------
  if (identical(ctx$outcome_type, "cox")) {
    rows$PS07 <- .ps_row("PS-07", "low", FALSE, FALSE,
      "The matched Cox model reports the marginal hazard ratio (coxph(..., cluster=subclass, robust=TRUE)), consistent with the ATT interpretation of matching -- never the conditional (within-pair, strata(subclass)) hazard ratio by default (P2-propensity-score.md sec 6.3: the two differ by 21.5% on the reference dataset and are different estimands, not a style choice).")
  }

  # PS-08: PSweight closed-form variance never used ----------------------------
  rows$PS08 <- .ps_row("PS-08", "low", FALSE, FALSE,
    "Variance was computed via sandwich::vcovCL (matched) or sandwich::vcovHC/survey::svyglm (weighted); this engine never calls PSweight's closed-form sandwich variance, which the source report found silently collapses (SE understated by ~5x10^4) on covariate matrices with a large condition number (P2-propensity-score.md sec 7.2).")

  # PS-09: universal SE cross-check vs lm/glm+HC0 -------------------------------
  ps09 <- ctx$ps09
  if (is.data.frame(ps09) && nrow(ps09)) {
    for (i in seq_len(nrow(ps09))) {
      r <- ps09[i, ]
      bad <- is.na(r$ratio) || r$ratio < 0.2 || r$ratio > 5
      rows[[sprintf("PS09_%s", r$method)]] <- .ps_row(sprintf("PS-09 (%s)", r$method), "high", bad, bad,
        sprintf("%s: SE = %.4g, HC0 reference SE = %.4g, ratio = %.3g (%s).",
               r$method, r$se, r$se_ref, r$ratio,
               if (bad) "flag: outside the expected [0.2, 5] range" else "within the expected [0.2, 5] range"))
    }
  }

  # PS-10: sampling-weight normalisation + PS convergence -----------------------
  if (!is.null(ctx$s_weights_range)) {
    rows$PS10 <- .ps_row("PS-10", "low", FALSE, FALSE, sprintf(
      "Sampling weight normalised to mean 1 before entering the PS model (raw range %.4g-%.4g); glm()$converged == TRUE.",
      ctx$s_weights_range[1], ctx$s_weights_range[2]))
  }

  # PS-11: design-matrix conditioning ---------------------------------------------
  rows$PS11 <- .ps_row("PS-11", "medium", isTRUE(ctx$standardized), FALSE, if (isTRUE(ctx$standardized))
    sprintf("kappa(model.matrix(PS formula)) = %.1f (> 1000); continuous covariate(s) %s were z-standardised for PS estimation/matching/weighting (does not change the fitted PS -- P2-propensity-score.md sec 7.2 verified this to full floating-point precision). Recorded in provenance/.",
           ctx$kappa %||% NA_real_, paste(ctx$cont_vars_standardized %||% character(0), collapse = ", ")) else
    sprintf("kappa(model.matrix(PS formula)) = %.1f (<= 1000); no standardisation needed.", ctx$kappa %||% NA_real_))

  # PS-TRTLVL: which level was coerced to "treated" ----------------------------
  if (!is.null(ctx$level1)) {
    n_t <- ctx$n_treated %||% NA_integer_; n_c <- ctx$n_control %||% NA_integer_
    larger_treated <- isTRUE(!is.na(n_t) && !is.na(n_c) && n_t > n_c)
    rows$PSTRTLVL <- .ps_row("PS-TRTLVL", "medium", larger_treated, FALSE, sprintf(
      "Treated level = '%s' (n=%s), control level = '%s' (n=%s), chosen %s.%s",
      ctx$level1, format(n_t), ctx$level0, format(n_c),
      if (isTRUE(ctx$treated_level_explicit)) "explicitly via --treated-level" else "by default (sort(unique(x))[2] -- pass --treated-level to pin it explicitly)",
      if (larger_treated) " The 'treated' arm is LARGER than the control arm -- verify this matches the intended exposure direction, especially when --treated-level was not given (the default rule is alphabetical/sort order, not a clinical judgement)." else ""))
  }

  # PS-SVY-SMD: under a declared survey design, record the PS-weight-only ------
  # (non-survey-weighted) SMD reference alongside the survey-weighted balance
  # table (spec sec 8.2: the two are different estimands and both must be
  # recoverable, not just the survey-weighted one that lands in the table).
  svy_smd <- ctx$unweighted_smd_ref
  if (is.numeric(svy_smd) && length(svy_smd)) {
    rows$PSSVYSMD <- .ps_row("PS-SVY-SMD", "low", FALSE, FALSE, sprintf(
      "Under the declared complex survey design, tables/*_balance.md reports SURVEY-WEIGHTED standardised mean differences (propensity-score weight combined with the sampling weight). For reference, the propensity-score-weight-ONLY (non-survey-weighted) max|SMD| per method is: %s.",
      paste(sprintf("%s=%.3g", names(svy_smd), svy_smd), collapse = ", ")))
  }

  # PS-BAL-<method>: per-method balance verdict -----------------------------------
  bv <- ctx$balance_verdicts %||% list()
  for (m in names(bv)) {
    tr <- bv[[m]]$tier
    trig <- tr %in% c("warn", "high")
    rows[[sprintf("PSBAL_%s", m)]] <- .ps_row(sprintf("PS-BAL (%s)", m),
      if (tr == "high") "high" else "medium", trig, tr == "high",
      sprintf("%s: max|SMD| (excluding the PS itself) = %.3g. %s", m, bv[[m]]$max_smd,
             switch(tr, pass = "Balanced (<0.1).", warn = "Acceptable but not well-balanced (0.1-0.25) -- must be named in Limitations.",
                    high = "Poorly balanced (>0.25) -- excluded from primary-analysis eligibility by default (override with --force).",
                    "balance could not be summarised.")))
  }

  # PS-PAIR: declared estimand vs the method actually treated as primary -------
  legal <- list(ATT = c("psm", "iptw"), ATE = c("iptw"), ATO = c("overlap"))
  pm <- ctx$primary_method
  if (!is.null(ctx$estimand)) {
    if (is.null(pm)) {
      # No requested --methods token targets the declared estimand at all
      # (e.g. --estimand ATE --methods psm): primary_method resolves to NULL
      # upstream and this row must not be silently skipped -- that is the
      # exact scenario spec sec 1.3/SKILL.md Step 1 promises PS-PAIR blocks
      # on (M2 in the acceptance report: it was the one configuration in
      # which the rule was silently absent).
      rows$PSPAIR <- .ps_row("PS-PAIR", "high", TRUE, TRUE, sprintf(
        "Declared estimand '%s' has no requested method (--methods %s) that targets it (legal pairs: ATT->matching/IPTW-ATT, ATE->IPTW-ATE, ATO->overlap weighting; P2-propensity-score.md sec 1.3). No row of tables/*_effects_by_method.csv can answer the declared estimand as the primary analysis.",
        ctx$estimand, paste(ctx$methods %||% character(0), collapse = ", ")))
    } else {
      method_key <- switch(pm, "PSM" = "psm", "IPTW" = "iptw", "Overlap weighting" = "overlap", tolower(pm))
      ok <- method_key %in% (legal[[ctx$estimand]] %||% character(0))
      rows$PSPAIR <- .ps_row("PS-PAIR", "high", !ok, !ok, if (!ok)
        sprintf("Declared estimand '%s' is not the natural target of the primary-analysis method '%s' (legal pairs: ATT->matching/IPTW-ATT, ATE->IPTW-ATE, ATO->overlap weighting; P2-propensity-score.md sec 1.3). Re-check which row of effects_by_method.csv answers the stated research question.",
               ctx$estimand, pm) else
        sprintf("Declared estimand '%s' matches the primary-analysis method '%s'.", ctx$estimand, pm))
    }
  }

  # PS-METHODN: methods target different N by design, not by error -------------
  nbm <- ctx$n_by_method
  if (!is.null(nbm) && length(unique(nbm)) > 1) {
    rows$PSMETHODN <- .ps_row("PS-METHODN", "low", TRUE, FALSE, sprintf(
      "Unweighted N differs across methods by construction (%s) -- matching drops unmatched rows, weighting keeps all rows. This is the definitional feature of comparing different target populations (P2-propensity-score.md sec 1.2), not a data-processing inconsistency; forest.R's own MS_NOTE about differing panel N (written for Model 1/2/3 comparisons, P0-assoc-workflow.md sec 1.2) does not apply here -- see this module's references/troubleshooting.md.",
      paste(sprintf("%s=%d", names(nbm), nbm), collapse = ", ")))
  }

  # PS-LONELY: matching re-audited under a complex survey design ---------------
  if (!is.null(ctx$lonely_psu_count)) {
    trig <- ctx$lonely_psu_count > 0
    rows$PSLONELY <- .ps_row("PS-LONELY", "high", trig, trig, if (trig)
      sprintf("Matching under a complex survey design produced %d lonely-PSU stratum/strata (a stratum left with only one non-zero-weight PSU). Matching does not preserve the sampling design the way weighting does (P2-propensity-score.md sec 8.3) -- a lonely-PSU sensitivity table is required before this matched analysis can be reported as-is (survey-design module's audit_design()).",
             ctx$lonely_psu_count) else
      "Matching under the complex survey design produced no lonely PSUs (audit_design() re-run on the matched subset).")
  }

  # PS-CONT: user-flagged continuous-exposure dichotomisation -------------------
  if (isTRUE(ctx$exposure_was_continuous)) {
    rows$PSCONT <- .ps_row("PS-CONT", "medium", TRUE, FALSE,
      "The treatment variable was declared as dichotomised from a continuous exposure. Propensity-score methods are a binary-exposure technique; consider rcs-analysis for the dose-response shape instead of a bare binary cut (P2-propensity-score.md sec 12.3).")
  }

  do.call(rbind, rows)
}

qc_blocks_draft <- function(checks, force = FALSE) {
  any(checks$triggered & checks$blocking) && !isTRUE(force)
}

render_qc_md <- function(checks, force = FALSE) {
  n_trig <- sum(checks$triggered)
  n_block <- sum(checks$triggered & checks$blocking)
  lines <- c("# QC guardrail report (PS-01 .. PS-LONELY)", "",
            sprintf("%d/%d rule(s) triggered; %d blocking.", n_trig, nrow(checks), n_block), "")
  if (n_block > 0) {
    lines <- c(lines, if (isTRUE(force))
      "The following high-severity rule(s) triggered but the draft was produced anyway because --force was given. This override is recorded in provenance/."
    else
      "The following high-severity rule(s) triggered. draft/methods.md and draft/results.md were WITHHELD. Address the finding(s) below, or re-run with --force to proceed anyway (the override is recorded in provenance/).",
      "")
  }
  for (sev in c("high", "medium", "low")) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", tools::toTitleCase(sev)), "")
    for (i in seq_len(nrow(sub))) {
      r <- sub[i, ]
      flag <- if (r$triggered && r$blocking) "[BLOCKING]" else if (r$triggered) "[triggered]" else "[ok]"
      lines <- c(lines, sprintf("- **%s** %s %s", r$id, flag, r$message))
    }
    lines <- c(lines, "")
  }
  lines
}
