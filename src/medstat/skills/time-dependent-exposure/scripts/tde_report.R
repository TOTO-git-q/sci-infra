# tde_report.R -- the verbatim English reporting templates of
# research/phase3/P3-time-dependent-exposure.md section 9, plus the table
# shells of section 9.9 and the figure legends of section 9.8.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2). Non-ASCII
# characters that MUST reach the rendered document (the en-dash confidence
# interval separator required by MUST-20) are written as \u escapes so the
# source bytes stay ASCII while the output stays correct.
#
# House rulings taken where the spec left a choice (each marked RULING):
#   RULING-8  MUST-20 requires "one en-dash CI separator per document".
#             _shared/scripts/report_engine.R::fmt_ci() switches between a
#             hyphen and the word "to" depending on sign, so it cannot deliver
#             one separator per document. This module therefore uses its own
#             tde_ci(), which always emits the en dash, and keeps using
#             report_engine.R's fmt_p()/ucfirst()/oxford()/software_statement()
#             for everything else.
#   RULING-9  Every placeholder is filled from the stored results object, never
#             from a rounded string parsed back out of prose (spec sec 10).
#   RULING-12 The confidence level printed in prose, tables, figures and
#             legends is derived from --alpha through tde_ci_label(); the
#             string "95% CI" is never hard-coded anywhere in this module.

TDE_EN_DASH <- "\u2013"

# --alpha governs the interval, so it must also govern the label. "95% CI" was
# printed over 99% intervals before this existed (gate blocker 1).
tde_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  s <- formatC(v, format = "f", digits = 4)
  s <- sub("0+$", "", s)
  sub("\\.$", "", s)
}

tde_ci_label <- function(alpha) sprintf("%s%% CI", tde_ci_pct(alpha))

# All three formatters are vectorised: the same helper renders one number in a
# sentence and a whole column in a Markdown table, so a value can never be
# rounded one way in prose and another way in the table.
# RULING-11: MUST-20's "one en-dash CI separator per document" is honoured
# literally -- the en dash is the only separator this module ever emits. When a
# bound is negative the dash is padded with spaces so "-0.11 - 2.12" cannot be
# misread as a single negative number; the separating CHARACTER is unchanged.
tde_ci <- function(lo, hi, digits = 2) {
  vapply(seq_along(lo), function(i) {
    if (!is.finite(lo[i]) || !is.finite(hi[i])) return("not estimable")
    sep <- if (lo[i] < 0 || hi[i] < 0) paste0(" ", TDE_EN_DASH, " ") else TDE_EN_DASH
    sprintf("%.*f%s%.*f", digits, lo[i], sep, digits, hi[i])
  }, character(1))
}

tde_num <- function(x, digits = 2) {
  vapply(seq_along(x), function(i)
    if (!is.finite(x[i])) "not estimable" else sprintf("%.*f", digits, x[i]), character(1))
}

# MUST-21: never print "P = 0.000", "P = <0.001" or "P = 1.000".
# fmt_p() already handles the low end; the high end is this module's own rule.
tde_p <- function(p) {
  vapply(seq_along(p), function(i) {
    if (!is.finite(p[i])) return("P not estimable")
    if (p[i] > 0.99) return("P > 0.99")
    fmt_p(p[i], style = "full", prefix = "P", eps = 0.001)
  }, character(1))
}

# oxford() joins with commas, which is ambiguous when a label itself contains a
# comma ("Age at admission, years"). Switch the separator to a semicolon in that
# case so the reader can still see where one label ends and the next begins.
#' "1 patient" / "3 patients": never the machine-looking "patient(s)".
tde_plural <- function(n, singular, plural = paste0(singular, "s")) {
  sprintf("%d %s", n, if (n == 1) singular else plural)
}

tde_join <- function(v) {
  if (!length(v)) return("no additional covariates")
  if (!any(grepl(",", v, fixed = TRUE))) return(oxford(v))
  if (length(v) == 1) return(v)
  if (length(v) == 2) return(paste(v, collapse = "; and "))
  paste0(paste(utils::head(v, -1), collapse = "; "), "; and ", v[length(v)])
}

# ============================================================================
# 9.1 Methods -- time-dependent Cox
# ============================================================================

tde_methods_cox <- function(R) {
  paste0(
    sprintf("Follow-up began at %s and was measured in %s. ", R$origin_label, R$time_unit),
    sprintf("%s was represented as an irreversible time-dependent covariate that changed from unexposed to exposed at the recorded onset. ",
            ucfirst(R$exposure_label)),
    "We constructed counting-process intervals with `survival::tmerge()` and fitted cause-specific Cox models for ",
    sprintf("%s and %s, treating the alternative terminal event as competing. ",
            R$death_label_lower, R$discharge_label_lower),
    sprintf("Models adjusted for %s and used patient-clustered robust standard errors. ", tde_join(R$covariate_labels)),
    sprintf("Aalen%sJohansen estimates summarized absolute state probabilities at %s. ", TDE_EN_DASH, R$timepoint_labels),
    "To demonstrate the effect of exposure-time classification, we also fitted a deliberately naive model that ",
    "treated eventual exposure as a baseline covariate in the identical cohort with the identical adjustment set.")
}

tde_methods_cohort <- function(R) {
  paste0(
    sprintf("We analysed %d index %s. ", R$n_analysed, if (R$n_analysed == 1) "stay" else "stays"),
    sprintf("%s acquired %s after admission (incident exposure), %d carried it at admission and %s classified as prevalent without any artificial time offset, and %d never acquired it. ",
            tde_plural(R$n_incident, "patient"), R$exposure_label_lower, R$n_prevalent,
            if (R$n_prevalent == 1) "was" else "were", R$n_never),
    if (identical(R$terminal_mode, "cause_specific"))
      # "events of type X" rather than a pluralised label: the label is the
      # user's text and cannot be pluralised safely.
      sprintf("The cohort recorded %d %s events and %d %s events; %d stays were administratively censored.",
              R$n_death, R$death_label_lower, R$n_discharge, R$discharge_label_lower, R$n_censored)
    else
      sprintf("The cohort recorded %d terminal exits with the cause not recorded; %d stays were administratively censored.",
              R$n_exit_any, R$n_censored))
}

# ============================================================================
# 9.2 Results -- the signature contrast
# ============================================================================

tde_results_signature <- function(R, row) {
  dir <- row$bias_direction
  clause <- if (identical(dir, "direction reversal")) {
    "the naive estimate suggested a protective association while the time-dependent estimate suggested a harmful association"
  } else {
    sprintf("this was %s in the naive-versus-time-dependent comparison", tde_bias_phrase(dir))
  }
  paste0(
    sprintf("Among %d patients with %d %s events, the naive baseline classification gave an HR of %s (%s %s), ",
            row$n, row$n_events, R$death_label_lower, tde_num(row$naive_hr), R$ci_label,
            tde_ci(row$naive_lo, row$naive_hi)),
    sprintf("whereas the time-dependent model gave an HR of %s (%s %s); ",
            tde_num(row$td_hr), R$ci_label, tde_ci(row$td_lo, row$td_hi)),
    clause, ". ",
    "The contrast is a diagnostic of exposure-time classification and is not a formal estimate of causal bias.")
}

tde_results_discharge <- function(R, row) {
  paste0(
    sprintf("For %s, the same cohort and adjustment set gave a naive HR of %s (%s %s) and a time-dependent HR of %s (%s %s); ",
            R$discharge_label_lower, tde_num(row$naive_hr), R$ci_label,
            tde_ci(row$naive_lo, row$naive_hi),
            tde_num(row$td_hr), R$ci_label, tde_ci(row$td_lo, row$td_hi)),
    sprintf("the naive-versus-time-dependent comparison was %s. ", tde_bias_phrase(row$bias_direction)),
    sprintf("Discharge alive is modelled as a competing transition rather than as noninformative censoring for %s.",
            R$death_label_lower))
}

# Exemplar convention T11 (Saade 2021, Tomazini 2025): a point-in-time absolute
# risk is never printed bare. The interval comes from etm::trcov() on the same
# fitted object as the point estimate, so no number is re-derived here.
tde_results_absolute <- function(R, abs_tbl) {
  if (is.null(abs_tbl) || !nrow(abs_tbl)) return("")
  has_ci <- all(c("ci_low", "ci_high") %in% names(abs_tbl))
  tps <- unique(abs_tbl$time)
  parts <- vapply(tps, function(t) {
    s <- abs_tbl[abs_tbl$time == t, , drop = FALSE]
    pct <- sprintf("%.1f%%", 100 * s$probability)
    if (has_ci) {
      pct <- vapply(seq_len(nrow(s)), function(i) {
        if (!is.finite(s$ci_low[i]) || !is.finite(s$ci_high[i])) return(pct[i])
        sprintf("%s (%s %s%%)", pct[i], R$ci_label,
                tde_ci(100 * s$ci_low[i], 100 * s$ci_high[i], 1))
      }, character(1))
    }
    inner <- paste(sprintf("%s %s", s$state_label, pct), collapse = ", ")
    sprintf("by %s %s (%s)", format(t), R$time_unit, inner)
  }, character(1))
  sprintf("Aalen%sJohansen state-occupation probabilities were as follows: %s. These absolute summaries come from the same multi-state history as the hazard models and are never computed as one minus a Kaplan%sMeier estimate.",
          TDE_EN_DASH, oxford(parts), TDE_EN_DASH)
}

# ============================================================================
# 9.3 Fine-Gray sensitivity
# ============================================================================

tde_methods_finegray <- function() {
  paste0("As a sensitivity analysis, we fitted a weighted Fine", TDE_EN_DASH,
         "Gray model for the irreversible time-dependent exposure. Because the exposure was internal and ",
         "its post-competing-event history is not observed, we interpret this coefficient only as a ",
         "subdistribution-hazard association and not as an intervention effect on cumulative incidence.")
}

tde_results_finegray <- function(R, fg) {
  sprintf("The Fine%sGray sensitivity yielded a subdistribution HR of %s (%s %s; %s). This estimate did not replace the primary cause-specific and Aalen%sJohansen results.",
          TDE_EN_DASH, tde_num(fg$row$hr), R$ci_label, tde_ci(fg$row$lo, fg$row$hi),
          tde_p(fg$row$p), TDE_EN_DASH)
}

# ============================================================================
# 9.4 Landmark analysis
# ============================================================================

tde_methods_landmark <- function(R, lm) {
  labs <- oxford(sprintf("%s %s", format(sort(unique(lm$table$landmark)), trim = TRUE), R$time_unit))
  sprintf(paste0("We repeated the analysis at landmarks %s. At each landmark, eligibility was restricted to patients ",
                 "who were alive, still admitted, and free of a terminal event immediately beforehand; exposure ",
                 "denoted acquisition by that landmark. The primary landmark was %s %s, which was %s; the ",
                 "remaining landmarks were sensitivity analyses."),
          labs, format(lm$primary), R$time_unit, lm$primary_status)
}

tde_results_landmark <- function(R, lm, endpoint_key, td_hr) {
  sub <- lm$table[lm$table$endpoint_key == endpoint_key & lm$table$supported, , drop = FALSE]
  if (!nrow(sub)) return("")
  prim <- sub[which.min(abs(sub$landmark - lm$primary)), , drop = FALSE]
  hrs <- sub$hr[is.finite(sub$hr)]
  stab <- if (length(hrs) < 2) "based on a single supported landmark"
  else if (all(hrs > 1) || all(hrs < 1)) "consistent in direction with the time-dependent primary analysis"
  else "not consistent in direction across landmarks"
  paste0(
    sprintf("Among patients eligible at %s %s, %d were exposed and %d remained unexposed. ",
            format(prim$landmark), R$time_unit, prim$n_exposed, prim$n_unexposed),
    sprintf("The adjusted cause-specific HR for %s was %s (%s %s; %s). ",
            tde_lower(prim$endpoint), tde_num(prim$hr), R$ci_label,
            tde_ci(prim$ci_low, prim$ci_high), tde_p(prim$p_value)),
    sprintf("Estimates across supported landmarks were %s", stab),
    if (is.finite(td_hr)) sprintf(" (time-dependent primary HR %s).", tde_num(td_hr)) else ".",
    " Every landmark estimate is conditional on reaching the landmark and is not pooled with the admission-origin estimate.")
}

# ============================================================================
# 9.5 Risk-set matching
# ============================================================================

tde_methods_matching <- function(R, mm) {
  sprintf(paste0("At each incident exposure time, we matched each newly exposed patient to %s who %s ",
                 "alive, admitted, and unexposed immediately beforehand, using a %s-SD caliper on the onset-risk ",
                 "score. Matching used covariate history available before exposure. Controls were censored if they ",
                 "subsequently became exposed, and pooled outcome models were stratified by matched set with ",
                 "patient-clustered robust standard errors."),
          tde_plural(R$match_ratio, "patient"), if (R$match_ratio == 1) "was" else "were",
          format(mm$caliper_sd))
}

tde_results_matching <- function(R, mm, fit, endpoint_label) {
  paste0(
    sprintf("Risk-set matching retained %d/%d exposure onsets and %d unique controls; %d controls were reused across risk sets. ",
            mm$n_matched_treated, mm$n_eligible_treated, mm$unique_controls, mm$reuse_n),
    sprintf("The largest postmatch absolute standardized mean difference was %s. ",
            if (is.finite(mm$max_smd_post)) tde_num(mm$max_smd_post) else "not estimable"),
    if (isTRUE(fit$ok))
      sprintf("The matched cause-specific HR for %s was %s (%s %s; %s).",
              tde_lower(endpoint_label), tde_num(fit$row$hr), R$ci_label,
              tde_ci(fit$row$lo, fit$row$hi), tde_p(fit$row$p))
    else sprintf("The matched cause-specific model for %s was not estimable in the matched sets retained.", tde_lower(endpoint_label)))
}

# ============================================================================
# 9.6 Multi-state cLOS
# ============================================================================

tde_methods_clos <- function(R, los) {
  states <- if (identical(R$terminal_mode, "cause_specific"))
    sprintf("admission, %s, %s, and %s", R$exposure_label_lower, R$discharge_label_lower, R$death_label_lower)
  else sprintf("admission, %s, and terminal exit", R$exposure_label_lower)
  sprintf(paste0("We represented %s in a multi-state model and estimated state-occupation probabilities ",
                 "nonparametrically. Attributable excess length of stay was estimated with `etm::clos()` over ",
                 "%s %s; %s confidence intervals used %d whole-patient bootstrap resamples with seed %s. ",
                 "A naive comparison based on eventual exposure status was retained only as an ",
                 "immortal-time-biased comparator."),
          states, format(los$horizon), R$time_unit, R$ci_pct_label,
          los$boot$requested, format(los$boot$seed))
}

tde_results_clos <- function(R, los, naive_los) {
  ci <- tde_ci(los$ci[1], los$ci[2])
  s1 <- sprintf("The estimated excess length of stay associated with %s was %s %s (%s %s). ",
                R$exposure_label_lower, tde_num(los$point$total), R$time_unit, R$ci_label, ci)
  s2 <- if (identical(R$terminal_mode, "cause_specific")) {
    paste0(sprintf("The discharge-alive and death components were %s and %s %s, respectively. ",
                   tde_num(los$point$discharge), tde_num(los$point$death), R$time_unit),
           # etm::clos attributes time only to paths that reach a terminal
           # state within the observed horizon, so the two components sum to
           # the total only when follow-up is complete. Never forced to sum.
           if (abs((los$point$discharge + los$point$death) - los$point$total) > 0.005)
             sprintf("The two components do not sum to the total because %d stays were still under observation at the administrative horizon; neither component is clipped or rescaled to force agreement. ",
                     R$n_censored)
           else "")
  } else {
    "Terminal causes were unavailable; therefore, only total excess length of stay was estimated. "
  }
  s3 <- sprintf("The naive eventual-exposure comparison was %s %s and should not be interpreted as an attributable effect.",
                tde_num(naive_los$crude_difference), R$time_unit)
  paste0(s1, s2, s3)
}

# ============================================================================
# 9.7 PAF
# ============================================================================

tde_methods_paf_association <- function(R, paf) {
  sprintf(paste0("We estimated an association-scale time-dependent population attributable fraction by contrasting ",
                 "the observed Aalen%sJohansen death risk with standardized no-exposure risk at %s. Confidence ",
                 "intervals used %d whole-patient bootstrap resamples. This estimand describes the fraction of ",
                 "observed in-hospital deaths statistically associated with exposure and does not imply preventability."),
          TDE_EN_DASH, R$timepoint_labels, paf$boot_requested)
}

tde_results_paf_association <- function(R, paf) {
  first <- sprintf("By %s %s, the association PAF was %s (%s %s); this is the estimated fraction of observed %s statistically associated with %s under the fitted model.",
                   format(paf$time[1]), R$time_unit, tde_num(paf$paf[1], 3), R$ci_label,
                   tde_ci(paf$ci_low[1], paf$ci_high[1], 3), R$death_label_lower, R$exposure_label_lower)
  if (length(paf$time) == 1) return(first)
  rest <- vapply(seq_along(paf$time)[-1], function(i)
    sprintf("%s %s, %s (%s %s)", format(paf$time[i]), R$time_unit,
            tde_num(paf$paf[i], 3), R$ci_label,
            tde_ci(paf$ci_low[i], paf$ci_high[i], 3)), character(1))
  paste0(first, " The corresponding estimates were ", oxford(rest),
         ". The same claim ceiling applies at every time point.")
}

tde_methods_paf_causal <- function(R, gate) {
  sprintf(paste0("Under the hypothetical intervention \"%s\" and the stated consistency, sequential-exchangeability, ",
                 "positivity, censoring, and model-adequacy assumptions, we estimated a causal PAF using ",
                 "censor-at-exposure inverse-probability weighting and weighted Aalen%sJohansen risks."),
          gate$declarations$intervention, TDE_EN_DASH)
}

tde_results_paf_causal <- function(R, paf) {
  first <- sprintf("Under that intervention and those assumptions, the estimated preventable fraction by %s %s was %s (%s %s).",
                   format(paf$time[1]), R$time_unit, tde_num(paf$paf[1], 3), R$ci_label,
                   tde_ci(paf$ci_low[1], paf$ci_high[1], 3))
  rest <- if (length(paf$time) > 1) {
    parts <- vapply(seq_along(paf$time)[-1], function(i)
      sprintf("%s %s, %s (%s %s)", format(paf$time[i]), R$time_unit,
              tde_num(paf$paf[i], 3), R$ci_label,
              tde_ci(paf$ci_low[i], paf$ci_high[i], 3)), character(1))
    sprintf(" The corresponding estimates were %s.", oxford(parts))
  } else ""
  paste0(first, rest,
         " This statement is conditional on the recorded causal assumptions and weight diagnostics.")
}

# ============================================================================
# 9.8 Figure legends
# ============================================================================

#' The Figure 4 half of this function reads the SAME released-estimand vector
#' that run_tde.R plots (R$paf_estimands). Deriving the legend from a separate
#' scalar let the legend describe the association series over a plot of the
#' causal series (gate blocker 2); it can no longer disagree.
tde_figure_legends <- function(R, have) {
  L <- character(0)
  L <- c(L, "**Figure 1. Naive versus time-dependent exposure classification.**",
         sprintf("Cause-specific hazard ratios and %s confidence intervals for %s from models using eventual exposure as a baseline covariate and exposure as a counting-process time-dependent covariate. Models use identical patients and adjustment sets. Each endpoint is drawn in its own panel with its own interpretation line, because a hazard ratio above 1 denotes a higher hazard of %s while a hazard ratio below 1 denotes a slower transition to %s, and therefore a longer stay. The comparison diagnoses immortal-time-sensitive exposure classification; it is not a formal causal-bias estimate.",
                 R$ci_pct_label,
                 tde_join(vapply(R$endpoint_labels, tde_lower, character(1), USE.NAMES = FALSE)),
                 R$death_label_lower, R$discharge_label_lower), "")
  if (isTRUE(have$landmark)) {
    L <- c(L, "**Figure 2. Landmark sensitivity analysis.**",
           sprintf("Adjusted cause-specific hazard ratios and %s confidence intervals among patients alive, admitted, and event-free at each supported landmark. The vertical line denotes no association; the dashed reference shows the primary time-dependent Cox estimate. Filled symbols denote prespecified landmarks and open symbols denote data-driven sensitivities.",
                   R$ci_pct_label), "")
  }
  if (isTRUE(have$multistate)) {
    L <- c(L, "**Figure 3a. Allowed transitions in the multi-state model.**",
           sprintf("The %d states of the fitted multi-state model and the one-way transitions between them. Shaded boxes with a heavy border are terminal states; no backward transition is permitted.",
                   length(R$state_labels)), "")
    L <- c(L, "**Figure 3. State occupation after admission.**",
           sprintf("Aalen%sJohansen probabilities of occupying %s over %s since %s. Probabilities sum to 1 at each displayed time. Numbers below the axis show patients remaining under observation.",
                   TDE_EN_DASH, tde_join(R$state_labels), R$time_unit, R$origin_label), "")
  }
  if (isTRUE(have$paf)) {
    ests <- R$paf_estimands %||% character(0)
    ceil_for <- function(e) if (identical(e, "causal"))
      "the preventable fraction under the specified hypothetical intervention and the recorded assumptions; it is not valid outside those assumptions"
    else
      sprintf("the fraction of observed %s statistically associated with %s by each time; it does not imply preventability",
              R$death_label_lower, R$exposure_label_lower)
    body <- if (length(ests) > 1) {
      sprintf("One panel per estimand, drawn left to right in the order %s, each with %s whole-patient bootstrap confidence intervals. The %s panel shows %s. The %s panel shows %s.",
              tde_join(ests), R$ci_pct_label, ests[1], ceil_for(ests[1]), ests[2], ceil_for(ests[2]))
    } else if (length(ests) == 1) {
      sprintf("%s PAF estimates with %s whole-patient bootstrap confidence intervals. Estimates are %s.",
              ucfirst(ests[1]), R$ci_pct_label, ceil_for(ests[1]))
    } else ""
    L <- c(L, "**Figure 4. Time-dependent population attributable fraction.**", body, "")
  }
  L
}

# ============================================================================
# 9.9 Table shells
# ============================================================================

tde_table_shells <- function(R, have) {
  c("# Table shells", "",
    "**Table 1. Cohort construction and event history.**",
    "Rows: input stays; invalid times; unresolved repeated stays; prevalent/day-0 exposure; incident exposure;",
    "never exposure; death; discharge alive; censoring; primary Cox eligible; landmark eligible by time;",
    "matching retained; multi-state eligible; PAF eligible.", "",
    "**Table 2. Naive versus time-dependent exposure classification.**",
    sprintf("Columns: endpoint; exposure; N / events; naive ever-exposed HR (%s); time-dependent exposure HR (%s); naive/TD HR ratio; log-HR shift; bias direction. Adjusted for %s. Model hashes and the N/event equality check are recorded in provenance; the two models use the same %d patients.",
            R$ci_label, R$ci_label, tde_join(R$covariate_labels), R$n_analysed),
    "Footnote: differences reflect exposure-time classification and are not a formal bias estimate.", "",
    if (isTRUE(have$landmark) || isTRUE(have$matching)) c(
      "**Table 3. Landmark and risk-set-matched sensitivities.**",
      sprintf("Columns: design; landmark/origin; eligible N; exposed N; controls; events; adjusted HR; %s; P value; maximum postmatch SMD; support note.", R$ci_label), "") else NULL,
    if (isTRUE(have$multistate)) c(
      "**Table 4. Multi-state excess length of stay.**",
      sprintf("Columns: horizon; total cLOS; %s; discharge-alive component; death component; successful/requested bootstrap replicates; naive LOS difference; interpretation label.", R$ci_label), "") else NULL,
    if (isTRUE(have$paf)) c(
      "**Table 5. PAF estimates.**",
      sprintf("Columns: estimand; time; observed death risk; standardized no-exposure risk; PAF; %s; successful/requested bootstrap replicates; weight ESS; claim ceiling.", R$ci_label), "") else NULL)
}

# ============================================================================
# Assembly
# ============================================================================

tde_methods_doc <- function(R, parts) {
  c(sprintf("# Methods -- %s", R$analysis_title), "",
    "## Cohort and exposure clock", "", parts$cohort, "",
    "## Time-dependent cause-specific models", "", parts$cox, "",
    if (!is.null(parts$finegray)) c("## Fine-Gray sensitivity", "", parts$finegray, "") else NULL,
    if (!is.null(parts$landmark)) c("## Landmark sensitivity", "", parts$landmark, "") else NULL,
    if (!is.null(parts$matching)) c("## Risk-set matching", "", parts$matching, "") else NULL,
    if (!is.null(parts$clos)) c("## Multi-state excess length of stay", "", parts$clos, "") else NULL,
    if (!is.null(parts$paf_assoc)) c("## Association-scale population attributable fraction", "", parts$paf_assoc, "") else NULL,
    if (!is.null(parts$paf_causal)) c("## Causal population attributable fraction", "", parts$paf_causal, "") else NULL,
    "## Software", "", parts$software, "")
}

tde_results_doc <- function(R, parts) {
  c(sprintf("# Results -- %s", R$analysis_title), "",
    "## Naive versus time-dependent exposure classification", "", parts$signature, "",
    if (!is.null(parts$discharge)) c(parts$discharge, "") else NULL,
    if (!is.null(parts$absolute)) c(parts$absolute, "") else NULL,
    if (!is.null(parts$finegray)) c("## Fine-Gray sensitivity", "", parts$finegray, "") else NULL,
    if (!is.null(parts$landmark)) c("## Landmark sensitivity", "", parts$landmark, "") else NULL,
    if (!is.null(parts$matching)) c("## Risk-set matching", "", parts$matching, "") else NULL,
    if (!is.null(parts$clos)) c("## Excess length of stay", "", parts$clos, "") else NULL,
    if (!is.null(parts$paf_assoc)) c("## Association-scale population attributable fraction", "", parts$paf_assoc, "") else NULL,
    if (!is.null(parts$paf_causal)) c("## Causal population attributable fraction", "", parts$paf_causal, "") else NULL)
}
