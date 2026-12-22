# cr_report.R -- Methods/Results prose for competing-risks, built from the
# P1-competing-risks.md sec 4.1 template library. ASCII only
# (_shared/docs/CONVENTIONS.md rule 2).
#
# Unlike assoc-workflow's more free-form paragraph style (see that module's
# assoc_report.R header comment), the five sentences below are registered as
# _shared/scripts/report_engine.R declare_template()/fill() templates ON
# PURPOSE: P1 sec 4.1's MUST rule is that these sentences are used verbatim,
# not freely rewritten. declare_template()'s own
# unused-slot/undeclared-placeholder checks (report_engine.R sec 2) then give
# a build-time guarantee that every mandated slot is actually filled, every
# time, rather than trusting each call site to remember. The surrounding
# paragraph assembly (which sentences appear, in what order, for how many
# events) IS free-form sprintf()/paste0() glue, same as assoc_report.R.
#
# Every id below is prefixed "cr." (P1 sec 12.5's convention).

declare_template("cr.sdhr.direction",
  paste("In the Fine-Gray subdistribution hazard model, {{exposure}} was associated with a",
       "{{direction}} cumulative incidence of {{event}} (subdistribution hazard ratio [sHR]",
       "{{est}}, {{ci_label}} {{ci}}; {{p}}). The subdistribution hazard ratio indicates the direction",
       "of the association with cumulative incidence but does not directly quantify its magnitude."),
  list(exposure = "text", direction = list(type = "direction", words = c("higher", "lower")),
      event = "text", est = list(type = "number", fmt = "%.2f"), ci = list(type = "ci", digits = 2),
      p = list(type = "p"), ci_label = "text"))

declare_template("cr.sdhr.rare",
  paste("Because the cumulative incidence of {{event}} remained below 10% throughout follow-up,",
       "the subdistribution hazard ratio approximates the odds ratio for the cumulative incidence function."),
  list(event = "text"))

declare_template("cr.sdhr.absolute",
  paste("At {{horizon}}, the adjusted cumulative incidence of {{event}} was {{risk_hi}}%",
       "({{ci_label}} {{ci_hi}}%) in {{group_hi}} versus {{risk_lo}}% ({{ci_label}} {{ci_lo}}%) in {{group_lo}},",
       "an absolute risk difference of {{rd}} percentage points ({{ci_label}} {{rd_ci}} percentage points)."),
  list(horizon = "text", event = "text", risk_hi = list(type = "number", fmt = "%.1f"),
      ci_hi = list(type = "ci", digits = 1), group_hi = "text", risk_lo = list(type = "number", fmt = "%.1f"),
      ci_lo = list(type = "ci", digits = 1), group_lo = "text", rd = list(type = "number", fmt = "%.1f"),
      rd_ci = list(type = "ci", digits = 1), ci_label = "text"))

declare_template("cr.cshr.etiologic",
  paste("In the cause-specific hazard model, {{exposure}} was associated with a {{pct_dir}} rate",
       "of {{event}} among participants who remained event-free (cause-specific hazard ratio",
       "[csHR] {{est}}, {{ci_label}} {{ci}}; {{p}}). Cause-specific hazard ratios describe the rate of",
       "the event among those still at risk and do not, on their own, imply a corresponding",
       "change in cumulative incidence."),
  list(exposure = "text", pct_dir = list(type = "pct_direction"), event = "text",
      est = list(type = "number", fmt = "%.2f"), ci = list(type = "ci", digits = 2), p = list(type = "p"),
      ci_label = "text"))

declare_template("cr.methods.definition",
  paste("Competing-risks analyses were conducted using two complementary model families.",
       "Cause-specific hazard models estimate the effect of covariates on the instantaneous",
       "rate of the event of interest among participants who remain free of any event.",
       "Fine-Gray subdistribution hazard models estimate the effect of covariates on the",
       "cumulative incidence function, with the risk set additionally retaining participants",
       "who have experienced a competing event."),
  list())

# --rcs replacement for cr.cshr.etiologic/cr.sdhr.direction (P1 sec 7.4/
# MUST-12, this suite's own FAIL-04): reports the joint Overall/
# Non-linearity Wald tests for BOTH model families, explicitly labelled by
# family, and deliberately makes NO magnitude/direction claim (there is no
# single hazard ratio for a spline term to attach one to) -- the bug this
# replaces reported the spline's first (linear) basis coefficient as if it
# were the exposure's own hazard ratio, with the other basis columns
# silently dropped and no P for non-linearity anywhere in the module.
declare_template("cr.rcs.summary",
  paste("{{exposure}} was modelled as a restricted cubic spline rather than a linear term.",
       "For {{event}}, the joint Wald test across all spline basis coefficients showed",
       "{{p_overall_cs}} in the cause-specific hazard model and {{p_overall_fg}} in the",
       "Fine-Gray subdistribution hazard model; the corresponding joint Wald test for",
       "non-linearity (every spline basis coefficient except the linear term) showed",
       "{{p_nonlin_cs}} (cause-specific) and {{p_nonlin_fg}} (Fine-Gray). Because {{exposure}}",
       "was modelled non-linearly, no single hazard ratio summarises its association with",
       "{{event}}; cumulative incidence of {{event}} at the pre-specified time point(s) is",
       "reported instead of a hazard ratio."),
  list(exposure = "text", event = "text",
      p_overall_cs = list(type = "p", prefix = "P-overall"), p_overall_fg = list(type = "p", prefix = "P-overall"),
      p_nonlin_cs = list(type = "p", prefix = "P-non-linearity"), p_nonlin_fg = list(type = "p", prefix = "P-non-linearity")))

# CR-05's replacement for a single sdHR sentence when the compared CIFs cross
# and the proportional-subdistribution-hazards assumption is strongly
# violated (P1 sec 8.2) -- registered separately so it can never accidentally
# collide with cr.sdhr.direction's wording.
declare_template("cr.sdhr.crossing_override",
  paste("The cumulative incidence functions for {{group_a}} and {{group_b}} crossed at",
       "approximately {{t_cross}}, and the proportional subdistribution hazards assumption was",
       "strongly violated ({{zph_p}}). A single subdistribution hazard ratio therefore does not",
       "summarise the association adequately; cumulative incidence at prespecified time points",
       "is reported instead."),
  list(group_a = "text", group_b = "text", t_cross = "text", zph_p = list(type = "p", prefix = "P")))

# ---------------------------------------------------------------------------
# Sentence-composition helpers -- one event's sdHR/csHR paragraph fragment.
# `ev` is one element of the `res$events` list run_cmprsk.R builds (see that
# file's own comment for the exact shape); every numeric input arrives
# already on its natural scale (ratios, not log-coefficients; risks as
# proportions in [0,1], converted to percentage points here).
# ---------------------------------------------------------------------------

#' absrisk_sentence(): the MANDATORY cr.sdhr.absolute sentence (P1 sec 4.1
#' MUST-4), factored out of sdhr_paragraph() so an --rcs event (which has no
#' single sdHR to attach a "direction" lead-in to, see rcs_paragraph()) can
#' still carry it whenever a --treatment absolute-risk contrast was computed,
#' without post-hoc string-mangling sdhr_paragraph()'s own output (the
#' pattern this file's other comments explicitly warn against). Returns
#' NULL when `absrisk` is NULL -- MUST-4 cannot be satisfied without a
#' computed absolute-risk contrast; that gap is surfaced as a QC-02 trigger
#' (cr_qc.R), never silently skipped or faked.
absrisk_sentence <- function(event, absrisk, alpha = 0.05) {
  if (is.null(absrisk)) return(NULL)
  # has_ci=FALSE (the weighted/no-design-CI fallback, cr_core.R::
  # absolute_risk_ate()): ci_hi_lo/ci_hi_hi/ci_lo_lo/ci_lo_hi/rd_lo/rd_hi
  # arrive as NA, and fmt_ci()/the "ci" slot type render an NA pair as
  # "not estimable" -- deliberately relied on here instead of post-hoc
  # string-mangling the filled sentence, so the un-CI'd case can never drift
  # out of sync with a template-text change.
  abs_sent <- fill("cr.sdhr.absolute",
    list(horizon = absrisk$horizon, event = event,
        risk_hi = 100 * absrisk$risk_hi, ci_hi = 100 * c(absrisk$ci_hi_lo, absrisk$ci_hi_hi),
        group_hi = absrisk$group_hi,
        risk_lo = 100 * absrisk$risk_lo, ci_lo = 100 * c(absrisk$ci_lo_lo, absrisk$ci_lo_hi),
        group_lo = absrisk$group_lo,
        rd = 100 * absrisk$rd, rd_ci = 100 * c(absrisk$rd_lo, absrisk$rd_hi), ci_label = cr_ci_label(alpha)))
  if (!isTRUE(absrisk$has_ci)) {
    abs_sent <- paste(abs_sent, "These are crude (unadjusted) weighted estimates; a design-based",
                      "confidence interval for adjusted absolute risk under a complex survey design",
                      "is not implemented in this engine version (see Limitations).")
  }
  abs_sent
}

#' sdhr_paragraph(): cr.sdhr.direction (+ cr.sdhr.rare if applicable) + the
#' MANDATORY cr.sdhr.absolute sentence (P1 sec 4.1 MUST-4, via
#' absrisk_sentence()) -- or, if CR-05 triggered for this event's primary
#' contrast, cr.sdhr.crossing_override replaces cr.sdhr.direction entirely
#' (P1 sec 8.2) while the absolute-risk sentence still follows (a crossing
#' CIF pair is exactly the case where the absolute-risk numbers matter most).
sdhr_paragraph <- function(exposure, event, sdhr_row, absrisk, rare, exposure_label = NULL,
                           crossing = NULL, alpha = 0.05) {
  exposure_lbl <- exposure_label %||% exposure
  if (!is.null(crossing) && isTRUE(crossing$trigger)) {
    lead <- fill("cr.sdhr.crossing_override",
                list(group_a = crossing$group_a, group_b = crossing$group_b,
                    t_cross = format(crossing$t_cross), zph_p = crossing$zph_p))
  } else {
    lead <- fill("cr.sdhr.direction",
                list(exposure = exposure_lbl, direction = sdhr_row$estimate, event = event,
                    est = sdhr_row$estimate, ci = c(sdhr_row$ci_low, sdhr_row$ci_high), p = sdhr_row$p_value,
                    ci_label = cr_ci_label(alpha)))
    if (isTRUE(rare)) lead <- paste(lead, fill("cr.sdhr.rare", list(event = event)))
  }
  abs_sent <- absrisk_sentence(event, absrisk, alpha)
  if (is.null(abs_sent)) return(lead)
  paste(lead, abs_sent)
}

#' cshr_paragraph(): cr.cshr.etiologic for one event.
cshr_paragraph <- function(exposure, event, cshr_row, exposure_label = NULL, alpha = 0.05) {
  exposure_lbl <- exposure_label %||% exposure
  fill("cr.cshr.etiologic",
      list(exposure = exposure_lbl, pct_dir = cshr_row$estimate, event = event,
          est = cshr_row$estimate, ci = c(cshr_row$ci_low, cshr_row$ci_high), p = cshr_row$p_value,
          ci_label = cr_ci_label(alpha)))
}

#' rcs_paragraph(): cr.rcs.summary for one event -- the --rcs replacement for
#' cshr_paragraph()/sdhr_paragraph()'s magnitude/direction sentences (P1 sec
#' 7.4/MUST-12). `rcs` is the `events_res[[cd]]$rcs` list run_cmprsk.R builds
#' (cs_overall/cs_nonlin/sd_overall/sd_nonlin, each a 1-row effect_table.R
#' data.frame with a p_value column from cr_rcs_wald_rows()).
rcs_paragraph <- function(exposure, event, rcs, exposure_label = NULL) {
  exposure_lbl <- exposure_label %||% exposure
  fill("cr.rcs.summary",
      list(exposure = exposure_lbl, event = event,
          p_overall_cs = rcs$cs_overall$p_value, p_overall_fg = rcs$sd_overall$p_value,
          p_nonlin_cs = rcs$cs_nonlin$p_value, p_nonlin_fg = rcs$sd_nonlin$p_value))
}

# ---------------------------------------------------------------------------
# Full Methods / Results assembly. `res` (built by run_cmprsk.R) carries:
#   exposure, exposure_label, time_var, n_total, n_cc, weighted, engine
#   triage      cr_triage() output for the nominated event of interest
#   events      list, one entry per event code:
#                 code, label, cshr_row (1-row effect_table df, exposure term
#                 only, NULL when --rcs), sdhr_row (same), rare (logical),
#                 absrisk (list or NULL, see sdhr_paragraph()'s absrisk arg),
#                 crossing (list or NULL, see sdhr_paragraph()'s crossing
#                 arg), rcs (list or NULL -- see rcs_paragraph(); non-NULL
#                 exactly when --rcs was given, in which case cshr_row/
#                 sdhr_row are both NULL and results_en() takes the
#                 rcs_paragraph() branch instead)
#   design_mode "plain" | "survey"
#   models_desc character(1), the covariate-adjustment description
# ---------------------------------------------------------------------------

methods_en <- function(res) {
  parts <- character(0)
  parts <- c(parts, sprintf(paste(
    "This is a competing-risks analysis of %d participants (%d in the complete-case analytic",
    "set) with %d distinct event type(s). Cumulative incidence was estimated with the",
    "Aalen-Johansen estimator (not 1 minus the Kaplan-Meier estimate, which over-estimates",
    "cumulative incidence in the presence of competing events); %s%% confidence intervals for",
    "cumulative incidence were computed on the log(-log) scale. Group comparisons of cumulative",
    "incidence used Gray's test."),
    res$n_total, res$n_cc, length(res$events), cr_ci_pct(res$alpha %||% 0.05)))
  parts <- c(parts, fill("cr.methods.definition", list()))
  parts <- c(parts, sprintf("Models were adjusted for: %s.", res$models_desc %||% "no covariates (crude models)"))
  if (identical(res$design_mode, "survey")) {
    parts <- c(parts, survey_weighting_statement(
      artifacts = "hazard-ratio, absolute-risk, and cumulative-incidence point estimates"))
    parts <- c(parts, paste(
      "Under this complex survey design, cumulative incidence point estimates use the survey-weighted",
      "Aalen-Johansen estimator (survfit(weights=)); a design-based confidence interval and Gray's",
      "test for cumulative incidence are not implemented for a complex survey design in this engine",
      "version and are therefore omitted (crude weighted point estimate only; see Limitations)."))
  }
  if (isTRUE(res$triage$tier == "high")) {
    parts <- c(parts, sprintf(paste(
      "Competing events accounted for %.1f%% of all outcomes for the nominated event of interest,",
      "exceeding the >10%% threshold past which competing-risks methods are considered necessary",
      "(Austin, Lee, and Fine, Circulation 2016); both cause-specific and Fine-Gray subdistribution",
      "hazard models were therefore fitted for every event type."), res$triage$pct_compete))
  }
  if (identical(res$engine, "finegray")) {
    parts <- c(parts, paste("Fine-Gray models were fitted via the data-expansion approach",
                            "(survival::finegray()), which additionally allows a proportional",
                            "subdistribution hazards check (cox.zph())."))
  }
  paste(parts, collapse = " ")
}

results_en <- function(res) {
  al <- res$alpha %||% 0.05
  blocks <- character(0)
  for (ev in res$events) {
    piece <- character(0)
    if (!is.null(ev$rcs)) {
      piece <- c(piece, rcs_paragraph(res$exposure, ev$label, ev$rcs, res$exposure_label))
      # An --rcs run can still carry a --treatment absolute-risk contrast
      # (the two are independent CLI flags); when it does, the mandatory
      # absolute-risk sentence (P1 sec 4.1 MUST-4) still belongs here.
      as_sent <- absrisk_sentence(ev$label, ev$absrisk, al)
      if (!is.null(as_sent)) piece <- c(piece, as_sent)
    } else {
      if (!is.null(ev$cshr_row)) piece <- c(piece, cshr_paragraph(res$exposure, ev$label, ev$cshr_row, res$exposure_label, al))
      if (!is.null(ev$sdhr_row)) piece <- c(piece, sdhr_paragraph(res$exposure, ev$label, ev$sdhr_row, ev$absrisk, ev$rare,
                                                                   res$exposure_label, ev$crossing, al))
    }
    blocks <- c(blocks, paste(piece, collapse = " "))
  }
  paste(blocks, collapse = "\n\n")
}

legend_en <- function(res) {
  sprintf(paste("Cumulative incidence functions (Aalen-Johansen estimator) for %d event type(s),",
               "with a risk table below showing the number of participants remaining event-free at",
               "each labelled time point. P values are from Gray's test. %s%% confidence bands use",
               "the log(-log) transformation."), length(res$events), cr_ci_pct(res$alpha %||% 0.05))
}
