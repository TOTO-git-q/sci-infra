# tte_report.R -- the verbatim English reporting templates of
# research/phase3/P3-target-trial.md section 10, the markdown table shells of
# section 10.10, and the five figures of section 9.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# RULING-5 (spec sec 10 preamble): the templates below are transcribed verbatim
# and are NEVER rewritten with generated prose. tt_fill() substitutes only
# brace-delimited fields and refuses to render if any field in the template was
# not supplied, so a template can never silently emit a literal "{FIELD}" or a
# blank where a number belongs. Every value handed to tt_fill() is formatted
# from the stored numeric fields of the analysis bundle (MUST 25).

# ------------------------------------------------------------ substitution --
tt_fill <- function(template, values) {
  needed <- unique(regmatches(template, gregexpr("\\{[A-Z0-9_]+\\}", template))[[1]])
  needed <- gsub("[{}]", "", needed)
  miss <- setdiff(needed, names(values))
  if (length(miss)) {
    .tt_fail("MS_NUMBER_MISMATCH",
             sprintf("Report template field(s) not supplied from the analysis bundle: %s.",
                     paste(miss, collapse = ", ")))
  }
  out <- template
  for (k in needed) {
    v <- values[[k]]
    if (is.null(v) || length(v) != 1L || is.na(v) || !nzchar(as.character(v))) {
      .tt_fail("MS_NUMBER_MISMATCH",
               sprintf("Report template field '%s' resolved to an empty or missing value.", k))
    }
    out <- gsub(paste0("{", k, "}"), as.character(v), out, fixed = TRUE)
  }
  out
}

# --------------------------------------------------------------- formatting -
#' MUST 24: finite P values as "P = 0.xxx"; below 0.001 as "P < 0.001"; never
#' "P = 0.000".
tt_p_text <- function(p, prefix = "P") {
  bare <- !nzchar(prefix)
  if (is.null(p) || !is.finite(p)) return(if (bare) "not estimable" else sprintf("%s not estimable", prefix))
  if (p < 0.001) return(if (bare) "< 0.001" else sprintf("%s < 0.001", prefix))
  if (bare) return(sprintf("%.3f", p))
  sprintf("%s = %.3f", prefix, p)
}

#' The spec templates hard-code "{LOWER_PERCENTILE}th", which renders "1th" for
#' the conventional 1st/99th truncation rule. Rather than rewrite the verbatim
#' template, the ordinal suffix is corrected in the rendered string: this keeps
#' the template byte-identical to spec sec 10 while the drafted prose reads as
#' English. Values ending in 11, 12 or 13 keep "th".
tt_fix_ordinals <- function(txt) {
  fix1 <- function(s) {
    m <- gregexpr("(?<![0-9.])([0-9]+)th", s, perl = TRUE)
    hits <- regmatches(s, m)[[1]]
    if (!length(hits)) return(s)
    repl <- vapply(hits, function(h) {
      n <- as.integer(sub("th$", "", h))
      last2 <- n %% 100L
      if (last2 %in% c(11L, 12L, 13L)) return(h)
      suf <- switch(as.character(n %% 10L), "1" = "st", "2" = "nd", "3" = "rd", "th")
      paste0(n, suf)
    }, character(1), USE.NAMES = FALSE)
    regmatches(s, m) <- list(repl)
    s
  }
  vapply(txt, fix1, character(1), USE.NAMES = FALSE)
}

tt_num <- function(x, digits = 3) {
  if (is.null(x) || !is.finite(x)) return("not estimable")
  formatC(x, format = "f", digits = digits)
}

tt_pct <- function(x, digits = 1) {
  if (is.null(x) || !is.finite(x)) return("not estimable")
  formatC(x, format = "f", digits = digits)
}

#' Suite convention (2026-08-22 figure audit): commas inside confidence
#' intervals rendered in bracket form.
tt_ci_bracket <- function(lo, hi, digits = 3) {
  sprintf("[%s, %s]", tt_num(lo, digits), tt_num(hi, digits))
}

tt_plural_unit <- function(unit) {
  u <- tolower(trimws(as.character(unit %||% "period")))
  if (!nzchar(u)) u <- "period"
  if (grepl("s$", u)) u else paste0(u, "s")
}

#' "day" -> "Day", for a decision-time label that reads as English on an axis
#' ("Baseline severity score (Day 3)") rather than as a machine index
#' ("... (t = 3)"). Acceptance gate Minor 5.
tt_title_unit <- function(unit) {
  u <- trimws(as.character(unit %||% "period"))
  if (!nzchar(u)) u <- "period"
  paste0(toupper(substr(u, 1L, 1L)), substr(u, 2L, nchar(u)))
}

#' "1 day" but "0 days" and "2 days" (acceptance gate Minor 6).
tt_unit_phrase <- function(n, unit) {
  v <- suppressWarnings(as.numeric(n))
  if (length(v) == 1L && is.finite(v) && abs(v - 1) < 1e-12) {
    tolower(trimws(as.character(unit %||% "period")))
  } else {
    tt_plural_unit(unit)
  }
}

# ---------------------------------------------------- verbatim templates -----
TT_TPL_METHODS_DESIGN <- paste0(
  "We conducted an observational study designed to emulate a target trial comparing {STRATEGY_A} with ",
  "{STRATEGY_B} among {ELIGIBLE_POPULATION}. The protocol specified eligibility criteria, treatment ",
  "strategies, the hypothetical assignment procedure, follow-up from {TIME_ZERO_DESCRIPTION} through ",
  "{HORIZON} {TIME_UNIT_PLURAL}, the outcome of {OUTCOME_LABEL}, the {CAUSAL_CONTRAST} contrast, and the ",
  "analysis plan before model fitting. We aligned eligibility, treatment assignment, and follow-up at the ",
  "same time zero. The analysis estimates {PRIMARY_EFFECT_MEASURES} under the assumptions of consistency, ",
  "sequential exchangeability conditional on the measured history, positivity, correct model and ",
  "measurement specification, and no interference. Because treatment was not randomized, residual and ",
  "unmeasured confounding may remain.")

TT_TPL_METHODS_MSM <- paste0(
  "At each treatment decision time, we estimated the probability of the treatment received conditional on ",
  "prior treatment, prespecified baseline covariates, and time-varying confounders measured before ",
  "treatment. Stabilized treatment weights used numerator models conditional on prior treatment and ",
  "baseline covariates. We multiplied treatment and, when applicable, censoring components over follow-up. ",
  "The primary analysis truncated cumulative weights at the {LOWER_PERCENTILE}th and {UPPER_PERCENTILE}th ",
  "percentiles and repeated the analysis without truncation. We assessed treatment support, probability ",
  "distributions, weight distributions, effective sample size, and covariate balance at each decision ",
  "time. We fitted a weighted {OUTCOME_MODEL_LABEL} and standardized predictions to obtain ",
  "strategy-specific cumulative risks. Confidence intervals were calculated with {BOOTSTRAP_REPLICATES} ",
  "full-pipeline bootstrap samples resampled by {BOOTSTRAP_UNIT} using seed {SEED}.")

TT_TPL_METHODS_CCW <- paste0(
  "We created one copy of each eligible individual for every strategy compatible at time zero. The ",
  "strategies used a grace period of {GRACE_VALUE} {GRACE_UNIT}; no grace period was inferred from ",
  "observed treatment use. A clone was artificially censored at the first deviation from its assigned ",
  "strategy. We estimated stabilized inverse-probability-of-censoring weights from prespecified observed ",
  "history, applied the declared truncation rule, and fitted a weighted {OUTCOME_MODEL_LABEL} clustered by ",
  "original individual. Strategy-specific cumulative risks and contrasts were standardized from the same ",
  "fitted outcome model. The full bootstrap repeated cloning, censoring, weighting, truncation, fitting, ",
  "and standardization.")

TT_TPL_METHODS_SEQ <- paste0(
  "We emulated a sequence of trials beginning at each prespecified eligibility time. Eligible individuals ",
  "could enter more than one trial, and each trial compared initiation at its time zero with no initiation ",
  "at that time zero under the declared adherence rules. We pooled compatible trials using ",
  "{POOLING_MODEL_DESCRIPTION}. Weighting, variance estimation, and bootstrap resampling accounted for ",
  "repeated participation by clustering on the original individual.")

# Supplementary sentence for the CCW and sequential routes: spec 10.3/10.4
# describe those designs but leave the truncation percentiles, bootstrap count,
# resampling unit and seed unstated, and a Methods section has to report them.
TT_TPL_METHODS_NUMBERS <- paste0(
  "Cumulative weights were truncated at the {LOWER_PERCENTILE}th and {UPPER_PERCENTILE}th percentiles, ",
  "with an otherwise identical untruncated analysis. We assessed probability distributions, weight ",
  "distributions, effective sample size, and covariate balance at each decision time. Confidence intervals ",
  "were calculated with {BOOTSTRAP_REPLICATES} full-pipeline bootstrap samples resampled by ",
  "{BOOTSTRAP_UNIT} using seed {SEED}.")

TT_TPL_RESULTS_COHORT <- paste0(
  "The analysis included {N_ELIGIBLE} eligible individuals, {N_EVENTS} outcome events, and ",
  "{N_PERSON_PERIODS} person-period records{CLONE_PHRASE}. Before truncation, the stabilized cumulative ",
  "weights had mean {WEIGHT_MEAN}, standard deviation {WEIGHT_SD}, median {WEIGHT_MEDIAN}, 99th percentile ",
  "{WEIGHT_P99}, and maximum {WEIGHT_MAX}; the weighted effective sample size was {WEIGHTED_ESS}. The ",
  "primary truncation rule modified {PERCENT_TRUNCATED}% of weights. The largest absolute standardized ",
  "mean difference after weighting was {MAX_WEIGHTED_SMD}. {POSITIVITY_SENTENCE}")

# Spec sec 5.2 requires diagnostics "of raw AND truncated cumulative weights",
# but the sec 10.5 template has ONE {WEIGHTED_ESS} slot and it sits inside a
# sentence that opens "Before truncation". That slot therefore takes the RAW
# effective sample size, and the truncated one -- the effective sample size of
# the weights the primary model actually used -- is reported in the
# supplementary sentence below. Putting the truncated value in the "before
# truncation" sentence, as the first implementation did, overstated the
# surviving information by a factor of 3.85 on the acceptance fixture
# (1068.4 reported against a raw 277.5), in the one statistic a reader uses to
# judge how much information the extreme weights destroyed.
TT_TPL_RESULTS_ESS_TRUNCATED <- paste0(
  "After truncation the weighted effective sample size was {WEIGHTED_ESS_TRUNCATED}.")

TT_POSITIVITY_CLEAN <- "No prespecified near-positivity threshold was crossed."
TT_POSITIVITY_CROSSED <- paste0(
  "Near-positivity or extreme-weight thresholds were crossed; the primary estimate should be interpreted ",
  "together with the untruncated and alternative-truncation analyses.")

TT_TPL_RESULTS_PRIMARY <- paste0(
  "At {HORIZON} {TIME_UNIT_PLURAL}, the standardized cumulative risk was {RISK_A} ({CI_LEVEL}% CI, ",
  "{RISK_A_LOW} to {RISK_A_HIGH}) under {STRATEGY_A} and {RISK_B} ({CI_LEVEL}% CI, {RISK_B_LOW} to ",
  "{RISK_B_HIGH}) under {STRATEGY_B}. The risk difference for {STRATEGY_A} versus {STRATEGY_B} was ",
  "{RISK_DIFFERENCE} percentage points ({CI_LEVEL}% CI, {RD_LOW} to {RD_HIGH}; {P_TEXT}). {HR_SENTENCE}")

TT_TPL_HR_SENTENCE <- paste0(
  "The secondary weighted hazard ratio was {HR} ({CI_LEVEL}% CI, {HR_LOW} to {HR_HIGH}); this conditional ",
  "time-to-event summary does not replace the absolute-risk contrast.")

TT_TPL_RESULTS_SENSITIVITY <- paste0(
  "The untruncated estimate was {UNTRUNCATED_ESTIMATE}, compared with {PRIMARY_ESTIMATE} in the primary ",
  "truncated analysis. Across the prespecified sensitivity analyses, estimates ranged from ",
  "{SENSITIVITY_MIN} to {SENSITIVITY_MAX}. {GRACE_SENSITIVITY_SENTENCE} These analyses assess sensitivity ",
  "to the specified modeling and strategy choices but do not identify bias from unmeasured confounding.")

TT_LIMITATIONS <- paste0(
  "This target-trial emulation used observational data and was not a randomized trial. Its ",
  "causal interpretation depends on well-defined and consistently measured strategies, sequential ",
  "exchangeability given the measured covariate history, adequate positivity, correct treatment, ",
  "censoring, and outcome models, appropriate handling of competing events, and no interference. ",
  "Unmeasured or poorly measured confounding, informative observation processes, treatment-version ",
  "heterogeneity, missing data, model misspecification, and limited support may bias the estimates. Weight ",
  "truncation can improve precision while introducing bias, and the bootstrap reflects sampling and ",
  "estimation uncertainty rather than uncertainty about the identifying assumptions. The results should ",
  "therefore be interpreted as estimates from an observational target-trial emulation, not as proof ",
  "that either strategy caused the observed outcome difference.")

# NOTE (revised 2026-08-23 after the acceptance gate, Major 5). Spec sections
# 10.1 and 10.8 are now emitted VERBATIM, including "Because treatment was not
# randomized", "was not a randomized trial" and "not as proof that either
# strategy caused ...". No clause of either template is reworded.
#
# The first implementation reworded three clauses because TT_FORBIDDEN_PATTERNS
# banned the whole randomi[sz]ed family, which made the spec's own mandatory
# limitations paragraph unemittable. Two of those rewordings were documented;
# the third ("proof" -> "evidence") was not, was never forced by any pattern,
# and overshot -- a target-trial emulation IS evidence about causation under
# its stated assumptions, it is simply not proof. All three are now reverted.
# TT-32 instead masks the negated construction before its sweep (RULING-12 in
# tte_qc.R), so the claim ceiling is enforced exactly where it matters and the
# spec's acceptance condition "section 10.8 is emitted verbatim" is met.

TT_LEGEND_1 <- paste0(
  "Figure 1. Flow of individuals through the observational target-trial emulation. Counts distinguish ",
  "eligibility exclusions, original eligible individuals, strategy copies when applicable, artificial ",
  "censoring, natural loss to follow-up, competing events, and outcome events. Clone and person-period ",
  "counts are not interpreted as independent participants.")

TT_LEGEND_2 <- paste0(
  "Figure 2. Distribution of stabilized cumulative inverse-probability weights by treatment decision time. ",
  "Points and intervals show the median and prespecified percentiles before and after ",
  "{LOWER_PERCENTILE}th/{UPPER_PERCENTILE}th percentile truncation; the dashed line marks a weight of 1. ",
  "Extreme values and weighted effective sample sizes are reported in Table 2.")

TT_LEGEND_3 <- paste0(
  "Figure 3. Absolute standardized mean differences for prespecified baseline and time-varying confounders ",
  "before and after weighting at each treatment decision time. The vertical reference line at 0.10 is a ",
  "diagnostic threshold, not proof that exchangeability holds.")

# Supplementary sentence for the CCW and sequential routes (RULING-11). The
# spec's Figure 3 legend describes the MSM panel; on the cloned routes the panel
# is deliberately narrower and the legend has to say so.
TT_LEGEND_3_CLONED_SCOPE <- paste0(
  "On the clone-censor-weight and sequential-trial routes this panel is restricted to prespecified ",
  "baseline covariates at time zero, the only point at which the two assigned arms are comparable: ",
  "after time zero the arms differ in treatment by construction, so a difference in a ",
  "treatment-affected covariate reflects the assigned design rather than residual confounding, and ",
  "the censoring weights were never intended to remove it.")

TT_LEGEND_4 <- paste0(
  "Figure 4. Standardized cumulative incidence of {OUTCOME_LABEL} under {STRATEGY_A} and {STRATEGY_B} ",
  "through {HORIZON} {TIME_UNIT_PLURAL}. Shaded bands are {CI_LEVEL}% confidence intervals from ",
  "{BOOTSTRAP_REPLICATES} full-pipeline bootstrap samples resampled by {BOOTSTRAP_UNIT}. For ",
  "competing-risk estimands, curves are cumulative-incidence functions and do not use one minus ",
  "Kaplan-Meier.")

TT_LEGEND_5 <- paste0(
  "Figure 5. Prespecified sensitivity analyses for {PRIMARY_CONTRAST_LABEL}. The primary estimate uses ",
  "stabilized weights truncated at the {LOWER_PERCENTILE}th and {UPPER_PERCENTILE}th percentiles. ",
  "Sensitivities vary truncation, outcome-model time form, strategy feasibility, grace period when ",
  "applicable, and competing-event assumptions without changing labels after analysis.")

# ------------------------------------------------------------ table shells ---
tt_md_escape <- function(x) gsub("|", "/", as.character(x), fixed = TRUE)

tt_table1_protocol <- function(protocol, deviations) {
  g <- function(cp, cl) tt_md_escape(.tt_protocol_field(protocol, cp, cl))
  rows <- list(
    c("Eligibility criteria", g("eligibility", "target_trial_specification"),
      g("eligibility", "observational_mapping"), deviations[["eligibility"]]),
    c("Treatment strategies", g("strategies", "target_trial_specification"),
      g("strategies", "observational_mapping"), deviations[["strategies"]]),
    c("Assignment procedure", g("assignment", "target_trial_specification"),
      g("assignment", "observational_mapping"),
      "No random assignment; exchangeability is conditional on measured history."),
    c("Follow-up", g("follow_up", "target_trial_specification"),
      g("follow_up", "observational_mapping"), deviations[["follow_up"]]),
    c("Outcome", g("outcome", "target_trial_specification"),
      g("outcome", "observational_mapping"), deviations[["outcome"]]),
    c("Causal contrast", g("causal_contrast", "target_trial_specification"),
      g("causal_contrast", "observational_mapping"), deviations[["causal_contrast"]]),
    c("Analysis plan", g("analysis_plan", "target_trial_specification"),
      g("analysis_plan", "observational_mapping"), deviations[["analysis_plan"]]))
  c("Table 1. Target-trial protocol and observational mapping",
    "",
    "| Protocol component | Target-trial specification | Observational mapping | Deviation/limitation |",
    "|---|---|---|---|",
    vapply(rows, function(r) sprintf("| %s | %s | %s | %s |", r[1], r[2], r[3], tt_md_escape(r[4])),
           character(1)),
    "")
}

#' Table 2. The spec sec-10.10 shell has one "Kish ESS" column. It is split into
#' raw and truncated here because those are two different numbers and only the
#' pair answers "how much information did the extreme weights destroy" -- spec
#' sec 5.2 asks for diagnostics of raw AND truncated cumulative weights.
tt_table2_weights <- function(wsum) {
  hdr <- c("Table 2. Treatment/censoring weight diagnostics", "",
           "| Decision time | Unique individuals | Treated, n (%) | Weight mean (SD) | Median [P1, P99] | Maximum | Truncated, % | Kish ESS, raw | Kish ESS, truncated | Maximum weighted absolute SMD |",
           "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
  body <- vapply(seq_len(nrow(wsum)), function(i) {
    sprintf("| %s | %d | %d (%s) | %s (%s) | %s %s | %s | %s | %s | %s | %s |",
            wsum$decision_time[i], wsum$n_individuals[i], wsum$n_treated[i],
            tt_pct(wsum$pct_treated[i]), tt_num(wsum$weight_mean[i]), tt_num(wsum$weight_sd[i]),
            tt_num(wsum$weight_median[i]),
            tt_ci_bracket(wsum$weight_p1[i], wsum$weight_p99[i]),
            tt_num(wsum$weight_max[i]), tt_pct(wsum$pct_truncated[i]),
            tt_num(wsum$kish_ess_raw[i], 1), tt_num(wsum$kish_ess_truncated[i], 1),
            if (is.finite(wsum$max_weighted_smd[i])) tt_num(wsum$max_weighted_smd[i]) else "not estimable")
  }, character(1))
  c(hdr, body, "")
}

tt_table3_effects <- function(rows, ci_level, horizon, unit_plural) {
  hdr <- c(sprintf("Table 3. Standardized effects at %s %s", horizon, unit_plural), "",
           sprintf("| Contrast/strategy | Effect measure | Estimate | %s%% CI | P value | Original individuals | Events | Analysis |",
                   ci_level),
           "|---|---|---:|---:|---:|---:|---:|---|")
  body <- vapply(seq_len(nrow(rows)), function(i) {
    sprintf("| %s | %s | %s | %s to %s | %s | %d | %d | %s |",
            tt_md_escape(rows$label[i]), rows$measure[i], tt_num(rows$estimate[i]),
            tt_num(rows$ci_low[i]), tt_num(rows$ci_high[i]),
            if (is.na(rows$p_value[i])) "-" else tt_p_text(rows$p_value[i], ""),
            rows$n_unweighted[i], rows$n_events[i], rows$analysis[i])
  }, character(1))
  # C12: say how the interval and the P value relate
  note <- paste0("Note: percentile bootstrap CI; P from the bootstrap distribution ",
                 "(two-sided, 2 x the smaller tail of the bootstrap replicates beyond the null).")
  c(hdr, body, "", note, "")
}

# ------------------------------------------------------------------ figures --
#' Open a PNG then a PDF for the same plotting expression. Both devices are
#' explicit (MUST 29) and both carry an opaque white background so the figure is
#' legible in dark-mode viewers.
tt_render_figure <- function(png_path, pdf_path, draw, width = 8, height = 5.6, res = 300) {
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
    return(ms_content_base_save(png_path,pdf_path,draw,width,height,res))
  # cairo gives the best text rendering but is not guaranteed present in every
  # container image, and a headless Linux box has no X11 to fall back to, so the
  # device type is chosen from capabilities() rather than assumed.
  has_cairo <- isTRUE(capabilities("cairo"))
  if (has_cairo) {
    grDevices::png(png_path, width = width * res, height = height * res, res = res,
                   bg = "white", type = "cairo")
  } else {
    grDevices::png(png_path, width = width * res, height = height * res, res = res,
                   bg = "white")
  }
  tryCatch(draw(), error = function(e) { grDevices::dev.off(); stop(e) })
  grDevices::dev.off()
  if (has_cairo) {
    grDevices::cairo_pdf(pdf_path, width = width, height = height, bg = "white")
  } else {
    grDevices::pdf(pdf_path, width = width, height = height, bg = "white", onefile = FALSE)
  }
  tryCatch(draw(), error = function(e) { grDevices::dev.off(); stop(e) })
  grDevices::dev.off()
  invisible(c(png_path, pdf_path))
}

TT_COL_A <- "#1b6ca8"
TT_COL_B <- "#c8582a"
TT_COL_GREY <- "grey35"

#' Figure 1 -- cohort flow. A vertical spine of counts; no in-panel caption.
tt_fig_cohort_flow <- function(flow, title_txt) {
  draw <- function() {
    graphics::par(mar = c(0.6, 0.6, 2.6, 0.6), bg = "white")
    n <- nrow(flow)
    graphics::plot.new()
    graphics::plot.window(xlim = c(0, 1), ylim = c(0, n + 0.6))
    if(!ms_content_p1_active()) graphics::title(main = title_txt, cex.main = 1.05, col.main = "grey15", font.main = 1)
    for (i in seq_len(n)) {
      y <- n - i + 0.5
      graphics::rect(0.06, y - 0.34, 0.94, y + 0.34, col = "grey97", border = "grey55", lwd = 1.1)
      graphics::text(0.10, y, flow$stage[i], adj = c(0, 0.5), cex = 0.86, col = "grey15")
      graphics::text(0.90, y, format(flow$count[i], big.mark = ","), adj = c(1, 0.5), cex = 0.9,
                     font = 2, col = "grey10")
      if (i < n) graphics::arrows(0.5, y - 0.34, 0.5, y - 0.66, length = 0.06, col = "grey45")
    }
  }
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    attr(draw,"content_title") <- "";attr(draw,"content_caption") <- ""
    attr(draw,"content_axis_variables_verified") <- TRUE
    attr(draw,"content_reference") <- "Participant counts are arranged in analysis order."
  }
  draw
}

#' Figure 2 -- weight distribution by decision time, raw versus truncated.
tt_fig_weights <- function(wsum, lower_pct, upper_pct, unit_label, time_variable=NULL) {
  draw <- function() {
    graphics::par(mar = c(4.6, 5.2, 2.8, 1.2), bg = "white")
    k <- seq_len(nrow(wsum))
    ymax <- max(c(wsum$weight_p99, wsum$weight_p99_trunc, 1.2), na.rm = TRUE) * 1.15
    ymin <- min(c(wsum$weight_p1, wsum$weight_p1_trunc, 0.8), na.rm = TRUE) * 0.85
    graphics::plot(NA, xlim = c(0.5, nrow(wsum) + 0.5), ylim = c(ymin, ymax),
                   xlab = if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active() && !is.null(time_variable)) {
                     label <- ms_content_label(time_variable)
                     if(nzchar(.ms_content_state$meta[[time_variable]]$unit %||% "")) label else sprintf("%s (%s)",label,unit_label)
                   } else sprintf("Treatment decision time (%s)", unit_label),
                   ylab = if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) "Stabilized cumulative weight\nMedian and 1st-99th percentiles" else "Stabilized cumulative weight (median and P1-P99)",
                   xaxt = "n", bty = "l", cex.lab = 0.95, col.lab = "grey15")
    graphics::axis(1, at = k, labels = wsum$decision_time, cex.axis = 0.9)
    graphics::abline(h = 1, lty = 2, col = "grey55")
    # The 0.10 line on Figure 3 is labelled, so this one is too.
    graphics::text(nrow(wsum) + 0.45, 1, "Weight = 1", adj = c(1, -0.45), cex = 0.7,
                   col = "grey45")
    off <- 0.14
    graphics::segments(k - off, wsum$weight_p1, k - off, wsum$weight_p99, col = TT_COL_A, lwd = 2.2)
    graphics::points(k - off, wsum$weight_median, pch = 19, col = TT_COL_A, cex = 1.1)
    graphics::segments(k + off, wsum$weight_p1_trunc, k + off, wsum$weight_p99_trunc,
                       col = TT_COL_B, lwd = 2.2)
    graphics::points(k + off, wsum$weight_median_trunc, pch = 17, col = TT_COL_B, cex = 1.1)
    graphics::legend("topleft", bty = "n", cex = 0.82, title = "Weight version",
                     legend = c("Before truncation",
                                sprintf("After %s/%s percentile truncation",
                                        format(lower_pct), format(upper_pct))),
                     col = c(TT_COL_A, TT_COL_B), pch = c(19, 17), lwd = 2.2)
  }
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    attr(draw,"content_title") <- "";attr(draw,"content_caption") <- ""
    attr(draw,"content_reference") <- "The weight reference line is one; plotted ranges are percentiles, not confidence intervals."
    attr(draw,"content_variables") <- time_variable
  }
  draw
}

#' Figure 3 -- absolute SMD before and after weighting, by decision time.
#'
#' RULING-13. The y-axis labels are NOT resolved here. They are built by the
#' caller with the same publication-label resolver that writes
#' `balance_by_time.csv:variable_label`, and the resulting vector is handed to
#' the TT-26 scan before this function ever runs, so an axis and a display
#' column can never disagree with the prose or slip a raw source column name
#' past the guardrail (acceptance gate 2026-08-23, Blocker 1).
tt_fig_balance <- function(bal, row_labels) {
  draw <- function() {
    graphics::par(mar = c(4.6, 11.5, 2.8, 1.2), bg = "white")
    ord <- order(bal$decision_time, bal$variable)
    lab <- row_labels[ord]
    bal <- bal[ord, , drop = FALSE]
    n <- nrow(bal)
    xmax <- max(c(bal$smd_unweighted, bal$smd_weighted, 0.15), na.rm = TRUE) * 1.12
    graphics::plot(NA, xlim = c(0, xmax), ylim = c(0.4, n + 0.6),
                   xlab = "Absolute standardized mean difference",
                   ylab = "", yaxt = "n", bty = "l", cex.lab = 0.95, col.lab = "grey15")
    graphics::axis(2, at = seq_len(n), labels = lab, las = 1, cex.axis = 0.78, tick = FALSE)
    graphics::abline(v = 0.10, lty = 2, col = "grey45")
    graphics::segments(bal$smd_unweighted, seq_len(n), bal$smd_weighted, seq_len(n), col = "grey75")
    graphics::points(bal$smd_unweighted, seq_len(n), pch = 1, col = TT_COL_GREY, cex = 1.0)
    graphics::points(bal$smd_weighted, seq_len(n), pch = 19, col = TT_COL_A, cex = 1.0)
    graphics::legend("bottomright", bty = "n", cex = 0.82, title = "Weighting",
                     legend = c("Before weighting", "After weighting"),
                     col = c(TT_COL_GREY, TT_COL_A), pch = c(1, 19))
    graphics::mtext("0.10 diagnostic threshold", side = 3, at = 0.10, line = 0.2,
                    cex = 0.72, col = "grey45")
  }
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    attr(draw,"content_title") <- "";attr(draw,"content_caption") <- ""
    attr(draw,"content_reference") <- "The reference line marks an absolute standardized difference of 0.10."
    attr(draw,"content_variables") <- ms_content_variables(row_labels)
  }
  draw
}

#' Figure 4 -- standardized cumulative risk curves with bootstrap bands.
tt_fig_risk_curve <- function(curve, lab_a, lab_b, outcome_label, unit_plural, ci_level) {
  draw <- function() {
    graphics::par(mar = c(4.6, 5.4, 2.8, 1.2), bg = "white")
    ca <- curve[curve$strategy_label == lab_a, , drop = FALSE]
    cb <- curve[curve$strategy_label == lab_b, , drop = FALSE]
    ymax <- max(c(ca$ci_high, cb$ci_high, ca$risk, cb$risk), na.rm = TRUE) * 1.1
    ymax <- min(max(ymax, 0.05), 1)
    graphics::plot(NA, xlim = range(curve$time), ylim = c(0, ymax),
                   xlab = sprintf("Time since time zero (%s)", unit_plural),
                   ylab = sprintf("Standardized cumulative incidence of %s (%s%% CI)",
                                  outcome_label, ci_level),
                   bty = "l", cex.lab = 0.92, col.lab = "grey15")
    band <- function(cc, col) {
      ok <- is.finite(cc$ci_low) & is.finite(cc$ci_high)
      if (sum(ok) > 1L) {
        if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
          ms_content_ci_polygon(cc$time[ok],cc$ci_low[ok],cc$ci_high[ok],col=grDevices::adjustcolor(col,alpha.f=.18),border=NA)
        else graphics::polygon(c(cc$time[ok],rev(cc$time[ok])),c(cc$ci_low[ok],rev(cc$ci_high[ok])),
          col=grDevices::adjustcolor(col,alpha.f=.18),border=NA)
      }
    }
    band(ca, TT_COL_A); band(cb, TT_COL_B)
    graphics::lines(ca$time, ca$risk, col = TT_COL_A, lwd = 2.4)
    graphics::lines(cb$time, cb$risk, col = TT_COL_B, lwd = 2.4)
    graphics::legend("topleft", bty = "n", cex = 0.85, title = "Treatment strategy",
                     legend = c(lab_a, lab_b), col = c(TT_COL_A, TT_COL_B), lwd = 2.4)
  }
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    attr(draw,"content_title") <- "";attr(draw,"content_caption") <- ""
    attr(draw,"content_reference") <- "Absolute standardized cumulative incidence is displayed; no relative-effect null line is drawn."
    attr(draw,"content_variables") <- ms_content_variables(c(outcome_label,lab_a,lab_b))
  }
  draw
}

#' Figure 5 -- prespecified sensitivity analyses.
#'
#' RULING-9: drawn here rather than through `_shared/scripts/forest.R`. The
#' shared renderer's "subgroup" preset hard-codes two things this panel must not
#' have: a hyphen-separated confidence interval ("-0.077-0.076", which is
#' unreadable once an estimate is negative -- and every risk difference can be)
#' and an always-present "P for interaction" column, which is empty and
#' meaningless for a sensitivity ladder. `_shared` is read-only for this module,
#' so the panel is drawn locally with the suite's other conventions kept:
#' bracketed comma-separated intervals, a labelled reference line, Favours
#' labels under the axis, and a wrapped footnote. Recorded as an open issue.
tt_fig_sensitivity_forest <- function(sens, contrast_label, ci_level, favours, footnote, outcome_label = NULL) {
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) footnote <- ""
  draw <- function() {
    n <- nrow(sens)
    graphics::par(mar = c(0.4, 0.4, 0.4, 0.4), bg = "white")
    graphics::plot.new()
    foot_lines <- strwrap(footnote, width = 118)
    graphics::plot.window(xlim = c(0, 1),
                          ylim = c(-1.05 - 0.30 * length(foot_lines), n + 2.3))
    xr <- range(c(sens$ci_low, sens$ci_high, 0), na.rm = TRUE)
    pad <- diff(xr) * 0.08
    if (!is.finite(pad) || pad <= 0) pad <- 0.01
    xr <- c(xr[1] - pad, xr[2] + pad)
    L <- 0.015; Mlo <- 0.32; Mhi <- 0.70; R <- 0.715
    sx <- function(v) Mlo + (v - xr[1]) / diff(xr) * (Mhi - Mlo)
    ytop <- n + 1.55
    graphics::text(L, ytop, "Analysis", adj = c(0, 0.5), font = 2, cex = 0.86)
    graphics::text(R, ytop, sprintf("Risk difference (%s%% CI)", ci_level),
                   adj = c(0, 0.5), font = 2, cex = 0.86)
    graphics::segments(L, ytop - 0.5, 0.995, ytop - 0.5, col = "grey55")
    graphics::segments(sx(0), 0.95, sx(0), ytop - 0.7, lty = 2, col = "grey55")
    for (i in seq_len(n)) {
      y <- n - i + 1.6
      if (i %% 2L == 0L) {
        graphics::rect(L - 0.008, y - 0.44, 0.995, y + 0.44, col = "grey96", border = NA)
      }
      graphics::text(L, y, sens$analysis_label[i], adj = c(0, 0.5), cex = 0.82, col = "grey10")
      # An interval that was not estimated for this analysis is drawn as an
      # absent interval and printed as "not estimated" -- never borrowed from
      # another row (acceptance gate 2026-08-23, Major 1).
      has_ci <- is.finite(sens$ci_low[i]) && is.finite(sens$ci_high[i])
      if (has_ci) {
        lo <- max(sens$ci_low[i], xr[1]); hi <- min(sens$ci_high[i], xr[2])
        if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
          ms_content_ci_segments(lo,hi,y,transform=sx,col="grey25",lwd=1.6)
        else graphics::segments(sx(lo),y,sx(hi),y,col="grey25",lwd=1.6)
        graphics::segments(sx(lo), y - 0.14, sx(lo), y + 0.14, col = "grey25", lwd = 1.2)
        graphics::segments(sx(hi), y - 0.14, sx(hi), y + 0.14, col = "grey25", lwd = 1.2)
      }
      graphics::points(sx(sens$estimate[i]), y, pch = if (i == 1L) 18 else 19,
                       cex = if (i == 1L) 1.7 else 1.1, col = if (i == 1L) TT_COL_A else "grey20")
      graphics::text(R, y,
                     if (has_ci)
                       sprintf("%s %s", tt_num(sens$estimate[i]),
                               tt_ci_bracket(sens$ci_low[i], sens$ci_high[i]))
                     else sprintf("%s [interval not estimated]", tt_num(sens$estimate[i])),
                     adj = c(0, 0.5), cex = 0.82, col = "grey10")
    }
    ticks <- pretty(xr, n = 5)
    ticks <- ticks[ticks >= xr[1] & ticks <= xr[2]]
    graphics::segments(sx(xr[1]), 0.95, sx(xr[2]), 0.95, col = "grey25")
    graphics::segments(sx(ticks), 0.95, sx(ticks), 0.85, col = "grey25")
    graphics::text(sx(ticks), 0.70, formatC(ticks, format = "g"), cex = 0.74, col = "grey25")
    graphics::text(sx(mean(xr)), 0.30,
                   sprintf("Risk difference in %s (%s%% CI)",
                     if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active() && !is.null(outcome_label)) outcome_label else contrast_label, ci_level),
                   cex = 0.78, col = "grey15")
    graphics::arrows(sx(0), -0.05, sx(xr[1]), -0.05, length = 0.05, col = "grey45")
    graphics::arrows(sx(0), -0.05, sx(xr[2]), -0.05, length = 0.05, col = "grey45")
    # Anchored at the reference line and grown outward, so two long strategy
    # labels can never collide in the middle of the axis.
    graphics::text(sx(0) - 0.008, -0.36, favours[1], adj = c(1, 0.5), cex = 0.72, col = "grey35")
    graphics::text(sx(0) + 0.008, -0.36, favours[2], adj = c(0, 0.5), cex = 0.72, col = "grey35")
    for (j in seq_along(foot_lines)) {
      graphics::text(L, -0.85 - 0.30 * (j - 1), foot_lines[j], adj = c(0, 0.5), cex = 0.68,
                     col = "grey40")
    }
  }
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    attr(draw,"content_title") <- "";attr(draw,"content_caption") <- ""
    attr(draw,"content_reference") <- "The zero line denotes no risk difference."
    attr(draw,"content_variables") <- ms_content_variables(c(contrast_label,favours,outcome_label))
  }
  draw
}
