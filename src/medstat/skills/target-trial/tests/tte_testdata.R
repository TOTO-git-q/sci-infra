# tte_testdata.R -- synthetic longitudinal fixtures for the target-trial module.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Nothing here is clinical. Two fixtures are provided:
#
# 1. tt_make_longitudinal() -- a DETERMINISTIC generator (no RNG, no network, no
#    installed external data, spec sec 12) producing a person-period frame with
#    treatment reconsidered at >= 3 decision times and genuine
#    treatment-confounder feedback: current severity drives the treatment
#    decision, and treatment in one interval lowers severity in the next while
#    withholding treatment raises it. Severity therefore is simultaneously a
#    confounder of the next decision AND a consequence of the previous one --
#    exactly the structure that makes baseline-only adjustment wrong and the
#    longitudinal weight route necessary.
#
# 2. tt_syn_spec() -- the fixture written verbatim in P3-target-trial.md sec 12.
#    NOTE: at day 2 that pattern gives every subject treatment = 1, so it has no
#    observed treatment support in the day-2 risk set. It is therefore used as
#    the module's TT-11 (MS_POSITIVITY_VIOLATION) fixture -- the spec's own
#    named fixture for TT-11 is "make all treatment 1 on day 2", which the
#    verbatim core pattern already satisfies.

#' A deterministic pseudo-uniform value in (0, 1) for the triple
#' (subject, period, stream). No RNG is used anywhere in this file: spec sec 12
#' forbids random clinical values in the fixtures, and a fixture that depends on
#' R's RNG stream is not reproducible across R versions. The construction is an
#' index mix followed by four rounds of a quadratic-plus-linear map modulo a
#' 24-bit prime, in exact double arithmetic, so it is bit-identical on every
#' platform.
#'
#' The map has to be NONLINEAR, and that is the whole point of this comment.
#' Two earlier versions were linear -- an additive-recurrence lattice
#' frac(i*alpha + k*beta), then a Lehmer/MINSTD chain -- and both silently
#' failed in the same way: a linear map turns the constant offset that separates
#' one stream from the next into a constant rotation, so the treatment draw and
#' the vasopressor draw for the same subject-period were deterministic functions
#' of each other. In the generated fixture that produced vasopressor = 1
#' implying treatment = 1 exactly, i.e. perfect separation in the treatment
#' model, and before that a fixture in which no correctly specified propensity
#' model could balance the covariates after period 0 (absolute standardized mean
#' difference 0.44 at decision time 2 when fitted with the exact data-generating
#' model). Cross-stream and cross-period correlations of the map below are all
#' under 0.06 at n = 600.
.tt_u <- function(i, k, stream) {
  m <- 16777213
  h <- (i * 7919 + (k + 1) * 104729 + stream * 1299709) %% m
  for (r in 1:4) h <- ((h * h) %% m + (h * 48271) %% m + 12345 * r) %% m
  (h + 0.5) / m
}

#' Deterministic longitudinal fixture with treatment-confounder feedback.
#'
#' Structure. Severity at the start of an interval drives that interval's
#' treatment decision (through a logistic assignment model), and the treatment
#' taken in an interval lowers severity in the next interval while withholding
#' it raises severity. Severity is therefore simultaneously a confounder of the
#' next decision and a consequence of the previous one, which is precisely the
#' feedback that makes baseline-only adjustment wrong. Outcome, competing-event
#' and censoring hazards are generated from the same severity/treatment
#' history, so the confounding is real rather than decorative.
#'
#' @param n_subjects number of original individuals.
#' @param n_periods  decision times per individual (>= 3).
#' @param competing  generate competing events.
#' @param censor     generate natural loss to follow-up.
tt_make_longitudinal <- function(n_subjects = 400L, n_periods = 5L,
                                 competing = TRUE, censor = TRUE) {
  stopifnot(n_periods >= 3L, n_subjects >= 20L)
  expit <- function(x) 1 / (1 + exp(-x))
  rows <- list()
  for (i in seq_len(n_subjects)) {
    severity <- 1L + ((i * 3L) %% 5L)             # 1..5 at time zero
    baseline_score <- 1 + (i %% 3L)
    older <- as.integer(i %% 2L == 0L)
    age_group <- if (older == 1L) "older" else "younger"
    site <- c("A", "B", "C")[1L + (i %% 3L)]
    a_lag <- 0L
    ended <- FALSE
    for (k in seq_len(n_periods) - 1L) {
      if (ended) break
      # vasopressor is correlated with severity but not a deterministic
      # function of it: a confounder that is collinear with another confounder
      # produces quasi-separation in the per-decision-time weight models, which
      # is a fixture artefact rather than the structure under test.
      vaso <- as.integer(.tt_u(i, k, 3L) < expit(-2.60 + 0.55 * severity))
      p_treat <- expit(-1.90 + 0.58 * severity + 0.45 * vaso + 0.30 * older +
                         0.18 * baseline_score + 0.40 * a_lag)
      treat <- as.integer(.tt_u(i, k, 1L) < p_treat)
      h_y <- expit(-4.25 + 0.42 * severity + 0.35 * vaso - 0.55 * treat +
                     0.18 * baseline_score)
      y <- as.integer(.tt_u(i, k, 2L) < h_y)
      cmp <- 0L
      cen <- 0L
      if (competing && y == 0L) {
        h_c <- expit(-4.10 + 0.16 * severity)
        cmp <- as.integer(.tt_u(i, k, 5L) < h_c)
      }
      if (censor && y == 0L && cmp == 0L) {
        cen <- as.integer(.tt_u(i, k, 4L) < 0.020)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        patient_id = sprintf("p%03d", i),
        day_start = k, day_stop = k + 1L,
        eligible_flag = as.integer(k == 0L),
        age_group = age_group,
        baseline_score = baseline_score,
        daily_severity = severity,
        vasopressor = vaso,
        ventilation_flag = treat,
        death_28d = y,
        lost_followup = cen,
        discharge_alive = cmp,
        site = site,
        stringsAsFactors = FALSE)
      if (y == 1L || cmp == 1L || cen == 1L) ended <- TRUE
      drift <- if (.tt_u(i, k, 2L) > 0.65) 1L else 0L
      severity <- max(1L, min(6L, severity + (if (treat == 1L) -1L else 1L) + drift - 1L * drift * treat))
      a_lag <- treat
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Low-effective-sample-size fixture: a small cohort in which treatment is
#' almost fully explained by severity, so a handful of subjects carry cumulative
#' weights in the thousands and the Kish effective sample size collapses below
#' the max(20, 10 percent of subjects) floor. Realized probabilities stay above
#' the 0.001 operating floor so that TT-15 fires rather than TT-13.
tt_make_low_ess <- function(n_subjects = 24L, n_periods = 3L) {
  expit <- function(x) 1 / (1 + exp(-x))
  rows <- list()
  for (i in seq_len(n_subjects)) {
    severity <- 1L + ((i * 3L) %% 5L)
    baseline_score <- 1 + (i %% 3L)
    older <- as.integer(i %% 2L == 0L)
    site <- c("A", "B")[1L + (i %% 2L)]
    for (k in seq_len(n_periods) - 1L) {
      vaso <- as.integer(severity >= 4L)
      p_treat <- expit(-3.90 + 1.55 * severity)
      treat <- as.integer(.tt_u(i, k, 1L) < p_treat)
      rows[[length(rows) + 1L]] <- data.frame(
        patient_id = sprintf("p%03d", i), day_start = k, day_stop = k + 1L,
        eligible_flag = as.integer(k == 0L),
        age_group = if (older == 1L) "older" else "younger",
        baseline_score = baseline_score, daily_severity = severity,
        vasopressor = vaso, ventilation_flag = treat,
        death_28d = as.integer(k == n_periods - 1L && (i %% 2L) == 0L),
        lost_followup = 0L, discharge_alive = 0L, site = site,
        stringsAsFactors = FALSE)
      severity <- max(1L, min(6L, severity + (if (treat == 1L) -1L else 1L)))
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Crossing-hazards variant: treatment lowers the outcome hazard in the first
#' two periods and raises it afterwards, so a single proportional-hazards
#' summary is not supportable. Used to fire TT-23.
tt_make_crossing <- function(n_subjects = 400L, n_periods = 5L) {
  expit <- function(x) 1 / (1 + exp(-x))
  rows <- list()
  for (i in seq_len(n_subjects)) {
    severity <- 1L + ((i * 3L) %% 5L)
    baseline_score <- 1 + (i %% 3L)
    older <- as.integer(i %% 2L == 0L)
    age_group <- if (older == 1L) "older" else "younger"
    site <- c("A", "B", "C")[1L + (i %% 3L)]
    a_lag <- 0L
    ended <- FALSE
    for (k in seq_len(n_periods) - 1L) {
      if (ended) break
      vaso <- as.integer(.tt_u(i, k, 3L) < expit(-2.60 + 0.55 * severity))
      p_treat <- expit(-1.90 + 0.58 * severity + 0.45 * vaso + 0.30 * older +
                         0.18 * baseline_score + 0.40 * a_lag)
      treat <- as.integer(.tt_u(i, k, 1L) < p_treat)
      eff <- if (k <= 1L) -1.60 else 1.60
      h_y <- expit(-3.60 + 0.30 * severity + eff * treat)
      y <- as.integer(.tt_u(i, k, 2L) < h_y)
      rows[[length(rows) + 1L]] <- data.frame(
        patient_id = sprintf("p%03d", i), day_start = k, day_stop = k + 1L,
        eligible_flag = as.integer(k == 0L), age_group = age_group,
        baseline_score = baseline_score, daily_severity = severity,
        vasopressor = vaso, ventilation_flag = treat, death_28d = y,
        lost_followup = 0L, discharge_alive = 0L, site = site,
        stringsAsFactors = FALSE)
      if (y == 1L) ended <- TRUE
      drift <- if (.tt_u(i, k, 4L) > 0.65) 1L else 0L
      severity <- max(1L, min(6L, severity + (if (treat == 1L) -1L else 1L) + drift - 1L * drift * treat))
      a_lag <- treat
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Recurring-eligibility variant for the sequential-trial route: eligibility is
#' reassessed at the first two decision times.
tt_make_sequential <- function(...) {
  d <- tt_make_longitudinal(...)
  d$eligible_flag <- as.integer(d$day_start %in% c(0L, 1L))
  d
}

#' The verbatim fixture of P3-target-trial.md section 12 (see the header note:
#' this is the module's TT-11 fixture).
tt_syn_spec <- function() {
  pattern_severity <- c(
    2, 4, 3, 2,  3, 5, 3, 2,  1, 2, 2, 1,  4, 6, 4, 3,  2, 3, 2, 1
  )
  pattern_treatment <- c(
    0, 1, 1, 0,  0, 1, 1, 1,  0, 0, 1, 0,  1, 1, 1, 1,  0, 0, 1, 0
  )
  pattern_pressor <- c(
    0, 1, 0, 0,  0, 1, 1, 0,  0, 0, 0, 0,  1, 1, 1, 0,  0, 1, 0, 0
  )
  data.frame(
    patient_id = rep(sprintf("p%02d", 1:30), each = 4),
    day_start = rep(0:3, times = 30),
    day_stop = rep(1:4, times = 30),
    eligible_flag = rep(c(1L, 0L, 0L, 0L), times = 30),
    age_group = rep(rep(c("younger", "older"), each = 4), length.out = 120),
    baseline_score = rep(rep(c(1, 2, 3, 2, 1), each = 4), times = 6),
    daily_severity = rep(pattern_severity, times = 6),
    vasopressor = rep(pattern_pressor, times = 6),
    ventilation_flag = rep(pattern_treatment, times = 6),
    death_28d = as.integer(
      rep(sprintf("p%02d", 1:30), each = 4) %in%
        sprintf("p%02d", c(1:12, 16:23)) & rep(0:3, times = 30) == 3
    ),
    lost_followup = 0L,
    discharge_alive = as.integer(
      rep(sprintf("p%02d", 1:30), each = 4) %in% sprintf("p%02d", 24:30) &
        rep(0:3, times = 30) == 3
    ),
    site = rep(rep(c("A", "B"), each = 4), length.out = 120),
    stringsAsFactors = FALSE
  )
}

# --------------------------------------------------------- protocol fixture --
#' The seven-component protocol table. Mutations for the QC fireability matrix
#' are applied to the returned data.frame by the smoke test.
tt_protocol_df <- function(grace_days = 0L, time_zero_eligibility = 0L,
                           competing_mapping = "competing_risk",
                           strategies_spec = NULL) {
  if (is.null(strategies_spec)) {
    strategies_spec <- sprintf(
      "Strategy A: start ventilation by decision time %d and continue it; Strategy B: no ventilation at any decision time. Adherence tolerance 0 intervals.",
      grace_days)
  }
  data.frame(
    component_id = c("eligibility", "strategies", "assignment", "follow_up",
                     "outcome", "causal_contrast", "analysis_plan"),
    target_trial_specification = c(
      "Adults admitted to the unit, not ventilated before day 0, alive at day 0.",
      strategies_spec,
      "Individuals would be assigned to one strategy at day 0 with equal probability.",
      "Follow-up starts at day 0 and ends at day 5, at death, at discharge alive, or at loss to follow-up.",
      "All-cause death within 5 days of day 0.",
      "Per-protocol contrast of sustained adherence to each strategy; 5-day cumulative risk and risk difference.",
      "Marginal structural model with stabilized longitudinal treatment and censoring weights; weighted pooled logistic outcome model; full-pipeline subject-level bootstrap."),
    # The observational_mapping column is reproduced VERBATIM into Table 1 of
    # the drafted report (RULING-6 exempts Table 1 from the TT-26 scan because
    # the mapping IS the audit record). It must therefore be written in
    # publication English, not in database field names -- every exemplar
    # protocol table in acceptance/exemplars/target-trial.md does. The
    # machine-readable `key=value` tokens the protocol gate reads (`time_zero=`,
    # `competing_event=`) are the only non-prose content and they name protocol
    # concepts, not source columns. Acceptance gate 2026-08-23, Major 6.
    observational_mapping = c(
      sprintf("time_zero=%d; eligibility is assessed on the day-0 record; look-back window 0 days; no missing values permitted.",
              time_zero_eligibility),
      "time_zero=0; invasive ventilation status is observed once per day; decision times day 0 through day 4; deviation = the first day on which the observed status contradicts the assigned strategy.",
      "time_zero=0; exchangeability is emulated with age group, baseline severity score, daily severity score, and the use of vasopressors.",
      if (nzchar(competing_mapping))
        sprintf("time_zero=0; each record bounds one day of follow-up; maximum horizon 5 days; loss to follow-up censors; competing_event=%s.",
                competing_mapping)
      else
        "time_zero=0; each record bounds one day of follow-up; maximum horizon 5 days; loss to follow-up censors.",
      "Death within 5 days of day 0 marks the event interval; discharge alive is the competing event.",
      "Estimand: per-protocol sustained strategy contrast at 5 days on the absolute risk scale; hazard ratio is secondary.",
      "Adjustment set: age group, baseline severity score, daily severity score, and the use of vasopressors; clustering on the individual; percentile bootstrap; complete-case."),
    rationale = c(
      "Aligns eligibility with the assignment moment so that no immortal time is created.",
      "Both strategies are executable from the recorded daily treatment status.",
      "No random assignment is available; exchangeability must be conditional on the recorded history.",
      "The horizon matches the clinical question and the administrative data window.",
      "Death is the clinically relevant endpoint and is completely ascertained in the source records.",
      "Absolute risk is the decision-relevant scale for this comparison.",
      "Time-varying confounding by severity requires longitudinal weights rather than baseline adjustment."),
    source_or_owner = rep("Study protocol v1, clinical lead", 7L),
    stringsAsFactors = FALSE)
}

# ------------------------------------------------------------ config text ----
tt_config_text <- function(route = "msm", replicates = 1000L, grace_value = NULL,
                           strategy_a_rule = "always_treat",
                           strategy_a_type = "static",
                           strategy_b_rule = "never_initiate",
                           competing_action = "competing_risk",
                           extra = character(0)) {
  lines <- c(
    "analysis_id: icu_daily_tte_v1",
    sprintf("route: %s", route),
    "id: patient_id",
    "time_start: day_start",
    "time_stop: day_stop",
    "eligible: eligible_flag",
    "treatment: ventilation_flag",
    "outcome_event: death_28d",
    "censor_event: lost_followup",
    "competing_event: discharge_alive",
    "site: site",
    "baseline_covariates: [age_group, baseline_score]",
    "time_varying_confounders: [daily_severity, vasopressor]",
    "publication_labels:",
    "  ventilation_flag: Invasive ventilation",
    "  death_28d: 5-day mortality",
    "  daily_severity: Daily severity score",
    "  vasopressor: Vasopressor use",
    "  age_group: Age group",
    "  baseline_score: Baseline severity score",
    "  patient_id: Patient",
    "  day_start: Day",
    "  day_stop: Day end",
    "  eligible_flag: Eligible at time zero",
    "  lost_followup: Loss to follow-up",
    "  discharge_alive: Discharge alive",
    "estimand:",
    "  population: Eligible adults in the unit",
    "  horizon: 5",
    "  time_unit: day",
    "  contrast: per_protocol",
    "  primary_measures: [risk, risk_difference]",
    sprintf("competing_event_action: %s", competing_action),
    "weighting:",
    "  stabilized: true",
    "  truncation_lower: 0.01",
    "  truncation_upper: 0.99",
    "outcome_model:",
    "  type: pooled_logistic",
    "  time_terms: [time, time_squared]",
    "bootstrap:",
    sprintf("  replicates: %d", as.integer(replicates)),
    "  confidence_level: 0.95",
    "sensitivity:",
    "  truncation: [[0.005, 0.995], [0.025, 0.975]]",
    "strategies:",
    "  sustained_ventilation:",
    "    label: Sustained invasive ventilation",
    sprintf("    type: %s", strategy_a_type),
    sprintf("    rule: %s", strategy_a_rule))
  if (!is.null(grace_value)) {
    lines <- c(lines,
               sprintf("    grace_value: %s", format(grace_value)),
               "    grace_unit: day")
  }
  lines <- c(lines,
    "    adherence_tolerance: 0",
    "    clinical_rationale: Sustained ventilation from time zero is the guideline-consistent strategy.",
    "  no_ventilation:",
    "    label: No invasive ventilation",
    "    type: never",
    sprintf("    rule: %s", strategy_b_rule),
    "    adherence_tolerance: 0",
    "    clinical_rationale: Withholding ventilation is the comparator of clinical interest.")
  c(lines, extra)
}

#' Write the three input files for one scenario and return their paths.
tt_write_inputs <- function(dir, data = NULL, protocol = NULL, config_lines = NULL) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  if (is.null(data)) data <- tt_make_longitudinal()
  if (is.null(protocol)) protocol <- tt_protocol_df()
  if (is.null(config_lines)) config_lines <- tt_config_text()
  dp <- file.path(dir, "longitudinal.csv")
  pp <- file.path(dir, "protocol.csv")
  cp <- file.path(dir, "target_trial.yml")
  utils::write.csv(data, dp, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  utils::write.csv(protocol, pp, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  con <- file(cp, open = "wb")
  writeLines(config_lines, con, useBytes = TRUE)
  close(con)
  list(data = dp, protocol = pp, config = cp)
}
