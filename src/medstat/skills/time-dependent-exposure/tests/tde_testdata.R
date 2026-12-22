# tde_testdata.R -- self-contained synthetic data for the
# time-dependent-exposure smoke test. No network, no bundled data file.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Three generators:
#   tde_make_icu_cohort()  -- an ICU-style cohort with admission, an
#                             irreversible complication onset that can occur
#                             after admission, discharge alive, and in-hospital
#                             death. This is the workhorse fixture: large
#                             enough for every route (landmarks, risk-set
#                             matching, cLOS, PAF) to be supported.
#   tde_make_tvc_history() -- the long-format measured history of the declared
#                             time-varying confounders for that cohort, one row
#                             per (stay, day). The causal PAF branch needs a
#                             confounder that actually updates within a
#                             patient; a single baseline value per stay is
#                             refused by TD-17b.
#   tde_immortal_trap()    -- the normative literal of spec sec 11.1.
#   tde_collapsed_exit()   -- the normative literal of spec sec 11.2.

#' Synthetic ICU cohort.
#'
#' Generating mechanism (deliberately simple and fully documented so the smoke
#' test can assert behaviour rather than optimizer digits):
#'   * admission at calendar day 0 for every stay (one index stay per patient);
#'   * a hospital-acquired complication arrives with a constant daily hazard
#'     among patients still admitted and unexposed, so its onset is genuinely
#'     internal and time-dependent;
#'   * while unexposed, discharge alive is common and death is rare;
#'   * after the complication, the death hazard rises and the discharge hazard
#'     falls, which is the ICU pattern the module exists to analyse and the
#'     pattern that makes a naive "ever exposed" baseline model look protective;
#'   * a fixed administrative horizon censors the remainder.
tde_make_icu_cohort <- function(n = 400, seed = 20260823, horizon = 30,
                                p_day0 = 0.03, date_style = FALSE) {
  set.seed(seed)
  age <- round(stats::rnorm(n, 64, 12))
  sex <- factor(sample(c("Female", "Male"), n, replace = TRUE), levels = c("Female", "Male"))
  sofa <- round(pmax(0, pmin(20, stats::rnorm(n, 6, 3))))
  lactate <- round(pmax(0.5, stats::rnorm(n, 2.2, 1.0)), 1)
  # baseline_severity is an admission severity score of its own, correlated
  # with the day-0 SOFA but NOT a copy of it. It used to be literally the same
  # vector, so the causal-PAF denominator model fitted one variable twice and
  # the weights were degenerate by construction (gate major 6).
  baseline_severity <- round(pmax(0, pmin(40, 2.2 * sofa + stats::rnorm(n, 4, 3))))
  severity <- 0.055 * (age - 64) / 12 + 0.09 * (sofa - 6) / 3

  h_onset <- 0.055 * exp(0.35 * severity)
  h_death0 <- 0.010 * exp(0.60 * severity)
  h_disch0 <- 0.130 * exp(-0.30 * severity)
  h_death1 <- 0.075 * exp(0.60 * severity)
  h_disch1 <- 0.050 * exp(-0.30 * severity)

  t_onset <- rep(NA_real_, n); t_exit <- rep(NA_real_, n); code <- rep(0L, n)
  for (i in seq_len(n)) {
    if (stats::runif(1) < p_day0) {
      onset <- 0
    } else {
      onset <- stats::rexp(1, h_onset[i])
    }
    t0_death <- stats::rexp(1, h_death0[i]); t0_disch <- stats::rexp(1, h_disch0[i])
    t0 <- min(t0_death, t0_disch)
    if (onset < t0) {
      # complication happens first; the post-complication clock restarts there
      t1 <- onset + min(stats::rexp(1, h_death1[i]), stats::rexp(1, h_disch1[i]))
      died <- (t1 - onset) == min(t1 - onset)
      d1 <- stats::rexp(1, h_death1[i]); s1 <- stats::rexp(1, h_disch1[i])
      t1 <- onset + min(d1, s1); died <- d1 < s1
      t_onset[i] <- onset
      t_exit[i] <- t1; code[i] <- if (died) 1L else 2L
    } else {
      t_exit[i] <- t0; code[i] <- if (t0_death < t0_disch) 1L else 2L
    }
    if (t_exit[i] > horizon) { t_exit[i] <- horizon; code[i] <- 0L }
    if (!is.na(t_onset[i]) && t_onset[i] >= t_exit[i]) t_onset[i] <- NA_real_
  }
  # round to a plausible EHR resolution but never let onset land exactly on exit
  t_exit <- round(t_exit, 2); t_onset <- round(t_onset, 2)
  bad <- !is.na(t_onset) & t_onset >= t_exit
  t_onset[bad] <- NA_real_
  tie <- !is.na(t_onset) & abs(t_onset - t_exit) < 1e-9
  t_onset[tie] <- NA_real_
  t_exit[t_exit <= 0] <- 0.5

  d <- data.frame(stay_id = sprintf("ICU%04d", seq_len(n)),
                  admission_time = 0, exit_time = t_exit, complication_time = t_onset,
                  exit_status = code, age = age, sex = sex,
                  baseline_severity = baseline_severity, sofa = sofa, lactate = lactate,
                  stringsAsFactors = FALSE)
  if (date_style) {
    origin <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC")
    d$admission_time <- format(origin, "%Y-%m-%d %H:%M:%S")
    d$exit_time <- format(origin + d$exit_time * 86400, "%Y-%m-%d %H:%M:%S")
    d$complication_time <- ifelse(is.na(t_onset), NA_character_,
                                  format(origin + t_onset * 86400, "%Y-%m-%d %H:%M:%S"))
  }
  d
}

#' Long-format measured history of the declared time-varying confounders, in
#' the shape --tvc-data expects: the id column, a numeric `time` in the declared
#' --time-unit since admission, and one column per confounder. Day 0 repeats the
#' admission value in the wide cohort; afterwards SOFA and lactate drift down
#' while the patient is uncomplicated and up once the complication has arrived,
#' which is the confounder path the censor-at-exposure weights exist to model.
tde_make_tvc_history <- function(cohort, seed = 20260824) {
  set.seed(seed)
  out <- vector("list", nrow(cohort))
  for (i in seq_len(nrow(cohort))) {
    days <- seq(0, floor(cohort$exit_time[i]))
    if (!length(days)) days <- 0
    ons <- cohort$complication_time[i]
    sv <- numeric(length(days)); lv <- numeric(length(days))
    s <- cohort$sofa[i]; l <- cohort$lactate[i]
    for (k in seq_along(days)) {
      if (k > 1) {
        drift <- if (!is.na(ons) && days[k] >= ons) 0.55 else -0.18
        s <- max(0, min(20, s + drift + stats::rnorm(1, 0, 0.7)))
        l <- max(0.3, min(15, l + 0.25 * drift + stats::rnorm(1, 0, 0.3)))
      }
      sv[k] <- round(s); lv[k] <- round(l, 1)
    }
    out[[i]] <- data.frame(stay_id = cohort$stay_id[i], time = days,
                           sofa = sv, lactate = lv, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

#' Normative literal, spec sec 11.1 (copied verbatim).
tde_immortal_trap <- function() {
  immortal_trap <- data.frame(
    id = 1:20,
    end = c(6, 7, 8, 9, 10, 11, 12, 12, 12, 12,
            1, 2, 3, 4, 4.5, 9, 8, 10, 11, 12),
    status = c(rep(1, 6), rep(2, 4), rep(1, 6), rep(2, 4)),
    onset = c(rep(5, 10), rep(NA_real_, 10)),
    age = c(61, 58, 70, 64, 55, 67, 72, 59, 63, 66,
            62, 60, 69, 65, 57, 68, 71, 56, 64, 67),
    sex = factor(rep(c("Female", "Male"), 10),
                 levels = c("Female", "Male")),
    admission = 0,
    stringsAsFactors = FALSE
  )
  immortal_trap
}

#' Normative literal, spec sec 11.2 (copied verbatim).
tde_collapsed_exit <- function() {
  collapsed_exit <- data.frame(
    id = sprintf("S%02d", 1:12),
    admission = rep(0, 12),
    end = c(2, 3, 4, 5, 6, 7, 3, 4, 6, 8, 9, 10),
    onset = c(0, 1, 2, NA, NA, 3, NA, 2, NA, 4, NA, 5),
    exit = rep(1L, 12),
    severity = c(4, 6, 5, 7, 3, 8, 4, 5, 6, 7, 4, 8),
    stringsAsFactors = FALSE
  )
  collapsed_exit
}

#' A four-state fixture with enough replication for the state-probability and
#' bootstrap assertions of spec sec 11.3 item 6.
tde_make_replicated_four_state <- function(reps = 12) {
  base <- tde_collapsed_exit()
  out <- do.call(rbind, lapply(seq_len(reps), function(k) {
    b <- base
    b$id <- sprintf("%s_%02d", b$id, k)
    b$end <- b$end + (k %% 3)
    b$exit <- rep(c(1L, 2L, 2L, 1L, 2L, 2L, 1L, 2L, 2L, 1L, 2L, 2L), length.out = nrow(b))
    b
  }))
  out$onset[!is.na(out$onset) & out$onset >= out$end] <- NA_real_
  out
}

#' A cohort whose exposure effect on death is huge for the first three days and
#' absent afterwards. Used to fire TD-10 (MS_PH_VIOLATION) deterministically:
#' the counting-process exposure coefficient is strongly non-proportional
#' (scaled Schoenfeld chi-square around 79 on 1 df under seed 4242).
tde_make_nonph_cohort <- function(n = 400, seed = 4242) {
  set.seed(seed)
  exposed <- rep(c(TRUE, FALSE), each = n / 2)
  onset <- ifelse(exposed, 1, NA_real_)
  tt <- numeric(n); st <- integer(n)
  for (i in seq_len(n)) {
    if (exposed[i]) {
      if (stats::runif(1) < 0.6) { tt[i] <- stats::runif(1, 1.05, 3); st[i] <- 1L }
      else { tt[i] <- stats::runif(1, 12, 30); st[i] <- if (stats::runif(1) < 0.2) 1L else 2L }
    } else {
      tt[i] <- stats::runif(1, 1.5, 30)
      st[i] <- if (stats::runif(1) < 0.30) 1L else 2L
    }
  }
  data.frame(stay_id = sprintf("N%04d", seq_len(n)), admission_time = 0,
             exit_time = round(tt, 2), complication_time = onset, exit_status = st,
             age = round(stats::rnorm(n, 64, 12)), stringsAsFactors = FALSE)
}

#' Write a labels CSV covering every reader-facing variable of the ICU cohort.
tde_write_labels <- function(path) {
  lf <- data.frame(
    variable = c("complication_time", "age", "sex", "baseline_severity", "sofa",
                 "lactate", "admission_time", "exit_time", "stay_id", "severity", "onset"),
    label = c("ICU-acquired bloodstream infection", "Age at admission, years", "Sex",
              "Admission severity score", "SOFA score", "Serum lactate, mmol/L",
              "ICU admission", "ICU exit", "ICU stay", "Illness severity score",
              "ICU-acquired complication"),
    stringsAsFactors = FALSE)
  utils::write.csv(lf, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}
