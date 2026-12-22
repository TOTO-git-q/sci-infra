#!/usr/bin/env Rscript
# selfctrl_testdata.R -- fixtures for the self-controlled smoke test.
#
# The recomputation anchors ride on the SCCS package's own bundled data and on
# the Armstrong 2014 London series shipped with the exemplar pack, so nothing
# numeric here is invented. Only the two synthetic fixtures -- the individual
# case-crossover series and the overlapping two-dose cohort -- are generated,
# and neither carries a published standard answer.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

# R-9: the assets directory is resolved ONCE, at source time, and cached.
# Resolving it lazily inside the accessor was a real defect: the caller may have
# changed the working directory by then (run_smoke_test.R deliberately moves to a
# neutral cwd), so a relative `--file=` no longer resolves and the London anchor
# silently vanished. Anything derived from a script's own location has to be
# frozen before anyone can setwd() out from under it.
.SC_PACK_ASSETS_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f[1], mustWork = FALSE)) else getwd()
  normalizePath(file.path(here, "..", "..", "..", "acceptance", "exemplars",
                          "self-controlled", "assets"), mustWork = FALSE)
})

#' Point the fixtures at the exemplar pack's assets directory explicitly.
#'
#' The caller knows where it was sourced from; this lets it say so rather than
#' letting the accessor re-derive it after a setwd().
sc_set_pack_assets <- function(here) {
  .SC_PACK_ASSETS_DIR <<- normalizePath(
    file.path(here, "..", "..", "..", "acceptance", "exemplars",
              "self-controlled", "assets"), mustWork = FALSE)
  invisible(.SC_PACK_ASSETS_DIR)
}

SC_PACK_ASSETS <- function() .SC_PACK_ASSETS_DIR

#' Write the SCCS package data sets the anchors need into `dir` as CSV.
sc_write_pkg_fixtures <- function(dir) {
  stopifnot(requireNamespace("SCCS", quietly = TRUE))
  e <- new.env()
  out <- list()
  for (ds in c("amdat", "itpdat", "nrtdat", "rotdat", "condat", "dtpdat",
               "hipdat", "gidat", "pmdat")) {
    utils::data(list = ds, package = "SCCS", envir = e)
    p <- file.path(dir, paste0(ds, ".csv"))
    utils::write.csv(get(ds, envir = e), p, row.names = FALSE)
    out[[ds]] <- p
  }
  out
}

#' `itpdat` with a synthetic two-level modifier attached, so the SCCS and SCRI
#' effect-modification branches have a column to stratify on. The modifier is
#' assigned at random and carries no signal: what is being tested is the
#' plumbing (a complete window block per stratum, and an interaction term that
#' really is the interaction term), not an effect.
sc_write_itp_modifier <- function(dir, seed = 20260828) {
  stopifnot(requireNamespace("SCCS", quietly = TRUE))
  e <- new.env()
  utils::data(list = "itpdat", package = "SCCS", envir = e)
  d <- get("itpdat", envir = e)
  set.seed(seed)
  d$sex <- sample(c("Female", "Male"), nrow(d), replace = TRUE)
  p <- file.path(dir, "itpdat_mod.csv")
  utils::write.csv(d, p, row.names = FALSE)
  p
}

#' The Armstrong 2014 London daily series, converted to CSV from the .dta that
#' the exemplar pack carries. Returns NULL when the asset is absent.
sc_write_london <- function(dir) {
  src <- file.path(SC_PACK_ASSETS(), "londondataset2002_2006.dta")
  if (!file.exists(src) || !requireNamespace("haven", quietly = TRUE)) return(NULL)
  d <- as.data.frame(haven::read_dta(src))
  d$date <- as.Date(d$date)
  d$ozone10 <- d$ozone / 10
  p <- file.path(dir, "london.csv")
  utils::write.csv(d, p, row.names = FALSE)
  p
}

#' A synthetic individual-level case-crossover fixture: 400 case days drawn
#' across one year, an exposure series with a weekly cycle, and a binary
#' modifier so the interaction ROR branch has something to estimate.
sc_write_individual_cc <- function(dir, seed = 20260828) {
  set.seed(seed)
  days <- seq(as.Date("2024-01-01"), as.Date("2024-12-31"), by = "day")
  expo <- round(20 + 8 * sin(seq_along(days) / 58) + stats::rnorm(length(days), 0, 4), 2)
  temp <- round(12 + 10 * sin(seq_along(days) / 58) + stats::rnorm(length(days), 0, 2), 2)
  ser <- data.frame(date = days, pm25 = expo, temperature = temp, stringsAsFactors = FALSE)
  # sample case days with probability rising in the exposure, so the fixture
  # carries a real signal rather than pure noise
  w <- exp(0.045 * (expo - mean(expo)))
  idx <- sample(seq_along(days), 400, replace = TRUE, prob = w / sum(w))
  cases <- data.frame(case_id = seq_len(400), event_date = days[idx],
                      sex = sample(c("Female", "Male"), 400, replace = TRUE),
                      stringsAsFactors = FALSE)
  pc <- file.path(dir, "cc_cases.csv"); ps <- file.path(dir, "cc_series.csv")
  utils::write.csv(cases, pc, row.names = FALSE)
  utils::write.csv(ser, ps, row.names = FALSE)
  list(cases = pc, series = ps)
}

#' A two-dose SCCS fixture in which every individual's second dose lands inside
#' the first dose's risk window, so the overlap interlock has to fire.
sc_write_overlap <- function(dir, seed = 20260828) {
  set.seed(seed)
  n <- 60
  d <- data.frame(
    case = seq_len(n),
    sta = 0, end = 730,
    dose1 = sample(100:300, n, replace = TRUE))
  d$dose2 <- d$dose1 + sample(10:25, n, replace = TRUE)   # inside a 0-42 window
  d$event <- d$dose1 + sample(1:400, n, replace = TRUE)
  d$event[d$event > d$end] <- d$end[1] - 1
  p <- file.path(dir, "overlap.csv")
  utils::write.csv(d, p, row.names = FALSE)
  p
}

#' The same shape but with the second dose comfortably clear of the first
#' dose's risk window, so the same interlock must NOT fire.
#'
#' A tenth of the events are placed exactly on the first dose's day, which is
#' what makes the three --day0 policies distinguishable: on data where no event
#' ever coincides with an exposure, excluding day 0 changes nothing and the flag
#' would look disconnected when it is merely inapplicable.
sc_write_no_overlap <- function(dir, seed = 20260828) {
  set.seed(seed + 1)
  n <- 200
  d <- data.frame(case = seq_len(n), sta = 0, end = 730,
                  dose1 = sample(100:200, n, replace = TRUE))
  d$dose2 <- d$dose1 + sample(200:300, n, replace = TRUE)
  d$event <- d$dose1 + sample(1:400, n, replace = TRUE)
  d$event[d$event > d$end] <- d$end[1] - 1
  on_day0 <- sample(seq_len(n), max(2L, round(n / 10)))
  d$event[on_day0] <- d$dose1[on_day0]
  p <- file.path(dir, "no_overlap.csv")
  utils::write.csv(d, p, row.names = FALSE)
  p
}
