#!/usr/bin/env Rscript
# run_verified.R -- sample-size independent numerical oracle (see REFERENCE.md).
## ---- shared verified-test preamble (copied verbatim into each module; the
## ---- convention forbids a _shared dependency for this runner) -------------
here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- normalizePath(file.path(here, "..", "..", "scripts"), mustWork = TRUE)
data_dir <- file.path(here, "data")
n_fail <- 0L; n_check <- 0L
.q <- function(x) if (.Platform$OS.type == "windows") shQuote(x, type = "cmd") else shQuote(x)
vcheck <- function(case_id, quantity, got, expected, tol) {
  got <- suppressWarnings(as.numeric(got)[1])
  ok <- length(got) == 1 && is.finite(got) && abs(got - expected) <= tol
  n_check <<- n_check + 1L
  if (!ok) n_fail <<- n_fail + 1L
  cat(sprintf("VERIFIED %s %s %s got=%s expected=%s tol=%s\n", case_id, quantity,
              if (ok) "ok" else "FAIL", format(got, digits = 10),
              format(expected, digits = 10), format(tol)))
  invisible(ok)
}
run_engine <- function(script, args, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  rs <- file.path(R.home("bin"), "Rscript")
  res <- suppressWarnings(system2(rs, c(.q(file.path(scripts_dir, script)), args),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  if (!is.null(st) && st != 0) {
    cat(tail(res, 25), sep = "\n")
    cat(sprintf("VERIFIED engine_run %s FAIL got=exit_%s expected=0 tol=0\n", script, st))
    quit(status = 1)
  }
  invisible(res)
}
finish <- function() {
  cat(sprintf("VERIFIED summary %d checks, %d failed\n", n_check, n_fail))
  if (n_fail > 0L || n_check == 0L) quit(status = 1)
  quit(status = 0)
}
## ---------------------------------------------------------------------------

# R base power.t.test solves the noncentral-t power equation independently of
# the engine's pwr::pwr.t.test path. The group count is rounded upward.
out <- file.path(tempdir(), "verified_sample_size_mean")
run_engine("run_samplesize.R", c("--design", "mean_2sample", "--mean1", "0",
  "--mean2", "0.5", "--sd", "1", "--alpha", "0.05", "--power", "0.8",
  "--outdir", .q(out)), out)
j <- jsonlite::fromJSON(file.path(out, "ss_results.json"))
n <- ceiling(stats::power.t.test(delta = 0.5, sd = 1, sig.level = 0.05,
  power = 0.8, type = "two.sample", alternative = "two.sided")$n)
vcheck("SS-V1_mean", "n_per_arm", j$n1, n, 0)
vcheck("SS-V1_mean", "n_total", j$n_total, 2 * n, 0)

# Schoenfeld's balanced-allocation event equation is closed form. This
# calculation uses only base R quantiles, never gsDesign::nEvents.
out <- file.path(tempdir(), "verified_sample_size_survival")
run_engine("run_samplesize.R", c("--design", "survival_logrank", "--hr", "0.67",
  "--alpha", "0.05", "--power", "0.8", "--event-prob", "0.4",
  "--outdir", .q(out)), out)
j <- jsonlite::fromJSON(file.path(out, "ss_results.json"))
events <- ceiling(4 * (qnorm(0.975) + qnorm(0.8))^2 / log(0.67)^2)
vcheck("SS-V2_logrank", "events", j$events, events, 0)
vcheck("SS-V2_logrank", "n_total", j$n_total, ceiling(events / 0.4), 0)

# Audit E3: prop_2sample_ni keeps the SIGNED true difference. Oracle:
# TrialSize::TwoSampleProportion.NIS (Chow, Shao & Wang 2003, 4.2) called
# directly with delta = p1 - p2 = 0.05 and margin = -0.10, cross-checked
# against the closed form (z_a + z_b)^2 (p1 q1 + p2 q2) / (delta - margin)^2.
out <- file.path(tempdir(), "verified_sample_size_ni")
run_engine("run_samplesize.R", c("--design", "prop_2sample_ni", "--p1", "0.85",
  "--p2", "0.80", "--margin", "-0.10", "--alpha", "0.05", "--power", "0.8",
  "--outdir", .q(out)), out)
j <- jsonlite::fromJSON(file.path(out, "ss_results.json"))
n_ts <- ceiling(TrialSize::TwoSampleProportion.NIS(0.05, 0.2, 0.85, 0.80, 1, 0.05, -0.10))
n_cf <- ceiling((qnorm(0.95) + qnorm(0.8))^2 * (0.85 * 0.15 + 0.80 * 0.20) / (0.05 - (-0.10))^2)
vcheck("SS-V3_prop_ni", "n_per_arm_vs_TrialSize", j$n1, n_ts, 0)
vcheck("SS-V3_prop_ni", "n_per_arm_vs_closed_form", j$n2, n_cf, 0)
vcheck("SS-V3_prop_ni", "n_per_arm_literal", j$n1, 79, 0)
finish()
