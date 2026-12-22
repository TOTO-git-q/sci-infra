#!/usr/bin/env Rscript
# run_verified.R -- target-trial independent oracle (see REFERENCE.md).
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
# TT-V1: deterministic longitudinal fixture; independent cohort accounting.
source(file.path(here, "..", "tte_testdata.R"))
out <- file.path(tempdir(), "verified_target_trial")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
inp <- tt_write_inputs(file.path(out, "in"))
d <- read.csv(inp$data)
Sys.setenv(MEDSTAT_TEST_MODE = "1")
run_engine("run_tte.R", c("--data", .q(inp$data), "--protocol", .q(inp$protocol),
  "--config", .q(inp$config), "--outdir", .q(file.path(out, "result")),
  "--seed", "240822", "--quiet"), file.path(out, "result"))
flow <- read.csv(file.path(out, "result", "tables", "cohort_flow.csv"))
count <- function(stage) flow$count[flow$stage == stage][1]
vcheck("TT-V1_cohort", "unique_people", count("Unique individuals supplied"),
       length(unique(d$patient_id)), 0)
vcheck("TT-V1_cohort", "eligible_baseline", count("Eligible individuals at time zero"),
       sum(d$eligible_flag[d$day_start == 0] == 1), 0)
vcheck("TT-V1_cohort", "input_periods", count("Subject-period records supplied"), nrow(d), 0)
finish()
