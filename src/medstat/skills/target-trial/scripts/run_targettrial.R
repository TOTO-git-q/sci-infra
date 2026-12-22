#!/usr/bin/env Rscript
# run_targettrial.R -- alias for scripts/run_tte.R.
#
# research/phase3/P3-target-trial.md section 8 names the entry point
# `scripts/run_targettrial.R`; the suite orchestrator names it
# `scripts/run_tte.R`. Both documented commands must work and there must be
# exactly one implementation (RULING-1 in tte_core.R), so this file forwards its
# argv to run_tte.R in a fresh process and propagates the exit status.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
target <- file.path(here, "run_tte.R")
if (!file.exists(target)) {
  stop("MS_MISSING_FILE: run_tte.R was not found next to run_targettrial.R.", call. = FALSE)
}
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
argv <- commandArgs(trailingOnly = TRUE)
status <- system2(rscript, c(shQuote(target), vapply(argv, shQuote, character(1), USE.NAMES = FALSE)))
quit(status = if (is.null(status) || is.na(status)) 1L else as.integer(status), save = "no")
