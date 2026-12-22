#!/usr/bin/env Rscript
# run_verified.R -- recurrent-events independent oracle (see REFERENCE.md).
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
# RE-V1: survival::bladder2 Andersen-Gill data and its saved package result.
d <- as.data.frame(survival::bladder2)
d$arm <- ifelse(d$rx == 1, "placebo", "thiotepa")
out <- file.path(tempdir(), "verified_recurrent")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "bladder.csv"); write.csv(d, csv, row.names = FALSE)
labels <- "arm=Treatment group;arm:placebo=Placebo;arm:thiotepa=Thiotepa;event=Bladder tumour recurrence;size=Initial tumour size;number=Initial tumour number"
run_engine("run_recur.R", c("--data", .q(csv), "--id", "id", "--start", "start",
  "--stop", "stop", "--event", "event", "--group", "arm",
  "--covariates", "size,number", "--estimator", "ag",
  "--terminal-event", "censored", "--time-unit", "months", "--per", "100",
  "--labels", .q(labels), "--no-mcf", "--mcf-boot", "0", "--outdir", .q(out)), out)
et <- read.csv(file.path(out, "tables", "recur_effect_table.csv"))
row <- et[et$analysis_id == "total_events" & et$term == "armthiotepa", ][1, ]
vcheck("RE-V1_bladder_AG", "HR_treatment", row$estimate, 0.63142, 1e-5)
vcheck("RE-V1_bladder_AG", "event_count", row$n_events, sum(d$event == 1), 0)
finish()
