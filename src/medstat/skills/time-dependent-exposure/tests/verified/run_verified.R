#!/usr/bin/env Rscript
# run_verified.R -- time-dependent-exposure independent oracle (see REFERENCE.md).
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
# TD-V1: literal immortal-time trap from the module specification.
source(file.path(here, "..", "tde_testdata.R"))
d <- tde_immortal_trap()
out <- file.path(tempdir(), "verified_tde")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "trap.csv"); write.csv(d, csv, row.names = FALSE)
labels <- file.path(out, "labels.csv")
write.csv(data.frame(variable = c("onset", "age", "sex"),
  label = c("Hospital-acquired complication", "Age, years", "Sex")), labels, row.names = FALSE)
run_engine("run_tde.R", c("--data", .q(csv), "--id", "id", "--entry", "admission",
  "--exit", "end", "--exposure-onset", "onset", "--terminal-event", "status",
  "--event-labels", .q("0=Censored,1=In-hospital death,2=Discharge alive"),
  "--time-unit", "days", "--bootstrap", "50", "--seed", "1",
  "--labels", .q(labels), "--analysis", "all", "--outdir", .q(out)), out)
flow <- read.csv(file.path(out, "tables", "tde_cohort_flow.csv"))
count <- function(step) flow$Stays[flow$Step == step][1]
vcheck("TD-V1_trap", "input_stays", count("Input stays"), length(unique(d$id)), 0)
vcheck("TD-V1_trap", "incident_exposures", count("Incident exposure after admission"),
       sum(!is.na(d$onset) & d$onset > d$admission & d$onset < d$end), 0)
vcheck("TD-V1_trap", "deaths", count("In-hospital deaths"), sum(d$status == 1), 0)
finish()
