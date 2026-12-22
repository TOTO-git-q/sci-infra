#!/usr/bin/env Rscript
# run_verified.R -- survey-design independent oracle (see REFERENCE.md).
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
# SV-V1: design degrees of freedom = independent PSU count minus strata.
d <- expand.grid(strat = 1:8, psu = 1:2, person = 1:6)
d$w <- 1 + d$person / 10
d$y <- 10 + d$strat + d$person
out <- file.path(tempdir(), "verified_survey_design")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "survey.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_survey_audit.R", c("--data", .q(csv), "--weights", "w",
  "--svy-strata", "strat", "--svy-psu", "psu", "--outdir", .q(out)), out)
j <- jsonlite::fromJSON(file.path(out, "survey_design_audit.json"))
expected_df <- nrow(unique(d[c("strat", "psu")])) - length(unique(d$strat))
vcheck("SV-V1_design", "design_df", j$checks$design_df$value, expected_df, 0)
vcheck("SV-V1_design", "lonely_psu", j$checks$lonely_psu_count$value,
       sum(table(d$strat, d$psu) > 0) - 2 * length(unique(d$strat)), 0)
finish()
