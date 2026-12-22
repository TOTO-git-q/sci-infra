#!/usr/bin/env Rscript
# run_verified.R -- propensity-score independent oracle (see REFERENCE.md).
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
# PS-V1: MatchIt lalonde, unadjusted difference in outcome means.
data(lalonde, package = "MatchIt")
out <- file.path(tempdir(), "verified_propensity_score")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "lalonde.csv"); write.csv(lalonde, csv, row.names = FALSE)
run_engine("run_ps.R", c("--data", .q(csv), "--treatment", "treat", "--outcome", "re78",
  "--model", "linear", "--estimand", "ATO", "--role", "primary",
  "--confounders", "age,educ,race,married,nodegree,re74,re75", "--outdir", .q(out)), out)
et <- read.csv(file.path(out, "tables", "ps_effects_by_method.csv"))
row <- et[et$analysis_id == "Unadjusted", ][1, ]
treated <- lalonde$re78[lalonde$treat == 1]
control <- lalonde$re78[lalonde$treat == 0]
vcheck("PS-V1_lalonde", "unadjusted_MD", row$estimate,
       sum(treated) / length(treated) - sum(control) / length(control), 1e-6)
vcheck("PS-V1_lalonde", "unadjusted_N", row$n_unweighted, nrow(lalonde), 0)
finish()
