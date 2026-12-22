#!/usr/bin/env Rscript
# run_verified.R -- trend-analysis independent oracle (see REFERENCE.md).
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
# TR-V1: a deterministic linear cycle trend with the same within-cycle values.
d <- expand.grid(cycle = as.character(2010:2015), person = 1:60)
d$y <- 10 + 0.8 * (as.integer(d$cycle) - 2010) + sin(d$person / 5)
out <- file.path(tempdir(), "verified_trend")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "trend.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_trend.R", c("--data", .q(csv), "--outcome", "y",
  "--outcome-type", "continuous", "--cycle-var", "cycle",
  "--joinpoint", "no", "--outdir", .q(out)), out)
j <- jsonlite::fromJSON(file.path(out, "trend_results.json"))
# Closed-form OLS slope for the ordered cycle index, no engine model calls.
i <- as.integer(factor(d$cycle, levels = as.character(2010:2015)))
beta <- sum((i - mean(i)) * (d$y - mean(d$y))) / sum((i - mean(i))^2)
vcheck("TR-V1_linear", "cycle_slope", j$trend_linear$estimate, beta, 1e-6)
vcheck("TR-V1_linear", "analytic_N", j$n_analytic, nrow(d), 0)
finish()
