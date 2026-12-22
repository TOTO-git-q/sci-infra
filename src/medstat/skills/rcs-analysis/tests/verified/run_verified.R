#!/usr/bin/env Rscript
# run_verified.R -- rcs-analysis independent oracle (see REFERENCE.md).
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
# RC-V1: an exactly linear outcome gives an exactly linear spline contrast.
x <- rep(seq(1, 9, length.out = 40), 3)
y <- 2 + 0.75 * x
d <- data.frame(x = x, y = y)
out <- file.path(tempdir(), "verified_rcs")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "linear.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_rcs.R", c("--data", .q(csv), "--exposure", "x", "--outcome", "y",
  "--model", "linear", "--knot-values", "1,3,6,9", "--ref", "5",
  "--contrast-at", "7", "--threshold", "no", "--no-sensitivity", "--outdir", .q(out)), out)
pc <- read.csv(file.path(out, "rcs_point_contrasts.csv"))
vcheck("RC-V1_linear", "contrast_7_vs_5", pc$estimate[which.min(abs(pc$value - 7))],
       0.75 * (7 - 5), 1e-5)
finish()
