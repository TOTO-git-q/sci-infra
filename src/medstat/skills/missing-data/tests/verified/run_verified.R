#!/usr/bin/env Rscript
# run_verified.R -- missing-data independent oracle (see REFERENCE.md).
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
# MI-V1: complete-case OLS and missing counts from independent base-R
# arithmetic. The imputed arm is deliberately not used as an oracle here.
set.seed(103)
n <- 120L
x <- seq(-2, 2, length.out = n)
z <- rep(c(0, 1), length.out = n)
y <- 1.2 + 2.4 * x - 0.7 * z + sin(seq_len(n) / 7)
x[seq(7, n, 11)] <- NA_real_
d <- data.frame(y = y, x = x, z = z)
out <- file.path(tempdir(), "verified_missing_data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "data.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_mi.R", c("--data", .q(csv), "--vars", "x", "--outcome", "y",
  "--outcome-type", "continuous", "--exposure", "x", "--covars", "z",
  "--seed", "103", "--m", "5", "--maxit", "3", "--no-forest",
  "--density-figure", "never", "--pattern-figure", "never",
  "--outdir", .q(out)), out)
tab <- read.csv(file.path(out, "tables", "cc_vs_mi.csv"))
ix <- which(tab$term == "x")[1]
keep <- complete.cases(d)
X <- cbind(1, d$x[keep], d$z[keep])
beta <- solve(crossprod(X), crossprod(X, d$y[keep]))
vcheck("MI-V1_complete_case", "n_cc", tab$n_cc[ix], sum(keep), 0)
vcheck("MI-V1_complete_case", "beta_x", tab$cc_estimate[ix], beta[2], 1e-6)
finish()
