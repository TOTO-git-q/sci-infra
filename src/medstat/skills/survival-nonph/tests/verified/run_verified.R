#!/usr/bin/env Rscript
# run_verified.R -- survival-nonph independent oracle (see REFERENCE.md).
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
# SN-V1: KM area through tau, calculated directly from risk sets.
set.seed(401)
n <- 160L
g <- rep(0:1, each = n / 2)
t_event <- rexp(n, rate = ifelse(g == 1, 0.08, 0.12))
t_cens <- runif(n, 6, 18)
d <- data.frame(time = pmin(t_event, t_cens), event = as.integer(t_event <= t_cens), g = g)
out <- file.path(tempdir(), "verified_nonph")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "survival.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_nonph.R", c("--data", .q(csv), "--time", "time", "--event", "event",
  "--exposure", "g", "--primary", "rmst", "--tau", "10",
  "--tau-rationale", .q("prespecified ten-unit horizon"),
  "--milestones", "5,10", "--outdir", .q(out)), out)
rm <- read.csv(file.path(out, "tables", "nonph_rmst.csv"))
# At each distinct failure time, integrate the preceding KM survival level.
km_area <- function(z, tau) {
  z <- z[order(z$time), ]
  failures <- sort(unique(z$time[z$event == 1 & z$time <= tau]))
  s <- 1; last <- 0; area <- 0
  for (tt in failures) {
    area <- area + s * (tt - last)
    at_risk <- sum(z$time >= tt)
    failed <- sum(z$time == tt & z$event == 1)
    s <- s * (1 - failed / at_risk)
    last <- tt
  }
  area + s * (tau - last)
}
expected <- km_area(d[d$g == 1, ], 10) - km_area(d[d$g == 0, ], 10)
row <- rm[rm$block == "unadjusted" & rm$quantity == "RMST (arm=1)-(arm=0)", ][1, ]
vcheck("SN-V1_rmst", "difference", row$estimate, expected, 1e-5)
finish()
