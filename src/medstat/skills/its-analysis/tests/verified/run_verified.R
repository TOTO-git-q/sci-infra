#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `its-analysis`.
#
# Runs the module entry script on an embedded deterministic fixture.
# Reference values are computed separately in base R; see REFERENCE.md.
#
# Output: one line per check
#   VERIFIED <case_id> <quantity> ok|FAIL got=<x> expected=<y> tol=<t>
# Exit status is non-zero if any check fails. ASCII only on purpose.

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_its.R"), winslash = "/", mustWork = TRUE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
WS <- file.path(tempdir(), sprintf("agreement_verified_%d", Sys.getpid()))
unlink(WS, recursive = TRUE); dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

N_FAIL <- 0L
fmt <- function(x) if (length(x) != 1 || is.na(x)) "NA" else formatC(x, digits = 7, format = "g")
check <- function(case, qty, got, expected, tol) {
  good <- length(got) == 1 && is.finite(got) && abs(got - expected) <= tol
  if (!good) N_FAIL <<- N_FAIL + 1L
  cat(sprintf("VERIFIED %s %s %s got=%s expected=%s tol=%s\n", case, qty,
              if (good) "ok" else "FAIL", fmt(got), fmt(expected), fmt(tol)))
}
run_engine <- function(case, args) {
  out <- suppressWarnings(system2(RSCRIPT, c(shQuote(ENGINE), vapply(args, shQuote, character(1))),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status"); if (is.null(status)) status <- 0L
  if (status != 0L) {
    cat(paste(tail(out, 30), collapse = "\n"), "\n")
    check(case, "engine_exit_status", as.numeric(status), 0, 0)
  }
  status == 0L
}
eff <- function(dir, prefix) utils::read.csv(file.path(dir, "tables", paste0(prefix, "_effects.csv")),
                                             stringsAsFactors = FALSE, check.names = FALSE)


# Segmented time series: normal equations computed with base-R matrix algebra.
t <- seq_len(48); post <- as.integer(t >= 25); after <- pmax(0, t - 25)
y <- 50 + 0.35 * t - 4 * post + 0.25 * after + 0.2 * sin(t)
period <- format(seq(as.Date("2000-01-01"), by = "month", length.out = 48), "%Y-%m")
d <- data.frame(period = period, outcome = y)
utils::write.csv(d, p("sample.csv"), row.names = FALSE)
case <- "ITS-segmented-OLS"
if (run_engine(case, c("--data", p("sample.csv"), "--time-var", "period", "--outcome", "outcome",
                       "--intervention-time", "2002-01", "--intervention-at-period", "same-period",
                       "--outcome-type", "continuous", "--seasonality", "none", "--se-method", "ols",
                       "--outcome-label", "Outcome", "--outcome-unit", "units", "--time-unit", "month",
                       "--intervention-label", "Intervention", "--unit-word", "site",
                       "--allow-qc-override", "--outdir", p("out")))) {
  e <- utils::read.csv(p("out", "tables", "its_segmented_estimates.csv"))
  X <- cbind(1, t, post, after)
  beta <- solve(crossprod(X), crossprod(X, y))
  check(case, "pre_trend", e$estimate[e$term == "pre_trend"][1], beta[2], 1e-8)
  check(case, "slope_change", e$estimate[e$term == "slope_change"][1], beta[4], 1e-8)
}

cat(sprintf("verified its-analysis: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
