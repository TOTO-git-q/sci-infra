#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `cpm-pipeline`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_cpm.R"), winslash = "/", mustWork = TRUE)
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


# One-predictor binary risk model; AUC is the positive-negative pair ranking.
set.seed(152)
n <- 240L; x <- seq(-2, 2, length.out = n)
y <- stats::rbinom(n, 1, stats::plogis(-0.4 + 0.9 * x))
d <- data.frame(x = x, y = y)
utils::write.csv(d, p("sample.csv"), row.names = FALSE)
case <- "CPM-one-predictor"
if (run_engine(case, c("--data", p("sample.csv"), "--task", "diagnostic", "--outcome", "y",
                       "--predictors", "x", "--sample-size-source", "synthetic test assumption",
                       "--dca-thresholds", "0.05,0.50", "--selection", "prespecified",
                       "--boot-B", "200", "--presentation", "equation", "--force",
                       "--outdir", p("out")))) {
  e <- utils::read.csv(p("out", "tables", "cpm_performance.csv"))
  auc <- mean(outer(x[y == 1], x[y == 0], ">")) + 0.5 * mean(outer(x[y == 1], x[y == 0], "=="))
  check(case, "apparent_c_index", e$estimate[e$analysis_id == "apparent" & grepl("discrimination", e$term)][1], auc, 1e-5)
}

cat(sprintf("verified cpm-pipeline: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
