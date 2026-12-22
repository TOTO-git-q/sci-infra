#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `causal-mediation`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_mediation.R"), winslash = "/", mustWork = TRUE)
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


# Linear mediation without exposure-mediator interaction: product of paths.
set.seed(117)
n <- 400L; x <- rep(0:1, each = n / 2)
m <- 0.5 + 1.2 * x + stats::rnorm(n, sd = 0.8)
y <- 2 + 0.7 * x + 0.4 * m + stats::rnorm(n, sd = 0.5)
d <- data.frame(x = x, m = m, y = y)
utils::write.csv(d, p("sample.csv"), row.names = FALSE)
case <- "CM-linear-path"
if (run_engine(case, c("--data", p("sample.csv"), "--exposure", "x", "--mediator", "m",
                       "--outcome", "y", "--ytype", "linear", "--em-interaction", "false",
                       "--evalue", "false", "--outdir", p("out")))) {
  e <- utils::read.csv(p("out", "tables", "mediation_effect_decomposition.csv"))
  Xm <- cbind(1, x); a <- solve(crossprod(Xm), crossprod(Xm, m))[2]
  Xy <- cbind(1, x, m); cy <- solve(crossprod(Xy), crossprod(Xy, y))
  direct <- cy[2]; indirect <- a * cy[3]
  get <- function(term) e$estimate[match(term, e$term)]
  check(case, "natural_direct", get("Natural direct effect"), direct, 1e-5)
  check(case, "natural_indirect", get("Natural indirect effect"), indirect, 1e-5)
  check(case, "total", get("Total effect"), direct + indirect, 1e-5)
}

cat(sprintf("verified causal-mediation: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
