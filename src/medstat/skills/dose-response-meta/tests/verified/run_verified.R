#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `dose-response-meta`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_drmeta.R"), winslash = "/", mustWork = TRUE)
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


# Four studies with identical linear log-risk trend but different uncertainty.
z <- stats::qnorm(0.975)
d <- do.call(rbind, lapply(1:4, function(i) {
  dose <- 0:2; se <- c(0, 0.12 + i / 100, 0.16 + i / 100)
  logrr <- 0.08 * dose
  data.frame(study_id = i, type = "ci", dose = dose, cases = c(50, 45, 40),
             n = c(500, 500, 500), rr = exp(logrr),
             ci_low = exp(logrr - z * se), ci_high = exp(logrr + z * se))
}))
utils::write.csv(d, p("extraction.csv"), row.names = FALSE)
case <- "DR-linear-exact"
if (run_engine(case, c("--extraction", p("extraction.csv"), "--outcome-type", "binary",
                       "--ref-dose", "0", "--shape", "linear", "--proc", "2stage",
                       "--covariance", "indep", "--per-unit", "1", "--outdir", p("out")))) {
  e <- utils::read.csv(p("out", "tables", "drmeta_pooled_trend.csv"))
  slopes <- vapply(split(d, d$study_id), function(a) {
    x <- a$dose[-1]; y <- log(a$rr[-1]); w <- 1 / ((log(a$ci_high[-1]) - log(a$ci_low[-1])) / (2 * z))^2
    sum(w * x * y) / sum(w * x^2)
  }, numeric(1))
  check(case, "RR_per_unit", e$estimate[e$term == "linear_trend_per_unit"][1], exp(mean(slopes)), 1e-5)
}

cat(sprintf("verified dose-response-meta: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
