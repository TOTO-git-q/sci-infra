#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `competing-risks`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_cmprsk.R"), winslash = "/", mustWork = TRUE)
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


# Public mgus2 follow-up with a hand-coded Aalen-Johansen product integral.
d <- survival::mgus2
d$etime <- with(d, ifelse(pstat == 0, futime, ptime))
d$status <- with(d, ifelse(pstat == 0, 2 * death, 1))
d <- d[complete.cases(d[, c("etime", "status", "age", "sex")]), ]
utils::write.csv(d[, c("etime", "status", "age", "sex")], p("mgus.csv"), row.names = FALSE)
case <- "CR-mgus2-cif"
if (run_engine(case, c("--data", p("mgus.csv"), "--time", "etime", "--status", "status",
                       "--objective", "etiologic", "--covariates", "age,sex", "--exposure", "age",
                       "--event-labels", "1=Progression,2=Death", "--timepoints", "365",
                       "--outdir", p("out")))) {
  e <- utils::read.csv(p("out", "tables", "cr_cif_timepoints.csv"))
  f1 <- 0; s <- 1
  for (tt in sort(unique(d$etime[d$etime <= 365]))) {
    risk <- sum(d$etime >= tt)
    n1 <- sum(d$etime == tt & d$status == 1)
    ne <- sum(d$etime == tt & d$status != 0)
    f1 <- f1 + s * n1 / risk
    s <- s * (1 - ne / risk)
  }
  got <- e$estimate[e$time == 365 & grepl("1", e$outcome, fixed = TRUE)][1]
  check(case, "cif_event1_365", got, f1, 1e-8)
}

cat(sprintf("verified competing-risks: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
