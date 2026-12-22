#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for the medstat `diagnostic-accuracy` module.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_diagacc.R"), winslash = "/", mustWork = TRUE)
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


# Deterministic 2x2 sample; all reference values are counted here.
d <- data.frame(score = c(rep(0.8, 18), rep(0.2, 2), rep(0.7, 4), rep(0.1, 16)),
                truth = c(rep(1, 20), rep(0, 20)))
utils::write.csv(d, p("sample.csv"), row.names = FALSE)
case <- "DA-counted-2x2"
if (run_engine(case, c("--data", p("sample.csv"), "--score", "score", "--reference", "truth",
                       "--positive-class", "1", "--direction", "higher-is-positive",
                       "--cutpoint", "0.5", "--cutpoint-source", "prespecified",
                       "--seed", "20261001", "--outdir", p("out")))) {
  a <- utils::read.csv(p("out", "tables", "accuracy_primary.csv"))
  u <- utils::read.csv(p("out", "tables", "auc_summary.csv"))
  get <- function(term) a$estimate[match(term, a$term)]
  tp <- sum(d$score >= 0.5 & d$truth == 1)
  fn <- sum(d$score < 0.5 & d$truth == 1)
  fp <- sum(d$score >= 0.5 & d$truth == 0)
  tn <- sum(d$score < 0.5 & d$truth == 0)
  check(case, "sensitivity", get("Sensitivity"), tp / (tp + fn), 1e-10)
  check(case, "specificity", get("Specificity"), tn / (tn + fp), 1e-10)
  check(case, "ppv", get("Positive predictive value"), tp / (tp + fp), 1e-10)
  check(case, "auc_pair_count", u$estimate[1],
        mean(outer(d$score[d$truth == 1], d$score[d$truth == 0], ">")) +
          0.5 * mean(outer(d$score[d$truth == 1], d$score[d$truth == 0], "==")), 1e-10)
}

cat(sprintf("verified diagnostic-accuracy: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
