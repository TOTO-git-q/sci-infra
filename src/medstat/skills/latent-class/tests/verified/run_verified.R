#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `latent-class`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_lca.R"), winslash = "/", mustWork = TRUE)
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


# One-class Bernoulli likelihood has a closed-form maximum at item proportions.
set.seed(123)
n <- 180L
d <- data.frame(v1 = stats::rbinom(n, 1, 0.3) + 1L,
                v2 = stats::rbinom(n, 1, 0.5) + 1L,
                v3 = stats::rbinom(n, 1, 0.7) + 1L)
utils::write.csv(d, p("sample.csv"), row.names = FALSE)
case <- "LC-one-class"
if (run_engine(case, c("--mode", "cross_sectional", "--data", p("sample.csv"),
                       "--indicators", "v1,v2,v3", "--indicator-scale", "binary",
                       "--k-range", "1:2", "--k-selected", "1", "--k-rationale", "one-class reference",
                       "--missing", "complete_case", "--nrep", "3", "--blrt", "never",
                       "--outdir", p("out")))) {
  t <- utils::read.csv(p("out", "tables", "lc_model_selection.csv"))
  row <- t[t$k == 1, ][1, ]
  ll <- 0
  for (v in d) {
    p1 <- mean(v == 1L); p2 <- 1 - p1
    ll <- ll + sum(v == 1L) * log(p1) + sum(v == 2L) * log(p2)
  }
  check(case, "loglik_k1", row$loglik, ll, 1e-5)
  check(case, "bic_k1", row$BIC, -2 * ll + 3 * log(n), 1e-5)
}

cat(sprintf("verified latent-class: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
