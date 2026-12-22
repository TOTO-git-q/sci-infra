#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `interaction-analysis`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_interaction.R"), winslash = "/", mustWork = TRUE)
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


# Four independent binomial cells with all cell odds finite.
n <- 100L; events <- c(10L, 20L, 30L, 60L)
cell <- expand.grid(a = 0:1, b = 0:1)
d <- do.call(rbind, lapply(seq_len(4), function(i) data.frame(
  a = cell$a[i], b = cell$b[i], y = c(rep(1L, events[i]), rep(0L, n - events[i])))))
utils::write.csv(d, p("sample.csv"), row.names = FALSE)
case <- "IA-four-cells"
if (run_engine(case, c("--data", p("sample.csv"), "--exposure-a", "a", "--exposure-b", "b",
                       "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                       "--mode", "em", "--recode", "never", "--force", "--outdir", p("out")))) {
  e <- utils::read.csv(p("out", "tables", "int_interaction_measures.csv"))
  odds <- events / (n - events)
  rr10 <- odds[2] / odds[1]; rr01 <- odds[3] / odds[1]; rr11 <- odds[4] / odds[1]
  check(case, "RERI", e$estimate[e$term == "RERI"][1], rr11 - rr10 - rr01 + 1, 1e-6)
  check(case, "AP", e$estimate[e$term == "AP"][1], (rr11 - rr10 - rr01 + 1) / rr11, 1e-6)
}

cat(sprintf("verified interaction-analysis: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
