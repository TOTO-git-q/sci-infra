#!/usr/bin/env Rscript
# run_verified.R -- verified numerical case for `hierarchical-endpoints`.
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
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_hce.R"), winslash = "/", mustWork = TRUE)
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


# Fixed smoke-test pair counts; arithmetic uses only the stated counts.
w_t <- c(38781, 16438, 47867)
w_c <- c(37225, 14664, 15208)
d <- data.frame(level = 1:3,
                component = c("Cardiovascular death", "Heart failure hospitalisation", "NT-proBNP change"),
                wins_treatment = w_t, wins_control = w_c)
utils::write.csv(d, p("counts.csv"), row.names = FALSE)
writeLines(c('treatment: "Active"', 'control: "Control"'), p("labels.yaml"))
case <- "HCE-parachute-counts"
if (run_engine(case, c("--analysis", "win-ratio", "--format", "counts", "--input", p("counts.csv"),
                       "--outdir", p("out"), "--prefix", "hce", "--labels", p("labels.yaml"),
                       "--n-treatment", "462", "--n-control", "460",
                       "--hierarchy-source", "clinical-severity", "--prespecified", "true"))) {
  w <- jsonlite::fromJSON(p("out", "machine", "hce_results.json"))$win_statistics
  check(case, "win_ratio", w$win_ratio, sum(w_t) / sum(w_c), 1e-8)
  check(case, "net_benefit", w$net_benefit, (sum(w_t) - sum(w_c)) / (462 * 460), 1e-8)
}

cat(sprintf("verified hierarchical-endpoints: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")
