#!/usr/bin/env Rscript
# run_verified.R -- self-controlled independent oracle (see REFERENCE.md).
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
# SC-V1: SCCS package's itpdat example and a published worked estimate.
e <- new.env(); data("itpdat", package = "SCCS", envir = e)
d <- as.data.frame(e$itpdat)
out <- file.path(tempdir(), "verified_selfctrl")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "itpdat.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_selfctrl.R", c("--data", .q(csv), "--id", "case", "--obs-start", "sta",
  "--obs-end", "end", "--event", "itp", "--exposure", "mmr",
  "--risk-window", "0-42", "--risk-split", "0,15,29",
  "--no-pre-exposure-window", "--day0", "include",
  "--age-groups", "427,488,549,610,671", "--no-season-adjust",
  "--labels", .q("mmr=MMR vaccination;itp=Idiopathic thrombocytopenic purpura"),
  "--outdir", .q(out)), out)
tab <- read.csv(file.path(out, "tables", "selfctrl_main_results.csv"))
vcheck("SC-V1_itpdat", "risk_15_28_events", tab$n_events[2],
       sum(!is.na(d$itp) & !is.na(d$mmr) & d$itp >= d$mmr + 15 & d$itp < d$mmr + 29), 0)
vcheck("SC-V1_itpdat", "all_events", sum(tab$n_events), sum(!is.na(d$itp)), 0)
finish()
