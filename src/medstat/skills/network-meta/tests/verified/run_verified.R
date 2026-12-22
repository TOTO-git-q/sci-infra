#!/usr/bin/env Rscript
# run_verified.R -- network-meta independent oracle (see REFERENCE.md).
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
# NM-V0: four independent B-vs-A trials (a two-treatment network). This case
# used to crash inside netmeta::rankogram() (D-NM-1, VERIFIED_DISCREPANCIES_d.md);
# the engine now builds the two-treatment rankogram analytically. The pooled MD
# is the inverse-variance mean 0.375 with SE sqrt(1/(4/0.2^2)) = 0.1, and SUCRA
# for B must equal its P-score = Phi(-0.375/0.1) (small values desirable).
d0 <- data.frame(studlab = paste0("T", 1:4), treat1 = "B", treat2 = "A",
                 TE = c(0.2, 0.4, 0.6, 0.3), seTE = rep(0.2, 4))
out0 <- file.path(tempdir(), "verified_network_meta_two")
dir.create(out0, recursive = TRUE, showWarnings = FALSE)
csv0 <- file.path(out0, "contrast.csv"); write.csv(d0, csv0, row.names = FALSE)
run_engine("run_nma.R", c("--data", .q(csv0), "--format", "contrast", "--sm", "MD",
  "--reference", "A", "--small-values", "desirable", "--order", "A,B",
  "--order-rationale", .q("prespecified treatment order"), "--seed", "7123",
  "--model", "common", "--node-split", "none", "--outdir", .q(out0), "--force"), out0)
et0 <- read.csv(file.path(out0, "tables", "nma_network_estimates.csv"))
row0 <- et0[et0$term == "B", ][1, ]
se0 <- sqrt(1 / (4 / 0.2^2))
vcheck("NM-V0_two_treatments", "MD", row0$estimate, 0.375, 1e-6)
vcheck("NM-V0_two_treatments", "ci_low", row0$ci_low, 0.375 - qnorm(.975) * se0, 1e-5)
vcheck("NM-V0_two_treatments", "ci_high", row0$ci_high, 0.375 + qnorm(.975) * se0, 1e-5)
rk0 <- read.csv(file.path(out0, "tables", "nma_ranking_supplement.csv"), check.names = FALSE)
rk0 <- rk0[rk0$Intervention == "B", ][1, ]
vcheck("NM-V0_two_treatments", "sucra_B", rk0$SUCRA, pnorm(-0.375 / se0), 1e-4)
vcheck("NM-V0_two_treatments", "pscore_B", rk0[["P-score"]], pnorm(-0.375 / se0), 1e-4)

# NM-V1: independent A-B and A-C two-arm trials form a star network.
# Each coefficient is an inverse-variance weighted mean of its direct trials.
d <- data.frame(studlab = paste0("S", 1:6),
                treat1 = c(rep("B", 3), rep("C", 3)), treat2 = "A",
                TE = c(0.2, 0.4, 0.3, 0.5, 0.7, 0.6), seTE = rep(0.2, 6))
out <- file.path(tempdir(), "verified_network_meta")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "contrast.csv"); write.csv(d, csv, row.names = FALSE)
run_engine("run_nma.R", c("--data", .q(csv), "--format", "contrast", "--sm", "MD",
  "--reference", "A", "--small-values", "desirable", "--order", "A,B,C",
  "--order-rationale", .q("prespecified treatment order"), "--seed", "7123",
  "--model", "common", "--node-split", "none", "--outdir", .q(out), "--force"), out)
et <- read.csv(file.path(out, "tables", "nma_network_estimates.csv"))
row <- et[et$term == "B", ][1, ]
b <- d[d$treat1 == "B", ]
w <- 1 / b$seTE^2
mu <- sum(w * b$TE) / sum(w)
se <- sqrt(1 / sum(w))
vcheck("NM-V1_star", "MD_B", row$estimate, mu, 1e-6)
vcheck("NM-V1_star", "ci_low_B", row$ci_low, mu - qnorm(.975) * se, 1e-5)
vcheck("NM-V1_star", "ci_high_B", row$ci_high, mu + qnorm(.975) * se, 1e-5)
row_c <- et[et$term == "C", ][1, ]
c_trials <- d[d$treat1 == "C", ]
vcheck("NM-V1_star", "MD_C", row_c$estimate,
       sum(c_trials$TE / c_trials$seTE^2) / sum(1 / c_trials$seTE^2), 1e-6)
finish()
