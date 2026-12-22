#!/usr/bin/env Rscript
# run_verified.R -- meta-engine cross-software verified cases (see REFERENCE.md).
#   Rscript skills/meta-engine/tests/verified/run_verified.R
# Prints one line per check: VERIFIED <case_id> <quantity> ok|FAIL got= expected= tol=
# Exits non-zero on any FAIL.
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

## ===== Case ME-V1: BCG vaccine trials (13 trials), log risk ratio, REML ======
## Data: metadat::dat.bcg (Colditz et al. 1994), the worked example of
## Viechtbauer (2010) J Stat Softw 36(3).
suppressPackageStartupMessages(library(metadat))
d <- metadat::dat.bcg
bcg <- data.frame(study = paste(d$author, d$year), year = d$year,
                  event_e = d$tpos, n_e = d$tpos + d$tneg,
                  event_c = d$cpos, n_c = d$cpos + d$cneg)
out <- file.path(tempdir(), "verified_meta_bcg")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "bcg.csv"); utils::write.csv(bcg, csv, row.names = FALSE)
run_engine("run_meta.R", c("--data", .q(csv), "--design", "pairwise", "--input", "binary-2x2",
  "--measure", "RR", "--pool-method", "inverse", "--tau2", "reml",
  "--outcome-label", "Tuberculosis", "--group-e", "BCG", "--group-c", "Control",
  "--outdir", .q(out)), out)
et <- utils::read.csv(file.path(out, "tables", "effect_table.csv"), stringsAsFactors = FALSE)
et <- et[et$analysis_id == "primary_random_reml", ][1, ]
res <- jsonlite::fromJSON(file.path(out, "results.json"))

## (a) Published values, Viechtbauer (2010) p.13 (rma(yi, vi, data = dat), REML):
##     estimate -0.7145, ci.lb -1.0669, ci.ub -0.3622, zval -3.9744,
##     tau^2 0.3132, Q(df = 12) = 152.2330.
cs <- "ME-V1_bcg_rr_reml"
vcheck(cs, "log_RR_random", log(et$estimate), -0.7145, 5e-4)
vcheck(cs, "log_RR_ci_low", log(et$ci_low), -1.0669, 5e-4)
vcheck(cs, "log_RR_ci_high", log(et$ci_high), -0.3622, 5e-4)
vcheck(cs, "p_random", et$p_value, 2 * pnorm(-3.9744), 2e-6)
vcheck(cs, "tau2_reml", res$tau2, 0.3132, 5e-5)
vcheck(cs, "Q", res$q, 152.2330, 5e-4)

## (b) Closed-form recomputation in this file (Higgins & Thompson 2002 I^2;
##     Higgins-Thompson-Spiegelhalter 2009 prediction interval using the
##     published mu, SE and tau^2).
vcheck(cs, "I2_pct", res$i2, 100 * (152.2330 - 12) / 152.2330, 0.01)
pi_half <- qt(0.975, df = 13 - 2) * sqrt(0.3132 + 0.1798^2)
vcheck(cs, "PI_low_RR", res$pi_lo, exp(-0.7145 - pi_half), 2e-3)
vcheck(cs, "PI_high_RR", res$pi_hi, exp(-0.7145 + pi_half), 5e-3)

## (c) Closed-form recomputation (no meta/metafor): inverse-variance common
##     effect, DerSimonian-Laird tau^2 and DL random effect, Egger regression.
a <- bcg$event_e; n1 <- bcg$n_e; cc <- bcg$event_c; n0 <- bcg$n_c
yi <- log((a / n1) / (cc / n0)); vi <- 1 / a - 1 / n1 + 1 / cc - 1 / n0
w <- 1 / vi; mu_fe <- sum(w * yi) / sum(w); se_fe <- sqrt(1 / sum(w))
Q <- sum(w * (yi - mu_fe)^2); k <- length(yi)
tau2_dl <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
ws <- 1 / (vi + tau2_dl); mu_dl <- sum(ws * yi) / sum(ws); se_dl <- sqrt(1 / sum(ws))
cs <- "ME-V1_bcg_closed_form"
vcheck(cs, "RR_common_IV", res$estimate_common, exp(mu_fe), 1e-6)
vcheck(cs, "RR_common_ci_low", res$ci_low_common, exp(mu_fe - qnorm(0.975) * se_fe), 1e-6)
vcheck(cs, "RR_common_ci_high", res$ci_high_common, exp(mu_fe + qnorm(0.975) * se_fe), 1e-6)
vcheck(cs, "Q_closed_form", res$q, Q, 1e-6)
vcheck(cs, "RR_random_DL", res$tau_sensitivity$dl$est, exp(mu_dl), 1e-6)
vcheck(cs, "RR_random_DL_ci_low", res$tau_sensitivity$dl$lo, exp(mu_dl - qnorm(0.975) * se_dl), 1e-6)
vcheck(cs, "RR_random_DL_ci_high", res$tau_sensitivity$dl$hi, exp(mu_dl + qnorm(0.975) * se_dl), 1e-6)
eg <- summary(stats::lm(I(yi / sqrt(vi)) ~ I(1 / sqrt(vi))))$coefficients
vcheck(cs, "Egger_t", res$bias_all$Egger$statistic, eg[1, "t value"], 1e-6)
vcheck(cs, "Egger_p", res$bias_all$Egger$p_value, eg[1, "Pr(>|t|)"], 1e-6)

finish()
