#!/usr/bin/env Rscript
# run_verified.R -- mendelian-randomization cross-software verified case (see REFERENCE.md).
#   Rscript skills/mendelian-randomization/tests/verified/run_verified.R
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

## ===== Case MR-V1: LDL-C -> coronary heart disease, 28 variants ==============
## Data: the ldlc / ldlcse / chdlodds / chdloddsse vectors shipped with the
## CRAN MendelianRandomization package (Waterworth et al. 2010 / Global Lipids
## Genetics Consortium summary statistics), the worked example of Yavorska &
## Burgess (2017) and of the package vignette.
suppressPackageStartupMessages(library(MendelianRandomization))
dat <- data.frame(snp = paste0("snp", seq_along(MendelianRandomization::ldlc)),
                  beta_exposure = MendelianRandomization::ldlc,
                  se_exposure = MendelianRandomization::ldlcse,
                  beta_outcome = MendelianRandomization::chdlodds,
                  se_outcome = MendelianRandomization::chdloddsse)
out <- file.path(tempdir(), "verified_mr_ldl")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(out, "instruments.csv"); utils::write.csv(dat, csv, row.names = FALSE)
run_engine("run_mr.R", c("--instruments", .q(csv), "--exposure-name", "LDL-C",
  "--outcome-name", "CHD", "--effect-scale", "OR", "--nboot", "50", "--outdir", .q(out)), out)
et <- utils::read.csv(file.path(out, "tables", "mr_mr_results.csv"), stringsAsFactors = FALSE)
dg <- utils::read.csv(file.path(out, "tables", "mr_diagnostics.csv"), stringsAsFactors = FALSE)
row <- function(id) et[et$analysis_id == id, ][1, ]
ivw <- row("IVW"); egg <- row("MR-Egger"); wm <- row("Weighted median")

## (a) Printed values (package vignette / Yavorska & Burgess 2017), log-odds scale,
##     3 decimals: IVW 2.834 (95% CI 1.796, 3.873); MR-Egger 3.253;
##     weighted median 2.683; Cochran's Q 99.5304 on 27 df.
cs <- "MR-V1_ldl_chd_printed"
vcheck(cs, "IVW_logOR", log(ivw$estimate), 2.834, 5e-4)
vcheck(cs, "IVW_ci_low", log(ivw$ci_low), 1.796, 5e-4)
vcheck(cs, "IVW_ci_high", log(ivw$ci_high), 3.873, 5e-4)
vcheck(cs, "Egger_slope_logOR", log(egg$estimate), 3.253, 5e-4)
vcheck(cs, "WM_logOR", log(wm$estimate), 2.683, 5e-4)
vcheck(cs, "Q_IVW", dg$Value[grepl("Cochran", dg$Diagnostic)], 99.5304, 5e-3)

## (b) Live recomputation with the CRAN MendelianRandomization package (the
##     engine re-implements the estimators in mr_core.R and never calls it).
inp <- mr_input(bx = dat$beta_exposure, bxse = dat$se_exposure,
                by = dat$beta_outcome, byse = dat$se_outcome)
r_ivw <- mr_ivw(inp)                       # default: multiplicative random effects (>3 variants)
r_egg <- mr_egger(inp, distribution = "t-dist")   # engine uses t(n-2) inference
set.seed(1); r_wm <- mr_median(inp, weighting = "weighted", iterations = 50)
cs <- "MR-V1_ldl_chd_MRpackage"
vcheck(cs, "IVW_logOR", log(ivw$estimate), r_ivw@Estimate, 1e-6)
vcheck(cs, "IVW_ci_low", log(ivw$ci_low), r_ivw@CILower, 1e-6)
vcheck(cs, "IVW_ci_high", log(ivw$ci_high), r_ivw@CIUpper, 1e-6)
vcheck(cs, "IVW_p", ivw$p_value, r_ivw@Pvalue, 1e-9)
vcheck(cs, "Egger_slope_logOR", log(egg$estimate), r_egg@Estimate, 1e-6)
## D-b1 ruling (2026-10-02): MR-Egger CI and P both use t(n-2), so the CI is
## checked against mr_egger(distribution = "t-dist") on the same distribution.
vcheck(cs, "Egger_ci_low", log(egg$ci_low), r_egg@CILower.Est, 1e-6)
vcheck(cs, "Egger_ci_high", log(egg$ci_high), r_egg@CIUpper.Est, 1e-6)
vcheck(cs, "Egger_p", egg$p_value, r_egg@Pvalue.Est, 1e-8)
vcheck(cs, "Egger_intercept", dg$Value[grepl("intercept", dg$Diagnostic)], r_egg@Intercept, 5e-6)
vcheck(cs, "WM_logOR", log(wm$estimate), r_wm@Estimate, 1e-6)
## Weighted-median SE/CI come from a parametric bootstrap and are not compared.

## (c) D1: weighted mode against mr_mbe(weighting = "weighted", stderror =
##     "simple") -- the same Hartwig (2017) ratio-bootstrap / mad() SE. The
##     engine run below uses the default 1000 draws; the SE is stochastic, so
##     it is checked to within 25% of the package value (old engine: 10406.7
##     vs 0.361). Point estimate checked to 1e-6.
out_m <- file.path(tempdir(), "verified_mr_ldl_mode")
run_engine("run_mr.R", c("--instruments", .q(csv), "--exposure-name", "LDL-C",
  "--outcome-name", "CHD", "--effect-scale", "beta", "--nboot", "1000", "--outdir", .q(out_m)), out_m)
etm <- utils::read.csv(file.path(out_m, "tables", "mr_mr_results.csv"), stringsAsFactors = FALSE)
wmo <- etm[etm$analysis_id == "Weighted mode", ][1, ]
r_mbe <- mr_mbe(inp, weighting = "weighted", stderror = "simple", seed = 314159265, iterations = 10000)
cs <- "MR-V1_ldl_chd_weighted_mode"
vcheck(cs, "WMode_beta", wmo$estimate, r_mbe@Estimate, 1e-6)
wmo_se <- (wmo$ci_high - wmo$ci_low) / (2 * stats::qnorm(0.975))
vcheck(cs, "WMode_se_ratio_to_mr_mbe", wmo_se / r_mbe@StdError, 1, 0.25)
## P from the same normal reference distribution as the CI.
vcheck(cs, "WMode_p_consistent_with_ci", wmo$p_value,
       2 * stats::pnorm(-abs(wmo$estimate / wmo_se)), 1e-6)

finish()
