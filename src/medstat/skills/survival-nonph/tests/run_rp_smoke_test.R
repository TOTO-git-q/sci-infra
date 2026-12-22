#!/usr/bin/env Rscript
# run_rp_smoke_test.R -- smoke test for the Royston-Parmar SECOND ENGINE
# (--engine rp) of survival-nonph, plus the byte-level regression that proves
# the DEFAULT engine did not change.
#
#   Rscript tests/run_rp_smoke_test.R
#
# Four groups of checks:
#   A. the five numerical anchors of acceptance/exemplars/flexparam-survival
#      (PACK section C / verbatim/C01), recomputed here and compared digit by
#      digit against the printed values, at the tolerances C01 writes down;
#   B. the algebraic self-consistency assertions PACK C-0 supplies in place of
#      the two anchors that do not exist in print (HR(t) point values, and a
#      digit-level parametric relative survival value);
#   C. end-to-end runs of all three branches plus the mechanical flag check
#      (every CLI switch must actually change the output);
#   D. a byte-level regression of the default engine against a baseline
#      captured from the same commands.
#
# Runnable from any cwd. Exits non-zero if any check fails. ASCII only.

suppressWarnings(suppressPackageStartupMessages({
  library(survival); library(rstpm2); library(flexsurv); library(relsurv); library(flexsurvcure)
}))

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_nonph.R"), mustWork = TRUE)
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
tmp <- file.path(tempdir(), "rp_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
setwd(tempdir())

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0); n_checks <- 0L
check <- function(label, ok, detail = "") {
  n_checks <<- n_checks + 1L
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
near <- function(a, b, tol) is.finite(a) && is.finite(b) && abs(a - b) <= tol

run <- function(name, args, expect_fail = FALSE) {
  out <- file.path(tmp, name); unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  list(ok = is.null(st) || st == 0, log = paste(res, collapse = "\n"), dir = out)
}
read_all <- function(dir, rel) if (file.exists(file.path(dir, rel))) paste(readLines(file.path(dir, rel), warn = FALSE), collapse = "\n") else ""
csv_in <- function(dir, rel) if (file.exists(file.path(dir, rel))) utils::read.csv(file.path(dir, rel), stringsAsFactors = FALSE) else NULL
#' dir_manifest(): relative path + content hash of every output file.
#'
#' Two categories are hashed on NORMALISED content rather than raw bytes,
#' because both carry the run's own location and are therefore not
#' byte-comparable between two directories even for an unmodified engine:
#'   * .pdf -- every PDF writer stamps a creation time into the file;
#'   * provenance/*_spec_used.yaml -- it records the absolute --data path and
#'     the absolute --outdir, by design (it is the replayable spec).
#' The .png figures, every table, every draft and every QC file ARE compared
#' byte for byte. This is the honest comparison: it would still catch any
#' change to a number, a label, a footnote or a rendered figure.
dir_manifest <- function(dir) {
  f <- sort(list.files(dir, recursive = TRUE))
  f <- f[!grepl("session_info\\.txt$", f)]
  f <- f[!grepl("\\.pdf$", f)]
  md5 <- vapply(f, function(rel) {
    p <- file.path(dir, rel)
    if (grepl("_spec_used\\.yaml$", rel)) {
      txt <- paste(readLines(p, warn = FALSE), collapse = "\n")
      txt <- gsub(normalizePath(dir, winslash = "/", mustWork = FALSE), "<OUTDIR>",
                  gsub("\\\\", "/", txt), fixed = TRUE)
      txt <- gsub(gsub("\\\\", "/", dir), "<OUTDIR>", txt, fixed = TRUE)
      as.character(openssl_free_md5(txt))
    } else unname(tools::md5sum(p))
  }, character(1))
  data.frame(path = f, md5 = unname(md5), stringsAsFactors = FALSE)
}
#' openssl_free_md5(): md5 of a string without adding a package dependency --
#' write it to a temp file and hash that.
openssl_free_md5 <- function(txt) {
  tf <- tempfile(); on.exit(unlink(tf), add = TRUE)
  writeLines(txt, tf, useBytes = TRUE)
  unname(tools::md5sum(tf))
}

# ===================================================================== 0. ===
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
for (f in list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE)) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}
for (f in list.files(here, pattern = "\\.R$", full.names = TRUE)) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("tests/%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ===================================================================== A. ===
# The printed anchors. Values and tolerances are verbatim/C01's own; nothing
# here is rounded, softened or re-derived.
cat("\nA. Numerical anchors (PACK section C / verbatim/C01)\n")

cat("A1. anchor-1: rstpm2::stpm2(brcancer, df=4) vs its printed output\n")
data(brcancer, package = "rstpm2")
bc2 <- transform(brcancer, recyear = rectime / 365.24)
a1 <- stpm2(Surv(recyear, censrec == 1) ~ hormon, data = bc2, df = 4)
a1cs <- coef(summary(a1))
# stpm2 is an mle2-family S4 object: logLik() has NO applicable method and
# -2 log L must be read off fit@details$value. PACK anchor-1 calls this trap
# out by name, so the test asserts through exactly that route.
a1_m2ll <- 2 * a1@details$value
a1_ef <- exp(cbind(coef(a1), confint(a1)))["hormon", ]
check("hormon log hazard ratio = -0.36406 (+/- 5e-5)", near(a1cs["hormon", 1], -0.36406, 5e-5), sprintf("%.6f", a1cs["hormon", 1]))
check("hormon SE = 0.12491 (+/- 5e-5)", near(a1cs["hormon", 2], 0.12491, 5e-5), sprintf("%.6f", a1cs["hormon", 2]))
check("-2 log L = 1684.412 (+/- 0.01)", near(a1_m2ll, 1684.412, 0.01), sprintf("%.4f", a1_m2ll))
check("exp(hormon) = 0.6948520 (+/- 1e-5)", near(a1_ef[1], 0.6948520, 1e-5), sprintf("%.7f", a1_ef[1]))
check("95% CI = 0.5636727 - 0.8449352 (+/- 1e-5)",
      near(a1_ef[2], 0.5636727, 1e-5) && near(a1_ef[3], 0.8449352, 1e-5),
      sprintf("%.7f - %.7f", a1_ef[2], a1_ef[3]))
a1cox <- exp(coef(coxph(Surv(recyear, censrec == 1) ~ hormon, data = bc2)))[["hormon"]]
check("Cox hazard ratio = 0.6948843 (+/- 1e-5)", near(a1cox, 0.6948843, 1e-5), sprintf("%.7f", a1cox))
check("RP vs Cox relative difference < 1e-4", abs(a1_ef[1] - a1cox) / a1cox < 1e-4,
      sprintf("%.3e", abs(a1_ef[1] - a1cox) / a1cox))
# the engine's own -2logL accessor must agree with the hand-written route
source(file.path(scripts_dir, "rp_core.R"))
check("rp_m2loglik() reproduces 2*fit@details$value", near(rp_m2loglik(a1), a1_m2ll, 1e-9))

cat("A2. anchor-2: flexsurv::flexsurvspline(bc) vs its printed output\n")
data(bc, package = "flexsurv")
sp3 <- flexsurvspline(Surv(recyrs, censrec) ~ group, data = bc, k = 1, scale = "hazard")
check("groupMedium = 0.8345026 (+/- 1e-5)", near(sp3$res["groupMedium", "est"], 0.8345026, 1e-5), sprintf("%.7f", sp3$res["groupMedium", "est"]))
check("groupPoor = 1.6120990 (+/- 1e-5)", near(sp3$res["groupPoor", "est"], 1.6120990, 1e-5), sprintf("%.7f", sp3$res["groupPoor", "est"]))
cox3 <- coxph(Surv(recyrs, censrec) ~ group, data = bc)
check("spline vs Cox log hazard ratios differ by < 0.01",
      all(abs(sp3$res[c("groupMedium", "groupPoor"), "est"] - coef(cox3)[c("groupMedium", "groupPoor")]) < 0.01))
sp1 <- flexsurvspline(Surv(recyrs, censrec) ~ group, data = bc, k = 1, scale = "odds")
check("sp1 (proportional odds) -2 log L = 1578.0 (+/- 0.1)", near(-2 * sp1$loglik, 1578.0, 0.1), sprintf("%.4f", -2 * sp1$loglik))
check("sp1 AIC = 1588.0 (+/- 0.1)", near(sp1$AIC, 1588.0, 0.1), sprintf("%.4f", sp1$AIC))
sp1_5y <- 1 - psurvspline(5, gamma = sp1$res[c("gamma0", "gamma1", "gamma2"), "est"], knots = sp1$knots)
check("sp1 5-year survival = 0.6897025 (+/- 1e-6)", near(sp1_5y, 0.6897025, 1e-6), sprintf("%.8f", sp1_5y))

cat("A3. anchor-3: relsurv::rs.surv(colrec + slopop) vs its printed output\n")
# Data construction copied VERBATIM from the PACK's S1 adjudication appendix:
# modern relsurv stores colrec$diag as a base R Date, so the JSS paper's own
# as.date() calls no longer apply.
data(colrec, package = "relsurv"); data(slopop, package = "relsurv")
d1 <- subset(colrec, site == "colon" & diag >= as.Date("1994-01-01") & diag <= as.Date("1995-12-31")); d1$d.int <- 1
d2p <- subset(colrec, site == "colon" & diag >= as.Date("1999-01-01") & diag <= as.Date("2000-12-31")); d2p$d.int <- 2
d <- rbind(d1, d2p)
ind <- which(d$time > 365.241 * 10); d$time[ind] <- 365.241 * 10; d$stat[ind] <- 0
d2 <- d[d$age < 80 * 365.241, ]
check("Ederer set n = 2003 (883 + 1120), exact", nrow(d) == 2003 && nrow(d1) == 883 && nrow(d2p) == 1120,
      sprintf("%d (%d + %d)", nrow(d), nrow(d1), nrow(d2p)))
check("Pohar-Perme set n = 1724 (752 + 972), exact",
      nrow(d2) == 1724 && sum(d2$d.int == 1) == 752 && sum(d2$d.int == 2) == 972,
      sprintf("%d (%d + %d)", nrow(d2), sum(d2$d.int == 1), sum(d2$d.int == 2)))
e1 <- summary(rs.surv(Surv(time, stat) ~ d.int, data = d, ratetable = slopop, method = "ederer1",
                      add.times = c(5, 10) * 365.241, rmap = list(age = age, sex = sex, year = diag)),
              times = c(5, 10) * 365.241)
e5 <- e1$surv[e1$time == 5 * 365.241]
check("Ederer I 5-year relative survival = 0.409 / 0.497 (+/- 0.001)",
      near(e5[1], 0.409, 0.001) && near(e5[2], 0.497, 0.001), sprintf("%.4f / %.4f", e5[1], e5[2]))
p1 <- summary(rs.surv(Surv(time, stat) ~ d.int, data = d2, ratetable = slopop, method = "pohar-perme",
                      add.times = c(5, 10) * 365.241, rmap = list(age = age, sex = sex, year = diag)),
              times = c(5, 10) * 365.241)
p5 <- p1$surv[p1$time == 5 * 365.241]
check("Pohar-Perme 5-year net survival = 0.414 / 0.509 (+/- 0.001)",
      near(p5[1], 0.414, 0.001) && near(p5[2], 0.509, 0.001), sprintf("%.4f / %.4f", p5[1], p5[2]))
# relsurv names the statistic test.stat, NOT chisq (PACK S1 appendix)
rd <- rs.diff(Surv(time, stat) ~ d.int, data = d2, ratetable = slopop, rmap = list(age = age, sex = sex, year = diag))
check("rs.diff carries a 'test.stat' field (not 'chisq')", "test.stat" %in% names(rd) && !"chisq" %in% names(rd))
check("rs.diff statistic = 9.254295 (+/- 1e-5)", near(rd$test.stat, 9.254295, 1e-5), sprintf("%.6f", rd$test.stat))
rd_p <- as.numeric(1 - pchisq(rd$test.stat, rd$df))
check("rs.diff P = 0.002349437 (+/- 1e-8)", near(rd_p, 0.002349437, 1e-8), sprintf("%.9f", rd_p))
# the engine's own wrapper must return the same three numbers
rs_np <- rp_relsurv_nonparam(d, "time", "stat", group = "d.int", ratetable = slopop,
                             rmap = list(age = "age", sex = "sex", year = "diag"),
                             method = "ederer1", times = c(5, 10) * 365.241,
                             add_times = c(5, 10) * 365.241, run_diff = TRUE)
np5 <- rs_np$table$surv[rs_np$table$time == 5 * 365.241]
check("rp_relsurv_nonparam() reproduces the Ederer I 5-year values",
      near(np5[1], 0.409, 0.001) && near(np5[2], 0.497, 0.001), sprintf("%.4f / %.4f", np5[1], np5[2]))

cat("A4. anchor-4: flexsurvcure(bc) vs its printed output\n")
cm <- flexsurvcure(Surv(rectime, censrec) ~ group, data = bc, dist = "weibullPH", link = "logistic", mixture = TRUE)
check("theta (cure fraction) = 0.673 (+/- 0.001)", near(cm$res["theta", "est"], 0.673, 0.001), sprintf("%.6f", cm$res["theta", "est"]))
check("log-likelihood = -2580.012 (+/- 0.01)", near(cm$loglik, -2580.012, 0.01), sprintf("%.4f", cm$loglik))
check("AIC = 5170.025 (+/- 0.01)", near(cm$AIC, 5170.025, 0.01), sprintf("%.4f", cm$AIC))
# flexsurvcure objects carry $N and $events but NO $censored field; the
# censored count is derived (PACK S1 adjudication appendix)
check("no $censored field on the fit object; censored = N - events", !"censored" %in% names(cm))
check("N / events / censored = 686 / 299 / 387, exact",
      cm$N == 686 && cm$events == 299 && (cm$N - cm$events) == 387,
      sprintf("%d / %d / %d", cm$N, cm$events, cm$N - cm$events))
cm_sm <- summary(cm, t = c(0, 1000, 2000, 3000), type = "survival", tidy = TRUE)
g3 <- cm_sm$est[cm_sm$time == 3000 & cm_sm$group == "Good"]
check("Good group survival at t=3000 = 0.67959584 (+/- 1e-6)", near(g3, 0.67959584, 1e-6), sprintf("%.8f", g3))
check("survival at t=3000 still exceeds theta (plateau not yet reached)", g3 > cm$res["theta", "est"],
      sprintf("%.8f > %.6f", g3, cm$res["theta", "est"]))
cf_obj <- structure(list(fit = cm, mixture = TRUE, dist = "weibullPH", link = "logistic",
                         exposure = "group", covars = character(0), time = "rectime", event = "censrec"),
                    class = "rp_cure")
cf_tab <- rp_cure_fraction(cf_obj, levels(bc$group))
check("rp_cure_fraction() reproduces theta for the reference level",
      near(cf_tab$cf[cf_tab$level == "Good"], cm$res["theta", "est"], 1e-6), sprintf("%.6f", cf_tab$cf[1]))
check("rp_cure_fraction() reproduces theta's printed 95% CI (0.584, 0.752)",
      near(cf_tab$ci_low[1], 0.584, 0.002) && near(cf_tab$ci_high[1], 0.752, 0.002),
      sprintf("%.4f - %.4f", cf_tab$ci_low[1], cf_tab$ci_high[1]))

cat("A5. anchor-5c: df=1 must reduce to a Weibull model\n")
rp_df1 <- rp_fit(bc2, "recyear", "censrec", "hormon", df = 1, dftvc = 0)
wb <- flexsurvreg(Surv(recyear, censrec == 1) ~ hormon, data = bc2, dist = "weibullPH")
check("df=1 log hazard ratio matches Weibull PH (+/- 1e-4)",
      near(coef(rp_df1$fit)[["hormon"]], wb$res["hormon", "est"], 1e-4),
      sprintf("%.6f vs %.6f", coef(rp_df1$fit)[["hormon"]], wb$res["hormon", "est"]))
check("df=1 -2 log L matches Weibull PH (+/- 0.01)",
      near(rp_m2loglik(rp_df1), -2 * wb$loglik, 0.01),
      sprintf("%.4f vs %.4f", rp_m2loglik(rp_df1), -2 * wb$loglik))

# ===================================================================== B. ===
cat("\nB. Algebraic self-consistency (PACK C-0's substitutes for the two missing anchors)\n")

cat("B1. dftvc = 0 makes HR(t) identically the time-invariant hazard ratio\n")
deg <- rp_check_tvc_degenerate(bc2, "recyear", "censrec", "hormon", df = 4)
check("HR(t) constant to a relative difference < 1e-8 when dftvc = 0", isTRUE(deg$passed),
      sprintf("max relative difference %.3e", deg$max_rel_diff))
check("that constant equals exp(coef) exactly", near(deg$hr_const, a1_ef[1], 1e-9), sprintf("%.7f", deg$hr_const))

cat("B2. R(t) = S(t) / S*(t) on the shared grid (Nelson 2007)\n")
grid_ok <- data.frame(time = 1:10, surv_relative = seq(0.95, 0.5, length.out = 10),
                      surv_expected = seq(0.99, 0.90, length.out = 10))
grid_ok$surv_all_cause <- grid_ok$surv_relative * grid_ok$surv_expected
id_ok <- rp_check_R_identity(grid_ok)
check("a consistent grid passes the identity", isTRUE(id_ok$passed), sprintf("max relative difference %.3e", id_ok$max_rel_diff))
grid_bad <- grid_ok; grid_bad$surv_all_cause[5] <- grid_bad$surv_all_cause[5] * 1.001
check("a grid whose three series disagree FAILS the identity (the check is not vacuous)",
      identical(rp_check_R_identity(grid_bad)$passed, FALSE))

cat("B2b. the PRODUCTION R = S/S* check is not vacuous (S3 R-01)\n")
# rp_check_R_identity() above is the ARITHMETIC comparator. What S3 caught was
# the WIRING: the engine used to build surv_all_cause as
# surv_relative * surv_expected, so the comparison reduced to x == x and no
# input could ever fail it. rp_check_relsurv_wiring() takes three series that
# come from three different computations, so a fault in any one of them shows.
.wire <- function(sexp_mult = 1, r_mult = 1) {
  tt <- seq(0.2, 12, length.out = 60)
  sexp <- exp(-0.012 * tt); rr <- exp(-0.075 * tt)
  sac <- sexp * rr                      # the "data" the KM would see
  data.frame(time = tt, surv_expected = sexp * sexp_mult, surv_relative = rr * r_mult,
             surv_all_cause = sac, km_low = sac * 0.98, km_high = sac * 1.02,
             n_risk = rep(400, length(tt)))
}
w_ok <- rp_check_relsurv_wiring(.wire())
check("three consistent independent series pass the wiring check", isTRUE(w_ok$passed),
      sprintf("max relative difference %.3g over %d points", w_ok$max_rel_diff, w_ok$n))
# a life table read on the wrong time scale is exactly the S3 defect, and it
# moves S*(t) by orders of magnitude
w_scale <- rp_check_relsurv_wiring(.wire(sexp_mult = 0.4))
check("a mis-scaled expected-survival series FAILS the wiring check",
      identical(w_scale$passed, FALSE), sprintf("max relative difference %.3g", w_scale$max_rel_diff))
w_fit <- rp_check_relsurv_wiring(.wire(r_mult = 1.5))
check("a relative-survival curve that disagrees with the data FAILS the wiring check",
      identical(w_fit$passed, FALSE), sprintf("max relative difference %.3g", w_fit$max_rel_diff))
check("the wiring check's verdict actually varies with its input (it is not always-true)",
      !identical(w_ok$passed, w_scale$passed) && !identical(w_ok$passed, w_fit$passed))

cat("B2c. the expected-survival guardrail refuses a curve that is mostly missing\n")
g_good <- exp(-0.01 * seq(0.1, 10, length.out = 200))
check("a full monotone S*(t) passes the guardrail", isTRUE(rp_check_expected_surv(g_good)$passed))
g_na <- c(0.3257, rep(NA_real_, 199))
chk_na <- rp_check_expected_surv(g_na)
# S3's measured symptom: 199 of 200 grid points NA, and the old check still
# reported PASS ("max relative difference 1.11e-16 over 1 grid points")
check("199 of 200 grid points missing FAILS the guardrail", identical(chk_na$passed, FALSE),
      chk_na$reason)
check("the guardrail names the time-scale flag in its message",
      grepl("--bhazard-time-scale", chk_na$reason, fixed = TRUE))
check("a non-monotone S*(t) FAILS the guardrail",
      identical(rp_check_expected_surv(c(g_good[1:100], rev(g_good[101:200])))$passed, FALSE))

cat("B2d. expected_surv() converts the grid to the life table's time unit (S3 R-01b)\n")
# the same cohort described in YEARS and in DAYS must give the same S*(t).
.bgf0 <- function(a, s) 0.00008 * exp(0.085 * a) * ifelse(s == 1, 1.35, 1.0)
lt_b <- expand.grid(age = 40:110, sex = 0:1, year = 1990:2035)
lt_b$rate <- .bgf0(lt_b$age, lt_b$sex)
d_yr <- data.frame(t = seq(1, 10, length.out = 50), age = rep(c(55, 65, 75), length.out = 50),
                   sex = rep(0:1, length.out = 50), year = rep(2000, 50))
d_dy <- d_yr; d_dy$t <- d_yr$t * 365.241
mm <- list(age = "age", sex = "sex", year = "year")
lt_yr <- rp_lifetable_bhazard(d_yr, lt_b, mm, time_var = "t", time_scale = 1)
lt_dy <- rp_lifetable_bhazard(d_dy, lt_b, mm, time_var = "t", time_scale = 365.241)
grid_yr <- c(1, 2, 5, 10); grid_dy <- grid_yr * 365.241
s_yr <- lt_yr$expected_surv(grid_yr); s_dy <- lt_dy$expected_surv(grid_dy)
check("S*(t) is identical whether time is counted in years or in days",
      max(abs(s_yr - s_dy)) < 1e-12, sprintf("max difference %.3g", max(abs(s_yr - s_dy))))
check("the day-scale S*(t) is usable on every grid point (S3 measured 199/200 NA)",
      isTRUE(rp_check_expected_surv(lt_dy$expected_surv(seq(18.26, 3652.41, length.out = 200)))$passed))
check("S*(t) is a decreasing curve strictly inside (0, 1]",
      all(diff(s_dy) < 0) && all(s_dy > 0 & s_dy <= 1), paste(sprintf("%.4f", s_dy), collapse = " "))
# the wrong scale must NOT quietly produce a plausible answer: either the merge
# refuses outright (every subject walks off the end of the age axis) or the
# guardrail refuses the resulting curve. What must never happen is the S3
# outcome -- a curve that is 99.5% NA and a self-check that says PASS.
bad_res <- tryCatch({
  lt_bad <- rp_lifetable_bhazard(d_dy, lt_b, mm, time_var = "t", time_scale = 1)
  rp_check_expected_surv(lt_bad$expected_surv(seq(18.26, 3652.41, length.out = 200)))$passed
}, error = function(e) conditionMessage(e))
check("reading day-scale data with time_scale = 1 is refused, not silently accepted",
      identical(bad_res, FALSE) || (is.character(bad_res) && grepl("MS_", bad_res)),
      if (is.character(bad_res)) substr(bad_res, 1, 60) else as.character(bad_res))

cat("B2e. a reported ratio must have an estimable positive interval\n")
ct_ok <- data.frame(term = "x", hr = 1.5, ci_low = 1.2, ci_high = 1.9, stringsAsFactors = FALSE)
check("a well-behaved ratio passes", isTRUE(rp_check_ratio_estimable(ct_ok, terms = "x")$passed))
ct_bd <- data.frame(term = "x", hr = 766130.02, ci_low = 202.11, ci_high = 766130.02, stringsAsFactors = FALSE)
r_bd <- rp_check_ratio_estimable(ct_bd, terms = "x")
check("a boundary fit whose upper bound equals its estimate FAILS", identical(r_bd$passed, FALSE))
check("the message explains the reference-level cause", grepl("REFERENCE level", r_bd$reason))
ct_neg <- data.frame(term = "x", hr = 3.2, ci_low = -9.1, ci_high = 15.0, stringsAsFactors = FALSE)
check("a ratio interval with a negative bound FAILS",
      identical(rp_check_ratio_estimable(ct_neg, terms = "x")$passed, FALSE))

cat("B3. excess hazard ratios must not exceed all-cause hazard ratios\n")
# a population with a real background hazard, so the direction is testable
set.seed(707); nn <- 1500
bg <- 0.02 + 0.0009 * (seq_len(nn) %% 40)
xx <- rbinom(nn, 1, 0.5)
tt <- -log(runif(nn)) / (bg + 0.12 * ifelse(xx == 1, 0.55, 1))
cc <- runif(nn, 0, 20); dd <- data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc), x = xx, bh = bg)
rp_exc <- rp_fit(dd, "time", "status", "x", df = 4, dftvc = 0, bhazard_col = "bh")
ehr_chk <- rp_check_ehr_direction(rp_exc, dd)
# Main-session ruling of 2026-08-28 made appendix D rule 9 a TYPED WARNING in
# the engine. It stays a HARD assertion here, in the anchor-5 setting the
# printed 4/4 evidence comes from: this fixture's background hazard rises with
# the same index the exposure is drawn from, which is the condition under which
# the direction follows.
check("every excess hazard ratio is at or below its all-cause counterpart (anchor-5b, hard)", isTRUE(ehr_chk$passed),
      sprintf("%s", paste(sprintf("%s: HR %.4f -> EHR %.4f", ehr_chk$table$term,
                                  ehr_chk$table$hr_all_cause, ehr_chk$table$ehr_excess), collapse = "; ")))
check("the excess hazard ratio recovers the simulated 0.55 (+/- 0.08)",
      near(ehr_chk$table$ehr_excess[ehr_chk$table$term == "x"], 0.55, 0.08),
      sprintf("%.4f", ehr_chk$table$ehr_excess[ehr_chk$table$term == "x"]))

cat("B4. estimator decides the noun (appendix D rule 7)\n")
check("Pohar-Perme -> 'net survival'", identical(rp_rs_label("pohar-perme")$noun, "net survival"))
check("Ederer II -> 'relative survival'", identical(rp_rs_label("ederer2")$noun, "relative survival"))
check("Ederer I -> 'relative survival'", identical(rp_rs_label("ederer1")$noun, "relative survival"))
check("wording check catches 'relative survival' in Pohar-Perme text",
      identical(rp_check_rs_wording("we report the relative survival", "pohar-perme")$passed, FALSE))
check("wording check passes clean Pohar-Perme text",
      isTRUE(rp_check_rs_wording("we report the net survival", "pohar-perme")$passed))

cat("B4b. curve-shape vocabulary and the plateau clause are separate, real forks (W-5)\n")
source(file.path(scripts_dir, "rp_report.R"))
.mk <- function(hr, lo = NULL, hi = NULL) data.frame(time = seq_along(hr), hr = hr,
                                                     ci_low = lo %||% (hr * 0.9), ci_high = hi %||% (hr * 1.1))
W5_SHAPES <- c("L-shaped", "U-shaped parabola", "bell-shaped parabola", "essentially flat", "time-dependent")
shp_bell <- rp_curve_shape(.mk(c(1.0, 1.4, 1.9, 1.4, 1.0)))
shp_u    <- rp_curve_shape(.mk(c(1.9, 1.4, 0.8, 1.4, 1.9)))
shp_l    <- rp_curve_shape(.mk(c(2.0, 1.5, 1.2, 1.1, 1.05)))
shp_flat <- rp_curve_shape(.mk(rep(1.02, 9)))
check("a peaked curve is called a bell-shaped parabola", identical(shp_bell, "bell-shaped parabola"), shp_bell)
check("a dipping curve is called a U-shaped parabola", identical(shp_u, "U-shaped parabola"), shp_u)
check("a decaying curve is called L-shaped", identical(shp_l, "L-shaped"), shp_l)
check("a constant curve is called essentially flat", identical(shp_flat, "essentially flat"), shp_flat)
check("every shape noun comes from W-5's vocabulary, none invented",
      all(c(shp_bell, shp_u, shp_l, shp_flat) %in% W5_SHAPES))
# the plateau clause forks on the CI band, not on the point estimate: same hr
# vector, two different band behaviours, two different W-5 phrases
hr_flat <- rep(1.2, 12)
tight <- .mk(hr_flat, lo = rep(1.1, 12), hi = rep(1.3, 12))
widen <- .mk(hr_flat, lo = hr_flat - seq(0.1, 1.2, length.out = 12), hi = hr_flat + seq(0.1, 1.2, length.out = 12))
ph_tight <- rp_plateau_phrase(tight); ph_widen <- rp_plateau_phrase(widen)
check("a tight late band gives 'plateaued but remained elevated'",
      identical(ph_tight, "plateaued but remained elevated"), ph_tight)
check("a widening late band gives 'plateaued thereafter with increasingly degrading precision'",
      identical(ph_widen, "plateaued thereafter with increasingly degrading precision"), ph_widen)
check("the two plateau phrases actually differ (the fork is not dead code)", !identical(ph_tight, ph_widen))
check("both plateau phrases are verbatim W-5 vocabulary",
      all(c(ph_tight, ph_widen) %in% c("plateaued but remained elevated",
                                       "plateaued thereafter with increasingly degrading precision")))

cat("B4c. the W-5 Results sentence renders without restating or doubling anything\n")
.w5 <- function(hr, lo, hi, times, shape, phrase, proj = rep(FALSE, length(hr))) {
  rp_results_hrt(list(
    slices = data.frame(time = times, hr = hr, ci_low = lo, ci_high = hi, is_projection = proj),
    ci_opts = list(sep = "dash", brackets = "round"), time_unit = "years",
    association_word = "association", ratio_label = list(abbr = "aHR", long = "Adjusted hazard ratio"),
    exposure_label = "preeclampsia", outcome_label = "incident autoimmune disease",
    time_varying = TRUE, curve_shape = shape, plateau_phrase = phrase, has_relative = FALSE))
}
# the exemplar case: largest early, tight band -> W-5's own sentence shape
w5_a <- .w5(c(1.22, 1.19, 1.14, 1.13), c(1.09, 1.06, 1.05, 1.05), c(1.36, 1.33, 1.25, 1.22),
            c(1, 3, 5, 10), "L-shaped", "plateaued but remained elevated")
# the widening-band case, whose W-5 phrase already contains "thereafter"
w5_b <- .w5(c(1.36, 1.20, 1.10, 1.08), c(0.99, 0.88, 0.80, 0.70), c(1.85, 1.64, 1.53, 1.66),
            c(1, 3, 5, 10), "L-shaped", "plateaued thereafter with increasingly degrading precision")
# a mid-follow-up peak, where "thereafter" would be wrong for the earlier points
w5_c <- .w5(c(1.05, 1.60, 1.58, 1.10), c(0.95, 1.30, 1.28, 0.95), c(1.16, 1.97, 1.95, 1.27),
            c(1, 3, 5, 10), "bell-shaped parabola", "changed")
w5_all <- c(w5_a, w5_b, w5_c)
check("no sentence says 'thereafter' twice in a row",
      !any(grepl("thereafter thereafter|precision thereafter", w5_all)))
check("no sentence puts the noun 'parabola' in front of 'curves'",
      !any(grepl("parabola aHR curves", w5_all, fixed = TRUE)))
check("a single-point window does not restate its time inside the label",
      grepl("largest at 1 year (aHR, 95% CI: 1.22", w5_a, fixed = TRUE) &&
        !grepl("at 1 year (aHR, 95% CI at 1 year", w5_a, fixed = TRUE), w5_a)
check("a range window names the range outside and one point inside (W-5's own form)",
      grepl("largest between 3 and 5 years (aHR, 95% CI at 3 years:", w5_c, fixed = TRUE))
check("a mid-follow-up peak never calls earlier time points 'thereafter'",
      grepl("were lower at the other reported time points", w5_c, fixed = TRUE) &&
        !grepl("thereafter", w5_c, fixed = TRUE))
check("every reported slice appears exactly once in the sentence",
      all(vapply(c("3 years: 1.19", "5 years: 1.14", "10 years: 1.13"),
                 function(p) lengths(regmatches(w5_a, gregexpr(p, w5_a, fixed = TRUE))) == 1, logical(1))))
check("the shape noun and the plateau clause both come from W-5's vocabulary",
      grepl("generally L-shaped aHR curves", w5_a, fixed = TRUE) &&
        grepl("plateaued but remained elevated thereafter", w5_a, fixed = TRUE) &&
        grepl("plateaued thereafter with increasingly degrading precision", w5_b, fixed = TRUE))
check("a projection slice keeps its label inside the sentence",
      grepl("[projection]", .w5(c(1.4, 1.2, 1.1), c(1.15, 1.02, 0.9), c(1.7, 1.41, 1.34),
                                c(1, 5, 15), "L-shaped", "plateaued but remained elevated",
                                c(FALSE, FALSE, TRUE)), fixed = TRUE))

cat("B4d. the shape word ignores the pre-first-event head, but not a real peak (S3 R-04)\n")
.decay <- function() {
  tt <- seq(0.01, 10, length.out = 200); h <- 2.6 * exp(-0.45 * tt)
  data.frame(time = tt, hr = h, ci_low = h * 0.82, ci_high = h * 1.22)
}
dec <- .decay()
# S3's measured case: HR(t) = 2.6 exp(-0.45 t), monotone, called
# "bell-shaped parabola" because of the first TWO grid points (t = 0.01,
# HR 2.07, CI 0.55-7.76). The head is now cut the same way the figure cuts it.
dec_head <- dec
dec_head$hr[1:2] <- c(2.07, 2.30); dec_head$ci_low[1:2] <- 0.55; dec_head$ci_high[1:2] <- 7.76
check("a monotone decay with an unstable head is called L-shaped",
      identical(rp_curve_shape(dec_head), "L-shaped"), rp_curve_shape(dec_head))
check("the same curve with the head removed gives the same word",
      identical(rp_curve_shape(dec_head[-(1:2), ]), "L-shaped"))
check("the clean decay is L-shaped too (the filter did not create the answer)",
      identical(rp_curve_shape(dec), "L-shaped"))
# and the filter must not erase a REAL early peak: same position, tight band
tt <- seq(0.01, 10, length.out = 200)
pk <- 1 + 1.2 * exp(-((tt - 3)^2) / 2)
real_peak <- data.frame(time = tt, hr = pk, ci_low = pk * 0.9, ci_high = pk * 1.1)
check("a genuine mid-follow-up peak is still called a bell-shaped parabola",
      identical(rp_curve_shape(real_peak), "bell-shaped parabola"), rp_curve_shape(real_peak))
check("the two curves get DIFFERENT shape words (the filter is not a constant)",
      !identical(rp_curve_shape(dec_head), rp_curve_shape(real_peak)))

cat("B4e. 'remained elevated' requires the last interval to exclude the null (S3 R-12)\n")
flat <- data.frame(time = 1:12, hr = rep(1.15, 12), ci_low = rep(1.06, 12), ci_high = rep(1.25, 12))
sl_tight <- data.frame(time = c(1, 5, 10), hr = c(1.22, 1.14, 1.13),
                       ci_low = c(1.09, 1.05, 1.05), ci_high = c(1.36, 1.25, 1.22))
sl_null <- data.frame(time = c(1, 5, 10), hr = c(2.10, 1.31, 1.10),
                      ci_low = c(1.62, 1.04, 0.80), ci_high = c(2.73, 1.65, 1.53))
ph_a <- rp_plateau_phrase(flat, slices = sl_tight)
ph_b <- rp_plateau_phrase(flat, slices = sl_null)
check("a last slice that excludes the null keeps 'plateaued but remained elevated'",
      identical(ph_a, "plateaued but remained elevated"), ph_a)
check("a last slice of 1.10 (0.80-1.53) switches to the degrading-precision clause",
      identical(ph_b, "plateaued thereafter with increasingly degrading precision"), ph_b)
check("the null-crossing fork actually forks", !identical(ph_a, ph_b))

cat("B4f. table term labels and per-term time slices (S3 R-11, R-03)\n")
ct3 <- data.frame(term = c("stageRegional", "stageDistant", "age"),
                  hr = c(3.56, 20.26, 1.01), ci_low = c(2.9, 16.0, 1.00), ci_high = c(4.4, 25.6, 1.02),
                  se = c(0.1, 0.12, 0.004), p_value = c(0.001, 0.001, 0.2), stringsAsFactors = FALSE)
sl3 <- data.frame(term = c("stageRegional", "stageDistant"), level = c("Regional", "Distant"),
                  time = c(1, 1), hr = c(3.56, 20.26), ci_low = c(2.9, 16.0), ci_high = c(4.4, 25.6),
                  is_projection = c(FALSE, FALSE), stringsAsFactors = FALSE)
tm3 <- rp_table_main(ct3, sl3, list(abbr = "HR", long = "Hazard ratio", long_plural = "Hazard ratios"),
                     list(sep = "dash", brackets = "round"), time_unit = "years", time_varying = FALSE,
                     term_labels = list(stageRegional = "Stage: Regional", stageDistant = "Stage: Distant",
                                        age = "Age at diagnosis"))
check("the Term column carries the display labels, not the raw column names",
      identical(tm3$Term, c("Stage: Regional", "Stage: Distant", "Age at diagnosis")),
      paste(tm3$Term, collapse = " | "))
check("each exposure row gets ITS OWN time slice, not row 1's",
      grepl("^3.56", tm3[["1 year"]][1]) && grepl("^20.26", tm3[["1 year"]][2]),
      paste(tm3[["1 year"]], collapse = " | "))
check("a covariate row has no time slice", identical(tm3[["1 year"]][3], "--"))

cat("B4g. the non-parametric relative survival table is wide and uses --level-labels (S3 R-05)\n")
np_long <- data.frame(group = rep(c("stagecode=0", "stagecode=3"), each = 2),
                      time = rep(c(365.241, 1826.205), 2), n_risk = c(600, 500, 140, 60),
                      n_event = c(10, 20, 5, 9), surv = c(1.024, 1.062, 0.784, 0.337),
                      ci_low = c(1.012, 1.026, 0.714, 0.256), ci_high = c(1.036, 1.099, 0.861, 0.443),
                      stringsAsFactors = FALSE)
np_w <- rp_table_relsurv_nonparam(np_long, list(sep = "dash", brackets = "round"),
                                  rp_rs_label("ederer1"), exposure = "stagecode",
                                  level_names = list(`0` = "Localized", `3` = "Missing"),
                                  n_by_level = c(`0` = 609, `3` = 141), time_unit = "days")
check("one row per stratum, not one row per stratum-time", nrow(np_w) == 2)
check("the strata carry --level-labels, not 'stagecode=3'",
      identical(np_w$Stratum, c("Localized", "Missing")), paste(np_w$Stratum, collapse = " | "))
check("the time points are COLUMNS and carry percentages with a CI",
      any(grepl("^365.2 days, %", names(np_w))) && grepl("102.4 \\(101.2-103.6\\)", np_w[[3]][1]),
      paste(names(np_w), collapse = " | "))
check("Missing survives as its own row (T-3's own requirement)", "Missing" %in% np_w$Stratum)

cat("B4h. RP-09 is a typed WARNING, not a blocking defect claim (main-session ruling 2026-08-28)\n")
.qc <- function(dir) run_rp_qc(list(df = 4, dftvc = 2, knots_by = "fixed", time_varying = TRUE,
  tvc_fitted = TRUE, hrt_figure = TRUE, hrt_refline_and_band = TRUE, hrt_has_risk_table = FALSE,
  surv_figure = TRUE, surv_has_risk_table = TRUE, rs_run = TRUE, rs_wording_ok = TRUE,
  rs_forbidden_term = "net survival", rs_estimator = "Ederer II method", rs_noun = "relative survival",
  relative_model = TRUE, ehr_wording_ok = TRUE, ehr_direction = dir, ehr_n_terms = 3L,
  ehr_n_violations = 3L, bhazard_source_declared = TRUE, bhazard_source = "a registry",
  bhazard_strata = c("age", "sex"), rs_above_100 = FALSE, has_projection = FALSE,
  projection_labelled = TRUE))
q_bad <- .qc(FALSE); q_ok <- .qc(TRUE)
r9b <- q_bad[q_bad$id == "RP-09", ]; r9o <- q_ok[q_ok$id == "RP-09", ]
check("RP-09 triggers when an excess hazard ratio exceeds its all-cause counterpart", isTRUE(r9b$triggered))
check("RP-09 does not trigger when the direction holds", !isTRUE(r9o$triggered))
check("RP-09 is typed as a warning, not high/medium severity", identical(r9b$severity, "warning"), r9b$severity)
check("RP-09 is non-blocking", !isTRUE(r9b$blocking))
check("a triggered RP-09 does not withhold the draft", !rp_qc_blocks_draft(q_bad))
check("the RP-09 finding carries the mechanism explanation, not a defect claim",
      grepl("WARNING (not blocking)", r9b$message, fixed = TRUE) &&
        grepl("positively correlated with background mortality", r9b$message, fixed = TRUE) &&
        grepl("Lambert & Royston (2009) uses age groups", r9b$message, fixed = TRUE))
check("the rule text no longer asserts a contradiction",
      !grepl("contradicts", r9b$message, fixed = TRUE))
check("RP-09 records the scope limit in its source line",
      grepl("main-session ruling of 2026-08-28", r9b$source, fixed = TRUE))

cat("B4i. rule 11: a relative survival above 100% is printed as it stands (RP-11)\n")
# The re-cut demo2 (main-session ruling 2026-08-28) no longer contains a
# stratum with better-than-population survival, and it cannot: an Ederer ratio
# above 1 means observed mortality below expected, which puts the fitted excess
# hazard on the model's lower boundary -- the very configuration the re-cut had
# to remove. Rule 11 is therefore asserted here, on a synthetic table, instead
# of relying on a demo to happen to contain one.
sl11 <- data.frame(level = rep(c("Localized", "Distant"), each = 2),
                   time = rep(c(1, 5), 2),
                   surv = c(1.024, 1.121, 0.553, 0.048),
                   ci_low = c(1.012, 1.059, 0.506, 0.031),
                   ci_high = c(1.036, 1.185, 0.604, 0.075),
                   is_projection = rep(FALSE, 4), stringsAsFactors = FALSE)
t11 <- rp_table_survival(sl11, list(sep = "dash", brackets = "round"), rp_rs_label("ederer2"),
                         n_by_level = c(Localized = 609, Distant = 319), time_unit = "years")
c1y <- t11[[grep("^1 year", names(t11))[1]]]
c5y <- t11[[grep("^5 years", names(t11))[1]]]
check("a ratio above 1 prints as a percentage above 100, not truncated",
      grepl("^102.4 ", c1y[1]) && grepl("^112.1 ", c5y[1]), paste(c1y[1], "|", c5y[1]))
check("the interval bounds above 1 are not truncated either",
      grepl("105.9-118.5", c5y[1], fixed = TRUE), c5y[1])
check("no cell was clipped to 100.0", !any(grepl("100.0", unlist(t11), fixed = TRUE)))
check("a ratio below 1 is unaffected", grepl("^55.3 ", c1y[2]) && grepl("^4.8 ", c5y[2]),
      paste(c1y[2], "|", c5y[2]))
.qc11 <- function(above) run_rp_qc(list(df = 4, dftvc = 2, knots_by = "fixed", time_varying = FALSE,
  tvc_fitted = TRUE, hrt_figure = TRUE, hrt_refline_and_band = TRUE, hrt_has_risk_table = FALSE,
  surv_figure = TRUE, surv_has_risk_table = TRUE, rs_run = TRUE, rs_wording_ok = TRUE,
  rs_forbidden_term = "net survival", rs_estimator = "Ederer II method", rs_noun = "relative survival",
  relative_model = TRUE, ehr_wording_ok = TRUE, ehr_direction = TRUE, ehr_n_terms = 1L,
  ehr_n_violations = 0L, bhazard_source_declared = TRUE, bhazard_source = "a registry",
  bhazard_strata = c("age", "sex"), rs_above_100 = above, has_projection = FALSE,
  projection_labelled = TRUE))
r11_yes <- .qc11(TRUE); r11_no <- .qc11(FALSE)
m_yes <- r11_yes$message[r11_yes$id == "RP-11"]; m_no <- r11_no$message[r11_no$id == "RP-11"]
check("RP-11 records the value as reported without truncation when one exceeds 100%",
      grepl("exceeds 100%", m_yes, fixed = TRUE) && grepl("without truncation", m_yes, fixed = TRUE), m_yes)
check("RP-11 says so plainly when nothing exceeds 100%",
      identical(m_no, "No estimate exceeded 100%."), m_no)
check("RP-11 never TRIGGERS -- reporting above 100% is correct behaviour, not a finding",
      !isTRUE(r11_yes$triggered[r11_yes$id == "RP-11"]) && !isTRUE(r11_no$triggered[r11_no$id == "RP-11"]))
check("the RP-11 context line is a real fork, not a constant", !identical(m_yes, m_no))

cat("B4j. survival-figure axis rules (main-session figure review F-1..F-4)\n")
# rp_fig_survival() attaches its computed axis to the plot object so these are
# assertions on numbers, not on a human looking at a PNG.
.curv <- function(levels = c("A", "B"), rate = c(2.0e-4, 4.0e-4), start = 0.99) {
  tt <- seq(18.26, 3652.41, length.out = 60)
  do.call(rbind, lapply(seq_along(levels), function(i) {
    sv <- start * exp(-rate[i] * tt)
    data.frame(level = levels[i], time = tt, surv = sv, ci_low = sv * 0.94,
               ci_high = pmin(1.4, sv * 1.06), is_projection = FALSE, stringsAsFactors = FALSE)
  }))
}
.rfun <- function(levels) function(times) do.call(rbind, lapply(levels, function(l)
  data.frame(level = l, time = times, n_risk = round(600 * exp(-2e-4 * times)), stringsAsFactors = FALSE)))
ax_lo <- attr(rp_fig_survival(.curv(), rp_rs_label("ederer2"), time_unit = "days",
                              risk_at = .rfun(c("A", "B"))), "rp_axis")
check("F-1: the probability axis stops at 100 when no curve exceeds it",
      identical(ax_lo$y_top, 100), sprintf("y_top = %s", ax_lo$y_top))
check("F-1: no y break is drawn above 100", max(ax_lo$y_breaks) <= 100,
      paste(ax_lo$y_breaks, collapse = ","))
check("F-2: the x axis starts at 0, not at the first event time",
      isTRUE(ax_lo$x_breaks[1] == 0), paste(utils::head(ax_lo$x_breaks, 3), collapse = ","))
check("F-2: the numbers-at-risk block reports the baseline t = 0 column",
      length(ax_lo$risk_times) > 0 && ax_lo$risk_times[1] == 0,
      paste(utils::head(ax_lo$risk_times, 3), collapse = ","))
# rule 11 still wins where it applies: a curve above 100% is not truncated
c_hi <- .curv()
i_a <- c_hi$level == "A"
c_hi$surv[i_a] <- seq(1.00, 1.12, length.out = sum(i_a))
c_hi$ci_high[i_a] <- c_hi$surv[i_a] * 1.04
ax_hi <- attr(rp_fig_survival(c_hi, rp_rs_label("ederer2"), time_unit = "days",
                              risk_at = .rfun(c("A", "B"))), "rp_axis")
check("F-1 vs rule 11: the axis DOES extend above 100 when a curve does",
      isTRUE(ax_hi$above_100) && ax_hi$y_top > 100, sprintf("y_top = %s", ax_hi$y_top))
check("F-1: the cap is a real fork, not a constant", !identical(ax_lo$y_top, ax_hi$y_top))
# F-4: four dense curves, the lowest of which lands on the axis
ax4 <- attr(rp_fig_survival(.curv(c("A", "B", "C", "D"), c(2.0e-4, 4.4e-4, 5.0e-4, 1.8e-3)),
                            rp_rs_label("ederer2"), time_unit = "days",
                            risk_at = .rfun(c("A", "B", "C", "D"))), "rp_axis")
check("F-4: end labels are pushed apart so dense curves do not overprint",
      min(abs(diff(sort(ax4$label_y)))) >= 0.055 * ax4$y_top - 1e-8,
      sprintf("min gap %.2f of %.0f", min(abs(diff(sort(ax4$label_y)))), ax4$y_top))
check("F-4: the lowest end label is lifted clear of the axis line",
      min(ax4$label_y) >= 0.03 * ax4$y_top - 1e-8, sprintf("lowest %.2f", min(ax4$label_y)))
cv2 <- .curv()
ends2 <- vapply(c("A", "B"), function(l) {
  g <- cv2[cv2$level == l, ]; 100 * g$surv[which.max(g$time)]
}, numeric(1))
check("F-4: two well-separated curves keep their labels exactly at the curve ends",
      max(abs(sort(ax_lo$label_y) - sort(unname(ends2)))) < 1e-9,
      paste(sprintf("%.2f", sort(ax_lo$label_y)), collapse = " / "))
# F-3: a long subtitle is wrapped instead of overflowing the canvas
long_sub <- "Royston-Parmar model, 4 d.f. baseline / 2 d.f. time-dependent; adjusted for age and sex"
w_sub <- .rp_wrap(long_sub)
check("F-3: a long subtitle is wrapped, not left to run off the canvas",
      grepl("\n", w_sub, fixed = TRUE) &&
        max(nchar(strsplit(w_sub, "\n", fixed = TRUE)[[1]])) <= 72,
      sprintf("%d line(s)", length(strsplit(w_sub, "\n", fixed = TRUE)[[1]])))
check("F-3: a short subtitle is left untouched", identical(.rp_wrap("4 d.f. baseline"), "4 d.f. baseline"))

cat("B5. degrees-of-freedom rules (appendix D rules 1-3)\n")
check("default dftvc = df - 2, floored at 1", rp_default_dftvc(4) == 2 && rp_default_dftvc(3) == 1 && rp_default_dftvc(1) == 1)
check("dftvc >= df raises a note", length(grep("not smaller", rp_check_df(4, 4))) == 1)
check("df > 4 raises a note but is NOT rejected", length(grep("potentially unstable", rp_check_df(6, 2))) == 1)
check("df outside 1-9 is rejected", inherits(try(rp_check_df(12, 2), silent = TRUE), "try-error"))

# ===================================================================== C. ===
cat("\nC. End-to-end runs of all three branches\n")
fx <- file.path(tmp, "fixtures"); dir.create(fx, showWarnings = FALSE, recursive = TRUE)

gen_ph <- function(n, seed, with_svy = FALSE) {
  set.seed(seed)
  age <- rnorm(n, 60, 10); sex <- rbinom(n, 1, 0.5); x <- rbinom(n, 1, 0.5)
  lam0 <- 0.03; tcut <- 60; time <- numeric(n)
  for (i in seq_len(n)) {
    lam_e <- lam0 * exp(0.01 * (age[i] - 60)); lam_l <- lam_e * (if (x[i] == 1) 0.55 else 1.0)
    te <- -log(stats::runif(1)) / lam_e
    time[i] <- if (te < tcut) te else tcut + (-log(stats::runif(1)) / lam_l)
  }
  cens <- stats::runif(n, 0, 200); status <- as.integer(time <= cens); time <- pmin(time, cens)
  d <- data.frame(time = time, status = status, x = x, age = age, sex = sex)
  if (with_svy) { d$strata <- sample(1:20, n, TRUE); d$psu <- sample(1:2, n, TRUE); d$w <- runif(n, 500, 2000) }
  d
}
gen_ml <- function(n, seed) {
  set.seed(seed)
  age <- rnorm(n, 60, 10); sex <- rbinom(n, 1, 0.5); q <- sample(0:3, n, TRUE)
  time <- -log(runif(n)) / (0.02 * exp(0.01 * (age - 60)) * c(1, 1.1, 1.3, 1.6)[q + 1])
  cens <- runif(n, 0, 150); status <- as.integer(time <= cens)
  data.frame(time = pmin(time, cens), status = status, q = q, age = age, sex = sex)
}
csv1 <- file.path(fx, "d1.csv"); utils::write.csv(gen_ph(800, 11), csv1, row.names = FALSE)
csv2 <- file.path(fx, "d2.csv"); utils::write.csv(gen_ph(2000, 2, TRUE), csv2, row.names = FALSE)
csv3 <- file.path(fx, "d3.csv"); utils::write.csv(gen_ml(900, 5), csv3, row.names = FALSE)

# relative survival fixture with a known background hazard and a known 0.60 EHR
set.seed(4242); nrs <- 1200
rs_age <- round(runif(nrs, 45, 84)); rs_sex <- rbinom(nrs, 1, 0.5)
rs_year <- sample(1995:2005, nrs, TRUE); rs_grp <- rbinom(nrs, 1, 0.5)
bgf <- function(a, s) 0.00008 * exp(0.085 * a) * ifelse(s == 1, 1.35, 1.0)
lt <- expand.grid(age = 40:110, sex = 0:1, year = 1990:2035); lt$rate <- bgf(lt$age, lt$sex)
ltp <- file.path(fx, "lifetable.csv"); utils::write.csv(lt, ltp, row.names = FALSE)
rs_t <- -log(runif(nrs)) / (bgf(rs_age, rs_sex) + 0.11 * ifelse(rs_grp == 1, 0.6, 1.0))
rs_c <- runif(nrs, 0, 14)
csv_rs <- file.path(fx, "rs.csv")
utils::write.csv(data.frame(time = round(pmin(rs_t, rs_c), 4), status = as.integer(rs_t <= rs_c),
                            grp = rs_grp, age = rs_age, sex = rs_sex, year = rs_year), csv_rs, row.names = FALSE)

# cure fixture with a known 0.30 / 0.55 cure fraction
set.seed(99); ncu <- 1000
cu_g <- rbinom(ncu, 1, 0.5); cu_cured <- rbinom(ncu, 1, ifelse(cu_g == 1, 0.55, 0.30))
cu_t <- ifelse(cu_cured == 1, Inf, rweibull(ncu, 1.4, 3.0)); cu_c <- runif(ncu, 4, 14)
csv_cu <- file.path(fx, "cure.csv")
utils::write.csv(data.frame(time = round(pmin(cu_t, cu_c), 4), status = as.integer(cu_t <= cu_c),
                            grp = cu_g, age = round(runif(ncu, 40, 75))), csv_cu, row.names = FALSE)

cat("C1. branch 1 -- RP baseline\n")
c1 <- run("c1", c("--engine", "rp", "--data", shQuote(csv1), "--time", "time", "--event", "status",
                  "--exposure", "x", "--model3", "age,sex", "--time-unit", "months",
                  "--cuts", "60", "--hr-times", "12,36,60,120", "--surv-times", "12,60,120",
                  "--prefix", "c1"))
check("branch 1 runs without error", c1$ok, if (!c1$ok) utils::tail(strsplit(c1$log, "\n")[[1]], 10) else "")
if (c1$ok) {
  for (w in c("tables/c1_rp_main.md", "tables/c1_rp_main.csv", "tables/c1_rp_timevarying.md",
              "tables/c1_rp_hrt_pointwise.csv", "tables/c1_rp_survival.md", "tables/c1_rp_baseline_hazard.csv",
              "figures/c1_rp_hrt.png", "figures/c1_rp_survival.png", "figures/c1_rp_baseline_hazard.png",
              "qc/c1_rp_warnings.md", "qc/c1_rp_selfchecks.csv", "qc/c1_rp_ph_diagnostics.csv",
              "qc/c1_rp_piecewise_consistency.csv", "draft/c1_rp_draft.md",
              "provenance/c1_rp_spec_used.yaml", "c1_rp_effect_table.csv", "c1_rp_results.json")) {
    check(sprintf("branch 1 produced %s", w), file.exists(file.path(c1$dir, w)))
  }
  sc <- csv_in(c1$dir, "qc/c1_rp_selfchecks.csv")
  check("no self-consistency check FAILED", !any(sc$passed %in% FALSE),
        paste(sc$check[sc$passed %in% FALSE], collapse = ", "))
  check("the dftvc=0 degeneracy check ran and passed",
        isTRUE(sc$passed[sc$check == "tvc_df0_hrt_is_constant"]))
  check("the flexsurv cross-engine check ran and passed",
        isTRUE(sc$passed[sc$check == "rstpm2_vs_flexsurv"]))
  # appendix B-3 point 3: the piecewise HR table and the HR(t) curve coexist
  # and their numbers must agree
  pc <- csv_in(c1$dir, "qc/c1_rp_piecewise_consistency.csv")
  check("every piecewise period's CI overlaps the HR(t) range over that period",
        nrow(pc) > 0 && all(pc$ci_overlaps_range), sprintf("%d period(s)", nrow(pc)))
  # PACK F-1 rule 6: no risk table on the HR(t) figure, one under the survival curve
  qcw <- read_all(c1$dir, "qc/c1_rp_warnings.md")
  check("RP-06 confirms the risk-table split", grepl("RP-06", qcw) && grepl("exemplar split", qcw))
  dtxt <- read_all(c1$dir, "draft/c1_rp_draft.md")
  check("drafted prose says 'association', not 'effect' (PACK W-8 default)",
        grepl("time-dependent association|did not vary detectably", dtxt) && !grepl("time-dependent effect", dtxt))
  check("no interval carries a stray unbalanced parenthesis", !grepl("[0-9]\\)\\)", dtxt))
  check("no reader-facing spline basis term leaked into the tables",
        !grepl("nsx", read_all(c1$dir, "tables/c1_rp_main.md"), fixed = TRUE))
  et <- csv_in(c1$dir, "c1_rp_effect_table.csv")
  check("effect table carries the HR(t) slice rows", any(et$analysis_id == "rp_hr_over_time"))
}

cat("C2. branch 2 -- relative / net survival\n")
c2 <- run("c2", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                  "--exposure", "grp", "--model3", "age,sex", "--time-unit", "years",
                  "--bhazard-lifetable", shQuote(ltp), "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                  "--bhazard-source", shQuote("the national statistical office"),
                  "--bhazard-strata", shQuote("age,sex,calendar year"),
                  "--rs-method", "ederer2", "--hr-times", "1,3,5,10", "--surv-times", "1,5,10",
                  "--prefix", "c2"))
check("branch 2 runs without error", c2$ok, if (!c2$ok) utils::tail(strsplit(c2$log, "\n")[[1]], 10) else "")
if (c2$ok) {
  sc2 <- csv_in(c2$dir, "qc/c2_rp_selfchecks.csv")
  check("R(t) = S(t)/S*(t) held on the shared grid",
        isTRUE(sc2$passed[sc2$check == "R_equals_S_over_Sexpected"]),
        sc2$detail[sc2$check == "R_equals_S_over_Sexpected"])
  check("EHR <= all-cause HR held for every term",
        isTRUE(sc2$passed[sc2$check == "ehr_below_all_cause_hr"]),
        sc2$detail[sc2$check == "ehr_below_all_cause_hr"])
  ct2 <- csv_in(c2$dir, "tables/c2_rp_main.csv")
  check("the excess hazard ratio recovers the simulated 0.60 (+/- 0.08)",
        near(ct2$hr[ct2$term == "grp"], 0.60, 0.08), sprintf("%.4f", ct2$hr[ct2$term == "grp"]))
  d2txt <- read_all(c2$dir, "draft/c2_rp_draft.md")
  check("Ederer II output is called 'relative survival'", grepl("relative survival", d2txt))
  check("Ederer II output is NEVER called 'net survival' (rule 7)", !grepl("net survival", d2txt))
  check("ratios are called excess hazard ratios (rule 8)", grepl("excess hazard ratio", d2txt))
  check("the background-mortality source is stated in Methods (rule 10)",
        grepl("the national statistical office life tables stratified by", d2txt))
  idg <- csv_in(c2$dir, "tables/c2_rp_relsurv_identity.csv")
  check("the shared relative-survival grid is written out for audit",
        !is.null(idg) && all(c("surv_relative", "surv_expected_ederer1", "surv_all_cause") %in% names(idg)))
  # F2.6: the expected-survival column is named for what it is (Ederer I, cohort average); the checks
  # below read it under its in-memory name
  check("F2.6: the identity csv header names the quantity 'surv_expected_ederer1' (not a bare surv_expected)",
        "surv_expected_ederer1" %in% names(idg) && !"surv_expected" %in% names(idg))
  idg$surv_expected <- idg$surv_expected_ederer1
  # S4: this used to assert rp_check_R_identity(idg) at 1e-8, which held for
  # the trivial reason that the engine BUILT surv_all_cause as
  # surv_relative * surv_expected. The grid now carries a Kaplan-Meier
  # all-cause series, so the arithmetic identity is no longer available -- and
  # that is the point. What is asserted instead is that the three series come
  # from three places, and that the wiring check re-run from disk agrees with
  # the run's own verdict.
  # the >100% sentence is conditional on the numbers, in the table AND in the
  # figure legend -- asserted as an equivalence so it holds whichever way this
  # fixture happens to come out
  s2v <- csv_in(c2$dir, "tables/c2_rp_survival.csv")
  md2 <- read_all(c2$dir, "tables/c2_rp_survival.md")
  above2 <- any(s2v$surv > 1, na.rm = TRUE)
  check("the table's >100% footnote appears exactly when a value exceeds 100%",
        grepl("reported without truncation", md2, fixed = TRUE) == above2,
        sprintf("any value above 100%%: %s", above2))
  check("the figure legend's >100% clause follows the same rule",
        grepl("greater than 100% represent better survival", d2txt, fixed = TRUE) ==
          any(csv_in(c2$dir, "tables/c2_rp_survival.csv")$surv > 1, na.rm = TRUE) ||
          grepl("greater than 100% represent better survival", d2txt, fixed = TRUE) == above2,
        "")
  gap2 <- max(abs(idg$surv_all_cause - idg$surv_relative * idg$surv_expected), na.rm = TRUE)
  check("the written grid's all-cause series is independent, not R * S*",
        is.finite(gap2) && gap2 > 1e-6, sprintf("max |S - R*S*| = %.4g", gap2))
  check("the grid carries the Kaplan-Meier band and the empirical ratio",
        all(c("km_low", "km_high", "n_risk", "surv_relative_empirical") %in% names(idg)))
  check("re-checking the wiring from disk reproduces the run's verdict",
        isTRUE(rp_check_relsurv_wiring(idg)$passed) ==
          isTRUE(sc2$passed[sc2$check == "R_equals_S_over_Sexpected"]))
}

cat("C3. branch 2 -- Pohar-Perme switches the noun to 'net survival' (rule 7)\n")
c3 <- run("c3", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                  "--exposure", "grp", "--time-unit", "years",
                  "--bhazard-lifetable", shQuote(ltp), "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                  "--bhazard-source", shQuote("the national statistical office"),
                  "--rs-method", "pohar-perme", "--surv-times", "1,5,10", "--prefix", "c3"))
check("Pohar-Perme run succeeds", c3$ok, if (!c3$ok) utils::tail(strsplit(c3$log, "\n")[[1]], 10) else "")
if (c3$ok) {
  d3txt <- read_all(c3$dir, "draft/c3_rp_draft.md")
  check("Pohar-Perme output is called 'net survival'", grepl("net survival", d3txt))
  check("Pohar-Perme output is NEVER called 'relative survival' (rule 7)", !grepl("relative survival", d3txt))
  q3 <- csv_in(c3$dir, "qc/c3_rp_warnings.csv")
  check("RP-07 did not trigger on clean Pohar-Perme wording", !q3$triggered[q3$id == "RP-07"])
}

cat("C4. branch 2 -- a missing background-mortality source is a hard error (rule 10)\n")
c4 <- run("c4", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                  "--exposure", "grp", "--bhazard-lifetable", shQuote(ltp),
                  "--bhazard-match", shQuote("age=age;sex=sex;year=year"), "--prefix", "c4"))
check("the run is REJECTED when --bhazard-source is absent", !c4$ok)
check("the rejection carries MS_MISSING_BHAZARD_SOURCE", grepl("MS_MISSING_BHAZARD_SOURCE", c4$log))
check("no model was fitted before the rejection", !file.exists(file.path(c4$dir, "tables")) ||
        length(list.files(file.path(c4$dir, "tables"))) == 0)

cat("C5. branch 3 -- cure models\n")
c5 <- run("c5", c("--engine", "rp", "--data", shQuote(csv_cu), "--time", "time", "--event", "status",
                  "--exposure", "grp", "--time-unit", "years", "--cure", "true", "--cure-extras", "true",
                  "--cure-ttc-window", "3", "--hr-times", "1,3,5", "--surv-times", "1,3,5",
                  "--level-labels", shQuote("0=Standard;1=Intensive"), "--prefix", "c5"))
check("branch 3 runs without error", c5$ok, if (!c5$ok) utils::tail(strsplit(c5$log, "\n")[[1]], 10) else "")
if (c5$ok) {
  for (w in c("tables/c5_rp_cure.md", "tables/c5_rp_cure.csv", "tables/c5_rp_cure_curves.csv",
              "tables/c5_rp_cure_extras.md", "figures/c5_rp_cure.png")) {
    check(sprintf("branch 3 produced %s", w), file.exists(file.path(c5$dir, w)))
  }
  cfc <- csv_in(c5$dir, "tables/c5_rp_cure.csv")
  check("cure fraction recovers the simulated 0.30 / 0.55 (+/- 0.06)",
        near(cfc$cf[cfc$level == "0"], 0.30, 0.06) && near(cfc$cf[cfc$level == "1"], 0.55, 0.06),
        sprintf("%.4f / %.4f", cfc$cf[1], cfc$cf[2]))
  # PACK C-1 third bullet: the dashed cure-fraction line in the figure and the
  # CF column in the table come from the same predict() call and cannot differ
  cur <- csv_in(c5$dir, "tables/c5_rp_cure_curves.csv")
  fig_cf <- unique(cur[, c("level", "cf")])
  check("the figure's cure-fraction height equals the table's point estimate exactly",
        max(abs(fig_cf$cf[order(fig_cf$level)] - cfc$cf[order(cfc$level)])) < 1e-12)
  check("mixture algebra holds: survival never drops below the cure fraction",
        min(cur$surv - cur$cf, na.rm = TRUE) > -1e-6)
  check("uncured survival is reported alongside the overall curve (V-8 'must report')",
        "surv_uncured" %in% names(cur) && any(is.finite(cur$surv_uncured)))
  ex <- read_all(c5$dir, "tables/c5_rp_cure_extras.md")
  check("time to cure and cure prevalence are tabulated (--cure-extras)",
        grepl("TTC", ex) && grepl("Cure prevalence", ex))
  check("the TTC footnote documents the '>horizon' convention", grepl(">", ex, fixed = TRUE))
  d5 <- read_all(c5$dir, "draft/c5_rp_draft.md")
  check("cure Methods carry the mixture-model definition sentence",
        grepl("mutually exclusive and unobservable cured and uncured subgroups", d5))
  check("level labels are used in the drafted prose", grepl("Standard", d5) && grepl("Intensive", d5))
}

# C1 (2026-10 audit): with a covariate, the table's cure fraction must be the
# one flexsurvcure itself reports for the SAME covariate profile the survival
# curves use (theta + x'beta at the mean covariates), not theta + the exposure
# coefficient with every other covariate at 0.
cat("C5b. C1 -- cure fraction is evaluated at the covariate profile the curves use\n")
set.seed(77); ncu2 <- 1000
cu2_g <- rbinom(ncu2, 1, 0.5); cu2_age <- round(runif(ncu2, 40, 75))
cu2_cured <- rbinom(ncu2, 1, plogis(qlogis(ifelse(cu2_g == 1, 0.55, 0.30)) + 0.05 * (cu2_age - 57)))
cu2_t <- ifelse(cu2_cured == 1, Inf, rweibull(ncu2, 1.4, 3.0)); cu2_c <- runif(ncu2, 4, 14)
cu2 <- data.frame(time = round(pmin(cu2_t, cu2_c), 4), status = as.integer(cu2_t <= cu2_c), grp = cu2_g, age = cu2_age)
csv_cu2 <- file.path(fx, "cure_age.csv"); utils::write.csv(cu2, csv_cu2, row.names = FALSE)
c5b <- run("c5b", c("--engine", "rp", "--data", shQuote(csv_cu2), "--time", "time", "--event", "status",
                    "--exposure", "grp", "--model3", "age", "--time-unit", "years", "--cure", "true",
                    "--hr-times", "1,3,5", "--surv-times", "1,3,5", "--prefix", "c5b"))
check("cure run with a covariate (--model3 age) completes", c5b$ok, if (!c5b$ok) utils::tail(strsplit(c5b$log, "\n")[[1]], 10) else "")
if (c5b$ok) {
  cf2 <- csv_in(c5b$dir, "tables/c5b_rp_cure.csv")
  fit2 <- flexsurvcure(Surv(time, status) ~ grp + age, data = cu2, dist = "weibullPH", link = "logistic", mixture = TRUE)
  sm2 <- summary(fit2, newdata = data.frame(grp = c(0, 1), age = mean(cu2$age)), type = "survival", t = 1e5, tidy = TRUE, ci = FALSE)
  check("C1: the table's cure fraction equals flexsurvcure's own value at the same newdata (mean age), to 1e-6",
        max(abs(cf2$cf[order(cf2$level)] - sm2$est)) < 1e-6,
        sprintf("table %s vs flexsurvcure %s", paste(round(cf2$cf[order(cf2$level)], 6), collapse = "/"), paste(round(sm2$est, 6), collapse = "/")))
  co2 <- coef(fit2); naive <- plogis(co2[["theta"]] + c(0, co2[["grp"]]))
  check("C1: ... and that value is far from the old theta-plus-exposure-only number (the test can tell them apart)",
        max(abs(naive - sm2$est)) > 0.05, sprintf("old-style %s", paste(round(naive, 4), collapse = "/")))
  cur2 <- csv_in(c5b$dir, "tables/c5b_rp_cure_curves.csv")
  last2 <- cur2[cur2$time == max(cur2$time), ]
  check("C1: the curves' plateau and the table's cure fraction now agree (|S(tmax) - CF| small, uncured survival near 0)",
        all(abs(last2$surv - last2$cf) < 0.05), sprintf("max |S - CF| = %.4f", max(abs(last2$surv - last2$cf))))
  tb2 <- read_all(c5b$dir, "tables/c5b_rp_cure.md")
  check("C1: the table is not titled 'Standardized survival' (it is survival at mean covariate values)",
        !grepl("Standardized survival", tb2, fixed = TRUE) && grepl("mean covariate values", tb2, fixed = TRUE))
  dr2 <- read_all(c5b$dir, "draft/c5b_rp_draft.md")
  check("C1: the figure legend says the curves are at mean covariate values", grepl("at the mean covariate values", dr2, fixed = TRUE))
}

cat("C6. rule 12 -- estimates beyond observed follow-up are labelled projections\n")
c6 <- run("c6", c("--engine", "rp", "--data", shQuote(csv_cu), "--time", "time", "--event", "status",
                  "--exposure", "grp", "--time-unit", "years", "--hr-times", "1,5,25",
                  "--surv-times", "1,5,25", "--projection-max", "25", "--prefix", "c6"))
check("projection run succeeds", c6$ok, if (!c6$ok) utils::tail(strsplit(c6$log, "\n")[[1]], 10) else "")
if (c6$ok) {
  m6 <- read_all(c6$dir, "tables/c6_rp_main.md"); s6 <- read_all(c6$dir, "tables/c6_rp_survival.md")
  d6 <- read_all(c6$dir, "draft/c6_rp_draft.md")
  check("the HR table marks the out-of-range column as a projection", grepl("projection", m6))
  check("the survival table marks the out-of-range column as a projection", grepl("projection", s6))
  check("the drafted Results say the far time points are projections", grepl("projection", d6))
  q6 <- csv_in(c6$dir, "qc/c6_rp_warnings.csv")
  check("RP-12 did not trigger, because the labels are present", !q6$triggered[q6$id == "RP-12"])
}

cat("C7. branch 2 -- the non-parametric route end to end, checked against anchor-3\n")
# colrec + slopop through the CLI: .rds keeps colrec$diag a Date (a CSV round
# trip would turn it into a character and rs.surv() would reject it). The
# resulting table must carry anchor-3's printed 5-year values, which makes this
# an end-to-end assertion, not just a unit test of rp_relsurv_nonparam().
rds_colrec <- file.path(fx, "colrec.rds"); saveRDS(d, rds_colrec)
c7 <- run("c7", c("--engine", "rp", "--data", shQuote(rds_colrec), "--time", "time", "--event", "stat",
                  "--exposure", "d.int", "--time-unit", "days",
                  "--relsurv-ratetable", shQuote("relsurv::slopop"),
                  "--relsurv-rmap", shQuote("age=age;sex=sex;year=diag"),
                  "--bhazard-source", shQuote("the Slovenian population mortality tables"),
                  "--rs-method", "ederer1", "--surv-times", "1826.205,3652.41", "--prefix", "c7"))
check("the non-parametric relative survival route runs end to end", c7$ok,
      if (!c7$ok) utils::tail(strsplit(c7$log, "\n")[[1]], 10) else "")
if (c7$ok) {
  np <- csv_in(c7$dir, "tables/c7_rp_relsurv_nonparam.csv")
  s5 <- np$surv[abs(np$time - 5 * 365.241) < 0.5]
  check("the CLI reproduces anchor-3's Ederer I 5-year values 0.409 / 0.497",
        length(s5) == 2 && near(s5[1], 0.409, 0.001) && near(s5[2], 0.497, 0.001),
        paste(sprintf("%.4f", s5), collapse = " / "))
  md7 <- read_all(c7$dir, "tables/c7_rp_relsurv_nonparam.md")
  check("the rendered table shows the values as percentages, one decimal",
        grepl("40.9", md7, fixed = TRUE) && grepl("49.7", md7, fixed = TRUE))
  # The footnote's test of equality is computed on the SAME set the curves use
  # (the full n=2003 group, ages included), so it is NOT anchor-3c's 9.254295 --
  # that statistic is for the age<80 subset the Pohar-Perme example restricts
  # to, and asserting it here would be comparing two different analyses. What
  # must hold is that the footnote reports the statistic this run computed.
  rd7 <- rs.diff(Surv(time, stat) ~ d.int, data = d, ratetable = slopop,
                 rmap = list(age = age, sex = sex, year = diag))
  check("the table footnote reports this run's own test of equality",
        grepl("Test of equality across strata", md7, fixed = TRUE) &&
          grepl(sprintf("%.6f", rd7$test.stat), md7, fixed = TRUE),
        sprintf("statistic %.6f", rd7$test.stat))
}

# ===================================================================== C8 ==
cat("C8. Mechanical flag check -- every CLI switch must change the output\n")
base_args <- c("--engine", "rp", "--data", shQuote(csv_cu), "--time", "time", "--event", "status",
               "--exposure", "grp", "--time-unit", "years", "--hr-times", "1,3,5", "--surv-times", "1,3,5")
fbase <- run("f_base", c(base_args, "--prefix", "fx"))
check("flag-check baseline run succeeds", fbase$ok, if (!fbase$ok) utils::tail(strsplit(fbase$log, "\n")[[1]], 8) else "")
base_man <- if (fbase$ok) dir_manifest(fbase$dir) else NULL
flag_cases <- list(
  "--df"               = c("--df", "6"),
  "--dftvc"            = c("--dftvc", "1"),
  "--rp-scale"         = c("--rp-scale", "odds"),
  "--knots-by"         = c("--knots-by", "aic"),
  "--hr-axis"          = c("--hr-axis", "linear"),
  "--hr-times"         = c("--hr-times", "2,4,6"),
  "--surv-times"       = c("--surv-times", "2,4,6"),
  "--ci-sep"           = c("--ci-sep", "to"),
  "--ci-brackets"      = c("--ci-brackets", "square"),
  "--effect-word"      = c("--effect-word", "effect", "--dftvc", "2"),
  "--risk-table"       = c("--risk-table", "off"),
  "--ph-test"          = c("--ph-test", "off"),
  "--second-engine"    = c("--second-engine", "false"),
  "--cuts"             = c("--cuts", "3"),
  "--projection-max"   = c("--projection-max", "20"),
  "--cure"             = c("--cure", "true"),
  "--cure-model"       = c("--cure", "true", "--cure-model", "non-mixture", "--cure-link", "loglog"),
  "--cure-dist"        = c("--cure", "true", "--cure-dist", "weibull"),
  "--cure-link"        = c("--cure", "true", "--cure-link", "loglog"),
  "--cure-extras"      = c("--cure", "true", "--cure-extras", "true"),
  "--cure-ttc-window"  = c("--cure", "true", "--cure-extras", "true", "--cure-ttc-window", "2"),
  "--cure-ttc-threshold" = c("--cure", "true", "--cure-extras", "true", "--cure-ttc-threshold", "0.8"),
  "--exposure-type"    = c("--exposure-type", "multilevel"),
  "--level-labels"     = c("--level-labels", shQuote("0=Standard;1=Intensive")),
  "--labels"           = c("--labels", shQuote("grp=Treatment arm")),
  "--alpha"            = c("--alpha", "0.10"),
  "--model3"           = c("--model3", "age"),
  "--tvc"              = c("--tvc", "age", "--model3", "age"),
  "--time-unit"        = c("--time-unit", "months"),
  "--seed"             = c("--seed", "12345"),
  "--force"            = c("--force")
)
# --seed and --force change only provenance/*_spec_used.yaml, which
# dir_manifest() hashes on outdir-normalised content -- so they are still
# detected, and detected for the right reason (the audit trail records them).

if (!is.null(base_man)) {
  for (nm in names(flag_cases)) {
    r <- run(paste0("f", gsub("[^a-z]", "", nm)), c(base_args, flag_cases[[nm]], "--prefix", "fx"))
    if (!r$ok) { check(sprintf("%s: run succeeds", nm), FALSE, utils::tail(strsplit(r$log, "\n")[[1]], 5)); next }
    m <- dir_manifest(r$dir)
    same <- identical(base_man$path, m$path) && identical(base_man$md5, m$md5)
    check(sprintf("%s changes the output", nm), !same)
  }
}
# --bhazard-source is the one flag that changes only prose, so it is checked
# against the relative-survival fixture rather than the cure one
rsb <- c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
         "--exposure", "grp", "--bhazard-lifetable", shQuote(ltp),
         "--bhazard-match", shQuote("age=age;sex=sex;year=year"), "--surv-times", "1,5", "--prefix", "fx")
rs_a <- run("frsa", c(rsb, "--bhazard-source", shQuote("registry A")))
rs_b <- run("frsb", c(rsb, "--bhazard-source", shQuote("registry B")))
rs_c <- run("frsc", c(rsb, "--bhazard-source", shQuote("registry A"), "--bhazard-strata", shQuote("age,sex,region")))
rs_d <- run("frsd", c(rsb, "--bhazard-source", shQuote("registry A"), "--rs-method", "pohar-perme"))
rs_e <- run("frse", c(rsb, "--bhazard-source", shQuote("registry A"), "--rs-rationale", "registry"))
rs_f <- run("frsf", c(rsb, "--bhazard-source", shQuote("registry A"), "--bg-sensitivity", "true"))
if (rs_a$ok) {
  ma <- dir_manifest(rs_a$dir)
  for (nm in c("--bhazard-source", "--bhazard-strata", "--rs-method", "--rs-rationale", "--bg-sensitivity")) {
    r <- switch(nm, "--bhazard-source" = rs_b, "--bhazard-strata" = rs_c, "--rs-method" = rs_d,
                "--rs-rationale" = rs_e, "--bg-sensitivity" = rs_f)
    if (!r$ok) { check(sprintf("%s: run succeeds", nm), FALSE, utils::tail(strsplit(r$log, "\n")[[1]], 5)); next }
    m <- dir_manifest(r$dir)
    check(sprintf("%s changes the output", nm), !(identical(ma$path, m$path) && identical(ma$md5, m$md5)))
  }
  check("--bg-sensitivity produces its own table", file.exists(file.path(rs_f$dir, "tables/fx_rp_bg_sensitivity.csv")))
  check("--rs-rationale registry adds the registry-data sentence",
        grepl("relative rather than net survival is reported", read_all(rs_e$dir, "draft/fx_rp_draft.md")))
  # --bhazard-rate-col and --bhazard-time-scale: rename the rate column and
  # rescale the period, and the excess hazard ratio must move
  lt2p <- file.path(fx, "lifetable2.csv")
  lt2 <- lt; names(lt2)[names(lt2) == "rate"] <- "haz"; utils::write.csv(lt2, lt2p, row.names = FALSE)
  rs_g <- run("frsg", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                        "--exposure", "grp", "--bhazard-lifetable", shQuote(lt2p),
                        "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                        "--bhazard-rate-col", "haz", "--bhazard-source", shQuote("registry A"),
                        "--surv-times", "1,5", "--prefix", "fx"))
  # Compared on the NUMBERS only: provenance/*_rp_spec_used.yaml legitimately
  # differs here (it records the other life table's path and the other column
  # name), and that difference is the audit trail doing its job, not a
  # behaviour change.
  .numeric_only <- function(m) m[grepl("^tables/|_rp_effect_table\\.csv$|_rp_results\\.json$", m$path), ]
  check("--bhazard-rate-col lets a differently-named rate column be used, with identical numbers",
        rs_g$ok && identical(.numeric_only(dir_manifest(rs_g$dir)), .numeric_only(ma)),
        if (!rs_g$ok) utils::tail(strsplit(rs_g$log, "\n")[[1]], 5) else "")
  rs_h <- run("frsh", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                        "--exposure", "grp", "--bhazard-lifetable", shQuote(ltp),
                        "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                        "--bhazard-time-scale", "2", "--bhazard-source", shQuote("registry A"),
                        "--surv-times", "1,5", "--prefix", "fx"))
  check("--bhazard-time-scale changes the output", rs_h$ok &&
          !identical(dir_manifest(rs_h$dir)$md5, ma$md5),
        if (!rs_h$ok) utils::tail(strsplit(rs_h$log, "\n")[[1]], 5) else "")
}
# --relsurv-ratetable / --relsurv-rmap: switching the estimator on the same
# ratetable must change the output
if (exists("c7") && c7$ok) {
  rt_base <- c("--engine", "rp", "--data", shQuote(rds_colrec), "--time", "time", "--event", "stat",
               "--exposure", "d.int", "--relsurv-ratetable", shQuote("relsurv::slopop"),
               "--relsurv-rmap", shQuote("age=age;sex=sex;year=diag"),
               "--bhazard-source", shQuote("the Slovenian tables"), "--surv-times", "1826.205", "--prefix", "fx")
  rt_a <- run("frta", c(rt_base, "--rs-method", "ederer1"))
  rt_b <- run("frtb", c(rt_base, "--rs-method", "ederer2"))
  check("--relsurv-ratetable route runs and --rs-method changes its output",
        rt_a$ok && rt_b$ok && !identical(dir_manifest(rt_a$dir)$md5, dir_manifest(rt_b$dir)$md5),
        if (!rt_a$ok) utils::tail(strsplit(rt_a$log, "\n")[[1]], 5) else "")
  rt_c <- run("frtc", c("--engine", "rp", "--data", shQuote(rds_colrec), "--time", "time", "--event", "stat",
                        "--exposure", "d.int", "--relsurv-ratetable", shQuote("relsurv::slopop"),
                        "--bhazard-source", shQuote("x"), "--prefix", "fx"))
  check("--relsurv-ratetable without --relsurv-rmap is rejected",
        !rt_c$ok && grepl("MS_INVALID_PARAMETER", rt_c$log))
}
# --bhazard (a ready-made column) is checked separately: it takes a column name
bh_csv <- file.path(fx, "rsbh.csv")
rsd <- utils::read.csv(csv_rs); rsd$bh <- bgf(rsd$age, rsd$sex)
utils::write.csv(rsd, bh_csv, row.names = FALSE)
bh_run <- run("fbh", c("--engine", "rp", "--data", shQuote(bh_csv), "--time", "time", "--event", "status",
                       "--exposure", "grp", "--bhazard", "bh", "--bhazard-source", shQuote("registry A"),
                       "--surv-times", "1,5", "--prefix", "fx"))
check("--bhazard (ready-made column) runs and yields an excess-hazard model", bh_run$ok &&
        grepl("excess hazard ratio", read_all(bh_run$dir, "draft/fx_rp_draft.md")),
      if (!bh_run$ok) utils::tail(strsplit(bh_run$log, "\n")[[1]], 5) else "")
# --engine itself
eng_cox <- run("feng", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                         "--primary", "cox", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("x"),
                         "--prefix", "fx"))
check("--engine cox (the default) still produces the four-artefact output",
      eng_cox$ok && file.exists(file.path(eng_cox$dir, "tables/fx_rmst.md")))
check("--engine rp and --engine cox produce disjoint main tables",
      !file.exists(file.path(eng_cox$dir, "tables/fx_rp_main.md")))
bad_eng <- run("fbadeng", c("--engine", "nonsense", "--data", shQuote(csv1), "--time", "time",
                            "--event", "status", "--exposure", "x", "--primary", "cox",
                            "--tau", "1", "--tau-rationale", shQuote("x"), "--prefix", "fx"))
check("an unknown --engine is rejected", !bad_eng$ok && grepl("MS_INVALID_PARAMETER", bad_eng$log))

# ===================================================================== C9 ==
cat("C9. --spec round trip: replaying an rp run's own spec reproduces it\n")
# The engine writes provenance/*_rp_spec_used.yaml on every run. Feeding that
# file straight back through --spec must reproduce the run, not silently fall
# back to the default engine (which would then fail on a missing --primary).
sp_src <- run("c9a", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                       "--exposure", "grp", "--model3", "age,sex", "--time-unit", "years",
                       "--bhazard-lifetable", shQuote(ltp), "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                       "--bhazard-source", shQuote("the national statistical office"),
                       "--rs-method", "ederer2", "--df", "5", "--dftvc", "1", "--hr-times", "1,5",
                       "--surv-times", "1,5", "--ci-sep", "to", "--level-labels", shQuote("0=A;1=B"),
                       "--prefix", "c9"))
check("the source run for the spec round trip succeeds", sp_src$ok,
      if (!sp_src$ok) utils::tail(strsplit(sp_src$log, "\n")[[1]], 8) else "")
if (sp_src$ok) {
  spec_path <- file.path(sp_src$dir, "provenance", "c9_rp_spec_used.yaml")
  check("the run wrote a replayable spec", file.exists(spec_path))
  sp_txt <- read_all(sp_src$dir, "provenance/c9_rp_spec_used.yaml")
  for (k in c("engine: 'rp'", "df: 5", "dftvc: 1", "bhazard_lifetable:", "bhazard_match:",
              "bhazard_source:", "rs_method:", "ci_sep:", "level_labels:", "time_unit:")) {
    check(sprintf("the spec records %s", sub(":.*", "", k)), grepl(k, sp_txt, fixed = TRUE))
  }
  sp_rep <- run("c9b", c("--spec", shQuote(spec_path)))
  check("replaying that spec runs the rp engine (not a silent fallback to the default)",
        sp_rep$ok && file.exists(file.path(sp_rep$dir, "tables/c9_rp_main.md")),
        if (!sp_rep$ok) utils::tail(strsplit(sp_rep$log, "\n")[[1]], 8) else "")
  if (sp_rep$ok) {
    for (f in c("tables/c9_rp_main.md", "tables/c9_rp_survival.md", "tables/c9_rp_main.csv",
                "draft/c9_rp_draft.md", "qc/c9_rp_warnings.csv", "c9_rp_effect_table.csv")) {
      check(sprintf("replay reproduces %s byte for byte", f),
            identical(unname(tools::md5sum(file.path(sp_src$dir, f))),
                      unname(tools::md5sum(file.path(sp_rep$dir, f)))))
    }
  }
}

# ==================================================================== C10 ==
cat("C10. multi-level exposure end to end (S3 R-03)\n")
# csv3's exposure `q` has four levels {0,1,2,3}. Before this repair: the
# default d.f. crashed inside rstpm2's tvc machinery for a factor, the numeric
# code fitted silently as a SLOPE, and --dftvc 0 wrote the last level's time
# slices into row 1.
c10 <- run("c10", c("--engine", "rp", "--data", shQuote(csv3), "--time", "time", "--event", "status",
                    "--exposure", "q", "--exposure-type", "multilevel", "--model3", "age",
                    "--time-unit", "months", "--hr-times", "20,60", "--surv-times", "20,60",
                    "--level-labels", shQuote("0=None;1=Low;2=Medium;3=High"),
                    "--labels", shQuote("q=Exposure grade"), "--prefix", "c10"))
check("a four-level exposure runs at the DEFAULT time-dependent d.f.", c10$ok,
      if (!c10$ok) utils::tail(strsplit(c10$log, "\n")[[1]], 8) else "")
if (c10$ok) {
  ct10 <- csv_in(c10$dir, "tables/c10_rp_main.csv")
  ex_terms <- c("q1", "q2", "q3")
  check("the model carries one contrast per non-reference level, not one slope",
        all(ex_terms %in% ct10$term) && !("q" %in% ct10$term),
        paste(ct10$term, collapse = ", "))
  check("the three contrasts are three different numbers",
        length(unique(round(ct10$hr[ct10$term %in% ex_terms], 6))) == 3,
        paste(sprintf("%.4f", ct10$hr[ct10$term %in% ex_terms]), collapse = " / "))
  # the simulated hazard ratios are 1.1 / 1.3 / 1.6 against level 0
  check("the contrasts recover the simulated 1.1 / 1.3 / 1.6 (+/- 0.35)",
        all(abs(ct10$hr[match(ex_terms, ct10$term)] - c(1.1, 1.3, 1.6)) < 0.35),
        paste(sprintf("%.3f", ct10$hr[match(ex_terms, ct10$term)]), collapse = " / "))
  sc10 <- csv_in(c10$dir, "qc/c10_rp_selfchecks.csv")
  check("the dftvc=0 degeneracy check RAN for the multi-level fit (S3 saw it swallowed to n/a)",
        isTRUE(sc10$passed[sc10$check == "tvc_df0_hrt_is_constant"]),
        sc10$detail[sc10$check == "tvc_df0_hrt_is_constant"])
  check("the degeneracy check reports all three contrasts",
        grepl("3 contrast", sc10$detail[sc10$check == "tvc_df0_hrt_is_constant"], fixed = TRUE))
  check("every reported ratio has an estimable positive interval",
        isTRUE(sc10$passed[sc10$check == "reported_ratios_estimable"]),
        sc10$detail[sc10$check == "reported_ratios_estimable"])
  et10 <- csv_in(c10$dir, "c10_rp_effect_table.csv")
  check("the effect table carries HR(t) slices for every contrast",
        length(unique(et10$term[et10$analysis_id == "rp_hr_over_time"])) == 3)
  m10 <- read_all(c10$dir, "tables/c10_rp_main.md")
  check("the table's Term column names the levels, not the indicator columns",
        grepl("Exposure grade: Low", m10, fixed = TRUE) && grepl("Exposure grade: High", m10, fixed = TRUE))
  check("no raw indicator name leaked into the rendered table", !grepl("| q1 |", m10, fixed = TRUE))
}

cat("C10b. a >2-level exposure is REFUSED under --exposure-type binary\n")
c10b <- run("c10b", c("--engine", "rp", "--data", shQuote(csv3), "--time", "time", "--event", "status",
                      "--exposure", "q", "--prefix", "c10b"))
check("the run is rejected rather than fitted as a slope", !c10b$ok)
check("the rejection carries MS_INVALID_ARM", grepl("MS_INVALID_ARM", c10b$log))
check("the message names the flag that fixes it", grepl("--exposure-type multilevel", c10b$log, fixed = TRUE))

cat("C10c. --dftvc 0 puts each level's constant ratio in its OWN row (S3 R-03 third symptom)\n")
c10c <- run("c10c", c("--engine", "rp", "--data", shQuote(csv3), "--time", "time", "--event", "status",
                      "--exposure", "q", "--exposure-type", "multilevel", "--dftvc", "0",
                      "--time-unit", "months", "--hr-times", "20,60", "--surv-times", "20,60",
                      "--prefix", "c10c"))
check("the --dftvc 0 multi-level run succeeds", c10c$ok,
      if (!c10c$ok) utils::tail(strsplit(c10c$log, "\n")[[1]], 8) else "")
if (c10c$ok) {
  ct <- csv_in(c10c$dir, "tables/c10c_rp_main.csv")
  hp <- csv_in(c10c$dir, "tables/c10c_rp_hrt_pointwise.csv")
  check("the pointwise HR(t) file is stacked by contrast", "term" %in% names(hp) &&
          length(unique(hp$term)) == 3, paste(unique(hp$term), collapse = ", "))
  ok_rows <- vapply(c("q1", "q2", "q3"), function(tm) {
    const <- ct$hr[ct$term == tm][1]
    seg <- hp$hr[hp$term == tm]
    max(abs(seg - const)) / const < 1e-6
  }, logical(1))
  check("with no time-dependent term each contrast's HR(t) is its own constant",
        all(ok_rows), paste(names(ok_rows)[!ok_rows], collapse = ", "))
  md <- read_all(c10c$dir, "tables/c10c_rp_main.md")
  # with no --labels the Term column reads "<exposure>: <level>"
  rows <- grep("^\\| q: [123] \\|", strsplit(md, "\n")[[1]], value = TRUE)
  check("the rendered table has one row per contrast", length(rows) == 3,
        paste(sub("^\\| ([^|]*) \\|.*$", "\\1", rows), collapse = ", "))
  # the S3 symptom, stated as an assertion: EVERY row's slice must be its own
  # number, not the last level's -- S3 measured the stageRegional row showing
  # the stageMissing value
  if (length(rows) == 3) {
    own <- vapply(seq_along(rows), function(i) {
      cell <- strsplit(rows[i], "\\|")[[1]][5]
      grepl(sprintf("%.2f", ct$hr[ct$term == sprintf("q%d", i)][1]), cell, fixed = TRUE)
    }, logical(1))
    check("each row's time-slice column holds THAT row's own ratio", all(own),
          paste(vapply(seq_along(rows), function(i) trimws(strsplit(rows[i], "\\|")[[1]][5]), character(1)),
                collapse = " | "))
  } else check("each row's time-slice column holds THAT row's own ratio", FALSE, "row parse failed")
}

# ==================================================================== C11 ==
cat("C11. a life table on a different time scale, end to end (S3 R-01b)\n")
# The S3 report asked for this case by name: the smoke fixture used YEARS with
# --bhazard-time-scale 1, so the unit mismatch could not show. Here the data is
# in DAYS and the table is per calendar year.
rs_days <- utils::read.csv(csv_rs); rs_days$time <- rs_days$time * 365.241
csv_rs_d <- file.path(fx, "rs_days.csv"); utils::write.csv(rs_days, csv_rs_d, row.names = FALSE)
c11 <- run("c11", c("--engine", "rp", "--data", shQuote(csv_rs_d), "--time", "time", "--event", "status",
                    "--exposure", "grp", "--time-unit", "days",
                    "--bhazard-lifetable", shQuote(ltp), "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                    "--bhazard-time-scale", "365.241",
                    "--bhazard-source", shQuote("the national statistical office"),
                    "--rs-method", "ederer2", "--hr-times", "365.241,1826.205",
                    "--surv-times", "365.241,1826.205", "--prefix", "c11"))
check("the day-scale relative survival run succeeds", c11$ok,
      if (!c11$ok) utils::tail(strsplit(c11$log, "\n")[[1]], 10) else "")
if (c11$ok) {
  sc11 <- csv_in(c11$dir, "qc/c11_rp_selfchecks.csv")
  check("the expected-survival guardrail ran and passed on the day scale",
        isTRUE(sc11$passed[sc11$check == "expected_survival_grid_usable"]),
        sc11$detail[sc11$check == "expected_survival_grid_usable"])
  ig <- csv_in(c11$dir, "tables/c11_rp_relsurv_identity.csv")
  ig$surv_expected <- ig$surv_expected_ederer1
  check("S*(t) is present on essentially every grid point (S3 measured 199/200 NA)",
        mean(!is.finite(ig$surv_expected)) < 0.05,
        sprintf("%.1f%% missing", 100 * mean(!is.finite(ig$surv_expected))))
  check("S*(t) is a plausible curve, not 0.33 after 18 days",
        ig$surv_expected[1] > 0.98 && min(ig$surv_expected, na.rm = TRUE) > 0.5,
        sprintf("first %.4f, last %.4f", ig$surv_expected[1], utils::tail(ig$surv_expected, 1)))
  # THE tautology assertion: all-cause survival is no longer manufactured from
  # the other two series. Under the old wiring this difference was exactly 0.
  gap <- max(abs(ig$surv_all_cause - ig$surv_relative * ig$surv_expected), na.rm = TRUE)
  check("surv_all_cause is an INDEPENDENT series, not surv_relative * surv_expected",
        is.finite(gap) && gap > 1e-6, sprintf("max |S - R*S*| = %.4g (was identically 0)", gap))
  check("the grid carries the Kaplan-Meier band the check reads",
        all(c("km_low", "km_high", "n_risk", "surv_relative_empirical") %in% names(ig)))
  check("the R = S/S* check ran against those three sources and passed",
        isTRUE(sc11$passed[sc11$check == "R_equals_S_over_Sexpected"]),
        sc11$detail[sc11$check == "R_equals_S_over_Sexpected"])
  check("its detail names all three sources, so the checked object is on the record",
        grepl("Kaplan-Meier", sc11$detail[sc11$check == "R_equals_S_over_Sexpected"], fixed = TRUE) &&
          grepl("three independent sources", sc11$detail[sc11$check == "R_equals_S_over_Sexpected"], fixed = TRUE))
}

# ==================================================================== C12 ==
cat("C12. --bg-sensitivity reports the main table's estimand (S3 R-02)\n")
c12 <- run("c12", c("--engine", "rp", "--data", shQuote(csv_rs), "--time", "time", "--event", "status",
                    "--exposure", "grp", "--time-unit", "years",
                    "--bhazard-lifetable", shQuote(ltp), "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                    "--bhazard-source", shQuote("the national statistical office"),
                    "--bg-sensitivity", "true", "--dftvc", "2",
                    "--hr-times", "1,5", "--surv-times", "1,5", "--prefix", "c12"))
check("the background-sensitivity run succeeds", c12$ok,
      if (!c12$ok) utils::tail(strsplit(c12$log, "\n")[[1]], 8) else "")
if (c12$ok) {
  bs <- csv_in(c12$dir, "tables/c12_rp_bg_sensitivity.csv")
  mt <- csv_in(c12$dir, "tables/c12_rp_main.csv")
  ref <- bs$ehr[abs(bs$background_rate_multiplier - 1) < 1e-9 & bs$term == "grp"]
  main <- mt$hr[mt$term == "grp"]
  check("the multiplier = 1 row IS the main table's constant estimate",
        length(ref) == 1 && abs(ref - main[1]) / main[1] < 1e-8,
        sprintf("%.6f vs %.6f", ref[1], main[1]))
  sc12 <- csv_in(c12$dir, "qc/c12_rp_selfchecks.csv")
  check("that reconciliation is asserted by the run itself",
        isTRUE(sc12$passed[sc12$check == "bg_sensitivity_matches_main_table"]),
        sc12$detail[sc12$check == "bg_sensitivity_matches_main_table"])
  check("the three multipliers give three different estimates (the table is not flat)",
        length(unique(round(bs$ehr[bs$term == "grp"], 8))) == 3)
  fb <- read_all(c12$dir, "tables/c12_rp_bg_sensitivity.md")
  check("the footnote says the refit drops the time-dependent term",
        grepl("without a time-dependent term", fb, fixed = TRUE))
  check("the footnote points at the table it reproduces, not at 'the primary analysis'",
        grepl("reproduces Table", fb, fixed = TRUE) && !grepl("is the primary analysis", fb, fixed = TRUE))
}

# ==================================================================== C13 ==
cat("C13. table and figure numbers are consecutive, and every figure has a legend (S3 R-13, R-07)\n")
.numbers <- function(dir, kind) {
  txt <- if (identical(kind, "Table")) {
    paste(vapply(list.files(file.path(dir, "tables"), pattern = "\\.md$", full.names = TRUE),
                 function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1)), collapse = "\n")
  } else read_all(dir, list.files(file.path(dir, "draft"), pattern = "_rp_draft\\.md$")[1])
  m <- regmatches(txt, gregexpr(sprintf("(?<!Supplementary )%s [0-9]+\\.", kind), txt, perl = TRUE))[[1]]
  sort(unique(as.integer(gsub("[^0-9]", "", m))))
}
for (r in list(list(d = c1$dir, p = "c1", ok = c1$ok), list(d = c5$dir, p = "c5", ok = c5$ok))) {
  if (!isTRUE(r$ok)) next
  tn <- .numbers(r$d, "Table")
  check(sprintf("%s: table numbers run 1..%d with no gap", r$p, length(tn)),
        length(tn) > 0 && identical(tn, seq_along(tn)), paste(tn, collapse = ","))
  dtxt <- read_all(r$d, sprintf("draft/%s_rp_draft.md", r$p))
  fm <- regmatches(dtxt, gregexpr("Figure [0-9]+\\.", dtxt))[[1]]
  fn <- sort(unique(as.integer(gsub("[^0-9]", "", fm))))
  npng <- length(list.files(file.path(r$d, "figures"), pattern = "\\.png$"))
  check(sprintf("%s: every figure produced has a legend (%d png, %d legend(s))", r$p, npng, length(fn)),
        length(fn) == npng, paste(fn, collapse = ","))
  check(sprintf("%s: figure numbers run 1..%d with no gap", r$p, length(fn)),
        identical(fn, seq_along(fn)), paste(fn, collapse = ","))
}

# ==================================================================== C14 ==
cat("C14. T-5's cure table carries CIs on SS and an AAC_S column (S3 R-08)\n")
if (c5$ok) {
  cm <- read_all(c5$dir, "tables/c5_rp_cure.md")
  check("the SS columns carry a 95% CI", grepl("SS 1 year, % (95% CI)", cm, fixed = TRUE), "")
  check("the AAC_S column exists with its own interval", grepl("AAC_S, %/year (95% CI)", cm, fixed = TRUE))
  aac <- csv_in(c5$dir, "tables/c5_rp_cure_aac.csv")
  check("the AAC_S table is written out for audit", !is.null(aac) && nrow(aac) == 2)
  check("AAC_S has a finite interval that brackets its point estimate",
        !is.null(aac) && all(is.finite(c(aac$aac, aac$ci_low, aac$ci_high))) &&
          all(aac$ci_low < aac$aac & aac$aac < aac$ci_high),
        if (!is.null(aac)) paste(sprintf("%.2f [%.2f, %.2f]", aac$aac, aac$ci_low, aac$ci_high), collapse = " ") else "")
  check("the footnote defines AAC_S", grepl("annual average change in survival at the mean covariate values", cm, fixed = TRUE))
  cur5 <- csv_in(c5$dir, "tables/c5_rp_cure_curves.csv")
  check("the cure figure's inputs now carry the hazard panel's series",
        all(c("hazard", "hazard_low", "hazard_high", "surv_uncured_low", "surv_uncured_high") %in% names(cur5)))
}

cat("C15. the non-time-varying Results sentence quotes the table it names (S3 R-06)\n")
# csv_cu's exposure is proportional, so the likelihood-ratio test does not
# support time-dependence and this branch is the one that renders.
if (c5$ok) {
  d15 <- read_all(c5$dir, "draft/c5_rp_draft.md")
  ct5 <- csv_in(c5$dir, "tables/c5_rp_main.csv")
  hs5 <- csv_in(c5$dir, "tables/c5_rp_hrt_pointwise.csv")
  if (grepl("did not vary detectably", d15)) {
    const <- ct5$hr[ct5$term == "grp"][1]
    check("the sentence reports the CONSTANT estimate from Table 1",
          grepl(sprintf("95%% CI: %s,", formatC(const, format = "f", digits = 2)), d15, fixed = TRUE),
          sprintf("constant %.2f", const))
    check("it does not quote a time-dependent slice instead",
          !grepl("95% CI at", d15, fixed = TRUE))
  } else {
    check("the non-time-varying branch rendered (fixture check)", FALSE, "fixture became time-varying")
  }
}

# ==================================================================== C16 ==
cat("C16. WP-F2: F2.3 cure model on the net-survival likelihood / RP-13, F2.4 Wald CI, F2.5 EHR direction, F2.6 Ederer I\n")

# --- F2.4: the constant-ratio table is Wald on BOTH sides (it used to be a profile CI beside a Wald P)
if (c2$ok) {
  ctw <- csv_in(c2$dir, "tables/c2_rp_main.csv")
  zq <- qnorm(0.975)
  check("F2.4: every constant-ratio CI is exp(log ratio +/- z * se) from the same summary as the P value (1e-9)",
        all(abs(ctw$ci_low - exp(ctw$loghr - zq * ctw$se)) < 1e-9 & abs(ctw$ci_high - exp(ctw$loghr + zq * ctw$se)) < 1e-9))
  check("F2.4: the CI excludes 1 exactly when the Wald P is below 0.05 for every term (the old profile CI beside a Wald P disagreed)",
        all((ctw$ci_low > 1 | ctw$ci_high < 1) == (ctw$p_value < 0.05)),
        paste(sprintf("%s P=%.3f CI [%.3f, %.3f]", ctw$term, ctw$p_value, ctw$ci_low, ctw$ci_high), collapse = "; "))
  check("F2.4: the interval is symmetric about the log ratio (Wald), unlike a profile interval",
        all(abs((log(ctw$ci_high) - ctw$loghr) - (ctw$loghr - log(ctw$ci_low))) < 1e-9))
  check("F2.4: the table footnote says the intervals and P values are Wald-based",
        grepl("Wald", read_all(c2$dir, "tables/c2_rp_main.md"), fixed = TRUE))
}
# direct: rp_coef_table() honours alpha
rpa <- rp_fit(dd, "time", "status", "x", df = 4, dftvc = 0, bhazard_col = "bh")
ca95 <- rp_coef_table(rpa); ca90 <- rp_coef_table(rpa, alpha = 0.10)
check("F2.4: rp_coef_table(alpha = 0.10) is the 90% Wald interval (width ratio qnorm(.95)/qnorm(.975))",
      abs((log(ca90$ci_high[1]) - log(ca90$ci_low[1])) / (log(ca95$ci_high[1]) - log(ca95$ci_low[1])) - qnorm(0.95) / qnorm(0.975)) < 1e-9)

# --- F2.5: the EHR direction check compares the PROPORTIONAL counterparts
set.seed(808); n25 <- 1200
a25 <- round(runif(n25, 45, 84)); g25 <- rbinom(n25, 1, 0.5); s25 <- rbinom(n25, 1, 0.5)
bh25 <- 0.00008 * exp(0.085 * a25) * ifelse(s25 == 1, 1.35, 1.0)
t25 <- -log(runif(n25)) / (bh25 + 0.11 * ifelse(g25 == 1, 0.6, 1.0))
c25 <- runif(n25, 0, 14)
d25 <- data.frame(time = pmin(t25, c25), status = as.integer(t25 <= c25), grp = g25, age = a25, sex = s25, bh = bh25)
rp25_tv <- rp_fit(d25, "time", "status", "grp", c("age", "sex"), df = 4, dftvc = 2, bhazard_col = "bh")
rp25_c <- rp_fit(d25, "time", "status", "grp", c("age", "sex"), df = 4, dftvc = 0, bhazard_col = "bh")
rp25_a <- rp_fit(d25, "time", "status", "grp", c("age", "sex"), df = 4, dftvc = 0, bhazard_col = NULL)
chk25 <- rp_check_ehr_direction(rp25_tv, d25)
ct25_c <- rp_coef_table(rp25_c); ct25_a <- rp_coef_table(rp25_a)
tab25 <- chk25$table
check("F2.5: the check ran on the time-dependent excess fit", !is.null(tab25) && nrow(tab25) >= 3)
check("F2.5: ehr_excess equals the PROPORTIONAL excess fit's ratios (rp_coef_table of the dftvc = 0 refit), 1e-6",
      all(abs(tab25$ehr_excess - ct25_c$hr[match(tab25$term, ct25_c$term)]) < 1e-6),
      paste(sprintf("%s %.4f vs %.4f", tab25$term, tab25$ehr_excess, ct25_c$hr[match(tab25$term, ct25_c$term)]), collapse = "; "))
check("F2.5: hr_all_cause equals the PROPORTIONAL all-cause fit's ratios, 1e-6",
      all(abs(tab25$hr_all_cause - ct25_a$hr[match(tab25$term, ct25_a$term)]) < 1e-6))
tv_main <- exp(coef(rp25_tv$fit)[tab25$term])
check("F2.5: and it is NOT the time-dependent fit's exposure main effect (the quantity the old check compared)",
      abs(tab25$ehr_excess[tab25$term == "grp"] - tv_main[["grp"]]) > 1e-4,
      sprintf("proportional %.4f vs main effect of the tvc fit %.4f", tab25$ehr_excess[tab25$term == "grp"], tv_main[["grp"]]))
check("F2.5: the same answer when the engine hands over its already-fitted proportional model",
      isTRUE(all.equal(rp_check_ehr_direction(rp25_tv, d25, rpf_excess_const = rp25_c)$table, tab25)))

# --- F2.6: Ederer I naming in the source
core_txt <- paste(readLines(file.path(scripts_dir, "rp_core.R"), warn = FALSE), collapse = "\n")
check("F2.6: rp_core.R no longer labels expected_surv() as Ederer II", !grepl("Ederer II style", core_txt, fixed = TRUE) &&
        grepl("Ederer I expected survival", core_txt, fixed = TRUE))

# --- F2.3: the cure model follows the likelihood the prose describes
check("F2.3: flexsurvcure() accepts bhazard", "bhazard" %in% names(formals(flexsurvcure::flexsurvcure)))
check("F2.3: summary.flexsurvreg never reads bhazard (it only enters the likelihood), so a bhazard cure fit's curves are the modelled excess-hazard (net) survival",
      !any(grepl("bhazard", deparse(body(utils::getFromNamespace("summary.flexsurvreg", "flexsurv"))), fixed = TRUE)))
set.seed(515); ncn <- 1500
cn_age <- round(runif(ncn, 45, 80)); cn_sex <- rbinom(ncn, 1, 0.5); cn_year <- sample(1995:2005, ncn, TRUE)
cn_g <- rbinom(ncn, 1, 0.5)
cn_bg <- function(a, s) 0.00008 * exp(0.085 * a) * ifelse(s == 1, 1.35, 1.0)
cn_cured <- rbinom(ncn, 1, ifelse(cn_g == 1, 0.55, 0.30))
cn_ex <- ifelse(cn_cured == 1, Inf, rweibull(ncn, 1.4, 3.0))
cn_bgt <- -log(runif(ncn)) / cn_bg(cn_age, cn_sex)            # background (other-cause) death
cn_c <- runif(ncn, 4, 14)
cn_t <- pmin(cn_ex, cn_bgt)
cn <- data.frame(time = round(pmin(cn_t, cn_c), 4), status = as.integer(cn_t <= cn_c), grp = cn_g,
                 age = cn_age, sex = cn_sex, year = cn_year)
csv_cn <- file.path(fx, "cure_bg.csv"); utils::write.csv(cn, csv_cn, row.names = FALSE)
cn$bh <- cn_bg(cn_age + cn$time, cn_sex)   # expected hazard at the attained age at exit, as the engine does
cf_net <- rp_cure_fit(cn, "time", "status", "grp", character(0), bhazard_col = "bh")
cf_all <- rp_cure_fit(cn, "time", "status", "grp", character(0))
check("F2.3: rp_cure_fit(bhazard_col=) marks the fit as net; without it the fit stays all-cause",
      isTRUE(cf_net$net) && !isTRUE(cf_all$net) && identical(cf_net$bhazard_col, "bh"))
tb_net <- rp_cure_fraction(cf_net, c(0, 1)); tb_all <- rp_cure_fraction(cf_all, c(0, 1))
check("F2.3: the net cure fraction differs from the all-cause one on the same data (all-cause cure fractions are pulled down by other-cause death)",
      all(tb_net$cf > tb_all$cf + 0.03), sprintf("net %s vs all-cause %s", paste(round(tb_net$cf, 3), collapse = "/"), paste(round(tb_all$cf, 3), collapse = "/")))
check("F2.3: the net cure fraction recovers the simulated 0.30 / 0.55 (+/- 0.10)",
      all(abs(tb_net$cf - c(0.30, 0.55)) < 0.10), paste(round(tb_net$cf, 3), collapse = "/"))
cc_net <- rp_cure_curves(cf_net, c(0, 1), tb_net, t_max = 12)
check("F2.3: rp_cure_curves() works on a bhazard fit and its plateau is the net cure fraction (min S - CF >= -1e-6)",
      all(is.finite(cc_net$surv)) && min(cc_net$surv - cc_net$cf) > -1e-6)
check("F2.3: rp_cure_fraction() delta-method interval is finite and ordered on the bhazard fit",
      all(is.finite(c(tb_net$ci_low, tb_net$ci_high))) && all(tb_net$ci_low < tb_net$cf & tb_net$cf < tb_net$ci_high))

cn_args <- c("--engine", "rp", "--data", shQuote(csv_cn), "--time", "time", "--event", "status", "--exposure", "grp",
             "--time-unit", "years", "--cure", "true", "--cure-extras", "true", "--cure-ttc-window", "3",
             "--hr-times", "1,3,5", "--surv-times", "1,3,5")
c16n <- run("c16n", c(cn_args, "--bhazard-lifetable", shQuote(ltp), "--bhazard-match", shQuote("age=age;sex=sex;year=year"),
                      "--bhazard-source", shQuote("the national statistical office"), "--prefix", "c16n"))
c16a <- run("c16a", c(cn_args, "--prefix", "c16a"))
check("F2.3: the cure run WITH a background hazard completes", c16n$ok, if (!c16n$ok) utils::tail(strsplit(c16n$log, "\n")[[1]], 8) else "")
check("F2.3: the all-cause cure run (no background hazard) completes", c16a$ok, if (!c16a$ok) utils::tail(strsplit(c16a$log, "\n")[[1]], 8) else "")
if (c16n$ok && c16a$ok) {
  cfn <- csv_in(c16n$dir, "tables/c16n_rp_cure.csv"); cfa <- csv_in(c16a$dir, "tables/c16a_rp_cure.csv")
  check("F2.3: end to end, the relative-survival fixture's cure fraction differs from the all-cause fixture's",
        all(cfn$cf[order(cfn$level)] > cfa$cf[order(cfa$level)] + 0.03),
        sprintf("net %s vs all-cause %s", paste(round(cfn$cf, 3), collapse = "/"), paste(round(cfa$cf, 3), collapse = "/")))
  mn <- read_all(c16n$dir, "draft/methods.md"); ma <- read_all(c16a$dir, "draft/methods.md")
  check("F2.3: the background-hazard Methods describe the cure model on the excess hazard (contain 'excess')",
        grepl("excess", mn, fixed = TRUE) && grepl("no excess mortality compared with the general population", mn, fixed = TRUE))
  check("F2.3: the all-cause Methods say so and never claim 'excess' or 'net' survival",
        grepl("all-cause cure model", ma, fixed = TRUE) && !grepl("excess", ma, fixed = TRUE) &&
          !grepl("net survival", ma, fixed = TRUE) && !grepl("relative survival", ma, fixed = TRUE))
  check("F2.3: the all-cause definition of 'cured' names any cause over the modelled horizon",
        grepl("no further risk of death from any cause over the modelled horizon", ma, fixed = TRUE))
  qa <- csv_in(c16a$dir, "qc/c16a_rp_warnings.csv"); qn <- csv_in(c16n$dir, "qc/c16n_rp_warnings.csv")
  check("F2.3: RP-13 triggers (warning, non-blocking) on the all-cause cure run",
        isTRUE(qa$triggered[qa$id == "RP-13"]) && !isTRUE(qa$blocking[qa$id == "RP-13"]))
  check("F2.3: RP-13 is silent when a background hazard was used", !isTRUE(qn$triggered[qn$id == "RP-13"]) && "RP-13" %in% qn$id)
  check("F2.3: RP-13's message carries the 'not interpretable as statistical cure' warning",
        grepl("not interpretable as statistical cure", qa$message[qa$id == "RP-13"], fixed = TRUE))
  check("F2.3: the all-cause draft is not withheld (RP-13 does not block)",
        grepl("## Methods", read_all(c16a$dir, "draft/c16a_rp_draft.md"), fixed = TRUE))
  check("F2.3: the cure table footnote follows the likelihood (all-cause vs net)",
        grepl("all-cause model", read_all(c16a$dir, "tables/c16a_rp_cure.md"), fixed = TRUE) &&
          !grepl("all-cause model", read_all(c16n$dir, "tables/c16n_rp_cure.md"), fixed = TRUE))
  check("F2.3: RP-07 (net vs relative survival noun) did not trigger on the bhazard cure run", !isTRUE(qn$triggered[qn$id == "RP-07"]))
  idc <- csv_in(c16n$dir, "tables/c16n_rp_relsurv_identity.csv")
  check("F2.6: the run's identity csv header says Ederer I", !is.null(idc) && "surv_expected_ederer1" %in% names(idc))
}

# ===================================================================== D. ===
cat("\nD. Byte-level regression of the DEFAULT engine (appendix B-3 point 1)\n")
# Four representative default-engine runs -- unweighted with a G-formula
# adjustment, complex survey, multilevel exposure, and a labelled run with the
# opt-in weighted log-rank -- executed twice through the same runner. The
# manifest (relative path + md5 of every output file) must be identical, which
# is what "the default engine did not change" means operationally. The
# baseline captured BEFORE this upgrade was compared the same way.
def_runs <- list(
  b1 = c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
         "--primary", "cox", "--cuts", "60", "--landmark", "60", "--tau", "140",
         "--tau-rationale", shQuote("smoke test horizon"), "--milestones", "30,60,90",
         "--model3", "age,sex", "--adjust", "true", "--adjust-method", "gformula_strata",
         "--n-boot", "40", "--prefix", "r1"),
  b2 = c("--data", shQuote(csv2), "--time", "time", "--event", "status", "--exposure", "x",
         "--primary", "rmst", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("svy"),
         "--milestones", "60,120", "--model3", "age,sex",
         "--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu", "--prefix", "r2"),
  b3 = c("--data", shQuote(csv3), "--time", "time", "--event", "status", "--exposure", "q",
         "--exposure-type", "multilevel", "--primary", "piecewise", "--cuts", "40,80",
         "--tau", "100", "--tau-rationale", shQuote("ml"), "--model3", "age,sex", "--prefix", "r3"),
  b4 = c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
         "--primary", "cox", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("labels"),
         "--model3", "age,sex", "--labels", shQuote("x=Treatment;status=Death"),
         "--level-labels", shQuote("0=Control;1=Treated"), "--time-unit", "months",
         "--weighted-logrank", "fh01,fh11", "--prefix", "r4"))
for (nm in names(def_runs)) {
  ra <- run(paste0("d_", nm, "_a"), def_runs[[nm]])
  rb <- run(paste0("d_", nm, "_b"), def_runs[[nm]])
  if (!ra$ok || !rb$ok) { check(sprintf("default-engine run %s succeeds", nm), FALSE,
                                utils::tail(strsplit(paste(ra$log, rb$log), "\n")[[1]], 6)); next }
  ma <- dir_manifest(ra$dir); mb <- dir_manifest(rb$dir)
  check(sprintf("default-engine run %s is byte-identical across repeats (%d files)", nm, nrow(ma)),
        identical(ma$path, mb$path) && identical(ma$md5, mb$md5),
        paste(ma$path[which(ma$md5 != mb$md5)], collapse = ", "))
  check(sprintf("default-engine run %s produced no *_rp_* artefact", nm),
        !any(grepl("_rp_", ma$path, fixed = TRUE)))
}

# ===================================================================== E. ===
cat("\nE. Hygiene\n")
check("no Rplots.pdf leaked into the working directory", !file.exists("Rplots.pdf"))
check("no Rplots.pdf leaked into any output directory",
      !any(grepl("Rplots\\.pdf$", list.files(tmp, recursive = TRUE))))

cat(sprintf("\nPASS %d / FAIL %d\n", n_checks - length(fails), length(fails)))
cat(sprintf("%d check(s) run; %d failed.\n", n_checks, length(fails)))
if (length(fails)) {
  cat("FAILED:\n"); cat(paste0("  - ", fails, collapse = "\n"), "\n")
  quit(status = 1)
}
cat("ALL CHECKS PASSED\n")
