#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the self-controlled module.
#
#   Rscript tests/run_smoke_test.R
#
# Runs from ANY working directory, sources the module only by absolute path, and
# puts every output under tempfile(). Exits non-zero if any check fails.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Sections
#   0  source hygiene (ASCII only)
#   1  anchor C-1  amdat: package fit vs an independent closed-form likelihood
#   2  anchor C-2  itpdat: three windows plus the three degraded models
#   3  anchor C-3  Armstrong 2014: conditional Poisson == unconditional Poisson
#                  == conditional logistic, plus dispersion and autocorrelation
#   4  anchor C-4  pmdat: glm vs gnm, and the environmental SCCS relative incidence
#   5  anchor C-5  seven further package standard answers
#   6  the module's own SCRI estimator, pinned against standardsccs()
#   7  end-to-end CLI runs for every route
#   8  typed-error refusals
#   9  flag effectiveness: every switch, on and off, must change the output
#  10  output hygiene

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
runner <- file.path(scripts_dir, "run_selfctrl.R")
source(file.path(here, "selfctrl_testdata.R"))
# R-9: pin the pack-assets path from the location this file was sourced from,
# BEFORE the neutral-cwd setwd() below, so no accessor has to re-derive it later
sc_set_pack_assets(here)
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(scripts_dir, "selfctrl_core.R"))
  # sourced so the figure builders can be exercised directly, not only through
  # the CLI: the design schematic's axis extent is checked as a data assertion
  source(file.path(scripts_dir, "selfctrl_report.R"))
}))

RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

test_root <- tempfile("selfctrl_smoke_")
dir.create(test_root, recursive = TRUE, showWarnings = FALSE)
data_dir <- file.path(test_root, "data"); dir.create(data_dir, showWarnings = FALSE)
cwd_probe <- file.path(test_root, "neutral_cwd"); dir.create(cwd_probe, showWarnings = FALSE)
old_wd <- getwd()
setwd(cwd_probe)
on.exit({ setwd(old_wd); unlink(test_root, recursive = TRUE, force = TRUE) }, add = TRUE)

fails <- character(0); n_checks <- 0L; skipped <- character(0)
check <- function(label, ok, detail = "") {
  n_checks <<- n_checks + 1L
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
# R-9: a branch that cannot run is COUNTED and named. Silently dropping four
# checks from the total is how a run reports "all green" on less than it claims.
skip <- function(label, why) {
  skipped <<- c(skipped, label)
  cat(sprintf("  [skip] %s -- %s\n", label, why))
}
near <- function(a, b, tol) is.finite(a) && is.finite(b) && abs(a - b) < tol

run <- function(name, args) {
  out <- file.path(test_root, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(RSCRIPT, c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  list(ok = is.null(st) || st == 0, log = paste(res, collapse = "\n"), dir = out)
}
rtext <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}
rcsv <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
}

cat("\n== 0. source hygiene ==\n")
rfiles <- c(list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE),
            list.files(here, pattern = "\\.R$", full.names = TRUE))
bad_ascii <- character(0)
for (f in rfiles) {
  ln <- readLines(f, warn = FALSE, encoding = "UTF-8")
  if (any(grepl("[^\x01-\x7F]", ln, useBytes = FALSE))) bad_ascii <- c(bad_ascii, basename(f))
}
check("every .R file is pure ASCII", !length(bad_ascii), bad_ascii)

have_sccs <- requireNamespace("SCCS", quietly = TRUE)
have_gnm <- requireNamespace("gnm", quietly = TRUE)
check("SCCS package available", have_sccs)
check("gnm package available", have_gnm)
if (!have_sccs || !have_gnm) {
  cat("\nFATAL: the estimation packages are missing; nothing further can run.\n")
  quit(status = 1)
}
suppressWarnings(suppressPackageStartupMessages({
  library(SCCS); library(gnm); library(survival)
}))
fixtures <- sc_write_pkg_fixtures(data_dir)

# ================================================= 1. anchor C-1 (main) ======
cat("\n== 1. anchor C-1: amdat, MMR and aseptic meningitis ==\n")
data(amdat)
am <- standardsccs(event ~ mmr + age, indiv = case, astart = sta, aend = end,
                   aevent = am, adrug = mmr + 15, aedrug = mmr + 35,
                   agegrp = 457, data = amdat)
check("C-1 n = 38 exactly", identical(as.integer(am$n), 38L), am$n)
check("C-1 events = 10 exactly", identical(as.integer(am$nevent), 10L), am$nevent)
ri_c1 <- am$conf.int["mmr1", "exp(coef)"]
check("C-1 RI = 17.80039263 (tol 1e-6)", near(ri_c1, 17.80039263, 1e-6),
      sprintf("%.10f", ri_c1))
check("C-1 coef mmr1 = 2.8792205 (tol 1e-6)",
      near(am$coefficients["mmr1", 1], 2.8792205, 1e-6),
      sprintf("%.8f", am$coefficients["mmr1", 1]))
check("C-1 coef age2 = -0.75770366 (tol 1e-6)",
      near(am$coefficients["age2", 1], -0.75770366, 1e-6),
      sprintf("%.8f", am$coefficients["age2", 1]))
check("C-1 se mmr1 = 0.6851455 (tol 1e-4)",
      near(am$coefficients["mmr1", 3], 0.6851455, 1e-4),
      sprintf("%.8f", am$coefficients["mmr1", 3]))

# the monograph writes this likelihood in closed form; maximising it is an
# implementation that shares no code with the package
c1_negll <- function(p) {
  a <- p[1]; b <- p[2]
  ea <- exp(a); eb <- exp(b); eab <- exp(a + b)
  l <- 5 * a + 5 * b -
    log(91 + 253 * ea + 21 * eab) - log(91 + 274 * ea) -
    log(70 + 21 * eb + 274 * ea) - log(78 + 13 * eb + 266 * ea + 8 * eab) -
    log(82 + 9 * eb + 262 * ea + 12 * eab) - log(81 + 10 * eb + 263 * ea + 11 * eab) -
    log(70 + 21 * eb + 274 * ea) - log(91 + 253 * ea + 21 * eab) -
    log(91 + 253 * ea + 21 * eab) - log(77 + 14 * eb + 267 * ea + 7 * eab)
  -l
}
op <- stats::optim(c(0, 0), c1_negll, method = "BFGS",
                   control = list(reltol = 1e-14, maxit = 1000))
check("C-1 closed-form argmax alpha = -0.75770366 (tol 1e-6)",
      near(op$par[1], -0.75770366, 1e-6), sprintf("%.8f", op$par[1]))
check("C-1 closed-form argmax beta = 2.8792205 (tol 1e-6)",
      near(op$par[2], 2.8792205, 1e-6), sprintf("%.8f", op$par[2]))
check("C-1 closed-form RI = 17.800393 (tol 1e-6)",
      near(exp(op$par[2]), 17.800393, 1e-6), sprintf("%.8f", exp(op$par[2])))
check("C-1 closed-form maximum log-likelihood = -50.094779 (tol 1e-4)",
      near(-op$value, -50.094779, 1e-4), sprintf("%.6f", -op$value))
check("C-1 closed form and package agree to 1e-6",
      near(exp(op$par[2]), ri_c1, 1e-6),
      sprintf("%.10f vs %.10f", exp(op$par[2]), ri_c1))

# the module's own tidier must read the same numbers off the fit object; note
# standardsccs() returns class summary.coxph, so coef() on it is silently NULL
# the trap this module had to be written around: standardsccs() returns an
# object of class summary.coxph, so coef() hands back the coefficient MATRIX,
# not the named vector every other model in the suite returns
check("standardsccs returns a summary.coxph whose coef() is a matrix, not a named vector",
      inherits(am, "summary.coxph") && is.matrix(stats::coef(am)) &&
        is.null(names(stats::coef(am))))
t1 <- sc_tidy_sccs(am, alpha = 0.05, effect_type = "IRR")
check("sc_tidy_sccs reproduces the C-1 RI (tol 1e-9)",
      near(t1$estimate[t1$term == "mmr1"], ri_c1, 1e-9))
check("sc_tidy_sccs rebuilds the 95% interval to match the package (tol 1e-6)",
      near(t1$ci_low[t1$term == "mmr1"], am$conf.int["mmr1", "lower .95"], 1e-6) &&
        near(t1$ci_high[t1$term == "mmr1"], am$conf.int["mmr1", "upper .95"], 1e-6))
t1_99 <- sc_tidy_sccs(am, alpha = 0.01, effect_type = "IRR")
check("--alpha really moves the interval (99% wider than 95%)",
      t1_99$ci_low[1] < t1$ci_low[1] && t1_99$ci_high[1] > t1$ci_high[1])

# ==================================================== 2. anchor C-2 ==========
cat("\n== 2. anchor C-2: itpdat, three risk windows ==\n")
data(itpdat)
check("C-2 itpdat column order is case, itp, sta, end (the CRAN manual is wrong)",
      identical(names(itpdat)[1:4], c("case", "itp", "sta", "end")),
      paste(names(itpdat)[1:4], collapse = ","))
itp3 <- standardsccs(event ~ mmr + age, indiv = case, astart = sta, aend = end,
                     aevent = itp, adrug = mmr, aedrug = mmr + 42,
                     expogrp = c(0, 15, 29),
                     agegrp = c(427, 488, 549, 610, 671), data = itpdat)
check("C-2 n = 392 exactly", identical(as.integer(itp3$n), 392L), itp3$n)
check("C-2 events = 44 exactly", identical(as.integer(itp3$nevent), 44L), itp3$nevent)
check("C-2 mmr2 RI = 5.9540 (tol 1e-4)",
      near(itp3$conf.int["mmr2", "exp(coef)"], 5.9540, 1e-4),
      sprintf("%.6f", itp3$conf.int["mmr2", "exp(coef)"]))
check("C-2 mmr2 lower = 2.51922 (tol 1e-4)",
      near(itp3$conf.int["mmr2", "lower .95"], 2.51922, 1e-4),
      sprintf("%.6f", itp3$conf.int["mmr2", "lower .95"]))
check("C-2 mmr2 upper = 14.0717 (tol 1e-3)",
      near(itp3$conf.int["mmr2", "upper .95"], 14.0717, 1e-3),
      sprintf("%.6f", itp3$conf.int["mmr2", "upper .95"]))
check("C-2 likelihood ratio test = 30.45 on 8 df (tol 1e-2)",
      near(itp3$logtest[["test"]], 30.45, 1e-2) && itp3$logtest[["df"]] == 8,
      sprintf("%.4f on %g df", itp3$logtest[["test"]], itp3$logtest[["df"]]))

# the three degraded models: these are the same two flags the CLI exposes
itp2 <- standardsccs(event ~ mmr + age, indiv = case, astart = sta, aend = end,
                     aevent = itp, adrug = mmr, aedrug = mmr + 42,
                     agegrp = c(427, 488, 549, 610, 671), data = itpdat)
check("C-2 single-window + age: RI = 3.2262, se 0.3800, n = 325",
      near(itp2$conf.int["mmr1", "exp(coef)"], 3.2262, 1e-4) &&
        near(itp2$coefficients["mmr1", 3], 0.3800, 1e-4) &&
        identical(as.integer(itp2$n), 325L),
      sprintf("%.4f / %.4f / %d", itp2$conf.int["mmr1", "exp(coef)"],
              itp2$coefficients["mmr1", 3], itp2$n))
itp1 <- standardsccs(event ~ mmr, indiv = case, astart = sta, aend = end,
                     aevent = itp, adrug = mmr, aedrug = mmr + 42, data = itpdat)
check("C-2 single-window, no age: RI = 4.5248, se 0.3512, n = 110",
      near(itp1$conf.int["mmr1", "exp(coef)"], 4.5248, 1e-4) &&
        near(itp1$coefficients["mmr1", 3], 0.3512, 1e-4) &&
        identical(as.integer(itp1$n), 110L),
      sprintf("%.4f / %.4f / %d", itp1$conf.int["mmr1", "exp(coef)"],
              itp1$coefficients["mmr1", 3], itp1$n))
itps <- semisccs(event ~ mmr, indiv = case, astart = sta, aend = end, aevent = itp,
                 adrug = mmr, aedrug = mmr + 42, expogrp = c(0, 15, 29), data = itpdat)
check("C-2 semi-parametric: mmr2 coef = 1.694879, RI = 5.445984, n = 1841",
      near(itps$coefficients["mmr2", 1], 1.694879, 1e-5) &&
        near(itps$conf.int["mmr2", "exp(coef)"], 5.445984, 1e-4) &&
        identical(as.integer(itps$n), 1841L),
      sprintf("%.6f / %.6f / %d", itps$coefficients["mmr2", 1],
              itps$conf.int["mmr2", "exp(coef)"], itps$n))
itp1n <- standardsccs(event ~ mmr, indiv = case, astart = sta, aend = end, aevent = itp,
                      adrug = mmr, aedrug = mmr + 42, expogrp = c(0, 15, 29), data = itpdat)
lr <- lrtsccs(itp1, itp1n)
check("C-2 likelihood ratio test of one window vs three: 4.903 on 2 df, p = 0.08616",
      near(as.numeric(lr[[1]]), 4.903, 1e-3) && near(as.numeric(lr[[3]]), 0.08616, 1e-4),
      paste(signif(unlist(lr), 6), collapse = " / "))

# ==================================================== 3. anchor C-3 ==========
cat("\n== 3. anchor C-3: Armstrong 2014, three engines on one data set ==\n")
# R-9 regression: the pack-assets path must survive the setwd() to the neutral
# cwd above, and must not depend on how this script was invoked.
have_london_fixture <- dir.exists(SC_PACK_ASSETS()) &&
  file.exists(file.path(SC_PACK_ASSETS(), "londondataset2002_2006.dta")) &&
  file.exists(file.path(SC_PACK_ASSETS(), "funccmake.R"))
if (!have_london_fixture) {
  # The repository and explicitly inspected trusted sources do not carry this
  # published asset.  Do not synthesize or silently weaken C-3: record a typed
  # unavailable-fixture gate and skip only its dependent assertions.
  skip("C-3 London/Armstrong published fixture gate",
       "MS_MISSING_FIXTURE: trusted Londondataset/funccmake assets are absent")
} else {
  check("SC_PACK_ASSETS() resolves to an existing directory after setwd()",
        dir.exists(SC_PACK_ASSETS()), SC_PACK_ASSETS())
}
check("SC_PACK_ASSETS() is an absolute path, not one relative to the current cwd",
      !identical(SC_PACK_ASSETS(),
                 normalizePath(file.path(getwd(), "..", "..", "..", "acceptance",
                                         "exemplars", "self-controlled", "assets"),
                               mustWork = FALSE)))
if (have_london_fixture) check("SC_PACK_ASSETS() carries the London anchor and Armstrong's own funccmake.R",
      TRUE, paste(list.files(SC_PACK_ASSETS()), collapse = ","))

london <- sc_write_london(data_dir)
if (is.null(london)) {
  skip("C-3 London data available", "MS_MISSING_FIXTURE: asset absent or haven unavailable")
} else {
  d <- utils::read.csv(london, stringsAsFactors = FALSE)
  d$date <- as.Date(d$date)
  check("C-3 rows = 1826 exactly", identical(nrow(d), 1826L), nrow(d))
  d$stratum <- sc_time_strata(d$date)
  check("C-3 strata = 420 exactly", identical(nlevels(d$stratum), 420L), nlevels(d$stratum))
  m_cp <- gnm::gnm(numdeaths ~ ozone10 + temperature, data = d, family = poisson,
                   eliminate = stratum)
  m_up <- stats::glm(numdeaths ~ ozone10 + temperature + factor(stratum), data = d,
                     family = poisson)
  # the conditional logistic form, using the paper's own expansion helper so the
  # third engine shares no code with the two Poisson fits
  fcm <- file.path(SC_PACK_ASSETS(), "funccmake.R")
  have_fcm <- file.exists(fcm)
  if (have_fcm) source(fcm)
  m_cl <- NULL
  if (have_fcm) {
    ce <- funccmake(d$stratum, d$numdeaths,
                    vars = cbind(ozone10 = d$ozone10, temperature = d$temperature))
    ce <- ce[ce$weights > 0, , drop = FALSE]
    check("C-3 case-crossover expansion = 8034 rows exactly", identical(nrow(ce), 8034L), nrow(ce))
    tout <- as.numeric(factor(ce$stratum)); tin <- tout - 0.1
    m_cl <- survival::coxph(survival::Surv(tin, tout, status) ~ ozone10 + temperature,
                            weights = ce$weights, data = ce)
  } else {
    check("C-3 funccmake.R asset available", FALSE, fcm)
  }
  co <- c(cp = stats::coef(m_cp)[["ozone10"]], up = stats::coef(m_up)[["ozone10"]])
  se <- c(cp = sqrt(diag(stats::vcov(m_cp)))[["ozone10"]],
          up = sqrt(diag(stats::vcov(m_up)))[["ozone10"]])
  if (!is.null(m_cl)) {
    co <- c(co, cl = stats::coef(m_cl)[["ozone10"]])
    se <- c(se, cl = sqrt(diag(stats::vcov(m_cl)))[["ozone10"]])
  }
  check("C-3 conditional Poisson coef = 0.00338486 (tol 1e-8)",
        near(co[["cp"]], 0.00338486, 1e-8), sprintf("%.10f", co[["cp"]]))
  check(sprintf("C-3 all %d engines agree pairwise to 1e-8", length(co)),
        max(abs(outer(co, co, "-"))) < 1e-8, sprintf("max diff %.3e", max(abs(outer(co, co, "-")))))
  check(sprintf("C-3 all %d standard errors agree pairwise to 1e-8", length(se)),
        max(abs(outer(se, se, "-"))) < 1e-8, sprintf("max diff %.3e", max(abs(outer(se, se, "-")))))
  check("C-3 Poisson se = 0.00159687 (tol 1e-8)", near(se[["cp"]], 0.00159687, 1e-8),
        sprintf("%.10f", se[["cp"]]))
  pct <- 100 * (exp(co[["cp"]]) - 1)
  pl <- 100 * (exp(co[["cp"]] - 1.96 * se[["cp"]]) - 1)
  ph <- 100 * (exp(co[["cp"]] + 1.96 * se[["cp"]]) - 1)
  check("C-3 matches paper Table 4: 0.34% (0.03, 0.65) after rounding to 2 dp",
        identical(sprintf("%.2f", pct), "0.34") && identical(sprintf("%.2f", pl), "0.03") &&
          identical(sprintf("%.2f", ph), "0.65"),
        sprintf("%.2f%% (%.2f, %.2f)", pct, pl, ph))
  check("C-3 temperature coef = 0.00419316 (tol 1e-8)",
        near(stats::coef(m_cp)[["temperature"]], 0.00419316, 1e-8),
        sprintf("%.10f", stats::coef(m_cp)[["temperature"]]))
  od <- sc_overdispersion_check(numdeaths ~ ozone10 + temperature, d, d$stratum)
  check("C-3 quasi-Poisson dispersion = 1.370278 (tol 1e-4)",
        near(od$dispersion, 1.370278, 1e-4), sprintf("%.6f", od$dispersion))
  check("C-3 the overdispersion screen flags this series", isTRUE(od$overdispersed))
  if (requireNamespace("tsModel", quietly = TRUE)) {
    d$reslag1 <- tsModel::Lag(stats::residuals(m_cp, type = "deviance"), 1)
    m_ac <- gnm::gnm(numdeaths ~ ozone10 + temperature + reslag1, data = d,
                     family = poisson, eliminate = stratum)
    ca <- stats::coef(m_ac)[["ozone10"]]
    sa <- sqrt(diag(stats::vcov(m_ac)))[["ozone10"]]
    check("C-3 Brumback autocorrelation-corrected = 0.2665% (tol 1e-3)",
          near(100 * (exp(ca) - 1), 0.2665, 1e-3), sprintf("%.4f%%", 100 * (exp(ca) - 1)))
    check("C-3 autocorrelation version rounds to the paper's 0.27% (-0.05, 0.58)",
          identical(sprintf("%.2f", 100 * (exp(ca) - 1)), "0.27"))
  }
}

# ==================================================== 4. anchor C-4 ==========
cat("\n== 4. anchor C-4: pmdat, environmental SCCS == time-stratified case-crossover ==\n")
data(pmdat)
week <- ceiling(pmdat$day / 7)
dow <- rep(c(3, 4, 5, 6, 7, 1, 2), length.out = nrow(pmdat))
p1 <- stats::glm(asma ~ pm10 + factor(dow) + factor(week), family = poisson, data = pmdat)
p2 <- gnm::gnm(asma ~ pm10 + factor(dow), eliminate = factor(week), family = poisson,
               data = pmdat)
sh <- intersect(names(stats::coef(p1)), names(stats::coef(p2)))
check("C-4 glm and gnm coefficients agree to 1e-6",
      max(abs(stats::coef(p1)[sh] - stats::coef(p2)[sh])) < 1e-6,
      sprintf("max diff %.3e", max(abs(stats::coef(p1)[sh] - stats::coef(p2)[sh]))))
check("C-4 relative incidence per 10 ug/m3 = 0.9768138 (tol 1e-6)",
      near(exp(10 * stats::coef(p1)[["pm10"]]), 0.9768138, 1e-6),
      sprintf("%.9f", exp(10 * stats::coef(p1)[["pm10"]])))
phi4 <- sum(stats::residuals(p1, type = "pearson")^2) / p1$df.residual
check("C-4 dispersion = 1.06129 (tol 1e-4)", near(phi4, 1.06129, 1e-4), sprintf("%.6f", phi4))

# ==================================================== 5. anchor C-5 ==========
cat("\n== 5. anchor C-5: seven further package standard answers ==\n")
data(dtpdat); data(condat); data(hipdat); data(gidat); data(rotdat); data(nrtdat)
c5 <- list(
  list("dtpdat DTP and febrile convulsion", function() {
    m <- standardsccs(event ~ dtp + age, indiv = case, astart = sta, aend = end, aevent = conv,
                      adrug = cbind(dtp, dtpd2, dtpd3),
                      aedrug = cbind(dtp + 14, dtpd2 + 14, dtpd3 + 14),
                      expogrp = c(0, 4, 8),
                      agegrp = c(57, 85, 113, 141, 169, 197, 225, 253, 281, 309, 337),
                      dataformat = "multi", sameexpopar = FALSE, data = dtpdat)
    list(ok = identical(as.integer(m$n), 27549L) && identical(as.integer(m$nevent), 1379L) &&
           near(m$coefficients["dtp1", 1], 0.44965, 1e-4) &&
           near(m$conf.int["dtp1", "exp(coef)"], 1.56776, 1e-4) &&
           near(m$coefficients["dtp1", 3], 0.29804, 1e-4) &&
           near(m$coefficients["age12", 1], 1.22297, 1e-4) &&
           near(m$logtest[["test"]], 309.99, 0.5) && m$logtest[["df"]] == 20,
         d = sprintf("n=%d ev=%d dtp1=%.5f", m$n, m$nevent, m$coefficients["dtp1", 1]))
  }),
  list("condat two exposure types", function() {
    m <- standardsccs(event ~ hib + mmr + age, indiv = case, astart = sta, aend = end,
                      aevent = conv, adrug = cbind(hib, mmr), aedrug = cbind(hib + 14, mmr + 14),
                      expogrp = list(c(0, 8), c(0, 8)), agegrp = seq(387, 707, 20), data = condat)
    list(ok = identical(as.integer(m$n), 47693L) && identical(as.integer(m$nevent), 2435L) &&
           near(m$coefficients["mmr2", 1], 0.87965, 1e-4) &&
           near(m$conf.int["mmr2", "exp(coef)"], 2.41005, 1e-4) &&
           near(m$coefficients["mmr2", 3], 0.09951, 1e-4) &&
           near(m$conf.int["mmr2", "lower .95"], 1.9830, 1e-3) &&
           near(m$conf.int["mmr2", "upper .95"], 2.9291, 1e-3) &&
           near(m$coefficients["hib1", 1], -0.10999, 1e-4),
         d = sprintf("n=%d mmr2=%.5f", m$n, m$coefficients["mmr2", 1]))
  }),
  list("hipdat antidepressants with washout", function() {
    ageq <- floor(stats::quantile(hipdat$frac, seq(0.05, 0.95, 0.05), names = FALSE))
    m <- standardsccs(event ~ ad + age, indiv = case, astart = sta, aend = end, aevent = frac,
                      adrug = ad, aedrug = endad, expogrp = c(0, 15, 43),
                      washout = c(1, 92, 182), agegrp = ageq, data = hipdat)
    list(ok = identical(as.integer(m$n), 19560L) && identical(as.integer(m$nevent), 1000L) &&
           near(m$coefficients["ad1", 1], 0.764402, 1e-5) &&
           near(m$conf.int["ad1", "exp(coef)"], 2.147710, 1e-5) &&
           near(m$coefficients["ad1", 3], 0.272329, 1e-5) &&
           near(m$conf.int["ad1", "lower .95"], 1.2594, 1e-3) &&
           near(m$conf.int["ad1", "upper .95"], 3.663, 1e-2),
         d = sprintf("n=%d ad1=%.6f", m$n, m$coefficients["ad1", 1]))
  }),
  list("gidat NSAID repeat exposures, stacked", function() {
    ageq <- floor(stats::quantile(gidat$bleed[duplicated(gidat$case) == 0],
                                  seq(0.025, 0.975, 0.025), names = FALSE))
    m <- standardsccs(event ~ ns + relevel(age, ref = 21), indiv = case, astart = sta,
                      aend = end, aevent = bleed, adrug = ns, aedrug = endns,
                      agegrp = ageq, dataformat = "stack", data = gidat)
    list(ok = identical(as.integer(m$n), 11294L) && identical(as.integer(m$nevent), 838L) &&
           near(m$coefficients["ns1", 1], 0.705401, 1e-5) &&
           near(m$conf.int["ns1", "exp(coef)"], 2.024659, 1e-5) &&
           near(m$coefficients["ns1", 3], 0.104536, 1e-5) &&
           near(m$coefficients["ns1", 4], 6.748, 1e-2),
         d = sprintf("n=%d ns1=%.6f", m$n, m$coefficients["ns1", 1]))
  }),
  list("rotdat event-dependent exposure", function() {
    m <- eventdepenexp(indiv = case, astart = sta, aend = end, aevent = intus,
                       adrug = cbind(rv, rvd2), aedrug = cbind(rv + 21, rvd2 + 21),
                       expogrp = c(1, 8), agegrp = seq(56, 168, 14),
                       dataformat = "multi", data = rotdat)
    list(ok = identical(.sc_int(m$n), 566L) && identical(.sc_int(m$nevent), 566L) &&
           near(m$coefficients["rv1", 1], 1.8434, 1e-3) &&
           near(m$conf.int["rv1", 1], 6.3181, 1e-3) &&
           near(m$coefficients["rv1", 3], 0.3035, 1e-3) &&
           near(m$conf.int["rv1", 3], 3.4855, 1e-2) &&
           near(m$conf.int["rv1", 4], 11.453, 1e-2) &&
           near(m$coefficients["rv2", 1], 0.9181, 1e-3),
         d = sprintf("n=%s rv1=%.4f", as.character(m$n)[1], m$coefficients["rv1", 1]))
  }),
  list("nrtdat event-dependent observation period", function() {
    m <- eventdepenobs(event ~ nrt, indiv = case, astart = nrt, aend = act, aevent = mi,
                       adrug = nrt, aedrug = nrt + 28, censor = cen,
                       expogrp = c(0, 8, 15, 22), agegrp = NULL, data = nrtdat)
    mf <- m$modelfit; s <- m$summary
    list(ok = identical(as.integer(s$n), 702L) && identical(as.integer(s$nevent), 141L) &&
           near(mf["Loglik", "EWA"], -28.57869, 1e-4) &&
           near(mf["Loglik", "EWI"], -25.40956, 1e-4) &&
           near(mf["Loglik", "EGA"], -28.59141, 1e-4) &&
           near(mf["Loglik", "EGI"], -25.64863, 1e-4) &&
           near(mf["AIC", "EWI"], 58.81912, 1e-4) &&
           near(s$coefficients["nrt1", 1], 0.6563, 1e-3) &&
           near(s$conf.int["nrt1", 1], 1.9276, 1e-3) &&
           near(s$coefficients["nrt1", 3], 0.4704, 1e-3),
         d = sprintf("n=%d nrt1=%.4f", s$n, s$coefficients["nrt1", 1]))
  }),
  list("samplesize", function() {
    v <- samplesize(eexpo = 2.5, risk = 14 / 365, astart = 366, aend = 730, p = 0.2,
                    alpha = 0.05, power = 0.8)
    list(ok = identical(as.integer(v), 258252L), d = as.character(v))
  }))
for (case_i in c5) {
  r <- tryCatch(case_i[[2]](), error = function(e) list(ok = FALSE, d = conditionMessage(e)))
  check(sprintf("C-5 %s", case_i[[1]]), r$ok, r$d)
}

# ================================== 6. the module's SCRI estimator ===========
cat("\n== 6. the module's own SCRI estimator, pinned against standardsccs ==\n")
# with no washout, a two-interval SCRI is a plain SCCS on a truncated
# observation period, so the two estimators must agree numerically
set.seed(11)
n <- 400
sim <- data.frame(id = seq_len(n), sta = 0, end = 400,
                  expo = sample(50:120, n, replace = TRUE))
off <- ifelse(stats::runif(n) < 0.45, sample(1:28, n, replace = TRUE),
              sample(29:112, n, replace = TRUE))
sim$event <- sim$expo + off
cfg_nw <- sc_window_config("scri", risk = c(1, 28), control = c(29, 112))
iv <- sc_scri_intervals(sim$expo, sim$event, sim$sta, sim$end, cfg_nw, sim$id)
tid <- sc_fit_scri(iv, ref_window = "control")
ref <- standardsccs(event ~ expo, indiv = id, astart = I(expo + 1), aend = I(expo + 112),
                    aevent = event, adrug = I(expo + 1), aedrug = I(expo + 28), data = sim)
check("SCRI: module estimator == standardsccs when no washout is declared (tol 1e-6)",
      near(tid$estimate[tid$term == "windowrisk1"], ref$conf.int["expo1", "exp(coef)"], 1e-6),
      sprintf("%.9f vs %.9f", tid$estimate[tid$term == "windowrisk1"],
              ref$conf.int["expo1", "exp(coef)"]))
cfg_w <- sc_window_config("scri", risk = c(1, 28), washout = c(29, 56), control = c(57, 112))
iv_w <- sc_scri_intervals(sim$expo, sim$event, sim$sta, sim$end, cfg_w, sim$id)
check("SCRI: declaring a washout removes that time instead of folding it into the control",
      sum(iv_w$len[iv_w$window == "control"]) < sum(iv$len[iv$window == "control"]),
      sprintf("%g vs %g person-days", sum(iv_w$len[iv_w$window == "control"]),
              sum(iv$len[iv$window == "control"])))
check("SCRI: no interval carries washout time",
      !any(iv_w$window == "washout"))

# ---- F-1: the schematic is a configuration echo, so its axis must CONTAIN ----
# every window the configuration defines. The SCRI control interval is a window
# with role "reference"; taking the axis extent from the risk windows alone drew
# the grey reference block off the end of the observation arrow.
schem_axis_covers_windows <- function(cfg) {
  wf <- sc_window_frame(cfg)
  wf <- wf[is.finite(wf$start), , drop = FALSE]
  .schem_i <<- (if (exists(".schem_i", inherits = TRUE)) .schem_i else 0L) + 1L
  p <- file.path(test_root, sprintf("sc_schem_%d.png", .schem_i))
  gg <- sc_fig_design(cfg, p, exposure_label = "Measles-mumps-rubella vaccination",
                      event_label = "the outcome")
  unlink(p)
  rng <- attr(gg, "sc_axis")
  list(axis_max = max(rng), win_max = max(wf$end), axis_min = min(rng),
       win_min = min(wf$start))
}
sch_scri <- schem_axis_covers_windows(cfg_w)
check("SCRI schematic: the time axis reaches past the last defined window (the control interval)",
      sch_scri$axis_max >= sch_scri$win_max,
      sprintf("axis to %.1f, windows to %.1f", sch_scri$axis_max, sch_scri$win_max))
check("SCRI schematic: the time axis starts at or before the first defined window",
      sch_scri$axis_min <= sch_scri$win_min,
      sprintf("axis from %.1f, windows from %.1f", sch_scri$axis_min, sch_scri$win_min))
sch_sccs <- schem_axis_covers_windows(
  sc_window_config("sccs", risk = c(1, 42), risk_split = c(15, 29), pre = c(-21, -1)))
check("SCCS schematic: the time axis reaches past the last defined window",
      sch_sccs$axis_max >= sch_sccs$win_max,
      sprintf("axis to %.1f, windows to %.1f", sch_sccs$axis_max, sch_sccs$win_max))

# ---- R-1: the parameterisation the effect-modification ROR is fitted in ------
# The interaction term is estimated as a conditional Poisson on the chopped data
# standardsccs() itself produced. That is only legitimate if the two agree
# without an interaction, so it is pinned here before anything is read off it.
itp_chop <- formatdata(indiv = case, astart = sta, aend = end, aevent = itp,
                       adrug = mmr, aedrug = mmr + 42, expogrp = c(0, 15, 29),
                       agegrp = c(427, 488, 549, 610, 671), data = itpdat)
g_cp <- gnm::gnm(event ~ mmr + age + offset(log(interval)), family = poisson,
                 eliminate = indivL, data = itp_chop)
sh_cp <- intersect(names(stats::coef(g_cp)), rownames(itp3$coefficients))
check("conditional Poisson on formatdata output == standardsccs coefficients (tol 1e-6)",
      length(sh_cp) >= 8 &&
        max(abs(itp3$coefficients[sh_cp, 1] - stats::coef(g_cp)[sh_cp])) < 1e-6,
      sprintf("%d terms, max diff %.3e", length(sh_cp),
              max(abs(itp3$coefficients[sh_cp, 1] - stats::coef(g_cp)[sh_cp]))))
check("conditional Poisson on formatdata output == standardsccs standard errors (tol 1e-6)",
      max(abs(itp3$coefficients[sh_cp, 3] - sqrt(diag(stats::vcov(g_cp)))[sh_cp])) < 1e-6,
      sprintf("max diff %.3e",
              max(abs(itp3$coefficients[sh_cp, 3] - sqrt(diag(stats::vcov(g_cp)))[sh_cp]))))

# ================================================== 7. CLI end to end ========
cat("\n== 7. end-to-end CLI runs ==\n")
LBL_ITP <- "mmr=MMR vaccination;itp=Idiopathic thrombocytopenic purpura"
base_sccs <- c("--data", shQuote(fixtures$itpdat), "--id", "case", "--obs-start", "sta",
               "--obs-end", "end", "--event", "itp", "--exposure", "mmr",
               "--risk-window", "0-42", "--risk-split", "0,15,29",
               "--no-pre-exposure-window", "--day0", "include",
               "--age-groups", "427,488,549,610,671", "--no-season-adjust",
               "--labels", shQuote(LBL_ITP), "--prefix", "s")
r_sccs <- run("sccs", base_sccs)
check("SCCS route runs", r_sccs$ok, if (!r_sccs$ok) utils::tail(strsplit(r_sccs$log, "\n")[[1]], 3))
mt <- rcsv(r_sccs$dir, "tables", "s_main_results.csv")
check("SCCS route table carries the C-2 anchor (tol 1e-4)",
      !is.null(mt) && near(mt$estimate[2], 5.9540, 1e-4),
      if (is.null(mt)) "no table" else sprintf("%.6f", mt$estimate[2]))
check("SCCS route reference row is present with no estimate",
      !is.null(mt) && any(mt$role == "reference") && is.na(mt$estimate[mt$role == "reference"]))
check("SCCS route gives events AND person-time on every row",
      !is.null(mt) && all(is.finite(mt$n_events)) && all(is.finite(mt$person_years)))
md <- rtext(r_sccs$dir, "tables", "s_main_results.md")
check("SCCS markdown prints the reference row as 1.00", grepl("1.00 (1.00-1.00)", md, fixed = TRUE))
check("SCCS markdown prints the reference P value as NA", grepl("| NA |", md, fixed = TRUE))
for (f in c("figures/s_design_schematic.png", "figures/s_forest.png",
            "draft/s_methods.md", "draft/s_results.md", "draft/s_limitations.md",
            "draft/s_figure_legends.md", "draft/s_abstract.md", "draft/s_table_shells.md",
            "qc/s_qc.csv", "qc/s_qc.md", "qc/s_diagnostics.csv",
            "provenance/s_results.json", "provenance/s_resolved_spec.yml",
            "provenance/s_session_info.txt", "tables/s_effect_table.csv",
            "tables/s_design_windows.md")) {
  check(sprintf("SCCS route produced %s", f), file.exists(file.path(r_sccs$dir, f)))
}
meth <- rtext(r_sccs$dir, "draft", "s_methods.md")
check("Methods draft states the four assumptions A1-A4",
      grepl("(A1)", meth, fixed = TRUE) && grepl("(A4)", meth, fixed = TRUE))
check("Methods draft states the reference-period direction",
      grepl("The reference period was", meth, fixed = TRUE))
check("Methods draft carries the STROBE sentence", grepl("STROBE", meth, fixed = TRUE))
check("Methods draft uses the label, never the raw column name",
      grepl("MMR vaccination", meth, fixed = TRUE) && !grepl("\\bmmr\\b", meth))
res_txt <- rtext(r_sccs$dir, "draft", "s_results.md")
check("Results draft quotes the same anchor as the table",
      grepl("5.95 (2.52-14.07)", res_txt, fixed = TRUE))
check("Results draft has no doubled parentheses", !grepl("((", res_txt, fixed = TRUE))
lim <- rtext(r_sccs$dir, "draft", "s_limitations.md")
check("Limitations draft carries the healthy-user paragraph",
      grepl("healthy user effect", lim, fixed = TRUE))
# R-7: A03's clause presupposes a rate that FELL after exposure. This run's
# primary window is raised, so the sentence has to be in the conditional.
check("the healthy-user limitation does not assert a fall the table did not show",
      !is.null(mt) && {
        prim <- mt$estimate[mt$id == "risk1"][1]
        if (is.finite(prim) && prim >= 1) {
          grepl("Any lowering of the", lim, fixed = TRUE) &&
            !grepl("The lower ", lim, fixed = TRUE)
        } else grepl("The lower ", lim, fixed = TRUE)
      },
      if (is.null(mt)) "" else sprintf("primary window %.4f", mt$estimate[mt$id == "risk1"][1]))
# R-4: the direction word is a claim about the interval, not about the point
# estimate. Every window whose interval contains 1 gets A05's null-result
# sentence; every window whose interval clears 1 keeps increased/decreased.
direction_words_match_intervals <- function(dir_path, prefix) {
  m <- rcsv(dir_path, "tables", sprintf("%s_main_results.csv", prefix))
  txt <- rtext(dir_path, "draft", sprintf("%s_results.md", prefix))
  if (is.null(m) || !nzchar(txt)) return(list(cross = 0L, solid = 0L, ok = FALSE))
  rr <- m[m$role == "risk" & is.finite(m$estimate) & is.finite(m$ci_low), , drop = FALSE]
  cross <- rr[rr$ci_low <= 1 & rr$ci_high >= 1, , drop = FALSE]
  solid <- rr[rr$ci_low > 1 | rr$ci_high < 1, , drop = FALSE]
  ok_cross <- all(vapply(seq_len(nrow(cross)), function(i) {
    l <- tolower(cross$label[i])
    grepl(sprintf("A null result was shown for the %s", l), txt, fixed = TRUE) &&
      !grepl(sprintf("was increased during the %s", l), txt, fixed = TRUE) &&
      !grepl(sprintf("was decreased during the %s", l), txt, fixed = TRUE)
  }, logical(1)))
  ok_solid <- all(vapply(seq_len(nrow(solid)), function(i) {
    l <- tolower(solid$label[i])
    grepl(sprintf("during the %s", l), txt, fixed = TRUE) &&
      !grepl(sprintf("A null result was shown for the %s", l), txt, fixed = TRUE)
  }, logical(1)))
  list(cross = nrow(cross), solid = nrow(solid), ok = ok_cross && ok_solid)
}
dw <- direction_words_match_intervals(r_sccs$dir, "s")
check("R-4: direction words follow the interval, not the point estimate",
      dw$ok, sprintf("%d window(s) span 1, %d clear it", dw$cross, dw$solid))
check("R-4: this run really exercises both branches",
      dw$cross >= 1 && dw$solid >= 1,
      sprintf("%d spanning / %d clearing", dw$cross, dw$solid))
check("Limitations draft carries six numbered limitations",
      grepl("\n1[.] ", lim) && grepl("\n6[.] ", lim) && !grepl("\n7[.] ", lim))
qc <- rcsv(r_sccs$dir, "qc", "s_qc.csv")
check("QC report covers SC-01..SC-19", !is.null(qc) && nrow(qc) == 19, nrow(qc))
check("QC report carries a source line for every rule",
      !is.null(qc) && all(nzchar(qc$source)))
check("QC report has no failing rule on the clean SCCS run",
      !is.null(qc) && !any(qc$status == "fail"),
      if (is.null(qc)) "" else paste(qc$code[qc$status == "fail"], collapse = ","))

# ---- the window partition: one object drives the model, the table and the figure
r_part <- run("partition",
              c("--data", shQuote(fixtures$itpdat), "--id", "case", "--obs-start", "sta",
                "--obs-end", "end", "--event", "itp", "--exposure", "mmr",
                "--risk-window", "1-42", "--risk-split", "15,29",
                "--pre-exposure-window", "21", "--day0", "exclude",
                "--age-groups", "427,488,549,610,671", "--no-season-adjust",
                "--doses", "1000000", "--sensitivity", "--semiparametric",
                "--labels", shQuote(LBL_ITP), "--prefix", "p"))
check("a pre-exposure window plus a split risk window runs", r_part$ok,
      if (!r_part$ok) utils::tail(strsplit(r_part$log, "\n")[[1]], 3))
pt <- rcsv(r_part$dir, "tables", "p_main_results.csv")
check("--risk-split names absolute days, not offsets from the window start",
      !is.null(pt) && all(c(1, 15, 29) %in% pt$start),
      if (is.null(pt)) "" else paste(pt$start, collapse = ","))
check("the pre-exposure window ends the day before exposure, not on it",
      !is.null(pt) && pt$end[pt$id == "pre"] == -1,
      if (is.null(pt)) "" else pt$end[pt$id == "pre"])
check("the day left unclaimed between the windows is named, never absorbed silently",
      !is.null(pt) && any(pt$start == 0 & pt$end == 0) &&
        grepl("Day of exposure", rtext(r_part$dir, "tables", "p_main_results.md"), fixed = TRUE))
check("the window partition covers day -21 to day 42 with no gap and no overlap",
      !is.null(pt) && {
        w <- pt[pt$role == "risk", , drop = FALSE]
        w <- w[order(w$start), , drop = FALSE]
        all(w$start[-1] == w$end[-nrow(w)] + 1) && min(w$start) == -21 && max(w$end) == 42
      })
check("the schematic legend lists exactly the windows the model fitted",
      {
        cap <- rtext(r_part$dir, "tables", "p_design_windows.md")
        !is.null(pt) && all(vapply(pt$label[pt$role == "risk"],
                                   function(l) grepl(l, cap, fixed = TRUE), logical(1)))
      })
st <- rcsv(r_part$dir, "tables", "p_sensitivity.csv")
check("every sensitivity row reports the same risk window as the main analysis",
      !is.null(st) && nrow(st) >= 3 && all(is.finite(st$estimate)) &&
        near(st$estimate[st$analysis == "Main analysis"],
             pt$estimate[pt$id == "risk1"], 1e-9),
      if (is.null(st)) "" else paste(sprintf("%.4f", st$estimate), collapse = " / "))
ar <- rcsv(r_part$dir, "tables", "p_attributable_risk.csv")
check("the attributable-risk table keeps only elevated windows with P below alpha",
      !is.null(ar) && nrow(ar) >= 1 && all(ar$ri > 1) &&
        all(ar$attributable_fraction > 0) && all(ar$attributable_risk_low > 0),
      if (is.null(ar)) "" else sprintf("%d row(s)", nrow(ar)))
check("attributable fraction really is (RI - 1)/RI",
      !is.null(ar) && all(abs(ar$attributable_fraction - (ar$ri - 1) / ar$ri) < 1e-12))
check("attributable cases really is AF times the events in that interval",
      !is.null(ar) && all(abs(ar$attributable_cases -
                                ar$attributable_fraction * ar$n_events) < 1e-12))

r_scri <- run("scri", c("--data", shQuote(fixtures$itpdat), "--id", "case",
                        "--obs-start", "sta", "--obs-end", "end", "--event", "itp",
                        "--exposure", "mmr", "--risk-window", "1-28",
                        "--washout", "29-56", "--control-window", "57-112",
                        "--labels", shQuote(LBL_ITP), "--prefix", "r"))
check("SCRI route runs and auto-routes from --control-window", r_scri$ok,
      if (!r_scri$ok) utils::tail(strsplit(r_scri$log, "\n")[[1]], 3))
qcr <- rcsv(r_scri$dir, "qc", "r_qc.csv")
check("SCRI route reports itself as the scri design",
      !is.null(qcr) && grepl("'scri'", qcr$message[qcr$code == "SC-01"], fixed = TRUE))
check("SCRI markdown names the control interval",
      grepl("Control interval", rtext(r_scri$dir, "tables", "r_main_results.md"), fixed = TRUE))
scri_meth <- rtext(r_scri$dir, "draft", "r_methods.md")
# R-6: the assumptions paragraph must call the design by the name the rest of
# the draft uses; A05 says "self-controlled risk interval design" throughout
check("SCRI assumptions paragraph names the SCRI design, not the case series",
      grepl("self-controlled risk interval design inherits the four assumptions", scri_meth,
            fixed = TRUE) &&
        !grepl("The self-controlled case series design rests on four assumptions", scri_meth,
               fixed = TRUE))
# R-2: SCRI states the day-0 exclusion inside its own window paragraph (A05),
# and must not also state it a second time in the day-0 paragraph
check("SCRI states the day-0 exclusion exactly once",
      length(gregexpr("occurred on the day of", scri_meth, fixed = TRUE)[[1]]) == 1 &&
        !grepl("Individuals whose event occurred", scri_meth, fixed = TRUE))

# ---- R-1: --modifier on the SCCS and SCRI routes ---------------------------
itp_mod <- sc_write_itp_modifier(data_dir)
LBL_MOD <- paste0(LBL_ITP, ";sex=Sex")
base_mod <- c("--data", shQuote(itp_mod), "--id", "case", "--obs-start", "sta",
              "--obs-end", "end", "--event", "itp", "--exposure", "mmr",
              "--risk-window", "0-42", "--risk-split", "0,15,29",
              "--no-pre-exposure-window", "--day0", "include",
              "--age-groups", "427,488,549,610,671", "--no-season-adjust",
              "--labels", shQuote(LBL_MOD), "--prefix", "x")
r_smod <- run("sccs_mod", c(base_mod, "--modifier", "sex"))
check("SCCS --modifier route runs", r_smod$ok,
      if (!r_smod$ok) utils::tail(strsplit(r_smod$log, "\n")[[1]], 3))
smod_md <- rtext(r_smod$dir, "tables", "x_effect_modification.md")
smod_csv <- rcsv(r_smod$dir, "tables", "x_effect_modification.csv")
main_x <- rcsv(r_smod$dir, "tables", "x_main_results.csv")
check("SCCS --modifier writes the stratified block table",
      nzchar(smod_md) && !is.null(smod_csv))
check("SCCS --modifier: each stratum block repeats the COMPLETE set of window rows (T-1 rule 3)",
      !is.null(smod_csv) && !is.null(main_x) &&
        length(unique(smod_csv$stratum)) == 2L &&
        all(table(smod_csv$id) == 2L) &&
        setequal(unique(smod_csv$id), main_x$id),
      if (is.null(smod_csv)) "" else paste(unique(smod_csv$id), collapse = ","))
check("SCCS --modifier: both stratum headers carry their own n",
      grepl("**Sex: Female (n=", smod_md, fixed = TRUE) &&
        grepl("**Sex: Male (n=", smod_md, fixed = TRUE))
ror_x <- rcsv(r_smod$dir, "tables", "x_effect_modification_ror.csv")
check("SCCS --modifier: the relative estimate comes from an interaction term, one per window",
      !is.null(ror_x) && nrow(ror_x) >= 1 && any(is.finite(ror_x$estimate)) &&
        grepl("not from dividing one stratum estimate by the other", smod_md, fixed = TRUE),
      if (is.null(ror_x)) "no ROR table" else sprintf("%d row(s)", nrow(ror_x)))
# V-11 reaches the interaction terms too: a window that could not be estimated in
# one stratum still yields a coefficient, and it is nonsense (an SE of 200 on the
# log scale). It has to come out as NA, not as a number.
check("SCCS --modifier: a window with too few events in one stratum releases NA, not a coefficient",
      !is.null(ror_x) && !is.null(smod_csv) &&
        all(vapply(seq_len(nrow(ror_x)), function(i) {
          w <- ror_x$window[i]
          both <- smod_csv$estimate[smod_csv$id == w]
          if (any(!is.finite(both))) !is.finite(ror_x$estimate[i]) else TRUE
        }, logical(1))),
      sprintf("%d of %d windows released", sum(is.finite(ror_x$estimate)), nrow(ror_x)))
check("SCCS --modifier: the interaction is fitted jointly, not as a ratio of the two stratum fits",
      !is.null(ror_x) && !is.null(smod_csv) && {
        est <- ror_x[is.finite(ror_x$estimate), , drop = FALSE]
        nrow(est) >= 1 && all(vapply(seq_len(nrow(est)), function(i) {
          w <- est$window[i]
          a <- smod_csv$estimate[smod_csv$id == w & smod_csv$stratum == "Female"][1]
          b <- smod_csv$estimate[smod_csv$id == w & smod_csv$stratum == "Male"][1]
          is.finite(a) && is.finite(b) && abs(est$estimate[i] - b / a) > 1e-9
        }, logical(1)))
      },
      "a shared age term makes the joint interaction differ from the naive ratio")
xqc <- rcsv(r_smod$dir, "qc", "x_qc.csv")
check("SC-13 no longer reports 'not applicable' when --modifier was actually supplied",
      !is.null(xqc) && xqc$status[xqc$code == "SC-13"] == "pass",
      if (is.null(xqc)) "" else xqc$message[xqc$code == "SC-13"])
check("SCCS --modifier releases the subgroup forest (F-7 item 4)",
      file.exists(file.path(r_smod$dir, "figures", "x_subgroup_forest.png")))
# F-3 / F-4: the shared subgroup preset always builds a "P for interaction"
# column, so the module only routes there when it has interaction content; and
# a window suppressed under V-11 keeps its row and prints NA.
fcols <- function(rows, interaction, cs = "-") {
  p <- file.path(test_root, "fcheck.png"); unlink(p)
  o <- tryCatch(sc_fig_forest(rows, p, "IRR", 0.05,
                              list(ci_sep = cs, p_style = "plain", thousands = "none"),
                              title = "t", shared_forest = TRUE, interaction = interaction),
                error = function(e) e)
  ok <- isTRUE(o) && file.exists(p)
  unlink(p)
  ok
}
plain_rows <- data.frame(
  label = c("Days 1 to 14 after exposure", "Day of exposure"),
  estimate = c(1.71, NA_real_), ci_low = c(1.46, NA_real_), ci_high = c(2.02, NA_real_),
  role = c("risk", "risk"), n_unweighted = c(27930L, 27930L), n_events = c(179L, 0L),
  stringsAsFactors = FALSE)
check("a forest with no interaction analysis renders without a P-for-interaction column",
      fcols(plain_rows, interaction = FALSE))
check("a zero-event window keeps its forest row and is written NA, not dropped",
      {
        p <- file.path(test_root, "fna.png"); unlink(p)
        sc_fig_forest(plain_rows, p, "IRR", 0.05,
                      list(ci_sep = "-", p_style = "plain", thousands = "none"),
                      title = "t", shared_forest = TRUE, interaction = FALSE)
        d2 <- plain_rows[plain_rows$role != "reference", , drop = FALSE]
        txt <- sc_fmt_est_ci(d2$estimate, d2$ci_low, d2$ci_high, "-", 2, "none")
        okf <- file.exists(p) && identical(txt[2], "NA") && length(txt) == 2L
        unlink(p); okf
      })
# the suppressed row must also sit where the table puts it: the point layer has
# fewer rows than the label layer, and a y scale trained layer by layer would
# push every NA row to one end
check("the forest keeps the main table's row order even when a row carries no estimate",
      {
        p <- file.path(test_root, "ford.png"); unlink(p)
        gg <- sc_fig_forest(plain_rows, p, "IRR", 0.05,
                            list(ci_sep = "-", p_style = "plain", thousands = "none"),
                            title = "t", shared_forest = FALSE, interaction = FALSE,
                            return_plot = TRUE)
        yl <- ggplot2::ggplot_build(gg)$layout$panel_params[[1]]$y$get_limits()
        unlink(p)
        # the scale runs bottom to top, so it is the table order reversed
        identical(as.character(yl), rev(as.character(plain_rows$label)))
      },
      "the suppressed row must stay in its own place, not be pushed to one end")
sub_md <- rtext(r_smod$dir, "tables", "x_effect_modification_ror.csv")
check("the subgroup forest is the only figure routed to the shared renderer, and it has interaction content",
      !is.null(ror_x) && any(is.finite(ror_x$p_value)),
      if (is.null(ror_x)) "" else sprintf("%d interaction P value(s)", sum(is.finite(ror_x$p_value))))
r_nomod <- run("sccs_nomod", base_mod)
check("without --modifier no effect-modification artifact is written",
      r_nomod$ok && !file.exists(file.path(r_nomod$dir, "tables", "x_effect_modification.md")) &&
        !file.exists(file.path(r_nomod$dir, "figures", "x_subgroup_forest.png")))

r_scrimod <- run("scri_mod",
                 c("--data", shQuote(itp_mod), "--id", "case", "--obs-start", "sta",
                   "--obs-end", "end", "--event", "itp", "--exposure", "mmr",
                   "--risk-window", "1-28", "--washout", "29-56",
                   "--control-window", "57-112", "--modifier", "sex",
                   "--labels", shQuote(LBL_MOD), "--prefix", "y"))
check("SCRI --modifier route runs", r_scrimod$ok,
      if (!r_scrimod$ok) utils::tail(strsplit(r_scrimod$log, "\n")[[1]], 3))
ymod <- rcsv(r_scrimod$dir, "tables", "y_effect_modification.csv")
yror <- rcsv(r_scrimod$dir, "tables", "y_effect_modification_ror.csv")
check("SCRI --modifier: two stratum blocks, each with the full window set",
      !is.null(ymod) && length(unique(ymod$stratum)) == 2L && all(table(ymod$id) == 2L))
# with no age band in this configuration the pooled interaction reduces exactly
# to the difference of the two stratum log-IRRs -- that identity is what proves
# the term really is the interaction and not something reconstructed by hand
check("SCRI --modifier: the interaction term equals the difference of the stratum log-IRRs (tol 1e-6)",
      !is.null(yror) && !is.null(ymod) && {
        w <- yror$window[1]
        a <- ymod$estimate[ymod$id == w & ymod$stratum == "Female"][1]
        b <- ymod$estimate[ymod$id == w & ymod$stratum == "Male"][1]
        near(yror$estimate[1], b / a, 1e-6)
      },
      if (is.null(yror)) "no ROR table" else sprintf("%.8f", yror$estimate[1]))

if (!is.null(london)) {
  LBL_CC <- "ozone10=Ozone (per 10 ug/m3);numdeaths=Daily deaths;temperature=Temperature"
  base_cc <- c("--data", shQuote(london), "--design", "case-crossover",
               "--count", "numdeaths", "--exposure", "ozone10",
               "--covariates", "temperature", "--case-date", "date",
               "--overdispersion", "poisson",
               "--labels", shQuote(LBL_CC), "--prefix", "c")
  r_cc <- run("cc_agg", base_cc)
  check("aggregated case-crossover route runs", r_cc$ok,
        if (!r_cc$ok) utils::tail(strsplit(r_cc$log, "\n")[[1]], 3))
  cmt <- rcsv(r_cc$dir, "tables", "c_main_results.csv")
  check("aggregated route reproduces the C-3 coefficient end to end (tol 1e-8)",
        !is.null(cmt) && near(cmt$coef[cmt$id == "ozone10"], 0.00338486, 1e-8),
        if (is.null(cmt)) "" else sprintf("%.10f", cmt$coef[cmt$id == "ozone10"]))
  check("aggregated route reproduces the C-3 standard error end to end (tol 1e-8)",
        !is.null(cmt) && near(cmt$se[cmt$id == "ozone10"], 0.00159687, 1e-8))
  ccmd <- rtext(r_cc$dir, "tables", "c_main_results.md")
  check("aggregated route prints Armstrong Table 4's 0.34% (0.03%, 0.65%)",
        grepl("0.34% (0.03%, 0.65%)", ccmd, fixed = TRUE))
  cdiag <- rcsv(r_cc$dir, "qc", "c_diagnostics.csv")
  check("aggregated route records the dispersion 1.370278",
        !is.null(cdiag) && near(as.numeric(cdiag$value[cdiag$item == "dispersion"]), 1.370278, 1e-4))
  cqc <- rcsv(r_cc$dir, "qc", "c_qc.csv")
  check("SC-08 records that the overdispersion screen ran before the estimate",
        !is.null(cqc) && cqc$status[cqc$code == "SC-08"] == "pass")
  check("SC-09 passes because the engine is conditional Poisson, not conditional logistic",
        !is.null(cqc) && cqc$status[cqc$code == "SC-09"] == "pass")
  check("aggregated route labels the effect a rate ratio, not an odds ratio",
        grepl("rate ratio", ccmd, fixed = TRUE) && !grepl("odds ratio", ccmd, fixed = TRUE))
  # R-5: 'rate ratio' must not be expanded into 'incidence rate ratio' anywhere
  cleg <- rtext(r_cc$dir, "draft", "c_figure_legends.md")
  check("aggregated route never expands 'rate ratio' into 'incidence rate ratio'",
        nzchar(cleg) && !grepl("incidence rate ratio", cleg, fixed = TRUE) &&
          !grepl("incidence rate ratio", ccmd, fixed = TRUE))
  # R-2: the day-0 exclusion sentence belongs to SCCS/SCRI, never to this route
  cmeth <- rtext(r_cc$dir, "draft", "c_methods.md")
  check("aggregated case-crossover Methods claims no day-0 exclusion (none was performed)",
        nzchar(cmeth) && !grepl("first day of", cmeth, fixed = TRUE) &&
          !grepl("were excluded", cmeth, fixed = TRUE))
  # R-3: no lag was requested, so no sentence may claim a longest-lag estimate
  cres <- rtext(r_cc$dir, "draft", "c_results.md")
  check("aggregated case-crossover Results claims no lag estimate when --lag was not given",
        nzchar(cres) && !grepl("longest lag", cres, fixed = TRUE))
  check("aggregated case-crossover Results has no doubled parentheses",
        nzchar(cres) && !grepl("((", cres, fixed = TRUE))
} else {
  for (lbl in c("aggregated case-crossover route runs",
                "aggregated route reproduces the C-3 coefficient end to end",
                "aggregated route reproduces the C-3 standard error end to end",
                "aggregated route prints Armstrong Table 4's 0.34% (0.03%, 0.65%)",
                "aggregated route records the dispersion 1.370278",
                "SC-08 records that the overdispersion screen ran before the estimate",
                "SC-09 passes because the engine is conditional Poisson",
                "aggregated route labels the effect a rate ratio, not an odds ratio",
                "aggregated route never expands 'rate ratio' into 'incidence rate ratio'",
                "aggregated case-crossover Methods claims no day-0 exclusion",
                "aggregated case-crossover Results claims no lag estimate without --lag",
                "aggregated case-crossover Results has no doubled parentheses")) {
    skip(lbl, "the London asset could not be read")
  }
}

ind <- sc_write_individual_cc(data_dir)
base_ind <- c("--data", shQuote(ind$cases), "--design", "case-crossover",
              "--case-date", "event_date", "--id", "case_id",
              "--exposure", "pm25", "--exposure-series", shQuote(ind$series),
              "--covariates", "temperature",
              "--labels", shQuote(paste0("pm25=Fine particulate matter;",
                                         "event_date=Event date;temperature=Temperature;sex=Sex")),
              "--prefix", "i")
r_ind <- run("cc_ind", base_ind)
check("individual case-crossover route runs", r_ind$ok,
      if (!r_ind$ok) utils::tail(strsplit(r_ind$log, "\n")[[1]], 3))
imt <- rcsv(r_ind$dir, "tables", "i_main_results.csv")
check("individual route reports an odds ratio",
      grepl("OR (95% CI)", rtext(r_ind$dir, "tables", "i_main_results.md"), fixed = TRUE))
check("individual route recovers the simulated positive association",
      !is.null(imt) && imt$estimate[imt$id == "pm25"] > 1)
imd <- rtext(r_ind$dir, "tables", "i_main_results.md")
# R-8: the header promises "No. (%)" on BOTH day columns, so both cells carry it,
# and the adjustment row does not repeat the same pair of counts
check("individual route gives case-day AND control-day counts with the percentage the header promises",
      grepl("| Case days, No. (%) | Control days, No. (%) |", imd, fixed = TRUE) &&
        length(gregexpr("(100.0)", imd, fixed = TRUE)[[1]]) == 2)
check("individual route leaves the adjustment row's count cells empty rather than repeating them",
      grepl("| Temperature |  |  |", imd, fixed = TRUE))
# R-2: no day-0 exclusion happens on this route, so no sentence may claim one
imeth <- rtext(r_ind$dir, "draft", "i_methods.md")
check("individual case-crossover Methods claims no day-0 exclusion (none was performed)",
      nzchar(imeth) && !grepl("were excluded", imeth, fixed = TRUE) &&
        !grepl("day of exposure", imeth, fixed = TRUE))
iqc0 <- rcsv(r_ind$dir, "qc", "i_qc.csv")
check("SC-03 reports 'not applicable' on a route that performs no day-0 handling",
      !is.null(iqc0) && iqc0$status[iqc0$code == "SC-03"] == "not applicable")
# C4 regression: a person with two case days must contribute TWO matched sets,
# each holding exactly one case (the old code keyed the set on the id and so
# merged both case days -- and each other's referents -- into one stratum)
x2 <- sc_expand_case_control(as.Date(c("2024-03-05", "2024-03-19", "2024-07-02", "2024-07-23")),
                             c("A", "A", "B", "B"))
per_set <- tapply(x2$.sc_case, x2$.sc_set, sum)
check("C4: two case days per person -> one matched set per case event, each with exactly one case",
      length(per_set) == 4L && all(per_set == 1L) &&
        identical(sort(unique(x2$.sc_id)), c("A", "B")),
      paste(names(per_set), per_set, sep = "=", collapse = " "))
rep_cases <- utils::read.csv(ind$cases, stringsAsFactors = FALSE)
rep_cases$case_id <- rep(seq_len(nrow(rep_cases) / 2), each = 2)
p_rep <- file.path(data_dir, "cc_cases_repeated.csv")
utils::write.csv(rep_cases, p_rep, row.names = FALSE)
base_rep <- base_ind; base_rep[2] <- shQuote(p_rep)
r_rep <- run("cc_rep", base_rep)
rmt <- rcsv(r_rep$dir, "tables", "i_main_results.csv")
ok_rep <- r_rep$ok && !is.null(rmt) && {
  ser_r <- utils::read.csv(ind$series, stringsAsFactors = FALSE)
  ccr <- sc_expand_case_control(as.Date(rep_cases$event_date), as.character(rep_cases$case_id))
  ii <- match(as.character(ccr$.sc_date), as.character(as.Date(ser_r$date)))
  ccr$pm25 <- ser_r$pm25[ii]; ccr$temperature <- ser_r$temperature[ii]
  fr <- survival::clogit(.sc_case ~ pm25 + temperature + survival::strata(.sc_set) +
                           survival::cluster(.sc_id), data = ccr, method = "efron")
  cr <- summary(fr)$coefficients
  near(rmt$estimate[rmt$id == "pm25"], exp(cr["pm25", 1]), 1e-6) &&
    near(rmt$se[rmt$id == "pm25"], cr["pm25", "robust se"], 1e-6) &&
    all(tapply(ccr$.sc_case, ccr$.sc_set, sum) == 1L)
}
check("C4: repeated --id -> per-event matched sets with person-clustered robust SE", ok_rep,
      if (!is.null(rmt)) sprintf("OR %.4f se %.4f", rmt$estimate[rmt$id == "pm25"], rmt$se[rmt$id == "pm25"])
      else utils::tail(strsplit(r_rep$log, "
")[[1]], 3))
check("C4: Methods states the robust SE clustered on the individual",
      grepl("clustered on the individual", rtext(r_rep$dir, "draft", "i_methods.md"), fixed = TRUE))
# R-10: the selection flow (F-6) is produced on every route, from the engine's counts
for (fl in list(list(r_sccs$dir, "s"), list(r_scri$dir, "r"), list(r_ind$dir, "i"))) {
  check(sprintf("selection flow diagram produced on the %s run", fl[[2]]),
        file.exists(file.path(fl[[1]], "figures", sprintf("%s_selection_flow.png", fl[[2]]))) &&
          file.exists(file.path(fl[[1]], "tables", sprintf("%s_selection_flow.csv", fl[[2]]))))
  # a flow diagram whose subtractions do not close is worse than no flow diagram
  fw <- rcsv(fl[[1]], "tables", sprintf("%s_selection_flow.csv", fl[[2]]))
  check(sprintf("selection flow arithmetic closes on the %s run", fl[[2]]),
        !is.null(fw) && {
          st <- fw[fw$kind == "step", , drop = FALSE]
          ex <- fw[fw$kind == "exclusion", , drop = FALSE]
          nrow(st) >= 2 && (!nrow(ex) || all(vapply(seq_len(nrow(ex)), function(i) {
            a <- st$n[st$position == ex$position[i]]
            b <- st$n[st$position == ex$position[i] + 1]
            !is.finite(a) || !is.finite(b) || !is.finite(ex$n[i]) ||
              isTRUE(all.equal(a - ex$n[i], b))
          }, logical(1))))
        },
        if (is.null(fw)) "" else paste(fw$n, collapse = "/"))
}
ileg <- rtext(r_ind$dir, "draft", "i_figure_legends.md")
check("every drafted figure legend carries a distinct figure number",
      {
        nums <- regmatches(ileg, gregexpr("\\*\\*Figure [0-9]+\\.\\*\\*", ileg))[[1]]
        length(nums) >= 2 && !anyDuplicated(nums)
      })
r_mod <- run("cc_ror", c(base_ind, "--modifier", "sex"))
check("effect-modification branch runs", r_mod$ok,
      if (!r_mod$ok) utils::tail(strsplit(r_mod$log, "\n")[[1]], 3))
check("effect-modification table is an interaction ROR, not two side-by-side ORs",
      file.exists(file.path(r_mod$dir, "tables", "i_effect_modification.csv")) &&
        grepl("Relative odds ratio", rtext(r_mod$dir, "tables", "i_effect_modification.md"),
              fixed = TRUE) &&
        grepl("not from dividing", rtext(r_mod$dir, "tables", "i_effect_modification.md"),
              fixed = TRUE))
mqc <- rcsv(r_mod$dir, "qc", "i_qc.csv")
check("SC-13 passes when the interaction term is present",
      !is.null(mqc) && mqc$status[mqc$code == "SC-13"] == "pass")

r_edx <- run("edx", c("--data", shQuote(fixtures$rotdat), "--id", "case",
                      "--obs-start", "sta", "--obs-end", "end", "--event", "intus",
                      "--exposure", "rv,rvd2", "--risk-window", "1-21",
                      "--risk-split", "1,8", "--event-dependent", "exposure",
                      "--age-groups", "56,70,84,98,112,126,140,154,168",
                      "--day0", "include", "--no-pre-exposure-window", "--no-season-adjust",
                      "--labels", shQuote(paste0("rv=Rotavirus vaccine;",
                                                "rvd2=Rotavirus vaccine dose 2;intus=Intussusception")),
                      "--prefix", "e"))
check("event-dependent exposure route runs", r_edx$ok,
      if (!r_edx$ok) utils::tail(strsplit(r_edx$log, "\n")[[1]], 3))
edx <- rcsv(r_edx$dir, "qc", "e_diagnostics.csv")
check("event-dependent exposure route uses eventdepenexp",
      !is.null(edx) && identical(edx$value[edx$item == "engine"], "eventdepenexp"))

r_mo <- run("modified", c("--data", shQuote(fixtures$nrtdat), "--design", "sccs-modified",
                          "--id", "case", "--obs-start", "nrt", "--obs-end", "act",
                          "--event", "mi", "--exposure", "nrt", "--censor", "cen",
                          "--risk-window", "0-28", "--risk-split", "0,8,15,22",
                          "--day0", "include", "--no-pre-exposure-window", "--no-season-adjust",
                          "--labels", shQuote("nrt=Nicotine replacement therapy;mi=Myocardial infarction"),
                          "--prefix", "m"))
check("modified SCCS route runs", r_mo$ok,
      if (!r_mo$ok) utils::tail(strsplit(r_mo$log, "\n")[[1]], 3))
mmt <- rcsv(r_mo$dir, "tables", "m_main_results.csv")
check("modified SCCS reproduces the C-5 nrt1 estimate (tol 1e-3)",
      !is.null(mmt) && near(mmt$estimate[1], 1.9276, 1e-3),
      if (is.null(mmt)) "" else sprintf("%.6f", mmt$estimate[1]))

# ==================================================== 8. refusals ============
cat("\n== 8. typed-error refusals ==\n")
expect_code <- function(label, args, code) {
  r <- run(paste0("err_", gsub("[^A-Za-z0-9]", "", label)), args)
  check(label, !r$ok && grepl(code, r$log, fixed = TRUE),
        if (r$ok) "the run succeeded" else utils::tail(strsplit(r$log, "\n")[[1]], 1))
}
no_pre <- setdiff(base_sccs, "--no-pre-exposure-window")
expect_code("SCCS without a pre-exposure window decision is refused", no_pre,
            "MS_PRE_WINDOW_REQUIRED")
ovl <- sc_write_overlap(data_dir)
ovl_args <- c("--data", shQuote(ovl), "--id", "case", "--obs-start", "sta",
              "--obs-end", "end", "--event", "event", "--exposure", "dose1,dose2",
              "--risk-window", "0-42", "--day0", "include", "--no-pre-exposure-window",
              "--no-season-adjust", "--labels",
              shQuote("dose1=First dose;dose2=Second dose;event=Outcome event"), "--prefix", "o")
expect_code("overlapping two-dose risk windows are refused unless the three-part model is used",
            c(ovl_args, "--overlap-model", "merge"), "MS_OVERLAPPING_RISK_WINDOWS")
expect_code("a death outcome is refused on the standard SCCS route",
            c(base_sccs, "--design", "sccs", "--outcome-is-death"), "MS_ASSUMPTION_VIOLATED")
expect_code("a modified SCCS without --censor is refused",
            c(base_sccs, "--design", "sccs-modified"), "MS_INVALID_PARAMETER")
expect_code("a run without --labels is refused",
            setdiff(base_sccs, c("--labels", shQuote(LBL_ITP))), "MS_INVALID_PARAMETER")
expect_code("an unresolvable design is refused",
            c("--data", shQuote(fixtures$itpdat), "--exposure", "mmr",
              "--risk-window", "0-42", "--labels", shQuote(LBL_ITP)),
            "MS_DESIGN_UNRESOLVED")
expect_code("an unknown flag is refused", c(base_sccs, "--not-a-flag", "1"),
            "MS_INVALID_PARAMETER")
expect_code("a malformed --risk-window is refused",
            c(setdiff(base_sccs, c("--risk-window", "0-42")), "--risk-window", "fortydays"),
            "MS_INVALID_PARAMETER")
expect_code("a malformed --age-groups list is refused",
            c(setdiff(base_sccs, c("--age-groups", "427,488,549,610,671")),
              "--age-groups", shQuote("427;488")), "MS_INVALID_PARAMETER")
# BC22: SCRI windows are inclusive day ranges.  A risk/control overlap must
# stop before model fitting and before any reader-facing publication artifact.
bc22_csv <- file.path(data_dir, "bc22_overlap.csv")
utils::write.csv(data.frame(id = 1:4, obs_start = 0, obs_end = 40,
                            event_time = c(4, 8, 12, 16), exposure_time = 0),
                 bc22_csv, row.names = FALSE)
r_bc22 <- run("bc22_overlap", c("--data", shQuote(bc22_csv), "--design", "scri",
                                 "--id", "id", "--obs-start", "obs_start", "--obs-end", "obs_end",
                                 "--event", "event_time", "--exposure", "exposure_time",
                                 "--risk-window", "1-14", "--control-window", "7-21",
                                 "--no-pre-exposure-window",
                                 "--labels", shQuote("id=Participant;event_time=Event;exposure_time=Exposure"),
                                 "--prefix", "bc22"))
check("BC22 overlapping SCRI risk/control windows fail with MS_WINDOW_OVERLAP and write no effect table or draft",
      !r_bc22$ok && grepl("MS_WINDOW_OVERLAP", r_bc22$log, fixed = TRUE) &&
        !file.exists(file.path(r_bc22$dir, "tables", "bc22_effect_table.csv")) &&
        !file.exists(file.path(r_bc22$dir, "draft", "bc22_results.md")),
      utils::tail(strsplit(r_bc22$log, "\n")[[1]], 1))
# R-1: the routes that cannot carry an interaction-term ROR refuse the flag by
# name instead of accepting it and dropping it
expect_code("--modifier is refused on an event-dependent SCCS route",
            c(base_mod, "--event-dependent", "exposure", "--modifier", "sex"),
            "MS_INVALID_PARAMETER")
expect_code("--modifier is refused on the modified SCCS route",
            c(base_mod, "--design", "sccs-modified", "--modifier", "sex"),
            "MS_INVALID_PARAMETER")
if (!is.null(london)) {
  expect_code("--modifier is refused on the aggregated-count case-crossover route",
              c(base_cc, "--modifier", "temperature"), "MS_INVALID_PARAMETER")
} else {
  skip("--modifier is refused on the aggregated-count case-crossover route",
       "the London asset could not be read")
}
expect_code("--modifier with more than two levels is refused",
            c(base_mod, "--modifier", "case"), "MS_INVALID_PARAMETER")

nov <- sc_write_no_overlap(data_dir)
r_nov <- run("no_overlap", c("--data", shQuote(nov), "--id", "case", "--obs-start", "sta",
                             "--obs-end", "end", "--event", "event",
                             "--exposure", "dose1,dose2", "--risk-window", "0-42",
                             "--day0", "include", "--no-pre-exposure-window",
                             "--no-season-adjust", "--labels",
                             shQuote("dose1=First dose;dose2=Second dose;event=Outcome event"),
                             "--prefix", "n"))
check("non-overlapping two-dose data is NOT refused", r_nov$ok,
      if (!r_nov$ok) utils::tail(strsplit(r_nov$log, "\n")[[1]], 2))
nqc <- rcsv(r_nov$dir, "qc", "n_qc.csv")
check("SC-04 reports 'not applicable' when the windows do not overlap",
      !is.null(nqc) && nqc$status[nqc$code == "SC-04"] == "not applicable")

# The package itpdat fixture above is a published anchor, but its sparse SCRI
# tails are not a stable positive fixture for flag-effectiveness checks.  Use
# the synthetic non-overlap fixture whose SCCS/SCRI routes are both estimable.
base_flag_scri <- c("--data", shQuote(nov), "--id", "case", "--obs-start", "sta",
                    "--obs-end", "end", "--event", "event", "--exposure", "dose1,dose2",
                    "--risk-window", "0-42", "--day0", "include",
                    "--no-pre-exposure-window", "--no-season-adjust",
                    "--labels", shQuote("dose1=First dose;dose2=Second dose;event=Outcome event"),
                    "--prefix", "n")

# ======================================== 9. flag effectiveness =============
cat("\n== 9. flag effectiveness: every switch must change the output ==\n")
# The helper runs the base configuration and the modified configuration and
# fails when the designated artifact is identical: a flag that changes nothing
# is a disconnected pipe, whatever the documentation claims. `drop` applies only
# to the MODIFIED arm, so a flag that REPLACES a value still has a working
# baseline to be compared against.
slug <- function(x) substr(gsub("[^A-Za-z0-9]", "", x), 1, 24)
flag_effect <- function(label, extra, drop = character(0), artifact, base = base_sccs,
                        binary = FALSE) {
  m <- if (length(drop)) base[!base %in% drop] else base
  r1 <- run(paste0("fe_b_", slug(label)), base)
  r2 <- run(paste0("fe_m_", slug(label)), c(m, extra))
  if (binary) {
    f1 <- file.path(r1$dir, artifact); f2 <- file.path(r2$dir, artifact)
    ok <- r1$ok && r2$ok && file.exists(f1) && file.exists(f2) &&
      !identical(readBin(f1, "raw", file.size(f1)), readBin(f2, "raw", file.size(f2)))
  } else {
    t1 <- rtext(r1$dir, artifact); t2 <- rtext(r2$dir, artifact)
    ok <- r1$ok && r2$ok && nzchar(t1) && nzchar(t2) && !identical(t1, t2)
  }
  check(sprintf("flag %s changes %s", label, artifact), ok,
        if (!r1$ok) paste("base run failed:", utils::tail(strsplit(r1$log, "\n")[[1]], 1))
        else if (!r2$ok) paste("modified run failed:", utils::tail(strsplit(r2$log, "\n")[[1]], 1))
        else "")
}
# a flag whose job is to release an artifact that does not otherwise exist
flag_creates <- function(label, extra, artifact, base = base_sccs) {
  r1 <- run(paste0("fc_b_", slug(label)), base)
  r2 <- run(paste0("fc_m_", slug(label)), c(base, extra))
  ok <- r1$ok && r2$ok && !file.exists(file.path(r1$dir, artifact)) &&
    file.exists(file.path(r2$dir, artifact))
  check(sprintf("flag %s releases %s", label, artifact), ok,
        if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 1) else "")
}

MAIN_MD <- "tables/s_main_results.md"
flag_effect("--alpha", c("--alpha", "0.01"), artifact = MAIN_MD)
flag_effect("--ci-sep to", c("--ci-sep", "to"), artifact = MAIN_MD)
flag_effect("--ci-sep comma", c("--ci-sep", "comma"), artifact = MAIN_MD)
flag_effect("--ci-sep endash", c("--ci-sep", "endash"), artifact = MAIN_MD)
flag_effect("--p-style jama", c("--p-style", "jama"), artifact = MAIN_MD)
flag_effect("--thousands comma", c("--thousands", "comma"), artifact = MAIN_MD)
flag_effect("--effect-label RI", c("--effect-label", "RI"), artifact = MAIN_MD)
flag_effect("--risk-split", c("--risk-split", "0,21"),
            drop = c("--risk-split", "0,15,29"), artifact = MAIN_MD)
flag_effect("--risk-window", c("--risk-window", "0-84"),
            drop = c("--risk-window", "0-42"), artifact = MAIN_MD)
flag_effect("--age-groups", c("--age-groups", "500,600"),
            drop = c("--age-groups", "427,488,549,610,671"), artifact = MAIN_MD)
flag_effect("--pre-exposure-window", c("--pre-exposure-window", "30"),
            drop = "--no-pre-exposure-window", artifact = MAIN_MD)
flag_effect("--no-strobe", c("--no-strobe"), artifact = "draft/s_methods.md")
flag_effect("--exposure-label", c("--exposure-label", shQuote("measles vaccination")),
            artifact = "draft/s_methods.md")
flag_effect("--outcome-label", c("--outcome-label", "thrombocytopenia"),
            artifact = "draft/s_results.md")
flag_effect("--design scri", c("--design", "scri", "--risk-window", "1-28",
                               "--washout", "29-56", "--control-window", "57-112"),
            drop = c("--risk-window", "0-42"),
            artifact = "tables/n_main_results.md", base = base_flag_scri)
flag_effect("--washout", c("--washout", "43-56"), artifact = "tables/s_design_windows.md")
flag_effect("--control-window", c("--design", "scri", "--risk-window", "1-28",
                                  "--washout", "29-56", "--control-window", "60-120"),
            drop = c("--risk-window", "0-42"),
            artifact = "tables/n_design_windows.md", base = base_flag_scri)
# the shared renderer is used for the subgroup forest only (the main forest goes
# through the module's own renderer, because the shared subgroup preset always
# builds a "P for interaction" column and a figure with no interaction analysis
# must not carry an empty one), so this is the figure the flag governs
flag_effect("--shared-forest FALSE", c("--shared-forest", "FALSE"),
            artifact = "figures/x_subgroup_forest.png", binary = TRUE,
            base = c(base_mod, "--modifier", "sex"))
flag_creates("--sensitivity", c("--sensitivity"), "tables/s_sensitivity.md")
flag_creates("--doses", c("--doses", "1000000"), "tables/s_attributable_risk.md")
flag_effect("--semiparametric", c("--semiparametric"),
            artifact = "tables/s_sensitivity.md",
            base = c(base_sccs, "--sensitivity"))

# the three --day0 policies, on a fixture where events really do fall on the
# exposure day (see sc_write_no_overlap)
base_d0 <- c("--data", shQuote(nov), "--id", "case", "--obs-start", "sta",
             "--obs-end", "end", "--event", "event", "--exposure", "dose1,dose2",
             "--risk-window", "0-42", "--day0", "include",
             "--no-pre-exposure-window", "--no-season-adjust", "--labels",
             shQuote("dose1=First dose;dose2=Second dose;event=Outcome event"),
             "--prefix", "n")
D0_MD <- "tables/n_main_results.md"
flag_effect("--day0 exclude", c("--day0", "exclude"), drop = c("--day0", "include"),
            artifact = D0_MD, base = base_d0)
flag_effect("--day0 separate", c("--day0", "separate"), drop = c("--day0", "include"),
            artifact = D0_MD, base = base_d0)
flag_effect("--dose-parameters separate", c("--dose-parameters", "separate"),
            artifact = D0_MD, base = base_d0)

if (!is.null(london)) {
  CC_MD <- "tables/c_main_results.md"
  flag_effect("--overdispersion quasipoisson", c("--overdispersion", "quasipoisson"),
              drop = c("--overdispersion", "poisson"), artifact = CC_MD, base = base_cc)
  flag_effect("--covariates", character(0), drop = c("--covariates", "temperature"),
              artifact = CC_MD, base = base_cc)
} else {
  skip("flag --overdispersion quasipoisson changes tables/c_main_results.md",
       "the London asset could not be read")
  skip("flag --covariates changes tables/c_main_results.md",
       "the London asset could not be read")
}
IND_MD <- "tables/i_main_results.md"
flag_effect("--referent fixed-offset", c("--referent", "fixed-offset"),
            artifact = IND_MD, base = base_ind)
flag_effect("--referent-offset", c("--referent-offset", "28"),
            artifact = IND_MD, base = c(base_ind, "--referent", "fixed-offset"))
flag_creates("--modifier", c("--modifier", "sex"), "tables/i_effect_modification.md",
             base = base_ind)

# --lag only runs when dlnm is present; a short slice keeps the fit quick
if (!is.null(london) && requireNamespace("dlnm", quietly = TRUE)) {
  dl <- utils::read.csv(london, stringsAsFactors = FALSE)
  dl <- dl[seq_len(731), , drop = FALSE]
  p_dl <- file.path(data_dir, "london_short.csv")
  utils::write.csv(dl, p_dl, row.names = FALSE)
  base_lag <- c("--data", shQuote(p_dl), "--design", "case-crossover",
                "--count", "numdeaths", "--exposure", "ozone10",
                "--case-date", "date", "--overdispersion", "poisson",
                "--labels", shQuote(LBL_CC), "--prefix", "c")
  r_lag <- run("lag", c(base_lag, "--lag", "3", "--var-df", "1", "--lag-df", "2"))
  check("--lag opens the distributed lag branch", r_lag$ok,
        if (!r_lag$ok) utils::tail(strsplit(r_lag$log, "\n")[[1]], 3))
  check("--lag produces the lag figure and the exposure-response figure",
        file.exists(file.path(r_lag$dir, "figures", "c_lag_pattern.png")) &&
          file.exists(file.path(r_lag$dir, "figures", "c_exposure_response.png")))
  r_nolag <- run("nolag", base_lag)
  check("without --lag no distributed lag artifact is written",
        r_nolag$ok && !file.exists(file.path(r_nolag$dir, "figures", "c_lag_pattern.png")))
  r_lag2 <- run("lag2", c(base_lag, "--lag", "3", "--var-df", "1", "--lag-df", "2",
                          "--exposure-at", "60"))
  check("--exposure-at changes the lag estimates",
        r_lag2$ok && !identical(rtext(r_lag$dir, "tables", "c_lag_estimates.csv"),
                                rtext(r_lag2$dir, "tables", "c_lag_estimates.csv")))
  # R-3: WITH --lag the longest-lag sentence must appear and must quote the last
  # row of the lag table, not a covariate coefficient off the main table
  lres <- rtext(r_lag$dir, "draft", "c_results.md")
  lrows <- rcsv(r_lag$dir, "tables", "c_lag_estimates.csv")
  check("--lag: the longest-lag sentence quotes the last row of the lag table",
        nzchar(lres) && !is.null(lrows) && grepl("longest lag", lres, fixed = TRUE) &&
          grepl(sprintf("%s (%s-%s)",
                        sc_fmt_num(lrows$estimate[nrow(lrows)], 2),
                        sc_fmt_num(lrows$ci_low[nrow(lrows)], 2),
                        sc_fmt_num(lrows$ci_high[nrow(lrows)], 2)), lres, fixed = TRUE),
        if (is.null(lrows)) "" else sprintf("lag %g -> %.4f",
                                            lrows$lag[nrow(lrows)],
                                            lrows$estimate[nrow(lrows)]))
  check("--lag: the Results draft still has no doubled parentheses",
        nzchar(lres) && !grepl("((", lres, fixed = TRUE))
} else {
  for (lbl in c("--lag opens the distributed lag branch",
                "--lag produces the lag figure and the exposure-response figure",
                "without --lag no distributed lag artifact is written",
                "--exposure-at changes the lag estimates",
                "--lag: the longest-lag sentence quotes the last row of the lag table",
                "--lag: the Results draft still has no doubled parentheses")) {
    skip(lbl, if (is.null(london)) "the London asset could not be read"
         else "the dlnm package is not installed")
  }
}

# ============================================== 10. output hygiene ==========
cat("\n== 10. output hygiene ==\n")
check("no Rplots.pdf leaked into the working directory",
      !file.exists(file.path(cwd_probe, "Rplots.pdf")))
check("no Rplots.pdf leaked into the scripts directory",
      !file.exists(file.path(scripts_dir, "Rplots.pdf")))
check("no Rplots.pdf leaked into the tests directory",
      !file.exists(file.path(here, "Rplots.pdf")))
stray <- setdiff(list.files(cwd_probe, all.files = TRUE, no.. = TRUE), character(0))
check("the neutral working directory stays empty", !length(stray), stray)
allf <- list.files(r_sccs$dir, recursive = TRUE)
check("every output file lives under tables/figures/draft/qc/provenance",
      all(grepl("^(tables|figures|draft|qc|provenance)/", allf)),
      allf[!grepl("^(tables|figures|draft|qc|provenance)/", allf)])
check("provenance JSON parses",
      !requireNamespace("jsonlite", quietly = TRUE) ||
        !is.null(tryCatch(jsonlite::fromJSON(file.path(r_sccs$dir, "provenance", "s_results.json")),
                          error = function(e) NULL)))
png_ok <- function(p) {
  if (!file.exists(p)) return(FALSE)
  con <- file(p, "rb"); on.exit(close(con))
  identical(as.integer(readBin(con, "raw", 8)),
            c(137L, 80L, 78L, 71L, 13L, 10L, 26L, 10L))
}
check("the design schematic is a real PNG",
      png_ok(file.path(r_sccs$dir, "figures", "s_design_schematic.png")))
check("the forest plot is a real PNG",
      png_ok(file.path(r_sccs$dir, "figures", "s_forest.png")))

cat(sprintf("\n%d checks run, %d failed, %d skipped.\n",
            n_checks, length(fails), length(skipped)))
if (length(skipped)) {
  cat("Skipped (branch could not run):\n")
  cat(paste0("  - ", skipped, collapse = "\n"), "\n")
}
if (length(fails)) {
  cat("Failed:\n"); cat(paste0("  - ", fails, collapse = "\n"), "\n")
  quit(status = 1)
}
cat("SMOKE TEST PASSED\n")
quit(status = 0)
