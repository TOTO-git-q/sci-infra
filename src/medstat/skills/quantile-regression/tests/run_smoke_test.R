#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `quantile-regression` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh temporary
# directory outside the repository, drives the real command-line engine and
# asserts on READER-FACING artifacts (tables, drafted prose, the QC report, the
# effect table). A block of engine-level checks sources the core file directly.
#
# Platform-aware: quantreg, survey and ggplot2 are installed on both R
# platforms of this suite, and the typed MS_MISSING_PACKAGE paths are exercised
# through MEDSTAT_QREG_SIMULATE_MISSING so the assertion is the same everywhere.
#
# ASCII only on purpose.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
SCRIPTS <- normalizePath(file.path(here, "..", "scripts"), winslash = "/", mustWork = TRUE)
SHARED <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), winslash = "/", mustWork = TRUE)
ENGINE <- file.path(SCRIPTS, "run_qreg.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")
START_WD <- getwd()

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  pass <- tryCatch(isTRUE(cond), error = function(e) { cat(sprintf("       (assertion error: %s)
", conditionMessage(e))); FALSE })
  if (pass) { PASS <<- PASS + 1L; cat(sprintf("  ok   %s\n", what)) }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat(sprintf("  FAIL %s\n", what)) }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

WS <- file.path(tempdir(), sprintf("qreg_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

run_engine <- function(args, sim_missing = NULL) {
  if (!is.null(sim_missing)) {
    prev <- Sys.getenv("MEDSTAT_QREG_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_QREG_SIMULATE_MISSING = sim_missing)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_QREG_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_QREG_SIMULATE_MISSING = prev)
    }, add = TRUE)
  }
  old <- setwd(WS); on.exit(setwd(old), add = TRUE)
  out <- suppressWarnings(system2(RSCRIPT, args = c(shQuote(ENGINE), vapply(args, shQuote, character(1))),
                                  stdout = TRUE, stderr = TRUE))
  list(status = as.integer(attr(out, "status") %||% 0L), text = paste(out, collapse = "\n"))
}
slurp <- function(path) if (file.exists(path)) paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n") else ""
has <- function(path, pattern, fixed = TRUE) grepl(pattern, slurp(path), fixed = fixed)
rd <- function(path) utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
no_science <- function(outdir) {
  !any(file.exists(file.path(outdir, "tables", c("t_coef_primary.csv", "t_effect_table.csv")))) &&
    length(list.files(file.path(outdir, "draft"))) == 0
}
pkg_ok <- function(pkg) requireNamespace(pkg, quietly = TRUE)
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
cat(sprintf("packages : quantreg=%s survey=%s ggplot2=%s yaml=%s jsonlite=%s\n", pkg_ok("quantreg"), pkg_ok("survey"),
            pkg_ok("ggplot2"), pkg_ok("yaml"), pkg_ok("jsonlite")))

# ------------------------------------------------------------- fixtures ------
set.seed(20261004); n <- 1500
trt <- rbinom(n, 1, 0.5); age <- round(rnorm(n, 60, 10)); sex <- sample(c("F", "M"), n, TRUE); sev <- round(rnorm(n, 5, 2), 1)
# (a) log-normal outcome, treatment effect that GROWS with the quantile:
#     tau-th quantile effect = exp(1.5 + 0.5 * qnorm(tau)) * (exp(0.3) - 1)
fix_a <- data.frame(los = exp(1.5 + 0.3 * trt + 0.5 * rnorm(n)), treatment = trt, age = age, sex = sex, severity = sev)
utils::write.csv(fix_a, p("het.csv"), row.names = FALSE)
truth <- function(tau) exp(1.5 + 0.5 * qnorm(tau)) * (exp(0.3) - 1)
# (b) homogeneous location shift of 2 for every quantile
fix_b <- data.frame(los = 10 + 2 * trt + rgamma(n, 3, scale = 2), treatment = trt, age = age, sex = sex, severity = sev)
utils::write.csv(fix_b, p("hom.csv"), row.names = FALSE)
# (c) categorical (three-level) exposure and a continuous exposure
dose <- sample(c("low", "mid", "high"), 1200, TRUE)
fix_c <- data.frame(los = exp(1.4 + c(low = 0, mid = 0.15, high = 0.35)[dose] + 0.45 * rnorm(1200)), dose = dose,
                    age = round(rnorm(1200, 60, 10)), crp = round(rexp(1200, 1 / 8), 1))
fix_c$los2 <- exp(1.2 + 0.02 * fix_c$crp + 0.45 * rnorm(1200))
utils::write.csv(fix_c, p("cat.csv"), row.names = FALSE)
# (d) survey fixture: 5 strata x 6 PSUs (PSU ids repeat across strata, nest = TRUE), weights, PSU random effect
fix_d <- fix_a
fix_d$w <- runif(n, 0.5, 3); fix_d$strat <- sample(1:5, n, TRUE); fix_d$psu <- sample(1:6, n, TRUE)
u_psu <- matrix(rnorm(30, 0, 0.2), 5, 6); fix_d$los <- fix_d$los * exp(u_psu[cbind(fix_d$strat, fix_d$psu)])
utils::write.csv(fix_d, p("survey.csv"), row.names = FALSE)
# (e) cluster-level exposure: 60 clusters of 20, strong cluster effect -> the naive SE is far too small
cid <- rep(1:60, each = 20); tr_c <- rep(rbinom(60, 1, 0.5), each = 20); u_c <- rep(rnorm(60, 0, 0.5), each = 20)
fix_e <- data.frame(los = exp(1.5 + 0.2 * tr_c + u_c + 0.5 * rnorm(1200)), treatment = tr_c, age = round(rnorm(1200, 60, 10)), site = cid)
utils::write.csv(fix_e, p("cluster.csv"), row.names = FALSE)
# (f) 35% structural zeros
fix_f <- fix_a; z <- runif(n) < 0.35; fix_f$los[z] <- 0
utils::write.csv(fix_f, p("zeros.csv"), row.names = FALSE)
# (g) small sample, binary outcome, missing data
fix_g <- fix_a[1:120, ]
utils::write.csv(fix_g, p("small.csv"), row.names = FALSE)
fix_h <- fix_a; fix_h$los <- as.integer(fix_a$los > median(fix_a$los))
utils::write.csv(fix_h, p("binary.csv"), row.names = FALSE)
fix_m <- fix_a; fix_m$age[sample(n, 150)] <- NA
utils::write.csv(fix_m, p("missing.csv"), row.names = FALSE)
# (n) integer-valued outcome (Poisson counts), integer covariates, exposure unrelated to the outcome:
#     quantreg::rq returns an LP-vertex solution (exposure ~1e-15 at every tau, integer covariate coefficients)
old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
set.seed(1); nd <- 800
fix_n <- data.frame(treatment = rbinom(nd, 1, 0.5), age = round(rnorm(nd, 60, 10)), sex = sample(c("F", "M"), nd, TRUE))
fix_n$los <- rpois(nd, 6 + 0.1 * (fix_n$age - 60) / 10 + (fix_n$sex == "M"))
if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv())
utils::write.csv(fix_n, p("degen.csv"), row.names = FALSE)

LAB <- "los=Length of stay (days);treatment=Treatment;age=Age (years);sex=Sex;severity=Severity score;dose=Dose;crp=C-reactive protein;los2=Biomarker level"
base <- function(data, out, extra = NULL, outcome = "los", exposure = "treatment", labels = TRUE) {
  c("--data", p(data), "--outcome", outcome, "--exposure", exposure, if (labels) c("--labels", LAB),
    "--outdir", p(out), "--prefix", "t", extra)
}
tb <- function(out, f) file.path(p(out), "tables", paste0("t_", f))
dr <- function(out, f) file.path(p(out), "draft", paste0("t_", f))
qcf <- function(out) rd(file.path(p(out), "qc", "t_qc.csv"))
qc_trig <- function(out, code) { q <- qcf(out); isTRUE(q$triggered[q$code == code]) }
qc_msg <- function(out, code) { q <- qcf(out); q$message[q$code == code] }
dg <- function(out, item) { d <- rd(file.path(p(out), "qc", "t_diagnostics.csv")); d$value[d$item == item] }

# ================================================ (a) heterogeneous effect ====
section("(a) log-normal outcome, effect grows with the quantile (grid, Model 1/2/3, bootstrap)")
ra <- run_engine(base("het.csv", "a", c("--model2", "age,sex", "--model3", "age,sex,severity", "--tau-grid", "--n-boot", "200", "--digits", "3")))
ok(ra$status == 0, "(a) exits 0")
ex <- rd(tb("a", "exposure_by_model.csv"))
q3 <- ex[ex$tier == "model3" & ex$stat == "quantile", ]
est3 <- stats::setNames(q3$estimate, as.character(q3$tau))
ok(nrow(q3) == 5 && est3[["0.9"]] > est3[["0.1"]] + 1, sprintf("(a) tau=0.9 coefficient (%.2f) is far above tau=0.1 (%.2f)", est3[["0.9"]], est3[["0.1"]]))
ok(all(diff(q3$estimate[order(q3$tau)]) > 0), "(a) the Model 3 coefficient increases with tau at every step")
q1 <- ex[ex$tier == "model1" & ex$stat == "quantile", ]
z1 <- sapply(c(0.1, 0.5, 0.9), function(tu) { r <- q1[abs(q1$tau - tu) < 1e-9, ]; abs(r$estimate - truth(tu)) / r$se })
ok(all(z1 < 2.6), sprintf("(a) unadjusted estimates recover the true quantile effects within 2.6 SE (z = %s)", paste(sprintf("%.2f", z1), collapse = ", ")))
ok(qc_trig("a", "QR-02"), "(a) QR-02 fires: the association differs across the outcome distribution")
ok(grepl("a single median effect understates it", qc_msg("a", "QR-02"), fixed = TRUE), "(a) QR-02 carries the required wording")
ok(!qc_trig("a", "QR-01") && !qc_trig("a", "QR-03") && !qc_trig("a", "QR-08"), "(a) QR-01, QR-03 and QR-08 stay quiet")
eq_a <- rd(tb("a", "equality_test.csv"))
ok(nrow(eq_a) >= 3 && eq_a$p_value[1] < 0.001 && eq_a$df[1] == 4, "(a) the primary equality test has 4 df (5 taus) and rejects at P < 0.001")
ok(any(grepl("anova.rq", eq_a$test, fixed = TRUE)) && all(eq_a$p_value[grepl("anova.rq", eq_a$test, fixed = TRUE)] < 0.001),
   "(a) the Koenker-Bassett anova.rq cross-check is reported and agrees")
ols3 <- ex[ex$tier == "model3" & ex$stat == "mean", ]
ok(nrow(ols3) == 1 && ols3$estimate > est3[["0.1"]] && ols3$estimate < est3[["0.9"]], "(a) the OLS mean difference lies between the tau=0.1 and tau=0.9 coefficients")
cf <- rd(tb("a", "coef_primary.csv"))
ok(all(c("treatment", "age", "sex", "severity") %in% cf$var) && sum(cf$var == "treatment" & cf$stat == "quantile") == 5, "(a) the primary-tier table covers every predictor at every tau")
ok(has(tb("a", "coef_primary.md"), "Median (95% CI)") && has(tb("a", "coef_primary.md"), "90th percentile (95% CI)") && has(tb("a", "coef_primary.md"), "Mean, OLS"),
   "(a) the coefficient table is labelled by quantile and carries the OLS column")
ok(has(tb("a", "coef_primary.md"), "Treatment: 1 vs 0") && has(tb("a", "coef_primary.md"), "Age (years) (per 1-unit increase)"), "(a) predictors use reader-facing labels")
ok(!grepl("qr_v0|[a-z]_[a-z]", paste(slurp(tb("a", "coef_primary.md")), slurp(tb("a", "exposure_by_model.md")), slurp(dr("a", "results.md")))),
   "(a) no internal column name or snake_case identifier leaks into tables or Results")
pq <- rd(tb("a", "predicted_quantiles.csv"))
ok(nrow(pq) == 10 && all(pq$ci_low <= pq$estimate & pq$estimate <= pq$ci_high), "(a) predicted quantiles: 2 exposure values x 5 taus, each inside its interval")
pqm <- pq[abs(pq$tau - 0.5) < 1e-9, ]
ok(all(diff(pq$estimate[pq$exposure_value == "Treatment = 0"][order(pq$tau[pq$exposure_value == "Treatment = 0"])]) > 0), "(a) predicted quantiles rise with tau at the reference profile")
ok(abs(pqm$estimate[pqm$exposure_value == "Treatment = 1"] - exp(1.8)) < 0.7, "(a) the predicted median under treatment is near the true exp(1.8)")
fp <- file.path(p("a"), "figures", "t_process.png")
ok(file.exists(fp) && file.size(fp) > 5000, "(a) the quantile process plot is written")
et_a <- rd(tb("a", "effect_table.csv"))
etq <- et_a[et_a$analysis_id == "model3" & et_a$term == "treatment", ]
ok(nrow(etq) == 5 && setequal(etq$level, c("tau=0.1", "tau=0.25", "tau=0.5", "tau=0.75", "tau=0.9")), "(a) effect table: one row per tau with level = 'tau=...'")
ok(all(c("term", "analysis_id", "estimate", "ci_low", "ci_high", "p_value", "n_unweighted") %in% names(et_a)) && all(et_a$n_unweighted == 1500) &&
     all(et_a$effect_type[!grepl("_ols$", et_a$analysis_id)] == "beta") && any(et_a$analysis_id == "model3_ols" & et_a$effect_type == "mean_diff"),
   "(a) effect table uses canonical columns, beta rows for quantiles and mean_diff rows for OLS")
val <- system2(RSCRIPT, c(shQuote(file.path(SHARED, "validate_effect_table_cli.R")), shQuote(tb("a", "effect_table.csv"))), stdout = TRUE, stderr = TRUE)
ok(any(grepl('"ok":true', paste(val, collapse = ""), fixed = TRUE)), "(a) the shared effect-table validator accepts the table")
ok(has(dr("a", "methods.md"), "quantile regression (Koenker and Bassett, 1978)") && has(dr("a", "methods.md"), "200 replicates (seed 20250813)") &&
     has(dr("a", "methods.md"), "tau = 0.10, 0.25, 0.50, 0.75, 0.90"), "(a) Methods names the method, the replicate count, the seed and the quantile levels")
ok(has(dr("a", "methods.md"), "Wald test of equality of the coefficient across the 5 quantile levels") && has(dr("a", "methods.md"), "Reference categories were 0 for Treatment and F for Sex"),
   "(a) Methods states the equality test and the reference categories")
ok(has(dr("a", "results.md"), sprintf("in the median of Length of stay (days)")) &&
     has(dr("a", "results.md"), sprintf("The corresponding difference was %.3f at the 10th percentile", q3$estimate[abs(q3$tau - 0.1) < 1e-9])) &&
     has(dr("a", "results.md"), "differed across the outcome distribution"),
   "(a) Results quotes the median effect, the other quantiles (from the fitted numbers) and the heterogeneity")
med3 <- q3[abs(q3$tau - 0.5) < 1e-9, ]
ok(has(dr("a", "results.md"), sprintf("a difference of %.3f (95%% CI %.3f to %.3f", med3$estimate, med3$ci_low, med3$ci_high)), "(a) the Results median interval is exactly the table interval")
ok(all(nzchar(qcf("a")$source)) && nrow(qcf("a")) == 12 && all(sprintf("QR-%02d", 1:12) %in% qcf("a")$code), "(a) QC report lists QR-01..QR-12, each with a source")
ok(!qc_trig("a", "QR-12") && qcf("a")$status[qcf("a")$code == "QR-12"] == "pass", "(a) QR-12 stays quiet on a continuous outcome")
ok(file.exists(file.path(p("a"), "provenance", "t_session_info.txt")) && file.exists(file.path(p("a"), "provenance", "t_resolved_spec.yml")) &&
     file.exists(file.path(p("a"), "provenance", "t_results.json")), "(a) provenance: session info, replayable spec, results JSON")
rs <- run_engine(c("--spec", file.path(p("a"), "provenance", "t_resolved_spec.yml"), "--outdir", p("a_replay")))
ok(rs$status == 0, "(a) --spec replay of the resolved spec exits 0")
et_r <- rd(tb("a_replay", "effect_table.csv"))
ok(nrow(et_r) == nrow(et_a) && isTRUE(all.equal(et_r$estimate, et_a$estimate, tolerance = 1e-10)) && isTRUE(all.equal(et_r$ci_low, et_a$ci_low, tolerance = 1e-10)),
   "(a) replay reproduces every estimate and bootstrap interval under the same --seed")

# ================================================== (b) homogeneous shift =====
section("(b) a homogeneous location shift (QR-02 stays silent)")
rb <- run_engine(base("hom.csv", "b", c("--model3", "age,sex,severity", "--tau-grid", "--n-boot", "200")))
ok(rb$status == 0, "(b) exits 0")
exb <- rd(tb("b", "exposure_by_model.csv")); qb <- exb[exb$stat == "quantile" & exb$tier == "model3", ]
ok(all(qb$estimate > 1.2 & qb$estimate < 2.8), sprintf("(b) every quantile coefficient is near the true shift of 2 (range %.2f to %.2f)", min(qb$estimate), max(qb$estimate)))
ok(!qc_trig("b", "QR-02") && grepl("No evidence", qc_msg("b", "QR-02"), fixed = TRUE), "(b) QR-02 stays silent when the shift is homogeneous")
eq_b <- rd(tb("b", "equality_test.csv"))
ok(eq_b$p_value[1] > 0.05 && all(eq_b$p_value[grepl("anova.rq", eq_b$test, fixed = TRUE) & !grepl("joint", eq_b$test, fixed = TRUE)] > 0.05), "(b) both the bootstrap Wald and the anova.rq test fail to reject")
ok(has(dr("b", "results.md"), "no evidence that the coefficient for Treatment differed across the quantile levels"), "(b) Results says there was no evidence of heterogeneity")

# ================================================ (c) single tau, no labels ====
section("(c) default single tau (the median), no --labels")
rc <- run_engine(base("het.csv", "c", c("--model3", "age,sex", "--n-boot", "150"), labels = FALSE))
ok(rc$status == 0, "(c) exits 0")
ex_c <- rd(tb("c", "exposure_by_model.csv"))
ok(all(ex_c$tau[ex_c$stat == "quantile"] == 0.5), "(c) the default quantile level is 0.5")
ok(!file.exists(file.path(p("c"), "figures", "t_process.png")) && !file.exists(tb("c", "equality_test.csv")), "(c) no process plot and no equality table for a single tau")
ok(!qc_trig("c", "QR-02") && grepl("not assessed", qc_msg("c", "QR-02"), fixed = TRUE) && qcf("c")$status[qcf("c")$code == "QR-02"] == "info", "(c) QR-02 is an info line: not assessed with one tau")
ok(has(dr("c", "methods.md"), "(the effect on the median)") && has(dr("c", "methods.md"), "conditional median of Los"), "(c) Methods: the effect on the median, with a tidied fallback label")
ok(qc_trig("c", "QR-06") && grepl("Los", slurp(tb("c", "coef_primary.md")), fixed = TRUE) && !grepl("los", slurp(tb("c", "coef_primary.md")), fixed = TRUE),
   "(c) QR-06 reports missing labels; the fallback is a tidied name, never the raw column")
ok(identical(unique(rd(tb("c", "effect_table.csv"))$level[rd(tb("c", "effect_table.csv"))$analysis_id == "model3"]), "tau=0.5"), "(c) the effect table level is 'tau=0.5'")
ok(nrow(rd(tb("c", "predicted_quantiles.csv"))) == 2, "(c) predicted median at both treatment levels")

# ===================================================== (d) nid and rank SEs ===
section("(d) nid sandwich and rank-inversion standard errors")
rn <- run_engine(base("het.csv", "d1", c("--model3", "age,sex", "--tau-grid", "--se", "nid", "--n-boot", "150")))
rk <- run_engine(base("het.csv", "d2", c("--model3", "age,sex", "--tau", "0.5", "--se", "rank")))
ok(rn$status == 0 && rk$status == 0, "(d) --se nid and --se rank both exit 0")
se_b <- ex[ex$tier == "model2" & ex$stat == "quantile" & abs(ex$tau - 0.5) < 1e-9, ]
nid_m <- rd(tb("d1", "exposure_by_model.csv")); nid_m <- nid_m[nid_m$tier == "model3" & nid_m$stat == "quantile" & abs(nid_m$tau - 0.5) < 1e-9, ]
ok(nid_m$se > 0.5 * se_b$se && nid_m$se < 2 * se_b$se, sprintf("(d) the nid SE (%.3f) is of the same order as the bootstrap SE (%.3f)", nid_m$se, se_b$se))
rk_m <- rd(tb("d2", "exposure_by_model.csv")); rk_m <- rk_m[rk_m$stat == "quantile" & rk_m$tier == "model3", ]
ok(rk_m$ci_low < rk_m$estimate && rk_m$ci_high > rk_m$estimate && rk_m$p_value < 0.001, "(d) the rank interval brackets the estimate")
ok(has(dr("d1", "methods.md"), "Hendricks-Koenker sandwich") && has(dr("d2", "methods.md"), "inverting the rank score test"), "(d) Methods names the standard-error method")
ok(!is.na(rd(tb("d1", "equality_test.csv"))$p_value[1]) && qc_trig("d1", "QR-02"), "(d) the equality test (bootstrap draws for the test only) still runs under --se nid")
ok(qc_trig("d2", "QR-07") && grepl("Wald P implied", qc_msg("d2", "QR-07"), fixed = TRUE), "(d) QR-07 states what the rank P value is")

# ================================================ (e) categorical / continuous ==
section("(e) categorical exposure and continuous exposure with --predict-at")
re1 <- run_engine(base("cat.csv", "e1", c("--model3", "age", "--tau-grid", "0.25,0.5,0.75", "--n-boot", "150", "--predictor-ref", "dose=low"), exposure = "dose"))
ok(re1$status == 0, "(e) three-level exposure exits 0")
ee <- rd(tb("e1", "exposure_by_model.csv")); eq1 <- ee[ee$stat == "quantile" & ee$tier == "model3", ]
ok(setequal(unique(eq1$level), c("mid", "high")) && nrow(eq1) == 6, "(e) one coefficient per non-reference level at each of 3 taus")
ok(eq1$estimate[eq1$level == "high" & abs(eq1$tau - 0.5) < 1e-9] > eq1$estimate[eq1$level == "mid" & abs(eq1$tau - 0.5) < 1e-9], "(e) the high-dose median difference exceeds the mid-dose one")
ok(has(tb("e1", "coef_primary.md"), "Dose: high vs low") && has(dr("e1", "results.md"), "Dose = high compared with low"), "(e) labels and reference level appear in tables and prose")
eqt <- rd(tb("e1", "equality_test.csv"))
ok(eqt$df[1] == 4, "(e) the exposure equality test spans both dummies: 2 coefficients x 2 adjacent contrasts = 4 df")
ok(nrow(rd(tb("e1", "predicted_quantiles.csv"))) == 9 && file.exists(file.path(p("e1"), "figures", "t_process.png")), "(e) predicted quantiles cover 3 levels x 3 taus; the process plot has a panel per coefficient")
ee_et <- rd(tb("e1", "effect_table.csv")); ee_x <- ee_et[ee_et$term == "dose" & ee_et$analysis_id == "model3", ]
ok(setequal(ee_x$stratum, c("mid", "high")) && all(ee_x$stratum_var == "factor_level") && all(grepl("^tau=", ee_x$level)), "(e) effect table: tau in level, the factor level in stratum")
re2 <- run_engine(base("cat.csv", "e2", c("--model3", "age", "--tau", "0.5", "--predict-at", "0,10,20", "--n-boot", "100"), outcome = "los2", exposure = "crp"))
ok(re2$status == 0, "(e) continuous exposure with --predict-at exits 0")
pe <- rd(tb("e2", "predicted_quantiles.csv"))
ok(nrow(pe) == 3 && all(grepl("^C-reactive protein = ", pe$exposure_value)) && all(diff(pe$estimate) > 0), "(e) predicted median at CRP = 0, 10, 20 rises with CRP (true effect is positive)")
ok(has(dr("e2", "methods.md"), "for each 1-unit increase in C-reactive protein"), "(e) Methods: per 1-unit increase for a continuous exposure")
re3 <- run_engine(base("cat.csv", "e3", c("--model3", "age", "--predict-at", "1,2"), exposure = "dose"))
ok(re3$status != 0 && grepl("MS_INVALID_PARAMETER", re3$text, fixed = TRUE) && grepl("--predict-at", re3$text, fixed = TRUE), "(e) --predict-at with a categorical exposure is refused")

# ===================================================== (f) survey design ====
section("(f) survey weights with a PSU-cluster bootstrap")
rf <- run_engine(base("survey.csv", "f", c("--model3", "age,sex,severity", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                                           "--tau-grid", "0.25,0.5,0.75", "--n-boot", "150")))
ok(rf$status == 0, "(f) exits 0")
et_f <- rd(tb("f", "effect_table.csv"))
ok(all(et_f$weighted == TRUE) && all(grepl("cluster bootstrap", et_f$test_name[!grepl("_ols$", et_f$analysis_id)], fixed = TRUE)), "(f) effect table: weighted, cluster-bootstrap estimator")
ok(has(dr("f", "methods.md"), "not a full design-based variance estimator") && has(dr("f", "methods.md"), "cluster bootstrap for quantile regression (Hagemann, 2017)") &&
     has(dr("f", "methods.md"), "30 clusters"), "(f) Methods says: weighted estimator with cluster-bootstrap SE, not a full design-based variance, 30 PSUs (5 strata x 6)")
ok(qc_trig("f", "QR-07") && grepl("not a full design-based variance", qc_msg("f", "QR-07"), fixed = TRUE), "(f) QR-07 records the scope of the inference")
ex_f <- rd(tb("f", "exposure_by_model.csv")); qf <- ex_f[ex_f$stat == "quantile" & ex_f$tier == "model3", ]
ok(all(qf$estimate > 0) && qf$estimate[abs(qf$tau - 0.75) < 1e-9] > qf$estimate[abs(qf$tau - 0.25) < 1e-9], "(f) weighted coefficients are positive and grow with tau")
ok(has(tb("f", "coef_primary.md"), "Weighted estimator with PSU-cluster bootstrap"), "(f) the table footnote states the weighted/cluster-bootstrap estimator")
ok(grepl("survey::svyglm", paste(et_f$test_name, collapse = "|"), fixed = TRUE), "(f) the OLS mean reference is the design-based svyglm fit")
rf2 <- run_engine(base("survey.csv", "f2", c("--model3", "age", "--weights", "w", "--svy-strata", "strat")))
ok(rf2$status != 0 && grepl("MS_SURVEY_INCOMPLETE", rf2$text, fixed = TRUE) && no_science(p("f2")), "(f) strata + weights without a PSU: MS_SURVEY_INCOMPLETE, nothing written")
rf3 <- run_engine(base("survey.csv", "f3", c("--model3", "age", "--svy-strata", "strat")))
ok(rf3$status != 0 && grepl("MS_SURVEY_INCOMPLETE", rf3$text, fixed = TRUE) && grepl("Strata alone", rf3$text, fixed = TRUE), "(f) strata only: MS_SURVEY_INCOMPLETE naming the problem")
rf4 <- run_engine(base("survey.csv", "f4", c("--model3", "age", "--svy-psu", "psu")))
ok(rf4$status != 0 && grepl("MS_SURVEY_INCOMPLETE", rf4$text, fixed = TRUE) && grepl("--cluster", rf4$text, fixed = TRUE), "(f) PSU without weights: MS_SURVEY_INCOMPLETE pointing at --cluster")
rf5 <- run_engine(base("survey.csv", "f5", c("--model3", "age", "--weights", "w", "--svy-psu", "psu", "--se", "nid")))
ok(rf5$status != 0 && grepl("MS_INVALID_PARAMETER", rf5$text, fixed = TRUE) && no_science(p("f5")), "(f) --se nid under a survey design is refused")

# =============================================================== (g) cluster ====
section("(g) cluster bootstrap for a cluster-level exposure")
rg1 <- run_engine(base("cluster.csv", "g1", c("--tau", "0.5", "--n-boot", "200")))
rg2 <- run_engine(base("cluster.csv", "g2", c("--tau", "0.5", "--n-boot", "200", "--cluster", "site")))
ok(rg1$status == 0 && rg2$status == 0, "(g) naive and --cluster runs exit 0")
s1 <- rd(tb("g1", "exposure_by_model.csv")); s1 <- s1$se[s1$stat == "quantile"]
s2 <- rd(tb("g2", "exposure_by_model.csv")); s2 <- s2$se[s2$stat == "quantile"]
ok(s2 > 1.8 * s1, sprintf("(g) the cluster-bootstrap SE (%.3f) is far larger than the naive one (%.3f) for a cluster-level exposure", s2, s1))
o1 <- rd(tb("g1", "exposure_by_model.csv")); o2 <- rd(tb("g2", "exposure_by_model.csv"))
ok(o2$se[o2$stat == "mean"] > 1.8 * o1$se[o1$stat == "mean"], "(g) the OLS reference also uses cluster-robust (CR1) SEs")
ok(has(dr("g2", "methods.md"), "cluster bootstrap for quantile regression (Hagemann, 2017)") && has(dr("g2", "methods.md"), "60 clusters") && !has(dr("g2", "methods.md"), "Sampling weights"),
   "(g) Methods states the cluster bootstrap and 60 clusters, no survey sentence")
ok(identical(dg("g2", "n_clusters"), "60"), "(g) diagnostics record the cluster count")
rg3 <- run_engine(base("cluster.csv", "g3", c("--cluster", "site", "--se", "rank")))
ok(rg3$status != 0 && grepl("MS_INVALID_PARAMETER", rg3$text, fixed = TRUE), "(g) --se rank with --cluster is refused")
rg4 <- run_engine(base("survey.csv", "g4", c("--cluster", "psu", "--weights", "w", "--svy-psu", "psu")))
ok(rg4$status != 0 && grepl("cannot be combined", rg4$text, fixed = TRUE), "(g) --cluster together with survey flags is refused")

# ========================================================= (h) QC refusals ====
section("(h) QC rules: sparse tail, ties, coarse outcome, missing data")
rh <- run_engine(base("small.csv", "h", c("--tau-grid", "--n-boot", "50")))
ok(rh$status != 0 && grepl("MS_QC_BLOCKED", rh$text, fixed = TRUE) && grepl("QR-01", rh$text, fixed = TRUE), "QR-01: n = 120 with the default grid is refused (tau 0.1 and 0.9 need n >= 300)")
ok(no_science(p("h")) && file.exists(file.path(p("h"), "qc", "t_qc.csv")) && grepl("0.1, 0.9", qc_msg("h", "QR-01"), fixed = TRUE), "QR-01: only the QC record is written and the offending taus are named")
rh2 <- run_engine(base("small.csv", "h2", c("--tau-grid", "--n-boot", "50", "--force")))
ok(rh2$status == 0 && qc_trig("h2", "QR-01") && grepl("forced", qc_msg("h2", "QR-01"), fixed = TRUE), "QR-01: --force runs and records the override")
rh3 <- run_engine(base("small.csv", "h3", c("--tau", "0.5", "--n-boot", "50")))
ok(rh3$status == 0 && !qc_trig("h3", "QR-01"), "QR-01: the same 120 rows are fine at the median (needs n >= 60)")
rz <- run_engine(base("zeros.csv", "z", c("--model3", "age", "--tau", "0.5", "--n-boot", "100")))
ok(rz$status == 0 && qc_trig("z", "QR-03") && grepl("two-part model", qcf("z")$action[qcf("z")$code == "QR-03"], fixed = TRUE), "QR-03: 35% zeros trigger the ties warning and suggest a two-part model")
ok(grepl("3[0-9]\\.[0-9]% of the analysed outcome values equal 0", qc_msg("z", "QR-03")), "QR-03: the message gives the share and the value")
rbn <- run_engine(base("binary.csv", "i", c("--tau", "0.5")))
ok(rbn$status != 0 && grepl("QR-04", rbn$text, fixed = TRUE) && grepl("MS_QC_BLOCKED", rbn$text, fixed = TRUE) && no_science(p("i")), "QR-04: a binary outcome is refused with a typed block and no scientific artifact")
rm_ <- run_engine(base("missing.csv", "m", c("--model3", "age", "--tau", "0.5", "--n-boot", "100")))
ok(rm_$status == 0 && qc_trig("m", "QR-05") && has(dr("m", "methods.md"), "complete-case approach") && has(dr("m", "methods.md"), "of 1500 participants excluded"), "QR-05: complete-case exclusions flagged and stated in Methods")
ok(has(dr("m", "results.md"), "of 1,500 excluded for missing data"), "QR-05: Results states the exclusion count")

# ============================================ (n) QR-12 degenerate vertex ======
section("(n) QR-12: LP-vertex solution on an integer outcome")
rn <- run_engine(base("degen.csv", "n", c("--model3", "age,sex", "--tau-grid", "--n-boot", "50")))
ok(rn$status != 0 && grepl("MS_QC_BLOCKED", rn$text, fixed = TRUE) && grepl("QR-12", rn$text, fixed = TRUE),
   "QR-12: the degenerate vertex solution is refused with a typed block (the old guardrails QR-02/03/04 all pass here)")
ok(no_science(p("n")) && !file.exists(file.path(p("n"), "tables", "t_exposure_by_model.csv")) && length(list.files(file.path(p("n"), "tables"))) == 0,
   "QR-12: no table, figure or draft is written")
ok(file.exists(file.path(p("n"), "qc", "t_qc.csv")) && qc_trig("n", "QR-12") && !qc_trig("n", "QR-04") && !qc_trig("n", "QR-02"),
   "QR-12: the QC record is written, QR-12 triggered, QR-02 and QR-04 silent")
ok(grepl("degenerate linear-programming vertex", qc_msg("n", "QR-12"), fixed = TRUE) &&
     grepl("exact integer", qc_msg("n", "QR-12"), fixed = TRUE) && grepl("Model 3", qc_msg("n", "QR-12"), fixed = TRUE) && grepl("tau = ", qc_msg("n", "QR-12"), fixed = TRUE),
   "QR-12: the message explains the LP-vertex degeneracy and names the tier and taus")
ok(grepl("dither", qcf("n")$action[qcf("n")$code == "QR-12"], fixed = TRUE) && grepl("count or ordinal model", qcf("n")$action[qcf("n")$code == "QR-12"], fixed = TRUE) &&
     grepl("assoc-workflow", qcf("n")$action[qcf("n")$code == "QR-12"], fixed = TRUE) && isTRUE(qcf("n")$blocking[qcf("n")$code == "QR-12"]),
   "QR-12: the action suggests dither, a count/ordinal model and assoc-workflow; the row is blocking")
rn2 <- run_engine(base("degen.csv", "n2", c("--model3", "age,sex", "--tau-grid", "--n-boot", "50", "--force")))
ok(rn2$status == 0 && qc_trig("n2", "QR-12") && qcf("n2")$status[qcf("n2")$code == "QR-12"] == "warn" && grepl("forced", qc_msg("n2", "QR-12"), fixed = TRUE),
   "QR-12: --force runs and records the override")
rn4 <- run_engine(base("degen.csv", "n4", c("--model3", "age,sex", "--tau", "0.25", "--n-boot", "50")))
ok(rn4$status != 0 && grepl("MS_QC_BLOCKED", rn4$text, fixed = TRUE) && qc_trig("n4", "QR-12") && grepl("absolute value at every fitted tau", qc_msg("n4", "QR-12"), fixed = TRUE) &&
     grepl("standard error is positive", qc_msg("n4", "QR-12"), fixed = TRUE),
   "QR-12: exposure coefficient ~0 at every fitted tau with a positive SE is refused")
rn3 <- run_engine(base("degen.csv", "n3", c("--tau", "0.5", "--n-boot", "50")))
ok(rn3$status == 0 && !qc_trig("n3", "QR-12"), "QR-12: an unadjusted group comparison (no covariate) is not examined")

# ============================================================== refusals =====
section("argument-layer refusals")
r1 <- run_engine(base("het.csv", "x1", c("--model2", "age,sex,severity", "--model3", "age,sex")))
ok(r1$status != 0 && grepl("nested", r1$text, fixed = TRUE) && no_science(p("x1")), "QR-09: Model 2 not a subset of Model 3 is refused")
r2 <- run_engine(base("het.csv", "x2", c("--tau", "1.2")))
ok(r2$status != 0 && grepl("MS_INVALID_PARAMETER", r2$text, fixed = TRUE) && grepl("strictly between 0 and 1", r2$text, fixed = TRUE), "--tau outside (0, 1) is refused")
r3 <- run_engine(base("het.csv", "x3", c("--bogus", "1")))
ok(r3$status != 0 && grepl("unknown flag", r3$text, fixed = TRUE), "an unknown flag is refused")
r4 <- run_engine(base("het.csv", "x4", c("--n-boot", "5")))
ok(r4$status != 0 && grepl("--n-boot", r4$text, fixed = TRUE), "--n-boot below 20 is refused")
r5 <- run_engine(base("het.csv", "x5", c("--tau", "0.5", "--tau", "0.6")))
ok(r5$status != 0 && grepl("more than once", r5$text, fixed = TRUE), "a repeated flag is a typed parse refusal")
r6 <- run_engine(c("--help"))
ok(r6$status == 0 && grepl("--tau-grid", r6$text, fixed = TRUE) && grepl("--cluster", r6$text, fixed = TRUE), "--help exits 0 and documents --tau-grid and --cluster")
r7 <- run_engine(c("--data", p("het.csv"), "--outcome", "nope", "--exposure", "treatment", "--outdir", p("x7")))
ok(r7$status != 0 && grepl("MS_MISSING_COLUMNS", r7$text, fixed = TRUE), "a missing outcome column is a typed MS_MISSING_COLUMNS refusal")
r8 <- run_engine(c("--data", p("het.csv"), "--outcome", "sex", "--exposure", "treatment", "--outdir", p("x8")))
ok(r8$status != 0 && grepl("numeric outcome", r8$text, fixed = TRUE), "a character outcome is refused")

# ============================================== dependency / platform paths ===
section("typed dependency paths (forced on both platforms)")
rq <- run_engine(base("het.csv", "y1", c("--tau", "0.5")), sim_missing = "quantreg")
ok(rq$status != 0 && grepl("MS_MISSING_PACKAGE", rq$text, fixed = TRUE) && grepl("quantreg", rq$text, fixed = TRUE), "quantreg missing: typed MS_MISSING_PACKAGE refusal")
ok(no_science(p("y1")) && !dir.exists(file.path(p("y1"), "tables")), "quantreg missing: no scientific artifact is written")
rsv <- run_engine(base("survey.csv", "y2", c("--tau", "0.5", "--weights", "w", "--svy-psu", "psu")), sim_missing = "survey")
ok(rsv$status != 0 && grepl("MS_MISSING_PACKAGE", rsv$text, fixed = TRUE) && no_science(p("y2")), "survey missing: the survey route is refused with the typed code and no artifact")
rgg <- run_engine(base("het.csv", "y3", c("--tau", "0.5")), sim_missing = "ggplot2")
ok(rgg$status != 0 && grepl("MS_MISSING_PACKAGE", rgg$text, fixed = TRUE) && no_science(p("y3")), "ggplot2 missing: typed refusal before any estimate is written")

# =============================================================== engine level =====
section("engine-level checks (source the core directly)")
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(SHARED, "var_typing.R")); source(file.path(SHARED, "survey_design.R"))
  source(file.path(SCRIPTS, "qreg_core.R")); source(file.path(SCRIPTS, "qreg_qc.R"))
}))
# engine level: the detector itself
tv <- c(0.25, 0.5, 0.75)
mk <- function(...) lapply(list(...), function(v) stats::setNames(v, c("(Intercept)", "qr_x01", "qr_x02")))
dz <- qr_degeneracy_tier(mk(c(3, 1e-15, 1), c(6, -4e-16, 1), c(9, 2e-15, 2)), mk(c(.1, .1, .1), c(.1, .1, .1), c(.1, .1, .1)),
                         "qr_x01", tv, TRUE, 15L)
ok(dz$examined && dz$exposure_zero && dz$integer_vertex && identical(dz$zero_cols, "qr_x01"), "engine: QR-12 detector flags exposure ~0 at every tau and all-integer coefficients")
dz2 <- qr_degeneracy_tier(mk(c(3, 1e-15, 1), c(6, 0.4, 1), c(9, 2e-15, 2)), mk(c(.1, .1, .1), c(.1, .1, .1), c(.1, .1, .1)),
                          "qr_x01", tv, FALSE, 200L)
ok(!dz2$exposure_zero && !dz2$integer_vertex, "engine: QR-12 detector needs the exposure ~0 at EVERY tau, and an integer outcome for the integer test")
dz3 <- qr_degeneracy_tier(mk(c(3, 1e-15, 1), c(6, 0, 1), c(9, 0, 2)), mk(c(.1, 0, .1), c(.1, .1, .1), c(.1, .1, .1)),
                          "qr_x01", tv, FALSE, 200L)
ok(!dz3$exposure_zero, "engine: QR-12 detector does not fire when a standard error is zero")
dz4 <- qr_degeneracy_tier(lapply(1:3, function(i) c("(Intercept)" = 3 * i, qr_x01 = 1)), lapply(1:3, function(i) c("(Intercept)" = .1, qr_x01 = .1)),
                          "qr_x01", tv, TRUE, 12L)
ok(!dz4$examined && !dz4$integer_vertex && !dz4$exposure_zero, "engine: QR-12 does not examine a tier without a covariate")
spec <- list(outcome = "los", exposure = "treatment", covars = c("age", "sex"), categorical = character(0),
             predictor_ref = stats::setNames(character(0), character(0)))
prep <- qr_prepare(fix_a, spec); dd <- prep$data[prep$cc, ]; ids <- prep$varmap$id; fml <- qr_formula(ids)
for (tu in c(0.5, 0.9)) {
  r <- qr_fit_rq(fml, dd, tu)
  dir <- quantreg::rq(los ~ treatment + age + sex, tau = tu, data = fix_a)
  ok(max(abs(unname(r$beta) - unname(stats::coef(dir)))) < 1e-8, sprintf("engine: qr_fit_rq equals a direct quantreg::rq fit at tau = %g", tu))
}
rec5 <- qr_fit_rq(fml, dd, 0.5)
i1 <- qr_inference(rec5, "boot", 100, NULL, 0.05, 11); i2 <- qr_inference(rec5, "boot", 100, NULL, 0.05, 11); i3 <- qr_inference(rec5, "boot", 100, NULL, 0.05, 12)
ok(identical(i1$table$se, i2$table$se) && !identical(i1$table$se, i3$table$se), "engine: the bootstrap is reproducible under a seed and changes under another")
rec9 <- qr_fit_rq(fml, dd, 0.9)
j1 <- qr_inference(rec5, "boot", 300, NULL, 0.05, 5, TRUE); j2 <- qr_inference(rec9, "boot", 300, NULL, 0.05, 5, TRUE)
j3 <- qr_inference(rec9, "boot", 300, NULL, 0.05, 6, TRUE)
c_same <- cor(j1$B[, 2], j2$B[, 2]); c_diff <- cor(j1$B[, 2], j3$B[, 2])
ok(ncol(j1$B) == 4 && nrow(j1$B) == 300 && c_same > 0.15 && abs(c_diff) < 0.15,
   sprintf("engine: the same seed gives the same resampling draws at every tau (replicate correlation %.2f, against %.2f under a different seed)", c_same, c_diff))
nid <- qr_inference(rec5, "nid", 100, NULL, 0.05, 1)
ok(all(nid$table$p_value >= 0 & nid$table$p_value <= 1) && is.finite(nid$df) && nid$df == nrow(dd) - 4, "engine: nid inference uses t with n - p degrees of freedom")
sc <- qr_scenarios(prep, spec, dd); X <- qr_scenario_matrix(sc$newdata, ids)
pp_ <- qr_predict_quantile(rec5$beta, i1$V, X)
ok(max(abs(pp_$estimate - as.numeric(stats::predict(quantreg::rq(los ~ treatment + age + sex, tau = 0.5, data = fix_a), newdata = data.frame(treatment = c(0, 1), age = mean(fix_a$age), sex = "F"))))) < 1e-8,
   "engine: predicted quantiles equal predict.rq at the covariate profile")
ols <- qr_fit_ols(fml, dd)
ok(max(abs(ols$table$est - unname(stats::coef(stats::lm(los ~ treatment + age + sex, fix_a))))) < 1e-8, "engine: the OLS reference equals lm")
cl_ols <- qr_fit_ols(qr_formula(ids[1]), dd, cluster = rep(1:150, each = 10))
ok(all(cl_ols$table$se > 0) && cl_ols$df == 149, "engine: cluster-robust OLS has G - 1 degrees of freedom")
# integer weights == replicated rows
dsm <- dd[1:300, ]; dsm$qr_w <- sample(1:3, 300, TRUE)
rw <- qr_fit_rq(fml, dsm, 0.5, weighted = TRUE)
rep_i <- rep(seq_len(300), dsm$qr_w); rr <- qr_fit_rq(fml, dsm[rep_i, ], 0.5)
ok(max(abs(unname(rw$beta) - unname(rr$beta))) < 1e-6, "engine: integer weights reproduce the replicated-row fit")
# equality tests on both fixtures
tauv <- c(0.1, 0.25, 0.5, 0.75, 0.9)
ta <- lapply(tauv, function(tu) qr_fit_rq(fml, dd, tu)); ia <- lapply(ta, function(r) qr_inference(r, "boot", 300, NULL, 0.05, 3, TRUE))
eqa <- qr_equality_wald(lapply(ta, function(r) r$beta), lapply(ia, function(x) x$B), 2)
ok(isTRUE(eqa$ok) && eqa$df == 4 && eqa$p_value < 1e-4, "engine: the bootstrap Wald equality test rejects on the heterogeneous fixture")
prb <- qr_prepare(fix_b, spec); db <- prb$data[prb$cc, ]
tb_ <- lapply(tauv, function(tu) qr_fit_rq(fml, db, tu)); ib <- lapply(tb_, function(r) qr_inference(r, "boot", 300, NULL, 0.05, 3, TRUE))
eqb <- qr_equality_wald(lapply(tb_, function(r) r$beta), lapply(ib, function(x) x$B), 2)
ok(isTRUE(eqb$ok) && eqb$p_value > 0.05, "engine: the bootstrap Wald equality test does not reject on the homogeneous fixture")
ana <- qr_equality_anova(fml, dd, tauv); anb <- qr_equality_anova(fml, db, tauv)
ok(isTRUE(ana$ok) && isTRUE(anb$ok) && ana$per$p_value[1] < 0.001 && anb$per$p_value[1] > 0.05, "engine: anova.rq agrees with the bootstrap test on both fixtures")
ok(isFALSE(qr_equality_wald(list(c(1, 2)), list(matrix(rnorm(20), 10)), 2)$ok), "engine: a single tau cannot be tested")
ok(identical(qr_min_n(0.5), 60L) && identical(qr_min_n(0.9), 300L) && identical(qr_min_n(0.1), 300L) && identical(qr_min_n(0.05), 600L), "engine: QR-01 threshold is 30 / min(tau, 1 - tau)")
ok(identical(qr_tau_key(0.5), "tau=0.5") && identical(qr_tau_key(0.25), "tau=0.25") && identical(qr_tau_name(0.5), "median") &&
     identical(qr_tau_name(0.9), "90th percentile") && identical(qr_tau_name(0.25), "25th percentile"), "engine: tau keys and names")
ok(isTRUE(all.equal(qr_parse_taus("0.9,0.1,0.5,0.5"), c(0.1, 0.5, 0.9))), "engine: tau parsing sorts and de-duplicates")
ok(identical(qr_wquantile(c(1, 2, 3, 4), c(1, 1, 1, 1), 0.5), 2) && identical(qr_wquantile(c(1, 2, 3, 4), c(1, 1, 1, 7), 0.5), 4), "engine: weighted quantile")
ok(!any(vapply(c("qreg_core.R", "qreg_qc.R", "qreg_report.R", "run_qreg.R"), function(f) any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, f), warn = FALSE))), logical(1))),
   "engine: every .R file of the module is ASCII only")
ok(!grepl("[^\x01-\x7F]", paste(readLines(file.path(here, "run_smoke_test.R"), warn = FALSE), collapse = "")), "engine: this test file is ASCII only")

# ---------------------------------------------------------------- Rplots -----
section("graphics device hygiene")
ok(!file.exists("Rplots.pdf") && !file.exists(file.path(START_WD, "Rplots.pdf")) && !file.exists(file.path(WS, "Rplots.pdf")),
   "no Rplots.pdf was left behind")

cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL))
if (FAIL > 0) { cat("Failures:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n"); quit(status = 1) }
quit(status = 0)
