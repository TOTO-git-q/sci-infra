#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `ordinal-regression` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh temporary
# directory outside the repository, drives the real command-line engine and
# asserts on READER-FACING artifacts (tables, drafted prose, the QC report, the
# effect table). A handful of engine-level checks source the core file directly.
#
# Platform-aware: the container has the brant package and native R does not.
# The Brant assertions therefore accept either the scientific result or the
# typed MS_MISSING_PACKAGE note, and the typed paths are additionally forced on
# both platforms through MEDSTAT_ORDINAL_SIMULATE_MISSING.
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
ENGINE <- file.path(SCRIPTS, "run_ordinal.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")
START_WD <- getwd()

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  if (isTRUE(cond)) { PASS <<- PASS + 1L; cat(sprintf("  ok   %s\n", what)) }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat(sprintf("  FAIL %s\n", what)) }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

WS <- file.path(tempdir(), sprintf("ordinal_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

run_engine <- function(args, sim_missing = NULL) {
  if (!is.null(sim_missing)) {
    prev <- Sys.getenv("MEDSTAT_ORDINAL_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_ORDINAL_SIMULATE_MISSING = sim_missing)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_ORDINAL_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_ORDINAL_SIMULATE_MISSING = prev)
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
  !any(file.exists(file.path(outdir, "tables", c("t_or_main.csv", "t_effect_table.csv")))) &&
    length(list.files(file.path(outdir, "draft"))) == 0
}

pkg_ok <- function(pkg) requireNamespace(pkg, quietly = TRUE)
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
cat(sprintf("packages : ordinal=%s MASS=%s nnet=%s survey=%s brant=%s emmeans=%s\n", pkg_ok("ordinal"),
            pkg_ok("MASS"), pkg_ok("nnet"), pkg_ok("survey"), pkg_ok("brant"), pkg_ok("emmeans")))

# ------------------------------------------------------------- fixtures ------
set.seed(20261004); n <- 2000
trt <- rbinom(n, 1, 0.5); age <- rnorm(n, 65, 10); sex <- sample(c("F", "M"), n, TRUE); nihss <- round(rnorm(n, 10, 4))
theta <- c(-2.5, -1.5, -0.7, 0, 0.8, 1.8)
# (a) proportional odds holds, true common OR 0.6 for treatment
lat <- log(0.6) * trt + 0.03 * (age - 65) + 0.05 * (nihss - 10) + rlogis(n)
y_a <- as.integer(cut(lat, c(-Inf, theta, Inf))) - 1L
fix_a <- data.frame(mrs = y_a, treatment = trt, age = round(age, 1), sex = sex, nihss = nihss)
utils::write.csv(fix_a, p("po.csv"), row.names = FALSE)
# (b) the age slope grows with the threshold: proportional odds is false for age
z <- (age - 65) / 10; bj <- seq(0, 0.9, length.out = 6)
Fm <- t(apply(sapply(1:6, function(j) plogis(theta[j] - log(0.6) * trt - bj[j] * z)), 1, cummax))
y_b <- rowSums(runif(n) > Fm)
fix_b <- data.frame(mrs = y_b, treatment = trt, age = round(age, 1), sex = sex, nihss = nihss)
utils::write.csv(fix_b, p("nonpo.csv"), row.names = FALSE)
# (c) three unordered categories; true RRR for treatment: Rehab 2.01, Death 0.61 (reference Home)
eta2 <- 0.3 + 0.7 * trt + 0.01 * (age - 65); eta3 <- -0.2 - 0.5 * trt + 0.03 * (age - 65)
pm <- cbind(1, exp(eta2), exp(eta3)); pm <- pm / rowSums(pm)
y_c <- apply(pm, 1, function(pr) sample(c("Home", "Rehab", "Death"), 1, prob = pr))
fix_c <- data.frame(dest = y_c, treatment = trt, age = round(age, 1), sex = sex)
utils::write.csv(fix_c, p("nominal.csv"), row.names = FALSE)
# (d) survey fixture
fix_d <- fix_a; fix_d$w <- runif(n, 0.5, 3); fix_d$strat <- sample(1:5, n, TRUE); fix_d$psu <- sample(1:6, n, TRUE)
utils::write.csv(fix_d, p("survey.csv"), row.names = FALSE)
# refusal / edge fixtures
fix_bin <- fix_a; fix_bin$mrs <- as.integer(fix_a$mrs >= 3)
utils::write.csv(fix_bin, p("binary.csv"), row.names = FALSE)
fix_sparse <- fix_a; idx6 <- which(fix_sparse$mrs == 6); fix_sparse$mrs[idx6[-(1:6)]] <- 5L
utils::write.csv(fix_sparse, p("sparse.csv"), row.names = FALSE)
fix_na <- fix_a; fix_na$age[sample(n, 150)] <- NA
utils::write.csv(fix_na, p("missing.csv"), row.names = FALSE)
fix_bad <- fix_a; fix_bad$mrs[1:5] <- 9L
utils::write.csv(fix_bad, p("undeclared.csv"), row.names = FALSE)
# a three-level categorical exposure
fix_cat <- fix_a; fix_cat$dose <- sample(c("low", "mid", "high"), n, TRUE)
fix_cat$mrs <- as.integer(cut(lat + c(low = 0, mid = -0.3, high = -0.6)[fix_cat$dose], c(-Inf, theta, Inf))) - 1L
utils::write.csv(fix_cat, p("catexp.csv"), row.names = FALSE)

LV <- "0,1,2,3,4,5,6"
LAB <- "mrs=Modified Rankin Scale at 90 days;treatment=Treatment;age=Age (years);sex=Sex;nihss=Baseline NIHSS;dest=Discharge destination;dose=Dose"
base <- function(data, out, extra = NULL, outcome = "mrs", levels = LV) {
  c("--data", p(data), "--outcome", outcome, if (!is.null(levels)) c("--outcome-levels", levels),
    "--labels", LAB, "--outdir", p(out), "--prefix", "t", extra)
}
tb <- function(out, f) file.path(p(out), "tables", paste0("t_", f))
dr <- function(out, f) file.path(p(out), "draft", paste0("t_", f))
qcf <- function(out) rd(file.path(p(out), "qc", "t_qc.csv"))
qc_trig <- function(out, code) { q <- qcf(out); isTRUE(q$triggered[q$code == code]) }

# ===================================================== (a) proportional odds ==
section("(a) proportional odds route (clm, polr cross-check)")
ra <- run_engine(base("po.csv", "a", c("--exposure", "treatment", "--model2", "age,sex", "--model3", "age,sex,nihss")))
ok(ra$status == 0, "(a) exits 0")
main_a <- rd(tb("a", "or_main.csv"))
ex_row <- main_a[main_a$var == "treatment", ]
ok(nrow(ex_row) == 1 && abs(ex_row$model3_ratio - 0.6) <= 0.15, sprintf("(a) recovered common OR %.3f within 0.6 +/- 0.15", ex_row$model3_ratio))
ok(ex_row$model3_ci_low < 0.6 && ex_row$model3_ci_high > 0.6 - 0.15, "(a) Wald CI is a sensible interval around the truth")
ok(all(c("model1_ratio", "model2_ratio", "model3_ratio") %in% names(main_a)), "(a) Model 1/2/3 progression columns present")
ok(is.na(main_a$model1_ratio[main_a$var == "age"]) && is.finite(main_a$model3_ratio[main_a$var == "age"]),
   "(a) a covariate absent from Model 1 is blank there and estimated in Model 3")
ok(all(c("treatment", "age", "sex", "nihss") %in% main_a$var) && main_a$var[1] == "treatment",
   "(a) exposure first, every Model 3 covariate has a row")
ok(has(tb("a", "or_main.md"), "Model 3 OR (95% CI)") && has(tb("a", "or_main.md"), "Treatment: 1 vs 0"),
   "(a) main table is labelled and reader-facing")
ok(!has(tb("a", "or_main.md"), "or_v0"), "(a) no internal column name leaks into the table")
diag_a <- rd(file.path(p("a"), "qc", "t_diagnostics.csv"))
dmax <- as.numeric(diag_a$value[diag_a$item == "engine_max_abs_log_odds_diff"])
ok(is.finite(dmax) && dmax <= 1e-4, sprintf("(a) clm and polr agree to %.1e on the log-odds (tolerance 1e-4)", dmax))
ok(!qc_trig("a", "OR-05") && !qc_trig("a", "OR-03"), "(a) OR-05 and OR-03 stay quiet")
po_a <- rd(tb("a", "po_test.csv"))
lrt_a <- po_a[grepl("Likelihood-ratio", po_a$test), ]
ok(nrow(lrt_a) == 4 && all(lrt_a$df == 5), "(a) a nominal-effect LRT with K-2 = 5 df for each of the 4 covariates")
ok(all(lrt_a$p_value >= 0.05), "(a) no covariate rejects proportional odds when it holds")
brant_ran <- any(po_a$test == "Brant test")
ok(brant_ran == pkg_ok("brant"), sprintf("(a) Brant rows present exactly when the brant package is (%s)", pkg_ok("brant")))
if (!brant_ran) ok(grepl("MS_MISSING_PACKAGE", slurp(file.path(p("a"), "qc", "t_diagnostics.csv")), fixed = TRUE),
                   "(a) typed MS_MISSING_PACKAGE note for the missing brant package")
ok(!file.exists(tb("a", "ppo.csv")), "(a) no partial PO table when nothing is flagged")
ok(has(dr("a", "methods.md"), "The proportional odds assumption was assessed with likelihood-ratio tests of nominal effects for each covariate; where it was violated, a partial proportional odds model was fitted."),
   "(a) Methods carries the standard proportional-odds sentence verbatim")
ok(has(dr("a", "results.md"), sprintf("common odds ratio of %.2f (95%% CI %.2f to %.2f", ex_row$model3_ratio, ex_row$model3_ci_low, ex_row$model3_ci_high)),
   "(a) Results quotes the fitted common odds ratio and interval exactly as in the table")
ok(has(dr("a", "results.md"), "No covariate showed evidence against proportional odds"), "(a) Results reports the clean PO check")
ok(has(dr("a", "methods.md"), "Reference categories were 0 for Treatment and F for Sex"), "(a) Methods names the reference categories using the labels")
ok(!grepl("or_v[0-9]|[a-z]_[a-z]", slurp(dr("a", "results.md"))), "(a) no snake_case identifier in the drafted Results")
pr_a <- rd(tb("a", "predicted_probs.csv"))
sums <- tapply(pr_a$probability, pr_a$exposure_value, sum)
ok(length(sums) == 2 && all(abs(sums - 1) < 1e-8), "(a) predicted probabilities sum to 1 within each exposure value")
ok(all(pr_a$ci_low <= pr_a$probability & pr_a$probability <= pr_a$ci_high), "(a) every predicted probability sits inside its delta-method interval")
ok(file.exists(file.path(p("a"), "figures", "t_forest.png")) && file.size(file.path(p("a"), "figures", "t_forest.png")) > 5000, "(a) forest figure written")
ok(file.exists(file.path(p("a"), "figures", "t_predicted_probs.png")) && file.size(file.path(p("a"), "figures", "t_predicted_probs.png")) > 5000,
   "(a) stacked predicted-probability figure written")
et_a <- rd(tb("a", "effect_table.csv"))
ok(all(c("term", "analysis_id", "estimate", "ci_low", "ci_high", "p_value", "n_unweighted", "design_df") %in% names(et_a)) &&
     all(et_a$effect_type == "OR") && all(et_a$n_unweighted == 2000), "(a) effect table uses canonical columns, OR, unweighted N")
val <- system2(RSCRIPT, c(shQuote(file.path(SHARED, "validate_effect_table_cli.R")), shQuote(tb("a", "effect_table.csv"))), stdout = TRUE, stderr = TRUE)
ok(any(grepl('"ok":true', paste(val, collapse = ""), fixed = TRUE)), "(a) the shared effect-table validator accepts the table")
ok(file.exists(file.path(p("a"), "provenance", "t_session_info.txt")) && file.exists(file.path(p("a"), "provenance", "t_resolved_spec.yml")) &&
     file.exists(file.path(p("a"), "provenance", "t_results.json")), "(a) provenance: session info, replayable spec, results JSON")
ok(all(c("code", "title", "triggered", "status", "severity", "blocking", "message", "source") %in% names(qcf("a"))) && nrow(qcf("a")) == 11,
   "(a) QC report lists OR-01..OR-11 with a source for each")
ok(all(nzchar(qcf("a")$source)), "(a) every QC rule carries a source line")

# ---- replay from the resolved spec
rs <- run_engine(c("--spec", file.path(p("a"), "provenance", "t_resolved_spec.yml"), "--outdir", p("a_replay")))
ok(rs$status == 0, "(a) --spec replay of the resolved spec exits 0")
et_r <- rd(file.path(p("a_replay"), "tables", "t_effect_table.csv"))
ok(nrow(et_r) == nrow(et_a) && isTRUE(all.equal(et_r$estimate, et_a$estimate, tolerance = 1e-10)), "(a) replay reproduces every estimate")

# ---- bootstrap intervals are seeded
b1 <- run_engine(base("po.csv", "b1", c("--exposure", "treatment", "--model3", "age,sex,nihss", "--pred-ci", "bootstrap", "--seed", "7")))
b2 <- run_engine(base("po.csv", "b2", c("--exposure", "treatment", "--model3", "age,sex,nihss", "--pred-ci", "bootstrap", "--seed", "7")))
pb1 <- rd(tb("b1", "predicted_probs.csv")); pb2 <- rd(tb("b2", "predicted_probs.csv"))
ok(b1$status == 0 && b2$status == 0 && identical(pb1$ci_low, pb2$ci_low), "(a) parametric bootstrap intervals reproduce under the same --seed")
ok(has(dr("b1", "methods.md"), "500 parametric bootstrap draws (seed 7)"), "(a) Methods states the bootstrap draw count and seed")

# ---- engine-level checks (source the core directly)
section("engine-level checks")
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(SHARED, "var_typing.R")); source(file.path(SHARED, "survey_design.R"))
  source(file.path(SCRIPTS, "ordinal_core.R"))
}))
spec <- list(outcome = "mrs", outcome_type = "ordinal", outcome_levels = strsplit(LV, ",")[[1]], exposure = "treatment",
             covars = c("age", "sex", "nihss"), categorical = character(0), predictor_ref = stats::setNames(character(0), character(0)))
prep <- or_prepare(fix_a, spec); dd <- prep$data[prep$cc, ]; ids <- prep$varmap$id; fml <- or_formula(ids)
r_clm <- or_fit_clm(fml, dd); r_polr <- or_fit_polr(fml, dd)
ok(max(abs(r_clm$beta - r_polr$beta)) < 1e-4, "engine: clm and polr coefficients agree below 1e-4")
sc <- or_scenarios(prep, spec, dd); X <- or_scenario_matrix(sc$newdata, ids)
pr_d <- or_predict_probs(r_clm, X, prep$levels)
cp <- predict(r_clm$fit, newdata = sc$newdata, type = "prob", se.fit = TRUE)
ok(max(abs(as.vector(t(cp$fit)) - pr_d$probability)) < 1e-6, "engine: predicted probabilities equal ordinal::predict(type = 'prob')")
ok(max(abs(as.vector(t(cp$se.fit)) - pr_d$se)) < 1e-5, "engine: delta-method SEs equal ordinal::predict(se.fit = TRUE)")
ok(all(abs(or_wald(0.5, 0.1, 0.05)$ci_low - exp(0.5 - 1.959964 * 0.1)) < 1e-6), "engine: Wald interval arithmetic")
ok(!any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "ordinal_core.R"), warn = FALSE))) &&
     !any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "run_ordinal.R"), warn = FALSE))) &&
     !any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "ordinal_qc.R"), warn = FALSE))) &&
     !any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "ordinal_report.R"), warn = FALSE))), "engine: every .R file is ASCII only")

# ============================================== (b) non-proportional covariate ==
section("(b) a covariate that violates proportional odds (OR-03, partial PO)")
rb <- run_engine(base("nonpo.csv", "b", c("--exposure", "treatment", "--model3", "age,sex,nihss")))
ok(rb$status == 0, "(b) exits 0")
ok(qc_trig("b", "OR-03"), "(b) OR-03 fires")
po_b <- rd(tb("b", "po_test.csv")); lrt_b <- po_b[grepl("Likelihood-ratio", po_b$test), ]
ok(lrt_b$p_value[lrt_b$variable == "Age (years)"] < 0.001, "(b) the nominal-effect LRT rejects proportional odds for age")
ok(lrt_b$p_value[lrt_b$variable == "Sex"] >= 0.05, "(b) and does not reject it for sex")
ok(file.exists(tb("b", "ppo.csv")), "(b) the partial proportional odds table is written")
ppo_b <- rd(tb("b", "ppo.csv"))
ok(all(ppo_b$variable == "Age (years)") && nrow(ppo_b) == 6, "(b) six threshold-specific rows, for the flagged covariate only")
ok(ppo_b$ratio[6] > ppo_b$ratio[1] + 0.05, sprintf("(b) threshold-specific OR for age rises across thresholds (%.3f to %.3f)", ppo_b$ratio[1], ppo_b$ratio[6]))
main_b <- rd(tb("b", "or_main.csv"))
ok(is.finite(main_b$model3_ratio[main_b$var == "age"]), "(b) the common OR is still reported: the PO model is never silently dropped")
ok(has(dr("b", "results.md"), "partial proportional odds model") && has(dr("b", "results.md"), "common odds ratio of"),
   "(b) Results reports the partial PO model alongside the common odds ratio")
ok(has(dr("b", "results.md"), "The proportional odds assumption was rejected for Age (years)"), "(b) Results names the violating covariate")
ok(has(tb("b", "ppo.md"), "1 or lower vs 2 or higher"), "(b) threshold splits are spelled out in the table")
# PPO ORs match independent logistic regressions on each split
g3 <- glm(I(fix_b$mrs > 2) ~ treatment + age + sex + nihss, data = fix_b, family = binomial)
ok(abs(ppo_b$ratio[3] - exp(coef(g3)["age"])) < 0.01, "(b) threshold-specific OR at 2|3 matches a direct logistic regression on that split")
et_b <- rd(tb("b", "effect_table.csv"))
ok(any(grepl("_ppo$", et_b$analysis_id)), "(b) PPO rows are carried in the effect table under their own analysis_id")

# ================================================= (c) multinomial / nominal ==
section("(c) multinomial route")
rc <- run_engine(base("nominal.csv", "c", c("--exposure", "treatment", "--model3", "age,sex", "--outcome-type", "nominal",
                                            "--reference-level", "Home"), outcome = "dest", levels = NULL))
ok(rc$status == 0, "(c) exits 0")
mc <- rd(tb("c", "or_main.csv"))
rr <- function(cat) mc$model3_ratio[mc$category == cat & mc$var == "treatment"]
ok(abs(rr("Rehab") - 2.01) < 0.35, sprintf("(c) RRR Rehab vs Home %.2f near the true 2.01", rr("Rehab")))
ok(abs(rr("Death") - 0.61) < 0.25, sprintf("(c) RRR Death vs Home %.2f near the true 0.61", rr("Death")))
ok(!"Home" %in% mc$category && all(c("Rehab", "Death") %in% mc$category), "(c) one block per non-reference category, none for the reference")
ok(has(dr("c", "methods.md"), "not odds ratios against all other categories combined"), "(c) Methods states RRR are not ORs against all other categories")
ok(has(dr("c", "methods.md"), "'Home' as the reference category"), "(c) Methods names the reference category")
ok(has(dr("c", "results.md"), "relative risk ratio of"), "(c) Results quotes relative risk ratios")
ok(has(tb("c", "or_main.md"), "RRR (95% CI)"), "(c) table header says RRR")
et_c <- rd(tb("c", "effect_table.csv"))
ok(all(et_c$effect_type == "other") && all(et_c$contrast == "multinomial_RRR") && all(et_c$stratum_var == "outcome_category"),
   "(c) effect table tags the rows as multinomial RRR by outcome category")
pr_c <- rd(tb("c", "predicted_probs.csv"))
ok(length(unique(pr_c$category)) == 3 && all(abs(tapply(pr_c$probability, pr_c$exposure_value, sum) - 1) < 1e-8),
   "(c) multinomial predicted probabilities cover three categories and sum to 1")
ok(!file.exists(tb("c", "po_test.csv")), "(c) no proportional odds test for a nominal outcome")
ok(file.exists(file.path(p("c"), "figures", "t_forest.png")), "(c) forest figure written (one panel per category)")
rc2 <- run_engine(base("nominal.csv", "c2", c("--exposure", "treatment", "--model3", "age,sex", "--outcome-type", "nominal"), outcome = "dest", levels = NULL))
ok(rc2$status == 0 && has(dr("c2", "methods.md"), "most frequent category"), "(c) default reference is the most frequent category, and Methods says so")

# ===================================================== (d) survey design ====
section("(d) survey-weighted proportional odds")
rd_ <- run_engine(base("survey.csv", "d", c("--exposure", "treatment", "--model3", "age,sex,nihss", "--weights", "w",
                                            "--svy-strata", "strat", "--svy-psu", "psu")))
ok(rd_$status == 0, "(d) exits 0")
et_d <- rd(tb("d", "effect_table.csv"))
ok(all(et_d$weighted == TRUE) && all(et_d$design_df == 25), "(d) effect table carries the design degrees of freedom (30 PSUs - 5 strata = 25)")
ok(all(et_d$test_name == "survey::svyolr"), "(d) estimated with survey::svyolr")
md <- rd(tb("d", "or_main.csv"))
ok(abs(md$model3_ratio[md$var == "treatment"] - 0.6) <= 0.15, "(d) design-based OR within 0.6 +/- 0.15")
ok(has(dr("d", "methods.md"), "design degrees of freedom (25)"), "(d) Methods states the design df")
ok(has(dr("d", "methods.md"), "complex survey design"), "(d) Methods carries the survey-weighting statement")
ok(qc_trig("d", "OR-09"), "(d) OR-09 records that the PO diagnostics are screening-only under a design")
ok(grepl("agree", qcf("d")$message[qcf("d")$code == "OR-05"], fixed = TRUE) && !qc_trig("d", "OR-05"), "(d) svyolr agrees with weighted clm on point estimates")
ok(has(tb("d", "or_main.md"), "design degrees of freedom (25)"), "(d) table footnote states the design df")
rd2 <- run_engine(base("survey.csv", "d2", c("--exposure", "treatment", "--model3", "age,sex", "--weights", "w", "--svy-strata", "strat")))
ok(rd2$status != 0 && grepl("MS_SURVEY_INCOMPLETE", rd2$text, fixed = TRUE), "(d) two of three survey flags: MS_SURVEY_INCOMPLETE")
rd3 <- run_engine(base("survey.csv", "d3", c("--exposure", "treatment", "--outcome-type", "nominal", "--weights", "w", "--svy-strata", "strat",
                                             "--svy-psu", "psu"), outcome = "mrs", levels = NULL))
ok(rd3$status != 0 && grepl("MS_NOT_IMPLEMENTED", rd3$text, fixed = TRUE), "(d) multinomial under a survey design: MS_NOT_IMPLEMENTED")
ok(grepl("unweighted", rd3$text, fixed = TRUE) && no_science(p("d3")), "(d) the refusal names the unweighted alternative and writes no scientific artifact")

# ================================================================ refusals ====
section("refusals and warnings")
r1 <- run_engine(base("binary.csv", "e1", c("--exposure", "treatment"), levels = "0,1"))
ok(r1$status != 0 && grepl("OR-01", r1$text, fixed = TRUE), "OR-01: a two-category outcome is refused")
ok(grepl("MS_QC_BLOCKED", r1$text, fixed = TRUE) && grepl("assoc-workflow", r1$text, fixed = TRUE), "OR-01: typed code and the pointer to assoc-workflow")
ok(no_science(p("e1")) && file.exists(file.path(p("e1"), "qc", "t_qc.csv")), "OR-01: no tables or drafts, only the QC record")
r1f <- run_engine(base("binary.csv", "e1f", c("--exposure", "treatment", "--force"), levels = "0,1"))
ok(r1f$status == 0 && isTRUE(qcf("e1f")$triggered[qcf("e1f")$code == "OR-01"]), "OR-01: --force runs and records the override")
r2 <- run_engine(base("po.csv", "e2", c("--exposure", "treatment"), levels = NULL))
ok(r2$status != 0 && grepl("MS_INVALID_PARAMETER", r2$text, fixed = TRUE) && grepl("outcome-levels", r2$text, fixed = TRUE),
   "OR-04: an ordinal run without --outcome-levels is refused MS_INVALID_PARAMETER")
ok(no_science(p("e2")), "OR-04: the refusal leaves no scientific artifact")
r3 <- run_engine(base("undeclared.csv", "e3", c("--exposure", "treatment")))
ok(r3$status != 0 && grepl("MS_INVALID_PARAMETER", r3$text, fixed = TRUE) && grepl("9", r3$text, fixed = TRUE), "OR-04: an observed value outside --outcome-levels is refused by name")
r4 <- run_engine(base("po.csv", "e4", c("--exposure", "treatment", "--model2", "age,sex,nihss", "--model3", "age,sex")))
ok(r4$status != 0 && grepl("nested", r4$text, fixed = TRUE), "OR-11: Model 2 not a subset of Model 3 is refused")
r5 <- run_engine(base("po.csv", "e5", c("--exposure", "treatment", "--bogus", "1")))
ok(r5$status != 0 && grepl("unknown flag", r5$text, fixed = TRUE), "an unknown flag is refused")
r6 <- run_engine(base("sparse.csv", "e6", c("--exposure", "treatment", "--model3", "age,sex")))
ok(r6$status == 0 && qc_trig("e6", "OR-02"), "OR-02: a category with fewer than 10 observations triggers the warning")
cnt6 <- rd(tb("e6", "outcome_distribution.csv"))
ok(nrow(cnt6) == 7 && min(cnt6$n) == 6, "OR-02: the sparse category is reported as it is, never collapsed")
ok(grepl("(n = 6)", qcf("e6")$message[qcf("e6")$code == "OR-02"], fixed = TRUE), "OR-02: the message gives the sparse count")
r7 <- run_engine(base("missing.csv", "e7", c("--exposure", "treatment", "--model3", "age,sex")))
ok(r7$status == 0 && qc_trig("e7", "OR-06"), "OR-06: complete-case exclusions are flagged")
ok(has(dr("e7", "methods.md"), "complete-case approach") && has(dr("e7", "methods.md"), "of 2000 participants excluded"), "OR-06: Methods states the exclusion count")
ok(has(tb("e7", "or_main.md"), "participants with complete data") , "OR-06: the table footnote states the analysed N")
ok(any(grepl("Help|--outcome-levels", run_engine(c("--help"))$text)) && run_engine(c("--help"))$status == 0, "--help exits 0 and documents --outcome-levels")
r8 <- run_engine(base("po.csv", "e8", c("--exposure", "treatment", "--labels", "mrs=Modified Rankin Scale at 90 days")))
ok(r8$status != 0 && grepl("more than once", r8$text, fixed = TRUE), "a repeated flag is a typed parse refusal")
r9 <- run_engine(c("--data", p("po.csv"), "--outcome", "mrs", "--outcome-levels", LV, "--exposure", "treatment", "--model3", "age", "--outdir", p("e9"), "--prefix", "t"))
ok(r9$status == 0 && qc_trig("e9", "OR-07"), "OR-07: a missing --labels is reported and does not block")
ok(has(dr("e9", "results.md"), "Treatment = 1 compared with 0") && has(tb("e9", "or_main.md"), "Treatment: 1 vs 0"), "OR-07: the fallback label is a tidied name, never the raw column")

# ============================================== dependency / platform paths ===
section("typed dependency paths (forced on both platforms)")
rp <- run_engine(base("po.csv", "f1", c("--exposure", "treatment", "--model3", "age,sex,nihss")), sim_missing = "ordinal")
ok(rp$status == 0, "ordinal missing: falls back to MASS::polr and exits 0")
ok(has(dr("f1", "methods.md"), "MASS::polr"), "ordinal missing: Methods says polr was the engine")
ok(grepl("polr", slurp(file.path(p("f1"), "qc", "t_diagnostics.csv")), fixed = TRUE), "ordinal missing: diagnostics record polr as the primary engine")
mf <- rd(tb("f1", "or_main.csv"))
ok(abs(mf$model3_ratio[mf$var == "treatment"] - ex_row$model3_ratio) < 1e-3, "ordinal missing: polr reproduces the clm odds ratio")
ok(qc_trig("f1", "OR-05") == FALSE, "ordinal missing: the missing second engine is stated, not flagged as a disagreement")
rbm <- run_engine(base("po.csv", "f2", c("--exposure", "treatment", "--model3", "age,sex,nihss")), sim_missing = "brant")
ok(rbm$status == 0, "brant missing: exits 0")
ok(grepl("MS_MISSING_PACKAGE", slurp(file.path(p("f2"), "qc", "t_diagnostics.csv")), fixed = TRUE), "brant missing: typed MS_MISSING_PACKAGE note in the diagnostics")
ok(!any(rd(tb("f2", "po_test.csv"))$test == "Brant test"), "brant missing: no Brant rows")
ok(has(dr("f2", "methods.md"), "Brant test was not computed"), "brant missing: Methods says so, no invented Brant result")
rn <- run_engine(base("nominal.csv", "f3", c("--exposure", "treatment", "--outcome-type", "nominal"), outcome = "dest", levels = NULL), sim_missing = "nnet")
ok(rn$status != 0 && grepl("MS_MISSING_PACKAGE", rn$text, fixed = TRUE), "nnet missing: typed MS_MISSING_PACKAGE refusal")
ok(no_science(p("f3")) && !dir.exists(file.path(p("f3"), "tables")), "nnet missing: no scientific artifact is written")
rpo <- run_engine(base("nonpo.csv", "f4", c("--exposure", "treatment", "--model3", "age,sex,nihss")), sim_missing = "ordinal")
ok(rpo$status == 0 && qc_trig("f4", "OR-03") && !file.exists(tb("f4", "ppo.csv")),
   "ordinal missing on a non-PO fixture: OR-03 fires (flagged or not assessed), no partial PO table is invented")
ok(has(dr("f4", "results.md"), "could not be fitted") || has(dr("f4", "results.md"), "could not be assessed"),
   "ordinal missing on a non-PO fixture: Results says what could not be done")

# ======================================== categorical exposure and Rplots =====
section("categorical exposure")
rcat <- run_engine(base("catexp.csv", "g", c("--exposure", "dose", "--model3", "age,sex", "--predictor-ref", "dose=low")))
ok(rcat$status == 0, "three-level exposure exits 0")
mg <- rd(tb("g", "or_main.csv"))
ok(sum(mg$var == "dose") == 2 && all(c("mid", "high") %in% mg$level[mg$var == "dose"]), "one OR per non-reference level of the exposure")
ok(mg$model3_ratio[mg$var == "dose" & mg$level == "high"] < 1, "the 'high' dose OR is below 1 (true effect is protective)")
ok(has(tb("g", "or_main.md"), "Dose: high vs low"), "labels and reference level appear in the row text")
ok(length(unique(rd(tb("g", "predicted_probs.csv"))$exposure_value)) == 3, "predicted probabilities cover all three exposure levels")

# ========================================= WP-M1: standardisation, trend, subgroups, E-values ==
section("WP-M1 fixtures")
set.seed(20261005); nh <- 1500
h_age <- round(rnorm(nh, 65, 10), 1); h_sex <- sample(c("F", "M"), nh, TRUE); h_unit <- sample(c("A", "B", "C"), nh, TRUE)
h_lvl <- sample(1:4, nh, TRUE, prob = c(0.35, 0.25, 0.25, 0.15))
draw3 <- function(e2, e3) {
  pm <- cbind(1, exp(e2), exp(e3)); pm <- pm / rowSums(pm)
  apply(pm, 1, function(pr) sample(c("Home", "Facility", "Died"), 1, prob = pr))
}
# (L) log-linear in the level, no heterogeneity
fixL <- data.frame(dest = draw3(0.3 + 0.35 * (h_lvl - 1) + 0.01 * (h_age - 65),
                                -0.2 - 0.5 * (h_lvl - 1) + 0.02 * (h_age - 65) + 0.2 * (h_sex == "M")),
                   lvl = h_lvl, age = h_age, sex = h_sex, unit = h_unit)
fixL$age[sample(nh, 30)] <- NA
# (N) clearly non-monotone in the level
fixN <- fixL
fixN$dest <- draw3(0.3 + 1.2 * (h_lvl == 2) - 0.8 * (h_lvl == 4) + 0.01 * (h_age - 65),
                   -0.2 - 1.3 * (h_lvl == 3) + 0.7 * (h_lvl == 2) + 0.02 * (h_age - 65))
# (H) the effect of the level is stronger in men
fixH <- fixL
fixH$dest <- draw3(0.3 + 0.1 * (h_lvl - 1) + 0.9 * (h_lvl - 1) * (h_sex == "M"),
                   -0.2 - 0.1 * (h_lvl - 1) - 0.7 * (h_lvl - 1) * (h_sex == "M") + 0.02 * (h_age - 65))
for (nm in c("L", "N", "H")) utils::write.csv(get(paste0("fix", nm)), p(sprintf("m1_%s.csv", nm)), row.names = FALSE)
# ordered outcome driven by the level, with a different slope in men
latp <- 0.4 * h_lvl + 0.02 * (h_age - 65) + 0.3 * (h_sex == "M") + rlogis(nh)
fixP <- data.frame(grade = as.integer(cut(latp, c(-Inf, 0.2, 0.9, 1.6, 2.3, Inf))) - 1L, lvl = h_lvl, age = h_age, sex = h_sex, unit = h_unit)
utils::write.csv(fixP, p("m1_P.csv"), row.names = FALSE)
LAB1 <- "dest=Discharge destination;grade=Grade;lvl=Mobility level;age=Age (years);sex=Sex;unit=Unit"
nomargs <- function(data, out, extra = NULL, exposure = "lvl", covs = "age,sex,unit") {
  c("--data", p(data), "--outcome", "dest", "--outcome-type", "nominal", "--reference-level", "Home", "--exposure", exposure,
    "--categorical", "lvl", "--model3", covs, "--labels", LAB1, "--outdir", p(out), "--prefix", "t", extra)
}
ordargs <- function(out, extra = NULL) {
  c("--data", p("m1_P.csv"), "--outcome", "grade", "--outcome-levels", "0,1,2,3,4", "--exposure", "lvl", "--categorical", "lvl",
    "--model3", "age,sex,unit", "--labels", LAB1, "--outdir", p(out), "--prefix", "t", extra)
}
hand_d <- function(d) { d <- d[complete.cases(d), ]; d$dest <- factor(d$dest, levels = c("Home", "Facility", "Died")); d$lvl_f <- factor(d$lvl); d }
mnfit <- function(f, d) nnet::multinom(f, data = d, trace = FALSE, maxit = 1000)

# ---------------------------------------------------------------- marginal ----
section("WP-M1 (1) marginal standardised probabilities")
rm0 <- run_engine(nomargs("m1_L.csv", "m0"))
rm1 <- run_engine(nomargs("m1_L.csv", "m1", c("--pred-standardize", "conditional")))
ok(rm0$status == 0 && rm1$status == 0 && identical(slurp(tb("m0", "predicted_probs.csv")), slurp(tb("m1", "predicted_probs.csv"))) &&
     identical(slurp(dr("m0", "results.md")), slurp(dr("m1", "results.md"))), "marginal: --pred-standardize conditional is identical to the default output")
rm2 <- run_engine(nomargs("m1_L.csv", "m2", c("--pred-standardize", "marginal")))
ok(rm2$status == 0, "marginal (delta): exits 0")
pm2 <- rd(tb("m2", "predicted_probs.csv"))
hd <- hand_d(fixL); hf <- mnfit(dest ~ lvl_f + age + sex + unit, hd)
hand_std <- t(sapply(1:4, function(k) { x <- hd; x$lvl_f <- factor(k, levels = levels(hd$lvl_f)); colMeans(predict(hf, newdata = x, type = "probs")) }))
mod_std <- sapply(1:4, function(k) sapply(c("Home", "Facility", "Died"), function(cn) pm2$probability[grepl(sprintf("= %d$", k), pm2$exposure_value) & pm2$category == cn]))
ok(max(abs(t(mod_std) - hand_std[, c("Home", "Facility", "Died")])) < 1e-5,
   sprintf("marginal: standardised probabilities equal an independent nnet::multinom + predict + mean (max diff %.1e)", max(abs(t(mod_std) - hand_std[, c("Home", "Facility", "Died")]))))
ok(all(abs(tapply(pm2$probability, pm2$exposure_value, sum) - 1) < 1e-8), "marginal: probabilities sum to 1 within each exposure level")
ok(all(pm2$ci_low >= 0 & pm2$ci_high <= 1 & pm2$ci_low <= pm2$probability & pm2$probability <= pm2$ci_high), "marginal (delta): intervals sit inside (0, 1) around the estimate")
pc0 <- rd(tb("m0", "predicted_probs.csv"))
ok(!isTRUE(all.equal(pc0$probability, pm2$probability)), "marginal: differs from the conditional table (it is a different estimand)")
ok(has(tb("m2", "predicted_probs.md"), "Marginally standardised probabilities") && has(dr("m2", "methods.md"), "marginally standardised") &&
     has(dr("m2", "results.md"), "After marginal standardisation"), "marginal: footnote, Methods and Results say the probabilities are marginally standardised")
ok(!has(dr("m2", "methods.md"), "held at its mean") && grepl("marginally standardised", qcf("m2")$title[qcf("m2")$code == "OR-10"], fixed = TRUE),
   "marginal: the conditional wording and the OR-10 conditional title are gone")
ok(nrow(qcf("m2")) == 11, "marginal (delta): QC report keeps the 11 default rules")
# bootstrap
rb1 <- run_engine(nomargs("m1_L.csv", "mb1", c("--pred-standardize", "marginal", "--pred-ci", "bootstrap", "--n-boot", "25", "--seed", "3")))
rb2 <- run_engine(nomargs("m1_L.csv", "mb2", c("--pred-standardize", "marginal", "--pred-ci", "bootstrap", "--n-boot", "25", "--seed", "3")))
ok(rb1$status == 0 && rb2$status == 0, "marginal bootstrap: exits 0")
pb1 <- rd(tb("mb1", "predicted_probs.csv")); pb2 <- rd(tb("mb2", "predicted_probs.csv"))
ok(identical(pb1$ci_low, pb2$ci_low) && identical(pb1$ci_high, pb2$ci_high), "marginal bootstrap: reproducible under the same --seed")
ok(all(c("n_boot", "n_boot_ok", "standardization") %in% names(pb1)) && all(pb1$n_boot == 25) && all(pb1$n_boot_ok >= 23),
   sprintf("marginal bootstrap: the converged-resample count is reported (%d of 25)", pb1$n_boot_ok[1]))
ok(all(pb1$ci_low <= pb1$probability + 0.05 & pb1$ci_high >= pb1$probability - 0.05) && all(pb1$ci_low < pb1$ci_high), "marginal bootstrap: percentile intervals bracket the point estimates")
ok(isTRUE(all.equal(pb1$probability, pm2$probability, tolerance = 1e-10)), "marginal bootstrap: point estimates are the same as without the bootstrap")
ok(has(dr("mb1", "methods.md"), "25 nonparametric bootstrap resamples") && !qc_trig("mb1", "OR-12") && nrow(qcf("mb1")) == 12,
   "marginal bootstrap: Methods states the resamples; OR-12 passes and is listed")
Sys.setenv(MEDSTAT_ORDINAL_SIMULATE_BOOT_FAIL = "0.2")
rbf <- run_engine(nomargs("m1_L.csv", "mbf", c("--pred-standardize", "marginal", "--pred-ci", "bootstrap", "--n-boot", "25", "--seed", "3")))
Sys.unsetenv("MEDSTAT_ORDINAL_SIMULATE_BOOT_FAIL")
pbf <- rd(tb("mbf", "predicted_probs.csv"))
ok(rbf$status == 0 && qc_trig("mbf", "OR-12") && all(is.na(pbf$ci_low)) && all(is.finite(pbf$probability)) && all(pbf$n_boot_ok == 20),
   "marginal bootstrap: below 90% converged (20 of 25), OR-12 refuses the interval and keeps the point estimates")
ok(has(dr("mbf", "results.md"), "After marginal standardisation") && !grepl("95% CI", sub(".*After marginal standardisation", "", slurp(dr("mbf", "results.md")))) ,
   "marginal bootstrap: a refused interval is not quoted in the Results")
ok(has(tb("mbf", "predicted_probs.md"), "refused"), "marginal bootstrap: the table footnote says the interval was refused")
# proportional odds route
rpo <- run_engine(ordargs("mpo", c("--pred-standardize", "marginal")))
ok(rpo$status == 0, "marginal (proportional odds): exits 0")
ppo_m <- rd(tb("mpo", "predicted_probs.csv"))
hp <- fixP; hp <- hp[complete.cases(hp), ]; hp$g <- factor(hp$grade, ordered = TRUE); hp$lvl_f <- factor(hp$lvl)
if (pkg_ok("ordinal")) {
  hfit <- ordinal::clm(g ~ lvl_f + age + sex + unit, data = hp)
  hstd <- t(sapply(1:4, function(k) { x <- hp; x$lvl_f <- factor(k, levels = levels(hp$lvl_f)); colMeans(predict(hfit, newdata = x[, c("lvl_f", "age", "sex", "unit")], type = "prob")$fit) }))
  mstd <- sapply(1:4, function(k) sapply(as.character(0:4), function(cn) ppo_m$probability[grepl(sprintf("= %d$", k), ppo_m$exposure_value) & ppo_m$category == cn]))
  ok(max(abs(t(mstd) - hstd)) < 1e-5, sprintf("marginal (proportional odds): equals ordinal::predict averaged over rows (max diff %.1e)", max(abs(t(mstd) - hstd))))
} else {
  ok(all(abs(tapply(ppo_m$probability, ppo_m$exposure_value, sum) - 1) < 1e-8), "marginal (proportional odds): probabilities sum to 1")
}
rpb <- run_engine(ordargs("mpob", c("--pred-standardize", "marginal", "--pred-ci", "bootstrap", "--n-boot", "20", "--seed", "2")))
ok(rpb$status == 0 && all(rd(tb("mpob", "predicted_probs.csv"))$n_boot == 20), "marginal bootstrap (proportional odds): refits and exits 0")
# survey: weighted average and delta interval; bootstrap refused
rsv <- run_engine(base("survey.csv", "msv", c("--exposure", "treatment", "--model3", "age,sex,nihss", "--weights", "w", "--svy-strata", "strat",
                                              "--svy-psu", "psu", "--pred-standardize", "marginal")))
ok(rsv$status == 0 && qc_trig("msv", "OR-09") && has(tb("msv", "predicted_probs.md"), "weighted by the survey weights"), "marginal (survey): weighted average with a design-based interval, exits 0")
rsvb <- run_engine(base("survey.csv", "msvb", c("--exposure", "treatment", "--model3", "age,sex,nihss", "--weights", "w", "--svy-strata", "strat",
                                                "--svy-psu", "psu", "--pred-standardize", "marginal", "--pred-ci", "bootstrap")))
ok(rsvb$status != 0 && grepl("MS_NOT_IMPLEMENTED", rsvb$text, fixed = TRUE) && no_science(p("msvb")), "marginal bootstrap under a survey design: typed MS_NOT_IMPLEMENTED, no scientific artifact")
rnb <- run_engine(nomargs("m1_L.csv", "mnb", c("--n-boot", "50")))
ok(rnb$status != 0 && grepl("MS_INVALID_PARAMETER", rnb$text, fixed = TRUE) && no_science(p("mnb")), "--n-boot without marginal bootstrap is refused (MS_INVALID_PARAMETER)")
rps <- run_engine(nomargs("m1_L.csv", "mps", c("--pred-standardize", "median")))
ok(rps$status != 0 && grepl("MS_INVALID_PARAMETER", rps$text, fixed = TRUE), "--pred-standardize accepts only conditional or marginal")

# -------------------------------------------------------------- trend test ----
section("WP-M1 (2) factor-versus-score trend test")
rt <- run_engine(nomargs("m1_L.csv", "t1", c("--trend-test", "--model2", "age")))
ok(rt$status == 0, "trend (nominal): exits 0")
tt <- rd(tb("t1", "trend_test.csv"))
f_cat <- mnfit(dest ~ lvl_f + age + sex + unit, hd); f_trd <- mnfit(dest ~ lvl + age + sex + unit, hd); f_nul <- mnfit(dest ~ age + sex + unit, hd)
t3 <- tt[tt$tier == "model3", ]
ok(all(abs(t3$lrt_departure_chisq - (f_trd$deviance - f_cat$deviance)) < 1e-5) && all(t3$lrt_departure_df == (4 - 2) * (3 - 1)),
   sprintf("trend (nominal): departure LRT equals the independent nnet deviance difference (%.4f on %d df)", t3$lrt_departure_chisq[1], t3$lrt_departure_df[1]))
ok(abs(t3$lrt_overall_chisq[1] - (f_nul$deviance - f_cat$deviance)) < 1e-5 && t3$lrt_overall_df[1] == 6 &&
     abs(t3$lrt_trend_chisq[1] - (f_nul$deviance - f_trd$deviance)) < 1e-5 && t3$lrt_trend_df[1] == 2, "trend (nominal): overall (6 df) and trend (2 df) LRTs equal the hand fits")
ok(all(abs(t3$ratio[match(c("Facility", "Died"), t3$category)] - exp(coef(f_trd)[c("Facility", "Died"), "lvl"])) < 1e-5),
   "trend (nominal): per-level score RRR equals the hand-fitted numeric-score coefficient")
ok(setequal(tt$tier, c("model1", "model2", "model3")) && length(unique(tt$n)) == 1 && tt$n[1] == nrow(hd), "trend: every tier reported on the same complete-case rows")
ok(has(tb("t1", "trend_test.md"), "Per-level RRR (95% CI)") && has(dr("t1", "methods.md"), "(4 - 2) x (3 - 1) = 4 degrees of freedom") &&
     has(dr("t1", "results.md"), "departure from a log-linear trend"), "trend (nominal): table, Methods and Results carry the test")
et_t <- rd(tb("t1", "effect_table.csv"))
ok(any(et_t$contrast == "trend_score_RRR") && all(grepl("_trend$", et_t$analysis_id[et_t$contrast == "trend_score_RRR"])) && sum(et_t$contrast == "trend_score_RRR") == 6,
   "trend: the per-level score ratios are carried in the effect table")
ok(!qc_trig("t1", "OR-13") && has(dr("t1", "results.md"), "no clear departure"), "trend: log-linear data does not trigger OR-13")
rtn <- run_engine(nomargs("m1_N.csv", "t2", c("--trend-test")))
tn <- rd(tb("t2", "trend_test.csv"))
ok(rtn$status == 0 && all(tn$lrt_departure_p[tn$tier == "model3"] < 0.001) && qc_trig("t2", "OR-13"), "trend: non-monotone data rejects log-linear trend and fires OR-13")
ok(has(dr("t2", "results.md"), "the level contrasts are therefore the primary result and the per-level ratio is a summary only"),
   "trend: Results says level contrasts are primary when the LRT rejects")
rtp <- run_engine(ordargs("t3", c("--trend-test")))
tp <- rd(tb("t3", "trend_test.csv"))
if (pkg_ok("ordinal")) {
  hf1 <- ordinal::clm(g ~ lvl_f + age + sex + unit, data = hp); hf2 <- ordinal::clm(g ~ lvl + age + sex + unit, data = hp)
  ok(rtp$status == 0 && abs(tp$lrt_departure_chisq[tp$tier == "model3"] - 2 * (as.numeric(logLik(hf1)) - as.numeric(logLik(hf2)))) < 1e-5 &&
       all(tp$lrt_departure_df == 2), "trend (proportional odds): departure LRT equals the hand clm fits on K - 2 = 2 df")
  ok(abs(tp$ratio[tp$tier == "model3"] - exp(coef(hf2)["lvl"])) < 1e-5, "trend (proportional odds): per-level OR equals the hand clm score coefficient")
} else {
  ok(rtp$status == 0 && all(tp$lrt_departure_df == 2), "trend (proportional odds): K - 2 = 2 df")
}
rtc <- run_engine(base("po.csv", "t4", c("--exposure", "age", "--trend-test")))
ok(rtc$status != 0 && grepl("MS_INVALID_PARAMETER", rtc$text, fixed = TRUE) && no_science(p("t4")), "trend: a continuous exposure is refused (MS_INVALID_PARAMETER)")
fixS <- fixL; fixS$lvl <- c("low", "mid", "high", "vhigh")[fixL$lvl]; utils::write.csv(fixS, p("m1_S.csv"), row.names = FALSE)
rto <- run_engine(nomargs("m1_S.csv", "t5", c("--trend-test")))
ok(rto$status != 0 && grepl("exposure-order", rto$text, fixed = TRUE) && no_science(p("t5")), "trend: non-numeric levels without --exposure-order are refused")
rto2 <- run_engine(nomargs("m1_S.csv", "t6", c("--trend-test", "--exposure-order", "low,mid,high,vhigh", "--predictor-ref", "lvl=low")))
tt6 <- rd(tb("t6", "trend_test.csv"))
ok(rto2$status == 0 && all(abs(tt6$ratio[tt6$tier == "model3"] - t3$ratio) < 1e-5) && all(abs(tt6$lrt_departure_chisq[tt6$tier == "model3"] - t3$lrt_departure_chisq) < 1e-4),
   "trend: a declared --exposure-order reproduces the numeric-coded result")
rtsv <- run_engine(base("survey.csv", "t7", c("--exposure", "treatment", "--model3", "age", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--trend-test")))
ok(rtsv$status != 0 && grepl("MS_NOT_IMPLEMENTED", rtsv$text, fixed = TRUE), "trend under a survey design: typed MS_NOT_IMPLEMENTED")

# --------------------------------------------------------------- subgroups ----
section("WP-M1 (2) subgroup interaction tests")
rs <- run_engine(nomargs("m1_H.csv", "s1", c("--subgroups", "sex,unit", "--exposure-order", "1,2,3,4")))
ok(rs$status == 0, "subgroups (nominal): exits 0")
hdH <- hand_d(fixH)
g0 <- mnfit(dest ~ lvl + age + unit + sex, hdH); g1 <- mnfit(dest ~ lvl + age + unit + sex + lvl:sex, hdH)
si <- rd(tb("s1", "subgroup_interaction.csv"))
ok(abs(si$lrt_chisq[si$subgroup == "sex"] - (g0$deviance - g1$deviance)) < 1e-4 && si$lrt_df[si$subgroup == "sex"] == (2 - 1) * (3 - 1),
   sprintf("subgroups (nominal): sex interaction LRT equals the hand nnet fits, df = (levels - 1) x (categories - 1) = 2 (P %.2g)", si$p_interaction[si$subgroup == "sex"]))
u0 <- mnfit(dest ~ lvl + age + sex + unit, hdH); u1 <- mnfit(dest ~ lvl + age + sex + unit + lvl:unit, hdH)
ok(abs(si$lrt_chisq[si$subgroup == "unit"] - (u0$deviance - u1$deviance)) < 1e-4 && si$lrt_df[si$subgroup == "unit"] == (3 - 1) * (3 - 1), "subgroups (nominal): unit interaction LRT, df = 4")
ok(si$p_interaction[si$subgroup == "sex"] < 0.001 && si$p_interaction[si$subgroup == "unit"] > 0.01, "subgroups: the planted sex heterogeneity is found and unit is not flagged")
ok(all(abs(si$p_bh - stats::p.adjust(si$p_interaction, "BH")) < 1e-12), "subgroups: BH adjustment across the subgroup variables")
ss <- rd(tb("s1", "subgroup_strata.csv"))
hF <- mnfit(dest ~ lvl + age + unit, hdH[hdH$sex == "F", ])
rF <- ss[ss$subgroup == "sex" & ss$level == "F", ]
ok(all(abs(rF$ratio[match(c("Facility", "Died"), rF$category)] - exp(coef(hF)[c("Facility", "Died"), "lvl"])) < 1e-4),
   "subgroups: within-stratum ratios equal the hand-fitted stratum models (stratifying variable removed from the adjustment)")
ok(nrow(ss) == (2 + 3) * 2 && all(ss$n_stratum[ss$subgroup == "sex"] > 0) && sum(ss$n_stratum[ss$subgroup == "sex" & ss$category == "Died"]) == nrow(hdH),
   "subgroups: one row per stratum and outcome category; strata partition the analysis rows")
ok(file.exists(file.path(p("s1"), "figures", "t_subgroup_forest.png")) && file.size(file.path(p("s1"), "figures", "t_subgroup_forest.png")) > 5000, "subgroups: forest figure written")
ok(has(dr("s1", "methods.md"), "Pre-specified subgroup analyses were performed by Sex and Unit") && has(dr("s1", "results.md"), "Benjamini-Hochberg adjusted") &&
     has(tb("s1", "subgroup_interaction.md"), "P (BH-adjusted)"), "subgroups: Methods, Results and table carry the BH-adjusted interaction P")
ok(qcf("s1")$status[qcf("s1")$code == "OR-14"] == "pass" && any(rd(tb("s1", "effect_table.csv"))$contrast == "subgroup_stratum_RRR"), "subgroups: OR-14 passes; stratum rows are in the effect table")
rsc <- run_engine(nomargs("m1_H.csv", "s2", c("--subgroups", "age")))
ok(rsc$status != 0 && grepl("MS_INVALID_PARAMETER", rsc$text, fixed = TRUE) && grepl("continuous", rsc$text, fixed = TRUE) && no_science(p("s2")),
   "subgroups: a continuous column is refused (MS_INVALID_PARAMETER), no scientific artifact")
rsm <- run_engine(nomargs("m1_H.csv", "s3", c("--subgroups", "nosuchcolumn")))
ok(rsm$status != 0 && grepl("MS_MISSING_COLUMNS", rsm$text, fixed = TRUE), "subgroups: an unknown column is MS_MISSING_COLUMNS")
rsx <- run_engine(nomargs("m1_H.csv", "s3b", c("--subgroups", "lvl")))
ok(rsx$status != 0 && grepl("MS_INVALID_PARAMETER", rsx$text, fixed = TRUE), "subgroups: the exposure cannot be a subgroup variable")
rsp <- run_engine(ordargs("s4", c("--subgroups", "sex")))
sp <- rd(tb("s4", "subgroup_interaction.csv"))
if (pkg_ok("ordinal")) {
  q0 <- ordinal::clm(g ~ lvl + age + unit + sex, data = transform(hp, lvl = as.numeric(as.character(lvl_f)))); q1 <- ordinal::clm(g ~ lvl + age + unit + sex + lvl:sex, data = transform(hp, lvl = as.numeric(as.character(lvl_f))))
  ok(rsp$status == 0 && abs(sp$lrt_chisq - 2 * (as.numeric(logLik(q1)) - as.numeric(logLik(q0)))) < 1e-4 && sp$lrt_df == 1, "subgroups (proportional odds): interaction LRT equals the hand clm fits on 1 df")
} else {
  ok(rsp$status == 0 && sp$lrt_df == 1, "subgroups (proportional odds): 1 df")
}
rssv <- run_engine(base("survey.csv", "s5", c("--exposure", "treatment", "--model3", "age", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--subgroups", "sex")))
ok(rssv$status != 0 && grepl("MS_NOT_IMPLEMENTED", rssv$text, fixed = TRUE), "subgroups under a survey design: typed MS_NOT_IMPLEMENTED")
# a sparse stratum is estimated, flagged and never silently dropped
fixSp <- fixH; fixSp$grp <- ifelse(seq_len(nh) <= 12, "tiny", "big"); utils::write.csv(fixSp, p("m1_Sp.csv"), row.names = FALSE)
rsp2 <- run_engine(nomargs("m1_Sp.csv", "s6", c("--subgroups", "grp"), covs = "age,sex"), NULL)
ok(rsp2$status == 0 && qc_trig("s6", "OR-14") && any(rd(tb("s6", "subgroup_strata.csv"))$level == "tiny"), "subgroups: a sparse stratum is kept, listed and flagged by OR-14")

# ----------------------------------------------------------------- E-values ---
section("WP-M1 (5) E-values")
re <- run_engine(nomargs("m1_L.csv", "e1", c("--sensitivity", "evalue", "--trend-test")))
ok(re$status == 0, "evalue (nominal): exits 0")
ev <- rd(tb("e1", "evalues.csv"))
cf <- function(e, l, h, rare) {
  cv <- function(x) if (rare) x else sqrt(x); inv <- function(x) ifelse(x < 1, 1 / x, x); E <- function(r) { r <- inv(r); r + sqrt(r * (r - 1)) }
  ee <- cv(e); ci <- if (cv(l) <= 1 && cv(h) >= 1) 1 else if (ee >= 1) E(cv(l)) else E(cv(h)); c(E(ee), ci)
}
chk <- t(mapply(cf, ev$estimate, ev$ci_low, ev$ci_high, ev$rare_assumed))
ok(nrow(ev) == 8 && all(abs(chk[, 1] - ev$evalue_point) < 1e-8) && all(abs(chk[, 2] - ev$evalue_ci) < 1e-8),
   "evalue: every E-value (point and CI limit) equals the VanderWeele-Ding closed form with the square-root conversion")
ok(all(ev$rare_assumed == FALSE) && any(ev$kind == "per-level score") && all(ev$evalue_ci >= 1) && all(ev$evalue_point >= ev$evalue_ci), "evalue: default is a common outcome; level contrasts and the per-level score are covered; CI limit never above the point E-value")
ok(has(dr("e1", "methods.md"), "square root") && has(dr("e1", "results.md"), "E-value") && has(tb("e1", "evalues.md"), "E-value (CI limit)") && qcf("e1")$status[qcf("e1")$code == "OR-15"] == "info",
   "evalue: Methods, Results, table and OR-15 state the conversion and the engine")
ev_main <- rd(tb("e1", "or_main.csv"))
ok(all(abs(ev$estimate[ev$kind == "level contrast" & ev$category == "Died" & ev$contrast == "4 vs 1"] - ev_main$model3_ratio[ev_main$var == "lvl" & ev_main$category == "Died" & ev_main$level == "4"]) < 1e-12),
   "evalue: the E-value rows quote the primary-model main-table estimates")
re2 <- run_engine(nomargs("m1_L.csv", "e2", c("--sensitivity", "evalue", "--trend-test")), sim_missing = "EValue")
ev2 <- rd(tb("e2", "evalues.csv"))
ok(re2$status == 0 && has(dr("e2", "methods.md"), "computed with closed form") && all(abs(ev2$evalue_point - ev$evalue_point) < 1e-8) && all(abs(ev2$evalue_ci - ev$evalue_ci) < 1e-8),
   "evalue: with the EValue package unavailable the closed form gives the same numbers, and the Methods says which ran")
re3 <- run_engine(nomargs("m1_L.csv", "e3", c("--sensitivity", "evalue", "--outcome-rare", "true")))
ev3 <- rd(tb("e3", "evalues.csv"))
ok(re3$status == 0 && all(ev3$rare_assumed == TRUE) && all(ev3$evalue_point >= ev[ev$kind == "level contrast", "evalue_point"] - 1e-12) && has(dr("e3", "methods.md"), "declared rare"),
   "evalue: --outcome-rare true uses the odds ratio itself and gives larger E-values than the square root")
rer <- run_engine(nomargs("m1_L.csv", "e4", c("--outcome-rare", "true")))
ok(rer$status != 0 && grepl("MS_INVALID_PARAMETER", rer$text, fixed = TRUE), "--outcome-rare without --sensitivity evalue is refused")
rep_ <- run_engine(ordargs("e5", c("--sensitivity", "evalue")))
ok(rep_$status == 0 && nrow(rd(tb("e5", "evalues.csv"))) == 3 && grepl("heuristic", qcf("e5")$message[qcf("e5")$code == "OR-15"], fixed = TRUE), "evalue (proportional odds): runs, with the heuristic caveat in OR-15")
rsens <- run_engine(nomargs("m1_L.csv", "e6", c("--sensitivity", "trim")))
ok(rsens$status != 0 && grepl("MS_INVALID_PARAMETER", rsens$text, fixed = TRUE), "--sensitivity accepts only evalue")

# ------------------------------------------------- combined run and replay -----
section("WP-M1 combined run, replay, default untouched")
rall <- run_engine(nomargs("m1_H.csv", "x1", c("--pred-standardize", "marginal", "--pred-ci", "bootstrap", "--n-boot", "20", "--trend-test", "--subgroups", "sex",
                                               "--sensitivity", "evalue", "--exposure-order", "1,2,3,4")))
ok(rall$status == 0 && nrow(qcf("x1")) == 15 && all(file.exists(file.path(p("x1"), "tables", paste0("t_", c("trend_test.csv", "subgroup_strata.csv", "subgroup_interaction.csv", "evalues.csv", "effect_table.csv"))))),
   "combined: every optional table is written and the QC report lists OR-01..OR-15")
val1 <- system2(RSCRIPT, c(shQuote(file.path(SHARED, "validate_effect_table_cli.R")), shQuote(tb("x1", "effect_table.csv"))), stdout = TRUE, stderr = TRUE)
ok(any(grepl('"ok":true', paste(val1, collapse = ""), fixed = TRUE)), "combined: the shared effect-table validator accepts the extended effect table")
rrp <- run_engine(c("--spec", file.path(p("x1"), "provenance", "t_resolved_spec.yml"), "--outdir", p("x1_replay")))
e1a <- rd(tb("x1", "effect_table.csv")); e1b <- rd(tb("x1_replay", "effect_table.csv"))
ok(rrp$status == 0 && nrow(e1a) == nrow(e1b) && isTRUE(all.equal(e1a$estimate, e1b$estimate, tolerance = 1e-10)) &&
     identical(rd(tb("x1", "predicted_probs.csv"))$ci_low, rd(tb("x1_replay", "predicted_probs.csv"))$ci_low), "combined: --spec replay of the resolved spec reproduces estimates and the seeded bootstrap interval")
ok(has(file.path(p("x1"), "qc", "t_diagnostics.csv"), "n_boot_ok") && has(file.path(p("x1"), "provenance", "t_results.json"), "subgroup_interaction") ||
     !requireNamespace("jsonlite", quietly = TRUE), "combined: diagnostics and results.json record the extension results")
ok(grepl("--pred-standardize", run_engine("--help")$text, fixed = TRUE) && grepl("--trend-test", run_engine("--help")$text, fixed = TRUE) && grepl("--subgroups", run_engine("--help")$text, fixed = TRUE) &&
     grepl("--sensitivity", run_engine("--help")$text, fixed = TRUE), "--help documents the new flags")
ok(!any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "ordinal_core.R"), warn = FALSE))) && !any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "ordinal_report.R"), warn = FALSE))) &&
     !any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "run_ordinal.R"), warn = FALSE))) && !any(grepl("[^\x01-\x7F]", readLines(file.path(SCRIPTS, "ordinal_qc.R"), warn = FALSE))), "WP-M1: every .R file is still ASCII only")

# ---------------------------------------------------------------- Rplots -----
section("graphics device hygiene")
ok(!file.exists("Rplots.pdf") && !file.exists(file.path(START_WD, "Rplots.pdf")) && !file.exists(file.path(WS, "Rplots.pdf")),
   "no Rplots.pdf was left behind")

cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL))
if (FAIL > 0) { cat("Failures:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n"); quit(status = 1) }
quit(status = 0)
