#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `dta-meta` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh temporary
# directory outside the repository, drives the real command-line engine and
# asserts on READER-FACING artifacts (tables, drafted prose, the QC report, the
# effect table). A handful of engine-level checks source the core file directly.
#
# Platform-aware: the container has the mada package and native R does not. The
# mada-specific assertions accept either the scientific result or the typed
# glmer-primary route, and both routes are additionally forced on both platforms
# through MEDSTAT_DTAMETA_SIMULATE_MISSING. A missing lme4 must give a typed
# MS_MISSING_PACKAGE refusal with nothing written.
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
ENGINE <- file.path(SCRIPTS, "run_dtameta.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")
START_WD <- getwd()

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  if (isTRUE(cond)) { PASS <<- PASS + 1L; cat(sprintf("  ok   %s\n", what)) }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat(sprintf("  FAIL %s\n", what)) }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

WS <- file.path(tempdir(), sprintf("dtameta_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

run_engine <- function(args, sim_missing = NULL) {
  if (!is.null(sim_missing)) {
    prev <- Sys.getenv("MEDSTAT_DTAMETA_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_DTAMETA_SIMULATE_MISSING = sim_missing)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_DTAMETA_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_DTAMETA_SIMULATE_MISSING = prev)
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
pkg_ok <- function(pkg) requireNamespace(pkg, quietly = TRUE)
tb <- function(out, f) file.path(p(out), "tables", paste0("t_", f))
dr <- function(out, f) file.path(p(out), "draft", paste0("t_", f))
qcf <- function(out) rd(file.path(p(out), "qc", "t_qc.csv"))
qc_trig <- function(out, code) { q <- qcf(out); isTRUE(q$triggered[q$code == code]) }
diag_val <- function(out, item) {
  f <- file.path(p(out), "qc", "t_diagnostics.csv")
  if (!file.exists(f)) return(NA_character_)
  d <- rd(f); d$value[d$item == item]
}
no_science <- function(out) {
  length(list.files(file.path(p(out), "tables"))) == 0 && length(list.files(file.path(p(out), "draft"))) == 0 &&
    length(list.files(file.path(p(out), "figures"))) == 0
}
base <- function(data, out, extra = NULL) c("--data", p(data), "--outdir", p(out), "--prefix", "t", extra)

cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
cat(sprintf("packages : lme4=%s mada=%s ggplot2=%s yaml=%s MASS=%s\n", pkg_ok("lme4"), pkg_ok("mada"),
            pkg_ok("ggplot2"), pkg_ok("yaml"), pkg_ok("MASS")))
HAVE_MADA <- pkg_ok("mada")

# ------------------------------------------------------------- fixtures ------
set.seed(20261004); K <- 12
Sg <- matrix(c(0.25, -0.4 * 0.25, -0.4 * 0.25, 0.25), 2)
th <- MASS::mvrnorm(K, c(1.8, 2.2), Sg)               # truth: logit-sens 1.8, logit-spec 2.2, SD 0.5, rho -0.4
nd <- round(runif(K, 60, 250)); nn <- round(runif(K, 80, 300))
tp <- rbinom(K, nd, plogis(th[, 1])); tn <- rbinom(K, nn, plogis(th[, 2]))
fixA <- data.frame(study = paste0("Study ", LETTERS[1:K]), year = 2008 + seq_len(K), tp = tp, fp = nn - tn,
                   fn = nd - tp, tn = tn, setting = rep(c("Hospital", "Community"), K / 2), stringsAsFactors = FALSE)
utils::write.csv(fixA, p("a12.csv"), row.names = FALSE)
# (b) three studies: DM-01
utils::write.csv(fixA[1:3, c("study", "tp", "fp", "fn", "tn")], p("b3.csv"), row.names = FALSE)
# (c) threshold effect: sensitivity and false-positive rate move together with the cut-off
set.seed(7); Kc <- 10; tt <- seq(-1.5, 1.5, length.out = Kc)
ls_c <- 1.6 + 0.9 * tt + rnorm(Kc, 0, 0.1); lf_c <- -2.2 + 1.0 * tt + rnorm(Kc, 0, 0.1)
ndc <- rep(200, Kc); nnc <- rep(300, Kc)
tpc <- round(ndc * plogis(ls_c)); fpc <- round(nnc * plogis(lf_c))
fixC <- data.frame(study = paste0("Cut ", seq_len(Kc)), tp = tpc, fp = fpc, fn = ndc - tpc, tn = nnc - fpc,
                   threshold = round(tt * 10 + 50), stringsAsFactors = FALSE)
utils::write.csv(fixC, p("c_threshold.csv"), row.names = FALSE)
# (d) zero cells
fixD <- fixA[, c("study", "tp", "fp", "fn", "tn")]
fixD$tn[3] <- fixD$tn[3] + fixD$fp[3]; fixD$fp[3] <- 0L
fixD$tp[5] <- fixD$tp[5] + fixD$fn[5]; fixD$fn[5] <- 0L
utils::write.csv(fixD, p("d_zero.csv"), row.names = FALSE)
# (e) eight studies with a covariate: DM-04; one covariate value missing: DM-09
fixE <- fixA[1:8, c("study", "tp", "fp", "fn", "tn", "setting")]; fixE$setting[2] <- NA
utils::write.csv(fixE, p("e8.csv"), row.names = FALSE)
# refusal fixtures
fixNeg <- fixA[, c("study", "tp", "fp", "fn", "tn")]; fixNeg$fp[2] <- -1L
utils::write.csv(fixNeg, p("neg.csv"), row.names = FALSE)
utils::write.csv(fixA[, c("study", "tp", "fp", "fn")], p("nocol.csv"), row.names = FALSE)
fixTri <- fixA[, c("study", "tp", "fp", "fn", "tn", "setting")]; fixTri$setting[1:4] <- "Clinic"
utils::write.csv(fixTri, p("tri.csv"), row.names = FALSE)
fixDup <- fixA[, c("study", "tp", "fp", "fn", "tn")]; fixDup$study[2] <- fixDup$study[1]
utils::write.csv(fixDup, p("dup.csv"), row.names = FALSE)
fixNoDis <- fixA[, c("study", "tp", "fp", "fn", "tn")]; fixNoDis$tp[4] <- 0L; fixNoDis$fn[4] <- 0L
utils::write.csv(fixNoDis, p("nodis.csv"), row.names = FALSE)

LAB <- "index_test=Rapid antigen test;target_condition=influenza;setting=Care setting"

# ===================================== (a) default engine, covariate, drafts ==
section("(a) twelve simulated studies: default engine with a meta-regression")
ra <- run_engine(base("a12.csv", "a", c("--covariate", "setting", "--labels", LAB)))
ok(ra$status == 0, "(a) exits 0")
eng_a <- diag_val("a", "primary_engine")
ok(eng_a == (if (HAVE_MADA) "mada" else "glmer"), sprintf("(a) auto engine is %s on this platform", eng_a))
ok(diag_val("a", "second_engine") == (if (HAVE_MADA) "lme4::glmer" else "none"), "(a) the other engine is run as cross-check whenever available")
pool_a <- rd(tb("a", "pooled.csv"))
ok(nrow(pool_a) == 5 && all(c("Pooled sensitivity", "Pooled specificity", "Positive likelihood ratio",
                              "Negative likelihood ratio", "Diagnostic odds ratio") %in% pool_a$measure), "(a) pooled table has the five measures")
prov_a <- if (file.exists(file.path(p("a"), "provenance", "t_results.json")) && pkg_ok("jsonlite"))
  jsonlite::fromJSON(file.path(p("a"), "provenance", "t_results.json")) else NULL
ls_hat <- qlogis(pool_a$estimate[1]); lp_hat <- qlogis(pool_a$estimate[2])
ok(abs(ls_hat - 1.8) <= 0.3 && abs(lp_hat - 2.2) <= 0.3,
   sprintf("(a) recovered pooled logit-sens %.2f and logit-spec %.2f within 0.3 of 1.8 / 2.2 (primary engine)", ls_hat, lp_hat))
ok(all(pool_a$ci_low <= pool_a$estimate & pool_a$estimate <= pool_a$ci_high), "(a) every estimate sits inside its interval")
ok(pool_a$pi_low[1] < pool_a$ci_low[1] && pool_a$pi_high[1] > pool_a$ci_high[1] &&
     pool_a$pi_low[2] < pool_a$ci_low[2] && pool_a$pi_high[2] > pool_a$ci_high[2], "(a) prediction intervals are wider than confidence intervals")
ok(abs(pool_a$estimate[3] - pool_a$estimate[1] / (1 - pool_a$estimate[2])) < 1e-9 &&
     abs(pool_a$estimate[4] - (1 - pool_a$estimate[1]) / pool_a$estimate[2]) < 1e-9 &&
     abs(pool_a$estimate[5] - pool_a$estimate[3] / pool_a$estimate[4]) < 1e-8, "(a) LR+, LR- and DOR are derived from the pooled sensitivity and specificity (DOR = LR+/LR-)")
dmax <- as.numeric(diag_val("a", "engine_max_abs_logit_diff"))
ok(!HAVE_MADA || (is.finite(dmax) && dmax <= 0.05), sprintf("(a) mada and glmer agree on the pooled logits (max abs diff %s, tolerance 0.05)", diag_val("a", "engine_max_abs_logit_diff")))
ok(!qc_trig("a", "DM-05") && !qc_trig("a", "DM-01") && !qc_trig("a", "DM-02") && !qc_trig("a", "DM-03"), "(a) DM-01, DM-02, DM-03 and DM-05 stay quiet")
var_a <- rd(tb("a", "variance_components.csv"))
rho_a <- var_a$estimate[grepl("Correlation", var_a$parameter)]
ok(is.finite(rho_a) && rho_a < 0 && rho_a >= -1, sprintf("(a) between-study correlation is negative as simulated (%.2f)", rho_a))
ok(all(var_a$estimate[1:2] > 0) && abs(var_a$estimate[3]^2 - var_a$estimate[1]) < 1e-8, "(a) variance components are positive and consistent with the SDs")
ok(all(c("Lambda", "Theta", "beta") %in% sub(".*\\((\\w+)\\).*", "\\1", var_a$parameter[6:8])), "(a) HSROC-equivalent parameters are tabulated")
ok(file.exists(file.path(p("a"), "figures", "t_sroc.png")) && file.size(file.path(p("a"), "figures", "t_sroc.png")) > 5000, "(a) SROC figure written")
ok(file.exists(file.path(p("a"), "figures", "t_forest.png")) && file.size(file.path(p("a"), "figures", "t_forest.png")) > 5000, "(a) paired forest figure written")
st_a <- rd(tb("a", "studies.csv"))
ok(nrow(st_a) == K && all(st_a$sens_ci_low <= st_a$sensitivity & st_a$sensitivity <= st_a$sens_ci_high), "(a) study table has one row per study with valid intervals")
ok(abs(st_a$sensitivity[1] - fixA$tp[1] / (fixA$tp[1] + fixA$fn[1])) < 1e-9, "(a) uncorrected study sensitivity equals tp / (tp + fn)")
th_a <- rd(tb("a", "threshold_effect.csv"))
ok(nrow(th_a) == 1 && is.finite(th_a$rho) && !isTRUE(th_a$flagged), "(a) threshold-effect table: one Spearman row, not flagged")
mr_a <- rd(tb("a", "metaregression.csv"))
ok(nrow(mr_a) == 2 && all(mr_a$measure == c("Sensitivity", "Specificity")) && all(mr_a$p_value >= 0 & mr_a$p_value <= 1), "(a) meta-regression reports sensitivity and specificity with a P value each")
ok(all(mr_a$reference_group == "Community") && all(mr_a$comparison_group == "Hospital"), "(a) covariate reference is the first level in sorted order")
ok(is.finite(mr_a$p_joint_both_equations[1]), "(a) joint Wald test of both covariate coefficients present")
ok(as.numeric(diag_val("a", "metareg_engine_max_abs_log_or_diff")) < 0.1 || !HAVE_MADA, "(a) meta-regression coefficients agree across engines")
ok(has(tb("a", "metaregression.md"), "Care setting = Hospital (95% CI)"), "(a) meta-regression table uses the supplied covariate label")
meth <- slurp(dr("a", "methods.md")); resu <- slurp(dr("a", "results.md"))
ok(grepl("bivariate random-effects model", meth, fixed = TRUE) && grepl("Reitsma", meth, fixed = TRUE) && grepl("Chu and Cole", meth, fixed = TRUE),
   "(a) Methods names the bivariate model and both source papers")
ok(grepl("hierarchical summary receiver operating characteristic (HSROC) curve", meth, fixed = TRUE) &&
     grepl("confidence region", meth, fixed = TRUE) && grepl("prediction region", meth, fixed = TRUE), "(a) Methods describes the HSROC curve with confidence and prediction regions")
ok(grepl("I-squared", meth, fixed = TRUE) && grepl("not appropriate", meth, fixed = TRUE), "(a) Methods states that I-squared is not appropriate")
ok(grepl("No study had a zero cell", meth, fixed = TRUE), "(a) Methods reports the absence of zero cells")
ok(grepl("1,000 parametric draws", meth, fixed = TRUE) && grepl("seed 20250813", meth, fixed = TRUE), "(a) Methods states the simulation size and seed")
ok(grepl(sprintf("pooled sensitivity of Rapid antigen test was %.2f (95%% CI %.2f to %.2f)", pool_a$estimate[1], pool_a$ci_low[1], pool_a$ci_high[1]), resu, fixed = TRUE),
   "(a) Results quotes the pooled sensitivity exactly as in the table")
ok(grepl(sprintf("diagnostic odds ratio %.2f (95%% CI %.2f to %.2f)", pool_a$estimate[5], pool_a$ci_low[5], pool_a$ci_high[5]), resu, fixed = TRUE),
   "(a) Results quotes the diagnostic odds ratio exactly as in the table")
ok(grepl("12 studies", resu, fixed = TRUE) && grepl(format(sum(fixA$tp, fixA$fp, fixA$fn, fixA$tn), big.mark = ","), resu, fixed = TRUE), "(a) Results quotes the study and participant counts")
ok(grepl("meta-regression on Care setting", resu, fixed = TRUE), "(a) Results reports the meta-regression with the covariate label")
ok(!grepl("[a-z]+_[a-z]+", resu) && !grepl("[a-z]+_[a-z]+", sub("lme4::glmer\\(\\)|mada::reitsma\\(\\)", "", meth)), "(a) no snake_case identifier in the drafted prose")
et_a <- rd(tb("a", "effect_table.csv"))
ok(all(c("term", "analysis_id", "estimate", "ci_low", "ci_high", "p_value", "n_unweighted", "design_df", "row_role") %in% names(et_a)), "(a) effect table uses canonical columns")
ok(all(c("sensitivity", "specificity", "lr_pos", "lr_neg", "dor", "OR") %in% et_a$effect_type), "(a) effect table carries sensitivity, specificity, LR+, LR-, DOR and the meta-regression OR")
ok(sum(et_a$row_role == "pooled", na.rm = TRUE) == 5 && sum(et_a$row_role == "study", na.rm = TRUE) == 2 * K, "(a) effect table separates pooled rows (5) from per-study rows (24)")
val <- system2(RSCRIPT, c(shQuote(file.path(SHARED, "validate_effect_table_cli.R")), shQuote(tb("a", "effect_table.csv"))), stdout = TRUE, stderr = TRUE)
ok(any(grepl('"ok":true', paste(val, collapse = ""), fixed = TRUE)), "(a) the shared effect-table validator accepts the table")
ok(file.exists(file.path(p("a"), "provenance", "t_session_info.txt")) && file.exists(file.path(p("a"), "provenance", "t_resolved_spec.yml")) &&
     file.exists(file.path(p("a"), "provenance", "t_results.json")), "(a) provenance: session info, replayable spec, results JSON")
ok(nrow(qcf("a")) == 10 && all(sprintf("DM-%02d", 1:10) %in% qcf("a")$code) && all(nzchar(qcf("a")$source)), "(a) QC report lists DM-01..DM-10, each with a source")
ok(has(file.path(p("a"), "qc", "t_qc.md"), "I-squared is not reported"), "(a) QC report carries the DM-07 I-squared statement")

# ---- replay from the resolved spec: same seed, same numbers
rs <- run_engine(c("--spec", file.path(p("a"), "provenance", "t_resolved_spec.yml"), "--outdir", p("a_replay")))
ok(rs$status == 0, "(a) --spec replay of the resolved spec exits 0")
pool_r <- rd(tb("a_replay", "pooled.csv"))
ok(isTRUE(all.equal(pool_r$ci_low, pool_a$ci_low, tolerance = 1e-10)) && isTRUE(all.equal(pool_r$estimate, pool_a$estimate, tolerance = 1e-10)),
   "(a) replay reproduces every estimate and the simulated likelihood-ratio intervals (same seed)")

# ============================== (b) glmer-primary route (forced everywhere) ==
section("(b) glmer-primary route (mada declared missing)")
rb <- run_engine(base("a12.csv", "b", c("--labels", LAB)), sim_missing = "mada")
ok(rb$status == 0, "(b) exits 0 with mada declared missing")
ok(diag_val("b", "primary_engine") == "glmer" && diag_val("b", "second_engine") == "none", "(b) glmer is primary and no second engine is available")
ok(has(dr("b", "methods.md"), "The mada package (mada::reitsma()) was not used because it is not installed in this R"), "(b) Methods says the glmer engine is primary and why")
ok(!has(dr("b", "methods.md"), "mada 0."), "(b) the software sentence does not list mada")
pool_b <- rd(tb("b", "pooled.csv"))
ok(abs(qlogis(pool_b$estimate[1]) - 1.8) <= 0.3 && abs(qlogis(pool_b$estimate[2]) - 2.2) <= 0.3, "(b) glmer engine recovers logit-sens 1.8 and logit-spec 2.2 within 0.3")
ok(!file.exists(tb("b", "metaregression.csv")), "(b) no meta-regression table without --covariate")
rb2 <- run_engine(base("a12.csv", "b2", c("--engine", "glmer")))
ok(rb2$status == 0 && diag_val("b2", "primary_engine") == "glmer", "(b) --engine glmer pins the exact binomial engine")
ok(!HAVE_MADA || diag_val("b2", "second_engine") == "mada::reitsma", "(b) --engine glmer still cross-checks against mada when it is installed")
rb3 <- run_engine(base("a12.csv", "b3x", c("--engine", "mada")), sim_missing = "mada")
ok(rb3$status != 0 && grepl("MS_MISSING_PACKAGE", rb3$text, fixed = TRUE) && !dir.exists(p("b3x")), "(b) --engine mada without mada: typed MS_MISSING_PACKAGE, nothing written")
rb4 <- run_engine(base("a12.csv", "b4x"), sim_missing = "lme4")
ok(rb4$status != 0 && grepl("MS_MISSING_PACKAGE", rb4$text, fixed = TRUE) && !dir.exists(p("b4x")), "(b) lme4 missing: typed MS_MISSING_PACKAGE, nothing written")

# ====================================================== (c) three studies ====
section("(c) three studies: DM-01")
rc <- run_engine(base("b3.csv", "c3"))
ok(rc$status != 0 && grepl("MS_QC_BLOCKED", rc$text, fixed = TRUE) && grepl("DM-01", rc$text, fixed = TRUE), "(c) three studies are refused with MS_QC_BLOCKED / DM-01")
ok(no_science("c3"), "(c) no scientific artifact is written on refusal")
ok(qc_trig("c3", "DM-01") && any(qcf("c3")$blocking), "(c) the QC report records DM-01 as blocking")
rc2 <- run_engine(base("b3.csv", "c3f", "--force"))
ok(rc2$status == 0 && file.exists(tb("c3f", "pooled.csv")), "(c) --force fits the three-study model")
ok(qc_trig("c3f", "DM-01") && qcf("c3f")$status[qcf("c3f")$code == "DM-01"] == "warn" && !any(qcf("c3f")$blocking & qcf("c3f")$triggered & qcf("c3f")$status == "fail"),
   "(c) forced run records DM-01 as a warning")
utils::write.csv(fixA[1:2, c("study", "tp", "fp", "fn", "tn")], p("b2.csv"), row.names = FALSE)
rc3 <- run_engine(base("b2.csv", "c2f", "--force"))
ok(rc3$status != 0 && grepl("at least 3 studies", rc3$text, fixed = TRUE), "(c) even --force refuses two studies")

# ================================================== (d) threshold effect =====
section("(d) threshold-effect fixture: DM-02")
rd_ <- run_engine(base("c_threshold.csv", "d"))
ok(rd_$status == 0, "(d) exits 0")
th_d <- rd(tb("d", "threshold_effect.csv"))
ok(th_d$rho[1] > 0.6 && isTRUE(th_d$flagged[1]), sprintf("(d) Spearman rho %.2f exceeds 0.6 and is flagged", th_d$rho[1]))
ok(qc_trig("d", "DM-02") && has(file.path(p("d"), "qc", "t_qc.md"), "threshold-effect pattern"), "(d) DM-02 triggers with the threshold-effect message")
ok(has(dr("d", "results.md"), "suggests a threshold effect") && has(dr("d", "results.md"), "summary ROC curve, not the single summary point"), "(d) Results says the SROC curve is the primary summary")
ok(nrow(th_d) == 3 && any(grepl("Reported threshold", th_d$comparison)), "(d) the optional threshold column adds descriptive Spearman rows")
ok(file.exists(file.path(p("d"), "figures", "t_sroc.png")), "(d) SROC figure written")

# ======================================================== (e) zero cells =====
section("(e) zero cells: DM-03")
re <- run_engine(base("d_zero.csv", "e"))
ok(re$status == 0 && qc_trig("e", "DM-03"), "(e) exits 0 and DM-03 triggers")
st_e <- rd(tb("e", "studies.csv"))
ok(sum(as.logical(st_e$continuity_corrected)) == 2 && all(st_e$specificity[3] < 1, st_e$sensitivity[5] < 1), "(e) zero-cell studies are displayed with the 0.5 correction (finite, below 1)")
ok(abs(st_e$specificity[3] - (fixD$tn[3] + 0.5) / (fixD$tn[3] + 1)) < 1e-9 || abs(st_e$specificity[3] - (fixD$tn[3] + 0.5) / (fixD$tn[3] + fixD$fp[3] + 1)) < 1e-9, "(e) corrected specificity equals (tn + 0.5) / (tn + fp + 1)")
ok(has(dr("e", "methods.md"), "No continuity correction was applied in the exact binomial fit"), "(e) Methods states that the fit itself is uncorrected")
ok(has(tb("e", "studies.md"), "0.5 added to each cell for display"), "(e) study table marks the corrected studies")
ok(has(dr("e", "results.md"), "2 of them with a zero cell"), "(e) Results discloses the zero-cell studies")

# ============================================ (f) covariate rules and inputs ==
section("(f) covariate warnings and input refusals")
rf <- run_engine(base("e8.csv", "f", c("--covariate", "setting", "--labels", "setting=Setting")))
ok(rf$status == 0 && qc_trig("f", "DM-04") && qc_trig("f", "DM-09"), "(f) eight studies with a covariate and one missing value: DM-04 and DM-09 trigger")
ok(has(file.path(p("f"), "qc", "t_qc.md"), "fewer than ten"), "(f) DM-04 message says the covariate analysis rests on fewer than ten studies")
ok(has(dr("f", "methods.md"), "1 study without a covariate value was left out"), "(f) Methods discloses the study dropped from the meta-regression")
rf2 <- run_engine(base("tri.csv", "f2", c("--covariate", "setting")))
ok(rf2$status != 0 && grepl("MS_INVALID_PARAMETER", rf2$text, fixed = TRUE) && grepl("binary", rf2$text, fixed = TRUE), "(f) a three-level covariate is refused as non-binary")
rf3 <- run_engine(base("a12.csv", "f3", c("--covariate", "nope")))
ok(rf3$status != 0 && grepl("MS_MISSING_COLUMNS", rf3$text, fixed = TRUE), "(f) an unknown covariate column gives MS_MISSING_COLUMNS")
rf4 <- run_engine(base("nocol.csv", "f4"))
ok(rf4$status != 0 && grepl("MS_MISSING_COLUMNS", rf4$text, fixed = TRUE) && grepl("tn", rf4$text, fixed = TRUE), "(f) a missing tn column gives MS_MISSING_COLUMNS naming it")
rf5 <- run_engine(base("neg.csv", "f5"))
ok(rf5$status != 0 && grepl("MS_INVALID_INPUT", rf5$text, fixed = TRUE), "(f) a negative count is refused")
rf6 <- run_engine(base("nodis.csv", "f6"))
ok(rf6$status != 0 && grepl("no diseased", rf6$text, fixed = TRUE), "(f) a study with no diseased participants is refused")
rf7 <- run_engine(base("dup.csv", "f7"))
ok(rf7$status == 0 && qc_trig("f7", "DM-08") && any(grepl("Study A (2)", rd(tb("f7", "studies.csv"))$study, fixed = TRUE)), "(f) duplicated study names are made unique and flagged (DM-08)")
rf8 <- run_engine(c("--data", p("a12.csv"), "--outdir", p("f8"), "--bogus", "1"))
ok(rf8$status != 0 && grepl("unknown flag", rf8$text, fixed = TRUE), "(f) an unknown flag is refused")
rf9 <- run_engine(base("a12.csv", "f9", c("--alpha", "2")))
ok(rf9$status != 0 && grepl("MS_INVALID_PARAMETER", rf9$text, fixed = TRUE), "(f) an out-of-range alpha is refused")
rh <- run_engine("--help")
ok(rh$status == 0 && grepl("--covariate", rh$text, fixed = TRUE) && grepl("--engine", rh$text, fixed = TRUE), "(f) --help lists the flags")

# ============================================================ engine level ===
section("engine-level checks")
suppressWarnings(suppressPackageStartupMessages(source(file.path(SCRIPTS, "dtameta_core.R"))))
prep <- dm_prepare(fixA, "setting"); dd <- prep$data
g <- dm_fit_glmer(dd)
ok(abs(g$beta[["se"]] - 1.8) <= 0.3 && abs(g$beta[["sp"]] - 2.2) <= 0.3, "engine: glmer recovers the simulated logit sensitivity and specificity within 0.3")
if (HAVE_MADA) {
  m <- dm_fit_mada(dd)
  ok(abs(m$beta[["se"]] - 1.8) <= 0.3 && abs(m$beta[["sp"]] - 2.2) <= 0.3, "engine: mada recovers the simulated logit sensitivity and specificity within 0.3")
  ok(max(abs(m$beta[c("se", "sp")] - g$beta[c("se", "sp")])) < 0.05, "engine: mada and glmer pooled logits agree within 0.05")
  ok(all(abs(m$Sigma - t(m$Sigma)) < 1e-12) && m$Sigma["se", "se"] > 0, "engine: mada between-study covariance is symmetric and positive")
} else {
  ok(TRUE, "engine: mada not installed on this platform (glmer-primary route; mada checks skipped by design)")
  ok(TRUE, "engine: mada agreement check skipped (not installed)")
  ok(TRUE, "engine: mada covariance check skipped (not installed)")
}
ok(all(g$Sigma == t(g$Sigma)) && all(eigen(g$V, only.values = TRUE)$values > 0), "engine: glmer sampling covariance is positive definite and the random-effect covariance symmetric")
pl <- dm_pooled(g, 0.05, 1000L, 11L); pl2 <- dm_pooled(g, 0.05, 1000L, 11L)
ok(identical(pl$lr_pos_ci, pl2$lr_pos_ci), "engine: simulated likelihood-ratio intervals are reproducible under the same seed")
ok(pl$lr_pos_ci[1] < pl$lr_pos && pl$lr_pos < pl$lr_pos_ci[2] && pl$lr_neg_ci[1] < pl$lr_neg && pl$lr_neg < pl$lr_neg_ci[2], "engine: LR+ and LR- lie inside their simulation intervals")
hs <- pl$hsroc; muY <- pl$logit_sens; muX <- -pl$logit_spec
ok(abs((hs$lambda * exp(-hs$beta / 2) + exp(-hs$beta) * muX) - muY) < 1e-8, "engine: the HSROC curve (Lambda, beta) passes through the summary point")
ok(abs(hs$var_alpha - 2 * pl$tau_sens * pl$tau_spec * (1 + pl$rho)) < 1e-8 && abs(hs$var_theta - pl$tau_sens * pl$tau_spec * (1 - pl$rho) / 2) < 1e-8,
   "engine: HSROC variances follow Harbord's equivalences from the bivariate correlation")
cr <- dm_sroc_curve(pl, c(0.03, 0.4)); ok(!is.null(cr) && min(cr$fpr) >= 0.03 - 1e-9 && max(cr$fpr) <= 0.4 + 1e-9 && all(diff(cr$sens) > 0), "engine: the curve stays in the observed range and increases")
mu <- c(pl$logit_sens, pl$logit_spec)
rc_ <- dm_region(mu, pl$V, 0.05); rp_ <- dm_region(mu, pl$V + pl$Sigma, 0.05)
ok(diff(range(rp_$sens)) > diff(range(rc_$sens)) && diff(range(rp_$fpr)) > diff(range(rc_$fpr)), "engine: the prediction region is larger than the confidence region")
ok(all(rc_$sens > pl$sens_ci[1] - 0.1 & rc_$sens < 1) && min(rc_$sens) < pl$sens && max(rc_$sens) > pl$sens, "engine: the confidence region encloses the summary point")
ok(isTRUE(all.equal(.dm_spearman(1:10, (1:10)^3)$rho, 1)), "engine: Spearman correlation of a monotone sequence is 1")
w <- .dm_wilson(5, 10, 0.05); ok(abs(w[1, "lo"] + w[1, "hi"] - 1) < 1e-9 && w[1, "lo"] > 0.2 && w[1, "hi"] < 0.8, "engine: Wilson interval for 5/10 is symmetric about 0.5")
r_err <- tryCatch(dm_metareg(dd, "setting", "glmer", 0.05, 200L, 1L), error = function(e) e)
ok(!inherits(r_err, "error") && nrow(r_err$coefs) == 2 && abs(r_err$p_joint - stats::pchisq(r_err$chi2, 2, lower.tail = FALSE)) < 1e-12, "engine: dm_metareg returns two coefficients and a consistent joint Wald P")
dd3 <- dd; dd3$covariate <- c("a", "b", "c", rep("a", K - 3))
r3 <- tryCatch(dm_metareg(dd3, "x", "glmer"), error = function(e) conditionMessage(e))
ok(is.character(r3) && grepl("MS_INVALID_PARAMETER", r3, fixed = TRUE), "engine: dm_metareg refuses a non-binary covariate with a typed error")

# ---------------------------------------------------------------- hygiene ----
section("hygiene")
ok(!file.exists(file.path(START_WD, "Rplots.pdf")) && !file.exists(file.path(WS, "Rplots.pdf")), "no Rplots.pdf left behind")
asc <- vapply(list.files(SCRIPTS, pattern = "\\.R$", full.names = TRUE), function(f) !any(grepl("[^\\x01-\\x7F]", readLines(f, warn = FALSE), perl = TRUE)), logical(1))
ok(all(asc), "every module script is ASCII only")

cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL))
if (FAIL > 0) { cat("Failures:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n") }
quit(status = if (FAIL > 0) 1L else 0L)
