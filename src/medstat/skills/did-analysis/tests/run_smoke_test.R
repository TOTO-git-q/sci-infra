#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `did-analysis` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh temporary
# directory outside the repository, drives the real command-line engine and
# asserts on READER-FACING artifacts (tables, drafted prose, the QC report, the
# effect table). A few engine-level checks source the core file directly.
#
# Platform-aware: the container has the `did` package and native R may not. The
# staggered-adoption assertions therefore accept either the scientific result or
# the typed MS_MISSING_PACKAGE refusal, and the typed path is additionally
# forced on both platforms through MEDSTAT_DID_SIMULATE_MISSING.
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
ENGINE <- file.path(SCRIPTS, "run_did.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")
START_WD <- getwd()

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  if (isTRUE(cond)) { PASS <<- PASS + 1L; cat(sprintf("  ok   %s\n", what)) }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat(sprintf("  FAIL %s\n", what)) }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

WS <- file.path(tempdir(), sprintf("did_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

run_engine <- function(args, sim_missing = NULL) {
  if (!is.null(sim_missing)) {
    prev <- Sys.getenv("MEDSTAT_DID_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_DID_SIMULATE_MISSING = sim_missing)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_DID_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_DID_SIMULATE_MISSING = prev)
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
  !dir.exists(file.path(outdir, "tables")) && !dir.exists(file.path(outdir, "draft")) && !dir.exists(file.path(outdir, "figures"))
}
pkg_ok <- function(pkg) requireNamespace(pkg, quietly = TRUE)
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
cat(sprintf("packages : sandwich=%s did=%s ggplot2=%s yaml=%s\n", pkg_ok("sandwich"), pkg_ok("did"), pkg_ok("ggplot2"), pkg_ok("yaml")))

# ------------------------------------------------------------- fixtures ------
set.seed(20261004)
mk_panel <- function(N = 40, T = 10, n_treated = N / 2, tt = 6, effect = 2, sd = 0.7, slope_diff = 0) {
  d <- expand.grid(unit = seq_len(N), period = seq_len(T))
  ue <- rnorm(N)
  d$treated <- as.integer(d$unit <= n_treated)
  d$post <- as.integer(d$period >= tt)
  d$y <- 5 + ue[d$unit] + 0.2 * d$period + slope_diff * d$treated * d$period + effect * d$treated * d$post + rnorm(nrow(d), 0, sd)
  d$y_placebo <- 3 + ue[d$unit] + 0.1 * d$period + rnorm(nrow(d), 0, sd)
  d
}
w_fix <- function(d, name) utils::write.csv(d, p(name), row.names = FALSE)
# (a) canonical 2 x 2: 40 units x 10 periods, treatment at period 6 for 20 units, true effect 2.0
fix_a <- mk_panel(); w_fix(fix_a, "basic.csv")
# (b) a pre-trend: the treated group drifts upward before and after the policy
fix_b <- mk_panel(slope_diff = 0.45, effect = 1); w_fix(fix_b, "pretrend.csv")
# (c) few clusters: 12 units x 8 periods
fix_c <- mk_panel(N = 12, T = 8, tt = 5, sd = 0.6); w_fix(fix_c, "small.csv")
# (d) staggered adoption: cohorts 4, 6, 8 plus never treated; effect grows with exposure time
N_d <- 60; T_d <- 10
fix_d <- expand.grid(unit = seq_len(N_d), period = seq_len(T_d))
coh <- rep(c(4, 6, 8, NA), each = 15); fix_d$adopt <- coh[fix_d$unit]
ue_d <- rnorm(N_d)
fix_d$y <- 5 + ue_d[fix_d$unit] + 0.2 * fix_d$period +
  ifelse(!is.na(fix_d$adopt) & fix_d$period >= fix_d$adopt, 1.5 + 0.3 * (fix_d$period - fix_d$adopt), 0) + rnorm(nrow(fix_d), 0, 0.7)
w_fix(fix_d, "staggered.csv")
# (e) count outcome with an exposure offset, true ratio of rate ratios exp(0.4) = 1.49
fix_e <- mk_panel(N = 60, T = 8, tt = 5)
fix_e$expo <- runif(nrow(fix_e), 800, 1200)
ue_e <- rnorm(60, 0, 0.2)
fix_e$cnt <- rpois(nrow(fix_e), fix_e$expo / 100 * exp(ue_e[fix_e$unit] + 0.03 * fix_e$period + 0.4 * fix_e$treated * fix_e$post))
w_fix(fix_e, "count.csv")
# (f) binary outcome
fix_f <- mk_panel(N = 80, T = 8, tt = 5)
fix_f$yb <- rbinom(nrow(fix_f), 1, plogis(-0.5 + 0.3 * (fix_f$unit %% 5 - 2) / 2 + 0.05 * fix_f$period + 0.9 * fix_f$treated * fix_f$post))
w_fix(fix_f, "binary.csv")
# (g) analytic weights and a coarser cluster (8 regions of 5 units; treated units fill regions 1-4)
fix_g <- fix_a; fix_g$w <- runif(nrow(fix_g), 0.5, 2); fix_g$region <- (fix_g$unit - 1) %/% 5 + 1
w_fix(fix_g, "weighted.csv")
# (h) unbalanced and with missing values
fix_h <- fix_a[-sample(nrow(fix_a), 25), ]; fix_h$y[sample(nrow(fix_h), 12)] <- NA
w_fix(fix_h, "unbalanced.csv")
# (i) several rows per unit-period (patients nested in hospital-periods)
fix_i <- fix_a[rep(seq_len(nrow(fix_a)), each = 3), ]; fix_i$y <- fix_i$y + rnorm(nrow(fix_i), 0, 0.5)
w_fix(fix_i, "patients.csv")
# (j) per-unit treatment-time column, one common period (not staggered), never-treated blank
fix_j <- fix_a; fix_j$tt <- ifelse(fix_j$treated == 1, 6, NA)
w_fix(fix_j, "ttcol.csv")
# refusal fixtures
fix_k1 <- mk_panel(N = 20, T = 6, tt = 2); w_fix(fix_k1, "onepre.csv")           # a single pre-period
fix_k2 <- mk_panel(N = 11, T = 8, n_treated = 1, tt = 5); w_fix(fix_k2, "onetreated.csv")
fix_k3 <- fix_a; fix_k3$post[fix_k3$unit == 3 & fix_k3$period == 2] <- 1L; w_fix(fix_k3, "postbad.csv")
fix_k4 <- fix_a; fix_k4$treated[fix_k4$unit == 7 & fix_k4$period == 3] <- 1L - fix_k4$treated[fix_k4$unit == 7 & fix_k4$period == 3]; w_fix(fix_k4, "switch.csv")

LAB <- "y=Admission rate;period=Year;y_placebo=Unrelated outcome;cnt=Event count;yb=Readmission;unit=Hospital"
base <- function(data, out, extra = NULL, outcome = "y", treat = c("--treated", "treated", "--post", "post")) {
  c("--data", p(data), "--outcome", outcome, "--unit", "unit", "--time", "period", treat,
    "--labels", LAB, "--outdir", p(out), "--prefix", "t", extra)
}
tb <- function(out, f) file.path(p(out), "tables", paste0("t_", f))
dr <- function(out, f) file.path(p(out), "draft", paste0("t_", f))
qcf <- function(out) rd(file.path(p(out), "qc", "t_qc.csv"))
qc_trig <- function(out, code) { q <- qcf(out); isTRUE(q$triggered[q$code == code]) }
main_row <- function(out, id) { m <- rd(tb(out, "did_main.csv")); m[m$analysis_id == id, , drop = FALSE] }
rpt <- function(out, f) file.path(p(out), "figures", paste0("t_", f))
fig_ok <- function(path) file.exists(path) && file.size(path) > 5000

# ================================================== (a) canonical 2 x 2 =======
section("(a) canonical 2 x 2 difference-in-differences, event study, placebos")
ra <- run_engine(base("basic.csv", "a", c("--event-study", "--placebo-time", "4", "--placebo-outcome", "y_placebo")))
ok(ra$status == 0, "(a) exits 0")
ma <- main_row("a", "twfe")
ok(nrow(ma) == 1 && abs(ma$estimate - 2.0) <= 0.3, sprintf("(a) recovered DiD %.3f within 2.0 +/- 0.3", ma$estimate))
ok(ma$ci_low < 2.0 && ma$ci_high > 2.0, "(a) the confidence interval covers the true effect")
ok(ma$n_units == 40 && ma$n_treated_units == 20 && ma$n_periods == 10 && ma$n_clusters == 40 && ma$n_obs == 400,
   "(a) main table: 40 units (20 treated), 10 periods, 40 clusters, 400 rows")
ok(grepl("cluster-robust (HC1), 40 clusters", ma$se_type, fixed = TRUE), "(a) the standard-error type is stated in the table")
ok(has(tb("a", "did_main.md"), "Estimate (95% CI)") && has(tb("a", "did_main.md"), "Two-way fixed effects, linear") && !has(tb("a", "did_main.md"), "dd_"),
   "(a) main table is labelled and reader-facing")
ok(is.na(ma$p_wild_bootstrap), "(a) 40 clusters: no wild bootstrap by default")
# the engine against an independent lm + sandwich fit
if (pkg_ok("sandwich")) {
  ref <- lm(y ~ I(treated * post) + factor(unit) + factor(period), data = fix_a)
  Vr <- sandwich::vcovCL(ref, cluster = fix_a$unit, type = "HC1")
  b_ref <- unname(coef(ref)[2]); se_ref <- sqrt(Vr[2, 2])
  ok(abs(ma$estimate - b_ref) < 1e-8 && abs(ma$se - se_ref) < 1e-8, "(a) estimate and cluster-robust SE equal an independent lm + sandwich::vcovCL fit")
  tcrit <- qt(0.975, 39)
  ok(abs(ma$ci_low - (b_ref - tcrit * se_ref)) < 1e-8, "(a) CI uses t with clusters - 1 degrees of freedom")
}
ev <- rd(tb("a", "event_study.csv"))
ok(nrow(ev) == 10 && all(ev$event_time == c(-5:4)) && ev$reference[ev$event_time == -1], "(a) event study: periods -5..4 with -1 as the reference row")
ok(all(ev$ci_low[ev$event_time >= 0] > 0), "(a) every post-treatment event-study interval is above zero")
ok(fig_ok(rpt("a", "event_study.png")) && fig_ok(rpt("a", "parallel_trends.png")), "(a) event-study and group-trend figures written")
ok(!qc_trig("a", "DD-02") && has(file.path(p("a"), "qc", "t_qc.csv"), "No evidence against parallel trends"), "(a) DD-02 passes: leads do not reject")
pl <- rd(tb("a", "placebo.csv"))
ok(nrow(pl) == 2 && all(abs(pl$estimate) < 1.0), "(a) two placebo rows, both near zero")
ok(pl$n_periods[1] == 5 && pl$n_obs[1] == 200, "(a) the placebo-time fit uses only the 5 pre-treatment periods")
ok(!qc_trig("a", "DD-10"), "(a) DD-10 passes when placebos do not reject")
gm <- rd(tb("a", "group_means.csv"))
ok(nrow(gm) == 20 && setequal(unique(gm$group), c("Treated", "Comparison")), "(a) group means: two groups over 10 periods")
ok(has(dr("a", "results.md"), sprintf("%.2f (95%% CI %.2f to %.2f", ma$estimate, ma$ci_low, ma$ci_high)), "(a) Results quotes the fitted estimate and interval exactly as in the table")
ok(has(dr("a", "results.md"), "were not jointly different from zero") && has(dr("a", "results.md"), "limited power"), "(a) Results states the pre-trend test and its limited power")
ok(has(dr("a", "methods.md"), "cluster-robust") && has(dr("a", "methods.md"), "40 clusters") && has(dr("a", "methods.md"), "unit and period fixed effects"),
   "(a) Methods states TWFE, cluster-robust SE and the number of clusters")
ok(has(dr("a", "methods.md"), "parallel trends") && has(dr("a", "methods.md"), "placebo"), "(a) Methods states the parallel-trends check and the placebo analyses")
ok(!grepl("dd_|[a-z]_[a-z]", slurp(dr("a", "results.md"))), "(a) no snake_case identifier in the drafted Results")
et_a <- rd(tb("a", "effect_table.csv"))
ok(all(c("term", "analysis_id", "estimate", "ci_low", "ci_high", "p_value", "n_unweighted", "design_df") %in% names(et_a)) &&
     all(et_a$effect_type == "beta") && any(et_a$analysis_id == "event_study_twfe") && any(et_a$analysis_id == "placebo_time"),
   "(a) effect table: canonical columns, beta, event-study and placebo rows")
val <- system2(RSCRIPT, c(shQuote(file.path(SHARED, "validate_effect_table_cli.R")), shQuote(tb("a", "effect_table.csv"))), stdout = TRUE, stderr = TRUE)
ok(any(grepl('"ok":true', paste(val, collapse = ""), fixed = TRUE)), "(a) the shared effect-table validator accepts the table")
ok(file.exists(file.path(p("a"), "provenance", "t_session_info.txt")) && file.exists(file.path(p("a"), "provenance", "t_resolved_spec.yml")) &&
     file.exists(file.path(p("a"), "provenance", "t_results.json")), "(a) provenance: session info, replayable spec, results JSON")
q_a <- qcf("a")
ok(nrow(q_a) == 13 && setequal(q_a$code, sprintf("DD-%02d", 1:13)) && all(nzchar(q_a$source)), "(a) QC report lists DD-01..DD-13 with a source for each")
rs <- run_engine(c("--spec", file.path(p("a"), "provenance", "t_resolved_spec.yml"), "--outdir", p("a_replay")))
ok(rs$status == 0, "(a) --spec replay of the resolved spec exits 0")
ma2 <- main_row("a_replay", "twfe")
ok(nrow(ma2) == 1 && isTRUE(all.equal(ma2$estimate, ma$estimate, tolerance = 1e-10)), "(a) replay reproduces the estimate")

# ============================================================ (b) pre-trend ===
section("(b) a pre-trend (DD-02)")
rb <- run_engine(base("pretrend.csv", "b", c("--event-study")))
ok(rb$status == 0, "(b) exits 0")
ok(qc_trig("b", "DD-02") && has(file.path(p("b"), "qc", "t_qc.csv"), "Pre-trends detected"), "(b) DD-02 fires: pre-trends detected")
ok(has(dr("b", "results.md"), "Pre-trends were detected") && has(dr("b", "results.md"), "parallel-trends assumption is not supported"),
   "(b) the drafted Results says the parallel-trends assumption is not supported")
evb <- rd(tb("b", "event_study.csv"))
ok(evb$estimate[evb$event_time == -4] < evb$estimate[evb$event_time == -2], "(b) the lead coefficients drift towards the treated group before treatment")

# ====================================================== (c) few clusters ======
section("(c) few clusters: DD-04 and the wild cluster bootstrap")
rc <- run_engine(base("small.csv", "c", c("--seed", "11")))
ok(rc$status == 0, "(c) exits 0")
mc <- main_row("c", "twfe")
ok(abs(mc$estimate - 2.0) <= 0.6, sprintf("(c) estimate %.2f near the true 2.0", mc$estimate))
ok(qc_trig("c", "DD-04") && mc$n_clusters == 12, "(c) DD-04 fires with 12 clusters")
ok(is.finite(mc$p_wild_bootstrap) && mc$p_wild_bootstrap > 0 && mc$p_wild_bootstrap <= 1 && mc$wild_bootstrap_reps == 999,
   "(c) a wild cluster bootstrap P (B = 999) is reported")
ok(has(dr("c", "methods.md"), "wild cluster") && has(dr("c", "methods.md"), "999 replications, seed 11"), "(c) Methods states the bootstrap, B and the seed")
ok(has(dr("c", "results.md"), "wild cluster bootstrap P value") && has(dr("c", "results.md"), "only 12 clusters"), "(c) Results reports the bootstrap P next to the Wald P")
rc2 <- run_engine(base("small.csv", "c2", c("--seed", "11")))
ok(identical(main_row("c2", "twfe")$p_wild_bootstrap, mc$p_wild_bootstrap), "(c) the bootstrap P reproduces under the same --seed")
rc3 <- run_engine(base("small.csv", "c3", c("--wild-bootstrap", "off")))
ok(rc3$status == 0 && is.na(main_row("c3", "twfe")$p_wild_bootstrap) && qc_trig("c3", "DD-04"), "(c) --wild-bootstrap off skips the bootstrap but DD-04 still warns")
rc4 <- run_engine(base("basic.csv", "c4", c("--wild-bootstrap", "on", "--boot-reps", "199")))
ok(rc4$status == 0 && main_row("c4", "twfe")$wild_bootstrap_reps == 199, "(c) --wild-bootstrap on with 40 clusters and --boot-reps 199")

# ===================================================== (d) staggered ==========
section("(d) staggered adoption (DD-03)")
stag <- c("--treatment-time", "adopt")
rd1 <- run_engine(base("staggered.csv", "d1", c(stag, "--event-study"), treat = character(0)), sim_missing = "did")
ok(rd1$status != 0 && grepl("MS_MISSING_PACKAGE", rd1$text, fixed = TRUE) && grepl("DD-03", rd1$text, fixed = TRUE),
   "(d) did missing (forced): typed MS_MISSING_PACKAGE refusal naming DD-03")
ok(no_science(p("d1")) && file.exists(file.path(p("d1"), "qc", "t_qc.csv")), "(d) the refusal writes no tables, drafts or figures, only the QC record")
ok(grepl("did", slurp(file.path(p("d1"), "qc", "t_qc.csv")), fixed = TRUE) && qc_trig("d1", "DD-03"), "(d) the QC record carries DD-03 with the reason")
rd2 <- run_engine(base("staggered.csv", "d2", c(stag, "--event-study", "--force"), treat = character(0)), sim_missing = "did")
ok(rd2$status == 0 && qc_trig("d2", "DD-03"), "(d) --force runs the two-way fixed-effects estimate alone and records the override")
ok(nrow(rd(tb("d2", "did_main.csv"))) == 1 && rd(tb("d2", "did_main.csv"))$role == "primary", "(d) forced run: only the TWFE row, no heterogeneity-robust estimate")
ok(has(dr("d2", "results.md"), "should not be given a causal reading") && has(dr("d2", "methods.md"), "staggered"), "(d) forced run: the drafted text carries the staggered caveat")
rd3 <- run_engine(base("staggered.csv", "d3", c(stag, "--event-study"), treat = character(0)))
if (pkg_ok("did")) {
  ok(rd3$status == 0, "(d) did installed: the staggered run exits 0")
  md <- rd(tb("d3", "did_main.csv"))
  ok(all(c("cs_dynamic", "cs_simple", "twfe") %in% md$analysis_id) && md$role[md$analysis_id == "cs_dynamic"] == "primary" &&
       md$role[md$analysis_id == "twfe"] == "comparison", "(d) Callaway-Sant'Anna is primary, TWFE is the comparison")
  cs <- md[md$analysis_id == "cs_dynamic", ]
  ok(cs$estimate > 1.5 && cs$estimate < 4.5 && cs$ci_low < cs$estimate && cs$ci_high > cs$estimate, sprintf("(d) CS dynamic ATT %.2f is sensible", cs$estimate))
  ok(!qc_trig("d3", "DD-03") && has(file.path(p("d3"), "qc", "t_qc.csv"), "Callaway-Sant'Anna"), "(d) DD-03 passes and names the heterogeneity-robust estimator")
  ok(has(dr("d3", "methods.md"), "Callaway-Sant'Anna") && has(dr("d3", "methods.md"), "never-treated"), "(d) Methods names the estimator and the comparison group")
  ok(has(dr("d3", "results.md"), "For comparison, the two-way fixed-effects estimate"), "(d) Results reports both estimates")
  evd <- rd(tb("d3", "event_study.csv"))
  ok(setequal(unique(evd$estimator), c("Callaway-Sant'Anna", "Two-way fixed effects (comparison)")), "(d) event study reports both estimators")
  ok(fig_ok(rpt("d3", "event_study.png")) && fig_ok(rpt("d3", "parallel_trends.png")), "(d) event-study and cohort-trend figures written")
  gmd <- rd(tb("d3", "group_means.csv"))
  ok(length(unique(gmd$group)) == 4, "(d) group means by cohort: three cohorts plus never treated")
  ok(any(rd(tb("d3", "effect_table.csv"))$analysis_id == "event_study_cs"), "(d) effect table carries the Callaway-Sant'Anna event-study rows")
} else {
  ok(rd3$status != 0 && grepl("MS_MISSING_PACKAGE", rd3$text, fixed = TRUE), "(d) did genuinely not installed: typed MS_MISSING_PACKAGE refusal")
  ok(no_science(p("d3")), "(d) did not installed: no scientific artifact written")
}
rd4 <- run_engine(base("staggered.csv", "d4", c(stag), treat = character(0)))
ok(rd4$status == (if (pkg_ok("did")) 0 else rd3$status), "(d) the staggered route behaves the same without --event-study")

# ===================================================== (e) count outcome ======
section("(e) count outcome with an exposure offset")
re <- run_engine(base("count.csv", "e", c("--outcome-type", "count", "--offset", "expo"), outcome = "cnt"))
ok(re$status == 0, "(e) exits 0")
me <- main_row("e", "twfe")
ok(me$effect_type == "IRR" && abs(me$estimate - exp(0.4)) < 0.2, sprintf("(e) ratio of rate ratios %.2f near exp(0.4) = 1.49", me$estimate))
ok(me$ci_low > 1 && me$ci_low < me$estimate, "(e) the interval excludes 1 and is a ratio-scale interval")
ok(has(dr("e", "methods.md"), "quasi-Poisson") && has(dr("e", "methods.md"), "offset") && has(dr("e", "results.md"), "ratio of rate ratios"),
   "(e) Methods and Results describe the Poisson model, the offset and the ratio of rate ratios")
ok(has(tb("e", "did_main.md"), "Ratio of rate ratios"), "(e) the table names the effect scale")
ok(all(rd(tb("e", "effect_table.csv"))$effect_type == "IRR") && any(grepl("rate", rd(tb("e", "group_means.csv"))$measure)), "(e) effect table is IRR; group means are rates per unit of exposure")
re2 <- run_engine(base("count.csv", "e2", c("--offset", "expo"), outcome = "cnt"))
ok(re2$status != 0 && grepl("MS_INVALID_PARAMETER", re2$text, fixed = TRUE) && grepl("offset", re2$text, fixed = TRUE), "(e) --offset without --outcome-type count is refused")

# ==================================================== (f) binary outcome ======
section("(f) binary outcome: linear probability model and logistic secondary")
rf <- run_engine(base("binary.csv", "f", NULL, outcome = "yb"))
ok(rf$status == 0, "(f) exits 0")
mf <- rd(tb("f", "did_main.csv"))
ok(setequal(mf$analysis_id, c("twfe", "twfe_logit")) && mf$effect_type[mf$analysis_id == "twfe"] == "prop_diff" && mf$effect_type[mf$analysis_id == "twfe_logit"] == "OR",
   "(f) a linear-probability primary (prop_diff) and a logistic secondary (OR)")
ok(mf$estimate[mf$analysis_id == "twfe"] > 0.05 && mf$estimate[mf$analysis_id == "twfe_logit"] > 1.2, "(f) both estimates point the true way")
ok(has(dr("f", "methods.md"), "linear probability model") && has(dr("f", "methods.md"), "incidental-parameters"), "(f) Methods states the linear-probability choice and why the logit has no unit effects")
ok(has(dr("f", "results.md"), "logistic secondary analysis gave a ratio of odds ratios"), "(f) Results reports the logistic secondary estimate")
ok(sum(rd(tb("f", "effect_table.csv"))$analysis_id == "twfe_logit") == 1 && !is.na(mf$n_obs[1]), "(f) the logistic row is in the effect table")

# ======================================================= (g) weights, cluster ==
section("(g) analytic weights and a coarser cluster")
rg <- run_engine(base("weighted.csv", "g", c("--weights", "w", "--cluster", "region")))
ok(rg$status == 0, "(g) exits 0")
mg <- main_row("g", "twfe")
ok(mg$n_clusters == 8 && abs(mg$estimate - 2.0) <= 0.5, "(g) 8 region clusters; weighted estimate near 2.0")
ok(qc_trig("g", "DD-09") && qc_trig("g", "DD-04"), "(g) DD-09 (analytic weights) and DD-04 (8 clusters) both fire")
ok(has(dr("g", "methods.md"), "analytic weights") && has(dr("g", "methods.md"), "not design-based") && has(dr("g", "methods.md"), "8 clusters"), "(g) Methods states analytic weights, no design, 8 clusters")
ok(all(rd(tb("g", "effect_table.csv"))$weighted == TRUE) && all(is.na(rd(tb("g", "effect_table.csv"))$design_df)), "(g) effect table: weighted = TRUE, no design degrees of freedom")
if (pkg_ok("sandwich")) {
  refw <- lm(y ~ I(treated * post) + factor(unit) + factor(period), data = fix_g, weights = w)
  ok(abs(mg$estimate - unname(coef(refw)[2])) < 1e-8 &&
       abs(mg$se - sqrt(sandwich::vcovCL(refw, cluster = fix_g$region, type = "HC1")[2, 2])) < 1e-8,
     "(g) weighted estimate and region-clustered SE equal an independent weighted lm + vcovCL fit")
}
fix_g3 <- fix_g; fix_g3$region[fix_g3$unit == 1 & fix_g3$period == 3] <- 99; w_fix(fix_g3, "weighted_split.csv")
rg3 <- run_engine(base("weighted_split.csv", "g3", c("--cluster", "region")))
ok(rg3$status != 0 && grepl("MS_INVALID_PARAMETER", rg3$text, fixed = TRUE) && grepl("whole units", rg3$text, fixed = TRUE), "(g) a unit split across clusters is refused")

# ============================================= (h) unbalanced, (i) patients ===
section("(h) unbalanced panel with missing values; (i) several rows per unit-period; (j) treatment-time column")
rh <- run_engine(base("unbalanced.csv", "h"))
ok(rh$status == 0 && qc_trig("h", "DD-05") && qc_trig("h", "DD-08"), "(h) DD-05 (unbalanced) and DD-08 (complete-case exclusions) fire")
ok(has(dr("h", "methods.md"), "complete-case approach") && has(dr("h", "methods.md"), "of 375 participants excluded"), "(h) Methods states the exclusion count")
ok(abs(main_row("h", "twfe")$estimate - 2.0) <= 0.5, "(h) the estimate survives an unbalanced panel")
ri <- run_engine(base("patients.csv", "i"))
mi <- main_row("i", "twfe")
ok(ri$status == 0 && mi$n_obs == 1200 && mi$n_units == 40 && mi$n_clusters == 40, "(i) 1200 rows in 40 units: clusters are units, not rows")
ok(grepl("Up to 3 rows share a unit and period", qcf("i")$message[qcf("i")$code == "DD-11"], fixed = TRUE), "(i) DD-11 discloses the repeated rows")
rj <- run_engine(base("ttcol.csv", "j", treat = c("--treatment-time", "tt")))
ok(rj$status == 0 && abs(main_row("j", "twfe")$estimate - main_row("a", "twfe")$estimate) < 1e-8, "(j) a treatment-time column with one common period reproduces the --treated/--post estimate")
rj2 <- run_engine(base("basic.csv", "j2", treat = c("--treated", "treated", "--treatment-time", "6")))
ok(rj2$status == 0 && abs(main_row("j2", "twfe")$estimate - main_row("a", "twfe")$estimate) < 1e-8, "(j) --treated with a numeric common --treatment-time reproduces it as well")

# ================================================================ refusals ====
section("refusals and edge cases")
r1 <- run_engine(base("onepre.csv", "k1", c("--event-study")))
ok(r1$status != 0 && grepl("DD-01", r1$text, fixed = TRUE) && grepl("MS_QC_BLOCKED", r1$text, fixed = TRUE), "DD-01: an event study with one pre-period is refused")
ok(no_science(p("k1")) && file.exists(file.path(p("k1"), "qc", "t_qc.csv")), "DD-01: the refusal leaves only the QC record")
r1f <- run_engine(base("onepre.csv", "k1f", c("--event-study", "--force")))
ok(r1f$status == 0 && qc_trig("k1f", "DD-01"), "DD-01: --force runs and records the override")
r1b <- run_engine(base("onepre.csv", "k1b"))
ok(r1b$status == 0 && !qc_trig("k1b", "DD-01"), "DD-01: without --event-study the same data run (the canonical DiD needs only one pre-period)")
r2 <- run_engine(base("onetreated.csv", "k2"))
ok(r2$status != 0 && grepl("DD-06", r2$text, fixed = TRUE) && no_science(p("k2")), "DD-06: a single treated unit is refused with no scientific artifact")
r2f <- run_engine(base("onetreated.csv", "k2f", c("--force")))
ok(r2f$status == 0 && qc_trig("k2f", "DD-06"), "DD-06: --force runs and records the override")
r3 <- run_engine(base("postbad.csv", "k3"))
ok(r3$status != 0 && grepl("MS_INVALID_PARAMETER", r3$text, fixed = TRUE) && grepl("PERIOD indicator", r3$text, fixed = TRUE), "DD-13: a --post that varies within a period is refused")
r4 <- run_engine(base("switch.csv", "k4"))
ok(r4$status != 0 && grepl("constant within a unit", r4$text, fixed = TRUE), "DD-13: a unit that switches treated group is refused")
r5 <- run_engine(c("--data", p("basic.csv"), "--outcome", "y", "--unit", "unit", "--time", "period", "--outdir", p("k5")))
ok(r5$status != 0 && grepl("treatment definition is incomplete", r5$text, fixed = TRUE), "an undeclared treatment definition is refused")
r6 <- run_engine(base("basic.csv", "k6", c("--bogus", "1")))
ok(r6$status != 0 && grepl("unknown flag", r6$text, fixed = TRUE), "an unknown flag is refused")
r7 <- run_engine(base("basic.csv", "k7", c("--alpha", "0.1", "--alpha", "0.05")))
ok(r7$status != 0 && grepl("more than once", r7$text, fixed = TRUE), "a repeated flag is a typed parse refusal")
r8 <- run_engine(base("basic.csv", "k8", outcome = "nope"))
ok(r8$status != 0 && grepl("MS_MISSING_COLUMNS", r8$text, fixed = TRUE), "a missing column is MS_MISSING_COLUMNS")
r9 <- run_engine(base("basic.csv", "k9", c("--max-lead", "3")))
ok(r9$status != 0 && grepl("--event-study", r9$text, fixed = TRUE), "--max-lead without --event-study is refused")
r10 <- run_engine(base("basic.csv", "k10", c("--placebo-time", "9")))
ok(r10$status != 0 && grepl("pre-treatment window", r10$text, fixed = TRUE), "a placebo time after the treatment is refused")
r11 <- run_engine(base("basic.csv", "k11", c("--event-study", "--max-lead", "3", "--max-lag", "2")))
ev11 <- rd(tb("k11", "event_study.csv"))
ok(r11$status == 0 && any(ev11$label == "<= -3") && any(ev11$label == ">= 2") && nrow(ev11) == 6, "--max-lead/--max-lag bin the two-way fixed-effects end points")
ok(has(tb("k11", "event_study.md"), "periods before -3 are pooled"), "the event-study footnote says which end points are pooled")
ok(run_engine(c("--help"))$status == 0 && grepl("--event-study", run_engine(c("--help"))$text, fixed = TRUE), "--help exits 0 and documents --event-study")
rm1 <- run_engine(base("basic.csv", "m1"), sim_missing = "sandwich")
ok(rm1$status != 0 && grepl("MS_MISSING_PACKAGE", rm1$text, fixed = TRUE) && !dir.exists(file.path(p("m1"), "tables")), "sandwich missing: typed MS_MISSING_PACKAGE refusal, no scientific artifact")
rm2 <- run_engine(base("basic.csv", "m2"), sim_missing = "did")
ok(rm2$status == 0, "did missing does not affect a non-staggered design")

# ========================================== engine-level checks (core) ========
section("engine-level checks")
suppressWarnings(suppressPackageStartupMessages(source(file.path(SCRIPTS, "did_core.R"))))
spec <- list(outcome = "y", unit = "unit", time = "period", treated = "treated", post = "post", outcome_type = "continuous")
prep <- dd_prepare(fix_c, spec)
ok(prep$facts$n_units == 12 && prep$facts$n_pre_min == 4 && !prep$facts$staggered && prep$facts$balanced, "engine: panel facts (12 units, 4 pre-periods, not staggered, balanced)")
wb <- dd_wcb_linear(prep$data, prep$data$dd_D, B = 99, seed = 3)
fit <- dd_fit_fe(prep$data, matrix(prep$data$dd_D, ncol = 1, dimnames = list(NULL, "x")), 0.05)
ok(isTRUE(wb$ok) && abs(wb$t_obs - fit$table$stat) < 1e-8, "engine: the bootstrap's observed t statistic reproduces the regression's cluster-robust t")
ok(abs(wb$b_obs - fit$table$coef) < 1e-8, "engine: the partialled-out coefficient equals the regression coefficient")
prep_f <- dd_prepare(fix_f, list(outcome = "yb", unit = "unit", time = "period", treated = "treated", post = "post", outcome_type = "binary"))
ws <- dd_wcb_score(prep_f$data, prep_f$data$dd_D, stats::quasibinomial(), unit_fe = FALSE, B = 99, seed = 3)
ok(is.list(ws) && (isFALSE(ws$ok) || (ws$p_value > 0 && ws$p_value <= 1)), "engine: the score bootstrap returns a P in (0, 1] for a GLM")
wcnt <- dd_with_seed(5, runif(1)); wcnt2 <- dd_with_seed(5, runif(1))
ok(identical(wcnt, wcnt2), "engine: dd_with_seed is reproducible")
set.seed(99); r_before <- runif(1); set.seed(99); invisible(dd_with_seed(1, runif(3))); r_after <- runif(1)
ok(identical(r_before, r_after), "engine: dd_with_seed restores the caller's RNG stream")
wj <- dd_wald_joint(c(1, 1, 1), diag(3), G = 3)
ok(!wj$ok && grepl("exceed", wj$note, fixed = TRUE), "engine: a joint Wald test with more coefficients than clusters - 1 is declined")
ok(all(vapply(list.files(SCRIPTS, pattern = "\\.R$", full.names = TRUE), function(f) !any(grepl("[^\x01-\x7F]", readLines(f, warn = FALSE))), logical(1))),
   "engine: every .R file in scripts/ is ASCII only")

# ---------------------------------------------------------------- Rplots -----
section("graphics device hygiene")
ok(!file.exists("Rplots.pdf") && !file.exists(file.path(START_WD, "Rplots.pdf")) && !file.exists(file.path(WS, "Rplots.pdf")),
   "no Rplots.pdf was left behind")

cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL))
if (FAIL > 0) { cat("Failures:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n"); quit(status = 1) }
quit(status = 0)
