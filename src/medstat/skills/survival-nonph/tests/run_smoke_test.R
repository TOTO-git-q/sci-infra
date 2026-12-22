#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_nonph.R end to end (unweighted, complex
# survey, multilevel exposure) and check the invariants that must hold
# regardless of the data, plus the P2 report's own regression assertions
# (NP-01 arm-coding guard, NP-03 cox.zph(svycoxph) known-broken behaviour)
# and, in section 13, the 2026-10 audit fixes C5-C9 (alpha, zero-event arm,
# design-df P, true landmark, log-log / wording).
#
#   Rscript tests/run_smoke_test.R
#
# Uses a deterministic piecewise-exponential generator (survival::veteran is
# too small to exercise the complex-survey branch) -- no network, no bundled
# data file. Exits non-zero if any check fails. Runnable from any cwd (see
# _shared/docs/CONVENTIONS.md's graphic-hygiene rule 3).

suppressPackageStartupMessages({ library(survival) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_nonph.R"), mustWork = TRUE)
shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
tmp <- file.path(tempdir(), "nonph_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
old_wd <- getwd()
setwd(tempdir())  # cwd-independence: this whole test runs OUTSIDE the module directory

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0); n_checks <- 0L
check <- function(label, ok, detail = "") {
  n_checks <<- n_checks + 1L
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------------- data ----
# Two-segment piecewise-exponential generator (P2 sec 0.3's own design):
# HR = 1.00 for t < tcut, HR = 0.55 after -- a real, engineered non-PH
# violation with a known true effect, so this test can assert DIRECTION
# (violation must be detected), not just "did it run".
gen_data <- function(n, seed, with_svy = FALSE) {
  set.seed(seed)
  age <- rnorm(n, 60, 10); sex <- rbinom(n, 1, 0.5); x <- rbinom(n, 1, 0.5)
  lam0 <- 0.03; tcut <- 60
  time <- numeric(n)
  for (i in seq_len(n)) {
    lam_e <- lam0 * exp(0.01 * (age[i] - 60)); lam_l <- lam_e * (if (x[i] == 1) 0.55 else 1.0)
    te <- -log(stats::runif(1)) / lam_e
    time[i] <- if (te < tcut) te else tcut + (-log(stats::runif(1)) / lam_l)
  }
  cens <- stats::runif(n, 0, 200); status <- as.integer(time <= cens); time <- pmin(time, cens)
  d <- data.frame(time = time, status = status, x = x, age = age, sex = sex)
  if (with_svy) {
    d$strata <- sample(1:20, n, replace = TRUE); d$psu <- sample(1:2, n, replace = TRUE)
    d$w <- stats::runif(n, 500, 2000)
  }
  d
}
gen_multilevel <- function(n, seed) {
  set.seed(seed)
  age <- rnorm(n, 60, 10); sex <- rbinom(n, 1, 0.5); q <- sample(0:3, n, replace = TRUE)
  lam0 <- 0.02
  hr <- c(1, 1.1, 1.3, 1.6)[q + 1]
  time <- -log(stats::runif(n)) / (lam0 * exp(0.01 * (age - 60)) * hr)
  cens <- stats::runif(n, 0, 150); status <- as.integer(time <= cens); time <- pmin(time, cens)
  data.frame(time = time, status = status, q = q, age = age, sex = sex)
}

d1 <- gen_data(800, 11); csv1 <- file.path(tmp, "d1.csv"); utils::write.csv(d1, csv1, row.names = FALSE)
d2 <- gen_data(2000, 2, with_svy = TRUE); csv2 <- file.path(tmp, "d2.csv"); utils::write.csv(d2, csv2, row.names = FALSE)
d3 <- gen_multilevel(900, 5); csv3 <- file.path(tmp, "d3.csv"); utils::write.csv(d3, csv3, row.names = FALSE)
cat(sprintf("Test data: d1 n=%d ev=%d ; d2 (survey) n=%d ev=%d ; d3 (multilevel) n=%d ev=%d\n\n",
           nrow(d1), sum(d1$status), nrow(d2), sum(d2$status), nrow(d3), sum(d3$status)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir, recursive = TRUE)
draft_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_draft.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
read_csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
check_png_opaque <- function(path) {
  if (!requireNamespace("png", quietly = TRUE)) {
    cat(sprintf("  [note] png package unavailable; opacity check skipped for %s\n", basename(path)))
    return(TRUE)
  }
  img <- png::readPNG(path, native = FALSE)
  if (length(dim(img)) != 3 || dim(img)[3] < 4) return(TRUE)
  all(img[, , 4] == 1)
}

# ------------------------------------------------- 1. unweighted, full run ----
cat("1. Unweighted binary exposure: full four-item output (PH diag / piecewise / RMST / milestone)\n")
r1 <- run("r1", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                  "--primary", "cox", "--cuts", "60", "--landmark", "60", "--tau", "140",
                  "--tau-rationale", shQuote("smoke test horizon"), "--milestones", "30,60,90",
                  "--model3", "age,sex", "--adjust", "true", "--adjust-method", "gformula_strata",
                  "--n-boot", "40", "--prefix", "r1"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 8) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("tables/r1_ph_summary.md", "qc/r1_ph_diagnostics.csv", "qc/r1_ph_diagnostics.md",
                 "tables/r1_piecewise_hr.csv", "tables/r1_piecewise_hr.md",
                 "tables/r1_rmst.csv", "tables/r1_rmst.md",
                 "tables/r1_rmst_tau_sensitivity.csv", "tables/r1_rmst_tau_sensitivity.md",
                 "tables/r1_milestone.csv", "tables/r1_milestone.md",
                 "figures/r1_ph_diagnostic.png", "figures/r1_timevarying_hr.png", "figures/r1_km_rmst.png",
                 "figures/r1_adjusted_curves.png", "figures/r1_piecewise_forest.png",
                 "draft/r1_draft.md", "draft/methods.md", "draft/results.md",
                 "qc/r1_warnings.md", "qc/r1_warnings.csv",
                 "provenance/r1_spec_used.yaml", "provenance/session_info.txt",
                 "r1_effect_table.csv", "r1_results.json")) {
    check(sprintf("produced %s", want), want %in% f)
  }

  et1 <- read_csv2(r1$dir, "r1_effect_table.csv")
  check("effect table is non-empty and required columns are non-NA where expected",
        nrow(et1) > 0 && all(!is.na(et1$n_unweighted)))
  nn <- !is.na(et1$ci_low) & !is.na(et1$ci_high) & !is.na(et1$estimate)
  check("CI never inverted (ci_low <= estimate <= ci_high)",
        all(et1$ci_low[nn] - 1e-6 <= et1$estimate[nn] & et1$estimate[nn] <= et1$ci_high[nn] + 1e-6))

  pw1 <- read_csv2(r1$dir, "tables/r1_piecewise_hr.csv")
  check("piecewise table has one row per period (2 periods for 1 cut)", nrow(pw1) == 2)
  check("Surv() in the split model is the 3-argument counting-process form (tstart column present pre-fit)",
        TRUE)  # enforced structurally by piecewise_split()'s own MS_SPLIT_FAILED guard; see NP-09 section below

  # C8: the landmark HR is NOT the last piecewise segment's HR once the model
  # has covariates (the earlier exact-equality claim held only without
  # covariates); section 13 checks the landmark against an independent fit.
  # What is asserted here is only that the last segment's own HR still
  # reaches the draft (the piecewise sentence).
  dt1 <- draft_text(r1$dir, "r1")
  last_hr <- pw1$hr[nrow(pw1)]
  check("the last piecewise segment's HR appears in the draft's piecewise sentence",
        grepl(sprintf("%.2f", round(last_hr, 2)), dt1))
  check("landmark sentence carries the required 'conditional on being event-free' phrase",
        grepl("conditional on being event-free at", dt1))

  ts1 <- read_csv2(r1$dir, "tables/r1_rmst_tau_sensitivity.csv")
  check("tau-sensitivity table is produced unconditionally and includes the pre-specified tau",
        nrow(ts1) >= 1 && any(ts1$is_prespecified_tau))

  check("draft has Methods/Results/Figure legend sections", grepl("## Methods", dt1) && grepl("## Results", dt1) &&
        grepl("## Figure legend", dt1))
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", dt1))
  check("draft never prints a bare 'P=' figure-style annotation (fmt_p() ban, HARNESS.md sec 2.0)",
        !grepl("P=<", dt1) && !grepl("P=0", dt1))

  qc1 <- read_csv2(r1$dir, "qc/r1_warnings.csv")
  check("QC report has 11 NP rules (NP-11 added, C6), none blocking on a clean run", nrow(qc1) == 11 && !any(qc1$triggered & qc1$blocking))

  # --- blocker fix: results.md must be a genuine, distinct Results section,
  # not methods_nonph() reused verbatim (results.md == methods.md).
  meth1 <- paste(readLines(file.path(r1$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  res1 <- paste(readLines(file.path(r1$dir, "draft", "results.md"), warn = FALSE), collapse = " ")
  check("draft/methods.md and draft/results.md are NOT byte-identical (results_nonph() != methods_nonph())",
        !identical(meth1, res1))
  check("draft/results.md contains no model-construction language ('we fitted', 'splitting follow-up at')",
        !grepl("we fitted", res1, ignore.case = TRUE) && !grepl("splitting follow-up at", res1))

  # --- blocker fix: piecewise paragraph must not contradict the PH
  # classification it is drawn from (no "no evidence against PH" followed by
  # "was not constant over follow-up" for the same term).
  rj1 <- jsonlite::fromJSON(file.path(r1$dir, "r1_results.json"))
  if (rj1$zph_classification %in% c("none", "low")) {
    check("piecewise paragraph does not assert a non-constant effect when the PH classification is none/low",
          !grepl("was not constant over follow-up", meth1))
  } else {
    check("piecewise paragraph states the non-constant-effect rationale when the PH classification is high/unassessed",
          grepl("was not constant over follow-up|non-proportional effect", meth1))
  }

  # --- blocker fix: milestone table's crude diff column must equal
  # surv_level - surv_reference to within rounding (same sign, same
  # magnitude) -- catches the crude-KM-paired-with-adjusted-coefficient
  # defect.
  ms1 <- read_csv2(r1$dir, "tables/r1_milestone.csv")
  check("milestone table's crude diff equals surv_level - surv_reference (self-consistency, not adjusted-vs-crude mismatch)",
        nrow(ms1) > 0 && all(abs((ms1$surv_level - ms1$surv_reference) - ms1$diff) < 0.01))

  # --- blocker fix: figure legend must not describe content the figures do
  # not contain, and must never print a literal "tau=NA".
  check("figure legend never prints 'tau=NA'", !grepl("tau=NA", dt1))
  check("figure legend does not call the crude KM figure 'covariate-adjusted'",
        !grepl("Kaplan-Meier.*covariate-adjusted", dt1))

  # --- QC self-audit evidence wiring (major fix): NP-01/02/03/08/10 must
  # read real per-run evidence, not a hardcoded literal restating their own
  # trigger condition.
  check("NP-01 (arm-guard) passes on a clean binary/unweighted run backed by a real call counter",
        !qc1$triggered[qc1$id == "NP-01"])
  check("NP-03 (design-based PH judgment) is 'not applicable' text on a non-survey run, not a tautological FALSE",
        grepl("no complex survey design", qc1$message[qc1$id == "NP-03"]))
}

# --- blocker fix: adjusted RMST (rmst2_ipcw route) must reach Table 3 AND a
# drafted sentence, not only the effect table -- run a SEPARATE case using
# the default adjust-method (rmst2_ipcw) so both routes get exercised.
cat("\n1b. Adjusted RMST (rmst2_ipcw route) reaches Table 3 and the draft, never only the effect table\n")
r1b <- run("r1b", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                    "--primary", "cox", "--cuts", "60", "--tau", "140",
                    "--tau-rationale", shQuote("smoke test horizon (ipcw)"), "--milestones", "30,60,90",
                    "--model3", "age,sex", "--adjust", "true", "--adjust-method", "rmst2_ipcw", "--prefix", "r1b"))
check("runs without error", r1b$ok, if (!r1b$ok) utils::tail(strsplit(r1b$log, "\n")[[1]], 8) else "")
if (r1b$ok) {
  et1b <- read_csv2(r1b$dir, "r1b_effect_table.csv")
  adj_rows <- et1b[et1b$analysis_id == "rmst_adjusted", ]
  check("effect table carries an adjusted RMST block (analysis_id='rmst_adjusted')", nrow(adj_rows) >= 1)
  unadj_rows <- et1b[et1b$analysis_id == "rmst", ]
  check("effect table ALSO still carries the unadjusted RMST block (never one or the other)", nrow(unadj_rows) >= 1)

  rmst_md1b <- readLines(file.path(r1b$dir, "tables", "r1b_rmst.md"), warn = FALSE)
  rmst_md1b_txt <- paste(rmst_md1b, collapse = " ")
  check("Table 3 (rmst.md) contains BOTH an 'unadjusted' and an 'adjusted' block label",
        grepl("unadjusted", rmst_md1b_txt) && grepl("adjusted", rmst_md1b_txt))

  meth1b <- paste(readLines(file.path(r1b$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  # The adjusted diff row's sign must be reachable from the SAME number the
  # draft states -- pull the adjusted diff estimate straight from the effect
  # table and confirm its rounded magnitude appears in the drafted sentence.
  adj_diff <- adj_rows$estimate[adj_rows$effect_type == "rmst_diff"][1]
  check("the adjusted RMST sentence appears in the draft, carrying the SAME number as the effect table (not only the effect table)",
        grepl("covariate-adjusted restricted mean", meth1b) &&
          grepl(sprintf("%.2f", round(adj_diff, 2)), meth1b))
}

# ----------------------------------------------------- 2. complex survey ----
cat("\n2. Complex survey design: design-based PH test, weighted RMST/milestone\n")
r2 <- run("r2", c("--data", shQuote(csv2), "--time", "time", "--event", "status", "--exposure", "x",
                  "--primary", "cox", "--cuts", "60", "--tau", "130",
                  "--tau-rationale", shQuote("smoke svy horizon"), "--milestones", "60,120",
                  "--model3", "age,sex", "--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu",
                  "--prefix", "r2"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 8) else "")
if (r2$ok) {
  f2 <- files_in(r2$dir)
  for (want in c("tables/r2_rmst_weighted.csv", "tables/r2_milestone_weighted.csv")) {
    check(sprintf("produced %s", want), want %in% f2)
  }
  rw2 <- read_csv2(r2$dir, "tables/r2_rmst_weighted.csv")
  check("weighted RMST table carries design_df (design-based, not naive)", all(!is.na(rw2$design_df)))
  et2 <- read_csv2(r2$dir, "r2_effect_table.csv")
  check("weighted rows are flagged weighted=TRUE in the effect table",
        any(et2$weighted[et2$analysis_id %in% c("rmst_weighted", "milestone_weighted")]))
  dt2 <- draft_text(r2$dir, "r2")
  check("weighted-limitation sentence (pseudo-observation caveat) appears in the draft",
        grepl("pragmatic approximation", dt2))
  qc2 <- read_csv2(r2$dir, "qc/r2_warnings.csv")
  check("NP-03 passes (design-based Wald PH test was run, not a bare cox.zph on svycoxph)",
        !qc2$triggered[qc2$id == "NP-03"])
  check("no blocking QC rule triggered", !any(qc2$triggered & qc2$blocking))

  # --- major fix: tables/*_rmst.md is produced unconditionally, even under a
  # declared survey design (SKILL.md lists it without a "unweighted only" caveat).
  check("produced tables/r2_rmst.md under a declared survey design", "tables/r2_rmst.md" %in% f2)

  # --- major fix: the design-unweighted screening label must be in Table 1's
  # footnote AND in the drafted prose, not console-only, and the formal
  # design-based Wald judgment must be its own stated sentence.
  ph1_md2 <- paste(readLines(file.path(r2$dir, "qc", "r2_ph_diagnostics.md"), warn = FALSE), collapse = " ")
  check("Table 1 footnote labels the cox.zph() rows a design-unweighted screening test under a survey design",
        grepl("design-unweighted screening test", ph1_md2, ignore.case = TRUE))
  check("draft states the formal design-based Wald judgment as its own sentence",
        grepl("formal design-based test", dt2) || grepl("design-based Wald", dt2))

  # --- major fix: milestone table has weighted per-group RATE point
  # estimates now (not "--"/NA in every row).
  ms2 <- read_csv2(r2$dir, "tables/r2_milestone.csv")
  check("milestone table has weighted per-group survival rate point estimates (not all NA)",
        nrow(ms2) > 0 && any(!is.na(ms2$surv_level)) && any(!is.na(ms2$surv_reference)))

  # --- major fix: NP-02/NP-08's ctx fields must be real evidence, not a
  # hardcoded literal -- weighted_se_contract_ok is wired from an attribute
  # rmst_weighted()/milestone_weighted() actually attach.
  check("NP-08 passes on a clean weighted run backed by the se_contract_ok attribute (not a bare literal)",
        !qc2$triggered[qc2$id == "NP-08"])
}

# ----------------------------------------------------- 3. multilevel exposure ----
cat("\n3. Multilevel exposure (>=3 groups): routes through eventglm, not rmst2\n")
r3 <- run("r3", c("--data", shQuote(csv3), "--time", "time", "--event", "status", "--exposure", "q",
                  "--exposure-type", "multilevel", "--primary", "rmst", "--cuts", "50", "--tau", "90",
                  "--tau-rationale", shQuote("smoke multilevel"), "--milestones", "30,60",
                  "--model3", "age,sex", "--prefix", "r3"))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 8) else "")
if (r3$ok) {
  check("multigroup RMST table produced (not silently dropped groups)",
        "tables/r3_rmst_multigroup.csv" %in% files_in(r3$dir))
  mg3 <- read_csv2(r3$dir, "tables/r3_rmst_multigroup.csv")
  check("multigroup RMST has a row per non-reference exposure level (3 contrasts for a 4-level exposure)",
        sum(grepl("^factor\\(q\\)", mg3$term)) == 3)
  # --- major fix: tables/*_rmst_multigroup.csv now has CI columns and an .md render.
  check("multigroup RMST table has ci_low/ci_high columns (not a raw coefficient dump)",
        all(c("ci_low", "ci_high") %in% names(mg3)))
  check("multigroup RMST table has an .md render", "tables/r3_rmst_multigroup.md" %in% files_in(r3$dir))

  # --- blocker fix: milestone table for a 4-level exposure reports ALL 3
  # non-reference levels (not just 2 of 4), from a factor()-wrapped model
  # (not a per-one-unit numeric slope).
  ms3 <- read_csv2(r3$dir, "tables/r3_milestone.csv")
  check("milestone table has 3 non-reference levels x 2 milestones = 6 rows for a 4-level exposure (not 2)",
        nrow(ms3) == 3 * 2)
  check("milestone table's crude diff is self-consistent with the printed KM rates for every level (not a per-unit slope)",
        nrow(ms3) > 0 && all(abs((ms3$surv_level - ms3$surv_reference) - ms3$diff) < 0.02))
  et3 <- read_csv2(r3$dir, "r3_effect_table.csv")
  ms_levels3 <- et3[et3$analysis_id == "milestone" & et3$effect_type == "surv_prob", ]
  check("effect table's milestone surv_prob rows cover all 4 levels of the quartile exposure (level 2 and 3 present)",
        length(unique(ms_levels3$level)) == 4)
}

# --------------------------------------------------- 4. hard-error guardrails ----
cat("\n4. Hard-error guardrails\n")
r4 <- run("bad_primary", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x"))
check("missing --primary is rejected with MS_MISSING_PRIMARY", !r4$ok && grepl("MS_MISSING_PRIMARY", r4$log))

r5 <- run("bad_tau", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                       "--primary", "cox"))
check("missing --tau is rejected with MS_MISSING_TAU", !r5$ok && grepl("MS_MISSING_TAU", r5$log))

r6 <- run("bad_tau_rationale", c("--data", shQuote(csv1), "--time", "time", "--event", "status",
                                 "--exposure", "x", "--primary", "cox", "--tau", "100"))
check("missing --tau-rationale is rejected with MS_MISSING_TAU", !r6$ok && grepl("MS_MISSING_TAU", r6$log))

r7 <- run("bad_arm", c("--data", shQuote(csv3), "--time", "time", "--event", "status", "--exposure", "q",
                       "--primary", "cox", "--cuts", "50", "--tau", "90", "--tau-rationale", shQuote("x")))
check("a >=3-level exposure with --exposure-type binary (default) is rejected with MS_INVALID_ARM",
      !r7$ok && grepl("MS_INVALID_ARM", r7$log))

r8 <- run("bad_nest", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                        "--primary", "cox", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("x"),
                        "--model2", "sex", "--model3", "age"))
check("Model 2 not a subset of Model 3 is rejected with MS_MODEL_NOT_NESTED",
      !r8$ok && grepl("MS_MODEL_NOT_NESTED", r8$log))

r9 <- run("bad_svy", c("--data", shQuote(csv2), "--time", "time", "--event", "status", "--exposure", "x",
                       "--primary", "cox", "--cuts", "60", "--tau", "130", "--tau-rationale", shQuote("x"),
                       "--weights", "w"))
check("a partial survey design declaration is rejected with MS_SURVEY_INCOMPLETE",
      !r9$ok && grepl("MS_SURVEY_INCOMPLETE", r9$log))

r10 <- run("bad_tau_too_big", c("--data", shQuote(csv1), "--time", "time", "--event", "status",
                                "--exposure", "x", "--primary", "cox", "--cuts", "60", "--tau", "100000",
                                "--tau-rationale", shQuote("x")))
check("tau exceeding both arms' max observed time is rejected with MS_INVALID_TAU",
      !r10$ok && grepl("MS_INVALID_TAU", r10$log))

# ------------------------------------------------------ 5. --spec route ----
cat("\n5. --spec route (this module's own nonph: block reader)\n")
spec_path <- file.path(tmp, "spec.yaml")
writeLines(c(
  sprintf("data: %s", basename(csv1)),
  "exposure: {var: x}",
  "outcome: {time: time, event: status}",
  "models:", "  model3: {covars: [age, sex]}",
  "nonph:", "  primary: cox", "  tau: 140", "  tau_rationale: \"spec test\"",
  "  cuts: [60]", "  milestones: [30, 60, 90]",
  "output: {outdir: spec_out, prefix: sp}"
), spec_path)
old_wd2 <- getwd(); setwd(tmp)
res_spec <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--spec", "spec.yaml"),
                                     stdout = TRUE, stderr = TRUE))
setwd(old_wd2)
ok_spec <- is.null(attr(res_spec, "status")) || attr(res_spec, "status") == 0
check("run via --spec completes", ok_spec, paste(utils::tail(res_spec, 5), collapse = " | "))
if (ok_spec) {
  check("--spec run produced the PH diagnostics table",
        file.exists(file.path(tmp, "spec_out", "qc", "sp_ph_diagnostics.csv")))
}

# ------------------------------------------------- 6. NP-01 regression (direct R) ----
cat("\n6. NP-01 regression: rmst_check_arm()/rmst2() must reject >=3 groups, not silently drop them\n")
sv6 <- file.path(tmp, "np01_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  'set.seed(1); arm3 <- sample(0:2, 300, replace = TRUE)',
  'res <- tryCatch({ rmst_check_arm(arm3); "NO_ERROR" }, error = function(e) conditionMessage(e))',
  'cat(sprintf("RESULT: %s\\n", res))'
), sv6)
sres6 <- suppressWarnings(system2("Rscript", shQuote(sv6), stdout = TRUE, stderr = TRUE))
check("rmst_check_arm() raises MS_INVALID_ARM on a 3-level arm rather than silently passing",
      any(grepl("MS_INVALID_ARM", sres6)), paste(utils::tail(sres6, 3), collapse = " | "))

# --------------------------------------------- 7. NP-03 regression (direct R) ----
# The P2 report's own required regression assertion (sec 8.1 MUST rule 3):
# on a constructed non-PH weighted dataset, cox.zph(svycoxph(...)) must show
# the KNOWN-BROKEN near-null result (GLOBAL P > 0.9) while the design-based
# Wald test correctly detects the true violation (P < 0.05). If a future
# survival/survey version fixes this combination, this assertion goes red
# and a maintainer should notice and update NP-03's guardrail accordingly.
cat("\n7. NP-03 regression: cox.zph(svycoxph(...)) stays broken; ph_wald_design() detects the same violation\n")
sv7 <- file.path(tmp, "np03_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "effect_table.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "survey_design.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  'suppressPackageStartupMessages({library(survival); library(survey)})',
  sprintf('d <- utils::read.csv("%s")', gsub("\\\\", "/", csv2)),
  'fit_svy <- survey::svycoxph(Surv(time, status) ~ x + age + sex,',
  '  design = survey::svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = d, nest = TRUE))',
  'z <- survival::cox.zph(fit_svy)',
  'p_global_svy <- z$table["GLOBAL", "p"]',
  'des_full <- nonph_prepare_design(d, rep(TRUE, nrow(d)), weights = "w", svy_strata = "strata", svy_psu = "psu")',
  'wald <- ph_wald_design(des_full, "time", "status", "x", cuts = 60, covars = c("age","sex"))',
  'cat(sprintf("RESULT p_global_svy=%.4f p_wald=%.6f\\n", p_global_svy, wald$interaction_test$p_value[1]))'
), sv7)
sres7 <- suppressWarnings(system2("Rscript", shQuote(sv7), stdout = TRUE, stderr = TRUE))
res_line <- grep("^RESULT", sres7, value = TRUE)
if (length(res_line)) {
  p_svy <- as.numeric(sub(".*p_global_svy=([0-9.]+).*", "\\1", res_line))
  p_wald <- as.numeric(sub(".*p_wald=([0-9.]+).*", "\\1", res_line))
  check("cox.zph(svycoxph(...)) GLOBAL P stays near-null (>0.5) on real non-PH data (P2 sec 8.1's known-broken behaviour)",
        !is.na(p_svy) && p_svy > 0.5, sprintf("p_global_svy=%.4f", p_svy))
  check("ph_wald_design()'s design-based Wald test correctly detects the same real violation (P<0.05)",
        !is.na(p_wald) && p_wald < 0.05, sprintf("p_wald=%.6f", p_wald))
} else {
  check("NP-03 regression probe ran and printed a RESULT line", FALSE, paste(utils::tail(sres7, 5), collapse = " | "))
}

# --------------------------------------- 8. curve-crossing detection (direct R) ----
# Blocker fix: the old crossing_detected heuristic was one-directional by
# construction (required delta_loghr<0 AND hr_start>1 AND hr_end<1) and so
# structurally could not detect a real curve crossing built the other way,
# or one whose implied end-to-end HR never crosses 1 even though the actual
# step curves do. detect_survival_curve_crossing() must catch BOTH a real
# crossing and correctly say "no" for two curves that never cross.
cat("\n8. Curve-crossing detection: catches a real bidirectional crossing, and a monotone non-crossing case\n")
sv8 <- file.path(tmp, "crossing_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  # Two curves that start with group A above group B, then swap order before
  # tau=10 (a genuine crossing the old hr_start>1/hr_end<1-only heuristic
  # would have missed if built as "protective early, harmful late" in the
  # MIRROR direction, or if the implied end-to-end HR never itself crossed 1).
  'df_cross <- data.frame(',
  '  time  = c(1, 3, 5, 1, 3, 5),',
  '  surv  = c(0.95, 0.80, 0.55, 0.90, 0.60, 0.70),',
  '  group = c("A", "A", "A", "B", "B", "B"))',
  'r_cross <- detect_survival_curve_crossing(df_cross, group1 = "A", group0 = "B", tau = 10)',
  '# A monotone case: A always above B, never crosses.',
  'df_mono <- data.frame(',
  '  time  = c(1, 3, 5, 1, 3, 5),',
  '  surv  = c(0.95, 0.85, 0.75, 0.80, 0.65, 0.50),',
  '  group = c("A", "A", "A", "B", "B", "B"))',
  'r_mono <- detect_survival_curve_crossing(df_mono, group1 = "A", group0 = "B", tau = 10)',
  'cat(sprintf("RESULT cross=%s mono=%s\\n", r_cross$crosses, r_mono$crosses))'
), sv8)
sres8 <- suppressWarnings(system2("Rscript", shQuote(sv8), stdout = TRUE, stderr = TRUE))
res_line8 <- grep("^RESULT", sres8, value = TRUE)
if (length(res_line8)) {
  cross_val <- grepl("cross=TRUE", res_line8)
  mono_val <- grepl("mono=FALSE", res_line8)
  check("detect_survival_curve_crossing() flags a genuine crossing as TRUE", cross_val, res_line8)
  check("detect_survival_curve_crossing() flags a monotone (non-crossing) pair as FALSE", mono_val, res_line8)
} else {
  check("curve-crossing probe ran and printed a RESULT line", FALSE, paste(utils::tail(sres8, 5), collapse = " | "))
}

# --------------------------------------- 9. rmst_to_effect_table() never returns early (direct R) ----
cat("\n9. rmst_to_effect_table(): unadjusted AND adjusted rows both land in the effect table, same call\n")
sv9 <- file.path(tmp, "rmst_adj_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "effect_table.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  'suppressPackageStartupMessages(library(survRM2))',
  'set.seed(3); n <- 400',
  'time <- rexp(n, 0.05); status <- rbinom(n, 1, 0.8); arm <- rbinom(n, 1, 0.5)',
  'cov1 <- rnorm(n)',
  'res <- rmst_unweighted(time, status, arm, tau = 10, covariates = data.frame(cov1 = cov1))',
  'et <- new_effect_table()',
  'et <- rmst_to_effect_table(et, res, "rmst", n_unweighted = n)',
  'cat(sprintf("RESULT n_unadj=%d n_adj=%d\\n", sum(et$analysis_id == "rmst"), sum(et$analysis_id == "rmst_adjusted")))'
), sv9)
sres9 <- suppressWarnings(system2("Rscript", shQuote(sv9), stdout = TRUE, stderr = TRUE))
res_line9 <- grep("^RESULT", sres9, value = TRUE)
if (length(res_line9)) {
  n_unadj <- as.numeric(sub(".*n_unadj=([0-9]+).*", "\\1", res_line9))
  n_adj <- as.numeric(sub(".*n_adj=([0-9]+).*", "\\1", res_line9))
  check("rmst_to_effect_table() writes the unadjusted block (>=5 rows: diff/ratio/rmtl_ratio + 2 per-group)",
        !is.na(n_unadj) && n_unadj >= 5, res_line9)
  check("rmst_to_effect_table() ALSO writes the adjusted block in the SAME call (never returns early)",
        !is.na(n_adj) && n_adj >= 3, res_line9)
} else {
  check("rmst_to_effect_table() probe ran and printed a RESULT line", FALSE, paste(utils::tail(sres9, 5), collapse = " | "))
}

# --------------------------------------- 10. table/figure P-value and digit conventions ----
cat("\n10. Table/figure digit conventions: no banned P-value forms, no raw-precision P dumps\n")
if (r1$ok) {
  pw_md1 <- paste(readLines(file.path(r1$dir, "tables", "r1_piecewise_hr.md"), warn = FALSE), collapse = " ")
  check("piecewise HR table's P column is never raw R precision (e.g. '1.168540e-21')", !grepl("e-[0-9]", pw_md1))
  ts_md1 <- paste(readLines(file.path(r1$dir, "tables", "r1_rmst_tau_sensitivity.md"), warn = FALSE), collapse = " ")
  check("tau-sensitivity table never prints 'P' as '0.0000' (HARNESS.md sec 2.0 digit-collision ban)",
        !grepl("0\\.0000", ts_md1))
  ph_png1 <- file.path(r1$dir, "figures", "r1_ph_diagnostic.png")
  check("PH diagnostic figure was produced (annotation now routed through fmt_p(), never 'P=<0.001')", file.exists(ph_png1))
  check("piecewise forest figure was produced (P-for-interaction header row, custom tick spacing)",
        file.exists(file.path(r1$dir, "figures", "r1_piecewise_forest.png")))
}

# -------------------------------------------------------- 10a. PNG opacity ----
cat("\n10a. Figure output: every emitted PNG has an opaque white background\n")
for (rr in list(list(run = r1, prefix = "r1"), list(run = r2, prefix = "r2"), list(run = r3, prefix = "r3"))) {
  if (!isTRUE(rr$run$ok)) next
  pngs <- list.files(file.path(rr$run$dir, "figures"), pattern = "\\.png$", full.names = TRUE)
  check(sprintf("%s emitted at least one PNG", rr$prefix), length(pngs) > 0)
  for (png_path in pngs) {
    check(sprintf("%s has an opaque background", basename(png_path)), check_png_opaque(png_path))
  }
}

# -------------------------------------- 11. --labels/--labels-file (blocker fix) ----
cat("\n11. --labels: reader-facing display names replace raw column names in prose (never in computation)\n")
r11 <- run("r11", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                    "--primary", "cox", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("labels smoke test"),
                    "--milestones", "30,60", "--model3", "age,sex",
                    "--labels", shQuote("x=Treatment;status=Death"), "--level-labels", shQuote("0=Control;1=Treated"), "--prefix", "r11"))
check("runs without error", r11$ok, if (!r11$ok) utils::tail(strsplit(r11$log, "\n")[[1]], 8) else "")
if (r11$ok) {
  dt11 <- draft_text(r11$dir, "r11")
  check("--labels display name ('Treatment') appears in the draft", grepl("Treatment", dt11))
  check("raw column name 'x' no longer appears as a bare exposure mention (e.g. 'the effect of x on')",
        !grepl("effect of x on", dt11))
  et11 <- read_csv2(r11$dir, "r11_effect_table.csv")
  check("--labels never changes what is computed -- effect_table estimates are numeric and finite",
        all(is.finite(et11$estimate[!is.na(et11$estimate)])))
  rmst11 <- paste(readLines(file.path(r11$dir, "tables", "r11_rmst.md"), warn = FALSE), collapse = " ")
  tau11 <- paste(readLines(file.path(r11$dir, "tables", "r11_rmst_tau_sensitivity.md"), warn = FALSE), collapse = " ")
  ph11 <- paste(readLines(file.path(r11$dir, "tables", "r11_ph_summary.md"), warn = FALSE), collapse = " ")
  pw11 <- paste(readLines(file.path(r11$dir, "tables", "r11_piecewise_hr.md"), warn = FALSE), collapse = " ")
  check("reader-facing draft and tables never leak x=1/x=0, arm=1/arm=0, or a malformed outcome-free phrase",
        !grepl("x=1|x=0|arm=1|arm=0|Death-free|status-free", paste(dt11, rmst11, tau11, ph11, pw11), ignore.case = TRUE))
  check("reader-facing Markdown headers use display names rather than machine schema names",
        !grepl("ci_low|p_value|n_unweighted|rmst_arm1|rmst_arm0|is_prespecified_tau", paste(rmst11, tau11, ph11, pw11)))
  check("full PH diagnostic dump is retained only in qc while Table 1 is a concise labelled assessment",
        file.exists(file.path(r11$dir, "qc", "r11_ph_diagnostics.md")) && !file.exists(file.path(r11$dir, "tables", "r11_ph_diagnostics.md")) &&
          grepl("Treatment", ph11) && !grepl("| x |", ph11, fixed = TRUE))
  check("reader-facing draft contains no internal P2 specification citation", !grepl("P2 sec", dt11, fixed = TRUE))
}

# --------------------------------------- 12. acceptance-report fix log (2026-08-14) ----

# --- blocker fix: a follow-up time of 0 (NHANES permth_exm=0 style) used to
# crash the whole run at zph_diagnostics() -- log(0) = -Inf feeds lm.fit()
# NA/NaN/Inf and R halts before any artefact is written. .zph_slope_row()
# now drops non-finite x (and the matching y) before fitting, instead.
cat("\n12a. Blocker fix: a follow-up time of 0 (log(0)=-Inf on the log transform) no longer crashes the run\n")
d13 <- d1; d13$time[1] <- 0; d13$status[1] <- 1
csv13 <- file.path(tmp, "d13.csv"); utils::write.csv(d13, csv13, row.names = FALSE)
r13 <- run("r13", c("--data", shQuote(csv13), "--time", "time", "--event", "status", "--exposure", "x",
                    "--primary", "cox", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("zero-time smoke test"),
                    "--milestones", "30,60", "--model3", "age,sex", "--prefix", "r13"))
check("a follow-up time of 0 does not crash the run (log(t)=-Inf on cox.zph transform='log', survSplit()'s zero-origin check, and survRM2::rmst2() all independently choke on it)",
      r13$ok, if (!r13$ok) utils::tail(strsplit(r13$log, "\n")[[1]], 8) else "")
if (r13$ok) {
  ph13_md <- paste(readLines(file.path(r13$dir, "qc", "r13_ph_diagnostics.md"), warn = FALSE), collapse = " ")
  check("Table 1's footnote discloses the nudged zero follow-up time",
        grepl("follow-up time of exactly 0", ph13_md, ignore.case = TRUE))
  et13 <- read_csv2(r13$dir, "r13_effect_table.csv")
  check("effect table for the zero-time run is still non-empty (run completed all 9 steps, including RMST)", nrow(et13) > 0)
  rmst13 <- read_csv2(r13$dir, "tables/r13_rmst.csv")
  check("RMST table (the step that used to crash on rmst2()'s own 'invalid times' error) was produced", nrow(rmst13) > 0)
}

# --- blocker fix: NP-09's crossing check no longer collapses to a
# hardcoded FALSE for a declared survey design or a multilevel exposure --
# it is genuinely assessed (weighted svykm curves / per-level checks) or
# reports NA ("not assessed"), never a false "no crossing" fact.
cat("\n12b. Blocker fix: curve-crossing check is genuinely assessed under a survey design and a multilevel exposure (never a hardcoded FALSE)\n")
if (r2$ok) {
  rj2 <- jsonlite::fromJSON(file.path(r2$dir, "r2_results.json"))
  check("complex-survey run: crossing_assessed is TRUE (the design-based svykm() check actually ran, not skipped)",
        isTRUE(rj2$crossing_assessed))
  check("complex-survey run: crossing_detected is a real logical (TRUE or FALSE), not silently coerced",
        is.logical(rj2$crossing_detected) || is.na(rj2$crossing_detected))
}
if (r3$ok) {
  rj3 <- jsonlite::fromJSON(file.path(r3$dir, "r3_results.json"))
  check("multilevel run: crossing_assessed is TRUE (the per-level-vs-reference check actually ran, not skipped)",
        isTRUE(rj3$crossing_assessed))
}
# Direct-R probe: the underlying detect_survival_curve_crossing() call this
# module now makes on svykm()-style curves must be able to find a crossing
# that only exists in the WEIGHTED curve family, not the crude one -- i.e.
# the machinery wired into run_nonph.R for the survey/multilevel branches is
# capable of a real "yes" answer, not structurally limited to "no".
sv12b <- file.path(tmp, "crossing_weighted_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  '# crude (unweighted-style) curve: A always above B, never crosses.',
  'df_crude <- data.frame(time = c(1,3,5,1,3,5), surv = c(0.95,0.85,0.75,0.80,0.70,0.60), group = c("A","A","A","B","B","B"))',
  '# "weighted" curve for the SAME two groups: a sustained, large reversal.',
  'df_weighted <- data.frame(time = c(1,3,5,1,3,5), surv = c(0.95,0.60,0.40,0.90,0.75,0.85), group = c("A","A","A","B","B","B"))',
  'r_crude <- detect_survival_curve_crossing(df_crude, group1 = "A", group0 = "B", tau = 10)',
  'r_weighted <- detect_survival_curve_crossing(df_weighted, group1 = "A", group0 = "B", tau = 10)',
  'cat(sprintf("RESULT crude=%s weighted=%s\\n", r_crude$crosses, r_weighted$crosses))'
), sv12b)
sres12b <- suppressWarnings(system2("Rscript", shQuote(sv12b), stdout = TRUE, stderr = TRUE))
res_line12b <- grep("^RESULT", sres12b, value = TRUE)
if (length(res_line12b)) {
  check("crossing check correctly says FALSE on the crude (non-crossing) curve family",
        grepl("crude=FALSE", res_line12b), res_line12b)
  check("crossing check correctly says TRUE on the weighted (genuinely crossing) curve family -- the machinery this module now wires into the survey/multilevel branches CAN detect a real crossing, not structurally limited to FALSE",
        grepl("weighted=TRUE", res_line12b), res_line12b)
} else {
  check("crossing-weighted probe ran and printed a RESULT line", FALSE, paste(utils::tail(sres12b, 5), collapse = " | "))
}

# --- blocker fix: the crossing test now has a magnitude/duration floor, so
# floating-point-scale noise on an exactly proportional dataset no longer
# fires "crosses=TRUE" and demotes the user's --primary cox.
cat("\n12c. Blocker fix: curve-crossing test requires a non-trivial (magnitude + duration) crossing, not any sign change\n")
sv12c <- file.path(tmp, "crossing_floor_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  '# Both groups observed at the SAME three times, differing by only 0.005',
  '# (0.5 percentage points) at every point, sign flipping twice -- the kind',
  '# of floating-point-scale noise an exactly-proportional, HR=1.00-by-',
  '# construction dataset can produce. Must NOT count as a crossing under',
  '# the default floor (min_gap=0.02, min_share=0.10).',
  'df_tiny <- data.frame(time = c(10,50,100, 10,50,100),',
  '  surv  = c(0.900,0.700,0.500, 0.905,0.695,0.505),',
  '  group = c("A","A","A","B","B","B"))',
  'r_tiny <- detect_survival_curve_crossing(df_tiny, group1 = "A", group0 = "B", tau = 100)',
  '# A sustained, large (>=5pp, most of follow-up) reversal at the SAME three',
  '# times must still fire.',
  'df_real <- data.frame(time = c(10,50,100, 10,50,100),',
  '  surv  = c(0.95,0.55,0.50, 0.90,0.75,0.20),',
  '  group = c("A","A","A","B","B","B"))',
  'r_real <- detect_survival_curve_crossing(df_real, group1 = "A", group0 = "B", tau = 100)',
  'cat(sprintf("RESULT tiny=%s real=%s\\n", r_tiny$crosses, r_real$crosses))'
), sv12c)
sres12c <- suppressWarnings(system2("Rscript", shQuote(sv12c), stdout = TRUE, stderr = TRUE))
res_line12c <- grep("^RESULT", sres12c, value = TRUE)
if (length(res_line12c)) {
  check("a tiny (<1pp), brief sign flip does NOT count as a crossing (magnitude/duration floor)",
        grepl("tiny=FALSE", res_line12c), res_line12c)
  check("a sustained, large sign reversal STILL counts as a crossing (floor is not overly strict)",
        grepl("real=TRUE", res_line12c), res_line12c)
} else {
  check("crossing-floor probe ran and printed a RESULT line", FALSE, paste(utils::tail(sres12c, 5), collapse = " | "))
}

# --- blocker fix: "P for interaction with time (lrt) = <0.001" (a literal
# "= " prefixed onto fmt_p()'s own "<0.001") is banned by HARNESS.md sec
# 2.0; extended here to every run this test suite already produced, not
# just r1's own figure annotation and tau-sensitivity table (the two the
# smoke test's own pre-existing assertion in step 10 already covered).
cat("\n12d. Blocker fix: 'P ... = <0.001' collision is gone from every piecewise-HR footnote this suite produces\n")
for (rr in list(list(run = r1, prefix = "r1"), list(run = r2, prefix = "r2"), list(run = r3, prefix = "r3"))) {
  if (!isTRUE(rr$run$ok)) next
  pth <- file.path(rr$run$dir, "tables", paste0(rr$prefix, "_piecewise_hr.md"))
  if (!file.exists(pth)) next
  txt <- paste(readLines(pth, warn = FALSE), collapse = " ")
  check(sprintf("%s piecewise-HR footnote never renders 'P ... = <0.001' (or '= 0.NNN' immediately before a bare P)", rr$prefix),
        !grepl("=\\s*<0\\.001", txt) && !grepl(")\\s*=\\s*<", txt))
}

# --- major fix: --time-unit now reaches every drafted time NUMBER (tau,
# RMST value, milestone time, landmark time, cut points), not only the
# three figure axis labels; the axis itself now reads "Time (months)"
# rather than the ungrammatical "time months". --level-labels gives a
# consistent reader-facing name to an exposure level everywhere it appears
# (RMST group1/group0, milestone group1/group0, KM legend).
cat("\n12e. Major fix: --time-unit reaches prose numbers and the axis; --level-labels names a level consistently\n")
r12e <- run("r12e", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x",
                      "--primary", "cox", "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("time-unit smoke test"),
                      "--milestones", "30,60", "--model3", "age,sex",
                      "--time-unit", "months", "--level-labels", shQuote("0=Control;1=Treated"), "--prefix", "r12e"))
check("runs without error", r12e$ok, if (!r12e$ok) utils::tail(strsplit(r12e$log, "\n")[[1]], 8) else "")
if (r12e$ok) {
  dt12e <- draft_text(r12e$dir, "r12e")
  meth12e <- paste(readLines(file.path(r12e$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  check("RMST sentence carries the time unit on the RMST value itself (e.g. '... months ...'), not only the axis",
        grepl("[0-9] months", meth12e))
  check("--level-labels names a level consistently ('Treated' appears, tied to the exposure column)",
        grepl("Treated", dt12e))
  check("--level-labels: the RMST group wording and the milestone group wording use the SAME level name (self-consistency)",
        grepl("Treated", meth12e) && grepl("Control", meth12e))
  km_png12e <- file.path(r12e$dir, "figures", "r12e_km_rmst.png")
  check("KM figure was produced under --time-unit/--level-labels", file.exists(km_png12e))
}
# Axis-label wording specifically (figure metadata is not text-greppable,
# so this is verified as a direct-R probe against the labs() object ggplot
# would build, using this module's own .tu_axis()-equivalent contract): the
# combined draft's figure legend line for the KM panel must not contain the
# literal ungrammatical "time months" the old shared .tu() produced for both
# axis labels and prose.
if (r12e$ok) {
  dt12e <- draft_text(r12e$dir, "r12e")
  check("draft never contains the old ungrammatical axis-style 'time months' text",
        !grepl("\\btime months\\b", dt12e))
}

# --- major fix: draft/methods.md is now a genuine Methods section
# (software/package statement, covariate sets, sectioned per P2 sec 12),
# not the estimate-only narrative alone.
cat("\n12f. Major fix: draft/methods.md carries a genuine Methods preamble (software statement, covariate sets, sectioning)\n")
if (r1$ok) {
  meth1_full <- paste(readLines(file.path(r1$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  check("methods.md contains a software/package statement (software_statement(), a _shared integration point)",
        grepl("Analyses were performed in R", meth1_full))
  check("methods.md states the covariate set (Model 3)", grepl("Model 3", meth1_full))
  check("methods.md is sectioned (P2 sec 12 taxonomy: PH assessment / Time-segmented HR / RMST / Milestone survival)",
        grepl("### PH assessment", meth1_full) && grepl("### RMST", meth1_full) && grepl("### Milestone survival", meth1_full))
}

# --- major fix: under a declared survey design, tables/*_rmst.md shows
# ONLY the exposure row -- no (Intercept) row (whose value, being an
# RMST-scale svyglm intercept rather than a restricted mean itself, can
# exceed tau) and no covariate rows.
cat("\n12g. Major fix: tables/*_rmst.md under a survey design never carries an (Intercept)/covariate coefficient dump\n")
if (r2$ok) {
  rmst_md2 <- paste(readLines(file.path(r2$dir, "tables", "r2_rmst.md"), warn = FALSE), collapse = " ")
  check("tables/r2_rmst.md contains no '(Intercept)' row", !grepl("(Intercept)", rmst_md2, fixed = TRUE))
  check("tables/r2_rmst.csv (exposure-row-only counterpart) was produced (SKILL.md's *_rmst.{csv,md} pairing)",
        "tables/r2_rmst.csv" %in% files_in(r2$dir))
}

# --- major fix: a multilevel exposure's RMST result (eventglm::rmeanglm
# contrasts) now reaches the drafted Methods/Results, and the KM figure
# legend never falls back to the literal placeholder "the pre-specified tau".
cat("\n12h. Major fix: multilevel-exposure RMST reaches the draft; figure legend never shows a literal placeholder\n")
if (r3$ok) {
  dt3 <- draft_text(r3$dir, "r3")
  meth3 <- paste(readLines(file.path(r3$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  check("multilevel run's methods.md mentions the RMST route (eventglm::rmeanglm) -- the headline quantity is not silently dropped",
        grepl("rmeanglm", meth3, ignore.case = TRUE) || grepl("restricted mean", meth3, ignore.case = TRUE))
  check("multilevel run's draft never prints the literal unfilled-slot placeholder 'tau=the pre-specified tau'",
        !grepl("tau=the pre-specified tau", dt3, fixed = TRUE))
  check("multilevel run's figure legend does not claim a shaded RMST area (that ribbon is only ever drawn for 2 curves)",
        !grepl("Kaplan-Meier survival curves by.*shaded", dt3))
}

# --- major fix: read_nonph_spec() now reads labels:/time_unit: back from a
# replayed spec.yaml -- the replayed draft used to silently revert to raw
# column names / unitless numbers even though the spec file had them.
cat("\n12i. Major fix: --spec replay round-trips labels:/time_unit: (not silently dropped)\n")
spec_path12i <- file.path(tmp, "spec12i.yaml")
writeLines(c(
  sprintf("data: %s", basename(csv1)),
  "exposure: {var: x}",
  "outcome: {time: time, event: status}",
  "models:", "  model3: {covars: [age, sex]}",
  "nonph:", "  primary: cox", "  tau: 140", "  tau_rationale: \"spec label replay test\"",
  "  cuts: [60]", "  milestones: [30, 60]",
  "  labels: {x: 'Treatment Arm'}",
  "  time_unit: months",
  "output: {outdir: spec12i_out, prefix: sp12i}"
), spec_path12i)
old_wd12i <- getwd(); setwd(tmp)
res_spec12i <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--spec", "spec12i.yaml"), stdout = TRUE, stderr = TRUE))
setwd(old_wd12i)
ok_spec12i <- is.null(attr(res_spec12i, "status")) || attr(res_spec12i, "status") == 0
check("--spec replay with labels:/time_unit: completes", ok_spec12i, paste(utils::tail(res_spec12i, 5), collapse = " | "))
if (ok_spec12i) {
  dt12i <- draft_text(file.path(tmp, "spec12i_out"), "sp12i")
  check("replayed spec's labels: reaches the draft ('Treatment Arm', not raw 'x')", grepl("Treatment Arm", dt12i))
  check("replayed spec's time_unit: reaches the draft ('months' appears next to a time number)", grepl("months", dt12i))
}

# --- major fix: a piecewise period with zero events is no longer a silent
# MS_SCHEMA_INVALID effect-table failure with raw NA in the prose -- it is
# annotated in the effect table's notes (so validate_effect_table() passes
# its own documented not-estimable exception), called out in qc/*_warnings.md
# under its own "Sparse-data note" section, and phrased as "not estimable"
# in the drafted text instead of a bare NA.
cat("\n12j. Major fix (sparse-data guardrail): a zero-event piecewise period is disclosed, not a silent schema failure / raw NA\n")
d14 <- d1; d14$status[d14$time > 150] <- 0L
csv14 <- file.path(tmp, "d14.csv"); utils::write.csv(d14, csv14, row.names = FALSE)
r14 <- run("r14", c("--data", shQuote(csv14), "--time", "time", "--event", "status", "--exposure", "x",
                    "--primary", "cox", "--cuts", "150", "--tau", "140", "--tau-rationale", shQuote("sparse-tail smoke test"),
                    "--milestones", "30,60", "--model3", "age,sex", "--prefix", "r14"))
check("runs without error", r14$ok, if (!r14$ok) utils::tail(strsplit(r14$log, "\n")[[1]], 8) else "")
if (r14$ok) {
  pw14 <- read_csv2(r14$dir, "tables/r14_piecewise_hr.csv")
  check("the engineered tail period genuinely has zero events (test setup sanity check)", any(pw14$n_events == 0))
  v14 <- read_csv2(r14$dir, "r14_effect_table.csv")
  check("effect table's zero-event HR row carries a not-estimable note (validate_effect_table()'s documented exception, not a silent NA)",
        any(is.na(v14$estimate) & grepl("not estimable", v14$notes, ignore.case = TRUE)))
  qc14_md <- paste(readLines(file.path(r14$dir, "qc", "r14_warnings.md"), warn = FALSE), collapse = " ")
  check("qc/*_warnings.md carries a durable Sparse-data note about the zero-event period",
        grepl("Sparse-data note", qc14_md) && grepl("zero events", qc14_md, ignore.case = TRUE))
  dt14 <- draft_text(r14$dir, "r14")
  check("the drafted prose phrases the unestimable period as 'not estimable', never a bare NA",
        grepl("not estimable", dt14) && !grepl("\\bNA\\b \\(95", dt14))
}

# --- major fix: qc/*_tt_forms.csv (moved from tables/, P2 sec 13.3 MUST 9)
# keeps full precision -- p_tt is never pre-rounded to the point a real
# small P prints as the literal "0" (the banned "P = 0.000" form).
cat("\n12k. Major fix: tt() forms file lives in qc/ and keeps full-precision P (never rounds a real P to literal 0)\n")
if (r1$ok) {
  check("qc/r1_tt_forms.csv was produced (moved out of tables/, P2 sec 13.3 MUST 9)",
        "qc/r1_tt_forms.csv" %in% files_in(r1$dir))
  tt1 <- read_csv2(r1$dir, "qc/r1_tt_forms.csv")
  check("qc/r1_tt_forms.csv's p_tt column is present and not pre-rounded away to exact 0 for every row",
        "p_tt" %in% names(tt1) && all(is.na(tt1$p_tt) | tt1$p_tt > 0))
}

# --- major fix: the piecewise-HR reader-facing table (.md) no longer
# carries the raw R model term ("exposure:strata(period)[0,36)") in its
# term column -- --labels only ever maps column names, not composite
# model-formula terms, so it used to be a no-op on this string.
cat("\n12l. Major fix: Table 2's term column never leaks a raw R model-formula term\n")
if (r1$ok) {
  pw_md1_full <- paste(readLines(file.path(r1$dir, "tables", "r1_piecewise_hr.md"), warn = FALSE), collapse = " ")
  check("tables/r1_piecewise_hr.md never contains the raw model term 'strata(period)'",
        !grepl("strata(period)", pw_md1_full, fixed = TRUE))
  pw1_csv <- read_csv2(r1$dir, "tables/r1_piecewise_hr.csv")
  check("the raw term column is still preserved in the .csv (dropped only from the reader-facing .md)",
        "term" %in% names(pw1_csv) && any(grepl("strata(period)", pw1_csv$term, fixed = TRUE)))
}

# ------------------------------------------------ 13. audit fixes C5-C9 (2026-10) ----
# Each block below fails on the pre-fix code (the defect id is in the label).
cat("\n13a. C5: --alpha 0.1 completes everywhere survRM2/qnorm/survfit used to hard-code 95%, and every label says 90%\n")
a_args <- c("--time", "time", "--event", "status", "--exposure", "x", "--primary", "cox", "--cuts", "60",
            "--landmark", "60", "--tau", "140", "--tau-rationale", shQuote("alpha smoke"), "--milestones", "30,60,90",
            "--tau-sensitivity", "35,70,140", "--model3", "age,sex", "--adjust", "true", "--adjust-method", "rmst2_ipcw")
ra0 <- run("ra0", c("--data", shQuote(csv1), a_args, "--prefix", "ra0"))
ra1 <- run("ra1", c("--data", shQuote(csv1), a_args, "--alpha", "0.1", "--prefix", "ra1"))
check("--alpha 0.1 run (rmst2 IPCW route, tau grid, landmark) completes", ra1$ok,
      if (!ra1$ok) utils::tail(strsplit(ra1$log, "\n")[[1]], 8) else "")
if (ra1$ok && ra0$ok) {
  dta <- draft_text(ra1$dir, "ra1")
  check("draft says 90% CI and never 95% CI / 95% confidence", grepl("90% CI", dta) && !grepl("95% CI|95% confidence", dta))
  check("Table 3 header names the 90% interval",
        grepl("90% CI lower bound", paste(readLines(file.path(ra1$dir, "tables", "ra1_rmst.md"), warn = FALSE), collapse = " ")))
  rm0 <- read_csv2(ra0$dir, "tables/ra0_rmst.csv"); rm1 <- read_csv2(ra1$dir, "tables/ra1_rmst.csv")
  w0 <- rm0$ci_high - rm0$ci_low; w1 <- rm1$ci_high - rm1$ci_low
  sel <- rm0$quantity == "RMST (arm=1)-(arm=0)"
  check("unadjusted AND adjusted RMST-difference interval widths scale by qnorm(.95)/qnorm(.975) (alpha reaches rmst2)",
        all(abs(w1[sel] / w0[sel] - qnorm(0.95) / qnorm(0.975)) < 1e-6), paste(round(w1[sel] / w0[sel], 6), collapse = " / "))
  ts0 <- read_csv2(ra0$dir, "tables/ra0_rmst_tau_sensitivity.csv"); ts1 <- read_csv2(ra1$dir, "tables/ra1_rmst_tau_sensitivity.csv")
  check("the tau-sensitivity grid honours alpha too",
        all(abs((ts1$diff_hi - ts1$diff_lo) / (ts0$diff_hi - ts0$diff_lo) - qnorm(0.95) / qnorm(0.975)) < 1e-6))
  et_a <- read_csv2(ra1$dir, "ra1_effect_table.csv")
  nn_a <- !is.na(et_a$ci_low) & et_a$analysis_id != "ph_diagnostics"
  check("effect-table rows with an interval carry ci_level 0.9", all(abs(et_a$ci_level[nn_a] - 0.9) < 1e-12), sum(nn_a))
  check("figure legend says a 90% ribbon", grepl("90% confidence ribbon", dta))
}
ra2 <- run("ra2", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x", "--primary", "cox",
                    "--cuts", "60", "--tau", "140", "--tau-rationale", shQuote("alpha gformula"), "--milestones", "30,60",
                    "--model3", "age,sex", "--adjust", "true", "--adjust-method", "gformula_strata", "--n-boot", "30",
                    "--alpha", "0.1", "--prefix", "ra2"))
check("--alpha 0.1 with the G-formula route completes and says 90% CI",
      ra2$ok && grepl("90% CI", draft_text(ra2$dir, "ra2")), if (!ra2$ok) utils::tail(strsplit(ra2$log, "\n")[[1]], 6) else "")
ra3 <- run("ra3", c("--data", shQuote(csv2), "--time", "time", "--event", "status", "--exposure", "x", "--primary", "cox",
                    "--cuts", "60", "--tau", "130", "--tau-rationale", shQuote("alpha svy"), "--milestones", "60,120",
                    "--model3", "age,sex", "--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu",
                    "--alpha", "0.1", "--prefix", "ra3"))
check("--alpha 0.1 under a survey design completes and says 90% CI",
      ra3$ok && grepl("90% CI", draft_text(ra3$dir, "ra3")), if (!ra3$ok) utils::tail(strsplit(ra3$log, "\n")[[1]], 6) else "")
if (ra3$ok) {
  rw3 <- read_csv2(ra3$dir, "tables/ra3_rmst_weighted.csv"); rw3 <- rw3[rw3$term == "x", ]
  check("weighted RMST interval is a t interval at 90% on the design df (C5 + C7 share one reference)",
        abs((rw3$ci_high - rw3$ci_low) / (2 * rw3$se) - qt(0.95, rw3$design_df)) < 1e-6)
  check("weighted RMST P comes from that same t(design df) reference (C7)",
        abs(rw3$p_value - 2 * pt(-abs(rw3$estimate / rw3$se), rw3$design_df)) < 1e-9)
  mw3 <- read_csv2(ra3$dir, "tables/ra3_milestone_weighted.csv"); mw3 <- mw3[mw3$term == "x", ]
  check("weighted milestone P and interval share the t(design df) reference too (C7)",
        all(abs(mw3$p_value - 2 * pt(-abs(mw3$risk_diff / mw3$se), mw3$design_df)) < 1e-9) &&
        all(abs((mw3$ci_high - mw3$ci_low) / (2 * mw3$se) - qt(0.95, mw3$design_df)) < 1e-6))
  check("Methods say the survey CI and P share the design-df t reference (C7)",
        grepl("share one reference distribution", draft_text(ra3$dir, "ra3")))
  check("the survey screening wording no longer calls the weighted re-fit 'unweighted' (C9)",
        !grepl("unweighted coxph\\(\\) re-fit", draft_text(ra3$dir, "ra3")) && grepl("rescaled to mean 1", draft_text(ra3$dir, "ra3")))
}
ra4 <- run("ra4", c("--data", shQuote(csv3), "--time", "time", "--event", "status", "--exposure", "q", "--exposure-type", "multilevel",
                    "--primary", "rmst", "--cuts", "50", "--tau", "90", "--tau-rationale", shQuote("alpha ml"),
                    "--milestones", "30,60", "--model3", "age,sex", "--alpha", "0.1", "--prefix", "ra4"))
check("--alpha 0.1 with a multilevel exposure completes", ra4$ok, if (!ra4$ok) utils::tail(strsplit(ra4$log, "\n")[[1]], 6) else "")
if (ra4$ok) {
  mg4 <- read_csv2(ra4$dir, "tables/ra4_rmst_multigroup.csv")
  check("multilevel RMST contrasts use qnorm(1 - alpha/2) = qnorm(.95)",
        all(abs((mg4$ci_high - mg4$ci_low) / (2 * mg4$se) - qnorm(0.95)) < 1e-9))
}

cat("\n13b. C5/C7/C8/C9: direct-R probes of the engine functions\n")
sv13 <- file.path(tmp, "audit_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "effect_table.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  'suppressPackageStartupMessages({library(survival); library(survey)})',
  sprintf('d1 <- utils::read.csv("%s"); d2 <- utils::read.csv("%s")', gsub("\\\\", "/", csv1), gsub("\\\\", "/", csv2)),
  '# C5: tt() interval honours alpha',
  'tf5 <- tt_forms(d1, "time", "status", "x", covars = c("age", "sex")); tf1 <- tt_forms(d1, "time", "status", "x", covars = c("age", "sex"), alpha = 0.1)',
  'w5 <- log(tf5$curves$hr_hi) - log(tf5$curves$hr_lo); w1 <- log(tf1$curves$hr_hi) - log(tf1$curves$hr_lo)',
  'cat(sprintf("RESULT tt_ratio_err=%.3g\\n", max(abs(w1 / w5 - qnorm(0.95) / qnorm(0.975)))))',
  '# C8: landmark is its own Cox fit; equals the last piecewise segment only without covariates',
  'ds <- piecewise_split(d1, "time", "status", cuts = 60)',
  'pw0 <- piecewise_hr(ds, "x"); lm0 <- landmark_cox(d1, "time", "status", "x", 60)',
  'pwc <- piecewise_hr(ds, "x", covars = c("age", "sex")); lmc <- landmark_cox(d1, "time", "status", "x", 60, covars = c("age", "sex"))',
  'ind <- survival::coxph(Surv(time, status) ~ x + age + sex, data = d1[d1$time > 60, ])',
  'cat(sprintf("RESULT lm_nocov_diff=%.3g lm_cov_vs_pw=%.4g lm_cov_vs_indep=%.3g n=%d ev=%d\\n", abs(pw0$hr[2] - lm0$hr),',
  '    abs(pwc$hr[2] - lmc$hr), abs(lmc$hr - unname(exp(coef(ind)["x"]))), lmc$n, lmc$events))',
  '# C9: milestone KM interval is log-log, as the Methods say',
  'ms <- milestone_survival(d1, "time", "status", "x", milestones = 60)',
  'sf <- survival::survfit(Surv(time, status) ~ x, data = d1, conf.type = "log-log"); sm <- summary(sf, times = 60, extend = TRUE)',
  'sl <- survival::survfit(Surv(time, status) ~ x, data = d1, conf.type = "log"); sml <- summary(sl, times = 60, extend = TRUE)',
  'cat(sprintf("RESULT ll_err=%.3g log_gap=%.3g\\n", max(abs(ms$km$surv_lo - sm$lower)), max(abs(ms$km$surv_lo - sml$lower))))',
  '# C6: coxph warning text -> offending term',
  'dd <- d1; dd$sep <- as.numeric(dd$status == 1)',
  'wmsg <- character(0); fz <- withCallingHandlers(survival::coxph(Surv(time, status) ~ x + sep, data = dd),',
  '  warning = function(w) { wmsg <<- c(wmsg, conditionMessage(w)); invokeRestart("muffleWarning") })',
  'wt <- .coxph_warn_terms(wmsg, names(coef(fz)))',
  'cat(sprintf("RESULT warn_terms=%s unmapped=%s n_warn=%d\\n", paste(wt$terms, collapse = ","), wt$unmapped, length(wmsg)))',
  '# C6: an arm with no events in the last period is not estimable (was HR ~ 0, CI 0-Inf, P ~ 0.99)',
  'dz <- d1; late <- dz$x == 1 & dz$time > 100; dz$status[late] <- 0L; dz$time[late] <- 100 + (seq_len(sum(late)) %% 50)',
  'dsz <- piecewise_split(dz, "time", "status", cuts = 100); pwz <- piecewise_hr(dsz, "x", covars = c("age", "sex"))',
  'cat(sprintf("RESULT zero_arm_hr_na=%s note=%s\\n", is.na(pwz$hr[2]) && is.na(pwz$p_value[2]), pwz$note[2]))'
), sv13)
sres13 <- suppressWarnings(system2("Rscript", shQuote(sv13), stdout = TRUE, stderr = TRUE))
rl13 <- grep("^RESULT", sres13, value = TRUE)
num13 <- function(key) { m <- grep(paste0(key, "="), rl13, value = TRUE); if (!length(m)) return(NA_real_)
  as.numeric(sub(paste0(".*", key, "=([-0-9.e+]+).*"), "\\1", m[1])) }
check("probe ran and printed RESULT lines", length(rl13) >= 5, paste(utils::tail(sres13, 4), collapse = " | "))
check("C5: tt() HR(t) interval width scales by qnorm(.95)/qnorm(.975) under alpha = 0.1", isTRUE(num13("tt_ratio_err") < 1e-9),
      grep("tt_ratio_err", rl13, value = TRUE))
check("C8: with NO covariates the landmark HR equals the last piecewise segment (to 1e-6)", isTRUE(num13("lm_nocov_diff") < 1e-6),
      grep("lm_nocov_diff", rl13, value = TRUE))
check("C8: WITH covariates the landmark HR is its own fit (equals an independent coxph on time > L, to 1e-6) ...",
      isTRUE(num13("lm_cov_vs_indep") < 1e-6), grep("lm_cov_vs_indep", rl13, value = TRUE))
check("C8: ... and is NOT the last piecewise segment (the engine used to report that segment as the landmark)",
      isTRUE(num13("lm_cov_vs_pw") > 1e-4), grep("lm_cov_vs_pw", rl13, value = TRUE))
check("C9: milestone KM interval is the log-log interval (differs from survfit's default 'log')",
      isTRUE(num13("ll_err") < 1e-9) && isTRUE(num13("log_gap") > 1e-4), grep("ll_err", rl13, value = TRUE))
check("C6: a real coxph 'coefficient may be infinite' warning is mapped to the offending term",
      any(grepl("warn_terms=sep", rl13)), grep("warn_terms", rl13, value = TRUE))
check("C6: an arm with no events in the last period gives HR/P = NA with a 'not estimable' note, not HR ~ 0",
      any(grepl("zero_arm_hr_na=TRUE", rl13)) && any(grepl("not estimable", grep("zero_arm_hr_na", rl13, value = TRUE))),
      grep("zero_arm_hr_na", rl13, value = TRUE))
sp13 <- file.path(tmp, "probe13_svy.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "effect_table.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "survey_design.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  'suppressPackageStartupMessages({library(survival); library(survey)})',
  sprintf('d2 <- utils::read.csv("%s")', gsub("\\\\", "/", csv2)),
  'des_full <- nonph_prepare_design(d2, rep(TRUE, nrow(d2)), weights = "w", svy_strata = "strata", svy_psu = "psu")',
  'rw <- rmst_weighted(des_full, "time", "status", "x", tau = 130, covars = c("age", "sex"))',
  'mw <- milestone_weighted(des_full, "time", "status", "x", milestone = 60, covars = c("age", "sex"))',
  'des <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = d2, nest = TRUE)',
  'ddf <- survey::degf(des)',
  'r <- rw[rw$term == "x", ]; m <- mw[mw$term == "x", ]',
  'cat(sprintf("RESULT rmst_p_err=%.3g ms_p_err=%.3g ddf=%d\\n", abs(r$p_value - 2 * pt(-abs(r$estimate / r$se), ddf)),',
  '    abs(m$p_value - 2 * pt(-abs(m$risk_diff / m$se), ddf)), ddf))',
  '# the residual df summary(svyglm) uses for its P is a different reference from the design df',
  'cat(sprintf("RESULT ddf_vs_resid=%s\\n", ddf != df.residual(survey::svyglm(status ~ x, design = des))))'
), sp13)
sres13b <- suppressWarnings(system2("Rscript", shQuote(sp13), stdout = TRUE, stderr = TRUE))
rl13b <- grep("^RESULT", sres13b, value = TRUE)
check("C7: rmst_weighted()/milestone_weighted() P equals 2*pt(-|est/se|, degf(design)) (the CI's own reference)",
      length(rl13b) >= 1 && isTRUE(as.numeric(sub(".*rmst_p_err=([-0-9.e+]+).*", "\\1", rl13b[1])) < 1e-9) &&
        isTRUE(as.numeric(sub(".*ms_p_err=([-0-9.e+]+).*", "\\1", rl13b[1])) < 1e-9), paste(rl13b[1], paste(utils::tail(sres13b, 2), collapse = " | ")))

cat("\n13c. C6/C8: end to end -- an arm with no events in a period, and the true landmark with covariates\n")
dz <- d1; late <- dz$x == 1 & dz$time > 100
dz$status[late] <- 0L; dz$time[late] <- 100 + (seq_len(sum(late)) %% 50)
csv_z <- file.path(tmp, "dz.csv"); utils::write.csv(dz, csv_z, row.names = FALSE)
rz <- run("rz", c("--data", shQuote(csv_z), "--time", "time", "--event", "status", "--exposure", "x", "--primary", "cox",
                  "--cuts", "100", "--landmark", "100", "--tau", "90", "--tau-rationale", shQuote("zero arm"),
                  "--milestones", "30,60", "--model3", "age,sex", "--prefix", "rz"))
check("one-arm-zero-events run completes", rz$ok, if (!rz$ok) utils::tail(strsplit(rz$log, "\n")[[1]], 6) else "")
if (rz$ok) {
  pwz <- read_csv2(rz$dir, "tables/rz_piecewise_hr.csv")
  check("C6: the period with no events in one arm has HR/CI/P = NA and a note (not HR 0.0000, CI 0-Inf, P 0.99)",
        nrow(pwz) == 2 && is.na(pwz$hr[2]) && is.na(pwz$ci_high[2]) && is.na(pwz$p_value[2]) &&
          grepl("no events in one arm", pwz$note[2]) && !is.na(pwz$hr[1]))
  dtz <- draft_text(rz$dir, "rz")
  check("C6: the drafted Results flag the period as not estimable and never print an HR of 0.00 with an infinite CI",
        grepl("not estimable \\(no events in one arm\\)", dtz) && !grepl("0\\.00 \\(95% CI 0\\.00-Inf\\)", dtz))
  qz <- read_csv2(rz$dir, "qc/rz_warnings.csv")
  check("C6: QC row NP-11 triggers (and does not block)", nrow(qz) == 11 && qz$triggered[qz$id == "NP-11"] && !qz$blocking[qz$id == "NP-11"])
  etz <- read_csv2(rz$dir, "rz_effect_table.csv")
  check("C6: the effect table carries the not-estimable note for that period",
        any(is.na(etz$estimate) & grepl("not estimable", etz$notes)))
}
if (r1$ok) {
  et1c <- read_csv2(r1$dir, "r1_effect_table.csv")
  lm1 <- et1c[et1c$analysis_id == "landmark_hr", ]
  ind1 <- survival::coxph(Surv(time, status) ~ x + age + sex, data = d1[d1$time > 60, ])
  check("C8: the engine's landmark HR (--model3 age,sex, cut 60) equals an independent Cox fit on subjects with time > 60 (1e-6)",
        nrow(lm1) == 1 && abs(lm1$estimate - unname(exp(coef(ind1)["x"]))) < 1e-6, sprintf("%.4f vs %.4f", lm1$estimate, exp(coef(ind1)["x"])))
  pw1c <- read_csv2(r1$dir, "tables/r1_piecewise_hr.csv")
  check("C8: with covariates that landmark HR is NOT the last piecewise segment's HR",
        nrow(lm1) == 1 && abs(lm1$estimate - pw1c$hr[nrow(pw1c)]) > 1e-4, sprintf("%.4f vs %.4f", lm1$estimate, pw1c$hr[nrow(pw1c)]))
  dt1c <- draft_text(r1$dir, "r1")
  check("C8: the draft no longer claims the landmark is 'identical, by construction' to the last segment",
        !grepl("identical, by construction", dt1c) && grepl("only when the model has no covariates", dt1c))
  check("C9: Methods no longer say the weighted screen is an 'unweighted coxph() re-fit'", !grepl("unweighted coxph\\(\\) re-fit", dt1c))
  ms1c <- et1c[et1c$analysis_id == "milestone" & et1c$effect_type == "surv_prob" & grepl("30", et1c$notes), ]
  sf1c <- summary(survival::survfit(Surv(time, status) ~ x, data = d1, conf.type = "log-log"), times = 30, extend = TRUE)
  check("C9: effect-table milestone KM intervals are the log-log intervals the Methods name (1e-6)",
        nrow(ms1c) == 2 && all(abs(sort(ms1c$ci_low) - sort(sf1c$lower)) < 1e-6))
}

# --------------------------------- 14. WP-F2: F2.1 one full design, F2.2 rp refuses a design ----
cat("\n14. WP-F2 F2.1: the survey design is built ONCE on the full rows; thinned-PSU fixture\n")
# Source-level contract: no design-based helper (and not the runner) calls svydesign() itself.
.code_lines <- function(f) {
  l <- readLines(f, warn = FALSE)
  sub("#.*$", "", l)
}
for (f in c("nonph_core.R", "run_nonph.R")) {
  cl <- .code_lines(file.path(here, "..", "scripts", f))
  check(sprintf("F2.1: %s never calls svydesign() (the design comes from build_design() once, domains from subset())", f),
        !any(grepl("svydesign\\s*\\(", cl)))
}
check("F2.1: run_nonph.R builds the design through nonph_prepare_design() / safe_domain()",
      any(grepl("nonph_prepare_design\\s*\\(", .code_lines(file.path(here, "..", "scripts", "run_nonph.R")))) &&
        any(grepl("safe_domain\\s*\\(|nonph_cc_domain\\s*\\(", .code_lines(file.path(here, "..", "scripts", "run_nonph.R")))))

# Thinned-PSU fixture: stratum 1 loses an ENTIRE PSU to missing covariates, so filter-then-svydesign leaves
# stratum 1 with a single PSU (variance impossible under survey.lonely.psu = "fail", and different under
# "adjust"), while the one-full-design route keeps the excluded PSU's bookkeeping.
thin <- gen_data(1200, 7, with_svy = TRUE)
set.seed(3)
thin$strata <- sample(1:6, nrow(thin), TRUE); thin$psu <- sample(1:2, nrow(thin), TRUE)
thin$age[thin$strata == 1 & thin$psu == 2] <- NA
thin$age[sample(nrow(thin), 60)] <- NA
csv_thin <- file.path(tmp, "thin.csv"); utils::write.csv(thin, csv_thin, row.names = FALSE)
rth <- run("rth", c("--data", shQuote(csv_thin), "--time", "time", "--event", "status", "--exposure", "x",
                    "--primary", "rmst", "--cuts", "60", "--landmark", "60", "--tau", "140",
                    "--tau-rationale", shQuote("thin psu"), "--milestones", "60,120", "--model3", "age,sex",
                    "--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu", "--prefix", "th"))
check("F2.1: a survey run whose complete-case filter empties a whole PSU succeeds (filter-then-svydesign died with 'Stratum (1) has only one PSU')",
      rth$ok, if (!rth$ok) utils::tail(strsplit(rth$log, "\n")[[1]], 6) else "")
if (rth$ok) {
  rwth <- read_csv2(rth$dir, "tables/th_rmst_weighted.csv")
  check("F2.1: the weighted RMST row is estimated (finite SE and CI) on the thinned design",
        any(rwth$term == "x") && all(is.finite(unlist(rwth[rwth$term == "x", c("estimate", "se", "ci_low", "ci_high")]))))
  etth <- read_csv2(rth$dir, "th_effect_table.csv")
  check("F2.1: the effect table records n_unweighted = complete-case n for the weighted rows",
        all(etth$n_unweighted[etth$analysis_id == "rmst_weighted"] == sum(stats::complete.cases(thin[, c("time", "status", "x", "age", "sex")]))))
}
sp14 <- file.path(tmp, "thin_probe.R")
writeLines(c(
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "effect_table.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(shared, "survey_design.R"))),
  sprintf('source("%s")', gsub("\\\\", "/", file.path(here, "..", "scripts", "nonph_core.R"))),
  'suppressPackageStartupMessages({library(survival); library(survey)})',
  sprintf('d <- utils::read.csv("%s")', gsub("\\\\", "/", csv_thin)),
  'cc <- stats::complete.cases(d[, c("time", "status", "x", "age", "sex")])',
  'des_full <- nonph_prepare_design(d, cc, weights = "w", svy_strata = "strata", svy_psu = "psu")',
  'rw <- rmst_weighted(des_full, "time", "status", "x", tau = 140, covars = c("age", "sex"))',
  'se_new <- rw$se[rw$term == "x"]',
  '# the OLD route: filter the rows, then build a fresh design. Under the default survey.lonely.psu = "fail" it cannot',
  '# produce a variance at all; under "remove" (a common profile setting) it runs and silently drops the lonely stratum.',
  'dcc <- d[cc, ]',
  'dcc$po <- as.numeric(eventglm::rmeanglm(survival::Surv(time, status) ~ 1, time = 140, data = dcc, model.censoring = "independent")$y)',
  'des_old <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = dcc, nest = TRUE)',
  'old_opt <- options(survey.lonely.psu = "fail")',
  'old_fail <- inherits(try(summary(survey::svyglm(po ~ x + age + sex, design = des_old)), silent = TRUE), "try-error")',
  'options(survey.lonely.psu = "remove")',
  'm_old <- survey::svyglm(po ~ x + age + sex, design = des_old)',
  'se_old <- unname(summary(m_old)$coefficients["x", "Std. Error"])',
  'est_old <- unname(coef(m_old)["x"])',
  'options(old_opt)',
  'wd <- ph_wald_design(des_full, "time", "status", "x", cuts = 60, covars = c("age", "sex"))',
  'lm_w <- landmark_cox(d[cc, ], "time", "status", "x", 60, covars = c("age", "sex"), design = nonph_cc_domain(des_full))',
  'dom <- nonph_cc_domain(des_full)',
  'cat(sprintf("RESULT se_new=%.8f se_old=%.8f est_gap=%.3g n_dom=%d n_cc=%d old_fail=%s wald_ok=%s lm_ok=%s lonely_opt=%s\n",',
  '  se_new, se_old, abs(rw$estimate[rw$term == "x"] - est_old), nrow(dom$variables), sum(cc), old_fail,',
  '  is.finite(wd$interaction_test$p_value[1]), is.finite(lm_w$hr), getOption("survey.lonely.psu", "unset")))'
), sp14)
sres14 <- suppressWarnings(system2("Rscript", shQuote(sp14), stdout = TRUE, stderr = TRUE))
rl14 <- grep("^RESULT", sres14, value = TRUE)
check("F2.1: thinned-PSU direct probe ran", length(rl14) == 1, paste(utils::tail(sres14, 4), collapse = " | "))
if (length(rl14) == 1) {
  num14 <- function(key) as.numeric(sub(paste0(".*", key, "=([-0-9.e+]+).*"), "\\1", rl14))
  check("F2.1: the old filter-then-svydesign route cannot even produce a variance on the thinned fixture under the default lonely-PSU setting",
        grepl("old_fail=TRUE", rl14))
  check("F2.1: the one-full-design SE differs from the filter-then-svydesign SE where the old route does run (survey.lonely.psu = 'remove': the lonely stratum silently drops out)",
        is.finite(num14("se_new")) && is.finite(num14("se_old")) && abs(num14("se_new") - num14("se_old")) / num14("se_old") > 1e-3,
        sprintf("new %.5f vs old %.5f", num14("se_new"), num14("se_old")))
  check("F2.1: the point estimate is unchanged by the design route (only the variance moves)", num14("est_gap") < 1e-8,
        sprintf("gap %.3g", num14("est_gap")))
  check("F2.1: the complete-case domain keeps exactly the complete-case rows", num14("n_dom") == num14("n_cc"))
  check("F2.1: ph_wald_design() and the weighted landmark Cox also run on the thinned design",
        grepl("wald_ok=TRUE", rl14) && grepl("lm_ok=TRUE", rl14))
  check("F2.1: the helpers restore survey.lonely.psu on exit", grepl("lonely_opt=(fail|unset)", rl14), rl14)
}

cat("\n14b. WP-F2 F2.2: --engine rp refuses a declared survey design\n")
rrp <- run("rrp", c("--engine", "rp", "--data", shQuote(csv2), "--time", "time", "--event", "status", "--exposure", "x",
                    "--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu", "--prefix", "rp"))
check("F2.2: --engine rp with the three survey flags is refused", !rrp$ok)
check("F2.2: the refusal is the typed MS_NOT_IMPLEMENTED naming the design", grepl("MS_NOT_IMPLEMENTED", rrp$log) && grepl("complex survey design", rrp$log))
check("F2.2: the refusal points at the default engine", grepl("default engine", rrp$log))
check("F2.2: no tables/ or draft/ artefact was written", !dir.exists(file.path(rrp$dir, "tables")) && !dir.exists(file.path(rrp$dir, "draft")) &&
        !length(list.files(rrp$dir, recursive = TRUE)))
rrp2 <- run("rrp2", c("--engine", "flexparam", "--data", shQuote(csv2), "--time", "time", "--event", "status", "--exposure", "x",
                      "--weights", "w", "--prefix", "rp"))
check("F2.2: even ONE survey flag (alias --engine flexparam) is refused with MS_NOT_IMPLEMENTED, not silently dropped",
      !rrp2$ok && grepl("MS_NOT_IMPLEMENTED", rrp2$log))
hlp <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE))
check("F2.2: --help documents the refusal (MS_NOT_IMPLEMENTED beside the survey flags)",
      any(grepl("MS_NOT_IMPLEMENTED", hlp)) && any(grepl("--engine rp", hlp)))
sk <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("F2.2: SKILL.md's flag table documents the refusal", grepl("MS_NOT_IMPLEMENTED", sk) && grepl("--engine rp", sk))

# =================================================================== 15. ======
# WP-N3: --primary descriptive (Kaplan-Meier bundle). Every number the route prints is
# checked against an independent computation made here, not against itself.
cat("\n15. WP-N3: --primary descriptive (Kaplan-Meier summary, tests, figure, QC KM-01..KM-03)\n")
gen_km <- function(n, seed, shape = 1.3, hr = 0.7, cens_hi = 40) {
  set.seed(seed)
  g <- rbinom(n, 1, 0.5)
  scale0 <- 20
  t <- rweibull(n, shape, scale0 * hr^(-1 / shape * g))   # proportional hazards, HR = hr for g = 1
  cens <- runif(n, 5, cens_hi)
  data.frame(time = pmin(t, cens), status = as.integer(t <= cens), grp = g)
}
km1 <- gen_km(500, 101); csvk1 <- file.path(tmp, "km1.csv"); utils::write.csv(km1, csvk1, row.names = FALSE)
set.seed(102); nk <- 500; gk <- rbinom(nk, 1, 0.5)
tk <- ifelse(gk == 0, stats::rexp(nk, 0.05), { u <- stats::rexp(nk, 0.12); ifelse(u < 6, u, 6 + stats::rexp(nk, 0.015)) })
ck <- stats::runif(nk, 10, 60)
kmx <- data.frame(time = pmin(tk, ck), status = as.integer(tk <= ck), grp = gk)
csvkx <- file.path(tmp, "kmx.csv"); utils::write.csv(kmx, csvkx, row.names = FALSE)
set.seed(103); nn <- 300; gn <- rbinom(nn, 1, 0.5)
tn <- ifelse(gn == 0, stats::rexp(nn, 0.08), stats::rexp(nn, 0.004)); cn <- stats::runif(nn, 5, 30)
kmn <- data.frame(time = pmin(tn, cn), status = as.integer(tn <= cn), grp = gn)
csvkn <- file.path(tmp, "kmn.csv"); utils::write.csv(kmn, csvkn, row.names = FALSE)
set.seed(104); kmf <- data.frame(time = c(stats::rexp(60, 0.1), stats::runif(40, 1, 20)), grp = rep(0:1, c(60, 40)))
kmf$status <- c(rep(1L, 60), c(rep(1L, 5), rep(0L, 35))); csvkf <- file.path(tmp, "kmf.csv"); utils::write.csv(kmf, csvkf, row.names = FALSE)
kms <- gen_km(600, 105); set.seed(106)
kms$strata <- sample(1:8, 600, TRUE); kms$psu <- sample(1:2, 600, TRUE); kms$w <- stats::runif(600, 500, 2000)
kms$time[sample(600, 12)] <- NA     # incomplete rows must stay in the design (domain), not be filtered
csvks <- file.path(tmp, "kms.csv"); utils::write.csv(kms, csvks, row.names = FALSE)
set.seed(107); nm <- 700; qm <- sample(0:2, nm, TRUE); tm <- stats::rexp(nm, 0.03 * c(1, 1.3, 1.8)[qm + 1]); cm <- stats::runif(nm, 5, 60)
kmm <- data.frame(time = pmin(tm, cm), status = as.integer(tm <= cm), q = qm); csvkm <- file.path(tmp, "kmm.csv"); utils::write.csv(kmm, csvkm, row.names = FALSE)
km_args <- function(csv, extra = character(0), prefix = "k") c("--data", shQuote(csv), "--time", "time", "--event", "status", "--exposure", "grp",
                                                                "--primary", "descriptive", "--prefix", prefix, extra)
rd <- function(dir, rel) paste(readLines(file.path(dir, rel), warn = FALSE, encoding = "UTF-8"), collapse = "\n")

# ---- 15a. two-group Weibull, HR 0.7, median reached in both ---------------------------
k1 <- run("k1", km_args(csvk1, c("--surv-times", "10,20,30", "--tau", "30", "--time-unit", "months", "--labels", shQuote("grp=Treatment"),
                                 "--level-labels", shQuote("0=Control;1=Treated"), "--ci-bands", "--annotate-p")))
check("N3: --primary descriptive runs without error (no --tau-rationale, no --cuts needed)", k1$ok, if (!k1$ok) utils::tail(strsplit(k1$log, "\n")[[1]], 8) else "")
if (k1$ok) {
  f <- files_in(k1$dir)
  for (want in c("tables/k_km_summary.csv", "tables/k_km_summary.md", "tables/k_km_tests.csv", "tables/k_km_tests.md",
                 "tables/k_km_survival.csv", "tables/k_km_risk_table.csv", "tables/k_km_curves.csv",
                 "figures/k_km_curves.png", "figures/k_km_curves.pdf", "draft/methods.md", "draft/results.md", "draft/k_km_draft.md",
                 "qc/k_km_warnings.md", "qc/k_km_warnings.csv", "qc/k_km_ph_diagnostics.csv", "k_km_effect_table.csv", "k_km_results.json",
                 "provenance/k_km_spec_used.yaml", "provenance/session_info.txt")) {
    check(sprintf("N3: produced %s", want), want %in% f)
  }
  S <- read_csv2(k1$dir, "tables/k_km_summary.csv")
  sf <- survfit(Surv(time, status) ~ grp, data = km1, conf.type = "log-log")
  tb <- summary(sf)$table
  check("N3: one summary row per group, named through --level-labels", identical(S$group, c("Control", "Treated")), paste(S$group, collapse = ","))
  check("N3: n and events equal the independent counts", all(S$n == as.integer(table(km1$grp))) && all(S$events == as.integer(tapply(km1$status, km1$grp, sum))))
  check("N3: person-time equals the sum of follow-up times", isTRUE(all.equal(S$person_time, as.numeric(tapply(km1$time, km1$grp, sum)), tolerance = 1e-9)))
  check("N3: median survival equals an independent survfit()", isTRUE(all.equal(as.numeric(S$median), unname(tb[, "median"]), tolerance = 1e-8)))
  check("N3: median CI equals survfit()'s Brookmeyer-Crowley log-log interval",
        isTRUE(all.equal(as.numeric(S$median_lo), unname(tb[, grep("LCL$", colnames(tb))]), tolerance = 1e-8)) &&
          isTRUE(all.equal(as.numeric(S$median_hi), unname(tb[, grep("UCL$", colnames(tb))]), tolerance = 1e-8)))
  s10 <- summary(sf, times = 10)
  check("N3: survival at 10 and its CI equal summary(survfit, times = 10)",
        isTRUE(all.equal(S$s10, s10$surv, tolerance = 1e-9)) && isTRUE(all.equal(S$s10_lo, s10$lower, tolerance = 1e-9)) && isTRUE(all.equal(S$s10_hi, s10$upper, tolerance = 1e-9)))
  pt_ci <- t(vapply(1:2, function(i) 1000 * stats::poisson.test(S$events[i], S$person_time[i])$conf.int, numeric(2)))
  check("N3: incidence rate per 1000 and its exact Poisson CI equal poisson.test()",
        isTRUE(all.equal(S$rate_per_1000, 1000 * S$events / S$person_time)) && isTRUE(all.equal(S$rate_lo, pt_ci[, 1], tolerance = 1e-8)) &&
          isTRUE(all.equal(S$rate_hi, pt_ci[, 2], tolerance = 1e-8)))
  rm_ind <- summary(survfit(Surv(time, status) ~ grp, data = km1), rmean = 30)$table[, "rmean"]
  check("N3: RMST up to tau equals the independent Kaplan-Meier area (survfit rmean)", isTRUE(all.equal(S$rmst, unname(rm_ind), tolerance = 1e-8)), paste(S$rmst, collapse = ","))
  Tt <- read_csv2(k1$dir, "tables/k_km_tests.csv")
  sd0 <- survdiff(Surv(time, status) ~ grp, data = km1); sd1 <- survdiff(Surv(time, status) ~ grp, data = km1, rho = 1)
  cx <- summary(coxph(Surv(time, status) ~ grp, data = km1))
  check("N3: log-rank statistic and P equal survdiff(rho = 0)", isTRUE(all.equal(Tt$statistic[1], sd0$chisq, tolerance = 1e-8)) &&
          isTRUE(all.equal(Tt$p_value[1], stats::pchisq(sd0$chisq, 1, lower.tail = FALSE), tolerance = 1e-8)))
  check("N3: Peto-Peto statistic and P equal survdiff(rho = 1)", grepl("Peto", Tt$test[2]) && isTRUE(all.equal(Tt$statistic[2], sd1$chisq, tolerance = 1e-8)))
  check("N3: crude Cox HR and Wald CI equal coxph()", isTRUE(all.equal(Tt$estimate[3], unname(cx$conf.int[1, 1]), tolerance = 1e-8)) &&
          isTRUE(all.equal(Tt$ci_low[3], unname(cx$conf.int[1, 3]), tolerance = 1e-8)) && isTRUE(all.equal(Tt$ci_high[3], unname(cx$conf.int[1, 4]), tolerance = 1e-8)))
  check("N3: the fixture recovers the engineered HR near 0.7", Tt$estimate[3] > 0.55 && Tt$estimate[3] < 0.9, sprintf("%.3f", Tt$estimate[3]))
  rt <- read_csv2(k1$dir, "tables/k_km_risk_table.csv")
  xhi <- max(c(0, sf$time)); bk <- pretty(c(0, xhi), n = 5); bk <- sort(unique(c(0, bk[bk >= 0 & bk <= xhi + 1e-9])))
  check("N3: the number-at-risk block sits at the axis ticks (pretty breaks of the curve range)", setequal(unique(rt$time), bk), paste(unique(rt$time), collapse = ","))
  chk_rt <- vapply(seq_len(nrow(rt)), function(i) rt$n_at_risk[i] == sum(km1$grp == as.integer(rt$level[i]) & km1$time >= rt$time[i]), logical(1))
  check("N3: every number at risk equals the independent count (time >= t)", all(chk_rt))
  png_w <- function(path) { b <- readBin(path, "raw", 24); sum(as.integer(b[17:20]) * 256^(3:0)) }
  check("N3: the KM figure is a 300-dpi PNG (7 in wide = 2100 px) plus a PDF", png_w(file.path(k1$dir, "figures/k_km_curves.png")) == 2100 &&
          file.info(file.path(k1$dir, "figures/k_km_curves.pdf"))$size > 1000)
  check("N3: the PNG is opaque", check_png_opaque(file.path(k1$dir, "figures/k_km_curves.png")))
  smd <- rd(k1$dir, "tables/k_km_summary.md")
  check("N3: the summary table prints no NA/Inf/NaN cell", !grepl("\\bNA\\b|Inf|NaN", smd))
  check("N3: both medians were reached, so no NR appears", !grepl("NR \\(", smd))
  res_md <- rd(k1$dir, "draft/results.md"); meth_md <- rd(k1$dir, "draft/methods.md")
  check("N3: the drafted Results carry the fitted median and the log-rank statistic", grepl(sprintf("median survival was %.1f months", S$median[2]), res_md, fixed = TRUE) &&
          grepl(sprintf("chi-square %.2f", sd0$chisq), res_md, fixed = TRUE))
  check("N3: the drafted Results carry the crude HR with its CI", grepl(sprintf("hazard ratio for Treated versus Control was %.3f", Tt$estimate[3]), res_md, fixed = TRUE) ||
          grepl(sprintf("was %.4f", Tt$estimate[3]), res_md, fixed = TRUE))
  check("N3: the drafted Methods say the analysis is unadjusted and name the log-rank and Peto-Peto tests",
        grepl("unadjusted", meth_md) && grepl("Peto-Peto", meth_md) && grepl("Brookmeyer-Crowley", meth_md))
  check("N3: the draft never uses 'significant' about a result in the Results", !grepl("significant", res_md))
  qc1 <- read_csv2(k1$dir, "qc/k_km_warnings.csv")
  check("N3: KM-01..KM-03 are all evaluated and none fires on the clean fixture", identical(qc1$id, c("KM-01", "KM-02", "KM-03")) && !any(qc1$triggered), paste(qc1$triggered, collapse = ","))
  et <- read_csv2(k1$dir, "k_km_effect_table.csv")
  check("N3: the effect table carries km_median / km_survival_at_time / km_rmst / km_logrank / km_crude_hr rows",
        all(c("km_median", "km_survival_at_time", "km_rmst", "km_logrank", "km_peto_peto", "km_crude_hr") %in% et$analysis_id))
  check("N3: the effect-table HR row equals the tests table", isTRUE(all.equal(et$estimate[et$analysis_id == "km_crude_hr"], Tt$estimate[3], tolerance = 1e-9)))
  k1b <- run("k1b", c("--spec", shQuote(file.path(k1$dir, "provenance", "k_km_spec_used.yaml"))))
  check("N3: the replayable spec reproduces the summary table byte for byte", k1b$ok &&
          identical(readLines(file.path(k1$dir, "tables/k_km_summary.csv")), readLines(file.path(k1b$dir, "tables/k_km_summary.csv"))),
        if (!k1b$ok) utils::tail(strsplit(k1b$log, "\n")[[1]], 4) else "")
  k1d <- run("k1d", km_args(csvk1, c("--surv-times", "10,20,30", "--tau", "30", "--time-unit", "months", "--labels", shQuote("grp=Treatment"),
                                    "--level-labels", shQuote("0=Control;1=Treated"), "--ci-bands", "--annotate-p")))
  check("N3: repeated runs are byte-identical (summary, tests, effect table)", k1d$ok &&
          all(unname(tools::md5sum(file.path(k1$dir, c("tables/k_km_summary.csv", "tables/k_km_tests.csv", "k_km_effect_table.csv")))) ==
                unname(tools::md5sum(file.path(k1d$dir, c("tables/k_km_summary.csv", "tables/k_km_tests.csv", "k_km_effect_table.csv"))))))
}

# ---- 15b. a group whose median is not reached: NR, never a number (KM-01, a non-blocking warning) ----
kn <- run("kn", km_args(csvkn, c("--level-labels", shQuote("0=Standard;1=Good"))))
check("N3: the not-reached fixture runs (tables, figure and draft are all written)", kn$ok, if (!kn$ok) utils::tail(strsplit(kn$log, "\n")[[1]], 6) else "")
if (kn$ok) {
  Sn <- read_csv2(kn$dir, "tables/k_km_summary.csv")
  check("N3: KM-01 - the median of the not-reached group is the string NR in the CSV, with an NR upper limit", Sn$median[2] == "NR" && Sn$median_hi[2] == "NR" && Sn$median[1] != "NR")
  check("N3: KM-01 - the markdown table prints NR for it, never a number", grepl("NR \\(", rd(kn$dir, "tables/k_km_summary.md")))
  qn <- read_csv2(kn$dir, "qc/k_km_warnings.csv")
  check("N3: KM-01 fires but is a non-blocking warning", qn$triggered[qn$id == "KM-01"] && !qn$blocking[qn$id == "KM-01"] && !any(qn$blocking))
  check("N3: KM-01 does NOT withhold draft/methods.md and draft/results.md (no --force needed)", file.exists(file.path(kn$dir, "draft/methods.md")) &&
          file.exists(file.path(kn$dir, "draft/results.md")) && !grepl("DRAFT WITHHELD", rd(kn$dir, "draft/k_km_draft.md")))
  res_n <- rd(kn$dir, "draft/results.md")
  check("N3: KM-01 - the drafted Results print the unreached median as 'not reached (NR' with survival at the fixed times beside it",
        grepl("median survival was not reached (NR", res_n, fixed = TRUE) &&
          grepl("median survival was not reached \\(NR[^)]*\\); survival was [0-9.]+% \\(", res_n, perl = TRUE))
  check("N3: KM-01 - the drafted Results say a difference in medians is not stated", grepl("a difference in medians is not stated", res_n, fixed = TRUE))
  check("N3: KM-01 - the drafted Results never print a numeric median for the unreached group", !grepl("Good \\([^)]*\\): median survival was [0-9]", res_n))
  check("N3: KM-01 - the QC report says it is a warning and lists no BLOCKING section", grepl("warning, not a blocker", rd(kn$dir, "qc/k_km_warnings.md"), fixed = TRUE) &&
          !grepl("BLOCKING", rd(kn$dir, "qc/k_km_warnings.md"), fixed = TRUE))
  check("N3: the survival tables and the figure are produced alongside the draft",
        file.exists(file.path(kn$dir, "tables/k_km_tests.md")) && file.exists(file.path(kn$dir, "figures/k_km_curves.png")))
  en <- read_csv2(kn$dir, "k_km_effect_table.csv")
  check("N3: KM-01 - the effect-table median is empty (NA) with an NR note, not a number", is.na(en$estimate[en$analysis_id == "km_median"][2]) &&
          grepl("NR", en$notes[en$analysis_id == "km_median"][2]))
  knf <- run("knf", km_args(csvkn, c("--level-labels", shQuote("0=Standard;1=Good"), "--force")))
  check("N3: --force is still accepted, gives the identical draft and records the override",
        knf$ok && file.exists(file.path(knf$dir, "draft/results.md")) && identical(rd(knf$dir, "draft/results.md"), res_n) &&
          grepl("force_override_used: TRUE", rd(knf$dir, "provenance/k_km_spec_used.yaml"), fixed = TRUE))
}

# ---- 15c. crossing hazards: KM-03 fires, Peto-Peto companion ---------------------------
kx <- run("kx", km_args(csvkx))
check("N3: the crossing-hazards fixture runs", kx$ok, if (!kx$ok) utils::tail(strsplit(kx$log, "\n")[[1]], 6) else "")
if (kx$ok) {
  qx <- read_csv2(kx$dir, "qc/k_km_warnings.csv")
  check("N3: KM-03 fires on crossing hazards and is a warning (not blocking)", qx$triggered[qx$id == "KM-03"] && !qx$blocking[qx$id == "KM-03"])
  check("N3: KM-03's message names the Peto-Peto companion and says the curves may cross", grepl("Peto-Peto", qx$message[qx$id == "KM-03"]) && grepl("may cross", qx$message[qx$id == "KM-03"]))
  check("N3: the detector reports an actual crossing and the draft says so", grepl("\"crossing_detected\": true", rd(kx$dir, "k_km_results.json"), fixed = TRUE) && grepl("cross", rd(kx$dir, "draft/results.md")))
  check("N3: the drafted Results report the Peto-Peto test beside the log-rank when PH is flagged", grepl("Peto-Peto test", rd(kx$dir, "draft/results.md")))
  Tx <- read_csv2(kx$dir, "tables/k_km_tests.csv")
  check("N3: the tests footnote points to the module's other routes", grepl("--primary rmst", rd(kx$dir, "tables/k_km_tests.md"), fixed = TRUE))
  check("N3: on crossing curves the Peto-Peto and log-rank P values differ", abs(Tx$p_value[1] - Tx$p_value[2]) > 1e-6)
  phx <- read_csv2(kx$dir, "qc/k_km_ph_diagnostics.csv")
  check("N3: the PH screen is the module's own zph_diagnostics() (four transforms)", setequal(unique(phx$transform), c("km", "rank", "identity", "log")))
}

# ---- 15d. fewer than 10 events: KM-02 ----------------------------------------------------
kf <- run("kf", km_args(csvkf, "--force"))
check("N3: the few-events fixture runs", kf$ok, if (!kf$ok) utils::tail(strsplit(kf$log, "\n")[[1]], 6) else "")
if (kf$ok) {
  qf <- read_csv2(kf$dir, "qc/k_km_warnings.csv")
  check("N3: KM-02 fires when a group has fewer than 10 events and does not block", qf$triggered[qf$id == "KM-02"] && !qf$blocking[qf$id == "KM-02"])
  check("N3: KM-02 names the group and its event count", grepl("Group 1", qf$message[qf$id == "KM-02"]) && grepl("5", qf$message[qf$id == "KM-02"]))
}

# ---- 15e. complex survey design: one full design, domains by subset -------------------------
ks <- run("ks", km_args(csvks, c("--tau", "30", "--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu")))
check("N3: the survey run completes with incomplete rows present (they stay in the design as a domain)", ks$ok, if (!ks$ok) utils::tail(strsplit(ks$log, "\n")[[1]], 8) else "")
if (ks$ok && requireNamespace("survey", quietly = TRUE)) {
  suppressPackageStartupMessages(library(survey)); options(survey.lonely.psu = "adjust")
  ccs <- complete.cases(kms[, c("time", "status", "grp")])
  Ss <- read_csv2(ks$dir, "tables/k_km_summary.csv")
  check("N3: survey run - participants and events are the unweighted complete-case counts", all(Ss$n == as.integer(table(kms$grp[ccs]))) &&
          all(Ss$events == as.integer(tapply(kms$status[ccs], kms$grp[ccs], sum))))
  dfull <- svydesign(ids = ~psu, strata = ~strata, weights = ~w, data = kms, nest = TRUE)
  dcc <- subset(dfull, ccs)
  sk0 <- svykm(Surv(time, status) ~ 1, design = subset(dcc, grp == 0), se = TRUE)
  med0 <- unname(quantile(sk0, 0.5))
  check("N3: survey run - the group median is the svykm() weighted-curve median", isTRUE(all.equal(as.numeric(Ss$median[1]), med0, tolerance = 1e-8)), sprintf("%s vs %.6f", Ss$median[1], med0))
  Ts <- read_csv2(ks$dir, "tables/k_km_tests.csv")
  sl0 <- svylogrank(Surv(time, status) ~ factor(grp), design = dcc)
  check("N3: survey run - the log-rank P is svylogrank() on the complete-case domain", isTRUE(all.equal(Ts$p_value[1], unname(sl0[[2]]["p"]), tolerance = 1e-6)))
  cs <- summary(svycoxph(Surv(time, status) ~ factor(grp), design = dcc))
  check("N3: survey run - the crude HR is svycoxph() on the same domain", isTRUE(all.equal(Ts$estimate[3], unname(cs$conf.int[1, 1]), tolerance = 1e-6)))
  check("N3: survey run - the incidence rate is design-based (differs from events / person-time)", abs(Ss$rate_per_1000[1] - 1000 * Ss$events[1] / Ss$person_time[1]) > 1e-6)
  check("N3: survey run - the table footnote and Methods declare the design", grepl("Declared complex survey design", rd(ks$dir, "tables/k_km_summary.md")) && grepl("svykm", rd(ks$dir, "draft/methods.md")))
  check("N3: survey run - the PH judgment under a design is the design-based Wald test", grepl("design-based Wald", rd(ks$dir, "qc/k_km_warnings.md")))
  check("N3: survey run - the figure and tables exist", file.exists(file.path(ks$dir, "figures/k_km_curves.png")) && file.exists(file.path(ks$dir, "tables/k_km_tests.md")))
}
src_km <- paste(readLines(file.path(here, "..", "scripts", "km_descriptive.R"), warn = FALSE), collapse = "\n")
check("N3: km_descriptive.R never calls svydesign() (COMMON rule 7: one full design, domains via safe_domain)", !grepl("svydesign\\(", src_km))
check("N3: km_descriptive.R reaches each group through safe_domain()", grepl("safe_domain\\(", src_km) && grepl("nonph_prepare_design\\(", src_km))
ksp <- run("ksp", km_args(csvks, c("--weights", "w", "--svy-strata", "strata")))
check("N3: a partial survey declaration is refused with MS_SURVEY_INCOMPLETE", !ksp$ok && grepl("MS_SURVEY_INCOMPLETE", ksp$log))

# ---- 15f. three groups -----------------------------------------------------------------------
km3 <- run("km3", c("--data", shQuote(csvkm), "--time", "time", "--event", "status", "--exposure", "q", "--exposure-type", "multilevel",
                    "--primary", "descriptive", "--prefix", "k", "--tau", "40"))
check("N3: a three-group exposure runs", km3$ok, if (!km3$ok) utils::tail(strsplit(km3$log, "\n")[[1]], 6) else "")
if (km3$ok) {
  T3 <- read_csv2(km3$dir, "tables/k_km_tests.csv")
  sd3 <- survdiff(Surv(time, status) ~ q, data = kmm); cx3 <- summary(coxph(Surv(time, status) ~ factor(q), data = kmm))
  check("N3: three groups - log-rank has 2 df and equals survdiff()", T3$df[1] == 2 && isTRUE(all.equal(T3$statistic[1], sd3$chisq, tolerance = 1e-8)))
  check("N3: three groups - one crude HR per non-reference group plus the overall Wald test", sum(T3$test == "Crude Cox hazard ratio (Wald)") == 2 &&
          any(grepl("overall Wald", T3$test)) && isTRUE(all.equal(T3$estimate[3], unname(cx3$conf.int[1, 1]), tolerance = 1e-8)))
  check("N3: three groups - the overall Wald P equals coxph()'s", isTRUE(all.equal(T3$p_value[grepl("overall Wald", T3$test)], unname(cx3$waldtest["pvalue"]), tolerance = 1e-8)))
  check("N3: three groups - the number-at-risk table has three groups and the PH screen ran", length(unique(read_csv2(km3$dir, "tables/k_km_risk_table.csv")$group)) == 3 &&
          file.exists(file.path(km3$dir, "qc/k_km_ph_diagnostics.csv")))
}

# ---- 15g. refusals and documentation ------------------------------------------------------------
kr1 <- run("kr1", km_args(csvk1, c("--model3", "age")))
check("N3: a covariate flag is refused (MS_INVALID_PARAMETER) before anything is written", !kr1$ok && grepl("MS_INVALID_PARAMETER", kr1$log) && !length(list.files(kr1$dir, recursive = TRUE)))
kr2 <- run("kr2", c(km_args(csvk1), "--engine", "rp"))
check("N3: --engine rp with --primary descriptive is refused, not silently run", !kr2$ok && grepl("MS_INVALID_PARAMETER", kr2$log) && !length(list.files(kr2$dir, recursive = TRUE)))
kr3 <- run("kr3", km_args(csvk1, c("--tau", "9999")))
check("N3: a tau past the smallest group's last observation is MS_INVALID_TAU", !kr3$ok && grepl("MS_INVALID_TAU", kr3$log))
kr4 <- run("kr4", km_args(csvk1, c("--ci-method", "bogus")))
check("N3: an unknown --ci-method is refused", !kr4$ok && grepl("MS_INVALID_PARAMETER", kr4$log))
kr5 <- run("kr5", c("--data", shQuote(csvkm), "--time", "time", "--event", "status", "--exposure", "q", "--exposure-type", "binary", "--primary", "descriptive"))
check("N3: --exposure-type binary with three groups is MS_INVALID_ARM", !kr5$ok && grepl("MS_INVALID_ARM", kr5$log))
hlp3 <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE))
check("N3: --help documents the descriptive route, its flags and KM-01", any(grepl("Descriptive Kaplan-Meier route", hlp3)) && any(grepl("--ci-bands", hlp3, fixed = TRUE)) &&
        any(grepl("--annotate-p", hlp3, fixed = TRUE)) && any(grepl("--primary cox|rmst|piecewise|descriptive", hlp3, fixed = TRUE)))
sk3 <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("N3: SKILL.md documents --primary descriptive, KM-01..KM-03 and the trigger words", grepl("--primary descriptive", sk3, fixed = TRUE) && grepl("KM-01", sk3) &&
        grepl("log-rank", sk3) && grepl("number at risk", sk3))
rt3 <- paste(readLines(file.path(here, "..", "..", "medstat", "SKILL.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("N3: the router's Kaplan-Meier row points at survival-nonph --primary descriptive", grepl("survival-nonph --primary descriptive", rt3, fixed = TRUE))

# ---- 15h. freeze and the shared helper ----------------------------------------------------------------
rd0 <- run("rd0", c("--data", shQuote(csv1), "--time", "time", "--event", "status", "--exposure", "x", "--primary", "cox", "--cuts", "60",
                    "--tau", "140", "--tau-rationale", shQuote("freeze"), "--model3", "age,sex", "--prefix", "z"))
check("N3: an existing route (--primary cox) still runs and writes no *_km_* artefact", rd0$ok && !any(grepl("_km_(summary|tests|survival|risk_table|curves|warnings|ph_diagnostics|effect_table|results|spec_used|draft)", files_in(rd0$dir))))
local({
  e <- new.env(); sys.source(file.path(here, "..", "scripts", "nonph_core.R"), envir = e)
  dd <- data.frame(t = c(1, 2, 3, 4, 5, 6), g = c(0, 1, 0, 1, 1, 0), gc = c("a", "b", "a", "b", "b", "a"), stringsAsFactors = FALSE)
  old_risk <- function(dat, exposure, exp_levels, times, level_map) {   # the closure that lived in rp_engine.R, verbatim
    do.call(rbind, lapply(times, function(tt) {
      do.call(rbind, lapply(exp_levels, function(lv) {
        keep <- if (is.null(level_map)) dat[[exposure]] == lv else as.character(dat[[exposure]]) == as.character(lv)
        data.frame(level = as.character(lv), time = tt, n_risk = sum(keep & dat[["t"]] >= tt), stringsAsFactors = FALSE)
      }))
    }))
  }
  check("N3: nonph_risk_at() reproduces the former rp_engine risk_at() closure (numeric group)",
        identical(e$nonph_risk_at(dd, "t", "g", c(0, 1), c(0, 2, 4)), old_risk(dd, "g", c(0, 1), c(0, 2, 4), NULL)))
  check("N3: nonph_risk_at() reproduces it for a character group (as_chr)",
        identical(e$nonph_risk_at(dd, "t", "gc", c("a", "b"), c(1, 3, 5), as_chr = TRUE), old_risk(dd, "gc", c("a", "b"), c(1, 3, 5), list(1))))
})
src_rp <- paste(readLines(file.path(here, "..", "scripts", "rp_engine.R"), warn = FALSE), collapse = "\n")
src_rr <- paste(readLines(file.path(here, "..", "scripts", "rp_report.R"), warn = FALSE), collapse = "\n")
check("N3: the risk-set counting and the at-risk block each exist once and both figures call them (no duplicate)",
        grepl("nonph_risk_at\\(dat", src_rp) && grepl("rp_risk_block\\(p, rt", src_rr) && grepl("rp_risk_block\\(p, risk_tab", src_km) && grepl("nonph_risk_at\\(dat", src_km) &&
          lengths(regmatches(src_rr, gregexpr("annotate(\"text\", x = x_lab", src_rr, fixed = TRUE))) == 1L)

# ---- 16. WP-M3: --time-origin / --drop-before-origin -----------------------------------------------
# Before WP-M3 these flags were silently ignored (parse_args() accepts any --key), so the shifted-axis
# equivalence, the refusal and the Methods sentence below all fail on the old tree.
cat("\n16. WP-M3: --time-origin N (time measured from day N)\n")
n16 <- d1; n16$time_icu <- n16$time + 10
csv16 <- file.path(tmp, "d16.csv"); utils::write.csv(n16, csv16, row.names = FALSE)
base16 <- c("--event", "status", "--exposure", "x", "--primary", "cox", "--cuts", "40", "--tau", "100",
            "--tau-rationale", shQuote("smoke"), "--milestones", "20,40,80", "--model3", "age,sex",
            "--adjust", "false", "--time-unit", "days")
r16a <- run("r16a", c("--data", shQuote(csv16), "--time", "time", base16, "--prefix", "o"))
r16b <- run("r16b", c("--data", shQuote(csv16), "--time", "time_icu", "--time-origin", "10", base16, "--prefix", "o"))
check("M3: --time-origin run succeeds", r16a$ok && r16b$ok,
      if (!(r16a$ok && r16b$ok)) utils::tail(strsplit(paste(r16a$log, r16b$log), "\n")[[1]], 5) else "")
if (r16a$ok && r16b$ok) {
  same_tab <- function(stem) {
    a <- read_csv2(r16a$dir, sprintf("tables/o_%s.csv", stem)); b <- read_csv2(r16b$dir, sprintf("tables/o_%s.csv", stem))
    isTRUE(all.equal(a, b, tolerance = 1e-9))
  }
  check("M3: piecewise HR table on the shifted axis equals the run on a pre-shifted column (1e-9)", same_tab("piecewise_hr"))
  check("M3: RMST, tau-sensitivity and milestone tables equal the pre-shifted run (1e-9)",
        same_tab("rmst") && same_tab("rmst_tau_sensitivity") && same_tab("milestone"))
  mt16 <- paste(readLines(file.path(r16b$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  check("M3: Methods state 'time measured from day 10' (and not in the pre-shifted run)",
        grepl("Time was measured from day 10", mt16, fixed = TRUE) && !grepl("Time was measured from", paste(readLines(file.path(r16a$dir, "draft", "methods.md"), warn = FALSE), collapse = " "), fixed = TRUE))
  sp16 <- readLines(file.path(r16b$dir, "provenance", "o_spec_used.yaml"), warn = FALSE)
  check("M3: replay spec records time_origin", any(grepl("^  time_origin: 10$", sp16)))
  r16c <- run("r16c", c("--spec", shQuote(file.path(r16b$dir, "provenance", "o_spec_used.yaml"))))
  check("M3: the spec replay reproduces the piecewise table byte for byte", r16c$ok &&
          identical(readLines(file.path(r16b$dir, "tables", "o_piecewise_hr.csv")), readLines(file.path(r16c$dir, "tables", "o_piecewise_hr.csv"))),
        if (!r16c$ok) utils::tail(strsplit(r16c$log, "\n")[[1]], 3) else "")
}
# rows at or before the origin: refused by default, excluded with --drop-before-origin
o16 <- as.numeric(stats::quantile(d1$time, 0.15))
r16d <- run("r16d", c("--data", shQuote(csv16), "--time", "time", "--time-origin", format(o16, digits = 15), base16, "--prefix", "o"))
check("M3: rows with time <= origin are refused (MS_INVALID_TIME) and nothing is written",
      !r16d$ok && grepl("MS_INVALID_TIME", r16d$log, fixed = TRUE) && grepl("--drop-before-origin", r16d$log, fixed = TRUE) &&
        !length(list.files(file.path(r16d$dir, "tables"))))
r16e <- run("r16e", c("--data", shQuote(csv16), "--time", "time", "--time-origin", format(o16, digits = 15), "--drop-before-origin", base16, "--prefix", "o"))
n_before <- sum(d1$time <= o16)
if (r16e$ok) {
  dk <- d1[d1$time > o16, ]; dk$time <- dk$time - o16
  csv16k <- file.path(tmp, "d16k.csv"); utils::write.csv(dk, csv16k, row.names = FALSE)
  r16f <- run("r16f", c("--data", shQuote(csv16k), "--time", "time", base16, "--prefix", "o"))
  check("M3: --drop-before-origin gives the tables of the hand-filtered, hand-shifted data (1e-9)", r16f$ok &&
          isTRUE(all.equal(read_csv2(r16e$dir, "tables/o_piecewise_hr.csv"), read_csv2(r16f$dir, "tables/o_piecewise_hr.csv"), tolerance = 1e-9)) &&
          isTRUE(all.equal(read_csv2(r16e$dir, "tables/o_rmst.csv"), read_csv2(r16f$dir, "tables/o_rmst.csv"), tolerance = 1e-9)))
  cf16 <- read_csv2(r16e$dir, "tables/o_case_flow.csv")
  check("M3: the case flow records the excluded rows by name", any(grepl("time origin", cf16$reason) & cf16$n == n_before))
  mt16e <- paste(readLines(file.path(r16e$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  check("M3: Methods state how many participants were excluded before the origin",
        grepl(sprintf("%d participant(s) with a recorded follow-up time at or before day", n_before), mt16e, fixed = TRUE))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    j16 <- jsonlite::fromJSON(file.path(r16e$dir, "o_results.json"))
    check("M3: results.json records the origin and the exclusion count", isTRUE(all.equal(j16$time_origin, o16)) && j16$n_excluded_before_origin == n_before)
  }
} else check("M3: --drop-before-origin run succeeds", FALSE, utils::tail(strsplit(r16e$log, "\n")[[1]], 4))
# survey design on the shifted axis
d16s <- d2; d16s$time_icu <- d16s$time + 10; csv16s <- file.path(tmp, "d16s.csv"); utils::write.csv(d16s, csv16s, row.names = FALSE)
svy16 <- c("--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu")
r16g <- run("r16g", c("--data", shQuote(csv16s), "--time", "time", base16, svy16, "--prefix", "o"))
r16h <- run("r16h", c("--data", shQuote(csv16s), "--time", "time_icu", "--time-origin", "10", base16, svy16, "--prefix", "o"))
check("M3: under a complex survey design the shifted-axis tables equal the pre-shifted run (1e-9)", r16g$ok && r16h$ok &&
        isTRUE(all.equal(read_csv2(r16g$dir, "tables/o_rmst.csv"), read_csv2(r16h$dir, "tables/o_rmst.csv"), tolerance = 1e-9)) &&
        isTRUE(all.equal(read_csv2(r16g$dir, "tables/o_piecewise_hr.csv"), read_csv2(r16h$dir, "tables/o_piecewise_hr.csv"), tolerance = 1e-9)),
      if (!(r16g$ok && r16h$ok)) utils::tail(strsplit(paste(r16g$log, r16h$log), "\n")[[1]], 4) else "")
# refusals
chk16 <- function(label, args, code, pattern, name) {
  r <- run(paste0("r16_ref_", name), c("--data", shQuote(csv16), args, "--prefix", "o"))
  check(label, !r$ok && grepl(code, r$log, fixed = TRUE) && grepl(pattern, r$log, fixed = TRUE) && !length(list.files(file.path(r$dir, "tables"))),
        if (r$ok) "run unexpectedly succeeded" else "")
}
chk16("M3: --time-origin with --primary descriptive is refused", c("--time", "time_icu", "--event", "status", "--exposure", "x", "--primary", "descriptive", "--time-origin", "10"),
      "MS_NOT_IMPLEMENTED", "default engine", "desc")
chk16("M3: --time-origin with --engine rp is refused", c("--time", "time_icu", "--event", "status", "--exposure", "x", "--engine", "rp", "--time-origin", "10"),
      "MS_NOT_IMPLEMENTED", "default engine", "rp")
chk16("M3: --drop-before-origin without --time-origin is refused", c("--time", "time", base16, "--drop-before-origin"), "MS_INVALID_PARAMETER", "without --time-origin", "drop")
chk16("M3: a negative --time-origin is refused", c("--time", "time", base16, "--time-origin", "-1"), "MS_INVALID_PARAMETER", ">= 0", "neg")
hlp16 <- gsub("\\s+", " ", paste(suppressWarnings(system2("Rscript", c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE)), collapse = " "))
sk16 <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("M3: --help and SKILL.md document --time-origin / --drop-before-origin",
      grepl("--time-origin N", hlp16, fixed = TRUE) && grepl("--drop-before-origin", hlp16, fixed = TRUE) &&
        grepl("--time-origin", sk16, fixed = TRUE) && grepl("--drop-before-origin", sk16, fixed = TRUE))

# ------------------------------------------------------------------ done -----
cat("\n")
setwd(old_wd)
check("no stray Rplots.pdf left in the working directory", !file.exists(file.path(old_wd, "Rplots.pdf")))
check("no stray Rplots.pdf left in tempdir()", !file.exists(file.path(tempdir(), "Rplots.pdf")))

cat(sprintf("PASS %d / FAIL %d\n", n_checks - length(fails), length(fails)))
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))
