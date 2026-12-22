#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_assoc.R end to end and check the
# invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses survival::nafld1 (ships with R) plus deterministically derived
# synthetic covariates/weights/strata/psu -- no network, no bundled data
# file, matching rcs-analysis/tests/run_smoke_test.R's convention. Exits
# non-zero if any check fails.
#
# Sections 0-7 are the pre-extension suite and are the regression gate for
# research/phase3/P3-assoc-extensions.md sec 5.1 MUST rule 1 (a command with
# none of the eight new flags must behave exactly as it did before): not one
# of their assertions has been renumbered, deleted, weakened or made
# conditional. Section 8 adds the rate-outcome (--offset) and clustered-binary
# (--cluster) coverage required by that spec's sec 10, on its own literal
# synthetic fixtures.

suppressPackageStartupMessages({ library(survival) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_assoc.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "assoc_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
n_pass <- 0L; n_fail <- 0L
check <- function(label, ok, detail = "") {
  if (isTRUE(ok)) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  detail <- paste(detail, collapse = " | ")  # detail may be a multi-line tail() vector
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
d <- nafld1
d <- d[!is.na(d$bmi) & d$bmi > 12 & d$bmi < 65 & !is.na(d$futime) & d$futime > 0, ]
d <- data.frame(
  bmi = d$bmi, age = d$age, male = d$male,
  futime = d$futime / 365.25, status = d$status, id = d$id)
d$sex <- ifelse(d$male == 1, "Male", "Female")
d$dead5 <- as.integer(d$status == 1 & d$futime <= 5)
d$agegrp <- ifelse(d$age < 60, "<60", ">=60")
set.seed(1)
d$region <- sample(c("North", "South", "West"), nrow(d), replace = TRUE)
d$smoke  <- sample(c("Never", "Former", "Current"), nrow(d), replace = TRUE)
d$w <- stats::runif(nrow(d), 0.5, 3)
# 20 strata, not 8: a design with too few strata relative to a 9-parameter
# model (age + sex + region[2] + smoke[2] + 3 quantile dummies) makes the
# robust/sandwich variance genuinely rank-deficient once design df (strata -
# 1, roughly) drops below the parameter count -- verified by hand while
# building this test: 8 strata reproducibly threw "system is computationally
# singular" from inside svycoxph.survey.design, 20 strata does not. This is a
# real statistical constraint on complex-survey models with many covariates,
# not an engine bug -- see references/troubleshooting.md if it recurs with a
# leaner real dataset.
d$strat <- sample(1:20, nrow(d), replace = TRUE)
d$psu <- sample(1:2, nrow(d), replace = TRUE)
csv <- file.path(tmp, "smoke.csv")
utils::write.csv(d, csv, row.names = FALSE)
cat(sprintf("Test data: n = %d, deaths = %d\n\n", nrow(d), sum(d$status)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir, recursive = TRUE)
jread <- function(dir, prefix) {
  f <- file.path(dir, paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
draft_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_draft.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

# --------------------------------------------------------- 1. Cox, full run ----
cat("1. Cox, Model 1/2/3, quartiles, subgroups, sensitivity, survey design\n")
r1 <- run("cox", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                   "--time", "futime", "--model", "cox",
                   "--model1", "", "--model2", "age,sex", "--model3", "age,sex,region,smoke",
                   "--model2-rationale", shQuote("demographics"), "--model3-rationale", shQuote("full"),
                   "--subgroups", "sex,region",
                   "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                   "--sensitivity", "trim_1_99,unweighted,evalue", "--outcome-rare", "false",
                   "--with-rcs", "--lang", "both", "--prefix", "run1"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 5) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("tables/run1_model_progression.csv", "tables/run1_model_progression.md",
                 "tables/run1_trend_test.csv", "tables/run1_quantile_detail.csv",
                 "tables/run1_sensitivity_summary.csv", "tables/run1_subgroup_detail.csv",
                 "tables/run1_interaction_tests.csv", "figures/run1_subgroup_forest.png",
                 "figures/run1_subgroup_forest.pdf", "draft/run1_draft.md",
                 "draft/run1_rcs_handoff_command.txt", "qc/run1_qc.md", "qc/run1_qc.csv",
                 "provenance/run1_spec_used.yaml", "provenance/session_info.txt",
                 "run1_results.json")) {
    check(sprintf("produced %s", want), want %in% f)
  }

  et <- utils::read.csv(file.path(r1$dir, "tables", "run1_model_progression.csv"))
  check("N identical across Model 1/2/3 (continuous bmi row)",
        length(unique(et$n_unweighted[et$term == "bmi" & is.na(et$level)])) == 1,
        paste(et$n_unweighted[et$term == "bmi" & is.na(et$level)], collapse = ","))
  nn <- !is.na(et$ci_low) & !is.na(et$ci_high) & !is.na(et$estimate)
  check("CI never inverted (ci_low <= estimate <= ci_high)",
        all(et$ci_low[nn] - 1e-9 <= et$estimate[nn] & et$estimate[nn] <= et$ci_high[nn] + 1e-9))
  check("p_adjusted stays NA (FDR default OFF, not requested)", all(is.na(et$p_adjusted)))
  check("Q1 reference row has estimate 1.00 (ratio scale)",
        all(abs(et$estimate[et$level == "Q1" & !is.na(et$level)] - 1) < 1e-9))

  qd <- utils::read.csv(file.path(r1$dir, "tables", "run1_quantile_detail.csv"))
  check("quantile weighted percentages sum to ~100", abs(sum(qd$weighted_pct) - 100) < 1,
        sprintf("%.2f", sum(qd$weighted_pct)))
  check("quantile groups partition (unweighted N sums to complete-case N)",
        sum(qd$n_unweighted) == et$n_unweighted[et$term == "bmi" & is.na(et$level) & et$analysis_id == "model3"])

  it <- utils::read.csv(file.path(r1$dir, "tables", "run1_interaction_tests.csv"))
  check("interaction test produced for every declared subgroup", nrow(it) == 2)
  check("interaction P values are in [0,1] or NA",
        all(is.na(it$p_interaction) | (it$p_interaction >= 0 & it$p_interaction <= 1)))

  dt <- draft_text(r1$dir, "run1")
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", dt))
  check("draft never prints 'P = <'", !grepl("P = <", dt, fixed = TRUE))
  check("draft contains a Methods and a Results section", grepl("## Methods", dt) && grepl("## Results", dt))
  check("draft has a Chinese summary section (--lang both)", grepl("## Chinese summary", dt))
  check("RCS hand-off command was written but not executed (no rcs_handoff dir)",
        !dir.exists(file.path(r1$dir, "rcs_handoff")))
  rcs_cmd <- readLines(file.path(r1$dir, "draft", "run1_rcs_handoff_command.txt"), warn = FALSE)
  check("RCS hand-off command references the same exposure/outcome/covariates",
        grepl("--exposure bmi", rcs_cmd) && grepl("--covars age,sex,region,smoke", rcs_cmd))

  j <- jread(r1$dir, "run1")
  if (!is.null(j)) {
    check("results.json flags survey_weighted", isTRUE(j$survey_weighted))
    check("results.json n_subgroups matches --subgroups", identical(as.integer(j$n_subgroups), 2L))
  }
}

# --------------------------------------------------- 2. plain (unweighted) ----
cat("\n2. Logistic outcome, no survey design (plain complete-case path)\n")
r2 <- run("logit", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                     "--model", "logistic", "--model2", "age", "--model3", "age,sex"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 5) else "")
if (r2$ok) {
  j2 <- jread(r2$dir, "assoc")
  if (!is.null(j2)) check("results.json flags NOT survey-weighted", isFALSE(j2$survey_weighted))
}

# ---------------------------------------------------- 3. guardrail checks ----
cat("\n3. Hard-error guardrails\n")
r3 <- run("bad_nest", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                        "--model", "logistic", "--model2", "smoke", "--model3", "age"))
check("Model 2 not subset of Model 3 is rejected", !r3$ok && grepl("MS_MODEL_NOT_NESTED", r3$log))

# BC02: an exact copied adjustment column makes Model 3 non-identifiable.  It
# is a blocking typed refusal, not a warning followed by a publishable draft.
d_bc02 <- d
d_bc02$z <- d_bc02$age
d_bc02$z_copy <- d_bc02$z
bc02_csv <- file.path(tmp, "bc02_collinear.csv")
utils::write.csv(d_bc02, bc02_csv, row.names = FALSE)
r_bc02 <- run("bc02_collinear", c("--data", shQuote(bc02_csv), "--exposure", "bmi",
                                  "--outcome", "dead5", "--model", "logistic",
                                  "--model3", "z,z_copy", "--model3-rationale", "Prespecified adjustment set",
                                  "--quantiles", "2", "--prefix", "bc02"))
check("BC02 copied adjustment column fails with MS_RANK_DEFICIENT and writes no draft/effect table",
      !r_bc02$ok && grepl("MS_RANK_DEFICIENT", r_bc02$log, fixed = TRUE) &&
        !file.exists(file.path(r_bc02$dir, "draft", "bc02_draft.md")) &&
        !file.exists(file.path(r_bc02$dir, "tables", "bc02_effect_table.csv")),
      utils::tail(strsplit(r_bc02$log, "\n")[[1]], 1))

r4 <- run("bad_svy", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                       "--model", "logistic", "--model3", "age", "--weights", "w"))
check("partial survey declaration is rejected", !r4$ok && grepl("MS_SURVEY_INCOMPLETE", r4$log))

r5 <- run("bad_evalue", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                          "--model", "logistic", "--model3", "age", "--sensitivity", "evalue"))
check("evalue on a logistic outcome without --outcome-rare is rejected",
      !r5$ok && grepl("MS_INVALID_PARAMETER", r5$log))

# A9: a Cox HR is rare-outcome dependent too, so cox + evalue needs the flag.
r5b <- run("bad_evalue_cox", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                               "--time", "futime", "--model", "cox", "--model3", "age",
                               "--sensitivity", "evalue"))
check("A9: evalue on a Cox outcome without --outcome-rare is rejected",
      !r5b$ok && grepl("MS_INVALID_PARAMETER", r5b$log) && grepl("Cox", r5b$log, fixed = TRUE))

r6 <- run("bad_cox_time", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                            "--model", "cox", "--model3", "age"))
check("cox without --time is rejected", !r6$ok)

r7 <- run("bad_col", c("--data", shQuote(csv), "--exposure", "not_a_column", "--outcome", "dead5",
                       "--model", "logistic", "--model3", "age"))
check("unknown exposure column is rejected", !r7$ok && grepl("MS_MISSING_COLUMNS", r7$log))

# ------------------------------------------------------- 4. QC blocking ----
cat("\n4. QC blocking (>=4 subgroups, no fdr) withholds the draft; --force overrides it\n")
r8 <- run("block", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                     "--model", "logistic", "--model3", "age,sex,region,smoke",
                     "--model3-rationale", shQuote("full"),
                     "--subgroups", "sex,region,smoke,agegrp", "--prefix", "blk"))
check("run completes (a blocked draft is not a crash)", r8$ok)
if (r8$ok) {
  dt8 <- draft_text(r8$dir, "blk")
  check("draft was withheld", grepl("DRAFT WITHHELD", dt8))
  check("Methods was NOT produced when blocked", !grepl("## Methods", dt8))
  qc8 <- utils::read.csv(file.path(r8$dir, "qc", "blk_qc.csv"))
  check("at least one blocking rule triggered", any(qc8$triggered & qc8$blocking))
}
r9 <- run("forced", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                      "--model", "logistic", "--model3", "age,sex,region,smoke",
                      "--model3-rationale", shQuote("full"),
                      "--subgroups", "sex,region,smoke,agegrp", "--force", "--prefix", "frc"))
check("run completes with --force", r9$ok)
if (r9$ok) {
  dt9 <- draft_text(r9$dir, "frc")
  check("--force produces the Methods/Results despite the blocking rule", grepl("## Methods", dt9))
  spec_used <- readLines(file.path(r9$dir, "provenance", "frc_spec_used.yaml"), warn = FALSE)
  check("the override is recorded in provenance/", any(grepl("force_override_used: TRUE", spec_used)))
}

# ------------------------------------------------------ 5. subset(); never filter-then-rebuild --
# A design-based subgroup level fit and the equivalent hand-built subset(design, ...) fit must
# agree exactly -- this is the invariant references/troubleshooting.md's "lonely PSU" section is
# about; a filter-then-svydesign() bug would NOT necessarily show up as a crash, only as a wrong
# SE, so this check compares numbers, not just "did it run".
cat("\n5. Subgroup-level survey fit matches an independent subset(design, ...) reference\n")
sv <- file.path(tmp, "subset_probe.R")
writeLines(c(
  sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "..", "_shared", "scripts"))),
  sprintf('here2 <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
  'suppressMessages({source(file.path(src,"survey_design.R")); source(file.path(src,"effect_table.R"))',
  '                  source(file.path(here2,"assoc_core.R")); library(survival)})',
  sprintf('d <- utils::read.csv("%s")', gsub("\\\\", "/", csv)),
  'prep <- prep_analysis(d, complete_vars = c("bmi","status","futime","age","sex"),',
  '                       weights = "w", svy_strata = "strat", svy_psu = "psu")',
  'sub <- prep_subset(prep, "sex == \'Male\'", label = "sex==Male")',
  'fit_a <- assoc_fit(sub, "status", "cox", "futime", c("bmi","age"))',
  'ref_des <- subset(prep$design, sex == "Male")',
  'fit_b <- survival::coxph(survival::Surv(futime,status) ~ bmi + age, data = ref_des$variables)',
  '# The correct reference uses the SURVEY fit on the same subset(), not a plain coxph -- compare',
  '# against survey::svycoxph on the independently-built subset to isolate prep_subset() itself.',
  'fit_ref <- survey::svycoxph(survival::Surv(futime,status) ~ bmi + age, design = ref_des)',
  'db  <- max(abs(coef(fit_a) - coef(fit_ref)))',
  'dse <- max(abs(sqrt(diag(vcov(fit_a))) - sqrt(diag(vcov(fit_ref)))))',
  'if (db < 1e-8 && dse < 1e-8) cat("SUBSETOK\\n") else cat(sprintf("SUBSETBAD db=%.2e dse=%.2e\\n", db, dse))'
), sv)
sres <- suppressWarnings(system2("Rscript", shQuote(sv), stdout = TRUE, stderr = TRUE))
check("prep_subset() matches an independent subset(design, ...) fit exactly",
      any(grepl("^SUBSETOK$", sres)), paste(utils::tail(sres, 3), collapse = " | "))

# ------------------------------------------------------------ 6. spec.yaml ----
cat("\n6. --spec route\n")
spec_path <- file.path(tmp, "spec.yaml")
writeLines(c(
  sprintf("data: %s", gsub("\\\\", "/", basename(csv))),
  "survey: {weights: w, strata: strat, psu: psu, nest: true}",
  "exposure: {var: bmi, quantiles: 4}",
  "outcome: {var: status, type: cox, time: futime}",
  "models:",
  "  model1: {covars: []}",
  "  model2: {covars: [age, sex], rationale: demographics}",
  "  model3: {covars: [age, sex, region], rationale: full}",
  "subgroups: [sex]",
  "sensitivity: [trim_1_99]",
  "output: {outdir: spec_out, prefix: sp, lang: en}"
), spec_path)
old_wd <- getwd(); setwd(tmp)
res_spec <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--spec", "spec.yaml"),
                                     stdout = TRUE, stderr = TRUE))
setwd(old_wd)
ok_spec <- is.null(attr(res_spec, "status")) || attr(res_spec, "status") == 0
check("run via --spec completes", ok_spec, paste(utils::tail(res_spec, 5), collapse = " | "))
if (ok_spec) {
  check("--spec run produced the model progression table",
        file.exists(file.path(tmp, "spec_out", "tables", "sp_model_progression.csv")))
}

# --------------------------------------------------- 7. audit-resolution ----
# Regression coverage for every blocker/major fix from
# tests/audit-findings.md and acceptance/reports/assoc-workflow-acceptance.md,
# resolved in tests/audit-resolution.md. Each subsection names the finding
# it guards.

qc_text <- function(dir, prefix) {
  f <- file.path(dir, "qc", paste0(prefix, "_qc.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
read_csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)

cat("\n7. Regression coverage for audit-findings.md / acceptance report fixes\n")

# --- B1: AW-16 direction_consistent must be computed per-row, not row-1-recycled ----
cat("  B1. AW-16 direction_consistent (per-row, not recycled from row 1)\n")
sv <- file.path(tmp, "sens_direction_probe.R")
writeLines(c(
  sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "..", "_shared", "scripts"))),
  sprintf('here2 <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
  'suppressMessages(source(file.path(here2, "assoc_core.R")))',
  '# ratio scale: row 1 positive (harmful), row 2 negative (protective) -- the',
  '# pre-fix bug collapsed dir to length 1 (row 1 only, sign +1) and recycled',
  '# it, so row 2 (truly opposite-signed) would have been marked TRUE (wrong).',
  'dir_ratio <- .sens_direction(c(1.5, 0.6), ratio = TRUE)',
  'dir_diff  <- .sens_direction(c(2, -3, 0), ratio = FALSE)',
  'ok1 <- identical(as.numeric(sign(dir_ratio)), c(1, -1))',
  'ok2 <- identical(as.numeric(dir_diff), c(1, -1, 0))',
  'cat(sprintf("%s\\n", if (ok1 && ok2) "SENSDIROK" else sprintf("SENSDIRBAD ratio=%s diff=%s", paste(dir_ratio, collapse=","), paste(dir_diff, collapse=","))))'
), sv)
sres16 <- suppressWarnings(system2("Rscript", shQuote(sv), stdout = TRUE, stderr = TRUE))
check(".sens_direction() computes one sign per row, never recycled from row 1",
      any(grepl("^SENSDIROK$", sres16)), paste(utils::tail(sres16, 3), collapse = " | "))

# --- B2 / M7 (fdr): real BH adjustment, and the [pass] messages are honest ----
cat("  B2/M7. --sensitivity fdr applies real BH correction; QC [pass] rows never carry alarm text\n")
r10 <- run("fdr", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                    "--model", "logistic", "--model3", "age,sex,region,smoke",
                    "--model3-rationale", shQuote("full"),
                    "--subgroups", "sex,region,smoke,agegrp",
                    "--sensitivity", "fdr", "--prefix", "fdr"))
check("run with 4 subgroups + fdr completes", r10$ok, if (!r10$ok) utils::tail(strsplit(r10$log, "\n")[[1]], 5) else "")
if (r10$ok) {
  it10 <- read_csv2(r10$dir, file.path("tables", "fdr_interaction_tests.csv"))
  check("interaction_tests.csv gets a real p_adjusted column when fdr is requested",
        "p_adjusted" %in% names(it10) && all(!is.na(it10$p_adjusted)),
        paste(utils::capture.output(print(it10)), collapse = " | "))
  check("p_adjusted is BH-consistent with p_interaction (BH never makes P smaller than raw)",
        all(it10$p_adjusted >= it10$p_interaction - 1e-9))
  sens10 <- read_csv2(r10$dir, file.path("tables", "fdr_sensitivity_summary.csv"))
  check("sensitivity_summary.csv has a non-empty 'fdr' row (was zero rows pre-fix)",
        "fdr" %in% sens10$scenario && nrow(sens10[sens10$scenario == "fdr", ]) == 1)
  check("the fdr row is automated=TRUE (a real adjustment happened, not a placeholder)",
        isTRUE(sens10$automated[sens10$scenario == "fdr"]))
  qc10 <- qc_text(r10$dir, "fdr")
  check("AW-09 does not print its alarm text on a [pass] line", !grepl("\\[pass\\][^\\n]*Apply FDR", qc10, perl = TRUE))
  check("AW-02 does not print its alarm text on a [pass] line", !grepl("\\[pass\\] \\*\\*AW-02\\*\\*: K=", qc10))
  dt10 <- draft_text(r10$dir, "fdr")
  check("Methods/Results report BOTH raw and FDR-adjusted P for interaction (P0 sec 10 MUST rule 7)",
        grepl("FDR-adjusted", dt10) && grepl("raw", dt10, ignore.case = TRUE))
}
# every OTHER [pass] row across the whole 17-rule report must never contain
# that rule's own TRIGGERED wording either (AW-01/10/17 had the same bug).
r11 <- run("evalue_pass", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                            "--model", "logistic", "--model3", "age,sex",
                            "--model3-rationale", shQuote("full"),
                            "--sensitivity", "evalue", "--outcome-rare", "false", "--prefix", "ep"))
if (r11$ok) {
  qc11 <- qc_text(r11$dir, "ep")
  check("AW-17 does not claim 'No E-value was requested' when evalue WAS requested",
        !grepl("\\[pass\\][^|]*No E-value was requested", qc11))
}

# --- M1: quantile noun/top-group correctness for --quantiles 3 and 5 ----
cat("  M1. --quantiles 3/5 use the correct noun and top-group label\n")
r12 <- run("q5", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                   "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                   "--quantiles", "5", "--prefix", "q5"))
if (r12$ok) {
  dt12 <- draft_text(r12$dir, "q5")
  check("--quantiles 5 draft mentions the actual top group Q5, not a hard-coded Q4",
        grepl("\\(Q5\\)", dt12))
  check("--quantiles 5 draft says 'quintile', not 'quartile'", grepl("quintile", dt12) && !grepl("quartile", dt12))
}
r13 <- run("q3", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                   "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                   "--quantiles", "3", "--prefix", "q3"))
if (r13$ok) {
  dt13 <- draft_text(r13$dir, "q3")
  check("--quantiles 3 draft mentions the top group Q3 (not a nonexistent Q4)", grepl("\\(Q3\\)", dt13))
  check("--quantiles 3 draft says 'tertile', not 'quartile'", grepl("tertile", dt13) && !grepl("quartile", dt13))
  # BUG HISTORY (M1): pre-fix, a --quantiles 3 run's whole top-vs-Q1
  # contrast paragraph silently vanished (no "Q4" row exists), while the
  # dependent trend-significance caveat sentence survived unconditionally
  # -- i.e. a "statistically significant trend" claim with no contrast
  # statistic anywhere nearby in Results. Both must now appear together.
  has_trend_caveat <- grepl("statistically significant linear trend", dt13) ||
    grepl("does not establish that", dt13)
  has_top_contrast <- grepl("\\(Q3\\)", dt13) && grepl("had a (odds ratio|hazard ratio|rate ratio|mean difference)", dt13)
  # A significant group-median score test is a linear-trend test; it must never be worded as
  # proof of a monotonic association (flagged by the LLM review slot, 2026-10-09).
  check("significant P for trend is never worded as a monotonic trend",
        !grepl("significant monotonic trend", dt13))
  check("--quantiles 3's trend caveat (if present) is never orphaned from its own contrast paragraph",
        !has_trend_caveat || has_top_contrast)
}

# --- M2: --alpha changes the CI label everywhere, consistently ----
cat("  M2. --alpha changes the CI% label consistently (Results/legend/table)\n")
r14 <- run("alpha90", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                        "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                        "--subgroups", "sex", "--alpha", "0.10", "--prefix", "a90"))
if (r14$ok) {
  dt14 <- draft_text(r14$dir, "a90")
  check("--alpha 0.10 draft says '90% CI', never '95% CI'", grepl("90% CI", dt14) && !grepl("95% CI", dt14))
  et14 <- read_csv2(r14$dir, file.path("tables", "a90_model_progression.csv"))
  check("--alpha 0.10 effect-table rows carry ci_level = 0.90, not the old fixed 0.95",
        all(abs(et14$ci_level[!is.na(et14$ci_level)] - 0.90) < 1e-9))
}

# --- M3: E-value on a protective association reports the real CI-bound value ----
cat("  M3. E-value CI-bound is reported for a protective (RR<1) association\n")
sv2 <- file.path(tmp, "evalue_probe.R")
writeLines(c(
  sprintf('here2 <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
  'suppressMessages(source(file.path(here2, "assoc_core.R")))',
  'primary <- list(estimate = 0.89269903, ci_low = 0.87446835, ci_high = 0.91130978, p_value = 0.001, n_unweighted = 1000)',
  'ev <- evalue_row(primary, "logistic", rare = FALSE)',
  'ok <- grepl("1.27", ev$description, fixed = TRUE) && !grepl("not applicable", ev$description)',
  'cat(sprintf("%s\\n", if (ok) "EVALOK" else paste("EVALBAD:", ev$description)))'
), sv2)
sres_ev <- suppressWarnings(system2("Rscript", shQuote(sv2), stdout = TRUE, stderr = TRUE))
check("evalue_row() reports the real CI-bound E-value (1.27) for a protective OR, not 'not applicable'",
      any(grepl("^EVALOK$", sres_ev)), paste(utils::tail(sres_ev, 3), collapse = " | "))

# --- M4: subgroup missingness is disclosed and model_spec_hash is comparable ----
cat("  M4. AW-04 fires on real subgroup missingness; Overall row's model_spec_hash matches Model 3's\n")
csv_miss <- file.path(tmp, "smoke_miss.csv")
d_miss <- d
set.seed(7)
d_miss$smoke[sample(seq_len(nrow(d_miss)), floor(0.12 * nrow(d_miss)))] <- NA
utils::write.csv(d_miss, csv_miss, row.names = FALSE, na = "NA")
r15 <- run("aw04", c("--data", shQuote(csv_miss), "--exposure", "bmi", "--outcome", "dead5",
                     "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                     "--subgroups", "smoke", "--prefix", "aw04"))
if (r15$ok) {
  qc15 <- qc_text(r15$dir, "aw04")
  check("AW-04 triggers when a subgroup variable outside Model 3 has real missingness",
        grepl("\\[TRIGGERED\\][^|]*AW-04", qc15))
  sd15 <- read_csv2(r15$dir, file.path("tables", "aw04_subgroup_detail.csv"))
  mp15 <- read_csv2(r15$dir, file.path("tables", "aw04_model_progression.csv"))
  ov_hash <- sd15$model_spec_hash[sd15$term == "Overall"]
  m3_hash <- mp15$model_spec_hash[mp15$term == "bmi" & is.na(mp15$level) & mp15$analysis_id == "model3"]
  check("forest Overall row's model_spec_hash equals the Model 3 continuous row's (now machine-checkable)",
        length(ov_hash) == 1 && length(m3_hash) == 1 && identical(ov_hash, m3_hash),
        sprintf("overall=%s model3=%s", ov_hash, m3_hash))
  # 2026-10-11 regression (false PUB-U-002): the subgroup header rows have empty
  # effect_type/estimate/n_unweighted by design and must be EXPLICITLY marked
  # row_role = subgroup_header; the shared effect-table validator (the same CLI
  # the MCP publication layer runs) must then accept the persisted table.
  check("subgroup_detail header rows carry the explicit row_role = subgroup_header marker",
        identical(sort(sd15$term[!is.na(sd15$row_role) & sd15$row_role == "subgroup_header"]), "smoke") &&
          all(is.na(sd15$estimate[sd15$row_role %in% "subgroup_header"])) &&
          !any(is.na(sd15$estimate[!(sd15$row_role %in% "subgroup_header")])))
  vcli <- file.path(here, "..", "..", "_shared", "scripts", "validate_effect_table_cli.R")
  vout <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                   c(shQuote(vcli), shQuote(file.path(r15$dir, "tables", "aw04_subgroup_detail.csv"))),
                                   stdout = TRUE, stderr = FALSE))
  check("the shared effect-table validator accepts the persisted subgroup_detail table",
        any(grepl('"ok":true', paste(vout, collapse = ""), fixed = TRUE)), paste(vout, collapse = " "))
}

# 2026-10-11 regression (false PUB-U-003): the subgroup detail table identified a
# stratum row only by `group`/`term`; level, stratum_var and stratum were NA, so two
# subgroup variables that both have levels 0/1 produced rows the publication layer's
# semantic key (analysis_id, term, level, stratum, effect_type) could not tell apart.
cat("  M4b. two binary subgroup variables (levels 0/1): stratum_var/stratum identify every stratum row\n")
d_two <- d
set.seed(11)
d_two$flag_a <- sample(0:1, nrow(d_two), replace = TRUE)
d_two$flag_b <- sample(0:1, nrow(d_two), replace = TRUE)
csv_two <- file.path(tmp, "smoke_two_binary.csv")
utils::write.csv(d_two, csv_two, row.names = FALSE)
r15b <- run("twobin", c("--data", shQuote(csv_two), "--exposure", "bmi", "--outcome", "dead5",
                        "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                        "--subgroups", "flag_a,flag_b", "--prefix", "twobin"))
check("run with two binary subgroup variables completes", r15b$ok,
      if (!r15b$ok) utils::tail(strsplit(r15b$log, "\n")[[1]], 5) else "")
if (r15b$ok) {
  sd2 <- read_csv2(r15b$dir, file.path("tables", "twobin_subgroup_detail.csv"))
  lvl <- sd2[!(sd2$row_role %in% "subgroup_header") & sd2$term != "Overall", , drop = FALSE]
  check("every stratum row names its subgroup variable (stratum_var) and level (stratum)",
        nrow(lvl) == 4 && identical(lvl$stratum_var, lvl$group) &&
          identical(as.character(lvl$stratum), as.character(lvl$term)) &&
          !anyNA(lvl$stratum_var) && !anyNA(lvl$stratum),
        paste(utils::capture.output(print(lvl[, c("term", "group", "stratum_var", "stratum")])), collapse = " / "))
  check("downstream columns are unchanged: group = subgroup variable, term = level label, level stays empty",
        setequal(unique(lvl$group), c("flag_a", "flag_b")) && all(is.na(lvl$level)) &&
          identical(sort(sd2$term[sd2$row_role %in% "subgroup_header"]), c("flag_a", "flag_b")))
  check("(analysis_id, stratum_var, stratum, effect_type) is unique across estimate rows",
        !anyDuplicated(lvl[, c("analysis_id", "stratum_var", "stratum", "effect_type")]))
  # without stratum_var the two variables' 0/1 strata would share one identity
  check("the old identity (analysis_id, term, level, stratum-less) really did collide here",
        anyDuplicated(lvl[, c("analysis_id", "term", "level", "effect_type")]) > 0)
  hdr2 <- sd2[sd2$row_role %in% "subgroup_header", , drop = FALSE]
  check("subgroup_header rows keep their structural marker, no estimate, and name stratum_var",
        nrow(hdr2) == 2 && all(is.na(hdr2$estimate)) && identical(hdr2$stratum_var, hdr2$term) &&
          all(is.na(hdr2$stratum)))
  vout2 <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                    c(shQuote(vcli), shQuote(file.path(r15b$dir, "tables", "twobin_subgroup_detail.csv"))),
                                    stdout = TRUE, stderr = FALSE))
  check("the shared effect-table validator accepts the two-variable subgroup_detail table",
        any(grepl('"ok":true', paste(vout2, collapse = ""), fixed = TRUE)), paste(vout2, collapse = " "))
}

# --- M6: software statement only names packages this run actually used ----
cat("  M6. Methods software sentence only names packages this run actually used\n")
r16 <- run("soft", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                     "--model", "logistic", "--model2", "age", "--model3", "age,sex", "--prefix", "soft"))
if (r16$ok) {
  dt16 <- draft_text(r16$dir, "soft")
  check("a plain (no survey, no subgroups) run's software sentence never claims 'survey' or 'forestploter'",
        !grepl("using the survey", dt16) && !grepl("forestploter", dt16))
}

# --- M8: a blank-encoded (not literal 'NA') missing value is treated as missing ----
cat("  M8. Blank-field CSV missingness is not silently defeated (na.strings fix)\n")
csv_blank <- file.path(tmp, "smoke_blank.csv")
d_blank <- d
d_blank$smoke[sample(seq_len(nrow(d_blank)), floor(0.12 * nrow(d_blank)))] <- ""
utils::write.csv(d_blank, csv_blank, row.names = FALSE, na = "")
r17 <- run("blank", c("--data", shQuote(csv_blank), "--exposure", "bmi", "--outcome", "dead5",
                      "--model", "logistic", "--model3", "age,sex,smoke", "--prefix", "blank"))
check("a blank-field CSV with smoke in Model 3 still runs", r17$ok)
if (r17$ok) {
  j17 <- jread(r17$dir, "blank")
  check("blank-encoded missing smoke values are correctly excluded from the complete-case set (not kept as a '' category)",
        !is.null(j17) && j17$n_dropped > 0, if (!is.null(j17)) sprintf("n_dropped=%d", j17$n_dropped) else "no json")
}

# --- M11: n_total is never described as "non-missing"/"complete baseline data" ----
cat("  M11. n_total is described as the input dataset size, never as already non-missing\n")
if (r15$ok) {
  dt15 <- draft_text(r15$dir, "aw04")
  check("Methods never claims n_total participants already have non-missing exposure/outcome data",
        !grepl("participants with non-missing data", dt15))
}

# --- acceptance-report blocker: --labels makes reader-facing text human-readable ----
cat("  F-4. --labels substitutes display names into prose/table, raw names stay in .csv\n")
r18 <- run("lbl", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                    "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                    "--labels", shQuote("bmi=Body mass index;dead5=5-year mortality;age=Age;sex=Sex"),
                    "--with-rcs", "--prefix", "lbl"))
check("run with --labels completes", r18$ok, if (!r18$ok) utils::tail(strsplit(r18$log, "\n")[[1]], 5) else "")
if (r18$ok) {
  dt18 <- draft_text(r18$dir, "lbl")
  check("--labels display name appears in the drafted Methods/Results", grepl("Body mass index", dt18))
  et18 <- read_csv2(r18$dir, file.path("tables", "lbl_model_progression.csv"))
  check("the underlying .csv still carries the RAW column name (machine-readable, unaffected by --labels)",
        "bmi" %in% et18$term && !("Body mass index" %in% et18$term))
  # audit-0902 F-7: --with-rcs used to hand off the ANALYSIS faithfully and the
  # PRESENTATION not at all, so the handed-off rcs run fired RC-17 on its first
  # line. The labels must be translated into rcs-analysis's own dialect.
  h18 <- readLines(file.path(r18$dir, "draft", "lbl_rcs_handoff_command.txt"), warn = FALSE)
  check("F-7: the hand-off command file is still exactly one runnable line", length(h18) == 1L,
        sprintf("%d line(s)", length(h18)))
  h18 <- paste(h18, collapse = " ")
  check("F-7: --with-rcs translates --labels into rcs's --exposure-label/--outcome-label/--covar-labels",
        grepl("--exposure-label", h18, fixed = TRUE) &&
          grepl("Body mass index", h18, fixed = TRUE) &&
          grepl("--outcome-label", h18, fixed = TRUE) &&
          grepl("5-year mortality", h18, fixed = TRUE) &&
          grepl("--covar-labels", h18, fixed = TRUE) &&
          grepl("Age,Sex", h18, fixed = TRUE), h18)
  # A display name carrying rcs's own list separator cannot be encoded in
  # --covar-labels; withholding that ONE flag is correct, and it must not take
  # the other two down with it or turn the run into an error.
  r18b <- run("lblc", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                        "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                        "--labels", shQuote("bmi=Body mass index;dead5=5-year mortality;age=Age, years;sex=Sex"),
                        "--with-rcs", "--prefix", "lblc"))
  check("F-7: a comma-bearing covariate label does not break the run", r18b$ok,
        if (!r18b$ok) utils::tail(strsplit(r18b$log, "\n")[[1]], 5) else "")
  if (r18b$ok) {
    h18b <- paste(readLines(file.path(r18b$dir, "draft", "lblc_rcs_handoff_command.txt"), warn = FALSE),
                  collapse = " ")
    check("F-7: --covar-labels is withheld (with a console note) when a label contains a comma",
          !grepl("--covar-labels", h18b, fixed = TRUE) &&
            grepl("--exposure-label", h18b, fixed = TRUE) &&
            grepl("--outcome-label", h18b, fixed = TRUE) &&
            grepl("contain a comma", r18b$log, fixed = TRUE), h18b)
  }
}
r19 <- run("lbl_both", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                         "--model", "logistic", "--model3", "age", "--labels", "a=b", "--labels-file", "x.csv"))
check("--labels and --labels-file together are rejected", !r19$ok && grepl("MS_INVALID_PARAMETER", r19$log))

# --- M10: forest figure footnote never claims "of NHANES" for a non-NHANES dataset ----
cat("  M10. Forest footnote never asserts NHANES provenance\n")
if (r1$ok) {
  # r1 (section 1 above) has --subgroups and a survey design declared on
  # survival::nafld1-derived data, which has nothing to do with NHANES.
  fp_bytes <- readBin(file.path(r1$dir, "figures", "run1_subgroup_forest.png"), "raw",
                      file.info(file.path(r1$dir, "figures", "run1_subgroup_forest.png"))$size)
  # A PNG embeds any drawn text as pixels, not as searchable bytes, so this
  # checks the SOURCE of the footnote (the R call site) rather than OCRing
  # the image: survey_design_note() is the single shared function that both
  # legend_en() and run_assoc.R's build_forest_footnote() call now draw
  # from, and it is unit-tested directly here.
  sv3 <- file.path(tmp, "footnote_probe.R")
  writeLines(c(
    sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "..", "_shared", "scripts"))),
    sprintf('here2 <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
    'suppressMessages({source(file.path(src,"forest.R")); source(file.path(here2,"assoc_report.R"))})',
    'fn <- build_forest_footnote(adjustment_vars = c("age","sex"), svy_design = FALSE,',
    '  p_interaction_method = "wald_f_design_df", n_subgroups = 2, extra = survey_design_note("survey"))',
    'ok <- grepl("probability sampling design", fn) && !grepl("NHANES", fn)',
    'cat(sprintf("%s\\n", if (ok) "FOOTNOTEOK" else paste("FOOTNOTEBAD:", fn)))'
  ), sv3)
  sres_fn <- suppressWarnings(system2("Rscript", shQuote(sv3), stdout = TRUE, stderr = TRUE))
  check("run_assoc.R's forest-footnote call path never bakes in an NHANES claim",
        any(grepl("^FOOTNOTEOK$", sres_fn)), paste(utils::tail(sres_fn, 3), collapse = " | "))
  legend18 <- draft_text(r1$dir, "run1")
  check("the figure legend's survey sentence also has no NHANES claim (never drifts from the footnote)",
        grepl("probability sampling design", legend18) && !grepl("NHANES", legend18))
}

# --- M5: the design-df basis is declared for coefficient CIs/P, not just the
# interaction test ----
cat("  M5. Methods declares the design-df basis used for coefficient CIs/P (not just P for interaction)\n")
if (r1$ok) {
  dt_r1 <- draft_text(r1$dir, "run1")
  check("a survey-weighted run's Methods states which df basis coefficient CIs/P use",
        grepl("degf(design)", dt_r1, fixed = TRUE) &&
          grepl("coefficient", dt_r1, ignore.case = TRUE))
}

# --- M7 (remaining rules): AW-01 and AW-10 also use the honest if/else shape ----
cat("  M7 (AW-01/AW-10). Every [pass] row states why it did not trigger, never the alarm text\n")
if (r1$ok) {
  qc_r1 <- qc_text(r1$dir, "run1")
  check("AW-01 [pass] line explains why (subgroups/mediators/model-size), not silence",
        grepl("\\[pass\\] \\*\\*AW-01\\*\\*: Not triggered", qc_r1))
  check("AW-10 [pass] line says 'no bare cross-subgroup contrast was found', not the alarm text",
        grepl("\\[pass\\] \\*\\*AW-10\\*\\*: Not triggered", qc_r1))
}

# --- fabricated-citation fix: reporting-templates.md no longer attributes the
# trend-scoring quote to PMID 39331593 ----
cat("  Fabricated-citation fix: reporting-templates.md\n")
rt_path <- file.path(here, "..", "references", "reporting-templates.md")
rt_txt <- paste(readLines(rt_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("reporting-templates.md no longer attributes the median-scoring quote to PMID 39331593",
      !grepl("39331593", rt_txt, fixed = TRUE) ||
        !grepl("the median value of each quartile was used", rt_txt, fixed = TRUE))

# --- M6 (spec_used.yaml): the emitted provenance spec is valid AND replayable,
# preserving the survey design (was: silently downgraded to unweighted) ----
cat("  M6 (provenance). spec_used.yaml is valid YAML and replaying it keeps the survey design\n")
if (r1$ok) {
  spec_file <- file.path(r1$dir, "provenance", "run1_spec_used.yaml")
  replay_out <- file.path(tmp, "replay_out")
  res_replay <- suppressWarnings(system2("Rscript",
    # --outcome-rare is not expressible in the shared spec schema (see run_assoc.R's
    # coverage note), so a replay of an evalue run re-supplies it as a CLI flag (A9).
    c(shQuote(runner), "--spec", shQuote(spec_file), "--outdir", shQuote(replay_out), "--prefix", "rep",
      "--outcome-rare", "false"),
    stdout = TRUE, stderr = TRUE))
  ok_replay <- is.null(attr(res_replay, "status")) || attr(res_replay, "status") == 0
  check("provenance/*_spec_used.yaml parses and replays via --spec without error",
        ok_replay, paste(utils::tail(res_replay, 5), collapse = " | "))
  if (ok_replay) {
    check("the replay ran WEIGHTED (survey design preserved), not silently downgraded to unweighted",
          any(grepl("survey design = TRUE", res_replay)))
    orig_et <- read_csv2(r1$dir, file.path("tables", "run1_model_progression.csv"))
    rep_et <- read_csv2(replay_out, file.path("tables", "rep_model_progression.csv"))
    cols <- c("term", "level", "analysis_id", "estimate", "ci_low", "ci_high", "p_value", "n_unweighted")
    check("replayed Model 1-3 progression table is numerically identical to the original run",
          isTRUE(all.equal(orig_et[, cols], rep_et[, cols])))
  }
}


# ============ 8. P3 extension: rate outcomes and clustered binary outcomes ===
# research/phase3/P3-assoc-extensions.md sec 10. Everything above this line is
# the pre-extension regression gate and is untouched. The fixtures below are
# the spec's own literal synthetic data -- never sampled, never downloaded.

cat("\n8. P3 extension -- rate outcomes (--offset) and clustered binary outcomes (--cluster)\n")

# --- 8.1 literal fixtures ----------------------------------------------------
# SPEC DEFECT, resolved and recorded here rather than silently: P3 sec 10.2's
# cluster_binary block declares 20 clusters of 6 (120 rows) but its literal
# `outcome` vector holds 144 values. The declared design (20 clusters x 6, the
# number every assertion in sec 10.2 is written against) is kept, and the first
# 120 literal outcome values are used. Nothing is sampled or regenerated.
rate_overdispersed <- data.frame(
  record_id = paste0("r", 1:24),
  exposure = c(0.2,0.4,0.6,0.8,1.0,1.2,1.4,1.6,1.8,2.0,2.2,2.4,
               0.3,0.5,0.7,0.9,1.1,1.3,1.5,1.7,1.9,2.1,2.3,2.5),
  age = c(31,42,48,55,37,63,45,51,59,40,68,47,34,46,52,60,39,66,44,57,62,41,70,49),
  device_days = c(80,120,100,90,110,75,125,95,105,85,115,100,90,105,80,120,95,110,85,125,100,75,115,105),
  event_count = c(0,12,0,18,1,25,0,20,2,30,0,24,1,16,0,27,2,34,0,22,3,29,0,26),
  stringsAsFactors = FALSE)
rate_overdispersed$unit_type <- rep(c("ICU", "Ward"), 12)
rate_csv <- file.path(tmp, "rate_overdispersed.csv")
utils::write.csv(rate_overdispersed, rate_csv, row.names = FALSE)

.cb_outcome <- c(
  0,1,0,1,0,1, 0,1,0,0,0,1, 1,1,0,1,1,1, 0,0,0,1,0,0,
  1,1,1,1,0,1, 0,1,0,1,0,0, 1,1,0,1,1,0, 0,0,0,0,0,1,
  1,1,1,0,1,1, 0,1,0,0,1,0, 1,1,0,1,0,1, 0,0,0,1,0,0,
  1,1,1,1,1,0, 0,0,1,0,0,1, 1,1,1,1,0,1, 0,1,0,1,0,1,
  1,1,0,1,1,1, 0,0,0,0,1,0, 1,1,1,0,1,1, 0,1,0,0,0,1,
  1,1,0,1,1,0, 0,0,0,1,0,0, 1,1,1,1,1,1, 0,1,0,1,0,1)
cluster_binary <- data.frame(
  hospital_id = rep(paste0("h", sprintf("%02d", 1:20)), each = 6),
  exposure = rep(c(0,1,0,1,0,1), 20),
  age = rep(c(31,44,52,38,61,47), 20),
  outcome = .cb_outcome[1:120], stringsAsFactors = FALSE)
cluster_binary$sex <- rep(c("Female", "Female", "Male", "Male", "Female", "Male"), 20)
cluster_csv <- file.path(tmp, "cluster_binary.csv")
utils::write.csv(cluster_binary, cluster_csv, row.names = FALSE)

RATE_ARGS <- c("--data", shQuote(rate_csv), "--exposure", "exposure", "--outcome", "event_count",
               "--model", "poisson", "--offset", "device_days", "--count-family", "auto",
               "--rate-unit", "1000", "--offset-unit-label", "device-days",
               "--model2", "age", "--model3", "age",
               "--model2-rationale", shQuote("age confounds device exposure"),
               "--model3-rationale", shQuote("age confounds device exposure"),
               "--subgroups", "unit_type", "--quantiles", "3", "--force")
CLUS_ARGS <- c("--data", shQuote(cluster_csv), "--exposure", "exposure", "--outcome", "outcome",
               "--model", "logistic", "--cluster", "hospital_id",
               "--model2", "age", "--model3", "age",
               "--model2-rationale", shQuote("age"), "--model3-rationale", shQuote("age"),
               "--subgroups", "sex", "--quantiles", "2", "--force")

# --- 8.2 rate route: sec 10.1 assertions 1-4 ---------------------------------
cat("  8.1 rate outcome: offset, IRR, crude incidence density, count-family route\n")
r20 <- run("rate", c(RATE_ARGS, "--prefix", "rt"))
check("rate run (--model poisson --offset device_days) completes", r20$ok,
      if (!r20$ok) utils::tail(strsplit(r20$log, "\n")[[1]], 8) else "")
if (r20$ok) {
  f20 <- files_in(r20$dir)
  for (want in c("tables/rt_crude_incidence_density.csv", "tables/rt_crude_incidence_density.md",
                 "tables/rt_count_model_diagnostics.csv", "tables/rt_count_model_diagnostics.md",
                 "figures/rt_subgroup_forest.png", "figures/rt_subgroup_forest.pdf",
                 "draft/rt_draft.md", "qc/rt_qc.csv", "rt_results.json")) {
    check(sprintf("rate run produced %s", want), want %in% f20)
  }

  j20 <- jread(r20$dir, "rt")
  check("rate run froze every input row (n_cc == nrow(fixture))",
        !is.null(j20) && identical(as.integer(j20$n_cc), nrow(rate_overdispersed)),
        if (!is.null(j20)) sprintf("n_cc=%d", j20$n_cc) else "no json")
  check("Pearson dispersion on this deliberately overdispersed fixture exceeds 1.50",
        !is.null(j20) && j20$rate_analysis$pearson_dispersion > 1.50,
        if (!is.null(j20)) sprintf("phi=%.4f", j20$rate_analysis$pearson_dispersion) else "no json")
  check("results.json records the offset semantics (raw variable + engine-applied log)",
        !is.null(j20) && identical(j20$rate_analysis$offset_raw_variable, "device_days") &&
          isTRUE(j20$rate_analysis$offset_logged_by_engine))
  check("results.json records the rate unit and its English denominator label",
        !is.null(j20) && identical(as.numeric(j20$rate_analysis$rate_unit), 1000) &&
          identical(j20$rate_analysis$offset_unit_label, "device-days"))

  cm20 <- read_csv2(r20$dir, file.path("tables", "rt_count_model_diagnostics.csv"))
  check("count_model_diagnostics records both a Poisson and a quasi-Poisson candidate",
        all(c("poisson", "quasipoisson") %in% cm20$family), paste(cm20$family, collapse = ","))
  check("count_model_diagnostics marks exactly one row primary", sum(cm20$role == "primary") == 1,
        paste(cm20$family[cm20$role == "primary"], collapse = ","))
  check("every count_model_diagnostics row states why it holds that role",
        all(nzchar(cm20$selected_reason)))
  # P3 sec 1.1 rule 4 / sec 9 landmine 5: quasi-Poisson has NO likelihood AIC.
  check("quasi-Poisson never gets an AIC (no invented quasi-AIC anywhere)",
        all(is.na(cm20$AIC[cm20$family == "quasipoisson"])) &&
          all(is.na(cm20$logLik[cm20$family == "quasipoisson"])))
  cmmd20 <- paste(readLines(file.path(r20$dir, "tables", "rt_count_model_diagnostics.md"),
                            warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("the rendered count-diagnostics table prints quasi-Poisson's AIC as 'not applicable'",
        grepl("not applicable", cmmd20, fixed = TRUE))
  check("quasi-Poisson keeps the Poisson coefficient but changes its SE (Gardner 1995 / Ver Hoef 2007)",
        abs(cm20$exposure_beta[cm20$family == "poisson"] -
              cm20$exposure_beta[cm20$family == "quasipoisson"]) < 1e-8 &&
          cm20$exposure_se[cm20$family == "quasipoisson"] > cm20$exposure_se[cm20$family == "poisson"])

  et20 <- read_csv2(r20$dir, file.path("tables", "rt_model_progression.csv"))
  check("every progression row is labelled IRR, never RR/OR/HR", all(et20$effect_type == "IRR"),
        paste(unique(et20$effect_type), collapse = ","))
  check("every progression row carries the offset variable and the selected family",
        all(et20$offset_variable == "device_days") &&
          length(unique(et20$selected_count_family)) == 1 &&
          all(et20$offset_logged_by_engine))
  # One selected family, one offset and one frozen cohort mean each tier's
  # continuous / quantile / trend rows must all carry that tier's single hash.
  # (Two tiers with an identical covariate set legitimately share one hash.)
  .hpt <- tapply(et20$model_spec_hash[!is.na(et20$model_spec_hash)],
                 et20$analysis_id[!is.na(et20$model_spec_hash)],
                 function(z) length(unique(z)))
  check("one selected family drives Model 1/2/3, quantiles and trend (one model_spec_hash per tier)",
        all(.hpt == 1), sprintf("distinct hashes per tier: %s", paste(.hpt, collapse = ",")))
  sd20 <- read_csv2(r20$dir, file.path("tables", "rt_subgroup_detail.csv"))
  check("subgroup rows are IRR on the same offset/family contract",
        all(sd20$offset_variable == "device_days") &&
          all(sd20$effect_type[!is.na(sd20$effect_type)] == "IRR"))
  it20 <- read_csv2(r20$dir, file.path("tables", "rt_interaction_tests.csv"))
  check("the interaction test names the offset-carrying family route it actually used",
        all(grepl("offset", it20$method[!is.na(it20$method)])), paste(it20$method, collapse = ","))

  cd20 <- read_csv2(r20$dir, file.path("tables", "rt_crude_incidence_density.csv"))
  check("crude incidence table has an Overall row plus one row per displayed exposure group",
        nrow(cd20) == 1 + 3 && sum(cd20$stratum_type == "overall") == 1, sprintf("%d rows", nrow(cd20)))
  # P3 sec 5.2 MUST rule 16 / landmine 3: ratio of SUMS, not mean of row rates.
  ov20 <- cd20[cd20$stratum_type == "overall", ]
  check("the Overall crude rate is (sum events / sum device-days) * 1000, not a mean of row rates",
        abs(ov20$incidence_density -
              sum(rate_overdispersed$event_count) / sum(rate_overdispersed$device_days) * 1000) < 1e-8,
        sprintf("%.6f", ov20$incidence_density))
  check("crude events and exposure time partition exactly across the displayed exposure groups",
        sum(cd20$events[cd20$stratum_type != "overall"]) == ov20$events &&
          abs(sum(cd20$exposure_time[cd20$stratum_type != "overall"]) - ov20$exposure_time) < 1e-8)
  check("crude limits are declared exact Poisson, and the CI brackets the point estimate",
        all(cd20$ci_method == "exact Poisson") &&
          all(cd20$ci_low <= cd20$incidence_density + 1e-9 &
                cd20$incidence_density <= cd20$ci_high + 1e-9))
  check("crude rows carry the numeric rate unit and the English denominator label",
        all(cd20$rate_unit == 1000) && all(cd20$offset_unit_label == "device-days"))
  cdmd20 <- paste(readLines(file.path(r20$dir, "tables", "rt_crude_incidence_density.md"),
                            warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("the crude-rate table header AND its note both state 'per 1000 device-days'",
        grepl("per 1000 device-days", cdmd20) &&
          grepl("multiplied by 1000", cdmd20) && grepl("total device-days", cdmd20))
  check("the crude-rate note separates exact crude limits from adjusted IRRs",
        grepl("exact Poisson intervals for crude rates", cdmd20) &&
          grepl("Adjusted IRRs are reported separately and are not exact intervals", cdmd20))

  dt20 <- draft_text(r20$dir, "rt")
  check("the rate draft says 'incidence rate ratio', never 'odds ratio'/'hazard ratio'",
        grepl("incidence rate ratio", dt20) && !grepl("odds ratio", dt20) && !grepl("hazard ratio", dt20))
  check("the rate draft states the denominator context in prose",
        grepl("per 1000 device-days", dt20))
  check("the rate draft names the count family that produced the interval",
        grepl("using quasi-Poisson regression", dt20) || grepl("using Poisson regression", dt20) ||
          grepl("using negative-binomial regression", dt20))
  check("the rate draft discloses that repeated events and zero inflation are not modelled",
        grepl("not within-unit recurrent-event correlation", dt20) &&
          grepl("zero-inflated or hurdle", dt20))
  check("the rate Methods names the dispersion threshold as an engineering heuristic, not a law",
        grepl("engineering threshold of 1.50", dt20))
  check("the rate draft never prints a forbidden P (P = 0.000 / P = <)",
        !grepl("P = 0\\.000", dt20) && !grepl("P = <", dt20, fixed = TRUE))
  check("--labels-free run still never leaks a raw slug into the figure legend",
        grepl("log\\(device_days\\)", dt20) || grepl("log\\(Device exposure\\)", dt20))

  qc20 <- read_csv2(r20$dir, file.path("qc", "rt_qc.csv"))
  check("the rate QC report contains AW-18..AW-26 and keeps AW-01..AW-17",
        all(sprintf("AW-%02d", 1:26) %in% qc20$id), sprintf("%d rules", nrow(qc20)))
  check("AW-22 fires on this overdispersed fixture and names the selected primary family",
        isTRUE(qc20$triggered[qc20$id == "AW-22"]) &&
          grepl("Primary family:", qc20$message[qc20$id == "AW-22"]))
  check("AW-23 (underdispersion) does NOT fire, and its pass row states the observed dispersion",
        isFALSE(qc20$triggered[qc20$id == "AW-23"]) &&
          grepl("Not triggered: Pearson dispersion was", qc20$message[qc20$id == "AW-23"]))
  check("AW-19 does not fire (this fixture has events) and says how many",
        isFALSE(qc20$triggered[qc20$id == "AW-19"]) &&
          grepl("events remain", qc20$message[qc20$id == "AW-19"]))
  check("every extension QC pass row explains itself instead of repeating the alarm text",
        all(grepl("^Not triggered", qc20$message[!qc20$triggered & grepl("^AW-(1[89]|[234][0-9])$", qc20$id)])))
  check("extension QC rows carry the metric/threshold/suggested_action schema columns",
        all(c("metric", "threshold", "suggested_action") %in% names(qc20)))
}

# --- 8.3 AW-20: a zero-event displayed stratum survives with a finite upper limit
cat("  8.2 a zero-event crude stratum keeps rate 0 and a finite exact upper limit (AW-20)\n")
rate_zero <- rate_overdispersed
rate_zero$event_count[rate_zero$exposure <= 0.9] <- 0
rate_zero_csv <- file.path(tmp, "rate_zero_stratum.csv")
utils::write.csv(rate_zero, rate_zero_csv, row.names = FALSE)
r21 <- run("rate_zero", c("--data", shQuote(rate_zero_csv), "--exposure", "exposure",
                          "--outcome", "event_count", "--model", "poisson",
                          "--offset", "device_days", "--rate-unit", "1000",
                          "--count-family", "poisson",
                          "--offset-unit-label", "device-days", "--model3", "age",
                          "--model3-rationale", shQuote("age"), "--quantiles", "3",
                          "--force", "--prefix", "rz"))
check("a fixture with an all-zero exposure group still completes", r21$ok,
      if (!r21$ok) utils::tail(strsplit(r21$log, "\n")[[1]], 8) else "")
if (r21$ok) {
  cd21 <- read_csv2(r21$dir, file.path("tables", "rz_crude_incidence_density.csv"))
  z <- cd21[cd21$stratum_type != "overall" & cd21$events == 0, , drop = FALSE]
  check("the zero-event stratum is retained, not dropped", nrow(z) >= 1, sprintf("%d row(s)", nrow(z)))
  check("its rate is exactly 0 with a finite one-sided exact upper limit and no continuity correction",
        nrow(z) >= 1 && all(z$incidence_density == 0) && all(z$ci_low == 0) &&
          all(is.finite(z$ci_high) & z$ci_high > 0),
        if (nrow(z)) sprintf("rate=%.4f ci=[%.4f, %.4f]", z$incidence_density[1], z$ci_low[1], z$ci_high[1]) else "")
  qc21 <- read_csv2(r21$dir, file.path("qc", "rz_qc.csv"))
  check("AW-20 fires and says no stratum was dropped",
        isTRUE(qc21$triggered[qc21$id == "AW-20"]) &&
          grepl("no stratum was dropped", qc21$message[qc21$id == "AW-20"]))
}

# --- 8.4 offset validity: nothing invalid ever reaches log() ------------------
cat("  8.3 invalid exposure-time denominators are refused or excluded before any fit\n")
mk_rate <- function(nm, mutate) {
  d <- rate_overdispersed; d <- mutate(d)
  f <- file.path(tmp, nm); utils::write.csv(d, f, row.names = FALSE, na = "NA"); f
}
bad_char <- mk_rate("rate_char.csv", function(d) {
  # paste0(), not as.character(): a stringified number round-trips back to
  # numeric through write.csv()/read.csv() and would not test anything.
  d$device_days <- paste0(d$device_days, " days"); d })
r22 <- run("rate_char", c("--data", shQuote(bad_char), "--exposure", "exposure", "--outcome", "event_count",
                          "--model", "poisson", "--offset", "device_days", "--model3", "age", "--prefix", "rc"))
check("a character exposure-time column is a hard MS_INVALID_PARAMETER",
      !r22$ok && grepl("MS_INVALID_PARAMETER", r22$log) && grepl("NUMERIC", r22$log))
bad_all0 <- mk_rate("rate_all0.csv", function(d) { d$device_days <- 0; d })
r23 <- run("rate_all0", c("--data", shQuote(bad_all0), "--exposure", "exposure", "--outcome", "event_count",
                          "--model", "poisson", "--offset", "device_days", "--model3", "age", "--prefix", "r0"))
check("an all-zero exposure-time column is refused before any fit (log(0) never reached)",
      !r23$ok && grepl("MS_INVALID_PARAMETER", r23$log) && grepl("no finite positive value", r23$log))
bad_mixed <- mk_rate("rate_mixed.csv", function(d) {
  d$device_days[1:4] <- c(NA, Inf, 0, -1); d })
r24 <- run("rate_mixed", c("--data", shQuote(bad_mixed), "--exposure", "exposure", "--outcome", "event_count",
                           "--model", "poisson", "--offset", "device_days", "--model3", "age",
                           "--model3-rationale", shQuote("age"), "--force", "--prefix", "rm"))
check("NA/Inf/0/-1 exposure-time rows follow the declared AW-18 exclusion path instead of aborting",
      r24$ok, if (!r24$ok) utils::tail(strsplit(r24$log, "\n")[[1]], 6) else "")
if (r24$ok) {
  j24 <- jread(r24$dir, "rm")
  check("exactly the 4 invalid exposure-time rows were removed and counted",
        !is.null(j24) && identical(as.integer(j24$rate_analysis$offset_rows_removed), 4L) &&
          identical(as.integer(j24$n_cc), nrow(rate_overdispersed) - 4L),
        if (!is.null(j24)) sprintf("removed=%d n_cc=%d", j24$rate_analysis$offset_rows_removed, j24$n_cc) else "no json")
  qc24 <- read_csv2(r24$dir, file.path("qc", "rm_qc.csv"))
  check("AW-18 fires and reports the removal as a percentage of otherwise eligible rows",
        isTRUE(qc24$triggered[qc24$id == "AW-18"]) &&
          grepl("only positive finite exposure time", qc24$message[qc24$id == "AW-18"]))
  cd24 <- read_csv2(r24$dir, file.path("tables", "rm_crude_incidence_density.csv"))
  check("every retained crude rate is finite (no -Inf leaked out of a log)",
        all(is.finite(cd24$incidence_density)) && all(cd24$exposure_time > 0))
}
r25 <- run("rate_noninteger", c("--data", shQuote(mk_rate("rate_frac.csv", function(d) {
  d$event_count <- d$event_count + 0.5; d })), "--exposure", "exposure", "--outcome", "event_count",
  "--model", "poisson", "--offset", "device_days", "--model3", "age", "--prefix", "rf"))
check("a non-integer event count is refused (no silent rounding)",
      !r25$ok && grepl("MS_INVALID_PARAMETER", r25$log) && grepl("integer-valued", r25$log))

# --- 8.5 rate flag-compatibility matrix (P3 sec 4.2) -------------------------
cat("  8.4 rate flag-compatibility matrix\n")
r26 <- run("off_logistic", c("--data", shQuote(rate_csv), "--exposure", "exposure",
                             "--outcome", "event_count", "--model", "logistic",
                             "--offset", "device_days", "--model3", "age", "--prefix", "ol"))
check("--offset with a non-Poisson model is rejected",
      !r26$ok && grepl("MS_INVALID_PARAMETER", r26$log) && grepl("--model poisson", r26$log))
r27 <- run("family_no_offset", c("--data", shQuote(rate_csv), "--exposure", "exposure",
                                 "--outcome", "event_count", "--model", "poisson",
                                 "--count-family", "negative-binomial", "--model3", "age", "--prefix", "fn"))
check("--count-family without --offset is rejected (legacy ordinary Poisson stays untouched)",
      !r27$ok && grepl("MS_INVALID_PARAMETER", r27$log) && grepl("requires --offset", r27$log))
r28 <- run("bad_family", c("--data", shQuote(rate_csv), "--exposure", "exposure",
                           "--outcome", "event_count", "--model", "poisson", "--offset", "device_days",
                           "--count-family", "zip", "--model3", "age", "--prefix", "bf"))
check("an unknown --count-family value is rejected with the allowed set named",
      !r28$ok && grepl("MS_INVALID_PARAMETER", r28$log) && grepl("negative-binomial", r28$log))
r29 <- run("bad_rate_unit", c("--data", shQuote(rate_csv), "--exposure", "exposure",
                              "--outcome", "event_count", "--model", "poisson", "--offset", "device_days",
                              "--rate-unit", "0", "--model3", "age", "--prefix", "bu"))
check("--rate-unit 0 is rejected", !r29$ok && grepl("MS_INVALID_PARAMETER", r29$log))
r30 <- run("cluster_plus_offset", c("--data", shQuote(rate_csv), "--exposure", "exposure",
                                    "--outcome", "event_count", "--model", "poisson",
                                    "--offset", "device_days", "--cluster", "unit_type",
                                    "--cluster-method", "gee", "--model3", "age", "--prefix", "co"))
check("--cluster combined with --offset is rejected in this version",
      !r30$ok && grepl("MS_INVALID_PARAMETER", r30$log))

# --- 8.6 rate: --spec replay reproduces the route exactly --------------------
cat("  8.5 rate --spec replay: identical rows, family, hash and numeric tables\n")
if (r20$ok) {
  spec_rt <- file.path(r20$dir, "provenance", "rt_spec_used.yaml")
  replay_rt <- file.path(tmp, "rate_replay")
  res_rt <- suppressWarnings(system2("Rscript",
    c(shQuote(runner), "--spec", shQuote(spec_rt), "--outdir", shQuote(replay_rt),
      "--prefix", "rtr", "--subgroups", "unit_type", "--quantiles", "3", "--force"),
    stdout = TRUE, stderr = TRUE))
  ok_rt <- is.null(attr(res_rt, "status")) || attr(res_rt, "status") == 0
  check("provenance/*_spec_used.yaml from a rate run replays through --spec",
        ok_rt, paste(utils::tail(res_rt, 6), collapse = " | "))
  if (ok_rt) {
    a <- read_csv2(r20$dir, file.path("tables", "rt_model_progression.csv"))
    b <- read_csv2(replay_rt, file.path("tables", "rtr_model_progression.csv"))
    cols <- c("term", "level", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high",
              "p_value", "n_unweighted", "model_spec_hash", "offset_variable",
              "requested_count_family", "selected_count_family", "pearson_dispersion")
    check("the replayed rate progression table is numerically identical, including the model_spec_hash",
          isTRUE(all.equal(a[, cols], b[, cols])))
    ca <- read_csv2(r20$dir, file.path("tables", "rt_crude_incidence_density.csv"))
    cb <- read_csv2(replay_rt, file.path("tables", "rtr_crude_incidence_density.csv"))
    check("the replayed crude incidence-density table is numerically identical",
          isTRUE(all.equal(ca[, setdiff(names(ca), "stratum_display")],
                           cb[, setdiff(names(cb), "stratum_display")])))
  }
}

# --- 8.7 GLMM route: sec 10.2 assertions 1, 2, 4 -----------------------------
cat("  8.6 clustered binary, GLMM: conditional OR, latent ICC, MOR, profile limits\n")
r31 <- run("glmm", c(CLUS_ARGS, "--cluster-method", "glmm", "--glmm-engine", "lme4", "--prefix", "gl"))
check("GLMM run (--cluster hospital_id --cluster-method glmm) completes", r31$ok,
      if (!r31$ok) utils::tail(strsplit(r31$log, "\n")[[1]], 8) else "")
if (r31$ok) {
  f31 <- files_in(r31$dir)
  for (want in c("tables/gl_cluster_diagnostics.csv", "tables/gl_cluster_diagnostics.md",
                 "tables/gl_cluster_heterogeneity.csv", "tables/gl_cluster_heterogeneity.md",
                 "figures/gl_subgroup_forest.png", "figures/gl_subgroup_forest.pdf",
                 "draft/gl_draft.md", "gl_results.json")) {
    check(sprintf("GLMM run produced %s", want), want %in% f31)
  }
  j31 <- jread(r31$dir, "gl")
  check("GLMM records 20 clusters", !is.null(j31) && identical(as.integer(j31$cluster_analysis$n_clusters), 20L),
        if (!is.null(j31)) sprintf("K=%d", j31$cluster_analysis$n_clusters) else "no json")
  check("GLMM declares the cluster-specific (conditional) estimand in JSON",
        !is.null(j31) && identical(j31$cluster_analysis$estimand, "cluster-specific (conditional)"))
  et31 <- read_csv2(r31$dir, file.path("tables", "gl_model_progression.csv"))
  check("every GLMM effect row is labelled OR with the cluster-specific estimand",
        all(et31$effect_type == "OR") && all(et31$estimand == "cluster-specific (conditional)") &&
          all(et31$cluster_method == "glmm") && all(et31$engine == "lme4"))
  sd31 <- read_csv2(r31$dir, file.path("tables", "gl_subgroup_detail.csv"))
  check("the forest rows share the same cluster variable, method and K as the progression table",
        all(sd31$cluster_variable == "hospital_id") && all(sd31$cluster_method == "glmm") &&
          all(sd31$n_clusters == 20),
        "an unclustered glm must never leak into a clustered forest row")

  het31 <- read_csv2(r31$dir, file.path("tables", "gl_cluster_heterogeneity.csv"))
  for (m in c("random_intercept_sd", "random_intercept_variance", "latent_icc", "median_odds_ratio")) {
    check(sprintf("GLMM heterogeneity table has a %s row", m), m %in% het31$metric)
  }
  icc <- het31$estimate[het31$metric == "latent_icc"]
  mor <- het31$estimate[het31$metric == "median_odds_ratio"]
  sdv <- het31$estimate[het31$metric == "random_intercept_sd"]
  vv  <- het31$estimate[het31$metric == "random_intercept_variance"]
  check("latent ICC is in [0, 1)", is.finite(icc) && icc >= 0 && icc < 1, sprintf("%.6f", icc))
  check("MOR is at least 1", is.finite(mor) && mor >= 1, sprintf("%.6f", mor))
  check("the reported variance is the square of the reported SD (one fitted object, not two)",
        abs(vv - sdv^2) < 1e-8)
  check("ICC and MOR are the declared closed forms of that same variance",
        abs(icc - vv / (vv + pi^2 / 3)) < 1e-9 &&
          abs(mor - exp(0.67448975 * sqrt(2 * vv))) < 1e-9)
  ci_ok <- !is.na(het31$ci_low[het31$metric == "latent_icc"])
  if (ci_ok) {
    check("ICC/MOR limits are finite, monotone, and bracket their point estimate",
          all(het31$ci_low[1:4] <= het31$estimate[1:4] + 1e-9) &&
            all(het31$estimate[1:4] <= het31$ci_high[1:4] + 1e-9) &&
            all(is.finite(c(het31$ci_low[1:4], het31$ci_high[1:4]))))
    check("ICC/MOR limits come from the transformed random-SD profile, never an unlabelled Wald interval",
          all(grepl("profile likelihood", het31$ci_method[1:4])),
          paste(unique(het31$ci_method[1:4]), collapse = " | "))
    check("the transformed ICC limits are exactly the closed form applied to the squared SD limits",
          abs(het31$ci_low[het31$metric == "latent_icc"] -
                (het31$ci_low[het31$metric == "random_intercept_sd"]^2 /
                   (het31$ci_low[het31$metric == "random_intercept_sd"]^2 + pi^2 / 3))) < 1e-9)
  } else {
    check("a failed random-effect profile leaves the limits missing and fires AW-40",
          isTRUE(read_csv2(r31$dir, file.path("qc", "gl_qc.csv"))$triggered[
            read_csv2(r31$dir, file.path("qc", "gl_qc.csv"))$id == "AW-40"]))
  }
  check("the GLMM heterogeneity table marks the GEE working correlation not-applicable, not zero",
        isFALSE(het31$applicable[het31$metric == "working_correlation_alpha"]) &&
          is.na(het31$estimate[het31$metric == "working_correlation_alpha"]))

  dt31 <- draft_text(r31$dir, "gl")
  check("the GLMM draft states the cluster-specific estimand in words",
        grepl("cluster-specific \\(conditional\\) odds ratios", dt31))
  check("the GLMM draft reports the variance, SD, ICC and MOR together",
        grepl("random-intercept variance", dt31) && grepl("latent-scale ICC", dt31) &&
          grepl("median odds ratio", dt31))
  check("the GLMM draft says the MOR is heterogeneity, not an exposure effect",
        grepl("it is not an exposure effect", dt31))
  check("the GLMM draft names the profile-likelihood basis for the heterogeneity limits",
        grepl("profile-likelihood interval for the random-intercept standard deviation", dt31))
  check("the GLMM draft says the estimand was chosen a priori, not by P value",
        grepl("not selected or ranked by statistical significance", dt31))
  check("the GLMM figure legend names a likelihood-ratio interaction test",
        grepl("likelihood-ratio testing with identical random-intercept structure", dt31))
  check("the GLMM Methods claims lme4 and never geepack",
        grepl("lme4", dt31) && !grepl("geepack", dt31))
  cdg31 <- read_csv2(r31$dir, file.path("tables", "gl_cluster_diagnostics.csv"))
  for (d in c("n_clusters", "cluster_size_min", "cluster_size_median", "cluster_size_max",
              "n_singleton_clusters", "n_events", "n_non_events", "n_clusters_both_classes",
              "optimizer_code", "max_scaled_gradient", "hessian_status", "singular_fit",
              "random_effect_profile")) {
    check(sprintf("GLMM diagnostics expose %s", d), d %in% cdg31$diagnostic)
  }
  cdgmd31 <- paste(readLines(file.path(r31$dir, "tables", "gl_cluster_diagnostics.md"),
                             warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("the rendered cluster-diagnostics table uses reader-facing names, not machine slugs",
        grepl("Number of clusters", cdgmd31) && !grepl("n_clusters ", cdgmd31))
  check("no raw cluster ID is ever printed in a reader-facing cluster artefact",
        !grepl("h01", cdgmd31) && !grepl("h01", dt31))
  qc31 <- read_csv2(r31$dir, file.path("qc", "gl_qc.csv"))
  check("the cluster QC report contains AW-27..AW-43 and keeps AW-01..AW-17",
        all(c(sprintf("AW-%02d", 1:17), sprintf("AW-%02d", 27:43)) %in% qc31$id),
        sprintf("%d rules", nrow(qc31)))
  check("AW-29 fires at K=20 (< 50) as a MODERATE, non-blocking reporting flag",
        isTRUE(qc31$triggered[qc31$id == "AW-29"]) && isFALSE(qc31$blocking[qc31$id == "AW-29"]) &&
          identical(qc31$severity[qc31$id == "AW-29"], "medium"))
  check("AW-28 (GEE small-cluster sandwich) does NOT fire on a GLMM run",
        isFALSE(qc31$triggered[qc31$id == "AW-28"]) &&
          grepl("GLMM route", qc31$message[qc31$id == "AW-28"]))
  check("AW-27 does not fire at K=20 and its pass row states the observed K",
        isFALSE(qc31$triggered[qc31$id == "AW-27"]) &&
          grepl("20 clusters remain", qc31$message[qc31$id == "AW-27"]))
  check("AW-30 does not fire at a minimum cluster size of 6",
        isFALSE(qc31$triggered[qc31$id == "AW-30"]))
  check("AW-32's pass row records both outcome classes",
        isFALSE(qc31$triggered[qc31$id == "AW-32"]) &&
          grepl("both outcome classes are present", qc31$message[qc31$id == "AW-32"]))
  check("AW-36 (GEE working-correlation boundary) does not fire on a GLMM run",
        isFALSE(qc31$triggered[qc31$id == "AW-36"]) &&
          grepl("no working correlation parameter", qc31$message[qc31$id == "AW-36"]))
}

# --- 8.8 the closed forms are exact at the boundary --------------------------
cat("  8.7 icc_from_variance(0) == 0 and mor_from_variance(0) == 1\n")
sv_het <- file.path(tmp, "heterogeneity_probe.R")
writeLines(c(
  sprintf('here2 <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
  'suppressMessages(source(file.path(here2, "assoc_core.R")))',
  'ok <- identical(icc_from_variance(0), 0) && identical(mor_from_variance(0), 1) &&',
  '      is.na(icc_from_variance(NA_real_)) && is.na(mor_from_variance(-1)) &&',
  '      abs(icc_from_variance(1.665759) - 0.336135) < 1e-5 &&',
  '      abs(mor_from_variance(1.665759) - 3.425025) < 1e-5',
  'cat(sprintf("%s\\n", if (ok) "HETOK" else sprintf("HETBAD icc0=%s mor0=%s", icc_from_variance(0), mor_from_variance(0))))'
), sv_het)
sres_het <- suppressWarnings(system2("Rscript", shQuote(sv_het), stdout = TRUE, stderr = TRUE))
check("icc_from_variance()/mor_from_variance() are exact at 0 and reproduce the spec's probe values",
      any(grepl("^HETOK$", sres_het)), paste(utils::tail(sres_het, 3), collapse = " | "))

# --- 8.9 GEE route: sec 10.2 assertions 3, 4, 5 ------------------------------
cat("  8.8 clustered binary, GEE: marginal OR, working alpha, not-applicable ICC/MOR\n")
r32 <- run("gee", c(CLUS_ARGS, "--cluster-method", "gee", "--gee-se", "san.se", "--prefix", "ge"))
check("GEE run (--cluster-method gee --gee-se san.se) completes", r32$ok,
      if (!r32$ok) utils::tail(strsplit(r32$log, "\n")[[1]], 8) else "")
if (r32$ok) {
  j32 <- jread(r32$dir, "ge")
  check("GEE declares the population-averaged (marginal) estimand in JSON",
        !is.null(j32) && identical(j32$cluster_analysis$estimand, "population-averaged (marginal)"))
  check("GEE reports a finite exchangeable working correlation",
        !is.null(j32) && is.finite(j32$cluster_analysis$working_correlation_alpha),
        if (!is.null(j32)) sprintf("alpha=%.6f", j32$cluster_analysis$working_correlation_alpha) else "no json")
  check("GEE reports ICC and MOR as JSON null, never a number and never the string 'NA'",
        !is.null(j32) && is.null(j32$cluster_analysis$icc) && is.null(j32$cluster_analysis$median_odds_ratio))
  et32 <- read_csv2(r32$dir, file.path("tables", "ge_model_progression.csv"))
  check("every GEE effect row is labelled OR with the population-averaged estimand",
        all(et32$effect_type == "OR") && all(et32$estimand == "population-averaged (marginal)") &&
          all(et32$engine == "geepack") && all(et32$gee_se_type == "san.se"))
  het32 <- read_csv2(r32$dir, file.path("tables", "ge_cluster_heterogeneity.csv"))
  check("the GEE heterogeneity table has an applicable working_correlation_alpha row",
        isTRUE(het32$applicable[het32$metric == "working_correlation_alpha"]) &&
          is.finite(het32$estimate[het32$metric == "working_correlation_alpha"]))
  check("the GEE heterogeneity table marks latent_icc and median_odds_ratio explicitly not applicable",
        all(isFALSE(het32$applicable[het32$metric == "latent_icc"]),
            isFALSE(het32$applicable[het32$metric == "median_odds_ratio"])) &&
          all(is.na(het32$estimate[het32$metric %in% c("latent_icc", "median_odds_ratio")])))
  check("the GEE working alpha is never called an ICC anywhere in its own table",
        grepl("NOT an intraclass correlation", het32$note[het32$metric == "working_correlation_alpha"]))
  dt32 <- draft_text(r32$dir, "ge")
  check("the GEE draft states the population-averaged estimand and refuses ICC/MOR in words",
        grepl("population-averaged \\(marginal\\) odds ratios", dt32) &&
          grepl("ICC and median odds ratio are not parameters of this marginal model", dt32))
  check("the GEE draft names a robust joint Wald interaction test and denies it is an LRT",
        grepl("robust joint Wald test", dt32) && grepl("not a likelihood ratio test", dt32))
  check("the GEE draft never claims a named finite-sample correction it did not implement",
        grepl("no named finite-sample correction was implemented", dt32) &&
          !grepl("Mancl-DeRouen correction was applied", dt32))
  check("the GEE Methods claims geepack and never lme4",
        grepl("geepack", dt32) && !grepl("using lme4", dt32))
  qc32 <- read_csv2(r32$dir, file.path("qc", "ge_qc.csv"))
  check("AW-28 fires and blocks at K=20 for a standard-sandwich GEE",
        isTRUE(qc32$triggered[qc32$id == "AW-28"]) && isTRUE(qc32$blocking[qc32$id == "AW-28"]))
  check("AW-29 (GLMM heterogeneity precision) does NOT fire on a GEE run",
        isFALSE(qc32$triggered[qc32$id == "AW-29"]) && grepl("GEE route", qc32$message[qc32$id == "AW-29"]))
  check("AW-35 does not fire: geese converged with finite robust covariance",
        isFALSE(qc32$triggered[qc32$id == "AW-35"]) && grepl("error code 0", qc32$message[qc32$id == "AW-35"]))
  check("AW-36 does not fire and its pass row refuses to call alpha an ICC",
        isFALSE(qc32$triggered[qc32$id == "AW-36"]) &&
          grepl("not an ICC", qc32$message[qc32$id == "AW-36"]))
  check("AW-39/AW-40 (random-intercept rules) do not fire on a marginal model",
        isFALSE(qc32$triggered[qc32$id == "AW-39"]) && isFALSE(qc32$triggered[qc32$id == "AW-40"]))

  # sec 10.2 assertion 5: permuting rows must not move a GEE estimate.
  set.seed(4242)
  perm <- cluster_binary[sample(seq_len(nrow(cluster_binary))), , drop = FALSE]
  perm_csv <- file.path(tmp, "cluster_binary_permuted.csv")
  utils::write.csv(perm, perm_csv, row.names = FALSE)
  r33 <- run("gee_perm", c("--data", shQuote(perm_csv), "--exposure", "exposure", "--outcome", "outcome",
                           "--model", "logistic", "--cluster", "hospital_id", "--cluster-method", "gee",
                           "--gee-se", "san.se", "--model2", "age", "--model3", "age",
                           "--model2-rationale", shQuote("age"), "--model3-rationale", shQuote("age"),
                           "--subgroups", "sex", "--quantiles", "2", "--force", "--prefix", "gp"))
  check("a row-permuted copy of the same clustered data still runs", r33$ok,
        if (!r33$ok) utils::tail(strsplit(r33$log, "\n")[[1]], 6) else "")
  if (r33$ok) {
    a <- read_csv2(r32$dir, file.path("tables", "ge_model_progression.csv"))
    b <- read_csv2(r33$dir, file.path("tables", "gp_model_progression.csv"))
    cols <- c("term", "level", "analysis_id", "estimate", "ci_low", "ci_high", "p_value")
    check("stable cluster sorting makes the GEE estimates permutation-invariant",
          isTRUE(all.equal(a[, cols], b[, cols], tolerance = 1e-8)),
          "geepack needs contiguous cluster IDs; the engine sorts on the DATA, not on row position")
  }
}

# --- 8.10 the two estimands are reported as different targets ----------------
cat("  8.9 GLMM and GEE are reported as different estimands, never ranked by P value\n")
if (r31$ok && r32$ok) {
  a <- read_csv2(r31$dir, file.path("tables", "gl_model_progression.csv"))
  b <- read_csv2(r32$dir, file.path("tables", "ge_model_progression.csv"))
  ga <- a$estimate[a$term == "exposure" & is.na(a$level) & a$analysis_id == "model3"][1]
  gb <- b$estimate[b$term == "exposure" & is.na(b$level) & b$analysis_id == "model3"][1]
  check("the conditional and marginal odds ratios differ, and each carries its own estimand label",
        is.finite(ga) && is.finite(gb) && !identical(a$estimand[1], b$estimand[1]),
        sprintf("conditional OR %.4f vs marginal OR %.4f", ga, gb))
}

# --- 8.11 cluster flag-compatibility matrix and named guardrails -------------
cat("  8.10 cluster flag-compatibility matrix and named preflight guardrails\n")
r34 <- run("cluster_no_method", c("--data", shQuote(cluster_csv), "--exposure", "exposure",
                                  "--outcome", "outcome", "--model", "logistic",
                                  "--cluster", "hospital_id", "--model3", "age", "--prefix", "cn"))
check("--cluster without --cluster-method is rejected",
      !r34$ok && grepl("MS_INVALID_PARAMETER", r34$log) && grepl("glmm\\|gee", r34$log))
r35 <- run("method_no_cluster", c("--data", shQuote(cluster_csv), "--exposure", "exposure",
                                  "--outcome", "outcome", "--model", "logistic",
                                  "--cluster-method", "glmm", "--model3", "age", "--prefix", "mn"))
check("--cluster-method without --cluster is rejected",
      !r35$ok && grepl("MS_INVALID_PARAMETER", r35$log))
r36 <- run("cluster_survey", c("--data", shQuote(cluster_csv), "--exposure", "exposure",
                               "--outcome", "outcome", "--model", "logistic", "--cluster", "hospital_id",
                               "--cluster-method", "gee", "--weights", "age", "--svy-strata", "sex",
                               "--svy-psu", "hospital_id", "--model3", "age", "--prefix", "cs"))
check("a complex survey design combined with --cluster is rejected before fitting",
      !r36$ok && grepl("MS_INVALID_PARAMETER", r36$log) &&
        grepl("probability weights are not silently reinterpreted", r36$log))
r37 <- run("glmmadaptive", c(CLUS_ARGS, "--cluster-method", "glmm",
                             "--glmm-engine", "GLMMadaptive", "--prefix", "ga"))
# Which of the two named hard errors fires is host-dependent, and both are
# correct: MS_MISSING_PACKAGE when GLMMadaptive is not installed (the verified
# native host), MS_INVALID_PARAMETER when it IS installed but this engine
# version does not implement that route (the medstat-r container). What must
# never happen -- on either host -- is a silent substitution to lme4.
check("--glmm-engine GLMMadaptive is a named hard error that points at lme4, never a silent substitution",
      !r37$ok && grepl("MS_MISSING_PACKAGE|MS_INVALID_PARAMETER", r37$log) &&
        grepl("--glmm-engine lme4", r37$log) && grepl("never silently substituted", r37$log),
      utils::tail(strsplit(r37$log, "
")[[1]], 2))
r38 <- run("cluster_cox", c("--data", shQuote(cluster_csv), "--exposure", "exposure",
                            "--outcome", "outcome", "--model", "linear", "--cluster", "hospital_id",
                            "--cluster-method", "gee", "--model3", "age", "--prefix", "cx"))
check("--cluster with a non-logistic model is rejected",
      !r38$ok && grepl("MS_INVALID_PARAMETER", r38$log) && grepl("--model logistic", r38$log))
one_cluster <- cluster_binary; one_cluster$hospital_id <- "h01"
oc_csv <- file.path(tmp, "cluster_one.csv"); utils::write.csv(one_cluster, oc_csv, row.names = FALSE)
r39 <- run("one_cluster", c("--data", shQuote(oc_csv), "--exposure", "exposure", "--outcome", "outcome",
                            "--model", "logistic", "--cluster", "hospital_id", "--cluster-method", "glmm",
                            "--model3", "age", "--prefix", "o1"))
check("a single nonempty cluster is a hard error (2 clusters is a mathematical minimum)",
      !r39$ok && grepl("MS_INVALID_PARAMETER", r39$log) && grepl("at least 2", r39$log))
one_class <- cluster_binary; one_class$outcome <- 1L
ocl_csv <- file.path(tmp, "cluster_one_class.csv"); utils::write.csv(one_class, ocl_csv, row.names = FALSE)
r40 <- run("one_class", c("--data", shQuote(ocl_csv), "--exposure", "exposure", "--outcome", "outcome",
                          "--model", "logistic", "--cluster", "hospital_id", "--cluster-method", "gee",
                          "--model3", "age", "--prefix", "o2"))
check("a single observed outcome class is refused with the AW-32 wording quoted verbatim",
      !r40$ok && grepl("AW-32", r40$log) && grepl("only one observed class", r40$log))

# 2-9 clusters: AW-27 must fire and block, but the run must still complete.
few <- cluster_binary[cluster_binary$hospital_id %in% sprintf("h%02d", 1:6), , drop = FALSE]
few_csv <- file.path(tmp, "cluster_few.csv"); utils::write.csv(few, few_csv, row.names = FALSE)
r41 <- run("few_clusters", c("--data", shQuote(few_csv), "--exposure", "exposure", "--outcome", "outcome",
                             "--model", "logistic", "--cluster", "hospital_id", "--cluster-method", "gee",
                             "--model3", "age", "--model3-rationale", shQuote("age"), "--prefix", "fc"))
check("a 6-cluster run still completes (blocking QC withholds prose, it does not refuse to compute)", r41$ok,
      if (!r41$ok) utils::tail(strsplit(r41$log, "\n")[[1]], 6) else "")
if (r41$ok) {
  qc41 <- read_csv2(r41$dir, file.path("qc", "fc_qc.csv"))
  check("AW-27 fires and blocks with 6 clusters",
        isTRUE(qc41$triggered[qc41$id == "AW-27"]) && isTRUE(qc41$blocking[qc41$id == "AW-27"]))
  check("the draft is withheld but the machine-readable tables are still written",
        grepl("DRAFT WITHHELD", draft_text(r41$dir, "fc")) &&
          file.exists(file.path(r41$dir, "tables", "fc_cluster_diagnostics.csv")))
}

# >5% missing cluster IDs: AW-42.
miss_cl <- cluster_binary
miss_cl$hospital_id[seq(1, nrow(miss_cl), by = 8)] <- NA
mc_csv <- file.path(tmp, "cluster_missing_id.csv")
utils::write.csv(miss_cl, mc_csv, row.names = FALSE, na = "NA")
r42 <- run("missing_cluster_id", c("--data", shQuote(mc_csv), "--exposure", "exposure",
                                   "--outcome", "outcome", "--model", "logistic",
                                   "--cluster", "hospital_id", "--cluster-method", "glmm",
                                   "--model3", "age", "--model3-rationale", shQuote("age"),
                                   "--force", "--prefix", "mc"))
check("rows with a missing cluster ID are excluded and the run completes", r42$ok,
      if (!r42$ok) utils::tail(strsplit(r42$log, "\n")[[1]], 6) else "")
if (r42$ok) {
  qc42 <- read_csv2(r42$dir, file.path("qc", "mc_qc.csv"))
  check("AW-42 fires when more than 5% of otherwise eligible rows lose their cluster ID",
        isTRUE(qc42$triggered[qc42$id == "AW-42"]) &&
          grepl("cluster membership is required for all fitted rows", qc42$message[qc42$id == "AW-42"]))
  j42 <- jread(r42$dir, "mc")
  check("the excluded-for-missing-cluster count is reported separately in JSON",
        !is.null(j42) && j42$cluster_analysis$cluster_rows_removed == 15L,
        if (!is.null(j42)) sprintf("removed=%d", j42$cluster_analysis$cluster_rows_removed) else "no json")
}

# --- 8.12 cluster --spec replay ---------------------------------------------
cat("  8.11 cluster --spec replay: identical rows, method, engine, hash and estimates\n")
if (r31$ok) {
  spec_gl <- file.path(r31$dir, "provenance", "gl_spec_used.yaml")
  replay_gl <- file.path(tmp, "glmm_replay")
  res_gl <- suppressWarnings(system2("Rscript",
    c(shQuote(runner), "--spec", shQuote(spec_gl), "--outdir", shQuote(replay_gl),
      "--prefix", "glr", "--subgroups", "sex", "--quantiles", "2", "--force"),
    stdout = TRUE, stderr = TRUE))
  ok_gl <- is.null(attr(res_gl, "status")) || attr(res_gl, "status") == 0
  check("provenance/*_spec_used.yaml from a GLMM run replays through --spec",
        ok_gl, paste(utils::tail(res_gl, 6), collapse = " | "))
  if (ok_gl) {
    a <- read_csv2(r31$dir, file.path("tables", "gl_model_progression.csv"))
    b <- read_csv2(replay_gl, file.path("tables", "glr_model_progression.csv"))
    cols <- c("term", "level", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high",
              "p_value", "n_unweighted", "model_spec_hash", "cluster_variable", "cluster_method",
              "engine", "estimand", "n_clusters")
    check("the replayed GLMM progression table is identical, including the model_spec_hash and route",
          isTRUE(all.equal(a[, cols], b[, cols])))
    ha <- read_csv2(r31$dir, file.path("tables", "gl_cluster_heterogeneity.csv"))
    hb <- read_csv2(replay_gl, file.path("tables", "glr_cluster_heterogeneity.csv"))
    check("the replayed ICC/MOR table is identical", isTRUE(all.equal(ha, hb)))
  }
}

# --- 8.13 legacy behaviour is untouched by the extension code ---------------
cat("  8.12 a Poisson run WITHOUT --offset keeps the legacy ordinary-Poisson contract\n")
r43 <- run("legacy_poisson", c("--data", shQuote(rate_csv), "--exposure", "exposure",
                               "--outcome", "event_count", "--model", "poisson",
                               "--model3", "age", "--model3-rationale", shQuote("age"),
                               "--prefix", "lp"))
check("ordinary Poisson (no --offset) still runs", r43$ok,
      if (!r43$ok) utils::tail(strsplit(r43$log, "\n")[[1]], 6) else "")
if (r43$ok) {
  et43 <- read_csv2(r43$dir, file.path("tables", "lp_model_progression.csv"))
  check("a no-offset Poisson run keeps effect_type RR and gains no extension columns",
        all(et43$effect_type == "RR") &&
          !any(c("offset_variable", "selected_count_family", "cluster_method") %in% names(et43)),
        paste(setdiff(names(et43), c("term", "level", "analysis_id")), collapse = ",")[1])
  f43 <- files_in(r43$dir)
  check("a no-offset Poisson run writes none of the new rate artefacts",
        !any(grepl("crude_incidence_density|count_model_diagnostics|cluster_", f43)))
  qc43 <- read_csv2(r43$dir, file.path("qc", "lp_qc.csv"))
  check("a legacy run's QC report keeps exactly the 17 legacy rules and its original 5 columns",
        nrow(qc43) == 17 && identical(names(qc43), c("id", "severity", "triggered", "blocking", "message")),
        sprintf("%d rules / cols: %s", nrow(qc43), paste(names(qc43), collapse = ",")))
  qcmd43 <- qc_text(r43$dir, "lp")
  check("a legacy QC report still calls itself AW-01 .. AW-17", grepl("AW-01 .. AW-17", qcmd43, fixed = TRUE))
}

# --- 8.14 acceptance-gate 2026-08-23 regressions ----------------------------
# One assertion per defect in acceptance/reports/assoc-workflow-gate-2026-08-23.md
# (blockers 1-4, majors 5-6), each written against the READER-FACING artefact the
# gate actually read -- the rendered .md table or the draft -- not against an
# internal object, because every one of these was a rendering/plumbing fault that
# an object-level check would have walked straight past.
cat("  8.13 acceptance-gate 2026-08-23 regressions (survey+offset, family label, display names, Methods prose)\n")

# Same literal rate fixture, plus a deterministic survey declaration: 4 strata of
# 6 rows, 2 PSUs of 3 rows inside each. Nothing is sampled.
gate_rate <- rate_overdispersed
gate_rate$w <- rep(c(1.5, 2, 2.5, 3, 2.25, 1.75), 4)
gate_rate$strat <- rep(1:4, each = 6)
gate_rate$psu <- rep(rep(1:2, each = 3), 4)
gate_csv <- file.path(tmp, "rate_survey.csv")
utils::write.csv(gate_rate, gate_csv, row.names = FALSE)

r44 <- run("gate_survey_rate", c(
  "--data", shQuote(gate_csv), "--exposure", "exposure", "--outcome", "event_count",
  "--model", "poisson", "--offset", "device_days", "--count-family", "auto",
  "--rate-unit", "1000", "--offset-unit-label", "device-days",
  "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
  "--model2", "age", "--model3", "age",
  "--model2-rationale", shQuote("age"), "--model3-rationale", shQuote("age"),
  "--quantiles", "3", "--sensitivity", "trim_1_99,unweighted",
  "--labels", shQuote("device_days=Device exposure;event_count=Device events;exposure=Exposure score"),
  "--force", "--prefix", "gs"))
check("a complex survey design + --offset + --sensitivity unweighted completes", r44$ok,
      if (!r44$ok) utils::tail(strsplit(r44$log, "\n")[[1]], 8) else "")
if (r44$ok) {
  # GATE BLOCKER 1: the survey `unweighted` row used to be the ONE fit in the
  # module that never saw the offset, so it printed a bare count log-linear
  # coefficient in the IRR column. It must now equal an unweighted glm of the
  # same Model 3 WITH the offset, refitted here independently of the engine.
  s44 <- read_csv2(r44$dir, file.path("tables", "gs_sensitivity_summary.csv"))
  uw <- s44[s44$scenario == "unweighted", , drop = FALSE]
  .gf <- stats::glm(event_count ~ exposure + age + offset(log(device_days)),
                    data = gate_rate, family = stats::quasipoisson(link = "log"))
  .gb <- stats::coef(.gf)[["exposure"]]
  .gse <- sqrt(diag(stats::vcov(.gf)))[["exposure"]]
  # A5: an unweighted quasi-Poisson fit is reported on the t reference with
  # n - p residual df (summary.glm / confint of a quasi family), not the Wald z.
  .gz <- stats::qt(1 - 0.05 / 2, df = .gf$df.residual)
  .want <- c(exp(.gb), exp(.gb - .gz * .gse), exp(.gb + .gz * .gse), 2 * stats::pt(-abs(.gb / .gse), df = .gf$df.residual))
  .got <- c(uw$estimate[1], uw$ci_low[1], uw$ci_high[1], uw$p_value[1])
  check("the survey unweighted sensitivity row equals an independently fitted WITH-offset glm (3 dp)",
        nrow(uw) == 1 && all(round(.got, 3) == round(.want, 3)),
        sprintf("engine %s vs hand-fitted %s",
                paste(round(.got, 4), collapse = "/"), paste(round(.want, 4), collapse = "/")))
  .no_off <- exp(stats::coef(stats::glm(event_count ~ exposure + age, data = gate_rate,
                                        family = stats::quasipoisson(link = "log")))[["exposure"]])
  check("that row is NOT the offset-less refit that used to be printed there",
        nrow(uw) == 1 && abs(uw$estimate[1] - .no_off) > 5e-4,
        sprintf("row %.6f vs offset-less %.6f", uw$estimate[1], .no_off))

  # GATE BLOCKER 2: the family label follows the FAMILY, not the survey mode.
  cm44 <- read_csv2(r44$dir, file.path("tables", "gs_count_model_diagnostics.csv"))
  cmmd44 <- readLines(file.path(r44$dir, "tables", "gs_count_model_diagnostics.md"),
                      warn = FALSE, encoding = "UTF-8")
  cmrows <- cmmd44[grepl("^\\| ", cmmd44) & !grepl("^\\| ---", cmmd44)]
  cmnames <- trimws(vapply(strsplit(cmrows[-1], "|", fixed = TRUE), function(z) z[2], character(1)))
  check("Table 5 in a survey rate run names the Poisson diagnostic row 'Poisson', not 'design-based quasi-Poisson'",
        identical(cmnames, c("Poisson", "design-based quasi-Poisson")),
        paste(cmnames, collapse = " / "))
  check("Table 5 never shows two identically named count-family rows",
        !anyDuplicated(cmnames) && identical(sort(cm44$family), c("poisson", "quasipoisson")))
  check("the AIC-carrying row is the one labelled Poisson, and the design-based row carries none",
        grepl("^\\| Poisson \\|", cmrows[2]) && !grepl("not applicable \\| not applicable", cmrows[2]) &&
          grepl("not applicable", cmrows[3], fixed = TRUE))
  check("*_sensitivity_summary.md carries no duplicated count_family scenario",
        !anyDuplicated(s44$scenario[grepl("^count_family: ", s44$scenario)]),
        paste(s44$scenario[grepl("^count_family: ", s44$scenario)], collapse = " / "))

  # GATE BLOCKER 3: no raw database column name on a reader-facing surface.
  gate_md <- c(list.files(file.path(r44$dir, "draft"), pattern = "\\.md$", full.names = TRUE),
               list.files(file.path(r44$dir, "tables"), pattern = "\\.md$", full.names = TRUE))
  gate_md_txt <- paste(unlist(lapply(gate_md, readLines, warn = FALSE, encoding = "UTF-8")), collapse = " ")
  check("the raw offset column name never appears in draft/*.md or tables/*.md",
        !grepl("log(device_days)", gate_md_txt, fixed = TRUE) &&
          !grepl("device_days", gate_md_txt, fixed = TRUE))
  check("the offset is shown by its --labels display name instead",
        grepl("log(Device exposure)", gate_md_txt, fixed = TRUE))

  # GATE BLOCKER 4: Methods prose, not pasted machine reason strings.
  gd44 <- draft_text(r44$dir, "gs")
  check("the Methods paragraph no longer pastes the count-family selected_reason fragments",
        !grepl("canonical Poisson mean model (dispersion basis", gd44, fixed = TRUE) &&
          !grepl("quasi-Poisson candidate: same Poisson mean model", gd44, fixed = TRUE))
  check("the count-family sensitivities get one written Methods sentence instead",
        grepl("additionally retained as sensitivity estimates alongside the primary family", gd44, fixed = TRUE))

  # GATE MAJOR 5: the extension's own columns get display headers in the .md,
  # while the .csv keeps the machine names it is read by.
  qd44 <- read_csv2(r44$dir, file.path("tables", "gs_quantile_detail.csv"))
  qdmd44 <- readLines(file.path(r44$dir, "tables", "gs_quantile_detail.md"),
                      warn = FALSE, encoding = "UTF-8")
  qdhdr44 <- qdmd44[grepl("^\\| (quartile|Quantile)", qdmd44)][1]
  check("the rendered quantile-detail table gives the rate columns display headers",
        grepl("| Events |", qdhdr44, fixed = TRUE) &&
          grepl("Device exposure, device-days", qdhdr44, fixed = TRUE) &&
          grepl("Incidence density per 1000 device-days", qdhdr44, fixed = TRUE) &&
          !grepl("exposure_time", qdhdr44, fixed = TRUE) &&
          !grepl("incidence_density", qdhdr44, fixed = TRUE), qdhdr44)
  check("the quantile-detail CSV keeps its machine column names",
        all(c("exposure_time", "incidence_density", "rate_unit", "offset_unit_label") %in% names(qd44)))

  # GATE MAJOR 6: per-row dispersion vs the routing value.
  cmfoot44 <- paste(cmmd44, collapse = " ")
  check("the Table 5 footnote separates each row's own dispersion from the routing value",
        grepl("each model's own Pearson dispersion", cmfoot44, fixed = TRUE) &&
          grepl("the family-selection rule compared the canonical Poisson mean model's dispersion",
                cmfoot44, fixed = TRUE))
}

# The same major-5 contract on the clustered branch's own added columns.
if (exists("r31") && isTRUE(r31$ok)) {
  qdmd31 <- readLines(file.path(r31$dir, "tables", "gl_quantile_detail.md"),
                      warn = FALSE, encoding = "UTF-8")
  qdhdr31 <- qdmd31[grepl("^\\| (quartile|Quantile)", qdmd31)][1]
  qd31 <- read_csv2(r31$dir, file.path("tables", "gl_quantile_detail.csv"))
  check("the rendered quantile-detail table gives the cluster columns display headers",
        grepl("| Events |", qdhdr31, fixed = TRUE) && grepl("| Non-events |", qdhdr31, fixed = TRUE) &&
          grepl("Clusters represented (", qdhdr31, fixed = TRUE) &&
          !grepl("n_clusters_represented", qdhdr31, fixed = TRUE) &&
          !grepl("non_events", qdhdr31, fixed = TRUE), qdhdr31)
  check("the clustered quantile-detail CSV keeps its machine column names",
        all(c("n_clusters_represented", "events", "non_events") %in% names(qd31)))
}

# --------------------------------------------- 9. default-path diagnostics ----
cat("9. AW-44..AW-46 default-path diagnostics and explicit QC handoff\n")
source(file.path(here, "..", "scripts", "assoc_qc.R"))
epv <- list(ratio = 5, count = 10, n_params = 2, limiting = "events",
            ratio_quantile = NA_real_)
sep <- list(ok = TRUE, big = TRUE, big_terms = "exposure", maxb = 11,
            bad_se = FALSE, bad_se_terms = character(), extreme_fit = FALSE,
            quantile_levels_bad = character())
ph <- list(assessed = TRUE, global_p = 0.01, violating = "exposure",
           terms = data.frame(term = "exposure", p = 0.01))
dg <- list(outcome_type = "cox", survey = FALSE, exposure = "exposure",
           epv = epv, separation = sep, ph = ph, errors = list())
q9 <- run_qc_ext(list(mode = "default", diagnostics = dg))
check("AW-44/45/46 trigger on low EPV, large coefficient, and PH departure",
      identical(q9$id, c("AW-44", "AW-45", "AW-46")) && all(q9$triggered) && !any(q9$blocking))
dg$epv$ratio <- 20
dg$separation$big <- FALSE; dg$separation$maxb <- 1
dg$ph$global_p <- 0.5; dg$ph$violating <- character()
q9pass <- run_qc_ext(list(mode = "default", diagnostics = dg))
check("AW-44/45/46 do not trigger on clean diagnostics",
      identical(q9pass$id, c("AW-44", "AW-45", "AW-46")) && !any(q9pass$triggered))
dg$survey <- TRUE; dg$ph <- list(assessed = FALSE, reason = "survey")
q9survey <- run_qc_ext(list(mode = "default", diagnostics = dg))
check("survey Cox marks AW-46 not assessed, without blocking",
      isTRUE(q9survey$triggered[q9survey$id == "AW-46"]) &&
        !isTRUE(q9survey$blocking[q9survey$id == "AW-46"]) &&
        grepl("not assessed", q9survey$message[q9survey$id == "AW-46"], fixed = TRUE))
check("NULL extension context has no stale default diagnostics", is.null(run_qc_ext(NULL)))
if (r1$ok) {
  q9run <- read_csv2(r1$dir, file.path("qc", "run1_qc.csv"))
  check("default survey Cox run includes AW-44/45/46",
        all(c("AW-44", "AW-45", "AW-46") %in% q9run$id))
}
if (r2$ok) {
  q9logit <- read_csv2(r2$dir, file.path("qc", "assoc_qc.csv"))
  check("default logistic run includes AW-44/45 but not AW-46",
        all(c("AW-44", "AW-45") %in% q9logit$id) && !"AW-46" %in% q9logit$id)
}

# ====== 15. Audit regressions: A4 / A5 / A11 (joint df, t reference, survey IRR df) ====
cat("
15. Audit A4 (numeric-coded subgroup joint test), A5 (t on n-p df for linear fits), A11 (survey IRR df)
")

# --- A4: a numeric-coded 3-level subgroup is tested as a 3-level factor -------
d15 <- utils::read.csv(csv, stringsAsFactors = FALSE)   # `d` is reassigned by earlier sections
d15$reg3 <- match(d15$region, c("North", "South", "West"))   # numeric codes 1/2/3
csv15 <- file.path(tmp, "smoke_reg3.csv")
utils::write.csv(d15, csv15, row.names = FALSE)
r15a <- run("a4_plain", c("--data", shQuote(csv15), "--exposure", "bmi", "--outcome", "dead5",
                          "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                          "--subgroups", "reg3", "--force", "--prefix", "a4"))
check("A4: a numeric-coded subgroup run completes", r15a$ok,
      if (!r15a$ok) utils::tail(strsplit(r15a$log, "\n")[[1]], 6) else "")
if (r15a$ok) {
  it15 <- read_csv2(r15a$dir, file.path("tables", "a4_interaction_tests.csv"))
  f1 <- stats::glm(dead5 ~ bmi * factor(reg3) + age + sex, data = d15, family = stats::binomial())
  f0 <- stats::glm(dead5 ~ bmi + factor(reg3) + age + sex, data = d15, family = stats::binomial())
  an15 <- stats::anova(f0, f1, test = "LRT")
  p_joint <- an15[["Pr(>Chi)"]][2]
  f1n <- stats::glm(dead5 ~ bmi * reg3 + age + sex, data = d15, family = stats::binomial())
  f0n <- stats::glm(dead5 ~ bmi + reg3 + age + sex, data = d15, family = stats::binomial())
  p_prod <- stats::anova(f0n, f1n, test = "LRT")[["Pr(>Chi)"]][2]
  check("A4: the interaction table records df = nlevels - 1 = 2 for a 3-level numeric-coded subgroup",
        nrow(it15) == 1 && isTRUE(it15$df[1] == 2), paste("df =", paste(it15$df, collapse = ",")))
  check("A4: P for interaction equals the independent joint 2-df LRT (not the 1-df product term)",
        nrow(it15) == 1 && abs(it15$p_interaction[1] - p_joint) < 1e-6,
        sprintf("engine %.6g, joint LRT %.6g, 1-df product term %.6g", it15$p_interaction[1], p_joint, p_prod))
  sd15 <- read_csv2(r15a$dir, file.path("tables", "a4_subgroup_detail.csv"))
  check("A4: the forest still stratifies by all three levels with the factor-coerced subgroup",
        sum(sd15$group %in% "reg3" & !is.na(sd15$estimate)) == 3 &&
          file.exists(file.path(r15a$dir, "figures", "a4_subgroup_forest.png")),
        paste(sd15$term[sd15$group %in% "reg3"], collapse = "/"))
}
r15b <- run("a4_survey", c("--data", shQuote(csv15), "--exposure", "bmi", "--outcome", "dead5",
                           "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                           "--subgroups", "reg3", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                           "--force", "--prefix", "a4s"))
check("A4: the survey-design run with a numeric-coded subgroup completes", r15b$ok,
      if (!r15b$ok) utils::tail(strsplit(r15b$log, "\n")[[1]], 6) else "")
if (r15b$ok) {
  its15 <- read_csv2(r15b$dir, file.path("tables", "a4s_interaction_tests.csv"))
  check("A4: the design-based (regTermTest) interaction also records df = 2",
        nrow(its15) == 1 && isTRUE(its15$df[1] == 2), paste("df =", paste(its15$df, collapse = ",")))
}

# --- A5: unweighted linear model uses t on n - p df ---------------------------
d40 <- d15[1:40, c("bmi", "age", "sex", "futime")]
csv40 <- file.path(tmp, "smoke_n40.csv")
utils::write.csv(d40, csv40, row.names = FALSE)
r16 <- run("a5_lin", c("--data", shQuote(csv40), "--exposure", "bmi", "--outcome", "futime",
                       "--model", "linear", "--model3", "age,sex", "--model3-rationale", shQuote("full"),
                       "--quantiles", "4", "--force", "--prefix", "a5"))
check("A5: an unweighted linear run completes", r16$ok, if (!r16$ok) utils::tail(strsplit(r16$log, "\n")[[1]], 6) else "")
if (r16$ok) {
  mp16 <- read_csv2(r16$dir, file.path("tables", "a5_model_progression.csv"))
  m3 <- mp16[mp16$analysis_id == "model3" & mp16$term == "bmi" & is.na(mp16$level), ][1, ]
  d40r <- utils::read.csv(csv40, stringsAsFactors = FALSE)
  lm16 <- stats::lm(futime ~ bmi + age + sex, data = d40r)
  ci16 <- stats::confint(lm16)["bmi", ]
  p16 <- summary(lm16)$coefficients["bmi", 4]
  z_lo <- stats::coef(lm16)[["bmi"]] - stats::qnorm(0.975) * summary(lm16)$coefficients["bmi", 2]
  check("A5: Model 3 linear CI equals confint(lm) (t on n - p df), not the Wald z interval",
        abs(m3$ci_low - ci16[[1]]) < 1e-4 && abs(m3$ci_high - ci16[[2]]) < 1e-4,
        sprintf("engine %.4f-%.4f; lm %.4f-%.4f; z lower would be %.4f", m3$ci_low, m3$ci_high, ci16[[1]], ci16[[2]], z_lo))
  check("A5: Model 3 linear P equals summary(lm) (t on n - p df), not pnorm",
        abs(m3$p_value - p16) < 1e-5, sprintf("engine %.5f vs lm %.5f", m3$p_value, p16))
}

# --- A11: survey rate-mode IRR row uses the same design-df t as Model 3 ----------
if (exists("r44") && r44$ok) {
  cm11 <- read_csv2(r44$dir, file.path("tables", "gs_count_model_diagnostics.csv"))
  mp11 <- read_csv2(r44$dir, file.path("tables", "gs_model_progression.csv"))
  m311 <- mp11[mp11$analysis_id == "model3" & mp11$term == "exposure" & is.na(mp11$level), ][1, ]
  q11 <- cm11[cm11$family == "quasipoisson", ][1, ]
  check("A11: the survey count-model IRR row's CI and P equal the Model 3 row's (same design-df t)",
        nrow(q11) == 1 && abs(q11$ci_low - m311$ci_low) < 1e-5 && abs(q11$ci_high - m311$ci_high) < 1e-5 &&
          abs(q11$p_value - m311$p_value) < 1e-5,
        sprintf("count row %.5f-%.5f P %.5f; Model 3 %.5f-%.5f P %.5f",
                q11$ci_low, q11$ci_high, q11$p_value, m311$ci_low, m311$ci_high, m311$p_value))
}

# ====== 16. WP-N10: delayed entry (--entry-time) and NI / equivalence framing ======
cat("\n16. WP-N10: --entry-time (left truncation) and --ni-margin / --equivalence-margin\n")

# ---- age-scale cohort with genuine left truncation -------------------------------
mk_entry_cohort <- function(n = 3500, seed = 20261004) {
  set.seed(seed)
  x <- stats::rnorm(n); sex <- stats::rbinom(n, 1, 0.5); bp <- stats::rnorm(n)
  entry <- stats::runif(n, 40, 70)
  lp <- 0.4 * x + 0.3 * sex + 0.1 * bp
  u <- stats::runif(n)
  a <- 0.0004 * exp(lp)
  tt <- log(1 - log(u) * 0.1 / a) / 0.1             # Gompertz event age
  d <- data.frame(x = x, sex = sex, bp = bp, entry = entry, tt = tt)
  d <- d[d$tt > d$entry, ]                          # only those alive at entry are ever seen
  d$exit <- pmin(d$tt, 90, d$entry + stats::runif(nrow(d), 3, 25))
  d$ev <- as.integer(d$tt <= d$exit)
  d$tt <- NULL
  d$region <- sample(c("A", "B", "C"), nrow(d), replace = TRUE)
  d$w <- stats::runif(nrow(d), 0.5, 3)
  d$strat <- sample(1:20, nrow(d), replace = TRUE)
  d$psu <- sample(1:2, nrow(d), replace = TRUE)
  d
}
de <- mk_entry_cohort()
csv_e <- file.path(tmp, "n10_entry.csv"); utils::write.csv(de, csv_e, row.names = FALSE)
cat(sprintf("  entry cohort: n = %d, events = %d\n", nrow(de), sum(de$ev)))
n10_base <- c("--data", shQuote(csv_e), "--exposure", "x", "--outcome", "ev", "--time", "exit", "--model", "cox",
              "--model2", "sex", "--model3", "sex,bp", "--model2-rationale", shQuote("demographics"),
              "--model3-rationale", shQuote("full"), "--subgroups", "region",
              "--sensitivity", "trim_1_99,unweighted", "--design", "cohort")
mp_x <- function(dir, pre, tier, level = NA) {
  mp <- read_csv2(dir, file.path("tables", paste0(pre, "_model_progression.csv")))
  if (is.na(level)) mp[mp$analysis_id == tier & mp$term == "x" & is.na(mp$level), ][1, ]
  else mp[mp$analysis_id == tier & mp$term == "x" & !is.na(mp$level) & mp$level == level, ][1, ]
}

# ---- 16.1 plain (unweighted) Cox with delayed entry -------------------------------
rE1 <- run("n10_entry", c(n10_base, "--entry-time", "entry", "--time-scale-label", "age", "--time-unit", "years",
                          "--prefix", "e1"))
check("N10.1: --entry-time run completes", rE1$ok, if (!rE1$ok) utils::tail(strsplit(rE1$log, "\n")[[1]], 5) else "")
rE0 <- run("n10_noentry", c(n10_base, "--prefix", "e0"))
check("N10.1: the same run without --entry-time completes", rE0$ok, if (!rE0$ok) utils::tail(strsplit(rE0$log, "\n")[[1]], 5) else "")
if (rE1$ok && rE0$ok) {
  f3 <- coxph(Surv(entry, exit, ev) ~ x + sex + bp, data = de)
  f1 <- coxph(Surv(entry, exit, ev) ~ x, data = de)
  g3 <- coxph(Surv(exit, ev) ~ x + sex + bp, data = de)
  ci3 <- exp(stats::confint.default(f3)["x", ])
  m3 <- mp_x(rE1$dir, "e1", "model3")
  m1 <- mp_x(rE1$dir, "e1", "model1")
  check("N10.1: Model 3 HR equals coxph(Surv(entry, exit, ev) ~ x + sex + bp) run directly",
        abs(m3$estimate - exp(coef(f3)[["x"]])) < 1e-6,
        sprintf("engine %.6f; direct %.6f", m3$estimate, exp(coef(f3)[["x"]])))
  check("N10.1: Model 3 CI equals the direct counting-process Wald interval",
        abs(m3$ci_low - ci3[[1]]) < 1e-6 && abs(m3$ci_high - ci3[[2]]) < 1e-6)
  check("N10.1: Model 1 (crude) HR also carries the entry time",
        abs(m1$estimate - exp(coef(f1)[["x"]])) < 1e-6,
        sprintf("engine %.6f; direct %.6f", m1$estimate, exp(coef(f1)[["x"]])))
  m3_0 <- mp_x(rE0$dir, "e0", "model3")
  check("N10.1: the no-entry run reproduces coxph(Surv(exit, ev) ~ ...) (legacy path unchanged)",
        abs(m3_0$estimate - exp(coef(g3)[["x"]])) < 1e-6)
  check("N10.1: the delayed-entry HR differs from the no-entry fit",
        abs(log(m3$estimate) - log(m3_0$estimate)) > 1e-3,
        sprintf("entry %.4f vs no-entry %.4f", m3$estimate, m3_0$estimate))

  # quartiles and the trend row (cut-points: stats::quantile type 7 on the analysis set)
  qs <- stats::quantile(de$x, 0:4 / 4)
  grp <- cut(de$x, c(-Inf, qs[2:4], Inf), labels = paste0("Q", 1:4), include.lowest = TRUE)
  fq <- coxph(Surv(entry, exit, ev) ~ grp + sex + bp, data = de)
  mq <- mp_x(rE1$dir, "e1", "model3", level = "Q4")
  check("N10.1: the Model 3 Q4-vs-Q1 hazard ratio carries the entry time",
        abs(mq$estimate - exp(coef(fq)[["grpQ4"]])) < 1e-6,
        sprintf("engine %.6f; direct %.6f", mq$estimate, exp(coef(fq)[["grpQ4"]])))
  score <- stats::ave(de$x, grp, FUN = stats::median)
  ft <- coxph(Surv(entry, exit, ev) ~ score + sex + bp, data = de)
  tr <- read_csv2(rE1$dir, file.path("tables", "e1_trend_test.csv"))
  check("N10.1: P for trend (group-median score) carries the entry time",
        abs(tr$trend_p[tr$analysis_id == "model3"] - summary(ft)$coefficients["score", 5]) < 1e-8)

  # subgroup stratum and the joint interaction test
  sA <- coxph(Surv(entry, exit, ev) ~ x + sex + bp, data = de[de$region == "A", ])
  sd <- read_csv2(rE1$dir, file.path("tables", "e1_subgroup_detail.csv"))
  rowA <- sd[!is.na(sd$group) & sd$group == "region" & sd$term == "A", ][1, ]
  check("N10.1: the subgroup stratum HR (region A) carries the entry time",
        abs(rowA$estimate - exp(coef(sA)[["x"]])) < 1e-6,
        sprintf("engine %.6f; direct %.6f", rowA$estimate, exp(coef(sA)[["x"]])))
  i0 <- coxph(Surv(entry, exit, ev) ~ x + region + sex + bp, data = de)
  i1 <- coxph(Surv(entry, exit, ev) ~ x * region + sex + bp, data = de)
  pint <- stats::anova(i0, i1, test = "Chisq")[2, "Pr(>|Chi|)"]
  it <- read_csv2(rE1$dir, file.path("tables", "e1_interaction_tests.csv"))
  check("N10.1: the interaction test refits both nested models with the entry time",
        abs(it$p_interaction[1] - pint) < 1e-8, sprintf("engine %.6g; direct %.6g", it$p_interaction[1], pint))

  # sensitivity refits
  bnd <- stats::quantile(de$x, c(0.01, 0.99))
  dt <- de[de$x >= bnd[[1]] & de$x <= bnd[[2]], ]
  ft2 <- coxph(Surv(entry, exit, ev) ~ x + sex + bp, data = dt)
  sens <- read_csv2(rE1$dir, file.path("tables", "e1_sensitivity_summary.csv"))
  check("N10.1: the trim_1_99 sensitivity refit carries the entry time",
        abs(sens$estimate[sens$scenario == "trim_1_99"] - exp(coef(ft2)[["x"]])) < 1e-6,
        sprintf("engine %.6f; direct %.6f", sens$estimate[sens$scenario == "trim_1_99"], exp(coef(ft2)[["x"]])))

  # Methods wording, QC row, json, replay spec
  gd <- draft_text(rE1$dir, "e1")
  check("N10.1: Methods says follow-up was left-truncated (delayed entry)",
        grepl("left-truncated at entry (delayed entry)", gd, fixed = TRUE))
  check("N10.1: Methods names the time scale and unit given by --time-scale-label / --time-unit",
        grepl("with age as the time scale (time measured in years)", gd, fixed = TRUE))
  check("N10.1: Methods states the counting-process form", grepl("Surv(entry, exit, event)", gd, fixed = TRUE))
  g0 <- draft_text(rE0$dir, "e0")
  check("N10.1: the no-entry draft contains no delayed-entry sentence", !grepl("left-truncated", g0, fixed = TRUE))
  qc1 <- read_csv2(rE1$dir, file.path("qc", "e1_qc.csv"))
  t1 <- min(de$exit[de$ev == 1]); nrisk <- sum(de$entry < t1 & de$exit >= t1)
  a47 <- qc1[qc1$id == "AW-47", ]
  check("AW-47 row present, with the number at risk at the first event time as its metric",
        nrow(a47) == 1 && isTRUE(a47$metric == nrisk), sprintf("metric %s; direct %d", paste(a47$metric, collapse = ","), nrisk))
  check("AW-47 not triggered when >= 10 are at risk at the first event time",
        nrisk >= 10 && nrow(a47) == 1 && !a47$triggered)
  check("AW-46 (Schoenfeld) still runs on the counting-process fit",
        any(qc1$id == "AW-46" & grepl("global scaled-Schoenfeld P", qc1$message, fixed = TRUE)))
  q0 <- read_csv2(rE0$dir, file.path("qc", "e0_qc.csv"))
  check("a run without --entry-time has no AW-47 / AW-48 row", !any(q0$id %in% c("AW-47", "AW-48")))
  check("a run without a margin writes no NI table", !any(grepl("_ni\\.", files_in(rE0$dir))))
  jj <- jread(rE1$dir, "e1")
  if (!is.null(jj)) check("results.json records the delayed-entry block", identical(jj$delayed_entry$entry_time_variable, "entry"))
  sp <- paste(readLines(file.path(rE1$dir, "provenance", "e1_spec_used.yaml"), warn = FALSE), collapse = "\n")
  check("the replay spec records entry_time / time_scale_label / time_unit",
        grepl("entry_time: 'entry'", sp, fixed = TRUE) && grepl("time_scale_label: 'age'", sp, fixed = TRUE) &&
          grepl("time_unit: 'years'", sp, fixed = TRUE))
}

# ---- 16.2 survey route (svycoxph carries the counting-process Surv) --------------
rE2 <- run("n10_entry_svy", c("--data", shQuote(csv_e), "--exposure", "x", "--outcome", "ev", "--time", "exit", "--model", "cox",
                              "--entry-time", "entry", "--model3", "sex,bp", "--model3-rationale", shQuote("full"),
                              "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                              "--sensitivity", "unweighted", "--design", "cohort", "--prefix", "e2",
                              "--ni-margin", "1.5", "--ni-direction", "higher-is-worse",
                              "--margin-rationale", shQuote("fixture margin")))
check("N10.1: survey-weighted --entry-time run completes", rE2$ok, if (!rE2$ok) utils::tail(strsplit(rE2$log, "\n")[[1]], 5) else "")
if (rE2$ok) {
  des <- survey::svydesign(ids = ~psu, strata = ~strat, weights = ~w, data = de, nest = TRUE)
  fs <- survey::svycoxph(Surv(entry, exit, ev) ~ x + sex + bp, design = des)
  m3s <- mp_x(rE2$dir, "e2", "model3")
  check("N10.1: svycoxph Model 3 HR equals the direct counting-process svycoxph fit",
        abs(m3s$estimate - exp(coef(fs)[["x"]])) < 1e-5,
        sprintf("engine %.6f; direct %.6f", m3s$estimate, exp(coef(fs)[["x"]])))
  sens2 <- read_csv2(rE2$dir, file.path("tables", "e2_sensitivity_summary.csv"))
  fu <- coxph(Surv(entry, exit, ev) ~ x + sex + bp, data = de)
  check("N10.1: the unweighted sensitivity refit under a survey design carries the entry time",
        abs(sens2$estimate[sens2$scenario == "unweighted"] - exp(coef(fu)[["x"]])) < 1e-6)
  # NI under a design: t reference with the design degrees of freedom
  nis <- read_csv2(rE2$dir, file.path("tables", "e2_ni.csv"))
  b_s <- coef(fs)[["x"]]; se_s <- sqrt(diag(vcov(fs)))[["x"]]; dfs <- survey::degf(des)
  check("N10.2: NI under a survey design uses the design-df t reference (one-sided P)",
        abs(nis$p_noninferiority - stats::pt((b_s - log(1.5)) / se_s, dfs)) < 1e-6 && isTRUE(nis$design_df == dfs),
        sprintf("engine %.6g; direct %.6g; df %s", nis$p_noninferiority, stats::pt((b_s - log(1.5)) / se_s, dfs), nis$design_df))
  check("N10.2: NI under a survey design reports the (1 - 2 alpha) = 90% interval",
        abs(nis$ci_level - 0.9) < 1e-12 &&
          abs(nis$ci_high - exp(b_s + stats::qt(0.95, dfs) * se_s)) < 1e-6)
}

# ---- 16.3 hard errors and refusals ----------------------------------------------
bad1 <- de; bad1$entry[5] <- bad1$exit[5]
csv_b1 <- file.path(tmp, "n10_bad1.csv"); utils::write.csv(bad1, csv_b1, row.names = FALSE)
bad2 <- de; bad2$entry[7] <- -1
csv_b2 <- file.path(tmp, "n10_bad2.csv"); utils::write.csv(bad2, csv_b2, row.names = FALSE)
cox_args <- function(csvp, ...) c("--data", shQuote(csvp), "--exposure", "x", "--outcome", "ev", "--time", "exit", "--model", "cox",
                                  "--model3", "sex", "--model3-rationale", shQuote("full"), "--design", "cohort", ...)
rB1 <- run("n10_bad_entry_eq", cox_args(csv_b1, "--entry-time", "entry", "--prefix", "b1"))
check("N10.1: a row with entry >= time is refused with MS_INVALID_TIME and writes nothing",
      !rB1$ok && grepl("MS_INVALID_TIME", rB1$log, fixed = TRUE) && !file.exists(file.path(rB1$dir, "draft", "b1_draft.md")) &&
        !file.exists(file.path(rB1$dir, "tables", "b1_model_progression.csv")))
rB2 <- run("n10_bad_entry_neg", cox_args(csv_b2, "--entry-time", "entry", "--prefix", "b2"))
check("N10.1: a negative entry time is refused with MS_INVALID_TIME",
      !rB2$ok && grepl("MS_INVALID_TIME", rB2$log, fixed = TRUE) && grepl("negative", rB2$log, fixed = TRUE))
rB3 <- run("n10_bad_col", cox_args(csv_e, "--entry-time", "no_such_col", "--prefix", "b3"))
check("N10.1: a missing entry column is refused with MS_MISSING_COLUMNS",
      !rB3$ok && grepl("MS_MISSING_COLUMNS", rB3$log, fixed = TRUE))
dl <- de; dl$ev2 <- dl$ev
csv_l <- file.path(tmp, "n10_logit.csv"); utils::write.csv(dl, csv_l, row.names = FALSE)
rB4 <- run("n10_entry_logistic", c("--data", shQuote(csv_l), "--exposure", "x", "--outcome", "ev2", "--model", "logistic",
                                   "--model3", "sex", "--entry-time", "entry", "--prefix", "b4"))
check("N10.1: --entry-time with a non-Cox model is refused (MS_INVALID_PARAMETER, names cox)",
      !rB4$ok && grepl("MS_INVALID_PARAMETER", rB4$log, fixed = TRUE) && grepl("cox", rB4$log, fixed = TRUE))
rB5 <- run("n10_entry_rcs", cox_args(csv_e, "--entry-time", "entry", "--with-rcs", "--prefix", "b5"))
check("N10.1: --with-rcs with --entry-time is refused with MS_NOT_IMPLEMENTED naming the rcs hand-off route",
      !rB5$ok && grepl("MS_NOT_IMPLEMENTED", rB5$log, fixed = TRUE) && grepl("rcs-analysis", rB5$log, fixed = TRUE))
rB6 <- run("n10_unit_alone", cox_args(csv_e, "--time-unit", "years", "--prefix", "b6"))
check("N10.1: --time-unit without --entry-time is refused rather than silently ignored",
      !rB6$ok && grepl("MS_INVALID_PARAMETER", rB6$log, fixed = TRUE))

# ---- 16.4 AW-47: thin risk set at the first event time ---------------------------
thin <- rbind(de[de$entry >= 58, c("x", "sex", "bp", "entry", "exit", "ev", "region")],
              data.frame(x = 0, sex = 0, bp = 0, entry = 40, exit = 45, ev = 1, region = "A"))
csv_t <- file.path(tmp, "n10_thin.csv"); utils::write.csv(thin, csv_t, row.names = FALSE)
rT <- run("n10_thin", c("--data", shQuote(csv_t), "--exposure", "x", "--outcome", "ev", "--time", "exit", "--model", "cox",
                        "--entry-time", "entry", "--model3", "sex", "--model3-rationale", shQuote("full"),
                        "--design", "cohort", "--prefix", "th"))
check("AW-47: the thin-risk-set run completes", rT$ok, if (!rT$ok) utils::tail(strsplit(rT$log, "\n")[[1]], 5) else "")
if (rT$ok) {
  qct <- read_csv2(rT$dir, file.path("qc", "th_qc.csv"))
  t1t <- min(thin$exit[thin$ev == 1]); nrt <- sum(thin$entry < t1t & thin$exit >= t1t)
  a47t <- qct[qct$id == "AW-47", ]
  check("AW-47 triggers when fewer than 10 are at risk at the first event time (warning, never blocking)",
        nrow(a47t) == 1 && a47t$triggered && !a47t$blocking && nrt < 10 && isTRUE(a47t$metric == nrt),
        sprintf("at risk %d; metric %s", nrt, paste(a47t$metric, collapse = ",")))
  check("AW-47 does not withhold the draft", grepl("## Methods", draft_text(rT$dir, "th"), fixed = TRUE))
  check("the QC report heading names AW-47", grepl("AW-47", qc_text(rT$dir, "th"), fixed = TRUE))
}

# ---- 16.5 non-inferiority and equivalence ----------------------------------------
set.seed(7)
nn <- 900
trt <- stats::rbinom(nn, 1, 0.5); agev <- stats::rnorm(nn, 60, 8)
yl <- 0.05 * trt + 0.02 * (agev - 60) + stats::rnorm(nn)
yb <- stats::rbinom(nn, 1, stats::plogis(-1 + 0.05 * trt + 0.01 * (agev - 60)))
ys <- stats::rbinom(nn, 1, stats::plogis(-1 + 0.8 * trt + 0.01 * (agev - 60)))
dn <- data.frame(trt = trt, age = agev, yl = yl, yb = yb, ys = ys)
csv_n <- file.path(tmp, "n10_ni.csv"); utils::write.csv(dn, csv_n, row.names = FALSE)
ni_args <- function(outcome, model, ...) c("--data", shQuote(csv_n), "--exposure", "trt", "--outcome", outcome, "--model", model,
                                           "--model3", "age", "--model3-rationale", shQuote("full"), "--design", "cohort", ...)
ni_row <- function(r, pre) read_csv2(r$dir, file.path("tables", paste0(pre, "_ni.csv")))[1, ]

# linear, higher-is-worse, NI holds (t reference on n - p df)
rN1 <- run("n10_lin_ni", ni_args("yl", "linear", "--ni-margin", "0.3", "--ni-direction", "higher-is-worse",
                                 "--margin-rationale", shQuote("half of the active-control effect"), "--prefix", "n1"))
check("N10.2: linear NI run completes", rN1$ok, if (!rN1$ok) utils::tail(strsplit(rN1$log, "\n")[[1]], 5) else "")
if (rN1$ok) {
  fl <- stats::lm(yl ~ trt + age, data = dn); bl <- coef(fl)[["trt"]]; sel <- summary(fl)$coefficients["trt", 2]; dfl <- fl$df.residual
  n1 <- ni_row(rN1, "n1")
  check("N10.2: NI verdict string 'non-inferiority was demonstrated' when the 90% upper limit is below the margin",
        identical(n1$verdict, "non-inferiority was demonstrated") && n1$ci_high < 0.3)
  check("N10.2: the printed interval is the two-sided 90% CI (ci_level 0.9), equal to the direct t interval",
        abs(n1$ci_level - 0.9) < 1e-12 && abs(n1$ci_low - (bl - stats::qt(0.95, dfl) * sel)) < 1e-8 &&
          abs(n1$ci_high - (bl + stats::qt(0.95, dfl) * sel)) < 1e-8)
  check("N10.2: one-sided NI P equals pt((b - margin) / se, df)",
        abs(n1$p_noninferiority - stats::pt((bl - 0.3) / sel, dfl)) < 1e-10,
        sprintf("engine %.6g; direct %.6g", n1$p_noninferiority, stats::pt((bl - 0.3) / sel, dfl)))
  check("N10.2: the NI P value is below alpha exactly when the verdict is demonstrated", n1$p_noninferiority < 0.05)
  n1md <- paste(readLines(file.path(rN1$dir, "tables", "n1_ni.md"), warn = FALSE), collapse = " ")
  check("N10.2: the NI table .md prints the CI level (90% CI) and the verdict", grepl("90% CI", n1md, fixed = TRUE) &&
          grepl("non-inferiority was demonstrated", n1md, fixed = TRUE))
  g1 <- draft_text(rN1$dir, "n1")
  check("N10.2: Results draft states the 90% CI and 'Non-inferiority was demonstrated'",
        grepl("90% CI", g1, fixed = TRUE) && grepl("Non-inferiority was demonstrated", g1, fixed = TRUE))
  check("N10.2: Methods draft names the 1 - 2 x alpha interval and the margin rationale",
        grepl("1 - 2 x alpha", g1, fixed = TRUE) && grepl("half of the active-control effect", g1, fixed = TRUE))
  mp_n1 <- read_csv2(rN1$dir, file.path("tables", "n1_model_progression.csv"))
  mp_c1 <- {
    rc <- run("n10_lin_plain", ni_args("yl", "linear", "--prefix", "c1")); read_csv2(rc$dir, file.path("tables", "c1_model_progression.csv"))
  }
  check("N10.2: the Model 1-3 table is identical with and without a margin (reframing only)",
        isTRUE(all.equal(mp_n1, mp_c1, check.attributes = FALSE)))
  qn1 <- read_csv2(rN1$dir, file.path("qc", "n1_qc.csv"))
  check("AW-48 not triggered when a rationale is supplied", nrow(qn1[qn1$id == "AW-48", ]) == 1 && !qn1$triggered[qn1$id == "AW-48"])
}

# linear, lower-is-worse with a negative margin, alpha 0.10 -> 80% CI
rN2 <- run("n10_lin_ni_low", ni_args("yl", "linear", "--ni-margin", "-0.3", "--ni-direction", "lower-is-worse",
                                     "--margin-rationale", shQuote("fixture"), "--alpha", "0.10", "--prefix", "n2"))
check("N10.2: lower-is-worse NI run (alpha 0.10) completes", rN2$ok, if (!rN2$ok) utils::tail(strsplit(rN2$log, "\n")[[1]], 5) else "")
if (rN2$ok) {
  n2 <- ni_row(rN2, "n2")
  fl <- stats::lm(yl ~ trt + age, data = dn); bl <- coef(fl)[["trt"]]; sel <- summary(fl)$coefficients["trt", 2]; dfl <- fl$df.residual
  check("N10.2: lower-is-worse one-sided P equals 1 - pt((b - margin) / se, df)",
        abs(n2$p_noninferiority - (1 - stats::pt((bl + 0.3) / sel, dfl))) < 1e-10)
  check("N10.2: lower-is-worse verdict is demonstrated when the lower 80% limit is above the (negative) margin",
        identical(n2$verdict, "non-inferiority was demonstrated") && n2$ci_low > -0.3)
  check("N10.2: --alpha 0.10 gives an 80% interval (ci_level 0.8), printed as 80% CI",
        abs(n2$ci_level - 0.8) < 1e-12 && abs(n2$ci_low - (bl - stats::qt(0.90, dfl) * sel)) < 1e-8 &&
          grepl("80% CI", draft_text(rN2$dir, "n2"), fixed = TRUE))
}

# logistic, higher-is-worse: demonstrated / inconclusive / inferior
fg <- stats::glm(yb ~ trt + age, data = dn, family = stats::binomial()); bg <- coef(fg)[["trt"]]; seg <- summary(fg)$coefficients["trt", 2]
hi90 <- exp(bg + stats::qnorm(0.95) * seg); lo90 <- exp(bg - stats::qnorm(0.95) * seg)
m_hold <- round(hi90 + 0.1, 3); m_inc <- round(1 + 0.5 * (hi90 - 1), 3)
rN3 <- run("n10_lg_hold", ni_args("yb", "logistic", "--ni-margin", format(m_hold), "--ni-direction", "higher-is-worse",
                                  "--margin-rationale", shQuote("fixture"), "--prefix", "n3"))
rN4 <- run("n10_lg_inc", ni_args("yb", "logistic", "--ni-margin", format(m_inc), "--ni-direction", "higher-is-worse",
                                 "--margin-rationale", shQuote("fixture"), "--prefix", "n4"))
check("N10.2: logistic NI runs complete", rN3$ok && rN4$ok, if (!(rN3$ok && rN4$ok)) utils::tail(strsplit(paste(rN3$log, rN4$log), "\n")[[1]], 5) else "")
if (rN3$ok && rN4$ok) {
  n3 <- ni_row(rN3, "n3"); n4 <- ni_row(rN4, "n4")
  check("N10.2: logistic NI holds when the 90% upper OR limit is below the margin (z reference)",
        identical(n3$verdict, "non-inferiority was demonstrated") && abs(n3$ci_high - hi90) < 1e-8 &&
          abs(n3$p_noninferiority - stats::pnorm((bg - log(m_hold)) / seg)) < 1e-10,
        sprintf("upper %.4f; margin %.3f", hi90, m_hold))
  check("N10.2: the ratio-scale margin is compared on the log scale and the CI limits are exponentiated",
        abs(n3$estimate - exp(bg)) < 1e-8 && abs(n3$ci_low - lo90) < 1e-8)
  check("N10.2: verdict 'inconclusive' when the CI limit does not exclude the margin and the null is inside",
        identical(n4$verdict, "inconclusive") && n4$ci_high >= m_inc && n4$ci_low < 1,
        sprintf("90%% CI %.3f-%.3f; margin %.3f", n4$ci_low, n4$ci_high, m_inc))
  check("N10.2: the inconclusive Results sentence says so and does not claim non-inferiority",
        grepl("inconclusive", draft_text(rN4$dir, "n4"), fixed = TRUE) &&
          !grepl("Non-inferiority was demonstrated", draft_text(rN4$dir, "n4"), fixed = TRUE))
}
rN5 <- run("n10_lg_inf", ni_args("ys", "logistic", "--ni-margin", "1.1", "--ni-direction", "higher-is-worse",
                                 "--margin-rationale", shQuote("fixture"), "--prefix", "n5"))
if (rN5$ok) {
  n5 <- ni_row(rN5, "n5")
  check("N10.2: verdict 'inferior' when the 90% CI excludes the null on the harmful side and not the margin",
        identical(n5$verdict, "inferior") && n5$ci_low > 1 && n5$ci_high >= 1.1,
        sprintf("90%% CI %.3f-%.3f", n5$ci_low, n5$ci_high))
} else check("N10.2: inferior-case run completes", FALSE, utils::tail(strsplit(rN5$log, "\n")[[1]], 5))

# equivalence (TOST)
rQ1 <- run("n10_lin_eq", ni_args("yl", "linear", "--equivalence-margin", "0.5", "--margin-rationale", shQuote("fixture"), "--prefix", "q1"))
rQ2 <- run("n10_lin_eq_narrow", ni_args("yl", "linear", "--equivalence-margin", "0.1", "--margin-rationale", shQuote("fixture"), "--prefix", "q2"))
rQ3 <- run("n10_lg_eq_out", ni_args("ys", "logistic", "--equivalence-margin", "1.2", "--margin-rationale", shQuote("fixture"), "--prefix", "q3"))
check("N10.2: equivalence runs complete", rQ1$ok && rQ2$ok && rQ3$ok,
      if (!(rQ1$ok && rQ2$ok && rQ3$ok)) utils::tail(strsplit(paste(rQ1$log, rQ2$log, rQ3$log), "\n")[[1]], 5) else "")
if (rQ1$ok && rQ2$ok && rQ3$ok) {
  fl <- stats::lm(yl ~ trt + age, data = dn); bl <- coef(fl)[["trt"]]; sel <- summary(fl)$coefficients["trt", 2]; dfl <- fl$df.residual
  q1 <- ni_row(rQ1, "q1"); q2 <- ni_row(rQ2, "q2"); q3 <- ni_row(rQ3, "q3")
  p_lo <- 1 - stats::pt((bl + 0.5) / sel, dfl); p_up <- stats::pt((bl - 0.5) / sel, dfl)
  check("N10.2: equivalence verdict 'equivalence was demonstrated' when the 90% CI lies inside +-M",
        identical(q1$verdict, "equivalence was demonstrated") && q1$ci_low > -0.5 && q1$ci_high < 0.5)
  check("N10.2: TOST P is the larger of the two one-sided P values",
        abs(q1$p_lower_bound - p_lo) < 1e-10 && abs(q1$p_upper_bound - p_up) < 1e-10 &&
          abs(q1$p_tost - max(p_lo, p_up)) < 1e-12 && q1$p_tost < 0.05,
        sprintf("tost %.5g", q1$p_tost))
  check("N10.2: equivalence on the difference scale uses the bounds -M and +M",
        abs(q1$margin + q1$margin_lower) < 1e-12 && abs(q1$margin - 0.5) < 1e-12)
  check("N10.2: equivalence is inconclusive when the CI crosses a bound", identical(q2$verdict, "inconclusive") && q2$p_tost >= 0.05)
  check("N10.2: equivalence is 'not equivalent' when the whole CI lies beyond a bound",
        identical(q3$verdict, "not equivalent") && q3$ci_low > 1.2 && abs(q3$margin_lower - 1 / 1.2) < 1e-12)
  q1md <- paste(readLines(file.path(rQ1$dir, "tables", "q1_ni.md"), warn = FALSE), collapse = " ")
  check("N10.2: equivalence table prints the CI level and the TOST P column",
        grepl("90% CI", q1md, fixed = TRUE) && grepl("TOST P", q1md, fixed = TRUE))
  check("N10.2: Results draft says equivalence was demonstrated, with the 90% CI",
        grepl("Equivalence was demonstrated", draft_text(rQ1$dir, "q1"), fixed = TRUE) &&
          grepl("90% CI", draft_text(rQ1$dir, "q1"), fixed = TRUE))
}

# AW-48: a margin without a rationale blocks the draft; --force overrides and is recorded
rA1 <- run("n10_norat", ni_args("yl", "linear", "--ni-margin", "0.3", "--ni-direction", "higher-is-worse", "--prefix", "a1"))
rA2 <- run("n10_norat_force", ni_args("yl", "linear", "--ni-margin", "0.3", "--ni-direction", "higher-is-worse", "--force", "--prefix", "a2"))
check("AW-48: runs without a rationale complete", rA1$ok && rA2$ok)
if (rA1$ok && rA2$ok) {
  qa1 <- read_csv2(rA1$dir, file.path("qc", "a1_qc.csv"))
  check("AW-48 triggers and blocks when --ni-margin has no --margin-rationale",
        any(qa1$id == "AW-48" & qa1$triggered & qa1$blocking))
  check("AW-48: the draft is withheld without --force", grepl("DRAFT WITHHELD", draft_text(rA1$dir, "a1"), fixed = TRUE) &&
          !grepl("Non-inferiority was demonstrated", draft_text(rA1$dir, "a1"), fixed = TRUE))
  check("AW-48: the NI table is still written and names the missing rationale",
        file.exists(file.path(rA1$dir, "tables", "a1_ni.csv")) &&
          is.na(ni_row(rA1, "a1")$margin_rationale))
  check("AW-48: --force releases the draft (override recorded in the QC report)",
        grepl("Non-inferiority was demonstrated", draft_text(rA2$dir, "a2"), fixed = TRUE) &&
          grepl("--force", qc_text(rA2$dir, "a2"), fixed = TRUE))
}

# margin / direction validation
chk_refuse <- function(label, args, pattern = "MS_INVALID_PARAMETER") {
  r <- run(paste0("n10_ref_", gsub("[^a-z0-9]", "", tolower(label))), args)
  check(label, !r$ok && grepl(pattern, r$log, fixed = TRUE) && !file.exists(file.path(r$dir, "tables", "rf_ni.csv")),
        if (r$ok) "run unexpectedly succeeded" else "")
}
chk_refuse("N10.2: --ni-margin without --ni-direction is refused",
           ni_args("yl", "linear", "--ni-margin", "0.3", "--margin-rationale", shQuote("x"), "--prefix", "rf"))
chk_refuse("N10.2: a ratio NI margin on the wrong side of the null is refused (0.8, higher-is-worse)",
           ni_args("yb", "logistic", "--ni-margin", "0.8", "--ni-direction", "higher-is-worse", "--margin-rationale", shQuote("x"), "--prefix", "rf"))
chk_refuse("N10.2: --ni-margin together with --equivalence-margin is refused",
           ni_args("yl", "linear", "--ni-margin", "0.3", "--ni-direction", "higher-is-worse", "--equivalence-margin", "0.5",
                   "--margin-rationale", shQuote("x"), "--prefix", "rf"))
chk_refuse("N10.2: an equivalence margin <= 1 on a ratio scale is refused",
           ni_args("yb", "logistic", "--equivalence-margin", "0.9", "--margin-rationale", shQuote("x"), "--prefix", "rf"))
chk_refuse("N10.2: --margin-rationale without a margin is refused",
           ni_args("yl", "linear", "--margin-rationale", shQuote("x"), "--prefix", "rf"))

# ------------------------------------------- 17. WP-S1.1: --subgroups validation / --subgroup-cuts --
cat("\n17. WP-S1.1: a continuous --subgroups column is refused up front; --subgroup-cuts splits it\n")
s1_base <- c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status", "--time", "futime",
             "--model", "cox", "--model3", "age,sex", "--model3-rationale", shQuote("demographics"))
r17a <- run("s1_cont", c(s1_base, "--subgroups", "age,sex", "--prefix", "s1a"))
check("S1.1: a continuous --subgroups column (age) is refused with MS_INVALID_PARAMETER",
      !r17a$ok && grepl("MS_INVALID_PARAMETER", r17a$log, fixed = TRUE))
check("S1.1: the refusal names the column and says it is continuous, with the recipe and the <= 6 levels rule",
      grepl("--subgroups column 'age' is continuous; subgroup analyses need a categorical column (create it first, e.g. age_group = ifelse(age < ", r17a$log, fixed = TRUE) &&
        grepl("or pass a column with <= 6 levels)", r17a$log, fixed = TRUE) && grepl("--subgroup-cuts", r17a$log, fixed = TRUE))
check("S1.1: the refusal comes BEFORE any model: no table, figure or draft was written, and forestploter never ran",
      !length(list.files(file.path(r17a$dir, "tables"))) && !length(list.files(file.path(r17a$dir, "figures"))) &&
        !length(list.files(file.path(r17a$dir, "draft"))) && !grepl("equal or less than 0", r17a$log, fixed = TRUE) &&
        !grepl("[3/9]", r17a$log, fixed = TRUE))
r17b <- run("s1_cont_bmi", c("--data", shQuote(csv), "--exposure", "age", "--outcome", "dead5", "--model", "logistic",
                             "--model3", "sex", "--subgroups", "bmi", "--prefix", "s1b"))
check("S1.1: any other continuous column (bmi) is refused the same way",
      !r17b$ok && grepl("column 'bmi' is continuous", r17b$log, fixed = TRUE))
d17 <- utils::read.csv(csv, stringsAsFactors = FALSE); set.seed(17); d17$stage <- sample(1:4, nrow(d17), replace = TRUE)
d17$regtxt <- sample(c("A", "B", "C", "D", "E", "F", "G"), nrow(d17), replace = TRUE)
csv17 <- file.path(tmp, "smoke_s1.csv"); utils::write.csv(d17, csv17, row.names = FALSE)
r17c <- run("s1_codes", c("--data", shQuote(csv17), "--exposure", "bmi", "--outcome", "dead5", "--model", "logistic", "--model3", "age,sex",
                          "--subgroups", "stage,regtxt", "--force", "--prefix", "s1c"))
check("S1.1: a numeric code with 4 levels (stage) and a 7-level text column are still accepted as categorical stratifiers", r17c$ok,
      if (!r17c$ok) utils::tail(strsplit(r17c$log, "\n")[[1]], 3) else "")

# --subgroup-cuts: same numbers as a hand-made categorical column
r17d <- run("s1_cuts", c(s1_base, "--subgroups", "age,sex", "--subgroup-cuts", "age=60", "--prefix", "s1d"))
r17e <- run("s1_hand", c(s1_base, "--subgroups", "agegrp,sex", "--prefix", "s1d"))
check("S1.1: --subgroup-cuts 'age=60' runs end to end (forest figure included)", r17d$ok &&
        file.exists(file.path(r17d$dir, "figures", "s1d_subgroup_forest.png")), if (!r17d$ok) utils::tail(strsplit(r17d$log, "\n")[[1]], 4) else "")
if (r17d$ok && r17e$ok) {
  sdc <- utils::read.csv(file.path(r17d$dir, "tables", "s1d_subgroup_detail.csv"), stringsAsFactors = FALSE)
  sdh <- utils::read.csv(file.path(r17e$dir, "tables", "s1d_subgroup_detail.csv"), stringsAsFactors = FALSE)
  check("S1.1: the two derived levels are labelled exactly '<60' and '>=60'", identical(sdc$term[sdc$group %in% "age_group" & !is.na(sdc$estimate)], c("<60", ">=60")))
  num_cols <- c("estimate", "ci_low", "ci_high", "p_value", "n_unweighted", "n_events", "p_interaction")
  check("S1.1: every stratum estimate / CI / N / P for interaction equals the hand-made age group column run",
        isTRUE(all.equal(sdc[, num_cols], sdh[, num_cols], tolerance = 0)))
  check("S1.1: the interaction-test table equals the hand-made run",
        isTRUE(all.equal(utils::read.csv(file.path(r17d$dir, "tables", "s1d_interaction_tests.csv"))[, -1],
                         utils::read.csv(file.path(r17e$dir, "tables", "s1d_interaction_tests.csv"))[, -1], tolerance = 0)))
  check("S1.1: the continuous age column stays in Model 3 (Model 1/2/3 table byte-identical to the hand-made run)",
        identical(readLines(file.path(r17d$dir, "tables", "s1d_model_progression.csv")), readLines(file.path(r17e$dir, "tables", "s1d_model_progression.csv"))))
  dt17 <- draft_text(r17d$dir, "s1d")
  check("S1.1: the drafted Methods name the cut ('age (cut at 60)')", grepl("age (cut at 60)", dt17, fixed = TRUE))
  sp17 <- readLines(file.path(r17d$dir, "provenance", "s1d_spec_used.yaml"), warn = FALSE)
  check("S1.1: the replay spec records the requested variable plus subgroup_cuts, not the derived column",
        any(grepl("^subgroups: \\['age', 'sex'\\]", sp17)) && any(grepl("^subgroup_cuts: 'age=60'", sp17)) && !any(grepl("age_group", sp17)))
  r17f <- run("s1_replay", c("--spec", shQuote(file.path(r17d$dir, "provenance", "s1d_spec_used.yaml"))))
  check("S1.1: the spec replay reproduces the subgroup table byte for byte", r17f$ok &&
          identical(readLines(file.path(r17d$dir, "tables", "s1d_subgroup_detail.csv")), readLines(file.path(r17f$dir, "tables", "s1d_subgroup_detail.csv"))),
        if (!r17f$ok) utils::tail(strsplit(r17f$log, "\n")[[1]], 3) else "")
  j17 <- jread(r17d$dir, "s1d")
  if (!is.null(j17)) check("S1.1: results.json records the cut", identical(as.numeric(j17$subgroup_cuts$age), 60))
}
r17g <- run("s1_cuts_svy", c(s1_base, "--subgroups", "age", "--subgroup-cuts", "age=60", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--quantiles", "3", "--force", "--prefix", "s1g"))
r17h <- run("s1_hand_svy", c(s1_base, "--subgroups", "agegrp", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--quantiles", "3", "--force", "--prefix", "s1g"))
check("S1.1: --subgroup-cuts under a complex survey design gives the hand-made column's design-based strata and P for interaction", r17g$ok && r17h$ok &&
        isTRUE(all.equal(utils::read.csv(file.path(r17g$dir, "tables", "s1g_subgroup_detail.csv"))[, c("estimate", "ci_low", "ci_high", "p_interaction")],
                         utils::read.csv(file.path(r17h$dir, "tables", "s1g_subgroup_detail.csv"))[, c("estimate", "ci_low", "ci_high", "p_interaction")], tolerance = 0)),
      if (!(r17g$ok && r17h$ok)) utils::tail(strsplit(paste(r17g$log, r17h$log), "\n")[[1]], 3) else "")

# --subgroup-cuts refusals (each before any table is written)
chk_cut <- function(label, extra, pattern, data = csv, name = NULL) {
  r <- run(paste0("s1_cutref_", name),
           c("--data", shQuote(data), "--exposure", "bmi", "--outcome", "status", "--time", "futime", "--model", "cox", "--model3", "age,sex",
             "--model3-rationale", shQuote("x"), "--prefix", "sc", extra))
  check(label, !r$ok && grepl("MS_INVALID_PARAMETER", r$log, fixed = TRUE) && grepl(pattern, r$log, fixed = TRUE) &&
          !length(list.files(file.path(r$dir, "tables"))), if (r$ok) "run unexpectedly succeeded" else "")
}
chk_cut("S1.1: a cut for a variable that is not in --subgroups is refused", c("--subgroups", "sex", "--subgroup-cuts", "age=60"), "not in --subgroups", name = "notsub")
chk_cut("S1.1: two cuts for one variable are refused (one cut per variable)", c("--subgroups", "age", "--subgroup-cuts", shQuote("age=60;age=70")), "exactly one cut per variable", name = "twocuts")
chk_cut("S1.1: a non-numeric subgroup column cannot be cut", c("--subgroups", "sex", "--subgroup-cuts", "sex=1"), "not numeric", name = "nonnum")
chk_cut("S1.1: a cut that leaves one group empty is refused", c("--subgroups", "age", "--subgroup-cuts", "age=1"), "leaves one group empty", name = "empty")
chk_cut("S1.1: a non-numeric cut value is refused", c("--subgroups", "age", "--subgroup-cuts", "age=old"), "single finite number", name = "nonfinite")
chk_cut("S1.1: --subgroup-cuts without a variable=cut pair is refused", c("--subgroups", "age", "--subgroup-cuts"), "could not parse", name = "nopair")
d17z <- utils::read.csv(csv, stringsAsFactors = FALSE); d17z$age_group <- ifelse(d17z$age < 60, "young", "old"); csv17z <- file.path(tmp, "smoke_s1z.csv"); utils::write.csv(d17z, csv17z, row.names = FALSE)
chk_cut("S1.1: --subgroup-cuts refuses to overwrite an existing column of the derived name", c("--subgroups", "age", "--subgroup-cuts", "age=60"), "already has one", data = csv17z, name = "clash")
hlp17 <- paste(suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE)), collapse = " ")
check("S1.1: --help documents --subgroup-cuts and the up-front continuous refusal", grepl("--subgroup-cuts 'age=65'", hlp17, fixed = TRUE) &&
        grepl("MS_INVALID_PARAMETER before any model", gsub("\\s+", " ", hlp17)))
sk17 <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("S1.1: SKILL.md documents --subgroup-cuts and the up-front refusal", grepl("--subgroup-cuts", sk17, fixed = TRUE) && grepl("is continuous", sk17, fixed = TRUE))

# ------------------------------------------- 18. WP-M3: grouped exposure routes ----
# --exposure-type categorical|binary and --exposure-cuts (opt-in). Before WP-M3 these flags were silently
# ignored (parse_args() accepts any --key), so every assertion on exposure_levels / joint_test / the level
# rows below fails on the old tree.
cat("\n18. WP-M3: --exposure-type categorical|binary, --exposure-cuts\n")
d18 <- utils::read.csv(csv, stringsAsFactors = FALSE)
set.seed(18)
d18$smoke_rec <- d18$smoke
d18$smoke_rec[sample(nrow(d18), 400)] <- "Not recorded"
d18$bmi_r <- round(d18$bmi)
csv18 <- file.path(tmp, "smoke_m3.csv"); utils::write.csv(d18, csv18, row.names = FALSE)
m3_base <- function(extra) c("--data", shQuote(csv18), "--outcome", "status", "--time", "futime", "--model", "cox",
                             "--model2", "age", "--model3", "age,sex", "--model2-rationale", shQuote("a"),
                             "--model3-rationale", shQuote("b"), extra)
rd18 <- function(r, stem, prefix) utils::read.csv(file.path(r$dir, "tables", paste0(prefix, "_", stem, ".csv")), stringsAsFactors = FALSE)
tail18 <- function(r) utils::tail(strsplit(r$log, "\n")[[1]], 4)

# -- categorical (Cox), reference given, with a not-recorded level
r18a <- run("m3_cat", m3_base(c("--exposure", "smoke_rec", "--exposure-type", "categorical", "--exposure-ref", "Never",
                                "--exposure-missing-level", shQuote("Not recorded"), "--prefix", "m3a")))
check("M3: categorical Cox run succeeds", r18a$ok, if (!r18a$ok) tail18(r18a) else "")
if (r18a$ok) {
  f18 <- files_in(r18a$dir)
  check("M3: writes exposure_levels and joint_test tables; no quantile_detail",
        all(c("tables/m3a_exposure_levels.csv", "tables/m3a_joint_test.csv", "tables/m3a_model_progression.csv") %in% f18) &&
          !("tables/m3a_quantile_detail.csv" %in% f18))
  mp18 <- rd18(r18a, "model_progression", "m3a")
  d18c <- d18[!is.na(d18$smoke_rec), ]
  d18c$g <- relevel(factor(d18c$smoke_rec), "Never")
  h3 <- survival::coxph(Surv(futime, status) ~ g + age + sex, d18c)
  h0 <- survival::coxph(Surv(futime, status) ~ age + sex, d18c)
  lvl3 <- c("Current", "Former", "Not recorded")
  e3 <- mp18[mp18$analysis_id == "model3" & mp18$level %in% lvl3, ]
  e3 <- e3[match(lvl3, e3$level), ]
  ci3 <- confint.default(h3)[1:3, , drop = FALSE]
  check("M3: Model 3 level HRs equal a hand-made coxph on the same rows (1e-8)",
        isTRUE(all.equal(e3$estimate, unname(exp(coef(h3)[1:3])), tolerance = 1e-8)))
  check("M3: Model 3 level CIs equal the hand-made Wald intervals (1e-8)",
        isTRUE(all.equal(c(e3$ci_low, e3$ci_high), unname(c(exp(ci3[, 1]), exp(ci3[, 2]))), tolerance = 1e-8)))
  jt18 <- rd18(r18a, "joint_test", "m3a")
  lr18 <- 2 * (h3$loglik[2] - h0$loglik[2])
  check("M3: joint P is the nested Cox likelihood-ratio test (df = levels - 1)",
        isTRUE(all.equal(jt18$joint_p[jt18$analysis_id == "model3"], pchisq(lr18, 3, lower.tail = FALSE), tolerance = 1e-8)) &&
          jt18$joint_df[jt18$analysis_id == "model3"] == 3 && jt18$method[1] == "lrt")
  jn18 <- mp18[mp18$level == "P overall (joint test)", ]
  check("M3: same rows in every tier (one N across Model 1/2/3 rows)",
        length(unique(jn18$n_unweighted)) == 1 && jn18$n_unweighted[1] == nrow(d18c))
  check("M3: reference row is 1.00, one row per non-reference level per tier",
        all(mp18$estimate[mp18$level == "Never"] == 1) && sum(mp18$level == "Current") == 3)
  lv18 <- rd18(r18a, "exposure_levels", "m3a")
  n18 <- table(d18c$smoke_rec)
  check("M3: exposure_levels counts equal the data counts",
        all(lv18$n_unweighted[match(names(n18), lv18$level)] == as.integer(n18)))
  dt18 <- draft_text(r18a$dir, "m3a")
  check("M3: Methods state the missing-category level encodes informative missingness, not imputation",
        grepl("informative missingness", dt18, fixed = TRUE) && grepl("rather than imputed", dt18, fixed = TRUE))
  qc18 <- utils::read.csv(file.path(r18a$dir, "qc", "m3a_qc.csv"), stringsAsFactors = FALSE)
  check("M3: AW-49/AW-50 present, non-blocking, AW-50 quiet when the level is declared",
        all(c("AW-49", "AW-50") %in% qc18$id) && !any(qc18$triggered[qc18$id %in% c("AW-49", "AW-50")]))
  check("M3: Methods name the reference level and the joint test; no quantile wording",
        grepl("'Never' was the reference level", dt18, fixed = TRUE) && grepl("joint P value", dt18, fixed = TRUE) &&
          !grepl("quantile|quartile|tertile", dt18))
  j18 <- jread(r18a$dir, "m3a")
  if (!is.null(j18)) check("M3: results.json records the grouping and the Model 3 contrasts",
                           identical(j18$exposure_type, "categorical") && identical(j18$exposure_grouping$reference, "Never") &&
                             NROW(j18$exposure_grouping$model3_contrasts) == 3)
}
# undeclared missing-like level -> AW-50 warning, still not blocking
r18b <- run("m3_cat_undeclared", m3_base(c("--exposure", "smoke_rec", "--exposure-type", "categorical", "--exposure-ref", "Never", "--prefix", "m3b")))
if (r18b$ok) {
  qc18b <- utils::read.csv(file.path(r18b$dir, "qc", "m3b_qc.csv"), stringsAsFactors = FALSE)
  check("M3: an undeclared 'Not recorded' level triggers AW-50 (warning, non-blocking)",
        isTRUE(qc18b$triggered[qc18b$id == "AW-50"]) && !isTRUE(qc18b$blocking[qc18b$id == "AW-50"]))
} else check("M3: undeclared missing level run succeeds", FALSE, tail18(r18b))

# -- categorical with an order: per-step trend; level outside the order enters as an indicator
r18c <- run("m3_cat_order", m3_base(c("--exposure", "smoke_rec", "--exposure-type", "categorical", "--exposure-ref", "Never",
                                      "--exposure-order", "Never,Former,Current", "--exposure-missing-level", shQuote("Not recorded"), "--prefix", "m3c")))
check("M3: categorical run with --exposure-order succeeds", r18c$ok, if (!r18c$ok) tail18(r18c) else "")
if (r18c$ok) {
  tr18 <- rd18(r18c, "trend_test", "m3c")
  d18c$sc <- c(Never = 1, Former = 2, Current = 3, "Not recorded" = 0)[d18c$smoke_rec]
  d18c$nr <- as.numeric(d18c$smoke_rec == "Not recorded")
  ht <- survival::coxph(Surv(futime, status) ~ sc + nr + age + sex, d18c)
  check("M3: per-step trend equals a hand-made score model with the outside level as an indicator (1e-8)",
        isTRUE(all.equal(tr18$trend_estimate[tr18$analysis_id == "model3"], unname(exp(coef(ht)[1])), tolerance = 1e-8)) &&
          isTRUE(all.equal(tr18$trend_p[tr18$analysis_id == "model3"], unname(summary(ht)$coefficients[1, 5]), tolerance = 1e-8)))
}
# -- cuts, left-closed default vs right-closed
r18d <- run("m3_cuts_left", m3_base(c("--exposure", "bmi_r", "--exposure-cuts", "25,30", "--prefix", "m3d")))
r18e <- run("m3_cuts_right", m3_base(c("--exposure", "bmi_r", "--exposure-cuts", "25,30", "--exposure-cuts-closed", "right", "--prefix", "m3e")))
check("M3: --exposure-cuts runs (left-closed default and right-closed)", r18d$ok && r18e$ok,
      if (!(r18d$ok && r18e$ok)) utils::tail(strsplit(paste(r18d$log, r18e$log), "\n")[[1]], 4) else "")
if (r18d$ok && r18e$ok) {
  dl <- d18; dl$g <- cut(dl$bmi_r, c(-Inf, 25, 30, Inf), right = FALSE, labels = c("a", "b", "c")); dl$gs <- as.integer(dl$g)
  dr <- d18; dr$g <- cut(dr$bmi_r, c(-Inf, 25, 30, Inf), right = TRUE, labels = c("a", "b", "c")); dr$gs <- as.integer(dr$g)
  hl <- survival::coxph(Surv(futime, status) ~ g + age + sex, dl); hr <- survival::coxph(Surv(futime, status) ~ g + age + sex, dr)
  mpl <- rd18(r18d, "model_progression", "m3d"); mpr <- rd18(r18e, "model_progression", "m3e")
  gl <- mpl[mpl$analysis_id == "model3" & grepl("^25 to <30$|^>=30$", mpl$level), ]
  gr <- mpr[mpr$analysis_id == "model3" & grepl("^>25 to <=30$|^>30$", mpr$level), ]
  check("M3: left-closed cuts [a,b) reproduce the hand-made cut(right = FALSE) Cox model (1e-8)",
        nrow(gl) == 2 && isTRUE(all.equal(gl$estimate, unname(exp(coef(hl)[1:2])), tolerance = 1e-8)))
  check("M3: right-closed cuts (a,b] reproduce the hand-made cut(right = TRUE) Cox model, and differ from left-closed on tied values",
        nrow(gr) == 2 && isTRUE(all.equal(gr$estimate, unname(exp(coef(hr)[1:2])), tolerance = 1e-8)) && !isTRUE(all.equal(gl$estimate, gr$estimate)))
  tl <- rd18(r18d, "trend_test", "m3d")
  ht2 <- survival::coxph(Surv(futime, status) ~ gs + age + sex, dl)
  check("M3: per-grade trend equals the hand-made grade model (1e-8)",
        isTRUE(all.equal(tl$trend_estimate[tl$analysis_id == "model3"], unname(exp(coef(ht2)[1])), tolerance = 1e-8)))
  dtl <- draft_text(r18d$dir, "m3d")
  check("M3: Methods say 'pre-specified cut points' and never quantiles/quartiles; table footnote states the closed side",
        grepl("pre-specified cut points", dtl, fixed = TRUE) && !grepl("quantile|quartile|tertile", dtl) &&
          grepl("left-closed", paste(readLines(file.path(r18d$dir, "tables", "m3d_exposure_levels.md")), collapse = " "), fixed = TRUE) &&
          grepl("right-closed", paste(readLines(file.path(r18e$dir, "tables", "m3e_exposure_levels.md")), collapse = " "), fixed = TRUE))
  # replay through the spec
  r18f <- run("m3_cuts_replay", c("--spec", shQuote(file.path(r18e$dir, "provenance", "m3e_spec_used.yaml"))))
  check("M3: the replay spec reproduces the right-closed cuts run byte for byte",
        r18f$ok && identical(readLines(file.path(r18e$dir, "tables", "m3e_model_progression.csv")), readLines(file.path(r18f$dir, "tables", "m3e_model_progression.csv"))),
        if (!r18f$ok) tail18(r18f) else "")
}
# -- survey: categorical under a complex design equals svyglm + regTermTest on the full design
r18g <- run("m3_cat_svy", c("--data", shQuote(csv18), "--outcome", "dead5", "--model", "logistic", "--model3", "age,sex", "--model3-rationale", shQuote("b"),
                            "--exposure", "smoke", "--exposure-type", "categorical", "--exposure-ref", "Never",
                            "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--prefix", "m3g"))
check("M3: categorical survey run succeeds", r18g$ok, if (!r18g$ok) tail18(r18g) else "")
if (r18g$ok) {
  dsv <- d18; dsv$g <- relevel(factor(dsv$smoke), "Never")
  des18 <- survey::svydesign(ids = ~psu, strata = ~strat, weights = ~w, data = dsv, nest = TRUE)
  old18 <- options(survey.lonely.psu = "adjust")
  sm18 <- survey::svyglm(dead5 ~ g + age + sex, des18, family = quasibinomial())
  tt18 <- survey::regTermTest(sm18, ~g, method = "Wald", df = survey::degf(des18))
  options(old18)
  mpg <- rd18(r18g, "model_progression", "m3g"); jtg <- rd18(r18g, "joint_test", "m3g")
  m3g <- mpg[mpg$analysis_id == "model3" & mpg$level %in% c("Current", "Former"), ]
  m3g <- m3g[match(c("Current", "Former"), m3g$level), ]
  check("M3: survey level ORs equal svyglm on the one full design (1e-8)", isTRUE(all.equal(m3g$estimate, unname(exp(coef(sm18)[2:3])), tolerance = 1e-8)))
  check("M3: survey joint P is the design-based Wald F with design df (1e-8)",
        isTRUE(all.equal(jtg$joint_p[jtg$analysis_id == "model3"], as.numeric(tt18$p), tolerance = 1e-8)) && jtg$method[1] == "wald_f_design_df")
  check("M3: survey run reports weighted shares per level", "weighted_pct" %in% names(rd18(r18g, "exposure_levels", "m3g")))
}
# -- linear outcome uses the nested F test
r18h <- run("m3_cat_lin", c("--data", shQuote(csv18), "--outcome", "bmi", "--model", "linear", "--model3", "age,sex", "--model3-rationale", shQuote("b"),
                            "--exposure", "smoke", "--exposure-type", "categorical", "--exposure-ref", "Never", "--prefix", "m3h"))
if (r18h$ok) {
  jth <- rd18(r18h, "joint_test", "m3h")
  fl <- lm(bmi ~ relevel(factor(smoke), "Never") + age + sex, d18); fl0 <- lm(bmi ~ age + sex, d18)
  check("M3: linear outcome joint test is the nested F test", jth$method[1] == "f_glm" &&
          isTRUE(all.equal(jth$joint_p[jth$analysis_id == "model3"], anova(fl0, fl)$`Pr(>F)`[2], tolerance = 1e-8)))
} else check("M3: linear categorical run succeeds", FALSE, tail18(r18h))
# -- binary: officially supported, quantile table suppressed with a one-line note
r18i <- run("m3_bin", c("--data", shQuote(csv18), "--outcome", "status", "--time", "futime", "--model", "cox", "--model3", "age", "--model3-rationale", shQuote("b"),
                        "--exposure", "male", "--exposure-type", "binary", "--prefix", "m3i"))
r18j <- run("m3_bin_legacy", c("--data", shQuote(csv18), "--outcome", "status", "--time", "futime", "--model", "cox", "--model3", "age", "--model3-rationale", shQuote("b"),
                               "--exposure", "male", "--prefix", "m3j"))
qd18 <- if (r18i$ok) paste(readLines(file.path(r18i$dir, "tables", "m3i_quantile_detail.md")), collapse = " ") else ""
check("M3: --exposure-type binary runs and suppresses the quantile table with a one-line note",
      r18i$ok && grepl("Binary exposure (0/1)", qd18, fixed = TRUE) && !grepl("Q1", qd18, fixed = TRUE),
      if (!r18i$ok) tail18(r18i) else "")
if (r18i$ok && r18j$ok) {
  check("M3: the binary exposure's Model 1/2/3 estimates are the ordinary exposed-vs-unexposed ones (identical to the default route)",
        identical(readLines(file.path(r18i$dir, "tables", "m3i_model_progression.csv")),
                  sub("m3j", "m3i", readLines(file.path(r18j$dir, "tables", "m3j_model_progression.csv")), fixed = TRUE)))
  dti <- draft_text(r18i$dir, "m3i")
  check("M3: binary drafted text says exposed versus unexposed and has no quantile wording",
        grepl("exposed versus unexposed", dti, fixed = TRUE) && !grepl("0-group|quartile|quantile cut", dti))
}
# -- refusals
chk18 <- function(label, args, code, pattern, name) {
  r <- run(paste0("m3_ref_", name), c(args, "--prefix", "m3r"))
  check(label, !r$ok && grepl(code, r$log, fixed = TRUE) && grepl(pattern, r$log, fixed = TRUE) && !length(list.files(file.path(r$dir, "tables"))),
        if (r$ok) "run unexpectedly succeeded" else "")
}
chk18("M3: --exposure-cuts with --quantiles is refused (mutually exclusive)", m3_base(c("--exposure", "bmi", "--exposure-cuts", "25,30", "--quantiles", "3")), "MS_INVALID_PARAMETER", "mutually exclusive", "q")
chk18("M3: a categorical exposure with an unknown --exposure-ref is refused", m3_base(c("--exposure", "smoke", "--exposure-type", "categorical", "--exposure-ref", "Nope")), "MS_INVALID_PARAMETER", "not a level", "ref")
chk18("M3: a continuous column cannot be called categorical", m3_base(c("--exposure", "bmi", "--exposure-type", "categorical")), "MS_INVALID_PARAMETER", "continuous variable", "cont")
chk18("M3: a non-0/1 exposure cannot be called binary", m3_base(c("--exposure", "smoke", "--exposure-type", "binary")), "MS_INVALID_PARAMETER", "numeric 0/1", "bin")
chk18("M3: cut points must be strictly increasing", m3_base(c("--exposure", "bmi", "--exposure-cuts", "30,25")), "MS_INVALID_PARAMETER", "strictly increasing", "inc")
chk18("M3: a cut that leaves a group empty is refused", m3_base(c("--exposure", "bmi", "--exposure-cuts", "1,25")), "MS_INVALID_PARAMETER", "no rows", "empty")
chk18("M3: --subgroups on a grouped route needs a declared contrast (--headline-level and --exposure-ref)", m3_base(c("--exposure", "smoke", "--exposure-type", "categorical", "--subgroups", "sex")), "MS_INVALID_PARAMETER", "--headline-level", "sub")
chk18("M3: --subgroups with --headline-level but no --exposure-ref is refused (no reference is picked)", m3_base(c("--exposure", "smoke", "--exposure-type", "categorical", "--headline-level", "Current", "--subgroups", "sex")), "MS_INVALID_PARAMETER", "--exposure-ref", "subref")
chk18("M3: --sensitivity is refused on a grouped route", m3_base(c("--exposure", "bmi", "--exposure-cuts", "25,30", "--sensitivity", "unweighted")), "MS_NOT_IMPLEMENTED", "--sensitivity", "sens")
chk18("M3: --exposure-order names must be levels", m3_base(c("--exposure", "smoke", "--exposure-type", "categorical", "--exposure-order", "Never,Nope")), "MS_INVALID_PARAMETER", "not present", "ord")
chk18("M3: the missing-category level cannot be in the order",
      m3_base(c("--exposure", "smoke_rec", "--exposure-type", "categorical", "--exposure-ref", "Never", "--exposure-order", shQuote("Never,Not recorded"),
                "--exposure-missing-level", shQuote("Not recorded"))), "MS_INVALID_PARAMETER", "no position", "mord")
r18s <- run("m3_cat_sg", m3_base(c("--exposure", "smoke", "--exposure-type", "categorical", "--exposure-ref", "Never", "--headline-level", "Current",
                                   "--subgroups", "sex,agegrp", "--prefix", "m3s")))
check("M3: --subgroups on the categorical route runs with a declared contrast and writes the forest, detail and interaction tables",
      r18s$ok && all(c("figures/m3s_subgroup_forest.png", "tables/m3s_subgroup_detail.csv", "tables/m3s_interaction_tests.csv") %in% files_in(r18s$dir)),
      if (!r18s$ok) tail18(r18s) else "")
if (r18s$ok) {
  sd18 <- rd18(r18s, "subgroup_detail", "m3s")
  d18m <- d18[d18$sex == "Male", ]; d18m$gs <- relevel(factor(d18m$smoke), "Never")
  fm <- coxph(Surv(futime, status) ~ gs + age, d18m)
  check("M3: the Male stratum HR for Current vs Never equals a hand coxph",
        abs(sd18$estimate[!is.na(sd18$stratum) & sd18$stratum == "Male" & sd18$stratum_var == "sex"] - exp(coef(fm)[["gsCurrent"]])) < 1e-8)
}
r18k <- run("m3_cont_explicit", m3_base(c("--exposure", "bmi", "--exposure-type", "continuous", "--prefix", "m3k")))
r18l <- run("m3_cont_default", m3_base(c("--exposure", "bmi", "--prefix", "m3k")))
check("M3: an explicit --exposure-type continuous is the default route (Model 1-3 table byte-identical, quantile_detail written)",
      r18k$ok && r18l$ok && "tables/m3k_quantile_detail.csv" %in% files_in(r18k$dir) &&
        identical(readLines(file.path(r18k$dir, "tables", "m3k_model_progression.csv")), readLines(file.path(r18l$dir, "tables", "m3k_model_progression.csv"))),
      if (!(r18k$ok && r18l$ok)) tail18(r18k) else "")
hlp18 <- gsub("\\s+", " ", paste(suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE)), collapse = " "))
check("M3: --help documents the new flags, the binary exposure and the informative-missingness level",
      all(vapply(c("--exposure-type continuous|binary|categorical", "--exposure-ref", "--exposure-order", "--exposure-cuts", "--exposure-cuts-closed", "informative missingness"),
                 function(z) grepl(z, hlp18, fixed = TRUE), logical(1))))
sk18 <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("M3: SKILL.md documents the grouped routes and the binary exposure",
      grepl("--exposure-cuts", sk18, fixed = TRUE) && grepl("--exposure-type", sk18, fixed = TRUE) && grepl("informative missingness", sk18, fixed = TRUE))

# ====== 19. WP-I2: persisted model diagnostics, contrast marker, AW-51 ====
cat("\n19. WP-I2: qc/model_diagnostics.*, the explicit per-unit contrast marker, AW-51\n")
jdiag <- function(dir) {
  f <- file.path(dir, "qc", "model_diagnostics.json")
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f, simplifyVector = FALSE)
}
# LP diagnostics are intentionally bounded at 10,000 distinct design rows.
# Use a deterministic 3,000-row subset for positive detection assertions; the
# separate over-cap check below must still refuse to report a guessed answer.
d19base <- utils::read.csv(csv, stringsAsFactors = FALSE)
d19base <- d19base[unique(round(seq(1, nrow(d19base), length.out = min(3000L, nrow(d19base))))), , drop = FALSE]
csv19base <- file.path(tmp, "smoke_lp_bounded.csv")
utils::write.csv(d19base, csv19base, row.names = FALSE)
# An oversized design is a typed unavailable diagnostic, never FALSE (healthy).
e19cap <- new.env(parent = globalenv())
sys.source(file.path(here, "..", "..", "_shared", "scripts", "model_diagnostics.R"), envir = e19cap)
d19cap <- data.frame(x = seq_len(10001L) / 10001, y = rep(c(0L, 1L), length.out = 10001L))
f19cap <- stats::glm(y ~ x, data = d19cap, family = stats::binomial())
z19cap <- e19cap$.md_separation(f19cap, stats::model.matrix(f19cap), e19cap$MD_LP_CAP)
check("19.0 the production LP cap remains 10000", identical(e19cap$MD_LP_CAP, 10000L))
check("19.0 over-cap designs retain NA and the explicit size-cap reason",
      is.na(z19cap$value) && grepl("10001 distinct design rows exceed the LP size cap of 10000", z19cap$reason, fixed = TRUE))
r19a <- run("i2_logit", c("--data", shQuote(csv19base), "--exposure", "bmi", "--outcome", "dead5",
                          "--model", "logistic", "--model2", "age", "--model3", "age,sex", "--prefix", "i2a"))
check("19.1 a plain logistic run completes", r19a$ok, if (!r19a$ok) utils::tail(strsplit(r19a$log, "\n")[[1]], 5) else "")
if (r19a$ok) {
  fa <- files_in(r19a$dir)
  check("19.1 qc/model_diagnostics.json and .csv are written", all(c("qc/model_diagnostics.json", "qc/model_diagnostics.csv") %in% fa))
  ja <- jdiag(r19a$dir)
  recs <- if (is.null(ja)) list() else ja$records
  check("19.2 one record per fitted model slot (model1, model2, model3)",
        length(recs) == 3 && identical(vapply(recs, function(r) r$analysis_id, ""), c("model1", "model2", "model3")))
  if (length(recs) == 3) {
    r3 <- recs[[3]]
    check("19.2 Model 3 record: converged, full rank, finite coefficients and standard errors",
          isTRUE(r3$converged) && isTRUE(r3$full_rank) && isTRUE(r3$finite_coefficients) &&
            isTRUE(r3$finite_standard_errors) && r3$rank == r3$parameters && r3$parameters == 4L)
    check("19.2 Model 3 record: family and analysed N are stated",
          grepl("binomial", r3$outcome_model_family, fixed = TRUE) && is.numeric(r3$n) && r3$n > 1000)
    check("19.3 separation is checked by the LP (FALSE on healthy data)", identical(r3$complete_or_quasi_separation, FALSE))
    check("19.3 covariate-pattern fields are null WITH a reason when the model has a continuous term",
          is.null(r3$all_covariate_patterns_have_events_and_nonevents) && is.null(r3$any_covariate_pattern_cell_below10) &&
            grepl("continuous", r3$covariate_pattern_reason, fixed = TRUE))
    check("19.3 the n is identical across the three slots", length(unique(vapply(recs, function(r) r$n, 0))) == 1)
  }
  tab <- read_csv2(r19a$dir, "qc/model_diagnostics.csv")
  check("19.4 the CSV carries one row per slot with the documented columns",
        nrow(tab) == 3 && all(c("analysis_id", "n", "converged", "rank", "parameters", "full_rank", "finite_coefficients",
                                "finite_standard_errors", "warnings", "complete_or_quasi_separation",
                                "all_covariate_patterns_have_events_and_nonevents",
                                "any_covariate_pattern_cell_below10") %in% names(tab)))
  qa <- read_csv2(r19a$dir, "qc/i2a_qc.csv")
  check("19.5 a clean fit adds no AW-51 row (QC table unchanged)", !"AW-51" %in% qa$id)
  mpa <- read_csv2(r19a$dir, "tables/i2a_model_progression.csv")
  check("19.6 model_progression.csv carries the optional `contrast` column", "contrast" %in% names(mpa))
  pu <- mpa[!is.na(mpa$contrast) & mpa$contrast == "per_unit", ]
  check("19.6 exactly one per_unit row per model tier, each with a blank level",
        nrow(pu) == 3 && identical(pu$analysis_id, c("model1", "model2", "model3")) && all(is.na(pu$level)))
  check("19.6 the marker agrees with the old blank-level selection (no other row has a blank level)",
        sum(is.na(mpa$level)) == 3)
  check("19.6 reference, group and trend rows are marked too",
        identical(mpa$contrast[which(mpa$level == "Q1")], rep("reference", 3L)) &&
          identical(mpa$contrast[which(mpa$level %in% c("Q2", "Q3", "Q4"))], rep("vs_reference", 9L)) &&
          identical(mpa$contrast[which(mpa$level == "P for trend")], rep("trend", 3L)))
}
# -- Cox + survey design: separation is not defined, convergence/rank/finite are
if (r1$ok) {
  j1 <- jdiag(r1$dir)
  r1m3 <- if (is.null(j1)) NULL else j1$records[[3]]
  check("19.7 Cox + survey record: family, survey flag, convergence, rank and finiteness are reported",
        !is.null(r1m3) && grepl("cox", r1m3$outcome_model_family, fixed = TRUE) && isTRUE(r1m3$survey_weighted) &&
          isTRUE(r1m3$converged) && isTRUE(r1m3$full_rank) && isTRUE(r1m3$finite_standard_errors))
  check("19.7 Cox + survey record: separation and pattern fields are null with reasons",
        !is.null(r1m3) && is.null(r1m3$complete_or_quasi_separation) && nzchar(r1m3$separation_reason %||% "") &&
          is.null(r1m3$any_covariate_pattern_cell_below10) && nzchar(r1m3$covariate_pattern_reason %||% ""))
}
# -- quasi-complete separation by a binary covariate: detected, AW-51 fires, never blocks
d19 <- utils::read.csv(csv19base, stringsAsFactors = FALSE)
set.seed(1919)
d19$sepz <- as.integer(stats::runif(nrow(d19)) < 0.03)
d19$dead5[d19$sepz == 1L] <- 1L
csv19 <- file.path(tmp, "smoke_sepz.csv")
utils::write.csv(d19, csv19, row.names = FALSE)
r19b <- run("i2_sep", c("--data", shQuote(csv19), "--exposure", "bmi", "--outcome", "dead5", "--model", "logistic",
                        "--model3", "age,sepz", "--model3-rationale", shQuote("sep"), "--prefix", "i2b"))
check("19.8 a quasi-separated logistic run completes", r19b$ok, if (!r19b$ok) utils::tail(strsplit(r19b$log, "\n")[[1]], 5) else "")
if (r19b$ok) {
  jb <- jdiag(r19b$dir)
  rb3 <- if (is.null(jb)) NULL else jb$records[[3]]
  check("19.8 the LP detects the separation in the Model 3 record", !is.null(rb3) && identical(rb3$complete_or_quasi_separation, TRUE))
  qb <- read_csv2(r19b$dir, "qc/i2b_qc.csv")
  rowb <- qb[qb$id == "AW-51", ]
  check("19.9 AW-51 triggers, is high severity and does not block the draft",
        nrow(rowb) == 1 && isTRUE(rowb$triggered) && rowb$severity == "high" && !isTRUE(rowb$blocking) &&
          length(list.files(file.path(r19b$dir, "draft"))) > 0)
  check("19.9 AW-51 names the separation", nrow(rowb) == 1 && grepl("separation", rowb$message, fixed = TRUE))
}
# -- fit-time warnings are recorded in the diagnostics AND still reach the console
r19d <- run("i2_warn", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "futime", "--model", "poisson",
                         "--model3", "age", "--model3-rationale", shQuote("w"), "--prefix", "i2d"))
check("19.11 a Poisson fit of a non-integer outcome completes (and warns)", r19d$ok,
      if (!r19d$ok) utils::tail(strsplit(r19d$log, "\n")[[1]], 5) else "")
if (r19d$ok) {
  jd <- jdiag(r19d$dir)
  rd3 <- if (is.null(jd)) NULL else jd$records[[3]]
  wd <- if (is.null(rd3)) character(0) else unlist(rd3$warnings)
  check("19.11 the glm warnings are captured in the Model 3 record (distinct, capped)",
        length(wd) > 0 && length(wd) <= 21 && any(grepl("non-integer", wd, fixed = TRUE)))
  check("19.11 capturing the warnings did not muffle them: they are still on the console",
        grepl("warnings", r19d$log, fixed = TRUE))
}
# -- Cox with a monotone-likelihood covariate: a non-finite coefficient fires AW-51
d19m <- utils::read.csv(csv, stringsAsFactors = FALSE)
set.seed(1920)
d19m$sepz <- as.integer(stats::runif(nrow(d19m)) < 0.03)
d19m$status[d19m$sepz == 1L] <- 1L
d19m$futime[d19m$sepz == 1L] <- stats::runif(sum(d19m$sepz == 1L), 0.01, 0.2)
csv19m <- file.path(tmp, "smoke_mono.csv")
utils::write.csv(d19m, csv19m, row.names = FALSE)
r19e <- run("i2_mono", c("--data", shQuote(csv19m), "--exposure", "bmi", "--outcome", "status", "--time", "futime",
                         "--model", "cox", "--model3", "age,sepz", "--model3-rationale", shQuote("m"), "--prefix", "i2e"))
check("19.12 a Cox run with a monotone-likelihood covariate completes", r19e$ok,
      if (!r19e$ok) utils::tail(strsplit(r19e$log, "\n")[[1]], 5) else "")
if (r19e$ok) {
  je <- jdiag(r19e$dir)
  re3 <- if (is.null(je)) NULL else je$records[[3]]
  qe <- read_csv2(r19e$dir, "qc/i2e_qc.csv")
  rowe <- qe[qe$id == "AW-51", ]
  check("19.12 the Model 3 record reports a non-finite coefficient and AW-51 fires without blocking",
        !is.null(re3) && identical(re3$finite_coefficients, FALSE) && nrow(rowe) == 1 && isTRUE(rowe$triggered) && !isTRUE(rowe$blocking))
}
# -- a binary exposure with only categorical covariates: pattern fields are defined
r19c <- run("i2_bin", c("--data", shQuote(csv19base), "--exposure", "male", "--exposure-type", "binary", "--outcome", "dead5",
                        "--model", "logistic", "--model3", "smoke,region", "--model3-rationale", shQuote("cat"), "--prefix", "i2c"))
check("19.10 a binary-exposure logistic run with categorical covariates completes", r19c$ok,
      if (!r19c$ok) utils::tail(strsplit(r19c$log, "\n")[[1]], 5) else "")
if (r19c$ok) {
  jc <- jdiag(r19c$dir)
  rc3 <- if (is.null(jc)) NULL else jc$records[[3]]
  check("19.10 covariate-pattern fields are logicals (not null) when every variable is categorical or binary",
        !is.null(rc3) && is.logical(rc3$all_covariate_patterns_have_events_and_nonevents) &&
          is.logical(rc3$any_covariate_pattern_cell_below10) && is.null(rc3$covariate_pattern_reason))
}

# ------------------------------------------------------------------ done -----
cat("\n")
# Regression: nothing in this suite may leave a stray Rplots.pdf in the launch
# directory (auto-printed grobs/ggplots in Rscript open the default device).
check("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))

cat(sprintf("PASS %d / FAIL %d\n", n_pass, n_fail))
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))
