#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_trend.R end to end on synthetic data and
# check the invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses a synthetic multi-cycle complex-survey dataset generated in-process
# (fixed seed), so the test needs no network and no bundled data file. Exits
# non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_trend.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "trend_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

# Sourced directly (not just via the Rscript subprocess harness below) so a
# few fixes can be asserted at the function level -- audit-resolution.md has
# the full disposition list.
suppressWarnings(suppressPackageStartupMessages(
  source(file.path(here, "..", "scripts", "trend_core.R"))))
# The TR-01..TR-16 guardrail family is pure (no side effects, no fitting), so
# section 22 exercises every rule's trigger condition directly through
# run_qc() in addition to the end-to-end coverage in sections 19-21.
suppressWarnings(suppressPackageStartupMessages(
  source(file.path(here, "..", "scripts", "trend_qc.R"))))
shared_scripts <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
suppressWarnings(suppressPackageStartupMessages(source(file.path(shared_scripts, "report_engine.R"))))
suppressWarnings(suppressPackageStartupMessages(
  source(file.path(here, "..", "scripts", "trend_report.R"))))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
isnull <- function(v) is.null(v) || length(v) == 0 || (length(v) == 1 && is.na(v))
isnum  <- function(v) !isnull(v) && is.finite(suppressWarnings(as.numeric(v)))
fails <- character(0)
check <- function(label, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# ------------------------------------------------------------------- data ----
# 10 synthetic NHANES-style cycles, 1999-2000 through 2017-2020 (which
# exercises the 2017-March 2020 NCHS 3.2/5.2 merge coefficient). True
# prevalence rises steeply then plateaus around 2007, giving a real single
# joinpoint to recover; true mean BMI rises roughly linearly.
set.seed(2026)
cycles <- c("1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008",
           "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2020")
cyc_year <- c(1999.5, 2001.5, 2003.5, 2005.5, 2007.5, 2009.5, 2011.5, 2013.5, 2015.5, 2018.6)
names(cyc_year) <- cycles
n_per <- 900
rows <- vector("list", length(cycles))
for (i in seq_along(cycles)) {
  cy <- cycles[i]; n <- n_per
  age <- pmin(pmax(rnorm(n, 45, 18), 18), 85)
  male <- rbinom(n, 1, 0.49)
  yrmid <- cyc_year[i]
  logit_base <- -1.1 + 0.10 * pmin(yrmid - 1999.5, 8) + 0.01 * pmax(yrmid - 2007.5, 0)
  p <- plogis(logit_base + 0.015 * (age - 45) - 0.15 * male)
  obese <- rbinom(n, 1, p)
  bmi <- 24 + 3.2 * plogis(logit_base) + rnorm(n, 0, 4.5)
  strat <- sample(1:6, n, replace = TRUE); psu <- sample(1:2, n, replace = TRUE)
  w <- runif(n, 0.6, 2.4) * 20000
  rows[[i]] <- data.frame(cycle = cy, age = age, male = male, obese = obese, bmi = bmi,
                          strat = strat, psu = psu, w = w)
}
d <- do.call(rbind, rows)
d$strat_g <- as.integer(factor(paste(d$cycle, d$strat)))
csv <- file.path(tmp, "trend_smoke.csv")
utils::write.csv(d, csv, row.names = FALSE)
cat(sprintf("Test data: n = %d across %d cycles\n\n", nrow(d), length(cycles)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir)
jread <- function(dir, prefix) {
  f <- file.path(dir, paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}

# ------------------------------------------- 1. full pipeline (weighted) -----
cat("1. Full pipeline: binary outcome, weighted, age-standardized, joinpoint\n")
r1 <- run("full", c("--data", shQuote(csv), "--outcome", "obese", "--outcome-type", "binary",
                    "--cycle-var", "cycle", "--covars", "age,male",
                    "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                    "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                    "--age-var", "age", "--lang", "both", "--prefix", "trend"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 5) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("trend_draft.md", "trend_results.json", "trend_age_std_table.csv",
                 "trend_joinpoint_segments.csv", "trend_joinpoint_breakpoints.csv",
                 "trend_aapc.csv", "trend_effect_table.csv", "trend_trend.png",
                 "trend_trend.pdf", "session_info.txt")) {
    check(sprintf("produced %s", want), want %in% f)
  }
  j <- jread(r1$dir, "trend")
  if (!is.null(j)) {
    check("flagged as weighted", isTRUE(j$weighted))
    check("age standardization ran", isTRUE(j$age_standardized))
    check("linear trend P is finite", isnum(j$trend_linear$p))
    check("omnibus df equals k-1", j$trend_omnibus$df == length(j$cycles) - 1,
          sprintf("df=%s, k=%s", j$trend_omnibus$df, length(j$cycles)))
    check("joinpoint applicable with >=4 cycles", isTRUE(j$joinpoint$applicable))
    if (isTRUE(j$joinpoint$applicable) && j$joinpoint$n_breaks > 0) {
      check("AAPC point estimates agree between formulas (same weighted average of slopes)",
            abs(j$joinpoint$aapc_clegg$estimate - j$joinpoint$aapc_muggeo$estimate) < 0.05,
            sprintf("clegg=%.3f muggeo=%.3f", j$joinpoint$aapc_clegg$estimate, j$joinpoint$aapc_muggeo$estimate))
      check("Clegg CI is not inverted",
            j$joinpoint$aapc_clegg$ci_low <= j$joinpoint$aapc_clegg$estimate &&
              j$joinpoint$aapc_clegg$estimate <= j$joinpoint$aapc_clegg$ci_high)
      check("Muggeo CI is not inverted",
            j$joinpoint$aapc_muggeo$ci_low <= j$joinpoint$aapc_muggeo$estimate &&
              j$joinpoint$aapc_muggeo$estimate <= j$joinpoint$aapc_muggeo$ci_high)
    }
  }
  astab <- utils::read.csv(file.path(r1$dir, "trend_age_std_table.csv"))
  check("age-standardized CI never inverted", all(astab$std_lo <= astab$std_hi))
  check("age-standardized estimate sits inside its own CI",
        all(astab$std_est >= astab$std_lo - 1e-8 & astab$std_est <= astab$std_hi + 1e-8))
  check("crude and standardized estimates are both in [0,1] for a binary outcome",
        all(astab$std_est >= 0 & astab$std_est <= 1) && all(astab$crude_est >= 0 & astab$crude_est <= 1))

  if ("trend_joinpoint_segments.csv" %in% f) {
    seg <- utils::read.csv(file.path(r1$dir, "trend_joinpoint_segments.csv"))
    check("segment APC CI never inverted", all(seg$apc_lo <= seg$apc_hi))
    check("segments tile the study period contiguously",
          all(abs(seg$year_end[-nrow(seg)] - seg$year_start[-1]) < 1e-6))
  }

  et <- utils::read.csv(file.path(r1$dir, "trend_effect_table.csv"))
  for (col in c("term", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high",
               "p_value", "n_unweighted", "weighted")) {
    check(sprintf("effect table has canonical column '%s'", col), col %in% names(et))
  }
  check("effect table is not empty", nrow(et) > 0)

  drafttxt <- paste(readLines(file.path(r1$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", drafttxt))
  check("draft never prints 'P = <'", !grepl("P = <", drafttxt))
  check("draft has a bare P (no missing 'P' before an operator)", !grepl("was < 0\\.001", drafttxt))
  check("draft mentions both AAPC formulas by name", grepl("Clegg", drafttxt) && grepl("Muggeo", drafttxt))
  cn_methods_heading <- paste0("## ", "\u65b9\u6cd5\uff08\u4e2d\u6587\uff09")
  cn_results_heading <- paste0("## ", "\u7ed3\u679c\uff08\u4e2d\u6587\uff09")
  cn_methods_text <- "\u672c\u7814\u7a76\u7eb3\u5165"
  cn_results_text <- "\u603b\u4f53\u5448"
  check("lang=both produced UTF-8 Chinese headings and paragraphs",
        grepl(cn_methods_heading, drafttxt, fixed = TRUE) &&
          grepl(cn_results_heading, drafttxt, fixed = TRUE) &&
          grepl(cn_methods_text, drafttxt, fixed = TRUE) &&
          grepl(cn_results_text, drafttxt, fixed = TRUE))
  check("draft cites the standard population source", grepl("standard population", drafttxt))
}

# ------------------------- 1b. TR-15 Chinese reporting regression -----------
cat("\n1b. Chinese results mirror df, alpha and dual-AAPC choices (TR-15)\n")
cn_fixture <- results_cn(
  data.frame(cycle = c("A", "B"), std_est = c(0.20, 0.30)),
  list(k = 6L, linear = list(p = 0.04), omnibus = list(p = 0.03)),
  list(applicable = TRUE, n_breaks = 1L, use_log = TRUE,
       breakpoints = data.frame(year = 2005.5),
       aapc_clegg = list(estimate = 1.1, ci_low = 0.2, ci_high = 2.0),
       aapc_muggeo = list(estimate = 1.1, ci_low = 0.4, ci_high = 1.8)),
  outcome = "Outcome", age_std_used = TRUE, aapc_primary = "muggeo", alpha = 0.10)
df_word <- intToUtf8(c(0x81ea, 0x7531, 0x5ea6))
check("Chinese omnibus df is k-1, not k",
      grepl(paste("5", df_word), cn_fixture, fixed = TRUE) &&
        !grepl(paste("6", df_word), cn_fixture, fixed = TRUE), cn_fixture)
check("Chinese Results reports both named AAPC variance formulas",
      grepl("Muggeo joint delta-method", cn_fixture, fixed = TRUE) &&
        grepl("Clegg 2009", cn_fixture, fixed = TRUE), cn_fixture)
check("Chinese Results honors --aapc-se by placing Muggeo first",
      regexpr("Muggeo", cn_fixture, fixed = TRUE)[1] < regexpr("Clegg", cn_fixture, fixed = TRUE)[1],
      cn_fixture)
check("Chinese Results derives 90% CI from alpha instead of hardcoding 95%",
      grepl("90% CI", cn_fixture, fixed = TRUE) && !grepl("95% CI", cn_fixture, fixed = TRUE),
      cn_fixture)
cn_valid_errors <- cn_results_contract_errors(
  cn_fixture,
  list(k = 6L),
  list(applicable = TRUE, n_breaks = 1L, use_log = TRUE),
  age_std_used = TRUE, aapc_primary = "muggeo", alpha = 0.10)
check("valid Chinese Results passes the rendered TR-15 contract",
      length(cn_valid_errors) == 0L, paste(cn_valid_errors, collapse = ", "))
cn_bad_df <- sub(paste("5", df_word), paste("6", df_word), cn_fixture, fixed = TRUE)
check("rendered TR-15 contract detects a reintroduced omnibus-df error",
      "omnibus_df" %in% cn_results_contract_errors(
        cn_bad_df,
        list(k = 6L),
        list(applicable = TRUE, n_breaks = 1L, use_log = TRUE),
        age_std_used = TRUE, aapc_primary = "muggeo", alpha = 0.10))
cn_bad_formula <- sub("Clegg 2009", "legacy formula", cn_fixture, fixed = TRUE)
check("rendered TR-15 contract detects a missing AAPC formula",
      "dual_aapc_formulas" %in% cn_results_contract_errors(
        cn_bad_formula,
        list(k = 6L),
        list(applicable = TRUE, n_breaks = 1L, use_log = TRUE),
        age_std_used = TRUE, aapc_primary = "muggeo", alpha = 0.10))
cn_bad_ci <- gsub("90% CI", "95% CI", cn_fixture, fixed = TRUE)
check("rendered TR-15 contract detects a hardcoded confidence level",
      "ci_level" %in% cn_results_contract_errors(
        cn_bad_ci,
        list(k = 6L),
        list(applicable = TRUE, n_breaks = 1L, use_log = TRUE),
        age_std_used = TRUE, aapc_primary = "muggeo", alpha = 0.10))

# ---------------------------------------------- 2. unweighted, continuous ----
cat("\n2. Unweighted continuous outcome, no age standardization\n")
r2 <- run("unweighted", c("--data", shQuote(csv), "--outcome", "bmi", "--outcome-type", "continuous",
                          "--cycle-var", "cycle", "--covars", "age,male",
                          "--cycle-weight-map", "1999-2000=2,2001-2002=2", "--prefix", "trend"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 5) else "")
if (r2$ok) {
  j2 <- jread(r2$dir, "trend")
  check("flagged as unweighted", isTRUE(!j2$weighted))
  check("age standardization did not run (no --age-var)", isFALSE(j2$age_standardized) || is.null(j2$age_standardized))
  drafttxt2 <- paste(readLines(file.path(r2$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Methods discloses the analysis was unweighted", grepl("unweighted", drafttxt2))
}

# --------------------------------------------- 3. too few cycles fallback ----
cat("\n3. Fewer than 4 cycles: joinpoint must be skipped, not crash\n")
d_few <- d[d$cycle %in% cycles[1:3], ]
csv_few <- file.path(tmp, "trend_few.csv")
utils::write.csv(d_few, csv_few, row.names = FALSE)
r3 <- run("few", c("--data", shQuote(csv_few), "--outcome", "obese", "--cycle-var", "cycle",
                   "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                   "--cycle-weight-map", "1999-2000=2,2001-2002=2", "--prefix", "trend"))
check("runs without error on 3 cycles", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 5) else "")
if (r3$ok) {
  check("no joinpoint segment file produced", !("trend_joinpoint_segments.csv" %in% files_in(r3$dir)))
  j3 <- jread(r3$dir, "trend")
  check("joinpoint flagged not applicable", isFALSE(j3$joinpoint$applicable))
}

# ------------------------------------- 4. 2017-March 2020 hard stop (S7 #3) --
cat("\n4. The 2019-March 2020 partial-cycle guard fires even without --weights\n")
d_bad <- d
d_bad$cycle[d_bad$cycle == "2017-2020"] <- "2019-2020"
csv_bad <- file.path(tmp, "trend_bad_cycle.csv")
utils::write.csv(d_bad, csv_bad, row.names = FALSE)
r4 <- run("bad_cycle", c("--data", shQuote(csv_bad), "--outcome", "obese", "--cycle-var", "cycle"))
check("rejected with the shared MS_CYCLE_FORBIDDEN_SPLIT error",
      !r4$ok && grepl("MS_CYCLE_FORBIDDEN_SPLIT", r4$log))

# ------------------------------------------------------ 5. guardrail: args ---
cat("\n5. Missing required arguments are rejected with a named error\n")
r5 <- run("missing_args", c("--data", shQuote(csv), "--outcome", "obese"))
check("missing --cycle-var is rejected", !r5$ok && grepl("MS_INVALID_PARAMETER", r5$log))

r6 <- run("bad_col", c("--data", shQuote(csv), "--outcome", "not_a_column", "--cycle-var", "cycle"))
check("unknown outcome column is rejected", !r6$ok && grepl("MS_MISSING_COLUMNS", r6$log))

# ---------------------------------------------- 6. B1: the 85+ age group -----
cat("\n6. assign_age_group() can reach the open-ended 85+ group (B1)\n")
ag <- as.character(assign_age_group(c(0, 17, 18, 84, 84.9, 85, 90, 120)))
check("85+ is reachable at all", "85+" %in% ag)
check("ages >= 85 all map to 85+, not 80-84",
      identical(ag[6:8], c("85+", "85+", "85+")))
check("age 84.9 still maps to 80-84 (boundary is exactly 85)", identical(ag[5], "80-84"))
check("a negative/below-range age clamps to the first group, not NA",
      !is.na(as.character(assign_age_group(-5))))

# ------------------------------------------- 7. B2/B3: --age-std off is honest -
cat("\n7. --age-std off reports crude estimates, not standardized ones (B2/B3)\n")
r7 <- run("age_std_off", c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle",
                           "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                           "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                           "--age-var", "age", "--age-std", "off", "--prefix", "trend"))
check("runs without error", r7$ok, if (!r7$ok) utils::tail(strsplit(r7$log, "\n")[[1]], 5) else "")
if (r7$ok) {
  astab7 <- utils::read.csv(file.path(r7$dir, "trend_age_std_table.csv"))
  check("std_est equals crude_est everywhere when --age-std off",
        isTRUE(all.equal(astab7$std_est, astab7$crude_est)))
  j7 <- jread(r7$dir, "trend")
  check("age_standardized is FALSE in the JSON", isFALSE(j7$age_standardized))
  drafttxt7 <- paste(readLines(file.path(r7$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Results says 'crude weighted', not 'age-standardized'",
        grepl("crude weighted prevalence", drafttxt7) && !grepl("age-standardized prevalence", drafttxt7))
  check("figure legend says 'crude weighted estimates'", grepl("crude weighted estimates", drafttxt7))
}

# ------------------------------------------------- 8. B4: --alpha validation -
cat("\n8. --alpha is validated, and its CI label is derived, not hardcoded (B4)\n")
for (bad in c("1.5", "abc", "0", "-0.05", "")) {
  rb <- run(paste0("alpha_bad_", make.names(bad)),
           c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle", "--alpha", bad))
  check(sprintf("--alpha %s is rejected", shQuote(bad)), !rb$ok && grepl("MS_INVALID_PARAMETER", rb$log))
}
r8 <- run("alpha_90", c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle",
                        "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                        "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                        "--age-var", "age", "--alpha", "0.10", "--prefix", "trend"))
check("runs without error", r8$ok, if (!r8$ok) utils::tail(strsplit(r8$log, "\n")[[1]], 5) else "")
if (r8$ok) {
  drafttxt8 <- paste(readLines(file.path(r8$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft labels intervals '90% CI', not '95% CI'",
        grepl("90% CI", drafttxt8) && !grepl("95% CI", drafttxt8))
  et8 <- utils::read.csv(file.path(r8$dir, "trend_effect_table.csv"))
  check("effect table ci_level reflects --alpha (0.90), not the schema default (0.95)",
        all(abs(et8$ci_level - 0.90) < 1e-9))
}

# ------------------------------------------ 9. B5: NSE column-name shadowing -
cat("\n9. a data column literally named 'cyc' does not shadow the cycle loop (B5)\n")
d_shadow <- d; d_shadow$cyc <- d_shadow$cycle
csv_shadow <- file.path(tmp, "trend_shadow.csv"); utils::write.csv(d_shadow, csv_shadow, row.names = FALSE)
r9 <- run("shadow", c("--data", shQuote(csv_shadow), "--outcome", "obese", "--cycle-var", "cycle",
                      "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                      "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                      "--age-var", "age", "--prefix", "trend"))
check("runs without error", r9$ok, if (!r9$ok) utils::tail(strsplit(r9$log, "\n")[[1]], 5) else "")
if (r9$ok) {
  astab9 <- utils::read.csv(file.path(r9$dir, "trend_age_std_table.csv"))
  check("std_est is not flat/pooled despite a column named 'cyc' in the data",
        diff(range(astab9$std_est)) > 0.02,
        sprintf("range = %.4f", diff(range(astab9$std_est))))
}

# ------------------------------------- 10. B6: --strata-var without --age-var -
cat("\n10. --strata-var without --age-var draws each panel from its own stratum, not the pooled data (B6)\n")
r10 <- run("strata_no_age", c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle",
                              "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                              "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                              "--strata-var", "male", "--prefix", "trend"))
check("runs without error", r10$ok, if (!r10$ok) utils::tail(strsplit(r10$log, "\n")[[1]], 5) else "")
if (r10$ok) {
  check("produced trend_trend_stratified.png", "trend_trend_stratified.png" %in% files_in(r10$dir))
  segf <- file.path(r10$dir, "trend_joinpoint_segments_by_male.csv")
  if (file.exists(segf)) {
    segs10 <- utils::read.csv(segf)
    check("more than one stratum level appears in the per-stratum segment table",
          length(unique(segs10$male)) > 1)
    by_level <- split(segs10$apc, segs10$male)
    check("segment APCs differ between stratum levels (not the fabricated pooled-for-every-panel bug)",
          length(by_level) < 2 || !isTRUE(all.equal(sort(by_level[[1]]), sort(by_level[[2]]))))
  }
  j10 <- jread(r10$dir, "trend")
  check("_results.json discloses the stratification (strata_var, levels, per_level)",
        !is.null(j10$stratified) && identical(j10$stratified$strata_var, "male") && length(j10$stratified$levels) >= 2)
  drafttxt10 <- paste(readLines(file.path(r10$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft names the stratification variable in a dedicated stratified legend",
        grepl("stratified by male", drafttxt10))
}

# ------------------------------------------- 11. B7: plain 4-digit-year codes -
cat("\n11. plain 4-digit-year cycle codes run, weighted and unweighted (B7)\n")
set.seed(11)
years <- 2013:2020
rows11 <- lapply(years, function(y) data.frame(
  yr = y, outc = rbinom(200, 1, plogis(-1 + 0.06 * (y - 2013))), w = stats::runif(200, 0.8, 1.2)))
d11 <- do.call(rbind, rows11)
csv11 <- file.path(tmp, "trend_plainyear.csv"); utils::write.csv(d11, csv11, row.names = FALSE)
r11u <- run("plainyear_unweighted", c("--data", shQuote(csv11), "--outcome", "outc", "--cycle-var", "yr", "--prefix", "trend"))
check("unweighted plain-year run succeeds", r11u$ok, if (!r11u$ok) utils::tail(strsplit(r11u$log, "\n")[[1]], 5) else "")
r11w <- run("plainyear_weighted", c("--data", shQuote(csv11), "--outcome", "outc", "--cycle-var", "yr", "--weights", "w", "--prefix", "trend"))
check("weighted plain-year run succeeds (used to abort with MS_CYCLE_SPAN_UNKNOWN)", r11w$ok,
      if (!r11w$ok) utils::tail(strsplit(r11w$log, "\n")[[1]], 5) else "")
check("weighted plain-year run logged the auto-default-span NOTE", r11w$ok && grepl("defaulting each to a 1-year", r11w$log))

# --------------------------------------- 12. B8: raw-scale AAPC indexing -----
cat("\n12. raw-scale (non-positive) joinpoint AAPC is not mis-indexed (B8)\n")
set.seed(12)
years12 <- seq(1999.5, by = 2, length.out = 9)
rows12 <- lapply(seq_along(years12), function(i) {
  t <- years12[i] - 1999.5
  mu <- -3 + 0.9 * pmin(t, 8) + 0.05 * pmax(t - 8, 0)
  data.frame(cycle = sprintf("%d-%d", floor(years12[i] - 0.5), floor(years12[i] - 0.5) + 1),
            score = mu + stats::rnorm(150, 0, 0.4), w = stats::runif(150, 0.8, 1.2))
})
d12 <- do.call(rbind, rows12)
csv12 <- file.path(tmp, "trend_rawscale.csv"); utils::write.csv(d12, csv12, row.names = FALSE)
r12 <- run("rawscale", c("--data", shQuote(csv12), "--outcome", "score", "--cycle-var", "cycle", "--weights", "w",
                        "--cycle-weight-map", paste(sprintf("%s=2", unique(d12$cycle)), collapse = ","), "--prefix", "trend"))
check("runs without error", r12$ok, if (!r12$ok) utils::tail(strsplit(r12$log, "\n")[[1]], 5) else "")
if (r12$ok) {
  aapc12 <- utils::read.csv(file.path(r12$dir, "trend_aapc.csv"))
  if (nrow(aapc12)) {
    check("raw-scale AAPC estimate sits inside its own reported CI (was: CI held the SE, not the bound)",
          all(aapc12$ci_low <= aapc12$aapc_estimate + 1e-9 & aapc12$aapc_estimate - 1e-9 <= aapc12$ci_high),
          paste(utils::capture.output(print(aapc12)), collapse = " | "))
    check("aapc.csv discloses the raw (non-percent) scale", all(aapc12$scale == "raw_units_per_year"))
  }
  drafttxt12 <- paste(readLines(file.path(r12$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft never attaches a percent sign directly to a raw-scale (units-per-year) trend value",
        !grepl("[0-9]%\\s*per year", drafttxt12), drafttxt12)
}

# --------------------- 13. M1: segment CI and P value share one distribution -
cat("\n13. joinpoint segment CI and P value agree on significance (M1, scanned)\n")
set.seed(13)
m1_mismatch <- 0L; m1_total <- 0L
for (rep in seq_len(60)) {
  n <- sample(8:14, 1)
  yr <- seq(1999.5, by = 2, length.out = n)
  y <- exp(cumsum(stats::rnorm(n, 0.05, 0.15)))
  se <- abs(stats::rnorm(n, 0.03, 0.01)) * y
  jpm <- tryCatch(run_joinpoint(yr, y, se, alpha = 0.05), error = function(e) NULL)
  if (is.null(jpm) || !isTRUE(jpm$applicable) || is.null(jpm$segments)) next
  seg <- jpm$segments
  for (i in seq_len(nrow(seg))) {
    m1_total <- m1_total + 1L
    ci_excl <- (seg$apc_lo[i] > 0) || (seg$apc_hi[i] < 0)
    p_sig <- seg$p_value[i] < 0.05
    if (!identical(ci_excl, p_sig)) m1_mismatch <- m1_mismatch + 1L
  }
}
check("at least some segments were produced by the scan", m1_total > 0)
check("CI-excludes-0 and P<0.05 never disagree for a segment",
      m1_mismatch == 0L, sprintf("%d/%d mismatched", m1_mismatch, m1_total))

# --------------------------- 14. M2: joinpoint.reason distinguishes causes ---
cat("\n14. joinpoint.reason distinguishes 'BIC picked 0' from 'CI not estimable' (M2)\n")
yr14 <- seq(1999.5, by = 2, length.out = 8)
# run_joinpoint() fits on the LOG scale whenever every estimate is positive
# (the usual case), so the series must be exactly linear in log-space --
# not merely linear in y itself, which is NOT log-linear and gave the
# fitter genuine (if mild) curvature to find, a test-design bug rather than
# a production one.
y14 <- exp(2 + 0.05 * (seq_along(yr14) - 1))
jp14 <- run_joinpoint(yr14, y14, rep(0.01, length(yr14)) * y14, alpha = 0.05)
check("a perfectly linear series gives the BIC-selected-zero reason, not the CI-not-estimable one",
      isTRUE(jp14$applicable) && jp14$n_breaks == 0L && grepl("BIC selected 0", jp14$reason %||% ""),
      jp14$reason %||% "<no reason>")
check("the old, imprecise CI-not-estimable text is not used for this case",
      !grepl("no breakpoint could be fit with an estimable confidence interval", jp14$reason %||% ""))

# ------------------------- 15. M3: the quadratic (curvature) term is reported -
cat("\n15. the orthogonal-polynomial curvature term reaches the outputs, not just Methods prose (M3)\n")
r15 <- run("polyquad", c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle",
                         "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                         "--cycle-weight-map", "1999-2000=2,2001-2002=2", "--prefix", "trend"))
check("runs without error", r15$ok, if (!r15$ok) utils::tail(strsplit(r15$log, "\n")[[1]], 5) else "")
if (r15$ok) {
  j15 <- jread(r15$dir, "trend")
  check("_results.json has a trend_poly_quadratic block with a finite P value",
        !is.null(j15$trend_poly_quadratic) && isnum(j15$trend_poly_quadratic$p))
  et15 <- utils::read.csv(file.path(r15$dir, "trend_effect_table.csv"))
  check("effect table has a trend_poly_quadratic row", "trend_poly_quadratic" %in% et15$analysis_id)
  drafttxt15 <- paste(readLines(file.path(r15$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Results prose reports the curvature term, not just Methods describing it",
        grepl("[Qq]uadratic \\(curvature\\) term beyond the linear trend was", drafttxt15))
}

# ----------------------- 16. M4: renormalization is disclosed in prose -------
cat("\n16. renormalized age-standardization is disclosed in the drafted Methods (M4)\n")
# The main synthetic dataset's age range (18-85) never spans the youngest
# standard-population groups, so age standardization on it is always
# renormalized -- reuse run 1's output rather than building another dataset.
if (r1$ok) {
  j1 <- jread(r1$dir, "trend")
  check("age_std_info.renormalized is TRUE for this dataset's age range", isTRUE(j1$age_std_info$renormalized))
  check("age_std_info.n_used is less than the full 19 groups", isnum(j1$age_std_info$n_used) && j1$age_std_info$n_used < 19)
  drafttxt1 <- paste(readLines(file.path(r1$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Methods prose says the weights were renormalized (not just the CSV footnote)",
        grepl("renormalized", drafttxt1) && grepl("not directly comparable", drafttxt1))
}

# --------------------- 17. M5: trend test and standardized series agree on N -
cat("\n17. the trend test and the age-standardized series share one complete-case domain (M5)\n")
d17 <- d; set.seed(17); d17$male[sample(seq_len(nrow(d17)), 900)] <- NA
csv17 <- file.path(tmp, "trend_missing.csv"); utils::write.csv(d17, csv17, row.names = FALSE)
r17 <- run("missingcc", c("--data", shQuote(csv17), "--outcome", "obese", "--cycle-var", "cycle",
                         "--covars", "age,male",
                         "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                         "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                         "--age-var", "age", "--prefix", "trend"))
check("runs without error", r17$ok, if (!r17$ok) utils::tail(strsplit(r17$log, "\n")[[1]], 5) else "")
if (r17$ok) {
  j17 <- jread(r17$dir, "trend")
  check("n_analytic is smaller than n_rows when covariates have missing data",
        isnum(j17$n_analytic) && isnum(j17$n_rows) && j17$n_analytic < j17$n_rows)
  astab17 <- utils::read.csv(file.path(r17$dir, "trend_age_std_table.csv"))
  check("age_std_table.csv carries a per-cycle N column now", "n_unweighted" %in% names(astab17))
  check("the age-standardized series' total N matches the harmonized complete-case N, not the raw row count",
        sum(astab17$n_unweighted) == j17$n_analytic)
  drafttxt17 <- paste(readLines(file.path(r17$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Methods discloses the complete-case exclusion (missing_data_statement)",
        grepl("were excluded under a complete-case approach", drafttxt17))
}

# --------------- 18. Reporting-quality fixes (P for trend, labels, etc.) -----
cat("\n18. reporting-quality fixes: 'P for trend', labels, no machine artefacts\n")
r18 <- run("labels", c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle",
                       "--covars", "age,male",
                       "--weights", "w", "--svy-strata", "strat_g", "--svy-psu", "psu",
                       "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                       "--age-var", "age", "--outcome-label", "obesity",
                       "--covar-labels", "age=age,male=sex", "--prefix", "trend"))
check("runs without error", r18$ok, if (!r18$ok) utils::tail(strsplit(r18$log, "\n")[[1]], 5) else "")
if (r18$ok) {
  drafttxt18 <- paste(readLines(file.path(r18$dir, "trend_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft uses the field's conventional 'P for trend' idiom",
        grepl("P for trend", drafttxt18))
  check("--outcome-label is used in prose instead of the raw column name",
        grepl("obesity", drafttxt18))
  check("--covar-labels remaps 'male' to 'sex' in prose", grepl("adjusted for age and sex", drafttxt18))
  check("raw covariate column name 'male' does not leak into prose once labelled",
        !grepl("adjusted for age, male", drafttxt18) && !grepl("adjusted for age, male\\.", drafttxt18))
  check("no literal unfilled '(s)' placeholder anywhere in the draft", !grepl("\\(s\\)", drafttxt18))
  check("prose uses 'joinpoint', not 'breakpoint', for the estimated year(s)",
        grepl("identified [0-9]+ joinpoint", drafttxt18))
  check("the linear trend is never described with fmt_direction_word's 'was higher/lower' idiom",
        !grepl("trend across cycles was (higher|lower)", drafttxt18))
  check("cycle table renders as a compact markdown table, not a raw print() dump",
        grepl("\\| Cycle \\|", drafttxt18) && !grepl("n_age_groups_used", drafttxt18))
}

# ------------------------------ 19. QC guardrail report: wiring and schema ---
cat("\n19. QC guardrail report is written, has the documented schema, and never blocks\n")
qc_read <- function(dir, prefix = "trend") {
  f <- file.path(dir, "qc", paste0(prefix, "_qc.csv"))
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE)
}
qc_md <- function(dir, prefix = "trend") {
  f <- file.path(dir, "qc", paste0(prefix, "_qc.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}
qc_trig <- function(q, id) !is.null(q) && isTRUE(q$triggered[match(id, q$id)])
if (r1$ok) {
  check("produced qc/trend_qc.csv", file.exists(file.path(r1$dir, "qc", "trend_qc.csv")))
  check("produced qc/trend_qc.md", file.exists(file.path(r1$dir, "qc", "trend_qc.md")))
  q1 <- qc_read(r1$dir)
  check("QC report has exactly one row per rule (16)", !is.null(q1) && nrow(q1) == 16,
        if (is.null(q1)) "no file" else sprintf("nrow=%d", nrow(q1)))
  if (!is.null(q1)) {
    check("QC ids are TR-01 .. TR-16, in order", identical(q1$id, sprintf("TR-%02d", 1:16)))
    for (col in c("id", "severity", "triggered", "blocking", "metric", "threshold",
                 "message", "suggested_action")) {
      check(sprintf("QC csv has documented column '%s'", col), col %in% names(q1))
    }
    check("no QC rule blocks (this module has no --force flag; QC is additive)", all(!q1$blocking))
    check("every QC severity is high/medium/low", all(q1$severity %in% c("high", "medium", "low")))
    check("every QC row carries a non-empty message", all(nzchar(q1$message)))
    check("every triggered QC row carries a suggested action",
          all(nzchar(q1$suggested_action[q1$triggered])))
    # Deterministic on this dataset: age range 18-85 never spans the youngest
    # standard groups (same fact section 16 asserts), and --lang both was given.
    check("TR-03 fires: this dataset's age range forces standard-population renormalization",
          qc_trig(q1, "TR-03"))
    check("TR-15 does not fire: rendered Chinese draft passes its repaired contract",
          !qc_trig(q1, "TR-15"))
    check("TR-11 does not fire when --outcome-type was supplied explicitly", !qc_trig(q1, "TR-11"))
    check("TR-12 does not fire when every supplied flag is read", !qc_trig(q1, "TR-12"))
    check("TR-10 does not fire: one complete-case domain drives every product", !qc_trig(q1, "TR-10"))
    check("TR-09 does not fire: segment CI and P share one reference distribution", !qc_trig(q1, "TR-09"))
    check("TR-02 does not fire on an age-standardized run", !qc_trig(q1, "TR-02"))
  }
  md1 <- qc_md(r1$dir)
  check("QC markdown names all 16 rules",
        all(vapply(sprintf("TR-%02d", 1:16), function(i) grepl(i, md1, fixed = TRUE), logical(1))))
  check("QC markdown points at the provenance file", grepl("references/qc-rules.md", md1, fixed = TRUE))
  check("QC markdown states that nothing blocks", grepl("blocking", md1, fixed = TRUE))
  check("QC markdown gives a What-to-do line for a triggered rule", grepl("What to do:", md1, fixed = TRUE))
  check("engine console announced the QC report", grepl("QC guardrail:", r1$log, fixed = TRUE))
}

# ------------------------------------ 20. clean data must trigger NO rule ----
cat("\n20. clean, fully specified data triggers zero QC rules\n")
set.seed(20)
cyc20 <- c("2003-2004", "2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014")
rows20 <- lapply(seq_along(cyc20), function(i) {
  n <- 1200
  age <- stats::runif(n, 0, 95)
  data.frame(cycle = cyc20[i], age = age,
             score = 10 + 0.30 * i + 0.01 * age + stats::rnorm(n, 0, 1),
             stringsAsFactors = FALSE)
})
d20 <- do.call(rbind, rows20)
csv20 <- file.path(tmp, "trend_clean.csv"); utils::write.csv(d20, csv20, row.names = FALSE)
# Every rule's trigger condition is absent by construction: the age range spans
# all 19 standard groups (no TR-03), standardization is on (no TR-02), the
# outcome type is stated (no TR-11), every flag is read (no TR-12), the trend
# is monotone so linear and omnibus agree (no TR-01), and --joinpoint no means
# the joinpoint rules have nothing to evaluate.
r20 <- run("clean", c("--data", shQuote(csv20), "--outcome", "score", "--outcome-type", "continuous",
                      "--cycle-var", "cycle", "--age-var", "age", "--joinpoint", "no", "--prefix", "trend"))
check("runs without error", r20$ok, if (!r20$ok) utils::tail(strsplit(r20$log, "\n")[[1]], 5) else "")
if (r20$ok) {
  q20 <- qc_read(r20$dir)
  check("zero QC rules trigger on clean data",
        !is.null(q20) && sum(q20$triggered) == 0,
        if (is.null(q20)) "no qc file" else paste(q20$id[q20$triggered], collapse = ", "))
  check("the clean run's QC markdown reports 0 of 16", grepl("0 of 16 rules triggered", qc_md(r20$dir), fixed = TRUE))
}

# ---------------------------- 21. end-to-end trigger cases for single rules --
cat("\n21. individual QC rules fire end to end on the data conditions they describe\n")
if (r2$ok) {
  check("TR-02 fires on a run with no age standardization (SKILL.md Hard rule 2)",
        qc_trig(qc_read(r2$dir), "TR-02"))
}
if (r12$ok) {
  check("TR-08 fires on the raw-scale (non-positive estimate) joinpoint fallback",
        qc_trig(qc_read(r12$dir), "TR-08"))
}
if (r10$ok && file.exists(file.path(r10$dir, "trend_joinpoint_segments_by_male.csv"))) {
  check("TR-13 fires when two --strata-var levels each got their own joinpoint run",
        qc_trig(qc_read(r10$dir), "TR-13"))
}
# TR-12: an unread flag ('--age_var' with an underscore) is accepted silently,
# and its documented consequence -- an entire run with no age standardization
# -- shows up as TR-02 (tests/audit-findings.md MINOR 1).
r21a <- run("qc_unknown_flag", c("--data", shQuote(csv), "--outcome", "obese", "--cycle-var", "cycle",
                                 "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                                 "--age_var", "age", "--prefix", "trend"))
check("runs without error (the typo'd flag is still not fatal)", r21a$ok,
      if (!r21a$ok) utils::tail(strsplit(r21a$log, "\n")[[1]], 5) else "")
if (r21a$ok) {
  q21a <- qc_read(r21a$dir)
  check("TR-12 fires and names the unread flag",
        qc_trig(q21a, "TR-12") && grepl("age_var", q21a$message[match("TR-12", q21a$id)], fixed = TRUE))
  check("TR-02 also fires: the typo silently produced an unstandardized run", qc_trig(q21a, "TR-02"))
}
# TR-11: a 1/2-coded binary outcome with no --outcome-type (audit MINOR 11).
set.seed(21)
d21 <- do.call(rbind, lapply(1:6, function(i) data.frame(
  cycle = sprintf("%d-%d", 2001 + 2 * i, 2002 + 2 * i),
  y12 = 1 + stats::rbinom(300, 1, 0.30 + 0.02 * i), stringsAsFactors = FALSE)))
csv21 <- file.path(tmp, "trend_onetwo.csv"); utils::write.csv(d21, csv21, row.names = FALSE)
r21b <- run("qc_onetwo", c("--data", shQuote(csv21), "--outcome", "y12", "--cycle-var", "cycle", "--prefix", "trend"))
check("runs without error", r21b$ok, if (!r21b$ok) utils::tail(strsplit(r21b$log, "\n")[[1]], 5) else "")
if (r21b$ok) {
  check("TR-11 fires on a 2-level outcome silently auto-typed continuous",
        qc_trig(qc_read(r21b$dir), "TR-11"))
}
# TR-14: plain-year codes take the auto 1-year span, but the rounds are not
# evenly spaced (troubleshooting.md's plain-year entry).
set.seed(214)
yr14t <- c(2013, 2014, 2015, 2017, 2018, 2019)
d21c <- do.call(rbind, lapply(yr14t, function(y) data.frame(
  yr = y, outc = stats::rbinom(250, 1, plogis(-1 + 0.05 * (y - 2013))),
  w = stats::runif(250, 0.8, 1.2))))
csv21c <- file.path(tmp, "trend_gapyear.csv"); utils::write.csv(d21c, csv21c, row.names = FALSE)
r21c <- run("qc_gapyear", c("--data", shQuote(csv21c), "--outcome", "outc", "--cycle-var", "yr",
                            "--weights", "w", "--prefix", "trend"))
check("runs without error", r21c$ok, if (!r21c$ok) utils::tail(strsplit(r21c$log, "\n")[[1]], 5) else "")
if (r21c$ok) {
  check("TR-14 fires when auto 1-year spans meet an unevenly spaced series",
        qc_trig(qc_read(r21c$dir), "TR-14"))
}
# TR-16: joinpoint explicitly requested below the real 6-cycle floor
# (audit MINOR 2: SKILL.md and --help both say >=4, the code says >=6).
r21d <- run("qc_shortjp", c("--data", shQuote(csv_few), "--outcome", "obese", "--cycle-var", "cycle",
                            "--cycle-weight-map", "1999-2000=2,2001-2002=2",
                            "--joinpoint", "yes", "--prefix", "trend"))
check("runs without error", r21d$ok, if (!r21d$ok) utils::tail(strsplit(r21d$log, "\n")[[1]], 5) else "")
if (r21d$ok) {
  check("TR-16 fires when joinpoint is requested below the 6-cycle floor",
        qc_trig(qc_read(r21d$dir), "TR-16"))
}

# --------------------- 22. constructed trigger case for every rule (unit) ----
cat("\n22. every TR-01..TR-16 rule has a constructed trigger case (run_qc unit level)\n")
yrs_u <- seq(1999.5, by = 2, length.out = 10)      # 1999.5 .. 2017.5, spacing 2
fires <- function(id, ctx) {
  q <- run_qc(ctx)
  isTRUE(q$triggered[match(id, q$id)])
}
q_empty <- run_qc(list())
check("run_qc() on an empty context returns all 16 rows without erroring",
      is.data.frame(q_empty) && nrow(q_empty) == 16 && identical(q_empty$id, sprintf("TR-%02d", 1:16)))
check("TR-01 fires on a discordant linear/omnibus pair (S1.2's signature)",
      fires("TR-01", list(alpha = 0.05, tt = list(k = 10, discordant = TRUE,
                                                  linear = list(p = 0.585), omnibus = list(p = 1e-9)))))
check("TR-01 does not fire when the two tests agree",
      !fires("TR-01", list(alpha = 0.05, tt = list(k = 10, discordant = FALSE,
                                                   linear = list(p = 1e-9), omnibus = list(p = 1e-9)))))
check("TR-02 fires when no age standardization was performed",
      fires("TR-02", list(age_std_used = FALSE)))
check("TR-03 fires when the standard-population weights were renormalized",
      fires("TR-03", list(age_std_used = TRUE,
                          age_std_info = list(renormalized = TRUE, n_used = 15, n_total = 19))))
check("TR-04 fires on a joinpoint with a NaN confidence interval (S3.2's silent failure)",
      fires("TR-04", list(run_jp = TRUE, year_mid = yrs_u,
                          jp = list(applicable = TRUE, n_breaks = 1L,
                                    breakpoints = data.frame(breakpoint = 1L, year = 2005.5,
                                                             ci_low = NaN, ci_high = NaN)))))
check("TR-04 also fires when the engine backed off because every CI was non-estimable",
      fires("TR-04", list(run_jp = TRUE, jp = list(applicable = TRUE, n_breaks = 0L,
        reason = "a breakpoint was fit at every candidate count tried, but its confidence interval was not estimable (NaN); reporting the linear trend only."))))
jp05 <- list(applicable = TRUE, n_breaks = 2L,
             breakpoints = data.frame(breakpoint = 1:2, year = c(2005.5, 2015.5),
                                      ci_low = c(2004.9, 2011.62), ci_high = c(2006.1, 2019.38)))
check("TR-05 fires on the acceptance report's own 2011.62-2019.38 breakpoint interval",
      fires("TR-05", list(jp = jp05, year_mid = yrs_u)))
check("TR-05 records the observed width against the two-cycle-spacing threshold",
      { q <- run_qc(list(jp = jp05, year_mid = yrs_u)); i <- match("TR-05", q$id)
        abs(q$metric[i] - 7.76) < 1e-6 && abs(q$threshold[i] - 4) < 1e-9 })
check("TR-05 does not fire on a joinpoint interval inside one cycle either side",
      !fires("TR-05", list(year_mid = yrs_u, jp = list(applicable = TRUE, n_breaks = 1L,
        breakpoints = data.frame(breakpoint = 1L, year = 2006.3, ci_low = 2005.6, ci_high = 2007.0)))))
check("TR-06 fires on segmented's 'outdistanced' instability warning",
      fires("TR-06", list(year_mid = yrs_u,
                          jp_warnings = "Breakpoint estimate(s) outdistanced to allow finite estimates and st.errs",
                          jp = list(applicable = TRUE, n_breaks = 1L,
                                    breakpoints = data.frame(breakpoint = 1L, year = 2006.3,
                                                             ci_low = 2005.6, ci_high = 2007.0)))))
check("TR-06 also fires when a joinpoint is pinned exactly onto an observed cycle mid-year",
      fires("TR-06", list(year_mid = yrs_u,
                          jp = list(applicable = TRUE, n_breaks = 1L,
                                    breakpoints = data.frame(breakpoint = 1L, year = 2005.5,
                                                             ci_low = 2004.6, ci_high = 2006.4)))))
check("TR-07 fires when the two AAPC point estimates disagree beyond rounding",
      fires("TR-07", list(jp = list(applicable = TRUE, n_breaks = 1L,
                                    aapc_clegg = list(estimate = 3.4), aapc_muggeo = list(estimate = 5.1)))))
check("TR-07 fires when only one AAPC formula is available (Hard rule 4)",
      fires("TR-07", list(jp = list(applicable = TRUE, n_breaks = 1L,
                                    aapc_clegg = list(estimate = 3.4), aapc_muggeo = NULL))))
check("TR-07 does not fire when the two point estimates agree",
      !fires("TR-07", list(jp = list(applicable = TRUE, n_breaks = 1L,
                                     aapc_clegg = list(estimate = 3.408), aapc_muggeo = list(estimate = 3.408)))))
check("TR-08 fires on the raw-scale joinpoint fallback",
      fires("TR-08", list(jp = list(applicable = TRUE, n_breaks = 1L, use_log = FALSE))))
check("TR-09 fires when a segment's CI and P disagree about significance (M1's defect)",
      fires("TR-09", list(alpha = 0.05, jp = list(applicable = TRUE, n_breaks = 1L,
        segments = data.frame(segment = 1L, apc = 1.2, apc_lo = 0.5, apc_hi = 1.9, p_value = 0.20)))))
check("TR-09 does not fire when they agree",
      !fires("TR-09", list(alpha = 0.05, jp = list(applicable = TRUE, n_breaks = 1L,
        segments = data.frame(segment = 1L, apc = 1.2, apc_lo = 0.5, apc_hi = 1.9, p_value = 0.004)))))
check("TR-10 fires when the plotted series and the trend test disagree on N (M5's 7500 vs 9000)",
      fires("TR-10", list(astab = data.frame(n_unweighted = c(4500, 4500)), n_analytic = 7500)))
check("TR-11 fires on a 2-level outcome auto-typed continuous",
      fires("TR-11", list(outcome_n_levels = 2, outcome_type_given = FALSE, outcome_type = "continuous")))
check("TR-12 fires on an unread command-line flag",
      fires("TR-12", list(unknown_flags = "age_var")))
check("TR-13 fires when two strata levels each got their own joinpoint run",
      fires("TR-13", list(strata_var = "male", strata_levels = c("0", "1"),
                          panel_jp = list(list(applicable = TRUE, n_breaks = 1L),
                                          list(applicable = TRUE, n_breaks = 2L)))))
check("TR-14 fires on auto 1-year spans over an unevenly spaced series",
      fires("TR-14", list(auto_span_codes = c("2013", "2014", "2016"), year_mid = c(2013, 2014, 2016))))
check("TR-14 does not fire when the auto-spanned rounds are evenly spaced",
      !fires("TR-14", list(auto_span_codes = c("2013", "2014", "2015"), year_mid = c(2013, 2014, 2015))))
check("TR-15 fires on a failed rendered Chinese contract",
      fires("TR-15", list(lang = "cn", cn_contract_evaluated = TRUE,
                           cn_contract_errors = "dual_aapc_formulas")))
check("TR-15 does not fire when rendered Chinese output passes the contract",
      !fires("TR-15", list(lang = "both", cn_contract_evaluated = TRUE,
                            cn_contract_errors = character())))
check("TR-15 does not fire for an English-only run", !fires("TR-15", list(lang = "en")))
check("TR-16 fires when joinpoint is requested below the 6-cycle floor",
      fires("TR-16", list(run_jp = TRUE, n_cycles = 5)))
check("TR-16 does not fire at or above 6 cycles",
      !fires("TR-16", list(run_jp = TRUE, n_cycles = 6)))
check("an undocumented rule code is refused by the row constructor",
      inherits(tryCatch(.tr_row("TR-99", "high", TRUE, "x"), error = function(e) e), "error"))
check("an undocumented severity is refused by the row constructor",
      inherits(tryCatch(.tr_row("TR-01", "critical", TRUE, "x"), error = function(e) e), "error"))
check("render_qc_md() renders a full report without erroring",
      { l <- render_qc_md(run_qc(list())); is.character(l) && length(l) > 16 })

# ------------- 23. fable audit T1/T2: standardized SE, crude CIs, t-based CIs -
cat("\n23. standardized SE uses the full covariance; crude CIs are Korn-Graubard / t; trend CIs use t (T1/T2)\n")
ref_des <- survey::svydesign(ids = ~psu, strata = ~strat_g, weights = ~w, nest = TRUE, data = d)
cyc23 <- "2005-2006"
ref_sub <- ref_des[d$cycle == cyc23, ]
# T1 (function level): age_standardize_cycle() SE must equal svystandardize()
# on the same domain; the old diagonal-only sum(w^2 se^2) does not.
old_lonely23 <- options(survey.lonely.psu = "adjust")
r23 <- age_standardize_cycle(ref_sub, "obese", "age", outcome_type = "binary", alpha = 0.05)
d23 <- d[d$cycle == cyc23, ]
d23$ag <- droplevels(assign_age_group(d23$age))
des23 <- survey::svydesign(ids = ~psu, strata = ~strat_g, weights = ~w, nest = TRUE, data = d23)
pop23 <- STD_POP_2000_19$pop[match(levels(d23$ag), STD_POP_2000_19$label)]
ss23 <- survey::svymean(~obese, survey::svystandardize(des23, by = ~ag, over = ~1, population = pop23))
check("T1: standardized estimate equals svystandardize()",
      abs(r23$standardized$estimate - as.numeric(ss23)) < 1e-6,
      sprintf("engine=%.8f ref=%.8f", r23$standardized$estimate, as.numeric(ss23)))
check("T1: standardized SE equals svystandardize() SE (full covariance, not diagonal only)",
      abs(r23$standardized$se - as.numeric(survey::SE(ss23))) < 1e-6,
      sprintf("engine=%.8f ref=%.8f", r23$standardized$se, as.numeric(survey::SE(ss23))))
diag_se23 <- sqrt(sum((r23$per_group$std_weight * r23$per_group$se)^2))
check("T1: the diagonal-only SE would have failed this comparison (test is sensitive)",
      abs(diag_se23 - as.numeric(survey::SE(ss23))) > 1e-6,
      sprintf("diag=%.8f ref=%.8f", diag_se23, as.numeric(survey::SE(ss23))))
check("T2: standardized CI is Wald on t with design df",
      abs((r23$standardized$ci[2] - r23$standardized$estimate) / r23$standardized$se -
            stats::qt(0.975, survey::degf(ref_sub))) < 1e-8)
options(old_lonely23)
if (r1$ok) {
  # End to end: the engine's per-cycle standardized SE for one cycle matches
  # svystandardize() on the same cycle (merge coefficients rescale weights
  # within a cycle by a constant, which leaves a mean and its SE unchanged).
  astab23 <- utils::read.csv(file.path(r1$dir, "trend_age_std_table.csv"), stringsAsFactors = FALSE)
  row23 <- astab23[astab23$cycle == cyc23, ]
  check("T1: engine std_se (end to end) equals svystandardize() SE",
        abs(row23$std_se - as.numeric(survey::SE(ss23))) < 1e-6,
        sprintf("engine=%.8f ref=%.8f", row23$std_se, as.numeric(survey::SE(ss23))))
  kg23 <- as.numeric(stats::confint(survey::svyciprop(~obese, ref_sub, method = "beta", level = 0.95)))
  check("T2a: crude binary CI is Korn-Graubard (svyciprop beta), not est +/- 1.96 se",
        abs(row23$crude_lo - kg23[1]) < 1e-6 && abs(row23$crude_hi - kg23[2]) < 1e-6,
        sprintf("engine=[%.6f, %.6f] KG=[%.6f, %.6f]", row23$crude_lo, row23$crude_hi, kg23[1], kg23[2]))
  j23 <- jread(r1$dir, "trend")
  tl <- j23$trend_linear
  check("T2b: linear-trend CI half-width is qt(df.residual) * SE, consistent with its P",
        # JSON stores 6 significant digits, so compare at 1e-3 -- still far
        # tighter than the qnorm-vs-qt gap (1.960 vs 2.002 at df = 57).
        isnum(tl$df) && abs((tl$ci[2] - tl$estimate) / tl$se - stats::qt(0.975, tl$df)) < 1e-3 &&
          # the P is far in the tail (~1e-13), where 6-significant-digit rounding of
          # estimate/se moves the recomputed P by ~0.15%; compare on the log scale.
          abs(log(2 * stats::pt(-abs(tl$estimate / tl$se), tl$df) / tl$p)) < 0.02,
        sprintf("df=%s ratio=%.6f qt=%.6f", tl$df, (tl$ci[2] - tl$estimate) / tl$se,
                if (isnum(tl$df)) stats::qt(0.975, tl$df) else NA))
  et23 <- utils::read.csv(file.path(r1$dir, "trend_effect_table.csv"), stringsAsFactors = FALSE)
  qrow <- et23[et23$analysis_id == "trend_poly_quadratic", ]
  pq <- j23$trend_poly_quadratic
  check("T2b: quadratic-row CI uses qt(df.residual), not qnorm",
        nrow(qrow) == 1 && isnum(pq$df) &&
          abs((qrow$ci_high - qrow$estimate) / pq$se - stats::qt(0.975, pq$df)) < 1e-3,
        sprintf("ratio=%.6f qt=%.6f qnorm=%.6f", (qrow$ci_high - qrow$estimate) / pq$se,
                stats::qt(0.975, pq$df), stats::qnorm(0.975)))
}
if (r2$ok) {
  # Unweighted continuous crude CI: t on design df (n - 1), not qnorm.
  astab23b <- utils::read.csv(file.path(r2$dir, "trend_age_std_table.csv"), stringsAsFactors = FALSE)
  row23b <- astab23b[astab23b$cycle == cyc23, ]
  d_one <- d; d_one$one_w <- 1
  srs23 <- survey::svydesign(ids = ~1, weights = ~one_w, data = d_one)[d$cycle == cyc23, ]
  m23 <- survey::svymean(~bmi, srs23)
  t_lo <- as.numeric(m23) - stats::qt(0.975, survey::degf(srs23)) * as.numeric(survey::SE(m23))
  check("T2a: crude continuous CI uses qt(design df)",
        abs(row23b$crude_lo - t_lo) < 1e-6,
        sprintf("engine=%.8f t-ref=%.8f z-ref=%.8f", row23b$crude_lo, t_lo,
                as.numeric(m23) - stats::qnorm(0.975) * as.numeric(survey::SE(m23))))
}

# Regression: non-default alpha must reach the breakpoint intervals.
check("joinpoint breakpoint intervals follow alpha", isTRUE(tryCatch({
  source(file.path(here, "test_joinpoint_alpha.R"), local = TRUE)
  TRUE
}, error = function(e) { cat(conditionMessage(e), "\n"); FALSE })))

# ------------------------------------------------------------------ done -----
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))
