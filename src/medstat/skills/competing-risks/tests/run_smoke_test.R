#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_cmprsk.R end to end and check the
# invariants that must hold regardless of the data, plus direct
# function-level regression tests for the five silent engine landmines
# (P1-competing-risks.md sec 5.3/5.4/5.5/7.2/7.3).
#
#   Rscript tests/run_smoke_test.R
#
# Uses survival::mgus2 (ships with the survival package) plus
# deterministically derived synthetic covariates/weights/strata/psu/cycle --
# no network, no bundled data file, matching assoc-workflow/rcs-analysis's
# own test convention. Exits non-zero if any check fails.

suppressPackageStartupMessages({
  library(survival); library(cmprsk); library(prodlim); library(tidycmprsk)
  library(riskRegression); library(survey); library(Hmisc)
})

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
shared_dir <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
runner <- file.path(scripts_dir, "run_cmprsk.R")
tmp <- file.path(tempdir(), "cr_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# Sourced up front (not just in sec 5) so this file's own checks can call
# cr_core.R's functions directly (cif_risk_table_plot_rows(), cr_triage(),
# cif_estimate(), ...) anywhere below, not only in the direct function-level
# section. Same dependency order run_cmprsk.R itself uses.
source(file.path(shared_dir, "survey_design.R"))
source(file.path(shared_dir, "effect_table.R"))
source(file.path(shared_dir, "report_engine.R"))
source(file.path(shared_dir, "render_md.R"))
source(file.path(scripts_dir, "cr_core.R"))

fails <- character(0)
n_pass <- 0L
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  if (isTRUE(ok)) n_pass <<- n_pass + 1L
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
# CONVENTIONS.md rule 2 covers scripts/ AND tests/ -- every .R file the R
# interpreter reads, not just the shipped engine.
r_files <- c(list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE),
             list.files(here, pattern = "\\.R$", full.names = TRUE))
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------------- data ----
d <- survival::mgus2
d$etime <- with(d, ifelse(pstat == 0, futime, ptime))
d$status <- with(d, ifelse(pstat == 0, 2 * death, 1))
d <- d[!is.na(d$age) & !is.na(d$sex) & !is.na(d$mspike) & !is.na(d$hgb), ]
d$hi <- ifelse(d$mspike >= stats::median(d$mspike), "high", "low")
set.seed(20250814)
d$w <- stats::runif(nrow(d), 0.5, 3)
d$strat <- sample(1:20, nrow(d), replace = TRUE)
d$psu <- sample(1:2, nrow(d), replace = TRUE)
d$cycle <- sample(c("c1", "c2"), nrow(d), replace = TRUE)
csv <- file.path(tmp, "mgus2.csv")
utils::write.csv(d, csv, row.names = FALSE)
cat(sprintf("Test data: n=%d, PCM=%d, Death=%d, censored=%d\n\n",
            nrow(d), sum(d$status == 1), sum(d$status == 2), sum(d$status == 0)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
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
table_text <- function(dir, ...) {
  f <- file.path(dir, "tables", ...)
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

# ci_triples_consistent(): every "<estimate> (95% CI <lo>-<hi>)"-shaped triple
# found in a block of drafted prose must satisfy lo <= estimate <= hi --
# acceptance report FAIL-03's own suggested regression test ("Add an
# assertion that every 'estimate (95% CI lo-hi)' triple in the draft
# satisfies lo <= estimate <= hi"). Covers all three sentence shapes this
# module's templates actually produce: a bare ratio ("2.52, 95% CI
# 1.82-3.49"), a percentage ("13.3% (95% CI 10.5-16.2%)"), and a percentage-
# point difference ("7.6 percentage points (95% CI 4.2-11.0 percentage
# points)") -- fmt_ci() renders the CI as "lo-hi" when both bounds are
# non-negative or "lo to hi" when either is negative (report_engine.R's
# fmt_ci()), so both separators are matched. Returns TRUE (vacuously) when
# no such triple is found in `txt` -- callers should also check `txt` is
# non-empty and actually contains the sentence family being tested.
ci_triples_consistent <- function(txt) {
  pats <- c(
    "(-?[0-9.]+), 95% CI (-?[0-9.]+)(?: to |-)(-?[0-9.]+)",
    "(-?[0-9.]+)% \\(95% CI (-?[0-9.]+)(?: to |-)(-?[0-9.]+)%\\)",
    "(-?[0-9.]+) percentage points \\(95% CI (-?[0-9.]+)(?: to |-)(-?[0-9.]+) percentage points\\)")
  ok <- logical(0)
  for (p in pats) {
    mm <- regmatches(txt, gregexpr(p, txt, perl = TRUE))[[1]]
    for (s in mm) {
      g <- regmatches(s, regexec(p, s, perl = TRUE))[[1]]
      est <- as.numeric(g[2]); lo <- as.numeric(g[3]); hi <- as.numeric(g[4])
      ok <- c(ok, isTRUE(!is.na(est) && !is.na(lo) && !is.na(hi) && lo <= est + 1e-6 && est <= hi + 1e-6))
    }
  }
  list(n = length(ok), all_ok = length(ok) > 0 && all(ok))
}

# ------------------------------------------------ 1. unweighted, full run ----
cat("1. Unweighted etiologic run, both event types, adjusted absolute risk\n")
r1 <- run("full", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                    "--event-labels", shQuote("1=PCM,2=Death"),
                    "--objective", "etiologic", "--covariates", "age,sex",
                    "--exposure", "mspike", "--treatment", "hi",
                    "--timepoints", "60,120,240", "--prefix", "cr"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 8) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("tables/cr_hazard_models.csv", "tables/cr_hazard_models.md",
                 "tables/cr_cif_timepoints.csv", "tables/cr_cif_timepoints.md",
                 "tables/cr_gray_tests.csv", "tables/cr_absolute_risk.csv",
                 "tables/cr_absolute_risk.md", "tables/cr_cif_risk_table.csv",
                 "figures/cr_cif_curves.png", "figures/cr_km_vs_cif.png",
                 "draft/cr_draft.md", "qc/cr_warnings.md", "qc/cr_warnings.csv",
                 "qc/cr_km_vs_cif.csv", "qc/cr_km_sum_check.csv",
                 "provenance/cr_spec_used.yaml", "provenance/session_info.txt",
                 "cr_results.json")) {
    check(sprintf("produced %s", want), want %in% f)
  }

  et <- utils::read.csv(file.path(r1$dir, "tables", "cr_hazard_models.csv"))
  check("both csHR and sdHR present", all(c("csHR", "sdHR") %in% et$effect_type))
  check("both event types (PCM, Death) modelled", length(unique(et$analysis_id)) == 4)
  nn <- !is.na(et$ci_low) & !is.na(et$ci_high) & !is.na(et$estimate)
  check("CI never inverted (ci_low <= estimate <= ci_high)",
        all(et$ci_low[nn] - 1e-9 <= et$estimate[nn] & et$estimate[nn] <= et$ci_high[nn] + 1e-9))
  check("every hazard-model row shares the same complete-case N", length(unique(et$n_unweighted[nn])) == 1)
  check("n_events never exceeds n_unweighted", all(is.na(et$n_events) | et$n_events <= et$n_unweighted))

  cif <- utils::read.csv(file.path(r1$dir, "tables", "cr_cif_timepoints.csv"))
  check("CIF estimates are within [0,1]", all(cif$estimate >= 0 & cif$estimate <= 1, na.rm = TRUE))
  check("CIF CI never inverted", all(is.na(cif$conf.low) | cif$conf.low <= cif$estimate + 1e-9))

  ar <- utils::read.csv(file.path(r1$dir, "tables", "cr_absolute_risk.csv"))
  check("absolute-risk estimates are within [0,1]",
        all(ar$estimate[ar$effect_type == "risk"] >= 0 & ar$estimate[ar$effect_type == "risk"] <= 1, na.rm = TRUE))
  check("risk_diff CI never inverted",
        all(is.na(ar$ci_low[ar$effect_type == "risk_diff"]) |
            ar$ci_low[ar$effect_type == "risk_diff"] <= ar$ci_high[ar$effect_type == "risk_diff"] + 1e-9))
  # decisive check: mspike is a strong PCM predictor (csHR/sdHR both >2 in
  # this dataset) -- the standardised absolute risk contrast for PCM at the
  # last timepoint must show the high group with a MEANINGFULLY higher risk
  # than the low group (catches the "hi"/"lo" mislabel-by-alphabetical-sort
  # bug this module's own build caught: 13.3% vs 5.8% is correct, 9.9% vs
  # 9.2% was the buggy near-null result from adjusting for the continuous
  # exposure and its own median-split simultaneously).
  pcm_hi <- ar$estimate[ar$term == "absolute_risk" & grepl("^high @ t=240", ar$level) & ar$analysis_id == "adjusted_absrisk_event1"]
  pcm_lo <- ar$estimate[ar$term == "absolute_risk" & grepl("^low @ t=240", ar$level) & ar$analysis_id == "adjusted_absrisk_event1"]
  check("adjusted PCM risk at t=240 is materially higher in the high-mspike group",
        length(pcm_hi) == 1 && length(pcm_lo) == 1 && (pcm_hi - pcm_lo) > 0.03,
        sprintf("high=%.4f low=%.4f", pcm_hi %||% NA, pcm_lo %||% NA))

  dt <- draft_text(r1$dir, "cr")
  check("draft contains Methods and Results sections", grepl("## Methods", dt) && grepl("## Results", dt))
  check("sdHR sentence uses the mandated direction-only wording",
        grepl("does not directly quantify its magnitude", dt, fixed = TRUE))
  check("csHR sentence uses the mandated etiologic wording",
        grepl("do not, on their own, imply a corresponding", dt, fixed = TRUE))
  check("every sdHR sentence is followed by an absolute-risk number (MUST-4)",
        grepl("adjusted cumulative incidence of", dt, fixed = TRUE))
  check("draft never uses risk-ratio language for an sdHR", !grepl("[0-9.]+-fold", dt, perl = TRUE))
  check("Methods states the log(-log) CI transform", grepl("log(-log) scale", dt, fixed = TRUE))
  check("Methods cites the >10% Austin threshold (this dataset's PCM has 60%+ competing events)",
        grepl(">10%", dt, fixed = TRUE))
  cit <- ci_triples_consistent(dt)
  check("every 'estimate (95% CI lo-hi)' triple in the draft satisfies lo <= estimate <= hi (FAIL-03)",
        cit$all_ok, sprintf("n_triples=%d", cit$n))

  j <- jread(r1$dir, "cr")
  if (!is.null(j)) {
    check("results.json flags NOT survey-weighted", isFALSE(j$weighted))
    check("results.json triage tier is 'high' (PCM competing events >>10%)", identical(j$triage_tier, "high"))
    check("results.json draft not blocked", isFALSE(j$draft_blocked))
  }

  # ---- FAIL-01/A-2: CIF figure risk-table row mapping must match the CSV ----
  rt1 <- utils::read.csv(file.path(r1$dir, "tables", "cr_cif_risk_table.csv"))
  grps1 <- unique(rt1$group)
  rows1 <- cif_risk_table_plot_rows(rt1, grps1)
  for (i in seq_along(rows1)) {
    exp_n <- rt1$n_event_free[rt1$group == grps1[i]][order(rt1$time[rt1$group == grps1[i]])]
    check(sprintf("risk-table plot row %d (group '%s') numbers match the CSV, not another group's", i, grps1[i]),
          identical(rows1[[i]]$n_event_free, exp_n))
  }
  check("risk-table plot rows for 'high' and 'low' are not each other's numbers (the historical swap bug)",
        length(grps1) < 2 || !identical(rows1[[which(grps1 == "high")]]$n_event_free,
                                        rt1$n_event_free[rt1$group == "low"][order(rt1$time[rt1$group == "low"])]))

  # ---- A-8/MUST-15: cox.zph() result must be written to qc/, not dead code --
  zf <- file.path(r1$dir, "qc", "cr_cox_zph.csv")
  check("qc/cr_cox_zph.csv is produced (MUST-15: cox.zph() result must reach qc/, not stay a dead variable)",
        file.exists(zf))
  if (file.exists(zf)) {
    zt <- utils::read.csv(zf)
    check("cox.zph table has a GLOBAL row for every event type with a finite P",
          all(c("1", "2") %in% zt$event_code[zt$term == "GLOBAL"]) &&
          all(is.finite(zt$p_value[zt$term == "GLOBAL"])))
  }

  # ---- FAIL-07: Table 1/2 are reader-facing layouts, not raw dumps ---------
  hz_md <- table_text(r1$dir, "cr_hazard_models.md")
  check("Table 1 (.md) puts csHR and sdHR in adjacent columns, not rows keyed by a machine analysis_id",
        grepl("csHR", hz_md, fixed = TRUE) && grepl("sdHR", hz_md, fixed = TRUE) &&
        !grepl("cause_specific_event1", hz_md, fixed = TRUE) && !grepl("finegray_event1", hz_md, fixed = TRUE))
  cif_md <- table_text(r1$dir, "cr_cif_timepoints.md")
  check("Table 2 (.md) has no internal tidycmprsk diagnostic columns (std.error/n.risk/n.censor/time_max)",
        !grepl("std.error", cif_md, fixed = TRUE) && !grepl("n.censor", cif_md, fixed = TRUE) &&
        !grepl("time_max", cif_md, fixed = TRUE))
  check("Table 2 (.md) uses human-readable event labels, not bare event codes", grepl("PCM", cif_md, fixed = TRUE))
}

# ------------------------------------- 2. weighted + RCS + TFP + cycle check --
cat("\n2. Weighted survey design + RCS + --allow-fg-multi-cif + cycle check\n")
r2 <- run("weighted", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                        "--event-labels", shQuote("1=PCM,2=Death"),
                        "--objective", "prognostic", "--covariates", "age,sex",
                        "--exposure", "mspike", "--treatment", "hi",
                        "--timepoints", "60,120,240",
                        "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                        "--rcs", "--rcs-nk", "4", "--allow-fg-multi-cif",
                        "--cycle-var", "cycle", "--raw-cause-var", "status", "--prefix", "cr"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 8) else "")
if (r2$ok) {
  f2 <- files_in(r2$dir)
  check("TFP report produced (--allow-fg-multi-cif)", "qc/cr_total_failure_probability.md" %in% f2)
  check("ucod granularity report produced (--cycle-var)", "qc/cr_ucod_granularity.csv" %in% f2)
  et2 <- utils::read.csv(file.path(r2$dir, "tables", "cr_hazard_models.csv"))
  check("weighted hazard rows are flagged weighted=TRUE", all(et2$weighted[et2$effect_type %in% c("csHR", "sdHR")]))
  ar2 <- utils::read.csv(file.path(r2$dir, "tables", "cr_absolute_risk.csv"))
  check("weighted absolute-risk CI is honestly NA (no design-based variance implemented)",
        all(is.na(ar2$ci_low[ar2$effect_type == "risk"])))
  dt2 <- draft_text(r2$dir, "cr")
  check("draft documents the weighted-CI limitation", grepl("design-based confidence interval", dt2))
  j2 <- jread(r2$dir, "cr")
  if (!is.null(j2)) check("results.json flags survey-weighted", isTRUE(j2$weighted))

  # ---- FAIL-02/A-1: flipping --weights on/off must actually change the CIF -
  # r1 (unweighted) and r2 (weighted) share the same underlying data and the
  # same --treatment grouping ("hi"); --rcs on r2 does not touch cif_estimate()
  # (it only changes the hazard-model covariate terms), so their CIF tables
  # are a valid apples-to-apples comparison. Reproduces the acceptance
  # report's own method exactly: "ran the module twice ... diff shows ...".
  if (exists("r1") && isTRUE(r1$ok)) {
    cif1 <- readLines(file.path(r1$dir, "tables", "cr_cif_timepoints.csv"), warn = FALSE)
    cif2 <- readLines(file.path(r2$dir, "tables", "cr_cif_timepoints.csv"), warn = FALSE)
    check("weighted vs unweighted cr_cif_timepoints.csv are NOT byte-identical (FAIL-02: weights must reach the CIF)",
          !identical(cif1, cif2))
    cif2_df <- utils::read.csv(file.path(r2$dir, "tables", "cr_cif_timepoints.csv"))
    check("weighted cif_timepoints.csv has NA conf.low/conf.high (honestly no design-based CI, P1 sec 6.4)",
          all(is.na(cif2_df$conf.low)))
    check("weighted run produces no cr_gray_tests.csv (no design-based Gray's test implemented)",
          !file.exists(file.path(r2$dir, "tables", "cr_gray_tests.csv")))
    # The draft's headline CIF number and the table's CIF number must be the
    # SAME weighted quantity (FAIL-02's other symptom: draft said 13.3%
    # weighted-crude-AJ while table 2 said 13.39% unweighted-AJ -- two
    # different numbers for the same cell in the same run).
    tp_hi_240 <- cif2_df$estimate[cif2_df$outcome == "1" & cif2_df$strata == "high" & cif2_df$time == 240]
    check("draft's PCM-at-t=240-in-high number matches the table's (same weighted estimator, not two different ones)",
          length(tp_hi_240) == 1 && grepl(sprintf("%.1f%%", 100 * tp_hi_240), dt2, fixed = TRUE))
  }

  # ---- FAIL-04/MUST-12: --rcs never reports a basis column as "the" HR -----
  check("draft never names 'rcs_1' (the old bug: the spline's linear basis column reported as the exposure's HR)",
        !grepl("rcs_1", dt2, fixed = TRUE))
  check("draft reports P-overall and P-non-linearity for BOTH model families under --rcs (P1 sec 7.4/MUST-12)",
        grepl("P-overall", dt2, fixed = TRUE) && grepl("P-non-linearity", dt2, fixed = TRUE) &&
        grepl("cause-specific hazard model", dt2, fixed = TRUE) && grepl("Fine-Gray subdistribution hazard model", dt2, fixed = TRUE))
  hz2_md <- table_text(r2$dir, "cr_hazard_models.md")
  check("Table 1 (.md) never shows 'rcs_1' as a Term under --rcs", !grepl("rcs_1", hz2_md, fixed = TRUE))
  check("Table 1 (.md) shows Overall/Non-linearity Wald rows under --rcs",
        grepl("Overall (Wald)", hz2_md, fixed = TRUE) && grepl("Non-linearity (Wald)", hz2_md, fixed = TRUE))
}

# ------------------------------------------------- 3. CR-03 collapse trigger --
cat("\n3. CR-03 blocks a run whose pooled cycles have inconsistent cause-of-death granularity\n")
d3 <- d
d3$raw_cause <- d3$status
idx <- which(d3$cycle == "c2" & d3$status == 2)
d3$raw_cause[idx] <- 9
csv3 <- file.path(tmp, "mgus2_cr03.csv")
utils::write.csv(d3, csv3, row.names = FALSE)
r3 <- run("cr03", c("--data", shQuote(csv3), "--time", "etime", "--status", "status",
                    "--event-labels", shQuote("1=PCM,2=Death"),
                    "--objective", "etiologic", "--covariates", "age,sex", "--exposure", "mspike",
                    "--timepoints", "60,120,240", "--cycle-var", "cycle",
                    "--raw-cause-var", "raw_cause", "--prefix", "cr"))
check("run completes (a blocked draft is not a crash)", r3$ok)
if (r3$ok) {
  dt3 <- draft_text(r3$dir, "cr")
  check("draft was withheld", grepl("DRAFT WITHHELD", dt3))
  qc3 <- utils::read.csv(file.path(r3$dir, "qc", "cr_warnings.csv"))
  check("CR-03 triggered and is blocking",
        any(qc3$id == "CR-03" & qc3$triggered & qc3$blocking))
}
r3f <- run("cr03_forced", c("--data", shQuote(csv3), "--time", "etime", "--status", "status",
                           "--event-labels", shQuote("1=PCM,2=Death"),
                           "--objective", "etiologic", "--covariates", "age,sex", "--exposure", "mspike",
                           "--timepoints", "60,120,240", "--cycle-var", "cycle",
                           "--raw-cause-var", "raw_cause", "--force", "--prefix", "cr"))
check("--force produces the draft despite the blocking rule", r3f$ok && grepl("## Methods", draft_text(r3f$dir, "cr")))

# --------------------------------------------------------- 4. hard guardrails --
cat("\n4. Hard-error guardrails\n")
r4 <- run("no_obj", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                      "--covariates", "age,sex", "--exposure", "mspike", "--timepoints", "60"))
check("missing --objective is rejected", !r4$ok && grepl("MS_MISSING_OBJECTIVE|missing required", r4$log))

r5 <- run("bad_svy", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                       "--objective", "etiologic", "--covariates", "age,sex", "--exposure", "mspike",
                       "--timepoints", "60", "--weights", "w"))
check("partial survey declaration is rejected", !r5$ok && grepl("MS_SURVEY_INCOMPLETE", r5$log))

r6 <- run("bad_col", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                       "--objective", "etiologic", "--covariates", "age,sex", "--exposure", "not_a_column",
                       "--timepoints", "60"))
check("unknown exposure column is rejected", !r6$ok && grepl("MS_MISSING_COLUMNS", r6$log))

r7 <- run("bad_engine", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                          "--objective", "etiologic", "--covariates", "age,sex", "--exposure", "mspike",
                          "--timepoints", "60", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                          "--engine", "tidycmprsk"))
check("--engine tidycmprsk with a survey design is rejected", !r7$ok && grepl("MS_INVALID_PARAMETER", r7$log))

# ----------------------------------- 5. direct function-level landmine tests --
cat("\n5. Direct regression tests for the five silent engine landmines\n")
# (_shared/effect_table.R, _shared/survey_design.R, and cr_core.R were
# already source()'d near the top of this file.)

cr <- cr_status(d$status, event_labels = c(`1` = "PCM", `2` = "Death"))
check("cr_status(): bare-factor levels are numeric strings, never a named 'censor' level",
      identical(levels(cr$status_fac), c("0", "1", "2")))

# Landmine A (sec 5.3): Hist() on cr_status()'s canonical coding must match
# cmprsk::crr()'s reference coefficients exactly (both read cencode/cens.code
# as "0" correctly here; the landmine is a *different*, non-"0"-labelled
# censoring level, which this module's status coding never produces).
dcc <- d[!is.na(d$age) & !is.na(d$sex) & !is.na(d$mspike), ]
cr2 <- cr_status(dcc$status)
X <- stats::model.matrix(~ age + sex + mspike, data = dcc)[, -1]
ref <- cmprsk::crr(ftime = dcc$etime, fstatus = cr2$status_num, cov1 = X, failcode = 1, cencode = 0)
h <- prodlim::Hist(dcc$etime, cr2$status_fac, cens.code = "0")
check("Landmine A defended: Hist() states are the event codes only, no phantom 'censor' cause",
      identical(sort(as.character(unique(cr2$status_num[cr2$status_num > 0]))), c("1", "2")))
fg <- fit_finegray_unweighted(dcc, "etime", cr2$status_fac, 1, c("age", "sex", "mspike"), engine = "finegray")
check("finegray+coxph coefficients agree with cmprsk::crr() to 3 decimal places (cross-engine check)",
      max(abs(coef(fg$fit) - ref$coef)) < 5e-3,
      sprintf("max abs diff = %.5g", max(abs(coef(fg$fit) - ref$coef))))

# Landmine D (sec 7.2): RCS knots computed pre- vs post-finegray()-expansion
# must DIFFER (this demonstrates the landmine is real) and this module's own
# rcs_basis() must have been built on the pre-expansion vector.
xk_pre <- rcs_knots(dcc$hgb, nk = 4)
fg_all <- survival::finegray(survival::Surv(etime, cr2$status_fac) ~ hgb, data = dcc, etype = "1")
xk_post <- rcs_knots(fg_all$hgb, nk = 4)
check("Landmine D demonstrated: post-expansion knots differ measurably from pre-expansion knots",
      max(abs(xk_pre - xk_post)) > 0.01,
      sprintf("pre=%s post=%s", paste(round(xk_pre, 3), collapse = ","), paste(round(xk_post, 3), collapse = ",")))

# Landmine C (sec 5.5): CIF CI must be the log-log transform, matching
# tidycmprsk's own default -- checked against a hand-computed log-log CI.
ci <- cif_estimate(dcc, "etime", cr2$status_fac, NULL, 120)
p <- ci$tidy$estimate[ci$tidy$outcome == "1"][1]
se <- ci$tidy$std.error[ci$tidy$outcome == "1"][1]
z <- stats::qnorm(0.975)
theta <- log(-log(p))
se_theta <- abs(se / (p * log(p)))  # delta-method SE is a magnitude; p*log(p) < 0 for 0<p<1
lo_manual <- exp(-exp(theta + z * se_theta)); hi_manual <- exp(-exp(theta - z * se_theta))
check("CIF CI matches a hand-computed log(-log) transform",
      abs(ci$tidy$conf.low[ci$tidy$outcome == "1"][1] - lo_manual) < 1e-4 &&
      abs(ci$tidy$conf.high[ci$tidy$outcome == "1"][1] - hi_manual) < 1e-4)

# FAIL-06: cif_estimate()'s tidy_full (used for the CIF FIGURE) must be the
# complete estimation grid, not the single requested time point -- a figure
# built from `tidy` alone (as the module used to do) is a `--timepoints`-many
# point staircase, not a curve (Austin 2016 Figure 1's own requirement).
check("cif_estimate()$tidy_full carries the full estimation grid, not just the requested time(s)",
      nrow(ci$tidy_full) > nrow(ci$tidy))

# MUST-2 hard guard: guard_cif_estimator() must refuse a 1-KM-as-CIF read.
g <- tryCatch(guard_cif_estimator("one_minus_km", "PCM", cr2, dcc, "etime", 1, 120),
             error = function(e) e)
check("guard_cif_estimator() refuses a 1-KM read with MS_INVALID_ESTIMATOR",
      inherits(g, "error") && grepl("MS_INVALID_ESTIMATOR", conditionMessage(g)))
g_ok <- tryCatch(guard_cif_estimator("aalen_johansen", "PCM", cr2, dcc, "etime", 1, 120), error = function(e) e)
check("guard_cif_estimator() is a no-op for the correct (Aalen-Johansen) estimator", !inherits(g_ok, "error"))

# TFP structural finding (sec 4.3): summed individual Fine-Gray CIFs must
# exceed 1 for at least one participant at a late enough timepoint on this
# dataset (Austin's own reproduced finding).
tfp <- tfp_check(dcc, "etime", cr2$status_fac, c("age", "sex", "mspike"), c(1, 2), c(120, 240, 360))
check("TFP check reproduces Austin's structural finding (some subjects' summed CIF exceeds 1 by t=360)",
      tfp$by_time$n_over[tfp$by_time$time == 360] > 0,
      sprintf("n_over@360=%d", tfp$by_time$n_over[tfp$by_time$time == 360]))

# ------------------------- 6. direct function-level tests for this round's fixes --
cat("\n6. Direct regression tests for this round's audit fixes\n")

# A-7: cr_triage()'s denominator must be n_event + n_compete ("share of all
# OUTCOMES"), never n_total ("share of the cohort") -- the acceptance
# report's own constructed counter-example: N=10000, 100 primary events, 400
# competing events, the rest censored. n/N gives 4.0% (tier "info"); the
# correct n_compete/(n_event+n_compete) gives 80% (tier "high") -- exactly
# the high-risk configuration Austin's >10% threshold exists to catch.
cr_denom <- list(status_num = c(rep(1L, 100), rep(2L, 400), rep(0L, 9500)), codes = c(1L, 2L))
tri <- cr_triage(cr_denom, event_of_interest = 1L)
check("cr_triage() denominator is n_event+n_compete (share of outcomes), not n_total (share of cohort)",
      abs(tri$pct_compete - 80) < 1e-6, sprintf("got %.4f%% (expected 80%%)", tri$pct_compete))
check("cr_triage() tier is 'high' on the constructed counter-example (was wrongly 'info' under n/N)",
      identical(tri$tier, "high"))

# A-5: a modelled covariate literally named 'fgwt' must not silently corrupt
# the Fine-Gray (sdHR) fit via finegray()'s own default-named output columns.
dcc_fgwt <- dcc
set.seed(1); dcc_fgwt$fgwt <- stats::runif(nrow(dcc_fgwt))
fg_clean <- fit_finegray_unweighted(dcc, "etime", cr2$status_fac, 2, c("age", "sex", "mspike"), engine = "finegray")
fg_fgwt <- fit_finegray_unweighted(dcc_fgwt, "etime", cr2$status_fac, 2, c("age", "sex", "mspike", "fgwt"), engine = "finegray")
shared_terms <- intersect(names(coef(fg_clean$fit)), names(coef(fg_fgwt$fit)))
check("adding a covariate literally named 'fgwt' does not move the other coefficients by more than a normal covariate-addition effect (A-5)",
      max(abs(coef(fg_clean$fit)[shared_terms] - coef(fg_fgwt$fit)[shared_terms])) < 0.01,
      sprintf("max abs diff = %.5g (the pre-fix bug moved sdHR by ~9%% i.e. absolute coefficient shift ~0.09)",
             max(abs(coef(fg_clean$fit)[shared_terms] - coef(fg_fgwt$fit)[shared_terms]))))

# A dim-2 (FAIL-05): apply_var_labels() itself -- no-op on NULL/unmapped,
# substitutes mapped names, never touches values not present as keys.
vl <- c(mspike = "M-spike", age = "Age")
check("apply_var_labels(): maps known names, leaves unknown names/values alone",
      identical(apply_var_labels(c("mspike", "age", "sex", "high"), vl), c("M-spike", "Age", "sex", "high")))
check("apply_var_labels(): NULL var_labels is a no-op", identical(apply_var_labels(c("mspike"), NULL), "mspike"))

# ------------------------------------------- 7. end-to-end regressions -------
cat("\n7. End-to-end regression tests for this round's blocker/major fixes\n")

# FAIL-03/A-3: a factor --treatment column whose levels are NOT alphabetical
# (a legitimate --data .rds input) must not flip the sign of the drafted
# absolute-risk-difference CI.
d_fac <- d
d_fac$hi <- factor(d_fac$hi, levels = c("low", "high"))  # reversed vs alphabetical
rds_fac <- file.path(tmp, "mgus2_factor.rds")
saveRDS(d_fac, rds_fac)
r8 <- run("factor_treatment", c("--data", shQuote(rds_fac), "--time", "etime", "--status", "status",
                                "--event-labels", shQuote("1=PCM,2=Death"),
                                "--objective", "etiologic", "--covariates", "age,sex",
                                "--exposure", "mspike", "--treatment", "hi",
                                "--timepoints", "60,120,240", "--prefix", "cr"))
check("runs without error (.rds input with a reversed-level factor --treatment)", r8$ok,
      if (!r8$ok) utils::tail(strsplit(r8$log, "\n")[[1]], 8) else "")
if (r8$ok) {
  dt8 <- draft_text(r8$dir, "cr")
  cit8 <- ci_triples_consistent(dt8)
  check("every 'estimate (95% CI lo-hi)' triple in the draft satisfies lo <= estimate <= hi (reversed-factor .rds, FAIL-03)",
        cit8$all_ok, sprintf("n_triples=%d", cit8$n))
  ar8 <- utils::read.csv(file.path(r8$dir, "tables", "cr_absolute_risk.csv"))
  rd8 <- ar8$estimate[ar8$term == "risk_difference" & grepl("^high vs low @ t=240", ar8$level) &
                       ar8$analysis_id == "adjusted_absrisk_event1"]
  check("draft's PCM risk-difference number matches the (correct) table value for the reversed-factor run",
        length(rd8) == 1 && grepl(sprintf("%.1f percentage points", 100 * rd8), dt8, fixed = TRUE),
        sprintf("table=%.4f", rd8 %||% NA))
}

# A dim-2/FAIL-05: --labels must reach the draft AND the tables, and unmapped
# names must fall back to themselves (never error, never block a run).
r9 <- run("labels", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                      "--event-labels", shQuote("1=PCM,2=Death"),
                      "--objective", "etiologic", "--covariates", "age,sex",
                      "--exposure", "mspike", "--treatment", "hi",
                      "--timepoints", "60,120,240",
                      "--labels", shQuote("mspike=M-spike;age=Age;sex=Sex"), "--prefix", "cr"))
check("runs without error (--labels)", r9$ok, if (!r9$ok) utils::tail(strsplit(r9$log, "\n")[[1]], 8) else "")
if (r9$ok) {
  dt9 <- draft_text(r9$dir, "cr")
  check("draft uses the mapped label 'M-spike', not the raw column name", grepl("M-spike", dt9, fixed = TRUE))
  check("draft's 'adjusted for' list uses mapped labels (Age, Sex), not raw column names",
        grepl("adjusted for: M-spike, Age, Sex", dt9, fixed = TRUE))
  check("draft never leaks the raw column name 'mspike' when --labels is given",
        !grepl("\\bmspike\\b", dt9, perl = TRUE))
  hz9 <- table_text(r9$dir, "cr_hazard_models.md")
  check("Table 1 (.md) Term uses the mapped label, not the raw column name", grepl("M-spike", hz9, fixed = TRUE))
}

# --labels combined with --rcs: cr_hazard_wide_table() pastes "Term: level"
# together (e.g. "mspike: Overall (Wald)") -- the label must be applied to
# the TERM portion before that concatenation, not to the combined string
# (which would never match a --labels key and silently leave the raw column
# name in place). Caught as a real bug while building this fix.
r9b <- run("labels_rcs", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                           "--event-labels", shQuote("1=PCM,2=Death"),
                           "--objective", "etiologic", "--covariates", "age,sex",
                           "--exposure", "mspike", "--timepoints", "60,120,240", "--rcs",
                           "--labels", shQuote("mspike=M-spike;age=Age;sex=Sex"), "--prefix", "cr"))
check("runs without error (--labels + --rcs)", r9b$ok, if (!r9b$ok) utils::tail(strsplit(r9b$log, "\n")[[1]], 8) else "")
if (r9b$ok) {
  hz9b <- table_text(r9b$dir, "cr_hazard_models.md")
  check("Table 1 (.md) Term uses the mapped label even under --rcs ('M-spike: Overall (Wald)', not 'mspike: ...')",
        grepl("M-spike: Overall (Wald)", hz9b, fixed = TRUE) && grepl("M-spike: Non-linearity (Wald)", hz9b, fixed = TRUE))
  check("Table 1 (.md) never leaks the raw column name 'mspike' under --labels + --rcs",
        !grepl("\\bmspike\\b", hz9b, perl = TRUE))
}

# A-6: --scan-draft must feed a user-written fragment through CR-02's scan --
# without it, CR-02 conditions 1-2 can only ever see this engine's own fixed
# template text, which never contains a banned phrase.
scan_path <- file.path(tmp, "user_fragment.txt")
writeLines("mspike showed a 2-fold increase in the risk of PCM.", scan_path)
r10 <- run("scan_draft", c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                           "--event-labels", shQuote("1=PCM,2=Death"),
                           "--objective", "etiologic", "--covariates", "age,sex",
                           "--exposure", "mspike", "--treatment", "hi",
                           "--timepoints", "60,120,240",
                           "--scan-draft", shQuote(scan_path), "--prefix", "cr"))
check("run completes (a blocked draft from --scan-draft is not a crash)", r10$ok)
if (r10$ok) {
  qc10 <- utils::read.csv(file.path(r10$dir, "qc", "cr_warnings.csv"))
  check("--scan-draft: a banned phrase ('-fold') in the user's own fragment triggers blocking CR-02 (A-6)",
        any(qc10$id == "CR-02" & qc10$triggered & qc10$blocking))
  dt10 <- draft_text(r10$dir, "cr")
  check("--scan-draft: draft was withheld because of the user fragment's banned phrase", grepl("DRAFT WITHHELD", dt10))
}
# Without --scan-draft, the SAME banned phrase in a file that is never passed
# in must NOT be picked up (confirms the scan is opt-in via the file, not a
# filesystem-wide side effect) -- reuses r1 (no --scan-draft) from sec 1,
# which already passed CR-02 with 0 blocking rules.
check("baseline run (sec 1, no --scan-draft) was not blocked by CR-02", isTRUE(r1$ok) && {
  qc1 <- utils::read.csv(file.path(r1$dir, "qc", "cr_warnings.csv")); !any(qc1$id == "CR-02" & qc1$triggered & qc1$blocking)
})

# =========================================================================
# 7b. audit-0902 F-2: a follow-up column literally named `time`
# =========================================================================
# The only hard failure in the 2026-09-02 blind-user audit. `--time time` used
# to die inside the Fine-Gray path with `Error in get(time) : invalid first
# argument` -- untyped, naming an internal function, and mentioned in none of
# this module's reference files. The fix must do two things: run, and change
# nothing at all for anyone whose column is named something else.
cat("\n7b. audit-0902 F-2: a follow-up column named `time`, and the reserved-name refusal\n")
d_time <- d
names(d_time)[names(d_time) == "etime"] <- "time"
csv_time <- file.path(tmp, "mgus2_timecol.csv")
utils::write.csv(d_time, csv_time, row.names = FALSE)
r_tc <- run("timecol", c("--data", shQuote(csv_time), "--time", "time", "--status", "status",
                         "--event-labels", shQuote("1=PCM,2=Death"),
                         "--objective", "etiologic", "--covariates", "age,sex",
                         "--exposure", "mspike", "--treatment", "hi",
                         "--timepoints", "60,120,240", "--prefix", "cr"))
check("F-2: a follow-up column named `time` runs end to end through the Fine-Gray path", r_tc$ok,
      if (!r_tc$ok) utils::tail(strsplit(r_tc$log, "\n")[[1]], 6) else "")
check("F-2: the old untyped `Error in get(time)` is gone",
      !grepl("get(time)", r_tc$log, fixed = TRUE) &&
        !grepl("invalid first argument", r_tc$log, fixed = TRUE))
if (r_tc$ok && isTRUE(r1$ok)) {
  # Renaming the follow-up column must be numerically inert: every machine-
  # readable table from this run has to match sec 1's `etime` run byte for byte.
  csvs <- sort(list.files(file.path(r1$dir, "tables"), pattern = "\\.csv$"))
  bad_tc <- character(0)
  for (f in csvs) {
    a <- file.path(r1$dir, "tables", f); b <- file.path(r_tc$dir, "tables", f)
    if (!file.exists(b) ||
        !identical(as.character(tools::md5sum(a)), as.character(tools::md5sum(b)))) {
      bad_tc <- c(bad_tc, f)
    }
  }
  check(sprintf("F-2: all %d tables/*.csv are byte-identical whether the column is `etime` or `time`",
                length(csvs)),
        length(csvs) > 0 && !length(bad_tc),
        if (length(bad_tc)) paste(bad_tc, collapse = ", ") else "")
}
# The names the engine genuinely cannot accept are its own dot-prefixed working
# columns, and those get a typed refusal rather than a silent overwrite.
d_res <- d
d_res$.cr_status_fac <- 1
rds_res <- file.path(tmp, "mgus2_reserved.rds")
saveRDS(d_res, rds_res)
r_res <- run("reserved", c("--data", shQuote(rds_res), "--time", "etime", "--status", "status",
                           "--event-labels", shQuote("1=PCM,2=Death"),
                           "--objective", "etiologic", "--covariates", "age,sex",
                           "--exposure", "mspike", "--timepoints", "60,120,240", "--prefix", "cr"))
check("F-2: a column named after one of the engine's own working columns is refused as MS_RESERVED_COLUMN",
      !r_res$ok && grepl("MS_RESERVED_COLUMN", r_res$log, fixed = TRUE) &&
        grepl(".cr_status_fac", r_res$log, fixed = TRUE),
      utils::tail(strsplit(r_res$log, "\n")[[1]], 2))

# =========================================================================
# 8. MULTISTATE (--multistate, Phase-5 R2 upgrade)
# =========================================================================
# Structure of this section:
#   8.0 the four PACK complexity anchors (A msm/cav, B mstate/ebmt3,
#       C flexsurv/bosms3, D survival/NAFLD), each replayed END TO END through
#       run_cmprsk.R --multistate and checked against the printed values in
#       acceptance/exemplars/multistate/ANCHORS.md;
#   8.1 the structural identities (occupation probabilities sum to 1, T-1 row
#       identity, length of stay sums to the horizon);
#   8.2 the flag-effectiveness sweep -- every new CLI switch is run on and off
#       and must change the output;
#   8.3 the LEGACY BYTE-LEVEL REGRESSION: no legacy command line's output may
#       differ by a single byte from the pre-upgrade baseline.
cat("\n8. Multistate engine (--multistate)\n")

suppressPackageStartupMessages({
  have_ms <- all(vapply(c("mstate", "msm", "flexsurv"), function(p)
    requireNamespace(p, quietly = TRUE), logical(1)))
})
check("mstate, msm and flexsurv are installed (the multistate engines)", have_ms)

msdir <- file.path(tmp, "msdata"); dir.create(msdir, showWarnings = FALSE, recursive = TRUE)
runms <- function(name, args) run(file.path("ms", name), args)
rd <- function(dir, ...) {
  f <- file.path(dir, ...)
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE)
}
jread_ms <- function(dir, prefix) {
  f <- file.path(dir, paste0(prefix, "_ms_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
# near(): the PACK's own tolerance table (acceptance/exemplars/multistate/
# anchors/ANCHORS.md, "tolerance suggestions"): 1e-6 absolute for
# transition/occupation probabilities, 1e-4 relative for hazard ratios and
# derived means, 1e-9 for the structural sum-to-one identities, exact for
# counts.
near <- function(a, b, tol = 1e-6) length(a) == length(b) && all(abs(a - b) < tol)
cnt_at <- function(tt, from, to) {
  v <- tt$n[tt$from == from & tt$to == to]
  if (length(v)) as.integer(v[1]) else NA_integer_
}
occ_at <- function(oc, from, tt, st) {
  v <- oc$prob[oc$from_state == from & abs(oc$time - tt) < 1e-9 & oc$state == st]
  if (length(v)) v[1] else NA_real_
}

if (have_ms) {
  suppressPackageStartupMessages({ library(mstate); library(msm); library(flexsurv) })
  # The multistate engine's own helpers, so the S4 repair points can be
  # asserted directly instead of by eyeballing a rendered table or PNG. These
  # files define functions only and are unreachable from a legacy command line,
  # so sourcing them here cannot perturb sections 1-7 or 8.3.
  source(file.path(scripts_dir, "ms_core.R"))
  source(file.path(scripts_dir, "ms_report.R"))

  # ------------------------------------------------------------ anchor A ----
  # msm 1.8.2 manual, cav (heart-transplant CAV grades, 4 states, reversible),
  # Q started from the manual's own rbind(c(0,.25,0,.25), c(.166,0,.166,.166),
  # c(0,.25,0,.25), c(0,0,0,0)).
  cat("\n8.0a Anchor A -- msm / cav (panel data, reversible, 4 states)\n")
  cavd <- data.frame(PTNUM = msm::cav$PTNUM, years = msm::cav$years, state = msm::cav$state,
                     sex = msm::cav$sex)
  stopifnot(nrow(cavd) > 0)
  cav_csv <- file.path(msdir, "cav.csv"); utils::write.csv(cavd, cav_csv, row.names = FALSE)
  rA <- runms("A", c("--multistate", "--data", shQuote(cav_csv), "--ms-id", "PTNUM",
                     "--ms-time", "years", "--ms-state", "state", "--ms-states", shQuote("1,2,3,4"),
                     "--engine", "msm", "--ms-clock", "forward",
                     "--ms-qmatrix", shQuote("0,.25,0,.25;.166,0,.166,.166;0,.25,0,.25;0,0,0,0"),
                     "--ms-deathexact", "4", "--ms-timepoints", "10", "--los-boot", "0", "--prefix", "ms"))
  check("anchor A runs without error", rA$ok, if (!rA$ok) utils::tail(strsplit(rA$log, "\n")[[1]], 10) else "")
  if (rA$ok) {
    ttA <- rd(rA$dir, "tables", "ms_ms_transitions.csv")
    want <- list(c("1", "1", 1367), c("1", "2", 204), c("1", "3", 44), c("1", "4", 148),
                 c("2", "1", 46), c("2", "2", 134), c("2", "3", 54), c("2", "4", 48),
                 c("3", "1", 4), c("3", "2", 13), c("3", "3", 107), c("3", "4", 55))
    ok <- all(vapply(want, function(w) identical(cnt_at(ttA, w[1], w[2]), as.integer(w[3])), logical(1)))
    check("A: statetable.msm() transition counts reproduced cell by cell (12 cells)", ok)
    jA <- jread_ms(rA$dir, "ms")
    check("A: -2 log-likelihood is 3968.798", !is.null(jA) && abs(jA$minus2loglik - 3968.798) < 5e-3,
          sprintf("got %.4f", (jA$minus2loglik %||% NA)))
    exA <- rd(rA$dir, "qc", "ms_ms_engine_extras.csv")
    getq <- function(f, t) exA$value[exA$quantity == "intensity" & exA$from == f & exA$to == t][1]
    check("A: q12 = 0.12787", near(getq("1", "2"), 0.12787, 5e-6), sprintf("got %.6f", getq("1", "2")))
    check("A: q21 = 0.22512", near(getq("2", "1"), 0.22512, 5e-6), sprintf("got %.6f", getq("2", "1")))
    check("A: q34 = 0.30648", near(getq("3", "4"), 0.30648, 5e-6), sprintf("got %.6f", getq("3", "4")))
    ocA <- rd(rA$dir, "tables", "ms_ms_occupation.csv")
    pA <- c(occ_at(ocA, "1", 10, "1"), occ_at(ocA, "1", 10, "2"),
            occ_at(ocA, "1", 10, "3"), occ_at(ocA, "1", 10, "4"))
    check("A: pmatrix.msm(t=10) row 1 = 0.30940656/0.09750021/0.08787255/0.5052207",
          near(pA, c(0.30940656, 0.09750021, 0.08787255, 0.5052207), 1e-6),
          paste(sprintf("%.8f", pA), collapse = " "))
    check("A: pmatrix.msm(t=10) row 1 sums to 1 within 1e-9", abs(sum(pA) - 1) < 1e-9)
    soj <- exA$value[exA$quantity == "mean_sojourn"]
    check("A: sojourn.msm() = 5.869552/1.644897/2.287819",
          near(soj[1:3], c(5.869552, 1.644897, 2.287819), 1e-5), paste(round(soj[1:3], 6), collapse = " "))
    tot <- exA$value[exA$quantity == "total_los"]
    check("A: totlos.msm() = 8.815917/2.229817/1.747804 and Inf for the absorbing state",
          near(tot[1:3], c(8.815917, 2.229817, 1.747804), 1e-5) && !is.finite(tot[4]),
          paste(round(tot[1:3], 6), collapse = " "))
    gA <- rd(rA$dir, "qc", "ms_ms_guards.csv")
    check("A: G-2 fires -- the 44 State1->State3 and 4 State3->State1 moves the manual's Q forbids are reported as excluded",
          any(gA$id == "G-2" & gA$triggered) && grepl("n = 44", gA$message[gA$id == "G-2"], fixed = TRUE) &&
          grepl("n = 4", gA$message[gA$id == "G-2"], fixed = TRUE))
  }

  # ------------------------------------------------------------ anchor B ----
  cat("\n8.0b Anchor B -- mstate / ebmt3 (illness-death, exact transition times)\n")
  tmatB <- mstate::transMat(x = list(c(2, 3), c(3), c()), names = c("Tx", "PR", "RelDeath"))
  # mstate does not export ebmt3 as an object, so `mstate::ebmt3` errors;
  # utils::data() is the portable way to reach a package's shipped dataset.
  e3 <- local({ e <- new.env(); utils::data("ebmt3", package = "mstate", envir = e); e$ebmt3 })
  e3$prtime <- e3$prtime / 365.25; e3$rfstime <- e3$rfstime / 365.25
  msbmt <- mstate::msprep(time = c(NA, "prtime", "rfstime"), status = c(NA, "prstat", "rfsstat"),
                          data = e3, trans = tmatB,
                          keep = c("dissub", "age", "drmatch", "tcd", "prtime"))
  stopifnot(nrow(msbmt) == 5577)
  snB <- c("Tx", "PR", "RelDeath")
  bdf <- data.frame(id = msbmt$id, from = snB[msbmt$from], to = snB[msbmt$to],
                    Tstart = msbmt$Tstart, Tstop = msbmt$Tstop, status = msbmt$status,
                    dissub = as.character(msbmt$dissub), age = as.character(msbmt$age),
                    drmatch = as.character(msbmt$drmatch), tcd = as.character(msbmt$tcd),
                    stringsAsFactors = FALSE)
  b_csv <- file.path(msdir, "ebmt3.csv"); utils::write.csv(bdf, b_csv, row.names = FALSE)
  rB <- runms("B", c("--multistate", "--data", shQuote(b_csv), "--ms-id", "id",
                     "--ms-tstart", "Tstart", "--ms-tstop", "Tstop", "--ms-status", "status",
                     "--ms-from", "from", "--ms-to", "to", "--ms-states", shQuote("Tx,PR,RelDeath"),
                     "--engine", "mstate", "--ms-clock", "forward",
                     "--ms-timepoints", shQuote("1,3,5"), "--ms-time-units", "years",
                     "--ms-covariates", shQuote("tcd,dissub,age,drmatch"), "--exposure", "tcd",
                     "--los-boot", "0", "--prefix", "ms"))
  check("anchor B runs without error", rB$ok, if (!rB$ok) utils::tail(strsplit(rB$log, "\n")[[1]], 10) else "")
  if (rB$ok) {
    ttB <- rd(rB$dir, "tables", "ms_ms_transitions.csv")
    check("B: mstate::events() counts reproduced (Tx->PR 1169, Tx->RelDeath 458, PR->RelDeath 383)",
          identical(cnt_at(ttB, "Tx", "PR"), 1169L) && identical(cnt_at(ttB, "Tx", "RelDeath"), 458L) &&
          identical(cnt_at(ttB, "PR", "RelDeath"), 383L))
    cens_tx <- ttB$censored[ttB$from == "Tx"][1]; tot_tx <- ttB$total[ttB$from == "Tx"][1]
    check("B: events() 'no event' 577 and 'total entering' 2204 for Tx",
          identical(as.integer(cens_tx), 577L) && identical(as.integer(tot_tx), 2204L))
    check("B: T-1 row identity holds for every origin state (G-9)",
          all(vapply(unique(ttB$from), function(f) {
            r <- ttB[ttB$from == f, ]
            sum(r$n) + r$censored[1] == r$total[1]
          }, logical(1))))
    jB <- jread_ms(rB$dir, "ms")
    check("B: the modelled long table is n = 5577 rows with 2010 events",
          !is.null(jB) && identical(as.integer(jB$n_model_rows), 5577L) &&
          identical(as.integer(jB$n_model_events), 2010L),
          sprintf("rows=%s events=%s", jB$n_model_rows %||% NA, jB$n_model_events %||% NA))
    # The four c2 coefficients printed in ANCHORS.md B2 are the mstate
    # tutorial's OWN shared-baseline model (strata(to) plus a hand-built
    # platelet-recovery indicator `pr`), which is a different specification
    # from this engine's per-transition strata(trans) default. They are
    # therefore checked against the vignette recipe directly -- this is the
    # environment-reproduces-the-printed-vignette half of anchor B, next to
    # the end-to-end half above.
    m2 <- mstate::expand.covs(msbmt, c("dissub", "age", "drmatch", "tcd", "prtime"),
                              append = TRUE, longnames = FALSE)
    m2$pr <- 0; m2$pr[m2$trans == 3] <- 1
    c2 <- survival::coxph(survival::Surv(Tstart, Tstop, status) ~ dissub1.1 + dissub2.1 + age1.1 + age2.1 +
                            drmatch.1 + tcd.1 + dissub1.2 + dissub2.2 + age1.2 + age2.2 + drmatch.2 + tcd.2 +
                            dissub1.3 + dissub2.3 + age1.3 + age2.3 + drmatch.3 + tcd.3 + pr +
                            survival::strata(to), data = m2, method = "breslow")
    cf <- stats::coef(c2)
    check("B: mstate tutorial c2 coefficients tcd.1/dissub2.1/age2.3/pr = 0.429071/-0.297240/0.562484/-0.378633",
          near(unname(cf[c("tcd.1", "dissub2.1", "age2.3", "pr")]),
               c(0.429071, -0.297240, 0.562484, -0.378633), 1e-5))
    check("B: c2 is fitted on n = 5577 with 2010 events", c2$n == 5577L && c2$nevent == 2010L)
    hrB <- rd(rB$dir, "tables", "ms_ms_transition_hr.csv")
    check("B: the transition-specific hazard-ratio table uses the canonical effect_table column names",
          !is.null(hrB) && all(c("analysis_id", "term", "estimate", "ci_low", "ci_high", "p_value",
                                 "n_unweighted") %in% names(hrB)))
    hzmd <- table_text(rB$dir, "ms_ms_transition_hr.md")
    check("B: T-2 writes the reference category out in full as 'Reference' (PACK T-2, never '1.00 (ref)')",
          grepl("Reference", hzmd, fixed = TRUE) && !grepl("(ref)", hzmd, fixed = TRUE))
    # PACK T-2's header is two rows: origin spanning its destinations on top,
    # destination names below (the S4 repair of R-9 -- it used to be flattened
    # to a single "From X to Y" row plus a footnote sentence).
    check("B: T-2 columns are grouped by origin state under a two-level spanning header",
          grepl("| Transition from Tx to: ||", hzmd, fixed = TRUE) &&
          grepl("| Transition from PR to: |", hzmd, fixed = TRUE) &&
          grepl("|  | PR | RelDeath | RelDeath |", hzmd, fixed = TRUE))
    check("B: T-2 footnote carries the mandatory no-multiple-comparison-correction sentence",
          grepl("not adjusted for multiple comparisons", hzmd, fixed = TRUE))
    check("B: T-2 has no all-dash covariate block (factor levels are matched after make.names())",
          !grepl("| -- | -- | -- |", hzmd, fixed = TRUE))
    check("B: T-2 warns that transitions out of an intermediate state condition on a post-baseline variable (G-4)",
          grepl("conditional on a post-baseline variable", hzmd, fixed = TRUE))
  }

  # ------------------------------------------------------------ anchor C ----
  cat("\n8.0c Anchor C -- flexsurv / bosms3 (clock-forward Weibull, parametric)\n")
  snC <- c("NoBOS", "BOS", "Death")
  bos <- flexsurv::bosms3
  stopifnot(nrow(bos) > 0)
  cdf <- data.frame(id = bos$id, from = snC[bos$from], to = snC[bos$to], Tstart = bos$Tstart,
                    Tstop = bos$Tstop, status = bos$status, stringsAsFactors = FALSE)
  c_csv <- file.path(msdir, "bosms3.csv"); utils::write.csv(cdf, c_csv, row.names = FALSE)
  rC <- runms("C", c("--multistate", "--data", shQuote(c_csv), "--ms-id", "id",
                     "--ms-tstart", "Tstart", "--ms-tstop", "Tstop", "--ms-status", "status",
                     "--ms-from", "from", "--ms-to", "to", "--ms-states", shQuote("NoBOS,BOS,Death"),
                     "--engine", "flexsurv", "--ms-clock", "forward", "--ms-dist", "weibull",
                     "--ms-timepoints", shQuote("5,10"), "--ms-time-units", "years", "--los-boot", "0",
                     "--prefix", "ms"))
  check("anchor C runs without error", rC$ok, if (!rC$ok) utils::tail(strsplit(rC$log, "\n")[[1]], 10) else "")
  if (rC$ok) {
    ocC <- rd(rC$dir, "tables", "ms_ms_occupation.csv")
    p5 <- c(occ_at(ocC, "NoBOS", 5, "NoBOS"), occ_at(ocC, "NoBOS", 5, "BOS"), occ_at(ocC, "NoBOS", 5, "Death"))
    check("C: pmatrix.fs(t=5) row 1 = 0.3042199/0.2521696/0.4436105",
          near(p5, c(0.3042199, 0.2521696, 0.4436105), 1e-6), paste(sprintf("%.7f", p5), collapse = " "))
    p10 <- c(occ_at(ocC, "NoBOS", 10, "NoBOS"), occ_at(ocC, "NoBOS", 10, "BOS"), occ_at(ocC, "NoBOS", 10, "Death"))
    check("C: pmatrix.fs(t=10) row 1 = 0.09117016/0.12047936/0.7883505",
          near(p10, c(0.09117016, 0.12047936, 0.7883505), 1e-6), paste(sprintf("%.8f", p10), collapse = " "))
    check("C: both rows sum to 1 within 1e-9", abs(sum(p5) - 1) < 1e-9 && abs(sum(p10) - 1) < 1e-9)
  }

  # ------------------------------------------------------------ anchor D ----
  cat("\n8.0d Anchor D -- survival / NAFLD (counting-process form, 5 states)\n")
  ndata <- survival::tmerge(survival::nafld1[, 1:8], survival::nafld1, id = id,
                            death = event(futime, status))
  ndata <- survival::tmerge(ndata, subset(survival::nafld3, event == "nafld"), id, nafld = tdc(days))
  ndata <- survival::tmerge(ndata, subset(survival::nafld3, event == "diabetes"), id = id,
                            diabetes = tdc(days), e1 = cumevent(days))
  ndata <- survival::tmerge(ndata, subset(survival::nafld3, event == "htn"), id = id,
                            htn = tdc(days), e2 = cumevent(days))
  ndata <- survival::tmerge(ndata, subset(survival::nafld3, event == "dyslipidemia"), id = id,
                            lipid = tdc(days), e3 = cumevent(days))
  ndata <- survival::tmerge(ndata, subset(survival::nafld3,
                                          event %in% c("diabetes", "htn", "dyslipidemia")),
                            id = id, comorbid = cumevent(days))
  ndata$cstate <- with(ndata, factor(diabetes + htn + lipid, 0:3, c("0mc", "1mc", "2mc", "3mc")))
  ndata$event <- factor(with(ndata, ifelse(death, 4, comorbid)), 0:4,
                        c("censored", "1mc", "2mc", "3mc", "death"))
  ndata$age1 <- ndata$age + ndata$tstart / 365.25
  ndata$age2 <- ndata$age + ndata$tstop / 365.25
  ddf <- data.frame(id = ndata$id, age1 = ndata$age1, age2 = ndata$age2,
                    event = as.character(ndata$event), cstate = as.character(ndata$cstate),
                    male = ndata$male, nafld = ndata$nafld, stringsAsFactors = FALSE)
  d_csv <- file.path(msdir, "nafld.csv"); utils::write.csv(ddf, d_csv, row.names = FALSE)
  rD <- runms("D", c("--multistate", "--data", shQuote(d_csv), "--ms-id", "id",
                     "--ms-tstart", "age1", "--ms-tstop", "age2", "--ms-event", "event",
                     "--ms-istate", "cstate", "--ms-censor-label", "censored",
                     "--ms-states", shQuote("0mc,1mc,2mc,3mc,death"),
                     "--engine", "survival", "--ms-clock", "forward",
                     "--ms-timepoints", shQuote("60,70,80"), "--ms-time-units", "years",
                     "--ms-covariates", shQuote("nafld,male"), "--los-boot", "0", "--prefix", "ms"))
  check("anchor D runs without error", rD$ok, if (!rD$ok) utils::tail(strsplit(rD$log, "\n")[[1]], 10) else "")
  if (rD$ok) {
    ttD <- rd(rD$dir, "tables", "ms_ms_transitions.csv")
    cellD <- list(c("0mc", "1mc", 1829), c("0mc", "2mc", 70), c("0mc", "3mc", 4), c("0mc", "death", 263),
                  c("1mc", "2mc", 1843), c("1mc", "3mc", 28), c("1mc", "death", 243),
                  c("2mc", "3mc", 1048), c("2mc", "death", 417), c("3mc", "death", 441))
    check("D: survcheck() transitions table reproduced cell by cell (10 cells)",
          all(vapply(cellD, function(w) identical(cnt_at(ttD, w[1], w[2]), as.integer(w[3])), logical(1))))
    censD <- vapply(c("0mc", "1mc", "2mc", "3mc"), function(s) as.integer(ttD$censored[ttD$from == s][1]),
                    integer(1))
    check("D: survcheck() censored column = 5705/4567/3687/2220",
          identical(unname(censD), c(5705L, 4567L, 3687L, 2220L)))
    jD <- jread_ms(rD$dir, "ms")
    # ANCHORS.md D's own eight pure counting identities.
    id1 <- identical(as.integer(jD$n_observed_transitions), 6186L)
    id2 <- identical(as.integer(jD$n_subjects), 17549L)
    colsum <- function(s) sum(ttD$n[ttD$to == s])
    id3 <- identical(as.integer(colsum("1mc")), 1829L)
    id4 <- identical(as.integer(colsum("2mc")), 1913L)
    id5 <- identical(as.integer(colsum("3mc")), 1080L)
    id6 <- identical(as.integer(colsum("death")), 1364L)
    id7 <- identical(as.integer(sum(ttD$n)), 6186L)
    evD <- rd(rD$dir, "qc", "ms_ms_survcheck_events.csv")
    z1 <- vapply(c("1mc", "2mc", "3mc", "death"), function(s)
      sum(evD$n_subjects[evD$state == s & as.character(evD$n_transitions) %in% c("0", "1")]), numeric(1))
    id8 <- all(z1 == 17549)
    check("D: identity 1 -- 6186 transitions in total", id1)
    check("D: identity 2 -- 17549 unique identifiers", id2)
    check("D: identity 3 -- column 1mc sums to 1829", id3)
    check("D: identity 4 -- column 2mc sums to 70+1843 = 1913", id4)
    check("D: identity 5 -- column 3mc sums to 4+28+1048 = 1080", id5)
    check("D: identity 6 -- column death sums to 263+243+417+441 = 1364", id6)
    check("D: identity 7 -- every transition cell sums to 6186", id7)
    check("D: identity 8 -- for each destination state, (0 transitions) + (1 transition) = 17549", id8,
          paste(z1, collapse = " "))
    check("D: 22683 observation intervals were read",
          grepl("22,683 observation intervals", table_text(rD$dir, "ms_ms_transitions.md"), fixed = TRUE))
  }

  # -------------------------------------------- 8.1 structural identities ----
  cat("\n8.1 Structural identities across all four engines\n")
  for (nm in c("A", "B", "C", "D")) {
    r <- get(paste0("r", nm))
    if (!isTRUE(r$ok)) next
    j <- jread_ms(r$dir, "ms")
    check(sprintf("%s: state occupation probabilities sum to 1 at every (starting state, time), max dev < 1e-9", nm),
          !is.null(j) && isTRUE(j$occupation_rowsum_ok) && j$occupation_rowsum_max_dev < 1e-9,
          sprintf("max dev = %.3g", j$occupation_rowsum_max_dev %||% NA))
    check(sprintf("%s: transition-count row identity holds (G-9)", nm), isTRUE(j$transition_identity_ok))
    los <- rd(r$dir, "tables", "ms_ms_los.csv")
    if (!is.null(los)) {
      hz <- j$horizon
      check(sprintf("%s: expected length of stay sums to the horizon (%s)", nm, format(hz)),
            abs(sum(los$los) - hz) < 1e-8 * max(1, hz),
            sprintf("sum = %.10f, horizon = %.10f", sum(los$los), hz))
    }
    oc <- rd(r$dir, "tables", "ms_ms_occupation.csv")
    check(sprintf("%s: every occupation probability is inside [0,1]", nm),
          all(oc$prob >= -1e-12 & oc$prob <= 1 + 1e-12))
    t3 <- table_text(r$dir, "ms_ms_occupation.md")
    check(sprintf("%s: T-3 prints the explicit **Total** row (PACK T-3)", nm),
          grepl("**Total**", t3, fixed = TRUE) && grepl("**1.00**", t3, fixed = TRUE))
  }

  # ------------- competing-risks degeneration: the two halves must agree -----
  # PACK appendix A.1's own "the two must be on the same scale" check:
  # competing risks IS
  # the degenerate multistate model, so the multistate engine's state
  # occupation probabilities on a competing-risks-shaped input must equal the
  # cause-specific CIFs the legacy half of this module reports.
  cat("\n8.1b Competing-risks degeneration: multistate occupation probability == CIF\n")
  crcp <- data.frame(id = seq_len(nrow(d)), tstart = 0, tstop = d$etime,
                     istate = "Event free",
                     event = ifelse(d$status == 0, "censored", ifelse(d$status == 1, "PCM", "Death")),
                     stringsAsFactors = FALSE)
  cr_csv <- file.path(msdir, "mgus2_cp.csv"); utils::write.csv(crcp, cr_csv, row.names = FALSE)
  rE <- runms("cr_degenerate", c("--multistate", "--data", shQuote(cr_csv), "--ms-id", "id",
                                 "--ms-tstart", "tstart", "--ms-tstop", "tstop", "--ms-event", "event",
                                 "--ms-istate", "istate", "--ms-censor-label", "censored",
                                 "--ms-states", shQuote("Event free,PCM,Death"),
                                 "--engine", "survival", "--ms-clock", "forward",
                                 "--ms-timepoints", shQuote("60,120,240"), "--los-boot", "0", "--prefix", "ms"))
  check("competing-risks-shaped input runs through the multistate engine", rE$ok,
        if (!rE$ok) utils::tail(strsplit(rE$log, "\n")[[1]], 10) else "")
  if (rE$ok) {
    jE <- jread_ms(rE$dir, "ms")
    check("the degenerate structure is recognised and the guard report points at the csHR/sdHR half",
          isTRUE(jE$competing_risks_degenerate) &&
          grepl("Competing-risks degeneration",
                paste(readLines(file.path(rE$dir, "qc", "ms_ms_guards.md"), warn = FALSE), collapse = " "),
                fixed = TRUE))
    ocE <- rd(rE$dir, "tables", "ms_ms_occupation.csv")
    ciE <- cif_estimate(d, "etime", cr_status(d$status)$status_fac, NULL, c(60, 120, 240))
    for (tt in c(60, 120, 240)) {
      cif_pcm <- ciE$tidy$estimate[ciE$tidy$outcome == "1" & ciE$tidy$time == tt][1]
      ms_pcm <- occ_at(ocE, "Event free", tt, "PCM")
      check(sprintf("multistate occupation probability == cause-specific CIF for PCM at t=%d (PACK A.1)", tt),
            near(ms_pcm, cif_pcm, 1e-8), sprintf("multistate=%.10f cif=%.10f", ms_pcm, cif_pcm))
    }
  }

  # ------------------------------------------ 8.2 flag-effectiveness sweep ---
  # Every NEW switch must actually change something. A flag that produces
  # byte-identical output is an unwired flag, which is exactly the class of
  # plumbing bug this mechanical sweep replaces the old manual wiring review
  # with (replication-sop.md S2).
  cat("\n8.2 Flag-effectiveness sweep (every new switch must change the output)\n")
  base_args <- c("--multistate", "--data", shQuote(b_csv), "--ms-id", "id",
                 "--ms-tstart", "Tstart", "--ms-tstop", "Tstop", "--ms-status", "status",
                 "--ms-from", "from", "--ms-to", "to", "--ms-states", shQuote("Tx,PR,RelDeath"),
                 "--ms-clock", "forward", "--ms-timepoints", shQuote("1,3,5"),
                 "--ms-covariates", shQuote("tcd,dissub"), "--los-boot", "0", "--prefix", "ms")
  rbase <- runms("flag_base", base_args)
  check("flag sweep baseline runs", rbase$ok, if (!rbase$ok) utils::tail(strsplit(rbase$log, "\n")[[1]], 8) else "")
  sig_of <- function(dir) {
    fs <- sort(list.files(dir, recursive = TRUE))
    fs <- fs[!grepl("session_info|spec_used", fs)]
    stats::setNames(vapply(fs, function(f) as.character(tools::md5sum(file.path(dir, f))), character(1)), fs)
  }
  base_sig <- if (isTRUE(rbase$ok)) sig_of(rbase$dir) else NULL
  flag_case <- function(label, extra, expect_file = NULL) {
    rr <- runms(paste0("flag_", gsub("[^A-Za-z0-9]+", "_", label)), c(base_args, extra))
    if (!rr$ok) { check(sprintf("flag %s: runs", label), FALSE, utils::tail(strsplit(rr$log, "\n")[[1]], 6)); return(invisible(NULL)) }
    s <- sig_of(rr$dir)
    changed <- !identical(s, base_sig)
    if (!is.null(expect_file)) {
      changed <- changed && file.exists(file.path(rr$dir, expect_file))
    }
    check(sprintf("flag %s changes the output", label), changed,
          if (!changed) "produced byte-identical output to the baseline (unwired flag)" else "")
  }
  if (!is.null(base_sig)) {
    # --engine: every value must select a genuinely different estimator, so the
    # three exact-time engines are compared PAIRWISE rather than each against
    # the (auto-routed, therefore identical to mstate) baseline. The fourth
    # value, msm, is exercised on panel data by anchor A.
    eng_sig <- list()
    for (e in c("mstate", "flexsurv", "survival")) {
      rr <- runms(paste0("engine_", e), c(base_args, "--engine", e))
      check(sprintf("--engine %s runs", e), rr$ok, if (!rr$ok) utils::tail(strsplit(rr$log, "\n")[[1]], 6) else "")
      if (rr$ok) eng_sig[[e]] <- sig_of(rr$dir)
    }
    if (length(eng_sig) == 3) {
      prs <- list(c("mstate", "flexsurv"), c("mstate", "survival"), c("flexsurv", "survival"))
      for (p in prs) {
        check(sprintf("--engine %s and --engine %s produce different output (each value really swaps the engine)",
                      p[1], p[2]), !identical(eng_sig[[p[1]]], eng_sig[[p[2]]]))
      }
    }
    flag_case("--ms-clock reset", c("--engine", "flexsurv", "--ms-clock", "reset", "--ms-sim-m", "200"))
    flag_case("--no-arrow-counts", "--no-arrow-counts")
    flag_case("--arrow-rates", "--arrow-rates")
    flag_case("--state-colors", "--state-colors")
    flag_case("--stack-layout mirrored", c("--ms-group", "tcd", "--stack-layout", "mirrored"))
    flag_case("--stack-order", c("--stack-order", shQuote("Tx,PR,RelDeath")))
    flag_case("--occprob-style lines", c("--occprob-style", "lines"))
    flag_case("--occprob-style contrast", c("--ms-group", "tcd", "--occprob-style", "contrast"))
    flag_case("--hr-display forest", c("--hr-display", "forest"), "figures/ms_ms_hr_forest.png")
    flag_case("--hr-display both", c("--hr-display", "both"), "figures/ms_ms_hr_forest.png")
    flag_case("--no-los", "--no-los")
    flag_case("--los-caliber alive", c("--los-caliber", "alive"))
    flag_case("--effect-phrasing juxtaposed", c("--effect-phrasing", "juxtaposed"))
    flag_case("--ci-sep to", c("--ci-sep", "to"))
    flag_case("--ci-sep comma", c("--ci-sep", "comma"))
    flag_case("--swimmer", "--swimmer", "figures/ms_ms_swimmer.png")
    flag_case("--sankey", "--sankey", "figures/ms_ms_sankey.png")
    flag_case("--ms-group", c("--ms-group", "tcd"))
    flag_case("--ms-horizon", c("--ms-horizon", "3"))
    flag_case("--ms-sparse-threshold", c("--ms-sparse-threshold", "5000"))
    flag_case("--labels", c("--labels", shQuote("tcd=T-cell depletion;Tx=Transplant")))
  }
  # Two switches cannot show an effect on the ebmt3 illness-death model
  # because that model has nothing for them to act on: it has no backward
  # transition (so --reverse-style has no arrow to restyle) and no observed
  # transition outside the model (so --ms-exclude-reason has nothing to
  # explain). They are swept on the cav panel model instead, which is
  # reversible AND, under the msm manual's own Q, forbids two transitions the
  # data do contain.
  rev_base <- c("--multistate", "--data", shQuote(cav_csv), "--ms-id", "PTNUM",
                "--ms-time", "years", "--ms-state", "state", "--ms-states", shQuote("1,2,3,4"),
                "--engine", "msm", "--ms-clock", "forward",
                "--ms-qmatrix", shQuote("0,.25,0,.25;.166,0,.166,.166;0,.25,0,.25;0,0,0,0"),
                "--ms-deathexact", "4", "--ms-timepoints", "10", "--los-boot", "0", "--prefix", "ms")
  rrev0 <- runms("rev_base", rev_base)
  if (isTRUE(rrev0$ok)) {
    rev_sig <- sig_of(rrev0$dir)
    for (fc in list(list("--reverse-style dashed", c("--reverse-style", "dashed")),
                    list("--ms-exclude-reason", c("--ms-exclude-reason", shQuote("clinically implausible"))))) {
      rr <- runms(paste0("rev_", gsub("[^A-Za-z0-9]+", "_", fc[[1]])), c(rev_base, fc[[2]]))
      check(sprintf("flag %s changes the output (reversible model)", fc[[1]]),
            rr$ok && !identical(sig_of(rr$dir), rev_sig),
            if (isTRUE(rr$ok)) "" else utils::tail(strsplit(rr$log, "\n")[[1]], 6))
    }
  }
  # --engine auto must PRINT its routing reason and pick by data shape.
  rauto <- runms("engine_auto", base_args)
  check("--engine auto routes exact-time data to mstate and prints the reason",
        rauto$ok && grepl("engine=mstate -- auto:", rauto$log, fixed = TRUE) &&
        grepl("exact transition times are available", rauto$log, fixed = TRUE))
  rauto2 <- runms("engine_auto_panel", c("--multistate", "--data", shQuote(cav_csv), "--ms-id", "PTNUM",
                                         "--ms-time", "years", "--ms-state", "state",
                                         "--ms-clock", "forward", "--ms-timepoints", "10", "--los-boot", "0", "--prefix", "ms"))
  check("--engine auto routes panel data to msm and prints the reason",
        rauto2$ok && grepl("engine=msm -- auto:", rauto2$log, fixed = TRUE) &&
        grepl("panel data", rauto2$log, fixed = TRUE))

  # ---------------------------------------------- typed refusals (guards) ----
  cat("\n8.2b Typed refusals\n")
  rno <- runms("no_clock", c("--multistate", "--data", shQuote(b_csv), "--ms-id", "id",
                             "--ms-tstart", "Tstart", "--ms-tstop", "Tstop", "--ms-status", "status",
                             "--ms-from", "from", "--ms-to", "to", "--ms-timepoints", "5"))
  check("missing --ms-clock is refused (V-3: the time scale must be declared, never guessed)",
        !rno$ok && grepl("MS_MS_MISSING_CLOCK", rno$log))
  rshape <- runms("bad_shape", c(base_args, "--engine", "msm"))
  check("--engine msm on exact-time data is refused with a shape error",
        !rshape$ok && grepl("MS_MS_ENGINE_SHAPE", rshape$log))
  rshape2 <- runms("bad_shape2", c("--multistate", "--data", shQuote(cav_csv), "--ms-id", "PTNUM",
                                   "--ms-time", "years", "--ms-state", "state", "--engine", "mstate",
                                   "--ms-clock", "forward", "--ms-timepoints", "10", "--los-boot", "0"))
  check("--engine mstate on panel data is refused with a shape error",
        !rshape2$ok && grepl("MS_MS_ENGINE_SHAPE", rshape2$log))
  rclock <- runms("bad_clock", c(base_args, "--engine", "mstate", "--ms-clock", "reset"))
  check("--ms-clock reset with --engine mstate is refused and points at flexsurv",
        !rclock$ok && grepl("MS_MS_CLOCK_ENGINE", rclock$log) && grepl("flexsurv", rclock$log))
  rcea <- runms("cea", c(base_args, "--ms-cohort-simulation"))
  check("G-10: a cost-effectiveness Markov cohort simulation is refused as out of scope",
        !rcea$ok && grepl("MS_MS_OUT_OF_SCOPE", rcea$log))
  rmk <- runms("markov", c(base_args, "--test-markov"))
  if (requireNamespace("markovMSM", quietly = TRUE)) {
    check("--test-markov runs when markovMSM is installed", rmk$ok)
  } else {
    check("--test-markov gives a typed refusal naming markovMSM and the fallback when it is absent",
          !rmk$ok && grepl("MS_MISSING_PACKAGE", rmk$log) && grepl("markovMSM", rmk$log) &&
          grepl("--ms-clock", rmk$log))
  }
  rspec <- runms("ms_spec", c(base_args, "--spec", shQuote(file.path(tmp, "nope.yaml"))))
  check("--spec is refused in multistate mode (it is the legacy reader)",
        !rspec$ok && grepl("MS_INVALID_PARAMETER", rspec$log))

  # =====================================================================
  # 8.2c S4 repair regressions (acceptance/reports/multistate-s3.md R-1..R-12)
  # =====================================================================
  cat("\n8.2c S4 repair regressions\n")

  # --- R-2: every engine must return an interval for the occupation table ----
  for (nm in c("A", "B", "C", "D")) {
    r <- get(paste0("r", nm))
    if (!isTRUE(r$ok)) next
    oc <- rd(r$dir, "tables", "ms_ms_occupation.csv")
    check(sprintf("%s: T-3 carries 95%% CIs for the occupation probabilities (R-2)", nm),
          !is.null(oc) && "conf.low" %in% names(oc) && any(is.finite(oc$conf.low)) &&
          all(oc$conf.low[is.finite(oc$conf.low)] <= oc$prob[is.finite(oc$conf.low)] + 1e-9))
    t3 <- table_text(r$dir, "ms_ms_occupation.md")
    check(sprintf("%s: the T-3 footnote no longer claims the engine does not return intervals (R-2)", nm),
          !grepl("this engine does not return them", t3, fixed = TRUE) &&
          grepl("95% CIs are", t3, fixed = TRUE))
  }

  # --- R-2: T-4 bootstrap intervals, including the Difference column ---------
  rboot <- runms("los_boot", c(base_args, "--ms-group", "tcd", "--los-boot", "12"))
  check("--los-boot runs and reports how many resamples converged", rboot$ok,
        if (!rboot$ok) utils::tail(strsplit(rboot$log, "\n")[[1]], 6) else "")
  if (rboot$ok) {
    t4 <- table_text(rboot$dir, "ms_ms_los.md")
    jb <- jread_ms(rboot$dir, "ms")
    check("T-4 prints a bootstrap 95% CI in every group column and in the Difference column (R-2)",
          grepl("(mean, 95% CI)", t4, fixed = TRUE) && grepl("Difference", t4, fixed = TRUE) &&
          grepl("(95% CI)", t4, fixed = TRUE))
    check("the T-4 footnote states the bootstrap and the number of resamples that converged (R-2)",
          grepl("subject-level bootstrap with n = 12 resamples", t4, fixed = TRUE))
    check("the bootstrap actually resampled (converged replicates are counted and reported)",
          !is.null(jb) && isTRUE(jb$los_boot_requested == 12) && isTRUE(jb$los_boot_ok > 0),
          sprintf("ok = %s", jb$los_boot_ok %||% NA))
  }
  rnoboot <- runms("los_noboot", c(base_args, "--los-boot", "0"))
  if (isTRUE(rnoboot$ok)) {
    check("--los-boot 0 says WHICH step is missing rather than blaming the engine (R-2)",
          grepl("comes from a subject-level bootstrap, which was not requested",
                table_text(rnoboot$dir, "ms_ms_los.md"), fixed = TRUE))
  }

  # --- R-2/R-3 direct: the formatter's two degradation modes -----------------
  check("ms_fmt_ci(degrade='point') keeps the point estimate when no interval was computed (T-3)",
        identical(ms_fmt_ci(0.42, NA, NA, "dash", fmt = ms_fmt_prob), "0.42"))
  check("ms_fmt_ci(degrade='dash') blanks a cell whose interval is unbounded (R-3)",
        identical(ms_fmt_ci(1.39e-07, 0, Inf, "dash", degrade = "dash"), "--"))
  check("ms_fmt_ci still renders a normal interval unchanged",
        identical(ms_fmt_ci(2.50, 1.50, 4.00, "dash"), "2.50 (1.50-4.00)"))
  # W-5's per-number digit rule is unchanged by the degrade switch: a value
  # within 0.05 of 1 keeps three decimals even inside an interval.
  check("ms_fmt_ci keeps W-5's per-element digit rule (a near-1 endpoint stays at 3 decimals)",
        identical(ms_fmt_ci(1.14, 1.03, 1.27, "dash"), "1.14 (1.030-1.27)"))
  # A negative endpoint (only the T-4 Difference column can produce one) must
  # not be run together with a hyphen separator into "-0.2--0.1".
  check("ms_fmt_ci switches to 'to' when an endpoint is negative, so the minus sign stays readable",
        identical(ms_fmt_ci(-0.3, -0.7, 0.1, "dash", fmt = ms_fmt_time), "-0.3 (-0.7 to 0.1)"))
  check("ms_hr_degenerate() flags exactly the unidentified estimates (R-3)",
        identical(ms_hr_degenerate(c(1.14, 1.39e-07, 2.0, 0.5), c(1.03, 0, 1.1, 0),
                                   c(1.27, Inf, Inf, 0.9)),
                  c(FALSE, TRUE, TRUE, TRUE)))

  # --- R-3 end to end: a non-convergent transition must never print 0.000 ----
  set.seed(20250814)
  dg_rows <- list()
  for (i in 1:300) {
    grp <- if (i %% 2 == 0) "hi" else "lo"
    t0 <- 0; cur <- "A"; k <- 0
    while (k < 4) {
      k <- k + 1
      dt <- round(stats::runif(1, 0.3, 2.0), 3)
      nxt <- if (cur == "A") sample(c("B", "Death", "(censored)"), 1, prob = c(.5, .2, .3))
             else if (cur == "B") sample(c("A", "Death", "(censored)"), 1, prob = c(.4, .25, .35))
             else "(censored)"
      if (i == 11 && k == 1) nxt <- "C"   # the one and only A -> C transition
      dg_rows[[length(dg_rows) + 1]] <- data.frame(id = i, tstart = t0, tstop = t0 + dt, istate = cur,
                                                   event = nxt, grp = grp, stringsAsFactors = FALSE)
      t0 <- t0 + dt
      if (nxt %in% c("Death", "(censored)")) break
      cur <- nxt
    }
  }
  dg_csv <- file.path(msdir, "degenerate.csv")
  utils::write.csv(do.call(rbind, dg_rows), dg_csv, row.names = FALSE)
  rdg <- runms("degenerate", c("--multistate", "--data", shQuote(dg_csv), "--ms-id", "id",
                               "--ms-tstart", "tstart", "--ms-tstop", "tstop", "--ms-event", "event",
                               "--ms-istate", "istate", "--ms-censor-label", shQuote("(censored)"),
                               "--ms-states", shQuote("A,B,C,Death"), "--ms-clock", "forward",
                               "--ms-timepoints", shQuote("1,3"), "--ms-covariates", "grp",
                               "--exposure", "grp", "--los-boot", "0", "--prefix", "ms"))
  check("a model with a single-event transition still runs end to end", rdg$ok,
        if (!rdg$ok) utils::tail(strsplit(rdg$log, "\n")[[1]], 8) else "")
  if (rdg$ok) {
    t2dg <- table_text(rdg$dir, "ms_ms_transition_hr.md")
    hrdg <- rd(rdg$dir, "tables", "ms_ms_transition_hr.csv")
    cvf <- rd(rdg$dir, "qc", "ms_ms_hr_convergence.csv")
    check("R-3: the unidentified transition prints -- and never a bare 0.000",
          !grepl("| 0.000 |", t2dg, fixed = TRUE) && grepl("| -- |", t2dg, fixed = TRUE))
    check("R-3: the T-2 footnote names the transition the model could not bound",
          grepl("did not return a bounded hazard ratio (A -> C)", t2dg, fixed = TRUE))
    check("R-3: qc/ records the degenerate transition together with the coxph convergence warning",
          !is.null(cvf) && nrow(cvf) >= 1 && any(grepl("beta may be infinite", cvf$fit_warning)),
          if (is.null(cvf)) "no ms_hr_convergence.csv" else "")
    gdg <- rd(rdg$dir, "qc", "ms_ms_guards.csv")
    check("R-3: guard G-3 fires and names the non-identified transition",
          any(gdg$id == "G-3" & gdg$triggered) &&
          grepl("Non-identified transition", gdg$message[gdg$id == "G-3"], fixed = TRUE))
    # R-9: the two-level grouped header PACK T-2 writes verbatim.
    check("R-9: T-2 has the two-level header, origin row spanning its destinations",
          grepl("| Transition from A to: |||", t2dg, fixed = TRUE) &&
          grepl("|  | B | C | Death | A | Death |", t2dg, fixed = TRUE))
    # R-10a / R-10b / R-11a / R-11c in the same draft.
    ddg <- paste(readLines(file.path(rdg$dir, "draft", "ms_ms_draft.md"), warn = FALSE), collapse = "\n")
    check("R-10a: the sparse/unbounded transition gets its honest sentence in the Results subsection",
          grepl("Due to the relatively small number of participants making the A -> C", ddg, fixed = TRUE))
    check("R-10b: Observed transitions reports progression and reversion separately, naming the commonest",
          grepl("Progression events accounted for", ddg, fixed = TRUE) &&
          grepl("reversions to a less severe state", ddg, fixed = TRUE) &&
          grepl("most commonly", ddg, fixed = TRUE))
    check("R-11a: Methods lists the permitted transitions, not only their number",
          grepl("The model allowed 5 transitions: A to B, A to C", ddg, fixed = TRUE))
    check("R-11b: the exposure is not also counted inside its own adjustment set",
          grepl("with grp as the covariate(s) of primary interest, adjusted for no further covariates",
                t2dg, fixed = TRUE))
    check("R-11c: a share below 1% is written <1% in the drafted text as well as in the table (W-5)",
          grepl("1 (<1%) moved to C", ddg, fixed = TRUE))
    check("R-4: G-7's rule reaches Methods even when no gap was found",
          grepl("No follow-up gaps were detected", ddg, fixed = TRUE))
  }

  # --- R-4: a model WITH follow-up gaps must state the carry-forward rule ----
  gp <- utils::read.csv(dg_csv, stringsAsFactors = FALSE)
  gp$tstart[seq(2, nrow(gp), by = 7)] <- gp$tstart[seq(2, nrow(gp), by = 7)] + 0.15
  gp <- gp[gp$tstop > gp$tstart, , drop = FALSE]
  gap_csv <- file.path(msdir, "gapped.csv"); utils::write.csv(gp, gap_csv, row.names = FALSE)
  rgap <- runms("gaps", c("--multistate", "--data", shQuote(gap_csv), "--ms-id", "id",
                          "--ms-tstart", "tstart", "--ms-tstop", "tstop", "--ms-event", "event",
                          "--ms-istate", "istate", "--ms-censor-label", shQuote("(censored)"),
                          "--ms-states", shQuote("A,B,C,Death"), "--ms-clock", "forward",
                          "--ms-timepoints", shQuote("1,3"), "--los-boot", "0", "--prefix", "ms"))
  if (isTRUE(rgap$ok)) {
    dgap <- paste(readLines(file.path(rgap$dir, "draft", "ms_ms_draft.md"), warn = FALSE), collapse = "\n")
    ggap <- rd(rgap$dir, "qc", "ms_ms_guards.csv")
    check("R-4: when G-7 triggers, Methods states the carry-forward rule (it used to say nothing)",
          any(ggap$id == "G-7" & ggap$triggered) &&
          grepl("follow-up gap(s) between a participant's observation intervals were detected",
                dgap, fixed = TRUE) &&
          grepl("carried forward until the next recorded state", dgap, fixed = TRUE))
    # R-5: this run has no --ms-covariates, so Methods must not claim hazard ratios.
    check("R-5: with no covariates the Methods estimand list does not promise hazard ratios",
          grepl("No covariates were modelled", dgap, fixed = TRUE) &&
          !grepl("We estimated the number of observed transitions between states, transition-specific",
                 dgap, fixed = TRUE))
  } else {
    check("R-4: the gapped model runs", FALSE, utils::tail(strsplit(rgap$log, "\n")[[1]], 6))
  }

  # --- R-6 / R-7: captions follow the style flags, juxtaposed names its subject
  rstyle <- runms("style", c(base_args, "--ms-group", "tcd", "--occprob-style", "contrast",
                             "--effect-phrasing", "juxtaposed", "--ci-sep", "to",
                             "--hr-display", "both", "--swimmer", "--sankey",
                             "--stack-order", shQuote("RelDeath,PR,Tx")))
  check("the contrast/forest/swimmer/sankey combination runs", rstyle$ok,
        if (!rstyle$ok) utils::tail(strsplit(rstyle$log, "\n")[[1]], 8) else "")
  if (rstyle$ok) {
    dst <- paste(readLines(file.path(rstyle$dir, "draft", "ms_ms_draft.md"), warn = FALSE), collapse = "\n")
    check("R-6: the contrast figure gets the contrast caption, not the stacked-plot definition",
          grepl("Difference in probabilities and associated 95% confidence interval", dst, fixed = TRUE) &&
          !grepl("A stacked probability plot represents", dst, fixed = TRUE))
    check("R-6: the opt-in forest, swimmer and sankey figures all get a legend",
          grepl("Transition-specific hazard ratios.**", dst, fixed = TRUE) &&
          grepl("Individual state trajectories.**", dst, fixed = TRUE) &&
          grepl("Sankey diagram showing the start and end states", dst, fixed = TRUE))
    check("R-7: the juxtaposed sentence names the contrast and writes 'hazard ratio [HR]' once",
          grepl("vs ", dst, fixed = TRUE) && grepl("hazard ratio [HR],", dst, fixed = TRUE) &&
          length(gregexpr("hazard ratio [HR],", dst, fixed = TRUE)[[1]]) == 1 &&
          grepl(": HR, ", dst, fixed = TRUE))
  }
  rord <- runms("stackorder_caption", c(base_args, "--stack-order", shQuote("RelDeath,PR,Tx")))
  if (isTRUE(rord$ok)) {
    check("R-6: an explicit --stack-order names the adjacent bands that form the composite state",
          grepl("The bands are stacked in the order RelDeath, PR, Tx",
                paste(readLines(file.path(rord$dir, "draft", "ms_ms_draft.md"), warn = FALSE),
                      collapse = "\n"), fixed = TRUE))
  }

  # --- the figures are drawn inside try(silent = TRUE), so their EXISTENCE has
  # to be asserted or a broken drawing path fails silently ---------------------
  fig_ok <- function(dir, name) {
    p <- file.path(dir, "figures", name)
    file.exists(p) && file.info(p)$size > 5000
  }
  check("F-1 and F-2 are still drawn on the default settings",
        isTRUE(rbase$ok) && fig_ok(rbase$dir, "ms_ms_statefig.png") &&
        fig_ok(rbase$dir, "ms_ms_occupation.png"))
  if (isTRUE(rstyle$ok)) {
    check("F-2 is still drawn with --occprob-style contrast (the new 95% CI band path)",
          fig_ok(rstyle$dir, "ms_ms_occupation.png"))
    check("the opt-in forest, swimmer and sankey figures are all written",
          fig_ok(rstyle$dir, "ms_ms_hr_forest.png") && fig_ok(rstyle$dir, "ms_ms_swimmer.png") &&
          fig_ok(rstyle$dir, "ms_ms_sankey.png"))
  }
  rlines <- runms("occ_lines", c(base_args, "--ms-group", "tcd", "--occprob-style", "lines"))
  if (isTRUE(rlines$ok)) {
    check("F-2 is still drawn with --occprob-style lines and gets the lines caption (R-6)",
          fig_ok(rlines$dir, "ms_ms_occupation.png") &&
          grepl("The lines are not stacked",
                paste(readLines(file.path(rlines$dir, "draft", "ms_ms_draft.md"), warn = FALSE),
                      collapse = "\n"), fixed = TRUE))
  }
  # R-12: the faceted F-2 must accept and use the per-group sample sizes. The
  # panel title cannot be read back out of a PNG, so the contract asserted here
  # is that the argument is wired and the figure still renders through it.
  gtest <- file.path(tmp, "ms_r12.png")
  occ_two <- list(`T-cell depleted` = rd(rbase$dir, "tables", "ms_ms_occupation.csv"),
                  `No depletion` = rd(rbase$dir, "tables", "ms_ms_occupation.csv"))
  occ_two <- lapply(occ_two, function(o) o[o$from_state == o$from_state[1], , drop = FALSE])
  r12 <- tryCatch({
    ms_fig_occupation(occ_two, c("Tx", "PR", "RelDeath"), gtest, state_labels = NULL,
                      group_n = list(`T-cell depleted` = 1234, `No depletion` = 970))
    TRUE
  }, error = function(e) conditionMessage(e))
  check("R-12: the faceted occupation figure takes per-panel sample sizes and renders",
        isTRUE(r12) && file.exists(gtest) && file.info(gtest)$size > 5000,
        if (!isTRUE(r12)) as.character(r12) else "")

  # --- R-8: a reversible pair's two labels cannot share a coordinate ---------
  ca <- c(0.25, 0.5); cb <- c(0.55, 0.5)
  o_ab <- ms_arrow_label_offset(ca, cb, 1)
  o_ba <- ms_arrow_label_offset(cb, ca, 1)
  mid <- c(mean(c(ca[1], cb[1])), mean(c(ca[2], cb[2])))
  check("R-8: the two directions of a reversible transition get different label positions",
        !isTRUE(all.equal(o_ab, o_ba)) && abs(o_ab[2] - o_ba[2]) > 0.05)
  check("R-8: the two labels sit symmetrically on either side of the arrow, still centred on it",
        near(o_ab[1], mid[1], 1e-9) && near(o_ba[1], mid[1], 1e-9) &&
        near((o_ab[2] + o_ba[2]) / 2, mid[2], 1e-9) && o_ab[2] > mid[2] && o_ba[2] < mid[2])
  o_skip <- ms_arrow_label_offset(ca, c(0.85, 0.5), 2)
  check("R-8: a non-adjacent arc's label goes to the arc's own side and further out",
        o_skip[2] < mid[2] && abs(o_skip[2] - mid[2]) > abs(o_ab[2] - mid[2]))

  # --- F-4: the swimmer legend must not sit on top of a trajectory ----------
  # legend("top") put the key INSIDE the plot region, where it hid the top two
  # of the 40 sampled participants outright. ms_legend_above() anchors the box
  # in the top margin instead; the placement is checkable because legend()
  # returns its rectangle in user coordinates.
  lg_png <- file.path(tmp, "ms_legend_above.png")
  grDevices::png(lg_png, width = 900, height = 700, res = 110)
  graphics::par(mar = c(4, 4, 5, 1))
  graphics::plot(NA, xlim = c(0, 10), ylim = c(0.5, 40.5), xlab = "", ylab = "")
  lg_rect <- ms_legend_above(list(cex = 0.7, ncol = 3,
    legend = c("dotted: before HD", "solid: in HD", "dashed: after leaving HD",
               "blue: entry", "red: exit", "black: terminal event"),
    lty = c(3, 1, 2, NA, NA, NA), pch = c(NA, NA, NA, 16, 16, 16),
    col = c("grey25", "grey25", "grey25", "steelblue3", "firebrick", "black")))
  lg_usr <- graphics::par("usr")
  grDevices::dev.off()
  check("F-4: the swimmer legend is drawn wholly above the data region, not over a trajectory",
        is.list(lg_rect) && is.finite(lg_rect$h) && (lg_rect$top - lg_rect$h) >= lg_usr[4],
        sprintf("legend bottom = %.4f, top of data region = %.4f",
                (lg_rect$top %||% NA) - (lg_rect$h %||% NA), lg_usr[4]))

  # --- R-1: PACK V-4 ruling 3's sentence, asserted VERBATIM ------------------
  # AUC.test's p-value is itself a bootstrap quantity (10 replicas by default),
  # so which branch a real dataset lands in is not stable enough to hang the
  # wording assertion on. The wording is therefore pinned here, on both
  # verdicts, and the live run below asserts only that the branch actually
  # taken is the one the engine reached.
  v4_verbatim <- paste("Because the Markov assumption did not hold, we adopted semi-Markov",
                       "('clock-reset') models as a clinically interpretable and parsimonious extension",
                       "that assumes that the time scale depends on the time spent in the previous state.")
  mk_rej <- ms_markov_sentence(list(times = c(1, 3), p_values = c(0.0008, 0.42), min_p = 0.0008,
                                    n_tests = 2, holds = FALSE), "years")
  mk_hold <- ms_markov_sentence(list(times = c(1, 3), p_values = c(0.31, 0.42), min_p = 0.31,
                                     n_tests = 2, holds = TRUE), "years")
  mk_na <- ms_markov_sentence(list(times = 1, p_values = numeric(0), min_p = NA_real_,
                                   n_tests = 0, holds = NA), "years")
  check("R-1: a rejected Markov test produces PACK V-4's verbatim semi-Markov response sentence",
        grepl("The Markovian property was assessed using the AUC.test (from the R package markovMSM)",
              mk_rej, fixed = TRUE) &&
        grepl("and did not hold", mk_rej, fixed = TRUE) &&
        grepl(v4_verbatim, mk_rej, fixed = TRUE) &&
        grepl("P = <0.001", mk_rej, fixed = TRUE))
  check("R-1: a Markov test that holds reports so and does NOT claim a clock-reset switch",
        grepl("and held", mk_hold, fixed = TRUE) && !grepl(v4_verbatim, mk_hold, fixed = TRUE) &&
        grepl("retained the Markov ('clock-forward') formulation", mk_hold, fixed = TRUE))
  check("R-1: a test that returned no usable statistic says so instead of asserting a verdict",
        grepl("could not be judged", mk_na, fixed = TRUE) &&
        !grepl("did not hold", mk_na, fixed = TRUE) && !grepl("and held", mk_na, fixed = TRUE))

  # --- R-1: the --test-markov LIVE path, and the V-4 sentence it must produce
  if (requireNamespace("markovMSM", quietly = TRUE)) {
    rmk2 <- runms("markov_live", c("--multistate", "--data", shQuote(b_csv), "--ms-id", "id",
                                   "--ms-tstart", "Tstart", "--ms-tstop", "Tstop",
                                   "--ms-status", "status", "--ms-from", "from", "--ms-to", "to",
                                   "--ms-states", shQuote("Tx,PR,RelDeath"), "--ms-clock", "forward",
                                   # One landmark time: AUC.test refits and
                                   # bootstraps the whole model at each one, and
                                   # this run exists to prove the live path works
                                   # end to end, not to fish for a verdict.
                                   "--ms-timepoints", "3", "--los-boot", "0",
                                   "--test-markov", "--prefix", "ms"))
    check("R-1: --test-markov completes on the live path with markovMSM installed", rmk2$ok,
          if (!rmk2$ok) utils::tail(strsplit(rmk2$log, "\n")[[1]], 10) else "")
    if (rmk2$ok) {
      dmk <- paste(readLines(file.path(rmk2$dir, "draft", "ms_ms_draft.md"), warn = FALSE), collapse = "\n")
      jmk <- jread_ms(rmk2$dir, "ms")
      v4 <- paste("Because the Markov assumption did not hold, we adopted semi-Markov",
                  "('clock-reset') models as a clinically interpretable and parsimonious extension",
                  "that assumes that the time scale depends on the time spent in the previous state.")
      said_no <- grepl("and did not hold", dmk, fixed = TRUE)
      said_yes <- grepl("and held", dmk, fixed = TRUE)
      check("R-1: the drafted Methods reports the AUC.test verdict, not just that a test was run",
            grepl("The Markovian property was assessed using the AUC.test (from the R package markovMSM)",
                  dmk, fixed = TRUE) && xor(said_no, said_yes))
      # The verdict written into the draft must be the verdict the engine
      # reached -- and the V-4 response sentence must appear if and only if the
      # assumption was rejected. Both directions are asserted, so this does not
      # silently pass if the data stop rejecting.
      check("R-1: the written verdict matches the engine's own, in both directions",
            !is.null(jmk) && identical(said_yes, isTRUE(jmk$markov_holds)) &&
            identical(said_no, isTRUE(!jmk$markov_holds)),
            sprintf("holds = %s, min p = %s", jmk$markov_holds %||% NA, jmk$markov_min_p %||% NA))
      check("R-1: the V-4 response sentence appears in the draft exactly when the test rejected",
            identical(said_no, grepl(v4, dmk, fixed = TRUE)),
            sprintf("holds = %s, min p = %s", jmk$markov_holds %||% NA, jmk$markov_min_p %||% NA))
      check("R-1: the test result is machine-readable in the results JSON",
            isTRUE(jmk$markov_test_run) && is.numeric(jmk$markov_min_p))
    }
  } else {
    check("R-1: markovMSM is installed so the live --test-markov path can be exercised", FALSE,
          "markovMSM missing -- the live branch cannot be verified in this environment")
  }
  # The clock-reset justification must belong to the TEST, not to the flag.
  rreset <- runms("reset_no_test", c(base_args, "--engine", "flexsurv", "--ms-clock", "reset",
                                     "--ms-sim-m", "100", "--los-boot", "0"))
  if (isTRUE(rreset$ok)) {
    check("R-1: --ms-clock reset alone does not claim the Markov assumption was tested and rejected",
          !grepl("Because the Markov assumption did not hold",
                 paste(readLines(file.path(rreset$dir, "draft", "ms_ms_draft.md"), warn = FALSE),
                       collapse = "\n"), fixed = TRUE))
  }
  # A failing analysis must not leave an empty output shell behind (R-1).
  rshell <- runms("empty_shell", c(base_args, "--engine", "mstate", "--ms-clock", "reset"))
  check("R-1: a refused run leaves no five-empty-directory output shell behind",
        !rshell$ok && !dir.exists(file.path(rshell$dir, "tables")) &&
        !dir.exists(file.path(rshell$dir, "draft")),
        paste(list.files(rshell$dir, recursive = TRUE, include.dirs = TRUE), collapse = ","))

  # --- ms_resample(): a bootstrap draw duplicates subjects, it does not thin --
  rs_msd <- list(shape = "cp", states = c("A", "B"),
                 cp = data.frame(id = c(1, 1, 2, 3), tstart = c(0, 1, 0, 0), tstop = c(1, 2, 3, 4),
                                 istate = c(1L, 1L, 1L, 1L), ev = c(0L, 2L, 2L, 0L)))
  rs <- ms_resample(rs_msd, c(1, 1, 3))
  check("ms_resample() duplicates a twice-drawn subject under a new id (a bootstrap, not a subsample)",
        nrow(rs$cp) == 5 && identical(sort(unique(rs$cp$id)), c(1L, 2L, 3L)) &&
        identical(as.integer(table(rs$cp$id)), c(2L, 2L, 1L)),
        sprintf("rows = %d", nrow(rs$cp)))

  # ------------------------------------------------ zero residual files ------
  check("no Rplots.pdf leaked into the working directory", !file.exists("Rplots.pdf"))
}

# ==================== 8.3 LEGACY BYTE-LEVEL REGRESSION ===================
cat("\n8.3 Legacy byte-level regression: no legacy command may change by one byte\n")

# (a) Portable, environment-independent half: the multistate-only flags must be
#     completely inert on a legacy command line. Running section 1's command
#     with every new switch appended must produce byte-identical files.
ms_only_flags <- c("--ms-clock", "forward", "--ms-timepoints", "1,2", "--ms-id", "id",
                   "--reverse-style", "dashed", "--no-arrow-counts", "--arrow-rates",
                   "--state-colors", "--stack-layout", "mirrored", "--stack-order", shQuote("a,b"),
                   "--occprob-style", "lines", "--hr-display", "forest", "--no-los",
                   "--los-caliber", "alive", "--effect-phrasing", "juxtaposed", "--ci-sep", "comma",
                   "--swimmer", "--sankey", "--ms-horizon", "9", "--ms-dist", "exp",
                   "--ms-sparse-threshold", "3", "--ms-group", "sex")
legacy_args <- c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                 "--event-labels", shQuote("1=PCM,2=Death"),
                 "--objective", "etiologic", "--covariates", "age,sex",
                 "--exposure", "mspike", "--treatment", "hi",
                 "--timepoints", "60,120,240", "--prefix", "cr")
rL1 <- run("legacy_plain", legacy_args)
rL2 <- run("legacy_with_ms_flags", c(legacy_args, ms_only_flags))
check("legacy command still runs after the upgrade", rL1$ok)
check("legacy command + every multistate-only flag still runs", rL2$ok)
if (rL1$ok && rL2$ok) {
  f1 <- sort(list.files(rL1$dir, recursive = TRUE))
  f2 <- sort(list.files(rL2$dir, recursive = TRUE))
  check("the same file set is produced with and without the multistate-only flags", identical(f1, f2))
  bad <- character(0)
  for (f in intersect(f1, f2)) {
    if (grepl("spec_used|session_info", f)) next   # both record their own --outdir
    if (!identical(as.character(tools::md5sum(file.path(rL1$dir, f))),
                   as.character(tools::md5sum(file.path(rL2$dir, f))))) bad <- c(bad, f)
  }
  check("every legacy output byte is unchanged by the presence of the multistate-only flags",
        length(bad) == 0, if (length(bad)) paste(bad, collapse = ", ") else "")
}

# (b) Recorded-baseline half: md5 of every file produced by eight legacy
#     command lines, captured from the code as it stood BEFORE this upgrade
#     (tests/legacy_baseline_manifest.csv). The manifest carries an environment
#     signature in its first row because the numbers themselves move with the
#     R and package versions -- a mismatch is reported as a skip, never as a
#     silent pass. provenance/*_spec_used.yaml is excluded: it records the
#     --outdir and --data ABSOLUTE PATHS, which differ per run by design.
man_path <- file.path(here, "legacy_baseline_manifest.csv")
if (!file.exists(man_path)) {
  check("tests/legacy_baseline_manifest.csv is present", FALSE)
} else {
  man <- utils::read.csv(man_path, stringsAsFactors = FALSE, colClasses = "character")
  env_row <- man[man$run == "#env", ][1, ]
  man <- man[man$run != "#env", ]
  pk <- c("survival", "cmprsk", "prodlim", "tidycmprsk", "riskRegression", "survey", "Hmisc")
  # The signature carries the PLATFORM as well as the R and package versions.
  # Without it, running this file inside the medstat-r Linux container matched a
  # signature recorded on native Windows, the comparison armed itself, and the
  # legitimately different bytes came back as 138 FAILURES instead of an honest
  # skip. A recorded byte baseline is platform-bound -- line endings, the C
  # library's formatting of borderline values and the PNG encoder all differ
  # across operating systems at identical package versions.
  sig_now <- paste(c(paste0("R", getRversion()),
                     paste0("OS", .Platform$OS.type), paste0("os", R.version$os),
                     vapply(pk, function(p) paste0(p, as.character(packageVersion(p))), character(1))),
                   collapse = "|")
  if (!identical(sig_now, env_row$file)) {
    base_plat <- sub("^.*\\|(OS[^|]*\\|os[^|]*)\\|.*$", "\\1", env_row$file)
    now_plat <- sprintf("OS%s|os%s", .Platform$OS.type, R.version$os)
    why <- if (!grepl("|OS", env_row$file, fixed = TRUE))
      "the baseline predates the platform field of this signature"
    else if (!identical(base_plat, now_plat))
      sprintf("PLATFORM differs (baseline %s, current %s)", base_plat, now_plat)
    else "the R or package versions differ"
    cat(sprintf("  [skip] recorded-baseline byte comparison SKIPPED -- %s\n", why))
    cat(sprintf(paste0("         A recorded byte baseline is bound to the platform and the package\n",
                       "         versions it was captured on; comparing across them would report\n",
                       "         legitimate differences as regressions. Re-record it here to re-arm.\n",
                       "         baseline: %s\n         current : %s\n"), env_row$file, sig_now))
  } else {
    LEGACY_CMDS <- list(
      full = legacy_args,
      weighted = c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                   "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "prognostic",
                   "--covariates", "age,sex", "--exposure", "mspike", "--treatment", "hi",
                   "--timepoints", "60,120,240", "--weights", "w", "--svy-strata", "strat",
                   "--svy-psu", "psu", "--rcs", "--rcs-nk", "4", "--allow-fg-multi-cif",
                   "--cycle-var", "cycle", "--raw-cause-var", "status", "--prefix", "cr"),
      cr03 = c("--data", shQuote(csv3), "--time", "etime", "--status", "status",
               "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
               "--covariates", "age,sex", "--exposure", "mspike", "--timepoints", "60,120,240",
               "--cycle-var", "cycle", "--raw-cause-var", "raw_cause", "--prefix", "cr"),
      cr03_forced = c("--data", shQuote(csv3), "--time", "etime", "--status", "status",
                      "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
                      "--covariates", "age,sex", "--exposure", "mspike", "--timepoints", "60,120,240",
                      "--cycle-var", "cycle", "--raw-cause-var", "raw_cause", "--force", "--prefix", "cr"),
      factor_treatment = c("--data", shQuote(rds_fac), "--time", "etime", "--status", "status",
                           "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
                           "--covariates", "age,sex", "--exposure", "mspike", "--treatment", "hi",
                           "--timepoints", "60,120,240", "--prefix", "cr"),
      labels = c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                 "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
                 "--covariates", "age,sex", "--exposure", "mspike", "--treatment", "hi",
                 "--timepoints", "60,120,240", "--labels", shQuote("mspike=M-spike;age=Age;sex=Sex"),
                 "--prefix", "cr"),
      labels_rcs = c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                     "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
                     "--covariates", "age,sex", "--exposure", "mspike",
                     "--timepoints", "60,120,240", "--rcs",
                     "--labels", shQuote("mspike=M-spike;age=Age;sex=Sex"), "--prefix", "cr"),
      scan_draft = c("--data", shQuote(csv), "--time", "etime", "--status", "status",
                     "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
                     "--covariates", "age,sex", "--exposure", "mspike", "--treatment", "hi",
                     "--timepoints", "60,120,240", "--scan-draft", shQuote(scan_path), "--prefix", "cr"))
    n_cmp <- 0L; n_bad <- 0L; bad_list <- character(0); n_missing <- 0L
    for (nm in names(LEGACY_CMDS)) {
      rr <- run(paste0("baseline_", nm), LEGACY_CMDS[[nm]])
      if (!rr$ok) { check(sprintf("baseline command '%s' runs", nm), FALSE); next }
      want <- man[man$run == nm, ]
      got <- sort(list.files(rr$dir, recursive = TRUE))
      # Both provenance files contain host/runtime metadata.  The baseline
      # signature already decides whether byte-level comparison is armed, but
      # session_info remains intrinsically dynamic (R and package build text),
      # just like spec_used carries the per-run absolute outdir.  It cannot be
      # a valid static scientific-output oracle; preserve its file-set check
      # while exclude it from the recorded content manifest comparison.
      got <- got[!grepl("spec_used|session_info", got)]
      want <- want[!grepl("session_info", want$file), ]
      # WP3-B adds run records without changing the legacy scientific files.
      new_files <- c("qc/cr_conditions.csv", "tables/cr_case_flow.csv")
      expected_files <- c(want$file, new_files)
      if (!setequal(got, expected_files)) {
        n_missing <- n_missing + 1L
        check(sprintf("baseline '%s' produces exactly the recorded file set", nm), FALSE,
              paste("extra:", paste(setdiff(got, expected_files), collapse = ","),
                    "missing:", paste(setdiff(expected_files, got), collapse = ",")))
        next
      }
      for (i in seq_len(nrow(want))) {
        n_cmp <- n_cmp + 1L
        h <- as.character(tools::md5sum(file.path(rr$dir, want$file[i])))
        if (!identical(h, want$md5[i])) { n_bad <- n_bad + 1L; bad_list <- c(bad_list, paste0(nm, "/", want$file[i])) }
      }
    }
    check(sprintf("all %d legacy output files are byte-identical to the pre-upgrade baseline", n_cmp),
          n_cmp > 0 && n_bad == 0 && n_missing == 0,
          if (n_bad) paste("changed:", paste(bad_list, collapse = ", ")) else "")
  }
}

# ===================== 9. WP-F1 regression assertions ======================
cat("\n9. WP-F1: survey domain (no filter-then-svydesign), interval label, F-3 legend, reference profile\n")

# ---- 9.1 F1.1: the complete-case set is a DOMAIN of the full design --------
# Fixture: the section-0 mgus2 data with a design of 20 strata x 2 PSUs, and
# EVERY row of stratum 3 / PSU 2 incomplete (hgb missing), plus two rows with no
# follow-up time. The old code rebuilt svydesign() on the filtered rows, which
# left stratum 3 with ONE PSU: survey's default survey.lonely.psu = "fail" then
# stopped the run, and any other setting gave a different SE from the domain.
with_lonely <- function(val, expr) {
  old <- getOption("survey.lonely.psu"); options(survey.lonely.psu = val)
  on.exit(options(survey.lonely.psu = old), add = TRUE)
  force(expr)
}
old_fit_cause_specific <- function(data, time, status_num, event_code, rhs_terms,
                                   weights, svy_strata, svy_psu, svy_nest) {
  # the pre-WP-F1 code path, kept verbatim in spirit: filter, then svydesign()
  data[[".cr_ev_tmp"]] <- as.integer(status_num == event_code)
  form <- stats::as.formula(sprintf("survival::Surv(%s, .cr_ev_tmp) ~ %s", time, paste(rhs_terms, collapse = " + ")))
  des <- survey::svydesign(ids = stats::as.formula(paste0("~", svy_psu)), strata = stats::as.formula(paste0("~", svy_strata)),
                           weights = stats::as.formula(paste0("~", weights)), data = data, nest = svy_nest)
  survey::svycoxph(form, design = des)
}
old_fit_finegray_weighted <- function(data, time, status_fac, event_code, rhs_terms,
                                      weights, svy_strata, svy_psu, svy_nest) {
  d2 <- data; d2[[".cr_status_fac"]] <- status_fac
  fg <- survival::finegray(stats::as.formula(sprintf("survival::Surv(%s, .cr_status_fac) ~ .", time)),
                           data = d2, etype = as.character(event_code), prefix = ".cr_fg_")
  fg[[time]] <- NULL
  fg$.fgsvyw <- fg[[".cr_fg_wt"]] * fg[[weights]]
  des_fg <- survey::svydesign(ids = stats::as.formula(paste0("~", svy_psu)), strata = stats::as.formula(paste0("~", svy_strata)),
                              weights = ~.fgsvyw, data = fg, nest = svy_nest)
  form <- stats::as.formula(sprintf("survival::Surv(.cr_fg_start, .cr_fg_stop, .cr_fg_status) ~ %s", paste(rhs_terms, collapse = " + ")))
  survey::svycoxph(form, design = des_fg)
}
se_of <- function(fit, term) unname(sqrt(diag(stats::vcov(fit)))[term])

dl <- d
dl$hgb[dl$strat == 3 & dl$psu == 2] <- NA
dl$etime[c(1, 2)] <- NA
crl <- cr_status(dl$status)
dl$.cr_status_num <- crl$status_num; dl$.cr_status_fac <- crl$status_fac
cc_vars_l <- c("etime", "status", "age", "sex", "hgb", "w", "strat", "psu", ".cr_status_num", ".cr_status_fac")
dl$.cr_cc <- stats::complete.cases(dl[, cc_vars_l])
des_l <- build_design(dl, weights = "w", svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE)
des_lc <- safe_domain(des_l, complete_vars = cc_vars_l)
d_lc <- des_lc$variables
terms_l <- c("age", "sex", "hgb")
check("9.1 fixture: one whole PSU (stratum 3, PSU 2) is complete-case dropped",
      sum(dl$strat == 3 & dl$psu == 2 & dl$.cr_cc) == 0 && sum(dl$strat == 3 & dl$psu == 1 & dl$.cr_cc) > 0)

old_err <- tryCatch({ with_lonely("fail", old_fit_cause_specific(d_lc, "etime", crl$status_num[dl$.cr_cc], 1, terms_l, "w", "strat", "psu", TRUE)); "" },
                    error = function(e) conditionMessage(e))
check("9.1 the OLD filter-then-svydesign path dies on this fixture (survey default lonely.psu = fail)",
      grepl("only one PSU", old_err), old_err)

lonely_before <- getOption("survey.lonely.psu")
cs_new <- tryCatch(with_lonely("fail", fit_cause_specific(d_lc, "etime", d_lc$.cr_status_num, 1, terms_l, design = des_lc)),
                   error = function(e) e)
check("9.1 fit_cause_specific(design=) runs on the thinned-stratum domain under survey's default option",
      !inherits(cs_new, "error"), if (inherits(cs_new, "error")) conditionMessage(cs_new) else "")
fg_new <- tryCatch(with_lonely("fail", fit_finegray_weighted(dl, "etime", 1, terms_l, weights = "w",
                                                              svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE)),
                   error = function(e) e)
check("9.1 fit_finegray_weighted() (full-row expansion + subset) runs on the same fixture",
      !inherits(fg_new, "error"), if (inherits(fg_new, "error")) conditionMessage(fg_new) else "")
check("9.1 the lonely-PSU option is restored after both fits", identical(getOption("survey.lonely.psu"), lonely_before))
if (!inherits(cs_new, "error") && !inherits(fg_new, "error")) {
  se_cs_new <- se_of(cs_new$fit, "hgb"); se_fg_new <- se_of(fg_new$fit, "hgb")
  se_cs_old <- with_lonely("average", se_of(old_fit_cause_specific(d_lc, "etime", d_lc$.cr_status_num, 1, terms_l,
                                                                    "w", "strat", "psu", TRUE), "hgb"))
  se_fg_old <- with_lonely("average", se_of(old_fit_finegray_weighted(d_lc[!is.na(d_lc$etime), ], "etime",
                                                                       d_lc$.cr_status_fac[!is.na(d_lc$etime)], 1, terms_l,
                                                                       "w", "strat", "psu", TRUE), "hgb"))
  check("9.1 cause-specific design-based SE differs from the filtered-design SE (domain keeps the empty PSU)",
        is.finite(se_cs_new) && is.finite(se_cs_old) && abs(se_cs_new / se_cs_old - 1) > 1e-3,
        sprintf("new=%.6f old(average)=%.6f", se_cs_new, se_cs_old))
  check("9.1 Fine-Gray design-based SE differs from the filtered-design SE",
        is.finite(se_fg_new) && is.finite(se_fg_old) && abs(se_fg_new / se_fg_old - 1) > 1e-3,
        sprintf("new=%.6f old(average)=%.6f", se_fg_new, se_fg_old))
  check("9.1 the Fine-Gray fit carries the survey domain and a finite design df",
        inherits(fg_new$design, "survey.design") && is.finite(fg_new$design_df) && fg_new$design_df > 0,
        sprintf("df=%s", format(fg_new$design_df)))
}

# no missing model variable at all -> the new code is numerically the old code
d_nm <- d
crn <- cr_status(d_nm$status)
d_nm$.cr_status_num <- crn$status_num; d_nm$.cr_status_fac <- crn$status_fac; d_nm$.cr_cc <- TRUE
des_nm <- build_design(d_nm, weights = "w", svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE)
des_nmc <- safe_domain(des_nm, complete_vars = c("etime", "age", "sex", ".cr_status_num"))
cs_nm_new <- with_lonely("adjust", fit_cause_specific(des_nmc$variables, "etime", des_nmc$variables$.cr_status_num, 1,
                                                     c("age", "sex"), design = des_nmc))
cs_nm_old <- with_lonely("adjust", old_fit_cause_specific(d_nm, "etime", d_nm$.cr_status_num, 1, c("age", "sex"),
                                                         "w", "strat", "psu", TRUE))
check("9.1 with no missingness the cause-specific design fit equals the old one (coef and SE)",
      isTRUE(all.equal(unname(stats::coef(cs_nm_new$fit)), unname(stats::coef(cs_nm_old)), tolerance = 1e-9)) &&
      isTRUE(all.equal(se_of(cs_nm_new$fit, "age"), se_of(cs_nm_old, "age"), tolerance = 1e-9)))
fg_nm_new <- with_lonely("adjust", fit_finegray_weighted(d_nm, "etime", 1, c("age", "sex"), weights = "w",
                                                        svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE))
fg_nm_old <- with_lonely("adjust", old_fit_finegray_weighted(d_nm, "etime", d_nm$.cr_status_fac, 1, c("age", "sex"),
                                                            "w", "strat", "psu", TRUE))
check("9.1 with no missingness the Fine-Gray design fit equals the old one (coef and SE)",
      isTRUE(all.equal(unname(stats::coef(fg_nm_new$fit)), unname(stats::coef(fg_nm_old)), tolerance = 1e-9)) &&
      isTRUE(all.equal(se_of(fg_nm_new$fit, "age"), se_of(fg_nm_old, "age"), tolerance = 1e-9)))

# end to end through the runner on the thinned-stratum fixture
lonely_csv <- file.path(tmp, "lonely.csv")
utils::write.csv(dl[, c("etime", "status", "age", "sex", "hgb", "w", "strat", "psu")], lonely_csv, row.names = FALSE)
r_lon <- run("lonely_weighted", c("--data", shQuote(lonely_csv), "--time", "etime", "--status", "status",
                                  "--event-labels", shQuote("1=PCM,2=Death"), "--objective", "etiologic",
                                  "--covariates", "age,sex,hgb", "--exposure", "hgb", "--timepoints", "60,120,240",
                                  "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--prefix", "cr"))
check("9.1 the weighted runner completes on the thinned-stratum fixture", r_lon$ok,
      if (!r_lon$ok) utils::tail(strsplit(r_lon$log, "\n")[[1]], 6) else "")
if (r_lon$ok && !inherits(cs_new, "error")) {
  et_l <- utils::read.csv(file.path(r_lon$dir, "tables", "cr_hazard_models.csv"))
  row_cs <- et_l[et_l$effect_type == "csHR" & et_l$term == "hgb" & et_l$analysis_id == "cause_specific_event1", ]
  check("9.1 the runner's csHR for hgb is the domain fit's exp(coef)",
        nrow(row_cs) == 1 && isTRUE(all.equal(row_cs$estimate, unname(exp(stats::coef(cs_new$fit)["hgb"])), tolerance = 1e-6)))
  check("9.1 the runner's complete-case N excludes the dropped PSU and the no-time rows",
        all(et_l$n_unweighted == sum(dl$.cr_cc)), sprintf("n=%s expected=%d", paste(unique(et_l$n_unweighted), collapse = ","), sum(dl$.cr_cc)))
}

# ---- 9.2 F1.2: every printed interval level follows --alpha ----------------
check("9.2 cr_ci_pct(): 0.05 -> 95, 0.1 -> 90, 0.025 -> 97.5, 0.01 -> 99",
      identical(c(cr_ci_pct(0.05), cr_ci_pct(0.1), cr_ci_pct(0.025), cr_ci_pct(0.01)), c("95", "90", "97.5", "99")))
check("9.2 cr_ci_label() builds the table/sentence label", identical(cr_ci_label(0.1), "90% CI"))
bad_alpha <- tryCatch({ cr_ci_pct(1.5); "" }, error = function(e) conditionMessage(e))
check("9.2 an alpha outside (0,1) is refused with MS_INVALID_PARAMETER", grepl("MS_INVALID_PARAMETER", bad_alpha))
r_a90 <- run("alpha90", c(legacy_args, "--alpha", "0.1"))
check("9.2 --alpha 0.1 runs", r_a90$ok, if (!r_a90$ok) utils::tail(strsplit(r_a90$log, "\n")[[1]], 6) else "")
if (r_a90$ok && rL1$ok) {
  t1_90 <- table_text(r_a90$dir, "cr_hazard_models.md"); t1_95 <- table_text(rL1$dir, "cr_hazard_models.md")
  check("9.2 Table 1 headers print the 90% level under --alpha 0.1 and never 95%",
        grepl("csHR (90% CI)", t1_90, fixed = TRUE) && grepl("sdHR (90% CI)", t1_90, fixed = TRUE) && !grepl("95% CI", t1_90, fixed = TRUE))
  check("9.2 Table 1 headers still print 95% at the default alpha",
        grepl("csHR (95% CI)", t1_95, fixed = TRUE) && grepl("sdHR (95% CI)", t1_95, fixed = TRUE))
  t2_90 <- table_text(r_a90$dir, "cr_cif_timepoints.md")
  check("9.2 the CIF table footnote states the 90% level", grepl("90% CI computed on the log(-log) scale", t2_90, fixed = TRUE))
  dt90 <- draft_text(r_a90$dir, "cr")
  check("9.2 drafted Methods/Results print 90% and never 95%",
        grepl("90% CI", dt90, fixed = TRUE) && grepl("90% confidence intervals", dt90, fixed = TRUE) && !grepl("95%", dt90, fixed = TRUE))
  hz90 <- utils::read.csv(file.path(r_a90$dir, "tables", "cr_hazard_models.csv"))
  hz95 <- utils::read.csv(file.path(rL1$dir, "tables", "cr_hazard_models.csv"))
  ar90 <- utils::read.csv(file.path(r_a90$dir, "tables", "cr_absolute_risk.csv"))
  check("9.2 effect-table ci_level records 0.9 (hazard and absolute-risk rows)",
        all(abs(hz90$ci_level - 0.9) < 1e-12) && all(abs(ar90$ci_level - 0.9) < 1e-12))
  w90 <- hz90$ci_high - hz90$ci_low; w95 <- hz95$ci_high - hz95$ci_low
  check("9.2 the hazard-ratio intervals really are narrower at 90% than at 95% (label matches the number)",
        all(w90[!is.na(w90)] < w95[!is.na(w95)]))
  cf90 <- utils::read.csv(file.path(r_a90$dir, "tables", "cr_cif_timepoints.csv"))
  cf95 <- utils::read.csv(file.path(rL1$dir, "tables", "cr_cif_timepoints.csv"))
  cw90 <- cf90$conf.high - cf90$conf.low; cw95 <- cf95$conf.high - cf95$conf.low
  ok_cw <- !is.na(cw90) & !is.na(cw95) & cw95 > 0
  check("9.2 the CIF intervals follow --alpha (narrower at 90% than at 95%)", any(ok_cw) && all(cw90[ok_cw] < cw95[ok_cw]))
  ar95 <- utils::read.csv(file.path(rL1$dir, "tables", "cr_absolute_risk.csv"))
  aw90 <- ar90$ci_high - ar90$ci_low; aw95 <- ar95$ci_high - ar95$ci_low
  ok_aw <- !is.na(aw90) & !is.na(aw95) & aw95 > 0
  check("9.2 the adjusted absolute-risk intervals follow --alpha (narrower at 90% than at 95%)",
        any(ok_aw) && all(aw90[ok_aw] < aw95[ok_aw]))
  check("9.2 point estimates do not move with --alpha",
        isTRUE(all.equal(hz90$estimate, hz95$estimate)) && isTRUE(all.equal(ar90$estimate, ar95$estimate)))
}
r_a15 <- run("alpha_bad", c(legacy_args, "--alpha", "1.5"))
check("9.2 the runner refuses --alpha 1.5 with MS_INVALID_PARAMETER",
      !r_a15$ok && grepl("MS_INVALID_PARAMETER", r_a15$log, fixed = TRUE))

# ---- 9.3 / 9.4 F1.3 + F1.4 (multistate engines) -----------------------------
if (have_ms) {
  if (exists("dst", inherits = FALSE)) {
    check("9.3 the F-3 contrast legend says the difference band is a normal approximation from the groups' intervals",
          grepl("The shaded difference band is a normal approximation", dst, fixed = TRUE) &&
          grepl("back-derived from that interval", dst, fixed = TRUE))
  } else {
    check("9.3 the contrast-style run produced a draft to inspect", FALSE)
  }
  # F1.4: the covariate profile is taken over SUBJECTS, not over long-format rows.
  lg_t <- data.frame(id = c(1, 1, 1, 2), x = c(10, 10, 10, 0), g = c("a", "a", "a", "b"), stringsAsFactors = FALSE)
  nd_t <- .ms_reference_newdata(lg_t, c("x", "g"))
  check("9.4 .ms_reference_newdata(): numeric covariate mean is over subjects (5), not long rows (7.5)",
        isTRUE(all.equal(nd_t$x, 5)), sprintf("got %s", format(nd_t$x)))
  check("9.4 .ms_reference_newdata(): categorical covariate sits at its reference level", identical(as.character(nd_t$g), "a"))
  fl_occ <- file.path(tmp, "ms", "engine_flexsurv", "tables", "ms_ms_occupation.md")
  mt_occ <- file.path(tmp, "ms", "flag_base", "tables", "ms_ms_occupation.md")
  if (file.exists(fl_occ) && file.exists(mt_occ)) {
    fl_txt <- paste(readLines(fl_occ, warn = FALSE), collapse = " "); mt_txt <- paste(readLines(mt_occ, warn = FALSE), collapse = " ")
    check("9.4 the flexsurv covariate-route occupation footnote states the reference profile",
          grepl("covariates at their subject-level mean (numeric) or reference level (categorical)", fl_txt, fixed = TRUE))
    check("9.4 the mstate route's occupation footnote does not carry the flexsurv profile sentence",
          !grepl("reference covariate profile", mt_txt, fixed = TRUE))
  } else {
    check("9.4 the flexsurv and mstate occupation tables exist to inspect", FALSE)
  }
}

check("9 no Rplots.pdf leaked into the working directory", !file.exists("Rplots.pdf"))

# ------------------------------------------- 10. absolute risk, raw status col ----
# Regression (WP-I0): riskRegression::CSC() drops response-like columns named
# status/time/entry and, in the collision branch, removes the FIRST data column
# by negative logical indexing. An unused raw column named `status` (the real
# response lives in another column) with a predictor in column 1 therefore lost
# that predictor ("object 'hi' not found" -> MS_MODEL_DID_NOT_CONVERGE). The
# fix hands CSC exactly the declared model columns.
cat("10. Absolute-risk route with an unused raw status column and the predictor in column 1
")
d10 <- d
d10$ev <- d10$status                    # the declared response column
d10$status <- 99L                       # unused raw column that collides with CSC internals
d10$time <- d10$etime                   # second colliding name
d10 <- d10[, c("hi", setdiff(names(d10), "hi"))]
sf10 <- factor(d10$ev, levels = c(0, 1, 2))
ar10 <- tryCatch(absolute_risk_ate(d10, "etime", sf10, "hi", c("age", "sex"), 1, c(120, 240)),
                 error = function(e) e)
check("10.1 absolute_risk_ate() fits with an unused raw status/time column and the treatment in column 1",
      !inherits(ar10, "error"), if (inherits(ar10, "error")) conditionMessage(ar10) else "")
if (!inherits(ar10, "error")) {
  check("10.2 the adjusted contrast keeps its CI and both groups are present",
        isTRUE(ar10$has_ci) && all(c("high", "low") %in% c(ar10$diff_risk$A, ar10$diff_risk$B)))
  d10b <- d10[, setdiff(names(d10), c("status", "time"))]
  ar10b <- absolute_risk_ate(d10b, "etime", sf10, "hi", c("age", "sex"), 1, c(120, 240))
  check("10.3 the estimate equals the one from the same data without the unused columns",
        isTRUE(all.equal(ar10$diff_risk$estimate, ar10b$diff_risk$estimate, tolerance = 1e-10)))
}
csv10 <- file.path(tmp, "mgus2_rawstatus.csv")
utils::write.csv(d10, csv10, row.names = FALSE)
r10 <- run("rawstatus", c("--data", shQuote(csv10), "--time", "etime", "--status", "ev",
                          "--objective", "etiologic", "--covariates", "age,sex",
                          "--exposure", "mspike", "--treatment", "hi", "--timepoints", "120,240",
                          "--prefix", "cr"))
check("10.4 the full runner completes with the raw status column present", r10$ok,
      if (!r10$ok) utils::tail(strsplit(r10$log, "
")[[1]], 6) else "")
check("10.5 the absolute-risk table was written",
      file.exists(file.path(r10$dir, "tables", "cr_absolute_risk.csv")))
check("10 no Rplots.pdf leaked into the working directory", !file.exists("Rplots.pdf"))

# ----------------------------------------------------------------- summary ----
cat("\n")
cat(sprintf("PASS %d / FAIL %d\n", n_pass, length(fails)))
if (length(fails)) {
  cat(sprintf("FAILED (%d):\n", length(fails)))
  for (fl in fails) cat("  -", fl, "\n")
  quit(status = 1)
} else {
  cat("All checks passed.\n")
  quit(status = 0)
}
