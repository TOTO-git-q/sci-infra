#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_samplesize.R end to end AND cross-validate
# every engine's numeric output against an independent authoritative source
# (R base power.prop.test/power.t.test, the audit's own gsDesign::nEvents
# reference, or the source package's OWN documented worked example). This is
# the module's direct answer to research/phase2/audit3p-sample-size.md: the
# audit's headline finding was that three independent third-party skills each
# hand-wrote the log-rank event-count formula and each silently dropped the
# same allocation factor, landing at ~25-50% of the correct answer with no
# test ever catching it. Every assertion below is a NUMBER cross-check, not
# just "did it exit 0".
#
#   Rscript tests/run_smoke_test.R
#
# No network, no data file. Exits non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_samplesize.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "samplesize_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
n_pass <- 0L
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  if (isTRUE(ok)) n_pass <<- n_pass + 1L
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
close_enough <- function(a, b, tol) !is.na(a) && !is.na(b) && abs(a - b) <= tol

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  # Every argument is shQuote()d individually: on Unix system2() hands the
  # joined string to sh -c, so an unquoted ';' inside a value (e.g. --pm-args
  # "type=b;parameters=30;...") is a COMMAND SEPARATOR and silently truncates
  # the argument list. Windows cmd does not split on ';', which is why this
  # only ever surfaced when the suite first ran on Linux (container route).
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), vapply(args, shQuote, character(1)), "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
jread <- function(dir, prefix) {
  f <- file.path(dir, paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
methods_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_methods.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# -------------------------------------------- 1. mean_2sample vs R base pwr ----
cat("\n1. mean_2sample cross-validated against pwr::pwr.t.test and R base power.t.test\n")
r1 <- run("mean2", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1",
                     "--alpha", "0.05", "--power", "0.8", "--prefix", "m2"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 5) else "")
if (r1$ok) {
  j1 <- jread(r1$dir, "m2")
  ref <- ceiling(stats::power.t.test(delta = 0.5, sd = 1, sig.level = 0.05, power = 0.8)$n)
  check("n1 matches R base power.t.test (Cohen's d = 0.5, alpha=.05, power=.8)",
        !is.null(j1) && identical(as.integer(j1$n1), as.integer(ref)),
        sprintf("engine=%s ref=%s", j1$n1, ref))
  check("n_total = 2 * n1 for a balanced two-arm design",
        !is.null(j1) && j1$n_total == 2 * j1$n1)
}

# ------------------------------------------------- 2. unequal ratio search ----
cat("\n2. mean_2sample with --ratio 2 matches an independent pwr.t2n.test power check\n")
r2 <- run("mean2_ratio", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1",
                          "--ratio", "2", "--prefix", "m2r"))
check("runs without error", r2$ok)
if (r2$ok) {
  j2 <- jread(r2$dir, "m2r")
  sv <- file.path(tmp, "ratio_probe.R")
  writeLines(c(
    'library(pwr)',
    sprintf('p <- pwr.t2n.test(n1=%d, n2=%d, d=0.5, sig.level=0.05)$power', j2$n1, j2$n2),
    sprintf('p_less <- pwr.t2n.test(n1=%d, n2=%d, d=0.5, sig.level=0.05)$power', j2$n1 - 1, ceiling((j2$n1 - 1) * 2)),
    'cat(sprintf("power_at_n=%.6f power_at_n_minus_1=%.6f\\n", p, p_less))'
  ), sv)
  sres <- suppressWarnings(system2("Rscript", shQuote(sv), stdout = TRUE, stderr = TRUE))
  pw_line <- sres[grepl("^power_at_n", sres)]
  check("ratio-search n1 is the SMALLEST n1 reaching >=80% power (n1 reaches it, n1-1 does not)",
        length(pw_line) == 1 &&
          as.numeric(sub(".*power_at_n=([0-9.]+).*", "\\1", pw_line)) >= 0.8 &&
          as.numeric(sub(".*power_at_n_minus_1=([0-9.]+).*", "\\1", pw_line)) < 0.8,
        pw_line)
  check("n2 = ceiling(ratio * n1)", !is.null(j2) && j2$n2 == ceiling(j2$n1 * 2))
}

# ------------------------------------------- 3. survival_logrank vs gsDesign ----
cat("\n3. survival_logrank events reproduce the audit's own gsDesign::nEvents reference (196)\n")
r3 <- run("surv", c("--design", "survival_logrank", "--hr", "0.67", "--alpha", "0.05", "--power", "0.8",
                    "--event-prob", "0.4", "--prefix", "sv"))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 5) else "")
if (r3$ok) {
  j3 <- jread(r3$dir, "sv")
  check("events == 196 (audit reference: gsDesign::nEvents(hr=0.67,alpha=0.05,sided=2,beta=0.2,ratio=1))",
        !is.null(j3) && identical(as.integer(j3$events), 196L), sprintf("got %s", j3$events))
  check("events is NOT the audit's documented third-party bug value (49, missing the x4 allocation factor)",
        !is.null(j3) && !identical(as.integer(j3$events), 49L))
  check("n_total = ceiling(events / event_prob)", !is.null(j3) && j3$n_total == ceiling(j3$events / 0.4))
}
cat("  3b. events-only mode (no --event-prob) leaves n_total NA and SS-04 triggers\n")
r3b <- run("surv_noprob", c("--design", "survival_logrank", "--hr", "0.67", "--prefix", "svp"))
if (r3b$ok) {
  j3b <- jread(r3b$dir, "svp")
  check("n_total is NA without --event-prob", !is.null(j3b) && is.null(j3b$n_total))
  qc3b <- readLines(file.path(r3b$dir, "qc", "svp_qc.md"), warn = FALSE)
  check("SS-04 triggers when --event-prob is missing on a survival design",
        any(grepl("TRIGGERED.*SS-04", qc3b) | grepl("SS-04.*TRIGGERED", qc3b)))
}

# ---------------------------------------------------- 4. McNemar (TrialSize) ----
cat("\n4. prop_paired_mcnemar reproduces TrialSize::McNemar.Test's own documented example (59)\n")
r4 <- run("mcn", c("--design", "prop_paired_mcnemar", "--p10", "0.5", "--p01", "0.2", "--prefix", "mc"))
check("runs without error", r4$ok)
if (r4$ok) {
  j4 <- jread(r4$dir, "mc")
  check("n_total == 59 (TrialSize package's own worked example: McNemar.Test(0.05,0.2,0.2/0.5,.7))",
        !is.null(j4) && identical(as.integer(j4$n_total), 59L), sprintf("got %s", j4$n_total))
}

# --------------------------------------- 5. non-inferiority proportion/mean ----
cat("\n5. NI designs reproduce TrialSize's own documented worked examples\n")
# Audit E3: the signed convention (H0: p1 - p2 <= margin, --p1 = test arm)
# means the package's superiority example (test 0.85 vs control 0.65, true
# difference +0.2, superiority margin 0.05) is entered with --p1 = 0.85. The
# old call (--p1 0.65 --p2 0.85) only "worked" because the engine discarded
# the sign of p1 - p2; that true difference lies inside H0 and is now refused.
r5 <- run("pni", c("--design", "prop_2sample_ni", "--p1", "0.85", "--p2", "0.65", "--margin", "0.05", "--prefix", "pni"))
check("runs without error", r5$ok)
if (r5$ok) {
  j5 <- jread(r5$dir, "pni")
  # TrialSize::TwoSampleProportion.NIS(0.05,0.2,0.85,0.65,1,0.2,0.05) -> 97.54701 -> ceiling 98 per group
  check("n2 == 98 (ceiling of the package's documented 97.54701, k=1 so n1=n2)",
        !is.null(j5) && identical(as.integer(j5$n2), 98L), sprintf("got %s", j5$n2))
  check("draft states the significance test is one-sided (NI/superiority is inherently one-sided)",
        grepl("one-sided", methods_text(r5$dir, "pni")))
}
r6 <- run("mni", c("--design", "mean_2sample_ni", "--sigma", "0.1", "--margin", "-0.05", "--delta", "0", "--prefix", "mni"))
check("runs without error", r6$ok)
if (r6$ok) {
  j6 <- jread(r6$dir, "mni")
  # TrialSize::TwoSampleMean.NIS(0.05,0.2,0.1,1,-0.05,0) -> 50 per group (package's own documented example)
  check("n2 == 50 (package's documented example, k=1 so n1=n2)",
        !is.null(j6) && identical(as.integer(j6$n2), 50L), sprintf("got %s", j6$n2))
}

# ------------------------------------------ 6. prediction model (pmsampsize) ----
cat("\n6. prediction_model / prediction_model_validation reproduce pmsampsize/pmvalsampsize verbatim (audit section 2.1)\n")
r7 <- run("pm", c("--design", "prediction_model", "--pm-args", "type=b;parameters=30;cstatistic=0.78;prevalence=0.20", "--prefix", "pm"))
check("runs without error", r7$ok, if (!r7$ok) utils::tail(strsplit(r7$log, "\n")[[1]], 5) else "")
if (r7$ok) {
  j7 <- jread(r7$dir, "pm")
  check("n_total == 1556 (audit's own pmsampsize cross-check)", !is.null(j7) && identical(as.integer(j7$n_total), 1556L), sprintf("got %s", j7$n_total))
  check("events == 312", !is.null(j7) && identical(as.integer(j7$events), 312L), sprintf("got %s", j7$events))
}
r8 <- run("pmv", c("--design", "prediction_model_validation",
                   "--pm-args", "type=b;prevalence=0.20;cstatistic=0.78;cslope=1;oe=1;lpnormal=-0.5,0.5;cstatci=0.10",
                   "--prefix", "pmv"))
check("runs without error", r8$ok, if (!r8$ok) utils::tail(strsplit(r8$log, "\n")[[1]], 5) else "")
if (r8$ok) {
  j8 <- jread(r8$dir, "pmv")
  check("n_total == 7644 (audit's own pmvalsampsize cross-check)", !is.null(j8) && identical(as.integer(j8$n_total), 7644L), sprintf("got %s", j8$n_total))
}

# ------------------------------------------------------- 7. two proportions ----
cat("\n7. prop_2sample cross-validated against R base power.prop.test (order-of-magnitude, arcsine vs normal approx)\n")
r9 <- run("prop2", c("--design", "prop_2sample", "--p1", "0.1", "--p2", "0.2", "--prefix", "p2"))
check("runs without error", r9$ok)
if (r9$ok) {
  j9 <- jread(r9$dir, "p2")
  ref <- stats::power.prop.test(p1 = 0.1, p2 = 0.2, sig.level = 0.05, power = 0.8)$n
  check("n1 is within 5 of R base power.prop.test's normal-approx n (arcsine vs normal-approx is a known small systematic difference, not an error)",
        !is.null(j9) && close_enough(j9$n1, ref, 5), sprintf("engine=%s ref=%.2f", j9$n1, ref))
}

# ------------------------------------------------------------- 8. dropout ----
cat("\n8. --dropout inflates the RECRUIT total but never the analysable N or events\n")
r10 <- run("drop", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1",
                     "--dropout", "0.1", "--prefix", "dp"))
check("runs without error", r10$ok)
if (r10$ok) {
  j10 <- jread(r10$dir, "dp")
  check("n_total (analysable) is unchanged by dropout", !is.null(j10) && j10$n_total == 128L, sprintf("got %s", j10$n_total))
  # n_total_recruit is DEFINED as n1_recruit + n2_recruit for a two-arm
  # design (self-consistency, see section 8b below), not as
  # ceiling(n_total/(1-dropout)) computed independently -- the two can
  # differ by 1 (e.g. n1=n2=64, dropout=0.1: ceiling(64/0.9)=72 per arm,
  # sum=144, but ceiling(128/0.9)=143). Asserting the OLD independent
  # formula here would fail on this fixed build; the correct invariant is
  # self-consistency with the printed per-arm recruit numbers.
  check("n_total_recruit == n1_recruit + n2_recruit (self-consistent with the printed per-arm recruit numbers)",
        !is.null(j10) && j10$n_total_recruit == j10$n1_recruit + j10$n2_recruit,
        sprintf("n1_recruit=%s n2_recruit=%s n_total_recruit=%s", j10$n1_recruit, j10$n2_recruit, j10$n_total_recruit))
}
r11 <- run("drop_surv", c("--design", "survival_logrank", "--hr", "0.67", "--event-prob", "0.4",
                          "--dropout", "0.1", "--prefix", "dsv"))
if (r11$ok) {
  j11 <- jread(r11$dir, "dsv")
  check("events are NEVER inflated by --dropout (only recruitment N is)",
        !is.null(j11) && identical(as.integer(j11$events), 196L), sprintf("got %s", j11$events))
}

# --------------------------------------------------------- 9. QC guardrail ----
cat("\n9. SS-02 fires on a bare Cohen's-w chisq_assoc call; SS-05 fires on an extreme ratio\n")
r12 <- run("qc_w", c("--design", "chisq_assoc", "--w", "0.3", "--rows", "2", "--cols", "4", "--prefix", "qcw"))
if (r12$ok) {
  qc12 <- readLines(file.path(r12$dir, "qc", "qcw_qc.md"), warn = FALSE)
  check("SS-02 triggers for chisq_assoc (effect size is always a bare Cohen's w here)",
        any(grepl("TRIGGERED.*SS-02", qc12) | grepl("SS-02.*TRIGGERED", qc12)))
}
r13 <- run("qc_ratio", c("--design", "prop_2sample", "--p1", "0.1", "--p2", "0.2", "--ratio", "5", "--prefix", "qcr"))
if (r13$ok) {
  qc13 <- readLines(file.path(r13$dir, "qc", "qcr_qc.md"), warn = FALSE)
  check("SS-05 triggers for an extreme allocation ratio (5:1)",
        any(grepl("TRIGGERED.*SS-05", qc13) | grepl("SS-05.*TRIGGERED", qc13)))
}

# -------------------------------------------------------- 10. error paths ----
cat("\n10. Hard-error guardrails\n")
e1 <- run("bad_design", c("--design", "not_a_design"))
check("unknown --design is rejected", !e1$ok && grepl("MS_INVALID_PARAMETER", e1$log))
e2 <- run("bad_missing", c("--design", "mean_2sample", "--mean1", "0"))
check("missing required flag is rejected with a named message", !e2$ok && grepl("MS_INVALID_PARAMETER", e2$log) && grepl("mean2", e2$log))
e3 <- run("bad_dropout", c("--design", "correlation", "--r", "0.3", "--dropout", "1.5"))
check("--dropout outside [0,1) is rejected", !e3$ok && grepl("MS_INVALID_PARAMETER", e3$log))
e4 <- run("bad_gof", c("--design", "chisq_gof", "--props-null", "0.5,0.5", "--props-alt", "0.3,0.3,0.4"))
check("mismatched chisq_gof category counts is rejected", !e4$ok && grepl("MS_INVALID_PARAMETER", e4$log))
e5 <- run("bad_mean2_sd", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5"))
check("mean_2sample without --sd/--sd1+--sd2 is rejected", !e5$ok && grepl("MS_INVALID_PARAMETER", e5$log))

# ---------------------------------------------- 11. --scenarios monotonicity ----
cat("\n11. --scenarios: conservative >= base >= optimistic N, all from the SAME engine call\n")
r14 <- run("scen", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1",
                     "--scenarios", "--prefix", "sc"))
check("runs without error", r14$ok)
if (r14$ok) {
  scen <- utils::read.csv(file.path(r14$dir, "qc", "sc_scenarios.csv"))
  check("scenario table has 3 rows", nrow(scen) == 3)
  check("conservative (higher power target) N >= base N >= optimistic N",
        scen$n_total[scen$scenario == "conservative (higher power target)"] >=
          scen$n_total[scen$scenario == "base (as specified)"] &&
        scen$n_total[scen$scenario == "base (as specified)"] >=
          scen$n_total[scen$scenario == "optimistic (lower power target)"])
}
r15 <- run("scen_na", c("--design", "diagnostic_sens", "--sens", "0.8", "--prevalence", "0.3", "--scenarios", "--prefix", "scn"))
check("--scenarios on a non alpha/power design (diagnostic_*) does not crash, just skips the table",
      r15$ok && !file.exists(file.path(r15$dir, "qc", "scn_scenarios.csv")))

# ------------------------------------------ 12. --sided one, downward effects ----
cat("\n12. --sided one no longer crashes uniroot on a 'downward' effect (prop_2sample/prop_1sample/correlation)\n")
r16 <- run("sided_prop2", c("--design", "prop_2sample", "--p1", "0.30", "--p2", "0.42", "--sided", "one", "--prefix", "sp2"))
check("prop_2sample --sided one with p1 < p2 runs without error", r16$ok, if (!r16$ok) utils::tail(strsplit(r16$log, "\n")[[1]], 5) else "")
if (r16$ok) {
  j16 <- jread(r16$dir, "sp2")
  check("Cohen's h is reported unsigned (|h|), not the raw negative ES.h(0.30,0.42)",
        !is.null(j16) && j16$effect_value > 0, sprintf("got %s", j16$effect_value))
}
r17 <- run("sided_prop1", c("--design", "prop_1sample", "--p", "0.25", "--p0", "0.35", "--sided", "one", "--prefix", "sp1"))
check("prop_1sample --sided one with p < p0 runs without error", r17$ok, if (!r17$ok) utils::tail(strsplit(r17$log, "\n")[[1]], 5) else "")
r18 <- run("sided_corr", c("--design", "correlation", "--r", "-0.25", "--sided", "one", "--prefix", "scr"))
check("correlation --sided one with a negative r runs without error", r18$ok, if (!r18$ok) utils::tail(strsplit(r18$log, "\n")[[1]], 5) else "")
if (r18$ok) {
  j18 <- jread(r18$dir, "scr")
  check("correlation's reported r KEEPS its sign (unlike h) -- it is a real assumption, not a Cohen's-convention letter",
        !is.null(j18) && j18$effect_value < 0, sprintf("got %s", j18$effect_value))
}

# --------------------------------------------- 13. degenerate zero-effect inputs ----
cat("\n13. Degenerate zero-effect inputs are rejected with a named error, not a raw uniroot traceback\n")
e6 <- run("bad_prop_equal", c("--design", "prop_2sample", "--p1", "0.2", "--p2", "0.2"))
check("prop_2sample with p1 == p2 is rejected with MS_INVALID_PARAMETER", !e6$ok && grepl("MS_INVALID_PARAMETER", e6$log))
e6b <- run("bad_prop1_equal", c("--design", "prop_1sample", "--p", "0.3", "--p0", "0.3"))
check("prop_1sample with p == p0 is rejected with MS_INVALID_PARAMETER", !e6b$ok && grepl("MS_INVALID_PARAMETER", e6b$log))
e6c <- run("bad_corr_zero", c("--design", "correlation", "--r", "0"))
check("correlation with r == 0 is rejected with MS_INVALID_PARAMETER", !e6c$ok && grepl("MS_INVALID_PARAMETER", e6c$log))

# --------------------------------------------------- 14. NI --ratio convention ----
cat("\n14. --ratio 2 gives n2 == 2*n1 for the non-inferiority designs too (same convention as every other two-arm design)\n")
r19 <- run("mni_ratio", c("--design", "mean_2sample_ni", "--sigma", "10", "--margin", "-2", "--delta", "0", "--ratio", "2", "--prefix", "mnir"))
check("runs without error", r19$ok)
if (r19$ok) {
  j19 <- jread(r19$dir, "mnir")
  check("mean_2sample_ni: n2 == 2 * n1 (not the other way round)",
        !is.null(j19) && j19$n2 == 2 * j19$n1, sprintf("n1=%s n2=%s", j19$n1, j19$n2))
}
r20 <- run("pni_ratio", c("--design", "prop_2sample_ni", "--p1", "0.72", "--p2", "0.75", "--margin", "-0.10", "--ratio", "2", "--prefix", "pnir"))
check("runs without error", r20$ok)
if (r20$ok) {
  j20 <- jread(r20$dir, "pnir")
  check("prop_2sample_ni: n2 == 2 * n1 (not the other way round)",
        !is.null(j20) && j20$n2 == 2 * j20$n1, sprintf("n1=%s n2=%s", j20$n1, j20$n2))
}

# ------------------------------------------- 15. allocation-ratio phrase honesty ----
cat("\n15. The drafted allocation-ratio phrase is derived from n1:n2, so it can never disagree with the printed arm sizes\n")
r21 <- run("ratio_phrase", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--ratio", "2", "--prefix", "rp"))
check("runs without error", r21$ok)
if (r21$ok) {
  j21 <- jread(r21$dir, "rp")
  txt21 <- methods_text(r21$dir, "rp")
  g <- j21$n1; h <- j21$n2; while (h != 0) { t <- h; h <- g %% h; g <- t }
  expect_frag <- sprintf("%d:%d", j21$n1 / g, j21$n2 / g)
  check("allocation-ratio phrase matches the reduced n1:n2 fraction, not the raw --ratio flag verbatim",
        grepl(expect_frag, txt21, fixed = TRUE), sprintf("expected '%s' in: %s", expect_frag, txt21))
}
r21b <- run("ratio_phrase_half", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--ratio", "0.5", "--prefix", "rph"))
check("runs without error", r21b$ok)
if (r21b$ok) {
  txt21b <- methods_text(r21b$dir, "rph")
  check("a --ratio 0.5 run never renders the non-conventional '0.5:1' fraction",
        !grepl("0.5:1", txt21b, fixed = TRUE), txt21b)
}

# ------------------------------------------------ 16. per-design sentence wording ----
cat("\n16. Per-design sentence wording: pairs (paired designs), per-group N (ANOVA), diseased/without-disease (diagnostic_*)\n")
r22 <- run("paired_wording", c("--design", "mean_paired", "--mean-diff", "0.5", "--sd-diff", "1", "--prefix", "pw"))
check("runs without error", r22$ok)
if (r22$ok) {
  txt22 <- methods_text(r22$dir, "pw")
  check("mean_paired draft says 'pairs', not 'per group'", grepl("pairs", txt22, fixed = TRUE) && !grepl("per group", txt22, fixed = TRUE), txt22)
}
r23 <- run("mcnemar_wording", c("--design", "prop_paired_mcnemar", "--p10", "0.5", "--p01", "0.2", "--prefix", "mcw"))
check("runs without error", r23$ok)
if (r23$ok) check("prop_paired_mcnemar draft says 'pairs'", grepl("pairs", methods_text(r23$dir, "mcw"), fixed = TRUE))

r24 <- run("anova_wording", c("--design", "anova", "--k", "4", "--f", "0.25", "--prefix", "anw"))
check("runs without error", r24$ok)
if (r24$ok) {
  j24 <- jread(r24$dir, "anw")
  txt24 <- methods_text(r24$dir, "anw")
  check("anova draft reports the per-group N (n1), not just the grand total",
        !is.null(j24) && grepl(sprintf("%d per group", j24$n1), txt24, fixed = TRUE), txt24)
}

r25 <- run("dx_sens_wording", c("--design", "diagnostic_sens", "--sens", "0.8", "--prevalence", "0.3", "--prefix", "dsw"))
check("runs without error", r25$ok)
if (r25$ok) {
  txt25 <- methods_text(r25$dir, "dsw")
  check("diagnostic_sens draft states the diseased sub-count, not just the grand total", grepl("diseased", txt25, fixed = TRUE), txt25)
  check("diagnostic_sens draft does not repeat the confidence level in a redundant second sentence (MIN-03)",
        lengths(regmatches(txt25, gregexpr("confidence interval", txt25))) <= 1, txt25)
}
r25b <- run("dx_spec_wording", c("--design", "diagnostic_spec", "--spec", "0.9", "--prevalence", "0.3", "--prefix", "dsw2"))
check("runs without error", r25b$ok)
if (r25b$ok) check("diagnostic_spec draft states 'without disease', not 'diseased'", grepl("without disease", methods_text(r25b$dir, "dsw2"), fixed = TRUE))

r26 <- run("dx_auc_wording", c("--design", "diagnostic_auc", "--auc", "0.82", "--prevalence", "0.25", "--conf-width", "0.08", "--prefix", "daw"))
check("runs without error", r26$ok)
if (r26$ok) {
  j26 <- jread(r26$dir, "daw")
  txt26 <- methods_text(r26$dir, "daw")
  check("diagnostic_auc n1==178, n2==534, n_total==712 (presize::prec_auc's own worked example)",
        !is.null(j26) && j26$n1 == 178 && j26$n2 == 534 && j26$n_total == 712,
        sprintf("n1=%s n2=%s n_total=%s", j26$n1, j26$n2, j26$n_total))
  check("diagnostic_auc draft does not call the disease-status split 'group 1'/'group 2'",
        !grepl("group 1", txt26, fixed = TRUE) && !grepl("group 2", txt26, fixed = TRUE), txt26)
  check("diagnostic_auc citation is Hanley & McNeil 1982, NOT Obuchowski 2000",
        grepl("Hanley", txt26, fixed = TRUE) && !grepl("Obuchowski", txt26, fixed = TRUE), txt26)
}

# ------------------------------------------------- 17. degenerate --hr guardrail ----
cat("\n17. survival_logrank rejects a degenerate --hr (1 or negative) instead of shipping an empty draft under exit 0\n")
e7 <- run("bad_hr_one", c("--design", "survival_logrank", "--hr", "1.0", "--event-prob", "0.3"))
check("--hr 1 is rejected with MS_INVALID_PARAMETER", !e7$ok && grepl("MS_INVALID_PARAMETER", e7$log))
e8 <- run("bad_hr_neg", c("--design", "survival_logrank", "--hr", "-0.5", "--event-prob", "0.3"))
check("--hr -0.5 is rejected with MS_INVALID_PARAMETER", !e8$ok && grepl("MS_INVALID_PARAMETER", e8$log))

# --------------------------------------------------- 18. SS-01 wording honesty ----
cat("\n18. SS-01's pass message points at n_total_recruit, not n_total itself, as reflecting --dropout\n")
r27 <- run("ss01_wording", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--dropout", "0.1", "--prefix", "ssw"))
check("runs without error", r27$ok)
if (r27$ok) {
  qctxt27 <- paste(readLines(file.path(r27$dir, "qc", "ssw_qc.md"), warn = FALSE), collapse = " ")
  check("SS-01 pass message mentions n_total_recruit as what reflects --dropout",
        grepl("SS-01", qctxt27, fixed = TRUE) && grepl("n_total_recruit", qctxt27, fixed = TRUE), qctxt27)
}

# --------------------------------------------- 19. provenance/citation split ----
cat("\n19. Build-provenance text and CLI usage tips stay out of the paste-ready Methods draft\n")
r28 <- run("prov_split_surv", c("--design", "survival_logrank", "--hr", "0.67", "--event-prob", "0.4", "--prefix", "psv"))
check("runs without error", r28$ok)
if (r28$ok) {
  txt28 <- methods_text(r28$dir, "psv")
  prov28 <- paste(readLines(file.path(r28$dir, "provenance", "psv_table_provenance.txt"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft Methods sentence does not mention the internal audit file path", !grepl("research/phase2", txt28, fixed = TRUE), txt28)
  check("the provenance note is recorded under provenance, not in the reader-facing table", grepl("research/phase2", prov28, fixed = TRUE), prov28)
}
r29 <- run("prov_split_chisq", c("--design", "chisq_assoc", "--w", "0.3", "--rows", "2", "--cols", "3", "--prefix", "caw"))
check("runs without error", r29$ok)
if (r29$ok) {
  txt29 <- methods_text(r29$dir, "caw")
  check("chisq_assoc draft's Reference sentence does not carry a CLI usage tip after 'Reference:'",
        !grepl("ES.w2", txt29, fixed = TRUE), txt29)
}

# ------------------------------------- 20. survival_logrank ratio-phrase fix ----
cat("\n20. survival_logrank builds n2 = ceil(n1*ratio) like every other two-arm design, so the ratio phrase is never a nonsensical GCD-reduced fraction\n")
r30 <- run("surv_balanced_odd", c("--design", "survival_logrank", "--hr", "0.7", "--event-prob", "1", "--prefix", "sb"))
check("runs without error", r30$ok, if (!r30$ok) utils::tail(strsplit(r30$log, "\n")[[1]], 5) else "")
if (r30$ok) {
  j30 <- jread(r30$dir, "sb")
  txt30 <- methods_text(r30$dir, "sb")
  check("balanced (--ratio default 1) survival design gets EQUAL arms (n1 == n2), not a n1/n2-1 split off the raw event/event_prob total",
        !is.null(j30) && j30$n1 == j30$n2, sprintf("n1=%s n2=%s", j30$n1, j30$n2))
  check("n_total == n1 + n2 (never taken from events/event_prob independently)",
        !is.null(j30) && j30$n_total == j30$n1 + j30$n2, sprintf("n1=%s n2=%s n_total=%s", j30$n1, j30$n2, j30$n_total))
  check("no allocation-ratio clause is printed for a balanced design (arms are equal)",
        !grepl("allocation ratio", txt30, fixed = TRUE), txt30)
  check("draft never renders the old bug's nonsensical '124:123' fraction",
        !grepl("124:123", txt30, fixed = TRUE), txt30)
}
r31 <- run("surv_ratio2", c("--design", "survival_logrank", "--hr", "0.7", "--event-prob", "1", "--ratio", "2", "--prefix", "sr2"))
check("runs without error", r31$ok, if (!r31$ok) utils::tail(strsplit(r31$log, "\n")[[1]], 5) else "")
if (r31$ok) {
  j31 <- jread(r31$dir, "sr2")
  txt31 <- methods_text(r31$dir, "sr2")
  check("--ratio 2 survival design: n2 == 2 * n1 (built as one arm then the other, not n_total - n1)",
        !is.null(j31) && j31$n2 == 2 * j31$n1, sprintf("n1=%s n2=%s", j31$n1, j31$n2))
  check("n_total == n1 + n2", !is.null(j31) && j31$n_total == j31$n1 + j31$n2)
  check("ratio phrase reads a clean '1:2', not a large GCD-reduced fraction like '313:625'",
        grepl("1:2 allocation ratio", txt31, fixed = TRUE), txt31)
}

# ---------------------------- 21. prediction_model_validation citation fix ----
cat("\n21. prediction_model_validation cites Riley 2021 (PMID 34031906) + Archer 2021 (PMID 33150684), not Collins 2016 (PMID 26553135, a different method's resampling-study rule of thumb)\n")
r32 <- run("pmv_citation", c("--design", "prediction_model_validation",
                             "--pm-args", "type=b;prevalence=0.18;cstatistic=0.8;cslope=1;oe=1;lpnormal=-1.5,1.2;cstatci=0.1",
                             "--prefix", "pmvc"))
check("runs without error", r32$ok, if (!r32$ok) utils::tail(strsplit(r32$log, "\n")[[1]], 5) else "")
if (r32$ok) {
  txt32 <- methods_text(r32$dir, "pmvc")
  check("cites Riley et al. 2021 (PMID 34031906)", grepl("34031906", txt32, fixed = TRUE), txt32)
  check("cites Archer et al. 2021 (PMID 33150684)", grepl("33150684", txt32, fixed = TRUE), txt32)
  check("does NOT cite Collins 2016 (PMID 26553135) -- a resampling-study rule of thumb, not the method pmvalsampsize implements",
        !grepl("26553135", txt32, fixed = TRUE), txt32)
  check("pmvalsampsize's own console chatter ('Normal LP distribution ...') does not leak into stdout",
        !grepl("Normal LP distribution", r32$log, fixed = TRUE), r32$log)
}

# ----------------------------------------- 22. input-domain validation guards ----
cat("\n22. Input-domain guards reject nonsense/out-of-range inputs with MS_INVALID_PARAMETER instead of shipping a bad answer at exit 0 or a raw uniroot/atanh/asin traceback\n")
e9 <- run("bad_sd_negative", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "-1"))
check("--sd -1 is rejected with MS_INVALID_PARAMETER (not a signed Cohen's d leaking into the draft)",
      !e9$ok && grepl("MS_INVALID_PARAMETER", e9$log), e9$log)
e10 <- run("bad_p2_range", c("--design", "prop_2sample", "--p1", "0.1", "--p2", "1.2"))
check("--p2 1.2 (out of (0,1)) is rejected with MS_INVALID_PARAMETER, not a raw uniroot/asin traceback",
      !e10$ok && grepl("MS_INVALID_PARAMETER", e10$log), e10$log)
e11 <- run("bad_r_range", c("--design", "correlation", "--r", "1.5"))
check("--r 1.5 (out of (-1,1)) is rejected with MS_INVALID_PARAMETER, not a raw atanh traceback",
      !e11$ok && grepl("MS_INVALID_PARAMETER", e11$log), e11$log)
e12 <- run("bad_mean_equal", c("--design", "mean_2sample", "--mean1", "5", "--mean2", "5", "--sd", "1"))
check("--mean1 == --mean2 (zero effect) is rejected with MS_INVALID_PARAMETER",
      !e12$ok && grepl("MS_INVALID_PARAMETER", e12$log), e12$log)
e13 <- run("bad_f_zero", c("--design", "anova", "--k", "3", "--f", "0"))
check("--f 0 (zero effect) is rejected with MS_INVALID_PARAMETER",
      !e13$ok && grepl("MS_INVALID_PARAMETER", e13$log), e13$log)
e14 <- run("bad_gof_identical", c("--design", "chisq_gof", "--props-null", "0.5,0.5", "--props-alt", "0.5,0.5"))
check("--props-null == --props-alt (zero effect) is rejected with MS_INVALID_PARAMETER",
      !e14$ok && grepl("MS_INVALID_PARAMETER", e14$log), e14$log)
e15 <- run("bad_power_one", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--power", "1"))
check("--power 1 is rejected with MS_INVALID_PARAMETER (not the pwr uniroot upper-bound artefact 2000000000 printed as an answer)",
      !e15$ok && grepl("MS_INVALID_PARAMETER", e15$log), e15$log)
e16 <- run("bad_prevalence_range", c("--design", "diagnostic_sens", "--sens", "0.8", "--prevalence", "1.5"))
check("--prevalence 1.5 (out of (0,1)) is rejected with MS_INVALID_PARAMETER",
      !e16$ok && grepl("MS_INVALID_PARAMETER", e16$log), e16$log)

# -------------------------------------------- 23. non-inferiority zero-margin guard ----
cat("\n23. NI designs reject an assumed true difference that sits exactly on the margin (zero-denominator degeneracy) instead of an all-NA table at exit 0\n")
e17 <- run("bad_ni_prop_margin", c("--design", "prop_2sample_ni", "--p1", "0.80", "--p2", "0.70", "--margin", "0.10"))
check("prop_2sample_ni: p1-p2 == margin is rejected with MS_INVALID_PARAMETER, not an all-NA table",
      !e17$ok && grepl("MS_INVALID_PARAMETER", e17$log) && grepl("equals --margin", e17$log), e17$log)

# ------------------------------------------ 23b. audit E3: signed NI difference ----
cat("\n23b. prop_2sample_ni keeps the sign of p1 - p2 and accepts a negative (non-inferiority) margin\n")
e3a <- run("ni_signed", c("--design", "prop_2sample_ni", "--p1", "0.85", "--p2", "0.80", "--margin", "-0.10", "--prefix", "nis"))
check("E3: --margin -0.10 is accepted (old engine refused any non-positive margin)", e3a$ok, e3a$log)
if (e3a$ok) {
  je3 <- jread(e3a$dir, "nis")
  # TrialSize::TwoSampleProportion.NIS(0.05,0.2,0.85,0.80,1,0.05,-0.10) -> 78.99 -> 79 per group
  check("E3: n1 == n2 == 79 (signed delta - margin = 0.15, Chow-Shao-Wang 4.2)",
        !is.null(je3) && identical(as.integer(je3$n1), 79L) && identical(as.integer(je3$n2), 79L),
        sprintf("n1=%s n2=%s", je3$n1, je3$n2))
  check("E3: the effect is the SIGNED difference p1 - p2 = 0.05",
        !is.null(je3) && close_enough(as.numeric(je3$effect_value %||% je3$effect$value), 0.05, 1e-12))
  check("E3: the Methods draft states the hypothesis direction H0: p1 - p2 <= -0.1",
        grepl("H0: p1 - p2 <= -0.1", methods_text(e3a$dir, "nis"), fixed = TRUE))
  qce3 <- readLines(file.path(e3a$dir, "qc", "nis_qc.md"), warn = FALSE)
  check("SS-07 triggers for an NI design at one-sided alpha 0.05 (ICH E9 / CONSORT-NI use 0.025)",
        any(grepl("SS-07.*TRIGGERED", qce3)))
}
e3b <- run("ni_inside_h0", c("--design", "prop_2sample_ni", "--p1", "0.65", "--p2", "0.85", "--margin", "0.05"))
check("E3: a true difference inside H0 (p1 - p2 = -0.20 < margin 0.05) is refused, not sized",
      !e3b$ok && grepl("MS_INVALID_PARAMETER", e3b$log) && grepl("inside H0", e3b$log), e3b$log)
e3c <- run("ni_mean_inside_h0", c("--design", "mean_2sample_ni", "--sigma", "1", "--margin", "0.2", "--delta", "0"))
check("E3: mean_2sample_ni uses the same direction convention (delta < margin refused)",
      !e3c$ok && grepl("inside H0", e3c$log), e3c$log)
e3d <- run("ni_alpha025", c("--design", "prop_2sample_ni", "--p1", "0.85", "--p2", "0.80", "--margin", "-0.10",
                            "--alpha", "0.025", "--prefix", "ni025"))
if (e3d$ok) {
  qce3d <- readLines(file.path(e3d$dir, "qc", "ni025_qc.md"), warn = FALSE)
  check("SS-07 passes for an NI design at one-sided alpha 0.025", any(grepl("\\[pass\\] SS-07", qce3d)))
}
e18 <- run("bad_ni_mean_margin", c("--design", "mean_2sample_ni", "--sigma", "5", "--margin", "2", "--delta", "2"))
check("mean_2sample_ni: delta == margin is rejected with MS_INVALID_PARAMETER, not an all-NA table",
      !e18$ok && grepl("MS_INVALID_PARAMETER", e18$log), e18$log)

# ---------------------------------- 24. component-sum self-consistency (recruit_n / diagnostic_auc) ----
cat("\n24. Printed components always sum to the printed total, even after independent ceiling() calls\n")
r33 <- run("auc_mismatch", c("--design", "diagnostic_auc", "--auc", "0.78", "--prevalence", "0.2",
                             "--conf-width", "0.06", "--conf-level", "0.9", "--prefix", "aucm"))
check("runs without error", r33$ok, if (!r33$ok) utils::tail(strsplit(r33$log, "\n")[[1]], 5) else "")
if (r33$ok) {
  j33 <- jread(r33$dir, "aucm")
  check("diagnostic_auc: n1 + n2 == n_total even when presize::prec_auc()'s own separately-rounded total would have been 1 less",
        !is.null(j33) && j33$n1 + j33$n2 == j33$n_total,
        sprintf("n1=%s n2=%s n_total=%s", j33$n1, j33$n2, j33$n_total))
}
r34 <- run("recruit_mismatch", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.415", "--sd", "1",
                                 "--dropout", "0.1", "--prefix", "rcm"))
check("runs without error", r34$ok, if (!r34$ok) utils::tail(strsplit(r34$log, "\n")[[1]], 5) else "")
if (r34$ok) {
  j34 <- jread(r34$dir, "rcm")
  check("n1_recruit + n2_recruit == n_total_recruit even when ceiling(n_total/(1-dropout)) independently would have been 1 less (n1=n2=93 -> 104 each -> 208, vs ceiling(186/0.9)=207)",
        !is.null(j34) && j34$n1_recruit + j34$n2_recruit == j34$n_total_recruit,
        sprintf("n1_recruit=%s n2_recruit=%s n_total_recruit=%s", j34$n1_recruit, j34$n2_recruit, j34$n_total_recruit))
}

# --------------------------------------------------- 25. wording fixes ----
cat("\n25. Wording fixes: no redundant 'sample size...sample size' stem, dropout gets its own clause, omnibus tests do not claim a sidedness\n")
r35 <- run("stem_wording", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1",
                             "--dropout", "0.1", "--prefix", "stw"))
check("runs without error", r35$ok)
if (r35$ok) {
  txt35 <- methods_text(r35$dir, "stw")
  check("draft never stacks 'a total sample size of' after 'The required sample size was'",
        !grepl("was a total sample size of", txt35, fixed = TRUE), txt35)
  check("draft states the analysable count explicitly ('analysable participants')",
        grepl("analysable participants", txt35, fixed = TRUE), txt35)
  check("dropout gets its own 'will be enrolled' clause, not a fragment buried inside the per-arm parenthetical",
        grepl("will be enrolled", txt35, fixed = TRUE), txt35)
}
r36 <- run("anova_no_sided", c("--design", "anova", "--k", "3", "--f", "0.3", "--prefix", "ans"))
check("runs without error", r36$ok)
if (r36$ok) {
  txt36 <- methods_text(r36$dir, "ans")
  check("anova draft never claims 'two-sided'/'one-sided' for the omnibus F test",
        !grepl("two-sided significance", txt36, fixed = TRUE) && !grepl("one-sided significance", txt36, fixed = TRUE), txt36)
  check("anova draft still states 'A significance level of'", grepl("A significance level of", txt36, fixed = TRUE), txt36)
}
r37 <- run("chisq_gof_no_sided", c("--design", "chisq_gof", "--props-null", "0.25,0.25,0.25,0.25",
                                   "--props-alt", "0.4,0.2,0.2,0.2", "--prefix", "cgs"))
check("runs without error", r37$ok)
if (r37$ok) {
  txt37 <- methods_text(r37$dir, "cgs")
  check("chisq_gof draft never claims 'two-sided'/'one-sided' for the omnibus chi-square test",
        !grepl("two-sided significance", txt37, fixed = TRUE) && !grepl("one-sided significance", txt37, fixed = TRUE), txt37)
}

# --------------------------------------------------- 26. TrialSize citation edition ----
cat("\n26. The TrialSize-backed designs cite the edition TrialSize's own Rd file references (Marcel Dekker, 2003), not the 2nd ed. Chapman & Hall/CRC 2008 an earlier version cited\n")
r38 <- run("trialsize_citation", c("--design", "mean_2sample_ni", "--sigma", "0.1", "--margin", "-0.05", "--delta", "0", "--prefix", "tsc"))
check("runs without error", r38$ok)
if (r38$ok) {
  txt38 <- methods_text(r38$dir, "tsc")
  check("cites Marcel Dekker, 2003 (the edition TrialSize's own Rd \\references section names)",
        grepl("Marcel Dekker, 2003", txt38, fixed = TRUE), txt38)
  check("does not cite the 2nd ed. Chapman & Hall/CRC 2008", !grepl("Chapman", txt38, fixed = TRUE), txt38)
}

# --------------------------------------------------- 27. SKILL.md / formulas.md disclosures ----
cat("\n27. SKILL.md and formulas.md disclose what round-1 left silent: presize's diagnostic designs have no independent cross-validation, and MDE is not an implemented mode\n")
skill_txt <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE), collapse = " ")
formulas_txt <- paste(readLines(file.path(here, "..", "references", "formulas.md"), warn = FALSE), collapse = " ")
check("SKILL.md discloses the presize-backed diagnostic designs are not independently cross-validated",
      grepl("not an independent second source", skill_txt, fixed = TRUE) || grepl("independent second source", skill_txt, fixed = TRUE))
check("formulas.md's presize section states 'not independently cross-validated'",
      grepl("not independently cross-validated", formulas_txt, fixed = TRUE))
check("SKILL.md's trigger-word list no longer advertises an unimplemented MDE-solving mode",
      !grepl("minimum detectable effect, MDE", skill_txt, fixed = TRUE))
check("SKILL.md's 'wrong tool' section explains there is no --solve mode for MDE",
      grepl("no `--solve mde`", skill_txt, fixed = TRUE) || grepl("no --solve mde", skill_txt, fixed = TRUE))

# ------------------------------ 28. reader-facing labels and table mode ----
cat("\n28. Reader-facing sample-size artifacts use clinical labels and suppress machine fields\n")
r39 <- run("reader_labels", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1",
                              "--dropout", "0.15", "--scenarios", "--prefix", "clinical",
                              "--labels", "outcome=Fatigue score;group1=Usual care;group2=Exercise programme;assumption_source=pilot study;target_difference_rationale=the prespecified minimal important difference"))
check("labelled publication-facing run completes", r39$ok)
if (r39$ok) {
  tbl39 <- paste(readLines(file.path(r39$dir, "tables", "clinical_sample_size.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  draft39 <- methods_text(r39$dir, "clinical")
  scen39 <- paste(readLines(file.path(r39$dir, "qc", "clinical_scenarios.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Methods draft carries the named outcome, arms, rationale, and assumption source",
        all(vapply(c("Fatigue score", "Usual care", "Exercise programme", "prespecified minimal important difference", "pilot study"), grepl, logical(1), x = draft39, fixed = TRUE)), draft39)
  check("publication-facing table uses reader labels and no machine schema/engine fields",
        all(vapply(c("Primary outcome", "Target difference", "Planned enrollment", "Fatigue score", "Usual care", "Exercise programme"), grepl, logical(1), x = tbl39, fixed = TRUE)) &&
          !grepl("| design |", tbl39, fixed = TRUE) && !grepl("| n1 |", tbl39, fixed = TRUE) && !grepl("Engine:", tbl39, fixed = TRUE), tbl39)
  check("scenario table is a QC planning-sensitivity artifact, not a manuscript table",
        file.exists(file.path(r39$dir, "qc", "clinical_scenarios.md")) &&
          !file.exists(file.path(r39$dir, "tables", "clinical_scenarios.md")) &&
          grepl("Planning sensitivity analysis", scen39, fixed = TRUE), scen39)
}
# ===================== WP-N4: equivalence / cluster / repeated measures / survival NI =====================
ens <- new.env()
sys.source(file.path(here, "..", "scripts", "samplesize_engines.R"), envir = ens)
sys.source(file.path(here, "..", "scripts", "samplesize_engines_designs.R"), envir = ens)
rat <- "the margin is half the effect of the active comparator in the historical trial"
qc_text <- function(dir, prefix) paste(readLines(file.path(dir, "qc", paste0(prefix, "_qc.md")), warn = FALSE), collapse = "\n")
qc_trig <- function(dir, prefix, id) grepl(sprintf("\\*\\*%s\\*\\*: \\[TRIGGERED\\]", id), qc_text(dir, prefix))
qc_pass <- function(dir, prefix, id) grepl(sprintf("\\*\\*%s\\*\\*: \\[pass\\]", id), qc_text(dir, prefix))
refused_clean <- function(r, pat) {
  tabs <- list.files(file.path(r$dir, "tables"))
  !r$ok && grepl("MS_INVALID_PARAMETER", r$log) && grepl(pat, r$log) && length(tabs) == 0
}
csv1 <- function(dir, prefix) utils::read.csv(file.path(dir, "tables", paste0(prefix, "_sample_size.csv")), stringsAsFactors = FALSE)
has_toster <- {
  tf <- tempfile(fileext = ".R"); writeLines("cat(requireNamespace('TOSTER', quietly = TRUE))", tf)
  identical(trimws(paste(suppressWarnings(system2("Rscript", shQuote(tf), stdout = TRUE, stderr = TRUE)), collapse = "")), "TRUE")
}
cat(sprintf("\n[info] TOSTER installed on this platform: %s (the equivalence engine is %s)\n", has_toster,
            if (has_toster) "TOSTER::power_t_TOST, cross-checked" else "the independent numerical TOST power"))

# --------------------------------------------------- 29. mean_2sample_equiv ----
cat("\n29. mean_2sample_equiv reproduces the published TOST sample sizes (Lakens, Improving Your Statistical Inferences, ch. 9: n = 87.26 and 108.92 per group)\n")
q1 <- run("eq_lakens", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1", "--power", "0.9", "--alpha", "0.05",
                         "--margin-rationale", rat, "--prefix", "eq1"))
check("runs without error", q1$ok, if (!q1$ok) utils::tail(strsplit(q1$log, "\n")[[1]], 5) else "")
if (q1$ok) {
  j <- jread(q1$dir, "eq1")
  check("n1 == n2 == 88 (printed 87.26261 per group, rounded up)", !is.null(j) && identical(as.integer(j$n1), 88L) && identical(as.integer(j$n2), 88L), sprintf("n1=%s", j$n1))
  check("n_total == 176", !is.null(j) && identical(as.integer(j$n_total), 176L))
  n1 <- 88L
  check("independent exact TOST power (numerical integral, no TOSTER): 88 reaches 90%, 87 does not",
        ens$.tost_t_power(n1, n1, 0.5, 1, 0, 0.05) >= 0.9 && ens$.tost_t_power(n1 - 1, n1 - 1, 0.5, 1, 0, 0.05) < 0.9,
        sprintf("%.5f / %.5f", ens$.tost_t_power(n1, n1, 0.5, 1, 0, 0.05), ens$.tost_t_power(n1 - 1, n1 - 1, 0.5, 1, 0, 0.05)))
  nz <- ceiling(2 * (qnorm(0.95) + qnorm(0.95))^2 / 0.25)
  check("exact n sits just above the z-approximation (z <= n <= z + 3)", n1 >= nz && n1 <= nz + 3, sprintf("z=%d n=%d", nz, n1))
  prov <- paste(readLines(file.path(q1$dir, "provenance", "eq1_table_provenance.txt"), warn = FALSE), collapse = " ")
  check("provenance records the engine cross-check", grepl("Cross-check", prov, fixed = TRUE), prov)
  check("engine matches the platform (TOSTER when installed, numerical integral otherwise)",
        if (has_toster) grepl("TOSTER", prov, fixed = TRUE) else grepl("numerical integration", prov, fixed = TRUE), prov)
  tx <- methods_text(q1$dir, "eq1")
  check("Methods names the margin, the TOST design, the 90% CI equivalence and the rationale",
        grepl("equivalence margin of +/-0.5", tx, fixed = TRUE) && grepl("two one-sided tests", tx, fixed = TRUE) &&
          grepl("90% confidence interval", tx, fixed = TRUE) && grepl("active comparator in the historical trial", tx, fixed = TRUE), tx)
  c1 <- csv1(q1$dir, "eq1")
  check("audit CSV carries the margin and its rationale", c1$equiv_margin == 0.5 && grepl("active comparator", c1$margin_rationale))
  check("SS-08 passes at a zero assumed true difference", qc_pass(q1$dir, "eq1", "SS-08"))
  check("QC header lists SS-01..SS-08 for this design", grepl("SS-01..SS-08", qc_text(q1$dir, "eq1"), fixed = TRUE))
}
q2 <- run("eq_lakens2", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1", "--true-diff", "0.1", "--power", "0.9",
                          "--margin-rationale", rat, "--prefix", "eq2"))
check("runs without error", q2$ok)
if (q2$ok) {
  j <- jread(q2$dir, "eq2")
  check("true difference 0.1: n1 == 109 (printed 108.9187)", !is.null(j) && identical(as.integer(j$n1), 109L), sprintf("n1=%s", j$n1))
  check("SS-08 triggers for a non-zero assumed true difference", qc_trig(q2$dir, "eq2", "SS-08"))
}
q3 <- run("eq_ratio", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1", "--ratio", "2", "--margin-rationale", rat, "--prefix", "eq3"))
check("runs without error (unequal allocation)", q3$ok)
if (q3$ok) {
  j <- jread(q3$dir, "eq3")
  check("--ratio 2: n2 == 2 * n1 and the pair reaches 80% power while n1 - 1 does not",
        !is.null(j) && j$n2 == 2 * j$n1 && ens$.tost_t_power(j$n1, j$n2, 0.5, 1, 0, 0.05) >= 0.8 &&
          ens$.tost_t_power(j$n1 - 1, 2 * (j$n1 - 1), 0.5, 1, 0, 0.05) < 0.8, sprintf("n1=%s n2=%s", j$n1, j$n2))
}
q4 <- run("eq_alias", c("--design", "mean_2sample_equiv", "--margin", "0.5", "--sd", "1", "--power", "0.9", "--margin-rationale", rat, "--prefix", "eq4"))
check("--margin is accepted as an alias of --delta (same N)", q4$ok && identical(as.integer(jread(q4$dir, "eq4")$n1), 88L))
qe1 <- run("eq_norat", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1"))
check("missing --margin-rationale is refused with MS_INVALID_PARAMETER and no table is written", refused_clean(qe1, "margin-rationale is mandatory"), qe1$log)
qe2 <- run("eq_inside", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1", "--true-diff", "0.5", "--margin-rationale", rat))
check("an assumed true difference on the margin is refused (inside H0)", refused_clean(qe2, "inside H0"), qe2$log)
qe3 <- run("eq_alpha", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1", "--alpha", "0.6", "--margin-rationale", rat))
check("a one-sided alpha >= 0.5 is refused", !qe3$ok && grepl("MS_INVALID_PARAMETER", qe3$log))
qe4 <- run("eq_nodelta", c("--design", "mean_2sample_equiv", "--sd", "1", "--margin-rationale", rat))
check("missing --delta/--margin is refused", !qe4$ok && grepl("MS_INVALID_PARAMETER", qe4$log) && grepl("requires --delta", qe4$log))

# ---------------------------------------------------- 30. prop_2sample_equiv ----
cat("\n30. prop_2sample_equiv: exact TOST power, bracketed by TrialSize's one-sided and textbook equivalence formulas\n")
pq1 <- run("peq_zero", c("--design", "prop_2sample_equiv", "--p1", "0.8", "--p2", "0.8", "--delta", "0.1", "--margin-rationale", rat, "--prefix", "pq1"))
check("runs without error", pq1$ok, if (!pq1$ok) utils::tail(strsplit(pq1$log, "\n")[[1]], 5) else "")
if (pq1$ok) {
  j <- jread(pq1$dir, "pq1")
  chow0 <- ceiling((qnorm(0.95) + qnorm(0.9))^2 * (2 * 0.8 * 0.2) / 0.1^2)
  check("zero true difference: n1 equals the textbook formula (Chow, Shao & Wang section 4.2, exact there) = 275", !is.null(j) && identical(as.integer(j$n1), as.integer(chow0)) && chow0 == 275L, sprintf("n1=%s formula=%s", j$n1, chow0))
}
pq2 <- run("peq_chow", c("--design", "prop_2sample_equiv", "--p1", "0.75", "--p2", "0.8", "--delta", "0.2", "--margin-rationale", rat, "--prefix", "pq2"))
check("runs without error (Chow, Shao & Wang Example 4.2.4 inputs)", pq2$ok)
if (pq2$ok) {
  j <- jread(pq2$dir, "pq2")
  pw <- function(n) { se <- sqrt(0.75 * 0.25 / n + 0.8 * 0.2 / n); d <- -0.05; max(0, pnorm((0.2 - d) / se - qnorm(0.95)) + pnorm((0.2 + d) / se - qnorm(0.95)) - 1) }
  check("textbook formula column reproduces the package's documented example 4.2.4 (132.3 -> 133 per group)", !is.null(j) && identical(as.integer(j$n1_textbook_formula), 133L), sprintf("got %s", j$n1_textbook_formula))
  check("exact TOST n1 < textbook n1 (the textbook is conservative for a non-zero true difference)", !is.null(j) && j$n1 < 133L, sprintf("n1=%s", j$n1))
  check("independent normal TOST power: n1 reaches 80%, n1 - 1 does not", !is.null(j) && pw(j$n1) >= 0.8 && pw(j$n1 - 1) < 0.8, sprintf("%.4f / %.4f", pw(j$n1), pw(j$n1 - 1)))
}
cat("  30b. Wald TOST agrees with the industry-standard Farrington-Manning printed sample sizes (PASS Equivalence Tests for the Difference Between Two Proportions, Example 2: 188 / 304 / 1202 per group) within 3 percent\n")
for (cs in list(c("0.5", 188), c("0.55", 304), c("0.6", 1202))) {
  pq <- run(paste0("peq_pass", cs[1]), c("--design", "prop_2sample_equiv", "--p1", cs[1], "--p2", "0.5", "--delta", "0.15", "--margin-rationale", rat, "--prefix", "pp"))
  jj <- if (pq$ok) jread(pq$dir, "pp") else NULL
  check(sprintf("p1=%s p2=0.5 margin 0.15: n1 within 3%% of the printed %s", cs[1], cs[2]),
        !is.null(jj) && abs(jj$n1 / as.numeric(cs[2]) - 1) < 0.03, sprintf("n1=%s", jj$n1))
}
pe1 <- run("peq_norat", c("--design", "prop_2sample_equiv", "--p1", "0.8", "--p2", "0.8", "--delta", "0.1"))
check("missing --margin-rationale is refused, no table written", refused_clean(pe1, "margin-rationale is mandatory"), pe1$log)
pe2 <- run("peq_inside", c("--design", "prop_2sample_equiv", "--p1", "0.8", "--p2", "0.65", "--delta", "0.1", "--margin-rationale", rat))
check("|p1 - p2| >= margin is refused (inside H0)", refused_clean(pe2, "inside H0"), pe2$log)

# ------------------------------------------------------- 31. cluster designs ----
cat("\n31. cluster_mean / cluster_prop: design effect 1 + (m - 1) * ICC (+ Eldridge CV), Hemming fixed-clusters solution\n")
base_stub <- function(n) list(n1 = n, n2 = n, design = "x", family = "x", assumptions = list(), engine = "e", citation = "c")
hem <- ens$.cluster_inflate(base_stub(385L), "cluster_prop", "f", 0.005, NULL, 20, 0, 1)
check("Hemming et al. 2011 breastfeeding example: n_I = 385 per arm, 20 clusters per arm, ICC 0.005 -> cluster size 22 (printed)",
      identical(as.integer(hem$extra$cluster_size), 22L), sprintf("m=%s", hem$extra$cluster_size))
check("fixed-cluster solution is the SMALLEST whole cluster size: 22 meets k*m >= n_I*DE, 21 does not",
      20 * 22 >= 385 * ens$.cluster_design_effect(22, 0.005) && 20 * 21 < 385 * ens$.cluster_design_effect(21, 0.005))
hem_cv <- ens$.cluster_inflate(base_stub(385L), "cluster_prop", "f", 0.005, NULL, 20, 0.6, 1)
mm <- hem_cv$extra$cluster_size
check("with CV 0.6 the solved cluster size satisfies the Eldridge design effect and is minimal",
      20 * mm >= 385 * ens$.cluster_design_effect(mm, 0.005, 0.6) && 20 * (mm - 1) < 385 * ens$.cluster_design_effect(mm - 1, 0.005, 0.6), sprintf("m=%s", mm))
check("the Eldridge design effect equals 1 + ((cv^2 + 1) m - 1) icc and reduces to Donner-Klar at cv = 0",
      abs(ens$.cluster_design_effect(25, 0.05, 0.4) - (1 + ((0.16 + 1) * 25 - 1) * 0.05)) < 1e-12 &&
        abs(ens$.cluster_design_effect(25, 0.05, 0) - (1 + 24 * 0.05)) < 1e-12)
cq1 <- run("cl_mean", c("--design", "cluster_mean", "--mean1", "0", "--mean2", "0.4", "--sd", "1", "--icc", "0.05", "--cluster-size", "25", "--prefix", "cm1"))
check("runs without error", cq1$ok, if (!cq1$ok) utils::tail(strsplit(cq1$log, "\n")[[1]], 5) else "")
if (cq1$ok) {
  j <- jread(cq1$dir, "cm1")
  nI <- ceiling(pwr::pwr.t.test(d = 0.4, power = 0.8, sig.level = 0.05)$n)
  de <- 1 + 24 * 0.05
  check("individual-level N matches the two-sample design (pwr, d = 0.4 -> 100 per arm) and the design effect is 2.2",
        nI == 100 && abs(j$design_effect - de) < 1e-12 && j$n_individual_arm1 == 100, sprintf("nI=%s DE=%s", j$n_individual_arm1, j$design_effect))
  check("clusters per arm = ceiling(nI * DE / m) = 9 (rounded UP), n per arm = 9 * 25 = 225, total 450 individuals in 18 clusters",
        j$n_clusters_arm1 == ceiling(nI * de / 25) && j$n_clusters_arm1 == 9 && j$n1 == 225 && j$n_total == 450 && j$n_clusters_total == 18)
  tx <- methods_text(cq1$dir, "cm1")
  check("Methods states ICC, cluster size, the design effect and the cluster count",
        grepl("intracluster correlation coefficient of 0.05", tx, fixed = TRUE) && grepl("design effect", tx, fixed = TRUE) &&
          grepl("in 18 clusters (9 per group, 25 participants per cluster)", tx, fixed = TRUE), tx)
  check("SS-10 passes for a positive ICC and SS-09 passes with 9 clusters per arm", qc_pass(cq1$dir, "cm1", "SS-10") && qc_pass(cq1$dir, "cm1", "SS-09"))
}
cq2 <- run("cl_cv", c("--design", "cluster_mean", "--mean1", "0", "--mean2", "0.4", "--sd", "1", "--icc", "0.05", "--cluster-size", "25",
                      "--cv-cluster", "0.5", "--ratio", "2", "--dropout", "0.1", "--prefix", "cm2"))
check("runs without error (CV of cluster size, unequal allocation, dropout)", cq2$ok)
if (cq2$ok) {
  j <- jread(cq2$dir, "cm2")
  de <- 1 + ((0.25 + 1) * 25 - 1) * 0.05
  check("Eldridge inflation applied: design effect 1 + ((0.25 + 1) * 25 - 1) * 0.05 = 2.5125 (cv = 0.5)", abs(j$design_effect - de) < 1e-12 && abs(de - 2.5125) < 1e-12)
  check("arm 2 has about twice the clusters of arm 1 and every arm reaches its inflated requirement",
        j$n_clusters_arm2 * 25 >= ceiling(j$n_individual_arm2 * de) && j$n_clusters_arm1 * 25 >= ceiling(j$n_individual_arm1 * de) &&
          j$n_clusters_arm2 >= 2 * j$n_clusters_arm1 - 1, sprintf("k1=%s k2=%s", j$n_clusters_arm1, j$n_clusters_arm2))
  check("--dropout leaves n1/n2 analysable and n_total_recruit == n1_recruit + n2_recruit", j$n_total == j$n1 + j$n2 && j$n_total_recruit == j$n1_recruit + j$n2_recruit)
}
cq3 <- run("cl_prop_fixed", c("--design", "cluster_prop", "--p1", "0.5", "--p2", "0.4", "--icc", "0.005", "--n-clusters", "20", "--prefix", "cp1"))
check("runs without error (fixed number of clusters)", cq3$ok)
if (cq3$ok) {
  j <- jread(cq3$dir, "cp1")
  check("20 clusters per arm, cluster size 22 (as the Hemming example), 40 clusters and 880 participants in total",
        j$n_clusters_arm1 == 20 && j$cluster_size == 22 && j$n_clusters_total == 40 && j$n1 == 440 && j$n_total == 880, sprintf("m=%s", j$cluster_size))
  check("the solved size satisfies k*m >= n_I * DE(m)", j$n1 >= j$n_individual_arm1 * j$design_effect)
}
cq4 <- run("cl_infeasible", c("--design", "cluster_prop", "--p1", "0.5", "--p2", "0.4", "--icc", "0.05", "--n-clusters", "15"))
check("too few clusters (k <= n_I * ICC) is refused as infeasible, no table written", refused_clean(cq4, "cannot reach"), cq4$log)
cq5 <- run("cl_both", c("--design", "cluster_prop", "--p1", "0.5", "--p2", "0.4", "--icc", "0.05", "--n-clusters", "30", "--cluster-size", "10"))
check("giving both --cluster-size and --n-clusters is refused", refused_clean(cq5, "exactly one"), cq5$log)
cq6 <- run("cl_none", c("--design", "cluster_prop", "--p1", "0.5", "--p2", "0.4", "--icc", "0.05"))
check("giving neither is refused", refused_clean(cq6, "exactly one"), cq6$log)
cq7 <- run("cl_ratio_fixed", c("--design", "cluster_prop", "--p1", "0.5", "--p2", "0.4", "--icc", "0.01", "--n-clusters", "40", "--ratio", "2"))
check("--n-clusters with unequal allocation is refused", refused_clean(cq7, "equal allocation"), cq7$log)
cq8 <- run("cl_icc_bad", c("--design", "cluster_mean", "--mean1", "0", "--mean2", "0.4", "--sd", "1", "--icc", "1.2", "--cluster-size", "10"))
check("--icc outside [0, 1) is refused", refused_clean(cq8, "--icc must"), cq8$log)
cq9 <- run("cl_few", c("--design", "cluster_mean", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--icc", "0.01", "--cluster-size", "100", "--prefix", "cf"))
if (cq9$ok) check("SS-09 triggers when an arm has fewer than 4 clusters", qc_trig(cq9$dir, "cf", "SS-09"))
cq10 <- run("cl_icc0", c("--design", "cluster_mean", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--icc", "0", "--cluster-size", "10", "--prefix", "c0"))
if (cq10$ok) check("SS-10 triggers for ICC = 0 (the cluster trial collapses to an individually randomised one)", qc_trig(cq10$dir, "c0", "SS-10") && jread(cq10$dir, "c0")$design_effect == 1)

# -------------------------------------------------------- 32. repeated measures ----
cat("\n32. repeated_measures: Frison-Pocock ANCOVA factor, checked against generalised least squares and a published example\n")
rq1 <- run("rm_self_post", c("--design", "repeated_measures", "--diff", "10", "--sd", "24", "--rho", "0", "--n-post", "1", "--n-baseline", "0", "--prefix", "rm1"))
check("runs without error", rq1$ok, if (!rq1$ok) utils::tail(strsplit(rq1$log, "\n")[[1]], 5) else "")
if (rq1$ok) {
  j <- jread(rq1$dir, "rm1")
  check("no baseline adjustment, one follow-up, SD 24, difference 10, 80% power: 91 per group (SELF trial POST calculation, Trials 2019)", !is.null(j) && identical(as.integer(j$n1), 91L), sprintf("n1=%s", j$n1))
}
rq2 <- run("rm_self_ancova", c("--design", "repeated_measures", "--diff", "10", "--sd", "17", "--rho", "0.5", "--n-post", "1", "--n-baseline", "1", "--prefix", "rm2"))
check("runs without error", rq2$ok)
if (rq2$ok) {
  j <- jread(rq2$dir, "rm2")
  check("ANCOVA, SD 17, rho 0.5: variance factor 1 - rho^2 = 0.75 and n1 == 35 (the paper prints 34 = 34.03 rounded down; this module always rounds up)",
        !is.null(j) && abs(j$variance_factor - 0.75) < 1e-12 && identical(as.integer(j$n1), 35L), sprintf("n1=%s", j$n1))
  check("t-test cross-check n1 within 3 of the normal-approximation n1", !is.null(j) && j$n1_t_test_check >= j$n1 && j$n1_t_test_check - j$n1 <= 3, sprintf("t=%s z=%s", j$n1_t_test_check, j$n1))
}
rq3 <- run("rm_k4", c("--design", "repeated_measures", "--diff", "0.5", "--sd", "1", "--rho", "0.6", "--n-post", "4", "--n-baseline", "1", "--ratio", "1.5", "--prefix", "rm3"))
check("runs without error (4 follow-ups, ratio 1.5)", rq3$ok)
if (rq3$ok) {
  j <- jread(rq3$dir, "rm3")
  lam <- (1 + 3 * 0.6) / 4 - 0.6^2
  check("lambda = (1 + (k-1) rho)/k - rho^2 = 0.34 for k = 4, rho = 0.6", !is.null(j) && abs(j$variance_factor - lam) < 1e-12 && abs(lam - 0.34) < 1e-12)
  n_exp <- ceiling(lam * (1 + 1 / 1.5) * (qnorm(0.975) + qnorm(0.8))^2 / 0.25)
  check("n1 equals the closed form lambda * sd^2 * (1 + 1/r) * (z + z)^2 / diff^2 and n2 = ceiling(r * n1)", !is.null(j) && j$n1 == n_exp && j$n2 == ceiling(1.5 * n_exp), sprintf("n1=%s expected=%s n2=%s", j$n1, n_exp, j$n2))
  tx <- methods_text(rq3$dir, "rm3")
  check("Methods states the follow-up count, the correlation, the baseline adjustment and the variance factor",
        grepl("4 follow-up measurements", tx, fixed = TRUE) && grepl("common correlation of 0.6", tx, fixed = TRUE) &&
          grepl("adjusted for the baseline measurement", tx, fixed = TRUE) && grepl("variance factor 0.34", tx, fixed = TRUE), tx)
}
gls_ok <- TRUE; gls_worst <- 0
for (k in c(1, 2, 3, 5)) for (t in c(0, 1, 2, 4)) for (rho in c(0, 0.2, 0.5, 0.9)) {
  dd <- abs(ens$.rm_lambda(k, t, rho) - ens$.rm_lambda_gls(k, t, rho)); gls_worst <- max(gls_worst, dd)
  if (dd > 1e-10) gls_ok <- FALSE
}
check("closed-form Frison-Pocock factor equals the generalised-least-squares variance on a 4 x 4 x 4 grid of (k, t, rho)", gls_ok, sprintf("worst abs diff %.2e", gls_worst))
check("more follow-ups lower the variance factor, and a baseline covariate lowers it further",
      ens$.rm_lambda(4, 1, 0.5) < ens$.rm_lambda(2, 1, 0.5) && ens$.rm_lambda(2, 1, 0.5) < ens$.rm_lambda(1, 1, 0.5) && ens$.rm_lambda(4, 1, 0.5) < ens$.rm_lambda(4, 0, 0.5))
check("with no correlation the mean of k follow-ups has factor 1/k", abs(ens$.rm_lambda(5, 1, 0) - 0.2) < 1e-12)
re1 <- run("rm_rho1", c("--design", "repeated_measures", "--diff", "0.5", "--sd", "1", "--rho", "1"))
check("--rho 1 is refused", refused_clean(re1, "--rho must"), re1$log)
re2 <- run("rm_rhoneg", c("--design", "repeated_measures", "--diff", "0.5", "--sd", "1", "--rho", "-0.2"))
check("a negative --rho is refused", refused_clean(re2, "--rho must"), re2$log)
re3 <- run("rm_diff0", c("--design", "repeated_measures", "--diff", "0", "--sd", "1", "--rho", "0.5"))
check("--diff 0 is refused", refused_clean(re3, "--diff"), re3$log)
re4 <- run("rm_npost0", c("--design", "repeated_measures", "--diff", "0.5", "--sd", "1", "--rho", "0.5", "--n-post", "0"))
check("--n-post 0 is refused", refused_clean(re4, "--n-post must"), re4$log)
re5 <- run("rm_rho9", c("--design", "repeated_measures", "--diff", "0.5", "--sd", "1", "--rho", "0.9", "--prefix", "r9"))
if (re5$ok) check("SS-11 triggers for an assumed correlation above 0.8", qc_trig(re5$dir, "r9", "SS-11"))

# ------------------------------------------------------- 33. survival_ni ----
cat("\n33. survival_ni: Schoenfeld events with a non-unit null hazard ratio (and NOT the 4-fold-low formula the module's audit documents)\n")
sq1 <- run("sni_basic", c("--design", "survival_ni", "--margin", "1.3", "--hr", "1", "--alpha", "0.025", "--power", "0.8", "--event-prob", "0.5",
                          "--margin-rationale", rat, "--prefix", "sn1"))
check("runs without error", sq1$ok, if (!sq1$ok) utils::tail(strsplit(sq1$log, "\n")[[1]], 5) else "")
if (sq1$ok) {
  j <- jread(sq1$dir, "sn1")
  closed <- ceiling((qnorm(0.975) + qnorm(0.8))^2 / (0.25 * log(1.3)^2))
  check("events == 457 == ceiling((z+z)^2 / (p1 p2 log(margin)^2)) (456.098 raw)", !is.null(j) && identical(as.integer(j$events), 457L) && closed == 457L, sprintf("events=%s closed=%s", j$events, closed))
  check("events is NOT 114 (the same formula without the 1/(p1 p2) = 4 allocation factor)", !is.null(j) && !identical(as.integer(j$events), 114L))
  check("n_total == n1 + n2 == 914 for event probability 0.5", !is.null(j) && j$n_total == 914 && j$n_total == j$n1 + j$n2)
  tx <- methods_text(sq1$dir, "sn1")
  check("Methods names the hazard-ratio margin, the one-sided level and the rationale",
        grepl("non-inferiority margin of a hazard ratio of 1.3", tx, fixed = TRUE) && grepl("one-sided significance level of 0.025", tx, fixed = TRUE) &&
          grepl("active comparator in the historical trial", tx, fixed = TRUE), tx)
  check("SS-07 passes at one-sided alpha 0.025 and SS-04 passes with --event-prob", qc_pass(sq1$dir, "sn1", "SS-07") && qc_pass(sq1$dir, "sn1", "SS-04"))
}
sq2 <- run("sni_cross", c("--design", "survival_logrank", "--hr", "0.7692307692307692", "--alpha", "0.025", "--sided", "one", "--power", "0.8", "--prefix", "sn2"))
if (sq2$ok && sq1$ok) check("equals the audited survival_logrank engine at the mirrored hazard ratio 1/1.3 (same one-sided 0.025): events 457",
                            identical(as.integer(jread(sq2$dir, "sn2")$events), as.integer(jread(sq1$dir, "sn1")$events)))
sq3 <- run("sni_ratio", c("--design", "survival_ni", "--margin", "1.25", "--hr", "0.95", "--alpha", "0.025", "--power", "0.9", "--ratio", "2", "--dropout", "0.1",
                          "--event-prob", "0.4", "--margin-rationale", rat, "--prefix", "sn3"))
check("runs without error (ratio 2, true HR 0.95, dropout)", sq3$ok)
if (sq3$ok) {
  j <- jread(sq3$dir, "sn3")
  ev <- ceiling((qnorm(0.975) + qnorm(0.9))^2 * 9 / 2 / (log(0.95) - log(1.25))^2)
  check("events follow (z+z)^2 (1+r)^2 / (r (log HR - log margin)^2) and are not inflated by --dropout", !is.null(j) && identical(as.integer(j$events), as.integer(ev)), sprintf("events=%s expected=%s", j$events, ev))
  check("n2 == 2 * n1", !is.null(j) && j$n2 == 2 * j$n1, sprintf("n1=%s n2=%s", j$n1, j$n2))
}
sq4 <- run("sni_noprob", c("--design", "survival_ni", "--margin", "1.3", "--alpha", "0.05", "--margin-rationale", rat, "--prefix", "sn4"))
if (sq4$ok) {
  check("without --event-prob only events are reported (n_total NA) and SS-04 triggers", is.null(jread(sq4$dir, "sn4")$n_total) && qc_trig(sq4$dir, "sn4", "SS-04"))
  check("SS-07 triggers for a one-sided alpha of 0.05", qc_trig(sq4$dir, "sn4", "SS-07"))
}
se1 <- run("sni_norat", c("--design", "survival_ni", "--margin", "1.3"))
check("missing --margin-rationale is refused, no table written", refused_clean(se1, "margin-rationale is mandatory"), se1$log)
se2 <- run("sni_inside", c("--design", "survival_ni", "--margin", "1.3", "--hr", "1.4", "--margin-rationale", rat))
check("a true hazard ratio at or above the margin is refused (inside H0)", refused_clean(se2, "inside H0"), se2$log)
se3 <- run("sni_margin0", c("--design", "survival_ni", "--margin", "0", "--margin-rationale", rat))
check("a non-positive margin is refused", !se3$ok && grepl("MS_INVALID_PARAMETER", se3$log))

# ------------------------------------------- 34. router-level behaviour of the new designs ----
cat("\n34. --help / --scenarios / labels / documentation for the new designs; original designs keep SS-01..SS-07\n")
h <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE))
check("--help lists all six new designs", all(vapply(c("mean_2sample_equiv", "prop_2sample_equiv", "cluster_mean", "cluster_prop", "repeated_measures", "survival_ni"), function(d) any(grepl(d, h, fixed = TRUE)), logical(1))))
sc <- run("cl_scen", c("--design", "cluster_mean", "--mean1", "0", "--mean2", "0.4", "--sd", "1", "--icc", "0.05", "--cluster-size", "25", "--scenarios", "--prefix", "cs"))
check("--scenarios works for a new design: conservative >= base >= optimistic total N", sc$ok && {
  s <- utils::read.csv(file.path(sc$dir, "qc", "cs_scenarios.csv"))
  nrow(s) == 3 && s$n_total[1] >= s$n_total[2] && s$n_total[2] >= s$n_total[3] })
lb <- run("eq_labels", c("--design", "mean_2sample_equiv", "--delta", "0.5", "--sd", "1", "--margin-rationale", rat, "--prefix", "lb",
                         "--labels", "outcome=Fatigue score;group1=Usual care;group2=Exercise programme"))
if (lb$ok) {
  tb <- paste(readLines(file.path(lb$dir, "tables", "lb_sample_size.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("reader table shows the labels, the margin rationale and no machine fields",
        grepl("Usual care", tb, fixed = TRUE) && grepl("Margin rationale", tb, fixed = TRUE) && !grepl("| design |", tb, fixed = TRUE) && !grepl("Engine:", tb, fixed = TRUE), tb)
}
od <- run("old_header", c("--design", "mean_2sample", "--mean1", "0", "--mean2", "0.5", "--sd", "1", "--prefix", "oh"))
if (od$ok) check("an original design still prints exactly SS-01..SS-07 (no new rule leaks in)",
                 grepl("SS-01..SS-07", qc_text(od$dir, "oh"), fixed = TRUE) && !grepl("SS-08", qc_text(od$dir, "oh"), fixed = TRUE))
skill_txt2 <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE), collapse = " ")
formulas_txt2 <- paste(readLines(file.path(here, "..", "references", "formulas.md"), warn = FALSE), collapse = " ")
check("SKILL.md documents every new design and the mandatory --margin-rationale",
      all(vapply(c("mean_2sample_equiv", "prop_2sample_equiv", "cluster_mean", "cluster_prop", "repeated_measures", "survival_ni", "--margin-rationale"), grepl, logical(1), x = skill_txt2, fixed = TRUE)))
check("formulas.md cites the published worked examples used above (Lakens, Hemming, SELF/Frison-Pocock, PASS Farrington-Manning)",
      all(vapply(c("Lakens", "Hemming", "Frison", "Farrington"), grepl, logical(1), x = formulas_txt2, fixed = TRUE)))

# ------------------------------------------------------------------ done -----
cat("\n")
check("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))
cat(sprintf("PASS %d / FAIL %d\n", n_pass, length(fails)))

if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))
