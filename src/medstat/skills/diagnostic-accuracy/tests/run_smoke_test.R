#!/usr/bin/env Rscript
# run_smoke_test.R -- diagnostic-accuracy module smoke test
# (P2-diagnostic-accuracy.md section 15).
#
#   Rscript tests/run_smoke_test.R
#
# Uses pROC::aSAH, which ships with the pROC package, so the test needs no
# network and no bundled data file. Exits non-zero if any check fails.
# ASCII only on purpose (CONVENTIONS.md section 2).

suppressPackageStartupMessages({ library(pROC) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
module_dir <- normalizePath(file.path(here, ".."), mustWork = TRUE)
scripts_dir <- file.path(module_dir, "scripts")
shared_dir <- normalizePath(file.path(module_dir, "..", "_shared", "scripts"), mustWork = TRUE)
runner <- normalizePath(file.path(scripts_dir, "run_diagacc.R"), mustWork = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
isnull <- function(v) is.null(v) || length(v) == 0 || (length(v) == 1 && is.na(v))
isnum  <- function(v) !isnull(v) && is.finite(suppressWarnings(as.numeric(v)))
fails <- character(0)
check <- function(label, ok, detail = "") {
  # detail is sometimes a multi-line log tail (utils::tail(strsplit(log,
  # "\n")[[1]], N)) rather than a length-1 string -- collapse it first so
  # nzchar()/if() never see a length>1 vector (that combination errors with
  # "the condition has length > 1" and previously could halt the WHOLE suite
  # partway through on exactly the runs most worth seeing the detail for: a
  # failing CLI invocation).
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# ============================================================================
# Part A -- direct unit checks against diagacc_core.R (spec section 15 item 5)
# ============================================================================
cat("A. Direct numeric regression anchors (pROC::aSAH, source()'d directly)\n")

pdf(NULL)  # guard: some pROC internals measure grid even for coords()/ci.se() work below

suppressPackageStartupMessages({
  source(file.path(shared_dir, "effect_table.R"))
  source(file.path(shared_dir, "report_engine.R"))
  source(file.path(shared_dir, "render_md.R"))
  source(file.path(scripts_dir, "diagacc_core.R"))
  source(file.path(scripts_dir, "diagacc_qc.R"))
  source(file.path(scripts_dir, "diagacc_report.R"))
  source(file.path(scripts_dir, "diagacc_plot.R"))
})

data(aSAH)
levels_vec <- c("Good", "Poor")
resp <- factor(aSAH$outcome, levels = levels_vec)
s100b <- aSAH$s100b; ndka <- aSAH$ndka

full_s100b <- fit_full_roc(resp, s100b, levels_vec, "<", conf_level = 0.95)
check("s100b AUC matches spec anchor", abs(full_s100b$auc - 0.7313685637) < 1e-9,
      sprintf("%.10f", full_s100b$auc))
check("s100b DeLong CI matches spec anchor",
      abs(full_s100b$ci_low - 0.6301182118) < 1e-9 && abs(full_s100b$ci_high - 0.8326189156) < 1e-9,
      sprintf("[%.10f, %.10f]", full_s100b$ci_low, full_s100b$ci_high))

# AUC == Mann-Whitney U / (n1 * n0), Hanley & McNeil 1982 equivalence.
n1 <- sum(resp == "Poor"); n0 <- sum(resp == "Good")
w <- suppressWarnings(stats::wilcox.test(s100b[resp == "Poor"], s100b[resp == "Good"]))
mwu_auc <- unname(w$statistic) / (n1 * n0)
check("AUC == hand Mann-Whitney (absdiff == 0)", abs(full_s100b$auc - mwu_auc) < 1e-9,
      sprintf("absdiff = %.3e", abs(full_s100b$auc - mwu_auc)))

full_ndka <- fit_full_roc(resp, ndka, levels_vec, "<", conf_level = 0.95)
cmp <- paired_delong(full_s100b$roc, full_ndka$roc, conf_level = 0.95)
check("paired DeLong Z matches spec anchor", abs(cmp$statistic - 1.3907700257) < 1e-8,
      sprintf("%.10f", cmp$statistic))

# Hand-derived Z from pROC's own var()/cov(), cross-checked against roc.test().
v1 <- as.numeric(pROC::var(full_s100b$roc)); v2 <- as.numeric(pROC::var(full_ndka$roc))
covxy <- as.numeric(pROC::cov(full_s100b$roc, full_ndka$roc))
z_hand <- (full_s100b$auc - full_ndka$auc) / sqrt(v1 + v2 - 2 * covxy)
check("hand-derived Z matches roc.test()", abs(z_hand - cmp$statistic) < 1e-12,
      sprintf("absdiff = %.3e", abs(z_hand - cmp$statistic)))

row205 <- roc_counts_at(full_s100b$roc, 0.205)
check("roc_counts_at() tp/fn/fp/tn are exact integers (no pROC coords() floating-point noise)",
      all(mapply(function(v) isTRUE(all.equal(v, round(v), tolerance = 0)), row205[c("tp", "fn", "fp", "tn")])),
      paste(sprintf("%.20f", unlist(row205[c("tp", "fn", "fp", "tn")])), collapse = ", "))
acc205 <- accuracy_from_counts(row205$tp, row205$fn, row205$fp, row205$tn)
check("cut=0.205 Se matches spec anchor", abs(acc205$sens - 0.6341463415) < 1e-9, sprintf("%.10f", acc205$sens))
check("cut=0.205 Sp matches spec anchor", abs(acc205$spec - 0.8055555556) < 1e-9, sprintf("%.10f", acc205$spec))
check("cut=0.205 Se CP CI matches spec anchor",
      abs(acc205$sens_lo - 0.469363) < 1e-5 && abs(acc205$sens_hi - 0.778772) < 1e-5,
      sprintf("[%.6f, %.6f]", acc205$sens_lo, acc205$sens_hi))
check("engine J == sens+spec-1 matches spec anchor", abs(acc205$youden_j - 0.4397018971) < 1e-9,
      sprintf("%.10f", acc205$youden_j))

# DA-M02 canary: pROC's own 'youden' coords return IS sens+spec (a 1-2 scale
# value), not the Youden J -- this assertion is written to fail loudly if
# pROC ever changes that semantic; it is what proves the engine is right to
# never read this value as J (diagacc_core.R never does).
best_y <- roc_best_cutoff(full_s100b$roc, "youden")
acc_y <- accuracy_from_counts(best_y$tp, best_y$fn, best_y$fp, best_y$tn)
coords_youden <- as.numeric(pROC::coords(full_s100b$roc, x = "best", best.method = "youden", ret = "youden"))
check("pROC coords(ret='youden') == sens+spec (NOT J) -- canary for DA-M02",
      abs(coords_youden - (acc_y$sens + acc_y$spec)) < 1e-9,
      sprintf("%.10f vs sens+spec=%.10f", coords_youden, acc_y$sens + acc_y$spec))
check("engine J stays in [0,1] even though pROC's own value would not be",
      acc_y$youden_j >= 0 && acc_y$youden_j <= 1, sprintf("%.10f", acc_y$youden_j))

# Figure-audit text contracts. These assert reader-facing labels on the
# ggplot objects; raster appearance is covered by the render-level checks.
fig_roc <- plot_roc_curve(full_s100b$roc, "S100B (ug/L)", full_s100b$auc,
                          full_s100b$ci_low, full_s100b$ci_high,
                          cutpoint_sens = acc205$sens, cutpoint_spec = acc205$spec,
                          cutpoint_label = "prespecified cut-off (0.205 ug/L)",
                          boot_n = 20, seed = 1)
check("figure ROC uses standard unit and axis typography",
      identical(fig_roc$labels$x, .roc_axis_label()) &&
        grepl(intToUtf8(0x00b5), fig_roc$labels$title, fixed = TRUE))
check("figure ROC identifies the CI band and selected cut-off",
      grepl("Shaded band", fig_roc$labels$caption, fixed = TRUE) &&
        grepl("red point", fig_roc$labels$caption, fixed = TRUE))
fig_cmp <- plot_roc_comparison(list("S100B (ug/L)" = full_s100b$roc, "NDKA (umol/L)" = full_ndka$roc),
                               p_labels = "Paired DeLong test: S100B vs NDKA, P = 0.164")
check("comparison ROC identifies the paired DeLong method", grepl("Paired DeLong test", fig_cmp$labels$caption, fixed = TRUE))
check("comparison ROC uses standard units", all(grepl(intToUtf8(0x00b5), levels(fig_cmp$data$series), fixed = TRUE)))
fig_dist <- plot_score_distribution(s100b, ifelse(resp == "Poor", "poor outcome (GOS 1-3)", "good outcome (GOS 4-5)"),
                                    "S100B (ug/L)", "good outcome (GOS 4-5)", "poor outcome (GOS 1-3)")
check("score distribution labels its density-only view and expands GOS", grepl("Density-only view", fig_dist$labels$caption, fixed = TRUE) &&
        grepl("Glasgow Outcome Scale", fig_dist$labels$caption, fixed = TRUE))

# .round_counts() direct unit test (wave4-gate F1 finding): a synthetic
# pROC::coords()-shaped data.frame carrying the exact kind of floating-point
# noise actually observed (25.99999999999999644729, not exactly 26) must
# come back as whole numbers that sprintf("%d", ...) can format -- this is
# the underlying bug the F1 (--indeterminate positive/negative) fix exposed:
# report_engine.R's number-slot formatter requires an exactly whole-number
# double for a "%d" template slot (tp/fn/tn/fp are always meant to be exact
# participant counts).
noisy_counts <- data.frame(threshold = 0.5, tp = 25.99999999999999644729, fn = 14.00000000000001, fp = 3, tn = 70.0000000000002)
rounded_counts <- .round_counts(noisy_counts)
check(".round_counts() rounds pROC coords() floating-point noise to exact integers",
      isTRUE(all.equal(rounded_counts$tp, 26, tolerance = 0)) && isTRUE(all.equal(rounded_counts$fn, 14, tolerance = 0)) &&
      isTRUE(all.equal(rounded_counts$tn, 70, tolerance = 0)))
check(".round_counts() output formats with sprintf('%d', ...) without erroring (this is what crashed before the fix)",
      identical(tryCatch(sprintf("%d", rounded_counts$tp), error = function(e) "ERR"), "26"))

# 2x2 self-consistency identities (spec section 6).
check("tp+fn == n_positive", (row205$tp + row205$fn) == n1)
check("tn+fp == n_negative", (row205$tn + row205$fp) == n0)

# PPV-at-sample-prevalence self-consistency anchor (spec section 2.3).
sample_prev <- n1 / (n1 + n0)
proj <- project_pv(acc205$sens, acc205$spec, sample_prev)
check("projected PPV at sample prevalence == observed PPV", abs(proj$ppv - acc205$ppv) < 1e-12,
      sprintf("absdiff = %.3e", abs(proj$ppv - acc205$ppv)))

# epiR cross-check (optional dependency, tests/ only per spec section 3.1).
if (requireNamespace("epiR", quietly = TRUE)) {
  tb <- matrix(c(row205$tp, row205$fp, row205$fn, row205$tn), nrow = 2, byrow = TRUE)
  et <- suppressWarnings(epiR::epi.tests(tb, conf.level = 0.95))
  d <- et$detail
  se_row <- d[d$statistic == "se", ]
  check("epiR Se CI matches binom.test-based engine CI",
        abs(se_row$est - acc205$sens) < 1e-9 && abs(se_row$lower - acc205$sens_lo) < 1e-9,
        sprintf("engine [%.6f,%.6f] vs epiR [%.6f,%.6f]", acc205$sens_lo, acc205$sens_hi, se_row$lower, se_row$upper))
} else {
  cat("  [skip] epiR not installed -- cross-check skipped (optional dependency, not required)\n")
}

# ---------------------------------------------------------------- boundaries
cat("\nA2. Boundary / degenerate-input regression (spec section 4.9)\n")
acc_perfect <- accuracy_from_counts(20, 0, 0, 20)
check("perfect test: Se=Sp=1", acc_perfect$sens == 1 && acc_perfect$spec == 1)
check("perfect test: CP CI one-sided", abs(acc_perfect$sens_lo - 0.8318) < 1e-3 && acc_perfect$sens_hi == 1)
lr_perfect <- simel_lr(20, 0, 0, 20)
check("perfect test: LR+ = Inf, LR- = 0", is.infinite(lr_perfect$lr_pos) && lr_perfect$lr_neg == 0)
check("perfect test: LR CI is NA (not estimable), not an error", is.na(lr_perfect$lr_pos_lo) && is.na(lr_perfect$lr_neg_lo))

cp01 <- cp_ci(0, 12); cp1212 <- cp_ci(12, 12)
check("0/12 CP interval", abs(cp01$hi - 0.264648) < 1e-5, sprintf("[%.6f,%.6f]", cp01$lo, cp01$hi))
check("12/12 CP interval", abs(cp1212$lo - 0.735352) < 1e-5, sprintf("[%.6f,%.6f]", cp1212$lo, cp1212$hi))

bt00 <- tryCatch({ stats::binom.test(0, 0); "no error" }, error = function(e) "error")
check("binom.test(0,0) errors as R itself documents", bt00 == "error")

resp_const <- resp; pred_const <- rep(5, length(resp))
fit_const <- fit_full_roc(resp_const, pred_const, levels_vec, "<")
check("constant predictor: AUC = 0.5, no error", abs(fit_const$auc - 0.5) < 1e-9)

# Not a perfectly-separated micro-sample on purpose (one discordant pair:
# Poor's lowest score 3 is beaten by Good's highest score 4), so the AUC is
# checked against a hand Mann-Whitney computation rather than a literal
# transcribed from the spec's own (undisclosed) micro-sample construction --
# the spec names an example value (0.833333) but not the six numbers behind
# it, so asserting that exact literal here would be an unverified copy, not
# an independent check.
resp6 <- factor(c("Poor", "Poor", "Poor", "Good", "Good", "Good"), levels = levels_vec)
pred6 <- c(3, 6, 7, 1, 2, 4)
fit6 <- fit_full_roc(resp6, pred6, levels_vec, "<")
w6 <- suppressWarnings(stats::wilcox.test(pred6[resp6 == "Poor"], pred6[resp6 == "Good"]))
mwu6 <- unname(w6$statistic) / 9
check("n=6 micro-sample AUC == hand Mann-Whitney", abs(fit6$auc - mwu6) < 1e-9, sprintf("%.6f vs %.6f", fit6$auc, mwu6))
check("n=6 micro-sample is a genuine partial (not perfect) separation", fit6$auc > 0.5 && fit6$auc < 1,
      sprintf("%.6f", fit6$auc))
check("n=6 DeLong CI upper capped at 1 (not >1)", fit6$ci_high <= 1 + 1e-9, sprintf("%.6f", fit6$ci_high))

single_class_ok <- tryCatch({ pROC::roc(response = rep("Poor", 10), predictor = rnorm(10), quiet = TRUE); FALSE },
                            error = function(e) TRUE)
check("single-class response is rejected by pROC (engine relies on this)", single_class_ok)

# paired index-set mismatch is refused, never silently downgraded (DA-M09/MUST #7).
idx_a <- 1:100; idx_b <- 1:95
paired_err <- tryCatch({ assert_paired_sets(idx_a, idx_b); "no error" }, error = function(e) conditionMessage(e))
check("mismatched paired sets raise MS_INVALID_PAIRED_SET", grepl("MS_INVALID_PAIRED_SET", paired_err))

# Close every device opened since the pdf(NULL) guard at the top of Part A
# (normally just that one), then verify the counter is back to the baseline
# 1L -- the actual CONVENTIONS.md-mandated invariant (dev.cur() == 1L is R's
# always-present null device, never a leaked one).
while (grDevices::dev.cur() != 1L) grDevices::dev.off()
check("Part A: device counter restored to 1L", grDevices::dev.cur() == 1L)

# ---------------------------------------------------------------------------
# A3. Guardrails that fire only on an internal-inconsistency bug (DA-02, DA-09,
# DA-14, DA-15, DA-21) are exercised directly with a deliberately-broken input
# here, since a normal run of this module never produces the bad state they
# check for -- "never observed firing in an ordinary run" is the point of a
# canary, not evidence the check is dead code (pre-mortem checklist: "QC
# guardrails that can never fire").
cat("\nA3. QC guardrails that only fire on a deliberately broken input\n")
broken_flow <- list(identities = list(flow_balances = FALSE, positive_negative_sum = TRUE,
                                      tp_fn_equals_positive = TRUE, tn_fp_equals_negative = TRUE),
                    n_input = 100, n_excl_missing_index = 0, n_excl_missing_reference = 0,
                    n_excl_indeterminate_index = 0, n_excl_indeterminate_reference = 0, n_excl_other = 0,
                    n_analysed = 90, n_positive = 40, n_negative = 50)
check("DA-02 fires on a broken participant-flow identity", !is.null(qc_da02(broken_flow)))
check("DA-09 fires on J outside [0,1]", !is.null(qc_da09(1.44)))
check("DA-09 does not fire on a valid J", is.null(qc_da09(0.44)))
check("DA-14 fires when a point estimate sits outside its own CI", !is.null(qc_da14(0.95, 0.10, 0.30, "test")))
check("DA-14 does not fire on a consistent estimate/CI", is.null(qc_da14(0.20, 0.10, 0.30, "test")))
check("DA-15 fires on mismatched paired sample sizes", !is.null(qc_da15(100, 95, 10)))
check("DA-15 does not fire on identical sample sizes", is.null(qc_da15(100, 100, 0)))
check("DA-21 fires when a stray file is named", !is.null(qc_da21("Rplots.pdf")))
check("DA-21 does not fire on an empty stray-file list", is.null(qc_da21(character(0))))

# ============================================================================
# Part B -- effect_table round trip (spec section 15 item 7)
# ============================================================================
cat("\nB. effect_table round trip\n")
prim_et <- build_primary_effect_table(acc205,
  simel_lr(row205$tp, row205$fn, row205$fp, row205$tn), "hash1", 0.95, "cut-off 0.205 (prespecified)")
v_ok <- validate_effect_table(prim_et)
check("produced primary effect table validates ok=TRUE", isTRUE(v_ok$ok), paste(v_ok$errors, collapse = "; "))
check("produced primary effect table has zero validation warnings", length(v_ok$warnings) == 0,
      paste(v_ok$warnings, collapse = "; "))

broken_et <- prim_et
broken_et$estimate[1] <- broken_et$ci_high[1] + 10
v_broken <- validate_effect_table(broken_et)
check("deliberately broken table (estimate outside CI) -> ok=FALSE", !isTRUE(v_broken$ok))
check("broken table error names MS_SCHEMA_INVALID", any(grepl("MS_SCHEMA_INVALID", v_broken$errors)))

# ============================================================================
# B2 -- merge_labels() direct unit test (wave4-gate finding, discovered while
# adding the F-section regression checks below: the previous
# `for (nm in names(extra))` loop iterated over the OUTER list's names,
# always NULL for positional `...` arguments, so a --score-label/
# --compare-score-label CLI shorthand was NEVER actually merged in and DA-05
# wrongly blocked draft/ generation whenever labels.csv itself did not
# separately cover the same key.
# ============================================================================
cat("\nB2. merge_labels() CLI-shorthand merge (direct unit test)\n")
ml_base <- c(s100b = "S100B (ug/L)", outcome = "6-month neurological outcome")
ml_score_label <- c(score_extra = "Score Extra Label")
ml_compare_map <- c(wfns = "WFNS", s100b_dup = "S100B duplicate")
ml_out <- merge_labels(ml_base, ml_score_label, ml_compare_map)
check("merge_labels() keeps the base labels.csv keys", all(c("s100b", "outcome") %in% names(ml_out)))
check("merge_labels() actually merges a --score-label-shaped extra vector (was silently dropped before this fix)",
      "score_extra" %in% names(ml_out) && identical(unname(ml_out["score_extra"]), "Score Extra Label"))
check("merge_labels() actually merges a --compare-score-label-shaped extra vector (was silently dropped before this fix)",
      all(c("wfns", "s100b_dup") %in% names(ml_out)) &&
      identical(unname(ml_out["wfns"]), "WFNS") && identical(unname(ml_out["s100b_dup"]), "S100B duplicate"))
check("merge_labels() with only NULL extras returns the base unchanged", identical(merge_labels(ml_base, NULL, NULL), ml_base))

# ============================================================================
# Part C -- template completeness (spec section 15 item 9)
# ============================================================================
cat("\nC. Template completeness (list_templates('da.'))\n")
register_diagacc_templates()
da_ids <- list_templates("da.")
check("at least 20 da.* templates registered", length(da_ids) >= 20, sprintf("%d", length(da_ids)))

dummy_for_slot <- function(spec) {
  if (identical(spec$type, "number") && identical(spec$fmt, "%d")) return(3L)
  switch(spec$type,
    text = "sample text", list = c("a", "b"), number = 1.5, p = 0.031, p_bare = 0.031,
    ci = c(0.1, 0.9), effect_ci = c(0.5, 0.1, 0.9), direction = 1.2, pct_direction = 1.2,
    "sample text")
}
bad_pattern <- FALSE
for (id in da_ids) {
  tpl <- get_template(id)
  vals <- lapply(tpl$slots, dummy_for_slot)
  out <- tryCatch(fill(id, vals), error = function(e) paste("ERROR:", conditionMessage(e)))
  ok <- !grepl("^ERROR:", out)
  check(sprintf("template '%s' fills with dummy data", id), ok, if (!ok) out else "")
  if (ok) {
    if (grepl("P = 0\\.000", out) || grepl("P = <", out) || grepl("P<0\\.000", out) ||
        grepl("\\{\\{", out, fixed = FALSE) || grepl("NA \\(95%", out)) bad_pattern <- TRUE
  }
}
check("no template output contains a forbidden P/placeholder pattern", !bad_pattern)

# ============================================================================
# Part D -- ASCII check on every shipped .R file (spec section 15 item 8)
# ============================================================================
cat("\nD. ASCII-only check on scripts/ and tests/\n")
r_files <- list.files(c(scripts_dir, here), pattern = "\\.R$", full.names = TRUE)
non_ascii <- character(0)
for (f in r_files) {
  raw <- readBin(f, what = "raw", n = file.info(f)$size)
  if (any(raw > as.raw(127))) non_ascii <- c(non_ascii, basename(f))
}
check("every shipped .R file is pure ASCII", length(non_ascii) == 0, paste(non_ascii, collapse = ", "))

# ============================================================================
# Part E -- end-to-end CLI runs, cwd-independent (spec section 15 items 1-4, 6)
# ============================================================================
cat("\nE. End-to-end CLI runs (two different working directories)\n")

tmp_root <- file.path(tempdir(), "diagacc_smoke")
unlink(tmp_root, recursive = TRUE)
dir.create(tmp_root, recursive = TRUE)
cwd_a <- file.path(tmp_root, "cwd_a"); cwd_b <- file.path(tmp_root, "run_from_here_b")
dir.create(cwd_a); dir.create(cwd_b)

write.csv(cbind(aSAH, id = seq_len(nrow(aSAH))), file.path(tmp_root, "asah.csv"), row.names = FALSE)
labels_df <- data.frame(
  key = c("s100b", "ndka", "outcome", "Poor", "Good"),
  label = c("S100B (ug/L)", "NDKA (umol/L)", "6-month neurological outcome",
           "poor outcome (GOS 1-3)", "good outcome (GOS 4-5)"), stringsAsFactors = FALSE)
write.csv(labels_df, file.path(tmp_root, "labels.csv"), row.names = FALSE)

run_cli <- function(cwd, name, args) {
  outdir <- file.path(tmp_root, name)
  unlink(outdir, recursive = TRUE)
  before <- list.files(cwd)
  # This R build's system2() has no wd= argument (added in R 4.0.0 upstream,
  # but not present here) -- cwd-independence is instead exercised by
  # actually changing the CALLING process's working directory around the
  # system2() call, which is the more faithful test of "the script derives
  # its own path from commandArgs() rather than assuming cwd" anyway.
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(cwd)
  res <- suppressWarnings(system2("Rscript",
    c(shQuote(runner), args, "--outdir", shQuote(outdir)),
    stdout = TRUE, stderr = TRUE))
  setwd(old_wd)
  status <- attr(res, "status")
  after <- list.files(cwd)
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = outdir,
       stray = setdiff(after, before))
}

base_args <- c("--data", shQuote(file.path(tmp_root, "asah.csv")), "--score", "s100b",
              "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
              "--cutpoint", "0.205", "--cutpoint-source", "prespecified",
              "--cutpoints", "0.10,0.15,0.20,0.25,0.30,0.40,0.50",
              "--compare-score", "ndka", "--compare-score-label", shQuote("NDKA (umol/L)"),
              "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--boot-n", "200", "--seed", "20260814")

cat("  E1. run from cwd_a\n")
r1 <- run_cli(cwd_a, "e1", base_args)
check("E1 runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 5) else "")
check("E1 leaves no stray files in its cwd", length(r1$stray) == 0, paste(r1$stray, collapse = ", "))

cat("  E2. same command, run from a differently-named cwd_b -- outputs must match\n")
r2 <- run_cli(cwd_b, "e2", base_args)
check("E2 runs without error", r2$ok)
check("E2 leaves no stray files in its cwd", length(r2$stray) == 0, paste(r2$stray, collapse = ", "))
if (r1$ok && r2$ok) {
  j1 <- jsonlite::fromJSON(file.path(r1$dir, "results.json"))
  j2 <- jsonlite::fromJSON(file.path(r2$dir, "results.json"))
  check("cwd-independence: AUC identical between cwd_a and cwd_b runs", abs(j1$auc - j2$auc) < 1e-12)
  check("cwd-independence: primary Se identical", abs(j1$accuracy$sens - j2$accuracy$sens) < 1e-12)
}

if (r1$ok) {
  f <- list.files(r1$dir, recursive = TRUE)
  for (want in c("results.json", "draft/methods.md", "draft/results.md", "draft/figure_legends.md",
                "draft/stard_checklist.md", "qc/warnings.md", "qc/consistency.md",
                "provenance/session_info.txt", "provenance/spec_used.yaml",
                "tables/contingency_2x2.csv", "tables/accuracy_primary.csv", "tables/cutpoint_table.csv",
                "tables/pv_by_prevalence.csv", "tables/auc_summary.csv", "tables/auc_comparison.csv",
                "tables/participant_flow.csv", "figures/roc_curve.png", "figures/roc_curve.pdf",
                "figures/roc_comparison.png", "figures/score_distribution.png",
                "figures/participant_flow.png", "figures/participant_flow.pdf")) {
    check(sprintf("E1 produced %s", want), want %in% f)
  }
  check("E1: no Rplots.pdf anywhere in outdir", !any(grepl("Rplots\\.pdf$", f, ignore.case = TRUE)))

  j1 <- jsonlite::fromJSON(file.path(r1$dir, "results.json"))
  check("E1: AUC matches spec anchor via CLI", abs(j1$auc - 0.7313685637) < 1e-6, sprintf("%.10f", j1$auc))
  check("E1: DeLong comparison P matches spec's own hand-verified value (0.164295)",
        {
          cmp_csv <- utils::read.csv(file.path(r1$dir, "tables", "auc_comparison.csv"))
          abs(cmp_csv$p_value[1] - 0.1642951752) < 1e-4
        })
  drafttxt <- paste(readLines(file.path(r1$dir, "draft", "methods.md"), warn = FALSE), collapse = " ")
  drafttxt <- paste(drafttxt, paste(readLines(file.path(r1$dir, "draft", "results.md"), warn = FALSE), collapse = " "))
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", drafttxt))
  check("draft never prints 'P = <0.001' (comparison-operator-plus-equals bug)", !grepl("P = <", drafttxt))
  check("draft never prints 'P = 1.000'", !grepl("P = 1\\.000", drafttxt))
  check("draft does not contain raw column name 's100b' (labels were supplied)", !grepl("\\bs100b\\b", drafttxt))

  accuracy_md <- paste(readLines(file.path(r1$dir, "tables", "accuracy_primary.md"), warn = FALSE), collapse = "\n")
  auc_md <- paste(readLines(file.path(r1$dir, "tables", "auc_summary.md"), warn = FALSE), collapse = "\n")
  comparison_md <- paste(readLines(file.path(r1$dir, "tables", "auc_comparison.md"), warn = FALSE), collapse = "\n")
  results_md <- paste(readLines(file.path(r1$dir, "draft", "results.md"), warn = FALSE), collapse = "\n")
  stard_md <- paste(readLines(file.path(r1$dir, "draft", "stard_checklist.md"), warn = FALSE), collapse = "\n")
  check("E1 reader-facing accuracy table omits implementation Model and empty P columns",
        !grepl("| Model |", accuracy_md, fixed = TRUE) && !grepl("| P |", accuracy_md, fixed = TRUE))
  check("E1 reader-facing AUC summary omits implementation Model and empty P columns",
        !grepl("| Model |", auc_md, fixed = TRUE) && !grepl("| P |", auc_md, fixed = TRUE))
  check("E1 reader-facing AUC comparison calls the effect an AUC difference",
        grepl("AUC difference (95% CI)", comparison_md, fixed = TRUE) && !grepl("prop_diff", comparison_md, fixed = TRUE))
  check("E1 Results labels the AUC interval with its configured confidence level",
        grepl("area under the ROC curve.*95% CI", results_md))
  check("E1 STARD item 19 points to the participant-flow diagram",
        grepl("figures/participant_flow.{png,pdf}", stard_md, fixed = TRUE))

  # Figures: render-level proof (MUST #19) -- file exists, non-trivial size,
  # AND correct PNG magic bytes; ggplot_build() succeeding is explicitly not
  # accepted as proof (see file header).
  png_magic <- as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
  for (fig in c("roc_curve.png", "roc_comparison.png", "score_distribution.png", "participant_flow.png")) {
    p <- file.path(r1$dir, "figures", fig)
    sz <- file.info(p)$size
    magic <- readBin(p, what = "raw", n = 8)
    check(sprintf("%s exists and is >5000 bytes", fig), file.exists(p) && isTRUE(sz > 5000), sprintf("%s bytes", sz))
    check(sprintf("%s has valid PNG magic bytes", fig), identical(magic, png_magic))
    if (requireNamespace("png", quietly = TRUE)) {
      img <- png::readPNG(p, native = FALSE)
      opaque <- length(dim(img)) < 3 || dim(img)[3] < 4 || all(img[, , 4] == 1)
      check(sprintf("%s has an opaque background", fig), opaque)
    } else {
      cat(sprintf("  [note] png package unavailable; opacity check skipped for %s\n", fig))
    }
  }

  cat("  E3. re-render with a changed parameter (--conf-level) actually changes the file\n")
  r3 <- run_cli(cwd_a, "e3", c(base_args, "--conf-level", "0.90"))
  check("E3 runs without error", r3$ok)
  if (r3$ok) {
    p1 <- file.path(r1$dir, "figures", "roc_curve.png"); p3 <- file.path(r3$dir, "figures", "roc_curve.png")
    check("changing --conf-level changes roc_curve.png's bytes (re-render is real, not cached)",
          !identical(readBin(p1, "raw", file.info(p1)$size), readBin(p3, "raw", file.info(p3)$size)))
    j3 <- jsonlite::fromJSON(file.path(r3$dir, "results.json"))
    check("--conf-level 0.90 actually changes the CI width (not just the label)",
          (j3$accuracy$sens_hi - j3$accuracy$sens_lo) < (j1$accuracy$sens_hi - j1$accuracy$sens_lo),
          sprintf("90%% width=%.4f vs 95%% width=%.4f", j3$accuracy$sens_hi - j3$accuracy$sens_lo,
                  j1$accuracy$sens_hi - j1$accuracy$sens_lo))
    m3 <- paste(readLines(file.path(r3$dir, "draft", "results.md"), warn = FALSE), collapse = " ")
    check("--conf-level 0.90 is reflected in the draft text (not hardcoded 95%)", grepl("90% CI", m3))
  }
}

cat("  E4. every DA-xx rule fires at least once across this test's scenarios (or is exercised directly above)\n")
# DA-01/03/06/07/08/09/10/11/12/13/14/15/17/18/19/20 are exercised via Part A/E's
# scenarios and the dedicated scenarios below; DA-02/04/16/21/22 need their own inputs.

d_bad_flow <- cbind(aSAH, id = seq_len(nrow(aSAH)))
d_bad_flow$id[2] <- d_bad_flow$id[1]  # duplicate id -> DA-04
write.csv(d_bad_flow, file.path(tmp_root, "asah_dup.csv"), row.names = FALSE)
r_dup <- run_cli(cwd_a, "e_dup", c("--data", shQuote(file.path(tmp_root, "asah_dup.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "0.205", "--cutpoint-source", "prespecified", "--id", "id",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "1"))
check("r_dup CLI invocation completes (guard for the DA-04 assertion below)", r_dup$ok,
      if (!r_dup$ok) utils::tail(strsplit(r_dup$log, "\n")[[1]], 5) else "")
if (r_dup$ok) {
  qc_dup <- paste(readLines(file.path(r_dup$dir, "qc", "warnings.md"), warn = FALSE), collapse = "\n")
  check("DA-04 fires on a duplicated id column", grepl("DA-04", qc_dup))
}

d_indet <- cbind(aSAH, id = seq_len(nrow(aSAH)))
d_indet$outcome <- as.character(d_indet$outcome)
d_indet$outcome[1:5] <- "Indeterminate"
write.csv(d_indet, file.path(tmp_root, "asah_indet.csv"), row.names = FALSE)
r_indet <- run_cli(cwd_a, "e_indet", c("--data", shQuote(file.path(tmp_root, "asah_indet.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "0.205", "--cutpoint-source", "prespecified", "--indeterminate-value", "Indeterminate",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "1"))
check("indeterminate run completes", r_indet$ok, if (!r_indet$ok) utils::tail(strsplit(r_indet$log, "\n")[[1]], 5) else "")
if (r_indet$ok) {
  qc_indet <- paste(readLines(file.path(r_indet$dir, "qc", "warnings.md"), warn = FALSE), collapse = "\n")
  check("DA-16 fires when indeterminate results are present", grepl("DA-16", qc_indet))
  check("indeterminate sensitivity table produced", file.exists(file.path(r_indet$dir, "tables", "indeterminate_sensitivity.csv")))
}

# DA-22 needs >=3 pairwise comparisons; aSAH only has 2 natural comparator
# columns (ndka, wfns) alongside s100b, so a third (jittered duplicate of
# s100b, seeded for reproducibility) is added purely to exercise this rule.
set.seed(99)
d_multi <- cbind(aSAH, id = seq_len(nrow(aSAH)))
d_multi$s100b_dup <- d_multi$s100b + stats::rnorm(nrow(d_multi), 0, 0.01)
write.csv(d_multi, file.path(tmp_root, "asah_multi.csv"), row.names = FALSE)
r_multi <- run_cli(cwd_a, "e_multi", c(base_args[-c(1, 2)], "--data", shQuote(file.path(tmp_root, "asah_multi.csv")),
  "--compare-score", "wfns", "--compare-score-label", "WFNS",
  "--compare-score", "s100b_dup", "--compare-score-label", shQuote("S100B duplicate")))
check("r_multi CLI invocation completes (guard for the DA-22 assertion below)", r_multi$ok,
      if (!r_multi$ok) utils::tail(strsplit(r_multi$log, "\n")[[1]], 5) else "")
if (r_multi$ok) {
  qc_multi <- paste(readLines(file.path(r_multi$dir, "qc", "warnings.md"), warn = FALSE), collapse = "\n")
  check("DA-22 fires with >=3 pairwise AUC comparisons", grepl("DA-22", qc_multi))
}

nolabels_args <- c("--data", shQuote(file.path(tmp_root, "asah.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "0.205", "--cutpoint-source", "prespecified", "--seed", "1")
r_nolabels <- run_cli(cwd_a, "e_nolabels", nolabels_args)
check("r_nolabels CLI invocation completes (guard for the DA-05 assertion below)", r_nolabels$ok,
      if (!r_nolabels$ok) utils::tail(strsplit(r_nolabels$log, "\n")[[1]], 5) else "")
if (r_nolabels$ok) {
  check("no --labels: draft/ not generated", !file.exists(file.path(r_nolabels$dir, "draft", "methods.md")))
  qc_nolab <- paste(readLines(file.path(r_nolabels$dir, "qc", "warnings.md"), warn = FALSE), collapse = "\n")
  check("no --labels: DA-05 fires", grepl("DA-05", qc_nolab))
}

# ============================================================================
# F. Regression checks for the 2026-08-14 wave4-gate fixes (one block per
# finding, in the same order as the acceptance report's fix log).
# ============================================================================
cat("\nF. Wave4-gate regression checks\n")

read_all <- function(p) if (file.exists(p)) paste(readLines(p, warn = FALSE), collapse = "\n") else ""

# --- F1 (blocker): --indeterminate positive/negative actually substitutes,
# instead of being a no-op identical to --indeterminate exclude. ------------
indet_base <- c("--data", shQuote(file.path(tmp_root, "asah_indet.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "0.205", "--cutpoint-source", "prespecified", "--indeterminate-value", "Indeterminate",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "1")
r_indet_pos <- run_cli(cwd_a, "e_indet_pos", c(indet_base, "--indeterminate", "positive"))
r_indet_neg <- run_cli(cwd_a, "e_indet_neg", c(indet_base, "--indeterminate", "negative"))
check("F1: --indeterminate positive run completes", r_indet_pos$ok,
      if (!r_indet_pos$ok) utils::tail(strsplit(r_indet_pos$log, "\n")[[1]], 5) else "")
check("F1: --indeterminate negative run completes", r_indet_neg$ok,
      if (!r_indet_neg$ok) utils::tail(strsplit(r_indet_neg$log, "\n")[[1]], 5) else "")
if (r_indet$ok && r_indet_pos$ok && r_indet_neg$ok) {
  j_excl <- jsonlite::fromJSON(file.path(r_indet$dir, "results.json"))
  j_pos  <- jsonlite::fromJSON(file.path(r_indet_pos$dir, "results.json"))
  j_neg  <- jsonlite::fromJSON(file.path(r_indet_neg$dir, "results.json"))
  check("F1: exclude policy analyses 108 of 113 (5 indeterminate rows dropped)", j_excl$n_analysed == 108,
        sprintf("%d", j_excl$n_analysed))
  check("F1: positive/negative policies admit the 5 indeterminate rows (n_analysed == 113)",
        j_pos$n_analysed == 113 && j_neg$n_analysed == 113,
        sprintf("pos=%d neg=%d", j_pos$n_analysed, j_neg$n_analysed))
  check("F1: --indeterminate positive is NOT byte-identical to --indeterminate exclude (was a no-op before this fix)",
        !isTRUE(all.equal(j_excl$accuracy$sens, j_pos$accuracy$sens)) || !isTRUE(all.equal(j_excl$n_analysed, j_pos$n_analysed)))
  check("F1: --indeterminate positive and --indeterminate negative give different Se (both actually applied)",
        !isTRUE(all.equal(j_pos$accuracy$sens, j_neg$accuracy$sens)))
  it_csv_pos <- utils::read.csv(file.path(r_indet_pos$dir, "tables", "indeterminate_sensitivity.csv"), stringsAsFactors = FALSE)
  check("F1: indeterminate_sensitivity table has 3 scenario rows (baseline/as-positive/as-negative) even under a substitution policy",
        nrow(it_csv_pos) == 3, sprintf("%d rows", nrow(it_csv_pos)))
  stard_excl <- read_all(file.path(r_indet$dir, "draft", "stard_checklist.md"))
  stard_pos <- read_all(file.path(r_indet_pos$dir, "draft", "stard_checklist.md"))
  check("F1: STARD item 15 says 'excluded' under the exclude policy", grepl("excluded from the primary analysis", stard_excl))
  check("F1: STARD item 15 says 'treated as target-condition' under the positive policy", grepl("treated as target-condition 'Poor'", stard_pos))
  qc_pos <- read_all(file.path(r_indet_pos$dir, "qc", "warnings.md"))
  check("F1: DA-16 message under --indeterminate positive says 'treated as', not 'handled as positive'",
        grepl("treated as target-condition 'Poor'", qc_pos))
}

# F1b: --compare-score paired with --indeterminate positive/negative must not
# spuriously trip MS_INVALID_PAIRED_SET/DA-15 -- cc2 has to track the same
# substitution policy as the primary cc (a direct consequence of the F1 fix
# that would otherwise silently break every paired comparison run under a
# substitution policy).
r_indet_pos_cmp <- run_cli(cwd_a, "e_indet_pos_cmp", c(indet_base, "--indeterminate", "positive",
  "--compare-score", "ndka", "--compare-score-label", "NDKA"))
check("F1b: --compare-score + --indeterminate positive does not spuriously fail the paired-set check",
      r_indet_pos_cmp$ok, if (!r_indet_pos_cmp$ok) utils::tail(strsplit(r_indet_pos_cmp$log, "\n")[[1]], 8) else "")
if (r_indet_pos_cmp$ok) {
  qc_cmp <- read_all(file.path(r_indet_pos_cmp$dir, "qc", "warnings.md"))
  check("F1b: DA-15 does not fire on the --indeterminate positive + --compare-score combination", !grepl("DA-15", qc_cmp))
}

# --- F2 (blocker): draft/results.md's flow sentence must be arithmetically
# self-consistent with tables/participant_flow.md, not recomputed by hand. --
if (r_indet$ok) {
  results_indet <- read_all(file.path(r_indet$dir, "draft", "results.md"))
  m <- regmatches(results_indet, regexec("Of ([0-9]+) participants assessed, ([0-9]+) were excluded", results_indet))[[1]]
  flow_csv <- utils::read.csv(file.path(r_indet$dir, "tables", "participant_flow.csv"), stringsAsFactors = FALSE)
  n_input_flow <- flow_csv$N[flow_csv$Stage == "Input records"]
  n_analysed_flow <- flow_csv$N[flow_csv$Stage == "Analysed"]
  check("F2: results.md flow sentence parses (n_input, n_excluded found)", length(m) == 3, results_indet)
  if (length(m) == 3) {
    n_input_prose <- as.integer(m[2]); n_excluded_prose <- as.integer(m[3])
    check("F2: results.md n_input matches tables/participant_flow.md", n_input_prose == n_input_flow,
          sprintf("prose=%d table=%d", n_input_prose, n_input_flow))
    check("F2: results.md n_excluded == n_input - n_analysed (was silently wrong under exclude-policy indeterminates before this fix)",
          n_excluded_prose == (n_input_flow - n_analysed_flow),
          sprintf("prose n_excluded=%d, n_input-n_analysed=%d", n_excluded_prose, n_input_flow - n_analysed_flow))
  }
}

# --- F3 (blocker): a non-default --conf-level must not leave a hardcoded
# "95% CI" header on accuracy_primary.md (mixed effect_type table). ---------
if (r3$ok) {
  prim_md_90 <- read_all(file.path(r3$dir, "tables", "accuracy_primary.md"))
  check("F3: accuracy_primary.md header says '90% CI' under --conf-level 0.90", grepl("90% CI", prim_md_90, fixed = TRUE))
  check("F3: accuracy_primary.md header does NOT say '95% CI' under --conf-level 0.90", !grepl("95% CI", prim_md_90, fixed = TRUE))
}

# --- F4 (blocker): the 0.5 continuity-corrected LR sensitivity analysis
# promised by DA-08/DA-11/table-notes must actually be produced. -----------
r_zerocell <- run_cli(cwd_a, "e_zerocell", c("--data", shQuote(file.path(tmp_root, "asah.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "-100", "--cutpoint-source", "exploratory",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "1"))
check("F4: zero-cell scenario (cut-off below every score) completes", r_zerocell$ok,
      if (!r_zerocell$ok) utils::tail(strsplit(r_zerocell$log, "\n")[[1]], 8) else "")
if (r_zerocell$ok) {
  qc_zc <- read_all(file.path(r_zerocell$dir, "qc", "warnings.md"))
  check("F4: DA-08 fires (zero cell present)", grepl("DA-08", qc_zc))
  check("F4: DA-11 fires (continuity correction applied)", grepl("DA-11", qc_zc))
  check("F4: tables/lr_continuity_corrected.csv is actually written", file.exists(file.path(r_zerocell$dir, "tables", "lr_continuity_corrected.csv")))
  if (file.exists(file.path(r_zerocell$dir, "tables", "lr_continuity_corrected.csv"))) {
    lrcc <- utils::read.csv(file.path(r_zerocell$dir, "tables", "lr_continuity_corrected.csv"), stringsAsFactors = FALSE)
    check("F4: lr_continuity_corrected has the 3 expected rows (LR+, LR-, DOR)", nrow(lrcc) == 3, sprintf("%d rows", nrow(lrcc)))
  }
  check("F4: DA-08/DA-11 messages point at the file that actually exists", grepl("lr_continuity_corrected", qc_zc))
  # F8 (major): the "not estimable to not estimable" broken phrase must be
  # collapsed to a single "CI not estimable" statement.
  results_zc <- read_all(file.path(r_zerocell$dir, "draft", "results.md"))
  check("F8: results.md never prints the broken 'not estimable to not estimable' phrase", !grepl("not estimable to not estimable", results_zc))
  check("F8: results.md uses the collapsed 'CI not estimable' phrase instead", grepl("CI not estimable", results_zc))
}

# --- F5/F9 (majors): --pauc must produce a real number everywhere it is
# promised (auc_summary row, results.json, results.md sentence, a legend). -
r_pauc <- run_cli(cwd_a, "e_pauc", c("--data", shQuote(file.path(tmp_root, "asah.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "0.205", "--cutpoint-source", "prespecified",
  "--pauc", "0.9,1.0", "--pauc-focus", "specificity", "--boot-n", "200",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "20260814"))
check("F5: --pauc scenario completes", r_pauc$ok, if (!r_pauc$ok) utils::tail(strsplit(r_pauc$log, "\n")[[1]], 8) else "")
if (r_pauc$ok) {
  auc_csv_pauc <- utils::read.csv(file.path(r_pauc$dir, "tables", "auc_summary.csv"), stringsAsFactors = FALSE)
  check("F5: auc_summary.csv has a pauc row (analysis_id == 'pauc')", any(auc_csv_pauc$analysis_id == "pauc"),
        paste(unique(auc_csv_pauc$analysis_id), collapse = ","))
  j_pauc <- jsonlite::fromJSON(file.path(r_pauc$dir, "results.json"))
  check("F5: results.json carries a non-null pauc$estimate", !is.null(j_pauc$pauc) && is.numeric(j_pauc$pauc$estimate))
  results_pauc <- read_all(file.path(r_pauc$dir, "draft", "results.md"))
  check("F5: results.md contains a partial-AUC sentence", grepl("partial area under the ROC curve", results_pauc))
  legends_pauc <- read_all(file.path(r_pauc$dir, "draft", "figure_legends.md"))
  check("F9: figure_legends.md numbers figures sequentially over what was actually rendered (1, 2, 3 -- no gap)",
        grepl("## Figure 1", legends_pauc) && grepl("## Figure 2", legends_pauc) && grepl("## Figure 3", legends_pauc))
  check("F9: figure_legends.md does not skip straight from Figure 1 to Figure 3 (no comparison figure was produced this run)",
        !grepl("## Figure 1[\\s\\S]*## Figure 3[\\s\\S]*## Figure 2", legends_pauc, perl = TRUE))
  check("F9: the pAUC figure has its own legend paragraph", grepl("Partial (area under the ROC curve|AUC)", legends_pauc))
  check("F5: pauc_region.png was written", file.exists(file.path(r_pauc$dir, "figures", "pauc_region.png")))
}

# --- F6 (major): qc/consistency.md must mechanically re-read and compare
# rendered artefacts, not just print the in-memory number a second time. ---
if (r1$ok) {
  consistency_txt <- read_all(file.path(r1$dir, "qc", "consistency.md"))
  check("F6: consistency.md's AUC-vs-auc_summary.csv check reports OK (mechanically re-read, not just restated)",
        grepl("AUC: full_fit$auc vs tables/auc_summary.csv", consistency_txt, fixed = TRUE) && grepl(": OK", consistency_txt))
  check("F6: consistency.md's Youden-J-vs-cutpoint_table.csv check is present (>= 3 shared numbers compared, MUST #18)",
        grepl("cutpoint_table.csv", consistency_txt, fixed = TRUE))
}

# --- F7 (major): cutpoint_optimism.md must distinguish the bootstrap
# cut-off-reselection CI from the fixed-cut-off internally-validated CI. ---
# (also exercises F-major "cv_method_label, not the raw --internal-validation
# enum, in draft/methods.md" -- the datadriven-cutpoint methods sentence was
# never reached by any existing scenario before this addition.)
r_youden <- run_cli(cwd_a, "e_youden", c("--data", shQuote(file.path(tmp_root, "asah.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "youden", "--internal-validation", "loo",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "20260814"))
check("F7: data-driven (--cutpoint youden) scenario completes", r_youden$ok,
      if (!r_youden$ok) utils::tail(strsplit(r_youden$log, "\n")[[1]], 8) else "")
if (r_youden$ok) {
  cutopt_md <- read_all(file.path(r_youden$dir, "tables", "cutpoint_optimism.md"))
  check("F7: cutpoint_optimism.md has a 'CI method' column", grepl("CI method", cutopt_md))
  check("F7: cutpoint_optimism.md names the bootstrap re-selection method", grepl("cut-off re-selected", cutopt_md))
  check("F7: cutpoint_optimism.md names the fixed-cut-off internally-validated method", grepl("fixed cut-off", cutopt_md))
  methods_youden <- read_all(file.path(r_youden$dir, "draft", "methods.md"))
  check("F-major5: methods.md says 'leave-one-out', not the raw CLI enum 'loo', for the internal-validation method",
        grepl("leave-one-out internally validated", methods_youden))
  check("F-major5: methods.md does not leak the bare enum token 'loo' as a standalone word",
        !grepl("(?<![A-Za-z0-9_])loo(?![A-Za-z0-9_])", methods_youden, perl = TRUE))
}

# --- D9 (major): out-of-bag bootstrap validation must report a percentile
# interval over per-resample Se/Sp (not Clopper-Pearson on one pooled 2x2).
# --- D16 (minor): Methods/STARD item 14 follow --ci-method. ---
r_boot_iv <- run_cli(cwd_a, "d9_boot", c("--data", shQuote(file.path(tmp_root, "asah.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "youden", "--internal-validation", "bootstrap", "--ci-method", "wilson",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "20260814"))
check("D9: --internal-validation bootstrap scenario completes", r_boot_iv$ok,
      if (!r_boot_iv$ok) utils::tail(strsplit(r_boot_iv$log, "\n")[[1]], 8) else "")
if (r_boot_iv$ok && r_youden$ok) {
  ci_width <- function(tab, qty_pat) {
    r <- tab[grepl(qty_pat, tab$Quantity) & !grepl("apparent", tab$Quantity), ]
    b <- as.numeric(strsplit(r$CI[1], " to ")[[1]]); b[2] - b[1]
  }
  tab_boot <- utils::read.csv(file.path(r_boot_iv$dir, "tables", "cutpoint_optimism.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  tab_loo <- utils::read.csv(file.path(r_youden$dir, "tables", "cutpoint_optimism.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  w_boot <- ci_width(tab_boot, "^Sensitivity"); w_loo <- ci_width(tab_loo, "^Sensitivity")
  check("D9: bootstrap internal-validation Se CI is at least half as wide as the LOO CI (old pooled CP interval was ~9x too narrow)",
        is.finite(w_boot) && is.finite(w_loo) && w_boot >= 0.5 * w_loo, sprintf("boot width=%.4f loo width=%.4f", w_boot, w_loo))
  check("D9: bootstrap rows are labelled 'out-of-bag bootstrap (B resamples, percentile interval)', not 0.632+",
        any(grepl("out-of-bag bootstrap \\([0-9]+ resamples, percentile interval\\)", tab_boot$Quantity)) && !any(grepl("0\\.632", tab_boot$Quantity)))
  methods_boot <- read_all(file.path(r_boot_iv$dir, "draft", "methods.md"))
  check("D9: Methods names the out-of-bag percentile bootstrap and never claims 0.632+",
        grepl("out-of-bag bootstrap", methods_boot, fixed = TRUE) && !grepl("0.632", methods_boot, fixed = TRUE))
  check("D9: STARD item 17 names the internal-validation method",
        grepl("out-of-bag bootstrap", read_all(file.path(r_boot_iv$dir, "draft", "stard_checklist.md")), fixed = TRUE))
  check("D16: --ci-method wilson -> Methods says Wilson score, not Clopper-Pearson",
        grepl("Wilson score", methods_boot, fixed = TRUE) && !grepl("Clopper-Pearson", methods_boot, fixed = TRUE))
  check("D16: --ci-method wilson -> STARD item 14 says Wilson score, not Clopper-Pearson",
        { sd14 <- read_all(file.path(r_boot_iv$dir, "draft", "stard_checklist.md"))
          grepl("Wilson score confidence intervals", sd14, fixed = TRUE) && !grepl("Clopper-Pearson", sd14, fixed = TRUE) })
  check("D16: default --ci-method exact still says Clopper-Pearson in Methods",
        grepl("Clopper-Pearson", methods_youden, fixed = TRUE))
}

# --- F-major6 (DA-01/STARD 16): indeterminate rows must never be counted as
# "missing" -- DA-01 must not fire, and STARD 16 must say 0 true-missing, on
# a dataset whose only irregularity is 5 indeterminate (not NA) results. ---
if (r_indet$ok) {
  qc_indet_txt <- read_all(file.path(r_indet$dir, "qc", "warnings.md"))
  # NB: warnings.md's own header line always reads "DA-01..DA-23" (the range
  # of codes this report covers), so a bare grepl("DA-01", ...) would match
  # on EVERY run regardless of whether the rule fired -- match the rendered
  # bullet-point form ("**DA-01**: ...", see render_qc_md()) instead.
  check("F-major6: DA-01 does NOT fire on an indeterminate-only dataset (no row is actually NA)",
        !grepl("**DA-01**", qc_indet_txt, fixed = TRUE))
  stard_indet <- read_all(file.path(r_indet$dir, "draft", "stard_checklist.md"))
  check("F-major6: STARD item 16 reports 0 true-missing records, not the 5 indeterminate ones", grepl("0 of 113 records excluded for missing", stard_indet))
}

# --- F-major7 (DA-23): a --subgroup analysis where every level is skipped
# must be disclosed, not silently absent, and STARD 17 must reflect that. --
d_subskip <- cbind(aSAH, id = seq_len(nrow(aSAH)))
d_subskip$tinygrp <- as.character(seq_len(nrow(d_subskip)) %% 30)  # ~30 levels, ~3-4 rows each -- all < 5
write.csv(d_subskip, file.path(tmp_root, "asah_subskip.csv"), row.names = FALSE)
r_subskip <- run_cli(cwd_a, "e_subskip", c("--data", shQuote(file.path(tmp_root, "asah_subskip.csv")), "--score", "s100b",
  "--reference", "outcome", "--positive-class", "Poor", "--direction", "higher-is-positive",
  "--cutpoint", "0.205", "--cutpoint-source", "prespecified", "--subgroup", "tinygrp",
  "--labels", shQuote(file.path(tmp_root, "labels.csv")), "--seed", "1"))
check("F-major7: all-levels-skipped subgroup scenario completes", r_subskip$ok,
      if (!r_subskip$ok) utils::tail(strsplit(r_subskip$log, "\n")[[1]], 8) else "")
if (r_subskip$ok) {
  check("F-major7: subgroup_accuracy.csv is NOT produced (every level skipped)",
        !file.exists(file.path(r_subskip$dir, "tables", "subgroup_accuracy.csv")))
  qc_subskip <- read_all(file.path(r_subskip$dir, "qc", "warnings.md"))
  # Same header-collision caveat as the DA-01 check above -- match the
  # rendered bullet, not the "DA-01..DA-23" range mentioned in every header.
  check("F-major7: DA-23 fires disclosing the skipped subgroup levels", grepl("**DA-23**", qc_subskip, fixed = TRUE))
  stard_subskip <- read_all(file.path(r_subskip$dir, "draft", "stard_checklist.md"))
  check("F-major7: STARD item 17 points at DA-23 instead of a table that was never written",
        grepl("DA-23", stard_subskip))
}

# --- F-major9 (cutpoint_table.md Primary highlighting when the primary
# cut-off is not itself one of --cutpoints): reuses r1 (--cutpoint 0.205 is
# not in --cutpoints 0.10,0.15,0.20,0.25,0.30,0.40,0.50). -------------------
if (r1$ok) {
  ct_csv_r1 <- utils::read.csv(file.path(r1$dir, "tables", "cutpoint_table.csv"), stringsAsFactors = FALSE)
  primary_row <- ct_csv_r1[abs(ct_csv_r1$Cutoff - 0.205) < 1e-9, , drop = FALSE]
  check("F-major9: the primary cut-off (0.205, not itself in --cutpoints) is merged into the multi-cutoff grid",
        nrow(primary_row) == 1, sprintf("%d matching row(s)", nrow(primary_row)))
  if (nrow(primary_row) == 1) {
    check("F-major9: that merged row is marked Primary = TRUE", isTRUE(primary_row$Primary[1]) || identical(as.character(primary_row$Primary[1]), "TRUE"))
  }

  # --- F-major10 (reader-facing display formatting, not a raw engine dump) --
  ct_md_r1 <- read_all(file.path(r1$dir, "tables", "cutpoint_table.md"))
  check("F-major10: cutpoint_table.md does not leak the internal column name 'Sensitivity_lo'", !grepl("Sensitivity_lo", ct_md_r1))
  check("F-major10: cutpoint_table.md uses the combined estimate-with-CI display style", grepl("\\d\\.\\d\\d\\d \\(", ct_md_r1))
  pv_md_r1 <- read_all(file.path(r1$dir, "tables", "pv_by_prevalence.md"))
  check("F-major10: pv_by_prevalence.md does not leak the internal field name 'is_sample_prevalence'", !grepl("is_sample_prevalence", pv_md_r1))
  check("F-major10: pv_by_prevalence.md's Table 4 footnote states the Se/Sp held constant", grepl("held constant across this projection", pv_md_r1))

  # --- model_spec_hash forwarding (minor): accuracy_primary.csv's hash must
  # not be silently NA when auc_summary.csv/provenance carry a real one. ----
  prim_csv_r1 <- utils::read.csv(file.path(r1$dir, "tables", "accuracy_primary.csv"), stringsAsFactors = FALSE)
  auc_csv_r1 <- utils::read.csv(file.path(r1$dir, "tables", "auc_summary.csv"), stringsAsFactors = FALSE)
  check("minor: accuracy_primary.csv's model_spec_hash is not NA", !any(is.na(prim_csv_r1$model_spec_hash)))
  check("minor: accuracy_primary.csv's model_spec_hash matches auc_summary.csv's",
        all(prim_csv_r1$model_spec_hash == auc_csv_r1$model_spec_hash[1]))

  # --- da.caveat.multiplicity threshold (minor): r1 has exactly ONE
  # comparison (s100b vs ndka), so the multiplicity caveat should NOT fire. -
  results_r1 <- read_all(file.path(r1$dir, "draft", "results.md"))
  check("minor: da.caveat.multiplicity does not fire with only 1 AUC comparison", !grepl("not adjusted for multiplicity", results_r1))
}
if (r_multi$ok) {
  results_multi <- read_all(file.path(r_multi$dir, "draft", "results.md"))
  check("minor: da.caveat.multiplicity fires with >=2 AUC comparisons", grepl("not adjusted for multiplicity", results_multi))
  qc_multi_txt <- read_all(file.path(r_multi$dir, "qc", "warnings.md"))
  check("minor: DA-22 message does not reference the nonexistent --p-adjust flag as something to supply",
        !grepl("supply --p-adjust", qc_multi_txt))
}

# --- --help lists --spec (minor) -------------------------------------------
help_out <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE))
check("minor: --help documents --spec", any(grepl("--spec", help_out, fixed = TRUE)))

# ============================================================================
cat(sprintf("\n%d check(s) failed out of the full run.\n", length(fails)))
if (length(fails)) {
  cat("Failed checks:\n"); for (f in fails) cat(" -", f, "\n")
  quit(status = 1)
}
cat("All smoke checks passed.\n")
quit(status = 0)
