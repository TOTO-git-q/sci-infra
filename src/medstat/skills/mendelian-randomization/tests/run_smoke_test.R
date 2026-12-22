#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise mr_core.R/mr_report.R directly and run_mr.R
# end to end; checks the invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Synthetic data only (deterministic seed, no network, no bundled fixture) --
# matches assoc-workflow/rcs-analysis's convention. Cwd-independent: uses
# `here` resolved from the script's own --file= path, and can be launched
# from any working directory. Exits non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
runner <- file.path(scripts_dir, "run_mr.R")
rscript_bin <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

suppressPackageStartupMessages({
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(scripts_dir, "mr_core.R"))
  source(file.path(scripts_dir, "mr_plots.R"))
  source(file.path(scripts_dir, "mr_report.R"))
})

fails <- character(0)
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------- 1. synthetic data ----
cat("\n1. Synthetic instrument data with a known causal effect\n")
set.seed(42)
n_snp <- 25
true_beta <- 0.30
bx <- stats::rnorm(n_snp, mean = 0.20, sd = 0.04)     # strong instruments (F ~ 100)
sx <- rep(0.02, n_snp)
sy <- rep(0.03, n_snp)
by <- true_beta * bx + stats::rnorm(n_snp, sd = sy)
snp_ids <- sprintf("rs%04d", seq_len(n_snp))
inst <- data.frame(snp = snp_ids, effect_allele = "A", other_allele = "G", eaf = 0.3,
                   beta_exposure = bx, se_exposure = sx, pval_exposure = 1e-20,
                   beta_outcome = by, se_outcome = sy, pval_outcome = 0.01,
                   stringsAsFactors = FALSE)
validate_instruments(inst)

# ------------------------------------------------- 2. instrument strength ----
cat("\n2. F-statistic is always computed from data, never transcribed\n")
inst_with_bad_fstat <- inst
inst_with_bad_fstat$f_statistic <- 0  # a malicious/stale input field, should be IGNORED
fs1 <- instrument_strength(inst)
inst_norm2 <- normalize_instrument_columns(inst_with_bad_fstat)
fs2 <- instrument_strength(inst_norm2)
check("F-statistic ignores any user-supplied f_statistic field and recomputes from beta/se",
      isTRUE(all.equal(fs1$f_statistic, fs2$f_statistic)))
check("strong synthetic instruments have mean F well above 10", mean(fs1$f_statistic) > 50,
      sprintf("mean F = %.1f", mean(fs1$f_statistic)))

# --------------------------------------------------------------- 3. IVW -----
cat("\n3. IVW recovers the true causal effect and matches an independent WLS cross-check\n")
ivw <- ivw_fit(inst$beta_exposure, inst$beta_outcome, inst$se_outcome)
check("IVW point estimate within 3 SE of the true causal beta (0.30)",
      abs(ivw$beta - true_beta) < 3 * ivw$se, sprintf("beta=%.4f se=%.4f", ivw$beta, ivw$se))
lm_ref <- stats::lm(by ~ bx - 1, weights = 1 / sy^2, data = data.frame(bx = inst$beta_exposure, by = inst$beta_outcome, sy = inst$se_outcome))
check("IVW point estimate matches an independent weighted-least-squares-through-origin fit exactly",
      abs(ivw$beta - unname(stats::coef(lm_ref)[1])) < 1e-8,
      sprintf("ivw=%.10f lm=%.10f", ivw$beta, unname(stats::coef(lm_ref)[1])))
check("Cochran's Q is non-negative with df = n_snp - 1", ivw$Q >= 0 && ivw$Q_df == n_snp - 1)
check("I^2 is in [0, 100]", ivw$I2 >= 0 && ivw$I2 <= 100)

# ----------------------------------------------------------- 4. MR-Egger ----
cat("\n4. MR-Egger: sign-orientation step matches an independent lm() cross-check exactly\n")
egger <- mr_egger_fit(inst$beta_exposure, inst$beta_outcome, inst$se_outcome)
flip <- sign(inst$beta_exposure); flip[flip == 0] <- 1
bx_o <- abs(inst$beta_exposure); by_o <- flip * inst$beta_outcome
lm_egger <- stats::lm(by_o ~ bx_o, weights = 1 / inst$se_outcome^2)
check("MR-Egger slope matches an independent oriented-lm() point estimate exactly",
      abs(egger$beta - unname(stats::coef(lm_egger)[2])) < 1e-8,
      sprintf("egger=%.10f lm=%.10f", egger$beta, unname(stats::coef(lm_egger)[2])))
check("MR-Egger intercept matches an independent oriented-lm() point estimate exactly",
      abs(egger$intercept - unname(stats::coef(lm_egger)[1])) < 1e-8)
# The lm() default residual SE (using its own n-2 divisor with NO floor-at-1
# dispersion correction) should be <= our phi-floored SE always (phi=max(1,.)
# only ever inflates, never shrinks, relative to lm()'s raw estimate) --
# this is the audit's own cross-checked formula (mr_core.R header comment).
check("MR-Egger's phi=max(1,.) floor never makes the SE smaller than the unfloored WLS SE",
      egger$se >= summary(lm_egger)$coefficients[2, 2] - 1e-8,
      sprintf("egger_se=%.6f lm_se=%.6f", egger$se, summary(lm_egger)$coefficients[2, 2]))

cat("  4b. Sign-orientation actually changes the result on data with mixed-sign beta_exposure\n")
bx_mixed <- inst$beta_exposure * sample(c(1, -1), n_snp, replace = TRUE, prob = c(0.5, 0.5))
by_mixed <- true_beta * bx_mixed + stats::rnorm(n_snp, sd = sy)
egger_mixed <- mr_egger_fit(bx_mixed, by_mixed, sy)
# a naive (non-oriented) WLS fit on the same mixed-sign data:
lm_naive <- stats::lm(by_mixed ~ bx_mixed, weights = 1 / sy^2)
check("oriented MR-Egger slope differs from the naive (unoriented) WLS slope when beta_exposure has mixed signs",
      abs(egger_mixed$beta - unname(stats::coef(lm_naive)[2])) > 1e-6 ||
        abs(egger_mixed$se - summary(lm_naive)$coefficients[2, 2]) > 1e-6)

cat("  4c. MR-Egger with <3 instruments returns NA with an explanatory note, not a fabricated number\n")
egger_few <- mr_egger_fit(bx[1:2], by[1:2], sy[1:2])
check("MR-Egger with 2 instruments returns NA beta", is.na(egger_few$beta))
check("MR-Egger with 2 instruments carries an explanatory note", nzchar(egger_few$note))

# ------------------------------------------------------ 5. weighted median ----
cat("\n5. Weighted median: order-invariant, both arms perturbed in the bootstrap\n")
med <- weighted_median_fit(inst$beta_exposure, inst$beta_outcome, inst$se_exposure, inst$se_outcome, nboot = 300, seed = 1)
ord <- sample(seq_len(n_snp))
med_shuffled <- weighted_median_fit(inst$beta_exposure[ord], inst$beta_outcome[ord], inst$se_exposure[ord], inst$se_outcome[ord], nboot = 300, seed = 1)
check("weighted median point estimate is invariant to row order", abs(med$beta - med_shuffled$beta) < 1e-10)
check("weighted median recovers the true causal effect within 4 SE", abs(med$beta - true_beta) < 4 * med$se,
      sprintf("beta=%.4f se=%.4f", med$beta, med$se))

# Regression guard for audit sec 2.1.4: perturbing ONLY beta_outcome (the
# defect) must give a materially different SE than perturbing both arms (the
# fix) on data where se_exposure carries real information.
.wm_outcome_only_boot <- function(bx, by, sx, sy, nboot, seed) {
  ratios <- by / bx; w <- (bx / sy)^2
  set.seed(seed)
  boot <- numeric(nboot)
  for (i in seq_len(nboot)) boot[i] <- .weighted_median_scalar(stats::rnorm(length(by), by, sy) / bx, w)
  stats::sd(boot)
}
se_outcome_only <- .wm_outcome_only_boot(inst$beta_exposure, inst$beta_outcome, inst$se_exposure, inst$se_outcome, 300, 1)
check("perturbing both arms (this module's method) gives a >= SE than perturbing outcome only (the audit's sec 2.1.4 defect)",
      med$se >= se_outcome_only - 1e-9, sprintf("both=%.5f outcome_only=%.5f", med$se, se_outcome_only))

# -------------------------------------------------------- 6. weighted mode ----
cat("\n6. Weighted mode: adaptive bandwidth scales with the ratio spread, not a fixed constant\n")
mode1 <- weighted_mode_fit(inst$beta_exposure, inst$beta_outcome, inst$se_exposure, inst$se_outcome,
                           phi = 1, nboot = 300, seed = 2)
# Scale the whole ratio distribution by 100x (same relative structure, wildly
# different absolute scale) -- a HARD-CODED bandwidth (the audit's sec 2.1.5
# defect) would produce a wildly wrong bandwidth-to-spread ratio on this
# rescaled data; an adaptive one keeps the same relative bandwidth/spread.
by_scaled <- (inst$beta_outcome / inst$beta_exposure) * 100 * inst$beta_exposure
mode_scaled <- weighted_mode_fit(inst$beta_exposure, by_scaled, inst$se_exposure, inst$se_outcome * 100,
                                 phi = 1, nboot = 300, seed = 2)
check("weighted mode point estimate scales linearly with a 100x rescaling of beta_outcome (adaptive bandwidth, not fixed)",
      abs(mode_scaled$beta - 100 * mode1$beta) < 0.5 * abs(100 * mode1$beta) + 1,
      sprintf("scaled_mode=%.3f 100x_original=%.3f", mode_scaled$beta, 100 * mode1$beta))
check("weighted mode recovers the true causal effect within 5 SE", abs(mode1$beta - true_beta) < 5 * mode1$se,
      sprintf("beta=%.4f se=%.4f", mode1$beta, mode1$se))
check("weighted mode SE is strictly positive (not the audit's underflowed P=0.00e+00 pattern)",
      mode1$se > 0 && !is.na(mode1$p_value) && mode1$p_value > 0)

cat("  6b. D1 regression: weighted-mode SE is the Hartwig (2017) ratio bootstrap, not by*/bx*
")
# The old paired bootstrap formed by*/bx* with bx* ~ N(bx, sx); an
# instrument with small |bx|/sx then produced draws with bx* near 0, and
# sd(boot) exploded (engine SE 10406.7 on the ldlc/chdlodds data vs 0.361
# from MendelianRandomization::mr_mbe). The reference algorithm draws the
# Wald ratio itself with its first-order SE se_outcome/|beta_exposure|, so
# the bootstrap SE must not depend on se_exposure at all.
mode_sx10 <- weighted_mode_fit(inst$beta_exposure, inst$beta_outcome, inst$se_exposure * 10, inst$se_outcome,
                               phi = 1, nboot = 300, seed = 2)
check("weighted mode SE does not depend on se_exposure (ratio bootstrap, D1)",
      abs(mode_sx10$se - mode1$se) < 1e-12, sprintf("se=%.5f se(sx x10)=%.5f", mode1$se, mode_sx10$se))
check("weighted mode declares normal inference so mr_ci_crit() uses qnorm",
      identical(mode1$inference, "normal") && abs(mr_ci_crit(mode1) - stats::qnorm(0.975)) < 1e-12)
if (requireNamespace("MendelianRandomization", quietly = TRUE)) {
  ldl <- list(bx = MendelianRandomization::ldlc, sx = MendelianRandomization::ldlcse,
              by = MendelianRandomization::chdlodds, sy = MendelianRandomization::chdloddsse)
  m_ldl <- weighted_mode_fit(ldl$bx, ldl$by, ldl$sx, ldl$sy, phi = 1, nboot = 500, seed = 7)
  m_ref <- MendelianRandomization::mr_mbe(MendelianRandomization::mr_input(bx = ldl$bx, bxse = ldl$sx, by = ldl$by, byse = ldl$sy),
                                          weighting = "weighted", stderror = "simple", iterations = 2000, seed = 7)
  check("ldlc/chdlodds weighted-mode SE within 25% of mr_mbe(weighted, simple) (old engine: 10406.7 vs 0.361)",
        abs(m_ldl$se / m_ref@StdError - 1) < 0.25, sprintf("engine=%.4f mr_mbe=%.4f", m_ldl$se, m_ref@StdError))
} else {
  cat("  [note] MendelianRandomization not installed; ldlc weighted-mode SE cross-check skipped.
")
}

# ------------------------------------------------------- 7. leave-one-out ----
cat("\n7. Leave-one-out re-fits IVW with each SNP excluded\n")
loo <- leave_one_out(inst)
check("leave-one-out produces one row per SNP", nrow(loo) == n_snp)
check("leave-one-out estimates all lie near the full-sample IVW estimate for homogeneous data",
      max(abs(loo$estimate - ivw$beta)) < 0.5)

# ----------------------------------------------------- 8. Steiger, honest ----
cat("\n8. Steiger: NOT computed without both sample sizes; computed and correct-direction with them\n")
st_missing <- steiger_directionality(inst, n_exposure = NULL, n_outcome = 500)
check("Steiger is not computed when n_exposure is missing (no fabricated result)", !isTRUE(st_missing$computed))
check("Steiger's 'not computed' reason names what is missing", grepl("n_exposure", st_missing$reason))

st_ok <- steiger_directionality(inst, n_exposure = 500000, n_outcome = 50000)
check("Steiger computes when both sample sizes are supplied", isTRUE(st_ok$computed))
check("Steiger P value is in [0,1]", st_ok$p_value >= 0 && st_ok$p_value <= 1)
check("Steiger supports the true exposure->outcome direction on this synthetic (strong-exposure-instrument) data",
      isTRUE(st_ok$correct_direction))

# --------------------------------------------------- 9. flexible columns ----
cat("\n9. Column-name aliasing accepts documented alternate spellings (audit sec 2.1.1 fix)\n")
messy <- data.frame(RSID = inst$snp, Effect_Allele = inst$effect_allele, `OTHER.allele` = inst$other_allele,
                    EAF = inst$eaf, `BETA.exposure` = inst$beta_exposure, `SE.exposure` = inst$se_exposure,
                    beta_outcome = inst$beta_outcome, SE_out = inst$se_outcome,
                    check.names = FALSE, stringsAsFactors = FALSE)
norm <- tryCatch(normalize_instrument_columns(messy), error = function(e) e)
check("mixed-case/separator column names are accepted without error", !inherits(norm, "error"),
      if (inherits(norm, "error")) conditionMessage(norm) else "")
if (!inherits(norm, "error")) {
  check("aliased columns carry the correct values through", all.equal(norm$beta_exposure, inst$beta_exposure) |> isTRUE())
}

missing_cols <- data.frame(snp = inst$snp, beta_exposure = inst$beta_exposure, stringsAsFactors = FALSE)
err <- tryCatch({ normalize_instrument_columns(missing_cols); "no_error" }, error = function(e) conditionMessage(e))
check("missing required columns raise MS_MISSING_COLUMNS naming what is absent", grepl("^MS_MISSING_COLUMNS", err))

# ---------------------------------------------------- 10. harmonisation -----
cat("\n10. Two-file harmonisation: aligns, flips, and drops as documented\n")
# rs1: matched alleles (A/G both files)                    -> aligned, no flip
# rs2: swapped alleles (exp C/T, out T/C)                   -> flipped, sign reversed
# rs3: mismatched, non-complementary alleles (exp A/G, out T/C) -> dropped (mismatched_alleles)
# rs4: palindromic (A/T both arms), EAF far from 0.5 on both arms, same EAF on
#      both -> resolvable, treated as aligned (not flipped)
# rs5: palindromic (A/T both arms), EAF close to 0.5 on both arms -> strand
#      unresolvable -> dropped (palindromic_ambiguous)
exp_df <- data.frame(snp = c("rs1", "rs2", "rs3", "rs4", "rs5"),
                     effect_allele = c("A", "C", "A", "A", "A"),
                     other_allele  = c("G", "T", "G", "T", "T"),
                     eaf = c(0.3, 0.2, 0.5, 0.85, 0.50),
                     beta_exposure = c(0.2, 0.15, 0.25, 0.10, 0.12), se_exposure = rep(0.02, 5),
                     stringsAsFactors = FALSE)
out_df <- data.frame(snp = c("rs1", "rs2", "rs3", "rs4", "rs5"),
                     effect_allele = c("A", "T", "T", "A", "A"),
                     other_allele  = c("G", "C", "C", "T", "T"),
                     eaf = c(0.3, 0.75, 0.9, 0.83, 0.51),
                     beta_exposure = c(0.05, -0.03, 0.10, 0.04, 0.02), se_exposure = rep(0.02, 5),
                     stringsAsFactors = FALSE)
h <- harmonize_two_arm_data(exp_df, out_df)
check("rs1 (matched alleles) is aligned, not flipped",
      h$instruments$harmonization_action[h$instruments$snp == "rs1"] == "aligned")
check("rs2 (swapped alleles, C/T vs T/C) is flipped (sign reversed)",
      h$instruments$harmonization_action[h$instruments$snp == "rs2"] == "flipped" &&
        abs(h$instruments$beta_outcome[h$instruments$snp == "rs2"] - 0.03) < 1e-9)
check("rs3 (mismatched, non-complementary alleles A/G vs T/C) is dropped",
      "rs3" %in% h$dropped$snp)
check("rs4 (palindromic, EAF far from 0.5 on both arms) is kept, strand resolved",
      "rs4" %in% h$instruments$snp)
check("rs5 (palindromic, EAF close to 0.5 on both arms) is dropped as strand-ambiguous",
      "rs5" %in% h$dropped$snp && h$dropped$harmonization_action[h$dropped$snp == "rs5"] == "palindromic_ambiguous")

# ------------------------------------------------------- 11. QC / reports ----
cat("\n11. QC guardrails: MR-01 fires on weak instruments; F-stat-based, blocking\n")
weak_inst <- inst
weak_inst$beta_exposure <- weak_inst$beta_exposure * 0.02  # crush signal, F << 10
weak_inst$beta_outcome <- true_beta * weak_inst$beta_exposure + stats::rnorm(n_snp, sd = sy)
fs_weak <- instrument_strength(weak_inst)
ivw_weak <- ivw_fit(weak_inst$beta_exposure, weak_inst$beta_outcome, weak_inst$se_outcome)
egger_weak <- mr_egger_fit(weak_inst$beta_exposure, weak_inst$beta_outcome, weak_inst$se_outcome)
st_weak <- steiger_directionality(weak_inst, NULL, NULL)
qc_weak <- mr_qc(fs_weak, egger_weak, ivw_weak, n_snp, st_weak)
check("MR-01 triggers on weak instruments (mean F < 10)",
      qc_weak$triggered[qc_weak$id == "MR-01"], sprintf("mean F = %.2f", mean(fs_weak$f_statistic)))
check("MR-01 is blocking", qc_weak$blocking[qc_weak$id == "MR-01"])
check("qc_blocks_draft() withholds without --force", qc_blocks_draft(qc_weak, force = FALSE))
check("qc_blocks_draft() proceeds with --force", !qc_blocks_draft(qc_weak, force = TRUE))

# --------------------------------------------------- 12. end-to-end CLI -----
cat("\n12. End-to-end CLI (run_mr.R)\n")
tmp <- file.path(tempdir(), "mr_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
inst_csv <- file.path(tmp, "instruments.csv")
utils::write.csv(inst, inst_csv, row.names = FALSE)

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(rscript_bin, c(shQuote(runner), args, "--outdir", shQuote(out)),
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

r1 <- run("full", c("--instruments", shQuote(inst_csv), "--exposure-name", shQuote("Test exposure"),
                    "--outcome-name", shQuote("Test outcome"), "--n-exposure", "500000",
                    "--n-outcome", "50000", "--nboot", "200", "--prefix", "run1"))
check("full run completes without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 8) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("tables/run1_mr_results.csv", "tables/run1_mr_results.md",
                 "tables/run1_diagnostics.csv", "tables/run1_diagnostics.md",
                 "tables/run1_instrument_strength.csv", "tables/run1_harmonised_instruments.csv",
                 "tables/run1_leave_one_out.csv", "figures/run1_scatter.png", "figures/run1_scatter.pdf",
                 "figures/run1_forest.png", "figures/run1_forest.pdf", "figures/run1_funnel.png",
                 "figures/run1_leave_one_out.png", "draft/run1_draft.md", "qc/run1_qc.md", "qc/run1_qc.csv",
                 "provenance/run1_run_settings.yaml", "provenance/session_info.txt", "run1_results.json")) {
    check(sprintf("produced %s", want), want %in% f)
  }
  dt <- draft_text(r1$dir, "run1")
  check("draft has IV assumptions, Methods, and Results sections",
        grepl("## Instrumental-variable assumptions", dt) && grepl("## Methods", dt) && grepl("## Results", dt))
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", dt))
  check("draft never prints 'P = <'", !grepl("P = <", dt, fixed = TRUE))
  check("draft's Steiger sentence used the supplied sample sizes (not 'was not performed')",
        !grepl("was not performed", dt))

  et <- utils::read.csv(file.path(r1$dir, "tables", "run1_mr_results.csv"))
  check("mr_results.csv has exactly 4 estimator rows", nrow(et) == 4)
  check("mr_results.csv analysis_id set is exactly the four estimators",
        setequal(et$analysis_id, c("IVW", "MR-Egger", "Weighted median", "Weighted mode")))
  # D11 regression: the reader-facing Table 1 drops analysis_id, so `term`
  # must carry the method name (it used to repeat the exposure label 4x).
  check("mr_results.csv term column names the four estimators (D11)",
        identical(as.character(et$term), c("IVW", "MR-Egger", "Weighted median", "Weighted mode")))
  t1_md <- paste(readLines(file.path(r1$dir, "tables", "run1_mr_results.md"), warn = FALSE), collapse = "
")
  check("rendered Table 1 shows each method name (D11)",
        all(vapply(c("| IVW", "| MR-Egger", "| Weighted median", "| Weighted mode"),
                   function(s) grepl(s, t1_md, fixed = TRUE), logical(1))))
  nn <- !is.na(et$ci_low) & !is.na(et$ci_high) & !is.na(et$estimate)
  check("CI never inverted (ci_low <= estimate <= ci_high)",
        all(et$ci_low[nn] - 1e-9 <= et$estimate[nn] & et$estimate[nn] <= et$ci_high[nn] + 1e-9))

  j <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r1$dir, "run1_results.json")) else NULL
  if (!is.null(j)) {
    check("results.json flags steiger_computed = TRUE (sample sizes were supplied)", isTRUE(j$steiger_computed))
    check("results.json n_snp matches the instrument file", identical(as.integer(j$n_snp), as.integer(n_snp)))
  }

  png_paths <- list.files(file.path(r1$dir, "figures"), pattern = "\\.png$", full.names = TRUE)
  if (requireNamespace("png", quietly = TRUE)) {
    for (png_path in png_paths) {
      img <- png::readPNG(png_path, native = FALSE)
      opaque <- length(dim(img)) == 3L && dim(img)[3] %in% c(3L, 4L) &&
        (dim(img)[3] == 3L || all(img[, , 4] == 1))
      check(sprintf("%s has an opaque white-background PNG device", basename(png_path)), opaque)
    }
  } else {
    cat("  [note] png package unavailable; PNG opacity checks skipped.\n")
  }
}

cat("\n13. --effect-scale OR: pooled table, forest, and leave-one-out all exponentiate consistently\n")
r2 <- run("or_scale", c("--instruments", shQuote(inst_csv), "--effect-scale", "OR", "--nboot", "150", "--prefix", "run2"))
check("OR-scale run completes", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 8) else "")
if (r2$ok) {
  et2 <- utils::read.csv(file.path(r2$dir, "tables", "run2_mr_results.csv"))
  ivw_row <- et2[et2$analysis_id == "IVW", ]
  check("OR-scale IVW estimate is exp(beta) (positive, plausible OR range), not the raw beta",
        ivw_row$estimate > 0 && abs(ivw_row$estimate - exp(ivw$beta)) < 0.15 * exp(ivw$beta))
  check("OR-scale effect_type column says 'OR'", all(et2$effect_type[!is.na(et2$estimate)] == "OR"))
}

cat("\n14. Fewer than 3 instruments: MR-Egger row is NA with a note, run still completes\n")
inst_small <- inst[1:2, ]
inst_small_csv <- file.path(tmp, "instruments_small.csv")
utils::write.csv(inst_small, inst_small_csv, row.names = FALSE)
r3 <- run("few", c("--instruments", shQuote(inst_small_csv), "--prefix", "run3"))
check("run with 2 instruments completes (a real limitation, not a crash)", r3$ok,
      if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 8) else "")
if (r3$ok) {
  et3 <- utils::read.csv(file.path(r3$dir, "tables", "run3_mr_results.csv"))
  egger_row3 <- et3[et3$analysis_id == "MR-Egger", ]
  check("MR-Egger row is NA (not a fabricated number) with fewer than 3 instruments", is.na(egger_row3$estimate))
  check("MR-Egger's NA row carries an explanatory note", nzchar(egger_row3$notes) && !is.na(egger_row3$notes))
}

cat("\n15. Weak-instrument dataset: MR-01 withholds the draft; --force overrides\n")
weak_csv <- file.path(tmp, "weak.csv")
utils::write.csv(weak_inst, weak_csv, row.names = FALSE)
r4 <- run("weak_blocked", c("--instruments", shQuote(weak_csv), "--nboot", "100", "--prefix", "wk"))
check("weak-instrument run completes (a blocked draft is not a crash)", r4$ok)
if (r4$ok) {
  dt4 <- draft_text(r4$dir, "wk")
  check("draft was withheld", grepl("DRAFT WITHHELD", dt4))
  check("Methods was NOT produced when blocked", !grepl("## Methods", dt4))
}
r5 <- run("weak_forced", c("--instruments", shQuote(weak_csv), "--nboot", "100", "--force", "--prefix", "wkf"))
check("weak-instrument run with --force completes", r5$ok)
if (r5$ok) {
  dt5 <- draft_text(r5$dir, "wkf")
  check("--force produces Methods/Results despite the blocking rule", grepl("## Methods", dt5))
  settings <- readLines(file.path(r5$dir, "provenance", "wkf_run_settings.yaml"), warn = FALSE)
  check("the override is recorded in provenance/", any(grepl("force_override_used: TRUE", settings)))
}

cat("\n16. Two-file (--exposure-data/--outcome-data) CLI path harmonises and runs\n")
exp_csv <- file.path(tmp, "exp.csv"); out_csv <- file.path(tmp, "out.csv")
exp_big <- data.frame(snp = inst$snp, effect_allele = inst$effect_allele, other_allele = inst$other_allele,
                      eaf = inst$eaf, beta = inst$beta_exposure, se = inst$se_exposure, stringsAsFactors = FALSE)
out_big <- data.frame(snp = inst$snp, effect_allele = inst$effect_allele, other_allele = inst$other_allele,
                      eaf = inst$eaf, beta = inst$beta_outcome, se = inst$se_outcome, stringsAsFactors = FALSE)
utils::write.csv(exp_big, exp_csv, row.names = FALSE)
utils::write.csv(out_big, out_csv, row.names = FALSE)
r6 <- run("pair", c("--exposure-data", shQuote(exp_csv), "--outcome-data", shQuote(out_csv),
                    "--nboot", "100", "--prefix", "pair"))
check("--exposure-data/--outcome-data CLI path completes", r6$ok,
      if (!r6$ok) utils::tail(strsplit(r6$log, "\n")[[1]], 8) else "")
if (r6$ok) {
  check("harmonisation log was written", file.exists(file.path(r6$dir, "tables", "pair_harmonisation_log.csv")))
  et6 <- utils::read.csv(file.path(r6$dir, "tables", "pair_mr_results.csv"))
  ivw6 <- et6[et6$analysis_id == "IVW", ]
  check("harmonised-pair-mode IVW estimate matches the pre-harmonised single-file IVW estimate (same underlying data)",
        abs(ivw6$estimate - ivw$beta) < 1e-6)
}

r7 <- run("both_modes", c("--instruments", shQuote(inst_csv), "--exposure-data", shQuote(exp_csv),
                          "--outcome-data", shQuote(out_csv), "--prefix", "bad"))
check("passing --instruments AND --exposure-data/--outcome-data together is rejected",
      !r7$ok && grepl("MS_INVALID_PARAMETER", r7$log))

r8 <- run("neither", character(0))
check("passing neither --instruments nor the pair is rejected", !r8$ok)

# ---------------------------------------------- 17. round-2 acceptance fixes --
# Everything below is a regression guard for the round-2 acceptance findings
# (2026-08-14 fix log). Grouped by finding, unit-level first (fast, no
# subprocess), then the CLI-level checks that need a real run_mr.R process.

cat("\n17. iv_assumption_statements() takes (fstats, egger, ivw, steiger, n_snp, f_threshold) -- the call shape run_mr.R actually uses\n")
iv_test <- tryCatch(iv_assumption_statements(fs1, egger, ivw, st_ok, n_snp, f_threshold = 10),
                    error = function(e) e)
check("iv_assumption_statements() does not error with run_mr.R's real 6-argument call shape", !inherits(iv_test, "error"),
      if (inherits(iv_test, "error")) conditionMessage(iv_test) else "")
if (!inherits(iv_test, "error")) {
  check("iv_assumption_statements() returns all three assumption statements", all(c("relevance", "independence", "exclusion_restriction") %in% names(iv_test)))
}

cat("\n18. --f-threshold threads into MR-01's message, Table 2, and the IV-assumption text (not hard-coded 10)\n")
qc_f30 <- mr_qc(fs1, egger, ivw, n_snp, st_ok, f_threshold = 30)
check("MR-01's message names the supplied --f-threshold (30), not a hard-coded 10",
      grepl("threshold of 30", qc_f30$message[qc_f30$id == "MR-01"], fixed = TRUE))
diag_f30 <- mr_diagnostics_table(fs1, ivw, egger, st_ok, f_threshold = 30)
check("Table 2's F-statistic row detail names F < 30, not F < 10",
      grepl("F < 30", diag_f30$Detail[diag_f30$Diagnostic == "Instrument strength (mean F-statistic)"], fixed = TRUE))
iv_f30 <- iv_assumption_statements(fs1, egger, ivw, st_ok, n_snp, f_threshold = 30)
check("the relevance IV-assumption sentence names F < 30 when --f-threshold 30 is supplied",
      grepl("F < 30", iv_f30$relevance, fixed = TRUE))

cat("\n19. Methods states heterogeneity/pleiotropy PROCEDURE only; Results states the Q/I^2/intercept VALUES (STROBE-MR item 16)\n")
res_test <- list(exposure_label = "Test exposure", outcome_label = "Test outcome", n_snp = n_snp,
                 fstats = fs1, fits = list("IVW" = ivw, "MR-Egger" = egger, "Weighted median" = med, "Weighted mode" = mode1),
                 iv = iv_test, steiger = st_ok, alpha = 0.05, mode_phi = 1, nboot = 300,
                 harmonized = FALSE, f_threshold = 10, effect_scale = "beta", harm = NULL)
methods_test <- mr_methods_en(res_test)
results_test <- mr_results_en(res_test)
check("Methods does NOT restate Cochran's Q's numeric value (Q=...)", !grepl("Q=[0-9]", methods_test))
check("Methods states the heterogeneity/pleiotropy PROCEDURE sentence", grepl("assessed with Cochran's Q", methods_test, fixed = TRUE))
check("Results states Cochran's Q's numeric value (Q=...)", grepl("Q=[0-9]", results_test))
check("Results states the MR-Egger intercept's numeric value", grepl("intercept=", results_test, fixed = TRUE))

cat("\n20. --effect-scale OR propagates into the drafted Results prose (not just Table 1/forest/leave-one-out)\n")
res_or <- res_test; res_or$effect_scale <- "OR"
results_or <- mr_results_en(res_or)
check("Results prose says 'was OR =' when --effect-scale OR is set", grepl("was OR =", results_or, fixed = TRUE))
check("Results prose does NOT say 'was beta =' when --effect-scale OR is set", !grepl("was beta =", results_or, fixed = TRUE))
results_beta <- mr_results_en(res_test)
check("Results prose says 'was beta =' with the default beta scale", grepl("was beta =", results_beta, fixed = TRUE))

cat("\n21. res[[\"harm\"]] (not res$harm, which R partial-matches to 'harmonized'): a two-file run's Methods states the harmonisation cascade without crashing\n")
res_harm <- res_test
res_harm$harmonized <- TRUE
res_harm$harm <- list(n_input_exposure = 30, n_input_outcome = 28, n_merged = 25, n_kept = 22, dropped = data.frame(snp = character(3)))
methods_harm <- tryCatch(mr_methods_en(res_harm), error = function(e) e)
check("mr_methods_en() does not crash on a harmonized run with res$harm populated", !inherits(methods_harm, "error"),
      if (inherits(methods_harm, "error")) conditionMessage(methods_harm) else "")
if (!inherits(methods_harm, "error")) {
  check("the harmonisation-cascade paragraph names the actual counts from res$harm", grepl("30 exposure-file", methods_harm, fixed = TRUE))
}
# The historical crash needed `harmonized = TRUE` with `harm` ABSENT from the
# list (as run_mr.R produced before this fix) -- R's `$` partial-matches
# "harm" onto "harmonized" (a bare TRUE) when no exact "harm" element exists,
# so the old bug is only reproducible via res[["harm"]] being genuinely
# missing, which mr_methods_en() now guards with res[["harm"]] (exact match)
# instead of res$harm.
res_no_harm <- res_test; res_no_harm$harmonized <- TRUE
res_no_harm$harm <- NULL  # `$<-NULL` REMOVES the list element entirely (unlike list(harm=NULL) at construction, which keeps a NULL-valued element present) -- this reproduces "harm" genuinely absent from res, the exact precondition for the historical `$` partial-match-onto-"harmonized" crash.
methods_no_harm <- tryCatch(mr_methods_en(res_no_harm), error = function(e) e)
check("mr_methods_en() does not crash when harmonized=TRUE but 'harm' is absent from res (the historical partial-match crash)",
      !inherits(methods_no_harm, "error"), if (inherits(methods_no_harm, "error")) conditionMessage(methods_no_harm) else "")

cat("\n22. Cochran's Q exclusion-restriction wording is one-directional (a non-significant Q is not evidence FOR valid instruments)\n")
iv_nonsig_q <- iv_assumption_statements(fs1, egger, ivw, st_ok, n_snp)  # inst's own Q is non-significant on homogeneous synthetic data
check("Cochran's Q P is non-significant on this run's own homogeneous synthetic data (precondition for the check below)", ivw$Q_p >= 0.05, sprintf("Q_p=%.4f", ivw$Q_p))
check("non-significant Q's sentence does NOT claim this 'is not consistent with' invalid instruments (the old is/is-not toggle)",
      !grepl("is not consistent with some instruments being invalid", iv_nonsig_q$exclusion_restriction, fixed = TRUE))
check("non-significant Q's sentence instead says it does not EXCLUDE balanced-pleiotropy invalid instruments",
      grepl("does not exclude invalid instruments whose pleiotropic effects are balanced", iv_nonsig_q$exclusion_restriction, fixed = TRUE))

cat("\n23. MR-05 fires (triggered = TRUE) for BOTH sub-conditions: Steiger not computed, AND Steiger computed-but-wrong-direction\n")
rev_bx <- seq(0.045, 0.055, length.out = 12); rev_sx <- rep(0.5, 12)   # tiny exposure signal relative to its SE -> low F_exposure
rev_by <- seq(0.95, 1.05, length.out = 12); rev_sy <- rep(0.05, 12)    # large outcome signal relative to its SE -> high F_outcome
rev_inst <- data.frame(snp = sprintf("rv%02d", 1:12), beta_exposure = rev_bx, se_exposure = rev_sx,
                       beta_outcome = rev_by, se_outcome = rev_sy, stringsAsFactors = FALSE)
rev_fs <- instrument_strength(rev_inst)
rev_ivw <- ivw_fit(rev_bx, rev_by, rev_sy)
rev_egger <- mr_egger_fit(rev_bx, rev_by, rev_sy)
rev_steiger <- steiger_directionality(rev_inst, n_exposure = 100000, n_outcome = 100000)
check("the crafted reverse-causation dataset actually has R2_outcome > R2_exposure (precondition)",
      isTRUE(rev_steiger$computed) && !isTRUE(rev_steiger$correct_direction),
      sprintf("R2_exp=%.4f R2_out=%.4f", rev_steiger$r2_exposure %||% NA, rev_steiger$r2_outcome %||% NA))
rev_qc <- mr_qc(rev_fs, rev_egger, rev_ivw, 12, rev_steiger)
mr05_row <- rev_qc[rev_qc$id == "MR-05", ]
check("MR-05's machine-readable 'triggered' column is TRUE when Steiger computed a wrong direction (previously stuck FALSE)",
      isTRUE(mr05_row$triggered))
check("MR-05's human-readable message agrees with 'triggered' (both say [TRIGGERED])",
      isTRUE(mr05_row$triggered) == grepl("[TRIGGERED]", mr05_row$message, fixed = TRUE))
check("MR-05's severity is bumped to 'high' for the reverse-causation case (was 'low' for every case)",
      identical(mr05_row$severity, "high"))
qc_missing_steiger <- mr_qc(fs1, egger, ivw, n_snp, list(computed = FALSE, reason = "test"))
mr05_missing_row <- qc_missing_steiger[qc_missing_steiger$id == "MR-05", ]
check("MR-05 still triggers (severity 'low') for the plain 'not computed' case", isTRUE(mr05_missing_row$triggered) && identical(mr05_missing_row$severity, "low"))

cat("\n24. eaf alias no longer accepts 'maf' -- a MAF-only palindromic SNP is dropped (ambiguous), not silently kept with a possibly-wrong sign\n")
maf_only <- data.frame(snp = "rsM", beta_exposure = 0.1, se_exposure = 0.02, maf = 0.2, stringsAsFactors = FALSE)
norm_maf <- normalize_instrument_columns(maf_only, required = c("snp", "beta_exposure", "se_exposure"))
check("'maf' is no longer renamed to 'eaf' by normalize_instrument_columns()", !"eaf" %in% names(norm_maf))
maf_exp <- data.frame(snp = "rsPal", effect_allele = "A", other_allele = "T", maf = 0.20,
                      beta_exposure = 0.10, se_exposure = 0.02, stringsAsFactors = FALSE)
maf_out <- data.frame(snp = "rsPal", effect_allele = "A", other_allele = "T", maf = 0.20,
                      beta = 0.02, se = 0.02, stringsAsFactors = FALSE)
h_maf <- harmonize_two_arm_data(maf_exp, maf_out)
check("a palindromic SNP whose only frequency column is 'maf' is dropped as palindromic_ambiguous, not silently resolved 'aligned'",
      "rsPal" %in% h_maf$dropped$snp &&
        h_maf$dropped$harmonization_action[h_maf$dropped$snp == "rsPal"] == "palindromic_ambiguous")
# Same scenario but with a genuine 'eaf' column present on both arms and far
# from 0.5 -- strand resolution should still work normally (the alias
# removal must not disable resolution when real EAF data IS supplied).
eaf_exp <- data.frame(snp = "rsPal2", effect_allele = "A", other_allele = "T", eaf = 0.20,
                      beta_exposure = 0.10, se_exposure = 0.02, stringsAsFactors = FALSE)
eaf_out <- data.frame(snp = "rsPal2", effect_allele = "A", other_allele = "T", eaf = 0.80,
                      beta = 0.02, se = 0.02, stringsAsFactors = FALSE)
h_eaf <- harmonize_two_arm_data(eaf_exp, eaf_out)
check("the same scenario WITH a genuine 'eaf' column still resolves the palindromic strand (not disabled by the maf-alias removal)",
      "rsPal2" %in% h_eaf$instruments$snp)

cat("\n25. mr_forest_plot() draws the forest locally (no 'Subgroup'/'P for interaction' header from the shared subgroup preset)\n")
forest_et_test <- mr_forest_effect_table(inst, ivw, exposure_label = "Test exposure", effect_type = "beta", alpha = 0.05)
fig_forest_test <- tryCatch(mr_forest_plot(forest_et_test, ratio = FALSE, effect_label = "beta (95% CI)", title = "t"),
                            error = function(e) e)
check("mr_forest_plot() exists and builds without error", !inherits(fig_forest_test, "error"),
      if (inherits(fig_forest_test, "error")) conditionMessage(fig_forest_test) else "")
if (!inherits(fig_forest_test, "error")) {
  check("mr_forest_plot() returns a ggplot object", ggplot2::is.ggplot(fig_forest_test))
  check("the forest x-axis label is the caller-supplied effect_label ('beta (95% CI)'), not a fixed 'Subgroup'/'P for interaction' scheme",
        identical(fig_forest_test$labels$x, "beta (95% CI)"))
  check("the forest pooled row is reader-facing 'Overall IVW'", "Overall IVW" %in% levels(fig_forest_test$data$term))
}

cat("\n26. --alpha threads into the forest table's and leave-one-out figure's CI width (previously hard-coded qnorm(0.975))\n")
et_a05 <- mr_forest_effect_table(inst, ivw, exposure_label = "x", effect_type = "beta", alpha = 0.05)
et_a10 <- mr_forest_effect_table(inst, ivw, exposure_label = "x", effect_type = "beta", alpha = 0.10)
w05 <- et_a05$ci_high[1] - et_a05$ci_low[1]; w10 <- et_a10$ci_high[1] - et_a10$ci_low[1]
check("mr_forest_effect_table()'s CI narrows at alpha=0.10 vs alpha=0.05 (was fixed at qnorm(0.975) regardless of alpha)",
      w10 < w05, sprintf("width(alpha=0.05)=%.4f width(alpha=0.10)=%.4f", w05, w10))
loo_a05 <- mr_loo_plot(loo, ivw, alpha = 0.05)
loo_a10 <- mr_loo_plot(loo, ivw, alpha = 0.10)
check("mr_loo_plot() accepts an alpha argument without error", ggplot2::is.ggplot(loo_a05) && ggplot2::is.ggplot(loo_a10))

cat("\n27. Documentation guards: SKILL.md's weak-instrument bias direction, and MR-01..MR-06 rule count\n")
skill_md <- paste(readLines(file.path(here, "..", "SKILL.md"), warn = FALSE), collapse = " ")
skill_md_norm <- gsub("\\s+", " ", skill_md)
check("SKILL.md no longer claims two-sample weak-instrument bias runs toward the confounded observational estimate",
      !grepl("toward the confounded observational estimate more generally", skill_md_norm, fixed = TRUE))
check("SKILL.md cites Burgess, Davies & Thompson 2016 for the two-sample bias-direction claim", grepl("Burgess, Davies & Thompson 2016", skill_md, fixed = TRUE))
check("SKILL.md's output table says MR-01..MR-06 (six rules), not MR-01..MR-05", grepl("MR-01..MR-06", skill_md, fixed = TRUE))
run_mr_src <- paste(readLines(file.path(scripts_dir, "run_mr.R"), warn = FALSE), collapse = "\n")
check("run_mr.R's own console message says MR-01..MR-06, matching qc/*_qc.md's actual header", grepl("MR-01..MR-06", run_mr_src, fixed = TRUE))

cat("\n28. CLI-level: Table 1 and draft embed the reader-facing rendered markdown table (no raw internal column names / capture.output(print()) dump)\n")
if (r1$ok) {
  table1_text <- paste(readLines(file.path(r1$dir, "tables", "run1_mr_results.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Table 1 labels genetic-instrument counts as 'No. of SNPs', not the schema name n_unweighted",
        grepl("No. of SNPs", table1_text, fixed = TRUE) && !grepl("n_unweighted", table1_text, fixed = TRUE))
  check("draft's Table 1/2 appendix does not leak the internal schema column name 'ci_low'", !grepl("ci_low", dt, fixed = TRUE))
  check("draft's Table 1/2 appendix does not leak the internal schema column name 'analysis_id'", !grepl("analysis_id", dt, fixed = TRUE))
  check("draft's Table 1 appendix uses the same reader-facing pipe-table header as tables/*_mr_results.md",
        grepl("| Variable |", dt, fixed = TRUE) && grepl("No. of SNPs", dt, fixed = TRUE) && !grepl("n_unweighted", dt, fixed = TRUE))
}

cat("\n29. CLI-level: a --force run over a triggered MR-01 states the weak-instrument caveat IN the drafted prose (not just qc/*_qc.md)\n")
if (r5$ok) {
  dt5b <- draft_text(r5$dir, "wkf")
  check("--force draft's Results prose states the MR-01 override caveat, naming the mean F and threshold",
        grepl("MR-01 overridden by --force", dt5b, fixed = TRUE) && grepl("mean F", dt5b, fixed = TRUE))
}

cat("\n30. CLI-level: results.json never floors a P value to a literal 0 (HARNESS.md sec 2.0)\n")
extreme_bx <- seq(0.48, 0.52, length.out = 8)
extreme <- data.frame(snp = sprintf("ex%02d", 1:8), effect_allele = "A", other_allele = "G", eaf = 0.3,
                      beta_exposure = extreme_bx, se_exposure = rep(0.001, 8),
                      beta_outcome = 0.5 * extreme_bx, se_outcome = rep(0.0001, 8), stringsAsFactors = FALSE)
extreme_csv <- file.path(tmp, "extreme.csv")
utils::write.csv(extreme, extreme_csv, row.names = FALSE)
r9 <- run("extreme", c("--instruments", shQuote(extreme_csv), "--n-exposure", "500000", "--n-outcome", "500000",
                       "--nboot", "50", "--prefix", "extreme"))
check("extreme-precision run completes", r9$ok, if (!r9$ok) utils::tail(strsplit(r9$log, "\n")[[1]], 8) else "")
if (r9$ok && requireNamespace("jsonlite", quietly = TRUE)) {
  j9 <- jsonlite::fromJSON(file.path(r9$dir, "extreme_results.json"))
  check("results.json's ivw_p is strictly positive (never a literal 0) even when the true P underflows double precision",
        is.na(j9$ivw_p) || j9$ivw_p > 0, sprintf("ivw_p=%s", format(j9$ivw_p, scientific = TRUE)))
  check("results.json carries an explicit underflow sentinel next to the floored P (not silently indistinguishable from a real small P)",
        "ivw_p_underflowed" %in% names(j9))
}

cat("\n31. Figure-audit labels: compact titles, in-panel method legends, and conventional funnel notation\n")
plot_fits <- list("IVW" = ivw, "MR-Egger" = egger, "Weighted median" = med, "Weighted mode" = mode1)
scatter_audit <- mr_scatter_plot(inst, plot_fits, exposure_label = "Test exposure", outcome_label = "Test outcome",
                                 title = "MR scatter: a deliberately long exposure description -> a deliberately long outcome description")
funnel_audit <- mr_funnel_plot(inst, plot_fits,
                               title = "MR funnel: a deliberately long exposure description -> a deliberately long outcome description")
check("scatter axes use reader-facing SNP effect wording",
      identical(scatter_audit$labels$x, "SNP effect on Test exposure") &&
        identical(scatter_audit$labels$y, "SNP effect on Test outcome"))
check("long scatter and funnel titles are wrapped before saving",
      grepl("\n", scatter_audit$labels$title, fixed = TRUE) && grepl("\n", funnel_audit$labels$title, fixed = TRUE))

funnel_x_text <- paste(deparse(funnel_audit$labels$x), collapse = " ")
funnel_y_text <- paste(deparse(funnel_audit$labels$y), collapse = " ")
check("funnel axes use beta_IV and 1/SE_IV mathematical notation, not underscore field names",
      grepl("beta\\[IV\\]", funnel_x_text) && grepl("SE\\[IV\\]", funnel_y_text))
funnel_layers <- funnel_audit$layers
check("funnel includes a dashed beta = 0 null-effect reference line",
      any(vapply(funnel_layers, function(layer) inherits(layer$geom, "GeomVline") &&
                   identical(layer$aes_params$linetype, 2), logical(1))))

# ------------------------------------------------------------------ done -----
cat("\n")
check("no stray Rplots.pdf left in the launch directory", !file.exists("Rplots.pdf"))

if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))
