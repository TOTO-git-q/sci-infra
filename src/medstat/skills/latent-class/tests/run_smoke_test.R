#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_lca.R end to end (cross-sectional LCA,
# cross-sectional LPA, trajectory) and check the invariants that must hold
# regardless of the data. Run from ANY working directory:
#
#   Rscript tests/run_smoke_test.R
#
# All test data is synthesized deterministically (no network, no bundled
# data file). Exits non-zero if any check fails. Follows the same structure
# as assoc-workflow/tests/run_smoke_test.R (subprocess invocation of the
# CLI via system2(), not source()-ing it -- run_lca.R uses commandArgs()/
# quit() and is designed to run as a script).
#
# mclust NOTE (see references/troubleshooting.md): mclust::Mclust() has been
# observed to segfault when invoked from a Git-Bash/MSYS2 Rscript subprocess
# on this platform, but runs fine from a native Windows shell (cmd/
# PowerShell) or from an already-running R session. If this test is being
# driven FROM a Git-Bash tool, invoke it via `powershell -Command "Rscript
# tests/run_smoke_test.R"` (or plain cmd.exe) rather than bash's Rscript
# directly -- this is an environment quirk in how the subprocess is spawned,
# not a bug in this module or in mclust itself.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_lca.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "lc_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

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

check_emitted_pngs_opaque <- function(outdir, run_name) {
  pngs <- list.files(outdir, pattern = "\\.png$", recursive = TRUE, full.names = TRUE)
  if (!length(pngs)) return(invisible(NULL))
  if (!requireNamespace("png", quietly = TRUE)) {
    cat(sprintf("  [note] PNG opacity check skipped for %s: package 'png' is unavailable\n", run_name))
    return(invisible(NULL))
  }
  opaque <- vapply(pngs, function(path) {
    img <- tryCatch(png::readPNG(path), error = function(e) NULL)
    !is.null(img) && length(dim(img)) == 3L &&
      (dim(img)[3] != 4L || all(img[, , 4] >= 1 - .Machine$double.eps))
  }, logical(1))
  check(sprintf("all PNG figures emitted by %s have opaque backgrounds", run_name), all(opaque),
        basename(pngs)[!opaque])
  invisible(NULL)
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------------- data ----
set.seed(20260814)
n <- 300
cls <- sample(1:3, n, replace = TRUE, prob = c(0.5, 0.3, 0.2))
item_probs <- list(c(0.10, 0.50, 0.90), c(0.20, 0.40, 0.85), c(0.15, 0.45, 0.80),
                    c(0.10, 0.50, 0.90), c(0.20, 0.55, 0.90))
dbin <- data.frame(id = seq_len(n))
for (j in seq_along(item_probs)) {
  p <- item_probs[[j]][cls]
  dbin[[paste0("v", j)]] <- rbinom(n, 1, p) + 1L  # poLCA wants positive integers, not 0/1
}
dbin$age <- round(rnorm(n, 50, 10))
dbin$sex <- sample(c("M", "F"), n, replace = TRUE)
dbin$outcome <- rbinom(n, 1, plogis(-1 + 0.8 * (cls == 3) - 0.3 * (cls == 2)))
dbin$wt <- stats::runif(n, 0.5, 3)
dbin$strata <- sample(1:4, n, replace = TRUE)
dbin$psu <- sample(1:2, n, replace = TRUE)
dbin$time_evt <- round(stats::runif(n, 5, 200)) # follow-up time for a Cox outcome test (BLOCKER-3)
csv_bin <- file.path(tmp, "crosssec_binary.csv")
utils::write.csv(dbin, csv_bin, row.names = FALSE)

n2 <- 200
cls2 <- sample(1:3, n2, replace = TRUE, prob = c(0.5, 0.3, 0.2))
mus <- list(c(0, 0, 0), c(2, 1, 1.5), c(4, 3, 2))
Xc <- t(sapply(cls2, function(c) mus[[c]] + stats::rnorm(3, 0, 1)))
dcont <- data.frame(id = seq_len(n2), m1 = Xc[, 1], m2 = Xc[, 2], m3 = Xc[, 3])
csv_cont <- file.path(tmp, "crosssec_continuous.csv")
utils::write.csv(dcont, csv_cont, row.names = FALSE)

n_subj <- 120
cls3 <- sample(1:2, n_subj, replace = TRUE, prob = c(0.6, 0.4))
intercepts <- c(20, 25); slopes <- c(0.2, -0.3)
rows <- list()
for (i in seq_len(n_subj)) {
  nv <- sample(2:5, 1)
  ages <- sort(sample(50:80, nv))
  rows[[i]] <- data.frame(ID = i, age = ages, MMSE = intercepts[cls3[i]] + slopes[cls3[i]] * (ages - 50) + stats::rnorm(nv, 0, 2))
}
dtraj <- do.call(rbind, rows)
csv_traj <- file.path(tmp, "traj.csv")
utils::write.csv(dtraj, csv_traj, row.names = FALSE)

cat(sprintf("Test data: binary n=%d, continuous n=%d, trajectory %d subjects/%d rows\n\n",
            n, n2, n_subj, nrow(dtraj)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  ok <- is.null(status) || status == 0
  if (ok) check_emitted_pngs_opaque(out, name)
  list(ok = ok, log = paste(res, collapse = "\n"), dir = out)
}
read_csv2 <- function(dir, rel) {
  f <- file.path(dir, rel)
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE)
}
draft_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_draft.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
text_file <- function(path) {
  if (!file.exists(path)) return("")
  paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

# --------------------------------------------- 0b. unit checks (no subprocess) ----
# Fast, deterministic checks against lc_core.R/lc_report.R functions directly
# (source()'d into THIS process), for fixes that do not need a full CLI run.
cat("0b. Unit checks against lc_core.R / lc_report.R directly\n")
shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
suppressPackageStartupMessages({
  source(file.path(shared, "survey_design.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(here, "..", "scripts", "lc_core.R"))
  source(file.path(here, "..", "scripts", "lc_qc.R"))
  source(file.path(here, "..", "scripts", "lc_report.R"))
})
forest_labels <- lc_forest_figure_labels(list(word = "odds ratio", abbr = "OR", null = "1.00"))
check("figure forest labels name the odds-ratio estimand and its 95% CI",
      identical(forest_labels$effect_label, "Odds ratio (95% CI)"))
check("figure forest x-axis label explains the dashed OR null line",
      identical(forest_labels$xlab, "Odds ratio (95% CI); dashed line = null (OR = 1.00)"))
register_lc_templates()

# LC-01 upper-bound detection must compare against the largest k TESTED, not
# the largest k among non-disqualified rows (the blocker: an interior BIC
# minimum at k=2 of a 1..7 range, with k>=3 all disqualified, was previously
# reported as "at the tested k upper bound").
tab_interior <- data.frame(
  k = 1:7, BIC = c(15077.0, 14207.5, 14217.2, 14250.8, 14285.6, 14328.2, 14374.7),
  AIC = c(15077, 14207, 14217, 14250, 14285, 14328, 14374),
  aBIC = c(15077, 14207, 14217, 14250, 14285, 14328, 14374),
  disqualified = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE), converged = TRUE)
ic_ub_interior <- detect_ic_at_upper_bound(tab_interior)
check("detect_ic_at_upper_bound: interior BIC minimum (k=2 of 1..7) is NOT flagged as a boundary minimum even when k>=3 rows are disqualified",
      !any(ic_ub_interior, na.rm = TRUE))
tab_boundary <- data.frame(k = 1:4, BIC = c(400, 300, 250, 200), AIC = c(400, 300, 250, 200), aBIC = c(400, 300, 250, 200),
                            disqualified = FALSE, converged = TRUE)
ic_ub_boundary <- detect_ic_at_upper_bound(tab_boundary)
check("detect_ic_at_upper_bound: a genuine boundary minimum (monotone decreasing to k=4 of 1..4) IS still flagged",
      all(ic_ub_boundary))

# 2026-08-14 fix (MAJOR-8): LC-01 must report an auto-expansion honestly
# ("Remediated: ...") rather than a plain "Not triggered" that contradicts
# the ic_elbow.png figure a real run would have written and the k_range
# that was silently widened. tab_interior/ic_ub_interior (above) represent
# the POST-expansion state (interior minimum, nothing flagged); pairing
# that with ic_expansion_attempted=TRUE is exactly the "expansion resolved
# the boundary problem" case this fix targets.
ctx_lc01 <- list(model_selection_table = tab_interior, ic_at_upper_bound = ic_ub_interior,
                  k_selected = 2, k_rationale = "x", mode = "cross_sectional", k1_present = TRUE,
                  ic_expansion_attempted = TRUE, k_range_requested = "1:7", k_range_tested = "1:9")
checks_lc01 <- run_qc(ctx_lc01)
lc01_row <- checks_lc01[checks_lc01$id == "LC-01", ]
check("MAJOR-8: LC-01 reports 'Remediated:' (not a bare not-triggered) when expansion was attempted and resolved the boundary",
      grepl("^Remediated:", lc01_row$message) && grepl("1:7", lc01_row$message, fixed = TRUE) && grepl("1:9", lc01_row$message, fixed = TRUE))
qc_md_lc01 <- render_qc_md(checks_lc01, force = FALSE)
check("MAJOR-8: render_qc_md() marks the remediated LC-01 row distinctly ('remediated'), not a plain [pass]",
      any(grepl("^- \\[remediated\\].*LC-01", qc_md_lc01, perl = TRUE)))
# And the "never happened" case must still be a genuine, undisturbed pass.
ctx_lc01_clean <- ctx_lc01; ctx_lc01_clean$ic_expansion_attempted <- FALSE
lc01_row_clean <- run_qc(ctx_lc01_clean)
lc01_row_clean <- lc01_row_clean[lc01_row_clean$id == "LC-01", ]
check("MAJOR-8: LC-01 still reports a plain 'Not triggered' when no expansion was ever attempted",
      !lc01_row_clean$triggered && startsWith(lc01_row_clean$message, "Not triggered"))

# 2026-08-14 fix (MAJOR-3): LC-06/LC-08/LC-09's non-triggered message must
# be labelled "Satisfied by construction" (distinct from a genuine [pass])
# because each condition cannot currently arise from this engine's own
# drafted output -- verified directly against run_qc()'s messages here
# rather than only via an end-to-end run (see sections 18+ below for the
# end-to-end confirmation).
ctx_sbc <- list(draft_text = character(0), survey_declared = TRUE, weights_statement_present = TRUE,
                 table1_block_a = data.frame(p_value = NA_real_), mode = "cross_sectional")
checks_sbc <- run_qc(ctx_sbc)
for (rule_id in c("LC-06", "LC-08", "LC-09")) {
  msg_sbc <- checks_sbc$message[checks_sbc$id == rule_id]
  check(sprintf("MAJOR-3: %s's non-triggered message starts with 'Satisfied by construction'", rule_id),
        startsWith(msg_sbc, "Satisfied by construction"))
}
qc_md_sbc <- render_qc_md(checks_sbc, force = FALSE)
check("MAJOR-3: render_qc_md() marks LC-09 '[satisfied by construction]', not '[pass]'",
      any(grepl("^- \\[satisfied by construction\\].*LC-09", qc_md_sbc, perl = TRUE)))

# weighted_class_prevalence() must not crash on a design with a lonely PSU
# (a stratum with only one PSU), the module's own documented default
# (ms_lonely_psu_default = "adjust") must be honoured internally.
set.seed(1)
d_lonely <- data.frame(y = rbinom(20, 1, 0.4), wt = stats::runif(20, 0.5, 2),
                        strata = c(1, 1, rep(2, 18)), psu = c(1, 1, sample(1:5, 18, replace = TRUE)))
des_lonely <- build_design(d_lonely, weights = "wt", svy_strata = "strata", svy_psu = "psu", svy_nest = TRUE)
des_lonely$variables$.lc_class <- sample(1:2, 20, replace = TRUE)
opt_before <- getOption("survey.lonely.psu")
wp <- tryCatch(weighted_class_prevalence(des_lonely), error = function(e) e)
check("weighted_class_prevalence() does not error on a lonely-PSU design", !inherits(wp, "error"), if (inherits(wp, "error")) conditionMessage(wp) else "")
check("survey.lonely.psu option is restored to its prior value after weighted_class_prevalence() returns",
      identical(getOption("survey.lonely.psu"), opt_before))

# build_class_outcome_rows(): four arms (modal / pseudo-class draws /
# posterior-probability-weighted / survey-weighted), and `primary` set on
# whichever arm matches step_method -- not hardcoded to pseudo-class draws.
mk_est <- function(est) data.frame(term = "Class 2 vs Class 1 (reference)", estimate = est, se = 0.2, stringsAsFactors = FALSE)
et_u <- build_class_outcome_rows(new_effect_table(), analysis_id = "model3", effect_type = "OR", ratio = TRUE,
                                  modal_est = mk_est(0.5), pcd_est = mk_est(0.6),
                                  posterior_weighted_est = mk_est(0.55), weighted_est = mk_est(0.52),
                                  reference_class_label = "Class 1", n_unweighted = 100L, class_pct = NULL, class_n = NULL,
                                  step_method = "three_step_modal", design_df = 12)
check("build_class_outcome_rows produces all 4 arms when all 4 are supplied", nrow(et_u) == 4)
check("build_class_outcome_rows sets weighted=TRUE and design_df on the Survey-weighted arm only",
      isTRUE(et_u$weighted[grepl("panel=Survey-weighted", et_u$notes)]) &&
        !any(et_u$weighted[!grepl("panel=Survey-weighted", et_u$notes)]) &&
        isTRUE(et_u$design_df[grepl("panel=Survey-weighted", et_u$notes)] == 12))
check("build_class_outcome_rows: --step three_step_modal flags Modal assignment (not pseudo-class draws) as primary",
      grepl("panel=Modal assignment; primary=TRUE", et_u$notes[grepl("panel=Modal assignment", et_u$notes)]) &&
        grepl("primary=FALSE", et_u$notes[grepl("panel=Pseudo-class draws", et_u$notes)]))
et_pcd <- build_class_outcome_rows(new_effect_table(), analysis_id = "model3", effect_type = "OR", ratio = TRUE,
                                    modal_est = mk_est(0.5), pcd_est = mk_est(0.6), posterior_weighted_est = NULL, weighted_est = NULL,
                                    reference_class_label = "Class 1", n_unweighted = 100L, class_pct = NULL, class_n = NULL,
                                    step_method = "three_step_pcd", design_df = NA_real_)
check("build_class_outcome_rows: --step three_step_pcd flags Pseudo-class draws as primary",
      grepl("panel=Pseudo-class draws; primary=TRUE", et_pcd$notes[grepl("panel=Pseudo-class draws", et_pcd$notes)]))

# E7 (verified defect): the class->outcome interval used 1.96 / pnorm for every arm
# and ignored --alpha. Survey-weighted arm must use the design df (qt / pt); all
# other arms qnorm / pnorm at the requested alpha; ci_level recorded.
sv_u <- et_u[grepl("panel=Survey-weighted", et_u$notes), ]
mo_u <- et_u[grepl("panel=Modal assignment", et_u$notes), ]
check("E7: survey-weighted CI half-width / SE equals qt(.975, design_df=12), not 1.96",
      abs((log(sv_u$ci_high) - log(sv_u$ci_low)) / 2 / 0.2 - stats::qt(0.975, 12)) < 1e-9)
check("E7: survey-weighted P value uses pt(-|z|, design_df)",
      abs(sv_u$p_value - 2 * stats::pt(-abs(0.52 / 0.2), 12)) < 1e-12)
check("E7: non-survey arm keeps the normal quantile (half-width / SE = qnorm(.975))",
      abs((log(mo_u$ci_high) - log(mo_u$ci_low)) / 2 / 0.2 - stats::qnorm(0.975)) < 1e-9)
et_a10 <- build_class_outcome_rows(new_effect_table(), analysis_id = "model3", effect_type = "OR", ratio = TRUE,
                                    modal_est = mk_est(0.5), pcd_est = mk_est(0.6),
                                    posterior_weighted_est = mk_est(0.55), weighted_est = mk_est(0.52),
                                    reference_class_label = "Class 1", n_unweighted = 100L, class_pct = NULL, class_n = NULL,
                                    step_method = "three_step_pcd", design_df = 12, alpha = 0.10)
sv_a <- et_a10[grepl("panel=Survey-weighted", et_a10$notes), ]
mo_a <- et_a10[grepl("panel=Modal assignment", et_a10$notes), ]
check("E7: --alpha 0.10 is honoured (survey arm half-width / SE = qt(.95, 12); other arm = qnorm(.95)) and ci_level = 0.90 is recorded",
      abs((log(sv_a$ci_high) - log(sv_a$ci_low)) / 2 / 0.2 - stats::qt(0.95, 12)) < 1e-9 &&
        abs((log(mo_a$ci_high) - log(mo_a$ci_low)) / 2 / 0.2 - stats::qnorm(0.95)) < 1e-9 &&
        all(abs(et_a10$ci_level - 0.90) < 1e-12))
fl10 <- lc_forest_figure_labels(list(word = "odds ratio", abbr = "OR", null = "1.00"), alpha = 0.10)
check("E7: forest figure labels carry the requested CI level (90%)", identical(fl10$effect_label, "Odds ratio (90% CI)"))

# E6 (verified defect): poLCA signals non-convergence by numiter == maxiter (eflag stays
# FALSE), so `converged = !isTRUE(fit$eflag)` reported every capped fit as converged.
set.seed(60606)
e6_n <- 200; e6_cls <- sample(1:2, e6_n, replace = TRUE)
e6_d <- data.frame(v1 = rbinom(e6_n, 1, c(0.2, 0.8)[e6_cls]) + 1L, v2 = rbinom(e6_n, 1, c(0.3, 0.7)[e6_cls]) + 1L,
                   v3 = rbinom(e6_n, 1, c(0.1, 0.9)[e6_cls]) + 1L, v4 = rbinom(e6_n, 1, c(0.25, 0.75)[e6_cls]) + 1L)
e6_ind <- paste0("v", 1:4)
e6_cap_w <- character(0)
e6_cap <- withCallingHandlers(fit_poLCA_k(e6_d, e6_ind, 2, nrep = 2, maxiter = 3),
                              warning = function(w) { e6_cap_w <<- c(e6_cap_w, conditionMessage(w)); invokeRestart("muffleWarning") })
check("E6: a poLCA fit that exhausted maxiter (numiter == maxiter == 3) is NOT converged", isFALSE(e6_cap$converged) && isTRUE(e6_cap$hit_maxiter) && e6_cap$numiter >= e6_cap$maxiter)
check("E6: the non-converged fit raises an MS_ENGINE_NONCONVERGENCE warning (recorded in the conditions file)", any(grepl("MS_ENGINE_NONCONVERGENCE", e6_cap_w, fixed = TRUE)))
e6_ok <- suppressWarnings(fit_poLCA_k(e6_d, e6_ind, 2, nrep = 2, maxiter = 5000))
check("E6: the same model with an adequate maxiter is converged", isTRUE(e6_ok$converged) && e6_ok$numiter < 5000)
e6_tab <- build_model_selection_table(list(suppressWarnings(fit_poLCA_k(e6_d, e6_ind, 1, nrep = 1, warn_nonconv = FALSE)), e6_cap))
check("E6: the model-selection table marks the capped fit converged = FALSE, disqualified, with a maxiter note",
      identical(e6_tab$converged, c(TRUE, FALSE)) && isTRUE(e6_tab$disqualified[2]) && grepl("maxiter", e6_tab$notes[2], fixed = TRUE))
e6_blrt <- suppressWarnings(blrt_poLCA(e6_d, e6_ind, suppressWarnings(fit_poLCA_k(e6_d, e6_ind, 1, nrep = 1)), e6_ok,
                                       nrep = 1, maxiter = 2, nboot = 4))
check("E6: BLRT replicates that did not converge are counted and reported (n_nonconverged = 4, none valid, no p-value invented)",
      e6_blrt$n_nonconverged == 4 && e6_blrt$nboot_valid == 0 && is.na(e6_blrt$p) && grepl("not computed", e6_blrt$p_display, fixed = TRUE))

# posterior_weighted_rows(): stacks k times with the right case weights.
pw_post <- matrix(c(0.7, 0.3, 0.2, 0.8), nrow = 2, byrow = TRUE)
pw_rows <- posterior_weighted_rows(data.frame(x = 1:2), pw_post, class_f_levels = c(1, 2))
check("posterior_weighted_rows() stacks the data k=2 times (one row per class per subject)", nrow(pw_rows) == 4)
check("posterior_weighted_rows() case weight .pw matches the posterior matrix entries",
      isTRUE(all.equal(sort(pw_rows$.pw), sort(as.vector(pw_post)))))

# lc.appa.report template: conditional "(all >= 0.70)" vs the fallback
# phrasing, and the OCC caveat slot -- must not unconditionally assert
# adequacy that contradicts the numbers in the same sentence.
appa_ok_txt <- fill("lc.appa.report", list(appa_min = 0.75, appa_max = 0.9, occ_min = 6, occ_max = 10, appa_note = "all >= 0.70", occ_note = ""))
check("lc.appa.report renders '(all >= 0.70)' when appa_note says so", grepl("all >= 0.70", appa_ok_txt, fixed = TRUE))
appa_bad_txt <- fill("lc.appa.report", list(appa_min = 0.6, appa_max = 0.9, occ_min = 3, occ_max = 10,
                                             appa_note = "the lowest class fell below the 0.70 adequacy threshold (LC-02)",
                                             occ_note = " Class(es) 2 had an OCC below 5.0."))
check("lc.appa.report does NOT render '(all >= 0.70)' when a class is below the floor", !grepl("all >= 0.70", appa_bad_txt, fixed = TRUE))
check("lc.appa.report renders the OCC-below-5.0 caveat when supplied", grepl("OCC below 5.0", appa_bad_txt, fixed = TRUE))

# 2026-08-14 fix (BLOCKER-1): effect_table_for_forest() must subset to
# exactly the requested tier's rows -- the pre-fix defect was building the
# multi-method forest figure from EVERY fitted model tier's rows for the
# same term, so the figure could silently show a DIFFERENT tier's (e.g.
# crude, model1) numbers than the drafted Results/table footnote (model3).
et_multi <- rbind(
  build_class_outcome_rows(new_effect_table(), analysis_id = "model1", effect_type = "OR", ratio = TRUE,
                            modal_est = mk_est(0.3), pcd_est = mk_est(0.35), posterior_weighted_est = NULL, weighted_est = NULL,
                            reference_class_label = "Class 1", n_unweighted = 100L, class_pct = NULL, class_n = NULL,
                            step_method = "three_step_pcd", design_df = NA_real_),
  build_class_outcome_rows(new_effect_table(), analysis_id = "model3", effect_type = "OR", ratio = TRUE,
                            modal_est = mk_est(0.5), pcd_est = mk_est(0.6), posterior_weighted_est = NULL, weighted_est = NULL,
                            reference_class_label = "Class 1", n_unweighted = 100L, class_pct = NULL, class_n = NULL,
                            step_method = "three_step_pcd", design_df = NA_real_))
et_fp_model3 <- effect_table_for_forest(et_multi, "model3")
check("BLOCKER-1: effect_table_for_forest() keeps only the requested tier's rows",
      nrow(et_fp_model3) > 0 && all(et_fp_model3$analysis_id == "model3"))
check("BLOCKER-1: effect_table_for_forest() does not leak the OTHER tier's estimate for the same term/panel",
      isTRUE(all.equal(et_fp_model3$estimate[et_fp_model3$panel == "Pseudo-class draws"], exp(0.6))))
check("BLOCKER-1: effect_table_for_forest() attaches a usable panel column",
      "panel" %in% names(et_fp_model3) && all(nzchar(et_fp_model3$panel)))

# 2026-08-14 fix (BLOCKER-2, prerequisite): apply_class_relabel() must
# permute $probs (poLCA's class-conditional response-probability list) the
# same way it permutes posterior's columns -- previously $probs was left
# untouched, so a class-conditional-probability figure computed AFTER
# relabeling (MAJOR-9) would silently attach the wrong class's
# probabilities to the new class number.
fit_relabel_test <- list(posterior = matrix(c(0.9, 0.05, 0.05, 0.05, 0.9, 0.05, 0.05, 0.05, 0.9), ncol = 3, byrow = TRUE),
                          predclass = c(1L, 2L, 3L),
                          probs = list(matrix(c(0.1, 0.9, 0.5, 0.5, 0.9, 0.1), nrow = 3, byrow = TRUE)))
perm_relabel_test <- c(3, 1, 2) # new class 1 = old class 3, new class 2 = old class 1, new class 3 = old class 2
relab_test <- apply_class_relabel(fit_relabel_test, perm_relabel_test)
check("BLOCKER-2 prerequisite: apply_class_relabel() permutes $probs rows the same way posterior's columns are permuted",
      isTRUE(all.equal(relab_test$probs[[1]], fit_relabel_test$probs[[1]][perm_relabel_test, , drop = FALSE])))
check("BLOCKER-2 prerequisite: apply_class_relabel() still permutes $posterior columns as before",
      isTRUE(all.equal(relab_test$posterior, fit_relabel_test$posterior[, perm_relabel_test, drop = FALSE])))

cat("\n")

# ------------------------------------------- 1. cross-sectional LCA (poLCA) ----
cat("1. Cross-sectional LCA (poLCA), typology-only run\n")
r1 <- run("lca", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                   "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                   "--k-range", "1:4", "--k-selected", "2", "--k-rationale", shQuote("smoke test"),
                   "--missing", "complete_case", "--nrep", "5", "--prefix", "lca"))
check("run exits 0", r1$ok, utils::tail(strsplit(r1$log, "\n")[[1]], 5))

if (r1$ok) {
  ms <- read_csv2(r1$dir, file.path("tables", "lca_model_selection.csv"))
  check("model_selection.csv exists and has rows", is.data.frame(ms) && nrow(ms) > 0)
  if (is.data.frame(ms)) {
    check("k=1 baseline is present (MUST-1)", 1 %in% ms$k)
    check("n_analytic is constant across every fitted k (MUST-3, LC-11)",
          length(unique(ms$n_analytic[ms$converged])) <= 1)
    check("BIC is textbook sign (positive here, all values > 0)", all(ms$BIC[ms$converged] > 0, na.rm = TRUE))
    ok_row <- ms[ms$converged & !is.na(ms$BIC), , drop = FALSE][1, ]
    if (nrow(ok_row) == 1) {
      recomputed_bic <- -2 * ok_row$loglik + ok_row$npar * log(ok_row$n_analytic)
      check("BIC matches -2*loglik + npar*log(n) exactly (textbook formula, sec 6.2)",
            isTRUE(all.equal(ok_row$BIC, recomputed_bic)))
      recomputed_abic <- -2 * ok_row$loglik + ok_row$npar * log((ok_row$n_analytic + 2) / 24)
      check("aBIC matches -2*loglik + npar*log((n+2)/24) exactly (sec 2.4)",
            isTRUE(all.equal(ok_row$aBIC, recomputed_abic)))
    }
    ent_vals <- ms$entropy[!is.na(ms$entropy)]
    check("every non-NA entropy value is in [0,1]", length(ent_vals) == 0 || all(ent_vals >= 0 & ent_vals <= 1))
    check("k=1 row has NA entropy (undefined for a single class)", is.na(ms$entropy[ms$k == 1][1]))
    check("disqualified rows are KEPT (not dropped), notes explain why (MUST-14)",
          !any(ms$disqualified & !nzchar(ms$notes)))
  }
  ca <- read_csv2(r1$dir, file.path("tables", "lca_class_adequacy.csv"))
  check("class_adequacy.csv has the three prevalence columns (sec 3.2/8.3)",
        is.data.frame(ca) && all(c("pct_modal_unweighted", "pct_model_unweighted", "pct_modal_weighted") %in% names(ca)))
  qc <- read_csv2(r1$dir, file.path("qc", "lca_qc.csv"))
  check("QC report has exactly 13 rules (LC-01..LC-13)", is.data.frame(qc) && nrow(qc) == 13)
}

# ---------------------------------------------- 2. disqualified k blocking ----
cat("2. LC-02 blocks the draft when k_selected is disqualified; --force overrides\n")
r2 <- run("lca_disq", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                        "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                        "--k-range", "1:4", "--k-selected", "4", "--k-rationale", shQuote("force test"),
                        "--missing", "complete_case", "--nrep", "5", "--prefix", "d"))
if (r2$ok) {
  dt2 <- draft_text(r2$dir, "d")
  check("draft is WITHHELD for a disqualified k_selected without --force",
        grepl("DRAFT WITHHELD", dt2, fixed = TRUE))
}
r2f <- run("lca_disq_force", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                               "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                               "--k-range", "1:4", "--k-selected", "4", "--k-rationale", shQuote("force test"),
                               "--missing", "complete_case", "--nrep", "5", "--force", "--prefix", "d"))
if (r2f$ok) {
  dt2f <- draft_text(r2f$dir, "d")
  check("--force produces the draft anyway (override recorded via qc/*_qc.md, not silent)",
        grepl("## Methods", dt2f, fixed = TRUE) && !grepl("DRAFT WITHHELD", dt2f, fixed = TRUE))
}

# ----------------------------------------- 3. reader-facing labels (F-4-like) ----
cat("3. --var-labels: raw column name does not leak into by-class Table 1\n")
r3 <- run("lca_labels", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                          "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                          "--k-range", "1:4", "--k-selected", "2", "--k-rationale", shQuote("labels test"),
                          "--missing", "complete_case", "--nrep", "5",
                          "--var-labels", shQuote("age=Age (years)"), "--prefix", "l"))
if (r3$ok) {
  t1md <- file.path(r3$dir, "tables", "l_table1_by_class.md")
  if (file.exists(t1md)) {
    t1txt <- paste(readLines(t1md, warn = FALSE), collapse = " ")
    check("labelled variable shows its display label in table1_by_class.md",
          grepl("Age (years)", t1txt, fixed = TRUE))
    check("labelled variable's raw column name is not left bare next to it",
          !grepl("| age |", t1txt, fixed = TRUE))
  } else check("l_table1_by_class.md was produced", FALSE)
}

# ------------------------------------------- 4. cross-sectional LPA (mclust) ----
cat("4. Cross-sectional LPA (mclust), covariance-structure scan\n")
r4 <- run("lpa", c("--mode", "cross_sectional", "--data", shQuote(csv_cont),
                   "--indicators", "m1,m2,m3", "--indicator-scale", "continuous", "--standardize", "zscore",
                   "--k-range", "1:4", "--k-selected", "3", "--k-rationale", shQuote("lpa smoke test"),
                   "--missing", "complete_case", "--structure-scan", "default", "--prefix", "lpa"))
check("run exits 0", r4$ok, utils::tail(strsplit(r4$log, "\n")[[1]], 5))
if (r4$ok) {
  msg <- read_csv2(r4$dir, file.path("tables", "lpa_model_selection_grid.csv"))
  check("model_selection_grid.csv exists (LPA structure scan, MUST-6)", is.data.frame(msg) && nrow(msg) > 0)
  ms4 <- read_csv2(r4$dir, file.path("tables", "lpa_model_selection.csv"))
  check("BIC is textbook sign for mclust too (mclust's own $bic is the OPPOSITE sign, sec 6.2)",
        is.data.frame(ms4) && all(ms4$BIC[ms4$converged] > 0, na.rm = TRUE))
  check("'structure' column is present in the main table (LPA)", is.data.frame(ms4) && "structure" %in% names(ms4))
}

# --------------------------------------------------------- 5. trajectory ----
cat("5. Trajectory mode (lcmm::hlme), small gridsearch for speed\n")
r5 <- run("traj", c("--mode", "trajectory", "--data", shQuote(csv_traj),
                    "--response", "MMSE", "--time", "age", "--subject", "ID",
                    "--random-effects", "none", "--k-range", "1:3", "--k-selected", "2",
                    "--k-rationale", shQuote("traj smoke test"),
                    "--gridsearch-rep", "3", "--gridsearch-maxiter", "5", "--extra-starts", "1",
                    "--var-labels", shQuote("age=Age (years);MMSE=MMSE score"), "--prefix", "traj"))
check("run exits 0", r5$ok, utils::tail(strsplit(r5$log, "\n")[[1]], 5))
if (r5$ok) {
  lm <- read_csv2(r5$dir, file.path("qc", "traj_local_maxima.csv"))
  check("local_maxima.csv is produced (MUST-4)", is.data.frame(lm) && nrow(lm) > 0)
  ms5 <- read_csv2(r5$dir, file.path("tables", "traj_model_selection.csv"))
  check("trajectory model_selection.csv has k=1 present", is.data.frame(ms5) && 1 %in% ms5$k)
  check("trajectory BIC is textbook sign (positive)", is.data.frame(ms5) && all(ms5$BIC[ms5$converged] > 0, na.rm = TRUE))
  dt5 <- draft_text(r5$dir, "traj")
  check("Methods draft gives the full-name+abbreviation+random-effects three-piece statement (sec 1.2, LC-12)",
        grepl("LCGA; a group-based trajectory model with no within-class random effects", dt5, fixed = TRUE))
  check("Methods draft routes --var-labels through for the response/time variables (B-7)",
        grepl("MMSE score", dt5, fixed = TRUE) && grepl("Age (years)", dt5, fixed = TRUE))
  check("trajectories_with_pi.png is produced and non-empty (M-1: lcmm::predictY-based figure)",
        file.exists(file.path(r5$dir, "figures", "traj_trajectories_with_pi.png")) &&
          file.info(file.path(r5$dir, "figures", "traj_trajectories_with_pi.png"))$size > 0)
  check("figures also get a .pdf companion (module-wide deliverable set)",
        file.exists(file.path(r5$dir, "figures", "traj_trajectories_with_pi.pdf")))
  check("qc/engine_crosscheck.md is always written, and discloses no second engine was run",
        grepl("Not run", text_file(file.path(r5$dir, "qc", "traj_engine_crosscheck.md")), fixed = TRUE))
  check("provenance/spec_used.yaml is written for trajectory mode",
        file.exists(file.path(r5$dir, "provenance", "traj_spec_used.yaml")))
}

# ------------------------------------- 6. trajectory + --outcome is refused ----
cat("6. Trajectory mode refuses --outcome instead of silently dropping it (blocker B-8)\n")
r6 <- run("traj_outcome", c("--mode", "trajectory", "--data", shQuote(csv_traj),
                            "--response", "MMSE", "--time", "age", "--subject", "ID",
                            "--random-effects", "none", "--k-range", "1:2", "--k-selected", "1",
                            "--k-rationale", shQuote("refused before any fitting"),
                            "--outcome", "MMSE", "--outcome-type", "linear", "--prefix", "trajout"))
check("--mode trajectory --outcome exits non-zero", !r6$ok)
check("--mode trajectory --outcome fails with MS_UNSUPPORTED_MODEL, not a silent drop", grepl("MS_UNSUPPORTED_MODEL", r6$log, fixed = TRUE))

# --------------------------------------------- 7. --engine auto resolution ----
cat("7. --engine auto resolves by indicator scale instead of always fitting mclust (blocker B-1)\n")
r7 <- run("lca_auto", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                        "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                        "--k-range", "1:3", "--k-selected", "2", "--k-rationale", shQuote("engine auto test"),
                        "--missing", "complete_case", "--nrep", "5", "--engine", "auto", "--prefix", "auto"))
check("run exits 0 with an explicit --engine auto on binary indicators", r7$ok, utils::tail(strsplit(r7$log, "\n")[[1]], 5))
if (r7$ok) {
  ms7 <- read_csv2(r7$dir, file.path("tables", "auto_model_selection.csv"))
  check("--engine auto on binary indicators took the poLCA path (no 'structure' column, which only mclust/LPA produces)",
        is.data.frame(ms7) && !"structure" %in% names(ms7))
  dt7 <- draft_text(r7$dir, "auto")
  check("--engine auto on binary indicators drafts LCA, not LPA", grepl("(LCA)", dt7, fixed = TRUE) && !grepl("(LPA)", dt7, fixed = TRUE))
}
check("--engine bogus is rejected with MS_INVALID_PARAMETER, not silently mapped to a fitting engine",
      { rbad <- run("lca_bad_engine", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                                        "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                                        "--k-range", "1:2", "--k-selected", "1", "--k-rationale", shQuote("x"),
                                        "--missing", "complete_case", "--engine", "bogus", "--prefix", "bad"));
        !rbad$ok && grepl("MS_INVALID_PARAMETER", rbad$log, fixed = TRUE) })

# ---------------------------------------- 8. k_selected=1 does not crash ----
cat("8. --k-selected 1 (the 'no class structure' conclusion) completes instead of crashing (blocker B-2)\n")
r8 <- run("lca_k1", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                      "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                      "--k-range", "1:3", "--k-selected", "1", "--k-rationale", shQuote("k=1 baseline chosen deliberately"),
                      "--missing", "complete_case", "--nrep", "5", "--prefix", "k1"))
check("--k-selected 1 exits 0 (does not crash on NA entropy)", r8$ok, utils::tail(strsplit(r8$log, "\n")[[1]], 5))
if (r8$ok) {
  check("--k-selected 1 still produces a draft", file.exists(file.path(r8$dir, "draft", "k1_draft.md")))
  check("--k-selected 1 still produces the QC report", file.exists(file.path(r8$dir, "qc", "k1_qc.md")))
}

# ---------------------------- 9. lonely-PSU survey design does not crash ----
cat("9. Complex survey design with a lonely PSU does not crash the outcome step (blocker B-3)\n")
set.seed(20260814)
dlonely <- dbin
dlonely$strata <- c(1L, 1L, sample(2:4, n - 2, replace = TRUE)) # stratum 1 below has exactly one PSU
dlonely$psu <- c(1L, 1L, sample(1:2, n - 2, replace = TRUE))
csv_lonely <- file.path(tmp, "crosssec_lonely_psu.csv")
utils::write.csv(dlonely, csv_lonely, row.names = FALSE)
r9 <- run("lca_lonely", c("--mode", "cross_sectional", "--data", shQuote(csv_lonely),
                          "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                          "--k-range", "1:3", "--k-selected", "2", "--k-rationale", shQuote("lonely psu test"),
                          "--missing", "complete_case", "--nrep", "5",
                          "--outcome", "outcome", "--outcome-type", "logistic", "--model3", "age,sex",
                          "--weights", "wt", "--svy-strata", "strata", "--svy-psu", "psu", "--prefix", "lonely"))
check("a lonely-PSU stratum does not crash the weighted-prevalence / survey-weighted outcome step",
      r9$ok, utils::tail(strsplit(r9$log, "\n")[[1]], 8))

# ------------------- 10. outcome step: 4 arms, model tiers, numbers in Results ----
cat("10. Outcome step: posterior-probability-weighted arm, model1/2/3 tiers, numbers in Results (blocker B-6, majors M-2/M-3/M-11/M-12/M-13)\n")
r10 <- run("lca_outcome", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                            "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                            "--k-range", "1:3", "--k-selected", "2", "--k-rationale", shQuote("outcome test"),
                            "--missing", "complete_case", "--nrep", "5",
                            "--outcome", "outcome", "--outcome-type", "logistic",
                            # "--model1", "" (two separate argv tokens, the SECOND one an
                            # empty string) is silently DROPPED before it ever reaches R's
                            # commandArgs() on this platform (verified directly: Rscript
                            # invoked with a genuinely empty-string arg receives one FEWER
                            # commandArgs() element than tokens passed) -- parse_args() then
                            # sees "--model2" immediately after "--model1" and treats
                            # --model1 as a bare flag (value "TRUE"), not an intentional
                            # empty covariate list. "--model1=" (a single token, the `=`
                            # branch of parse_args()) reaches commandArgs() intact and
                            # parses to an empty string as intended -- always prefer this
                            # form for an intentionally-empty flag value in this test suite.
                            "--model1=", "--model2", "age", "--model3", "age,sex",
                            "--weights", "wt", "--svy-strata", "strata", "--svy-psu", "psu",
                            "--var-labels", shQuote("outcome=Any adverse event;age=Age (years);sex=Sex;wt=Survey weight;strata=Sampling strata;psu=Primary sampling unit"), "--prefix", "oc"))
check("run exits 0", r10$ok, utils::tail(strsplit(r10$log, "\n")[[1]], 8))
if (r10$ok) {
  eo <- read_csv2(r10$dir, file.path("tables", "oc_class_outcome.csv"))
  check("class_outcome.csv is produced", is.data.frame(eo) && nrow(eo) > 0)
  if (is.data.frame(eo)) {
    check("class_outcome.csv has a true Posterior-probability-weighted arm (blocker B-6, MUST-9 -- distinct from Survey-weighted)",
          any(grepl("panel=Posterior-probability-weighted", eo$notes)))
    check("class_outcome.csv has a SEPARATE Survey-weighted arm (weighted=TRUE, design_df set) when a survey design was declared",
          any(grepl("panel=Survey-weighted", eo$notes) & !is.na(eo$weighted) & eo$weighted & !is.na(eo$design_df)))
    check("model1/model2/model3 all fit and are tagged by analysis_id (major M-2: --model1/--model2 were parsed but never used before)",
          all(c("model1", "model2", "model3") %in% eo$analysis_id))
    check("exactly one arm per (analysis_id, term) is flagged primary=TRUE",
          all(vapply(split(eo, eo$analysis_id), function(sub) sum(grepl("primary=TRUE", sub$notes)) == length(unique(sub$term)), logical(1))))
    # 2026-08-14 fix (BLOCKER-4): a complex survey design was declared in
    # this run, so the design-appropriate primary arm is Survey-weighted,
    # NOT the unweighted --step default (previously this ran was flagging
    # Pseudo-class draws as primary while the Methods paragraph claimed
    # every association was survey-weighted -- a self-contradiction).
    check("BLOCKER-4: when a survey design is declared, the Survey-weighted arm (not the unweighted --step default) is flagged primary",
          any(grepl("panel=Survey-weighted; primary=TRUE", eo$notes)) &&
            !any(grepl("panel=Pseudo-class draws; primary=TRUE", eo$notes)))
    # 2026-08-14 fix (MAJOR-2): each model tier's adjustment set is
    # disclosed somewhere reader-facing -- checked properly against the
    # rendered .md footnote below; here just confirm model_spec_hash being
    # NA does not stand in for this disclosure (documented limitation, not
    # newly introduced).
  }
  dt10 <- draft_text(r10$dir, "oc")
  check("Results draft contains an actual effect estimate (number + CI + labelled P value) for the class-outcome contrast, not just class sizes (major M-11)",
        grepl("Compared with", dt10, fixed = TRUE) && grepl("[", dt10, fixed = TRUE) && grepl("-", dt10, fixed = TRUE) &&
          grepl("P [=<]", dt10, perl = TRUE))
  check("the Methods sentence built from a lowercase mode phrase is still capitalized at sentence start",
        grepl("Latent class analysis (LCA) models were estimated", dt10, fixed = TRUE))
  check("--var-labels applies to the outcome name in the drafted prose (blocker B-7)", grepl("Any adverse event", dt10, fixed = TRUE))
  # 2026-08-14 fix (BLOCKER-4, cont.): the Methods paragraph must name the
  # arm it actually describes as primary (survey-weighted), and must not
  # claim the OTHER arms are also survey-weighted.
  check("BLOCKER-4: Methods states the primary estimate is survey-weighted, and the other arms are unweighted comparisons",
        grepl("The primary class-to-outcome estimate", dt10, fixed = TRUE) &&
          grepl("unweighted modal-assignment, pseudo-class-draws, and posterior-probability-weighted estimates are reported alongside for comparison, not in place of the survey-weighted estimate", dt10, fixed = TRUE))
  # 2026-08-14 fix (MAJOR-1/BLOCKER-1): the drafted contrast line must name
  # the SAME tier (Model 3, the most-adjusted tier fit this run) and the
  # SAME panel (Survey-weighted, per BLOCKER-4) that tables/*_class_outcome
  # actually flags primary -- never a hardcoded "(Model 3, ...)" string
  # that silently drifts from what was actually computed.
  check("MAJOR-1/BLOCKER-1: the drafted contrast line names Model 3 and Survey-weighted together",
        grepl("(Model 3, Survey-weighted)", dt10, fixed = TRUE))
  t1csv <- read_csv2(r10$dir, file.path("tables", "oc_table1_by_class.csv"))
  check("by-class Table 1 excludes the declared survey design variables and the outcome (major M-12)",
        is.data.frame(t1csv) && !any(t1csv$variable %in% c("wt", "strata", "psu", "outcome")))
  ffile <- file.path(r10$dir, "figures", "oc_class_outcome_forest.png")
  check("class_outcome_forest.png is produced when --outcome is given (forest footnote built without build_forest_footnote()'s subgroup/interaction boilerplate, major M-13)",
        file.exists(ffile) && file.info(ffile)$size > 0)
  # 2026-08-14 fix (MAJOR-2): tables/*_class_outcome.md's footnote discloses
  # each fitted tier's adjustment set -- previously this appeared nowhere.
  t4md <- text_file(file.path(r10$dir, "tables", "oc_class_outcome.md"))
  check("MAJOR-2: class_outcome.md footnote discloses each model tier's adjustment set",
        grepl("Model 1 = no covariates (crude)", t4md, fixed = TRUE) &&
          grepl("Model 2 = Age (years)", t4md, fixed = TRUE) && grepl("Model 3 = Age (years), Sex", t4md, fixed = TRUE))
  # 2026-08-14 fix (MAJOR-2): the same disclosure also appears in the
  # drafted Methods paragraph, not only the table footnote.
  check("MAJOR-2: Methods draft also lists each model tier's adjustment set",
        grepl("Class-to-outcome models were adjusted as follows", dt10, fixed = TRUE) && grepl("Model 3 = Age (years), Sex", dt10, fixed = TRUE))
  # 2026-08-22 exemplar-audit fixes: the manuscript table exposes only one
  # primary estimate per model tier; all alternative assignment methods move
  # to a clearly marked reader-facing supplementary sensitivity table.
  check("EXFIX-1/2: class_outcome.md is a primary-only reader-facing table with Model 1/2/3 columns and no machine notes",
        grepl("Associations of latent-class membership with Any adverse event", t4md, fixed = TRUE) &&
          grepl("Model 1 OR (95% CI)", t4md, fixed = TRUE) && grepl("Model 3 OR (95% CI)", t4md, fixed = TRUE) &&
          !grepl("panel=", t4md, fixed = TRUE) && !grepl("primary=", t4md, fixed = TRUE) &&
          !grepl("analysis_id", t4md, fixed = TRUE) && !grepl("n_unweighted", t4md, fixed = TRUE))
  s4md <- text_file(file.path(r10$dir, "tables", "oc_class_outcome_sensitivity.md"))
  check("EXFIX-1/2: non-primary assignment methods are in a labelled Supplementary Table S1 without machine metadata",
        grepl("Supplementary Table S1", s4md, fixed = TRUE) && grepl("Sensitivity analysis", s4md, fixed = TRUE) &&
          grepl("Pseudo-class draws", s4md, fixed = TRUE) && !grepl("panel=", s4md, fixed = TRUE) &&
          !grepl("primary=", s4md, fixed = TRUE))
  qc10_text <- text_file(file.path(r10$dir, "qc", "oc_qc.md"))
  lc07_triggered <- grepl("[TRIGGERED] **LC-07**", qc10_text, fixed = TRUE)
  check("EXFIX-3/4/5: when LC-07 triggers, draft adds the level-only profile interpretation; the draft never prints raw survey names or an internal section citation",
        (!lc07_triggered || grepl("differed mainly in overall indicator burden", dt10, fixed = TRUE)) &&
          grepl("Sampling strata", dt10, fixed = TRUE) && grepl("Primary sampling unit", dt10, fixed = TRUE) &&
          grepl("Survey weight", dt10, fixed = TRUE) && !grepl("PSU Primary", dt10, fixed = TRUE) &&
          !grepl("weight Survey", dt10, fixed = TRUE) && !grepl("P2 sec 4.3", dt10, fixed = TRUE))
}

# ------------------------------------------------ 11. --class-labels (M-4) ----
cat("11. --class-labels: banned value-judgment words rejected, valid labels applied verbatim (major M-4)\n")
r11bad <- run("lca_label_bad", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                                 "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                                 "--k-range", "1:2", "--k-selected", "2", "--k-rationale", shQuote("x"),
                                 "--missing", "complete_case", "--nrep", "5",
                                 "--class-labels", shQuote("1=healthy;2=unhealthy"), "--prefix", "bl"))
check("--class-labels containing a banned value-judgment word is rejected (sec 9.4)", !r11bad$ok)
check("...with MS_INVALID_PARAMETER, not a downstream crash", grepl("MS_INVALID_PARAMETER", r11bad$log, fixed = TRUE))
r11ok <- run("lca_label_ok", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                               "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                               "--k-range", "1:2", "--k-selected", "2", "--k-rationale", shQuote("x"),
                               "--missing", "complete_case", "--nrep", "5",
                               "--class-labels", shQuote("1=low burden;2=high burden"), "--prefix", "gl"))
check("run exits 0 with valid --class-labels", r11ok$ok, utils::tail(strsplit(r11ok$log, "\n")[[1]], 5))
if (r11ok$ok) {
  dt11 <- draft_text(r11ok$dir, "gl")
  check("a declared class label appears verbatim in the drafted Results (LC-10)", grepl("high burden", dt11, fixed = TRUE))
  t1md11 <- text_file(file.path(r11ok$dir, "tables", "gl_table1_by_class.md"))
  check("a declared class label appears verbatim in the by-class Table 1 header too (LC-10: same label everywhere)",
        grepl("high burden", t1md11, fixed = TRUE))
}

# --------------------------------- 12. LC-12 does not false-positive on the ----
#                                       module's own approved cross-sectional wording (major M-5)
cat("12. LC-12 does not false-positive on the standard cross-sectional Methods sentence (major M-5)\n")
if (r1$ok) {
  qc1 <- read_csv2(r1$dir, file.path("qc", "lca_qc.csv"))
  check("LC-12 is NOT triggered on run 1's plain 'A latent class analysis (LCA) was fitted to ... (binary)' sentence",
        is.data.frame(qc1) && isTRUE(!qc1$triggered[qc1$id == "LC-12"]))
}

# ------------------------------------ 13. rendered tables are rounded (M-16) ----
cat("13. Rendered .md tables are rounded for display; .csv keeps full precision (major M-16)\n")
if (r1$ok) {
  ca_md <- text_file(file.path(r1$dir, "tables", "lca_class_adequacy.md"))
  check("class_adequacy.md has no raw 6+ decimal-digit number (display copy is rounded)",
        !grepl("[0-9]\\.[0-9]{6,}", ca_md, perl = TRUE))
  ca_csv <- read_csv2(r1$dir, file.path("tables", "lca_class_adequacy.csv"))
  check("class_adequacy.csv still keeps full raw precision (nothing lost, only the display copy is rounded)",
        is.data.frame(ca_csv) && "appa" %in% names(ca_csv))
}

# ----------------------------- 14. LPA structure-count sentence (major M-10) ----
cat("14. LPA Methods sentence reflects the ACTUAL --structure-scan, not a hardcoded default count (major M-10)\n")
r14 <- run("lpa_none", c("--mode", "cross_sectional", "--data", shQuote(csv_cont),
                         "--indicators", "m1,m2,m3", "--indicator-scale", "continuous", "--standardize", "zscore",
                         "--k-range", "1:3", "--k-selected", "2", "--k-rationale", shQuote("structure-scan none test"),
                         "--missing", "complete_case", "--structure-scan", "none", "--prefix", "lpan"))
check("run exits 0 with --structure-scan none", r14$ok, utils::tail(strsplit(r14$log, "\n")[[1]], 5))
if (r14$ok) {
  dt14 <- draft_text(r14$dir, "lpan")
  check("--structure-scan none is described as 1 covariance structure, not the hardcoded 6-structure default sentence",
        grepl("1 covariance structure", dt14, fixed = TRUE) && !grepl("6 covariance structure", dt14, fixed = TRUE))
}

# ------------------------------- 15. Cox outcome --time handling (BLOCKER-3) ----
cat("15. Cox outcome-type without --time fails fast; --spec spec.yaml maps outcome.time correctly (BLOCKER-3)\n")
r15 <- run("cox_no_time", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                            "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                            "--k-range", "1:2", "--k-selected", "1", "--k-rationale", shQuote("x"),
                            "--missing", "complete_case", "--nrep", "5",
                            "--outcome", "outcome", "--outcome-type", "cox", "--prefix", "coxnt"))
check("BLOCKER-3: --outcome-type cox without --time exits non-zero", !r15$ok)
check("BLOCKER-3: ...fails fast with MS_MISSING_PARAMETER, never reaching fit_outcome_one()'s str2lang() crash",
      grepl("MS_MISSING_PARAMETER", r15$log, fixed = TRUE) && !grepl("str2lang", r15$log, fixed = TRUE))

spec_path <- file.path(tmp, "lc_smoke_cox_spec.yaml")
writeLines(c(
  sprintf("data: %s", gsub("\\\\", "/", csv_bin)),
  "latent_class:",
  "  mode: cross_sectional",
  "  k_range: '1:2'",
  "  k_selected: 1",
  "  k_rationale: spec test",
  "  missing: complete_case",
  "  nrep: 5",
  "indicators:",
  "  vars: [v1, v2, v3, v4, v5]",
  "  scale: binary",
  "outcome:",
  "  var: outcome",
  "  type: cox",
  "  time: time_evt"), spec_path)
r16 <- run("cox_spec", c("--spec", shQuote(spec_path)))
check("BLOCKER-3: --spec spec.yaml with outcome.time no longer dies inside str2lang()", !grepl("str2lang", r16$log, fixed = TRUE))
check("BLOCKER-3: --spec spec.yaml with outcome.time never reports the --time-missing error (the mapping worked)",
      !grepl("MS_MISSING_PARAMETER: --time", r16$log, fixed = TRUE))

# --------------------- 16. class_sizes agree between Table 1 and Table 2 (BLOCKER-2) ----
cat("16. Table 1 (model_selection) and Table 2 (class_adequacy) agree on class_sizes for k_selected (BLOCKER-2)\n")
if (r1$ok) {
  ms1 <- read_csv2(r1$dir, file.path("tables", "lca_model_selection.csv"))
  ca1 <- read_csv2(r1$dir, file.path("tables", "lca_class_adequacy.csv"))
  if (is.data.frame(ms1) && is.data.frame(ca1)) {
    sel_row <- ms1[ms1$k == 2, ]
    expected_sizes <- paste(ca1$n_modal[order(ca1$class)], collapse = "/")
    check("BLOCKER-2: model_selection.csv's class_sizes for k_selected matches class_adequacy.csv's n_modal, in class order",
          nrow(sel_row) == 1 && identical(as.character(sel_row$class_sizes[1]), expected_sizes))
  }
}

# --------------------- 17. covariate-free tier is labelled Model 1, not Model 3 (MAJOR-1) ----
cat("17. A covariate-free outcome fit is tagged 'model1' (Crude), never 'model3' (MAJOR-1)\n")
r17 <- run("lca_crude_only", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                               "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                               "--k-range", "1:3", "--k-selected", "2", "--k-rationale", shQuote("crude-only test"),
                               "--missing", "complete_case", "--nrep", "5",
                               "--outcome", "outcome", "--outcome-type", "logistic", "--prefix", "cr"))
check("run exits 0", r17$ok, utils::tail(strsplit(r17$log, "\n")[[1]], 8))
if (r17$ok) {
  eo17 <- read_csv2(r17$dir, file.path("tables", "cr_class_outcome.csv"))
  check("MAJOR-1: with no --model1/--model2/--model3 given, the sole (covariate-free) tier is tagged 'model1', not 'model3'",
        is.data.frame(eo17) && identical(sort(unique(eo17$analysis_id)), "model1"))
  dt17 <- draft_text(r17$dir, "cr")
  check("MAJOR-1: the drafted contrast line names Model 1 (Crude), not Model 3, for a covariate-free fit",
        grepl("(Model 1,", dt17, fixed = TRUE) && !grepl("(Model 3,", dt17, fixed = TRUE))
  # 2026-08-14 fix (MINOR): the 2-item comparison-arm list (no survey design
  # declared in this run) is joined with "and", not a bare comma.
  check("EXFIX-1: Results directs readers to Supplementary Table S1 instead of listing sensitivity methods inline",
        grepl("Supplementary Table S1", dt17, fixed = TRUE))
}

# --------------------- 18. LC-02 wording + satisfied-by-construction end to end (MAJOR-3/MAJOR-4) ----
cat("18. LC-02 blocking message says PROSE is withheld while tables/figures remain; LC-06/08/09 read 'satisfied by construction' (MAJOR-3/MAJOR-4)\n")
if (r2$ok) {
  qc2 <- read_csv2(r2$dir, file.path("qc", "d_qc.csv"))
  check("MAJOR-4: LC-02's blocking message says the DRAFTED PROSE is withheld, not that inference itself is refused",
        is.data.frame(qc2) && grepl("DRAFTED PROSE", qc2$message[qc2$id == "LC-02"], fixed = TRUE))
  qc2md <- text_file(file.path(r2$dir, "qc", "d_qc.md"))
  check("MAJOR-3: qc.md marks LC-09 '[satisfied by construction]' on a normal (non-hand-edited) run",
        grepl("[satisfied by construction] **LC-09**", qc2md, fixed = TRUE))
}
if (r10$ok) {
  qc10 <- read_csv2(r10$dir, file.path("qc", "oc_qc.csv"))
  check("MAJOR-3: LC-08 also reads 'satisfied by construction' (not a plain pass) when a survey design is declared and not triggered",
        is.data.frame(qc10) && startsWith(qc10$message[qc10$id == "LC-08"], "Satisfied by construction"))
}

# --------------------- 19. trajectory-mode figure/draft additions (MAJOR-5/6/7/11) ----
cat("19. Trajectory mode: overlay figure produced, entropy/APPA sentences in the draft (MAJOR-7/MAJOR-11)\n")
if (r5$ok) {
  check("MAJOR-7: the single-graph overlay trajectory figure (Lennon 2018 step 5's first figure) is produced",
        file.exists(file.path(r5$dir, "figures", "traj_trajectories_overlay.png")) &&
          file.info(file.path(r5$dir, "figures", "traj_trajectories_overlay.png"))$size > 0)
  dt5b <- draft_text(r5$dir, "traj")
  check("MAJOR-11: trajectory Methods draft includes the lc.appa.report sentence (previously always absent in this mode)",
        grepl("Average posterior probabilities of assignment ranged from", dt5b, fixed = TRUE))
}

# ------------------------------------------- 20. verified-defect regressions (E6 / E7 / E10) ----
cat("20. E6 poLCA maxiter non-convergence; E7 survey df + --alpha; E10 drafted step text\n")
# E7 (end to end): survey-weighted arm CI/P must use the design df. Recover SE from the
# reported P value (t quantile at design_df) and require half-width / SE == qt(.975, df).
if (r10$ok) {
  eo_e7 <- read_csv2(r10$dir, file.path("tables", "oc_class_outcome.csv"))
  sv_e7 <- if (is.data.frame(eo_e7)) eo_e7[grepl("panel=Survey-weighted", eo_e7$notes) & is.finite(eo_e7$estimate) & abs(log(eo_e7$estimate)) > 0.05 &
                                           is.finite(eo_e7$p_value) & eo_e7$p_value > 1e-8 & eo_e7$p_value < 0.999 & is.finite(eo_e7$design_df), , drop = FALSE] else NULL
  if (is.data.frame(sv_e7) && nrow(sv_e7)) {
    tstat_e7 <- stats::qt(1 - sv_e7$p_value / 2, sv_e7$design_df)
    ratio_e7 <- (log(sv_e7$ci_high) - log(sv_e7$ci_low)) / 2 * tstat_e7 / abs(log(sv_e7$estimate))
    check("E7: survey-weighted CI half-width / SE equals qt(.975, design_df) on the survey smoke run (not 1.96)",
          all(abs(ratio_e7 - stats::qt(0.975, sv_e7$design_df)) < 1e-4), sprintf("ratio=%s df=%s", paste(round(ratio_e7, 4), collapse = ","), paste(sv_e7$design_df, collapse = ",")))
    check("E7: ci_level 0.95 is recorded on the class->outcome rows", all(abs(eo_e7$ci_level - 0.95) < 1e-12))
  } else check("E7: survey-weighted rows with a usable P value exist on the survey smoke run", FALSE)
}

# E7 (alpha) + E10 (modal text): survey + outcome run with --alpha 0.10 and --step three_step_modal
r20a <- run("e7_alpha_modal", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                                "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                                "--k-range", "1:4", "--k-selected", "3", "--k-rationale", shQuote("e7/e10 test"),
                                "--missing", "complete_case", "--nrep", "5", "--blrt", "never", "--pcd-draws", "5",
                                "--outcome", "outcome", "--outcome-type", "logistic", "--step", "three_step_modal",
                                "--weights", "wt", "--svy-strata", "strata", "--svy-psu", "psu",
                                "--alpha", "0.10", "--prefix", "ea"))
check("E7/E10: --alpha 0.10 survey run exits 0", r20a$ok, utils::tail(strsplit(r20a$log, "\n")[[1]], 5))
if (r20a$ok) {
  ea <- read_csv2(r20a$dir, file.path("tables", "ea_class_outcome.csv"))
  sva <- if (is.data.frame(ea)) ea[grepl("panel=Survey-weighted", ea$notes) & is.finite(ea$p_value) & ea$p_value > 1e-8 & ea$p_value < 0.999 & abs(log(ea$estimate)) > 0.05, , drop = FALSE] else NULL
  if (is.data.frame(sva) && nrow(sva)) {
    ratio_a <- (log(sva$ci_high) - log(sva$ci_low)) / 2 * stats::qt(1 - sva$p_value / 2, sva$design_df) / abs(log(sva$estimate))
    check("E7: --alpha 0.10 reaches the survey CI (half-width / SE = qt(.95, design_df)) and ci_level = 0.90 is recorded",
          all(abs(ratio_a - stats::qt(0.95, sva$design_df)) < 1e-4) && all(abs(ea$ci_level - 0.90) < 1e-12))
  } else check("E7: usable survey-weighted rows on the --alpha 0.10 run", FALSE)
  dta <- draft_text(r20a$dir, "ea")
  check("E10: --step three_step_modal with entropy < 0.80 says classification uncertainty was NOT propagated and names the entropy",
        grepl("classification uncertainty was NOT propagated", dta, fixed = TRUE) && grepl("relative entropy = 0\\.[0-9]{3}", dta) &&
          !grepl("propagated using a three-step approach with modal assignment", dta, fixed = TRUE))
}

# E10 (one_step text)
r20b <- run("e10_one_step", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                              "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                              "--k-range", "1:4", "--k-selected", "3", "--k-rationale", shQuote("e10 test"),
                              "--missing", "complete_case", "--nrep", "5", "--blrt", "never", "--pcd-draws", "5",
                              "--outcome", "outcome", "--outcome-type", "logistic", "--step", "one_step", "--prefix", "eb"))
check("E10: --step one_step run exits 0", r20b$ok, utils::tail(strsplit(r20b$log, "\n")[[1]], 5))
if (r20b$ok) {
  dtb <- draft_text(r20b$dir, "eb")
  check("E10: --step one_step draft discloses that a one-step model is NOT implemented (pseudo-class draws were computed)",
        grepl("not implemented", dtb, fixed = TRUE) && grepl("pseudo-class draws", dtb, fixed = TRUE) &&
          !grepl("(primary estimator|propagated using) a one-step model", dtb))
}

# E6 (end to end): --maxiter 3 forces every k >= 2 poLCA fit to exhaust its iteration cap.
r20c <- run("e6_maxiter", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                            "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                            "--k-range", "1:3", "--k-selected", "1", "--k-rationale", shQuote("e6 test"),
                            "--missing", "complete_case", "--nrep", "5", "--maxiter", "3", "--blrt", "never", "--prefix", "e6"))
check("E6: run with --maxiter 3 (k_selected = 1) exits 0", r20c$ok, utils::tail(strsplit(r20c$log, "\n")[[1]], 5))
if (r20c$ok) {
  ms6 <- read_csv2(r20c$dir, file.path("tables", "e6_model_selection.csv"))
  check("E6: model_selection.csv marks k=2 and k=3 converged = FALSE (iteration cap exhausted) and k=1 converged",
        is.data.frame(ms6) && identical(as.logical(ms6$converged[order(ms6$k)]), c(TRUE, FALSE, FALSE)))
  check("E6: the non-converged rows carry a maxiter note and are disqualified",
        is.data.frame(ms6) && all(grepl("maxiter", ms6$notes[ms6$k >= 2], fixed = TRUE)) && all(ms6$disqualified[ms6$k >= 2]))
  cond6 <- read_csv2(r20c$dir, file.path("qc", "e6_conditions.csv"))
  check("E6: qc/e6_conditions.csv records MS_ENGINE_NONCONVERGENCE for the capped fits",
        is.data.frame(cond6) && sum(grepl("MS_ENGINE_NONCONVERGENCE", cond6$message, fixed = TRUE)) >= 2)
}
r20d <- run("e6_maxiter_sel", c("--mode", "cross_sectional", "--data", shQuote(csv_bin),
                                "--indicators", "v1,v2,v3,v4,v5", "--indicator-scale", "binary",
                                "--k-range", "1:3", "--k-selected", "2", "--k-rationale", shQuote("e6 test"),
                                "--missing", "complete_case", "--nrep", "5", "--maxiter", "3", "--blrt", "never", "--prefix", "e6s"))
check("E6: selecting a k whose poLCA fit exhausted maxiter stops with an explicit non-convergence message (not silently accepted)",
      !r20d$ok && grepl("did not converge", r20d$log, fixed = TRUE) && grepl("maxiter", r20d$log, fixed = TRUE))

# ------------- 21. WP-D4: survey subpopulation (domain) analysis, not case deletion ----
cat("21. WP-D4: class-to-outcome survey arm = domain of the FULL design (complete-case rows are out of the domain, not out of the design)\n")
# Fixture: 4 strata x 3 PSUs x 40 subjects, sampling weights. Missing indicator values remove ALL
# rows of stratum 3 / PSU 3 from the class model; a missing outcome removes ALL rows of stratum 2 /
# PSU 3 from the outcome model. Both strata keep other PSUs, so a design rebuilt on the filtered rows
# (the old behaviour) loses those PSUs from the variance. Indicators are near-deterministic
# (P = .03/.97) so the modal class equals the simulated class on any platform; the reference below
# therefore needs no refit of the class model.
set.seed(5)  # chosen so the filter-first SE is off by +9.9% (logistic) and -5.3% (Cox)
d4 <- data.frame(strata = rep(1:4, each = 120), psu = rep(rep(1:3, each = 40), 4))
d4_n <- nrow(d4)
d4_cls <- sample(1:2, d4_n, replace = TRUE, prob = c(0.6, 0.4))
d4$age <- round(stats::rnorm(d4_n, 50, 10)); d4$sex <- sample(c("M", "F"), d4_n, replace = TRUE)
d4$wt <- stats::runif(d4_n, 0.5, 3) * (1 + 0.5 * d4$strata)
d4_pe <- stats::rnorm(12, 0, 0.8)[(d4$strata - 1) * 3 + d4$psu]  # PSU-level cluster effect
d4$y <- rbinom(d4_n, 1, plogis(-1 + 0.9 * (d4_cls == 2) + 0.01 * (d4$age - 50) + d4_pe))
d4$t <- stats::rexp(d4_n, 0.1 * exp(0.5 * (d4_cls == 2) + d4_pe)); d4$ev <- rbinom(d4_n, 1, 0.6)
d4_p <- list(c(.03, .97), c(.03, .97), c(.97, .03), c(.03, .97), c(.97, .03), c(.03, .97))
for (j in seq_along(d4_p)) d4[[paste0("w", j)]] <- rbinom(d4_n, 1, d4_p[[j]][d4_cls]) + 1L
d4$w1[d4$strata == 3 & d4$psu == 3] <- NA
d4$y[d4$strata == 2 & d4$psu == 3] <- NA
d4$ev[d4$strata == 2 & d4$psu == 3] <- NA
d4_ind <- paste0("w", seq_along(d4_p))
d4_in_class <- stats::complete.cases(d4[, d4_ind])
d4_csv <- file.path(tmp, "d4_survey_domain.csv")
utils::write.csv(d4, d4_csv, row.names = FALSE)

# --- reference, independent of the module's design code: svydesign() on ALL rows + subset() ---
d4_lev <- c(1L, 2L)  # class 1 is the larger class, hence the reference level
d4_ref_fit <- function(outcome_type, filter_first = FALSE) {
  yv <- if (outcome_type == "cox") "ev" else "y"
  cls_full <- rep(NA_integer_, d4_n); cls_full[d4_in_class] <- d4_cls[d4_in_class]
  dom <- d4_in_class & !is.na(d4[[yv]])
  old_opt <- options(survey.lonely.psu = "adjust"); on.exit(options(old_opt), add = TRUE)
  fm <- if (outcome_type == "cox") survival::Surv(t, ev) ~ .cls + age + sex else y ~ .cls + age + sex
  if (filter_first) {
    dd <- d4[dom, ]; dd$.cls <- factor(cls_full[dom], levels = d4_lev)
    des <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = dd)
  } else {
    full <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = d4)
    full$variables$.cls <- factor(cls_full, levels = d4_lev)
    full$variables$.dom <- dom
    des <- subset(full, .dom)
  }
  m <- if (outcome_type == "cox") survey::svycoxph(fm, design = des) else survey::svyglm(fm, design = des, family = stats::quasibinomial())
  list(est = unname(stats::coef(m)[".cls2"]), se = unname(sqrt(stats::vcov(m)[".cls2", ".cls2"])), df = as.numeric(survey::degf(des)))
}

for (ot in c("logistic", "cox")) {
  ref_ok <- d4_ref_fit(ot); ref_old <- d4_ref_fit(ot, filter_first = TRUE)
  check(sprintf("21.1 [%s] fixture exposes the defect: filter-then-svydesign() SE differs from the domain SE by > 1%% (%.5f vs %.5f)", ot, ref_old$se, ref_ok$se),
        abs(ref_old$se / ref_ok$se - 1) > 0.01)
  check(sprintf("21.1 [%s] point estimate is identical filter-first vs domain (out-of-domain rows add zero to the estimating equations)", ot),
        abs(ref_old$est - ref_ok$est) < 1e-8)
  # unit: the module's own helpers on the same inputs
  yv <- if (ot == "cox") "ev" else "y"
  in_dom <- d4_in_class & !is.na(d4[[yv]])
  cls_full <- rep(NA_integer_, d4_n); cls_full[d4_in_class] <- d4_cls[d4_in_class]
  fd <- lc_full_design(d4, d4_in_class, "wt", "strata", "psu", TRUE)
  dm <- lc_design_domain(fd, in_dom, columns = list(.cls = factor(cls_full, levels = d4_lev)))
  old_opt <- options(survey.lonely.psu = "adjust")
  fm <- if (ot == "cox") survival::Surv(t, ev) ~ .cls + age + sex else y ~ .cls + age + sex
  mm <- if (ot == "cox") survey::svycoxph(fm, design = dm) else survey::svyglm(fm, design = dm, family = stats::quasibinomial())
  options(old_opt)
  se_h <- unname(sqrt(stats::vcov(mm)[".cls2", ".cls2"]))
  check(sprintf("21.2 [%s] lc_full_design()/lc_design_domain() reproduce the hand-built full-design + subset SE (%.6f)", ot, ref_ok$se),
        abs(se_h / ref_ok$se - 1) < 1e-9 && abs(unname(stats::coef(mm)[".cls2"]) - ref_ok$est) < 1e-9)
  check(sprintf("21.2 [%s] domain design df equals the reference degf (%d) and the design holds every PSU of the %d input rows", ot, as.integer(ref_ok$df), nrow(d4)),
        abs(as.numeric(survey::degf(dm)) - ref_ok$df) < 1e-9 && identical(attr(dm, "ms_provenance"), "subset_of_full") &&
          isTRUE(attr(dm, "ms_domain_n_kept") == sum(in_dom)))
}
fd_all <- lc_full_design(d4, rep(TRUE, d4_n), "wt", "strata", "psu", TRUE)
dm_all <- lc_design_domain(fd_all, rep(TRUE, d4_n), columns = list(.k = seq_len(d4_n)))
d4_nomiss <- d4; d4_nomiss$y[is.na(d4_nomiss$y)] <- 0L
des_plain <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = d4_nomiss)
dm_nm <- lc_design_domain(lc_full_design(d4_nomiss, rep(TRUE, d4_n), "wt", "strata", "psu", TRUE), rep(TRUE, d4_n))
old_opt <- options(survey.lonely.psu = "adjust")
check("21.3 no missingness: the domain equals the whole design (SE of a weighted mean identical to plain svydesign())",
      abs(unname(survey::SE(survey::svymean(~y, dm_nm))) - unname(survey::SE(survey::svymean(~y, des_plain)))) < 1e-12 && nrow(dm_all$variables) == d4_n)
# class prevalence (weighted_class_prevalence) is a point estimate only: unchanged by the design choice
prev_dom <- {
  dd <- lc_design_domain(fd, d4_in_class, columns = list(.lc_class = factor(cls_full)))
  weighted_class_prevalence(dd)
}
prev_filt <- {
  dd <- d4[d4_in_class, ]; dd$.lc_class <- d4_cls[d4_in_class]
  weighted_class_prevalence(build_design(dd, weights = "wt", svy_strata = "strata", svy_psu = "psu", svy_nest = TRUE))
}
options(old_opt)
check("21.3 weighted class prevalence: filter-first and domain give the identical point estimates (no variance is emitted for this column, so this path is unchanged)",
      isTRUE(all.equal(prev_dom$pct_modal_weighted, prev_filt$pct_modal_weighted, tolerance = 1e-12)))
# design variables: out-of-domain rows with a missing weight/strata/PSU are tolerated; in-domain ones fail as before
d4_badw <- d4; d4_badw$wt[5] <- NA
in_not5 <- rep(TRUE, d4_n); in_not5[5] <- FALSE
fd_bad_out <- tryCatch(lc_full_design(d4_badw, in_not5, "wt", "strata", "psu", TRUE), error = function(e) e)
check("21.4 a row with a missing design variable that is OUTSIDE every domain is left out of the design (no error)",
      !inherits(fd_bad_out, "error") && sum(fd_bad_out$rows) == d4_n - 1L)
fd_bad_in <- tryCatch(lc_full_design(d4_badw, rep(TRUE, d4_n), "wt", "strata", "psu", TRUE), error = function(e) e)
check("21.4 a row with a missing design variable INSIDE the domain still fails with MS_SVYDESIGN_FAILED (behaviour unchanged)",
      inherits(fd_bad_in, "error") && grepl("MS_SVYDESIGN_FAILED", conditionMessage(fd_bad_in), fixed = TRUE), if (inherits(fd_bad_in, "error")) conditionMessage(fd_bad_in) else "no error")

# --- end to end through run_lca.R ---
# class_outcome.csv carries estimate / CI only: recover the log-scale SE with the design df the row itself records
se_from_row <- function(r) (log(r$ci_high) - log(r$ci_low)) / 2 / stats::qt(1 - (1 - r$ci_level) / 2, r$design_df)
for (ot in c("logistic", "cox")) {
  a21 <- c("--mode", "cross_sectional", "--data", shQuote(d4_csv),
           "--indicators", paste(d4_ind, collapse = ","), "--indicator-scale", "binary",
           "--k-range", "1:2", "--k-selected", "2", "--k-rationale", shQuote("wp-d4 domain test"),
           "--missing", "complete_case", "--nrep", "5", "--blrt", "never", "--pcd-draws", "5",
           "--outcome", if (ot == "cox") "ev" else "y", "--outcome-type", ot, "--model3", "age,sex",
           "--weights", "wt", "--svy-strata", "strata", "--svy-psu", "psu", "--prefix", "d4")
  if (ot == "cox") a21 <- c(a21, "--time", "t")
  r21 <- run(paste0("d4_domain_", ot), a21)
  check(sprintf("21.5 [%s] run with PSU-emptying missingness exits 0", ot), r21$ok, utils::tail(strsplit(r21$log, "\n")[[1]], 6))
  if (r21$ok) {
    ca21 <- read_csv2(r21$dir, file.path("tables", "d4_class_adequacy.csv"))
    check(sprintf("21.5 [%s] class model saw the simulated classes (modal n = %s), so the closed-form reference below applies", ot, paste(ca21$n_modal, collapse = "/")),
          is.data.frame(ca21) && identical(as.integer(ca21$n_modal), as.integer(table(d4_cls[d4_in_class]))))
    eo21 <- read_csv2(r21$dir, file.path("tables", "d4_class_outcome.csv"))
    sv21 <- eo21[grepl("panel=Survey-weighted", eo21$notes), , drop = FALSE]
    ref21 <- d4_ref_fit(ot); old21 <- d4_ref_fit(ot, filter_first = TRUE)
    check(sprintf("21.5 [%s] survey-weighted arm SE equals the full-design + subset reference (%.6f); the pre-fix filter-first SE (%.6f) would not",
                  ot, ref21$se, old21$se),
          nrow(sv21) == 1 && abs(se_from_row(sv21) / ref21$se - 1) < 1e-6 && abs(se_from_row(sv21) / old21$se - 1) > 0.01)
    check(sprintf("21.5 [%s] survey-weighted point estimate and design df match the reference (df = %d)", ot, as.integer(ref21$df)),
          nrow(sv21) == 1 && abs(log(sv21$estimate) - ref21$est) < 1e-8 && abs(sv21$design_df - ref21$df) < 1e-9)
    check(sprintf("21.5 [%s] non-survey arms are untouched: modal-assignment row is flagged unweighted with no design df", ot),
          any(grepl("panel=Modal assignment", eo21$notes) & !eo21$weighted & is.na(eo21$design_df)))
  }
}
# --missing fiml: every input row is in the class sample, the domain is the outcome-complete rows
a21f <- c("--mode", "cross_sectional", "--data", shQuote(d4_csv),
          "--indicators", paste(d4_ind, collapse = ","), "--indicator-scale", "binary",
          "--k-range", "1:2", "--k-selected", "2", "--k-rationale", shQuote("wp-d4 fiml test"),
          "--missing", "fiml", "--nrep", "5", "--blrt", "never", "--pcd-draws", "5",
          "--outcome", "y", "--outcome-type", "logistic", "--model3", "age,sex",
          "--weights", "wt", "--svy-strata", "strata", "--svy-psu", "psu", "--prefix", "d4f")
r21f <- run("d4_domain_fiml", a21f)
check("21.6 --missing fiml + survey + outcome exits 0 and keeps a Survey-weighted arm", r21f$ok &&
        { e <- read_csv2(r21f$dir, file.path("tables", "d4f_class_outcome.csv")); is.data.frame(e) && any(grepl("panel=Survey-weighted", e$notes)) },
      utils::tail(strsplit(r21f$log, "\n")[[1]], 6))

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
