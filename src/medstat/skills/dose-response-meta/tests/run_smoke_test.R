#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_drmeta.R end to end and check the
# invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses dosresmeta's own bundled, already-published meta-analysis datasets
# (alcohol_crc, coffee_mort, ari) -- no network, no bundled data file of this
# module's own, matching rcs-analysis/assoc-workflow's smoke-test convention.
# These are also the exact three datasets research/phase2/P2-dose-response-
# meta.md's own experiments were run against, so several checks below assert
# against numbers that report independently verified by hand. Exits non-zero
# if any check fails. Runnable from any working directory (CONVENTIONS.md's
# graphics-device-hygiene rule 3).

suppressPackageStartupMessages({ library(dosresmeta) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_drmeta.R"), mustWork = TRUE)
rscript <- file.path(R.home("bin"), "Rscript.exe")
if (!file.exists(rscript)) rscript <- file.path(R.home("bin"), "Rscript")
tmp <- file.path(tempdir(), "drmeta_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

check_pngs_opaque <- function(dir, scope) {
  files <- list.files(file.path(dir, "figures"), pattern = "\\.png$", full.names = TRUE)
  if (!length(files)) {
    check(sprintf("%s emitted at least one PNG for opacity checks", scope), FALSE)
  } else if (!requireNamespace("png", quietly = TRUE)) {
    cat(sprintf("  [skip] package 'png' not installed -- PNG opacity check skipped for %s\n", scope))
  } else {
    opaque <- vapply(files, function(path) {
      img <- png::readPNG(path, native = FALSE)
      d <- dim(img)
      length(d) != 3L || d[3] < 4L || all(img[, , 4] >= 1 - 1e-8)
    }, logical(1))
    check(sprintf("%s emitted PNGs have opaque backgrounds", scope), all(opaque),
          paste(basename(files)[!opaque], collapse = ", "))
  }
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------ test data ------
Z975 <- 1.959963984540054
to_extraction <- function(d, study_id_col = "id") {
  d$rr <- exp(d$logrr)
  d$ci_low <- exp(d$logrr - Z975 * d$se)
  d$ci_high <- exp(d$logrr + Z975 * d$se)
  is_ref <- is.na(d$se) | d$se == 0
  d$rr[is_ref] <- 1; d$ci_low[is_ref] <- 1; d$ci_high[is_ref] <- 1
  d$study_id <- d[[study_id_col]]
  d
}

data(alcohol_crc); data(coffee_mort); data(ari)
alc <- to_extraction(alcohol_crc); alc$n <- alc$peryears  # alcohol_crc's person-time column is 'peryears', not 'n'
cof <- to_extraction(coffee_mort)
cof$adjustment <- "age, sex, smoking, BMI"  # so Table 1's adjustment column (major fix M-07) has something to carry
ari2 <- ari; ari2$study_id <- ari2$id

alc_csv <- file.path(tmp, "alcohol_crc.csv"); utils::write.csv(alc, alc_csv, row.names = FALSE)
cof_csv <- file.path(tmp, "coffee_mort.csv"); utils::write.csv(cof, cof_csv, row.names = FALSE)
ari_csv <- file.path(tmp, "ari.csv"); utils::write.csv(ari2, ari_csv, row.names = FALSE)

# edgeB-style dataset (module's own acceptance review, B-03/M-09): coffee_mort
# plus 3 synthetic 2-dose-group studies, which forces the non-linear spline
# to one-stage (too few non-referent groups per study for the spline's design
# matrix) while the LINEAR trend still fits two-stage -- the module's own
# advertised headline "--proc auto" path (Crippa 2019 scenario) and exactly
# the mixed-proc configuration that used to make Methods/Results contradict
# each other about whether Cochran Q/I2 exist (blocker fix).
edgeb <- rbind(cof[, c("id","author","year","type","dose","cases","n","logrr","se","rr","ci_low","ci_high","study_id")],
              do.call(rbind, lapply(101:103, function(sid) {
                data.frame(id = sid, author = "Synth", year = 2020, type = "ci", dose = c(0, 3),
                           cases = c(50, 40), n = c(500, 500), logrr = c(0, -0.1), se = c(0, 0.12),
                           rr = c(1, exp(-0.1)), ci_low = c(1, exp(-0.1 - Z975 * 0.12)),
                           ci_high = c(1, exp(-0.1 + Z975 * 0.12)), study_id = sid, stringsAsFactors = FALSE)
              })))
edgeb_csv <- file.path(tmp, "edgeb.csv"); utils::write.csv(edgeb, edgeb_csv, row.names = FALSE)

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(rscript, c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
draft_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_draft.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
qc_text <- function(dir, prefix) {
  f <- file.path(dir, "qc", paste0(prefix, "_qc.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

# --------------------------------------- 1. alcohol_crc, linear-only, clean --
cat("\n1. alcohol_crc (8 studies, linear shape, all referents at dose=0)\n")
r1 <- run("alcohol", c("--extraction", shQuote(alc_csv), "--outcome-type", "binary",
                       "--ref-dose", "0", "--dose-unit", "g/day", "--per-unit", "12",
                       "--shape", "linear", "--proc", "auto", "--covariance", "gl", "--prefix", "alc"))
check("alcohol_crc run completes", r1$ok, utils::tail(strsplit(r1$log, "\n")[[1]], 5))
if (r1$ok) {
  pt <- csv2(r1$dir, "tables/alc_pooled_trend.csv")
  rr12 <- pt$estimate[pt$term == "linear_trend_per_unit"]
  # P2-dose-response-meta.md sec 1.2's own hand-verified number for this
  # exact dataset/covariance/per-unit combination: RR per 12 g/day = 1.08031.
  check("RR per 12 g/day matches the report's hand-verified number (1.08031, tol 1e-3)",
        length(rr12) == 1 && abs(rr12 - 1.08031) < 1e-3, sprintf("got %.5f", rr12 %||% NA))
  check("study_characteristics table has 8 studies", nrow(csv2(r1$dir, "tables/alc_study_characteristics.csv")) == 8)
  check("no stray Rplots.pdf inside the output dir", !file.exists(file.path(r1$dir, "Rplots.pdf")))

  # -- regression (minor fix): alcohol_crc has k=8 studies (< 10), so the
  # fixed "not formally assessed" publication-bias sentence must appear
  # exactly once (Methods), never duplicated verbatim into Results as well.
  draft_alc <- draft_text(r1$dir, "alc")
  check("k<10 publication-bias sentence appears exactly once, not duplicated in Methods AND Results",
        lengths(regmatches(draft_alc, gregexpr("not formally assessed", draft_alc))) == 1)
}

# ------------------------------- 2. coffee_mort, both shapes, nk=4 --
# P2 sec 2.1: at nk=4 (p=3 design columns), 2 of the 22 studies have only 2
# non-referent dose groups, which blocks a two-stage fit outright. --proc
# auto then tries one-stage at nk=4 -- which P2 sec 8.1 independently found
# does NOT converge within dosresmeta's default iteration cap on this exact
# dataset -- so DR-12's automatic knot backoff should step down to nk=3
# (feasible for two-stage: p=2, every study has >=2 non-referent groups) and
# record the downgrade, rather than either silently excluding studies or
# shipping an unconverged fit as primary.
cat("\n2. coffee_mort (22 studies, nk=4 exercises the DR-12 knot-backoff path)\n")
r2 <- run("coffee", c("--extraction", shQuote(cof_csv), "--outcome-type", "binary",
                      "--ref-dose", "0", "--dose-unit", "cups/day", "--per-unit", "1",
                      "--shape", "both", "--knots", "4", "--proc", "auto", "--covariance", "gl",
                      "--subgroups", "area", "--labels", shQuote("exposure=Coffee;outcome=All-cause mortality;area=Region;areaJapan=Japan vs Europe;areaUSA=United States vs Europe"), "--prefix", "cof"))
check("coffee_mort run completes", r2$ok, utils::tail(strsplit(r2$log, "\n")[[1]], 5))
if (r2$ok) {
  prov <- readLines(file.path(r2$dir, "provenance", "session_info.txt"))
  proc_nl <- sub("proc_used_nonlinear: ", "", prov[grepl("^proc_used_nonlinear:", prov)])
  knots_line <- prov[grepl("^knots_used:", prov)]
  check("DR-12 backed off from the requested nk=4 to a knot count that actually converged",
        grepl("used nk=3", qc_text(r2$dir, "cof")) || length(strsplit(sub("knots_used: ", "", knots_line), ",")[[1]]) == 3,
        sprintf("proc_used_nonlinear=%s; %s", proc_nl, knots_line))
  check("the backoff is recorded in qc/, not silent",
        grepl("automatic knot backoff", qc_text(r2$dir, "cof")))

  pred <- csv2(r2$dir, "tables/cof_predicted_rr.csv")
  nadir_rr <- min(pred$pred, na.rm = TRUE)
  # P2 sec 5.3's own hand-verified number for nk=3, two-stage, on this exact
  # dataset: nadir RR = 0.8257 near dose 4.20 cups/day (the backoff target).
  check("nadir RR near the report's hand-verified 0.8257 for the nk=3 fallback (tol 5e-3)",
        abs(nadir_rr - 0.8257) < 5e-3, sprintf("got %.4f", nadir_rr))

  qc <- qc_text(r2$dir, "cof")
  check("DR-05 flags studies 6/7/16 as referent-not-lowest-dose (P2 sec 4.3)",
        grepl("6, 7, 16", qc) || grepl("6,7,16", qc))
  check("DR-10 flags the Egger model= disagreement (P2 sec 6.4: lm P=0.16 vs rma P=0.005)",
        grepl("DR-10.*TRIGGERED", qc) || grepl("TRIGGERED.*Egger", qc))

  for (f in c("figures/cof_dose_response_curve.png", "figures/cof_study_trends_forest.png",
             "figures/cof_funnel_trend.png", "figures/cof_knot_sensitivity_curves.png",
             "qc/cof_knot_sensitivity.csv", "qc/cof_ref_dose_sensitivity.csv",
             "qc/cof_leave_one_out.csv", "supplementary/cof_subgroup_metareg_area.csv",
             "supplementary/cof_highest_vs_lowest.csv", "draft/cof_draft.md",
             "qc/cof_goodness_of_fit.csv", "qc/cof_extraction_checks.md", "qc/cof_convergence.md")) {
    check(sprintf("output exists: %s", f), file.exists(file.path(r2$dir, f)))
  }
  check_pngs_opaque(r2$dir, "coffee_mort")

  hvl <- csv2(r2$dir, "supplementary/cof_highest_vs_lowest.csv")
  # highest-vs-lowest must NEVER ship without its dose-heterogeneity
  # footnote (P2 sec 3.3, DR-02, MUST #20).
  check("highest-vs-lowest table's md file carries the mandatory dose-range footnote",
        grepl("median", readChar(file.path(r2$dir, "supplementary", "cof_highest_vs_lowest.md"),
                                 file.info(file.path(r2$dir, "supplementary", "cof_highest_vs_lowest.md"))$size)))

  # -- regression: no P value in a reader-facing table is ever printed as an
  # exact "0.00e+00" underflow artefact (CONVENTIONS.md sec 2.0; blocker
  # fixed in format_p_compact()).
  ks_txt <- readChar(file.path(r2$dir, "qc", "cof_knot_sensitivity.csv"),
                     file.info(file.path(r2$dir, "qc", "cof_knot_sensitivity.csv"))$size)
  check("knot_sensitivity.csv never prints an exact 0.00e+00 P value", !grepl("0\\.00e\\+00", ks_txt))

  # -- regression: knot_sensitivity_table() now tracks convergence per row
  # and marks a fit that ran but did not converge as NOT-CONVERGED (never
  # silently "ok") -- P2 sec 8.1's own nk=4/1stage non-convergence on this
  # exact dataset is exactly the row this must catch.
  ks <- csv2(r2$dir, "qc/cof_knot_sensitivity.csv")
  check("knot_sensitivity table has a 'converged' column", "converged" %in% names(ks))
  nk4_1stage <- ks[ks$n_knots == 4 & ks$proc == "1stage", ]
  check("nk=4/1stage (a known non-converged fit on coffee_mort) is marked NOT-CONVERGED, not ok",
        nrow(nk4_1stage) == 1 && identical(nk4_1stage$status[1], "NOT-CONVERGED") && isFALSE(nk4_1stage$converged[1]),
        sprintf("got status=%s converged=%s", nk4_1stage$status %||% NA, nk4_1stage$converged %||% NA))

  # -- regression: DR-08 must log the metafor cross-check VALUE, not just
  # assert that one exists (spec MUST #9; major fix wiring mf_cross into qc).
  check("DR-08 logs a real metafor I2 cross-check value (not just the compliance sentence)",
        grepl("metafor I2=[0-9]", qc) && grepl("tau2=", qc))

  # -- regression: the mod= meta-regression result is now the FIRST block of
  # Table 8, with its own per-coefficient Wald P values, instead of being
  # fitted and discarded (major fix: subgroup_metareg_coef_table()). Table 8
  # is now filed per --subgroups variable (cof_subgroup_metareg_area.*, not
  # a shared cof_subgroup_metareg.* that a second variable could overwrite --
  # major fix M-03).
  sg_md <- readChar(file.path(r2$dir, "supplementary", "cof_subgroup_metareg_area.md"),
                    file.info(file.path(r2$dir, "supplementary", "cof_subgroup_metareg_area.md"))$size)
  check("Supplementary subgroup table carries the meta-regression coefficient block",
        grepl("meta-regression coefficients", sg_md) && grepl("Overall subgroup-difference joint Wald test", sg_md))
  check("Supplementary subgroup table does not leak raw subgroup model tokens",
        !grepl("areaJapan|areaUSA|\\(Intercept\\)|p_value|\\| se \\|", sg_md))
  check("output exists: supplementary/cof_subgroup_metareg_area_coef.csv", file.exists(file.path(r2$dir, "supplementary", "cof_subgroup_metareg_area_coef.csv")))

  # -- regression: run1's own significant area subgroup meta-regression
  # (chi-square=11.859, df=2, P=0.003) now reaches Results prose, not just
  # Table 8 (major fix: p_sg in build_results_draft(), wired via
  # draft_ctx$subgroup_summaries).
  draft_cof <- draft_text(r2$dir, "cof")
  check("significant subgroup meta-regression is reported in Results prose, not just Table 8",
        grepl("Subgroup meta-regression by Region found a statistically significant difference", draft_cof))

  check("output exists: figures/cof_gof_residuals.png", file.exists(file.path(r2$dir, "figures", "cof_gof_residuals.png")))

  # -- regression (blocker fix B-01, round-2 escalation): gof_residuals no
  # longer claims the Cholesky-decorrelated trcs_1 column IS dose. Round 1
  # left the column unlabelled; the round-1 fix relabelled the SAME wrong
  # column with a confident, false "Dose (%s)" axis label -- worse than
  # unlabelled. The x aesthetic is still trcs_1 (recovering the true
  # per-row dose would need gof()'s internal Cholesky permutation, which
  # dosresmeta does not expose), but the label/title must now say
  # "decorrelated (transformed) exposure", never "dose", and must not use
  # dose_unit at all for this specific plot.
  run_drmeta_src <- paste(readLines(runner, warn = FALSE), collapse = "\n")
  gof_plot_block <- regmatches(run_drmeta_src, regexpr(
    "(?s)ggplot2::aes\\(x = trcs_1.*?theme_minimal\\(base_size = 11\\)", run_drmeta_src, perl = TRUE))
  check("gof_residuals figure's own ggplot code labels the axis 'decorrelated (transformed) exposure', not a false 'Dose'",
        length(gof_plot_block) == 1 &&
        grepl("Decorrelated \\(transformed\\) exposure", gof_plot_block, ignore.case = TRUE) &&
        !grepl("Dose \\(%s\\)", gof_plot_block, fixed = TRUE))

  # -- regression (blocker fix B-02): gof_summary()'s deviance/R2 triplet now
  # lands in a table, a QC row (DR-09), results.json, and (when the test
  # rejects the fit) a forced Limitations sentence -- previously computed and
  # discarded except for the residuals plot's own $tdata.
  gof_tbl <- readChar(file.path(r2$dir, "qc", "cof_goodness_of_fit.md"),
                      file.info(file.path(r2$dir, "qc", "cof_goodness_of_fit.md"))$size)
  check("qc/*_goodness_of_fit.md carries the deviance D/df/P and R2/R2adj",
        grepl("Deviance D", gof_tbl) && grepl("R-squared", gof_tbl))
  check("DR-09 fires (deviance test rejects the primary spline's fit on coffee_mort, P2 sec 6.3's own prediction)",
        grepl("DR-09.*TRIGGERED", qc) || grepl("TRIGGERED.*deviance", qc))
  results_json_cof <- readChar(file.path(r2$dir, "cof_results.json"),
                               file.info(file.path(r2$dir, "cof_results.json"))$size)
  check("cof_results.json carries the gof object (D/df/p/R2/R2adj), not just the residuals figure",
        grepl("\"gof\"", results_json_cof) && grepl("\"D\"", results_json_cof))
  check("draft carries a '## Limitations' section that states the deviance test REJECTED the fit",
        grepl("## Limitations", draft_cof) && grepl("formally REJECTED by the deviance test", draft_cof))
  check("the suppressed adverse result (deviance test rejects the fit) also reaches Results prose, not just Methods/Limitations",
        grepl("This deviance test REJECTS the spline model's fit", draft_cof))

  # -- regression (major fix M-04): qc/extraction_checks.md and
  # qc/convergence.md are now actually produced (previously never called at
  # all, despite the underlying gl_pseudo_count_check()/
  # dose_label_mapping_table()/random_effects_corr_check() functions already
  # existing in drmeta_core.R).
  ext_chk <- readChar(file.path(r2$dir, "qc", "cof_extraction_checks.md"),
                      file.info(file.path(r2$dir, "qc", "cof_extraction_checks.md"))$size)
  check("qc/extraction_checks.md runs the GL pseudo-count reconstruction check (covariance=gl)",
        grepl("Greenland & Longnecker pseudo-count reconstruction", ext_chk) && grepl("any_negative", ext_chk))
  conv_chk <- readChar(file.path(r2$dir, "qc", "cof_convergence.md"),
                       file.info(file.path(r2$dir, "qc", "cof_convergence.md"))$size)
  check("qc/convergence.md reports niter and the random-effects correlation landmine check for both fitted models",
        grepl("Linear trend", conv_chk) && grepl("Restricted cubic spline", conv_chk) && grepl("niter:", conv_chk))

  # -- regression (major fix M-06): Table 9 gets a formatted "RR (95% CI)"
  # column instead of shipping logrr/se at 9 decimal places with the pooled
  # RR only in the title.
  hvl_md <- readChar(file.path(r2$dir, "supplementary", "cof_highest_vs_lowest.md"),
                     file.info(file.path(r2$dir, "supplementary", "cof_highest_vs_lowest.md"))$size)
  check("Table 9's reader-facing .md has a formatted 'RR (95% CI)' column and no raw 9-decimal logrr/se",
        grepl("RR (95% CI)", hvl_md, fixed = TRUE) && !grepl("[0-9]\\.[0-9]{7,}", hvl_md))
  hvl_csv <- csv2(r2$dir, "supplementary/cof_highest_vs_lowest.csv")
  check("Table 9's .csv still keeps logrr/se for a re-analysis",
        all(c("logrr", "se", "rr", "rr_ci_low", "rr_ci_high") %in% names(hvl_csv)))

  # -- regression (major fix M-07): Table 1 carries `type` and `adjustment`
  # (both supplied in this run's own extraction table, neither reached the
  # table before).
  sc_tbl <- csv2(r2$dir, "tables/cof_study_characteristics.csv")
  check("Table 1 (study characteristics) carries 'type' and 'adjustment' columns",
        all(c("type", "adjustment") %in% names(sc_tbl)) &&
        all(!is.na(sc_tbl$adjustment)) && any(nzchar(sc_tbl$type)))

  # -- regression (major fix M-08): the headline per-unit RR is rendered at
  # 3 decimals (was 2, which collapsed 0.968 (0.958-0.978) down to
  # 0.97 (0.96, 0.98) and visually disagreed with the Results prose for the
  # SAME fit).
  pt_md <- readChar(file.path(r2$dir, "tables", "cof_pooled_trend.md"),
                    file.info(file.path(r2$dir, "tables", "cof_pooled_trend.md"))$size)
  check("Table 2's pooled-trend estimate is rendered at 3 decimals, matching Results prose precision",
        grepl("0\\.968 \\(0\\.958, 0\\.978\\)", pt_md))

  # -- regression (major fix M-10): coffee_mort mixes type="ci" (headcount)
  # and type="ir" (person-time) rows -- Table 2's notes and the forest
  # figure's footnote must say so, not present the summed N as a
  # homogeneous population size.
  check("Table 2 does not leak raw procedure or schema tokens",
        !grepl("linear_trend_per_unit|drm_linear_|proc=|nonlinearity_wald", pt_md))
  check("--labels reaches the draft with named exposure/outcome and singular per-unit wording",
        grepl("Coffee", draft_cof, fixed = TRUE) && grepl("All-cause mortality", draft_cof, fixed = TRUE) && grepl("per 1 cup/day", draft_cof, fixed = TRUE))
  check("reader-facing Table 1 and Table 3 use display headers, not extraction-schema names",
        { sc_md <- readChar(file.path(r2$dir, "tables", "cof_study_characteristics.md"), file.info(file.path(r2$dir, "tables", "cof_study_characteristics.md"))$size)
          pred_md <- readChar(file.path(r2$dir, "tables", "cof_predicted_rr.md"), file.info(file.path(r2$dir, "tables", "cof_predicted_rr.md"))$size)
          grepl("Study design", sc_md, fixed = TRUE) && !grepl("\\| study_id \\||\\| n_dose_groups \\||\\| cases_total \\|", sc_md) && grepl("Predicted effect", pred_md, fixed = TRUE) && !grepl("\\| pred \\||\\| ci_low \\||\\| ci_high \\|", pred_md) })
  check("labelled supplementary subgroup table has display labels and no raw dummy/model names",
        grepl("Japan vs Europe", sg_md, fixed = TRUE) && !grepl("areaJapan|areaUSA|\\(Intercept\\)|p_value|\\| se \\|", sg_md))

  # -- regression (major fix M-12): non-converged knot-sensitivity curves
  # (nk=4/1stage is a known non-convergence on coffee_mort, asserted above)
  # are dashed and captioned, not given the same solid-line visual weight as
  # the converged primary curve.
  ks_curve_block <- regmatches(run_drmeta_src, regexpr(
    "(?s)figure 4: knot_sensitivity_curves.*?ggsave\\(sub", run_drmeta_src, perl = TRUE))
  check("knot_sensitivity_curves figure uses reader-facing knot/procedure labels, a null-line key, and a short caption",
        length(ks_curve_block) == 1 && grepl("two-stage", ks_curve_block, fixed = TRUE) &&
        grepl("one-stage", ks_curve_block, fixed = TRUE) && grepl("Null RR = 1", ks_curve_block, fixed = TRUE) &&
        grepl("caption", ks_curve_block))

  curve_block <- regmatches(run_drmeta_src, regexpr(
    "(?s)figure 1: dose_response_curve.*?ggsave\\(sub", run_drmeta_src, perl = TRUE))
  check("dose_response_curve figure exposes a reader-facing RR/CI/null legend and no unexplained rug",
        length(curve_block) == 1 && grepl("Summary RR", curve_block, fixed = TRUE) &&
        grepl("95% confidence interval", curve_block, fixed = TRUE) &&
        grepl("Null RR = 1", curve_block, fixed = TRUE) && !grepl("geom_rug", curve_block, fixed = TRUE))

  # -- regression (minor fix): the study-trends forest is saved with a white
  # background (save_forest_white_bg(), not _shared's own transparent-bg
  # save_forest()).
  check("study_trends_forest is saved via save_forest_white_bg(), not the transparent-bg save_forest()",
        grepl("save_forest_white_bg\\(fplot", run_drmeta_src))

  # -- regression: the study-trends forest figure's preset="subgroup" chrome
  # ("Subgroup" header, empty "P for interaction" column) is patched away
  # (major fix: patch_study_trends_forest_labels()) -- both files still
  # exist and the pipeline logged no error while patching them.
  check("output exists: figures/cof_study_trends_forest.pdf", file.exists(file.path(r2$dir, "figures", "cof_study_trends_forest.pdf")))

  # -- regression: DR-07's stability verdict is computed only over converged
  # rows (nk=3 is the only converged fit here at both proc settings after
  # excluding NOT-CONVERGED) -- major fix, tests the exclusion end to end
  # rather than just the column's presence.
  ok_rows <- ks[ks$status == "ok", ]
  check("no NOT-CONVERGED row leaks into the 'ok' rows DR-07/knot-sensitivity summaries read",
        !any(ok_rows$n_knots == 4 & ok_rows$proc == "1stage"))
}

# --------------------------------------------- 3. covariance=indep triggers DR-01 --
cat("\n3. --covariance indep must trigger DR-01 with a parallel gl comparison\n")
r3 <- run("indep", c("--extraction", shQuote(alc_csv), "--outcome-type", "binary", "--ref-dose", "0",
                     "--shape", "linear", "--proc", "2stage", "--covariance", "indep", "--prefix", "ind"))
check("indep run completes", r3$ok, utils::tail(strsplit(r3$log, "\n")[[1]], 5))
if (r3$ok) {
  qc <- qc_text(r3$dir, "ind")
  # NOTE: this assertion previously read grepl("%% change", gsub("%","%%",qc))
  # -- a literal-string search for "% change" that the DR-01 sentence has
  # never actually produced (it says "grew"/"decayed", never "changed", once
  # a real covariance_sensitivity object is available); fixed to match what
  # the sentence actually says (a percentage figure followed by "in
  # magnitude"), which is also what the verb-first grammar fix above expects.
  check("DR-01 triggers and quotes a decay percentage",
        grepl("DR-01.*TRIGGERED", qc) && grepl("[0-9.]+% in magnitude", qc))

  # -- regression: with --covariance indep, Methods must say the GL
  # reconstruction was NOT performed, never the gl/h wording describing a
  # model that was never fitted (blocker fix: build_methods_draft() indep
  # branch).
  draft_ind <- draft_text(r3$dir, "ind")
  check("indep Methods states the GL covariance was NOT reconstructed",
        grepl("was NOT reconstructed", draft_ind))
  check("indep Methods carries the live DR-01 decay percentage as a limitation",
        grepl("dropping the within-study correlation is not a neutral choice", draft_ind))

  # -- regression (minor fix): DR-01's decay sentence is verb-first
  # ("grew by 22.3% in magnitude" / "decayed by 22.3% in magnitude"), never
  # the old noun-modifier phrasing ("a 22.3% grew in magnitude") that read as
  # broken English once the sign convention itself was fixed.
  check("DR-01 decay sentence reads grammatically (verb-first 'grew by'/'decayed by', never 'a NN% grew')",
        (grepl("grew by [0-9.]+% in magnitude", qc) || grepl("decayed by [0-9.]+% in magnitude", qc)) &&
        !grepl("a [0-9.]+% (grew|decayed) in magnitude", qc))
  check("Methods' own DR-01 sensitivity sentence is equally grammatical",
        !grepl("a [0-9.]+% (grew|decayed) in magnitude", draft_ind))
}

# ------------------------------------- 3b. covariance=indep without cases/n/type --
cat("\n3b. --covariance indep must run even when cases/n/type are entirely absent\n")
# references/qc-guardrails.md's own DR-01 text: "MS_MISSING_COLUMN fires
# first, unconditionally, ... if indep was NOT explicitly requested" --
# implying it must NOT fire when indep IS explicit. Verified directly:
# dosresmeta(covariance="indep") fits from se/dose alone.
alc_nocounts <- alc[, setdiff(names(alc), c("cases", "n", "type"))]
alc_nocounts_csv <- file.path(tmp, "alcohol_nocounts.csv")
utils::write.csv(alc_nocounts, alc_nocounts_csv, row.names = FALSE)
r3b <- run("indep_nocounts", c("--extraction", shQuote(alc_nocounts_csv), "--outcome-type", "binary",
                               "--ref-dose", "0", "--shape", "linear", "--proc", "2stage",
                               "--covariance", "indep", "--prefix", "indnc"))
check("covariance=indep with no cases/n/type columns completes (not MS_MISSING_COLUMN)",
      r3b$ok, utils::tail(strsplit(r3b$log, "\n")[[1]], 5))
if (r3b$ok) {
  qc_nc <- qc_text(r3b$dir, "indnc")
  check("DR-01 records the parallel-gl-fit skip when counts are absent",
        grepl("parallel.*gl.*comparison fit was skipped", qc_nc) || grepl("comparison fit was skipped", qc_nc))
}

# ---------------------------------------------------- 4. ari, continuous branch --
cat("\n4. ari (5 RCTs, continuous outcome, covariance=md)\n")
r4 <- run("ari", c("--extraction", shQuote(ari_csv), "--outcome-type", "continuous", "--ref-dose", "0",
                   "--dose-unit", "mg/day", "--shape", "both", "--knots", "3", "--proc", "auto", "--prefix", "ari"))
check("ari (continuous) run completes", r4$ok, utils::tail(strsplit(r4$log, "\n")[[1]], 5))
if (r4$ok) {
  pt <- csv2(r4$dir, "tables/ari_pooled_trend.csv")
  check("continuous linear trend uses effect_type mean_diff, not RR",
        any(pt$effect_type[pt$term == "linear_trend_per_unit"] == "mean_diff"))
  draft <- draft_text(r4$dir, "ari")
  check("continuous draft never says 'RR' for its own extremum sentence",
        grepl("highest predicted response", draft) && !grepl("\\(RR ", draft))

  # -- regression: continuous-branch Methods must cite Crippa & Orsini 2016
  # (PMID 27485429), the branch's real basis, and never Greenland-Longnecker
  # (PMID 1626547) which describes a statistic (log RRs, event counts) this
  # branch's own input (y/sd/n) does not have (major fix).
  check("continuous Methods cites Crippa & Orsini (PMID 27485429)", grepl("27485429", draft))
  check("continuous Methods does not cite Greenland-Longnecker (PMID 1626547)", !grepl("1626547", draft))

  # -- regression: shape="both" (the default) Methods now describes BOTH the
  # linear model and the spline model -- Results opens with the linear trend
  # and the draft must say how it was fitted (major fix: p2 branching).
  check("shape=both Methods describes the linear dose-response model (not spline-only)",
        grepl("linear dose-response model", draft))
  check("shape=both Methods also describes the restricted cubic spline model",
        grepl("restricted cubic spline model", draft))

  # -- regression: ED80 (documented standard output for the continuous
  # branch, references/extraction-table-schema.md) now reaches the Results
  # draft, the predicted-estimates table, and results.json (major fix: it
  # was computed and discarded before).
  check("continuous Results reports ED80", grepl("ED80", draft))
  results_json <- readChar(file.path(r4$dir, "ari_results.json"),
                           file.info(file.path(r4$dir, "ari_results.json"))$size)
  check("ari_results.json carries ed80 in the extremum object", grepl("\"ed80\"", results_json))
  pred4 <- csv2(r4$dir, "tables/ari_predicted_rr.csv")
  check("predicted_rr table carries an ED80 row on the continuous branch",
        any(grepl("ED80", pred4$point_label %||% character(0))))
  check("predicted_rr table carries the peak/extremum row (SKILL.md's own deliverable promise)",
        any(grepl("peak", pred4$point_label %||% character(0))))

  # -- regression: Crippa & Orsini 2016's own published benchmark on this
  # exact bundled dataset (PMID 27485429 abstract: "10.40 (95% CI 7.48,
  # 13.30) observed for 19.32 mg/day") is reproduced only when knots are
  # placed at the PLAIN quantile (not Hmisc::rcspline.eval()'s small-sample
  # override) -- major fix: drm_knots()'s "pooled" rule.
  ext_row <- pred4[grepl("peak", pred4$point_label %||% character(0)), ]
  check("Crippa & Orsini 2016 benchmark reproduced: peak ~10.39 at dose ~19.30 mg/day (tol 0.05)",
        nrow(ext_row) == 1 && abs(ext_row$pred[1] - 10.3893) < 0.05 && abs(ext_row$dose[1] - 19.2986) < 0.05,
        sprintf("got dose=%s pred=%s", ext_row$dose %||% NA, ext_row$pred %||% NA))

  # -- regression: knot_sensitivity's extremum columns are renamed on the
  # continuous branch (they are a maximum, not a nadir) -- blocker fix.
  ks4 <- csv2(r4$dir, "qc/ari_knot_sensitivity.csv")
  check("continuous knot_sensitivity table uses extremum_dose/extremum_estimate, not nadir_*",
        all(c("extremum_dose", "extremum_estimate") %in% names(ks4)) &&
        !any(c("nadir_dose", "nadir_estimate") %in% names(ks4)))

  # -- regression: ref_dose_sensitivity must NOT exponentiate a mean
  # difference -- ref_dose=0 anchors the estimate at 0, never 1 (blocker
  # fix: expo=FALSE plumbed through ref_dose_sensitivity()).
  rds4 <- csv2(r4$dir, "qc/ari_ref_dose_sensitivity.csv")
  anchor_row <- rds4[rds4$ref_dose == 0 & abs(rds4$dose - 0) < 1e-6, ]
  check("continuous ref_dose_sensitivity anchors at estimate=0 (not 1) for ref_dose=0",
        nrow(anchor_row) == 1 && abs(anchor_row$estimate[1] - 0) < 1e-6,
        sprintf("got estimate=%s", anchor_row$estimate %||% NA))

  # -- regression: footnote must say the CI collapses to a point at (never
  # "widest near") the reference dose (blocker fix: text was backwards).
  rds4_md <- readChar(file.path(r4$dir, "qc", "ari_ref_dose_sensitivity.md"),
                      file.info(file.path(r4$dir, "qc", "ari_ref_dose_sensitivity.md"))$size)
  check("ref_dose_sensitivity footnote correctly says CI collapses at (not 'widest near') the reference dose",
        grepl("collapses to a point CI", rds4_md) && !grepl("widest near", rds4_md))

  # -- regression: DR-10 on the continuous branch must not fabricate k=0 --
  # it is a structural exclusion (major fix).
  qc4 <- qc_text(r4$dir, "ari")
  check("DR-10 on the continuous branch states a structural exclusion, not a fabricated k=0",
        grepl("not defined for the continuous", qc4) && !grepl("k=0 study-level", qc4))

  # -- regression (major fix M-05): DR-01 and DR-08 used to print FALSE
  # statements on the continuous branch -- DR-01 claimed "covariance=\"gl\"
  # (default) or \"h\" was used" (it was "md"), and DR-08 claimed
  # "Heterogeneity I2 is reported as (Q-df)/Q ..." unconditionally even
  # though this run's own linear model is one-stage and reports no I2
  # anywhere. Both are now gated on this run's own outcome_type/proc.
  check("DR-01 on the continuous branch is honest: does not claim gl/h were used",
        grepl("Not applicable.*continuous", qc4) && !grepl("Not triggered: covariance=\"gl\" \\(default\\)", qc4))
  check("DR-08 does not claim '(Q-df)/Q' heterogeneity was reported when this run's linear model is one-stage",
        grepl("Not produced for this run: the primary linear dose-response model was fitted one-stage", qc4))

  # -- regression (blocker fix, build_limitations_draft() wiring): every
  # draft now has a '## Limitations' section, not just ones that trip DR-09.
  check("continuous draft has a '## Limitations' section even with no gof to report",
        grepl("## Limitations", draft))

  # -- regression (major fix M-01, the inverse direction): ari has no
  # dose_label column, so the Methods sensitivity-analyses sentence must NOT
  # claim a dose-assignment sensitivity analysis that was never run, but
  # SHOULD still mention the ones that DID run (ref-dose sensitivity, LOO) --
  # the pre-fix code either over-claimed (unconditional sentence) or,
  # depending on which context fields were wired, silently under-claimed by
  # omitting artefacts that were actually produced.
  check("continuous Methods does not claim a dose-assignment sensitivity analysis (no dose_label supplied)",
        !grepl("dose-assignment sensitivity for open-ended", draft))
  check("continuous Methods DOES mention reference-dose sensitivity and leave-one-out (both actually ran)",
        grepl("reference-dose sensitivity", draft) && grepl("leave-one-study-out", draft))

  # -- regression (major fix M-04): extraction_checks.md/convergence.md are
  # produced on the continuous branch too (GL pseudo-count check correctly
  # not applicable there, since it is a binary-branch-only reconstruction).
  check("output exists: qc/ari_extraction_checks.md", file.exists(file.path(r4$dir, "qc", "ari_extraction_checks.md")))
  check("output exists: qc/ari_convergence.md", file.exists(file.path(r4$dir, "qc", "ari_convergence.md")))
  ext_chk4 <- readChar(file.path(r4$dir, "qc", "ari_extraction_checks.md"),
                       file.info(file.path(r4$dir, "qc", "ari_extraction_checks.md"))$size)
  check("extraction_checks.md correctly states the GL check is not applicable on the continuous branch",
        grepl("Not applicable: this check only runs on the binary branch", ext_chk4))

  # -- regression (results.json): gof is explicitly null for a one-stage
  # primary spline (ari's own nk=3 fit is one-stage on this dataset), never
  # a stale/wrong value.
  check("ari_results.json's gof field is null for a one-stage primary spline",
        grepl("\"gof\":null", gsub("\\s", "", results_json)))

  # -- regression (minor fix): the vpc_by_dose figure's ggsave() call no
  # longer lets simpleLoess's "pseudoinverse used"/"reciprocal condition
  # number 0" warnings print to stderr and make a clean run look broken.
  check("no simpleLoess warnings leak to stderr on the vpc_by_dose figure",
        !grepl("simpleLoess|pseudoinverse used|reciprocal condition number", r4$log))
  check_pngs_opaque(r4$dir, "ari")
}

# ------------------------------ 4b. figure-fixup component checks (in-process) --
# The study-trends-forest header patch and the funnel-caption wrap/margin fix
# are graphics-device code whose visible correctness (header text, caption
# not clipped) cannot be read back out of a PNG by this test suite -- these
# two checks call the actual functions directly (in a throwaway subprocess,
# not the main test's own R session) and inspect the objects/text they
# produce instead of the rendered pixels.
cat("\n4b. Figure fix-up component checks: forest label patch + funnel caption wrap\n")
comp_script <- file.path(tmp, "component_check.R")
writeLines(c(
  'suppressPackageStartupMessages({library(dosresmeta); library(metafor)})',
  sprintf('setwd(%s)', deparse(tmp)),
  sprintf('here <- %s', deparse(dirname(runner))),
  'shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"))',
  'rcs_shared <- normalizePath(file.path(here, "..", "..", "rcs-analysis", "scripts", "rcs_core.R"))',
  'source(rcs_shared); source(file.path(here, "drmeta_core.R"))',
  'source(file.path(shared, "effect_table.R")); source(file.path(shared, "render_md.R"))',
  'source(file.path(shared, "report_engine.R")); source(file.path(shared, "forest.R"))',
  'source(file.path(here, "drmeta_report.R")); .drm_register_templates()',
  '',
  '# -- forest label patch: a preset="subgroup" figure with no group column',
  '# (exactly this module\'s study-trends-forest usage) hardcodes "Subgroup"',
  '# and "P for interaction" -- patch_study_trends_forest_labels() must',
  '# rewrite them to "Study" / "" without erroring.',
  'et_f <- add_effect_rows(NULL, term = c("A 1990", "B 1991", "Overall"), analysis_id = "drm_study_trend",',
  '                        effect_type = "RR", estimate = c(1.1, 0.9, 1.0),',
  '                        ci_low = c(0.9, 0.7, 0.85), ci_high = c(1.3, 1.1, 1.15),',
  '                        n_unweighted = c(NA, NA, 100), weighted = FALSE, validate = FALSE)',
  'fplot <- suppressMessages(forest_plot(et_f, preset = "subgroup", ratio = TRUE, effect_label = "RR (95% CI)",',
  '                                      footnote = "fn", title = "t"))',
  'patched <- patch_study_trends_forest_labels(fplot)',
  'idx <- which(patched$plot$layout$name == "colhead-fg")',
  'labels <- vapply(idx, function(i) as.character(patched$plot$grobs[[i]]$label), character(1))',
  'if ("Subgroup" %in% labels) cat("FAIL: Subgroup label survived patching\\n") else cat("OK: Subgroup label removed\\n")',
  'if ("Study" %in% labels) cat("OK: Study label present\\n") else cat("FAIL: Study label missing\\n")',
  'if ("P for interaction" %in% labels) cat("FAIL: P for interaction label survived patching\\n") else cat("OK: P for interaction label removed\\n")',
  '',
  '# -- funnel caption: must wrap to multiple lines (never one long line that',
  '# overruns an 8-inch-wide device) and must not error under a small/large',
  '# rma fit.',
  'set.seed(1)',
  'fake_rma <- metafor::rma(yi = rnorm(12, -0.02, 0.01), sei = runif(12, 0.005, 0.03), method = "REML")',
  'cap <- fill("drm.funnel_caption", list(unit = "cups/day"))',
  'cap_lines <- strwrap(cap, width = 95)',
  'if (length(cap_lines) >= 2) cat("OK: caption wraps to multiple lines\\n") else cat("FAIL: caption did not wrap\\n")',
  'tf <- tempfile(fileext = ".png")',
  'grDevices::png(tf, width = 1600, height = 1200, res = 200)',
  'ok_draw <- tryCatch({ draw_funnel_with_key(fake_rma, "x"); TRUE },',
  '                    error = function(e) { cat("FAIL: draw_funnel_with_key errored:", conditionMessage(e), "\\n"); FALSE })',
  'grDevices::dev.off()',
  'if (isTRUE(ok_draw)) cat("OK: draw_funnel_with_key ran without error\\n")',
  'unlink(tf)'
), comp_script)
comp_res <- suppressWarnings(system2(rscript, c(shQuote(comp_script)), stdout = TRUE, stderr = TRUE))
comp_txt <- paste(comp_res, collapse = "\n")
check("component: 'Subgroup' header label is removed by the patch", grepl("OK: Subgroup label removed", comp_txt), comp_txt)
check("component: 'Study' header label is present after the patch", grepl("OK: Study label present", comp_txt), comp_txt)
check("component: 'P for interaction' header label is removed by the patch", grepl("OK: P for interaction label removed", comp_txt), comp_txt)
check("component: draw_funnel_with_key() renders without error", grepl("OK: draw_funnel_with_key ran without error", comp_txt), comp_txt)

# ------------------------------ 4c. mixed-proc run (blocker fix B-03, major fix M-09) --
# edgeB: coffee_mort plus 3 synthetic 2-dose-group studies, --proc auto (the
# module's own advertised headline path). This forces the LINEAR trend to
# fit two-stage (25 studies, all with >=1 non-referent dose group) while the
# non-linear SPLINE must fit one-stage (the 3 synthetic studies each have
# only 1 non-referent dose group, fewer than the nk=3 spline's 2 design
# columns) -- exactly the mixed-proc configuration where Methods used to
# simultaneously deny ("... are not produced ...") and Results simultaneously
# report ("Cochran Q=..., I-squared=...%") the SAME statistic, four
# paragraphs apart.
cat("\n4c. Mixed-proc run (linear=2stage, spline=1stage): Methods/Results must never contradict on Q/I2\n")
redb <- run("edgeb", c("--extraction", shQuote(edgeb_csv), "--outcome-type", "binary", "--ref-dose", "0",
                       "--dose-unit", "cups/day", "--per-unit", "1", "--shape", "both", "--knots", "3",
                       "--proc", "auto", "--covariance", "gl", "--prefix", "edb"))
check("edgeB (mixed-proc) run completes", redb$ok, utils::tail(strsplit(redb$log, "\n")[[1]], 5))
if (redb$ok) {
  prov_b <- readLines(file.path(redb$dir, "provenance", "session_info.txt"))
  proc_lin_b <- sub("proc_used_linear: ", "", prov_b[grepl("^proc_used_linear:", prov_b)])
  proc_nl_b <- sub("proc_used_nonlinear: ", "", prov_b[grepl("^proc_used_nonlinear:", prov_b)])
  check("edgeB actually exercises the mixed-proc configuration (linear=2stage, spline=1stage)",
        identical(proc_lin_b, "2stage") && identical(proc_nl_b, "1stage"),
        sprintf("proc_used_linear=%s proc_used_nonlinear=%s", proc_lin_b, proc_nl_b))

  draft_b <- draft_text(redb$dir, "edb")
  check("Methods explicitly distinguishes the two-stage linear trend (has Q/I2) from the one-stage spline (does not)",
        grepl("linear trend was fitted two-stage and its heterogeneity is captured by the Cochran Q", draft_b))
  # The old bug's exact wording: Methods flatly denying Q/I2 exist ("...are
  # not produced (they are defined only for the two-stage model)") while
  # Results, in the SAME draft, reports a numeric Cochran Q. With the fix,
  # that flat denial sentence is only ever used when BOTH models are
  # one-stage (see 4e/run4) -- it must not appear at all in this mixed-proc
  # draft, since the linear model here IS two-stage and does have Q/I2.
  check("Methods never uses the flat 'not produced (defined only for the two-stage model)' denial when the linear model IS two-stage",
        !grepl("Cochran Q\\s+and I-squared are not produced \\(they are defined only for the two-stage model\\)", draft_b))
  check("Results reports a genuine numeric Cochran Q for the two-stage linear trend",
        grepl("Cochran Q=[0-9]", draft_b))

  # -- regression (major fix M-09): model_spec_hash must discriminate
  # edgeB (25 studies, non-linear one-stage) from run1/cof (22 studies,
  # non-linear two-stage) -- they used to collide on the same hash despite
  # being materially different primary analyses.
  hash_b <- sub("model_spec_hash: ", "", prov_b[grepl("^model_spec_hash:", prov_b)])
  if (exists("r2") && isTRUE(r2$ok)) {
    prov_cof <- readLines(file.path(r2$dir, "provenance", "session_info.txt"))
    hash_cof <- sub("model_spec_hash: ", "", prov_cof[grepl("^model_spec_hash:", prov_cof)])
    check("model_spec_hash discriminates a 22-study 2stage-nonlinear run from a 25-study 1stage-nonlinear run",
          !identical(hash_b, hash_cof), sprintf("edgeB=%s cof=%s", hash_b, hash_cof))
  }
}

# ------------------------------ 4d. --subgroups a,b analyses EVERY variable (major fix M-03) --
cat("\n4d. --subgroups area,gender must analyse and report BOTH variables, not just the first\n")
redi <- run("edgei", c("--extraction", shQuote(cof_csv), "--outcome-type", "binary", "--ref-dose", "0",
                       "--dose-unit", "cups/day", "--per-unit", "1", "--shape", "linear", "--proc", "auto",
                       "--covariance", "gl", "--subgroups", "area,gender,nonexistent_col", "--prefix", "edi"))
check("edgeI (--subgroups area,gender,nonexistent_col) run completes", redi$ok, utils::tail(strsplit(redi$log, "\n")[[1]], 5))
if (redi$ok) {
  check("output exists: supplementary/edi_subgroup_metareg_area.csv", file.exists(file.path(redi$dir, "supplementary", "edi_subgroup_metareg_area.csv")))
  check("output exists: supplementary/edi_subgroup_metareg_gender.csv", file.exists(file.path(redi$dir, "supplementary", "edi_subgroup_metareg_gender.csv")))
  draft_i <- draft_text(redi$dir, "edi")
  check("Results reports the generic subgroup meta-regression when no label is supplied", grepl("Subgroup meta-regression by Subgroup", draft_i))
  check("Results also reports the second generic subgroup meta-regression",
        lengths(regmatches(draft_i, gregexpr("Subgroup meta-regression by Subgroup", draft_i))) == 2)
  check("stdout warns about the nonexistent subgroup column instead of silently ignoring it",
        grepl("nonexistent_col.*not found", redi$log) || grepl("subgroup column 'nonexistent_col' not found", redi$log))
  prov_i <- readLines(file.path(redi$dir, "provenance", "session_info.txt"))
  check("provenance/session_info.txt records subgroups_requested (all 3), subgroups_analysed (2), subgroups_skipped (1)",
        any(grepl("^subgroups_requested: area,gender,nonexistent_col$", prov_i)) &&
        any(grepl("^subgroups_analysed: area,gender$", prov_i)) &&
        any(grepl("^subgroups_skipped: nonexistent_col$", prov_i)))
}

# ------------------------------ 4e. --proc 1stage: publication-bias wording + provenance (major fix M-11) --
cat("\n4e. --proc 1stage: Methods must not attribute pub-bias to a two-stage first stage that never ran\n")
re4 <- run("run4", c("--extraction", shQuote(cof_csv), "--outcome-type", "binary", "--ref-dose", "0",
                     "--dose-unit", "cups/day", "--per-unit", "1", "--shape", "both", "--knots", "3",
                     "--proc", "1stage", "--covariance", "gl", "--prefix", "r4s"))
check("--proc 1stage run completes", re4$ok, utils::tail(strsplit(re4$log, "\n")[[1]], 5))
if (re4$ok) {
  draft4 <- draft_text(re4$dir, "r4s")
  check("--proc 1stage Methods does not attribute publication bias to a two-stage first stage that never ran",
        !grepl("from the first stage of the two-stage analysis", draft4))
  check("--proc 1stage Methods pub-bias sentence is grammatical (no doubled 'study-specific linear dose-response slopes')",
        !grepl("dose-response slopes from study-specific linear dose-response slopes", draft4))
  prov4 <- readLines(file.path(re4$dir, "provenance", "session_info.txt"))
  check("spec sec 6.4's required provenance record: publication_bias_model_differs_from_primary=TRUE under --proc 1stage",
        any(grepl("^publication_bias_model_differs_from_primary: TRUE$", prov4)))
}

# ------------------------------ 4f. --knot-values grammar (minor fix) --
cat("\n4f. --knot-values must not leak an ungrammatical slot-filler into Methods prose\n")
redh <- run("edgeh", c("--extraction", shQuote(cof_csv), "--outcome-type", "binary", "--ref-dose", "2",
                       "--dose-unit", "cups/day", "--per-unit", "1", "--shape", "both",
                       "--knot-values", "0,2,6.5", "--ref-dose-candidates", "0,2,4",
                       "--proc", "auto", "--covariance", "gl", "--prefix", "edh"))
check("edgeH (--knot-values) run completes", redh$ok, utils::tail(strsplit(redh$log, "\n")[[1]], 5))
if (redh$ok) {
  draft_h <- draft_text(redh$dir, "edh")
  check("--knot-values Methods reads grammatically ('N user-supplied knots (values ...)'), never the old 'percentiles custom (...)' leak",
        grepl("user-supplied knots \\(values", draft_h) && !grepl("percentiles custom", draft_h))
}

# --------------------------------------------------- 5. required-arg errors ----
cat("\n5. Required-argument guardrails\n")
r5 <- suppressWarnings(system2(rscript, c(shQuote(runner), "--extraction", shQuote(alc_csv),
                                            "--outcome-type", "binary", "--outdir", shQuote(file.path(tmp, "noref"))),
                               stdout = TRUE, stderr = TRUE))
# Tightened to the single documented code (SKILL.md / --help / references/
# extraction-table-schema.md all promise MS_MISSING_REF_DOSE specifically,
# not a generic MS_INVALID_PARAMETER) -- blocker fix: run_drmeta.R's
# required-argument check special-cases --ref-dose.
check("missing --ref-dose is a hard, labelled error (MS_MISSING_REF_DOSE)",
      !is.null(attr(r5, "status")) && attr(r5, "status") != 0 && any(grepl("MS_MISSING_REF_DOSE", r5)) &&
      !any(grepl("MS_INVALID_PARAMETER", r5)))

# corrupt data: duplicate a referent row so one study has two. Matched on the
# DERIVED rr/ci_low/ci_high == 1 (what derive_logrr_se() actually keys its
# is_ref test on), not the source dataset's own 'se' column -- alcohol_crc's
# own referent-row convention is se=NA (P2 sec 7.4), so 'se == 0' silently
# matches nothing here and `which()` drops the NA, producing an all-NA
# appended row instead of an actual duplicate (caught in module testing).
bad <- alc
first_ref_idx <- which(bad$study_id == bad$study_id[1] & bad$rr == 1 & bad$ci_low == 1 & bad$ci_high == 1)[1]
bad <- rbind(bad, bad[first_ref_idx, ])
bad_csv <- file.path(tmp, "alcohol_bad.csv"); utils::write.csv(bad, bad_csv, row.names = FALSE)
r6 <- suppressWarnings(system2(rscript, c(shQuote(runner), "--extraction", shQuote(bad_csv),
                                            "--outcome-type", "binary", "--ref-dose", "0",
                                            "--outdir", shQuote(file.path(tmp, "badref"))),
                               stdout = TRUE, stderr = TRUE))
check("a study with two referent rows is a hard, labelled error (MS_INVALID_REFERENT)",
      !is.null(attr(r6, "status")) && attr(r6, "status") != 0 && any(grepl("MS_INVALID_REFERENT", r6)))

# ------------------------------------------------------------- 6. --spec ----
cat("\n6. --spec spec.yaml path (module-local reader, see run_drmeta.R's own header note)\n")
if (requireNamespace("yaml", quietly = TRUE)) {
  spec_path <- file.path(tmp, "spec.yaml")
  writeLines(c(
    sprintf("data: %s", gsub("\\\\", "/", alc_csv)),
    "drmeta:",
    "  outcome_type: binary", "  ref_dose: 0", "  dose_unit: g/day", "  per_unit: 12",
    "  shape: linear", "  proc: auto", "  covariance: gl",
    sprintf("  outdir: %s", gsub("\\\\", "/", file.path(tmp, "spec_out"))),
    "  prefix: sp"
  ), spec_path)
  old_wd <- getwd(); setwd(tmp)
  res_spec <- suppressWarnings(system2(rscript, c(shQuote(runner), "--spec", "spec.yaml"),
                                       stdout = TRUE, stderr = TRUE))
  setwd(old_wd)
  ok_spec <- is.null(attr(res_spec, "status")) || attr(res_spec, "status") == 0
  check("run via --spec completes", ok_spec, utils::tail(res_spec, 5))
  if (ok_spec) {
    check("--spec run produced the pooled trend table",
          file.exists(file.path(tmp, "spec_out", "tables", "sp_pooled_trend.csv")))
  }
} else {
  cat("  [skip] package 'yaml' not installed -- --spec path not exercised\n")
}

# ------------------------------------------------ D8: decreasing continuous curve --
cat("\nD8. Continuous extremum follows the sign of the curve (response negated)\n")
ari_neg <- ari2; ari_neg$y <- -ari_neg$y
ari_neg_csv <- file.path(tmp, "ari_neg.csv"); utils::write.csv(ari_neg, ari_neg_csv, row.names = FALSE)
r_neg <- run("ari_neg", c("--extraction", shQuote(ari_neg_csv), "--outcome-type", "continuous", "--ref-dose", "0",
                          "--dose-unit", "mg/day", "--shape", "both", "--knots", "3", "--proc", "auto", "--prefix", "arin"))
check("D8: negated-response (decreasing curve) run completes", r_neg$ok, utils::tail(strsplit(r_neg$log, "\n")[[1]], 5))
if (r_neg$ok && r4$ok) {
  draft_n <- draft_text(r_neg$dir, "arin")
  pred_n <- csv2(r_neg$dir, "tables/arin_predicted_rr.csv")
  ext_n <- pred_n[grepl("trough|peak", pred_n$point_label), ]
  ed80_n <- pred_n[grepl("ED80", pred_n$point_label), ]
  pred_p <- csv2(r4$dir, "tables/ari_predicted_rr.csv")
  ext_p <- pred_p[grepl("peak", pred_p$point_label), ]
  check("D8: decreasing curve -> extremum is the MINIMUM (negative), at a non-zero dose, with a non-degenerate CI",
        nrow(ext_n) == 1 && ext_n$pred < 0 && ext_n$dose > 0 && ext_n$ci_high > ext_n$ci_low,
        sprintf("dose=%s pred=%s ci=%s..%s", ext_n$dose %||% NA, ext_n$pred %||% NA, ext_n$ci_low %||% NA, ext_n$ci_high %||% NA))
  check("D8: draft says lowest predicted response / largest decrease (not 'highest ... at 0 mg')",
        grepl("lowest predicted response (largest decrease)", draft_n, fixed = TRUE) && !grepl("highest predicted response", draft_n, fixed = TRUE))
  check("D8: ED80 on the decreasing curve is a non-zero dose",
        nrow(ed80_n) == 1 && ed80_n$dose > 0, sprintf("ed80 dose=%s", ed80_n$dose %||% NA))
  check("D8: mirror symmetry -- negated curve has the same |extremum| and dose as the original (increasing) curve",
        nrow(ext_p) == 1 && nrow(ext_n) == 1 && abs(ext_p$dose - ext_n$dose) < 1e-6 && abs(ext_p$pred + ext_n$pred) < 1e-6)
  check("D8: original increasing curve still reports 'highest predicted response (largest increase)'",
        grepl("highest predicted response (largest increase)", draft_text(r4$dir, "ari"), fixed = TRUE))
}

# ------------------------------------------------------------------ done -----
cat("\n")
# Regression: nothing in this suite may leave a stray Rplots.pdf in the
# launch directory (auto-printed grobs/ggplots in Rscript open the default
# device) -- CONVENTIONS.md's graphics-device-hygiene rule 3.
check("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))

if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
