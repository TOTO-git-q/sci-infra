#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_ps.R end to end and check the invariants
# that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses MatchIt::lalonde (ships with the MatchIt package this module already
# depends on -- no network, no bundled data file, matching assoc-workflow/
# rcs-analysis's convention of using an in-package dataset). lalonde is also
# the exact dataset research/phase2/P2-propensity-score.md's own worked
# experiments used, so several checks below assert this engine reproduces
# THAT report's published reference numbers to a tight tolerance -- not just
# "the run did not crash", but "the run got the same numbers a from-scratch
# re-derivation in the source report got". Exits non-zero if any check
# fails.

suppressPackageStartupMessages({ library(MatchIt) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_ps.R"), mustWork = TRUE)
native_rscript <- normalizePath(file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"), mustWork = TRUE)
tmp <- file.path(tempdir(), "ps_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
n_checked <- 0L
check <- function(label, ok, detail = "") {
  n_checked <<- n_checked + 1L
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
near <- function(x, target, tol) !is.na(x) && abs(x - target) < tol

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------------- data ----
data(lalonde, package = "MatchIt")
csv <- file.path(tmp, "lalonde.csv")
utils::write.csv(lalonde, csv, row.names = FALSE)
cat(sprintf("Test data: MatchIt::lalonde, n = %d (%d treated)\n\n", nrow(lalonde), sum(lalonde$treat)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(native_rscript, c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
jread <- function(dir, prefix) {
  f <- file.path(dir, paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
csv_read <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
draft_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_draft.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
check_png_opaque <- function(path) {
  if (!requireNamespace("png", quietly = TRUE)) {
    cat(sprintf("  [note] png unavailable; opacity check skipped for %s\n", basename(path)))
    return(TRUE)
  }
  image <- tryCatch(png::readPNG(path), error = function(e) NULL)
  if (is.null(image) || length(dim(image)) != 3L) return(FALSE)
  if (dim(image)[3] != 4L) return(TRUE)
  all(image[, , 4] >= 1 - 1e-8)
}

# --------------------------------------------- 1. continuous outcome, ATO ----cat("1. Linear outcome, ATO estimand, all three methods, no --force\n")
r1 <- run("ato", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                   "--model", "linear", "--estimand", "ATO", "--role", "primary",
                   "--confounders", "age,educ,race,married,nodegree,re74,re75", "--prefix", "ps1"))
check("run exits 0", r1$ok, r1$log)

et1 <- tryCatch(csv_read(r1$dir, "tables/ps1_effects_by_method.csv"), error = function(e) NULL)
check("effects_by_method.csv was written", !is.null(et1))
effects_md1 <- file.path(r1$dir, "tables", "ps1_effects_by_method.md")
effects_md1_txt <- if (file.exists(effects_md1)) paste(readLines(effects_md1, warn = FALSE), collapse = " ") else ""
check("reader-facing effect table uses display names and omits schema headers", grepl("Variable", effects_md1_txt, fixed = TRUE) &&
      !grepl("analysis_id", effects_md1_txt, fixed = TRUE) && !grepl("n_unweighted", effects_md1_txt, fixed = TRUE))
if (!is.null(et1)) {
  g <- function(m) et1$estimate[et1$analysis_id == m][1]
  # Reference numbers from P2-propensity-score.md sec 1.2 (its own ps_exp5.R
  # D section), reproduced independently by this smoke test's own from-
  # scratch call into run_ps.R -- not copy-pasted from the same code path.
  check("PSM estimate matches the source report's reference number (1770.60)", near(g("PSM"), 1770.60, 1))
  check("IPTW estimate matches the source report's reference number (224.68)", near(g("IPTW"), 224.68, 1))
  check("Overlap weighting estimate matches the source report's reference number (1242.20)", near(g("Overlap weighting"), 1242.20, 1))
  check("Unadjusted N = 614 (full complete-case set)", et1$n_unweighted[et1$analysis_id == "Unadjusted"][1] == 614)
  check("PSM N = 234 (matched subset, caliper 0.2)", et1$n_unweighted[et1$analysis_id == "PSM"][1] == 234)
  check("PSM row is NOT flagged weighted=TRUE (its variance is cluster-robust, not a weighted model)", !isTRUE(et1$weighted[et1$analysis_id == "PSM"][1]))
  check("IPTW/Overlap rows ARE flagged weighted=TRUE", isTRUE(et1$weighted[et1$analysis_id == "IPTW"][1]) && isTRUE(et1$weighted[et1$analysis_id == "Overlap weighting"][1]))
}

bal1 <- tryCatch(csv_read(r1$dir, "qc/ps1_balance_diagnostics.csv"), error = function(e) NULL)
check("QC balance_diagnostics.csv was written", !is.null(bal1))
baseline1 <- file.path(r1$dir, "tables", "ps1_baseline_characteristics.md")
baseline1_txt <- if (file.exists(baseline1)) paste(readLines(baseline1, warn = FALSE), collapse = " ") else ""
check("reader-facing Table 1 baseline characteristics was written", file.exists(baseline1) && grepl("mean (SD)", baseline1_txt, fixed = TRUE))
check("reader-facing Table 1 is SMD-led and excludes variance-ratio/KS diagnostics", !grepl("variance_ratio", baseline1_txt, fixed = TRUE) && !grepl("| ks |", baseline1_txt, fixed = TRUE))

if (!is.null(bal1)) {
  check("QC balance_diagnostics.csv has smd/variance_ratio/ks columns", all(c("smd", "variance_ratio", "ks") %in% names(bal1)))
  check("QC balance_diagnostics.csv carries NO p-value column (PS-04: P values banned post-match/post-weight)", !any(grepl("^p", names(bal1), ignore.case = TRUE)))
  check("QC balance_diagnostics.csv excludes the PS itself (no 'distance'/'prop.score' row)", !any(bal1$covariate %in% c("distance", "prop.score")))
  ow <- bal1[bal1$method == "Overlap weighting", ]
  check("overlap weighting achieves near-exact balance (max|SMD| < 1e-6)", nrow(ow) > 0 && max(abs(ow$smd)) < 1e-6, sprintf("max|smd|=%.3g", if (nrow(ow)) max(abs(ow$smd)) else NA))
  psm_bal <- bal1[bal1$method == "PSM", ]
  check("PSM's own max|SMD| reproduces the source report's reference number (~0.253)", nrow(psm_bal) > 0 && near(max(abs(psm_bal$smd)), 0.253, 0.01))
}

ov1 <- tryCatch(csv_read(r1$dir, "tables/ps1_overlap_summary.csv"), error = function(e) NULL)
check("overlap_summary.csv was written", !is.null(ov1))

cs1 <- tryCatch(csv_read(r1$dir, "tables/ps1_caliper_sensitivity.csv"), error = function(e) NULL)
check("caliper_sensitivity.csv was written (default ON when psm runs)", !is.null(cs1) && nrow(cs1) == 4)
if (!is.null(cs1)) {
  check("caliper=0.2 row reproduces n_matched=234 (Austin 2011 default)", any(cs1$caliper == 0.2 & cs1$n_matched == 234))
}

for (fig in c("ps_overlap.png", "love_plot.png", "forest_methods.png", "weight_distribution.png")) {
  p <- file.path(r1$dir, "figures", paste0("ps1_", fig))
  check(sprintf("figures/ps1_%s exists and is non-trivial size", fig), file.exists(p) && file.info(p)$size > 1000)
  check(sprintf("figures/ps1_%s has an opaque background", fig), file.exists(p) && check_png_opaque(p))
}

source(file.path(here, "..", "scripts", "ps_core.R"))
weight_plot <- make_weight_distribution_figure(c(1, 1, 0, 0), c(1, 1.2, 0.8, 1.1), c(0.4, 0.6, 0.5, 0.5),
                                                path_png = file.path(tmp, "weight_plot_labels.png"))
weight_layer_labels <- unlist(lapply(weight_plot$layers, function(layer) {
  if (is.null(layer$data$label)) character(0) else as.character(layer$data$label)
}))
check("weight-distribution plot labels the horizontal axis as Weight", identical(weight_plot$labels$x, "Weight"))
check("weight-distribution plot expands ESS in its annotation", any(grepl("Effective sample size", weight_layer_labels, fixed = TRUE)))

check("draft withheld by default (PSM max|SMD|=0.253 and IPTW max|SMD|=0.274 both exceed 0.25 -> PS-BAL blocks)",     grepl("DRAFT WITHHELD", draft_text(r1$dir, "ps1")))

qc1 <- tryCatch(csv_read(r1$dir, "qc/ps1_qc.csv"), error = function(e) NULL)
check("qc.csv was written with the expected columns", !is.null(qc1) && all(c("id", "severity", "triggered", "blocking") %in% names(qc1)))
if (!is.null(qc1)) {
  check("PS-BAL (PSM) triggers and blocks", any(qc1$id == "PS-BAL (PSM)" & qc1$triggered & qc1$blocking))
  check("PS-05 (overlap exact-balance) does not trigger (it passed)", any(qc1$id == "PS-05" & !qc1$triggered))
}

# --------------------------------------------------- 2. same run, --force ----
cat("2. Same analysis, --force -- draft must be produced and cite both methods\n")
r2 <- run("ato_force", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                         "--model", "linear", "--estimand", "ATO", "--role", "primary",
                         "--confounders", "age,educ,race,married,nodegree,re74,re75",
                         "--prefix", "ps2", "--force"))
check("run exits 0", r2$ok, r2$log)
dt2 <- draft_text(r2$dir, "ps2")
check("draft is produced with --force", !grepl("DRAFT WITHHELD", dt2) && nchar(dt2) > 500)
check("draft states the target-population caveat (MUST rule 3)", grepl("do not by themselves indicate a lack of robustness", dt2))
check("target-population caveat is stated once in the draft, not repeated in Results/robustness/legend",
     length(gregexpr("do not by themselves indicate a lack of robustness", dt2, fixed = TRUE)[[1]]) == 1L)
check("draft names the caliper wording exactly (MUST rule 4)", grepl("caliper of 0.2 standard deviations", dt2))

# ----------------------------------------------- 3. hard stops / guardrails --
cat("3. Required-field and covariate-role hard stops\n")
r3a <- run("missing_estimand", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                                 "--model", "linear", "--role", "primary", "--confounders", "age,educ"))
check("missing --estimand is a hard stop with MS_MISSING_ESTIMAND", !r3a$ok && grepl("MS_MISSING_ESTIMAND", r3a$log))

r3b <- run("mediator_overlap", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                                 "--model", "linear", "--estimand", "ATT", "--role", "primary",
                                 "--confounders", "age,educ,married", "--mediators", "married"))
check("a mediator also listed as a confounder is a hard stop with MS_INVALID_PS_COVARIATE", !r3b$ok && grepl("MS_INVALID_PS_COVARIATE", r3b$log))

r3c <- run("non_binary_treatment", c("--data", shQuote(csv), "--treatment", "race", "--outcome", "re78",
                                     "--model", "linear", "--estimand", "ATT", "--role", "primary",
                                     "--confounders", "age,educ"))
check("a non-binary treatment column is a hard stop with MS_INVALID_TREATMENT", !r3c$ok && grepl("MS_INVALID_TREATMENT", r3c$log))

# ------------------------------------------------------------- 4. --spec ----
cat("4. --spec (this module's own YAML reader) reproduces the direct-CLI numbers\n")
spec_path <- file.path(tmp, "ps_spec.yaml")
writeLines(c(
  sprintf("data: %s", csv), "exposure: {var: treat}", "outcome: {var: re78, type: linear}",
  "propensity_score:", "  estimand: ATO", "  role: primary", "  methods: [psm, iptw, overlap]",
  "  ps_model:", "    confounders: [age, educ, race, married, nodegree, re74, re75]",
  "models: {regression_reference: {covars: [age, educ, race, married, nodegree, re74, re75]}}"),
  spec_path)
r4 <- run("spec", c("--spec", shQuote(spec_path), "--no-caliper-sensitivity", "--prefix", "ps4"))
check("run exits 0", r4$ok, r4$log)
et4 <- tryCatch(csv_read(r4$dir, "tables/ps4_effects_by_method.csv"), error = function(e) NULL)
if (!is.null(et1) && !is.null(et4)) {
  check("--spec produces the same PSM point estimate as the direct-CLI run",
       near(et4$estimate[et4$analysis_id == "PSM"][1], et1$estimate[et1$analysis_id == "PSM"][1], 1e-6))
}

# ---------------------------------------------------- 5. binary outcome -----
cat("5. Logistic outcome, ATT estimand, psm+iptw only\n")
lalonde2 <- lalonde
lalonde2$binout <- as.integer(lalonde2$re78 > stats::median(lalonde2$re78))
csv2 <- file.path(tmp, "lalonde_bin.csv")
utils::write.csv(lalonde2, csv2, row.names = FALSE)
r5 <- run("logistic", c("--data", shQuote(csv2), "--treatment", "treat", "--outcome", "binout",
                        "--model", "logistic", "--estimand", "ATT", "--role", "sensitivity",
                        "--methods", "psm,iptw", "--confounders", "age,educ,race,married,nodegree,re74,re75",
                        "--no-caliper-sensitivity", "--prefix", "ps5"))
check("run exits 0", r5$ok, r5$log)
et5 <- tryCatch(csv_read(r5$dir, "tables/ps5_effects_by_method.csv"), error = function(e) NULL)
check("logistic effect_type is OR", !is.null(et5) && all(et5$effect_type == "OR"))
check("logistic estimates are positive (odds ratio scale)", !is.null(et5) && all(et5$estimate > 0, na.rm = TRUE))

# ---------------------------------------- 6. Rplots.pdf leak (CONVENTIONS) ---
cat("6. No Rplots.pdf leaked into the process cwd across every run above\n")
check("no Rplots.pdf in the current working directory", !file.exists(file.path(getwd(), "Rplots.pdf")))
check("no Rplots.pdf in the module's scripts/ directory", !file.exists(file.path(here, "..", "scripts", "Rplots.pdf")))

# ---------------------------- 7. exposure naming in drafted prose (blocker) --
cat("7. Drafted Methods/Results/legend name the exposure, never a bare treatment-level code\n")
# r2 (forced draft, no --labels/--treated-label given): the raw level "1"/"0"
# must always be qualified by the (raw) exposure variable name, never printed
# bare -- see .level_disp() in ps_report.R.
check("draft names the exposure for the treated level ('treat = 1'), not a bare '1'", grepl("the exposure = 1", dt2, fixed = TRUE))
check("draft names the exposure for the control level ('treat = 0'), not a bare '0'", grepl("the exposure = 0", dt2, fixed = TRUE))
check("draft never prints a bare 'classified as 1' (unqualified machine token)", !grepl("classified as 1 ", dt2, fixed = TRUE))
check("draft never prints a bare 'of 1 (versus 0)' figure-legend token", !grepl(" of 1 (versus 0)", dt2, fixed = TRUE))

cat("7b. --labels + --treated-label/--control-label reach Methods/Results/legend and the balance table\n")
r6 <- run("labelled", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                        "--model", "linear", "--estimand", "ATO", "--role", "primary",
                        "--confounders", "age,educ,race,married,nodegree,re74,re75",
                        "--labels", shQuote("age=Age (years);educ=Years of education;race=Race;re74=Earnings 1974;re75=Earnings 1975;treat=Job-training program"),
                        "--treated-label", "Trained", "--control-label", shQuote("Not trained"),
                        "--alpha", "0.10", "--force", "--prefix", "ps6"))
check("run exits 0", r6$ok, r6$log)
dt6 <- draft_text(r6$dir, "ps6")
check("draft uses --treated-label ('Trained'), not a bare level or 'treat = 1'", grepl("Trained", dt6, fixed = TRUE) && !grepl("treat = 1", dt6, fixed = TRUE))
check("draft uses --control-label ('Not trained')", grepl("Not trained", dt6, fixed = TRUE))
check("draft uses the --labels display name for the outcome/covariates ('Age (years)')", grepl("Age (years)", dt6, fixed = TRUE))
bal6 <- readLines(file.path(r6$dir, "tables", "ps6_baseline_characteristics.md"), warn = FALSE)
bal6_txt <- paste(bal6, collapse = " ")
check("balance table (--labels given) shows the display name 'Age (years)', not the raw column 'age'",
     grepl("Age (years)", bal6_txt, fixed = TRUE))
check("balance table's covariate column no longer lists the bare raw name 'age' as its own row",
     !any(grepl("^\\| age \\|", bal6)))
check("baseline Table 1 renders factor levels as parent-label plus readable level, never the raw dummy name",
     grepl("Race: Black", bal6_txt, fixed = TRUE) && !grepl("race_black", bal6_txt, fixed = TRUE))
check("baseline Table 1 contains group summaries and SMD but not long variance-ratio/KS diagnostics",
     grepl("Unadjusted: treated", bal6_txt, fixed = TRUE) && grepl("Unadjusted: SMD", bal6_txt, fixed = TRUE) &&
       !grepl("variance_ratio", bal6_txt, fixed = TRUE) && !grepl("| ks |", bal6_txt, fixed = TRUE))
spec6 <- readLines(file.path(r6$dir, "provenance", "ps6_spec_used.yaml"), warn = FALSE)
spec6_txt <- paste(spec6, collapse = " ")
check("provenance spec_used.yaml records --alpha (minor 14)", grepl("alpha: 0.1000", spec6_txt, fixed = TRUE))
check("provenance spec_used.yaml records --labels (minor 14)", any(grepl("^labels:", spec6)) && grepl("Job-training program", spec6_txt, fixed = TRUE))
check("provenance spec_used.yaml records --treated-label/--control-label", grepl("arm_labels:", spec6_txt, fixed = TRUE) && grepl("Trained", spec6_txt, fixed = TRUE))

# ------------------------- 8. CI text is never hyphen-joined on a negative ---
cat("8. Draft CI text is never hyphen-joined on a negative bound (fmt_ci: 'a to b' instead)\n")
bad_ci_pattern <- "CI -[0-9]+\\.[0-9]+-[0-9]"
check("dt2 has no hyphen-glued negative CI (e.g. 'CI -0.66-0.77', the documented bug)", !grepl(bad_ci_pattern, dt2))
check("dt6 has no hyphen-glued negative CI", !grepl(bad_ci_pattern, dt6))
et6 <- tryCatch(csv_read(r6$dir, "tables/ps6_effects_by_method.csv"), error = function(e) NULL)
if (!is.null(et6) && any(et6$ci_low < 0, na.rm = TRUE)) {
  check("when a row's ci_low is negative, the draft renders it with ' to ' (fmt_ci contract), not a bare hyphen",
       grepl(" to -?[0-9]", dt6) || grepl(" to [0-9]", dt6))
}

# --------------- 9. rounded, reader-facing tables (no raw doubles/sci-not) ---
cat("9. balance/overlap/caliper/trim tables are rounded before rendering (no scientific notation)\n")
.no_scinot <- function(path) {
  if (!file.exists(path)) return(TRUE)
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  !grepl("[0-9]e[+-][0-9]", txt) && !grepl("[0-9]\\.[0-9]{5,}", txt)
}
for (tbl in c("../qc/ps1_balance_diagnostics.md", "ps1_overlap_summary.md", "ps1_caliper_sensitivity.md")) {
  p <- file.path(r1$dir, "tables", tbl)
  check(sprintf("%s has no raw scientific-notation/8-decimal doubles (M11)", tbl), .no_scinot(p))
}

# --------------------- 10. trim-sensitivity table carries max|SMD| (fixed) ---
cat("10. trim_sensitivity table carries the max|SMD| column (build spec Table 5)\n")
r7 <- run("trim", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                    "--model", "linear", "--estimand", "ATE", "--role", "sensitivity",
                    "--methods", "iptw", "--confounders", "age,educ,race,married,nodegree,re74,re75",
                    "--trim", "crump", "--no-caliper-sensitivity",
                    "--prefix", "ps7"))
check("run exits 0", r7$ok, r7$log)
trim7 <- tryCatch(csv_read(r7$dir, "tables/ps7_trim_sensitivity.csv"), error = function(e) NULL)
check("trim_sensitivity.csv was written with 4 rows", !is.null(trim7) && nrow(trim7) == 4)
if (!is.null(trim7)) {
  check("trim_sensitivity.csv carries a max_abs_smd column", "max_abs_smd" %in% names(trim7))
  check("max_abs_smd is populated (not all NA)", "max_abs_smd" %in% names(trim7) && any(!is.na(trim7$max_abs_smd)))
}
check(".no_scinot on trim_sensitivity.md", .no_scinot(file.path(r7$dir, "tables", "ps7_trim_sensitivity.md")))

# ------------------------------- 11. no double negative in the notes column --
cat("11. Effects-table PSM notes column has no double negative ('no replacement=TRUE')\n")
if (!is.null(et1)) {
  psm_notes <- et1$notes[et1$analysis_id == "PSM"][1]
  check("PSM notes say 'replacement=FALSE' plainly, never 'no replacement=TRUE'",
       !is.na(psm_notes) && grepl("replacement=FALSE", psm_notes, fixed = TRUE) && !grepl("no replacement=TRUE", psm_notes, fixed = TRUE),
       psm_notes %||% "NA")
}

# ------------------ 12. --alpha honoured on the PLAIN (non-survey) Cox CI ----
cat("12. --alpha changes the plain-Cox CI width (previously hard-wired to 95%)\n")
set.seed(20250813)
lalonde_cox <- lalonde
lalonde_cox$fu_time <- round(stats::runif(nrow(lalonde_cox), 1, 60), 1)
lalonde_cox$fu_event <- stats::rbinom(nrow(lalonde_cox), 1, 0.4)
csv_cox <- file.path(tmp, "lalonde_cox.csv")
utils::write.csv(lalonde_cox, csv_cox, row.names = FALSE)
cox_args <- c("--data", shQuote(csv_cox), "--treatment", "treat", "--outcome", "fu_event",
             "--time", "fu_time", "--model", "cox", "--estimand", "ATT", "--role", "sensitivity",
             "--methods", "psm", "--confounders", "age,educ,race,married,nodegree,re74,re75",
             "--no-caliper-sensitivity")
r8a <- run("cox_a05", c(cox_args, "--alpha", "0.05", "--prefix", "ps8a"))
r8b <- run("cox_a10", c(cox_args, "--alpha", "0.10", "--prefix", "ps8b"))
check("run exits 0 (alpha=0.05)", r8a$ok, r8a$log)
check("run exits 0 (alpha=0.10)", r8b$ok, r8b$log)
et8a <- tryCatch(csv_read(r8a$dir, "tables/ps8a_effects_by_method.csv"), error = function(e) NULL)
et8b <- tryCatch(csv_read(r8b$dir, "tables/ps8b_effects_by_method.csv"), error = function(e) NULL)
if (!is.null(et8a) && !is.null(et8b)) {
  un_a <- et8a[et8a$analysis_id == "Unadjusted", ]; un_b <- et8b[et8b$analysis_id == "Unadjusted", ]
  check("Cox ci_level column reflects --alpha (0.95 vs 0.90)", near(un_a$ci_level[1], 0.95, 1e-9) && near(un_b$ci_level[1], 0.90, 1e-9))
  check("Cox CI WIDENS at alpha=0.05 vs alpha=0.10 (major: previously identical to 15 digits, hard-wired to summary()$conf.int's 95%)",
       (un_a$ci_high[1] - un_a$ci_low[1]) > (un_b$ci_high[1] - un_b$ci_low[1]),
       sprintf("width(0.05)=%.6f width(0.10)=%.6f", un_a$ci_high[1] - un_a$ci_low[1], un_b$ci_high[1] - un_b$ci_low[1]))
  check("Cox point estimate is unchanged by --alpha (only the interval width changes)",
       near(un_a$estimate[1], un_b$estimate[1], 1e-9))
}

# --- 13. survey + Cox: design-based SE (not naive) and design-t (not qnorm) CI --
cat("13. Direct unit-level check: fit_outcome_effect() survey+Cox uses the DESIGN-BASED SE and design-t critical value (blocker)\n")
# B1 regression: under survey 4.5 / survival 3.8.6, summary(svycoxph()) prints
# BOTH "se(coef)" (NAIVE model-based) and "robust se"; the design-based SE is
# sqrt(diag(vcov(fit))). An earlier version of this check locked in the bug by
# asserting engine SE == se(coef). The correct check is engine SE ==
# sqrt(vcov(svycoxph)[treat, treat]) and != the naive se(coef) when they differ.
ut_ok <- tryCatch({
  suppressPackageStartupMessages({ library(survival); library(survey) })
  shared_dir <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared_dir, "survey_design.R"), local = (ut_env <- new.env()))
  source(file.path(here, "..", "scripts", "ps_core.R"), local = ut_env)
  TRUE
}, error = function(e) { cat(sprintf("  [setup FAILED] %s\n", conditionMessage(e))); FALSE })
if (ut_ok) {
  set.seed(4242)
  n_u <- 400
  synth <- data.frame(
    treat = stats::rbinom(n_u, 1, 0.4),
    fu_time = round(stats::runif(n_u, 1, 60), 1),
    fu_event = stats::rbinom(n_u, 1, 0.4),
    strat = rep(1:8, length.out = n_u),
    psu = rep(1:40, length.out = n_u),
    # B1: non-uniform weights + PSU-blocked rows. With wt = 1 svycoxph's
    # summary() shows no "robust se" and se(coef) happens to equal the
    # design SE, so the old (naive-SE) code could not be told apart.
    wt = round(stats::runif(n_u, 0.3, 3), 3))
  synth$psu <- rep(1:40, each = n_u / 40)
  des_u <- with(ut_env, build_design(synth, weights = "wt", svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE))
  oc_u <- with(ut_env, fit_outcome_effect(synth, "treat", "fu_event", "cox", time_var = "fu_time", svy_design = des_u, alpha = 0.05))
  ref_out <- utils::capture.output(ref_fit <- survey::svycoxph(survival::Surv(fu_time, fu_event) ~ treat, design = des_u))
  s_ref_out <- utils::capture.output(s_ref <- summary(ref_fit))
  se_design <- sqrt(unname(stats::vcov(ref_fit)["treat", "treat"]))
  se_naive_col <- s_ref$coefficients["treat", "se(coef)"]
  check("survey+Cox fixture exercises the bug: summary() carries a 'robust se' column and naive se(coef) != design SE",
       "robust se" %in% colnames(s_ref$coefficients) && abs(se_naive_col - se_design) > 1e-4,
       sprintf("naive=%.6f design=%.6f", se_naive_col, se_design))
  if ("robust se" %in% colnames(s_ref$coefficients)) {
    check("survey+Cox: engine SE == summary()'s 'robust se' column (B1)",
         near(oc_u$se, s_ref$coefficients["treat", "robust se"], 1e-6))
  }
  naive_fit <- survival::coxph(survival::Surv(fu_time, fu_event) ~ treat, data = synth)
  se_ignore_design <- summary(naive_fit)$coefficients["treat", "se(coef)"]
  check("survey+Cox: engine SE == sqrt(vcov(svycoxph)[treat,treat]) (design-based SE; B1)",
       near(oc_u$se, se_design, 1e-6), sprintf("engine se=%.6f sqrt(vcov)=%.6f", oc_u$se, se_design))
  check("survey+Cox: engine SE != naive summary(svycoxph)$coefficients[,'se(coef)'] (B1: old code read the naive column)",
       abs(oc_u$se - se_naive_col) > 1e-6,
       sprintf("engine se=%.6f naive se(coef)=%.6f", oc_u$se, se_naive_col))
  check("survey+Cox: engine SE differs from a coxph fit that ignores strata/PSU entirely (proves the design was actually used, not silently dropped)",
       abs(oc_u$se - se_ignore_design) > 1e-6 || near(se_design, se_ignore_design, 1e-9),
       sprintf("engine se=%.6f design-ignoring coxph se=%.6f", oc_u$se, se_ignore_design))
  design_df_u <- survey::degf(des_u)
  beta_u <- unname(stats::coef(ref_fit)["treat"])
  crit_t <- stats::qt(0.975, df = design_df_u)
  lo_expected <- exp(beta_u - crit_t * se_design)
  check("survey+Cox: CI uses qt(design_df), not qnorm (major)",
       near(oc_u$ci_low, lo_expected, 1e-4), sprintf("engine ci_low=%.6f expected(qt)=%.6f", oc_u$ci_low, lo_expected))
  crit_z <- stats::qnorm(0.975)
  lo_wrong <- exp(beta_u - crit_z * se_design)
  check("survey+Cox: CI does NOT match the qnorm-based (normal-quantile) interval unless design_df happens to be huge",
       !near(oc_u$ci_low, lo_wrong, 1e-4) || near(crit_t, crit_z, 1e-3))
  check("survey+Cox: design_df is recorded (non-NA) on the returned row", is.finite(oc_u$design_df))
  p_expected_u <- 2 * stats::pt(-abs(beta_u / se_design), df = design_df_u)
  check("survey+Cox: P uses the same design-df t and design SE as the CI (B1)",
       near(oc_u$p_value, p_expected_u, 1e-8), sprintf("engine p=%.8f expected=%.8f", oc_u$p_value, p_expected_u))
  # svyglm branch: P from design-df t (not summary.svyglm's df.residual t)
  synth$yl <- synth$fu_time + 3 * synth$treat
  des_u2 <- with(ut_env, build_design(synth, weights = "wt", svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE))
  oc_l <- with(ut_env, fit_outcome_effect(synth, "treat", "yl", "linear", svy_design = des_u2, alpha = 0.05))
  gfit <- survey::svyglm(yl ~ treat, design = des_u2)
  b_l <- unname(stats::coef(gfit)["treat"]); se_l <- sqrt(unname(stats::vcov(gfit)["treat", "treat"]))
  p_l_expected <- 2 * stats::pt(-abs(b_l / se_l), df = survey::degf(des_u2))
  check("survey+svyglm: P uses the design-df t reference (same as the CI; B1)",
       near(oc_l$p_value, p_l_expected, 1e-10), sprintf("engine p=%.10g expected=%.10g", oc_l$p_value, p_l_expected))
} else {
  check("survey+Cox unit-level check could run (ps_core.R sourceable standalone)", FALSE)
}

# ------------------- 14. PS-PAIR fires when primary_method is NULL (major) ---
cat("14. PS-PAIR fires (not silently skipped) when no requested method targets the declared estimand\n")
r9 <- run("pair_null", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                        "--model", "linear", "--estimand", "ATE", "--role", "primary",
                        "--methods", "psm", "--confounders", "age,educ,race,married,nodegree,re74,re75",
                        "--no-caliper-sensitivity", "--prefix", "ps9"))
check("run exits 0", r9$ok, r9$log)
qc9 <- tryCatch(csv_read(r9$dir, "qc/ps9_qc.csv"), error = function(e) NULL)
check("qc.csv contains a PS-PAIR row", !is.null(qc9) && any(qc9$id == "PS-PAIR"))
if (!is.null(qc9)) {
  pspair9 <- qc9[qc9$id == "PS-PAIR", ]
  check("PS-PAIR triggers when --estimand ATE --methods psm (no method targets ATE)", nrow(pspair9) > 0 && isTRUE(pspair9$triggered[1]))
  check("PS-PAIR is blocking (high severity)", nrow(pspair9) > 0 && isTRUE(pspair9$blocking[1]))
}
check("draft withheld because PS-PAIR blocked (no --force)", grepl("DRAFT WITHHELD", draft_text(r9$dir, "ps9")))

# --------------------- 15. complete-case restriction visible (PS-MISS) -------
cat("15. Complete-case restriction is recorded in QC + Methods, not just the console (major)\n")
set.seed(777)
lalonde_miss <- lalonde
drop_idx <- sample(seq_len(nrow(lalonde_miss)), size = round(0.15 * nrow(lalonde_miss)))
lalonde_miss$age[drop_idx] <- NA
csv_miss <- file.path(tmp, "lalonde_miss.csv")
utils::write.csv(lalonde_miss, csv_miss, row.names = FALSE)
r10 <- run("miss", c("--data", shQuote(csv_miss), "--treatment", "treat", "--outcome", "re78",
                     "--model", "linear", "--estimand", "ATT", "--role", "sensitivity",
                     "--methods", "psm", "--confounders", "age,educ,race,married,nodegree,re74,re75",
                     "--no-caliper-sensitivity", "--force", "--prefix", "ps10"))
check("run exits 0", r10$ok, r10$log)
qc10 <- tryCatch(csv_read(r10$dir, "qc/ps10_qc.csv"), error = function(e) NULL)
check("qc.csv contains a PS-MISS row that triggered", !is.null(qc10) && any(qc10$id == "PS-MISS" & qc10$triggered))
dt10 <- draft_text(r10$dir, "ps10")
check("draft Methods states the complete-case exclusion (STROBE item 13)", grepl("excluded under a complete-case approach", dt10, fixed = TRUE))

# ------------- 16. which level is "treated" -- default vs --treated-level ----
cat("16. --treated-level pins the treated arm explicitly; PS-TRTLVL always reports which was chosen (major)\n")
lalonde_lvl <- lalonde
lalonde_lvl$arm <- ifelse(lalonde_lvl$treat == 1, "TreatArm", "CompArm")
csv_lvl <- file.path(tmp, "lalonde_lvl.csv")
utils::write.csv(lalonde_lvl, csv_lvl, row.names = FALSE)
lvl_args <- c("--data", shQuote(csv_lvl), "--treatment", "arm", "--outcome", "re78",
             "--model", "linear", "--estimand", "ATT", "--role", "sensitivity",
             "--methods", "psm", "--confounders", "age,educ,race,married,nodegree,re74,re75",
             "--no-caliper-sensitivity")
r11a <- run("lvl_default", c(lvl_args, "--prefix", "ps11a"))
r11b <- run("lvl_pinned", c(lvl_args, "--treated-level", "CompArm", "--prefix", "ps11b"))
check("run exits 0 (default level)", r11a$ok, r11a$log)
check("run exits 0 (--treated-level CompArm)", r11b$ok, r11b$log)
j11a <- jread(r11a$dir, "ps11a"); j11b <- jread(r11b$dir, "ps11b")
if (!is.null(j11a) && !is.null(j11b)) {
  check("default treated-level picks 'TreatArm' (sort(unique(x))[2]) -- n_treated = 185",
       identical(as.integer(j11a$n_treated), 185L), sprintf("n_treated=%s", j11a$n_treated))
  check("--treated-level CompArm REVERSES which arm counts as treated -- n_treated = 429",
       identical(as.integer(j11b$n_treated), 429L), sprintf("n_treated=%s", j11b$n_treated))
}
qc11b <- tryCatch(csv_read(r11b$dir, "qc/ps11b_qc.csv"), error = function(e) NULL)
check("PS-TRTLVL row present and reports the explicit pin", !is.null(qc11b) && any(qc11b$id == "PS-TRTLVL"))
if (!is.null(qc11b)) {
  trtlvl_msg <- qc11b$message[qc11b$id == "PS-TRTLVL"][1]
  check("PS-TRTLVL message says the level was chosen explicitly via --treated-level",
       grepl("explicitly via --treated-level", trtlvl_msg, fixed = TRUE))
  check("PS-TRTLVL flags that the treated arm is now larger than control (direction-reversal risk)",
       grepl("LARGER than the control arm", trtlvl_msg, fixed = TRUE))
}

# ---------- 17. survey design: PSM weighted=TRUE + design_df; PS-SVY-SMD -----
cat("17. Under a declared survey design: matched-Cox/PSM row is weighted with a recorded design_df; balance footnote + PS-SVY-SMD reference (major)\n")
set.seed(909)
lalonde_svy <- lalonde
lalonde_svy$id <- seq_len(nrow(lalonde_svy))
lalonde_svy$svy_wt <- stats::runif(nrow(lalonde_svy), 0.5, 2)
lalonde_svy$svy_strata <- rep(1:10, length.out = nrow(lalonde_svy))
lalonde_svy$svy_psu <- rep(1:60, length.out = nrow(lalonde_svy))
lalonde_svy$binout <- as.integer(lalonde_svy$re78 > stats::median(lalonde_svy$re78))
csv_svy <- file.path(tmp, "lalonde_svy.csv")
utils::write.csv(lalonde_svy, csv_svy, row.names = FALSE)
r12 <- run("svy", c("--data", shQuote(csv_svy), "--treatment", "treat", "--outcome", "binout",
                    "--model", "logistic", "--estimand", "ATT", "--role", "sensitivity",
                    "--methods", "psm,iptw", "--confounders", "age,educ,race,married,nodegree,re74,re75",
                    "--weights", "svy_wt", "--svy-strata", "svy_strata", "--svy-psu", "svy_psu",
                    "--id", "id", "--no-caliper-sensitivity", "--prefix", "ps12"))
check("run exits 0", r12$ok, r12$log)
et12 <- tryCatch(csv_read(r12$dir, "tables/ps12_effects_by_method.csv"), error = function(e) NULL)
if (!is.null(et12)) {
  psm12 <- et12[et12$analysis_id == "PSM", ]
  check("under a declared survey design, the matched (PSM) row IS flagged weighted=TRUE (M9: point estimate is survey-weighted)",
       nrow(psm12) > 0 && isTRUE(psm12$weighted[1]))
  check("under a declared survey design, the matched (PSM) row has a recorded (non-NA) design_df",
       nrow(psm12) > 0 && is.finite(psm12$design_df[1]))
}
bal12 <- readLines(file.path(r12$dir, "qc", "ps12_balance_diagnostics.md"), warn = FALSE)
bal12_txt <- paste(bal12, collapse = " ")
check("survey balance footnote discloses SURVEY-WEIGHTED SMDs (M8, previously the generic non-survey footnote)",
     grepl("SURVEY-WEIGHTED", bal12_txt, fixed = TRUE))
qc12 <- tryCatch(csv_read(r12$dir, "qc/ps12_qc.csv"), error = function(e) NULL)
check("qc.csv contains PS-SVY-SMD (the PS-weight-only SMD reference, a different estimand from the table)",
     !is.null(qc12) && any(qc12$id == "PS-SVY-SMD"))

# ---- 17b. survey + trim sensitivity keeps the sampling weights/design (B9) --
cat("17b. Under a declared survey design the trim-sensitivity refits combine trimmed PS weights with the sampling weights and use the survey design (B9)
")
r12b <- run("svytrim", c("--data", shQuote(csv_svy), "--treatment", "treat", "--outcome", "re78",
                         "--model", "linear", "--estimand", "ATE", "--role", "sensitivity",
                         "--methods", "iptw", "--confounders", "age,educ,race,married,nodegree,re74,re75",
                         "--weights", "svy_wt", "--svy-strata", "svy_strata", "--svy-psu", "svy_psu",
                         "--id", "id", "--trim", "crump", "--no-caliper-sensitivity", "--prefix", "ps12b"))
check("run exits 0 (survey + trim)", r12b$ok, r12b$log)
trim12b <- tryCatch(csv_read(r12b$dir, "tables/ps12b_trim_sensitivity.csv"), error = function(e) NULL)
if (ut_ok && !is.null(trim12b)) {
  covs12b <- c("age", "educ", "race", "married", "nodegree", "re74", "re75")
  ref12b <- tryCatch(with(ut_env, {
    pr <- prep_ps_data(lalonde_svy, "treat", "re78", NULL, covs12b, weights_col = "svy_wt", id_col = "id")
    pf <- fit_ps_model(pr$data, "treat", covs12b, s_weights_col = "svy_wt")
    kp <- pf$ps >= 0.1 & pf$ps <= 0.9
    d2 <- pf$data_fit[kp, , drop = FALSE]
    rw <- run_weighting(d2, "treat", covs12b, estimand = "ATE", stabilize = FALSE, s_weights_norm = pf$s_weights_norm[kp])
    d2$.w_ref <- rw$weights * pf$s_weights_raw[kp]
    des2 <- build_design(d2, weights = ".w_ref", svy_strata = "svy_strata", svy_psu = "svy_psu", svy_nest = TRUE)
    list(svy = fit_outcome_effect(d2, "treat", "re78", "linear", svy_design = des2, alpha = 0.05),
         ps_only = fit_outcome_effect(d2, "treat", "re78", "linear", weights_vec = rw$weights, alpha = 0.05))
  }), error = function(e) { cat(sprintf("  [reference FAILED] %s
", conditionMessage(e))); NULL })
  crump12b <- trim12b[trim12b$rule == "crump", ]
  check("survey trim (crump) estimate == survey-weighted svyglm reference on the kept rows (B9)",
       !is.null(ref12b) && nrow(crump12b) == 1 && near(crump12b$estimate, ref12b$svy$estimate, 1e-6),
       sprintf("engine=%s reference=%s", crump12b$estimate[1], if (is.null(ref12b)) NA else ref12b$svy$estimate))
  check("survey trim (crump) CI uses the design-df t (matches the survey reference ci_low) (B9)",
       !is.null(ref12b) && nrow(crump12b) == 1 && near(crump12b$ci_low, ref12b$svy$ci_low, 1e-6))
  check("survey trim (crump) estimate is NOT the PS-weight-only estimate that dropped the sampling weights (B9 old behaviour)",
       !is.null(ref12b) && nrow(crump12b) == 1 &&
         (abs(crump12b$estimate - ref12b$ps_only$estimate) > 1e-6 || near(ref12b$svy$estimate, ref12b$ps_only$estimate, 1e-9)))
} else {
  check("survey trim-sensitivity table was written and the unit-level reference could run", FALSE)
}

# ------------------- 18. PS-09 wording is honest about ok vs triggered rows --
cat("18. PS-09's message reads correctly for both [ok] and [triggered] rows, and the PSM reference is a genuinely different estimator\n")
if (!is.null(qc1)) {
  ps09_psm <- qc1$message[qc1$id == "PS-09 (PSM)"][1]
  check("PS-09 (PSM) is present in run 1's qc.csv", !is.na(ps09_psm))
  if (!is.na(ps09_psm)) {
    triggered_psm <- qc1$triggered[qc1$id == "PS-09 (PSM)"][1]
    if (isTRUE(triggered_psm)) {
      check("PS-09 (PSM) [triggered] message says 'flag: outside'", grepl("flag: outside", ps09_psm, fixed = TRUE))
    } else {
      check("PS-09 (PSM) [ok] message does NOT read 'flag outside' (minor: previously misleading on non-triggered rows)",
           grepl("within the expected", ps09_psm, fixed = TRUE) && !grepl("flag outside", ps09_psm, fixed = TRUE))
    }
    m <- regmatches(ps09_psm, regexec("SE = ([0-9.eE+-]+), HC0 reference SE = ([0-9.eE+-]+)", ps09_psm))[[1]]
    if (length(m) == 3) {
      se_val <- as.numeric(m[2]); se_ref_val <- as.numeric(m[3])
      check("PS-09 (PSM) reference SE is a genuinely different estimator, not the same fit compared to itself (major: previously ratio identically 1)",
           !near(se_val, se_ref_val, 1e-9) || is.na(se_val), sprintf("se=%.6g se_ref=%.6g", se_val, se_ref_val))
    }
  }
}

# ------------------- 19. Limitations section auto-inserted (minor 10) --------
cat("19. A Limitations section is auto-inserted when a method's balance is warn/high (minor 10)\n")
check("forced draft (poor PSM/IPTW balance) includes a '## Limitations' section", grepl("## Limitations", dt2, fixed = TRUE))
check("Limitations text names the imbalance explicitly", grepl("Covariate balance after adjustment was not ideal for", dt2, fixed = TRUE))

# ------------- 20. unrecognised flags warn; --aipw is refused, not ignored ---
cat("20. Unknown/mistyped flags warn (never silently ignored); --aipw is refused, not silently accepted\n")
r13 <- run("typo_flag", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                         "--model", "linear", "--estimand", "ATO", "--role", "sensitivity",
                         "--methods", "psm", "--confounders", "age,educ", "--calipers", "0.3",
                         "--no-caliper-sensitivity", "--force", "--prefix", "ps13"))
check("run exits 0 despite the typo'd flag", r13$ok, r13$log)
check("a mistyped flag (--calipers, not --caliper) produces a WARNING naming it", grepl("WARNING: unrecognised flag", r13$log) && grepl("calipers", r13$log))

r14 <- run("aipw", c("--data", shQuote(csv), "--treatment", "treat", "--outcome", "re78",
                    "--model", "linear", "--estimand", "ATO", "--role", "sensitivity",
                    "--methods", "psm", "--confounders", "age,educ", "--aipw"))
check("--aipw is a hard stop (MS_INVALID_PARAMETER), not a silent no-op", !r14$ok && grepl("MS_INVALID_PARAMETER", r14$log) && grepl("aipw", r14$log, ignore.case = TRUE))

# ------------- 21. WP-D1: survey domain analysis, never a design rebuilt on rows ----
cat("21. Survey subpopulation: analysis rows are a DOMAIN of the full design (WP-D1); fails on the old filter-then-svydesign() code\n")
# Fixture: 6 strata x 3 PSUs x 45 rows, sampling weights; x1 is missing for ALL rows
# of PSU 3 in strata 1 and 2 (those strata keep PSUs 1 and 2), so the complete-case
# rows lose a whole PSU in a stratum that keeps others. Rebuilding the design on the
# surviving rows turns a 3-PSU stratum into a 2-PSU one and misstates the SE.
mk_d1 <- function(seed = 31) {
  set.seed(seed)
  d <- expand.grid(rep = 1:45, psu = 1:3, strat = 1:6)
  n <- nrow(d); d$id <- seq_len(n); d$rep <- NULL
  d$x1 <- stats::rnorm(n) + 0.3 * d$strat / 6; d$x2 <- stats::rnorm(n); d$z <- stats::rbinom(n, 1, 0.45)
  d$trt <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.7 * d$x1 + 0.4 * d$x2 + 0.5 * d$z))
  d$y <- 1 + 0.5 * d$trt + 0.8 * d$x1 + 0.3 * d$x2 + 0.4 * d$z + stats::rnorm(n) + 0.3 * d$psu
  d$yb <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.6 * d$trt + 0.5 * d$x1))
  d$tt <- round(stats::rexp(n, 0.1 * exp(0.3 * d$trt + 0.2 * d$x1)) + 0.1, 2)
  d$ev <- stats::rbinom(n, 1, 0.6)
  d$wt <- round(stats::runif(n, 0.5, 3) * (1 + 0.5 * d$strat), 3)
  d$x1[d$strat %in% 1:2 & d$psu == 3] <- NA
  d$x2[sample(n, 20)] <- NA
  d
}
d1 <- mk_d1()
csv_d1 <- file.path(tmp, "d1_fixture.csv"); utils::write.csv(d1, csv_d1, row.names = FALSE)
# Independent reference (no module code): glm PS + MatchIt/WeightIt called directly,
# svydesign() on the FULL data (product weight in the domain, sampling weight outside),
# subset(), svyglm/svycoxph, design-df t interval. old_way = TRUE rebuilds on the rows.
d1_ref <- function(mod, old_way = FALSE) {
  outc <- switch(mod, linear = "y", logistic = "yb", cox = "ev")
  old_opt <- options(survey.lonely.psu = "adjust"); on.exit(options(old_opt), add = TRUE)
  cc <- stats::complete.cases(d1[, c("trt", outc, "x1", "x2", "z", "wt", if (mod == "cox") "tt")])
  dc <- d1[cc, ]; dc$sw_n <- dc$wt / mean(dc$wt)
  dc$ps <- stats::fitted(stats::glm(trt ~ x1 + x2 + z, data = dc, family = stats::binomial, weights = dc$sw_n))
  fit_dom <- function(in_dc, w_dom) {
    ids <- dc$id[in_dc]
    full <- d1; full$.dom <- FALSE; full$.w <- full$wt
    m <- match(ids, full$id); full$.dom[m] <- TRUE; full$.w[m] <- w_dom
    if (old_way) {
      des <- survey::svydesign(ids = ~psu, strata = ~strat, weights = ~.w, nest = TRUE, data = full[m, ])
    } else {
      des <- subset(survey::svydesign(ids = ~psu, strata = ~strat, weights = ~.w, nest = TRUE, data = full), .dom)
    }
    f <- if (mod == "cox") survival::Surv(tt, ev) ~ trt else stats::as.formula(sprintf("%s ~ trt", outc))
    fit <- if (mod == "cox") survey::svycoxph(f, design = des) else
      survey::svyglm(f, design = des, family = switch(mod, linear = stats::gaussian(), logistic = stats::quasibinomial()))
    b <- unname(stats::coef(fit)["trt"]); se <- sqrt(unname(stats::vcov(fit)["trt", "trt"])); df <- survey::degf(des)
    tr <- if (mod == "linear") identity else exp; q <- stats::qt(0.975, df)
    c(est = tr(b), lo = tr(b - q * se), hi = tr(b + q * se), df = df, n = sum(in_dc),
      ev = if (mod == "logistic") sum(dc[[outc]][in_dc] == 1) else NA)
  }
  out <- list()
  w_ate <- suppressWarnings(WeightIt::weightit(trt ~ x1 + x2 + z, data = dc, method = "glm", estimand = "ATE", s.weights = dc$sw_n))
  out$iptw <- fit_dom(rep(TRUE, nrow(dc)), w_ate$weights * dc$wt)
  w_ato <- suppressWarnings(WeightIt::weightit(trt ~ x1 + x2 + z, data = dc, method = "glm", estimand = "ATO", s.weights = dc$sw_n))
  out$overlap <- fit_dom(rep(TRUE, nrow(dc)), w_ato$weights * dc$wt)
  mt <- suppressWarnings(MatchIt::matchit(trt ~ x1 + x2 + z, data = dc, method = "nearest", distance = "glm", link = "linear.logit",
    caliper = 0.2, std.caliper = TRUE, ratio = 1, replace = FALSE, estimand = "ATT", s.weights = "sw_n"))
  md <- MatchIt::match.data(mt); in_m <- dc$id %in% md$id
  out$psm <- fit_dom(in_m, md$weights[match(dc$id[in_m], md$id)] * dc$wt[in_m])
  keep <- dc$ps >= 0.1 & dc$ps <= 0.9; d2 <- dc[keep, ]
  w_tr <- suppressWarnings(WeightIt::weightit(trt ~ x1 + x2 + z, data = d2, method = "glm", estimand = "ATE", s.weights = dc$sw_n[keep]))
  out$crump <- fit_dom(keep, w_tr$weights * d2$wt)
  out
}
d1_args <- function(mod) c("--data", shQuote(csv_d1), "--treatment", "trt", "--outcome", switch(mod, linear = "y", logistic = "yb", cox = "ev"),
  if (mod == "cox") c("--time", "tt"), "--model", mod, "--estimand", "ATE", "--role", "sensitivity", "--confounders", "x1,x2,z",
  "--weights", "wt", "--svy-strata", "strat", "--svy-psu", "psu", "--id", "id", "--force")
ref_lin <- d1_ref("linear"); old_lin <- d1_ref("linear", old_way = TRUE)
check("fixture exposes the defect: filter-then-svydesign() CI differs from the domain CI (IPTW, linear)",
      abs(old_lin$iptw["lo"] - ref_lin$iptw["lo"]) > 1e-3, sprintf("old lo=%.5f domain lo=%.5f", old_lin$iptw["lo"], ref_lin$iptw["lo"]))
r21 <- run("d1_lin", c(d1_args("linear"), "--methods", "psm,iptw,overlap", "--trim", "crump", "--prefix", "d1a"))
check("WP-D1 linear survey run exits 0", r21$ok, r21$log)
e21 <- tryCatch(csv_read(r21$dir, "tables/d1a_effects_by_method.csv"), error = function(e) NULL)
t21 <- tryCatch(csv_read(r21$dir, "tables/d1a_trim_sensitivity.csv"), error = function(e) NULL)
c21 <- tryCatch(csv_read(r21$dir, "tables/d1a_caliper_sensitivity.csv"), error = function(e) NULL)
cmp_row <- function(row, ref, what) {
  check(sprintf("%s: point estimate unchanged and equals the domain reference", what), nrow(row) == 1 && near(row$estimate, ref["est"], 1e-6))
  check(sprintf("%s: CI equals the full-design + subset() reference (not the rebuilt-on-rows design)", what),
        nrow(row) == 1 && near(row$ci_low, ref["lo"], 1e-5) && near(row$ci_high, ref["hi"], 1e-5),
        sprintf("engine %.5f-%.5f reference %.5f-%.5f", row$ci_low[1], row$ci_high[1], ref["lo"], ref["hi"]))
}
if (!is.null(e21) && !is.null(t21) && !is.null(c21)) {
  cmp_row(e21[e21$analysis_id == "IPTW", ], ref_lin$iptw, "linear IPTW")
  cmp_row(e21[e21$analysis_id == "Overlap weighting", ], ref_lin$overlap, "linear overlap weighting")
  cmp_row(e21[e21$analysis_id == "PSM", ], ref_lin$psm, "linear PSM")
  cmp_row(t21[t21$rule == "crump", ], ref_lin$crump, "linear trim (crump)")
  cmp_row(c21[c21$caliper == 0.2, ], ref_lin$psm, "linear caliper-sensitivity row at 0.2")
  check("linear: n_unweighted is the DOMAIN size (complete cases; matched rows for PSM)",
        e21$n_unweighted[e21$analysis_id == "IPTW"] == ref_lin$iptw["n"] && e21$n_unweighted[e21$analysis_id == "PSM"] == ref_lin$psm["n"])
  check("linear: design_df is the domain df (PSUs with domain rows minus strata = 10)",
        all(e21$design_df[e21$analysis_id %in% c("IPTW", "PSM")] == 10))
  check("effect-table notes say the rows are a domain of the full survey design",
        grepl("domain of the full survey design", e21$notes[e21$analysis_id == "PSM"], fixed = TRUE) &&
          grepl("domain of the full survey design", e21$notes[e21$analysis_id == "IPTW"], fixed = TRUE))
} else check("linear survey outputs (effects, trim, caliper) were written", FALSE)
dt21 <- draft_text(r21$dir, "d1a")
check("drafted Methods states the subpopulation (domain) treatment of the analysis rows",
      grepl("treated as a subpopulation of the design built on all sampled rows", dt21, fixed = TRUE))
check("drafted Methods no longer says the design was rebuilt on the matched subset", !grepl("rebuilt on the matched subset", dt21, fixed = TRUE))

ref_log <- d1_ref("logistic")
r22 <- run("d1_log", c(d1_args("logistic"), "--methods", "psm,iptw", "--no-caliper-sensitivity", "--prefix", "d1b"))
check("WP-D1 logistic survey run exits 0", r22$ok, r22$log)
e22 <- tryCatch(csv_read(r22$dir, "tables/d1b_effects_by_method.csv"), error = function(e) NULL)
if (!is.null(e22)) {
  cmp_row(e22[e22$analysis_id == "IPTW", ], ref_log$iptw, "logistic IPTW")
  cmp_row(e22[e22$analysis_id == "PSM", ], ref_log$psm, "logistic PSM")
  check("logistic: n_events counts domain rows only", e22$n_events[e22$analysis_id == "IPTW"] == ref_log$iptw["ev"] &&
          e22$n_events[e22$analysis_id == "PSM"] == ref_log$psm["ev"])
} else check("logistic survey effects table was written", FALSE)
ref_cox <- d1_ref("cox")
r23 <- run("d1_cox", c(d1_args("cox"), "--methods", "psm,iptw,overlap", "--no-caliper-sensitivity", "--prefix", "d1c"))
check("WP-D1 Cox survey run exits 0", r23$ok, r23$log)
e23 <- tryCatch(csv_read(r23$dir, "tables/d1c_effects_by_method.csv"), error = function(e) NULL)
if (!is.null(e23)) {
  cmp_row(e23[e23$analysis_id == "IPTW", ], ref_cox$iptw, "Cox IPTW")
  cmp_row(e23[e23$analysis_id == "Overlap weighting", ], ref_cox$overlap, "Cox overlap weighting")
  cmp_row(e23[e23$analysis_id == "PSM", ], ref_cox$psm, "Cox PSM")
} else check("Cox survey effects table was written", FALSE)

cat("21b. build_ps_domain_design(): unit contract\n")
if (ut_ok) {
  rows_u <- which(stats::complete.cases(d1[, c("x1", "x2")]))
  du <- with(ut_env, build_ps_domain_design(d1, rows_u, d1$wt[rows_u], d1$trt[rows_u], "trt", "wt", "strat", "psu", TRUE))
  check("domain design is a subset of the full design (domain n = analysis rows, dropped rows recorded)",
        nrow(du$variables) == length(rows_u) && identical(attr(du, "ms_provenance"), "subset_of_full") &&
          attr(du, "ms_domain_n_dropped") == nrow(d1) - length(rows_u))
  check("domain design carries the lonely-PSU default attribute", identical(attr(du, "ms_lonely_psu_default"), "adjust"))
  d1_na <- d1; d1_na$wt[1] <- NA
  rows_na <- setdiff(rows_u, 1L)
  du_na <- tryCatch(with(ut_env, build_ps_domain_design(d1_na, rows_na, d1_na$wt[rows_na], d1_na$trt[rows_na], "trt", "wt", "strat", "psu", TRUE)),
                    error = function(e) conditionMessage(e))
  check("an out-of-domain row with a missing sampling weight is dropped before build_design(), not an error",
        inherits(du_na, "survey.design"), if (is.character(du_na)) du_na else "")
  mis <- tryCatch(with(ut_env, build_ps_domain_design(d1, rows_u, d1$wt[rows_u][-1], d1$trt[rows_u], "trt", "wt", "strat", "psu", TRUE)),
                  error = function(e) conditionMessage(e))
  check("misaligned domain weights are refused (MS_MODEL_FAILED)", is.character(mis) && grepl("MS_MODEL_FAILED", mis))
} else check("WP-D1 unit checks could run (ps_core.R sourceable)", FALSE)

check("no Rplots.pdf leaked into the working directory after the survey-domain runs (section 21)", !file.exists(file.path(getwd(), "Rplots.pdf")))

# ------------------------------------------------------------------ result --
cat("\n")
if (length(fails)) {
  cat(sprintf("SMOKE TEST FAILED: %d check(s) failed:\n", length(fails)))
  for (f in fails) cat(sprintf("  - %s\n", f))
  cat(sprintf("PASS %d / FAIL %d\n", n_checked - length(fails), length(fails)))
  quit(status = 1)
} else {
  cat("All checks passed.\n")
  cat(sprintf("PASS %d / FAIL 0\n", n_checked))
  quit(status = 0)
}
