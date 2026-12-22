#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `agreement` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh
# temporary directory outside the repository, and asserts on READER-FACING
# artifacts (the drafted text, the rendered tables, the QC report), not on
# internal objects. Fixtures are the verbatim ones in P3-agreement.md section 8.
#
# Environment-aware by design: neither R library available to this suite has
# all five declared packages (native R has vcd/epiR/psych but not irr or
# episensr; the container has irr/epiR/psych/episensr but not vcd). Every
# route therefore asserts EITHER the scientific result OR the typed
# MS_PACKAGE_MISSING refusal with no scientific artifact left behind -- which
# is exactly the dependency-missing behaviour section 8.7 makes mandatory.
#
# ASCII only on purpose.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
ENGINE <- normalizePath(file.path(here, "..", "scripts", "run_agreement.R"), winslash = "/", mustWork = TRUE)
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  if (isTRUE(cond)) {
    PASS <<- PASS + 1L
    cat(sprintf("  ok   %s\n", what))
  } else {
    FAIL <<- FAIL + 1L
    FAILURES <<- c(FAILURES, what)
    cat(sprintf("  FAIL %s\n", what))
  }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

# NOTE: system2(env = ) is IGNORED on Windows, so the controlled namespace shim
# is set on this process's environment (which the child inherits) and restored
# afterwards. Every CLI argument is shQuote()d because the fixture paths live
# under a temp directory whose name can contain a space.
run_engine <- function(args, shim = NULL, count_drift = NULL) {
  if (!is.null(shim)) {
    prev <- Sys.getenv("MEDSTAT_AGREEMENT_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_AGREEMENT_SIMULATE_MISSING = shim)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_AGREEMENT_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_AGREEMENT_SIMULATE_MISSING = prev)
    }, add = TRUE)
  }
  # AG-18's error path is unreachable from valid input by construction -- that
  # is the point of the check -- so it is exercised through the documented
  # count-drift hook, exactly as the dependency-refusal path is exercised
  # through the namespace shim.
  if (!is.null(count_drift)) {
    prevd <- Sys.getenv("MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT", unset = NA)
    Sys.setenv(MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT = as.character(count_drift))
    on.exit({
      if (is.na(prevd)) Sys.unsetenv("MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT")
      else Sys.setenv(MEDSTAT_AGREEMENT_SIMULATE_COUNT_DRIFT = prevd)
    }, add = TRUE)
  }
  out <- suppressWarnings(system2(RSCRIPT, args = c(shQuote(ENGINE), vapply(args, shQuote, character(1))),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status") %||% 0L
  list(status = as.integer(status), text = paste(out, collapse = "\n"))
}

slurp <- function(path) if (file.exists(path)) paste(readLines(path, warn = FALSE), collapse = "\n") else ""
has <- function(path, pattern, fixed = TRUE) grepl(pattern, slurp(path), fixed = fixed)
missing_pkg <- function(r) grepl("MS_PACKAGE_MISSING", r$text, fixed = TRUE)

# ------------------------------------------------------------- workspace -----
WS <- file.path(tempdir(), sprintf("agreement_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))

pkg_here <- function(pkg) requireNamespace(pkg, quietly = TRUE)
cat(sprintf("packages : vcd=%s epiR=%s irr=%s psych=%s episensr=%s\n",
            pkg_here("vcd"), pkg_here("epiR"), pkg_here("irr"), pkg_here("psych"), pkg_here("episensr")))

# ------------------------------------------------------------- fixtures ------
# P3-agreement.md section 8.1
kappa_paradox <- data.frame(
  patient_id = sprintf("P%03d", 1:100),
  nursing_review = c(rep("No", 91), rep("No", 4), rep("Yes", 4), "Yes"),
  icd_algorithm  = c(rep("No", 91), rep("Yes", 4), rep("No", 4), "Yes"),
  stringsAsFactors = FALSE)
utils::write.csv(kappa_paradox, p("kappa_paradox.csv"), row.names = FALSE)
writeLines(c('nursing_review: "Nursing chart review"',
             'icd_algorithm: "ICD-10 claims algorithm"',
             '"No": "No pressure injury"',
             '"Yes": "Pressure injury"',
             'population: "the inpatient cohort"',
             'measurement: "pressure-injury status"'), p("labels_kappa.yaml"))

# P3-agreement.md section 8.1 with exactly one rating cell removed. This is the
# blocker-1 regression fixture: the wide two-rater route used to complete-case
# this subject in silence, publishing 100 analysed in the machine result against
# 99 in the contingency table, the effect table and the prose.
kappa_na <- kappa_paradox
kappa_na$icd_algorithm[5] <- NA
utils::write.csv(kappa_na, p("kappa_na.csv"), row.names = FALSE)
kappa_blank <- kappa_paradox
kappa_blank$nursing_review[7] <- "   "
utils::write.csv(kappa_blank, p("kappa_blank.csv"), row.names = FALSE)

# P3-agreement.md section 8.2
ordinal_counts <- data.frame(
  reviewer_1 = c("None","None","None","None","Mild","Mild","Mild","Mild",
                 "Moderate","Moderate","Moderate","Moderate","Severe","Severe","Severe","Severe"),
  reviewer_2 = c("None","Mild","Moderate","Severe","None","Mild","Moderate","Severe",
                 "None","Mild","Moderate","Severe","None","Mild","Moderate","Severe"),
  n = c(10L,2L,0L,0L, 2L,12L,3L,0L, 0L,2L,11L,2L, 0L,0L,1L,9L),
  stringsAsFactors = FALSE)
utils::write.csv(ordinal_counts, p("ordinal_counts.csv"), row.names = FALSE)
writeLines(c('reviewer_1: "Reviewer 1"', 'reviewer_2: "Reviewer 2"',
             'None: "None"', 'Mild: "Mild"', 'Moderate: "Moderate"', 'Severe: "Severe"',
             'population: "the endoscopy cohort"',
             'measurement: "mucosal inflammation grade"'), p("labels_ordinal.yaml"))

# P3-agreement.md section 8.3
fleiss_ratings <- data.frame(
  subject_id = sprintf("M%02d", 1:12),
  reviewer_1 = c("A","A","B","B","C","C","A","B","C","A","B","C"),
  reviewer_2 = c("A","A","B","C","C","C","A","B","B","A","B","C"),
  reviewer_3 = c("A","B","B","B","C","C","A","B","C","A","C","C"),
  stringsAsFactors = FALSE)
utils::write.csv(fleiss_ratings, p("fleiss_ratings.csv"), row.names = FALSE)
fleiss_gap <- fleiss_ratings; fleiss_gap$reviewer_2[3] <- NA
utils::write.csv(fleiss_gap, p("fleiss_gap.csv"), row.names = FALSE)
writeLines(c('reviewer_1: "Reviewer 1"', 'reviewer_2: "Reviewer 2"', 'reviewer_3: "Reviewer 3"',
             'A: "Benign"', 'B: "Indeterminate"', 'C: "Malignant"',
             'population: "the biopsy series"',
             'measurement: "lesion category"'), p("labels_fleiss.yaml"))

# P3-agreement.md section 8.4
icc_ratings <- data.frame(
  patient_id = sprintf("I%02d", 1:8),
  reader_1 = c(10,12,8,15,9,11,14,7),
  reader_2 = c(11,12,9,14,9,12,13,8),
  reader_3 = c(10,13,8,15,10,11,14,7))
utils::write.csv(icc_ratings, p("icc_ratings.csv"), row.names = FALSE)
icc_na <- icc_ratings; icc_na$reader_2[4] <- NA
utils::write.csv(icc_na, p("icc_na.csv"), row.names = FALSE)
writeLines(c('reader_1: "Reader 1"', 'reader_2: "Reader 2"', 'reader_3: "Reader 3"',
             'population: "the imaging cohort"',
             'measurement: "the imaging severity score"'), p("labels_icc.yaml"))
writeLines(c("agreement:", "  analysis: icc", "  icc_model: auto", "  same_raters: true",
             "  rater_population: random", "  icc_definition: agreement", "  icc_unit: single",
             "  confidence_level: 0.95"), p("icc_spec.yaml"))

# P3-agreement.md section 8.5
method_pairs <- data.frame(
  patient_id = sprintf("B%02d", 1:12),
  device_a = c(120,132,128,141,135,126,150,118,144,137,129,146),
  device_b = c(122,130,131,143,134,129,154,119,142,140,127,149))
utils::write.csv(method_pairs, p("method_pairs.csv"), row.names = FALSE)
ba_dup <- rbind(method_pairs, method_pairs[1, ])
utils::write.csv(ba_dup, p("method_pairs_dup.csv"), row.names = FALSE)
writeLines(c('device_a: "Oscillometric monitor"', 'device_b: "Auscultatory reference cuff"',
             'population: "the hypertension clinic cohort"',
             'measurement: "systolic blood pressure"'), p("labels_ba.yaml"))

# P3-agreement.md section 8.6
outcome_counts <- data.frame(
  exposure = c("Exposed","Exposed","Unexposed","Unexposed"),
  observed_outcome = c("Case","Non-case","Case","Non-case"),
  n = c(40L,160L,25L,275L), stringsAsFactors = FALSE)
utils::write.csv(outcome_counts, p("outcome_counts.csv"), row.names = FALSE)
validation_counts <- data.frame(
  exposure_stratum = c("All","All","All","All"),
  reference_outcome = c("Case","Case","Non-case","Non-case"),
  observed_outcome = c("Case","Non-case","Case","Non-case"),
  n = c(90L,10L,8L,192L), stringsAsFactors = FALSE)
utils::write.csv(validation_counts, p("validation_counts.csv"), row.names = FALSE)
writeLines(c('exposure: "Second-line antibiotic therapy"',
             'observed_outcome: "Recorded treatment failure"',
             'Exposed: "Treated"', 'Unexposed: "Not treated"',
             'Case: "Treatment failure"', '"Non-case": "No treatment failure"',
             'population: "the hospital antibiotic cohort"',
             'measurement: "treatment failure status"'), p("labels_qba.yaml"))

qba_common <- c("--analysis", "qba", "--input", p("outcome_counts.csv"), "--format", "counts",
                "--exposure-col", "exposure", "--outcome-col", "observed_outcome", "--count-col", "n",
                "--exposed-level", "Exposed", "--unexposed-level", "Unexposed",
                "--case-level", "Case", "--noncase-level", "Non-case",
                "--labels", p("labels_qba.yaml"))

# =========================================================== SCENARIO 1 =======
section("Scenario 1 -- binary kappa paradox fixture (P3 section 8.1)")
r1 <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                   "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                   "--scale", "nominal", "--outdir", p("out1"), "--prefix", "nursing_icd",
                   "--labels", p("labels_kappa.yaml")))
if (missing_pkg(r1)) {
  ok(TRUE, "kappa route refused with a typed MS_PACKAGE_MISSING (vcd absent in this library)")
  ok(!length(list.files(p("out1"))), "no scientific artifact survived the dependency refusal")
} else {
  ok(r1$status == 0L, "run exits 0")
  res <- p("out1", "report", "nursing_icd_results.md")
  stat <- p("out1", "tables", "nursing_icd_agreement_statistics.md")
  cont <- p("out1", "tables", "nursing_icd_contingency.md")
  qcmd <- p("out1", "qc", "nursing_icd_warnings.md")
  ok(has(res, "was 92.0% (92/100)"), "observed agreement is 92.0% (92/100) in the drafted Results")
  ok(has(res, "Cohen's unweighted kappa was 0.16"), "kappa is positive and below 0.20")
  ok(has(res, "The imbalanced marginals met the prespecified medstat kappa-paradox rule"),
     "the exact paradox template appears verbatim")
  ok(has(res, "prevalence index 0.90"), "prevalence index 0.90 is in the paradox sentence")
  ok(has(res, "PABAK was 0.84 and is reported as a sensitivity companion"),
     "PABAK is present and named a sensitivity companion, not a replacement")
  ok(has(qcmd, "AG-07"), "AG-07 fired")
  ok(has(cont, "| No pressure injury | 91 | 4 | 95 |") && has(cont, "| Pressure injury | 4 | 1 | 5 |"),
     "the oriented contingency table is 91/4/4/1 in the declared order")
  ok(has(stat, "vcd::Kappa"), "the kappa row names vcd as the interval engine")
  ok(has(stat, "epiR::epi.kappa"), "the PABAK row names epiR, not vcd")
  ok(has(stat, "Specific agreement, No pressure injury") && has(stat, "Specific agreement, Pressure injury"),
     "both specific-agreement statistics are reported")
  ok(has(p("out1", "tables", "nursing_icd_rater_marginals.md"), "Nursing chart review, n"),
     "rater marginals are reported with labels, not raw column names")
  ok(!grepl("nursing_review|icd_algorithm", slurp(res)), "no raw column name reached the Results draft")
  et <- utils::read.csv(p("out1", "tables", "nursing_icd_effects.csv"), stringsAsFactors = FALSE)
  ok(all(c("term", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high", "n_unweighted",
           "model_spec_hash", "notes") %in% names(et)),
     "the effect table uses the shared schema column names")
  ok(all(et$effect_type %in% c("other", "mean_diff", "RR", "OR")), "effect_type values are in the allowed set")
  ok(length(unique(et$model_spec_hash)) == 1L, "every effect row carries the same estimand hash")
  pabak <- et$estimate[et$term == "PABAK (prevalence-adjusted bias-adjusted kappa)"]
  kap <- et$estimate[et$term == "Cohen's unweighted kappa"]
  ok(length(pabak) == 1 && length(kap) == 1 && pabak > kap, "PABAK exceeds Cohen's kappa on this fixture")
  ok(et$status[et$term == "PABAK (prevalence-adjusted bias-adjusted kappa)"] == "sensitivity",
     "PABAK is status 'sensitivity', never 'primary'")
  png1 <- p("out1", "figures", "nursing_icd_agreement_heatmap.png")
  ok(file.exists(png1) && file.exists(p("out1", "figures", "nursing_icd_agreement_heatmap.pdf")),
     "the heatmap is emitted as both PNG and PDF")
  if (requireNamespace("png", quietly = TRUE) && file.exists(png1)) {
    d <- dim(png::readPNG(png1))
    ok(d[2] >= 1600 && d[1] >= 1200, "the PNG is at least 1600 x 1200")
  }
  js <- slurp(p("out1", "machine", "nursing_icd_results.json"))
  ok(nzchar(js) && !grepl("NaN|Infinity", js), "the machine result has no NaN or Inf")
  ok(!grepl("[A-Za-z]:/", js), "the machine result carries no absolute input path")
}

# ========================================================== SCENARIO 1B =======
# Blocker 1 (gate 2026-08-23): MUST-01 on the wide two-rater kappa route.
# `--missing` accepts only `fail` in v1, so the contract has exactly one legal
# outcome for a missing rating: a typed refusal with nothing left on disk. The
# alternative arm -- counting the incomplete subject and reporting that count
# identically everywhere -- is asserted on the clean run below, because that is
# the number the refusal is protecting.
section("Scenario 1b -- one missing rating on the wide two-rater route (MUST-01)")
r1na <- run_engine(c("--analysis", "kappa", "--input", p("kappa_na.csv"), "--format", "wide",
                     "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                     "--scale", "nominal", "--outdir", p("out1na"), "--prefix", "na_rating",
                     "--labels", p("labels_kappa.yaml")))
ok(r1na$status != 0L, "MUST-01: one missing rating stops the wide two-rater kappa route")
ok(grepl("MS_INVALID_INPUT", r1na$text, fixed = TRUE) && grepl("AG-01", r1na$text, fixed = TRUE),
   "MUST-01: the refusal is the typed MS_INVALID_INPUT / AG-01, not an untyped R error")
ok(grepl("P005", r1na$text, fixed = TRUE) && grepl("icd_algorithm", r1na$text, fixed = TRUE),
   "MUST-01: the refusal names the subject and the rater whose rating is missing")
ok(!grepl("Error in |traceback", r1na$text), "MUST-01: no R traceback reached the operator")
ok(!dir.exists(p("out1na")), "MUST-01: the missing-rating refusal left no output directory behind")
r1bl <- run_engine(c("--analysis", "kappa", "--input", p("kappa_blank.csv"), "--format", "wide",
                     "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                     "--scale", "nominal", "--outdir", p("out1bl"), "--prefix", "blank_rating",
                     "--labels", p("labels_kappa.yaml")))
ok(r1bl$status != 0L && grepl("MS_INVALID_INPUT", r1bl$text, fixed = TRUE),
   "MUST-01: a blank rating cell is refused on the same rule as an NA")
ok(!dir.exists(p("out1bl")), "MUST-01: the blank-rating refusal left no output directory behind")

# The consistency arm: on the clean fixture the analysed count must be ONE
# number wherever a reader can find it -- the machine result, the contingency
# table total, and the drafted prose.
if (!missing_pkg(r1) && dir.exists(p("out1"))) {
  js1 <- jsonlite::fromJSON(p("out1", "machine", "nursing_icd_results.json"))
  n_json <- suppressWarnings(as.integer(js1$input$subjects_or_units_analysed))
  ct1 <- utils::read.csv(p("out1", "tables", "nursing_icd_contingency.csv"),
                         stringsAsFactors = FALSE, check.names = FALSE)
  n_table <- suppressWarnings(as.integer(ct1$Total[nrow(ct1)]))
  prose1 <- gsub("[\r\n]+", " ", slurp(p("out1", "report", "nursing_icd_results.md")))
  m1 <- regmatches(prose1, regexpr("[0-9]+ subjects contributed a complete pair", prose1))
  if (!length(m1)) m1 <- ""
  n_prose <- suppressWarnings(as.integer(sub(" .*$", "", m1)))
  n_json <- if (length(n_json) == 1L) n_json else NA_integer_
  n_table <- if (length(n_table) == 1L) n_table else NA_integer_
  n_prose <- if (length(n_prose) == 1L) n_prose else NA_integer_
  ok(!is.na(n_json) && !is.na(n_table) && !is.na(n_prose),
     "the analysed count is findable in the machine result, the contingency table, and the prose")
  ok(identical(n_json, n_table) && identical(n_table, n_prose),
     sprintf("the three analysed counts are equal (JSON %s, table %s, prose %s)",
             n_json %||% NA, n_table %||% NA, n_prose %||% NA))
  ok(identical(n_json, 100L), "the analysed count on the complete 100-subject fixture is 100")
}

# ========================================================== SCENARIO 1C =======
# Blocker 2 (gate 2026-08-23): AG-18 is the backstop that must catch a
# disagreement in the analysed count no matter where it came from. Its error
# path had no positive test.
section("Scenario 1c -- AG-18 fails when the analysed counts disagree")
if (!missing_pkg(r1)) {
  r1ag <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                       "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                       "--scale", "nominal", "--outdir", p("out1ag"), "--prefix", "drift",
                       "--labels", p("labels_kappa.yaml")),
                     count_drift = 1)
  ok(r1ag$status != 0L, "AG-18: a disagreeing analysed count aborts the run")
  ok(grepl("MS_RELEASE_BLOCKED", r1ag$text, fixed = TRUE) && grepl("AG-18", r1ag$text, fixed = TRUE),
     "AG-18: the abort is the typed MS_RELEASE_BLOCKED naming AG-18")
  ok(grepl("analysed count", r1ag$text, fixed = TRUE),
     "AG-18: the evidence names the analysed-count identity that failed")
  ok(!dir.exists(p("out1ag")), "AG-18: the blocked release left no output directory behind")
  # and the same check must pass, silently, on the same data without the hook
  r1ok <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                       "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                       "--scale", "nominal", "--outdir", p("out1ok"), "--prefix", "nodrift",
                       "--labels", p("labels_kappa.yaml")))
  # qc/*_warnings.md always ends with the full AG-01..AG-18 rule table, so the
  # absence of a FIRED AG-18 row is asserted on the machine-readable twin.
  qc_ok <- if (r1ok$status == 0L && file.exists(p("out1ok", "qc", "nodrift_warnings.csv")))
    utils::read.csv(p("out1ok", "qc", "nodrift_warnings.csv"), stringsAsFactors = FALSE) else NULL
  ok(!is.null(qc_ok) && !any(qc_ok$code == "AG-18"),
     "AG-18 does not fire on the same data when the counts agree")
}
# =========================================================== SCENARIO 2 =======
section("Scenario 2 -- ordinal weighted kappa from counts (P3 section 8.2)")
r2 <- run_engine(c("--analysis", "kappa", "--input", p("ordinal_counts.csv"), "--format", "counts",
                   "--rater-cols", "reviewer_1,reviewer_2", "--count-col", "n",
                   "--scale", "ordinal", "--levels", "None,Mild,Moderate,Severe", "--weights", "both",
                   "--outdir", p("out2"), "--prefix", "mucosa", "--labels", p("labels_ordinal.yaml")))
if (missing_pkg(r2)) {
  ok(TRUE, "ordinal kappa route refused with a typed MS_PACKAGE_MISSING (vcd absent)")
} else {
  ok(r2$status == 0L, "ordinal run exits 0")
  res2 <- p("out2", "report", "mucosa_results.md")
  ok(has(res2, "With categories ordered as None, Mild, Moderate, Severe"),
     "the declared level order appears in the weighted-kappa template")
  et2 <- utils::read.csv(p("out2", "tables", "mucosa_effects.csv"), stringsAsFactors = FALSE)
  lin <- et2$estimate[et2$analysis_id == "kappa_linear"]
  quad <- et2$estimate[et2$analysis_id == "kappa_quadratic"]
  unw <- et2$estimate[et2$analysis_id == "kappa_none"]
  ok(length(lin) == 1 && lin > 0.75 && lin < 0.85, "linear weighted kappa is between 0.75 and 0.85")
  ok(length(quad) == 1 && quad > lin, "quadratic weighted kappa is larger than linear")
  ok(length(unw) == 1 && is.finite(unw), "unweighted kappa is retained as a secondary estimate")
  ok(et2$status[et2$analysis_id == "kappa_linear"] == "primary", "linear weighted kappa is primary")
  ok(et2$status[et2$analysis_id == "kappa_quadratic"] == "sensitivity", "quadratic is a sensitivity companion")
  cont2 <- slurp(p("out2", "tables", "mucosa_contingency.md"))
  ok(regexpr("None", cont2) < regexpr("Mild", cont2) &&
     regexpr("Mild", cont2) < regexpr("Moderate", cont2),
     "the contingency table preserves the declared (not alphabetical) order")
}
# AG-04: omitting --levels on ordinal data must stop
r2b <- run_engine(c("--analysis", "kappa", "--input", p("ordinal_counts.csv"), "--format", "counts",
                    "--rater-cols", "reviewer_1,reviewer_2", "--count-col", "n", "--scale", "ordinal",
                    "--outdir", p("out2b"), "--prefix", "mucosa", "--labels", p("labels_ordinal.yaml")))
ok(r2b$status != 0L && grepl("MS_LEVELS_REQUIRED", r2b$text, fixed = TRUE),
   "AG-04: ordinal data without --levels is refused, never alphabetised")
ok(!dir.exists(p("out2b")), "the refused run left no output directory behind")
# AG-04: weights on nominal data must stop
r2c <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                    "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                    "--scale", "nominal", "--weights", "linear",
                    "--outdir", p("out2c"), "--prefix", "bad", "--labels", p("labels_kappa.yaml")))
ok(r2c$status != 0L && grepl("MS_WEIGHTS_ON_NOMINAL", r2c$text, fixed = TRUE),
   "AG-04: weighted kappa on a nominal scale is refused")

# =========================================================== SCENARIO 3 =======
section("Scenario 3 -- Fleiss multi-rater route (P3 section 8.3)")
r3 <- run_engine(c("--analysis", "kappa", "--input", p("fleiss_ratings.csv"), "--format", "wide",
                   "--id-col", "subject_id", "--rater-cols", "reviewer_1,reviewer_2,reviewer_3",
                   "--scale", "nominal", "--seed", "20260823", "--bootstrap-reps", "300",
                   "--outdir", p("out3"), "--prefix", "lesion", "--labels", p("labels_fleiss.yaml")))
if (missing_pkg(r3)) {
  ok(grepl("'irr'", r3$text, fixed = TRUE), "AG-09/AG-17: the Fleiss refusal names the missing package 'irr'")
  ok(!dir.exists(p("out3")) || !length(list.files(p("out3"))),
     "no scientific result artifact was created when irr is absent")
} else {
  ok(r3$status == 0L, "Fleiss run exits 0")
  res3 <- p("out3", "report", "lesion_results.md")
  ok(has(res3, "Across 3 raters and 12 subjects, Fleiss' kappa was"),
     "the exact Fleiss template appears with the right counts")
  ok(has(res3, "subject-bootstrap 95% CI"), "the Fleiss interval is declared a subject bootstrap")
  ok(has(res3, "does not establish rating validity"), "the Fleiss claim ceiling sentence is present")
  et3 <- utils::read.csv(p("out3", "tables", "lesion_effects.csv"), stringsAsFactors = FALSE)
  v <- et3$estimate[et3$analysis_id == "fleiss_kappa"]
  ok(length(v) == 1 && is.finite(v), "a finite overall Fleiss estimate is produced")
  ok(any(grepl("^fleiss_kappa_[0-9]+$", et3$analysis_id)), "category-specific Fleiss results are reported")
}
# AG-09: a missing rating must stop the Fleiss route rather than drop the subject
r3b <- run_engine(c("--analysis", "kappa", "--input", p("fleiss_gap.csv"), "--format", "wide",
                    "--id-col", "subject_id", "--rater-cols", "reviewer_1,reviewer_2,reviewer_3",
                    "--scale", "nominal", "--seed", "1", "--outdir", p("out3b"), "--prefix", "gap",
                    "--labels", p("labels_fleiss.yaml")))
ok(r3b$status != 0L, "AG-09: a missing rating stops the Fleiss route")
ok(!dir.exists(p("out3b")), "the AG-09 refusal left no output directory behind")
# MUST-03: the declared category scale is part of the estimand on this route too
r3c <- run_engine(c("--analysis", "kappa", "--input", p("fleiss_ratings.csv"), "--format", "wide",
                    "--id-col", "subject_id", "--rater-cols", "reviewer_1,reviewer_2,reviewer_3",
                    "--scale", "nominal", "--levels", "A,B,C", "--seed", "5", "--bootstrap-reps", "100",
                    "--outdir", p("out3c"), "--prefix", "nom", "--labels", p("labels_fleiss.yaml")))
r3d <- run_engine(c("--analysis", "kappa", "--input", p("fleiss_ratings.csv"), "--format", "wide",
                    "--id-col", "subject_id", "--rater-cols", "reviewer_1,reviewer_2,reviewer_3",
                    "--scale", "ordinal", "--levels", "A,B,C", "--seed", "5", "--bootstrap-reps", "100",
                    "--outdir", p("out3d"), "--prefix", "ord", "--labels", p("labels_fleiss.yaml")))
if (r3c$status == 0L && r3d$status == 0L) {
  h3c <- utils::read.csv(p("out3c", "tables", "nom_effects.csv"), stringsAsFactors = FALSE)$model_spec_hash[1]
  h3d <- utils::read.csv(p("out3d", "tables", "ord_effects.csv"), stringsAsFactors = FALSE)$model_spec_hash[1]
  ok(!identical(h3c, h3d),
     "MUST-03: declaring the same Fleiss categories ordinal rather than nominal changes the estimand hash")
}

# =========================================================== SCENARIO 4 =======
section("Scenario 4 -- ICC design gate and unit mapping (P3 section 8.4)")
icc_args <- function(outdir, prefix, extra = character(0)) {
  c("--analysis", "icc", "--input", p("icc_ratings.csv"), "--id-col", "patient_id",
    "--rater-cols", "reader_1,reader_2,reader_3", "--outdir", p(outdir), "--prefix", prefix,
    "--labels", p("labels_icc.yaml"), extra)
}
r4 <- run_engine(icc_args("out4", "imaging",
                          c("--icc-model", "auto", "--same-raters", "true",
                            "--rater-population", "random", "--icc-definition", "agreement",
                            "--icc-unit", "single")))
if (missing_pkg(r4)) {
  ok(TRUE, "ICC route refused with a typed MS_PACKAGE_MISSING (neither irr nor psych available)")
} else {
  ok(r4$status == 0L, "ICC(2,1) run exits 0")
  res4 <- p("out4", "report", "imaging_results.md")
  ok(has(res4, "Reliability was estimated as ICC(2,1)"), "same raters + random + agreement + single maps to ICC(2,1)")
  ok(has(res4, "two-way random-effects model for absolute agreement"), "the semantic wording accompanies the notation")
  ok(has(res4, "8 subjects, 3 raters"), "subject and rater counts are stated")
  ok(has(p("out4", "tables", "imaging_icc.md"), "Koo and Li"), "the Koo and Li bands are named as descriptive conventions")
  et4 <- utils::read.csv(p("out4", "tables", "imaging_effects.csv"), stringsAsFactors = FALSE)
  single <- et4$estimate[et4$term == "ICC(2,1)"]

  r4b <- run_engine(icc_args("out4b", "imaging_avg",
                             c("--icc-model", "auto", "--same-raters", "true",
                               "--rater-population", "random", "--icc-definition", "agreement",
                               "--icc-unit", "average")))
  ok(r4b$status == 0L && has(p("out4b", "report", "imaging_avg_results.md"), "ICC(2,k)"),
     "changing the unit to average maps to ICC(2,k)")
  et4b <- utils::read.csv(p("out4b", "tables", "imaging_avg_effects.csv"), stringsAsFactors = FALSE)
  avg <- et4b$estimate[et4b$term == "ICC(2,k)"]
  ok(length(single) == 1 && length(avg) == 1 && avg > single,
     "the average-measure ICC is larger than the single-measure ICC")
  ok(!identical(slurp(p("out4", "provenance", "imaging_spec.yaml")),
                slurp(p("out4b", "provenance", "imaging_avg_spec.yaml"))),
     "a changed unit changes the recorded estimand")

  r4c <- run_engine(icc_args("out4c", "imaging_fixed",
                             c("--icc-model", "auto", "--same-raters", "true",
                               "--rater-population", "fixed", "--icc-definition", "consistency",
                               "--icc-unit", "single")))
  ok(r4c$status == 0L && has(p("out4c", "report", "imaging_fixed_results.md"), "ICC(3,1)"),
     "same fixed raters + consistency + single maps to ICC(3,1)")

  # --spec round-trip: the YAML block reproduces the CLI run byte for byte
  r4d <- run_engine(c("--spec", p("icc_spec.yaml"), "--input", p("icc_ratings.csv"),
                      "--id-col", "patient_id", "--rater-cols", "reader_1,reader_2,reader_3",
                      "--outdir", p("out4d"), "--prefix", "imaging", "--labels", p("labels_icc.yaml")))
  ok(r4d$status == 0L, "--spec round-trip runs")
  ok(identical(slurp(p("out4", "tables", "imaging_effects.csv")),
               slurp(p("out4d", "tables", "imaging_effects.csv"))),
     "--spec reproduces the CLI run's effect table exactly")
  ok(identical(slurp(p("out4", "report", "imaging_results.md")),
               slurp(p("out4d", "report", "imaging_results.md"))),
     "--spec reproduces the CLI run's Results draft exactly")
  # same seed, different prefix: no cross-run overwrite
  ok(file.exists(p("out4", "tables", "imaging_effects.csv")) &&
     file.exists(p("out4b", "tables", "imaging_avg_effects.csv")),
     "a different prefix writes a separate artifact set")
}
# AG-10: missing rater population
r4e <- run_engine(icc_args("out4e", "amb", c("--icc-model", "auto", "--same-raters", "true",
                                             "--icc-definition", "agreement", "--icc-unit", "single")))
ok(r4e$status != 0L && grepl("MS_ICC_DESIGN_AMBIGUOUS", r4e$text, fixed = TRUE),
   "AG-10: a missing --rater-population fires MS_ICC_DESIGN_AMBIGUOUS")
# AG-10: fixed raters + absolute agreement is the refused shortcut
r4f <- run_engine(icc_args("out4f", "shortcut",
                           c("--icc-model", "auto", "--same-raters", "true",
                             "--rater-population", "fixed", "--icc-definition", "agreement",
                             "--icc-unit", "single")))
ok(r4f$status != 0L && grepl("MS_ICC_DESIGN_AMBIGUOUS", r4f$text, fixed = TRUE),
   "AG-10: fixed raters with an absolute-agreement definition is refused without a rationale")
# AG-11: an NA in the matrix
r4g <- run_engine(c("--analysis", "icc", "--input", p("icc_na.csv"), "--id-col", "patient_id",
                    "--rater-cols", "reader_1,reader_2,reader_3", "--icc-model", "auto",
                    "--same-raters", "true", "--rater-population", "random",
                    "--icc-definition", "agreement", "--icc-unit", "single",
                    "--outdir", p("out4g"), "--prefix", "gap", "--labels", p("labels_icc.yaml")))
ok(r4g$status != 0L && grepl("MS_ICC_NONESTIMABLE", r4g$text, fixed = TRUE),
   "AG-11: a missing rating withholds the ICC instead of deleting the subject")

# =========================================================== SCENARIO 5 =======
section("Scenario 5 -- Bland-Altman with and without clinical limits (P3 section 8.5)")
ba_args <- function(outdir, prefix, extra = character(0)) {
  c("--analysis", "bland-altman", "--input", p("method_pairs.csv"), "--id-col", "patient_id",
    "--method-a-col", "device_a", "--method-b-col", "device_b", "--difference", "b-minus-a",
    "--units", "mmHg", "--outdir", p(outdir), "--prefix", prefix, "--labels", p("labels_ba.yaml"), extra)
}
r5 <- run_engine(ba_args("out5", "device"))
ok(r5$status == 0L, "Bland-Altman run exits 0")
res5 <- p("out5", "report", "device_results.md")
pairs5 <- utils::read.csv(p("out5", "tables", "device_bland_altman_pairs.csv"),
                          stringsAsFactors = FALSE, check.names = FALSE)
ok(all(abs(pairs5$Difference - (method_pairs$device_b - method_pairs$device_a)) < 1e-9),
   "differences equal device_b minus device_a in the declared direction")
ok(all(abs(pairs5$`Pair mean` - (method_pairs$device_a + method_pairs$device_b) / 2) < 1e-9),
   "pair means are correct")
et5 <- utils::read.csv(p("out5", "tables", "device_effects.csv"), stringsAsFactors = FALSE)
bias5 <- et5$estimate[et5$analysis_id == "bland_altman_bias"]
lo5 <- et5$estimate[et5$analysis_id == "bland_altman_loa_lower"]
hi5 <- et5$estimate[et5$analysis_id == "bland_altman_loa_upper"]
ok(length(lo5) && length(hi5) && lo5 < bias5 && bias5 < hi5, "lower limit < bias < upper limit")
ok(all(is.finite(c(et5$ci_low[et5$analysis_id == "bland_altman_bias"],
                   et5$ci_low[et5$analysis_id == "bland_altman_loa_lower"],
                   et5$ci_low[et5$analysis_id == "bland_altman_loa_upper"]))),
   "all three quantities carry a confidence interval")
ok(has(res5, "For differences defined as Auscultatory reference cuff minus Oscillometric monitor"),
   "the drafted direction uses labels and states the direction")
ok(has(res5, "do not establish interchangeability"),
   "the no-limits template blocks an interchangeability claim")
ok(!grepl("(?i)\\b(is|are|was|were)\\s+interchangeable\\b", slurp(res5), perl = TRUE),
   "no affirmative interchangeability claim appears without clinical limits")
ok(has(p("out5", "qc", "device_warnings.md"), "AG-12"), "AG-12 fires when clinical limits are absent")
ok(file.exists(p("out5", "figures", "device_bland_altman.png")) &&
   file.exists(p("out5", "figures", "device_bland_altman.pdf")),
   "the Bland-Altman figure is emitted as PNG and PDF")
ok(has(res5, "the dashed lines are the 95% limits of agreement"),
   "the figure legend names the mean-difference and limit lines")
ok(has(res5, "mmHg"), "the units reach the reader-facing draft")

# AG-18 on a route that needs no optional package, so the backstop is covered
# in every library the suite runs in.
r5ag <- run_engine(ba_args("out5ag", "drift"), count_drift = -1)
ok(r5ag$status != 0L && grepl("MS_RELEASE_BLOCKED", r5ag$text, fixed = TRUE),
   "AG-18: a disagreeing analysed count aborts the Bland-Altman route too")
ok(!dir.exists(p("out5ag")), "AG-18: the blocked Bland-Altman release left no output directory behind")

r5b <- run_engine(ba_args("out6", "device_limits",
                          c("--clinical-limit-lower", "-2", "--clinical-limit-upper", "2")))
ok(r5b$status == 0L, "Bland-Altman with clinical limits exits 0")
res6 <- p("out6", "report", "device_limits_results.md")
ok(has(res6, "Relative to the prespecified acceptable interval of -2.00 to 2.00 mmHg"),
   "the with-limits template names the prespecified interval")
ok(has(res6, "not compatible with the prespecified limits"),
   "the compatibility statement does not claim acceptability when the limits extend beyond the interval")
r5c <- run_engine(c("--analysis", "bland-altman", "--input", p("method_pairs_dup.csv"),
                    "--id-col", "patient_id", "--method-a-col", "device_a", "--method-b-col", "device_b",
                    "--difference", "b-minus-a", "--outdir", p("out6c"), "--prefix", "dup",
                    "--labels", p("labels_ba.yaml")))
ok(r5c$status != 0L && grepl("MS_REPEATED_MEASURES", r5c$text, fixed = TRUE),
   "AG-12: a duplicated subject is refused as a repeated-measures design")
r5d <- run_engine(ba_args("out6d", "onelimit", c("--clinical-limit-lower", "-2")))
ok(r5d$status != 0L, "AG-12: a single clinical limit without its pair is refused")
r5e <- run_engine(c("--analysis", "bland-altman", "--input", p("method_pairs.csv"),
                    "--id-col", "patient_id", "--method-a-col", "device_a", "--method-b-col", "device_b",
                    "--outdir", p("out6e"), "--prefix", "nodir", "--labels", p("labels_ba.yaml")))
ok(r5e$status != 0L && grepl("--difference", r5e$text, fixed = TRUE),
   "the difference direction has no default and must be declared")

# =========================================================== SCENARIO 6 =======
section("Scenario 6 -- outcome-misclassification bias analysis (P3 section 8.6)")
r6 <- run_engine(c(qba_common, "--mode", "deterministic", "--differential", "false",
                   "--se-exposed", "0.9", "--sp-exposed", "0.96",
                   "--outdir", p("out7"), "--prefix", "qba_det"))
if (missing_pkg(r6)) {
  ok(grepl("'episensr'", r6$text, fixed = TRUE), "the QBA refusal names the missing package 'episensr'")
  ok(!dir.exists(p("out7")) || !length(list.files(p("out7"))),
     "no scientific artifact survived the QBA dependency refusal")
} else {
  ok(r6$status == 0L, "deterministic QBA exits 0")
  et6 <- utils::read.csv(p("out7", "tables", "qba_det_effects.csv"), stringsAsFactors = FALSE)
  obs_rr <- et6$estimate[et6$analysis_id == "qba_observed_rr"]
  ok(length(obs_rr) == 1 && abs(obs_rr - 2.4) < 1e-9, "the observed risk ratio is exactly 2.4")
  ok(any(et6$effect_type == "RR") && any(et6$effect_type == "OR"),
     "both the risk ratio and the odds ratio are retained")
  scen <- utils::read.csv(p("out7", "tables", "qba_det_qba_scenarios.csv"),
                          stringsAsFactors = FALSE, check.names = FALSE)
  ok(all(c("Sensitivity, exposed", "Sensitivity, unexposed",
           "Specificity, exposed", "Specificity, unexposed") == names(scen)[3:6]),
     "the four parameters appear in the required exposed/unexposed order")
  ok(scen$`Sensitivity, exposed`[2] == scen$`Sensitivity, unexposed`[2],
     "a nondifferential analysis repeats the same sensitivity across strata")
  res7 <- p("out7", "report", "qba_det_results.md")
  ok(has(res7, "Under the specified nondifferential outcome-misclassification assumptions"),
     "the exact QBA template opening appears")
  ok(has(res7, "not an estimate known to be the true effect"),
     "the conditional claim ceiling is stated")
  ok(has(res7, "a single deterministic scenario carries no interval, so none is reported"),
     "no interval is fabricated from point sensitivity and specificity values")
  ok(has(p("out7", "report", "qba_det_methods.md"), "episensr"), "the Methods draft names the engine")
  ok(!grepl("misclassification\\(", slurp(p("out7", "report", "qba_det_methods.md"))),
     "the unexported episensr::misclassification API is never mentioned")

  r6b <- run_engine(c(qba_common, "--mode", "probabilistic", "--differential", "false",
                      "--validation", p("validation_counts.csv"), "--simulations", "2000",
                      "--seed", "20260822", "--outdir", p("out8"), "--prefix", "qba_prob"))
  ok(r6b$status == 0L, "probabilistic QBA exits 0")
  sim <- slurp(p("out8", "tables", "qba_prob_qba_simulation_summary.md"))
  ok(grepl("Beta(91, 11)", sim, fixed = TRUE) && grepl("Beta(193, 9)", sim, fixed = TRUE),
     "the Beta parameters derived from the validation counts are recorded")
  ok(grepl("seed 20260822", sim, fixed = TRUE), "the seed is recorded with the simulation summary")
  ok(grepl("were retained and", sim, fixed = TRUE), "retained and discarded draw counts are recorded")
  ok(has(p("out8", "report", "qba_prob_results.md"), "95% simulation interval"),
     "the interval is labelled a simulation interval, not a confidence interval")
  # same seed twice must give identical numeric artifacts
  r6c <- run_engine(c(qba_common, "--mode", "probabilistic", "--differential", "false",
                      "--validation", p("validation_counts.csv"), "--simulations", "2000",
                      "--seed", "20260822", "--outdir", p("out8c"), "--prefix", "qba_prob"))
  ok(r6c$status == 0L &&
     identical(slurp(p("out8", "tables", "qba_prob_effects.csv")),
               slurp(p("out8c", "tables", "qba_prob_effects.csv"))),
     "rerunning with the same seed reproduces identical numeric artifacts")

  # AG-15: an extreme scenario with non-positive corrected cells is withheld
  r6d <- run_engine(c(qba_common, "--mode", "deterministic", "--differential", "false",
                      "--se-exposed", "0.55", "--sp-exposed", "0.55",
                      "--outdir", p("outB"), "--prefix", "withheld"))
  ok(r6d$status == 0L && has(p("outB", "qc", "withheld_warnings.md"), "AG-15"),
     "AG-15: a non-positive corrected cell fires the guardrail")
  ok(has(p("outB", "tables", "withheld_qba_scenarios.md"), "withheld"),
     "the invalid scenario is withheld rather than rescued")
  ok(!grepl("0.5 correction|continuity correction was applied",
            slurp(p("outB", "tables", "withheld_qba_scenarios.md"))),
     "no continuity correction is applied to the withheld scenario")
}
# AG-14: Se + Sp <= 1
r6e <- run_engine(c(qba_common, "--mode", "deterministic", "--differential", "false",
                    "--se-exposed", "0.4", "--sp-exposed", "0.5",
                    "--outdir", p("outA"), "--prefix", "bad"))
ok(r6e$status != 0L && grepl("MS_QBA_PARAMETER", r6e$text, fixed = TRUE),
   "AG-14: Se = 0.4 with Sp = 0.5 is refused")
ok(!dir.exists(p("outA")), "the AG-14 refusal left no output directory behind")
# probabilistic claims cannot be built from point values alone
r6f <- run_engine(c(qba_common, "--mode", "probabilistic", "--differential", "false",
                    "--se-exposed", "0.9", "--sp-exposed", "0.96", "--seed", "1",
                    "--outdir", p("outF"), "--prefix", "nodist"))
ok(r6f$status != 0L && grepl("No substitute estimand or silent data deletion was used", r6f$text, fixed = TRUE),
   "the typed-refusal template is used when only point values are available")
# only 'none' is an accepted continuity correction
r6g <- run_engine(c(qba_common, "--mode", "deterministic", "--differential", "false",
                    "--se-exposed", "0.9", "--sp-exposed", "0.96",
                    "--continuity-correction", "0.5",
                    "--outdir", p("outG"), "--prefix", "cc"))
ok(r6g$status != 0L, "any continuity correction other than 'none' is refused")

# ---- audit 2026-10 regressions (E1, E2, E11, E13) ----
section("Scenario 6b -- validation orientation and differential strata (audit E1/E2)")
# E1: the case level is "Yes" (sorts AFTER "No"); the old engine guessed the
# alphabetically first level as the case and swapped Se and Sp.
utils::write.csv(data.frame(exposure = c("Exposed","Exposed","Unexposed","Unexposed"),
                            observed_outcome = c("Yes","No","Yes","No"),
                            n = c(40L,160L,25L,275L)), p("outcome_yes.csv"), row.names = FALSE)
utils::write.csv(data.frame(reference_outcome = c("Yes","Yes","No","No"),
                            observed_outcome = c("Yes","No","Yes","No"),
                            n = c(90L,10L,8L,192L)), p("validation_yes.csv"), row.names = FALSE)
writeLines(c('exposure: "Second-line antibiotic therapy"',
             'observed_outcome: "Recorded treatment failure"',
             'Exposed: "Treated"', 'Unexposed: "Not treated"',
             '"Yes": "Treatment failure"', '"No": "No treatment failure"',
             'population: "the hospital antibiotic cohort"',
             'measurement: "treatment failure status"'), p("labels_qba_yes.yaml"))
qba_yes <- c("--analysis", "qba", "--input", p("outcome_yes.csv"), "--format", "counts",
             "--exposure-col", "exposure", "--outcome-col", "observed_outcome", "--count-col", "n",
             "--exposed-level", "Exposed", "--unexposed-level", "Unexposed",
             "--case-level", "Yes", "--noncase-level", "No", "--labels", p("labels_qba_yes.yaml"))
r6h <- run_engine(c(qba_yes, "--mode", "probabilistic", "--differential", "false",
                    "--validation", p("validation_yes.csv"), "--simulations", "500",
                    "--seed", "11", "--outdir", p("outE1"), "--prefix", "yes"))
if (!missing_pkg(r6h)) {
  simy <- slurp(p("outE1", "tables", "yes_qba_simulation_summary.md"))
  ok(r6h$status == 0L && grepl("Sensitivity was drawn from Beta(91, 11)", simy, fixed = TRUE) &&
       grepl("specificity from Beta(193, 9)", simy, fixed = TRUE),
     "E1: with --case-level Yes, TP=90 FN=10 FP=8 TN=192 give Se Beta(91, 11) and Sp Beta(193, 9)")
  # the validation file's levels must equal the declared outcome levels
  r6i <- run_engine(c(qba_yes, "--mode", "probabilistic", "--differential", "false",
                      "--validation", p("validation_counts.csv"), "--simulations", "500",
                      "--seed", "11", "--outdir", p("outE1b"), "--prefix", "mism"))
  ok(r6i$status != 0L && grepl("MS_LEVEL_MISMATCH", r6i$text, fixed = TRUE),
     "E1: validation levels that differ from --case-level/--noncase-level are refused")
  ok(!dir.exists(p("outE1b")), "E1: the level-mismatch refusal left no output directory behind")

  # E2: stratified validation written UNEXPOSED FIRST; strata must be bound by
  # value, and the differential probabilistic route must not crash on
  # episensr's corr_se/corr_sp requirement.
  utils::write.csv(data.frame(
    exposure_stratum = c(rep("Unexposed", 4), rep("Exposed", 4)),
    reference_outcome = rep(c("Yes","Yes","No","No"), 2),
    observed_outcome = rep(c("Yes","No","Yes","No"), 2),
    n = c(70L,30L,4L,196L, 90L,10L,8L,192L)), p("validation_strat.csv"), row.names = FALSE)
  r6j <- run_engine(c(qba_yes, "--mode", "probabilistic", "--differential", "true",
                      "--validation", p("validation_strat.csv"), "--simulations", "500",
                      "--seed", "12", "--outdir", p("outE2"), "--prefix", "diff"))
  ok(r6j$status == 0L, "E2a: a differential probabilistic QBA exits 0 (corr_se/corr_sp supplied)")
  simd <- slurp(p("outE2", "tables", "diff_qba_simulation_summary.md"))
  ok(grepl("Sensitivity was drawn from Beta(91, 11)", simd, fixed = TRUE) &&
       grepl("Beta(71, 31) and Beta(197, 5) among the unexposed", simd, fixed = TRUE),
     "E2b: the exposed priors come from the 'Exposed' stratum even though it is listed second")
  ok(has(p("outE2", "report", "diff_methods.md"), "independent Se/Sp draws between exposure strata"),
     "E2a: the Methods draft discloses independent Se/Sp draws between exposure strata")
  r6k <- run_engine(c(qba_yes, "--mode", "deterministic", "--differential", "true",
                      "--validation", p("validation_strat.csv"),
                      "--outdir", p("outE2b"), "--prefix", "ddet"))
  scd <- utils::read.csv(p("outE2b", "tables", "ddet_qba_scenarios.csv"), stringsAsFactors = FALSE,
                         check.names = FALSE)
  ok(r6k$status == 0L && abs(scd$`Sensitivity, exposed`[2] - 0.9) < 1e-9 &&
       abs(scd$`Sensitivity, unexposed`[2] - 0.7) < 1e-9,
     "E2b: deterministic differential QBA takes each stratum's point values by exposure level")
  utils::write.csv(data.frame(
    exposure_stratum = c(rep("Group A", 4), rep("Group B", 4)),
    reference_outcome = rep(c("Yes","Yes","No","No"), 2),
    observed_outcome = rep(c("Yes","No","Yes","No"), 2),
    n = c(70L,30L,4L,196L, 90L,10L,8L,192L)), p("validation_badstrat.csv"), row.names = FALSE)
  r6l <- run_engine(c(qba_yes, "--mode", "probabilistic", "--differential", "true",
                      "--validation", p("validation_badstrat.csv"), "--simulations", "500",
                      "--seed", "12", "--outdir", p("outE2c"), "--prefix", "bad"))
  ok(r6l$status != 0L && grepl("MS_LEVEL_MISMATCH", r6l$text, fixed = TRUE),
     "E2b: strata that do not match the declared exposure levels are refused")
  r6m <- run_engine(c(qba_yes, "--mode", "probabilistic", "--differential", "true",
                      "--validation", p("validation_strat.csv"), "--simulations", "500",
                      "--corr-se", "1", "--seed", "12", "--outdir", p("outE2d"), "--prefix", "bad"))
  ok(r6m$status != 0L && grepl("MS_INVALID_PARAMETER", r6m$text, fixed = TRUE),
     "E2a: a correlation outside [0, 1) is refused with a typed error")
}

section("Scenario 6c -- kappa P value label and long-format gaps (audit E11/E13)")
if (!missing_pkg(r1)) {
  js_e11 <- jsonlite::fromJSON(p("out1", "machine", "nursing_icd_results.json"), simplifyVector = FALSE)
  coefs <- js_e11$results$coefficients
  if (is.null(coefs)) coefs <- js_e11$coefficients
  pm <- vapply(coefs, function(r) r$p_value_method %||% "", character(1))
  ok(length(pm) > 0 && all(grepl("non-null asymptotic SE", pm, fixed = TRUE)),
     "E11: the kappa P value is labelled as a Wald test on the non-null SE in results.json")
}
long_blank <- data.frame(patient_id = rep(sprintf("L%02d", 1:6), each = 2),
                         rater = rep(c("r1", "r2"), 6),
                         rating = c("Yes","Yes","No","No","Yes","No","No","","Yes","Yes","No","No"),
                         stringsAsFactors = FALSE)
utils::write.csv(long_blank, p("long_blank.csv"), row.names = FALSE)
writeLines(c('r1: "Reader one"', 'r2: "Reader two"', '"No": "Negative"', '"Yes": "Positive"',
             'population: "the reading study"', 'measurement: "test status"'), p("labels_long.yaml"))
r6n <- run_engine(c("--analysis", "kappa", "--input", p("long_blank.csv"), "--format", "long",
                    "--id-col", "patient_id", "--rater-col", "rater", "--rating-col", "rating",
                    "--rater-cols", "r1,r2", "--outdir", p("outE13"), "--prefix", "lb",
                    "--labels", p("labels_long.yaml")))
ok(r6n$status != 0L && grepl("MS_INVALID_INPUT", r6n$text, fixed = TRUE) && grepl("AG-01", r6n$text, fixed = TRUE),
   "E13: a blank long-format rating is refused with the typed AG-01 error")
ok(!dir.exists(p("outE13")), "E13: the long-format blank-rating refusal left no output directory behind")

# =========================================================== SCENARIO 7 =======
section("Scenario 7 -- contract, labels, and CLI hygiene")
r7a <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                    "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                    "--outdir", p("out7a"), "--prefix", "nolabels"))
ok(r7a$status != 0L && grepl("MS_LABEL_MISSING", r7a$text, fixed = TRUE),
   "AG-03: --labels is mandatory")
writeLines(c('nursing_review: "Nursing chart review"',
             'population: "the inpatient cohort"'), p("labels_partial.yaml"))
r7b <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                    "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                    "--outdir", p("out7b"), "--prefix", "partial", "--labels", p("labels_partial.yaml")))
ok(r7b$status != 0L && grepl("MS_LABEL_MISSING", r7b$text, fixed = TRUE),
   "AG-03: an incomplete label map stops the run before computation")
ok(!dir.exists(p("out7b")), "the incomplete-label refusal produced no artifacts")
r7c <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--nonsense", "1",
                    "--outdir", p("out7c"), "--prefix", "x", "--labels", p("labels_kappa.yaml")))
ok(r7c$status != 0L && grepl("MS_UNKNOWN_OPTION", r7c$text, fixed = TRUE), "an unknown option is rejected")
r7d <- run_engine(c("--analysis", "kappa", "--analysis", "icc", "--input", p("kappa_paradox.csv"),
                    "--outdir", p("out7d"), "--prefix", "x", "--labels", p("labels_kappa.yaml")))
ok(r7d$status != 0L && grepl("MS_DUPLICATE_OPTION", r7d$text, fixed = TRUE), "a duplicated option is rejected")
r7e <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                    "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                    "--outdir", p("out7e"), "--prefix", "bad prefix", "--labels", p("labels_kappa.yaml")))
ok(r7e$status != 0L, "an unsafe --prefix is rejected")
r7f <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                    "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                    "--missing", "drop", "--outdir", p("out7f"), "--prefix", "x",
                    "--labels", p("labels_kappa.yaml")))
ok(r7f$status != 0L, "--missing accepts only 'fail'")
r7g <- run_engine(c("--help"))
ok(r7g$status == 0L && grepl("--analysis", r7g$text, fixed = TRUE), "--help prints the option list and exits 0")

# controlled namespace shim -- the dependency-refusal path is exercised even
# when every package is installed (P3-agreement.md section 8.7)
r7h <- run_engine(c("--analysis", "kappa", "--input", p("kappa_paradox.csv"), "--format", "wide",
                    "--id-col", "patient_id", "--rater-cols", "nursing_review,icd_algorithm",
                    "--scale", "nominal", "--outdir", p("out7h"), "--prefix", "shim",
                    "--labels", p("labels_kappa.yaml")),
                  shim = "vcd")
ok(r7h$status != 0L && grepl("MS_PACKAGE_MISSING", r7h$text, fixed = TRUE) &&
   grepl("'vcd'", r7h$text, fixed = TRUE),
   "AG-17: the namespace shim reproduces the missing-vcd refusal")
ok(!dir.exists(p("out7h")), "the shimmed dependency refusal left nothing behind")
r7i <- run_engine(c("--analysis", "qba", "--input", p("outcome_counts.csv"), "--format", "counts",
                    "--exposure-col", "exposure", "--outcome-col", "observed_outcome", "--count-col", "n",
                    "--exposed-level", "Exposed", "--unexposed-level", "Unexposed",
                    "--case-level", "Case", "--noncase-level", "Non-case",
                    "--mode", "deterministic", "--differential", "false",
                    "--se-exposed", "0.9", "--sp-exposed", "0.96",
                    "--outdir", p("out7i"), "--prefix", "shimq", "--labels", p("labels_qba.yaml")),
                  shim = "episensr")
ok(r7i$status != 0L && grepl("'episensr'", r7i$text, fixed = TRUE),
   "AG-17: the namespace shim reproduces the missing-episensr refusal")

# =========================================================== SCENARIO 8 =======
section("Scenario 8 -- release hygiene across every produced run")
produced <- list.dirs(WS, recursive = FALSE)
produced <- produced[grepl("/out", gsub("\\\\", "/", produced))]
allowed_dirs <- c("tables", "figures", "report", "qc", "machine", "provenance")
bad_dirs <- character(0); staging <- character(0); undeclared <- character(0)
for (d in produced) {
  subs <- basename(list.dirs(d, recursive = FALSE))
  bad_dirs <- c(bad_dirs, setdiff(subs, allowed_dirs))
  staging <- c(staging, subs[grepl("^\\.staging", subs)])
  for (f in list.files(d, recursive = TRUE)) {
    if (!grepl("\\.(csv|md|png|pdf|json|txt|yaml)$", f)) undeclared <- c(undeclared, f)
  }
}
ok(!length(bad_dirs), "every run produced only the declared output sub-directories")
ok(!length(staging), "no staging directory survived any run")
ok(!length(undeclared), "no undeclared file type was written")
ok(!file.exists(file.path(getwd(), "Rplots.pdf")), "no Rplots.pdf in the working directory")
ok(!length(list.files(WS, pattern = "^Rplots", recursive = TRUE)), "no Rplots.pdf anywhere in the workspace")

md_files <- list.files(WS, pattern = "\\.md$", recursive = TRUE, full.names = TRUE)
all_md <- paste(unlist(lapply(md_files, function(f) readLines(f, warn = FALSE))), collapse = "\n")
ok(length(md_files) > 0, "reader-facing markdown was produced")
ok(!grepl("P = 0.000", all_md, fixed = TRUE) && !grepl("p = 0.000", all_md, fixed = TRUE),
   "no artifact prints a zero P value")
ok(!grepl("P = <", all_md, fixed = TRUE) && !grepl("p = <", all_md, fixed = TRUE),
   "no artifact prints an equals sign with a less-than P value")
ok(!grepl("(?i)\\b(establish(es|ed)?|demonstrat(es|ed)|prov(es|ed))\\s+(the\\s+)?(validity|accuracy)\\b",
          all_md, perl = TRUE),
   "no artifact upgrades agreement into a validity or accuracy claim")
ok(!grepl("[A-Za-z]:/Users|[A-Za-z]:\\\\Users", all_md),
   "no absolute filesystem path reached a reader-facing artifact")
ok(!grepl("misclassification\\(", all_md), "the unexported episensr API name appears nowhere")
ok(grepl("Interpretation bands are conventions", all_md, fixed = TRUE),
   "the interpretation caveat is attached wherever a band is named")

# Major 2 (gate 2026-08-23): a CLI flag name is machine output and must not
# reach the drafted report. qc/ is exempt: its `action` field is written for the
# operator who will rerun the command.
draft_files <- md_files[basename(dirname(md_files)) == "report"]
draft_txt <- paste(unlist(lapply(draft_files, function(f) readLines(f, warn = FALSE))), collapse = " ")
ok(length(draft_files) > 0, "drafted reports were produced")
flag_hits <- unique(unlist(regmatches(draft_txt,
  gregexpr("(?<![A-Za-z0-9_-])--[A-Za-z][A-Za-z0-9-]+", draft_txt, perl = TRUE))))
ok(!length(flag_hits),
   sprintf("no command-line flag name reached report/*_results.md or report/*_methods.md%s",
           if (length(flag_hits)) sprintf(" (found: %s)", paste(flag_hits, collapse = ", ")) else ""))

# Major 1 (gate 2026-08-23): a package's own error text, and the non-ASCII cli
# decoration glyphs it carries, must not reach any reader-facing surface.
reader_all <- list.files(WS, pattern = "[.](md|csv)$", recursive = TRUE, full.names = TRUE)
reader_all <- reader_all[basename(dirname(reader_all)) != "machine"]
nonascii <- Filter(function(f) {
  z <- readBin(f, "raw", file.info(f)$size)
  any(as.integer(z) > 127L)
}, reader_all)
ok(!length(nonascii),
   sprintf("every reader-facing table and draft is pure ASCII%s",
           if (length(nonascii)) sprintf(" (offenders: %s)", paste(basename(nonascii), collapse = ", ")) else ""))
all_reader <- paste(unlist(lapply(reader_all, function(f) readLines(f, warn = FALSE))), collapse = " ")
ok(!grepl("Parameters chosen lead to negative", all_reader, fixed = TRUE),
   "no episensr error string reached a reader-facing table or draft")

# Minor 2: the Engine column is retained in the CSV and withheld from the .md twin.
stat_csvs <- list.files(WS, pattern = "_(agreement_statistics|icc)[.]csv$", recursive = TRUE, full.names = TRUE)
if (length(stat_csvs)) {
  eng_in_csv <- all(vapply(stat_csvs, function(f)
    "Engine" %in% names(utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)), logical(1)))
  eng_in_md <- any(vapply(sub("[.]csv$", ".md", stat_csvs), function(f)
    grepl("| Engine |", slurp(f), fixed = TRUE), logical(1)))
  ok(eng_in_csv, "MUST-07: every statistics and ICC table CSV keeps the Engine column")
  ok(!eng_in_md, "the rendered .md twin does not print a package-version column")
}

# no stray file in the current working directory
before_cwd <- list.files(getwd())
ok(!any(grepl("^(out|agreement_smoke|\\.staging)", before_cwd)),
   "the test wrote nothing into the current working directory")

# ---------------------------------------------------------------- summary ----
cat(sprintf("\n%d passed, %d failed\n", PASS, FAIL))
if (FAIL) {
  cat("failed assertions:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n")
  quit(save = "no", status = 1)
}
quit(save = "no", status = 0)
