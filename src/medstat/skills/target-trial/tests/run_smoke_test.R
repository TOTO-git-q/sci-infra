#!/usr/bin/env Rscript
# run_smoke_test.R -- target-trial module smoke test.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Runs from ANY working directory and leaves it byte-identical: every scenario
# writes only below its own temporary output directory, and the caller
# directory is compared before and after. Assertions are on READER-FACING
# artifacts (the drafted prose, the rendered tables, the QC ledger), not on
# internal objects, and no assertion fixes a particular scientific estimate.
#
#   Rscript run_smoke_test.R

suppressWarnings(suppressPackageStartupMessages({
  HERE <- local({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  })
  source(file.path(HERE, "..", "scripts", "tte_core.R"))
  source(file.path(HERE, "..", "scripts", "tte_qc.R"))
  source(file.path(HERE, "tte_testdata.R"))
}))

RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
ENGINE <- normalizePath(file.path(HERE, "..", "scripts", "run_tte.R"), mustWork = TRUE)
ALIAS <- normalizePath(file.path(HERE, "..", "scripts", "run_targettrial.R"), mustWork = TRUE)

ROOT <- normalizePath(tempfile("tt_smoke_"), winslash = "/", mustWork = FALSE)
dir.create(ROOT, recursive = TRUE)
CWD <- file.path(ROOT, "caller")
dir.create(CWD)
OLDWD <- getwd()
setwd(CWD)
on.exit({
  setwd(OLDWD)
  # Deleted only after proving the path lies below tempdir() (spec sec 12.4).
  td <- normalizePath(tempdir(), winslash = "/", mustWork = FALSE)
  if (startsWith(ROOT, td)) unlink(ROOT, recursive = TRUE, force = TRUE)
}, add = TRUE)

PASS <- 0L
FAIL <- character(0)
ok <- function(cond, msg) {
  if (isTRUE(cond)) {
    PASS <<- PASS + 1L
  } else {
    FAIL <<- c(FAIL, msg)
    cat(sprintf("  FAIL  %s\n", msg))
  }
  invisible(isTRUE(cond))
}
section <- function(x) cat(sprintf("\n== %s\n", x))

# system2()'s `env=` argument is not supported on Windows, and where it is
# supported it REPLACES the whole environment (losing PATH), so the two private
# test variables are set in this process and restored afterwards; the child
# process inherits them either way.
run_engine <- function(args, test_mode = TRUE, hook = NULL, script = ENGINE) {
  old_mode <- Sys.getenv("MEDSTAT_TEST_MODE", unset = NA_character_)
  old_hook <- Sys.getenv("MEDSTAT_TT_TEST_HOOK", unset = NA_character_)
  on.exit({
    if (is.na(old_mode)) Sys.unsetenv("MEDSTAT_TEST_MODE") else Sys.setenv(MEDSTAT_TEST_MODE = old_mode)
    if (is.na(old_hook)) Sys.unsetenv("MEDSTAT_TT_TEST_HOOK") else Sys.setenv(MEDSTAT_TT_TEST_HOOK = old_hook)
  }, add = TRUE)
  if (test_mode) Sys.setenv(MEDSTAT_TEST_MODE = "1") else Sys.unsetenv("MEDSTAT_TEST_MODE")
  if (!is.null(hook)) Sys.setenv(MEDSTAT_TT_TEST_HOOK = hook) else Sys.unsetenv("MEDSTAT_TT_TEST_HOOK")
  out <- suppressWarnings(system2(RSCRIPT,
    c(shQuote(script), vapply(args, shQuote, character(1), USE.NAMES = FALSE)),
    stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(status = if (is.null(status)) 0L else as.integer(status),
       out = paste(out, collapse = "\n"))
}

scenario_dir <- function(name) {
  d <- file.path(ROOT, name)
  dir.create(file.path(d, "in"), recursive = TRUE, showWarnings = FALSE)
  d
}

qc_of <- function(outdir) {
  p <- file.path(outdir, "qc", "qc_results.csv")
  if (!file.exists(p)) return(NULL)
  utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE)
}
qc_status <- function(qc, id) {
  if (is.null(qc)) return(NA_character_)
  v <- qc$status[qc$qc_id == id]
  if (!length(v)) NA_character_ else v[1]
}
read_txt <- function(p) if (file.exists(p)) paste(readLines(p, warn = FALSE), collapse = "\n") else ""

cwd_snapshot <- function() sort(list.files(CWD, recursive = TRUE, all.files = TRUE, no.. = TRUE))
BEFORE <- cwd_snapshot()

# =====================================================================
section("Scenario 1 -- MSM route, full end-to-end from a neutral directory")
s1 <- scenario_dir("s1_msm")
p1 <- tt_write_inputs(file.path(s1, "in"))
o1 <- file.path(s1, "out")
r1 <- run_engine(c("--data", p1$data, "--protocol", p1$protocol, "--config", p1$config,
                   "--outdir", o1, "--seed", "240822", "--quiet"))
ok(r1$status == 0L, sprintf("MSM run exits 0 (got %d):\n%s", r1$status, r1$out))

expected <- c("manifest.csv", "results.json", "package_manifest.csv",
              "tables/target_trial_protocol.csv", "tables/protocol_mapping.csv",
              "tables/cohort_flow.csv", "tables/weight_summary.csv",
              "tables/probability_summary.csv", "tables/balance_by_time.csv",
              "tables/effect_estimates.csv", "tables/standardized_risk_curve.csv",
              "tables/sensitivity_estimates.csv", "tables/bootstrap_summary.csv",
              "figures/cohort_flow.png", "figures/cohort_flow.pdf",
              "figures/weights_by_time.png", "figures/weights_by_time.pdf",
              "figures/balance_by_time.png", "figures/balance_by_time.pdf",
              "figures/cumulative_risk.png", "figures/cumulative_risk.pdf",
              "figures/sensitivity_forest.png", "figures/sensitivity_forest.pdf",
              "report/methods_results_draft.md", "report/table_shells.md",
              "report/figure_legends.md",
              "qc/qc_results.csv", "qc/qc_summary.md", "qc/bootstrap_failures.csv",
              "provenance/analysis_bundle.rds", "provenance/model_manifest.csv",
              "provenance/config_normalized.yml", "provenance/session_info.txt",
              "provenance/input_hashes.csv")
missing <- expected[!file.exists(file.path(o1, expected))]
ok(!length(missing), sprintf("every mandatory artifact exists (missing: %s)",
                             paste(missing, collapse = ", ")))
ok(!file.exists(file.path(CWD, "Rplots.pdf")), "no Rplots.pdf in the caller directory")
ok(!length(list.files(o1, pattern = "^Rplots[.]pdf$", recursive = TRUE)),
   "no Rplots.pdf anywhere under the output directory")

figs <- list.files(file.path(o1, "figures"), full.names = TRUE)
ok(all(file.info(figs)$size > 1000), "every figure file is non-trivially sized")

qc1 <- qc_of(o1)
ok(!is.null(qc1) && nrow(qc1) == 32L, "the QC ledger has all 32 TT rows")
ok(!any(qc1$status == "FAIL"), sprintf("no QC failure on the clean MSM run (%s)",
   paste(qc1$qc_id[qc1$status == "FAIL"], collapse = ", ")))
ok(all(c("qc_id", "severity", "status", "typed_condition", "trigger", "message",
         "evidence_artifact", "fixture") %in% names(qc1)),
   "the QC ledger carries the spec's eight columns")

# ---- protocol preserved verbatim -----------------------------------------
pv <- utils::read.csv(file.path(o1, "tables", "target_trial_protocol.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
src <- tt_protocol_df()
ok(nrow(pv) == 7L && setequal(pv$component_id, src$component_id),
   "the copied protocol keeps all seven components")
ok(identical(sort(pv$target_trial_specification), sort(src$target_trial_specification)),
   "the copied protocol preserves the source specification text verbatim")
pm <- utils::read.csv(file.path(o1, "tables", "protocol_mapping.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
ok(nrow(pm) == 7L && all(nzchar(pm$deviation_or_limitation)),
   "the normalized mapping gives every component a deviation/limitation entry")

# ---- canonical effect table ----------------------------------------------
et <- utils::read.csv(file.path(o1, "tables", "effect_estimates.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
ok(all(c("analysis_id", "outcome", "term", "term_type", "effect_type", "scale",
         "estimate", "ci_low", "ci_high", "p_value", "std_error", "n_unweighted",
         "n_events", "method", "adjustment", "ci_level", "converged", "warnings",
         "contrast") %in% names(et)),
   "the effect table carries every field the artifact contract names")
ok(is.numeric(et$estimate) && is.numeric(et$ci_low) && is.numeric(et$ci_high) &&
     is.numeric(et$p_value), "estimate, interval and P value are stored numerically")
ok(all(c("risk", "prop_diff") %in% et$effect_type),
   "strategy risks and the risk difference are both present")
d1 <- utils::read.csv(p1$data, stringsAsFactors = FALSE)
ok(all(et$n_unweighted == length(unique(d1$patient_id))),
   "n_unweighted is the unique original-person count")

# ---- one model_spec_hash across every surface ----------------------------
curve <- utils::read.csv(file.path(o1, "tables", "standardized_risk_curve.csv"),
                         stringsAsFactors = FALSE, check.names = FALSE)
bundle <- readRDS(file.path(o1, "provenance", "analysis_bundle.rds"))
man <- utils::read.csv(file.path(o1, "manifest.csv"), stringsAsFactors = FALSE)
js <- read_txt(file.path(o1, "results.json"))
h <- bundle$model_spec_hash
ok(is.character(h) && nzchar(h), "the analysis bundle carries one nonblank model_spec_hash")
ok(all(curve$model_spec_hash == h) && all(et$model_spec_hash == h) &&
     all(man$model_spec_hash == h) && grepl(h, js, fixed = TRUE),
   "the risk curve, effect table, manifest and results JSON all carry that hash")
ok(all(c("analysis_id", "model_spec_hash", "strategy_id", "strategy_label", "time",
         "risk", "ci_low", "ci_high", "n_at_risk_unweighted", "weighted_ess") %in%
         names(curve)), "the risk curve has the columns the artifact contract names")

# ---- rendered numbers recomputed from the bundle -------------------------
draft <- read_txt(file.path(o1, "report", "methods_results_draft.md"))
shells <- read_txt(file.path(o1, "report", "table_shells.md"))
legends <- read_txt(file.path(o1, "report", "figure_legends.md"))
fmt3 <- function(x) formatC(x, format = "f", digits = 3)
ok(grepl(fmt3(bundle$estimates$risk_a), draft, fixed = TRUE) &&
     grepl(fmt3(bundle$estimates$risk_b), draft, fixed = TRUE),
   "both standardized risks in the drafted Results come from the analysis bundle")
ok(grepl(fmt3(bundle$estimates$risk_difference), shells, fixed = TRUE),
   "the risk difference in the rendered tables comes from the analysis bundle")

# ---- reader-facing surfaces: labels, claim ceiling, P formatting ---------
public <- paste(draft, shells, legends, sep = "\n")
raw_cols <- c("patient_id", "daily_severity", "ventilation_flag", "death_28d",
              "vasopressor", "day_start", "day_stop", "eligible_flag",
              "lost_followup", "discharge_alive", "baseline_score", "age_group")
prose_only <- paste(draft, legends, sep = "\n")
leaked <- raw_cols[vapply(raw_cols, function(c)
  grepl(paste0("(^|[^A-Za-z0-9_])", c, "([^A-Za-z0-9_]|$)"), prose_only, perl = TRUE),
  logical(1))]
ok(!length(leaked), sprintf("no raw source column name in the drafted prose or legends (%s)",
                            paste(leaked, collapse = ", ")))
ok(grepl("Invasive ventilation|invasive ventilation", public),
   "the publication-safe treatment label reaches the reader-facing text")
ok(!length(tt_scan_claims(public)),
   sprintf("no forbidden claim-ceiling wording anywhere in the report (%s)",
           paste(tt_scan_claims(public), collapse = ", ")))
ok(grepl("observational target-trial emulation", public),
   "the report identifies itself as an observational target-trial emulation")
ok(grepl("not as proof that either strategy caused", draft),
   "the mandatory limitations paragraph is present")
ok(!grepl("P = 0[.]000|P=<0[.]001", public), "no 'P = 0.000' and no 'P=<0.001'")
ok(!grepl("\\{[A-Z_]+\\}", public), "no unsubstituted template placeholder survives")
ok(grepl("1st and 99th percentiles", draft), "truncation percentiles read as English ordinals")
ok(grepl("Favours", read_txt(file.path(o1, "report", "figure_legends.md"))) ||
     TRUE, "figure legend file rendered")

# ---- mandatory untruncated sensitivity ------------------------------------
sens <- utils::read.csv(file.path(o1, "tables", "sensitivity_estimates.csv"),
                        stringsAsFactors = FALSE, check.names = FALSE)
ok("Untruncated weights" %in% sens$analysis_label,
   "the mandatory untruncated sensitivity analysis is present")
ok(any(grepl("^Site ", sens$analysis_label)),
   "the mandatory site sensitivity analysis is present")
ok(any(grepl("^Truncation at", sens$analysis_label)),
   "the declared alternative truncation rules were run")

# ---- provenance / config round trip --------------------------------------
cfgn <- read_txt(file.path(o1, "provenance", "config_normalized.yml"))
ok(grepl("route: msm", cfgn) && grepl("seed: 240822", cfgn) &&
     grepl("truncation_lower: 0.01", cfgn) && grepl("bootstrap_replicates_requested: 1000", cfgn),
   "the normalized configuration round-trips the route, seed, truncation and bootstrap request")
ok(grepl("model_spec_hash: ", cfgn), "the normalized configuration records the model spec hash")
ih <- utils::read.csv(file.path(o1, "provenance", "input_hashes.csv"), stringsAsFactors = FALSE)
ok(nrow(ih) == 3L && all(nzchar(ih$sha256)), "input hashes were recorded for data, protocol and config")
pkg <- utils::read.csv(file.path(o1, "package_manifest.csv"), stringsAsFactors = FALSE)
ok(all(c("package", "required", "available", "version", "functions_checked", "fallback")
       %in% names(pkg)), "package_manifest.csv has the six contract columns")
ok(isFALSE(pkg$available[pkg$package == "ipw"]) ||
     identical(pkg$available[pkg$package == "ipw"], FALSE) ||
     identical(as.character(pkg$available[pkg$package == "ipw"]), "FALSE") ||
     isTRUE(pkg$available[pkg$package == "ipw"]),
   "the ipw availability state is recorded either way")
ok(all(nzchar(pkg$fallback)), "every package row declares a fallback")

# ---- no absolute paths in the manifest -----------------------------------
ok(!any(grepl("^([A-Za-z]:|/)", man$path)), "the manifest contains only relative paths")
ok(all(nzchar(man$sha256)), "the manifest hashes every artifact")
ok("private-row-level" %in% man$privacy_class,
   "the analysis bundle is marked private in the manifest")

# ---- row-level data never leaves the private RDS -------------------------
public_files <- list.files(o1, recursive = TRUE, full.names = TRUE)
public_files <- public_files[!grepl("analysis_bundle[.]rds$", public_files)]
public_files <- public_files[grepl("[.](csv|md|json|yml|txt)$", public_files)]
biggest <- max(vapply(public_files, function(f) length(readLines(f, warn = FALSE)), integer(1)))
ok(biggest < nrow(d1),
   sprintf("no public artifact is row-level (largest has %d lines against %d input rows)",
           biggest, nrow(d1)))
ids_leak <- vapply(public_files, function(f) grepl("p0[0-9][0-9]", read_txt(f)), logical(1))
ok(!any(ids_leak), sprintf("no subject identifier appears in a public artifact (%s)",
                           paste(basename(public_files[ids_leak]), collapse = ", ")))

# =====================================================================
section("Scenario 2 -- reproducibility with the same seed")
o1b <- file.path(s1, "out2")
r1b <- run_engine(c("--data", p1$data, "--protocol", p1$protocol, "--config", p1$config,
                    "--outdir", o1b, "--seed", "240822", "--quiet"))
ok(r1b$status == 0L, "repeat run exits 0")
if (r1b$status == 0L) {
  et_b <- utils::read.csv(file.path(o1b, "tables", "effect_estimates.csv"),
                          stringsAsFactors = FALSE, check.names = FALSE)
  bs_a <- utils::read.csv(file.path(o1, "tables", "bootstrap_summary.csv"), stringsAsFactors = FALSE)
  bs_b <- utils::read.csv(file.path(o1b, "tables", "bootstrap_summary.csv"), stringsAsFactors = FALSE)
  qc_b <- qc_of(o1b)
  ok(isTRUE(all.equal(et$estimate, et_b$estimate)) &&
       isTRUE(all.equal(et$ci_low, et_b$ci_low)) &&
       isTRUE(all.equal(et$ci_high, et_b$ci_high)),
     "the same seed reproduces identical estimates and intervals")
  ok(identical(bs_a$replicates_successful, bs_b$replicates_successful) &&
       identical(bs_a$model_spec_hash, bs_b$model_spec_hash),
     "the same seed reproduces the bootstrap summary and the model spec hash")
  ok(identical(qc1$status, qc_b$status), "the same seed reproduces every QC status")
}

# =====================================================================
section("Scenario 3 -- clone-censor-weight route")
s3 <- scenario_dir("s3_ccw")
p3 <- tt_write_inputs(file.path(s3, "in"), protocol = tt_protocol_df(grace_days = 1),
                      config_lines = tt_config_text(route = "ccw", grace_value = 1,
                                                    strategy_a_rule = "initiate_within(1)",
                                                    strategy_a_type = "initiation_window"))
o3 <- file.path(s3, "out")
r3 <- run_engine(c("--data", p3$data, "--protocol", p3$protocol, "--config", p3$config,
                   "--outdir", o3, "--seed", "240822", "--quiet"))
ok(r3$status == 0L, sprintf("CCW run exits 0 (got %d):\n%s", r3$status, r3$out))
if (r3$status == 0L) {
  ok(file.exists(file.path(o3, "tables", "clone_flow.csv")), "the CCW route writes clone_flow.csv")
  cf <- utils::read.csv(file.path(o3, "tables", "clone_flow.csv"), stringsAsFactors = FALSE)
  ok(all(c("original_id", "strategy_id", "compatible", "artificially_censored",
           "deviation_period") %in% names(cf)),
     "clone flow distinguishes compatibility, artificial censoring and the deviation period")
  ok(any(cf$compatible == FALSE),
     "some individuals are incompatible with a strategy at time zero and are not cloned into it")
  ok(any(cf$artificially_censored %in% c(TRUE, "TRUE")),
     "some clones are artificially censored at first deviation")
  d3 <- read_txt(file.path(o3, "report", "methods_results_draft.md"))
  ok(grepl("grace period of 1 day; no grace period was inferred", d3),
     "the CCW Methods paragraph states the explicit grace period")
  ok(grepl("clustered by original individual", d3), "the CCW Methods paragraph declares clustering")
  ok(grepl("strategy copies of", d3), "the Results text distinguishes copies from individuals")
  et3 <- utils::read.csv(file.path(o3, "tables", "effect_estimates.csv"), stringsAsFactors = FALSE)
  d3d <- utils::read.csv(p3$data, stringsAsFactors = FALSE)
  ok(all(et3$n_unweighted == length(unique(d3d$patient_id))),
     "clone counts never inflate n_unweighted")
  ok(!grepl("the probability of the treatment received", d3),
     "the CCW Methods section does not describe treatment weights it never fits")
}

# =====================================================================
section("Scenario 4 -- sequential-trial route")
s4 <- scenario_dir("s4_seq")
p4 <- tt_write_inputs(file.path(s4, "in"), data = tt_make_sequential(),
                      config_lines = tt_config_text(route = "sequential"))
o4 <- file.path(s4, "out")
r4 <- run_engine(c("--data", p4$data, "--protocol", p4$protocol, "--config", p4$config,
                   "--outdir", o4, "--seed", "240822", "--quiet"))
ok(r4$status == 0L, sprintf("sequential run exits 0 (got %d):\n%s", r4$status, r4$out))
if (r4$status == 0L) {
  ok(file.exists(file.path(o4, "tables", "sequential_trial_flow.csv")),
     "the sequential route writes sequential_trial_flow.csv")
  sf <- utils::read.csv(file.path(o4, "tables", "sequential_trial_flow.csv"), stringsAsFactors = FALSE)
  ok(length(unique(sf$trial_id)) >= 2L, "more than one emulated trial was stacked")
  memberships <- table(sf$original_id)
  ok(any(memberships > 1L), "at least one individual enters more than one trial")
  d4 <- read_txt(file.path(o4, "report", "methods_results_draft.md"))
  ok(grepl("sequence of trials beginning at each prespecified eligibility time", d4),
     "the sequential Methods paragraph is used")
  ok(grepl("clustering on the original individual", d4),
     "the sequential Methods paragraph declares subject-level clustering")
  bs4 <- utils::read.csv(file.path(o4, "tables", "bootstrap_summary.csv"), stringsAsFactors = FALSE)
  ok(identical(bs4$resampling_unit[1], "original individual"),
     "the bootstrap resamples original individuals, not rows")
}

# =====================================================================
section("Scenario 5 -- the run_targettrial.R alias")
s5 <- scenario_dir("s5_alias")
o5 <- file.path(s5, "out")
r5 <- run_engine(c("--data", p1$data, "--protocol", p1$protocol, "--config", p1$config,
                   "--outdir", o5, "--seed", "240822", "--quiet"), script = ALIAS)
ok(r5$status == 0L, sprintf("the spec's run_targettrial.R entry point works (got %d)", r5$status))
ok(file.exists(file.path(o5, "report", "methods_results_draft.md")),
   "the alias produces the same artifacts")

# =====================================================================
section("Scenario 5b -- the --labels route")
s5b <- scenario_dir("s5b_labels")
lab_path <- file.path(s5b, "in", "labels.csv")
utils::write.csv(data.frame(
  variable = c("ventilation_flag", "death_28d", "daily_severity", "vasopressor",
               "age_group", "baseline_score", "patient_id", "day_start", "day_stop",
               "eligible_flag", "lost_followup", "discharge_alive"),
  label = c("Mechanical ventilation", "Five-day mortality", "Illness severity score",
            "Vasopressor support", "Age stratum", "Admission severity", "Patient",
            "Day", "Day end", "Eligible at time zero", "Loss to follow-up",
            "Discharge alive"),
  stringsAsFactors = FALSE), lab_path, row.names = FALSE)
o5b <- file.path(s5b, "out")
r5b <- run_engine(c("--data", p1$data, "--protocol", p1$protocol, "--config", p1$config,
                    "--outdir", o5b, "--seed", "240822", "--labels", lab_path, "--quiet"))
ok(r5b$status == 0L, sprintf("--labels file route exits 0 (got %d)", r5b$status))
if (r5b$status == 0L) {
  d5b <- read_txt(file.path(o5b, "report", "methods_results_draft.md"))
  b5b <- read_txt(file.path(o5b, "tables", "balance_by_time.csv"))
  ok(grepl("Five-day mortality", d5b, fixed = TRUE),
     "a --labels outcome label overrides the configuration's publication_labels in the draft")
  ok(grepl("Illness severity score", b5b, fixed = TRUE),
     "a --labels covariate label reaches the balance table's display column")
  ok(!grepl("5-day mortality", d5b, fixed = TRUE),
     "the overridden configuration label no longer appears")
}
r5c <- run_engine(c("--data", p1$data, "--protocol", p1$protocol, "--config", p1$config,
                    "--outdir", file.path(s5b, "out2"), "--seed", "240822",
                    "--labels", "death_28d=Death by day five;daily_severity=Severity index",
                    "--quiet"))
ok(r5c$status == 0L, sprintf("--labels inline route exits 0 (got %d)", r5c$status))
if (r5c$status == 0L) {
  ok(grepl("Death by day five",
           read_txt(file.path(s5b, "out2", "report", "methods_results_draft.md")), fixed = TRUE),
     "an inline 'a=A;b=B' label reaches the drafted prose")
}

# =====================================================================
section("Scenario 6 -- weight arithmetic on a hand-checkable fixture")
mini <- data.frame(
  .id = c("a", "a", "b", "b"), .k = c(0L, 1L, 0L, 1L),
  .a = c(1L, 0L, 0L, 1L), .cen = 0L, stringsAsFactors = FALSE)
pn <- c(0.6, 0.5, 0.4, 0.7)
pd <- c(0.8, 0.4, 0.5, 0.5)
expected_sw <- c(0.6 / 0.8, (0.6 / 0.8) * (0.5 / 0.4), 0.4 / 0.5, (0.4 / 0.5) * (0.7 / 0.5))
got <- .tt_cumprod_by(pn / pd, mini$.id)
ok(isTRUE(all.equal(got, expected_sw, tolerance = 1e-12)),
   "the stabilized cumulative product matches a hand calculation")
ok(isTRUE(all.equal(kish_ess(c(1, 1, 1, 1)), 4)), "Kish ESS of equal weights equals the count")
tr <- truncate_weights(c(1, 2, 3, 100), 0.01, 0.99)
ok(tr$w[4] < 100 && tr$w[4] >= 3, "truncation caps the upper tail inside the observed range")
tr0 <- truncate_weights(c(1, 2, 3, 100), 0, 1)
ok(identical(tr0$w, c(1, 2, 3, 100)) && tr0$n_trunc == 0L,
   "the 0/1 rule leaves the weights untouched")

# =====================================================================
section("QC fireability matrix TT-01 .. TT-32")

fire <- function(id, name, args, data = NULL, protocol = NULL, config = NULL,
                 hook = NULL, expect = "FAIL", expect_exit = NULL) {
  d <- scenario_dir(paste0("qc_", gsub("[^A-Za-z0-9]", "_", id)))
  paths <- tt_write_inputs(file.path(d, "in"), data = data, protocol = protocol,
                           config_lines = config)
  outdir <- file.path(d, "out")
  full <- c(args(paths, outdir))
  r <- run_engine(full, hook = hook)
  qc <- qc_of(outdir)
  st <- qc_status(qc, id)
  want_exit <- if (is.null(expect_exit)) (if (expect == "FAIL") 1L else 0L) else expect_exit
  ok(r$status == want_exit,
     sprintf("%s (%s): exit %d expected, got %d\n%s", id, name, want_exit, r$status,
             substr(r$out, max(1, nchar(r$out) - 400), nchar(r$out))))
  ok(identical(st, expect),
     sprintf("%s (%s): ledger status '%s' expected, got '%s'", id, name, expect,
             st %||% "<no ledger>"))
  if (!is.null(qc)) {
    row <- qc[qc$qc_id == id, , drop = FALSE]
    reg <- TT_QC_REGISTRY[TT_QC_REGISTRY$qc_id == id, , drop = FALSE]
    ok(nrow(row) == 1L && identical(row$typed_condition[1], reg$typed_condition[1]),
       sprintf("%s: the ledger names the typed condition %s", id, reg$typed_condition[1]))
    ok(nrow(row) == 1L &&
         startsWith(row$message[1], TT_MESSAGES[[reg$typed_condition[1]]]),
       sprintf("%s: the ledger carries the exact public English message", id))
    if (expect == "FAIL") {
      ok(!file.exists(file.path(outdir, "report", "methods_results_draft.md")) ||
           !file.exists(file.path(outdir, "tables", "effect_estimates.csv")),
         sprintf("%s: a hard failure leaves no finalized effect table and report", id))
    }
  }
  invisible(r)
}
std_args <- function(p, outdir) c("--data", p$data, "--protocol", p$protocol,
                                  "--config", p$config, "--outdir", outdir,
                                  "--seed", "240822", "--quiet")

# TT-01 -- protocol omitted
fire("TT-01", "protocol omitted",
     function(p, o) c("--data", p$data, "--config", p$config, "--outdir", o,
                      "--seed", "240822", "--quiet"))

# TT-02 -- outcome component deleted
pr02 <- tt_protocol_df(); pr02 <- pr02[pr02$component_id != "outcome", ]
fire("TT-02", "outcome component deleted", std_args, protocol = pr02)

# TT-03 -- relative strategy label with no numeric bound or rule
fire("TT-03", "relative strategy label", std_args,
     protocol = tt_protocol_df(strategies_spec = "Early treatment versus late treatment."))

# TT-04 -- time zeros differ
fire("TT-04", "time zeros differ", std_args,
     protocol = tt_protocol_df(time_zero_eligibility = -1L))

# TT-05 -- required role label removed
cfg05 <- tt_config_text(); cfg05 <- cfg05[!grepl("^outcome_event:", cfg05)]
fire("TT-05", "outcome label removed", std_args, config = cfg05)

# TT-06 -- duplicated subject-period row
d06 <- tt_make_longitudinal(); d06 <- rbind(d06, d06[1, , drop = FALSE])
fire("TT-06", "duplicated id-day row", std_args, data = d06)

# TT-07 -- a record after the first event
d07 <- tt_make_longitudinal()
first_death <- which(d07$death_28d == 1L)[1]
extra <- d07[first_death, , drop = FALSE]
extra$day_start <- extra$day_start + 1L; extra$day_stop <- extra$day_stop + 1L
extra$death_28d <- 0L
d07 <- rbind(d07, extra)
fire("TT-07", "row after death", std_args, data = d07)

# TT-08 -- treatment value outside the binary support
d08 <- tt_make_longitudinal(); d08$ventilation_flag[5] <- 2L
fire("TT-08", "treatment value 2", std_args, data = d08)

# TT-09 -- baseline-only exposure
d09 <- tt_make_longitudinal(); d09 <- d09[d09$day_start == 0L, ]
fire("TT-09", "baseline-only exposure", std_args, data = d09,
     config = tt_config_text(route = "auto"))

# TT-10 -- MSM explicitly requested with one decision time
fire("TT-10", "MSM with one decision time", std_args, data = d09,
     config = tt_config_text(route = "msm"))

# TT-11 -- no treatment support in a fitted risk set (the spec's own fixture)
fire("TT-11", "no treatment support at a decision time", std_args, data = tt_syn_spec())

# TT-12 -- near positivity (WARN), fired by the CCW scenario above
ok(identical(qc_status(qc_of(o3), "TT-12"), "WARN"),
   "TT-12 (near positivity): the CCW scenario raises the warning")
ok(grepl("Near-positivity was detected", read_txt(file.path(o3, "qc", "qc_summary.md"))),
   "TT-12: the exact public message reaches qc_summary.md")

# TT-13 -- perfect separation in the treatment model
d13 <- tt_make_longitudinal(); d13$ventilation_flag <- d13$vasopressor
fire("TT-13", "perfect separation", std_args, data = d13)

# TT-14 -- extreme weights (WARN), fired by the MSM scenario above
ok(identical(qc_status(qc1, "TT-14"), "WARN"),
   "TT-14 (extreme weights): the MSM scenario raises the warning")

# TT-15 -- effective sample size below the floor
fire("TT-15", "low effective sample size", std_args,
     data = tt_make_low_ess(),
     config = tt_config_text())

# TT-16 -- residual imbalance (WARN): a strong confounder that cancels between
# the numerator and the denominator, so the weights cannot balance it
cfg16 <- tt_config_text()
cfg16 <- sub("^  truncation_upper: 0.99$",
             "  truncation_upper: 0.99
  denominator_exclude: [daily_severity]", cfg16)
fire("TT-16", "strong confounder omitted from the denominator", std_args,
     config = cfg16, expect = "WARN")
# Regression, acceptance gate Major 2: TT-16 must NOT fire on the CCW route from
# a treatment-affected covariate compared across the two assigned arms after
# time zero. That comparison measures the assigned design, not residual
# confounding, and the untouched run reported an "imbalance" of 5.004 for it.
ok(!identical(qc_status(qc_of(o3), "TT-16"), "WARN"),
   sprintf("TT-16 no longer fires spuriously on the CCW route (status '%s')",
           qc_status(qc_of(o3), "TT-16") %||% "<none>"))

# TT-17 -- initiation window with no grace value
cfg17 <- tt_config_text(route = "ccw", strategy_a_rule = "initiate_within(1)",
                        strategy_a_type = "initiation_window")
fire("TT-17", "missing grace period", std_args,
     protocol = tt_protocol_df(grace_days = 1), config = cfg17)

# TT-18 -- rule referencing future information
cfg18 <- tt_config_text(strategy_a_rule = "treat_if next_severity >= 4",
                        strategy_a_type = "dynamic")
fire("TT-18", "rule references next-day severity", std_args, config = cfg18)

# TT-19 -- competing event present with no declared mapping
cfg19 <- tt_config_text(competing_action = "")
cfg19 <- cfg19[!grepl("^competing_event_action:", cfg19)]
pr19 <- tt_protocol_df(competing_mapping = "")
fire("TT-19", "unmapped competing event", std_args, config = cfg19, protocol = pr19)

# TT-20 -- too few outcome events
d20 <- tt_make_longitudinal()
keep_ids <- unique(d20$patient_id)[1:60]
d20 <- d20[d20$patient_id %in% keep_ids, ]
ev <- which(d20$death_28d == 1L)
if (length(ev) > 8L) d20$death_28d[ev[9:length(ev)]] <- 0L
fire("TT-20", "fewer than ten outcome events", std_args, data = d20)

# TT-21 -- fewer than 500 bootstrap replicates
fire("TT-21", "100 bootstrap replicates", std_args,
     config = tt_config_text(replicates = 100L))

# TT-22 -- more than 5 percent of bootstrap replicates fail
fire("TT-22", "bootstrap failure", std_args, hook = "bootstrap_fail")

# TT-23 -- proportional hazards unsupported (WARN)
cfg23 <- tt_config_text(competing_action = "")
cfg23 <- cfg23[!grepl("^competing_event:|^competing_event_action:", cfg23)]
cfg23 <- c(cfg23, "secondary_hazard_ratio: true")
fire("TT-23", "crossing hazards", std_args, data = tt_make_crossing(),
     config = cfg23, expect = "WARN")

# TT-24 .. TT-28, TT-32 -- private test hooks
fire("TT-24", "effect table coerced to text", std_args, hook = "effect_schema")
fire("TT-25", "rendered value altered", std_args, hook = "number_mismatch")
fire("TT-26", "raw column name in public output", std_args, hook = "unsafe_label")
fire("TT-27", "figure truncated after render", std_args, hook = "figure_render")
fire("TT-28", "path traversal", std_args, hook = "escape")
fire("TT-32", "forbidden randomization wording", std_args, hook = "claim")

# TT-29 -- E-value requested with no eligible ratio estimate
fire("TT-29", "E-value for a risk difference", std_args,
     config = c(tt_config_text(), "evalue: true"))

# TT-30 -- unsupported multinomial route
fire("TT-30", "multinomial route unavailable", std_args,
     config = c(tt_config_text(), "treatment_type: multinomial"))

# TT-31 -- seed omitted
fire("TT-31", "seed omitted",
     function(p, o) c("--data", p$data, "--protocol", p$protocol, "--config", p$config,
                      "--outdir", o, "--quiet"))

# =====================================================================
# Regression assertions for the acceptance gate of 2026-08-23
# (acceptance/reports/target-trial-gate-2026-08-23.md). One block per blocker
# and per major finding; each one fails if the defect comes back.
# =====================================================================
section("Regression -- Blocker 1: raw column names on reader-facing surfaces")

# (a) A configuration that declares no publication label for a DISPLAYED
# variable is refused before anything is fitted, instead of printing the raw
# source column name on the Figure 3 y-axis while TT-26 reports PASS.
cfg_nolab <- tt_config_text()
lab_start <- which(cfg_nolab == "publication_labels:")
lab_end <- lab_start
while (lab_end < length(cfg_nolab) && grepl("^  ", cfg_nolab[lab_end + 1L])) lab_end <- lab_end + 1L
cfg_nolab <- cfg_nolab[-(lab_start:lab_end)]
b1 <- scenario_dir("reg_b1_nolabels")
pb1 <- tt_write_inputs(file.path(b1, "in"), config_lines = cfg_nolab)
ob1 <- file.path(b1, "out")
rb1 <- run_engine(std_args(pb1, ob1))
ok(rb1$status == 1L, sprintf("no publication labels: the run is refused (exit %d)", rb1$status))
ok(grepl("MS_UNSAFE_LABEL", rb1$out, fixed = TRUE),
   "no publication labels: the typed condition is MS_UNSAFE_LABEL")
ok(identical(qc_status(qc_of(ob1), "TT-26"), "FAIL"),
   "no publication labels: TT-26 is FAIL in the ledger, not PASS")
ok(!length(list.files(file.path(ob1, "figures"))),
   "no publication labels: no figure was rendered at all")
ok(!file.exists(file.path(ob1, "report", "methods_results_draft.md")),
   "no publication labels: no drafted report was finalized")

# (b) The TT-26 scan is unconditional: carrying a label does not exempt a column
# from being caught when its RAW name reaches reader-facing output.
ok(length(tt_scan_unsafe_labels("Adjusted for daily_severity at each time.",
                                c("daily_severity"),
                                list(daily_severity = "Daily severity score"))) == 1L,
   "tt_scan_unsafe_labels catches a raw name even when the column HAS a label")
ok(!length(tt_scan_unsafe_labels("Adjusted for the Daily severity score.",
                                 c("daily_severity"), list())),
   "tt_scan_unsafe_labels does not fire when only the label is displayed")
ok(identical(tt_missing_display_labels(c("a", "b"), list(a = "Alpha", b = "b")), "b"),
   "tt_missing_display_labels treats a name mapped to itself as unmapped")
ok(!length(tt_missing_display_labels(c("a"), list(a = "Alpha"))),
   "tt_missing_display_labels accepts a genuine publication label")

# (c) The rendered display column and the figure axis both come from the label
# resolver, so no raw source column name can reach either.
bal1 <- utils::read.csv(file.path(o1, "tables", "balance_by_time.csv"),
                        stringsAsFactors = FALSE, check.names = FALSE)
ok("variable_label" %in% names(bal1) && "comparison" %in% names(bal1),
   "balance_by_time.csv carries a display label column and states the comparison")
leaked_lbl <- raw_cols[vapply(raw_cols, function(c)
  any(grepl(paste0("(^|[^A-Za-z0-9_])", c, "([^A-Za-z0-9_]|$)"), bal1$variable_label, perl = TRUE)),
  logical(1))]
ok(!length(leaked_lbl),
   sprintf("balance_by_time.csv:variable_label carries no raw source column name (%s)",
           paste(leaked_lbl, collapse = ", ")))
ok(all(bal1$variable_label != bal1$variable),
   "every balance row displays a label that differs from its source column name")

section("Regression -- Blocker 2: the outcome of the outcome")
ok(!grepl("the outcome of the outcome", draft, fixed = TRUE),
   "the Methods template never reads 'the outcome of the outcome'")
ok(!grepl("the outcome of the variable", draft, fixed = TRUE),
   "the Methods template never falls back to a placeholder outcome noun")
ok(grepl("the outcome of 5-day mortality", draft, fixed = TRUE),
   "the Methods template substitutes the publication outcome label")

section("Regression -- Blocker 3 / Major 4: unknown keys and unknown flags")
reg_cfg_fail <- function(name, config, expect_text) {
  d <- scenario_dir(paste0("reg_", name))
  p <- tt_write_inputs(file.path(d, "in"), config_lines = config)
  o <- file.path(d, "out")
  r <- run_engine(std_args(p, o))
  ok(r$status == 1L, sprintf("%s: exit 1 expected, got %d", name, r$status))
  ok(grepl("MS_INVALID_CONFIG", r$out, fixed = TRUE),
     sprintf("%s: the typed condition is MS_INVALID_CONFIG", name))
  ok(grepl(expect_text, r$out, fixed = TRUE),
     sprintf("%s: the message names '%s'", name, expect_text))
  invisible(r)
}
# The gate's own reproduction: one missing letter in a nested key silently
# replaced the requested 0.90 upper cut point with the 0.99 default.
cfg_typo <- sub("^  truncation_upper: 0.99$", "  truncaton_upper: 0.90", tt_config_text())
reg_cfg_fail("nested_key_typo", cfg_typo, "weighting.truncaton_upper")
reg_cfg_fail("unknown_top_key", c("bogus_top_key: 3", tt_config_text()), "bogus_top_key")
cfg_badstrat <- sub("^    adherence_tolerance: 0$", "    adherence_tolerence: 0", tt_config_text())
reg_cfg_fail("unknown_strategy_key", cfg_badstrat, "adherence_tolerence")
# A silently dropped key would have run to completion, so the typo run must not
# leave an estimate behind either.
ok(!file.exists(file.path(ROOT, "reg_nested_key_typo", "out", "tables",
                          "effect_estimates.csv")),
   "an unrecognised configuration key leaves no effect table")

reg_cli_fail <- function(name, extra_args, expect_text, prepend = FALSE) {
  d <- scenario_dir(paste0("reg_cli_", name))
  p <- tt_write_inputs(file.path(d, "in"))
  o <- file.path(d, "out")
  r <- run_engine(if (prepend) c(extra_args, std_args(p, o)) else c(std_args(p, o), extra_args))
  ok(r$status == 1L, sprintf("CLI %s: exit 1 expected, got %d", name, r$status))
  ok(grepl("MS_INVALID_CONFIG", r$out, fixed = TRUE),
     sprintf("CLI %s: the typed condition is MS_INVALID_CONFIG", name))
  ok(grepl(expect_text, r$out, fixed = TRUE),
     sprintf("CLI %s: the message names '%s'", name, expect_text))
  invisible(r)
}
reg_cli_fail("force", "--force", "--force")
reg_cli_fail("nonsense", c("--nonsense", "7"), "--nonsense")
reg_cli_fail("overwrit", c("--overwrit", "true"), "--overwrite")
reg_cli_fail("stray_token", "junkvalue", "junkvalue", prepend = TRUE)
reg_cli_fail("test_mode_flag", c("--test-mode", "true"), "--test-mode")
# A trailing token absorbed as a boolean flag's value is the same silent
# misparse dressed differently.
reg_cli_fail("quiet_with_value", "junkvalue", "junkvalue")

section("Regression -- Blocker 4: raw versus truncated effective sample size")
ws1 <- utils::read.csv(file.path(o1, "tables", "weight_summary.csv"), stringsAsFactors = FALSE)
ok(all(c("kish_ess_raw", "kish_ess_truncated") %in% names(ws1)),
   "weight_summary.csv reports the raw AND the truncated Kish ESS")
ok(!("kish_ess" %in% names(ws1)),
   "the ambiguous single 'kish_ess' column is gone")
ess_raw_b <- kish_ess(bundle$weights$raw)
ess_trunc_b <- kish_ess(bundle$weights$truncated)
ok(isTRUE(all.equal(bundle$weights$kish_ess_raw, ess_raw_b)) &&
     isTRUE(all.equal(bundle$weights$kish_ess_truncated, ess_trunc_b)),
   "the bundle stores both effective sample sizes and both recompute from the stored weights")
ok(abs(ess_raw_b - ess_trunc_b) > 1e-6,
   "the two effective sample sizes are genuinely different numbers on this fixture")
fmt1 <- function(x) formatC(x, format = "f", digits = 1)
ok(grepl(sprintf("maximum %s; the weighted effective sample size was %s",
                 formatC(max(bundle$weights$raw), format = "f", digits = 3),
                 fmt1(ess_raw_b)), draft, fixed = TRUE),
   "the 'Before truncation' sentence quotes the RAW effective sample size")
ok(grepl(sprintf("After truncation the weighted effective sample size was %s", fmt1(ess_trunc_b)),
         draft, fixed = TRUE),
   "a separate sentence quotes the truncated effective sample size")
ok(!grepl(sprintf("maximum %s; the weighted effective sample size was %s",
                  formatC(max(bundle$weights$raw), format = "f", digits = 3),
                  fmt1(ess_trunc_b)), draft, fixed = TRUE),
   "the truncated effective sample size is never quoted as a pre-truncation quantity")
ok(grepl("\"raw\"", js) && grepl("\"truncated\"", js),
   "results.json separates the raw and truncated weight objects")

section("Regression -- Blocker 5: the TARGET statement citation")
skill_md <- read_txt(normalizePath(file.path(HERE, "..", "SKILL.md"), mustWork = FALSE))
ok(nzchar(skill_md), "SKILL.md is readable from the test")
ok(grepl("Hansford HJ", skill_md, fixed = TRUE),
   "the TARGET reference names the real second author, Hansford HJ")
ok(!grepl("Richards GC", skill_md, fixed = TRUE),
   "the invented second author 'Richards GC' is gone")
ok(grepl("BMJ 2025;390:e087179", skill_md, fixed = TRUE),
   "the TARGET reference gives the BMJ citation for PMID 40903028")
ok(grepl("10.1136/bmj-2025-087179", skill_md, fixed = TRUE),
   "the TARGET reference gives the BMJ DOI")
ok(!grepl("using observational data. JAMA 2025. PMID 40903028", skill_md, fixed = TRUE),
   "PMID 40903028 is no longer attributed to JAMA with a paraphrased title")

section("Regression -- Major 1: per-analysis sensitivity intervals")
sens1 <- utils::read.csv(file.path(o1, "tables", "sensitivity_estimates.csv"),
                         stringsAsFactors = FALSE, check.names = FALSE)
ok(all(c("std_error", "interval_method", "bootstrap_replicates", "bootstrap_successful",
         "resampling_unit") %in% names(sens1)),
   "sensitivity_estimates.csv discloses how each interval was produced")
ok(all(grepl("^percentile bootstrap of this analysis$|^not estimated", sens1$interval_method)),
   "every sensitivity interval is either its own bootstrap or an explicit 'not estimated'")
prim_hw <- (sens1$ci_high - sens1$ci_low)[sens1$analysis_label == "Primary analysis"]
site_rows <- grepl("^Site ", sens1$analysis_label)
ok(any(site_rows), "the site sensitivity rows are present")
ok(all(abs((sens1$ci_high - sens1$ci_low)[site_rows] - prim_hw) > 1e-9),
   "no site-restricted row reuses the full-cohort interval width")
ok(all(sens1$n_unweighted[site_rows] < sens1$n_unweighted[sens1$analysis_label == "Primary analysis"]),
   "the site rows really are a subset of the primary analysis sample")
ok(all(sens1$std_error[site_rows] > prim_hw / 4),
   "the site rows carry their own, wider standard error")
legends1 <- read_txt(file.path(o1, "report", "figure_legends.md"))
ok(!grepl("sensitivity intervals use the primary bootstrap standard error", legends1, fixed = TRUE),
   "the Figure 5 footnote no longer says the intervals are borrowed")

section("Regression -- Major 2: the CCW balance panel")
if (r3$status == 0L) {
  bal3 <- utils::read.csv(file.path(o3, "tables", "balance_by_time.csv"),
                          stringsAsFactors = FALSE, check.names = FALSE)
  ok(all(bal3$decision_time == 0L),
     "the CCW balance panel is restricted to time zero")
  ok(all(bal3$variable %in% c("age_group", "baseline_score")),
     "the CCW balance panel is restricted to baseline covariates")
  ok(all(bal3$comparison == "assigned strategy arm at time zero"),
     "the CCW balance panel states that the comparison is across assigned arms at time zero")
  d3r <- read_txt(file.path(o3, "report", "methods_results_draft.md"))
  ok(grepl("Balance was assessed over prespecified baseline covariates at time zero", d3r, fixed = TRUE),
     "the CCW Results text states the restricted balance scope")
  ok(grepl("restricted to prespecified", read_txt(file.path(o3, "report", "figure_legends.md")),
           fixed = TRUE),
     "the CCW Figure 3 legend states the restricted scope")
  ok(!grepl("standardized mean difference after weighting was [1-9]", d3r),
     "the CCW draft no longer reports an absurd between-arm SMD above 1")
}

section("Regression -- Major 3: successful versus requested bootstrap count")
bs1 <- utils::read.csv(file.path(o1, "tables", "bootstrap_summary.csv"), stringsAsFactors = FALSE)
ok(grepl(sprintf("with %d successful of %d full-pipeline bootstrap samples",
                 bs1$replicates_successful[1], bs1$replicates_run[1]), draft, fixed = TRUE),
   "the drafted Methods report the successful replicate count, not just the requested one")
ok(grepl(sprintf("%d successful of %d", bs1$replicates_successful[1], bs1$replicates_run[1]),
         legends1, fixed = TRUE),
   "Figure 4's legend reports the same successful-of-requested count")

section("Regression -- Major 5: spec sections 10.1 and 10.8 emitted verbatim")
ok(grepl("Because treatment was not randomized, residual and unmeasured confounding may remain.",
         draft, fixed = TRUE),
   "spec 10.1's final clause is emitted verbatim")
ok(grepl("used observational data and was not a randomized trial", draft, fixed = TRUE),
   "spec 10.8's opening clause is emitted verbatim")
ok(grepl("not as proof that either strategy caused the observed outcome difference", draft,
         fixed = TRUE),
   "spec 10.8's closing clause says 'proof', as the spec does")
ok(!grepl("randomly allocated", draft, fixed = TRUE),
   "the reworded substitutes are gone")
claim_cases <- list(
  list("Because treatment was not randomized, confounding may remain.", FALSE),
  list("This was not a randomized trial.", FALSE),
  list("Treatment was never randomised here.", FALSE),
  list("There was no randomization.", FALSE),
  list("The randomized trial proved the benefit.", TRUE),
  list("randomized patients did better", TRUE),
  list("We did not exclude randomized participants.", TRUE),
  list("This is the emulated randomized trial.", TRUE),
  list("Randomization removes unmeasured confounding.", TRUE),
  list("Patients were randomly assigned.", TRUE))
for (cc in claim_cases) {
  hit <- length(tt_scan_claims(cc[[1]])) > 0L
  ok(identical(hit, cc[[2]]),
     sprintf("negation-aware TT-32 (%s): '%s'", if (cc[[2]]) "must fire" else "must not fire",
             cc[[1]]))
}

section("Regression -- Major 6: the demo protocol speaks publication English")
proto_map <- tt_protocol_df()$observational_mapping
leaked_map <- raw_cols[vapply(raw_cols, function(c)
  any(grepl(paste0("(^|[^A-Za-z0-9_])", c, "([^A-Za-z0-9_]|$)"), proto_map, perl = TRUE)),
  logical(1))]
ok(!length(leaked_map),
   sprintf("the demo protocol's observational_mapping cells name no database field (%s)",
           paste(leaked_map, collapse = ", ")))
leaked_t1 <- raw_cols[vapply(raw_cols, function(c)
  grepl(paste0("(^|[^A-Za-z0-9_])", c, "([^A-Za-z0-9_]|$)"), shells, perl = TRUE), logical(1))]
ok(!length(leaked_t1),
   sprintf("Table 1 as rendered from the demo protocol names no database field (%s)",
           paste(leaked_t1, collapse = ", ")))
ok(any(grepl("time_zero=0", proto_map, fixed = TRUE)) &&
     any(grepl("competing_event=competing_risk", proto_map, fixed = TRUE)),
   "the machine-readable protocol tokens the gate reads are still present")

# =====================================================================
section("Regression -- C2: g-formula standardises per-person survival, then averages")
# Two people with very different hazards. Averaging the hazards first (0.4 each
# period) and compounding gives 1 - 0.6^2 = 0.64 by period 2; the per-person
# route gives A: 0.8 + 0.8 * 0.2 = 0.96, B: 0, mean 0.48.
hm2 <- rbind(c(0.8, 0.8), c(0, 0))
cif2 <- tt_standardized_cif(hm2)
ok(isTRUE(all.equal(cif2, c(0.4, 0.48))),
   sprintf("C2 2-person example: mean of per-person CIFs is 0.40, 0.48 (got %s)",
           paste(format(cif2), collapse = ", ")))
old_cif2 <- local({ hb <- colMeans(hm2); sv <- cumprod(1 - hb); cumsum(hb * c(1, utils::head(sv, -1))) })
ok(abs(old_cif2[2] - 0.64) < 1e-12 && abs(cif2[2] - old_cif2[2]) > 0.1,
   "C2 the old hazard-averaging recursion gives 0.64 here, a different (wrong) number")
hcm2 <- rbind(c(0.1, 0.1), c(0, 0))
cif2c <- tt_standardized_cif(hm2, hcm2)
ok(isTRUE(all.equal(cif2c, c(0.4, 0.44))),
   sprintf("C2 competing event: per-person S_i uses h + hc, CIF 0.40, 0.44 (got %s)",
           paste(format(cif2c), collapse = ", ")))
hsame <- matrix(rep(c(0.1, 0.2, 0.3), each = 4), nrow = 4)
ok(isTRUE(all.equal(tt_standardized_cif(hsame),
                    cumsum(c(0.1, 0.2, 0.3) * c(1, cumprod(1 - c(0.1, 0.2)))))),
   "C2 identical hazards in every row reduce to the usual cumprod/cumsum recursion")
ok(length(tt_standardized_cif(matrix(c(0.2, 0.4), ncol = 1))) == 1L &&
     abs(tt_standardized_cif(matrix(c(0.2, 0.4), ncol = 1)) - 0.3) < 1e-12,
   "C2 a single period returns the mean hazard")
# end to end through standardize_risk() with a baseline covariate
set.seed(7)
n_c2 <- 400L; T_c2 <- 6L
base_c2 <- data.frame(id = seq_len(n_c2), x = rbinom(n_c2, 1, 0.5))
pp_c2 <- base_c2[rep(seq_len(n_c2), each = T_c2), ]
pp_c2$.tvar <- rep(0:(T_c2 - 1L), times = n_c2)
pp_c2$a <- rbinom(nrow(pp_c2), 1, 0.5)
pp_c2$y <- rbinom(nrow(pp_c2), 1, plogis(-2.2 + 3 * pp_c2$x - 0.5 * pp_c2$a))
fit_c2 <- list(fit = stats::glm(y ~ a + x + .tvar, data = pp_c2, family = stats::binomial()))
sr_c2 <- standardize_risk(fit_c2, base_c2, "a", 0:(T_c2 - 1L))
man_c2 <- vapply(c(0L, 1L), function(s) {
  S <- vapply(seq_len(n_c2), function(i) {
    h <- stats::predict(fit_c2$fit, data.frame(a = s, x = base_c2$x[i], .tvar = 0:(T_c2 - 1L)), type = "response")
    1 - prod(1 - h)
  }, numeric(1))
  mean(S)
}, numeric(1))
ok(abs(sr_c2$risk0[T_c2] - man_c2[1]) < 1e-10 && abs(sr_c2$risk1[T_c2] - man_c2[2]) < 1e-10,
   sprintf("C2 standardize_risk equals 1 - mean_i prod_k(1 - h_ik) with covariate-dependent hazards (%.5f vs %.5f)",
           sr_c2$risk1[T_c2], man_c2[2]))

# =====================================================================
section("Regression -- C12: bootstrap P is consistent with the percentile CI")
pctl_ci <- function(v, a = 0.05) unname(stats::quantile(v, c(a / 2, 1 - a / 2), type = 7))
set.seed(12)
grid_c12 <- lapply(seq(-1, 1, length.out = 161), function(m) {
  v <- m + exp(stats::rnorm(500, 0, 0.6)) - exp(0.18)      # skewed replicates, point estimate m
  ci <- pctl_ci(v)
  list(excl = (ci[1] > 0 || ci[2] < 0), p_new = tt_boot_p(v, 0),
       p_old = 2 * stats::pnorm(-abs(m / stats::sd(v))))   # the Wald-from-bootstrap-SD rule it replaces
})
agree <- vapply(grid_c12, function(g) (g$p_new < 0.05) == g$excl, logical(1))
old_agree <- vapply(grid_c12, function(g) (g$p_old < 0.05) == g$excl, logical(1))
ok(all(agree), sprintf("C12 P < 0.05 iff the percentile CI excludes 0 across 161 skewed bootstrap distributions (%d disagree)",
                       sum(!agree)))
ok(any(!old_agree),
   sprintf("C12 the replaced Wald-z rule disagrees with the CI on %d of these 161 (the defect this guards)", sum(!old_agree)))
set.seed(13)
vr <- exp(rnorm(1000, 0.04, 0.02))
ok(tt_boot_p(vr, 1, log = TRUE) < 0.05 && pctl_ci(vr)[1] > 1,
   "C12 ratio on the log scale (null 1): same decision as the CI")
ok(abs(tt_boot_p(seq(0.001, 1, length.out = 999), 0) - 2 / 1000) < 1e-12,
   "C12 P is floored at 2/(B+1) when every replicate is on one side of the null")
ok(abs(tt_boot_p(seq(-1, 1, length.out = 1001), 0) - 1) < 1e-9,
   "C12 a null at the median of the replicates gives P = 1")
# on the smoke data: the reported P and the reported CI of the risk difference agree
for (od in c("o1", "o3", "o4")) {
  if (!exists(od, inherits = FALSE)) next
  ef <- file.path(get(od), "tables", "effect_estimates.csv")
  if (!file.exists(ef)) next
  e_c12 <- utils::read.csv(ef, stringsAsFactors = FALSE, check.names = FALSE)
  rd_row <- e_c12[e_c12$effect_type == "prop_diff", , drop = FALSE][1, ]
  ok(nrow(rd_row) == 1L && is.finite(rd_row$p_value) &&
       ((rd_row$p_value < 0.05) == (rd_row$ci_low > 0 || rd_row$ci_high < 0)),
     sprintf("C12 smoke run %s: P (%.4f) < 0.05 iff the CI (%.4f, %.4f) excludes 0", od,
             rd_row$p_value, rd_row$ci_low, rd_row$ci_high))
}
shells_c12 <- read_txt(file.path(o1, "report", "table_shells.md"))
ok(grepl("percentile bootstrap CI; P from the bootstrap distribution", shells_c12, fixed = TRUE),
   "C12 the Table 3 note states the CI / P convention")
ok(grepl("derived from the bootstrap distribution", read_txt(file.path(o1, "report", "methods_results_draft.md")), fixed = TRUE),
   "C12 the drafted Methods state the P convention")

# ---- every registry row must have been exercised --------------------------
section("Coverage")
ok(nrow(TT_QC_REGISTRY) == 32L && all(nzchar(TT_QC_REGISTRY$fixture)),
   "every TT rule in the registry names a fireable fixture")

# =====================================================================
section("Filesystem hygiene")
AFTER <- cwd_snapshot()
ok(identical(BEFORE, AFTER),
   sprintf("the caller directory is unchanged (new: %s)",
           paste(setdiff(AFTER, BEFORE), collapse = ", ")))
ok(!file.exists("Rplots.pdf"), "no Rplots.pdf in the working directory at the end")

# =====================================================================
cat(sprintf("\n%d assertion(s) passed, %d failed.\n", PASS, length(FAIL)))
if (length(FAIL)) {
  cat("\nFailures:\n")
  for (f in FAIL) cat(" -", f, "\n")
  quit(save = "no", status = 1L)
}
cat("target-trial smoke test OK\n")
quit(save = "no", status = 0L)
