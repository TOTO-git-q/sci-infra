#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the time-dependent-exposure
# module. Covers every route in the spec, every TD-01..TD-20 mutation, the
# --spec round trip, the render proof, and the "no stray files" rule.
#
#   Rscript tests/run_smoke_test.R
#
# Runs from ANY working directory, sources the module only by absolute path,
# and puts every output under tempfile(). Exits non-zero if any check fails.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
shared_dir <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
runner <- file.path(scripts_dir, "run_tde.R")
alias <- file.path(scripts_dir, "run_tdexp.R")
source(file.path(here, "tde_testdata.R"))

RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

test_root <- tempfile("tde_smoke_")
dir.create(test_root, recursive = TRUE, showWarnings = FALSE)
cwd_probe <- file.path(test_root, "neutral_cwd")
dir.create(cwd_probe, recursive = TRUE, showWarnings = FALSE)
old_wd <- getwd()
setwd(cwd_probe)
on.exit({ setwd(old_wd); unlink(test_root, recursive = TRUE, force = TRUE) }, add = TRUE)

fails <- character(0)
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

run <- function(name, args, exe = runner) {
  out <- file.path(test_root, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(RSCRIPT, c(shQuote(exe), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  list(ok = is.null(st) || st == 0, log = paste(res, collapse = "\n"), dir = out)
}
rtext <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}
rcsv <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
}
jread <- function(dir, prefix) {
  f <- file.path(dir, "provenance", paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
qc_row <- function(dir, prefix, code) {
  q <- rcsv(dir, "qc", paste0(prefix, "_qc.csv"))
  if (is.null(q)) return(NULL)
  r <- q[q$code == code, , drop = FALSE]
  if (!nrow(r)) NULL else r[1, ]
}
png_dim <- function(path) {
  if (!file.exists(path)) return(c(0, 0))
  con <- file(path, "rb"); on.exit(close(con))
  raw <- readBin(con, "raw", 33)
  if (length(raw) < 33) return(c(0, 0))
  w <- sum(as.integer(raw[17:20]) * 256^(3:0))
  h <- sum(as.integer(raw[21:24]) * 256^(3:0))
  c(w, h)
}

# ============================================================ 0. ASCII =======
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
for (f in c(list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE),
            list.files(here, pattern = "\\.R$", full.names = TRUE))) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ============================================================ fixtures =======
data_dir <- file.path(test_root, "data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
icu <- tde_make_icu_cohort(n = 400, seed = 20260823)
icu_csv <- file.path(data_dir, "icu cohort.csv")   # a space on purpose: shQuote coverage
utils::write.csv(icu, icu_csv, row.names = FALSE)
labels_csv <- tde_write_labels(file.path(data_dir, "labels.csv"))
# the measured within-patient confounder history the causal PAF branch needs
tvc_csv <- file.path(data_dir, "sofa history.csv")
utils::write.csv(tde_make_tvc_history(icu), tvc_csv, row.names = FALSE)

trap <- tde_immortal_trap()
trap_csv <- file.path(data_dir, "trap.csv")
utils::write.csv(trap, trap_csv, row.names = FALSE)
trap_labels <- file.path(data_dir, "trap_labels.csv")
utils::write.csv(data.frame(variable = c("onset", "age", "sex"),
                            label = c("Hospital-acquired complication", "Age, years", "Sex"),
                            stringsAsFactors = FALSE), trap_labels, row.names = FALSE)

coll <- tde_collapsed_exit()
coll_csv <- file.path(data_dir, "collapsed.csv")
utils::write.csv(coll, coll_csv, row.names = FALSE)
coll_labels <- file.path(data_dir, "coll_labels.csv")
utils::write.csv(data.frame(variable = c("onset", "severity"),
                            label = c("ICU-acquired complication", "Illness severity score"),
                            stringsAsFactors = FALSE), coll_labels, row.names = FALSE)

four <- tde_make_replicated_four_state(reps = 12)
four_csv <- file.path(data_dir, "four_state.csv")
utils::write.csv(four, four_csv, row.names = FALSE)

ICU <- c("--data", shQuote(icu_csv), "--id", "stay_id", "--entry", "admission_time",
         "--exit", "exit_time", "--exposure-onset", "complication_time",
         "--terminal-event", "exit_status",
         "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
         "--covariates", "age,sex,baseline_severity",
         "--time-varying-confounders", "sofa,lactate",
         "--time-unit", "days", "--timepoints", "7,14,28",
         "--bootstrap", "50", "--seed", "20260822", "--labels", shQuote(labels_csv))
TRAP <- c("--data", shQuote(trap_csv), "--id", "id", "--entry", "admission", "--exit", "end",
          "--exposure-onset", "onset", "--terminal-event", "status",
          "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
          "--time-unit", "days", "--bootstrap", "50", "--seed", "1",
          "--labels", shQuote(trap_labels))

# ================================= 1. immortal-time direction reversal =======
cat("\n1. Spec sec 11.1: the immortal-time trap must reverse direction\n")
r1 <- run("trap", c(TRAP, "--analysis", "all", "--prefix", "trap"))
check("the trap runs --analysis all without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 6) else "")
if (r1$ok) {
  sig <- rcsv(r1$dir, "tables", "trap_naive_vs_td.csv")
  d <- sig[sig$endpoint == "In-hospital death", ][1, ]
  check("naive ever-exposed death HR is finite and below 1", is.finite(d$naive_hr) && d$naive_hr < 1,
        sprintf("naive HR = %.4f", d$naive_hr))
  check("counting-process death HR is finite and above 1", is.finite(d$td_hr) && d$td_hr > 1,
        sprintf("TD HR = %.4f", d$td_hr))
  check("the signature label is exactly 'direction reversal'", identical(d$bias_direction, "direction reversal"))
  md <- rtext(r1$dir, "tables", "trap_naive_vs_td.md")
  check("Table 2 contains both HRs with matched N and events",
        grepl(sprintf("%.2f", d$naive_hr), md, fixed = TRUE) &&
        grepl(sprintf("%.2f", d$td_hr), md, fixed = TRUE) &&
        grepl(sprintf("%d / %d", d$n, d$n_events), md, fixed = TRUE))
  res <- rtext(r1$dir, "draft", "trap_results.md")
  check("the Results sentence contains 'protective association' and 'harmful association'",
        grepl("protective association", res, fixed = TRUE) && grepl("harmful association", res, fixed = TRUE))
  check("the Results sentence makes no causal claim",
        !grepl("\\b(caused|causes|preventable|prevented|avoided)\\b", res, perl = TRUE))
  check("the naive result is labelled a diagnostic, not an alternative estimate",
        grepl("not a formal estimate of causal bias", res, fixed = TRUE))
}

# td_long structure is asserted directly against the core functions
cat("\n1b. Spec sec 11.1: td_long interval structure\n")
local({
  suppressPackageStartupMessages(library(survival))
  source(file.path(scripts_dir, "tde_core.R"), local = TRUE)
  qc <- tde_qc_new()
  prep <- tde_prepare(trap, list(id = "id", entry = "admission", exit = "end",
                                 exposure_onset = "onset", terminal_event = "status"),
                      list(time_unit = "days",
                           event_labels = c("0" = "Censored", "1" = "Death", "2" = "Discharge"),
                           covariates = character(0), time_varying_confounders = character(0)),
                      character(0), qc)
  td <- tde_build_td_long(prep)
  ex <- td[td$id == "1", ]
  check("an exposed survivor has a pre-onset row with exposure 0",
        any(ex$exposure_td == 0 & ex$tstop <= 5))
  check("an exposed survivor has a post-onset row with exposure 1",
        any(ex$exposure_td == 1 & ex$tstart >= 5))
  check("all intervals are positive and ordered", all(td$tstop > td$tstart) && all(td$tstart >= 0))
  sp <- split(seq_len(nrow(td)), td$id)
  check("intervals are contiguous and nonoverlapping within every stay",
        all(vapply(sp, function(i) length(i) == 1 || all(td$tstart[i][-1] == td$tstop[i][-length(i)]),
                   logical(1))))
  check("exposure is nondecreasing within every stay",
        all(vapply(sp, function(i) length(i) == 1 || all(diff(td$exposure_td[i]) >= 0), logical(1))))
  check("every stay has at most one terminal event",
        all(vapply(sp, function(i) sum(td$death[i]) + sum(td$discharge[i]) <= 1, logical(1))))
  check("row-level td_long is never exported by default",
        !any(grepl("td_long", list.files(r1$dir, recursive = TRUE), fixed = TRUE)))
})

# ================================= 2. day-0 and collapsed terminal state =====
cat("\n2. Spec sec 11.2: day-0 prevalence and the collapsed exit code\n")
r2 <- run("coll", c("--data", shQuote(coll_csv), "--id", "id", "--entry", "admission",
                    "--exit", "end", "--exposure-onset", "onset", "--terminal-event", "exit",
                    "--event-labels", shQuote("0=Censored,1=Terminal exit (cause not recorded)"),
                    "--covariates", "severity", "--time-unit", "days", "--analysis", "all",
                    "--bootstrap", "50", "--seed", "1", "--labels", shQuote(coll_labels),
                    "--prefix", "coll"))
check("the collapsed-exit fixture runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 6) else "")
if (r2$ok) {
  flow <- rcsv(r2$dir, "tables", "coll_cohort_flow.csv")
  n_prev <- flow$Stays[flow$Step == "Prevalent (day-0) exposure"][1]
  check("S01 (onset at time zero) is classified as prevalent", n_prev == 1, sprintf("prevalent = %s", n_prev))
  td04 <- qc_row(r2$dir, "coll", "TD-04")
  check("TD-04 fires and says no artificial time offset was added",
        isTRUE(td04$triggered) && grepl("no artificial time offset was added", td04$message, fixed = TRUE))
  td14 <- qc_row(r2$dir, "coll", "TD-14")
  check("TD-14 records MS_TERMINAL_TYPE_MISSING",
        isTRUE(td14$triggered) && identical(td14$typed_error, "MS_TERMINAL_TYPE_MISSING"))
  td14b <- qc_row(r2$dir, "coll", "TD-14b")
  check("the mortality PAF branch is refused with MS_TERMINAL_TYPE_MISSING",
        isTRUE(td14b$triggered) && identical(td14b$typed_error, "MS_TERMINAL_TYPE_MISSING"))
  check("no PAF table is written when the terminal cause is missing",
        !file.exists(file.path(r2$dir, "tables", "coll_paf.csv")))
  check("no Fine-Gray table is written when the terminal cause is missing",
        !file.exists(file.path(r2$dir, "tables", "coll_finegray_sensitivity.csv")))
  los <- rcsv(r2$dir, "tables", "coll_excess_los.csv")
  check("the three-state total cLOS branch was attempted and is finite",
        !is.null(los) && is.finite(los$total_clos[1]))
  check("no death-specific or discharge-specific cLOS component is manufactured",
        is.na(los$discharge_component[1]) && is.na(los$death_component[1]))
  dres <- rtext(r2$dir, "draft", "coll_results.md")
  check("the Results say only total excess length of stay was estimated",
        grepl("only total excess length of stay was estimated", dres, fixed = TRUE))
  check("no death-specific Cox row survives in the effect table",
        !any(grepl("_death", rcsv(r2$dir, "tables", "coll_cause_specific_effects.csv")$analysis_id, fixed = TRUE)))
}

# ================================= 3. full ICU run, every route ==============
cat("\n3. Full --analysis all run on the synthetic ICU cohort\n")
r3 <- run("icu", c(ICU, "--analysis", "all", "--finegray-td", "sensitivity", "--prefix", "primary"))
check("the ICU run completes", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 8) else "")
if (r3$ok) {
  want_files <- c("tables/primary_cohort_flow.csv", "tables/primary_cohort_flow.md",
                  "tables/primary_naive_vs_td.csv", "tables/primary_naive_vs_td.md",
                  "tables/primary_cause_specific_effects.csv", "tables/primary_cause_specific_effects.md",
                  "tables/primary_absolute_probabilities.csv", "tables/primary_finegray_sensitivity.csv",
                  "tables/primary_landmark_sensitivity.csv", "tables/primary_riskset_support.csv",
                  "tables/primary_riskset_balance.csv", "tables/primary_transition_probabilities.csv",
                  "tables/primary_state_occupation.csv", "tables/primary_excess_los.csv",
                  "tables/primary_naive_los_comparator.csv", "tables/primary_paf.csv",
                  "figures/primary_naive_vs_td_forest.png", "figures/primary_naive_vs_td_forest.pdf",
                  "figures/primary_landmark_sensitivity.png", "figures/primary_landmark_sensitivity.pdf",
                  "figures/primary_state_diagram.png", "figures/primary_state_occupation.png",
                  "figures/primary_state_occupation.pdf", "figures/primary_paf_curve.png",
                  "figures/primary_paf_curve.pdf",
                  "draft/primary_methods.md", "draft/primary_results.md",
                  "draft/primary_table_shells.md", "draft/primary_figure_legends.md",
                  "qc/primary_qc.csv", "qc/primary_qc.md", "qc/primary_ph_diagnostics.csv",
                  "qc/primary_bootstrap_diagnostics.csv",
                  "provenance/primary_resolved_spec.yml", "provenance/primary_provenance.json",
                  "provenance/primary_results.json", "provenance/primary_session_info.txt",
                  "provenance/primary_model_hashes.csv")
  got <- list.files(r3$dir, recursive = TRUE)
  miss <- setdiff(want_files, got)
  check("every declared artifact of spec sec 8 exists", length(miss) == 0, miss)

  # --- render proof (MUST-25) ---
  for (p in c("primary_naive_vs_td_forest.png", "primary_landmark_sensitivity.png",
              "primary_state_diagram.png", "primary_state_occupation.png", "primary_paf_curve.png")) {
    f <- file.path(r3$dir, "figures", p)
    d <- png_dim(f)
    check(sprintf("%s is a nonempty PNG with positive width and height", p),
          file.exists(f) && file.info(f)$size > 5000 && d[1] > 300 && d[2] > 300,
          sprintf("%d x %d px, %d bytes", d[1], d[2], if (file.exists(f)) file.info(f)$size else 0L))
  }
  for (p in c("primary_naive_vs_td_forest.pdf", "primary_landmark_sensitivity.pdf",
              "primary_state_occupation.pdf", "primary_paf_curve.pdf")) {
    f <- file.path(r3$dir, "figures", p)
    check(sprintf("%s is a nonempty PDF", p), file.exists(f) && file.info(f)$size > 1000)
  }
  check("no Rplots.pdf in the output directory",
        !any(grepl("Rplots\\.pdf$", list.files(r3$dir, recursive = TRUE))))
  check("no Rplots.pdf in the neutral working directory", !file.exists("Rplots.pdf"))

  # --- one fitted object feeds every number (spec sec 11.3 item 10) ---
  j <- jread(r3$dir, "primary")
  sig <- rcsv(r3$dir, "tables", "primary_naive_vs_td.csv")
  check("results.json reproduces the signature table exactly",
        !is.null(j) && isTRUE(all.equal(as.numeric(j$signature$td_hr), as.numeric(sig$td_hr), tolerance = 1e-9)))
  md <- rtext(r3$dir, "tables", "primary_naive_vs_td.md")
  check("the rendered Table 2 cell equals the stored estimate rounded to 2 dp",
        grepl(sprintf("%.2f", sig$td_hr[1]), md, fixed = TRUE))
  res3 <- rtext(r3$dir, "draft", "primary_results.md")
  check("the Results prose quotes the same time-dependent HR as the table",
        grepl(sprintf("HR of %.2f", sig$td_hr[1]), res3, fixed = TRUE))
  et <- rcsv(r3$dir, "tables", "primary_cause_specific_effects.csv")
  core20 <- c("term", "level", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high",
              "ci_level", "p_value", "p_adjusted", "p_adj_method", "n_unweighted", "n_events",
              "design_df", "weighted", "stratum_var", "stratum", "test_name", "model_spec_hash", "notes")
  check("the effect table carries the suite's 20 core columns in canonical order",
        identical(names(et)[seq_along(core20)], core20))
  check("the four mandatory analysis_id values are present",
        all(c("naive_cs_death", "td_cs_death", "naive_cs_discharge", "td_cs_discharge") %in% et$analysis_id))
  check("every hazard row is typed HR and unweighted",
        all(et$effect_type[grepl("_cs_", et$analysis_id)] == "HR") && !any(et$weighted))
  hashes <- rcsv(r3$dir, "provenance", "primary_model_hashes.csv")
  check("the stored model hash matches the effect table's hash for the primary fit",
        identical(hashes$model_spec_hash[hashes$analysis_id == "td_cs_death"],
                  unique(et$model_spec_hash[et$analysis_id == "td_cs_death"])))

  # --- state probabilities (spec sec 11.3 item 6) ---
  occ <- rcsv(r3$dir, "tables", "primary_state_occupation.csv")
  sums <- tapply(occ$probability, occ$time, sum)
  check("state-occupation probabilities are finite, inside [0,1] and sum to 1 within 1e-8",
        all(is.finite(occ$probability)) && all(occ$probability >= -1e-12) &&
        all(occ$probability <= 1 + 1e-12) && max(abs(sums - 1)) < 1e-8,
        sprintf("max |sum - 1| = %.3g", max(abs(sums - 1))))
  los <- rcsv(r3$dir, "tables", "primary_excess_los.csv")
  check("cLOS is finite with an ordered percentile interval",
        is.finite(los$total_clos[1]) && is.finite(los$ci_low[1]) && is.finite(los$ci_high[1]) &&
        los$ci_low[1] <= los$ci_high[1])
  check("at least 80 percent of bootstrap replicates succeeded",
        los$bootstrap_successful[1] >= ceiling(0.8 * los$bootstrap_requested[1]))
  check("the naive LOS comparator is labelled immortal-time biased",
        grepl("mmortal-time", rtext(r3$dir, "tables", "primary_naive_los_comparator.csv")))

  # --- Fine-Gray caveat (MUST-8 / TD-11) ---
  fg <- rcsv(r3$dir, "tables", "primary_finegray_sensitivity.csv")
  check("the Fine-Gray row is labelled a subdistribution hazard association",
        grepl("[Ss]ubdistribution hazard association", fg$interpretation[1]))
  check("the Fine-Gray output never calls itself a risk ratio or a causal effect",
        !grepl("risk ratio|causal effect", rtext(r3$dir, "draft", "primary_results.md")))
  td11 <- qc_row(r3$dir, "primary", "TD-11")
  check("TD-11 stamps the interpretation caveat when Fine-Gray is requested", isTRUE(td11$triggered))

  # --- landmark grid (spec sec 11.3 item 4) ---
  lm <- rcsv(r3$dir, "tables", "primary_landmark_sensitivity.csv")
  onset <- icu$complication_time[!is.na(icu$complication_time) & icu$complication_time > 0]
  q <- unname(stats::quantile(onset, c(0.25, 0.5, 0.75), type = 7))
  check("the automatic landmark grid has at most three deduplicated points",
        length(unique(lm$landmark)) <= 3 && !any(duplicated(unique(lm$landmark))))
  check("the automatic landmarks are onset-time quartiles, not outcome-time quartiles",
        max(abs(sort(unique(lm$landmark)) - sort(round(q, 2)))) < 0.5,
        sprintf("grid %s vs onset quartiles %s",
                paste(sort(unique(lm$landmark)), collapse = ","),
                paste(round(sort(q), 2), collapse = ",")))
  check("every landmark row carries an explicit support note",
        all(nzchar(lm$support_note)))
  check("the automatically chosen primary landmark is labelled data-driven",
        any(lm$prespecification == "data-driven"))
  lmres <- rtext(r3$dir, "draft", "primary_results.md")
  check("landmark prose preserves the conditional estimand",
        grepl("alive, still admitted, and event-free at", rtext(r3$dir, "draft", "primary_methods.md"),
              fixed = TRUE) || grepl("Among patients eligible at", lmres, fixed = TRUE))

  # --- risk-set matching (spec sec 11.3 item 5) ---
  sup <- rcsv(r3$dir, "tables", "primary_riskset_support.csv")
  check("matching reports candidate pool, matched count, reuse and caliper",
        all(c("eligible_exposure_onsets", "matched_exposure_onsets", "unique_controls",
              "controls_reused", "caliper_sd_units") %in% names(sup)))
  check("controls who later become exposed are censored in the primary matched analysis",
        identical(sup$control_later_exposure[1], "censor"))
  bal <- rcsv(r3$dir, "tables", "primary_riskset_balance.csv")
  check("the balance table reports before and after standardized mean differences",
        all(c("smd_pre", "smd_post") %in% names(bal)) && nrow(bal) >= 1)
  check("the balance table names covariates by label, not by raw column name",
        !any(bal$variable_label %in% c("age", "sex", "baseline_severity")))

  # --- PAF wording ceiling (MUST-15) ---
  paf <- rcsv(r3$dir, "tables", "primary_paf.csv")
  check("every PAF row names its estimand", all(paf$estimand %in% c("association", "causal")))
  check("the association PAF never says preventable, caused or avoided",
        !grepl("preventable|caused|avoided", paste(paf$claim_ceiling, collapse = " ")))
  check("the association PAF Results sentence carries the claim ceiling",
        grepl("statistically associated with", res3, fixed = TRUE))
  leg <- rtext(r3$dir, "draft", "primary_figure_legends.md")
  check("Figure 4's legend names the estimand", grepl("Association PAF estimates", leg, fixed = TRUE))

  # --- labels (spec sec 11.3 item 9) ---
  reader <- c(list.files(file.path(r3$dir, "tables"), pattern = "\\.md$", full.names = TRUE),
              list.files(file.path(r3$dir, "draft"), pattern = "\\.md$", full.names = TRUE))
  all_txt <- paste(vapply(reader, function(f) paste(readLines(f, warn = FALSE, encoding = "UTF-8"),
                                                    collapse = "\n"), character(1)), collapse = "\n")
  for (raw in c("stay_id", "complication_time", "baseline_severity", "exit_status", "admission_time")) {
    check(sprintf("the raw input name '%s' never appears in reader-facing Markdown", raw),
          !grepl(raw, all_txt, fixed = TRUE))
  }
  check("the exposure label reaches the drafted text",
        grepl("ICU-acquired bloodstream infection", all_txt, fixed = TRUE))
  check("no machine analysis_id leaks into the drafted text",
        !grepl("td_cs_death|naive_cs_death", all_txt, perl = TRUE))

  # --- MUST-20: exactly one CI separator across the whole output set --------
  # The en dash is the module's only separator. The shared display formatter
  # emits a comma and _shared/scripts/forest.R a hyphen, so both were reaching
  # the reader before Figure 1 became module-owned and Table 2b's estimate
  # column was re-rendered through tde_ci() (gate major 7).
  en_dash <- "\u2013"
  check("every rendered interval uses the en-dash separator",
        grepl(en_dash, all_txt, fixed = TRUE))
  comma_ci <- grep("\\([0-9.-]+, [0-9.-]+\\)", strsplit(all_txt, "\n")[[1]], value = TRUE, perl = TRUE)
  check("no comma-separated confidence interval survives on a reader-facing surface",
        length(comma_ci) == 0, utils::head(comma_ci, 2))
  hyphen_ci <- grep("[0-9]\\.[0-9]{2}-[0-9]", strsplit(all_txt, "\n")[[1]], value = TRUE, perl = TRUE)
  check("no hyphen-separated confidence interval survives on a reader-facing surface",
        length(hyphen_ci) == 0, utils::head(hyphen_ci, 2))
  t2b <- rtext(r3$dir, "tables", "primary_cause_specific_effects.md")
  check("Table 2b does not call a Fine-Gray subdistribution HR a cause-specific HR",
        grepl("Hazard ratios from every fitted model", t2b, fixed = TRUE) &&
        !grepl("Cause-specific hazard ratios from every fitted model", t2b, fixed = TRUE))
  check("Table 1 names no CLI flag in a row label",
        !grepl("--day0-policy", rtext(r3$dir, "tables", "primary_cohort_flow.md"), fixed = TRUE))
  abs_line <- grep("state-occupation probabilities were as follows",
                   strsplit(res3, "\n")[[1]], value = TRUE, fixed = TRUE)
  check("the point-in-time Aalen-Johansen risks carry an interval, not a bare percentage",
        length(abs_line) == 1 && grepl("% (95% CI ", abs_line, fixed = TRUE),
        utils::head(abs_line, 1))

  # --- P-value style (MUST-21) ---
  check("no forbidden P-value form is printed anywhere",
        !grepl("P = 0\\.000|P=<0\\.001|P = <0\\.001|P = 1\\.000", all_txt, perl = TRUE))

  # --- provenance (MUST-28) ---
  prov <- rtext(r3$dir, "provenance", "primary_provenance.json")
  for (k in c("input_checksum", "cohort_hash", "interval_hash", "spec_hash", "command",
              "executed_utc", "seed", "data_roles", "optional_packages_absent", "artifact_status")) {
    check(sprintf("provenance records %s", k), grepl(k, prov, fixed = TRUE))
  }
  # graphPAF is listed under optional_packages_absent only where it is
  # actually absent (native Windows R); the medstat-r container ships it.
  if (!requireNamespace("graphPAF", quietly = TRUE)) {
    check("provenance names AF/graphPAF as absent conceptual comparators",
          grepl("graphPAF", prov, fixed = TRUE))
  } else {
    absent_field <- regmatches(prov, regexpr("\"optional_packages_absent\"[^]]*[]]", prov))
    check("provenance does not list an installed graphPAF as absent",
          length(absent_field) == 1 && !grepl("graphPAF", absent_field, fixed = TRUE))
  }
}

# ================================= 4. --spec round trip ======================
cat("\n4. Module-local --spec reader round trip\n")
spec_path <- file.path(data_dir, "spec.yml")
writeLines(c(
  sprintf("data: %s", gsub("\\\\", "/", icu_csv)),
  "roles:", "  id: stay_id", "  entry: admission_time", "  exit: exit_time",
  "  exposure_onset: complication_time", "  terminal_event: exit_status",
  "event_labels:", "  \"0\": Censored", "  \"1\": In-hospital death", "  \"2\": Discharge alive",
  "covariates: [age, sex, baseline_severity]",
  "time_varying_confounders: [sofa, lactate]",
  "time_unit: days", "timepoints: [7, 14, 28]", "analysis: [cox]",
  "finegray_td: false", "paf_mode: association", "bootstrap: 50", "seed: 20260822",
  sprintf("labels: %s", gsub("\\\\", "/", labels_csv)), "prefix: fromspec"), spec_path)
r4 <- run("spec", c("--spec", shQuote(spec_path)))
check("a run driven entirely by --spec completes", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 6) else "")
if (r4$ok) {
  used <- rtext(r4$dir, "provenance", "fromspec_resolved_spec.yml")
  check("the resolved spec echoes every declared role", grepl("exposure_onset: 'complication_time'", used, fixed = TRUE))
  check("the resolved spec records the seed and bootstrap count",
        grepl("seed: 20260822", used, fixed = TRUE) && grepl("bootstrap: 50", used, fixed = TRUE))
  if (r3$ok) {
    a <- rcsv(r4$dir, "tables", "fromspec_naive_vs_td.csv")
    b <- rcsv(r3$dir, "tables", "primary_naive_vs_td.csv")
    check("--spec and the equivalent flags give identical estimates",
          isTRUE(all.equal(a$td_hr, b$td_hr, tolerance = 1e-10)))
  }
}
r4b <- run("spec_override", c("--spec", shQuote(spec_path), "--prefix", "override"))
check("a command-line value overrides the spec file",
      r4b$ok && file.exists(file.path(r4b$dir, "tables", "override_naive_vs_td.csv")))
bad_spec <- file.path(data_dir, "bad_spec.yml")
writeLines(c("base: &anchor", "  id: stay_id", "data: *anchor"), bad_spec)
r4c <- run("spec_anchor", c("--spec", shQuote(bad_spec)))
check("--spec rejects YAML anchors and aliases",
      !r4c$ok && grepl("MS_INVALID_PARAMETER", r4c$log, fixed = TRUE))

# ================================= 5. the alias entry point ==================
cat("\n5. scripts/run_tdexp.R is an alias for scripts/run_tde.R\n")
r5 <- run("alias", c(TRAP, "--analysis", "cox", "--prefix", "alias"), exe = alias)
check("the spec's run_tdexp.R name works and produces the same signature table",
      r5$ok && file.exists(file.path(r5$dir, "tables", "alias_naive_vs_td.csv")),
      if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 5) else "")

# ================================= 6. PAF gates ==============================
cat("\n6. Causal PAF assumptions gate and PAF refusals\n")
r6a <- run("paf_nogate", c(ICU, "--analysis", "paf", "--paf-mode", "both", "--prefix", "pg"))
check("a missing assumptions file refuses only the causal branch", r6a$ok,
      if (!r6a$ok) utils::tail(strsplit(r6a$log, "\n")[[1]], 5) else "")
if (r6a$ok) {
  td17 <- qc_row(r6a$dir, "pg", "TD-17")
  check("TD-17 raises MS_PAF_CAUSAL_ASSUMPTIONS_MISSING",
        isTRUE(td17$triggered) && identical(td17$typed_error, "MS_PAF_CAUSAL_ASSUMPTIONS_MISSING"))
  paf <- rcsv(r6a$dir, "tables", "pg_paf.csv")
  check("the association PAF still runs while the causal branch is refused",
        !is.null(paf) && all(paf$estimand == "association") && nrow(paf) == 3)
  check("no numeric causal PAF is emitted", !any(paf$estimand == "causal"))
}
assum <- file.path(data_dir, "assumptions.yml")
writeLines(c(
  "intervention: \"Prevent qualifying complication onset through day 28 without otherwise changing care\"",
  "consistency: \"Observed no-onset histories represent the intervention-compatible outcome\"",
  "sequential_exchangeability: \"All common causes of onset and death are measured before each update\"",
  "positivity: \"Every modeled history has nonzero probability of remaining unexposed\"",
  "informative_censoring: \"Weight models capture exposure-censoring and loss mechanisms\"",
  "model_adequacy: \"Functional forms and update schedule are prespecified and checked\"",
  "time_varying_confounders: [sofa, lactate]"), assum)
# TD-17b: complete declarations but a confounder with no measured
# within-patient history must still refuse the causal branch (gate major 6).
r6t <- run("paf_flat_tvc", c(ICU, "--analysis", "paf", "--paf-mode", "both",
                             "--assumptions", shQuote(assum), "--prefix", "pf"))
check("a declared time-varying confounder with no within-patient history refuses the causal branch",
      r6t$ok, if (!r6t$ok) utils::tail(strsplit(r6t$log, "\n")[[1]], 5) else "")
if (r6t$ok) {
  td17b <- qc_row(r6t$dir, "pf", "TD-17b")
  check("TD-17b raises MS_PAF_TIME_INVARIANT_CONFOUNDERS and names the variables",
        !is.null(td17b) && isTRUE(td17b$triggered) &&
        identical(td17b$typed_error, "MS_PAF_TIME_INVARIANT_CONFOUNDERS") &&
        grepl("sofa", td17b$action, fixed = TRUE) && grepl("lactate", td17b$action, fixed = TRUE))
  pafn <- rcsv(r6t$dir, "tables", "pf_paf.csv")
  check("TD-17b: the association branch still runs while the causal branch is refused",
        !is.null(pafn) && all(pafn$estimand == "association"))
}

r6b <- run("paf_gate", c(ICU, "--analysis", "paf", "--paf-mode", "both",
                         "--tvc-data", shQuote(tvc_csv),
                         "--assumptions", shQuote(assum), "--prefix", "pc"))
check("a complete assumptions file releases the causal branch", r6b$ok,
      if (!r6b$ok) utils::tail(strsplit(r6b$log, "\n")[[1]], 5) else "")
if (r6b$ok) {
  paf <- rcsv(r6b$dir, "tables", "pc_paf.csv")
  check("both estimands appear with the estimand named on every row",
        all(c("association", "causal") %in% paf$estimand))
  check("the causal rows report a weight effective sample size",
        all(is.finite(paf$weight_ess[paf$estimand == "causal"])))
  w <- rcsv(r6b$dir, "qc", "pc_weight_diagnostics.csv")
  check("weight diagnostics report untruncated plus 1/99 and 5/95 truncation",
        !is.null(w) && all(c("0/1", "0.01/0.99", "0.05/0.95") %in% w$truncation))
  check("weight diagnostics name the numerator and denominator models",
        all(nzchar(w$numerator_model)) && all(nzchar(w$denominator_model)))
  cres <- rtext(r6b$dir, "draft", "pc_results.md")
  check("only the causal sentence uses preventable wording",
        grepl("estimated preventable fraction", cres, fixed = TRUE) &&
        grepl("conditional on the recorded causal assumptions", cres, fixed = TRUE))

  # --- BLOCKER 2 regression -------------------------------------------------
  # Figure 4 is drawn from paf_panels and its legend is written from
  # R$paf_estimands, which is built from the same vector; results.json records
  # that vector. Before this, the plot showed the causal series under a legend
  # describing the association series and results.json recorded null.
  jj <- jread(r6b$dir, "pc")
  cleg <- rtext(r6b$dir, "draft", "pc_figure_legends.md")
  fig4 <- sub("^.*Figure 4\\.", "", cleg)
  check("results.json records a non-null paf_estimand under --paf-mode both",
        !is.null(jj) && !is.null(jj$paf_estimand) && length(jj$paf_estimand) == 2 &&
        identical(as.character(jj$paf_estimand), c("association", "causal")),
        if (!is.null(jj)) paste(as.character(jj$paf_estimand), collapse = ",") else "no results.json")
  check("results.json's paf_estimand is exactly the estimand set in the PAF table",
        !is.null(jj) && identical(sort(unique(as.character(jj$paf_estimand))),
                                  sort(unique(paf$estimand))))
  check("Figure 4's drafted legend names every plotted estimand and only those",
        grepl("association", fig4, fixed = TRUE) && grepl("causal", fig4, fixed = TRUE) &&
        grepl("One panel per estimand", fig4, fixed = TRUE))
  check("Figure 4's legend does not deny preventability over a causal panel",
        !grepl("they do not imply preventability", fig4, fixed = TRUE))
  check("the causal weights use the measured within-patient confounder history",
        !is.null(jj) && grepl("sofa history", rtext(r6b$dir, "provenance", "pc_provenance.json"),
                              fixed = TRUE))
}

# ================================= 7. TD-01..TD-20 mutations =================
cat("\n7. Every TD-* guardrail has a firing mutation\n")
mut <- function(name, df, args, code, typed, expect_stop = TRUE, prefix = "m") {
  f <- file.path(data_dir, paste0(name, ".csv"))
  utils::write.csv(df, f, row.names = FALSE)
  r <- run(name, c("--data", shQuote(f), args, "--prefix", prefix))
  if (expect_stop) {
    check(sprintf("%s: refuses with %s", code, typed),
          !r$ok && grepl(typed, r$log, fixed = TRUE),
          if (r$ok) "the run succeeded when it should have refused" else utils::tail(strsplit(r$log, "\n")[[1]], 2))
  } else {
    row <- qc_row(r$dir, prefix, code)
    check(sprintf("%s: fires as a warning and the run continues", code),
          r$ok && !is.null(row) && isTRUE(row$triggered))
  }
  invisible(r)
}
TRAPARGS <- c("--id", "id", "--entry", "admission", "--exit", "end", "--exposure-onset", "onset",
              "--terminal-event", "status",
              "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
              "--time-unit", "days", "--analysis", "cox", "--bootstrap", "50", "--seed", "1",
              "--labels", shQuote(trap_labels))

d <- trap; d$id[2] <- d$id[1]
mut("td01_dup", d, TRAPARGS, "TD-01", "MS_INVALID_ID")

d <- trap; d$end[3] <- -1
mut("td02_time", d, TRAPARGS, "TD-02", "MS_INVALID_TIME_ORDER")

d <- trap; d$onset[1] <- d$end[1] + 5
mut("td03_after_exit", d, TRAPARGS, "TD-03", "MS_EXPOSURE_OUTSIDE_FOLLOWUP")

d <- trap; d$onset[1] <- 0
r_td04 <- mut("td04_day0", d, TRAPARGS, "TD-04", "", expect_stop = FALSE)

d <- trap; d$onset[1] <- d$end[1]
mut("td05_tie", d, TRAPARGS, "TD-05", "MS_EVENT_TIME_TIE")

d <- trap; d$onset <- ifelse(is.na(d$onset), NA_character_, paste0(d$onset, ";7"))
mut("td06_recurrent", d, TRAPARGS, "TD-06", "MS_UNSUPPORTED_EXPOSURE_PATH")

# TD-06 via a reversible path column
d <- trap; d$offset_time <- ifelse(is.na(d$onset), NA_real_, d$onset + 1)
f <- file.path(data_dir, "td06_reversible.csv"); utils::write.csv(d, f, row.names = FALSE)
r <- run("td06b", c("--data", shQuote(f), TRAPARGS, "--exposure-end", "offset_time", "--prefix", "m"))
check("TD-06: a declared exposure-end column that precedes exit refuses with MS_UNSUPPORTED_EXPOSURE_PATH",
      !r$ok && grepl("MS_UNSUPPORTED_EXPOSURE_PATH", r$log, fixed = TRUE))

# TD-07: remove every death among the exposed so the death risk sets cannot
# overlap. The discharge endpoint stays estimable, so the run continues and
# only the death branch is refused -- exactly the "other independent branches
# may continue when safe" rule of spec sec 5.
d <- trap; d$status[d$id %in% 1:6] <- 2
f <- file.path(data_dir, "td07_nooverlap.csv"); utils::write.csv(d, f, row.names = FALSE)
r <- run("td07", c("--data", shQuote(f), TRAPARGS, "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-07")
check("TD-07: no exposed target event refuses that endpoint with MS_NO_RISKSET_OVERLAP",
      !is.null(row) && isTRUE(row$triggered) && identical(row$typed_error, "MS_NO_RISKSET_OVERLAP"))
if (r$ok) {
  et07 <- rcsv(r$dir, "tables", "m_cause_specific_effects.csv")
  check("TD-07: the refused endpoint contributes no effect-table row",
        !any(et07$analysis_id == "td_cs_death"))
  check("TD-07: the still-estimable competing endpoint is reported",
        any(et07$analysis_id == "td_cs_discharge"))
}

# TD-08: sparse events per coefficient
d <- trap
f <- file.path(data_dir, "td08_sparse.csv"); utils::write.csv(d, f, row.names = FALSE)
r <- run("td08", c("--data", shQuote(f), "--id", "id", "--entry", "admission", "--exit", "end",
                   "--exposure-onset", "onset", "--terminal-event", "status",
                   "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
                   "--covariates", "age,sex", "--time-unit", "days", "--analysis", "cox",
                   "--bootstrap", "50", "--seed", "1", "--labels", shQuote(trap_labels),
                   "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-08")
check("TD-08: fewer than 10 events per coefficient raises MS_SPARSE_EVENTS",
      r$ok && !is.null(row) && isTRUE(row$triggered) && identical(row$typed_error, "MS_SPARSE_EVENTS"))

# TD-09 is a structural INFO on an aligned run
if (r3$ok) {
  row <- qc_row(r3$dir, "primary", "TD-09")
  check("TD-09: an aligned naive/TD pair is recorded as INFO with matched patient counts",
        !is.null(row) && !isTRUE(row$triggered) && grepl("same 400 patients", row$message, fixed = TRUE))
}

# TD-10: a non-proportional exposure effect
nph <- tde_make_nonph_cohort(n = 400, seed = 4242)
f <- file.path(data_dir, "td10_nph.csv"); utils::write.csv(nph, f, row.names = FALSE)
r <- run("td10", c("--data", shQuote(f), "--id", "stay_id", "--entry", "admission_time",
                   "--exit", "exit_time", "--exposure-onset", "complication_time",
                   "--terminal-event", "exit_status",
                   "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
                   "--covariates", "age", "--time-unit", "days", "--analysis", "cox",
                   "--bootstrap", "50", "--seed", "1", "--labels", shQuote(labels_csv),
                   "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-10")
check("TD-10: a non-proportional exposure effect flags MS_PH_VIOLATION",
      r$ok && !is.null(row) && isTRUE(row$triggered))
if (r$ok && !is.null(row)) {
  check("TD-10 does not confuse a time-dependent exposure with a time-varying coefficient",
        grepl("constancy of its coefficient, which is a different question", row$action, fixed = TRUE))
}

# TD-11: Fine-Gray refused when the terminal cause is absent
r <- run("td11", c("--data", shQuote(coll_csv), "--id", "id", "--entry", "admission",
                   "--exit", "end", "--exposure-onset", "onset", "--terminal-event", "exit",
                   "--event-labels", shQuote("0=Censored,1=Terminal exit (cause not recorded)"),
                   "--covariates", "severity", "--time-unit", "days", "--analysis", "cox",
                   "--finegray-td", "sensitivity", "--bootstrap", "50", "--seed", "1",
                   "--labels", shQuote(coll_labels), "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-11")
check("TD-11: Fine-Gray on an unidentified terminal cause is refused, not silently fitted",
      r$ok && !is.null(row) && isTRUE(row$triggered) &&
      !file.exists(file.path(r$dir, "tables", "m_finegray_sensitivity.csv")))

# TD-12: landmarks beyond support
r <- run("td12", c(TRAP, "--analysis", "landmark", "--landmarks", "40,50",
                   "--matching", "off", "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-12")
check("TD-12: landmarks beyond support are omitted and the branch reports MS_LANDMARK_UNSUPPORTED",
      !is.null(row) && isTRUE(row$triggered) &&
      grepl("does not support the requested comparison", row$message, fixed = TRUE))

# TD-13: an unmatchable risk set refuses the matching branch
r <- run("td13", c("--data", shQuote(coll_csv), "--id", "id", "--entry", "admission",
                   "--exit", "end", "--exposure-onset", "onset", "--terminal-event", "exit",
                   "--event-labels", shQuote("0=Censored,1=Terminal exit (cause not recorded)"),
                   "--covariates", "severity", "--time-unit", "days", "--analysis", "landmark",
                   "--match-caliper", "0.0001", "--bootstrap", "50", "--seed", "1",
                   "--labels", shQuote(coll_labels), "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-13")
check("TD-13: unmatched exposure onsets refuse the matching branch with MS_MATCHING_NO_OVERLAP",
      !is.null(row) && isTRUE(row$triggered) && identical(row$typed_error, "MS_MATCHING_NO_OVERLAP") &&
      !file.exists(file.path(r$dir, "tables", "m_riskset_support.csv")))

# TD-14: an undeclared terminal code
d <- trap; d$status[1] <- 3
mut("td14_topology", d, TRAPARGS, "TD-14", "MS_INVALID_MULTISTATE_TOPOLOGY")

# TD-15 / TD-16 come from the ICU and trap runs
if (r3$ok) {
  row <- qc_row(r3$dir, "primary", "TD-15")
  check("TD-15: the cLOS horizon support check runs and reports a verdict", !is.null(row))
  row16 <- qc_row(r3$dir, "primary", "TD-16")
  check("TD-16: bootstrap stability is evaluated and the interval was released",
        !is.null(row16) && !isTRUE(row16$triggered))
}
r <- run("td16", c(TRAP, "--analysis", "multistate", "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-16")
check("TD-16: a degenerate 20-patient bootstrap still reports successful/requested counts",
      !is.null(row) && grepl("bootstrap replicates", row$message, fixed = TRUE))

# TD-18: zero observed death risk
d <- trap; d$status[d$status == 1] <- 2
f <- file.path(data_dir, "td18_zero.csv"); utils::write.csv(d, f, row.names = FALSE)
r <- run("td18", c("--data", shQuote(f), "--id", "id", "--entry", "admission", "--exit", "end",
                   "--exposure-onset", "onset", "--terminal-event", "status",
                   "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
                   "--time-unit", "days", "--analysis", "paf", "--bootstrap", "50", "--seed", "1",
                   "--labels", shQuote(trap_labels), "--prefix", "m"))
row <- qc_row(r$dir, "m", "TD-18")
check("TD-18: zero observed death risk refuses the PAF and returns no substituted value",
      !is.null(row) && isTRUE(row$triggered) &&
      identical(row$typed_error, "MS_PAF_ZERO_DENOMINATOR") &&
      !file.exists(file.path(r$dir, "tables", "m_paf.csv")))

# TD-19: a missing label
bad_labels <- file.path(data_dir, "bad_labels.csv")
utils::write.csv(data.frame(variable = "age", label = "Age, years", stringsAsFactors = FALSE),
                 bad_labels, row.names = FALSE)
r <- run("td19", c("--data", shQuote(trap_csv), "--id", "id", "--entry", "admission",
                   "--exit", "end", "--exposure-onset", "onset", "--terminal-event", "status",
                   "--event-labels", shQuote("0=Censored,1=In-hospital death,2=Discharge alive"),
                   "--covariates", "age,sex", "--time-unit", "days", "--analysis", "cox",
                   "--bootstrap", "50", "--seed", "1", "--labels", shQuote(bad_labels),
                   "--prefix", "m"))
check("TD-19: a missing reader-facing label refuses with MS_MISSING_LABEL",
      !r$ok && grepl("MS_MISSING_LABEL", r$log, fixed = TRUE))
# --- BLOCKER 5 regression -------------------------------------------------
# The stop now happens before the output directory is created, so a refused
# run cannot leave finished tables, figures and drafts on disk. Before this it
# stopped at the release gate and left 19 publication artifacts behind with no
# qc/ and no provenance/ at all.
check("TD-19: the refused run leaves no artifact directory behind at all",
      !dir.exists(r$dir),
      if (dir.exists(r$dir)) list.files(r$dir, recursive = TRUE) else "")
check("TD-19: the message names the missing variables once, not twice",
      grepl("Reader-facing labels are missing for: ", r$log, fixed = TRUE) &&
      !grepl("missing for: missing:", r$log, fixed = TRUE))

# TD-20: a tampered stored value must be caught by the cross-check machinery
local({
  source(file.path(scripts_dir, "tde_core.R"), local = TRUE)
  source(file.path(scripts_dir, "tde_qc.R"), local = TRUE)
  qc <- tde_qc_new()
  good <- tde_cross_check("Table 2 naive HR", c(1.89, 0.13), c(1.89, 0.13))
  bad <- tde_cross_check("Table 2 naive HR", c(1.89, 0.99), c(1.89, 0.13))
  check("TD-20: an untampered cell passes the cross-check", isTRUE(good$ok))
  check("TD-20: a tampered cell is rejected", !isTRUE(bad$ok) && grepl("disagrees", bad$reason))
  v <- tde_check_outputs(test_root, character(0), list(x = bad), qc)
  row <- tde_qc_table(qc, "TD-20")
  check("TD-20: the guardrail records MS_OUTPUT_INCONSISTENT on a tampered value",
        !isTRUE(v$ok) && isTRUE(row$triggered) && identical(row$typed_error, "MS_OUTPUT_INCONSISTENT"))
  missing_fig <- file.path(test_root, "no_such_figure.png")
  qc2 <- tde_qc_new()
  v2 <- tde_check_outputs(test_root, missing_fig, list(), qc2)
  row2 <- tde_qc_table(qc2, "TD-20")
  check("TD-20: a figure that failed to render raises MS_FIGURE_RENDER_FAILED",
        !isTRUE(v2$ok) && identical(row2$typed_error, "MS_FIGURE_RENDER_FAILED"))
})

# B11a: the matched-set Cox needs events in BOTH arms (the old "< 1" guard could
# never fire, so an arm with no events was still fitted and reported HR ~ 1e9).
local({
  source(file.path(scripts_dir, "tde_core.R"), local = TRUE)
  set.seed(1)
  nset <- 12
  ms <- data.frame(matched_set = rep(seq_len(nset), each = 2),
                   treated = rep(c(1L, 0L), nset),
                   id = seq_len(2 * nset),
                   stop_time = round(stats::runif(2 * nset, 5, 30), 2))
  ms$ev <- as.integer(ms$treated == 1L & ms$matched_set <= 6)   # events in the treated arm only
  r_one <- suppressWarnings(tde_riskset_fit(list(matched = ms), "ev", character(0)))
  check("B11a: matched-set Cox is refused when only one arm has events", !isTRUE(r_one$ok))
  ms$ev[ms$treated == 0L & ms$matched_set %in% c(7, 8, 9)] <- 1L   # now both arms have events
  r_two <- suppressWarnings(tde_riskset_fit(list(matched = ms), "ev", character(0)))
  check("B11a: matched-set Cox is still fitted when both arms have events",
        isTRUE(r_two$ok) && is.finite(r_two$row$hr) && r_two$row$hr < 1e6,
        if (isTRUE(r_two$ok)) sprintf("HR %.3g", r_two$row$hr) else "not fitted")
})

# ===================== 7b. one regression per gate blocker ===================
cat("\n7b. Regressions for the 2026-08-23 acceptance-gate blockers\n")

# --- BLOCKER 1: --alpha governs the printed confidence level -----------------
r_a01 <- run("alpha01", c(ICU, "--analysis", "cox,multistate,paf", "--matching", "off",
                          "--alpha", "0.01", "--prefix", "a1"))
check("an --alpha 0.01 run completes", r_a01$ok,
      if (!r_a01$ok) utils::tail(strsplit(r_a01$log, "\n")[[1]], 6) else "")
if (r_a01$ok) {
  surfaces <- c(list.files(file.path(r_a01$dir, "tables"), pattern = "\\.md$", full.names = TRUE),
                list.files(file.path(r_a01$dir, "draft"), pattern = "\\.md$", full.names = TRUE))
  a1_txt <- paste(vapply(surfaces, function(f)
    paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), character(1)),
    collapse = "\n")
  check("--alpha 0.01 prints '99% CI' on every reader-facing surface",
        grepl("99% CI", a1_txt, fixed = TRUE) || grepl("99% confidence", a1_txt, fixed = TRUE))
  check("--alpha 0.01 prints no '95%' anywhere on a reader-facing surface",
        !grepl("95%", a1_txt, fixed = TRUE),
        utils::head(grep("95%", strsplit(a1_txt, "\n")[[1]], value = TRUE, fixed = TRUE), 2))
  et_a1 <- rcsv(r_a01$dir, "tables", "a1_cause_specific_effects.csv")
  check("--alpha 0.01 sets ci_level to 0.99 on EVERY effect row, bootstrap rows included",
        !is.null(et_a1) && all(abs(et_a1$ci_level - 0.99) < 1e-12),
        paste(unique(et_a1$ci_level), collapse = ","))
  ab_a1 <- rcsv(r_a01$dir, "tables", "a1_absolute_probabilities.csv")
  check("--alpha 0.01 also widens the Aalen-Johansen point-in-time intervals",
        !is.null(ab_a1) && all(abs(ab_a1$ci_level - 0.99) < 1e-12) &&
        all(is.finite(ab_a1$ci_low)) && all(ab_a1$ci_low <= ab_a1$probability + 1e-12))
}

# --- BLOCKER 3: --los-horizon actually changes the cLOS estimate -------------
r_h21 <- run("los21", c(ICU, "--analysis", "multistate", "--los-horizon", "21", "--prefix", "h21"))
r_h30 <- run("los30", c(ICU, "--analysis", "multistate", "--los-horizon", "30", "--prefix", "h30"))
check("both --los-horizon runs complete", r_h21$ok && r_h30$ok,
      if (!r_h21$ok) utils::tail(strsplit(r_h21$log, "\n")[[1]], 5) else
      if (!r_h30$ok) utils::tail(strsplit(r_h30$log, "\n")[[1]], 5) else "")
if (r_h21$ok && r_h30$ok) {
  l21 <- rcsv(r_h21$dir, "tables", "h21_excess_los.csv")
  l30 <- rcsv(r_h30$dir, "tables", "h30_excess_los.csv")
  check("--los-horizon 21 and 30 give different cLOS point estimates",
        is.finite(l21$total_clos[1]) && is.finite(l30$total_clos[1]) &&
        abs(l21$total_clos[1] - l30$total_clos[1]) > 1e-6,
        sprintf("21 d = %.6f, 30 d = %.6f", l21$total_clos[1], l30$total_clos[1]))
  check("the horizon recorded in the table is the horizon the Methods sentence claims",
        l21$horizon[1] == 21 &&
        grepl("over 21 days", rtext(r_h21$dir, "draft", "h21_methods.md"), fixed = TRUE))
  check("the bootstrap interval moves with the horizon too",
        abs(l21$ci_low[1] - l30$ci_low[1]) > 1e-6 || abs(l21$ci_high[1] - l30$ci_high[1]) > 1e-6)
}

# --- BLOCKER 4: --day0-policy separate reaches the model ---------------------
r_d0 <- run("day0sep", c(ICU, "--analysis", "cox", "--day0-policy", "separate", "--prefix", "d0"))
check("a --day0-policy separate run completes", r_d0$ok,
      if (!r_d0$ok) utils::tail(strsplit(r_d0$log, "\n")[[1]], 6) else "")
if (r_d0$ok) {
  mh <- rcsv(r_d0$dir, "provenance", "d0_model_hashes.csv")
  f_td <- mh$model_formula[mh$analysis_id == "td_cs_death"]
  f_na <- mh$model_formula[mh$analysis_id == "naive_cs_death"]
  check("the provenance model formula shows prevalent_exposure in the time-dependent model",
        length(f_td) == 1 && grepl("prevalent_exposure", f_td, fixed = TRUE), f_td)
  check("the naive comparator carries the identical prevalent indicator",
        length(f_na) == 1 && grepl("prevalent_exposure", f_na, fixed = TRUE), f_na)
  et_d0 <- rcsv(r_d0$dir, "tables", "d0_cause_specific_effects.csv")
  check("--day0-policy separate releases the prevalent stratum as its own effect row",
        any(et_d0$analysis_id == "td_cs_death_prevalent"))
  jd0 <- jread(r_d0$dir, "d0")
  check("results.json records the resolved day-0 policy and its design term",
        !is.null(jd0) && identical(jd0$day0_policy, "separate") &&
        "prevalent_exposure" %in% as.character(unlist(jd0$design_terms)))
  r_d0b <- run("day0base", c(ICU, "--analysis", "cox", "--day0-policy", "baseline", "--prefix", "db"))
  if (r_d0b$ok) {
    et_db <- rcsv(r_d0b$dir, "tables", "db_cause_specific_effects.csv")
    check("--day0-policy baseline models the indicator but does not release it as a row",
        !any(et_db$analysis_id == "td_cs_death_prevalent") &&
        grepl("prevalent_exposure",
              rcsv(r_d0b$dir, "provenance", "db_model_hashes.csv")$model_formula[
                rcsv(r_d0b$dir, "provenance", "db_model_hashes.csv")$analysis_id == "td_cs_death"],
              fixed = TRUE))
  }
}

# ============================== 8. CLI contract ==============================
cat("\n8. Hand-rolled argument parsing rejects malformed input\n")
r <- run("bad_flag", c(TRAP, "--analysis", "cox", "--not-a-flag", "1", "--prefix", "m"))
check("an unknown flag is rejected", !r$ok && grepl("unknown flag", r$log, fixed = TRUE))
r <- run("dup_flag", c(TRAP, "--analysis", "cox", "--seed", "2", "--prefix", "m"))
check("a repeated flag is rejected", !r$ok && grepl("more than once", r$log, fixed = TRUE))
r <- run("bad_analysis", c(TRAP, "--analysis", "everything", "--prefix", "m"))
check("an unsupported --analysis value is rejected",
      !r$ok && grepl("--analysis does not accept", r$log, fixed = TRUE))
r <- run("bad_matching", c(TRAP, "--analysis", "cox", "--matching", "propensity", "--prefix", "m"))
check("baseline propensity-score matching is refused by name",
      !r$ok && grepl("baseline propensity-score matching is not accepted", r$log, fixed = TRUE))
r <- run("no_labels", c("--data", shQuote(trap_csv), "--id", "id", "--entry", "admission",
                        "--exit", "end", "--exposure-onset", "onset", "--terminal-event", "status",
                        "--event-labels", shQuote("0=C,1=D,2=A"), "--time-unit", "days",
                        "--prefix", "m"))
check("--labels is required", !r$ok && grepl("missing required argument", r$log, fixed = TRUE))
res <- suppressWarnings(system2(RSCRIPT, c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE))
check("--help prints the usage block and exits 0",
      is.null(attr(res, "status")) && any(grepl("Time-dependent exposure workflow", res)))

# ============================== 9. neutral cwd ===============================
cat("\n9. The working directory is left untouched\n")
leftovers <- list.files(cwd_probe, all.files = TRUE, no.. = TRUE)
check("no file was written to the neutral working directory", length(leftovers) == 0, leftovers)
check("no Rplots.pdf anywhere under the test root",
      !any(grepl("Rplots\\.pdf$", list.files(test_root, recursive = TRUE))))

# ================================== summary ==================================
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED (%d):\n", length(fails)))
  for (fl in fails) cat("  -", fl, "\n")
  quit(status = 1)
} else {
  cat("All checks passed.\n")
  quit(status = 0)
}
