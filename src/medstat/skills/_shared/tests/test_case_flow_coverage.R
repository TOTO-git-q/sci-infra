#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)][[1L]])
shared <- normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
source(file.path(shared, "scripts", "run_record.R"))
out <- tempfile("flow_contract_"); ms_run_start(out, "", "synthetic")
set.seed(13); before_rng <- .Random.seed
fx <- data.frame(analysis_id = c("model1", "model1", "model3"),
                 term = c("group_a", "group_b", "overall"), n_unweighted = c(8, 7, 15),
                 n_events = c(2, 1, 3), estimate = c(1.1, 1.2, 1.3))
before_fx <- fx
ms_flow_effects(fx, 20L, "participants")
f <- ms_case_flow()
stopifnot(identical(before_rng, .Random.seed), identical(before_fx, fx),
          identical(names(f), MS_CASE_FLOW_COLUMNS), nrow(f) == 9L,
          identical(f$n_remaining[f$stage == "analysed"], c(8, 7, 15)),
          all(f$n_remaining >= 0), file.exists(file.path(out, "tables", "case_flow.csv")))
# A real denominator mismatch must be exposed, never repaired by enlarging input.
bad <- suppressWarnings(ms_flow_counts(2L, 10L, "bad"))
stopifnot(identical(bad, FALSE), nrow(ms_case_flow()) == 9L)
ms_run_stop()
# Distinct observation units and multiple imputations do not multiply people.
ms_run_start(out, "units", "synthetic")
ms_flow_counts(3L, 2L, "subjects", unit = "subjects")
ms_flow_counts(9L, 6L, "waves", unit = "person-wave records")
for (i in 1:5) ms_flow_counts(2L, 2L, paste0("imputation_", i), unit = "persons in one imputation")
f <- ms_case_flow(); stopifnot(all(f$n[f$stage == "analysed"] == c(2, 6, rep(2, 5))))
ms_run_stop()
skills <- dirname(shared)
mods <- list.dirs(skills, full.names = TRUE, recursive = FALSE)
mods <- mods[file.exists(file.path(mods, "SKILL.md")) & dir.exists(file.path(mods, "scripts"))]
stopifnot(length(mods) == 34L)
for (m in mods) {
  lines <- unlist(lapply(list.files(file.path(m, "scripts"), "\\.R$", full.names = TRUE), readLines, warn = FALSE))
  stopifnot(any(grepl("ms_flow_|dd_release_case_flow", lines)))
}
cat("PASS: 34 modules declare case-flow adoption; denominator and RNG tests pass\n")
