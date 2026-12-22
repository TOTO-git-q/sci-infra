#!/usr/bin/env Rscript
here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "scripts", "run_record.R"))

out <- tempfile("ms_run_record_")
stopifnot(isTRUE(ms_run_start(out, "example", "demo")))
withCallingHandlers(ms_step("fit", warning("MS_FIT_WARN: convergence", call. = FALSE),
                            analysis_id = "model1"), warning = function(w) invokeRestart("muffleWarning"))
value <- tryCatch(ms_step("model", stop("MS_MODEL_ERROR: failed", call. = FALSE),
                          analysis_id = "model1"), error = function(e) "caught")
stopifnot(value == "caught")
ms_flow_input(10, "model1")
ms_flow_exclude(2, "missing outcome", "model1")
ms_flow_analysed(8, "model1", n_events = 3)
conditions <- ms_conditions()
flow <- ms_case_flow()
stopifnot(identical(names(conditions), MS_CONDITIONS_COLUMNS), nrow(conditions) == 2L,
          conditions$step_id[1] == "fit", conditions$analysis_id[1] == "model1",
          conditions$ms_code[1] == "MS_FIT_WARN",
          conditions$condition_class[2] == "error", conditions$step_id[2] == "model",
          identical(names(flow), MS_CASE_FLOW_COLUMNS), nrow(flow) == 3L,
          flow$n_remaining[3] == 8,
          file.exists(file.path(out, "qc", "example_conditions.csv")),
          file.exists(file.path(out, "tables", "example_case_flow.csv")))
ms_run_stop()
cat("OK\n")
