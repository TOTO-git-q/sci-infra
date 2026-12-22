#!/usr/bin/env Rscript
# Validate module declarations and optional real smoke output paths.
# ASCII only on purpose.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)][[1L]])
skills <- normalizePath(file.path(dirname(script), "..", ".."), mustWork = TRUE)
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("MS_MISSING_PACKAGE: jsonlite")
modules <- list.dirs(skills, recursive = FALSE, full.names = TRUE)
modules <- modules[file.exists(file.path(modules, "SKILL.md")) &
                     dir.exists(file.path(modules, "scripts"))]
stopifnot(length(modules) == 34L)
kinds <- c("table", "figure", "qc", "draft", "provenance", "machine", "object", "other")
for (module in modules) {
  path <- file.path(module, "outputs.json")
  stopifnot(file.exists(path))
  x <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  stopifnot(identical(x$schema_version, "medstat.module-output.v1"),
            identical(x$module, basename(module)), length(x$artifacts) > 0L)
  for (rule in x$artifacts) stopifnot(rule$kind %in% kinds, nzchar(rule$glob), nzchar(rule$role))
}
mapping <- Sys.getenv("MEDSTAT_SMOKE_OUTPUTS", "")
if (nzchar(mapping)) {
  outputs <- jsonlite::fromJSON(mapping, simplifyVector = FALSE)
  stopifnot(setequal(names(outputs), basename(modules)))
  for (module in names(outputs)) {
    stopifnot(length(outputs[[module]]) > 0L)
    for (outdir in outputs[[module]]) {
      stopifnot(dir.exists(outdir), length(list.files(outdir, recursive = TRUE)) > 0L)
      flow_files <- list.files(file.path(outdir, "tables"), "case_flow\\.csv$", full.names = TRUE)
      stopifnot(length(flow_files) > 0L)
      for (ff in flow_files) {
        flow <- read.csv(ff, stringsAsFactors = FALSE, na.strings = c("", "NA"))
        stopifnot(all(c("analysis_id", "step", "stage", "reason", "n", "n_remaining", "n_events") %in% names(flow)))
        if (module == "descriptive-distribution") {
          stopifnot(all(flow$stage == "analysed"))
          next
        }
        stopifnot(any(flow$stage == "input"), any(flow$stage == "analysed"))
        for (aid in unique(flow$analysis_id)) {
          rows <- flow[flow$analysis_id == aid, , drop = FALSE]; ni <- NA_real_
          for (i in seq_len(nrow(rows))) {
            if (rows$stage[i] == "input") ni <- rows$n_remaining[i]
            if (rows$stage[i] == "analysed") stopifnot(is.finite(ni), rows$n_remaining[i] <= ni)
          }
        }
      }

    }
  }
}
cat("PASS: 34 module output declarations; FAIL 0\n")
