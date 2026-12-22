#!/usr/bin/env Rscript
# descriptive-distribution runner (MedStat module 34). No installations, remote calls, or eval(spec).
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Cannot locate the runner")
script <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
source(file.path(dirname(script), "descdist_core.R"), local = FALSE)
source(file.path(dirname(script), "descdist_cli.R"), local = FALSE)
argv <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% argv) { cat(DD_USAGE); quit(status = 0L) }
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  cat("DEPENDENCY_UNAVAILABLE: jsonlite is required; this runner does not install it\n", file = stderr())
  quit(status = 2L)
}
state <- new.env(parent = emptyenv())
state$out <- NULL; state$prefix <- "descriptive_distribution"; state$owns_output <- FALSE
state$record <- NULL; state$protected_output <- NULL
write_json_at <- function(x, path) jsonlite::write_json(x, path, auto_unbox = TRUE,
  pretty = TRUE, na = "null", null = "null", digits = NA)
filename <- function(name) paste0(state$prefix, "_", name)
write_json <- function(x, name) write_json_at(x, file.path(state$out, filename(name)))

failure <- function(e) {
  code <- if (inherits(e, "descdist_error")) e$code else "INPUT_OR_RUNTIME_ERROR"
  # Only controlled error codes are exported; never original values or paths.
  note <- "Run failed; inspect restricted execution logs. Existing results were not overwritten."
  # A failed run is a blocked run: it carries one finding naming the controlled code.
  guard <- list(status = "failed", code = code, message = note, no_patient_rows_exported = TRUE,
    findings = list(list(code = code, severity = "error", blocking = TRUE, message = note,
      group = NULL, reference_group = NULL, statistics = list(), grid = list())),
    blocking = 1L)
  target <- if (isTRUE(state$owns_output)) state$out else NULL
  safe_parent <- function(parent) {
    if (is.null(state$protected_output)) return(TRUE)
    parent <- normalizePath(parent, winslash = "/", mustWork = FALSE)
    protected <- state$protected_output
    if (.Platform$OS.type == "windows") { parent <- tolower(parent); protected <- tolower(protected) }
    boundary <- paste0(sub("/+$", "", protected), "/")
    !(identical(parent, protected) || startsWith(paste0(parent, "/"), boundary))
  }
  if (is.null(target) && !is.null(state$out)) {
    parent <- dirname(state$protected_output %||% state$out)
    # Reuse failures go beside the old output, never inside it. tempfile() plus
    # atomic dir.create() avoids a predictable filename that could overwrite a
    # prior failure record. No deleting or renaming existing output directories.
    for (attempt in seq_len(10L)) {
      if (!safe_parent(parent)) break
      candidate <- tempfile(pattern = "descdist-failed-", tmpdir = parent)
      made <- tryCatch(dir.create(candidate, recursive = FALSE, showWarnings = FALSE), error = function(e) FALSE)
      if (isTRUE(made)) { target <- candidate; break }
    }
  }
  if (is.null(target) && safe_parent(tempdir())) {
    candidate <- tempfile(pattern = "descdist-failed-")
    if (isTRUE(tryCatch(dir.create(candidate, showWarnings = FALSE), error = function(e) FALSE))) target <- candidate
  }
  written <- FALSE
  if (!is.null(target)) written <- isTRUE(tryCatch({
    write_json_at(guard, file.path(target, filename("guardrails.json"))); TRUE
  }, error = function(e) FALSE))
  cat(paste0(code, ": ", note, "\n"), file = stderr())
  if (written) cat(paste0("FAILURE_GUARDRAILS: ", file.path(target, filename("guardrails.json")), "\n"), file = stderr())
  else cat(paste0(jsonlite::toJSON(guard, auto_unbox = TRUE), "\n"), file = stderr())
  1L
}

status <- tryCatch({
  opts <- dd_parse_cli(argv)
  state$out <- opts[["outdir"]]; state$prefix <- opts[["prefix"]]
  if (dir.exists(state$out)) state$protected_output <- normalizePath(state$out, winslash = "/", mustWork = TRUE)
  # Output checks are inside tryCatch; an existing directory remains immutable
  # and receives a separate structured failure record via failure().
  if (file.exists(state$out) && !dir.exists(state$out)) dd_fail("OUTPUT_EXISTS", "Output path is a file")
  if (dir.exists(state$out) && length(list.files(state$out, all.files = TRUE, no.. = TRUE)))
    dd_fail("OUTPUT_EXISTS", "Refusing to overwrite a nonempty output directory")
  if (!dir.exists(state$out) && !dir.create(state$out, recursive = TRUE, showWarnings = FALSE))
    dd_fail("OUTPUT_UNWRITABLE", "Cannot create output directory")
  state$owns_output <- TRUE
  # The suite's shared run-record helper is the only supported one; there is no
  # bundled duplicate to fall back on.
  shared <- file.path(dirname(script), "..", "..", "_shared", "scripts", "run_record.R")
  if (!file.exists(shared)) dd_fail("RUN_RECORD_UNAVAILABLE", "Suite shared run-record helper not found")
  shared <- normalizePath(shared, mustWork = TRUE)
  state$record <- dd_run_record(shared)
  manifest <- state$record$ms_capture({
    if (!isTRUE(state$record$ms_run_start(state$out, state$prefix, module = "descriptive-distribution")))
      dd_fail("RUN_RECORD_UNAVAILABLE", "Shared run record could not start")
    state$record$ms_run_set_analysis("primary")
    spec <- state$record$ms_step("parse_spec", dd_spec_from_cli(opts))
    # Hash a normalized in-memory encoding for both inline and file transport.
    # This scratch JSON never enters the result directory and is removed.
    spec_hash_file <- tempfile("descdist-spec-hash-")
    spec_md5 <- tryCatch({
      write_json_at(spec, spec_hash_file)
      unname(tools::md5sum(spec_hash_file))
    }, finally = unlink(spec_hash_file))
    data <- state$record$ms_step("read_input", {
      if (!file.exists(opts[["data"]]) || dir.exists(opts[["data"]]))
        dd_fail("INVALID_DATA_PATH", "Input must be an existing local CSV file")
      utils::read.csv(opts[["data"]], colClasses = "character", stringsAsFactors = FALSE,
        check.names = FALSE, na.strings = c("", "NA"))
    })
    source(file.path(dirname(shared), "content_gate.R"), local=FALSE)
    ms_content_init(opts, "descriptive-distribution", state$out, state$prefix)
    .ms_content_state$variables <- unique(c(spec$outcome, spec$group))
    .ms_content_state$options$outcome <- spec$outcome
    result <- state$record$ms_step("analyze", dd_analyze(data, spec))
    dir.create(file.path(state$out, "tables"), showWarnings = FALSE)
    estimates <- paste0("tables/", filename("estimates.csv"))
    utils::write.csv(result$metrics, file.path(state$out, estimates), row.names = FALSE, na = "NA")
    plots <- state$record$ms_step("figures", dd_plot(result, file.path(state$out, "figures"), state$prefix, dd_cli_labels(opts)))
    state$record$ms_step("release_case_flow", dd_release_case_flow(state$record, result))
    write_json(result$guardrails, "guardrails.json")
    write_json(list(withheld = plots$withheld), "figures_withheld.json")
    write_json(list(rule = "All person-count cells below min_cell_n are NA; related estimates are withheld",
      min_cell_n = result$spec$min_cell_n, suppression_column = paste0(estimates, ":suppression"),
      case_flow_policy = "Only already-released group denominators; input, exclusions and event counts withheld",
      conditions_policy = "Safe codes only; original messages, calls and paths withheld",
      ids_or_raw_rows_exported = FALSE), "suppression_report.json")
    source_files <- c(script, file.path(dirname(script), "descdist_core.R"),
      file.path(dirname(script), "descdist_cli.R"), shared)
    source_md5 <- as.list(tools::md5sum(source_files))
    names(source_md5) <- c("run_descdist.R", "descdist_core.R", "descdist_cli.R", "_shared/run_record.R")
    manifest <- list(module = "descriptive-distribution", module_version = "0.2.0",
      contract_status = "integrated_medstat_module_34", prefix = state$prefix,
      analysis = result$spec$analysis, unit_of_analysis = "one_independent_person_per_row",
      tables = list(list(path = estimates, table_type = "suppressed_aggregate_estimates"),
        list(path = paste0("tables/", filename("case_flow.csv")), table_type = "release_only_case_flow")),
      figures = plots$files,
      ancillary = as.list(c(filename("guardrails.json"), filename("suppression_report.json"),
        filename("figures_withheld.json"), paste0("qc/", filename("conditions.csv")))),
      quantile_definition = "inverse_weighted_empirical_CDF_with_native_ties",
      quantile_grid = as.list(result$spec$quantile_grid),
      cdf_grid = as.list(result$spec$cdf_grid %||% numeric()), inference = result$spec$inference,
      hash_algorithm = "MD5", spec_md5 = spec_md5, spec_hash_scope = "normalized_parsed_input_spec_JSON",
      source_md5 = source_md5,
      shared_run_record = "suite_helper",
      R_version = R.version.string, jsonlite_version = as.character(utils::packageVersion("jsonlite")),
      executed_at_utc = format(Sys.time(), tz = "UTC", format = "%Y-%m-%dT%H:%M:%SZ"),
      no_patient_rows_exported = TRUE, no_statistical_acceptance_implied = TRUE)
    manifest
  })
  # Finalize the shared helper before publishing a success-looking manifest.
  # Both teardown and the final write remain inside the protected error path.
  state$record$ms_run_stop()
  state$record <- NULL
  write_json(manifest, "manifest.json")
  ms_content_finish()
  0L
}, error = failure)
# Best-effort cleanup after a failed run must not replace the original failure.
if (!is.null(state$record)) tryCatch(state$record$ms_run_stop(), error = function(e) NULL)
quit(status = status)
