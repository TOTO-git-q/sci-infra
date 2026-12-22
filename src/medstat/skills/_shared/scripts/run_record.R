# run_record.R -- per-run records every module writes next to its results:
#   1. condition capture  -> qc/<prefix>_conditions.csv
#      every warning, every error and every message of interest (MS_* codes,
#      convergence/singularity wording) raised while the run executes, with
#      the step id, analysis_id and R call that raised it.
#   2. case flow           -> tables/<prefix>_case_flow.csv
#      input N, exclusions by reason, analysed N (and events) per analysis.
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
#
# Both records are OPTIONAL and additive. Nothing here changes a fitted
# number, a default, or which rows are analysed: the helpers only observe and
# write. A module that never calls ms_run_start() behaves exactly as before
# (no files, no handlers), and every helper degrades to an in-memory no-op
# when no run context is active, so unit tests can call module internals
# without an output directory.
#
# The run context is published as options(medstat.run = list(outdir, prefix,
# module)). report_engine.R reads that option (it does not source this file)
# to decide whether to write report/<prefix>_text_provenance.csv -- this keeps
# report_engine.R's documented zero-dependency property.
#
# Typical adoption in a module's run_*.R entry script (one line, top level,
# right after outdir/prefix are known):
#   source(file.path(shared, "run_record.R")); ms_run_start(outdir, prefix, module = "rcs-analysis")
# and, where rows are dropped:
#   ms_flow_input(nrow(dat), analysis_id = "primary")
#   ms_flow_exclude(sum(!keep), "missing outcome", analysis_id = "primary")
#   ms_flow_analysed(nrow(dat[keep, ]), analysis_id = "primary", n_events = sum(dat$event[keep]))
# Scripts whose body runs inside main() under their own tryCatch()/
# withCallingHandlers() wrap the call instead: ms_capture(main()).
#
# See docs/conditions.md and docs/case_flow.md.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# One state environment per R session; re-sourcing keeps the state (a module
# may source this file from two of its own scripts).
if (!exists(".ms_run_state", inherits = TRUE) ||
    !is.environment(get(".ms_run_state", inherits = TRUE))) {
  .ms_run_state <- new.env(parent = emptyenv())
  .ms_run_state$ctx <- NULL           # list(outdir, prefix, module) once started
  .ms_run_state$global <- FALSE       # global calling handlers installed?
  .ms_run_state$capture <- 0L         # ms_capture() nesting depth
  .ms_run_state$steps <- character(0) # ms_step() stack
  .ms_run_state$aids <- character(0)  # analysis_id stack (parallel to steps)
  .ms_run_state$default_aid <- NA_character_
  .ms_run_state$cond_buffer <- list() # conditions seen before the context existed
  .ms_run_state$cond_n <- 0L
  .ms_run_state$cond_written <- 0L
  .ms_run_state$flow <- list()        # case-flow rows (in memory, always)
  .ms_run_state$in_handler <- FALSE
}

MS_CONDITIONS_COLUMNS <- c("seq", "time_utc", "module", "step_id", "analysis_id",
                           "condition_class", "ms_code", "message", "call")
MS_CASE_FLOW_COLUMNS <- c("analysis_id", "step", "stage", "reason", "n",
                          "n_remaining", "n_events")
MS_CONDITIONS_MAX_ROWS <- 500L

# Messages worth recording. Ordinary progress messages ("[2/5] fitting ...")
# are not; typed MS_* codes and the numerical-trouble vocabulary are. The
# same vocabulary as mcp/server.py's console fallback (_WARN_HINT), so the
# file and the fallback agree on what counts.
.MS_MESSAGE_OF_INTEREST <- paste0(
  "MS_[A-Z][A-Z0-9_]+|converg|NaN produced|numerically 0 or 1|",
  "algorithm did not|singular|rank-deficient|separation|not positive definite|",
  "Hessian|boundary \\(singular\\)|failed|[Ww]arning")

# ------------------------------------------------------------ run context ---

#' Start the run record for one module run.
#'
#' outdir  the run's output directory (created if needed).
#' prefix  the module's filename prefix; "" is allowed (files then start
#'         with "_" dropped, e.g. qc/conditions.csv).
#' module  module name, recorded on every condition row.
#' Installs global calling handlers when that is possible (top level of an
#' Rscript); otherwise relies on an enclosing ms_capture(). Never throws:
#' a failure here must not stop an analysis, so it degrades to a warning
#' printed on the console.
ms_run_start <- function(outdir, prefix = "", module = NA_character_) {
  ok <- tryCatch({
    if (is.null(outdir) || !nzchar(outdir)) stop("outdir is empty")
    dir.create(file.path(outdir, "qc"), showWarnings = FALSE, recursive = TRUE)
    prefix <- as.character(prefix %||% "")
    ctx <- list(outdir = outdir, prefix = prefix, module = as.character(module %||% NA_character_))
    .ms_run_state$ctx <- ctx
    .ms_run_state$figures <- list()
    options(medstat.run = ctx)
    .ms_run_state$cond_written <- 0L
    path <- ms_run_path("qc", "conditions.csv")
    utils::write.table(as.data.frame(stats::setNames(replicate(length(MS_CONDITIONS_COLUMNS), character(0), simplify = FALSE),
                                                     MS_CONDITIONS_COLUMNS)),
                       path, sep = ",", row.names = FALSE, col.names = TRUE, qmethod = "double")
    # Flush conditions captured (by ms_capture()) before the output
    # directory was known, and any case-flow rows recorded before start.
    buf <- .ms_run_state$cond_buffer
    .ms_run_state$cond_buffer <- list()
    for (row in buf) .ms_cond_write(row)
    if (length(.ms_run_state$flow)) .ms_flow_rewrite()
    if (!isTRUE(.ms_run_state$global) && .ms_run_state$capture == 0L) {
      installed <- tryCatch({
        globalCallingHandlers(warning = .ms_cond_handler, message = .ms_cond_handler,
                              error = .ms_cond_handler)
        TRUE
      }, error = function(e) FALSE)
      .ms_run_state$global <- installed
    }
    TRUE
  }, error = function(e) {
    message(sprintf("MS_RUN_RECORD_UNAVAILABLE: run record not started (%s); results are unaffected.",
                    conditionMessage(e)))
    FALSE
  })
  invisible(ok)
}

#' TRUE when ms_run_start() has set a run context in this session.
ms_run_active <- function() !is.null(.ms_run_state$ctx)

#' Path of a run-record file: <outdir>/<subdir>/<prefix>_<name> (the prefix
#' and its underscore are dropped when the prefix is empty). NULL when no
#' run context is active.
ms_run_path <- function(subdir, name) {
  ctx <- .ms_run_state$ctx
  if (is.null(ctx)) return(NULL)
  dir <- file.path(ctx$outdir, subdir)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  file.path(dir, if (nzchar(ctx$prefix)) paste0(ctx$prefix, "_", name) else name)
}

#' Stop recording: removes the global handlers this file installed and
#' clears the run context. Mainly for tests; a module run simply exits.
ms_run_stop <- function() {
  if (isTRUE(.ms_run_state$global)) {
    tryCatch({
      h <- globalCallingHandlers()
      keep <- !vapply(h, function(f) identical(f, .ms_cond_handler), logical(1))
      globalCallingHandlers(NULL)
      if (any(keep)) do.call(globalCallingHandlers, h[keep])
    }, error = function(e) NULL)
  }
  .ms_run_state$global <- FALSE
  .ms_run_state$ctx <- NULL
  .ms_run_state$steps <- character(0)
  .ms_run_state$aids <- character(0)
  .ms_run_state$default_aid <- NA_character_
  .ms_run_state$cond_buffer <- list()
  .ms_run_state$cond_n <- 0L
  .ms_run_state$cond_written <- 0L
  .ms_run_state$flow <- list()
  options(medstat.run = NULL)
  invisible(NULL)
}

#' Set the analysis_id that condition rows carry when no ms_step() names one.
ms_run_set_analysis <- function(analysis_id) {
  .ms_run_state$default_aid <- as.character(analysis_id %||% NA_character_)
  invisible(analysis_id)
}

# ------------------------------------------------------ condition capture ---

.ms_first_line <- function(x) {
  x <- paste(x, collapse = " ")
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("\\s+", " ", trimws(x))
  if (nchar(x) > 400) paste0(substr(x, 1, 397), "...") else x
}

.ms_cond_row <- function(cond) {
  cls <- if (inherits(cond, "error")) "error"
         else if (inherits(cond, "warning")) "warning"
         else if (inherits(cond, "message")) "message"
         else return(NULL)
  if (inherits(cond, "packageStartupMessage")) return(NULL)
  msg <- .ms_first_line(conditionMessage(cond))
  if (identical(cls, "message") && !grepl(.MS_MESSAGE_OF_INTEREST, msg)) return(NULL)
  call <- conditionCall(cond)
  call_txt <- if (is.null(call)) "" else .ms_first_line(tryCatch(deparse(call, nlines = 2L, width.cutoff = 200L),
                                                                   error = function(e) ""))
  code <- regmatches(msg, regexpr("MS_[A-Z][A-Z0-9_]+", msg))
  n_steps <- length(.ms_run_state$steps)
  step <- if (n_steps) .ms_run_state$steps[n_steps] else "run"
  aid <- if (n_steps && !is.na(.ms_run_state$aids[n_steps])) .ms_run_state$aids[n_steps] else .ms_run_state$default_aid
  .ms_run_state$cond_n <- .ms_run_state$cond_n + 1L
  ctx <- .ms_run_state$ctx
  list(seq = .ms_run_state$cond_n,
       time_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
       module = if (is.null(ctx)) NA_character_ else ctx$module,
       step_id = step, analysis_id = aid %||% NA_character_,
       condition_class = cls, ms_code = if (length(code)) code else NA_character_,
       message = msg, call = call_txt)
}

.ms_cond_write <- function(row) {
  path <- ms_run_path("qc", "conditions.csv")
  if (is.null(path)) return(invisible(FALSE))
  n <- .ms_run_state$cond_written
  if (n > MS_CONDITIONS_MAX_ROWS) return(invisible(FALSE))
  if (n == MS_CONDITIONS_MAX_ROWS) {
    row$condition_class <- "message"; row$ms_code <- "MS_CONDITIONS_TRUNCATED"
    row$message <- sprintf("MS_CONDITIONS_TRUNCATED: more than %d conditions; later ones were not recorded.",
                           MS_CONDITIONS_MAX_ROWS)
    row$call <- ""
  }
  df <- as.data.frame(row, stringsAsFactors = FALSE)[MS_CONDITIONS_COLUMNS]
  utils::write.table(df, path, sep = ",", row.names = FALSE, col.names = FALSE,
                     append = TRUE, qmethod = "double", na = "", fileEncoding = "UTF-8")
  .ms_run_state$cond_written <- n + 1L
  invisible(TRUE)
}

# The one recorder behind the global handlers, ms_capture() and ms_step().
# Calling handler: it only observes (never muffles, never unwinds), so the
# condition continues to whatever the module itself does with it.
.ms_cond_handler <- function(cond) {
  if (isTRUE(.ms_run_state$in_handler)) return(invisible(NULL))
  .ms_run_state$in_handler <- TRUE
  on.exit(.ms_run_state$in_handler <- FALSE, add = TRUE)
  tryCatch({
    row <- .ms_cond_row(cond)
    if (!is.null(row)) {
      if (is.null(.ms_run_state$ctx)) {
        if (length(.ms_run_state$cond_buffer) < MS_CONDITIONS_MAX_ROWS) {
          .ms_run_state$cond_buffer[[length(.ms_run_state$cond_buffer) + 1L]] <- row
        }
      } else {
        .ms_cond_write(row)
      }
    }
  }, error = function(e) NULL)
  invisible(NULL)
}

#' Evaluate expr with condition recording, for scripts whose body runs inside
#' main() under their own handlers (where global handlers cannot be
#' installed). Conditions seen before ms_run_start() are buffered and written
#' once the output directory is known. Returns expr's value.
ms_capture <- function(expr) {
  if (isTRUE(.ms_run_state$global)) return(withCallingHandlers(expr, error = .ms_cond_handler))
  .ms_run_state$capture <- .ms_run_state$capture + 1L
  on.exit(.ms_run_state$capture <- max(0L, .ms_run_state$capture - 1L), add = TRUE)
  withCallingHandlers(expr, warning = .ms_cond_handler, message = .ms_cond_handler,
                      error = .ms_cond_handler)
}

#' Evaluate expr as a named step: every condition it raises is recorded with
#' this step_id (and analysis_id when given). Returns expr's value and never
#' alters it. Nested steps record the innermost id.
ms_step <- function(step_id, expr, analysis_id = NULL) {
  .ms_run_state$steps <- c(.ms_run_state$steps, as.character(step_id))
  .ms_run_state$aids <- c(.ms_run_state$aids, as.character(analysis_id %||% NA_character_))
  on.exit({
    k <- length(.ms_run_state$steps)
    if (k) {
      .ms_run_state$steps <- .ms_run_state$steps[-k]
      .ms_run_state$aids <- .ms_run_state$aids[-k]
    }
  }, add = TRUE)
  if (isTRUE(.ms_run_state$global)) return(withCallingHandlers(expr, error = .ms_cond_handler))
  if (.ms_run_state$capture > 0L) return(expr)
  withCallingHandlers(expr, warning = .ms_cond_handler, message = .ms_cond_handler,
                      error = .ms_cond_handler)
}

#' The conditions recorded so far in this run, as a data.frame (reads the
#' file; empty data.frame when there is none).
ms_conditions <- function() {
  path <- ms_run_path("qc", "conditions.csv")
  empty <- as.data.frame(stats::setNames(replicate(length(MS_CONDITIONS_COLUMNS), character(0), simplify = FALSE),
                                         MS_CONDITIONS_COLUMNS), stringsAsFactors = FALSE)
  if (is.null(path) || !file.exists(path)) return(empty)
  out <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character",
                                  encoding = "UTF-8"), error = function(e) empty)
  if (!nrow(out)) empty else out
}

# ------------------------------------------------------------- case flow ----

.ms_flow_add <- function(analysis_id, stage, reason, n, n_events = NA) {
  analysis_id <- as.character(analysis_id %||% "primary")
  n <- suppressWarnings(as.numeric(n))
  if (length(n) != 1 || is.na(n) || n < 0) {
    warning(sprintf("MS_CASE_FLOW_INVALID: case-flow count for '%s' (%s) is not a non-negative number; row not recorded.",
                    analysis_id, reason), call. = FALSE)
    return(invisible(NULL))
  }
  prior <- Filter(function(r) identical(r$analysis_id, analysis_id), .ms_run_state$flow)
  step <- length(prior) + 1L
  last_remaining <- if (length(prior)) prior[[length(prior)]]$n_remaining else NA_real_
  remaining <- switch(stage,
    input = n,
    exclusion = if (is.na(last_remaining)) NA_real_ else last_remaining - n,
    analysed = n)
  if (identical(stage, "analysed") && !is.na(last_remaining) && abs(last_remaining - n) > 0.5) {
    warning(sprintf("MS_CASE_FLOW_INCONSISTENT: analysis '%s': %s remain after the recorded exclusions but %s were analysed.",
                    analysis_id, format(last_remaining), format(n)), call. = FALSE)
  }
  row <- list(analysis_id = analysis_id, step = step, stage = stage,
              reason = as.character(reason %||% ""), n = n, n_remaining = remaining,
              n_events = suppressWarnings(as.numeric(n_events %||% NA)))
  .ms_run_state$flow[[length(.ms_run_state$flow) + 1L]] <- row
  .ms_flow_rewrite()
  invisible(row)
}

.ms_flow_rewrite <- function() {
  path <- ms_run_path("tables", "case_flow.csv")
  if (is.null(path)) return(invisible(FALSE))
  tryCatch({
    utils::write.csv(ms_case_flow(), path, row.names = FALSE, na = "")
    TRUE
  }, error = function(e) FALSE)
}

#' Record the number of records entering an analysis (before any exclusion).
#' analysis_id matches the effect table's analysis_id; a glob such as
#' "model*" covers several analyses that share one analytic set.
ms_flow_input <- function(n, analysis_id = "primary", label = "Records in the input data", n_events = NA) {
  .ms_flow_add(analysis_id, "input", label, n, n_events)
}

#' Record one exclusion step: n_excluded records removed for `reason`.
#' A zero count is recorded too (it documents that the check was made).
ms_flow_exclude <- function(n_excluded, reason, analysis_id = "primary") {
  .ms_flow_add(analysis_id, "exclusion", reason, n_excluded)
}

#' Record the analysed N (and events, when the outcome has events).
ms_flow_analysed <- function(n, analysis_id = "primary", n_events = NA, label = "Analysed") {
  .ms_flow_add(analysis_id, "analysed", label, n, n_events)
}

#' Filter helper: returns data[keep, , drop = FALSE] and records the
#' exclusion. keep NA counts as excluded (the same as subset()).
ms_flow_filter <- function(data, keep, reason, analysis_id = "primary") {
  keep <- as.logical(keep)
  keep[is.na(keep)] <- FALSE
  ms_flow_exclude(sum(!keep), reason, analysis_id = analysis_id)
  data[keep, , drop = FALSE]
}

#' The case flow recorded so far (all analyses) as a data.frame.
ms_case_flow <- function() {
  rows <- .ms_run_state$flow
  if (!length(rows)) {
    return(data.frame(analysis_id = character(0), step = integer(0), stage = character(0),
                      reason = character(0), n = numeric(0), n_remaining = numeric(0),
                      n_events = numeric(0), stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, lapply(rows, function(r) as.data.frame(r, stringsAsFactors = FALSE)))
  out$step <- as.integer(out$step)
  out[MS_CASE_FLOW_COLUMNS]
}


#' Record a report-only denominator path. Counts must come from the actual
#' source/prepared data, never a nominal recruitment target or weighted sum.
#' This helper does not filter, fit, impute, resample, or change random state.
ms_flow_counts <- function(n_input, n_analysed, analysis_id = "primary",
                           n_events = NA, unit = "records",
                           reason = "Complete-case, eligibility or analysis membership exclusions") {
  good <- function(x) length(x) == 1L && is.finite(x) && x >= 0 && x == floor(x)
  if (!good(n_input) || !good(n_analysed) || n_analysed > n_input) {
    warning("MS_CASE_FLOW_INVALID: input/analysed must be non-negative integer counts with analysed <= input; path not recorded.", call. = FALSE)
    return(invisible(FALSE))
  }
  ms_flow_input(n_input, analysis_id, label = paste("Input", unit))
  ms_flow_exclude(n_input - n_analysed, reason, analysis_id)
  ms_flow_analysed(n_analysed, analysis_id, n_events, label = paste("Analysed", unit))
  invisible(TRUE)
}

#' Register the denominators actually carried by fitted/report rows against
#' an independently counted input universe. Repeated analysis IDs are legal:
#' study-level, subgroup and diagnostic metrics can have different sets.
#' Every distinct reported denominator gets its own input -> exclusion ->
#' analysed path. The reason names its exact effect-row scopes. This is a
#' denominator audit, not a reconstructed variable-by-variable missingness
#' table: the combined exclusion reason must not be read as missing-only.
#' n_input may be a scalar or a function(row) for genuinely different units.
ms_flow_effects <- function(effects, n_input, unit = "records") {
  if (is.null(effects) || !is.data.frame(effects) || !nrow(effects) ||
      !all(c("analysis_id", "n_unweighted") %in% names(effects))) return(invisible(FALSE))
  keys <- c("analysis_id", "n_unweighted", intersect("n_events", names(effects)))
  groups <- unique(effects[keys])
  for (i in seq_len(nrow(groups))) {
    g <- groups[i, , drop = FALSE]
    n <- suppressWarnings(as.numeric(g$n_unweighted))
    if (length(n) != 1L || !is.finite(n)) next
    aid <- as.character(g$analysis_id)
    rows <- effects[!is.na(effects$analysis_id) & effects$analysis_id == aid &
                      !is.na(effects$n_unweighted) & effects$n_unweighted == n, , drop = FALSE]
    scopes <- intersect(c("term", "level", "stratum_var", "stratum", "timepoint"), names(rows))
    description <- paste(vapply(scopes, function(k) {
      values <- unique(as.character(rows[[k]])); values <- values[!is.na(values) & nzchar(values)]
      if (length(values)) paste0(k, "=", paste(values, collapse = "|")) else ""
    }, character(1)), collapse = "; ")
    ni <- if (is.function(n_input)) n_input(rows[1L, , drop = FALSE]) else n_input
    u <- if (is.function(unit)) unit(rows[1L, , drop = FALSE]) else unit
    ne <- if ("n_events" %in% names(g)) g$n_events else NA
    ms_flow_counts(ni, n, aid, ne, u,
      paste0("Complete-case, eligibility or analysis membership exclusions; reported scope: ", description))
  }
  invisible(TRUE)
}

#' Optional run-specific figure metadata, for flags/engines whose identical
#' filenames can represent different mark semantics. Does not touch figures.
ms_figure_record <- function(path, figure_type, min_mark_n = NA_integer_, evidence) {
  if (!ms_run_active()) return(invisible(FALSE))
  tryCatch({
    if (!requireNamespace("jsonlite", quietly = TRUE)) return(invisible(FALSE))
    path <- gsub("\\\\", "/", path)
    if (grepl("^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)", path)) stop("figure path must be relative")
    if (!is.null(min_mark_n) && !is.na(min_mark_n) &&
        (!is.finite(min_mark_n) || min_mark_n < 0 || min_mark_n != floor(min_mark_n))) stop("invalid figure count")
    if (is.null(.ms_run_state$figures)) .ms_run_state$figures <- list()
    .ms_run_state$figures[[path]] <- list(path = path, figure_type = figure_type,
      min_mark_n = if (is.null(min_mark_n) || is.na(min_mark_n)) NULL else as.integer(min_mark_n),
      evidence = as.character(evidence))
    jsonlite::write_json(list(schema_version = "medstat.figure-metadata.v1",
      figures = unname(.ms_run_state$figures)), ms_run_path("qc", "figure_metadata.json"),
      auto_unbox = TRUE, pretty = TRUE, null = "null")
    TRUE
  }, error = function(e) {
    warning(paste("MS_FIGURE_METADATA_UNAVAILABLE:", conditionMessage(e)), call. = FALSE)
    FALSE
  })
}
