# CLI helpers kept separate so the runner is a small, auditable IO boundary.
# All parsing is data-only. No eval(), shell interpolation, downloads or installs.

DD_USAGE <- paste0(
  "descriptive-distribution 0.2.0\n\n",
  "Usage: Rscript run_descdist.R --data PATH --outdir PATH --spec JSON_OR_FILE\n",
  "   or: Rscript run_descdist.R --data PATH --outdir PATH --analysis MODE --outcome COL [options]\n\n",
  "IO and transport\n",
  "  --help                         Print this parameter list and exit\n",
  "  --data PATH                    Required local CSV; one independent person per row\n",
  "  --outdir PATH                  Required new or empty output directory\n",
  "  --out PATH                     Backward-compatible alias for --outdir\n",
  "  --prefix TEXT                  Filename prefix; default descriptive_distribution\n",
  "  --spec JSON_OR_FILE            Inline JSON object or existing local JSON file\n",
  "                                 Cannot be combined with the flat spec options below\n\n",
  "Flat spec options (hyphens and underscores are both accepted)\n",
  "  --spec-version TEXT            descdist.v1 (default)\n",
  "  --analysis MODE                distribution_comparison, direct_standardization,\n",
  "                                 joint_standardization, or weighted_quantiles\n",
  "  --id COL                       Unique internal ID column; default row_key\n",
  "  --outcome COL                  Required numeric outcome column\n",
  "  --group COL                    Optional group column\n",
  "  --group-levels JSON_OR_CSV      Explicit ordered group labels\n",
  "  --reference-group TEXT         Fixed reference label; required for comparison\n",
  "  --strata JSON_OR_CSV            Fixed categorical stratum columns\n",
  "  --standard-population JSON     Inline array of stratum objects plus weight\n",
  "  --weight COL                   Fixed individual weight column; weighted mode only\n",
  "  --estimand TEXT                mean (default) or proportion (direct mode only)\n",
  "  --quantile-grid JSON_OR_CSV     Fixed probabilities in (0,1); default .05:.95 by .05\n",
  "  --cdf-grid JSON_OR_CSV          Fixed native-unit thresholds; weighted mode requires\n",
  "  --inference JSON               Inline inference object; cannot mix inference flags\n",
  "  --inference-method TEXT        none or iid_stratified_bootstrap; mode default\n",
  "  --replicates INTEGER           Bootstrap replicates; default 2000, range 200:100000\n",
  "  --seed INTEGER                 RNG seed; default 20261010\n",
  "  --confidence-level NUMBER      Only 0.95 is supported\n",
  "  --min-success-fraction NUMBER  Minimum valid bootstrap fraction; default 0.95\n",
  "  --min-cell-n INTEGER           Minimum person count; default 10, cannot be lower\n",
  "  --make-figures BOOL            true or false; default true\n",
  "  --lang en                      English display only; default en\n",
  "  --var-meta JSON_OR_FILE          Original label, unit and scale metadata\n",
  "  --labels MAP                   Display-only key=Label;key=Label map\n",
  "  --labels-file PATH             CSV with variable (or key),label\n",
  "  --force true|false             false accepted; true cannot bypass release guards\n",
  "  --unit TEXT                    Display-only outcome unit; default native units\n\n",
  "Space-separated and equals-sign forms of every option work. Use JSON arrays for labels containing commas.\n",
  "Existing outputs are never overwritten; failed reuse gets a separate failure folder.\n",
  "Requires existing R >= 4.0.0 and jsonlite; this command never installs dependencies.\n"
)

dd_parse_cli <- function(argv) {
  allowed <- c("data", "outdir", "out", "prefix", "spec", "spec_version", "analysis", "id",
    "outcome", "group", "group_levels", "reference_group", "strata", "standard_population",
    "weight", "estimand", "quantile_grid", "cdf_grid", "inference", "inference_method",
    "replicates", "seed", "confidence_level", "min_success_fraction", "min_cell_n",
    "make_figures", "unit", "lang", "labels", "labels_file", "force", "var_meta")
  opts <- list(); i <- 1L
  while (i <= length(argv)) {
    token <- argv[i]
    if (!startsWith(token, "--")) dd_fail("INVALID_CLI", "Expected a named option")
    token <- substring(token, 3L)
    equals <- regexpr("=", token, fixed = TRUE)[1L]
    if (equals > 0L) {
      key <- substr(token, 1L, equals - 1L)
      value <- substring(token, equals + 1L)
    } else {
      key <- token
      if (gsub("-", "_", key, fixed=TRUE) %in% c("make_figures", "force") &&
          (i == length(argv) || startsWith(argv[i+1L], "--"))) {
        value <- "true"
      } else {
        i <- i + 1L
        if (i > length(argv) || startsWith(argv[i], "--"))
          dd_fail("INVALID_CLI", "Every nonboolean option except --help requires a value")
        value <- argv[i]
      }
    }
    key <- gsub("-", "_", key, fixed = TRUE)
    if (!key %in% allowed || key %in% names(opts) || !nzchar(value))
      dd_fail("INVALID_CLI", "Unknown, duplicate or empty option")
    opts[[key]] <- value; i <- i + 1L
  }
  if (!is.null(opts[["out"]])) {
    if (!is.null(opts[["outdir"]])) dd_fail("INVALID_CLI", "Use only one of --outdir and --out")
    opts[["outdir"]] <- opts[["out"]]; opts[["out"]] <- NULL
  }
  if (is.null(opts[["data"]]) || is.null(opts[["outdir"]]))
    dd_fail("INVALID_CLI", "--data and --outdir are required")
  if (!is.null(opts[["lang"]]) && opts[["lang"]] != "en") dd_fail("UNSUPPORTED_LANGUAGE", "Only --lang en is supported")
  if (!is.null(opts[["force"]]) && !tolower(opts[["force"]]) %in% c("true", "false")) dd_fail("INVALID_CLI", "force must be true|false")
  if (identical(tolower(opts[["force"]] %||% "false"), "true")) dd_fail("QC_OVERRIDE_UNSUPPORTED", "force cannot bypass release guards")
  if (!is.null(opts[["labels"]]) && !is.null(opts[["labels_file"]])) dd_fail("INVALID_CLI", "Use --labels or --labels-file")
  opts[["prefix"]] <- opts[["prefix"]] %||% "descriptive_distribution"
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]{0,79}$", opts[["prefix"]]))
    dd_fail("INVALID_CLI", "prefix must be 1-80 ASCII letters, digits, underscore, dot or hyphen, starting alphanumeric")
  opts
}

dd_json_value <- function(text, kind) {
  if (!startsWith(trimws(text), if (kind == "object") "{" else "["))
    dd_fail("INVALID_CLI", paste("Expected inline JSON", kind))
  value <- tryCatch(jsonlite::fromJSON(text, simplifyVector = FALSE),
    error = function(e) dd_fail("INVALID_SPEC", "Malformed JSON input"))
  if (!is.list(value) || (kind == "object" && is.null(names(value))))
    dd_fail("INVALID_SPEC", paste("Expected JSON", kind))
  value
}

dd_cli_vector <- function(text, numeric = FALSE) {
  is_json <- startsWith(trimws(text), "[")
  values <- if (is_json) dd_json_value(text, "array") else strsplit(text, ",", fixed = TRUE)[[1L]]
  if (is_json && numeric && any(!vapply(values, function(x) is.numeric(x) && length(x) == 1L && is.finite(x), logical(1))))
    dd_fail("INVALID_CLI", "Expected an array of finite numeric scalars")
  if (numeric) {
    values <- unlist(values, use.names = FALSE)
    if (!is.numeric(values) && !is.character(values)) dd_fail("INVALID_CLI", "Expected numeric vector")
    values <- suppressWarnings(as.numeric(values))
    if (!length(values) || any(!is.finite(values))) dd_fail("INVALID_CLI", "Expected finite numeric vector")
  } else {
    if (is.list(values) && any(!vapply(values, function(x) is.character(x) && length(x) == 1L, logical(1))))
      dd_fail("INVALID_CLI", "Expected string labels")
    values <- unlist(values, use.names = FALSE)
    if (!is.character(values) || !length(values) || any(!nzchar(values)))
      dd_fail("INVALID_CLI", "Expected nonempty string labels")
  }
  values
}

dd_spec_from_cli <- function(opts) {
  transport <- c("data", "outdir", "prefix", "spec", "lang", "labels", "labels_file", "force", "var_meta")
  flat <- opts[setdiff(names(opts), transport)]
  if (!is.null(opts[["spec"]])) {
    if (length(flat)) dd_fail("INVALID_CLI", "Do not mix --spec and flat spec options")
    text <- opts[["spec"]]
    if (!startsWith(trimws(text), "{")) {
      if (!file.exists(text) || dir.exists(text)) dd_fail("INVALID_SPEC", "spec must be inline JSON or an existing local file")
      text <- paste(readLines(text, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    }
    return(dd_json_value(text, "object"))
  }
  spec <- flat
  spec[["spec_version"]] <- spec[["spec_version"]] %||% "descdist.v1"
  for (name in intersect(c("group_levels", "strata"), names(spec))) spec[[name]] <- dd_cli_vector(spec[[name]])
  for (name in intersect(c("quantile_grid", "cdf_grid"), names(spec))) spec[[name]] <- dd_cli_vector(spec[[name]], numeric = TRUE)
  for (name in intersect(c("min_cell_n", "replicates", "seed", "confidence_level", "min_success_fraction"), names(spec))) {
    value <- suppressWarnings(as.numeric(spec[[name]]))
    if (length(value) != 1L || !is.finite(value)) dd_fail("INVALID_CLI", "Expected finite numeric scalar")
    spec[[name]] <- value
  }
  if (!is.null(spec[["standard_population"]])) spec[["standard_population"]] <- dd_json_value(spec[["standard_population"]], "array")
  if (!is.null(spec[["make_figures"]])) {
    value <- tolower(spec[["make_figures"]])
    if (!value %in% c("true", "false")) dd_fail("INVALID_CLI", "make_figures must be true or false")
    spec[["make_figures"]] <- identical(value, "true")
  }
  inf_keys <- intersect(c("inference_method", "replicates", "seed", "confidence_level", "min_success_fraction"), names(spec))
  if (!is.null(spec[["inference"]])) {
    if (length(inf_keys)) dd_fail("INVALID_CLI", "Do not mix --inference with inference flags")
    spec[["inference"]] <- dd_json_value(spec[["inference"]], "object")
  } else if (length(inf_keys)) {
    inference <- spec[inf_keys]
    names(inference)[names(inference) == "inference_method"] <- "method"
    spec[inf_keys] <- NULL; spec[["inference"]] <- inference
  }
  spec
}

# Keep the exact upstream helper in its own namespace. Its permissive %||%
# must not replace this module's stricter null-only definition.
dd_run_record <- function(path) {
  record <- new.env(parent = baseenv())
  sys.source(path, envir = record)
  raw_row <- record$.ms_cond_row
  record$.ms_cond_row <- function(cond) {
    cls <- if (inherits(cond, "error")) "error" else if (inherits(cond, "warning")) "warning" else "message"
    code <- if (inherits(cond, "descdist_error")) cond$code else toupper(cls)
    # Do not export original condition messages/calls: parser errors can contain
    # patient values, input paths or command arguments. Record only safe codes.
    if (!is.character(code) || length(code) != 1L || !grepl("^[A-Z][A-Z0-9_]*$", code)) code <- "RUNTIME"
    safe <- structure(list(message = paste0("MS_DESCDIST_", code, ": details withheld from exported records"), call = NULL),
      class = c(cls, "condition"))
    raw_row(safe)
  }
  record
}

dd_release_case_flow <- function(record, result) {
  # Exact input/exclusion totals could reveal rare differences. Export only
  # denominators already released in the main table, never extra complements.
  rows <- result$metrics[result$metrics$statistic %in% c("mean", "proportion"), , drop = FALSE]
  for (i in seq_len(nrow(rows))) if (is.finite(rows$n[i]) && rows$n[i] >= result$spec$min_cell_n && !nzchar(rows$suppression[i])) {
    record$ms_flow_analysed(rows$n[i], analysis_id = paste0("group_", i),
      label = "Previously released group denominator; input and exclusions withheld")
  }
  record$.ms_flow_rewrite() # Also creates a valid header-only table if all groups are withheld.
}

# Display-only labels; never change raw data, grouping or released counts.
dd_cli_labels <- function(opts) {
  if (!is.null(opts$labels_file)) {
    d <- utils::read.csv(opts$labels_file, stringsAsFactors=FALSE, check.names=FALSE)
    key <- if ("variable" %in% names(d)) "variable" else "key"
    if (!all(c(key,"label") %in% names(d)) || anyNA(d[,c(key,"label")]) || anyDuplicated(d[[key]]))
      dd_fail("INVALID_CLI", "Labels CSV needs unique variable (or key),label")
    return(stats::setNames(as.character(d$label),as.character(d[[key]])))
  }
  map <- character(0)
  if (!is.null(opts$labels)) for (part in strsplit(opts$labels,";",fixed=TRUE)[[1L]]) {
    at <- regexpr("=",part,fixed=TRUE)[1L]
    if (at < 2L) dd_fail("INVALID_CLI", "Labels require key=Label pairs")
    key <- trimws(substr(part,1L,at-1L)); value <- trimws(substring(part,at+1L))
    if (!nzchar(value) || key %in% names(map)) dd_fail("INVALID_CLI", "Labels must be unique and nonempty")
    map[[key]] <- value
  }
  map
}
