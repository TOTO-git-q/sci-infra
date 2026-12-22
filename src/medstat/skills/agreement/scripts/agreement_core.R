#!/usr/bin/env Rscript
# agreement_core.R -- input handling, estimand construction, and the four
# computation routes of the medstat `agreement` module.
#
# Contract: research/phase3/P3-agreement.md.
# ASCII only on purpose: R on Windows with a non-UTF8 locale mangles UTF-8
# source (see _shared/docs/CONVENTIONS.md section 2).
#
# Scope ruling carried through every function in this file (P3-agreement.md
# section "Status and scope ruling"): agreement asks whether measurements
# coincide under a stated design. It is NOT validity and NOT accuracy. No
# function here may emit the words "valid", "validity", "accurate", or
# "accuracy" about an agreement coefficient, and run_agreement.R enforces that
# with a release scan over every reader-facing artifact.

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# --------------------------------------------------------------- constants ---

AG_SCHEMA_VERSION <- "1.0.0"

# Suite QC thresholds, disclosed as guardrails rather than universal cutoffs
# (P3-agreement.md 1.1 and section 5).
AG_DEFAULTS <- list(
  paradox_agreement = 0.80,
  paradox_kappa = 0.60,
  paradox_prevalence_index = 0.50,
  paradox_bias_index = 0.20,
  marginal_tv_distance = 0.20,   # AG-08 for non-binary tables
  ba_spearman_rho = 0.40,        # AG-13
  ba_studentized = 3,            # AG-13
  qba_discard_warn = 0.01,       # AG-15
  qba_discard_block = 0.20       # AG-15
)

AG_INTERPRETATION_CAVEAT <- paste(
  "Interpretation bands are conventions, not universal clinical thresholds;",
  "magnitude should be judged against measurement purpose, prevalence,",
  "consequences of disagreement, and confidence interval."
)

# --------------------------------------------------------------- utilities ---

ag_stop <- function(code, fmt, ...) {
  stop(sprintf(paste0(code, ": ", fmt), ...), call. = FALSE)
}

ag_is_blank <- function(x) is.null(x) || length(x) == 0 || all(is.na(x)) || all(!nzchar(trimws(as.character(x))))

ag_split_csv <- function(v, numeric = FALSE) {
  if (ag_is_blank(v)) return(NULL)
  p <- trimws(strsplit(as.character(v), ",", fixed = TRUE)[[1]])
  p <- p[nzchar(p)]
  if (!length(p)) return(NULL)
  if (numeric) {
    num <- suppressWarnings(as.numeric(p))
    if (any(is.na(num))) ag_stop("MS_INVALID_PARAMETER", "expected a comma-separated list of numbers, got '%s'.", v)
    return(num)
  }
  p
}

ag_as_bool <- function(v, key) {
  if (is.null(v)) return(NULL)
  s <- tolower(trimws(as.character(v)))
  if (identical(s, "true")) return(TRUE)
  if (identical(s, "false")) return(FALSE)
  ag_stop("MS_INVALID_PARAMETER", "--%s accepts only 'true' or 'false', got '%s'.", key, v)
}

ag_as_num <- function(v, key) {
  if (is.null(v)) return(NULL)
  x <- suppressWarnings(as.numeric(v))
  if (length(x) != 1 || is.na(x) || !is.finite(x)) {
    ag_stop("MS_INVALID_PARAMETER", "--%s must be a single finite number, got '%s'.", key, as.character(v))
  }
  x
}

ag_as_int <- function(v, key) {
  x <- ag_as_num(v, key)
  if (is.null(x)) return(NULL)
  if (abs(x - round(x)) > 1e-9) ag_stop("MS_INVALID_PARAMETER", "--%s must be an integer, got '%s'.", key, as.character(v))
  as.integer(round(x))
}

ag_sha256 <- function(path) {
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(file = path, algo = "sha256"))
  }
  # tools::md5sum is base; a hash is still recorded, its algorithm is declared.
  paste0("md5:", unname(tools::md5sum(path)))
}

ag_hash_record <- function(x) {
  flat <- ag_flatten_record(x)
  key <- paste(sprintf("%s=%s", names(flat), unname(flat)), collapse = "|")
  if (requireNamespace("digest", quietly = TRUE)) {
    return(digest::digest(key, algo = "sha256"))
  }
  paste0("md5:", digest_fallback(key))
}

digest_fallback <- function(s) {
  tf <- tempfile()
  on.exit(unlink(tf), add = TRUE)
  writeLines(s, tf, useBytes = TRUE)
  unname(tools::md5sum(tf))
}

ag_flatten_record <- function(x, prefix = "") {
  out <- character(0)
  if (is.null(x)) return(stats::setNames("NULL", prefix))
  if (!is.list(x)) {
    v <- if (length(x) == 0) "" else paste(format(x, trim = TRUE, scientific = FALSE), collapse = ";")
    return(stats::setNames(v, prefix))
  }
  nms <- names(x)
  if (is.null(nms)) nms <- as.character(seq_along(x))
  ord <- order(nms)
  for (i in ord) {
    key <- if (nzchar(prefix)) paste0(prefix, ".", nms[i]) else nms[i]
    out <- c(out, ag_flatten_record(x[[i]], key))
  }
  out
}

# One display formatter, applied at render time only (MUST-04 / MUST-13).
ag_fmt <- function(x, digits = 2) {
  if (length(x) == 0) return("NA")
  vapply(x, function(v) {
    if (is.na(v)) return("NA")
    if (!is.finite(v)) return("NA")
    formatC(round(v, digits), format = "f", digits = digits)
  }, character(1))
}

ag_fmt_pct <- function(x, digits = 1) {
  if (length(x) == 0) return("NA")
  vapply(x, function(v) {
    if (is.na(v) || !is.finite(v)) return("NA")
    formatC(round(100 * v, digits), format = "f", digits = digits)
  }, character(1), USE.NAMES = FALSE)
}

ag_fmt_p <- function(p) {
  # MUST-13: never "p = 0.000"; never "p = <0.001".
  if (is.null(p) || length(p) != 1 || is.na(p)) return("p not estimable")
  if (p < 0.0001) return("p < 0.0001")
  if (p < 0.001) return("p < 0.001")
  sprintf("p = %s", formatC(round(p, 3), format = "f", digits = 3))
}

# A third-party package's condition message may carry cli decoration glyphs
# (U+2716 and friends) and embedded newlines. Such a string is kept only in the
# machine result, and only after it has been reduced to a single ASCII line, so
# that a JSON reader never meets a codepoint the rest of this module forbids.
ag_ascii_message <- function(x) {
  if (is.null(x) || length(x) != 1 || is.na(x)) return(NA_character_)
  x <- gsub("[[:space:]]+", " ", as.character(x))
  x <- iconv(x, from = "UTF-8", to = "ASCII", sub = "")
  if (is.na(x)) return(NA_character_)
  x <- trimws(gsub(" +", " ", x))
  if (!nzchar(x)) NA_character_ else x
}

ag_safe_prefix <- function(prefix) {
  if (is.null(prefix) || !nzchar(prefix)) ag_stop("MS_INVALID_PARAMETER", "--prefix is required.")
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", prefix)) {
    ag_stop("MS_INVALID_PARAMETER", "--prefix must match [A-Za-z0-9][A-Za-z0-9._-]*, got '%s'.", prefix)
  }
  prefix
}

# --------------------------------------------------------------- packages ----

# Controlled namespace shim (P3-agreement.md 8.7): dependency-missing tests are
# mandatory even when the package is installed, so the boundary check honours
# MEDSTAT_AGREEMENT_SIMULATE_MISSING (a comma-separated package list) instead of
# requiring an uninstall. Nothing else in the module may call requireNamespace()
# directly.
ag_pkg_available <- function(pkg) {
  shim <- Sys.getenv("MEDSTAT_AGREEMENT_SIMULATE_MISSING", "")
  if (nzchar(shim) && pkg %in% trimws(strsplit(shim, ",", fixed = TRUE)[[1]])) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

ag_pkg_version <- function(pkg) {
  if (!ag_pkg_available(pkg)) return(NA_character_)
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
}

ag_pkg_record <- function(pkg, role) {
  list(name = pkg, role = role,
       status = if (ag_pkg_available(pkg)) "available" else "missing",
       version = ag_pkg_version(pkg))
}

ag_require_pkg <- function(pkg, role, route) {
  if (!ag_pkg_available(pkg)) {
    ag_stop("MS_PACKAGE_MISSING",
            paste0("the %s route requires the '%s' package (%s) and it is not installed in this R library. ",
                   "This module never installs packages and never reimplements a package's estimator. ",
                   "Required action: install '%s' (or run the analysis in an R library that has it) and rerun."),
            route, pkg, role, pkg)
  }
  invisible(TRUE)
}

# ------------------------------------------------------------------ labels ---

ag_read_labels <- function(path) {
  if (!file.exists(path)) ag_stop("MS_FILE_NOT_FOUND", "label file '%s' does not exist.", basename(path))
  ext <- tolower(tools::file_ext(path))
  raw <- NULL
  if (ext %in% c("yaml", "yml")) {
    if (!ag_pkg_available("yaml")) ag_stop("MS_PACKAGE_MISSING", "reading a YAML label map requires the 'yaml' package.")
    raw <- yaml::read_yaml(path)
  } else if (ext == "json") {
    if (!ag_pkg_available("jsonlite")) ag_stop("MS_PACKAGE_MISSING", "reading a JSON label map requires the 'jsonlite' package.")
    raw <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  } else if (ext == "csv") {
    df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("key", "label") %in% names(df))) {
      ag_stop("MS_INVALID_PARAMETER", "a CSV label map needs columns 'key' and 'label'.")
    }
    raw <- as.list(stats::setNames(as.character(df$label), as.character(df$key)))
  } else {
    ag_stop("MS_INVALID_PARAMETER", "--labels must be .yaml/.yml, .json, or .csv, got '%s'.", basename(path))
  }
  if (!is.list(raw)) raw <- as.list(raw)
  # A nested 'labels:' block is accepted so a single YAML file can carry both
  # the map and other module-local settings.
  if (!is.null(raw$labels) && is.list(raw$labels)) raw <- raw$labels
  flat <- unlist(raw, recursive = TRUE, use.names = TRUE)
  if (is.null(flat) || !length(flat)) ag_stop("MS_INVALID_PARAMETER", "the label map is empty.")
  nms <- names(flat)
  if (ext %in% c("yaml", "yml") && any(nms %in% c("TRUE", "FALSE"))) {
    # YAML 1.1 coerces bare Yes:/No:/On:/Off:/Y:/N: KEYS to booleans, and
    # Yes/No are the most common binary category codes in this domain. Recover
    # the literal spelling from the file text rather than guessing which of the
    # many boolean spellings the author used.
    nms <- ag_recover_yaml_keys(path, nms)
  }
  stats::setNames(as.character(flat), nms)
}

AG_YAML_BOOL_TOKENS <- c("y", "Y", "yes", "Yes", "YES", "n", "N", "no", "No", "NO",
                         "true", "True", "TRUE", "false", "False", "FALSE",
                         "on", "On", "ON", "off", "Off", "OFF")

ag_recover_yaml_keys <- function(path, nms) {
  lines <- readLines(path, warn = FALSE)
  keys <- character(0)
  for (ln in lines) {
    if (!grepl("^[^#[:space:]].*:", ln)) next
    k <- sub(":.*$", "", ln)
    k <- gsub("^\\s*[\"']?|[\"']?\\s*$", "", k)
    keys <- c(keys, k)
  }
  if (length(keys) != length(nms)) {
    ag_stop("MS_INVALID_PARAMETER",
            paste0("the YAML label map contains a key that YAML 1.1 reads as a boolean (Yes, No, On, Off, Y, N, ",
                   "True, False). Required action: quote those keys, for example \"Yes\": \"Pressure injury\"."))
  }
  for (i in seq_along(nms)) {
    if (nms[i] %in% c("TRUE", "FALSE") && keys[i] %in% AG_YAML_BOOL_TOKENS) nms[i] <- keys[i]
  }
  nms
}

ag_label <- function(map, key, fallback = NULL) {
  if (is.null(key) || is.na(key)) return(fallback %||% "the measurement")
  k <- as.character(key)
  if (!is.null(map) && k %in% names(map) && nzchar(map[[k]])) return(unname(map[[k]]))
  fallback
}

# MUST-02: a missing label for a reader-facing key is fatal BEFORE computation.
ag_require_labels <- function(map, keys, what) {
  keys <- unique(keys[!is.na(keys) & nzchar(keys)])
  missing <- keys[!keys %in% names(map)]
  if (length(missing)) {
    ag_stop("MS_LABEL_MISSING",
            paste0("the label map does not cover %s: %s. Every reader-facing %s must have an English label ",
                   "because raw column names and category codes must never reach a table, figure, or draft ",
                   "(AG-03). Required action: add the missing key(s) to --labels and rerun."),
            what, paste(sprintf("'%s'", missing), collapse = ", "), what)
  }
  invisible(TRUE)
}

# ------------------------------------------------------------------- input ---

ag_read_csv <- function(path) {
  if (!file.exists(path)) ag_stop("MS_FILE_NOT_FOUND", "input file '%s' does not exist.", basename(path))
  df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(df)) ag_stop("MS_EMPTY_DATA", "input file '%s' has no rows.", basename(path))
  df
}

ag_need_cols <- function(df, cols, what) {
  missing <- cols[!cols %in% names(df)]
  if (length(missing)) {
    ag_stop("MS_MISSING_COLUMN", "%s not found in the input: %s. Available columns: %s.",
            what, paste(sprintf("'%s'", missing), collapse = ", "),
            paste(sprintf("'%s'", names(df)), collapse = ", "))
  }
  invisible(TRUE)
}

# Reshape wide / long / counts into ONE representation: a subject-by-rater
# character matrix (`ratings`), plus the analysed subject count. Counts input
# has no subjects, so it is expanded to one row per tabulated unit and the
# absence of stable IDs is recorded in the estimand.
ag_build_ratings <- function(df, format, id_col, rater_cols, rater_col, rating_col,
                             count_col, levels_declared) {
  format <- match.arg(format, c("wide", "long", "counts"))

  if (format == "wide") {
    if (is.null(rater_cols) || length(rater_cols) < 2) {
      ag_stop("MS_INVALID_PARAMETER", "--rater-cols must name at least two columns for wide input.")
    }
    ag_need_cols(df, rater_cols, "the --rater-cols column(s)")
    if (is.null(id_col)) ag_stop("MS_INVALID_PARAMETER", "--id-col is required for wide input (MUST-01).")
    ag_need_cols(df, id_col, "the --id-col column")
    ids <- as.character(df[[id_col]])
    if (any(is.na(ids) | !nzchar(trimws(ids)))) {
      ag_stop("MS_INVALID_INPUT",
              "AG-01: %d row(s) have a missing or blank subject ID in '%s'. Every subject needs a non-missing stable ID.",
              sum(is.na(ids) | !nzchar(trimws(ids))), id_col)
    }
    dup <- ids[duplicated(ids)]
    if (length(dup)) {
      ag_stop("MS_DUPLICATE_ID",
              "AG-02: wide input must have one row per subject, but %d duplicate ID(s) were found (for example: %s).",
              length(unique(dup)), paste(utils::head(unique(dup), 3), collapse = ", "))
    }
    mat <- as.matrix(df[, rater_cols, drop = FALSE])
    mat <- apply(mat, 2, function(z) trimws(as.character(z)))
    if (is.null(dim(mat))) mat <- matrix(mat, nrow = 1, dimnames = list(NULL, rater_cols))
    rownames(mat) <- ids
    colnames(mat) <- rater_cols
    # MUST-01: a missing rating CELL is fatal on this route too. Without this
    # check the two-rater wide route complete-cased silently, because sort()
    # drops NA before level resolution and an NA matrix subscript makes the
    # contingency increment a no-op, so the subject vanished with no guardrail.
    gap <- is.na(mat) | !nzchar(mat)
    if (any(gap)) {
      pos <- which(gap, arr.ind = TRUE)
      first <- utils::head(seq_len(nrow(pos)), 3)
      ag_stop("MS_INVALID_INPUT",
              paste0("AG-01: %d rating cell(s) are missing or blank (for example: %s). ",
                     "v1 uses --missing fail only; complete the ratings or drop the incomplete ",
                     "subjects yourself before this step, so the analysed count is your decision."),
              sum(gap),
              paste(sprintf("subject '%s' / rater '%s'",
                            ids[pos[first, 1]], rater_cols[pos[first, 2]]), collapse = "; "))
    }
    weights <- rep(1L, nrow(mat))
    return(list(ratings = mat, weights = weights, ids = ids, raters = rater_cols,
                n_input = nrow(df), has_ids = TRUE))
  }

  if (format == "long") {
    if (is.null(id_col) || is.null(rater_col) || is.null(rating_col)) {
      ag_stop("MS_INVALID_PARAMETER", "long input needs --id-col, --rater-col, and --rating-col.")
    }
    ag_need_cols(df, c(id_col, rater_col, rating_col), "the long-format column(s)")
    ids <- as.character(df[[id_col]])
    rr <- as.character(df[[rater_col]])
    vv <- trimws(as.character(df[[rating_col]]))
    if (any(is.na(ids) | !nzchar(trimws(ids)))) {
      ag_stop("MS_INVALID_INPUT", "AG-01: %d long-format row(s) have a missing subject ID.",
              sum(is.na(ids) | !nzchar(trimws(ids))))
    }
    # Defect E13 (audit 2026-10): a blank or missing rating in long format used
    # to reach the contingency step and crash untyped. Same MUST-01 gap check
    # as the wide route.
    vgap <- is.na(vv) | !nzchar(vv)
    if (any(vgap)) {
      first <- utils::head(which(vgap), 3)
      ag_stop("MS_INVALID_INPUT",
              paste0("AG-01: %d rating cell(s) are missing or blank (for example: %s). ",
                     "v1 uses --missing fail only; complete the ratings or drop the incomplete ",
                     "subjects yourself before this step, so the analysed count is your decision."),
              sum(vgap),
              paste(sprintf("subject '%s' / rater '%s'", ids[first], rr[first]), collapse = "; "))
    }
    pair <- paste(ids, rr, sep = "\r")
    if (anyDuplicated(pair)) {
      d <- unique(pair[duplicated(pair)])
      ag_stop("MS_DUPLICATE_ID",
              "AG-02: long input must have one row per subject-rater pair, but %d duplicate pair(s) were found (for example: %s).",
              length(d), paste(sub("\r", " / ", utils::head(d, 3)), collapse = "; "))
    }
    raters <- if (!is.null(rater_cols)) rater_cols else unique(rr)
    unknown <- setdiff(unique(rr), raters)
    if (length(unknown)) {
      ag_stop("MS_INVALID_INPUT", "AG-01: the long input contains rater value(s) not declared in --rater-cols: %s.",
              paste(sprintf("'%s'", unknown), collapse = ", "))
    }
    subj <- unique(ids)
    mat <- matrix(NA_character_, nrow = length(subj), ncol = length(raters),
                  dimnames = list(subj, raters))
    mat[cbind(match(ids, subj), match(rr, raters))] <- vv
    if (anyNA(mat)) {
      nmiss <- sum(is.na(mat))
      ag_stop("MS_NONRECTANGULAR",
              paste0("AG-02: the subject-by-rater matrix is not rectangular -- %d subject-rater cell(s) have no row. ",
                     "v1 refuses silent listwise deletion; supply a complete matrix or drop the incomplete subjects yourself."),
              nmiss)
    }
    return(list(ratings = mat, weights = rep(1L, nrow(mat)), ids = subj, raters = raters,
                n_input = nrow(df), has_ids = TRUE))
  }

  # counts
  if (is.null(rater_cols) || length(rater_cols) != 2) {
    ag_stop("MS_INVALID_PARAMETER", "counts input needs exactly two --rater-cols (the row rater and the column rater).")
  }
  if (is.null(count_col)) ag_stop("MS_INVALID_PARAMETER", "counts input needs --count-col.")
  ag_need_cols(df, c(rater_cols, count_col), "the counts column(s)")
  a <- trimws(as.character(df[[rater_cols[1]]]))
  b <- trimws(as.character(df[[rater_cols[2]]]))
  # MUST-01, counts route: a blank category label would become its own silent
  # cell, so it is refused here for the same reason a missing rating is.
  cat_gap <- is.na(a) | !nzchar(a) | is.na(b) | !nzchar(b)
  if (any(cat_gap)) {
    ag_stop("MS_INVALID_INPUT",
            "AG-01: %d counts row(s) have a missing or blank category in '%s' or '%s'.",
            sum(cat_gap), rater_cols[1], rater_cols[2])
  }
  n <- df[[count_col]]
  if (!is.numeric(n)) n <- suppressWarnings(as.numeric(n))
  if (any(is.na(n)) || any(!is.finite(n)) || any(n < 0) || any(abs(n - round(n)) > 1e-9)) {
    ag_stop("MS_INVALID_INPUT", "AG-01: '%s' must contain non-negative integer counts.", count_col)
  }
  n <- as.integer(round(n))
  cell <- paste(a, b, sep = "\r")
  if (anyDuplicated(cell)) {
    d <- unique(cell[duplicated(cell)])
    ag_stop("MS_DUPLICATE_ID", "AG-02: counts input must have exactly one row per cell, but %d cell(s) repeat (for example: %s).",
            length(d), paste(sub("\r", " x ", utils::head(d, 3)), collapse = "; "))
  }
  lv <- levels_declared %||% sort(unique(c(a, b)))
  want <- expand.grid(r = lv, c = lv, stringsAsFactors = FALSE)
  want_cell <- paste(want$r, want$c, sep = "\r")
  gap <- setdiff(want_cell, cell)
  if (length(gap)) {
    ag_stop("MS_INVALID_INPUT",
            paste0("AG-01: counts input must contain exactly one row per declared cell, but %d cell(s) are absent ",
                   "(for example: %s). Add the zero-count rows explicitly so the tabulation is auditable."),
            length(gap), paste(sub("\r", " x ", utils::head(gap, 3)), collapse = "; "))
  }
  keep <- n > 0
  mat <- cbind(a[keep], b[keep])
  colnames(mat) <- rater_cols
  rownames(mat) <- NULL
  list(ratings = mat, weights = n[keep], ids = NULL, raters = rater_cols,
       n_input = sum(n), has_ids = FALSE)
}

# ------------------------------------------------------- categorical route ---

ag_resolve_levels <- function(ratings, scale, levels_declared) {
  observed <- sort(unique(as.vector(ratings)))
  if (scale == "ordinal") {
    if (is.null(levels_declared)) {
      ag_stop("MS_LEVELS_REQUIRED",
              paste0("AG-04: ordinal categories require an explicit ordered level vector via --levels. ",
                     "This module never infers or alphabetises an ordinal scale. Observed categories (alphabetical, ",
                     "NOT an implied order): %s."),
              paste(sprintf("'%s'", observed), collapse = ", "))
    }
  }
  lv <- levels_declared %||% observed
  if (anyDuplicated(lv)) {
    ag_stop("MS_INVALID_PARAMETER", "AG-04: --levels contains duplicate entries: %s.",
            paste(sprintf("'%s'", unique(lv[duplicated(lv)])), collapse = ", "))
  }
  extra <- setdiff(observed, lv)
  if (length(extra)) {
    ag_stop("MS_LEVEL_MISMATCH",
            "AG-04: the data contain categories outside --levels. Declared: %s. Observed: %s. Unexpected: %s.",
            paste(sprintf("'%s'", lv), collapse = ", "),
            paste(sprintf("'%s'", observed), collapse = ", "),
            paste(sprintf("'%s'", extra), collapse = ", "))
  }
  lv
}

ag_contingency <- function(ratings, weights, levels) {
  a <- factor(ratings[, 1], levels = levels)
  b <- factor(ratings[, 2], levels = levels)
  tab <- matrix(0, nrow = length(levels), ncol = length(levels), dimnames = list(levels, levels))
  for (i in seq_along(a)) tab[as.integer(a[i]), as.integer(b[i])] <- tab[as.integer(a[i]), as.integer(b[i])] + weights[i]
  storage.mode(tab) <- "double"
  tab
}

ag_expand_pairs <- function(ratings, weights) {
  # Subject-level rows, used for the optional subject bootstrap (never a
  # cell-level bootstrap -- P3-agreement.md 1.2).
  idx <- rep(seq_len(nrow(ratings)), times = weights)
  ratings[idx, , drop = FALSE]
}

ag_interpret <- function(k, scheme) {
  if (is.na(k)) return(NA_character_)
  if (identical(scheme, "none")) return(NA_character_)
  if (k < 0) return("below chance expectation")
  if (identical(scheme, "mchugh")) {
    if (k <= 0.20) return("none")
    if (k <= 0.39) return("minimal")
    if (k <= 0.59) return("weak")
    if (k <= 0.79) return("moderate")
    if (k <= 0.90) return("strong")
    return("almost perfect")
  }
  # landis-koch (default)
  if (k <= 0.20) return("slight")
  if (k <= 0.40) return("fair")
  if (k <= 0.60) return("moderate")
  if (k <= 0.80) return("substantial")
  "almost perfect"
}

ag_scheme_label <- function(scheme) {
  switch(scheme,
         "landis-koch" = "Landis and Koch",
         "mchugh" = "McHugh",
         "none" = "no interpretation scheme",
         scheme)
}

# vcd::Kappa is the authoritative engine for the coefficient and its
# approximate large-sample SE (P3-agreement.md 1.2). The CI is
# kappa +/- z * SE and is retained WITHOUT truncation to [-1, 1].
ag_vcd_kappa <- function(tab, weights_kind, conf_level) {
  w <- switch(weights_kind,
              "none" = NULL,
              "linear" = "Equal-Spacing",
              "quadratic" = "Fleiss-Cohen",
              NULL)
  k <- if (is.null(w)) vcd::Kappa(tab) else vcd::Kappa(tab, weights = w)
  slot <- if (is.null(w)) k$Unweighted else k$Weighted
  est <- unname(slot[["value"]])
  se <- unname(slot[["ASE"]])
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  list(estimate = est, se = se,
       ci_lower = est - z * se, ci_upper = est + z * se,
       p_value = if (is.finite(se) && se > 0) 2 * stats::pnorm(-abs(est / se)) else NA_real_)
}

ag_bootstrap_kappa <- function(pairs, levels, weights_kind, conf_level, reps, seed) {
  set.seed(seed)
  n <- nrow(pairs)
  out <- rep(NA_real_, reps)
  for (i in seq_len(reps)) {
    idx <- sample.int(n, n, replace = TRUE)
    tb <- ag_contingency(pairs[idx, , drop = FALSE], rep(1L, n), levels)
    out[i] <- tryCatch(ag_vcd_kappa(tb, weights_kind, conf_level)$estimate,
                       error = function(e) NA_real_, warning = function(w) NA_real_)
  }
  ok <- out[is.finite(out)]
  alpha <- 1 - conf_level
  list(n_success = length(ok), n_fail = reps - length(ok),
       ci_lower = if (length(ok) > 1) unname(stats::quantile(ok, alpha / 2)) else NA_real_,
       ci_upper = if (length(ok) > 1) unname(stats::quantile(ok, 1 - alpha / 2)) else NA_real_)
}

ag_binary_companions <- function(tab, conf_level) {
  # Cell letters follow the DECLARED level order: a = [1,1], b = [1,2],
  # c = [2,1], d = [2,2] (P3-agreement.md 1.1). The first declared level plays
  # the algebraic role of "positive" in the specific-agreement formulas, so the
  # reader-facing tables name the level instead of saying "positive"/"negative"
  # -- a level vector declared as No,Yes would otherwise report "positive
  # agreement" for the category "No".
  a <- tab[1, 1]; b <- tab[1, 2]; c <- tab[2, 1]; d <- tab[2, 2]
  n <- a + b + c + d
  po <- (a + d) / n
  out <- list(
    n = n, a = a, b = b, c = c, d = d,
    observed_agreement = po,
    pabak = 2 * po - 1,
    prevalence_index = (a - d) / n,
    bias_index = (b - c) / n,
    specific_agreement_first = if ((2 * a + b + c) > 0) 2 * a / (2 * a + b + c) else NA_real_,
    specific_agreement_second = if ((2 * d + b + c) > 0) 2 * d / (2 * d + b + c) else NA_real_,
    engine = "epiR",
    engine_version = NA_character_,
    pabak_ci_lower = NA_real_, pabak_ci_upper = NA_real_,
    prevalence_index_ci = c(NA_real_, NA_real_),
    bias_index_ci = c(NA_real_, NA_real_)
  )
  if (ag_pkg_available("epiR")) {
    e <- tryCatch(epiR::epi.kappa(tab, method = "fleiss", conf.level = conf_level),
                  error = function(err) NULL)
    if (!is.null(e)) {
      out$pabak <- e$pabak$est
      out$pabak_ci_lower <- e$pabak$lower
      out$pabak_ci_upper <- e$pabak$upper
      out$prevalence_index <- e$pindex$est
      out$prevalence_index_ci <- c(e$pindex$lower, e$pindex$upper)
      out$bias_index <- e$bindex$est
      out$bias_index_ci <- c(e$bindex$lower, e$bindex$upper)
      out$mcnemar_p <- e$mcnemar$p.value
      out$engine_version <- ag_pkg_version("epiR")
    }
  }
  out
}

ag_marginals <- function(tab, levels) {
  rs <- rowSums(tab); cs <- colSums(tab); n <- sum(tab)
  data.frame(
    category = levels,
    rater_1_n = as.integer(rs), rater_1_prop = rs / n,
    rater_2_n = as.integer(cs), rater_2_prop = cs / n,
    stringsAsFactors = FALSE
  )
}

ag_kappa_route <- function(ratings, weights, levels, scale, weights_kind, conf_level,
                           ci_method, boot_reps, seed, scheme, thresholds) {
  n_raters <- ncol(ratings)
  if (n_raters != 2) ag_stop("MS_INVALID_INPUT", "the Cohen kappa route needs exactly two raters, got %d.", n_raters)
  if (scale == "nominal" && !identical(weights_kind, "none")) {
    ag_stop("MS_WEIGHTS_ON_NOMINAL",
            paste0("AG-04: weighted kappa was requested for a nominal scale. Weights encode a distance between ",
                   "categories, which nominal categories do not have. Required action: declare --scale ordinal with ",
                   "an explicit --levels order, or use --weights none."))
  }
  tab <- ag_contingency(ratings, weights, levels)
  n <- sum(tab)
  if (n < 1) ag_stop("MS_EMPTY_DATA", "no rateable pairs remain.")
  eff_cat <- sum(rowSums(tab) > 0 | colSums(tab) > 0)
  if (eff_cat < 2) {
    ag_stop("MS_NONESTIMABLE",
            paste0("AG-05: only one category is effectively in use, so the chance-agreement denominator degenerates ",
                   "and no chance-corrected coefficient is estimable. The statistic is withheld rather than reported ",
                   "as a number."))
  }
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / n^2
  if (abs(1 - pe) < 1e-12) {
    ag_stop("MS_NONESTIMABLE",
            "AG-05: expected agreement is 1, so the chance-corrected denominator (1 - Pe) is zero and kappa is not estimable.")
  }

  ag_require_pkg("vcd", "primary two-rater kappa coefficient and approximate large-sample SE", "categorical agreement")
  vcd_ver <- ag_pkg_version("vcd")

  wanted <- switch(weights_kind,
                   "none" = "none",
                   "linear" = c("none", "linear"),
                   "quadratic" = c("none", "quadratic"),
                   "both" = c("none", "linear", "quadratic"))
  pairs <- ag_expand_pairs(ratings, weights)
  rows <- list()
  for (w in wanted) {
    est <- ag_vcd_kappa(tab, w, conf_level)
    ci_lo <- est$ci_lower; ci_hi <- est$ci_upper
    ci_meth <- "analytic (normal approximation on the vcd large-sample SE)"
    boot_meta <- list(reps = NA_integer_, success = NA_integer_, fail = NA_integer_, seed = NA_integer_)
    if (identical(ci_method, "bootstrap")) {
      bs <- ag_bootstrap_kappa(pairs, levels, w, conf_level, boot_reps, seed)
      ci_lo <- bs$ci_lower; ci_hi <- bs$ci_upper
      # MUST-07 asks for the bootstrap metadata on EVERY interval row, not only
      # the Fleiss one: a percentile interval whose replicate count and seed are
      # not on the row is not reproducible from the row (gate 2026-08-23,
      # Minor 3).
      ci_meth <- sprintf("subject bootstrap (percentile), %d of %d replicates succeeded (seed %d)",
                         bs$n_success, boot_reps, seed)
      boot_meta <- list(reps = boot_reps, success = bs$n_success, fail = bs$n_fail, seed = seed)
    }
    # Primary/sensitivity ruling (P3-agreement.md 1.1): unweighted is primary
    # for nominal data; linear weighted is primary for ordinal data and
    # quadratic is a required sensitivity companion because it can be
    # materially larger; unweighted is retained as secondary for ordinal data.
    status <- if (scale == "nominal") {
      if (w == "none") "primary" else "sensitivity"
    } else {
      if (w == "linear") "primary" else "sensitivity"
    }
    rows[[length(rows) + 1L]] <- list(
      coefficient = if (w == "none") "Cohen's unweighted kappa" else sprintf("Cohen's %s weighted kappa", w),
      weights = w,
      estimate = est$estimate, se = est$se, ci_lower = ci_lo, ci_upper = ci_hi,
      p_value = est$p_value,
      # Defect E11 (audit 2026-10): this P value is a Wald z test that divides
      # kappa by vcd's NON-NULL asymptotic SE, not the null-variance test of
      # kappa = 0. The number is unchanged; its construction is now labelled.
      p_value_method = "Wald z test of kappa = 0 using the non-null asymptotic SE from vcd::Kappa (not the null-variance test)",
      ci_method = ci_meth, ci_level = conf_level,
      engine = "vcd::Kappa", engine_version = vcd_ver,
      bootstrap_reps = boot_meta$reps, bootstrap_success = boot_meta$success,
      bootstrap_failures = boot_meta$fail, bootstrap_seed = boot_meta$seed,
      interpretation_scheme = scheme,
      interpretation = ag_interpret(est$estimate, scheme),
      status = status
    )
  }

  binary <- NULL
  if (length(levels) == 2) {
    binary <- ag_binary_companions(tab, conf_level)
    binary$engine_version <- ag_pkg_version("epiR")
  }

  primary_k <- rows[[which(vapply(rows, function(r) r$status == "primary", logical(1)))[1]]]$estimate
  paradox <- list(triggered = FALSE, reasons = character(0))
  if (!is.null(binary)) {
    if (po >= thresholds$paradox_agreement && !is.na(primary_k) && primary_k < thresholds$paradox_kappa) {
      paradox$reasons <- c(paradox$reasons,
                           sprintf("observed agreement %s%% at or above %s%% while kappa %s is below %s",
                                   ag_fmt_pct(po), ag_fmt_pct(thresholds$paradox_agreement),
                                   ag_fmt(primary_k), ag_fmt(thresholds$paradox_kappa)))
    }
    if (abs(binary$prevalence_index) >= thresholds$paradox_prevalence_index) {
      paradox$reasons <- c(paradox$reasons,
                           sprintf("absolute prevalence index %s at or above %s",
                                   ag_fmt(abs(binary$prevalence_index)), ag_fmt(thresholds$paradox_prevalence_index)))
    }
    if (abs(binary$bias_index) >= thresholds$paradox_bias_index) {
      paradox$reasons <- c(paradox$reasons,
                           sprintf("absolute bias index %s at or above %s",
                                   ag_fmt(abs(binary$bias_index)), ag_fmt(thresholds$paradox_bias_index)))
    }
    paradox$triggered <- length(paradox$reasons) > 0
  }

  expected <- outer(rowSums(tab), colSums(tab)) / n
  list(
    n = n, n_agree = sum(diag(tab)),
    observed_agreement = po, expected_agreement = pe,
    contingency = tab, expected_counts = expected,
    diagonal_total = sum(diag(tab)), offdiagonal_total = n - sum(diag(tab)),
    levels = levels, scale = scale,
    coefficients = rows, binary = binary,
    marginals = ag_marginals(tab, levels),
    paradox = paradox,
    min_expected = min(expected)
  )
}

ag_fleiss_route <- function(ratings, levels, conf_level, boot_reps, seed, scheme) {
  n_raters <- ncol(ratings)
  if (n_raters < 3) {
    ag_stop("MS_FLEISS_DESIGN",
            paste0("AG-09: Fleiss' kappa needs at least three raters, got %d. Fleiss and Cohen use different ",
                   "chance models, so Fleiss is not a multi-rater drop-in for Cohen. Required action: use ",
                   "--analysis kappa with two raters, or supply a rectangular matrix with three or more raters."),
            n_raters)
  }
  if (anyNA(ratings) || any(!nzchar(ratings))) {
    ag_stop("MS_FLEISS_DESIGN",
            "AG-09: Fleiss' kappa needs a fixed rating count per subject; %d rating cell(s) are missing and v1 refuses silent listwise deletion.",
            sum(is.na(ratings) | !nzchar(ratings)))
  }
  ag_require_pkg("irr", "Fleiss' kappa for m raters", "Fleiss multi-rater")
  df <- as.data.frame(ratings, stringsAsFactors = FALSE)
  fit <- irr::kappam.fleiss(df)
  detail <- tryCatch(irr::kappam.fleiss(df, detail = TRUE)$detail, error = function(e) NULL)

  set.seed(seed)
  n <- nrow(df)
  boot <- rep(NA_real_, boot_reps)
  for (i in seq_len(boot_reps)) {
    idx <- sample.int(n, n, replace = TRUE)
    boot[i] <- tryCatch(irr::kappam.fleiss(df[idx, , drop = FALSE])$value,
                        error = function(e) NA_real_, warning = function(w) NA_real_)
  }
  ok <- boot[is.finite(boot)]
  alpha <- 1 - conf_level
  cat_rows <- NULL
  if (!is.null(detail)) {
    cat_rows <- data.frame(category = rownames(detail),
                           kappa = as.numeric(detail[, "Kappa"]),
                           z = as.numeric(detail[, "z"]),
                           p_value = as.numeric(detail[, "p.value"]),
                           stringsAsFactors = FALSE)
  }
  dist <- table(factor(as.vector(as.matrix(df)), levels = levels))
  list(
    n_subjects = fit$subjects, n_raters = fit$raters, levels = levels,
    estimate = fit$value, z = fit$statistic, p_value = fit$p.value,
    ci_lower = if (length(ok) > 1) unname(stats::quantile(ok, alpha / 2)) else NA_real_,
    ci_upper = if (length(ok) > 1) unname(stats::quantile(ok, 1 - alpha / 2)) else NA_real_,
    ci_method = "subject bootstrap (percentile)", ci_level = conf_level,
    bootstrap_reps = boot_reps, bootstrap_success = length(ok),
    bootstrap_failures = boot_reps - length(ok), bootstrap_seed = seed,
    engine = "irr::kappam.fleiss", engine_version = ag_pkg_version("irr"),
    category_results = cat_rows,
    category_distribution = data.frame(category = names(dist), n = as.integer(dist), stringsAsFactors = FALSE),
    interpretation_scheme = scheme,
    interpretation = ag_interpret(fit$value, scheme)
  )
}

# --------------------------------------------------------------- ICC route ---

# Design gate (MUST-09 / AG-10). The permitted forms are exactly the four rows
# of P3-agreement.md table 1.3; anything else is MS_ICC_DESIGN_AMBIGUOUS. The
# design is never inferred from column names or from the observed values.
ag_icc_design <- function(icc_model, definition, unit, rater_population, same_raters,
                          fixed_agreement_rationale = NULL) {
  miss <- character(0)
  if (is.null(unit)) miss <- c(miss, "--icc-unit")
  if (is.null(definition)) miss <- c(miss, "--icc-definition")
  if (is.null(rater_population)) miss <- c(miss, "--rater-population")
  if (is.null(same_raters)) miss <- c(miss, "--same-raters")
  if (length(miss)) {
    ag_stop("MS_ICC_DESIGN_AMBIGUOUS",
            paste0("AG-10: an ICC is uninterpretable without model, definition, and unit, and this run is missing %s. ",
                   "Required action: declare the sampling design before computation -- the ICC form is chosen from the ",
                   "design and purpose, never from the observed values."),
            paste(miss, collapse = ", "))
  }
  model <- icc_model %||% "auto"
  if (identical(model, "auto")) model <- if (isTRUE(same_raters)) "twoway" else "oneway"
  if (!model %in% c("oneway", "twoway")) {
    ag_stop("MS_INVALID_PARAMETER", "--icc-model must be auto, oneway, or twoway; got '%s'.", model)
  }
  if (identical(model, "twoway") && !isTRUE(same_raters)) {
    ag_stop("MS_ICC_DESIGN_AMBIGUOUS",
            paste0("AG-10: --icc-model twoway states that every subject was rated by the same raters, but ",
                   "--same-raters is false. Required action: resolve the contradiction before computation."))
  }
  if (identical(model, "oneway") && isTRUE(same_raters)) {
    ag_stop("MS_ICC_DESIGN_AMBIGUOUS",
            paste0("AG-10: --icc-model oneway states that each subject was rated by a different set of raters, but ",
                   "--same-raters is true. Required action: resolve the contradiction before computation."))
  }
  if (identical(model, "oneway") && !identical(definition, "agreement")) {
    ag_stop("MS_ICC_DESIGN_AMBIGUOUS",
            paste0("AG-10: a one-way random-effects design has no rater main effect to remove, so a consistency ",
                   "definition does not map to a permitted ICC form. Required action: use --icc-definition agreement, ",
                   "or change the design declaration."))
  }
  form <- NULL; model_desc <- NULL; def_desc <- NULL
  if (identical(model, "oneway")) {
    form <- "one-way"
    model_desc <- "one-way random-effects"
    def_desc <- "absolute agreement"
  } else if (identical(rater_population, "random") && identical(definition, "agreement")) {
    form <- "two-way-random"
    model_desc <- "two-way random-effects"
    def_desc <- "absolute agreement"
  } else if (identical(rater_population, "fixed") && identical(definition, "consistency")) {
    form <- "two-way-mixed"
    model_desc <- "two-way mixed-effects"
    def_desc <- "consistency"
  } else if (identical(rater_population, "fixed") && identical(definition, "agreement")) {
    if (is.null(fixed_agreement_rationale) || !nzchar(fixed_agreement_rationale)) {
      ag_stop("MS_ICC_DESIGN_AMBIGUOUS",
              paste0("AG-10: same fixed raters combined with an absolute-agreement definition is the one combination ",
                     "this module refuses as a shortcut, because a fixed rater set cannot support an absolute-agreement ",
                     "claim about raters outside the study. Required action: either change --rater-population to random ",
                     "(mapping to a two-way random-effects absolute-agreement form) or supply ",
                     "--icc-fixed-agreement-rationale explaining why the fixed set is the target population."))
    }
    form <- "two-way-mixed-agreement"
    model_desc <- "two-way mixed-effects"
    def_desc <- "absolute agreement"
  } else {
    ag_stop("MS_ICC_DESIGN_AMBIGUOUS",
            paste0("AG-10: rater population '%s' combined with definition '%s' does not map to one of the permitted ",
                   "ICC forms. Required action: declare one of -- different raters per subject (one-way); same raters ",
                   "drawn from a random rater population with an absolute-agreement definition; or same fixed raters ",
                   "with a consistency definition."),
            rater_population, definition)
  }
  # Shrout-Fleiss notation is stored alongside the semantic wording (MUST-09).
  sf_first <- switch(form, "one-way" = "1", "two-way-random" = "2", "two-way-mixed" = "3", "two-way-mixed-agreement" = "2")
  list(
    form = form,
    irr_model = model,
    irr_type = if (identical(model, "oneway")) "agreement" else definition,
    irr_unit = unit,
    definition = definition,
    definition_description = def_desc,
    model_description = model_desc,
    unit = unit,
    unit_description = if (identical(unit, "single")) "a single rater as the unit of measurement" else "the mean of the raters as the unit of measurement",
    rater_population = rater_population,
    same_raters = isTRUE(same_raters),
    shrout_fleiss_index = sf_first,
    fixed_agreement_rationale = fixed_agreement_rationale %||% NA_character_
  )
}

ag_icc_notation <- function(design, k) {
  unit_part <- if (identical(design$unit, "single")) "1" else "k"
  sprintf("ICC(%s,%s)", design$shrout_fleiss_index, unit_part)
}

ag_icc_route <- function(mat, design, conf_level) {
  if (nrow(mat) < 2 || ncol(mat) < 2) {
    ag_stop("MS_ICC_NONESTIMABLE",
            "AG-11: an ICC needs at least two subjects and two raters, got %d subject(s) and %d rater(s).",
            nrow(mat), ncol(mat))
  }
  if (anyNA(mat)) {
    ag_stop("MS_ICC_NONESTIMABLE",
            paste0("AG-11: the subject-by-rater matrix has %d missing value(s). v1 withholds the ICC rather than ",
                   "silently deleting subjects. Required action: supply a complete balanced matrix, or handle the ",
                   "missing ratings explicitly before this step."),
            sum(is.na(mat)))
  }
  if (any(!is.finite(mat))) {
    ag_stop("MS_INVALID_INPUT", "AG-01: the rating matrix contains non-finite values.")
  }
  if (stats::var(as.vector(mat)) == 0) {
    ag_stop("MS_NONESTIMABLE", "AG-05: all ratings are identical, so between-subject variance is zero and no ICC is estimable.")
  }
  notation <- ag_icc_notation(design, ncol(mat))
  fallback <- FALSE
  fallback_singular <- NA
  fallback_messages <- NA_character_
  engine <- NULL; est <- NA_real_; lo <- NA_real_; hi <- NA_real_; pval <- NA_real_; fstat <- NA_real_

  if (ag_pkg_available("irr")) {
    fit <- irr::icc(as.data.frame(mat), model = design$irr_model, type = design$irr_type,
                    unit = design$irr_unit, conf.level = conf_level)
    engine <- "irr::icc"; est <- fit$value; lo <- fit$lbound; hi <- fit$ubound
    pval <- fit$p.value; fstat <- fit$Fvalue
    engine_native_name <- fit$icc.name
    engine_version <- ag_pkg_version("irr")
  } else if (ag_pkg_available("psych")) {
    # Documented constrained fallback (P3-agreement.md 1.3 / AG-17): only an
    # exactly mapped, complete, balanced matrix may fall back to psych.
    fallback <- TRUE
    # psych::ICC is a DIFFERENT ESTIMATOR, not a different spelling of the same
    # one: it fits the variance components by a mixed model, so on a matrix
    # where the rater variance sits at the boundary it can return a different
    # point estimate and interval from irr::icc for the same declared estimand.
    # Its own diagnostics (the lme4 "boundary (singular) fit" message) are the
    # only signal the reader would otherwise never see, so they are captured
    # here rather than discarded (gate 2026-08-23, Minor 7).
    fb_msgs <- character(0)
    collect <- function(cnd) { fb_msgs <<- c(fb_msgs, conditionMessage(cnd)); invokeRestart(
      if (inherits(cnd, "warning")) "muffleWarning" else "muffleMessage") }
    fit <- withCallingHandlers(psych::ICC(as.data.frame(mat), alpha = 1 - conf_level),
                               message = collect, warning = collect)
    fallback_singular <- any(grepl("singular|boundary", fb_msgs, ignore.case = TRUE))
    fallback_messages <- ag_ascii_message(paste(unique(trimws(fb_msgs)), collapse = "; "))
    row <- paste0("ICC", design$shrout_fleiss_index, if (identical(design$unit, "average")) "k" else "")
    r <- fit$results[fit$results$type == row, , drop = FALSE]
    if (!nrow(r)) {
      ag_stop("MS_ICC_NONESTIMABLE", "AG-11: psych::ICC did not return the required %s form.", notation)
    }
    engine <- "psych::ICC"; est <- r$ICC[1]; lo <- r$`lower bound`[1]; hi <- r$`upper bound`[1]
    pval <- r$p[1]; fstat <- r$F[1]
    engine_native_name <- row
    engine_version <- ag_pkg_version("psych")
  } else {
    ag_stop("MS_PACKAGE_MISSING",
            paste0("the ICC route requires 'irr' (primary) and can fall back to 'psych' for an exactly mapped complete ",
                   "balanced matrix; neither is installed in this R library. This module never installs packages. ",
                   "Required action: install 'irr' and rerun."))
  }
  if (!is.finite(est)) {
    ag_stop("MS_ICC_NONESTIMABLE", "AG-11: the package reported a non-estimable %s for this matrix.", notation)
  }
  list(
    notation = notation, design = design,
    n_subjects = nrow(mat), n_raters = ncol(mat),
    estimate = est, ci_lower = lo, ci_upper = hi, ci_level = conf_level,
    p_value = pval, f_statistic = fstat,
    engine = engine, engine_version = engine_version,
    engine_native_name = engine_native_name,
    fallback_used = fallback,
    fallback_singular_fit = fallback_singular,
    fallback_engine_messages = fallback_messages,
    ci_method = sprintf("%s exact F-distribution interval", engine)
  )
}

# Koo and Li descriptive bands. When the CI spans bands the range is described
# rather than a single label assigned (P3-agreement.md 1.3).
ag_icc_band <- function(x) {
  if (is.na(x)) return(NA_character_)
  if (x < 0.50) return("poor")
  if (x < 0.75) return("moderate")
  if (x <= 0.90) return("good")
  "excellent"
}

ag_icc_band_phrase <- function(est, lo, hi) {
  b_est <- ag_icc_band(est)
  b_lo <- ag_icc_band(lo); b_hi <- ag_icc_band(hi)
  if (is.na(b_lo) || is.na(b_hi) || identical(b_lo, b_hi)) {
    return(sprintf("in the %s band", b_est))
  }
  sprintf("in the %s band, with a confidence interval that spans the %s and %s bands", b_est, b_lo, b_hi)
}

# ----------------------------------------------------- Bland-Altman route ----

ag_bland_altman <- function(a, b, ids, direction, conf_level, clinical_lower, clinical_upper) {
  if (length(a) != length(b)) ag_stop("MS_INVALID_INPUT", "the two method columns have different lengths.")
  if (anyNA(a) || anyNA(b)) {
    ag_stop("MS_INVALID_INPUT",
            "AG-01: %d measurement value(s) are missing. v1 uses --missing fail only; complete the pairs before this step.",
            sum(is.na(a)) + sum(is.na(b)))
  }
  if (any(!is.finite(a)) || any(!is.finite(b))) ag_stop("MS_INVALID_INPUT", "AG-01: non-finite measurement values are not allowed.")
  n <- length(a)
  if (n < 3) ag_stop("MS_NONESTIMABLE", "AG-05: at least three pairs are needed for limits of agreement, got %d.", n)
  diff <- if (identical(direction, "b-minus-a")) b - a else a - b
  mean_pair <- (a + b) / 2
  bias <- mean(diff)
  sd_diff <- stats::sd(diff)
  if (!is.finite(sd_diff) || sd_diff == 0) {
    ag_stop("MS_NONESTIMABLE",
            "AG-05: the differences have zero variance, so limits of agreement and their uncertainty are not estimable.")
  }
  z <- 1.96  # Bland and Altman 1986/1999 use 1.96 for the 95% limits.
  tcrit <- stats::qt(1 - (1 - conf_level) / 2, df = n - 1)
  se_bias <- sd_diff / sqrt(n)
  se_loa <- sd_diff * sqrt(1 / n + z^2 / (2 * (n - 1)))
  loa_lower <- bias - z * sd_diff
  loa_upper <- bias + z * sd_diff

  # AG-13 exploratory diagnostics -- they flag, they never define agreement and
  # never trigger an automatic transformation or proportional-bias adjustment.
  sp <- suppressWarnings(stats::cor.test(mean_pair, abs(diff), method = "spearman", exact = FALSE))
  trend <- suppressWarnings(stats::cor.test(mean_pair, diff, method = "spearman", exact = FALSE))
  resid_sd <- stats::sd(diff)
  studentized <- if (n > 2) {
    vapply(seq_len(n), function(i) {
      m <- mean(diff[-i]); s <- stats::sd(diff[-i])
      if (!is.finite(s) || s == 0) NA_real_ else (diff[i] - m) / s
    }, numeric(1))
  } else rep(NA_real_, n)
  shapiro_p <- if (n >= 3 && n <= 5000) tryCatch(stats::shapiro.test(diff)$p.value, error = function(e) NA_real_) else NA_real_

  compatible <- NA
  if (!is.null(clinical_lower) && !is.null(clinical_upper)) {
    compatible <- (loa_lower - tcrit * se_loa) >= clinical_lower && (loa_upper + tcrit * se_loa) <= clinical_upper
  }

  list(
    n = n, direction = direction,
    pairs = data.frame(subject_id = if (is.null(ids)) seq_len(n) else ids,
                       method_a = a, method_b = b, pair_mean = mean_pair, difference = diff,
                       studentized_difference = studentized, stringsAsFactors = FALSE),
    bias = bias, bias_ci_lower = bias - tcrit * se_bias, bias_ci_upper = bias + tcrit * se_bias,
    sd_difference = sd_diff, se_bias = se_bias, se_loa = se_loa,
    loa_lower = loa_lower, loa_lower_ci_lower = loa_lower - tcrit * se_loa, loa_lower_ci_upper = loa_lower + tcrit * se_loa,
    loa_upper = loa_upper, loa_upper_ci_lower = loa_upper - tcrit * se_loa, loa_upper_ci_upper = loa_upper + tcrit * se_loa,
    ci_level = conf_level, ci_method = "normal-theory (Bland and Altman 1986, 1999)",
    clinical_lower = clinical_lower %||% NA_real_, clinical_upper = clinical_upper %||% NA_real_,
    clinical_limits_supplied = !is.null(clinical_lower) && !is.null(clinical_upper),
    compatible = compatible,
    diagnostics = list(
      heteroscedastic_rho = unname(sp$estimate), heteroscedastic_p = sp$p.value,
      trend_rho = unname(trend$estimate), trend_p = trend$p.value,
      max_abs_studentized = if (all(is.na(studentized))) NA_real_ else max(abs(studentized), na.rm = TRUE),
      shapiro_p = shapiro_p, residual_sd = resid_sd
    )
  )
}

# ---------------------------------------------------------------- QBA route --

# episensr orientation ruling (MUST-12, and the "wrong parameter order" failure
# mode). episensr::misclass()/probsens() take the 2x2 table as `case`: ROWS are
# the OUTCOME (case first) and COLUMNS are the EXPOSURE (exposed first). The
# module's own canonical contingency table is oriented exposure-by-outcome, so
# it is transposed here and the reconstruction is asserted before the call.
ag_qba_matrix <- function(a_exposed_case, b_exposed_noncase, c_unexposed_case, d_unexposed_noncase,
                          case_label, noncase_label, exposed_label, unexposed_label) {
  m <- matrix(c(a_exposed_case, c_unexposed_case,
                b_exposed_noncase, d_unexposed_noncase),
              nrow = 2, byrow = TRUE,
              dimnames = list(Outcome = c(case_label, noncase_label),
                              Exposure = c(exposed_label, unexposed_label)))
  m
}

ag_qba_check_parms <- function(se_exposed, se_unexposed, sp_exposed, sp_unexposed, differential) {
  nm <- c("sensitivity among the exposed", "sensitivity among the unexposed",
          "specificity among the exposed", "specificity among the unexposed")
  v <- c(se_exposed, se_unexposed, sp_exposed, sp_unexposed)
  for (i in seq_along(v)) {
    if (is.null(v[i]) || is.na(v[i]) || !is.finite(v[i])) {
      ag_stop("MS_QBA_PARAMETER",
              "AG-14: %s is missing. A %s outcome-misclassification analysis needs all four values in the order sensitivity exposed, sensitivity unexposed, specificity exposed, specificity unexposed.",
              nm[i], if (isTRUE(differential)) "differential" else "nondifferential")
    }
    if (v[i] < 0 || v[i] > 1) {
      ag_stop("MS_QBA_PARAMETER", "AG-14: %s must lie in [0, 1], got %s.", nm[i], ag_fmt(v[i], 3))
    }
  }
  if ((se_exposed + sp_exposed) <= 1) {
    ag_stop("MS_QBA_PARAMETER",
            "AG-14: sensitivity + specificity among the exposed is %s, which is not greater than 1; the classifier would be no better than chance and the correction is not defined.",
            ag_fmt(se_exposed + sp_exposed, 3))
  }
  if ((se_unexposed + sp_unexposed) <= 1) {
    ag_stop("MS_QBA_PARAMETER",
            "AG-14: sensitivity + specificity among the unexposed is %s, which is not greater than 1; the classifier would be no better than chance and the correction is not defined.",
            ag_fmt(se_unexposed + sp_unexposed, 3))
  }
  if (!isTRUE(differential) && (abs(se_exposed - se_unexposed) > 1e-12 || abs(sp_exposed - sp_unexposed) > 1e-12)) {
    ag_stop("MS_QBA_PARAMETER",
            "AG-14: --differential false was declared but the exposed and unexposed sensitivity/specificity values differ. A nondifferential analysis repeats the same Se/Sp across strata; state the assumption rather than mixing the two.")
  }
  invisible(TRUE)
}

ag_qba_deterministic <- function(mat, se_exposed, se_unexposed, sp_exposed, sp_unexposed,
                                 conf_level, scenario_label, differential) {
  ag_require_pkg("episensr", "outcome-misclassification quantitative bias analysis", "QBA")
  # Pre-call ordering assertion (MUST-12 / the "wrong parameter order" failure
  # mode): episensr's bias_parms for type="outcome" is
  # c(seca, seexp, spca, spexp) = Se among exposed, Se among unexposed,
  # Sp among exposed, Sp among unexposed -- exactly the module's declared order.
  bias_parms <- c(se_exposed, se_unexposed, sp_exposed, sp_unexposed)
  stopifnot(length(bias_parms) == 4L, all(is.finite(bias_parms)))
  fit <- tryCatch(
    suppressMessages(episensr::misclass(mat, type = "outcome", bias_parms = bias_parms,
                                        alpha = 1 - conf_level)),
    error = function(e) e)
  if (inherits(fit, "error")) {
    # The package's own error text is machine output: it carries cli decoration
    # glyphs that are not ASCII and reads as a traceback in a table cell. It is
    # kept in the machine result as `package_message` and never interpolated
    # into a reader-facing reason (gate 2026-08-23, Major 1).
    return(list(scenario = scenario_label, status = "withheld",
                reason = "the corrected 2x2 table contains a non-positive cell under this scenario; no continuity correction is applied and the scenario is withheld",
                package_message = ag_ascii_message(conditionMessage(fit)),
                se_exposed = se_exposed, se_unexposed = se_unexposed,
                sp_exposed = sp_exposed, sp_unexposed = sp_unexposed,
                differential = differential,
                observed_rr = NA_real_, observed_or = NA_real_,
                adjusted_rr = NA_real_, adjusted_or = NA_real_,
                corrected_cells = rep(NA_real_, 4)))
  }
  cells <- as.numeric(fit$corr_data)
  if (any(!is.finite(cells)) || any(cells <= 0)) {
    return(list(scenario = scenario_label, status = "withheld",
                reason = "the corrected 2x2 table contains a non-positive or non-finite cell; no continuity correction is applied and the scenario is withheld",
                package_message = NA_character_,
                se_exposed = se_exposed, se_unexposed = se_unexposed,
                sp_exposed = sp_exposed, sp_unexposed = sp_unexposed,
                differential = differential,
                observed_rr = NA_real_, observed_or = NA_real_,
                adjusted_rr = NA_real_, adjusted_or = NA_real_,
                corrected_cells = cells))
  }
  obs <- fit$obs_measures
  adj <- fit$adj_measures
  arr <- if (!is.null(dim(fit$corr_data))) fit$corr_data else matrix(cells, 2, 2)
  list(
    scenario = scenario_label, status = "ok", reason = NA_character_,
    package_message = NA_character_,
    se_exposed = se_exposed, se_unexposed = se_unexposed,
    sp_exposed = sp_exposed, sp_unexposed = sp_unexposed,
    differential = differential,
    observed_rr = unname(obs[1, 1]), observed_rr_ci = unname(c(obs[1, 2], obs[1, 3])),
    observed_or = unname(obs[2, 1]), observed_or_ci = unname(c(obs[2, 2], obs[2, 3])),
    adjusted_rr = unname(adj[1, 1]), adjusted_or = unname(adj[2, 1]),
    corrected_cells = as.numeric(arr),
    corrected_table = arr,
    engine = "episensr::misclass", engine_version = ag_pkg_version("episensr")
  )
}

QBA_INDEPENDENT_CORR <- 1e-9

ag_qba_probabilistic <- function(mat, seca_parms, spca_parms, seexp_parms, spexp_parms,
                                 differential, reps, seed, conf_level,
                                 corr_se = 0, corr_sp = 0) {
  ag_require_pkg("episensr", "probabilistic outcome-misclassification bias analysis", "QBA")
  set.seed(seed)
  args <- list(mat, type = "outcome", reps = reps,
               seca = list("beta", seca_parms), spca = list("beta", spca_parms),
               alpha = 1 - conf_level)
  if (isTRUE(differential)) {
    # Differential analysis needs four named inputs; nondifferential leaves
    # seexp/spexp NULL so episensr repeats the same draw across strata rather
    # than drawing a second, independent value (which would not be
    # nondifferential).
    args$seexp <- list("beta", seexp_parms)
    args$spexp <- list("beta", spexp_parms)
    # Defect E2a (audit 2026-10): episensr 2.1.0 refuses seexp/spexp without
    # corr_se and corr_sp, so every differential probabilistic run crashed with
    # an untyped error. The correlations between the exposed and unexposed
    # draws are now passed explicitly. episensr requires them strictly inside
    # (0, 1); the declared value 0 (independent draws between exposure strata,
    # the CLI default) is passed as QBA_INDEPENDENT_CORR, which is numerically
    # indistinguishable from independence in its NORTA construction.
    args$corr_se <- if (corr_se == 0) QBA_INDEPENDENT_CORR else corr_se
    args$corr_sp <- if (corr_sp == 0) QBA_INDEPENDENT_CORR else corr_sp
  }
  fit <- tryCatch(suppressMessages(do.call(episensr::probsens, args)), error = function(e) e)
  if (inherits(fit, "error")) {
    ag_stop("MS_QBA_PARAMETER",
            "AG-14: the probabilistic bias analysis engine (episensr::probsens) rejected the inputs: %s",
            ag_ascii_message(conditionMessage(fit)))
  }
  sim <- fit$sim_df
  n_draw <- nrow(sim)
  valid <- is.finite(sim$corr_RR) & is.finite(sim$corr_OR) & sim$corr_RR > 0 & sim$corr_OR > 0 &
    is.finite(sim$A1) & is.finite(sim$B1) & is.finite(sim$C1) & is.finite(sim$D1) &
    sim$A1 > 0 & sim$B1 > 0 & sim$C1 > 0 & sim$D1 > 0
  n_valid <- sum(valid)
  # episensr already drops draws whose corrected table would contain a
  # non-positive cell, so the returned data frame can be shorter than `reps`.
  # Both losses are counted against the REQUESTED number of draws; otherwise a
  # run that silently lost 2% of its simulations would report zero discards.
  n_discard <- reps - n_valid
  adj <- fit$adj_measures
  obs <- fit$obs_measures
  q <- function(x, p) if (sum(is.finite(x)) > 1) unname(stats::quantile(x[is.finite(x)], p)) else NA_real_
  alpha <- 1 - conf_level
  list(
    reps_requested = reps, reps_returned = n_draw,
    valid_draws = n_valid, discarded_draws = n_discard,
    discarded_fraction = if (reps > 0) n_discard / reps else NA_real_,
    seed = seed, differential = differential,
    seca_parms = seca_parms, spca_parms = spca_parms,
    seexp_parms = if (isTRUE(differential)) seexp_parms else seca_parms,
    spexp_parms = if (isTRUE(differential)) spexp_parms else spca_parms,
    prior = "independent Beta priors (uniform prior on the validation counts)",
    dependence = if (isTRUE(differential)) {
      if (corr_se == 0 && corr_sp == 0) {
        "independent Se/Sp draws between exposure strata (declared correlation 0; passed to episensr as 1e-9 because it requires a value strictly between 0 and 1); sensitivity and specificity drawn independently of each other"
      } else {
        sprintf("Se draws correlated %s and Sp draws correlated %s between exposure strata (episensr NORTA construction); sensitivity and specificity drawn independently of each other",
                format(corr_se), format(corr_sp))
      }
    } else "one common draw per simulation for both exposure strata (nondifferential); sensitivity and specificity drawn independently",
    corr_se = if (isTRUE(differential)) corr_se else NA_real_,
    corr_sp = if (isTRUE(differential)) corr_sp else NA_real_,
    observed_rr = unname(obs[1, 1]), observed_or = unname(obs[2, 1]),
    systematic_rr = unname(adj[1, 1]), systematic_rr_ci = unname(c(adj[1, 2], adj[1, 3])),
    total_rr = unname(adj[2, 1]), total_rr_ci = unname(c(adj[2, 2], adj[2, 3])),
    systematic_or = unname(adj[3, 1]), systematic_or_ci = unname(c(adj[3, 2], adj[3, 3])),
    total_or = unname(adj[4, 1]), total_or_ci = unname(c(adj[4, 2], adj[4, 3])),
    valid_rr_median = q(sim$corr_RR[valid], 0.5),
    valid_rr_ci = c(q(sim$corr_RR[valid], alpha / 2), q(sim$corr_RR[valid], 1 - alpha / 2)),
    valid_or_median = q(sim$corr_OR[valid], 0.5),
    valid_or_ci = c(q(sim$corr_OR[valid], alpha / 2), q(sim$corr_OR[valid], 1 - alpha / 2)),
    se_draw_summary = c(median = q(sim$seca, 0.5), lower = q(sim$seca, alpha / 2), upper = q(sim$seca, 1 - alpha / 2)),
    sp_draw_summary = c(median = q(sim$spca, 0.5), lower = q(sim$spca, alpha / 2), upper = q(sim$spca, 1 - alpha / 2)),
    interval_label = sprintf("%s%% simulation interval", ag_fmt_pct(conf_level, 0)),
    engine = "episensr::probsens", engine_version = ag_pkg_version("episensr")
  )
}

ag_qba_validation_parms <- function(path, case_lv, noncase_lv) {
  # Default independent Beta(TP+1, FN+1) sensitivity and Beta(TN+1, FP+1)
  # specificity distributions (uniform prior) -- P3-agreement.md 1.5.
  # Defect E1 (audit 2026-10): the case level used to be guessed ("Case" if
  # present, else the alphabetically first level), which silently swapped Se
  # and Sp whenever the CLI --case-level was anything else (e.g. "Yes" sorts
  # after "No"). The case/non-case levels now come from the CLI and the
  # validation file must use exactly those levels.
  if (is.null(case_lv) || is.null(noncase_lv) || is.na(case_lv) || is.na(noncase_lv)) {
    ag_stop("MS_MISSING_PARAMETER", "AG-14: the validation counts need the declared --case-level and --noncase-level.")
  }
  df <- ag_read_csv(path)
  need <- c("reference_outcome", "observed_outcome", "n")
  ag_need_cols(df, need, "the validation-count column(s)")
  strat_col <- if ("exposure_stratum" %in% names(df)) "exposure_stratum" else NULL
  n <- df$n
  if (!is.numeric(n)) n <- suppressWarnings(as.numeric(n))
  if (any(is.na(n)) || any(n < 0) || any(abs(n - round(n)) > 1e-9)) {
    ag_stop("MS_INVALID_INPUT", "AG-01: validation counts must be non-negative integers.")
  }
  ref <- trimws(as.character(df$reference_outcome))
  obs <- trimws(as.character(df$observed_outcome))
  strata <- if (is.null(strat_col)) rep("All", nrow(df)) else trimws(as.character(df[[strat_col]]))
  out <- list()
  for (s in unique(strata)) {
    k <- strata == s
    pick <- function(r, o) sum(n[k & ref == r & obs == o])
    ref_lv <- unique(ref[k]); obs_lv <- unique(obs[k])
    if (length(ref_lv) != 2 || length(obs_lv) != 2) {
      ag_stop("MS_INVALID_INPUT",
              "AG-14: validation stratum '%s' must contain exactly two reference and two observed outcome levels.", s)
    }
    if (!setequal(ref_lv, c(case_lv, noncase_lv)) || !setequal(obs_lv, c(case_lv, noncase_lv))) {
      ag_stop("MS_LEVEL_MISMATCH",
              "AG-14: validation stratum '%s' uses reference levels %s and observed levels %s, but the declared outcome levels are '%s' (case) and '%s' (non-case); Se and Sp cannot be oriented safely.",
              s, paste(sprintf("'%s'", ref_lv), collapse = "/"), paste(sprintf("'%s'", obs_lv), collapse = "/"),
              case_lv, noncase_lv)
    }
    tp <- pick(case_lv, case_lv); fn <- pick(case_lv, noncase_lv)
    tn <- pick(noncase_lv, noncase_lv); fp <- pick(noncase_lv, case_lv)
    out[[s]] <- list(stratum = s, tp = tp, fn = fn, tn = tn, fp = fp,
                     se_parms = c(tp + 1, fn + 1), sp_parms = c(tn + 1, fp + 1),
                     se_point = if ((tp + fn) > 0) tp / (tp + fn) else NA_real_,
                     sp_point = if ((tn + fp) > 0) tn / (tn + fp) else NA_real_,
                     case_level = case_lv, noncase_level = noncase_lv)
  }
  attr(out, "stratified") <- !is.null(strat_col)
  out
}

# Defect E2b (audit 2026-10): the exposed/unexposed validation strata used to
# be bound by FILE ORDER (validation[[1]] = exposed). They are now selected by
# matching exposure_stratum against the declared --exposed-level and
# --unexposed-level, and a mismatch is refused. Returns list(exposed, unexposed);
# for a nondifferential analysis both elements are the single pooled stratum.
ag_qba_select_strata <- function(validation, differential, exposed_lv, unexposed_lv) {
  nm <- names(validation)
  if (isTRUE(differential)) {
    if (!all(c(exposed_lv, unexposed_lv) %in% nm) || length(nm) != 2L) {
      ag_stop("MS_LEVEL_MISMATCH",
              "AG-14: a differential bias analysis needs exactly two validation strata whose exposure_stratum values equal the declared exposure levels '%s' and '%s'; the validation file has %s.",
              exposed_lv, unexposed_lv, paste(sprintf("'%s'", nm), collapse = ", "))
    }
    return(list(exposed = validation[[exposed_lv]], unexposed = validation[[unexposed_lv]]))
  }
  if (length(nm) != 1L) {
    ag_stop("MS_QBA_PARAMETER",
            "AG-14: a nondifferential bias analysis uses one common sensitivity and specificity, but the validation file has %d strata (%s); supply one pooled stratum or declare --differential true.",
            length(nm), paste(sprintf("'%s'", nm), collapse = ", "))
  }
  list(exposed = validation[[1]], unexposed = validation[[1]])
}
