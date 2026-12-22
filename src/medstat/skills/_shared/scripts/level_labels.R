# Shared display-only level labels; split each key/value at the first equals sign.
parse_kv_list <- function(s, pair_sep = ";", kv_sep = "=") {
  if (is.null(s) || !nzchar(s)) return(NULL)
  parts <- trimws(strsplit(s, pair_sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (!length(parts)) return(NULL)
  keys <- character(length(parts)); vals <- character(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[i]
    j <- regexpr(kv_sep, p, fixed = TRUE)
    if (j < 0) {
      stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' as key%svalue.", p, kv_sep), call. = FALSE)
    }
    keys[i] <- trimws(substr(p, 1, j - 1))
    vals[i] <- trimws(substr(p, j + 1, nchar(p)))
  }
  stats::setNames(vals, keys)
}

parse_level_labels <- function(s) {
  opt <- list(`level-labels` = s)
  level_labels <- NULL
  if (!is.null(opt[["level-labels"]])) {
    blocks <- trimws(strsplit(opt[["level-labels"]], ";", fixed = TRUE)[[1]])
    blocks <- blocks[nzchar(blocks)]
    level_labels <- list()
    for (b in blocks) {
      ci <- regexpr(":", b, fixed = TRUE)
      if (ci < 0) {
        stop(sprintf("MS_INVALID_PARAMETER: --level-labels block '%s' must be 'var:orig=Label,orig2=Label2'.", b), call. = FALSE)
      }
      vname <- trimws(substr(b, 1, ci - 1))
      rest <- substr(b, ci + 1, nchar(b))
      level_labels[[vname]] <- parse_kv_list(rest, pair_sep = ",", kv_sep = "=")
    }
  }
  level_labels
}

apply_level_labels <- function(x, variable, maps) {
  m <- maps[[variable]]
  if (is.null(m)) return(x)
  hit <- !is.na(x) & x %in% names(m)
  x[hit] <- unname(m[x[hit]])
  x
}
