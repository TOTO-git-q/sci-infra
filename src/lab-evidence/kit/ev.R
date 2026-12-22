# ev.R — the R twin of ev.py: results go from the script to lab-evidence without anyone retyping a number.
#
#   source("ev.R")
#   ev_uses("data/cohort.rds")
#   ev_put("or_main", 1.2893, ci = c(1.1502, 1.4453), p = 1.3e-5, n = 5198, label = "odds ratio per hour less sleep")
#   ev_tidy("m2", broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE))   # one value per term: m2.<term>
#   ev_table("table1", tab1_df, label = "baseline characteristics")
#   ev_fig("fig2", "out/fig2.png")
#   ev_save()            # writes evidence.json; then in the session: record(file = "evidence.json")
#
# Needs jsonlite.  File hashes are always SHA-256: R >= 4.5 has it built in, otherwise the digest package or the
# system's own tool (sha256sum / shasum / certutil) is used.  There is no MD5 fallback: a hash that lab-evidence
# cannot compare is worse than an error.

.ev <- new.env()
.ev$values <- list()
.ev$inputs <- list()
.ev$started <- Sys.time()

.ev_sha <- function(path) {
  if (!file.exists(path)) stop("ev: file not found: ", path)
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE))
    return(unname(get("sha256sum", envir = asNamespace("tools"))(path)))
  if (requireNamespace("digest", quietly = TRUE)) return(digest::digest(file = path, algo = "sha256"))
  run <- function(cmd, args) tryCatch(suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = FALSE)), error = function(e) character())
  out <- if (.Platform$OS.type == "windows") run("certutil", c("-hashfile", shQuote(normalizePath(path)), "SHA256"))
         else c(run("sha256sum", shQuote(path)), run("shasum", c("-a", "256", shQuote(path))))
  hex <- regmatches(tolower(gsub(" ", "", out)), regexpr("[0-9a-f]{64}", tolower(gsub(" ", "", out))))
  if (length(hex) >= 1) return(hex[[1]])
  stop("ev: cannot compute SHA-256 of ", path, " - install.packages('digest'), or use R >= 4.5")
}

.ev$panel <- ""
ev_panel <- function(name = "") .ev$panel <- as.character(name)   # ev_panel("Fig2B"): what follows belongs to that panel

ev_put <- function(name, value, ci = NULL, p = NULL, n = NULL, unit = "", label = "", digits = NULL, ...) {
  stopifnot(is.numeric(value), length(value) == 1, is.finite(value))
  item <- list(name = name, value = unname(value))
  if (!is.null(ci) && all(is.finite(ci))) item$ci <- unname(as.numeric(ci[1:2]))
  if (!is.null(p) && is.finite(p)) item$p <- unname(p)
  if (!is.null(n) && is.finite(n)) item$n <- unname(n)
  if (nzchar(unit)) item$unit <- unit
  if (nzchar(label)) item$label <- label
  if (!is.null(digits)) item$digits <- as.integer(digits)
  extra <- list(...)
  for (k in names(extra)) {
    if (k %in% c("panel", "sweep", "setting") && is.character(extra[[k]])) item[[k]] <- extra[[k]]
    else if (is.numeric(extra[[k]]) && is.finite(extra[[k]])) item[[k]] <- unname(extra[[k]])
  }
  if (nzchar(.ev$panel) && is.null(item$panel)) item$panel <- .ev$panel
  .ev$values[[name]] <- item
  invisible(value)
}

# A broom-style coefficient table: columns term, estimate, conf.low, conf.high, p.value.
ev_tidy <- function(prefix, tidy_df, label = "") {
  for (i in seq_len(nrow(tidy_df))) {
    row <- tidy_df[i, ]
    ci <- if (all(c("conf.low", "conf.high") %in% names(row))) c(row$conf.low, row$conf.high) else NULL
    ev_put(paste0(prefix, ".", gsub("[^A-Za-z0-9_.]+", "_", row$term)), row$estimate, ci = ci,
           p = if ("p.value" %in% names(row)) row$p.value else NULL,
           label = if (nzchar(label)) paste(label, row$term) else "")
  }
}

ev_table <- function(name, df, label = "") {
  stopifnot(nrow(df) <= 2000)
  rows <- lapply(seq_len(nrow(df)), function(i) unname(lapply(df[i, , drop = FALSE], function(x) if (is.factor(x)) as.character(x) else x)))
  .ev$values[[name]] <- list(name = name, table = list(columns = names(df), rows = rows), label = label)
}

ev_fig <- function(name, path, label = "") {
  item <- list(name = name, file = normalizePath(path), sha = .ev_sha(path), label = label)
  if (nzchar(.ev$panel)) item$panel <- .ev$panel
  .ev$values[[name]] <- item
}

ev_text <- function(name, text, label = "") .ev$values[[name]] <- list(name = name, text = text, label = label)

ev_uses <- function(path) {
  .ev$inputs[[length(.ev$inputs) + 1]] <- list(path = normalizePath(path), sha = substr(.ev_sha(path), 1, 16),
                                               bytes = file.info(path)$size)
  invisible(path)
}

ev_save <- function(path = "evidence.json") {
  args <- commandArgs(trailingOnly = FALSE)
  script <- sub("^--file=", "", args[grepl("^--file=", args)])
  origin <- list(host = unname(Sys.info()[["nodename"]]), r = paste(R.version$major, R.version$minor, sep = "."),
                 cwd = getwd(), started = format(.ev$started, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                 seconds = round(as.numeric(difftime(Sys.time(), .ev$started, units = "secs")), 1))
  if (length(script) == 1 && file.exists(script)) {
    origin$script <- normalizePath(script)
    origin$script_sha <- substr(.ev_sha(script), 1, 12)
  }
  if (length(.ev$inputs)) origin$inputs <- .ev$inputs
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")      # written whole, then swapped in: a reader never sees half a file
  jsonlite::write_json(list(labev = 1, origin = origin, values = unname(.ev$values)), tmp,
                       auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
  if (!file.rename(tmp, path)) { file.copy(tmp, path, overwrite = TRUE); unlink(tmp) }
  message("[ev] ", length(.ev$values), " values -> ", normalizePath(path))
  invisible(path)
}
