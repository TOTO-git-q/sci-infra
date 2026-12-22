#!/usr/bin/env Rscript
# hce_core.R -- kernel for the medstat `hierarchical-endpoints` module.
#
# Everything that counts, estimates, or resamples lives here. Rendering lives in
# hce_report.R / hce_plot.R; the guardrail catalogue lives in hce_qc.R.
#
# The unit of analysis in this module is a PAIR, never a person-year: one
# participant in the treatment group compared with one participant in the
# control group, resolved by walking a prespecified hierarchy of components
# from the highest clinical priority downwards and stopping at the first level
# that separates them.
#
# ASCII only on purpose: R on Windows with a non-UTF8 locale mangles UTF-8
# source. Reader-facing en dashes are built from \u2013 escapes, which are
# themselves ASCII in the source file.

HE_SCHEMA_VERSION <- "1.0.0"

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# ------------------------------------------------------------- diagnostics ---

he_stop <- function(code, fmt, ...) {
  msg <- if (missing(fmt)) "" else sprintf(fmt, ...)
  stop(sprintf("%s: %s", code, msg), call. = FALSE)
}

he_pkg_available <- function(pkg) {
  shim <- Sys.getenv("MEDSTAT_HCE_SIMULATE_MISSING", unset = "")
  if (nzchar(shim) && pkg %in% trimws(strsplit(shim, ",", fixed = TRUE)[[1]])) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

he_pkg_version <- function(pkg) {
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
}

# ----------------------------------------------------------------- parsing ---

he_as_num <- function(x, what) {
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) he_stop("MS_INVALID_PARAMETER", "--%s must be a number; got '%s'.", what, x)
  v
}

he_as_int <- function(x, what) {
  v <- suppressWarnings(as.integer(x))
  if (is.na(v)) he_stop("MS_INVALID_PARAMETER", "--%s must be an integer; got '%s'.", what, x)
  v
}

he_as_bool <- function(x, what) {
  s <- tolower(trimws(as.character(x)))
  if (s %in% c("true", "t", "yes", "y", "1")) return(TRUE)
  if (s %in% c("false", "f", "no", "n", "0")) return(FALSE)
  he_stop("MS_INVALID_PARAMETER", "--%s must be true or false; got '%s'.", what, x)
}

he_split_csv <- function(x, sep = ",") {
  if (is.null(x) || !nzchar(x)) return(character(0))
  trimws(strsplit(x, sep, fixed = TRUE)[[1]])
}

#' A list of user-facing LABELS, which routinely contain commas
#' ("Alive, cured, no adverse event" is a real DOOR rank). A pipe anywhere in
#' the value switches the separator to the pipe, so a comma-bearing label can
#' be passed without escaping.
he_split_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  he_split_csv(x, if (grepl("|", x, fixed = TRUE)) "|" else ",")
}

he_safe_prefix <- function(p) {
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", p)) {
    he_stop("MS_INVALID_PARAMETER",
            "--prefix must start with a letter or digit and contain only letters, digits, '.', '_' or '-'; got '%s'.", p)
  }
  p
}

he_sha256 <- function(path) {
  if (!he_pkg_available("digest")) return(NA_character_)
  tryCatch(digest::digest(file = path, algo = "sha256"), error = function(e) NA_character_)
}

he_read_csv <- function(path) {
  if (!file.exists(path)) he_stop("MS_FILE_NOT_FOUND", "input file '%s' does not exist.", basename(path))
  d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
  if (!nrow(d)) he_stop("MS_EMPTY_DATA", "input file '%s' has no data rows.", basename(path))
  d
}

# ------------------------------------------------------------------ labels ---

he_read_labels <- function(path) {
  if (!file.exists(path)) he_stop("MS_FILE_NOT_FOUND", "--labels file '%s' does not exist.", basename(path))
  ext <- tolower(tools::file_ext(path))
  out <- list()
  if (ext %in% c("yaml", "yml")) {
    if (!he_pkg_available("yaml")) he_stop("MS_PACKAGE_MISSING", "reading a YAML label map requires the 'yaml' package.")
    y <- yaml::read_yaml(path)
    raw <- readLines(path, warn = FALSE)
    out <- lapply(y, function(v) paste(as.character(v), collapse = " "))
    # YAML 1.1 turns bare Yes:/No:/On:/Off: keys into booleans. Recover the
    # literal spelling from the file text so a Yes/No category survives.
    nm <- names(out)
    fixed <- vapply(seq_along(nm), function(i) {
      k <- nm[i]
      if (!k %in% c("TRUE", "FALSE")) return(k)
      hit <- grep("^\\s*(Yes|No|On|Off|True|False|Y|N)\\s*:", raw, value = TRUE)
      if (!length(hit)) return(k)
      sub("^\\s*([A-Za-z]+)\\s*:.*$", "\\1", hit[1])
    }, character(1))
    names(out) <- fixed
  } else if (ext == "json") {
    if (!he_pkg_available("jsonlite")) he_stop("MS_PACKAGE_MISSING", "reading a JSON label map requires 'jsonlite'.")
    y <- jsonlite::fromJSON(path, simplifyVector = TRUE)
    out <- as.list(vapply(y, function(v) paste(as.character(v), collapse = " "), character(1)))
  } else if (ext == "csv") {
    d <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (ncol(d) < 2) he_stop("MS_INVALID_PARAMETER", "a CSV label map needs two columns (key,label).")
    out <- as.list(stats::setNames(as.character(d[[2]]), as.character(d[[1]])))
  } else {
    he_stop("MS_INVALID_PARAMETER", "--labels must be .yaml, .yml, .json or .csv; got '%s'.", ext)
  }
  out <- out[!vapply(out, function(v) is.null(v) || !nzchar(v), logical(1))]
  unlist(out)
}

he_label <- function(labels, key, fallback = NULL, what = NULL) {
  if (is.null(key) || is.na(key)) return(fallback %||% "")
  k <- as.character(key)
  # he_read_labels() returns a NAMED CHARACTER VECTOR, and `[[` on a character
  # vector with an absent name is base R's "subscript out of bounds", not NULL.
  # Going through match() keeps every missing label inside this module's own
  # typed refusal instead of letting an untyped R error escape, which is how
  # the DOOR route used to fail when a rank label was left out.
  i <- match(k, names(labels))
  v <- if (is.na(i)) NULL else unname(labels[[i]])
  if (!is.null(v) && !is.na(v) && nzchar(v)) return(v)
  if (!is.null(fallback)) return(fallback)
  he_stop("MS_LABEL_MISSING",
          paste0("HE-02: no English label for %s'%s'. --labels must cover every trial arm, every ",
                 "outcome category, and every stratum level that reaches a reader."),
          if (is.null(what)) "" else paste0(what, " "), k)
}

# ---------------------------------------------------- component declaration --

HE_COMPONENT_TYPES <- c("binary", "continuous", "tte", "ordinal", "categorical")
HE_COMPONENT_FIELDS <- c("name", "type", "col", "time_col", "status_col",
                         "direction", "min_diff", "bins", "order")

.he_blank_component <- function() {
  list(name = NA_character_, type = NA_character_, col = NA_character_,
       time_col = NA_character_, status_col = NA_character_,
       direction = NA_character_, min_diff = 0, bins = NULL, order = NULL)
}

#' Parse the compact --components grammar:
#'   "name=Cardiovascular death,type=tte,time_col=t_cv,status_col=d_cv;name=..."
#' Levels are separated by ';' and fields by ','; a component name may
#' therefore not contain either character (a typed refusal, not a silent trim).
he_parse_components <- function(txt) {
  if (is.null(txt) || !nzchar(trimws(txt))) {
    he_stop("MS_MISSING_PARAMETER", "--components (or --components-file) is required for this route.")
  }
  chunks <- trimws(strsplit(txt, ";", fixed = TRUE)[[1]])
  chunks <- chunks[nzchar(chunks)]
  if (!length(chunks)) he_stop("MS_INVALID_PARAMETER", "--components parsed to zero levels.")
  lapply(seq_along(chunks), function(i) {
    kv <- trimws(strsplit(chunks[i], ",", fixed = TRUE)[[1]])
    kv <- kv[nzchar(kv)]
    spec <- .he_blank_component()
    for (item in kv) {
      if (!grepl("=", item, fixed = TRUE)) {
        he_stop("MS_INVALID_PARAMETER", "--components level %d has a field without '=': '%s'.", i, item)
      }
      pos <- regexpr("=", item, fixed = TRUE)
      k <- trimws(substring(item, 1, pos - 1))
      v <- trimws(substring(item, pos + 1))
      if (identical(k, "time")) k <- "time_col"
      if (identical(k, "status")) k <- "status_col"
      if (identical(k, "value")) k <- "col"
      if (!k %in% HE_COMPONENT_FIELDS) {
        he_stop("MS_INVALID_PARAMETER",
                "--components level %d has unknown field '%s'; allowed: %s.",
                i, k, paste(HE_COMPONENT_FIELDS, collapse = ", "))
      }
      spec[[k]] <- v
    }
    .he_finish_component(spec, i)
  })
}

he_read_components_file <- function(path) {
  d <- he_read_csv(path)
  unknown <- setdiff(names(d), HE_COMPONENT_FIELDS)
  if (length(unknown)) {
    he_stop("MS_INVALID_PARAMETER",
            "--components-file has unknown column(s): %s. Allowed: %s.",
            paste(unknown, collapse = ", "), paste(HE_COMPONENT_FIELDS, collapse = ", "))
  }
  lapply(seq_len(nrow(d)), function(i) {
    spec <- .he_blank_component()
    for (k in intersect(names(d), HE_COMPONENT_FIELDS)) {
      v <- d[[k]][i]
      if (!is.na(v) && nzchar(trimws(as.character(v)))) spec[[k]] <- trimws(as.character(v))
    }
    .he_finish_component(spec, i)
  })
}

.he_finish_component <- function(spec, i) {
  if (is.na(spec$name) || !nzchar(spec$name)) {
    he_stop("MS_MISSING_PARAMETER", "component level %d has no 'name'.", i)
  }
  if (is.na(spec$type)) he_stop("MS_MISSING_PARAMETER", "component '%s' has no 'type'.", spec$name)
  spec$type <- tolower(spec$type)
  if (spec$type %in% c("time-to-event", "timetoevent", "survival")) spec$type <- "tte"
  if (!spec$type %in% HE_COMPONENT_TYPES) {
    he_stop("MS_INVALID_PARAMETER",
            "component '%s' has type '%s'; allowed: %s.",
            spec$name, spec$type, paste(HE_COMPONENT_TYPES, collapse = ", "))
  }
  if (spec$type == "tte") {
    if (is.na(spec$time_col) || is.na(spec$status_col)) {
      he_stop("MS_MISSING_PARAMETER",
              "time-to-event component '%s' needs both time_col and status_col.", spec$name)
    }
    # A time-to-event component always scores the EVENT as unfavourable and a
    # longer event-free time as favourable; there is no direction to declare.
    spec$direction <- "later-event-better"
  } else {
    if (is.na(spec$col)) he_stop("MS_MISSING_PARAMETER", "component '%s' needs a value column ('col').", spec$name)
    if (spec$type == "categorical") {
      if (is.null(spec$order) || (length(spec$order) == 1 && is.na(spec$order))) {
        he_stop("MS_MISSING_PARAMETER",
                paste0("categorical component '%s' needs 'order': the category levels from most to ",
                       "least desirable. A categorical component has no natural ordering, and this ",
                       "module never invents one."), spec$name)
      }
      spec$order <- he_split_csv(gsub("\\|", ",", spec$order))
      spec$direction <- "declared-order"
    } else {
      d <- tolower(spec$direction %||% "higher-better")
      if (is.na(d)) d <- "higher-better"
      if (d %in% c("higher", "higher-better", "larger", "larger-better", "more-is-better")) d <- "higher-better"
      else if (d %in% c("lower", "lower-better", "smaller", "smaller-better", "less-is-better")) d <- "lower-better"
      else he_stop("MS_INVALID_PARAMETER",
                   "component '%s' has direction '%s'; use higher-better or lower-better.", spec$name, spec$direction)
      spec$direction <- d
    }
  }
  md <- spec$min_diff %||% 0
  spec$min_diff <- if (is.na(md)) 0 else he_as_num(md, sprintf("components (min_diff of '%s')", spec$name))
  if (spec$min_diff < 0) he_stop("MS_INVALID_PARAMETER", "component '%s' has a negative min_diff.", spec$name)
  if (!is.null(spec$bins) && !(length(spec$bins) == 1 && is.na(spec$bins))) {
    spec$bins <- as.numeric(he_split_csv(gsub("\\|", ",", spec$bins)))
    if (any(is.na(spec$bins)) || length(spec$bins) < 1) {
      he_stop("MS_INVALID_PARAMETER", "component '%s' has non-numeric 'bins'.", spec$name)
    }
    spec$bins <- sort(spec$bins)
  } else {
    spec$bins <- NULL
  }
  if (!is.null(spec$bins) && spec$type == "tte") {
    he_stop("MS_INVALID_PARAMETER", "component '%s': 'bins' cannot be applied to a time-to-event component.", spec$name)
  }
  spec$level <- i
  spec
}

#' Turn one declared component into a direction-normalised score, so that
#' EVERY downstream comparison reads "larger is better". Keeping the
#' normalisation in one place is what lets the module's own kernel and the
#' WINS engine be handed byte-identical numbers.
he_prepare_component <- function(spec, data) {
  need <- if (spec$type == "tte") c(spec$time_col, spec$status_col) else spec$col
  miss <- need[!need %in% names(data)]
  if (length(miss)) {
    he_stop("MS_MISSING_COLUMN", "component '%s' refers to column(s) not in the input: %s.",
            spec$name, paste(miss, collapse = ", "))
  }
  if (spec$type == "tte") {
    tm <- suppressWarnings(as.numeric(data[[spec$time_col]]))
    st <- suppressWarnings(as.numeric(data[[spec$status_col]]))
    bad <- !is.na(st) & !st %in% c(0, 1)
    if (any(bad)) {
      he_stop("MS_INVALID_INPUT", "component '%s': status column '%s' must be 0/1; found %s.",
              spec$name, spec$status_col, paste(utils::head(unique(st[bad]), 3), collapse = ", "))
    }
    neg <- !is.na(tm) & tm < 0
    if (any(neg)) he_stop("MS_INVALID_INPUT", "component '%s': negative follow-up time.", spec$name)
    return(list(spec = spec, kind = "tte", time = tm, status = st,
                missing = is.na(tm) | is.na(st)))
  }
  raw <- data[[spec$col]]
  if (spec$type == "categorical") {
    ch <- as.character(raw)
    unseen <- setdiff(unique(ch[!is.na(ch)]), spec$order)
    if (length(unseen)) {
      he_stop("MS_INVALID_INPUT",
              "component '%s': value(s) %s are not in the declared 'order'.",
              spec$name, paste(sprintf("'%s'", utils::head(unseen, 4)), collapse = ", "))
    }
    # order is best -> worst, so reverse the index to make larger better
    score <- length(spec$order) - match(ch, spec$order) + 1
    return(list(spec = spec, kind = "score", value = as.numeric(score), threshold = 0,
                missing = is.na(score)))
  }
  v <- suppressWarnings(as.numeric(raw))
  if (spec$type == "binary") {
    bad <- !is.na(v) & !v %in% c(0, 1)
    if (any(bad)) {
      he_stop("MS_INVALID_INPUT", "component '%s': a binary component must be coded 0/1; found %s.",
              spec$name, paste(utils::head(unique(v[bad]), 3), collapse = ", "))
    }
    if (spec$min_diff > 0) {
      he_stop("MS_INVALID_PARAMETER", "component '%s': min_diff is meaningless on a binary component.", spec$name)
    }
    # A binary component is normalised to 1 = favourable / 0 = unfavourable
    # rather than negated, because the WINS engine reads a binary endpoint as
    # 0/1 with 1 winning, and -1/0 would silently become a continuous score.
    if (identical(spec$direction, "lower-better")) v <- 1 - v
    return(list(spec = spec, kind = "score", value = v, threshold = 0, missing = is.na(v)))
  }
  thr <- spec$min_diff
  if (!is.null(spec$bins)) {
    # Pre-binning turns a continuous component into an ordered grade. The
    # within-bin distance is deliberately discarded, so any min_diff declared
    # alongside bins would be double counting: refuse rather than guess.
    if (thr > 0) {
      he_stop("MS_INVALID_PARAMETER",
              "component '%s' declares both 'bins' and a non-zero 'min_diff'; choose one.", spec$name)
    }
    v <- as.numeric(cut(v, breaks = c(-Inf, spec$bins, Inf), labels = FALSE, right = TRUE))
    thr <- 0
  }
  if (identical(spec$direction, "lower-better")) v <- -v
  list(spec = spec, kind = "score", value = v, threshold = thr, missing = is.na(v))
}

# --------------------------------------------------- pairwise comparison -----

#' One level's verdict for every treatment x control pair.
#' Returns a matrix with +1 (treatment wins), -1 (control wins), 0 (tied at
#' this level -- the pair is passed down to the next level).
#'
#' threshold_rule:
#'   "strict"    a difference must EXCEED the threshold (the WINS convention)
#'   "inclusive" a difference EQUAL to the threshold already counts (the
#'               BuyseTest convention, and the one the ">= 5 points" wording
#'               used by trial protocols reads as)
#' A zero threshold is always strict: with "inclusive" a zero threshold would
#' award every exactly-equal pair to the treatment group.
he_level_matrix <- function(prep, idx_t, idx_c, threshold_rule = "strict") {
  n1 <- length(idx_t); n2 <- length(idx_c)
  if (prep$kind == "tte") {
    tau <- prep$spec$min_diff
    Tt <- matrix(prep$time[idx_t], n1, n2)
    Dt <- matrix(prep$status[idx_t], n1, n2)
    Tc <- matrix(rep(prep$time[idx_c], each = n1), n1, n2)
    Dc <- matrix(rep(prep$status[idx_c], each = n1), n1, n2)
    ge <- identical(threshold_rule, "inclusive") && tau > 0
    dtc <- Tt - Tc
    win  <- (Dc == 1) & (if (ge) dtc >= tau else dtc > tau)
    loss <- (Dt == 1) & (if (ge) -dtc >= tau else -dtc > tau)
    out <- ifelse(win, 1L, ifelse(loss, -1L, 0L))
    miss <- matrix(prep$missing[idx_t], n1, n2) | matrix(rep(prep$missing[idx_c], each = n1), n1, n2)
    out[miss] <- 0L
    return(out)
  }
  tau <- prep$threshold
  d <- outer(prep$value[idx_t], prep$value[idx_c], "-")
  ge <- identical(threshold_rule, "inclusive") && tau > 0
  out <- if (ge) ifelse(d >= tau, 1L, ifelse(-d >= tau, -1L, 0L))
         else ifelse(d > tau, 1L, ifelse(-d > tau, -1L, 0L))
  out[is.na(out)] <- 0L
  out
}

#' Walk the hierarchy over one pairing group and return the level-by-level
#' win / loss / remaining-tie chain.
#'
#' tie_break controls what happens at a level where both members of the pair
#' had the event and no winner can be declared from the event times:
#'   "time"       compare event times (the default; only meaningful when the
#'                component carries a time, i.e. a time-to-event component)
#'   "next-level" the pair is passed down to the next component
#'   "tie"        the pair is closed as an overall tie and never reaches a
#'                lower component
he_walk_hierarchy <- function(preps, idx_t, idx_c, threshold_rule = "strict",
                              tie_break = "time") {
  n1 <- length(idx_t); n2 <- length(idx_c)
  K <- length(preps)
  live <- matrix(TRUE, n1, n2)
  wins <- losses <- ties_after <- integer(K)
  Kmat <- matrix(0L, n1, n2)
  Lmat <- matrix(0L, n1, n2)
  closed_tie <- matrix(FALSE, n1, n2)
  for (k in seq_len(K)) {
    m <- he_level_matrix(preps[[k]], idx_t, idx_c, threshold_rule)
    w <- live & (m == 1L)
    l <- live & (m == -1L)
    wins[k] <- sum(w); losses[k] <- sum(l)
    Kmat[w] <- 1L; Lmat[l] <- 1L
    live <- live & (m == 0L)
    if (identical(tie_break, "tie") && k < K) {
      # "record the pair as tied at this level" only bites where BOTH members
      # reached the level's event: pairs that were never at risk of separating
      # here (nobody had the event) keep walking down. Without that
      # restriction the option would close every pair at level 1 and the
      # hierarchy below would be dead code.
      both <- live & .he_both_event(preps[[k]], idx_t, idx_c)
      closed_tie <- closed_tie | both
      live <- live & !both
    }
    # A pair closed early is a tie forever, so it stays in the tie column of
    # every subsequent level: that is what keeps the chain arithmetic exact.
    ties_after[k] <- sum(live) + sum(closed_tie)
  }
  list(wins = wins, losses = losses, ties_after = ties_after,
       ties = sum(live) + sum(closed_tie),
       closed_early = sum(closed_tie),
       npairs = n1 * n2, K = Kmat, L = Lmat, n_t = n1, n_c = n2)
}

.he_both_event <- function(prep, idx_t, idx_c) {
  n1 <- length(idx_t); n2 <- length(idx_c)
  if (prep$kind == "tte") {
    et <- prep$status[idx_t] == 1 & !prep$missing[idx_t]
    ec <- prep$status[idx_c] == 1 & !prep$missing[idx_c]
    return(matrix(et, n1, n2) & matrix(rep(ec, each = n1), n1, n2))
  }
  if (identical(prep$spec$type, "binary")) {
    # after direction normalisation a binary component is 1 = favourable, so 0
    # is the unfavourable state -- the "both had the event" case
    et <- prep$value[idx_t] %in% 0 & !prep$missing[idx_t]
    ec <- prep$value[idx_c] %in% 0 & !prep$missing[idx_c]
    return(matrix(et, n1, n2) & matrix(rep(ec, each = n1), n1, n2))
  }
  matrix(FALSE, n1, n2)
}

# ------------------------------------------------------- the win statistics --

#' The three win statistics, computed from counts alone.
#' WINS v1.5.1 vignette, section Notation (verbatim):
#'   WR = Pt/Pc ; NB = Pt - Pc ;
#'   WO = (Pt + 0.5(1 - Pt - Pc)) / (Pc + 0.5(1 - Pt - Pc))
he_win_stats <- function(wins, losses, npairs) {
  if (!is.finite(npairs) || npairs <= 0) he_stop("MS_EMPTY_DATA", "no pairwise comparisons could be formed.")
  Pt <- wins / npairs
  Pc <- losses / npairs
  Ptie <- 1 - Pt - Pc
  if (Ptie < -1e-9) he_stop("MS_INTERNAL", "wins plus losses exceed the number of pairs.")
  Ptie <- max(Ptie, 0)
  wr <- if (Pc > 0) Pt / Pc else NA_real_
  nb <- Pt - Pc
  denom <- Pc + Ptie / 2
  wo <- if (denom > 0) (Pt + Ptie / 2) / denom else NA_real_
  list(n_pairs = npairs, wins = wins, losses = losses, ties = npairs - wins - losses,
       p_treatment = Pt, p_control = Pc, p_tie = Ptie,
       win_ratio = wr, win_odds = wo, net_benefit = nb,
       p_win_given_untied = if ((Pt + Pc) > 0) Pt / (Pt + Pc) else NA_real_)
}

#' The seven algebraic identities the PACK's anchor C fixes. Returns a data
#' frame of check name / observed discrepancy so the QC layer can publish them
#' rather than merely assert them in a test.
he_identity_checks <- function(st, tol = 1e-9) {
  Pt <- st$p_treatment; Pc <- st$p_control; Ptie <- st$p_tie
  wr <- st$win_ratio; wo <- st$win_odds; nb <- st$net_benefit
  d <- function(a, b) if (is.na(a) || is.na(b)) NA_real_ else abs(a - b)
  rows <- list(
    c("proportions sum to one", d(Pt + Pc + Ptie, 1)),
    c("win ratio equals Pt/Pc", d(wr, if (Pc > 0) Pt / Pc else NA_real_)),
    c("net benefit equals Pt-Pc", d(nb, Pt - Pc)),
    c("win odds equals (Pt+Ptie/2)/(Pc+Ptie/2)",
      d(wo, if ((Pc + Ptie / 2) > 0) (Pt + Ptie / 2) / (Pc + Ptie / 2) else NA_real_)),
    c("no ties implies win ratio equals win odds",
      if (Ptie <= tol) d(wr, wo) else 0),
    c("net benefit zero iff win ratio one",
      if (is.na(wr)) NA_real_ else abs(as.numeric(abs(nb) <= tol) - as.numeric(abs(wr - 1) <= tol))),
    c("win odds lies between one and the win ratio when ties exist",
      if (Ptie > tol && !is.na(wr) && !is.na(wo)) {
        lo <- min(1, wr); hi <- max(1, wr)
        max(0, lo - wo, wo - hi)
      } else 0),
    c("probability of winning an untied pair equals WR/(1+WR)",
      if (is.na(wr)) NA_real_ else d(st$p_win_given_untied, wr / (1 + wr)))
  )
  data.frame(check = vapply(rows, `[`, character(1), 1),
             discrepancy = as.numeric(vapply(rows, `[`, character(1), 2)),
             stringsAsFactors = FALSE)
}

# --------------------------------------------------------- stratum pooling --

HE_STRATUM_WEIGHTS <- c("unstratified", "equal", "MH-type", "wt.stratum1", "wt.stratum2")

#' Pool per-stratum win and loss counts into one set of win statistics.
#'
#' equal and MH-type weight the COUNTS and then take the ratio
#' (WR = sum_m w_m n_t^m / sum_m w_m n_c^m, Dong 2018 Mantel-Haenszel form);
#' wt.stratum1 and wt.stratum2 weight the stratum-specific STATISTICS
#' (WR = sum_m w_m WR^m). They are different estimators, not different
#' roundings of one estimator, which is exactly why the choice is mandatory.
he_pool_strata <- function(per_stratum, weight) {
  if (!weight %in% HE_STRATUM_WEIGHTS) {
    he_stop("MS_INVALID_PARAMETER", "--stratum-weight must be one of: %s.",
            paste(HE_STRATUM_WEIGHTS, collapse = ", "))
  }
  wins <- vapply(per_stratum, function(s) s$wins, numeric(1))
  losses <- vapply(per_stratum, function(s) s$losses, numeric(1))
  npairs <- vapply(per_stratum, function(s) s$npairs, numeric(1))
  nsub <- vapply(per_stratum, function(s) s$n_t + s$n_c, numeric(1))
  # WINS v1.5.1 defines the wt.stratum2 weight as the number of participants in
  # the stratum who experienced at least one time-to-event component event
  # (both arms pooled), falling back to the stratum size when the hierarchy
  # contains no time-to-event component. Reproduced here so the module's own
  # kernel and the WINS engine name the same estimator.
  nevent <- vapply(per_stratum, function(s) s$n_event %||% (s$n_t + s$n_c), numeric(1))
  if (weight == "unstratified") {
    return(c(he_win_stats(sum(wins), sum(losses), sum(npairs)),
             list(weights = NULL, identities_apply = TRUE)))
  }
  M <- length(per_stratum)
  w <- switch(weight,
    "equal" = rep(1 / M, M),
    "MH-type" = (1 / nsub) / sum(1 / nsub),
    "wt.stratum1" = nsub / sum(nsub),
    "wt.stratum2" = {
      if (sum(nevent) <= 0) he_stop("MS_EMPTY_DATA", "no stratum contributed a single event.")
      nevent / sum(nevent)
    })
  if (weight %in% c("equal", "MH-type")) {
    Wt <- sum(w * wins); Wc <- sum(w * losses); Np <- sum(w * npairs)
    st <- he_win_stats(Wt, Wc, Np)
    st$wins <- sum(wins); st$losses <- sum(losses)
    st$ties <- sum(npairs) - sum(wins) - sum(losses)
    st$n_pairs <- sum(npairs)
  } else {
    wn <- w / sum(w)
    per <- lapply(per_stratum, function(s) he_win_stats(s$wins, s$losses, s$npairs))
    st <- list(
      n_pairs = sum(npairs), wins = sum(wins), losses = sum(losses),
      ties = sum(npairs) - sum(wins) - sum(losses),
      p_treatment = sum(wn * vapply(per, function(x) x$p_treatment, numeric(1))),
      p_control = sum(wn * vapply(per, function(x) x$p_control, numeric(1))),
      win_ratio = sum(wn * vapply(per, function(x) x$win_ratio, numeric(1))),
      win_odds = sum(wn * vapply(per, function(x) x$win_odds, numeric(1))),
      net_benefit = sum(wn * vapply(per, function(x) x$net_benefit, numeric(1))))
    st$p_tie <- 1 - st$p_treatment - st$p_control
    st$p_win_given_untied <- st$p_treatment / (st$p_treatment + st$p_control)
  }
  st$weights <- stats::setNames(w, names(per_stratum))
  # The algebraic identities between the three win statistics hold for the
  # count-weighted estimators, where the weight is applied to the wins and the
  # ratio is taken afterwards. They do NOT hold for wt.stratum1 and
  # wt.stratum2, which are weighted averages of the stratum-specific
  # statistics: an average of ratios is not the ratio of the averages. Marking
  # that here is what stops the guardrail from reporting a false violation.
  st$identities_apply <- weight %in% c("equal", "MH-type")
  st
}

# -------------------------------------------------------------- the engine --

#' Run the module's own kernel over every pairing group and return both the
#' pooled statistics and the level-by-level chain that Table 2 renders.
he_run_kernel <- function(data, preps, arm, treat_level, control_level,
                          pair_groups, stratum_of_group, stratum_weight,
                          threshold_rule, tie_break) {
  K <- length(preps)
  per_group <- list()
  for (g in names(pair_groups)) {
    idx <- pair_groups[[g]]
    it <- idx[arm[idx] == treat_level]
    ic <- idx[arm[idx] == control_level]
    if (!length(it) || !length(ic)) next
    per_group[[g]] <- he_walk_hierarchy(preps, it, ic, threshold_rule, tie_break)
  }
  if (!length(per_group)) {
    he_stop("MS_EMPTY_DATA",
            "no pairing group contains both a treatment and a control participant, so no pair could be formed.")
  }
  # vapply() returns a plain vector when FUN.VALUE has length 1, so every
  # level-wise accumulation is reshaped to K rows explicitly. A single-level
  # hierarchy is legal (V6 counts 2 as the minimum published depth, but a
  # one-level run is exactly how the DOOR cross-check is expressed), and
  # rowSums() on a vector would fail silently differently at K = 1.
  gsum <- function(gs, field) {
    m <- matrix(unlist(lapply(gs, function(g) per_group[[g]][[field]])), nrow = K)
    as.numeric(rowSums(m))
  }
  tte_idx <- which(vapply(preps, function(p) identical(p$kind, "tte"), logical(1)))
  any_event <- if (length(tte_idx)) {
    Reduce(`|`, lapply(tte_idx, function(k) preps[[k]]$status == 1 & !preps[[k]]$missing))
  } else NULL
  strat_names <- unique(vapply(names(per_group), function(g) stratum_of_group[[g]], character(1)))
  per_stratum <- lapply(strat_names, function(s) {
    gs <- names(per_group)[vapply(names(per_group), function(g) stratum_of_group[[g]], character(1)) == s]
    members <- unlist(pair_groups[gs], use.names = FALSE)
    list(stratum = s,
         n_event = if (is.null(any_event)) NA_real_ else sum(any_event[members], na.rm = TRUE),
         wins = sum(vapply(gs, function(g) sum(per_group[[g]]$wins), numeric(1))),
         losses = sum(vapply(gs, function(g) sum(per_group[[g]]$losses), numeric(1))),
         npairs = sum(vapply(gs, function(g) per_group[[g]]$npairs, numeric(1))),
         n_t = sum(vapply(gs, function(g) per_group[[g]]$n_t, numeric(1))),
         n_c = sum(vapply(gs, function(g) per_group[[g]]$n_c, numeric(1))),
         level_wins = gsum(gs, "wins"),
         level_losses = gsum(gs, "losses"))
  })
  names(per_stratum) <- strat_names
  pooled <- he_pool_strata(per_stratum, stratum_weight)
  level_wins <- as.numeric(rowSums(matrix(unlist(lapply(per_stratum, `[[`, "level_wins")), nrow = K)))
  level_losses <- as.numeric(rowSums(matrix(unlist(lapply(per_stratum, `[[`, "level_losses")), nrow = K)))
  npairs <- sum(vapply(per_stratum, function(s) s$npairs, numeric(1)))
  ties_after <- npairs - cumsum(level_wins + level_losses)
  closed_early <- sum(vapply(per_group, function(g) g$closed_early, numeric(1)))
  list(pooled = pooled, per_stratum = per_stratum,
       level_wins = level_wins, level_losses = level_losses,
       ties_after = ties_after, n_pairs = npairs, closed_early = closed_early,
       n_t = sum(vapply(per_stratum, function(s) s$n_t, numeric(1))),
       n_c = sum(vapply(per_stratum, function(s) s$n_c, numeric(1))),
       groups = per_group)
}

#' The level-by-level chain must close exactly. This is arithmetic, not a
#' modelling assumption, so the tolerance is zero.
he_assert_chain <- function(kern) {
  K <- length(kern$level_wins)
  prev <- kern$n_pairs
  for (k in seq_len(K)) {
    got <- kern$level_wins[k] + kern$level_losses[k] + kern$ties_after[k]
    if (abs(got - prev) > 0) {
      he_stop("MS_CHAIN_BROKEN",
              "HE-01: the level-by-level tie chain does not close at level %d (%.0f wins + %.0f losses + %.0f ties != %.0f pairs entering the level).",
              k, kern$level_wins[k], kern$level_losses[k], kern$ties_after[k], prev)
    }
    prev <- kern$ties_after[k]
  }
  if (abs(sum(kern$level_wins) + sum(kern$level_losses) + kern$ties_after[K] - kern$n_pairs) > 0) {
    he_stop("MS_CHAIN_BROKEN", "HE-01: total wins, losses and unresolved ties do not sum to the number of pairs.")
  }
  invisible(TRUE)
}

# ----------------------------------------------------------- WINS adapter ---

#' Is this specification expressible in WINS v1.5.1?
he_wins_representable <- function(preps, tie_break, threshold_rule, matched) {
  reasons <- character(0)
  has_tte <- any(vapply(preps, function(p) identical(p$kind, "tte"), logical(1)))
  if (identical(tie_break, "tie")) {
    reasons <- c(reasons, paste0("tie-break-at-level 'tie' closes a pair as tied instead of passing it ",
                                 "down, which WINS cannot express"))
  }
  # 'next-level' is exactly what WINS does at a binary or continuous level, so
  # it is only unrepresentable when a time-to-event level is present, where
  # WINS always compares the event times.
  if (identical(tie_break, "next-level") && has_tte) {
    reasons <- c(reasons, paste0("tie-break-at-level 'next-level' on a time-to-event component has no ",
                                 "WINS equivalent (WINS always compares the event times there)"))
  }
  if (identical(threshold_rule, "inclusive") &&
      any(vapply(preps, function(p) (p$spec$min_diff %||% 0) > 0, logical(1)))) {
    reasons <- c(reasons, "an inclusive threshold rule has no WINS equivalent (WINS compares strictly)")
  }
  if (isTRUE(matched)) reasons <- c(reasons, "matched pairing has no WINS equivalent")
  reasons
}

#' Build the data frame WINS::win.stat expects: id, arm, [stratum], and the
#' endpoint columns Y_1..Y_K (plus Delta_k for time-to-event levels), in
#' priority order, already direction-normalised so that larger is better.
he_wins_frame <- function(preps, arm, stratum = NULL) {
  n <- length(arm)
  out <- data.frame(id = seq_len(n), arm = as.character(arm), stringsAsFactors = FALSE)
  if (!is.null(stratum)) {
    # WINS indexes strata numerically internally; a character stratum column
    # reaches a subscript and fails with base R's "invalid 'type' (character)".
    out$stratum <- as.integer(factor(as.character(stratum)))
  }
  ep_type <- character(length(preps))
  tau <- numeric(length(preps))
  for (k in seq_along(preps)) {
    p <- preps[[k]]
    if (p$kind == "tte") {
      out[[paste0("Y_", k)]] <- p$time
      out[[paste0("Delta_", k)]] <- p$status
      ep_type[k] <- "tte"
      tau[k] <- p$spec$min_diff
    } else {
      out[[paste0("Y_", k)]] <- p$value
      ep_type[k] <- if (identical(p$spec$type, "binary")) "binary" else "continuous"
      tau[k] <- p$threshold
    }
  }
  list(data = out, ep_type = ep_type, tau = tau)
}

he_engine_wins <- function(preps, arm, treat_level, control_level, stratum,
                           stratum_weight, conf_level, censoring) {
  if (!he_pkg_available("WINS")) {
    he_stop("MS_PACKAGE_MISSING",
            paste0("--engine wins needs the 'WINS' package (v1.5.1 or later). Install it, or rerun with ",
                   "--engine native to use this module's own kernel with a resampled interval."))
  }
  fr <- he_wins_frame(preps, arm, stratum)
  method <- switch(censoring, "unadjusted" = "unadjusted", "ipcw" = "ipcw_tau",
                   he_stop("MS_INVALID_PARAMETER", "--censoring must be unadjusted or ipcw."))
  if (identical(method, "ipcw_tau") && !all(fr$ep_type == "tte")) {
    he_stop("MS_ENGINE_NOT_APPLICABLE",
            paste0("--censoring ipcw needs EVERY component to be time-to-event (WINS refuses a mixed ",
                   "hierarchy here); this hierarchy has %d of %d. Use --censoring unadjusted, or move ",
                   "the non-time-to-event components out of the analysis."),
            sum(fr$ep_type != "tte"), length(fr$ep_type))
  }
  # WINS prints a one-line design banner with cat() even when summary.print is
  # FALSE; capture it so package chatter never reaches this module's stdout.
  res <- NULL
  chatter <- tryCatch(
    utils::capture.output(suppressMessages(
      res <- WINS::win.stat(data = fr$data, ep_type = fr$ep_type,
                            arm.name = c(treat_level, control_level),
                            priority = seq_along(preps), alpha = 1 - conf_level, digit = 10,
                            tau = fr$tau, np_direction = "larger",
                            pvalue = "two-sided", stratum.weight = stratum_weight,
                            method = method, summary.print = FALSE))),
    error = function(e) he_stop("MS_ENGINE_FAILED", "WINS::win.stat() failed: %s", conditionMessage(e)))
  if (is.null(res)) he_stop("MS_ENGINE_FAILED", "WINS::win.stat() returned nothing.")
  ws <- res$Win_statistic
  list(
    engine = "WINS", engine_version = he_pkg_version("WINS"),
    win_ratio = unname(ws$Win_Ratio["WR"]),
    win_ratio_ci = unname(c(ws$Win_Ratio["WR_L"], ws$Win_Ratio["WR_U"])),
    win_odds = unname(ws$Win_Odds["WO"]),
    win_odds_ci = unname(c(ws$Win_Odds["WO_L"], ws$Win_Odds["WO_U"])),
    net_benefit = unname(ws$Net_Benefit["NB"]),
    net_benefit_ci = unname(c(ws$Net_Benefit["NB_L"], ws$Net_Benefit["NB_U"])),
    p_win_ratio = res$p_value$pvalue_WR[1],
    p_win_odds = res$p_value$pvalue_WO[1],
    p_net_benefit = res$p_value$pvalue_NB[1],
    p_treatment = res$Win_prop$P_trt, p_control = res$Win_prop$P_con,
    ci_method = "asymptotic U-statistic variance (WINS)",
    raw = res)
}

# ------------------------------------------------------- native resampling --

#' C12: two-sided bootstrap P value by inverting the bootstrap distribution, so
#' it agrees with the percentile interval from he_bootstrap(). With F the
#' empirical CDF of the replicates (type-7 plotting positions -- the same
#' quantile definition stats::quantile() uses for that interval),
#' P = 2 * min(F(null), 1 - F(null)), floored at 2 / (B + 1). null = 1 for the
#' win ratio / win odds, 0 for the net benefit. The comparison is made on the
#' scale on which the interval was cut (the raw scale), because a percentile
#' bound interpolated on the raw scale is not the exponential of one interpolated
#' on the log scale; the decision P < alpha therefore matches "interval excludes
#' the null" exactly. It replaces a Wald z from the bootstrap SD.
he_boot_p <- function(v, null = 0) {
  v <- v[is.finite(v)]
  n <- length(v)
  if (n < 2L) return(NA_real_)
  sv <- sort(v)
  n_le <- sum(sv <= null)
  n_lt <- sum(sv < null)
  f_last <- if (n_le == 0L) 0 else if (n_le >= n) 1 else
    (n_le - 1 + (null - sv[n_le]) / (sv[n_le + 1L] - sv[n_le])) / (n - 1)
  j <- n_lt + 1L
  f_first <- if (j > n) 1 else if (sv[j] == null) (j - 1) / (n - 1) else if (j == 1L) 0 else
    (j - 2 + (null - sv[j - 1L]) / (sv[j] - sv[j - 1L])) / (n - 1)
  p <- min(2 * f_last, 2 * (1 - f_first))
  min(1, max(p, 2 / (n + 1)))
}

#' Nonparametric bootstrap over PARTICIPANTS, resampled within arm and within
#' stratum so the design is preserved. Pairs are not the sampling unit: they
#' are not independent.
he_bootstrap <- function(reps, seed, fun, conf_level) {
  if (is.null(seed)) {
    he_stop("MS_MISSING_PARAMETER",
            "--seed is required whenever an interval is obtained by resampling, so the run is reproducible.")
  }
  set.seed(seed)
  out <- matrix(NA_real_, nrow = reps, ncol = 3,
                dimnames = list(NULL, c("win_ratio", "win_odds", "net_benefit")))
  fails <- 0L
  for (b in seq_len(reps)) {
    v <- tryCatch(fun(), error = function(e) NULL)
    if (is.null(v)) { fails <- fails + 1L; next }
    out[b, ] <- c(v$win_ratio, v$win_odds, v$net_benefit)
  }
  a <- (1 - conf_level) / 2
  ci <- apply(out, 2, function(col) {
    col <- col[is.finite(col)]
    if (length(col) < 20) return(c(NA_real_, NA_real_))
    unname(stats::quantile(col, c(a, 1 - a), names = FALSE))
  })
  list(ci = ci, failures = fails, draws = out)
}

# ---------------------------------------------------------------- DOOR ------

#' Desirability of outcome ranking.
#' The estimand is the probability that a randomly chosen treatment
#' participant has a MORE desirable rank than a randomly chosen control
#' participant, with equal ranks contributing one half. The interval is
#' DeLong's, which is the standard interval for a probability index with ties;
#' it is computed on the logit scale so the bounds stay inside (0, 1).
he_door <- function(rank_t, rank_c, conf_level) {
  n1 <- length(rank_t); n2 <- length(rank_c)
  if (!n1 || !n2) he_stop("MS_EMPTY_DATA", "the DOOR route needs participants in both arms.")
  # rank 1 is the most desirable, so a SMALLER rank wins
  psi <- outer(rank_t, rank_c, function(a, b) ifelse(a < b, 1, ifelse(a > b, 0, 0.5)))
  p <- mean(psi)
  v10 <- rowMeans(psi); v01 <- colMeans(psi)
  s10 <- stats::var(v10); s01 <- stats::var(v01)
  var_p <- s10 / n1 + s01 / n2
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  if (!is.finite(var_p) || var_p <= 0 || p <= 0 || p >= 1) {
    ci <- c(NA_real_, NA_real_)
  } else {
    lg <- log(p / (1 - p))
    se_lg <- sqrt(var_p) / (p * (1 - p))
    ci <- 1 / (1 + exp(-(lg + c(-1, 1) * z * se_lg)))
  }
  list(probability = p, ci = ci, se = sqrt(var_p), n_t = n1, n_c = n2,
       ties = sum(psi == 0.5), n_pairs = n1 * n2,
       ci_method = "DeLong variance, logit transformed")
}

# ------------------------------------------------- days alive and free of X --

he_days_free <- function(days_t, days_c, method, conf_level, seed = NULL, reps = 2000,
                         covariate_frame = NULL, arm_vec = NULL) {
  q <- function(x) stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  qt <- q(days_t); qc <- q(days_c)
  out <- list(median_t = qt[2], iqr_t = qt[c(1, 3)], median_c = qc[2], iqr_c = qc[c(1, 3)],
              n_t = length(days_t), n_c = length(days_c), method = method)
  if (identical(method, "median-difference")) {
    if (is.null(seed)) {
      he_stop("MS_MISSING_PARAMETER",
              "--seed is required for the median-difference route: its interval is a percentile bootstrap.")
    }
    set.seed(seed)
    d <- replicate(reps, {
      a <- sample(days_t, length(days_t), replace = TRUE)
      b <- sample(days_c, length(days_c), replace = TRUE)
      stats::median(a) - stats::median(b)
    })
    al <- (1 - conf_level) / 2
    out$estimate <- qt[2] - qc[2]
    out$ci <- unname(stats::quantile(d, c(al, 1 - al), names = FALSE))
    out$effect_type <- "median_difference"
    out$ci_method <- sprintf("percentile bootstrap, %d resamples", reps)
    out$p_value <- suppressWarnings(stats::wilcox.test(days_t, days_c)$p.value)
    out$test_name <- "Wilcoxon rank-sum test"
  } else {
    if (!he_pkg_available("MASS")) {
      he_stop("MS_PACKAGE_MISSING", "the proportional-odds route needs the 'MASS' package.")
    }
    y <- c(days_t, days_c)
    a <- factor(c(rep("treatment", length(days_t)), rep("control", length(days_c))),
                levels = c("control", "treatment"))
    df <- data.frame(y = factor(y, levels = sort(unique(y)), ordered = TRUE), arm = a)
    form <- "y ~ arm"
    if (!is.null(covariate_frame) && ncol(covariate_frame)) {
      df <- cbind(df, covariate_frame)
      form <- paste("y ~ arm +", paste(names(covariate_frame), collapse = " + "))
    }
    fit <- tryCatch(MASS::polr(stats::as.formula(form), data = df, Hess = TRUE, method = "logistic"),
                    error = function(e) he_stop("MS_ENGINE_FAILED", "MASS::polr() failed: %s", conditionMessage(e)))
    cf <- summary(fit)$coefficients
    b <- cf["armtreatment", "Value"]; se <- cf["armtreatment", "Std. Error"]
    z <- stats::qnorm(1 - (1 - conf_level) / 2)
    out$estimate <- exp(b)
    out$ci <- exp(b + c(-1, 1) * z * se)
    out$effect_type <- "proportional_odds_ratio"
    out$ci_method <- "Wald interval on the log-odds scale"
    out$p_value <- 2 * stats::pnorm(-abs(b / se))
    out$test_name <- "proportional-odds ordinal logistic regression"
  }
  out
}

# ------------------------------------------------------------ number format --

# U+2013 built from an escape so this source file stays pure ASCII while the
# rendered artifact carries the en dash the reporting convention asks for.
HE_ENDASH <- "\u2013"

he_ci_sep <- function(style) {
  switch(style,
    "endash" = HE_ENDASH,
    "hyphen" = "-",
    "to" = " to ",
    he_stop("MS_INVALID_PARAMETER", "--ci-sep must be endash, hyphen, or to."))
}

he_fmt <- function(x, digits = 2, na = "--") {
  vapply(x, function(v) if (is.null(v) || !is.finite(v)) na else formatC(v, format = "f", digits = digits),
         character(1), USE.NAMES = FALSE)
}

he_fmt_ci <- function(est, lo, hi, digits = 2, sep = HE_ENDASH, na = "--") {
  if (!is.finite(est %||% NA_real_)) return(na)
  e <- he_fmt(est, digits)
  if (!is.finite(lo %||% NA_real_) || !is.finite(hi %||% NA_real_)) return(e)
  sprintf("%s (%s%s%s)", e, he_fmt(lo, digits), sep, he_fmt(hi, digits))
}

he_fmt_p <- function(p, style = "leading-zero") {
  if (is.null(p) || !is.finite(p)) return("--")
  if (identical(style, "no-leading-zero")) {
    if (p < 0.001) return("< .001")
    s <- formatC(p, format = "f", digits = if (p < 0.01) 3 else 2)
    return(sub("^0", "", s))
  }
  if (p < 0.001) return("<0.001")
  formatC(p, format = "f", digits = if (p < 0.01) 3 else 2)
}

he_fmt_count <- function(x) formatC(as.numeric(x), format = "d", big.mark = ",")

he_fmt_pct <- function(x, digits = 1) he_fmt(100 * x, digits)

# ------------------------------------------------------------ field presets --

HE_FIELDS <- c("general", "cardiology", "critical-care", "infectious",
               "nephrology", "respiratory", "oncology")

#' PACK section V2: the headline win statistic differs by specialty even
#' though all three are always computed. The field switch moves the default
#' headline and the wording; it never changes which numbers are produced.
he_field_default_estimand <- function(field) {
  switch(field,
    "nephrology" = "win-odds",
    "win-ratio")
}

he_field_note <- function(field) {
  switch(field,
    "cardiology" = "the win ratio is the conventional headline statistic in cardiovascular trials",
    "nephrology" = "the win odds is the conventional headline statistic in nephrology trials",
    "infectious" = "infectious-disease trials more often present a desirability-of-outcome-ranking probability",
    "critical-care" = "critical-care trials use both the win ratio and days alive and free of an intervention",
    "respiratory" = "the win ratio is the conventional headline statistic in respiratory trials",
    "oncology" = "the win ratio with a Finkelstein-Schoenfeld test is the conventional presentation in oncology trials",
    "no specialty convention was declared, so the win ratio is used as the headline statistic")
}

# ------------------------------------------------- hierarchy permutations ----

#' Rearrangements of the declared hierarchy that can be derived from the
#' declaration alone. PACK table T4 lists six; the three that require
#' restructuring the DATA (splitting a composite level into its parts,
#' re-expressing two levels as a single time-to-event outcome) are not
#' synthesised here, because inventing a component the caller did not declare
#' would be fabricating an analysis.
he_hierarchy_variants <- function(K) {
  out <- list()
  if (K >= 2) {
    out[["Levels 1 and 2 swapped"]] <- c(2, 1, seq_len(K)[-c(1, 2)])
    out[["Full hierarchy reversed"]] <- rev(seq_len(K))
    out[["Highest-priority level removed"]] <- seq_len(K)[-1]
    keep <- seq_len(max(1, ceiling(K / 2)))
    if (length(keep) < K) out[["Most severe levels only"]] <- keep
  }
  if (K >= 3) {
    for (k in 3:K) {
      out[[sprintf("Level %d promoted to highest priority", k)]] <- c(k, seq_len(K)[-k])
    }
  }
  out
}

# -------------------------------------------------------- counts-only route --

HE_COUNTS_FIELDS <- c("level", "component", "wins_treatment", "wins_control", "stratum")

#' Recompute the win statistics from a PUBLISHED level-by-level count table.
#'
#' This is how a reader reproduces the numbers in someone else's paper, and it
#' is the only route in this module that does not see participant records. It
#' therefore CANNOT produce a confidence interval: an interval needs the
#' correlation between the pairs a single participant takes part in, and a
#' table of level totals does not carry it. The interval is withheld and said
#' to be withheld, rather than manufactured.
he_counts_route <- function(path, n_pairs) {
  d <- he_read_csv(path)
  unknown <- setdiff(names(d), HE_COUNTS_FIELDS)
  if (length(unknown)) {
    he_stop("MS_INVALID_PARAMETER", "--input in counts format has unknown column(s): %s. Allowed: %s.",
            paste(unknown, collapse = ", "), paste(HE_COUNTS_FIELDS, collapse = ", "))
  }
  need <- c("component", "wins_treatment", "wins_control")
  miss <- need[!need %in% names(d)]
  if (length(miss)) {
    he_stop("MS_MISSING_COLUMN", "--input in counts format is missing column(s): %s.", paste(miss, collapse = ", "))
  }
  if (!"level" %in% names(d)) d$level <- seq_len(nrow(d))
  d <- d[order(as.numeric(d$level)), , drop = FALSE]
  wt <- as.numeric(d$wins_treatment); wc <- as.numeric(d$wins_control)
  if (any(is.na(wt)) || any(is.na(wc)) || any(wt < 0) || any(wc < 0)) {
    he_stop("MS_INVALID_INPUT", "counts format: wins_treatment and wins_control must be non-negative numbers.")
  }
  if (sum(wt) + sum(wc) > n_pairs) {
    he_stop("MS_INVALID_INPUT",
            "counts format: the declared level wins (%s) exceed the declared number of pairwise comparisons (%s).",
            he_fmt_count(sum(wt) + sum(wc)), he_fmt_count(n_pairs))
  }
  ties_after <- n_pairs - cumsum(wt + wc)
  list(components = as.character(d$component), level_wins = wt, level_losses = wc,
       ties_after = ties_after, n_pairs = n_pairs,
       pooled = he_win_stats(sum(wt), sum(wc), n_pairs))
}
