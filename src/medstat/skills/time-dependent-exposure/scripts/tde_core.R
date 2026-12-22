# tde_core.R -- preflight, the canonical counting-process object (td_long),
# and the cause-specific / naive / Fine-Gray / landmark / risk-set-matching
# routes for the time-dependent-exposure module.
#
# Spec: research/phase3/P3-time-dependent-exposure.md.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# House rulings taken where the spec left a choice (each marked RULING):
#   RULING-1  Engine entry point is scripts/run_tde.R (the orchestrator's
#             name); scripts/run_tdexp.R (the name used in spec sec 6.1) is a
#             thin alias that forwards argv to run_tde.R, so both documented
#             commands work and there is only one implementation.
#   RULING-2  etm long-format transition data is constructed directly by this
#             module (id/from/to/time plus explicit censoring rows) instead of
#             going through etm::prepare.los.data(). prepare.los.data() hard
#             requires the 7-column 4-state wide layout and cannot express the
#             collapsed 3-state topology the spec demands in sec 7.6. The hand
#             built long format was verified to reproduce prepare.los.data() on
#             etm::los.data exactly (clos e.phi 1.975314, e.phi2 1.998813,
#             e.phi3 -0.02349935).
#   RULING-3  Terminal-coding mode is decided by --event-labels, not by which
#             codes happen to appear in the data. Labels declaring code 2
#             (discharge alive) mean cause-specific mode even if no discharge
#             is observed (TD-07 then fires honestly); labels declaring only
#             0/1 mean the documented two-state exit code and total cLOS only.
#             Guessing from observed codes would silently collapse a real
#             cohort in which nobody happened to be discharged alive.
#   RULING-4  The onset-risk score used by risk-set matching is a pooled
#             logistic model of "acquires the exposure at this risk set, among
#             those still at risk" fitted on the stacked risk sets with the
#             baseline covariate history and a function of time. This is the
#             sequential-stratification convention (Li 2001; Lu 2005; Thomas
#             2020) and never sees total length of stay or the terminal event.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ------------------------------------------------------------- typed errors --
.tde_stop <- function(code, msg) {
  stop(structure(class = c("tde_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL, tde_code = code)))
}

.tde_num <- function(x) suppressWarnings(as.numeric(x))

.tde_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  s <- paste0(s, paste(format(unlist(lapply(x, function(z) if (is.numeric(z)) round(z, 10) else z))),
                       collapse = "|"))
  # base-R non-cryptographic digest: stable across sessions and platforms and
  # good enough for "did these two artefacts come from the same model spec".
  # Arithmetic stays in double precision modulo two primes below 2^31 so it can
  # never overflow R's integer type (a real defect found while building this).
  chars <- utils::head(strtoi(charToRaw(s), 16L), 200000L)
  if (!length(chars)) chars <- 0
  h1 <- 2166136261
  for (b in chars) h1 <- ((h1 * 31) + b) %% 2147483647
  h2 <- sum(as.numeric(chars) * seq_along(chars)) %% 1000000007
  sprintf("%08x%08x", as.integer(h1), as.integer(h2))
}

# --------------------------------------------------------------- label store --
# Labels are mandatory (MUST-22 / TD-19). tde_labels() returns a named
# character vector; tde_label() resolves one key with a generic fallback so a
# reader-facing surface can never print a raw column name.
tde_read_labels <- function(spec) {
  if (is.null(spec) || !nzchar(spec)) return(character(0))
  if (file.exists(spec)) {
    lf <- utils::read.csv(spec, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    if (!all(c("variable", "label") %in% names(lf))) {
      .tde_stop("MS_MISSING_LABEL", "--labels file must have columns 'variable,label'.")
    }
    return(stats::setNames(trimws(as.character(lf$label)), trimws(as.character(lf$variable))))
  }
  parts <- trimws(strsplit(spec, ";", fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (!length(parts)) .tde_stop("MS_MISSING_LABEL", "--labels resolved to no entries.")
  keys <- character(0); vals <- character(0)
  for (p in parts) {
    j <- regexpr("=", p, fixed = TRUE)
    if (j < 0) .tde_stop("MS_MISSING_LABEL", sprintf("could not parse label entry '%s' as name=Label.", p))
    keys <- c(keys, trimws(substr(p, 1, j - 1)))
    vals <- c(vals, trimws(substr(p, j + 1, nchar(p))))
  }
  stats::setNames(vals, keys)
}

tde_label <- function(labels, key, fallback = NULL) {
  if (!is.null(labels) && key %in% names(labels) && nzchar(labels[[key]])) return(unname(labels[[key]]))
  fallback %||% "the variable"
}

tde_labels_vec <- function(labels, keys, fallback = "the variable") {
  vapply(keys, function(k) tde_label(labels, k, fallback), character(1), USE.NAMES = FALSE)
}

#' Mid-sentence form of a reader-facing label. Only the leading letter is
#' lowered, and only when the first word is not an acronym or proper noun --
#' tolower() on the whole label turned "ICU-acquired bloodstream infection"
#' into "icu-acquired bloodstream infection" (a real defect found here).
tde_lower <- function(s) {
  if (is.null(s) || !length(s) || !nzchar(s)) return(s)
  first <- strsplit(s, "[ ,]")[[1]][1]
  if (nchar(first) > 1 && grepl("[A-Z]", substr(first, 2, nchar(first)))) return(s)
  paste0(tolower(substr(s, 1, 1)), substr(s, 2, nchar(s)))
}

# --------------------------------------------------------------- QC recorder --
tde_qc_new <- function() new.env(parent = emptyenv())

tde_qc_add <- function(qc, id, severity, triggered, message, action = "", typed = NA_character_) {
  key <- id
  assign(key, list(id = id, severity = severity, triggered = isTRUE(triggered),
                   message = message, action = action, typed = typed), envir = qc)
  invisible(NULL)
}

tde_qc_table <- function(qc, order_ids) {
  rows <- lapply(order_ids, function(id) {
    r <- if (exists(id, envir = qc, inherits = FALSE)) get(id, envir = qc) else
      list(id = id, severity = "INFO", triggered = FALSE,
           message = "Not evaluated in this run.", action = "", typed = NA_character_)
    data.frame(code = r$id, severity = r$severity, triggered = r$triggered,
               typed_error = r$typed %||% NA_character_,
               message = r$message, action = r$action, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ------------------------------------------------------------- time handling --
.TDE_UNIT_SECONDS <- c(seconds = 1, minutes = 60, hours = 3600, days = 86400, weeks = 604800)

tde_to_elapsed <- function(entry, x, time_unit) {
  # Numeric input is already expressed on the declared clock; datetime input is
  # parsed and converted to the declared unit. Either way the origin is entry.
  if (is.numeric(entry) && (is.numeric(x) || all(is.na(x)))) return(as.numeric(x) - as.numeric(entry))
  pe <- tde_parse_time(entry); px <- tde_parse_time(x)
  secs <- as.numeric(difftime(px, pe, units = "secs"))
  secs / unname(.TDE_UNIT_SECONDS[[time_unit]])
}

tde_parse_time <- function(x) {
  if (inherits(x, "POSIXct")) return(x)
  if (inherits(x, "Date")) return(as.POSIXct(as.character(x), tz = "UTC"))
  fmts <- c("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y/%m/%d %H:%M:%S",
            "%Y-%m-%d %H:%M", "%Y-%m-%d")
  for (f in fmts) {
    p <- as.POSIXct(as.character(x), format = f, tz = "UTC")
    if (!all(is.na(p[!is.na(x) & nzchar(as.character(x))]))) return(p)
  }
  .tde_stop("MS_INVALID_TIME_ORDER", "time columns are neither numeric nor a parseable datetime.")
}

tde_date_only <- function(x) {
  if (is.numeric(x)) return(FALSE)
  ch <- as.character(x)
  ch <- ch[!is.na(ch) & nzchar(ch)]
  length(ch) > 0 && all(!grepl("[0-9]:[0-9]", ch))
}

# ============================================================================
# 1. Preflight, index-stay reduction, exposure classification, cohort flow
# ============================================================================

tde_prepare <- function(dat, roles, opts, labels, qc) {
  id_raw <- dat[[roles$id]]
  n_input <- nrow(dat)

  # ---- TD-01: unique scalar index-stay id --------------------------------
  if (is.list(id_raw) && !is.data.frame(id_raw)) {
    tde_qc_add(qc, "TD-01", "STOP", TRUE,
               sprintf("A unique scalar index-stay ID is required; %d records are missing, duplicated, or unresolved.", n_input),
               "Run stopped.", "MS_INVALID_ID")
    .tde_stop("MS_INVALID_ID", sprintf("A unique scalar index-stay ID is required; %d records are missing, duplicated, or unresolved.", n_input))
  }
  id_chr <- trimws(as.character(id_raw))
  n_missing_id <- sum(is.na(id_chr) | !nzchar(id_chr))
  dup_ids <- unique(id_chr[duplicated(id_chr) & !is.na(id_chr)])
  n_dup_records <- sum(id_chr %in% dup_ids)

  rule <- opts$index_stay_rule %||% "error"
  n_resolved_away <- 0L
  keep <- rep(TRUE, n_input)
  if (length(dup_ids)) {
    if (identical(rule, "error")) {
      n_bad <- n_missing_id + n_dup_records
      msg <- sprintf("A unique scalar index-stay ID is required; %d records are missing, duplicated, or unresolved.", n_bad)
      tde_qc_add(qc, "TD-01", "STOP", TRUE, msg, "Run stopped; rejected-ID counts written to qc/.", "MS_INVALID_ID")
      .tde_stop("MS_INVALID_ID", msg)
    }
    ent <- tde_to_elapsed(rep(0, n_input), dat[[roles$entry]], opts$time_unit)
    if (!is.numeric(dat[[roles$entry]])) ent <- as.numeric(tde_parse_time(dat[[roles$entry]]))
    else ent <- as.numeric(dat[[roles$entry]])
    ord <- if (identical(rule, "last_admission")) order(id_chr, -ent) else order(id_chr, ent)
    keep <- rep(FALSE, n_input)
    keep[ord[!duplicated(id_chr[ord])]] <- TRUE
    n_resolved_away <- sum(!keep)
  }
  if (n_missing_id > 0) {
    msg <- sprintf("A unique scalar index-stay ID is required; %d records are missing, duplicated, or unresolved.", n_missing_id)
    tde_qc_add(qc, "TD-01", "STOP", TRUE, msg, "Run stopped; rejected-ID counts written to qc/.", "MS_INVALID_ID")
    .tde_stop("MS_INVALID_ID", msg)
  }
  tde_qc_add(qc, "TD-01", "STOP", FALSE,
             sprintf("Every one of %d stays carries a unique scalar index-stay ID (index-stay rule: %s; %d repeated record(s) resolved away).",
                     sum(keep), rule, n_resolved_away), "No action required.")
  dat <- dat[keep, , drop = FALSE]
  id_chr <- id_chr[keep]

  entry_raw <- dat[[roles$entry]]; exit_raw <- dat[[roles$exit]]; onset_raw <- dat[[roles$exposure_onset]]
  date_only <- tde_date_only(entry_raw) && tde_date_only(exit_raw)

  # TD-06 must be decided on the RAW onset column, before any time conversion:
  # a multi-onset field like "5;7" is not parseable as a time, so converting
  # first would report MS_INVALID_TIME_ORDER for what is really a recurrent
  # exposure path (a real defect found here).
  onset_multi <- !is.na(onset_raw) & grepl("[;,]", trimws(as.character(onset_raw)))
  if (any(onset_multi)) {
    msg <- "This module requires one irreversible 0-to-1 exposure onset; recurrent or reversible exposure was detected."
    tde_qc_add(qc, "TD-06", "STOP", TRUE, msg, "Run stopped.", "MS_UNSUPPORTED_EXPOSURE_PATH")
    .tde_stop("MS_UNSUPPORTED_EXPOSURE_PATH", msg)
  }

  t_exit <- tde_to_elapsed(entry_raw, exit_raw, opts$time_unit)
  t_onset <- tde_to_elapsed(entry_raw, onset_raw, opts$time_unit)

  # ---- TD-02: finite, strictly ordered follow-up -------------------------
  bad_time <- !is.finite(t_exit) | t_exit <= 0
  if (any(bad_time)) {
    msg <- sprintf("Follow-up times must be finite and strictly ordered after admission; %d stays violate this rule.", sum(bad_time))
    tde_qc_add(qc, "TD-02", "STOP", TRUE, msg, "Run stopped.", "MS_INVALID_TIME_ORDER")
    .tde_stop("MS_INVALID_TIME_ORDER", msg)
  }
  tde_qc_add(qc, "TD-02", "STOP", FALSE,
             sprintf("All %d stays have finite exit times strictly after admission (range %s to %s %s).",
                     nrow(dat), format(min(t_exit)), format(max(t_exit)), opts$time_unit), "No action required.")

  # ---- TD-03: onset inside follow-up -------------------------------------
  has_onset <- !is.na(t_onset)
  bad_onset <- has_onset & (!is.finite(t_onset) | t_onset < 0 | t_onset > t_exit)
  if (any(bad_onset)) {
    msg <- sprintf("Exposure onset lies outside observed follow-up for %d stays; correct the source times or declare a prevalent-exposure rule.", sum(bad_onset))
    tde_qc_add(qc, "TD-03", "STOP", TRUE, msg, "Run stopped.", "MS_EXPOSURE_OUTSIDE_FOLLOWUP")
    .tde_stop("MS_EXPOSURE_OUTSIDE_FOLLOWUP", msg)
  }
  tde_qc_add(qc, "TD-03", "STOP", FALSE,
             sprintf("All %d recorded exposure onsets lie inside observed follow-up.", sum(has_onset)), "No action required.")

  # ---- TD-06: irreversible single onset ----------------------------------
  # A recurrent/reversible path is signalled by a declared status column or by
  # a semicolon/comma separated multi-onset field. A scalar onset column with
  # one value per stay is irreversible by construction.
  rev_col <- opts$exposure_end
  reversible <- FALSE
  if (!is.null(rev_col) && nzchar(rev_col) && rev_col %in% names(dat)) {
    t_end <- tde_to_elapsed(entry_raw, dat[[rev_col]], opts$time_unit)
    reversible <- any(has_onset & !is.na(t_end) & t_end < t_exit)
  }
  if (reversible) {
    msg <- "This module requires one irreversible 0-to-1 exposure onset; recurrent or reversible exposure was detected."
    tde_qc_add(qc, "TD-06", "STOP", TRUE, msg, "Run stopped.", "MS_UNSUPPORTED_EXPOSURE_PATH")
    .tde_stop("MS_UNSUPPORTED_EXPOSURE_PATH", msg)
  }
  tde_qc_add(qc, "TD-06", "STOP", FALSE,
             "Exposure is a single irreversible 0-to-1 onset per stay; no recurrence or reversal was detected.",
             "No action required.")

  # ---- terminal coding (RULING-3) ----------------------------------------
  term_code <- suppressWarnings(as.integer(dat[[roles$terminal_event]]))
  declared <- opts$event_labels
  if (is.null(declared) || !length(declared)) {
    .tde_stop("MS_MISSING_LABEL", "--event-labels is required (for example \"0=Censored,1=In-hospital death,2=Discharge alive\").")
  }
  declared_codes <- suppressWarnings(as.integer(names(declared)))
  terminal_mode <- if (2L %in% declared_codes) "cause_specific" else "collapsed"
  unknown <- setdiff(unique(term_code[!is.na(term_code)]), declared_codes)
  if (length(unknown)) {
    msg <- sprintf("The event history does not support the requested multi-state topology: terminal code(s) %s are not declared in --event-labels.",
                   paste(unknown, collapse = ", "))
    tde_qc_add(qc, "TD-14", "STOP", TRUE, msg, "Run stopped.", "MS_INVALID_MULTISTATE_TOPOLOGY")
    .tde_stop("MS_INVALID_MULTISTATE_TOPOLOGY", msg)
  }
  if (any(is.na(term_code))) {
    msg <- sprintf("The event history does not support the requested multi-state topology: %d stays have a missing terminal status.", sum(is.na(term_code)))
    tde_qc_add(qc, "TD-14", "STOP", TRUE, msg, "Run stopped.", "MS_INVALID_MULTISTATE_TOPOLOGY")
    .tde_stop("MS_INVALID_MULTISTATE_TOPOLOGY", msg)
  }

  death <- as.integer(term_code == 1L & terminal_mode == "cause_specific")
  discharge <- as.integer(term_code == 2L)
  exit_any <- as.integer(term_code != 0L)
  if (identical(terminal_mode, "collapsed")) {
    tde_qc_add(qc, "TD-14", "WARN", TRUE,
               "The event history does not support the requested multi-state topology: terminal cause is not recorded, so only the collapsed admission-complication-exit topology is available.",
               "Total excess length of stay is computed; cause-specific Cox models, Fine-Gray, terminal cLOS components, and the mortality PAF are refused.",
               "MS_TERMINAL_TYPE_MISSING")
  } else {
    tde_qc_add(qc, "TD-14", "STOP", FALSE,
               "The event history supports the four-state topology (admission, exposure, discharge alive, in-hospital death) with at most one terminal event per stay.",
               "No action required.")
  }

  # ---- TD-04 / day-0 policy ----------------------------------------------
  day0 <- has_onset & (t_onset <= 0 | (date_only & t_onset < 1))
  n_day0 <- sum(day0)
  policy <- opts$day0_policy %||% "baseline"
  if (n_day0 > 0) {
    extra <- if (date_only) " Timestamps carry date-only precision, so within-day ordering of admission and onset is unavailable." else ""
    tde_qc_add(qc, "TD-04", "WARN", TRUE,
               sprintf("%d exposures occur on day 0 and are classified as prevalent; no artificial time offset was added.%s", n_day0, extra),
               sprintf("Day-0 policy '%s' applied; prevalent stays are excluded from the incident-exposure landmark, matching, cLOS and time-dependent PAF branches.", policy))
  } else {
    tde_qc_add(qc, "TD-04", "WARN", FALSE,
               "0 exposures occur on day 0 and are classified as prevalent; no artificial time offset was added.",
               "No action required.")
  }

  # ---- TD-05 onset tied with the terminal event ---------------------------
  tie <- has_onset & !day0 & (abs(t_onset - t_exit) < .Machine$double.eps^0.5) & exit_any == 1L
  tie_policy <- opts$tie_policy %||% "error"
  if (any(tie)) {
    if (identical(tie_policy, "error")) {
      msg <- sprintf("Exposure onset and terminal event share the same timestamp for %d stays; supply source ordering or an explicit tie policy.", sum(tie))
      tde_qc_add(qc, "TD-05", "STOP", TRUE, msg, "Run stopped.", "MS_EVENT_TIME_TIE")
      .tde_stop("MS_EVENT_TIME_TIE", msg)
    }
    if (is.null(opts$tie_justification) || !nzchar(opts$tie_justification)) {
      msg <- sprintf("Exposure onset and terminal event share the same timestamp for %d stays; supply source ordering or an explicit tie policy.", sum(tie))
      tde_qc_add(qc, "TD-05", "STOP", TRUE, msg,
                 "A non-error --tie-policy requires --tie-justification source text.", "MS_EVENT_TIME_TIE")
      .tde_stop("MS_EVENT_TIME_TIE", msg)
    }
    tde_qc_add(qc, "TD-05", "WARN", TRUE,
               sprintf("Exposure onset and terminal event share the same timestamp for %d stays; supply source ordering or an explicit tie policy.", sum(tie)),
               sprintf("Tie policy '%s' applied with the recorded source justification.", tie_policy))
    if (identical(tie_policy, "terminal_first")) { t_onset[tie] <- NA_real_; has_onset <- !is.na(t_onset) }
  } else {
    tde_qc_add(qc, "TD-05", "STOP", FALSE,
               "Exposure onset and terminal event share the same timestamp for 0 stays; no tie policy was needed.",
               "No action required.")
  }

  exposure_class <- ifelse(!has_onset, "never", ifelse(day0, "prevalent", "incident"))
  # --day0-policy decides how a prevalent (day-0) stay enters the cause-specific
  # models. "exclude" drops it from the cohort; "baseline" and "separate" both
  # carry it on its own baseline indicator so it is never silently modelled as
  # never exposed (gate blocker 4), and "separate" additionally releases that
  # indicator as its own prespecified prevalent stratum row.
  if (identical(policy, "exclude")) {
    drop <- exposure_class == "prevalent"
  } else {
    drop <- rep(FALSE, length(exposure_class))
  }

  covs <- opts$covariates
  tvc <- opts$time_varying_confounders
  need <- unique(c(covs, tvc))
  need <- need[nzchar(need %||% "")]
  miss_cols <- setdiff(need, names(dat))
  if (length(miss_cols)) .tde_stop("MS_MISSING_COLUMNS", paste(miss_cols, collapse = ", "))

  base <- data.frame(id = id_chr, t_entry = 0, t_exit = as.numeric(t_exit),
                     t_onset = as.numeric(t_onset), terminal_code = term_code,
                     death = death, discharge = discharge, exit_any = exit_any,
                     exposure_class = exposure_class,
                     prevalent_exposure = as.integer(exposure_class == "prevalent"),
                     ever_exposed = as.integer(exposure_class == "incident"),
                     stringsAsFactors = FALSE)
  for (v in need) base[[v]] <- dat[[v]]

  # One frozen complete-case cohort shared by every route (MUST: no
  # route-specific deletion; spec sec 10).
  cc <- stats::complete.cases(base[, unique(c("t_exit", "terminal_code", need)), drop = FALSE]) & !drop
  n_missing_cov <- sum(!stats::complete.cases(base[, unique(c("t_exit", "terminal_code", need)), drop = FALSE]))
  base <- base[cc, , drop = FALSE]
  rownames(base) <- NULL

  flow <- data.frame(
    step = c("Input stays",
             "Repeated stays resolved to one index stay",
             "Stays with missing covariate data (complete-case)",
             "Prevalent (day-0) exposure excluded by the day-0 policy",
             "Analysed stays",
             "Never exposed",
             "Prevalent (day-0) exposure",
             "Incident exposure after admission",
             "In-hospital deaths",
             "Discharged alive",
             "Censored / still admitted at end of follow-up"),
    n = c(n_input, n_resolved_away, n_missing_cov, sum(drop), nrow(base),
          sum(base$exposure_class == "never"), sum(base$exposure_class == "prevalent"),
          sum(base$exposure_class == "incident"),
          if (identical(terminal_mode, "cause_specific")) sum(base$death) else NA_integer_,
          if (identical(terminal_mode, "cause_specific")) sum(base$discharge) else sum(base$exit_any),
          sum(base$terminal_code == 0L)),
    stringsAsFactors = FALSE)
  if (identical(terminal_mode, "collapsed")) {
    flow$step[flow$step == "Discharged alive"] <- "Terminal exit (cause not recorded)"
  }

  list(base = base, flow = flow, terminal_mode = terminal_mode, date_only = date_only,
       day0_policy = policy, n_input = n_input, covariates = covs, time_varying_confounders = tvc,
       cohort_hash = .tde_hash(list(ids = base$id, t = base$t_exit, s = base$terminal_code)))
}

# ============================================================================
# 2. The canonical counting-process object (MUST-2)
# ============================================================================

tde_build_td_long <- function(prep) {
  base <- prep$base
  b <- base
  b$.onset_incident <- ifelse(b$exposure_class == "incident", b$t_onset, NA_real_)
  covs <- unique(c(prep$covariates, prep$time_varying_confounders))
  covs <- covs[nzchar(covs %||% "")]
  keep <- c("id", "t_exit", "death", "discharge", "exit_any", "prevalent_exposure", covs)
  d1 <- b[, keep, drop = FALSE]
  # event()/tdc() are tmerge's own special functions: they are evaluated inside
  # tmerge and are NOT exported from the survival namespace, so they must be
  # written unqualified with survival attached (verified failure mode:
  # "'event' is not an exported object from 'namespace:survival'").
  td <- survival::tmerge(data1 = d1, data2 = b, id = id,
                         death = event(t_exit, death),
                         discharge = event(t_exit, discharge),
                         exit_any = event(t_exit, exit_any),
                         exposure_td = tdc(.onset_incident))
  td$exposure_td <- as.integer(td$exposure_td %||% 0L)
  td$exposure_td[is.na(td$exposure_td)] <- 0L
  # A prevalent (day-0) exposure is carried by its own baseline indicator, not
  # by exposure_td (MUST-4: no epsilon shift, no synthetic pre-onset row).
  td$terminal_code <- base$terminal_code[match(td$id, base$id)]

  # --- structural assertions (MUST-2) --------------------------------------
  if (any(!is.finite(td$tstart)) || any(!is.finite(td$tstop)) || any(td$tstop <= td$tstart)) {
    .tde_stop("MS_INVALID_TIME_ORDER", sprintf("Follow-up times must be finite and strictly ordered after admission; %d intervals violate this rule.",
                                               sum(!is.finite(td$tstart) | !is.finite(td$tstop) | td$tstop <= td$tstart)))
  }
  o <- order(td$id, td$tstart)
  td <- td[o, , drop = FALSE]
  rownames(td) <- NULL
  sp <- split(seq_len(nrow(td)), td$id)
  for (ix in sp) {
    if (length(ix) > 1) {
      if (any(td$tstart[ix][-1] != td$tstop[ix][-length(ix)])) {
        .tde_stop("MS_INVALID_TIME_ORDER", "counting-process intervals for at least one stay are not contiguous and nonoverlapping.")
      }
      if (any(diff(td$exposure_td[ix]) < 0)) {
        .tde_stop("MS_UNSUPPORTED_EXPOSURE_PATH", "This module requires one irreversible 0-to-1 exposure onset; recurrent or reversible exposure was detected.")
      }
    }
    if (sum(td$death[ix]) + sum(td$discharge[ix]) > 1) {
      .tde_stop("MS_INVALID_MULTISTATE_TOPOLOGY", "The event history does not support the requested multi-state topology: a stay carries more than one terminal event.")
    }
  }
  attr(td, "interval_hash") <- .tde_hash(list(id = td$id, a = td$tstart, b = td$tstop, e = td$exposure_td))
  td
}

# ============================================================================
# 3. Cause-specific time-dependent Cox and the signature naive contrast
# ============================================================================

.tde_rhs <- function(terms_vec) {
  if (!length(terms_vec)) return("1")
  paste(terms_vec, collapse = " + ")
}

.tde_events_per_df <- function(fit, n_events) {
  df <- length(stats::coef(fit))
  if (!is.finite(df) || df < 1) return(NA_real_)
  n_events / df
}

.tde_coef_row <- function(fit, term, alpha = 0.05) {
  sm <- summary(fit)
  cf <- sm$coefficients
  if (!term %in% rownames(cf)) return(NULL)
  se_col <- if ("robust se" %in% colnames(cf)) "robust se" else "se(coef)"
  b <- unname(cf[term, "coef"]); se <- unname(cf[term, se_col])
  z <- stats::qnorm(1 - alpha / 2)
  p_col <- if ("Pr(>|z|)" %in% colnames(cf)) "Pr(>|z|)" else colnames(cf)[ncol(cf)]
  list(beta = b, se = se, hr = exp(b), lo = exp(b - z * se), hi = exp(b + z * se),
       p = unname(cf[term, p_col]))
}

#' Design terms that are neither the exposure nor part of the declared
#' adjustment set: currently the day-0 (prevalent) indicator. It enters both
#' the time-dependent and the naive right-hand side, or neither, so MUST-6's
#' "identical adjustment" requirement still holds.
tde_design_terms <- function(base, day0_policy = "baseline") {
  if (identical(day0_policy, "exclude")) return(character(0))
  if (!"prevalent_exposure" %in% names(base)) return(character(0))
  if (length(unique(base$prevalent_exposure)) < 2L) return(character(0))
  "prevalent_exposure"
}

#' Cause-specific counting-process Cox fit for one endpoint.
tde_fit_td_cox <- function(td_long, endpoint, covariates, alpha = 0.05,
                           design_terms = character(0)) {
  rhs <- .tde_rhs(c("exposure_td", design_terms, covariates))
  fml <- stats::as.formula(sprintf("survival::Surv(tstart, tstop, %s) ~ %s", endpoint, rhs))
  fit <- tryCatch(
    survival::coxph(fml, data = td_long, id = td_long$id, ties = "efron",
                    x = TRUE, model = TRUE, robust = TRUE),
    error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, error = conditionMessage(fit)))
  row <- .tde_coef_row(fit, "exposure_td", alpha)
  extra <- lapply(stats::setNames(design_terms, design_terms),
                  function(v) .tde_coef_row(fit, v, alpha))
  list(ok = TRUE, fit = fit, row = row, design_rows = extra,
       formula = paste(deparse(fml), collapse = " "),
       n_ids = length(unique(td_long$id)), n_events = sum(td_long[[endpoint]]),
       events_per_df = .tde_events_per_df(fit, sum(td_long[[endpoint]])),
       hash = .tde_hash(list(f = deparse(fml), n = nrow(td_long), e = sum(td_long[[endpoint]]))))
}

#' The deliberately naive comparator: eventual ("ever") exposure as a baseline
#' covariate on the IDENTICAL cohort, endpoint, covariate set and adjustment
#' status (MUST-6). This exists to be shown as wrong, never as an alternative.
tde_fit_naive_cox <- function(base, endpoint, covariates, alpha = 0.05,
                              design_terms = character(0)) {
  rhs <- .tde_rhs(c("ever_exposed", design_terms, covariates))
  fml <- stats::as.formula(sprintf("survival::Surv(t_exit, %s) ~ %s", endpoint, rhs))
  fit <- tryCatch(survival::coxph(fml, data = base, ties = "efron", x = TRUE, model = TRUE),
                  error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, error = conditionMessage(fit)))
  row <- .tde_coef_row(fit, "ever_exposed", alpha)
  extra <- lapply(stats::setNames(design_terms, design_terms),
                  function(v) .tde_coef_row(fit, v, alpha))
  list(ok = TRUE, fit = fit, row = row, design_rows = extra,
       formula = paste(deparse(fml), collapse = " "),
       n_ids = nrow(base), n_events = sum(base[[endpoint]]),
       events_per_df = .tde_events_per_df(fit, sum(base[[endpoint]])),
       hash = .tde_hash(list(f = deparse(fml), n = nrow(base), e = sum(base[[endpoint]]))))
}

#' Deterministic bias-direction label (MUST-7). Descriptive only.
#' MUST-7 label set: downward, upward, toward null, away from null, direction
#' reversal. RULING-10: "toward/away from null" is used only when both HRs lie
#' on the same side of 1 (spec sec 7.2); when one of them sits on the null
#' itself, no toward/away statement is possible, so the label falls back to the
#' plain direction of the shift on the HR scale -- "downward" when the naive
#' estimate lies below the time-dependent one, "upward" when it lies above.
tde_bias_direction <- function(naive_hr, td_hr) {
  if (!is.finite(naive_hr) || !is.finite(td_hr) || naive_hr <= 0 || td_hr <= 0) return("not estimable")
  at_null <- abs(naive_hr - 1) < 1e-8 || abs(td_hr - 1) < 1e-8
  if (at_null) {
    if (abs(naive_hr - td_hr) < 1e-12) return("no shift")
    return(if (naive_hr < td_hr) "downward" else "upward")
  }
  same_side <- (naive_hr - 1) * (td_hr - 1) > 0
  if (!same_side) return("direction reversal")
  d_naive <- abs(log(naive_hr)); d_td <- abs(log(td_hr))
  if (abs(d_naive - d_td) < 1e-8) return("no shift")
  if (d_naive < d_td) "toward null" else "away from null"
}

#' Grammatical prose form of the MUST-7 label. The label itself is what the
#' table and the CSV carry verbatim; this is only how it reads in a sentence.
tde_bias_phrase <- function(label) {
  switch(label,
         "toward null" = "a shift toward the null",
         "away from null" = "a shift away from the null",
         "downward" = "a downward shift",
         "upward" = "an upward shift",
         "direction reversal" = "a direction reversal",
         "no shift" = "no shift",
         "not estimable" = "not estimable",
         label)
}

tde_signature_row <- function(endpoint_label, exposure_label, naive, td) {
  nh <- naive$row$hr; th <- td$row$hr
  data.frame(
    endpoint = endpoint_label, exposure = exposure_label,
    n = td$n_ids, n_events = td$n_events,
    naive_hr = nh, naive_lo = naive$row$lo, naive_hi = naive$row$hi, naive_p = naive$row$p,
    td_hr = th, td_lo = td$row$lo, td_hi = td$row$hi, td_p = td$row$p,
    hr_ratio = nh / th, log_hr_shift = log(nh) - log(th),
    bias_direction = tde_bias_direction(nh, th),
    naive_model_hash = naive$hash, td_model_hash = td$hash,
    stringsAsFactors = FALSE)
}

#' TD-09: the naive/TD pair must be built on identical patients, endpoint,
#' covariates and adjustment status.
tde_check_cohort_alignment <- function(base, td_long, covariates, qc) {
  ids_base <- sort(unique(base$id)); ids_td <- sort(unique(td_long$id))
  ok <- identical(ids_base, ids_td)
  if (!ok) {
    msg <- "The naive-versus-time-dependent contrast must use identical patients, endpoint, covariates, and adjustment."
    tde_qc_add(qc, "TD-09", "STOP", TRUE, msg, "Run stopped.", "MS_MODEL_COHORT_MISMATCH")
    .tde_stop("MS_MODEL_COHORT_MISMATCH", msg)
  }
  tde_qc_add(qc, "TD-09", "INFO", FALSE,
             sprintf("The naive and time-dependent models share the same %d patients, the same endpoint, the same %d covariate term(s), and the same adjustment status.",
                     length(ids_base), length(covariates)),
             "Contrast direction is recorded in the signature table.")
  invisible(TRUE)
}

#' TD-07 / TD-08 estimability and sparse-event guardrails for one endpoint.
tde_check_estimability <- function(td_long, base, endpoint, endpoint_label, fitres, qc, code_suffix = "") {
  n_ev <- sum(td_long[[endpoint]])
  exposed_ev <- sum(td_long[[endpoint]] == 1 & td_long$exposure_td == 1)
  unexposed_ev <- sum(td_long[[endpoint]] == 1 & td_long$exposure_td == 0)
  bad <- (exposed_ev == 0 || unexposed_ev == 0) ||
    isFALSE(fitres$ok) ||
    (isTRUE(fitres$ok) && (!is.finite(fitres$row$beta) || !is.finite(fitres$row$se) || fitres$row$se > 20))
  if (bad) {
    msg <- sprintf("The %s model is not estimable because exposed and unexposed risk sets do not overlap at target events.", endpoint_label)
    tde_qc_add(qc, paste0("TD-07", code_suffix), "STOP", TRUE, msg, "This endpoint's branch is refused.", "MS_NO_RISKSET_OVERLAP")
    return(FALSE)
  }
  tde_qc_add(qc, paste0("TD-07", code_suffix), "STOP", FALSE,
             sprintf("The %s model is estimable: %d event(s) occurred while exposed and %d while unexposed.",
                     endpoint_label, exposed_ev, unexposed_ev), "No action required.")
  epd <- fitres$events_per_df
  min_cell <- min(exposed_ev, unexposed_ev)
  if (is.finite(epd) && (epd < 10 || min_cell < 5)) {
    tde_qc_add(qc, paste0("TD-08", code_suffix), "WARN", TRUE,
               sprintf("The %s model has %.1f events per coefficient; estimates may be unstable.", endpoint_label, epd),
               sprintf("Counts retained: %d event(s) while exposed, %d while unexposed. Wide confidence intervals are reported as computed.",
                       exposed_ev, unexposed_ev), "MS_SPARSE_EVENTS")
  } else {
    tde_qc_add(qc, paste0("TD-08", code_suffix), "WARN", FALSE,
               sprintf("The %s model has %.1f events per coefficient, at or above the 10-per-coefficient threshold, with %d event(s) while exposed and %d while unexposed.",
                       endpoint_label, epd %||% NA_real_, exposed_ev, unexposed_ev),
               "No action required.", "MS_SPARSE_EVENTS")
  }
  TRUE
}

#' TD-10: scaled Schoenfeld proportional-hazards diagnostic.
tde_ph_diagnostics <- function(fits, alpha, qc) {
  rows <- list(); flagged <- character(0)
  for (nm in names(fits)) {
    f <- fits[[nm]]
    if (!isTRUE(f$ok)) next
    z <- tryCatch(survival::cox.zph(f$fit), error = function(e) NULL)
    if (is.null(z)) next
    tb <- as.data.frame(z$table)
    tb$term <- rownames(z$table)
    tb$model <- nm
    rows[[nm]] <- tb[, c("model", "term", "chisq", "df", "p")]
    hit <- tb$term[is.finite(tb$p) & tb$p < alpha]
    if (length(hit)) flagged <- c(flagged, sprintf("%s (%s)", hit, nm))
  }
  tbl <- if (length(rows)) do.call(rbind, rows) else NULL
  if (!is.null(tbl)) rownames(tbl) <- NULL
  if (length(flagged)) {
    pmin_val <- min(tbl$p[is.finite(tbl$p)], na.rm = TRUE)
    tde_qc_add(qc, "TD-10", "WARN", TRUE,
               sprintf("The proportional-hazards diagnostic is flagged for %s (P %s); interpret the average HR with caution.",
                       paste(flagged, collapse = "; "), tde_fmt_p_bare(pmin_val)),
               "The exposure value changes over follow-up; this diagnostic concerns the constancy of its coefficient, which is a different question.",
               "MS_PH_VIOLATION")
  } else {
    tde_qc_add(qc, "TD-10", "WARN", FALSE,
               "The proportional-hazards diagnostic is not flagged for any modelled term; the average HR may be interpreted as usual.",
               "No action required.", "MS_PH_VIOLATION")
  }
  tbl
}

tde_fmt_p_bare <- function(p) {
  if (!is.finite(p)) return("not estimable")
  if (p < 0.001) return("< 0.001")
  if (p > 0.99) return("> 0.99")
  sprintf("= %.3f", p)
}

# ============================================================================
# 4. Fine-Gray time-dependent sensitivity (opt-in, MUST-8 / TD-11)
# ============================================================================

tde_finegray_sensitivity <- function(td_long, covariates, etype = "death", alpha = 0.05, qc = NULL,
                                     design_terms = character(0)) {
  td <- td_long
  # Censoring must be the FIRST factor level for finegray() (spec sec 10).
  td$fg_event <- factor(ifelse(td$death == 1L, "death",
                        ifelse(td$discharge == 1L, "discharge", "censor")),
                        levels = c("censor", "death", "discharge"))
  rhs <- .tde_rhs(c("exposure_td", design_terms, covariates, "id"))
  fml <- stats::as.formula(sprintf("survival::Surv(tstart, tstop, fg_event) ~ %s", rhs))
  fg <- tryCatch(survival::finegray(fml, data = td, id = id, etype = etype), error = function(e) e)
  if (inherits(fg, "error")) {
    return(list(ok = FALSE, error = conditionMessage(fg)))
  }
  rhs2 <- .tde_rhs(c("exposure_td", design_terms, covariates))
  fml2 <- stats::as.formula(sprintf("survival::Surv(fgstart, fgstop, fgstatus) ~ %s", rhs2))
  fit <- tryCatch(survival::coxph(fml2, data = fg, weights = fg$fgwt, cluster = fg$id, robust = TRUE),
                  error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, error = conditionMessage(fit)))
  row <- .tde_coef_row(fit, "exposure_td", alpha)
  list(ok = TRUE, fit = fit, row = row, n_expanded_rows = nrow(fg),
       formula = paste(deparse(fml2), collapse = " "),
       weight_min = min(fg$fgwt), weight_max = max(fg$fgwt),
       hash = .tde_hash(list(f = deparse(fml2), n = nrow(fg))))
}

# ============================================================================
# 5. Landmark sensitivity (MUST-9 / TD-12)
# ============================================================================

#' Machine slug for a landmark time. Stripping every non-digit made
#' landmark 1.4 and landmark 14 collide on "14" (gate minor 6); the decimal
#' point becomes "p" instead, so 1.4 -> "1p4" and 14 -> "14".
tde_landmark_slug <- function(x) {
  s <- format(x, trim = TRUE, scientific = FALSE)
  s <- gsub("[^0-9.]", "", s)
  gsub(".", "p", s, fixed = TRUE)
}

tde_landmark_grid <- function(base, requested, time_unit, resolution) {
  onset <- base$t_onset[base$exposure_class == "incident"]
  onset <- onset[is.finite(onset)]
  if (!identical(requested, "auto")) {
    v <- sort(unique(.tde_num(strsplit(requested, ",", fixed = TRUE)[[1]])))
    return(list(times = v[is.finite(v) & v > 0], source = "prespecified"))
  }
  if (!length(onset)) return(list(times = numeric(0), source = "data-driven"))
  q <- unname(stats::quantile(onset, probs = c(0.25, 0.5, 0.75), type = 7, na.rm = TRUE))
  q <- round(q / resolution) * resolution
  q <- sort(unique(q[is.finite(q) & q > 0]))
  list(times = utils::head(q, 3L), source = "data-driven")
}

tde_landmark_one <- function(base, L, endpoint, endpoint_label, covariates, horizon, alpha = 0.05) {
  elig <- base[base$t_exit > L & base$exposure_class != "prevalent", , drop = FALSE]
  if (!nrow(elig)) return(list(ok = FALSE, reason = "no eligible patients", n = 0L))
  elig$lm_exposed <- as.integer(is.finite(elig$t_onset) & elig$t_onset <= L)
  elig$lm_time <- pmin(elig$t_exit, horizon) - L
  keep_ev <- elig$t_exit <= horizon
  elig$lm_event <- as.integer(elig[[endpoint]] == 1L & keep_ev)
  n_exp <- sum(elig$lm_exposed == 1L); n_unexp <- sum(elig$lm_exposed == 0L)
  ev_exp <- sum(elig$lm_event == 1L & elig$lm_exposed == 1L)
  ev_unexp <- sum(elig$lm_event == 1L & elig$lm_exposed == 0L)
  support <- nrow(elig) >= 10 && n_exp >= 5 && n_unexp >= 5 && ev_exp >= 1 && ev_unexp >= 1
  if (!support) {
    return(list(ok = FALSE, reason = "eligible risk set does not support the requested comparison",
                n = nrow(elig), n_exposed = n_exp, n_unexposed = n_unexp,
                events_exposed = ev_exp, events_unexposed = ev_unexp))
  }
  rhs <- .tde_rhs(c("lm_exposed", covariates))
  fml <- stats::as.formula(sprintf("survival::Surv(lm_time, lm_event) ~ %s", rhs))
  fit <- tryCatch(survival::coxph(fml, data = elig, ties = "efron"), error = function(e) e)
  if (inherits(fit, "error")) {
    return(list(ok = FALSE, reason = "model not estimable", n = nrow(elig),
                n_exposed = n_exp, n_unexposed = n_unexp,
                events_exposed = ev_exp, events_unexposed = ev_unexp))
  }
  row <- .tde_coef_row(fit, "lm_exposed", alpha)
  if (is.null(row) || !is.finite(row$se) || row$se > 20) {
    return(list(ok = FALSE, reason = "model not estimable", n = nrow(elig),
                n_exposed = n_exp, n_unexposed = n_unexp,
                events_exposed = ev_exp, events_unexposed = ev_unexp))
  }
  list(ok = TRUE, landmark = L, endpoint = endpoint_label, n = nrow(elig),
       n_exposed = n_exp, n_unexposed = n_unexp,
       events_exposed = ev_exp, events_unexposed = ev_unexp,
       formula = paste(deparse(fml), collapse = " "),
       hr = row$hr, lo = row$lo, hi = row$hi, p = row$p, fit = fit,
       risk_exposed = ev_exp / max(1L, n_exp), risk_unexposed = ev_unexp / max(1L, n_unexp))
}

tde_landmark_route <- function(base, endpoints, covariates, grid, horizon, primary, alpha, qc) {
  rows <- list(); notes <- character(0); supported <- numeric(0)
  for (L in grid$times) {
    for (ep in names(endpoints)) {
      r <- tde_landmark_one(base, L, ep, endpoints[[ep]], covariates, horizon, alpha)
      if (isTRUE(r$ok)) {
        supported <- unique(c(supported, L))
        rows[[length(rows) + 1]] <- data.frame(
          landmark = L, endpoint = endpoints[[ep]], endpoint_key = ep,
          n_eligible = r$n, n_exposed = r$n_exposed, n_unexposed = r$n_unexposed,
          events_exposed = r$events_exposed, events_unexposed = r$events_unexposed,
          hr = r$hr, ci_low = r$lo, ci_high = r$hi, p_value = r$p,
          risk_exposed = r$risk_exposed, risk_unexposed = r$risk_unexposed,
          supported = TRUE, support_note = "supported",
          model_formula = r$formula, stringsAsFactors = FALSE)
      } else {
        notes <- c(notes, sprintf("Landmark %s was omitted because its eligible risk set does not support the requested comparison.",
                                  format(L)))
        rows[[length(rows) + 1]] <- data.frame(
          landmark = L, endpoint = endpoints[[ep]], endpoint_key = ep,
          n_eligible = r$n %||% NA_integer_, n_exposed = r$n_exposed %||% NA_integer_,
          n_unexposed = r$n_unexposed %||% NA_integer_,
          events_exposed = r$events_exposed %||% NA_integer_,
          events_unexposed = r$events_unexposed %||% NA_integer_,
          hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
          risk_exposed = NA_real_, risk_unexposed = NA_real_,
          supported = FALSE, support_note = r$reason,
          model_formula = NA_character_, stringsAsFactors = FALSE)
      }
    }
  }
  tbl <- if (length(rows)) do.call(rbind, rows) else NULL
  if (is.null(tbl) || !any(tbl$supported)) {
    msg <- if (length(notes)) paste(unique(notes), collapse = " ") else
      "Landmark analysis was omitted because no candidate landmark's eligible risk set supports the requested comparison."
    tde_qc_add(qc, "TD-12", "STOP", TRUE, msg, "The landmark branch is refused.", "MS_LANDMARK_UNSUPPORTED")
    return(list(ok = FALSE, table = tbl, primary = NA_real_, primary_status = "not applicable"))
  }
  if (length(notes)) {
    tde_qc_add(qc, "TD-12", "WARN", TRUE, paste(unique(notes), collapse = " "),
               sprintf("%d of %d candidate landmark-endpoint combinations were retained.",
                       sum(tbl$supported), nrow(tbl)))
  } else {
    tde_qc_add(qc, "TD-12", "WARN", FALSE,
               sprintf("Every candidate landmark (%s) has an eligible risk set that supports the requested comparison.",
                       paste(format(grid$times), collapse = ", ")), "No action required.")
  }
  prim <- if (!is.null(primary) && is.finite(primary) && primary %in% supported) primary else
    stats::median(supported)
  prim <- supported[which.min(abs(supported - prim))]
  status <- if (!is.null(primary) && is.finite(primary) && primary %in% supported) "prespecified" else "data-driven"
  list(ok = TRUE, table = tbl, primary = prim, primary_status = status,
       supported = supported, source = grid$source)
}

# ============================================================================
# 6. Risk-set (sequential-stratification) matching (MUST-10/11 / TD-13)
# ============================================================================

#' Build the stacked risk sets and the onset-risk score (RULING-4), then match
#' each newly exposed patient inside its own risk set.
tde_riskset_match <- function(base, covariates, ratio = 1L, caliper = 0.2, seed = 1L,
                              control_later_exposure = "censor", qc = NULL, labels = NULL,
                              partial_estimand = FALSE) {
  inc <- base[base$exposure_class == "incident", , drop = FALSE]
  if (!nrow(inc)) {
    if (!is.null(qc)) tde_qc_add(qc, "TD-13", "STOP", TRUE,
      "Risk-set matching failed for 0 exposure times or retained imbalance in 0 covariates: no incident exposure onset is available to match.",
      "The matching branch is refused.", "MS_MATCHING_NO_OVERLAP")
    return(list(ok = FALSE, reason = "no incident exposure onset"))
  }
  onset_times <- sort(unique(inc$t_onset))

  # ---- stacked risk sets --------------------------------------------------
  stack <- list()
  for (tj in onset_times) {
    at_risk <- base[base$t_exit > tj & base$exposure_class != "prevalent" &
                    (is.na(base$t_onset) | base$t_onset >= tj), , drop = FALSE]
    if (!nrow(at_risk)) next
    at_risk$.tj <- tj
    at_risk$.onset_now <- as.integer(is.finite(at_risk$t_onset) & abs(at_risk$t_onset - tj) < 1e-9)
    stack[[length(stack) + 1]] <- at_risk
  }
  if (!length(stack)) {
    if (!is.null(qc)) tde_qc_add(qc, "TD-13", "STOP", TRUE,
      sprintf("Risk-set matching failed for %d exposure times or retained imbalance in 0 covariates.", length(onset_times)),
      "The matching branch is refused.", "MS_MATCHING_NO_OVERLAP")
    return(list(ok = FALSE, reason = "no eligible risk set"))
  }
  st <- do.call(rbind, stack)
  rhs <- .tde_rhs(c(covariates, "log(.tj)"))
  score_fit <- tryCatch(stats::glm(stats::as.formula(sprintf(".onset_now ~ %s", rhs)),
                                   data = st, family = stats::binomial()),
                        error = function(e) NULL)
  if (is.null(score_fit)) {
    score_fit <- tryCatch(stats::glm(.onset_now ~ log(.tj), data = st, family = stats::binomial()),
                          error = function(e) NULL)
  }
  st$.score <- if (is.null(score_fit)) 0 else as.numeric(stats::predict(score_fit, newdata = st, type = "link"))
  sd_score <- stats::sd(st$.score[is.finite(st$.score)])
  if (!is.finite(sd_score) || sd_score == 0) sd_score <- 1
  cal <- caliper * sd_score

  # ---- deterministic within-risk-set matching -----------------------------
  set.seed(seed)
  matched <- list(); n_failed <- 0L; realized <- numeric(0); set_i <- 0L
  pre_rows <- list(); post_rows <- list()
  for (tj in onset_times) {
    s <- st[abs(st$.tj - tj) < 1e-9, , drop = FALSE]
    treated <- s[s$.onset_now == 1L, , drop = FALSE]
    pool <- s[s$.onset_now == 0L, , drop = FALSE]
    pre_rows[[length(pre_rows) + 1]] <- list(treated = treated, pool = pool)
    if (!nrow(pool)) { n_failed <- n_failed + nrow(treated); next }
    used <- character(0)
    for (k in seq_len(nrow(treated))) {
      tr <- treated[k, , drop = FALSE]
      avail <- pool[!(pool$id %in% used), , drop = FALSE]
      if (!nrow(avail)) { n_failed <- n_failed + 1L; next }
      d <- abs(avail$.score - tr$.score)
      ord <- order(d, vapply(avail$id, function(z) sum(utils::head(strtoi(charToRaw(z), 16L), 16L)), numeric(1)), avail$id)
      pick <- ord[seq_len(min(ratio, length(ord)))]
      pick <- pick[d[pick] <= cal]
      if (!length(pick)) { n_failed <- n_failed + 1L; next }
      set_i <- set_i + 1L
      realized <- c(realized, d[pick])
      used <- c(used, avail$id[pick])
      ctl <- avail[pick, , drop = FALSE]
      matched[[length(matched) + 1]] <- data.frame(
        matched_set = set_i, onset_time = tj, id = c(tr$id, ctl$id),
        treated = c(1L, rep(0L, nrow(ctl))), score = c(tr$.score, ctl$.score),
        distance = c(0, d[pick]), stringsAsFactors = FALSE)
      post_rows[[length(post_rows) + 1]] <- list(treated = tr, control = ctl)
    }
  }
  if (!length(matched)) {
    if (!is.null(qc)) tde_qc_add(qc, "TD-13", "STOP", TRUE,
      sprintf("Risk-set matching failed for %d exposure times or retained imbalance in 0 covariates.", n_failed),
      "The matching branch is refused.", "MS_MATCHING_NO_OVERLAP")
    return(list(ok = FALSE, reason = "no treated onset could be matched", n_failed = n_failed))
  }
  ms <- do.call(rbind, matched)

  # ---- outcome data at origin t_j ----------------------------------------
  b <- base
  rownames(b) <- b$id
  ms$t_origin <- ms$onset_time
  ms$t_exit <- b[ms$id, "t_exit"]
  ms$death <- b[ms$id, "death"]
  ms$discharge <- b[ms$id, "discharge"]
  ms$own_onset <- b[ms$id, "t_onset"]
  # Primary analysis: a control who later becomes exposed is censored at that
  # exposure (spec sec 7.5 step 4).
  cens_at <- ifelse(ms$treated == 0L & is.finite(ms$own_onset) & ms$own_onset > ms$t_origin,
                    ms$own_onset, Inf)
  if (identical(control_later_exposure, "as-treated")) cens_at <- Inf
  ms$stop_time <- pmin(ms$t_exit, cens_at) - ms$t_origin
  censored_later <- ms$treated == 0L & is.finite(cens_at) & cens_at < ms$t_exit
  ms$death_m <- as.integer(ms$death == 1L & !censored_later)
  ms$discharge_m <- as.integer(ms$discharge == 1L & !censored_later)
  ms$exit_any <- b[ms$id, "exit_any"]
  ms$exit_any_m <- as.integer(ms$exit_any == 1L & !censored_later)
  for (v in covariates) ms[[v]] <- b[ms$id, v]
  ms <- ms[ms$stop_time > 0, , drop = FALSE]

  n_treated_matched <- length(unique(ms$matched_set))
  ctl_ids <- ms$id[ms$treated == 0L]
  reuse_n <- sum(duplicated(ctl_ids))

  smd <- tde_smd_table(pre_rows, post_rows, covariates)
  n_imbalanced <- sum(is.finite(smd$smd_post) & abs(smd$smd_post) > 0.10)
  # Spec sec 7.5: matching output is REFUSED when a mandatory treated exposure
  # time cannot be matched; a partial estimand is opt-in only and must relabel
  # the target population.
  if (n_failed > 0 && !isTRUE(partial_estimand)) {
    if (!is.null(qc)) {
      tde_qc_add(qc, "TD-13", "STOP", TRUE,
                 sprintf("Risk-set matching failed for %d exposure times or retained imbalance in %d covariates.",
                         n_failed, n_imbalanced),
                 sprintf("The matching branch is refused: %d of %d incident exposure onsets had no eligible control inside the caliper. Re-run with --matching-partial-estimand to accept the restricted target population, which is then labelled as such.",
                         n_failed, nrow(inc)),
                 "MS_MATCHING_NO_OVERLAP")
    }
    return(list(ok = FALSE, reason = "unmatched treated exposure times", n_failed = n_failed))
  }
  if (!is.null(qc)) {
    if (n_failed > 0 || n_imbalanced > 0) {
      tde_qc_add(qc, "TD-13", "WARN", TRUE,
                 sprintf("Risk-set matching failed for %d exposure times or retained imbalance in %d covariates.",
                         n_failed, n_imbalanced),
                 sprintf("Imbalanced field(s): %s. An absolute standardized mean difference above 0.10 is a warning, not proof of failure by itself.",
                         if (n_imbalanced)
                           paste(tde_labels_vec(labels, smd$variable[is.finite(smd$smd_post) & abs(smd$smd_post) > 0.10]),
                                 collapse = ", ")
                         else "none"),
                 "MS_MATCHING_NO_OVERLAP")
    } else {
      tde_qc_add(qc, "TD-13", "WARN", FALSE,
                 "Risk-set matching failed for 0 exposure times and retained imbalance in 0 covariates.",
                 "No action required.", "MS_MATCHING_NO_OVERLAP")
    }
  }
  list(ok = TRUE, matched = ms, n_eligible_treated = nrow(inc), n_matched_treated = n_treated_matched,
       n_failed = n_failed, partial_estimand = isTRUE(partial_estimand),
       unique_controls = length(unique(ctl_ids)), reuse_n = reuse_n,
       smd = smd, caliper_sd = caliper, caliper_raw = cal,
       realized_distance_max = if (length(realized)) max(realized) else NA_real_,
       max_smd_post = if (any(is.finite(smd$smd_post))) max(abs(smd$smd_post), na.rm = TRUE) else NA_real_,
       score_model = if (is.null(score_fit)) "not estimable" else paste(deparse(stats::formula(score_fit)), collapse = " "))
}

tde_smd_table <- function(pre_rows, post_rows, covariates) {
  # An unadjusted run has no covariates to balance; return the empty table with
  # the right columns rather than NULL (a real defect found here: downstream
  # code did abs(smd$smd_post) on NULL).
  if (!length(covariates)) {
    return(data.frame(variable = character(0), smd_pre = numeric(0),
                      smd_post = numeric(0), stringsAsFactors = FALSE))
  }
  gather <- function(rows, which_t) {
    out <- list()
    for (r in rows) {
      a <- if (which_t == "t") (r$treated %||% r$treated) else (r$pool %||% r$control)
      if (!is.null(a) && nrow(a)) out[[length(out) + 1]] <- a
    }
    if (!length(out)) return(NULL)
    do.call(rbind, out)
  }
  pre_t <- gather(pre_rows, "t"); pre_c <- gather(pre_rows, "c")
  post_t <- gather(post_rows, "t"); post_c <- gather(post_rows, "c")
  smd1 <- function(x, y) {
    if (is.factor(x) || is.character(x) || is.logical(x)) {
      lv <- sort(unique(c(as.character(x), as.character(y))))
      if (length(lv) < 2) return(0)
      px <- mean(as.character(x) == lv[1]); py <- mean(as.character(y) == lv[1])
      den <- sqrt((px * (1 - px) + py * (1 - py)) / 2)
      if (!is.finite(den) || den == 0) return(0)
      return((px - py) / den)
    }
    x <- as.numeric(x); y <- as.numeric(y)
    den <- sqrt((stats::var(x, na.rm = TRUE) + stats::var(y, na.rm = TRUE)) / 2)
    if (!is.finite(den) || den == 0) return(0)
    (mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE)) / den
  }
  rows <- lapply(covariates, function(v) {
    data.frame(variable = v,
               smd_pre = if (!is.null(pre_t) && !is.null(pre_c)) smd1(pre_t[[v]], pre_c[[v]]) else NA_real_,
               smd_post = if (!is.null(post_t) && !is.null(post_c)) smd1(post_t[[v]], post_c[[v]]) else NA_real_,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Pooled stratified cause-specific Cox over matched sets, with subject-
#' clustered robust variance (MUST-10).
tde_riskset_fit <- function(match_res, endpoint_col, covariates, alpha = 0.05) {
  ms <- match_res$matched
  if (is.null(ms) || !nrow(ms)) return(list(ok = FALSE))
  n_ev <- sum(ms[[endpoint_col]])
  # B11a: events are required in BOTH arms; the old "< 1" test could never be TRUE
  # once n_ev >= 1, so an arm-specific zero-event matched-set Cox was still fitted.
  if (n_ev < 1 || length(unique(ms$treated[ms[[endpoint_col]] == 1L])) < 2) return(list(ok = FALSE))
  fml <- stats::as.formula(sprintf("survival::Surv(stop_time, %s) ~ treated + survival::strata(matched_set)", endpoint_col))
  fit <- tryCatch(survival::coxph(fml, data = ms, cluster = ms$id, robust = TRUE, ties = "efron"),
                  error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, error = conditionMessage(fit)))
  row <- .tde_coef_row(fit, "treated", alpha)
  if (is.null(row) || !is.finite(row$se) || row$se > 20) return(list(ok = FALSE))
  list(ok = TRUE, fit = fit, row = row, n = nrow(ms), n_events = n_ev,
       formula = paste(deparse(fml), collapse = " "),
       hash = .tde_hash(list(f = deparse(fml), n = nrow(ms), e = n_ev)))
}
