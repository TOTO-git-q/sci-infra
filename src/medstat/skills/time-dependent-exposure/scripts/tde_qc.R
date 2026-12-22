# tde_qc.R -- the TD-01 .. TD-20 guardrail registry, the two release-gate
# checks (label leakage and output verification), and the QC renderer for the
# time-dependent-exposure module.
#
# Spec: research/phase3/P3-time-dependent-exposure.md section 5.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Most TD-* rules are recorded where they are decided (tde_core.R / tde_ms.R)
# through tde_qc_add(); this file owns the canonical rule order, the two
# checks that can only run once every artefact exists, and the renderer.

TDE_QC_CODES <- c("TD-01", "TD-02", "TD-03", "TD-04", "TD-05", "TD-06", "TD-07",
                  "TD-07d", "TD-08", "TD-08d", "TD-09", "TD-10", "TD-11", "TD-12",
                  "TD-13", "TD-14", "TD-14b", "TD-15", "TD-16", "TD-16b", "TD-16c",
                  "TD-17", "TD-17b", "TD-18", "TD-18b", "TD-19", "TD-20")

TDE_QC_TITLES <- c(
  "TD-01" = "Unique scalar index-stay identifier",
  "TD-02" = "Finite, strictly ordered follow-up times",
  "TD-03" = "Exposure onset inside observed follow-up",
  "TD-04" = "Day-0 (prevalent) exposure classification",
  "TD-05" = "Onset tied with the terminal event",
  "TD-06" = "Irreversible single 0-to-1 exposure path",
  "TD-07" = "Risk-set overlap, primary endpoint model",
  "TD-07d" = "Risk-set overlap, competing endpoint model",
  "TD-08" = "Events per coefficient, primary endpoint model",
  "TD-08d" = "Events per coefficient, competing endpoint model",
  "TD-09" = "Naive-versus-time-dependent cohort alignment",
  "TD-10" = "Proportional-hazards diagnostic",
  "TD-11" = "Time-dependent Fine-Gray eligibility and caveat",
  "TD-12" = "Landmark support",
  "TD-13" = "Risk-set matching support and balance",
  "TD-14" = "Multi-state topology and terminal-cause availability",
  "TD-14b" = "Terminal cause required by the PAF branch",
  "TD-15" = "cLOS horizon tail support",
  "TD-16" = "cLOS bootstrap stability",
  "TD-16b" = "Association PAF bootstrap stability",
  "TD-16c" = "Causal PAF bootstrap stability",
  "TD-17" = "Causal PAF assumptions gate",
  "TD-17b" = "Declared time-varying confounders have a measured history",
  "TD-18" = "Association PAF identifiability",
  "TD-18b" = "Causal PAF positivity and weight support",
  "TD-19" = "Reader-facing label coverage",
  "TD-20" = "Output verification")

# --------------------------------------------------------------- TD-11 ------
tde_check_finegray <- function(requested, irreversible, result, qc) {
  caveat <- paste("Time-dependent Fine-Gray is limited to an irreversible exposure and is a",
                  "subdistribution-hazard sensitivity without a cumulative-incidence intervention interpretation.")
  if (identical(requested, "off")) {
    tde_qc_add(qc, "TD-11", "INFO", FALSE, caveat,
               "Not requested: --finegray-td was off, which is the default.", "MS_FINEGRAY_INTERNAL_TD")
    return(invisible(NULL))
  }
  if (!isTRUE(irreversible)) {
    tde_qc_add(qc, "TD-11", "STOP", TRUE, caveat,
               "Refused: the requested exposure path is not irreversible.", "MS_FINEGRAY_INTERNAL_TD")
    .tde_stop("MS_FINEGRAY_INTERNAL_TD", caveat)
  }
  tde_qc_add(qc, "TD-11", "WARN", TRUE, caveat,
             if (isTRUE(result$ok))
               sprintf("Stamped on the Fine-Gray sensitivity output (%d expanded rows, weights %.3f to %.3f). It never replaces the cause-specific or Aalen-Johansen primary results.",
                       result$n_expanded_rows, result$weight_min, result$weight_max)
             else "The Fine-Gray sensitivity model did not fit; no subdistribution estimate is released.",
             "MS_FINEGRAY_INTERNAL_TD")
  invisible(NULL)
}

# --------------------------------------------------------------- TD-19 ------
#' Scan every reader-facing surface for raw input column names.
#' `protected` are the raw names that must not survive; `texts` is a named list
#' of character vectors (file path -> lines).
# Words that this module's OWN English templates use as ordinary prose
# ("at the recorded onset", "each incident exposure time", "still admitted").
# A column literally named one of these cannot be distinguished from the
# English word by a text scan, so it is exempt from the LEAK half of TD-19; the
# COVERAGE half (a label must still exist for it) always applies. Documented
# limitation, not an oversight -- see SKILL.md "Known limitations".
.TDE_PROSE_WORDS <- c("onset", "exposure", "exposed", "admission", "admitted", "entry",
                      "exit", "end", "start", "time", "times", "status", "state",
                      "states", "risk", "event", "events", "stay", "stays", "death",
                      "deaths", "discharge", "id", "landmark", "horizon", "censored")

#' The COVERAGE half of TD-19, split out so it can run before the output
#' directory exists. A missing label used to be discovered at the release gate,
#' after 19 publication artifacts had already been written to disk
#' (gate blocker 5); it is now decided before anything is created.
tde_check_label_coverage <- function(protected, labels, qc = NULL) {
  need <- protected[nzchar(protected)]
  covered <- need[need %in% names(labels) & nzchar(labels[need] %||% "")]
  missing <- setdiff(need, covered)
  dup <- names(labels)[duplicated(names(labels))]
  empty <- names(labels)[!nzchar(trimws(labels))]
  if (!length(missing) && !length(dup) && !length(empty)) return(invisible(TRUE))
  parts <- c(if (length(missing)) paste(missing, collapse = ", "),
             if (length(dup)) sprintf("duplicated: %s", paste(unique(dup), collapse = ", ")),
             if (length(empty)) sprintf("empty: %s", paste(empty, collapse = ", ")))
  msg <- sprintf("Reader-facing labels are missing for: %s.", paste(parts, collapse = "; "))
  if (!is.null(qc)) {
    tde_qc_add(qc, "TD-19", "STOP", TRUE, msg,
               "Run stopped before any artifact was written; supply --labels entries for every reader-facing variable and state name.",
               "MS_MISSING_LABEL")
  }
  .tde_stop("MS_MISSING_LABEL", msg)
}

tde_check_labels <- function(protected, labels, texts, qc) {
  need <- protected[nzchar(protected)]
  covered <- need[need %in% names(labels) & nzchar(labels[need] %||% "")]
  missing <- setdiff(need, covered)
  dup <- names(labels)[duplicated(names(labels))]
  empty <- names(labels)[!nzchar(trimws(labels))]
  leaked <- character(0)
  # Mask every label value before scanning: a raw column name is very often a
  # substring of its own label ("severity" inside "Illness severity score"),
  # and a naked grep would report the label itself as a leak (a real defect
  # found here). Longest labels first, so a label that contains another one is
  # removed as a whole.
  mask <- unname(labels)
  mask <- mask[nzchar(mask)]
  mask <- unique(mask[order(nchar(mask), decreasing = TRUE)])
  for (nm in names(texts)) {
    txt <- paste(texts[[nm]], collapse = "\n")
    for (m in mask) txt <- gsub(m, " [labelled] ", txt, fixed = TRUE)
    for (v in need) {
      # [[ ]] on a named character vector ERRORS on a missing key instead of
      # returning NULL, so %||% never runs (a real defect found here).
      lab <- if (v %in% names(labels)) unname(labels[[v]]) else ""
      if (identical(lab, v)) next   # the label IS the raw name; nothing to leak
      if (tolower(v) %in% .TDE_PROSE_WORDS) next
      # Escape every regex metacharacter in the raw column name. The class
      # starts with "]" so it reads literally -- a real defect found here:
      # a class containing an unescaped '{}' gave 'Invalid contents of {}'.
      esc <- gsub("([][(){}.*+?^$|\\\\])", "\\\\\\1", v)
      if (grepl(sprintf("\\b%s\\b", esc), txt, perl = TRUE)) {
        leaked <- c(leaked, sprintf("%s in %s", v, nm))
      }
    }
  }
  bad <- length(missing) || length(dup) || length(empty) || length(leaked)
  if (bad) {
    parts <- c(if (length(missing)) paste(missing, collapse = ", "),
               if (length(dup)) sprintf("duplicated: %s", paste(unique(dup), collapse = ", ")),
               if (length(empty)) sprintf("empty: %s", paste(empty, collapse = ", ")),
               if (length(leaked)) sprintf("raw name survived in reader-facing text: %s",
                                           paste(unique(leaked), collapse = "; ")))
    msg <- sprintf("Reader-facing labels are missing for: %s.", paste(parts, collapse = "; "))
    tde_qc_add(qc, "TD-19", "STOP", TRUE, msg,
               "Publication artifacts are removed and QC and provenance are retained; supply --labels entries for every reader-facing variable and state name.",
               "MS_MISSING_LABEL")
    .tde_stop("MS_MISSING_LABEL", msg)
  }
  tde_qc_add(qc, "TD-19", "STOP", FALSE,
             sprintf("Reader-facing labels are present for all %d declared variable(s), and no raw input name survives in any Markdown, draft, or plot-text surface (%d surface(s) scanned).",
                     length(need), length(texts)),
             "No action required.", "MS_MISSING_LABEL")
  invisible(TRUE)
}

# --------------------------------------------------------------- TD-20 ------
#' Output verification: every declared figure rendered to a nonempty file, no
#' stray Rplots.pdf anywhere, and every rendered number agrees with the stored
#' results object.
tde_check_outputs <- function(outdir, figures, cross_checks, qc, cwd = getwd()) {
  problems <- character(0)
  for (f in figures) {
    if (!file.exists(f)) { problems <- c(problems, sprintf("%s: the figure was not written", basename(f))); next }
    if (file.info(f)$size <= 0) problems <- c(problems, sprintf("%s: the figure file is empty", basename(f)))
  }
  strays <- c(file.path(cwd, "Rplots.pdf"), file.path(outdir, "Rplots.pdf"),
              list.files(outdir, pattern = "^Rplots\\.pdf$", recursive = TRUE, full.names = TRUE))
  strays <- unique(strays[file.exists(strays)])
  if (length(strays)) problems <- c(problems, sprintf("Rplots.pdf: a default graphics device leaked to %s",
                                                      paste(strays, collapse = ", ")))
  for (nm in names(cross_checks)) {
    cc <- cross_checks[[nm]]
    if (!isTRUE(cc$ok)) problems <- c(problems, sprintf("%s: %s", nm, cc$reason))
  }
  if (length(problems)) {
    msg <- sprintf("Output verification failed for %s: %s.",
                   sub(":.*$", "", problems[1]), sub("^[^:]*: ", "", problems[1]))
    tde_qc_add(qc, "TD-20", "STOP", TRUE, msg,
               sprintf("All %d finding(s): %s. Partial publication artefacts are removed; QC and provenance are retained.",
                       length(problems), paste(problems, collapse = "; ")),
               if (any(grepl("figure", problems))) "MS_FIGURE_RENDER_FAILED" else "MS_OUTPUT_INCONSISTENT")
    return(list(ok = FALSE, problems = problems))
  }
  tde_qc_add(qc, "TD-20", "STOP", FALSE,
             sprintf("Output verification passed for all %d figure(s) and %d value cross-check(s): every rendered number matches the stored results object, model hashes agree, and no Rplots.pdf was produced.",
                     length(figures), length(cross_checks)),
             "No action required.", "MS_OUTPUT_INCONSISTENT")
  list(ok = TRUE, problems = character(0))
}

#' Helper for building a TD-20 cross-check entry.
tde_cross_check <- function(label, rendered, stored, tol = 5e-3) {
  r <- suppressWarnings(as.numeric(rendered)); s <- suppressWarnings(as.numeric(stored))
  if (length(r) != length(s)) return(list(ok = FALSE, reason = sprintf("%s has %d rendered value(s) but %d stored value(s)", label, length(r), length(s))))
  bad <- which(is.finite(s) & (!is.finite(r) | abs(r - s) > tol * pmax(1, abs(s))))
  if (length(bad)) {
    return(list(ok = FALSE, reason = sprintf("%s disagrees with the stored result at position %d (rendered %s, stored %s)",
                                             label, bad[1], format(r[bad[1]]), format(s[bad[1]]))))
  }
  list(ok = TRUE, reason = "")
}

# ------------------------------------------------------------- rendering ----
tde_render_qc_md <- function(tbl, prefix) {
  lines <- c("# QC guardrail report (TD-01 .. TD-20)", "",
             "Source: research/phase3/P3-time-dependent-exposure.md section 5.",
             "Severity is STOP (typed refusal), WARN, or INFO. A STOP row shown as `pass` means the",
             "condition was checked and did not hold.", "")
  trig <- tbl[tbl$triggered, , drop = FALSE]
  lines <- c(lines, sprintf("**%d of %d guardrails triggered in this run.**", nrow(trig), nrow(tbl)), "")
  if (nrow(trig)) {
    lines <- c(lines, "## Triggered", "")
    for (i in seq_len(nrow(trig))) {
      ttl <- unname(TDE_QC_TITLES[trig$code[i]]) %||% trig$code[i]
      typed <- if (!is.na(trig$typed_error[i]) && nzchar(trig$typed_error[i]))
        sprintf(" [`%s`]", trig$typed_error[i]) else ""
      lines <- c(lines, sprintf("- **%s %s** (%s)%s: %s", trig$code[i], ttl, trig$severity[i], typed, trig$message[i]),
                 if (nzchar(trig$action[i])) sprintf("  - Action: %s", trig$action[i]) else NULL)
    }
    lines <- c(lines, "")
  }
  lines <- c(lines, "## Full register", "")
  for (i in seq_len(nrow(tbl))) {
    ttl <- unname(TDE_QC_TITLES[tbl$code[i]]) %||% tbl$code[i]
    mark <- if (tbl$triggered[i]) "TRIGGERED" else "pass"
    lines <- c(lines, sprintf("- [%s] **%s %s** (%s): %s", mark, tbl$code[i], ttl, tbl$severity[i], tbl$message[i]),
               if (nzchar(tbl$action[i])) sprintf("  - Action: %s", tbl$action[i]) else NULL)
  }
  c(lines, "")
}
