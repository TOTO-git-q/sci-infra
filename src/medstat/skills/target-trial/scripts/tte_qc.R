# tte_qc.R -- the TT-01 .. TT-32 guardrail ledger from
# research/phase3/P3-target-trial.md section 7.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# The registry below is the single source of truth for qc_id, severity, the
# typed MS_* condition, the trigger description, the exact public English
# message, the evidence artifact, and the fireable fixture. Both the QC ledger
# and the thrown condition read their message from tte_core.R's TT_MESSAGES, so
# the two can never drift apart.
#
# Runtime model: a run creates one ledger with every row at NOT_APPLICABLE and
# marks rows PASS / WARN / FAIL as the pipeline reaches them. A typed condition
# escaping the pipeline marks its own row FAIL and leaves every rule the run
# never reached at NOT_APPLICABLE -- an unevaluated rule is never silently
# reported as passing.

TT_QC_REGISTRY <- local({
  r <- function(id, severity, cond, trigger, fixture, evidence) {
    data.frame(qc_id = id, severity = severity, typed_condition = cond,
               trigger = trigger, fixture = fixture, evidence_artifact = evidence,
               stringsAsFactors = FALSE)
  }
  do.call(rbind, list(
    r("TT-01", "FAIL", "MS_MISSING_PROTOCOL", "Protocol path absent or unreadable",
      "Omit --protocol.", "qc/qc_summary.md"),
    r("TT-02", "FAIL", "MS_INVALID_PROTOCOL", "Component missing, duplicate, blank, or unknown",
      "Delete the outcome row.", "tables/protocol_mapping.csv"),
    r("TT-03", "FAIL", "MS_NONEXECUTABLE_STRATEGY", "Strategy lacks numeric bounds, unit, or rule",
      "Label the strategy only 'early treatment'.", "tables/protocol_mapping.csv"),
    r("TT-04", "FAIL", "MS_TIME_ZERO_MISMATCH", "Eligibility, assignment, and follow-up time zeros differ",
      "Set eligibility day -1 and assignment day 0.", "tables/protocol_mapping.csv"),
    r("TT-05", "FAIL", "MS_MISSING_LABEL", "Required data role label absent or repeated",
      "Remove the outcome label.", "provenance/config_normalized.yml"),
    r("TT-06", "FAIL", "MS_INVALID_TIME_ORDER", "Duplicate, overlapping, or nonincreasing intervals",
      "Duplicate one id-day row.", "tables/cohort_flow.csv"),
    r("TT-07", "FAIL", "MS_INVALID_EVENT_ORDER", "Post-event row, outcome before time zero, or unresolved tie",
      "Add a row after death.", "tables/cohort_flow.csv"),
    r("TT-08", "FAIL", "MS_INVALID_TREATMENT", "Missing or unsupported treatment value",
      "Insert treatment value 2 in binary data.", "tables/cohort_flow.csv"),
    r("TT-09", "FAIL", "MS_WRONG_MODULE_BASELINE", "Baseline-only exposure sent here",
      "One decision time and no treatment change.", "qc/qc_summary.md"),
    r("TT-10", "FAIL", "MS_TOO_FEW_DECISIONS", "MSM requested with fewer than two decision times",
      "Retain day 0 only with route: msm.", "qc/qc_summary.md"),
    r("TT-11", "FAIL", "MS_POSITIVITY_VIOLATION", "Treatment level absent in a fitted risk set",
      "Make all treatment 1 on day 2.", "tables/probability_summary.csv"),
    r("TT-12", "WARN", "MS_NEAR_POSITIVITY", "Realized probability below 0.01 or above 0.99",
      "Deterministic near-separation fixture.", "tables/probability_summary.csv"),
    r("TT-13", "FAIL", "MS_WEIGHT_FAILURE", "Denominator probability below 0.001, separation, or nonfinite weight",
      "Perfect separation fixture.", "tables/weight_summary.csv"),
    r("TT-14", "WARN", "MS_EXTREME_WEIGHTS", "Raw maximum weight above 20 or more than 5 percent truncated",
      "Inject a rare supported treatment pattern.", "tables/weight_summary.csv"),
    r("TT-15", "FAIL", "MS_LOW_EFFECTIVE_SAMPLE", "Kish ESS below max(20, 10 percent of subjects)",
      "One dominant finite weight.", "tables/weight_summary.csv"),
    r("TT-16", "WARN", "MS_RESIDUAL_IMBALANCE", "Any post-weight absolute SMD above 0.10",
      "Omit a strong confounder from the denominator formula.", "tables/balance_by_time.csv"),
    r("TT-17", "FAIL", "MS_MISSING_GRACE", "CCW initiation window has missing grace value or unit",
      "Blank grace_value.", "provenance/config_normalized.yml"),
    r("TT-18", "FAIL", "MS_FUTURE_INFORMATION", "Dynamic rule references future or outcome data",
      "Rule references next-day severity.", "provenance/config_normalized.yml"),
    r("TT-19", "FAIL", "MS_UNDEFINED_COMPETING_EVENT", "Competing event present but unmapped",
      "Discharge event with blank mapping.", "tables/protocol_mapping.csv"),
    r("TT-20", "FAIL", "MS_INSUFFICIENT_EVENTS", "Events below 10 or below 3 per strategy (FAIL); total 10-19 (WARN)",
      "Retain 8 events; separate 15-event warning fixture.", "tables/effect_estimates.csv"),
    r("TT-21", "FAIL", "MS_TOO_FEW_BOOTSTRAPS", "Fewer than 500 bootstrap replicates requested for production",
      "Set bootstrap.replicates: 100.", "tables/bootstrap_summary.csv"),
    r("TT-22", "FAIL", "MS_BOOTSTRAP_FAILURE", "Successful replicates below 95 percent",
      "Inject a deterministic failure for more than 5 percent of sampled clusters.", "qc/bootstrap_failures.csv"),
    r("TT-23", "WARN", "MS_NONPROPORTIONAL_HAZARDS", "Proportional-hazards diagnostic rejects at 0.05",
      "Crossing-hazards fixture.", "tables/effect_estimates.csv"),
    r("TT-24", "FAIL", "MS_EFFECT_SCHEMA", "Effect table violates the canonical schema or types",
      "Coerce estimate to formatted text.", "tables/effect_estimates.csv"),
    r("TT-25", "FAIL", "MS_NUMBER_MISMATCH", "Narrative, table, or figure numbers differ from the analysis bundle",
      "Alter a rendered table copy in the test hook.", "report/methods_results_draft.md"),
    r("TT-26", "FAIL", "MS_UNSAFE_LABEL", "Raw source column name appears in public output",
      "Map raw_sev_x7 to itself.", "report/methods_results_draft.md"),
    r("TT-27", "FAIL", "MS_FIGURE_RENDER", "PNG or PDF missing, empty, unreadable, or Rplots.pdf exists",
      "Close a device before plotting.", "manifest.csv"),
    r("TT-28", "FAIL", "MS_OUTPUT_BOUNDARY", "Output written outside the explicit output directory",
      "Path traversal ../escape.csv.", "manifest.csv"),
    r("TT-29", "FAIL", "MS_INVALID_EVALUE", "E-value requested for a risk difference or a nonpositive ratio",
      "Request an E-value for a risk difference.", "tables/sensitivity_estimates.csv"),
    r("TT-30", "FAIL", "MS_MISSING_PACKAGE", "Package unavailable and no declared route",
      "Request the multinomial route without a supported package.", "package_manifest.csv"),
    r("TT-31", "FAIL", "MS_INVALID_SEED", "Missing seed or invalid RNG declaration",
      "Omit --seed.", "provenance/config_normalized.yml"),
    r("TT-32", "FAIL", "MS_CLAIM_CEILING", "Report uses randomized or proven-causation wording",
      "Inject 'the randomized trial proved'.", "report/methods_results_draft.md")
  ))
})

#' A fresh ledger with every rule at NOT_APPLICABLE.
tt_qc_new <- function() {
  e <- new.env(parent = emptyenv())
  e$status <- stats::setNames(rep("NOT_APPLICABLE", nrow(TT_QC_REGISTRY)), TT_QC_REGISTRY$qc_id)
  e$detail <- stats::setNames(rep("", nrow(TT_QC_REGISTRY)), TT_QC_REGISTRY$qc_id)
  e
}

#' Record an outcome for one rule. `status` is PASS, WARN, FAIL, or
#' NOT_APPLICABLE. `detail` is run-specific evidence appended after the exact
#' public message; the public message itself is never rewritten.
tt_qc_set <- function(ledger, qc_id, status, detail = "") {
  if (!qc_id %in% names(ledger$status)) {
    stop(sprintf("unknown QC id '%s'", qc_id), call. = FALSE)
  }
  cur <- ledger$status[[qc_id]]
  rank <- c(NOT_APPLICABLE = 0L, PASS = 1L, WARN = 2L, FAIL = 3L)
  if (rank[[status]] >= rank[[cur]]) {
    ledger$status[[qc_id]] <- status
    ledger$detail[[qc_id]] <- detail
  }
  invisible(ledger)
}

#' Mark PASS only if the rule has not already failed or warned.
tt_qc_pass <- function(ledger, qc_id, detail = "") {
  if (identical(ledger$status[[qc_id]], "NOT_APPLICABLE")) tt_qc_set(ledger, qc_id, "PASS", detail)
  invisible(ledger)
}

#' Map a caught typed condition onto its QC row.
tt_qc_from_condition <- function(ledger, cond) {
  code <- intersect(class(cond), TT_QC_REGISTRY$typed_condition)
  if (!length(code)) return(invisible(ledger))
  id <- TT_QC_REGISTRY$qc_id[match(code[1], TT_QC_REGISTRY$typed_condition)]
  sev <- TT_QC_REGISTRY$severity[match(code[1], TT_QC_REGISTRY$typed_condition)]
  st <- if (identical(sev, "WARN")) "WARN" else "FAIL"
  tt_qc_set(ledger, id, st, conditionMessage(cond))
  invisible(ledger)
}

#' Materialize the ledger as the spec sec-7 data.frame.
tt_qc_table <- function(ledger) {
  out <- TT_QC_REGISTRY
  out$status <- unname(ledger$status[out$qc_id])
  out$message <- vapply(seq_len(nrow(out)), function(i) {
    base <- TT_MESSAGES[[out$typed_condition[i]]]
    if (is.null(base)) base <- ""
    d <- ledger$detail[[out$qc_id[i]]]
    st <- out$status[i]
    if (st %in% c("FAIL", "WARN")) {
      # `d` is either a bare run-specific detail or a full conditionMessage
      # ("MS_CODE: <public message> <detail>"). Strip both the typed prefix and
      # the public message so the ledger never prints the same sentence twice.
      dd <- sub("^MS_[A-Z_]+: ", "", d)
      dd <- trimws(sub(paste0("^", .tt_qc_escape(base)), "", dd))
      if (nzchar(dd)) paste0(base, " ", dd) else base
    } else if (identical(st, "PASS")) {
      if (nzchar(d)) d else sprintf("Not triggered: %s.", tolower(out$trigger[i]))
    } else {
      "Not evaluated in this run."
    }
  }, character(1))
  out[, c("qc_id", "severity", "status", "typed_condition", "trigger", "message",
          "evidence_artifact", "fixture")]
}

#' TRUE when any rule failed.
tt_qc_blocked <- function(ledger) any(unname(ledger$status) == "FAIL")

#' Markdown rendering of the ledger.
tt_qc_render_md <- function(qc, analysis_id) {
  lines <- c(
    "# Target-trial emulation QC ledger (TT-01 .. TT-32)",
    "",
    sprintf("Analysis: %s", analysis_id),
    "",
    "Source: research/phase3/P3-target-trial.md section 7. A FAIL prevents a",
    "primary estimate and prevents report finalization; diagnostic artifacts",
    "already written are retained. A WARN stays visible here, in results.json,",
    "and in the report limitations.",
    "")
  fails <- qc[qc$status == "FAIL", , drop = FALSE]
  warns <- qc[qc$status == "WARN", , drop = FALSE]
  if (nrow(fails)) {
    lines <- c(lines, "## Failures", "")
    for (i in seq_len(nrow(fails))) {
      lines <- c(lines, sprintf("- **%s** (`%s`): %s", fails$qc_id[i], fails$typed_condition[i],
                                fails$message[i]))
    }
    lines <- c(lines, "")
  }
  if (nrow(warns)) {
    lines <- c(lines, "## Warnings", "")
    for (i in seq_len(nrow(warns))) {
      lines <- c(lines, sprintf("- **%s** (`%s`): %s", warns$qc_id[i], warns$typed_condition[i],
                                warns$message[i]))
    }
    lines <- c(lines, "")
  }
  lines <- c(lines, "## Full ledger", "",
             "| QC | Severity | Status | Typed condition | Message |",
             "|---|---|---|---|---|")
  for (i in seq_len(nrow(qc))) {
    lines <- c(lines, sprintf("| %s | %s | %s | `%s` | %s |", qc$qc_id[i], qc$severity[i],
                              qc$status[i], qc$typed_condition[i],
                              gsub("|", "/", qc$message[i], fixed = TRUE)))
  }
  c(lines, "")
}

# ------------------------------------------------------------ claim ceiling --
# TT-32 / spec sec 10.8. The scan runs over every reader-facing string the
# module is about to write. It is not a style preference: a target-trial
# emulation that calls its own data randomized has misstated the design.
TT_FORBIDDEN_PATTERNS <- c(
  "randomi[sz]ed",
  "randomi[sz]ation",
  "the emulated (randomi[sz]ed )?trial",
  "the trial proved",
  "proves? that",
  "proven to cause",
  "no confounding",
  "eliminat(es|ed) confounding",
  "removes unmeasured confounding",
  "establish(es|ed) causation",
  "randomly assigned"
)

# RULING-12 (acceptance gate 2026-08-23, Major 5). TT-32 is NEGATION AWARE.
#
# The spec's own mandatory sentences say that the data were NOT randomized
# (sec 10.1 "Because treatment was not randomized, ..."; sec 10.8 "... used
# observational data and was not a randomized trial"). A scanner that bans the
# word family unconditionally makes the spec's own limitations paragraph
# unemittable, which is why the first implementation reworded three clauses.
# The pattern below un-bans exactly the negated construction and nothing else:
# a negator ("not", "never", "no") must be followed by the word itself, with at
# most one intervening article. "The randomized trial proved", "randomized
# patients", "we did not exclude randomized participants" and "the emulated
# randomized trial" are all still caught, because in none of them does an
# article-or-nothing separate the negator from the word.
TT_NEGATED_RANDOM <- "\\b(?:not|never|no)\\s+(?:an?\\s+|the\\s+)?randomi[sz](?:ed|ation)\\b"

#' Scan report text for forbidden claim-ceiling wording. Returns the matched
#' phrases (empty when clean).
tt_scan_claims <- function(txt) {
  s <- paste(txt, collapse = " \n ")
  if (!nzchar(s)) return(character(0))
  # Mask the permitted negated construction before the forbidden-pattern sweep
  # so the spec's sections 10.1 and 10.8 can be emitted verbatim.
  # The mask token must itself be inert: a placeholder containing the word would
  # be re-matched by the very sweep it is meant to survive.
  s <- gsub(TT_NEGATED_RANDOM, " <negated-design-statement> ", s,
            ignore.case = TRUE, perl = TRUE)
  hits <- character(0)
  for (p in TT_FORBIDDEN_PATTERNS) {
    m <- regmatches(s, gregexpr(p, s, ignore.case = TRUE, perl = TRUE))[[1]]
    if (length(m)) hits <- c(hits, unique(m))
  }
  unique(hits)
}

# ------------------------------------------------------- unsafe-label scan ---
#' TT-26 part 1. Any raw source column name that reaches a reader-facing
#' surface is a failure -- whether or not a label was declared for it.
#'
#' RULING-13 (acceptance gate 2026-08-23, Blocker 1). The first implementation
#' SKIPPED any column that carried a label, on the assumption that a labelled
#' column can only ever be displayed through its label. That assumption is not
#' checkable from the label table, and TT-26's own public message asserts the
#' stronger property ("no raw source column name reaches reader-facing
#' output"). The scan is therefore unconditional; the caller passes every
#' rendered reader-facing string, including figure axis-label vectors and the
#' `variable_label` column of `balance_by_time.csv`.
tt_scan_unsafe_labels <- function(txt, raw_columns, labels = NULL) {
  s <- paste(txt, collapse = " \n ")
  hits <- character(0)
  for (cl in raw_columns) {
    if (!nzchar(cl)) next
    if (grepl(paste0("(^|[^A-Za-z0-9_])", .tt_qc_escape(cl), "([^A-Za-z0-9_]|$)"), s, perl = TRUE)) {
      hits <- c(hits, cl)
    }
  }
  unique(hits)
}

#' TT-26 part 2. The label gate. Every variable the module will DISPLAY must
#' carry an explicit publication-safe English label (spec MUST 3: "mandatory
#' user-supplied labels ... no name guessing"; MUST 28: raw names suppressed
#' from "report prose/axes"). A name mapped to itself counts as unmapped, which
#' is the spec's own TT-26 fixture ("map raw_sev_x7 to itself"). Returns the
#' displayed columns that have no safe label.
tt_missing_display_labels <- function(displayed_columns, labels) {
  bad <- character(0)
  for (cl in displayed_columns) {
    if (is.null(cl) || !length(cl) || !nzchar(cl)) next
    mapped <- labels[[cl]]
    safe <- !is.null(mapped) && length(mapped) == 1L && !is.na(mapped) &&
      nzchar(mapped) && !identical(as.character(mapped), cl)
    if (!safe) bad <- c(bad, cl)
  }
  unique(bad)
}

.tt_qc_escape <- function(x) gsub("([.\\\\|()\\[\\]{}^$*+?])", "\\\\\\1", x, perl = TRUE)

# --------------------------------------------------- output boundary check ---
#' TT-28. Every artifact path must resolve strictly below the explicit output
#' directory.
tt_check_output_boundary <- function(outdir, paths) {
  root <- normalizePath(outdir, winslash = "/", mustWork = TRUE)
  bad <- character(0)
  for (p in paths) {
    if (!file.exists(p)) next
    np <- normalizePath(p, winslash = "/", mustWork = FALSE)
    if (!startsWith(np, paste0(root, "/")) && !identical(np, root)) bad <- c(bad, np)
  }
  bad
}

# ----------------------------------------------------- figure render check ---
#' TT-27. Every declared figure must exist, be nonempty, and no Rplots.pdf may
#' have leaked into the caller directory or the output tree.
tt_check_figures <- function(paths, outdir, cwd = getwd()) {
  problems <- character(0)
  for (p in paths) {
    if (!file.exists(p)) { problems <- c(problems, sprintf("missing: %s", basename(p))); next }
    if (file.info(p)$size < 1000) {
      problems <- c(problems, sprintf("empty or truncated: %s", basename(p)))
    }
  }
  strays <- c(file.path(cwd, "Rplots.pdf"),
              list.files(outdir, pattern = "^Rplots[.]pdf$", recursive = TRUE, full.names = TRUE))
  strays <- strays[file.exists(strays)]
  if (length(strays)) {
    problems <- c(problems, sprintf("a default graphics device leaked Rplots.pdf to %s",
                                    paste(strays, collapse = ", ")))
  }
  problems
}
