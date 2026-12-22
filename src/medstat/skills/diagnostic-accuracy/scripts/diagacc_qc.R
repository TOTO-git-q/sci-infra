# diagacc_qc.R -- QC guardrail report (DA-01..DA-23), P2-diagnostic-accuracy.md
# section 13. ASCII only on purpose: R on Windows with a non-UTF8 locale
# mangles UTF-8 source (see skills/_shared/docs/CONVENTIONS.md section 2).
#
# One function per code, each returning NULL (rule did not fire) or a single
# one-row data.frame(code, severity, message). qc_report() collects every
# check's result into one table; run_diagacc.R decides whether any severity
# "H" row blocks draft/ generation (spec section 13: H blocks unless
# --allow-optimistic-cutpoint or another explicit override is set, and every
# override is written to provenance/).
#
# Messages are copied close to verbatim from the spec's own English wording
# (section 13's table) so a QC row and the spec are traceable to each other;
# {placeholders} are filled with sprintf, not retyped by hand per call site.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.qc_row <- function(code, severity, message) {
  data.frame(code = code, severity = severity, message = message, stringsAsFactors = FALSE)
}

# DA-01 (M): missing values dropped before analysis.
qc_da01 <- function(n_miss, n_input, vars, n_analysed) {
  if (n_miss <= 0) return(NULL)
  pct <- round(100 * n_miss / n_input, 1)
  .qc_row("DA-01", "M", sprintf(
    "Missing values were dropped before analysis: %d of %d records (%s%%). Variables affected: %s. Complete-case n = %d.",
    n_miss, n_input, format(pct), paste(vars, collapse = ", "), n_analysed))
}

# DA-02 (H): section 7.3 four participant-flow identities.
qc_da02 <- function(flow) {
  ids <- flow$identities
  bad <- names(ids)[!vapply(ids, isTRUE, logical(1))]
  if (!length(bad)) return(NULL)
  rows <- lapply(bad, function(nm) {
    lhs_rhs <- switch(nm,
      flow_balances = sprintf("%d - %d != %d", flow$n_input,
        flow$n_excl_missing_index + flow$n_excl_missing_reference + flow$n_excl_indeterminate_index +
          flow$n_excl_indeterminate_reference + flow$n_excl_other, flow$n_analysed),
      positive_negative_sum = sprintf("%d + %d != %d", flow$n_positive, flow$n_negative, flow$n_analysed),
      tp_fn_equals_positive = "tp + fn != n_positive",
      tn_fp_equals_negative = "tn + fp != n_negative",
      "identity failed")
    parts <- strsplit(lhs_rhs, " != ")[[1]]
    .qc_row("DA-02", "H", sprintf(
      "Participant-flow accounting does not balance: %s failed (%s != %s). Every downstream count is unreliable until this is resolved.",
      nm, parts[1], if (length(parts) > 1) parts[2] else "?"))
  })
  do.call(rbind, rows)
}

# DA-03 (H): reference standard not exactly two levels.
qc_da03 <- function(levels_found) {
  k <- length(levels_found)
  if (k == 2) return(NULL)
  .qc_row("DA-03", "H", sprintf(
    "The reference standard must have exactly two levels; found %d: %s. Collapse or subset before running.",
    k, paste(levels_found, collapse = ", ")))
}

# DA-04 (M): duplicate id column values (per-lesion clustering suspected).
qc_da04 <- function(id_col) {
  if (is.null(id_col)) return(NULL)
  dup <- id_col[duplicated(id_col)]
  if (!length(dup)) return(NULL)
  .qc_row("DA-04", "M", sprintf(
    "The analysis unit appears not to be one row per participant: %d duplicated id(s). Per-lesion clustering inflates precision; this module assumes per-subject data.",
    length(unique(dup))))
}

# DA-05 (H): missing --labels mapping, or a raw column name literal found in
# rendered draft/ text.
qc_da05_missing_labels <- function(missing_keys) {
  if (!length(missing_keys)) return(NULL)
  .qc_row("DA-05", "H", sprintf(
    "Raw column name(s) %s appear in reader-facing output. Supply a --labels mapping; drafts are not generated without human-readable names.",
    paste(missing_keys, collapse = ", ")))
}

# qc_da05_scan_draft(): flags a raw column name if it appears as a WHOLE WORD
# in draft_text AFTER every legitimate human-readable label string used in
# the draft has been stripped out first. The strip step matters: a raw key
# like "outcome" or "age" is often also an ordinary English word that
# legitimately appears inside its own --labels text (e.g. the label
# "6-month neurological outcome" for a column literally named "outcome") --
# without stripping known labels first, that legitimate label text would
# itself trip this rule on the very column it correctly named.
qc_da05_scan_draft <- function(draft_text, raw_names, used_label_texts = character(0)) {
  raw_names <- raw_names[nzchar(raw_names)]
  if (!length(raw_names)) return(NULL)
  sanitized <- draft_text
  used_label_texts <- used_label_texts[!is.na(used_label_texts) & nzchar(used_label_texts)]
  for (lbl in unique(used_label_texts)) sanitized <- gsub(lbl, " ", sanitized, fixed = TRUE)
  hits <- raw_names[vapply(raw_names, function(nm) {
    grepl(paste0("(?<![A-Za-z0-9_])", nm, "(?![A-Za-z0-9_])"), sanitized, perl = TRUE)
  }, logical(1))]
  if (!length(hits)) return(NULL)
  .qc_row("DA-05", "H", sprintf(
    "Raw column name(s) %s appear in reader-facing output. Supply a --labels mapping; drafts are not generated without human-readable names.",
    paste(hits, collapse = ", ")))
}

# DA-06 (H): --direction disagrees with data-driven direction="auto".
qc_da06 <- function(auto_check) {
  if (isTRUE(auto_check$agrees)) return(NULL)
  .qc_row("DA-06", "H", sprintf(
    "Declared direction (%s) disagrees with the data-driven direction (%s). AUC is %.4f as declared and %.4f if reversed. Confirm which direction is clinically intended.",
    auto_check$declared_direction_label, auto_check$auto_direction, auto_check$declared_auc, auto_check$auto_auc))
}

# DA-07 (M): AUC point estimate below 0.5.
qc_da07 <- function(auc) {
  if (is.na(auc) || auc >= 0.5) return(NULL)
  .qc_row("DA-07", "M", sprintf(
    "AUC = %.4f is below 0.5, i.e. the index test ranks worse than chance in the declared direction. This is reported as observed and is not automatically mirrored.",
    auc))
}

# DA-08 (M): zero cell(s) in the primary 2x2.
qc_da08 <- function(tp, fn, fp, tn) {
  cells <- c(tp = tp, fn = fn, fp = fp, tn = tn)
  zeros <- names(cells)[cells == 0]
  if (!length(zeros)) return(NULL)
  .qc_row("DA-08", "M", sprintf(
    "Zero cell(s) in the 2x2 table (%s). Likelihood ratios are infinite or zero; a 0.5 continuity-corrected sensitivity analysis is reported alongside in tables/lr_continuity_corrected.{csv,md}.",
    paste(zeros, collapse = ", ")))
}

# DA-09 (H): output Youden J outside [0,1].
qc_da09 <- function(j) {
  if (is.na(j) || (j >= 0 && j <= 1)) return(NULL)
  diagnosis <- if (j > 1) {
    "a value above 1 indicates the pROC 'youden' return (sensitivity + specificity) was used by mistake instead of sensitivity + specificity - 1"
  } else {
    "a value below 0 means sensitivity + specificity < 1 at this operating point -- check that the index test's direction and the chosen cut-off are the ones actually intended"
  }
  .qc_row("DA-09", "H", sprintf(
    "Youden index J = %.4f is outside [0, 1]. J must be sensitivity + specificity - 1; %s.",
    j, diagnosis))
}

# DA-10 (M): Youden and closest.topleft select different cut-offs.
qc_da10 <- function(cut_youden, cut_topleft) {
  if (is.na(cut_youden) || is.na(cut_topleft) || isTRUE(all.equal(cut_youden, cut_topleft))) return(NULL)
  .qc_row("DA-10", "M", sprintf(
    "The Youden criterion and the closest-to-(0,1) criterion select different cut-offs (%.4g vs %.4g). See Perkins and Schisterman 2006.",
    cut_youden, cut_topleft))
}

# DA-11 (I): continuity correction applied for the LR sensitivity analysis.
qc_da11 <- function(applied) {
  if (!isTRUE(applied)) return(NULL)
  .qc_row("DA-11", "I",
    "A continuity correction of 0.5 was added to all four cells for the likelihood-ratio sensitivity analysis in tables/lr_continuity_corrected.{csv,md}; the primary estimates in tables/accuracy_primary are uncorrected.")
}

# DA-12 (H): data-driven cut-off used but missing one of the three mandatory
# companions (bootstrap cut-off interval / internal validation / caveat).
qc_da12 <- function(missing_part) {
  if (is.null(missing_part) || !nzchar(missing_part)) return(NULL)
  .qc_row("DA-12", "H", sprintf(
    "A data-driven cut-off was used but %s is absent. Data-driven cut-off selection yields optimistically biased sensitivity and specificity (PMID 18258670); the bootstrap interval for the cut-off itself and an internal-validation estimate are mandatory.",
    missing_part))
}

# DA-13 (M): bootstrap cut-off interval wider than the cut-off point estimate.
qc_da13 <- function(cut, lo, hi) {
  if (any(is.na(c(cut, lo, hi))) || cut == 0) return(NULL)
  width <- hi - lo
  if (width <= abs(cut)) return(NULL)
  .qc_row("DA-13", "M", sprintf(
    "The bootstrap 95%% interval for the selected cut-off (%.4g to %.4g) is wider than the cut-off itself (%.4g); the cut-off is not stable in these data.",
    lo, hi, cut))
}

# DA-14 (H): a point estimate is inconsistent with its own CI (DA-M01's last
# line of defence). term identifies which row (e.g. "AUC (s100b)").
qc_da14 <- function(est, lo, hi, term) {
  if (any(is.na(c(est, lo, hi)))) return(NULL)
  width <- hi - lo
  outside <- est < lo - 1e-9 || est > hi + 1e-9
  far_from_center <- width > 0 && abs(est - (lo + hi) / 2) > 0.5 * width + 1e-9
  if (!outside && !far_from_center) return(NULL)
  .qc_row("DA-14", "H", sprintf(
    "Point estimate %.4g is inconsistent with its confidence interval [%.4g, %.4g] for %s. Check that the estimate and the interval come from the same roc object and the same AUC definition.",
    est, lo, hi, term))
}

# DA-15 (H): paired comparison sample mismatch (mirrors assert_paired_sets()
# in diagacc_core.R -- this QC row is for the case where the run was allowed
# to continue on a subset rather than stopping outright, e.g. a caller using
# the QC layer alone without the hard stop).
qc_da15 <- function(n1, n2, n_diff) {
  if (n1 == n2 && n_diff == 0) return(NULL)
  .qc_row("DA-15", "H", sprintf(
    "Paired comparison requested but the two index tests have different analysis samples (n = %d vs %d; %d participants differ). A paired DeLong test is not valid here.",
    n1, n2, n_diff))
}

# DA-16 (M): indeterminate results present. `substituted_class_label` is the
# actual reference-standard class name (e.g. "Poor") the row was relabelled
# to under policy positive/negative -- NA (unused) under "exclude". Passing
# the CLI enum word ("positive") itself in its place here previously read as
# "treated as target-condition 'positive'", which is not any of the
# reference standard's actual level names.
qc_da16 <- function(n_indet, policy, file, substituted_class_label = NA_character_) {
  if (n_indet <= 0) return(NULL)
  handling_txt <- if (identical(policy, "exclude")) "excluded from the primary analysis"
    else sprintf("treated as target-condition '%s' in the primary analysis", substituted_class_label)
  .qc_row("DA-16", "M", sprintf(
    "%d participant(s) had an indeterminate result and were %s (--indeterminate %s). A sensitivity analysis (excluded / treated as positive / treated as negative) is reported in %s.",
    n_indet, handling_txt, policy, file))
}

# DA-17 (M): small sample size.
qc_da17 <- function(n, n_pos, n_neg) {
  if (n >= 50 && n_pos >= 20 && n_neg >= 20) return(NULL)
  .qc_row("DA-17", "M", sprintf(
    "Sample size is small (n = %d; %d with and %d without the target condition). Exact intervals are wide and any data-driven cut-off is strongly optimistic at this size (PMID 18258670).",
    n, n_pos, n_neg))
}

# DA-18 (M): Se or Sp exactly 0% or 100%.
qc_da18 <- function(sens, sens_lo, sens_hi, spec, spec_lo, spec_hi) {
  rows <- list()
  if (!is.na(sens) && (sens == 0 || sens == 1)) {
    rows <- c(rows, list(.qc_row("DA-18", "M", sprintf(
      "Sensitivity is exactly %s; the exact interval is one-sided ([%.4g, %.4g]). Do not report this as a point value without its interval.",
      ifelse(sens == 1, "100%", "0%"), sens_lo, sens_hi))))
  }
  if (!is.na(spec) && (spec == 0 || spec == 1)) {
    rows <- c(rows, list(.qc_row("DA-18", "M", sprintf(
      "Specificity is exactly %s; the exact interval is one-sided ([%.4g, %.4g]). Do not report this as a point value without its interval.",
      ifelse(spec == 1, "100%", "0%"), spec_lo, spec_hi))))
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

# DA-19 (I): partial AUC requested.
qc_da19 <- function(focus, lo, hi, boot_n, seed) {
  if (is.null(focus)) return(NULL)
  .qc_row("DA-19", "I", sprintf(
    "Partial AUC over %s %.4g-%.4g was computed; inference uses %d stratified bootstrap replicates with seed %d because the DeLong method does not support partial areas.",
    focus, lo, hi, boot_n, seed))
}

# DA-20 (M): sample prevalence differs from a projection-grid target >5-fold.
qc_da20 <- function(p_study, p_grid) {
  p_grid <- p_grid[is.finite(p_grid) & p_grid > 0]
  if (!length(p_grid) || !is.finite(p_study) || p_study <= 0) return(NULL)
  ratio <- pmax(p_study / p_grid, p_grid / p_study)
  if (!any(ratio > 5)) return(NULL)
  .qc_row("DA-20", "M", sprintf(
    "The study prevalence (%.1f%%) differs from the projected setting(s) by more than fivefold. Predictive values transfer across settings only under the assumption that sensitivity and specificity are stable, which is not generally true (PMID 23798453).",
    100 * p_study))
}

# DA-21 (H): stray files left in the output directory.
qc_da21 <- function(stray_files) {
  if (!length(stray_files)) return(NULL)
  .qc_row("DA-21", "H", sprintf(
    "Stray file(s) in the working directory after the run: %s. Every figure must be written through an explicit device; see the pdf(NULL) guard pattern.",
    paste(stray_files, collapse = ", ")))
}

# DA-22 (M): >=3 pairwise AUC comparisons without multiplicity note.
qc_da22 <- function(k_comparisons, p_adjust_used) {
  if (k_comparisons < 3 || isTRUE(p_adjust_used)) return(NULL)
  .qc_row("DA-22", "M", sprintf(
    "%d pairwise AUC comparisons were performed. pROC implements pairwise comparison only and does not adjust for multiplicity; state this limitation explicitly in the Methods (this module has no --p-adjust flag).",
    k_comparisons))
}

# DA-23 (M): a requested --subgroup analysis produced no table because every
# level was skipped (too small / single-class / column not found). Without
# this row the gap is silent: STARD item 17 would still point at a
# subgroup_accuracy table that was never written.
qc_da23_subgroup_skipped <- function(skipped) {
  if (!length(skipped)) return(NULL)
  .qc_row("DA-23", "M", sprintf(
    "Subgroup accuracy analysis: %d level(s) were skipped and produced no row in subgroup_accuracy: %s.",
    length(skipped), paste(skipped, collapse = "; ")))
}

# assemble_qc_report(): bind a list of qc_daNN() results (any NULLs dropped)
# into one ordered table, sorted H > M > I then by code, so qc/warnings.md
# reads worst-first.
assemble_qc_report <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame(code = character(0), severity = character(0),
                                        message = character(0), stringsAsFactors = FALSE))
  out <- do.call(rbind, rows)
  sev_rank <- c(H = 1L, M = 2L, I = 3L)
  out <- out[order(sev_rank[out$severity], out$code), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# qc_blocks_draft(): TRUE if any severity "H" row is present and no override
# was supplied. Per MUST #22 / NEVER #22, an override must be recorded by the
# caller in provenance/ -- this function only decides the boolean, it does not
# write provenance itself.
qc_blocks_draft <- function(qc_report, override = FALSE) {
  any_h <- any(qc_report$severity == "H")
  any_h && !isTRUE(override)
}

# render_qc_md(): qc/warnings.md text, grouped by severity per spec section 13.
render_qc_md <- function(qc_report) {
  out <- c("# QC guardrail report (DA-01..DA-23)", "")
  if (!nrow(qc_report)) {
    out <- c(out, "No QC rules fired.")
    return(out)
  }
  for (sev in c("H", "M", "I")) {
    sub <- qc_report[qc_report$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    label <- switch(sev, H = "High severity (blocks draft/ unless overridden)",
                    M = "Medium severity", I = "Info")
    out <- c(out, sprintf("## %s", label), "")
    for (i in seq_len(nrow(sub))) out <- c(out, sprintf("- **%s**: %s", sub$code[i], sub$message[i]))
    out <- c(out, "")
  }
  out
}
