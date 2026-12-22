# diagacc_report.R -- labels, report_engine.R templates ("da.*"), effect_table
# rows, STARD 2015 checklist, participant-flow table rendering, and provenance
# writing for the diagnostic-accuracy module. ASCII only on purpose: R on
# Windows with a non-UTF8 locale mangles UTF-8 source.
#
# This file assumes _shared/scripts/effect_table.R and
# _shared/scripts/report_engine.R have already been source()'d by the caller
# (run_diagacc.R), exactly like rcs_report.R assumes rcs_core.R.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ============================================================================
# 1. --labels route (DA-R11 / MUST #16 / NEVER #17)
# ============================================================================

# read_labels_csv(): a two-column key,label CSV -> a named character vector
# (names = key). Every reader-facing lookup goes through label_of() below,
# never through names(df) or a raw column string.
read_labels_csv <- function(path) {
  if (!file.exists(path) && grepl("=",path,fixed=TRUE)) {
    pairs <- strsplit(path,";",fixed=TRUE)[[1]]
    kv <- lapply(pairs,function(x) strsplit(x,"=",fixed=TRUE)[[1]])
    if (any(lengths(kv)<2L)) stop("MS_MISSING_LABEL: malformed inline label map",call.=FALSE)
    keys <- vapply(kv,`[`,character(1),1L)
    values <- vapply(kv,function(x) paste(x[-1],collapse="="),character(1))
    if(any(!nzchar(keys)) || any(!nzchar(values)) || anyDuplicated(keys)) stop("MS_MISSING_LABEL: empty or duplicate labels",call.=FALSE)
    return(stats::setNames(values,keys))
  }
  if (!file.exists(path)) {
    stop(sprintf("MS_MISSING_LABEL: --labels file not found: %s", path), call. = FALSE)
  }
  df <- utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
  if (!all(c("key", "label") %in% names(df))) {
    stop("MS_MISSING_LABEL: --labels CSV must have columns 'key' and 'label'.", call. = FALSE)
  }
  stats::setNames(df$label, df$key)
}

# label_of(): the ONE lookup function draft/render code is allowed to call
# for a human-readable name. Errors (never falls back to the raw key) when
# the key is absent, per DA-R11.
label_of <- function(labels, key) {
  if (is.null(labels) || !key %in% names(labels)) {
    stop(sprintf("MS_MISSING_LABEL: no human-readable label supplied for '%s'. Add a row to --labels.", key),
         call. = FALSE)
  }
  unname(labels[[key]])
}

# labels_from_cli(): merges a labels.csv (optional) with the --score-label /
# --compare-score-label CLI shorthands (spec section 8.3: labels.csv is the
# canonical mapping and the CLI flags are its inline shorthand form). CLI
# shorthands win when both are supplied for the same key.
#
# Each element of `...` is itself a NAMED character vector (e.g. one row for
# --score-label, or --compare-score-label's whole key->label map for every
# --compare-score) -- not a single (name, value) pair. The previous
# `for (nm in names(extra)) out[nm] <- extra[[nm]]` iterated over the
# names of the `extra` LIST ITSELF (always NULL, since `...` arguments are
# positional/unnamed here), so that loop silently ran zero times and no
# CLI-shorthand label was EVER merged in -- --score-label/--compare-score-label
# resolved only when a labels.csv row for the same key happened to exist too,
# which is exactly backwards from "shorthand for one row of labels.csv"
# (SKILL.md) and caused DA-05 to wrongly block draft/ generation whenever a
# --compare-score-label was the ONLY source for that key's name.
merge_labels <- function(base_labels, ...) {
  extra <- list(...)
  extra <- extra[!vapply(extra, is.null, logical(1))]
  out <- base_labels %||% stats::setNames(character(0), character(0))
  for (e in extra) {
    for (nm in names(e)) out[nm] <- e[[nm]]
  }
  out
}

# ============================================================================
# 2. Small text-formatting helpers (LR/AUC-with-CI, percentages)
# ============================================================================

# .fmt_num(): finite -> fixed-decimal string; Inf/-Inf -> "infinite"/"0"
# (the module never refuses to report an infinite LR+, spec NEVER #21);
# NA/NaN -> "not estimable".
.fmt_num <- function(x, digits = 2) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("not estimable")
  if (is.infinite(x)) return(if (x > 0) "infinite" else "0")
  sprintf("%.*f", digits, x)
}
.fmt_pct <- function(x, digits = 1) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("not estimable")
  sprintf("%.*f", digits, 100 * x)
}
.fmt_ci_pair <- function(lo, hi, digits = 2, pct = FALSE) {
  scale <- if (pct) 100 else 1
  loc <- if (is.na(lo)) "not estimable" else sprintf("%.*f", digits, scale * lo)
  hic <- if (is.na(hi)) "not estimable" else sprintf("%.*f", digits, scale * hi)
  list(lo = loc, hi = hic)
}
# .fmt_est_ci(): "0.73 (0.63-0.83)" for figure legends where the sentence's
# own surrounding words already say "95% CI"/"confidence interval". Follows
# report_engine.R::fmt_ci()'s own rule: an en-dash-style range ("0.63-0.83")
# is only used when both bounds are non-negative; a range with a negative
# bound is spelled out with "to" instead ("-0.05 to 0.29"), because gluing a
# leading minus sign onto a dash range is unreadable ("-0.05-0.29").
.fmt_est_ci <- function(est, lo, hi, digits = 2) {
  if (is.na(est)) return("not estimable")
  if (is.na(lo) || is.na(hi)) return(.fmt_num(est, digits))
  sep <- if (lo < 0 || hi < 0) " to " else "-"
  sprintf("%s (%s%s%s)", .fmt_num(est, digits), .fmt_num(lo, digits), sep, .fmt_num(hi, digits))
}

# da_fill(): wraps report_engine.R's fill() and tidies the one recurring
# whitespace artefact of an empty/allow_empty "unit" text slot -- the spec's
# verbatim template text always has a literal space before {{unit}} (e.g.
# "cut-off of {{cutpoint}} {{unit}},"), which is correct when unit is
# non-empty ("0.205 ug/L,") but leaves a stray "0.205 ," when unit = "". This
# collapses runs of whitespace and removes a space immediately before
# punctuation, without touching the template text itself (still verbatim).
da_fill <- function(id, values = list(), validate = TRUE, sources = NULL) {
  txt <- fill(id, values, validate = validate, sources = sources)
  txt <- gsub("[ \t]{2,}", " ", txt)
  gsub("[ \t]+([,.;:)])", "\\1", txt)
}

# ============================================================================
# 3. Templates ("da.*"), section 14 -- reproduced verbatim from the spec.
#
# CI-with-number phrases (sensitivity/specificity/PPV/NPV/LR/AUC) are built as
# pre-formatted "text" slots rather than the report_engine.R "effect_ci" slot
# type, because effect_ci hardcodes the literal string "95% CI" (open_issue #3
# in the spec) -- this module exposes --conf-level, so a non-default
# confidence level must show its own true percentage, not a hardcoded 95%.
# ============================================================================

register_diagacc_templates <- function() {
  ov <- TRUE  # overwrite = TRUE so a second source() (dev iteration) does not error

  declare_template("da.methods.design",
    "We evaluated the diagnostic accuracy of {{index_test}} against {{reference_standard}} as the reference standard for {{target_condition}}. Data collection was {{prospective_or_retrospective}}. Reporting follows the STARD 2015 statement.",
    list(index_test = "text", reference_standard = "text", target_condition = "text",
         prospective_or_retrospective = "text"), overwrite = ov)

  declare_template("da.methods.cutpoint_prespecified",
    "The index test was considered positive at a pre-specified cut-off of {{cutpoint}} {{unit}}, which was {{cutpoint_rationale}} and was fixed before the present analysis.",
    list(cutpoint = "text", unit = list(type = "text", allow_empty = TRUE), cutpoint_rationale = "text"),
    overwrite = ov)

  declare_template("da.methods.cutpoint_datadriven",
    "The cut-off of {{cutpoint}} {{unit}} was derived from these same data as the value maximising the Youden index. Because a data-driven cut-off yields optimistically biased estimates of sensitivity and specificity, we additionally report {{internal_validation_method}} internally validated estimates and a bootstrap confidence interval for the cut-off itself.",
    list(cutpoint = "text", unit = list(type = "text", allow_empty = TRUE), internal_validation_method = "text"),
    overwrite = ov)

  declare_template("da.methods.analysis",
    "Sensitivity, specificity, positive and negative predictive values and overall accuracy were estimated with {{ci_adj}} {{conf_pct}}% confidence intervals. Likelihood ratios were accompanied by log-normal confidence intervals. Discrimination was summarised by the area under the receiver operating characteristic curve (AUC) with a DeLong confidence interval.",
    list(conf_pct = "text", ci_adj = "text"), overwrite = ov)

  declare_template("da.methods.comparison",
    "The AUCs of {{test_a}} and {{test_b}}, measured in the same participants, were compared with DeLong's test for two correlated ROC curves.",
    list(test_a = "text", test_b = "text"), overwrite = ov)

  declare_template("da.methods.pauc",
    "Because the intended clinical role of the index test requires high {{focus}}, we also computed the partial AUC over {{focus}} {{pauc_lo}} to {{pauc_hi}}. Confidence intervals and comparisons for partial areas were obtained from {{boot_n}} stratified bootstrap replicates.",
    list(focus = "text", pauc_lo = "text", pauc_hi = "text", boot_n = list(type = "number", fmt = "%d")),
    overwrite = ov)

  declare_template("da.methods.predictive_values",
    "Predictive values depend on disease prevalence. We report them at the prevalence observed in this study and, in addition, projected to prevalences of {{prevalence_list}} by applying Bayes' theorem to the observed sensitivity and specificity.",
    list(prevalence_list = "list"), overwrite = ov)

  declare_template("da.methods.software", "{{software_statement}}", list(software_statement = "text"), overwrite = ov)

  declare_template("da.results.flow",
    "Of {{n_input}} participants assessed, {{n_excluded}} were excluded ({{exclusion_reasons}}), leaving {{n_analysed}} in the analysis, of whom {{n_positive}} had and {{n_negative}} did not have {{target_condition}} (prevalence {{prevalence_pct}}%).",
    list(n_input = list(type = "number", fmt = "%d"), n_excluded = list(type = "number", fmt = "%d"),
         exclusion_reasons = list(type = "text", allow_empty = TRUE),
         n_analysed = list(type = "number", fmt = "%d"), n_positive = list(type = "number", fmt = "%d"),
         n_negative = list(type = "number", fmt = "%d"), target_condition = "text",
         prevalence_pct = "text"), overwrite = ov)

  declare_template("da.results.primary",
    "At a cut-off of {{cutpoint}} {{unit}}, {{index_test}} had a sensitivity of {{sens_pct}}% ({{tp}} of {{n_positive}}; {{conf_pct}}% CI {{sens_lo}} to {{sens_hi}}) and a specificity of {{spec_pct}}% ({{tn}} of {{n_negative}}; {{conf_pct}}% CI {{spec_lo}} to {{spec_hi}}).",
    list(cutpoint = "text", unit = list(type = "text", allow_empty = TRUE), index_test = "text",
         sens_pct = "text", tp = list(type = "number", fmt = "%d"), n_positive = list(type = "number", fmt = "%d"),
         conf_pct = "text", sens_lo = "text", sens_hi = "text", spec_pct = "text",
         tn = list(type = "number", fmt = "%d"), n_negative = list(type = "number", fmt = "%d"),
         spec_lo = "text", spec_hi = "text"), overwrite = ov)

  declare_template("da.results.predictive",
    "At the observed prevalence of {{prevalence_pct}}%, the positive predictive value was {{ppv_pct}}% ({{ppv_ci_phrase}}) and the negative predictive value was {{npv_pct}}% ({{npv_ci_phrase}}).",
    list(prevalence_pct = "text", ppv_pct = "text", ppv_ci_phrase = "text",
         npv_pct = "text", npv_ci_phrase = "text"), overwrite = ov)

  declare_template("da.results.likelihood_ratios",
    "The positive likelihood ratio was {{lrp}} ({{lrp_ci_phrase}}) and the negative likelihood ratio was {{lrn}} ({{lrn_ci_phrase}}).",
    list(lrp = "text", lrp_ci_phrase = "text", lrn = "text", lrn_ci_phrase = "text"), overwrite = ov)

  declare_template("da.results.auc",
    "The area under the ROC curve for {{index_test}} was {{auc}} ({{conf_pct}}% CI {{auc_lo}} to {{auc_hi}}).",
    list(index_test = "text", auc = "text", conf_pct = "text", auc_lo = "text", auc_hi = "text"), overwrite = ov)

  declare_template("da.results.pauc",
    "The partial area under the ROC curve over {{focus}} {{pauc_lo}} to {{pauc_hi}} was {{pauc}} (bootstrap {{conf_pct}}% CI, {{boot_n}} replicates).",
    list(focus = "text", pauc_lo = "text", pauc_hi = "text", pauc = "text", conf_pct = "text",
         boot_n = list(type = "number", fmt = "%d")), overwrite = ov)

  declare_template("da.results.comparison",
    "The AUC was {{auc_a}} for {{test_a}} and {{auc_b}} for {{test_b}}; the difference of {{auc_diff}} was {{significance_word}} ({{p}}, DeLong test for two correlated ROC curves).",
    list(auc_a = "text", test_a = "text", auc_b = "text", test_b = "text", auc_diff = "text",
         significance_word = "text", p = "p"), overwrite = ov)

  declare_template("da.results.cutpoint_optimism",
    "The cut-off maximising the Youden index in these data was {{cutpoint}} {{unit}} (bootstrap {{conf_pct}}% interval {{cut_lo}} to {{cut_hi}}), giving an apparent sensitivity of {{sens_app_pct}}% and specificity of {{spec_app_pct}}%. After {{internal_validation_method}} internal validation these fell to {{sens_cv_pct}}% and {{spec_cv_pct}}% (Youden index {{j_app}} apparent versus {{j_cv}} validated).",
    list(cutpoint = "text", unit = list(type = "text", allow_empty = TRUE), conf_pct = "text",
         cut_lo = "text", cut_hi = "text", sens_app_pct = "text", spec_app_pct = "text",
         internal_validation_method = "text", sens_cv_pct = "text", spec_cv_pct = "text",
         j_app = "text", j_cv = "text"), overwrite = ov)

  declare_template("da.results.multiple_cutpoints",
    "Sensitivity and specificity at each of the {{k}} evaluated cut-offs are given in {{table_ref}}; sensitivity ranged from {{sens_min_pct}}% to {{sens_max_pct}}% and specificity from {{spec_min_pct}}% to {{spec_max_pct}}% across this range.",
    list(k = list(type = "number", fmt = "%d"), table_ref = "text", sens_min_pct = "text",
         sens_max_pct = "text", spec_min_pct = "text", spec_max_pct = "text"), overwrite = ov)

  declare_template("da.caveat.datadriven_cutpoint",
    "The cut-off reported here was selected in the same dataset in which its accuracy was estimated. Data-driven selection of an optimal cut-off is known to produce overly optimistic estimates of sensitivity and specificity, particularly in small studies; the cut-off and its accuracy should be confirmed in an independent sample before clinical use.",
    list(), overwrite = ov)

  declare_template("da.caveat.predictive_values",
    "Predictive values apply to the prevalence at which they were estimated. Projected values assume that sensitivity and specificity are transportable to the new setting, an assumption that does not always hold.",
    list(), overwrite = ov)

  declare_template("da.caveat.fixed_reader",
    "This analysis treats the index test result as fixed and makes inferences about the sampled participants only. It does not generalise to a population of readers or operators; a multi-reader design and analysis would be required for that.",
    list(), overwrite = ov)

  declare_template("da.caveat.multiplicity",
    "Pairwise comparisons of AUCs were not adjusted for multiplicity.",
    list(), overwrite = ov)

  declare_template("da.legend.roc",
    "Receiver operating characteristic curve for {{index_test}} in the detection of {{target_condition}} ({{n_analysed}} participants, {{n_positive}} with the target condition). The shaded band is the {{conf_pct}}% confidence region for sensitivity, obtained from {{boot_n}} stratified bootstrap replicates. The marked point is the {{cutpoint_kind}} cut-off of {{cutpoint}} {{unit}}. AUC {{auc}}, DeLong {{conf_pct}}% confidence interval.",
    list(index_test = "text", target_condition = "text", n_analysed = list(type = "number", fmt = "%d"),
         n_positive = list(type = "number", fmt = "%d"), conf_pct = "text",
         boot_n = list(type = "number", fmt = "%d"), cutpoint_kind = "text", cutpoint = "text",
         unit = list(type = "text", allow_empty = TRUE), auc = "text"), overwrite = ov)

  declare_template("da.legend.comparison",
    "Receiver operating characteristic curves for {{test_a}} and {{test_b}}, measured in the same {{n_analysed}} participants. AUCs were compared with DeLong's test for two correlated ROC curves ({{p}}).",
    list(test_a = "text", test_b = "text", n_analysed = list(type = "number", fmt = "%d"), p = "p"),
    overwrite = ov)

  declare_template("da.legend.distribution",
    "Distribution of {{index_test}} in participants with and without {{target_condition}}. The vertical line marks the {{cutpoint_kind}} cut-off of {{cutpoint}} {{unit}}.",
    list(index_test = "text", target_condition = "text", cutpoint_kind = "text", cutpoint = "text",
         unit = list(type = "text", allow_empty = TRUE)), overwrite = ov)

  declare_template("da.legend.pauc",
    "Receiver operating characteristic curve for {{index_test}}, with the region evaluated for the partial area under the curve ({{focus}} {{pauc_lo}} to {{pauc_hi}}) shaded. Partial AUC {{pauc}}.",
    list(index_test = "text", focus = "text", pauc_lo = "text", pauc_hi = "text", pauc = "text"),
    overwrite = ov)

  invisible(TRUE)
}

# ============================================================================
# 4. effect_table.R rows (spec section 10)
# ============================================================================

# build_primary_effect_table(): the primary cut-off's Se/Sp/PPV/NPV/accuracy/
# LR+/LR-/DOR/J, one effect_table row each, per the n_unweighted/n_events
# mapping the spec table in section 10 specifies (Se row: n_positive/tp; Sp
# row: n_negative/tn; PPV row: tp+fp/tp; NPV row: tn+fn/tn).
build_primary_effect_table <- function(acc, lr, model_hash, conf_level, cutpoint_note) {
  et <- new_effect_table()
  # model_spec_hash = model_hash on every row (it was accepted as a parameter
  # but never forwarded into add_effect_rows() before this fix, so
  # accuracy_primary.csv's model_spec_hash column was silently NA even
  # though the same hash is present in auc_summary.csv and
  # provenance/spec_used.yaml -- MUST #18 traceability).
  et <- add_effect_rows(et, term = "Sensitivity", analysis_id = "primary_cutpoint", effect_type = "risk",
    estimate = acc$sens, ci_low = acc$sens_lo, ci_high = acc$sens_hi, ci_level = conf_level,
    n_unweighted = acc$n_positive, n_events = acc$tp, test_name = "binom.test", model_spec_hash = model_hash, notes = cutpoint_note)
  et <- add_effect_rows(et, term = "Specificity", analysis_id = "primary_cutpoint", effect_type = "risk",
    estimate = acc$spec, ci_low = acc$spec_lo, ci_high = acc$spec_hi, ci_level = conf_level,
    n_unweighted = acc$n_negative, n_events = acc$tn, test_name = "binom.test", model_spec_hash = model_hash, notes = cutpoint_note)
  et <- add_effect_rows(et, term = "Positive predictive value", analysis_id = "primary_cutpoint", effect_type = "risk",
    estimate = acc$ppv, ci_low = acc$ppv_lo, ci_high = acc$ppv_hi, ci_level = conf_level,
    n_unweighted = acc$n_test_pos, n_events = acc$tp, test_name = "binom.test", model_spec_hash = model_hash,
    notes = paste0(cutpoint_note, "; prevalence-dependent, see pv_by_prevalence table"))
  et <- add_effect_rows(et, term = "Negative predictive value", analysis_id = "primary_cutpoint", effect_type = "risk",
    estimate = acc$npv, ci_low = acc$npv_lo, ci_high = acc$npv_hi, ci_level = conf_level,
    n_unweighted = acc$n_test_neg, n_events = acc$tn, test_name = "binom.test", model_spec_hash = model_hash,
    notes = paste0(cutpoint_note, "; prevalence-dependent, see pv_by_prevalence table"))
  et <- add_effect_rows(et, term = "Overall accuracy", analysis_id = "primary_cutpoint", effect_type = "risk",
    estimate = acc$acc, ci_low = acc$acc_lo, ci_high = acc$acc_hi, ci_level = conf_level,
    n_unweighted = acc$n_analysed, n_events = acc$tp + acc$tn, test_name = "binom.test", model_spec_hash = model_hash, notes = cutpoint_note)
  lr_note <- if (isTRUE(lr$has_zero_cell)) "zero cell present; CI not estimable, see tables/lr_continuity_corrected.{csv,md}" else NA_character_
  et <- add_effect_rows(et, term = "Positive likelihood ratio", analysis_id = "primary_cutpoint", effect_type = "other",
    estimate = if (is.finite(lr$lr_pos)) lr$lr_pos else NA_real_, ci_low = lr$lr_pos_lo, ci_high = lr$lr_pos_hi,
    ci_level = conf_level, n_unweighted = acc$n_analysed, test_name = "Simel 1991 log-normal CI", model_spec_hash = model_hash,
    notes = if (!is.finite(lr$lr_pos)) paste0("LR+ = ", .fmt_num(lr$lr_pos), "; ", lr_note %||% "estimate not finite") else lr_note)
  et <- add_effect_rows(et, term = "Negative likelihood ratio", analysis_id = "primary_cutpoint", effect_type = "other",
    estimate = if (is.finite(lr$lr_neg)) lr$lr_neg else NA_real_, ci_low = lr$lr_neg_lo, ci_high = lr$lr_neg_hi,
    ci_level = conf_level, n_unweighted = acc$n_analysed, test_name = "Simel 1991 log-normal CI", model_spec_hash = model_hash,
    notes = if (!is.finite(lr$lr_neg)) paste0("LR- = ", .fmt_num(lr$lr_neg), "; ", lr_note %||% "estimate not finite") else lr_note)
  et <- add_effect_rows(et, term = "Diagnostic odds ratio", analysis_id = "primary_cutpoint", effect_type = "other",
    estimate = if (is.finite(lr$dor)) lr$dor else NA_real_, ci_low = lr$dor_lo, ci_high = lr$dor_hi,
    ci_level = conf_level, n_unweighted = acc$n_analysed, test_name = "log-odds-ratio delta-method CI", model_spec_hash = model_hash,
    notes = if (!is.finite(lr$dor)) paste0("DOR = ", .fmt_num(lr$dor), "; ", lr_note %||% "estimate not finite") else lr_note)
  et <- add_effect_rows(et, term = "Youden index J", analysis_id = "primary_cutpoint", effect_type = "other",
    estimate = acc$youden_j, ci_low = NA_real_, ci_high = NA_real_, ci_level = conf_level,
    n_unweighted = acc$n_analysed, test_name = "sensitivity + specificity - 1 (DA-M02)", model_spec_hash = model_hash,
    notes = "No CI computed for J in the primary analysis; see cutpoint_optimism table for the data-driven cut-off's bootstrap interval.")
  et
}

# build_auc_effect_table(): one row per index test's full AUC (spec section 10:
# analysis_id "roc", effect_type "c_index"). n_unweighted is a required
# effect_table column (EFFECT_TABLE_SCHEMA), so n_analysed must be supplied.
build_auc_effect_table <- function(auc_fit, index_label, model_hash, conf_level, n_analysed) {
  et <- new_effect_table()
  add_effect_rows(et, term = index_label, analysis_id = "roc", effect_type = "c_index",
    estimate = auc_fit$auc, ci_low = auc_fit$ci_low, ci_high = auc_fit$ci_high, ci_level = conf_level,
    n_unweighted = n_analysed, test_name = auc_fit$method, model_spec_hash = model_hash)
}

# build_pauc_effect_table(): one row for the partial AUC (spec section 9
# Table 5: "AUC + DeLong CI (+ pAUC and its bootstrap CI)"). analysis_id
# "pauc" keeps it distinguishable from the full-AUC "roc" row in the same
# table; the focus/range/replicate count are recorded in `notes` since
# effect_table.R has no dedicated columns for them.
build_pauc_effect_table <- function(pauc_fit, index_label, model_hash, conf_level, n_analysed) {
  et <- new_effect_table()
  add_effect_rows(et, term = index_label, analysis_id = "pauc", effect_type = "c_index",
    estimate = pauc_fit$auc, ci_low = pauc_fit$ci_low, ci_high = pauc_fit$ci_high, ci_level = conf_level,
    n_unweighted = n_analysed, test_name = pauc_fit$method, model_spec_hash = model_hash,
    notes = sprintf("Partial AUC over %s %.2f-%.2f; inference from %d stratified bootstrap replicates (seed %d).",
      pauc_fit$focus, min(pauc_fit$range), max(pauc_fit$range), pauc_fit$boot_n, pauc_fit$seed))
}

# build_comparison_effect_table(): paired DeLong AUC comparison row
# (analysis_id "delong_comparison", effect_type "prop_diff" per spec section 10).
build_comparison_effect_table <- function(cmp, label_a, label_b, conf_level, n_analysed) {
  et <- new_effect_table()
  add_effect_rows(et, term = sprintf("%s vs %s", label_a, label_b), analysis_id = "delong_comparison",
    effect_type = "prop_diff", estimate = cmp$auc_diff, ci_low = cmp$ci_low, ci_high = cmp$ci_high,
    ci_level = conf_level, p_value = cmp$p_value, test_name = cmp$test_name, n_unweighted = n_analysed)
}

# ============================================================================
# 5. STARD 2015 checklist (section 7; BMJ 2015;351:h5527 Table 1, PMID 26511519,
# transcribed verbatim -- see references/stard-2015-checklist.md for the same
# text with its section headers, kept in sync by hand).
# ============================================================================

STARD_ITEMS <- list(
  list(no = "1", section = "Title or abstract", text = "Identification as a study of diagnostic accuracy using at least one measure of accuracy (such as sensitivity, specificity, predictive values, or AUC)"),
  list(no = "2", section = "Abstract", text = "Structured summary of study design, methods, results, and conclusions"),
  list(no = "3", section = "Introduction", text = "Scientific and clinical background, including the intended use and clinical role of the index test"),
  list(no = "4", section = "Introduction", text = "Study objectives and hypotheses"),
  list(no = "5", section = "Methods - Study design", text = "Whether data collection was planned before the index test and reference standard were performed (prospective study) or after (retrospective study)"),
  list(no = "6", section = "Methods - Participants", text = "Eligibility criteria"),
  list(no = "7", section = "Methods - Participants", text = "On what basis potentially eligible participants were identified"),
  list(no = "8", section = "Methods - Participants", text = "Where and when potentially eligible participants were identified (setting, location, and dates)"),
  list(no = "9", section = "Methods - Participants", text = "Whether participants formed a consecutive, random, or convenience series"),
  list(no = "10a", section = "Methods - Test methods", text = "Index test, in sufficient detail to allow replication"),
  list(no = "10b", section = "Methods - Test methods", text = "Reference standard, in sufficient detail to allow replication"),
  list(no = "11", section = "Methods - Test methods", text = "Rationale for choosing the reference standard (if alternatives exist)"),
  list(no = "12a", section = "Methods - Test methods", text = "Definition of and rationale for test positivity cut-offs or result categories of the index test, distinguishing pre-specified from exploratory"),
  list(no = "12b", section = "Methods - Test methods", text = "...of the reference standard, distinguishing pre-specified from exploratory"),
  list(no = "13a", section = "Methods - Test methods", text = "Whether clinical information and reference standard results were available to the performers or readers of the index test"),
  list(no = "13b", section = "Methods - Test methods", text = "Whether clinical information and index test results were available to the assessors of the reference standard"),
  list(no = "14", section = "Methods - Analysis", text = "Methods for estimating or comparing measures of diagnostic accuracy"),
  list(no = "15", section = "Methods - Analysis", text = "How indeterminate index test or reference standard results were handled"),
  list(no = "16", section = "Methods - Analysis", text = "How missing data on the index test and reference standard were handled"),
  list(no = "17", section = "Methods - Analysis", text = "Any analyses of variability in diagnostic accuracy, distinguishing pre-specified from exploratory"),
  list(no = "18", section = "Methods - Analysis", text = "Intended sample size and how it was determined"),
  list(no = "19", section = "Results - Participants", text = "Flow of participants, using a diagram"),
  list(no = "20", section = "Results - Participants", text = "Baseline demographic and clinical characteristics of participants"),
  list(no = "21a", section = "Results - Participants", text = "Distribution of severity of disease in those with the target condition"),
  list(no = "21b", section = "Results - Participants", text = "Distribution of alternative diagnoses in those without the target condition"),
  list(no = "22", section = "Results - Participants", text = "Time interval and any clinical interventions between index test and reference standard"),
  list(no = "23", section = "Results - Test results", text = "Cross tabulation of the index test results (or their distribution) by the results of the reference standard"),
  list(no = "24", section = "Results - Test results", text = "Estimates of diagnostic accuracy and their precision (such as 95% confidence intervals)"),
  list(no = "25", section = "Results - Test results", text = "Any adverse events from performing the index test or the reference standard"),
  list(no = "26", section = "Discussion", text = "Study limitations, including sources of potential bias, statistical uncertainty, and generalisability"),
  list(no = "27", section = "Discussion", text = "Implications for practice, including the intended use and clinical role of the index test"),
  list(no = "28", section = "Other information", text = "Registration number and name of registry"),
  list(no = "29", section = "Other information", text = "Where the full study protocol can be accessed"),
  list(no = "30", section = "Other information", text = "Sources of funding and other support; role of funders")
)

# STARD_AUTO_FILLABLE: the 8 items the engine has real data for (spec section
# 7.2). Everything else is emitted as an explicit
# "[TO BE COMPLETED BY AUTHORS: ...]" placeholder -- never guessed
# (MUST #15 / NEVER #16, the ZERO-fabrication line).
STARD_AUTO_FILLABLE <- c("12a", "14", "15", "16", "17", "19", "23", "24")

# stard_checklist_table(): data.frame(No, Section, Item, Status) ready for
# render_md_table(). `filled` is a named list keyed by item number giving the
# actual auto-filled text for the 8 items above (see run_diagacc.R for how
# each is assembled from the run's own numbers).
stard_checklist_table <- function(filled) {
  rows <- lapply(STARD_ITEMS, function(it) {
    status <- if (it$no %in% STARD_AUTO_FILLABLE) {
      filled[[it$no]] %||% sprintf("[TO BE COMPLETED BY AUTHORS: %s]", it$text)
    } else {
      sprintf("[TO BE COMPLETED BY AUTHORS: %s]", it$text)
    }
    data.frame(No = it$no, Section = it$section, Item = it$text, Status = status, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# ============================================================================
# 6. Participant-flow table rendering (STARD 19 / section 7.3 / DA-02)
# ============================================================================

participant_flow_table <- function(flow) {
  data.frame(
    Stage = c("Input records", "Excluded: index test missing", "Excluded: reference standard missing",
             "Excluded: index test indeterminate", "Excluded: reference standard indeterminate",
             "Excluded: other", "Analysed", "  with target condition (reference standard positive)",
             "  without target condition (reference standard negative)"),
    N = c(flow$n_input, flow$n_excl_missing_index, flow$n_excl_missing_reference,
         flow$n_excl_indeterminate_index, flow$n_excl_indeterminate_reference, flow$n_excl_other,
         flow$n_analysed, flow$n_positive, flow$n_negative),
    stringsAsFactors = FALSE)
}

# ============================================================================
# 7. Provenance
# ============================================================================

# write_provenance(): session_info.txt (sessionInfo()) + spec_used.yaml
# (every parameter that determined this run's numbers, plus any override).
# Matches the rcs-analysis convention of always writing a plain-text
# sessionInfo() dump for reproducibility.
write_provenance <- function(outdir, params, overrides = list()) {
  dir.create(file.path(outdir, "provenance"), showWarnings = FALSE, recursive = TRUE)
  utils::capture.output(print(utils::sessionInfo()),
                        file = file.path(outdir, "provenance", "session_info.txt"))
  yaml_lines <- c("# spec_used.yaml -- every parameter that determined this run's numbers", "")
  for (nm in names(params)) {
    v <- params[[nm]]
    vtxt <- if (is.null(v)) "null" else paste(format(v, trim = TRUE), collapse = ",")
    yaml_lines <- c(yaml_lines, sprintf("%s: %s", nm, vtxt))
  }
  if (length(overrides)) {
    yaml_lines <- c(yaml_lines, "", "overrides:")
    for (nm in names(overrides)) yaml_lines <- c(yaml_lines, sprintf("  %s: %s", nm, format(overrides[[nm]])))
  }
  writeLines(enc2utf8(yaml_lines), file.path(outdir, "provenance", "spec_used.yaml"), useBytes = TRUE)
  invisible(TRUE)
}
