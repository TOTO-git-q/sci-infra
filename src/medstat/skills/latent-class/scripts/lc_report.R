# lc_report.R -- Methods/Results drafting, by-class Table 1 (Sinha 2021's
# class-defining/external split), class-naming rules, and the class-outcome
# effect table + forest hand-off for the latent-class skill. ASCII only
# (see _shared/docs/CONVENTIONS.md rule 2).
#
# Assumes the caller has already source()'d _shared/scripts/report_engine.R,
# effect_table.R, forest.R, render_md.R before this file (run_lca.R does).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ============================================================ report_engine templates
#' Register the lc.* template family (P2 sec 3.4's verbatim template
#' library). Call once per session; declare_template(overwrite=TRUE) so a
#' re-run in the same R session (e.g. tests) does not hit
#' MS_TEMPLATE_ALREADY_EXISTS.
register_lc_templates <- function() {
  declare_template(
    id = "lc.entropy.report",
    text = "Relative entropy for the {{k}}-class solution was {{entropy}}, indicating {{quality}} separation between classes; entropy was used to describe classification uncertainty and not as a criterion for selecting the number of classes.",
    slots = list(k = "text", entropy = list(type = "number", fmt = "%.3f"), quality = "text"),
    overwrite = TRUE)
  declare_template(
    id = "lc.entropy.low",
    # E10: {{method}} is now a complete clause chosen per --step by run_lca.R
    # (lc_entropy_low_clause()); modal assignment must NOT be described as
    # propagating uncertainty.
    text = "This falls below the 0.80 threshold at which one- and three-step estimates are expected to agree; {{method}}",
    slots = list(method = "text"),
    overwrite = TRUE)
  # appa_note carries the conditional parenthetical -- "(all >= 0.70)" is
  # only true when every class actually cleared the 0.70 APPA floor; when it
  # did not, the sentence must say so instead of asserting the opposite of a
  # number three words earlier in the same clause. occ_note is an optional
  # trailing sentence flagging any class below Lennon 2018's OCC 5.0
  # adequacy threshold (allow_empty=TRUE: most runs have nothing to add).
  declare_template(
    id = "lc.appa.report",
    text = "Average posterior probabilities of assignment ranged from {{appa_min}} to {{appa_max}} across classes ({{appa_note}}), and odds of correct classification ranged from {{occ_min}} to {{occ_max}}.{{occ_note}}",
    slots = list(appa_min = list(type = "number", fmt = "%.3f"), appa_max = list(type = "number", fmt = "%.3f"),
                 occ_min = list(type = "number", fmt = "%.2f"), occ_max = list(type = "number", fmt = "%.2f"),
                 appa_note = "text", occ_note = list(type = "text", allow_empty = TRUE)),
    overwrite = TRUE)
  declare_template(
    id = "lc.methods.weights",
    # BLOCKER-4 fix: the previous wording ("All subsequent associations ...
    # were estimated using survey-weighted models") was true of the FITTING
    # ENGINE'S limitation (no mixture-model implementation accepts survey
    # weights) but false as a description of the class-to-outcome step --
    # that step ALSO fits unweighted comparison arms (modal, pseudo-class
    # draws, posterior-probability-weighted) which this module reports
    # alongside the survey-weighted arm, never in its place. This sentence
    # now names the primary arm it actually describes and says the other
    # arms are reported too, matching what tables/*_class_outcome.csv
    # actually contains.
    text = "{{mode}} models were estimated on the unweighted analytic sample (n = {{n}}), because no maximum-likelihood implementation available in R accepts non-integer survey weights for finite mixture models. Class prevalences are therefore reported both unweighted and as survey-weighted proportions of the modal class assignment. The primary class-to-outcome estimate for {{outcome}} was a survey-weighted model accounting for the {{design}} design, using {{strata}}, {{psu}}, and {{weight}}, with {{df}} degrees of freedom; unweighted modal-assignment, pseudo-class-draws, and posterior-probability-weighted estimates are reported alongside for comparison, not in place of the survey-weighted estimate.",
    slots = list(mode = "text", n = list(type = "number", fmt = "%d"), outcome = "text", design = "text",
                 strata = "text", psu = "text", weight = "text", df = "text"),
    overwrite = TRUE)
}

#' entropy -> qualitative word for the lc.entropy.report {{quality}} slot.
entropy_quality_word <- function(entropy) {
  if (is.na(entropy)) return("undetermined")
  if (entropy >= 0.80) "clear" else if (entropy >= 0.50) "moderate, non-negligible" else "poor"
}

#' E7: CI level label (percent) recorded on the effect-table rows (95 when absent).
.lc_ci_pct <- function(rows) {
  lv <- suppressWarnings(as.numeric(rows$ci_level))
  lv <- lv[is.finite(lv)]
  format(100 * (if (length(lv)) lv[1] else 0.95), trim = TRUE)
}

#' Render the manuscript's primary class-to-outcome estimates as one row per
#' contrast and one effect/P-value pair per fitted model tier. The canonical
#' CSV retains all arms and its schema fields for provenance; this display
#' table deliberately excludes implementation metadata and sensitivity arms.
class_outcome_primary_display <- function(et, model_tier_ids) {
  terms <- unique(as.character(et$term))
  out <- data.frame("Class-membership contrast" = terms, stringsAsFactors = FALSE, check.names = FALSE)
  for (id in model_tier_ids) {
    rows <- et[et$analysis_id == id & grepl("primary=TRUE", et$notes, fixed = TRUE), , drop = FALSE]
    effect_type <- if (nrow(rows)) rows$effect_type[1] else "Effect"
    effect_col <- sprintf("%s %s (%s%% CI)", analysis_id_prose(id), effect_type, .lc_ci_pct(rows))
    p_col <- sprintf("%s P value", analysis_id_prose(id))
    out[[effect_col]] <- vapply(terms, function(term) {
      r <- rows[rows$term == term, , drop = FALSE]
      if (!nrow(r)) return("--")
      sprintf("%.2f (%s)", r$estimate[1], fmt_ci(r$ci_low[1], r$ci_high[1]))
    }, character(1))
    out[[p_col]] <- vapply(terms, function(term) {
      r <- rows[rows$term == term, , drop = FALSE]
      if (!nrow(r)) return("--")
      fmt_p(r$p_value[1], style = "bare")
    }, character(1))
  }
  out
}

#' Render non-primary uncertainty-handling arms as a clearly marked
#' supplementary sensitivity table with reader-facing labels only.
class_outcome_sensitivity_display <- function(et) {
  rows <- et[!grepl("primary=TRUE", et$notes, fixed = TRUE), , drop = FALSE]
  if (!nrow(rows)) return(data.frame("Class-membership contrast" = character(0), stringsAsFactors = FALSE, check.names = FALSE))
  panel <- sub(".*panel=([^;]+);.*", "\\1", rows$notes)
  out <- data.frame(
    "Class-membership contrast" = rows$term,
    "Model" = analysis_id_prose(rows$analysis_id),
    "Sensitivity analysis" = panel,
    "P value" = vapply(rows$p_value, fmt_p, character(1), style = "bare"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  ci_txt <- vapply(seq_len(nrow(rows)), function(i) fmt_ci(rows$ci_low[i], rows$ci_high[i]), character(1))
  out[[sprintf("%s (%s%% CI)", rows$effect_type[1], .lc_ci_pct(rows))]] <- sprintf("%.2f (%s)", rows$estimate, ci_txt)
  out
}

# ============================================================ by-class Table 1 (P2 sec 9.2, MUST-7)
#' Sinha 2021's circularity guardrail, operationalized: class-defining
#' indicators (block A) NEVER carry a P-value (the between-class difference
#' is constructive, not a finding); external characteristics (block B) get a
#' normal descriptive test. block A is additionally ranked by between-class
#' divergence (P2 sec 9.2's "most divergent among the classes"), the
#' quantity naming (sec 9.4) is supposed to be based on.
#'
#' data: full analytic data.frame. indicator_vars: the vars in the
#' measurement model (block A). external_vars: everything else worth
#' describing by class (block B). class: integer vector, 1..k, ALREADY
#' relabeled (apply_class_relabel()).
table1_by_class <- function(data, indicator_vars, external_vars, class, class_labels = NULL) {
  k <- length(unique(stats::na.omit(class)))
  cls_f <- factor(class)

  .divergence <- function(x) {
    if (is.numeric(x) && !.is_binary01(x)) {
      # between-class SS / total SS -- eta-squared-like divergence measure.
      ok <- !is.na(x) & !is.na(class)
      if (sum(ok) < k + 1) return(NA_real_)
      fit <- tryCatch(stats::aov(x[ok] ~ cls_f[ok]), error = function(e) NULL)
      if (is.null(fit)) return(NA_real_)
      ss <- stats::anova(fit)[["Sum Sq"]]
      if (length(ss) < 2 || sum(ss) == 0) return(NA_real_)
      ss[1] / sum(ss)
    } else {
      tab <- table(x, cls_f)
      if (any(dim(tab) < 2)) return(NA_real_)
      suppressWarnings(unname(stats::chisq.test(tab)$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
    }
  }

  # A numeric column holding only {0, 1} (a common coded-binary shape, e.g.
  # 0/1 mortality/exposure flags) is a BINARY variable, not a continuous one
  # -- "mean (SD)" on 0/1 data reports something that looks like a
  # continuous summary (e.g. "0.12 (0.33)") but is actually just the
  # proportion and its implied SD, which misleads a reader expecting a
  # measurement scale. Route it through the same n (%) + chi-square/Fisher
  # path as any other categorical variable instead.
  .is_binary01 <- function(x) {
    if (!is.numeric(x)) return(FALSE)
    u <- unique(x[!is.na(x)])
    length(u) > 0 && all(u %in% c(0, 1))
  }

  .describe <- function(x, with_p) {
    if (is.numeric(x) && !.is_binary01(x)) {
      by_cls <- tapply(x, cls_f, function(v) sprintf("%.2f (%.2f)", mean(v, na.rm = TRUE), stats::sd(v, na.rm = TRUE)))
      p <- if (with_p && k >= 2) {
        ok <- !is.na(x) & !is.na(class)
        tryCatch(if (k == 2) stats::t.test(x[ok] ~ cls_f[ok])$p.value else stats::oneway.test(x[ok] ~ cls_f[ok])$p.value,
                 error = function(e) NA_real_)
      } else NA_real_
      list(by_class = by_cls, p_value = p, test = if (is.na(p)) NA_character_ else if (k == 2) "t.test" else "oneway.test")
    } else {
      tab <- table(x, cls_f)
      pct <- prop.table(tab, margin = 2) * 100
      by_cls <- stats::setNames(apply(pct, 2, function(col) paste(sprintf("%.1f%%", col), collapse = " / ")), colnames(pct))
      p <- if (with_p && all(dim(tab) >= 2)) {
        tryCatch({
          exp_low <- any(suppressWarnings(stats::chisq.test(tab)$expected) < 5)
          if (exp_low) stats::fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value else stats::chisq.test(tab)$p.value
        }, error = function(e) NA_real_)
      } else NA_real_
      list(by_class = by_cls, p_value = p, test = if (is.na(p)) NA_character_ else "chisq_or_fisher")
    }
  }

  class_col_names <- paste0("class_", sort(unique(stats::na.omit(class))))
  build_block <- function(vars, with_p) {
    rows <- list()
    for (v in vars) {
      x <- data[[v]]
      d <- .describe(x, with_p = with_p)
      div <- .divergence(x)
      row_df <- data.frame(variable = v, stringsAsFactors = FALSE)
      for (cn in class_col_names) {
        cls_id <- sub("^class_", "", cn)
        row_df[[cn]] <- if (cls_id %in% names(d$by_class)) unname(d$by_class[[cls_id]]) else NA_character_
      }
      row_df$p_value <- d$p_value
      row_df$test <- d$test
      row_df$divergence <- div
      rows[[v]] <- row_df
    }
    out <- do.call(rbind, rows)
    if (!is.null(out)) rownames(out) <- NULL
    out
  }

  block_a <- build_block(indicator_vars, with_p = FALSE)
  if (!is.null(block_a)) {
    block_a$p_value <- NA_real_ # LC-09: hard-enforced NA regardless of what build_block computed
    block_a <- block_a[order(-block_a$divergence), , drop = FALSE]
  }
  block_b <- build_block(external_vars, with_p = TRUE)

  list(block_a = block_a, block_b = block_b,
       note_a = "Block A: class-defining indicators (entered the measurement model). Between-class differences here are constructive by design, not a finding (Sinha 2021, PMID 33165028); no P-value is reported. Rows are ranked by between-class divergence, the basis for class naming.",
       note_b = "Block B: external characteristics (not part of the measurement model). Normal descriptive comparison across classes.")
}

# ============================================================ class naming (P2 sec 9.4, MUST/NEVER, QC LC-10)
LC_BANNED_LABEL_WORDS <- c("good", "poor", "bad", "healthy", "unhealthy", "favourable", "favorable",
                            "unfavourable", "unfavorable", "at-risk", "at risk", "best", "worst",
                            "normal", "abnormal", "ideal", "optimal", "suboptimal")

#' Reject a proposed class label containing a value-judgment word (MUST/NEVER
#' sec 9.4). Returns character(0) if clean, else the offending word(s).
check_label_value_judgment <- function(label) {
  hits <- LC_BANNED_LABEL_WORDS[vapply(LC_BANNED_LABEL_WORDS, function(w) grepl(paste0("\\b", w, "\\b"), label, ignore.case = TRUE), logical(1))]
  hits
}

# ============================================================ class -> outcome effect table (P2 sec 7.5/9.3)
#' Build the class -> outcome EFFECT_TABLE_SCHEMA rows for one model tier,
#' with all uncertainty-handling arms available in the SAME table (P2 sec
#' 7.5's "all estimates in the table, primary flagged"). Four possible arms:
#' modal assignment (naive classify-analyze), pseudo-class draws (Rubin-
#' combined), a TRUE posterior-probability-weighted fit (MUST-9 -- case
#' weights = posterior probability, fit once on the stacked data,
#' lc_core.R::posterior_weighted_rows()), and, only when a complex survey
#' design was declared, a SEPARATE survey-weighted fit (weighted=TRUE,
#' design_df set) -- these are two different kinds of "weighted" and must
#' never collapse into one arm or one arm's numbers get labelled with the
#' other's assumptions. `primary` is set on whichever arm matches
#' `step_method` (three_step_pcd -> pseudo-class draws, three_step_modal ->
#' modal, one_step -> pseudo-class draws as the closest implemented
#' approximation, since a true one-step model is not implemented) so the
#' drafted prose and this table can never name different numbers as "the"
#' estimate (M3: `--step` used to change only the prose).
build_class_outcome_rows <- function(et, analysis_id, effect_type, ratio, modal_est, pcd_est,
                                      posterior_weighted_est, weighted_est, reference_class_label,
                                      n_unweighted, class_pct, class_n, step_method, design_df = NA_real_,
                                      primary_panel_override = NULL, alpha = 0.05) {
  # primary_panel_override (BLOCKER-4, MUST-10): when a complex survey
  # design is declared, the design-appropriate primary estimator is the
  # survey-weighted arm, not whichever unweighted arm --step names -- the
  # caller passes "Survey-weighted" here whenever that arm was actually
  # fit successfully for this tier; NULL falls back to the ordinary
  # --step-based choice below (unchanged behaviour when no design is
  # declared, or the survey-weighted fit for this tier failed).
  primary_panel <- primary_panel_override %||% switch(step_method,
    three_step_pcd = "Pseudo-class draws", three_step_modal = "Modal assignment",
    one_step = "Pseudo-class draws", "Pseudo-class draws")
  add <- function(rows_df, panel_label, weighted_flag, design_df_val = NA_real_) {
    if (is.null(rows_df) || !nrow(rows_df)) return(et)
    est <- if (ratio) exp(rows_df$estimate) else rows_df$estimate
    # E7 (verified defect): the interval used a hard-coded 1.96 / pnorm for every
    # arm and ignored --alpha. Now: --alpha is honoured everywhere
    # (qnorm(1 - alpha/2)); the survey-weighted arm uses the design degrees of
    # freedom (qt(1 - alpha/2, design_df), 2*pt(-|z|, design_df)), as survey::svyglm
    # / confint do. ci_level is recorded on every row.
    use_t <- !is.null(design_df_val) && is.finite(design_df_val) && design_df_val > 0
    crit <- if (use_t) stats::qt(1 - alpha / 2, design_df_val) else stats::qnorm(1 - alpha / 2)
    lo  <- if (ratio) exp(rows_df$estimate - crit * rows_df$se) else rows_df$estimate - crit * rows_df$se
    hi  <- if (ratio) exp(rows_df$estimate + crit * rows_df$se) else rows_df$estimate + crit * rows_df$se
    zstat <- rows_df$estimate / rows_df$se
    p   <- if (use_t) 2 * stats::pt(-abs(zstat), design_df_val) else 2 * stats::pnorm(-abs(zstat))
    primary <- identical(panel_label, primary_panel)
    add_effect_rows(et, term = rows_df$term, analysis_id = analysis_id, effect_type = effect_type,
                     estimate = est, ci_low = lo, ci_high = hi, ci_level = 1 - alpha, p_value = p, n_unweighted = n_unweighted,
                     weighted = weighted_flag, design_df = design_df_val,
                     notes = sprintf("panel=%s; primary=%s; reference=%s", panel_label, primary, reference_class_label))
  }
  et <- add(modal_est, "Modal assignment", FALSE)
  et <- add(pcd_est, "Pseudo-class draws", FALSE)
  et <- add(posterior_weighted_est, "Posterior-probability-weighted", FALSE)
  et <- add(weighted_est, "Survey-weighted", TRUE, design_df)
  et
}

#' BLOCKER-1 fix: subset a class-to-outcome effect table (which stacks EVERY
#' fitted model tier's rows, model1/model2/model3, for the same term) down
#' to exactly ONE tier's rows before handing it to forest_plot(preset =
#' "multi-method"), and attach the forest-ready `panel` column. Previously
#' the multi-method forest figure was built from the WHOLE (multi-tier)
#' effect table -- forest.R's .forest_panels() takes the FIRST non-missing
#' row per (panel, term), which is whichever tier's rows were appended to
#' `et` first (e.g. model1/crude, if --model1 was given), not the tier the
#' drafted Results/table footnote actually name. `tier_id` should be the
#' SAME tier the caller reports elsewhere (this module's primary_tier_id),
#' so the figure, the table, and the drafted text can never disagree about
#' which contrast is shown.
effect_table_for_forest <- function(et, tier_id) {
  et_fp <- et[et$analysis_id == tier_id, , drop = FALSE]
  et_fp$panel <- sub(".*panel=([^;]+);.*", "\\1", et_fp$notes)
  # Keep a long class contrast legible in the forest's first column without
  # changing the stored term or any fitted/result-table value.
  et_fp$label <- sub(" vs ", "\nvs ", et_fp$term, fixed = TRUE)
  et_fp
}

#' Reader-facing forest labels derived from the fitted outcome family.
#'
#' The shared renderer owns the forest mechanics; this module supplies the
#' outcome-specific language so the plot names its actual estimand and makes
#' the dashed ratio/difference null line self-explanatory.
lc_forest_figure_labels <- function(eff, alpha = 0.05) {
  word <- paste0(toupper(substr(eff$word, 1, 1)), substr(eff$word, 2, nchar(eff$word)))
  pct <- format(100 * (1 - alpha), trim = TRUE)  # E7: honour --alpha in the figure label
  list(
    effect_label = sprintf("%s (%s%% CI)", word, pct),
    xlab = sprintf("%s (%s%% CI); dashed line = null (%s = %s)", word, pct, eff$abbr, eff$null)
  )
}

#' Extends build_forest_footnote()'s output with the potted reference-class
#' line P2 sec 13.6 open_issue #3 asks _shared to eventually own natively;
#' until then this module supplies it as an `extra=` line so nothing in
#' _shared needs editing.
lc_reference_note <- function(reference_label, reference_pct, reference_n, uncertainty_method) {
  sprintf("Reference class: %s (%.1f%% of the analytic sample, n=%d); class-membership uncertainty handled via %s.",
          reference_label, reference_pct, reference_n, uncertainty_method)
}
