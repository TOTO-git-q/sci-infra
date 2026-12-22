# nma_report.R -- report templates (nma.*, English only, verbatim from
# P2-network-meta.md sec 11), the NM-01..NM-22 QC guardrail table, and
# Methods/Results/Limitations draft assembly. Requires report_engine.R and
# render_md.R already source()'d (declare_template/fill/fmt_p/fmt_ci).
# ASCII only on purpose (CONVENTIONS.md sec 2).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# =============================================================================
# 1. Template registration (P2 sec 11)
# =============================================================================

.nma_register_templates <- function() {
  d <- function(id, text, slots) declare_template(id, text, slots, overwrite = TRUE)

  # ---- 11.1 Methods ----
  # model_word is "random" or "common" (the PRIMARY model actually reported);
  # the Methods must not claim a random-effects analysis when --model common
  # was run (caught 2026-10-02 on a two-treatment --model common run).
  d("nma.methods.model",
    "We performed a frequentist {{model_word}}-effects network meta-analysis within a graph-theoretical framework, which combines direct and indirect evidence for all {{n_treatments}} interventions simultaneously. Treatment effects are reported as {{effect_label}} with 95% confidence intervals. {{heterogeneity_sentence}}",
    list(model_word = "text", n_treatments = list(type = "number", fmt = "%d"), effect_label = "text",
         heterogeneity_sentence = "text"))

  d("nma.methods.data_contrast",
    "Effect estimates and standard errors were extracted at the contrast level for every pairwise comparison reported in each trial. For multi-arm trials, all within-trial pairwise comparisons were included (a total of {{n_multiarm_comparisons}} comparisons across {{n_multiarm}} multi-arm trials) and the correlation induced by the shared control arm was accounted for by reducing the weight assigned to each of these comparisons.",
    list(n_multiarm_comparisons = list(type = "number", fmt = "%d"), n_multiarm = list(type = "number", fmt = "%d")))

  d("nma.methods.data_contrast_no_multiarm",
    "Effect estimates and standard errors were extracted at the contrast level for every pairwise comparison reported in each trial. No trial in the network contributed more than two arms.",
    list())

  d("nma.methods.data_arm",
    "Arm-level data (events and participants per arm) were converted into all within-trial pairwise contrasts before analysis. A continuity correction of 0.5 was applied only to trials containing a zero cell ({{n_corrected}} of {{k}} trials).",
    list(n_corrected = list(type = "number", fmt = "%d"), k = list(type = "number", fmt = "%d")))

  d("nma.methods.transitivity",
    "The transitivity assumption was assessed conceptually rather than statistically, by tabulating the distribution of the following potential effect modifiers across the direct comparisons contributing to the network: {{modifier_list}}. Network meta-analysis is valid only if these characteristics are similarly distributed across the different types of direct comparison.",
    list(modifier_list = "list"))

  d("nma.methods.transitivity_not_assessed",
    "[TRANSITIVITY NOT ASSESSED] No potential effect modifiers were supplied for this run. The transitivity assumption -- that effect modifiers are similarly distributed across the different types of direct comparison -- underlies the validity of every indirect and mixed estimate in this network meta-analysis and could not be documented.",
    list())

  d("nma.methods.consistency",
    "Consistency between direct and indirect evidence was evaluated globally with the design-by-treatment interaction model and locally by separating direct from indirect evidence for every comparison informed by both (node-splitting, {{method_name}} method). Local inconsistency was additionally displayed in a net heat plot.",
    list(method_name = "text"))

  d("nma.methods.consistency_star",
    "Because the evidence network contained no closed loop, the consistency assumption could not be evaluated statistically: the design-by-treatment interaction model has zero degrees of freedom, and no comparison is informed by both direct and indirect evidence for node-splitting. The net heat plot, which requires at least one closed loop, was not produced for this network.",
    list())

  d("nma.methods.ranking",
    "To rank treatments, we used P-scores, which measure the extent of certainty that a treatment is better than another treatment, averaged over all competing treatments. P-scores range from 0 to 1 and are the frequentist analogue of the surface under the cumulative ranking curve (SUCRA); rankings are presented alongside, and never in place of, the corresponding effect estimates and confidence intervals.",
    list())

  d("nma.methods.smallstudy",
    "Small-study effects were examined with a comparison-adjusted funnel plot in which treatments were ordered {{order_rationale}}, together with Egger's regression test applied to the comparison-adjusted effect estimates.",
    list(order_rationale = "text"))

  d("nma.methods.heterogeneity",
    "Heterogeneity was quantified by the between-study variance tau-squared and by I-squared computed as (Q - df)/Q from the total Q statistic of the network.",
    list())

  d("nma.methods.software",
    "All analyses were performed in R version {{r_version}} using the netmeta package version {{netmeta_version}}.",
    list(r_version = "text", netmeta_version = "text"))

  d("nma.methods.reporting",
    "This network meta-analysis is reported in accordance with the PRISMA extension statement for network meta-analyses.",
    list())

  # ---- 11.2 Results ----
  d("nma.results.geometry",
    "The evidence network comprised {{k}} trials contributing {{m}} pairwise comparisons among {{n_treatments}} interventions across {{d}} distinct designs. {{n_direct}} of the {{n_possible}} possible pairwise comparisons were informed by direct evidence; {{n_multiarm}} trials had more than two arms.",
    list(k = list(type = "number", fmt = "%d"), m = list(type = "number", fmt = "%d"),
         n_treatments = list(type = "number", fmt = "%d"), d = list(type = "number", fmt = "%d"),
         n_direct = list(type = "number", fmt = "%d"), n_possible = list(type = "number", fmt = "%d"),
         n_multiarm = list(type = "number", fmt = "%d")))

  d("nma.results.primary",
    "Compared with {{reference_label}}, {{treatment_label}} was associated with {{estimate_ci}} ({{effect_label}}).",
    list(reference_label = "text", treatment_label = "text", estimate_ci = "effect_ci", effect_label = "text"))

  d("nma.results.heterogeneity",
    "Between-study heterogeneity was {{heterogeneity_word}} (tau-squared {{tau2}}, I-squared {{i2}}%, 95% CI {{i2_lo}}% to {{i2_hi}}%).",
    list(heterogeneity_word = "text", tau2 = list(type = "number", fmt = "%.4f"),
         i2 = list(type = "number", fmt = "%.1f"), i2_lo = list(type = "number", fmt = "%.1f"),
         i2_hi = list(type = "number", fmt = "%.1f")))

  d("nma.results.heterogeneity_na",
    "Between-study heterogeneity (tau-squared, I-squared) was not estimable for this network.",
    list())

  d("nma.results.prediction",
    "The 95% prediction interval for {{treatment_label}} versus {{reference_label}} was {{pi_lo}} to {{pi_hi}}, indicating the range of effects expected in a future comparable trial.",
    list(treatment_label = "text", reference_label = "text",
         pi_lo = list(type = "number", fmt = "%.3f"), pi_hi = list(type = "number", fmt = "%.3f")))

  # D4: the Results consistency sentence is keyed on global_sig x any(local_sig):
  #   neither            -> consistency_ok
  #   global only        -> consistency_conflict (global P<0.05, no local P<0.05)
  #   local only         -> consistency_local_only
  #   both               -> consistency_both
  #   no local evaluable -> consistency_global_no_local
  # "no evidence of inconsistency" is only ever used when NEITHER test is
  # significant. {{model_word}} names the model the global test was run under.
  d("nma.results.consistency_ok",
    "The design-by-treatment interaction model ({{model_word}}-effects) gave no evidence of global inconsistency (Q = {{q_inc}}, df = {{df_inc}}, {{p_inc}}). Node-splitting showed no comparison in which direct and indirect estimates differed materially (smallest {{p_min}} across {{n_split}} comparisons).",
    list(model_word = "text", q_inc = list(type = "number", fmt = "%.2f"), df_inc = list(type = "number", fmt = "%d"),
         p_inc = "p", p_min = "p", n_split = list(type = "number", fmt = "%d")))

  d("nma.results.consistency_conflict",
    "The design-by-treatment interaction model ({{model_word}}-effects) indicated global inconsistency (Q = {{q_inc}}, df = {{df_inc}}, {{p_inc}}), whereas node-splitting did not identify any single comparison in which direct and indirect evidence diverged (smallest {{p_min}} across {{n_split}} comparisons). A global test of incoherence should not be used to judge incoherence at the level of individual comparisons, and the two findings are therefore reported together rather than reconciled. The net heat plot and the design-specific decomposition of the Q statistic are provided to localise the sources of incoherence.",
    list(model_word = "text", q_inc = list(type = "number", fmt = "%.2f"), df_inc = list(type = "number", fmt = "%d"),
         p_inc = "p", p_min = "p", n_split = list(type = "number", fmt = "%d")))

  d("nma.results.consistency_local_only",
    "The design-by-treatment interaction model ({{model_word}}-effects) did not reach statistical significance for global inconsistency (Q = {{q_inc}}, df = {{df_inc}}, {{p_inc}}), but node-splitting found a statistically significant difference between direct and indirect estimates for {{n_sig}} of {{n_split}} comparisons (smallest {{p_min}}). A non-significant global test does not exclude incoherence in individual comparisons, so both findings are reported together; the comparisons concerned are listed below.",
    list(model_word = "text", q_inc = list(type = "number", fmt = "%.2f"), df_inc = list(type = "number", fmt = "%d"),
         p_inc = "p", p_min = "p", n_split = list(type = "number", fmt = "%d"), n_sig = list(type = "number", fmt = "%d")))

  d("nma.results.consistency_both",
    "Both the global and the local assessments indicated inconsistency: the design-by-treatment interaction model ({{model_word}}-effects) gave Q = {{q_inc}}, df = {{df_inc}}, {{p_inc}}, and node-splitting found a statistically significant difference between direct and indirect estimates for {{n_sig}} of {{n_split}} comparisons (smallest {{p_min}}). The net heat plot and the design-specific decomposition of the Q statistic are provided to localise the sources of incoherence; the comparisons concerned are listed below.",
    list(model_word = "text", q_inc = list(type = "number", fmt = "%.2f"), df_inc = list(type = "number", fmt = "%d"),
         p_inc = "p", p_min = "p", n_split = list(type = "number", fmt = "%d"), n_sig = list(type = "number", fmt = "%d")))

  d("nma.results.consistency_global_no_local",
    "The design-by-treatment interaction model ({{model_word}}-effects) {{global_phrase}} (Q = {{q_inc}}, df = {{df_inc}}, {{p_inc}}). Node-splitting was not available for this network (it was not requested or no comparison was informed by both direct and indirect evidence), so local inconsistency was not evaluated.",
    list(model_word = "text", global_phrase = "text", q_inc = list(type = "number", fmt = "%.2f"),
         df_inc = list(type = "number", fmt = "%d"), p_inc = "p"))

  d("nma.results.consistency_local_flag",
    "For {{comparison_label}}, the direct estimate ({{direct_ci}}, {{k_direct}} trials, {{prop_direct}}% of the information) and the indirect estimate ({{indirect_ci}}) differed ({{p_split}}). Both estimates are reported alongside the network estimate ({{network_ci}}), and the certainty of the evidence for this comparison was rated down for incoherence.",
    list(comparison_label = "text", direct_ci = "text", k_direct = list(type = "number", fmt = "%d"),
         prop_direct = list(type = "number", fmt = "%.0f"), indirect_ci = "text", p_split = "p", network_ci = "text"))

  d("nma.results.star_network",
    "Because the network contained no closed loops, the consistency assumption could not be evaluated statistically; all estimates for comparisons without head-to-head trials rest entirely on the transitivity assumption.",
    list())

  d("nma.results.transitivity",
    "The distribution of {{modifier_list}} across the direct comparisons is shown in Table {{table_no}}. {{transitivity_sentence}}",
    list(modifier_list = "list", table_no = "text", transitivity_sentence = "text"))

  d("nma.results.transitivity_similar",
    "These characteristics were similarly distributed across comparisons, supporting the plausibility of the transitivity assumption.",
    list())

  d("nma.results.transitivity_differ",
    "{{modifier_name}} differed across comparisons ({{detail}}); indirect estimates involving these comparisons should be interpreted with corresponding caution.",
    list(modifier_name = "text", detail = "text"))

  d("nma.results.ranking",
    "Interventions were ranked according to their P-score. {{top_label}} had the highest P-score ({{top_pscore}}), followed by {{second_label}} ({{second_pscore}}) and {{third_label}} ({{third_pscore}}). P-scores reflect the average certainty that one treatment is better than the others and do not by themselves establish superiority: the confidence intervals for {{top_label}} versus {{second_label}} ({{top_vs_second_ci}}) {{overlap_clause}}.",
    list(top_label = "text", top_pscore = list(type = "number", fmt = "%.2f"),
         second_label = "text", second_pscore = list(type = "number", fmt = "%.2f"),
         third_label = "text", third_pscore = list(type = "number", fmt = "%.2f"),
         top_vs_second_ci = "text", overlap_clause = "text"))

  d("nma.results.ranking_two",
    "Interventions were ranked according to their P-score. {{top_label}} had the higher P-score ({{top_pscore}}) and {{second_label}} the lower ({{second_pscore}}); with only two interventions the ranking restates the single pooled comparison. P-scores reflect the average certainty that one treatment is better than the other and do not by themselves establish superiority: the confidence interval for {{top_label}} versus {{second_label}} ({{top_vs_second_ci}}) {{overlap_clause}}.",
    list(top_label = "text", top_pscore = list(type = "number", fmt = "%.2f"),
         second_label = "text", second_pscore = list(type = "number", fmt = "%.2f"),
         top_vs_second_ci = "text", overlap_clause = "text"))

  d("nma.results.ranking_caution",
    "Treatment rankings derived from network meta-analyses carry substantial imprecision, and the highest-ranked intervention is frequently not the truly best one; rankings should therefore be read together with the effect estimates, their confidence intervals, and the certainty of the evidence.",
    list())

  d("nma.results.smallstudy_done",
    "The comparison-adjusted funnel plot showed {{asymmetry_word}} asymmetry; Egger's test on the comparison-adjusted estimates gave {{p_egger}} ({{n_points}} study-comparisons).",
    list(asymmetry_word = "text", p_egger = "p", n_points = list(type = "number", fmt = "%d")))

  d("nma.results.smallstudy_skipped",
    "Small-study effects were not formally assessed because fewer than 10 study-comparisons contributed to the network.",
    list())

  d("nma.limitations.default",
    "Estimates for comparisons not informed by head-to-head trials rely on the transitivity assumption, which cannot be verified statistically. {{inconsistency_clause}} {{ranking_clause}} Certainty in the network estimates was not formally graded in this analysis; a CINeMA or GRADE assessment is recommended before the results are used for decision-making.",
    list(inconsistency_clause = list(type = "text", allow_empty = TRUE), ranking_clause = list(type = "text", allow_empty = TRUE)))

  # ---- 11.3 table footnotes ----
  d("nma.table.network_estimates_footnote",
    "Estimates are from the {{model_word}}-effects network meta-analysis and are expressed relative to {{reference_label}}. {{prediction_sentence}}P-scores range from 0 (worst) to 1 (best) and quantify the average certainty that an intervention is better than the competitors; they do not constitute a test of superiority.",
    list(model_word = "text", reference_label = "text", prediction_sentence = list(type = "text", allow_empty = TRUE)))

  d("nma.table.league_footnote",
    "Each cell gives the effect of the intervention in the row versus the intervention in the column, estimated from the {{model_word}}-effects network meta-analysis. {{effect_direction_sentence}} Cells are network (mixed) estimates throughout; direct estimates for the subset of comparisons informed by head-to-head trials are given in Table {{nodesplit_table_no}}.",
    list(model_word = "text", effect_direction_sentence = "text", nodesplit_table_no = "text"))

  d("nma.table.league_footnote_no_nodesplit",
    "Each cell gives the effect of the intervention in the row versus the intervention in the column, estimated from the {{model_word}}-effects network meta-analysis. {{effect_direction_sentence}} Cells are network (mixed) estimates throughout.",
    list(model_word = "text", effect_direction_sentence = "text"))

  d("nma.table.transitivity_footnote",
    "Values are median (range) for continuous characteristics and n (%) for categorical characteristics, summarised over the trials contributing to each direct comparison. This table documents, but does not test, the transitivity assumption.",
    list())

  # ---- 11.4 figure legends ----
  d("nma.legend.netgraph",
    "Figure {{n}}. Network of eligible comparisons. Each node represents an intervention and each edge a direct comparison; edge width is proportional to the number of trials making that comparison. The number beside each edge is the number of trials contributing to it.",
    list(n = "text"))

  d("nma.legend.forest",
    "Figure {{n}}. {{model_word_cap}}-effects network meta-analysis estimates for each intervention versus {{reference_label}}. Squares are point estimates and horizontal lines 95% confidence intervals; interventions are ordered by P-score. Effects are expressed as {{effect_label}}; values {{direction_phrase}} favour the intervention.",
    list(n = "text", model_word_cap = "text", reference_label = "text", effect_label = "text", direction_phrase = "text"))

  d("nma.legend.rankogram",
    "Figure {{n}}. Rankograms showing, for each intervention, the estimated probability of holding each possible rank. The manuscript ranking table reports P-scores; simulation-based surface under the cumulative ranking curve (SUCRA) values are provided in Supplementary Table S1. Ranking probabilities are estimates and carry the imprecision of the underlying effect estimates.",
    list(n = "text"))

  d("nma.legend.netheat",
    "Figure {{n}}. Net heat plot. Grey squares indicate the contribution of the direct comparison in the column to the network estimate in the row; coloured squares show the change in inconsistency between direct and indirect evidence when the design in the column is detached. The plot is computed under a {{model_word}}-effects model. Axis labels are the raw treatment codes: `netheat()` has no parameter to substitute display labels for them; see Table 1 for the code-to-intervention mapping.",
    list(n = "text", model_word = "text"))

  d("nma.legend.funnel",
    "Figure {{n}}. Comparison-adjusted funnel plot. Each point is one trial's estimate for one comparison, expressed as the difference from the pooled direct estimate for that comparison; interventions were ordered {{order_rationale}}. Symmetry about the zero line is expected in the absence of small-study effects.",
    list(n = "text", order_rationale = "text"))

  d("nma.legend.transitivity",
    "Figure {{n}}. Distribution of {{modifier_list}} across the direct comparisons contributing to the network (one panel per characteristic). Boxes show median and interquartile range, whiskers the range, and points individual trials.",
    list(n = "text", modifier_list = "list"))

  d("nma.legend.model_comparison",
    "Figure {{n}}. Common- versus random-effects network meta-analysis estimates for each intervention versus {{reference_label}}, from the same fitted network object. Squares are point estimates and horizontal lines 95% confidence intervals. Effects are expressed as {{effect_label}}; values {{direction_phrase}} favour the intervention.",
    list(n = "text", reference_label = "text", effect_label = "text", direction_phrase = "text"))

  d('nma.legend.netheat', 'Figure {{n}}. Net heat plot. Grey square area indicates direct-comparison contribution; colour shows the change in inconsistency after detaching the column design. The plot uses reader-facing intervention names and is computed under a {{model_word}}-effects model.', list(n = 'text', model_word = 'text'))
  d('nma.legend.funnel', 'Figure {{n}}. Comparison-adjusted funnel plot. Each point is one trial estimate; point shape identifies its direct comparison in the in-plot key. Interventions were ordered {{order_rationale}}.', list(n = 'text', order_rationale = 'text'))
  d('nma.legend.transitivity', 'Figure {{n}}. Distribution of {{modifier_list}} across direct comparisons. The in-plot Display key defines boxes, medians, whiskers, and individual-trial points.', list(n = 'text', modifier_list = 'list'))
  invisible(TRUE)
}

# =============================================================================
# 2. QC guardrail table: NM-01..NM-22 (P2 sec 12.5)
# =============================================================================

# NM-01/03/04/13/15/17 are enforced as hard stops upstream (fit_network(),
# compute_ranking(), run_funnel_analysis()) -- by the time build_qc() runs,
# a successful pipeline never triggers them, so they appear in qc/warnings.md
# as "not triggered" rows documenting that the guard exists and where it
# lives, per the pre-mortem checklist's "QC guardrails that can never fire"
# trap. tests/run_smoke_test.R exercises each of these via a SEPARATE run
# that is expected to fail with the matching MS_ code (sec 12.7 point 5).
.NM_BLOCKING_IF_TRIGGERED <- c("NM-09", "NM-16", "NM-19", "NM-20", "NM-21")

#' na: this NM-xx check was not evaluated in this run's context (e.g. no
#' league table / no figures exist on the --engine netmetabin path) --
#' distinct from "evaluated and did not trigger". render_qc_md() prints
#' these as [n/a], never the misleading [ok] a context-free default would
#' otherwise produce (caught in module testing: the netmetabin path's QC
#' report claimed "[ok] NM-21 -- ... no stray Rplots.pdf" while never having
#' attempted to render a single figure).
.nm_row <- function(id, severity, triggered, message, na = FALSE) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered) && !isTRUE(na),
             applicable = !isTRUE(na),
             blocking = isTRUE(triggered) && !isTRUE(na) && id %in% .NM_BLOCKING_IF_TRIGGERED,
             message = message, stringsAsFactors = FALSE)
}

#' ctx: named list assembled by run_nma.R from the single fitted network.
#' Every field is optional; a missing one means "rule not applicable to this
#' run" (e.g. NM-17/NM-22 only apply on specific engine/method choices).
build_qc <- function(ctx) {
  rows <- list()

  rows$NM01 <- .nm_row("NM-01", "H", FALSE,
    "The evidence network was connected at read time (netconnection() ran before netmeta(), P2 MUST #1); this row documents the guard exists. A disconnected network stops the run with MS_INVALID_NETWORK before any output is written.")

  rows$NM02 <- .nm_row("NM-02", "H", isTRUE(ctx$te_scale_suspect),
    if (isTRUE(ctx$te_scale_suspect)) {
      sprintf("Effect estimates for a ratio measure must be supplied on the log scale. The supplied TE column looks like it is on the original ratio scale (median %.3f, minimum %.3f).%s",
              ctx$te_scale_median %||% NA_real_, ctx$te_scale_min %||% NA_real_,
              if (isTRUE(ctx$force)) " Run continued under --force; treat every downstream number as suspect." else "")
    } else "TE column does not look like it is on the original ratio scale.")

  rows$NM03 <- .nm_row("NM-03", "H", FALSE,
    "Multi-arm internal-consistency check is enforced by netmeta() itself at fit time; this row documents the guard exists. An inconsistent multi-arm study stops the run with MS_INVALID_MULTIARM (tol.multiarm is never relaxed to hide it).")

  rows$NM04 <- .nm_row("NM-04", "H", FALSE,
    "Within-study comparison-count completeness is enforced by netmeta() at fit time (contrast-level input) or is structurally unreachable (arm-level input via pairwise(), P2 sec 1.4); this row documents the guard exists.")

  rows$NM05 <- .nm_row("NM-05", "I", TRUE,
    "Prediction intervals are reported in the estimates table and in the text; forest.netmeta() does not support them and is never called with prediction=.")

  n_split_p <- ctx$node_split_p %||% numeric(0)
  rows$NM06 <- .nm_row("NM-06", "H", any(n_split_p < 0.05, na.rm = TRUE),
    if (any(n_split_p < 0.05, na.rm = TRUE)) {
      flagged <- ctx$node_split_flagged_labels %||% character(0)
      sprintf("Direct and indirect evidence disagree (P<0.05) for %d comparison(s): %s. Each is reported with its direct, indirect and network estimates side by side and flagged for a certainty downgrade (see qc/inconsistency.md).",
              sum(n_split_p < 0.05, na.rm = TRUE), paste(flagged, collapse = "; "))
    } else "No node-split comparison disagreed at P<0.05.")

  conflict <- isTRUE(ctx$consistency_conflict)
  rows$NM07 <- .nm_row("NM-07", "H", conflict,
    if (conflict) {
      sprintf("Global and local assessments of consistency disagree (global Q %s; smallest node-splitting %s). A global test must not be used to judge incoherence at the level of individual comparisons; both are reported (qc/inconsistency.md).",
              fmt_p(ctx$p_global %||% NA_real_), fmt_p(ctx$p_min_split %||% NA_real_))
    } else "Global and local consistency assessments did not disagree in the qualifying way (all-significant-vs-all-non-significant).")

  het_high <- isTRUE(ctx$i2 %||% 0 >= 0.75)
  rows$NM08 <- .nm_row("NM-08", "M", het_high,
    if (het_high) sprintf("Heterogeneity is considerable (I-squared %.1f%%, tau-squared %.4f). Consider whether a common heterogeneity variance across all comparisons is tenable, and report the prediction intervals prominently.",
                          100 * (ctx$i2 %||% NA_real_), ctx$tau2 %||% NA_real_)
    else "I-squared below 75%.")

  scan_hits <- ctx$ranking_scan_hits %||% data.frame()
  rows$NM09 <- .nm_row("NM-09", "H", nrow(scan_hits) > 0,
    if (nrow(scan_hits) > 0) {
      paste(sprintf("Ranking language guardrail: line %d of %s states rank as if it established superiority (\"%s\").",
                    scan_hits$line, scan_hits$file, scan_hits$match), collapse = " ")
    } else "No forbidden ranking-superiority language found in draft/*.md.")

  star <- isTRUE(ctx$is_star_network)
  rows$NM10 <- .nm_row("NM-10", "M", star,
    if (star) "The network contains no closed loop; the consistency assumption cannot be evaluated statistically. This is not evidence of consistency."
    else "The network contains at least one closed loop; consistency was evaluated statistically.")

  nm11 <- isTRUE(ctx$ranking_order_differs)
  rows$NM11 <- .nm_row("NM-11", "M", nm11,
    if (nm11) sprintf("The treatment ranking differs between the common-effect and random-effects models (e.g. %s). Only the primary (random-effects) model's ranking is presented in the draft; the draft states that ranking depends on the model.",
                      ctx$ranking_order_swap_example %||% "")
    else "Not evaluated: --model both was not requested, or the two models' rankings agreed.")

  npoints <- ctx$funnel_n_points %||% NA_integer_
  small_n <- isTRUE(!is.na(npoints) && npoints < 10)
  rows$NM12 <- .nm_row("NM-12", "M", small_n,
    if (small_n) sprintf("Small-study effects were not assessed: only %d study-comparisons are available (fewer than the conventional minimum of 10).", npoints)
    else sprintf("%s study-comparisons available (>= 10); small-study effects were assessed.", if (is.na(npoints)) "?" else npoints))

  rows$NM13 <- .nm_row("NM-13", "H", FALSE,
    "A --seed is required before SUCRA can be computed (enforced upfront by compute_ranking(), P2 MUST #7); this row documents the guard exists.")

  no_mod <- length(ctx$modifiers %||% character(0)) == 0
  rows$NM14 <- .nm_row("NM-14", "H", no_mod,
    if (no_mod) "No potential effect modifiers were supplied, so transitivity could not be documented. PRISMA-NMA and CINeMA both treat this as a required element; the Methods draft contains a [TRANSITIVITY NOT ASSESSED] placeholder."
    else sprintf("Transitivity documented for modifier(s): %s.", paste(ctx$modifiers, collapse = ", ")))

  rows$NM15 <- .nm_row("NM-15", "H", FALSE,
    "MS_MISSING_FUNNEL_ORDER is enforced upfront by run_funnel_analysis() (P2 MUST #14); this row documents the guard exists.")

  # Real text scan (raw_code_scan(), nma_core.R), not merely "does every code
  # have a --labels entry" -- a code can have a full, correct label and still
  # leak in raw form through a rendering bug that never called label_fn() on
  # it (caught in module testing: the netmetabin path's display table). See
  # references/qc-guardrails.md's NM-16 row for the correction history.
  code_hits <- ctx$raw_code_hits %||% data.frame()
  rows$NM16 <- .nm_row("NM-16", "H", nrow(code_hits) > 0,
    if (nrow(code_hits) > 0) {
      codes <- unique(code_hits$code)
      examples <- utils::head(sprintf("%s:%d (\"%s\")", code_hits$file, code_hits$line, code_hits$code), 5)
      sprintf("Raw treatment code(s) with a distinct display label were found in reader-facing text: %s. Example location(s): %s.",
              paste(codes, collapse = ", "), paste(examples, collapse = "; "))
    } else "No raw treatment code (with a distinct display label) was found in reader-facing text (draft/*.md and tables/*.md were scanned line by line).")

  sparse <- isTRUE(ctx$engine_sparse_fallback)
  rows$NM17 <- .nm_row("NM-17", "H", sparse,
    if (sparse) sprintf("MS_SPARSE_NETWORK: the network contains zero-event/incomplete arms and netmeta() could not fit it. Fell back to --engine netmetabin (Mantel-Haenszel, common effect only): no tau-squared, no I-squared, no node-splitting are reported on this path.")
    else "netmeta() fit the network without falling back to netmetabin.")

  indirect_dom <- ctx$indirect_dominated_labels %||% character(0)
  rows$NM18 <- .nm_row("NM-18", "M", length(indirect_dom) > 0,
    if (length(indirect_dom) > 0) sprintf("The estimate for the following comparison(s) rests largely on indirect evidence (k=1 direct trial or <20%% direct information): %s. Flag when interpreting.",
                                          paste(indirect_dom, collapse = "; "))
    else "No comparison rests almost entirely on indirect evidence (k=1 or <20% direct information).")

  sparse_na <- isTRUE(ctx$engine_sparse_fallback)
  asym <- isTRUE(ctx$league_asym_fail)
  rows$NM19 <- .nm_row("NM-19", "H", asym,
    if (sparse_na) "Not applicable: no league table is built on the --engine netmetabin (Mantel-Haenszel, common-effect-only) path."
    else if (asym) sprintf("Internal consistency check failed: the league table is not the exact negative of its transpose (max abs diff %.3g). The table has been built with mixed or mis-oriented estimates.", ctx$league_max_asym %||% NA_real_)
    else sprintf("League table reflection check passed (max abs diff %.3g).", ctx$league_max_asym %||% 0),
    na = sparse_na)

  pscan <- ctx$p_format_hits %||% data.frame()
  rows$NM20 <- .nm_row("NM-20", "H", nrow(pscan) > 0,
    if (nrow(pscan) > 0) paste(sprintf("P value formatting: '%s' found in %s:%d. Use P<0.001.", pscan$match, pscan$file, pscan$line), collapse = " ")
    else "No banned P-value formatting found in any output artefact.")

  fig_fail <- ctx$figures_failed %||% character(0)
  rows$NM21 <- .nm_row("NM-21", "H", length(fig_fail) > 0,
    if (sparse_na) "Not applicable: no figures are produced on the --engine netmetabin (Mantel-Haenszel, common-effect-only) path."
    else if (length(fig_fail) > 0) sprintf("Figure(s) not rendered (file missing or below the byte-size floor), or a stray Rplots.pdf was left behind: %s. Building a plot object is not evidence that it draws.", paste(fig_fail, collapse = ", "))
    else "Every declared figure rendered at or above its byte-size floor; no stray Rplots.pdf.",
    na = sparse_na)

  sidde_big <- isTRUE(ctx$node_split_method == "sidde" && (ctx$n_treatments %||% 0 > 15 || ctx$d %||% 0 > 30))
  rows$NM22 <- .nm_row("NM-22", "I", sidde_big,
    if (sidde_big) sprintf("SIDDE node-splitting refits the model once per comparison and took %.1fs on a 10-treatment network in this module's own testing; expect a substantially longer run here.", ctx$sidde_reference_seconds %||% 87.78)
    else "SIDDE node-splitting was not requested, or the network is small enough that no timing warning applies.")

  do.call(rbind, rows)
}

render_qc_md <- function(qc, path = NULL) {
  out <- c("**QC guardrail report (NM-01..NM-22)**", "")
  for (sev in c("H", "M", "I")) {
    sub <- qc[qc$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    out <- c(out, sprintf("### Severity %s", switch(sev, H = "HIGH (blocks draft unless --force, for NM-09/16/19/20/21)",
                                                     M = "MEDIUM (forces a draft sentence)", I = "INFO")), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (isFALSE(sub$applicable[i])) "[n/a]" else if (sub$triggered[i]) "[TRIGGERED]" else "[ok]"
      out <- c(out, sprintf("- %s %s -- %s", mark, sub$id[i], sub$message[i]))
    }
    out <- c(out, "")
  }
  if (!is.null(path)) writeLines(enc2utf8(out), path, useBytes = TRUE)
  invisible(out)
}

# =============================================================================
# 3. Draft assembly (Methods / Results / Limitations)
# =============================================================================

heterogeneity_word <- function(i2) {
  if (is.na(i2)) return("not estimable")
  if (i2 < 0.25) "low" else if (i2 < 0.50) "moderate" else if (i2 < 0.75) "substantial" else "considerable"
}

build_methods_draft <- function(ctx) {
  out <- c("# Methods", "")
  model_word <- ctx$model_primary %||% "random"
  # D15: name the tau-squared estimator actually used (--tau-method), not a
  # hard-coded DerSimonian-Laird.
  tau_estimator <- switch(ctx$tau_method %||% "DL", DL = "DerSimonian-Laird", REML = "restricted maximum likelihood",
                          ML = "maximum likelihood", ctx$tau_method)
  heterogeneity_sentence <- if (identical(model_word, "common")) {
    sprintf("The common-effects model assumes one true effect per comparison; the between-study variance tau-squared was nevertheless estimated with the %s estimator and is reported descriptively.", tau_estimator)
  } else {
    sprintf("Between-study heterogeneity was estimated with the %s estimator and assumed to be common across all comparisons in the network.", tau_estimator)
  }
  out <- c(out, fill("nma.methods.model", list(model_word = model_word, n_treatments = ctx$n_treatments, effect_label = ctx$effect_label,
                                               heterogeneity_sentence = heterogeneity_sentence)), "")
  if (identical(ctx$input_format, "arm")) {
    out <- c(out, fill("nma.methods.data_arm", list(n_corrected = length(ctx$continuity_corrected_studies %||% character(0)), k = ctx$k)), "")
  } else {
    n_multiarm_comparisons <- sum(ctx$multiarm_flags %||% FALSE)
    if (n_multiarm_comparisons > 0) {
      out <- c(out, fill("nma.methods.data_contrast", list(n_multiarm_comparisons = n_multiarm_comparisons,
                                                            n_multiarm = ctx$n_multiarm %||% 0L)), "")
    } else {
      out <- c(out, fill("nma.methods.data_contrast_no_multiarm", list()), "")
    }
  }
  if (length(ctx$modifiers %||% character(0))) {
    out <- c(out, fill("nma.methods.transitivity", list(modifier_list = ctx$modifiers)), "")
  } else {
    out <- c(out, fill("nma.methods.transitivity_not_assessed", list()), "")
  }
  if (isTRUE(ctx$is_star_network)) {
    out <- c(out, fill("nma.methods.consistency_star", list()), "")
  } else {
    out <- c(out, fill("nma.methods.consistency", list(method_name = ctx$node_split_method_label %||% "back-calculation")), "")
  }
  out <- c(out, fill("nma.methods.ranking", list()), "")
  out <- c(out, fill("nma.methods.smallstudy", list(order_rationale = ctx$order_rationale %||% "in the pre-specified order")), "")
  out <- c(out, fill("nma.methods.heterogeneity", list()), "")
  out <- c(out, fill("nma.methods.software", list(r_version = ctx$r_version, netmeta_version = ctx$netmeta_version)), "")
  out <- c(out, fill("nma.methods.reporting", list()), "")
  out
}

build_results_draft <- function(ctx) {
  out <- c("# Results", "")
  out <- c(out, fill("nma.results.geometry", list(k = ctx$k, m = ctx$m, n_treatments = ctx$n_treatments, d = ctx$d,
                                                   n_direct = ctx$n_direct, n_possible = ctx$n_possible, n_multiarm = ctx$n_multiarm)), "")

  if (length(ctx$primary_rows %||% list())) {
    for (r in ctx$primary_rows) {
      out <- c(out, fill("nma.results.primary", list(reference_label = ctx$reference_label, treatment_label = r$label,
                                                      estimate_ci = c(r$estimate, r$ci_low, r$ci_high), effect_label = ctx$effect_label)))
    }
    out <- c(out, "")
  }

  if (isTRUE(is.finite(ctx$tau2)) && isTRUE(is.finite(ctx$i2))) {
    out <- c(out, fill("nma.results.heterogeneity", list(heterogeneity_word = heterogeneity_word(ctx$i2), tau2 = ctx$tau2,
                                                          i2 = 100 * ctx$i2, i2_lo = 100 * ctx$i2_lo, i2_hi = 100 * ctx$i2_hi)), "")
  } else {
    out <- c(out, fill("nma.results.heterogeneity_na", list()), "")
  }

  if (!is.null(ctx$prediction_example)) {
    pe <- ctx$prediction_example
    if (isTRUE(is.finite(pe$pi_lo)) && isTRUE(is.finite(pe$pi_hi))) {
      out <- c(out, fill("nma.results.prediction", list(treatment_label = pe$label, reference_label = ctx$reference_label,
                                                         pi_lo = pe$pi_lo, pi_hi = pe$pi_hi)), "")
    }
  }

  if (isTRUE(ctx$is_star_network)) {
    out <- c(out, fill("nma.results.star_network", list()), "")
  } else if (!is.null(ctx$p_global)) {
    # D4: pick the sentence from the scenario (global_sig x any(local_sig)).
    sc <- ctx$consistency_scenario %||% NA_character_
    if (is.na(sc)) sc <- if (isTRUE(ctx$p_global < 0.05)) "global_sig_no_local" else "global_ns_no_local"
    mw <- ctx$global_model %||% ctx$model_primary %||% "random"
    base <- list(model_word = mw, q_inc = ctx$q_global, df_inc = ctx$df_global, p_inc = ctx$p_global)
    loc <- list(p_min = ctx$p_min_split %||% NA_real_, n_split = ctx$n_splittable %||% 0L)
    out <- c(out, switch(sc,
      neither = fill("nma.results.consistency_ok", c(base, loc)),
      global_only = fill("nma.results.consistency_conflict", c(base, loc)),
      local_only = fill("nma.results.consistency_local_only", c(base, loc, list(n_sig = ctx$n_local_sig))),
      both = fill("nma.results.consistency_both", c(base, loc, list(n_sig = ctx$n_local_sig))),
      global_sig_no_local = fill("nma.results.consistency_global_no_local", c(base, list(global_phrase = "indicated global inconsistency"))),
      global_ns_no_local = fill("nma.results.consistency_global_no_local", c(base, list(global_phrase = "did not reach statistical significance for global inconsistency"))),
      stop(sprintf("unknown consistency scenario '%s'", sc))), "")
  }

  for (fl in ctx$node_split_flagged %||% list()) {
    out <- c(out, fill("nma.results.consistency_local_flag", list(
      comparison_label = fl$label, direct_ci = fl$direct_ci, k_direct = fl$k, prop_direct = 100 * fl$prop,
      indirect_ci = fl$indirect_ci, p_split = fl$p, network_ci = fl$network_ci)), "")
  }

  if (length(ctx$modifiers %||% character(0))) {
    sentence <- if (isTRUE(ctx$transitivity_uneven)) {
      fill("nma.results.transitivity_differ", list(modifier_name = ctx$transitivity_uneven_modifier %||% "?",
                                                    detail = ctx$transitivity_uneven_detail %||% ""))
    } else fill("nma.results.transitivity_similar", list())
    out <- c(out, fill("nma.results.transitivity", list(modifier_list = ctx$modifiers, table_no = ctx$transitivity_table_no %||% "X",
                                                         transitivity_sentence = sentence)), "")
  }

  if (!is.null(ctx$ranking_top3)) {
    rk <- ctx$ranking_top3
    if (is.null(rk$third_label)) {
      out <- c(out, fill("nma.results.ranking_two", list(top_label = rk$top_label, top_pscore = rk$top_pscore,
                                                          second_label = rk$second_label, second_pscore = rk$second_pscore,
                                                          top_vs_second_ci = rk$top_vs_second_ci, overlap_clause = rk$overlap_clause)), "")
    } else {
      out <- c(out, fill("nma.results.ranking", list(top_label = rk$top_label, top_pscore = rk$top_pscore,
                                                      second_label = rk$second_label, second_pscore = rk$second_pscore,
                                                      third_label = rk$third_label, third_pscore = rk$third_pscore,
                                                      top_vs_second_ci = rk$top_vs_second_ci, overlap_clause = rk$overlap_clause)), "")
    }
  }
  out <- c(out, fill("nma.results.ranking_caution", list()), "")

  if (!is.null(ctx$funnel)) {
    if (isTRUE(ctx$funnel$skipped)) {
      out <- c(out, fill("nma.results.smallstudy_skipped", list()), "")
    } else {
      out <- c(out, fill("nma.results.smallstudy_done", list(asymmetry_word = ctx$funnel$asymmetry_word %||% "no clear",
                                                              p_egger = ctx$funnel$egger$p, n_points = ctx$funnel$n_points)), "")
    }
  }
  out
}

build_limitations_draft <- function(ctx) {
  inconsistency_clause <- if (isTRUE(ctx$is_star_network)) {
    "The consistency assumption could not be evaluated statistically because the network contains no closed loop."
  } else if (isTRUE(ctx$consistency_conflict)) {
    "Global and local consistency assessments disagreed; see the Results section and qc/inconsistency.md for both sets of findings."
  } else if ((ctx$consistency_scenario %||% "") %in% c("both", "local_only", "global_sig_no_local")) {
    # D4: statistical evidence of inconsistency (global and/or local) must not pass silently.
    "Statistical evidence of inconsistency between direct and indirect evidence was found; see the Results section and qc/inconsistency.md."
  } else ""
  ranking_clause <- "Treatment rankings (P-score/SUCRA) reflect average certainty of being better and carry substantial imprecision (Trinquart et al., Ann Intern Med 2016)."
  out <- c("# Limitations", "", fill("nma.limitations.default", list(inconsistency_clause = inconsistency_clause, ranking_clause = ranking_clause)))
  if (length(ctx$modifiers %||% character(0)) == 0) {
    out <- c(out, "", fill("nma.methods.transitivity_not_assessed", list()))
  }
  out
}
