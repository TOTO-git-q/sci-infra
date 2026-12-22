# meta_report.R -- QC guardrails ME-01..ME-23 (P2 sec 13.5; ME-23 = WP-F3.5), template
# registration (report_engine.R's declare_template()/fill()) for the fixed
# refusal/limitation sentences (P2 sec 11.6) and the reusable headline
# sentences, and the Methods/Results/legends draft builders (P2 sec 11).
# ASCII only on purpose (CONVENTIONS.md sec 2).
#
# Design mirrors dose-response-meta/scripts/drmeta_report.R: a single `ctx`
# list (assembled by run_meta.R from the fitted objects) drives build_qc(ctx)
# and the three build_*_draft(ctx, qc) functions, so QC and prose can never
# read two different numbers for the same fact (NON-NEGOTIABLE #1: one
# fitted object feeds every output).
#
# House rule (P2 MUST #19): the heterogeneity sentence used in the forest
# figure's text.addline1 and in draft/results.md is .me_het_sentence() from
# meta_core.R -- ONE function, two call sites. Not re-implemented here.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# =============================================================================
# 1. Template registration -- report_engine.R's declare_template()/fill().
#    Reserved for sentences that MUST be byte-identical every time they
#    appear (the sec 11.6 fixed refusal/limitation sentences -- smoke test
#    greps for their literal text) and the two headline sentence shapes.
#    The larger Methods paragraphs (sec 11.1 M-1..M-9) are built as plain
#    sprintf-based functions below (same pattern dose-response-meta uses in
#    build_methods_draft()) -- registering ~40 slots for 9 static paragraphs
#    that each fire once would not buy any additional safety over a function
#    that reads the same ctx fields, and report_engine.R's slot validator
#    only understands scalar-ish shapes (text/number/p/ci/list), not the
#    conditional-sentence assembly these paragraphs need.
# =============================================================================

.me_register_templates <- function() {
  if (!exists("declare_template", mode = "function")) {
    stop("MS_MISSING_PACKAGE: report_engine.R must be sourced before meta_report.R (declare_template not found).", call. = FALSE)
  }

  declare_template("me.refusal.bias_low_k",
    "Tests for funnel-plot asymmetry were not performed because fewer than ten studies contributed to this synthesis; with this few studies such tests have very low power to distinguish chance from real asymmetry. The funnel plot is presented for description only.",
    list())

  declare_template("me.refusal.pi_low_k",
    "A 95% prediction interval is not reported because fewer than five studies contributed to this synthesis; with this few studies the between-study variance, and therefore the prediction interval, is too imprecisely estimated to be informative.",
    list())

  declare_template("me.refusal.singlearm_bias",
    "Funnel plots and tests for funnel-plot asymmetry are not reported for this single-group synthesis. The standard error of a logit-transformed proportion is a deterministic function of the proportion and the sample size, so such tests detect that mathematical relationship rather than selective reporting.",
    list())

  declare_template("me.refusal.trimfill_het",
    "The trim-and-fill analysis imputed {{k0}} studies and gave an adjusted {{measure}} of {{est_tf}} (95% CI {{lo_tf}} to {{hi_tf}}). Because substantial between-study heterogeneity is present, trim-and-fill can impute studies where no reporting bias exists; this adjusted value is reported as a sensitivity analysis and not as a corrected estimate.",
    list(k0 = list(type = "number", fmt = "%d"), measure = "text",
         est_tf = list(type = "number", fmt = "%.4g"), lo_tf = list(type = "number", fmt = "%.4g"),
         hi_tf = list(type = "number", fmt = "%.4g")))

  declare_template("me.refusal.metareg_underpowered",
    "Meta-regression for {{covariate_label}} was based on {{k}} studies, fewer than the ten studies per covariate that is conventionally regarded as the minimum; the estimate is reported for completeness and should be regarded as hypothesis-generating.",
    list(covariate_label = "text", k = list(type = "number", fmt = "%d")))

  # audit-0902 F-12: the count reaches this sentence already pluralised
  # (.me_n_studies()), because a subgroup with one study printed "contained only
  # 1 studies" in a paragraph a reader is meant to quote.
  declare_template("me.refusal.subgroup_small_k",
    "The {{level}} subgroup contained only {{n_studies}}; subgroup estimates based on so few studies are imprecise and the test for subgroup differences has low power.",
    list(level = "text", n_studies = "text"))

  declare_template("me.refusal.k_small",
    "This synthesis combined only {{k}} studies. Random-effects estimates based on this few studies have limited precision, and the between-study variance is estimated with substantial uncertainty.",
    list(k = list(type = "number", fmt = "%d")))

  declare_template("me.refusal.k1",
    "Only one study reported this outcome, so no summary estimate was computed; the single study estimate is presented instead.",
    list())

  declare_template("me.refusal.boundary",
    "In {{k_boundary}} of the {{k}} contributing studies every participant (or no participant) experienced the outcome. The model-based confidence interval for the pooled proportion spans almost the whole range from 0 to 1 and is not informative; the range of the individual study proportions ({{min_pct}}% to {{max_pct}}%) is the more meaningful description.",
    list(k_boundary = list(type = "number", fmt = "%d"), k = list(type = "number", fmt = "%d"),
         min_pct = list(type = "number", fmt = "%.1f"), max_pct = list(type = "number", fmt = "%.1f")))

  declare_template("me.refusal.doublezero",
    "{{k_dropped}} of {{k_all}} studies reported no events in either group and could not contribute to the {{measure}} synthesis; they are shown in the forest plot without an effect estimate.",
    list(k_dropped = list(type = "number", fmt = "%d"), k_all = list(type = "number", fmt = "%d"), measure = "text"))

  declare_template("me.refusal.bias_inconsistent",
    "Tests for funnel-plot asymmetry were not consistent with one another (see supplementary table); the pre-specified {{bias_test_long}} is reported above, and no test was selected after seeing the results.",
    list(bias_test_long = "text"))

  invisible(TRUE)
}

# =============================================================================
# 2. QC row helper + build_qc()
# =============================================================================

.me_qc_row <- function(qc, code, severity, triggered, message, blocking = FALSE) {
  qc_set(qc, code, severity, triggered, message, blocking = blocking)
}

#' "1 study" / "8 studies" (audit-0902 F-12).
#'
#' The pluraliser had no singular branch, so a one-study subgroup printed
#' "Americas (RR: 1.51 ...; 1 studies)" in the drafted Results and "contained
#' only 1 studies" in its own refusal sentence. Everywhere a bare count of
#' studies is written into reader-facing prose goes through this.
.me_n_studies <- function(k) {
  k <- as.integer(k)
  if (length(k) != 1L || is.na(k)) return(sprintf("%s studies", as.character(k)))
  sprintf("%d %s", k, if (k == 1L) "study" else "studies")
}

#' build_qc(ctx): ctx is a named list assembled by run_meta.R; see
#' run_meta.R's own comment block ("ctx contract") for the full field list.
#' Returns the 23-row QC ledger (new_qc() pre-registers all codes as PASS).
build_qc <- function(ctx) {
  qc <- new_qc()
  design <- ctx$design
  fs <- ctx$fs

  ## ME-01: k.all > k (studies contributing no information)
  if (isTRUE(ctx$k_all > ctx$k)) {
    qc <- .me_qc_row(qc, "ME-01", "medium", TRUE, sprintf(
      "%d of %d studies contributed no information to this synthesis (double-zero studies for a ratio measure, or missing variance): %s. Both k and k.all are reported.",
      ctx$k_all - ctx$k, ctx$k_all, paste(ctx$dropped_studies, collapse = ", ")))
  }

  ## ME-02: rare event (<1%), Peto added -- only claim the Peto analysis was
  ## added when it actually succeeded (ctx$peto_sens non-NULL); Peto's method
  ## is odds-ratio-only in meta 8.5.0 and run_meta.R now always fits it on
  ## the OR scale for this reason, but the fit can still fail for other
  ## reasons (e.g. degenerate data), and this message must not assert an
  ## analysis that was never produced (zero-fabrication bottom line).
  if (!is.null(ctx$rare) && isTRUE(ctx$rare$is_rare)) {
    precond <- if (isTRUE(ctx$rare$imbalanced) || isTRUE(ctx$rare$extreme_effect)) "not fully met (see sensitivity table)" else "met"
    peto_clause <- if (!is.null(ctx$peto_sens)) "The Peto one-step odds ratio has been added as a parallel analysis" else "A Peto one-step odds ratio was attempted but could not be fitted for this data set and is not reported"
    qc <- .me_qc_row(qc, "ME-02", "medium", TRUE, sprintf(
      "Overall event rate is %.3g%%. %s; Bradburn's preconditions were %s.",
      100 * ctx$rare$rate, peto_clause, precond))
  }

  ## ME-03: k < 5, no PI
  if (!is.null(ctx$k) && ctx$k < 5 && ctx$k >= 1) {
    qc <- .me_qc_row(qc, "ME-03", "low", TRUE, sprintf(
      "Prediction interval withheld: k = %d (< 5). Fixed sentence inserted in Results.", ctx$k))
  }

  ## ME-04: k < 10, bias test requested and skipped
  if (isTRUE(ctx$bias$requested) && !isTRUE(ctx$bias$k_ok)) {
    qc <- .me_qc_row(qc, "ME-04", "low", TRUE, sprintf(
      "Funnel-plot asymmetry tests skipped: k = %d (< 10, Cochrane Handbook 13.3.4.4). Funnel plot still produced, description only.", ctx$k))
  }

  ## ME-05: default bias test disagrees with any other test at alpha=0.05
  if (!is.null(ctx$bias) && isTRUE(ctx$bias$k_ok) && isTRUE(ctx$bias$disagree)) {
    qc <- .me_qc_row(qc, "ME-05", "high", TRUE, sprintf(
      "Small-study-effect tests disagree at alpha = 0.05: %s. The pre-specified %s is the only one reported; a consistency caveat has been inserted.",
      ctx$bias$disagree_summary, ctx$bias$default_name))
  }

  ## ME-06: trim-and-fill run and I2 > 50%
  if (!is.null(ctx$trimfill) && isTRUE(fs$i2 > 50)) {
    qc <- .me_qc_row(qc, "ME-06", "high", TRUE, sprintf(
      "Trim-and-fill imputed %d studies with I-squared = %.1f%%. Terrin 2003 (PMID 12820277) shows this can impute bias that does not exist under heterogeneity; result confined to the sensitivity table.",
      ctx$trimfill$k0, fs$i2))
  }

  ## ME-07: metareg k/n_covariates < 10 (any covariate)
  if (length(ctx$metareg_results)) {
    under <- Filter(function(r) isTRUE(r$underpowered), ctx$metareg_results)
    for (nm in names(under)) {
      r <- under[[nm]]
      qc <- .me_qc_row(qc, "ME-07", "high", TRUE, sprintf(
        "Meta-regression on %s used %d studies for %d covariate(s) (< 10 studies per covariate). Reported as hypothesis-generating only.",
        nm, r$k, r$n_cov))
    }
  }

  ## ME-08: any subgroup k < 4
  if (!is.null(ctx$subgroup_results)) {
    small <- ctx$subgroup_results$level[ctx$subgroup_results$k < 4]
    if (length(small)) {
      qc <- .me_qc_row(qc, "ME-08", "medium", TRUE, sprintf(
        "Subgroup(s) with fewer than 4 studies (AHRQ minimum 4): %s. Estimate(s) retained; low-power caveat inserted.",
        paste(small, collapse = ", ")))
    }
  }

  ## ME-09: classic vs HK disagree on excluding null
  if (!is.null(ctx$hk) && isTRUE(ctx$hk$disagree)) {
    qc <- .me_qc_row(qc, "ME-09", "medium", TRUE, sprintf(
      "Wald and Hartung-Knapp confidence intervals disagree on whether the interval excludes %s: %s vs %s. Both are in the sensitivity table.",
      format(ctx$null_value), fmt_ci(ctx$hk$ci_classic[1], ctx$hk$ci_classic[2]), fmt_ci(ctx$hk$ci_hk[1], ctx$hk$ci_hk[2])))
  }

  ## ME-10: REML/PM/DL disagree
  if (!is.null(ctx$tau_sens) && isTRUE(ctx$tau_sens$disagree)) {
    qc <- .me_qc_row(qc, "ME-10", "high", TRUE, sprintf(
      "Between-study variance estimators disagree on statistical significance: REML %s, PM %s, DL %s. Sensitivity sentence inserted.",
      fmt_ci(ctx$tau_sens$reml$lo, ctx$tau_sens$reml$hi), fmt_ci(ctx$tau_sens$pm$lo, ctx$tau_sens$pm$hi),
      fmt_ci(ctx$tau_sens$dl$lo, ctx$tau_sens$dl$hi)))
  }

  ## ME-11: info, always recorded when metafor cross-check available
  if (!is.null(ctx$i2_metafor)) {
    qc <- .me_qc_row(qc, "ME-11", "info", TRUE, sprintf(
      "I-squared is Q-based ((Q-df)/Q) throughout. metafor's tau2-based value on the same fit is %.4g%% (difference %.4g percentage points), recorded for cross-checking only.",
      ctx$i2_metafor, abs(ctx$i2_metafor - fs$i2)))
  }

  ## ME-12: info, single-arm
  if (identical(design, "single-arm")) {
    qc <- .me_qc_row(qc, "ME-12", "info", TRUE,
      "Proportion synthesis: the Cochrane I-squared interpretation bands are not applied (Migliavaca 2022, PMID 35088937). Prediction interval and the observed range of study proportions are used instead.")
  }

  ## ME-13: boundary degeneracy (single-arm)
  if (!is.null(ctx$boundary) && isTRUE(ctx$boundary$degenerate)) {
    qc <- .me_qc_row(qc, "ME-13", "high", TRUE, sprintf(
      "%d of %d studies are at the 0/1 boundary; the model-based interval spans %s to %s. Boundary-degeneracy sentence substituted for the standard Results sentence.",
      ctx$boundary$n_boundary, ctx$boundary$k,
      if (is.na(fs$lo_random)) "NA" else sprintf("%.4g", fs$lo_random),
      if (is.na(fs$hi_random)) "NA" else sprintf("%.4g", fs$hi_random)))
  }

  ## ME-14: bias/funnel requested on single-arm
  if (identical(design, "single-arm") && isTRUE(ctx$singlearm_bias_requested)) {
    qc <- .me_qc_row(qc, "ME-14", "high", TRUE, sprintf(
      "Publication-bias assessment is not defined for a single-group synthesis (SE of a logit proportion is a deterministic function of p and n; observed correlation %s). Request declined with a fixed explanatory sentence.",
      if (is.null(ctx$singlearm_bias_cor)) "not computed" else sprintf("%.4g", ctx$singlearm_bias_cor)))
  }

  ## ME-15: info, GLMM
  if (isTRUE(ctx$glmm)) {
    qc <- .me_qc_row(qc, "ME-15", "info", TRUE,
      "GLMM fit: per-study weights and the tau-squared confidence interval are not available. Weight column removed from the forest plot; Methods variant without a tau-squared CI selected.")
  }

  ## ME-16: LOO max relative change > 20%
  if (!is.null(ctx$loo) && isTRUE(ctx$loo$max_pct > 20)) {
    qc <- .me_qc_row(qc, "ME-16", "high", TRUE, sprintf(
      "Leave-one-out: omitting %s changes the summary estimate by %.1f%%. Single-study-dependence sentence inserted.",
      ctx$loo$driver_study, ctx$loo$max_pct))
  }

  ## ME-17: log-CI asymmetry > 0.01 (generic branch)
  if (length(ctx$asym_flagged_studies)) {
    qc <- .me_qc_row(qc, "ME-17", "medium", TRUE, sprintf(
      "Studies with an asymmetric confidence interval on the log scale (asymmetry > 0.01): %s. The derived standard error may not correspond to the published interval. Verify against the source paper.",
      paste(ctx$asym_flagged_studies, collapse = ", ")))
  }

  ## ME-18: invalid input rows (blocking)
  if (nrow(ctx$invalid_rows %||% data.frame())) {
    msgs <- sprintf("study %s: %s", ctx$invalid_rows$study, ctx$invalid_rows$reason)
    qc <- .me_qc_row(qc, "ME-18", "high", TRUE, sprintf(
      "Input validation failed for %d row(s): %s. MS_INVALID_INPUT.", nrow(ctx$invalid_rows), paste(msgs, collapse = "; ")),
      blocking = TRUE)
  }

  ## ME-19: k = 1 or 2<=k<5
  if (!is.null(ctx$k)) {
    if (ctx$k == 1) {
      qc <- .me_qc_row(qc, "ME-19", "high", TRUE, "k = 1. No summary estimate computed; single-study estimate presented instead.")
    } else if (ctx$k >= 2 && ctx$k < 5) {
      qc <- .me_qc_row(qc, "ME-19", "high", TRUE, sprintf("k = %d. k-small limitation sentence inserted.", ctx$k))
    }
  }

  ## ME-20: number self-consistency (checked post-hoc by run_meta.R against
  ## results.json + draft text; ctx$consistency_fail carries the verdict)
  if (isTRUE(ctx$consistency_fail$failed)) {
    qc <- .me_qc_row(qc, "ME-20", "high", TRUE, sprintf(
      "Number self-consistency check failed: %s in %s is %s but results.json holds %s. Draft withheld (project bottom line).",
      ctx$consistency_fail$slot %||% "unknown", ctx$consistency_fail$artifact %||% "unknown",
      ctx$consistency_fail$a %||% "?", ctx$consistency_fail$b %||% "?"),
      blocking = TRUE)
  }

  ## ME-21: non-convergence / primary fit error
  if (isTRUE(ctx$fit_failed$failed)) {
    qc <- .me_qc_row(qc, "ME-21", "high", TRUE, sprintf(
      "Primary model did not converge: %s. Draft withheld; the fallback fit (if any) is recorded in provenance but is not used for the draft.",
      ctx$fit_failed$msg %||% "unknown error"), blocking = TRUE)
  }

  ## ME-22: missing label(s) or rob_column
  if (length(ctx$missing_labels_soft)) {
    for (nm in ctx$missing_labels_soft) {
      qc <- .me_qc_row(qc, "ME-22", "medium", TRUE, sprintf("Missing human-readable label for '%s'", nm))
    }
  }
  if (isTRUE(ctx$rob_column_missing)) {
    qc <- .me_qc_row(qc, "ME-22", "medium", TRUE,
      "No risk-of-bias column supplied; the Methods draft leaves {rob_tool} as an unfilled slot.")
  }

  ## ME-23 (WP-F3.5): generic input whose supplied CI is not a 95% interval.
  ## The standard error of each study is recovered as width / (2 * z), so the
  ## level the table's CIs were reported at decides every study's weight; the
  ## conversion actually used is stated here, never left implicit.
  if (isTRUE(ctx$ci_input_used) && is.finite(ctx$ci_level_input %||% NA_real_) && abs(ctx$ci_level_input - 0.95) > 1e-9) {
    qc <- .me_qc_row(qc, "ME-23", "medium", TRUE, sprintf(
      "The study-level confidence intervals in the input were declared as %s%% intervals (--ci-level-input %s), so each standard error was derived as (upper - lower) / (2 x %.4f) rather than the 95%% divisor 3.92. Confirm every row of the table really was reported at that level; a mixed-level table cannot be corrected by one flag.",
      format(100 * ctx$ci_level_input), format(ctx$ci_level_input), 2 * stats::qnorm(1 - (1 - ctx$ci_level_input) / 2) / 2))
  }

  qc
}

# =============================================================================
# 2b. ME-20 number self-consistency (P2 sec 13.5, MUST #23) -- scrape every
#     decimal numeric token out of a draft and confirm it is traceable, to
#     rounding tolerance, to a number the run actually computed. Two small
#     functions, called once by run_meta.R once results.json's content is
#     assembled and draft/meta_results.md is built (see that file's own ME-20
#     section for exactly where and why).
# =============================================================================

#' .me_flatten_numeric(x): recursively collect every finite numeric value out
#' of a (possibly deeply nested) list/data.frame, PLUS its x100 percentage
#' form for every value in [-1, 1]. The x100 duplication matters because this
#' module routinely stores a quantity as a fraction (e.g. fs$est_random =
#' 0.1989) but prints it in prose as a percentage ("19.9%") -- without the
#' duplicated form, EVERY percentage sentence in the draft would fail the
#' consistency check even though the underlying number is exactly right.
.me_flatten_numeric <- function(x) {
  out <- numeric(0)
  rec <- function(v) {
    if (is.list(v)) {
      for (e in v) rec(e)
    } else if (is.numeric(v)) {
      vv <- v[is.finite(v)]
      if (length(vv)) {
        out <<- c(out, vv)
        pct_able <- vv[abs(vv) <= 1]
        if (length(pct_able)) out <<- c(out, 100 * pct_able)
      }
    }
  }
  rec(x)
  unique(out)
}

#' check_number_consistency(draft_lines, flat_numbers): extract every decimal
#' token (an integer token like "13" or "df = 12" is a study/df COUNT, not a
#' computed result, and is deliberately not scanned -- every genuinely
#' computed number this module prints has a decimal point somewhere in its
#' formatting, from a P value to an estimate to a percentage) and confirm
#' each is within tolerance of some value in flat_numbers. tol_abs=0.06
#' covers "%.1f%%"-rounded percentages (max rounding error 0.05); tol_rel is
#' a 1% relative allowance for 4-significant-figure ("%.4g") rounding on
#' larger numbers.
check_number_consistency <- function(draft_lines, flat_numbers, tol_abs = 0.06, tol_rel = 0.01) {
  txt <- paste(draft_lines, collapse = " ")
  ## (?<![0-9])- : the leading "-" is only read as a minus SIGN when it is
  ## not itself preceded by a digit -- fmt_ci() renders a non-negative CI as
  ## "0.34-0.70" (hyphen, no spaces), which a naive "-?[0-9]" pattern misreads
  ## as the single negative token "-0.70" (found directly: the very first
  ## live run of this check false-failed on exactly this, flagging -0.70/
  ## -0.62/-0.67 as "not traceable" when the draft actually said "0.34-0.70"
  ## etc). A real negative number ("-0.34 to -0.70", fmt_ci's OWN spelled-out
  ## form when either bound is negative) is unaffected: nothing precedes
  ## that "-" but whitespace.
  ## Trailing ([eE][+-]?[0-9]+)? captures a scientific-notation exponent as
  ## part of the SAME token ("%.4g" on a small tau-squared prints e.g.
  ## "3.629e-07") -- without it, the regex grabbed only the "3.629" mantissa,
  ## compared THAT against the real value 3.629e-07, and false-failed a
  ## perfectly correct number (found on this module's own LOO_OUTLIER fixture:
  ## "tau-squared = 3.629e-07" flagged "3.629" as untraceable).
  toks <- regmatches(txt, gregexpr("(?<![0-9])-?[0-9]+\\.[0-9]+([eE][+-]?[0-9]+)?", txt, perl = TRUE))[[1]]
  toks <- unique(as.numeric(toks))
  if (!length(toks) || !length(flat_numbers)) return(list(failed = FALSE, unmatched = numeric(0)))
  matched <- vapply(toks, function(t) any(abs(flat_numbers - t) <= max(tol_abs, tol_rel * abs(t))), logical(1))
  list(failed = any(!matched), unmatched = toks[!matched])
}

render_qc_md <- function(qc, path = NULL) {
  lines <- c("**QC guardrail report (ME-01..ME-23)**", "")
  for (i in seq_len(nrow(qc))) {
    sev <- if (isTRUE(qc$triggered[i])) toupper(qc$severity[i]) else "PASS"
    lines <- c(lines, sprintf("- **%s** [%s]%s: %s", qc$code[i], sev,
                              if (isTRUE(qc$blocking[i])) " (BLOCKING)" else "", qc$message[i]))
  }
  if (!is.null(path)) writeLines(enc2utf8(lines), path, useBytes = TRUE)
  invisible(lines)
}

# =============================================================================
# 3. Methods draft (P2 sec 11.1, M-1..M-9)
# =============================================================================

.me_measure_long <- function(measure) {
  switch(measure,
    RR = "risk ratio", OR = "odds ratio", RD = "risk difference", HR = "hazard ratio",
    IRR = "incidence rate ratio", MD = "mean difference", SMD = "standardised mean difference",
    ROM = "ratio of means", PROP = "proportion", measure)
}
.me_tau2_long <- function(tau2) switch(tau2, reml = "restricted maximum likelihood (REML)",
                                        pm = "Paule-Mandel", dl = "DerSimonian-Laird", tau2)
.me_ci_method_long <- function(hk) if (isTRUE(hk)) "the Hartung-Knapp adjustment" else "the standard (Wald) method"

build_methods_draft <- function(ctx) {
  fs <- ctx$fs
  out <- character(0)
  # add(fmt, ...) behaves like sprintf() when given a format + arguments, but
  # add(x) with a SINGLE argument treats x as already-final literal text
  # (never re-runs it through sprintf) -- needed because fill()'s output
  # routinely contains literal "%" (e.g. "95% CI"), which sprintf() would
  # otherwise try to interpret as a directive and fail with "too few
  # arguments" (caught in this module's own smoke testing).
  add <- function(...) {
    args <- list(...)
    txt <- if (length(args) == 1) args[[1]] else do.call(sprintf, args)
    out <<- c(out, txt, "")
  }

  ## M-1
  if (identical(ctx$design, "single-arm")) {
    add("**Effect measures and data preparation.** Proportions were extracted as the number of events and the number of participants in each study.")
  } else if (identical(ctx$input, "generic")) {
    ## D14: the log() in the recovered-SE formula applies only to ratio measures.
    add("**Effect measures and data preparation.** Effect estimates were pooled on the %s scale. Where a study reported only an effect estimate with its 95%% confidence interval, the standard error was recovered as (%s) / 3.92 and the study contributed through generic inverse-variance weighting.",
        if (fs$ratio) "log" else "linear",
        if (fs$ratio) "log(upper limit) - log(lower limit)" else "upper limit - lower limit")
  } else if (identical(ctx$input, "binary-2x2")) {
    add("**Effect measures and data preparation.** For this dichotomous outcome we extracted the number of events and the number of participants in each group and computed the %s (%s).",
        .me_measure_long(ctx$measure), ctx$measure)
  } else {
    add("**Effect measures and data preparation.** For this continuous outcome we extracted the mean, standard deviation and sample size in each group and computed the %s.",
        .me_measure_long(ctx$measure))
  }

  ## M-2 / M-3
  if (identical(ctx$design, "single-arm")) {
    ## Single argument to add() is literal text, never re-run through
    ## sprintf() (see add()'s own contract comment above) -- "95%%" here
    ## therefore stays literal "95%%" in the drafted Methods paragraph unless
    ## written as a single "%" (found in this module's own audit).
    ## D7 (audit): the text follows the --prop-transform actually fitted (it always
    ## described the GLMM before). me_fit_prop(): GLMM -> method.tau ML; every other
    ## transform -> random-effects inverse variance with REML.
    pt <- ctx$prop_transform %||% "logit-glmm"
    pool_txt <- switch(pt,
      `logit-glmm` = "Proportions were pooled on the logit scale using a generalised linear mixed model (random-intercept logistic regression), which avoids the continuity correction that inverse-variance methods require for studies with no events or with all participants experiencing the event. The between-study variance was estimated by maximum likelihood.",
      `logit-iv` = "Proportions were pooled on the logit scale using a random-effects inverse-variance model; the between-study variance was estimated by restricted maximum likelihood (REML). A continuity correction of 0.5 was applied to studies with no events or with all participants experiencing the event.",
      pft = "Proportions were transformed with the Freeman-Tukey double-arcsine transformation and pooled using a random-effects inverse-variance model; the between-study variance was estimated by restricted maximum likelihood (REML). The back-transformed pooled proportion depends on the sample size substituted at the back-transformation step, which is reported with the results.",
      pas = "Proportions were transformed with the arcsine square-root transformation and pooled using a random-effects inverse-variance model; the between-study variance was estimated by restricted maximum likelihood (REML).",
      raw = "Proportions were pooled on the raw (untransformed) scale using a random-effects inverse-variance model; the between-study variance was estimated by restricted maximum likelihood (REML). Confidence limits on the raw scale are not constrained to lie between 0 and 1.",
      "Proportions were pooled using a random-effects model.")
    add(paste0("**Pooling model.** ", pool_txt, if (identical(pt, "raw")) " Pooled proportions and their 95% confidence intervals are presented on the proportion scale;" else " Pooled proportions and their 95% confidence intervals were back-transformed to the proportion scale for presentation;",
               " confidence intervals for individual studies are exact (Clopper-Pearson) intervals."))
  } else {
    ## D14: the common-effect sentence names the pooling method actually used.
    pm_ <- ctx$pool_method %||% "mh"
    common_txt <- if (identical(ctx$input, "binary-2x2")) {
      switch(pm_,
        mh = "For dichotomous outcomes the common-effect estimate was computed with the Mantel-Haenszel method and is reported alongside the random-effects estimate.",
        peto = "For dichotomous outcomes the common-effect estimate was computed with Peto's one-step method and is reported alongside the random-effects estimate.",
        inverse = "For dichotomous outcomes the common-effect estimate was computed with the inverse-variance method and is reported alongside the random-effects estimate.",
        glmm = "A common-effect estimate is not defined for the generalised linear mixed model and is not reported.",
        "")
    } else "The common-effect estimate was computed with the inverse-variance method and is reported alongside the random-effects estimate."
    tau_txt <- if (identical(ctx$input, "binary-2x2") && identical(pm_, "glmm")) "maximum likelihood (generalised linear mixed model)" else .me_tau2_long(ctx$tau2)
    add("**Pooling model.** Studies were combined using a random-effects model, which was pre-specified as the primary analysis irrespective of the observed heterogeneity. The between-study variance was estimated by %s, and the summary effect and its 95%% confidence interval were obtained by %s. %s All analyses were performed with the meta package (version %s) in R %s.",
        tau_txt, .me_ci_method_long(ctx$hk_flag), common_txt,
        as.character(utils::packageVersion("meta")), sprintf("%s.%s", R.version$major, R.version$minor))
  }

  ## M-4
  pi_txt <- if (isTRUE(fs$pi_reported)) sprintf(", computed on %.3g degrees of freedom, is reported alongside the summary effect to describe the range of effects expected in a future comparable study", fs$pi_df) else " was not reported for this synthesis (see Results for the reason)"
  add("**Heterogeneity.** Heterogeneity was quantified with Cochran's Q, the between-study variance tau-squared, and the I-squared statistic, which was calculated from Cochran's Q. A 95%% prediction interval%s.", pi_txt)

  ## M-5 -- subgroup/covariate columns are resolved through .me_label()
  ## before reaching prose (MUST #22): a raw column name like "ablat" or
  ## "era" must never leak into the Methods paragraph even when the
  ## variable's HUMAN label happens not to share any word with it (caught
  ## in this module's own smoke testing: this paragraph used to interpolate
  ## ctx$subgroup_vars/ctx$metareg_vars -- the raw column names -- directly).
  if (length(ctx$subgroup_vars) || length(ctx$metareg_vars)) {
    sg_labels <- vapply(ctx$subgroup_vars, function(v) .me_label(ctx$labels$covariates, v), character(1))
    mr_labels <- vapply(ctx$metareg_vars, function(v) .me_label(ctx$labels$covariates, v), character(1))
    add("**Subgroup analysis and meta-regression.** Pre-specified subgroup analyses were conducted for %s, with the between-subgroup difference assessed by a test for subgroup differences under the random-effects model. Random-effects meta-regression was used to examine %s; because meta-regression is under-powered when few studies are available, it was restricted to covariates for which at least ten studies contributed data. Subgroup and meta-regression comparisons are observational and were not randomised; they are reported as hypothesis-generating.",
        if (length(sg_labels)) paste(sg_labels, collapse = ", ") else "none",
        if (length(mr_labels)) paste(mr_labels, collapse = ", ") else "none")
  }

  ## M-6
  if (!identical(ctx$design, "single-arm")) {
    add("**Sensitivity analyses.** Robustness was examined by omitting one study at a time (leave-one-out analysis) and by refitting the primary model with alternative between-study variance estimators (Paule-Mandel, DerSimonian-Laird) and with the Hartung-Knapp adjustment to the confidence interval.")
  }

  ## M-7
  if (!identical(ctx$design, "single-arm")) {
    add("**Small-study effects.** Small-study effects were examined with a contour-enhanced funnel plot and with %s, which was pre-specified as the single test for this outcome. Tests for funnel-plot asymmetry were performed only for syntheses that included at least ten studies. The trim-and-fill method was applied as a sensitivity analysis only; the adjusted estimate it produces is not presented as a corrected effect.",
        ctx$bias$default_long %||% "the pre-specified test")
  }

  ## M-8 -- the rare-event clause only claims the Peto analysis was computed
  ## when it actually was (ctx$peto_sens non-NULL); asserting "was computed"
  ## unconditionally is exactly the fabrication this suite exists to catch
  ## (found in this module's own audit: the fit silently failed for
  ## --measure RR and the sentence still claimed success).
  if (identical(ctx$input, "binary-2x2")) {
    ## D14: the "no continuity correction" statement is only true for MH with --zero-cell none.
    cc_txt <- if (!identical(ctx$pool_method %||% "mh", "mh")) "" else switch(ctx$zero_cell %||% "none",
      none = " No continuity correction was applied to the Mantel-Haenszel summary estimate.",
      `add-half` = " A continuity correction of 0.5 was added to the cells of studies with a zero cell (--zero-cell add-half).",
      `all-half` = " A continuity correction of 0.5 was added to all cells of every study (--zero-cell all-half).",
      "")
    add("**Zero cells.** Studies in which no events occurred in either group contribute no information about %s and were excluded from the corresponding synthesis; the number of such studies is reported.%s",
        ctx$measure, cc_txt)
    if (!is.null(ctx$rare) && isTRUE(ctx$rare$is_rare)) {
      if (!is.null(ctx$peto_sens)) {
        add("Because the overall event rate was below 1%, the Peto one-step odds ratio was computed as an additional analysis (Peto's method is odds-ratio-only and was fitted on that scale regardless of the primary effect measure).")
      } else {
        add("Because the overall event rate was below 1%, a Peto one-step odds ratio was attempted as an additional analysis but could not be fitted for this data set; only the Mantel-Haenszel results are reported for the rare-event sensitivity check.")
      }
    }
  }

  ## M-9 software statement
  glmm_clause <- if (isTRUE(ctx$glmm)) sprintf(" and the lme4 package (version %s) for the generalised linear mixed models", as.character(utils::packageVersion("lme4"))) else ""
  add("**Software.** All analyses were performed in R %s using the meta package (version %s)%s. Two-sided P values below 0.05 were considered statistically significant.",
      sprintf("%s.%s", R.version$major, R.version$minor), as.character(utils::packageVersion("meta")), glmm_clause)

  out
}

# =============================================================================
# 4. Results draft (P2 sec 11.2-11.4)
# =============================================================================

.me_het_band_txt <- function(i2) {
  b <- het_band(i2)
  if (is.na(b)) return("not estimable")
  b
}

build_results_draft <- function(ctx, qc) {
  fs <- ctx$fs
  out <- character(0)
  # add(fmt, ...) behaves like sprintf() when given a format + arguments, but
  # add(x) with a SINGLE argument treats x as already-final literal text
  # (never re-runs it through sprintf) -- needed because fill()'s output
  # routinely contains literal "%" (e.g. "95% CI"), which sprintf() would
  # otherwise try to interpret as a directive and fail with "too few
  # arguments" (caught in this module's own smoke testing).
  add <- function(...) {
    args <- list(...)
    txt <- if (length(args) == 1) args[[1]] else do.call(sprintf, args)
    out <<- c(out, txt, "")
  }
  L <- ctx$labels

  ## Boundary-degenerate single-arm: fixed sentence entirely replaces headline
  if (!is.null(ctx$boundary) && isTRUE(ctx$boundary$degenerate)) {
    add(fill("me.refusal.boundary", list(
      k_boundary = as.integer(ctx$boundary$n_boundary), k = as.integer(ctx$boundary$k),
      min_pct = 100 * ctx$boundary$min_prop, max_pct = 100 * ctx$boundary$max_prop)))
  } else if (!is.null(ctx$k) && ctx$k == 1) {
    add(fill("me.refusal.k1", list()))
    add("The single study estimate (%s) was %s (95%% CI %s).",
        ctx$fit$studlab[1], sprintf("%.2f", fs$est_random %||% fs$est_common), fmt_ci(fs$lo_random %||% fs$lo_common, fs$hi_random %||% fs$hi_common))
  } else if (identical(ctx$design, "single-arm")) {
    add("The pooled %s across %d studies (%d participants, %d cases) was %.1f%% (95%% CI %.1f%% to %.1f%%%s). The reported %s in the individual studies ranged from %.1f%% to %.1f%% (median %.1f%%). I-squared was %.1f%%; in syntheses of proportions I-squared is frequently high and is not a reliable guide to how much the underlying proportions differ, so the prediction interval and the observed range of study estimates are given above as the primary description of heterogeneity.",
        L$outcome, ctx$k, ctx$n_total, ctx$n_events,
        100 * fs$est_random, 100 * fs$lo_random, 100 * fs$hi_random,
        if (isTRUE(fs$pi_reported)) sprintf("; 95%% prediction interval %.1f%% to %.1f%%", 100 * fs$pi_lo, 100 * fs$pi_hi) else "",
        L$outcome, 100 * ctx$study_range$min, 100 * ctx$study_range$max, 100 * ctx$study_range$median, fs$i2)
    if (!isTRUE(fs$pi_reported) && !is.null(ctx$k) && ctx$k < 5) add(fill("me.refusal.pi_low_k", list()))
    ## D7: this "sensitivity analysis" sentence is wrong (and contradicts itself) when
    ## Freeman-Tukey IS the primary transform -- suppress it then.
    if (identical(ctx$prop_transform, "pft")) {
      ## Replacement forced footnote for the PFT-primary case (the sensitivity-analysis
      ## wording below would call the primary result a sensitivity analysis).
      add("The pooled %s was estimated on the Freeman-Tukey double-arcsine scale. Back-transformed Freeman-Tukey estimates depend on the sample size substituted at the back-transformation step (see tables/prop_transform_sensitivity.md and qc/pft_n_dependence.csv), so the pooled proportion should be interpreted with that caveat and compared with the logit-scale results in the proportion-transform sensitivity table.",
          L$outcome)
    } else if (!is.null(ctx$pft_sens)) {
      add("As a sensitivity analysis the Freeman-Tukey double-arcsine transformation gave a pooled %s of %.1f%% (95%% CI %.1f%% to %.1f%%). Back-transformed Freeman-Tukey estimates depend on the sample size substituted at the back-transformation step and are reported here only for comparability with earlier reviews; the logit-scale estimate above is the primary result.",
          L$outcome, 100 * ctx$pft_sens$est, 100 * ctx$pft_sens$lo, 100 * ctx$pft_sens$hi)
    }
  } else {
    ## PI goes through fmt_ci like every other interval in this draft, so the
    ## headline sentence and the later PI sentence render identically.
    pi_txt <- if (isTRUE(fs$pi_reported)) sprintf("; 95%% prediction interval %s", fmt_ci(fs$pi_lo, fs$pi_hi)) else ""
    ## The `generic` branch (already-extracted HR/OR/etc) has no event-count
    ## column at all (P2 sec 2.1 does not name one), so ctx$n_events is
    ## genuinely NA there -- printing it with %d produced the literal string
    ## "NA events" in the headline sentence. Drop the clause instead of
    ## fabricating a count. n_total is comma-formatted to match how it is
    ## already shown in every table (n_total is NEVER NA -- generic still
    ## requires k, i.e. participants are always summed from the primary fit).
    n_total_txt <- format(as.integer(ctx$n_total %||% NA_integer_), big.mark = ",", scientific = FALSE)
    participants_clause <- if (is.na(ctx$n_events %||% NA_integer_)) {
      sprintf("%s participants", n_total_txt)
    } else {
      sprintf("%s participants, %s events", n_total_txt, format(as.integer(ctx$n_events), big.mark = ",", scientific = FALSE))
    }
    add("Pooling %d studies (%s), the summary %s was %.2f (95%% CI %s; %s; I-squared = %.1f%%, 95%% CI %s; tau-squared = %.4g%s).",
        ctx$k, participants_clause, ctx$measure, fs$est_random,
        fmt_ci(fs$lo_random, fs$hi_random), fmt_p(fs$p_random, style = "full"), fs$i2,
        if (!is.na(fs$i2_lo)) sprintf("%.1f%% to %.1f%%", fs$i2_lo, fs$i2_hi) else "not estimable",
        fs$tau2, pi_txt)
    if (!is.null(ctx$absolute_effect)) {
      ae <- ctx$absolute_effect
      add("This corresponds to %.1f %s events per 1000 participants (95%% CI %s), assuming a control-group risk of %.1f%%.",
          abs(ae$n), ae$direction, fmt_ci(ae$lo, ae$hi, digits = 1), 100 * ae$baseline)
    }
    if (isTRUE(ctx$report_both) && !is.na(fs$est_common)) {
      add("The %s common-effect estimate was %.2f (95%% CI %s).", me_common_label(ctx$input, ctx$pool_method %||% "mh"),   # D14
          fs$est_common, fmt_ci(fs$lo_common, fs$hi_common))
    }
    add("Between-study heterogeneity was %s (I-squared = %.1f%%, %s for Cochran's Q).",
        .me_het_band_txt(fs$i2), fs$i2, fmt_p(fs$q_p, style = "full"))
    if (isTRUE(fs$pi_reported)) {
      null_excluded <- (fs$lo_random > ctx$null_value) || (fs$hi_random < ctx$null_value)
      pi_excludes <- (fs$pi_lo > ctx$null_value) || (fs$pi_hi < ctx$null_value)
      if (null_excluded && !pi_excludes) {
        ## Name the actual measure and null value rather than the vague
        ## "a higher/lower effect" (found in this module's own audit: the
        ## intended meaning was specifically "a risk ratio above 1", not a
        ## generic direction word with no scale attached).
        null_txt <- format(ctx$null_value)
        ## Indefinite article by the SPOKEN initial of the abbreviation:
        ## initialisms whose first letter is pronounced with a vowel sound
        ## (O-R, R-R, H-R, M-D, S-M-D, I-RR, ...) take "an", not "a".
        art <- if (grepl("^[AEFHILMNORSX]", ctx$measure)) "an" else "a"
        direction_txt <- if (fs$ratio) {
          sprintf("%s %s %s %s", art, ctx$measure, if (fs$est_random < ctx$null_value) "above" else "below", null_txt)
        } else {
          sprintf("%s %s on the opposite side of %s from the summary estimate", art, ctx$measure, null_txt)
        }
        add("Although the confidence interval for the summary effect excluded %s, the 95%% prediction interval (%s) did not, indicating that a future study in a comparable setting could still observe %s.",
            null_txt, fmt_ci(fs$pi_lo, fs$pi_hi), direction_txt)
      }
    } else if (!is.null(ctx$k) && ctx$k >= 5) {
      # k>=5 but PI withheld for another reason should not happen; nothing to add.
    } else if (!is.null(ctx$k) && ctx$k < 5) {
      add(fill("me.refusal.pi_low_k", list()))
    }
  }

  ## dropped studies (ME-01)
  if (isTRUE(ctx$k_all > ctx$k)) {
    add(fill("me.refusal.doublezero", list(k_dropped = as.integer(ctx$k_all - ctx$k), k_all = as.integer(ctx$k_all), measure = ctx$measure)))
  }

  ## rare event (ME-02)
  if (!is.null(ctx$rare) && isTRUE(ctx$rare$is_rare) && !is.null(ctx$peto_sens)) {
    add("Because the overall event rate was %.2f%% (below 1%%), the Peto odds ratio was computed as a parallel analysis: %.2f (95%% CI %s).",
        100 * ctx$rare$rate, ctx$peto_sens$est, fmt_ci(ctx$peto_sens$lo, ctx$peto_sens$hi))
  }

  ## subgroup
  if (!is.null(ctx$subgroup_results) && nrow(ctx$subgroup_results) >= 2) {
    sg <- ctx$subgroup_results
    add("Subgroup analysis by %s: %s; the test for subgroup differences gave %s (Q = %.2f, df = %d).",
        ctx$subgroup_label,
        paste(sprintf("%s (%s: %.2f, 95%% CI %s; %s)", sg$level, ctx$measure, sg$estimate,
                      mapply(fmt_ci, sg$ci_low, sg$ci_high),
                      vapply(sg$k, .me_n_studies, character(1))), collapse = "; "),
        fmt_p(ctx$subgroup_qb_p, style = "full"), ctx$subgroup_qb, as.integer(ctx$subgroup_qb_df))
    for (i in seq_len(nrow(sg))) {
      if (sg$k[i] < 4) add(fill("me.refusal.subgroup_small_k",
                               list(level = sg$level[i], n_studies = .me_n_studies(sg$k[i]))))
    }
  }

  ## meta-regression
  for (nm in names(ctx$metareg_results)) {
    r <- ctx$metareg_results[[nm]]
    lbl <- (ctx$labels$covariates %||% list())[[nm]] %||% nm
    add("In random-effects meta-regression, %s was associated with the %s (coefficient %.4g, SE %.4g; %s), accounting for %.1f%% of the between-study variance; residual heterogeneity remained (residual I-squared = %.1f%%).",
        lbl, ctx$measure, r$coef, r$se, fmt_p(r$qm_p, style = "full"), r$r2, r$resid_i2)
    if (isTRUE(r$underpowered)) add(fill("me.refusal.metareg_underpowered", list(covariate_label = lbl, k = as.integer(r$k))))
  }

  ## leave-one-out
  if (!is.null(ctx$loo)) {
    ## D2/D13: proportions are shown as percentages (leave_one_out() back-transforms them);
    ## for difference measures the change is relative to the summary CI half-width; the
    ## "unchanged" claims are made only when no leave-one-out CI changed side of the null.
    lo_ <- ctx$loo
    is_prop_loo <- isTRUE(lo_$is_prop)
    est_txt <- if (is_prop_loo) sprintf("%.1f%%", 100 * lo_$driver_est) else sprintf("%.2f", lo_$driver_est)
    ci_txt <- if (is_prop_loo) sprintf("%.1f%% to %.1f%%", 100 * lo_$driver_lo, 100 * lo_$driver_hi) else fmt_ci(lo_$driver_lo, lo_$driver_hi)
    basis_txt <- if (identical(lo_$change_basis, "ci_half_width")) " of the half-width of the summary confidence interval" else ""
    changed_what <- c(if (isTRUE(lo_$any_direction_changed)) "the direction of the effect",
                      if (isTRUE(lo_$any_sig_changed)) "statistical significance (whether the confidence interval excluded the null value)")
    unchanged <- !is_prop_loo && length(changed_what) == 0
    changed_tail <- if (length(changed_what)) sprintf("; however, %s changed when %s was omitted", paste(changed_what, collapse = " and "),
                                                        if (length(lo_$changed_studies) > 1) paste("each of", paste(lo_$changed_studies, collapse = ", "))
                                                        else paste(lo_$changed_studies, collapse = ", ")) else ""
    if (lo_$max_pct < 10) {
      add("The summary estimate was robust to the removal of any single study; the largest change was %.1f%%%s (%s omitted)%s.",
          lo_$max_pct, basis_txt, lo_$driver_study,
          if (is_prop_loo) "" else if (unchanged) ", and the direction and statistical significance of the result were unchanged" else changed_tail)
    } else if (lo_$max_pct <= 20) {
      add("Omitting %s changed the summary estimate by %.1f%%%s (%s, 95%% CI %s)%s.",
          lo_$driver_study, lo_$max_pct, basis_txt, est_txt, ci_txt,
          if (is_prop_loo) "" else if (unchanged) "; the direction of the effect and its statistical significance were unchanged" else changed_tail)
    } else {
      add("The summary estimate was sensitive to the removal of %s, which changed it by %.1f%%%s (%s, 95%% CI %s)%s. This result should be interpreted as dependent on a single study.",
          lo_$driver_study, lo_$max_pct, basis_txt, est_txt, ci_txt, if (is_prop_loo) "" else changed_tail)
    }
  }

  ## tau2 sensitivity (ME-10 forced sentence)
  if (!is.null(ctx$tau_sens) && isTRUE(ctx$tau_sens$disagree)) {
    add("Re-estimating the between-study variance with the Paule-Mandel and DerSimonian-Laird estimators gave summary %ss of %.2f (95%% CI %s) and %.2f (95%% CI %s); the three estimators did not agree on whether the confidence interval excluded %s.",
        ctx$measure, ctx$tau_sens$pm$est, fmt_ci(ctx$tau_sens$pm$lo, ctx$tau_sens$pm$hi),
        ctx$tau_sens$dl$est, fmt_ci(ctx$tau_sens$dl$lo, ctx$tau_sens$dl$hi), format(ctx$null_value))
  }

  ## bias tests
  if (!is.null(ctx$bias)) {
    if (!isTRUE(ctx$bias$k_ok)) {
      add(fill("me.refusal.bias_low_k", list()))
    } else {
      add("Small-study effects were assessed with %s: %s.", ctx$bias$default_long, fmt_p(ctx$bias$default_p, style = "full"))
      if (isTRUE(ctx$bias$disagree)) add(fill("me.refusal.bias_inconsistent", list(bias_test_long = ctx$bias$default_long)))
    }
  } else if (identical(ctx$design, "single-arm") && isTRUE(ctx$singlearm_bias_requested)) {
    add(fill("me.refusal.singlearm_bias", list()))
  }
  if (identical(ctx$design, "single-arm")) {
    add("No funnel plot or formal small-study-effects test is reported for this single-arm synthesis because standard-error asymmetry is mechanically related to the proportion and study size; this limitation should be considered when interpreting the pooled proportion.")
  }

  ## trim-and-fill (always sensitivity-table only; forced sentence if I2>50)
  if (!is.null(ctx$trimfill)) {
    if (isTRUE(fs$i2 > 50)) {
      add(fill("me.refusal.trimfill_het", list(k0 = as.integer(ctx$trimfill$k0), measure = ctx$measure,
                                                est_tf = ctx$trimfill$est, lo_tf = ctx$trimfill$lo, hi_tf = ctx$trimfill$hi)))
    } else {
      add("Trim-and-fill imputed %d studies (adjusted %s %.2f, 95%% CI %s); reported as a sensitivity analysis, not a corrected estimate.",
          ctx$trimfill$k0, ctx$measure, ctx$trimfill$est, fmt_ci(ctx$trimfill$lo, ctx$trimfill$hi))
    }
  }

  ## k-small limitation (2-4)
  if (!is.null(ctx$k) && ctx$k >= 2 && ctx$k < 5) add(fill("me.refusal.k_small", list(k = as.integer(ctx$k))))

  out
}

# =============================================================================
# 5. Legends draft (P2 sec 11.5)
# =============================================================================

build_legends_draft <- function(ctx) {
  fs <- ctx$fs
  L <- ctx$labels
  out <- character(0)
  # add(fmt, ...) behaves like sprintf() when given a format + arguments, but
  # add(x) with a SINGLE argument treats x as already-final literal text
  # (never re-runs it through sprintf) -- needed because fill()'s output
  # routinely contains literal "%" (e.g. "95% CI"), which sprintf() would
  # otherwise try to interpret as a directive and fail with "too few
  # arguments" (caught in this module's own smoke testing).
  add <- function(...) {
    args <- list(...)
    txt <- if (length(args) == 1) args[[1]] else do.call(sprintf, args)
    out <<- c(out, txt, "")
  }
  het_sent <- ctx$het_sentence %||% ""

  figure_number <- 0L
  add_figure <- function(title, ...) {
    figure_number <<- figure_number + 1L
    add(paste0("**Figure ", figure_number, ". ", title, "**"), ...)
  }

  if (identical(ctx$design, "single-arm")) {
    ## D7: legend follows the fitted --prop-transform.
    pt_leg <- ctx$prop_transform %||% "logit-glmm"
    model_leg <- switch(pt_leg,
      `logit-glmm` = "from a random-intercept logistic regression on the logit scale, back-transformed to the proportion scale",
      `logit-iv` = "from a random-effects inverse-variance model on the logit scale, back-transformed to the proportion scale",
      pft = "from a random-effects inverse-variance model on the Freeman-Tukey double-arcsine scale, back-transformed to the proportion scale",
      pas = "from a random-effects inverse-variance model on the arcsine square-root scale, back-transformed to the proportion scale",
      raw = "from a random-effects inverse-variance model on the raw proportion scale",
      "from a random-effects model")
    weight_leg <- if (identical(pt_leg, "logit-glmm")) "Study weights are not defined for the generalised linear mixed model and are therefore not shown."
                  else "Study weights are random-effects inverse-variance weights."
    add_figure("Forest plot of %s. Study-level proportions are shown with exact (Clopper-Pearson) 95%% confidence intervals; the diamond is the pooled proportion %s, and the bar below it is the 95%% prediction interval. %s %s",
        L$outcome, model_leg, weight_leg, het_sent)
  } else {
    ## --group-e/--group-c have no meaning for a `generic` extraction table
    ## (already-computed HR/OR/etc with no arms of its own to name -- SKILL.md
    ## calls this branch "the one most observational meta-analyses actually
    ## need"), so this clause must not hard-stop with MS_MISSING_LABEL just
    ## because they were not supplied. Only binary-2x2/continuous forest
    ## plots actually have "Experimental"/"Control" columns to describe.
    group_clause <- if (!is.null(L$group_e) && nzchar(L$group_e %||% "") && !is.null(L$group_c) && nzchar(L$group_c %||% "")) {
      sprintf(": %s for %s versus %s", ctx$measure, L$group_e, L$group_c)
    } else {
      sprintf(": %s", ctx$measure)
    }
    add_figure("Forest plot of %s%s. Squares represent individual study estimates with areas proportional to the inverse-variance weight; horizontal lines are 95%% confidence intervals. The diamond represents the random-effects summary estimate (%s estimator for tau-squared) and the horizontal bar below it is the 95%% prediction interval. %s",
        L$outcome, group_clause, .me_tau2_long(ctx$tau2), het_sent)
  }

  if (!identical(ctx$design, "single-arm")) {
    bias_sent <- if (!is.null(ctx$bias) && isTRUE(ctx$bias$k_ok)) {
      sprintf("%s gave %s.", ctx$bias$default_long, fmt_p(ctx$bias$default_p, style = "full"))
    } else fill("me.refusal.bias_low_k", list())
    add_figure("Contour-enhanced funnel plot of %s against its standard error for the %d studies contributing to the %s synthesis. Shaded regions mark conventional milestones of statistical significance; asymmetry that places missing studies in the non-significant (white) region is more consistent with non-reporting bias than asymmetry confined to the significant regions. %s",
        ctx$measure, ctx$k, L$outcome, bias_sent)
  }

  ## This legend must match run_meta.R's actual figure-generation gate
  ## exactly (`!is.null(loo) && design != "single-arm"`) -- forest_loo.png is
  ## never produced for single-arm (found in this module's own audit: the
  ## legend text described a leave-one-out FIGURE that did not exist in the
  ## single-arm branch's output directory, only its data table did).
  if (!identical(ctx$design, "single-arm") && !is.null(ctx$loo)) {
    add_figure("Leave-one-out sensitivity analysis. Each row gives the random-effects summary %s recomputed with the labelled study omitted.", ctx$measure)
  }

  if (!identical(ctx$design, "single-arm") && !is.null(ctx$subgroup_results)) {
    add_figure("Subgroup forest plot by %s. Rows show the random-effects summary %s for each labelled subgroup level.", ctx$subgroup_label, ctx$measure)
  }
  if (!identical(ctx$design, "single-arm") && !is.null(ctx$trimfill)) {
    add_figure("Trim-and-fill funnel plot. This sensitivity display is not a corrected primary estimate.")
  }
  for (nm in names(ctx$metareg_results)) {
    lbl <- (ctx$labels$covariates %||% list())[[nm]] %||% nm
    add_figure("Bubble plot of the study-level %s against %s. Bubble areas are proportional to the random-effects meta-regression weight; the line is the fitted meta-regression, with its 95%% confidence band.", ctx$measure, lbl)
  }
  if (!identical(ctx$design, "single-arm") && ctx$k >= 2) {
    add_figure("Sensitivity overview. This technical-supplement figure compares pooling variants fitted to the same study set; underlying values are in qc/sensitivity.csv.")
  }

  out
}
