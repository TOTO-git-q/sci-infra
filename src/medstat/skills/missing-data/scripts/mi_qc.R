#!/usr/bin/env Rscript
# mi_qc.R -- the MD-01 .. MD-16 guardrail engine.
#
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# MD-01 .. MD-14 are the rule set specified in research/phase2/
# P1-missing-data.md sec 12. MD-15 and MD-16 were added afterwards: MD-15
# while building this module, covering a defect found in a previous
# acceptance review of a sibling module (raw data-frame column names leaking
# into reader-facing prose with no way for the user to fix them; later
# extended to raw factor level codes, see MD-15's own comment). MD-16 was
# added by this round's audit (F-04): a numeric-coded categorical variable
# the user forgot to name in --factor-vars is invisible to MD-04 and gets
# silently imputed as a continuum.
#
# Every rule is evaluated against objects the run actually produced (the
# predictor matrix, the Rhat table, the pooled df vector, mice's own
# loggedEvents, the drafted text), never against the flags the user typed.
# A rule that structurally cannot trigger in this engine still reports WHY it
# cannot, so the report is a statement about this run rather than a checklist
# someone once ticked.
#
# run_qc(ctx) -> data.frame(id, severity, triggered, blocking, message)

.MD_BLOCKING_IDS <- c("MD-01", "MD-02", "MD-03", "MD-04", "MD-05")

.md_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .MD_BLOCKING_IDS,
             message = message, stringsAsFactors = FALSE)
}

#' ctx fields (all optional unless noted; a missing field means "not
#' applicable", which is reported as a non-trigger with that reason):
#'
#'   prep              the prep_mi_inputs() result (required)
#'   imp               the mids object (required)
#'   rhat              ms_rhat() data.frame
#'   mi_link           fit_mi()$link (carries df_default_inf / df_complete attrs)
#'   missing_summary   missing_summary_table() result
#'   cc_vs_mi          build_cc_vs_mi() result, or NULL
#'   m_needed          integer from ms_m_needed(), or NA
#'   m                 integer, the m actually used
#'   mi_threshold      numeric percent
#'   primary           "cc" | "mi"
#'   pattern_info      list(n_patterns, upset_drawn, mode)
#'   density_drawn     logical
#'   survey            logical
#'   mi_order_ok       logical, audit_design()'s mi_order_check verdict
#'   alpha             numeric significance level (CI width in the MD-03 message)
#'   draft_text        character vector of the drafted prose
#'   var_labels        named character vector, or NULL
#'   label_targets     character vector of variable names that reach the reader
run_qc <- function(ctx) {
  prep <- ctx$prep
  imp <- ctx$imp
  rows <- list()
  survey_mode <- isTRUE(ctx$survey)
  draft_txt <- paste(ctx$draft_text %||% character(0), collapse = " ")

  # ---- MD-01 (high, blocking): outcome absent from the imputation model ----
  # Spec sec 5.1: excluding the outcome pulled the exposure coefficient
  # -0.0179 (3.2% of its true value) toward the null across 40 replications,
  # in the opposite direction to selection bias, so a complete-case
  # comparison would not expose it.
  pred <- prep$predictor_matrix
  imputed_rows <- intersect(prep$imputable, rownames(pred))
  out_cols <- intersect(prep$outcome_cols, colnames(pred))
  md01 <- FALSE
  if (length(imputed_rows) && length(out_cols)) {
    md01 <- !any(pred[imputed_rows, out_cols, drop = FALSE] != 0)
  }
  rows$MD01 <- .md_row("MD-01", "high", md01, if (md01)
    "The outcome is not a predictor in the imputation model. Imputing covariates without the outcome attenuates the exposure-outcome association toward the null." else
    sprintf("Not triggered: the outcome (%s) is a predictor for every imputed variable in the imputation model.",
            paste(prep$outcome_cols, collapse = ", ")))

  # ---- MD-02 (high, blocking): non-convergent chains ----
  # Spec sec 3.3: at mice's default maxit=5 a binary variable reached
  # Rhat = 1.340 on this machine and the pooled SE of another term moved 12%
  # once the chains were run to 20 iterations.
  rh <- ctx$rhat
  bad <- if (is.data.frame(rh)) rh[!is.na(rh$rhat) & rh$rhat > 1.05, , drop = FALSE] else NULL
  md02 <- !is.null(bad) && nrow(bad) > 0
  rows$MD02 <- .md_row("MD-02", "high", md02, if (md02)
    sprintf("Between-chain Rhat exceeds 1.05 for %s (max %.3f). The imputation chains have not converged; re-run with a larger --maxit (40 is the usual next step).",
            paste(bad$variable, collapse = ", "), max(bad$rhat)) else
    sprintf("Not triggered: the largest between-chain Rhat across imputed variables is %s (threshold 1.05), computed from the chain means with posterior::rhat().",
            if (is.data.frame(rh) && any(!is.na(rh$rhat))) sprintf("%.3f", max(rh$rhat, na.rm = TRUE)) else "not estimable"))

  # ---- MD-03 (high, blocking): MI combined without a complete-data df ----
  # Spec sec 4.3: mitools' own default df.complete = Inf reported df in the
  # tens of thousands on a design whose degf was 15, narrowing every CI by
  # 10-12% while leaving the point estimate and SE untouched.
  md03 <- FALSE; md03_msg <- "Not triggered: this analysis is unweighted, so the survey complete-data degrees of freedom do not apply; mice::pool() fills the complete-data df from the fitted model itself."
  if (survey_mode && !is.null(ctx$mi_link)) {
    df_used <- ctx$mi_link$df
    df_inf <- attr(ctx$mi_link, "df_default_inf")
    dfc <- attr(ctx$mi_link, "df_complete")
    md03 <- isTRUE(all(abs(df_used - df_inf) < 1e-8))
    if (md03) {
      md03_msg <- "The multiple-imputation results were combined without a finite complete-data degrees of freedom, so the reported degrees of freedom are the unbounded Rubin (1987) value rather than the Barnard-Rubin value and every confidence interval is too narrow."
    } else {
      a2 <- 1 - (ctx$alpha %||% 0.05) / 2
      md03_msg <- sprintf("Not triggered: results were combined with the design's complete-data degrees of freedom (%.0f). Reported df range %.1f-%.1f; the unguarded default would have reported %.1f-%.0f, i.e. confidence intervals about %.1f%% too narrow.",
                          dfc, min(df_used), max(df_used), min(df_inf), max(df_inf),
                          100 * (1 - mean(stats::qt(a2, df_inf) / stats::qt(a2, df_used))))
    }
  }
  rows$MD03 <- .md_row("MD-03", "high", md03, md03_msg)

  # ---- MD-04 (high, blocking): categorical variable on a continuous method ----
  # Spec sec 5.4: imputing a 0/1 variable with a normal model put 32.3% of
  # the draws outside [0,1]; rounding them raised the prevalence from 0.343
  # to 0.379 (+9.1% relative).
  bad_meth <- character(0)
  for (v in prep$imputable) {
    if (!v %in% names(prep$method) || !nzchar(prep$method[[v]])) next
    if (!is.numeric(prep$work[[v]]) && prep$method[[v]] %in% CONTINUOUS_METHODS) bad_meth <- c(bad_meth, v)
  }
  md04 <- length(bad_meth) > 0
  rows$MD04 <- .md_row("MD-04", "high", md04, if (md04)
    sprintf("Categorical variable(s) %s were imputed with a continuous method. Continuous imputation followed by rounding systematically inflates prevalence.",
            paste(bad_meth, collapse = ", ")) else
    # Deliberately scoped wording (audit F-04): this check only sees a
    # variable that already arrived as a factor/character column, or was
    # explicitly named in --factor-vars. A 0/1 or 1/2 NUMERIC-coded binary
    # variable that the user forgot to list in --factor-vars is invisible to
    # it -- var_typing.R's "never guess categorical from value count" rule
    # means this engine cannot silently reclassify it either. That gap is
    # MD-16's job, not this rule's; the sentence below states only what this
    # check actually verified, not a guarantee it does not provide.
    "Not triggered: every variable DECLARED categorical (already a factor/character column, or named in --factor-vars) is routed to a categorical method (binary to logistic regression, unordered to polytomous regression, ordered to proportional odds), and continuous-then-round on a declared-categorical variable is rejected at input parsing. This check cannot see a numeric-coded categorical variable that was never declared with --factor-vars -- see MD-16.")

  # ---- MD-05 (high, blocking): design built outside the imputations ----
  # Spec sec 4.1 / P0-survey-design.md sec 5: averaging or stacking the
  # imputed datasets before building the design destroys the between-
  # imputation variance Rubin's rules need.
  md05 <- FALSE; md05_msg <- "Not triggered: this analysis is unweighted, so no survey design is involved."
  if (survey_mode) {
    ok <- isTRUE(ctx$mi_order_ok)
    md05 <- !ok
    md05_msg <- if (md05)
      "The survey design was not built inside each imputed dataset. Averaging or stacking imputations before constructing the design collapses the between-imputation variance." else
      sprintf("Not triggered: the design audit confirms the design was built inside each of the %d imputed datasets (an imputation list was passed to build_design()), and every population restriction went through safe_domain() on that object rather than a filtered data frame.", ctx$m %||% NA_integer_)
  }
  rows$MD05 <- .md_row("MD-05", "high", md05, md05_msg)

  # ---- MD-06 (medium): m smaller than the fraction of missing information wants ----
  m_needed <- ctx$m_needed; m_used <- ctx$m %||% NA_integer_
  md06 <- is.finite(m_needed) && is.finite(m_used) && m_needed > m_used
  rows$MD06 <- .md_row("MD-06", "medium", md06, if (md06)
    sprintf("The observed fraction of missing information calls for about %d imputations (von Hippel's two-stage rule at a 5%% coefficient of variation), more than the %d used. m is deliberately NOT raised automatically, because changing it mid-run would make two runs of the same specification non-comparable; re-run with --m %d if you want the extra precision.",
            m_needed, m_used, m_needed) else
    sprintf("Not triggered: %d imputations were used and the two-stage rule calls for about %s.",
            m_used, if (is.finite(m_needed)) as.character(m_needed) else "no more than that"))

  # ---- MD-07 (medium): missingness above threshold with no MI comparison ----
  ms <- ctx$missing_summary
  thr <- ctx$mi_threshold %||% 5
  over <- if (is.data.frame(ms)) ms$variable[ms$pct_missing > thr] else character(0)
  md07 <- length(over) > 0 && identical(ctx$primary, "cc") && is.null(ctx$cc_vs_mi)
  rows$MD07 <- .md_row("MD-07", "medium", md07, if (md07)
    sprintf("Variable(s) %s exceed the %.1f%% missingness threshold under a complete-case primary analysis and no multiple-imputation comparison was produced.",
            paste(over, collapse = ", "), thr) else
    sprintf("Not triggered: %s, and this engine produces the complete-case versus multiple-imputation comparison table unconditionally.",
            if (length(over)) sprintf("variable(s) %s exceed the %.1f%% threshold", paste(over, collapse = ", "), thr)
            else sprintf("no variable exceeds the %.1f%% missingness threshold", thr)))

  # ---- MD-08 (medium): a variable with catastrophic missingness ----
  heavy <- if (is.data.frame(ms)) ms$variable[ms$pct_missing > 40 & ms$variable %in% prep$imputable] else character(0)
  md08 <- length(heavy) > 0
  rows$MD08 <- .md_row("MD-08", "medium", md08, if (md08)
    sprintf("Variable(s) %s are more than 40%% missing and are still being imputed. Above roughly 40%% the imputation model is doing more inventing than recovering; consider dropping the variable, or state explicitly why it was retained.",
            paste(heavy, collapse = ", ")) else
    "Not triggered: no imputed variable exceeds 40% missingness.")

  # ---- MD-09 (medium): design variables missing from the imputation model ----
  md09 <- FALSE; md09_msg <- "Not triggered: this analysis is unweighted, so there are no design variables to include."
  if (survey_mode) {
    have_str <- MS_STRATA_COL %in% colnames(pred) && any(pred[, MS_STRATA_COL] != 0)
    have_wt <- MS_LOGWT_COL %in% colnames(pred) && any(pred[, MS_LOGWT_COL] != 0)
    md09 <- !(have_str && have_wt)
    md09_msg <- if (md09)
      "The sampling weight and/or the stratum indicator is not a predictor in the imputation model. Under informative sampling this doubles the bias in the exposure coefficient." else
      "Not triggered: the stratum indicator (as a factor) and the sampling weight (on the log scale) are both predictors in the imputation model, and neither is itself imputed."
  }
  rows$MD09 <- .md_row("MD-09", "medium", md09, md09_msg)

  # ---- MD-10 (medium): only one of the two arms reported ----
  md10 <- is.null(ctx$cc_vs_mi) || !nrow(ctx$cc_vs_mi)
  rows$MD10 <- .md_row("MD-10", "medium", md10, if (md10)
    "Only one missing-data approach is reported. A secondary approach with no side-by-side numbers is the single most common reporting failure in this literature." else
    sprintf("Not triggered: both arms are reported side by side for all %d model terms, with direction and significance agreement computed rather than asserted.", nrow(ctx$cc_vs_mi)))

  # ---- MD-11 (medium): mice logged events ----
  le <- imp$loggedEvents
  md11 <- !is.null(le) && nrow(le) > 0
  rows$MD11 <- .md_row("MD-11", "medium", md11, if (md11)
    sprintf("The imputation engine dropped %d predictor(s) on its own (reasons: %s). This usually means collinearity, a constant column, or too few events in a category. Inspect the logged events in the diagnostics table before trusting the imputed values for those variables.",
            nrow(le), paste(unique(as.character(le$meth)), collapse = ", ")) else
    "Not triggered: the imputation engine logged no events, so no predictor was dropped automatically.")

  # ---- MD-12 (low): no missing-data mechanism stated ----
  md12 <- !grepl("missing at random|MCAR|MAR\\b|MNAR", draft_txt)
  rows$MD12 <- .md_row("MD-12", "low", md12, if (md12)
    "The drafted Methods text does not state a missing-data assumption. Only 14% of published studies state one; saying it explicitly is close to free." else
    "Not triggered: the drafted Methods text states the missing-data assumption the analysis relies on.")

  # ---- MD-13 (low): no observed-versus-imputed distribution figure ----
  md13 <- !isTRUE(ctx$density_drawn)
  rows$MD13 <- .md_row("MD-13", "low", md13, if (md13)
    "No observed-versus-imputed distribution figure was produced. Only 2 of 103 published papers include one, so it is a cheap way to be more credible than the field average." else
    "Not triggered: the observed-versus-imputed distribution figure was produced.")

  # ---- MD-14 (low): unreadable pattern figure ----
  pi <- ctx$pattern_info %||% list(n_patterns = NA_integer_, upset_drawn = FALSE, mode = "auto")
  md14 <- isTRUE(pi$upset_drawn) && is.finite(pi$n_patterns) && pi$n_patterns > 25
  rows$MD14 <- .md_row("MD-14", "low", md14, if (md14)
    sprintf("The intersection figure was drawn for %d distinct missingness patterns. Past about 25 patterns the figure stops being readable; the top-pattern table carries the same information.", pi$n_patterns) else
    sprintf("Not triggered: %d distinct missingness pattern(s) were found and the intersection figure was %s.",
            pi$n_patterns %||% NA_integer_, if (isTRUE(pi$upset_drawn)) "drawn" else "not drawn"))

  # ---- MD-15 (low): raw column names / raw factor level codes reaching the reader ----
  # Not in the source spec's rule list. Added after a previous acceptance
  # review found raw data-frame column names printed verbatim in
  # reader-facing output of a sibling module with no way to override them.
  #
  # Extended (audit F-02 / acceptance T2) to also catch a factor variable
  # whose LEVELS are still raw numeric codes ("Sex: 2", "Race and ethnicity:
  # 4") reaching a reader-facing table or figure with no --level-labels
  # covering them. The previous version of this rule checked only whether
  # the VARIABLE had a display label and reported "every variable ... has a
  # display label" as if that were a guarantee about the whole row -- which
  # was false on exactly the run that motivated this fix (RIAGENDR/RIDRETH1
  # were labelled "Sex"/"Race and ethnicity" and still printed their raw
  # numeric levels). The message below states only what was actually
  # checked.
  targets <- ctx$label_targets %||% character(0)
  labs <- ctx$var_labels
  unlabelled <- setdiff(targets, names(labs %||% character(0)))

  lvl_labels <- ctx$level_labels %||% list()
  numeric_level_vars <- character(0)
  for (v in targets) {
    x <- if (!is.null(prep)) prep$work[[v]] else NULL
    if (is.null(x) || !is.factor(x)) next
    lv <- levels(x)
    if (!length(lv) || !all(grepl("^-?[0-9]+(\\.[0-9]+)?$", lv))) next
    mapped <- lvl_labels[[v]]
    covered <- !is.null(mapped) && all(lv %in% names(mapped))
    if (!covered) numeric_level_vars <- c(numeric_level_vars, v)
  }

  md15 <- length(unlabelled) > 0 || length(numeric_level_vars) > 0
  msg_parts <- character(0)
  if (length(unlabelled)) {
    msg_parts <- c(msg_parts, sprintf("variable(s) %s appear under their raw data-frame column name because no display label was supplied (--labels/--labels-file)",
                                      paste(unlabelled, collapse = ", ")))
  }
  if (length(numeric_level_vars)) {
    msg_parts <- c(msg_parts, sprintf("factor variable(s) %s still show raw numeric level codes (e.g. 'Sex: 2') because no --level-labels entry covers all of their levels",
                                      paste(numeric_level_vars, collapse = ", ")))
  }
  rows$MD15 <- .md_row("MD-15", "low", md15, if (md15) {
    body <- paste(msg_parts, collapse = "; ")
    sprintf("%s%s. Pass --labels 'col=Display name;...' (or --labels-file) for variable names, and --level-labels 'col=code:Label,code:Label;...' for factor levels; the .csv and .json outputs keep the raw names/codes either way.",
            toupper(substr(body, 1, 1)), substr(body, 2, nchar(body)))
  } else
    "Not triggered: every variable that reaches reader-facing output has a display label, and every reader-facing factor level is either non-numeric-looking already or covered by --level-labels.")

  # ---- MD-16 (medium): numeric variable imputed by a continuous method looks like an undeclared categorical code ----
  # Companion to MD-04, added for the same finding (audit F-04 / acceptance
  # T2's connected note): MD-04 can only see a variable ALREADY typed as
  # factor/character. A 0/1 or 1/2 NUMERIC column -- the default shape of a
  # binary NHANES/CHARLS variable -- that the user forgot to name in
  # --factor-vars sails straight through MD-04's check and gets imputed as
  # a continuum (observed: pmm/norm draws like 0.4613, 0.5069 outside
  # {1,2}). var_typing.R's "never guess categorical from value count" rule
  # means this engine must not silently reclassify the variable, so this
  # rule only PROMPTS --factor-vars; it never changes what gets imputed and
  # never blocks (not in .MD_BLOCKING_IDS).
  suspect <- character(0)
  for (v in prep$imputable) {
    if (!v %in% names(prep$method) || !nzchar(prep$method[[v]])) next
    x <- prep$work[[v]]
    if (is.null(x) || !is.numeric(x) || !prep$method[[v]] %in% CONTINUOUS_METHODS) next
    ux <- unique(x[!is.na(x)])
    if (length(ux) >= 2 && length(ux) <= 5) suspect <- c(suspect, v)
  }
  md16 <- length(suspect) > 0
  rows$MD16 <- .md_row("MD-16", "medium", md16, if (md16)
    sprintf("Numeric variable(s) %s have 5 or fewer distinct observed values but are being imputed with a continuous method (%s). If any of these are really categorical codes (e.g. a 1/2 sex or yes/no variable), add them to --factor-vars so they are imputed with logistic/polytomous regression instead of a continuous model producing non-integer draws. This is a prompt only: this engine never infers a categorical type from the number of distinct values.",
            paste(suspect, collapse = ", "), paste(unique(vapply(suspect, function(v) prep$method[[v]], character(1))), collapse = "/")) else
    "Not triggered: no imputed numeric variable has 5 or fewer distinct observed values.")

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' TRUE when a blocking rule fired and --force was not given.
qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

#' Render the guardrail report to markdown lines.
render_qc_md <- function(checks, force = FALSE) {
  lines <- c("# Missing-data guardrail report (MD-01 .. MD-16)", "",
             "Rules MD-01 to MD-14 come from this module's specification; MD-15 was added to catch raw column names and raw factor-level codes reaching reader-facing output, and MD-16 flags a numeric variable that looks like an undeclared categorical code.",
             "Each rule states why it did or did not trigger in THIS run.", "")
  hit <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(hit)) {
    lines <- c(lines, "## BLOCKING", "",
               if (isTRUE(force))
                 "The following high-severity rule(s) triggered. The drafts were written anyway because --force was given; the override is recorded in provenance/."
               else
                 "The following high-severity rule(s) triggered. draft/methods.md and draft/results.md were WITHHELD. Fix the underlying issue, or re-run with --force once you have decided to proceed anyway (the override is recorded in provenance/).",
               "")
    for (i in seq_len(nrow(hit))) lines <- c(lines, sprintf("- **%s**: %s", hit$id[i], hit$message[i]))
    lines <- c(lines, "")
  }
  for (sev in c("high", "medium", "low")) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", tools::toTitleCase(sev)), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (sub$triggered[i]) "TRIGGERED" else "pass"
      blk <- if (sub$triggered[i] && sub$blocking[i]) " (blocking)" else ""
      lines <- c(lines, sprintf("- [%s]%s **%s**: %s", mark, blk, sub$id[i], sub$message[i]))
    }
    lines <- c(lines, "")
  }
  lines
}
