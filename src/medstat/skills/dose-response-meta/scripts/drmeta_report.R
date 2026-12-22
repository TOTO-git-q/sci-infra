# drmeta_report.R -- QC guardrail report (DR-01..DR-12) and Methods/Results
# draft assembly for dose-response-meta. ASCII only on purpose (CONVENTIONS
# sec 2). Requires report_engine.R / render_md.R already source()'d (declares
# fmt_p/fmt_ci/declare_template/fill).
#
# Every DR-xx rule below cites the P2-dose-response-meta.md section it comes
# from. Only DR-12 (unresolved non-convergence) withholds the draft by
# default -- the rest are always reported in qc/warnings.md, several of them
# forcing specific sentences into the draft rather than blocking it, per the
# report's own MUST list (a blocked draft should be rare and load-bearing,
# not the default response to an expected, common condition like k<10).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

#' report_engine.R's fmt_ci(lo, hi, digits) formats only the interval, not
#' the point estimate -- this module needs "estimate (lo-hi)" throughout, so
#' this small wrapper composes the two rather than every call site
#' re-deriving the same sprintf pattern (and risking the lo/hi <0 dash-vs-"to"
#' rule fmt_ci() already encodes).
fmt_est_ci <- function(est, lo, hi, digits = 2) sprintf("%.*f (%s)", digits, est, fmt_ci(lo, hi, digits = digits))

.DR_BLOCKING_IDS <- c("DR-12")

.dr_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .DR_BLOCKING_IDS,
             message = message, stringsAsFactors = FALSE)
}

#' Build the DR-01..DR-12 guardrail table. `ctx` is a named list assembled by
#' run_drmeta.R from the analysis it just ran; every field is optional and a
#' missing one means "not applicable / rule cannot trigger".
build_qc <- function(ctx) {
  rows <- list()

  # DR-01 (P2 sec 1.2/13.3#1): covariance="indep" requested. The "not
  # triggered" branch used to be a FIXED sentence ("covariance=\"gl\"
  # (default) or \"h\" was used") regardless of what actually ran -- on the
  # continuous branch (covariance="md"/"smd", indep is not even a legal
  # option there) that sentence is simply false: "gl"/"h" were never used
  # (caught in module testing: run2/ari's own QC report asserted this).
  # Now reads the run's own ctx$covariance/ctx$outcome_type instead of
  # hardcoding the binary-branch defaults.
  cs <- ctx$covariance_sensitivity
  trig01 <- identical(ctx$covariance, "indep")
  rows$DR01 <- .dr_row("DR-01", "high", trig01, if (trig01) {
    if (!is.null(cs) && isTRUE(cs$gl_skipped)) {
      "covariance=\"indep\" was requested. The parallel covariance=\"gl\" comparison fit was skipped because the extraction table does not supply cases/n/type -- exactly the columns the Greenland & Longnecker reconstruction needs and indep exists to run without (references/qc-guardrails.md's DR-01 carve-out). No decay percentage can be computed without them; this is a structural gap in the source data, not an omission."
    } else sprintf(
    # "a %.1f%% %s in magnitude" (direction_word slotted in as if it were a
    # noun modifier) read as broken English once the sign-convention fix made
    # direction_word an actual verb ("grew"/"decayed") -- "a 22.3% grew in
    # magnitude" (minor fix; verb-first phrasing reads correctly for both
    # directions: "grew by 22.3%"/"decayed by 22.3%").
    "covariance=\"indep\" was requested. A parallel covariance=\"gl\" fit was run for comparison: the per-unit trend coefficient moved from %s (gl) to %s (indep), which %s by %.1f%% in magnitude. Greenland & Longnecker's within-study correlation is real and dropping it is not a neutral default (PMID 1626547).",
    if (!is.null(cs)) sprintf("%.6f", cs$beta_gl) else "NA", if (!is.null(cs)) sprintf("%.6f", cs$beta_indep) else "NA",
    if (!is.null(cs)) cs$direction_word %||% "changed" else "changed", if (!is.null(cs)) abs(cs$decay_pct) else NA_real_)
  } else if (identical(ctx$outcome_type, "continuous")) {
    sprintf("Not applicable: this run's outcome_type is continuous (covariance=\"%s\", Crippa & Orsini 2016, PMID 27485429). covariance=\"indep\" and the Greenland & Longnecker within-study-correlation reconstruction this rule guards are binary-branch-only concepts and were never candidates for this run.",
            ctx$covariance %||% "md")
  } else sprintf(
    "Not triggered: covariance=\"%s\" was used, which is the combination that uses the within-study correlation structure Greenland & Longnecker (1992) derived.",
    ctx$covariance %||% "gl"))

  # DR-02 (P2 sec 3.3): highest-vs-lowest footnote must always accompany the table.
  hvl <- ctx$highest_vs_lowest
  trig02 <- !is.null(hvl)
  rows$DR02 <- .dr_row("DR-02", "low", trig02, if (trig02) sprintf(
    "highest-vs-lowest contrast produced (RR %.4f, k=%d studies); the mandatory dose-heterogeneity footnote (median/range of 'highest' dose and referent doses) is attached in tables/highest_vs_lowest.*.",
    hvl$pooled$estimate, hvl$pooled$k)
    else "Not triggered: no highest-vs-lowest table was requested/producible for this run.")

  # DR-03/DR-04 (P2 sec 4.1/4.2): reference dose handling -- enforced upstream
  # by drm_predict_curve()'s hard stop (MS_MISSING_REF_DOSE) if the merge
  # ever failed, so this row is a compliance confirmation, not a live check.
  rows$DR03 <- .dr_row("DR-03", "medium", TRUE, sprintf(
    "Reference dose (%.6g %s) was merged into the prediction grid before predict(xref=); dosresmeta matches xref by exact equality against newdata, never by interpolation.",
    ctx$ref_dose %||% NA_real_, ctx$dose_unit %||% ""))

  # DR-04 (P2 sec 4.2): the reference-dose sensitivity table's own presence --
  # previously enforced only upstream (MS_MISSING_REF_DOSE if --ref-dose is
  # missing at all) with no corresponding qc/ row, so a reviewer reading
  # qc/*_qc.md alone could not see that this table was actually produced for
  # this run (references/qc-guardrails.md's own DR-04 line said "n/a" here,
  # which is what let this row go missing without comment -- minor, fixed
  # alongside the DR-09/DR-11 restoration).
  trig04 <- !is.null(ctx$ref_dose_sensitivity_present) && isTRUE(ctx$ref_dose_sensitivity_present)
  rows$DR04 <- .dr_row("DR-04", "medium", trig04, if (trig04) sprintf(
    "Reference-dose sensitivity table produced across %s candidate reference dose(s), including the pre-specified --ref-dose (%.6g %s) -- see tables/*_ref_dose_sensitivity.*.",
    ctx$ref_dose_candidates_n %||% "3+", ctx$ref_dose %||% NA_real_, ctx$dose_unit %||% "")
    else "Not triggered: no non-linear curve was fitted this run (linear-only shape, or non-linear fit unavailable), so there is no curve to build a reference-dose sensitivity table from. --ref-dose itself was still validated upstream (MS_MISSING_REF_DOSE if absent).")

  # DR-05 (P2 sec 4.3): center=TRUE hardcoded; report studies whose referent
  # row is not their lowest dose (the precondition for this to matter).
  nl <- ctx$referent_not_lowest %||% character(0)
  trig05 <- length(nl) > 0
  rows$DR05 <- .dr_row("DR-05", "medium", trig05, if (trig05) sprintf(
    "%d stud(ies) use a referent dose that is NOT their lowest reported dose group: %s. center=TRUE (hardcoded) centers each study on its own referent row, not on its lowest dose -- verify these studies' extraction is correct.",
    length(nl), paste(nl, collapse = ", "))
    else "Not triggered: every study's referent dose group is also its lowest reported dose.")

  # DR-06 (P2 sec 4.4): nadir/peak always reported with its flat interval.
  ext <- ctx$extremum
  trig06 <- !is.null(ext)
  rows$DR06 <- .dr_row("DR-06", "low", trig06, if (trig06) sprintf(
    "Extremum reported at %.3f %s with a 1%%-flat interval of %.3f-%.3f %s (grid: %d points), per DR-06 -- never a bare point.",
    ext$dose, ctx$dose_unit %||% "", ext$flat_lo, ext$flat_hi, ctx$dose_unit %||% "", ctx$grid_points %||% 500L)
    else "Not triggered: no non-linear curve extremum was computed for this run (linear-only shape, or no curve produced).")

  # DR-07 (P2 sec 5.3): knot-count sensitivity of P-nonlinearity. The
  # stability verdict is only meaningful when >=2 converged/usable ("ok")
  # cells were actually compared -- the trigger guard used to be
  # `length(pn_vals) >= 2` but the ELSE branch (0 or 1 usable cells) fell
  # through to the "stable" message regardless, so a run with a single ok
  # cell (or none) reported "the non-linearity conclusion is stable across
  # nk=3/4/5" -- exactly the situation DR-07 exists to catch, since nothing
  # was actually compared (caught in module testing: run1 and edgeB both did
  # this). "not assessable" is now a third, distinct state from
  # "stable"/"unstable", and is treated as needing attention ([TRIGGERED])
  # like "unstable" -- both mean a reader cannot trust a single nk's P value
  # here, just for different reasons.
  # Prefer the caller's own precomputed verdict (run_drmeta.R computes this
  # once, off the same knot_sens_tbl, and passes it to both this QC row and
  # the draft context) so the two can never diverge; fall back to computing
  # it here from ctx$knot_sensitivity_table for any caller that only supplies
  # the raw table.
  if (!is.null(ctx$dr07_n_ok_cells)) {
    n_ok_cells <- ctx$dr07_n_ok_cells; unstable07 <- isTRUE(ctx$dr07_unstable)
    p_range_txt <- ctx$dr07_p_range_txt %||% ""
  } else {
    kst <- ctx$knot_sensitivity_table
    n_ok_cells <- 0L; unstable07 <- FALSE; p_range_txt <- ""
    if (!is.null(kst) && nrow(kst) > 0) {
      pn <- suppressWarnings(as.numeric(kst$p_nonlinear[kst$status == "ok"]))
      pn <- pn[is.finite(pn)]
      n_ok_cells <- length(pn)
      if (n_ok_cells >= 2) {
        unstable07 <- (min(pn) < 0.05) != (max(pn) < 0.05)
        p_range_txt <- sprintf(" P-nonlinearity ranged %.3g-%.3g across the knot counts tried.", min(pn), max(pn))
      }
    }
  }
  not_assessable07 <- n_ok_cells < 2
  trig07 <- unstable07 || not_assessable07
  rows$DR07 <- .dr_row("DR-07", "high", trig07,
    if (unstable07) paste0(
      "The non-linearity conclusion (P < 0.05 or not) is NOT stable across the knot-count sensitivity grid (nk=3/4/5).", p_range_txt,
      " Results MUST report this instability explicitly and must not cite a single nk's P as if it were the only answer.")
    else if (not_assessable07) sprintf(
      "NOT ASSESSABLE: only %d cell(s) among the nk=3/4/5 x proc grid converged and could be compared (a stability verdict needs at least 2). Do not report the non-linearity conclusion as \"stable\" -- there is nothing to compare it against; see tables/*_knot_sensitivity.* for which cells were BLOCKED or NOT-CONVERGED.",
      n_ok_cells)
    else paste0("Not triggered: the non-linearity conclusion is stable across nk=3/4/5.", p_range_txt))

  # DR-08 (P2 sec 6.1): I2 definition -- compliance confirmation (this module
  # never reads summary()$i2stat and never reports metafor's variance-based I2
  # as the headline number). Spec MUST #9 requires the metafor cross-check
  # VALUE (not just the fact that it was computed) to actually land in qc/ --
  # caught in module testing: metafor_i2_crosscheck() was computed and
  # discarded, leaving this row's own claim unverifiable.
  #
  # The row used to assert "Heterogeneity I2 is reported as (Q-df)/Q ..."
  # UNCONDITIONALLY, on every run, including a pure one-stage run where no I2
  # is reported anywhere in the output at all (caught in module testing:
  # run2/ari, a one-stage-primary continuous run, whose QC report claimed a
  # statistic it never printed). Now gated on ctx$proc_used_linear, the SAME
  # field p4/DR-08's Methods-draft counterpart uses, so qc/ and draft/ can
  # never disagree about whether Q/I2 exist for this run's own linear model.
  mfc <- ctx$metafor_crosscheck
  i2_reported_this_run <- identical(ctx$proc_used_linear, "2stage")
  rows$DR08 <- .dr_row("DR-08", "low", TRUE, if (!i2_reported_this_run) {
    "Not produced for this run: the primary linear dose-response model was fitted one-stage, so Cochran Q / I2 do not exist for it ($qstat is NULL for a one-stage dosresmeta fit; Q/I2 are defined only for the two-stage model). Heterogeneity across the exposure range is instead summarized with the variance partition coefficient (vpc()), never relabelled 'I2'."
  } else if (!is.null(mfc)) sprintf(
    "Heterogeneity I2 is reported as (Q-df)/Q from the two-stage model's own Cochran Q (never from a nonexistent $i2stat field). A metafor cross-check (REML variance-component I2, metafor %s) is logged here for transparency, not substituted as the headline number: metafor I2=%.4f%% (tau2=%.6f) vs the Q-based I2=%.4f%% used throughout this report, a difference of %.4f percentage points.",
    mfc$metafor_version, mfc$i2_metafor, mfc$tau2, ctx$q_i2 %||% NA_real_,
    mfc$i2_metafor - (ctx$q_i2 %||% NA_real_))
    else "Heterogeneity I2 is reported as (Q-df)/Q from the two-stage model's own Cochran Q (never from a nonexistent $i2stat field). No metafor cross-check is available for this run (fewer than 2 study-level trend estimates).")

  # DR-09 (P2 sec 6.3, MUST #11): two-stage goodness of fit (deviance test +
  # generalized R2, Discacciati et al. PMID 26679736). This row had been
  # quietly renumbered away (references/qc-guardrails.md's own table said
  # "n/a") after run_drmeta.R started computing gof_summary() and then
  # discarding everything except $tdata for the residuals figure -- no
  # deviance/df/P/R2 ever reached a table, qc row, results.json, or (when the
  # fit was formally REJECTED at P<0.05) a Limitations sentence, which is
  # exactly the adverse-result-withheld pattern DR-09 exists to catch
  # (caught in module testing). Restored here as a live check: triggers
  # (needs attention) when the deviance test rejects the model's fit.
  gof <- ctx$gof
  trig09 <- !is.null(gof) && is.finite(gof$p %||% NA_real_) && gof$p < 0.05
  rows$DR09 <- .dr_row("DR-09", "high", trig09, if (!is.null(gof) && is.finite(gof$p %||% NA_real_)) sprintf(
    "Two-stage spline goodness of fit (Discacciati et al., PMID 26679736): deviance D=%.4f, df=%s, %s; R2=%.4f, R2adj=%.4f. %s",
    gof$D %||% NA_real_, gof$df %||% NA_real_, format_p_compact(gof$p), gof$R2 %||% NA_real_, gof$R2adj %||% NA_real_,
    if (trig09) "The deviance test REJECTS the model's fit at P<0.05 -- this is reported in the draft's Limitations section, not withheld; consider more knots or a one-stage model."
    else "The deviance test does not reject the model's fit (P>=0.05).")
    else if (identical(ctx$proc_used_nonlinear, "1stage")) "Not applicable: the primary non-linear model was fitted one-stage; the two-stage deviance/R2 diagnostic is not defined for it (the variance partition coefficient is used instead -- see DR-08's neighbouring VPC sentence in the draft)."
    else "Not triggered: no two-stage non-linear (spline) model was fitted for this run.")

  # DR-10 (P2 sec 6.4): Egger's two model= variants, and the k<10 threshold.
  pb <- ctx$publication_bias
  if (!is.null(pb) && isTRUE(pb$assessed)) {
    disagree <- (pb$egger_lm$p < 0.05) != (pb$egger_rma$p < 0.05)
    rows$DR10 <- .dr_row("DR-10", "high", disagree, if (disagree) sprintf(
      "Egger's test disagrees across model= variants: model=\"lm\" P=%s vs model=\"rma\" P=%s -- these cross the 0.05 threshold in opposite directions. Report BOTH, do not cite only one.",
      format_p_compact(pb$egger_lm$p), format_p_compact(pb$egger_rma$p))
      else sprintf("Not triggered: Egger's test agrees across model= variants (lm P=%s, rma P=%s).",
                   format_p_compact(pb$egger_lm$p), format_p_compact(pb$egger_rma$p)))
  } else if (identical(ctx$outcome_type, "continuous")) {
    # Continuous branch: study-level linear-trend slopes (the object every
    # funnel/Egger/Begg tool in this module operates on) are simply never
    # derived for a mean-difference analysis -- reporting "k=0, below the
    # k>=10 threshold" here would fabricate a study count that does not
    # describe why the test was skipped (caught in module testing: a 5-study
    # continuous run printed "k=0" as if the analysis had zero studies).
    rows$DR10 <- .dr_row("DR-10", "low", TRUE,
      "Publication-bias testing (Egger/Begg/trim-and-fill on study-level linear-trend slopes) is not defined for the continuous (mean-difference) branch of this module -- those slopes are a two-stage binary-branch by-product and are not derived for covariance=\"md\"/\"smd\" data. Not assessed for this run; this is a structural exclusion, not a k<10 shortfall.")
  } else {
    rows$DR10 <- .dr_row("DR-10", "low", TRUE, sprintf(
      "Publication-bias testing was skipped (k=%d study-level trend estimates, below the k>=10 threshold). Fixed sentence used, per DR-10, rather than an underpowered test result.",
      if (!is.null(pb)) pb$k else 0L))
  }

  # DR-11 (P2 sec 7.3): dose-assignment sensitivity table's own presence --
  # like DR-04, this used to be "enforced in the engine" with no qc/ row to
  # confirm it for a given run (references/qc-guardrails.md's own table said
  # "n/a"); restored here as a compliance/absence record.
  trig11 <- !is.null(ctx$dose_assignment_sens_present) && isTRUE(ctx$dose_assignment_sens_present)
  rows$DR11 <- .dr_row("DR-11", "low", trig11, if (trig11) sprintf(
    "Dose-assignment sensitivity table produced (%s open-ended dose_label row(s) affected; multipliers 1.1/1.2/1.5 applied to the highest open category) -- see tables/*_dose_assignment_sensitivity.*.",
    ctx$dose_assignment_sens_n_open %||% "some")
    else "Not triggered: no dose_label column was supplied, or no row parsed as an open-ended (\"<x\"/\">x\") category -- no dose-assignment sensitivity table applies to this run.")

  # DR-12 (P2 sec 8.1): unresolved non-convergence.
  conv <- ctx$convergence
  trig12 <- !is.null(conv) && isTRUE(conv$exhausted) && !isTRUE(conv$allow_nonconvergence)
  rows$DR12 <- .dr_row("DR-12", "high", trig12, if (trig12) sprintf(
    "The primary model did not converge even after backing off to nk=%d knots (the module's floor). Per DR-12, the draft is withheld for this model unless re-run with --allow-nonconvergence (recorded in provenance/). Raising --maxiter is NOT offered as a CLI option because it does not fix this and the point estimate drifts under more iterations (P2 sec 8.1's own measurement).",
    conv$nk_used %||% NA_integer_)
    else if (!is.null(conv) && isTRUE(conv$downgraded)) sprintf(
    "The model converged only after an automatic knot backoff (requested nk=%d, used nk=%d); this is recorded in provenance/, not silent.",
    conv$nk_requested %||% NA_integer_, conv$nk_used %||% NA_integer_)
    else "Not triggered: the primary model converged at the requested knot count.")

  do.call(rbind, rows)
}

#' qc/extraction_checks.md (P2 sec 12, MUST #15/#17): the dose_label->dose
#' mapping table plus the GL pseudo-count reconstruction check, side by side
#' so a reviewer spot-checking one extraction row can see both in one file.
render_extraction_checks_md <- function(mapping_tbl, gl_check_tbl, path) {
  lines <- c("# Extraction checks", "",
             "Two checks on the extraction table itself, not on the fitted model (P2 sec 12).", "")
  lines <- c(lines, "## dose_label -> assigned dose mapping", "")
  if (is.null(mapping_tbl) || nrow(mapping_tbl) == 0) {
    lines <- c(lines, "Not applicable: no `dose_label` column was supplied (or every value was missing).", "")
  } else {
    lines <- c(lines, render_md_table(mapping_tbl,
      footnote = "parsed_kind: point/closed/open_low/open_high/unknown, per parse_dose_label(). assigned_dose is what the engine actually fit -- spot-check this against the source paper's own reported category."), "")
  }
  lines <- c(lines, "## Greenland & Longnecker pseudo-count reconstruction check", "")
  if (is.null(gl_check_tbl) || nrow(gl_check_tbl) == 0) {
    lines <- c(lines, "Not applicable: this check only runs on the binary branch under covariance=\"gl\"/\"h\" (covariance=\"indep\"/\"md\"/\"smd\" have no pseudo-count reconstruction step to check), or no study had exactly one referent row with >=2 dose groups.", "")
  } else {
    flagged <- gl_check_tbl[isTRUE(gl_check_tbl$flag) | gl_check_tbl$flag, ]
    lines <- c(lines, render_md_table(gl_check_tbl,
      footnote = "any_negative/any_over_total: the study's reconstructed case pseudo-counts fell outside [0, reported group N] -- the field's own most effective extraction-error check (a swapped CI bound, a natural-vs-common-log mismatch, or a mis-typed group N are the usual causes). flag = any_negative | any_over_total."), "")
    if (nrow(flagged) > 0) {
      lines <- c(lines, sprintf("**%d stud(ies) FLAGGED** (reconstructed pseudo-count outside a valid range): %s -- re-check these studies' extraction against the source paper before trusting this run's pooled estimate.",
                                nrow(flagged), paste(flagged$study_id, collapse = ", ")), "")
    } else {
      lines <- c(lines, "No study's reconstructed pseudo-counts fell outside a valid range.", "")
    }
  }
  writeLines(lines, path)
  invisible(lines)
}

#' qc/convergence.md (P2 sec 8.1, MUST #17): per-model iteration count,
#' captured warnings, and the random-effects correlation-matrix landmine
#' check (flag |corr| > 0.95) -- previously only a one-line DR-12 pass/fail
#' reached the user; niter/warnings/correlation were computed (or
#' computable) and never written anywhere.
render_convergence_md <- function(entries, path) {
  lines <- c("# Convergence detail", "",
             "One block per fitted model: iterations, warnings captured during fitting (never left to print to",
             "console and vanish), and the random-effects correlation matrix's largest off-diagonal |r|",
             "(flagged if > 0.95, P2 sec 8.1's landmine G).", "")
  for (e in entries) {
    lines <- c(lines, sprintf("## %s", e$label), "",
      sprintf("- ok: %s", isTRUE(e$ok)),
      sprintf("- converged: %s", if (is.na(e$converged %||% NA)) "NA" else e$converged),
      sprintf("- niter: %s", e$niter %||% "NA"),
      sprintf("- max |random-effects correlation| (off-diagonal): %s%s",
              if (!is.null(e$max_abs_corr) && is.finite(e$max_abs_corr)) sprintf("%.4f", e$max_abs_corr) else "NA (q<2 random effects, or not applicable)",
              if (isTRUE(e$corr_flag)) " -- FLAGGED: |corr| > 0.95" else ""),
      if (length(e$warnings)) c("- warnings:", paste0("  - ", e$warnings)) else "- warnings: (none captured)",
      "")
  }
  writeLines(lines, path)
  invisible(lines)
}

#' Workaround for _shared/scripts/forest.R's save_forest() not exposing a
#' bg= parameter (skills/_shared is read-only here): ggsave()'s own default
#' background for a forestploter gtable (no themed ggplot panel fill to fall
#' back on, unlike a plain ggplot object) is transparent -- verified
#' directly: the study-trends-forest PNG's corner alpha is 0. Same
#' width/height-from-object behaviour as save_forest(), with bg="white"
#' forced, which is what journals expect from a submitted figure.
save_forest_white_bg <- function(x, path, width = NULL, height = NULL, dpi = 300) {
  if(exists("ms_content_p1_active",mode="function") && ms_content_p1_active())
    return(save_forest(x,path,width=width,height=height,dpi=dpi,bg="white"))
  width <- width %||% x$width_in
  height <- height %||% x$height_in
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, plot = x$plot, width = width, height = height, dpi = dpi, limitsize = FALSE, bg = "white")
  invisible(path)
}

render_qc_md <- function(qc, path = NULL) {
  sev_order <- c("high", "medium", "low")
  qc <- qc[order(match(qc$severity, sev_order), qc$id), ]
  lines <- c("# QC guardrail report (DR-01..DR-12)", "",
             "Rules are grouped by severity. `[TRIGGERED]` rows need attention before the draft is trusted as-is;",
             "only DR-12 (unresolved non-convergence) withholds the draft automatically -- see the module's SKILL.md.", "")
  for (sev in sev_order) {
    sub <- qc[qc$severity == sev, ]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", toupper(sev)), "")
    for (i in seq_len(nrow(sub))) {
      tag <- if (sub$triggered[i]) "[TRIGGERED]" else "[ok]"
      blk <- if (sub$blocking[i]) " (BLOCKS DRAFT)" else ""
      lines <- c(lines, sprintf("- **%s** %s%s -- %s", sub$id[i], tag, blk, sub$message[i]))
    }
    lines <- c(lines, "")
  }
  if (!is.null(path)) writeLines(lines, path)
  invisible(lines)
}

# ------------------------------------------------------------- templates ----
# The handful of verbatim, load-bearing sentences the report's own MUST list
# names explicitly. Registered with declare_template() (report_engine.R,
# prefix "drm.") so they are inspectable via list_templates("drm.") and their
# slot contract is checked once at load time rather than at every fill().

.drm_register_templates <- function() {
  if (!exists("declare_template", mode = "function")) {
    stop("MS_MISSING_DEPENDENCY: report_engine.R must be source()'d before drmeta_report.R.", call. = FALSE)
  }
  declare_template("drm.highest_vs_lowest_footnote",
    "The highest exposure category corresponded to {{lo}}-{{hi}} {{unit}} across studies (median {{med}}); this pooled estimate therefore contrasts different absolute doses in different studies and is presented for comparability with earlier reviews rather than as the primary dose-response result.",
    list(lo = "text", hi = "text", unit = "text", med = "text"), overwrite = TRUE)

  declare_template("drm.nadir_flat",
    "The lowest predicted risk was observed at {{nadir}} {{unit}} (RR {{rr}}, 95% CI {{lo}}-{{hi}}); predicted risk was within 1% of this minimum across {{flat_lo}}-{{flat_hi}} {{unit}}.",
    list(nadir = "text", unit = "text", rr = "text", lo = "text", hi = "text", flat_lo = "text", flat_hi = "text"),
    overwrite = TRUE)

  declare_template("drm.i2_definition",
    "Between-study heterogeneity was quantified with I-squared computed as (Q - df)/Q.",
    list(), overwrite = TRUE)

  declare_template("drm.vpc_sentence",
    "Between-study heterogeneity varied across the exposure range (variance partition coefficient {{vpc_min}}-{{vpc_max}}, median {{vpc_med}}).",
    list(vpc_min = "text", vpc_max = "text", vpc_med = "text"), overwrite = TRUE)

  declare_template("drm.funnel_caption",
    "Funnel plot of the study-specific linear dose-response slopes (log RR per {{unit}}) obtained from the first stage of the two-stage analysis; the pooled non-linear curve cannot be represented in a funnel plot.",
    list(unit = "text"), overwrite = TRUE)

  declare_template("drm.pub_bias_skipped",
    "Publication bias was not formally assessed because fewer than 10 studies contributed to the linear trend.",
    list(), overwrite = TRUE)

  declare_template("drm.gl_method_name",
    "the method of Greenland and Longnecker",
    list(), overwrite = TRUE)

  invisible(TRUE)
}

# ------------------------------------------------------------- figure fix-ups
# Two workarounds for _shared/scripts/forest.R and metafor's base-graphics
# funnel plot that this module cannot change at the source (skills/_shared is
# read-only here) -- see each function's own comment for the underlying bug.

#' Keep the long DR-10 explanation in the external draft caption. The plotted
#' figure needs only a compact, reader-facing key for metafor::funnel()'s
#' dotted pooled-effect line and dotted pseudo-confidence boundaries.
draw_funnel_with_key <- function(rma_fit, xlab) {
  op <- graphics::par(mar = c(5.1, 4.1, 4, 2) + 0.1)
  on.exit(graphics::par(op), add = TRUE)
  metafor::funnel(rma_fit, xlab = xlab)
  graphics::legend("topright", title = "Reference lines", bty = "n", cex = 0.65,
                   lty = c("dotted", "dotted"), col = "grey30",
                   legend = c("Pooled linear effect", "Pseudo-95% confidence limits"))
  invisible(NULL)
}

#' The study-trends forest (figure 2) is built with preset="subgroup" as a
#' documented workaround for a forestploter rendering bug (SKILL.md's "Known
#' deviation" section) -- but that preset's own chrome is hardcoded inside
#' _shared/scripts/forest.R's .forest_subgroup(): a "Subgroup" column header
#' and an always-present "P for interaction" column, neither of which means
#' anything for a flat list of study-specific trends with no subgroup
#' structure. Since forest.R cannot be edited from this module, patch the
#' rendered forestploter gtable's own header-row text grobs after the fact:
#' locate the header cell by its CURRENT label text (robust to any future
#' column reordering inside .forest_subgroup(), unlike indexing by position)
#' and swap/blank it. Called only on preset="subgroup" figures built by this
#' module for the study-trends purpose -- never on a real subgroup forest,
#' which legitimately wants both labels.
patch_study_trends_forest_labels <- function(fplot, study_col_label = "Study") {
  g <- fplot$plot
  if (!is.null(g$layout) && !is.null(g$grobs)) {
    idx <- which(g$layout$name == "colhead-fg")
    for (i in idx) {
      gr <- g$grobs[[i]]
      lbl <- tryCatch(as.character(gr$label), error = function(e) NA_character_)
      if (identical(lbl, "Subgroup")) g$grobs[[i]]$label <- study_col_label
      if (identical(lbl, "P for interaction")) g$grobs[[i]]$label <- ""
    }
    fplot$plot <- g
  }
  fplot
}

# --------------------------------------------------------- draft assembly --

#' Assemble draft/methods.md text. `ctx` mirrors build_qc()'s input plus a
#' few extra fields (see run_drmeta.R for the exact assembly). Uses
#' fmt_p()/fmt_ci()/software_statement() from report_engine.R for number
#' formatting so this module's numeric style matches the rest of the suite.
build_methods_draft <- function(ctx) {
  unit <- ctx$dose_unit %||% "unit"
  per_unit <- ctx$per_unit %||% 1
  eff <- if (identical(ctx$outcome_type, "continuous")) "mean difference" else "relative risk"
  exposure <- ctx$exposure_label %||% "the exposure"
  outcome <- ctx$outcome_label %||% "the outcome"

  # p1 branches three ways: continuous (covariance="md"/"smd", Crippa & Orsini
  # 2016 -- NOT Greenland-Longnecker, and no log-relative-risks/event counts
  # exist on this branch's own input), binary + indep (the GL reconstruction
  # was explicitly declined, not silently applied), and binary + gl/h (the
  # original GL wording). Caught in module testing: the continuous branch was
  # citing PMID 1626547 (Greenland & Longnecker) and describing "log mean
  # differences ... event counts ... confidence intervals" for a model that
  # actually runs on y/sd/n with no event counts at all; and the indep branch
  # was describing a GL reconstruction that was never fitted.
  p1 <- if (identical(ctx$outcome_type, "continuous")) {
    sprintf(
      "Dose-response meta-analysis was performed using the method of Crippa and Orsini (PMID 27485429), which reconstructs the within-study covariance among the group-specific %s%s from each study's reported group sizes and standard deviations, rather than treating exposure-category contrasts sharing a common referent arm as independent observations.",
      if (identical(ctx$covariance, "smd")) "standardized mean differences" else "mean differences",
      if (identical(ctx$covariance, "smd")) " (Hedges' g)" else "")
  } else if (identical(ctx$covariance, "indep")) {
    dr01_limit <- if (!is.null(ctx$covariance_sensitivity) && !isTRUE(ctx$covariance_sensitivity$gl_skipped)) sprintf(
      # Same verb-first reordering as build_qc()'s matching DR-01 sentence
      # (minor fix): "a 22.3% grew in magnitude" -> "grew by 22.3% in magnitude".
      " As a sensitivity check, a parallel fit using %s (PMID 1626547) was also estimated: the per-unit trend coefficient moved from %.6f (Greenland-Longnecker) to %.6f (independence), which %s by %.1f%% in magnitude -- dropping the within-study correlation is not a neutral choice and is reported here as a limitation, not a preferred alternative.",
      fill("drm.gl_method_name"), ctx$covariance_sensitivity$beta_gl, ctx$covariance_sensitivity$beta_indep,
      ctx$covariance_sensitivity$direction_word %||% "changed", abs(ctx$covariance_sensitivity$decay_pct)) else if (!is.null(ctx$covariance_sensitivity)) paste0(
      " A parallel comparison fit using ", fill("drm.gl_method_name"),
      " (PMID 1626547) could not be run because the extraction table does not supply the case/group-size counts that reconstruction requires -- exactly the situation independence is used for.") else ""
    paste0(sprintf(
      "Dose-response meta-analysis was performed treating each study's exposure-category contrasts against its own referent as statistically independent observations (covariance=\"indep\"); the within-study covariance among the log %ss was NOT reconstructed by %s (PMID 1626547).",
      eff, fill("drm.gl_method_name")), dr01_limit)
  } else {
    sprintf(
      "Dose-response meta-analysis was performed using %s (PMID 1626547), which reconstructs the within-study covariance among the log %s%s from each study's reported group sizes, event counts, and confidence intervals, rather than treating exposure-category contrasts sharing a common referent as independent observations.",
      fill("drm.gl_method_name"), eff, if (identical(ctx$covariance, "h")) "s (Hamling approximation, PMID 17676579)" else "s")
  }

  # p2: when shape="both" (the default), Results opens with BOTH the linear
  # trend and the non-linearity test, so Methods must describe both models --
  # each naming its OWN proc, since --proc auto can resolve the linear and
  # non-linear fits to different procedures (proc_used_linear vs
  # proc_used_nonlinear are separate provenance fields; caught in module
  # testing: shape="both" Methods described only the spline, leaving Results'
  # opening linear-trend sentence methodologically undescribed).
  p2_linear <- sprintf(
    "A linear dose-response model (per %s %s) was fitted with a %s random-effects approach (%s), %s.",
    per_unit, unit, if (identical(ctx$proc_used_linear, "1stage")) "one-stage (Crippa et al., PMID 29742975)" else "two-stage",
    ctx$method %||% "REML",
    if (identical(ctx$proc_used_linear, "1stage")) "estimating the pooled trend directly from all dose-group contrasts in a single mixed model" else "first estimating each study's own trend then pooling trend estimates across studies")
  # --knot-values (user-supplied, not a percentile of anything) used to be
  # spliced into the SAME "percentiles {{x}} of the pooled, unweighted
  # distribution ..." clause that describes the DEFAULT Harrell-percentile
  # placement, producing the ungrammatical (and methodologically confused)
  # "percentiles custom (user-supplied knot values) of the pooled, unweighted
  # distribution of reported dose groups" (caught in module testing, edgeH).
  # User-supplied knots get their own, separately worded clause instead.
  knot_placement_clause <- if (identical(ctx$knot_percentiles, "custom (user-supplied knot values)")) {
    sprintf("%d user-supplied knots (values %s %s)", ctx$n_knots %||% NA_integer_, ctx$knot_values %||% "NA", unit)
  } else {
    sprintf("%d knots (percentiles %s of the pooled, unweighted distribution of reported dose groups; knot values %s %s)",
            ctx$n_knots %||% NA_integer_, ctx$knot_percentiles %||% "NA", ctx$knot_values %||% "NA", unit)
  }
  p2_nonlinear <- sprintf(
    "A restricted cubic spline model with %s was fitted using a %s random-effects approach (%s). Non-linearity was tested with a joint Wald test on the spline's non-linear term(s).",
    knot_placement_clause,
    if (identical(ctx$proc_used_nonlinear, "1stage")) "one-stage (Crippa et al., PMID 29742975)" else "two-stage",
    ctx$method %||% "REML")
  p2 <- if (identical(ctx$shape, "linear")) p2_linear
        else if (identical(ctx$shape, "nonlinear")) p2_nonlinear
        else paste(p2_linear, p2_nonlinear)

  p3 <- sprintf("The reference dose was set at %.6g %s (%s); models were centered on each study's own referent dose group (center=TRUE, the package default) and fitted without an intercept, as is required for a set of contrasts against a study-specific referent.",
                ctx$ref_dose %||% NA_real_, unit, ctx$ref_dose_rationale %||% "pre-specified")

  # p4 (linear-trend heterogeneity) and p5 (spline goodness-of-fit /
  # heterogeneity substitute) are now each gated on the SPECIFIC model they
  # describe -- proc_used_linear for p4, proc_used_nonlinear for p5 -- rather
  # than p5 alone deciding, from proc_used_nonlinear only, whether to claim
  # "Cochran Q and I-squared are not produced" for the whole draft. Under
  # --proc auto (this module's own headline path, the Crippa 2019 scenario)
  # the linear trend and the spline can resolve to DIFFERENT procs: e.g. a
  # 25-study linear trend fits two-stage (Q/I2 exist) while the spline needs
  # one-stage because some studies have too few dose groups for its knots
  # (Q/I2 do not exist for it) -- the old single p5 sentence asserted
  # "Cochran Q and I-squared are not produced" while Results, four paragraphs
  # later, printed exactly those numbers for the linear trend: a direct
  # Methods-vs-Results contradiction (caught in module testing: edgeB,
  # reproduced on run2/run4's pure one-stage runs too, where the OLD p4
  # unconditionally printed the I2-definition sentence regardless of
  # proc_used_linear). p4 is now itself conditional; p5 states BOTH models'
  # situation explicitly when they differ, per the fix this module's own
  # acceptance review asked for.
  i2_for_linear <- identical(ctx$proc_used_linear, "2stage")
  p4 <- if (i2_for_linear) {
    fill("drm.i2_definition")
  } else {
    "Because the linear dose-response trend was fitted with a one-stage approach, between-study Cochran Q and I-squared are not produced for it (they are defined only for the two-stage model)."
  }

  has_nonlinear <- ctx$shape %in% c("nonlinear", "both") && !is.na(ctx$proc_used_nonlinear %||% NA)
  gof <- ctx$gof
  p5 <- if (!has_nonlinear) {
    ""
  } else if (identical(ctx$proc_used_nonlinear, "1stage")) {
    if (i2_for_linear) {
      "The linear trend was fitted two-stage and its heterogeneity is captured by the Cochran Q / I-squared above; the restricted cubic spline model was fitted one-stage, so between-study Cochran Q and I-squared are not defined for it -- heterogeneity across the exposure range is instead summarized with the variance partition coefficient."
    } else {
      "Because the primary (spline) model was fitted with a one-stage approach, between-study Cochran Q and I-squared are not produced for it either (they are defined only for the two-stage model); heterogeneity across the exposure range is instead summarized with the variance partition coefficient."
    }
  } else if (!is.null(gof) && is.finite(gof$p %||% NA_real_)) {
    # The deviance/R2/P triplet used to be asserted ("was assessed with...")
    # and never actually printed anywhere, including when the test rejected
    # the model's own fit -- caught in module testing (P2 sec 6.3, MUST #11;
    # blocker fix, see DR-09 above and build_limitations_draft() below).
    sprintf("The two-stage spline model's goodness of fit was assessed with a deviance test (D=%.2f, df=%s, %s) and a generalized R-squared (R2=%.4f, R2adj=%.4f; Discacciati et al., PMID 26679736).",
            gof$D, gof$df %||% NA_integer_, fmt_p(gof$p, style = "full"), gof$R2, gof$R2adj)
  } else {
    "The two-stage spline model's goodness of fit was assessed with a deviance test and a generalized R-squared (Discacciati et al., PMID 26679736)."
  }

  p6 <- if (!is.null(ctx$publication_bias) && isTRUE(ctx$publication_bias$assessed)) {
    # "from the first stage of the two-stage analysis" is only accurate when
    # THIS run's primary linear model actually was two-stage; publication_bias()
    # always fits its OWN dedicated two-stage linear model to get study-level
    # slopes (a funnel/Egger/Begg input, independent of --proc), so under
    # --proc 1stage the phrase reads as if a two-stage model existed in this
    # run at all, when the primary model never was one (caught in module
    # testing: run4, --proc 1stage).
    # prov_clause used to be spliced into "...on the study-specific linear
    # dose-response slopes {{prov_clause}}..." with prov_clause ITSELF
    # starting "from study-specific linear dose-response slopes ..." for the
    # non-2stage branch -- producing a doubled, ungrammatical "...on the
    # study-specific linear dose-response slopes from study-specific linear
    # dose-response slopes estimated separately..." (caught in module
    # testing: run4, --proc 1stage). Each branch now supplies a clause that
    # reads correctly standing alone after "...on the study-specific linear
    # dose-response slopes", with no repeated noun phrase.
    prov_clause <- if (identical(ctx$proc_used_linear, "2stage")) {
      "obtained from the first stage of the two-stage analysis"
    } else {
      "obtained from a dedicated two-stage linear fit run only to estimate per-study slopes for this purpose, independent of this run's primary one-stage model"
    }
    sprintf("Publication bias was assessed on the study-specific linear dose-response slopes, %s (the pooled non-linear curve has no funnel-plot representation), using Egger's regression test under both a weighted-least-squares (model=\"lm\") and a mixed-effects meta-regression (model=\"rma\") specification, Begg's rank correlation test, and trim-and-fill.",
            prov_clause)
  } else {
    fill("drm.pub_bias_skipped")
  }

  # p7's clauses used to be unconditional prose ("Sensitivity analyses
  # comprised: ...") naming a dose-assignment sensitivity table and a
  # leave-one-out table regardless of whether either artefact was actually
  # produced -- dose-assignment sensitivity needs a `dose_label` column with
  # at least one open-ended row, and LOO needs >=3 studies; run2/run3 have
  # neither `dose_label` column and no tables/*_dose_assignment_sensitivity.*
  # file, yet the sentence claimed it verbatim (caught in module testing).
  # Each clause is now gated on its OWN artefact's presence.
  sens_items <- "knot-count sensitivity (nk=3/4/5, both feasible proc settings)"
  if (isTRUE(ctx$has_ref_dose_sens)) {
    sens_items <- c(sens_items, sprintf("reference-dose sensitivity (%s)", ctx$ref_dose_candidates_txt %||% "candidate referent doses re-fit and compared"))
  }
  if (isTRUE(ctx$has_dose_assignment_sens)) {
    sens_items <- c(sens_items, "dose-assignment sensitivity for open-ended exposure categories (multipliers 1.1/1.2/1.5 applied to the lower bound of the highest open category)")
  }
  if (isTRUE(ctx$has_loo)) {
    sens_items <- c(sens_items, "leave-one-study-out re-estimation of the linear trend")
  }
  p7 <- if (length(sens_items) > 1) {
    paste0("Sensitivity analyses comprised: ", paste(sens_items, collapse = "; "), ".")
  } else {
    paste0("Sensitivity analysis comprised: ", sens_items, ".")
  }

  # p8: "R" is not one of its own packages -- ms.methods.software already
  # names the R version separately ("Analyses were performed in R {{r_version}}
  # using {{pkg_phrase}}"), so listing "R" inside pkg_phrase() produced the
  # self-referential "using the R, dosresmeta, mixmeta, and metafor packages".
  # metafor is also never touched on the continuous branch (publication bias/
  # highest-vs-lowest/metafor_i2_crosscheck are all binary-only) -- both
  # caught in module testing (minors).
  pkgs <- c("dosresmeta", "mixmeta")
  if (!identical(ctx$outcome_type, "continuous")) pkgs <- c(pkgs, "metafor")
  p8 <- software_statement(pkgs, alpha = ctx$alpha %||% 0.05)

  # NOTE: c("## Methods", "", parts) used to feed an explicit "" element into
  # a "\n\n"-collapsed paste(), which inserts TWO blank lines around that
  # empty element (one on each side) rather than the one intended -- drafts
  # therefore had 2-4 blank lines between the heading and the first paragraph
  # (caught in module testing, a listed minor). collapse="\n\n" already puts
  # one blank line between every pair of elements, so the heading needs no
  # separate "" element at all.
  p0 <- sprintf("This analysis examined %s in relation to %s.", exposure, outcome)
  parts <- Filter(function(x) nzchar(trimws(x)), c(p0, p1, p2, p3, p4, p5, p6, p7, p8))
  paste(c("## Methods", parts), collapse = "\n\n")
}

#' draft/*_draft.md's Limitations section (P2 sec 6.3's mandatory Limitation
#' sentence, MUST #11): forced into the draft when the two-stage spline's
#' deviance test formally rejects the model's fit (P<0.05) -- this is the
#' adverse result the module's own goodness-of-fit test exists to surface,
#' and it was previously computed and discarded (see DR-09/build_qc()).
#' Always emits a "## Limitations" section (even when nothing triggers) --
#' no draft previously had one at all, and a conventional manuscript's
#' Limitations section is not optional whether or not this run happens to
#' trip a specific guardrail.
build_limitations_draft <- function(ctx) {
  items <- character(0)
  gof <- ctx$gof
  if (!is.null(gof) && is.finite(gof$p %||% NA_real_) && gof$p < 0.05) {
    items <- c(items, sprintf(
      "The restricted cubic spline model's goodness of fit was formally REJECTED by the deviance test (D=%.2f, df=%s, %s; R2=%.4f) -- the fitted spline may not adequately describe the dose-response relationship. Consider re-fitting with more knots or switching to a one-stage model (Discacciati et al., PMID 26679736).",
      gof$D, gof$df %||% NA_integer_, fmt_p(gof$p, style = "full"), gof$R2))
  }
  if (isTRUE(ctx$dr07_triggered) && isTRUE(ctx$dr07_unstable)) {
    items <- c(items, "The non-linearity conclusion (P<0.05 or not) was not stable across the knot-count sensitivity grid (nk=3/4/5); see tables/knot_sensitivity.* before treating a single P value as definitive.")
  }
  if (isTRUE(ctx$dr07_triggered) && !isTRUE(ctx$dr07_unstable)) {
    items <- c(items, "Fewer than two knot-count sensitivity cells converged, so the stability of the non-linearity conclusion could not be assessed (see tables/knot_sensitivity.* for which cells were BLOCKED or NOT-CONVERGED).")
  }
  if (length(items) == 0) {
    items <- "No additional limitations were flagged by this run's own QC checks (qc/*_qc.md) beyond the general limitations of aggregate-data dose-response meta-analysis (ecological/aggregate exposure assignment, reliance on each source paper's own confounder adjustment)."
  }
  paste(c("## Limitations", "", paste0("- ", items)), collapse = "\n")
}

#' Assemble draft/results.md. Numbers are pulled from ctx (already computed
#' by run_drmeta.R) via fmt_p()/fmt_ci() -- this function never re-derives a
#' statistic, only formats one that was already computed and validated.
build_results_draft <- function(ctx) {
  unit <- ctx$dose_unit %||% "unit"
  per_unit <- ctx$per_unit %||% 1
  eff_word <- if (identical(ctx$outcome_type, "continuous")) "mean difference" else "RR"
  exposure <- ctx$exposure_label %||% "the exposure"
  outcome <- ctx$outcome_label %||% "the outcome"

  lin <- ctx$linear_trend
  # The Cochran Q / I2 parenthetical is only meaningful for a two-stage fit
  # (P2 sec 2.4, DR-08/DR-09) -- printing "Q=NA, I-squared=NA%" for a
  # one-stage linear trend is honest but reads as a formatting bug, so it is
  # omitted entirely rather than shown with NA placeholders.
  het_clause <- if (!is.null(lin) && !is.null(lin$Q) && is.finite(lin$Q)) sprintf(
    " (Cochran Q=%.2f, df=%s, %s; I-squared=%.1f%%)", lin$Q, lin$df %||% "NA",
    fmt_p(lin$Q_p %||% NA_real_, style = "full"), lin$i2 %||% NA_real_) else ""
  p_lin_raw <- if (!is.null(lin)) sprintf(
    "For %s in relation to %s, %s %s per %s %s (%s), based on %d studies%s.",
    exposure, outcome, eff_word, fmt_est_ci(lin$estimate, lin$ci_low, lin$ci_high, digits = 3), per_unit, unit,
    fmt_p(lin$p_value, style = "full"), lin$k %||% NA_integer_, het_clause) else "Linear trend not estimated for this run."
  # The Results section's opening sentence starts a paragraph -- capitalize
  # its first letter even when the effect word itself ("mean difference") is
  # lower-case by convention elsewhere in the draft.
  p_lin <- paste0(toupper(substr(p_lin_raw, 1, 1)), substr(p_lin_raw, 2, nchar(p_lin_raw)))

  nl <- ctx$nonlinear
  p_nl <- if (!is.null(nl)) sprintf(
    "P for non-linearity was %s (joint Wald chi-square=%.2f, df=%d) for %s in relation to %s.",
    fmt_p(nl$p, style = "full"), nl$chi2, nl$df, exposure, outcome) else "Non-linear model not estimated for this run."

  # drm.nadir_flat is the report's verbatim DR-06 template, worded for the
  # binary/RR "lowest predicted risk" case (P2 sec 4.4). A continuous outcome
  # extremum is a highest predicted response on a mean-difference scale, not
  # a risk, so it gets an analogous but separately-worded sentence rather
  # than forcing "RR"/"risk" onto a mean difference.
  # references/extraction-table-schema.md: "Standard outputs for this branch
  # are the maximum predicted effect and the dose achieving 80% of it
  # (ED80), in place of a 'nadir'" -- ED80 was computed (run_drmeta.R) but
  # never written to any artefact; it is now carried on ctx$extremum$ed80
  # and reported alongside the maximum here.
  p_ext <- if (is.null(ctx$extremum)) "" else if (identical(ctx$outcome_type, "continuous")) paste0(sprintf(
    "The %s predicted response (largest %s) was observed at %.3g %s (mean difference %.4f, 95%% CI %.4f-%.4f); predicted response was within 1%% of this extremum across %.3g-%.3g %s.",
    if (identical(ctx$extremum$direction, "decrease")) "lowest" else "highest",   # D8: direction follows the sign of the extremum
    if (identical(ctx$extremum$direction, "decrease")) "decrease" else "increase",
    ctx$extremum$dose, unit, ctx$extremum$value, ctx$extremum$ci_low, ctx$extremum$ci_high,
    ctx$extremum$flat_lo, ctx$extremum$flat_hi, unit),
    if (!is.null(ctx$extremum$ed80) && is.finite(ctx$extremum$ed80)) sprintf(
      " ED80 (the dose achieving 80%% of the largest predicted effect, in absolute value) was %.3g %s.", ctx$extremum$ed80, unit) else "") else fill("drm.nadir_flat", list(
    nadir = sprintf("%.3g", ctx$extremum$dose), unit = unit, rr = sprintf("%.4f", ctx$extremum$value),
    lo = sprintf("%.4f", ctx$extremum$ci_low), hi = sprintf("%.4f", ctx$extremum$ci_high),
    flat_lo = sprintf("%.3g", ctx$extremum$flat_lo), flat_hi = sprintf("%.3g", ctx$extremum$flat_hi)))

  # DR-07's Results caveat now distinguishes "unstable" (a real flip across
  # nk=3/4/5) from "not assessable" (fewer than 2 usable cells, so there is
  # nothing to compare) -- the OLD code only had one flag, so a run with 0-1
  # usable cells silently printed NO caveat at all (dr07_triggered was FALSE
  # for that case before this fix) even though "stable" could not honestly be
  # claimed either; see build_qc()'s DR-07 row for the same distinction.
  p_dr07 <- if (isTRUE(ctx$dr07_triggered) && isTRUE(ctx$dr07_unstable)) {
    "Note: this non-linearity conclusion was NOT stable across the knot-count sensitivity grid (nk=3/4/5) -- see tables/knot_sensitivity.* before treating the P value above as definitive."
  } else if (isTRUE(ctx$dr07_triggered) && !isTRUE(ctx$dr07_unstable)) {
    "Note: the stability of this non-linearity conclusion across the knot-count sensitivity grid (nk=3/4/5) could NOT be assessed -- fewer than two of those cells converged; see tables/knot_sensitivity.* for which cells were BLOCKED or NOT-CONVERGED."
  } else ""

  # VPC values are bounded on [0,1] but can be genuinely small (not exactly
  # zero) across a narrow exposure range -- a fixed 3-decimal round prints
  # "0.000" for both a true zero and, e.g., a real 0.0004, which reads as a
  # broken/uninformative sentence (caught in module testing, run2's ari
  # continuous run: "variance partition coefficient 0.000-0.000, median
  # 0.000"). Small nonzero values get scientific notation instead of being
  # rounded away.
  .fmt_vpc <- function(x) {
    if (!is.finite(x)) return("NA")
    if (abs(x) > 0 && abs(x) < 0.0005) return(sprintf("%.2e", x))
    sprintf("%.3f", x)
  }
  p_vpc <- if (!is.null(ctx$vpc)) fill("drm.vpc_sentence", list(
    vpc_min = .fmt_vpc(ctx$vpc$min), vpc_max = .fmt_vpc(ctx$vpc$max), vpc_med = .fmt_vpc(ctx$vpc$median))) else ""

  p_hvl <- if (!is.null(ctx$highest_vs_lowest)) paste0(
    sprintf("For comparison with earlier reviews, the pooled highest-vs-lowest-category %s was %s (I-squared=%.1f%%, k=%d). ",
            eff_word, fmt_est_ci(ctx$highest_vs_lowest$pooled$estimate, ctx$highest_vs_lowest$pooled$ci_low,
                                 ctx$highest_vs_lowest$pooled$ci_high, digits = 3),
            ctx$highest_vs_lowest$pooled$i2, ctx$highest_vs_lowest$pooled$k),
    fill("drm.highest_vs_lowest_footnote", list(
      lo = sprintf("%.3g", ctx$highest_vs_lowest$highest_lo), hi = sprintf("%.3g", ctx$highest_vs_lowest$highest_hi),
      unit = unit, med = sprintf("%.3g", ctx$highest_vs_lowest$highest_median)))) else ""

  # gof numbers reach Results too now, not just Methods/Limitations -- the
  # "adverse result withheld" pattern this blocker fixes applies to every
  # artefact the spec names (table/QC row/results.json/Limitations sentence),
  # and Results is where a reader looks for the actual numbers.
  gof <- ctx$gof
  p_gof <- if (!is.null(gof) && is.finite(gof$p %||% NA_real_)) sprintf(
    "Two-stage spline goodness of fit: deviance D=%.2f (df=%s, %s), R2=%.4f, R2adj=%.4f.%s",
    gof$D, gof$df %||% NA_integer_, fmt_p(gof$p, style = "full"), gof$R2, gof$R2adj,
    if (gof$p < 0.05) " This deviance test REJECTS the spline model's fit (see Limitations)." else "") else ""

  # Publication bias: Methods already states the fixed "not formally
  # assessed" sentence when pb is not NULL/not assessed -- printing the exact
  # same verbatim sentence again in Results is a real, observed duplicate
  # (caught in module testing, run3's draft: word-for-word in both sections).
  # Results only adds content when there IS a number to report.
  pb <- ctx$publication_bias
  p_pb <- if (!is.null(pb) && isTRUE(pb$assessed)) sprintf(
    "Egger's test showed %s under model=\"lm\" and %s under model=\"rma\"; Begg's rank correlation test gave %s.",
    fmt_p(pb$egger_lm$p, style = "full"), fmt_p(pb$egger_rma$p, style = "full"), fmt_p(pb$begg$p, style = "full")
  ) else ""

  # Subgroup meta-regression's own formal chi-square/df/P (Table 8's first
  # block) was fitted and written to a table but never mentioned in Results
  # prose at all -- a significant subgroup difference (run1's own area
  # meta-regression, chi-square=11.859, df=2, P=0.003) went unreported
  # anywhere in the draft (caught in module testing). ctx$subgroup_summaries
  # is a list (one entry per --subgroups variable actually analysed, see
  # run_drmeta.R) rather than a single object, since --subgroups a,b now
  # loops over every requested variable instead of silently using only the
  # first (major fix, M-03) -- one sentence per analysed subgroup.
  sg_summaries <- ctx$subgroup_summaries %||% list()
  sg_sentences <- vapply(sg_summaries, function(s) {
    sgc <- s$coef
    if (is.null(sgc)) return("")
    sprintf("Subgroup meta-regression by %s found %s in the dose-response trend across levels (chi-square=%.3f, df=%d, %s; see Table 8 [%s]).",
            s$var, if (isTRUE(sgc$overall_p < 0.05)) "a statistically significant difference" else "no statistically significant difference",
            sgc$overall_chi2, sgc$overall_df, fmt_p(sgc$overall_p, style = "full"), s$var)
  }, character(1))
  p_sg <- paste(Filter(nzchar, sg_sentences), collapse = " ")

  # See build_methods_draft()'s matching comment: no separate "" heading
  # element, so exactly one blank line separates "## Results" from the first
  # paragraph instead of 2-4 (caught in module testing, a listed minor).
  parts <- Filter(function(x) nzchar(trimws(x)), c(p_lin, p_nl, p_ext, p_dr07, p_gof, p_vpc, p_hvl, p_pb, p_sg))
  paste(c("## Results", parts), collapse = "\n\n")
}

figure_legend_dose_response <- function(ctx) {
  unit <- ctx$dose_unit %||% "unit"
  is_continuous <- identical(ctx$outcome_type, "continuous")
  sprintf(
    "**Figure. Pooled dose-response curve for %s and %s.** Solid line: pooled %s; shaded band: 95%% confidence interval; dashed horizontal line: null %s. The curve is anchored at %s at the reference dose of %.6g %s.",
    ctx$exposure_label %||% "the exposure", ctx$outcome_label %||% "the outcome",
    if (is_continuous) "mean difference" else "relative risk",
    if (is_continuous) "mean difference = 0" else "RR = 1",
    if (is_continuous) "0" else "1.0",
    ctx$ref_dose %||% NA_real_, unit)
}

figure_legend_funnel <- function(ctx) {
  unit <- ctx$dose_unit %||% "unit"
  sprintf(
    "**Funnel plot.** Funnel plot of study-specific linear dose-response slopes (log RR per %s); the dotted vertical line marks the pooled linear effect and the dotted diagonal lines mark pseudo-95%% confidence limits. The pooled non-linear curve cannot be represented in a funnel plot.",
    unit)
}
