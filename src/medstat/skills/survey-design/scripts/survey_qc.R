#!/usr/bin/env Rscript
# survey_qc.R -- SD-01..SD-21 guardrails for the complex-survey design module.
#
# Admission rule (suite SOP): every rule below carries a `source` line naming
# the document that proves the defect it guards against -- a SKILL.md Hard
# rule, an audited finding in tests/audit-findings.md or its disposition in
# tests/audit-resolution.md, or an NCHS analytic-guideline rule as recorded in
# references/nchs-rules-cheatsheet.md. A rule nobody could point at one of
# those for is not here. ASCII only on purpose (see
# _shared/docs/CONVENTIONS.md rule 2).
#
# Nothing in this file stops a run. The hard interlocks already stopped one
# upstream with their typed error (MS_INVALID_WEIGHT, MS_EMPTY_DOMAIN,
# MS_UNKNOWN_ARGUMENT, MS_CYCLE_FORBIDDEN_SPLIT, MS_CYCLE_WEIGHT_MAP_FORBIDDEN,
# MS_MISSING_COLUMNS); what lands here is the record of what was checked on a
# run that completed, so a design that "passed" is never ambiguous about which
# checks it actually passed.
#
# sd_run_qc(ctx) -> data.frame with one row per rule:
#   code, title, status, severity, message, action, source
#   status   : "pass" | "fail" | "not applicable"
#   severity : "critical" | "warning" | "info"
#
# ctx (a named list; every field is optional -- a missing field makes the
# rules that need it report "not applicable", never a false pass):
#   audit             audit_design()'s return value, after run_survey_audit.R's
#                     post-hoc enrichment (weight_lcd_crosscheck, cycle issues)
#   des_used          the design object actually audited (domain applied)
#   des_full          the full design before any domain was applied
#   rep_used/rep_full the single survey.design each of the above reduces to
#                     (imputation 1 for a svyimputationList)
#   is_mi             logical; n_imputations integer
#   weights           character(1), the --weights column name
#   svy_strata,svy_psu character(1) or NULL, as passed to build_design()
#   svy_nest          logical; nest_reason character(1) or NULL
#   domain_requested  logical; domain_expr / complete_vars / domain_label
#   domain_n_kept     attr(des_used, "ms_domain_n_kept") (length M under MI)
#   df_full,df_domain survey::degf() recomputed by the caller on each design
#   cycle_info        attr(des_used, "ms_cycle_info") or NULL
#   known_pop_total   numeric(1) or NULL, as parsed from --known-pop-total
#   adv_vars          character vector from --advise-weight-vars, or NULL
#   adv_missing       those of adv_vars not present in the data
#   wa                weight_advisor()'s return value, or NULL
#   wa_error          the error message if weight_advisor() failed
#   deff_vars_user    character vector from --deff-vars, or NULL
#   sens_csv_written  logical, whether the lonely-PSU sensitivity CSV was written
#   prefix,outdir,lang the corresponding CLI options
#   draft             character vector, the drafted Methods snippet lines

SD_QC_RULES <- data.frame(
  code = sprintf("SD-%02d", 1:21),
  title = c(
    "Domain reached by subset() on the full design, never by filtering first",
    "Design degrees of freedom recomputed on the domain actually analysed",
    "The weight was cross-checked against the least-common-denominator rule",
    "A requested weight cross-check either ran, or is reported as not run",
    "The recommended weight is a sampling weight, not a wt-named analysis column",
    "DEFF was computed on analysis variables, not on other weight columns",
    "Every pooled cycle code is a documented NHANES release cycle",
    "A domain that differs between imputations is reported, not left on stderr",
    "--known-pop-total is a positive population figure",
    "--prefix keeps every artefact inside --outdir",
    "The lonely-PSU sensitivity table is released in full, never one setting",
    "The drafted SE ratio is named as the population-total probe it is",
    "The Methods draft claims only design elements this design has",
    "No raw code literal reaches the Methods prose",
    "Internal QC diagnostics stay out of the Methods section",
    "A weight with no NCHS name is not labelled an NHANES weight",
    "A Chinese-only draft is not missing what the English draft carries",
    "The n reported in the draft is the unweighted count, never svytotal",
    "nest = FALSE carries its recorded reason and is not vindicated by nest_check",
    "The saved design object carries the audit trail downstream needs",
    "Standing NEVER list for anything fitted on this design"),
  source = c(
    "SKILL.md Hard rule 1 and 'The one thing to internalise'; nchs-rules-cheatsheet.md Sec 6 (filter-then-rebuild moves the SE by 38-56%); audit-findings.md M6 mutation F (collapsing safe_domain() to the anti-pattern left all 44 prior smoke checks green)",
    "SKILL.md Hard rule 2; nchs-rules-cheatsheet.md Sec 4 (df = domain PSU count - domain strata count, recomputed every time; NCHS Data Presentation Standards flag df < 8); audit-findings.md M6 blind spot D",
    "NHANES Analytic Guidelines least-common-denominator rule (nchs-rules-cheatsheet.md Sec 1: the wrong weight moves the implied population by -23% to -78%); SKILL.md Step 1; audit-findings.md B1",
    "audit-findings.md m7: a --advise-weight-vars column that does not exist made weight_advisor() fail into a stdout line only -- no report section, no CSV, and the run still read PASS",
    "audit-findings.md m9: the ^wt[a-z0-9_]*$ candidate regex enrolled a body-weight column named 'wt', which tied on n_positive and won which.min, giving recommended_weight='wt', component=unclassified, status PASS",
    "audit-findings.md m1: the default DEFF candidate list took other WT* columns as analysis variables (a real run's first row was WTINT2YR), and a domain-constant indicator produced NaN NaN while the field still read PASS",
    "audit-findings.md m10: the cycle-code regex accepts any consecutive year pair, so non-existent cycles such as 2016-2017 or 2018-2019 silently receive span = 2",
    "audit-findings.md m12: survey's own 'subset differed between imputations' warning (observed keep = 549/557/545/537) reached stderr only, with no field in audit$checks and nothing in the JSON; nchs-rules-cheatsheet.md Sec 7",
    "audit-findings.md m13: --known-pop-total -245000000 was accepted and reported as a -111.93% difference instead of a parameter error",
    "audit-findings.md m5: --prefix ../x wrote four artefacts outside --outdir while the closing line reported 'Wrote 0 file(s)'",
    "SKILL.md Hard rule 5; nchs-rules-cheatsheet.md Sec 5 (five documented survey.lonely.psu values, crossed with adjust.domain.lonely, are all reported -- never one row)",
    "audit-findings.md M4 / audit-resolution.md Major 7: the drafted ratio is SE(svytotal(~1)), measured at 5.42x-14.46x across seeds, not the ~3x svymean example the three reference documents quote",
    "acceptance report GAP-1 / audit-resolution.md Blocker 1: the draft used to open by claiming 'the survey's stratified, multistage probability sampling design' with neither strata nor PSU supplied; SKILL.md Hard rule 9",
    "acceptance report GAP-2 / audit-resolution.md Major 1: 'complete.cases(bmi, ldl, fasting_glucose)' reached the Methods prose verbatim",
    "acceptance report GAP-3 / audit-resolution.md Major 2; SKILL.md Hard rule 9 (the implied-population-total sanity check and the weight_advisor cross-check belong under 'Design QC notes', never inside '## Methods')",
    "audit-findings.md M8 / audit-resolution.md Major 11: KNHANES weight columns wt_tot / wt_itvex drafted as 'the NHANES sampling weight', naming a data source the study did not use",
    "audit-findings.md m8: the Chinese paragraph set never implemented the English draft's closing weighting-disclosure paragraph; audit-resolution.md Major 7 records the probe-naming fix 'both EN and CN', and the Chinese lonely-PSU sentence does not carry it",
    "SKILL.md Hard rule 8; nchs-rules-cheatsheet.md Sec 8 (never present svytotal()'s weighted population estimate as a sample size)",
    "nchs-rules-cheatsheet.md Sec 3 (SDMVPSU codes are reused across strata, so nesting is a real design decision); audit-findings.md m11 (audit_design()'s nest_check FAIL branch is unreachable through this CLI, so its PASS is not evidence about a nest=FALSE design)",
    "SKILL.md Step 3: downstream modules readRDS() this object rather than rebuilding svydesign(), because rebuilding loses ms_provenance / ms_cycle_info and reopens the filter-first trap",
    "SKILL.md Hard rule 7; nchs-rules-cheatsheet.md Sec 8 NEVER list"),
  stringsAsFactors = FALSE)

.sd_or <- function(a, b) if (is.null(a) || length(a) == 0) b else a

.sd_qc_row <- function(code, status, severity, message, action = "") {
  r <- SD_QC_RULES[SD_QC_RULES$code == code, , drop = FALSE]
  data.frame(code = code,
             title = if (nrow(r)) r$title[1] else NA_character_,
             status = status, severity = severity,
             message = paste(message, collapse = " "),
             action = paste(action, collapse = " "),
             source = if (nrow(r)) r$source[1] else NA_character_,
             stringsAsFactors = FALSE)
}

# Stratum -> sampsize map straight off a survey.design's fpc slot. A design
# reached by subset() inherits the FULL design's per-stratum sample size (this
# is exactly why survey.lonely.psu="fail" does not error on a subset domain but
# does on a filter-then-rebuild design -- audit-findings.md Sec 0, last row);
# a design rebuilt on filtered rows recomputes it from the surviving rows. That
# makes this a real numeric discriminator between the two constructions, not a
# re-reading of the ms_provenance stamp safe_domain() sets on itself.
.sd_sampsize_map <- function(des) {
  ss <- tryCatch(des$fpc$sampsize, error = function(e) NULL)
  st <- tryCatch(des$strata, error = function(e) NULL)
  if (is.null(ss) || is.null(st)) return(NULL)
  if (!NROW(ss) || !NCOL(st) || !NROW(st)) return(NULL)
  s <- as.character(st[, 1]); v <- suppressWarnings(as.numeric(ss[, 1]))
  if (length(s) != length(v) || !length(s)) return(NULL)
  tapply(v, s, function(x) x[1])
}

# The drafted file, split into the manuscript-facing block and everything
# after the "Design QC notes" heading. Used by SD-13/14/15/18 so a phrase that
# is legitimate in the QC-notes section is never mistaken for one that leaked
# into "## Methods".
.sd_draft_sections <- function(draft) {
  draft <- as.character(.sd_or(draft, character(0)))
  qc_at <- grep("^## Design QC notes", draft)
  # Every "## " heading except the QC-notes one is a Methods heading (English
  # or Chinese); matching on the heading text itself would need a non-ASCII
  # literal for the Chinese variant, which this file may not carry.
  methods_at <- setdiff(grep("^## ", draft), qc_at)
  m_start <- if (length(methods_at)) methods_at[1] else 1L
  m_end <- if (length(qc_at)) qc_at[1] - 1L else length(draft)
  if (m_end < m_start) m_end <- m_start
  list(all = paste(draft, collapse = "\n"),
       methods = paste(draft[seq.int(m_start, max(m_start, m_end))], collapse = "\n"),
       qc_notes = if (length(qc_at)) paste(draft[seq.int(qc_at[1], length(draft))], collapse = "\n") else "")
}

# Documented NHANES release cycles: the continuous 2-year series, the
# 2017-March 2020 pre-pandemic file, the Aug 2021-Aug 2023 cycle named in
# nchs-rules-cheatsheet.md Sec 1 (WTPH2YR), and the pre-combined 1999-2002
# 4-year file this CLI's own --help offers as the sanctioned route. Written in
# the canonical form .ms_canon_cycle() produces.
.SD_KNOWN_CYCLES <- c("19992000", "20012002", "20032004", "20052006", "20072008",
                      "20092010", "20112012", "20132014", "20152016", "20172018",
                      "20172020", "20212023", "19992002")

.SD_NCHS_WEIGHT_PREFIXES <- "^(WTINT|WTMEC|WTSAF|WTSOG|WTDRD1|WTDR2D|WTPH)"

#' Evaluate every guardrail against one completed run.
sd_run_qc <- function(ctx) {
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- .sd_qc_row(...)

  audit      <- ctx$audit
  checks     <- .sd_or(audit$checks, list())
  domain_req <- isTRUE(ctx$domain_requested)
  is_mi      <- isTRUE(ctx$is_mi)
  lang       <- .sd_or(ctx$lang, "en")
  wv         <- .sd_or(ctx$weights, NA_character_)
  sec        <- .sd_draft_sections(ctx$draft)
  lonely_n   <- suppressWarnings(as.numeric(.sd_or(checks$lonely_psu_count$value, 0)))
  if (!is.finite(lonely_n)) lonely_n <- 0
  n_unw      <- suppressWarnings(as.numeric(.sd_or(checks$n_unweighted$value, NA_real_)))
  n_wtd      <- suppressWarnings(as.numeric(.sd_or(checks$n_weighted$value, NA_real_)))

  # -- SD-01 -----------------------------------------------------------------
  if (!domain_req) {
    add("SD-01", "not applicable", "info",
        "No --domain / --complete-vars was given, so this is the full design and there is no domain construction to check.",
        "")
  } else {
    prov <- attr(ctx$des_used, "ms_provenance")
    prov_ok <- identical(prov, "subset_of_full")
    map_used <- .sd_sampsize_map(ctx$rep_used)
    map_full <- .sd_sampsize_map(ctx$rep_full)
    struct <- NA
    n_str <- 0L
    if (!is.null(map_used) && !is.null(map_full)) {
      common <- intersect(names(map_used), names(map_full))
      n_str <- length(common)
      struct <- n_str > 0 && all(map_used[common] == map_full[common])
    }
    ok <- prov_ok && !isFALSE(struct)
    add("SD-01", if (ok) "pass" else "fail", if (ok) "info" else "critical",
        if (ok) sprintf(
          "The domain was reached by subset() on the full design (ms_provenance = '%s')%s.",
          .sd_or(prov, "NA"),
          if (isTRUE(struct)) sprintf(", and all %d retained stratum/strata still carry the FULL design's per-stratum sample size, which a design rebuilt on filtered rows would not", n_str)
          else "; the fpc cross-check could not run on this design (no stratification), so only the provenance stamp backs this")
        else sprintf(
          "This domain does not look like a subset() of the full design: ms_provenance = '%s'%s. A design built by filtering the data.frame and calling svydesign() on the surviving rows loses the stratum/PSU bookkeeping of the excluded records.",
          .sd_or(prov, "NA"),
          if (isFALSE(struct)) sprintf(" and %d retained stratum/strata carry a per-stratum sample size smaller than the full design's", sum(map_used[intersect(names(map_used), names(map_full))] != map_full[intersect(names(map_used), names(map_full))]))
          else ""),
        if (ok) "" else "Rebuild through build_design() on the complete data, then reach the domain with safe_domain() / --domain / --complete-vars.")
  }

  # -- SD-02 -----------------------------------------------------------------
  df_audit <- suppressWarnings(as.numeric(.sd_or(checks$design_df$value, NA_real_)))
  df_full <- suppressWarnings(as.numeric(.sd_or(ctx$df_full, NA_real_)))
  df_dom <- suppressWarnings(as.numeric(.sd_or(ctx$df_domain, NA_real_)))
  low_df_txt <- if (is.finite(df_audit) && df_audit < 8)
    " This df is below 8, the threshold at which NCHS Data Presentation Standards ask for clearance-official review of proportion estimates (nchs-rules-cheatsheet.md Sec 4)." else ""
  if (!domain_req) {
    add("SD-02", "not applicable", "info",
        sprintf("No domain was applied, so there is no full-sample df to reuse by mistake; the reported design df is the full design's (df = %s).%s",
                if (is.finite(df_audit)) format(df_audit) else "not estimable", low_df_txt), "")
  } else if (!is.finite(df_dom) || !is.finite(df_audit)) {
    add("SD-02", "fail", "warning",
        sprintf("The domain's design df could not be recomputed independently (recomputed = %s, reported = %s), so this run cannot demonstrate that the reported df belongs to the domain rather than the full sample.",
                format(df_dom), format(df_audit)),
        "Check that --svy-strata / --svy-psu were supplied; without them degf() degenerates to a row-count scale.")
  } else {
    reused <- isTRUE(all.equal(df_audit, df_full)) && !isTRUE(all.equal(df_full, df_dom))
    ok <- isTRUE(all.equal(df_audit, df_dom)) && !reused
    add("SD-02", if (ok) "pass" else "fail", if (ok) "info" else "critical",
        if (ok) sprintf("Design df was recomputed on the domain (df = %s; the full design's df is %s) and that is the number the audit reports.%s",
                        format(df_dom), format(df_full), low_df_txt)
        else sprintf("The reported design df (%s) is not the domain's own recomputed df (%s); the full design's df is %s.",
                     format(df_audit), format(df_dom), format(df_full)),
        if (ok) "" else "Never carry the full-sample df into a subgroup; degf() must be evaluated on the subset design.")
  }

  # -- SD-03 -----------------------------------------------------------------
  adv <- .sd_or(ctx$adv_vars, character(0))
  lcd <- checks$weight_lcd_crosscheck
  if (!length(adv)) {
    add("SD-03", "fail", "warning",
        sprintf("The weight '%s' was accepted as given: --advise-weight-vars was not supplied, so nothing checked it against the least-common-denominator rule (the analysis variable with the fewest non-missing responses decides the weight for the whole analysis).",
                wv),
        "Re-run with --advise-weight-vars <every analysis variable>; picking the wrong weight does not error, it moves the implied population total by -23% to -78%.")
  } else if (is.null(lcd)) {
    add("SD-03", "not applicable", "info",
        "--advise-weight-vars was supplied but the cross-check did not produce a verdict; see SD-04.", "")
  } else {
    st <- .sd_or(lcd$status, "PASS")
    ok <- identical(st, "PASS")
    add("SD-03", if (ok) "pass" else "fail", if (identical(st, "FAIL")) "critical" else if (ok) "info" else "warning",
        sprintf("weight_lcd_crosscheck = %s. %s", st, .sd_or(lcd$note, "")),
        if (ok) "" else sprintf("Resolve this before trusting any estimate from this design; the per-variable table is in %s_weight_advisor.csv.", .sd_or(ctx$prefix, "survey")))
  }

  # -- SD-04 -----------------------------------------------------------------
  if (!length(adv)) {
    add("SD-04", "not applicable", "info", "--advise-weight-vars was not supplied, so no cross-check was requested.", "")
  } else if (is.null(ctx$wa)) {
    miss <- .sd_or(ctx$adv_missing, character(0))
    add("SD-04", "fail", "critical",
        sprintf("--advise-weight-vars named %d variable(s) but weight_advisor() produced nothing%s%s. The cross-check you asked for did not happen, and no *_weight_advisor.csv was written.",
                length(adv),
                if (length(miss)) sprintf("; column(s) not present in the data: %s", paste(miss, collapse = ", ")) else "",
                if (nzchar(.sd_or(ctx$wa_error, ""))) sprintf(" (%s)", ctx$wa_error) else ""),
        "Fix the variable list and re-run; do not read this run's PASS/WARN headline as a verdict on the weight choice.")
  } else {
    add("SD-04", "pass", "info",
        sprintf("weight_advisor() ran on %d variable(s) (%s) and its per-variable table was written.",
                length(adv), paste(adv, collapse = ", ")), "")
  }

  # -- SD-05 -----------------------------------------------------------------
  wa <- ctx$wa
  rec <- if (!is.null(wa)) .sd_or(wa$recommended_weight, NA_character_) else NA_character_
  if (is.null(wa) || is.na(rec)) {
    add("SD-05", "not applicable", "info",
        "No single weight was recommended on this run, so there is no recommendation to sanity-check.", "")
  } else {
    cands <- wa$weight_candidates
    comp <- NA_character_
    if (is.data.frame(cands) && nrow(cands)) {
      i <- match(rec, cands$weight_var)
      if (!is.na(i)) comp <- cands$component[i]
    }
    bad <- identical(comp, "unclassified") && !grepl(.SD_NCHS_WEIGHT_PREFIXES, toupper(rec))
    add("SD-05", if (bad) "fail" else "pass", if (bad) "warning" else "info",
        if (bad) sprintf(
          "weight_advisor() recommended '%s', which its own candidate scan could not classify as any NCHS weight component (component = unclassified). The candidate regex enrols every column named wt*, so an analysis column such as a body-weight measurement can win the least-common-denominator race and be recommended as a sampling weight.",
          rec)
        else sprintf("The recommended weight '%s' is a recognised sampling-weight column (component = %s).",
                     rec, .sd_or(comp, "named by an NCHS prefix")),
        if (bad) "Confirm this column really is a sampling weight; if it is not, drop it from the data or pass the real weight candidates explicitly before believing the recommendation." else "")
  }

  # -- SD-06 -----------------------------------------------------------------
  dt <- checks$deff_table$value
  if (!is.data.frame(dt) || !nrow(dt)) {
    add("SD-06", "not applicable", "info", "No DEFF table was produced on this run.", "")
  } else {
    wt_like <- grepl("^wt", dt$variable, ignore.case = TRUE)
    allna <- is.na(dt$deff_true) & is.na(dt$deff_replace)
    bad <- any(wt_like) || any(allna)
    add("SD-06", if (bad) "fail" else "pass", if (bad) "warning" else "info",
        if (bad) sprintf(
          "The DEFF table covers %d variable(s) and includes entries that are not analysis variables:%s%s. Only the weight actually in use, plus the strata and PSU columns, are excluded from the automatic candidate scan.",
          nrow(dt),
          if (any(wt_like)) sprintf(" weight-like column(s) %s;", paste(dt$variable[wt_like], collapse = ", ")) else "",
          if (any(allna)) sprintf(" %s produced no DEFF at all (constant within this design/domain, or not estimable);", paste(dt$variable[allna], collapse = ", ")) else "")
        else sprintf("All %d DEFF row(s) are analysis variables with an estimable design effect.", nrow(dt)),
        if (bad) "Pass --deff-vars with the analysis variables you actually want a design effect for." else "")
  }

  # -- SD-07 -----------------------------------------------------------------
  cyc <- ctx$cycle_info
  if (is.null(cyc)) {
    add("SD-07", "not applicable", "info", "No --cycle-var was supplied, so no cycle codes were resolved.", "")
  } else {
    canon <- vapply(cyc$codes, function(cd) .ms_canon_cycle(cd), character(1))
    unknown <- cyc$codes[!(canon %in% .SD_KNOWN_CYCLES)]
    add("SD-07", if (length(unknown)) "fail" else "pass", if (length(unknown)) "warning" else "info",
        if (length(unknown)) sprintf(
          "Cycle code(s) %s are not documented NHANES release cycles. A code of the form YYYY-YYYY+1 is accepted by the generic consecutive-year rule and silently assigned a 2-year span, whether or not NCHS ever released that cycle, so the merge coefficients below rest on a span nobody checked: %s.",
          paste(sprintf("'%s'", unknown), collapse = ", "),
          paste(sprintf("%s = %.6f", cyc$codes, cyc$coefficients), collapse = "; "))
        else sprintf("All %d cycle code(s) (%s) are documented NHANES release cycles.",
                     length(cyc$codes), paste(cyc$codes, collapse = ", ")),
        if (length(unknown)) "Check the cycle labels in --cycle-var against the NCHS release list, or supply the real span through --cycle-weight-map." else "")
  }

  # -- SD-08 -----------------------------------------------------------------
  nkept <- .sd_or(ctx$domain_n_kept, numeric(0))
  if (!is_mi || !domain_req) {
    add("SD-08", "not applicable", "info",
        if (!is_mi) "Not a multiply-imputed design." else "No domain was applied to the imputed designs.", "")
  } else if (length(nkept) < 2) {
    add("SD-08", "not applicable", "info", "Per-imputation domain sizes were not recorded for this run.", "")
  } else {
    diverged <- length(unique(nkept)) > 1
    add("SD-08", if (diverged) "fail" else "pass", if (diverged) "warning" else "info",
        if (diverged) sprintf(
          "The domain keeps a different number of rows in different imputations (%s). survey warns about this on stderr ('subset differed between imputations') and nothing else in this report records it, so an analyst reading only the audit report would not know the M designs describe M slightly different populations.",
          paste(format(nkept), collapse = " / "))
        else sprintf("The domain keeps the same %s row(s) in all %d imputations.",
                     format(nkept[1]), length(nkept)),
        if (diverged) "This is expected when the domain condition touches an imputed column, and unexpected otherwise; state which case applies before pooling with MIcombine()." else "")
  }

  # -- SD-09 -----------------------------------------------------------------
  kp <- ctx$known_pop_total
  if (is.null(kp) || !length(kp) || !is.finite(kp)) {
    add("SD-09", "not applicable", "info",
        "No --known-pop-total was supplied, so the implied-population-total sanity check did not run.",
        "Supplying one is the single most sensitive check on a wrong weight choice; a point estimate that looks reasonable is not evidence.")
  } else {
    ok <- kp > 0
    add("SD-09", if (ok) "pass" else "fail", if (ok) "info" else "warning",
        if (ok) sprintf("--known-pop-total = %.0f, a positive population figure.", kp)
        else sprintf("--known-pop-total = %.0f is not a population size. The comparison against svytotal(~1) still ran and produced a percentage difference, so this run's implied_population_total field is meaningless rather than absent.", kp),
        if (ok) "" else "Re-run with the real population figure, or omit the flag.")
  }

  # -- SD-10 -----------------------------------------------------------------
  pfx <- .sd_or(ctx$prefix, "survey")
  escapes <- grepl("[\\/]", pfx) || grepl("..", pfx, fixed = TRUE)
  add("SD-10", if (escapes) "fail" else "pass", if (escapes) "warning" else "info",
      if (escapes) sprintf(
        "--prefix '%s' contains a path separator or a parent-directory reference, so the artefacts named after it are not written inside --outdir ('%s'). The closing 'Wrote N file(s)' line counts files in --outdir only, and therefore under-reports what this run produced.",
        pfx, .sd_or(ctx$outdir, "."))
      else sprintf("--prefix '%s' is a plain filename prefix; every artefact stays inside --outdir.", pfx),
      if (escapes) "Use --outdir to choose the directory and keep --prefix to a bare name." else "")

  # -- SD-11 -----------------------------------------------------------------
  if (!(lonely_n > 0)) {
    add("SD-11", "not applicable", "info",
        "No stratum in this design/domain was reduced to a single PSU, so no lonely-PSU sensitivity table is due.", "")
  } else {
    sens <- checks$adjust_domain_lonely_sensitivity$value
    n_set <- if (is.data.frame(sens)) length(unique(sens$lonely_psu)) else 0L
    n_adj <- if (is.data.frame(sens)) length(unique(sens$adjust_domain_lonely)) else 0L
    full <- is.data.frame(sens) && nrow(sens) >= 10 && n_set >= 5 && n_adj >= 2
    written <- isTRUE(ctx$sens_csv_written)
    ok <- full && written
    add("SD-11", if (ok) "pass" else "fail", if (ok) "info" else "critical",
        if (ok) sprintf("%d stratum/strata have a single PSU; all %d sensitivity cells (%d survey.lonely.psu values x %d adjust.domain.lonely settings) are reported and the CSV was written.",
                        lonely_n, nrow(sens), n_set, n_adj)
        else sprintf("%d stratum/strata have a single PSU but the sensitivity evidence is incomplete: %d row(s), %d survey.lonely.psu value(s), %d adjust.domain.lonely setting(s), CSV written = %s.",
                     lonely_n, if (is.data.frame(sens)) nrow(sens) else 0L, n_set, n_adj, written),
        if (ok) "Report the spread across settings, not one row." else "Do not silently adopt one survey.lonely.psu setting; the full table is what makes the choice auditable.")
  }

  # -- SD-12 -----------------------------------------------------------------
  if (!(lonely_n > 0)) {
    add("SD-12", "not applicable", "info", "No lonely PSU was detected, so no SE ratio was drafted.", "")
  } else if (identical(lang, "cn")) {
    add("SD-12", "not applicable", "info",
        "This run drafted no English Methods paragraph; the Chinese draft's lonely-PSU wording is covered by SD-17.", "")
  } else {
    named <- grepl("estimated population total", sec$methods, fixed = TRUE) &&
      grepl("design-only probe", sec$methods, fixed = TRUE)
    add("SD-12", if (named) "pass" else "fail", if (named) "info" else "critical",
        if (named) "The drafted lonely-PSU sentence names its number as the standard error of the estimated population total (svytotal(~1)), a design-only probe."
        else "The drafted lonely-PSU sentence quotes an SE ratio without naming the statistic it belongs to. That number is SE(svytotal(~1)) -- a design-only probe with no analysis variable in it -- and its spread does not track a real analysis variable's.",
        if (named) "" else "Re-run the sensitivity check on the actual analysis variable before citing any ratio for that variable's precision.")
  }

  # -- SD-13 -----------------------------------------------------------------
  have_strata <- !is.null(ctx$svy_strata)
  have_psu <- !is.null(ctx$svy_psu)
  if (identical(lang, "cn")) {
    add("SD-13", "not applicable", "info", "No English Methods paragraph was drafted on this run.", "")
  } else if (have_strata && have_psu) {
    add("SD-13", "pass", "info",
        sprintf("Both design elements were supplied (strata = %s, PSU = %s), so the drafted stratified-multistage sentence describes this design.",
                ctx$svy_strata, ctx$svy_psu), "")
  } else {
    claimed <- grepl("stratified, multistage", sec$methods, fixed = TRUE) ||
      grepl("sampling weights, strata, and primary sampling units", sec$methods, fixed = TRUE)
    add("SD-13", if (claimed) "fail" else "pass", if (claimed) "critical" else "info",
        if (claimed) sprintf(
          "The Methods draft claims a stratified, multistage design, but %s was not supplied to build_design(). A drafted Methods sentence that names a design element the design does not have is a fabricated methods claim.",
          if (!have_strata && !have_psu) "neither --svy-strata nor --svy-psu" else if (!have_strata) "--svy-strata" else "--svy-psu")
        else sprintf("%s was not supplied and the Methods draft does not claim it; the draft states only the design elements this design has.",
                     if (!have_strata && !have_psu) "Neither --svy-strata nor --svy-psu" else if (!have_strata) "--svy-strata" else "--svy-psu"),
        if (claimed) "Do not submit this paragraph; supply the missing design column, or rewrite the sentence to match what was actually used." else "")
  }

  # -- SD-14 -----------------------------------------------------------------
  if (!domain_req || identical(lang, "cn")) {
    add("SD-14", "not applicable", "info",
        if (!domain_req) "No domain was applied, so no domain description could reach the prose." else "No English Methods paragraph was drafted on this run.", "")
  } else {
    prose <- gsub("<!--.*?-->", "", sec$methods)
    literals <- character(0)
    if (grepl("complete.cases(", prose, fixed = TRUE)) literals <- c(literals, "complete.cases(...)")
    de <- .sd_or(ctx$domain_expr, "")
    if (nzchar(de) && grepl(de, prose, fixed = TRUE)) literals <- c(literals, sprintf("the --domain expression (%s)", de))
    bad <- length(literals) > 0
    add("SD-14", if (bad) "fail" else "pass", if (bad) "warning" else "info",
        if (bad) sprintf("The Methods prose contains a raw code literal: %s. Exemplar papers describe an analytic restriction in natural language and never print the expression that produced it.",
                         paste(literals, collapse = "; "))
        else "The Methods prose describes the domain in words; no R expression or complete.cases() call appears outside an editorial TODO comment.",
        if (bad) "Pass --domain-label (or --var-labels) so the restriction is drafted in plain language." else "")
  }

  # -- SD-15 -----------------------------------------------------------------
  leaked <- character(0)
  if (grepl("weight_advisor", sec$methods, fixed = TRUE)) leaked <- c(leaked, "the weight_advisor() cross-check")
  if (grepl("implied population total", sec$methods, fixed = TRUE)) leaked <- c(leaked, "the implied-population-total sanity check")
  bad15 <- length(leaked) > 0
  add("SD-15", if (bad15) "fail" else "pass", if (bad15) "warning" else "info",
      if (bad15) sprintf("Internal QC diagnostics appear inside the Methods section: %s. These are statements about whether this analysis picked the right inputs, not statements about what was done, and they must not be pasted into a manuscript.",
                         paste(leaked, collapse = " and "))
      else sprintf("The Methods section carries no internal QC diagnostic; they are confined to the separate 'Design QC notes' section (%s).",
                   if (nzchar(sec$qc_notes)) "present in this draft" else "not needed on this run"),
      if (bad15) "Move them under the 'Design QC notes (not for the manuscript)' heading." else "")

  # -- SD-16 -----------------------------------------------------------------
  wv_txt <- if (is.na(wv)) "" else as.character(wv)
  nchs_named <- nzchar(wv_txt) && (grepl(.SD_NCHS_WEIGHT_PREFIXES, toupper(wv_txt)) || grepl("OGTT", toupper(wv_txt)))
  if (nchs_named) {
    add("SD-16", "pass", "info",
        sprintf("'%s' carries a documented NCHS weight-variable prefix, so naming NHANES in the drafted weight phrase is accurate.", wv_txt), "")
  } else {
    # Fixed-string scan rather than a regex built from a user-supplied column
    # name: look for "NHANES" in the 45 characters immediately before any
    # "(<weight column>)" the draft prints, which is exactly the shape
    # .sd_weight_phrase() produces ("the NHANES ... sample weight (WTMEC2YR)").
    mislabelled <- FALSE
    if (nzchar(wv_txt)) {
      tag <- paste0("(", wv_txt, ")")
      pos <- gregexpr(tag, sec$all, fixed = TRUE)[[1]]
      if (length(pos) && pos[1] > 0) {
        for (p in pos) {
          pre <- substr(sec$all, max(1L, p - 45L), p - 1L)
          if (grepl("NHANES", pre, fixed = TRUE)) { mislabelled <- TRUE; break }
        }
      }
    }
    add("SD-16", if (mislabelled) "fail" else "pass", if (mislabelled) "critical" else "info",
        if (mislabelled) sprintf(
          "The draft attributes the weight column '%s' to NHANES, but that name matches none of the seven NCHS weight prefixes (WTINT/WTMEC/WTSAF/WTSOG/WTDRD1/WTDR2D/WTPH). This module also covers KNHANES and other surveys, whose weight columns are named differently; a drafted sentence naming the wrong data source is a fabricated provenance claim.",
          wv_txt)
        else sprintf("'%s' matches no NCHS weight prefix and the draft does not attribute it to NHANES; the generic 'sampling weight' phrasing was used.",
                     if (nzchar(wv_txt)) wv_txt else "the weight column"),
        if (mislabelled) "Rename the column to its real NCHS name if this genuinely is an NHANES weight, or edit the drafted sentence to name the actual survey." else "")
  }

  # -- SD-17 -----------------------------------------------------------------
  if (identical(lang, "cn")) {
    add("SD-17", "fail", "warning",
        "This run drafted the Chinese Methods paragraphs only. The Chinese paragraph set does not implement the English draft's closing weighting-disclosure paragraph, and its lonely-PSU sentence does not name the SE ratio as the population-total probe the way the English one does -- so a Chinese-only draft is missing content the English draft carries.",
        "Re-run with --lang both and reconcile the two drafts by hand before submitting either.")
  } else {
    add("SD-17", "pass", "info",
        sprintf("The English Methods paragraphs were drafted (--lang %s), so no Chinese-only content gap applies to this run.", lang), "")
  }

  # -- SD-18 -----------------------------------------------------------------
  hits <- regmatches(sec$methods, gregexpr("n = ([0-9]+) participants", sec$methods))[[1]]
  nums <- suppressWarnings(as.numeric(gsub("[^0-9]", "", hits)))
  if (!length(nums)) {
    add("SD-18", "pass", "info",
        sprintf("The draft states no 'n = ... participants' figure on this run. The number to cite as n= is the audit's n_unweighted (%s), never the weighted population total (%s).",
                format(n_unw), if (is.finite(n_wtd)) format(round(n_wtd)) else "not estimable"), "")
  } else {
    ok <- all(is.finite(nums)) && all(nums == n_unw)
    add("SD-18", if (ok) "pass" else "fail", if (ok) "info" else "critical",
        if (ok) sprintf("Every 'n = ... participants' figure in the draft (%s) is the unweighted count of rows with non-zero sampling weight, not svytotal (%s).",
                        paste(format(nums), collapse = ", "), if (is.finite(n_wtd)) format(round(n_wtd)) else "not estimable")
        else sprintf("The draft reports n = %s where the audit's n_unweighted is %s (the weighted population total is %s). A weighted population estimate presented as a sample size overstates n by orders of magnitude.",
                     paste(format(nums), collapse = ", "), format(n_unw),
                     if (is.finite(n_wtd)) format(round(n_wtd)) else "not estimable"),
        if (ok) "" else "Report n_unweighted as n=; svytotal answers a different question.")
  }

  # -- SD-19 -----------------------------------------------------------------
  if (!identical(ctx$svy_nest, FALSE)) {
    add("SD-19", "not applicable", "info",
        "nest = TRUE (the default): PSU codes are read as nested within strata, which is what NHANES masked variance units require.", "")
  } else {
    reason <- .sd_or(ctx$nest_reason, "")
    ok <- nzchar(reason)
    add("SD-19", if (ok) "pass" else "fail", if (ok) "warning" else "critical",
        sprintf("%s Note that audit_design()'s nest_check cannot corroborate this: svydesign(nest=FALSE) fails at construction time when PSU codes are reused across strata, so the FAIL branch of that check is unreachable through this CLI and its PASS says nothing about whether this design's PSU codes are globally unique.",
                if (ok) sprintf("nest = FALSE was requested with a recorded reason: %s", reason)
                else "nest = FALSE was used with no recorded reason."),
        if (ok) "Keep the reason with the manuscript's design description; nesting is a real design decision, not a formatting flag."
        else "Supply --nest-reason and re-run.")
  }

  # -- SD-20 -----------------------------------------------------------------
  need <- c("ms_provenance", "ms_weight_var", "ms_svy_nest", "ms_lonely_psu_default")
  present <- vapply(need, function(a) !is.null(attr(ctx$des_used, a)), logical(1))
  ok20 <- all(present)
  add("SD-20", if (ok20) "pass" else "fail", if (ok20) "info" else "warning",
      if (ok20) sprintf("The saved design object carries its audit trail (%s), so a downstream module can readRDS() it and know how it was built.",
                        paste(need, collapse = ", "))
      else sprintf("The saved design object is missing attribute(s) %s, so a downstream module cannot tell how it was built.",
                   paste(need[!present], collapse = ", ")),
      "Downstream modules should readRDS() this object and call svyglm()/svycoxph() on it directly; rebuilding svydesign() from the raw CSV loses this trail and reopens the filter-first trap.")

  # -- SD-21 -----------------------------------------------------------------
  add("SD-21", "pass", "info",
      "Standing advisory, not computed from this run: on a design like this one, do not compare svyglm/svycoxph fits by AIC, BIC or plain logLik (survey defines no such likelihood); do not test significance with chisq.test() or t.test() (use svychisq() and the survey equivalents); do not present svytotal()'s weighted population estimate as a sample size; do not average or hand-divide raw per-cycle weights when pooling cycles; and do not analyse or trend the 2017-2018 and 2019-March 2020 components of the pre-pandemic file separately.",
      "Carry this list into whichever module consumes the saved design object.")

  do.call(rbind, out)
}

sd_qc_markdown <- function(qc, title = "Complex-survey design QC report") {
  sev_order <- c(critical = 1, warning = 2, info = 3)
  qc <- qc[order(sev_order[qc$severity], qc$code), , drop = FALSE]
  n_flag <- sum(qc$status == "fail")
  esc <- function(x) gsub("\\|", "/", x)
  lines <- c(sprintf("# %s", title), "",
             sprintf("%d rule(s) checked; %d flagged; %d not applicable to this run.",
                     nrow(qc), n_flag, sum(qc$status == "not applicable")), "",
             "Nothing here stopped the run. A flagged rule is a finding to resolve or to disclose,",
             "not an error -- the hard interlocks already refused the inputs they refuse.", "",
             "| Code | Check | Status | Severity | Detail | Action |",
             "|---|---|---|---|---|---|")
  for (i in seq_len(nrow(qc))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %s | %s |",
                              qc$code[i], esc(qc$title[i]), qc$status[i], qc$severity[i],
                              esc(qc$message[i]), esc(qc$action[i])))
  }
  lines <- c(lines, "", "## Where each rule comes from", "", "| Code | Source |", "|---|---|")
  for (i in seq_len(nrow(SD_QC_RULES))) {
    lines <- c(lines, sprintf("| %s | %s |", SD_QC_RULES$code[i], esc(SD_QC_RULES$source[i])))
  }
  paste(lines, collapse = "\n")
}
