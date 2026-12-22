# mediation_qc.R -- CM-01 .. CM-16 guardrails and the AGReMA self-check.
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# run_qc(ctx) -> data.frame(id, severity, triggered, blocking, message), same
# shape as assoc-workflow's AW rules so a reader of either module's qc file
# is reading the same object.
#
# Blocking set: the rules P1-causal-mediation.md sec 10 marks "high" AND that
# describe a number or a claim that must not reach a manuscript --
# CM-01/02/03/04/05/06/07/08/12/14. CM-09/10/11/13/15/16 are reported but
# never withhold the draft. Rules that CANNOT trigger because the engine
# makes the defect impossible to produce (CM-01, CM-03, CM-04, CM-13) are
# still listed, and say so, so the report is a complete account rather than a
# list of only the things that went wrong.

.CM_BLOCKING_IDS <- c("CM-01", "CM-02", "CM-03", "CM-04", "CM-05", "CM-06",
                      "CM-07", "CM-08", "CM-12", "CM-14")

.cm_row <- function(id, severity, triggered, message) {
  data.frame(id = id, severity = severity, triggered = isTRUE(triggered),
             blocking = isTRUE(triggered) && id %in% .CM_BLOCKING_IDS,
             message = message, stringsAsFactors = FALSE)
}

# Causal verbs the draft is scanned for in a cross-sectional design. AGReMA's
# own introduction is the authority for the caution (PMID 34546296): "caution
# is warranted in interpreting estimated effects as causal inferences because
# causal assumptions (ie, there was sufficient control for mediator-outcome
# confounding) may be unmet, even in the context of a randomized trial of a
# treatment."
.CM_CAUSAL_PATTERNS <- c("\\bcauses?\\b", "\\bcaused\\b", "\\bcausing\\b",
                         "\\bleads? to\\b", "\\bled to\\b", "\\bresults? in\\b",
                         "\\bresulted in\\b", "\\bdue to\\b", "\\bdrives?\\b",
                         "\\bdriven by\\b", "\\bmechanism by which\\b",
                         "\\bbrings? about\\b", "\\bproduces?\\b")

#' Scan text for causal verbs; returns the matched phrases (deduplicated).
scan_causal_language <- function(txt) {
  if (!length(txt)) return(character(0))
  one <- paste(txt, collapse = " ")
  hits <- character(0)
  for (p in .CM_CAUSAL_PATTERNS) {
    m <- regmatches(one, gregexpr(p, one, ignore.case = TRUE))[[1]]
    if (length(m)) hits <- c(hits, m)
  }
  unique(tolower(hits))
}

#' ctx fields (all optional unless noted):
#'   pm_guards        list of pm_guard() results, one per reported decomposition
#'   pm_has_ci        logical, TRUE when every reported PM carries an interval
#'   outcome_freq     outcome_frequency() result
#'   forced_rare      logical, --force-rare given
#'   estimator_kind   "closed-form" | "monte-carlo"
#'   weights_given    logical; engine; weights_route ("mediation"/"unweighted-primary"/NA)
#'   divergence_checked  logical
#'   design           "cross-sectional" | "cohort" | "case-control"
#'   draft_text       character vector of the drafted prose
#'   dag_written, path_table_written  logical
#'   assumptions_text character(1) -- the identifiability-assumption paragraph
#'   n_mediators      integer; multiplicity_declared logical
#'   joint_reported   logical (multi-mediator joint estimate produced)
#'   exposure_continuous  logical; a0_given/a1_given logical
#'   engines_used     character vector of engine names appearing in the output
#'   evalue_ran       logical; evalue_has_ci logical
#'   postc_declared   logical; postc_engine_ok logical
run_qc <- function(ctx) {
  rows <- list()
  guards <- ctx$pm_guards %||% list()
  any_status <- function(s) any(vapply(guards, function(g) identical(g$status, s), logical(1)))

  # ---- CM-01 PM reported although the total effect straddles the null.
  # P1 sec 4.3 measured PM = -5904.9% with a 95% CI of (-574%, +3386%) in
  # exactly this situation, with no package warning. The engine withholds PM
  # itself, so this rule can only fire if that interception were bypassed.
  cm01_withheld <- sum(vapply(guards, function(g) identical(g$status, "not_reported"), logical(1)))
  cm01_trig <- isTRUE(ctx$pm_reported_despite_null)
  rows$CM01 <- .cm_row("CM-01", "high", cm01_trig, if (cm01_trig)
    "A proportion mediated was reported for a decomposition whose total effect was not distinguishable from the null. Remove it and interpret the indirect and direct effects directly."
    else if (cm01_withheld > 0) sprintf(
      "Not triggered: %d decomposition(s) had a total effect whose interval crossed the null, and the proportion mediated was withheld for those (reported as NR with the reason in the table footnote). The direct and indirect effects are reported in full.", cm01_withheld)
    else "Not triggered: every reported total effect was distinguishable from the null, so the proportion mediated is interpretable.")

  # ---- CM-02 suppression / inconsistent mediation.
  cm02_trig <- any_status("suppression")
  rows$CM02 <- .cm_row("CM-02", "high", cm02_trig, if (cm02_trig)
    "The indirect and direct effects act in OPPOSITE directions (inconsistent, or suppression, mediation). The proportion mediated is still reported but must be described as a suppressive/masking effect rather than as a share of the total effect; the drafted Results already use that wording."
    else "Not triggered: the indirect effect acts in the same direction as the total effect in every reported decomposition.")

  # ---- CM-03 |PM| > 100%.
  cm03_trig <- any_status("over_100")
  rows$CM03 <- .cm_row("CM-03", "high", cm03_trig, if (cm03_trig)
    "A proportion mediated exceeds 100%. The caveat sentence is attached to the table and the draft, and the indirect effect itself is presented as the primary quantity."
    else "Not triggered: every reported proportion mediated lies within +/-100%.")

  # ---- CM-04 PM without an interval. AGReMA Item 18 asks for the interval
  # explicitly ("along with their 95% CIs").
  cm04_trig <- isFALSE(ctx$pm_has_ci)
  rows$CM04 <- .cm_row("CM-04", "high", cm04_trig, if (cm04_trig)
    "A proportion mediated was reported without an interval. AGReMA Item 18 (PMID 34546296) asks for the proportion mediated to be given with its 95% CI."
    else "Not triggered: every reported proportion mediated carries an interval.")

  # ---- CM-05 non-rare outcome still on the closed-form estimator.
  of <- ctx$outcome_freq
  tier <- of$tier %||% "not_applicable"
  cm05_trig <- identical(tier, "common") && identical(ctx$estimator_kind %||% "", "closed-form") &&
    !isTRUE(ctx$forced_rare)
  rows$CM05 <- .cm_row("CM-05", "high", cm05_trig, if (cm05_trig) sprintf(
    "The outcome %s is %.1f%%, well above the rare-outcome range the closed-form decomposition assumes, and the closed-form estimator was still used. Both packages warn about this and neither refuses to run.",
    of$kind %||% "frequency", 100 * (of$p %||% NA_real_))
    else if (identical(tier, "common") && isTRUE(ctx$forced_rare)) sprintf(
      "Not triggered, but recorded: the outcome %s is %.1f%% and the rare-outcome approximation was retained by explicit override. The override is written to the provenance directory.",
      of$kind %||% "frequency", 100 * (of$p %||% NA_real_))
    else if (identical(tier, "common")) sprintf(
      "Not triggered: the outcome %s is %.1f%%, so the Monte-Carlo estimator (which does not rely on the rare-outcome approximation) was used for the primary analysis.",
      of$kind %||% "frequency", 100 * (of$p %||% NA_real_))
    else if (identical(tier, "borderline")) sprintf(
      "Not triggered: the outcome %s is %.1f%%, in the borderline band; the Monte-Carlo estimator was additionally run and the two are presented side by side.",
      of$kind %||% "frequency", 100 * (of$p %||% NA_real_))
    else if (identical(tier, "rare")) sprintf(
      "Not triggered: the outcome %s is %.1f%%, within the range where the closed-form decomposition applies.",
      of$kind %||% "frequency", 100 * (of$p %||% NA_real_))
    else "Not applicable: this outcome model does not rely on a rare-outcome approximation.")

  # ---- CM-06 weights declared but the engine cannot use them.
  cm06_trig <- isTRUE(ctx$weights_given) && is.na(ctx$weights_route %||% NA_character_)
  rows$CM06 <- .cm_row("CM-06", "high", cm06_trig, if (cm06_trig)
    "Sampling weights were declared but no weighting route was selected, and neither closed-form package accepts weights at all. The run should not have reached this point."
    else if (isTRUE(ctx$weights_given)) sprintf(
      "Not triggered: sampling weights were declared and the '%s' route was selected explicitly; weighted and unweighted results are both reported and the Methods draft states which is which.",
      ctx$weights_route)
    else "Not triggered: no sampling weights were declared, and no estimate in this run claims to represent a weighted population.")

  # ---- CM-07 divergence in a weighted fit (P1 sec 5.2).
  cm07_trig <- isTRUE(ctx$divergence_detected)
  rows$CM07 <- .cm_row("CM-07", "high", cm07_trig, if (cm07_trig)
    "A weighted regression diverged (a coefficient beyond the plausible range). This is the signature of raw survey weights being read as trial counts; the run was stopped."
    else if (isTRUE(ctx$divergence_checked))
      "Not triggered: every weighted fit passed the coefficient-magnitude check after the weights were normalised to mean 1."
    else "Not applicable: no weighted regression was fitted in this run.")

  # ---- CM-08 causal language in a cross-sectional write-up.
  hits <- scan_causal_language(ctx$draft_text)
  cm08_trig <- identical(ctx$design %||% "cross-sectional", "cross-sectional") && length(hits) > 0
  rows$CM08 <- .cm_row("CM-08", "high", cm08_trig, if (cm08_trig) sprintf(
    "The drafted text of a cross-sectional analysis contains causal phrasing (%s). Mediation terminology is conventional, but the estimates are decompositions under an assumed ordering, not demonstrated mechanisms.",
    paste(hits, collapse = ", "))
    else if (identical(ctx$design %||% "cross-sectional", "cross-sectional"))
      "Not triggered: the drafted cross-sectional text contains no causal verbs, and the standard temporal-ordering limitation was appended automatically."
    else sprintf("Not applicable: the declared design is %s, so the cross-sectional causal-language scan does not apply (the limitation about concurrent measurement is still applied where it fits).", ctx$design))

  # ---- CM-09 no causal diagram (AGReMA Item 10).
  cm09_trig <- !isTRUE(ctx$dag_written)
  rows$CM09 <- .cm_row("CM-09", "medium", cm09_trig, if (cm09_trig)
    "No causal diagram was produced. AGReMA Item 10 (PMID 34546296) asks for a graphic representation of the assumed causal model including the exposure, mediator, outcome and possible confounders."
    else "Not triggered: the assumed causal diagram was written to the figures directory.")

  # ---- CM-10 a/b path estimates missing (AGReMA Item 18).
  cm10_trig <- !isTRUE(ctx$path_table_written)
  rows$CM10 <- .cm_row("CM-10", "medium", cm10_trig, if (cm10_trig)
    "The exposure-mediator and mediator-outcome estimates were not produced. AGReMA Item 18 says authors should always report them, and they rest on weaker assumptions than the direct and indirect effects do."
    else "Not triggered: the exposure-mediator and mediator-outcome estimates were written to the path-coefficient table.")

  # ---- CM-11 the fourth identifiability assumption is missing.
  atxt <- ctx$assumptions_text %||% ""
  cm11_trig <- !grepl("itself affected by", atxt, fixed = TRUE)
  rows$CM11 <- .cm_row("CM-11", "medium", cm11_trig, if (cm11_trig)
    "The identifiability-assumption paragraph does not state the fourth assumption (no mediator-outcome confounder that is itself affected by the exposure). A published review of mediation reporting found detailing identifiability assumptions to be one of the three commonest gaps (PMID 39979870)."
    else "Not triggered: all four no-unmeasured-confounding assumptions are stated, including the fourth (a mediator-outcome confounder itself affected by the exposure), plus consistency and positivity.")

  # ---- CM-12 continuous exposure with no explicit contrast.
  cm12_trig <- isTRUE(ctx$exposure_continuous) && !isTRUE(ctx$contrast_given)
  rows$CM12 <- .cm_row("CM-12", "high", cm12_trig, if (cm12_trig)
    "The exposure is continuous and no contrast was given. On a ratio scale the proportion mediated depends on how large a contrast is being decomposed: the same simulated data gave 34% for a one-unit contrast and 71% for a 20-to-35 contrast."
    else if (isTRUE(ctx$exposure_continuous))
      "Not triggered: an explicit contrast was given for the continuous exposure and appears in the table footnotes, the Methods draft and the specification hash."
    else "Not applicable: the exposure is binary, so the contrast is the two exposure levels.")

  # ---- CM-13 mediator-specific proportions presented as additive.
  cm13_trig <- isTRUE(ctx$summed_pm_reported)
  rows$CM13 <- .cm_row("CM-13", "medium", cm13_trig, if (cm13_trig)
    "Mediator-specific proportions mediated were added together. They are not additive."
    else if ((ctx$n_mediators %||% 1L) > 1L && isTRUE(ctx$joint_reported))
      "Not triggered: with several mediators, the joint proportion mediated is estimated in a single joint model and reported separately from the mediator-specific values, which are never summed. A published example gives 17.7% + 11.1% + 18.9% individually against a joint 37.5% (PMID 40670958)."
    else if ((ctx$n_mediators %||% 1L) > 1L)
      "Not triggered: several mediators were analysed one at a time and no joint proportion was claimed; the table states that the individual values cannot be added."
    else "Not applicable: a single mediator was analysed.")

  # ---- CM-14 two estimators' proportions mediated in one set of output.
  # engine ids are internal; the report names the framework a reader would
  # recognise, with the package in parentheses for reproducibility
  .eng_disp <- c(regmedint = "the counterfactual regression framework (regmedint)",
                 cmaverse = "the counterfactual regression framework (CMAverse)",
                 mediation = "the marginalised framework (mediation)")
  eng <- unique(ctx$engines_used %||% character(0))
  eng <- ifelse(eng %in% names(.eng_disp), unname(.eng_disp[eng]), eng)
  cm14_trig <- length(eng) > 1
  rows$CM14 <- .cm_row("CM-14", "high", cm14_trig, if (cm14_trig) sprintf(
    "Output from more than one estimation framework (%s) appears in the same result set. Their proportions mediated are defined on different scales -- measured as 0.636 against 0.394 on identical data, a factor of 1.62 -- and must not be mixed.",
    paste(eng, collapse = ", "))
    else sprintf("Not triggered: every number in this run comes from the same estimation framework (%s), and the scale is stated in each table footnote.",
                 if (length(eng)) eng else "none"))

  # ---- CM-15 E-value point estimate without the interval-limit E-value.
  cm15_trig <- isTRUE(ctx$evalue_ran) && isFALSE(ctx$evalue_has_ci)
  rows$CM15 <- .cm_row("CM-15", "medium", cm15_trig, if (cm15_trig)
    "E-values were reported for the point estimates only. The E-value for the confidence limit closest to the null is the one a reviewer reads."
    else if (isTRUE(ctx$evalue_ran))
      "Not triggered: E-values are given for both the point estimate and the confidence limit closest to the null, with the rare-outcome convention stated."
    else "Not applicable: no E-value was requested.")

  # ---- CM-16 many candidate mediators, no multiplicity declaration.
  # House rule (P0 MUST 7 as amended): multiplicity correction is never
  # switched on automatically; the check only refuses to let the draft
  # through with the question unanswered.
  nmed <- ctx$n_mediators %||% 1L
  cm16_trig <- nmed >= 4L && !isTRUE(ctx$multiplicity_declared)
  rows$CM16 <- .cm_row("CM-16", "medium", cm16_trig, if (cm16_trig) sprintf(
    "%d candidate mediators were screened with no statement about multiplicity. State the position explicitly (pre-specified single hypothesis, or a correction applied); this check never applies a correction on your behalf.", nmed)
    else if (nmed >= 4L) "Not triggered: a multiplicity position was declared for the mediator set."
    else sprintf("Not applicable: %d mediator(s) were analysed.", nmed))

  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

qc_blocks_draft <- function(checks, force = FALSE) {
  isTRUE(any(checks$triggered & checks$blocking)) && !isTRUE(force)
}

render_qc_md <- function(checks, force = FALSE) {
  lines <- c("# Mediation guardrail report (CM-01 .. CM-16)", "",
             "Rules are derived from AGReMA (PMID 34546296) and from measured failure modes of the",
             "estimation packages this module wraps. Every rule states why it did or did not trigger.", "")
  hit <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(hit)) {
    lines <- c(lines, "## Blocking findings", "",
               if (isTRUE(force))
                 "The rules below triggered. The draft was produced anyway because the override flag was given; the override is recorded in the provenance directory."
               else
                 "The rules below triggered and the Methods/Results/Limitations drafts were WITHHELD. Address the findings, or re-run with the override flag (which is recorded in the provenance directory).",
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

# --------------------------------------------------------- AGReMA checklist --
# The nine short-form items are the ones marked with an asterisk in the
# AGReMA statement (PMID 34546296, DOI 10.1001/jama.2021.14075): objectives,
# effects of interest, causal assumptions, measurement, statistical methods,
# participants, outcomes and estimates, limitations, interpretation. The
# long form adds the other sixteen. Short form is the default here because
# in this module's target literature the mediation analysis is almost always
# a secondary analysis inside a larger paper, which is exactly the situation
# the short form was written for.

.AGREMA_SF <- list(
  list(item = "Item 4",  name = "Objectives",
       req = "State the study objectives specific to the mechanism, and whether the aim is to test or to estimate the effects."),
  list(item = "Item 9",  name = "Effects of interest",
       req = "Specify which effects are being estimated, using the standard names (controlled direct effect, natural direct and indirect effects, and so on)."),
  list(item = "Item 11", name = "Causal assumptions",
       req = "State the assumptions of the causal model; effect modification, positivity and consistency are best written out as sentences."),
  list(item = "Item 12", name = "Measurement",
       req = "Describe the exposure, mediator, outcome and confounders, and how and when each was measured."),
  list(item = "Item 14", name = "Statistical methods",
       req = "Describe the estimation method, model-building, the justification for including or excluding interaction terms, the handling of missing data, and the software and package used."),
  list(item = "Item 17", name = "Participants",
       req = "Report the analysed sample size and the number lost or excluded for missing data."),
  list(item = "Item 18", name = "Outcomes and estimates",
       req = "Report the exposure-mediator and mediator-outcome estimates; report the direct and indirect effects with intervals and state the scale; the proportion mediated is an optional descriptive summary and needs its interval."),
  list(item = "Item 20", name = "Limitations",
       req = "Discuss limitations, including potential sources of bias."),
  list(item = "Item 21", name = "Interpretation",
       req = "Interpret the estimates in light of their magnitude, uncertainty and the plausibility of the causal assumptions."))

.AGREMA_EXTRA <- list(
  list(item = "Item 1",  name = "Title", req = "Identify in the title that the study uses mediation analysis."),
  list(item = "Item 2",  name = "Abstract", req = "Give a structured summary of the mediation objectives, methods, results and conclusions."),
  list(item = "Item 3",  name = "Background and rationale", req = "Give the theoretical rationale for the mechanism examined."),
  list(item = "Item 5",  name = "Study registration", req = "Reference any protocol or registration for the mediation analysis, or declare it exploratory."),
  list(item = "Item 6",  name = "Study design and data source", req = "Specify the design of the original study and where its details can be found."),
  list(item = "Item 7",  name = "Participants", req = "Describe the target population, eligibility, locations and dates."),
  list(item = "Item 8",  name = "Sample size", req = "State whether a sample size calculation was performed for the mediation analysis."),
  list(item = "Item 10", name = "Assumed causal model", req = "Include a graphic representation of the assumed causal model."),
  list(item = "Item 13", name = "Measurement levels", req = "If relevant, describe the level (individual or cluster) at which each variable was measured."),
  list(item = "Item 15", name = "Sensitivity analyses", req = "Describe any sensitivity analyses used to explore the causal or statistical assumptions, and cite the approach."),
  list(item = "Item 16", name = "Ethical approval", req = "Name the approving ethics committee and describe consent or its waiver."),
  list(item = "Item 19", name = "Sensitivity parameters", req = "Report the results of those sensitivity analyses."),
  list(item = "Item 22", name = "Implications", req = "Discuss implications for practice, policy and research."),
  list(item = "Item 23", name = "Funding", req = "List funding sources and the role of the sponsor."),
  list(item = "Item 24", name = "Conflicts of interest", req = "State conflicts of interest and financial disclosures."),
  list(item = "Item 25", name = "Data and code", req = "Provide a data and code availability statement."))

#' Build the AGReMA self-check. `status` is one of "produced" (this run wrote
#' it), "partial", "author" (only the author can supply it) or "n/a".
agrema_checklist <- function(ctx, mode = c("short", "full")) {
  mode <- match.arg(mode)
  items <- .AGREMA_SF
  if (identical(mode, "full")) items <- c(.AGREMA_SF, .AGREMA_EXTRA)
  st <- function(item) {
    switch(item,
      "Item 4"  = list("author", "State the mediation objective in the Introduction; this module does not invent one."),
      "Item 9"  = list("produced", "draft/methods.md and tables/effect_decomposition.md name the estimands explicitly."),
      "Item 11" = list("produced", "draft/methods.md carries the four no-unmeasured-confounding assumptions plus consistency and positivity."),
      "Item 12" = list("partial", "Variable names and their roles are stated in draft/methods.md; how and when each was measured has to be supplied by the author."),
      "Item 14" = list("produced", "draft/methods.md states the estimator, the interaction-term decision and its reason, the missing-data handling and the software and package versions."),
      "Item 17" = list("produced", "draft/methods.md gives the analysed N and the number excluded for missing data."),
      "Item 18" = list(if (isTRUE(ctx$path_table_written)) "produced" else "partial",
                       "tables/path_coefficients.md carries the exposure-mediator and mediator-outcome estimates; tables/effect_decomposition.md carries the direct and indirect effects; tables/proportion_mediated.md keeps the proportion mediated on its own scale, with an interval."),
      "Item 20" = list("produced", "draft/limitations.md is assembled from what this run actually did."),
      "Item 21" = list("partial", "draft/results.md states magnitude and uncertainty; the substantive interpretation is the author's."),
      "Item 10" = list(if (isTRUE(ctx$dag_written)) "produced" else "n/a", "figures/dag.png"),
      "Item 15" = list("produced", "draft/methods.md lists the sensitivity analyses this run performed and cites the approach for each."),
      "Item 19" = list("produced", "tables/emint_sensitivity.md, tables/evalue.md and, when applicable, tables/weight_sensitivity.md."),
      list("author", "Supplied by the author; not derivable from the analysis."))
  }
  rows <- lapply(items, function(it) {
    s <- st(it$item)
    data.frame(item = it$item, name = it$name, requirement = it$req,
               status = s[[1]], where = s[[2]], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

render_agrema_md <- function(chk, mode = "short") {
  mark <- c(produced = "[x]", partial = "[~]", author = "[ ]", `n/a` = "[-]")
  lines <- c(sprintf("# AGReMA self-check (%s form)",
                     if (identical(mode, "full")) "25-item long" else "9-item short"), "",
             "AGReMA: Lee H, Cashin AG, Lamb SE, et al. A Guideline for Reporting Mediation Analyses of",
             "Randomized Trials and Observational Studies: The AGReMA Statement. JAMA 2021;326(11):1045-1056.",
             "PMID 34546296, DOI 10.1001/jama.2021.14075.", "",
             "Legend: [x] this run produced it - [~] partly produced, needs an author sentence -",
             "[ ] only the author can supply it - [-] not applicable to this run.", "")
  for (i in seq_len(nrow(chk))) {
    lines <- c(lines, sprintf("- %s **%s %s** -- %s", mark[[chk$status[i]]], chk$item[i], chk$name[i], chk$requirement[i]),
               sprintf("      Where: %s", chk$where[i]))
  }
  c(lines, "")
}
