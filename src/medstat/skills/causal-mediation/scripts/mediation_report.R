# mediation_report.R -- Methods / Results / Limitations prose and the two
# hand-drawn diagrams (assumed causal model, path diagram).
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# Two rules govern everything in this file.
#
# 1. Every sentence is assembled from what the run ACTUALLY did. There is no
#    "standard paragraph" that gets printed regardless: if no interaction
#    term was fitted, the interaction sentence says so and reports the
#    sensitivity comparison; if no weights were used, no sentence claims
#    population representativeness; if the estimator was the quasi-Bayesian
#    Monte Carlo default of the mediation package, the draft says
#    quasi-Bayesian Monte Carlo and not "bootstrap".
# 2. No raw column name, R function name or file name reaches the reader.
#    Display names come from --var-labels, falling back to a readable
#    de-underscored form of the column name. Package names DO appear, and
#    must: AGReMA Item 14 asks for the software and package to be named.

# --lang cn/both emits a COMPACT numerically-real summary, not a parallel
# translation. Every Chinese character below is a \uXXXX escape, so this file
# stays pure ASCII on disk as _shared/docs/CONVENTIONS.md rule 2 requires;
# the escapes were produced mechanically with utf8ToInt(), not typed by hand.
.MED_ZH <- list(
  lead1     = "\u672c\u5206\u6790\u91c7\u7528\u53cd\u4e8b\u5b9e\u6846\u67b6\u7684\u4e2d\u4ecb\u6548\u5e94\u5206\u89e3\uff0c\u66b4\u9732\u53d8\u91cf\u4e3a",
  mid_m     = "\uff0c\u4e2d\u4ecb\u53d8\u91cf\u4e3a",
  mid_y     = "\uff0c\u7ed3\u5c40\u53d8\u91cf\u4e3a",
  n_lead    = "\uff0c\u5206\u6790\u6837\u672c\u91cf\u0020\u004e\u003d",
  te        = "\u3002\u603b\u6548\u5e94\u4e3a",
  nde       = "\uff0c\u81ea\u7136\u76f4\u63a5\u6548\u5e94\u4e3a",
  nie       = "\uff0c\u81ea\u7136\u95f4\u63a5\u6548\u5e94\u4e3a",
  pm        = "\u3002\u4e2d\u4ecb\u6548\u5e94\u5360\u603b\u6548\u5e94\u7684\u6bd4\u4f8b\u4e3a",
  pm_nr     = "\u3002\u56e0\u603b\u6548\u5e94\u7684\u7f6e\u4fe1\u533a\u95f4\u8de8\u8d8a\u65e0\u6548\u503c\uff0c\u672c\u6b21\u4e0d\u62a5\u544a\u4e2d\u4ecb\u6bd4\u4f8b\u3002",
  pm_supp   = "\uff08\u4e3a\u6291\u5236\u6548\u5e94\uff0c\u95f4\u63a5\u6548\u5e94\u4e0e\u76f4\u63a5\u6548\u5e94\u65b9\u5411\u76f8\u53cd\uff09",
  emint_on  = "\u7ed3\u5c40\u6a21\u578b\u4e2d\u7eb3\u5165\u4e86\u66b4\u9732\u4e0e\u4e2d\u4ecb\u7684\u4ea4\u4e92\u9879\u3002",
  emint_off = "\u7ed3\u5c40\u6a21\u578b\u4e2d\u672a\u7eb3\u5165\u66b4\u9732\u4e0e\u4e2d\u4ecb\u7684\u4ea4\u4e92\u9879\u3002",
  cs        = "\u672c\u7814\u7a76\u4e3a\u6a2a\u65ad\u9762\u8bbe\u8ba1\uff0c\u65f6\u5e8f\u5148\u540e\u65e0\u6cd5\u9a8c\u8bc1\uff0c\u7ed3\u679c\u5e94\u89e3\u91ca\u4e3a\u5047\u5b9a\u56e0\u679c\u987a\u5e8f\u4e0b\u7684\u5173\u8054\u5206\u89e3\u3002",
  scope     = "\u672c\u6a21\u5757\u4ea7\u51fa\u7684\u4e2d\u6587\u4e3a\u7cbe\u7b80\u6458\u8981\uff0c\u5b8c\u6574\u82f1\u6587\u7a3f\u89c1\u4e0a\u6587\u3002",
  period    = "\u3002",
  comma     = "\uff0c",
  weighted  = "\u4f30\u8ba1\u5df2\u7eb3\u5165\u62bd\u6837\u6743\u91cd\uff08\u4ec5\u56de\u5f52\u6a21\u578b\u5c42\u9762\uff09\u3002")

.ci_pct_txt <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-9) sprintf("%d%%", as.integer(round(v))) else sprintf("%.4g%%", v)
}

.fmt_e <- function(est, lo, hi, digits = 2, alpha = 0.05) {
  sprintf("%.*f (%s CI %.*f, %.*f)", digits, est, .ci_pct_txt(alpha), digits, lo, digits, hi)
}

.fmt_pct <- function(x, digits = 1) sprintf("%.*f%%", digits, 100 * x)

.n_fmt <- function(n) formatC(as.integer(n), format = "d", big.mark = ",")
.plural <- function(n, one, many) if (isTRUE(as.integer(n) == 1L)) one else many

# ------------------------------------------------------------------ Methods --

#' res: the bundle assembled by run_mediation.R. Returns a character(1)
#' paragraph block (blank-line separated), every clause conditional on what
#' actually ran.
methods_en <- function(res) {
  L <- function(v) apply_var_labels(v, res$var_labels)
  ex <- L(res$exposure); ou <- L(res$outcome_var)
  meds <- L(res$mediators)
  p <- character(0)

  # framework + estimands
  eff_names <- paste0(
    if (res$interaction)
      "the total effect, the pure natural direct effect and the total natural indirect effect"
    else "the total effect, the natural direct effect and the natural indirect effect",
    if (isTRUE(res$has_cde)) ", and the controlled direct effect" else "")
  p <- c(p, sprintf(paste0("Mediation was analysed in the counterfactual framework, decomposing the association of %s ",
                           "with %s into %s through %s. %s"),
                    ex, ou, eff_names,
                    if (length(meds) == 1) meds else paste0("each of ", oxford_or(meds)),
                    sprintf("The mediator model was a %s regression and the outcome model a %s.",
                            .model_words(res$mreg), .model_words_y(res$yreg))))

  # contrast
  if (res$exposure_continuous) {
    p <- c(p, sprintf(paste0("Because %s is continuous, all effects are reported for a contrast of %s versus %s%s; ",
                             "%s, so the contrast is stated wherever an estimate appears."),
                      ex, .num(res$a1), .num(res$a0),
                      if (nzchar(res$contrast_desc %||% "")) sprintf(" (%s)", res$contrast_desc) else "",
                      if (isTRUE(res$scale$ratio))
                        "on a ratio scale the decomposition is not invariant to the size of the contrast"
                      else "the estimates below refer to that contrast and to no other"))
  }
  if (isTRUE(res$has_cde)) {
    p <- c(p, sprintf("The controlled direct effect was evaluated with %s fixed at %s%s.",
                      if (length(meds) == 1) meds else "each mediator", .num(res$m_cde_value[1]),
                      if (identical(res$m_cde_rule, "median")) " (its median in the analysed sample)"
                      else if (identical(res$m_cde_rule, "mean")) " (its mean in the analysed sample)" else ""))
  }

  # covariates + missing data
  if (length(res$covars)) {
    p <- c(p, sprintf("Both the mediator and the outcome model were adjusted for %s.",
                      oxford_and(L(res$covars))))
  } else {
    p <- c(p, "Neither the mediator nor the outcome model was adjusted for measured covariates.")
  }
  p <- c(p, sprintf("Analyses used the %s %s with complete data on every variable entering the models; %s of %s (%.1f%%) were excluded for missing data.",
                    .n_fmt(res$n_cc), .plural(res$n_cc, "participant", "participants"),
                    .n_fmt(res$n_dropped), .n_fmt(res$n_total),
                    100 * res$n_dropped / max(res$n_total, 1)))

  # interaction decision -- AGReMA Item 14 asks for the justification either way
  p <- c(p, res$emint_rationale)

  # scale / rare outcome -- only the closed-form route makes this
  # approximation, so only that route gets the sentence
  if (!is.na(res$outcome_freq$p) && isTRUE(res$closed_form_family)) {
    if (identical(res$outcome_freq$tier, "rare")) {
      p <- c(p, sprintf("The outcome %s was %.1f%%, so the odds ratio approximates the risk ratio and the closed-form decomposition is applicable.",
                        res$outcome_freq$kind, 100 * res$outcome_freq$p))
    } else if (identical(res$outcome_freq$tier, "borderline")) {
      p <- c(p, sprintf(paste0("The outcome %s was %.1f%%. Because that is at the edge of the range in which the closed-form ",
                               "decomposition's rare-outcome approximation holds, the analysis was repeated with a Monte-Carlo ",
                               "estimator that does not rely on it, and both sets of estimates are reported."),
                        res$outcome_freq$kind, 100 * res$outcome_freq$p))
    } else if (identical(res$outcome_freq$tier, "common")) {
      p <- c(p, if (res$forced_rare) sprintf(
        paste0("The outcome %s was %.1f%%, above the range in which the closed-form decomposition's rare-outcome ",
               "approximation holds; the closed-form estimator was retained by explicit choice and the estimates ",
               "should be read with that approximation in mind."),
        res$outcome_freq$kind, 100 * res$outcome_freq$p)
        else sprintf(
        paste0("The outcome %s was %.1f%%, above the range in which the closed-form decomposition's rare-outcome ",
               "approximation holds, so the primary estimates come from a Monte-Carlo estimator that does not ",
               "require it."),
        res$outcome_freq$kind, 100 * res$outcome_freq$p))
    }
  }
  p <- c(p, paste0(sprintf("Effects are reported as %ss.", res$scale$label),
                   if (!is.na(res$scale$note)) paste0(" ", res$scale$note) else ""))

  # estimator + inference
  p <- c(p, sprintf("Point estimates and %s confidence intervals were obtained with %s.",
                    .ci_pct_txt(res$alpha), res$estimator))
  if (isTRUE(res$cross_check$ran)) {
    p <- c(p, res$cross_check_sentence)
  } else if (!is.null(res$cross_check$reason) && !is.na(res$cross_check$reason)) {
    p <- c(p, sprintf("The independent re-computation used as an internal check was not available for this specification: %s",
                      res$cross_check$reason))
  }
  # the four-way decomposition (Table 9) is only produced by a second package
  # and, for a continuous exposure with an interaction term, has to switch to
  # a Monte-Carlo estimator that the tables above do not use -- the sentence
  # above is a claim about THIS run's estimator(s), and when more than one
  # ran it must enumerate them rather than describe only the primary one.
  if (isTRUE(res$four_way_requested) && !is.na(res$four_way_estimator %||% NA_character_) &&
      !identical(res$four_way_estimator, res$estimator)) {
    p <- c(p, sprintf(paste0("The four-way decomposition (Table 9) was estimated separately, with %s, because the ",
                             "estimator used for the tables above does not extend to that decomposition under this ",
                             "specification."), res$four_way_estimator))
  }

  # identifiability assumptions (AGReMA Item 11)
  p <- c(p, res$assumptions_text)

  # weighting
  if (!is.null(res$weight_statement)) p <- c(p, res$weight_statement)

  # multiple mediators
  if (length(res$mediators) > 1) {
    p <- c(p, paste0("Each mediator was first analysed on its own; a joint model containing all mediators simultaneously ",
                     "was then fitted to obtain the joint indirect effect and joint proportion mediated. Mediator-specific ",
                     "proportions are not additive and were never summed."))
  }

  # sensitivity menu, only what ran
  sens <- character(0)
  sens <- c(sens, "estimates with and without an exposure-mediator interaction term")
  if (isTRUE(res$evalue_ran)) sens <- c(sens, "E-values for unmeasured confounding, computed for both the point estimate and the confidence limit closest to the null")
  if (isTRUE(res$mediational_evalue_ran)) sens <- c(sens, "the mediational E-value of Smith and VanderWeele for unmeasured mediator-outcome confounding")
  if (!is.null(res$weight_sensitivity)) sens <- c(sens, "weighted and unweighted estimates side by side")
  if (!is.null(res$rare_sensitivity)) sens <- c(sens, "the closed-form and Monte-Carlo estimators side by side")
  if (isTRUE(res$legacy_ran)) sens <- c(sens, "the traditional causal-steps decomposition and a bootstrap test of the coefficient product, for comparability with the earlier literature")
  p <- c(p, sprintf("Sensitivity analyses comprised %s.", oxford_and(sens)))

  p <- c(p, res$software_statement)
  paste(p, collapse = "\n\n")
}

.model_words <- function(mreg) switch(mreg, linear = "linear", logistic = "logistic", mreg)
.model_words_y <- function(yreg) switch(yreg,
  linear = "linear regression", logistic = "logistic regression",
  loglinear = "log-binomial regression", poisson = "Poisson regression",
  negbin = "negative binomial regression", survCox = "Cox proportional hazards model",
  survAFT_exp = "exponential accelerated failure time model",
  survAFT_weibull = "Weibull accelerated failure time model", yreg)

.num <- function(x) if (!is.finite(x)) "NA" else if (abs(x - round(x)) < 1e-9) sprintf("%d", as.integer(round(x))) else sprintf("%.4g", x)

oxford_and <- function(v) {
  v <- v[nzchar(v)]
  if (!length(v)) return("")
  if (length(v) == 1) return(v[1])
  if (length(v) == 2) return(paste(v, collapse = " and "))
  paste0(paste(v[-length(v)], collapse = ", "), ", and ", v[length(v)])
}
oxford_or <- function(v) {
  v <- v[nzchar(v)]
  if (length(v) <= 1) return(paste(v, collapse = ""))
  if (length(v) == 2) return(paste(v, collapse = " and "))
  paste0(paste(v[-length(v)], collapse = ", "), ", and ", v[length(v)])
}

#' The four identifiability assumptions plus consistency and positivity.
#' AGReMA Item 11 asks for these as written statements; the fourth is the one
#' a published review of mediation reporting found most often missing.
assumptions_paragraph <- function(exposure, mediator, outcome, covars, postc_declared = FALSE) {
  base <- sprintf(paste0("Identification of the natural direct and indirect effects requires four ",
                         "no-unmeasured-confounding assumptions: (i) no unmeasured confounding of the %s-%s ",
                         "relationship; (ii) no unmeasured confounding of the %s-%s relationship; (iii) no ",
                         "unmeasured confounding of the %s-%s relationship; and (iv) no %s-%s confounder that ",
                         "is itself affected by %s."),
                  exposure, outcome, mediator, outcome, exposure, mediator,
                  mediator, outcome, exposure)
  addressed <- if (length(covars))
    sprintf(" Assumptions (i) to (iii) were addressed by adjusting for %s.", oxford_and(covars))
  else " No measured covariates were available to address assumptions (i) to (iii)."
  fourth <- if (isTRUE(postc_declared))
    sprintf(" An exposure-induced %s-%s confounder was declared, so assumption (iv) is violated by design and the estimator used here accounts for it explicitly rather than assuming it away.",
            mediator, outcome)
  else " Assumption (iv) cannot be verified with the available data and is assumed on subject-matter grounds."
  tail <- sprintf(paste0(" We further assume consistency (the observed outcome under the observed exposure and ",
                         "mediator equals the corresponding potential outcome) and positivity (every combination ",
                         "of %s and %s levels has non-zero probability within strata of the covariates)."),
                  exposure, mediator)
  paste0(base, addressed, fourth, tail)
}

#' The weaker pair the controlled direct effect needs.
cde_assumptions_sentence <- function(exposure, mediator, outcome) {
  sprintf(paste0("The controlled direct effect requires only assumptions (i) and (ii) -- no unmeasured confounding ",
                 "of the %s-%s and %s-%s relationships -- and is therefore reported as the more weakly identified ",
                 "companion to the natural effects."),
          exposure, outcome, mediator, outcome)
}

# ------------------------------------------------------------------ Results --

results_en <- function(res) {
  L <- function(v) apply_var_labels(v, res$var_labels)
  ex <- L(res$exposure); ou <- L(res$outcome_var)
  a <- res$alpha; d <- 2
  out <- character(0)
  for (i in seq_along(res$per_mediator)) {
    r <- res$per_mediator[[i]]
    mn <- L(r$mvar)
    p <- character(0)
    # a and b paths first (AGReMA Item 18)
    if (!is.null(r$path)) {
      pa <- r$path[r$path$path == "a", , drop = FALSE]
      pb <- r$path[r$path$path == "b", , drop = FALSE]
      if (nrow(pa) && nrow(pb)) {
        # "was associated with" is a claim of statistical distinguishability
        # from the null; a coefficient whose interval straddles 0 gets the
        # neutral phrasing instead (round-2 acceptance audit: the previous
        # wording stated a CI-crossing-zero coefficient as settled fact).
        a_verb <- .link_assoc_verb(pa$ci_low[1], pa$ci_high[1])
        b_verb <- .link_assoc_verb(pb$ci_low[1], pb$ci_high[1])
        # With an exposure x mediator interaction, b is evaluated at the
        # reference exposure level (a0), not at exposure = 0 by accident of
        # which term is the "main effect" -- see b_path_at() in
        # mediation_core.R. The conditioning value is stated here so the
        # number can never be quoted without it.
        b_cond <- if (isTRUE(res$interaction))
          sprintf(" (evaluated at %s = %s, the reference level of the exposure contrast)", ex, .num(res$a0))
        else ""
        p <- c(p, sprintf(paste0("%s %s %s (coefficient %s), and %s %s %s after adjustment for %s%s ",
                                 "(coefficient %s)."),
                          ex, a_verb, mn, .fmt_e(pa$estimate[1], pa$ci_low[1], pa$ci_high[1], 3, a),
                          mn, b_verb, ou, ex, b_cond, .fmt_e(pb$estimate[1], pb$ci_low[1], pb$ci_high[1], 3, a)))
      }
    }
    te <- eff_row(r, "te"); nde <- eff_row(r, res$direct_q); nie <- eff_row(r, res$indirect_q)
    nde_lab <- res$direct_label; nie_lab <- res$indirect_label
    p <- c(p, sprintf(paste0("The total effect of %s on %s was %s of %s, of which the %s (the part not explained by %s) ",
                             "was %s and the %s (the part explained by %s) was %s."),
                      ex, ou, .article(res$scale$label), .fmt_e(te$estimate, te$ci_low, te$ci_high, d, a),
                      nde_lab, mn, .fmt_e(nde$estimate, nde$ci_low, nde$ci_high, d, a),
                      nie_lab, mn, .fmt_e(nie$estimate, nie$ci_low, nie$ci_high, d, a)))
    cde <- eff_row(r, "cde")
    if (!is.null(cde) && is.finite(cde$estimate)) {
      p <- c(p, sprintf("The controlled direct effect, with %s held at %s, was %s.",
                        mn, .num(r$m_cde), .fmt_e(cde$estimate, cde$ci_low, cde$ci_high, d, a)))
    }
    g <- r$guard; pm <- eff_row(r, "pm")
    if (isTRUE(g$report)) {
      pm_txt <- sprintf("The proportion mediated was %s (%s CI %s to %s)",
                        .fmt_pct(pm$estimate), .ci_pct_txt(a), .fmt_pct(pm$ci_low), .fmt_pct(pm$ci_high))
      if (identical(g$status, "suppression")) {
        p <- c(p, sprintf(paste0("%s did not transmit the association but acted in the opposite direction to the direct ",
                                 "effect: the indirect effect was %s while the direct effect was %s, so the direct effect ",
                                 "of %s on %s was masked by %s. %s, and is reported as a suppressive rather than a ",
                                 "mediating contribution."),
                          mn, .fmt_e(nie$estimate, nie$ci_low, nie$ci_high, d, a),
                          .fmt_e(nde$estimate, nde$ci_low, nde$ci_high, d, a), ex, ou, mn, pm_txt))
      } else if (identical(g$status, "over_100")) {
        p <- c(p, sprintf("%s. A value beyond 100%% indicates that the direct and indirect effects act in opposite directions or that the total effect is imprecisely estimated, so the indirect effect itself is the quantity to interpret.",
                          pm_txt))
      } else {
        p <- c(p, sprintf("%s.", pm_txt))
      }
    } else {
      p <- c(p, sprintf(paste0("The proportion mediated is not reported for %s because the total effect was not ",
                               "statistically distinguishable from the null; the direct and indirect effects above ",
                               "are the quantities to interpret."), mn))
    }
    out <- c(out, paste(p, collapse = " "))
  }

  if (!is.null(res$joint)) {
    jr <- res$joint
    jte <- eff_row(jr, "te"); jnie <- eff_row(jr, res$indirect_q); jpm <- eff_row(jr, "pm")
    txt <- sprintf(paste0("With %s entered jointly, the joint indirect effect was %s against a total effect of %s"),
                   oxford_and(L(res$mediators)),
                   .fmt_e(jnie$estimate, jnie$ci_low, jnie$ci_high, d, a),
                   .fmt_e(jte$estimate, jte$ci_low, jte$ci_high, d, a))
    if (isTRUE(jr$guard$report)) {
      txt <- paste0(txt, sprintf(", a joint proportion mediated of %s (%s CI %s to %s)",
                                 .fmt_pct(jpm$estimate), .ci_pct_txt(a),
                                 .fmt_pct(jpm$ci_low), .fmt_pct(jpm$ci_high)))
    }
    txt <- paste0(txt, ". The joint value is estimated in a single model and is not the sum of the mediator-specific values.")
    out <- c(out, txt)
  }

  if (!is.null(res$evalue) && nrow(res$evalue)) {
    e_nie <- res$evalue[res$evalue$quantity == "tnie", , drop = FALSE]
    if (nrow(e_nie) && is.finite(e_nie$evalue_point[1])) {
      strongest <- res$strongest_covariate
      s2 <- if (!is.null(strongest)) sprintf(" For comparison, the strongest measured covariate in the outcome model, %s, had %s of %.2f.",
                                             L(strongest$name), .article(res$scale$label), strongest$ratio) else ""
      out <- c(out, sprintf(paste0("An unmeasured confounder would need to be associated with both %s and %s by a risk ",
                                   "ratio of at least %.2f, above and beyond the measured covariates, to explain away the ",
                                   "indirect effect, and at least %.2f to move its confidence limit to the null.%s"),
                            L(res$mediators[1]), ou, e_nie$evalue_point[1], e_nie$evalue_ci[1], s2))
    }
  }
  paste(out, collapse = "\n\n")
}

.article <- function(w) if (grepl("^[aeiou]", w, ignore.case = TRUE)) paste0("an ", w) else paste0("a ", w)

#' Path coefficients (a, b, c') are always on each model's own link scale
#' (untransformed), so the null value is always 0 regardless of the outcome
#' model's effect scale -- unlike the ratio-scale TE/NDE/NIE/CDE quantities,
#' whose null is 1. Returns the verb phrase for a sentence stating whether the
#' exposure/mediator "was associated with" the next variable in the chain;
#' a coefficient whose interval straddles 0 gets neutral phrasing instead of
#' an assertion of statistical distinguishability it does not have.
.link_assoc_verb <- function(lo, hi) {
  if (is.finite(lo) && is.finite(hi) && (lo <= 0 && hi >= 0)) "was not clearly associated with" else "was associated with"
}

# -------------------------------------------------------------- Limitations --

limitations_en <- function(res) {
  L <- function(v) apply_var_labels(v, res$var_labels)
  ex <- L(res$exposure); ou <- L(res$outcome_var); mn <- oxford_and(L(res$mediators))
  p <- character(0)
  if (identical(res$design, "cross-sectional")) {
    p <- c(p, paste0("Because the exposure, mediator, and outcome were measured at the same time point in this ",
                     "cross-sectional design, the temporal ordering required by the mediation model could not be ",
                     "empirically verified, and reverse causation cannot be excluded. The direct and indirect ",
                     "effects reported here should therefore be interpreted as associations decomposed under an ",
                     "assumed causal ordering rather than as established mechanisms; longitudinal studies are ",
                     "needed to confirm these findings."))
  } else if (isTRUE(res$outcome_prospective_mediator_concurrent)) {
    p <- c(p, sprintf(paste0("Although %s was ascertained prospectively, %s and %s were measured concurrently at the ",
                             "baseline examination; the assumption that %s temporally follows %s therefore rests on ",
                             "subject-matter knowledge rather than on the study design."),
                      ou, ex, mn, mn, ex))
  }
  p <- c(p, sprintf(paste0("The estimates rest on four no-unmeasured-confounding assumptions. The fourth -- that no ",
                           "confounder of the %s-%s relationship is itself affected by %s -- cannot be assessed with ",
                           "these data%s."),
                    mn, ou, ex,
                    if (isTRUE(res$evalue_ran)) ", and the E-values reported above quantify how strong an unmeasured confounder would have to be" else ""))
  p <- c(p, sprintf(paste0("Measurement error in %s would bias the decomposition in an unpredictable direction; the ",
                           "indirect effect is attenuated when the mediator is measured with error, which tends to ",
                           "understate the proportion mediated."), mn))
  if (!is.null(res$weight_limitation)) p <- c(p, res$weight_limitation)
  if (length(res$mediators) > 1) {
    p <- c(p, paste0("The mediators examined here are not exhaustive and may themselves be causally ordered; the ",
                     "joint decomposition treats them as a block and does not identify path-specific effects ",
                     "through individual mediators in the presence of mediator-mediator causation."))
  }
  if (identical(res$outcome_freq$tier, "common") && isTRUE(res$forced_rare)) {
    p <- c(p, sprintf(paste0("The outcome occurred in %.1f%% of participants, so the rare-outcome approximation used by ",
                             "the closed-form decomposition is not strictly satisfied and the ratio measures reported ",
                             "here should be read as approximations."), 100 * res$outcome_freq$p))
  }
  paste(p, collapse = "\n\n")
}

# ------------------------------------------------------------- figure legend --

legend_en <- function(res) {
  L <- function(v) apply_var_labels(v, res$var_labels)
  sprintf(paste0("Indirect effect of %s on %s through each candidate mediator, expressed as %ss with %s confidence ",
                 "intervals. Each row is a separate model containing that mediator alone%s. The proportion mediated ",
                 "shown alongside each row is specific to that mediator and cannot be added across rows.%s"),
          L(res$exposure), L(res$outcome_var), res$scale$label, .ci_pct_txt(res$alpha),
          if (length(res$covars)) sprintf(", adjusted for %s", oxford_and(L(res$covars))) else "",
          if (res$exposure_continuous) sprintf(" Effects correspond to a contrast of %s versus %s in %s.",
                                               .num(res$a1), .num(res$a0), L(res$exposure)) else "")
}

dag_legend_en <- function(res) {
  L <- function(v) apply_var_labels(v, res$var_labels)
  sprintf(paste0("Assumed causal model. %s is the exposure, %s the %s and %s the outcome. %s Solid arrows ",
                 "are the relationships the decomposition assumes; the dashed arrow marks the exposure-mediator ",
                 "interaction %s in the outcome model. Unmeasured confounding of any of the three relationships, and ",
                 "any mediator-outcome confounder itself affected by the exposure, would invalidate the natural ",
                 "direct and indirect effects."),
          L(res$exposure), oxford_and(L(res$mediators)),
          .plural(length(res$mediators), "mediator", "mediators"), L(res$outcome_var),
          if (length(res$covars)) sprintf("Measured covariates adjusted for in both models: %s.", oxford_and(L(res$covars)))
          else "No measured covariates were adjusted for.",
          if (res$interaction) "included" else "omitted")
}

#' Legend for the path diagram (P1 sec 10: the path diagram's own legend must
#' carry the a/b/c' abbreviation list, the same requirement the DAG legend
#' already satisfies above). `r` is the per_mediator entry the diagram was
#' drawn for (primary$path supplies the a/b/c-prime figure).
path_legend_en <- function(res, r) {
  L <- function(v) apply_var_labels(v, res$var_labels)
  b_cond <- if (isTRUE(res$interaction))
    sprintf(paste0(" Because the outcome model includes an exposure x mediator interaction term, b is evaluated ",
                   "at %s = %s, the reference level of the exposure contrast (Table 3); it is not the mediator's ",
                   "effect at every exposure level."), L(res$exposure), .num(res$a0))
  else ""
  sprintf(paste0("Path diagram for %s -> %s -> %s. a, the exposure-mediator coefficient; b, the mediator-outcome ",
                 "coefficient adjusted for the exposure; c', the exposure-outcome coefficient adjusted for the ",
                 "mediator. Coefficients are on each model's own link scale (untransformed), not the %s scale used ",
                 "for the total, direct and indirect effects elsewhere in this report.%s"),
          L(res$exposure), L(r$mvar), L(res$outcome_var), res$scale$label, b_cond)
}

# --------------------------------------------------------- Chinese summary ---

results_cn <- function(res) {
  Z <- .MED_ZH
  L <- function(v) apply_var_labels(v, res$var_labels)
  r <- res$per_mediator[[1]]
  te <- eff_row(r, "te"); nde <- eff_row(r, res$direct_q); nie <- eff_row(r, res$indirect_q)
  pm <- eff_row(r, "pm"); a <- res$alpha
  s <- paste0(Z$lead1, L(res$exposure), Z$mid_m, oxford_and(L(res$mediators)), Z$mid_y,
              L(res$outcome_var), Z$n_lead, res$n_cc,
              Z$te, .fmt_e(te$estimate, te$ci_low, te$ci_high, 2, a),
              Z$nde, .fmt_e(nde$estimate, nde$ci_low, nde$ci_high, 2, a),
              Z$nie, .fmt_e(nie$estimate, nie$ci_low, nie$ci_high, 2, a))
  s <- if (isTRUE(r$guard$report))
    paste0(s, Z$pm, .fmt_pct(pm$estimate), " (", .ci_pct_txt(a), " CI ", .fmt_pct(pm$ci_low), ", ",
           .fmt_pct(pm$ci_high), ")", if (identical(r$guard$status, "suppression")) Z$pm_supp else "", Z$period)
  else paste0(s, Z$pm_nr)
  s <- paste0(s, if (res$interaction) Z$emint_on else Z$emint_off)
  if (!is.null(res$weight_statement)) s <- paste0(s, Z$weighted)
  if (identical(res$design, "cross-sectional")) s <- paste0(s, Z$cs)
  paste0(s, Z$scope)
}

# ------------------------------------------------------------------ figures --

.node <- function(x, y, label, fill, w = 1.15, h = 0.44) {
  data.frame(x = x, y = y, label = label, fill = fill, w = w, h = h, stringsAsFactors = FALSE)
}

#' Wrap a value onto several lines (`strwrap`) with an optional prefix line,
#' so a long variable label does not become one long line that overruns a
#' fixed-width node box (round-2 acceptance audit F-audit-04: an ordinary
#' label such as "C-reactive protein (log-transformed)" ran past both edges
#' of the mediator tile because nothing wrapped it).
.wrap_body <- function(prefix, value, width = 18) {
  body <- paste(strwrap(as.character(value), width = width), collapse = "\n")
  if (nzchar(prefix)) paste0(prefix, "\n", body) else body
}

#' A node box sized to the label actually placed in it, rather than a fixed
#' constant. Width/height are heuristics (no graphics device is guaranteed to
#' be open when this runs, so `strwidth()` is not available) calibrated
#' against the box sizes this file used before autosizing existed, padded
#' generously so a longer-than-typical label still clears the edges.
.autonode <- function(x, y, label, fill, min_w = 1.15, min_h = 0.44) {
  lines <- strsplit(label, "\n", fixed = TRUE)[[1]]
  n <- max(1L, length(lines))
  maxc <- if (length(lines)) max(nchar(lines)) else 0L
  data.frame(x = x, y = y, label = label, fill = fill,
             w = max(min_w, maxc * 0.055 + 0.32), h = max(min_h, 0.16 + n * 0.20),
             stringsAsFactors = FALSE)
}

#' Point on the boundary of a rectangle (centred at bx,by; half-width hw;
#' half-height hh), along the straight line from that centre toward (fx,fy),
#' optionally pushed outward by `pad`. Used to compute where an arrow
#' entering or leaving a node box should actually stop, instead of a
#' hand-guessed coordinate that may land inside the box.
#'
#' F-audit-04 (round-2 acceptance audit): the three main-path arrows
#' (exposure->mediator, mediator->outcome, exposure->outcome) previously
#' ended at hard-coded points WELL INSIDE their target boxes; geom_tile was
#' then drawn on top of geom_segment, so the arrowhead sitting inside the box
#' was painted over and invisible -- a "directed" graph with no visible
#' direction on its three main edges. Endpoints are now derived from the
#' actual node geometry (which also makes them track the autosized boxes
#' above), and the node tiles are drawn BEFORE the segments as a second,
#' independent safeguard against the same failure mode.
.clip_to_box <- function(bx, by, hw, hh, fx, fy, pad = 0) {
  dx <- fx - bx; dy <- fy - by
  if (dx == 0 && dy == 0) return(c(bx, by))
  hw <- hw + pad; hh <- hh + pad
  tx <- if (dx != 0) hw / abs(dx) else Inf
  ty <- if (dy != 0) hh / abs(dy) else Inf
  t <- min(tx, ty, 1)
  c(bx + dx * t, by + dy * t)
}

#' One row of geom_segment data: from `from`'s edge (facing `to`) to `to`'s
#' edge (facing `from`, padded outward so the arrowhead clears the tile).
.node_edge <- function(from, to, pad = 0.045) {
  s <- .clip_to_box(from$x, from$y, from$w / 2, from$h / 2, to$x, to$y)
  e <- .clip_to_box(to$x, to$y, to$w / 2, to$h / 2, from$x, from$y, pad = pad)
  data.frame(x = s[1], y = s[2], xend = e[1], yend = e[2])
}

#' Assumed causal model (AGReMA Item 10). Drawn here rather than delegated to
#' a DAG package so that the figure matches the rest of the suite's styling
#' and so that "which variables were actually adjusted for" is annotated,
#' which is the part of Item 10 a generic DAG drawing does not cover.
draw_dag <- function(res, path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(NULL)
  L <- function(v) apply_var_labels(v, res$var_labels)
  n_exp <- .autonode(0, 0, .wrap_body("Exposure", L(res$exposure)), "#DCE9F5")
  n_med <- .autonode(2, 1.15, .wrap_body("Mediator", paste(L(res$mediators), collapse = ", ")), "#E4F0DC")
  n_out <- .autonode(4, 0, .wrap_body("Outcome", L(res$outcome_var)), "#F7E2DC")
  cov_lab <- if (length(res$covars))
    sprintf("Measured confounders (adjusted)\n%s", paste(strwrap(paste(L(res$covars), collapse = ", "), 44), collapse = "\n"))
  else "No measured confounders adjusted for"
  caption_cov_lab <- cov_lab
  if (exists("ms_content_p1_active",mode="function") && ms_content_p1_active() && !length(res$covars)) cov_lab <- "Confounders: none"
  n_conf <- .node(2, -1.35, cov_lab, "#F0F0F0", w = 2.6,
                  h = 0.34 + 0.18 * length(strsplit(cov_lab, "\n")[[1]]))
  nodes <- rbind(n_exp, n_med, n_out, n_conf)
  if (isTRUE(res$postc_declared)) {
    nodes <- rbind(nodes, .node(3.1, 1.9, "Exposure-induced\nmediator-outcome confounder", "#FDF3D0", w = 1.9))
  }
  em <- .node_edge(n_exp, n_med); mo <- .node_edge(n_med, n_out); eo <- .node_edge(n_exp, n_out)
  ce <- .node_edge(n_conf, n_exp); cm <- .node_edge(n_conf, n_med); co <- .node_edge(n_conf, n_out)
  seg <- rbind(em, mo, eo, ce, cm, co)
  seg$kind <- c("path", "path", "path", "conf", "conf", "conf")
  # The interaction annotation sits just below the mediator box's own bottom
  # edge, not a fixed y -- the box now grows with the mediator label (see
  # .autonode()), and a fixed position would land the label inside a tall
  # mediator box instead of clear of it.
  int_y <- n_med$y - n_med$h / 2 - 0.12
  int <- data.frame(x = 1.05, y = int_y, xend = 2.95, yend = int_y)
  g <- ggplot2::ggplot() +
    # Tiles are drawn BEFORE segments (see .clip_to_box()'s note above): the
    # opaque node boxes are painted first, then the arrows on top of them, so
    # an arrowhead is never hidden regardless of exactly where the clipped
    # endpoint lands.
    ggplot2::geom_tile(data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, width = .data$w, height = .data$h),
      fill = nodes$fill, colour = "grey30", linewidth = 0.3) +
    ggplot2::geom_segment(data = seg,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend, linetype = .data$kind),
      arrow = ggplot2::arrow(length = ggplot2::unit(2.4, "mm"), type = "closed"),
      colour = "grey25", linewidth = 0.4, show.legend = FALSE) +
    ggplot2::scale_linetype_manual(values = c(path = "solid", conf = "solid")) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label), size = 2.9) +
    ggplot2::coord_cartesian(xlim = c(-1.1, 5.1), ylim = c(-2.4, 2.6)) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::labs(title = "Assumed causal model",
                  subtitle = sprintf("Exposure-mediator interaction %s in the outcome model",
                                     if (res$interaction) "included" else "omitted"))
  if (res$interaction) {
    g <- g + ggplot2::geom_segment(data = int,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      linetype = "dashed", colour = "grey45", linewidth = 0.35) +
      ggplot2::annotate("text", x = 2, y = int_y + 0.12, label = "exposure x mediator", size = 2.5, colour = "grey35")
  }
  attr(g,"content_caption_details") <- c(caption_cov_lab, sprintf("Exposure-mediator interaction %s in the outcome model", if(res$interaction) "included" else "omitted"))
  if (!is.null(path)) (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 6.6, height = 4.4, dpi = 300)
  # invisible: a top-level try(draw_dag(...)) in Rscript would otherwise auto-print
  # the ggplot and open the default device, leaking Rplots.pdf into the cwd.
  invisible(g)
}

#' Classic path diagram with the a, b and c-prime coefficients on the arrows.
draw_path_diagram <- function(res, r, path = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || is.null(r$path)) return(NULL)
  L <- function(v) apply_var_labels(v, res$var_labels)
  gv <- function(id) {
    row <- r$path[r$path$path == id, , drop = FALSE]
    if (!nrow(row)) return(NA_real_)
    row$estimate[1]
  }
  n_exp <- .autonode(0, 0, .wrap_body("", L(res$exposure), width = 16), "#DCE9F5")
  n_med <- .autonode(2, 1.1, .wrap_body("", L(r$mvar), width = 16), "#E4F0DC")
  n_out <- .autonode(4, 0, .wrap_body("", L(res$outcome_var), width = 16), "#F7E2DC")
  nodes <- rbind(n_exp, n_med, n_out)
  # Same node-boundary clipping as draw_dag() (F-audit-04's fix applies here
  # too: the original hard-coded endpoints also landed inside the boxes).
  em <- .node_edge(n_exp, n_med); mo <- .node_edge(n_med, n_out); eo <- .node_edge(n_exp, n_out)
  seg <- rbind(em, mo, eo)
  labs <- data.frame(
    x = c(mean(c(em$x, em$xend)) + 0.05, mean(c(mo$x, mo$xend)) + 0.05, mean(c(eo$x, eo$xend))),
    y = c(mean(c(em$y, em$yend)) + 0.12, mean(c(mo$y, mo$yend)) + 0.12, mean(c(eo$y, eo$yend)) - 0.17),
    label = c(sprintf("a = %.3f", gv("a")), sprintf("b = %.3f", gv("b")),
              sprintf("c' = %.3f", gv("c_prime"))), stringsAsFactors = FALSE)
  # F-audit-05: the previous subtitle was one 148-character line rendered
  # into a 6.6-inch-wide device and was clipped mid-word at the right edge.
  # strwrap() keeps it inside the canvas regardless of label lengths above.
  subtitle_raw <- if (isTRUE(res$interaction))
    "a, exposure-mediator coefficient; b, mediator-outcome coefficient (evaluated at the reference exposure level -- see the figure legend); c', exposure-outcome coefficient adjusted for the mediator"
  else "a, exposure-mediator coefficient; b, mediator-outcome coefficient adjusted for the exposure; c', exposure-outcome coefficient adjusted for the mediator"
  subtitle_txt <- paste(strwrap(subtitle_raw, width = 72), collapse = "\n")
  g <- ggplot2::ggplot() +
    ggplot2::geom_tile(data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, width = .data$w, height = .data$h),
      fill = nodes$fill, colour = "grey30", linewidth = 0.3) +
    ggplot2::geom_segment(data = seg,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      arrow = ggplot2::arrow(length = ggplot2::unit(2.4, "mm"), type = "closed"),
      colour = "grey25", linewidth = 0.4) +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label), size = 3.1) +
    ggplot2::geom_text(data = labs, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label), size = 2.9, colour = "grey20") +
    ggplot2::coord_cartesian(xlim = c(-0.9, 4.9), ylim = c(-0.9, 1.8)) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::labs(title = sprintf("Path diagram: %s -> %s -> %s", L(res$exposure), L(r$mvar), L(res$outcome_var)),
                  subtitle = subtitle_txt)
  if (!is.null(path)) (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 6.6, height = 3.4, dpi = 300)
  invisible(g)
}
