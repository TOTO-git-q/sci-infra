# assoc_core.R -- core statistical engine for assoc-workflow. ASCII only on
# purpose (Windows R under a GBK locale mangles UTF-8 source; see
# _shared/docs/CONVENTIONS.md rule 2).
#
# Implements research/phase2/P0-assoc-workflow.md: a shared Model-3
# complete-case set for a progressive Model 1/2/3 adjustment sequence,
# weighted quantile grouping with a group-median P for trend, a subgroup
# forest table with a design-based joint interaction test, an E-value and
# sensitivity-scenario menu, and an RCS hand-off command builder.
#
# This file assumes _shared/scripts/survey_design.R and effect_table.R have
# already been source()'d by the caller (run_assoc.R does this once, in that
# order, before sourcing this file) -- it does not source them itself so it
# stays testable/sourceable on its own for anyone who already has those two
# loaded under a different working directory convention.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

csv_list <- function(v) {
  if (is.null(v) || !nzchar(v)) return(character(0))
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}

.ac_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)

# ---- WP-N10: delayed entry (left truncation) --------------------------------
#' The ONE place the Cox left-hand side is built. With no entry column it is
#' character-for-character the inline sprintf() it replaced, so every legacy
#' fit is unchanged. The entry column rides along as the attribute "entry" of
#' time_var (attached once by run_assoc.R through .ac_with_entry()), so it
#' reaches every Model 1/2/3 fit, quantile and trend fit, subgroup stratum,
#' interaction test and sensitivity refit through the time_var argument those
#' functions already pass down, without any signature change.
.ac_surv_lhs <- function(time_var, outcome_var) {
  ent <- attr(time_var, "entry", exact = TRUE)
  if (is.null(ent)) sprintf("survival::Surv(%s, %s)", time_var, outcome_var)
  else sprintf("survival::Surv(%s, %s, %s)", ent, time_var, outcome_var)
}

.ac_with_entry <- function(time_var, entry_var) {
  if (is.null(time_var) || is.null(entry_var)) return(time_var)
  attr(time_var, "entry") <- entry_var
  time_var
}

#' apply_var_labels(): map raw data-frame column names to reader-facing
#' display names, falling back to the raw name for anything not in the map
#' (so an unlabelled column never disappears or errors, it just prints its
#' machine name same as before --labels existed). `var_labels` is a named
#' character vector (name = raw column name, value = display label) built
#' by run_assoc.R's --labels/--labels-file parsing -- same shape and CLI
#' convention as baseline-table's --labels (see run_table1.R's
#' parse_kv_list()), so a user who already knows that convention gets it
#' here unchanged. NULL/empty `var_labels` is a no-op, so every call site
#' below is safe to use unconditionally regardless of whether --labels was
#' given.
#'
#' Deliberately NOT applied to level/category VALUES (e.g. a factor level
#' like "Male" or "Q2") -- those are data content a reader already
#' understands, not the machine column-name problem this exists to fix
#' (acceptance report blocker: raw column names like "agegrp"/"pir"/"egfr"
#' appearing verbatim in Methods/Results/figure text/table columns, with no
#' way for a user to fix it).
apply_var_labels <- function(x, var_labels) {
  if (is.null(var_labels) || !length(var_labels) || !length(x)) return(x)
  x <- as.character(x)
  hit <- !is.na(x) & x %in% names(var_labels)
  x[hit] <- unname(var_labels[x[hit]])
  x
}

# =========================================================== 1. nesting ====

#' Model 2's covariate set must be a subset of Model 3's -- P0-assoc-workflow.md
#' sec 1.1: "Model 2 subset-of Model 3 (protocol requires this because the
#' three tiers must be a progressive sequence, not three independent
#' specifications)."
check_model_nesting <- function(model2, model3) {
  bad <- setdiff(model2, model3)
  if (length(bad)) {
    .ac_stop("MS_MODEL_NOT_NESTED", sprintf(
      "Model 2 covariate(s) not present in Model 3: %s. Model 2 must be a subset of Model 3 (P0-assoc-workflow.md sec 1.1) -- Model 1/2/3 are a progressive adjustment sequence, not three independent specifications.",
      paste(bad, collapse = ", ")))
  }
  invisible(TRUE)
}

# ========================================================== 2. data prep ===

#' Build the ONE analysis set every model in this run shares: the Model-3
#' complete-case set (P0-assoc-workflow.md sec 1.2, the module's
#' highest-priority MUST rule -- Model 1/2/3 must fit on identical N).
#'
#' Mirrors rcs_core.R's convention: any --weights at all routes through the
#' survey package (build_design()/safe_domain(), never a hand-filtered data
#' frame -- P0 sec 1.2's "decisive experiment" shows filter-then-svydesign()
#' can silently halve a standard error on a lonely-PSU stratum). Without
#' --weights this degrades to a plain complete.cases() subset, matching
#' rcs_core.R's fit_rcs() and avoiding survey-package sandwich variance on an
#' analysis nobody declared as weighted.
prep_analysis <- function(data, complete_vars, weights = NULL, svy_strata = NULL,
                           svy_psu = NULL, svy_nest = TRUE) {
  needed <- unique(complete_vars)
  needed <- needed[!is.na(needed) & nzchar(needed)]
  miss <- setdiff(needed, names(data))
  if (length(miss)) .ac_stop("MS_MISSING_COLUMNS", paste(miss, collapse = ", "))

  use_survey <- !is.null(weights)
  if (use_survey) {
    des_full <- build_design(data, weights = weights, svy_strata = svy_strata,
                             svy_psu = svy_psu, svy_nest = svy_nest)
    des_cc <- safe_domain(des_full, complete_vars = needed,
                          label = "Model 3 complete-case set (exposure + outcome [+ time] + Model 3 covariates)")
    list(mode = "survey", design = des_cc, design_full = des_full,
        data_cc = des_cc$variables, n_total = nrow(data),
        n_cc = attr(des_cc, "ms_domain_n_kept"),
        n_dropped = attr(des_cc, "ms_domain_n_dropped"), needed = needed)
  } else {
    cc <- stats::complete.cases(data[, needed, drop = FALSE])
    list(mode = "plain", design = NULL, data_cc = data[cc, , drop = FALSE],
        n_total = nrow(data), n_cc = sum(cc), n_dropped = sum(!cc), needed = needed)
  }
}

#' A "domain" of prep$data_cc/design, reached the same safe way regardless of
#' mode (subset() under a design; a plain data.frame filter otherwise, which
#' is fine off a design because there is no PSU/stratum bookkeeping to lose).
#' expr is a string evaluated against the row data (design$variables or the
#' plain data.frame) -- same semantics as survey_design.R::safe_domain()'s
#' expr argument for the survey branch.
prep_subset <- function(prep, expr, label = NULL) {
  if (prep$mode == "survey") {
    sub <- safe_domain(prep$design, expr = expr, label = label %||% expr)
    list(mode = "survey", design = sub, data_cc = sub$variables,
        n_cc = attr(sub, "ms_domain_n_kept"))
  } else {
    keep <- eval(parse(text = expr), envir = prep$data_cc, enclos = parent.frame())
    keep[is.na(keep)] <- FALSE
    d <- prep$data_cc[keep, , drop = FALSE]
    list(mode = "plain", design = NULL, data_cc = d, n_cc = nrow(d))
  }
}

.design_df <- function(prep) {
  if (prep$mode == "survey") tryCatch(survey::degf(prep$design), error = function(e) NA_real_) else NA_real_
}

# ========================================================= 3. model fit ====

#' Fit one model on prep's shared analysis set (or a domain of it built with
#' prep_subset()). rhs_terms is a character vector of RHS term names (spline
#' basis columns, factor names, whatever); the exposure term is just one more
#' entry in it -- the caller decides whether that is the raw continuous
#' exposure, a quantile-group factor, or a group-median trend score.
#'
#' `xt` (P3-assoc-extensions.md) is the OPT-IN extension descriptor built by
#' run_assoc.R -- NULL for every command that does not pass --offset or
#' --cluster, in which case not one byte of the legacy code path below runs
#' differently (P3 sec 5.1 MUST rule 1: "with none of the eight new flags,
#' existing numeric/schema snapshots must not change"). See .ac_fit_ext()
#' for the rate/cluster branches.
assoc_fit <- function(prep, outcome_var, outcome_type, time_var, rhs_terms, xt = NULL) {
  if (!is.null(xt)) return(.ac_fit_ext(prep, outcome_var, outcome_type, time_var, rhs_terms, xt))
  rhs <- if (length(rhs_terms)) paste(rhs_terms, collapse = " + ") else "1"
  if (prep$mode == "survey") {
    des <- prep$design
    old_lonely <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    if (outcome_type == "cox") {
      if (is.null(time_var)) .ac_stop("MS_INVALID_PARAMETER", "outcome type 'cox' requires a time variable.")
      form <- stats::as.formula(paste(.ac_surv_lhs(time_var, outcome_var), "~", rhs))
      fit <- survey::svycoxph(form, design = des)
    } else {
      fam <- switch(outcome_type,
        logistic = stats::quasibinomial(), poisson = stats::quasipoisson(), linear = stats::gaussian(),
        .ac_stop("MS_INVALID_PARAMETER", paste("unknown outcome type", outcome_type)))
      form <- stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs))
      fit <- survey::svyglm(form, design = des, family = fam)
    }
  } else {
    d <- prep$data_cc
    if (outcome_type == "cox") {
      if (is.null(time_var)) .ac_stop("MS_INVALID_PARAMETER", "outcome type 'cox' requires a time variable.")
      form <- stats::as.formula(paste(.ac_surv_lhs(time_var, outcome_var), "~", rhs))
      fit <- survival::coxph(form, data = d, x = TRUE, y = TRUE)
    } else {
      fam <- switch(outcome_type,
        logistic = stats::binomial(), poisson = stats::poisson(), linear = stats::gaussian(),
        .ac_stop("MS_INVALID_PARAMETER", paste("unknown outcome type", outcome_type)))
      form <- stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs))
      fit <- stats::glm(form, data = d, family = fam)
    }
  }
  if (inherits(fit, "glm") && isFALSE(fit$converged)) {
    .ac_stop("MS_MODEL_DID_NOT_CONVERGE",
      "the model failed to converge. Common causes: complete separation, an outcome that is not 0/1, or extreme covariate scaling.")
  }
  fit
}

#' Event count for a Cox fit; NA for the other three families. svycoxph and
#' coxph both carry $nevent directly (verified empirically -- svycoxph is a
#' coxph subclass), so no fallback parsing of the outcome column is needed.
n_events_of <- function(fit, outcome_type) {
  if (outcome_type != "cox") return(NA_integer_)
  ev <- tryCatch(fit$nevent, error = function(e) NULL)
  if (is.null(ev) || !is.finite(ev)) NA_integer_ else as.integer(ev)
}

#' Rows in the analysis set a fit was estimated from -- always prep$n_cc,
#' since Model 1/2/3 and every subgroup stratum share the same construction
#' path (build once, subset with prep_subset(), never re-filter a data.frame).
n_of <- function(prep) prep$n_cc

# ============================================ 4. coefficient extraction ====

#' Two-sided P value from a Wald z (large samples / non-survey models) or a
#' Wald t with survey design degrees of freedom (P0-assoc-workflow.md sec
#' 3.1's MUST rule: survey Wald tests default to the F/t reference with
#' design df, never the anti-conservative Chisq reference).
.z_or_t_p <- function(est, se, df = NA_real_) {
  z <- est / se
  if (is.finite(df) && df > 0) 2 * stats::pt(-abs(z), df = df) else 2 * stats::pnorm(-abs(z))
}

#' Fixed-effect coefficient vector + its covariance matrix, for every fitter
#' this module can produce. For a plain glm/coxph/svyglm/svycoxph/glm.nb this
#' is exactly stats::coef()/stats::vcov(), i.e. byte-identical to what
#' term_rows_from_fit() did before the P3 extension existed.
#'
#' Two engine-specific rulings (P3-assoc-extensions.md sec 9, landmines 14/16):
#'  - `stats::coef()` on a `merMod` returns a LIST of per-cluster coefficients,
#'    not the fixed-effect vector; `lme4::fixef()` is the fixed-effect vector.
#'  - `vcov()` on a `merMod` returns a Matrix-package object whose `diag()`
#'    method raised an avoidable long-vector error on the verified host, so it
#'    is coerced with `as.matrix()` first.
#' For `geeglm`, `vcov()` already returns the covariance matrix matching the
#' `std.err=` variant the fit was asked for (verified empirically against
#' geepack 1.3-13 for san.se/jack/j1s/fij), so nothing special is needed here;
#' which variant that was is recorded in the cluster diagnostics table instead.
.ac_coef_vcov <- function(fit) {
  if (inherits(fit, "merMod")) {
    return(list(b = lme4::fixef(fit), V = as.matrix(stats::vcov(fit))))
  }
  V <- stats::vcov(fit)
  if (!is.matrix(V)) V <- as.matrix(V)
  list(b = stats::coef(fit), V = V)
}

#' Pull the row(s) for one RHS term out of a fitted model's coefficient
#' vector, on the natural (ratio or difference) scale, with a Wald CI/P.
#' term_prefix matches EITHER an exact single coefficient name (a continuous
#' term) or every coefficient R named `term_prefixLEVEL` (a factor term) --
#' this is deliberately the same lookup rcs_core.R and ordinary summary.glm()
#' output rely on, not a fragile regex.
#' A5: residual degrees of freedom for the fits whose reference distribution
#' is Student t on n - p df (summary.lm / confint.lm / summary.glm with an
#' estimated dispersion): plain lm, and glm with a gaussian, quasipoisson or
#' quasibinomial family. NA for everything that keeps the Wald z (binomial,
#' poisson, Cox, glm.nb, GEE, GLMM, svyglm -- the last carries its own design df).
.ac_resid_df <- function(fit) {
  if (inherits(fit, c("svyglm", "geeglm", "gee", "negbin", "coxph", "merMod"))) return(NA_real_)
  if (!inherits(fit, "lm")) return(NA_real_)
  if (inherits(fit, "glm")) {
    fam <- tryCatch(fit$family$family, error = function(e) NA_character_)
    if (!isTRUE(fam %in% c("gaussian", "quasipoisson", "quasibinomial", "quasi"))) return(NA_real_)
  }
  d <- suppressWarnings(as.numeric(fit$df.residual))
  if (length(d) == 1 && is.finite(d) && d > 0) d else NA_real_
}

term_rows_from_fit <- function(fit, term_prefix, ratio = TRUE, alpha = 0.05, design_df = NA_real_) {
  # A5: an unweighted linear (Gaussian / quasi) fit uses t on n - p df for the
  # CI and the P, as summary.lm / confint.lm do, instead of the Wald z.
  if (!(is.finite(design_df) && design_df > 0)) {
    rdf <- .ac_resid_df(fit)
    if (is.finite(rdf)) design_df <- rdf
  }
  cv <- .ac_coef_vcov(fit)
  b <- cv$b
  V <- cv$V
  se <- sqrt(diag(V))
  nm <- names(b)
  if (term_prefix %in% nm) {
    hit <- term_prefix
  } else {
    hit <- nm[startsWith(nm, term_prefix)]
  }
  if (!length(hit)) return(NULL)
  crit <- if (is.finite(design_df) && design_df > 0) stats::qt(1 - alpha / 2, df = design_df) else stats::qnorm(1 - alpha / 2)
  lvl <- if (length(hit) == 1 && hit == term_prefix) NA_character_ else sub(paste0("^", term_prefix), "", hit)
  est <- unname(b[hit]); s <- unname(se[hit])
  p <- vapply(seq_along(est), function(i) .z_or_t_p(est[i], s[i], design_df), numeric(1))
  lo <- est - crit * s; hi <- est + crit * s
  if (isTRUE(ratio)) {
    data.frame(level = lvl, estimate = exp(est), ci_low = exp(lo), ci_high = exp(hi), p_value = p,
              stringsAsFactors = FALSE)
  } else {
    data.frame(level = lvl, estimate = est, ci_low = lo, ci_high = hi, p_value = p, stringsAsFactors = FALSE)
  }
}

#' Dependency-free deterministic fingerprint (FNV-1a, mod 2^31-1 so every
#' intermediate value stays inside R's signed 32-bit integer range and
#' bitwXor()/as.integer() never silently overflow to NA) of a model's
#' covariate set + analysis N. Two artefacts sharing this hash are
#' guaranteed to have used the same adjustment set and the same
#' complete-case rows (P0-assoc-workflow.md sec 7's model_spec_hash column;
#' this is the mechanism, not just documentation, behind "the figure and the
#' tables must never come from differently specified models").
#' `extra` (P3-assoc-extensions.md sec 5.1 MUST rule 6) appends the extension
#' route -- offset variable, cluster variable, method, engine, requested and
#' selected count family, GEE SE type, rate presentation unit/label -- to the
#' hashed text. It defaults to NULL and, when NULL, produces the byte-identical
#' pre-extension digest, so no legacy artefact's model_spec_hash changes.
model_spec_hash <- function(exposure, outcome_var, covars, n_cc, extra = NULL) {
  txt <- paste(c(exposure, outcome_var, sort(covars), as.character(n_cc),
                 if (length(extra)) as.character(extra)), collapse = "|")
  bytes <- as.integer(charToRaw(enc2utf8(txt)))
  MOD <- 2147483647
  h <- 84696351
  for (b in bytes) {
    h <- bitwXor(as.integer(h), as.integer(b))
    h <- (h * 16777619) %% MOD
  }
  sprintf("%08x", as.integer(h))
}

# ==================================================== 5. quantile groups ===

.weighted_median <- function(x, w) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= 0.5)[1]]
}

#' Cut the exposure into `quantiles` groups and compute the group-median
#' trend score, on the SAME complete-case set every model in this run uses
#' (P0 sec 1.3: cut-points computed on the full data instead of the
#' complete-case set silently relabel Q1-Qk against a different population).
#' Cut-points come from svyquantile() under a declared design (P0 sec 2.2:
#' unweighted cut-points do not represent a 25/25/25/25 split of the
#' *weighted* population once weight correlates with exposure, which it
#' routinely does in NHANES), stats::quantile() otherwise.
#' B_engine_traps.md item 2/4: a 2-level (binary) exposure at any prevalence
#' away from an exact 25/50/75 split collapses the requested quartile
#' cut-points onto a single group (the empty group's own factor level gets
#' silently dropped the next time something does `factor(x)` on it -- see
#' model_progression()), and the model fit then dies deep inside contrasts()
#' with an opaque "contrasts can be applied only to factors with 2 or more
#' levels" error. There is nothing a quantile split over a 2-valued variable
#' can mean beyond the binary contrast itself in that case -- BUT a binary
#' exposure combined with a `--quantiles` count that actually matches its own
#' cardinality (most commonly `--quantiles 2`) is USUALLY not degenerate: when
#' the minority level is the 0/no-exposure level it produces the natural
#' Q1=unexposed/Q2=exposed split with two real, non-empty groups, and existing
#' callers rely on that (a clustered-binary quantile-detail table with real
#' Events/Non-events/Clusters-represented columns, run_smoke_test.R section
#' 8.13/CLUS_ARGS). But when the exposure's 1/exposed level is the MAJORITY
#' (prevalence > 50%), its median equals its own maximum, so the tie sits in
#' exactly the slot the qs_bounded +-Inf substitution overwrites -- the tie
#' becomes invisible to a plain "did k drop below quantiles" check and the
#' resulting cut() puts every row (including the max) into one interval and
#' leaves the other empty (found running C9, a >50%-prevalence binary
#' exposure, 2026-09-02). So this does NOT special-case "2 distinct values" up
#' front; it always attempts the normal cut() first. Binary/near-constant
#' skips retain their existing behavior. For a nonbinary continuous exposure,
#' tied cut-points merge the auxiliary grouping into the occupied k groups.
#' If fewer than two groups remain, skip only this auxiliary analysis. The
#' continuous Model 1/2/3 path and all fitted scientific estimates are unchanged.
#' Never auto-inverts a binary exposure's direction -- that would silently
#' flip a sign an analyst has to remember to flip back. The Model 1/2/3
#' continuous-exposure row (model_progression()) already reports the
#' per-one-unit OR/HR, which for a 0/1-coded exposure IS the
#' exposed-vs-unexposed contrast, so the "main effect" is unaffected by a
#' graceful skip -- only the quartile/quantile machinery (Q rows, P for
#' trend) is skipped, with the reason recorded for the caller to surface in
#' the quantile-detail table (run_assoc.R) instead of a silent empty table.
quantile_grouping <- function(prep, exposure, quantiles = 4, qrule = "math", trend_score = "median") {
  x_all <- if (prep$mode == "survey") prep$design$variables[[exposure]] else prep$data_cc[[exposure]]
  n_distinct <- length(unique(x_all[!is.na(x_all)]))

  probs <- seq(0, 1, length.out = quantiles + 1)
  if (prep$mode == "survey") {
    des <- prep$design
    qtab <- survey::svyquantile(stats::as.formula(paste0("~", exposure)), des,
                                quantiles = probs, qrule = qrule, ci = FALSE)
    qs <- as.numeric(qtab[[1]])
    x <- des$variables[[exposure]]
    w <- stats::weights(des, "sampling")
  } else {
    qs <- as.numeric(stats::quantile(prep$data_cc[[exposure]], probs = probs, na.rm = TRUE, type = 7))
    x <- prep$data_cc[[exposure]]
    w <- rep(1, length(x))
  }
  qs_bounded <- qs; qs_bounded[1] <- -Inf; qs_bounded[length(qs_bounded)] <- Inf
  qs_bounded <- unique(qs_bounded)
  labels <- paste0("Q", seq_len(length(qs_bounded) - 1))
  k <- length(labels)

  # Check occupancy as well as tied boundaries: an endpoint equal to the
  # maximum can leave an empty last interval even after unique() above.
  grp_try <- if (k > 0) {
    cut(x, breaks = qs_bounded, labels = labels, include.lowest = TRUE, right = TRUE)
  } else {
    factor(character(0), levels = character(0))
  }
  occ <- if (k > 0) table(factor(grp_try, levels = labels)) else integer(0)
  k_nonempty <- sum(occ > 0)
  degenerate <- (k < quantiles) || (k > 0 && k_nonempty < k)

  grouping_note <- NULL
  if (degenerate) {
    if (n_distinct <= 2) {
      # Trigger A (B_engine_traps.md item 2/4): the exposure itself has at
      # most 2 distinct values, so no count of quantile groups beyond that is
      # structurally meaningful -- this is not a data-quality problem, just
      # --quantiles asking for more resolution than a binary/near-constant
      # exposure can offer. Skip the quantile machinery gracefully (the run
      # still completes); the Model 1/2/3 continuous-exposure row already
      # reports the exposed-vs-unexposed (or only-observed-level) contrast.
      lvs <- sort(unique(x_all[!is.na(x_all)]))
      return(list(cutpoints = as.numeric(lvs), group = NULL, group_var_labels = character(0),
                 scores = stats::setNames(numeric(0), character(0)),
                 n_unweighted = stats::setNames(integer(0), character(0)),
                 weighted_pct = stats::setNames(numeric(0), character(0)),
                 qrule = qrule, trend_score_method = trend_score, k = 0L, skipped = TRUE,
                 skip_reason = sprintf(
                   "Auxiliary grouping was skipped because the exposure has only %d distinct non-missing value(s) (%s), insufficient for the requested %d groups.",
                   n_distinct, paste(sprintf("%.4g", lvs), collapse = ", "), quantiles)))
    }
    # Auxiliary quantiles must never abort the continuous main model solely
    # because a nonbinary exposure is concentrated at a cut-point.
    if (k_nonempty < 2L) {
      return(list(cutpoints = qs, group = NULL, group_var_labels = character(0),
        scores = stats::setNames(numeric(0), character(0)),
        n_unweighted = stats::setNames(integer(0), character(0)),
        weighted_pct = stats::setNames(numeric(0), character(0)),
        qrule = qrule, trend_score_method = trend_score, k = 0L, skipped = TRUE,
        skip_reason = sprintf("Auxiliary grouping was skipped because tied exposure values leave %d occupied group(s), fewer than two groups, from the requested %d groups.", k_nonempty, quantiles)))
    }
    occupied <- which(occ > 0L)
    grp_try <- droplevels(grp_try)
    k <- length(occupied)
    labels <- paste0("Q", seq_len(k))
    levels(grp_try) <- labels
    # Report boundaries for precisely the retained intervals, not the original
    # duplicated request. No observed row changes its cut-based allocation.
    qs <- c(min(x, na.rm = TRUE), qs_bounded[occupied[-k] + 1L], max(x, na.rm = TRUE))
    grouping_note <- sprintf("Tied quantile cut-points merged the requested %d groups into %d occupied groups of unequal size; continuous-exposure Model 1/2/3 are unchanged.", quantiles, k)

  }

  grp <- grp_try
  scores <- stats::setNames(numeric(k), labels)
  n_unweighted <- stats::setNames(integer(k), labels)
  wpct <- stats::setNames(rep(NA_real_, k), labels)
  for (lv in labels) {
    idx <- !is.na(grp) & grp == lv
    xv <- x[idx]; wv <- w[idx]
    n_unweighted[lv] <- sum(idx)
    scores[lv] <- switch(trend_score,
      median = if (prep$mode == "survey") .weighted_median(xv, wv) else stats::median(xv, na.rm = TRUE),
      mean   = stats::weighted.mean(xv, wv, na.rm = TRUE),
      rank   = which(labels == lv),
      .ac_stop("MS_INVALID_PARAMETER", paste("unknown --trend-score", trend_score)))
    if (prep$mode == "survey") wpct[lv] <- 100 * sum(wv) / sum(w)
  }

  list(cutpoints = qs, group = grp, group_var_labels = labels, scores = scores,
      n_unweighted = n_unweighted, weighted_pct = wpct, qrule = qrule, trend_score_method = trend_score,
      k = k, skipped = FALSE, skip_reason = NA_character_, grouping_note = grouping_note)
}

# ======================================== 6. Model 1/2/3 progression ====

assoc_rank_check <- function(prep, variables, tier) {
  variables <- unique(variables)
  f <- stats::as.formula(paste("~", paste(variables, collapse = " + ")))
  mm <- stats::model.matrix(f, data = prep$data_cc)
  q <- qr(mm)
  if (q$rank < ncol(mm)) {
    aliased <- colnames(mm)[q$pivot[seq.int(q$rank + 1L, ncol(mm))]]
    .ac_stop("MS_RANK_DEFICIENT", sprintf(
      "%s adjustment design is rank deficient/aliased (rank %d of %d); dependent column(s): %s. Withhold the affected model rather than silently releasing it.",
      tier, q$rank, ncol(mm), paste(aliased, collapse = ", ")))
  }
  invisible(TRUE)
}

#' Fit the continuous-exposure and quantile-group versions of Model 1/2/3 on
#' ONE shared prep (already restricted to the Model-3 complete-case set --
#' P0 sec 1.2's central rule) and return an effect_table plus a small
#' data.frame of P-for-trend results, one row per model tier.
#'
#' effect_type/ratio: EFFECT_TABLE_SCHEMA vocabulary + whether to exponentiate
#' (TRUE for cox/logistic/poisson, FALSE for linear).
#' Called through the public model_progression() wrapper at the end of this
#' file, which adds the P1 default-path fit diagnostics (AW-44..AW-46).
.model_progression_fit <- function(prep, exposure, outcome_var, outcome_type, time_var,
                              models, qinfo, alpha = 0.05, effect_type, ratio, xt = NULL) {
  xh <- xt_hash_extra(xt)
  et <- new_effect_table()
  trend_rows <- list()
  cont_fits <- list()
  fit_warn <- list()
  n_check <- integer(0)

  # B_engine_traps.md item 2/4: quantile_grouping() sets qinfo$skipped = TRUE
  # when an auxiliary split is inapplicable or has fewer than two occupied
  # groups. When skipped, there is no
  # quantile-group factor/trend-score column to build at all -- building one
  # from an empty qinfo$scores/qinfo$group would either error or (worse)
  # silently fit a degenerate 1-level factor, i.e. reproduce the exact crash
  # this branch exists to avoid.
  skip_q <- isTRUE(qinfo$skipped)
  grp_col <- ".ac_qgrp"
  score_col <- ".ac_trend"
  if (!skip_q) {
    prep$data_cc[[grp_col]] <- qinfo$group
    prep$data_cc[[score_col]] <- as.numeric(qinfo$scores[as.character(qinfo$group)])
    if (prep$mode == "survey") {
      prep$design$variables[[grp_col]] <- qinfo$group
      prep$design$variables[[score_col]] <- as.numeric(qinfo$scores[as.character(qinfo$group)])
    }
    # relevel so Q1 is the reference in every fit, regardless of factor sort order
    prep$data_cc[[grp_col]] <- stats::relevel(factor(prep$data_cc[[grp_col]]), ref = "Q1")
    if (prep$mode == "survey") prep$design$variables[[grp_col]] <- stats::relevel(factor(prep$design$variables[[grp_col]]), ref = "Q1")
  }

  for (tier in c("model1", "model2", "model3")) {
    covars <- models[[tier]]
    assoc_rank_check(prep, c(exposure, covars), tier)
    ddf <- .design_df(prep)
    n_cc <- n_of(prep)

    # WP-I2: record the fit-time warnings for qc/model_diagnostics.* WITHOUT
    # muffling them (the calling handler returns, so each warning still reaches
    # the console and the engine-warning scrape exactly as before).
    .fw <- character(0)
    fit_cont <- withCallingHandlers(
      assoc_fit(prep, outcome_var, outcome_type, time_var, c(exposure, covars), xt = xt),
      warning = function(w) .fw <<- c(.fw, conditionMessage(w)))
    fit_warn[[tier]] <- .fw
    cont_fits[[tier]] <- fit_cont
    r_cont <- term_rows_from_fit(fit_cont, exposure, ratio = ratio, alpha = alpha, design_df = ddf)
    if (!is.null(r_cont)) {
      et <- add_effect_rows(et, term = exposure, level = NA_character_, analysis_id = tier,
                            effect_type = effect_type, estimate = r_cont$estimate, ci_low = r_cont$ci_low,
                            ci_high = r_cont$ci_high, ci_level = 1 - alpha, p_value = r_cont$p_value, n_unweighted = n_cc,
                            n_events = n_events_of(fit_cont, outcome_type), design_df = ddf,
                            weighted = prep$mode == "survey",
                            test_name = .ac_test_name(prep, outcome_type, xt),
                            model_spec_hash = model_spec_hash(exposure, outcome_var, covars, n_cc, xh),
                            notes = "per one unit of the raw exposure",
                            contrast = "per_unit")
    }

    if (!skip_q) {
      fit_q <- assoc_fit(prep, outcome_var, outcome_type, time_var, c(grp_col, covars), xt = xt)
      r_q <- term_rows_from_fit(fit_q, grp_col, ratio = ratio, alpha = alpha, design_df = ddf)
      # Q1 reference row (no coefficient exists for it by construction). term is
      # kept as `exposure` (not "Q1") on every quantile-group row, and `level`
      # carries the Q label -- this is what makes format_effect_table_for_display()
      # print "bmi: Q2" instead of the redundant "Q2: Q2".
      ref_n <- qinfo$n_unweighted[["Q1"]]
      et <- add_effect_rows(et, term = exposure, level = "Q1", analysis_id = tier, effect_type = effect_type,
                            estimate = if (ratio) 1 else 0, ci_low = NA_real_, ci_high = NA_real_, ci_level = 1 - alpha,
                            p_value = NA_real_,
                            n_unweighted = ref_n, n_events = NA_integer_, design_df = ddf,
                            weighted = prep$mode == "survey", notes = "Reference category",
                            contrast = "reference")
      if (!is.null(r_q)) {
        for (i in seq_len(nrow(r_q))) {
          lv <- r_q$level[i]
          et <- add_effect_rows(et, term = exposure, level = lv, analysis_id = tier, effect_type = effect_type,
                                estimate = r_q$estimate[i], ci_low = r_q$ci_low[i], ci_high = r_q$ci_high[i],
                                ci_level = 1 - alpha,
                                p_value = r_q$p_value[i], n_unweighted = qinfo$n_unweighted[[lv]],
                                n_events = NA_integer_, design_df = ddf, weighted = prep$mode == "survey",
                                test_name = .ac_test_name(prep, outcome_type, xt),
                                model_spec_hash = model_spec_hash(exposure, outcome_var, covars, n_cc, xh),
                                notes = sprintf("%s vs Q1 (reference)", lv),
                                contrast = "vs_reference")
        }
      }

      fit_trend <- assoc_fit(prep, outcome_var, outcome_type, time_var, c(score_col, covars), xt = xt)
      r_trend <- term_rows_from_fit(fit_trend, score_col, ratio = ratio, alpha = alpha, design_df = ddf)
      trend_rows[[tier]] <- data.frame(analysis_id = tier,
        trend_p = if (is.null(r_trend)) NA_real_ else r_trend$p_value[1],
        trend_estimate = if (is.null(r_trend)) NA_real_ else r_trend$estimate[1],
        design_df = ddf, stringsAsFactors = FALSE)

      # "P for trend" row, one per tier, appended right after that tier's Q4
      # row -- this is Table 1's single most universal element in the
      # published-paper corpus (audit-findings.md acceptance report: 4/4
      # exemplars have a P-for-trend row inside the SAME table, none put it in
      # a separate never-rendered file only). estimate/CI here are the group-
      # score term's own coefficient (the same fit that produces trend_p), on
      # the natural scale -- kept, not left NA, since the fit already computed
      # it and a reader may want to see the per-category-step magnitude next
      # to the trend P; `level` intentionally is NOT one of the qN labels so
      # it renders as its own row ("<exposure>: P for trend") rather than
      # colliding with a quantile group.
      et <- add_effect_rows(et, term = exposure, level = "P for trend", analysis_id = tier,
                            effect_type = effect_type,
                            estimate = if (is.null(r_trend)) NA_real_ else r_trend$estimate[1],
                            ci_low = if (is.null(r_trend)) NA_real_ else r_trend$ci_low[1],
                            ci_high = if (is.null(r_trend)) NA_real_ else r_trend$ci_high[1],
                            ci_level = 1 - alpha,
                            p_value = if (is.null(r_trend)) NA_real_ else r_trend$p_value[1],
                            n_unweighted = n_cc, n_events = NA_integer_, design_df = ddf,
                            weighted = prep$mode == "survey",
                            test_name = .ac_test_name(prep, outcome_type, xt),
                            model_spec_hash = model_spec_hash(exposure, outcome_var, covars, n_cc, xh),
                            notes = sprintf("Group-%s score entered as a continuous term (P0-assoc-workflow.md sec 2.1); %s",
                                           qinfo$trend_score_method,
                                           if (is.null(r_trend)) "trend term could not be estimated" else "test for linear trend across categories"),
                            contrast = "trend")
    } else {
      # Binary exposure: no quantile groups exist to fit (quantile_grouping()
      # already explains why in qinfo$skip_reason, surfaced in the quantile-
      # detail table by run_assoc.R). Keep trend_rows populated with an
      # explicit NA placeholder per tier -- several downstream readers
      # (run_assoc.R's mp$trend CSV/MD render, its provenance JSON, and
      # assoc_report.R's results_en()/results_cn()) index mp$trend by
      # analysis_id and would error on a missing tier rather than degrade
      # gracefully on a genuinely absent one.
      trend_rows[[tier]] <- data.frame(analysis_id = tier, trend_p = NA_real_, trend_estimate = NA_real_,
        design_df = ddf, stringsAsFactors = FALSE)
    }
    n_check <- c(n_check, n_cc)
  }

  if (length(unique(n_check)) != 1) {
    .ac_stop("MS_MODEL_N_MISMATCH", sprintf(
      "Model 1/2/3 did not fit on identical N (%s) -- this should be impossible given a shared prep and is a bug, not a data issue.",
      paste(n_check, collapse = "/")))
  }

  # `fits` (added with the P3 extension) hands the caller the SAME fitted
  # objects the effect table was built from, so the rate/cluster diagnostics
  # (Pearson dispersion, ICC/MOR, optimizer audit, GEE alpha) come off the one
  # fit that produced the printed coefficients rather than a refit for prose
  # (P3 sec 5.1 MUST rule 7). It is a pure addition: nothing that already read
  # this list by name is affected.
  list(effect_table = et, trend = do.call(rbind, trend_rows), qinfo = qinfo, n_cc = n_check[1],
      fits = cont_fits, fit_warnings = fit_warn)
}

# ============================================ 7. subgroup forest table ====

.forest_blank_row <- function() {
  b <- new_effect_table()[1, ]
  b$group <- NA_character_
  b$p_interaction <- NA_real_
  # Explicit structural-row marker (effect_table.R row_role vocabulary). NA on
  # every real effect row; the subgroup header line below sets
  # "subgroup_header" so the effect-table validator can tell a header (whose
  # effect_type/estimate/n_unweighted are empty by design) from an effect row
  # that is missing its estimate.
  b$row_role <- NA_character_
  b
}

#' Joint (not single-coefficient) Wald test of exposure x subgroup, F
#' reference with design df under a survey design (P0 sec 3.1's MUST rule);
#' a nested-model LRT/F test otherwise. Returns list(p, df, method) or NULL
#' if the term could not be estimated (e.g. a subgroup level with zero
#' variance).
#' A4: a subgroup variable that is stored as a number (1/2/3 codes) must be
#' tested as a CATEGORY, because the forest stratifies by level. Left numeric,
#' `exposure*subgroup` is a 1-df product term (a linear-by-linear trend in the
#' codes) and its P disagrees with the stratified estimates it sits above.
#' Coerces the column to a factor in both prep$data_cc and (survey mode)
#' prep$design$variables, keeping an existing factor's level order, dropping
#' unused levels. Returns a modified COPY; the caller's prep is untouched, so
#' Model 1/2/3 (where the same column may be a covariate) is not re-specified.
.ac_factor_subgroup <- function(prep, var) {
  coerce <- function(d) {
    if (is.null(d) || !(var %in% names(d))) return(d)
    x <- d[[var]]
    d[[var]] <- droplevels(if (is.factor(x)) x else factor(x))
    d
  }
  prep$data_cc <- coerce(prep$data_cc)
  if (identical(prep$mode, "survey") && !is.null(prep$design)) {
    prep$design$variables <- coerce(prep$design$variables)
  }
  prep
}

interaction_joint_test <- function(prep, outcome_var, outcome_type, time_var, exposure,
                                   subgroup_var, adj_covars, xt = NULL) {
  prep <- .ac_factor_subgroup(prep, subgroup_var)   # A4: joint (levels - 1)-df test
  if (!is.null(xt)) return(.ac_interaction_test_ext(prep, outcome_var, time_var, exposure,
                                                    subgroup_var, adj_covars, xt))
  rhs_full <- paste(c(sprintf("%s*%s", exposure, subgroup_var), adj_covars), collapse = " + ")
  rhs_red  <- paste(c(exposure, subgroup_var, adj_covars), collapse = " + ")
  if (prep$mode == "survey") {
    des <- prep$design
    old_lonely <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    ff <- if (outcome_type == "cox") {
      survey::svycoxph(stats::as.formula(paste(.ac_surv_lhs(time_var, outcome_var), "~", rhs_full)), design = des)
    } else {
      fam <- switch(outcome_type, logistic = stats::quasibinomial(), poisson = stats::quasipoisson(), linear = stats::gaussian())
      survey::svyglm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_full)), design = des, family = fam)
    }
    tt <- tryCatch(survey::regTermTest(ff, stats::as.formula(paste0("~", exposure, ":", subgroup_var)),
                                       method = "Wald", df = survey::degf(des)),
                  error = function(e) NULL)
    if (is.null(tt)) return(NULL)
    list(p = as.numeric(tt$p[1]), df = tt$df %||% NA_real_, method = "wald_f_design_df")
  } else {
    d <- prep$data_cc
    fam <- switch(outcome_type, logistic = stats::binomial(), poisson = stats::poisson(), linear = stats::gaussian())
    if (outcome_type == "cox") {
      f0 <- survival::coxph(stats::as.formula(paste(.ac_surv_lhs(time_var, outcome_var), "~", rhs_red)), data = d)
      f1 <- survival::coxph(stats::as.formula(paste(.ac_surv_lhs(time_var, outcome_var), "~", rhs_full)), data = d)
      test <- "Chisq"
    } else if (outcome_type == "linear") {
      f0 <- stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_red)), data = d, family = fam)
      f1 <- stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_full)), data = d, family = fam)
      test <- "F"
    } else {
      f0 <- stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_red)), data = d, family = fam)
      f1 <- stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_full)), data = d, family = fam)
      test <- "LRT"
    }
    a <- tryCatch(stats::anova(f0, f1, test = test), error = function(e) NULL)
    if (is.null(a)) return(NULL)
    pcol <- grep("^Pr", colnames(a), value = TRUE)
    if (!length(pcol)) return(NULL)
    list(p = a[[pcol[1]]][2], df = a$Df[2] %||% NA_real_, method = if (outcome_type == "cox") "lrt_naive" else "lrt_glm")
  }
}

#' Build the forest-ready effect table (Overall + one header/level block per
#' subgroup variable, in the order `subgroups` was given -- P0 sec 3.3 rule 3:
#' presentation order is declared up front, never sorted by significance) and
#' a companion interaction-test table. Per P0 sec 3.2, the subgroup variable
#' is auto-dropped from ITS OWN stratified adjustment set (it has zero
#' within-stratum variance there -- a linear-algebra necessity, not a style
#' choice) but stays in every OTHER stratum's set and in the interaction
#' model itself (where it enters via the exposure*subgroup expansion).
#' B_engine_traps.md item 3/5 (the "L-5" trap), part (b): a subgroup variable
#' that is a RENAMED, value-identical copy of a Model 3 covariate (e.g.
#' `careunit_sub` holding exactly the same values as `careunit_grp`, under a
#' different column name) is invisible to the by-NAME strip in the loop below
#' (`setdiff(model3_covars, sv)` only removes `sv` itself, not a same-content
#' column under a different name) -- so the ORIGINAL covariate stays in every
#' stratum's adjustment set with zero within-stratum variance, and every
#' stratum's point estimate comes back NA with no warning and exit 0 (first
#' found in production as the C1 "empty forest plot" and reproduced live in
#' C7's `careunit_sub`). Detected by CONTENT (row-for-row equality on every
#' jointly observed row of the shared analysis set), not by name, because the
#' entire trap is that the names differ; raised once, up front, for the whole
#' run rather than discovered stratum by stratum.
.check_stratifier_identity <- function(prep, subgroups, model3_covars) {
  d <- if (prep$mode == "survey") prep$design$variables else prep$data_cc
  for (sv in subgroups) {
    if (!sv %in% names(d)) next
    a <- as.character(d[[sv]])
    for (cv in model3_covars) {
      if (identical(sv, cv) || !cv %in% names(d)) next
      b <- as.character(d[[cv]])
      ok <- !is.na(a) & !is.na(b)
      if (sum(ok) > 0 && all(a[ok] == b[ok])) {
        .ac_stop("MS_STRATIFIER_IS_COVARIATE_COPY", sprintf(
          "subgroup variable '%s' is a renamed copy of Model 3 covariate '%s' -- every jointly observed row has an identical value. Stratifying on it leaves '%s' with zero variance inside every stratum, which silently returns NA estimates in every stratum with no warning (B_engine_traps.md item 3/5, the 'L-5' trap). Stratify on the SAME column already in the model instead of a renamed copy (this also naturally pools any degenerate small strata), or drop '%s' from the Model 3 adjustment set if the stratification is meant to replace it.",
          sv, cv, cv, cv))
      }
    }
  }
  invisible(TRUE)
}

subgroup_forest_table <- function(prep, exposure, outcome_var, outcome_type, time_var,
                                  model3_covars, subgroups, min_subgroup_n = 100,
                                  alpha = 0.05, effect_type, ratio, overall_label = "Overall",
                                  xt = NULL) {
  .check_stratifier_identity(prep, subgroups, model3_covars)
  xh <- xt_hash_extra(xt)
  ddf <- .design_df(prep)
  rows <- list()
  overall_fit <- assoc_fit(prep, outcome_var, outcome_type, time_var, c(exposure, model3_covars), xt = xt)
  r_overall <- term_rows_from_fit(overall_fit, exposure, ratio = ratio, alpha = alpha, design_df = ddf)
  ov <- .forest_blank_row()
  ov$term <- overall_label; ov$analysis_id <- "model3"; ov$effect_type <- effect_type
  ov$estimate <- r_overall$estimate[1]; ov$ci_low <- r_overall$ci_low[1]; ov$ci_high <- r_overall$ci_high[1]
  ov$p_value <- r_overall$p_value[1]; ov$n_unweighted <- n_of(prep); ov$n_events <- n_events_of(overall_fit, outcome_type)
  ov$weighted <- prep$mode == "survey"; ov$design_df <- ddf; ov$notes <- "per one unit of the raw exposure"
  # BUG HISTORY (audit-findings.md M4): the Overall row previously carried no
  # model_spec_hash at all (.forest_blank_row() leaves it NA), so SKILL.md's
  # claim that figure/table consistency is "machine-checkable, not just a
  # house rule" had no code path that ever actually compared two hashes.
  # This is deliberately the SAME hash the Model 3 continuous-exposure row in
  # model_progression()'s effect_table carries (same exposure/outcome_var/
  # model3_covars/n_cc) -- a caller (or a future automated check) can now
  # assert et_model3$model_spec_hash[...] == sg$effect_table$model_spec_hash[term=="Overall"].
  ov$model_spec_hash <- model_spec_hash(exposure, outcome_var, model3_covars, n_of(prep), xh)
  ov$ci_level <- 1 - alpha
  rows[[length(rows) + 1]] <- ov

  interaction_tests <- list()
  small_n <- list()
  subgroup_missing <- list()

  for (sv in subgroups) {
    adj_this <- setdiff(model3_covars, sv)
    it <- interaction_joint_test(prep, outcome_var, outcome_type, time_var, exposure, sv, adj_this, xt = xt)
    interaction_tests[[sv]] <- data.frame(subgroup = sv, p_interaction = if (is.null(it)) NA_real_ else it$p,
                                          df = if (is.null(it)) NA_real_ else it$df,
                                          method = if (is.null(it)) NA_character_ else it$method,
                                          stringsAsFactors = FALSE)

    hdr <- .forest_blank_row()
    hdr$term <- sv; hdr$group <- sv; hdr$analysis_id <- "model3"
    hdr$stratum_var <- sv
    hdr$row_role <- "subgroup_header"
    hdr$p_interaction <- if (is.null(it)) NA_real_ else it$p
    hdr$weighted <- prep$mode == "survey"
    hdr_idx <- length(rows) + 1
    rows[[hdr_idx]] <- hdr

    # A4: level order follows the factor's levels (numeric codes sort
    # numerically, an existing factor keeps its own order), not a string sort.
    levels_here <- {
      x_sv <- if (prep$mode == "survey") prep$design$variables[[sv]] else prep$data_cc[[sv]]
      levels(droplevels(if (is.factor(x_sv)) x_sv else factor(x_sv)))
    }

    # BUG HISTORY (audit-findings.md M4): prep_analysis()'s complete-case set
    # is built from exposure+outcome[+time]+Model 3 covariates only -- a
    # subgroup variable NOT in Model 3 (the usual case) can have its own
    # missingness, which silently shrinks "sum of stratum N" below the
    # Overall row's N with no row, note, or QC flag anywhere. Rather than
    # folding subgroup columns into the shared complete-case set (which
    # would change what "the Model-3 analysis set" means for every OTHER
    # artefact this run produces, a much bigger and less obviously-correct
    # change), this records the gap honestly wherever a reader would look:
    # the header row's own notes, and a subgroup_missing table AW-04 can
    # turn into a real, computed QC finding instead of an unconditional
    # "not triggered by construction" claim.
    n_stratified <- 0L
    for (lv in levels_here) {
      sub <- prep_subset(prep, sprintf("%s == %s", sv, deparse(lv)), label = sprintf("%s == %s", sv, lv))
      n_lv <- sub$n_cc
      row <- .forest_blank_row()
      row$term <- lv; row$group <- sv; row$analysis_id <- "model3"; row$effect_type <- effect_type
      # Canonical effect-table identity of a stratum row: WHICH variable (stratum_var)
      # and WHICH level (stratum). `group`/`term` stay as they were for the forest
      # plot and downstream readers. Without these two the publication layer's
      # semantic key (analysis_id, term, level, stratum, effect_type) is identical
      # for two subgroup variables that both have levels "0"/"1" (false PUB-U-003).
      row$stratum_var <- sv; row$stratum <- as.character(lv)
      row$n_unweighted <- n_lv; row$weighted <- prep$mode == "survey"; row$ci_level <- 1 - alpha
      if (n_lv < min_subgroup_n) {
        small_n[[length(small_n) + 1]] <- data.frame(subgroup = sv, level = lv, n = n_lv, stringsAsFactors = FALSE)
      }
      if (n_lv >= 5 && length(adj_this) < n_lv) {
        # B_engine_traps.md item 3/5, part (a): even without a renamed-copy
        # stratifier (guarded against above), an ordinary covariate can end
        # up constant WITHIN THIS ONE STRATUM by chance (a small or unlucky
        # split) -- zero within-stratum variance either way, same silent-NA
        # failure mode. Checked per stratum, per covariate, right before the
        # fit: any degenerate covariate is dropped from THIS stratum's model
        # only (every other stratum, and the interaction model, keep it) and
        # the drop is recorded in the row's own notes -- never a silent NA.
        d_lv <- if (sub$mode == "survey") sub$design$variables else sub$data_cc
        degenerate <- character(0)
        for (cv in adj_this) {
          if (!cv %in% names(d_lv)) next
          vals <- d_lv[[cv]]
          if (length(unique(vals[!is.na(vals)])) <= 1) degenerate <- c(degenerate, cv)
        }
        adj_use <- setdiff(adj_this, degenerate)
        if (length(degenerate)) {
          warning(sprintf(
            "subgroup_forest_table: covariate(s) %s have zero within-stratum variance in %s == %s; dropped from this stratum's model only (kept in every other stratum and in the interaction test).",
            paste(degenerate, collapse = ", "), sv, lv), call. = FALSE)
        }
        fit_lv <- tryCatch(assoc_fit(sub, outcome_var, outcome_type, time_var, c(exposure, adj_use), xt = xt),
                           error = function(e) NULL)
        if (!is.null(fit_lv)) {
          ddf_lv <- if (sub$mode == "survey") tryCatch(survey::degf(sub$design), error = function(e) NA_real_) else NA_real_
          r_lv <- term_rows_from_fit(fit_lv, exposure, ratio = ratio, alpha = alpha, design_df = ddf_lv)
          if (!is.null(r_lv)) {
            row$estimate <- r_lv$estimate[1]; row$ci_low <- r_lv$ci_low[1]; row$ci_high <- r_lv$ci_high[1]
            row$p_value <- r_lv$p_value[1]; row$n_events <- n_events_of(fit_lv, outcome_type); row$design_df <- ddf_lv
            row$model_spec_hash <- model_spec_hash(exposure, outcome_var, adj_use, n_lv, xh)
            if (length(degenerate)) {
              row$notes <- sprintf("Covariate(s) dropped from this stratum's model (zero within-stratum variance): %s.",
                                   paste(degenerate, collapse = ", "))
            }
          }
        }
      }
      n_stratified <- n_stratified + n_lv
      rows[[length(rows) + 1]] <- row
    }

    n_overall <- n_of(prep)
    n_miss_sv <- n_overall - n_stratified
    subgroup_missing[[sv]] <- data.frame(subgroup = sv, n_overall = n_overall,
                                         n_stratified_sum = n_stratified, n_missing = n_miss_sv,
                                         stringsAsFactors = FALSE)
    if (n_miss_sv > 0) {
      rows[[hdr_idx]]$notes <- sprintf(
        "%d of %d Overall participants (%.1f%%) are missing %s and are included in the Overall estimate but excluded from every stratum of this subgroup.",
        n_miss_sv, n_overall, 100 * n_miss_sv / n_overall, sv)
    }
  }

  et <- do.call(rbind, rows)
  rownames(et) <- NULL
  list(effect_table = et,
      interaction_tests = do.call(rbind, interaction_tests),
      small_n_flags = if (length(small_n)) do.call(rbind, small_n) else
        data.frame(subgroup = character(0), level = character(0), n = integer(0), stringsAsFactors = FALSE),
      subgroup_missing = if (length(subgroup_missing)) do.call(rbind, subgroup_missing) else
        data.frame(subgroup = character(0), n_overall = integer(0), n_stratified_sum = integer(0),
                  n_missing = integer(0), stringsAsFactors = FALSE))
}

# ================================================ 8. period interaction ====

#' Optional --period-interaction: joint test of exposure x cycle, same
#' machinery as subgroup interaction. Returns NULL (not run) if cycle_var
#' is NULL.
period_interaction_test <- function(prep, exposure, outcome_var, outcome_type, time_var,
                                    model3_covars, cycle_var, xt = NULL) {
  if (is.null(cycle_var)) return(NULL)
  interaction_joint_test(prep, outcome_var, outcome_type, time_var, exposure, cycle_var, model3_covars, xt = xt)
}

# ==================================================== 9. sensitivity menu ==

#' Per-row sign, on the null-comparable scale, for a vector of estimates --
#' log-scale sign for a ratio measure (OR/HR/RR, null = 1), raw sign for a
#' difference measure (null = 0). `ratio` is a single logical (a per-RUN
#' constant, never a per-row value) that selects which vectorised
#' expression runs; it must never be handed to `ifelse()` as ifelse()'s own
#' TEST argument, because `ifelse(test, yes, no)` returns a value shaped
#' like `test`, not like `yes`/`no` -- with a length-1 `ratio` that silently
#' collapses the whole per-row `sign(...)` vector down to length 1.
#'
#' BUG HISTORY (audit-findings.md B1): this used to be inlined as
#' `sign(ifelse(ratio, log(pmax(tab$estimate, 1e-300)), tab$estimate))`
#' directly in sensitivity_menu() -- exactly the mistake described above.
#' `ifelse()`'s TEST was the length-1 `ratio`, so `dir` came out length 1
#' (row 1's direction only) and was then silently recycled across every
#' other row by the outer `==` comparison. AW-16 (the "a sensitivity
#' scenario disagreed in direction with the primary analysis" guardrail)
#' was consequently comparing row 1 against itself and copying its verdict
#' onto every other row: demonstrated end to end on a dataset where survey
#' weighting reverses the association (weighted OR 1.451, unweighted OR
#' 0.893, entirely on the other side of the null) -- the `unweighted` row
#' was marked direction_consistent=TRUE and the drafted Results text called
#' it "directionally consistent with the primary estimate", the exact
#' failure mode SKILL.md advertises as impossible. Pulled out into its own
#' function specifically so it can be unit-tested directly (see
#' tests/run_smoke_test.R) without needing to engineer a real weight-
#' reversal dataset for every regression run.
.sens_direction <- function(estimate, ratio) {
  if (isTRUE(ratio)) sign(log(pmax(estimate, 1e-300))) else sign(estimate)
}

#' Automated tokens (produce a real refit): trim_1_99, unweighted, evalue,
#' cc_vs_mi (the "complete-case" arm is the primary Model 3 estimate restated
#' -- multiple imputation is NOT implemented in this engine, see
#' references/troubleshooting.md for the mitools+survey recipe, so its arm is
#' an honest NA placeholder, not a faked number). Every other recognised
#' token produces a placeholder row (estimate = NA) plus a Methods-sentence
#' template the user fills in by hand -- P0 sec 4's "the rest generate
#' Methods-sentence placeholders" instruction.
SENSITIVITY_TOKENS <- c("trim_1_99", "unweighted", "evalue", "cc_vs_mi",
                        "exclude_early_events", "exclude_baseline_disease",
                        "exclude_special_population", "alt_exposure_coding",
                        "added_adjustment", "cycle_subset", "fdr")

.sens_row <- function(scenario, description, estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                      p_value = NA_real_, n_unweighted = NA_integer_, automated = FALSE, note = "") {
  data.frame(scenario = scenario, description = description, estimate = estimate, ci_low = ci_low,
            ci_high = ci_high, p_value = p_value, n_unweighted = n_unweighted, automated = automated,
            note = note, stringsAsFactors = FALSE)
}

#' primary: 1-row data.frame(estimate, ci_low, ci_high, p_value, n_unweighted)
#' for the Model 3 continuous-exposure estimate, used as the comparison point
#' for direction-consistency flags (AW-16) and as the cc_vs_mi "CC" arm.
#' interaction_tests: subgroup_forest_table()'s $interaction_tests data.frame
#' (subgroup, p_interaction, df, method[, p_adjusted, p_adj_method]), or NULL
#' when --subgroups was not given. Needed only for the "fdr" token -- every
#' other token ignores it.
sensitivity_menu <- function(prep, exposure, outcome_var, outcome_type, time_var, model3_covars,
                             tokens, primary, effect_type, ratio, alpha = 0.05, outcome_rare = NA,
                             trim_lo = 0.01, trim_hi = 0.99, interaction_tests = NULL, xt = NULL) {
  out <- list()
  null_val <- if (ratio) 1 else 0
  primary_dir <- sign(if (ratio) log(primary$estimate) else primary$estimate)

  unknown <- setdiff(tokens, SENSITIVITY_TOKENS)
  if (length(unknown)) {
    warning(sprintf("sensitivity_menu: unrecognised token(s) ignored: %s", paste(unknown, collapse = ", ")), call. = FALSE)
  }

  if ("trim_1_99" %in% tokens) {
    if (prep$mode == "survey") {
      qtab <- survey::svyquantile(stats::as.formula(paste0("~", exposure)), prep$design,
                                  quantiles = c(trim_lo, trim_hi), ci = FALSE)
      bnd <- as.numeric(qtab[[1]])
    } else {
      bnd <- as.numeric(stats::quantile(prep$data_cc[[exposure]], probs = c(trim_lo, trim_hi), na.rm = TRUE))
    }
    sub <- prep_subset(prep, sprintf("%s >= %.10g & %s <= %.10g", exposure, bnd[1], exposure, bnd[2]),
                       label = sprintf("%s trimmed to [%s, %s]", exposure, trim_lo, trim_hi))
    fit <- tryCatch(assoc_fit(sub, outcome_var, outcome_type, time_var, c(exposure, model3_covars), xt = xt), error = function(e) NULL)
    if (!is.null(fit)) {
      ddf <- if (sub$mode == "survey") tryCatch(survey::degf(sub$design), error = function(e) NA_real_) else NA_real_
      r <- term_rows_from_fit(fit, exposure, ratio = ratio, alpha = alpha, design_df = ddf)
      out[[length(out) + 1]] <- .sens_row("trim_1_99",
        sprintf("Participants with %s below the %.0fth or above the %.0fth percentile were excluded and Model 3 was refit.",
                exposure, 100 * trim_lo, 100 * trim_hi),
        r$estimate[1], r$ci_low[1], r$ci_high[1], r$p_value[1], sub$n_cc, automated = TRUE)
    }
  }

  if ("unweighted" %in% tokens) {
    if (prep$mode == "survey") {
      d <- prep$data_cc
      # BUG HISTORY (acceptance gate 2026-08-23 blocker 1): this branch used to
      # build its OWN stats::glm()/coxph() from sprintf(), which meant it was
      # the one fit path in the module that never saw `xt` -- so a
      # --weights + --offset run silently refitted the rate model WITHOUT the
      # exposure-time offset and printed a bare count log-linear coefficient
      # (IRR 1.782) in the IRR column of a reader-facing table next to the
      # correct 2.198. P3 sec 5.2 MUST rule 10 says the offset appears exactly
      # once in EVERY fit path, and MUST rule 2 says one declared cohort and
      # one declared estimand. It now goes through the same assoc_fit() as
      # every other refit, on a plain-mode view of the frozen analysis rows,
      # carrying `xt` unchanged (same offset, same selected count family).
      # With xt = NULL this reproduces the previous formula and family
      # character for character, so legacy survey runs are unmoved.
      prep_unweighted <- list(mode = "plain", design = NULL, data_cc = d,
                              n_total = prep$n_total %||% nrow(d), n_cc = nrow(d),
                              n_dropped = 0L, needed = prep$needed)
      fit <- tryCatch(assoc_fit(prep_unweighted, outcome_var, outcome_type, time_var,
                                c(exposure, model3_covars), xt = xt),
                      error = function(e) NULL)
      if (!is.null(fit)) {
        r <- term_rows_from_fit(fit, exposure, ratio = ratio, alpha = alpha, design_df = NA_real_)
        out[[length(out) + 1]] <- .sens_row("unweighted",
          paste0("The primary complex-survey design was ignored and Model 3 was refit as an ordinary (unweighted) regression on the same analysis rows, as a check on how much the survey weights change the conclusion.",
                 if (!is.null(xt) && identical(xt$mode, "rate"))
                   " The exposure-time offset and the selected count family were carried over unchanged, so this row is the same estimand as the primary estimate." else ""),
          r$estimate[1], r$ci_low[1], r$ci_high[1], r$p_value[1], nrow(d), automated = TRUE)
      }
    } else {
      out[[length(out) + 1]] <- .sens_row("unweighted",
        "The primary analysis is already unweighted; this scenario is a no-op.",
        primary$estimate, primary$ci_low, primary$ci_high, primary$p_value, primary$n_unweighted, automated = TRUE,
        note = "Primary analysis had no survey design declared.")
    }
  }

  if ("evalue" %in% tokens) {
    # A9: a Cox HR is also rare-outcome dependent (EValue::evalues.HR(rare=)),
    # so cox is refused without an explicit --outcome-rare exactly like logistic.
    if (is.na(outcome_rare) && outcome_type %in% c("logistic", "cox")) {
      .ac_stop("MS_INVALID_PARAMETER", sprintf(
        "--sensitivity evalue with a %s outcome requires an explicit --outcome-rare true|false (P0-assoc-workflow.md sec 4's E-value rule: rare= must never default silently, it can move the E-value from 2.53 to 4.40 for the same %s).",
        if (identical(outcome_type, "cox")) "Cox (hazard ratio)" else "logistic",
        if (identical(outcome_type, "cox")) "HR" else "OR"))
    }
    ev <- evalue_row(primary, outcome_type, outcome_rare)
    out[[length(out) + 1]] <- .sens_row("evalue", ev$description, NA_real_, NA_real_, NA_real_, NA_real_,
                                        primary$n_unweighted, automated = TRUE, note = ev$note)
  }

  if ("fdr" %in% tokens) {
    # BUG HISTORY (audit-findings.md B2): "fdr" used to be listed in
    # SENSITIVITY_TOKENS (so it never warned as unrecognised) yet had NO
    # branch here and no entry in placeholder_specs -- it silently produced
    # zero rows in *_sensitivity_summary.csv, left p_adjusted/p_adj_method
    # NA everywhere, and STILL switched off the AW-02/AW-09 blocking rules
    # in assoc_qc.R (which key only on "fdr" %in% sensitivity_tokens). A
    # guardrail whose documented remedy is a no-op is worse than no
    # guardrail. Multiplicity correction is now actually applied (BH,
    # run_assoc.R computes it into sg$interaction_tests$p_adjusted BEFORE
    # this function is called, and passes that table in as
    # `interaction_tests`) across the K subgroup interaction P values --
    # the one family of repeated tests this module runs per P0 sec 6/AW-02/
    # AW-09. P0 sec 10 MUST rule 7 (2026-08-14 errata) requires BOTH the raw
    # and the FDR-adjusted P to be reported once FDR is enabled; both are
    # kept, never overwritten (see tables/*_interaction_tests.csv).
    if (is.data.frame(interaction_tests) && nrow(interaction_tests) &&
        "p_adjusted" %in% names(interaction_tests) && any(!is.na(interaction_tests$p_adjusted))) {
      k_it <- nrow(interaction_tests)
      n_sig_raw <- sum(interaction_tests$p_interaction < alpha, na.rm = TRUE)
      n_sig_adj <- sum(interaction_tests$p_adjusted < alpha, na.rm = TRUE)
      out[[length(out) + 1]] <- .sens_row("fdr",
        sprintf(paste0("Benjamini-Hochberg false discovery rate correction was applied across the %d ",
                       "pre-specified subgroup interaction tests (P for interaction). %d of %d were ",
                       "nominally significant (raw P < %s) before correction, versus %d after; both the ",
                       "raw and FDR-adjusted P for interaction are reported in tables/*_interaction_tests.csv."),
                k_it, n_sig_raw, k_it, format(alpha, scientific = FALSE, trim = TRUE), n_sig_adj),
        NA_real_, NA_real_, NA_real_, NA_real_, NA_integer_, automated = TRUE,
        note = "BH-adjusted P values (p_adjusted) sit alongside the raw P values (p_interaction) in tables/*_interaction_tests.csv; neither overwrites the other.")
    } else {
      out[[length(out) + 1]] <- .sens_row("fdr",
        "FDR correction (--sensitivity ...,fdr) was requested but there were no subgroup interaction tests to adjust (no --subgroups declared, or none could be estimated); no P values were adjusted.",
        NA_real_, NA_real_, NA_real_, NA_real_, NA_integer_, automated = FALSE,
        note = "no-op: no interaction_tests available to adjust")
    }
  }

  if ("cc_vs_mi" %in% tokens) {
    out[[length(out) + 1]] <- .sens_row("cc_vs_mi (complete-case arm)",
      "Complete-case analysis (the primary analysis restated for direct comparison against a multiple-imputation arm).",
      primary$estimate, primary$ci_low, primary$ci_high, primary$p_value, primary$n_unweighted, automated = TRUE)
    out[[length(out) + 1]] <- .sens_row("cc_vs_mi (multiple-imputation arm)",
      "Multiple imputation (design built inside each of M imputed data sets, then combined with Rubin's rules via mitools::MIcombine()) is NOT implemented in this engine version. See references/troubleshooting.md for the exact mitools + survey recipe and the four wrong orderings it must not collapse into.",
      NA_real_, NA_real_, NA_real_, NA_real_, NA_integer_, automated = FALSE,
      note = "placeholder -- not automated in this engine version")
  }

  placeholder_specs <- list(
    exclude_early_events = "Deaths/events occurring within the first [N] year(s) of follow-up were excluded in a sensitivity analysis to address potential reverse causation.",
    exclude_baseline_disease = "Participants with a self-reported history of [OUTCOME-RELATED DISEASE] at baseline were excluded in a sensitivity analysis to reduce the possibility of reverse causation.",
    exclude_special_population = "Sensitivity analyses were repeated after excluding pregnant women, participants with a history of cancer, and [other relevant exclusion].",
    alt_exposure_coding = sprintf("%s was additionally modelled per one standard deviation increment and after natural-log transformation to assess sensitivity to coding choice.", exposure),
    added_adjustment = "[VARIABLE], excluded from the primary model because of missingness exceeding [X]%, was added back in a sensitivity analysis restricted to participants with complete data on it (n=[N]).",
    cycle_subset = "Analyses were repeated separately within each NHANES cycle to assess temporal consistency of the association.")
  for (tok in intersect(tokens, names(placeholder_specs))) {
    out[[length(out) + 1]] <- .sens_row(tok, placeholder_specs[[tok]], NA_real_, NA_real_, NA_real_, NA_real_,
                                        NA_integer_, automated = FALSE, note = "placeholder -- fill in brackets and run manually")
  }

  tab <- if (length(out)) do.call(rbind, out) else
    data.frame(scenario = character(0), description = character(0), estimate = numeric(0), ci_low = numeric(0),
              ci_high = numeric(0), p_value = numeric(0), n_unweighted = integer(0), automated = logical(0),
              note = character(0), stringsAsFactors = FALSE)
  if (nrow(tab)) {
    dir <- .sens_direction(tab$estimate, ratio)
    tab$direction_consistent <- ifelse(is.na(tab$estimate), NA,
                                       (dir == primary_dir) | (primary_dir == 0 & dir == 0))
  } else {
    tab$direction_consistent <- logical(0)
  }
  tab
}

#' E-value for the primary Model 3 estimate (VanderWeele & Ding 2017, via the
#' EValue package). A9: a Cox HR goes through evalues.HR(rare=) and a logistic
#' OR through evalues.OR(rare=), so rare must be explicitly TRUE/FALSE for both
#' -- see the MS_INVALID_PARAMETER check in sensitivity_menu() above, which is
#' where this is actually enforced. A Poisson IRR keeps evalues.RR().
evalue_row <- function(primary, outcome_type, rare = NA) {
  if (!requireNamespace("EValue", quietly = TRUE)) {
    message("evalue_row: package 'EValue' not found, installing from cloud.r-project.org ...")
    utils::install.packages("EValue", repos = "https://cloud.r-project.org")
  }
  if (outcome_type == "poisson") {
    ev <- EValue::evalues.RR(est = primary$estimate, lo = primary$ci_low, hi = primary$ci_high)
  } else if (outcome_type == "cox") {
    # A9: evalues.HR() with the stated rare/common assumption (the old
    # evalues.RR() call silently treated every Cox outcome as rare).
    ev <- EValue::evalues.HR(est = primary$estimate, lo = primary$ci_low, hi = primary$ci_high, rare = isTRUE(rare))
  } else if (outcome_type == "logistic") {
    ev <- EValue::evalues.OR(est = primary$estimate, lo = primary$ci_low, hi = primary$ci_high, rare = isTRUE(rare))
  } else {
    return(list(description = "E-value is not defined for a linear (mean-difference) outcome; skipped.",
               note = "not applicable to a difference-scale effect"))
  }
  m <- as.data.frame(ev)
  e_point <- m["E-values", "point"]
  # BUG HISTORY (audit-findings.md M3): EValue::evalues.RR()/evalues.OR() put
  # the CI-bound E-value in the "lower" column when the CI is entirely ABOVE
  # the null (RR/OR > 1, so the bound closest to the null is the lower CI
  # bound) and in the "upper" column when the CI is entirely BELOW the null
  # (RR/OR < 1, so the bound closest to the null is the upper CI bound) --
  # `lower`/`upper` name which CI bound the E-value was computed FROM, not
  # which side of a fixed layout it lives in. Reading only "lower"
  # unconditionally produced NA (rendered as "not applicable, the interval
  # crosses the null") for every protective association, even when the CI
  # excluded the null just as validly as a harmful one. The correct rule:
  # whichever of lower/upper is non-NA IS the CI-bound E-value. When the CI
  # genuinely straddles the null, EValue fills that side with exactly 1.00
  # (VanderWeele & Ding's own convention: no unmeasured confounding is
  # needed to explain an already-null-crossing CI), NOT NA -- verified
  # empirically against EValue 4.1.4 (est=1.10, lo=0.90, hi=1.30 ->
  # lower=1.000000, not NA), so that case is handled correctly by the normal
  # branch below and never needs the "not estimable" fallback.
  has_lower <- "lower" %in% colnames(m) && !is.na(m["E-values", "lower"])
  has_upper <- "upper" %in% colnames(m) && !is.na(m["E-values", "upper"])
  e_ci <- if (has_lower) m["E-values", "lower"] else if (has_upper) m["E-values", "upper"] else NA_real_
  # A9: the rare/common assumption is part of the stated result for OR and HR.
  rare_txt <- if (outcome_type %in% c("logistic", "cox"))
    sprintf(" (the outcome was treated as %s)", if (isTRUE(rare)) "rare" else "common") else ""
  list(description = sprintf(
    "E-value for the point estimate was %.2f; for the confidence interval bound closest to the null, %s%s.",
    e_point, if (is.na(e_ci)) "not estimable" else sprintf("%.2f", e_ci), rare_txt),
    note = sprintf("point=%.3f, ci_bound=%s%s", e_point, if (is.na(e_ci)) "NA" else sprintf("%.3f", e_ci),
                   if (outcome_type %in% c("logistic", "cox")) sprintf(", rare=%s", isTRUE(rare)) else ""))
}

# ===================================================== 10. RCS hand-off ====

#' Build the equivalent rcs-analysis CLI call for this run's exposure/outcome/
#' Model-3 covariates/design (P0 sec 7: "RCS is assoc-workflow's fifth
#' action" -- same spec, same design_cc, so the curve and this module's
#' tables can never silently diverge). Only ever WRITES the command; it does
#' not execute rcs-analysis itself unless the caller passes run = TRUE.
#'
#' `var_labels` is this module's own --labels/--labels-file map (column ->
#' display name). rcs-analysis speaks a different label dialect
#' (--exposure-label / --outcome-label / --covar-labels, audit-0902 F-4), so
#' the map is TRANSLATED here rather than dropped: without it the handed-off
#' run fires rcs's RC-17 on its first line and prints raw column names on
#' every reader-facing surface (audit-0902 F-7).
#'
#' Returns a length-1 character command. `attr(., "labels_note")` carries a
#' human-readable reason whenever part of the map could not be translated,
#' so the caller can say so on the console -- the command file itself stays
#' exactly one line, which is what makes it runnable verbatim.
rcs_handoff_command <- function(rcs_script_path, data_path, exposure, outcome_var, outcome_type,
                                time_var, model3_covars, weights, svy_strata, svy_psu, outdir, prefix,
                                var_labels = NULL) {
  args <- c("--data", shQuote(data_path), "--exposure", exposure, "--outcome", outcome_var, "--model", outcome_type)
  if (identical(outcome_type, "cox")) args <- c(args, "--time", time_var)
  if (length(model3_covars)) args <- c(args, "--covars", paste(model3_covars, collapse = ","))
  if (!is.null(weights)) args <- c(args, "--weights", weights, "--svy-strata", svy_strata, "--svy-psu", svy_psu)
  note <- NULL
  if (!is.null(var_labels) && length(var_labels)) {
    lbl <- function(v) unname(apply_var_labels(v, var_labels))
    e_lab <- lbl(exposure)
    o_lab <- lbl(outcome_var)
    if (!identical(e_lab, exposure)) args <- c(args, "--exposure-label", shQuote(e_lab))
    if (!identical(o_lab, outcome_var)) args <- c(args, "--outcome-label", shQuote(o_lab))
    if (length(model3_covars)) {
      c_lab <- lbl(model3_covars)
      # rcs-analysis splits --covar-labels on a literal comma and then demands
      # a 1:1 count against --covars, so a display name that itself contains a
      # comma ("Age, years") cannot be encoded in that flag at all. Emitting it
      # anyway would turn a missing label into a hard RCS_INVALID_PARAMETER,
      # which is worse than the defect being fixed, so the flag is withheld and
      # the reason is reported to the caller.
      if (any(c_lab != as.character(model3_covars))) {
        if (any(grepl(",", c_lab, fixed = TRUE))) {
          note <- paste0("--covar-labels was not written: the display name(s) ",
                         paste(sprintf("'%s'", c_lab[grepl(",", c_lab, fixed = TRUE)]), collapse = ", "),
                         " contain a comma, which is rcs-analysis's own list separator.")
        } else {
          args <- c(args, "--covar-labels", shQuote(paste(c_lab, collapse = ",")))
        }
      }
    }
  }
  cmd <- paste(c("Rscript", shQuote(rcs_script_path), args), collapse = " ")
  attr(cmd, "labels_note") <- note
  cmd
}

# =========================================== 11. P3 extension: shared glue ===
#
# research/phase3/P3-assoc-extensions.md. Everything below is reached ONLY
# when run_assoc.R built an `xt` descriptor, i.e. only when --offset or
# --cluster was passed. `xt` is a plain list:
#
#   mode               "rate" | "cluster"
#   -- rate --
#   offset_var         raw positive exposure-time column (engine adds log())
#   rate_unit          numeric multiplier for DISPLAYED crude rates only
#   offset_unit_label  reader-facing denominator noun ("device-days", ...)
#   requested_family   "auto" | "poisson" | "quasipoisson" | "negative-binomial"
#   family             the family actually selected, fixed once for the run
#   -- cluster --
#   cluster_var        cluster ID column (nominal, never a numeric trend)
#   cluster_method     "glmm" | "gee"
#   glmm_engine        "lme4" | "GLMMadaptive"
#   gee_se             "san.se" | "jack" | "j1s" | "fij"
#   estimand           reader-facing estimand label

.MOR_Z75 <- 0.67448975  # qnorm(0.75), P3 sec 1.2's declared constant

#' Extension fields folded into model_spec_hash() (P3 sec 5.1 MUST rule 6).
#' NULL for a legacy run, which is what keeps every legacy hash unchanged.
xt_hash_extra <- function(xt) {
  if (is.null(xt)) return(NULL)
  c(paste0("mode=", xt$mode %||% ""),
    paste0("offset=", xt$offset_var %||% ""),
    paste0("rate_unit=", if (is.null(xt$rate_unit)) "" else format(xt$rate_unit, scientific = FALSE, trim = TRUE)),
    paste0("offset_unit_label=", xt$offset_unit_label %||% ""),
    paste0("requested_family=", xt$requested_family %||% ""),
    paste0("selected_family=", xt$family %||% ""),
    paste0("cluster=", xt$cluster_var %||% ""),
    paste0("cluster_method=", xt$cluster_method %||% ""),
    paste0("glmm_engine=", xt$glmm_engine %||% ""),
    paste0("gee_se=", xt$gee_se %||% ""))
}

#' The `test_name` recorded on every effect-table row. The xt = NULL branch is
#' character-for-character the expression that was inlined at the three
#' model_progression() call sites before this extension existed.
.ac_test_name <- function(prep, outcome_type, xt = NULL) {
  if (is.null(xt)) {
    return(if (prep$mode == "survey") (if (outcome_type == "cox") "svycoxph" else "svyglm")
           else (if (outcome_type == "cox") "coxph" else "glm"))
  }
  if (identical(xt$mode, "rate")) {
    if (identical(prep$mode, "survey")) return("svyglm_quasipoisson")
    return(switch(xt$family,
      "poisson" = "glm_poisson", "quasipoisson" = "glm_quasipoisson",
      "negative-binomial" = "glm.nb", "glm_poisson"))
  }
  if (identical(xt$cluster_method, "glmm")) "glmer" else "geeglm"
}

#' Reader-facing estimand string for a cluster route (P3 sec 5.3 MUST rule 29).
cluster_estimand_label <- function(cluster_method) {
  if (identical(cluster_method, "glmm")) "cluster-specific (conditional)" else "population-averaged (marginal)"
}

#' Short family name used in prose/axis text (P3 sec 8.2 {SELECTED_FAMILY_SHORT}).
#'
#' BUG HISTORY (acceptance gate 2026-08-23 blocker 2): both helpers used to
#' return the design-based name for EVERY family as soon as survey_mode was
#' TRUE, ignoring their own `family` argument. The label follows the family,
#' not the survey mode: under a survey design the PRIMARY fit is design-based
#' quasi-Poisson, but the unweighted Poisson mean model kept alongside it as
#' the Pearson-dispersion basis is still a Poisson fit and still has a real
#' likelihood AIC. Mislabelling it produced a Table 5 with two identically
#' named rows, one of them carrying an AIC directly above a footnote saying
#' quasi-Poisson never gets one, and two duplicate `count_family:` scenarios
#' in *_sensitivity_summary.md. The design-based prefix is therefore applied
#' only to the quasipoisson row.
count_family_short <- function(family, survey_mode = FALSE) {
  if (isTRUE(survey_mode) && identical(family, "quasipoisson")) return("design-based quasi-Poisson")
  switch(family, "poisson" = "Poisson", "quasipoisson" = "quasi-Poisson",
         "negative-binomial" = "negative-binomial", family)
}

count_family_long <- function(family, survey_mode = FALSE) {
  if (isTRUE(survey_mode) && identical(family, "quasipoisson")) return("design-based quasi-Poisson regression")
  switch(family,
    "poisson" = "Poisson regression",
    "quasipoisson" = "quasi-Poisson regression",
    "negative-binomial" = "negative-binomial regression", family)
}

#' Deterministic row order for a GEE fit: cluster ID first (geepack requires
#' contiguous IDs -- P3 sec 9 landmine 13), then a canonical within-cluster key
#' built from the model variables' full-precision character forms. Ordering on
#' the data VALUES rather than on the incoming row positions is what makes a
#' permuted input produce a bit-identical fit; `order(..., method = "radix")`
#' is deterministic and locale-independent.
.ac_gee_order <- function(d, cluster_var, model_vars) {
  vars <- unique(model_vars[model_vars %in% names(d)])
  vars <- setdiff(vars, cluster_var)
  key <- if (length(vars)) {
    do.call(paste, c(lapply(vars, function(v) as.character(d[[v]])), list(sep = "\r")))
  } else rep("", nrow(d))
  order(as.character(d[[cluster_var]]), key, method = "radix")
}

# ================================ 12. P3 extension: the rate/cluster fitter ==

#' The single fitter every extension code path goes through -- Model 1/2/3,
#' the quantile-group factor, the trend score, each subgroup stratum, and each
#' sensitivity refit (P3 sec 5.2 MUST rule 10 / sec 5.3 MUST rule 24: the
#' offset, and the cluster method/engine, are constant across ALL of them).
.ac_fit_ext <- function(prep, outcome_var, outcome_type, time_var, rhs_terms, xt) {
  terms_use <- if (length(rhs_terms)) rhs_terms else "1"

  if (identical(xt$mode, "rate")) {
    # reformulate() (not sprintf-into-as.formula) per P3 sec 5.1 MUST rule 4:
    # it back-quotes a non-syntactic column name instead of pasting raw text
    # into executable R. The offset appears EXACTLY once and is log()ged here,
    # never upstream -- --offset names the RAW denominator (P3 sec 1.1).
    form <- stats::reformulate(c(terms_use, sprintf("offset(log(%s))", xt$offset_var)),
                               response = outcome_var)
    if (identical(prep$mode, "survey")) {
      des <- prep$design
      old_lonely <- getOption("survey.lonely.psu")
      options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
      on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
      fit <- survey::svyglm(form, design = des, family = stats::quasipoisson(link = "log"))
    } else {
      d <- prep$data_cc
      fit <- switch(xt$family,
        "poisson" = stats::glm(form, data = d, family = stats::poisson(link = "log")),
        "quasipoisson" = stats::glm(form, data = d, family = stats::quasipoisson(link = "log")),
        "negative-binomial" = MASS::glm.nb(form, data = d),
        .ac_stop("MS_INVALID_PARAMETER", sprintf("unknown count family '%s'.", xt$family)))
    }
    if (inherits(fit, "glm") && isFALSE(fit$converged)) {
      .ac_stop("MS_MODEL_DID_NOT_CONVERGE",
        "the rate model failed to converge. Common causes: an exposure-time denominator on a wildly different scale from the counts, a near-constant outcome, or extreme covariate scaling.")
    }
    return(fit)
  }

  # ---- clustered binary ----------------------------------------------------
  if (identical(prep$mode, "survey")) {
    .ac_stop("MS_INVALID_PARAMETER",
      "a complex survey design cannot be combined with --cluster in this version (P3 sec 4.2): probability weights are not silently reinterpreted as GLMM prior weights or GEE frequency weights.")
  }
  d <- prep$data_cc
  cl <- xt$cluster_var

  if (identical(xt$cluster_method, "glmm")) {
    if (!identical(xt$glmm_engine, "lme4")) {
      .ac_stop("MS_MISSING_PACKAGE", sprintf(
        "--glmm-engine %s was requested but package '%s' is not installed on this host. Re-run with --glmm-engine lme4 (installed, the documented alternative); the engine is provenance-relevant and is never silently substituted (P3 sec 5.3 MUST rule 26).",
        xt$glmm_engine, xt$glmm_engine))
    }
    form <- stats::reformulate(c(terms_use, sprintf("(1 | %s)", cl)), response = outcome_var)
    ctrl <- lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000L))
    fit <- lme4::glmer(form, data = d, family = stats::binomial(link = "logit"),
                       nAGQ = 1L, control = ctrl)
    return(fit)
  }

  # GEE: contiguous, canonically ordered cluster IDs, robust sandwich by default.
  ord <- .ac_gee_order(d, cl, c(outcome_var, terms_use))
  d2 <- d[ord, , drop = FALSE]
  # Stable original-row key (P3 sec 5.3 MUST rule 27). Nothing row-level is
  # emitted by this module today, so this exists so that a future row-level
  # artefact can restore input order rather than silently shipping GEE's
  # cluster-sorted order.
  d2[[".ac_row_key"]] <- ord
  d2[[".ac_clid"]] <- factor(as.character(d2[[cl]]), levels = unique(as.character(d2[[cl]])))
  form <- stats::reformulate(terms_use, response = outcome_var)
  fit <- geepack::geeglm(form, id = .ac_clid, data = d2,
                         family = stats::binomial(link = "logit"),
                         corstr = "exchangeable", std.err = xt$gee_se)
  fit
}

#' Joint exposure x subgroup interaction test for the extension routes
#' (P3 sec 5.3 MUST rule 36). GLMM gets a likelihood-ratio comparison of two
#' nested ML fits with the identical random structure and rows; GEE gets a
#' robust joint Wald test built from the fitted coefficient vector and its
#' sandwich covariance -- never anova()/LRT language, which an
#' estimating-equations fit does not support (P3 sec 9 landmine 12).
.ac_interaction_test_ext <- function(prep, outcome_var, time_var, exposure,
                                     subgroup_var, adj_covars, xt) {
  full_terms <- c(sprintf("%s*%s", exposure, subgroup_var), adj_covars)
  red_terms  <- c(exposure, subgroup_var, adj_covars)

  if (identical(xt$mode, "rate")) {
    if (identical(prep$mode, "survey")) {
      des <- prep$design
      old_lonely <- getOption("survey.lonely.psu")
      options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
      on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
      ff <- tryCatch(.ac_fit_ext(prep, outcome_var, "poisson", time_var, full_terms, xt),
                     error = function(e) NULL)
      if (is.null(ff)) return(NULL)
      tt <- tryCatch(survey::regTermTest(ff, stats::as.formula(paste0("~", exposure, ":", subgroup_var)),
                                         method = "Wald", df = survey::degf(des)),
                     error = function(e) NULL)
      if (is.null(tt)) return(NULL)
      return(list(p = as.numeric(tt$p[1]), df = tt$df %||% NA_real_,
                  method = "wald_f_design_df_quasipoisson_offset"))
    }
    f0 <- tryCatch(.ac_fit_ext(prep, outcome_var, "poisson", time_var, red_terms, xt), error = function(e) NULL)
    f1 <- tryCatch(.ac_fit_ext(prep, outcome_var, "poisson", time_var, full_terms, xt), error = function(e) NULL)
    if (is.null(f0) || is.null(f1)) return(NULL)
    # quasi-Poisson has no likelihood, so its nested comparison is an F test on
    # the scaled deviance; Poisson and negative binomial keep the LRT.
    test <- if (identical(xt$family, "quasipoisson")) "F" else "LRT"
    a <- tryCatch(suppressWarnings(stats::anova(f0, f1, test = test)), error = function(e) NULL)
    if (is.null(a)) return(NULL)
    pcol <- grep("^Pr", colnames(a), value = TRUE)
    if (!length(pcol)) return(NULL)
    return(list(p = a[[pcol[1]]][2], df = a$Df[2] %||% NA_real_,
                method = sprintf("%s_%s_offset", if (identical(test, "F")) "f_test" else "lrt", xt$family)))
  }

  # ---- clustered binary ----------------------------------------------------
  if (identical(xt$cluster_method, "glmm")) {
    f0 <- tryCatch(suppressWarnings(.ac_fit_ext(prep, outcome_var, "logistic", time_var, red_terms, xt)),
                   error = function(e) NULL)
    f1 <- tryCatch(suppressWarnings(.ac_fit_ext(prep, outcome_var, "logistic", time_var, full_terms, xt)),
                   error = function(e) NULL)
    if (is.null(f0) || is.null(f1)) return(NULL)
    a <- tryCatch(suppressMessages(stats::anova(f0, f1)), error = function(e) NULL)
    if (is.null(a)) return(NULL)
    pcol <- grep("^Pr", colnames(a), value = TRUE)
    dcol <- grep("Df", colnames(a), value = TRUE)
    if (!length(pcol)) return(NULL)
    return(list(p = a[[pcol[1]]][2],
                df = if (length(dcol)) a[[dcol[1]]][2] else NA_real_,
                method = "lrt_glmm_random_intercept"))
  }

  f1 <- tryCatch(.ac_fit_ext(prep, outcome_var, "logistic", time_var, full_terms, xt), error = function(e) NULL)
  f0 <- tryCatch(.ac_fit_ext(prep, outcome_var, "logistic", time_var, red_terms, xt), error = function(e) NULL)
  if (is.null(f0) || is.null(f1)) return(NULL)
  cv <- .ac_coef_vcov(f1)
  idx <- which(!(names(cv$b) %in% names(.ac_coef_vcov(f0)$b)))
  if (!length(idx)) return(NULL)
  bb <- cv$b[idx]; VV <- cv$V[idx, idx, drop = FALSE]
  if (any(!is.finite(bb)) || any(!is.finite(VV))) return(NULL)
  W <- tryCatch(as.numeric(t(bb) %*% solve(VV) %*% bb), error = function(e) NA_real_)
  if (!is.finite(W)) return(NULL)
  list(p = stats::pchisq(W, df = length(idx), lower.tail = FALSE),
       df = length(idx), method = "robust_joint_wald_gee")
}

# ========================= 13. P3 extension: rate validation and diagnostics =

#' Row-level validity of the raw exposure-time denominator (P3 sec 5.2 MUST
#' rule 9). Never rounds, never takes an absolute value, never adds an
#' epsilon, and never applies a second logarithm. Returns a logical vector:
#' TRUE = this row's offset is usable.
#'
#' RULING (the spec leaves the boundary to the builder; clinical-community
#' convention is complete-case discipline, matching the rest of this module):
#' a NON-NUMERIC denominator column, or a column with no usable row at all, is
#' a hard MS_INVALID_PARAMETER, because neither can be repaired by dropping
#' rows. Individual missing / nonfinite / non-positive rows follow the
#' declared AW-18 exclusion path instead of aborting the run -- and because
#' they are excluded BEFORE prep_analysis() freezes the analysis set, log(0),
#' log(negative) and a nonfinite model matrix can never reach a fitter.
rate_offset_ok <- function(data, offset_var) {
  v <- data[[offset_var]]
  if (!is.numeric(v)) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--offset %s must name a NUMERIC column of raw, positive exposure time (person-days, device-days, ...); it is %s. --offset never accepts an already log-transformed denominator: the engine applies log() itself, exactly once.",
      offset_var, class(v)[1]))
  }
  ok <- !is.na(v) & is.finite(v) & v > 0
  if (!any(ok)) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--offset %s has no finite positive value; log(0) and log(negative) are not defined, so no rate model can be fitted.", offset_var))
  }
  ok
}

#' The count outcome must be a finite, non-negative, integer-valued numeric
#' column on the rows that will actually be fitted.
rate_outcome_validate <- function(data, outcome_var, keep) {
  y <- data[[outcome_var]][keep]
  if (!is.numeric(y)) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--model poisson --offset requires a NUMERIC event-count outcome; '%s' is %s.", outcome_var, class(y)[1]))
  }
  y <- y[!is.na(y)]
  if (any(!is.finite(y)) || any(y < 0) || any(abs(y - round(y)) > 1e-8)) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--model poisson --offset requires '%s' to hold finite, non-negative, integer-valued event counts; the column contains a value that is not one. No automatic rounding is applied.", outcome_var))
  }
  invisible(TRUE)
}

.ac_pearson <- function(fit) {
  pr <- tryCatch(stats::residuals(fit, type = "pearson"), error = function(e) NULL)
  df <- tryCatch(stats::df.residual(fit), error = function(e) NA_real_)
  if (is.null(pr) || !is.finite(df) || df <= 0) {
    return(list(chisq = NA_real_, df = NA_real_, phi = NA_real_))
  }
  cs <- sum(pr^2, na.rm = TRUE)
  list(chisq = cs, df = as.numeric(df), phi = cs / df)
}

.ac_count_row <- function(family, role, fit, exposure, alpha, hash, reason,
                          phi_override = NA_real_, converged = NA, cmsg = NA_character_,
                          theta = NA_real_) {
  pe <- .ac_pearson(fit)
  # A11: a survey fit's IRR row must use the same design-df t reference as the
  # Model 3 row (it used to fall through to the Wald z here).
  ddf_cnt <- if (!is.null(fit) && inherits(fit, "svyglm"))
    tryCatch(survey::degf(fit$survey.design), error = function(e) NA_real_) else NA_real_
  r <- if (is.null(fit)) NULL else
    term_rows_from_fit(fit, exposure, ratio = TRUE, alpha = alpha, design_df = ddf_cnt)
  # A quasi-likelihood fit has no likelihood AIC under this contract
  # (P3 sec 1.1 rule 4 / sec 9 landmine 5): never invent one to compare.
  ll <- if (identical(family, "quasipoisson")) NA_real_ else
    tryCatch(as.numeric(stats::logLik(fit)), error = function(e) NA_real_)
  aic <- if (identical(family, "quasipoisson")) NA_real_ else
    tryCatch(as.numeric(stats::AIC(fit)), error = function(e) NA_real_)
  cv <- if (is.null(fit)) NULL else tryCatch(.ac_coef_vcov(fit), error = function(e) NULL)
  b <- if (!is.null(cv) && exposure %in% names(cv$b)) unname(cv$b[exposure]) else NA_real_
  s <- if (!is.null(cv) && exposure %in% names(cv$b)) unname(sqrt(diag(cv$V))[exposure]) else NA_real_
  data.frame(
    family = family, role = role,
    converged = if (is.na(converged)) tryCatch(isTRUE(fit$converged), error = function(e) NA) else converged,
    convergence_message = if (is.na(cmsg)) "" else cmsg,
    n = tryCatch(length(stats::residuals(fit, type = "pearson")), error = function(e) NA_integer_),
    residual_df = pe$df,
    pearson_chisq = pe$chisq,
    dispersion_phi = if (is.finite(phi_override)) phi_override else pe$phi,
    logLik = ll, AIC = aic, theta = theta,
    exposure_beta = b, exposure_se = s,
    IRR = if (is.null(r)) NA_real_ else r$estimate[1],
    ci_low = if (is.null(r)) NA_real_ else r$ci_low[1],
    ci_high = if (is.null(r)) NA_real_ else r$ci_high[1],
    p_value = if (is.null(r)) NA_real_ else r$p_value[1],
    selected_reason = reason, model_spec_hash = hash,
    stringsAsFactors = FALSE)
}

#' The ONE place the primary count family is chosen (P3 sec 5.2 MUST rule 11):
#' from the full-cohort Model 3 continuous-exposure fit on the frozen rows.
#' Every downstream fit -- Model 1/2/3, quantiles, trend, subgroups,
#' interaction -- then reuses that family. Subgroup-specific dispersion is
#' diagnostic only and can never switch the estimand row by row.
#'
#' The 1.50 dispersion threshold and the "AIC at least 2 lower" switch are
#' LOW-GRADE IMPLEMENTATION HEURISTICS chosen for determinism and auditability
#' (P3 sec 1.1). They are printed in the report as such and are never
#' described as a clinical or statistical law.
count_family_select <- function(prep, exposure, outcome_var, model3, xt, alpha = 0.05) {
  survey_mode <- identical(prep$mode, "survey")
  requested <- xt$requested_family %||% "auto"
  hash <- model_spec_hash(exposure, outcome_var, model3, n_of(prep), xt_hash_extra(xt))
  rhs <- c(exposure, model3)
  form <- stats::reformulate(c(rhs, sprintf("offset(log(%s))", xt$offset_var)), response = outcome_var)

  # Canonical Poisson mean model, always fitted, always unweighted, always on
  # the frozen rows: this is the transparent numerator/df/ratio basis for
  # Pearson dispersion (P3 sec 5.2 MUST rule 12). Under a survey design it is
  # a DESCRIPTIVE diagnostic only -- the primary fit is design-based
  # quasi-Poisson, and MASS::glm.nb is never given survey weights
  # (P3 sec 9 landmine 7).
  pois <- stats::glm(form, data = prep$data_cc, family = stats::poisson(link = "log"))
  pe <- .ac_pearson(pois)
  phi <- pe$phi
  zero <- zero_excess_diagnostic(pois, prep$data_cc[[outcome_var]])

  cand <- list()
  nb_status <- list(attempted = FALSE, ok = FALSE, reason = "", theta = NA_real_, fit = NULL)

  if (survey_mode) {
    selected <- "quasipoisson"
    reason <- "design-based quasi-Poisson is the primary route whenever a complex survey design is declared; negative-binomial likelihood comparisons are not design-based and were not used."
    xt_s <- xt; xt_s$family <- "quasipoisson"
    svyfit <- .ac_fit_ext(prep, outcome_var, "poisson", NULL, rhs, xt_s)
    cand[[1]] <- .ac_count_row("poisson", "diagnostic", pois, exposure, alpha, hash,
                               "unweighted Poisson mean model, retained only as the Pearson-dispersion basis",
                               converged = isTRUE(pois$converged), cmsg = "")
    cand[[2]] <- .ac_count_row("quasipoisson", "primary", svyfit, exposure, alpha, hash, reason,
                               phi_override = phi, converged = TRUE, cmsg = "")
  } else {
    nbmsg <- character(0)
    want_nb <- (identical(requested, "auto") && is.finite(phi) && phi > 1.50) ||
      identical(requested, "negative-binomial")
    if (want_nb) {
      nb_status$attempted <- TRUE
      nb <- tryCatch(withCallingHandlers(
              MASS::glm.nb(form, data = prep$data_cc),
              warning = function(w) { nbmsg <<- c(nbmsg, conditionMessage(w)); invokeRestart("muffleWarning") }),
            error = function(e) { nbmsg <<- c(nbmsg, conditionMessage(e)); NULL })
      nb_status$fit <- nb
      nb_status$reason <- if (length(nbmsg)) paste(unique(nbmsg), collapse = "; ") else ""
      if (!is.null(nb)) {
        nb_status$theta <- tryCatch(as.numeric(nb$theta), error = function(e) NA_real_)
        nb_status$ok <- isTRUE(nb$converged) && is.finite(nb_status$theta) && nb_status$theta > 0 &&
          !length(nbmsg) && is.finite(suppressWarnings(stats::AIC(nb)))
      }
      if (identical(requested, "negative-binomial") && is.null(nb)) {
        .ac_stop("MS_MODEL_DID_NOT_CONVERGE", sprintf(
          "--count-family negative-binomial was prespecified but MASS::glm.nb did not produce a usable fit (%s). Re-run with --count-family quasipoisson, or revisit the mean model.",
          nb_status$reason))
      }
    }

    aic_p <- tryCatch(as.numeric(stats::AIC(pois)), error = function(e) NA_real_)
    aic_nb <- if (!is.null(nb_status$fit)) tryCatch(as.numeric(stats::AIC(nb_status$fit)), error = function(e) NA_real_) else NA_real_

    if (identical(requested, "auto")) {
      if (!is.finite(phi) || phi <= 1.50) {
        selected <- "poisson"
        reason <- sprintf("auto: Pearson dispersion was %.4f (at or below the prespecified engineering threshold of 1.50), so Poisson was retained.", phi)
      } else if (isTRUE(nb_status$ok) && is.finite(aic_nb) && is.finite(aic_p) && (aic_p - aic_nb) >= 2) {
        selected <- "negative-binomial"
        reason <- sprintf("auto: Pearson dispersion was %.4f (above 1.50); negative binomial converged with finite positive theta (%.4f) and reduced AIC by %.2f (at least 2) relative to Poisson.",
                          phi, nb_status$theta, aic_p - aic_nb)
      } else {
        selected <- "quasipoisson"
        reason <- sprintf("auto: Pearson dispersion was %.4f (above 1.50) and the negative-binomial route did not satisfy the convergence / finite-theta / AIC criteria (%s), so quasi-Poisson was selected.",
                          phi, if (nzchar(nb_status$reason)) nb_status$reason else
                            if (is.finite(aic_nb) && is.finite(aic_p)) sprintf("AIC reduction %.2f is below 2", aic_p - aic_nb) else "negative binomial unavailable")
      }
    } else {
      selected <- requested
      reason <- sprintf("the %s family was prespecified with --count-family; Poisson dispersion diagnostics were retained as a model check (observed Pearson dispersion %.4f).",
                        count_family_short(requested), phi)
    }

    pois_role <- if (identical(selected, "poisson")) "primary" else if (is.finite(phi) && phi > 1.50) "sensitivity" else "diagnostic"
    cand[[length(cand) + 1]] <- .ac_count_row("poisson", pois_role, pois, exposure, alpha, hash,
      if (identical(selected, "poisson")) reason else "canonical Poisson mean model (dispersion basis; shown as a sensitivity estimate whenever an overdispersed family is primary)",
      converged = isTRUE(pois$converged), cmsg = "")

    need_quasi <- identical(selected, "quasipoisson") || (identical(requested, "auto") && is.finite(phi) && phi > 1.50)
    if (need_quasi) {
      xt_q <- xt; xt_q$family <- "quasipoisson"
      qfit <- .ac_fit_ext(prep, outcome_var, "poisson", NULL, rhs, xt_q)
      cand[[length(cand) + 1]] <- .ac_count_row("quasipoisson",
        if (identical(selected, "quasipoisson")) "primary" else "sensitivity",
        qfit, exposure, alpha, hash,
        if (identical(selected, "quasipoisson")) reason else "quasi-Poisson candidate: same Poisson mean model, variance rescaled by the dispersion parameter; it has no likelihood AIC by construction.",
        converged = TRUE, cmsg = "")
    }
    if (!is.null(nb_status$fit)) {
      cand[[length(cand) + 1]] <- .ac_count_row("negative-binomial",
        if (identical(selected, "negative-binomial")) "primary" else "sensitivity",
        nb_status$fit, exposure, alpha, hash,
        if (identical(selected, "negative-binomial")) reason else "negative-binomial candidate: quadratic mean-variance relationship; not selected as primary.",
        converged = isTRUE(nb_status$fit$converged), cmsg = nb_status$reason,
        theta = nb_status$theta)
    }
  }

  tab <- do.call(rbind, cand)
  rownames(tab) <- NULL
  # Exactly one primary row (P3 sec 7.2).
  if (sum(tab$role == "primary") != 1) {
    prim <- which(tab$family == selected)[1]
    tab$role <- ifelse(seq_len(nrow(tab)) == prim, "primary", "sensitivity")
  }
  list(selected = selected, requested = requested, phi = phi,
       pearson_chisq = pe$chisq, residual_df = pe$df, reason = reason,
       diagnostics = tab, nb = nb_status, zero = zero,
       poisson_fit = pois, survey_mode = survey_mode,
       aic_poisson = tryCatch(as.numeric(stats::AIC(pois)), error = function(e) NA_real_))
}

#' Observed zero fraction versus the mean Poisson-predicted zero probability
#' (P3 sec 5.2 MUST rule 21 / AW-26). A diagnostic only -- zero-inflated and
#' hurdle models remain out of scope, and nothing here silently refits
#' (P3 sec 9 landmine 9).
zero_excess_diagnostic <- function(poisson_fit, y) {
  mu <- tryCatch(stats::fitted(poisson_fit), error = function(e) NULL)
  if (is.null(mu) || !length(y)) return(list(observed = NA_real_, expected = NA_real_, excess = NA_real_))
  y <- y[seq_len(min(length(y), length(mu)))]
  obs <- mean(y == 0, na.rm = TRUE)
  exp_z <- mean(exp(-mu), na.rm = TRUE)
  list(observed = obs, expected = exp_z, excess = obs - exp_z)
}

#' Crude incidence density: RATIO OF SUMS (P3 sec 5.2 MUST rule 16 / sec 9
#' landmine 3), never the mean of row-level rates, with exact one-sample
#' Poisson limits for the count (MUST rule 17). A zero-event stratum keeps
#' rate 0 and a finite one-sided upper limit; it is never dropped and no
#' continuity correction is added.
crude_incidence_table <- function(prep, exposure, outcome_var, qinfo, xt, alpha, hash,
                                  var_labels = NULL) {
  d <- prep$data_cc
  y <- d[[outcome_var]]
  tt <- d[[xt$offset_var]]
  grp <- as.character(qinfo$group)
  rows <- list()
  one <- function(stratum_type, raw, display, idx) {
    ev <- as.integer(round(sum(y[idx], na.rm = TRUE)))
    ti <- sum(tt[idx], na.rm = TRUE)
    if (!is.finite(ti) || ti <= 0) {
      return(data.frame(stratum_type = stratum_type, stratum_raw = raw, stratum_display = display,
                        events = ev, exposure_time = ti, rate_unit = xt$rate_unit,
                        offset_unit_label = xt$offset_unit_label, incidence_density = NA_real_,
                        ci_low = NA_real_, ci_high = NA_real_, ci_level = 1 - alpha,
                        ci_method = "exact Poisson", n_rows = sum(idx), model_spec_hash = hash,
                        stringsAsFactors = FALSE))
    }
    pt <- stats::poisson.test(ev, T = ti, conf.level = 1 - alpha)
    data.frame(stratum_type = stratum_type, stratum_raw = raw, stratum_display = display,
               events = ev, exposure_time = ti, rate_unit = xt$rate_unit,
               offset_unit_label = xt$offset_unit_label,
               incidence_density = ev / ti * xt$rate_unit,
               ci_low = as.numeric(pt$conf.int[1]) * xt$rate_unit,
               ci_high = as.numeric(pt$conf.int[2]) * xt$rate_unit,
               ci_level = 1 - alpha, ci_method = "exact Poisson",
               n_rows = sum(idx), model_spec_hash = hash, stringsAsFactors = FALSE)
  }
  rows[[1]] <- one("overall", "Overall", "Overall", rep(TRUE, nrow(d)))
  exp_disp <- apply_var_labels(exposure, var_labels)
  for (lv in qinfo$group_var_labels) {
    rows[[length(rows) + 1]] <- one("exposure_quantile", lv, sprintf("%s: %s", exp_disp, lv),
                                    !is.na(grp) & grp == lv)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ============= 14. P3 extension: cluster structure, GLMM/GEE diagnostics =====

#' Latent-scale intraclass correlation for a random-intercept LOGISTIC model
#' (Merlo 2006, PMID 16537344): sigma_b^2 / (sigma_b^2 + pi^2/3).
icc_from_variance <- function(v) {
  if (!is.finite(v) || v < 0) return(NA_real_)
  v / (v + pi^2 / 3)
}

#' Median odds ratio (Merlo 2006): exp(qnorm(0.75) * sqrt(2 * sigma_b^2)).
#' MOR is at least 1 by construction and equals exactly 1 at zero variance.
mor_from_variance <- function(v) {
  if (!is.finite(v) || v < 0) return(NA_real_)
  exp(.MOR_Z75 * sqrt(2 * v))
}

#' Cluster structure the reader and the QC engine both need (P3 sec 5.3 MUST
#' rule 33). Raw cluster IDs are counted here but never emitted to a
#' reader-facing surface (P3 sec 5.1 MUST rule 5).
cluster_structure <- function(d, cluster_var, outcome_var, exposure) {
  cl <- as.character(d[[cluster_var]])
  y <- d[[outcome_var]]
  sizes <- as.integer(table(cl))
  ycl <- split(y, cl)
  n_all0 <- sum(vapply(ycl, function(v) all(v == 0), logical(1)))
  n_all1 <- sum(vapply(ycl, function(v) all(v == 1), logical(1)))
  xcl <- split(d[[exposure]], cl)
  n_xvar <- sum(vapply(xcl, function(v) length(unique(v[!is.na(v)])) > 1, logical(1)))
  q <- stats::quantile(sizes, probs = c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  list(K = length(sizes), n_rows = nrow(d),
       size_min = min(sizes), size_q1 = q[1], size_median = q[2], size_q3 = q[3], size_max = max(sizes),
       n_singleton = sum(sizes == 1), pct_singleton = 100 * sum(sizes == 1) / length(sizes),
       n_events = sum(y == 1, na.rm = TRUE), n_nonevents = sum(y == 0, na.rm = TRUE),
       n_clusters_no_event = n_all0, n_clusters_all_event = n_all1,
       n_clusters_both = length(sizes) - n_all0 - n_all1,
       pct_constant = 100 * (n_all0 + n_all1) / length(sizes),
       n_clusters_exposure_varies = n_xvar,
       pct_clusters_exposure_varies = 100 * n_xvar / length(sizes))
}

#' GLMM optimizer/derivative/singularity audit (P3 sec 5.3 MUST rule 34).
#' A returned glmerMod is NOT proof of convergence (P3 sec 9 landmine 14).
glmm_convergence <- function(fit) {
  oi <- tryCatch(fit@optinfo, error = function(e) NULL)
  code <- tryCatch(as.numeric(oi$conv$opt), error = function(e) NA_real_)
  msgs <- tryCatch(oi$conv$lme4$messages, error = function(e) NULL)
  msgs <- if (is.null(msgs)) character(0) else as.character(msgs)
  grad <- tryCatch(max(abs(solve(oi$derivs$Hessian, oi$derivs$gradient))), error = function(e) NA_real_)
  eig <- tryCatch(min(eigen(oi$derivs$Hessian, only.values = TRUE)$values), error = function(e) NA_real_)
  hess_status <- if (!is.finite(eig)) "unavailable" else if (eig > 0) "positive-definite" else "not positive-definite"
  sing <- tryCatch(isTRUE(lme4::isSingular(fit, tol = 1e-4)), error = function(e) NA)
  vc <- tryCatch(as.data.frame(lme4::VarCorr(fit)), error = function(e) NULL)
  vv <- if (is.null(vc)) NA_real_ else vc$vcov[is.na(vc$var2)][1]
  list(optimizer = tryCatch(as.character(oi$optimizer)[1], error = function(e) NA_character_),
       code = code, messages = msgs, n_messages = length(msgs),
       max_scaled_gradient = grad, hessian_min_eigenvalue = eig, hessian_status = hess_status,
       singular = sing, random_variance = vv)
}

#' Random-intercept SD/variance, latent ICC and MOR, with limits obtained by
#' MONOTONICALLY TRANSFORMING one profile-likelihood interval for the random-
#' intercept standard deviation (P3 sec 5.3 MUST rules 30/31; sec 9 landmine
#' 15 forbids deriving these from fixed-effect Wald SEs). A failed or
#' non-monotone profile yields point estimates with missing limits and fires
#' AW-40 -- never an unlabelled Wald substitute.
glmm_heterogeneity <- function(fit, alpha = 0.05) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  r <- vc[is.na(vc$var2) & vc$var1 == "(Intercept)", , drop = FALSE]
  if (!nrow(r)) r <- vc[is.na(vc$var2), , drop = FALSE]
  sd_hat <- as.numeric(r$sdcor[1]); var_hat <- as.numeric(r$vcov[1])
  pmsg <- ""
  prof <- tryCatch(withCallingHandlers(
            suppressMessages(stats::confint(fit, parm = "theta_", method = "profile",
                                            level = 1 - alpha, quiet = TRUE)),
            warning = function(w) { pmsg <<- paste(c(pmsg, conditionMessage(w)), collapse = "; ")
                                    invokeRestart("muffleWarning") }),
          error = function(e) { pmsg <<- conditionMessage(e); NULL })
  sd_lo <- NA_real_; sd_hi <- NA_real_; ok <- FALSE
  if (!is.null(prof) && is.matrix(prof) && nrow(prof) >= 1) {
    sd_lo <- as.numeric(prof[1, 1]); sd_hi <- as.numeric(prof[1, 2])
    ok <- is.finite(sd_lo) && is.finite(sd_hi) && sd_lo <= sd_hi &&
      sd_lo <= sd_hat + 1e-8 && sd_hi >= sd_hat - 1e-8
    if (!ok && !nzchar(pmsg)) pmsg <- "profile endpoints were non-monotone or nonfinite relative to the point estimate"
  } else if (!nzchar(pmsg)) {
    pmsg <- "the profile did not return an interval"
  }
  if (!ok) { sd_lo <- NA_real_; sd_hi <- NA_real_ }
  var_lo <- if (ok) sd_lo^2 else NA_real_
  var_hi <- if (ok) sd_hi^2 else NA_real_
  list(sd = sd_hat, sd_low = sd_lo, sd_high = sd_hi,
       variance = var_hat, variance_low = var_lo, variance_high = var_hi,
       icc = icc_from_variance(var_hat), icc_low = icc_from_variance(var_lo),
       icc_high = icc_from_variance(var_hi),
       mor = mor_from_variance(var_hat), mor_low = mor_from_variance(var_lo),
       mor_high = mor_from_variance(var_hi),
       profile_ok = ok, profile_message = pmsg,
       ci_method = if (ok) "profile likelihood for the random-intercept SD, monotonically transformed" else "not available")
}

#' GEE audit (P3 sec 5.3 MUST rule 35). A successful geeglm object alone is
#' not proof of reliable inference. The exchangeable working correlation is
#' reported as alpha_working and is NEVER called an ICC (P3 sec 9 landmine 11).
gee_convergence <- function(fit, se_type) {
  g <- tryCatch(fit$geese, error = function(e) NULL)
  err <- tryCatch(as.numeric(g$error), error = function(e) NA_real_)
  alpha_w <- tryCatch(unname(as.numeric(g$alpha))[1], error = function(e) NA_real_)
  cv <- tryCatch(.ac_coef_vcov(fit), error = function(e) NULL)
  fin <- !is.null(cv) && all(is.finite(cv$b)) && all(is.finite(cv$V))
  # A requested jackknife variant that geepack could not compute comes back as
  # an all-zero matrix, not as an error (verified against geepack 1.3-13).
  vmat <- switch(se_type, "jack" = g$vbeta.ajs, "j1s" = g$vbeta.j1s, "fij" = g$vbeta.fij, g$vbeta)
  se_available <- !is.null(vmat) && any(abs(as.numeric(vmat)) > 0)
  list(error_code = err, alpha_working = alpha_w, finite = fin,
       se_type = se_type, se_available = se_available,
       n_clusters = tryCatch(length(unique(fit$id)), error = function(e) NA_integer_))
}

#' Separation / sparsity screen: the ONE implementation behind AW-34 (clustered
#' logistic fit) and AW-45 (default-path logistic and Cox fits, P1 item 6).
#' Flags any absolute non-intercept coefficient above `coef_max` (log scale), a
#' nonfinite standard error, or -- when `check_probability_boundary` is TRUE, i.e.
#' for a logistic fit -- every fitted probability at a 0/1 boundary. Returns the
#' offending term names as well, so a report can say WHICH term is the problem.
separation_screen_core <- function(fit, check_probability_boundary = TRUE, coef_max = 10) {
  cv <- tryCatch(.ac_coef_vcov(fit), error = function(e) NULL)
  if (is.null(cv)) return(list(ok = FALSE, triggered = TRUE, big = FALSE, bad_se = FALSE,
                               extreme_fit = FALSE, maxb = NA_real_,
                               big_terms = character(0), bad_se_terms = character(0)))
  b <- cv$b[names(cv$b) != "(Intercept)"]
  se <- sqrt(diag(cv$V)); se <- se[names(se) != "(Intercept)"]
  mu <- if (isTRUE(check_probability_boundary)) tryCatch(stats::fitted(fit), error = function(e) NULL) else NULL
  extreme_fit <- !is.null(mu) && length(mu) && (all(mu > 1 - 1e-8) || all(mu < 1e-8))
  big_i <- is.finite(b) & abs(b) > coef_max
  bad_i <- !is.finite(se)
  maxb <- if (length(b) && any(is.finite(b))) max(abs(b[is.finite(b)])) else 0
  list(ok = TRUE, triggered = any(big_i) || any(bad_i) || isTRUE(extreme_fit),
       big = any(big_i), bad_se = any(bad_i), extreme_fit = isTRUE(extreme_fit), maxb = maxb,
       big_terms = names(b)[big_i], bad_se_terms = names(se)[bad_i])
}

#' Separation / sparsity screen for a clustered logistic fit (AW-34). The
#' detail wording is unchanged from the pre-P1 engine; the logic now lives in
#' separation_screen_core(), shared with the default-path AW-45.
cluster_separation_screen <- function(fit) {
  s <- separation_screen_core(fit, check_probability_boundary = TRUE)
  if (!isTRUE(s$ok)) return(list(triggered = TRUE, detail = "coefficients could not be extracted"))
  det <- c(if (s$big) sprintf("maximum absolute fixed coefficient %.2f", s$maxb),
           if (s$bad_se) "at least one nonfinite standard error",
           if (s$extreme_fit) "every fitted probability is at a 0/1 boundary")
  list(triggered = s$triggered,
       detail = if (length(det)) paste(det, collapse = "; ") else
         sprintf("maximum absolute fixed coefficient %.2f, all standard errors finite", s$maxb))
}

#' Events per fixed-effect parameter: the ONE computation behind AW-43
#' (clustered logistic) and AW-44 (default-path logistic and Cox). For a
#' logistic model the limiting count is the smaller outcome class; for a Cox
#' model it is the number of events. `n_params` excludes the intercept.
events_per_parameter <- function(n_events, n_nonevents = NA_real_, n_params, outcome_type = "logistic") {
  if (identical(outcome_type, "cox")) {
    limiting <- "events"; cnt <- n_events
  } else {
    limiting <- if (n_events <= n_nonevents) "events" else "non-events"
    cnt <- min(n_events, n_nonevents)
  }
  ratio <- if (is.finite(n_params) && n_params > 0 && is.finite(cnt)) cnt / n_params else NA_real_
  list(limiting = limiting, count = cnt, n_params = n_params, ratio = ratio)
}

#' Scaled-Schoenfeld proportional-hazards test, following rcs-analysis RC-15
#' (rcs_core.R::rcs_diagnostics + rcs_qc.R RC-15; copied, not sourced, because
#' modules never source each other's scripts). cox.zph() is deliberately NOT
#' run on a survey-weighted (svycoxph) fit: on validate-survey BUG-08 it
#' collapsed to a global P of exactly 1.000 where the unweighted fit gave
#' 0.289, so under a design the PH assumption is reported as not assessed.
ph_schoenfeld_check <- function(fit, survey = FALSE, alpha_ph = 0.05) {
  empty <- data.frame(term = character(0), chisq = numeric(0), df = numeric(0), p = numeric(0),
                      stringsAsFactors = FALSE)
  if (isTRUE(survey)) {
    return(list(assessed = FALSE, reason = "survey", global_p = NA_real_, terms = empty,
                violating = character(0)))
  }
  zp <- tryCatch(survival::cox.zph(fit), error = function(e) e)
  if (inherits(zp, "error") || is.null(zp$table)) {
    return(list(assessed = FALSE,
                reason = if (inherits(zp, "error")) conditionMessage(zp) else "cox.zph returned no table",
                global_p = NA_real_, terms = empty, violating = character(0)))
  }
  tb <- zp$table
  rn <- rownames(tb)
  keep <- rn != "GLOBAL"
  terms <- data.frame(term = rn[keep], chisq = unname(tb[keep, "chisq"]), df = unname(tb[keep, "df"]),
                      p = unname(tb[keep, "p"]), stringsAsFactors = FALSE)
  gp <- if ("GLOBAL" %in% rn) unname(tb["GLOBAL", "p"]) else NA_real_
  list(assessed = TRUE, reason = "", global_p = gp, terms = terms,
       violating = terms$term[is.finite(terms$p) & terms$p < alpha_ph])
}

#' Alternative-optimizer comparison, run ONLY when the primary GLMM warned
#' (P3 sec 5.3 MUST rule 34 / AW-41). It is a diagnostic, never an automatic
#' replacement that erases the first failure (MUST rule 25).
glmm_optimizer_check <- function(prep, outcome_var, rhs_terms, xt, exposure, primary_fit) {
  form <- stats::reformulate(c(rhs_terms, sprintf("(1 | %s)", xt$cluster_var)), response = outcome_var)
  alt <- tryCatch(suppressWarnings(lme4::glmer(
           form, data = prep$data_cc, family = stats::binomial(link = "logit"), nAGQ = 1L,
           control = lme4::glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 200000L)))),
         error = function(e) NULL)
  if (is.null(alt)) return(list(available = FALSE, beta_delta = NA_real_, sd_delta_pct = NA_real_,
                                optimizer = "Nelder_Mead"))
  b1 <- .ac_coef_vcov(primary_fit)$b; b2 <- .ac_coef_vcov(alt)$b
  bd <- if (exposure %in% names(b1) && exposure %in% names(b2)) abs(unname(b1[exposure] - b2[exposure])) else NA_real_
  s1 <- as.data.frame(lme4::VarCorr(primary_fit))$sdcor[1]
  s2 <- as.data.frame(lme4::VarCorr(alt))$sdcor[1]
  sdd <- if (is.finite(s1) && is.finite(s2) && s1 > 0) 100 * abs(s1 - s2) / s1 else NA_real_
  list(available = TRUE, beta_delta = bd, sd_delta_pct = sdd, optimizer = "Nelder_Mead")
}

# ============== P1 item 6: default-path fit diagnostics (AW-44..AW-46) ====
#
# research/p1-0927/PLAN.md item 6. On the DEFAULT (no --offset, no --cluster)
# logistic and Cox paths the engine now also reports events per parameter
# (AW-43 logic), a separation screen (AW-34 logic) and, for Cox, a
# scaled-Schoenfeld proportional-hazards test (rcs-analysis RC-15 logic). Every
# number is read off the fits and the effect table model_progression() already
# produced -- nothing is refitted, no estimate, default or model changes, and
# the resulting QC rows never block the draft.
#
# run_assoc.R passes the returned mp$diagnostics to run_qc_ext() explicitly.

#' Compute the AW-44/45/46 inputs from the Model 3 fit and the Model 3 rows of
#' the effect table. Each part is computed independently so one failure is
#' reported in its own row instead of hiding the others.
default_fit_diagnostics <- function(mp, prep, exposure, outcome_var, outcome_type, qinfo) {
  f3 <- mp$fits$model3
  survey <- identical(prep$mode, "survey")
  out <- list(outcome_type = outcome_type, survey = survey, exposure = exposure,
              epv = NULL, separation = NULL, ph = NULL, errors = list())

  # ---- events per parameter (AW-44) ---------------------------------------
  out$epv <- tryCatch({
    b <- .ac_coef_vcov(f3)$b
    np <- sum(names(b) != "(Intercept)")
    if (identical(outcome_type, "cox")) {
      ev <- as.numeric(f3$nevent); nne <- NA_real_
    } else {
      y <- f3$y
      if (is.null(y)) y <- prep$data_cc[[outcome_var]]
      y <- as.numeric(y)
      ev <- sum(y == 1, na.rm = TRUE); nne <- sum(y == 0, na.rm = TRUE)
    }
    e <- events_per_parameter(ev, nne, np, outcome_type)
    # The quartile version of Model 3 swaps the one exposure slope for k-1
    # group dummies; its ratio is reported alongside, never used to trigger.
    k <- if (isTRUE(qinfo$skipped)) NA_integer_ else as.integer(qinfo$k %||% NA_integer_)
    e$n_params_quantile <- if (is.finite(k)) np - 1L + (k - 1L) else NA_real_
    e$ratio_quantile <- if (is.finite(e$n_params_quantile) && e$n_params_quantile > 0)
      e$count / e$n_params_quantile else NA_real_
    e$n_events <- ev; e$n_nonevents <- nne
    e
  }, error = function(e) { out$errors$epv <<- conditionMessage(e); NULL })

  # ---- separation screen (AW-45) -------------------------------------------
  out$separation <- tryCatch({
    s <- separation_screen_core(f3, check_probability_boundary = !identical(outcome_type, "cox"))
    et <- mp$effect_table
    qr <- et[et$analysis_id == "model3" & et$term == exposure & !is.na(et$level) &
               grepl("^Q[0-9]+$", et$level) & et$level != "Q1", , drop = FALSE]
    q_bad <- character(0)
    if (nrow(qr)) {
      lb <- suppressWarnings(log(qr$estimate))
      bad <- !is.finite(lb) | abs(lb) > 10 | !is.finite(qr$ci_low) | !is.finite(qr$ci_high)
      q_bad <- qr$level[bad]
    }
    s$quantile_levels_bad <- q_bad
    s$triggered <- isTRUE(s$triggered) || length(q_bad) > 0
    s
  }, error = function(e) { out$errors$separation <<- conditionMessage(e); NULL })

  # ---- proportional hazards (AW-46, Cox only) ------------------------------
  if (identical(outcome_type, "cox")) {
    out$ph <- tryCatch(ph_schoenfeld_check(f3, survey = survey),
                       error = function(e) { out$errors$ph <<- conditionMessage(e); NULL })
  }
  out
}

#' WP-I2: one persisted diagnostics record per fitted model slot (model1/2/3).
#' Reads the fits and the captured warnings that .model_progression_fit() (or
#' ag_model_progression()) already produced; refits nothing. Returns a list of
#' records (see _shared/scripts/model_diagnostics.R), or NULL on failure so that
#' a diagnostics problem can never take the analysis down.
assoc_model_diagnostics <- function(mp, prep, outcome_type, xt = NULL) {
  tryCatch({
    recs <- list()
    for (tier in names(mp$fits)) {
      recs[[tier]] <- md_fit_record(
        mp$fits[[tier]], analysis_id = tier, data = prep$data_cc,
        outcome_type = outcome_type, survey = identical(prep$mode, "survey"),
        n = prep$n_cc, warnings = mp$fit_warnings[[tier]] %||% character(0),
        cluster = !is.null(xt) && identical(xt$mode, "cluster"))
    }
    recs
  }, error = function(e) NULL)
}

#' Public Model 1/2/3 entry point: the unchanged fitting body
#' (.model_progression_fit) plus the P1 default-path diagnostics. Returns the
#' same list as before with one added element, `diagnostics` (NULL unless the
#' run is a default-path logistic or Cox model).
model_progression <- function(prep, exposure, outcome_var, outcome_type, time_var,
                              models, qinfo, alpha = 0.05, effect_type, ratio, xt = NULL) {
  mp <- .model_progression_fit(prep, exposure, outcome_var, outcome_type, time_var,
                               models = models, qinfo = qinfo, alpha = alpha,
                               effect_type = effect_type, ratio = ratio, xt = xt)
  dg <- NULL
  if (is.null(xt) && outcome_type %in% c("logistic", "cox")) {
    dg <- tryCatch(default_fit_diagnostics(mp, prep, exposure, outcome_var, outcome_type, qinfo),
                   error = function(e) list(outcome_type = outcome_type, survey = identical(prep$mode, "survey"),
                                            exposure = exposure, epv = NULL, separation = NULL, ph = NULL,
                                            errors = list(all = conditionMessage(e))))
  }
  mp$diagnostics <- dg
  mp$model_diagnostics <- assoc_model_diagnostics(mp, prep, outcome_type, xt)
  mp
}

# ========= 12. WP-N10: delayed-entry risk check and NI / equivalence framing ====
#
# Both blocks below are reached only through new flags (--entry-time,
# --ni-margin / --equivalence-margin); nothing in sections 1-11 behaves
# differently without them.

#' Number at risk at the first event time of the analysis set under delayed
#' entry (AW-47). At event time t a row is at risk when it entered before t and
#' has not left before t, i.e. entry < t <= time (the counting-process risk
#' set). Unweighted counts, on the same complete-case rows every model uses.
entry_risk_check <- function(d, entry_var, time_var, outcome_var, threshold = 10L) {
  e <- d[[entry_var]]
  tm <- d[[as.character(time_var)]]
  ev <- !is.na(d[[outcome_var]]) & d[[outcome_var]] == 1
  out <- list(entry_var = entry_var, n_rows = nrow(d), n_events = sum(ev), threshold = threshold,
              first_event_time = NA_real_, n_at_risk = NA_integer_,
              entry_min = NA_real_, entry_median = NA_real_, entry_max = NA_real_)
  if (!any(ev)) return(out)
  t1 <- min(tm[ev])
  out$first_event_time <- t1
  out$n_at_risk <- as.integer(sum(e < t1 & tm >= t1))
  out$entry_min <- min(e); out$entry_median <- stats::median(e); out$entry_max <- max(e)
  out
}

#' Margin sanity: a non-inferiority margin must lie on the harmful side of the
#' null and an equivalence margin must define a band around it. Refused with
#' MS_INVALID_PARAMETER rather than reinterpreted, because the verdict direction
#' depends on it.
ni_check_margin <- function(kind, margin, direction, ratio) {
  if (!is.finite(margin)) .ac_stop("MS_INVALID_PARAMETER", "the margin must be a finite number.")
  if (identical(kind, "equivalence")) {
    if (ratio && margin <= 1) .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--equivalence-margin on a ratio scale defines the bounds 1/M and M and must be greater than 1; got %s.", format(margin)))
    if (!ratio && margin <= 0) .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--equivalence-margin on a difference scale defines the bounds -M and +M and must be greater than 0; got %s.", format(margin)))
    return(invisible(TRUE))
  }
  if (!(direction %in% c("higher-is-worse", "lower-is-worse"))) {
    .ac_stop("MS_INVALID_PARAMETER", "--ni-direction must be higher-is-worse or lower-is-worse.")
  }
  hi <- identical(direction, "higher-is-worse")
  if (ratio) {
    if (hi && margin <= 1) .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--ni-margin %s with --ni-direction higher-is-worse must be a ratio greater than 1 (the harmful side of the null).", format(margin)))
    if (!hi && !(margin > 0 && margin < 1)) .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--ni-margin %s with --ni-direction lower-is-worse must be a ratio between 0 and 1 (the harmful side of the null).", format(margin)))
  } else {
    if (hi && margin <= 0) .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--ni-margin %s with --ni-direction higher-is-worse must be a positive difference (the harmful side of the null).", format(margin)))
    if (!hi && margin >= 0) .ac_stop("MS_INVALID_PARAMETER", sprintf(
      "--ni-margin %s with --ni-direction lower-is-worse must be a negative difference (the harmful side of the null).", format(margin)))
  }
  invisible(TRUE)
}

#' Non-inferiority / equivalence reframing of the Model 3 exposure contrast
#' (WP-N10.2). No new estimator: the coefficient and its covariance come from the
#' Model 3 fit the run already made, through the same .ac_coef_vcov() and the
#' same t-or-z reference rule as term_rows_from_fit() (design df under a survey
#' design, residual df for an unweighted linear fit, otherwise the normal).
#'
#' Scale: log(estimate) for a ratio measure (HR/OR/IRR), the raw coefficient for
#' a difference. The decision uses the two-sided (1 - 2 alpha) confidence
#' interval, the standard for NI/equivalence, which is the interval that
#' corresponds to the one-sided test at level alpha:
#'   non-inferiority, higher-is-worse: H0 theta >= m, P = Pr(T <= (b - m)/se);
#'     demonstrated  <=> upper limit of the (1 - 2 alpha) interval < m
#'   non-inferiority, lower-is-worse:  H0 theta <= m, P = Pr(T >= (b - m)/se);
#'     demonstrated  <=> lower limit > m
#'   equivalence (TOST, bounds -m and +m on the analysis scale, i.e. 1/M and M
#'     for a ratio): P = max of the two one-sided P values;
#'     demonstrated  <=> the (1 - 2 alpha) interval lies inside the bounds.
#' The verdict is taken from the interval limits (the P values are reported
#' alongside and agree with it except at an exact tie).
#' NI verdict precedence: "demonstrated" first; otherwise "inferior" when the
#' same interval excludes the null on the harmful side; otherwise "inconclusive".
ni_framing <- function(fit, term, ratio, alpha, design_df = NA_real_,
                       kind = c("noninferiority", "equivalence"), margin, direction = NULL) {
  kind <- match.arg(kind)
  ni_check_margin(kind, margin, direction, ratio)
  if (!is.finite(alpha) || alpha <= 0 || 2 * alpha >= 1) {
    .ac_stop("MS_INVALID_PARAMETER", "non-inferiority / equivalence framing needs 0 < alpha < 0.5 (the interval is the 1 - 2 x alpha one).")
  }
  cv <- .ac_coef_vcov(fit)
  b_all <- cv$b
  se_all <- sqrt(diag(cv$V))
  if (!(term %in% names(b_all))) {
    .ac_stop("MS_MODEL_FAILED", sprintf("the Model 3 exposure term '%s' was not estimable, so no margin comparison can be made.", term))
  }
  b <- unname(b_all[term]); se <- unname(se_all[term])
  df <- design_df
  if (!(is.finite(df) && df > 0)) {
    rdf <- .ac_resid_df(fit)
    if (is.finite(rdf)) df <- rdf
  }
  use_t <- is.finite(df) && df > 0
  crit <- if (use_t) stats::qt(1 - alpha, df = df) else stats::qnorm(1 - alpha)
  low_tail <- function(z) if (use_t) stats::pt(z, df = df) else stats::pnorm(z)
  back <- function(v) if (ratio) exp(v) else v
  m <- if (ratio) log(margin) else margin
  lo <- b - crit * se; hi <- b + crit * se
  out <- list(kind = kind, term = term, ratio = ratio, alpha = alpha, ci_level = 1 - 2 * alpha,
              estimate = back(b), ci_low = back(lo), ci_high = back(hi), se = se, df = if (use_t) df else NA_real_,
              test = if (use_t) sprintf("one-sided Wald t test (df = %s)", format(round(df, 1), trim = TRUE)) else "one-sided Wald z test",
              margin = margin, margin_lower = NA_real_, direction = direction, null = if (ratio) 1 else 0,
              p_noninferiority = NA_real_, p_lower_bound = NA_real_, p_upper_bound = NA_real_, p_tost = NA_real_,
              verdict = NA_character_, verdict_code = NA_character_, harmful_side_excluded = NA)
  if (identical(kind, "noninferiority")) {
    hiw <- identical(direction, "higher-is-worse")
    z <- (b - m) / se
    out$p_noninferiority <- if (hiw) low_tail(z) else low_tail(-z)
    demonstrated <- if (hiw) hi < m else lo > m
    harmful <- if (hiw) lo > 0 else hi < 0
    out$harmful_side_excluded <- harmful
    out$bound_used <- if (hiw) back(hi) else back(lo)
    out$bound_name <- if (hiw) "upper" else "lower"
    out$verdict_code <- if (demonstrated) "demonstrated" else if (harmful) "inferior" else "inconclusive"
    out$verdict <- switch(out$verdict_code, demonstrated = "non-inferiority was demonstrated",
                          inferior = "inferior", inconclusive = "inconclusive")
  } else {
    m_lo <- -m
    out$margin_lower <- if (ratio) 1 / margin else -margin
    out$p_lower_bound <- low_tail(-(b - m_lo) / se)     # H0: theta <= -m
    out$p_upper_bound <- low_tail((b - m) / se)         # H0: theta >= +m
    out$p_tost <- max(out$p_lower_bound, out$p_upper_bound)
    inside <- lo > m_lo && hi < m
    outside <- lo >= m || hi <= m_lo
    out$verdict_code <- if (inside) "demonstrated" else if (outside) "not-equivalent" else "inconclusive"
    out$verdict <- switch(out$verdict_code, demonstrated = "equivalence was demonstrated",
                          "not-equivalent" = "not equivalent", inconclusive = "inconclusive")
  }
  out
}
