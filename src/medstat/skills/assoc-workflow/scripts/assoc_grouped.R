# assoc_grouped.R -- WP-M3: grouped-exposure routes for assoc-workflow. ASCII only
# (_shared/docs/CONVENTIONS.md rule 2).
#
# Opt-in routes reached only through --exposure-type / --exposure-cuts:
#   --exposure-type binary       a 0/1 exposure through the ordinary Model 1/2/3 machinery; the
#                                quantile table is suppressed with a one-line note.
#   --exposure-type categorical  a factor exposure: one row per non-reference level in every tier,
#                                a joint test of the level contrasts, an optional per-step trend
#                                term from --exposure-order.
#   --exposure-cuts a,b          a continuous exposure cut at PRE-SPECIFIED points (never quantiles):
#                                per-level rows against the lowest level plus a per-grade trend term.
# With none of these flags not one line in this file runs, and every earlier command is unchanged.
#
# Sourced by run_assoc.R after assoc_core.R / assoc_qc.R / assoc_report.R, so the helpers of those
# files (.ac_stop, assoc_fit, term_rows_from_fit, assoc_rank_check, .design_df, .aw_ext_row,
# .join_clauses, .lbl, .ci_pct_txt, fmt_p, fmt_ci, oxford, ...) are available.

AG_FLAGS <- c("exposure-type", "exposure-ref", "exposure-order", "exposure-cuts",
              "exposure-cuts-closed", "exposure-missing-level")
AG_MAX_LEVELS <- 10L
AG_MISSING_LIKE <- "^(not recorded|not documented|missing|unknown|unspecified|not available|not assessed|not measured|n/?a)$"

ag_num <- function(x) format(x, digits = 15, scientific = FALSE, trim = TRUE)

# Validate an explicit headline before model fitting; binary 1 versus 0 is consistent.
# On the --exposure-cuts route the levels are the cut-group labels and the reference is the lowest group.
ag_validate_headline <- function(level, dat, exposure, ag) {
  cuts_route <- !is.null(ag) && identical(ag$route, "cuts")
  reference <- if (!is.null(ag) && identical(ag$route, "categorical")) ag$ref
               else if (cuts_route) ag_cut_labels(ag$cuts, ag$closed)$labs[1] else "0"
  if (!is.null(level)) {
    binary <- (is.null(ag) || identical(ag$route, "binary")) &&
      setequal(ag_levels_of(dat[[exposure]]), c("0", "1"))
    categorical <- !is.null(ag) && identical(ag$route, "categorical")
    known <- if (cuts_route) ag_cut_labels(ag$cuts, ag$closed)$labs else ag_levels_of(dat[[exposure]])
    if (!(categorical || binary || cuts_route) || !(level %in% known) || identical(level, reference))
      .ac_stop("MS_INVALID_PARAMETER", "--headline-level must name a non-reference categorical level (binary: 1 versus 0; --exposure-cuts: a cut-group label such as '>=30').")
  }
  reference
}

#' Group labels and interval definitions of a pre-specified-cut exposure (lowest group first).
ag_cut_labels <- function(cuts, closed = "left") {
  cn <- vapply(cuts, ag_num, character(1))
  k <- length(cuts) + 1L
  if (!identical(closed, "right")) {
    labs <- c(paste0("<", cn[1]), if (k > 2L) paste0(cn[-length(cn)], " to <", cn[-1]), paste0(">=", cn[length(cn)]))
    defs <- c(sprintf("[min, %s)", cn[1]), if (k > 2L) sprintf("[%s, %s)", cn[-length(cn)], cn[-1]), sprintf("[%s, max]", cn[length(cn)]))
  } else {
    labs <- c(paste0("<=", cn[1]), if (k > 2L) paste0(">", cn[-length(cn)], " to <=", cn[-1]), paste0(">", cn[length(cn)]))
    defs <- c(sprintf("[min, %s]", cn[1]), if (k > 2L) sprintf("(%s, %s]", cn[-length(cn)], cn[-1]), sprintf("(%s, max]", cn[length(cn)]))
  }
  list(labs = labs, defs = defs)
}

# ---------------------------------------------------------------- options ----

#' Validate the WP-M3 flags. Returns NULL when none of them is in play (the legacy
#' continuous route), otherwise list(route, ref, order, cuts, closed, missing_level)
#' with route one of "binary", "categorical", "cuts". Every refusal happens BEFORE any
#' model is fitted.
ag_validate_options <- function(opt, opt_cli, dat, exposure, outcome_type, subgroups, sens_tok,
                                ni_kind, lang, offset_var, cluster_var) {
  etype <- opt[["exposure-type"]]
  cuts_raw <- opt[["exposure-cuts"]]
  any_flag <- any(vapply(AG_FLAGS, function(k) !is.null(opt[[k]]), logical(1)))
  if (!any_flag) return(NULL)
  if (is.null(etype)) etype <- "continuous"
  if (!(etype %in% c("continuous", "binary", "categorical"))) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-type must be one of continuous|binary|categorical; got '%s'.", etype))
  }
  # an explicit --exposure-type continuous alone is the default route spelled out
  if (identical(etype, "continuous") && is.null(cuts_raw) &&
      !any(vapply(setdiff(AG_FLAGS, "exposure-type"), function(k) !is.null(opt[[k]]), logical(1)))) return(NULL)
  if (!(exposure %in% names(dat))) .ac_stop("MS_MISSING_COLUMNS", exposure)
  route <- if (!is.null(cuts_raw)) "cuts" else if (identical(etype, "continuous")) NULL else etype
  if (is.null(route)) {
    .ac_stop("MS_INVALID_PARAMETER", "--exposure-ref / --exposure-order / --exposure-cuts-closed / --exposure-missing-level need --exposure-type categorical (or --exposure-cuts for the closed-side flag); with the default continuous exposure they have nothing to act on.")
  }
  if (identical(route, "cuts") && !identical(etype, "continuous")) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-cuts cuts a CONTINUOUS exposure; it cannot be combined with --exposure-type %s.", etype))
  }
  # --- flags that belong to another route
  if (!identical(route, "categorical")) {
    for (k in c("exposure-ref", "exposure-order", "exposure-missing-level")) {
      if (identical(route, "binary") && k == "exposure-ref" && identical(opt[[k]], "0")) next
      # a subgroup forest on the cuts route needs the reference stated (it must be the lowest group)
      if (identical(route, "cuts") && k == "exposure-ref" && length(subgroups)) next
      if (!is.null(opt[[k]])) .ac_stop("MS_INVALID_PARAMETER", sprintf("--%s applies to --exposure-type categorical only (route in use: %s).", k, route))
    }
  }
  if (!identical(route, "cuts") && !is.null(opt[["exposure-cuts-closed"]])) {
    .ac_stop("MS_INVALID_PARAMETER", "--exposure-cuts-closed applies to --exposure-cuts only.")
  }
  # --- quantile machinery does not apply to any new route
  q_explicit <- !is.null(opt_cli[["quantiles"]]) || (!is.null(opt[["quantiles"]]) && !isTRUE(as.numeric(opt[["quantiles"]]) == 4))
  if (q_explicit) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf("--quantiles cannot be combined with the %s exposure route: %s", route,
      if (identical(route, "cuts")) "--exposure-cuts supplies pre-specified cut points and is mutually exclusive with --quantiles." else "there are no data-driven quantile groups for this exposure."))
  }
  if (!is.null(opt[["qrule"]])) .ac_stop("MS_INVALID_PARAMETER", "--qrule only applies to quantile cut-points; the exposure route in use does not compute any.")
  if (!is.null(opt[["trend-score"]]) && !(identical(route, "cuts") || identical(route, "categorical")) ) {
    .ac_stop("MS_INVALID_PARAMETER", "--trend-score only applies to quantile groups; the binary route has no trend term.")
  }
  if (!is.null(opt[["trend-score"]]) && !identical(opt[["trend-score"]], "rank")) {
    .ac_stop("MS_INVALID_PARAMETER", "with --exposure-cuts / --exposure-type categorical the trend score is the ordinal position of the level (1..k), which is what --trend-score rank means; other scorings are not defined for these routes.")
  }
  x <- dat[[exposure]]
  out <- list(route = route, ref = NULL, order = NULL, cuts = NULL, closed = "left", missing_level = NULL,
              ref_defaulted = FALSE)

  if (identical(route, "binary")) {
    u <- sort(unique(x[!is.na(x)]))
    if (!is.numeric(x) || length(u) != 2L || !all(u %in% c(0, 1))) {
      .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-type binary needs a numeric 0/1 exposure with both values present; '%s' has non-missing values {%s}. For any other two-level coding use --exposure-type categorical with --exposure-ref.",
                                              exposure, paste(u, collapse = ", ")))
    }
  }

  if (identical(route, "cuts")) {
    if (!is.numeric(x)) .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-cuts needs a numeric exposure; '%s' is not numeric.", exposure))
    cv <- suppressWarnings(as.numeric(trimws(strsplit(cuts_raw, ",", fixed = TRUE)[[1]])))
    if (!length(cv) || any(!is.finite(cv))) {
      .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-cuts needs a comma-separated list of finite numbers (e.g. --exposure-cuts 0,0.5); got '%s'.", cuts_raw))
    }
    if (is.unsorted(cv, strictly = TRUE)) {
      .ac_stop("MS_INVALID_PARAMETER", "--exposure-cuts must be strictly increasing (no repeated cut point).")
    }
    cl <- opt[["exposure-cuts-closed"]] %||% "left"
    if (!(cl %in% c("left", "right"))) .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-cuts-closed must be left|right; got '%s'.", cl))
    out$cuts <- cv; out$closed <- cl
    out$ref <- ag_cut_labels(cv, cl)$labs[1]   # the lowest group is the reference on this route
    if (length(subgroups) && !is.null(opt[["exposure-ref"]]) && !identical(opt[["exposure-ref"]], out$ref)) {
      .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-ref '%s' is not the reference of this --exposure-cuts run: the reference is always the lowest group, '%s'.", opt[["exposure-ref"]], out$ref))
    }
  }

  if (identical(route, "categorical")) {
    lv_all <- ag_levels_of(x)
    if (length(lv_all) < 2L) .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-type categorical needs at least 2 levels; '%s' has %d.", exposure, length(lv_all)))
    if (length(lv_all) > AG_MAX_LEVELS) {
      .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-type categorical: '%s' has %d distinct values (more than %d); that is a continuous variable. Use --exposure-cuts for pre-specified bands or the default continuous route with --quantiles.", exposure, length(lv_all), AG_MAX_LEVELS))
    }
    ord <- csv_list(opt[["exposure-order"]])
    if (length(ord)) {
      if (anyDuplicated(ord)) .ac_stop("MS_INVALID_PARAMETER", "--exposure-order lists a level more than once.")
      if (length(ord) < 2L) .ac_stop("MS_INVALID_PARAMETER", "--exposure-order needs at least 2 levels to define a trend.")
      bad <- setdiff(ord, lv_all)
      if (length(bad)) .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-order names level(s) not present in '%s': %s. Levels present: %s.", exposure, paste(bad, collapse = ", "), paste(lv_all, collapse = ", ")))
      out$order <- ord
    }
    ref <- opt[["exposure-ref"]]
    out$ref_defaulted <- is.null(ref)
    if (is.null(ref)) ref <- if (length(ord)) ord[1] else lv_all[1]
    if (!(ref %in% lv_all)) .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-ref '%s' is not a level of '%s'. Levels present: %s.", ref, exposure, paste(lv_all, collapse = ", ")))
    out$ref <- ref
    ml <- opt[["exposure-missing-level"]]
    if (!is.null(ml)) {
      if (!(ml %in% lv_all)) .ac_stop("MS_INVALID_PARAMETER", sprintf("--exposure-missing-level '%s' is not a level of '%s'. Levels present: %s.", ml, exposure, paste(lv_all, collapse = ", ")))
      if (identical(ml, ref)) .ac_stop("MS_INVALID_PARAMETER", "--exposure-missing-level cannot be the reference level: a contrast against a missing-data category is not an exposure contrast.")
      if (ml %in% out$order) .ac_stop("MS_INVALID_PARAMETER", "--exposure-missing-level cannot be part of --exposure-order: a not-recorded category has no position on the ordered scale.")
      out$missing_level <- ml
    }
  }

  if (route %in% c("categorical", "cuts")) {
    refuse <- function(flag, why) .ac_stop("MS_NOT_IMPLEMENTED", sprintf("%s is not available with the %s exposure route: %s", flag, route, why))
    # "fdr" alone is accepted: this route applies the BH correction to the subgroup interaction P values itself.
    if (length(setdiff(sens_tok, "fdr"))) refuse("--sensitivity", "the sensitivity menu (trimming, unweighted refit, E-value) is defined for a single exposure contrast. Run it on the continuous or binary route. (fdr alone is accepted: the BH correction across subgroups is applied automatically on this route.)")
    if (!is.null(opt[["period-interaction"]])) refuse("--period-interaction", "the exposure x cycle test is defined for a single exposure term.")
    if (!is.null(ni_kind)) refuse("--ni-margin / --equivalence-margin", "non-inferiority and equivalence frame ONE contrast. Use a binary exposure.")
    if (!is.null(offset_var) || !is.null(cluster_var)) refuse("--offset / --cluster", "the rate and clustered-binary routes report one exposure coefficient and quantile groups of their own.")
    if (identical(route, "categorical") && !is.null(opt[["with-rcs"]])) refuse("--with-rcs", "a dose-response spline needs a continuous exposure.")
    # The subgroup forest shows ONE contrast per stratum, so the contrast is declared, never chosen:
    # --headline-level is the level shown and --exposure-ref the level it is compared with.
    if (length(subgroups)) {
      if (is.null(opt[["headline-level"]]) || is.null(opt[["exposure-ref"]])) {
        .ac_stop("MS_INVALID_PARAMETER", sprintf("--subgroups on the %s exposure route shows one fixed contrast per stratum, so BOTH --headline-level (the level) and --exposure-ref (the level it is compared with) must be given; the engine never picks a contrast for you.", route))
      }
      if (identical(opt[["headline-level"]], opt[["exposure-ref"]])) {
        .ac_stop("MS_INVALID_PARAMETER", "--headline-level and --exposure-ref name the same level; a contrast needs two different levels.")
      }
    }
  }
  if (!identical(lang, "en")) {
    .ac_stop("MS_NOT_IMPLEMENTED", sprintf("--lang %s is not available with the %s exposure route: reader-facing output is English only.", lang, route))
  }
  out
}

#' Distinct non-missing levels of an exposure column in display order: a factor keeps its
#' own level order, numbers sort numerically, text sorts by radix (locale-free).
ag_levels_of <- function(x) {
  if (is.factor(x)) return(levels(droplevels(x)))
  u <- unique(x[!is.na(x)])
  if (is.numeric(u)) return(as.character(sort(u)))
  sort(as.character(u), method = "radix")
}

#' qinfo stand-in for --exposure-type binary: the quantile machinery is skipped with a
#' one-line note, exactly the shape quantile_grouping() returns for a skipped run.
ag_binary_qinfo <- function(prep, exposure, trend_score) {
  x_all <- if (prep$mode == "survey") prep$design$variables[[exposure]] else prep$data_cc[[exposure]]
  lvs <- sort(unique(x_all[!is.na(x_all)]))
  list(cutpoints = as.numeric(lvs), group = NULL, group_var_labels = character(0),
       scores = stats::setNames(numeric(0), character(0)),
       n_unweighted = stats::setNames(integer(0), character(0)),
       weighted_pct = stats::setNames(numeric(0), character(0)),
       qrule = "math", trend_score_method = trend_score, k = 0L, skipped = TRUE,
       skip_reason = "Binary exposure (0/1): no quantile table is produced; the Model 1/2/3 rows report the exposed (1) versus unexposed (0) contrast.")
}

# ----------------------------------------------------------------- groups ----

#' Build the grouped exposure on the Model-3 complete-case rows: the factor (reference level
#' first), per-level counts/events/weighted share, definitions, and the trend score.
ag_build_groups <- function(prep, exposure, ag, outcome_var, outcome_type) {
  d <- if (prep$mode == "survey") prep$design$variables else prep$data_cc
  x <- d[[exposure]]
  if (identical(ag$route, "cuts")) {
    cuts <- ag$cuts; right <- identical(ag$closed, "right")
    cl <- ag_cut_labels(cuts, ag$closed)
    labs <- cl$labs; defs <- cl$defs
    grp <- cut(x, breaks = c(-Inf, cuts, Inf), labels = labs, right = right, include.lowest = FALSE)
    levels_out <- labs
    ref <- labs[1]
    order_used <- labs
    score <- as.numeric(as.integer(grp))
    outside <- character(0)
  } else {
    lv_all <- ag_levels_of(x)
    base <- if (length(ag$order)) c(ag$order, setdiff(lv_all, ag$order)) else lv_all
    levels_out <- c(ag$ref, setdiff(base, ag$ref))
    grp <- factor(as.character(x), levels = levels_out)
    defs <- ifelse(levels_out == ag$ref, "reference level", "level vs reference")
    labs <- levels_out
    ref <- ag$ref
    order_used <- ag$order
    if (length(order_used)) {
      pos <- match(as.character(x), order_used)
      score <- ifelse(is.na(pos), 0, as.numeric(pos))
    } else score <- NULL
    outside <- if (length(order_used)) setdiff(levels_out, order_used) else character(0)
  }
  if (anyNA(grp)) .ac_stop("MS_MODEL_FAILED", "internal: grouped exposure has missing values on complete-case rows.")
  tab <- table(grp)
  empty <- names(tab)[tab == 0]
  if (length(empty)) {
    .ac_stop("MS_INVALID_PARAMETER", sprintf("the exposure grouping leaves level(s) with no rows on the complete-case set: %s. Pick cut points inside the observed range (or fewer levels).", paste(empty, collapse = "; ")))
  }
  y <- d[[outcome_var]]
  events <- if (outcome_type %in% c("cox", "logistic")) vapply(levels(grp), function(lv) sum(y[grp == lv] == 1, na.rm = TRUE), numeric(1)) else rep(NA_real_, nlevels(grp))
  names(events) <- levels(grp)
  wpct <- stats::setNames(rep(NA_real_, nlevels(grp)), levels(grp))
  if (prep$mode == "survey") {
    w <- stats::weights(prep$design, "sampling")
    for (lv in levels(grp)) wpct[lv] <- 100 * sum(w[grp == lv]) / sum(w)
  }
  list(route = ag$route, group = grp, levels = levels(grp), ref = ref, labels = labs, definition = defs,
       n_unweighted = stats::setNames(as.integer(tab), names(tab)), events = events, weighted_pct = wpct,
       score = score, order = order_used, outside = outside, has_trend = !is.null(score),
       cuts = ag$cuts, closed = ag$closed, missing_level = ag$missing_level,
       ref_defaulted = isTRUE(ag$ref_defaulted), k = nlevels(grp), skipped = FALSE)
}

#' Add the grouped factor, the trend score and the outside-order indicators to a COPY of prep
#' (data and, under a survey design, the design variables -- the design object itself is never rebuilt).
ag_attach_columns <- function(prep, ginfo, grp_col, score_col, out_cols) {
  put <- function(d) {
    d[[grp_col]] <- ginfo$group
    if (isTRUE(ginfo$has_trend)) d[[score_col]] <- ginfo$score
    for (i in seq_along(ginfo$outside)) d[[out_cols[i]]] <- as.numeric(as.character(ginfo$group) == ginfo$outside[i])
    d
  }
  prep$data_cc <- put(prep$data_cc)
  if (prep$mode == "survey") prep$design$variables <- put(prep$design$variables)
  prep
}

# ------------------------------------------------------------ joint test ----

#' Joint test of the grouped exposure terms (all level contrasts at once): design-based Wald F with
#' design df under a survey design, otherwise a likelihood-ratio test of the nested models (F for a
#' linear outcome). Returns list(p, df, statistic, method) or NULL.
ag_joint_test <- function(prep, fit_g, outcome_var, outcome_type, time_var, covars, grp_col, n_terms) {
  if (prep$mode == "survey") {
    des <- prep$design
    old <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(survey.lonely.psu = old), add = TRUE)
    tt <- tryCatch(survey::regTermTest(fit_g, stats::as.formula(paste0("~", grp_col)), method = "Wald", df = survey::degf(des)),
                   error = function(e) NULL)
    if (is.null(tt)) return(NULL)
    return(list(p = as.numeric(tt$p[1]), df = as.numeric(tt$df[1]) %||% n_terms, statistic = as.numeric(tt$Ftest[1] %||% NA_real_),
                method = "wald_f_design_df"))
  }
  f0 <- tryCatch(assoc_fit(prep, outcome_var, outcome_type, time_var, covars), error = function(e) NULL)
  if (is.null(f0)) return(NULL)
  if (identical(outcome_type, "cox")) {
    chi <- 2 * (utils::tail(fit_g$loglik, 1) - utils::tail(f0$loglik, 1))
    return(list(p = stats::pchisq(chi, df = n_terms, lower.tail = FALSE), df = n_terms, statistic = as.numeric(chi), method = "lrt"))
  }
  test <- if (identical(outcome_type, "linear")) "F" else "LRT"
  a <- tryCatch(stats::anova(f0, fit_g, test = test), error = function(e) NULL)
  if (is.null(a)) return(NULL)
  pcol <- grep("^Pr", colnames(a), value = TRUE)
  if (!length(pcol)) return(NULL)
  stat <- if (identical(test, "F")) a$F[2] else a$Deviance[2]
  list(p = a[[pcol[1]]][2], df = a$Df[2] %||% n_terms, statistic = as.numeric(stat), method = if (identical(test, "F")) "f_glm" else "lrt_glm")
}

# ------------------------------------------------------------- progression ----

#' Model 1/2/3 for a grouped exposure on ONE shared complete-case set (same rows in every tier).
ag_model_progression <- function(prep, ginfo, exposure, outcome_var, outcome_type, time_var,
                                 models, alpha = 0.05, effect_type, ratio) {
  grp_col <- ".ac_qgrp"; score_col <- ".ac_trend"
  out_cols <- if (length(ginfo$outside)) paste0(".ac_out", seq_along(ginfo$outside)) else character(0)
  prep <- ag_attach_columns(prep, ginfo, grp_col, score_col, out_cols)
  et <- new_effect_table()
  trend_rows <- list(); joint_rows <- list(); fits <- list(); n_check <- integer(0)
  fit_warn <- list()
  for (tier in c("model1", "model2", "model3")) {
    covars <- models[[tier]]
    assoc_rank_check(prep, c(grp_col, covars), tier)
    ddf <- .design_df(prep); n_cc <- n_of(prep)
    hash <- model_spec_hash(exposure, outcome_var, c(covars, ginfo$levels), n_cc)
    .fw <- character(0)   # WP-I2: recorded, not muffled
    fit_g <- withCallingHandlers(
      assoc_fit(prep, outcome_var, outcome_type, time_var, c(grp_col, covars)),
      warning = function(w) .fw <<- c(.fw, conditionMessage(w)))
    fit_warn[[tier]] <- .fw
    fits[[tier]] <- fit_g
    r_g <- term_rows_from_fit(fit_g, grp_col, ratio = ratio, alpha = alpha, design_df = ddf)
    ev_total <- n_events_of(fit_g, outcome_type)
    ev_of <- function(lv) { e <- ginfo$events[[lv]]; if (is.na(e)) NA_integer_ else as.integer(e) }
    et <- add_effect_rows(et, term = exposure, level = ginfo$ref, analysis_id = tier, effect_type = effect_type,
                          estimate = if (ratio) 1 else 0, ci_low = NA_real_, ci_high = NA_real_, ci_level = 1 - alpha,
                          p_value = NA_real_, n_unweighted = ginfo$n_unweighted[[ginfo$ref]], n_events = ev_of(ginfo$ref),
                          design_df = ddf, weighted = prep$mode == "survey", notes = "Reference category")
    if (!is.null(r_g)) {
      for (i in seq_len(nrow(r_g))) {
        lv <- r_g$level[i]
        et <- add_effect_rows(et, term = exposure, level = lv, analysis_id = tier, effect_type = effect_type,
                              estimate = r_g$estimate[i], ci_low = r_g$ci_low[i], ci_high = r_g$ci_high[i], ci_level = 1 - alpha,
                              p_value = r_g$p_value[i], n_unweighted = ginfo$n_unweighted[[lv]], n_events = ev_of(lv),
                              design_df = ddf, weighted = prep$mode == "survey",
                              test_name = .ac_test_name(prep, outcome_type, NULL), model_spec_hash = hash,
                              notes = sprintf("%s vs %s (reference)", lv, ginfo$ref))
      }
    }
    n_terms <- ginfo$k - 1L
    jt <- ag_joint_test(prep, fit_g, outcome_var, outcome_type, time_var, covars, grp_col, n_terms)
    joint_rows[[tier]] <- data.frame(analysis_id = tier, joint_p = if (is.null(jt)) NA_real_ else jt$p,
                                     joint_df = if (is.null(jt)) NA_real_ else jt$df,
                                     statistic = if (is.null(jt)) NA_real_ else jt$statistic,
                                     method = if (is.null(jt)) NA_character_ else jt$method,
                                     design_df = ddf, stringsAsFactors = FALSE)
    et <- add_effect_rows(et, term = exposure, level = "P overall (joint test)", analysis_id = tier,
                          effect_type = effect_type, estimate = NA_real_, ci_level = 1 - alpha,
                          p_value = if (is.null(jt)) NA_real_ else jt$p, n_unweighted = n_cc, n_events = NA_integer_,
                          design_df = ddf, weighted = prep$mode == "survey",
                          test_name = if (is.null(jt)) NA_character_ else jt$method, model_spec_hash = hash,
                          notes = sprintf("Joint test of the %d level contrast(s) against the reference level", n_terms))
    if (isTRUE(ginfo$has_trend)) {
      fit_t <- assoc_fit(prep, outcome_var, outcome_type, time_var, c(score_col, out_cols, covars))
      r_t <- term_rows_from_fit(fit_t, score_col, ratio = ratio, alpha = alpha, design_df = ddf)
      trend_rows[[tier]] <- data.frame(analysis_id = tier,
        trend_p = if (is.null(r_t)) NA_real_ else r_t$p_value[1],
        trend_estimate = if (is.null(r_t)) NA_real_ else r_t$estimate[1],
        trend_ci_low = if (is.null(r_t)) NA_real_ else r_t$ci_low[1],
        trend_ci_high = if (is.null(r_t)) NA_real_ else r_t$ci_high[1],
        design_df = ddf, stringsAsFactors = FALSE)
      et <- add_effect_rows(et, term = exposure, level = "P for trend", analysis_id = tier, effect_type = effect_type,
                            estimate = if (is.null(r_t)) NA_real_ else r_t$estimate[1],
                            ci_low = if (is.null(r_t)) NA_real_ else r_t$ci_low[1],
                            ci_high = if (is.null(r_t)) NA_real_ else r_t$ci_high[1], ci_level = 1 - alpha,
                            p_value = if (is.null(r_t)) NA_real_ else r_t$p_value[1], n_unweighted = n_cc,
                            n_events = NA_integer_, design_df = ddf, weighted = prep$mode == "survey",
                            test_name = .ac_test_name(prep, outcome_type, NULL), model_spec_hash = hash,
                            notes = sprintf("Estimate per one step along the ordered levels (ordinal position 1..%d entered as a continuous term)%s",
                                            length(ginfo$order),
                                            if (length(ginfo$outside)) "; levels outside the order enter as separate indicators" else ""))
    }
    n_check <- c(n_check, n_cc)
  }
  if (length(unique(n_check)) != 1) {
    .ac_stop("MS_MODEL_N_MISMATCH", sprintf("Model 1/2/3 did not fit on identical N (%s) -- this should be impossible given a shared prep and is a bug, not a data issue.", paste(n_check, collapse = "/")))
  }
  list(effect_table = et, trend = if (length(trend_rows)) do.call(rbind, trend_rows) else NULL,
       joint = do.call(rbind, joint_rows), qinfo = ginfo, n_cc = n_check[1], fits = fits,
       fit_warnings = fit_warn)
}

#' AW-44..AW-46 inputs for a grouped fit: the ordinary default diagnostics on the Model 3 fit, with
#' the separation screen extended to the level contrasts (they are not named Q1..Qk here).
ag_fit_diagnostics <- function(mp, prep, exposure, outcome_var, outcome_type) {
  dg <- default_fit_diagnostics(mp, prep, exposure, outcome_var, outcome_type, list(skipped = TRUE, k = NA_integer_))
  if (is.null(dg)) return(NULL)
  dg$group_noun <- "exposure-level"
  et <- mp$effect_table
  rows <- et[et$analysis_id == "model3" & et$term == exposure & !is.na(et$level) &
               !(et$level %in% c("P overall (joint test)", "P for trend")) & et$level != mp$qinfo$ref, , drop = FALSE]
  if (nrow(rows) && !is.null(dg$separation)) {
    lb <- suppressWarnings(log(rows$estimate))
    bad <- !is.finite(lb) | abs(lb) > 10 | !is.finite(rows$ci_low) | !is.finite(rows$ci_high)
    dg$separation$quantile_levels_bad <- rows$level[bad]
    dg$separation$triggered <- isTRUE(dg$separation$triggered) || any(bad)
  }
  dg
}

# -------------------------------------------------------------------- QC ----

#' AW-49 (thin exposure level) and AW-50 (undeclared missing-like level). Both are warnings
#' and never withhold the draft. Returns NULL for a non-grouped run.
run_qc_grouped <- function(ctx) {
  g <- ctx$ginfo
  if (is.null(g)) return(NULL)
  rows <- list()
  add <- function(...) rows[[length(rows) + 1]] <<- .aw_ext_row(...)
  thin_n <- 10L; thin_ev <- 5L
  n_lv <- g$n_unweighted
  ev_lv <- g$events
  thin <- names(n_lv)[n_lv < thin_n | (!is.na(ev_lv[names(n_lv)]) & ev_lv[names(n_lv)] < thin_ev)]
  trig <- length(thin) > 0
  add("AW-49", "medium", trig, FALSE,
      if (trig) sprintf("Exposure level(s) with fewer than %d participants or fewer than %d events: %s. Their contrasts with the reference level rest on very little data and the intervals will be wide; consider merging adjacent levels (a pre-specified decision, not a post hoc one).",
                        thin_n, thin_ev, paste(sprintf("'%s' (n=%d%s)", thin, n_lv[thin],
                                                       ifelse(is.na(ev_lv[thin]), "", sprintf(", %d events", as.integer(ev_lv[thin])))), collapse = "; "))
      else sprintf("Not triggered: every exposure level has at least %d participants%s.", thin_n,
                   if (all(is.na(ev_lv))) "" else sprintf(" and at least %d events", thin_ev)),
      metric = min(n_lv), threshold = thin_n,
      suggested_action = if (trig) "Report the thin level(s) as imprecise, or merge levels in the analysis plan; the thresholds (10 participants, 5 events) are engineering guides, not statistical rules." else "")
  if (identical(g$route, "categorical")) {
    looks <- g$levels[grepl(AG_MISSING_LIKE, trimws(g$levels), ignore.case = TRUE)]
    looks <- setdiff(looks, g$missing_level)
    trig2 <- length(looks) > 0
    add("AW-50", "medium", trig2, FALSE,
        if (trig2) sprintf("Exposure level(s) %s look like a missing-data category but were not declared with --exposure-missing-level. A not-recorded level encodes informative missingness (it is not imputation, and its contrast with the reference level is not an exposure effect); declare it so the Methods say so.",
                           paste(sprintf("'%s'", looks), collapse = ", "))
        else if (!is.null(g$missing_level)) sprintf("Not triggered: level '%s' was declared as a missing-data category and is described as informative missingness in Methods.", g$missing_level)
        else "Not triggered: no exposure level looks like a missing-data category.",
        suggested_action = if (trig2) "Re-run with --exposure-missing-level LEVEL." else "")
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------- tables ----

ag_levels_table <- function(ginfo, survey, outcome_type) {
  d <- data.frame(level = ginfo$levels, definition = ginfo$definition,
                  n_unweighted = as.integer(ginfo$n_unweighted[ginfo$levels]),
                  stringsAsFactors = FALSE)
  if (!all(is.na(ginfo$events))) d$events <- as.integer(ginfo$events[ginfo$levels])
  if (survey) d$weighted_pct <- round(ginfo$weighted_pct[ginfo$levels], 1)
  d$role <- ifelse(ginfo$levels == ginfo$ref, "reference", "contrast")
  if (isTRUE(ginfo$has_trend)) {
    pos <- if (identical(ginfo$route, "cuts")) seq_along(ginfo$levels) else match(ginfo$levels, ginfo$order)
    d$trend_score <- pos
  }
  d
}

ag_levels_footnote <- function(ginfo) {
  if (identical(ginfo$route, "cuts")) {
    if (identical(ginfo$closed, "right"))
      "Pre-specified cut points; intervals are right-closed, (a, b], so a value equal to a cut point belongs to the lower group. The lowest group is the reference."
    else
      "Pre-specified cut points; intervals are left-closed, [a, b), so a value equal to a cut point belongs to the upper group. The lowest group is the reference."
  } else {
    sprintf("Categorical exposure; reference level '%s'.%s", ginfo$ref,
            if (length(ginfo$order)) sprintf(" Trend score = position in the pre-specified order (%s).", paste(ginfo$order, collapse = " < ")) else "")
  }
}

# -------------------------------------------------------------- subgroups ----

AG_SG_FLAG_TEXT <- c(
  level_absent          = "the declared level does not occur in this stratum",
  reference_absent      = "the reference level does not occur in this stratum",
  zero_events_level     = "the declared level has no events in this stratum",
  zero_events_reference = "the reference level has no events in this stratum",
  all_events_level      = "every participant in the declared level has the event in this stratum",
  all_events_reference  = "every participant in the reference level has the event in this stratum",
  too_few_rows          = "too few participants in this stratum for the adjusted model",
  not_estimable         = "the contrast could not be estimated in this stratum",
  unstable_estimate     = "the estimate is on the boundary of the parameter space (possible separation)")

#' One test of exposure-level x subgroup product terms on the FULL Model 3 analysis set.
#'   which = "joint"    all (k - 1) (m - 1) product terms (the primary P for interaction)
#'   which = "contrast" only the (m - 1) product terms of the declared level versus the reference
#' Design-based Wald F (design df) under a survey design, likelihood-ratio test otherwise
#' (F for a linear outcome, partial-likelihood ratio for Cox). Returns list(p, df, method) or NULL.
ag_interaction_test <- function(prep, outcome_var, outcome_type, time_var, grp_col, level, reference,
                                subgroup_var, adj_covars, which = c("joint", "contrast")) {
  which <- match.arg(which)
  prep <- .ac_factor_subgroup(prep, subgroup_var)
  d <- if (prep$mode == "survey") prep$design$variables else prep$data_cc
  lv_x <- setdiff(levels(d[[grp_col]]), reference)
  lv_s <- levels(d[[subgroup_var]])[-1]
  if (!length(lv_s) || !(level %in% lv_x)) return(NULL)
  if (identical(which, "joint")) {
    rhs_full <- paste(c(sprintf("%s*%s", grp_col, subgroup_var), adj_covars), collapse = " + ")
    rhs_red  <- paste(c(grp_col, subgroup_var, adj_covars), collapse = " + ")
    terms_test <- stats::as.formula(paste0("~", grp_col, ":", subgroup_var))
  } else {
    # Indicator columns for every non-reference exposure level and non-reference subgroup level: the
    # same model as grp*subgroup, written so that the products of ONE exposure level can be dropped.
    xcols <- paste0(".ac_x", seq_along(lv_x)); scols <- paste0(".ac_s", seq_along(lv_s))
    put <- function(dd) {
      for (i in seq_along(lv_x)) dd[[xcols[i]]] <- as.numeric(dd[[grp_col]] == lv_x[i])
      for (j in seq_along(lv_s)) dd[[scols[j]]] <- as.numeric(dd[[subgroup_var]] == lv_s[j])
      dd
    }
    prep$data_cc <- put(prep$data_cc)
    if (prep$mode == "survey") prep$design$variables <- put(prep$design$variables)
    xl <- xcols[match(level, lv_x)]
    prod_l <- paste(xl, scols, sep = ":")
    prod_o <- as.vector(outer(setdiff(xcols, xl), scols, paste, sep = ":"))
    base <- c(xcols, scols, adj_covars, prod_o)
    rhs_full <- paste(c(base, prod_l), collapse = " + ")
    rhs_red  <- paste(base, collapse = " + ")
    terms_test <- stats::as.formula(paste0("~", paste(prod_l, collapse = " + ")))
  }
  if (prep$mode == "survey") {
    des <- prep$design
    old_lonely <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = attr(des, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    ff <- tryCatch(
      if (outcome_type == "cox") survey::svycoxph(stats::as.formula(paste(.ac_surv_lhs(time_var, outcome_var), "~", rhs_full)), design = des)
      else survey::svyglm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_full)), design = des,
                          family = switch(outcome_type, logistic = stats::quasibinomial(), poisson = stats::quasipoisson(), linear = stats::gaussian())),
      error = function(e) NULL)
    if (is.null(ff)) return(NULL)
    tt <- tryCatch(survey::regTermTest(ff, terms_test, method = "Wald", df = survey::degf(des)), error = function(e) NULL)
    if (is.null(tt)) return(NULL)
    return(list(p = as.numeric(tt$p[1]), df = as.numeric(tt$df[1]), method = "wald_f_design_df"))
  }
  dd <- prep$data_cc
  if (outcome_type == "cox") {
    lhs <- .ac_surv_lhs(time_var, outcome_var)
    f0 <- tryCatch(survival::coxph(stats::as.formula(paste(lhs, "~", rhs_red)), data = dd), error = function(e) NULL)
    f1 <- tryCatch(survival::coxph(stats::as.formula(paste(lhs, "~", rhs_full)), data = dd), error = function(e) NULL)
    test <- "Chisq"; method <- "lrt_naive"
  } else {
    fam <- switch(outcome_type, logistic = stats::binomial(), poisson = stats::poisson(), linear = stats::gaussian())
    f0 <- tryCatch(stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_red)), data = dd, family = fam), error = function(e) NULL)
    f1 <- tryCatch(stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs_full)), data = dd, family = fam), error = function(e) NULL)
    test <- if (outcome_type == "linear") "F" else "LRT"; method <- "lrt_glm"
  }
  if (is.null(f0) || is.null(f1)) return(NULL)
  a <- tryCatch(stats::anova(f0, f1, test = test), error = function(e) NULL)
  if (is.null(a)) return(NULL)
  pcol <- grep("^Pr", colnames(a), value = TRUE)
  if (!length(pcol)) return(NULL)
  list(p = a[[pcol[1]]][2], df = a$Df[2], method = method)
}

#' Why the declared contrast cannot be estimated in a stratum (a flag code, or NA when it can).
ag_sg_flag <- function(cnt, outcome_type, n_rows, n_adj) {
  if (cnt$n_l == 0L) return("level_absent")
  if (cnt$n_r == 0L) return("reference_absent")
  if (outcome_type %in% c("logistic", "cox")) {
    if (cnt$ev_l == 0L) return("zero_events_level")
    if (cnt$ev_r == 0L) return("zero_events_reference")
    if (identical(outcome_type, "logistic")) {
      if (cnt$ev_l == cnt$n_l) return("all_events_level")
      if (cnt$ev_r == cnt$n_r) return("all_events_reference")
    }
  }
  if (n_rows < 5L || n_rows <= n_adj + 2L) return("too_few_rows")
  NA_character_
}

#' Subgroup forest for a categorical (or pre-specified-cut) exposure: ONE declared contrast, `level`
#' versus `reference`, estimated in every subgroup level from the fully adjusted model with the exposure
#' as a factor carrying all its levels. Same table/forest schema as subgroup_forest_table() plus the
#' columns contrast, n_level, n_reference, events_level, events_reference, flag (rows) and
#' p_interaction_contrast (subgroup header rows and the interaction table).
#' Under a survey design each stratum is a DOMAIN of the full design (prep_subset() -> safe_domain()),
#' never a re-built design on filtered rows. A stratum in which the contrast cannot be estimated keeps
#' its row with estimate/CI NA and a flag; it never stops the run.
ag_subgroup_forest_table <- function(prep, ginfo, exposure, outcome_var, outcome_type, time_var,
                                     model3_covars, subgroups, level, reference,
                                     level_label = level, reference_label = reference,
                                     min_subgroup_n = 100, alpha = 0.05, effect_type, ratio,
                                     overall_label = "Overall") {
  if (exposure %in% subgroups) .ac_stop("MS_INVALID_PARAMETER", sprintf("--subgroups cannot include the exposure '%s' itself.", exposure))
  if (!identical(reference, ginfo$ref) || !(level %in% ginfo$levels)) {
    .ac_stop("MS_INVALID_PARAMETER", "the subgroup contrast must be a level of the exposure versus the reference level of this run.")
  }
  .check_stratifier_identity(prep, subgroups, model3_covars)
  contrast_label <- sprintf("%s vs %s", level_label, reference_label)
  grp_col <- ".ac_qgrp"
  put <- function(dd) { dd[[grp_col]] <- ginfo$group; dd }
  prep$data_cc <- put(prep$data_cc)
  if (prep$mode == "survey") prep$design$variables <- put(prep$design$variables)
  survey_mode <- prep$mode == "survey"
  ddf <- .design_df(prep)
  count_events <- outcome_type %in% c("logistic", "cox")
  counts <- function(dd) {
    g <- as.character(dd[[grp_col]]); y <- dd[[outcome_var]]
    ev <- function(lv) if (count_events) as.integer(sum(y[!is.na(g) & g == lv] == 1, na.rm = TRUE)) else NA_integer_
    list(n_l = sum(g == level, na.rm = TRUE), n_r = sum(g == reference, na.rm = TRUE), ev_l = ev(level), ev_r = ev(reference),
         ev_all = if (count_events) as.integer(sum(y == 1, na.rm = TRUE)) else NA_integer_)
  }
  blank_row <- function() {
    b <- .forest_blank_row()
    b$contrast <- NA_character_; b$n_level <- NA_integer_; b$n_reference <- NA_integer_
    b$events_level <- NA_integer_; b$events_reference <- NA_integer_; b$flag <- NA_character_
    b$p_interaction_contrast <- NA_real_
    b
  }
  fill_counts <- function(row, cnt) {
    row$n_level <- as.integer(cnt$n_l); row$n_reference <- as.integer(cnt$n_r)
    row$events_level <- cnt$ev_l; row$events_reference <- cnt$ev_r
    row
  }
  pick <- function(fit, df_use) {
    r <- term_rows_from_fit(fit, grp_col, ratio = ratio, alpha = alpha, design_df = df_use)
    if (is.null(r)) return(NULL)
    r <- r[!is.na(r$level) & r$level == level, , drop = FALSE]
    if (nrow(r)) r else NULL
  }
  usable <- function(r) {
    !is.null(r) && all(is.finite(c(r$estimate[1], r$ci_low[1], r$ci_high[1], r$p_value[1])))
  }
  unstable <- function(r) isTRUE(ratio) && is.finite(r$estimate[1]) && (r$estimate[1] <= 0 || abs(log(r$estimate[1])) > 10)

  rows <- list()
  d_all <- if (survey_mode) prep$design$variables else prep$data_cc
  cnt_all <- counts(d_all)
  ov <- blank_row()
  ov$term <- overall_label; ov$analysis_id <- "model3"; ov$effect_type <- effect_type
  ov$contrast <- contrast_label
  ov$n_unweighted <- n_of(prep); ov$weighted <- survey_mode; ov$design_df <- ddf; ov$ci_level <- 1 - alpha
  ov$model_spec_hash <- model_spec_hash(exposure, outcome_var, c(model3_covars, ginfo$levels), n_of(prep))
  ov$notes <- sprintf("%s (fully adjusted model, exposure entered as a factor)", contrast_label)
  ov <- fill_counts(ov, cnt_all)
  ov$n_events <- if (identical(outcome_type, "cox")) NA_integer_ else cnt_all$ev_all
  fit_ov <- tryCatch(assoc_fit(prep, outcome_var, outcome_type, time_var, c(grp_col, model3_covars)), error = function(e) NULL)
  r_ov <- if (is.null(fit_ov)) NULL else pick(fit_ov, ddf)
  if (!is.null(r_ov)) {
    ov$estimate <- r_ov$estimate[1]; ov$ci_low <- r_ov$ci_low[1]; ov$ci_high <- r_ov$ci_high[1]; ov$p_value <- r_ov$p_value[1]
    if (identical(outcome_type, "cox")) ov$n_events <- n_events_of(fit_ov, outcome_type)
  }
  rows[[1]] <- ov

  interaction_tests <- list(); small_n <- list(); subgroup_missing <- list()
  for (sv in subgroups) {
    adj_this <- setdiff(model3_covars, sv)
    it <- ag_interaction_test(prep, outcome_var, outcome_type, time_var, grp_col, level, reference, sv, adj_this, "joint")
    ic <- ag_interaction_test(prep, outcome_var, outcome_type, time_var, grp_col, level, reference, sv, adj_this, "contrast")
    interaction_tests[[sv]] <- data.frame(
      subgroup = sv,
      p_interaction = if (is.null(it)) NA_real_ else it$p, df = if (is.null(it)) NA_real_ else it$df,
      method = if (is.null(it)) NA_character_ else it$method,
      p_interaction_contrast = if (is.null(ic)) NA_real_ else ic$p, df_contrast = if (is.null(ic)) NA_real_ else ic$df,
      method_contrast = if (is.null(ic)) NA_character_ else ic$method, stringsAsFactors = FALSE)
    hdr <- blank_row()
    hdr$term <- sv; hdr$group <- sv; hdr$analysis_id <- "model3"; hdr$stratum_var <- sv
    hdr$row_role <- "subgroup_header"; hdr$weighted <- survey_mode
    hdr$p_interaction <- interaction_tests[[sv]]$p_interaction
    hdr$p_interaction_contrast <- interaction_tests[[sv]]$p_interaction_contrast
    hdr_idx <- length(rows) + 1
    rows[[hdr_idx]] <- hdr

    levels_here <- {
      x_sv <- d_all[[sv]]
      levels(droplevels(if (is.factor(x_sv)) x_sv else factor(x_sv)))
    }
    n_stratified <- 0L
    for (lv in levels_here) {
      sub <- prep_subset(prep, sprintf("%s == %s", sv, deparse(lv)), label = sprintf("%s == %s", sv, lv))
      n_lv <- sub$n_cc
      row <- blank_row()
      row$term <- lv; row$group <- sv; row$analysis_id <- "model3"; row$effect_type <- effect_type
      row$stratum_var <- sv; row$stratum <- as.character(lv); row$contrast <- contrast_label
      row$n_unweighted <- n_lv; row$weighted <- survey_mode; row$ci_level <- 1 - alpha
      d_lv <- if (sub$mode == "survey") sub$design$variables else sub$data_cc
      cnt <- counts(d_lv)
      row <- fill_counts(row, cnt)
      row$n_events <- if (count_events) cnt$ev_all else NA_integer_
      if (n_lv < min_subgroup_n) small_n[[length(small_n) + 1]] <- data.frame(subgroup = sv, level = lv, n = n_lv, stringsAsFactors = FALSE)
      # Covariates with no variation inside this stratum are dropped from THIS stratum's model only
      # (as in subgroup_forest_table()); the drop is written to the row's notes.
      degenerate <- character(0)
      for (cv in adj_this) {
        if (!cv %in% names(d_lv)) next
        vals <- d_lv[[cv]]
        if (length(unique(vals[!is.na(vals)])) <= 1) degenerate <- c(degenerate, cv)
      }
      adj_use <- setdiff(adj_this, degenerate)
      flag <- ag_sg_flag(cnt, outcome_type, n_lv, length(adj_use))
      note <- character(0)
      if (length(degenerate)) note <- c(note, sprintf("Covariate(s) dropped from this stratum's model (zero within-stratum variance): %s.", paste(degenerate, collapse = ", ")))
      if (is.na(flag)) {
        # exposure levels that do not occur in this stratum cannot be estimated and are dropped
        # (the reference stays first, and it is known to occur here)
        drop_lv <- function(dd) { dd[[grp_col]] <- droplevels(dd[[grp_col]]); dd }
        sub$data_cc <- drop_lv(sub$data_cc)
        if (sub$mode == "survey") sub$design$variables <- drop_lv(sub$design$variables)
        ddf_lv <- if (sub$mode == "survey") tryCatch(survey::degf(sub$design), error = function(e) NA_real_) else NA_real_
        .fw <- character(0)
        fit_lv <- withCallingHandlers(
          tryCatch(assoc_fit(sub, outcome_var, outcome_type, time_var, c(grp_col, adj_use)), error = function(e) e),
          warning = function(w) .fw <<- c(.fw, conditionMessage(w)))
        r_lv <- if (inherits(fit_lv, "error")) NULL else pick(fit_lv, ddf_lv)
        if (!usable(r_lv)) {
          flag <- "not_estimable"
        } else if (unstable(r_lv)) {
          flag <- "unstable_estimate"
        } else {
          row$estimate <- r_lv$estimate[1]; row$ci_low <- r_lv$ci_low[1]; row$ci_high <- r_lv$ci_high[1]
          row$p_value <- r_lv$p_value[1]; row$design_df <- ddf_lv
          if (identical(outcome_type, "cox")) row$n_events <- n_events_of(fit_lv, outcome_type)
          row$model_spec_hash <- model_spec_hash(exposure, outcome_var, c(adj_use, ginfo$levels), n_lv)
        }
        if (length(.fw)) note <- c(note, sprintf("Fit warning: %s", .fw[1]))
      }
      if (!is.na(flag)) {
        row$flag <- flag
        note <- c(note, sprintf("%s not estimated: %s.", contrast_label, AG_SG_FLAG_TEXT[[flag]]))
      }
      if (length(note)) row$notes <- paste(note, collapse = " ")
      n_stratified <- n_stratified + n_lv
      rows[[length(rows) + 1]] <- row
    }
    n_overall <- n_of(prep)
    n_miss_sv <- n_overall - n_stratified
    subgroup_missing[[sv]] <- data.frame(subgroup = sv, n_overall = n_overall, n_stratified_sum = n_stratified,
                                         n_missing = n_miss_sv, stringsAsFactors = FALSE)
    if (n_miss_sv > 0) {
      rows[[hdr_idx]]$notes <- sprintf(
        "%d of %d Overall participants (%.1f%%) are missing %s and are included in the Overall estimate but excluded from every stratum of this subgroup.",
        n_miss_sv, n_overall, 100 * n_miss_sv / n_overall, sv)
    }
  }
  et <- do.call(rbind, rows)
  rownames(et) <- NULL
  list(effect_table = et, interaction_tests = do.call(rbind, interaction_tests),
       small_n_flags = if (length(small_n)) do.call(rbind, small_n) else
         data.frame(subgroup = character(0), level = character(0), n = integer(0), stringsAsFactors = FALSE),
       subgroup_missing = do.call(rbind, subgroup_missing),
       contrast = list(level = level, reference = reference, level_label = level_label,
                       reference_label = reference_label, label = contrast_label))
}

#' The two interaction tests, defined (shared by the table note, the figure footnote and the legend).
ag_subgroup_test_text <- function(sg, survey) {
  test <- if (survey) "a design-based Wald test (F reference, design degrees of freedom)" else "a likelihood ratio test"
  sprintf(paste0("P for interaction: %s of all exposure-level x subgroup product terms together, on the full sample ",
                 "(df = (exposure levels - 1) x (subgroup levels - 1)). ",
                 "P for interaction (contrast only): the same test restricted to the product terms of %s (df = subgroup levels - 1)."),
          test, sg$contrast$label)
}

#' The fixed-contrast sentence of the subgroup table/forest.
ag_subgroup_contrast_text <- function(sg, survey) {
  sprintf(paste0("Fixed contrast: %s, from the fully adjusted model with the exposure entered as a categorical variable with all its levels, ",
                 "estimated separately within each subgroup level%s; the subgroup variable is not adjusted for within its own strata. ",
                 "A stratum in which either level has no events, too few participants, or an inestimable contrast is shown without an estimate."),
          sg$contrast$label, if (survey) " as a domain of the full survey design" else "")
}

#' Table note of the subgroup table: fixed contrast, both interaction tests, and the stratum counts.
ag_subgroup_note <- function(sg, survey) {
  paste(ag_subgroup_contrast_text(sg, survey), ag_subgroup_test_text(sg, survey),
        "N is the unweighted stratum size; n (level) and n (reference) are the unweighted numbers in the two compared exposure levels within the stratum.")
}

#' Methods paragraph for the subgroup forest of a grouped exposure (appended to ag_methods_en()).
ag_subgroup_methods_en <- function(res) {
  sg <- res$sg; survey <- identical(res$design_mode, "survey")
  c_ <- sg$contrast; word <- res$effect$word
  fdr <- is.data.frame(sg$interaction_tests) && "p_adjusted" %in% names(sg$interaction_tests) && any(!is.na(sg$interaction_tests$p_adjusted))
  .join_clauses(
    sprintf("Pre-specified subgroup analyses were conducted for %s, in the order listed.", oxford(.lbl(res, res$subgroups))),
    sprintf("Because the exposure has more than two levels, the subgroup analysis reports one contrast fixed in advance, '%s' versus '%s' (reference): within each subgroup level the fully adjusted model (Model 3) was refitted with the exposure as a categorical variable with all its levels, and the %s for that contrast is shown.",
            c_$level_label, c_$reference_label, word),
    if (survey) "Under the complex survey design each subgroup level was analysed as a domain (subpopulation) of the full design, so that the design strata and clusters were retained." else "",
    "The stratifying variable was excluded from its own adjustment set (it has zero within-stratum variance there).",
    sprintf("P for interaction was derived on the full sample from %s of all exposure-level by subgroup product terms together (degrees of freedom = (number of exposure levels - 1) x (number of subgroup levels - 1)); P for interaction (contrast only) tests only the product terms of '%s' versus '%s'.",
            if (survey) "a design-based Wald test (F reference, design degrees of freedom)" else "a likelihood ratio test",
            c_$level_label, c_$reference_label),
    if (fdr) "Benjamini-Hochberg false discovery rate correction was additionally applied across the subgroup variables' P for interaction; raw and adjusted P are both reported." else "",
    "A subgroup level in which either compared exposure level had no events or too few participants is reported without an estimate.")
}

#' Results paragraph for the subgroup forest of a grouped exposure (appended to ag_results_en()).
ag_subgroup_results_en <- function(res) {
  sg <- res$sg; eff <- res$effect; ci_pct <- .ci_pct_txt(res$alpha)
  et <- sg$effect_table; it <- sg$interaction_tests
  has_adj <- "p_adjusted" %in% names(it) && any(!is.na(it$p_adjusted))
  est <- function(r) if (is.na(r$estimate)) "not estimated" else sprintf("%.2f (%s CI %s)", r$estimate, ci_pct, fmt_ci(r$ci_low, r$ci_high))
  ov <- et[is.na(et$group), , drop = FALSE]
  p_ov <- if (nrow(ov) && !is.na(ov$estimate[1])) sprintf("In the fully adjusted model for the whole analysis set, the %s for '%s' versus '%s' was %s.",
                                                          eff$word, sg$contrast$level_label, sg$contrast$reference_label, est(ov[1, ])) else ""
  per_sv <- vapply(seq_len(nrow(it)), function(i) {
    sv <- it$subgroup[i]
    lv <- et[!is.na(et$group) & et$group == sv & is.na(et$row_role), , drop = FALSE]
    shown <- if (nrow(lv)) paste(sprintf("%s %s", apply_level_labels(lv$term, sv, res$level_labels),
                                         vapply(seq_len(nrow(lv)), function(j) est(lv[j, ]), character(1))), collapse = "; ") else "no stratum"
    sprintf("By %s: %s. P for interaction = %s%s; P for interaction (contrast only) = %s.", .lbl(res, sv), shown,
            fmt_p(it$p_interaction[i], style = "bare"),
            if (has_adj && !is.na(it$p_adjusted[i])) sprintf(" (FDR-adjusted P = %s)", fmt_p(it$p_adjusted[i], style = "bare")) else "",
            fmt_p(it$p_interaction_contrast[i], style = "bare"))
  }, character(1))
  .join_clauses(p_ov, paste(per_sv, collapse = " "))
}

#' Figure legend of the subgroup forest of a grouped exposure.
ag_subgroup_legend_en <- function(res) {
  sg <- res$sg; eff <- res$effect; survey <- identical(res$design_mode, "survey")
  svy_note <- survey_design_note(res$design_mode)
  sprintf("Figure. Association between %s and %s across pre-specified subgroups, for the fixed contrast %s. Squares (strata) and the diamond (Overall) represent the %s%s with %s CI; area is proportional to precision. Adjusted for %s, except the stratifying variable, which was not adjusted for in its own analysis.%s %s %s",
          .lbl(res, res$exposure), .lbl(res, res$outcome_var), sg$contrast$label, eff$abbr, if (eff$ratio) " (log scale)" else "",
          .ci_pct_txt(res$alpha), oxford(.lbl(res, res$models$model3)), if (nzchar(svy_note)) paste0(" ", svy_note) else "",
          ag_subgroup_test_text(sg, survey), "Strata without an estimate are shown blank.")
}

# ---------------------------------------------------------------- report ----

.ag_step_txt <- function(ginfo) if (identical(ginfo$route, "cuts")) "grade" else "step"

ag_methods_en <- function(res) {
  g <- res$grouped
  eff <- res$effect
  ex <- .lbl(res, res$exposure)
  pkgs <- unique(c(if (identical(res$design_mode, "survey")) "survey", if (res$outcome_type == "cox") "survival"))
  if (!length(pkgs)) pkgs <- "stats"
  p_study <- .join_clauses(
    sprintf("This was a %s analysis based on an input dataset of %d participants.", res$design, res$n_total),
    missing_data_statement(variables = .lbl(res, res$needed_vars), n_excluded = res$n_dropped, n_total = res$n_total),
    "The same complete-case analysis set was used for every adjustment tier (Model 1, 2, and 3) so that N is identical across models and any change in the estimate across tiers reflects adjustment, not sample turnover.")
  p_survey <- if (identical(res$design_mode, "survey"))
    survey_weighting_statement(artifacts = "the Model 1-3 table and the exposure-level table", scope = sprintf(" for %s", ex)) else ""
  model_clause <- function(tier_name, covars, rationale) {
    if (!length(covars)) {
      if (identical(tier_name, "Model 1")) "Model 1 was not adjusted for any covariates." else sprintf("%s was not adjusted for any additional covariates.", tier_name)
    } else {
      rat <- if (!is.null(rationale) && nzchar(rationale)) sprintf(" (%s)", rationale) else ""
      sprintf("%s was adjusted for %s%s.", tier_name, oxford(.lbl(res, covars)), rat)
    }
  }
  p_models <- .join_clauses(
    model_clause("Model 1", res$models$model1, NULL),
    model_clause("Model 2", res$models$model2, res$models_rationale$model2),
    model_clause("Model 3", res$models$model3, res$models_rationale$model3),
    "Model 2's covariate set is a subset of Model 3's by construction.")
  jt_phr <- if (identical(res$design_mode, "survey"))
    "a design-based Wald test (F reference, design degrees of freedom) of all level contrasts together"
  else "a likelihood ratio test comparing the models with and without the exposure-level terms"
  if (identical(g$route, "cuts")) {
    cn <- paste(vapply(g$cuts, ag_num, character(1)), collapse = ", ")
    side <- if (identical(g$closed, "right")) "right-closed intervals (a, b]" else "left-closed intervals [a, b)"
    p_exp <- .join_clauses(
      sprintf("%s was categorised into %d groups using pre-specified cut points (%s; %s) fixed before the analysis; the lowest group was the reference.", ex, g$k, cn, side),
      sprintf("The %s for each higher group versus the reference group was estimated in every adjustment tier, and the joint P value for all group contrasts was derived from %s.", eff$word, jt_phr),
      sprintf("For the test for trend, the ordinal grade of each group (1 to %d) was entered as a single continuous term, giving the %s per one-grade increase (P for trend); this assumes a log-linear change across grades and does not replace the group-specific contrasts.", g$k, eff$word))
  } else {
    p_exp <- .join_clauses(
      sprintf("%s was analysed as a categorical exposure with %d levels (%s); '%s' was the reference level%s.", ex, g$k,
              paste(g$levels, collapse = ", "), g$ref,
              if (is.null(opt_ref_note(g))) "" else opt_ref_note(g)),
      sprintf("The %s for each non-reference level versus the reference level was estimated in every adjustment tier, and the joint P value for all level contrasts was derived from %s.", eff$word, jt_phr),
      if (length(g$order)) sprintf("A pre-specified order (%s) was used for a test for trend: the position of each level in that order (1 to %d) was entered as a single continuous term, giving the %s per one step (P for trend)%s; this assumes a log-linear change across the ordered levels and does not replace the level-specific contrasts.",
                                   paste(g$order, collapse = " < "), length(g$order), eff$word,
                                   if (length(g$outside)) sprintf(", with level(s) outside the order (%s) entered into that model as separate indicator terms so that the same participants were analysed", paste(g$outside, collapse = ", ")) else "") else "",
      if (!is.null(g$missing_level)) sprintf("The level '%s' encodes informative missingness: participants whose exposure was not recorded were kept as their own level rather than imputed or excluded, so its contrast with the reference level describes that recording pattern and is not an effect of the exposure itself.", g$missing_level) else "")
  }
  ddf_used <- if (identical(res$design_mode, "survey")) {
    v <- res$mp$effect_table$design_df[!is.na(res$mp$effect_table$design_df)]
    if (length(v)) v[1] else NA_real_
  } else NA_real_
  p_df <- if (identical(res$design_mode, "survey") && !is.na(ddf_used)) sprintf(
    "Confidence intervals and P values for every coefficient estimate under the complex survey design used a Wald t/F reference with the survey design degrees of freedom (degf(design) = %d).", as.integer(round(ddf_used))) else ""
  p_entry <- entry_methods_en(res)
  p_soft <- software_statement(pkgs, alpha = res$alpha)
  p_sub <- if (!is.null(res$sg)) ag_subgroup_methods_en(res) else ""
  parts <- c(p_study, p_survey, p_models, p_entry, p_exp, p_sub, p_df, p_soft)
  paste(parts[nzchar(parts)], collapse = "\n\n")
}

opt_ref_note <- function(g) {
  if (isTRUE(g$ref_defaulted)) " (the first level in the declared order or sort order, because --exposure-ref was not given)" else NULL
}

ag_results_en <- function(res) {
  g <- res$grouped
  eff <- res$effect
  et <- res$mp$effect_table
  ex <- .lbl(res, res$exposure)
  ci_pct <- .ci_pct_txt(res$alpha)
  null_v <- if (eff$ratio) 1 else 0
  m3 <- et[et$analysis_id == "model3" & et$term == res$exposure, , drop = FALSE]
  m1 <- et[et$analysis_id == "model1" & et$term == res$exposure, , drop = FALSE]
  lv_rows <- function(d) d[!is.na(d$level) & d$level %in% setdiff(g$levels, g$ref), , drop = FALSE]
  r3 <- lv_rows(m3); r1 <- lv_rows(m1)
  r3 <- r3[match(setdiff(g$levels, g$ref), r3$level), , drop = FALSE]
  r1 <- r1[match(setdiff(g$levels, g$ref), r1$level), , drop = FALSE]
  n_ev <- n_events_of(res$mp$fits$model3, res$outcome_type)
  p_sample <- sprintf("The Model 3 complete-case analysis set comprised %d participants%s.", res$mp$n_cc,
                      if (!is.na(n_ev)) sprintf(" (%d events)", n_ev) else "")
  p_levels <- sprintf("Participants were distributed across the exposure levels as follows: %s.",
                      paste(sprintf("%s (n=%d)", g$levels, as.integer(g$n_unweighted[g$levels])), collapse = "; "))
  one <- function(d, i) sprintf("%.2f (%s CI %s, %s) for '%s'", d$estimate[i], ci_pct,
                               fmt_ci(d$ci_low[i], d$ci_high[i]), fmt_p(d$p_value[i]), d$level[i])
  p_m3 <- if (nrow(r3)) sprintf("In the fully adjusted model, compared with the reference level ('%s'), the %s was %s.", g$ref,
                                eff$word, paste(vapply(seq_len(nrow(r3)), function(i) one(r3, i), character(1)), collapse = "; ")) else ""
  p_m1 <- if (nrow(r1)) sprintf("The corresponding unadjusted (Model 1) %ss were %s.", eff$abbr,
                                paste(vapply(seq_len(nrow(r1)), function(i) one(r1, i), character(1)), collapse = "; ")) else ""
  jt <- res$mp$joint[res$mp$joint$analysis_id == "model3", ]
  p_joint <- if (nrow(jt) && !is.na(jt$joint_p[1])) sprintf("The joint test of all %d level contrast(s) in the fully adjusted model gave %s.", g$k - 1L, fmt_p(jt$joint_p[1])) else ""
  tr <- res$mp$trend
  tr3 <- if (!is.null(tr)) tr[tr$analysis_id == "model3", ] else NULL
  p_trend <- if (!is.null(tr3) && nrow(tr3) && !is.na(tr3$trend_estimate[1])) sprintf(
    "Per one %s along the ordered levels, the fully adjusted %s was %.2f (%s CI %s, %s). This per-%s estimate summarises a log-linear trend only; the level-specific contrasts above are the primary result%s.",
    .ag_step_txt(g), eff$word, tr3$trend_estimate[1], ci_pct, fmt_ci(tr3$trend_ci_low[1], tr3$trend_ci_high[1]),
    fmt_p(tr3$trend_p[1]), .ag_step_txt(g),
    if (!is.na(jt$joint_p[1]) && jt$joint_p[1] < res$alpha) ", in particular when the joint test of the level contrasts rejects" else "") else ""
  p_miss <- if (!is.null(g$missing_level)) sprintf("The contrast for '%s' compares participants whose exposure was not recorded with the reference level; it reflects informative missingness and is not an exposure effect.", g$missing_level) else ""
  p_sub <- if (!is.null(res$sg)) ag_subgroup_results_en(res) else ""
  all_parts <- c(p_sample, p_levels, p_m3, p_m1, p_joint, p_trend, p_miss, p_sub)
  paste(all_parts[nzchar(all_parts)], collapse = "\n\n")
}

# ------------------------------------------------- forest axis title (M-09) ----
# On the content-gated path the figure must carry the exposure's FULL supplied label (verbatim, from
# --var-meta) and the M-09 text audit classifies every rendered line. A one-line title
# "<effect> for <label>" is kept whenever it fits under the plot (that is forestploter's own xlab, as
# on every legacy run). A long supplied description cannot be shortened (the audit compares the full
# label) and one line would run off the canvas, so it is wrapped inside the width of the plot and set
# as its own block of consecutive lines under the tick labels, below the effect name and a blank line.

AG_XLAB_EFFECT <- c(OR = "Odds ratio (95% CI)", HR = "Hazard ratio (95% CI)", RR = "Risk ratio (95% CI)",
                    IRR = "IRR (95% CI)", beta = "beta (95% CI)")

ag_text_width_in <- function(txt, fontsize) {
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  grid::convertWidth(grid::grobWidth(grid::textGrob(txt, gp = grid::gpar(fontsize = fontsize))), "in", valueOnly = TRUE)
}

#' Where the title is centred (inches from the left edge) and how wide it may be: the centre of the CI
#' column of a forest_plot() result, and twice the distance from it to the nearer canvas edge.
ag_forest_title_geometry <- function(fp) {
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  w <- grid::convertWidth(fp$plot$widths, "in", valueOnly = TRUE)
  lay <- fp$plot$layout; ci <- lay[grepl("^ci-", lay$name), , drop = FALSE]
  if (!nrow(ci)) return(list(centre = sum(w) / 2, total = sum(w), room = sum(w)))
  l <- min(ci$l); r <- max(ci$r)
  centre <- sum(w[seq_len(l - 1L)]) + sum(w[l:r]) / 2
  list(centre = centre, total = sum(w), room = max(0, 2 * min(centre, sum(w) - centre) - 8 / 25.4))
}

#' Subgroup forest with its axis title for the M-09 path. `build(xlab)` returns a forest_plot() result.
ag_forest_with_axis_title <- function(build, abbr, label, alpha = 0.05, fontsize = 10) {
  one <- paste(abbr, "for", label)
  fp <- build(one)
  geo <- ag_forest_title_geometry(fp)
  if (ag_text_width_in(one, fontsize) <= geo$room) return(fp)
  fp <- build(NULL)
  geo <- ag_forest_title_geometry(fp)
  per_char <- ag_text_width_in(label, fontsize) / max(1L, nchar(label))
  chars <- max(20L, floor(geo$room / per_char * 0.9))
  head <- if (isTRUE(all.equal(alpha, 0.05)) && abbr %in% names(AG_XLAB_EFFECT)) AG_XLAB_EFFECT[[abbr]]
  txt <- paste(c(head, paste(strwrap(label, width = chars), collapse = "\n")), collapse = "\n\n")
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  g <- grid::textGrob(txt, x = grid::unit(geo$centre / geo$total, "npc"), y = grid::unit(1, "npc") - grid::unit(3, "mm"),
                      just = c("centre", "top"), gp = grid::gpar(fontsize = fontsize))
  h <- grid::convertHeight(grid::grobHeight(g), "mm") + grid::unit(6, "mm")
  p <- gtable::gtable_add_rows(fp$plot, heights = h, pos = -1)
  fp$plot <- gtable::gtable_add_grob(p, g, t = nrow(p), l = 1, r = ncol(p), clip = "off", name = "ms_axis_title")
  fp$height_in <- grid::convertHeight(sum(fp$plot$heights), "in", valueOnly = TRUE) + 0.15
  fp
}
