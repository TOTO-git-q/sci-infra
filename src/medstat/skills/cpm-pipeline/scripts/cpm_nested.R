# cpm_nested.R -- nested-model incremental discrimination route of cpm-pipeline
# (--compare-nested). Core (estimation), QC (CPM-14..CPM-20) and report
# (tables, ROC figure, drafted Methods/Results) for ONE question: for a binary
# outcome, does adding term(s) to a base logistic model change the area under
# the ROC curve, when both models are fitted on exactly the same rows?
# ASCII only (CONVENTIONS.md sec 2).
#
# Apparent performance only: no optimism correction, no NRI/IDI (see
# references/method-notes.md). The nested likelihood-ratio test is the valid
# test of the added terms; the paired DeLong P is reported but is descriptive
# for nested models fitted on the same data (Demler 2012, PMID 22415937).
#
# Sourced by run_cpm.R AFTER cpm_core.R/cpm_qc.R (uses .cpm_row from cpm_qc.R
# and render helpers from _shared). The existing routes never call anything
# defined here.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# Pre-specified wording thresholds (references/method-notes.md section 2).
CPM_NESTED_DELTA_IMPROVED <- 0.02   # delta AUC needed (with CI excluding 0) to say "improved"
CPM_NESTED_DELTA_NEGLIGIBLE <- 0.01 # CI excludes 0 but delta below this: "clinically negligible"

# Phrases that may only appear for a comparison that meets the threshold.
.CPM_NESTED_BANNED_RE <- paste0(
  "(improv(ed|es|ement|ements|ing)\\s+(in\\s+|of\\s+)?(the\\s+)?(model\\s+)?",
  "(prediction|predictive|discrimination|performance|AUC))|(better\\s+(prediction|discrimination))")

# ---------------------------------------------------------------- parsing ----

.cn_csv <- function(s) if (is.null(s) || !nzchar(s)) character(0) else trimws(strsplit(s, ",", fixed = TRUE)[[1]])

#' Build the named list of base covariate sets from --base-covars / --base-sets.
cpm_nested_parse_base_sets <- function(base_covars = NULL, base_sets = NULL) {
  has_a <- !is.null(base_covars) && nzchar(base_covars)
  has_b <- !is.null(base_sets) && nzchar(base_sets)
  if (has_a && has_b) {
    stop("MS_INVALID_PARAMETER: pass either --base-covars (one base set) or --base-sets (several named sets), not both.", call. = FALSE)
  }
  if (!has_a && !has_b) {
    stop("MS_INVALID_PARAMETER: --compare-nested needs --base-covars a,b or --base-sets 'name1=a,b;name2=a,e'.", call. = FALSE)
  }
  if (has_a) {
    v <- .cn_csv(base_covars)
    out <- list(base = v)
  } else {
    parts <- trimws(strsplit(base_sets, ";", fixed = TRUE)[[1]])
    parts <- parts[nzchar(parts)]
    out <- list()
    for (p in parts) {
      j <- regexpr("=", p, fixed = TRUE)
      if (j < 0) stop(sprintf("MS_INVALID_PARAMETER: could not parse base set '%s' as name=a,b.", p), call. = FALSE)
      nm <- trimws(substr(p, 1, j - 1)); vv <- .cn_csv(substr(p, j + 1, nchar(p)))
      if (!nzchar(nm) || !length(vv)) stop(sprintf("MS_INVALID_PARAMETER: base set '%s' needs a name and at least one covariate.", p), call. = FALSE)
      if (nm %in% names(out)) stop(sprintf("MS_INVALID_PARAMETER: duplicate base set name '%s'.", nm), call. = FALSE)
      out[[nm]] <- vv
    }
  }
  for (nm in names(out)) {
    if (!length(out[[nm]])) stop("MS_INVALID_PARAMETER: a base set is empty; the base model needs at least one covariate.", call. = FALSE)
    if (anyDuplicated(out[[nm]])) stop(sprintf("MS_INVALID_PARAMETER: base set '%s' repeats a covariate.", nm), call. = FALSE)
  }
  out
}

# ------------------------------------------------------------------- core ----

#' Two logistic models on the SAME rows. Both are fitted on one data frame, and
#' the row identity is asserted afterwards (CPM-14).
cpm_nested_assert_same_rows <- function(m0, m1, label = "comparison") {
  r0 <- rownames(stats::model.frame(m0)); r1 <- rownames(stats::model.frame(m1))
  if (!identical(r0, r1)) {
    stop(sprintf(paste0("MS_NESTED_ROW_MISMATCH: the base and the extended model of %s were not fitted on the same rows ",
                        "(%d vs %d). An incremental-discrimination comparison on different rows is meaningless; refused."),
                 label, length(r0), length(r1)), call. = FALSE)
  }
  invisible(TRUE)
}

.cn_fit_glm <- function(f, d, label) {
  sep <- FALSE
  m <- withCallingHandlers(
    tryCatch(stats::glm(f, family = stats::binomial(), data = d),
             error = function(e) stop(sprintf("MS_MODEL_FAILED: logistic fit failed for %s: %s", label, conditionMessage(e)), call. = FALSE)),
    warning = function(w) { if (grepl("numerically 0 or 1", conditionMessage(w), fixed = TRUE)) sep <<- TRUE })
  list(model = m, separation = sep)
}

.cn_formula <- function(y, x) stats::as.formula(paste0("`", y, "` ~ ", paste0("`", x, "`", collapse = " + ")))

#' One nested comparison. `d` must already be the complete-case data of this
#' comparison. Returns list(row = 1-row data.frame, roc = ROC coordinates).
cpm_nested_compare <- function(d, outcome, base, added, base_name = "base", subset_label = "full",
                               alpha = 0.05, grid = seq(0, 1, by = 0.01)) {
  if (!requireNamespace("pROC", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: package 'pROC' is required by cpm-pipeline --compare-nested. Install with install.packages('pROC').", call. = FALSE)
  }
  label <- sprintf("%s / %s", base_name, subset_label)
  y <- d[[outcome]]
  f0 <- .cn_fit_glm(.cn_formula(outcome, base), d, label)
  f1 <- .cn_fit_glm(.cn_formula(outcome, c(base, added)), d, label)
  m0 <- f0$model; m1 <- f1$model
  cpm_nested_assert_same_rows(m0, m1, label)
  if (nrow(stats::model.frame(m1)) != nrow(d)) {
    stop(sprintf("MS_NESTED_ROW_MISMATCH: the fitted rows of %s differ from the complete-case rows it was built on.", label), call. = FALSE)
  }
  lr <- stats::anova(m0, m1, test = "Chisq")
  lrt_df <- lr$Df[2]
  if (!is.finite(lrt_df) || lrt_df < 1) {
    stop(sprintf(paste0("MS_INVALID_PARAMETER: the added term(s) add no estimable parameter to the base model in %s ",
                        "(aliased with the base set, or constant in this subset)."), label), call. = FALSE)
  }
  p0 <- stats::fitted(m0); p1 <- stats::fitted(m1)
  r0 <- pROC::roc(y, p0, levels = c(0, 1), direction = "<", quiet = TRUE)
  r1 <- pROC::roc(y, p1, levels = c(0, 1), direction = "<", quiet = TRUE)
  v0 <- pROC::var(r0, method = "delong"); v1 <- pROC::var(r1, method = "delong")
  cv <- pROC::cov(r0, r1, method = "delong")
  a0 <- as.numeric(pROC::auc(r0)); a1 <- as.numeric(pROC::auc(r1))
  z <- stats::qnorm(1 - alpha / 2)
  dif <- a1 - a0
  se <- sqrt(max(v1 + v0 - 2 * cv, 0))
  p_dl <- tryCatch(pROC::roc.test(r1, r0, method = "delong", paired = TRUE)$p.value, error = function(e) NA_real_)
  n_ev <- sum(y == 1); n <- nrow(d)
  n_par <- length(stats::coef(m1)) - 1L
  row <- data.frame(
    outcome = outcome,
    comparison = sprintf("%s: %s  vs  + %s", base_name, paste(base, collapse = " + "), paste(added, collapse = " + ")),
    subset = subset_label, n = n, events = n_ev,
    base_model = paste(base, collapse = "+"), added = paste(added, collapse = "+"),
    auc0 = a0, auc0_lo = a0 - z * sqrt(v0), auc0_hi = a0 + z * sqrt(v0),
    auc1 = a1, auc1_lo = a1 - z * sqrt(v1), auc1_hi = a1 + z * sqrt(v1),
    dauc = dif, dauc_lo = if (se > 0) dif - z * se else NA_real_, dauc_hi = if (se > 0) dif + z * se else NA_real_,
    p_delong = p_dl,
    lrt_chisq = lr$Deviance[2], lrt_df = lrt_df, lrt_p = lr$`Pr(>Chi)`[2],
    base_name = base_name, same_rows = TRUE,
    converged = isTRUE(m0$converged) && isTRUE(m1$converged),
    separation = isTRUE(f0$separation) || isTRUE(f1$separation),
    epv = min(n_ev, n - n_ev) / max(n_par, 1L),
    stringsAsFactors = FALSE)
  rc <- function(r, lab) {
    cc <- pROC::coords(r, x = grid, input = "specificity", ret = c("specificity", "sensitivity"))
    data.frame(model = lab, specificity = cc$specificity, sensitivity = cc$sensitivity, stringsAsFactors = FALSE)
  }
  roc_df <- rbind(rc(r0, "base"), rc(r1, "extended"))
  list(row = row, roc = roc_df)
}

#' Wording class of one comparison. "improved" requires delta >= 0.02 AND a CI
#' that excludes 0 (CPM-16, references/method-notes.md section 2).
cpm_nested_wording <- function(dauc, lo, hi) {
  if (!is.finite(dauc) || !is.finite(lo) || !is.finite(hi)) return("undetermined")
  if (hi < 0) return("lower")
  if (lo > 0 && dauc >= CPM_NESTED_DELTA_IMPROVED) return("improved")
  if (lo > 0 && dauc >= CPM_NESTED_DELTA_NEGLIGIBLE) return("small")
  if (lo > 0) return("negligible")
  "none"
}

#' Run every comparison: each base set x (full cohort + each subset level).
#' `dat` is the raw data frame (factor columns already declared). Returns
#' list(table, roc, comparisons).
cpm_nested_run <- function(dat, outcome, base_sets, added, subset_var = NULL, subset_levels = NULL,
                           alpha = 0.05, verbose = TRUE) {
  need <- unique(c(outcome, unlist(base_sets), added, subset_var))
  miss <- need[!need %in% names(dat)]
  if (length(miss)) stop(sprintf("MS_MISSING_COLUMNS: column(s) not found in data: %s", paste(miss, collapse = ", ")), call. = FALSE)
  if (!is.numeric(dat[[outcome]]) && !is.logical(dat[[outcome]])) {
    stop(sprintf("MS_INVALID_PARAMETER: outcome '%s' must be coded 0/1 (numeric).", outcome), call. = FALSE)
  }
  yv <- dat[[outcome]]
  if (any(!is.na(yv) & !(yv %in% c(0, 1)))) {
    stop(sprintf("MS_INVALID_PARAMETER: outcome '%s' must be coded 0/1; found other values.", outcome), call. = FALSE)
  }
  dat[[outcome]] <- as.numeric(yv)
  if (any(added %in% unlist(base_sets))) {
    stop("MS_INVALID_PARAMETER: --added-covars overlaps with a base set; the extended model must add something new.", call. = FALSE)
  }
  if (outcome %in% c(unlist(base_sets), added)) {
    stop("MS_INVALID_PARAMETER: the outcome column cannot also be a covariate.", call. = FALSE)
  }
  if (!is.null(subset_var) && nzchar(subset_var)) {
    if (!length(subset_levels)) stop("MS_INVALID_PARAMETER: --subset-var needs --subset-levels.", call. = FALSE)
    present <- unique(as.character(dat[[subset_var]]))
    bad <- setdiff(subset_levels, present)
    if (length(bad)) stop(sprintf("MS_INVALID_PARAMETER: --subset-levels value(s) not present in '%s': %s", subset_var, paste(bad, collapse = ", ")), call. = FALSE)
  } else {
    subset_var <- NULL; subset_levels <- NULL
  }
  subsets <- c(list(list(label = "full", keep = rep(TRUE, nrow(dat)))),
               lapply(subset_levels, function(lv) list(label = sprintf("%s=%s", subset_var, lv),
                                                       keep = !is.na(dat[[subset_var]]) & as.character(dat[[subset_var]]) == lv)))
  rows <- list(); rocs <- list(); k <- 0L
  for (ss in subsets) {
    for (bn in names(base_sets)) {
      base <- base_sets[[bn]]
      vars <- unique(c(outcome, base, added))
      d <- dat[ss$keep & stats::complete.cases(dat[, vars, drop = FALSE]), vars, drop = FALSE]
      for (cn in setdiff(vars, outcome)) {
        if (is.character(d[[cn]])) d[[cn]] <- factor(d[[cn]])
        if (is.factor(d[[cn]])) d[[cn]] <- droplevels(d[[cn]])
      }
      label <- sprintf("%s / %s", bn, ss$label)
      if (nrow(d) == 0L) stop(sprintf("MS_INSUFFICIENT_DATA: no complete-case rows for %s.", label), call. = FALSE)
      if (length(unique(d[[outcome]])) < 2L) stop(sprintf("MS_INSUFFICIENT_DATA: the outcome has a single class in %s.", label), call. = FALSE)
      res <- cpm_nested_compare(d, outcome, base, added, base_name = bn, subset_label = ss$label, alpha = alpha)
      k <- k + 1L
      res$row$comparison_id <- sprintf("%s | %s", bn, ss$label)
      res$roc$comparison_id <- res$row$comparison_id
      rows[[k]] <- res$row; rocs[[k]] <- res$roc
      if (verbose) cat(sprintf("      [%s] n=%d events=%d AUC %.3f -> %.3f ; dAUC %+.4f ; LRT chi2=%.1f df=%d\n",
                               label, res$row$n, res$row$events, res$row$auc0, res$row$auc1, res$row$dauc,
                               res$row$lrt_chisq, as.integer(res$row$lrt_df)))
    }
  }
  tab <- do.call(rbind, rows); rownames(tab) <- NULL
  tab$wording <- mapply(cpm_nested_wording, tab$dauc, tab$dauc_lo, tab$dauc_hi)
  list(table = tab, roc = do.call(rbind, rocs))
}

# ----------------------------------------------------------------- report ----

.cn_lbl <- function(v, labels) {
  if (is.null(labels)) return(v)
  hit <- v %in% names(labels); v[hit] <- unname(labels[v[hit]]); v
}
.cn_join <- function(v, labels) paste(.cn_lbl(v, labels), collapse = ", ")
.cn_p <- function(p) if (!is.finite(p)) "NA" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
.cn_p_exact <- function(p) {
  if (!is.finite(p)) return("P = NA")
  if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)
}

.cn_subset_phrase <- function(s) {
  if (identical(s, "full")) "In the full cohort" else {
    kv <- strsplit(s, "=", fixed = TRUE)[[1]]
    sprintf("In the subset with %s = %s", kv[1], paste(kv[-1], collapse = "="))
  }
}

#' One Results paragraph for one comparison (built only from the numbers).
cpm_nested_paragraph <- function(r, labels = NULL, alpha = 0.05) {
  lvl <- sprintf("%.0f%%", 100 * (1 - alpha))
  base <- strsplit(r$base_model, "+", fixed = TRUE)[[1]]
  added <- strsplit(r$added, "+", fixed = TRUE)[[1]]
  bl <- if (identical(r$base_name, "base")) "base model" else sprintf("base model '%s'", r$base_name)
  head <- sprintf("%s (%s: %s; n = %d, events = %d), the AUC was %.3f (%s CI %.3f to %.3f) without and %.3f (%s CI %.3f to %.3f) with %s added.",
                  .cn_subset_phrase(r$subset), bl, .cn_join(base, labels), r$n, r$events,
                  r$auc0, lvl, r$auc0_lo, r$auc0_hi, r$auc1, lvl, r$auc1_lo, r$auc1_hi, .cn_join(added, labels))
  dl <- sprintf("The difference in AUC was %+.4f (%s CI %+.4f to %+.4f; paired DeLong %s). The likelihood-ratio test of the added term(s) gave chi-square = %.1f on %d df (%s).",
                r$dauc, lvl, r$dauc_lo, r$dauc_hi, .cn_p_exact(r$p_delong), r$lrt_chisq, as.integer(r$lrt_df), .cn_p_exact(r$lrt_p))
  w <- r$wording
  interp <- switch(w,
    improved = sprintf("The increment meets the pre-specified threshold (at least %.2f with a confidence interval excluding zero) and is described as improved discrimination in these data (apparent, not optimism-corrected).", CPM_NESTED_DELTA_IMPROVED),
    small = sprintf("The increment is statistically detectable but below the pre-specified %.2f threshold; it is a small gain in AUC and does not meet the criterion for describing discrimination as improved.", CPM_NESTED_DELTA_IMPROVED),
    negligible = sprintf("The increment is statistically detectable but clinically negligible (below %.2f).", CPM_NESTED_DELTA_NEGLIGIBLE),
    lower = "The AUC was lower with the added term(s) (apparent estimate; the extra parameters were fitted to the same data).",
    none = "The confidence interval for the difference includes zero, so no AUC increment was demonstrated.",
    "The AUC difference could not be assessed (the variance of the difference was not estimable).")
  paste(head, dl, interp)
}

cpm_nested_methods <- function(tab, outcome_label, base_sets, added, subset_var, subset_levels, labels, alpha, seed) {
  lvl <- sprintf("%.0f%%", 100 * (1 - alpha))
  bs <- vapply(names(base_sets), function(n) sprintf("%s (%s)", n, .cn_join(base_sets[[n]], labels)), character(1))
  pk <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "unknown")
  c(sprintf("Incremental discrimination was assessed for %s. For each comparison, a base logistic regression model (%s) and an extended model adding %s were fitted to exactly the same participants: rows with a missing value on any variable of either model were excluded before fitting, and row identity of the two fits was verified for every comparison.",
            if (identical(outcome_label, "the outcome")) "the binary outcome" else sprintf("%s (binary outcome)", outcome_label),
            paste(bs, collapse = "; "), .cn_join(added, labels)),
    sprintf("Discrimination was summarised by the area under the receiver operating characteristic curve (AUC) of each model's fitted probabilities with DeLong %s confidence intervals. The difference in AUC (extended minus base) and its %s confidence interval were obtained from the DeLong covariance matrix of the two correlated AUCs (variance of the base AUC plus variance of the extended AUC minus twice their covariance), and the paired DeLong test is reported alongside. The nested models were also compared with a likelihood-ratio test, which is the test of whether the added term(s) are associated with the outcome.", lvl, lvl),
    "All AUC values are apparent: the models were estimated and evaluated in the same data, with no optimism correction, so they overstate out-of-sample performance and the increments should be read as descriptive. No reclassification statistics (NRI, IDI) were computed.",
    sprintf("A gain in AUC is labelled \"improved\" only when it is at least %.2f and its confidence interval excludes zero (a pre-specified convention); smaller gains are described as small or negligible even when statistically detectable. No adjustment for multiple comparisons was applied to the %d comparison(s)%s.",
            CPM_NESTED_DELTA_IMPROVED, nrow(tab),
            if (!is.null(subset_var) && length(subset_levels)) sprintf(", which were repeated in the subset(s) defined by %s = %s", .cn_lbl(subset_var, labels), paste(subset_levels, collapse = ", ")) else ""),
    sprintf("Analyses used R %s with pROC %s; the random seed was %d.", paste(R.version$major, R.version$minor, sep = "."), pk("pROC"), seed))
}

cpm_nested_results <- function(tab, labels, alpha) {
  intro <- sprintf("%d nested comparison(s) were run (Table 1; Figure 1). All AUC values are apparent (no optimism correction).", nrow(tab))
  paras <- vapply(seq_len(nrow(tab)), function(i) cpm_nested_paragraph(tab[i, ], labels, alpha), character(1))
  list(intro = intro, paragraphs = paras)
}

cpm_nested_legend <- function(tab, alpha) {
  sprintf("Figure 1. Receiver operating characteristic curves of the base model and the extended model (base plus added term(s)) for each comparison, fitted on the same rows. AUC with DeLong %.0f%% confidence intervals is printed in each panel; all curves are apparent (no optimism correction).", 100 * (1 - alpha))
}

#' ROC figure (one panel per comparison). Returns invisible(ggplot).
cpm_nested_roc_figure <- function(tab, roc) {
  roc$panel <- factor(roc$comparison_id, levels = unique(tab$comparison_id))
  lab <- data.frame(panel = factor(tab$comparison_id, levels = levels(roc$panel)),
                    text = sprintf("AUC %.3f vs %.3f", tab$auc0, tab$auc1), stringsAsFactors = FALSE)
  roc$model_f <- factor(ifelse(roc$model == "base", "Base model", "Base + added term(s)"),
                        levels = c("Base model", "Base + added term(s)"))
  g <- ggplot2::ggplot(roc, ggplot2::aes(x = 1 - specificity, y = sensitivity, colour = model_f, linetype = model_f)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_text(data = lab, ggplot2::aes(x = 0.98, y = 0.06, label = text), inherit.aes = FALSE,
                       hjust = 1, size = 2.6) +
    ggplot2::facet_wrap(~panel, ncol = min(3L, nlevels(roc$panel)), labeller = ggplot2::label_wrap_gen(30)) +
    ggplot2::scale_colour_manual(values = c("Base model" = "grey35", "Base + added term(s)" = "#B03A2E")) +
    ggplot2::scale_linetype_manual(values = c("Base model" = "dashed", "Base + added term(s)" = "solid")) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(x = "1 - specificity", y = "Sensitivity", colour = NULL, linetype = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(size = 7))
  invisible(g)
}

# --------------------------------------------------------------------- QC ----

#' ctx: tab (result table), paragraphs (character, one per comparison, same order),
#'      other_text (Methods text, scanned only when no comparison qualifies), strict.
cpm_nested_qc <- function(ctx) {
  tab <- ctx$tab
  blocking_ids <- c("CPM-14", "CPM-16", "CPM-18")
  rows <- list()
  # CPM-14 same rows (blocking). The engine asserts row identity before any
  # AUC is computed, so a violation never reaches this table; the row records
  # the evidence (every comparison carries same_rows = TRUE).
  bad <- !tab$same_rows
  rows$r14 <- .cpm_row("CPM-14", "high", any(bad),
    if (any(bad)) sprintf("The base and extended models were not fitted on the same rows in: %s. The comparison is invalid.", paste(tab$comparison_id[bad], collapse = "; "))
    else sprintf("Not triggered: in all %d comparison(s) the base and extended models were fitted on identical rows (verified by row identity).", nrow(tab)),
    blocking_ids)
  # CPM-15 statistically detectable, clinically negligible.
  neg <- tab$wording == "negligible"
  rows$r15 <- .cpm_row("CPM-15", "medium", any(neg),
    if (any(neg)) sprintf("Delta AUC CI excludes 0 but the increment is below %.2f in: %s. Say statistically detectable, clinically negligible; do not call it improved prediction.", CPM_NESTED_DELTA_NEGLIGIBLE, paste(tab$comparison_id[neg], collapse = "; "))
    else sprintf("Not triggered: no comparison has a delta AUC CI excluding 0 with an increment below %.2f.", CPM_NESTED_DELTA_NEGLIGIBLE),
    blocking_ids)
  # CPM-16 wording gate (safety net over the generator).
  qual <- tab$wording == "improved"
  paras <- ctx$paragraphs
  viol <- which(!qual & grepl(.CPM_NESTED_BANNED_RE, paras, ignore.case = TRUE, perl = TRUE))
  other_viol <- !any(qual) && grepl(.CPM_NESTED_BANNED_RE, paste(ctx$other_text %||% "", collapse = " "), ignore.case = TRUE, perl = TRUE)
  rows$r16 <- .cpm_row("CPM-16", "high", length(viol) > 0 || other_viol,
    if (length(viol) > 0 || other_viol) "The draft uses improved-prediction wording for a comparison whose delta AUC is below 0.02 or whose CI includes 0."
    else sprintf("Not triggered: improved-discrimination wording appears only for comparisons with delta AUC >= %.2f and a CI excluding 0 (%d of %d).", CPM_NESTED_DELTA_IMPROVED, sum(qual), nrow(tab)),
    blocking_ids)
  # CPM-17 events per parameter.
  lowepv <- tab$epv < 10
  rows$r17 <- .cpm_row("CPM-17", "medium", any(lowepv),
    if (any(lowepv)) sprintf("Fewer than 10 events (or non-events) per parameter of the extended model in: %s. Apparent AUC increments are more optimistic at low events per parameter.", paste(tab$comparison_id[lowepv], collapse = "; "))
    else "Not triggered: at least 10 events (and non-events) per extended-model parameter in every comparison.",
    blocking_ids)
  # CPM-18 non-convergence (blocking).
  nc <- !tab$converged
  rows$r18 <- .cpm_row("CPM-18", "high", any(nc),
    if (any(nc)) sprintf("A logistic fit did not converge in: %s. AUC and LRT from a non-converged fit are not interpretable.", paste(tab$comparison_id[nc], collapse = "; "))
    else "Not triggered: every logistic fit converged.",
    blocking_ids)
  # CPM-19 fitted probabilities numerically 0 or 1.
  sp <- tab$separation
  rows$r19 <- .cpm_row("CPM-19", "medium", any(sp),
    if (any(sp)) sprintf("Fitted probabilities numerically 0 or 1 occurred in: %s (possible separation); coefficients and the LRT may be unstable.", paste(tab$comparison_id[sp], collapse = "; "))
    else "Not triggered: no fit produced numerically 0/1 fitted probabilities.",
    blocking_ids)
  # CPM-20 disclosure: DeLong P for nested models is descriptive.
  rows$r20 <- .cpm_row("CPM-20", "low", TRUE,
    "Disclosure: the paired DeLong P for nested models fitted on the same data is reported as descriptive only (Demler 2012, PMID 22415937); the likelihood-ratio test is the test of the added term(s). All AUC values are apparent.",
    blocking_ids)
  out <- do.call(rbind, rows); rownames(out) <- NULL; out
}

render_nested_qc_md <- function(checks, force = FALSE) {
  lines <- c("# QC guardrail report (nested-model route: CPM-14 .. CPM-20)", "",
             "Source: references/qc-rules.md (nested-model route); Demler 2012 PMID 22415937; Pencina 2008 PMID 17569110.", "")
  blk <- checks[checks$triggered & checks$blocking, , drop = FALSE]
  if (nrow(blk)) {
    lines <- c(lines, "## BLOCKING", "",
               if (isTRUE(force)) "The following rule(s) triggered but the draft was produced because --force was given (recorded in provenance/)."
               else "The following rule(s) triggered. The draft Methods/Results were WITHHELD. Address the finding(s) or re-run with --force.", "")
    for (i in seq_len(nrow(blk))) lines <- c(lines, sprintf("- **%s**: %s", blk$id[i], blk$message[i]))
    lines <- c(lines, "")
  }
  for (sev in c("high", "medium", "low")) {
    sub <- checks[checks$severity == sev, , drop = FALSE]
    if (!nrow(sub)) next
    lines <- c(lines, sprintf("## %s severity", tools::toTitleCase(sev)), "")
    for (i in seq_len(nrow(sub))) {
      mark <- if (sub$triggered[i]) "TRIGGERED" else "pass"
      b <- if (sub$triggered[i] && sub$blocking[i]) " (blocking)" else ""
      lines <- c(lines, sprintf("- [%s]%s **%s**: %s", mark, b, sub$id[i], sub$message[i]))
    }
    lines <- c(lines, "")
  }
  lines
}

# ------------------------------------------------------------------- main ----

.cn_yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
.cn_yaml_list <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .cn_yaml_sq, character(1)), collapse = ", "))

#' Entry point called by run_cpm.R when --compare-nested is given.
cpm_nested_main <- function(opt) {
  if (!requireNamespace("pROC", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: package 'pROC' is required by cpm-pipeline --compare-nested. Install with install.packages('pROC'). No output was written.", call. = FALSE)
  }
  outcome <- opt[["outcome"]]
  if (is.null(opt[["data"]]) || is.null(outcome) || is.null(opt[["added-covars"]])) {
    stop("MS_INVALID_PARAMETER: --compare-nested requires --data, --outcome and --added-covars (plus --base-covars or --base-sets).", call. = FALSE)
  }
  base_sets <- cpm_nested_parse_base_sets(opt[["base-covars"]], opt[["base-sets"]])
  added <- .cn_csv(opt[["added-covars"]])
  if (!length(added) || anyDuplicated(added)) stop("MS_INVALID_PARAMETER: --added-covars must list at least one distinct column.", call. = FALSE)
  subset_var <- opt[["subset-var"]]; subset_levels <- .cn_csv(opt[["subset-levels"]])
  if (!is.null(subset_var) && !length(subset_levels)) stop("MS_INVALID_PARAMETER: --subset-var needs --subset-levels.", call. = FALSE)
  if (is.null(subset_var) && length(subset_levels)) stop("MS_INVALID_PARAMETER: --subset-levels needs --subset-var.", call. = FALSE)
  factor_vars <- .cn_csv(opt[["factor-vars"]])
  alpha <- if (is.null(opt[["alpha"]])) 0.05 else as.numeric(opt[["alpha"]])
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("MS_INVALID_PARAMETER: --alpha must be in (0, 1).", call. = FALSE)
  seed <- as.integer(if (is.null(opt[["seed"]])) 20250813 else as.numeric(opt[["seed"]]))
  set.seed(seed)
  force <- !is.null(opt[["force"]])
  labels <- NULL
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) stop("MS_INVALID_PARAMETER: pass either --labels or --labels-file, not both.", call. = FALSE)
  if (!is.null(opt[["labels"]])) {
    parts <- trimws(strsplit(opt[["labels"]], ";", fixed = TRUE)[[1]]); parts <- parts[nzchar(parts)]
    labels <- character(0)
    for (p in parts) {
      j <- regexpr("=", p, fixed = TRUE)
      if (j < 0) stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' as key=value.", p), call. = FALSE)
      labels[trimws(substr(p, 1, j - 1))] <- trimws(substr(p, j + 1, nchar(p)))
    }
  } else if (!is.null(opt[["labels-file"]])) {
    if (!file.exists(opt[["labels-file"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["labels-file"]]), call. = FALSE)
    lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
    if (!all(c("variable", "label") %in% names(lf))) stop("MS_INVALID_PARAMETER: --labels-file must have columns 'variable,label'.", call. = FALSE)
    labels <- stats::setNames(as.character(lf$label), lf$variable)
  }
  outcome_label <- opt[["outcome-label"]] %||% if (!is.null(labels) && outcome %in% names(labels)) unname(labels[[outcome]]) else "the outcome"

  dat <- cpm_read_data(opt[["data"]])
  if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)
  miss <- factor_vars[!factor_vars %in% names(dat)]
  if (length(miss)) stop(sprintf("MS_MISSING_COLUMNS: --factor-vars column(s) not found in data: %s", paste(miss, collapse = ", ")), call. = FALSE)
  for (fv in factor_vars) dat[[fv]] <- factor(dat[[fv]])

  outdir <- opt[["outdir"]] %||% "cpm_output"
  prefix <- opt[["prefix"]] %||% "cpm_nested"
  need_cols <- unique(c(outcome, unlist(base_sets), added, subset_var))
  miss <- need_cols[!need_cols %in% names(dat)]
  if (length(miss)) stop(sprintf("MS_MISSING_COLUMNS: column(s) not found in data: %s", paste(miss, collapse = ", ")), call. = FALSE)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
  ms_run_start(outdir, prefix, module = "cpm-pipeline")

  cat("[1/4] nested comparisons (same complete-case rows per comparison)\n")
  res <- cpm_nested_run(dat, outcome, base_sets, added, subset_var, subset_levels, alpha = alpha)
  tab <- res$table
  cat("[2/4] tables and ROC figure\n")

  # machine-readable table (columns of the request's discrimination.csv first)
  csv_cols <- c("outcome", "comparison", "subset", "n", "events", "base_model", "added",
                "auc0", "auc0_lo", "auc0_hi", "auc1", "auc1_lo", "auc1_hi", "dauc", "dauc_lo", "dauc_hi",
                "p_delong", "lrt_chisq", "lrt_df", "lrt_p", "wording")
  utils::write.csv(tab[, csv_cols], file.path(outdir, "tables", paste0(prefix, "_discrimination.csv")), row.names = FALSE)
  utils::write.csv(res$roc[, c("comparison_id", "model", "specificity", "sensitivity")],
                   file.path(outdir, "tables", paste0(prefix, "_roc_coords.csv")), row.names = FALSE)

  lvl <- sprintf("%.0f%%", 100 * (1 - alpha))
  disp <- data.frame(
    Comparison = sprintf("%s: %s + %s", tab$base_name,
                         vapply(strsplit(tab$base_model, "+", fixed = TRUE), .cn_join, character(1), labels = labels),
                         vapply(strsplit(tab$added, "+", fixed = TRUE), .cn_join, character(1), labels = labels)),
    Subset = tab$subset, N = format(tab$n, big.mark = ","), Events = format(tab$events, big.mark = ","),
    AUC_base = sprintf("%.3f (%.3f to %.3f)", tab$auc0, tab$auc0_lo, tab$auc0_hi),
    AUC_extended = sprintf("%.3f (%.3f to %.3f)", tab$auc1, tab$auc1_lo, tab$auc1_hi),
    Delta_AUC = sprintf("%+.4f (%+.4f to %+.4f)", tab$dauc, tab$dauc_lo, tab$dauc_hi),
    DeLong_P = vapply(tab$p_delong, .cn_p, character(1)),
    LRT_chi2 = sprintf("%.1f", tab$lrt_chisq), LRT_df = as.integer(tab$lrt_df),
    LRT_P = vapply(tab$lrt_p, .cn_p, character(1)), stringsAsFactors = FALSE)
  names(disp) <- c("Comparison", "Subset", "N", "Events", sprintf("AUC base (%s CI)", lvl), sprintf("AUC extended (%s CI)", lvl),
                   sprintf("Delta AUC (%s CI)", lvl), "Paired DeLong P", "LRT chi-square", "LRT df", "LRT P")
  render_md_table(disp, title = "Table 1. Incremental discrimination between nested logistic models",
                  footnote = paste("AUC = area under the ROC curve; CIs from the DeLong covariance (difference: variance of both AUCs minus twice their covariance).",
                                   "Both models were fitted on identical complete-case rows. All values are apparent (no optimism correction).",
                                   "The likelihood-ratio test (LRT) is the test of the added term(s); the paired DeLong P is descriptive for nested models fitted on the same data."),
                  path = file.path(outdir, "tables", paste0(prefix, "_discrimination.md")))

  # effect table (4 rows per comparison)
  et <- new_effect_table()
  hash <- substr(paste(format(tab$n), format(tab$events), tab$base_model, tab$added, collapse = "|"), 1, 200)
  for (i in seq_len(nrow(tab))) {
    r <- tab[i, ]
    sv <- if (identical(r$subset, "full")) NA_character_ else strsplit(r$subset, "=", fixed = TRUE)[[1]][1]
    sl <- if (identical(r$subset, "full")) NA_character_ else sub("^[^=]*=", "", r$subset)
    tm <- sprintf("+ %s", .cn_join(strsplit(r$added, "+", fixed = TRUE)[[1]], labels))
    et <- add_effect_rows(et, term = tm, level = "AUC, base model", analysis_id = r$comparison_id, effect_type = "c_index",
                          estimate = r$auc0, ci_low = r$auc0_lo, ci_high = r$auc0_hi, ci_level = 1 - alpha,
                          n_unweighted = r$n, n_events = r$events, stratum_var = sv, stratum = sl,
                          test_name = "DeLong CI", notes = sprintf("apparent; base set %s: %s", r$base_name, r$base_model), validate = FALSE)
    et <- add_effect_rows(et, term = tm, level = "AUC, extended model", analysis_id = r$comparison_id, effect_type = "c_index",
                          estimate = r$auc1, ci_low = r$auc1_lo, ci_high = r$auc1_hi, ci_level = 1 - alpha,
                          n_unweighted = r$n, n_events = r$events, stratum_var = sv, stratum = sl,
                          test_name = "DeLong CI", notes = "apparent", validate = FALSE)
    et <- add_effect_rows(et, term = tm, level = "Delta AUC (extended minus base)", analysis_id = r$comparison_id, effect_type = "other",
                          estimate = r$dauc, ci_low = r$dauc_lo, ci_high = r$dauc_hi, ci_level = 1 - alpha, p_value = r$p_delong,
                          n_unweighted = r$n, n_events = r$events, stratum_var = sv, stratum = sl,
                          test_name = "paired DeLong (descriptive for nested models)", notes = sprintf("apparent; wording class: %s", r$wording), validate = FALSE)
    et <- add_effect_rows(et, term = tm, level = "Nested likelihood-ratio test (chi-square)", analysis_id = r$comparison_id, effect_type = "other",
                          estimate = r$lrt_chisq, ci_level = 1 - alpha, p_value = r$lrt_p,
                          n_unweighted = r$n, n_events = r$events, stratum_var = sv, stratum = sl,
                          test_name = "likelihood-ratio test", notes = sprintf("df = %d", as.integer(r$lrt_df)), validate = FALSE)
  }
  vr <- validate_effect_table(et)
  if (length(vr$errors)) stop(sprintf("MS_MODEL_FAILED: the nested effect table failed schema validation: %s", paste(vr$errors, collapse = "; ")), call. = FALSE)
  utils::write.csv(et, file.path(outdir, "tables", paste0(prefix, "_effect_table.csv")), row.names = FALSE)

  g <- cpm_nested_roc_figure(tab, res$roc)
  npan <- nrow(tab); ncol_p <- min(3L, npan); nrow_p <- ceiling(npan / ncol_p)
  w <- 3.0 * ncol_p + 0.5; h <- 3.1 * nrow_p + 0.6
  ggplot2::ggsave(file.path(outdir, "figures", paste0(prefix, "_roc.png")), g, width = w, height = h, dpi = 300, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(file.path(outdir, "figures", paste0(prefix, "_roc.pdf")), g, width = w, height = h, limitsize = FALSE)

  cat("[3/4] draft and QC\n")
  methods_txt <- cpm_nested_methods(tab, outcome_label, base_sets, added, subset_var, subset_levels, labels, alpha, seed)
  rs <- cpm_nested_results(tab, labels, alpha)
  legend_txt <- cpm_nested_legend(tab, alpha)
  checks <- cpm_nested_qc(list(tab = tab, paragraphs = rs$paragraphs, other_text = c(methods_txt, rs$intro, legend_txt)))
  blocked <- isTRUE(any(checks$triggered & checks$blocking)) && !force
  cat(sprintf("      %d/%d rule(s) triggered ; %d blocking%s\n", sum(checks$triggered), nrow(checks),
              sum(checks$triggered & checks$blocking), if (blocked) " -- draft withheld" else ""))
  writeLines(enc2utf8(render_nested_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
  utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")], file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

  draft <- c(sprintf("# Nested-model incremental discrimination draft -- %s", prefix), "",
             "Numbers below are generated from the fitted models. Edit the wording freely, but re-run rather than retype if any estimate changes.", "")
  if (blocked) {
    draft <- c(draft, "## DRAFT WITHHELD", "", "A blocking QC rule triggered (see qc/*_qc.md) and --force was not given.")
  } else {
    draft <- c(draft, "## Methods", "", unlist(lapply(methods_txt, function(x) c(x, ""))),
               "## Results", "", rs$intro, "", unlist(lapply(rs$paragraphs, function(x) c(x, ""))),
               "## Figure legend", "", legend_txt, "")
  }
  writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

  cat("[4/4] provenance\n")
  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
  bs_str <- paste(sprintf("%s=%s", names(base_sets), vapply(base_sets, paste, character(1), collapse = ",")), collapse = ";")
  labels_kv <- if (!is.null(labels) && length(labels)) paste(sprintf("%s=%s", names(labels), labels), collapse = ";") else NULL
  spec_used <- c(
    "# Replayable spec for cpm-pipeline --compare-nested (read back by run_cpm.R --spec).",
    sprintf("data: %s", .cn_yaml_sq(normalizePath(opt[["data"]], mustWork = FALSE))),
    sprintf("outcome: {var: %s%s}", .cn_yaml_sq(outcome), if (outcome_label != "the outcome") sprintf(", label: %s", .cn_yaml_sq(outcome_label)) else ""),
    if (!is.null(labels_kv)) sprintf("labels: %s", .cn_yaml_sq(labels_kv)),
    "cpm_nested:",
    sprintf("  base_sets: %s", .cn_yaml_sq(bs_str)),
    sprintf("  added: %s", .cn_yaml_list(added)),
    sprintf("  subset_var: %s", if (is.null(subset_var)) "null" else .cn_yaml_sq(subset_var)),
    sprintf("  subset_levels: %s", .cn_yaml_list(subset_levels)),
    sprintf("  factor_vars: %s", .cn_yaml_list(factor_vars)),
    sprintf("output: {outdir: %s, prefix: %s, seed: %d, alpha: %.3f}", .cn_yaml_sq(outdir), .cn_yaml_sq(prefix), seed, alpha),
    "",
    sprintf("# force_override_used: %s  (audit trail only; not replayed)", force))
  writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_spec_used.yaml")))
  writeLines(c("# Nested-model route provenance", "", sprintf("comparisons: %d", nrow(tab)),
               sprintf("engine: stats::glm (binomial) + pROC %s DeLong", as.character(utils::packageVersion("pROC"))),
               "same_rows_asserted: true", sprintf("comparison_hash_seed: %s", hash)),
             file.path(outdir, "provenance", paste0(prefix, "_model_details.md")))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    rj <- list(route = "compare-nested", outcome = outcome, n_comparisons = nrow(tab),
               comparisons = lapply(seq_len(nrow(tab)), function(i) as.list(tab[i, c("comparison_id", "n", "events", "auc0", "auc1", "dauc", "dauc_lo", "dauc_hi", "p_delong", "lrt_chisq", "lrt_df", "lrt_p", "wording")])),
               qc_triggered = sum(checks$triggered), qc_blocking_triggered = sum(checks$triggered & checks$blocking),
               draft_blocked = blocked, force_override = force)
    writeLines(jsonlite::toJSON(rj, auto_unbox = TRUE, digits = 8, pretty = TRUE, null = "null", na = "null"),
               file.path(outdir, paste0(prefix, "_results.json")))
  }
  cat(sprintf("\nDone. Wrote files to %s\n", normalizePath(outdir)))
  cat(sprintf("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.\n", prefix, prefix))
  invisible(list(table = tab, checks = checks, effect_table = et))
}
