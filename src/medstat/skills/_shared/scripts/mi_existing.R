# Opt-in analysis of already completed imputations. No imputation is performed.
# This file is sourced only with --imputation-var; legacy pipelines are untouched.

.mi_fail <- function(msg) stop(paste0("MS_MI_INVALID: ", msg), call. = FALSE)
.mi_csv <- function(x) if (is.null(x) || !nzchar(x)) character() else trimws(strsplit(x, ",", fixed = TRUE)[[1]])
.mi_equal_n <- function(n) if (length(unique(n)) == 1L) as.integer(n[1]) else NA_integer_
.mi_bool <- function(x) !is.null(x) && tolower(x) %in% c("true", "t", "1", "yes")
.mi_label <- function(labels, key) if (key %in% names(labels)) unname(labels[key]) else key

# Pool coefficient vectors/covariances, not ratios, P values, or formatted CIs.
# Reuse the suite's finite complete-data df wrapper (Barnard-Rubin in mitools).
ms_mi_pool <- function(estimates, variances, df_complete, alpha = 0.05) {
  m <- length(estimates)
  if (m < 2L || length(variances) != m) .mi_fail("at least two estimates and matching variances are required")
  nm <- names(estimates[[1]])
  if (is.null(nm) || anyDuplicated(nm)) .mi_fail("named, unique coefficient vectors are required")
  for (i in seq_len(m)) {
    if (!identical(names(estimates[[i]]), nm) || any(!is.finite(estimates[[i]])))
      .mi_fail("nonfinite or mismatched coefficients across imputations; no partial pooling")
    v <- variances[[i]]
    if (!is.matrix(v) || !identical(dim(v), c(length(nm), length(nm))) || any(!is.finite(v)) ||
        !isTRUE(all.equal(v, t(v), check.attributes = FALSE, tolerance = 1e-8)) ||
        min(eigen(v, symmetric = TRUE, only.values = TRUE)$values) < -1e-8)
      .mi_fail("invalid covariance matrix; no partial pooling")
    if ((!is.null(rownames(v)) && !identical(rownames(v), nm)) ||
        (!is.null(colnames(v)) && !identical(colnames(v), nm))) .mi_fail("covariance coefficient order differs from estimates")
  }
  if (!length(df_complete) || any(!is.finite(df_complete)) || any(df_complete <= 0))
    .mi_fail("positive finite complete-data degrees of freedom are required")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) .mi_fail("alpha must be in (0,1)")
  dfc <- min(df_complete)
  mc <- ms_mi_combine(estimates, variances = variances, df.complete = dfc)
  within <- Reduce(`+`, variances) / m
  between <- stats::cov(do.call(rbind, estimates))
  total <- within + (1 + 1 / m) * between
  se <- sqrt(pmax(0, diag(total)))
  df <- as.numeric(mc$df)
  # A deterministic reference contrast (all Q=U=0) has no sampling test.
  fixed <- se == 0
  df[fixed] <- dfc * (dfc + 1) / (dfc + 3)
  if (any(!is.finite(df)) || any(df <= 0)) .mi_fail("pooling returned invalid Barnard-Rubin degrees of freedom")
  est <- as.numeric(mc$coefficients)
  crit <- stats::qt(1 - alpha / 2, df)
  p <- 2 * stats::pt(-abs(est / se), df)
  p[fixed] <- NA_real_
  table <- data.frame(term = nm, estimate = est, se = se, ci_low = est - crit * se,
                      ci_high = est + crit * se, p_value = p, design_df = df,
                      within_variance = diag(within), between_variance = diag(between),
                      total_variance = diag(total), df_complete = dfc, m = m)
  list(table = table, coefficients = stats::setNames(est, nm), variance = total,
       within = within, between = between, df = stats::setNames(df, nm), m = m)
}

.mi_flow <- function(aid, inputs, analysed, events = NULL) {
  if (length(unique(inputs)) == 1L && length(unique(analysed)) == 1L) {
    ms_flow_input(inputs[1], analysis_id = aid)
    ms_flow_exclude(inputs[1] - analysed[1], "Incomplete model/domain variables or zero sampling weight per imputation", analysis_id = aid)
    ms_flow_analysed(analysed[1], analysis_id = aid,
                     n_events = if (is.null(events)) NA_integer_ else .mi_equal_n(events))
  } else for (i in seq_along(inputs)) {
    id <- paste0(aid, "/imputation", i)
    ms_flow_input(inputs[i], analysis_id = id)
    ms_flow_exclude(inputs[i] - analysed[i], "Incomplete model/domain variables or zero sampling weight", analysis_id = id)
    ms_flow_analysed(analysed[i], analysis_id = id,
                     n_events = if (is.null(events)) NA_integer_ else events[i])
  }
}

.mi_effect <- function(et, pooled, aid, n, weighted, type, ratio = FALSE,
                       events = NA_integer_, term = NULL, alpha = .05, notes = "") {
  z <- pooled$table
  for (i in seq_len(nrow(z))) et <- add_effect_rows(et,
    term = if (is.null(term)) z$term[i] else term, analysis_id = aid,
    effect_type = type, estimate = if (ratio) exp(z$estimate[i]) else z$estimate[i],
    ci_low = if (ratio) exp(z$ci_low[i]) else z$ci_low[i],
    ci_high = if (ratio) exp(z$ci_high[i]) else z$ci_high[i], ci_level = 1 - alpha,
    p_value = z$p_value[i], n_unweighted = n, n_events = events,
    design_df = z$design_df[i], weighted = weighted,
    test_name = "Rubin pooling; Barnard-Rubin t", contrast = "per_unit",
    notes = paste0("pooled over m=", pooled$m, " imputations (Rubin); ", notes))
  et
}

.mi_allowed <- function(opt, module) {
  common <- c("data", "imputation-var", "outdir", "prefix", "alpha", "weights", "svy-strata",
              "svy-psu", "seed", "labels", "labels-file", "lang", "force", "spec", "var-meta")
  extra <- switch(module,
    "assoc-workflow" = c("exposure", "outcome", "model", "time", "model1", "model2", "model3", "nest"),
    "rcs-analysis" = c("exposure", "outcome", "model", "time", "covars", "knots", "knot-values", "ref", "trunc",
                       "exposure-label", "outcome-label", "covar-labels", "engine"),
    "baseline-table" = c("vars", "factor-vars", "strata", "overall", "no-smd"))
  bad <- setdiff(names(opt), c(common, extra))
  if (length(bad)) .mi_fail(paste0("this opt-in MI route does not support: --", paste(bad, collapse = ", --")))
  if (.mi_bool(opt[["force"]])) .mi_fail("MI validation cannot be overridden with --force")
  if (!is.null(opt[["engine"]]) && opt[["engine"]] != "rcs") .mi_fail("MI spline pooling currently requires --engine rcs")
  if (!is.null(opt[["lang"]]) && opt[["lang"]] != "en") .mi_fail("the MI methods draft currently supports --lang en")
  if ((!is.null(opt[["svy-strata"]]) || !is.null(opt[["svy-psu"]])) && is.null(opt[["weights"]]))
    .mi_fail("survey strata/PSU require --weights; an unweighted fallback is forbidden")
}

.mi_labels <- function(opt) {
  out <- character()
  if (!is.null(opt[["labels"]])) {
    parts <- strsplit(opt[["labels"]], ";", fixed = TRUE)[[1]]
    for (p in parts) {
      k <- regexpr("=", p, fixed = TRUE)[1]
      if (k < 2) .mi_fail("labels must be variable=label pairs")
      out[trimws(substr(p, 1, k - 1))] <- trimws(substr(p, k + 1, nchar(p)))
    }
  }
  if (!is.null(opt[["labels-file"]])) {
    if (length(out)) .mi_fail("use labels or labels-file, not both")
    x <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
    if (!all(c("variable", "label") %in% names(x)) || anyDuplicated(x$variable)) .mi_fail("labels-file requires unique variable,label rows")
    out <- stats::setNames(x$label, x$variable)
  }
  out
}

ms_run_existing_mi <- function(opt, module, shared) {
  .mi_allowed(opt, module)
  dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
    utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
  mi <- ms_mi_sets(dat, opt[["imputation-var"]], weights = opt[["weights"]],
                   svy_strata = opt[["svy-strata"]], svy_psu = opt[["svy-psu"]])
  sets <- mi$imputations
  # Identical factor coding across fits; missing levels still fail rank checks.
  for (v in names(sets[[1]])) if (any(vapply(sets, function(d) is.character(d[[v]]) || is.factor(d[[v]]), logical(1)))) {
    lv <- sort(unique(unlist(lapply(sets, function(d) as.character(d[[v]])))))
    for (i in seq_along(sets)) sets[[i]][[v]] <- factor(sets[[i]][[v]], levels = lv)
  }
  alpha <- as.numeric(opt[["alpha"]] %||% .05)
  if (!is.finite(alpha) || alpha <= 0 || alpha >= 1) .mi_fail("alpha must be in (0,1)")
  out <- opt[["outdir"]] %||% "mi_output"; prefix <- opt[["prefix"]] %||% "mi"
  # Refuse to mix old single-set artifacts with new pooled outputs.
  if (dir.exists(out) && length(list.files(out, recursive = TRUE, all.files = TRUE, no.. = TRUE)))
    .mi_fail("MI output directory must be empty, to prevent stale single-imputation artifacts")
  for (s in c("tables", "figures", "qc", "draft", "provenance")) dir.create(file.path(out, s), recursive = TRUE, showWarnings = FALSE)
  ms_run_start(out, prefix, module)
  labels <- .mi_labels(opt)
  if (!is.null(opt[["seed"]])) {
    seed <- suppressWarnings(as.numeric(opt[["seed"]]))
    if (!is.finite(seed) || seed < 0 || seed != floor(seed) || seed > .Machine$integer.max) .mi_fail("seed must be a nonnegative R integer")
    set.seed(as.integer(seed))
  }
  ctx <- list(opt = opt, sets = sets, mi = mi, alpha = alpha, out = out, prefix = prefix,
              weighted = !is.null(opt[["weights"]]), labels = labels)
  result <- switch(module, "assoc-workflow" = .mi_assoc(ctx), "rcs-analysis" = .mi_rcs(ctx),
                   "baseline-table" = .mi_baseline(ctx))
  utils::write.csv(result$counts, file.path(out, "qc", paste0(prefix, "_mi_counts.csv")), row.names = FALSE, na = "")
  jsonlite::write_json(list(module = module, pooling = "Rubin", df_method = "Barnard-Rubin",
    m = length(sets), n_unweighted = .mi_equal_n(result$n_by_imputation),
    n_by_imputation = result$n_by_imputation, n_input_by_imputation = mi$n_by_imputation,
    analysis_scope = result$scope,
    publication_status = "review_required",
    notes = "Counts are per completed dataset, never the stacked row count. Unequal analysis Ns are not averaged.",
    details = result$details), file.path(out, paste0(prefix, "_results.json")), auto_unbox = TRUE, pretty = TRUE, na = "null")
  writeLines(c("# Already-imputed data analysis", "",
    sprintf("Pooled over m=%d imputations (Rubin), retaining within- and between-imputation variance.", length(sets)),
    "Each completed dataset was analysed separately. Finite complete-data degrees of freedom were supplied to mitools::MIcombine via ms_mi_combine; coefficient/contrast intervals use Barnard-Rubin t degrees of freedom.",
    "The smallest complete-data df across imputations is used when designs differ. Sampling designs are built before complete-case/domain restriction. No row-level data are saved as artifacts.",
    result$scope, "No P values, ratios, formatted CIs, individual imputed values, or sample sizes were averaged.",
    "This is a bounded pooled-analysis route; unsupported optional analysis flags fail explicitly. Its outputs do not claim legacy secondary analyses or manuscript approval."),
    file.path(out, "draft", paste0(prefix, "_mi_methods.md")))
  writeLines(capture.output(sessionInfo()), file.path(out, "provenance", paste0(prefix, "_sessionInfo.txt")))
  invisible(result)
}

.mi_assoc <- function(c) {
  o <- c$opt; x <- o[["exposure"]]; y <- o[["outcome"]]; model <- o[["model"]]; tm <- o[["time"]]
  if (!model %in% c("linear", "logistic", "poisson", "cox")) .mi_fail("unsupported association model")
  models <- lapply(c("model1", "model2", "model3"), function(k) .mi_csv(o[[k]])); names(models) <- c("model1", "model2", "model3")
  needed <- unique(c(x, y, tm, unlist(models)))
  preps <- lapply(c$sets, function(d) prep_analysis(d, needed, o[["weights"]], o[["svy-strata"]], o[["svy-psu"]],
                                                 svy_nest = is.null(o[["nest"]]) || .mi_bool(o[["nest"]])))
  if (model == "logistic") for (p in preps) {
    response <- p$data_cc[[y]]
    valid <- if (is.factor(response)) nlevels(response) == 2L else
      (is.numeric(response) || is.logical(response)) && all(response %in% c(0, 1))
    if (!valid) .mi_fail("logistic outcome must be 0/1, logical, or a two-level factor; event counts follow the fitted response")
  }
  ns <- vapply(preps, function(p) as.numeric(p$n_cc), numeric(1))
  if (length(unique(ns)) != 1L) .mi_fail("association complete-case N differs across imputations; define a common analysis cohort before pooling (no averaged N)")
  et <- new_effect_table(); diagnostics <- list(); counts <- list()
  for (aid in names(models)) {
    fits <- lapply(preps, function(p) {
      assoc_rank_check(p, c(x, models[[aid]]), aid)
      assoc_fit(p, y, model, tm, c(x, models[[aid]]))
    })
    bs <- lapply(fits, stats::coef); vs <- lapply(fits, stats::vcov)
    dfs <- vapply(seq_along(fits), function(i) if (c$weighted) survey::degf(preps[[i]]$design) else
      ns[i] - length(bs[[i]]), numeric(1))
    pooled <- ms_mi_pool(bs, vs, dfs, c$alpha)
    # Model terms, not prefix heuristics, distinguish x from a covariate x2.
    mm <- stats::model.matrix(fits[[1]])
    terms <- attr(stats::terms(fits[[1]]), "term.labels")
    ix <- which(attr(mm, "assign") == match(x, terms))
    if (!length(ix)) .mi_fail("exposure coefficient not identifiable")
    small <- pooled; small$table <- pooled$table[ix, , drop = FALSE]
    events <- if (model %in% c("cox", "logistic")) vapply(fits, function(fit) {
      if (model == "cox") {
        ev <- fit$nevent # Surv supports both 0/1 and 1/2; do not reinterpret raw codes.
        if (length(ev) != 1L || !is.finite(ev) || ev < 0 || ev != floor(ev))
          .mi_fail("Cox fit did not supply a valid event count")
        as.numeric(ev)
      } else {
        response <- fit$y # glm's actual 0/1 coding also handles two-level factors.
        if (!is.numeric(response) || is.matrix(response) || !length(response) ||
            anyNA(response) || !all(response %in% c(0, 1)))
          .mi_fail("logistic fit did not retain a binary individual response")
        as.numeric(sum(response == 1))
      }
    }, numeric(1)) else rep(NA_real_, length(preps))
    before <- nrow(et)
    et <- .mi_effect(et, small, aid, .mi_equal_n(ns), c$weighted,
      switch(model, linear = "beta", logistic = "OR", poisson = "RR", cox = "HR"), model != "linear",
      .mi_equal_n(events), term = x, alpha = c$alpha, notes = "continuous/categorical exposure coefficients; no quantile or subgroup analysis")
    rr <- seq.int(before + 1L, nrow(et))
    if (is.factor(preps[[1]]$data_cc[[x]])) {
      et$level[rr] <- substring(small$table$term, nchar(x) + 1L)
      et$contrast[rr] <- "vs_reference"
    }
    z <- pooled$table; z$analysis_id <- aid; diagnostics[[aid]] <- z
    counts[[aid]] <- data.frame(analysis_id = aid, imputation = c$mi$levels,
      n_input = c$mi$n_by_imputation, n_unweighted = ns, n_events = events, df_complete = dfs)
    .mi_flow(aid, c$mi$n_by_imputation, ns, events)
  }
  utils::write.csv(et, file.path(c$out, "tables", paste0(c$prefix, "_model_progression.csv")), row.names = FALSE, na = "")
  utils::write.csv(do.call(rbind, diagnostics), file.path(c$out, "tables", paste0(c$prefix, "_mi_pooling.csv")), row.names = FALSE, na = "")
  list(counts = do.call(rbind, counts), n_by_imputation = ns, scope = "Model 1/2/3 coefficients use a common complete-case variable set within each imputation. Quantile grouping, trend, subgroup, sensitivity and E-value analyses are not part of this MI route.", details = NULL)
}

.mi_rcs <- function(c) {
  o <- c$opt; x <- o[["exposure"]]; y <- o[["outcome"]]; model <- o[["model"]]
  covars <- .mi_csv(o[["covars"]]); kval <- as.numeric(.mi_csv(o[["knot-values"]]))
  if (!length(kval)) kval <- rcs_knots(c$sets[[1]][[x]], nk = as.integer(o[["knots"]] %||% 4))
  # One basis is essential: never combine coefficients from different knots.
  objects <- lapply(c$sets, function(d) fit_rcs(d, x, y, model, time = o[["time"]], covars = covars,
    knot_values = kval, weights = o[["weights"]], svy_strata = o[["svy-strata"]], svy_psu = o[["svy-psu"]]))
  ref <- as.numeric(o[["ref"]] %||% stats::median(objects[[1]]$x))
  trunc <- as.numeric(.mi_csv(o[["trunc"]])); if (!length(trunc)) trunc <- c(.01, .99)
  if (length(trunc) != 2L || any(!is.finite(trunc)) || trunc[1] < 0 || trunc[2] > 1 || trunc[1] >= trunc[2] || !is.finite(ref)) .mi_fail("invalid reference/truncation")
  ranges <- lapply(objects, function(z) stats::quantile(z$x, trunc))
  lo <- max(vapply(ranges, `[`, numeric(1), 1)); hi <- min(vapply(ranges, `[`, numeric(1), 2))
  if (lo >= hi || ref < lo || ref > hi) .mi_fail("reference and curve grid must lie in shared imputation support")
  grid <- sort(unique(c(seq(lo, hi, length.out = 300), ref)))
  ns <- vapply(objects, function(z) as.numeric(z$n), numeric(1))
  if (length(unique(ns)) != 1L) .mi_fail("spline complete-case N differs across imputations; define a common analysis cohort before pooling (no averaged N)")
  dfs <- vapply(objects, function(z) if (c$weighted) as.numeric(z$design_df) else z$n - length(z$b), numeric(1))
  bs <- lapply(objects, function(z) z$b[z$sp_idx]); vs <- lapply(objects, function(z) z$V[z$sp_idx, z$sp_idx, drop = FALSE])
  pooled <- ms_mi_pool(bs, vs, dfs, c$alpha)
  L <- sweep(rcs_basis(grid, kval), 2, as.numeric(rcs_basis(ref, kval)), `-`)
  curve <- do.call(rbind, lapply(seq_along(grid), function(i) {
    l <- L[i, ]; qs <- lapply(bs, function(b) c(contrast = sum(l * b)))
    us <- lapply(vs, function(v) matrix(as.numeric(t(l) %*% v %*% l), 1, 1))
    p <- ms_mi_pool(qs, us, dfs, c$alpha)$table
    data.frame(x = grid[i], log_est = p$estimate, se = p$se, log_lower = p$ci_low, log_upper = p$ci_high,
      estimate = if (model == "linear") p$estimate else exp(p$estimate),
      lower = if (model == "linear") p$ci_low else exp(p$ci_low),
      upper = if (model == "linear") p$ci_high else exp(p$ci_high), design_df = p$design_df,
      within_variance = p$within_variance, between_variance = p$between_variance, n_unweighted = .mi_equal_n(ns))
  }))
  # No pooled overall/nonlinearity P is invented from per-set tests. A full
  # multivariate pooled test needs a separately declared pooling convention.
  et <- .mi_effect(new_effect_table(), pooled, "rcs_basis", .mi_equal_n(ns), c$weighted,
                   "beta", alpha = c$alpha, notes = "link-scale spline basis; not a raw exposure slope")
  et$contrast <- "spline_basis_coefficient"
  utils::write.csv(et, file.path(c$out, paste0(c$prefix, "_effect_table.csv")), row.names = FALSE, na = "")
  utils::write.csv(curve, file.path(c$out, paste0(c$prefix, "_curve_data.csv")), row.names = FALSE, na = "")
  utils::write.csv(pooled$table, file.path(c$out, "tables", paste0(c$prefix, "_mi_pooling.csv")), row.names = FALSE, na = "")
  p <- ggplot2::ggplot(curve, ggplot2::aes(x = x, y = estimate)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = .2) + ggplot2::geom_line() +
    ggplot2::labs(x = o[["exposure-label"]] %||% .mi_label(c$labels, x),
                  y = switch(model, linear = "Mean difference", logistic = "Odds ratio", poisson = "Rate ratio", cox = "Hazard ratio")) + ggplot2::theme_bw()
  for (ext in c("png", "pdf")) {
    path <- paste0(c$prefix, "_curve.", ext)
    ggplot2::ggsave(file.path(c$out, path), p, width = 6, height = 4.6)
    ms_figure_record(path, "rcs_curve_ci", min(ns), paste0(c$prefix,
      "_curve_data.csv: minimum model participant N over imputations; shared-grid pooled contrasts, no raw marks"))
  }
  .mi_flow("rcs_basis", c$mi$n_by_imputation, ns)
  list(n_by_imputation = ns, counts = data.frame(analysis_id = "rcs_basis", imputation = c$mi$levels, n_input = c$mi$n_by_imputation,
    n_unweighted = ns, df_complete = dfs),
    scope = "Spline coefficients and curve contrasts are pooled on the link scale using a fixed common knot basis, reference and grid. No pooled shape classification, overall/nonlinear P, threshold, absolute risk or knot-sensitivity claim is made.",
    details = list(knots = kval, knots_source = if (is.null(o[["knot-values"]])) "first completed dataset, fixed for all fits" else "explicit",
                   reference = ref, shared_support = c(lo, hi)))
}

.mi_baseline <- function(c) {
  o <- c$opt; vars <- .mi_csv(o[["vars"]]); factors <- .mi_csv(o[["factor-vars"]]); strata <- o[["strata"]]
  if (!length(vars) || length(setdiff(c(vars, strata, factors), names(c$sets[[1]])))) .mi_fail("vars/factor-vars/strata must name input columns")
  groups <- if (is.null(strata)) character() else sort(unique(unlist(lapply(c$sets, function(d) as.character(d[[strata]])))))
  domains <- c("overall", if (length(groups)) paste0("grp_", groups) else character()); rows <- list(); detail <- list(); counts <- list(); r <- 0L
  designs <- if (c$weighted) lapply(c$sets, function(d) build_design(d, o[["weights"]], o[["svy-strata"]], o[["svy-psu"]])) else NULL
  for (v in vars) {
    categorical <- v %in% factors || !is.numeric(c$sets[[1]][[v]])
    levels <- if (categorical) sort(unique(unlist(lapply(c$sets, function(d) as.character(d[[v]]))))) else NA_character_
    for (lv in levels) {
      r <- r + 1L
      row <- data.frame(variable = v, level = lv, row_type = if (categorical) "level" else "label",
        var_type = if (categorical) "categorical" else "continuous", summary_stat = if (categorical) "proportion (pooled CI)" else "mean (pooled CI)",
        n_groups = length(groups), test_name = NA_character_, test_r_call = NA_character_, p_value = NA_real_, p_adjusted = NA_real_,
        p_adj_method = NA_character_, smd = NA_real_, smd_type = NA_character_, missing_n = .mi_equal_n(vapply(c$sets, function(d) sum(is.na(d[[v]])), numeric(1))),
        missing_pct = NA_real_, missing_pct_weighted = NA_real_, weighted = c$weighted,
        notes = sprintf("pooled over m=%d imputations (Rubin); mean/proportion CI, not SD; between-group P and SMD not estimated", length(c$sets)))
      for (g in seq_along(domains)) {
        qs <- us <- list(); ns <- dfs <- numeric(length(c$sets))
        for (i in seq_along(c$sets)) {
          d <- c$sets[[i]]; ok <- !is.na(d[[v]])
          if (g > 1L) ok <- ok & !is.na(d[[strata]]) & as.character(d[[strata]]) == groups[g - 1L]
          z <- if (categorical) as.numeric(as.character(d[[v]]) == lv) else d[[v]]
          # Count the actual non-zero-weight domain without changing the design,
          # fitted mean/covariance, or its established complete-data df.
          count_ok <- if (c$weighted) ok & stats::weights(designs[[i]], "sampling") != 0 else ok
          ns[i] <- sum(count_ok)
          if (ns[i] < 2) .mi_fail("each Table 1 variable/domain requires at least two observations in every imputation")
          if (c$weighted) {
            des <- designs[[i]]; des$variables$.mi_value <- z; des$variables$.mi_keep <- ok
            dd <- subset(des, .mi_keep); fit <- survey::svymean(~.mi_value, dd)
            qs[[i]] <- c(value = unname(stats::coef(fit)[1])); us[[i]] <- matrix(stats::vcov(fit)[1, 1], 1, 1); dfs[i] <- survey::degf(dd)
          } else {
            qs[[i]] <- c(value = mean(z[ok])); us[[i]] <- matrix(stats::var(z[ok]) / ns[i], 1, 1); dfs[i] <- ns[i] - 1
          }
        }
        pooled <- ms_mi_pool(qs, us, dfs, c$alpha)$table
        row[[domains[g]]] <- sprintf("%.6g (%.6g, %.6g)", pooled$estimate, pooled$ci_low, pooled$ci_high)
        pooled$variable <- v; pooled$level <- lv; pooled$domain <- domains[g]; pooled$n_unweighted <- .mi_equal_n(ns)
        detail[[length(detail) + 1L]] <- pooled
        aid <- paste("table1", v, domains[g], sep = "/")
        # One flow per variable/domain, not per repeated categorical level.
        if (identical(lv, levels[1])) {
          .mi_flow(aid, c$mi$n_by_imputation, ns)
          counts[[length(counts) + 1L]] <- data.frame(analysis_id = aid, imputation = c$mi$levels,
            n_input = c$mi$n_by_imputation, n_unweighted = ns, df_complete = dfs)
        }
      }
      rows[[r]] <- row
    }
  }
  utils::write.csv(do.call(rbind, rows), file.path(c$out, paste0(c$prefix, "_table1_data.csv")), row.names = FALSE, na = "")
  utils::write.csv(do.call(rbind, detail), file.path(c$out, "tables", paste0(c$prefix, "_mi_pooling.csv")), row.names = FALSE, na = "")
  list(counts = do.call(rbind, counts), n_by_imputation = c$mi$n_by_imputation,
    scope = "Table 1 reports pooled means and category proportions with unbounded Rubin Wald CIs on their native scales (not SDs). Results JSON N is the per-set input population; variable/domain Ns are in mi_pooling and mi_counts. Between-group tests, SMDs, medians and paired summaries are withheld; no per-imputation P values are averaged.", details = NULL)
}
