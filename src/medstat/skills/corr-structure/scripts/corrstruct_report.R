#!/usr/bin/env Rscript
# corrstruct_report.R -- tables, figures and drafted prose for corr-structure.
#
# Every number in the drafted Methods and Results is read from the results
# object `res` that the estimation layer filled; nothing is typed by hand.
# Reader-facing text is English only. ASCII only on purpose.
#
# Shared helpers expected to be sourced before this file: render_md.R
# (render_md_table), report_engine.R (fmt_p, oxford, software_statement,
# missing_data_statement, survey_weighting_statement), effect_table.R.

# ------------------------------------------------------------- formatting ---

.cs_n <- function(x, digits = 2) {
  vapply(x, function(v) if (!is.finite(v)) "NA" else formatC(v, format = "f", digits = digits), character(1))
}
.cs_ci <- function(lo, hi, digits = 2) {
  ifelse(is.finite(lo) & is.finite(hi), sprintf("%s to %s", .cs_n(lo, digits), .cs_n(hi, digits)), "NA")
}
.cs_pp <- function(p) vapply(p, fmt_p, character(1), style = "full")
.cs_pct <- function(p, digits = 1) {
  vapply(p, function(v) if (!is.finite(v)) "NA" else sprintf("%.*f%%", digits, 100 * v), character(1))
}
.cs_lab <- function(res, items) vapply(items, cs_label, character(1), labels = res$labels)

# Labels made unique for an axis (two items may share a tidied label).
.cs_axis_labels <- function(res, items) make.unique(.cs_lab(res, items), sep = " #")

# ---------------------------------------------------------------- tables ---

# Which interval backs the effect table and the headline sentence.
.cs_alpha_ci <- function(res) {
  rel <- res$rel
  fe <- rel$feldt_raw; fs <- rel$feldt_std
  bt <- rel$boot
  use_boot <- identical(rel$alpha_ci, "bootstrap") && !is.null(bt) && is.finite(bt$alpha_raw["low"])
  list(raw = if (use_boot) bt$alpha_raw[c("low", "high")] else fe,
       std = if (use_boot) bt$alpha_std[c("low", "high")] else fs,
       method = if (use_boot) sprintf("percentile bootstrap (%d resamples)", bt$B) else "Feldt (F distribution)")
}

cs_table_reliability <- function(res) {
  rel <- res$rel; a <- rel$alpha; om <- rel$omega; sh <- rel$split; bt <- rel$boot
  ci <- .cs_alpha_ci(res)
  g <- function(x, nm) if (is.null(x)) NA_real_ else unname(x[nm])
  rows <- list(
    data.frame(coefficient = "Cronbach's alpha (raw)", estimate = a$raw, ci_low = ci$raw[[1]], ci_high = ci$raw[[2]],
               ci_method = ci$method, ci_low_feldt = rel$feldt_raw[[1]], ci_high_feldt = rel$feldt_raw[[2]],
               ci_low_bootstrap = g(bt$alpha_raw, "low"), ci_high_bootstrap = g(bt$alpha_raw, "high"),
               note = "Assumes equal item loadings (tau-equivalence); omega is preferred when that fails.", stringsAsFactors = FALSE),
    data.frame(coefficient = "Cronbach's alpha (standardised)", estimate = a$std, ci_low = ci$std[[1]], ci_high = ci$std[[2]],
               ci_method = ci$method, ci_low_feldt = rel$feldt_std[[1]], ci_high_feldt = rel$feldt_std[[2]],
               ci_low_bootstrap = g(bt$alpha_std, "low"), ci_high_bootstrap = g(bt$alpha_std, "high"),
               note = "Alpha of the standardised items.", stringsAsFactors = FALSE),
    data.frame(coefficient = "McDonald's omega (total)", estimate = om$total, ci_low = g(bt$omega_total, "low"),
               ci_high = g(bt$omega_total, "high"),
               ci_method = if (!is.null(bt) && is.finite(g(bt$omega_total, "low"))) sprintf("percentile bootstrap (%d resamples)", bt$B) else NA_character_,
               ci_low_feldt = NA_real_, ci_high_feldt = NA_real_, ci_low_bootstrap = g(bt$omega_total, "low"),
               ci_high_bootstrap = g(bt$omega_total, "high"),
               note = sprintf("psych::omega with %d group factor(s).", om$g), stringsAsFactors = FALSE))
  if (is.finite(om$hier)) {
    rows[[length(rows) + 1]] <- data.frame(
      coefficient = "McDonald's omega (hierarchical)", estimate = om$hier, ci_low = g(bt$omega_hier, "low"),
      ci_high = g(bt$omega_hier, "high"),
      ci_method = if (!is.null(bt) && is.finite(g(bt$omega_hier, "low"))) sprintf("percentile bootstrap (%d resamples)", bt$B) else NA_character_,
      ci_low_feldt = NA_real_, ci_high_feldt = NA_real_, ci_low_bootstrap = g(bt$omega_hier, "low"),
      ci_high_bootstrap = g(bt$omega_hier, "high"),
      note = "Share of total variance due to the general factor.", stringsAsFactors = FALSE)
  }
  rows[[length(rows) + 1]] <- data.frame(
    coefficient = "Average inter-item correlation", estimate = a$rbar, ci_low = NA_real_, ci_high = NA_real_, ci_method = NA_character_,
    ci_low_feldt = NA_real_, ci_high_feldt = NA_real_, ci_low_bootstrap = NA_real_, ci_high_bootstrap = NA_real_,
    note = "Mean of the off-diagonal Pearson correlations.", stringsAsFactors = FALSE)
  if (isTRUE(sh$ok)) {
    rows[[length(rows) + 1]] <- data.frame(
      coefficient = "Split-half reliability (mean of all splits)", estimate = sh$mean, ci_low = NA_real_, ci_high = NA_real_, ci_method = NA_character_,
      ci_low_feldt = NA_real_, ci_high_feldt = NA_real_, ci_low_bootstrap = NA_real_, ci_high_bootstrap = NA_real_,
      note = sprintf("Spearman-Brown corrected; %s%d split(s): worst %.2f, best %.2f.", if (sh$brute) "all " else "random ", sh$n_splits, sh$min, sh$max),
      stringsAsFactors = FALSE)
    rows[[length(rows) + 1]] <- data.frame(
      coefficient = "Guttman's lambda 6", estimate = sh$lambda6, ci_low = NA_real_, ci_high = NA_real_, ci_method = NA_character_,
      ci_low_feldt = NA_real_, ci_high_feldt = NA_real_, ci_low_bootstrap = NA_real_, ci_high_bootstrap = NA_real_,
      note = "Reliability from squared multiple correlations.", stringsAsFactors = FALSE)
  }
  csv <- do.call(rbind, rows)
  disp <- data.frame(Coefficient = csv$coefficient, Estimate = .cs_n(csv$estimate, 2),
                     check.names = FALSE, stringsAsFactors = FALSE)
  disp[[sprintf("%s%% CI", cs_ci_pct(res$alpha))]] <- ifelse(is.finite(csv$ci_low), .cs_ci(csv$ci_low, csv$ci_high, 2), "--")
  disp$Interval <- ifelse(is.na(csv$ci_method), "--", csv$ci_method)
  disp$Note <- csv$note
  list(csv = csv, disp = disp)
}

cs_table_items <- function(res) {
  a <- res$rel$alpha; items <- res$items
  X <- res$prep$X
  n_obs <- res$prep$n_item_obs
  if (isTRUE(res$survey)) {
    mu <- rep(NA_real_, length(items)); sdv <- sqrt(diag(res$mat$S))
    d <- res$dom$variables
    mu <- vapply(res$prep$ids, function(id) stats::weighted.mean(d[[id]], d[[res$spec$weights]]), numeric(1))
    nn <- rep(res$mat$n, length(items))
  } else {
    Xu <- if (identical(res$missing, "listwise")) X[res$prep$complete, , drop = FALSE] else X
    mu <- colMeans(Xu, na.rm = TRUE); sdv <- apply(Xu, 2, stats::sd, na.rm = TRUE)
    nn <- colSums(!is.na(Xu))
  }
  csv <- data.frame(item = items, label = .cs_lab(res, items), n = as.integer(nn), mean = as.numeric(mu), sd = as.numeric(sdv),
                    reversed = items %in% res$reverse_given, r_drop = a$r_drop, r_total = a$r_total,
                    alpha_if_deleted_raw = a$alpha_drop_raw, alpha_if_deleted_std = a$alpha_drop_std,
                    below_030 = a$r_drop < 0.30, stringsAsFactors = FALSE)
  disp <- data.frame(Item = ifelse(csv$reversed, paste0(csv$label, " (reversed)"), csv$label), N = formatC(csv$n, format = "d", big.mark = ","),
                     Mean = .cs_n(csv$mean, 2), SD = .cs_n(csv$sd, 2),
                     `Corrected item-total r` = paste0(.cs_n(csv$r_drop, 2), ifelse(csv$below_030, " *", "")),
                     `Alpha if item deleted (raw)` = .cs_n(csv$alpha_if_deleted_raw, 2), check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

cs_table_corr <- function(res) {
  R <- res$mat$R; ord <- res$order; items <- res$items
  pt <- res$pairs
  key <- function(a, b) paste(a, b, sep = "\r")
  sig <- stats::setNames(pt$sig_bonferroni, c(key(pt$item1, pt$item2)))
  is_sig <- function(a, b) isTRUE(sig[key(a, b)]) || isTRUE(sig[key(b, a)])
  M <- R[ord, ord, drop = FALSE]
  csv <- data.frame(item = items[ord], label = .cs_lab(res, items[ord]), M, check.names = FALSE, stringsAsFactors = FALSE)
  names(csv)[-(1:2)] <- items[ord]
  cells <- matrix("", length(ord), length(ord))
  for (i in seq_along(ord)) for (j in seq_along(ord)) {
    cells[i, j] <- if (i == j) "1" else paste0(.cs_n(M[i, j], 2), if (is_sig(items[ord][i], items[ord][j])) "*" else "")
  }
  labs <- .cs_axis_labels(res, items[ord])
  disp <- data.frame(Variable = labs, cells, check.names = FALSE, stringsAsFactors = FALSE)
  names(disp)[-1] <- labs
  list(csv = csv, disp = disp)
}

cs_table_pairs <- function(res) {
  pt <- res$pairs
  pt$label1 <- .cs_lab(res, pt$item1); pt$label2 <- .cs_lab(res, pt$item2)
  pt[, c("item1", "item2", "label1", "label2", "r", "n", "ci_low", "ci_high", "p_value", "p_bonferroni",
         "ci_low_bonferroni", "ci_high_bonferroni", "sig_bonferroni")]
}

cs_table_partial <- function(res) {
  P <- res$partial$matrix; ord <- res$order; items <- res$items
  M <- P[ord, ord, drop = FALSE]
  csv <- data.frame(item = items[ord], label = .cs_lab(res, items[ord]), M, check.names = FALSE, stringsAsFactors = FALSE)
  names(csv)[-(1:2)] <- items[ord]
  cells <- matrix("", length(ord), length(ord))
  for (i in seq_along(ord)) for (j in seq_along(ord)) cells[i, j] <- if (i == j) "--" else .cs_n(M[i, j], 2)
  labs <- .cs_axis_labels(res, items[ord])
  disp <- data.frame(Variable = labs, cells, check.names = FALSE, stringsAsFactors = FALSE)
  names(disp)[-1] <- labs
  list(csv = csv, disp = disp)
}

cs_table_eigen <- function(res) {
  pa <- res$pa; pc <- res$pca
  p <- length(res$items)
  csv <- data.frame(component = paste0("PC", seq_len(p)), eigenvalue = pc$eigen, proportion_variance = pc$prop,
                    cumulative_proportion = pc$cum, parallel_95th_percentile = if (isTRUE(pa$ok)) pa$crit else NA_real_,
                    parallel_mean = if (isTRUE(pa$ok)) pa$sim_mean else NA_real_,
                    retained = if (isTRUE(pa$ok)) seq_len(p) <= pa$k_raw else NA, stringsAsFactors = FALSE)
  disp <- data.frame(Component = csv$component, Eigenvalue = .cs_n(csv$eigenvalue, 2),
                     `% variance` = .cs_pct(csv$proportion_variance, 1), `Cumulative %` = .cs_pct(csv$cumulative_proportion, 1),
                     `Parallel analysis 95th percentile` = .cs_n(csv$parallel_95th_percentile, 2),
                     Retained = ifelse(is.na(csv$retained), "--", ifelse(csv$retained, "yes", "no")),
                     check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

cs_table_pca <- function(res) {
  pc <- res$pca; items <- res$items
  csv <- data.frame(item = items, label = .cs_lab(res, items), pc$loadings, check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(pc$loadings_rotated)) csv <- cbind(csv, as.data.frame(pc$loadings_rotated, check.names = FALSE))
  csv$communality <- pc$h2
  if (!is.null(res$domains)) csv$domain <- paste0("RC", res$domains$domain)
  disp <- data.frame(Variable = .cs_axis_labels(res, items), check.names = FALSE, stringsAsFactors = FALSE)
  for (cn in setdiff(names(csv), c("item", "label", "communality", "domain"))) disp[[cn]] <- .cs_n(csv[[cn]], 2)
  disp$Communality <- .cs_n(csv$communality, 2)
  if (!is.null(res$domains)) disp$Domain <- csv$domain
  list(csv = csv, disp = disp)
}

cs_table_factorability <- function(res) {
  fa <- res$fact; items <- res$items
  csv <- rbind(
    data.frame(measure = "Overall KMO", item = NA_character_, value = fa$kmo, df = NA_real_, p_value = NA_real_, stringsAsFactors = FALSE),
    data.frame(measure = "Bartlett chi-square", item = NA_character_, value = fa$bartlett_chisq, df = fa$bartlett_df, p_value = fa$bartlett_p,
               stringsAsFactors = FALSE),
    data.frame(measure = "Item MSA", item = items, value = as.numeric(fa$msa), df = NA_real_, p_value = NA_real_, stringsAsFactors = FALSE))
  disp <- data.frame(Measure = ifelse(is.na(csv$item), csv$measure, paste0("MSA: ", .cs_lab(res, ifelse(is.na(csv$item), items[1], csv$item)))),
                     Value = ifelse(csv$measure == "Bartlett chi-square", .cs_n(csv$value, 1), .cs_n(csv$value, 2)),
                     df = ifelse(is.finite(csv$df), as.character(as.integer(csv$df)), "--"),
                     P = ifelse(is.finite(csv$p_value), vapply(csv$p_value, function(v) format_p(v, style = "generic"), character(1)), "--"),
                     stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

cs_table_efa <- function(res) {
  f <- res$efa_fit
  items <- res$items
  csv <- data.frame(item = items, label = .cs_lab(res, items), f$loadings, check.names = FALSE, stringsAsFactors = FALSE)
  csv$communality <- as.numeric(f$h2); csv$uniqueness <- as.numeric(f$u2)
  disp <- data.frame(Variable = .cs_axis_labels(res, items), check.names = FALSE, stringsAsFactors = FALSE)
  for (cn in colnames(f$loadings)) disp[[cn]] <- .cs_n(csv[[cn]], 2)
  disp$Communality <- .cs_n(csv$communality, 2); disp$Uniqueness <- .cs_n(csv$uniqueness, 2)
  list(csv = csv, disp = disp)
}

cs_table_fit <- function(res) {
  cm <- res$common
  if (is.null(cm$table) || !nrow(cm$table)) return(NULL)
  t <- cm$table
  csv <- data.frame(model = t$model, factors = t$k, rmsea = t$rmsea, rmsea_low = t$rmsea_low, rmsea_high = t$rmsea_high,
                    tli = t$tli, cfi = t$cfi, srmr = t$srmr, bic = t$bic, chisq = t$chisq, df = t$df, p_value = t$p_value,
                    method = cm$fm, stringsAsFactors = FALSE)
  disp <- data.frame(Model = csv$model,
                     `RMSEA (90% CI)` = sprintf("%s (%s)", .cs_n(csv$rmsea, 3), .cs_ci(csv$rmsea_low, csv$rmsea_high, 3)),
                     TLI = .cs_n(csv$tli, 3), CFI = .cs_n(csv$cfi, 3), SRMR = .cs_n(csv$srmr, 3), BIC = .cs_n(csv$bic, 1),
                     `Chi-square (df)` = sprintf("%s (%s)", .cs_n(csv$chisq, 1), ifelse(is.finite(csv$df), as.character(as.integer(csv$df)), "NA")),
                     check.names = FALSE, stringsAsFactors = FALSE)
  list(csv = csv, disp = disp)
}

# ---------------------------------------------------------- effect table ---

cs_effect_table <- function(res) {
  et <- NULL
  n <- as.integer(round(res$mat$n))
  wtd <- isTRUE(res$survey)
  hash <- cs_hash(list(items = res$items, mode = res$mode, n = n))
  add <- function(term, analysis_id, estimate, level = NA_character_, ci_low = NA_real_, ci_high = NA_real_,
                  test_name, notes, contrast, stratum_var = NA_character_, stratum = NA_character_) {
    et <<- add_effect_rows(et, term = term, analysis_id = analysis_id, effect_type = "other", estimate = estimate, level = level,
                           ci_low = ci_low, ci_high = ci_high, ci_level = 1 - res$alpha, n_unweighted = n, weighted = wtd,
                           stratum_var = stratum_var, stratum = stratum, test_name = test_name, model_spec_hash = hash,
                           notes = notes, contrast = contrast, validate = FALSE)
  }
  if (!is.null(res$rel)) {
    tb <- cs_table_reliability(res)$csv
    # Only the coefficients that have an interval enter the effect table (alpha and omega);
    # split-half, lambda 6 and the mean inter-item correlation stay in the reliability table.
    nm <- c("Cronbach's alpha (raw)" = "alpha_raw", "Cronbach's alpha (standardised)" = "alpha_std",
            "McDonald's omega (total)" = "omega_total", "McDonald's omega (hierarchical)" = "omega_hierarchical")
    tn <- c(alpha_raw = if (wtd) "design-based covariance" else "psych::alpha", alpha_std = if (wtd) "design-based covariance" else "psych::alpha",
            omega_total = "psych::omega", omega_hierarchical = "psych::omega")
    for (i in which(tb$coefficient %in% names(nm))) {
      key <- nm[[tb$coefficient[i]]]
      add(term = key, analysis_id = "reliability", estimate = tb$estimate[i], ci_low = tb$ci_low[i], ci_high = tb$ci_high[i],
          test_name = tn[[key]], notes = paste0(tb$coefficient[i], if (!is.na(tb$ci_method[i])) paste0("; interval: ", tb$ci_method[i]) else "",
                                               if (wtd) "; design-based point estimate, interval not design-based" else ""),
          contrast = "reliability_coefficient")
    }
  }
  if (!is.null(res$pca)) {
    pc <- res$pca; pa <- res$pa
    for (j in seq_along(pc$eigen)) {
      add(term = "pc_eigenvalue", analysis_id = "structure", estimate = pc$eigen[j], level = paste0("PC", j),
          test_name = "eigen decomposition of the correlation matrix",
          notes = sprintf("%s of total variance (a descriptive quantity with no interval)%s", .cs_pct(pc$prop[j], 1),
                          if (isTRUE(pa$ok)) sprintf("; parallel-analysis reference value %.2f (95th percentile); %s", pa$crit[j], if (j <= pa$k_raw) "retained" else "not retained") else ""),
          contrast = "component_eigenvalue", stratum_var = "component", stratum = paste0("PC", j))
    }
  }
  if (!is.null(res$efa_fit) && isTRUE(res$efa_fit$ok)) {
    for (j in seq_along(res$efa_fit$ss)) {
      add(term = "factor_ss_loadings", analysis_id = "efa", estimate = res$efa_fit$ss[j], level = paste0("F", j),
          test_name = sprintf("psych::fa (%s, %s)", res$efa_fit$fm, res$efa_fit$rotation),
          notes = "variance explained by the factor (a descriptive quantity with no interval; the reference total is the number of variables)", contrast = "factor_eigenvalue", stratum_var = "factor", stratum = paste0("F", j))
    }
  }
  if (is.null(et)) .cs_stop("MS_SCHEMA_INVALID", "no coefficient was available for the effect table.")
  v <- validate_effect_table(et)
  if (!isTRUE(v$ok)) {
    .cs_stop("MS_SCHEMA_INVALID", paste("the effect table failed validation:", paste(v$errors, collapse = "; ")))
  }
  et
}

# --------------------------------------------------------------- figures ---

cs_fig_heatmap <- function(res, path) {
  R <- res$mat$R; ord <- res$order; items <- res$items[ord]; p <- length(items)
  labs <- .cs_axis_labels(res, items)
  pt <- res$pairs
  key <- function(a, b) paste(a, b, sep = "\r")
  sig <- stats::setNames(pt$sig_bonferroni, key(pt$item1, pt$item2))
  df <- expand.grid(i = seq_len(p), j = seq_len(p))
  df$r <- R[cbind(ord[df$i], ord[df$j])]
  df$x <- factor(labs[df$j], levels = labs); df$y <- factor(labs[df$i], levels = rev(labs))
  df$sig <- mapply(function(a, b) a != b && (isTRUE(sig[key(a, b)]) || isTRUE(sig[key(b, a)])), items[df$i], items[df$j])
  df$txt <- ifelse(df$i == df$j, "", if (p <= 25) paste0(sprintf("%.2f", df$r), ifelse(df$sig, "*", "")) else ifelse(df$sig, "*", ""))
  tsize <- max(1.8, min(3.4, 30 / p))
  cap <- paste(strwrap(sprintf(
    "%s correlations (%s; n = %s%s). Variables ordered by %s. * = the Bonferroni-adjusted %s%% confidence interval excludes zero%s.",
    if (identical(res$method, "spearman")) "Spearman" else "Pearson", if (identical(res$missing, "listwise")) "listwise deletion" else "pairwise deletion",
    format(round(res$mat$n), big.mark = ","), if (isTRUE(res$survey)) ", design-based point estimates" else "",
    if (identical(res$order_how, "hclust")) "hierarchical clustering (average linkage on 1 - |r|)" else "the supplied order",
    cs_ci_pct(res$alpha), if (isTRUE(res$survey)) "; intervals are approximate, not design-based" else ""), 90), collapse = "\n")
  g <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = r)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = txt), size = tsize, colour = "grey10") +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "r") +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = NULL, y = NULL, title = "Correlation matrix", caption = cap) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), panel.grid = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8), plot.caption.position = "plot",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  w <- max(6, 0.55 * p + 3); h <- max(5.5, 0.5 * p + 2.6)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = w, height = h, dpi = 200, bg = "white")
  invisible(g)
}

cs_edges <- function(res) {
  pr <- res$partial$pairs
  keep <- is.finite(pr$partial_r) & abs(pr$partial_r) >= res$network_min
  if (isTRUE(res$partial$p_values)) keep <- keep & is.finite(pr$p_holm) & pr$p_holm < res$alpha
  pr[keep, , drop = FALSE]
}

cs_fig_network <- function(res, path) {
  items <- res$items; p <- length(items); ord <- res$order
  pos <- match(seq_len(p), ord)               # position of item i around the circle
  theta <- pi / 2 - 2 * pi * (pos - 1) / p
  nodes <- data.frame(item = items, x = cos(theta), y = sin(theta), stringsAsFactors = FALSE)
  nodes$label <- vapply(.cs_axis_labels(res, items), function(s) paste(strwrap(s, 20), collapse = "\n"), character(1))
  nodes$lx <- 1.14 * nodes$x; nodes$ly <- 1.14 * nodes$y
  nodes$hjust <- ifelse(nodes$x < -0.15, 1, ifelse(nodes$x > 0.15, 0, 0.5))
  nodes$vjust <- ifelse(abs(nodes$x) <= 0.15, ifelse(nodes$y > 0, 0, 1), 0.5)
  have_dom <- !is.null(res$domains)
  nodes$domain <- if (have_dom) factor(paste("Domain", res$domains$domain[items])) else factor("Variable")
  ed <- cs_edges(res)
  m <- match(ed$item1, items); n2 <- match(ed$item2, items)
  e <- data.frame(x = nodes$x[m], y = nodes$y[m], xend = nodes$x[n2], yend = nodes$y[n2], r = ed$partial_r,
                  sign = factor(ifelse(ed$partial_r >= 0, "Positive", "Negative"), levels = c("Positive", "Negative")), absr = abs(ed$partial_r), stringsAsFactors = FALSE)
  rule <- if (isTRUE(res$partial$p_values)) sprintf("Edges: partial correlations with a Holm-adjusted P < %s and |r| >= %s", format(res$alpha, scientific = FALSE),
                                                    format(res$network_min, scientific = FALSE))
          else sprintf("Edges: partial correlations with |r| >= %s (no P values: survey design or too few degrees of freedom)", format(res$network_min, scientific = FALSE))
  cap <- paste(strwrap(sprintf("%s; %d of %d possible edges shown. Each edge is the correlation between two variables after adjusting for all the others. Edge width = |partial r|.",
                               rule, nrow(e), p * (p - 1) / 2), 95), collapse = "\n")
  g <- ggplot2::ggplot()
  if (nrow(e)) {
    g <- g + ggplot2::geom_segment(data = e, ggplot2::aes(x = x, y = y, xend = xend, yend = yend, colour = sign, linewidth = absr), alpha = 0.8, lineend = "round")
  }
  g <- g +
    ggplot2::geom_point(data = nodes, ggplot2::aes(x = x, y = y, fill = domain), shape = 21, size = 5, colour = "grey20") +
    ggplot2::geom_text(data = nodes, ggplot2::aes(x = lx, y = ly, label = label, hjust = hjust, vjust = vjust), size = 3, lineheight = 0.9) +
    ggplot2::scale_colour_manual(values = c(Positive = "#B2182B", Negative = "#2166AC"), name = "Sign", drop = FALSE) +
    ggplot2::scale_linewidth(range = c(0.3, 2.6), limits = c(0, max(0.5, max(c(0, e$absr)))), name = "|Partial r|") +
    ggplot2::scale_fill_manual(values = grDevices::hcl.colors(max(2, nlevels(nodes$domain)), "Set 2")[seq_len(nlevels(nodes$domain))],
                               name = if (have_dom) "Domain (largest rotated loading)" else NULL,
                               guide = if (have_dom) "legend" else "none") +
    ggplot2::coord_fixed(xlim = c(-1.9, 1.9), ylim = c(-1.4, 1.4), clip = "off") +
    ggplot2::labs(title = "Partial-correlation network", caption = cap) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8), plot.caption.position = "plot",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA), plot.margin = ggplot2::margin(8, 8, 8, 8))
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = 8.5, height = 7, dpi = 200, bg = "white")
  invisible(g)
}

cs_fig_scree <- function(res, path) {
  pc <- res$pca; pa <- res$pa; p <- length(res$items)
  df <- data.frame(component = seq_len(p), eigenvalue = pc$eigen, crit = if (isTRUE(pa$ok)) pa$crit else NA_real_,
                   retained = if (isTRUE(pa$ok)) seq_len(p) <= pa$k_raw else FALSE)
  ttl <- if (isTRUE(pa$ok)) sprintf("Scree plot with parallel analysis: %d component%s retained", pa$k_raw, if (pa$k_raw == 1) "" else "s")
         else "Scree plot (parallel analysis not available)"
  cap <- paste(strwrap(sprintf("Observed eigenvalues of the correlation matrix (n = %s). Dashed line: 95th percentile of the eigenvalues of %d simulated normal datasets of the same size; a component is retained while its observed eigenvalue exceeds it.",
                               format(round(res$mat$n_fit), big.mark = ","), if (isTRUE(pa$ok)) pa$iter else 0L), 90), collapse = "\n")
  g <- ggplot2::ggplot(df, ggplot2::aes(x = component)) +
    ggplot2::geom_line(ggplot2::aes(y = eigenvalue, linetype = "Observed"), colour = "grey25") +
    ggplot2::geom_point(ggplot2::aes(y = eigenvalue, fill = retained), shape = 21, size = 3, colour = "grey25") +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "white"), labels = c(`TRUE` = "Retained", `FALSE` = "Not retained"), name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq_len(p)) +
    ggplot2::labs(x = "Component", y = "Eigenvalue", title = ttl, caption = cap, linetype = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11), plot.title.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8), plot.caption.position = "plot",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA), legend.position = "bottom")
  if (isTRUE(pa$ok)) {
    g <- g + ggplot2::geom_line(ggplot2::aes(y = crit, linetype = "Parallel analysis (95th percentile)"), colour = "grey40") +
      ggplot2::scale_linetype_manual(values = c(Observed = "solid", `Parallel analysis (95th percentile)` = "dashed"))
  }
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path, g, width = max(5.5, 0.45 * p + 3.5), height = 4.6, dpi = 200, bg = "white")
  invisible(g)
}

# ---------------------------------------------------------- drafted prose ---

.cs_item_phrase <- function(res) {
  p <- length(res$items)
  if (p <= 12) sprintf("%d variables (%s)", p, oxford(.cs_lab(res, res$items))) else sprintf("%d variables", p)
}

cs_draft_methods <- function(res) {
  p <- character(0)
  np <- length(res$items)
  p <- c(p, sprintf("The analysis covered %s%s.", .cs_item_phrase(res),
                    if (identical(res$mode, "reliability")) " (scale reliability)" else if (identical(res$mode, "structure")) " (correlation structure)" else " (scale reliability and correlation structure)"))
  rt <- res$prep$reverse_table
  if (!is.null(rt)) {
    p <- c(p, sprintf("%s %s reverse-scored as (maximum + minimum) minus the observed value, with the maximum and minimum %s.",
                      oxford(.cs_lab(res, rt$item)), if (nrow(rt) == 1) "was" else "were",
                      if (all(rt$source == "declared with --scale-range")) sprintf("taken from the declared scale range (%s to %s)", format(rt$lo[1]), format(rt$hi[1]))
                      else "taken from the observed range of each item"))
  }
  if (isTRUE(res$survey)) {
    p <- c(p, sprintf("Complete cases on all variables were analysed (listwise deletion; %s of %s rows).", format(res$n_used, big.mark = ","), format(res$n_input, big.mark = ",")))
  } else if (identical(res$missing, "listwise")) {
    if (res$n_input - res$n_used > 0) {
      p <- c(p, missing_data_statement(.cs_lab(res, res$items), res$n_input - res$n_used, res$n_input))
    } else p <- c(p, sprintf("There were no missing values among the %s analysed participants.", format(res$n_input, big.mark = ",")))
  } else {
    p <- c(p, sprintf("Missing values were handled by pairwise deletion; the number of observations per pair ranged from %s to %s.",
                      format(as.integer(min(res$mat$N)), big.mark = ","), format(as.integer(max(res$mat$N)), big.mark = ",")))
  }
  if (!is.null(res$rel)) {
    rel <- res$rel; ci <- .cs_alpha_ci(res)
    om_int <- if (!is.null(rel$boot) && is.finite(rel$boot$omega_total["low"])) " and a percentile bootstrap interval for omega" else ""
    p <- c(p, sprintf("Internal consistency was assessed with Cronbach's alpha (raw and standardised) from %s, with a %s%% confidence interval by %s%s.",
                      if (isTRUE(res$survey)) "the design-based covariance matrix" else "the Pearson covariance matrix", cs_ci_pct(res$alpha), ci$method,
                      if (identical(rel$alpha_ci, "bootstrap")) om_int else om_int))
    p <- c(p, "Corrected item-total correlations and alpha with each item deleted are reported for every item; no item was removed.")
    p <- c(p, sprintf(paste0("Because alpha assumes that all items load equally on the construct (tau-equivalence), McDonald's omega (total%s) was also estimated with psych::omega using %d group factor%s ",
                             "(the number of components suggested by parallel analysis%s); omega is the preferred coefficient when the items are not tau-equivalent%s. ",
                             "Split-half reliability (Spearman-Brown corrected, %s) and Guttman's lambda 6 were also computed."),
                      if (rel$omega$g >= 2) " and hierarchical" else "", rel$omega$g, if (rel$omega$g == 1) "" else "s",
                      if (isTRUE(res$override_g)) ", set by the investigators" else "",
                      if (rel$omega$g == 1) "; with one dimension, omega hierarchical equals omega total and is not reported separately" else "",
                      if (isTRUE(rel$split$brute)) "all possible splits" else "10,000 random splits"))
    if (!is.null(rel$boot)) p <- c(p, sprintf("Bootstrap intervals used %d resamples of the participants (seed %d).", rel$boot$B, res$seed))
    if (identical(res$method, "spearman")) p <- c(p, "The reliability coefficients are built from Pearson covariances even though the correlation matrix was Spearman-based.")
  }
  if (!is.null(res$pca)) {
    p <- c(p, sprintf(paste0("%s correlations were computed between all pairs of variables%s; confidence intervals use the Fisher z transformation%s, and a pair was marked as significant when its ",
                             "Bonferroni-adjusted %s%% interval over the %d pairs excluded zero. The heatmap orders the variables by hierarchical clustering (average linkage on 1 - |r|)%s. ",
                             "Partial correlations were obtained from the inverse of the correlation matrix; network edges are shown when the Holm-adjusted P value was below %s and the absolute partial correlation was at least %s%s."),
                      if (identical(res$method, "spearman")) "Spearman rank" else "Pearson",
                      if (isTRUE(res$survey)) " with a design-based covariance matrix (survey::svyvar)" else "",
                      if (identical(res$method, "spearman")) " (variance (1 + r^2/2)/(n - 3))" else "",
                      cs_ci_pct(res$alpha), nrow(res$pairs), if (identical(res$order_how, "hclust")) "" else " (here, the supplied order was kept)",
                      format(res$alpha, scientific = FALSE), format(res$network_min, scientific = FALSE),
                      if (isTRUE(res$partial$p_values)) "" else "; no P values were available, so edges were selected on the absolute partial correlation only"))
    pa <- res$pa
    p <- c(p, sprintf(paste0("The number of components was decided by parallel analysis (Horn 1965): the observed eigenvalues of the correlation matrix were compared with the %s of the eigenvalues of %d simulated normal datasets of the same size (psych::fa.parallel), and components were retained while the observed eigenvalue exceeded that threshold%s. ",
                             "Principal components are reported unrotated and, for two or more components, after varimax rotation. Sampling adequacy was checked with the Kaiser-Meyer-Olkin measure and Bartlett's test of sphericity."),
                      if (isTRUE(pa$ok)) "95th percentile" else "reference values", pa$iter %||% 0L,
                      if (isTRUE(res$override_k)) sprintf("; the number of factors was fixed at %d by the investigators", res$k_used) else ""))
    if (isTRUE(res$efa)) {
      p <- c(p, sprintf("An exploratory factor analysis with %d factor%s was fitted to the correlation matrix by %s (psych::fa) with %s rotation.",
                        res$k_efa %||% res$k_used, if ((res$k_efa %||% res$k_used) == 1) "" else "s", if (identical(res$fa_method, "ml")) "maximum likelihood" else "minimum residual (minres)",
                        if ((res$k_efa %||% res$k_used) < 2) "no" else res$rotation))
    }
    if (!is.null(res$common) && !identical(res$common$verdict, "not_assessed")) {
      p <- c(p, sprintf(paste0("To ask whether the variables share one common axis or form several domains, a one-factor model was compared with a %d-factor model (%s fit; RMSEA, TLI and BIC). ",
                               "The conclusion was 'multiple domains' when parallel analysis retained at least two components and the BIC of the %d-factor model was lower by more than 10; ",
                               "'one common axis' when parallel analysis retained one component, the one-factor RMSEA was at most 0.08 and the BIC did not favour more factors by more than 10; and 'not decisive' otherwise%s."),
                        res$common$k_alt, if (identical(res$common$fm, "ml")) "maximum-likelihood" else "minimum-residual", res$common$k_alt,
                        if (identical(res$common$fm, "ml")) ". A likelihood-ratio test of the one-factor against the larger model is also reported" else ""))
    }
    if (isTRUE(res$survey)) {
      p <- c(p, sprintf("Factor and component analyses used the design-based correlation matrix with the Kish effective sample size (%s) as the sample size.", format(round(res$mat$n_eff), big.mark = ",")))
    }
  }
  if (isTRUE(res$survey)) {
    p <- c(p, survey_weighting_statement("the correlation matrix and the reliability coefficients"),
           "Confidence intervals and P values for these quantities are approximate: they use the Kish effective sample size and ignore stratification and clustering, so only the point estimates are design-based.")
  }
  pk <- unique(c("psych", if (isTRUE(res$survey)) "survey", if (any(c(res$efa, !is.null(res$common)) %in% TRUE) && !identical(res$rotation, "varimax")) "GPArotation", "ggplot2"))
  p <- c(p, software_statement(pk, res$alpha))
  c("## Statistical methods", "", paste(p[nzchar(p)], collapse = " "), "")
}

.cs_range <- function(x, d = 2) sprintf("%s to %s", .cs_n(min(x), d), .cs_n(max(x), d))

cs_common_axis_lines <- function(res) {
  cm <- res$common; pc <- res$pca; pa <- res$pa; R <- res$mat$R
  np <- length(res$items)
  ur <- R[upper.tri(R)]; m <- length(ur); n_pos <- sum(ur > 0)
  L1 <- pc$loadings[, 1]
  one <- cm$fits$one; kk <- cm$fits$k
  fit_txt <- function(f) sprintf("RMSEA %s (90%% CI %s), TLI %s", .cs_n(f$fit$rmsea, 3), .cs_ci(f$fit$rmsea_low, f$fit$rmsea_high, 3), .cs_n(f$fit$tli, 3))
  if (identical(cm$verdict, "not_assessed")) {
    return(c(sprintf("The common-axis comparison could not be made (%s).", paste(cm$notes, collapse = "; "))))
  }
  dm <- res$domains
  dir_txt <- if (identical(cm$verdict, "multiple_domains") && !is.null(dm)) {
    idx <- which(upper.tri(R), arr.ind = TRUE); same <- dm$domain[idx[, 1]] == dm$domain[idx[, 2]]
    wr <- R[idx][same]
    sprintf("Variables within the same domain correlated positively in %d of %d pairs (median r = %s); the %d domains hold %s variables.",
            sum(wr > 0), length(wr), .cs_n(stats::median(wr), 2), length(dm$sizes), oxford(dm$sizes))
  } else {
    sprintf("%s of the %d variable pairs correlated positively (median r = %s), and %s of the %d variables loaded positively on the first component (loadings %s).",
            n_pos, m, .cs_n(stats::median(ur), 2), sum(L1 > 0), np, .cs_range(L1))
  }
  str_txt <- switch(cm$verdict,
    single_axis = sprintf("The first component explained %s of the total variance; parallel analysis retained one component; the one-factor model fitted acceptably (%s) and a %d-factor model did not improve it (BIC %s lower for the one-factor model).",
                          .cs_pct(pc$pc1_prop, 1), fit_txt(one), cm$k_alt, .cs_n(-cm$bic_diff, 1)),
    multiple_domains = sprintf("Parallel analysis retained %d components; the first component explained %s of the variance and the first %d together %s. The %d-factor model fitted better than the one-factor model (BIC lower by %s; one-factor %s; %d-factor %s).%s",
                               pa$k_raw, .cs_pct(pc$pc1_prop, 1), pa$k, .cs_pct(pc$cum[pa$k], 1), cm$k_alt, .cs_n(cm$bic_diff, 1), fit_txt(one), cm$k_alt, fit_txt(kk),
                               if (!is.null(dm) && is.finite(dm$between_median))
                                 sprintf(" Variables in different domains were weakly related (median |r| = %s, largest %s) compared with %s within domains.",
                                         .cs_n(dm$between_median, 2), .cs_n(dm$between_max, 2), .cs_n(dm$within_median, 2)) else ""),
    sprintf("The evidence is mixed: parallel analysis retained %d component%s, the first component explained %s of the variance, and the BIC difference between the one-factor and the %d-factor model was %s (positive favours more factors); one-factor model %s.",
            pa$k_raw, if (pa$k_raw == 1) "" else "s", .cs_pct(pc$pc1_prop, 1), cm$k_alt, .cs_n(cm$bic_diff, 1), if (!is.null(one)) fit_txt(one) else "not estimable"))
  cav_txt <- switch(cm$verdict,
    single_axis = "This shows that the measured variables share one dominant axis of variation in this sample. It does not show that a single underlying process causes it, and it describes this set of variables only.",
    multiple_domains = "The domains are defined by the largest loading in a varimax-rotated principal-component solution and describe how these variables group in this sample; they are not proof of separate underlying processes, and a different variable set could group differently.",
    "The data do not decide between one common axis and several domains; do not state either from this analysis alone.")
  c(sprintf("Direction: %s", dir_txt), sprintf("Strength: %s", str_txt), sprintf("Caveat: %s", cav_txt))
}

cs_draft_results <- function(res) {
  par <- character(0); np <- length(res$items)
  par <- c(par, sprintf("%s participants contributed to the analysis of %d variables%s.", format(res$n_used, big.mark = ","), np,
                        if (identical(res$missing, "listwise") && res$n_input > res$n_used)
                          sprintf(" (%s of %s rows excluded for missing data)", format(res$n_input - res$n_used, big.mark = ","), format(res$n_input, big.mark = ",")) else
                          if (identical(res$missing, "pairwise")) sprintf(" (pairwise deletion; %s to %s observations per pair)", format(as.integer(min(res$mat$N)), big.mark = ","), format(as.integer(max(res$mat$N)), big.mark = ",")) else ""))
  # ---- reliability
  if (!is.null(res$rel)) {
    rel <- res$rel; a <- rel$alpha; om <- rel$omega; bt <- rel$boot; ci <- .cs_alpha_ci(res); sh <- rel$split
    par <- c(par, sprintf("Cronbach's alpha was %s (%s%% CI %s; %s), and the standardised alpha was %s (%s).",
                          .cs_n(a$raw, 2), cs_ci_pct(res$alpha), .cs_ci(ci$raw[[1]], ci$raw[[2]], 2), ci$method, .cs_n(a$std, 2), .cs_ci(ci$std[[1]], ci$std[[2]], 2)))
    if (isTRUE(om$ok)) {
      oci <- if (!is.null(bt) && is.finite(bt$omega_total["low"])) sprintf(" (%s%% CI %s; bootstrap)", cs_ci_pct(res$alpha), .cs_ci(bt$omega_total["low"], bt$omega_total["high"], 2)) else ""
      if (is.finite(om$hier)) {
        hci <- if (!is.null(bt) && is.finite(bt$omega_hier["low"])) sprintf(" (%s%% CI %s)", cs_ci_pct(res$alpha), .cs_ci(bt$omega_hier["low"], bt$omega_hier["high"], 2)) else ""
        par <- c(par, sprintf("McDonald's omega total was %s%s and omega hierarchical was %s%s with %d group factors, so %s of the total reliable variance is attributable to the general factor.",
                              .cs_n(om$total, 2), oci, .cs_n(om$hier, 2), hci, om$g, .cs_pct(om$hier / om$total, 0)))
      } else {
        par <- c(par, sprintf("McDonald's omega total was %s%s; with one dimension omega hierarchical equals omega total.", .cs_n(om$total, 2), oci))
      }
      dif <- om$total - a$raw
      par <- c(par, if (dif >= 0.02) sprintf("Omega exceeded alpha by %s, which points to unequal item loadings or more than one dimension; omega is the better estimate of the reliability of the total score here.", .cs_n(dif, 2))
                    else sprintf("Alpha and omega total were close (difference %s), so equal item loadings are a reasonable approximation.", .cs_n(abs(dif), 2)))
    }
    if (isTRUE(sh$ok)) {
      par <- c(par, sprintf("The average split-half reliability was %s (worst split %s, best split %s) and Guttman's lambda 6 was %s.",
                            .cs_n(sh$mean, 2), .cs_n(sh$min, 2), .cs_n(sh$max, 2), .cs_n(sh$lambda6, 2)))
    }
    lo <- which.min(a$r_drop); hi <- which.max(a$r_drop)
    par <- c(par, sprintf("Corrected item-total correlations ranged from %s (%s) to %s (%s); alpha with one item deleted ranged from %s to %s.",
                          .cs_n(a$r_drop[lo], 2), cs_label(res$labels, res$items[lo]), .cs_n(a$r_drop[hi], 2), cs_label(res$labels, res$items[hi]),
                          .cs_n(min(a$alpha_drop_raw), 2), .cs_n(max(a$alpha_drop_raw), 2)))
    low <- which(a$r_drop < 0.30)
    if (length(low)) {
      par <- c(par, sprintf("%s had a corrected item-total correlation below 0.30 (%s); no item was removed.", oxford(.cs_lab(res, res$items[low])),
                            paste(.cs_n(a$r_drop[low], 2), collapse = ", ")))
      imp <- low[a$alpha_drop_raw[low] > a$raw]
      if (length(imp)) par <- c(par, sprintf("Dropping %s would raise alpha (to %s).", oxford(.cs_lab(res, res$items[imp])), paste(.cs_n(a$alpha_drop_raw[imp], 2), collapse = ", ")))
    }
    if (max(a$raw, a$std) > 0.95) par <- c(par, "Alpha above 0.95 suggests that some items repeat one another.")
    if (!is.null(res$pa) && isTRUE(res$pa$ok) && res$pa$k_raw >= 2) {
      par <- c(par, sprintf("Parallel analysis retained %d components, so these variables do not form a single scale; the alpha above mixes domains and should be reported per domain.", res$pa$k_raw))
    }
  }
  # ---- structure
  if (!is.null(res$pca)) {
    R <- res$mat$R; ur <- R[upper.tri(R)]; pt <- res$pairs; pc <- res$pca; pa <- res$pa; fa <- res$fact
    par <- c(par, sprintf("The %s correlations among the %d variables ranged from %s to %s (median %s); %d of %d pairs were positive and %d of %d had a Bonferroni-adjusted %s%% interval excluding zero.",
                          if (identical(res$method, "spearman")) "Spearman" else "Pearson", np, .cs_n(min(ur), 2), .cs_n(max(ur), 2), .cs_n(stats::median(ur), 2),
                          sum(ur > 0), length(ur), sum(pt$sig_bonferroni), nrow(pt), cs_ci_pct(res$alpha)))
    if (isTRUE(fa$ok)) {
      par <- c(par, sprintf("The Kaiser-Meyer-Olkin measure was %s and Bartlett's test of sphericity gave chi-square %s on %d df (%s).",
                            .cs_n(fa$kmo, 2), .cs_n(fa$bartlett_chisq, 1), as.integer(fa$bartlett_df), .cs_pp(fa$bartlett_p)))
    }
    if (isTRUE(pa$ok)) {
      kshow <- seq_len(min(length(pa$obs), max(pa$k_raw, 1L) + 1L))
      par <- c(par, sprintf("Parallel analysis retained %d component%s: the observed eigenvalues were %s against parallel-analysis thresholds of %s. The first component explained %s of the total variance%s.",
                            pa$k_raw, if (pa$k_raw == 1) "" else "s", paste(.cs_n(pa$obs[kshow], 2), collapse = ", "), paste(.cs_n(pa$crit[kshow], 2), collapse = ", "),
                            .cs_pct(pc$pc1_prop, 1), if (pa$k_raw >= 2) sprintf(" and the first %d together %s", pa$k_raw, .cs_pct(pc$cum[pa$k_raw], 1)) else ""))
    }
    ed <- cs_edges(res)
    pr <- res$partial$pairs
    if (nrow(pr)) {
      top <- pr[which.max(abs(pr$partial_r)), ]
      par <- c(par, sprintf("In the partial-correlation network, %d of %d possible edges met the display rule; the strongest was between %s and %s (partial r = %s).",
                            nrow(ed), nrow(pr), cs_label(res$labels, top$item1), cs_label(res$labels, top$item2), .cs_n(top$partial_r, 2)))
    }
    if (isTRUE(res$efa) && isTRUE(res$efa_fit$ok)) {
      f <- res$efa_fit; fr <- f$fit
      par <- c(par, sprintf("The %d-factor exploratory solution (%s, %s) explained %s of the variance (sum of squared loadings %s); loadings ranged from %s to %s; model fit RMSEA %s (90%% CI %s), TLI %s.",
                            f$k, if (identical(f$fm, "ml")) "maximum likelihood" else "minres", if (f$k < 2) "no rotation" else f$rotation,
                            .cs_pct(sum(f$ss) / np, 1), paste(.cs_n(f$ss, 2), collapse = ", "),
                            .cs_n(min(abs(f$loadings)), 2), .cs_n(max(abs(f$loadings)), 2), .cs_n(fr$rmsea, 3), .cs_ci(fr$rmsea_low, fr$rmsea_high, 3), .cs_n(fr$tli, 3)))
      if (!is.null(f$phi) && f$k >= 2) {
        ph <- f$phi[upper.tri(f$phi)]
        par <- c(par, if (length(ph) == 1) sprintf("The correlation between the two factors was %s.", .cs_n(ph, 2))
                      else sprintf("The factor correlations ranged from %s to %s.", .cs_n(min(ph), 2), .cs_n(max(ph), 2)))
      }
    }
  }
  out <- c("## Results", "", paste(par, collapse = " "), "")
  if (!is.null(res$common) && !is.null(res$pca)) {
    cm <- res$common
    out <- c(out, "### Common axis or several domains", "")
    if (!is.null(cm$table) && nrow(cm$table)) {
      out <- c(out, sprintf("Model comparison: %s.", paste(sprintf("%s RMSEA %s, TLI %s, BIC %s", cm$table$model, .cs_n(cm$table$rmsea, 3), .cs_n(cm$table$tli, 3), .cs_n(cm$table$bic, 1)), collapse = "; ")))
      if (!is.null(cm$lrt) && is.finite(cm$lrt$p_value)) {
        out <- c(out, sprintf("The likelihood-ratio test of the one-factor model against the %d-factor model gave chi-square %s on %d df (%s).",
                              cm$k_alt, .cs_n(cm$lrt$chisq, 1), as.integer(cm$lrt$df), .cs_pp(cm$lrt$p_value)))
      }
    }
    verdict_txt <- switch(cm$verdict, single_axis = "One common axis is supported.", multiple_domains = "Several distinct domains are supported.",
                          ambiguous = "The evidence does not decide between one axis and several domains.", "The comparison could not be made.")
    out <- c(out, "", verdict_txt, "", paste0("- ", cs_common_axis_lines(res)), "")
  }
  if (isTRUE(res$survey)) out <- c(out, "The estimates are design-based; the confidence intervals and P values are approximate and not design-based.", "")
  out
}
