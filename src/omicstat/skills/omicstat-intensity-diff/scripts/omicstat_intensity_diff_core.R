# omicstat_intensity_diff_core.R -- two-group differential abundance on an intensity matrix
# (limma-trend moderated t or Welch two-sample t, BH adjustment). ASCII only.
OID_MODULE <- "omicstat-intensity-diff"
OID_VERSION <- "1.1.0"
OID_MODULE_VERSION <- "1.1.0"

# The shared os_read_matrix rejects NA; intensity matrices carry missing values.
oid_read_matrix <- function(path) {
  x <- .os_read_delim(path)
  if (nrow(x) < 2L || ncol(x) < 3L) stop("OS_INVALID_INPUT: expected at least two features and two samples.", call. = FALSE)
  ids <- as.character(x[[1]]); sn <- names(x)[-1]
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids) || any(!nzchar(trimws(sn))) || anyDuplicated(sn))
    stop("OS_INVALID_INPUT: feature and sample IDs must be unique and nonempty.", call. = FALSE)
  vals <- lapply(x[-1], function(v) {
    z <- suppressWarnings(as.numeric(v))
    if (any(is.na(z) & !is.na(v)) || any(is.infinite(z))) stop("OS_INVALID_INPUT: the matrix must contain finite numbers or NA.", call. = FALSE)
    z
  })
  matrix(unlist(vals, use.names = FALSE), nrow = nrow(x), dimnames = list(ids, sn))
}

# Optional feature annotation: feature_id plus the --class-col column.
oid_read_classes <- function(path, class_col, ids) {
  an <- .os_read_delim(path)
  if (!all(c("feature_id", class_col) %in% names(an)))
    stop(sprintf("OS_MISSING_COLUMN: --features needs the columns feature_id and %s.", class_col), call. = FALSE)
  if (anyNA(an$feature_id) || anyDuplicated(an$feature_id))
    stop("OS_INVALID_INPUT: --features has empty or duplicated feature_id values.", call. = FALSE)
  cls <- an[[class_col]][match(ids, an$feature_id)]
  cls[is.na(cls) | !nzchar(trimws(cls))] <- NA_character_
  if (all(is.na(cls))) stop("OS_INVALID_INPUT: no matrix feature has a class in --features; check the feature IDs.", call. = FALSE)
  cls
}

oid_prepare <- function(a) {
  if (!is.null(a$features) && is.null(a[["class-col"]]))
    stop("OS_MISSING_PARAMETER: --features needs --class-col.", call. = FALSE)
  mat <- oid_read_matrix(a$matrix)
  st <- os_read_sample_table(a$samples, a[["sample-col"]])
  cols <- c(a[["sample-col"]], a$condition)
  if (!all(cols %in% names(st))) stop("OS_MISSING_COLUMN: the sample table lacks the sample or condition column.", call. = FALSE)
  st[cols] <- lapply(st[cols], as.character)
  if (any(vapply(st[cols], function(z) anyNA(z) || any(!nzchar(trimws(z))), logical(1))))
    stop("OS_INVALID_DESIGN: the sample table has missing sample IDs or groups.", call. = FALSE)
  st <- os_align_samples(mat, st, a[["sample-col"]])
  if (identical(a$reference, a$target)) stop("OS_INVALID_PARAMETER: --reference and --target must differ.", call. = FALSE)
  lv <- sort(unique(st[[a$condition]]), method = "radix")
  for (l in c(a$reference, a$target))
    if (!l %in% lv) stop(sprintf("OS_INVALID_PARAMETER: level '%s' is not a value of column '%s' (values: %s).", l, a$condition, paste(lv, collapse = ", ")), call. = FALSE)
  if (length(lv) != 2L)
    stop(sprintf("OS_INVALID_DESIGN: column '%s' has %d levels; this module compares exactly two groups, so subset the samples first.", a$condition, length(lv)), call. = FALSE)
  n_ref <- sum(st[[a$condition]] == a$reference); n_tar <- sum(st[[a$condition]] == a$target)
  if (min(n_ref, n_tar) < 2L) stop("OS_INVALID_DESIGN: at least two samples per group are required.", call. = FALSE)
  # Scale of the observed values as supplied: IDF-09 flags a matrix declared log2
  # (--log2-transform no) whose values are evidently linear intensities.
  supplied <- mat[!is.na(mat)]
  scale <- list(median = stats::median(supplied), p99 = stats::quantile(supplied, probs = 0.99, names = FALSE))
  n_zero <- 0L
  if (identical(a[["log2-transform"]], "yes")) {
    if (any(mat < 0, na.rm = TRUE)) stop("OS_INVALID_INPUT: linear intensities cannot be negative.", call. = FALSE)
    zero <- !is.na(mat) & mat == 0
    if (any(zero)) {
      if (!isTRUE(a[["zero-as-missing"]]))
        stop(sprintf("OS_INVALID_INPUT: %d zero intensities cannot be log2 transformed; resolve them upstream or pass --zero-as-missing.", sum(zero)), call. = FALSE)
      mat[zero] <- NA_real_; n_zero <- sum(zero)
    }
    mat <- log2(mat)
  } else if (isTRUE(a[["zero-as-missing"]])) {
    stop("OS_CONFLICTING_PARAMETERS: --zero-as-missing applies only with --log2-transform yes.", call. = FALSE)
  }
  if (any(colSums(!is.na(mat)) == 0L)) stop("OS_INVALID_INPUT: a sample has no observed intensity.", call. = FALSE)
  is_t <- st[[a$condition]] == a$target; is_r <- st[[a$condition]] == a$reference
  obs_t <- rowSums(!is.na(mat[, is_t, drop = FALSE])); obs_r <- rowSums(!is.na(mat[, is_r, drop = FALSE]))
  testable <- obs_t >= a[["min-valid"]] & obs_r >= a[["min-valid"]]
  if (sum(testable) < 2L) stop("OS_INVALID_INPUT: fewer than two features have enough observed values in both groups.", call. = FALSE)
  classes <- if (!is.null(a[["class-col"]]) && !is.null(a$features)) oid_read_classes(a$features, a[["class-col"]], rownames(mat)) else NULL
  list(matrix = mat, samples = st, is_target = is_t, is_reference = is_r, obs_target = obs_t, obs_reference = obs_r,
       testable = testable, n_target = n_tar, n_reference = n_ref, n_zero_missing = n_zero, classes = classes, scale = scale)
}

oid_compute <- function(prep, a) {
  mat <- prep$matrix; ids <- rownames(mat)
  m <- mat[prep$testable, , drop = FALSE]
  grp <- factor(ifelse(prep$is_target, "target", "reference"), levels = c("reference", "target"))
  est <- rep(NA_real_, nrow(m)); se <- est; stat <- est; pval <- est; df <- est
  if (identical(a$test, "limma")) {
    if (!requireNamespace("limma", quietly = TRUE)) stop("OS_MISSING_PACKAGE: limma is required.", call. = FALSE)
    design <- stats::model.matrix(~ grp)
    colnames(design) <- c("Intercept", "target")
    fit <- limma::lmFit(object = m, design = design, ndups = NULL, spacing = NULL,
                        block = NULL, correlation = NULL, weights = NULL, method = "ls")
    # limma-trend: the prior variance follows the mean log2 intensity, as intensity
    # variance does in proteomics, metabolomics and lipidomics (limma User's Guide).
    fit <- limma::eBayes(fit = fit, proportion = 0.01, stdev.coef.lim = c(0.1, 4), trend = TRUE, span = NULL,
                         robust = FALSE, winsor.tail.p = c(0.05, 0.1), legacy = NULL)
    tt <- limma::topTable(fit = fit, coef = "target", number = Inf, genelist = fit$genes, adjust.method = "BH",
                          sort.by = "none", resort.by = NULL, p.value = 1, fc = NULL, lfc = NULL, confint = FALSE)
    ix <- match(rownames(m), rownames(tt))
    est <- tt$logFC[ix]; stat <- tt$t[ix]; pval <- tt$P.Value[ix]
    se <- unname(fit$stdev.unscaled[, "target"] * sqrt(fit$s2.post))
    df <- unname(fit$df.total)
  } else {
    for (i in seq_len(nrow(m))) {
      x <- m[i, prep$is_target]; y <- m[i, prep$is_reference]
      x <- x[!is.na(x)]; y <- y[!is.na(y)]
      r <- tryCatch(stats::t.test(x = x, y = y, alternative = "two.sided", mu = 0, paired = FALSE, var.equal = FALSE, conf.level = 0.95),
                    error = function(e) NULL)
      if (is.null(r)) next
      est[i] <- unname(mean(x) - mean(y)); se[i] <- unname(r$stderr); stat[i] <- unname(r$statistic)
      pval[i] <- unname(r$p.value); df[i] <- unname(r$parameter)
    }
  }
  padj <- rep(NA_real_, length(pval)); ok <- is.finite(pval)
  padj[ok] <- stats::p.adjust(pval[ok], method = "BH")
  names(est) <- names(se) <- names(stat) <- names(pval) <- names(padj) <- names(df) <- rownames(m)
  # Full table: every input feature, with the reason an untested one carries no P value.
  pos <- match(ids, rownames(m))
  mean_t <- rowMeans(mat[, prep$is_target, drop = FALSE], na.rm = TRUE)
  mean_r <- rowMeans(mat[, prep$is_reference, drop = FALSE], na.rm = TRUE)
  mean_t[is.nan(mean_t)] <- NA_real_; mean_r[is.nan(mean_r)] <- NA_real_
  all_mean <- rowMeans(mat, na.rm = TRUE); all_mean[is.nan(all_mean)] <- NA_real_
  reason <- ifelse(!prep$testable, "too_few_values", ifelse(is.na(pval[pos]), "not_estimable", ""))
  full <- data.frame(feature_id = ids, mean_log2_target = mean_t, mean_log2_reference = mean_r, mean_log2_intensity = all_mean,
                     n_obs_target = as.integer(prep$obs_target), n_obs_reference = as.integer(prep$obs_reference),
                     log2fc = est[pos], log2fc_se = se[pos], stat = stat[pos], df = df[pos], pvalue = pval[pos], padj = padj[pos],
                     filtered_reason = reason, stringsAsFactors = FALSE, row.names = NULL)
  if (!is.null(prep$classes)) full$feature_class <- ifelse(is.na(prep$classes), "unannotated", prep$classes)
  tested <- full[prep$testable & is.finite(full$pvalue), , drop = FALSE]
  ft <- as_feature_table(data.frame(
    feature_id = tested$feature_id, contrast = sprintf("%s: %s vs %s", a$condition, a$target, a$reference),
    base_mean = tested$mean_log2_intensity, log2fc = tested$log2fc, log2fc_se = tested$log2fc_se, stat = tested$stat,
    pvalue = tested$pvalue, padj = tested$padj,
    method = if (identical(a$test, "limma")) "limma-trend moderated t" else "Welch two-sample t", shrinkage = "none",
    n_group1 = tested$n_obs_target, n_group2 = tested$n_obs_reference, filtered_reason = tested$filtered_reason))
  # PCA and heatmap use complete-case features only; nothing is imputed.
  complete <- rowSums(is.na(mat)) == 0L
  pca <- NULL
  if (sum(complete) >= 3L) pca <- os_pca_scores(mat[complete, , drop = FALSE], ntop = a[["pca-ntop"]])
  list(ft = ft, full = full, matrix = mat, samples = prep$samples, pca = pca, complete = complete,
       n_input = nrow(mat), n_tested = sum(prep$testable), n_zero_missing = prep$n_zero_missing)
}

# Per-class counts of tested and significant features (only with --class-col).
oid_class_summary <- function(res, a) {
  f <- res$full[res$full$filtered_reason != "too_few_values", , drop = FALSE]
  if (is.null(f$feature_class)) return(NULL)
  cls <- sort(unique(res$full$feature_class), method = "radix")
  do.call(rbind, lapply(cls, function(k) {
    z <- f[f$feature_class == k, , drop = FALSE]; sig <- !is.na(z$padj) & z$padj < a$alpha
    data.frame(feature_class = k, n_features = sum(res$full$feature_class == k), n_tested = nrow(z),
               n_significant = sum(sig), n_up = sum(sig & z$log2fc > 0), n_down = sum(sig & z$log2fc < 0), stringsAsFactors = FALSE)
  }))
}
