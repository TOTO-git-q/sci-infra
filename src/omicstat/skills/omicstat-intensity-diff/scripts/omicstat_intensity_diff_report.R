# omicstat_intensity_diff_report.R -- tables, figures, draft, handoff and provenance. ASCII only.
omicstat_intensity_diff_report <- function(res, prep, a, outdir, argv, module_dir, entry) {
  for (d in c("tables", "objects", "results", "draft", "figures")) dir.create(file.path(outdir, d), recursive = TRUE, showWarnings = FALSE)
  ft <- res$ft
  write_feature_table(ft, file.path(outdir, "tables", "feature_table.csv"))
  utils::write.csv(res$full, file.path(outdir, "tables", "intensity_full.csv"), row.names = FALSE, na = "NA")
  utils::write.csv(res$samples, file.path(outdir, "objects", "sample_table.csv"), row.names = FALSE, na = "NA")
  cs <- oid_class_summary(res, a)
  if (!is.null(cs)) utils::write.csv(cs, file.path(outdir, "tables", "class_summary.csv"), row.names = FALSE, na = "NA")
  qc <- omicstat_intensity_diff_qc(res, prep, a)
  os_write_qc_results(qc, outdir)
  contrast <- sprintf("%s vs %s", a$target, a$reference)
  est <- is.finite(ft$padj) & is.finite(ft$log2fc)
  figs <- character(0)
  if (any(est)) {
    p <- os_volcano(ft, padj_threshold = a$alpha, lfc_threshold = 0, label_n = a[["label-n"]], contrast_label = contrast,
                    method_label = if (identical(a$test, "limma")) "limma-trend moderated t" else "Welch t",
                    italic_labels = FALSE, journal = a$journal)
    os_finalize_figure(p, file.path(outdir, "figures", "volcano"), journal = a$journal, root = outdir)
    figs <- c(figs, "volcano")
  }
  if (!is.null(res$pca)) {
    cd <- data.frame(sample = rownames(res$samples), stringsAsFactors = FALSE)
    cd[[a$condition]] <- as.character(res$samples[[a$condition]])
    utils::write.csv(res$pca$scores, file.path(outdir, "tables", "pca_coordinates.csv"), row.names = FALSE)
    pp <- os_pca_plot(res$pca, cd, a$condition, reference = a$reference, journal = a$journal)
    os_finalize_figure(pp, file.path(outdir, "figures", "pca"), journal = a$journal, root = outdir)
    figs <- c(figs, "pca")
    hm_ft <- ft[ft$feature_id %in% rownames(res$matrix)[res$complete] & is.finite(ft$padj), , drop = FALSE]
    if (nrow(hm_ft)) {
      hp <- os_top_heatmap(res$matrix[res$complete, , drop = FALSE], hm_ft, cd, a$condition, n = min(a[["top-n"]], nrow(hm_ft)),
                           reference = a$reference, journal = a$journal)
      os_finalize_figure(hp, file.path(outdir, "figures", "top_heatmap"), journal = a$journal, root = outdir)
      figs <- c(figs, "top_heatmap")
    }
  }
  n_sig <- sum(est & ft$padj < a$alpha); n_up <- sum(est & ft$padj < a$alpha & ft$log2fc > 0); n_down <- sum(est & ft$padj < a$alpha & ft$log2fc < 0)
  limma_v <- if (identical(a$test, "limma")) as.character(utils::packageVersion("limma")) else NULL
  tmpl <- os_read_templates(file.path(module_dir, "references", "reporting-templates.md"))
  test_sentence <- if (identical(a$test, "limma"))
    sprintf("limma %s (lmFit with a two-group design, eBayes with trend = TRUE, i.e. limma-trend with a prior variance that follows the mean log2 intensity, and robust = FALSE; moderated t statistics)", limma_v) else
    "a Welch two-sample t test per feature (unequal variances, two-sided; no variance moderation)"
  transform_sentence <- if (identical(a[["log2-transform"]], "yes"))
    sprintf("Linear intensities were log2 transformed%s.", if (res$n_zero_missing > 0L) sprintf("; %d zero intensities were set to missing first", res$n_zero_missing) else "") else
    "The input was declared to be on the log2 scale and was used as supplied."
  transform_sentence <- paste(transform_sentence, "In tables/feature_table.csv, base_mean is the mean log2 intensity of a feature over its observed samples",
                              "(mean_log2_intensity in tables/intensity_full.csv), not a linear-scale mean such as the DESeq2 baseMean.")
  class_sentence <- if (is.null(cs)) "" else sprintf("Features were summarised by the class column '%s' (tables/class_summary.csv).", a[["class-col"]])
  vals <- list(test_sentence = test_sentence, transform_sentence = transform_sentence, class_sentence = class_sentence,
               n_tested = res$n_tested, n_input = res$n_input, n_untested = res$n_input - res$n_tested,
               n_target = prep$n_target, n_reference = prep$n_reference, target = a$target, reference = a$reference,
               min_valid = a[["min-valid"]], alpha = a$alpha, n_sig = n_sig, n_up = n_up, n_down = n_down)
  os_write_text(c("# Methods", "", trimws(os_fill_template(tmpl$methods, vals)), "", "# Results", "", os_fill_template(tmpl$results, vals)),
                file.path(outdir, "draft", "methods_results.md"))
  jsonlite::write_json(list(module = OID_MODULE, module_version = OID_VERSION, test = a$test, log2_transform = a[["log2-transform"]],
        zero_as_missing = isTRUE(a[["zero-as-missing"]]), n_zero_missing = res$n_zero_missing, min_valid = a[["min-valid"]],
        contrast = contrast, n_target = prep$n_target, n_reference = prep$n_reference, n_input_features = res$n_input,
        n_tested = res$n_tested, n_untested = res$n_input - res$n_tested, alpha = a$alpha, adjustment = "BH over the tested features",
        n_significant = n_sig, n_up = n_up, n_down = n_down, class_col = a[["class-col"]], figures = as.list(figs),
        limma_trend = identical(a$test, "limma"),
        base_mean = "mean log2 intensity over the observed samples (mean_log2_intensity); not a linear-scale mean",
        supplied_scale = list(median = prep$scale$median, p99 = prep$scale$p99),
        software = c(list(R = as.character(getRversion())), if (!is.null(limma_v)) list(limma = limma_v))),
        file.path(outdir, "results", "omicstat_intensity_diff_results.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = I(12))
  write_handoff(outdir, basename(outdir), OID_MODULE, OID_VERSION,
      objects = list(feature_table = list(path = file.path(outdir, "tables", "feature_table.csv"), type = "feature_table"),
                     sample_table = list(path = file.path(outdir, "objects", "sample_table.csv"), type = "sample_table")),
      ecosystem = "neutral",
      state = list(test = a$test, contrast = contrast, log2_transform = a[["log2-transform"]], alpha = a$alpha, adjustment = "BH",
                   base_mean_scale = "mean_log2_intensity"))
  outputs <- setdiff(list.files(outdir, recursive = TRUE, all.files = FALSE), "qc/engine_warnings.csv")
  os_write_provenance(outdir, OID_MODULE, OID_VERSION, argv, entry, a$seed,
      inputs = c(list(matrix = a$matrix, samples = a$samples), if (!is.null(a$features)) list(features = a$features)),
      outputs = outputs, extra = list(test = a$test, log2_transform = a[["log2-transform"]]))
  qc
}
