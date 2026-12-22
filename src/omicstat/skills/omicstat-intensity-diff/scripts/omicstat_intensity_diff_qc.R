# omicstat_intensity_diff_qc.R -- QC rules of omicstat-intensity-diff (prefix IDF). ASCII only.
# IDF-09: log2 intensities have a median far below 50 and a 99th percentile far
# below 1000 (2^50 and 2^1000 are not measurable intensities); a matrix declared
# log2 that exceeds either bound holds linear values and its tests are meaningless.
OID_LOG2_MAX_MEDIAN <- 50
OID_LOG2_MAX_P99 <- 1000

omicstat_intensity_diff_qc <- function(res, prep, a) {
  ft <- res$ft
  n_min <- min(prep$n_target, prep$n_reference)
  n_unt <- res$n_input - res$n_tested
  n_sig <- sum(is.finite(ft$padj) & ft$padj < a$alpha)
  rows <- list(
    os_qc_rule("IDF-01", "replication", n_min < 3L, "warning",
               "A group has only two samples; the test has very few residual degrees of freedom.",
               "Interpret P values cautiously and report the group sizes.", sprintf("smallest group n = %d", n_min)),
    os_qc_rule("IDF-02", "untested_features", n_unt > 0L, "info",
               "Features with fewer than --min-valid observed values in a group were not tested and are outside the BH family.",
               "Report the number of untested features; they stay in tables/intensity_full.csv.", sprintf("%d of %d features", n_unt, res$n_input)),
    os_qc_rule("IDF-03", "estimable_results", !any(is.finite(ft$padj)), "blocker",
               "No feature has an adjusted P value.", "Inspect the input scale, the missing-value pattern and the engine warnings.",
               sprintf("%d tested features", res$n_tested)),
    os_qc_rule("IDF-04", "welch_small_groups", identical(a$test, "welch") && n_min < 3L, "warning",
               "A Welch test with two samples in a group has one degree of freedom per group and little power.",
               "Prefer --test limma for small groups, or add samples.", sprintf("smallest group n = %d", n_min)),
    os_qc_rule("IDF-05", "zeros_as_missing", res$n_zero_missing > 0L, "info",
               "Zero intensities were set to missing before the log2 transform (--zero-as-missing).",
               "State this rule in the Methods; missing values are not imputed.", sprintf("%d zero values", res$n_zero_missing)),
    os_qc_rule("IDF-06", "pca_skipped", is.null(res$pca), "info",
               "Fewer than three features are observed in every sample, so the PCA and heatmap were not drawn.",
               "Inspect the missing-value pattern; no imputation is applied.", sprintf("%d complete features", sum(res$complete))),
    os_qc_rule("IDF-07", "class_unannotated", !is.null(res$full$feature_class) && any(res$full$feature_class == "unannotated"), "warning",
               "Some features have no class in --features and are summarised as unannotated.",
               "Complete the feature annotation or state the unannotated count.",
               if (is.null(res$full$feature_class)) "0" else as.character(sum(res$full$feature_class == "unannotated"))),
    os_qc_rule("IDF-08", "no_calls", n_sig == 0L && any(is.finite(ft$padj)), "info",
               "No feature has an adjusted P value below --alpha.",
               "Report the null result with the number of tested features; do not relax the threshold after seeing results.",
               sprintf("alpha = %s", format(a$alpha))),
    os_qc_rule("IDF-09", "log2_scale", identical(a[["log2-transform"]], "no") &&
                 (prep$scale$median > OID_LOG2_MAX_MEDIAN || prep$scale$p99 > OID_LOG2_MAX_P99), "blocker",
               sprintf("The matrix was declared log2 (--log2-transform no) but its values look linear: median above %s or 99th percentile above %s.",
                       format(OID_LOG2_MAX_MEDIAN), format(OID_LOG2_MAX_P99)),
               "Rerun with --log2-transform yes if these are linear intensities; fold changes and tests on linear values are not interpretable.",
               sprintf("median %s, 99th percentile %s", format(signif(prep$scale$median, 4)), format(signif(prep$scale$p99, 4)))))
  os_qc_finalize(rows, "tables/feature_table.csv")
}
