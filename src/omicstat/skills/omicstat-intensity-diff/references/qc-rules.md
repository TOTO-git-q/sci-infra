# QC rules -- omicstat-intensity-diff

Prefix `IDF`. One row per rule is written to `qc/qc_results.csv`; a blocker withholds nothing but marks the result as not interpretable.

| ID | Check | Severity | Fires when |
|---|---|---|---|
| IDF-01 | replication | warning | the smaller group has fewer than 3 samples |
| IDF-02 | untested_features | info | some features have fewer than `--min-valid` observed values in a group |
| IDF-03 | estimable_results | blocker | no feature has an adjusted P value |
| IDF-04 | welch_small_groups | warning | `--test welch` with a group of 2 samples |
| IDF-05 | zeros_as_missing | info | zeros were set to missing (`--zero-as-missing`) |
| IDF-06 | pca_skipped | info | fewer than three features are observed in every sample, so PCA and heatmap are not drawn |
| IDF-07 | class_unannotated | warning | features without a class in `--features` |
| IDF-08 | no_calls | info | no feature has an adjusted P value below `--alpha` |
| IDF-09 | log2_scale | blocker | `--log2-transform no` but the observed values have a median above 50 or a 99th percentile above 1000 (linear intensities declared log2) |
