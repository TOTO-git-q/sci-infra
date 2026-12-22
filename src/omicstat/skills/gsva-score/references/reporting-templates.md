# Reporting templates

```template methods
Gene-set scores were computed with GSVA {gsva_version} using the gsvaParam object API on {n_features} features and {n_samples} samples. {input_source} Input scale was declared {input_scale} ({input_storage} storage). Requested kcdf was {kcdf}; the branch used was {kernel} (auto threshold 200 samples). The offline collection was {collection} for {collection_species} ({collection_version}; SHA-256 {collection_sha256}). GSVA removed {n_constant_rows} rows with constant expression (filterRows=TRUE) before mapping gene sets; set sizes were counted after gene ID intersection and this removal and restricted to {min_size}–{max_size}. {n_retained} of {n_sets} sets were scored ({n_excluded} excluded: {exclusion_summary}); the sizes used by GSVA were {size_range}, and per-set sizes with exclusion reasons are in tables/gene_set_sizes.csv. tau=1, maxDiff=TRUE, absRanking=FALSE, sparse=TRUE, checkNA=auto, use=everything, filterRows=TRUE, and seed {seed} were recorded. {corrected_sentence} No group inference was performed on the scores: the limma entry and the empirical Bayes settings for GSVA scores await the owner's decision (S1 P-3).
```

```template methods_ssgsea
Gene-set scores were computed with ssGSEA (single-sample GSEA) from GSVA {gsva_version} using the ssgseaParam object API on {n_features} features and {n_samples} samples. {input_source} Input scale was declared {input_scale} ({input_storage} storage). ssGSEA ranks the genes of each sample on its own; it has no kernel and removes no constant-expression rows. The rank weight exponent was alpha = {ssgsea_alpha} and range normalisation of the scores across all sets and samples of this run was {ssgsea_normalize}, so scores are comparable only within this run. The offline collection was {collection} for {collection_species} ({collection_version}; SHA-256 {collection_sha256}). Set sizes were counted after gene ID intersection and restricted to {min_size}–{max_size}. {n_retained} of {n_sets} sets were scored ({n_excluded} excluded: {exclusion_summary}); the sizes used were {size_range}, and per-set sizes with exclusion reasons are in tables/gene_set_sizes.csv. checkNA=auto, use=everything and seed {seed} were recorded. {corrected_sentence} No group inference was performed on the scores: the limma entry and the empirical Bayes settings for score matrices await the owner's decision (S1 P-3).
```

```template results_ssgsea
ssGSEA returned {n_scored} gene-set score rows for {n_samples} samples. The full score matrix is in tables/scores.csv and is handed on unchanged. Batch-corrected input: {corrected_input}. Group inference: {inference_status}.
```

```template results
GSVA returned {n_scored} gene-set score rows for {n_samples} samples. The full score matrix is in tables/scores.csv and is handed on unchanged. Batch-corrected input: {corrected_input}. Group inference: {inference_status}.
```
