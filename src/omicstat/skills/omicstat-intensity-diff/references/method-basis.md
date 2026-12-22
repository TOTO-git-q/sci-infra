# Method basis -- omicstat-intensity-diff

Question: which features of a generic intensity matrix (proteomics, metabolomics, lipidomics or any other log-scale abundance table) differ between two groups of independent samples.

Model. The matrix is on the log2 scale (declared with `--log2-transform`; a linear matrix is transformed with log2). Two tests are available:

- `limma` (default): per-feature linear model with an intercept and a target indicator (`limma::lmFit`, method "ls"), then empirical Bayes moderation of the variances (`limma::eBayes`, trend = TRUE, robust = FALSE: limma-trend, whose prior variance follows the mean log2 intensity as intensity variance does in proteomics, metabolomics and lipidomics). Missing values are handled feature by feature by lmFit; the moderated t statistic, its P value and the log2 fold change come from `limma::topTable`. Reference: Ritchie et al. 2015, Nucleic Acids Research 43:e47; limma User's Guide, two-group comparison.
- `welch`: Welch two-sample t test per feature (unequal variances, two-sided); the log2 fold change is the difference of the group means of the observed values. No variance moderation.

Multiplicity. Benjamini-Hochberg across the features that were tested (at least `--min-valid` observed values in each group and an estimable P value). Features that were not tested are listed in `tables/intensity_full.csv` with `filtered_reason` and are not part of the BH family; the number of tested features is the denominator and is reported.

Missing values. Not imputed. The tests use the observed values of each feature. A feature with too few observed values in a group is untested. Missingness that depends on abundance (left-censored dropout) is not modelled here; use `proda-diff` for that question.

Display. The PCA and the top heatmap use features observed in every sample (complete cases); nothing is imputed for them. The volcano plot shows every tested feature.

Feature classes. With `--features` and `--class-col`, `tables/class_summary.csv` counts, per class, the tested features and the BH calls. The class is a label for reporting; it is not a model term and does not change any P value.

Not covered: more than two groups, paired or repeated-measures designs, covariates, count data (use `deseq2-wald`, `edger-qlf` or `limma-voom`), batch correction.
