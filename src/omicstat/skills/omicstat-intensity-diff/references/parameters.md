# Parameters -- omicstat-intensity-diff

| Flag | Default | Allowed | Why |
|---|---|---|---|
| `--matrix` | required | CSV/TSV path | feature-by-sample intensities, first column the feature ID; empty or NA cells are missing values and are never imputed |
| `--samples` | required | CSV/TSV path | one row per sample with the sample ID column and the condition column |
| `--sample-col` | sample | column name | sample identifier column of the sample table |
| `--condition` | condition | column name | column holding exactly the two compared groups |
| `--reference` | required | group level | denominator group; fix it before looking at results |
| `--target` | required | group level | numerator group; a positive log2 fold change means higher in the target |
| `--log2-transform` | required | yes, no | yes: the matrix holds linear intensities and log2 is applied; no: it is already log2. Never inferred from the values |
| `--zero-as-missing` | off | switch | only with `--log2-transform yes`: zeros become missing instead of being refused |
| `--test` | limma | limma, welch | limma-trend moderated t (default) or a Welch two-sample t per feature |
| `--min-valid` | 2 | integer >= 2 | observed values required in each group for a feature to be tested; untested features stay out of the BH family |
| `--features` | none | CSV path | optional feature annotation with `feature_id` and the `--class-col` column |
| `--class-col` | none | column name | optional feature-class column; adds `tables/class_summary.csv`; needs `--features` |
| `--alpha` | 0.05 | 0 to 0.5 | BH threshold of the reported calls; it does not filter tested features |
| `--top-n` | 30 | 2 to 500 | features in the top heatmap (display only) |
| `--pca-ntop` | 500 | 2 to 100000 | most variable complete-case features used by the PCA (display only) |
| `--label-n` | 5 | 0 to 30 | labelled features per direction in the volcano plot (display only) |
| `--outdir` | required | directory | output location |
| `--spec` | none | JSON path | replay a resolved spec |
| `--seed` | 20260925 | integer | recorded seed; the tests are deterministic |
| `--journal` | nature | nature, cell, science, generic | figure preset |

Fixed analysis arguments. limma route: `lmFit(design = ~ group, method = "ls")`, `eBayes(trend = TRUE, robust = FALSE)`, `topTable(coef = "target", adjust.method = "BH", sort.by = "none")`; every argument is written out in `scripts/calls_registry.json`. Welch route: `t.test(alternative = "two.sided", mu = 0, paired = FALSE, var.equal = FALSE, conf.level = 0.95)` per feature; BH by `p.adjust` over the features with a P value.

Study-contract flags (`--study-contract`, `--study-contract-sha256`) bind the run to a validated contract; see `_shared/docs/STUDY_CONTRACT.md`.

<!-- registry:begin -->
| Flag | Default | Source |
|---|---|---|
| --matrix | "required" | explicit required CLI declaration |
| --samples | "required" | explicit required CLI declaration |
| --reference | "required" | explicit required CLI declaration |
| --target | "required" | explicit required CLI declaration |
| --log2-transform | "required" | explicit required CLI declaration |
| --outdir | "required" | explicit required CLI declaration |
<!-- registry:end -->
