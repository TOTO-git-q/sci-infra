# Options -- omicstat-intensity-diff

Defaults are copied from the CLI `--help` and `parameters.md`. No literature majority is attached to any option of this module; every scientific choice (reference, target, scale declaration, test, minimum observed values) is the caller's.

| option | locked default | required? | note |
|---|---|---|---|
| `--matrix` | none | yes | intensity matrix |
| `--samples` | none | yes | sample table |
| `--sample-col` | sample | no | sample ID column |
| `--condition` | condition | no | group column |
| `--reference` | none | yes | denominator group |
| `--target` | none | yes | numerator group |
| `--log2-transform` | none | yes | explicit scale declaration |
| `--zero-as-missing` | off | no | log2-transform yes only |
| `--test` | limma | no | limma or welch |
| `--min-valid` | 2 | no | minimum observed values per group |
| `--features` | none | no | feature annotation |
| `--class-col` | none | no | feature class column |
| `--alpha` | 0.05 | no | BH threshold |
| `--top-n` | 30 | no | heatmap rows |
| `--pca-ntop` | 500 | no | PCA features |
| `--label-n` | 5 | no | volcano labels |
| `--outdir` | none | yes | output directory |
| `--spec` | none | no | replay |
| `--seed` | 20260925 | no | recorded seed |
| `--journal` | nature | no | figure preset |
