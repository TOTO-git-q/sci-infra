# Troubleshooting -- omicstat-intensity-diff

- `OS_MISSING_PARAMETER` on `--log2-transform` -> the scale is never inferred; pass `yes` for linear intensities or `no` for a matrix that is already log2.
- `OS_INVALID_INPUT` about zero intensities -> linear zeros cannot be log2 transformed; resolve them upstream or pass `--zero-as-missing` if zero means "not detected" in your data.
- `OS_INVALID_INPUT` about negative intensities -> linear intensities cannot be negative; check the scale declaration.
- `OS_INVALID_DESIGN` about levels -> the condition column must hold exactly two groups among the samples; subset the sample table and the matrix first.
- `OS_INVALID_DESIGN` about sample IDs -> matrix columns and sample-table rows must agree one to one.
- `OS_INVALID_PARAMETER` on `--reference` or `--target` -> the level is not a value of the condition column.
- `OS_MISSING_PARAMETER` on `--class-col` or `--features` -> they are used together.
- A very small number of tested features -> raise or lower `--min-valid` only with a stated reason; the BH family is the tested features.
- All adjusted P values equal or near 1 with two samples per group -> expected; with two samples per group the test has two residual degrees of freedom (limma moderation helps, Welch does not).
