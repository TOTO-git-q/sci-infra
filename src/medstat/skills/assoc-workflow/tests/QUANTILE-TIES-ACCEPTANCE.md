# Auxiliary quantile ties regression

Base: real MedStat main `8af00bdbd4597986f58bac827cab5f5bde0a15bd`.

## Decisions

Continuous exposures with more than two distinct values no longer abort the
main models when requested auxiliary quantiles collapse. Keep all occupied
cut-based groups when k >= 2; when k < 2, skip only auxiliary grouping/trend
and retain the existing main-model path. Preserve the existing binary-specific
skip. This is presentation/auxiliary behavior, not a scientific estimator change.
Write requested/effective groups and the precise reason to the new QC CSV.
Report retained cut boundaries, including a legitimate zero-width point-mass
first group (0 to 0), rather than mismatched duplicated requested boundaries.

## Verified

- Isolated native Linux R 4.5.0: **21 checks passed**, 0 failed.
- Two real CLI runs passed: synthetic 60% zero exposure with remaining continuous
  observations; synthetic upper-end concentration leaving one occupied group.
- Both runs retained all three continuous models. All six main effect estimates
  exactly matched independent glm results after canonical CSV serialization,
  using the identical serialized input bytes (no numeric tolerance).
- Occupied groups partition every row; aligned cut boundaries and precise QC
  decisions verified. Ordinary quartiles and legacy binary skip are retained.
- No patient data, real topic identifiers, fitted private results or external
  fixtures are committed. Linux R 4.5.0 does not certify Windows/R 4.6.

Run `MEDSTAT_TEST_RSCRIPT=/path/to/Rscript Rscript tests/test_quantile_ties.R`
from this module or use its full path. Optional `MEDSTAT_QUANTILE_TEST_OUTPUT`
selects a fresh test-output directory. The test creates all synthetic data.
