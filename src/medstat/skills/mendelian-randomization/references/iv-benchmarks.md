# Instrument-strength benchmarks

Field-consensus reference numbers for judging an F-statistic or an instrument count. These are
widely-cited conventions (Staiger & Stock 1997; Pierce, Ahsan & VanderWeele 2011; Burgess &
Thompson 2011), not this module's own invention, and not a literal transcription of any single
third-party document -- restate them in your own words when writing a Methods paragraph rather
than quoting this table verbatim.

## F-statistic interpretation

| Mean F-statistic | Interpretation | Typical implication |
|---:|---|---|
| > 50 | Strong | Weak-instrument bias is unlikely to be material |
| 20-50 | Acceptable | Usually reported without further caveat, but worth a sensitivity check |
| 10-20 | Borderline / weak | Report with an explicit weak-instrument caveat; consider a weak-instrument-robust method |
| < 10 | Weak | Conventional threshold for flagging weak-instrument bias (this module's `--f-threshold`, default 10); MR-01 withholds the draft by default here |
| < 5 | Severely weak | Even a robust method's bias correction is unreliable; instrument selection should generally be revisited before proceeding |

A single weak instrument in an otherwise strong set is a smaller concern than a low *mean* F --
`tables/<prefix>_instrument_strength.csv` reports the per-SNP F-statistic precisely so a mean
above 10 built on one very strong and several weak instruments can be told apart from a
uniformly moderate set.

## Why weak instruments bias two-sample MR specifically

Weak-instrument bias in **one-sample** MR (same individuals contribute both the
instrument-exposure and instrument-outcome association) biases the estimate toward the
confounded observational association. In **two-sample** MR (this module's design -- independent
exposure and outcome GWAS) with NO participant overlap, the equivalent bias is toward the null.
Per Burgess, Davies & Thompson (2016), participant overlap does not simply enlarge that null-ward
bias -- it shifts the bias's *direction*, proportionally to the degree of overlap, from null-ward
toward the one-sample (confounded-observational-estimate) direction; a fully-overlapping two-sample
design has essentially one-sample bias behaviour. Sample overlap is not something this module's
inputs let it detect (it only sees summary statistics, not participant-level overlap), so if the
exposure and outcome GWAS are known to share participants (e.g. both drawn from UK Biobank),
state that explicitly in the Methods alongside the F-statistic.

## Instrument count

There is no universal minimum instrument count, but two practical floors matter mechanically in
this module:

- **MR-Egger** needs at least 3 instruments to fit an intercept and a slope with a positive
  residual degree of freedom (`n - 2 > 0`); `mr_core.R::mr_egger_fit()` returns `NA` with an
  explanatory note below that, rather than a number.
- **Statistical power for the weighted median/mode** to actually behave better than IVW when
  some instruments are invalid generally improves with more instruments (more "votes" for the
  median/mode calculation) -- with very few instruments (say, under 5-6), these estimators'
  robustness property is present in the formula but has little practical power to show up in the
  result; treat agreement across all four estimators as weaker evidence with a small instrument
  set than with a large one, and say so.

## What this module does with a below-threshold F

MR-01 (`scripts/mr_report.R::mr_qc()`) withholds the drafted Methods/Results by default when the
*mean* F falls below `--f-threshold` (default 10) -- not because a weak-instrument result is
unreportable, but because the field's convention treats it as invalidating a naive
interpretation of the point estimate, and this module's draft text is written assuming the
instruments are strong enough to trust IVW as the primary analysis. `--force` produces the draft
anyway (recorded in `provenance/`) for the case where reporting a weak, inconclusive result is
itself the point (e.g. a negative-control or exploratory analysis stated as such).
