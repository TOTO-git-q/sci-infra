# QR-01..QR-12: trigger, severity, action, source

Every rule is evaluated on every run and written to `qc/<prefix>_qc.{csv,md}` with its status
(`pass`, `warn`, `fail`, `info`), its severity and its source. Only QR-01, QR-04 and QR-12 stop a run, and
`--force` overrides them. QR-09 and QR-11 refuse in the argument layer with a typed
`MS_INVALID_PARAMETER` / `MS_SURVEY_INCOMPLETE`, before anything is fitted, and are recorded as passes
when the run proceeds. QR-01, QR-03, QR-04, QR-09 and QR-11 are evaluated before any model is fitted
(stage "pre"), so a blocked run leaves only `qc/` and `provenance/` behind and no table, figure or draft. QR-12 needs the fitted
coefficients, so it is evaluated after estimation; it too writes only the QC record and stops before any table,
figure or draft.

| Rule | Trigger | Severity | Required action | Source |
|---|---|---|---|---|
| QR-01 | Any requested tau for which the analysed n is below 30 / min(tau, 1 - tau): n < 60 at tau 0.5, n < 120 at 0.25 or 0.75, n < 300 at 0.1 or 0.9, n < 600 at 0.05 or 0.95 | blocking; `MS_QC_BLOCKED`, only the QC record is written; `--force` runs, records the override and the drafted text must disclose it | Drop the extreme level(s) from `--tau` / `--tau-grid`, collect more data, or force and report that the tail is thin. The message names the offending levels and the n each needs | WP-N9 spec (rule of thumb: at least 30 observations beyond the quantile); Chernozhukov 2005 Ann Stat 33:806 |
| QR-02 | Primary-tier bootstrap Wald test of equality of the exposure coefficient across the fitted taus has P below `--alpha`. Info line (not triggered) when only one tau was fitted or the test could not be computed | warning | Report the coefficient at several quantile levels (the process plot), not only the median. The message reads "a single median effect understates it" when the largest absolute coefficient is away from the median, "misrepresents it" when it is at the median, and "a single quantile's effect does not describe it" when 0.5 was not fitted | Koenker and Bassett 1982 Econometrica 50:43; WP-N9 spec |
| QR-03 | More than 20% of the analysed outcome values equal one value (zeros are the usual case) | warning | Consider a two-part model (a binary model for the probability of that value, then a quantile regression among the others), or restrict the tau levels to those above the mass. The message gives the share and the value | WP-N9 spec; Machado and Santos Silva 2005 JASA 100:1226; Koenker 2005 ch. 2 |
| QR-04 | The outcome has fewer than 10 distinct values among the analysed participants | blocking (`--force`) | Use `ordinal-regression` for a graded scale or `assoc-workflow` for a binary outcome | Koenker 2005 ch. 2; Machado and Santos Silva 2005 |
| QR-05 | Participants excluded for a missing outcome, exposure or covariate (and, on the survey route, a zero weight) | warning | The count appears in Methods and Results. Consider whether missingness is plausibly random; see `missing-data` | suite convention (`missing_data_statement`) |
| QR-06 | A variable without a label | warning | Pass `--labels`. A tidied column name was used meanwhile | suite convention (compare OR-07 in ordinal-regression) |
| QR-07 | Bootstrap with fewer than 200 replicates; a cluster or survey run with fewer than 30 clusters; any survey run (always: weighted estimator with PSU-cluster bootstrap, not a full design-based variance); `--se rank` (P value is derived from the interval). Otherwise a pass line naming the SE method | warning | Increase `--n-boot`, use more clusters, and state the survey caveat in the manuscript | Hagemann 2017 JASA 112:446; Lumley and Scott 2017 Stat Sci 32:265; WP-N9 spec |
| QR-08 | Multi-tau run: on at least one analysed row of the primary model, the fitted quantile at a higher tau is below the one at a lower tau | warning | Simplify the model, drop the extreme taus, or rearrange the curves before reading predictions across tau. The message gives the count and share of rows | Chernozhukov, Fernandez-Val and Galichon 2010 Econometrica 78:1093; Koenker 2005 sec. 2.5 |
| QR-09 | Model 2 not a subset of Model 3, or Model 1 not a subset of a later tier, or the exposure repeated in a covariate list | refusal (`MS_INVALID_PARAMETER`) | Make the tiers nested | assoc-workflow convention |
| QR-10 | The solver emitted a warning other than the routine "solution may be nonunique" (a degenerate design, non-positive density estimates). Routine non-uniqueness alone is an info line | warning | Inspect the model for an empty cell or a near-constant predictor before relying on the intervals | Koenker 2005 ch. 6; quantreg documentation |
| QR-11 | Recorded pass/info line for the declared design. Refusal paths (argument layer): `--svy-strata` alone, `--weights` without `--svy-psu`, `--svy-psu` without `--weights` | refusal (`MS_SURVEY_INCOMPLETE`) | Supply weights AND a PSU for a survey design, or `--cluster` for a clustered analysis without weights | WP-N9 spec; Hagemann 2017 |
| QR-12 | A degenerate linear-programming vertex solution in a covariate-adjusted tier: (A) the exposure coefficient has abs(beta) < 1e-8 at every fitted tau although its standard error is positive and finite; or (B) the outcome is integer-valued with at most 20 distinct values and, at some tau, every coefficient (intercept included) is an exact integer (tolerance 1e-8). A tier with no covariate is not examined (a difference of sample quantiles of an integer outcome is legitimately an integer or zero) | blocking (`MS_QC_BLOCKED`, only the QC record is written; `--force` runs and records the override) | Jitter the outcome (`dither`: U(0, 1) noise, refit over several draws), fit a count or ordinal model (`ordinal-regression`), or use `assoc-workflow`. The message names the tier, the taus and the signature | Koenker 2005 ch. 2, 6; Machado and Santos Silva 2005 JASA 100:1226 |

## Typed errors raised outside the QC family

| Code | When |
|---|---|
| `MS_INVALID_PARAMETER` | bad or unknown flag, repeated flag, `--tau` outside (0, 1), `--n-boot` outside 20..20000, `--se nid\|rank` with a cluster or survey design, `--cluster` combined with survey flags, `--predict-at` on a categorical exposure, constant predictor, non-numeric outcome, un-nested tiers |
| `MS_MISSING_COLUMNS` | a named column is not in the data |
| `MS_MISSING_PACKAGE` | `quantreg`, `ggplot2`, or (survey route) `survey` absent: refusal with no scientific artifact |
| `MS_SURVEY_INCOMPLETE` | an incomplete survey declaration (see QR-11), or NA in a design column |
| `MS_MODEL_FAILED` | rank-deficient design matrix or non-finite coefficients |
| `MS_QC_BLOCKED` | QR-01, QR-04 or QR-12 without `--force` |
| `MS_EMPTY_DATA` | fewer than 20 complete participants |
