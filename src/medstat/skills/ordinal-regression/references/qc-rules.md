# OR-01..OR-15: trigger, severity, action, source

Every rule is evaluated on every run and written to `qc/<prefix>_qc.{csv,md}` with its status
(`pass`, `warn`, `fail`, `info`), its severity and its source. Only OR-01 stops a run, and
`--force` overrides it. OR-04 and OR-11 refuse in the argument layer with a typed
`MS_INVALID_PARAMETER`, before anything is fitted, and are recorded as passes when the run proceeds.

| Rule | Trigger | Severity | Required action | Source |
|---|---|---|---|---|
| OR-01 | Fewer than 3 outcome categories observed among the analysed (complete-case) participants | blocking; `MS_QC_BLOCKED`, only the QC record is written; `--force` runs and records the override | Use `assoc-workflow --model logistic` for a binary outcome. Do not force a two-category outcome through the ordinal machinery to obtain a "proportional odds" label | WP-N1 spec; Bath et al. 2007 Stroke 38:1911 (ordinal analysis of functional outcome versus dichotomisation); Altman and Royston 2006 BMJ 332:1080 |
| OR-02 | Any outcome category with fewer than 10 observations | warning | Consider collapsing adjacent categories on substantive grounds. The module never collapses automatically and reports the sparse category as it is | WP-N1 spec; thresholds for a near-empty category are weakly identified (Agresti, Categorical Data Analysis 3e, ch. 8) |
| OR-03 | Ordinal route: a covariate whose likelihood-ratio test of a nominal effect has P below `--alpha`. Also fires, with a different message, when the assumption could not be assessed (neither `nominal_test` nor Brant available) | warning | Report the threshold-specific odds ratios (`<prefix>_ppo`) next to the common odds ratio and say which one answers the question. The drafted Results does both. If the partial model could not be fitted, the message says so | Peterson and Harrell 1990 Appl Stat 39:205; Brant 1990 Biometrics 46:1171; Christensen, `ordinal::nominal_test` |
| OR-04 | `--outcome-levels` missing on an ordinal outcome, or an observed value not named in it. Declared levels with no observations are dropped with a warning | refusal (`MS_INVALID_PARAMETER`) | Declare the order, lowest first. Check a dropped level is genuinely absent rather than mistyped | McCullagh 1980 JRSS B 42:109; WP-N1 spec |
| OR-05 | Largest absolute difference between the two engines' log odds ratios exceeds 1e-4 (clm versus MASS::polr; svyolr versus weighted clm point estimates). Quiet when no second engine is installed, and the message says so | warning | Inspect convergence; a difference this size usually points at a nearly separated or sparse category | WP-N1 spec; two-engine convention |
| OR-06 | Participants excluded for a missing outcome, exposure or covariate | warning | The count appears in Methods and in the table footnote. Consider whether missingness is plausibly random; see `missing-data` | suite convention (`missing_data_statement`) |
| OR-07 | A variable without a label | warning | Pass `--labels`. A tidied column name was used meanwhile | suite convention (compare SC-16) |
| OR-08 | Nominal outcome | info | The Methods states that effects are relative risk ratios against the reference category | Agresti 3e sec. 8.1 |
| OR-09 | Survey design declared | warning | The likelihood-ratio test of nominal effects is unweighted screening; threshold-specific estimates come from design-based cut-specific models; multinomial is not available | Lumley 2010; `survey::svyolr` documentation |
| OR-10 | Always | info | Default: predicted probabilities are conditional on mean/reference covariate values, not marginally standardised. With `--pred-standardize marginal` the row says they are marginally standardised (rule title changes accordingly) | WP-N1 spec |
| OR-11 | Model 2 not a subset of Model 3, or Model 1 not a subset of a later tier | refusal (`MS_INVALID_PARAMETER`) | Make the tiers nested | assoc-workflow convention |

### Rules that exist only when the matching option is used (WP-M1)

A default run lists OR-01..OR-11 only; these four are added to the report when asked for.

| Rule | Trigger | Severity | Required action | Source |
|---|---|---|---|---|
| OR-12 | `--pred-standardize marginal --pred-ci bootstrap`: fewer than 90% of the `--n-boot` refits converged (non-convergence, rank deficiency in the resample, or a singular Hessian). Passes, with the count, otherwise | warning; the interval is refused and point estimates are kept | Look for sparse outcome categories or sparse covariate levels; collapse them on substantive grounds or simplify the model | WP-M1 spec (the 90% floor); Efron and Tibshirani 1993 ch. 13; Muller and MacLehose 2014 Int J Epidemiol 43:962 |
| OR-13 | `--trend-test`: the primary tier's departure LRT has P below `--alpha` | warning | Report the level contrasts as primary; the per-level ratio is a summary only (the drafted Results says so) | WP-M1 spec; Agresti 3e ch. 8 |
| OR-14 | `--subgroups`: a stratum with an outcome category below 5 observations, a stratum whose model failed or had a single exposure value, or an interaction model that was rank deficient | warning | Treat the flagged stratum as unstable or not estimable; interaction P values are exploratory | WP-M1 spec; Benjamini and Hochberg 1995; Sun et al. 2014 CMAJ 186:E201 |
| OR-15 | `--sensitivity evalue` | info | States the ratio-to-risk-ratio conversion, the engine (EValue package or closed form) and the scope (primary-tier exposure contrasts); an E-value is not a test | VanderWeele and Ding 2017 Ann Intern Med 167:268 |

## Typed errors raised outside the QC family

| Code | When |
|---|---|
| `MS_INVALID_PARAMETER` | bad or unknown flag, repeated flag, missing `--outcome-levels`, undeclared outcome value, constant predictor, un-nested tiers; `--n-boot` without marginal bootstrap; `--trend-test` on a continuous or two-level exposure; non-numeric exposure levels without `--exposure-order`; a continuous `--subgroups` column; `--outcome-rare` without `--sensitivity evalue` |
| `MS_MISSING_COLUMNS` | a named column is not in the data |
| `MS_MISSING_PACKAGE` | `nnet` (nominal), `survey` (survey route), or both `ordinal` and `MASS` absent: refusal with no scientific artifact. `brant` absent: a typed note in `qc/<prefix>_diagnostics.csv`, the run continues |
| `MS_SURVEY_INCOMPLETE` | one or two of `--weights/--svy-strata/--svy-psu`, or NA in a design column |
| `MS_NOT_IMPLEMENTED` | multinomial outcome with a survey design; `--trend-test`/`--subgroups` with a survey design; a bootstrap interval for marginal probabilities with a survey design |
| `MS_RANK_DEFICIENT` | aliased covariate in the design matrix |
| `MS_MODEL_FAILED` | an engine did not converge cleanly |
| `MS_QC_BLOCKED` | OR-01 without `--force` |
