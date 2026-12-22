# Method notes -- nested-model incremental discrimination (`--compare-nested`)

Statistical rulings behind `scripts/cpm_nested.R`, with the reason for each. The ten-step pipeline's
own rulings are in `troubleshooting.md` and the P2 report; this file covers only the nested route.

## 1. What is computed

For one binary outcome, per comparison (base set x subset):

1. Complete cases on outcome + base set + added terms (+ the subset condition). Both logistic models are
   fitted on that one data frame; row identity is asserted (`MS_NESTED_ROW_MISMATCH`, `CPM-14`).
2. AUC of each model's fitted probabilities (`pROC::roc`, `levels = c(0, 1)`, `direction = "<"`), with
   DeLong variances. CI = AUC +/- z x sqrt(var) (z = `qnorm(1 - alpha/2)`), **unbounded Wald**, not
   clipped to [0, 1] -- this is what the request's hand-written `dauc()` did and what the replay
   matches; near 1.0 an upper limit above 1 is possible and is shown as computed.
3. Delta AUC = AUC(extended) - AUC(base), SE = sqrt(var0 + var1 - 2 cov) from the DeLong covariance of the
   two correlated AUCs (`pROC::var`, `pROC::cov`, `method = "delong"`); CI = delta +/- z SE.
4. Paired DeLong P = `pROC::roc.test(r1, r0, method = "delong", paired = TRUE)$p.value` (equals the
   z-test on delta/SE).
5. Nested LRT = deviance difference from `anova(m0, m1, test = "Chisq")`; df from the same table. A
   comparison in which the added terms add no estimable parameter (aliased with the base set, or constant
   in a subset) is refused (`MS_INVALID_PARAMETER`).

Cross-check in the smoke test: an independent placement-value DeLong implementation reproduces both
AUCs, the delta AUC, its CI and the P to 1e-6, and pROC's P to a relative 1e-6.

Replay evidence (GT103, D5 cohort, 19 rows of the request's `discrimination.csv`): AUCs and delta AUC
with CI agree to <= 3e-6 absolute (glm fitted values on categorical covariates differ at the
convergence-tolerance level between factor-level orderings, which re-breaks ties); LRT chi-square agrees
to 4e-12, df identical.

## 2. Wording gate: why 0.02 (and why it is not a validated threshold)

The draft calls a gain "improved discrimination" only when **delta AUC >= 0.02 and its CI excludes 0**
(`CPM_NESTED_DELTA_IMPROVED`); a CI that excludes 0 with delta below 0.01 is "statistically detectable
but clinically negligible" (`CPM_NESTED_DELTA_NEGLIGIBLE`, `CPM-15`); 0.01 to 0.02 is "small, below the
pre-specified threshold".

- **Source of the numbers.** 0.02 / 0.01 are the owner's pre-specified conventions for this route (work
  package WP-M2, 2026-10-04), chosen so that large-N, clinically trivial increments cannot be sold as
  improvement. They are **not** a published minimum clinically important AUC difference; no such universal
  value exists. The literature argument for not letting a P value decide the wording is that a
  statistically significant AUC increment is easy to obtain at large N and is a coarse, insensitive
  summary of added value: Cook 2007 (Circulation 115:928, PMID 17309939), Pencina 2008 (Stat Med
  27:157, PMID 17569110).
- Users who pre-specify a different threshold can change the two constants at the top of
  `cpm_nested.R`; the number must be fixed before looking at results and reported in Methods.
  The Methods text always states the 0.02 rule it applied.
- A negative delta whose CI is entirely below 0 is "lower" (an apparent AUC can fall when added terms are
  noise in a finite sample); it is reported plainly, never as an improvement.

## 3. The LRT is the test; the paired DeLong P is descriptive

For nested models whose coefficients are estimated in the same data, the DeLong test of the AUC difference
is not a valid test of the added term (null distribution is wrong; typically conservative): Demler,
Pencina, D'Agostino 2012 (Stat Med 31:2577, PMID 22415937). The route still reports it because the request
and many journals expect the pair (delta AUC with CI, DeLong P), and labels it descriptive (`CPM-20`, the
effect-table `test_name`, the table footnote). The likelihood-ratio test is the test of whether the added
terms are associated with the outcome. The CI of delta AUC is likewise a description of the apparent
increment, not a calibrated inferential interval.

## 4. Apparent performance only

No optimism correction (bootstrap, cross-validation) and no NRI/IDI: the request pre-specified apparent AUC
only, and NRI/IDI have their own validity problems for nested models (Pencina 2008 introduced them;
Demler 2012 discusses the nested-model problems). The draft, the table footnote and `CPM-20` all say so.
Use the main cpm-pipeline route (bootstrap-corrected C) when optimism matters.

## 5. Other rulings

- **Complete cases are per comparison**, not global: each base set + added terms + subset is its own
  complete-case set (matches the request's `dauc()`); the n differs between comparisons only when a
  covariate has missing values. The comparison table shows n and events per row.
- **Subsets.** `--subset-var/--subset-levels` adds one comparison per level in addition to the full cohort.
  A union of levels (for example "function recorded" = two of three categories) is expressed by deriving
  a 0/1 column upstream and subsetting on its level 1. Unused factor levels are dropped after subsetting.
- **`--factor-vars`.** Integer-coded categorical columns are not auto-detected anywhere in this module
  (SKILL.md limitation); character columns become factors automatically.
- **No multiplicity adjustment** across comparisons (house rule: FDR/Bonferroni default off); the Methods
  text says so. The comparisons are pre-specified nested contrasts, not a search.
- **EPV (`CPM-17`).** min(events, non-events) per estimated parameter of the extended model, threshold 10:
  a disclosure rule of thumb, not a prohibition.
- **Effect-table rows.** AUC rows use `effect_type = "c_index"`; the delta-AUC and LRT rows use `"other"`
  (not in `EFFECT_TYPE_VOCAB`; accepted as a soft vocabulary warning, which `validate_effect_table()` only
  returns and the route does not surface -- the same situation as the `oe_ratio` row of the main route).
- **DeLong 1988 (Biometrics 44:837, PMID 3203132)** is the covariance estimator; Sun and Xu 2014 is the
  fast algorithm pROC and the smoke-test hand check use.

PMIDs above were verified against PubMed on 2026-10-04 (3203132, 22415937, 17569110, 17309939).
