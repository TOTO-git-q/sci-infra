# QC guardrails ME-01..ME-23

Source: `research/phase2/P2-meta-engine.md` sec 13.5. Produced by `build_qc()` in
`scripts/meta_report.R`, written to `qc/warnings.md` on every run (all 23 codes listed,
PASS or triggered). Only ME-20 and ME-21 withhold the draft; every other code still produces
a full draft, with a caveat sentence forced into the Results text at the codes marked
"forced insert" below.

| Code | Severity | Blocks draft | Trigger | Forced insert |
|---|---|---|---|---|
| ME-01 | medium | no | `k.all > k` (studies contributed no information, e.g. double-zero for a ratio measure) | no |
| ME-02 | medium | no | Overall event rate < 1% | yes -- Peto sensitivity sentence |
| ME-03 | low | no | k < 5 | yes -- prediction-interval-withheld sentence |
| ME-04 | low | no | k < 10 and a bias test was requested | yes -- funnel-only, tests-skipped sentence |
| ME-05 | high | no | Pre-specified bias test disagrees with any other test at alpha=0.05 | yes -- consistency caveat |
| ME-06 | high | no | Trim-and-fill ran and I2 > 50% | yes -- Terrin 2003 caveat (PMID 12820277) |
| ME-07 | high | no | Any meta-regression covariate has k / n_covariates < 10 | yes -- hypothesis-generating caveat |
| ME-08 | medium | no | Any subgroup has k < 4 (AHRQ minimum) | yes -- low-power caveat |
| ME-09 | medium | no | Classic (Wald) and Hartung-Knapp CIs disagree on excluding the null | no (both reported in sensitivity table) |
| ME-10 | high | no | REML/PM/DL tau2 estimators disagree on statistical significance | yes -- three-estimator caveat |
| ME-11 | info | no | Always recorded when a metafor cross-check is available | no (goes to qc/cross_check.md only) |
| ME-12 | info | no | `--design single-arm` (Cochrane I2 bands do not apply to proportions) | no |
| ME-13 | high | no | >=1/3 of single-arm studies at the 0/1 boundary, OR the pooled CI spans >0.9 of (0,1) | yes -- REPLACES the standard Results sentence |
| ME-14 | high | no | Egger/funnel/trim-fill requested on a single-arm pool | yes -- fixed refusal sentence, no figure/table produced |
| ME-15 | info | no | `method = "GLMM"` | no (drives forest rightcols= and the Methods variant) |
| ME-16 | high | no | Leave-one-out max relative change > 20% | yes -- single-study-dependence sentence |
| ME-17 | medium | no | Any study's log-scale CI is asymmetric by > 0.01 (generic input) | no (listed in qc/, not auto-dropped) |
| ME-18 | high | **yes** | Invalid input row: negative count, event>n, sd<=0, ci_low>ci_high, n<=0 | n/a -- MS_INVALID_INPUT stops the run |
| ME-19 | high | no | k = 1 (no pooling, single-study estimate shown) or 2<=k<5 | yes -- k-small caveat |
| ME-20 | high | **yes** | A number in a table/figure/draft disagrees with results.json | n/a -- draft withheld |
| ME-21 | high | **yes** | Primary model failed to converge / errored | n/a -- draft withheld |
| ME-22 | medium | no | A `--labels` entry is missing for a name that reached the output, or no `--rob-column` supplied | no (rob_column absence is the one label case treated as a soft degrade, not MS_MISSING_LABEL, per P2 sec 1.3) |
| ME-23 | medium | no | `--input generic` with `--ci-level-input` other than 0.95 (the study CIs were declared 90%/99%/...; each SE was derived with that level's critical value, not 3.92) | no (qc/ only; the converting divisor is stated in the message) |

Every other missing label (outcome/group_e/group_c/exposure/covariate) is a hard
`MS_MISSING_LABEL` stop at the point of use (`.me_label()` in `scripts/meta_core.R`), not an
ME-22 warning -- ME-22 only fires for the one case the spec designs as a soft degrade
(risk-of-bias tool name) plus a defensive catch-all for any other label gap this module's own
code might otherwise miss.
