# DD-01..DD-13: trigger, severity, action, source

Every rule is evaluated on every run and written to `qc/<prefix>_qc.{csv,md}` with its status
(`pass`, `warn`, `fail`, `info`), its severity and its source. DD-01, DD-03 and DD-06 are blocking:
the run stops with only the QC record written, unless `--force` is given. DD-13 is recorded here;
its refusals (a treatment definition that does not hold, a cluster that splits a unit) happen in the
argument layer with a typed `MS_INVALID_PARAMETER`, before anything is fitted.

| Rule | Trigger | Severity | Required action | Source |
|---|---|---|---|---|
| DD-01 | `--event-study` with fewer than two periods before the first treatment | blocking (`MS_QC_BLOCKED`); `--force` runs without a lead test | Add earlier periods, or drop `--event-study` and say parallel trends could not be examined | WP-N5 spec; Roth 2022 AER Insights 4:305; Roth et al. 2023 J Econometrics 235:2218 |
| DD-02 | The joint test of the pre-treatment (lead) coefficients has P below `--alpha`; also fires, differently, when the test cannot be computed; reported as info when no `--event-study` was requested | warning | Do not give the estimate a causal reading; consider another comparison group or a sensitivity analysis. A non-rejection is weak evidence (low power) and the draft says so | Roth 2022; Kahn-Lang and Lang 2020 J Bus Econ Stat 38:613 |
| DD-03 | Staggered adoption (more than one treatment period) and no heterogeneity-robust estimator is available: the `did` package is missing, or the outcome is a count | blocking; typed `MS_MISSING_PACKAGE` when `did` is missing, `MS_QC_BLOCKED` for a count; `--force` runs two-way fixed effects alone | Install `did`; or accept a descriptive TWFE estimate that must not be read causally | Goodman-Bacon 2021 J Econometrics 225:254; Callaway and Sant'Anna 2021 J Econometrics 225:200; de Chaisemartin and D'Haultfoeuille 2020 AER 110:2964; Sun and Abraham 2021 J Econometrics 225:175 |
| DD-04 | Fewer than 20 clusters | warning | Report the wild cluster bootstrap P (computed automatically) beside the Wald P and use the larger | Bertrand, Duflo and Mullainathan 2004 QJE 119:249; Cameron, Gelbach and Miller 2008; Cameron and Miller 2015 J Hum Resour 50:317 |
| DD-05 | Some unit is missing at least one period | warning | State who is missing when; attrition related to treatment biases the estimate | Callaway and Sant'Anna 2021 |
| DD-06 | Fewer than two treated units, or (non-staggered) fewer than two never-treated comparison units | blocking; `--force` records the override | Add units; with one treated unit consider a synthetic-control or case-study design (not implemented) | Conley and Taber 2011 Rev Econ Stat 93:113 |
| DD-07 | Always; warns when a binary outcome is rare (under 5 percent) or nearly universal (over 95 percent) | info (warning for the rare case) | Read the scale: mean difference, risk difference (LPM), ratio of odds ratios or ratio of rate ratios. For a rare binary outcome lean on the logistic secondary estimate | Angrist and Pischke 2009; Ai and Norton 2003 Econ Lett 80:123; Wooldridge 2023 Econometrics J 26:C31 |
| DD-08 | Rows excluded for a missing outcome, unit, time, treatment, weight, offset or cluster value | warning | The count is in Methods; missing rows can unbalance the panel (DD-05) | suite convention (`missing_data_statement`) |
| DD-09 | `--weights` given | warning | State that the sampling design was not fully modelled; use `survey-design` for a design-based analysis | Solon, Haider and Wooldridge 2015 J Hum Resour 50:301 |
| DD-10 | A placebo estimate (`--placebo-time`, `--placebo-outcome`) has P below `--alpha`; info when none was requested | warning | Do not interpret the main estimate causally until the placebo is explained | Roth et al. 2023 |
| DD-11 | Several rows share a unit and a period | info | Standard errors are clustered at the unit; the Callaway-Sant'Anna route uses cell means | Bertrand et al. 2004 |
| DD-12 | The outcome, time or placebo-outcome column has no label | warning | Pass `--labels` so no raw column name reaches a reader | suite convention (compare OR-07) |
| DD-13 | Always recorded; refusals for a `--post` that varies within a period, a `--treated` that switches within a unit, a treatment time outside the observed periods, a unit in several clusters | refusal (`MS_INVALID_PARAMETER`) | Fix the treatment definition; clusters must contain whole units | Roth et al. 2023 |
