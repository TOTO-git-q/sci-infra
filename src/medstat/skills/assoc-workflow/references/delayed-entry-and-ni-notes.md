# Delayed entry and non-inferiority / equivalence: method notes and rulings

Work package WP-N10. This file records what the engine does and why, and every ruling the
work-package spec left open. Sources are named by author, journal and year; none is quoted.

## 1. Delayed entry (`--entry-time`)

**What it fits.** `survival::Surv(entry, time, event)` in place of `Surv(time, event)`, for every
Cox fit of the run (Model 1/2/3, quantile groups, the group-median trend term, subgroup strata, the
two nested fits of each joint interaction test, `--period-interaction`, the `trim_1_99` and
`unweighted` refits). The survey route is `survey::svycoxph` on the same counting-process `Surv`,
using the single design built once from the full data (`safe_domain()`, never filter-then-redesign).

**Why.** With late entry, a participant must not contribute to risk sets before the age or date at
which they entered observation. Ignoring entry treats the time before entry as at-risk time that
was never observed, which biases hazard ratios (Cain et al., Am J Epidemiol 2011, on left
truncation; Korn, Graubard and Midthune, Am J Epidemiol 1997, and Thiebaut and Benichou, Stat Med
2004, on age as the time scale). The counting-process form is the standard way to express it
(Therneau and Grambsch, Modeling Survival Data, 2000).

**One builder.** The inline `sprintf("survival::Surv(%s, %s) ~ %s")` appeared in five places
(`assoc_fit()` twice, `interaction_joint_test()` three formulas). They now all call
`.ac_surv_lhs(time_var, outcome_var)`. The entry column rides as the attribute `"entry"` of
`time_var`, attached once by `run_assoc.R` (`.ac_with_entry()`), so it reaches every function that
already receives `time_var` without any signature change. Without `--entry-time` the formula text is
character for character what it was, so no legacy fit moves (verified by the freeze diff).

**Routes that cannot carry it** refuse rather than drop it: `--with-rcs` (`MS_NOT_IMPLEMENTED`,
rcs-analysis has no entry option) and any non-Cox model (`MS_INVALID_PARAMETER`). `--offset` and
`--cluster` already refuse Cox.

**Validation.** `entry < time` and `entry >= 0` on every row with both values present
(`MS_INVALID_TIME`); both columns must be numeric. Missing entry joins the complete-case set (the
entry column is part of `needed_vars` and of the missing-data statement).

**AW-47** counts, on the analysis set, rows with `entry < t1 <= time` where `t1` is the earliest
event time. Threshold 10 follows the spec; it is a warning, not a validity limit.

**Proportional-hazards test (AW-46).** `cox.zph()` on a counting-process fit works unchanged; under
a survey design the existing "not assessed" row still applies.

## 2. Non-inferiority and equivalence (`--ni-margin`, `--equivalence-margin`)

**No new estimator.** The coefficient and covariance are the Model 3 fit's (`mp$fits$model3`,
read through `.ac_coef_vcov()`), with the same reference distribution as `term_rows_from_fit()`:
design-df t under a survey design, residual-df t for an unweighted Gaussian/quasi fit, otherwise the
normal. A run with and without a margin therefore has byte-identical Model 1-3 tables (asserted).

**Scale.** log(estimate) for HR/OR/IRR, the raw coefficient for a mean difference. The margin is
given on the natural scale and compared on the analysis scale.

**Interval.** The two-sided `(1 - 2 alpha)` CI (90% at alpha 0.05), because a one-sided test at
level alpha corresponds to that interval, which is the convention for non-inferiority and
equivalence (ICH E10; Piaggio et al., JAMA 2012, the CONSORT extension; Schuirmann, J
Pharmacokinet Biopharm 1987, for TOST). The level is printed in Methods, Results, the table and
its footnote, and it follows `--alpha` (alpha 0.10 gives 80%).

**Tests.**

| Question | Null hypothesis | P |
|---|---|---|
| NI, higher-is-worse | theta >= m | `pt-or-pnorm((b - m) / se)` |
| NI, lower-is-worse | theta <= m | `1 - pt-or-pnorm((b - m) / se)` |
| Equivalence (TOST) | theta <= -m or theta >= +m | max of the two one-sided P values |

For equivalence on a ratio scale the bounds are `1/M` and `M` (symmetric on the log scale).

**Verdict from the interval limits, P values reported alongside.** NI is demonstrated when the
decision interval excludes the margin (upper limit below M for higher-is-worse; lower limit above M
for lower-is-worse). This is equivalent to the one-sided P below alpha except at an exact tie.

## 3. Rulings the spec left open

1. **QC ids.** The spec names AW-18 (thin risk set) and AW-19 (margin rationale). AW-18..AW-26 are the
   rate route and AW-27..AW-46 the cluster and default-path rules, in shipped code and tests. Reusing
   the ids would have corrupted existing rows, so the new rules are **AW-47** and **AW-48**.
2. **NI verdict precedence.** The spec gives three verdicts without ordering them for the case
   where the interval lies below the margin but also excludes the null on the harmful side (a real
   excess that is smaller than the margin). Ruling: "non-inferiority was demonstrated" wins, and the
   Results sentence adds that the interval also excluded the null on the harmful side. "Inferior" is
   reported only when non-inferiority is not demonstrated.
3. **"Inferior" uses the same (1 - 2 alpha) interval** as the NI decision, not the 95% interval, so
   one interval drives the whole paragraph.
4. **Equivalence verdicts.** The spec only requires TOST with P = max. Added: "not equivalent" when
   the whole interval lies beyond a bound, "inconclusive" otherwise.
5. **`--margin-rationale` applies to `--equivalence-margin` as well** (AW-48 blocks in both cases).
6. **Margin sign rules.** A NI margin on the wrong side of the null is refused (`MS_INVALID_PARAMETER`)
   instead of silently flipped, because the verdict direction depends on it. For a lower-is-worse
   difference the margin is negative; for a lower-is-worse ratio it is in (0, 1).
7. **Both margins together are refused.** One-sided and two-sided questions are not combined.
8. **`--time-unit` / `--time-scale-label` without `--entry-time` are refused**, not ignored.
9. **Entry is not folded into `model_spec_hash`.** The hash exists to prove figure and tables share a
   covariate set and N; entry is common to the whole run.
10. **Exposure term is per one unit.** For a treatment contrast the exposure should be coded 0/1;
    for a continuous exposure the margin applies per one unit. The text says "per one-unit increment".
