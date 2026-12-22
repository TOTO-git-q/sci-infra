# Reporting templates

`scripts/its_report.R` builds Methods/Results/Limitations/figure-legend prose from the SAME
`ctx` list `run_its.R` assembles from the one fitted model's own numbers (never a second
computation of the same quantity). This file documents the content each section carries; the
exact wording is in `its_report.R`'s `build_methods_draft()`/`build_results_draft()`/
`build_limitations_draft()`/`figure_legend_counterfactual()`.

Note on notation: `time`/`level`/`slope` appear in the Methods paragraph AS THE MODEL'S OWN
NOTATION (`outcome = b0 + b1*time + b2*level + b3*slope`) because Bernal 2017's tutorial defines
the model that way and a reader needs the equation to make sense of `b1`/`b2`/`b3`. This is not a
raw-column-name leak (MUST-19's ban is on the user's actual CSV header text, e.g. `admissions`,
`stdpop` -- see `qc-guardrails.md`'s "deliberate deviation" note); the smoke test's own S-07
distinguishes the two by using CSV column names that share no vocabulary with `time`/`level`/
`slope` or with any plausible `--*-label` value.

## Methods

1. Design sentence: intervention label/date, outcome label, n total/pre/post.
2. Model sentence: the `outcome = b0 + b1*time + b2*level + b3*slope` equation, with `time`
   defined as the sequential counter, `level` as the post-intervention indicator, `slope` as
   time-since-intervention; whether the impact model was pre-specified (IT-06); the seasonality
   sentence (harmonic/dummies/none, branch on `--seasonality`); a fixed autocorrelation-diagnostic
   sentence (DW + Breusch-Godfrey + ACF/PACF, always present); the SE-method sentence (which route
   is primary, HAC lag and its source); the software statement (packages + alpha).
3. Count/rate branch only: an additional paragraph naming the offset, the rate multiplier, the
   measured dispersion, and the quasi-Poisson/negative-binomial handling.
4. A fixed single-site/uncontrolled-design sentence, citing M2 (PMID 29885427): the interruption
   date was pre-specified, never chosen by inspecting the outcome series.

## Results

1. Continuous: pre-trend/level-change/slope-change as `beta (95% CI; P)` triplets.
   Count/rate: same three quantities as rate ratios.
2. One sentence per `--horizons` entry: fitted vs counterfactual value, absolute difference (with
   CI and P), relative difference (%, with an approximate CI -- see the note below).
3. A fixed autocorrelation-agreement sentence (DW statistic/P, estimated rho, whether level/slope
   changes were "materially unchanged" or "sensitive" across SE routes); on the count/rate branch
   this sentence explicitly states that Prais-Winsten/GLS are not applicable rather than claiming
   agreement across methods that were never fit.
4. IT-10's mandatory disagreement sentence, forced in when HAC and GLS disagree on significance.

### A note on the relative-difference CI (documented approximation)

The spec's own worked example (sec 5.2) reports a relative difference with a CI but does not spell
out its exact construction for the continuous branch. On the ratio (count/rate) branch, the
relative difference IS the rate ratio minus 1, so its CI is exact (delta method on the log scale).
On the continuous branch there is no natural ratio scale; this module approximates the relative
difference's CI by dividing the (linear, exact) absolute-difference CI bounds by the point
counterfactual value, treating the counterfactual as fixed. This is a standard delta-method
simplification, not a second independent estimate -- see `run_its.R`'s horizon-loop comment.

## Limitations

Always: the single-site/uncontrolled-design sentence (citing M3, PMID 29982445).
Conditionally forced in (each gated on its own IT-xx flag, per the spec's sec 9.5):

- IT-03 triggered: a limited-power caveat naming the actual pre/post point counts.
- IT-18 triggered: the lag-sensitivity caveat, naming the a priori lag used as primary.
- IT-14 triggered: the residual-autocorrelation-after-seasonality caveat (points to ARIMA, M18).
- IT-16 triggered: the horizon-extrapolation caveat.

## Figure 1 legend

Names the outcome/date range, states that points are not joined, names the solid/dashed line
convention, the CI level, the intervention date and label, the washout clause (only when
`--washout > 0`), the seasonality/SE-method short phrases, and the counterfactual band width at
the first and last requested horizon (MUST-14).

## Table footnotes (verbatim, `declare_template()`-registered)

- **Table 2** (`its.table2_footnote`): states the family, n, SE method, and the level-coding
  convention ("the intervention is coded as taking effect in the first {time_unit} after
  {date}").
- **Table 4** (`its.table4_footnote`): explains why OLS and HAC share point estimates while
  Prais-Winsten/GLS do not, and names which row is primary.
- **Table 7** (`its.table7_footnote`): the mandatory placebo-interpretation caveat -- placebo
  dates are placed pre-intervention only, and a placebo date AFTER the true date would inflate its
  own apparent effect, so "not significant" is not itself validating evidence.
