# Troubleshooting - measured failure modes and the evidence behind each hard rule

Everything here was observed on this machine, running the packages this module wraps. Where a
number appears it was produced by a run, not recalled.

---

## The engine stopped. What each error code means

| Code | What happened | What to do |
|---|---|---|
| `MS_INVALID_PARAMETER: ... --a0 and --a1 are required` | continuous exposure, no contrast | pick one of the three offered in the message; see "the proportion mediated depends on the contrast" below |
| `MS_MEDIATION_NO_WEIGHTS_SUPPORT` | weights declared, closed-form engine | choose `--engine mediation` or `--unweighted-primary`; the message spells out what each gives you |
| `MS_MODEL_DIVERGED` | a weighted fit produced an implausible coefficient | almost always raw sampling weights reaching a binomial model; see "the weight-scale disaster" |
| `MS_MEDIATION_ENGINE_MISMATCH` | the internal re-computation disagreed | the specification differs between the two computations - check `--m-cde` and the covariate conditioning values; also raised when `--engine mediation` is asked for a time-to-event outcome |
| `MS_INSUFFICIENT_DATA` | fewer than 30 complete cases, or a stratum below `--min-stratum-n` | a stratum that cannot be fitted is an error on purpose - see "a stratified table that is not stratified" |
| `MS_MEDIATION_STRATUM_IDENTICAL` | every stratum returned the same estimate | the stratification did not take effect; the engine refuses to write a table that is a copy of the overall result |
| `MS_BLANK_STRING_LEVEL` | a column contains `""` | that is a missing-value encoding, not a category; recode to `NA` and re-run |
| `MS_MISSING_PACKAGE: ... CMAverse` | the second implementation is absent | it is **not on CRAN**: `remotes::install_github("BS1125/CMAverse", upgrade="never", build_vignettes=FALSE)`. `install.packages("CMAverse")` fails silently. |

---

## The exp() trap

The closed-form estimator returns seven quantities. Six are on the log scale; the seventh, the
proportion mediated, is **already a proportion**.

```
        cde      pnde      tnie      tnde      pnie        te        pm
   0.3779298 0.3507372 0.1848581 0.3158852 0.2197101 0.5355953 0.4070079
```

Exponentiating the whole vector turns a proportion mediated of 0.502 into **1.652** - a number
that reads exactly like a plausible hazard ratio and will not look wrong in a table. This module
exponentiates the first six only and passes the seventh through untouched, and the smoke test
asserts both halves of that on real output.

If you are working with this estimator by hand:

```r
ratio_rows <- exp(coef(fit)[c("cde", "pnde", "tnie", "tnde", "pnie", "te")])
pm         <- coef(fit)[["pm"]]      # never exp()
```

---

## The proportion mediated explodes near the null

Sliding only the direct-effect coefficient so the total effect passes through zero, everything
else fixed:

| direct coefficient | total effect | direct effect | indirect effect | proportion mediated |
|---:|---:|---:|---:|---:|
| -0.60 | **-0.00961** | -0.57737 | +0.56776 | **-5904.9%** |
| -0.56 | +0.03039 | -0.53737 | +0.56776 | **+1868.5%** |
| -0.55 | +0.04039 | -0.52737 | +0.56776 | +1405.9% |
| -0.50 | +0.09039 | -0.47737 | +0.56776 | +628.2% |
| 0.00 | +0.59039 | +0.02263 | +0.56776 | +96.2% |

At the -0.55 row the interval on the proportion mediated is (-574%, +3386%). The estimating
package emits **no warning at any point in this table**.

The engine withholds the proportion mediated whenever the total effect's interval crosses the
null, writes `NR` in the cell with the reason in the footnote, and reports the direct and
indirect effects in full. That is an accepted practice, not a refusal to compute: the direct and
indirect effects remain interpretable when their ratio does not.

---

## The proportion mediated depends on how big a contrast you decompose

Continuous exposure, one dataset, one model:

| Contrast | With interaction | Without interaction |
|---|---:|---:|
| per unit (0 to 1) | **34.5%** | **39.2%** |
| mean +/- SD/2 | 48.7% | 48.0% |
| interquartile | 52.5% | 51.4% |
| 20 to 35 | **71.2%** | **68.2%** |

Note the last column: switching the interaction off does not remove the dependence. It is a
property of decomposing a ratio, not an artefact of the interaction term. A per-unit contrast on
a variable like BMI - which is what the estimator's natural default would give you - produces a
total effect of 1.15 and a proportion mediated of 34%, neither of which means anything
substantively.

This is why `--a0`/`--a1` are mandatory for a continuous exposure, why the contrast appears in
every table footnote, and why it is part of the specification hash.

---

## The second package's closed form is wrong for a continuous exposure with an interaction term

**This is not in the spec report**, whose two-package agreement experiment used a binary exposure.
It was found while building this module, and the engine works around it.

Same data, same specification, two implementations of the same published closed-form
decomposition:

| Configuration | Agreement |
|---|---|
| binary exposure, interaction on | exact (relative difference 0) |
| binary exposure, interaction off | exact |
| continuous exposure, interaction off | exact |
| **continuous exposure, interaction on** | **disagree** |

In the failing configuration:

| Quantity | Implementation A | Implementation B | relative difference |
|---|---:|---:|---:|
| controlled direct effect | 1.33443927 | 1.33443927 | 1.7e-16 |
| pure natural direct effect | **1.48298681** | **1.21605365** | **0.180** |
| total natural indirect effect | 1.85012898 | 1.85012898 | 2.4e-16 |
| total natural direct effect | **1.70648661** | **1.39932416** | **0.180** |
| pure natural indirect effect | 1.60781623 | 1.60781623 | 0 |
| total effect | **2.74371687** | **2.24985610** | **0.180** |
| proportion mediated | **0.72301305** | **0.82713718** | 0.144 |

The controlled direct effect and both indirect effects agree exactly; the two direct effects and
the total effect are off by the same constant factor on the log scale, which is the signature of
one missing additive term.

**Two independent arbitrations put implementation A on the correct side.**

1. The Valeri-VanderWeele expression written out by hand from the published formula -

   ```
   log OR_PNDE = [theta1 + theta3*(beta0 + beta1*a0 + beta2'c + theta2*sigma^2)]*(a1 - a0)
                 + 0.5*theta3^2*sigma^2*(a1^2 - a0^2)
   ```

   - reproduces implementation A to eight significant figures (1.48298681).

2. Implementation B's **own** simulation-based estimator, which uses no closed form at all,
   returns 1.48983 / 1.70743 / 2.74028 with a proportion mediated of 0.719 - implementation A's
   answer, not its own closed form's.

**What the engine does.** The internal re-computation picks its comparator by configuration:

| Configuration | Comparator | Tolerance |
|---|---|---|
| binary exposure, or no interaction term | the second software implementation's closed form | 0.1% |
| continuous exposure + interaction, linear mediator model | an independent re-derivation of the same closed-form expression, computed from the fitted models | 1e-6 |
| continuous exposure + interaction, logistic mediator model | the simulation-based estimator | 10% |

The comparator used is named in `provenance/*_engine_crosscheck.csv` and in the Methods sentence,
so the claim in the draft always matches the check that ran. The check is never skipped.

**If you are doing this by hand**, avoid the second package's `estimation = "paramfunc"` route
whenever your exposure is continuous and you have an interaction term. Its
`estimation = "imputation"` route is fine.

---

## Why the simulation-based comparator has a 10% tolerance

It is not simulation noise. For a ratio-scale outcome model the closed form uses the rare-outcome
approximation and the simulation-based estimator does not, so the two differ **systematically**
by an amount that grows with the outcome frequency. Measured on the same specification:

| Outcome prevalence | Largest disagreement |
|---:|---:|
| 0.5% | 0.7% |
| 7.3% | 4.0% |

That gap is itself informative - it is a direct measurement of how much the rare-outcome
approximation is costing you. The tolerance is wide enough to absorb it and far narrower than a
mis-specified contrast, which moves estimates by tens of percent.

---

## The weight-scale disaster

Raw NHANES-magnitude weights (mean around 4000) handed to a binomial model are read as **trial
counts**: a 0/1 outcome with a weight of 4000 says "4000 trials, all successes", which is
complete separation, and the fit diverges.

```
           (Intercept)             A             M            C1           A:M
survey     -1.414508e+00  4.502510e-01  5.247870e-01  2.993460e-01 -2.07020e-02
raw weights -1.110884e+15  1.998568e+15  4.822179e+14  2.630239e+14 -3.15896e+13
rescaled   -1.414508e+00  4.502510e-01  5.247870e-01  2.993460e-01 -2.07020e-02
```

The mediation estimates computed from the diverged fit are the danger, not the fit itself:

| Fit | Total effect | Proportion mediated |
|---|---:|---:|
| survey-weighted (correct) | 0.15645 | 0.44254 |
| raw weights | 0.03127 | **0.12996** |
| rescaled to mean 1 | 0.15626 | 0.44238 |
| unweighted | 0.14882 | 0.43362 |

Plausible magnitude, correct sign, completely wrong - and produced without complaint. The engine
rescales to a mean of 1 (which reproduces the survey-weighted coefficients to every printed
digit), records the before/after scale in `provenance/`, and stops if any coefficient exceeds a
plausible magnitude.

**What weighting can and cannot buy you here.** Even on the weighted route the weights enter the
two regression models only; the marginalisation over the covariate distribution is unweighted.
The result is a weighted-regression estimate, not a design-consistent one, and the standard errors
do not carry the stratified, clustered design. The Methods draft says exactly that, and the word
"nationally representative" never appears.

---

## Survey subpopulation: the design is built on all rows, the complete cases are a domain

Building the design on the complete-case rows (filter, then `svydesign()`) removes the PSUs and
strata of every excluded row from the variance. Measured on a 5-stratum x 3-PSU fixture in which
one PSU lost every mediator value: the exposure-mediator SE was 0.0584 from the filtered design
against 0.0577 from the full design restricted with `subset()`, and the total-effect interval
(0.642, 0.995) against (0.635, 1.002). When a stratum is left with one PSU of data the filtered
design stops with a lonely-PSU error while the domain analysis runs. The point estimates do not
move; only the design-based variances do. When no PSU loses all of its rows the two constructions
coincide exactly (the module's outputs were byte-identical on such data).

What the module does: the design is built once on every sampled row; the weight of the analysis
rows is the mean-1 normalised weight (ruling P1 sec 5.2, unchanged) and the other rows keep their
sampling weight (they add nothing to the domain estimating equations, so their weight value moves
no estimate, but their PSU and stratum stay on the books); the analysis set is then reached with
`subset()`. The suite-wide lonely-PSU setting of `_shared/scripts/survey_design.R` ("adjust") is
applied around the survey-weighted fits. A row whose own weight, stratum or PSU is missing cannot
be placed in a design and is left out; the run prints the count. The row-level nonparametric
bootstrap (`--boot true`) is refused under a strata + PSU design, since resampling would have to
draw PSUs within strata (Rao and Wu, 1988).

The AGReMA path table follows the same rule. Until this was fixed only the exposure-mediator row
used the weights or the design; the mediator-outcome, direct-effect and interaction rows came from
a plain unweighted regression. Measured on the same fixture (continuous outcome, design route):
mediator-outcome estimate/SE 0.7661/0.0414 (unweighted) against 0.7466/0.0685 from the
survey-weighted fit on the domain design, and exposure-to-outcome (adjusted for mediator)
0.3774/0.0890 against 0.3870/0.1084. The weights-only route uses the same weighted fit as the
exposure-mediator row; the unweighted route is unchanged. Weighted binomial and Poisson outcome
fits use the quasi families so the weights are never read as counts.

Sources (checked against the publisher / indexing pages; none of these is a PubMed-indexed item):
West BT, Berglund P, Heeringa SG. A closer examination of subpopulation analysis of complex-sample
survey data. Stata Journal 2008;8(4):520-531. Lumley T. Complex Surveys: A Guide to Analysis Using
R. Wiley; 2010 (ISBN 978-0-470-28430-8). Heeringa SG, West BT, Berglund PA. Applied Survey Data
Analysis, 2nd ed. Chapman and Hall/CRC; 2017. Rao JNK, Wu CFJ. Resampling inference with complex
survey data. J Am Stat Assoc 1988;83(401):231-241.

## Two frameworks, two proportions mediated

Same data, same covariates, same interaction setting:

| Framework | Proportion mediated |
|---|---:|
| counterfactual regression (excess relative risk scale) | **0.6356** |
| marginalised (risk-difference scale) | **0.3936** |

A factor of 1.62, and neither is wrong. If a paper's table comes from one and its abstract
percentage from the other, nothing in the output will reveal it. The engine fixes the framework
once per run and writes the scale into every footnote.

Name correspondence, verified numerically:

| Marginalised | Counterfactual regression |
|---|---|
| ACME (control) | pure natural indirect effect |
| ACME (treated) | total natural indirect effect |
| ADE (control) | pure natural direct effect |
| ADE (treated) | total natural direct effect |
| ACME / ADE (average) | *no corresponding estimand* |

---

## "bootstrap" in Methods when nothing was bootstrapped

The most widely used mediation package defaults to `boot = FALSE`, which is a **quasi-Bayesian
Monte Carlo approximation**, not a bootstrap - its own printed output is headed "Quasi-Bayesian
Confidence Intervals". Methods sections that say "with 1000 bootstrap resamples" while the code
says `boot = FALSE` are common and are simply inaccurate. The drafted Methods here names whatever
actually ran, read off the fitted object.

Rough costs measured at n = 3000, single-threaded:

| Route | Time |
|---|---:|
| closed form with delta-method standard errors | 0.09 s |
| simulation-based, 50 bootstrap resamples | 1.7 s |
| simulation-based, 200 resamples | 5.8 s |
| quasi-Bayesian Monte Carlo, 1000 simulations | 8.2 s |
| nonparametric bootstrap, 1000 resamples | 18.2 s |

Bootstrap cost scales roughly linearly in resamples, in n, and in the number of mediators. Five
candidate mediators x three model tiers x 1000 resamples on an NHANES-sized file is tens of
minutes to an hour. The default here is the closed form for that reason.

---

## Mediator-specific proportions are not additive

| Analysis | Indirect effect | Total effect | Proportion mediated |
|---|---:|---:|---:|
| joint model, both mediators | 1.5907 | 2.4207 | **63.27%** |
| mediator 1 alone | 1.4232 | 2.6061 | 48.25% |
| mediator 2 alone | 1.3348 | 2.6178 | 40.59% |

48.25 + 40.59 = 88.84 against a joint 63.27. Published data behaves the same way: 17.7% + 11.1% +
18.9% individually against a joint 37.5% (PMID 40670958).

A second thing to know about the joint row: the closed-form estimator refuses more than one
mediator ("'paramfunc' only supports a single mediator"), so the joint model always uses the
simulation-based estimator. It is therefore a different estimator from the mediator-specific
rows. The engine says so in the table footnote rather than letting the two look like one series.

---

## A stratified table that is not stratified

A previous acceptance round in this suite caught a module emitting a "stratified" table whose
strata were copies of the overall result. Three guards here:

- a stratum below `--min-stratum-n` (default 100) is a hard error naming the stratum and its N,
  not a silently dropped or silently substituted row;
- a stratum that fails to fit is a hard error, never a fallback to the overall estimate;
- after fitting, if every stratum returns an identical indirect effect the run stops - that means
  the stratification did not take effect at all.

Within each stratum the stratifying variable is dropped from its own adjustment set. That is a
linear-algebra necessity, not a style choice - it has no within-stratum variance - and the table
footnote says so.

---

## Things that look like bugs but are not

**"MS_NOTE: effect_table has no 'group' column"** on the forest figure. Informational: the rows
are rendered as a flat list with no category headers. Add a `group` column upstream only if you
want the mediators bucketed (inflammatory / metabolic / ...).

**The mediator-outcome coefficient has a huge interval while the indirect effect is tight.** With
an interaction term in the outcome model, the mediator's main effect is its effect at exposure =
0, which for an unscaled continuous exposure is far outside the data. The interval is honest; the
main effect just is not the quantity of interest there. The decomposition uses the whole model.

**The proportion mediated's upper confidence limit exceeds 100% while the point estimate does
not.** Not blocked, and not wrong. The guardrails act on the point estimate; a wide upper limit is
information about precision and belongs in the table.

**Chinese output looks like `中介` in the source.** Deliberate: `.R` files in this suite
are pure ASCII (a Windows GBK locale mangles UTF-8 source), so every Chinese character is stored
as an escape and materialises correctly at run time. `--lang cn/both` produces a compact
numerically-real summary, not a parallel translation.

---

## Prior art in the third-party skill library, and why it is not enough

A search of the local 845-skill library for mediation returns exactly one hit, a genomics-oriented
mediation skill. It is a useful confirmation that "the marginalised package plus ACME / ADE /
proportion mediated" is the default shape of a mediation analysis in practice - and it is also a
list of the gaps this module exists to fill. Its example outcome model has no exposure-mediator
interaction term; it lists three identifiability assumptions rather than four (the missing one
being the mediator-outcome confounder affected by the exposure); it offers threshold rules for
interpreting the proportion mediated ("above 0.2 is meaningful") with no source; and it has
nothing on scale, rare outcomes, survey weights, or what to do when the proportion mediated goes
out of range.

Treat it as a reference for the minimal shape, not as a specification.
