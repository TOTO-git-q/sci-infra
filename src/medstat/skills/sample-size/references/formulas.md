# Formulas, engines, and the audit trail behind each one

Every design this module supports is wired to a verified engine, not a hand-derived closed-form
formula. This document records, for each engine: which package/function it calls, what it was
cross-validated against, and the exact numbers that cross-validation produced. The single reason
this document exists: `research/phase2/audit3p-sample-size.md` found that three independent
third-party skills (`calc-sample-size`, `clinic-sample-size`, `sample-size-basic`) each hand-wrote
the two-group log-rank/Schoenfeld event-count formula and each independently dropped the same
allocation factor (a missing `x4` for 1:1 allocation), landing at 25-50% of the correct answer
with no test anywhere catching it. This module's rule going forward: **if a verified package
exists for a design, call it — never re-derive the closed form.**

## The audit's headline finding, reproduced here as a regression test

```
Correct (Schoenfeld 1981, verified via gsDesign::nEvents, an FDA-submission-grade package):
  d = 4 x (z_alpha/2 + z_beta)^2 / (ln HR)^2

Missing the allocation factor (what 3 independent third-party skills all shipped):
  d = (z_alpha/2 + z_beta)^2 / (ln HR)^2

HR = 0.67, alpha = 0.05 (two-sided), power = 0.80, 1:1 allocation:
  correct answer:      196 events
  the missing-x4 bug:   49 events   (a 4-fold under-estimate)
```

`tests/run_smoke_test.R` section 3 asserts `--design survival_logrank --hr 0.67` returns
`events == 196` AND explicitly asserts it is **not** 49 — the exact wrong answer three independent
codebases converged on.

## Engine-by-engine

### pwr (CRAN) — equality designs

Used for: `mean_2sample`, `mean_paired`, `mean_1sample`, `prop_2sample`, `prop_1sample`, `anova`,
`correlation`, `chisq_gof`, `chisq_assoc`.

Cross-validated in this module's own smoke test against R base `stats::power.t.test()` (exact
match, `mean_2sample`, Cohen's d = 0.5 -> n = 64/group) and `stats::power.prop.test()` (within a
few participants — see the "known systematic difference" note below). The audit (section 2.7)
independently cross-validated the same package against R's `pwr` from the calling side and found
t-test/ANOVA/two-proportion/correlation all exact-matched or differed by 1 (an integer rounding
edge, not a formula error).

**Known, harmless systematic difference**: `pwr::pwr.2p.test()` uses Cohen's arcsine-transform
effect size (`h`), while `stats::power.prop.test()` uses a direct normal approximation on the raw
proportions. For p1=0.1, p2=0.2, alpha=.05, power=.8 they give 195 vs. 199 per group — both are
textbook-correct answers to slightly different (and both standard) approximations, not a bug in
either. Do not "fix" this; report the number from whichever approximation you cite.

**Two-arm designs with an unequal allocation ratio** (`--ratio != 1` for `mean_2sample`/
`prop_2sample`): `pwr` itself only solves the balanced (`n1 == n2`) case in closed form. Rather
than deriving a new unbalanced-allocation formula, this module binary-searches `n1` using
`pwr::pwr.t2n.test()`/`pwr::pwr.2p2n.test()` — an ALREADY-VALIDATED function that computes power
for a given `(n1, n2)` — until the smallest `n1` reaching the target power is found. This is
root-finding over a verified function, never a new closed form. `tests/run_smoke_test.R` section 2
independently re-derives that the returned `n1` is the smallest one that reaches >=80% power
(`n1-1` does not).

### gsDesign (CRAN, FDA-submission-grade) — survival log-rank

Used for: `survival_logrank`.

`gsDesign::nEvents(hr, alpha, sided, beta, ratio)` implements the Schoenfeld (1981) closed form
with the allocation factor, and is the audit's own chosen authority for adjudicating the x4 bug
(section 2, "used as the referee"). This module calls it directly rather than re-deriving
Schoenfeld's formula.

Converting events to a total recruitment N requires an assumed pooled event probability
(`--event-prob`), which this module never guesses a default for — if omitted, only `events` is
reported and the SS-04 guardrail note explains why `n_total` is `NA`. This mirrors how the field
itself does it (an assumed event rate is always a stated literature/pilot-data assumption, not
something a formula can supply).

### TrialSize (CRAN) — the companion package to Chow, Shao & Wang, *Sample Size Calculation in
Clinical Research*

Used for: `mean_2sample_ni`, `prop_2sample_ni`, `prop_paired_mcnemar` (McNemar).

Every TrialSize call this module makes was verified by reproducing the **package's own documented
`example()`** and checking it lands on the number the package's help file itself states as the
answer:

| Call | Package's own documented answer | This module's smoke test |
|---|---:|---|
| `McNemar.Test(0.05, 0.2, 0.2/0.5, 0.7)` | 58.63 -> 59 (help file literally says "# 59") | `tests/run_smoke_test.R` section 4 |
| `TwoSampleProportion.NIS(0.05, 0.2, 0.65, 0.85, 1, 0.2, 0.05)` | 97.54701 | `tests/run_smoke_test.R` section 5 |
| `TwoSampleMean.NIS(0.05, 0.2, 0.1, 1, -0.05, 0)` | 50 (help file literally says "# 50") | `tests/run_smoke_test.R` section 5 |

**A documentation trap this module worked around, not inherited**: `TwoSampleMean.NIS`'s help
page *Description* block says "Ho: margin <= delta ... margin=mu_2-mu_1" (implying `margin` is the
NI threshold), but its own *Arguments* section says the opposite — `delta` is "the superiority or
non-inferiority margin" and `margin` is "the true mean difference between test and control". These
two sections of the SAME help page contradict each other. This module verified which reading is
correct empirically: only the *Arguments*-section reading (`delta` = threshold, `margin` = assumed
true difference) reproduces the package's own worked example (50). `samplesize_engines.R`'s
`ss_mean_2sample_ni()` therefore deliberately swaps this module's own `--margin`/`--delta` CLI
names (which follow ordinary clinical-trial usage: `--margin` = the NI/superiority threshold,
`--delta` = the assumed true difference) into TrialSize's `(delta=threshold, margin=true diff)`
argument slots — see the source comment at that call site for the exact mapping. `TwoSampleProportion.NIS`
does not have this problem (its Description and Arguments sections agree); this module's
`ss_prop_2sample_ni()` additionally computes the SIGNED `delta = p1 - p2` automatically (Chow, Shao
& Wang 2003, section 4.2: the denominator is `(delta - margin)^2` with the sign kept), so a user only
ever supplies `--p1` (test arm), `--p2`, and a signed `--margin` (negative = non-inferiority,
positive = superiority); `Ho: p1 - p2 <= margin`. An earlier version used `abs(p1 - p2)` and a
positive-only margin, which silently sized the wrong hypothesis (audit 2026-10, E3); the package's
superiority example is reproduced with `--p1 0.85 --p2 0.65 --margin 0.05`, and the NI case
`TwoSampleProportion.NIS(0.05, 0.2, 0.85, 0.80, 1, 0.05, -0.10) = 79` is a verified-runner check.

**Not yet wired in, available for a future extension without re-auditing**: TrialSize also ships
`TwoSampleMean.Equivalence`/`TwoSampleProportion.Equivalence` (two-sided equivalence, as opposed to
one-sided non-inferiority/superiority) and `RelativeRisk.NIS` (relative-risk-scale non-inferiority).
All three are the same package, same citation, same verification method (reproduce the package's
own worked example) — see `research/phase2/audit3p-sample-size.md`'s reusable-parts table for
pointers if a future task adds them.

### presize (CRAN) — precision (confidence-interval-width) based diagnostic accuracy

Used for: `diagnostic_sens`, `diagnostic_spec`, `diagnostic_auc`.

**Verification status: not independently cross-validated.** Every other engine in this file was
checked against a SECOND, independent source (R base `power.t.test()`/`power.prop.test()` for
`pwr`; the audit's own `gsDesign::nEvents()` reference numbers; TrialSize's/pmsampsize's/
pmvalsampsize's own documented worked examples). The three `presize`-backed designs below have no
such second source: `prec_sens()`/`prec_spec()` were checked only by inspecting the package's own
printed output (confirming it reports Wilson-CI columns back, not that the numbers match anything
external), and `prec_auc()`'s regression value was obtained by running `prec_auc()` itself and
recording what it returned — self-consistency, not cross-validation, and not the package's own
documented example either (`prec_auc`'s Rd example uses `auc=.65, prev=.1, n=500`, a different
input entirely). This is disclosed rather than silently defaulted to "verified" (SKILL.md's
description carries the same caveat). If a real second referee is wanted later: Buderer (1996)'s
own published tables cover `prec_sens`/`prec_spec`, and Hanley & McNeil (1982)'s own table covers
`prec_auc`.

Diagnostic-accuracy sample size is conventionally precision-based (target CI width), not
power-based (target power against a null) — there usually is no null hypothesis being tested, only
a target precision for a point estimate at a given disease prevalence.

**`prec_sens()` / `prec_spec()`** implement the Wilson-score-interval version of Buderer's (1996)
method, adjusting for how prevalence determines how many diseased (for sensitivity) or
non-diseased (for specificity) participants a fixed total N will contain. This module passes
`method = "wilson"` explicitly (via `...`, forwarded to an internal `prec_prop()` call — verified
by inspecting `presize::prec_sens(sens=0.8, prev=0.3, conf.width=0.1, conf.level=0.95,
method="wilson")`'s own printed output, which reports `conf.level` and the Wilson-CI columns back);
the package's default is ambiguous across its four supported CI methods and otherwise emits a
warning. Citation: Buderer NM. Statistical methodology: I. Incorporating the prevalence of disease
into the sample size calculation for sensitivity and specificity. *Acad Emerg Med*
1996;3(9):895-900 (PMID 8870764).

**`prec_auc()` is a DIFFERENT method with a DIFFERENT citation — do not reuse the Buderer reference
for it.** It implements Hanley & McNeil (1982), not Buderer, and it has no `method` argument at
all (`args(presize::prec_auc)` — verified directly, not assumed): passing `method =` to it would
error, not silently do the wrong thing, which is why the engine never does. Citation: Hanley JA,
McNeil BJ. The meaning and use of the area under a receiver operating characteristic (ROC) curve.
*Radiology* 1982;143(1):29-36 (PMID 7063747). This was a real bug in an earlier version of this
module (the `diagnostic_auc` citation string wrongly said Obuchowski NA. Sample size tables for
receiver operating characteristic studies. *AJR Am J Roentgenol* 2000;175(3):603-608 — a real,
correctly-formatted citation for a DIFFERENT design, a multi-reader ROC power comparison between
two imaging techniques, not the single-AUC CI-width calculation `prec_auc()` actually performs).
Confirmed by reading `presize::prec_auc`'s own Rd file directly
(`tools::Rd_db("presize")[["prec_auc.Rd"]]`): `\description{...following Hanley and McNeil
(1982).}`, `\references{Hanley, JA and McNeil, BJ (1982)...Radiology 148, 29-36}`.

**Column-name trap, verified by inspection, not assumed**: `prec_sens()`/`prec_spec()` name their
sub-count column `n` (the diseased-only, or non-diseased-only, count) and the grand total `ntot`.
`prec_auc()` uses the OPPOSITE convention — `n` is already the grand total, and `n1`/`n2` are the
diseased/non-diseased sub-counts. `samplesize_engines.R`'s three `ss_diagnostic_*()` wrappers each
read the correct field for their own function; do not copy-paste one wrapper's field name into
another's. Worked example kept as a regression check (`tests/run_smoke_test.R`): `prec_auc(auc=0.82,
prev=0.25, conf.width=0.08)` -> `n1=177.9458 -> 178`, `n2=533.8374 -> 534`, `n=711.7832 -> 712`.

The audit (section 2.1) flagged `calc-sample-size`'s AUC formula (a hand-substituted Obuchowski
simplified-variance closed form) as "structurally plausible but not independently cross-validated"
and explicitly declined to mark it as verified. This module does not use that formula at all —
`prec_auc()` is a maintained CRAN package's own implementation, sidestepping the question entirely.
(The audit's Obuchowski caution is about a different, unverified formula; it is not the source of
the citation mistake above, which was this module misattributing a verified, correctly-implemented
`prec_auc()` call to the wrong paper.)

### pmsampsize / pmvalsampsize (CRAN, Riley et al.'s own reference implementation)

Used for: `prediction_model`, `prediction_model_validation`.

The audit (section 2.1) ran the exact three calls the `calc-sample-size` skill's own
`references/prediction_model_sample_size.md` documents, verbatim, and confirmed they ran without
modification and matched the documented output magnitude. This module's smoke test reproduces the
same two calls (binary-outcome development and external validation) and asserts the exact numbers
the audit recorded:

| Call | Audit's recorded answer | This module's smoke test |
|---|---:|---|
| `pmsampsize(type="b", cstatistic=0.78, parameters=30, prevalence=0.20)` | 1556 total, 312 events | `tests/run_smoke_test.R` section 6 |
| `pmvalsampsize(type="b", prevalence=0.20, cstatistic=0.78, cslope=1, oe=1, lpnormal=c(-0.5,0.5), cstatci=0.10)` | 7644 | `tests/run_smoke_test.R` section 6 |

`prediction_model`'s underlying literature citations were independently verified against PubMed by
the audit (PMID 30357870, PMID 32188600 — see `research/phase2/audit3p-sample-size.md` section
2.1) and are reproduced in `samplesize_engines.R`'s citation string.

**`prediction_model_validation`'s citation was wrong in an earlier version of this module** — it
cited Collins GS, Ogundimu EO, Altman DG. *Stat Med* 2016;35(2):214-226 (PMID 26553135), a real,
correctly-formatted paper, but a RESAMPLING STUDY whose own conclusion is a "100 events, ideally
200+" rule of thumb, not the method `pmvalsampsize()` actually implements. `pmvalsampsize`'s own Rd
`\references` (`tools::Rd_db("pmvalsampsize")[["pmvalsampsize.Rd"]]`) names only:

| Reference | Covers | PMID (verified against PubMed) |
|---|---|---|
| Riley RD, Debray TPA, Collins G, Archer L, Ensor J, van Smeden M, Snell KIE. Minimum sample size for external validation of a clinical prediction model with a binary outcome. *Stat Med* 2021;40(19):4230-4251. | `type="b"` | 34031906 (DOI 10.1002/sim.9025) |
| Archer L, Snell KIE, Ensor J, Hudda MT, Collins GS, Riley RD. Minimum sample size for external validation of a clinical prediction model with a continuous outcome. *Stat Med* 2021;40(1):133-146. | `type="c"` | 33150684 (DOI 10.1002/sim.8766) |

Riley et al. 2021's own abstract describes exactly the O/E, calibration-slope, C-statistic and net
benefit criteria this engine renders into `tables/*_criteria_detail.md` — this is the same class of
mistake this module already fixed once for `diagnostic_auc`/Obuchowski above (a real citation, for
the wrong method). `samplesize_engines.R`'s `ss_prediction_model_validation()` now cites both
papers unconditionally (the installed `pmvalsampsize` version implements `type="b"` only; `type="c"`
is listed by the package itself as "a work in progress", so the Archer citation is forward-looking
until that type is actually computable).

This module passes every `--pm-args key=value` pair straight through to `pmsampsize()`/
`pmvalsampsize()` using their OWN argument names (`do.call()`), rather than re-declaring and
re-validating each of the ~15 possible arguments as separate CLI flags — the audit already
verified the call syntax verbatim; a translation layer would only be a new place to introduce a
mismatch.

**Scope note (a deliberate design overlap, flagged for the orchestrator to reconcile)**: the
project roadmap's own conflict resolution (`research/landscape/ROADMAP.md` section on
`sample-size` vs. `cpm-pipeline`) assigns `pmsampsize` to `cpm-pipeline` as a front-end stage, not
to this module. This module implements `prediction_model`/`prediction_model_validation` anyway
because the task that produced this module explicitly asked for prediction-model designs in
`run_samplesize.R`'s dispatch. If `cpm-pipeline` is later built out with its own pmsampsize wrapper,
the two should be reconciled (most likely: `cpm-pipeline` calls this module's engine rather than
re-wrapping `pmsampsize` a second time) rather than left as two independent implementations.

## Designs added in WP-N4 (equivalence, cluster-randomised, repeated measures, survival non-inferiority)

Code: `scripts/samplesize_engines_designs.R` (the original `samplesize_engines.R` is untouched, so the
18 original designs are byte-identical). Rule followed: a verified package where one computes the
quantity; otherwise a documented closed form or numerical identity that EVERY RUN cross-checks by an
independent route (a mismatch is `MS_COMPUTE_FAILED`, never a silently shipped number), and a
published worked example reproduced in `tests/run_smoke_test.R` sections 29-34.

### mean_2sample_equiv -- TOST for two means (TOSTER)

Hypotheses `H0: |mu1 - mu2| >= delta` versus `H1: |mu1 - mu2| < delta`, tested with two one-sided
t-tests each at the one-sided level `--alpha` (so 0.05 corresponds to a 90% confidence interval for
the difference lying inside the margin; Schuirmann 1987). Power is the exact TOST power (Phillips
1990; Diletti, Hauschke & Steinijans 1991), not the `power.t.test` two-sided power.

* Engine: `TOSTER::power_t_TOST(n = c(n1, n2), delta, sd, eqb, alpha)` (exact, Owen's Q), minimum
  `n1` found by bisection with `n2 = ceiling(ratio * n1)`. When TOSTER is not installed (the native
  Windows R of this suite has none) the same quantity is computed by `.tost_t_power()`, an exact
  numerical integral over the pooled-SD chi-square distribution. When TOSTER is present BOTH are
  computed and must agree within 1 per group; the provenance file records both.
* The spec called the fallback a "Julious (2004) closed form". The normal-approximation closed form
  `n = 2 sd^2 (z_{1-a} + z_{1-b/2})^2 / (delta - |d|)^2` is NOT used as the fallback because it is
  neither exact at a non-zero true difference nor within 1 of TOSTER for small n; the exact integral
  is. The z-form is asserted in the smoke test only as a sanity bracket (z <= n <= z + 3).
* Published worked examples reproduced to the printed N (Lakens, *Improving Your Statistical
  Inferences*, ch. 9, `power_t_TOST`): bounds +-0.5, sd 1, alpha 0.05, 90% power, true difference 0
  -> n = 87.26261 per group (module: 88); true difference 0.1 -> n = 108.9187 per group (module:
  109). Both platforms reproduce them (TOSTER and the integral).

### prop_2sample_equiv -- TOST for two proportions

Power `Phi((delta - d)/se - z_a) + Phi((delta + d)/se - z_a) - 1`, `d = p1 - p2`, `se` the unpooled
Wald standard error at the assumed proportions (the same variance `prop_2sample_ni` /
`TrialSize::TwoSampleProportion.NIS` uses), minimum `n1` by bisection.

* Ruling (not in the spec): the textbook equivalence formula in Chow, Shao & Wang (2003) section 4.2,
  `TrialSize::TwoSampleProportion.Equivalence`, uses `z_{beta/2}` for any true difference. That is
  exact at `d = 0` and conservative otherwise (it spends `beta/2` on the near margin although the
  far margin's miss probability is negligible; the package's own Example 4.2.4 asks for 133 per group
  where the exact TOST power needs 98). The exact power is therefore the primary engine and the
  textbook value is reported as `n1_textbook_formula`. Cross-check in every run: the exact `n1` must
  lie between `TrialSize::TwoSampleProportion.NIS` (one-sided, near margin: lower bound) and
  `TwoSampleProportion.Equivalence` (upper bound), +-2 for the rounding of the second arm, and equal
  the textbook value within 1 at `d = 0`.
* Verification: the package's documented Example 4.2.4 (`TwoSampleProportion.Equivalence(0.05, 0.2,
  0.75, 0.8, 1, 0.2, 0.05)`, 132.3 -> 133) is reproduced as the textbook column; at `p1 = p2 = 0.8`,
  margin 0.1, 80% power, the exact N equals the textbook 275 per group. Against the
  industry reference (PASS, "Equivalence Tests for the Difference Between Two Proportions", Example 2,
  Farrington-Manning likelihood-score test, p2 = 0.5, margin 0.15, 80% power: 188 / 304 / 1202 per
  group at true differences 0 / 0.05 / 0.10) this module's Wald TOST gives 191 / 308 / 1212, within
  1.6% -- the residual is the Wald versus Farrington-Manning variance. No exact-N printed Wald-TOST
  example was found, so this design is verified by the bracket and the PASS agreement, not by a
  to-the-digit published Wald number.

### cluster_mean / cluster_prop -- cluster-randomised trials

The matching two-sample design (`mean_2sample` / `prop_2sample`, so `pwr`) gives the individually
randomised per-arm `n_I`; the design effect inflates it.

* `DE = 1 + ((cv^2 + 1) m - 1) ICC` (Eldridge, Ashby & Kerry 2006; `cv = 0` is Donner & Klar 2000's
  `1 + (m - 1) ICC`, `m` the mean cluster size).
* `--cluster-size m`: per-arm individuals `ceiling(n_I * DE)`, clusters per arm
  `ceiling(that / m)` (rounded UP), realised individuals `clusters * m`. Unequal `--ratio` works per arm.
* `--n-clusters k` (clusters per arm fixed): the smallest whole `m` with `k m >= n_I DE(m)`, i.e.
  `m = n_I (1 - ICC) / (k - n_I (cv^2 + 1) ICC)` rounded up; infeasible when
  `k <= n_I (cv^2 + 1) ICC` (Hemming, Girling, Sitch, Marsh & Lilford 2011: feasible iff the number of
  clusters exceeds `n_I x ICC`), refused with `MS_INVALID_PARAMETER`. Equal allocation only.
  (The 2017 erratum to Hemming 2011 corrects a typo in their equation 16, a missing rho in a
  denominator; the formula above is derived directly from the design effect and does not use it.)
* Published worked example reproduced: Hemming et al. 2011 breastfeeding scenario 1 -- `n_I = 385` per
  arm, 20 clusters per arm, ICC 0.005 -> cluster size 22 (`.cluster_inflate()` fed `n_I = 385`
  returns 22; the CLI from `--p1 0.5 --p2 0.4`, whose pwr `n_I` is 388, also gives 22 and 440 per
  arm). The paper's scenarios 2 and 3 print 189 and 146 where `ceiling()` of the same algebra gives
  190 and 147; the paper evidently truncated, this module always rounds up.
* Not modelled: cluster-level attrition (`--dropout` inflates individuals within clusters only),
  stepped-wedge/crossover clusters, small-cluster-count t-corrections, ICC uncertainty.

### repeated_measures -- mean of k follow-ups, baseline-adjusted (Frison & Pocock 1992)

Unit-variance compound symmetry (one correlation `rho` between any two measurements, baseline
included), `t` baseline measurements averaged as the ANCOVA covariate (default 1; 0 = none), the
response the mean of `k` follow-ups. The treatment-contrast variance is `2 sigma^2 lambda / n`,
`lambda = (1 + (k - 1) rho)/k - t rho^2 / (1 + (t - 1) rho)` (derived from the residual variance of
the follow-up mean after regression on the baseline mean; for `k = t = 1` it is Borm, Fransen &
Lemmens 2007's `1 - rho^2`). `n1 = ceiling(lambda sigma^2 (1 + 1/ratio) (z_{1-a/sides} + z_{1-b})^2 /
diff^2)`.

* Ruling on the spec's expression: the spec wrote the baseline term as `k rho^2 / (1 + (k - 1) rho)`,
  which is Frison-Pocock's term with the number of BASELINE measurements `t` set equal to `k`. The
  usual design (one baseline) is `t = 1`, giving `1 - rho^2`-type terms; `--n-baseline` exposes `t`.
* `longpower::power.mmrm` is NOT used: it sizes the last-visit contrast of an MMRM with dropout, a
  different estimand from the baseline-adjusted mean of follow-ups (with complete data and a saturated
  mean model it ignores the baseline covariate altogether). The independent check is instead a
  generalised-least-squares computation of the same contrast on the stacked `(t + k)`-visit model
  with a common baseline mean (`.rm_lambda_gls()`), required to agree with the closed form to 1e-8
  in every run and asserted on a 4 x 4 x 4 grid of `(k, t, rho)` in the smoke test; a t-test run on the
  effective SD `sd * sqrt(lambda)` is recorded (`n1_t_test_check`, normally 0-2 larger).
* Published worked example (SELF trial, SPADI score, *Trials* 2019, "Sample size estimation for
  randomised controlled trials with repeated assessment of patient-reported outcomes: what
  correlation between baseline and follow-up outcomes should we assume?"): difference 10, SD 24, no
  baseline adjustment, 80% power -> 91 per group (module: 91, exact). With the baseline covariate,
  SD 17, rho 0.5 -> printed 34 per group; the closed form is 34.03, which this module rounds up to 35
  (the paper rounds to nearest). Not modelled: dropout/missing follow-ups, unequal spacing,
  unstructured covariance, a different baseline-to-follow-up than follow-up-to-follow-up correlation.

### survival_ni -- non-inferiority on the hazard ratio (Schoenfeld)

`H0: HR >= margin` versus `H1: HR < margin` (HR = hazard in the test arm / control arm). Events
`d = (z_{1-a} + z_{1-b})^2 (1 + r)^2 / (r (log HR - log margin)^2)`, which for 1:1 allocation is
`(z + z)^2 / (p1 p2 (log margin - log HR)^2)` with `p1 p2 = 1/4`. Engine: `gsDesign::nEvents(hr,
alpha, beta, ratio, sided = 1, hr0 = margin)` (the package's own non-unit null hazard ratio),
cross-checked against the closed form (agreement to 1e-6 relative, else `MS_COMPUTE_FAILED`). Total
N from `--event-prob` exactly as `survival_logrank` does (`n1 = ceiling(events / event_prob / (1 +
ratio))`, `n2 = ceiling(ratio n1)`); `--dropout` never inflates events. Any positive margin is
accepted (margin > 1 non-inferiority, margin 1 one-sided superiority, margin < 1 superiority by a
margin); `--hr` must lie below `--margin`.

* Verification: margin 1.3, true HR 1, one-sided 0.025, 80% power -> 456.098 -> 457 events (914
  participants at event probability 0.5), identical to the module's audited `survival_logrank` engine
  at the mirrored hazard ratio 1/1.3 (one-sided 0.025) and to the closed form. A widely circulated
  version of the same example drops the allocation factor and prints 114 events -- the same x4 defect
  documented at the top of this file; the smoke test asserts the result is NOT 114. No published
  printed-N survival-NI example could be retrieved offline (Jung et al. 2005 and Chow, Shao & Wang
  2003 print their examples under the exponential/accrual model, not the Schoenfeld events step), so
  verification is by the audited engine identity and the closed form.
* Proportional hazards is assumed; with non-proportional hazards the hazard-ratio margin has no
  single meaning (use `survival-nonph`).

## Designs this module does NOT cover (out of scope, not silently wrong)

- **Equivalence on a ratio scale (relative risk / geometric-mean ratio)** and **equivalence for
  paired/one-sample designs** — `TrialSize::RelativeRisk.NIS` and TOSTER's paired/one-sample types
  exist but are not wired in (two-sample difference equivalence IS covered, see "Designs added in
  WP-N4").
- **Kappa / ICC agreement/reliability sample size** — the audit (section 2.1) explicitly declined
  to mark `calc-sample-size`'s Kappa (Donner & Eliasziw 1992) and ICC (Bonett 2002) formulas as
  verified (no independent cross-validation found); it recommended `irr`/`psych` or `kappaSize`
  (a real CRAN package, installed as a dependency of TrialSize on this machine) as a future
  extension, not adopting the unverified formula.
- **Accrual/follow-up-based survival design** (`gsDesign::nSurv()` or the Lachin-Foulkes model
  TrialSize's `TwoSampleSurvival.*` functions use) — this module's `survival_logrank` only computes
  events (Schoenfeld) and a simple `events / event_prob` total-N conversion, not a full
  accrual-window design. `TwoSampleSurvival.Equality`/`.NIS` are available in TrialSize and were
  smoke-checked to run in this module's development (reproducing the package's own worked
  example, `Example.7.2.4 = 40.23`) but are not wired into the CLI.
- **Stepped-wedge and cross-over cluster designs, sequential/group-sequential designs, Bayesian
  sample size** — none of this module's engines cover these (parallel cluster-randomised trials are
  covered by `cluster_mean`/`cluster_prop`); `gsDesign` itself supports group-sequential boundaries but
  this module only calls its fixed-sample `nEvents()`.

## Effect-size conventions used

- **Cohen's d** (standardized mean difference): `mean_2sample`, `mean_paired`, `mean_1sample`.
- **Cohen's h** (arcsine-transform proportion difference, via `pwr::ES.h()`): `prop_2sample`,
  `prop_1sample`.
- **Cohen's f** (standardized between-group SD relative to within-group SD): `anova`.
- **Cohen's w** (standardized chi-square effect size, via `pwr::ES.w1()` for goodness-of-fit):
  `chisq_gof`, `chisq_assoc`.
- **Hazard ratio**: `survival_logrank` — never converted to a standardized effect size; the
  Schoenfeld formula operates on `ln(HR)` directly.
- Reference for all Cohen conventions: Cohen J. *Statistical Power Analysis for the Behavioral
  Sciences*. 2nd ed. Lawrence Erlbaum Associates, 1988.
