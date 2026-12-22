# Methods-paragraph templates, one per design

`scripts/samplesize_report.R`'s `draft_methods_en()` generates these automatically from the
engine's own output (`draft/<prefix>_methods.md`) -- this file exists so you can see the exact
sentence shape ahead of running the tool, adapt wording by hand for a specific journal's style, or
diagnose why a generated sentence looks off. Every `[bracketed]` value is filled in from the actual
run; nothing here is invented independently of the numbers.

The generic shape every design follows:

```
Sample size for <design family> was calculated <assumption phrase>, using <engine citation short
form>. A <one/two>-sided significance level of <alpha> and <power>% power were specified[, with a
<n1_reduced>:<n2_reduced> allocation ratio]. The required sample size was <n phrase>. Reference:
<full citation>.
```

`<n phrase>` always names the analysable count explicitly (`N analysable participants`/`pairs`),
never the redundant "a total sample size of a total sample size" stacking an earlier version of
this file (and this module) produced; when `--dropout` was given it adds a second clause -- "...;
allowing for D% anticipated dropout/non-response, R will be enrolled" -- rather than burying the
recruitment number inside the same parenthetical as the per-arm detail.

The allocation-ratio phrase (when arm sizes differ) is PREFERABLY derived from the ACTUAL computed
`n1`/`n2`, reduced to the smallest integer pair with the same ratio (e.g. `n1=104, n2=208` ->
`1:2`) -- never from the raw `--ratio` flag value directly, so it can never disagree with the arm
sizes printed a few words later in the same sentence. When that reduction does not land on a small,
readable integer pair (e.g. two independently-rounded arms that happen to be coprime, such as
124:123), it falls back to describing the DECLARED `--ratio` instead, or suppresses the clause
entirely when the arms are nearly balanced by rounding alone -- see `.ratio_phrase()` in
`samplesize_report.R` for the exact thresholds.

The significance-level sentence omits "two-sided"/"one-sided" entirely for `anova`, `chisq_gof`,
and `chisq_assoc` -- the F test and chi-square test are omnibus tests with no direction
(`pwr.anova.test()`/`pwr.chisq.test()` take no `alternative=` argument), so "A two-sided
significance level..." would claim a property `--sided` cannot actually change for these three
designs.

## Two independent means (t-test)

> Sample size for two independent means (t-test) was calculated assuming group means of `[mean1]`
> and `[mean2]` with a pooled SD of `[sd]` (Cohen's d = `[d]`), using `pwr::pwr.t.test`
> (`type='two.sample'`). A `[two/one]`-sided significance level of `[alpha]` and `[power]`% power
> were specified`[, with a [n1_reduced]:[n2_reduced] allocation ratio]`. The required sample size
> was `[n_total]` analysable participants (`[n1]` per group)`[; allowing for [dropout]% anticipated
> dropout/non-response, [n_total_recruit] will be enrolled]`.
> Reference: Cohen J. *Statistical Power Analysis for the Behavioral Sciences*. 2nd ed. 1988.

## Paired means (paired t-test)

> Sample size for paired means (paired t-test) was calculated assuming a mean paired difference of
> `[mean_diff]` with an SD of the differences of `[sd_diff]` (Cohen's d = `[d]`), using
> `pwr::pwr.t.test` (`type='paired'`). ... The required sample size was `[n]` analysable pairs.

## One-sample mean

> Sample size for one-sample mean (one-sample t-test) was calculated assuming a sample mean of
> `[mean]` against a reference value of `[mu0]` with an SD of `[sd]` (Cohen's d = `[d]`) ...

## Two-sample mean, non-inferiority/superiority

> Sample size for two-sample mean, non-inferiority/superiority was calculated assuming a pooled SD
> of `[sigma]`, a true mean difference of `[delta]`, and a non-inferiority/superiority margin of
> `[margin]`, using `TrialSize::TwoSampleMean.NIS`. A one-sided significance level of `[alpha]` and
> `[power]`% power were specified. ... Reference: Chow SC, Shao J, Wang H. *Sample Size Calculation
> in Clinical Research*. New York: Marcel Dekker, 2003 (the citation TrialSize's own Rd file
> references -- not the 2nd ed. Chapman & Hall/CRC, 2008, an earlier version of this module cited).

Always one-sided (`sided = "one"` is set by the engine, not the CLI's `--sided` flag) -- a
non-inferiority/superiority test is inherently a one-sided hypothesis (`Ho: p1-p2 <= margin`),
regardless of what `--sided` was passed for other designs in the same session.

`--delta` (the assumed true difference) and `--margin` (the non-inferiority/superiority threshold)
must not be equal -- when the assumed true difference sits exactly on the margin, the TrialSize
formula's denominator is `(delta-margin)^2 = 0` and no finite N attains the requested power; the
engine rejects this with `MS_INVALID_PARAMETER` rather than completing at exit 0 with an all-NA
table and a broken "could not be computed" sentence.

## Two independent proportions

> Sample size for two independent proportions was calculated assuming group proportions of
> `[p1]` and `[p2]` (Cohen's h = `[h]`), using `pwr::pwr.2p.test` / `pwr.2p2n.test`
> (arcsine-transform h, Cohen 1988). ...

`[h]` is always reported as `abs(pwr::ES.h(p1, p2))` -- unsigned, per how Cohen's h is
conventionally reported in a paper. The sign that falls out of argument order (whether `--p1` or
`--p2` is larger) carries no information the reader needs; direction of the hypothesis is carried
by `--sided`/`alternative=`, not by the sign of `h`.

## One proportion vs. a reference value

> Sample size for one proportion vs. a reference value was calculated assuming a sample proportion
> of `[p]` against a reference value of `[p0]` (Cohen's h = `[h]`) ...

Same unsigned-`h` convention as `prop_2sample` above.

## Two-sample proportion, non-inferiority/superiority

> Sample size for two-sample proportion, non-inferiority/superiority was calculated assuming
> proportions of `[p1]` and `[p2]` (an assumed true difference of `[delta]`) and a
> non-inferiority/superiority margin of `[margin]`, using `TrialSize::TwoSampleProportion.NIS`. A
> one-sided significance level of `[alpha]` and `[power]`% power were specified. ...

Same zero-denominator guard as `mean_2sample_ni` above, comparing the signed `--p1 - --p2` to `--margin`;
the hypothesis is `Ho: p1 - p2 <= margin` (`--p1` = test arm, negative margin = non-inferiority), and the
draft states it. An assumed true difference below the margin is refused.

## Paired proportions (McNemar test)

> Sample size for paired proportions (McNemar test) was calculated assuming discordant-pair
> proportions of p10 = `[p10]` and p01 = `[p01]`, using `TrialSize::McNemar.Test`. ... The required
> sample size was `[n]` analysable pairs. Reference: Chow, Shao, Wang (2003, Marcel Dekker); Connor
> RJ. Sample size for testing differences in proportions for the paired-sample design. *Biometrics*
> 1987;43(1):207-211.

## One-way ANOVA (k groups)

> Sample size for one-way ANOVA (k groups) was calculated assuming `[k]` groups with Cohen's f =
> `[f]`[, derived from group means `[means]` and a common SD of `[sd]`], using
> `pwr::pwr.anova.test`. A significance level of `[alpha]` and `[power]`% power were specified (no
> "two-sided"/"one-sided" qualifier -- the F test is omnibus). The required sample size was
> `[n_total]` analysable participants (`[n_per_group]` per group).

## Correlation (Pearson's r)

> Sample size for correlation (Pearson's r) was calculated assuming a population correlation of r =
> `[r]`, using `pwr::pwr.r.test`. ...

The family string is deliberately lower-cased at the front ("correlation (Pearson's r)", not
"Pearson correlation") so the automatic sentence-initial-word lowercasing (`draft_methods_en()`'s
`.decap()`, used because "Sample size for X was calculated..." always needs X lowercase mid-sentence
title-case elsewhere) never clips a capital off the eponym itself.

## Chi-square goodness-of-fit

> Sample size for chi-square goodness-of-fit was calculated comparing a null distribution of
> (`[props_null]`) against an alternative of (`[props_alt]`) across `[k]` categories (Cohen's w =
> `[w]`), using `pwr::ES.w1` + `pwr::pwr.chisq.test`. A significance level of `[alpha]` and
> `[power]`% power were specified (no "two-sided"/"one-sided" qualifier -- chi-square is omnibus).
> ...

## Chi-square test of association (r x c table)

> Sample size for chi-square test of association (r x c table) was calculated assuming Cohen's w =
> `[w]` for a `[rows]` x `[cols]` contingency table (df = `[df]`), using `pwr::pwr.chisq.test`. A
> significance level of `[alpha]` and `[power]`% power were specified (no "two-sided"/"one-sided"
> qualifier -- chi-square is omnibus). ... Reference: Cohen J. *Statistical Power Analysis for the
> Behavioral Sciences*. 2nd ed. 1988.

If you have the full expected-proportions table rather than a bare `w`, derive it first with
`pwr::ES.w2()` on your own table and pass the result as `--w` -- this is a CLI usage tip, shown in
the sample-size table's footnote, not part of the Reference sentence in the Methods draft.

## Two-group survival (log-rank test, Schoenfeld events)

> Sample size for two-group survival (log-rank test, Schoenfeld events) was calculated assuming a
> hazard ratio of `[hr]`[ and an anticipated pooled event probability of `[event_prob]`% over the
> planned follow-up], using `gsDesign::nEvents` (Schoenfeld 1981). A `[two/one]`-sided significance
> level of `[alpha]` and `[power]`% power were specified`[, with a [n1_reduced]:[n2_reduced]
> allocation ratio]`. The required sample size was `[events]` events`[; [n_total] analysable
> participants ([n1] in group 1, [n2] in group 2)]`. Reference: Schoenfeld DA. The asymptotic
> properties of nonparametric tests for comparing survival distributions. *Biometrika*
> 1981;68(1):316-319.

The audit cross-validation note (which third-party implementations this design was checked against)
is NOT part of the reference above -- it is provenance, not a citation, and appears only in the
sample-size table's footnote (`tables/<prefix>_sample_size.md`), never in the Methods draft.

When `--event-prob` was not given, the sentence instead says: "the total sample size was not
computed (see the SS-04 guardrail note)" -- never a fabricated total.

`[n1]`/`[n2]` are built as one arm first (`n1 = ceil(raw_total/(1+ratio))`), then the other scaled
by the allocation ratio (`n2 = ceil(n1 * ratio)`) -- the same order every other two-arm design
uses -- and `[n_total]` is DEFINED as `n1 + n2`, never taken from `events / event_prob` directly.
An earlier version of this module built `n2` as `n_total - n1` instead, which made the two arms
co-prime by construction whenever the raw total was odd (e.g. HR=0.7, 1:1 allocation, 247 events at
`--event-prob 1` -> 124/123) and produced a nonsensical "124:123 allocation ratio" clause even
though 1:1 allocation was requested.

## Diagnostic accuracy (sensitivity / specificity / AUC precision)

> Sample size for diagnostic accuracy: sensitivity precision was calculated assuming a true
> sensitivity of `[sens]` at a disease prevalence of `[prevalence]`%, targeting a `[conf_width]`-
> wide `[conf_level]`% confidence interval, using `presize::prec_sens` (Wilson score CI). ... The
> required sample size was `[ntot]` analysable participants (`[n]` diseased). Reference: Buderer NM.
> Statistical methodology: I. Incorporating the prevalence of disease into the sample size
> calculation for sensitivity and specificity. *Acad Emerg Med* 1996;3(9):895-900.
>
> **Verification status**: `presize`'s Wilson-score-CI implementation was checked by inspecting the
> package's own printed output only, not an independent second source -- see
> `references/formulas.md`'s presize section.

`diagnostic_spec` follows the identical shape, substituting specificity and `[n]` without disease.
`diagnostic_auc` follows the identical shape but substitutes AUC, `[n1]` with disease and `[n2]`
without disease (there is no single diseased-only sub-count for AUC precision), and Hanley JA,
McNeil BJ. The meaning and use of the area under a receiver operating characteristic (ROC) curve.
*Radiology* 1982;143(1):29-36 (PMID 7063747) as the reference -- NOT Obuchowski (2000), which is a
correctly-formatted citation for a different design (multi-reader ROC power comparison between two
imaging techniques) and would misattribute the calculation actually performed by `prec_auc()`.
`[n_total]` for `diagnostic_auc` is DEFINED as `[n1] + [n2]` (each already ceilinged), never
`presize::prec_auc()`'s own separately-rounded total column -- the two can differ by 1 (e.g.
auc=0.78, prevalence=0.2, conf.width=0.06, conf.level=0.9 -> n1=249.50->250, n2=998.01->999, but
the package's own `n`=1247.51->1248, one short of 250+999=1249), which would otherwise print a
"with disease"/"without disease" split that does not sum to the total beside it.

## Prediction model development (Riley criteria)

> Sample size for prediction model development (Riley criteria) was calculated following the Riley
> et al. minimum sample size criteria for a `[binary/continuous/time-to-event]` outcome prediction
> model (`[all --pm-args key=value pairs given, e.g. parameters = 30, cstatistic = 0.78, prevalence
> = 0.2]`), using `pmsampsize::pmsampsize`. The required sample size was `[events]` events;
> `[n_total]` analysable participants. Reference: Riley RD, Snell KIE, Ensor J, et al. Minimum sample size
> for developing a multivariable prediction model: PART II - binary and time-to-event outcomes.
> *Stat Med* 2019;38(7):1276-1296 (PMID 30357870). Riley RD, Ensor J, Snell KIE, et al. Calculating
> the sample size required for developing a clinical prediction model. *BMJ* 2020;368:m441
> (PMID 32188600).

## Prediction model external validation (Riley/Archer criteria)

> Sample size for prediction model external validation (Riley criteria) was calculated following
> the Riley/Archer external-validation sample size criteria for a `[type]` outcome prediction
> model (`[--pm-args pairs]`), using `pmvalsampsize::pmvalsampsize`. ... Reference: Riley RD,
> Debray TPA, Collins G, Archer L, Ensor J, van Smeden M, Snell KIE. Minimum sample size for
> external validation of a clinical prediction model with a binary outcome. *Stat Med*
> 2021;40(19):4230-4251 (PMID 34031906). Archer L, Snell KIE, Ensor J, Hudda MT, Collins GS,
> Riley RD. Minimum sample size for external validation of a clinical prediction model with a
> continuous outcome. *Stat Med* 2021;40(1):133-146 (PMID 33150684).

**Citation history**: an earlier version of this module cited Collins GS, Ogundimu EO, Altman DG.
*Stat Med* 2016;35(2):214-226 (PMID 26553135) here. That paper is real and correctly formatted, but
it is a RESAMPLING STUDY whose own conclusion is a "100 events, ideally 200+" rule of thumb -- not
the method `pmvalsampsize()` actually implements. `pmvalsampsize`'s own Rd `\references` name only
Riley et al. 2021 (binary) and Archer et al. 2021 (continuous); see `references/formulas.md`'s
pmsampsize/pmvalsampsize section for the full verification trail. This is the same class of mistake
this module already fixed once for `diagnostic_auc`/Obuchowski above.

## Equivalence (TOST), cluster, repeated-measures and survival non-inferiority designs

Generated by `draft_methods_new()` (separate from the original designs so their wording is
unchanged). Margin rationale sentence: `--margin-rationale` is mandatory for the equivalence and
survival non-inferiority designs and is printed verbatim.

**mean_2sample_equiv / prop_2sample_equiv**

> Sample size for two independent means, equivalence (two one-sided tests) was calculated for
> [outcome], assuming a common SD of [sd], a true mean difference ([group 1] minus [group 2]) of
> [d] and an equivalence margin of +/-[delta] (H0: |mu1 - mu2| >= [delta] versus H1: |mu1 - mu2| <
> [delta]), using [TOSTER::power_t_TOST (exact power of two one-sided t-tests) | exact power ... by
> numerical integration]. Equivalence was assessed with two one-sided tests, each at a one-sided
> significance level of [alpha] (equivalent to requiring the [100(1 - 2 alpha)]% confidence interval
> for the difference to lie within the margin), and [power]% power was specified. The equivalence
> margin of +/-[delta] was justified as follows: [margin rationale]. The required sample size was [n
> phrase]. Reference: [Schuirmann 1987; Phillips 1990; Julious 2004].

The proportion version reads "assuming proportions of [p1] ([group 1]) and [p2] ([group 2]) (an
assumed true difference p1 - p2 of [d]) and an equivalence margin of ..." and cites Blackwelder 1982,
Chow, Shao & Wang 2003 and Julious & Campbell 2012.

**cluster_mean / cluster_prop**

> Sample size for cluster-randomised trial, two means (two-sample N x design effect) was calculated
> for [outcome], assuming [group 1] and [group 2] means of [m1] and [m2] with a pooled SD of [sd], an
> intracluster correlation coefficient of [ICC] and a mean cluster size of [m]; the individually
> randomised sample size ([n_I] per group) was multiplied by the design effect 1 + (m - 1) x ICC =
> [DE] and the number of clusters per group obtained by dividing by the cluster size and rounding
> up, using [pwr engine] with design-effect inflation. A [two]-sided significance level of [alpha] and
> [power]% power were specified. The required sample size was [N] analysable participants ([n1] per
> group) in [K] clusters ([k] per group, [m] participants per cluster)[; allowing for D% anticipated
> dropout/non-response of individual participants, R will be enrolled]. Reference: [engine
> citation; Donner & Klar 2000; Hemming et al. 2011; Eldridge et al. 2006].

With `--n-clusters` the middle clause reads "...and [k] clusters available per group; the cluster
size was the smallest whole number for which the participants per group meet the individually
randomised requirement ([n_I] per group) multiplied by [the design effect] (mean cluster size [m])".
A non-zero `--cv-cluster` switches the design-effect text to `1 + ((cv^2 + 1) x m - 1) x ICC` and names
the coefficient of variation.

**repeated_measures**

> Sample size for repeated measures, mean of follow-ups adjusted for baseline (ANCOVA) was calculated
> for [outcome], assuming a between-group difference of [diff] in the mean of [k] follow-up
> measurements, an SD of [sd] per measurement and a common correlation of [rho] between any two
> measurements, analysed by analysis of covariance adjusted for the baseline measurement (variance
> factor [lambda] relative to comparing single measurements), using Frison-Pocock ANCOVA variance
> factor, normal approximation (cross-checked by generalised least squares and a t-test). A [two]-sided
> significance level of [alpha] and [power]% power were specified. The required sample size was [N
> phrase]. Reference: [Frison & Pocock 1992; Borm et al. 2007].

**survival_ni**

> Sample size for two-group survival, non-inferiority on the hazard ratio (Schoenfeld events) was
> calculated assuming a true hazard ratio of [HR] (test versus control) and a non-inferiority margin
> of a hazard ratio of [margin] (H0: HR >= [margin] versus H1: HR < [margin]) and an anticipated
> pooled event probability of [p]% over the planned follow-up, using gsDesign::nEvents with a non-unit
> null hazard ratio (Schoenfeld 1981). A one-sided significance level of [alpha] and [power]% power
> were specified for the test of non-inferiority. The non-inferiority margin of a hazard ratio of
> [margin] was justified as follows: [margin rationale]. The required sample size was [events] events;
> [N] analysable participants ([n1] per group). Reference: [Schoenfeld 1981; Jung et al. 2005; Chow,
> Shao & Wang 2003].

## What never appears in a generated sentence

- **"P = 0.000" or any P value at all** -- this module never fits a model or computes a P value; it
  plans a sample size before data exists. If a draft ever mentions a P value from THIS module, that
  is a bug.
- **"two-sided" on a non-inferiority/superiority design** -- these are structurally one-sided; see
  the note under "Two-sample mean, non-inferiority/superiority" above.
- **A total N for `survival_logrank` without `--event-prob` having been given** -- the sentence
  explicitly says the total was not computed rather than silently omitting the N phrase.
- **A raw R/package argument name substituted for a human-readable description** -- `--pm-args`
  values ARE pmsampsize's own argument names by design (see `references/formulas.md`'s note on
  why), so `parameters = 30` etc. appear verbatim in the prediction-model sentences; this is a
  deliberate exception, not an oversight, because those are also the names a reader trying to
  reproduce the calculation in R needs to see.
- **"The required sample size was a total sample size of N"** -- the redundant double "sample
  size" an earlier version of this module produced; the n-phrase now always says "N analysable
  participants/pairs" instead.
- **A per-arm/per-subgroup split whose parts do not sum to the total printed beside them** --
  `survival_logrank`'s `n1`/`n2`, `diagnostic_auc`'s disease-status split, and every
  `*_recruit` column are each DEFINED as the sum of their own already-ceilinged components, never
  computed independently from a separately-rounded total; see the comments at
  `ss_survival_logrank()`/`ss_diagnostic_auc()` in `samplesize_engines.R` and `recruit_n` in
  `run_samplesize.R`.
- **An allocation-ratio clause that does not match the declared `--ratio`** -- a nonsensical
  reduced fraction like "124:123" or "313:625" from GCD-reducing two independently-rounded arm
  sizes; `.ratio_phrase()` now falls back to the declared ratio (or suppresses the clause) when the
  reduction is not a small, readable integer pair.
