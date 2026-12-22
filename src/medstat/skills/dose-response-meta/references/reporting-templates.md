# Reporting templates

Verbatim sentence shapes the engine actually produces (`scripts/drmeta_report.R`), the mandatory
DR-06/DR-02/etc. templates the module's own spec names word-for-word, and the short, PMID-verified
quotes from the methods literature they are built on. Numbers below are illustrative; the engine
fills real ones from the fitted model. Regenerate the draft rather than hand-editing a number.

Method basis throughout: `research/phase2/P2-dose-response-meta.md` (this module's own spec).

## Methods

**Opening statement** (always present; names the method in full, never abbreviated - see the NEVER
list below):

> Dose-response meta-analysis was performed using the method of Greenland and Longnecker (PMID
> 1626547), which reconstructs the within-study covariance among the log relative risks from each
> study's reported group sizes, event counts, and confidence intervals, rather than treating
> exposure-category contrasts sharing a common referent as independent observations.

**Linear shape:**

> A linear dose-response model (per 1 cups/day) was fitted with a two-stage random-effects
> approach (REML), first estimating each study's own trend then pooling trend estimates across
> studies.

**Non-linear shape** (knot count/percentiles/values and proc are all filled from the run, never
hand-typed):

> A restricted cubic spline model with 4 knots (percentiles 5%/35%/65%/95% of the pooled,
> unweighted distribution of reported dose groups; knot values 0/0.995/3.5/7.5 cups/day) was
> fitted using a one-stage (Crippa et al., PMID 29742975) random-effects approach (REML).
> Non-linearity was tested with a joint Wald test on the spline's non-linear term(s).

**Reference dose / centering:**

> The reference dose was set at 0 cups/day (pre-specified); models were centered on each study's
> own referent dose group (center=TRUE, the package default) and fitted without an intercept, as
> is required for a set of contrasts against a study-specific referent.

**Heterogeneity definition** (fixed wording, `declare_template("drm.i2_definition", ...)`; P2 sec
6.1, DR-08):

> Between-study heterogeneity was quantified with I-squared computed as (Q - df)/Q.

**One-stage heterogeneity substitute** (only when the primary model is one-stage; P2 sec 6.2,
MUST #10):

> Because the primary model was fitted with a one-stage approach, between-study Cochran Q and
> I-squared are not produced (they are defined only for the two-stage model); heterogeneity
> across the exposure range is instead summarized with the variance partition coefficient.

**Goodness of fit** (two-stage primary only; P2 sec 6.3, MUST #11):

> The two-stage model's goodness of fit was assessed with a deviance test and a generalized
> R-squared (Discacciati et al., PMID 26679736).

**Publication bias, k >= 10** (P2 sec 6.4, MUST #12):

> Publication bias was assessed on the study-specific linear dose-response slopes from the first
> stage of the two-stage analysis (the pooled non-linear curve has no funnel-plot representation),
> using Egger's regression test under both a weighted-least-squares (model="lm") and a
> mixed-effects meta-regression (model="rma") specification, Begg's rank correlation test, and
> trim-and-fill.

**Publication bias, k < 10** - fixed sentence, `declare_template("drm.pub_bias_skipped", ...)`
(P2 sec 6.4, DR-10; this is the one place the project's "never refuse to compute a number the
field expects" rule has a documented exception, because the field itself expects "not assessed"
below k=10):

> Publication bias was not formally assessed because fewer than 10 studies contributed to the
> linear trend.

**Sensitivity analyses:**

> Sensitivity analyses comprised: knot-count sensitivity (nk=3/4/5, both feasible proc settings);
> reference-dose sensitivity (0, 2); dose-assignment sensitivity for open-ended exposure
> categories (multipliers 1.1/1.2/1.5 applied to the lower bound of the highest open category);
> and leave-one-study-out re-estimation of the linear trend.

## Results

**Linear trend** (Q/I2 clause omitted entirely, not shown as "NA", when the primary model is
one-stage):

> RR 0.968 (0.958-0.978) per 1 cups/day (P < 0.001), based on 22 studies (Cochran Q=77.01, df=21,
> P < 0.001; I-squared=72.7%).

**Non-linearity test:**

> The non-linearity Wald test (chi-square=24.45, df=1) gave P < 0.001.

**Nadir/extremum + flat interval - `declare_template("drm.nadir_flat", ...)`, the module's
verbatim DR-06 template (P2 sec 4.4). This is the exact wording the spec's MUST list requires; do
not paraphrase it into a bare point estimate:**

> The lowest predicted risk was observed at 4.21 cups/day (RR 0.8257, 95% CI 0.7902-0.8627);
> predicted risk was within 1% of this minimum across 3.16-5.44 cups/day.

Continuous-outcome analog (worded for a mean difference, never "RR"/"risk" - see the NEVER list):

> The highest predicted response was observed at 16.3 mg/day (mean difference 9.9038, 95% CI
> 7.0451-12.7625); predicted response was within 1% of this maximum across 14.3-18.8 mg/day.

**Knot-sensitivity instability flag** (only appended when DR-07 triggers, i.e. the P<0.05 call
flips somewhere across nk=3/4/5; P2 sec 5.3, MUST #7, NEVER #5):

> Note: this non-linearity conclusion was NOT stable across the knot-count sensitivity grid
> (nk=3/4/5) - see tables/knot_sensitivity.* before treating the P value above as definitive.

**VPC sentence - `declare_template("drm.vpc_sentence", ...)`, verbatim DR-06-adjacent template
(P2 sec 6.2). Never rewritten as "I2=28%":**

> Between-study heterogeneity varied across the exposure range (variance partition coefficient
> 0.005-0.916, median 0.244).

**Highest-vs-lowest + its MANDATORY footnote - `declare_template("drm.highest_vs_lowest_footnote",
...)`, verbatim DR-02 template (P2 sec 3.3). Never ships without this footnote attached:**

> For comparison with earlier reviews, the pooled highest-vs-lowest-category RR was 0.871
> (0.839-0.903) (I-squared=11.7%, k=22). The highest exposure category corresponded to 2.25-9.5
> cups/day across studies (median 6.5); this pooled estimate therefore contrasts different
> absolute doses in different studies and is presented for comparability with earlier reviews
> rather than as the primary dose-response result.

**Publication bias results, k >= 10:**

> Egger's test showed P = 0.162 under model="lm" and P = 0.005 under model="rma"; Begg's rank
> correlation test gave P = 0.054.

## Figure legend

> **Figure. Pooled dose-response curve.** Solid line: pooled relative risk; shaded band: 95%
> confidence interval. The curve is anchored at 1.0 (or 0 for a mean-difference outcome) at the
> reference dose of 0 cups/day. A histogram/rug of the pooled dose distribution across included
> studies is shown along the x-axis.

**Funnel plot caption - `declare_template("drm.funnel_caption", ...)`, verbatim DR-10 template
(P2 sec 6.4). Never captioned as if the funnel were drawn on the pooled non-linear curve itself:**

> Funnel plot of the study-specific linear dose-response slopes (log RR per cups/day) obtained
> from the first stage of the two-stage analysis; the pooled non-linear curve cannot be
> represented in a funnel plot.

## Short verbatim quotes the engine's prose is built on

Each <=15 words, PMID/DOI-verified by `research/phase2/P2-dose-response-meta.md` (its own sec
0.5 has the full citation list; quoted again here only so a skill user does not have to open that
much longer report to see the load-bearing sentence behind a design choice).

- Greenland & Longnecker's own framing of the problem GL solves (PMID 1626547, *Am J Epidemiol*
  1992;135:1301-9): "Meta-analysis often requires pooling of correlated estimates to compute
  regression slopes."
- Crippa et al.'s one-stage rationale (PMID 29742975, *Stat Methods Med Res* 2019;28:1579-1596):
  "typically excludes those studies with less than three exposure groups."
- Orsini et al. on ignoring within-study correlation (PMID 22135359, *Am J Epidemiol*
  2012;175:66-73): "gave biased confidence intervals for the trend."
- Orsini et al. on dose assignment (same PMID): doses are "typically taken at the midpoint of the
  range of each exposure group."
- Discacciati et al. on goodness of fit being skipped in practice (PMID 26679736, *Res Synth
  Methods* 2017;8:149-160): "rarely, if ever, assessed in practice."
- Filippini et al.'s justification for a one-stage primary analysis in a *Circulation* paper
  (PMID 33586450): "the lack of random-effects dose-response statistical models that can include
  2-arm comparisons."
- Shim & Lee's operational, NOT engine, phrasing for a non-significant Wald test (PMID 30999740,
  *Epidemiol Health* 2019;41:e2019006) - "the null hypothesis is accepted" - is explicitly
  banned from this module's own Results prose (see NEVER below); the engine always writes "no
  evidence of departure from linearity" instead.

## MUST / NEVER quick reference for anyone editing `drmeta_report.R` by hand

- **MUST** write the method's full name, "the method of Greenland and Longnecker" - never
  "GL method" alone on first mention, and never "generalized least squares method" as a stand-in
  for it (P2 sec 10: a real, common Chinese-literature imprecision this module corrects).
- **MUST** attach the DR-02 footnote to every highest-vs-lowest table/sentence; **MUST** attach
  the DR-06 flat-interval clause to every nadir/extremum sentence; **NEVER** ship either as a bare
  number.
- **NEVER** write "the null hypothesis is accepted" (Shim & Lee 2019's own teaching phrasing, not
  a phrasing to reuse) - write "no evidence of departure from linearity."
- **NEVER** print "Cochran Q=NA, I-squared=NA%" for a one-stage-fitted linear trend - omit the
  parenthetical entirely (P2 sec 2.4).
- **NEVER** use "RR"/"risk" language for a continuous (mean-difference) outcome's extremum
  sentence - "highest predicted response," not "lowest predicted risk."
