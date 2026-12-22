# Method notes: the decisions behind the engine, and why

Distilled from `research/phase2/P0-trend-analysis.md` (S = section number there); read that report
for the full derivations, simulation code, and literature citations. This file records what a
skill *user* needs to know to defend a choice to a reviewer, not the full scoping work.

## Why three trend-test encodings, not one

`svyglm(y ~ cycle, design)` can encode `cycle` three ways, and each answers a different question
(S1.1):

| Encoding | df | Answers |
|---|---|---|
| Continuous index (`cycle_idx`) | 1 | Is there a straight-line trend, and what is its slope? |
| Orthogonal polynomial (`contr.poly`) | k-1, linear term readable alone | Same linear question, plus how much curvature is left over |
| Unordered factor + `regTermTest` | k-1 | Is there *any* difference between cycles at all? |

The engine runs all three because a real, non-monotonic pattern can make the first two both look
null while the third is extremely significant. S1.2 constructs a symmetric up-then-down series
(net linear slope exactly zero by design) where the 1-df linear test gives P=0.849 while the 9-df
omnibus test gives P=1.6x10^-19 - reporting only the linear test here would print "no trend" for a
pattern that changed dramatically. `_results.json`'s `trend_discordant` flag catches this
mechanically; do not silently pick the more convenient of the two numbers.

**Family is hardcoded**, not exposed: `quasibinomial()` for a binary outcome, `gaussian()` for
continuous. Under a `svydesign()` object, `binomial()` and `quasibinomial()` give numerically
identical point estimates and standard errors (S1.3 - the design-based variance dominates, not the
model's working likelihood); quasi- only avoids a spurious non-integer-successes warning. Exposing
this as a flag would be a knob that cannot change the answer but invites the question anyway.

## Age standardization: the direct method, and why it is not optional

Standardized rate = sum_a(observed rate in age group a x standard-population count in group a) /
total standard-population count. This is the same formula NCHS and Japan's MHLW both publish (S2.1,
S8.1) - it is a genuinely universal convention across the two data-source families this skill
targets, not a US-specific choice.

**Skipping it is not a neutral simplification.** S2.2 built two survey cycles with the *true*,
age-specific rate held identical across both cycles by construction (so the true change is exactly
zero), but let the sampled age structure drift older in the second cycle (simulating cohort aging
or a recruitment-mode change). The unstandardized weighted rate still moved +3.15 percentage
points; the age-standardized rate moved +0.91 points with a 95% CI that correctly crossed zero.
71% of the naive "signal" was pure age-structure drift. If `--age-var` is not supplied, the
engine's drafted Methods says the reported estimates are crude - preserve that sentence rather
than deleting it as boilerplate.

**Variance formula treats standard-population weights as known constants**:
`Var(standardized) = w' V w`, where `V` is the full design-based covariance matrix of the
age-group estimates (`svyby(..., svymean, covmat = TRUE)`). Age groups share PSUs, so their
estimates are correlated and the off-diagonal terms must be kept; this matches
`survey::svystandardize()` and SUDAAN's DIRECT standardization. (An earlier version used the
diagonal-only `sum_a w_a^2 * Var(rate_a)` and wrongly described it as the NCHS convention.) The
standardized CI is Wald with a t critical value on design degrees of freedom; the crude per-cycle
prevalence CI is Korn-Graubard (`svyciprop(method = "beta")`), and a crude per-cycle mean uses t
on design degrees of freedom.

**Renormalization when the data do not span all 19 groups** (e.g., an adults-only sample starting
at 20): the engine renormalizes the standard-population weights to sum to 1 over the age groups
actually present and sets `renormalized = TRUE` in the output table. A renormalized standardization
answers "how did this adults-only population's age structure-adjusted rate change," not "how did
this measure change relative to the full 2000 U.S. population" - the two are not numerically
comparable to a standardization run on a dataset that does span all 19 groups, and the distinction
belongs in the Methods, not just the CSV footnote.

## Joinpoint: what the engine will and will not fit

**Operates on the cycle-level summary series, not individual rows.** No weighted/design-based
implementation of segmented regression exists in `segmented` 2.2.1 (S3 checked); this also mirrors
how the NCI Joinpoint Regression Program is normally driven in practice (annual rate + SE as
input). The regression is inverse-variance weighted on the log scale (giving a genuine
percent-change/APC interpretation) whenever every point estimate is positive, falling back to the
raw scale with a warning otherwise.

**Breakpoint-count selection is always `selgmented(type="bic")`.** `type="score"`/`"davies"`
(hypothesis-test-based sequential selection) is a documented dead end past two candidate
breakpoints in `segmented` 2.2.1: it either errors outright (`Kmax>2 is not (yet?) allowed with
hypothesis testing procedures`) or, more dangerously, runs without error and silently returns `NA`
breakpoint positions (S3.2). This is not a workaround this engine invented; it is avoiding a known
package limitation.

**Segment-count ceiling: every segment must keep >=2 residual degrees of freedom.** S3.2's
sharpest example: fit a single breakpoint to only 4 data points, and `segmented()` does not refuse
- it returns a point estimate, and `confint()` silently returns `NaN, NaN`. A careless read
publishes the point estimate and never notices the interval is undefined. The engine backs off the
requested breakpoint count until `confint()` returns all-finite values, or gives up and reports the
plain linear trend with a stated reason.

**The AAPC has two defensible answers, not one** (S3.3, the most load-bearing finding in the whole
report). Two formulas exist in active, mutually citing use:

1. **Clegg et al. 2009** (PMID 19856324) - the NCI/Joinpoint-software convention. Treats breakpoint
   *locations* as fixed, known constants; `Var(AAPC) = sum_j w_j^2 * Var(slope_j)`, weights being
   each segment's share of the total study period.
2. **`segmented::aapc()`** (source-code confirmed, S3.3) - a full joint delta method that also
   propagates the breakpoints' own estimation uncertainty and their covariance with the segment
   slopes. This is not an alternate implementation of the same formula; `segmented`'s author
   (Muggeo) published a formal comment on the Clegg paper (Stat Med 2010;29(18):1958-1960, PMID
   20680988) specifically disputing its treatment of this covariance term.

A 400-simulation head-to-head (S3.3) found `segmented::aapc()`'s own CI achieves only 88.0% nominal
coverage (narrower, mildly anti-conservative) while the hand-rolled Clegg formula achieves 100.0%
(wider, conservative) - **neither hits 95% exactly, and the direction of the miss is not something
either formula's documentation states plainly.** Report both numbers with their formula named; do
not average them, and do not silently drop one.

## Age-period-cohort: what is knowable and what is not

`age`, `period` (calendar time), and `cohort` (birth year) satisfy `cohort = period - age`
identically for every observation - a perfect linear dependency. S4.2 fit `Epi::apc.fit()` on data
constructed with a *known* linear period slope and a *known*, different linear cohort slope (no
curvature in either): two parameterizations that assign the shared linear trend differently between
period and cohort produced **byte-for-byte identical deviance, AIC, and degrees of freedom**. The
data cannot distinguish them - not a software limitation, a property of the design.

What the data *can* answer: the net drift (period slope + cohort slope, which is identified even
though the two pieces are not) and two curvature tests (does period deviate from a straight line
beyond the net drift; does cohort). This skill does not have an `--apc` mode in `run_trend.R`
because "how much did the trend rise because of period versus because of cohort" is not a number
this method can honestly hand back - if the question comes up, report net drift plus the two
curvature tests via `Epi::apc.fit()` directly, and say plainly that any period/cohort split beyond
that depends on an unverifiable identifying assumption (the "intrinsic estimator" approach forces
one anyway; its assumption is a geometric artifact of the age/period bin widths chosen, not a
biological or demographic fact - see S4.3).

## e-Stat / NHNS cross-national comparisons

Japan's NHNS publishes only aggregate, already-age-standardized tables (six broad age bands using a
2010-census-based standard population, not the 2000 U.S. 19-group table) - individual-level
microdata requires a formal Statistics Act application process with no guaranteed approval and no
data export from the government's own analysis environment (S8.2). A defensible "US vs. Japan BMI
trend" comparison is therefore two independently run, independently standardized national trend
analyses presented and discussed side by side - not one pooled `svydesign()` object (S8.3). NHNS
also has two explicit non-comparable-year breaks worth knowing about in advance: a "national
correction value" methodology change starting the 2016 survey round, and complete suspension of
data collection in 2020 and 2021 (not a partial/reduced collection like NHANES's 2017-March 2020
file - a full two-year gap, per the report the government's own tables skip over rather than
interpolate).
