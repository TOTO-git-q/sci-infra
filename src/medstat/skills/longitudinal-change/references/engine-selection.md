# Engine selection, random effects, degrees of freedom, baseline handling

The four "consensus rulings" this module hard-codes, transcribed from
`research/phase2/P2-longitudinal-change.md` secs 3-6 (all numbers there are
from a re-run experiment or a verified PMID quote; this file is the
hand-transcribed operational summary skill-writers and users actually need
while running the CLI, not a re-derivation).

## A. LMM vs GEE vs MMRM vs svyglm

| Outcome | Target effect | Missingness | First choice | Alternate / sensitivity |
|---|---|---|---|---|
| continuous | either (marginal == conditional for gaussian) | MCAR/MAR | `--design trial` -> `mmrm` (UN); `--design cohort` -> `lmer` | the other one; numerically near-identical in this module's own worked example (P2 sec 7.2: point estimates agree to 3 decimals, only SE/df differ by covariance structure) |
| continuous | either | MNAR suspected | MMRM/LMM + a pattern-mixture sensitivity analysis (route to `missing-data`) | delta-adjustment (also `missing-data`) |
| binary / count | population-averaged (public-health, "did the population risk change") | MCAR | `--engine gee` | `--engine glmm` if a conditional interpretation is also wanted (the two differ by design) |
| binary / count | population-averaged | MAR | weighted GEE or MI+GEE (route to `missing-data` for the MI arm) | `--engine glmm` if a conditional interpretation is acceptable (likelihood-based, valid under MAR for the outcome given the fitted covariates) |
| binary / count | subject-specific ("this person's own risk after treatment") | MCAR/MAR | `--engine glmm` (`lme4::glmer`, binomial/Poisson; `--family nbinom2` through `glmmTMB` for overdispersed counts) | `--engine gee` for the marginal quantity -- NOT a like-for-like check: the conditional OR/IRR is expected to be further from 1 |
| any | individual trajectories / BLUPs needed | any | `lmer`/`glmer` (GEE has no random effects to extract) | -- |
| any | cluster count < 40 | any | `lmer`/`mmrm` | GEE + CR2 (informational only in this engine version -- see `troubleshooting.md`) |
| any | complex survey design declared (weights/strata/PSU) | any | `--engine svyglm` (forced automatically) | -- |

A binary/count outcome's ratio (OR/IRR) is **population-averaged** from
`gee`/`svyglm` and **subject-specific** from `glmm` (`glmer` semantics) --
these are not numerically interchangeable for a non-linear link (P2 sec 3.1:
a synthetic worked example showed a 2.3x gap between the two on the same
data). The Methods draft always states which one a run produced; never
report a bare "OR" without that qualifier.

### The GLMM route in detail (`--engine glmm`, binary or count)

- **Model.** `lme4::glmer()` with `binomial` (logit) or `poisson` (log) and a random intercept per
  subject (`--random intercept`, the default) or a random intercept + time slope with an
  unstructured correlation (`--random slope`, needs K >= 3; the slope uses follow-up time rescaled
  to [0, 1], which is only a reparametrisation of the correlated model and keeps `bobyqa`
  well-conditioned). Fixed effects mirror `fit_gee()`: group x factor(time) [+ baseline] [+ `--covars`].
  `--time-type continuous` is not implemented for glmm (visit is a factor so every visit has a
  contrast).
- **Optimizer / quadrature.** `bobyqa`, `maxfun = 2e5`, `nAGQ = 1` (Laplace). Raising `--nagq`
  (adaptive Gauss-Hermite, random-intercept models only) removes the Laplace error that matters for
  a binary outcome with few events per subject or a large random-intercept variance, at a cost that
  grows with the number of nodes; lme4 refuses it for a random slope, and so does this engine.
- **Estimand.** The group x time contrasts are on the link scale and exponentiated: subject-specific
  OR/IRR, conditional on the random effects. The EMM table and figure are probabilities/rates for a
  subject whose random effects are zero (not population averages); with `--offset`, rates are per one
  unit of exposure (`emmeans(..., offset = 0)`); ratios are unaffected by the offset.
- **Inference.** Wald z, asymptotic (a GLMM has no Kenward-Roger/Satterthwaite). The omnibus
  interaction is `emmeans::joint_tests()` on the same model.
- **Counts.** `--offset NAME` takes a column of positive exposure and uses `log()` of it. LC-13 flags
  a Poisson GLMM with Pearson chi-square / residual df > 1.5; the fix is `--family nbinom2`
  (`glmmTMB`, type-2 negative binomial, variance mu + mu^2/theta).
- **No automatic alternate-engine re-fit.** For every other engine a borderline P (LC-04) triggers an
  alternate-engine table; for glmm the only comparable engine is GEE, which estimates a different
  quantity, so putting it beside a conditional OR would manufacture an apparent disagreement. LC-04
  still reports the band and points to `--nagq`/`--random`/`--family` as the real robustness probes.
- **Survey designs.** There is no design-weighted GLMM here: a declared survey design is fitted by
  `svyglm`, and `--engine glmm` with survey flags is refused (`MS_NOT_IMPLEMENTED`).

## B. Random-effects structure (cohort / `--engine lmer` only)

`--time-type factor` (P2's "writeup A") defaults to a random INTERCEPT
only. `--time-type continuous` (P2's "writeup B") defaults to a random
INTERCEPT AND SLOPE once K > 2 timepoints, following this fallback chain
(rule `LC-03`, never pre-emptive, only on an actual degenerate fit):

```
K <= 2                    -> intercept only (a slope is unidentifiable; rejected with MS_INVALID_RANDOM_EFFECTS if requested)
K == 3, slope requested   -> attempted, with a warning (rule LC-03: little residual information beyond the intercept model)
K >= 3, time continuous   -> attempt (1 + time | subject)
  degenerate?              -> attempt (1 + time || subject)  [uncorrelated]
    still degenerate?      -> fall back to (1 | subject), AND additionally run
                               an unstructured-covariance (nlme::gls) sensitivity fit,
                               reported in tables/*_engine_sensitivity.md
```

"Degenerate" is the union of THREE criteria (rule `LC-03b`), never
`lme4::isSingular()` alone -- that function alone misses a fit with a
random-effects correlation of -0.99995 (P2 sec 7.7):

```r
degenerate <- lme4::isSingular(m, tol = 1e-4) ||
              any(abs(re_corr) > 0.99, na.rm = TRUE) ||
              length(m@optinfo$conv$lme4$messages) > 0
```

Why the fallback-to-UN matters: on a worked dataset where the true
random-slope variance was 0, all three random-effects models (intercept,
correlated slope, uncorrelated slope) agreed the interaction was not
significant (P ~ 0.051), while the unstructured-covariance `gls` fit on the
same data disagreed (P = 0.033) -- reporting only the fallback model's
number would silently hide a legitimate alternative analysis that flips the
conclusion at alpha=0.05 (P2 sec 4.4).

A subtler failure mode `LC-03b` also guards against: a random-intercept
model forces the SAME standard error onto every timepoint (compound
symmetry), which is correct on average but wrong at any specific timepoint
when subjects' true rates of change vary. In a 1000-repetition simulation
with a real (non-zero) random-slope variance, the random-intercept model's
GLOBAL interaction test held the nominal Type I error rate (0.050) at every
variance level tested -- but the SAME model's Type I error at the LAST
timepoint alone reached 11.5% (2.3x nominal) at moderate heterogeneity and
15.0% (3x) at higher heterogeneity, while the first timepoint was
simultaneously conservative (P2 sec 4.3). **A clean global interaction test
is not evidence the random-intercept structure is adequate for the
per-timepoint table** -- and the per-timepoint table, not the global test,
is what most papers report as the primary result.

## C. Degrees-of-freedom method

| `--design` | Engine | Default `--df-method` | Why |
|---|---|---|---|
| trial | mmrm | `Kenward-Roger` | pharma-industry norm; Earley et al. 2019/2020 (PMID 31628698) states it verbatim as the trial's own Methods sentence |
| cohort | lmer | `Satterthwaite` | `lmerTest`'s own default; Luke 2017 (PMID 27620283) found KR and Satterthwaite both hold the nominal Type I rate, LRT and t-as-z do not |

Never `LRT` or `t-as-z` for a fixed-effect P value (both this module's
engine and the literature agree, P2 sec 5.1) -- `t-as-z` moved a P value
from 0.0507 to 0.0455 on the same model in this report's own small-sample
experiment, crossing the conventional 0.05 line in the wrong direction
(anti-conservative).

**The SAME covariance structure choice changes the df by roughly 3x**: a
homoscedastic structure (`cs`/`ar1`) shares one variance parameter across
all timepoints and gets ~300 KR df on a worked 480-row dataset; a
heteroscedastic one (`us`/`csh`/`ar1h`/...) gets ~105-110 df on the exact
same data (P2 sec 5.3). This is not a bug in either engine -- if two papers
using the same sample size report KR df differing by 3x, check which
covariance structure each used before assuming one of them made an error.

`emmeans::joint_tests()` (the omnibus interaction test) and
`emmeans::contrast()` (the per-timepoint table) can silently disagree on
their own df approximation if called through two different code paths
(`anova()` vs `emmeans()`) -- this engine always uses the emmeans pair for
both, specifically to avoid that (rule `LC-08`).

## D. Baseline handling

| `--design` | Default | What it means | Never |
|---|---|---|---|
| `trial` | **required, no default** (`--baseline-handling ancova` or `none`) | `ancova`: baseline + baseline-by-visit as covariates, treatment main effect + treatment-by-visit as the estimand (Dinh & Yang 2011's strategy 5, PMID 21391005; the Earley et al. canonical MMRM recipe) | `none` (baseline in the outcome vector with a treatment main effect) -- flips the SIGN of the treatment effect under baseline imbalance; blocked by QC rule `LC-01` unless `--force` |
| `cohort` | `none` | the first measurement is data, not something to residualise out | applying the RCT rule by default -- Twisk 2018 (PMID 29696162): "the adjustment for baseline differences ... is only necessary in RCTs"; "differences at the first measurement ... mostly reflect real differences" |

ANCOVA (baseline as covariate) and "analyse the change score with baseline
as a covariate" are the SAME model algebraically (Twisk 2018's proof,
reproduced numerically to 1e-8 in the source report, P2 sec 6.2) -- this
module does not offer a separate "change-score" mode because it would be
the identical fit with a shifted intercept. `--outcome-scale change` is
therefore not a separate code path if it is ever added; it changes only
what the EMM table's LEVEL means, not any estimate in the differences
table.

`--baseline-handling clda` (constrained longitudinal data analysis) is
**not automated in this engine version** (`MS_NOT_IMPLEMENTED`) -- it needs
the baseline value stacked into the outcome vector as its own timepoint
with no group main effect, a genuinely different model build than ANCOVA,
and the source report's own literature review found its claimed efficiency
edge over ANCOVA did not replicate on a worked example (cLDA's SE was
~2% *larger* than ANCOVA's despite using more subjects, P2 sec 6.4) and is
disputed in the literature (Kenward, White & Carpenter 2010, PMID
20527014, commenting on Liu et al. 2009, PMID 19610129). Use `ancova`.
