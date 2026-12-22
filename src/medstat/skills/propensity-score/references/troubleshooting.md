# Troubleshooting / evidence behind the hard rules

Numbers and bugs found while building this module (verified on `MatchIt::lalonde`, the same
dataset `research/phase2/P2-propensity-score.md`'s own experiments used, so every number here
can be cross-checked against that report). If a number in this file and a number in
`P2-propensity-score.md` disagree, re-run `tests/run_smoke_test.R` before trusting either -
several checks in that file assert this engine reproduces the report's reference numbers to a
tight tolerance.

## 1. The caliper-scale bug (why `link="linear.logit"` is non-negotiable)

`MatchIt::matchit(caliper = 0.2)` with the package's OWN DEFAULT `link = "logit"` applies the
caliper on the probability-scale SD of the propensity score, not the logit-scale SD Austin 2011
(PMID 20925139) specifies. On `lalonde`:

| `link=` | scale of `$distance` | `sd($distance)` | effective caliper (`0.2 * sd`) | n matched |
|---|---|---:|---:|---:|
| `"linear.logit"` (this engine) | logit(PS) | 1.80451 | 0.36090 | 234 |
| `"logit"` (MatchIt's default) | PS (probability) | 0.29031 | 0.05806 | 226 |

A 6.2x scale difference, and MatchIt does not warn - it applies exactly the caliper you asked
for, on whichever scale `distance` happens to be. `run_psm()` (`scripts/ps_core.R`) hard-codes
`distance="glm", link="linear.logit"` and additionally asserts at runtime that `$distance` is not
bounded to `[0,1]` and that its SD matches an independently-fit `qlogis(ps)` - failure raises
`MS_INVALID_CALIPER` rather than silently reporting a caliper on the wrong scale.

**A real bug found while wiring this up**: when a sampling weight is declared, `run_psm()` MUST
also pass that (already mean-1-normalised) weight to `matchit(s.weights=)`. Without it, MatchIt
fits its own internal PS with a DIFFERENT (unweighted) `glm()` than the one this engine's own
`fit_ps_model()` fit, and the two `sd(logit PS)` values disagree by a percent or two - enough to
trip the `MS_INVALID_CALIPER` sanity check as a false alarm. Verified while building
`run_ps.R`'s complex-survey-plus-matching path; the fix is in `run_psm(s_weights_norm=)`.

## 2. cobalt's own defaults are not the ones this module uses

`cobalt::bal.tab()`'s defaults are `binary="raw"` (reports a raw proportion difference, not a
standardised mean difference) and `s.d.denom="treated"`. On `lalonde`'s `married` covariate,
post-match:

| call | value | "< 0.1"? | "< 0.25"? |
|---|---:|---|---|
| `bal.tab()` default (`binary="raw"`) | 0.1111 | fail | pass |
| `binary="std", s.d.denom="treated"` | 0.2837 | fail | **fail** |
| `binary="std", s.d.denom="pooled"` (this engine) | 0.2475 | fail | pass (borderline) |
| `tableone::ExtractSmd()` (pooled, recomputed within-sample) | 0.2667 | fail | **fail** |

A 2.6x spread, and the pass/fail verdict on the 0.25 line flips depending on which of these you
happen to call. `balance_table()`/`make_love_plot()` always pass `binary="std",
s.d.denom="pooled"` explicitly; nothing in this module calls `bal.tab()`/`love.plot()` with
default arguments.

## 3. P values do not measure balance - a demonstration, not just a citation

Same underlying imbalance (`married`, pooled SMD = -0.2678, unchanged), only the sample size
changes:

| sample | n | SMD (unchanged) | chi-square P |
|---|---:|---:|---:|
| matched sample, 1/3 subsample | 78 | -0.2678 | 0.164 |
| matched sample (as matched) | 234 | -0.2678 | 0.061 |
| matched sample, replicated 10x | 2340 | -0.2678 | 1.9e-10 |

The SMD never moved; the P value moved from "not significant" to "P < 1e-9" purely from
duplicating rows. `tables/balance.csv` (post-match/post-weight) never computes a P value for this
reason (PS-04).

## 4. The overlap-weighting exact-balance assertion needs a RELATIVE tolerance, not an absolute one

Overlap weighting's exact-balance property (Zeng/Li/Wang/Li 2021, PMID 33174296) holds to
floating-point precision when the PS is logistic and correctly specified. On `lalonde`, the
raw weighted-mean differences by covariate are:

```
age       -1.227e-08   married   -1.133e-09   re74   -1.645e-05   re75   -2.708e-06
```

`age` and `married` comfortably clear an absolute `< 1e-6` bar; `re74` (measured in dollars, SD
on the order of several thousand) does NOT - `-1.645e-05 > 1e-6` in absolute terms, even though
the property genuinely holds. `assert_overlap_balance()` therefore checks
`abs(diff) / sd(covariate)` against `1e-6`, not the raw difference - on `re74` this comes out
around `3e-9`, comfortably under the threshold. An absolute check would have produced a false
positive on every dollar-valued (or otherwise large-scale) covariate in this exact reference
dataset.

**Under a declared complex survey design**, the guarantee is on the SAMPLING-WEIGHT-TIMES-
OVERLAP-WEIGHT combination, because the PS itself was fit with the sampling weight informing it
(`WeightIt::weightit(s.weights=)`). Checking the bare overlap weight against a survey-weighted PS
fit fails this assertion on realistic numbers (1-4% relative, not noise) - `run_ps.R` computes
the combined check weight (`overlap_weight * raw_survey_weight`) before calling
`assert_overlap_balance()`, matching the same combination it later feeds `svydesign()`.

## 5. `WeightIt::weightit(s.weights=)` does NOT bake the sampling weight into `$weights`

Verified empirically (not documented anywhere obviously enough to trust without checking):
fitting `weightit(..., s.weights = "sw_const")` with a CONSTANT sampling weight of 5 produces
`$weights` numerically identical to fitting without `s.weights` at all (ratio exactly 1.000, not
5.000). `s.weights` only informs the PS model's own fit (as regression weights in the underlying
`glm()`); it is never multiplied into the returned propensity-score weight. This means the final
combined weight for a `svydesign()` under a complex survey design must be constructed by hand:
`combined_weight <- ps_weight * raw_survey_weight` (sec 8.3's own "W_final = ps_weight x
survey_weight" formula) - `run_ps.R` does exactly this for both the IPTW and overlap branches.

## 6. `PSweight`'s closed-form variance silently collapses

Not used anywhere in this module for inference (PS-08), but documented here because it is the
single most dangerous finding in the source report and worth knowing if `PSweight` is ever
reached for as a cross-check: on `lalonde`, `PSweight(..., weight="overlap")`'s default closed-
form inference gives `SE = 0.0155` where a bootstrap/HC0 comparison gives `SE ~ 775`. Roughly five
orders of magnitude too small, `P < 2.2e-16`, no error or warning. The trigger is a large
`kappa(model.matrix(...))` (the same quantity PS-11 checks); point estimates and weights are
correct to 1e-15, only the closed-form variance is broken. `references/qc-rules.md`'s PS-08/PS-09
rows exist because of this finding.

## 7. `summary.svycoxph()` prints the survey design object as a side effect

Not a statistical bug, a console-hygiene one: `summary()` on a `survey::svycoxph` fit object
prints the full `print.survey.design2()` text (`"Stratified 1 - level Cluster Sampling
design..."`) directly to stdout before returning the summary object - `summary.svyglm()` does
NOT do this. `fit_outcome_effect()`'s cox+survey branch wraps that one call in
`utils::capture.output()` to swallow the stray print without touching the returned object.

## 8. `PS-METHODN` vs `forest.R`'s `MS_NOTE` about differing panel N

Running the multi-method forest plot prints (via `message()`, muffled by `run_ps.R`'s own
`withCallingHandlers()`):

```
MS_NOTE: n_unweighted differs across panels for term(s): ... Using the first panel's N;
per the MUST-rule in P0-assoc-workflow.md section 1.2, compared models/methods should
share one complete-case analytic sample.
```

That note cites a rule written for `assoc-workflow`'s Model 1/2/3 comparisons, where differing N
across tiers really is a defect (sample turnover conflated with adjustment). For PS methods,
differing N is the DEFINITIONAL feature - matching drops unmatched rows, weighting keeps all of
them - not a data-processing mistake. `run_ps.R` mutes the note at the console and writes its own
correct explanation as the `PS-METHODN` QC row instead (see `qc-rules.md`).

## 9. `build_forest_footnote(n_subgroups=NULL)` still writes subgroup-only sentences

Verified while wiring the multi-method forest plot: calling `_shared/scripts/forest.R`'s
`build_forest_footnote(n_subgroups = NULL, ...)` still unconditionally appends two sentences
written for the `subgroup` preset ("Except for the variable used in each specific subgroup
analysis..." and "P for interaction was derived from a design-based Wald test..."), which are
simply wrong on a multi-method figure that has neither subgroups nor a P for interaction. This
module does not call `build_forest_footnote()` for its own forest plot; `run_ps.R` builds the
footnote text by hand (adjustment-variable list + `TARGET_POP_SENTENCE` + the differing-N note)
instead. This is the same underlying gap `research/phase2/P1-competing-risks.md`'s own open
issue #2 already flagged for the same function - not re-discovered independently, just
re-confirmed on this module's own call pattern, and not something this module is permitted to
fix in `_shared`.

## 10. `--spec` does not go through `_shared/scripts/spec.R`

`spec.R`'s `validate_spec()` whitelists top-level spec keys (`known_top`) and currently does not
include `propensity_score`; feeding it a spec file with that block would be rejected with
`MS_INVALID_SPEC` before this module ever saw it. `_shared` is out of this module's editable
scope, so `run_ps.R` implements its own light YAML reader (`read_ps_spec_args()`) that
understands exactly the `propensity_score:` block sec 14.1 defines, plus the common top-level
fields (`data`/`exposure`/`outcome`/`survey`/`output`) other modules' spec files already use.
This mirrors `spec_to_args()`'s translate-once idea without depending on `spec.R` itself; the day
`spec.R` grows a `propensity_score` module target, `run_ps.R`'s `--spec` handling is a one-line
change to route through it instead. See `SKILL.md`'s "known limitations" section.

## 11. A dependency-free hash needs double-precision arithmetic, not integer

`model_spec_hash()`'s djb2-style string hash (`.ps_djb2_hash()` in `ps_core.R`) computes
`h <- h*33 + ch` per character. Written with R's `L`-suffixed integer arithmetic, this overflows
`.Machine$integer.max` within the first handful of characters of any non-trivial string, and R's
integer overflow is SILENT except for a `NAs produced by integer overflow` warning - every hash
came out as the literal string `"NA"` until this was switched to double-precision arithmetic with
a `%% 2147483647` reduction at each step (R doubles carry 53 bits, comfortably clear of that
modulus). Caught by inspecting `tables/*_effects_by_method.csv`'s `model_spec_hash` column while
building this module, not by a type-checker - `data.frame()` happily stores the string `"NA"` in
a `character` column with no complaint.

## 12. The "percentile" trim rule trims on WEIGHTS, not the propensity score

Of the four trimming rules `--trim` triggers a sensitivity table for, three (Crump; symmetric
5th/95th; Sturmer asymmetric) trim on the PS itself, per their original methodology papers. The
fourth ("percentile") is different: the 2025 review's own wording is "the 1st and 99th
percentiles of the WEIGHTS are often used as the cut-off" - this needs a full-sample ATE weight
fit before it can trim on anything, not a direct cut on `ps_fit`. `trim_sensitivity_table()`
fits that reference weight vector once and reuses it only for this one rule; get this wrong (as
an early draft of this file did, trimming on `ps_fit`'s own 1st/99th percentile instead) and the
"percentile" row silently becomes a near-duplicate of a PS-scale rule rather than the
weight-scale rule the literature describes.

## 13. Benign warnings you will see and should not chase

- `In eval(family$initialize) : non-integer #successes in a binomial glm!` - expected whenever a
  weighted logistic regression is fit (the PS model itself, whenever a sampling weight is
  declared; or a weighted outcome model). Not a bug; base R's `binomial()` family warns on any
  non-integer `weights=` regardless of whether the weighting is legitimate.
- `ci_pch is not within 15:25, ci_fill will be ignored` - a cosmetic `forestploter` warning from
  the multi-method forest plot's point-shape palette; does not affect any number.

## 14. Known limitation this module does not attempt to close

`--aipw` (augmented IPTW / doubly robust estimation via `WeightIt` + `marginaleffects`) is
described as an optional, off-by-default feature in `P2-propensity-score.md` sec 6.5, and this
module does not implement it - the default three-method-plus-two-reference-row table already
answers what a paper needs, and AIPW would add a fourth estimator requiring its own outcome-model
specification and explanation. If a future revision adds it, sec 6.5's own guidance applies:
route through `WeightIt` + `marginaleffects::avg_comparisons(vcov="HC3")`, never
`PSweight(augmentation=TRUE)` (same closed-form-variance collapse as point 6 above, confirmed in
the source report to affect that code path too).

## 15. Survey subpopulation (domain) analysis - WP-D1

**Defect fixed.** `prep_ps_data()` keeps complete cases, matching keeps matched units, trimming keeps
a subset of them; the survey-weighted outcome fits used to call `build_design()` (hence
`svydesign()`) on those surviving rows. A PSU that lost all of its rows then vanished from the
design: a 3-PSU stratum became a 2-PSU stratum (variance factor n_h/(n_h-1) = 2 instead of 3/2 with
that PSU contributing zeros), and a stratum left with one PSU became a lonely PSU. Point estimates
were never affected, only SE/CI/P.

**Now.** `build_ps_domain_design()` (ps_core.R) builds the design once on the full input rows
(`dat`), with the analysis weight (PS or matching weight x sampling weight) on the domain rows and
the original sampling weight on every other row, then reaches the analysis rows with
`safe_domain()` (= `subset()`). Out-of-domain rows contribute zero to the domain estimating
equations, so their weight value cannot move a point estimate; keeping them keeps their PSU/stratum
in the variance. Out-of-domain rows with a missing sampling weight / stratum / PSU carry no design
information and are dropped before `svydesign()` (it cannot hold them). `design_df` is the domain df
(PSUs with analysis rows minus strata), `n_unweighted`/`n_events` count domain rows.

**Not changed.** The PS model and its PS-10 weight normalisation, the estimators, matching weights,
trimming rules, the unadjusted and regression-adjusted reference rows (HC0, not design-based),
and the PS-LONELY audit (it already audits a domain of a design; the lonely count only looks at
non-zero-weight rows of the domain, so building it on complete cases or on all rows gives the same
count - checked, not reproduced).

**Sources (verified on PubMed unless noted).**
West BT, Berglund P, Heeringa SG. A closer examination of subpopulation analysis of complex-sample
survey data. Stata Journal 2008;8(4):520-531 (not PubMed-indexed; verified on IDEAS/RePEc).
Lumley T. Complex Surveys: A Guide to Analysis Using R. Wiley 2010 (`subset.survey.design`).
DuGoff EH, Schuler M, Stuart EA. Generalizing observational study results: applying propensity score
methods to complex surveys. Health Serv Res 2014;49(1):284-303, PMID 23855598.
Austin PC, Jembere N, Chiu M. Propensity score matching and complex surveys. Stat Methods Med Res
2018;27(4):1240-1257, PMID 27460539 (matched units keeping their own survey weights did better than
inherited weights; this module keeps each unit's own weight).
Lenis D, Nguyen TQ, Dong N, Stuart EA. It's all about balance: propensity score matching in the
context of complex survey data. Biostatistics 2019;20(1):147-163, PMID 29293896 (survey weights must
be used in the outcome analysis).
