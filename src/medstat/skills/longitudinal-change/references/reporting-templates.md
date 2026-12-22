# Reporting templates and their verbatim basis

This module drafts Methods/Results as assembled `sprintf()` paragraphs from
`scripts/longitudinal_report.R` (`methods_en()`/`results_en()`/`legend_en()`),
following `assoc_report.R`'s own stated convention (a paragraph with many
optional clauses is better served by plain `sprintf()` + conditional
`character(0)` accumulation than a rigid slot-fill template for every
sentence) -- it reserves `_shared/scripts/report_engine.R`'s
`declare_template()`/`fill()` machinery for the few genuinely reusable
sentences it borrows unmodified (the built-in `ms.methods.software` /
`ms.methods.alpha` templates, via `software_statement()`/`alpha_statement()`).

## The 8-component trial MMRM recipe (`--design trial`)

`methods_en()`'s `design_para` for `--design trial` is built from these 8
components, each one independently switched on/off by what the run actually
did (never a fixed sentence with blanks silently left empty). Component 4
(additional adjustment covariates) was previously missing from both this
list and the actual drafted sentence -- restored per P2-longitudinal-
change.md sec 1.1/14.3 MUST-4, which requires every sec-1.1 component
stated, not a subset:

1. fixed effect: group
2. fixed effect: visit **as a factor** (never continuous, for `mmrm`)
3. fixed effect: group-by-visit interaction
4. covariate(s): additional adjustment covariates from `--covars`, if any
   (Earley et al.'s own quote below includes "pooled study center" in
   exactly this slot)
5. covariate: baseline (present only if `--baseline-handling ancova`)
6. covariate: baseline-by-visit interaction (present only if
   `--baseline-by-time true`, the default)
7. covariance structure (states the one actually converged to, with an
   explicit note if it differs from what was requested)
8. df method

This list, and the requirement to state all 8 explicitly, is transcribed
from the field's own canonical MMRM Methods paragraph -- Earley et al.,
*Bipolar Disord* 2020;22(4):372-384 (PMID 31628698, DOI
10.1111/bdi.12852), quoted (each fragment under 15 words, per this
project's own citation discipline):

> "treatment group, pooled study center, visit, and treatment group-by-visit
> interaction as fixed effects"

> "the baseline MADRS score and baseline MADRS score-by-visit interaction as
> covariates"

> "An unstructured covariance matrix was used to model the covariance of
> within-patient scores"

> "the Kenward-Roger approximation was used to estimate denominator degrees
> of freedom"

> "based on all postbaseline scores using only the observed cases without
> imputation of missing values"

The last quote is why this module's Methods paragraph always states
"based on observed cases only (no imputation of missing values)" for the
trial branch -- MAR-under-direct-likelihood is the entire point of using
MMRM rather than a complete-case analysis, and a reader should not have to
infer that from the covariance-structure sentence alone.

## Cohort LMM (`--design cohort`)

No single "canonical paper" exists for the cohort LMM the way Earley et al.
serves the trial case (P2 sec 1.2) -- the recipe is instead a synthesis of
5 applied-paper abstracts with verified PMIDs (P2 sec 2.4, subtype B), all
of which explicitly name group, time, and their interaction as fixed
effects and (where stated at all) a random intercept per subject. This
module's `design_para` for cohort states, in order: the fixed-effects
specification (group * time, factor or continuous), the baseline-handling
choice if any (with the Twisk 2018 caveat when `ancova` was explicitly
requested on a cohort), the random-effects structure actually used (with an
explicit note when it fell back from what was requested, per rule LC-03),
and the df method.

## The interaction-and-differences paragraph (both designs)

Always states that the omnibus interaction test and the per-timepoint
differences come from the SAME model object and df method
(`emmeans::joint_tests()` / `emmeans::contrast()`, never `anova()` mixed
with `emmeans()` -- P2 sec 7.5), and that the plotted/tabulated means are
estimated marginal means, not raw observed means, with the reason stated
(informative dropout bias, P2 sec 2.1).

## Results sentence, per timepoint

```
At <timepoint>, <contrast label>: <effect label> = <estimate> (<CI%> CI <lo> to <hi>) (P <op> <value>[, <method>-adjusted P <op> <value>]).
```

`<effect label>` is `mean difference` for a continuous outcome or the
module's own `effect_label$abbr` (OR/IRR) with the population-averaged /
subject-specific qualifier stated once, earlier, in Methods (rule from P2
sec 3.1's MUST list) -- never repeated as a bare "OR" with no scope word.

## Effect-measure sentence by engine (binary / count outcomes)

| Engine | Wording in Methods |
|---|---|
| `gee` | "The effect measure reported is a population-averaged OR/IRR." (plus the GEE working-correlation paragraph) |
| `svyglm` | design-based GEE paragraph, "Coefficients are POPULATION-AVERAGED effects." |
| `glmm` | "The effect measures reported are subject-specific (conditional) odds ratios | incidence rate ratios from a generalised linear mixed model: they compare groups for subjects who share the same random effects, and are not numerically interchangeable with population-averaged (marginal) ... from generalised estimating equations, which lie closer to the null for the same data." Preceded by the model sentence (family/link, lme4::glmer with Laplace or N-node adaptive Gauss-Hermite quadrature, or glmmTMB for nbinom2; random intercept or intercept + time slope with unstructured correlation; offset; Wald z inference) and the statement that EMM probabilities/rates are for a subject whose random effects are zero. |

## Figure legend

```
Figure 1. Estimated marginal means (<effect>) of <outcome> by <group> over time,
from the <MMRM|linear mixed model|generalised linear mixed model> described in Methods. Error bars are +/- SE.
n_unweighted per point is the observed group x time cell count (not the
model's effective sample size); see tables/*_emm_by_timepoint.csv.
```

The `n_unweighted` caveat exists because of an unresolved cross-module
question (`P2-longitudinal-change.md` sec 14.6 open_issue #1): what
`n_unweighted` should mean for an EMM (level) row is not settled across the
skill suite, so this module documents its own pragmatic choice (the
observed cell count) directly in the artefact rather than letting a reader
assume it means the model's effective/design-based sample size.
