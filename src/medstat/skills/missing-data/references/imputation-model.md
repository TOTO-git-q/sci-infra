# Specifying the imputation model

Everything the engine decides for you, everything you must decide yourself, and the
contract the resulting object carries downstream.

---

## What goes into the imputation model

The imputation model is not the analysis model. It should be **richer**: every variable
that will appear in the analysis, plus anything else that predicts either the missing
values or their missingness.

| element | how it gets in | can you turn it off? |
|---|---|---|
| the analysis model's covariates | `--exposure`, `--covars`, `--vars` | no — they define the analysis |
| **the outcome** | automatic | **no** |
| auxiliary predictors | `--aux a,b,c` | that is the switch |
| the sampling weight (log scale) and the stratum indicator | automatic when a design is declared | no |
| the Nelson-Aalen cumulative hazard and event indicator | automatic with `--survival-outcome` | no |
| the PSU identifier, the raw (unlogged) weight | never | it is a label and a duplicate |

**The outcome has no switch** because leaving it out is not a defensible option — it
attenuates the exposure-outcome association toward the null, and unlike selection bias
the distortion points in a direction a complete-case comparison cannot reveal. Moons et
al. demonstrated this by assigning missingness to complete data a thousand times and
comparing against the known truth; according to PubMed, they report "MI without outcome
yielded very biased--underestimated--coefficients" (PMID 16980150,
[DOI](https://doi.org/10.1016/j.jclinepi.2006.01.009)).

**Auxiliary variables** are predictors in the imputation model and are excluded from the
analysis model. That is exactly the pattern for laboratory values or repeated measures
that improve prediction but would over-adjust the substantive model. If an auxiliary
variable is itself incomplete it gets imputed too — mice cannot use a predictor that
still carries NA, and the alternative (dropping it) would silently discard the auxiliary
information you asked for. The Methods draft says so when this happens.

**Design variables** enter as a stratum *factor* and a *log* weight. Under informative
sampling — where selection probability is related to the outcome — omitting them
materially inflates bias in the exposure coefficient. Under non-informative sampling
they cost essentially nothing. Since you cannot know in advance which case you are in,
they go in by default.

**Automatic auxiliary selection is not offered.** `mice::quickpred()` exists and would
pick predictors by correlation, but then "what is in the imputation model" becomes
unpredictable from the command line, which conflicts with this suite's rule that
covariate sets are explicit lists rather than implicit phrases. Declare `--aux` yourself.

## What is never imputed

- Sampling weights, strata, PSU identifiers. Imputing a design variable is not a
  defensible operation; a record with a missing weight is an error to fix upstream, and
  the engine hard-errors (`MS_MISSING_DESIGN_VALUE`) rather than guessing.
- The outcome, unless `--impute-outcome` is given. By default, records with a missing
  outcome leave the analysis file before imputation, and the Methods draft reports how
  many. With no auxiliary information about the outcome itself, imputing it adds noise
  and no information relative to excluding those records.
- Anything not on `--vars` (or `--aux`). A column that still has missing values and is
  on neither list is a hard error (`MS_UNIMPUTED_MISSING`) with the two ways to fix it,
  rather than something mice quietly logs away.

## Method routing

You choose the method for **numeric** targets only (`--method`, default `pmm`).
Categorical targets are routed by type and cannot be overridden:

| target | method | why |
|---|---|---|
| numeric | `pmm` (default) | draws only from observed values, so it cannot produce a negative laboratory value or a body-mass index of 7 |
| two-level factor | `logreg` | |
| unordered factor, 3+ levels | `polyreg` | |
| ordered factor | `polr` | |

**"Continuous method, then round" is rejected outright.** Imputing a 0/1 variable with a
normal model puts a large share of the draws outside [0, 1]; rounding them back inflates
the prevalence. Deterministic rules (`mean`, `norm.predict`, `constant`) are refused for
a different reason: they give every imputed dataset the same value, which collapses the
between-imputation variance Rubin's rules are built on and understates the standard
error. The error message names the reason in both cases.

If you do choose a parametric numeric method, use `--bounds 'crp=0.05,60'` to constrain
the draws; the constrained variables are named in the Methods draft.

**Numeric codes that are really categories** (`race` stored as 1..4) must be declared
with `--factor-vars race`. Nothing in this suite guesses categorical from "few distinct
values" — that heuristic misclassifies small-sample continuous variables, so the caller
declares it. Forgetting to declare one is not silent: MD-16 flags a numeric variable with
5 or fewer distinct observed values that is still going through a continuous method (a
prompt, not an automatic reclassification). Once declared, also pass `--level-labels
'race=1:Mexican American,2:...'` if the codes should read as text rather than as numbers
in the tables, the figures and the draft — `factor()` has nothing else to name a level,
so an undeclared one prints the raw code verbatim (`Race and ethnicity: 2`), and MD-15
flags that too.

## How many imputations, and how many iterations

Defaults: **`--m 20`, `--maxit 20`**. Both are four times mice's own defaults, and both
were chosen from measurement rather than convention.

- **m.** The old "m = 5 is enough" guidance is about *point estimates*. Standard errors
  and P values are much less stable: re-running the same data with only the seed changed
  moves them substantially at m = 5 and far less at m = 20 (numbers in
  `troubleshooting.md`). Every run also prints what von Hippel's two-stage rule
  (PMID 39211325) calls for given the observed fraction of missing information, and
  MD-06 fires when that exceeds the m you used. The rule's answer is a red/green light,
  not a target — it consumes the upper confidence limit of an FMI that is itself poorly
  estimated at small m, so it moves around by tens of imputations depending on the pilot.
- **maxit.** Five iterations is frequently not enough for convergence, and the failure is
  invisible unless you look: MD-02 checks the between-chain potential scale reduction
  factor of the chain means and blocks the draft above 1.05. If it fires, `--maxit 40`
  is the usual next step. Continuing an existing chain and running a longer chain from
  scratch give identical results, so there is no penalty for starting short and
  extending.

`--seed` is mandatory and is passed *into* the imputation, not set outside it — only
then is it stored in the imputation object and readable back from `provenance/`.

## Impute first, then restrict

Imputation runs on the whole file. Population restrictions (`--domain 'age >= 20'`)
apply afterwards, as a subset of the survey design object.

Two reasons, in order of importance. First, restricting first means the survey design
would be constructed on a filtered data frame — the exact pattern
`_shared/scripts/survey_design.R` exists to prevent, because a stratum can lose its only
PSU without anything erroring. Second, records outside the analysis population still
carry information about the conditional distribution of the incomplete variables; using
them makes the imputation model better, and the slightly higher fraction of missing
information that results is honest rather than a cost.

`--domain` therefore requires a declared design. Without one, restrict the input data
before running.

## Survey subpopulation: a missing outcome leaves the domain, not the design

With a declared survey design, records dropped for a missing outcome (the analysis-set
rule when `--impute-outcome` is not given) are **not** deleted before the design is
built. Their weight, stratum and PSU travel as design-only rows; each completed dataset
(multiple-imputation arm) and the complete-case file are turned into a design once, on
every sampled row, and the analysis rows are reached with `subset()` (via
`safe_domain()`; `ms_design_frame()` / `build_mi_designs()` / `build_cc_design()` in
`mi_core.R`). Rubin / Barnard-Rubin combining is unchanged and still uses the design df
of the domain.

Why it matters: out-of-domain rows contribute nothing to the domain estimating
equations, so the point estimates do not move; but a PSU whose rows all lack the outcome
disappears from the variance calculation if the rows are deleted first, which misstates
the SE (on the test fixture with two emptied PSUs: complete-case SE 0.0726 -> 0.0719,
imputed SE 0.0875 -> 0.0859; design df and point estimates unchanged). Where no PSU
is emptied the numbers are identical to the former code.

Records with a missing weight, stratum or PSU cannot be placed in a design; they are
counted (`prep$n_design_only_unplaceable`) and stated in the drafted Methods text.
Design variables stay available to the imputation model exactly as before (Reiter,
Raghunathan & Kinney 2006). Unweighted runs are not affected.

Verified sources (checked on the publisher / indexing pages; none is indexed in
PubMed, so there are no PMIDs):

- West BT, Berglund P, Heeringa SG. A closer examination of subpopulation analysis of
  complex-sample survey data. Stata Journal 2008;8(4):520-531.
- Lumley T. Complex Surveys: A Guide to Analysis Using R. Wiley, 2010 (ISBN
  978-0-470-28430-8); domain estimation, `subset()` of a survey design.
- Heeringa SG, West BT, Berglund PA. Applied Survey Data Analysis, 2nd ed. Chapman &
  Hall/CRC, 2017 (ISBN 978-1-4987-6160-4); subpopulation analysis.
- Reiter JP, Raghunathan TE, Kinney SK. The importance of modeling the sampling design
  in multiple imputation for missing data. Survey Methodology 2006;32(2):143-149.

## After imputation, `complete.cases()` is always TRUE

There are no missing values left, so recomputing the complete-case set on the imputed
data returns everybody. The pre-imputation indicator is therefore computed once, before
imputation, and copied into every imputed dataset as the column `.ms_cc`. Downstream
code that wants the complete-case subset must use that column
(`safe_domain(design, expr = ".ms_cc")`), never a fresh `complete.cases()`.

## The downstream contract

`objects/imputations.rds` is a list, readable with `readRDS()`:

| field | contents |
|---|---|
| `mids` | the native imputation object, for diagnostics and any pooled test |
| `imputation_list` | ready to hand to `build_design()` |
| `m`, `maxit`, `seed`, `method`, `predictor_matrix` | the full specification |
| `imputed_vars`, `analysis_vars`, `aux_vars` | which variables played which role |
| `outcome`, `outcome_type`, `time_var`, `status_var` | the analysis model's left-hand side |
| `design_vars` | `list(weights, strata, psu, nest)` |
| `cc_flag_col` | `".ms_cc"` |
| `fmi` | fraction of missing information, per model term |
| `df_complete` | the design df; **pass this through unchanged** to whatever combines imputations downstream |
| `rhat` | the convergence table |
| `domain_expr` | the population restriction, if any |
| `model_spec_hash` | fingerprint of the whole specification |
| `contract_version` | `"1.0"` |

Four rules for consumers:

1. **Do not impute again.** Two imputations of the same data are two different analyses;
   a table from one beside a figure from the other is precisely what `model_spec_hash`
   exists to make detectable. If you need a variable this run did not impute, re-run
   this module with a longer `--vars` so every downstream artefact shares one object.
2. **Use `df_complete` unchanged** when combining imputations under a survey design.
3. **Use `.ms_cc`** for the complete-case subset.
4. **Fix the quantile cut-points if you categorise an imputed variable**, and say which
   rule you used. Computing them separately within each imputed dataset makes "the top
   quartile" mean a slightly different group in each one. The defensible options are a
   single set of cut-points from the stacked imputed data, or a single set from the
   observed values only; both are fine, silently mixing them is not.

## Out of scope

Longitudinal and multilevel missingness — dropout, intermittent missingness, two-fold
FCS, multilevel imputation — is not handled here. The correct approach there is coupled
to the analysis model (a mixed model for repeated measures is already unbiased under MAR
and often needs no imputation at all), and a general-purpose module would ship the wrong
defaults. The one exception is the Nelson-Aalen term for a survival outcome, which is
included because imputing baseline covariates in a cohort study is a real need today and
omitting that term is a specific, biasing error.
