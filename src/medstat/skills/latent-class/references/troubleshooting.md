# Troubleshooting

Real defects found while building and testing this module (`research/phase2/P2-latent-class.md`'s
11 groups of local experiments, plus issues found while building the R engine itself). Each entry
says what broke, why, and what the engine now does about it.

## Engine landmines (why the code looks the way it does)

### `mclust`'s BIC and ICL are sign-flipped from the textbook convention

`mclust::Mclust()$bic` is `2*loglik - npar*log(n)` (HIGHER is better); `poLCA`/`glca`/`lcmm`/every
statistics textbook use `BIC = -2*loglik + npar*log(n)` (LOWER is better). Verified: on the same
fitted model (EEI, G=3, `mclust::diabetes`), `mclust` reports `bic = -4998.443`, `tidyLPA` and the
textbook formula both give `+4998.443`. `mclust::icl()` has the identical inversion, and (worse)
`tidyLPA::get_fit()` flips BIC back to textbook sign but leaves ICL in `mclust`'s inverted
convention **in the same output row** -- a `which.min()` across that table's columns would select
the correct model on the BIC column and the worst model on the ICL column.

**What this module does**: `lc_core.R:lc_normalize_mclust_ic()` recomputes AIC/BIC/aBIC/CAIC from
`(loglik, npar, n)` every time, immediately after fitting -- the raw `$bic`/`$icl` off an `Mclust()`
object is never read anywhere else in this module. `tables/*_model_selection.csv`'s `BIC` column
is always textbook-sign, regardless of engine. `tests/run_smoke_test.R` asserts this with
`all.equal(BIC, -2*loglik + npar*log(n))`.

### `mclust::Mclust()` needs `library(mclust)`, not just `mclust::Mclust()`

`mclust::Mclust(X, G=k, modelNames=st)` throws `could not find function "mclustBIC"` even though
`mclustBIC` is exported from the `mclust` namespace -- `Mclust()` resolves several of its own
internal helpers by name lookup on the search path, not through its own namespace, so the package
must be *attached* (`library(mclust)`), not just namespace-loaded via `::`. `run_lca.R` attaches
`mclust`/`poLCA`/`lcmm`/`survival`/`survey` at startup for exactly this reason (the same pattern
`assoc-workflow/scripts/run_assoc.R` uses for `survival`).

### `lcmm::gridsearch()` needs the `hlme(...)` call as a literal, unevaluated expression

Two failure modes were hit and fixed while building `lc_core.R:fit_hlme_k()`:

1. `gridsearch(eval(some_hlme_call), rep=, maxiter=, minit=)` throws `Please specify initial
   values with argument 'B'` -- `eval()`-ing an `ng>1` `hlme()` call directly always fails (a
   multi-class model has no default starting values), and R evaluates function arguments eagerly,
   so the error fires before `gridsearch()` is ever entered.
2. `gridsearch(a_call_object_stored_in_a_variable, rep=, maxiter=, minit=)` throws `unused
   arguments (maxiter=..., B=...)` if the call's first element is `quote(lcmm::hlme)` (namespace-
   qualified) -- `gridsearch()` inspects `m[[1]]` internally to dispatch, and a `::`-qualified
   symbol there is not the bare function name it expects.

**What this module does**: `hlme_call <- as.call(list(quote(hlme), fixed=..., mixture=..., ...))`
(unqualified `hlme`, requiring `library(lcmm)` to be attached) built as a real, un-evaluated `call`
object with the actual formulas/data embedded as constants, then handed to `gridsearch()` still
unevaluated (`gridsearch()` itself repeatedly re-evaluates a modified copy with different random
`B=` each time). "Extra starts" beyond `gridsearch()`'s own `rep` are implemented as additional
`rep=1` calls to the SAME construction under a fresh seed, because a bare `hlme(..., ng=k)` with
no `B=` always errors -- there is no lighter-weight "just perturb the starting values" call this
package exposes.

### `hlme()`'s `$N` field is NOT the sample size

`fit$N` on an `hlme()`/`gridsearch()` result is a short internal vector (observed: `c(0, 2, 0, 0,
0)`, apparently dimension bookkeeping), not the number of subjects. The actual subject count is
`fit$ns` (verified: `hlme(..., ng=1)$ns == 150` on a 150-subject test dataset, and
`-2*loglik + npar*log(ns)` reproduces the package's own printed BIC exactly; using `nrow(data)`
(row count, i.e. subject-visits) or the `$N` vector instead would silently compute a wrong BIC).
`lc_core.R:fit_hlme_k()` uses `$ns` throughout; `tests/run_smoke_test.R` checks the BIC formula
end-to-end.

### `poLCA`'s `na.rm=FALSE` leaves `$Nobs` at the complete-case count

`fit$Nobs` stays at the number of COMPLETE rows even when `na.rm=FALSE` (full-information/FIML
fitting) actually used every row with at least one non-missing indicator; `fit$N` is the row count
actually used. Reading `$Nobs` under `na.rm=FALSE` silently reports the wrong analytic N.
`lc_core.R:fit_poLCA_k()` always reads `$N`.

### `cbind(col = "label", NULL)` is not a 0-row data.frame

`cbind(block = "B_external", NULL)` returns a 1-column, 1-row matrix (just the label), not an
empty frame -- discovered when a continuous-indicator dataset had zero leftover columns for
`table1_by_class()`'s block B (external characteristics), and `rbind(block_a, cbind(block=...,
NULL))` then failed with "numbers of columns of arguments do not match". `run_lca.R` filters out
an empty block (checks `is.data.frame(x) && nrow(x)`) before combining blocks A and B.

### mclust crashes when the Rscript subprocess is spawned from a Git-Bash/MSYS2 tool

`mclust::Mclust()` segfaulted deterministically and repeatedly (verified across many repeated
invocations, both on synthetic data and on `mclust`'s own bundled `diabetes` dataset) when
`Rscript` was launched from a Git-Bash/MSYS2 subprocess, but ran without any issue when the exact
same script was launched from a native Windows shell (PowerShell/cmd) or an already-running R
session on the same machine. This is a subprocess/signal-handling interaction between MSYS2's
`Rscript` wrapper and `mclust`'s compiled Fortran/C routines, not a bug in this module or in
`mclust` itself -- if you are driving this module's tests from a bash-family tool and hit an
unexplained segfault on any LPA/mclust run, re-invoke via `powershell -Command "Rscript ..."`
before assuming the code is at fault.

## Statistical landmines (why the module's defaults are what they are)

### Information criteria with no interior minimum

On two independent real datasets (`poLCA::election`, `lcmm::paquid`'s LCGA and GMM), AIC/BIC/aBIC
all decreased monotonically to the largest k actually tested -- "take `which.min(BIC)`" cannot
answer the k question on this kind of data, and mechanically taking the boundary minimum anyway
would silently report an arbitrary, untested-beyond k. The engine (LC-01) detects this, expands
`k_max` by 2 once, and requires `k_rationale` to justify the final choice from elbow shape +
minimum class size + interpretability rather than a bare `which.min()`.

### Entropy and classification accuracy can be INVERSELY related

Fixing k=3 on `mclust::diabetes` (a dataset with a known 3-group clinical answer) and varying only
the covariance structure: the highest-entropy structure (EEI, 0.9941) classified WORST against the
known grouping (62.8% accuracy); the lowest-entropy structure (VVV, 0.8558) classified BEST
(86.2%). Selecting a model "because it has the highest entropy" would have picked the worst one on
this data. See `references/qc-rules.md`'s LC-04 for the wording ban this produced.

### 3-step class-to-outcome bias is not just "the SE is too small"

Comparing modal-classification, posterior-weighted, and pseudo-class-draws estimates of the same
class-to-outcome association on `lcmm::paquid` (entropy = 0.659): modal classification's log-OR
for one class was pulled 56.8% TOWARD the null and another class's log-OR was pushed 24.5% AWAY
from the null, relative to pseudo-class draws -- bias in BOTH directions in the same table, while
standard errors barely moved (ratio 0.947-1.022). "Naive 3-step only shrinks toward the null" and
"naive 3-step mainly under-states the SE" are both claims this experiment does not support; the
engine defaults to pseudo-class draws and always reports every implemented arm side by side (modal,
pseudo-class draws, a true posterior-probability-weighted fit, plus a separately-labelled
survey-weighted fit when a complex survey design is declared) so a reader can see the disagreement
directly rather than trust a single number.

## Survey subpopulation (WP-D4)

### The survey-weighted class-to-outcome arm is a domain of the full design, not a design rebuilt on complete cases

The class model is fitted unweighted on the rows with complete indicators (a measurement-model
choice: no R finite-mixture engine accepts non-integer survey weights; Patterson, Dayton and
Graubard 2002 describe the weighted alternative and this module deliberately does not change it).
The class-to-outcome regressions that follow are a subpopulation analysis. Until WP-D4 the
survey-weighted arm called `build_design()` on the rows that were complete on the outcome, the time
variable and the covariates, so every row dropped for missingness also dropped its PSU and stratum
bookkeeping from the variance estimator. When missingness thinned or emptied the PSUs of a stratum
that kept others, the SE was mis-stated (reproduced: a fixture in which a missing outcome removed
all rows of one PSU gave log-OR SE 0.2466 filter-first vs 0.2602 as a domain of the full design;
the Cox arm moved in the other direction, 0.2574 vs 0.2500). The point estimate is identical in
both routes because out-of-domain rows contribute zero to the estimating equations.

Now `lc_full_design()` builds the design once on ALL input rows (rows with a missing weight/strata/
PSU are left out of the design only if they are outside every domain; an in-domain one still fails
with `MS_SVYDESIGN_FAILED`), and `lc_design_domain()` reaches each model tier's domain (class-model
rows AND complete outcome/time/covariates) through `safe_domain()` / `subset()`. Only the
`ci_low`, `ci_high` and `p_value` columns of the `panel=Survey-weighted` rows of
`tables/*_class_outcome.csv` (and the drafted Results sentence / forest figure that quote them)
can change, and only when missingness removes PSUs; with complete data, with no survey design, and
for every other arm the outputs are byte-identical (verified against the pre-fix code on the same
inputs). The design degrees of freedom are unchanged because `degf()` counts only PSUs with
non-zero weight in the domain.

Not changed, with reason: the survey-weighted modal prevalence column
(`weighted_class_prevalence()`) is built on the class-model rows; it emits a point estimate only,
which is identical filter-first vs domain, so no variance-related output exists to correct. The
pseudo-class-draw and posterior-probability-weighted arms are unweighted comparison arms by design
(the Methods draft says so); only the modal-assignment arm has a design-based version.

Sources (checked 2026-10-05; none of these venues is indexed in PubMed, so there are no PMIDs):
West BT, Berglund P, Heeringa SG. A closer examination of subpopulation analysis of complex-sample
survey data. Stata Journal 2008;8(4):520-531 (Stata Journal vol 8 no 4 table of contents; IDEAS/RePEc
record v8y2008i4p520-531). Lumley T. Complex Surveys: A Guide to Analysis Using R. Wiley 2010 (ISBN
9780470284308; `subset()` of a survey design object keeps the full design information). Patterson BH,
Dayton CM, Graubard BI. Latent class analysis of complex sample survey data: application to dietary
data. J Am Stat Assoc 2002;97(459):721-729.

## Operational

- **`--k-selected` with no `--k-rationale`** fails fast with `MS_MISSING_RATIONALE` -- this is
  deliberate (k is the single most consequential human judgment call this module leaves to the
  user) not a missing feature.
- **`--indicators` with fewer than 3 columns** fails with `MS_INVALID_INDICATORS` -- a latent-class
  model needs a SET of indicators, not one exposure; if you have a single continuous variable and
  a binary outcome, this is not the right module (see `SKILL.md`'s "when this is the wrong tool").
- **A Cox outcome (`--outcome-type cox`) with no `--time`** (CLI) or no `outcome.time` (`--spec
  spec.yaml`) used to die deep inside `fit_outcome_one()`'s `stats::as.formula()` ->
  `str2lang(NULL)`, ~2 minutes into fitting, with the uninformative internal R error `argument must
  be a character string` -- and the documented `--spec spec.yaml` example (`outcome: {type: cox,
  var: mortstat, time: permth_exm}`) could never even reach that point, because the spec reader had
  no mapping from `outcome.time` to the `--time` flag at all (that mapping only ever covered
  trajectory mode's `--time`, the growth-model time axis, a different meaning of the same flag
  name). Both are now caught at argument-validation time with `MS_MISSING_PARAMETER`, and the spec
  reader falls back to `outcome.time` whenever trajectory's `latent_class.time` is absent.
- **This module does not use `_shared/scripts/spec.R`'s `read_spec()`/`spec_to_args()`** for its
  own `spec.yaml`. That shared reader hard-requires `exposure.var`/`outcome.var` and rejects
  `indicators:`/`latent_class:` as unknown top-level keys (verified;
  `research/phase2/P2-latent-class.md` sec 13.6 open_issue #1). `run_lca.R --spec` parses the YAML
  itself with `yaml::read_yaml()` and bypasses `_shared`'s validation entirely. `skills/_shared` is
  read-only from this module (house rule) -- this is recorded as an open issue for the orchestrator,
  not silently patched around in `_shared`.
