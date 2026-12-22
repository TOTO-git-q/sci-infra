# Troubleshooting — measured evidence and traps that cost real time

Two kinds of entry here: numbers behind the module's defaults, and specific ways this
code (and the packages under it) can waste an afternoon.

---

## Why the defaults are what they are

### m = 20, not 5

mice's own default is 5, and three of the NHANES-style exemplar papers surveyed while
specifying this module used exactly 5 — which is what "copy the function's default"
produces. The classic reassurance that 5 is enough concerns **point estimates**. It does
not extend to standard errors and P values.

Measured while specifying this module (n = 2000, 32.4% incomplete cases, one fixed
dataset, only the seed varied, 8 seeds per m, watching the term with the highest
fraction of missing information):

| m | seed-to-seed SD of the estimate | coefficient of variation of the SE | P-value range across 8 seeds | 8 runs |
|---:|---:|---:|---|---:|
| 5 | 0.041 | **0.044** | 7.6e-08 to 3.0e-05 (**392-fold**) | 10.3 s |
| 10 | 0.028 | 0.033 | 39-fold | 25.9 s |
| **20** | 0.029 | **0.021** | 14-fold | 38.7 s |
| 50 | 0.019 | 0.019 | 5.7-fold | 99.4 s |
| 100 | 0.016 | 0.012 | 6.1-fold | 201.0 s |

Three readings. At m = 5, changing nothing but the seed moves the point estimate by
about an eighth of a real standard error. The coefficient of variation of the SE — von
Hippel's target quantity, conventionally kept at or below 0.05 — sits at 0.044 at m = 5,
right against the line, and at 0.021 at m = 20, with a factor of two in hand. And m = 20
took **4.8 seconds** for a single run at n = 2000. "m = 5 because it is faster" is not a
live argument.

Every run prints what von Hippel's two-stage rule (PMID 39211325) asks for on your data.
Treat it as a red/green light, not a target: fed pilots of m = 5, 10 and 20 on one
dataset it answered 41, 22 and 30, because it consumes the upper confidence limit of a
fraction of missing information that is itself poorly estimated at small m.

### maxit = 20, not 5

Same specification work, n = 4000, four incomplete variables, m = 5:

| variable | Rhat at maxit = 5 | Rhat at maxit = 20 |
|---|---:|---:|
| poverty-income ratio (14.3% missing) | 0.901 | 1.009 |
| body-mass index (5.5%) | 0.945 | 0.968 |
| **smoking (4.5%, binary)** | **1.340** | 1.018 |
| C-reactive protein (14.5%) | **1.089** | 0.994 |

Two of four exceed the conventional 1.05 threshold at mice's default, and it changes the
answer: extending the same chains to 20 iterations moved one term's standard error by
12% and another's point estimate by 3.7%.

Continuing an existing chain to iteration 20 and running a fresh chain of 20 iterations
give bit-identical results, so "run short, look, extend if needed" costs nothing.

### The complete-case arm is the default primary analysis

`--primary cc`. This is the field's common ordering, not a statistical preference —
according to PubMed, Carroll et al. found "53% of studies used complete-case analysis,
and 22% used multiple imputation" in observational oncology time-to-event research
(PMID 32471366, [DOI](https://doi.org/10.1186/s12874-020-01018-7)). Pass `--primary mi`
to lead with the imputed analysis; only the drafted wording changes, both sets of
numbers are produced either way.

### The delta sensitivity analysis is off by default

It is very rare in practice — according to PubMed, Hayati Rezvan et al. found that of 103
*Lancet*/*NEJM* papers using multiple imputation, "Only three articles carried out a
sensitivity analysis following MI to assess departures from the missing at random
assumption, with details of the sensitivity analyses only provided by one article"
(PMID 25880850, [DOI](https://doi.org/10.1186/s12874-015-0022-1)) — and, on this
module's headline estimand, close to inert. Measured while specifying the module: shifting
imputed outcome values by a full outcome standard deviation moved the **marginal mean** by
4.5 mmHg but the **adjusted regression coefficient** by 3.9%, with P below 1e-33
throughout. Shifting an imputed *covariate* moved the coefficient 1.0% over a
plausible range, and required biologically absurd shifts to move it at all — which is why
`--mnar-target` refuses covariates outright.

Turn it on when the estimand is a mean or a prevalence, where the marginal column above
shows it genuinely carries information.

---

## Package traps

### `mice::convergence(diagnostic = "psrf")` is unavailable on this machine

It calls `rstan::Rhat()` internally. rstan 2.32.7 installs here but its DLL will not
load:

```
unable to load shared object '.../rstan/libs/x64/rstan.dll':
  LoadLibrary failure: the specified procedure could not be found.
```

`diagnostic = "ac"` runs without rstan but returns mostly NA (the first iteration is
always NA, and variables with nothing missing are NA throughout).

The module uses `posterior::rhat()` on `imp$chainMean` instead — the same split-chain,
rank-normalised statistic rstan wraps, from a package that is already an rstan dependency
and loads fine. See `ms_rhat()` in `scripts/mi_core.R`.

**Do not substitute a hand-rolled Gelman-Rubin formula.** The naive
`sqrt(varplus / W)` version was tried during specification and returned values *below 1*
whenever between-chain variance was small — which cannot be compared against a 1.05
threshold at all.

### `mitools::MIcombine()` defaults to an infinite complete-data df

`MIcombine.default(results, variances, call, df.complete = Inf, ...)`. With `Inf` it
computes the old unbounded Rubin (1987) degrees of freedom and skips the Barnard-Rubin
shrinkage entirely. Nothing warns.

From a development run of this module on a design whose degrees of freedom were 14:

```
Barnard-Rubin df actually reported: 10.5 to 12.3
what the unguarded default would report: 464.4 to 495901
resulting confidence intervals: about 10.2% too narrow
```

Point estimate and standard error are **unchanged**. Only the interval and the P value
move, which is why nothing downstream notices. The engine always goes through
`ms_mi_combine(results, design = ...)` from the shared layer, which refuses to fall back
to the default, and MD-03 recomputes both dfs so the run can show you the size of what it
avoided. `mice::pool()` does not have this problem — it fills the complete-data df from
`df.residual()` itself.

### `mice::D1/D2/D3` and `survey::regTermTest()` both refuse the survey path

`with(svyimputationList, ...)` returns a plain list, not the `mira` object mice expects:

```r
mice::D1(fits)                          # object '.design' not found
survey::regTermTest(MIcombine(fits), ~race)   # no terms component nor attribute
```

Overall tests for multi-level categorical variables are therefore assembled by hand
(`ms_mi_wald()` in `scripts/mi_core.R`) as a multi-parameter Wald statistic against an F
reference. The denominator degrees of freedom are the **smallest** Barnard-Rubin value
among the coefficients being tested — a conservative engineering choice, because no
multivariate pooled formula exists for this setting. That choice is printed in
`qc/mi_diagnostics.md` and stated in the drafted Methods text, because an undeclared
choice of this kind is exactly what a methods reviewer looks for.

### `howManyImputations::how_many_imputations()` rejects survey results

```
ERR: No `tidy()` method recognized for this list.
```

The formula is re-implemented as `ms_m_needed()`. It was checked digit-for-digit against
the package on inputs the package does accept (2 vs 2, 64 vs 64, 109 vs 109), so this is
a compatibility shim, not a reinterpretation.

### `mice::nelsonaalen()` captures its arguments with `substitute()`

Passing a column name held in a variable fails in a confusing place:

```r
mice::nelsonaalen(d, get(time_var), get(status_var))
#> Error in `[.data.frame`(data, , timevar, drop = TRUE) : undefined columns selected
```

The function does `timevar <- as.character(substitute(timevar))`, so it receives the
literal expression `get(time_var)`. The fix is to pass symbols:

```r
do.call(mice::nelsonaalen,
        list(data = d, timevar = as.name(time_var), statusvar = as.name(status_var)))
```

### `summary()` on a survey object can print a whole design

`summary.svycoxph()` prints the design — thousands of cluster ids — as a side effect of
being called, even when you only wanted `$coefficients`. `summary.MIresult()` has the
same property (printing it yourself gives two copies), and its `missInfo` column is
**character**, so `round()` on the whole summary object throws
"non-numeric-alike variable(s)".

The engine never touches `summary()` for coefficient extraction; it uses `coef()` and
`vcov()`, which have no side effects and behave identically across `lm`, `glm`, `coxph`,
`svyglm`, `svycoxph` and `MIresult`.

### `complete(imp, "long")` needs `include = TRUE` to go back

```r
mice::as.mids(mice::complete(imp, "long"))
#> Error: Original data not found.
#>   Use `complete(..., action = 'long', include = TRUE)` to save original data.
```

Any export-modify-reimport round trip needs it.

### After imputation, `complete.cases()` is TRUE for everybody

`safe_domain(design, complete_vars = c("bmi", "pir"))` on an imputed design keeps every
row in every imputation, because there is nothing missing left to filter on. It looks
like it worked. This is why the pre-imputation indicator is computed once and carried
into every imputed dataset as `.ms_cc` — recomputing it downstream silently returns the
whole sample instead of the complete-case subset.

### An auxiliary variable with missing values has to be imputed

mice cannot use a predictor that still carries NA. Declaring `--aux hdl` when `hdl` is
incomplete would otherwise fail deep inside the imputation with a logged event rather
than an error, so the engine adds incomplete auxiliary variables to the imputation
targets, reports them in the missing-values table with role "auxiliary", and says so in
the Methods draft. They still never enter the analysis model.

### Non-positive sampling weights and `log()`

A record not selected into a subsample legitimately carries weight 0, and `log(0)` puts
an NA into a predictor that is never imputed — which mice rejects outright. Such weights
are floored at half the smallest positive weight **for the log-weight predictor only**;
the weight used in the analysis itself is untouched. The substitution and the number of
affected records are reported in `qc/mi_diagnostics.md`.

### The forest figure's cross-panel N note

`forest.R` emits an `MS_NOTE` when its panels do not share one sample size, because in
its usual Model 1/2/3 setting that means an accidental sample change. Here the two panels
have different N by construction — that difference is the entire point of the comparison
— so the note is suppressed on the console and the reason is stated in the figure's own
footnote instead.

### `naniar::gg_miss_upset()` warns three times from inside UpSetR

`aes_string()` deprecated, `size` for lines deprecated, `size` in `element_line()`
deprecated. All three come from UpSetR, not from your data or this code, and are silenced
so they cannot be mistaken for a problem with the run.

---

## Module-specific gotchas

### `fmt_ci()` takes scalars on purpose

`report_engine.R`'s `fmt_ci(lo, hi)` errors on vectors, which prevents formatting a whole
column with one interval's separator rule. Table builders need columns, so use
`fmt_ci_v()` from `scripts/mi_core.R`.

### A figure helper must take a function, not an expression

An unevaluated R promise is forced exactly once. Passing `print(p)` to a helper that
opens a PNG device and then a PDF device draws into the PNG and leaves the PDF empty,
with no error. `save_plot()` in `run_mi.R` takes a function for this reason.

### Template prefix

The specification asked for the four Methods templates under the shared `ms.methods.*`
family in `_shared/scripts/report_engine.R`. That file is read-only for this module, and
`report_engine.md` reserves the `ms.` prefix for the shared skeleton, so they are
registered here as `missing.methods.*` instead. If they are ever promoted into the shared
layer, the ids should become `ms.methods.missing_data_{mi,mi_survey,cc_vs_mi,mnar}` and
`mi_report.R`'s `.declare_mi_templates()` should be deleted rather than left as a
duplicate registration.

One deliberate wording change from the specification's skeleton: it read
"(svydesign() on an imputationList)". Function names do not belong in a Methods
paragraph, so the clause is plain prose. The mechanism is unchanged.

### `spec.yaml` coverage

`--spec` reads only the shared schema's keys: `data`, `survey`, `exposure`, `outcome`,
`models.model3`, `output`. The shared schema has no missing-data block and its validator
rejects unknown top-level keys, so **`--vars`, `--seed`, `--m`, `--maxit`, `--aux`,
`--method`, `--primary`, `--factor-vars`, `--level-labels` and `--mnar-delta` must be
given as CLI flags** alongside `--spec`. A CLI flag always overrides a spec value.

`provenance/spec_used.yaml` records everything under a `missing:` block anyway, as an
audit trail; that block is documentation, not input, until `spec.R` grows a `missing`
target.

### Adding Chinese text

`.R` files in this suite are pure ASCII (a GBK-locale R session mangles UTF-8
punctuation inside them). Chinese strings live in `mi_report.R`'s `.ZH` list as `\uXXXX`
escapes. Generate them mechanically rather than by hand — write the natural text in a
scratch file, convert every code point above 127 with
`sprintf("\\u%04x", u)`, and paste the result. `tests/run_smoke_test.R` checks every
shipped `.R` file for non-ASCII bytes, so a hand-typed character will fail the test rather
than reach a user.

### Runtime

Rough figures from development on this machine, n = 1200, 4-5 incomplete variables:
m = 10 with maxit = 20 takes about 7 seconds; m = 20 with maxit = 20 roughly doubles it.
A delta sensitivity analysis re-imputes once per delta value, so five deltas cost about
five times a single run — the main reason it is opt-in.
