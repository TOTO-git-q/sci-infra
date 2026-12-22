# QC guardrails: DR-01 .. DR-12

`qc/<prefix>_qc.md` runs these twelve rules on every run (`build_qc()` in
`scripts/drmeta_report.R`). Only **DR-12** withholds the draft by default (an unresolved
non-convergence, i.e. the automatic knot backoff hit its floor and still failed to converge) - the
rest are always reported, several of them forcing a specific sentence into the draft rather than
blocking it outright. Method basis throughout: `research/phase2/P2-dose-response-meta.md`
(section numbers below refer to that report).

| Rule | Severity | Blocks draft? | What it checks |
|---|---|---|---|
| DR-01 | high | no | `covariance="indep"` requested (binary branch only; reads "not applicable" on the continuous branch, never claims `"gl"/"h"` were used when they were not) |
| DR-02 | low | no | highest-vs-lowest footnote present |
| DR-03 | medium | no (compliance record) | reference dose merged into the prediction grid before `predict(xref=)` |
| DR-04 | medium | no | reference-dose sensitivity table's own presence for this run (live per-run check; `--ref-dose` itself having no default is still enforced upstream as `MS_MISSING_REF_DOSE` before QC ever runs) |
| DR-05 | medium | no | referent dose != lowest dose, per study |
| DR-06 | low | no (compliance record) | nadir/extremum always reported with its 1%-flat interval |
| DR-07 | high | no (forces a sentence) | P-nonlinearity's <0.05 call is unstable across nk=3/4/5, **or** fewer than 2 usable (converged) cells exist to compare at all ("not assessable" - never reported as "stable" when nothing was actually compared) |
| DR-08 | low | no (compliance record) | I2 is Q-based, `(Q-df)/Q`, never `summary()$i2stat`; gated on THIS run's own `proc_used_linear` so it never claims a Q/I2 that was not actually produced (one-stage linear fits get an explicit "not produced" message, not the two-stage boilerplate) |
| DR-09 | high | no (forces a Limitations sentence) | two-stage spline goodness of fit (deviance test + generalized R2, Discacciati et al. PMID 26679736); triggers when the deviance test formally rejects the model's fit (P<0.05) |
| DR-10 | high / low | no | Egger's two `model=` variants disagree (high) **or** k<10 so publication bias was skipped (low) **or** not defined for the continuous branch (low, structural exclusion) |
| DR-11 | low | no | dose-assignment sensitivity table's own presence for this run (live per-run check; produced automatically whenever `dose_label` is supplied and at least one row parses as open-ended) |
| DR-12 | high | **yes** | primary model did not converge even after the automatic knot backoff |

**Correction (2026-08-14):** an earlier revision of this file marked DR-04/DR-09/DR-11 as
"enforced upstream"/"n/a"/"folded into DR-08" respectively, which let `build_qc()`'s own DR-09
row quietly go missing for two acceptance rounds (the goodness-of-fit deviance test was computed,
found to reject the model's fit, and discarded with no guardrail catching it - see the DR-09
section below). All three are live, per-run rows in `qc/*_qc.md`, same as every other DR-xx rule.

## DR-01 - `covariance="indep"` (P2 sec 1.2)

Dropping Greenland & Longnecker's within-study correlation is never a neutral default:
`alcohol_crc`'s own linear trend moves by ~40% between `covariance="gl"` and `covariance="indep"`
(direction and magnitude are dataset-specific - the module re-computes the actual number for
*this* run rather than quoting the report's figure). Requesting `indep` always triggers a
parallel `gl` fit and reports the live percentage change. `MS_MISSING_COLUMN` fires first,
unconditionally, if `cases`/`n`/`type` are missing and `indep` was NOT explicitly requested -
there is no silent downgrade path (P2 NEVER #1).

## DR-02 - highest-vs-lowest footnote (P2 sec 3.3)

The traditional highest-vs-lowest contrast is computed and reported (the field expects it), but
never without stating that the "highest" dose category means a different absolute dose in every
study. An I2 of ~12% on this contrast can look reassuringly homogeneous while the doses being
contrasted range 4x across studies - the footnote is the only thing that makes that visible.

## DR-03 / DR-04 - reference dose handling (P2 sec 4.1/4.2)

`predict.dosresmeta(xref=)` matches by **exact equality** against the prediction grid, never by
interpolation - `xref=12` against `seq(0,60,10)` throws `subscript out of bounds`. The engine
always merges `--ref-dose` into the grid before calling `predict()`, so this class of failure is
structurally impossible from this module's own code path. `--ref-dose` has no default: it is a
methodological choice (unexposed / zero-dose referent, the median referent dose across studies,
or a guideline threshold), not a computational convenience, and the manuscript's Methods section
must say which convention was used and why.

## DR-05 - referent != lowest dose (P2 sec 4.3)

`center=TRUE` (hardcoded, `intercept=FALSE` hardcoded - neither is a CLI option, P2 sec 8.2)
centers each study on its **own referent row**, not on its lowest dose. When these coincide (the
common case) the distinction is invisible; when they do not (real data - three of
`coffee_mort`'s 22 studies), centering on the minimum instead of the referent silently shifts the
linear-trend coefficient by a few percent and the non-linearity P-value by several orders of
magnitude. DR-05 just lists which studies have this property so it can be spot-checked against
the source papers, not fixed.

## DR-06 - nadir/extremum + flat interval (P2 sec 4.4)

The exact "lowest-risk dose" reported by a paper is largely an artefact of the prediction grid's
resolution (a 0.5-unit step vs a 0.05-unit step can move the reported nadir by several tenths of
a unit on `coffee_mort`, while the RR at that point barely moves). The engine fixes the grid at
500 points (`--grid-points`, default 500 - change only deliberately, it is a reproducibility
commitment recorded in `provenance/`) and always reports the interval within 1% of the extremum
value alongside the point, never the point alone.

## DR-07 - knot-count sensitivity of the non-linearity call (P2 sec 5.3)

P-nonlinearity can move across 13 orders of magnitude between nk=3 and nk=6 on the same data,
sometimes crossing 0.05 in the process. `tables/*_knot_sensitivity.*` always reports nk=3/4/5 x
both feasible `proc` settings (BLOCKED cells explained, never silently omitted); DR-07 fires when
the significance call is unstable across that grid and forces an explicit caveat sentence into
Results.

## DR-08 - which heterogeneity statistic (P2 sec 6.1/2.4)

Three real pitfalls, all silent if not guarded against:

1. `dosresmeta`'s own `summary()$i2stat` field **does not exist** (`is.null()` is `TRUE`) - I2 is
   only ever printed, never returned as data, so a naive `summary(m)$i2stat` silently returns
   `NULL` rather than erroring. The engine always computes `(Q-df)/Q` from `$qstat` itself.
2. `metafor`'s own I2 definition (variance-component based) gives a **different number** on the
   same Q/df (72.7% vs 75.0% on `coffee_mort`'s linear trend) - both are legitimate, standard
   definitions, but a manuscript must say which one, and the two must never be silently mixed.
   The module reports the Q-based figure as primary and logs the metafor cross-check in `qc/`
   only, never as a substitute headline number.
3. A one-stage primary model has **no** Cochran Q / I2 at all (`summary(m_1stage)$qstat` is
   `NULL`) - the substitute is the variance partition coefficient (`vpc()`), which is a vector
   over the exposure range, not a single number, and must never be relabelled "I2." DR-08's own
   message is gated on the run's own `proc_used_linear`, never a fixed sentence: a pure one-stage
   run (either outcome_type) gets an explicit "not produced for this run" message instead of the
   two-stage boilerplate, which used to be printed unconditionally and asserted a statistic that
   was not actually reported anywhere in that run's own output (caught in module testing - a
   continuous-branch, one-stage-primary run's QC report claimed Q-based I2 reporting while
   reporting none).

## DR-09 - two-stage spline goodness of fit (P2 sec 6.3, MUST #11)

`dosresmeta::gof()`'s deviance test (Discacciati et al. PMID 26679736) and generalized R2/R2adj
are computed for every two-stage restricted-cubic-spline fit and land in three places: this QC
row, `tables/*_goodness_of_fit.*`, and `*_results.json`'s `gof` field. When the deviance test
formally REJECTS the model's fit (P<0.05) - which happens on real data, not just pathological
inputs - DR-09 fires and forces a Limitation sentence into the draft (more knots, or a one-stage
model, are the spec's own recommended responses) rather than letting a manuscript assert an
assessment whose adverse result was quietly discarded. Not defined for a one-stage primary
non-linear model (the variance partition coefficient is the one-stage substitute - see DR-08).

## DR-10 - Egger's two `model=` variants + the k<10 threshold (P2 sec 6.4)

`metafor::regtest()`'s default (`model="rma"`, a mixed-effects meta-regression) and its
`model="lm"` alternative (weighted least squares) can give opposite conclusions on the same data
(P=0.16 vs P=0.005 on `coffee_mort`). Both are reported once k>=10 study-level linear trends are
available; below that the Cochrane-standard low-power concern applies and the module reports
neither number, only the fixed "not formally assessed" sentence (P2 sec 6.4's documented
exception to "never refuse to compute a number the field expects"). Publication bias is always
computed on the **linear-trend** slopes (the first stage of a two-stage fit), never on the pooled
non-linear curve, which has no funnel-plot representation - the figure/table are labelled
accordingly.

On the **continuous branch**, study-level linear-trend slopes are never derived at all (they are a
two-stage binary-branch by-product of `covariance="gl"/"h"/"indep"`, not something `covariance=
"md"/"smd"` produces) - DR-10 reports this as a structural exclusion with the true study count,
never as a fabricated `k=0` "below the k>=10 threshold" (that phrasing is reserved for the binary
branch, where k really can be < 10).

## DR-11 - dose-assignment sensitivity (P2 sec 7.3)

Produced automatically whenever `dose_label` is supplied and at least one row parses as an
open-ended category: the linear trend is re-fit with the highest open category's assigned dose
scaled by 1.1/1.2/1.5, quantifying the one genuinely subjective step in the extraction process
rather than leaving it as an unstated assumption.

## DR-12 - non-convergence (P2 sec 8.1) - the one rule that blocks the draft

Raising `dosresmeta`'s `maxiter` does **not** fix a non-converged fit and the point estimate
drifts as iterations increase (measured directly: β1 moved 9.7% between `maxiter=100` and
`maxiter=2000`, still not converged) - `maxiter` is deliberately not a CLI option. The engine's
own response to non-convergence is to drop one knot and retry, down to a floor of `nk=3`,
recording every attempt. If even `nk=3` does not converge, the draft is withheld
(`draft/*_draft.md` says so explicitly) unless re-run with `--allow-nonconvergence` (keeps the
unconverged fit as primary, recorded in `provenance/`) or `--force`.
