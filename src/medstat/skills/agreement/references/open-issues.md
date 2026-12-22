# Open issues -- `agreement`

Written during the build on 2026-08-23. Everything here is a known, deliberate gap or an
environment fact, not a hidden defect.

## 1. The native R library is missing two of the five declared packages

Re-measured on 2026-08-23 after the container image was updated (this section previously said the
container lacked `vcd`; it no longer does):

| Package | Role | Native R 4.6.0 | `medstat-r` container |
|---|---|---|---|
| `vcd` | primary two-rater kappa coefficient and SE | 1.4-14 | 1.4-13 |
| `epiR` | PABAK, prevalence index, bias index | 2.0.96 | 2.0.93 |
| `irr` | Fleiss' kappa; primary ICC | **absent** | 0.85 |
| `psych` | documented constrained ICC fallback | 2.6.5 | 2.6.5 |
| `episensr` | deterministic and probabilistic bias analysis | **absent** | 2.1.0 |

Consequence today: the container runs all four routes. Natively, the kappa route runs, the ICC
route runs through the documented `psych` fallback, and the Fleiss and bias-analysis routes are
refused. Every refusal is a typed `MS_PACKAGE_MISSING` that names the package and leaves no
artifact.

**Request to whoever maintains the native library**: add `irr` and `episensr`. Then both
environments can run all four routes and the smoke test's environment-aware branches collapse to
the full assertion set.

The smoke test is written to pass in both libraries: each route asserts either the scientific result
or the typed refusal, so this split does not mask a regression. Re-measured on 2026-08-23 from a
neutral empty directory outside the repository: native 124 assertions, 0 failures; container 146
assertions, 0 failures.

The two engines are not interchangeable on the ICC route, and the module now says so in the AG-17
fallback text: `psych::ICC` fits the variance components by a mixed model, so on a matrix where the
rater variance sits at the boundary its point estimate and interval can differ from `irr::icc` under
an unchanged estimand hash. On the specification's own section 8.4 fixture the two engines give
ICC(3,1) = 0.9477 and 0.9511.

## 2. Two places where the specification and the suite contract disagree, and how it was resolved

**Effect-table column names.** `research/phase3/P3-agreement.md` section 6.1 says the effect table
"follows the shared 20-column schema exactly" and then lists column names that are not the shared
schema's (`ci_lower`/`ci_upper`/`model_label`/`estimand_hash`/`status` instead of
`ci_low`/`ci_high`/`analysis_id`/`model_spec_hash`). `_shared/docs/CONVENTIONS.md` section 1 is
explicit that a new module must not invent effect-table column names. The literal list was therefore
treated as a spec-authoring slip and the real `EFFECT_TABLE_SCHEMA` is used, with the spec's
semantics mapped onto it: `model_label` and `reference_group` folded into `analysis_id`, `term`, and
`notes`; `estimand_hash` carried in `model_spec_hash`. One column IS appended beyond the schema:
`status` (`primary` / `sensitivity` / `descriptive` / `withheld`), because the spec makes it
load-bearing - PABAK must be provably not `primary`. It is appended after validation, so no shared
helper sees an unexpected column.

**`report/` versus `draft/`, and Markdown table twins.** The spec's artifact contract names
`report/` and lists only `.csv` tables; the suite build brief asks for `draft/` and for `csv+md`.
The spec's directory name was kept (`report/`), figure legends and table titles were folded into
`report/<prefix>_results.md` rather than given their own files, and a `.md` three-line twin is
emitted next to every `.csv` because the reader-facing surface the acceptance judge reads is the
rendered table, and every sibling module in the suite ships one. Both twins render from the same
canonical object, so they cannot disagree.

## 3. Deliberate v1 refusals, each needing its own reviewed estimand before it can be added

1. **Repeated-measures and clustered Bland-Altman.** More than one pair per subject needs a
   different variance estimator; approximating it with the ordinary limits understates uncertainty.
2. **Missing-rater designs.** Mixed models or generalizability theory, not listwise deletion.
3. **Correlated sensitivity and specificity draws** in the probabilistic bias analysis. Currently
   independent, and the report says so.
4. **Bias analysis beyond a crude binary 2x2**: exposure misclassification, adjusted regression,
   survival outcomes, non-binary outcomes, and multiple simultaneous error mechanisms.
5. **Latent-class models of an imperfect reference standard.**

## 4. Smaller items

- **The ICC route emits no figure.** The spec's artifact contract declares only three figures
  (heatmap, Bland-Altman, bias-analysis sensitivity), and the module does not emit undeclared
  artifacts. A reliability plot -- readers on the x axis against subject means, or a per-subject
  range plot -- would help a reader and should be added to the contract first.
- **Bootstrap coverage for very sparse kappa tables is unvalidated.** `--ci-method bootstrap` exists
  and is honest about being a subject-level percentile interval, but it is not the default, because
  its coverage on 2x2 tables with a near-empty cell has not been checked by simulation.
- **The raw-name leak scan skips short and lower-case-word column names.** A column literally called
  `exposure` or `n` cannot be distinguished from ordinary prose, so only identifiers containing an
  underscore, a dot, a digit, or an internal capital are scanned. This is a detection limit, not a
  permission: the label map is still mandatory for every reader-facing entity.
- **The domain `tables/*.csv` are twins of the `.md`, not machine-precision stores.** They hold the
  same display strings the rendered table shows (`0.87`, `[0.81, 0.92]`), because they exist so a
  reader can open the table in a spreadsheet, not so a downstream program can recompute from it.
  Machine precision lives in `tables/<prefix>_effects.csv` and `machine/<prefix>_results.json`,
  which are the two surfaces the artifact contract points a program at. The one column deliberately
  present in the CSV twin and absent from the `.md` is `Engine`: MUST-07 requires the engine and
  version per interval row, and no published results table prints a package version.
- **Diagnostic-accuracy handoff is not yet a versioned schema.** `--reference-note` carries the
  free-text limitation and fires `AG-16`, but a machine-readable handoff (TP/FN/TN/FP plus scope
  metadata from the `diagnostic-accuracy` module) needs a schema agreed by both modules.

## 5. One real bug found during the build, recorded so it is not reintroduced

A top-level `on.exit()` in a script run by `Rscript` does **not** fire when `stop()` aborts the
script. Every typed refusal was therefore leaving its `.staging_*` directory inside `--outdir`,
which is exactly the partial-artifact state the specification's safe-execution requirement forbids.
The fix is `options(error = function() { cleanup(); quit(status = 1) })`, which is the handler
non-interactive R actually runs, plus an explicit `quit` so the exit status stays non-zero. Any
future module that stages artifacts should use the same pattern rather than `on.exit`.
