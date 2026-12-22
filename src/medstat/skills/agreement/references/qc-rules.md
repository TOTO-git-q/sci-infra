# AG-01 .. AG-18 -- the `agreement` guardrail rules

Source of truth: `research/phase3/P3-agreement.md` section 5. This file is the operator-facing
version: what each rule means, what fires it, and what to do about it. Every row the engine emits
into `qc/<prefix>_warnings.csv` and `qc/<prefix>_warnings.md` carries one of these codes, a
severity, the run's analysis ID, a message, the evidence, the required action, a reader-facing
note, and the affected artifact.

`action` and `note` say the same thing to two different audiences. `action` is operator-facing and
may name a CLI flag, because whoever reads `qc/` is whoever will rerun the command. `note` is
reader-facing plain English and is the only one of the two rendered into
`report/<prefix>_results.md`, which is drafted to read as a paper's Results section. The constructor
refuses a `note` containing a flag name, and the release scan refuses a drafted report containing
one, so the two cannot drift back together by accident.

**Errors stop the run before any scientific artifact is written.** A results draft that exists at
all has already passed every error-severity rule. That is why most of the codes below appear in the
QC report only as warnings: the fatal ones show up on stderr as a typed `MS_*` condition instead,
and the staging directory is removed so nothing partial survives.

| Code | Severity | Fires when | What to do |
|---|---|---|---|
| AG-01 | error | a required column is absent, a rating is missing, a continuous value is non-finite, or a count is negative or non-integer | fix the input; the message names the field and the expected contract |
| AG-02 | error | a duplicate subject ID in wide data, a duplicate subject-rater pair in long data, a repeated cell in counts data, or a non-rectangular rating matrix | de-duplicate or complete the matrix; the module never listwise-deletes to make the shape work |
| AG-03 | error | `--labels` is absent, or the map does not cover every rater, method, category level, exposure level, or outcome level | add the missing keys; this is checked before any computation runs |
| AG-04 | error | an observed category is outside `--levels`, `--levels` repeats an entry, an ordinal scale was declared without `--levels`, or weights were requested for a nominal scale | declare the ordered level vector explicitly, or drop the weights |
| AG-05 | error | only one category is effectively in use, a continuous variable has zero variance, the differences have zero variance, or the chance denominator degenerates | the statistic is withheld; more variation or a different design is needed |
| AG-06 | warning | an expected cell count is below 5, an analytic interval leaves [-1, 1], or bootstrap replicates failed | report the interval as approximate, or rerun with `--ci-method bootstrap`; the out-of-range bound is retained, not clipped |
| AG-07 | warning | any kappa paradox threshold fires: observed agreement at or above 0.80 with kappa below 0.60, absolute prevalence index at or above 0.50, or absolute bias index at or above 0.20 | PABAK and the two indices are promoted into the main table and the paradox paragraph is written; read them together with Cohen's kappa, never instead of it |
| AG-08 | warning | the absolute binary bias index reaches the configured threshold, or (non-binary) the total-variation distance between the two raters' marginals exceeds 0.20 | show the marginals and describe which categories drive the divergence |
| AG-09 | error | Fleiss was requested with fewer than three raters, a variable number of ratings per subject, a missing rating, or without `irr` installed | use the two-rater Cohen route, complete the matrix, or install `irr`; Fleiss is not a multi-rater Cohen |
| AG-10 | error | ICC design metadata is absent, self-contradictory, or maps to a form outside the permitted table (including the fixed-raters plus absolute-agreement shortcut) | declare the design; `MS_ICC_DESIGN_AMBIGUOUS` names exactly what is missing |
| AG-11 | error | the ICC matrix is incomplete or unbalanced, has fewer than two subjects or raters, or the package reports a non-estimable model | supply a complete balanced matrix; the ICC is withheld rather than computed on a silently reduced sample |
| AG-12 | warning / error | warning: no clinical acceptability limits were prespecified. error: repeated subjects, clusters, or more than two methods | supply both limits to enable the compatibility statement, or reduce to one independent pair per subject |
| AG-13 | warning | Spearman correlation between the absolute difference and the pair mean reaches 0.40 with p below 0.05, a signed trend on the same criteria, an externally studentized difference above 3, or a Shapiro-Wilk p below 0.05 | describe the pattern; nothing is auto-transformed and no proportional-bias adjustment is applied, because either changes the estimand |
| AG-14 | error | a sensitivity or specificity is outside [0, 1], `Se + Sp <= 1` in a stratum, a differential analysis is missing a parameter, or a range or distribution is invalid | fix the assumption; the correction is not defined for a classifier no better than chance |
| AG-15 | warning / error | a scenario produces a non-positive corrected cell, or discarded simulation draws exceed 1% (warning) or 20% (error) | the invalid rows are withheld and counted; no continuity correction is available, so change the assumptions instead |
| AG-16 | warning | the reference standard behind the assumptions is itself imperfect or incompletely described (supplied via `--reference-note`) | keep the claim at "relative to the reference standard" and preserve the population and time window in the Methods |
| AG-17 | warning | a declared package is not installed, or the documented `psych` ICC fallback was used instead of `irr` | install the primary package to use the primary route; the fallback is recorded in the QC report, the Methods draft, and provenance |
| AG-18 | error | an estimate falls outside its own interval, an artifact carries a different estimand hash, a count is internally inconsistent, a raw column name reached a reader-facing artifact, an absolute path leaked, or a claim exceeded the module's ceiling | the release is blocked; nothing is promoted out of staging |

## The suite thresholds, and why they are disclosed

Five numbers in the table above are medstat guardrails rather than universal cutoffs, and each is
overridable on the command line so a study can prespecify its own:

| Threshold | Default | Flag |
|---|---|---|
| observed agreement in the paradox rule | 0.80 | `--paradox-agreement` |
| kappa in the paradox rule | 0.60 | `--paradox-kappa` |
| absolute prevalence index | 0.50 | `--paradox-prevalence-index` |
| absolute bias index | 0.20 | `--paradox-bias-index` |
| total-variation marginal divergence (non-binary) | 0.20 | `--marginal-divergence` |

The Bland-Altman diagnostic thresholds (absolute Spearman rho at or above 0.40 with p below 0.05;
externally studentized difference above 3) and the bias-analysis discard thresholds (1% warns, 20%
blocks) are fixed in this version and stated wherever they fire.

## Testing a rule deliberately

Dependency-refusal paths must be exercised in continuous integration even when every package is
installed. Set `MEDSTAT_AGREEMENT_SIMULATE_MISSING` to a comma-separated package list and the
boundary check treats those packages as absent:

```
MEDSTAT_AGREEMENT_SIMULATE_MISSING=vcd,episensr Rscript scripts/run_agreement.R ...
```

This is the controlled namespace shim the specification requires, and it is the only supported way
to test a missing dependency. Uninstalling a package to test the same path is not.
