---
name: omicstat-groupcompare
description: Compare a continuous endpoint between groups of independent biological units with prespecified t, Wilcoxon, ANOVA or Kruskal tests and one multiplicity family.
modality: [bench_stats, clinical_survival, lipidomics_metabolomics, microbiome, other, proteomics]
lane: R
empirical_hits: 158
---
## When to Use / Do Not Use
- Use: one endpoint per biological unit in two or more groups, with the test and the comparisons fixed beforehand.
- Use: paired designs, with the subject column as the unit.
- Do not use: repeated measures per subject over time (use `lme4-lmm`).
- Do not use: thousands of features tested at once (use `omicstat-intensity-diff` or `limma-array`).

## Canonical Pipeline Position
`omicstat-ddct` --(delta-Ct per unit)--> **omicstat-groupcompare** --(effect_table)--> report
Pipelines: `CP-011-bench_stats-core`, `CP-026-proteomics-core`, `CP-031-clinical_survival-core`, `CP-041-other-core`, `CP-046-lipidomics_metabolomics-core`, `CP-060-microbiome-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--response-col` / `--group-col` / `--unit-col` | required | - | endpoint, group and biological unit columns |
| `--design` | required | - | independent or paired |
| `--technical-policy` | required | - | reject duplicates or mean declared technical repeats |
| `--pairwise-test` | required | - | none, welch, student, paired-t or wilcoxon; fixed beforehand |
| `--omnibus` | required | - | none, anova, welch-anova or kruskal |
| `--adjust` / `--family-size` | required | - | one family; family size at least the number of tests |
| `--ci-level` | required | - | two-sided confidence level |
| `--display` | required | - | box, bar or interval |

## Minimal Calling Example
```json
{"module": "omicstat-groupcompare", "engine": "container", "args": {"input": "/workspace/endpoints.csv", "response-col": "extra", "group-col": "group", "unit-col": "ID", "group-order": "1,2", "design": "paired", "technical-policy": "reject", "comparisons": "/workspace/comparisons.csv", "pairwise-test": "paired-t", "omnibus": "none", "rank-method": "not-applicable", "adjust": "none", "family-size": 1, "ci-level": 0.95, "display": "box", "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: a unit appears twice in a group (pseudoreplication) or a pair is incomplete.
- `OS_INVALID_INPUT`: a response is not finite.
- `OS_CONFLICTING_PARAMETERS`: `--rank-method` does not match the chosen test.
- `OS_MISSING_PARAMETER`: a required declaration such as the unit column is absent.
- Trap: choosing the test after looking at the data or the diagnostics; the diagnostics never change the test.

## Outputs & Figures
- `tables/tests.csv`: each requested test with statistic, P and adjusted P.
- `tables/effect_table.csv`: effect sizes with confidence intervals per comparison.
- `tables/biological_units.csv`: the units that entered each group.
- `tables/summary.csv`: group summaries.
- Figures: group comparison plot of the biological units.
