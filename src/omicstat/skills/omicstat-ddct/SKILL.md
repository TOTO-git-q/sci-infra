---
name: omicstat-ddct
description: Normalize qPCR Ct values per biological unit to a validated reference gene and calibrator group with prespecified delta-delta-Ct and optional Welch or paired t tests.
modality: [bench_stats]
lane: R
empirical_hits: 47
---
## When to Use / Do Not Use
- Use: long-format Ct values with biological unit, technical well, gene and group, with a validated reference gene.
- Use: fold change of target genes against a prespecified calibrator group.
- Do not use: undetermined or over-limit Ct values (they are refused, not imputed).
- Do not use: a group comparison of arbitrary endpoints (use `omicstat-groupcompare`).

## Canonical Pipeline Position
`(start)` --(Ct file and assay validation JSON)--> **omicstat-ddct** --(delta-Ct per unit)--> `omicstat-groupcompare`
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--target-genes` | required | - | prespecified comma-separated target genes |
| `--reference-gene` | required | gapdh (5) | validated stable reference; state it, do not copy the majority |
| `--reference-group` | required | - | prespecified calibrator group |
| `--unit-col` / `--well-col` | required | - | biological unit and technical well identity |
| `--design` | required | - | independent or paired |
| `--inference` | required | - | descriptive, welch or paired-t on delta-Ct |
| `--ct-max` | required | - | assay detection limit; Ct above it is refused |
| `--assay-validation` | required | - | JSON declaring near-equal efficiency and a stable reference |
| `--adjust` / `--family-size` | required | - | multiplicity across target-versus-calibrator comparisons |

## Minimal Calling Example
```json
{"module": "omicstat-ddct", "engine": "container", "args": {"input": "/workspace/ct_long.csv", "ct-col": "ct", "gene-col": "gene", "group-col": "group", "unit-col": "unit", "well-col": "well", "well-layout": "separate", "target-genes": "c-myc", "reference-gene": "GAPDH", "reference-group": "Brain", "group-order": "Brain,Kidney", "design": "independent", "inference": "descriptive", "ct-max": 40, "assay-validation": "/workspace/assay.json", "adjust": "none", "family-size": 1, "ci-level": 0.95, "display": "bar", "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: a group with a single biological unit, or columns that are not distinct.
- `OS_INVALID_INPUT`: undetermined, nonpositive or over-limit Ct values.
- `OS_MISSING_PARAMETER`: a required declaration such as the unit column is absent.
- Trap: counting technical wells as replicates; the biological unit is the replicate.

## Outputs & Figures
- `tables/biological_units.csv`: delta-Ct per biological unit and gene.
- `tables/summary.csv`: fold change and interval per target gene and group.
- Figures: delta-Ct points per target gene, fold-change plot per target gene.
