---
name: maftools-landscape
description: Summarize a somatic MAF with maftools as an oncoplot, tumor mutation burden against a declared callable territory, gene summaries and co-occurrence tests.
modality: [genomics_wes_wgs]
lane: R
empirical_hits: 17
---
## When to Use / Do Not Use
- Use: a somatic MAF from WES or WGS calling, to see the mutation landscape of a cohort.
- Use: tumor mutation burden in mutations per Mb with an explicit callable territory.
- Do not use: survival or clinical associations of mutations (use `survival-expr`).
- Do not use: germline variants or a panel without a declared callable territory.

## Canonical Pipeline Position
`(start)` --(MAF file or verified MAF run)--> **maftools-landscape** --(MAF)--> report
Pipelines: `CP-036-genomics_wes_wgs-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--call-source` | required | - | caller, genome build and filters of the MAF |
| `--capture-size` | none | - | callable territory in Mb; or give `--capture-regions` |
| `--capture-regions` | none | - | region TSV; needs `--capture-regions-source` |
| `--clinical` | none | - | TSV with Tumor_Sample_Barcode |
| `--use-all` | true | - | include every Mutation_Status value |
| `--remove-duplicates` | true | - | drop repeated variants |
| `--top` | 10 | - | genes in the oncoplot; display only |
| `--ignore-cnv` | true | - | exclude copy number from TMB |
| `--interaction-top` | 25 | - | gene universe of the co-occurrence test |

## Minimal Calling Example
```json
{"module": "maftools-landscape", "engine": "container", "args": {"input": "/workspace/somatic.maf", "call-source": "Mutect2 hg38 PASS filter", "capture-size": 50}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: neither `--capture-size` nor `--capture-regions`, or regions without a source declaration.
- `OS_INVALID_INPUT`: the input is not a MAF object or holds no samples.
- `OS_MISSING_COLUMN`: the clinical table lacks Tumor_Sample_Barcode.
- `OS_CONFLICTING_PARAMETERS`: read policies given for a MAF that was already read upstream.
- Trap: a TMB computed on the wrong callable territory is off by that factor.

## Outputs & Figures
- `tables/tmb.csv`: mutations per Mb for each sample.
- `tables/gene_summary.csv`: mutation counts per gene.
- `tables/sample_summary.csv`: variant classes per sample.
- `tables/interactions.csv`: co-occurrence and mutual exclusivity tests.
- Figures: oncoplot, mutation summary, TMB plot.
