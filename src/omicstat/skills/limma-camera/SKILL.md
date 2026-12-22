---
name: limma-camera
description: Test gene sets on continuous expression or a ranked list with limma camera or cameraPR (competitive) or fry, roast and mroast (self-contained).
modality: [utility]
lane: R
empirical_hits: 9
---
## When to Use / Do Not Use
- Use: a competitive question, whether a set ranks higher than other genes, on expression or a signed ranked list.
- Use: a self-contained question, whether any gene of a set is changed, with fry, roast or mroast.
- Do not use: over-representation of a thresholded gene list (use `clusterprofiler-ora`).
- Do not use: batch-corrected matrices or GSVA scores as input; both are refused.

## Canonical Pipeline Position
`limma-voom` --(expression_matrix / ranked_list)--> **limma-camera** --(enrichment_table)--> report
Pipelines: none; no corpus pipeline names this module.

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--question` | required | - | competitive or self-contained; fix before computing |
| `--self-contained-method` | none | - | fry, roast or mroast; required for self-contained |
| `--collection` | msigdb_collections | msigdb (1) | offline registered collection, or user with `--gene-sets` |
| `--input-scale` | none | - | scale of a CSV input: logcpm, vst or normalized_array |
| `--block-col` | none | - | repeated-unit column for self-contained tests |
| `--correlation` | none | - | within-block correlation, prespecified or upstream |
| `--alpha` | 0.05 | - | BH level of the reported calls |
| `--nrot` | 9999 | - | rotations of roast and mroast |

## Minimal Calling Example
```json
{"module": "limma-camera", "engine": "container", "args": {"from-run": "<outdir of the limma-voom run>", "question": "competitive"}}
```

## Guardrails & Refusals
- `OS_RANKING_UNDIRECTIONAL`: a ranked list without a signed direction cannot feed cameraPR.
- `OS_INVALID_DESIGN`: repeated-unit IDs are empty or the gene-set design is rank deficient.
- `OS_PSEUDOREPLICATION`: a group has fewer than two independent repeated units.
- `OS_EMPTY_DATA`: no registered gene set overlaps the input IDs.
- Trap: reading a competitive result as a self-contained one; the two null hypotheses differ.

## Outputs & Figures
- `tables/gene_set_table.csv`: one row per tested set (direction, P, BH adjusted P).
- `tables/gene_set_selection.csv`: sets kept and dropped, with reasons.
- `tables/design.csv`: the design used for the test.
- `qc/qc_results.csv`: design and overlap rules.
- Figures: none.
