---
name: chipseeker-chromatin
description: Annotate ChIP-seq or ATAC peaks with nearest transcript or gene, genomic region and distance to TSS using ChIPseeker against a declared hg38 or mm10 genome.
modality: [atac_chip]
lane: R
empirical_hits: 39
---
## When to Use / Do Not Use
- Use: a BED-like peak file from one peak caller and a known genome build (hg38 or mm10).
- Use: a descriptive summary of where peaks fall relative to genes (promoter, intron, intergenic).
- Do not use: differential binding or accessibility between conditions; that needs read counts and replicates.
- Do not use: a claim that the nearest gene is the regulated gene; for functional enrichment of a gene list use `clusterprofiler-ora`.

## Canonical Pipeline Position
(start) --(peak file, BED)--> **chipseeker-chromatin** --(peak_annotation)--> (tables for reporting)
Pipelines: `CP-016-atac_chip-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--peaks` | required | - | tab-separated chrom, 0-based start, end; no header |
| `--genome` | required | - | declared build; chromosome names must be UCSC style |
| `--tss-upstream` / `--tss-downstream` | 3000 / 3000 | - | promoter window in bp; state it in the methods |
| `--level` | transcript | - | transcript or gene features as the nearest target |
| `--overlap` | TSS | - | `all` lets any overlapping gene win over a nearer TSS |
| `--annotate-symbols` | true | - | adds ENTREZID, ENSEMBL, SYMBOL, GENENAME |
| `--development-mode` | off | - | switch that every run of this module needs |

## Minimal Calling Example
```json
{"module": "chipseeker-chromatin", "engine": "container", "args": {"peaks": "/workspace/peaks.bed", "genome": "hg38", "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: the peak file is not tab-separated chrom, integer start >= 0, end > start.
- `OS_REFDATA_MISMATCH`: no peak chromosome exists in the declared genome (for example Ensembl names without `chr`).
- `OS_INVALID_PARAMETER`: `--genome` is not hg38 or mm10, or a window is outside its range.
- Trap: a wrong `--genome` still annotates; coordinates cannot be checked against the build.

## Outputs & Figures
- `tables/peak_annotation.csv`: one row per annotated peak with region, nearest gene id, distanceToTSS and symbols.
- `tables/annotation_summary.csv`: peak count and fraction per genomic region.
- `qc/qc_results.csv`: rules CSC-01..CSC-05.
- `objects/annotation.rds`: native ChIPseeker csAnno object.
- Figures: cumulative distribution of the distance to the nearest TSS.
