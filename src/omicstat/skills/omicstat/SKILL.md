---
name: omicstat
description: >
  Router of the omicstat MCP suite. Maps an omics or laboratory-statistics question to
  one installed module or to a canonical --from-run pipeline: bulk and single-cell
  expression (Seurat, Bioconductor, scverse), enrichment and pathway scores, networks,
  somatic mutations, proteomics, expression-linked survival and ROC, qPCR, dose-response
  and other bench statistics. Use the decision table, then the pipeline index, then the
  routing table; call omicstat_describe before the first run of any module.
---
# omicstat router

Route in three steps and never run a module that the routing table (section 5) does not list.

1. **Modality**: match the user's data to one row of the decision table (section 1).
2. **Pipeline**: take that row's canonical chain (section 2; full DAG in `skills/omicstat/pipelines.json`). Run an optional step only when its condition holds.
3. **Module**: confirm the entry in the routing table, read `omicstat_describe(module)`, then call `omicstat_run`.

## 1. Modality decision table

| The user has... | Pipeline | First module |
|---|---|---|
| A Seurat object, or names Seurat, SCTransform, FindClusters, Harmony-in-Seurat, AddModuleScore | `CP-001-scrnaseq-core/seurat` | `seurat-qc` |
| A SingleCellExperiment, or names scran, scater, batchelor, fastMNN | `CP-001-scrnaseq-core/bioconductor` | `scater-qc` |
| An AnnData/.h5ad, or names scanpy, scVI, scANVI | `CP-001-scrnaseq-core/scverse` | `scanpy-qc` |
| An unfiltered droplet matrix (cells not yet called) | Seurat or Bioconductor lane | `dropletutils-emptydrops` |
| A gene x sample count matrix (bulk RNA-seq) | `CP-006-bulk_rnaseq-core` | `deseq2-qc` |
| A normalized log2 microarray matrix | `CP-006-bulk_rnaseq-core` | `limma-array` |
| Only a gene list, or only a full ranking | `CP-006-bulk_rnaseq-core` (enrichment step) | `clusterprofiler-ora` or `fgsea-prerank` |
| qPCR Ct, assay readouts, dose-response, method agreement, biomarker ROC, sample size | `CP-011-bench_stats-core` | per question (section 2) |
| A peak x sample count matrix (ATAC/ChIP peaks already called) | `CP-016-atac_chip-core` | `edger-qlf` |
| Protein feature- or protein-level intensities | `CP-026-proteomics-core` | `msstats-diff` |
| Expression plus right-censored survival | `CP-031-clinical_survival-core` | `survival-expr` |
| An annotated somatic MAF | `CP-036-genomics_wes_wgs-core` | `maftools-landscape` |
| Normalized log metabolite or lipid intensities | `CP-046-lipidomics_metabolomics-core` | `limma-array` (`--platform other`) |
| Normalized methylation M-values | `CP-055-methylation-core` | `limma-array` (`--platform other`) |
| An ASV/taxon count table | `CP-060-microbiome-core` | `deseq2-wald` |
| Multiome data (RNA part) | `CP-051-multiomics-core` | `seurat-qc` |

An explicit ecosystem, a reproduction target or a named ecosystem-specific method settles the single-cell lane. With none of these, ask for the ecosystem; do not assert a majority.

## 2. Canonical pipelines (`pipelines.json`)

`->` is a handoff (`--from-run` with the previous run directory unless the DAG says file). `[ ]` marks an optional step. `planned:` names a capability that no installed module has yet; answer "not covered by omicstat yet" for it. A step's `candidates` in `pipelines.json` are built modules awaiting acceptance; they are not in the routing table, so treat them as planned.

| Pipeline | Chain | Planned gaps |
|---|---|---|
| `CP-001-scrnaseq-core/seurat` | [dropletutils-emptydrops] -> seurat-qc -> seurat-cluster -> [seurat-integrate] -> singler-annotate or seurat-modulescore -> seurat-markers -> [clusterprofiler-ora / fgsea-prerank] ; [muscat-pseudobulk] [speckle-propeller] [monocle3-trajectory] [cellchat-communication] | doublets, ambient RNA |
| `CP-001-scrnaseq-core/bioconductor` | [dropletutils-emptydrops] -> scater-qc -> scran-cluster -> [batchelor-integrate] -> singler-annotate -> scran-markers ; [aucell-score] [muscat-pseudobulk] [speckle-propeller] [slingshot-trajectory] [cellchat-communication] | doublets, ambient RNA |
| `CP-001-scrnaseq-core/scverse` | scanpy-qc -> scanpy-cluster -> [scvi-integrate] -> scanpy-annotate or scanvi-annotate or singler-annotate -> scanpy-markers ; [singler-annotate -> muscat-pseudobulk] | doublets, ambient RNA, velocity |
| `CP-006-bulk_rnaseq-core` | deseq2-qc -> [sva-batch] -> deseq2-wald (or edger-qlf, limma-voom, deseq2-lrt) -> clusterprofiler-ora (or clusterprofiler-gsea, fgsea-prerank) ; [gsva-score] [immunedeconv-infiltration] [wgcna-network] | none |
| `CP-011-bench_stats-core` | [omicstat-samplesize] ; [omicstat-ddct] -> omicstat-groupcompare (or lme4-lmm -> [emmeans-contrast], drc-dose, drc-calibrate, nlme-dose, omicstat-agreement, proc-roc) | none |
| `CP-016-atac_chip-core` | edger-qlf (or deseq2-wald) on a peak count matrix -> [clusterprofiler-ora] | differential binding (DiffBind), peak annotation, scATAC |
| `CP-021-spatial-core` | [seurat-modulescore on a non-spatial object] ; [fgsea-prerank] | spatial QC/domains, spot deconvolution |
| `CP-026-proteomics-core` | msstats-diff (or proda-diff, limma-array) -> clusterprofiler-ora ; [omicstat-groupcompare] | DEP-style normalization/imputation |
| `CP-031-clinical_survival-core` | [deseq2-qc] -> [gsva-score] -> survival-expr (or glmnet-coxsig) ; [proc-roc] [omicstat-groupcompare] | none |
| `CP-036-genomics_wes_wgs-core` | maftools-landscape | variant calling and annotation are upstream |
| `CP-041-other-core` | [deseq2-wald / edger-qlf on counts] ; [omicstat-groupcompare] ; [gsva-score] | assay-specific preprocessing is upstream |
| `CP-046-lipidomics_metabolomics-core` | limma-array (or omicstat-groupcompare) -> [fgsea-prerank with user sets] | normalization/scaling/imputation |
| `CP-051-multiomics-core` | seurat-qc -> seurat-cluster -> [seurat-integrate] -> singler-annotate -> seurat-markers ; [aucell-score] [monocle3-trajectory] | chromatin assay, regulons, velocity |
| `CP-055-methylation-core` | [sva-batch] ; limma-array (or limma-dupcor) -> [fgsea-prerank / clusterprofiler-ora] | array normalization, DMR calling |
| `CP-060-microbiome-core` | deseq2-wald on ASV counts ; [omicstat-groupcompare on diversity indices] | diversity, compositional differential abundance |

## 3. Routing rules

- One ecosystem per single-cell chain. A front-end switch is refused with `OS_ECOSYSTEM_MIXED`; a neutral back end (singler-annotate, muscat-pseudobulk, speckle-propeller, cellchat-communication, trajectories) records the crossing as `OS_ECOSYSTEM_CROSSING` and proceeds.
- Objects processed outside omicstat re-enter at the lane QC step; a handoff needs a hash-verified upstream omicstat run.
- Between-condition questions need replicated biological units: single-cell condition effects go to muscat-pseudobulk (expression) or speckle-propeller (proportions); cluster markers are descriptive only.
- A batch-corrected matrix never enters inference: keep original counts and put batch in the design. Display curation (scanpy-purity, scanpy-ingest, display caps) never feeds proportions, pseudobulk, markers or DE.
- Multi-group or time-course omnibus questions go to deseq2-lrt; repeated measures to limma-dupcor (expression) or lme4-lmm (bench readouts).
- A gene symbol that spells a method name (FRY, CAMERA, ROAST) is a gene. KEGG, MSigDB and other unbundled collections run from a user-supplied local GMT with declared provenance; without one, the module refuses with `OS_REFDATA_MISSING`.
- Do not switch engines after looking at significance.
- Not covered (answer so, do not route to a near module): FASTQ QC, alignment and quantification, peak and variant calling, spatial-domain methods, RNA velocity, GWAS and fine-mapping, CNV inference, and every `planned` gap above.

## 4. Running through MCP

- Tools: `omicstat_list_modules`, `omicstat_describe`, `omicstat_run`, `omicstat_read`, `omicstat_validate_publication`, `omicstat_create_study_contract`.
- `omicstat_run(module, args, engine, study_contract)`: `args` uses the entry's own flags without leading `--`; unknown flags are refused. Every `<path>` flag value must resolve under the allowed roots. Chain steps with `from-run` set to the previous run's `outdir`.
- Parameters: use the module's locked default or a value the user states, with its source. Thresholds, resolutions, PC/HVG counts and cutoffs are never invented.
- StudyContract: for omics designs pass `design_formula`, `biological_unit`, `contrast` (variable, target, reference, measure), `covariates`, `multiple_testing`, `outcomes` (feature space), `missing_data` and `analysis_sets`; no clinical timepoint is needed.
- Read `exit_code`, `qc_triggered`, `engine_warnings`, `degenerate_estimates`, `effect_table`, `upstream_runs` and the publication `status` before reporting any number. Self-test modules produce no research results.

## 5. Routing table
<!-- registry:begin -->
| Use when the question is... | Module | CLI entry script | Lane |
|---|---|---|---|
| Test the R environment and output contract | `omicstat-selftest` | `scripts/run_omicstat_selftest.R` | R |
| Test the Python environment and cross-lane figure contract | `omicstat-selftest-py` | `scripts/run_omicstat_selftest_py.py` | py |
| Two-group bulk RNA-seq or a prespecified contrast; DESeq2 Wald and shrinkage | `deseq2-wald` | `scripts/run_deseq2_wald.R` | R |
| Bulk RNA-seq sample QC, variance stabilization, PCA and distances | `deseq2-qc` | `scripts/run_deseq2_qc.R` | R |
| Multi-group or time-course bulk expression likelihood-ratio test | `deseq2-lrt` | `scripts/run_deseq2_lrt.R` | R |
| Bulk count differential expression with edgeR quasi-likelihood | `edger-qlf` | `scripts/run_edger_qlf.R` | R |
| RNA-seq linear modelling with voom or explicit sample-quality weights | `limma-voom` | `scripts/run_limma_voom.R` | R |
| Already-normalized microarray expression differential analysis | `limma-array` | `scripts/run_limma_array.R` | R |
| Repeated-measure expression analysis with a prespecified subject block | `limma-dupcor` | `scripts/run_limma_dupcor.R` | R |
| Batch correction for visualization/scoring, or surrogate variables | `sva-batch` | `scripts/run_sva_batch.R` | R |
| Over-representation of a thresholded gene list against tested genes | `clusterprofiler-ora` | `scripts/run_clusterprofiler_ora.R` | R |
| Ranked gene-set enrichment using clusterProfiler | `clusterprofiler-gsea` | `scripts/run_clusterprofiler_gsea.R` | R |
| Compare enrichment across prespecified gene lists | `clusterprofiler-compare` | `scripts/run_clusterprofiler_compare.R` | R |
| Fast enrichment of a full prespecified ranked gene list | `fgsea-prerank` | `scripts/run_fgsea_prerank.R` | R |
| One pathway score per sample; not an automatic inference route | `gsva-score` | `scripts/run_gsva_score.R` | R |
| Competitive or self-contained gene-set tests; single roast tests one set | `limma-camera` | `scripts/run_limma_camera.R` | R |
| AnnData raw-count QC with explicitly supplied cell/gene/doublet thresholds | `scanpy-qc` | `scripts/run_scanpy_qc.py` | py |
| AnnData normalization, HVG, PCA, Leiden and UMAP | `scanpy-cluster` | `scripts/run_scanpy_cluster.py` | py |
| Descriptive cluster markers, never cell-wise condition inference | `scanpy-markers` | `scripts/run_scanpy_markers.py` | py |
| CPU scVI latent-space batch integration, preserving original counts/clusters | `scvi-integrate` | `scripts/run_scvi_integrate.py` | py |
| Marker-panel descriptive cluster naming with an explicit label map | `scanpy-annotate` | `scripts/run_scanpy_annotate.py` | py |
| Neighbour purity and isolated-cell flags for UMAP display curation | `scanpy-purity` | `scripts/run_scanpy_purity.py` | py |
| Query projection onto a fixed reference UMAP with ingest | `scanpy-ingest` | `scripts/run_scanpy_ingest.py` | py |
| CPU scANVI label transfer from a verified local scVI run | `scanvi-annotate` | `scripts/run_scanvi_annotate.py` | py |
| Seurat raw-count quality control | `seurat-qc` | `scripts/run_seurat_qc.R` | R |
| Seurat normalization and clustering | `seurat-cluster` | `scripts/run_seurat_cluster.R` | R |
| Seurat batch integration | `seurat-integrate` | `scripts/run_seurat_integrate.R` | R |
| Seurat cluster markers | `seurat-markers` | `scripts/run_seurat_markers.R` | R |
| Seurat gene-program scores | `seurat-modulescore` | `scripts/run_seurat_modulescore.R` | R |
| SCE per-cell quality control | `scater-qc` | `scripts/run_scater_qc.R` | R |
| SCE pooling, HVG, PCA, graph clustering and UMAP | `scran-cluster` | `scripts/run_scran_cluster.R` | R |
| SingleCellExperiment batch integration | `batchelor-integrate` | `scripts/run_batchelor_integrate.R` | R |
| SingleCellExperiment cluster marker scores | `scran-markers` | `scripts/run_scran_markers.R` | R |
| Single-cell gene-set activity by AUCell | `aucell-score` | `scripts/run_aucell_score.R` | R |
| Reference cell-type annotation by SingleR | `singler-annotate` | `scripts/run_singler_annotate.R` | R |
| Replicated differential expression within cell types / pseudobulk | `muscat-pseudobulk` | `scripts/run_muscat_pseudobulk.R` | R |
| Cell-type proportion differences across replicated samples | `speckle-propeller` | `scripts/run_speckle_propeller.R` | R |
| Inferred cell-cell ligand-receptor communication by CellChat | `cellchat-communication` | `scripts/run_cellchat_communication.R` | R |
| Monocle3 graph trajectory, rooted pseudotime and graph-associated genes | `monocle3-trajectory` | `scripts/run_monocle3_trajectory.R` | R |
| Lineages and pseudotime / Slingshot, tradeSeq | `slingshot-trajectory` | `scripts/run_slingshot_trajectory.R` | R |
| Normalized bulk expression: exploratory coexpression modules and traits | `wgcna-network` | `scripts/run_wgcna_network.R` | R |
| Somatic MAF: mutation landscape, TMB and cooccurrence | `maftools-landscape` | `scripts/run_maftools_landscape.R` | R |
| Human bulk TPM: explicit offline infiltration method | `immunedeconv-infiltration` | `scripts/run_immunedeconv_infiltration.R` | R |
| Independent biological-unit dose-response estimation | `drc-dose` | `scripts/run_drc_dose.R` | R |
| Gaussian linear mixed-effects models for repeated subjects | `lme4-lmm` | `scripts/run_lme4_lmm.R` | R |
| Declared marginal contrasts from a verified lme4 candidate model | `emmeans-contrast` | `scripts/run_emmeans_contrast.R` | R |
| Two-group protein abundance with probabilistic dropout | `proda-diff` | `scripts/run_proda_diff.R` | R |
| MSstats protein abundance contrasts with declared biological replication | `msstats-diff` | `scripts/run_msstats_diff.R` | R |
| Standard-curve inverse prediction and dilution titers | `drc-calibrate` | `scripts/run_drc_calibrate.R` | R |
| Repeated-subject nonlinear dose-response models | `nlme-dose` | `scripts/run_nlme_dose.R` | R |
| Prespecified biological-unit tests, source advisory diagnostics, or independent fixed-grid distribution effects | `omicstat-groupcompare` | `scripts/run_omicstat_groupcompare.R` | R |
| Normalize qPCR Ct per biological unit and reference gene using prespecified delta-delta-Ct | `omicstat-ddct` | `scripts/run_omicstat_ddct.R` | R |
| Associate prespecified genes with right-censored survival using expression handoff, continuous Cox and declared KM cutoffs | `survival-expr` | `scripts/run_survival_expr.R` | R |
| Train a prespecified expression LASSO-Cox signature and validate frozen coefficients with time-dependent ROC | `glmnet-coxsig` | `scripts/run_glmnet_coxsig.R` | R |
| Run Reactome over-representation with explicit eligible Entrez background and frozen offline annotation | `reactomepa-ora` | `scripts/run_reactomepa_ora.R` | R |
| Identify nonempty droplets with emptyDrops from unfiltered counts and explicit FDR/lower | `dropletutils-emptydrops` | `scripts/run_dropletutils_emptydrops.R` | R |
| A priori independent biological-unit sample sizes or event requirements for five explicit laboratory designs | `omicstat-samplesize` | `scripts/run_omicstat_samplesize.R` | R |
| Explicit-design method or rater agreement: Bland-Altman limits and CI, ICC form, Cohen or Fleiss kappa | `omicstat-agreement` | `scripts/run_omicstat_agreement.R` | R |
| Independent-unit biomarker discrimination, explicit-direction ROC/AUC, exploratory cutoffs and adjusted paired DeLong comparisons | `proc-roc` | `scripts/run_proc_roc.R` | R |
| Score and call heterotypic doublets in one droplet library with scDblFinder from raw UMI counts and an explicit expected doublet rate | `scdblfinder-doublets` | `scripts/run_scdblfinder_doublets.R` | R |
| Estimate per-cell ambient RNA contamination and corrected counts for one droplet library with decontX from raw UMI counts bound by provenance | `decontx-ambient` | `scripts/run_decontx_ambient.R` | R |
| Annotate ChIP-seq or ATAC peaks with the nearest transcript or gene, genomic region and distance to TSS using ChIPseeker and a declared hg38 or mm10 genome | `chipseeker-chromatin` | `scripts/run_chipseeker_chromatin.R` | R |
<!-- registry:end -->
