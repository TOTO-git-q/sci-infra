#!/usr/bin/env python3
"""Build skills/omicstat/pipelines.json from the empirical corpus and the curated stage map.

The corpus (797 papers, 2,459 ordered pipelines; omicstat-corpus/exports/
convergence_analytics.json) supplies paper counts, topologies, statistics and
module-to-module handoff counts.  Its automatic step-to-module mapping is noisy
(e.g. ATAC annotation mapped to scvi-integrate), so the executable chains below
are curated against each module's real contract: one ecosystem per chain,
--from-run handoffs typed by module.json, steps outside omicstat (FASTQ QC,
alignment, peak/variant calling) marked upstream, and missing capabilities
named as planned v2 modules.  A module named in a step that is not yet accepted
(module.json status candidate) is listed under the step's "candidates" and in
candidate_modules: it is built but not routed, and moves to "alternatives" by
re-running this script after acceptance.  Modules the corpus extraction predates
get module_hits and parameter_consensus from the corpus database: the number of
extracted pipelines with a step that uses one of the tools the module implements.
Run tools/check_pipelines.py afterwards.

  python3 tools/build_pipelines.py [--corpus PATH] [--corpus-db PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CORPUS = Path("/home/<user>/omicstat-corpus/exports/convergence_analytics.json")
DEFAULT_CORPUS_DB = Path("/home/<user>/omicstat-corpus/pipeline_corpus.sqlite")
OUT = ROOT / "skills/omicstat/pipelines.json"


def step(stage, module=None, alternatives=(), planned=(), upstream=None, optional=False, note=None):
    out = {"stage": stage}
    if module:
        out["module"] = module
    if alternatives:
        out["alternatives"] = list(alternatives)
    if planned:
        out["planned"] = list(planned)
    if upstream:
        out["upstream"] = upstream
    if optional:
        out["optional"] = True
    if note:
        out["note"] = note
    return out


def run(src, dst, via):
    return {"from": src, "to": dst, "mode": "from_run", "via": via}


def file(src, dst, artifact):
    return {"from": src, "to": dst, "mode": "file", "artifact": artifact}


def seen(src, dst, note):
    """Both modules appear in the same papers; no data handoff between them."""
    return {"from": src, "to": dst, "mode": "co_occurrence", "note": note}


PLANNED = {
    "diffbind-peaks": {"stage": "peak_motif_chromatin", "tools": ["diffbind", "deseq2", "edger"],
                       "note": "differential binding/accessibility from consensus peaks plus read counts"},
    "signac-chromatin": {"stage": "peak_motif_chromatin", "tools": ["signac", "archr"],
                         "note": "single-cell ATAC / multiome chromatin assay"},
    "seurat-spatial": {"stage": "qc", "tools": ["seurat", "scanpy", "squidpy"],
                       "note": "spot/cell QC, normalization and spatial domains"},
    "dep-normalize": {"stage": "normalization", "tools": ["dep", "perseus", "vsn"],
                      "note": "proteomics filtering, normalization and declared imputation"},
    "minfi-methylation": {"stage": "normalization", "tools": ["minfi", "champ", "sesame"],
                          "note": "methylation array QC, normalization and M/beta values"},
    "dss-dmr": {"stage": "differential_expr", "tools": ["dss", "methylkit", "dmrcate"],
                "note": "differentially methylated loci/regions"},
    "velocity-fate": {"stage": "trajectory_velocity", "tools": ["scvelo", "cellrank"],
                      "note": "RNA velocity and fate probabilities"},
    "scenic-grn": {"stage": "network_coexpr", "tools": ["scenic", "scenic+", "pyscenic"],
                   "note": "regulon inference and activity"},
    "metabo-normalize": {"stage": "normalization", "tools": ["metaboanalyst"],
                         "note": "metabolite/lipid normalization, transformation, scaling and imputation"},
    "phyloseq-diversity": {"stage": "statistical_modeling", "tools": ["vegan", "phyloseq"],
                           "note": "alpha/beta diversity and PERMANOVA"},
    "ancombc-diff": {"stage": "differential_expr", "tools": ["ancombc", "lefse", "maaslin2", "aldex2"],
                     "note": "compositional differential abundance"}}

# Modules the corpus extraction predates: the corpus tools each one implements
# (tool_canonical of a step), optionally restricted to modalities and stages.
MODULE_TOOLS = {
    "scdblfinder-doublets": {"tools": ["scdblfinder"], "note": "doublet scores and calls before clustering"},
    "decontx-ambient": {"tools": ["decontx"], "note": "ambient RNA contamination and corrected counts"},
    "chipseeker-chromatin": {"tools": ["chipseeker"], "note": "peak-to-gene annotation and genomic feature distribution"},
    "spatial-deconv": {"tools": ["spacexr", "rctd"], "note": "cell-type composition of spatial spots (RCTD)"},
    "omicstat-intensity-diff": {"tools": ["limma", "moderated-t-test", "welch-t-test", "unpaired-heteroscedastic-t-test"],
                                "modalities": ["proteomics", "lipidomics_metabolomics"], "stages": ["differential_expr"],
                                "note": "two-group limma-trend or Welch test on an intensity matrix"}}

# id, modality, title, steps, edges
PIPELINES = [
    ("CP-001-scrnaseq-core/seurat", "scrnaseq", "scRNA-seq, Seurat lane (Seurat objects or a stated Seurat preference)", [
        step("empty_droplets", "dropletutils-emptydrops", optional=True, note="only for unfiltered (raw) droplet matrices"),
        step("doublet_ambient", alternatives=["scdblfinder-doublets", "decontx-ambient"], optional=True,
             note="doublet calls and ambient-RNA correction read the raw counts of one library"),
        step("qc", "seurat-qc"),
        step("normalization_cluster", "seurat-cluster", note="--normalization LogNormalize or SCTransform"),
        step("batch_integration", "seurat-integrate", optional=True, note="multiple batches; Harmony"),
        step("annotation", "singler-annotate", alternatives=["seurat-modulescore"]),
        step("markers", "seurat-markers", note="descriptive cluster markers, not condition inference"),
        step("enrichment", "clusterprofiler-ora", alternatives=["fgsea-prerank"], optional=True),
        step("condition_de", "muscat-pseudobulk", optional=True, note="samples are the replicates"),
        step("proportions", "speckle-propeller", optional=True),
        step("trajectory", "monocle3-trajectory", optional=True),
        step("communication", "cellchat-communication", optional=True)], [
        run("seurat-qc", "seurat-cluster", "Seurat"),
        run("seurat-cluster", "seurat-integrate", "Seurat"),
        run("seurat-cluster", "singler-annotate", "Seurat"),
        run("seurat-integrate", "singler-annotate", "Seurat"),
        run("seurat-cluster", "seurat-modulescore", "Seurat"),
        run("seurat-cluster", "seurat-markers", "Seurat"),
        run("singler-annotate", "seurat-markers", "SingleCellExperiment"),
        file("seurat-markers", "clusterprofiler-ora", "marker table filtered to one cluster's gene list"),
        file("seurat-markers", "fgsea-prerank", "one cluster's full ranked marker statistic"),
        run("singler-annotate", "muscat-pseudobulk", "SingleCellExperiment"),
        run("singler-annotate", "speckle-propeller", "SingleCellExperiment"),
        run("seurat-cluster", "monocle3-trajectory", "Seurat"),
        run("singler-annotate", "cellchat-communication", "SingleCellExperiment")]),
    ("CP-001-scrnaseq-core/bioconductor", "scrnaseq", "scRNA-seq, Bioconductor lane (SingleCellExperiment)", [
        step("empty_droplets", "dropletutils-emptydrops", optional=True, note="only for unfiltered droplet matrices"),
        step("doublet_ambient", alternatives=["scdblfinder-doublets", "decontx-ambient"], optional=True,
             note="doublet calls and ambient-RNA correction read the raw counts of one library"),
        step("qc", "scater-qc"),
        step("normalization_cluster", "scran-cluster"),
        step("batch_integration", "batchelor-integrate", optional=True),
        step("annotation", "singler-annotate"),
        step("markers", "scran-markers"),
        step("scores", "aucell-score", optional=True),
        step("condition_de", "muscat-pseudobulk", optional=True),
        step("proportions", "speckle-propeller", optional=True),
        step("trajectory", "slingshot-trajectory", optional=True),
        step("communication", "cellchat-communication", optional=True)], [
        run("dropletutils-emptydrops", "scater-qc", "SingleCellExperiment"),
        run("scater-qc", "scran-cluster", "SingleCellExperiment"),
        run("scran-cluster", "batchelor-integrate", "SingleCellExperiment"),
        run("scran-cluster", "singler-annotate", "SingleCellExperiment"),
        run("batchelor-integrate", "singler-annotate", "SingleCellExperiment"),
        run("singler-annotate", "scran-markers", "SingleCellExperiment"),
        run("singler-annotate", "muscat-pseudobulk", "SingleCellExperiment"),
        run("singler-annotate", "speckle-propeller", "SingleCellExperiment"),
        run("scran-cluster", "slingshot-trajectory", "SingleCellExperiment")]),
    ("CP-001-scrnaseq-core/scverse", "scrnaseq", "scRNA-seq, scverse lane (AnnData / .h5ad)", [
        step("doublet_ambient", alternatives=["scdblfinder-doublets", "decontx-ambient"], optional=True,
             note="doublet calls and ambient-RNA correction read the raw counts of one library"),
        step("qc", "scanpy-qc"),
        step("normalization_cluster", "scanpy-cluster"),
        step("batch_integration", "scvi-integrate", optional=True),
        step("annotation", "scanpy-annotate", alternatives=["scanvi-annotate", "singler-annotate"]),
        step("markers", "scanpy-markers"),
        step("condition_de", "muscat-pseudobulk", optional=True, note="through singler-annotate (neutral back end)"),
        step("trajectory", planned=["velocity-fate"], optional=True)], [
        run("scanpy-qc", "scanpy-cluster", "AnnData"),
        run("scanpy-cluster", "scvi-integrate", "AnnData"),
        run("scanpy-cluster", "scanpy-annotate", "AnnData"),
        run("scvi-integrate", "scanvi-annotate", "AnnData"),
        run("scvi-integrate", "singler-annotate", "AnnData"),
        run("scanpy-cluster", "scanpy-markers", "AnnData"),
        run("singler-annotate", "muscat-pseudobulk", "SingleCellExperiment")]),
    ("CP-006-bulk_rnaseq-core", "bulk_rnaseq", "Bulk RNA-seq from a gene x sample count matrix", [
        step("read_qc_quantification", upstream="FASTQ QC, trimming, alignment/quantification (fastqc, trimmomatic, STAR, salmon)"),
        step("qc", "deseq2-qc"),
        step("batch", "sva-batch", optional=True, note="surrogate variables or batch as a design covariate"),
        step("differential_expr", "deseq2-wald", alternatives=["edger-qlf", "limma-voom", "deseq2-lrt"]),
        step("enrichment", "clusterprofiler-ora", alternatives=["clusterprofiler-gsea", "fgsea-prerank"]),
        step("pathway_scores", "gsva-score", optional=True),
        step("deconvolution", "immunedeconv-infiltration", optional=True, note="human TPM supplied separately"),
        step("network", "wgcna-network", optional=True)], [
        run("deseq2-qc", "deseq2-wald", "count_matrix"),
        run("deseq2-qc", "edger-qlf", "count_matrix"),
        run("deseq2-qc", "limma-voom", "count_matrix"),
        run("deseq2-qc", "deseq2-lrt", "count_matrix"),
        run("sva-batch", "deseq2-wald", "sample_table"),
        run("deseq2-wald", "clusterprofiler-ora", "feature_table"),
        run("edger-qlf", "clusterprofiler-ora", "feature_table"),
        run("deseq2-wald", "clusterprofiler-gsea", "ranked_list"),
        run("deseq2-wald", "fgsea-prerank", "ranked_list"),
        run("deseq2-wald", "gsva-score", "expression_matrix"),
        run("deseq2-qc", "wgcna-network", "expression_matrix")]),
    ("CP-011-bench_stats-core", "bench_stats", "Laboratory statistics (qPCR, assays, dose-response)", [
        step("design", "omicstat-samplesize", optional=True, note="a priori, before data collection"),
        step("normalization", "omicstat-ddct", optional=True, note="qPCR Ct only"),
        step("statistical_modeling", "omicstat-groupcompare",
             alternatives=["lme4-lmm", "drc-dose", "drc-calibrate", "nlme-dose", "omicstat-agreement", "proc-roc"]),
        step("contrasts", "emmeans-contrast", optional=True, note="after lme4-lmm")], [
        file("omicstat-ddct", "omicstat-groupcompare", "per-biological-unit relative expression table"),
        run("lme4-lmm", "emmeans-contrast", "development_lmerMod")]),
    ("CP-016-atac_chip-core", "atac_chip", "ATAC-seq / ChIP-seq from called peaks", [
        step("read_qc_alignment", upstream="read QC, alignment, duplicate removal (picard, samtools)"),
        step("peak_calling", upstream="peak calling and motifs (macs2/3, homer)"),
        step("differential_binding", "edger-qlf", alternatives=["deseq2-wald"], planned=["diffbind-peaks"],
             note="a user-supplied peak x sample count matrix is an ordinary count matrix"),
        step("annotation", alternatives=["chipseeker-chromatin"], note="peaks annotated against a declared hg38 or mm10 genome"),
        step("enrichment", "clusterprofiler-ora", optional=True, note="genes assigned to differential peaks"),
        step("single_cell_chromatin", planned=["signac-chromatin"], optional=True)], [
        file("edger-qlf", "clusterprofiler-ora", "genes nearest to differential peaks (user annotation)")]),
    ("CP-021-spatial-core", "spatial", "Spatial transcriptomics (spots / cells with coordinates)", [
        step("qc_cluster", planned=["seurat-spatial"]),
        step("deconvolution", alternatives=["spatial-deconv"], note="RCTD against a labelled single-cell reference"),
        step("region_scores", "seurat-modulescore", optional=True, note="non-spatial Seurat object only"),
        step("enrichment", "fgsea-prerank", alternatives=["clusterprofiler-ora"], optional=True)], []),
    ("CP-026-proteomics-core", "proteomics", "Proteomics (feature-level or protein-level intensities)", [
        step("qc_normalization", planned=["dep-normalize"]),
        step("differential_expr", "msstats-diff", alternatives=["proda-diff", "limma-array", "omicstat-intensity-diff"],
             note="omicstat-intensity-diff for a protein-level intensity matrix with one two-group contrast"),
        step("targeted_tests", "omicstat-groupcompare", optional=True, note="a few prespecified proteins"),
        step("enrichment", "clusterprofiler-ora", alternatives=["fgsea-prerank"])], [
        run("msstats-diff", "clusterprofiler-ora", "feature_table"),
        run("proda-diff", "clusterprofiler-ora", "feature_table")]),
    ("CP-031-clinical_survival-core", "clinical_survival", "Expression-linked survival and prognostic signatures", [
        step("expression", "deseq2-qc", optional=True, note="or any verified expression_matrix handoff"),
        step("signature_scores", "gsva-score", optional=True),
        step("survival_prognostic", "survival-expr", alternatives=["glmnet-coxsig"]),
        step("discrimination", "proc-roc", optional=True),
        step("group_tests", "omicstat-groupcompare", optional=True)], [
        run("deseq2-qc", "survival-expr", "expression_matrix"),
        run("deseq2-qc", "glmnet-coxsig", "expression_matrix"),
        file("gsva-score", "survival-expr", "per-sample pathway score table")]),
    ("CP-036-genomics_wes_wgs-core", "genomics_wes_wgs", "Somatic mutations from WES/WGS", [
        step("read_qc_alignment", upstream="read QC and alignment (picard, samtools, BWA)"),
        step("variant_calling_annotation", upstream="variant calling and annotation (Mutect2, GATK, VEP, ANNOVAR)"),
        step("mutation_landscape", "maftools-landscape", note="annotated MAF with declared caller/build/filters")], []),
    ("CP-041-other-core", "other", "Other count-based or assay-level designs (CRISPR screens, Hi-C, MPRA, flow)", [
        step("preprocessing", upstream="assay-specific preprocessing (umi-tools, cutadapt, juicer, flowjo)"),
        step("differential", "deseq2-wald", alternatives=["edger-qlf"], optional=True, note="count matrices only"),
        step("statistical_modeling", "omicstat-groupcompare", optional=True),
        step("pathway_scores", "gsva-score", optional=True)], []),
    ("CP-046-lipidomics_metabolomics-core", "lipidomics_metabolomics", "Lipidomics / metabolomics intensity tables", [
        step("identification", upstream="peak picking and identification (LipidSearch, Progenesis QI, MS-DIAL)"),
        step("normalization", planned=["metabo-normalize"]),
        step("differential", "limma-array", alternatives=["omicstat-intensity-diff", "omicstat-groupcompare"],
             note="log-transformed normalized intensity matrix; omicstat-intensity-diff for a two-group intensity "
                  "table with missing values; groupcompare for a few prespecified analytes"),
        step("enrichment", "fgsea-prerank", optional=True, note="--collection user with declared metabolite sets")], [
        file("limma-array", "fgsea-prerank", "ranked moderated statistics with metabolite identifiers")]),
    ("CP-051-multiomics-core", "multiomics", "Single-cell multiome (RNA + chromatin) and paired assays", [
        step("rna_qc", "seurat-qc"),
        step("chromatin", planned=["signac-chromatin"]),
        step("normalization_cluster", "seurat-cluster"),
        step("batch_integration", "seurat-integrate", optional=True),
        step("annotation", "singler-annotate"),
        step("markers", "seurat-markers"),
        step("regulons", "aucell-score", planned=["scenic-grn"], optional=True),
        step("trajectory", "monocle3-trajectory", planned=["velocity-fate"], optional=True)], [
        run("seurat-qc", "seurat-cluster", "Seurat"),
        run("seurat-cluster", "seurat-integrate", "Seurat"),
        run("seurat-cluster", "singler-annotate", "Seurat"),
        run("seurat-cluster", "seurat-markers", "Seurat"),
        run("seurat-cluster", "monocle3-trajectory", "Seurat")]),
    ("CP-055-methylation-core", "methylation", "DNA methylation (arrays or bisulfite sequencing)", [
        step("qc_normalization", planned=["minfi-methylation"]),
        step("batch", "sva-batch", optional=True),
        step("differential", "limma-array", alternatives=["limma-dupcor"], planned=["dss-dmr"],
             note="limma on M-values from a normalized array matrix"),
        step("enrichment", "fgsea-prerank", alternatives=["clusterprofiler-ora"], optional=True)], [
        file("limma-array", "clusterprofiler-ora", "genes annotated to differentially methylated probes")]),
    ("CP-060-microbiome-core", "microbiome", "Microbiome amplicon / shotgun abundance tables", [
        step("asv_taxonomy", upstream="denoising and taxonomy (DADA2, QIIME 2)"),
        step("diversity", planned=["phyloseq-diversity"]),
        step("alpha_diversity_tests", "omicstat-groupcompare", optional=True, note="per-sample diversity index by group"),
        step("differential_abundance", "deseq2-wald", planned=["ancombc-diff"],
             note="count model only; compositional methods are planned")], []),
]

# The 30 most frequent module-to-module handoffs in the corpus, typed.
EMPIRICAL = [
    ("seurat-cluster", "seurat-markers", run, "Seurat"),
    ("seurat-qc", "seurat-cluster", run, "Seurat"),
    ("seurat-integrate", "seurat-cluster", run, "Seurat"),
    ("seurat-qc", "seurat-integrate", run, "Seurat"),
    ("scanpy-qc", "scanpy-cluster", run, "AnnData"),
    ("deseq2-wald", "clusterprofiler-ora", run, "feature_table"),
    ("seurat-markers", "clusterprofiler-ora", file, "marker table filtered to one cluster's gene list"),
    ("seurat-cluster", "singler-annotate", run, "Seurat"),
    ("scanpy-cluster", "scanpy-markers", run, "AnnData"),
    ("deseq2-wald", "fgsea-prerank", run, "ranked_list"),
    ("seurat-markers", "seurat-modulescore", file, "marker gene sets"),
    ("seurat-cluster", "seurat-modulescore", run, "Seurat"),
    ("scanpy-qc", "scvi-integrate", run, "AnnData"),
    ("scvi-integrate", "scanpy-cluster", run, "AnnData"),
    ("seurat-markers", "cellchat-communication", seen, "same object family; CellChat reads the annotated object, not markers"),
    ("deseq2-wald", "clusterprofiler-gsea", run, "ranked_list"),
    ("omicstat-ddct", "omicstat-groupcompare", file, "per-biological-unit relative expression table"),
    ("sva-batch", "deseq2-wald", run, "sample_table"),
    ("scanpy-cluster", "scanpy-annotate", run, "AnnData"),
    ("singler-annotate", "seurat-markers", run, "SingleCellExperiment"),
    ("clusterprofiler-ora", "clusterprofiler-gsea", seen, "two enrichment views of one DE result"),
    ("gsva-score", "survival-expr", file, "per-sample pathway score table"),
    ("scater-qc", "seurat-cluster", seen, "papers mixing ecosystems; omicstat refuses this (OS_ECOSYSTEM_MIXED)"),
    ("seurat-cluster", "monocle3-trajectory", run, "Seurat"),
    ("deseq2-qc", "deseq2-wald", run, "count_matrix"),
    ("seurat-markers", "fgsea-prerank", file, "one cluster's full ranked marker statistic"),
    ("seurat-cluster", "cellchat-communication", run, "Seurat"),
    ("clusterprofiler-ora", "cellchat-communication", seen, "parallel downstream analyses"),
    ("seurat-modulescore", "seurat-markers", run, "Seurat"),
    ("seurat-qc", "seurat-markers", run, "Seurat"),
]


def _top(counts, n):
    """The n most frequent values of a {value: count} map, as [value, count] pairs."""
    items = sorted(((str(k), int(v)) for k, v in (counts or {}).items()), key=lambda kv: (-kv[1], kv[0]))
    return [list(kv) for kv in items[:n]]


def module_status(root: Path = ROOT) -> dict:
    return {json.loads(p.read_text())["name"]: json.loads(p.read_text()).get("status")
            for p in (root / "skills").glob("*/module.json")}


def partition(steps, status):
    """Move named modules that are not accepted from alternatives to candidates."""
    for s in steps:
        names = ([s["module"]] if s.get("module") else []) + s.get("alternatives", [])
        unknown = [n for n in names if n not in status]
        if unknown:
            raise SystemExit("step %s names unknown module(s) %s" % (s["stage"], unknown))
        if s.get("module") and status[s["module"]] != "accepted":
            raise SystemExit("step %s: default module %s is not accepted" % (s["stage"], s["module"]))
        built = [n for n in s.get("alternatives", []) if status[n] != "accepted"]
        if built:
            rest = [n for n in s["alternatives"] if status[n] == "accepted"]
            s.pop("alternatives")
            out = {k: v for k, v in s.items() if k not in ("planned", "upstream", "optional", "note")}
            if rest:
                out["alternatives"] = rest
            out["candidates"] = built
            out.update({k: s[k] for k in ("planned", "upstream", "optional", "note") if k in s})
            s.clear()
            s.update(out)
    return steps


def tool_evidence(db_path: Path) -> dict:
    """Per MODULE_TOOLS module: pipelines using its tools, and the parameter values recorded there."""
    con = sqlite3.connect("file:%s?mode=ro" % db_path, uri=True)
    out = {m: {"pipelines": 0, "params": {}} for m in MODULE_TOOLS}
    for modality, steps_json in con.execute("SELECT modality, steps_json FROM extracted_pipelines"):
        steps = json.loads(steps_json)
        for module, spec in MODULE_TOOLS.items():
            if spec.get("modalities") and modality not in spec["modalities"]:
                continue
            hits = [s for s in steps if (s.get("tool_canonical") or "").lower() in spec["tools"]
                    and (not spec.get("stages") or s.get("stage") in spec["stages"])]
            if hits:
                out[module]["pipelines"] += 1
                for s in hits:
                    for name, value in (s.get("params") or {}).items():
                        key = value if isinstance(value, str) else json.dumps(value, sort_keys=True)
                        out[module]["params"].setdefault(name, Counter())[key] += 1
    con.close()
    return out


def build(corpus_path: Path, db_path: Path = DEFAULT_CORPUS_DB) -> dict:
    raw = corpus_path.read_bytes()
    corpus = json.loads(raw)
    status = module_status()
    tools = tool_evidence(db_path)
    cores = {p["canon_id"]: p for p in corpus["core_modality_pipelines"]}
    edge_counts = {(e["from"], e["to"]): e["count"] for e in corpus["top_empirical_module_edges"]}
    hits = dict(corpus["covered_omicstat_modules"])
    for module in corpus.get("unused_omicstat_modules_in_300", []):
        hits.setdefault(module, 0)
    for module, found in tools.items():
        if module in hits:
            raise SystemExit("%s is mapped by the corpus export; drop it from MODULE_TOOLS" % module)
        hits[module] = found["pipelines"]
    pipelines = []
    for pid, modality, title, steps, edges in PIPELINES:
        core = cores[pid.split("/")[0]]
        stats = core.get("statistics_consensus") or {}
        for edge in edges:
            count = edge_counts.get((edge["from"], edge["to"]))
            if count:
                edge["empirical_count"] = count
        pipelines.append({
            "id": pid, "modality": modality, "title": title,
            "paper_count": core["paper_count"],
            "corpus_topology": core["topology_signature"],
            "top_tests": _top(stats.get("top_tests"), 5),
            "top_multiple_testing": _top(stats.get("top_multiple_testing"), 3),
            "steps": partition(steps, status), "edges": edges})
    empirical = []
    for src, dst, kind, detail in EMPIRICAL:
        edge = kind(src, dst, detail)
        edge["empirical_count"] = edge_counts[(src, dst)]
        empirical.append(edge)
    consensus = {}
    for module, params in sorted(corpus["module_parameter_consensus"].items()):
        ranked = sorted(params.items(), key=lambda kv: -sum(int(v) for v in kv[1].values()))
        consensus[module] = {name: _top(values, 3) for name, values in ranked[:10]}
    for module, found in sorted(tools.items()):
        ranked = sorted(found["params"].items(), key=lambda kv: (-sum(kv[1].values()), kv[0]))
        if ranked:
            consensus[module] = {name: _top(values, 3) for name, values in ranked[:10]}
    candidates = sorted({n for p in pipelines for s in p["steps"] for n in s.get("candidates", [])})
    candidate_modules = {n: {"status": "candidate", "routed": False,
                             "tools": MODULE_TOOLS.get(n, {}).get("tools", []),
                             "note": MODULE_TOOLS.get(n, {}).get("note", ""),
                             "corpus_pipelines": hits.get(n, 0)} for n in candidates}
    uncovered = {}
    for row in corpus["top_uncovered_stage_tools"]:
        uncovered.setdefault(row["tool"], 0)
        uncovered[row["tool"]] += int(row["count"])
    planned = {}
    for gap, info in PLANNED.items():
        planned[gap] = dict(info, status="planned_v2",
                            uncovered_tool_count=sum(uncovered.get(t, 0) for t in info["tools"]))
    return {
        "schema": "omicstat.pipelines.v1",
        "generated_by": "tools/build_pipelines.py",
        "evidence": {
            "source": "omicstat-corpus/exports/convergence_analytics.json",
            "sha256": hashlib.sha256(raw).hexdigest(),
            "papers": corpus["distinct_papers"],
            "extracted_pipelines": corpus["total_extracted_pipelines"],
            "canonical_pipelines": corpus["canonical_count"],
            "by_modality": corpus["by_modality"],
            "tool_counts": {"source": "omicstat-corpus/pipeline_corpus.sqlite",
                            "sha256": hashlib.sha256(db_path.read_bytes()).hexdigest(),
                            "modules": sorted(MODULE_TOOLS)}},
        "conventions": {
            "step": "module = default executable choice; alternatives = installed peers; planned = v2 gap modules; "
                    "candidates = built modules not yet accepted (not routed; development mode only); "
                    "upstream = work done before omicstat (FASTQ, alignment, calling); optional = context-dependent",
            "edge.mode": "from_run = typed --from-run handoff (via = handoff object); file = a table passed as an "
                         "ordinary input flag; co_occurrence = used in the same papers, no data handoff",
            "empirical_count": "number of corpus pipelines containing that ordered module pair"},
        "planned_modules": planned,
        "candidate_modules": candidate_modules,
        "pipelines": pipelines,
        "empirical_edges": empirical,
        "module_hits": dict(sorted(hits.items(), key=lambda kv: (-kv[1], kv[0]))),
        "parameter_consensus": consensus}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", type=Path, default=DEFAULT_CORPUS)
    parser.add_argument("--corpus-db", type=Path, default=DEFAULT_CORPUS_DB)
    args = parser.parse_args()
    doc = build(args.corpus, args.corpus_db)
    OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + chr(10), encoding="utf-8")
    print("wrote %s: %d pipelines, %d empirical edges, %d planned modules"
          % (OUT.relative_to(ROOT), len(doc["pipelines"]), len(doc["empirical_edges"]), len(doc["planned_modules"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
