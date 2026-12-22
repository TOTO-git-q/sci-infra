# 2026.12-gaps: gap-module environment layer

Two additive images next to the sealed ones. Nothing in `env/*.json`, `env/pkg_lock.csv`, `env/py_lock.txt` or the
sealed tags changes; there is deliberately no `manifest.json` in this folder, so the candidate/promotion tooling does
not pick it up.

| Lane | Base (sealed) | New tag | Adds |
|---|---|---|---|
| R | `omicstat-r:2026.10.4` | `omicstat-r:2026.12-gaps` | 38 packages (`r_addons_lock.csv`) |
| py | `omicstat-py:2026.09.1` | `omicstat-py:2026.12-gaps` | 84 distributions (`py_addons_lock.txt`) |

## R layer

Roots: scDblFinder 1.26.9, celda 1.28.0, SoupX 1.6.2, ChIPseeker 1.48.1, DiffBind 3.22.2, Signac 1.17.1,
TxDb.Hsapiens.UCSC.hg38.knownGene 3.22.0, TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0, spacexr 1.4.0, xgboost 3.2.1.1,
GenomeInfoDb 1.48.0. Their closure over the 2026.10.4 image is 38 packages (resolved 2026-12-07, listed with versions,
origin, compilation flag and in-set dependencies in `r_addons_lock.csv`).

- Resolution used the repositories the base image already configures: Bioconductor 3.23 including the
  `container-binaries/bioconductor_docker` repository, and the CRAN snapshot 2026-09-15 for source fallbacks. The
  `source` column records where each package originates (CRAN or Bioconductor); every row was served from the
  container-binaries repository at resolution time.
- Consequence: with that repository disabled (`BIOCONDUCTOR_USE_CONTAINER_REPOSITORY=FALSE`) the closure is 37
  packages and `dbscan` resolves to 1.2.6 from the snapshot instead of 1.2.7, with no `RcppThread`. The lock follows
  the default behaviour, which is how every earlier layer was built. `install_r_gaps.R` fails the build when the
  installed closure differs from the lock in any package or version, or when any earlier package changes.
- `ChIPseeker` imports `TxDb.Hsapiens.UCSC.hg19.knownGene`, so the hg19 TxDb is part of the 38.

## Python layer

`py_addons_lock.txt` is the hash-locked resolve of `scrublet`, `macs3`, `deeptools`, `squidpy`, `celltypist`,
`decoupler`, `liana` against the 2026.09.1 constraints (no torch). Compared with `env/py_lock.txt`: 84 new
distributions, 0 version changes, 22 sealed distributions not re-listed (torch stack, scvi-tools, ...); they stay
installed because the layer only adds. `py_split_new.py` refuses the build if any shared package changes version.

Five new distributions have no wheel and are built from hash-checked sources in the first Docker stage, which holds
the compiler: `annoy`, `cykhash`, `deeptoolsintervals`, `macs3`, `pims`. The final stage installs the other 79 wheels
with `--require-hashes` and the five built wheels from the stage-1 wheelhouse; it contains no compiler.

## Build and verify

```
bash env/candidates/2026.12-gaps/build_2026_12.sh all        # or: r | py
bash env/candidates/2026.12-gaps/verify_2026_12.sh all --smoke
```

`build_2026_12.sh` checks the base image ids against `env/image_id.txt` and `env/py/image_id.txt`, refuses an existing
target tag and passes the base by id. `verify_2026_12.sh` compares the image package lists with the sealed lists plus
the declared additions, runs `pip check`, loads the eleven R roots, checks that the py image has no compiler and, with
`--smoke`, runs the four module smoke tests inside the R image.

## Modules waiting for this layer

| Module | Order | QC prefix | Engine call |
|---|---|---|---|
| `scdblfinder-doublets` | 90 | SDF | `scDblFinder::scDblFinder` |
| `decontx-ambient` | 91 | DCX | `celda::decontX` |
| `chipseeker-chromatin` | 92 | CSC | `ChIPseeker::annotatePeak` |
| `spatial-deconv` | 93 | SPD | `spacexr::createRctd` + `runRctd` |

All four have `status: candidate`, `status_notes: ["awaiting_env_2026_12"]` and `lane_image: "omicstat-r:2026.12-gaps"`.
Their smoke tests print `SKIP` when the engine package is absent, so they only mean something inside the new image.

## On merge

1. `skills/omicstat/pipelines.json`: the planned entries map to the new modules. `scdblfinder-doublets` keeps its name;
   `ambient-correction` -> `decontx-ambient`; `chipseeker-annotate` -> `chipseeker-chromatin`; `spatial-deconvolution`
   -> `spatial-deconv`. After the steps name the modules, set `module_hits`, `parameter_consensus` and the real
   `modality`, then update `modality` and `empirical_hits` in each `SKILL.md` (they are `[utility]` and `0` today).
2. `skills/omicstat/registry.json`: regenerate with `tools/sync_registry.py` only after a module is accepted; candidates
   are not routed.
3. `env/refdata_registry.json`: `decontx-ambient` calls `os_user_refdata` for the count payload, but its `module.json`
   lists no `refdata` id because the registry has no entry for it. If the registry should know it, add an entry like
   `emptydrops_unfiltered_input` (kind `annotation`, `redistribution: user_supplied`, consumer `decontx-ambient`) and
   set `refdata` plus `refdata_contracts` (`--input` / `--input-provenance`) in `module.json`.
4. `tools/lint_contracts.py` requires a module-name prefix that is an installed package. `scdblfinder` and `chipseeker`
   become valid once the packages are in a promoted `env/pkg_lock.csv`; `decontx` (a function inside celda) and `spatial`
   never match a package name, so those two names need an `omicstat-` prefix, a rename, or a lint exemption.
5. Promotion of either image to the lane default is an owner decision; until then `lane_image` pins the four modules.

## Promotion (2026-12-20)

The R image is the lane default as `omicstat-r:2026.12.1` (same image id). `scdblfinder-doublets`, `decontx-ambient` and `chipseeker-chromatin` are accepted and routed. `spatial-deconv` stays a candidate: spacexr 1.4.0 fetches five Q-matrix files (Q_mat_1..5.rds, about 80 MB each) from mghp.osn.xsede.org through BiocFileCache on every RCTD fit, and module containers run with `--network none`, so every run stops at the download. It needs those files as offline reference data before it can be accepted. The Python image is not promoted.
