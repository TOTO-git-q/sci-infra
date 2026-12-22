# QC guardrail reference: NM-01..NM-22

Source: `research/phase2/P2-network-meta.md` sec 12.5, cross-referenced against this module's own
implementation (`scripts/nma_core.R`'s `fit_network()`/`compute_ranking()`/`run_funnel_analysis()`
for the upfront hard stops; `scripts/nma_report.R`'s `build_qc()` for everything checked after a
successful fit). Severity: **H** = high (blocks `draft/*.md` unless `--force`, recorded in
`provenance/`, and *only* for the five self-consistency checks NM-09/16/19/20/21 - the rest of the
H-severity rows are either upfront structural refusals that stop the whole run before any output
exists, or mandatory-content rules this module's own drafting code satisfies by construction).
**M** = medium (forces a specific sentence into the draft, never blocks). **I** = info only.

| Code | Sev | What it catches | Where it is enforced | Can it actually block a draft? |
|---|---|---|---|---|
| NM-01 | H | Disconnected evidence network (`netconnection()$n.subnets > 1`) | `fit_network()`, before `netmeta()` is ever called | Stops the whole run (`MS_INVALID_NETWORK`, lists every sub-network's treatments) |
| NM-02 | H | Ratio-measure TE column looks like it is on the original (not log) scale | `check_te_scale()` in `run_nma.R`, before fitting | Stops the run (`MS_INVALID_TE_SCALE`) unless `--force` |
| NM-03 | H | Multi-arm study internally inconsistent across its own arms | `fit_network()`'s error translation on `netmeta()`'s own error | Stops the run (`MS_INVALID_MULTIARM`); `tol.multiarm` is never relaxed to hide it |
| NM-04 | H | Multi-arm study supplies the wrong number of within-study comparisons | Same as NM-03 | Stops the run (`MS_INVALID_MULTIARM`); arm-level input (`--format arm`) is immune by construction |
| NM-05 | I | Prediction intervals requested for the forest figure | `fig_forest_vs_reference()` never passes `prediction=` at all | N/A - always reported in tables/text instead |
| NM-06 | H | Any node-split comparison disagrees at P<0.05 | `build_qc()`, from the node-split table | Never blocks - the direct/indirect/network triple is already in the draft by construction |
| NM-07 | H | Global Q significant while every local node-split is not (or the reverse) | `detect_consistency_conflict()` | Never blocks - `nma.results.consistency_conflict` template is used automatically |
| NM-08 | M | I-squared >= 75% | `build_qc()` | Forces a sentence, never blocks |
| NM-09 | H | Draft text turns a ranking into a superiority claim (regex scan, negation-aware) | `ranking_language_scan()` on `draft/*.md` + `tables/*.md` after they are written | **Blocks** unless `--force` |
| NM-10 | M | `df.Q.inconsistency == 0` (star network, no closed loop) | `decompose_consistency()` | Forces the star-network sentence, never "consistent"; suppresses net-heat figure and node-split table |
| NM-11 | M | `--model both` and the common/random P-score orderings differ | `run_nma.R`, comparing `netrank()$ranking.common`/`ranking.random` | Forces a sentence; only the random-effects ranking is used in the draft |
| NM-12 | M | Fewer than 10 study-comparisons for the funnel plot | `run_funnel_analysis()` | Skips the funnel figure/table, forces the fixed skip sentence |
| NM-13 | H | Ranking requested without a `--seed` | `compute_ranking()`, before `rankogram()` runs | Stops the run (`MS_MISSING_PARAMETER`) - stricter than the spec's literal "nsim given but seed not" trigger, since `nsim` always has an effective value and ranking always runs |
| NM-14 | H | `--modifiers` empty | `build_transitivity_table()` produces a skeleton; `build_qc()` flags it | Never blocks - `[TRANSITIVITY NOT ASSESSED]` placeholder inserted automatically |
| NM-15 | H | `--order` missing (funnel plot always attempted by design) | `run_funnel_analysis()`, before `funnel.netmeta()` runs | Stops the run (`MS_MISSING_FUNNEL_ORDER`) |
| NM-16 | H | A raw treatment code (with a distinct display label) appears in reader-facing text (`draft/*.md`, `tables/*.md`) | `raw_code_scan()` (`nma_core.R`), a real line-by-line regex scan of the files this run actually wrote | **Blocks** unless `--force` |
| NM-17 | H | `netmeta()` cannot fit (zero-event/incomplete comparisons) | `fit_network()`'s error translation | Stops the run (`MS_SPARSE_NETWORK`) with two remediation paths (`allstudies=TRUE`, or `--engine netmetabin`); never auto-switches engines |
| NM-18 | M | A reported comparison rests almost entirely on indirect evidence (k<=1 direct trial, or <20% direct information) | `build_qc()`, from the node-split table | Forces a flag in `qc/warnings.md`, never blocks |
| NM-19 | H | League table fails its own reflection symmetry check | `build_league_table()`'s `symmetric_ok` | **Blocks** unless `--force` (should be mathematically unreachable on real data - a real trigger is an engine bug) |
| NM-20 | H | A banned P-value string (`P = 0.000`, `P = <`, `< 0.0001`, `P = 1.000`) reaches an output file | `p_format_scan()` on every produced `.md` | **Blocks** unless `--force` |
| NM-21 | H | A declared figure is missing or below its byte-size floor (5000 B), or a stray `Rplots.pdf` was left | `run_nma.R`'s figure-render checks | **Blocks** unless `--force` |
| NM-22 | I | `--node-split sidde` on a network with n>15 treatments or d>30 designs | `build_qc()` | Info only; SIDDE's own ~1000x slowdown (P2 sec 6.6) is the actual cost |

## Notes on rows that "can never fire" in a successful run

NM-01/03/04/13/15/17 are upfront structural refusals: by the time `build_qc()` runs (after a
successful fit), these conditions are already impossible - the row exists in `qc/*_qc.md` to
document that the guard exists and where, per the pre-mortem checklist's warning about QC rules
that can never fire. `tests/run_smoke_test.R` section 3 exercises every one of them with a
triggering input (a disconnected network, an internally-inconsistent multi-arm study, Dong2013's
real sparse network) and asserts the run actually stops with the matching `MS_` code.

NM-06/07/10/11/12/14/18/22 are findings about the *data*, not about this module's own output -
they are expected to trigger routinely on real, messy evidence networks (Senn2013 itself triggers
NM-07, NM-08, NM-11 under `--model both`, and NM-18) and never block the draft; they only ever
force a specific piece of mandatory content into it.

NM-09/16/19/20/21 are the five self-consistency checks on this module's OWN generated output. A
real trigger on a normal run means something in the module is broken, not that the data said
something inconvenient - `tests/run_smoke_test.R` section 6 exercises NM-09 end to end with a
`--debug-inject-ranking-violation` testing hook (deliberately appends a banned sentence to
`draft/results.md` before the scan step) and confirms both the block and the `--force` release.

On the `--engine netmetabin` path, NM-19 (league table) and NM-21 (figures) render as `[n/a]`
rather than `[ok]` or `[TRIGGERED]`: no league table and no figures are ever produced on that
path (P2 sec 9's own scope cut), so there is nothing there for either check to actually evaluate,
and printing `[ok]` for a check that never ran is the same false-all-clear class of defect NM-16's
correction above addresses. NM-09/16/20 DO run for real on the netmetabin path (see
`run_nma.R`'s netmetabin branch) - it writes its own `draft/results.md` with the mandatory ranking-
caution sentence and scans it, alongside `tables/*_network_estimates.md`, the same way the main
path does.
