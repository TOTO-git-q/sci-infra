---
name: network-meta
description: >
  Run a frequentist network meta-analysis (NMA) across three or more treatments using netmeta's
  graph-theoretical model: one fitted network object driving every table, figure and prose number
  (never two computations of the same quantity for two outputs); a self-built league table (every
  cell a network estimate, direction and precision under this module's own control, because
  netmeta's own netleague() puts direct estimates in one triangle and network estimates in the
  other with the second triangle's direction flipped); P-score as the primary manuscript ranking
  metric with SUCRA available in a supplementary table (never instead of it), plus a mandatory,
  non-removable caution sentence
  every time a ranking is shown, and a machine-checked regex guardrail that blocks any draft
  sentence turning a P-score into a superiority claim ("X was the best treatment"); global
  design-by-treatment consistency AND local node-splitting reported together, with the module's
  own conflict template used when they disagree (this is expected, not a bug, per GRADE-NMA);
  a transitivity table (effect-modifier distribution by design, not by study) that is mandatory
  even when no modifiers are supplied (a documented placeholder, never a silent skip); a
  comparison-adjusted funnel plot with Egger/Begg/Thompson recomputed from netmeta's own internal
  TE.adj path (funnel.netmeta() draws these tests but does not return them); and a NM-01..NM-22 QC
  guardrail report. Use this whenever someone wants to compare three or more treatments/
  interventions at once by combining direct and indirect evidence across a network of trials -
  not a single head-to-head pairwise meta-analysis (two arms only). Trigger words: network
  meta-analysis, NMA, 网状meta分析, 网络meta分析, multiple treatment comparison, mixed treatment
  comparison, MTC, indirect comparison, 间接比较, P-score, SUCRA, surface under the cumulative
  ranking curve, league table, 联赛表, 排序概率, netmeta, node-splitting, node-split, 劈裂分析,
  design-by-treatment interaction, inconsistency network meta-analysis, 网络不一致性, comparison-
  adjusted funnel plot, 比较调整漏斗图, network graph treatments, transitivity assumption NMA,
  可传递性假设, netgraph, net heat plot, netheat, treatment ranking probability. Also reach for
  this before hand-summarising several separate pairwise meta-analyses into an ad hoc treatment
  ranking, and before reporting a P-score/SUCRA number as if it were a test of superiority. NOT for
  a single two-arm pairwise meta-analysis (a plain forest/funnel-plot workflow), NOT for a
  dose-response or component/combination NMA (netcomb/discomb, out of this module's scope), and
  NOT for a Bayesian NMA (gemtc/rjags/BUGSnet/multinma) - this module is frequentist-only, see
  "Known limitations" below.
license: MIT
---

# Network meta-analysis (frequentist, netmeta)

A pile of pairwise meta-analyses is not a network meta-analysis. What a journal expects when three
or more treatments are being compared at once is one coherent model that combines direct
head-to-head evidence with indirect evidence borrowed through a common comparator, reports a
ranking that is honestly hedged rather than oversold, and checks (not assumes) that direct and
indirect evidence agree. Building this from a stack of separate two-arm meta-analyses - or reading
`netmeta`'s own convenience outputs (`netleague()`, the printed node-split table, `< 0.0001`) and
copying them straight into a manuscript - is exactly the set of shortcuts this module exists to
replace; several of them have a specific, machine-verified failure mode (see "Hard rules" below).

Method basis: `research/phase2/P2-network-meta.md` (this module's own spec, built from 19
methodology + 5 applied papers with PMID-verified citations, and 11 R experiments against
`netmeta`'s own bundled real published networks). Engine: `netmeta` 3.6-1 (`meta` 8.5.0 is a hard
dependency - `pairwise()`, `metagen()`/`metabias()` live there, not in `netmeta`; see
`scripts/install_dependencies.R`). Shares the `_shared/` layer's `effect_table.R`/`forest.R`/
`report_engine.R`/`render_md.R`, and follows `dose-response-meta`'s three house patterns: a
module-local `--spec` yaml reader, an explicit `netmeta:::forest.netmeta(...)`/
`netmeta:::funnel.netmeta(...)` call form (never a bare `forest()`/`funnel()`) to sidestep the
cross-package name collision (`forestploter`/`metafor` both export `forest`; `meta` owns the
`funnel` generic that `netmeta`'s `funnel.netmeta` method is registered against), and a hand-built
forest footnote.

## The one thing to internalise

**Exactly one `netmeta()` object is fit per run, with `common=TRUE`, `random=TRUE`,
`reference.group`, `small.values`, and `prediction` all locked in at that single call.** Every
downstream function - `netrank()`, `rankogram()`, `netsplit()`, `decomp.design()`, the self-built
league table, `netgraph()`, `netheat()`, `funnel.netmeta()`, `forest.netmeta()` - reads from that
one object and inherits its settings; nothing in this module ever passes a different
`small.values` to `netrank()` than the one `netmeta()` used (doing so silently flips every P-score
to `1 - P-score` with no error). The common-effect model is always computed alongside the
random-effects primary model (never skipped, even when `--model random`), because the two can
disagree about which comparisons are statistically significant on the exact same data (P2 sec
2.1's own worked example: two treatments significant vs placebo under common effects, not under
random effects).

## Workflow

### Step 1 - Choose the four methodological decisions the CLI will not default for you

`--reference`, `--small-values`, `--order` (for the funnel plot), and `--seed` (for SUCRA) have no
defaults and refuse outright (`MS_MISSING_REFERENCE` / `MS_MISSING_SMALL_VALUES` /
`MS_MISSING_FUNNEL_ORDER` / a `--seed`-required stop) rather than picking something plausible-
looking. `--small-values desirable|undesirable` in particular is easy to get backwards - getting it
wrong does not error, it silently reports `1 - P-score` for every treatment.

### Step 2 - Run the engine

Contrast-level input (one row per study per pairwise comparison):

```bash
Rscript scripts/run_nma.R \
  --data trials.csv --format contrast \
  --studlab studlab --treat1 treat1 --treat2 treat2 --te TE --se-te seTE \
  --sm MD --model random --reference plac --small-values desirable \
  --labels 'plac=Placebo;rosi=Rosiglitazone;metf=Metformin' \
  --order 'plac,sulf,sita,vild,benf,acar,migl,piog,metf,rosi' \
  --order-rationale 'from placebo and older agents to the most recently introduced agents' \
  --modifiers baseline_hba1c,mean_age,followup_weeks,rob --study-meta study_meta.csv --study-n-col n_total \
  --nsim 10000 --seed 20260814 \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="network-meta", args={"data": "trials.csv", "format": "contrast", "studlab": "studlab", "treat1": "treat1", "treat2": "treat2", "te": "TE", "se-te": "seTE", "sm": "MD", "model": "random", "reference": "plac", "small-values": "desirable", "labels": "plac=Placebo;rosi=Rosiglitazone;metf=Metformin", "order": "plac,sulf,sita,vild,benf,acar,migl,piog,metf,rosi", "order-rationale": "from placebo and older agents to the most recently introduced agents", "modifiers": "baseline_hba1c,mean_age,followup_weeks,rob", "study-meta": "study_meta.csv", "study-n-col": "n_total", "nsim": "10000", "seed": "20260814", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Arm-level input (`meta::pairwise()` builds the contrasts): wide, one row per study with
`treat1,treat2,treat3`/`event1,event2,event3`/`n1,n2,n3` columns, **or** long, one row per
study-ARM with a single `--treat`/`--event`/`--n` column plus `--arm-studlab` to group arms into
studies (Dong2013's own shape, and `netmetabin`'s natural input):

```bash
# wide
Rscript scripts/run_nma.R --data trials_arm.csv --format arm \
  --treat treat1,treat2,treat3 --event event1,event2,event3 --n n1,n2,n3 --sm OR ...
# long
Rscript scripts/run_nma.R --data trials_long.csv --format arm \
  --treat treatment --event death --n randomized --arm-studlab study_id --sm OR ...
```

Or via `spec.yaml` (a **module-local** yaml reader for a top-level `netmeta:` block - see
`scripts/run_nma.R`'s own header comment for why this does not yet go through
`_shared/scripts/spec.R`'s `validate_spec()`, which models a different input shape entirely):

```bash
Rscript scripts/run_nma.R --spec spec.yaml
```

`Rscript scripts/run_nma.R --help` lists every option.

### Step 3 - Read qc/*_qc.md before the draft

NM-09/16/19/20/21 (ranking-superiority language leaking into prose, a raw treatment code leaking
into reader-facing text, a league-table asymmetry bug, banned P-value formatting, a figure that
did not actually render) withhold `draft/*.md` by default and replace it with a stub explaining
which rule fired - these five are internal self-consistency checks on this module's OWN output,
not judgments about the underlying data, so a real trigger means something is broken and `--force`
should be a last resort, recorded in `provenance/`. The rest of NM-01..NM-22 (disagreement between
global and local consistency, considerable heterogeneity, a star network with no closed loop, a
comparison resting almost entirely on indirect evidence, ...) are real, expected findings about
the data - they force a specific mandatory sentence into the draft rather than blocking it.

### Step 4 - Read the league table and node-split table before quoting a single pairwise number

Every league-table cell is a **network** (mixed) estimate, self-built rather than taken from
`netleague()` (whose upper triangle is direct evidence, lower triangle is network evidence, with
the network triangle's comparison direction flipped relative to the direct one - see "Hard rules").
For any comparison flagged in the node-split table (`P<0.05`, direct and indirect evidence
diverge), the direct, indirect, and network estimates are reported together in
`draft/results.md` - never just the network number alone.

### Step 5 - Read the ranking table together with the effect-estimate table, never alone

P-score (`tables/*_ranking.md`) is the manuscript ranking metric and quantifies average certainty
of being better, not superiority. Simulation-based SUCRA is retained in
`tables/*_ranking_supplement.md`; the mandatory caution sentence (Trinquart et al. 2016: "the
highest-ranked intervention is frequently not the truly best one") is attached to every draft that
shows a ranking and cannot be turned off.

## What gets produced

| File | Contents |
|---|---|
| `figures/*_network_graph.png` | node = intervention, edge = direct comparison, edge width and the edge label give the number of trials |
| `figures/*_forest_vs_reference.png` | primary-model estimates vs the reference, sorted by P-score |
| `figures/*_rankogram.png` | per-intervention rank-probability distributions |
| `figures/*_net_heat.png` (conditional: at least one closed loop) | fixed/random-effects net heat plot, model stated in the legend |
| `figures/*_funnel_comparison_adjusted.png` (conditional: >=10 study-comparisons) | comparison-adjusted funnel plot, ordering stated in the legend |
| `figures/*_transitivity_boxplots.png` (conditional: >=1 continuous modifier supplied) | effect-modifier distribution by design |
| `figures/*_model_comparison_forest.png` (conditional: `--model both`) | common vs random estimates side by side (`_shared/scripts/forest.R`, `preset="multi-method"`) |
| `tables/*_study_characteristics.{csv,md}` | one row per trial, its relabelled design and available supplied participant, modifier, and risk-of-bias metadata |
| `tables/*_network_estimates.{csv,md}` | vs-reference estimate, 95% CI, P value, 95% prediction interval, P-score |
| `tables/*_league_table.{csv,md}` | self-built, every cell a network estimate, ordered by P-score/alpha/input order |
| `tables/*_ranking.{csv,md}` | P-score-only manuscript ranking table |
| `tables/*_ranking_supplement.{csv,md}` | supplementary simulation-based SUCRA values alongside P-scores |
| `tables/*_node_split.{csv,md}` (conditional: >=1 splittable comparison) | direct, indirect, network estimates + disagreement test, for comparisons informed by both |
| `tables/*_inconsistency_decomposition.{csv,md}` | Total/Within-designs/Between-designs Q, per-design heterogeneity, per-design detachment |
| `tables/*_transitivity.{csv,md}` and `*_transitivity_by_modifier.csv` | one row per design (not per study), by effect modifier |
| `tables/*_model_comparison.{csv,md}` (conditional: `--model both`) | common vs random estimates and P-scores, ranking-swap noted if it occurs |
| `tables/*_small_study_effects.{csv,md}` (conditional: >=10 study-comparisons) | Egger/Begg/Thompson on the comparison-adjusted estimates |
| `draft/*_methods.md`, `*_results.md`, `*_limitations.md` | English only (project convention), built entirely from the one fitted object |
| `qc/*_qc.{md,csv}` | NM-01..NM-22, grouped by severity |
| `qc/*_inconsistency.md`, `*_network_checks.md`, `*_ranking_language_scan.md` | global+local consistency verdict; connectivity/multiarm/df.Q/league-symmetry/P-score hand-checks; NM-09 scan hits with line numbers |
| `provenance/session_info.txt`, `provenance/spec_used.yaml` | package versions, seed/nsim/sep.trts-actual/model_spec_hash, any `--force` override |
| `*_results.json` | machine-readable, every number in the tables/draft traceable back to this file |

## Hard rules

Each corresponds to a real, machine-verified defect - see `references/qc-guardrails.md` for the
full NM-01..NM-22 table and `research/phase2/P2-network-meta.md` for the underlying experiments.

- Never use `netleague()`'s own matrix as the final league table - its upper triangle is the
  direct estimate, lower triangle is the network estimate, and the network triangle's comparison
  direction is the reverse of the direct one; `direct=FALSE` is silently reset to `TRUE` with only
  a warning for a single-object call. This module always self-builds from `TE.<model>`/
  `lower.<model>`/`upper.<model>` and asserts `max|TE[i,j]+TE[j,i]| < 1e-10`.
- Never index `nm$studlab` (length = number of comparisons) with `nm$narms` (length = number of
  studies) to find multi-arm rows - the lengths differ and R recycles silently, producing wrong
  study labels. Always `nm$multiarm` (logical, correct length).
- Never call `netrank()`/`rankogram()` with a `small.values` different from the one `netmeta()`
  used - P-score silently becomes `1 - P-score`, with no error.
- Never treat `Q.inconsistency == 0` (a star network with no closed loop) as evidence of
  consistency - it means the assumption could not be tested at all, and this module's own draft
  template says exactly that, never "the network was consistent".
- Never report only the global design-by-treatment test or only the local node-split results when
  they disagree - both are reported together (GRADE-NMA's own guidance: a global test must not be
  used to judge incoherence at the comparison level).
- Never pass `prediction=` to `forest.netmeta()` - it hard-errors; prediction intervals are
  reported in `tables/*_network_estimates.*` and in `draft/results.md` only.
- Never draw a comparison-adjusted funnel plot or run Egger/Begg/Thompson below 10 study-
  comparisons, and never take `funnel.netmeta()`'s returned data.frame as containing the test
  results (it does not - the tests are only drawn on the plot; this module recomputes them via
  `metagen()`+`metabias()` on `TE.adj`, netmeta's own internal path).
  and never hardcode `":"` when splitting a comparison label - always read `nm$sep.trts` (it
  changes when a treatment code itself contains `:`).
- Never let `netmeta`'s own printed `< 0.0001` reach any output file, and never write
  `P = 0.000`/`P = <0.001` by hand - every P value in this module's own outputs goes through
  `_shared`'s `fmt_p()`.
- Never turn a P-score/SUCRA ranking into a superiority claim ("X was the best treatment", "most
  significant improvement", "SUCRA proved X superior to Y") - `qc/*_ranking_language_scan.md`
  mechanically blocks the draft when this happens, with a negation-aware regex so the module's own
  mandatory caution sentence ("...is frequently NOT the truly best one") does not self-trigger the
  block.
- Never silently skip the transitivity table when `--modifiers` is empty - a skeleton table plus a
  `[TRANSITIVITY NOT ASSESSED]` placeholder is produced instead, and `qc/*_qc.md` records a
  high-severity finding either way.

## Known limitations (disclosed scope cuts)

- **Frequentist only.** Bayesian NMA (`gemtc`/`rjags`/`BUGSnet`/`multinma`) is out of scope: JAGS
  is a system-level executable this environment does not have, not a CRAN package, and installing
  arbitrary system-level executables is outside this module's authorization envelope. P2 sec 5.2
  shows this is a real (not merely convenient) substitution: SUCRA and P-score are numerically
  nearly identical on this module's own worked network (max abs difference 0.0047, identical
  ranking), so nothing that depends on a ranking is lost by staying frequentist-only.
- **Net-heat display labels are presentation-only.** `netmeta::netheat()` has no `labels=` parameter,
  so this module prepares a display-only copy of the fitted object for the heatmap. It replaces raw
  treatment codes in the plot while preserving the fitted object and every numerical output.
- **`--engine netmetabin` (sparse-data Mantel-Haenszel fallback) produces a reduced artifact set
  by design** (P2 sec 9's own MUST rule): only `network_estimates` (common-effect only) and a
  Methods paragraph. No league table, ranking, node-split, transitivity, or figures on this path -
  tau-squared/I-squared/node-splitting genuinely do not exist for a Mantel-Haenszel common-effect
  pool, and the module does not fabricate placeholder versions of them.
- **Component/dose network meta-analysis (`netcomb`/`discomb`) is not implemented** - a different
  additivity assumption and a different reporting standard than this module covers.
- **`n_unweighted` on the shared `effect_table.R` schema is filled with the contributing trial
  count (`nm$k`), not a participant count** - contrast-level NMA input has no participant-level N
  to report, and `dose-response-meta` (the suite's other aggregate-meta module) fills this same
  column with `sum(n)` instead. This cross-module inconsistency is a known, disclosed open item
  (not something this module can resolve alone - `skills/_shared` is read-only to this module's
  author).
- **SIDDE node-splitting (`--node-split sidde`) is implemented but only lightly exercised** in
  this module's own testing beyond confirming it runs - it is roughly 1000x slower than the
  default back-calculation method for a ~0.01 change in the indirect estimate (P2 sec 6.6), and
  `NM-22` warns accordingly for larger networks.
- **A PRISMA study-selection flow diagram is not generated.** It needs the review's screening and
  exclusion ledger rather than NMA contrast data; this was routinely present in exemplar papers
  PMID 34638182, 37403319, and 41093780.
- **A dedicated risk-of-bias assessment display is not generated.** Supplied study-level risk of
  bias is now shown in Table 1, but a domain-level assessment requires review inputs and a chosen
  assessment instrument; exemplar papers PMID 34638182, 37403319, and 41093780 report such a
  display.

## Open issues

- Add an optional PRISMA flow-diagram adapter once a review-screening ledger contract is available.
- Add an optional domain-level risk-of-bias display once the suite defines a review-assessment input contract.

## When this is the wrong tool

- **A single two-arm pairwise meta-analysis** - a plain forest/funnel-plot workflow (the 845-skill
  library's other `meta-*` skills), not this module.
- **The shape of a dose-response curve across published studies** - `dose-response-meta`, a
  different aggregate-meta module entirely (per-study-per-dose-group input, not per-comparison).
- **A Bayesian network meta-analysis** - not implemented here; see "Known limitations" above.
- **Component or dose network meta-analysis** (decomposing a combination treatment into its
  components, or dose as a network node) - out of scope; `netcomb`/`discomb` territory.
- **Diagnostic-accuracy network meta-analysis** - a different method family and reporting
  standard, not covered.

## Reference files

| Situation | File |
|---|---|
| An NM-xx rule triggered and you want the full rationale, or you are deciding severity/override | `references/qc-guardrails.md` |
| Need the exact Methods/Results/table-footnote/figure-legend wording, verbatim | `references/reporting-templates.md` |
| Need the citations backing a Methods sentence (PMID/DOI, all pre-verified in the module's own spec) | `references/citations.md` |
