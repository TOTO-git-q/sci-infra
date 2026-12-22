# M09 display-only repair acceptance — 2026-10-16

Current final-boundary acceptance: [formal 0815Z supplement](M09-FINAL-BOUNDARIES-20261016.md). Historical results below are retained.

This supplements, rather than rewrites, the [P1 acceptance snapshot](M09-P1-ACCEPTANCE-20261016.md).
Eight engines received engineering fixes after local `d342733` / PR3 head
`926d03bf931768ae99f720650cb1c968161fd04b`. Root updates the existing PR3;
no new large PR, merge or deployment is part of this receipt.

## Verified

- **8 positive and 8 missing-label module scenarios** re-run on immutable source.
- **64 original CSVs / 2,637 numeric cells** remain exact; every repaired-module old CSV is also byte-identical.
- Whole P1 re-audit: **28 modules, 176 old CSVs / 24,747 exact numeric cells**, all missing-label cases fail closed. Existing first-six/source-shared tests remain valid because those production bytes are unchanged.
- Full Python **282 passed + 257 subtests**, 12 explicit Windows/R4.6 skips, zero failures.
- Native R tests verify identical PNG/PDF jitter, exact legacy RNG advancement, and two synthetic target-trial unit/fallback cases through the real PDF gate.
- **3 synthetic audit tests** reject geometry regressions and unauthorized interval waivers.
- **28 targeted reader artifacts** pass repaired engineering rules while unresolved FT-F04/F06 stay blocked. MI convergence is one PDF page, fully represented in its PNG preview.
- Final P1 reader inventory: **350 artifacts = 178 pass + 122 width warnings + 50 blocked**. This is not universal submission approval.

## Changes

1. Longitudinal EMM and dose-sensitivity curves draw only their already-computed CI limits.
2. Network comparison forest uses the existing shared CI-aware native saver; native plots gain truthful labels, captions, vector twins and unclipped geometry. Network graph metadata now names its actual family.
3. ITS residual diagnostics, meta bubble/funnels, MI convergence and recurrent annual-rate displays receive source-bound geometry/label repairs. MI includes all finite chains on a single page; raw count-field names no longer corrupt recurrent axis prose.
4. Target-trial weight axes bind the actual protocol time variable and retain its time unit. Percentile ranges are never called CIs.
5. Meta figure captions report study N from the existing fitted object's study count, not participant denominators from other case-flow rows.

Scientific values, original CSVs, fitted objects and estimates are unchanged.
The netheat punctuation adapter creates local copies of display functions only;
no package namespace or matrix is changed. Inspect that adapter under the production
netmeta version during local review, as with other native render integrations.

## Retained blocks and formal questions

| Module | Blocking FT rules | Artifacts |
|---|---|---:|
| agreement | FT-F04, FT-F06 | 2 |
| competing-risks | FT-F04 | 2 |
| corr-structure | FT-F02, FT-F04, FT-F06 | 2 |
| corr-structure | FT-F04, FT-F06 | 4 |
| did-analysis | FT-F04 | 2 |
| interval-censored-survival | FT-F04 | 2 |
| its-analysis | FT-F04, FT-F06 | 2 |
| latent-class | FT-F04 | 2 |
| mendelian-randomization | FT-F04 | 2 |
| mendelian-randomization | FT-F04, FT-F06 | 2 |
| meta-engine | FT-F04 | 6 |
| missing-data | FT-F04, FT-F06 | 2 |
| network-meta | FT-F04, FT-F06 | 8 |
| propensity-score | FT-F04 | 2 |
| recurrent-events | FT-F04, FT-F06 | 2 |
| recurrent-events | FT-F04 | 2 |
| target-trial | FT-F04 | 2 |
| target-trial | FT-F04, FT-F06 | 2 |
| time-dependent-exposure | FT-F04 | 2 |

Unsupported heatmap/network/model-selection/scatter/diagnostic/box/composite
families still need an explicit family or non-submission scope decision. Balance
and funnel plots require truthful family/interval applicability decisions.
Original curves without CI are not supplied invented limits. The scree plot's
component/eigenvalue axes need a derived-axis contract; fake source-variable
labels must not be added just to clear FT-F02. Existing individual-mark privacy
rules remain unchanged.

Three database bindings remain dependent on formal dataset manifests and mapping-check.
This receipt is cloud Linux R4.5 evidence, not Windows/R4.6/production deployment acceptance.

## Reproduce without copying private fixtures

Generate caller-owned synthetic/public runs using identical old/new CLI options,
seeds and source snapshots. The original baseline is local `a1f8a68`.
Run the exact-Decimal full-P1 audit described in the prior receipt, then:

```sh
python skills/_shared/tests/test_m09_display_repairs.py
Rscript skills/network-meta/tests/test_content_native.R
Rscript skills/target-trial/tests/test_content_weights.R
python skills/_shared/tests/replay_m09_display_repairs.py \
  --candidate-root /caller/owned/module-run-root \
  --report /caller/owned/display-repair-audit.json
```

The final command requires PyMuPDF (already a content-gate dependency), actual
PNG/PDF files and per-module `artifacts/qc/content_gate.json`. It verifies both
repaired checks and retained blocks. No test result values or private fixtures
are embedded in the repository. The JSON receipt records source hashes and counts.
