# CPM-01..CPM-13 guardrail rules (+ CPM-14..CPM-20 for the nested-model route, last section)

Note on the range in this title: there is no `CPM-02` -- `cpm_qc.R` intentionally leaves that ID
unused rather than renumbering anything once assigned (see that file's own numbering-note comment).
The implemented rule set is `CPM-01`, `CPM-03`..`CPM-13` (12 rules).

Source: `research/phase2/P2-cpm-pipeline.md` sec 13.3 (MUST)/13.4 (NEVER), engine implementation
`scripts/cpm_qc.R`. Every rule states, in its own message, WHY it did or did not trigger on a
given run -- this file is for deciding severity/blocking policy up front, or for understanding a
rule's full rationale when it fires.

## Blocking policy

Several of TRIPOD+AI's MUST rules are already enforced as hard `stop()`s upstream in
`scripts/cpm_core.R`/`scripts/run_cpm.R` (a missing `--dca-thresholds`, a missing
`--sample-size-source`, `--boot-B` below 200, a suppression-flagged `--selection univariable` run
without `--force-selection`) -- execution never reaches the QC layer in those states, so `CPM-08`/
`CPM-09` always read "not triggered" (they document that the hard requirement exists, not that a
soft check passed).

What is left for the QC layer is mostly disclosure, not prohibition -- TRIPOD is a REPORTING
standard: an under-powered model is still publishable as long as it is disclosed, and this
project's own house rule is "convention is the default, rigor is an opt-in switch." The DEFAULT
blocking set here is therefore **empty**. Passing `--strict` promotes `CPM-01` (actual N below the
Riley/pmsampsize lower bound) to blocking -- the single most commonly-missing check in this
report's own 8-paper application survey (P2 sec 2.3: 0 of 8 papers did a sample-size justification
at all).

## The rules

| ID | Severity | Triggers when | What to do |
|---|---|---|---|
| `CPM-01` | high (blocking with `--strict`) | Actual analytic N is below the pmsampsize/Riley lower bound | State it as a limitation; consider whether the candidate predictor count is really justified at this N. `--strict` withholds the draft until addressed or `--force` is used. |
| `CPM-03` | high (never blocking here -- the univariable path's own hard block is upstream) | The suppression-variable scan found a marginal-vs-conditional sign flip or >2x magnitude jump for any candidate predictor | Confirm the flagged predictor(s) are genuinely retained in the final model, not silently dropped by whichever `--selection` method was used |
| `CPM-04` | high | The drafted text mentions "apparent" discrimination without a bootstrap-corrected number nearby | Should not fire from this engine's own templates by construction; if it does, treat it as a bug and check `cpm_report.R` |
| `CPM-05` | medium | A split-sample sensitivity run was requested, or `--boot-B` < 1000 | Neither is wrong -- confirm split-sample results are labelled sensitivity-only, and that a below-1000 B was a deliberate speed/precision trade-off |
| `CPM-06` | high | A calibration curve was drawn but the draft doesn't mention a calibration slope | Should not fire by construction; report the slope as a number, per TRIPOD+AI item 12e |
| `CPM-07` | medium | The evaluated set has fewer than 200 events or 200 non-events | This engine already downgrades automatically (no flexible curve drawn, intercept+slope only) -- do not re-enable the curve by hand |
| `CPM-08` | high | Never (thresholds are a hard CLI requirement) | -- |
| `CPM-09` | high | Never (event coding is asserted before every `dca()` call) | -- |
| `CPM-10` | medium | Nomogram read-off max absolute error > 0.01 at the current `--nomogram-nint` | Raise `--nomogram-nint`; disclose the max error in the figure legend regardless |
| `CPM-11` | low | At least one nomogram points axis is non-monotonic (a spline or non-monotone term) | Not an error -- forward reading (predictor value -> points) is unaffected; the figure legend note is auto-inserted |
| `CPM-12` | high | `--hl-test true` was given and the draft doesn't state the slope/intercept alongside the HL result | Should not fire by construction; HL's P value is sample-size-driven (P2 sec 5.2) and must never stand alone |
| `CPM-13` | low | At least one nomogram points axis spans less than 5 points (out of the 0-100 total-points scale) | Build spec sec 8.4's "negligible axis" rule -- not an error, but the axis is close to unreadable and contributes almost nothing to the score; consider omitting it from the figure |

## Why so few rules are "always computed and checked" vs. "always satisfied by construction"

`CPM-04`, `CPM-06`, and `CPM-12` are safety nets over `cpm_report.R`'s own templates, the same
pattern `assoc-workflow`'s `AW-15` uses: this engine's Methods/Results generator physically cannot
produce a sentence that violates the rule (the template always pairs the two numbers), so these
rows are expected to read "not triggered" on every real run -- they exist to catch a future code
change that breaks that guarantee, not to catch a user's mistake.

## What is deliberately NOT a CPM rule

- **Whether the chosen model family (logistic/Cox) is the right one for the data** -- this is a
  `--task` decision made before the engine runs, not something the engine can second-guess.
  `--task diagnostic` with a time-to-event outcome, or vice versa, will simply fail to fit (missing
  `--time`/`--time-unit`/`--horizon`, or an outcome column that is not 0/1), not fail silently.
- **Machine-learning vs. regression as the modelling method** -- Christodoulou et al. 2019
  (PMID 30763612) found no systematic performance advantage for ML over logistic regression across
  71 comparative studies; this module does not implement or default to an ML engine, and there is
  no CPM rule nudging toward one.
- **A DeLong test or other formal comparison of two NON-nested models** -- out of this module's
  scope (see `SKILL.md`'s "when this is the wrong tool"); nothing here checks for it. The nested
  case (`--compare-nested`) has its own rule family, below.

## Nested-model route (`--compare-nested`): CPM-14 .. CPM-20

Implemented in `scripts/cpm_nested.R` (`cpm_nested_qc()`); written to `qc/<prefix>_qc.{md,csv}`. The
ten-step pipeline's `CPM-01`, `CPM-03`..`CPM-13` are not evaluated on this route. Blocking set:
`CPM-14`, `CPM-16`, `CPM-18` (draft withheld unless `--force`).

| ID | Severity | Triggers when | Source / what to do |
|---|---|---|---|
| `CPM-14` | high, **blocking** | The base and the extended model of any comparison were not fitted on identical rows | The engine fits both on ONE data frame and asserts row identity before any AUC is computed (`MS_NESTED_ROW_MISMATCH`), so this row records the evidence (every comparison carries `same_rows`); an AUC difference between models fitted on different rows is meaningless (DeLong 1988, PMID 3203132 -- the paired covariance presupposes the same subjects) |
| `CPM-15` | medium | Delta AUC CI excludes 0 but delta AUC < 0.01 | Write "statistically detectable, clinically negligible"; never "improved prediction". Large N makes any non-zero increment detectable (Pencina 2008, PMID 17569110; Cook 2007, PMID 17309939) |
| `CPM-16` | high, **blocking** | Improved-prediction wording (`improved/improvement ... prediction/discrimination/performance/AUC`, `better prediction/discrimination`) appears for a comparison whose delta AUC < 0.02 or whose CI includes 0 (or anywhere, when no comparison qualifies) | Safety net over the generator, which only writes "improved discrimination" for delta >= 0.02 with CI excluding 0 (`references/method-notes.md` section 2). A trigger means a hand edit or a code change broke the guarantee |
| `CPM-17` | medium | Events (or non-events), whichever is fewer, per estimated parameter of the extended model < 10 | Apparent AUC increments are more optimistic at low events per parameter (Steyerberg 2009 rule of thumb; Riley 2019 is the modern alternative) -- disclose or reduce the added terms |
| `CPM-18` | high, **blocking** | A logistic fit did not converge | AUC and LRT from a non-converged fit are not interpretable; fix the model (collinearity, sparse levels) |
| `CPM-19` | medium | `glm` warned that fitted probabilities were numerically 0 or 1 in any comparison | Possible (quasi-)separation; coefficients/LRT may be unstable; check sparse factor levels |
| `CPM-20` | low (always shown) | Always, on this route | Disclosure: all AUCs are apparent; the paired DeLong P is descriptive for nested models fitted on the same data (Demler 2012, PMID 22415937); the LRT tests the added terms |
