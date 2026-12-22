# Open issues

Two groups: (1) the 5 items the build spec (`research/phase2/P2-diagnostic-accuracy.md` section
16) flagged as `_shared`/cross-module decisions this module was told not to resolve on its own,
carried forward here with a note on how this module worked around each pending an orchestrator
ruling; and (2) judgment calls made during this module's own build, disclosed so a reviewer knows
exactly where they are.

## From the build spec (orchestrator-level, not resolved here)

1. **`_shared/scripts/spec.R` is not used.** That reader's vocabulary (`known_top`,
   `valid_models`) is built around `exposure`/`outcome.type`/`models`, which this module has none
   of - it has a score, a reference standard, a positive class, and a direction instead. This
   module ships its own module-local YAML reader (`scripts/diagacc_spec.R`), per the spec's
   "route B" (open_issue #1, route A - adding a `kind: diagnostic` dispatch to the shared reader -
   was the spec's own recommendation but explicitly deferred to the orchestrator to avoid
   blocking this build).
2. **`EFFECT_TYPE_VOCAB` has no dedicated slot for sensitivity/specificity/PPV/NPV/likelihood
   ratio.** This module uses `effect_type = "risk"` for Se/Sp/PPV/NPV/accuracy and
   `effect_type = "other"` for LR+/LR-/DOR/Youden J, both already in `_shared`'s vocabulary, so
   `validate_effect_table()` reports zero warnings - but `"risk"` is not really the right word for
   "proportion of non-diseased subjects correctly called negative". A vocabulary addition (either
   dedicated names or a generic `"proportion"` entry) would be more accurate; not done here
   because it is a `_shared`-layer change.
3. **`report_engine.R`'s `effect_ci` slot hardcodes the literal string "95% CI".** This module
   exposes `--conf-level`, so it never uses that slot: every CI-bearing template placeholder in
   `scripts/diagacc_report.R` is a pre-formatted `text` slot instead, built by this module's own
   `.fmt_est_ci()`/`.fmt_num()` helpers, so a non-default confidence level renders correctly (the
   smoke test's `--conf-level 0.90` scenario checks the draft text actually says "90% CI", not a
   hardcoded "95% CI"). The underlying `_shared` bug is still there for any other module that does
   use `effect_ci` directly.
4. **`forest.R`'s cross-panel-N-consistency note would be a false positive here.** Sensitivity's
   denominator is `n_positive` and specificity's is `n_negative` - different by definition, not by
   analytic accident - so a Se/Sp forest plot would trip `forest.R`'s "compared models should
   share one complete-case sample" note on every run. This module's own resolution: **no forest
   figure is produced at all.** The build spec's own deliverable list (section 9) does not
   actually name a forest plot among the required figures - the multi-cutoff table
   (`tables/cutpoint_table.{csv,md}`) already covers the "Se/Sp across several cut-offs" use case
   a forest plot would otherwise serve, so skipping it avoids both the false-positive note and an
   unnecessary figure.
5. **`fmt_p()` (prose) and `render_md.R::format_p()` (table cells) round to different numbers of
   decimals for the same P value** (e.g. `P = 0.027` in prose vs `0.03` in a table). This module
   avoids the specific collision by routing every table's P-value column through
   `render_effect_table_md()` (which uses `format_p()`) and every prose P value through
   `fmt_p()`/`da_fill()`'s `p` slot type (which uses `fmt_p()`) consistently within itself, but the
   two functions' differing precision is a `_shared`-layer inconsistency this module does not fix.

## Judgment calls made during this module's own build

6. **Indeterminate-result handling is intentionally minimal.** The spec names STARD item 15
   ("how indeterminate results were handled") as in-scope but does not specify a data
   representation for "indeterminate". This module implements one concrete convention:
   `--indeterminate-value TEXT` names a sentinel string that, when found in the **reference
   standard** column, marks that row indeterminate; `--indeterminate exclude|positive|negative`
   controls the primary analysis's handling, and whenever any indeterminate rows exist a
   `tables/indeterminate_sensitivity.{csv,md}` table is **always** produced showing both the
   "treated as positive" and "treated as negative" scenarios (regardless of which policy was
   chosen), per the spec's own MUST rule. **Index-test-side** indeterminate values are counted
   (contributing to the participant-flow accounting) but the positive/negative substitution
   policies are not implemented for them, since the index test in this module is a continuous
   score and "indeterminate score, treated as positive" has no clean numeric meaning the way it
   does for a categorical reference standard. A future revision could add a
   `--indeterminate-score-policy` for a genuinely binary/categorical index test.
7. **`--compare-score` is repeatable; `--compare-score-label` pairs with it strictly by
   position.** The spec's `spec.yaml` form (`compare_scores: [{col, label}, ...]`) pairs each
   column with its own label explicitly by key; the CLI's hand-rolled parser instead accumulates
   repeated flags into parallel vectors and zips them by position
   (`stats::setNames(compare_labels_cli[seq_along(compare_names)], compare_names)`). Passing
   `--compare-score` more times than `--compare-score-label` leaves the extra comparator scores
   unlabelled (draft generation for those falls back to `label_of()`'s `MS_MISSING_LABEL` error,
   which correctly blocks `draft/` via DA-05, so no silently-wrong pairing reaches reader-facing
   text - but the failure mode is "draft/ refused", not "clearly explained CLI mismatch").
8. **Subgroup accuracy (`tables/subgroup_accuracy.{csv,md}`) is evaluated only at the primary
   cut-off**, refitting a fresh `pROC::roc()` object per subgroup level so each level's tp/fn/fp/tn
   go through the same `roc_counts_at()` call site as every other 2x2 table in this module (rather
   than a hand-rolled classification rule that could silently disagree with pROC's own boundary
   convention). A level with fewer than 5 analysed rows, or with only one reference-standard class
   present, is silently skipped from the table rather than erroring the whole run - reasonable for
   an exploratory variability analysis (STARD 17), but it means a sparse subgroup's absence from
   the table is not itself flagged anywhere; check `n_analysed` per level by eye if subgroup
   coverage matters.
9. **`target_condition`'s default text is the positive class's own label**, not the reference
   standard column's label. An earlier draft defaulted to the reference-standard column's label
   and produced a redundant sentence ("...against 6-month neurological outcome as the reference
   standard for 6-month neurological outcome") when verified against the module's own worked
   example; the positive-class label ("poor outcome (GOS 1-3)") reads correctly in that slot
   because "target condition" means the condition being detected, not the assessment procedure
   that measures it. `--target-condition` overrides this default explicitly when the two
   genuinely differ from what the positive-class label alone conveys.
10. **The `--internal-validation bootstrap` path caps its own bootstrap count at
    `min(--boot-n, 200)`** regardless of what `--boot-n` was set to, because it refits a fresh ROC
    object and reselects a cut-off on every replicate (unlike the AUC/cut-off confidence intervals,
    which call `pROC`'s own vectorised bootstrap routines). At the spec's smoke-test-mandated
    default of `boot.n = 200` for fast runs this is a no-op; at a full `boot_n = 2000` production
    run it means the internal-validation estimate uses fewer replicates than the cut-off's own
    confidence interval does. This is disclosed in case a reviewer expects `--boot-n` to apply
    uniformly to every bootstrap path in the run - it does not, for this one path, for runtime
    reasons.
11. **Baseline/participant-characteristics tables are deliberately out of scope for the current
    input contract.** Four diagnostic-accuracy exemplar papers report them (PMIDs 34252128,
    36915043, 37308980, 39332390), but this module only requires an index-test score and binary
    reference standard. Guessing a baseline-variable set from arbitrary extra columns would risk
    a misleading table. A future interface should accept explicitly named baseline variables or
    hand off to `baseline-table`.