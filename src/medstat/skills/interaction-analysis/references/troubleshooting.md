# Troubleshooting

## Why this module never calls `interactionR` or `epiR`

Both packages were installed and tested extensively while researching this module
(`research/phase2/P1-interaction-analysis.md` sections 3.6/3.7); the numbers below are
reproduced findings, not hearsay about the packages.

**`interactionR`, six defects found:**

1. **All three additive-scale P values are one-sided**, including the RERI one, which does not
   even take `abs()` of the estimate first. Source: `p.RERI <- 1 - pnorm(RERI/se_RERI)`. On a
   negative RERI with a CI that excludes 0, this reports `p ~= 1.00` on the same row - a naked
   self-contradiction between the CI and the P.
2. **`exposure_names=` is an unanchored, case-insensitive `grep()`** against the model's
   coefficient names, while the input-validation step uses a *different*, anchored regex - so a
   model can pass validation and then silently match the wrong coefficient. Reproduced: a
   covariate named `alcohol_freq` next to an exposure named `alc` in the same model changes the
   reported RERI from 3.75 to 0.52, with no error, no warning.
3. **`interactionR_boot()` hard-codes coefficient positions 2 and 3**, has no `exposure_names=`
   argument at all, and can silently compute RERI for the WRONG pair of exposures in a model
   with more than two predictors, again with no error.
4. **A `svyglm` object is accepted but mishandled**: the standard errors correctly use the
   design-based variance, but the confidence interval multiplier is always `qnorm()` (z), never
   the design-degrees-of-freedom `qt()` - narrower than it should be by roughly 9-11% in typical
   NHANES-scale designs. `svycoxph` is refused outright (a loud, safe failure); `svyglm` is not
   (a quiet, unsafe one).
5. **`interactionR_table(file_path=)` takes a directory, not a file path**, writes a hard-coded
   filename (`interaction.docx`), and calls `askYesNo()` (an interactive prompt) when
   `file_path` is left `NA` - silently produces no output file at all inside a non-interactive
   `Rscript` session.
6. **The table header's OR/RR label is guessed from the model's `call` text via `grepl()`** - a
   Cox model's hazard ratios are printed under an "OR" header.

**`epiR::epi.interaction`, two defects found:**

1. **`param="dummy"`'s `$multiplicative` element is not the multiplicative interaction** - it is
   `OR11` itself (with `OR11`'s own CI attached), not `OR11/(OR10*OR01)`. Any pipeline that reads
   this field under `param="dummy"` reports the wrong number with the right-looking shape.
2. **`coef=` is a positional index into the model's coefficient vector**, not a name lookup -
   easier to get wrong than `interactionR`'s already-broken name matching, and just as silent
   when it happens.

This module's own delta-method/MOVER computations are all built directly on the fitted model's
own coefficient vector and covariance matrix (`interaction_core.R::get_b123V()`, which uses
**exact** name matching, never `grep()` or positional indexing), and were validated during this
module's build against the same canonical dataset (`interactionR::OCdata`, Rothman & Keller
n=458 oral-cancer case-control data) both packages use in their own documentation - every
reported number (RERI/AP/SI point estimates, delta-method SEs, MOVER's CI, the multiplicative
ratio and its CI) reproduced the published/documented reference values to 6 decimal places. See
`tests/run_smoke_test.R` for the exact fixture and assertions.

## The `--spec` route's real limitation

`_shared/scripts/spec.R`'s `validate_spec()` has a fixed top-level key whitelist that does not
include an `interaction:` block yet (this is an open issue for the orchestrator to resolve
across the whole suite, not something this module can fix on its own without editing
`_shared/`, which is out of scope for a single skill). Two consequences:

1. `--spec` only supplies `data`/`outcome`/`survey`/`models.model3` (as the shared `--covars`)/
   `output` - every interaction-specific flag (`--exposure-a`/`--exposure-b`/`--covars-b`/
   `--mode`/`--scale`/`--ci-method`/`--recode`/`--sampling`) must still be given on the command
   line, every time, even when using `--spec`.
2. `spec.R`'s schema unconditionally requires a top-level `exposure: {var: ...}` block to
   validate at all - even though this module never reads it. If your `spec.yaml` does not
   already have one (e.g. it was written only for this module, not shared with `assoc-workflow`/
   `rcs-analysis`), add a placeholder: `exposure: {var: <either of your real exposure columns>}`.

`provenance/<prefix>_spec_used.yaml` is an audit-trail record, not (yet) a fully self-contained
replay file, for the same reason - it says so at the top of the file.

## Exposures that are not already 0/1

`check_binary01()` accepts any column with exactly two distinct non-missing values - numeric,
character, factor, logical - and recodes it to 0/1 (the alphabetically/numerically lower value
becomes 0). This is convenient but has one consequence worth knowing: which level becomes 0 and
which becomes 1 is **not** something you control directly (there is no `--ref` flag for the
exposures, unlike some of this suite's other modules) - the auto-recode-to-lowest-risk step
(`--recode auto`, the default) will flip it again anyway if the resulting reference is not the
lowest-risk cell, so in practice the FINAL coding is always determined by risk, not by
alphabetical/numeric order. Check the console log's `"<var>: 0 = ..., 1 = ..."` lines and
`provenance/<prefix>_spec_used.yaml`'s `# interaction:` comment line to see what actually
happened.

## Real bugs caught and fixed while building this module

Kept here so a future change to this file's own code does not silently reintroduce them.

- **Double-embedded CI in the drafted Results text.** `_shared/scripts/render_md.R::format_ci()`
  already returns `"estimate (lo, hi)"` as one string - an early version of
  `interaction_report.R::results_en()` wrapped that return value in a second
  `sprintf("X = %.3f (%s)", est, format_ci(...))`, producing
  `"AP = 0.414 (0.41 (-0.07, 0.90))"`. Fixed by using `format_ci()`'s own return value directly,
  never re-wrapping it with the estimate repeated. Caught by actually reading a live run's
  `draft/*_results.md`, not just by unit-testing the numbers.
- **Literal `%%` printed in a QC message.** Two of `interaction_qc.R::run_qc()`'s "not
  triggered" message strings for IA-05/IA-06 are plain strings, not passed through `sprintf()` -
  an early version wrote `"<=20%%"` (correct only inside an actual `sprintf()` call, where `%%`
  escapes to a single `%`) instead of `"<=20%"`, so the rendered QC report showed a literal
  double percent sign. Fixed; every bare (non-`sprintf`) string in this file now uses a single
  `%`.
- **`.disp()` (the reader-facing label lookup in `interaction_report.R`) was not vectorized.**
  An early version used `if (... || is.na(name)) ...`, which throws "the condition has length >
  1" on R >= 4.3 the first time `--labels` is combined with a covariate list of more than one
  name (`res$covars`/`res$covars_b` are frequently vectors). Fixed to vectorize properly
  (`hit <- !is.na(out) & out %in% names(var_labels)`), matching `assoc-workflow`'s own
  `apply_var_labels()` pattern.
- **A duplicated "design degrees of freedom" phrase** in the drafted multiplicative-scale test
  sentence under a survey design (`"... design degrees of freedom (design degrees of freedom =
  15)) on the product term..."`). Fixed by having the inner helper only emit the number
  (`" = 15"`), not the repeated label text.
