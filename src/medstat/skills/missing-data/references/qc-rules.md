# MD-01 .. MD-16 — what each guardrail rule checks and why

`qc/warnings.md` reports all sixteen rules on every run, whether they fire or not, and
each non-trigger states the reason it could not fire *in this run*. That is deliberate:
a rule that silently disappears when it does not apply is indistinguishable from a rule
that was never evaluated.

MD-01 to MD-14 come from this module's specification (`research/phase2/P1-missing-data.md`
section 12). MD-15 and MD-16 were added afterwards. MD-15 was added while building the
module, after a previous acceptance review of a sibling module found raw data-frame
column names printed verbatim in reader-facing output with no way for the user to
override them; it was later extended (2026-08-14 audit) to also catch a `--factor-vars`
variable whose LEVELS are still raw numeric codes (`Sex: 2`) with no `--level-labels`
covering them — the original version checked only whether the *variable* had a display
label and reported a guarantee about the whole row that a labelled-but-uncoded level made
false. MD-16 was added in the same round: a numeric-coded categorical variable the user
forgot to name in `--factor-vars` is invisible to MD-04 (which only sees variables
already typed as factor/character) and gets silently imputed as a continuum.

## The blocking set

**MD-01, MD-02, MD-03, MD-04, MD-05 withhold `draft/methods.md` and `draft/results.md`.**
Each of the five corresponds to a defect that makes the *numbers themselves* wrong, not
merely under-reported — an imputation model that biases the exposure coefficient,
chains that have not converged, confidence intervals that are systematically too narrow,
a prevalence inflated by rounding, or a design applied to the wrong object. Drafting
publication prose around numbers with any of those properties is worse than drafting
nothing.

Blocking withholds the *draft*. It never silently changes a statistical setting on the
user's behalf. `--force` proceeds and records the override in `provenance/`.

Everything from MD-06 down is reported and never blocks: those are reporting or
sensitivity concerns, and a human deciding "yes, 40% missing on that variable is a known
limitation I will state" is a legitimate decision this engine should not veto.

## The rules

| id | severity | fires when | why it matters |
|---|---|---|---|
| MD-01 | high, blocks | the outcome is not a predictor for any imputed variable | imputing covariates without the outcome attenuates the exposure-outcome association toward the null; Moons et al. (PMID 16980150) show recovered coefficients are "very biased--underestimated" without it, while including it recovers the truth. Structurally impossible here — the check reads the actual predictor matrix, so it is a verification, not a promise |
| MD-02 | high, blocks | any imputed variable's between-chain Rhat exceeds 1.05 | chains that have not converged give imputations drawn from the wrong distribution. At mice's default of 5 iterations this fires routinely; that is the rule working, not a false positive (see `troubleshooting.md`) |
| MD-03 | high, blocks | survey results were combined without a finite complete-data df | `mitools::MIcombine()`'s own default reports the unbounded Rubin (1987) df instead of the Barnard-Rubin df. Point estimate and SE are untouched; only the interval and the P value are wrong, which is why nothing else catches it. The non-trigger message prints both dfs and the resulting interval narrowing, so the reader sees the size of the trap that was avoided |
| MD-04 | high, blocks | a *declared* categorical variable (already factor/character, or named in `--factor-vars`) was imputed by a continuous method | continuous imputation plus rounding systematically inflates prevalence. Rejected at input parsing too, so this rule is the belt to that suspenders. Scoped wording as of the 2026-08-14 audit: it cannot see a *numeric-coded* categorical variable the user forgot to declare — that gap is MD-16's job, and `var_typing.R`'s "never guess categorical from value count" rule means this engine cannot silently reclassify it either |
| MD-05 | high, blocks | the design was not built inside each imputed dataset | averaging or stacking imputations before building the design collapses the between-imputation variance Rubin's rules depend on. Read from `audit_design()`'s own `mi_order_check`, not asserted |
| MD-06 | medium | the two-stage rule calls for more imputations than were used | m is reported, not silently raised: changing m mid-run would make two runs of the same specification produce different numbers |
| MD-07 | medium | missingness above `--mi-threshold` under a complete-case primary analysis with no imputed comparison | cannot fire in this engine, which produces the comparison unconditionally; the message says so and still lists which variables crossed the threshold |
| MD-08 | medium | an imputed variable is more than 40% missing | past roughly 40% the imputation model is inventing more than it recovers. Not blocking: retaining such a variable can be defensible, but it has to be a stated decision |
| MD-09 | medium | a survey design is declared but its variables are not predictors in the imputation model | under informative sampling, omitting the weight from the imputation model materially inflates bias. Verified against the actual predictor matrix |
| MD-10 | medium | only one missing-data approach is reported | the field's most common reporting failure; see the 68-of-69 figure in `reporting-templates.md` |
| MD-11 | medium | the imputation engine logged events | mice removes predictors on its own for collinearity, constant columns, or sparse categories. Silent by default; surfaced here with the reasons, and the full log goes to `qc/mi_diagnostics.md` |
| MD-12 | low | the drafted Methods text states no missing-data assumption | Carroll et al. found, according to PubMed, that "In total, 14% of studies stated an assumption concerning missing data and only 34% stated missingness as a limitation" (PMID 32471366, [DOI](https://doi.org/10.1186/s12874-020-01018-7)) |
| MD-13 | low | no observed-versus-imputed distribution figure was produced | rare in practice (2 of 103 papers, PMID 25880850) and therefore cheap credibility |
| MD-14 | low | the intersection figure was drawn for more than 25 patterns | past about 25 patterns the figure is unreadable and the top-pattern table carries the same information |
| MD-15 | low | a variable reaching reader-facing output has no display label, OR a reader-facing factor's levels are still raw numeric codes with no `--level-labels` covering them | raw column names (and raw level codes) in a Methods paragraph, a table or a figure are a real, previously-shipped defect; the fix is `--labels`/`--labels-file` for variable names and `--level-labels` for levels, and the `.csv`/`.json` keep raw names/codes either way |
| MD-16 | medium | an imputed *numeric* variable has 5 or fewer distinct observed values but was imputed with a continuous method | the undeclared-categorical counterpart to MD-04: a 0/1 or 1/2 numeric column (the default shape of a binary NHANES/CHARLS variable) that was never named in `--factor-vars` gets imputed as a continuum with no warning otherwise. Advisory only — it prompts `--factor-vars`, it never reclassifies the variable itself |

## Reading a non-trigger

The non-trigger messages carry numbers, and some of them are the most useful output of
the whole run. MD-03's, for example, on a real weighted run:

> Not triggered: results were combined with the design's complete-data degrees of
> freedom (14). Reported df range 10.5-12.3; the unguarded default would have reported
> 464.4-495901, i.e. confidence intervals about 10.2% too narrow.

Those are this run's numbers, computed both ways. If someone asks why the module refuses
to call `mitools::MIcombine()` bare, that line is the answer, quantified on their own
data.

## Adding a rule

Rules live in `scripts/mi_qc.R` as `.md_row(id, severity, triggered, message)` entries.
Two requirements, both enforced by convention rather than code:

1. **Evaluate an object the run produced**, not a flag the user typed. `--aux hdl` being
   present says nothing about whether `hdl` actually entered the predictor matrix;
   `pred[, "hdl"]` does.
2. **Write both branches of the message.** The non-trigger branch has to say what was
   checked and what the value was. "Not triggered" with no number is not a QC report,
   it is a checkbox.

New blocking rules need a stronger case than new advisory rules: blocking is reserved
for defects that corrupt the numbers, and the current set of five is deliberately small.
