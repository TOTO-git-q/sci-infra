# Sensitivity-analysis menu

`--sensitivity token,token,...`. Source: `research/phase2/P0-assoc-workflow.md` sec 4's 11-item
menu. Four tokens are actually re-fit by `scripts/assoc_core.R:sensitivity_menu()`; `fdr` performs
a real cross-cutting adjustment (see below, not a re-fit); the rest produce a bracketed
Methods-sentence placeholder and an `estimate = NA` row in `tables/<prefix>_sensitivity_summary.csv`
- run those manually and paste the number in, do not leave the bracket in a submitted manuscript.

## Automated (real refit, real number)

| Token | What happens | Notes |
|---|---|---|
| `trim_1_99` | Exposure trimmed to `[--trim-lo, --trim-hi]` (default 1st/99th percentile, weighted if a survey design applies), Model 3 refit on the trimmed complete-case set. | Uses the same `svyquantile()`/`stats::quantile()` choice as the primary quartile cut-points. |
| `unweighted` | Model 3 refit as an ordinary (unweighted) regression on the same analysis rows, ignoring the declared survey design. Goes through the same `assoc_fit()` as every other refit, so a rate route keeps its `offset(log(...))` and its selected count family. | A no-op (with a note) if the primary analysis was already unweighted - not a wasted token, it documents that the check was considered. Before 2026-08-23 this branch built its own `glm()` and was the one fit path that dropped the offset, printing a count log-linear coefficient in the IRR column (acceptance gate blocker 1); the smoke suite now pins the row against an independently fitted with-offset `glm()`. |
| `evalue` | E-value for the primary Model 3 estimate (VanderWeele & Ding 2017, via the `EValue` package). `evalues.HR(rare=)` for Cox and `evalues.OR(rare=)` for logistic, both of which **require** `--outcome-rare true|false` - the engine refuses to guess (`MS_INVALID_PARAMETER` otherwise); `evalues.RR()` for Poisson IRR. | The same OR gives an E-value of 2.53 (`rare=FALSE`) vs. 4.40 (`rare=TRUE`) for the identical 2.48 (1.18-5.20) example in P0-assoc-workflow.md sec 4 - this is not a rounding-level difference. |
| `cc_vs_mi` | Two rows: a "complete-case arm" (the primary Model 3 estimate restated for direct comparison) and a "multiple-imputation arm" that is an honest `NA` placeholder. | Multiple imputation under a complex survey design is **not implemented** in this engine version - see `troubleshooting.md`'s MI section for the exact `mitools`+`survey` recipe and the four wrong orderings that look fine and are not. |

## Placeholder (Methods sentence with brackets, `estimate = NA`)

| Token | Placeholder sentence | Fill in |
|---|---|---|
| `exclude_early_events` | "Deaths/events occurring within the first [N] year(s) of follow-up were excluded in a sensitivity analysis to address potential reverse causation." | `[N]`, then re-run Model 3 on the filtered data by hand. |
| `exclude_baseline_disease` | "Participants with a self-reported history of [OUTCOME-RELATED DISEASE] at baseline were excluded in a sensitivity analysis to reduce the possibility of reverse causation." | `[OUTCOME-RELATED DISEASE]`. |
| `exclude_special_population` | "Sensitivity analyses were repeated after excluding pregnant women, participants with a history of cancer, and [other relevant exclusion]." | `[other relevant exclusion]`. |
| `alt_exposure_coding` | "`<exposure>` was additionally modelled per one standard deviation increment and after natural-log transformation to assess sensitivity to coding choice." | Already has the real exposure name substituted; the re-fit itself is manual. |
| `added_adjustment` | "[VARIABLE], excluded from the primary model because of missingness exceeding [X]%, was added back in a sensitivity analysis restricted to participants with complete data on it (n=[N])." | `[VARIABLE]`, `[X]`, `[N]`. |
| `cycle_subset` | "Analyses were repeated separately within each NHANES cycle to assess temporal consistency of the association." | Run once per cycle by hand, or use `--period-interaction --cycle-var NAME` for a single formal interaction test instead of per-cycle refits. |

`fdr` is not a re-fit scenario - it is a cross-cutting toggle applied to the declared `--subgroups`
interaction tests, computed by `run_assoc.R` (via `stats::p.adjust(method = "BH")`) right after
`subgroup_forest_table()` returns, before `run_qc()`/`sensitivity_menu()` see it. This is what
satisfies AW-02/AW-09's "you must have an explicit multiplicity-correction opt-in" requirement, AND
it now does the actual correction: `tables/<prefix>_interaction_tests.csv` gets `p_adjusted`/
`p_adj_method` columns (raw `p_interaction` is kept alongside, never overwritten), the drafted
Methods/Results report both the raw and FDR-adjusted P for interaction (P0 sec 10 MUST rule 7's
"both must be reported" requirement), and `_sensitivity_summary.csv` gets a real `fdr` row
(`automated = TRUE`) describing how many of the K tests were nominally significant before vs. after
correction.

BUG HISTORY: an earlier engine version listed `fdr` in the recognised-token set (so a typo like
`fdrr` silently produced no warning either) purely to gate AW-02/AW-09, with no BH adjustment
wired in anywhere - `--sensitivity ...,fdr` unblocked a high-severity guardrail while computing
nothing, and following AW-09's own remediation text ("Apply FDR") produced a released draft with
K uncorrected interaction tests and no trace explaining why. Fixed 2026-08-14
(`tests/audit-findings.md` B2; see `tests/audit-resolution.md`).

`fdr` does NOT correct the P-for-trend rows (one per model tier, a different family of three tests,
not the K subgroup interaction family AW-02/AW-09 are about) or the trim_1_99/unweighted/cc_vs_mi
sensitivity-scenario P-values - only the subgroup interaction tests are in scope for this token,
matching P0 sec 6's own framing of the multiplicity problem it addresses.

## Why only four are automated

P0-assoc-workflow.md sec 4 itself only calls trim/unweighted/complete-case-contrast/evalue
"automatable" - the rest (exclusion criteria based on domain knowledge the engine cannot infer
from column names, or a full second modelling pass such as multiple imputation) are correctly
scoped as analyst decisions with a documented sentence, not a button to press. Trying to guess a
disease-history column name or a follow-up-year cutoff from the data alone would either refuse to
compute (against this project's house rule) or silently invent a number nobody asked for - the
placeholder is the honest middle path.
