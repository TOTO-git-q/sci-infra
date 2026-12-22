# QC guardrail rules (TR-01 .. TR-16)

Implemented in `scripts/trend_qc.R:run_qc()`, written to `qc/<prefix>_qc.csv` and
`qc/<prefix>_qc.md` on every run.

**Every rule here is a risk this module had already written down, turned into a mechanical
check.** Nothing was invented for defensive symmetry: each row's Source column points at a
specific SKILL.md Hard rule, a passage in `references/method-notes.md` /
`references/troubleshooting.md` / `references/reporting-templates.md`, or a finding in
`tests/audit-findings.md` / `acceptance/reports/trend-analysis-acceptance.md` that was
reproduced against a real R session before this file existed. The number of rules is set by
the number of documented risks, not by a target count.

## Nothing blocks, and why

`assoc-workflow` and `competing-risks` withhold their drafted text when a high-severity rule
fires, and offer `--force` to proceed anyway. This module deliberately does **not**:

- it has no `--force` flag, and adding one would change the meaning of every existing exit
  status;
- the QC family was added to an already-shipped engine as a purely **additive** product. It
  reads objects the run already computed and writes two new files. It must not change,
  reorder or withhold a single byte of `*_draft.md`, `*_age_std_table.csv`, the figures, or
  anything else that existed before it.

`blocking` is kept as a column (so a consumer written against the `AW-`/`CR-` CSV shape still
parses this one) and is always `FALSE`. `severity` is the only ranking. Two of the rules
(TR-09, TR-10) describe engine defects rather than data conditions: if either fires, stop and
treat it as a bug, because a previously-fixed defect has regressed.

## The table

| ID | Severity | Triggers when | Source |
|---|---|---|---|
| TR-01 | high | the linear trend term is non-significant at alpha while the omnibus test across cycles is significant (`trend_discordant`) | SKILL.md "The one thing to internalize" + Hard rule 1; `method-notes.md` "Why three trend-test encodings, not one" (S1.2: linear P = 0.849 vs 9-df omnibus P = 1.6x10^-19 on a symmetric rise-then-fall series) |
| TR-02 | high | no age standardization was performed (`--age-var` absent, or `--age-std off`) | SKILL.md Hard rule 2 and Step 3; `method-notes.md` S2.2 -- a constructed zero-true-change scenario in which the crude rate still moved +3.15 percentage points, 71% of it pure age-structure drift |
| TR-03 | medium | the standard-population weights were renormalized because the data do not span all 19 standard age groups | SKILL.md Step 3 ("report that footnote"); `method-notes.md` ("the distinction belongs in the Methods, not just the CSV footnote"); `troubleshooting.md`'s `renormalized = TRUE` entry; `audit-findings.md` M4 |
| TR-04 | high | a reported joinpoint has a non-finite (NaN/Inf) confidence interval, or the engine backed off to a straight line because every candidate count gave one | SKILL.md Step 3 + Hard rule 3 -- "`segmented()` does not error, it silently hands back a point estimate with a `NaN` confidence interval" (S3.2's four-point example); `troubleshooting.md` joinpoint case 3 |
| TR-05 | high | a joinpoint CI is at least two cycle intervals wide, or extends beyond the observed period | acceptance report F15 (open): the reference run reported a joinpoint "at 2015.5" whose 95% CI ran 2011.62-2019.38 -- 7.8 years, past the last observed year; `audit-findings.md` M9 (the CI never reaches any drafted sentence); SKILL.md Hard rule 6 |
| TR-06 | medium | `segmented` raised its "Breakpoint estimate(s) outdistanced ..." warning, or a joinpoint sits exactly on an observed cycle mid-year | `audit-findings.md` MINOR 9 -- the reference run emitted that warning and pinned both breakpoints onto observed data points (2005.5, 2015.5); the signal reached "the console only -- not in `_results.json`, not in the draft"; acceptance F15 asks for it as an artefact field |
| TR-07 | high | the Clegg and Muggeo AAPC **point** estimates differ by more than 0.05, or only one of the two is available | SKILL.md Hard rule 4; `troubleshooting.md` "The two AAPC numbers in `*_aapc.csv` do not match" -- the intervals are supposed to differ, but "if the point estimates themselves differ by more than rounding, something upstream is wrong". Tolerance 0.05 is the module's own long-standing smoke-test tolerance |
| TR-08 | medium | the joinpoint fell back to the raw scale because a cycle estimate was non-positive | SKILL.md's complex-survey section ("or the raw scale with a warning if any estimate is non-positive"); `method-notes.md`; `audit-findings.md` B8/M8 -- on this path APC/AAPC are outcome units per year and were once printed with a percent sign everywhere |
| TR-09 | high | a joinpoint segment's CI and P value disagree about significance at alpha | `audit-findings.md` M1 -- CI on a z quantile, P on t, disagreeing in 105/856 (12.3%) of scanned segments with both numbers in the same table row; fixed in `audit-resolution.md` M1. This rule is the runtime regression guard |
| TR-10 | high | the cycle-level series' summed N differs from the harmonized complete-case analytic N | SKILL.md's final Hard rule ("never let the figure, the tables, and the drafted text come from ... different complete-case sets"); `audit-findings.md` M5 (7500 vs 9000 rows, silently, no N column anywhere); `audit-resolution.md` M5 |
| TR-11 | high | the outcome has exactly 2 distinct values, `--outcome-type` was not supplied, and auto-detection chose "continuous" | `audit-findings.md` MINOR 11 -- "A 1/2-coded binary outcome is silently auto-typed continuous, reported as a 'mean level' with a log-scale APC on values in [1,2]. No warning" |
| TR-12 | high | a `--flag` was parsed but is not one this engine reads | `audit-findings.md` MINOR 1 -- "`--age_var age` (underscore typo) parses into an unread key and the run proceeds with no age standardization; no `MS_INVALID_PARAMETER`" |
| TR-13 | medium | two or more `--strata-var` levels each produced their own joinpoint fit | SKILL.md Step 4 -- "more subgroups mechanically raises the chance one of them shows a spurious breakpoint by luck; route the P values through this suite's shared `p_adjust.R` component if that matters for the claim being made (S7 pitfall #5)" |
| TR-14 | medium | plain-year cycle codes took the automatic 1-year merge span, but the cycle mid-years are not evenly spaced | `audit-findings.md` B7 / `audit-resolution.md` B7 (the auto-default); `troubleshooting.md`'s plain-year entry -- "If the annual rounds are NOT equal-span (e.g., a gap year with no survey round), override with `--cycle-weight-map` ... naming the true span per code" |
| TR-15 | high | the rendered Chinese Results section fails one or more df, estimate-scale, dual-AAPC, primary-formula, confidence-level, or metric-label checks | `audit-findings.md` M6, resolved in `audit-resolution.md`; `cn_results_contract_errors()` now verifies the rendered text so `--lang cn` / `both` alone is not a warning |
| TR-16 | medium | joinpoint was requested with fewer than 6 cycles, so no breakpoint was ever attempted | `audit-findings.md` MINOR 2 -- SKILL.md and the CLI USAGE both say ">=4 cycles", but `kmax_feasible = floor((n-4)/2)` means 0 breakpoints below 6 (verified there at n = 4 and n = 5). `troubleshooting.md` states the >=6 floor correctly; the other two do not |

## Reading `qc/<prefix>_qc.md`

- `[pass]` / `[TRIGGERED]` marks whether the rule fired on this run. A rule whose inputs did
  not exist this run (no joinpoint, no `--strata-var`, ...) says "Not evaluated" and is
  reported as `[pass]`, so the file always has exactly 16 rows.
- A triggered row is followed by a **What to do** line and, where the rule compared numbers,
  an **Observed ... against a threshold of ...** line.
- `qc/<prefix>_qc.csv` carries the same information as
  `id,severity,triggered,blocking,metric,threshold,message,suggested_action` for a pipeline
  that wants to gate on it programmatically.

## What the rules deliberately do NOT do

- They do not re-derive any estimate. Every rule reads objects the run already computed.
- They do not check anything about the *substance* of the trend (whether the direction is
  plausible, whether the outcome is a sensible one to trend). That is the analyst's job.
- They do not cover the aggregate-only (e-Stat / NHNS) path described in SKILL.md, because
  that path is driven by calling `run_joinpoint()` from a hand-written script rather than
  through `run_trend.R`; `run_qc()` can be called on such a script's objects directly if
  wanted, but no CLI wires it up.
