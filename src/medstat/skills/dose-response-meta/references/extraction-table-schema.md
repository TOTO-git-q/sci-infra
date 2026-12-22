# Extraction table schema

The module's input is **an aggregate extraction table** - one row per study per dose group,
never individual-participant data. This is the same shape as `dosresmeta`'s own bundled example
datasets (`alcohol_crc`, `coffee_mort`, `ari`, ...); the module was validated end to end against
those (see `tests/run_smoke_test.R`).

## Canonical columns (`P2-dose-response-meta.md` sec 7.2)

| Column | Required | Binary (`--outcome-type binary`) | Continuous (`--outcome-type continuous`) |
|---|---|---|---|
| `study_id` | yes | study identifier (`dosresmeta`'s `id`) | same |
| `author` / `year` | recommended | display only (forest labels) | same |
| `dose` | yes | numeric dose assigned to this group | same |
| `dose_label` | recommended | original interval text (`"2.5-9.3"`, `"<22"`) for manual re-check and the dose-assignment sensitivity table | same |
| `type` | yes | `cc` \| `ir` \| `ci`, **per row** (see below) | not used |
| `cases` | yes | event count in this dose group | not used |
| `n` | yes | see the `type`-dependent meaning below | group N |
| `rr` | yes | reported RR/OR/HR (referent row = 1) | not used |
| `ci_low` / `ci_high` | yes | reported 95% CI (referent row = 1, 1) | not used |
| `y` | yes for continuous | not used | group mean (or mean change), referent row typically nonzero |
| `sd` | yes for continuous | not used | group SD |
| `adjustment` | recommended | which confounders this RR/OR/HR adjusted for | same |
| subgroup covariates | optional | e.g. `area`, `sex`, `design` - study-level columns for `--subgroups` | same |

`logrr` and `se` are **derived by the engine** from `rr`/`ci_low`/`ci_high`
(`derive_logrr_se()` in `scripts/drmeta_core.R`) - never hand-filled. This is deliberate (P2 sec
7.2, MUST #14): natural-vs-common log and 1.96-vs-1.959964 are the two most common silent-error
sources in a hand-built extraction table, and the module refuses to trust a user-supplied `se`.

## `type` (binary branch only) - what `cases`/`n` mean

| `type` | Design | `cases` | `n` |
|---|---|---|---|
| `cc` | case-control | cases in this dose group | cases + controls in this dose group |
| `ir` | incidence rate | events in this dose group | **person-time**, not headcount |
| `ci` | cumulative incidence | events in this dose group | total people in this dose group |

`type` is a **per-row** column, not a global run setting - a single meta-analysis can (and often
does) mix `ir` and `ci` studies (`dosresmeta`'s own `coffee_mort` does). This is exactly why the
knot-placement default is "pooled, unweighted dose-group rows" rather than weighting by `n`: `n`'s
units differ across `type` (person-time vs headcount), so an `n`-weighted knot placement would be
comparing incomparable quantities (P2 sec 5.2, NEVER #18).

## Referent row (every study needs **exactly one**)

A referent row has `rr = ci_low = ci_high = 1` (or, equivalently, a supplied `se` of `0`/`NA` -
the module treats these as identical, per P2 sec 7.4's own numerical check that they give the
same fit). `identify_referent_rows()` hard-errors (`MS_INVALID_REFERENT`) if a study has zero or
more than one such row.

**The referent dose is not always the lowest dose in the study.** `dosresmeta`'s `coffee_mort`
has three studies where it is not (ids 6, 7, 16 - the referent is 2.0 cups/day while the lowest
reported group is 0.495). The engine flags this (DR-05, non-blocking) rather than assuming
"referent = minimum": `center=TRUE` (hardcoded, never exposed as a CLI option) centers each
study on its *own referent row*, and that is what "correct centering" means here, not "subtract
the minimum" (P2 sec 4.3's landmine B - the two give point estimates differing by several percent
with no warning if done wrong).

## Dose assignment for open-ended categories

Closed intervals (`"2.5-9.3"`) take the midpoint - the standard convention (Orsini et al. 2012,
PMID 22135359). Open-ended categories have no universal rule; this module's default (`DR-11`):

- Highest open group (`">9.3"`, `"≥ 30"`): lower bound x `--open-highest-multiplier`
  (default 1.2).
- Lowest open group (`"<22"`): upper bound x `--open-lowest-multiplier` (default 0.5, equivalent
  to a 0 lower bound and a midpoint).

When `dose_label` is supplied, the engine automatically re-derives dose under multipliers
1.1/1.2/1.5 for the highest open category and reports the linear trend under each
(`tables/*_dose_assignment_sensitivity.*`) - this is the one place in the module where the
extraction step's own subjectivity gets quantified rather than hidden.

## Continuous (mean-difference) branch

Used for RCT/2-arm evidence (Crippa & Orsini 2016, PMID 27485429 - `covariance="md"` internally).
`y`/`sd`/`n` per dose group; the referent row's `y` is usually **not** zero (e.g. `dosresmeta`'s
own `ari` example: dose=0 has `y=5.30`, not `y=0` - `covar.smd()` centers internally). Standard
outputs for this branch are the maximum predicted effect and the dose achieving 80% of it (ED80),
in place of a "nadir."

## What the module will refuse to run on

- Missing any required column for the declared `--outcome-type` -> `MS_MISSING_COLUMN`.
- A `type` value outside `{cc, ir, ci}` (binary branch) -> `MS_INVALID_INPUT`.
- A study with 0 or >=2 referent rows -> `MS_INVALID_REFERENT`.
- A study with fewer than 2 dose rows (no contrast possible) -> `MS_INVALID_INPUT`.
- No `--ref-dose` given -> `MS_MISSING_REF_DOSE` (there is no default; P2 sec 4.2's own finding is
  that the reference dose is not a cosmetic choice - it reshuffles every confidence interval on
  the curve, even though it never changes the curve's shape).
- `--proc 2stage` forced but one or more studies have fewer non-referent dose groups than the
  requested spline has design-matrix columns (a two-stage fit cannot estimate that many terms from
  too few contrasts), or a `--subgroups` variable's level count times the spline's term count
  exceeds the number of studies available -> `MS_INSUFFICIENT_STUDIES` (reachable from
  `resolve_proc()` and `subgroup_metareg()`; the message names the studies/parameter count and
  points at `--proc auto`, fewer knots, or dropping the subgroup, whichever applies).
