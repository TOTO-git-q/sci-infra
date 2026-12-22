# QC guardrail rules (SD-01 .. SD-21)

Implemented in `scripts/survey_qc.R:sd_run_qc()`, evaluated on every run of
`scripts/run_survey_audit.R`, and written to `<prefix>_qc.md` (human) and
`<prefix>_qc.csv` (machine, same columns).

**Admission rule.** Every rule below points at a document that already proves the defect
it guards against: a Hard rule in `SKILL.md`, a reproduced finding in
`tests/audit-findings.md`, its disposition in `tests/audit-resolution.md`, or an NCHS
analytic-guideline rule as recorded in `references/nchs-rules-cheatsheet.md`. There are no
rules here invented from "that seems like a good idea"; the rule count is set by the number
of distinct sources, not by a target. The `source` column travels with every row of the CSV
so the provenance cannot be lost downstream.

## What this family is *not*

It is not a second copy of the design audit. `<prefix>_design_audit.md` already gives a
PASS/WARN/FAIL verdict per design field (weight variable, cycle combination, df, lonely PSU,
nesting, DEFF, provenance, MI order). This family covers the places where that report has
**no** verdict:

- the eight MINOR findings in `tests/audit-findings.md` (m1, m5, m7, m8, m9, m10, m12, m13)
  that were reproduced but never dispositioned in `tests/audit-resolution.md`, and so are
  still live with no runtime guard;
- the blockers/majors that were fixed **inside generated text**, where the only thing
  standing between a regression and a submitted manuscript was a smoke-test assertion;
- the cross-cutting Hard rules that describe how the design object must be *used*, which no
  single audit field can express.

## Severity and status

| Column | Values | Meaning |
|---|---|---|
| `status` | `pass` / `fail` / `not applicable` | `fail` means the rule fired on this run |
| `severity` | `critical` / `warning` / `info` | how much a fired rule should worry you |

**Nothing here blocks or withholds output.** The inputs this module refuses were already
refused upstream with a typed error (`MS_INVALID_WEIGHT`, `MS_EMPTY_DOMAIN`,
`MS_UNKNOWN_ARGUMENT`, `MS_CYCLE_FORBIDDEN_SPLIT`, `MS_CYCLE_WEIGHT_MAP_FORBIDDEN`,
`MS_MISSING_COLUMNS`). What lands in the QC report is the record of what a completed run
actually passed, so "the audit said PASS" is never ambiguous about which checks that covers.

## The table

| ID | Severity | Fires when | Source |
|---|---|---|---|
| SD-01 | critical | a domain was requested but the design is not a `subset()` of the full design -- checked both by the `ms_provenance` stamp **and** by whether each retained stratum still carries the FULL design's per-stratum `fpc$sampsize`, which a filter-then-rebuild design does not | SKILL.md Hard rule 1 + "The one thing to internalise"; cheatsheet Sec 6 (SE off by 38-56%); audit-findings.md M6 mutation F -- collapsing `safe_domain()` to the anti-pattern left all 44 prior smoke checks green, because the stamp is self-issued |
| SD-02 | critical | the reported design df is not the domain's own recomputed `degf()`, or is the full-sample df carried into a subgroup | SKILL.md Hard rule 2; cheatsheet Sec 4 (df = domain PSU count - domain strata count; NCHS Data Presentation Standards flag df < 8, which this rule also reports); audit-findings.md M6 blind spot D |
| SD-03 | warning | `--advise-weight-vars` was not supplied (nothing checked the weight against the least-common-denominator rule), or the `weight_lcd_crosscheck` field came back WARN/FAIL | NHANES Analytic Guidelines LCD rule (cheatsheet Sec 1: the wrong weight moves the implied population by -23% to -78%); SKILL.md Step 1; audit-findings.md B1 |
| SD-04 | critical | `--advise-weight-vars` was supplied but `weight_advisor()` produced nothing -- a named column does not exist, so the requested cross-check silently did not happen | audit-findings.md m7: the failure reached stdout only; no report section, no CSV, and the run still read PASS |
| SD-05 | warning | the recommended weight is a column the candidate scan could not classify as any NCHS weight component | audit-findings.md m9: the `^wt[a-z0-9_]*$` candidate regex enrolled a body-weight column named `wt`, which tied on `n_positive`, won `which.min`, and was recommended with `status = PASS` |
| SD-06 | warning | the DEFF table contains a `wt`-named column, or a variable that produced no DEFF at all (constant within the design/domain) | audit-findings.md m1: a real run's first DEFF row was `WTINT2YR`; only the weight actually in use, plus strata and PSU, are excluded from the automatic candidate scan |
| SD-07 | warning | a pooled cycle code is not a documented NHANES release cycle | audit-findings.md m10: the code regex accepts any consecutive year pair, so `2016-2017` / `2018-2019` silently receive `span = 2` |
| SD-08 | warning | a multiply-imputed domain keeps a different number of rows in different imputations | audit-findings.md m12: survey's own "subset differed between imputations" warning (observed keep = 549/557/545/537) reached stderr only, with no field in `audit$checks` and nothing in the JSON; cheatsheet Sec 7 |
| SD-09 | warning | `--known-pop-total` is zero or negative | audit-findings.md m13: `-245000000` was accepted and reported as a `-111.93%` difference instead of a parameter error |
| SD-10 | warning | `--prefix` contains a path separator or `..`, so artefacts land outside `--outdir` | audit-findings.md m5: `--prefix ../x` wrote four artefacts outside `--outdir` while the closing line reported "Wrote 0 file(s)" |
| SD-11 | critical | a lonely PSU exists but the sensitivity evidence is incomplete (fewer than 5 `survey.lonely.psu` values x 2 `adjust.domain.lonely` settings, or the CSV was not written) | SKILL.md Hard rule 5; cheatsheet Sec 5 |
| SD-12 | critical | the drafted lonely-PSU sentence quotes an SE ratio without naming it as the `svytotal(~1)` population-total probe | audit-findings.md M4 / audit-resolution.md Major 7: the drafted ratio measured 5.42x-14.46x across seeds, against 1.27x-1.44x for `svymean(~bmi)` on the identical design -- the ~3x figure the three reference documents quote describes the latter |
| SD-13 | critical | the Methods draft claims a stratified, multistage design when `--svy-strata` and/or `--svy-psu` was not supplied | acceptance report GAP-1 / audit-resolution.md Blocker 1; SKILL.md Hard rule 9 |
| SD-14 | warning | a raw code literal (`complete.cases(...)`, or the `--domain` expression itself) appears in the Methods prose outside an editorial TODO comment | acceptance report GAP-2 / audit-resolution.md Major 1. Note this also fires when `--domain-label` is *given* the R expression by hand: the GAP-2 fix only governs the auto-drafted label, so the guardrail is the only thing that notices |
| SD-15 | warning | `weight_advisor()` or the implied-population-total sanity check appears inside the Methods section instead of under "Design QC notes" | acceptance report GAP-3 / audit-resolution.md Major 2; SKILL.md Hard rule 9 |
| SD-16 | critical | the draft attributes a weight column to NHANES when its name matches none of the seven NCHS prefixes (WTINT/WTMEC/WTSAF/WTSOG/WTDRD1/WTDR2D/WTPH) | audit-findings.md M8 / audit-resolution.md Major 11: KNHANES `wt_tot` / `wt_itvex` drafted as "the NHANES sampling weight" |
| SD-17 | warning | `--lang cn` drafted the Chinese paragraphs only | audit-findings.md m8: the Chinese paragraph set never implemented the English draft's closing weighting-disclosure paragraph. audit-resolution.md Major 7 records the probe-naming fix "both EN and CN"; the Chinese lonely-PSU sentence does not carry it. `--lang both` clears the rule |
| SD-18 | critical | an "n = ... participants" figure in the draft is not the audit's `n_unweighted` | SKILL.md Hard rule 8; cheatsheet Sec 8 |
| SD-19 | warning | `nest = FALSE` was used without a recorded reason. When a reason *is* recorded the rule passes but still states that `audit_design()`'s `nest_check` cannot corroborate it | cheatsheet Sec 3 (SDMVPSU codes are reused across strata); audit-findings.md m11: `svydesign(nest=FALSE)` fails at construction when codes are reused, so `nest_check`'s FAIL branch is unreachable through this CLI and its PASS proves nothing |
| SD-20 | warning | the saved design object is missing the attributes downstream needs (`ms_provenance`, `ms_weight_var`, `ms_svy_nest`, `ms_lonely_psu_default`) | SKILL.md Step 3: downstream modules `readRDS()` this object; rebuilding `svydesign()` loses the audit trail and reopens the filter-first trap |
| SD-21 | info | never -- a standing advisory carried into whichever module consumes the design object: no AIC/BIC/`logLik` comparison of `svyglm`/`svycoxph` fits, no plain `chisq.test()`/`t.test()`, never `svytotal()` as an "n=", never hand-divided per-cycle weights, never a 2017-2018 vs 2019-March 2020 trend | SKILL.md Hard rule 7; cheatsheet Sec 8 NEVER list |

## Rules that fire on an ordinary run, and why that is intended

- **SD-03** fires whenever `--advise-weight-vars` is omitted. Choosing the weight is Step 1
  of this skill's own workflow, and a wrong weight does not error -- it moves the implied
  population total by tens of percent. "Nobody checked" is a finding, not a clean bill.
- **SD-06** fires on any NHANES extract that still carries its other `WT*` columns, because
  the automatic DEFF candidate scan only excludes the weight currently in use. Pass
  `--deff-vars` with the variables you actually want a design effect for and it clears.

## Reading the report

`<prefix>_qc.md` opens with the count of rules checked / flagged / not applicable, then one
row per rule sorted by severity, then a second table mapping every rule to its source.
`<prefix>_qc.csv` carries the same seven columns (`code, title, status, severity, message,
action, source`) for a pipeline that wants to gate on it programmatically -- e.g.
`subset(read.csv("survey_qc.csv"), status == "fail" & severity == "critical")`.

## Regression coverage

`tests/run_smoke_test.R` section 20 exercises the family end to end (artefacts written, rule
inventory complete, every rule's `source` non-empty, and the SD-04/05/07/08/09/14/17/19
triggers reached through the real CLI on purpose-built inputs). Section 21 calls
`sd_run_qc()` directly on a clean context assembled from the shared library's own
`build_design()` / `safe_domain()` / `audit_design()` / `weight_advisor()` and asserts that
context triggers nothing, then perturbs it once per rule and asserts exactly that rule
flips. SD-01's perturbation is the mutation `audit-findings.md` M6 documents -- filter the
data.frame, rebuild `svydesign()`, and copy the `ms_*` attributes across so the provenance
stamp still reads `subset_of_full` -- which SD-01 catches on the `fpc` evidence the stamp
cannot fake.
