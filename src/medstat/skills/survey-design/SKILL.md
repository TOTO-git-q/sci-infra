---
name: survey-design
description: >
  Construct and audit NHANES-style complex-sampling survey designs (svydesign / svyimputationList)
  and produce a design "health check" report before any downstream weighted analysis. Use this
  whenever data carries sampling weights, strata, and primary sampling units (PSU) that need
  svydesign()/subset()/svyglm() handling - NHANES, KNHANES, or any multistage stratified-cluster
  survey with masked variance units (SDMVSTRA/SDMVPSU or equivalents). Also use it whenever
  someone is about to filter or complete.cases() a data.frame before building svydesign() on the
  filtered rows, is pooling multiple 2-year NHANES cycles (including the 2017-March 2020
  pre-pandemic file), is unsure which WT* weight variable to use, is about to subset() a design
  and is not sure whether a stratum just lost its only PSU, or is combining multiple imputation
  with a complex survey design. Covers: 复杂抽样设计, NHANES权重, 调查权重, svydesign, 分层多阶段抽样,
  SDMVSTRA, SDMVPSU, lonely PSU, 孤立PSU, 周期合并, 2017-March2020特殊周期, 设计自由度, subset vs
  filter, 多重插补, MIcombine, weight_advisor, 最小公分母权重规则, degrees of freedom PSU strata.
  Produces the reusable design object (.rds), a PASS/WARN/FAIL design audit (md + json), a lonely-
  PSU sensitivity table when triggered, a Methods-section draft with the numbers filled in, and an
  SD-01..SD-21 QC guardrail report covering the silent-failure modes the audit fields have no
  verdict for.
license: MIT
---

# Complex-survey design, audited before you trust it

Every NHANES-style analysis starts with the same silent-failure trap: build `svydesign()` once,
reuse it everywhere, and trust that it is right. It usually is not checked. A weight column
picked for the wrong subsample, a subgroup reached by filtering the data.frame first instead of
`subset()`-ing the design, a pooled 2015-2016 + 2017-March2020 file left at raw per-cycle
weights, a stratum quietly reduced to one PSU by a domain restriction - none of these throw an
error. They just change the standard errors, sometimes by a factor of three, with no NA and no
warning in the output.

This skill does not re-implement the `survey` package (it is already complete). It builds the
design the way NCHS's own analytic guidelines require - full data first, every subgroup reached
through `subset()` - and then runs the health check nobody automates by hand: weight-variable
sanity, cycle-merge coefficients, design degrees of freedom recomputed per domain, and a full
sensitivity table the moment a lonely PSU shows up.

Method basis: *NHANES Analytic Guidelines, 2011-2014 and 2015-2016* (NCHS, 2018); Akinbami et
al., *NHANES 2017-March 2020 Prepandemic File: Sample Design, Estimation, and Analytic
Guidelines*, Vital Health Stat 2(190), 2022 (PMID 35593699); `survey` 4.5 (Lumley) and `mitools`
2.4 documented behavior, all verified against source in
`research/phase2/P0-survey-design.md`.

## The one thing to internalise

**A domain is reached by `subset(design, ...)` on the full design, never by filtering the
data.frame and rebuilding `svydesign()` on the filtered rows.** In common subgroups the two give
identical numbers, which is exactly what makes this trap dangerous: the code looks correct in
review and on the subgroup you happened to test, then a rarer subgroup that empties one stratum
down to a single PSU makes the two diverge by 38%-56% in standard error, silently. This skill's
CLI has no argument that filters the data.frame first - `build_design()` only ever takes the
complete data, and `--domain`/`--complete-vars` route through `safe_domain()`, i.e. `subset()`,
with no other path.

## Workflow

### Step 1 - Decide the weight before deciding anything else

The weight variable is picked by NCHS's least-common-denominator rule: whichever analysis
variable has the fewest non-missing responses decides which weight the whole analysis uses (an
interview-only variable uses `WTINT*`; anything touching a MEC exam variable forces `WTMEC*`;
fasting/OGTT/dietary/phlebotomy subsamples each have their own). Guessing wrong does not error -
it silently biases the implied population total by 20%-80%. If in doubt, run

```bash
Rscript scripts/run_survey_audit.R --data cohort.csv --weights WTMEC2YR \
  --svy-strata SDMVSTRA --svy-psu SDMVPSU --advise-weight-vars bmi,ldl,fasting_glucose \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="survey-design", args={"data": "cohort.csv", "weights": "WTMEC2YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "advise-weight-vars": "bmi,ldl,fasting_glucose", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

and check the `weight_lcd_crosscheck` field in the audit report (it feeds into the PASS/WARN/FAIL
headline, not just an aside) - it WARNs when your `--weights` choice does not match the
empirically tightest-covering weight, and FAILs when two of your variables come from
non-overlapping subsamples that cannot share one weight at all. The `weight_advisor_detail`
section underneath it has the full per-variable table.

### Step 2 - Run the engine

```bash
Rscript scripts/run_survey_audit.R --data nhanes_2015_2018.csv --weights WTMEC2YR \
  --svy-strata SDMVSTRA --svy-psu SDMVPSU --cycle-var cycle \
  --domain "age>=18 & sex=='F'" --known-pop-total 245000000 --outdir out/
```

`Rscript scripts/run_survey_audit.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--weights` / `--svy-strata` / `--svy-psu` | always; the four design elements (weight, strata, PSU, nest) are audited individually and any missing one degrades `design_df` to a row-count, flagged, not silently accepted |
| `--no-nest --nest-reason TEXT` | you have a specific, documented reason `nest=FALSE` is correct here (NHANES data almost never does) |
| `--cycle-var NAME` | rows come from more than one NHANES 2-year cycle; triggers automatic 1/N (or 3.2/5.2 for the 2017-March 2020 file) merge-coefficient computation - there is no argument that lets you supply a coefficient by hand |
| `--cycle-weight-map CODE=SPAN;...` | a cycle code the engine cannot auto-resolve (1999-2000, 2001-2002) |
| `--domain EXPR` / `--complete-vars a,b,c` | any subgroup or complete-case set; always reached via `subset()`, never by filtering |
| `--domain-label TEXT` / `--var-labels a=Label;b=Label2` | plain-language wording for the drafted Methods domain sentence; without `--domain-label`, `--complete-vars` auto-drafts from `--var-labels` (or humanized column names), and a bare `--domain EXPR` drafts as "the analytic subgroup" plus a TODO marker rather than printing the R expression |
| `--mi-object PATH` | data is a list of multiply-imputed data.frames or an `mitools::imputationList`; mutually exclusive with `--data` because the design must be built inside each imputed set |
| `--known-pop-total N` | sanity-checks the implied population total against a known figure - more sensitive to a wrong weight than any point estimate looking "reasonable" |
| `--advise-weight-vars a,b,c` | cross-checks `--weights` against the least-common-denominator rule |
| `--lang en\|cn\|both` | language of the drafted Methods snippet (default en) |

Read `out/<prefix>_design_audit.md` first - it opens with a one-line PASS/WARN/FAIL summary, not
a wall of fields you have to read in full to judge whether the design is usable.

### Step 3 - What to do with the design object

`<prefix>_design.rds` is the reusable `svydesign`/`svyimputationList` object - the one you just
audited, with the domain already applied if you passed `--domain`/`--complete-vars`. **No
downstream medstat module has a `--design`/`.rds` input flag.** `rcs-analysis`, `baseline-table`
and `assoc-workflow` each re-declare their own `--weights`/`--svy-strata`/`--svy-psu` triple and
rebuild `svydesign()` from the raw CSV a second time when you invoke them - that is expected, not
a mistake to avoid, so just re-supply the same weight/strata/PSU column names you audited here.
The `.rds` is for **your own R code**: when you are working outside this suite's CLIs,
`readRDS()` it and call `svyglm()`/`svycoxph()` on it directly rather than reconstructing
`svydesign()` yourself, so the audit trail (`ms_provenance`, `ms_cycle_info`, ... attributes)
survives and you do not reopen the filter-first trap this skill exists to close.

### Step 4 - Read the lonely-PSU sensitivity table if one was written

`<prefix>_lonely_psu_sensitivity.csv` only appears when `audit_design()` actually finds a
stratum reduced to one PSU. When it does, standard errors across the five documented
`survey.lonely.psu` settings can differ meaningfully on the same data - the drafted Methods
snippet's own quoted ratio (see `_methods_snippet.md`) is computed on `svytotal(~1)`, a
design-only probe with no analysis variable, and is typically MORE volatile than a real
analysis variable's SE spread (see `references/nchs-rules-cheatsheet.md` Sec 5 for a real-
variable worked example, roughly 3x). Report the spread, not one row, and do not cite the
drafted ratio as if it described your own outcome variable's precision - re-run the sensitivity
check (or eyeball `svymean()` under each setting) on the actual analysis variable if you need
that specific number.

## What gets produced

| File | Contents |
|---|---|
| `<prefix>_design.rds` | the audited `svydesign`/`svyimputationList` object, ready for `readRDS()` and direct use by downstream modeling |
| `<prefix>_design_audit.md` | the design health check: PASS/WARN/FAIL per field, human-readable |
| `<prefix>_design_audit.json` | the same report, machine-readable (needs `jsonlite`) |
| `<prefix>_lonely_psu_sensitivity.csv` | only written when a lonely PSU is detected: 5 `lonely.psu` values x 2 `adjust.domain.lonely` settings, SE for each |
| `<prefix>_methods_snippet.md` | Methods-section draft, numbers filled in from the audited design |
| `<prefix>_weight_advisor.csv` / `_weight_advisor_backtest.csv` | only written with `--advise-weight-vars`: per-variable weight coverage and the recommended weight's back-check against every other variable |
| `<prefix>_qc.md` / `<prefix>_qc.csv` | the SD-01..SD-21 guardrail report (see below) |

## The QC guardrails (SD-01 .. SD-21)

The design audit tells you whether the design's own fields look right. The guardrail report
covers what that audit has no field for: the documented defects that survive in this
module's known-limitations list, the blockers that were fixed *inside generated text* and
had only a test standing behind them, and the Hard rules that describe how the design object
must be **used** rather than how it was built. Read `out/<prefix>_qc.md` after the audit
report; `<prefix>_qc.csv` is the same content in `code, title, status, severity, message,
action, source` columns for a pipeline that wants to gate on it.

Nothing in this family blocks or withholds output -- the inputs this CLI refuses were
already refused with a typed `MS_*` error before any file was written. A `fail` row is a
finding to resolve or disclose, and every row carries the `source` that put the rule there
(a Hard rule below, a reproduced finding in `tests/audit-findings.md`, or an NCHS analytic
guideline as recorded in `references/nchs-rules-cheatsheet.md`). The full table, including
which rules fire on an ordinary run and why that is intended, is in
`references/qc-rules.md`.

Two rules fire on a plain run by design:

- **SD-03** whenever `--advise-weight-vars` is omitted -- nothing then checked your weight
  against the least-common-denominator rule, and picking wrong does not error.
- **SD-06** on any extract that still carries its other `WT*` columns, because the automatic
  DEFF candidate scan only excludes the weight currently in use. `--deff-vars a,b` clears it.

## When this is the wrong tool

- **Data with no sampling weight / strata / PSU at all** - this is a simple random sample or a
  convenience sample; `svydesign()` has nothing to buy you. Analyze it directly.
- **You already have a trusted `svydesign()` object and just want to fit a model on it** - use it
  directly with `svyglm()`/`svycoxph()`/etc.; this skill's value is in *constructing and auditing*
  the design, not in wrapping every downstream model call.
- **e-Stat / 国民健康・栄養調査 public tables** - e-Stat's public portal releases aggregated
  cross-tabulations, not individual-level microdata with strata/PSU variables; there is nothing
  for `subset()`/`svydesign()` to act on. If you have obtained オーダーメード集計 or オンサイト
  microdata that retains stratification/unit-area identifiers, the general principles (Sec 1/2/4
  of `research/phase2/P0-survey-design.md`) transfer, but the NHANES-specific numeric rules
  (cycle spans, 3.2/5.2, WT* naming) do not - re-derive them from the relevant 厚生労働省/総務省
  sampling documentation first.
- **Effect estimation, Table 1, or dose-response curves** - this module stops at "here is an
  audited design object." Fitting `svyglm()`/`svycoxph()`, building a Table 1, or splining a
  continuous exposure are downstream steps for other skills - `rcs-analysis`, `assoc-workflow`
  and `baseline-table` each take the same `--weights`/`--svy-strata`/`--svy-psu` triple and
  rebuild the design themselves rather than reading the `.rds` this skill writes (see Step 3).

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Which weight/cycle-merge/lonely-PSU/df rule applies, one page | `references/nchs-rules-cheatsheet.md` |
| Writing or checking Methods-section wording by hand | `references/reporting-templates.md` |
| Something errored, or a report field looks wrong | `references/troubleshooting.md` |
| A row in `<prefix>_qc.md` fired and you want its full rationale and source | `references/qc-rules.md` |

## Hard rules

These exist because each corresponds to a real, quantified failure mode in
`research/phase2/P0-survey-design.md`.

- Never build `svydesign()` on a data.frame that has already been filtered/`complete.cases()`'d;
  build it on the full data and reach any domain via `subset()` (`safe_domain()` in this skill).
- Never reuse the full-sample design degrees of freedom for a subgroup; recompute `degf()` on the
  actual domain every time.
- Never average or divide raw per-cycle weights by hand when pooling NHANES cycles; use
  `--cycle-var` (or `--cycle-weight-map` for the two cycles NCHS does not auto-resolve) so the
  1/N or 3.2/5.2 coefficient is computed, not typed.
- Never analyze the 2019-March 2020 component of the pre-pandemic file as a standalone cycle, or
  compare it against 2017-2018 as a trend point; the engine refuses this at construction time
  (`MS_CYCLE_FORBIDDEN_SPLIT`), not just in the audit report.
- Never silently pick one `survey.lonely.psu` setting when a domain empties a stratum to one PSU;
  report the full five-value (times `adjust.domain.lonely`) sensitivity table.
- Never build a multiply-imputed design outside each imputed data.frame (average/stack the
  imputations first, or run `MIcombine()` on unweighted models); `--mi-object` is the only entry
  point and it is mutually exclusive with `--data`.
- Never compare `svyglm`/`svycoxph` models by AIC/BIC/plain `logLik`, or test significance on
  survey data with plain `chisq.test()`/`t.test()`; `survey` does not define real likelihoods for
  these fits (see `references/nchs-rules-cheatsheet.md` Sec 8).
- Never report a weighted population total (`svytotal`) as a sample size "n="; the audit report's
  `n_unweighted` field is the one to cite.
- The drafted `_methods_snippet.md` only ever states design elements this design actually has
  (weight, and strata/PSU only if supplied); internal QC diagnostics (implied-population-total
  sanity check, `weight_advisor()` cross-check) are printed under a separate "Design QC notes"
  heading, never inside "## Methods" - do not paste that section into a manuscript.
- The CLI rejects an all-zero, all-NA, non-numeric, or any-negative weight column, an empty
  domain (0 rows), an unrecognized/misspelled flag, and a `--cycle-weight-map` entry that tries
  to split 1999-2000/2001-2002 into two 2-year spans - all with a named `MS_*` error, not a
  silent no-op or a misleadingly-PASS report.

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the scope-boundary sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in this module's adversarial audit records (`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite acceptance record (`acceptance/reports/survey-design-acceptance.md`) -- consult those before extending scope rather than assuming an absent feature is an oversight.

Eight of the MINOR findings in `tests/audit-findings.md` (m1, m5, m7, m8, m9, m10, m12, m13) are still live in the engine but no longer silent: each now has a QC rule that names it at runtime (`references/qc-rules.md` maps rule to finding). A guardrail that reports a defect is not the same as a fix -- treat a fired rule as the finding it cites, not as a rule to tune away.

