# QC guardrail rules (BT-01 .. BT-23)

Implemented in `scripts/baseline_qc.R:run_bt_qc()`, written by
`scripts/run_table1.R` to `<prefix>_qc.md` (report) and `<prefix>_qc.csv`
(`id,severity,triggered,blocking,message` -- the same core schema the sibling
QC engines emit, e.g. `assoc-workflow`'s `assoc_qc.R`).

**Every rule below has a named source.** Nothing here is a house-style
invention: each row cites either one of this module's own `SKILL.md` hard
rules / scope boundaries, a documented reviewer error from
`research/phase2/P0-baseline-table.md` section 6 (each of which carries its
own literature citation), a MUST/NEVER from that report's section 8.3, a
defect from this module's own audit records that is **still open**, or the
suite-level acceptance findings in
`acceptance/reports/baseline-table-acceptance.md` / `SUITE.md` section 4.6.
The rule count is set by the number of sources, not padded to a round number.

## The blocking decision (read this before asking why nothing blocks)

`.BT_BLOCKING_IDS` is `character(0)`: **no BT rule withholds output**, and the
`blocking` column is present for cross-module schema parity and is always
`FALSE`.

That is a deliberate difference from `assoc-workflow`'s `.AW_BLOCKING_IDS`,
not an oversight. `assoc-workflow` has a `draft/` directory it can withhold
and a `--force` flag to override the withholding; baseline-table has neither.
Its deliverable *is* the table, written into a flat output directory, and a
Table 1 that refuses to be written is not a safer Table 1 -- it is a caller
who runs the module a second time with the guardrail bypassed some other way.
So the report is advisory, every artifact is always produced, and the
`[qc]` console line names every triggered rule id so a triggered run cannot
be mistaken for a clean one. If a future revision wants blocking behaviour,
it is one vector plus a `--force` flag.

## The table

Severity follows the sibling convention: **high** = the number or the claim on
the page is wrong if this fires; **medium** = the table is defensible but
something has to be stated, checked, or re-run before submission; **low** =
an assumption or an override worth recording.

| ID | Severity | Triggers when | Source |
|---|---|---|---|
| BT-01 | high | `--rct` was given but a P (or adjusted-P) column still reached the rendered table | SKILL.md hard rule 1; P0 sec 6 #1 and sec 8.3 MUST/NEVER. CONSORT 2010 Item 15 calls baseline testing in a randomized trial "superfluous and can mislead"; Assmann et al. Lancet 2000 (PMID 10744093); the Table 1 Fallacy audit of 765 oncology phase III RCTs, 25% of which still did it (Eur J Cancer 2023, PMID 37827064). Invariant guard: the engine suppresses the column, this verifies the suppression survived into the file. |
| BT-02 | high | a continuous variable summarised as mean (SD) was tested with a rank-based test, or one summarised as median [Q1, Q3] was tested parametrically | SKILL.md hard rule 2; P0 sec 6 #3 (The Lancet, *Recommendations for accurate reporting in medical research statistics*, 2024, doi:10.1016/S0140-6736(24)00139-9) and sec 8.3 MUST; `method-notes.md` deviation 1 -- gtsummary's bare `add_p()` routes **every** continuous variable to `wilcox.test` regardless of distribution, which is the exact drift this module exists to prevent. |
| BT-03 | high | unweighted path: a contingency table whose smallest expected cell count is below 5 was tested with the chi-squared test instead of Fisher's exact; OR (either path) a tested variable returned no P value because its test errored (B3: r x c Fisher FEXACT workspace failure; the cell is marked NC) | P0 sec 6 #5 (chi-square's asymptotics fail there; Petrie & Sabin decision tree) and sec 8.3 MUST; SKILL.md's chi-square/Fisher decision tree. |
| BT-04 | medium | survey path: a table whose smallest **unweighted** expected cell count is below 5 was tested with the Rao-Scott F, because no design-based exact test exists | SKILL.md "Complex survey data", closing paragraph ("There is no design-based Fisher's exact equivalent ... the caveat is not lost, only inapplicable"); `method-notes.md`'s test-map row `fisher_exact` -> survey; P0 sec 1.3. |
| BT-05 | medium | a variable summarised as CONTINUOUS holds only 3-5 distinct whole-number values and is not in `--factor-vars` | SKILL.md Step 1 bullet 1 and hard rule 3; P0 sec 8.3 NEVER ("do not guess a variable's type from `unique_count <= 5`"). `var_typing.R` only infers `binary` from *exactly two* distinct values, so a 1-4 stage code really is silently continuous. Auto-converting is forbidden by the same rule, so warning is the only correct treatment. |
| BT-06 | medium | a variable routed to mean (SD) on `|skewness| <= 1` has a Shapiro-Wilk P below 0.05 | SKILL.md hard rule 4; P0 sec 1.2 and sec 8.3 NEVER (Shapiro/KS must not route normality at Table 1 sample sizes); `tests/audit-findings.md` M4 / `tests/audit-resolution.md` finding 10 -- carrying skewness/Filliben r/Shapiro P in the test log exists precisely because this is the question a reviewer asks. Firing is expected and correct, not a defect; the row is the prompt to have the numbers ready. |
| BT-07 | medium | `recommend_test()` chose a test gtsummary has no alias for (an ordered/trend test) and the engine fell back to chi-squared/Fisher | SKILL.md "When this is the wrong tool" bullet 3; P0 sec 1.3. Reachable only when an **ordered factor** reaches `build_table1()` -- `read.csv()` cannot produce one and `--factor-vars` forces unordered categorical -- so from the CLI this rule is an auditability record, in the sense `assoc-workflow`'s AW-15 is. |
| BT-08 | medium | analytic n >= 1000 and a variable pairs P < 0.001 with an absolute SMD below 0.1 (or with no SMD at all) | P0 sec 6 #2: at large n every variable reaches significance and the P value is as much a function of n as of the difference (Lin, Lucas & Shmueli, *Information Systems Research* 2013;24(4):906-917, doi:10.1287/isre.2013.0480); P0 sec 2.3 (why SMD rather than P after PS matching/weighting). |
| BT-09 | medium | 3 or more groups are compared with no `--p-adjust` | P0 sec 6 #4 (multiple group comparisons uncorrected, or corrected without the raw P alongside). A nudge, never an automatic change: the house rule keeps `--p-adjust` off by default and `add_q()` always adds the adjusted column beside the raw P rather than replacing it. |
| BT-10 | high | a survey table body cell contains a 7-or-more-digit grouped number (a weighted population total) while the footnote promises unweighted n | SKILL.md hard rule 7; P0 sec 3.1 and sec 8.3 MUST; blocker `tests/audit-findings.md` B1 and acceptance F-1/F-2 -- the exact defect where the cells and the footnote made contradictory claims and a reader could not tell which was lying. Safety net over the rendered file, not over the engine's intent. |
| BT-11 | medium | rows were excluded because the `--strata` value was missing | SKILL.md hard rule 6; P0 sec 3.3 (that report's own "most important correctness finding") and sec 6 #9; blocker `tests/audit-findings.md` B2 / `audit-resolution.md` finding 7; acceptance F-8 (the Methods draft's exclusion clause). Under a survey design the message also records that the design was built on the full frame and the domain reached with `safe_domain()`. |
| BT-12 | medium | the input carries an NHANES-shaped sampling-weight column but `--weights` was not given | P0 sec 6 #8 (unweighted descriptive statistics on complex-survey data, or weighting without declaring strata and PSU -- `analyze-stats/survey_weighted.md` "Common Reviewer Flags" #1-2) and sec 8.3 MUST. |
| BT-13 | medium | the SMD column is shown but the footnote omits the 0.1 threshold, its provenance, or (at 3+ groups) the statement that the SMD is the pairwise average | P0 sec 8.3 MUST, both SMD bullets; `method-notes.md` "SMD formulas" and sec 2.2 -- Normand et al. 2001 (PMID 11297888), Austin 2009 (doi:10.1002/sim.3697), and the Yang & Dalton generalized-SMD literature a reader may otherwise assume. |
| BT-14 | medium | the SMD column mixes a 3+-level categorical variable (multinomial SMD) with continuous/binary variables (Cohen-type SMD) under one 0.1 threshold | `tests/audit-findings.md` **m8, still open** -- `audit-resolution.md` closes findings 1-11 and m8 is not among them. That audit verified by hand that a 4-level `stage` SMD is `sqrt(T' ginv(S) T)` on the vector of proportion differences while `age`/`sex` use `(m1-m2)/sqrt((v1+v2)/2)`; the footnote says only "SMD = standardized mean difference". Also `method-notes.md`; P0 sec 2.1. |
| BT-15 | medium | `--dichotomize` collapsed one or more binary variables to a single displayed level | SKILL.md Step 1 bullet 4 ("picking which level to hide on data this tool has not seen is a real correctness risk, not a cosmetic default"); `.bt_pick_level()`'s own note; `troubleshooting.md` (the rule is *last level in factor/sorted-value order*, which is a mechanical choice, not a clinical one); the M1/F-5 history of the shown level being unrecorded anywhere. |
| BT-16 | medium | an analysis variable or the `--strata` column has no `--labels`/`--labels-file` entry, so its row/column is printed as the raw data column name | `SUITE.md` sec 4.6: the literature-anchored acceptance wave produced 14 FAILs across the suite and **every one of them was this class** (rfs, race_black, mean_age, n_unweighted, ...); acceptance F-4 (this module had no label mechanism at all until that wave); `audit-resolution.md` finding 4 (the `--labels` family that closed it). Deterministic by design: it states a fact about the run and leaves the judgement to the analyst, the same shape as `assoc-workflow`'s AW-06. |
| BT-17 | low | any between-group test or SMD is on the table | SKILL.md "When this is the wrong tool" bullets 2 and 4 -- the CLI exposes no `--paired`, so every comparison is between independent groups, and the SMD path assumes independent groups where a matched design needs a matching-aware variance; P0 sec 6 #6 (paired data analysed with independent-samples tests). Always fires when applicable, because the assumption is always being made and the module cannot detect pairing from the data. |
| BT-18 | medium | any analysis variable has missing values | P0 sec 6 #10 (a table whose missingness is invisible while the text claims a complete-case analysis) and sec 3.4. The point is the denominators: each variable's cells and its test rest on that variable's own non-missing subset. |
| BT-19 | medium | a variable is constant, or has no non-missing value at all | `tests/audit-findings.md` **m4, still open** -- an all-NA column renders `0 (NA%)` cells plus `FALSE`/`TRUE` levels invented by `read.csv()`'s typing of an empty column, which are not levels of anything; `troubleshooting.md` "Constant / near-constant columns" (a constant column is described but excluded from testing and SMD, deliberately). |
| BT-20 | medium | `--overall` was given and a `--strata` level is literally named `Overall` | `tests/audit-findings.md` **m2, still open**. `table1_to_display()` builds the header as `sprintf("Overall (N = %s)", bt$n_unweighted[["Overall"]])`; with a group of that name `[[` resolves to the group's own n and the per-group loop then overwrites the identically-named column, so the true overall column disappears from the rendered table while the tidy CSV keeps both. |
| BT-21 | low | `--overall` under a survey design | `tests/audit-findings.md` **m3, still open**; acceptance F-9 ("one header row, two N conventions"). The `unweighted ` qualifier is added inside the per-group loop only, so the Overall header reads plain `N = ...` although it is an unweighted count too. |
| BT-22 | low | `--rct` and `--no-smd` were both given | `tests/audit-findings.md` **m5, still open**. `--rct` forcing SMD on is documented; discarding an explicit contrary flag with no message is not. |
| BT-23 | high | a P cell renders as an exact zero (`0.000`, `.00`, ...) | SKILL.md hard rule 8 ("Never write `P = 0.000`; the shared renderer emits `< 0.001`/`<.001`"). Safety net over the rendered P column. |

## What the detection criteria actually are

Two rules use a pattern rather than a computed statistic; both criteria are
written down here so a false negative is auditable rather than mysterious.

- **BT-12** matches a column name (lower-cased) against
  `^(wt[a-z0-9]{3,}|(sampling|survey|svy|probability|design)[._]?weights?|[a-z0-9]+[._](sampling|survey|svy|probability|design)[._]?weights?|pweight|perweight)$`
  **and** requires the column to be numeric with every finite value positive.
  It deliberately does **not** match a plain `weight` / `wt_kg` /
  `birth_weight` column: body weight is an ordinary Table 1 row in exactly the
  health-checkup data this module is used on, and a rule that fired on it
  would be noise. `SDMVSTRA`/`SDMVPSU`-shaped columns are reported as
  supporting evidence in the message but never trigger on their own.
- **BT-10** scans the group-statistic columns of the rendered display table
  (everything except `Characteristic`, `SMD` and the P columns) for
  `[0-9],[0-9]{3},[0-9]{3}` -- the same 7-plus-digit grouped-number pattern
  `tests/run_smoke_test.R` section 8 uses for the same defect.

## Reading `<prefix>_qc.md`

- `[pass]` / `[TRIGGERED]` marks whether the rule fired on this run.
- A pass row always states the observed value and why it passed, never the
  alarm wording -- so `grep TRIGGERED` is a complete summary and a pass row
  never reads as an accusation about a run that did the right thing.
- The header line gives `Triggered: N of 23`; the console prints the same
  count and the triggered ids at the end of the run.
- `<prefix>_qc.csv` carries the same information as
  `id,severity,triggered,blocking,message` for a pipeline that wants to gate
  on it programmatically. `blocking` is always `FALSE` here (see above).

## Preflight hard errors, not QC rows

Impossible input is refused before a table -- and therefore before a QC report
-- can exist, with a typed `MS_*` error: `MS_FILE_NOT_FOUND`, `MS_EMPTY_DATA`,
`MS_MISSING_COLUMNS` (an analysis/strata column that is not in the data),
`MS_INVALID_PARAMETER` (`--weights` without `--svy-strata`/`--svy-psu`, an
unknown `--journal`/`--p-adjust`, an out-of-range `--alpha`, `--strata` with
fewer than two non-missing levels, `--labels` together with `--labels-file`),
and `MS_MISSING_PACKAGE`. One known input mistake is **not** typed: naming the
`--strata` column inside `--vars` surfaces a raw gtsummary error
(`tests/audit-findings.md` m6, still open) rather than an `MS_*` one. It is
recorded here rather than as a BT rule because the run dies before any report
can be written.


## Rules of the two opt-in routes (BT-24, BT-25, BT-26)

Added with the paired / pre-post route (`--paired-by`/`--paired-wide`) and the ordered-group trend
column (`--trend-test`). They exist only on runs that opt in: an ordinary independent-groups run
still writes exactly the 23 rows above, and the paired route writes only BT-24 and BT-25 (BT-01..BT-23
are independent-group rules; a pre/post table has no groups, no SMD and no between-group test).
Implemented in `scripts/baseline_paired.R:bt_qc_paired()` and `scripts/baseline_trend.R:bt_qc_trend()`.

| ID | Route | Severity | Blocking | Fires when | Source |
|---|---|---|---|---|---|
| BT-24 | paired | high | **yes, unless `--force`** | any variable has fewer than 10 complete pre/post pairs | this module's own rule (an n = 10 floor, a rule of thumb rather than a literature constant): with fewer pairs the signed-rank normal approximation and the t interval on the differences are not trustworthy; it is the same order as the existing expected-count-5 Fisher threshold, since an expected discordant count of (b + c)/2 < 5 means b + c < 10 |
| BT-25 | paired | medium | no | more than 10% of the participants lack a complete pair for some variable (a missing value on either side, or a participant without one of the two time points) | STROBE item 13 (participant flow / numbers analysed) and the same complete-case disclosure that BT-11/BT-18 make on the independent-groups route |
| BT-26 | `--trend-test` | medium | no | (a) a nominal categorical variable (more than two levels, not an ordered factor) got a linear-by-linear test with positional scores; (b) a P for trend could not be computed (cell marked `NC`); (c) an installed reference package (DescTools / clinfun / coin) disagrees with the base-R computation by more than 1e-8 + 1e-6 relative; (d) the ordinary P is below alpha but the P for trend is not | (a) the linear-by-linear statistic uses the category scores as an interval scale, Agresti, *Categorical Data Analysis*, the linear-trend alternative to independence (sec 2.5); (b) the B3 history of this module (a blank P cell is never acceptable); (c) engine self-check; (d) a trend claim needs monotonicity - a significant omnibus P with no trend P is a non-monotone pattern |

**The blocking decision, revisited.** The section above explains why no BT-01..BT-23 rule withholds
output. BT-24 is the first rule that does, because the paired route is where a statistic is genuinely
unreliable rather than merely in need of disclosure, and because it comes with an explicit override:
without `--force` the run writes `<prefix>_qc.md` and `<prefix>_qc.csv` (BT-24 `triggered` and
`blocking` both `TRUE`) and stops with `MS_QC_BLOCKED`, writing no table, test log or Methods draft;
with `--force` every artifact is written and the QC message records `--force was given`.
