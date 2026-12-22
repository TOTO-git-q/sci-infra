# QC guardrail rules (AW-01 .. AW-48)

Implemented in `scripts/assoc_qc.R:run_qc()`. Source: `research/phase2/P0-assoc-workflow.md`
sec 5, itself built from PLOS Biology 2025's critique of formulaic NHANES articles (PMID
40338847, DOI 10.1371/journal.pbio.3003152). Every row below is a real published-literature
defect turned into a mechanical check, not a made-up house style rule.

## The blocking-set decision (read this before disputing why some "high" rule doesn't block)

P0-assoc-workflow.md's own closing paragraph names five rules as "high severity, default
blocking" (AW-02/05/07/10/16); its sec 10 MUST rule 7 separately spells out AW-09's blocking
behaviour (subgroups >= 4 without an explicit FDR opt-in withholds the draft). The report's
per-rule severity table also marks AW-03/04/08/15 "high" without listing them in either
blocking sentence - a real ambiguity in the source report, not something invented here.
**Resolution taken in this engine**: the blocking set is exactly `{AW-02, AW-05, AW-07, AW-09,
AW-10, AW-16}`. Every other rule, "high" severity or not, is reported in `qc/*_qc.md` but never
withholds `draft/*_draft.md`. If a future audit wants a different blocking set, it is one line
to change (`assoc_qc.R`'s `.AW_BLOCKING_IDS`), and every rule already carries a `severity` column
independent of `blocking` so the distinction is visible in the CSV output too.

## The table

| ID | Severity | Blocks draft | Triggers when | Why (evidence) |
|---|---|:-:|---|---|
| AW-01 | medium | no | no subgroups, no mediators, and Model 3 has <5 covariates | A plausibly multifactorial outcome analysed with almost no adjustment or effect-modification exploration is the "single-exposure convenience search" pattern PLOS Biology 2025 flags. |
| AW-02 | high | **yes** | >5 subgroup interaction tests run without `fdr` in `--sensitivity` | PLOS Biology 2025's own re-analysis: FDR correction reduced significant NHANES associations from 28 to 13 in a comparable setting. |
| AW-03 | high | no | `--cycle-var` given but no `--cycle-rationale` | NCHS analytic guidelines require a stated reason for combining/using specific cycles (assay change, questionnaire revision, variable introduced later). |
| AW-04 | high | no | a `--subgroups` variable not in `--model3` has missing values within the Model 3 complete-case set (so the forest figure's Overall N and that subgroup's stratum-N sum differ) | A silently smaller analysis set per stratum than the Overall row is a real, previously-observed defect (`tests/audit-findings.md` M4), not just a labeling nicety - the forest Overall row and every stratum should describe the same population unless the gap is disclosed. |
| AW-05 | high | **yes** | causal verb (`causes`, `leads to`, `results in`, ...) found in the drafted text of a `--design cross-sectional` run | A cross-sectional design supports association language only; a real defect pattern is a Results section that quietly asserts causation. |
| AW-06 | medium | no | Model 2 or Model 3 has covariates but no `--model2-rationale`/`--model3-rationale` | "Adjusted for the same variables as everyone else" with no stated reason is a top reviewer complaint (no DAG, no theory). |
| AW-07 | high | **yes** | a `--mediators` variable also appears in `--model3` | The Table 2 fallacy (Westreich & Greenland): adjusting for a mediator blocks part of the causal path and biases the estimate, not just its interpretation. |
| AW-08 | high | no | a `--collider` variable appears in any model's covariates | Adjusting for a collider can induce a spurious association out of nothing. |
| AW-09 | high | **yes** | >=4 subgroups without `fdr` in `--sensitivity` | At k=4 independent subgroup tests, the family-wise false-positive rate under the true null is already ~19.8% (`1-(1-0.05)^4`); the module's own re-simulation reproduced this (see `troubleshooting.md`). |
| AW-10 | high | **yes** | drafted text says "significant in X but not in Y" without "interaction" nearby | This engine's own `results_en()` never writes that sentence shape without citing P for interaction in the same clause - the rule is a safety net over generated text, not the primary control. |
| AW-11 | medium | no | any subgroup's P for interaction < 0.05 | Informational nudge only: confirm the subgroup was pre-specified and has a biological rationale (Sun X et al., BMJ 2010, PMID 20354011; ICEMAN criteria, Schandelmaier et al., CMAJ 2020). |
| AW-12 | medium | no | never computed by this engine | Out of scope: subgroup columns are consumed as-already-categorical. If a continuous variable was hand-dichotomized upstream, that decision has to be checked by the analyst. |
| AW-13 | low | no | any `--subgroups` given | Informational: only the multiplicative scale (ratio) was tested; additive-scale interaction (RERI/AP/S) needs a different module. |
| AW-14 | medium | no | a subgroup level's unweighted N < `--min-subgroup-n` (default 100) | A thin stratum with a wide CI shown alongside precise strata is misleading without a caption note. |
| AW-15 | high | no | never triggers in this engine | The trend-scoring method sentence is hard-coded into `methods_en()` - it cannot be omitted, so this is recorded for auditability, not computed. |
| AW-16 | high | **yes** | a sensitivity scenario's point estimate lies on the opposite side of the null from the primary estimate | This engine's `results_en()` only ever writes "directionally consistent" when the sign comparison is actually TRUE, so this rule mostly guards against a scenario that could not be phrased honestly by the generator, not a lying sentence slipping through. |
| AW-17 | medium | no | `evalue` not in `--sensitivity` | Unmeasured-confounding sensitivity (VanderWeele & Ding 2017) is now a routine reviewer expectation for observational associations. |

## Reading `qc/<prefix>_qc.md`

- `[pass]` / `[TRIGGERED]` marks whether the rule fired on this run.
- `(blocking)` appears only on a triggered row from the blocking set.
- A `## BLOCKING` section at the top of the file only appears when at least one blocking rule
  fired; it says whether `--force` was used to proceed anyway.
- `qc/<prefix>_qc.csv` has the same information in a machine-readable `id,severity,triggered,
  blocking,message` shape, for a downstream pipeline that wants to gate on it programmatically.

## `--force`

Overriding a block is a real, legitimate workflow step (e.g. AW-09 fires at exactly 4
pre-registered subgroups where FDR genuinely is not the intended primary analysis). `--force`
proceeds and writes `force_override_used: TRUE` to `provenance/<prefix>_spec_used.yaml` - the
override is recorded, not silently taken, and the QC report still lists every finding it would
otherwise have blocked on.


## AW-18 .. AW-43: the rate and clustered-binary routes

Implemented in `scripts/assoc_qc.R:run_qc_ext()`. Source:
`research/phase3/P3-assoc-extensions.md` sec 6. These rules exist **only** when the run passed
`--offset` or `--cluster`; a legacy run's `qc/*_qc.csv` keeps exactly its original 17 rows and its
original five columns. When they are present, all rows gain three schema columns -- `metric`,
`threshold`, `suggested_action` -- so a triggered row states the observed number, the number it
was compared against, and what to do next.

| Code | Severity / blocking | Fires when |
|---|---|---|
| AW-18 | medium / no | more than 5% of otherwise eligible rows lost solely to a missing, nonfinite or non-positive exposure-time denominator |
| AW-19 | high / **yes** | zero events on the frozen rate rows -- no IRR is estimable |
| AW-20 | low / no | a displayed crude stratum has zero events (kept, with a one-sided exact upper limit; never dropped) |
| AW-21 | medium / no | a displayed crude stratum has 1-4 events |
| AW-22 | high / no while a supported primary survives | Pearson dispersion above 1.50 |
| AW-23 | medium / no | Pearson dispersion below 0.75 (underdispersion; no underdispersed family is in scope) |
| AW-24 | high / **yes** only when negative binomial was explicitly requested | the negative-binomial fit was unstable, non-convergent, or returned non-finite/non-positive theta |
| AW-25 | high / **yes** | Poisson and negative-binomial exposure log-IRRs differ by more than 0.25, or in sign |
| AW-26 | high / **yes** | observed zeros exceed the mean Poisson-predicted zero probability by more than 0.10 |
| AW-27 | high / **yes** | 2-9 nonempty clusters |
| AW-28 | high / **yes** | GEE with 10-39 clusters (ordinary sandwich, no named finite-sample correction implemented) |
| AW-29 | medium / no | GLMM with 10-49 clusters -- a conservative reporting flag, not a cutoff |
| AW-30 | high / **yes** | smallest cluster holds fewer than 5 observations |
| AW-31 | medium / no | singleton clusters exceed 20% of clusters |
| AW-32 | high / **yes** | only one observed outcome class (see the ruling below) |
| AW-33 | medium / no | more than 50% of clusters carry only one outcome class |
| AW-34 | high / **yes** | separation/sparsity: any absolute fixed coefficient above 10, a nonfinite SE, or every fitted probability at a 0/1 boundary |
| AW-35 | high / **yes** | non-zero geese error code, nonfinite coefficients/covariance, or the requested `std.err` matrix was not computed |
| AW-36 | high / **yes** | absolute exchangeable working correlation at or above 0.95 |
| AW-37 | high / **yes** | non-zero lme4 optimizer code, or any convergence message |
| AW-38 | high / **yes** | maximum scaled gradient above 0.002, or a Hessian that is not positive-definite |
| AW-39 | high / **yes** | `isSingular(tol = 1e-4)`, or a random-intercept variance below 1e-6 |
| AW-40 | medium / no | the random-effect profile interval failed -- ICC/MOR point estimates are shown without limits |
| AW-41 | high / **yes** | refitting a warned GLMM with an alternative optimizer moved the exposure log-OR by more than 0.10, or the random-effect SD by more than 20% |
| AW-42 | medium / no | more than 5% of otherwise eligible rows lost solely to a missing cluster ID |
| AW-43 | high / **yes** | fewer than 10 of the limiting outcome class per fixed-effect parameter |

### Two rulings worth knowing

## AW-44 .. AW-46: default logistic and Cox diagnostics

On default logistic and Cox runs, `model_progression()` returns Model 3 diagnostics in
`mp$diagnostics`; `run_assoc.R` passes that object explicitly to `run_qc_ext()`.
These rows are report-only and never block the draft. Rate, clustered, linear, and
Poisson routes do not receive them.

| Code | Severity / blocking | Triggers when |
|---|---|---|
| AW-44 | medium / no | Fewer than 10 events (or limiting outcome-class observations for logistic regression) per Model 3 parameter; the quartile-model ratio is reported separately. This is a rough diagnostic, not a validity threshold. |
| AW-45 | high / no | A Model 3 coefficient has absolute log-scale value above 10, a standard error is nonfinite, fitted logistic probabilities all reach a boundary, or a quartile effect has an extreme or nonfinite estimate or interval. For Cox this flags possible monotone likelihood. |
| AW-46 | high / no | Cox only: global scaled-Schoenfeld P < 0.05; individual covariates with P < 0.05 are listed. A survey-weighted Cox fit triggers a "not assessed" row because `cox.zph()` is not valid for that design; assessment under the same design belongs in `survival-nonph`. |

AW-44 shares the event-per-parameter calculation with AW-43; AW-45 shares the
separation screen with AW-34. AW-46 follows the proportional-hazards check
used by `rcs-analysis` RC-15. These checks do not refit or change a model.

## AW-51: persisted model diagnostics (WP-I2)

Every run writes `qc/model_diagnostics.{json,csv}` (one record per fitted model slot). AW-51 is appended to the QC table **only when it triggers**, so a clean run's QC table is unchanged. It is report-only (high severity, never blocks), like AW-44..AW-46, and applies to every route that returns fits.

| Code | Severity / blocking | Triggers when |
|---|---|---|
| AW-51 | high / no | Any record shows non-convergence, a rank-deficient design, a non-finite coefficient or standard error, or complete / quasi-complete separation found by the signed-design feasibility LP (plain logistic fits without a survey design). Messages name the slot and the problem. |

Sources: Albert A, Anderson JA. Biometrika 1984;71:1-10 (when a logistic maximum-likelihood estimate exists); Konis K. DPhil thesis, University of Oxford, 2007 (the linear-programming check); Heinze G, Schemper M. Stat Med 2002;21:2409-19 (what separation does to estimates); R `help(glm.control)` and `help(coxph.control)` for the convergence flags. For a Cox fit survival signals non-convergence only through its warnings, so `converged` is derived from them; separation is defined for logistic fits only. A design with a continuous term has no covariate patterns to count, hence the `null` pattern fields with a stated reason.

## AW-47 .. AW-48: delayed entry and NI / equivalence margins

Appear only when `--entry-time` (AW-47) or `--ni-margin` / `--equivalence-margin` (AW-48) is given, with
the same extended schema (`metric`, `threshold`, `suggested_action`) as AW-18..AW-46. The work-package spec
called them AW-18 / AW-19; those ids already belong to the rate and cluster routes, so the next free ids are used.

| Code | Severity / blocking | Triggers when |
|---|---|---|
| AW-47 | medium / no | Fewer than 10 participants are at risk at the first event time once delayed entry is respected (`entry < t <= time`, unweighted, on the analysis set). Early hazard estimates then rest on a very thin risk set. |
| AW-48 | high / **yes** | `--ni-margin` or `--equivalence-margin` was given without `--margin-rationale`. A non-inferiority margin is a clinical judgement that has to be justified (ICH E10; CONSORT non-inferiority extension). `--force` releases the draft. |

## AW-49 .. AW-50: grouped exposure routes (WP-M3)

Appear only with `--exposure-type categorical` (AW-49, AW-50) or `--exposure-cuts` (AW-49), with the extended schema
(`metric`, `threshold`, `suggested_action`). Both are warnings and never withhold the draft.

| Code | Severity / blocking | Triggers when |
|---|---|---|
| AW-49 | medium / no | An exposure level has fewer than 10 participants, or (Cox / logistic) fewer than 5 events. Its contrast with the reference level rests on very little data. The two thresholds are engineering guides, not statistical rules. |
| AW-50 | medium / no | A level looks like a missing-data category (`not recorded`, `not documented`, `missing`, `unknown`, `unspecified`, `not available`, `not assessed`, `not measured`, `n/a`) but was not declared with `--exposure-missing-level`. A not-recorded level encodes informative missingness (it is not imputation, and its contrast is not an exposure effect). |

**AW-32 is a hard error, not a QC row.** A single observed outcome class means no clustered
logistic fit exists, so there is no report to hang a finding on. `run_assoc.R`'s preflight raises
`MS_INVALID_PARAMETER` quoting AW-32's message verbatim, and the AW-32 row in a successful run's
report is therefore always a pass that records both class counts.

**AW-22 and AW-24 are conditionally blocking**, which a fixed id list cannot express (unlike
`.AW_BLOCKING_IDS` for AW-01..AW-17). AW-22 blocks only if no supported primary family survived;
AW-24 blocks only when negative binomial was explicitly requested and there is therefore no
lawful fallback. `run_qc_ext()` sets `blocking` per row for this reason.

### Preflight hard errors, not QC rows

Impossible or invalid input is refused before a report can be built: missing columns
(`MS_MISSING_COLUMNS`), an invalid flag combination or value domain (`MS_INVALID_PARAMETER`,
including a non-numeric or all-non-positive exposure-time column, `--cluster` without
`--cluster-method`, survey design plus `--cluster`, and fewer than two clusters), a non-integer
event count, and a requested-but-unavailable engine (`MS_MISSING_PACKAGE`).
