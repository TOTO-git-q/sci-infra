# QC guardrail rules (RC-01 .. RC-20, RC-22)

Implemented in `scripts/rcs_qc.R:run_rcs_qc()`, rendered to `<prefix>_qc.md` and
`<prefix>_qc.csv` by `scripts/run_rcs.R`.

**Every rule on this page traces to a recorded finding.** This module carries the thickest
evidence base in the suite -- four audits and three route validations, all run against the
live engine in August 2026 -- and the rule family was mined from it rather than invented.
The sources are:

| Short name | File |
|---|---|
| audit-statistics | `tests/audit-statistics.md` (adversarial statistical audit; B01-B14) |
| audit-robustness | `tests/audit-robustness.md` (boundary/robustness audit; B-01..B-17) |
| audit-code-review | `tests/audit-code-review.md` (R code audit; C-1/C-2, M-1..M-8, m-1..m-9) |
| validate-survey | `tests/validate-survey.md` (complex survey + absolute risk; BUG-01..BUG-15) |
| validate-logistic | `tests/validate-logistic.md` (logistic route vs `rms`; B1-B7) |
| validate-linear-poisson | `tests/validate-linear-poisson.md` (linear + Poisson routes; C1-C4, M1-M13) |
| SKILL.md | the module's own Hard rules and workflow steps |

Most of the *defects* those documents describe have since been fixed in the engine. What the
rules capture is the **input or result state** that produced each defect -- the state that is
still reachable, still legitimate to hit, and still needs to be said out loud in a manuscript.
A handful (RC-19 in particular) are safety nets under generators that have already been
corrected, in the same spirit as `assoc-workflow`'s AW-10.

Because the audits are dated 2026-08-13 and the engine has moved since, **every rule's premise
was re-checked against the live engine** before being written, not taken on the audit's word.
Four checks mattered: `rcs_knots()` still applies no range validation to user-supplied knots
(RC-02 stands), there is still no `RCS_REF_OUT_OF_RANGE` (RC-03 stands), there is still no
outcome-coding validation (RC-04 stands, and was confirmed firing on a 1/2-coded Cox outcome),
and `RCS_KNOT_COLLAPSE` only fires when Hmisc returns *fewer* than `nk` distinct knots, so
B07's "interior values" fallback still slips through (RC-01 stands). One rule did not survive
the check and had to be re-derived from scratch -- see "RC-13 was re-derived" below.

## The table

| ID | Severity | Blocks prose | Triggers when | Source |
|---|---|:-:|---|---|
| RC-01 | high | no | the placed knots sit more than 5 percentile points away from the nominal Harrell percentiles the Methods sentence will quote | audit-statistics B07: with few distinct values `Hmisc::rcspline.eval()` silently falls back to "interior values"; the drafted Methods asserted a knot placement false by 26-45 percentile points. Also SKILL.md Hard rule 2. |
| RC-02 | high | **yes** | any knot lies outside the observed range of the exposure | audit-robustness B-04: `--knot-values -100,-50,500,900` on an exposure ranging 0.3-28 exited 0 with ten files, no warning, and a Methods paragraph claiming knots at "the 0th, 0th, 100th and 100th percentiles" beside a significant non-linearity claim. |
| RC-03 | medium | no | the reference value lies outside the plotted (truncated) range | audit-robustness B-06 (`--ref 1000` on a 0.3-28 exposure, accepted silently); validate-logistic section 5 (with `--ref` below the 1st percentile the reference line is correctly not drawn, but the legend still asserts it is). |
| RC-04 | high | no | a Cox or logistic outcome column is not coded 0/1 | audit-statistics B02, audit-code-review M-2, audit-robustness B-01, validate-logistic B4 -- four independent findings. `Surv()` accepts 1 = censored / 2 = event too, so the run can be valid; nothing tells the reader which value is the event. audit-code-review M-2's own recommended fix is this check. |
| RC-05 | high | no | fewer than 15 events (or observations) per estimated parameter | SKILL.md Step 1; audit-robustness B-16, where a run at 1.6 events per parameter produced "a significant overall association" and an HR of 17.69 (95% CI 1.97-159.10) with no limitation sentence anywhere -- the console warning never reached the draft. See audit-statistics B09 on why this ratio is not the Peduzzi EPV. |
| RC-06 | medium | no | `--threshold yes` forced the analysis although P-non-linearity >= alpha | audit-robustness B-07: one `draft.md` said "Because the association departed from linearity, a threshold analysis was performed" in Methods and "no statistical evidence of departure from linearity (P = 0.231)" in Results. |
| RC-07 | high | no | the post-search LRT is significant but the Davies test is not (or is unavailable) | audit-statistics B05 and section 4b: because the cut-point is chosen by maximising the likelihood on the same data, the naive 1-df LRT had **measured type I error 0.134 (Cox) and 0.172 (linear) at nominal 0.05** over 500 null replicates. SKILL.md Step 4 and Hard rule 6. |
| RC-08 | high | **yes** | the inflection-point CI does not contain its own point estimate | audit-robustness B-11, audit-code-review M-5, validate-survey BUG-10 -- three independent findings. Observed: `cut 2.247, cut_ci [2.249, 3.271]` and `cut 28.93, CI [23.88, 26.04]`. The scan's maximiser and `segmented`'s Muggeo break-point are different estimators printed as one row. |
| RC-09 | high | no | the whole log-likelihood profile lies within `qchisq(0.95,1)/2` = 1.921 of its maximum | SKILL.md's "What gets produced" table, which describes `_loglik_profile.csv` as "a flat profile means the inflection point is not identified, however tight its CI looks". The threshold is the standard profile-likelihood one, not a taste call. Skipped under a survey design, where the profiled quantity is a pseudo-likelihood. |
| RC-10 | high | **yes** | the shape label contradicts the two-piecewise slopes | SKILL.md Step 3, verbatim: "U-shaped means one negative and one positive slope. L-shaped/saturation means one significant and one that flattens to null. If the word and the slopes disagree, the word is wrong." audit-statistics B08 measured how fragile the classifier is (L-shaped recovered in 27.5% of replicates; a symmetric U with its nadir at the 30th percentile called J-shaped in 35/40). |
| RC-11 | medium | no | the fitted curve's extremum sits on the plotting boundary | audit-statistics section 6 ("`nadir` is returned as `x[which.min(y)]` even for an inverted-U, where it is just the left edge of the truncation window... any other consumer of `shape$nadir` -- including `rcs_results.json` -- will pick up a boundary artefact"); audit-robustness's clean-run note; validate-linear-poisson M2. `results_en()` guards its own sentence; this guards the JSON. |
| RC-12 | medium | no | the knot-sensitivity verdict is "sensitive" | SKILL.md Step 5 ("a shape that only appears at one knot count is not a finding"); validate-linear-poisson C1 showed what a wrong sensitivity table looks like. The verdict comes from `knot_sensitivity_verdict()`'s pre-specified rule (AIC range <= 2 absolute or < 1% relative). **Severity is medium, not high** (changed with WP-I2): the rule's own remedy is to put the sensitivity curves beside the primary one and temper the shape claim; the numbers printed are right, nothing is withheld, and the MCP envelope reports a `high` rule as `error`, which contradicted "non-blocking". |
| RC-13 | high | **yes** | `--weights` was given without `--svy-strata` or `--svy-psu` | See "RC-13 was re-derived" below. In short: validate-survey BUG-09's "the declaration exists, but it is false" pattern, recurring on the current engine -- a weights-only run has design `ids = ~1`, yet `methods_en()` states the analysis incorporates "sampling weights, strata and primary sampling units". Design df is also n-1 rather than (PSUs - strata), the over-optimistic case validate-survey BUG-07 measured. |
| RC-14 | high | **yes** | Pearson dispersion exceeds 1.5 | validate-linear-poisson M4: `rotterdam$nodes` has dispersion 7.06, model-based SEs 2.7x too small, and the tool reported P-overall < 0.001, a U-shape, a significant inflection point and a significant Davies test where the quasipoisson P-overall is 0.402. |
| RC-15 | high | no | proportional hazards is violated (global Schoenfeld P < 0.05) or could not be assessed (survey design) | validate-survey BUG-08: `cox.zph()` on a `svycoxph` fit collapses to a global P of exactly 1.000 where the unweighted fit gives 0.289, and that number was being written into Methods as a conclusion. `rcs_diagnostics()` now refuses to run it under a design, which leaves the PH claim with no evidence unless the draft says so. |
| RC-16 | medium | no | P-non-linearity came from the Wald test rather than the LRT | SKILL.md's complex-survey section: "with few events the Wald test can overstate significance substantially (a validation run found Wald chi-square 60.1 against LR 42.4 on the same model). Prefer the LRT whenever the design allows it." validate-survey section 2.4 confirms the fallback is disclosed in Methods; this makes it visible in the QC report too. |
| RC-17 | high | no | no display label was supplied for the exposure, the outcome, or the covariates | SKILL.md Step 2, verbatim: "A raw column name in Methods/Results/a figure legend is not a word a submitted manuscript uses - it is the single most common defect this skill's own consensus audit found in its first-built version." |
| RC-18 | medium | no | artefacts from an earlier run with this prefix were already in the output directory | audit-robustness B-09, rated major and described as the direct path to putting the wrong table in a paper: a threshold table written by an earlier run survives a later run in which non-linearity was not significant and no threshold analysis was performed. |
| RC-19 | high | **yes** | the drafted text contradicts its own numbers | Safety net over three enforceable SKILL.md Hard rules: "P = 0.000" instead of "< 0.001" (Hard rule 4); "the association was linear" concluded from P-non-linearity >= alpha (Hard rule 5); and "a significant overall association" asserted beside a null P-overall, which is validate-linear-poisson C3's observed defect ("there was a significant overall association ... (P-overall = 0.651)"). |
| RC-20 | low | no | an absolute-risk figure was produced for a model with covariates | SKILL.md's "What gets produced" section ("It is conditional, evaluated at the mean of numeric covariates and the modal level of categorical ones, which is a profile that may describe nobody; say so") and validate-logistic section 4, which found the gap concretely: "covariates are silently held at the arithmetic mean, including mean(male) = 0.46, i.e. the curve describes a '46%-male person'. Nothing in the draft, legend or JSON says so." |
| RC-22 | high | no | `qc/model_diagnostics.*` records non-convergence, a rank-deficient design, a non-finite coefficient or standard error, or complete / quasi-complete separation (signed-design feasibility LP) for the spline model or its linear-only comparator | WP-I2 (appended only when it triggers, so a clean run's QC table keeps its 20 rows). Albert A, Anderson JA. Biometrika 1984;71:1-10 (when a logistic maximum-likelihood estimate exists); Konis K. DPhil thesis, University of Oxford, 2007 (the linear-programming check); Heinze G, Schemper M. Stat Med 2002;21:2409-19 (what separation does to estimates); R `help(glm.control)` / `help(coxph.control)` for the convergence flags. High severity but non-blocking, like RC-05 and RC-15: the prose is not wrong, it is built on an unstable fit and must say so. |

## RC-13 was re-derived, because the engine moved under the audit

Worth reading before trusting any other rule's provenance, since it is the one case where the
2026-08-13 audit text and the 2026-08-28 engine disagree.

validate-survey BUG-02 found that `--weights` without strata/PSU took a bare-`glm` path that
diverged into "odds ratio of Inf (95% CI Inf-Inf)" while still exiting 0, with the weighting
never disclosed anywhere in Methods. Its recommended fix was to degrade to
`svydesign(ids = ~1, weights = ~w)`.

**That fix has landed.** `fit_rcs()` now reads `use_survey <- !is.null(weights)`, so a
weights-only run is design-based, does not diverge, and does disclose the weighting.
Re-verified on the current engine: `survey_weighted: true`, zero `Inf` in the point
contrasts, and a weighting sentence present in Methods. A rule written against BUG-02's
literal text would therefore be a speculative interception of a defect that no longer exists.

What the widened `use_survey` introduced instead is a new instance of the pattern
validate-survey BUG-09 named -- *the declaration exists, but it is false*. `methods_en()`
emits, conditioned only on `isTRUE(obj$survey)`:

> All estimates, including the spline curve, incorporate the complex survey design (sampling
> weights, strata and primary sampling units), so that the figure and the regression tables
> come from the same weighted model.

On a weights-only run there are no strata and no primary sampling units, so the sentence is
false. That is what RC-13 detects, and it is why RC-13 blocks: a false Methods sentence is the
same class of defect as RC-19. Compounding it, `ids = ~1` puts the design degrees of freedom
at n-1 rather than (PSUs - strata) -- validate-survey BUG-07 measured that difference as
P = 3.81e-06 versus P = 1.57e-29 on one model, and NHANES cycles typically carry degf of only
15-31.

The underlying engine defect (an unconditional sentence that should be conditioned on whether
strata/PSU were actually supplied) is recorded here rather than fixed, because this pass was
scoped to add a guardrail layer without editing the prose generators.

## How the RC-01 tolerance was chosen

audit-statistics B07's suggested fix names a 0.5-percentile-point tolerance. Before adopting
it, the drift was **measured** on real exposures (the probe is reproducible from
`rcs_knots()` plus `100 * mean(x <= knot)`):

| exposure | distinct values | max drift, k = 3/4/5 |
|---|---:|---|
| `nafld1$bmi` | 11 959 | 0.002 / 0.005 / 0.005 |
| `flchain$kappa` | 926 | 0.53 / 0.88 / 0.53 |
| `nafld1$age` | 81 | 2.57 / 1.06 / 2.57 |
| `rotterdam$age` | 67 | 0.88 / 2.66 / 1.84 |
| `pbc$bili` | 98 | 6.03 / 3.61 / 3.61 |
| integers 1-20 | 20 | 4.40 / 5.00 / 5.00 |
| `colon$nodes` | 24 | 20.3 / 25.3 / (fails) |
| `veteran$karno` | 12 | 7.66 / 9.45 / 7.66 |
| rounded normal | 7 | 18.3 / (fails) / 20.5 |

A 0.5-point gate would fire on ordinary continuous age and light-chain measurements, which
is noise, not a finding. B07's own observed failure -- the Hmisc "interior values" fallback,
the last row -- is 18 to 25 points, and the audit reports 26-45 in its worked case. **5
points** separates the two populations cleanly.

It also explains why RC-01 does **not** block: `pbc$bili` at 6.03 is a legitimate, widely
analysed exposure, and refusing that run would be wrong. RC-01 tells the author to quote the
empirical percentiles instead of the nominal ones; it does not withhold anything.

## The blocking set

`{RC-02, RC-08, RC-10, RC-13, RC-14, RC-19}` -- defined in `rcs_qc.R`'s `.RC_BLOCKING_IDS`.

A rule blocks only when a triggered row means the drafted prose would be **actively wrong**,
not merely under-qualified. That is a narrower test than severity: RC-01, RC-04, RC-05,
RC-07, RC-09, RC-15 and RC-17 are all high severity and none of them blocks, because
in each case the numbers are right and what is missing is a qualification the author can add.
The six that block describe a model that does not exist (RC-02), an interval that contradicts
its own estimate (RC-08), a word that contradicts its own slopes (RC-10), a fit that is
undisclosed and prone to divergence (RC-13), standard errors known to be far too small
(RC-14), or a sentence that contradicts the P value printed next to it (RC-19).

**What blocking actually withholds** is only the reader-facing prose -- the Methods, Results,
figure-legend and Chinese sections of `<prefix>_draft.md`. Every figure, every CSV, the
threshold and knot-sensitivity tables inside the draft, and `<prefix>_results.json` are
produced exactly as they would have been. Nothing is lost and nothing becomes unauditable;
what is withheld is text that would otherwise be pasted into a manuscript while a rule says
it is wrong. This is deliberately gentler than deleting output: audit-robustness B-02 is a
standing reminder of how bad it is to lose the draft after a completed analysis.

`--force` proceeds anyway. The findings still appear in `<prefix>_qc.md`, and
`<prefix>_results.json` records `qc.force_override_used: true` -- the override is recorded,
not silently taken.

## Reading `<prefix>_qc.md`

- `[pass]` / `[TRIGGERED]` marks whether the rule fired on this run.
- `(blocking)` appears only on a triggered row from the blocking set.
- `[observed X vs threshold Y]` gives the number the rule actually compared, so a borderline
  call is visible rather than hidden behind a yes/no.
- A triggered row is followed by a `Next:` line naming the concrete next step.
- A `## BLOCKING` section appears at the top only when at least one blocking rule fired, and
  says whether `--force` was used.
- A not-triggered row states *why* it did not trigger, distinguishing "not applicable"
  (RC-14 on a Cox model) from "checked and clean" (RC-14 on a Poisson model with dispersion
  1.1). Both read `[pass]`; the message is what tells them apart.

## `<prefix>_qc.csv`

Eight columns: `id, severity, triggered, blocking, metric, threshold, message,
suggested_action`. Unlike `assoc-workflow`, which had to widen an existing CSV to add the
numeric columns, this family carries the full schema from the start -- there is no legacy
narrow form to preserve.

`<prefix>_results.json` additionally carries a `qc` block (`n_rules`, `n_triggered`,
`n_blocking`, `blocked`, `force_override_used`, `triggered_ids`) so a downstream pipeline can
gate on the outcome without parsing markdown.

## RC-21 and the penalised-engine rule set (`--engine gam`)

RC-01..RC-20 above are the default engine's family and are unchanged. The gam engine reuses the
subset that still describes its fit and adds one rule. Its `_qc.md` is titled
"QC guardrail report, penalised-spline engine" and lists exactly these nine rows.

| ID | Severity | Blocks prose | Triggers when | Source |
|---|---|:-:|---|---|
| RC-21 | medium | no | the restricted-cubic-spline curve and the penalised thin-plate curve agree at fewer than 4 of 5 evaluation points (agreement = difference of the two link-scale estimates no larger than the wider of the two 95% CI half-widths; probes at the 10th/25th/50th/75th/90th percentiles of the exposure, same reference value) | WP-N8 spec. Two smoothers with different inductive biases (a fixed 4-knot cubic with linear tails versus a REML-penalised thin-plate basis) are two measurements of one curve; a shape that survives only one of them is a statement about the smoother. Illustrated by the module's sinusoidal fixture, where a 5-knot RCS and the gam curve differ by a factor of 1.4-1.6 at the 10th and 90th percentiles (3 of 5 agree) |

- **Warning, never blocking.** Disagreement is information about the specification, not a defect
  in the draft; the drafted Results add "the conclusion about the shape of the association depends
  on the smoother used" and the cross-engine table (`_cross_engine.csv`, draft section) shows where.
- **Why 4 of 5 and why the wider half-width.** Both are the work-package specification, not
  measured thresholds. The wider-of-two-CIs rule is deliberately lenient (it asks "are these
  indistinguishable given either engine's own uncertainty", not "are they equal"), so a trigger
  means a clear disagreement. When the reference value coincides with a probe, both curves are 0
  there and that probe agrees by construction; it is flagged `at_reference` in the output so the
  reader can see how many informative points were compared.
- **Kept from RC-01..RC-20 under gam:** RC-03 (reference inside the plotted range), RC-04 (outcome
  coding; under gam a non-0/1 logistic or Cox outcome is refused earlier), RC-05 (events or
  observations per *effective* parameter, EDF-based), RC-14 (Poisson dispersion, from the gam fit),
  RC-15 (proportional hazards, read from the comparator `coxph` fit), RC-17, RC-18, RC-19.
  **Dropped** because the objects they inspect do not exist under gam: RC-01/02 (knots), RC-06..RC-10
  (two-piecewise threshold), RC-11 (boundary extremum is reported instead as `share_at_boundary` of
  the turning-point draws), RC-12 (knot-count sensitivity; replaced by the basis-dimension
  verdict), RC-13 (survey flags are refused outright), RC-16 (LRT availability), RC-20 (no
  absolute-risk figure).

## What is deliberately NOT a rule

Recorded so a future reader does not mistake an absence for an oversight:

- **Cut-point rounding** (SKILL.md Step 4: "`9.104` for a crude index is false precision").
  `.smart_round()` already derives the printed precision from the data; a QC rule would need
  an independent notion of measurement granularity, which would be invented rather than
  evidenced.
- **z-versus-t and chi-square-versus-F for the `linear` route** (audit-statistics section 3;
  validate-linear-poisson M6). The effect is real and measured -- at n = 200 the tool's CI is
  `(-7.757, 5.335)` where `rms` gives `(-7.786, 5.364)` -- but every candidate trigger needs
  a sample-size cutoff that no source supplies. It belongs in the engine, not in a guardrail.
- **Individual spline coefficients presented as effect estimates** (SKILL.md Hard rule 1).
  The engine has no code path that emits them, so there is nothing to detect; noted here
  rather than carried as a permanently-passing row.
- **`--offset` for the Poisson route** (validate-linear-poisson M5; audit-code-review M-8).
  Still unreachable from the CLI of the default rcs engine (`--offset` is accepted only with
  `--engine gam`, and the default engine refuses it), so a rule about it could never fire there.
  It is an engine gap, tracked in the audits, not a QC finding.
