---
name: causal-mediation
description: >
  Decompose an exposure-outcome association into the part that travels through a mediator and
  the part that does not, in the counterfactual framework that journals and reviewers now expect:
  total effect, natural direct effect, natural indirect effect, controlled direct effect, an
  exposure-mediator interaction term with a written justification either way, the proportion
  mediated with a confidence interval and a hard guardrail against the values it takes when the
  total effect sits near the null, the exposure-mediator and mediator-outcome path estimates
  AGReMA requires, a causal diagram, E-values (including the mediational E-value for
  mediator-outcome confounding), and Methods / Results / Limitations drafts with the numbers
  already filled in. Use this whenever the question is HOW MUCH of an association is explained
  by an intermediate variable - mediation analysis, 中介分析, 中介效应, causal mediation,
  mediation effect, indirect effect, 间接效应, direct effect, 直接效应, natural direct effect,
  natural indirect effect, NDE, NIE, CDE, controlled direct effect, proportion mediated,
  mediation proportion, 中介效应占比, 中介比例, ACME, ADE, Baron and Kenny, 逐步法, Sobel test,
  bootstrap mediation, 四分解, four-way decomposition, mediational E-value, AGReMA. Also reach
  for it before adding a suspected mediator to a regression's adjustment set - adjusting for a
  mediator answers a different question and biases the total effect - and before quoting a
  proportion mediated from output that gave no interval. Covers binary, continuous, count and
  time-to-event outcomes, single and multiple mediators, sex- or subgroup-stratified mediation,
  and cross-sectional designs (allowed, with the standard temporal-ordering limitation attached
  automatically). NOT for whether an exposure and outcome are associated at all (that is
  assoc-workflow), NOT for the shape of a dose-response curve (rcs-analysis), and NOT for
  effect modification, which is a different question from mediation even though both involve a
  third variable.
license: MIT
---

# How much of the association travels through the mediator

A mediation analysis is not "run a second regression with the mediator in it." What a journal
expects is a coordinated set: a decomposition table on one stated scale, the two path estimates
the decomposition is built from, a proportion mediated that is defended rather than just
printed, a causal diagram, an explicit statement of the four identifiability assumptions, and a
sensitivity analysis for the assumption most likely to be wrong. This module produces all of
that from one command, and refuses to produce the specific numbers that are known to be
meaningless.

Method basis: `research/phase2/P1-causal-mediation.md` (this module's spec - built from PubMed
evidence on how mediation results are actually reported in 2020-2025, and from re-run
experiments against the three R packages involved), AGReMA (the reporting guideline for
mediation analyses: Lee H, Cashin AG, Lamb SE, et al. *JAMA* 2021;326(11):1045-1056, PMID
34546296, DOI 10.1001/jama.2021.14075), and the shared `_shared/` layer for the effect-table
schema, the forest renderer and the prose primitives.

## The four things to internalise

**1. The proportion mediated is a fragile number, and this module treats it as one.** When the
total effect's interval crosses the null, the proportion mediated is not a percentage of
anything - measured on real output, it reached -5904.9% with a 95% CI of (-574%, +3386%), and
the estimating package emitted no warning at all. In that situation this module reports the
direct and indirect effects in full and writes `NR` in the proportion-mediated cell with the
reason in the footnote. It never refuses to run, and it never prints an absurd percentage.

**2. On a ratio scale the decomposition depends on how big a contrast you decompose.** The same
data, the same model: a one-unit contrast gave a proportion mediated of 34%, a 20-to-35 contrast
gave 71%. A continuous exposure therefore requires `--a0` and `--a1`; the engine refuses to
guess and offers the three conventional choices (per unit, per SD, interquartile) in the error.
The contrast is part of the specification hash and appears in every table footnote.

**3. Two estimation frameworks, two different proportions mediated - never mixed.** The
counterfactual regression framework and the `mediation` package's marginalised framework gave
0.636 and 0.394 on identical data, a factor of 1.62. Neither is wrong; they are different
scales. The engine used is chosen once (`--engine regmedint\|cmaverse\|mediation`), applies to
every artefact of a run, and the scale is written into every table footnote (guardrail CM-14
blocks a run whose output mixes them). This is a different choice from how the interval around
either framework's estimate is computed: the counterfactual engines default to a closed-form
delta-method interval and switch to bootstrap only with `--inference bootstrap` (`--engine
mediation` has its own `--boot true\|false` toggle instead, see the flags table below) - changing
`--inference` changes interval width, not which framework produced the point estimate, so it
cannot explain a difference like the 1.62 factor above.

**4. An interaction term changes the answer, so both answers are always computed.** With a real
exposure-mediator interaction present, omitting the term understated the total effect by 20% and
the proportion mediated by 6 percentage points. The engine fits both, reports the one you chose,
puts the other in the sensitivity table, and writes the justification sentence AGReMA Item 14
asks for - from the numbers actually obtained, in whichever direction you chose.

## Workflow

### Step 1 - Fix the specification before looking at the outcome

- **The contrast.** For a continuous exposure, `--a0` / `--a1` and a human `--contrast-desc`.
  Choose it for substantive reasons (an interquartile shift, one SD, a clinically meaningful
  step), not because it makes the proportion mediated look better.
- **The interaction.** `--em-interaction true` (default) or `false`. Both are respectable; the
  guideline asks for a justification, not for a particular choice, and the engine writes the
  justification either way. Reach for `false` only when you have a reason beyond "it was not
  significant."
- **The mediators.** `--mediator a,b,c`. Each is analysed on its own; with more than one, a
  joint model is added. Four or more candidates without a stated position on multiplicity
  (`--multiplicity "..."`) is flagged - this module never applies a correction on your behalf.
  The mediator model is inferred from the column (`--mreg` overrides): a 0/1 mediator is logistic;
  any other numeric mediator - continuous, or a numeric-coded score with three or more values - is
  linear, because the shared typing helper never guesses that numeric codes are categories; a
  character/factor mediator with three or more levels is refused (`MS_INVALID_PARAMETER`), since
  neither model can take it - recode it to a numeric score or a 0/1 indicator first.
- **The direct/indirect pair.** `--report-pair tnie_pnde` (default) or `pnie_tnde`. Only one of
  the two pairs adds up to the total effect; report one, say which. With no interaction term the
  four collapse to two and the engine drops the pure/total prefixes, because keeping them would
  tell a reviewer an interaction was modelled when it was not.
- **The design.** `--design cross-sectional` (default) / `cohort` / `case-control`. Drives the
  temporal-ordering limitation and the causal-language scan of the drafted text.

### Step 2 - Run the engine

```bash
Rscript scripts/run_mediation.R \
  --data nhanes.csv \
  --exposure bmi --a0 23.8 --a1 30.4 --contrast-desc "interquartile, Q3 vs Q1" \
  --mediator crp,wbc,nlr \
  --outcome mortstat --ytype cox --time permth_exm --event mortstat \
  --covars age,sex,race,smoke,alcohol,pa,egfr \
  --evalue true --outcome-rare false \
  --var-labels 'bmi=Body mass index;crp=C-reactive protein;mortstat=All-cause mortality' \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="causal-mediation", args={"data": "nhanes.csv", "exposure": "bmi", "a0": "23.8", "a1": "30.4", "contrast-desc": "interquartile, Q3 vs Q1", "mediator": "crp,wbc,nlr", "outcome": "mortstat", "ytype": "cox", "time": "permth_exm", "event": "mortstat", "covars": "age,sex,race,smoke,alcohol,pa,egfr", "evalue": "true", "outcome-rare": "false", "var-labels": "bmi=Body mass index;crp=C-reactive protein;mortstat=All-cause mortality", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Or drive it from the same `spec.yaml` that `assoc-workflow` and `rcs-analysis` read, so all
three modules share one adjustment set and one analysis population:

```bash
Rscript scripts/run_mediation.R --spec spec.yaml --a0 23.8 --a1 30.4
```

`Rscript scripts/run_mediation.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--a0` `--a1` `--contrast-desc` | always, for a continuous exposure - the run stops without them |
| `--engine regmedint\|cmaverse\|mediation` | default is the closed-form counterfactual engine; `mediation` is the framework most NHANES papers use and the only one that accepts weights |
| `--inference delta\|bootstrap` | interval method for the counterfactual engines only (default `delta`, closed form); `--engine mediation` has its own `--boot true\|false` toggle instead |
| `--em-interaction true\|false` `--report-pair` | the interaction decision and which direct/indirect pair is primary |
| `--m-cde median\|mean\|VALUE` | the mediator level the controlled direct effect fixes (default median, stated in Methods) |
| `--covars` or `--model1/--model2/--model3` | one adjustment set, or progressive tiers shared with `assoc-workflow` |
| `--stratify-by NAME` `--min-stratum-n N` | genuinely separate fits per level; a stratum that cannot be fitted is an error, never a copy of the overall result |
| `--weights --svy-strata --svy-psu` | complex-survey data - read "When the data carries survey weights" below first |
| `--force-rare` | keep the closed-form estimator on a common outcome (recorded in `provenance/`) |
| `--evalue` `--outcome-rare true\|false` `--mediational-evalue` | unmeasured-confounding sensitivity; `--outcome-rare` is required, never guessed |
| `--legacy-baron-kenny true` | the traditional causal-steps table plus a bootstrap test of the coefficient product, for a co-author or reviewer who expects it (supplementary only). Linear and logistic outcomes only: a time-to-event or count outcome (`cox`, `aft-*`, `poisson`, `negbin`, `loglinear`) is refused with `MS_INVALID_PARAMETER`, because the causal-steps regressions here would ignore censoring or use the wrong family |
| `--four-way true` | the excess-relative-risk decomposition into controlled direct, reference interaction, mediated interaction and pure indirect components |
| `--var-labels 'a=Label a;b=Label b'` / `--labels-file` | reader-facing names; every `.csv` keeps the raw column name |
| `--agrema short\|full` | 9-item (default) or 25-item AGReMA self-check |
| `--lang en\|cn\|both` | English is the full draft; Chinese is a compact numerically-real summary, not a parallel translation |
| `--force` | proceed past a blocking guardrail after reading `qc/*_qc.md` |

### Step 3 - Read the guardrail report before the draft

`qc/<prefix>_qc.md` runs CM-01 through CM-16 (`references/qc-rules.md` has the full table and
the evidence behind each). Ten of them withhold the drafts by default. Every rule states why it
did or did not trigger, including the ones that cannot trigger because the engine makes the
defect impossible to produce - so the report is a complete account, not just a list of problems.

`qc/<prefix>_agrema_checklist.md` maps this run's output onto the AGReMA items and marks the
handful only you can supply (the objective, how each variable was measured, the substantive
interpretation).

### Step 4 - Read the proportion mediated last, not first

AGReMA Item 18 puts it plainly: the proportion mediated is an optional descriptive summary, it
needs its confidence interval, and because there can be considerable uncertainty around it -
especially in small samples - the focus belongs on the indirect and direct effects themselves.
The drafted Results follow that order. When the guardrail changes the framing (suppression,
above 100%, withheld), the drafted sentence changes with it: an indirect effect pointing the
opposite way to the direct effect is described as suppression and masking, following the
published convention, not as "X% mediated."

### Step 5 - Check the two path estimates

`tables/<prefix>_path_coefficients.md` carries the exposure-mediator and mediator-outcome
estimates. AGReMA Item 18 asks for these always, and they rest on weaker assumptions than the
direct and indirect effects do. A near-zero mediator-outcome coefficient with a large proportion
mediated is a contradiction worth chasing before submission, not after review.

## When the data carries survey weights

Neither closed-form implementation accepts weights in any form: there is no argument to pass
them to, and a survey design object cannot be handed to either. So a declared weight cannot be
honoured silently - and it must not be silently dropped either. The run stops and names two
routes:

- `--engine mediation` - weighted mediator and outcome regressions (survey-weighted when strata
  and PSU are given, mean-1 normalised weights otherwise). The marginalisation step is still
  unweighted, so these are weighted-regression estimates, not design-consistent ones, and the
  Methods draft says exactly that.
- `--unweighted-primary` - the unweighted analysis stays primary and a weighted comparison is
  produced beside it.

Either way both sets of numbers are written to `tables/<prefix>_weight_sensitivity.md` with the
weighted and unweighted rows labelled, and the weights are rescaled to a mean of 1 before use.

When strata and PSU are declared, the survey design is built once on every sampled row and the
complete-case analysis set is analysed as a subpopulation (domain) of it, so the PSUs and strata
of rows dropped for a missing mediator, outcome or covariate stay in the variance calculation
(the rescaling to mean 1 applies to the analysis rows only; excluded rows keep their sampling
weight). A row with a missing weight, stratum or PSU cannot enter any design and is left out;
the run reports how many. In the weighted routes the path table (exposure-mediator, mediator-outcome, direct and interaction rows) is fitted with the same weights or survey design for every row, so it never mixes weighted and unweighted fits. `--boot true` is refused under a declared strata + PSU design,
because a row-level bootstrap does not respect the design; use the default quasi-Bayesian
simulation, whose intervals come from the design-based covariance of the weighted regressions.
That rescaling is not cosmetic: raw NHANES-magnitude weights handed to a binomial model are read
as trial counts, the fit diverges to coefficients of order 1e15, and the mediation estimates
computed from it come out looking entirely plausible (measured: total effect 0.031 and
proportion mediated 0.130 against the correct 0.156 and 0.443). The engine checks for that
divergence and stops.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_effect_decomposition.{csv,md,docx}` | total / natural direct / natural indirect / controlled direct effect, one scale, with the contrast, adjustment set and weighting stated in the footnote |
| `tables/<prefix>_proportion_mediated.{csv,md}` | the proportion mediated on its own, with its interval, its scale, and its reporting status (reported / not reported / suppression / above 100%) |
| `tables/<prefix>_path_coefficients.{csv,md}` | exposure-mediator, mediator-outcome, exposure-outcome-given-mediator, and the interaction term (AGReMA Item 18) |
| `tables/<prefix>_emint_sensitivity.{csv,md}` | with and without the interaction term, fitted on the same rows, with a conclusion-changed flag |
| `tables/<prefix>_weight_sensitivity.{csv,md}` | weighted versus unweighted, labelled, with the weight rescaling recorded (only when weights are declared) |
| `tables/<prefix>_rare_outcome_sensitivity.{csv,md}` | closed-form versus simulation-based estimator, when the outcome frequency is at the edge of the rare-outcome range |
| `tables/<prefix>_evalue.{csv,md}` | E-values for the total, direct and indirect effects, for both the point estimate and the confidence limit closest to the null, with the rare-outcome convention stated |
| `tables/<prefix>_mediational_evalue.{csv,md}` | the mediational E-value for unmeasured mediator-outcome confounding (`--mediational-evalue`) |
| `tables/<prefix>_four_way.{csv,md}` | the four-way excess-relative-risk decomposition (`--four-way`) |
| `tables/<prefix>_legacy_baron_kenny.{csv,md}` + `_legacy_product_test.{md}` | the traditional causal-steps table, the Sobel statistic and a bootstrap interval for the coefficient product (`--legacy-baron-kenny`; supplementary material only) |
| `figures/<prefix>_dag.{png,pdf}` | the assumed causal model, with the adjusted variables annotated (AGReMA Item 10) |
| `figures/<prefix>_path_diagram.{png,pdf}` | the classic path diagram with the a, b and c-prime coefficients on the arrows |
| `figures/<prefix>_mediator_forest.{png,pdf}` | indirect effect per mediator (or per stratum), with each row's proportion mediated alongside |
| `draft/<prefix>_methods.md` `_results.md` `_limitations.md` `_draft.md` | prose with every number filled in; withheld with an explanation if a blocking guardrail triggered |
| `qc/<prefix>_qc.{md,csv}` | CM-01..CM-16, grouped by severity, each stating why it did or did not trigger |
| `qc/<prefix>_agrema_checklist.{md,csv}` | AGReMA self-check, 9-item or 25-item |
| `provenance/<prefix>_spec_used.yaml`, `session_info.txt`, `<prefix>_engine_crosscheck.csv` | a replayable spec, the package versions, the weight rescaling record, any override taken, and the internal re-computation's agreement |
| `<prefix>_results.json` | machine-readable key numbers for downstream text or QA |

## Hard rules

Each corresponds to a measured failure - `references/troubleshooting.md` has the numbers.

- Never exponentiate the estimator's whole coefficient vector. Six of its seven entries are on
  the log scale and the seventh is already a proportion; exponentiating a proportion mediated of
  0.502 yields 1.652, which reads exactly like a plausible hazard ratio.
- Never report a proportion mediated when the total effect's interval crosses the null. Report
  the direct and indirect effects instead, and say why the proportion is absent.
- Never report a proportion mediated without an interval.
- Never present a negative proportion mediated as a share of the total effect. It means the
  indirect path opposes the direct one; describe it as suppression and masking.
- Never add mediator-specific proportions mediated together. The joint value comes from a joint
  model - a published example gives 17.7% + 11.1% + 18.9% individually against a joint 37.5%.
- Never put the proportion mediated in the same table as the ratio effects. The shared renderer
  correctly falls back to a generic "Estimate" header for a mixed-scale table, which puts a 0.64
  and a 4.72 in one column with nothing to distinguish them.
- Never mix two estimation frameworks' numbers in one result set - their proportions mediated
  differ by a factor of 1.6 on identical data.
- Never keep the pure/total prefixes on effect names after switching the interaction term off.
  The four quantities have collapsed to two and the prefixes then carry no information.
- Never write "bootstrap" in Methods when the estimator was a quasi-Bayesian Monte Carlo
  approximation. The drafted Methods here always names what actually ran.
- Never hand raw survey weights to a binomial model, and never let a declared weight be dropped
  without saying so.
- Never quote an E-value without stating whether the outcome was treated as rare - the same
  estimate gives 2.19 read as a risk ratio and 1.67 read as a non-rare odds ratio.
- Never let the traditional causal-steps numbers share a table with the counterfactual ones, or
  reach the main text. Supplementary material, with the standard sentence about the restricted
  conditions under which they are valid.
- Never silently skip a blocking guardrail to produce a draft. Withhold it, or take an explicit,
  recorded `--force`.

## When this is the wrong tool

- **The question is whether the exposure and outcome are associated at all** - that is
  `assoc-workflow` (Model 1/2/3, quartiles, subgroups, sensitivity menu). Mediation presupposes
  the association.
- **The question is the shape of the dose-response curve** - `rcs-analysis`.
- **The third variable modifies the association rather than transmitting it** - that is effect
  modification, tested with an interaction term and reported as a subgroup analysis, not
  decomposed. A variable can do both; they are separate questions and separate tables.
- **The third variable is a confounder** - then it belongs in the adjustment set and there is
  nothing to decompose. Adjusting for a mediator instead answers neither question and biases the
  total effect.
- **A mediator-outcome confounder is itself affected by the exposure** - the regression-based
  decomposition is not identified there. That needs a g-formula or marginal structural model
  approach, which this module does not implement; it states the assumption explicitly so the
  problem is visible rather than buried.
- **The mediator is high-dimensional** (thousands of CpGs or metabolites screened at once) -
  this module fits one model per candidate and has no multiplicity machinery beyond refusing to
  stay silent about it.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| The exact Methods / Results / Limitations wording, verbatim, and the reporting conventions behind each sentence | `references/reporting-templates.md` |
| A guardrail triggered and you want the full rationale, or you are deciding whether to override | `references/qc-rules.md` |
| Mapping the output onto AGReMA, or deciding between the short and long form | `references/agrema-checklist.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule | `references/troubleshooting.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter
above and in "When this is the wrong tool" (time-varying mediator-outcome confounding needs a
g-formula or marginal structural model this module does not implement; high-dimensional mediator
panels have no multiplicity machinery beyond refusing to stay silent; effect modification is a
different question from mediation even when the same third variable could do both). Known gaps,
deferred items, and the disposition of every audited defect are tracked in this module's audit
records (`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite
acceptance record (`acceptance/reports/causal-mediation-acceptance.md`) -- consult those before
extending scope rather than assuming an absent feature is an oversight.
