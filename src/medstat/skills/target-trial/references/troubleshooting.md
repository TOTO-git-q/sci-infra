# Troubleshooting -- the evidence behind every hard rule

Each landmine below was either measured on this module's own fixtures during the build, or is a
numbered pitfall in `research/phase3/P3-target-trial.md` section 11 that the engine intercepts by
construction. Where a number is quoted, it came from an actual run.

---

## A. "The balance table says my weights did nothing" -- what balance is computed against

**Symptom.** `tables/balance_by_time.csv` shows an absolute SMD after weighting that is as large as
before weighting, or larger, at decision times after the first.

**What is going on.** Three separate choices decide whether this diagnostic means anything, and the
build got all three wrong before getting them right. The numbers below are from the module's own
400-subject fixture, whose treatment model is known exactly because the fixture generates it.

1. **Which weight.** Weighting by the *stabilized cumulative* weight gave a maximum absolute SMD of
   1.26 -- on a fixture where the propensity model was correctly specified. That is not a
   diagnostic failure, it is the diagnostic asking the wrong question: stabilized weights keep the
   numerator's dependence on prior treatment, so in the stabilized pseudo-population `A_t` is
   independent of `L_t` only given prior treatment, and a *marginal* SMD at `t > 0` is not expected
   to be zero even when the weights are exactly right. Switching to the *unstabilized cumulative*
   product was worse still (0.87 on a covariate balanced by construction), because a product of
   five inverse probabilities is skewed enough that a handful of rows dominate every weighted mean.
   **Ruling (RULING-7 in `tte_core.R`): balance at decision time `t` uses the CURRENT-PERIOD
   unstabilized treatment weight `1 / P(A_t | history at t)`.** That answers exactly the question
   TT-16's 0.10 threshold asks -- did the time-`t` treatment model balance the time-`t` history --
   and it is what the applied MSM literature reports per time point. The analysis itself still uses
   the stabilized cumulative weights (spec MUST 11).
2. **Which model produced the weight.** Folding the censoring component into the balance weight
   dragged the maximum per-period weight from about 15 to 781, because censoring is rare and a
   per-time censoring model with five covariates on ten events is quasi-separated. The balance
   weight now uses the **treatment component only** -- covariate balance across treatment levels is
   a property of the treatment model.
3. **Which standard deviation.** The pooled SD in the denominator is the **unweighted** one
   (Austin's convention, and `cobalt`'s `s.d.denom` default). A weighted denominator would differ
   between the before- and after-weighting columns, so the two numbers would not be on one scale
   and the 0.10 threshold would mean a different thing in each column.

After all three: every post-weighting absolute SMD on the fixture is below 0.10, and the value at
time zero is 0.02 against an unweighted 1.01.

**What the panel contains on the cloned routes (changed 2026-08-23).** On the clone-censor-weight
and sequential-trial routes the panel is restricted to **baseline covariates at decision time
zero**, and the contrast is between the two ASSIGNED arms. The earlier panel compared every
declared covariate at every decision time across those arms and reported a maximum absolute SMD of
5.004 on the CCW fixture -- `daily_severity` at t = 3, by which point one arm is all-treated and
the other all-untreated by construction. A covariate affected by prior treatment is *supposed* to
differ there; the censoring weights were never built to remove that difference, and firing TT-16 on
it told the reader the weights had failed when they had not. Time zero is the only point at which
the assigned arms are comparable. The narrowing is not silent: the scope and the comparison are
printed in `balance_by_time.csv:comparison`, in the TT-16 message, in the drafted Results and in
the Figure 3 legend. On the MSM route nothing changed -- every covariate at every decision time is
still compared across observed treatment.

**If it still looks bad on your data**, the honest reading is usually one of: the treatment model is
misspecified (try adding an interaction or a spline in the strongest confounder); the risk set at
that decision time was too small for its own fit and fell back to the pooled model (check
`provenance/model_manifest.csv`, which records every per-time formula and every pooled fallback);
or the confounding really is that strong and positivity is marginal (check TT-12 and TT-14).

---

## B. Weight models: per-decision-time, with an events-per-variable fallback

**Symptom.** `provenance/model_manifest.csv` shows `pooled fallback for decision time(s) 3, 4` and
you expected a separate model at every time.

**Why.** Spec sec 5.2 specifies time-specific probabilities `d_it`. Pooling all times into one model
with a shared covariate slope is cheaper and always estimable, but it was measurably worse: on the
module's own fixture a pooled model with a saturated time factor left an absolute SMD of 0.58 at
time zero where a time-zero-only fit left 0.02. So the engine fits inside each decision time's own
risk set whenever that risk set can support it, and pools only where it cannot.

**The sufficiency rule is events-per-variable, not rows-per-variable.** A rare binary outcome --
almost always the censoring indicator -- has plenty of rows and almost no events, and a per-time fit
there is quasi-separated and produces weights in the hundreds. The rule is
`min(n_events, n_non_events) >= 10 * n_parameters`.

**Degenerate risk sets are handled separately, not pooled.** If the modelled indicator never varies
in a risk set -- a clone assigned an initiation window with a one-period grace *cannot* deviate at
period 0 -- the probability of the value actually observed is 1, the period contributes a weight
ratio of 1, and that time is excluded from the pooled fallback fit as well. Including it would put
an invariant `factor(.k)` level into the pooled model and separate it there, which is a real failure
this build hit on the CCW route.

---

## C. "MS_WEIGHT_FAILURE: perfect separation" on a model that looks fine

**Two different causes, two different fixes.**

**Cause 1 -- the detector was too strict.** A fitted probability that merely rounds to 1 in printed
output is not separation; a well-behaved logistic fit with a continuous predictor reaches 0.9995
routinely. The detector is now: a non-intercept coefficient above 15 in absolute value (an odds
ratio above three million), or a fitted probability at the double-precision boundary
(`< 1e-10` or `> 1 - 1e-10`).

**Cause 2 -- a structurally deterministic covariate in a CENSORING model.** In a clone-censor-weight
design, a clone that has already initiated inside the grace window cannot deviate by failing to
initiate, so prior treatment predicts "remains uncensored" with a zero cell and the coefficient runs
away. Two guards handle this:

- Censoring models are fitted **separately within each cloned arm** (Maringe 2020, PMID 32386426).
  Pooling the arms makes the assigned strategy a perfect predictor of who can deviate at all in some
  periods.
- Inside a censoring model, a term that perfectly (or quasi-perfectly) predicts the indicator is
  **dropped**, and the drop is recorded in `provenance/model_manifest.csv` as
  `[dropped as separating: .a_lag]`.

That guard is deliberately **not** applied to the treatment models. A covariate that perfectly
predicts treatment is a positivity violation, and silently dropping it would hide exactly the
failure TT-11 and TT-13 exist to surface.

**If your data really do have a separating treatment predictor**, the fix is a protocol decision,
not a modelling trick: restrict the eligible population to the region of overlap, coarsen the
covariate, or redefine the strategies. Do not remove the confounder.

---

## D. Clone-censor-weight and the grace-period immortal-time trap

**Spec pitfall 7, and a real bug caught on this module's own fixture.**

When a subject never initiates treatment, the naive implementation censors its clone at
`min(grace + 1, last_observed_period)`. The clamp is the bug. Consider a subject with a one-period
grace who dies in period 0: the clamp censors the clone at period 0, deletes the interval carrying
the event, and hands the initiation-window arm an artificially event-free head start. It also
manufactures separation in the censoring model, because "was censored at period 0" then becomes a
deterministic function of having a short follow-up.

**The rule: a clone deviates only if a period after the grace window was actually observed with the
subject still untreated.** Follow-up that simply *ends* inside the grace window is not a deviation.

The other half of the same discipline is compatibility at time zero: a subject is cloned only into
strategies compatible with its observed history at time zero. With a nonzero grace both arms are
compatible for a subject untreated at time zero, so an event during the grace period contributes to
both arms -- which is the point. With `grace_value: 0` the arms resolve immediately and each subject
is cloned into exactly one of them.

`tables/clone_flow.csv` records, per original person and strategy: whether the strategy was
compatible at time zero, how many periods the clone contributed, whether it was artificially
censored, and at which period. Read that table before believing a CCW result.

---

## E. Clone counts are not participant counts

`n_unweighted` in `tables/effect_estimates.csv` is always the **unique original-person count**,
never the clone count and never the person-period row count. On the module's CCW fixture that is
400 individuals producing 570 clones and 1,556 person-period rows; reporting 570 or 1,556 as the
sample size would overstate the evidence by 40% or 290% respectively. Figure 1's legend carries the
same warning in the reader's language.

The same rule governs resampling: the bootstrap resamples **original persons** (or sites), never
rows and never clones. Clone rows and sequential-trial memberships are correlated by construction,
and a row-level bootstrap on either is simply invalid (spec pitfalls 8 and 9).

---

## F. The bootstrap: truncation inside every replicate, and one interval per analysis

Spec pitfall 14. Truncation percentiles are re-estimated **inside every replicate**, from that
replicate's own weight distribution. Borrowing the original sample's cut points makes the
truncation step look deterministic and understates pipeline uncertainty. The same applies to the
whole pipeline: each replicate repeats eligibility/stacking or cloning, all weight models,
truncation, outcome fitting, standardization and the contrast. Bootstrapping only the final
regression (spec pitfall 15) is not implemented and is not reachable through the CLI.

The mandatory untruncated analysis shares **every** setting except truncation, and appears in
`tables/sensitivity_estimates.csv` as "Untruncated weights". If truncation changed the estimate
materially, that is the number to look at.

**No sensitivity row borrows another row's standard error (changed 2026-08-23).** Until then every
row of `tables/sensitivity_estimates.csv` carried the primary analysis's bootstrap SE, so "Site A
only" (133 individuals, 18 events) was printed with the same interval half-width as the full cohort
of 400 with 88 events -- a precision that subset does not have, disclosed only in the Figure 5
footnote. Each sensitivity analysis is now declared once, as a closure that produces both its point
estimate and every bootstrap replicate of itself:

- an analysis on the **primary sample** (untruncated weights, an alternative truncation rule, an
  alternative time form, competing event treated as censoring) is recomputed inside each primary
  replicate and reuses that replicate's weight fit, so it costs one extra outcome fit rather than a
  second bootstrap;
- an analysis on a **different sample** (a site restriction, an alternative grace window) runs its
  own bootstrap over its own units.

The row records `std_error`, `interval_method`, `bootstrap_replicates`, `bootstrap_successful` and
`resampling_unit`. A row whose own bootstrap does not clear the same 95% success rule TT-22 applies
gets an **empty interval** and `interval_method = "not estimated (...)"`; Figure 5 then draws no
whisker and prints "interval not estimated" for it. On the module's own fixture the honest Site A
half-width is 0.299 against the primary 0.153 -- twice as wide, which is the whole point.

The cost knobs are `sensitivity.bootstrap` (default `true`) and
`sensitivity.bootstrap_replicates` (defaults to the primary count). With `sensitivity.bootstrap:
false` the non-primary rows report "not estimated" rather than a borrowed interval.

---

## G. Competing events: three explicit choices, no default

`competing_event_action` is one of:

| Value | What happens |
|---|---|
| `competing_risk` | the curve is a discrete-time cumulative-incidence function built from BOTH cause-specific hazards, never `1 - Kaplan-Meier`. A second pooled-logistic model is fitted for the competing event, and both enter the survival factor |
| `censor` | the competing event is folded into censoring. Legitimate only as a named estimand choice; the engine also runs the `competing_risk` version as a sensitivity analysis and prints both |
| `composite` | outcome and competing event are combined into one endpoint |

If a competing event occurs in the data and none of these is declared -- in the configuration or via
a `competing_event=` token in the protocol -- the run stops with `MS_UNDEFINED_COMPETING_EVENT`.
Discharge is never silently treated as noninformative censoring for an in-hospital outcome
(spec pitfall 6): discharge *precludes* in-hospital death, so treating it as censoring changes the
question being answered, not just the precision.

When `competing_risk` is selected, the run automatically adds "Competing event treated as
censoring" to the sensitivity table. That comparison is not optional decoration -- Martinuka 2023
(PMID 36983933) is in the spec's citation table precisely because the choice can move a hospital
analysis materially.

---

## H. Deterministic fixtures: why the pseudo-random stream must be nonlinear

Spec sec 12 forbids random clinical values in the fixtures, and a fixture that depends on R's RNG
stream is not reproducible across R versions. So `tests/tte_testdata.R` generates its five
processes -- treatment, outcome, competing event, censoring, severity drift -- from a deterministic
index-mixing function.

**Two earlier versions of that function were linear, and both silently broke the fixture.**

- An additive-recurrence lattice, `frac(i * alpha + k * beta)`: successive periods of the same
  subject differ by a *constant shift*, so the treatment draw at period `k` and the severity-drift
  draw at period `k-1` were deterministically related. Result: no correctly specified propensity
  model could balance the covariates after period 0 -- absolute SMD 0.44 at decision time 2 when
  fitted with the exact data-generating model.
- A Lehmer/MINSTD chain: also linear, so the constant offset separating one stream from the next
  became a constant rotation. Result: `vasopressor = 1` implied `treatment = 1` exactly, i.e.
  perfect separation in the treatment model.

The current function is an index mix followed by four rounds of a quadratic-plus-linear map modulo a
24-bit prime, in exact double arithmetic. Cross-stream and cross-period correlations are all under
0.06 at n = 600, and every post-weighting SMD on the fixture is below 0.10.

**The lesson generalises:** if you build a deterministic fixture by offsetting a linear generator
per variable, your variables will be deterministic functions of each other, and the failure shows
up as "my correctly specified model does not balance" rather than as anything that looks like a
fixture bug.

---

## I. The spec's own section-12 fixture fires TT-11

`tt_syn_spec()` in `tests/tte_testdata.R` is the fixture written verbatim in
`research/phase3/P3-target-trial.md` section 12. Its `pattern_treatment` gives every subject
`treatment = 1` at day 2, so the day-2 risk set has no untreated comparator. That is not a
transcription error on this side -- the pattern is copied exactly -- and it makes the spec's own
core fixture the module's TT-11 (`MS_POSITIVITY_VIOLATION`) fixture, which happens to be precisely
the fixture TT-11 names ("make all treatment 1 on day 2"). The end-to-end scenarios therefore use
the generator, which has observed support at every decision time.

---

## J. "The figure looks fine but TT-27 failed"

TT-27 checks four things: every declared figure exists, every file is larger than 1 KB, and no
`Rplots.pdf` leaked into the caller directory or anywhere under the output tree. The third is the
one that catches real bugs. Every plot goes through `tt_render_figure()`, which opens an explicit
`grDevices::png(..., bg = "white", type = "cairo")` and then an explicit `cairo_pdf(..., bg =
"white")`, and closes each one. Any code path that draws without an open device makes R open the
default device, which in `Rscript` means a stray `Rplots.pdf` in whatever directory the caller
happened to be in.

The white background is not cosmetic either: a transparent PNG renders black in dark-mode viewers
and in image-based reviewer tooling.

---

## K. "MS_UNSAFE_LABEL: no publication-safe label was supplied for ..."

**Symptom.** A configuration that ran yesterday now stops at the very start with
`MS_UNSAFE_LABEL`, naming one or more columns, before any model is fitted.

**Why the run refuses instead of falling back.** The module displays the treatment, the outcome and
every declared covariate on reader-facing surfaces: the drafted prose, the balance figure's y-axis,
and `balance_by_time.csv:variable_label`. Before 2026-08-23 an absent label fell back to the raw
source column name, so a configuration with no `publication_labels:` block put `daily_severity
(t = 3)`, `age_group (t = 0)`, `baseline_score` and `vasopressor` down the Figure 3 y-axis -- while
the QC ledger recorded `TT-26 PASS -- no raw source column name reaches reader-facing output`, and
the drafted Methods, filling `{OUTCOME_LABEL}` from the same fallback, read "the outcome of the
outcome". Spec MUST 3 makes labels mandatory and forbids name guessing; the module now enforces
that before anything is fitted rather than guessing and then reporting a green tick.

**The fix in your configuration.** Give every displayed variable a label, keyed either by the
source column name or -- for the treatment and the outcome only -- by the role name:

```yaml
publication_labels:
  treatment: Invasive mechanical ventilation
  outcome: Death within 28 days
  age_group: Age group
  baseline_score: Baseline severity score
  daily_severity: Daily severity score
  vasopressor: Vasopressor use
```

`--labels 'a=A;b=B'` merges over that block. **A name mapped to itself is not a label**
(`daily_severity: daily_severity` still fails), which is the spec's own TT-26 fixture.

Two things did *not* change with it. Table 1 remains exempt from the raw-name scan -- naming source
columns is that table's purpose -- so the discipline there is on the protocol you supply, whose
`observational_mapping` cells are reproduced verbatim. And the scan itself is now unconditional: a
column having a label says nothing about what was actually displayed, so the rendered axis-label
vector and `variable_label` are scanned regardless. The axis labels handed to the scan are the same
object handed to the renderer, so the check and the figure cannot diverge.

---

## L. "MS_INVALID_CONFIG: unrecognised configuration key" -- and block sequences

**Unknown keys fail (changed 2026-08-23).** The configuration is validated against an exhaustive
schema before anything else happens, at the top level and inside every nested mapping, and an
unrecognised key stops the run with `MS_INVALID_CONFIG` naming the **dotted key path** and, when
the distance is small enough to be a typo, the declared key it most resembles. The harm this
prevents was measured on this module: `weighting.truncaton_upper: 0.90` used to run to completion,
exit 0, silently truncating at the default 1st/99th percentiles while the drafted Methods asserted
the 99th -- and nothing in `qc/`, `results.json` or `provenance/config_normalized.yml` mentioned
the dropped key. It now exits 1 with
`Unrecognised configuration key 'weighting.truncaton_upper'. Did you mean 'truncation_upper'?` and
writes no effect table. The one place arbitrary keys are still allowed is `publication_labels:`,
which is keyed by your own column and role names.

**Unknown command-line flags fail too.** `--force`, `--nonsense 7`, a misspelled `--overwrit true`,
`--test-mode` and a stray positional token all used to be swallowed with exit 0; each now stops the
run with `MS_INVALID_CONFIG` listing the documented flag set. A boolean flag given a non-boolean
value (`--quiet junkvalue`) is the same class of silent misparse and fails the same way. There is
no production `--force` (spec sec 8, MUST 30), and silently accepting one is worse than rejecting
it, because a user can believe it took effect.

The configuration reader is a deliberately small subset (spec sec 8): mappings, scalars, bracketed
scalar lists, and bracketed lists of bracketed scalar lists. It rejects block sequences (`- item`),
anchors, aliases, tags, merge keys, duplicate keys, tabs and backticked expressions. This keeps a
general YAML engine from becoming a hidden prerequisite and keeps executable content out of the
configuration entirely.

Practical consequence: strategy records are a **nested mapping keyed by `strategy_id`**, not a list:

```yaml
strategies:
  sustained_ventilation:
    label: Sustained invasive ventilation
    type: static
    rule: always_treat
```

Lists of scalars stay bracketed: `baseline_covariates: [age_group, baseline_score]`. The truncation
sensitivity grid is a bracketed list of bracketed lists:
`truncation: [[0.005, 0.995], [0.025, 0.975]]`.

---

## M. Reproducibility

Same seed, same inputs, same estimates -- the smoke test asserts it across two independent output
directories. The RNG kind is fixed to `L'Ecuyer-CMRG` and the seed, kind and the head of the RNG
state are recorded in `tables/bootstrap_summary.csv` and `provenance/config_normalized.yml`.

`MEDSTAT_TEST_MODE=1` reduces the executed bootstrap to 20 replicates and records
`production_eligible=false` in the bootstrap summary and `results.json`. It is not reachable from
the CLI and cannot produce final inference. Note that TT-21 still checks the number of replicates
**requested**, so a configuration asking for fewer than 500 fails even under test mode.

Three bootstrap counts exist and they are not interchangeable: **requested** (what the
configuration asked for, and what TT-21 checks), **executed** (what actually ran -- the private
test mode reduces this to 20), and **successful** (what produced the interval, after a replicate
whose resampled rare-event model failed to converge is discarded and recorded in
`qc/bootstrap_failures.csv`). `tables/bootstrap_summary.csv` carries all three. The drafted Methods
and Figure 4's legend print "**N successful of M**" rather than the requested count alone: the
acceptance run said "500" where 491 replicates had actually produced the interval.

---

## N. Things this module will not do for you

- It will not choose a grace period. A nonzero grace is a protocol attribute with a clinical
  justification, never inferred from observed treatment uptake (spec sec 4.3, Danaei 2018,
  Gaber 2024).
- It will not redefine a strategy after seeing the results. A strict strategy with little observed
  adherence answers a clear question with almost no support; the honest response is to report the
  support, not to loosen the definition (spec pitfall 16, Wanis 2023).
- It will not compute an E-value for a risk difference, and it qualifies a hazard-ratio E-value
  because a hazard ratio need not equal a risk ratio. An E-value is scale-specific and says nothing
  about selection bias, measurement error or model misspecification (spec pitfall 17).
- It will not treat a balance below 0.10 as proof of exchangeability. That threshold is a
  diagnostic convention, and Figure 3's legend says so in the reader's language.
- It will not install a package, reach the network, or write outside `--outdir`.
