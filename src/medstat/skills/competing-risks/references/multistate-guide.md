# Multistate mode (`--multistate`) - full reference

Read this when you are actually running `--multistate` and need the whole flag table, the reason a
guard fired, or the numbers the engine is validated against. `SKILL.md`'s multistate section is the
short version.

Built to `acceptance/exemplars/multistate/PACK.md` (frozen 2026-08-28), whose corpus is 15
close-read papers, 28 full-text application papers used as the frequency denominator for every
convention decision, and 7 methods/tutorial papers used to break ties. Every default below either
follows the corpus majority or is one of the three places the PACK deliberately departs from it,
each with its source line.

---

## 1. Input shapes

Three shapes are accepted; the flags you supply decide which one is read, and the shape decides
which engines are available.

| Shape | Flags | What it is | Engines |
|---|---|---|---|
| **counting process** | `--ms-tstart --ms-tstop --ms-event --ms-istate` (plus `--ms-censor-label`, default `(censored)`) | one row per (participant, interval); `--ms-event` names the state entered at the end of the interval, or the censoring label | mstate, flexsurv, survival |
| **mstate long** | `--ms-tstart --ms-tstop --ms-status --ms-from --ms-to` | `mstate::msprep()`'s output: one row per (participant, interval, candidate transition), `status` = 1 for the transition actually taken | mstate, flexsurv, survival |
| **panel** | `--ms-time --ms-state` | snapshots of the state at arbitrary observation times; the transition times themselves are unknown | msm only |

The first two are inter-convertible without loss and both are built internally, so an exact-time
dataset can go to any of the three exact-time engines. Panel data cannot: not knowing when a
transition happened (or whether one happened at all between two visits) is a real information loss,
not a formatting difference. `flexsurv`'s own vignette draws that line:

> "Note **panel data are not considered here** ... Multi-state models for that type of data (and
> also exact event times) can be fitted with the **msm** package for R, but are restricted to
> (piecewise) exponential event time distributions. **Knowing the exact event times enables much
> more flexible models**, which flexsurv can fit."

`--ms-id` is always required. `--ms-states` sets the state ORDER, which matters: states are laid
out left to right by increasing severity with the absorbing state(s) last, and that order is also
the default stacking order for the occupation-probability figure. Without it, states sort
alphabetically.

The transition structure of the model is read from the data (every distinct from-to pair present).
The one exception is `--ms-qmatrix`: when you supply an initial intensity matrix, its non-zero
off-diagonal entries DEFINE the model, and anything observed outside it becomes an excluded
transition that guard G-2 reports. That is exactly how the msm manual's own cav example behaves -
it forbids the 44 State1->State3 and 4 State3->State1 moves that are in the data.

---

## 2. Engine routing (`--engine`, default `auto`)

The exemplar corpus is a dead heat: `msm` 9/28, `mstate` 9/28, `flexsurv` 4/28, `survival` 1/28.
A tie at the application layer, so the PACK escalated to the methods layer, which does not name a
winner either - it names a DIVISION OF LABOUR by data shape. `auto` implements that division and
prints its reasoning:

| Situation | Engine | What it does |
|---|---|---|
| exact transition times | `mstate` | non-parametric Aalen-Johansen occupation probabilities from a transition-stratified Cox baseline; `expand.covs()` + `strata(trans)` for transition-specific hazard ratios |
| exact transition times, `--ms-clock reset` | `flexsurv` | parametric transition distributions (`--ms-dist`, default weibull); clock-forward uses `pmatrix.fs()`, clock-reset simulates with `pmatrix.simfs()` (`--ms-sim-m`, default 1000) |
| panel / intermittently observed | `msm` | continuous-time Markov transition intensities; occupation probabilities from `pmatrix.msm()`, hazard ratios from `hazard.msm()`, plus mean sojourn and total length of stay |
| exact times, native `survival` route | `survival` | `survfit(..., id=, istate=, p0=)` multistate Aalen-Johansen; `coxph(..., id=, istate=)` for per-transition coefficients; `survcheck()` for the transition-count table |

Asking for an engine the shape cannot support is a typed refusal (`MS_MS_ENGINE_SHAPE`), not a
silent fallback. So is `--ms-clock reset` on an engine whose estimator is clock-forward
(`MS_MS_CLOCK_ENGINE` - `mstate::probtrans()` and `survfit()`'s multistate AJ both are).

---

## 3. Full flag table

### Required

| Flag | Notes |
|---|---|
| `--multistate` | enters this mode; nothing below has any effect without it |
| `--data PATH` | CSV or `.rds` |
| `--ms-id NAME` | participant identifier |
| `--ms-clock forward\|reset` | **no default** (`MS_MS_MISSING_CLOCK`). See section 4 |
| `--ms-timepoints t1,t2,...` | times at which occupation probabilities are reported |

### Shape

`--ms-tstart` `--ms-tstop` `--ms-status` `--ms-from` `--ms-to` `--ms-event` `--ms-istate`
`--ms-censor-label` `--ms-time` `--ms-state` (see section 1).

### Model

| Flag | Default | Effect |
|---|---|---|
| `--engine auto\|mstate\|msm\|flexsurv\|survival` | `auto` | section 2 |
| `--ms-covariates a,b,c` | none | transition-specific hazard ratios (T-2) |
| `--exposure NAME` | none | which covariate the T-2 footnote names as of primary interest |
| `--ms-states 'A,B,Death'` | alphabetical | state order = severity order = default stack order |
| `--ms-group NAME` | none | occupation probabilities and length of stay estimated separately per group; the group fit is deliberately covariate-free (the group variable is usually also in `--ms-covariates`, which would make the within-group model rank-deficient) |
| `--ms-horizon H` | `max(--ms-timepoints)` | length-of-stay restriction horizon |
| `--ms-time-units TEXT` | none | label only |
| `--ms-dist NAME` | `weibull` | flexsurv distribution |
| `--ms-qmatrix 'r1;r2;...'` | `msm::crudeinits.msm()` | msm initial intensities; also defines the permitted transitions |
| `--ms-deathexact STATE` | none | msm: a state whose entry time is known exactly |
| `--ms-sim-m N` | 1000 | flexsurv clock-reset simulation size |
| `--ms-exclude-reason TEXT` | none | why the observed-but-not-modelled transitions were left out (G-2) |
| `--ms-sparse-threshold N` | 10 | transitions with fewer events are flagged by G-3 |
| `--test-markov` | off | `markovMSM::AUC.test`; typed refusal with an install pointer when absent |
| `--ms-cohort-simulation` | - | refused (G-10) |

### Tables and text

| Flag | Default | Effect |
|---|---|---|
| `--hr-display table\|forest\|both` | `table` | the wide T-2 layout, the faceted forest, or both. `table` is the default because the wide table holds every origin state x every covariate at once, whereas a forest grid fragments into unreadable panels past ~10 transitions; every corpus paper that used a forest had a single exposure |
| `--los` / `--no-los` | ON | expected length of stay (T-4) |
| `--los-caliber full\|alive` | `full` | `full` accrues post-absorption time to the absorbing state, so the state-wise times sum exactly to the horizon; `alive` stops the clock at absorption |
| `--los-boot N` | 200 (50 for `--engine flexsurv`) | subject-level bootstrap resamples behind the length-of-stay confidence intervals. The integral of an occupation-probability curve has no closed-form variance, and the corpus's own methods paper says so in as many words ("CIs of all these estimands [were obtained by] bootstrapping", 40315144), so the interval is a percentile bootstrap and the footnote prints the n it actually achieved. One draw of subjects is shared by every `--ms-group` level, which is what makes the Difference column's interval meaningful. `0` turns the intervals off and the footnote says which step is missing |
| `--effect-phrasing narrative\|juxtaposed` | `narrative` | `narrative` = the PLoS/Lancet form ("a 14% higher hazard rate (HR 1.14, 95% CI [1.03,1.27])"); `juxtaposed` = the JAMA form ("hazard ratio [HR], 0.92; 95% CI, 0.86-0.98"). Never mix them in one manuscript |
| `--ci-sep dash\|to\|comma` | `dash` | the corpus splits 11/4/4, and the choice is journal-bound rather than methodological, hence a switch |

### Figures

| Flag | Default | Effect |
|---|---|---|
| `--reverse-style arrow\|dashed` | `arrow` | how a backward (recovery) transition is drawn |
| `--arrow-counts` / `--no-arrow-counts` | **ON** | observed transition counts on the arrows |
| `--arrow-rates` | off | also the rate per 1000 person-time units |
| `--state-colors` or `--state-colors 'A=#hex;B=#hex'` | off | colour-codes the state boxes (borders - `statefig()` has no fill argument) |
| `--occprob-style stacked\|lines\|contrast` | `stacked` | `contrast` plots the between-group difference and needs a 2-level `--ms-group` |
| `--stack-layout stacked\|mirrored` | `stacked` | two groups above each other, or mirrored face to face |
| `--stack-order 'Death,B,A'` | severity, worst at the bottom | bottom-to-top band order. Not a cosmetic setting: adjacent bands read together are the cumulative incidence of the corresponding composite state, so a deliberate order buys the reader an extra quantity for free |
| `--swimmer` | off | individual trajectories; dotted before / solid in / dashed after the target state, blue entry, red exit, black terminal event |
| `--sankey` | off | start-state to end-state flows, width proportional to the number of participants |

### Output

`--outdir` `--prefix` `--seed` `--labels` / `--labels-file` `--force`. `--spec` is a legacy
(competing-risks) input and is refused here.

---

## 4. The time scale is not optional

`--ms-clock` has no default because it is the model's main assumption, and because the corpus shows
what happens when a default exists: 20 of 28 papers never state which time scale they used.

- **clock-forward (Markov)**: transition hazards are indexed by time since study entry.
- **clock-reset (semi-Markov)**: transition hazards are indexed by time spent in the current state.

The consequences of a violated Markov assumption depend on WHICH quantity you want, and that
asymmetry drives this module's defaults:

> "the consequences ... **depend on the quantity of interest, namely transition rates, transition
> probabilities, or state occupation probabilities** ... **Although the Aalen-Johansen estimator may
> not provide consistent estimates of transition probabilities ... in non-Markov models, it does
> yield consistent estimates for state occupation probabilities.**"

So the default primary absolute-risk output is the state OCCUPATION probability, which survives the
violation, rather than a transition probability conditional on occupying an intermediate state,
which does not. When a test does reject the assumption, the corpus's own standard response is to
move to a clock-reset model - which is what `--ms-clock reset` gives you.

`--test-markov` is a switch, not a default: exactly 1 of the 28 corpus papers actually ran a test
(and it rejected). The switch uses `markovMSM::AUC.test`, the only implementation with a worked
precedent in the corpus. If that package is not installed, the flag gives a typed
`MS_MISSING_PACKAGE` refusal that names it and restates the occupation-vs-transition asymmetry
above, rather than skipping quietly.

When the test does run, the drafted Methods paragraph reports the verdict and the smallest local
test P value, and — if the assumption is rejected — carries the corpus's own response sentence
verbatim (42640878): *"Because the Markov assumption did not hold, we adopted semi-Markov
('clock-reset') models as a clinically interpretable and parsimonious extension that assumes that
the time scale depends on the time spent in the previous state."* That sentence is now tied to the
test result; it is not emitted merely because `--ms-clock reset` was passed. The test needs exact
transition times (it compares the Aalen-Johansen estimator with its landmark version), and a
failure inside `AUC.test` is recorded as a note in `qc/` rather than aborting the run.

---

## 5. Guards G-1..G-10

Written to `qc/<prefix>_ms_guards.{md,csv}`. Each rule exists because a corpus paper does it, not
because it seemed prudent - rules without a source line were not admitted.

| Rule | Fires when | Blocking |
|---|---|---|
| **G-1** | state occupation probabilities do not sum to 1 at some (starting state, time), tolerance 1e-9 | **yes** - this is a structural identity, not an estimate; a violation means the engine is wrong |
| **G-2** | transitions observed in the data are not permitted in the model and no `--ms-exclude-reason` was given | no |
| **G-3** | a permitted transition has fewer than `--ms-sparse-threshold` events; its hazard ratios get the "confidence intervals are wide, read no pattern into them" sentence and are kept out of the highlighted Results sentences | no |
| **G-4** | a transition starts from an intermediate state, so its hazard ratio conditions on a post-baseline variable | no |
| **G-5** | always states that no multiple-comparison correction was applied - once in Methods, once in the T-2 footnote | no |
| **G-6** | simultaneous (same participant, same time) transition records were detected | no |
| **G-7** | gaps between observation intervals were detected; state occupancy across a gap is carried forward and the rule has to be stated | no |
| **G-8** | always records the declared time scale | no |
| **G-9** | the transition-count table's row identity fails | **yes** |
| **G-10** | always states that CEA / decision-analytic Markov cohort simulation is out of scope | no |

A blocking guard withholds the draft unless `--force` is given, exactly as the CR-01..CR-06 rules
do on the competing-risks side.

Separately, when the transition structure IS a competing-risks structure (one transient state,
several absorbing states, no return), the guard report says so and points back at the csHR/sdHR
half of this module. The state occupation probabilities in that case ARE the cumulative incidence
functions; the smoke test asserts the two halves agree numerically.

---

## 6. Numeric anchors

The engine is validated end to end - through the CLI, not by calling the packages directly -
against four published, reproducible examples. Every one of these runs in
`tests/run_smoke_test.R` section 8.

| Anchor | Source | Checked |
|---|---|---|
| **A** | `msm` 1.8.2 manual, `cav` (heart transplant, 4 states, reversible, panel) | `statetable.msm()` 12 cells; -2 log-likelihood 3968.798; q12 0.12787 / q21 0.22512 / q34 0.30648; `pmatrix.msm(t=10)` row 1 = 0.30940656 / 0.09750021 / 0.08787255 / 0.5052207 and its row sum; `sojourn.msm()` 5.869552 / 1.644897 / 2.287819; `totlos.msm()` 8.815917 / 2.229817 / 1.747804 and `Inf` for the absorbing state; G-2 reporting the 44 and 4 forbidden moves |
| **B** | `mstate` tutorial (Putter), `ebmt3` (illness-death) | `events()` 1169 / 458 / 383, no-event 577, total entering 2204; row identity per origin; long table 5577 rows with 2010 events; the tutorial's own c2 coefficients tcd.1 0.429071, dissub2.1 -0.297240, age2.3 0.562484, pr -0.378633 |
| **C** | `flexsurv` multistate vignette, `bosms3` (clock-forward Weibull) | `pmatrix.fs(t=5)` row 1 = 0.3042199 / 0.2521696 / 0.4436105 and `t=10` = 0.09117016 / 0.12047936 / 0.7883505, plus both row sums |
| **D** | `survival` package vignette, NAFLD (5 states, counting-process form) | `survcheck()` transitions table 10 cells and the censored column 5705 / 4567 / 3687 / 2220; the eight pure counting identities (6186 transitions, 17549 identifiers, and the four column sums 1829 / 1913 / 1080 / 1364) |

Tolerances: transition and occupation probabilities 1e-6 absolute; the structural sum-to-one
identity 1e-9; hazard ratios 1e-4 relative; counts exact.

Three engines (`msm`, `mstate`, `flexsurv`) independently produce a row-sums-to-one transition
probability matrix, and a fourth (`survival`) contributes a pure counting identity - which is why
these four anchors together, rather than any single one, are the correctness evidence.

---

## 7. Anything a legacy command does is unchanged

`--multistate` branches out of `run_cmprsk.R` before any competing-risks argument is validated and
before any output directory is created, and the multistate packages are loaded lazily inside that
branch. A command line without `--multistate` therefore produces byte-identical output to the
version of this module that existed before the multistate engine was added - `tests/legacy_baseline_manifest.csv`
records the md5 of every file eight representative legacy commands produced beforehand, and the
smoke test compares against it (plus a portable check that appending every multistate-only flag to
a legacy command changes nothing).
