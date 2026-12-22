---
name: hierarchical-endpoints
description: >
  Analyse a composite outcome whose components are ranked by clinical importance rather than
  weighted equally, by comparing every treatment participant with every control participant and
  walking the ranking until one of them wins: the win ratio, the win odds and the net benefit (win
  difference) computed together on every run with the number and percentage of unresolved ties, a
  level-by-level contribution table whose tie chain is checked to close exactly, a permutation
  sensitivity analysis over the ordering, the desirability-of-outcome-ranking (DOOR) probability
  with the lower-confidence-limit superiority rule that field uses instead of a P value, and days
  alive and free of an intervention by either difference in medians or proportional-odds
  regression. Use this whenever the outcome is a hierarchy of events rather than a single endpoint
  or an equally weighted composite - a trial whose primary endpoint is "death, then
  hospitalisation, then a symptom score", a reviewer asking for a win ratio, or any analysis whose
  denominator is a PAIR of participants rather than person-time. Trigger words: win ratio, 胜率比,
  优胜比, win odds, 胜率优势比, net benefit, win difference, 净获益, generalized pairwise
  comparison, GPC, 广义配对比较, hierarchical composite endpoint, HCE, 分层复合终点, 层级复合终点,
  Finkelstein-Schoenfeld, F-S test, 有序复合终点, DOOR, desirability of outcome ranking, 结局合意度
  排序, DOOR/RADAR, days alive and free of, ventilator-free days, 无呼吸机天数, ICU-free days,
  organ-support-free days, 无器官支持天数, unresolved ties, 平局, tie percentage, hierarchy
  permutation, 层级置换, stratified win ratio, 分层胜率比, WINS package, maraca plot, BuyseTest,
  win probability, probabilistic index. Also reach for this before analysing a
  clinically-ranked composite as a time-to-first-event outcome, which throws away the ranking and
  lets a symptom score count as much as a death; before quoting a bare win ratio with no tie
  percentage, which hides how much of the comparison it actually rests on; and before reading the
  wins at the second or third level as that component's treatment effect, which they are not. NOT
  for an equally weighted composite endpoint or a single time-to-event outcome (use
  survival-nonph or assoc-workflow), NOT for competing risks (use competing-risks - its
  denominator is person-time and its estimand is a hazard or a cumulative incidence), NOT for
  ordinal outcomes analysed as repeated measures over time (use longitudinal-change), and NOT for
  converting a win statistic into a risk ratio or a hazard ratio, which cannot be done and which
  this module refuses to print.
license: MIT
---

# A win ratio is not a risk ratio, and a hierarchy you cannot justify is not a hierarchy

An equally weighted composite endpoint says a death and a rehospitalisation are the same event.
A time-to-first-event analysis says whichever came first is the one that counts. Both are ways of
not deciding what matters, and a hierarchical composite endpoint is the decision: rank the
components by clinical importance, compare each treated participant with each control
participant, and stop at the first rank that separates them.

That buys a real gain and imports four specific hazards, all four of which this module refuses to
let through quietly.

- **The denominator becomes a pair.** `Nt x Nc` of them. A percentage in this analysis is a
  percentage of pairs, never of patients, and a win ratio has no interpretation as a risk
  reduction. There is no conversion; there is no "reduced events by (1 - WR)".
- **Ties vanish from the headline number.** The win ratio divides wins by losses and drops
  everything unresolved. In the published literature the median unresolved fraction was 23.8% and
  the maximum was 77.3% — a win ratio can rest on under a quarter of the comparisons — and about
  three quarters of trials never report it.
- **Only the top level means what it looks like.** Every lower comparison is made among pairs that
  tied above it. That subset is selected, and the balance of wins at level 2 is not the treatment
  effect on component 2.
- **The ranking is a modelling choice that four in five papers never explain.** 82.2% of reviewed
  trials say nothing about where their hierarchy came from.

Method basis: `references/method-basis.md` (estimands, the eight algebraic identities, engine
choice, the six recomputation anchors), `references/guardrails.md` (HE-01..HE-16 with sources),
`references/field-conventions.md` (what the literature actually does, and the four places this
module deliberately does not follow it), `references/citations.md` (28 verified PMIDs),
`references/open-issues.md`. Built against
`acceptance/exemplars/hierarchical-endpoints/PACK.md`, frozen 2026-08-27.

## The one thing to internalise

**All three win statistics are always computed, and the tie percentage is always printed, because
they answer different questions and only make sense together.** The win ratio is a ratio of wins
that ignores ties. The win odds splits the tied pairs evenly and is therefore pulled towards 1
exactly as far as the ties are frequent. The net benefit is the absolute difference and is the
only one of the three on a percentage-point scale. On this module's own anchor — the PARACHUTE-HF
level counts — they are 1.5364, 1.4077 and 16.93 percentage points on the same 212,520 pairs, with
19.9% of the pairs unresolved. Reporting the first number alone would leave the reader unable to
tell whether it rested on nearly all the comparisons or on a fifth of them.

`--estimand` and `--field` decide which one is called the headline and how the sentence is
phrased. Neither changes what is computed.

## Three routes, one command each

### 1. Win ratio, from participant records — `--analysis win-ratio`

```
Rscript skills/hierarchical-endpoints/scripts/run_hce.R \
  --analysis win-ratio --input trial.csv --outdir results/hce --prefix parachute \
  --labels labels.yaml --arm-col treatment --treat-level active --control-level placebo \
  --components 'name=Cardiovascular death,type=tte,time_col=t_cv,status_col=d_cv;name=Hospitalisation for heart failure,type=tte,time_col=t_hf,status_col=d_hf;name=Change in NT-proBNP,type=continuous,col=delta_ntprobnp,direction=lower-better' \
  --hierarchy-source clinical-severity --prespecified true \
  --tie-break-at-level time --timepoint 'week 24' --field cardiology
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="hierarchical-endpoints", args={"analysis": "win-ratio", "input": "trial.csv", "outdir": "results/hce", "prefix": "parachute", "labels": "labels.yaml", "arm-col": "treatment", "treat-level": "active", "control-level": "placebo", "components": "name=Cardiovascular death,type=tte,time_col=t_cv,status_col=d_cv;name=Hospitalisation for heart failure,type=tte,time_col=t_hf,status_col=d_hf;name=Change in NT-proBNP,type=continuous,col=delta_ntprobnp,direction=lower-better", "hierarchy-source": "clinical-severity", "prespecified": "true", "tie-break-at-level": "time", "timepoint": "week 24", "field": "cardiology"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

The hierarchy is declared as a list of levels, highest priority first, either inline (levels
separated by `;`, fields by `,`) or as a CSV via `--components-file` with the columns
`name,type,col,time_col,status_col,direction,min_diff,bins,order`. **Quote the whole
`--components` string** — the semicolon is a command separator in every shell this suite runs in.

Five component types mix freely: `binary`, `continuous`, `ordinal`, `categorical` (which needs an
explicit `order`, best to worst — a category has no natural ranking and this module will not
invent one) and `tte`. A continuous level can carry `min_diff` (a minimum clinically important
difference below which the level ties) or `bins` (cut points that turn it into a grade), but not
both: a threshold on top of a grading would be counting the same margin twice.

### 2. Win ratio, from a published count table — `--analysis win-ratio --format counts`

```
Rscript skills/hierarchical-endpoints/scripts/run_hce.R \
  --analysis win-ratio --format counts --input published_counts.csv \
  --outdir results/hce --prefix parachute_recompute --labels labels.yaml \
  --n-treatment 462 --n-control 460 \
  --hierarchy-source clinical-severity --prespecified true --reported-ci 1.28,1.82
```

Input is one row per level with `level, component, wins_treatment, wins_control`. There is no arm
column to label here, so the label map carries the two reserved keys `treatment:` and `control:`.
This is how you
check somebody else's numbers, and how a trial's own level counts become a table. **It produces no
confidence interval**, because a table of level totals does not carry the correlation between the
pairs one participant takes part in; `--reported-ci` carries the source's own interval through,
labelled as reported rather than recomputed.

### 3. DOOR — `--analysis door`

```
Rscript skills/hierarchical-endpoints/scripts/run_hce.R \
  --analysis door --input trial.csv --outdir results/hce --prefix dots \
  --labels labels.yaml --arm-col treatment --treat-level amoxicillin --control-level placebo \
  --door-col door_rank \
  --door-levels 'Alive, cured, no adverse event|Alive, cured, adverse event|Alive, not cured|Died' \
  --timepoint 'day 14'
```

Ranks are listed **most desirable first**; use `|` as the separator, since a rank definition
almost always contains a comma. The estimand is the probability that a randomly chosen treatment
participant has a more desirable rank than a randomly chosen control participant, ties counting a
half, with DeLong's interval on the logit scale. **Superiority is the lower confidence limit
exceeding 50%, not a P value**, and the drafted text never prints one for this route. `--radar` is
available and off by default, with a warning attached: a published simulation has RADAR concluding
placebo superiority (56%) on data where DOOR correctly favoured the active drug (41%).

### 4. Days alive and free of an intervention — `--analysis days-free`

```
Rscript skills/hierarchical-endpoints/scripts/run_hce.R \
  --analysis days-free --input icu.csv --outdir results/hce --prefix vfd \
  --labels labels.yaml --arm-col arm --treat-level protocolised --control-level usual \
  --dafx-col ventilator_free_days --death-col died_by_day28 \
  --dafx-method median-difference --intervention-label 'mechanical ventilation' \
  --timepoint 'day 28' --seed 20260827
```

`--dafx-method` has no default: `median-difference` (percentile bootstrap interval, Wilcoxon test)
and `proportional-odds` (`MASS::polr`) estimate different things and the literature uses both.
Death on or before the horizon is 0 days, the table footnote says so on every run, and a
participant flagged dead who carries non-zero free days is a typed refusal.

## Four declarations the module will not make for you

| Flag | Why it has no default |
|---|---|
| `--hierarchy-source` | 82.2% of published trials never say where the ordering came from; the reviewers who counted that call it the field's leading reporting defect |
| `--prespecified` | a post-hoc hierarchy is an exploratory result, and `false` forces the permutation sensitivity table and blocks switching it off |
| `--tie-break-at-level` | when both members of a pair had the event: `time`, `next-level`, or `tie`. 38% of trials never report the rule and the rest split 22 / 21 / 19 — there is no convention to inherit |
| `--stratum-weight` (with `--strata`) | `equal`, `MH-type`, `wt.stratum1`, `wt.stratum2` are four different estimators, and their intervals differ far more than their point estimates |

`--matched` and `--strata` are **orthogonal**: the first decides how pairs are formed, the second
how strata are combined. `--strata` accepts categorical variables only — a win ratio can be
stratified only by categorical variables — and a numeric column with more than ten distinct values
is refused with instructions to bin it.

## Engines

`--engine wins` (default) takes the point estimate, interval and P value from `WINS::win.stat`
v1.5.1 while this module's own kernel supplies the level-by-level decomposition; the two are
cross-checked and a disagreement in the win proportions aborts the run. On the WINS vignette
datasets the kernel reproduces the package **exactly**, including every level count and all four
stratum weightings.

`--engine native` uses the kernel throughout with a percentile bootstrap over participants,
resampled within arm and stratum (`--seed` mandatory). It is required for
`--tie-break-at-level tie`, for `next-level` on a time-to-event hierarchy, for
`--threshold-rule inclusive`, and for `--matched`. Expect its interval to differ from the WINS
interval in the second or third decimal — the package computes a separate asymptotic variance for
each statistic and those are not delta transforms of one another, so the module resamples rather
than guessing at them. The point estimates are identical. The native P value is read off the
bootstrap distribution (twice the smaller tail beyond the null, floored at 2/(B+1)), so it agrees with
the percentile interval printed beside it (C12).

**Missing component values force a choice.** WINS handles an incomplete record by deleting the
participant, which changes the analysed population without saying so, so `--engine wins` refuses
outright when any component value is missing. Either stop and deal with it (`--missing fail`) or
use `--engine native`, whose kernel records the pair as tied at the level it cannot resolve and
keeps everybody. Per-component missingness is tabulated on every run either way — only 4 of 45
reviewed trials reported it, and the reviewers named that a defect.

**One trap worth knowing**: WINS treats a threshold strictly (a difference must *exceed* it) and
BuyseTest treats it inclusively (a difference *equal to* it already counts). On
`survival::veteran` with a 20-day threshold that single operator moves the favourable proportion
from 0.3467604 to 0.3493180. `--threshold-rule` exposes the choice; `strict` is the default
because it matches the default engine, and `inclusive` is what a protocol saying "an improvement
of at least 5 points" actually means.

## Labels are mandatory

`--labels` (YAML, JSON, or a two-column CSV) must name both trial arms and every outcome category
and stratum level that reaches a reader. A missing entry is fatal before anything is computed, and
a release scan re-checks every rendered artifact for leaked column names, absolute paths and CLI
flag names before promotion. Component names come from the `--components` declaration and are
reader-facing text as written, so write them as they should appear in the table.

One trap: YAML 1.1 reads bare `Yes:` and `No:` keys as booleans. The module recovers the literal
spelling, but quoting them is clearer.

## Artifacts

For `--prefix study`, under `--outdir`:

```
tables/     study_hierarchical_composite.csv/.md   the primary outcome table, level by level
            study_level_contribution.csv/.md       where the hierarchy resolved the pairs
            study_win_statistics.csv/.md           the three statistics side by side
            study_hierarchy_sensitivity.csv/.md    permutations of the ordering
            study_component_missing.csv/.md        missingness per component
            study_component_summary.csv/.md        per-component analyses, participant denominator
            study_door.csv/.md                     DOOR route
            study_days_alive_and_free.csv/.md      days-free route
            study_effects.csv/.md                  the shared 20-column effect schema
figures/    study_win_statistic_forest.png/.pdf    F1, with per-arm winning-pair counts
            study_win_loss_tie_cascade.png/.pdf    F3, which level drove the result
            study_component_effect_forest.png/.pdf F2
            study_maraca.png/.pdf                  F4, opt in
            study_win_statistic_over_time.png/.pdf F5, opt in
            study_event_composite_forest.png/.pdf  F7, opt in
            study_door_distribution.png/.pdf       DOOR route
            study_days_alive_and_free.png/.pdf     days-free route
report/     study_methods.md, study_results.md     English drafts, numbers already filled in,
                                                   table titles and figure legends included
qc/         study_warnings.csv/.md                 HE-01..HE-16
            study_identity_checks.csv              the eight algebraic identities and their residuals
machine/    study_results.json                     the object every artifact renders from
provenance/ study_spec.yaml, study_session.txt, study_manifest.csv
```

Only the artifacts relevant to the selected route are produced, tables and figures are numbered in
the order they are actually produced, and everything is written to a staging directory and
promoted atomically. A failed run leaves nothing behind, not even an empty directory.

Diagnostics live in `qc/`, never in `tables/`. Output is English only.

## Interpretation notes

- **Say "pairs".** Every win and tie percentage in these artifacts has `Nt x Nc` as its
  denominator. The table footnote saying so is not optional and is emitted on every run.
- **Lead with the tie percentage when it is large.** Above 30% the guardrail flags it and suggests
  leading with the win odds or the net benefit instead.
- **Read only level 1 as a component effect.** For the rest, `tables/study_component_summary.*`
  gives ordinary per-component analyses on a participant denominator — which is why they are on a
  separate figure from the win statistics and must not be plotted with them.
- **A win ratio does not travel.** It depends on the censoring distribution and the length of
  follow-up. Do not compare it with another trial's win ratio, and do not pool it, without saying
  so. `--time-trajectory true` draws exactly how much of it moves with follow-up.
- **`p_untied = WR/(1+WR)`** is the one restatement that is arithmetically exact: "for a randomly
  chosen pair with a winner, the probability that the treated participant won was p%". The module
  writes that sentence itself.
- **The `n_events` column of the effect table carries the number of PAIRWISE COMPARISONS**, not a
  count of events. The table footnote and the CSV `notes` column both say so; this follows the
  suite convention for a shared column used with a non-literal meaning.

## Known limitations

1. **The asymptotic interval is not reimplemented.** WINS uses a different variance construction
   for each of the three statistics; `--engine wins` takes them from the package and
   `--engine native` resamples. There is no third option, and the two disagree in the second or
   third decimal by design.
2. **IPCW belongs to the package.** `--censoring ipcw` requires `--engine wins`.
3. **The counts route has no interval and says so.** Nothing is manufactured from level totals.
4. **Three of the six published hierarchy-permutation rows are not synthesised** — splitting a
   composite level, applying the paper's own definition of "severe", and re-expressing two levels
   as a single time-to-event outcome all need components the caller never declared. Declare them
   and run again.
5. **No covariate adjustment beyond stratification**, and stratification by categorical variables
   only. IPTW-style adjustment exists in WINS but is not wired up or validated here.
6. **Recurrent events are not supported.** One event per participant per component; collapse a
   recurrent-event level to a count and declare it as ordinal.
7. **`--matched` has no external worked example.** One of 21 reviewed win-ratio trials used it;
   the implementation is exercised for flag effectiveness, not against a published number.
8. **The maraca figure needs one shape**: one or more time-to-event levels followed by exactly one
   continuous level. Anything else is a typed refusal rather than a degraded plot.
9. **Large trials build large matrices.** The kernel materialises an `Nt x Nc` matrix per level;
   at 5000 per arm, prefer `--engine wins` or lower `--bootstrap-reps`.
10. **Package availability differs by R library.** `WINS` is a hard requirement for the default
    engine, `maraca` for F4, `survival` for the component hazard ratios and F7, `MASS` for the
    proportional-odds route. The module never installs a package and never reimplements one's
    estimator. See `references/open-issues.md` for the current native-versus-container split.

## Citations

The full verified ledger is `references/citations.md` (28 PMIDs, every one checked against title,
journal, year and DOI). The load-bearing ones:

- Win ratio guidance. JAMA 2026. PMID 41604184. Ties, the level-1-only interpretation rule,
  matching and stratification declarations, follow-up dependence.
- Scoping review of 92 hierarchical composite trials. JAMA Netw Open 2026. PMID 42518231. Every
  frequency count this module's defaults rest on.
- PEERLESS. Circulation 2024. PMID 39470698. The forest-plot grammar and a recomputation anchor.
- EMPULSE. Eur Heart J 2023. PMID 36254693. Stratification is categorical only.
- PARACHUTE-HF. JAMA 2026. PMID 41335448. The primary recomputation anchor.
- BOREAS/NOTUS. Chest 2026. PMID 41794122. The permutation sensitivity set and the untied-pair
  probability wording.
- DOTS and FAST. JAMA 2025 / 2026. PMIDs 40802264, 41999287. The DOOR superiority rule.
- DOOR/RADAR simulation. Am J Epidemiol 2025. PMID 39049448. Why RADAR is off by default.
- Hierarchical composite endpoints in critical care. Am J Respir Crit Care Med 2024. PMID 38285595.
- Cui Y, Huang B. WINS 1.5.1. CRAN, DOI 10.32614/CRAN.package.WINS. The default engine.
