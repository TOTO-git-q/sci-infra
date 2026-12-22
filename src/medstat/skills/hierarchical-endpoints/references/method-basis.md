# Method basis — hierarchical composite endpoints

Everything below traces to `acceptance/exemplars/hierarchical-endpoints/PACK.md`
(frozen 2026-08-27) or to a package's own documentation. Numbers quoted here are
the ones the smoke test asserts.

---

## 1. What the estimand is

The unit of analysis is a **pair**: one participant from the treatment group and
one from the control group. A pair is resolved by walking the declared hierarchy
of components from the highest clinical priority downwards and stopping at the
first level that separates them. A pair that reaches the bottom without a winner
is a **tie**.

With `Nt` treated and `Nc` controls compared all-versus-all there are `Nt x Nc`
pairs. Let

- `Pt` = proportion of pairs won by the treatment group,
- `Pc` = proportion won by the control group,
- `Ptie = 1 - Pt - Pc`.

The three statistics, verbatim from the WINS v1.5.1 vignette (section
*Notation*):

```
Win ratio    WR = Pt / Pc
Net benefit  NB = Pt - Pc
Win odds     WO = (Pt + 0.5 (1 - Pt - Pc)) / (Pc + 0.5 (1 - Pt - Pc))
```

All three are computed on every run. The `--estimand` switch selects which one
is the headline; it never selects which ones exist. That decision follows the
scoping review of 92 hierarchical-composite trials (PMID 42518231), which
recommends presenting the family together, and the WINS vignette's own position:
one statistic is enough for a design, but "presenting all together can give a
more detailed picture".

### The identities the module enforces

Eight algebraic relations follow from those definitions, and the module checks
all of them on every run (`qc/<prefix>_identity_checks.csv`, tolerance 1e-9):

1. `Pt + Pc + Ptie = 1`
2. `WR = Pt/Pc`
3. `NB = Pt - Pc`
4. `WO = (Pt + Ptie/2)/(Pc + Ptie/2)`
5. `Ptie = 0` implies `WR = WO` exactly
6. `NB = 0` if and only if `WR = 1` if and only if `WO = 1`
7. `Ptie > 0` puts `WO` strictly between 1 and `WR`
8. the probability that the treatment participant wins an untied pair is
   `WR/(1+WR) = Pt/(Pt+Pc)`

**They do not hold for `--stratum-weight wt.stratum1` or `wt.stratum2`.** Those
two average the stratum-specific *statistics*, and an average of ratios is not
the ratio of the averages. The check is recorded but not enforced there, and the
`enforced` column of the identity file says which case applied.

A useful consequence of (4): the win odds is a function of the net benefit
alone, `WO = (1 + NB)/(1 - NB)`. The DOOR probability is the same quantity
rescaled, `P(more desirable) = (1 + NB)/2`, which is why the DOOR route and a
single-ordinal-component win-ratio run agree to machine precision (asserted in
the smoke test).

---

## 2. Component types and how a level is decided

Five types, mixed freely in one hierarchy. The distribution across 345
components in the scoping review was binary 53.3%, continuous 27.5%,
time-to-event 11.9%, ordinal 3.2%, categorical 3.2%.

| Type | Declaration | Rule at that level |
|---|---|---|
| `binary` | `col`, `direction` | the participant without the unfavourable event wins |
| `continuous` | `col`, `direction`, optional `min_diff`, optional `bins` | the better value wins if the difference clears the threshold |
| `ordinal` | as continuous | same, on the ordered score |
| `categorical` | `col`, `order` (best to worst) | the better-ranked category wins |
| `tte` | `time_col`, `status_col`, optional `min_diff` (tau) | the participant observed beyond the other's event time wins |

Every component is normalised internally so that **larger is better** before
anything is compared. That is what lets the module's own kernel and the WINS
engine be handed byte-identical numbers, and it is why a binary component is
recoded to 1 = favourable rather than negated.

A `categorical` component has **no** default order. Declaring one would be
inventing a clinical judgement, so a missing `order` is a typed refusal.

### The time-to-event rule and comparable follow-up

A time-to-event level awards a win only when the surviving member of the pair
was observed **beyond** the other member's event time. A pair in which one
participant's follow-up is shorter than the other's event time is recorded as
tied at that level and carried down. This is the rule the exemplar trials state
verbatim ("based on similar observation time", PMID 38599221) and it is what
WINS implements.

### The threshold rule, and a real disagreement between two packages

`--threshold-rule` exists because WINS and BuyseTest do not agree:

- **WINS** counts a difference only when it **exceeds** tau (`>`).
- **BuyseTest** counts a difference **equal to** the threshold (`>=`).

On `survival::veteran` with a 20-day threshold the two conventions give
favourable proportions of 0.3467604 and 0.3493180 respectively — a real 0.26
percentage-point difference from a single comparison operator. The module
defaults to `strict` (the WINS convention, matching its default engine) and
offers `inclusive`, which is what a protocol saying "an improvement of at least
5 points" actually means. A threshold of zero is always strict: under
`inclusive` a zero threshold would award every exactly-equal pair to the
treatment group.

### Breaking a tie at a level where both had the event

`--tie-break-at-level` has **no default**. Among the 92 reviewed trials, 38.0%
never reported what they did, and among those that did the three options split
22 / 21 / 19 — there is no majority convention to inherit. The three values:

- `time` — the later event wins (needs a component that carries a time)
- `next-level` — no winner here, the pair is carried down
- `tie` — the pair is closed as tied and never reaches a lower component

`tie` cannot be expressed in WINS, and `next-level` cannot be expressed in WINS
*on a time-to-event component*; both route to `--engine native` with a typed
message rather than being silently converted.

---

## 3. Stratification and matching are orthogonal

`--matched` decides how pairs are **formed** (all-versus-all, or only within a
matched set). `--strata` decides how stratum-specific results are **combined**.
They are separate parameters, not three choices on one dial. Published practice
is 90.5% unmatched, which is the default; stratification is nevertheless routine
in cardiovascular trials, which is why it is not folded into the same switch.

`--strata` accepts categorical variables only. A win ratio "can be stratified
only by categorical variables" (PMID 36254693, verbatim); a numeric column with
more than ten distinct values is refused with instructions to bin it first.

Four weighting schemes, all reproduced from WINS v1.5.1 and all asserted against
its vignette output on `data_mix_stratum`:

| `--stratum-weight` | Weight | How it is applied | Vignette win ratio |
|---|---|---|---|
| `equal` | `1/M` | to the win **counts**, ratio taken after | 2.296 |
| `MH-type` | `(1/N_m)/sum(1/N)` | to the win **counts** | 2.294 |
| `wt.stratum1` | `N_m/sum(N)` | to the stratum **statistics** | 2.299 |
| `wt.stratum2` | `E_m/sum(E)` | to the stratum **statistics** | 2.303 |

`N_m` is the number of participants in stratum `m` (both arms). `E_m` is the
number of participants in stratum `m` with at least one time-to-event component
event; with no time-to-event component it falls back to `N_m`, which makes
`wt.stratum2` coincide with `wt.stratum1`. These are four **different
estimators**: note that the intervals differ far more than the point estimates
(1.776–2.966 for `equal` against 2.057–2.570 for `wt.stratum1`). That is why
`--stratum-weight` is mandatory whenever `--strata` is given.

---

## 4. Engines

### `--engine wins` (default)

Point estimates, confidence intervals and two-sided P values come from
`WINS::win.stat` (v1.5.1). The module's own kernel runs alongside it to produce
the level-by-level decomposition, and the two are cross-checked: for an
unadjusted, unstratified analysis the kernel's win proportions must match the
engine's or the run aborts with `MS_ENGINE_DISAGREEMENT`. In development they
matched **exactly** on all three vignette datasets, including every
level-by-level count.

The tolerance is stated in **pairs**, not in floating-point epsilon, because
that is the unit the two implementations can differ in: a win proportion is a
whole number of pairs over the number of pairs, so a k-pair discrepancy is
k/N_pairs. The allowance is `max(4 pairs, N_pairs / 10,000)`. It exists for one
situation: a `min_diff` threshold on a column with a decimal scale puts pairs
exactly **on** the boundary, and the kernel and WINS form the difference in a
different order, so the last bit of those pairs can fall either way (measured:
3 pairs in 174,300, 1.7e-5, on a 3-decimal NT-proBNP column with a `--endpoints`
`min_diff = 0.25` field). A genuine disagreement -- a different tie-break rule, a
different walk of the hierarchy, a swapped arm -- moves the win proportion by
whole percentage points, two to four orders of magnitude above the allowance,
and is still stopped.

The cross-check is deliberately skipped for `--censoring ipcw` (which reweights
pairs, so its win proportions are not the raw counts) and for a stratified pool.

### `--engine native`

The module's own kernel throughout, with a **percentile bootstrap over
participants**, resampled within arm and within stratum. Required for
`--tie-break-at-level tie`, for `--tie-break-at-level next-level` on a
time-to-event hierarchy, for `--threshold-rule inclusive`, and for `--matched`.
`--seed` is mandatory: an unreproducible interval is not an interval.

**Why the interval is resampled and not derived.** WINS computes a separate
asymptotic variance for each of the three statistics, and they are not
delta-method transforms of one another — on `data_tte` its win-odds interval is
narrower than the delta transform of its own net-benefit interval. Reimplementing
that family of variance formulas from the outside would be guessing at three
different papers' conventions, so the module does not: it resamples instead, and
says so on every artifact. Expect the native interval to differ from the WINS
interval in the second or third decimal. The point estimates are identical.

IPCW is not reimplemented in the kernel; `--censoring ipcw` requires
`--engine wins`, and WINS in turn requires **every** component to be
time-to-event for that method — a mixed hierarchy is refused before the package
is called rather than after.

### Missing values split the two engines

WINS deletes any participant with an incomplete record. That is a silent change
to the analysed population, so `--engine wins` refuses when any component value
is missing and names the two acceptable resolutions: `--missing fail`, or
`--engine native`, whose kernel treats an unresolvable level as a tie for that
pair and keeps every participant. Either way the per-component missingness table
is produced.

### `--format counts`

Recomputes the win statistics from a **published** level-by-level count table.
No participant records are seen, so **no confidence interval is possible**: an
interval needs the correlation between the pairs a single participant takes part
in, and a table of level totals does not carry it. The interval is withheld and
said to be withheld; `--reported-ci` carries the source publication's own
interval through, labelled as reported rather than recomputed.

---

## 5. The other two routes

### DOOR

The estimand is the probability that a randomly chosen treatment participant has
a **more desirable** rank than a randomly chosen control participant, with equal
ranks contributing one half. The interval is DeLong's variance for a probability
index with ties, computed on the logit scale so the bounds stay inside 0 and 1.

**Superiority is judged by the lower confidence limit exceeding 50%, not by a P
value** (PMIDs 40802264 and 41999287, both Methods sections). The drafted text
never states a P value for this route.

`--radar` re-ranks within a DOOR rank by a secondary variable (typically days of
exposure). It is off by default and carries a mandatory warning: a published
simulation (PMID 39049448) shows RADAR giving placebo a greater-than-50%
probability of the better outcome (56%) on data where DOOR correctly concluded
amoxicillin was efficacious (41%).

### Days alive and free of X

Not a pairwise comparison. Two routes, and `--dafx-method` has no default
because the literature uses both:

- `median-difference` — difference in medians with a percentile bootstrap
  interval and a Wilcoxon rank-sum test
- `proportional-odds` — `MASS::polr`, reporting the odds ratio for a higher
  number of free days

Participants who died on or before the horizon are assigned **0 days**, and the
table footnote says so on every run. A participant flagged as dead who carries a
non-zero number of free days is a typed refusal, not a silently inconsistent
row.

---

## 6. Recomputation anchors

Frozen in PACK section 5 and asserted in `tests/run_smoke_test.R`.

| Anchor | What | Tolerance |
|---|---|---|
| A | PARACHUTE-HF level counts (38781/37225, 16438/14664, 47867/15208 over 462 x 460 pairs) give WR 1.5364, WO 1.4077, NB 0.16934, and a tie chain of 136514 / 105412 / 42337 | 0.0005 / 0.0005 / 0.00005; the chain is exact |
| B | WINS v1.5.1 vignette output on `data_binary`, `data_continuous`, `data_tte` unadjusted and with IPCW, plus the four stratum weights | printed digits, exactly |
| C | the eight identities on 300 random count triples | 1e-9 |
| D | six published trials recomputed from their own reported numbers | 0.005 on the win ratio |
| E | `maraca::maraca(hce_scenario_a, compute_win_odds = TRUE)$win_odds` = 1.643265 (1.416117–1.906848) | seven significant figures |
| F | BuyseTest 3.3.9 `overview` vignette on `survival::veteran`: favourable 0.3777905 (0.2874747–0.477467), half-neutral win ratio 0.8388127 (0.5704361–1.233454); and the module kernel reproducing BuyseTest's Gehan proportions | seven significant figures / 1e-7 |

Anchor A carries a trap that is asserted as such: the paper's *stratified* win
ratio is 1.52, the unstratified recomputation is 1.5364. An unstratified run
printing 1.52 would be estimating something else, so the test asserts the
unstratified value **and** the absence of the stratified one.

Anchor F is the cross-package check: the module's kernel with
`--threshold-rule inclusive` reproduces BuyseTest's Gehan scoring exactly, while
`strict` does not — which is the packages' `>=` versus `>` disagreement showing
up as a measurable difference rather than as a footnote.
