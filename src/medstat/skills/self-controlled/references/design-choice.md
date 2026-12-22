# Which member of the self-controlled family, and what its reference period means

Source: exemplar pack `acceptance/exemplars/self-controlled/PACK.md`, sections V-1 (routing), V-5
(reference-period direction) and V-4 (estimation engines). Every row below carries the exemplar or
methods source it comes from.

---

## 1. The routing table

| Your situation | Route | Source |
|---|---|---|
| The exposure is transient (a vaccination, a single prescription), the outcome is acute, and you have the whole observation period for each case | **SCCS** | A08: the design was *"originally developed for studying transient exposures like vaccinations and acute recurrent outcomes"* |
| The same, but you only have a short span around the exposure, or you want to avoid modelling long-term time trend at all | **SCRI** | A05 |
| The exposure is a daily or hourly environmental level and the outcome is an acute event on that day | **time-stratified case-crossover** | A04, A10 |
| The exposure is a drug used for short periods and you are worried about confounding by indication or protopathic bias | **case-crossover**, with a case-time-control or case-case-time-control comparator | A06, A07 |
| The outcome is **death**, or the event itself ends observation | **modified SCCS** (event-dependent observation period). A standard SCCS is refused | A03 |
| The event contraindicates the next exposure (the monograph's example is oral rotavirus vaccine and intussusception) | **SCCS with the event-dependent exposure correction** | monograph section 2.4.1, assumption A3 |
| Two doses whose risk windows overlap | The overlap needs its own parameter | A08: including the overlap in the first interval overestimated the first dose's relative incidence by 6.0-26.0%, and in the second by 7.3-34.0% |

`--design` overrides all of this. The automatic routing reads the columns you supplied, in this
order: a `--count` or `--case-date` column selects case-crossover; a `--control-window` selects
SCRI; a death outcome or an event-dependent observation period selects the modified SCCS;
`--obs-start` plus `--obs-end` selects SCCS. Nothing else resolves, and an unresolvable set of
columns stops with `MS_DESIGN_UNRESOLVED` rather than guessing.

---

## 2. What each route's reference period actually is

This is the difference that changes the answer, and PACK V-5 requires it to be stated explicitly in
the schematic and in the Methods rather than left to a default.

| Route | Reference period | Source |
|---|---|---|
| **SCCS** | all observation time outside the risk windows | A01: *"the person time that falls outside of the three other categories"* |
| **SCRI** | a fixed window after the exposure, usually separated from the risk window by a washout | A05: risk days 1-28, washout 29-56, control 57-112 |
| **Pre-exposure reference** | a stretch of time well before the exposure | A09 (days -180 to -61); B-layer 37352878 (a 28-day pre-vaccination baseline) |
| **Modified SCCS** | all observation time during which a subsequent exposure could have occurred | A03 |
| **Time-stratified case-crossover** | the other days in the same calendar month sharing the case day's day of the week | A04, A10 |
| **Fixed-offset case-crossover** | a single control day a fixed number of days before the case day | A11 (14 days) |

---

## 3. Referent selection for a case-crossover, and why the time-stratified scheme is the default

The matching dimensions default to **year x month x day of week** (PACK V-9, the majority
convention), with the hour added automatically for an hourly exposure and any spatial unit
appended through `--strata-extra` or `--unit`.

The argument for that default, from open-access sources only:

- The time-stratified scheme (Lumley and Levy 2000) was introduced specifically to correct the bias
  that appeared when the case-crossover design was applied to environmental time series.
- The monograph (section 6.7) makes the strong claim: a time-stratified case-crossover *is* a
  self-controlled case series method, because it treats the event time as random rather than fixed.
  Being an SCCS method, it inherits the conditioning argument, and the incidental time-window
  parameters drop out of the likelihood. Navidi's full-stratum bidirectional design is a special
  case (a single stratum) and is therefore also an SCCS method; **other referent schemes are not**.
- An ordinary case-crossover is a case-control method whose referents are drawn from the case's own
  history, so it requires exposure to be exchangeable over time - constant exposure probability.
  Unidirectional and symmetric-bidirectional referent selection violate that exchangeability
  whenever there is a time trend; the time-stratified scheme sidesteps it by conditioning within a
  stratum instead of sampling referents.
- Armstrong 2014 records that recent applications almost all use the time-stratified variant, and
  that the stratum's job is to absorb the slow and regular variation in baseline risk that would
  otherwise confound the exposure-outcome association.
- The 2010 EHP systematic review of 105 case-crossover air-pollution papers found the symmetric
  bidirectional and time-stratified schemes performed best in simulation, with the field moving
  toward time-stratified because it resolves the overlap bias the symmetric design shows - while
  noting the simulation evidence is not unanimous.

The fixed-offset referent (`--referent fixed-offset`) is supported because A11 uses it, and it
carries its own justification in the drafted Methods: a 14-day interval captures an acute
association while controlling seasonality and day of the week. It does **not** control drift within
the interval between the case day and the control day, and the module says so.

---

## 4. Which engine, and why

| Situation | Engine | Source |
|---|---|---|
| SCCS, SCRI | conditional Poisson, conditioning on each individual's total event count | A01, A05, A08 (*"conditional Poisson regression or fixed effect models"*) |
| Case-crossover, one row per case day | conditional logistic regression | A04, A06, A07, A11; 7 of 17 B-layer environmental papers |
| Case-crossover, aggregated counts per unit-period | conditional Poisson | A10; 3 of 17 B-layer papers |
| Lag structure | a distributed lag non-linear model layered on either | A04 |

The aggregated route runs a quasi-Poisson fit **first**, before reporting anything. This is not an
option. Armstrong 2014 shows conditional logistic regression cannot represent overdispersion, so on
overdispersed counts it understates the uncertainty; A10 states the check in its own Methods
(*"We tested for overdispersion in the outcome by running a quasi-Poisson model, but detected none,
and thus proceeded with a traditional Poisson model"*).

The three engines are not approximations of one another. On the Armstrong London series the
conditional Poisson, unconditional Poisson and conditional logistic fits return
**coef = 0.00338486, se = 0.00159687** identically - the module's smoke test asserts they agree
pairwise to 1e-8, so any divergence is a bug and not a modelling difference.

---

## 5. Effect-measure naming

| Route | Default | Alternative |
|---|---|---|
| SCCS, SCRI | `IRR` (incidence rate ratio) | `--effect-label RI` for the relative-incidence school used in vaccine safety (A02, A08, 4 of 14 B-layer drug and vaccine papers) |
| Case-crossover, individual level | `OR` (odds ratio) | - |
| Case-crossover, aggregated counts | rate ratio, reported alongside a percentage change | the percentage form is A10's |
| Effect modification | `ROR` (relative odds ratio), from the interaction term | never a ratio of two separately printed estimates (A11) |

A03 is a real published example of labelling the estimate a relative incidence while writing the
symbol IRR. That mixture is not an error and the module does not police it.
