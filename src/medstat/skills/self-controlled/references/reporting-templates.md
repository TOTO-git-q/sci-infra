# Table skeletons, figure grammar and the wording each route draws on

Everything here is transcribed from the exemplar pack's T, F and W sections. The drafts the engine
writes are these templates with the numbers filled in from the stored results object; this file is
for the times you need to adapt one by hand, or need to know which paper a phrasing came from.

---

## 1. Table skeletons

### T-1, the SCCS main table (drug and vaccine cluster; source A01 Table 3)

```
| Results | No. of events | Patient years | Crude incidence per 100 person years (95% CI) | Adjusted IRR (95% CI) | P value |
```

Hard rules, all three with an exemplar behind them:

- The reference row appears, with the effect written `1.00 (1.00 to 1.00)` and the P value `NA`
  (A01). `1.00`, not `1` and not `Ref.`
- Every window row gives **both** the event count and the person-time (A01, A02, A08, A09).
- A stratified block repeats the **complete set of window rows**, not a single summary estimate per
  stratum (A01).

Footnote pattern: `IRR = incidence rate ratio; CI = confidence interval; NA = not applicable.` then
`All estimates are adjusted for {age in one year age bands}, {seasonal effect}, {concomitant
medications}.`

### T-2, the relative-incidence school (source A02 Table 2, A03 Table 2)

Same information, different column order, and the baseline row carries counts and person-time but
**no estimate**. Reached with `--effect-label RI`.

```
| Exposure status | Interval (days) | Case count | Person years | RI (95% CI) | P value |
```

### T-4, the attributable-risk table (source A02 Table 4)

```
| Exposure | Events in risk period | RI | Attributable fraction | Attributable cases | Doses | Attributable risk per million vaccinations (95% CI) |
```

The arithmetic, verbatim from A02: `AF = (RI - 1)/RI`; `attributable cases = AF x (events in that
interval)`; `attributable risk = attributable cases / doses administered`. Released by `--doses`.

### T-5, the case-crossover main table (source A04 Table 1)

The main table doubles as the subgroup table, so the overall row and every stratum row share one
structure:

```
| Characteristic | Case days, No. (%) | Control days, No. (%) | OR (95% CI) | P value |
```

Hard rule: a case-crossover table gives **the exposure counts on case days and on control days
separately** - A06's discordant-pair counts, A07's exposed counts per period and A11's exposed days
all do this.

The aggregated-count variant reports events, strata, the rate ratio, and a percentage change. The
percentage form is A10's, and its interval is written with a comma (`0.34% (0.03%, 0.65%)`) because
a hyphen collides with a negative lower bound.

### T-6, effect modification (source A11 Table 4)

```
| Stratum | No. of cases | OR (95% CI) | Relative odds ratio (95% CI) | P value |
```

The last column is the **interaction term**, and the footnote says so. A11 fitted a third model
specifically to get it, rather than dividing one stratum's estimate by the other's.

### T-9, number formats

| Item | Convention | Source |
|---|---|---|
| Effect measures | 2 decimal places | all of A01-A11 |
| Interval bounds | same precision as the point estimate | all |
| Person-time | 2 decimals in the drug cluster; integers in large environmental studies | A01 vs A10 |
| Event counts | integers; thousands separated by a space (BMJ, JAMA: `10 002`) or a comma (PLoS Med, EJE: `1,651`) | A01, A04 vs A02, A03 |
| P values | `<0.001` (BMJ, PLoS, EJE) or `<.001` / `.02` (the JAMA family drops the leading zero) | A01, A02 vs A04, A11 |
| Percentage change | 2 decimals with `%` on the bounds too | A10 |
| Reference row | `1.00` | A01, A09 |

`--ci-sep`, `--p-style` and `--thousands` select among these. They are journal-family habits, not
statistical rules - A09 uses `" to "` inside its table and commas in its prose - so they are never
enforced.

---

## 2. Figure grammar

### F-1, the design schematic (the signature figure)

A timeline for one hypothetical participant showing the observation period, the exposure, the risk
windows it defines, and where an event can fall. It is generated **from the window configuration
object**, which makes it a configuration echo as much as an illustration.

The one visual device the pack singles out as mandatory, from BMJ 2025 Figure 1: **risk-related
windows are drawn above the time axis and the reference period below it**, so the reader sees at a
glance which stretch of time is being compared with which. The other elements: a thick horizontal
arrow for the axis, filled rectangles with numbers inside them keyed to a legend, two exposure
episodes to show that exposure and its windows repeat, leader lines to the named time points, and
the footnote *"Event can happen at any time throughout the observation period."*

Legend, adapted from A01: *"{Design} study design. Illustration of the study design and timeline for
a single hypothetical participant."*

Placement: BMJ and AJE put it in the main text as Figure 1; the JAMA family usually puts it in an
online supplement. This module puts it first, because it doubles as the configuration check.

### F-2, the forest plot

Vertical reference line at 1, logarithmic x axis, one row per risk window with the estimate and its
interval printed at the right. A stratum that did not converge is written `NA` and explained in the
legend (A05). Legend, from A01 Figure 2: *"Forest plot summarising the adjusted IRRs for {outcome}
associated with {exposure} use, stratified by ..."*

### F-3, the lag pattern (environmental cluster)

x = lag, y = the effect measure, with a horizontal reference line at 1. A04 draws a curve with a
shaded interval; A10 draws points with error bars. Legend, from A04: *"The curved lines indicate the
odds ratios of {outcome}; shaded areas, 95% CIs."*

### F-4, the exposure-response curve

x = the exposure in its own units, y = the cumulative effect over the lag period, with a vertical
dashed line at the reference exposure. Legend, from A04: *"...Accumulated Over {a} to {b} Hours."*

Both are off until `--lag` is supplied.

---

## 3. Wording

Tense and voice, consistent across all eleven papers read in full: Methods in the **past tense,
first person plural** (*"We used..."*, *"We defined..."*); Results in the **past tense**; a design's
generic properties in the **present tense** (*"each participant acts as their own control"*).
Effect measures are written in the order **window, then measure and value, then interval, then P**.

### The design paragraph

- SCCS (A01): *"We used the self-controlled case series design to investigate the association
  between {exposure} and {outcome}. ... Included patients serve as their own controls. The major
  advantage of this design is that all time constant confounders are removed, whether measured or
  unmeasured, which vary between individuals."*
- SCCS, compact (A08): *"In this design, an individual's observation period is divided into risk and
  control intervals, allowing for the comparison of incidence rates within the same individual and
  implicit adjustment for time-invariant confounders."*
- SCRI (A05): *"...comparing the risk between specific time periods within individuals who
  experienced an outcome, rather than between different individuals."*
- Time-stratified case-crossover (A04): *"...a case-only approach that uses each case as its own
  control. Thus, this design could effectively control for confounders that are time invariant or
  exhibit stability within a short period."*

### The window definitions

- SCCS (A01): *"we divided patient time into {N} discrete windows: ... and reference periods (the
  person time that falls outside of the {N-1} other categories)."*
- SCRI (A05): *"The risk interval was defined as days {a} to {b} after {exposure}, while the control
  interval was defined as days {c} to {d} ... Additionally, we implemented a {N}-day washout
  interval between the risk and control intervals."*
- Time-stratified referent (A04, worth copying with its worked example): *"For every case {hour},
  the matching process ensued, encompassing {3 or 4} control {hours} characterized by identical
  attributes of the same year, month, day of the week, and hour of the day, thereby controlling for
  long-term variations, seasonality, and circadian rhythms."*

### The Results lead

- Drug and vaccine cluster (A01): counts, then rates, then the effect measure, in that order.
- Relative-incidence school (A03): *"The relative incidence of {outcome} in the {three} weeks
  following {exposure}, compared with the period thereafter, was {ri} (95%CI {lo}-{hi})."*
- Environmental (A04): immediate effect, then attenuation, then the cumulative contrast. The
  attenuation clause is only written when `--lag` fitted a distributed lag model, and it is read off
  the lag table; the last row of the main table is an adjustment term, not a lag.
- Environmental, percentage form (A10): *"the {outcome} rate was, on average, {x}% (95% CI: {lo}%,
  {hi}%) higher compared to days after no exposure."*
- **A null result gets A05's sentence, not a direction word.** Whenever the interval contains 1 the
  draft writes *"A null result was shown for the {window} (IRR, {x}; 95% CI, {lo}-{hi})"* (W-12, A05
  verbatim) rather than *"was increased"* / *"higher relative odds"*, on the main windows, on the
  percentage form and on the effect-modification ROR alike.

### Relative and absolute together

The JAMA family reports both (A12): *"(IRR, {x} [95% CI, {lo}-{hi}]; risk difference/100 000 doses,
{y} [95% CI, {lo}-{hi}])"*. The attributable-risk table is this module's route to the absolute
scale.

### The six limitations that belong to a self-controlled design

All six are written on every run; the sources are A06, A03, A05, A05, A09 and A01 in order.

1. Residual confounding by time-varying indication.
2. **The healthy-vaccinee or healthy-user effect** - the most important one. A03: *"This unmeasured
   time-varying confounding is not fully addressed in SCCS designs."* A03's own opening clause
   (*"The lower {event} rate shortly after {exposure}..."*) presupposes a rate that FELL after
   exposure, so the drafted sentence switches to the conditional (*"Any lowering of the ... rate
   ..."*) whenever this run's primary risk window came out above 1. V-14 makes this prompt
   conditional; a limitation must not assert the opposite of the table beside it.
3. Only exposed cases enter, so generalisability is limited and selection bias is possible.
4. The window lengths are operational definitions and may misclassify.
5. Care-seeking may rise after exposure, raising ascertainment.
6. Baseline risk does not bias a within-person design; it only costs power.

Two optional additions appear when they apply: the within-week trend objection to time-stratified
referents (a preprint, not consensus - see `assumptions.md` section 5), and a note when no
pre-exposure window was fitted.

### Reporting guideline

*"This study followed the Strengthening the Reporting of Observational Studies in Epidemiology
(STROBE) reporting guideline."* Six of the eleven A-layer papers state this, and none states any
other checklist, so it is the default. `--no-strobe` removes it.

### The triangulation caveat

When a self-controlled estimate points the opposite way to established cohort evidence, the drafted
Limitations already carry the healthy-vaccinee paragraph, which is the standard explanation. Six of
the fourteen B-layer drug and vaccine papers ran a cohort, case-control or test-negative comparator
alongside; that is not required, but if you have one, say which designs agreed and which did not.
