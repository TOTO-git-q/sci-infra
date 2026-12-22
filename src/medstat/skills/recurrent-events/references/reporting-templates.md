# Table skeletons, figure grammar and the sentences that go with them

Source: `acceptance/exemplars/recurrent-events/PACK.md`, sections T-1..T-6, F-1..F-8, W-1..W-11.
Every quoted sentence below is verbatim from the paper named after it; the module's drafts fill the
numbers into these shapes.

---

# Tables

## T-1 - the dual block, and its three footnotes

Source: PMID 38581389 (Circulation 2024, EMPACT-MI) Figure 2. The single most important table in this
module. Two blocks, one column set, read across.

```
| Variable | {Arm1} (n={N1})<br>N events* | Events/100 py+ | {Arm2} (n={N2})<br>N events* | Events/100 py+ | Hazard ratio or rate ratio++ | p-value |
| **{Outcome family}** | | | | | | |
| Time to first {event}         | 118 | 2.6 | 153 | 3.4 | 0.77 (0.60, 0.98) | 0.031 |
| Total number of {events}      | 148 | 2.4 | 207 | 3.6 | 0.67 (0.51, 0.89) | 0.006 |
```

Four rules, all read off the source figure:

1. The effect header names **both** measures when the two blocks use different ones, because the
   column really does carry a hazard ratio above and a rate ratio below. When both blocks use the
   same measure the header names that one.
2. `N events` means **two different things** in the two blocks - patients with events above, events
   below - and footnote `*` is the whole of what disambiguates it. It is reproduced verbatim.
3. The two blocks keep the same row order, which is the entire source of the table's readability.
4. Rates to 1 decimal, ratios to 2, P values to 3. All five table skeletons put the interval in
   **round parentheses**; the only square brackets any of them carries are in `1.0 [Reference]`.
   Square brackets are the prose form (`HR, 0.77 [95% CI, 0.60, 0.98]`, W-7) and stay there.
   `--p-style jama` is a house habit and keeps its own 2-or-3 decimals with no leading zero; the
   three-decimal rule is the plain style's, because it is what every exemplar table prints.
5. Arm columns run **intervention or exposure first, reference last**, in every table of a run: T-1's
   `{Arm1}` is the treated arm, T-3 is `| {Exposure} | {Comparator} |`, T-5 is `| {Drug} |
   {Placebo} |`. Labels come from `--labels` and keep the case they were given - `re_lower_label()`
   demotes a sentence-cased ordinary word for use inside a sentence and leaves an acronym alone, so
   `COPD` survives as `COPD` (T-5's source prints "severe COPD exacerbation events" verbatim).

The three footnotes, as the module writes them (the first is verbatim; the second and third
substitute the actual denominator and the actual models, because naming a negative binomial model in
a run that fitted an Andersen-Gill model would be a fabrication):

> \* Number of patients with events for time to first event end points and number of events for total
> number of events end points.
>
> + Number of patients with events per {per} patient-years for time to first event end points and
> adjusted number of events per {per} patient-years (on the basis of {total-event model}) for total
> number of events end points.
>
> ++ Hazard ratio ({CI}), P value on the basis of {first-event model} for time to first event end
> points, event rate ratio ({CI}) on the basis of {total-event model} for total number of events end
> points.

## T-2 - the same two analyses on one measure

Source: PMID 40803836 (BMJ 2025) Figure 3. Differs from T-1 in that both blocks use the same effect
measure, so no two-meanings footnote is needed. Two bold block headers, the same outcomes in the same
order under each, bare rates for each arm on the left. The rate unit goes in the caption verbatim:

> Incidence rates were calculated per 1000 person years.

This is the table the F-5 forest figure is drawn from.

## T-3 - the seven-row count table

Source: PMID 39477370 (BMJ 2024) Tables 2-4. **The row order is fixed**:

```
| **{Recurrent outcome} (primary outcome)** | | |
| No of patients                            | 14 456 | 5877 |
| No of events                              | 1924   | 853  |
| Mean follow-up (years)                    | 1.26   | 0.93 |
| Incidence rate per 1000 person years      | 105.3  | 156.4 |
| Rate ratio (95% CI)                       | 0.67 (0.57 to 0.79) | 1.0 (reference) |
| Rate difference (95% CI)                  | -51 (-63 to -40)    | Reference |
| NNT (95% CI)                              | 20 (16 to 25)       | Reference |
```

- Reference cells read `1.0 (reference)` and `Reference`, never blank.
- More than two exposure levels extend the table sideways, one column per level.
- The rates in this table are **observed** (events over person-time). The adjusted, model-based rates
  live in T-1, and both tables' footnotes say which they are - the two are different quantities and
  they will not agree.
- The rate-difference interval uses a robust (subject-level) variance (not Poisson). The NNT interval
  is finite only where the rate-difference interval excludes the null; where it spans the null the
  reciprocal runs through infinity and the cell reads `NNTB x (NNTB lo to infinity to NNTH hi)`.
- A negative interval bound is separated by ` to ` rather than a hyphen even when `--ci-sep hyphen` is
  in force, because `(-63--40)` is unreadable; the table says so in a footnote. BMJ, the source of
  this skeleton, uses `to` and a true minus sign throughout for exactly this reason.

## T-4 - the joint frailty table

Source: PMID 40924421 (JAMA Netw Open 2025) Table 2. **Two blocks with two parameter rows between
them**; see `terminal-events.md`. JAMA house style in this skeleton: `1.0 [Reference]` with square
brackets, `NA` in the P column for the reference row.

The footnote is reproduced almost verbatim, because it is what makes the two parameter rows readable:

> A joint frailty model was constructed to allow inference on whether patients who are frailer tend to
> experience more {events}, which in turn are positively (or negatively) associated with faster
> {death} times. Parameters greater than {null} reflect the association between recurrent {events} and
> {death}. After accounting for patient-to-patient heterogeneity (frailty >0) and the parameter in
> this model, inference on all other risk factors (time-fixed or time-dependent covariates) is by
> means of a Cox proportional hazards regression model.

The one substituted slot is the threshold, and it is substituted rather than copied for a reason.
The source paper's sentence reads "Parameters greater than 1"; `frailtypack`, which fits this table,
writes the terminal hazard as `u^alpha * lambda_0(t) * exp(X gamma)`, so **0** is the value at which
the two processes are unrelated, and `alpha_p.value` is the Wald test against 0 (checked against a
hand-computed Wald statistic on the package's own `readmission` data: 5.338884e-13 against the
shipped 5.339063e-13). Copying the source's threshold would state something untrue of the model
actually fitted. The null therefore travels with the parameter row itself
(`parameters$null_value`), and the test, this footnote and the direction sentence in the Results all
read it from that one field - the direction is asserted only when the interval excludes it. A second
footnote line says so in the output.

## T-5 - the respiratory shape

Source: PMID 42148875 (AJRCCM 2026) Table 2. An annualised-rate block over a time-to-first block.
Respiratory medicine does not say "total events"; it says **annualized rate**, and reports the
first-event analysis, when it reports it at all, as a secondary endpoint in the same table.

House style points that are real and reproduced: the comparator's effect cell is an **ellipsis**, not
`Reference` and not blank; rates carry **2** decimals rather than the cardiology convention of 1; the
P value sits in the same cell as the effect estimate as `P = .0028`; an unreached median is `NE`.

## T-6 - Wei-Lin-Weissfeld by event order

Source: PMID 38581389 Figure 3. Row labels are **cumulative** (`>=2 events`), not ordinal ("the
second event"). Percentages below 0.1 print as `<0.1`. The table **must** close with its own row:

```
| Test for consistency, *p*=0.290 | | | | |
```

RE-10 fails if the order-specific estimates are released without it.

---

# Figures

## F-1 - the dual panel (the module's signature figure)

Source: PMID 38581389 Figure 1. Left panel: cumulative incidence of the **first** event. Right panel:
mean cumulative function of **all** events. The two panels are geometrically identical - same x axis,
same breaks, same numbers-at-risk strip - and only the y quantity and the in-panel effect estimate
change. That is the point: the reader compares the same two arms twice.

- y axis A: `Probability of event (%)`; y axis B: `Mean cumulative function`.
- Group names are colour-matched text at the end of each curve, not a legend box.
- The effect estimate is printed inside each panel, over its P value, and is the same number as the
  corresponding block of T-1.
- Panel letters `A` and `B` top left, no box.
- `Patients at risk` in bold under the axis, one colour-matched row per arm.

## F-2 / F-3 - the mean cumulative function alone

Sources: PMID 37552480 Figure (observational, with bands), PMID 37286215 Figure 2 (RCT, minimal). The
y-axis wording is `Cumulative {events}, mean No.` - a **per-patient mean**. The legend **names the
estimator**; that is the one hard rule V-6 attaches to this figure.

> Intention to treat analysis showing mean number of hospitalisations for infection according to
> allocation as a function of time since random assignment ... (Nelson-Aalen method)

## F-4 - Ghosh-Lin, when a terminal event is present

Source: PMID 37099283 Figure 2. Replaces F-2 automatically; see `terminal-events.md`. The legend
names the competing risk.

## F-5 - the dual-block forest

Source: PMID 40803836 Figure 3. One forest, two bold block headers (`First events`,
`Recurrent events`), the same outcomes in the same order inside each, a reference line at 1, the
numeric estimate as a right-hand column.

## F-6 - the respiratory pair

Source: PMID 42153327 Figure 1. Panel A a **bar chart** of the adjusted annualised rate with the
estimate written inside the bar and the relative change between the bars. Panel B the **cumulative
number of events** - a total count, not a per-patient mean.

> The y axis of F-2/F-3 is a per-patient mean and the y axis of F-6B is a total count. They are not
> the same quantity, and the axis titles must keep them apart.

## F-8 - how many events each person had

Sources: PMID 39476235 Figure 2, PMID 41433034 Figure 3. Participants binned by 0/1/2/3/>=4 events.
This is the bedrock figure of the whole module: if almost nothing sits to the right of 1, a
recurrent-event analysis has little to add over a first-event one, and the Limitations draft says so.

---

# Sentences

## W-1 - the one that defines the design (mandatory)

> In these recurrent event analyses, follow-up was **not censored at the occurrence of the outcomes**,
> allowing us to study the rates of recurrent events over time while otherwise applying the same
> criteria for determining the end of follow-up as in the main analysis.
> - PMID 40803836

Past tense, passive, then a participial clause giving the purpose. It appears in every Methods draft
this module writes, because it is the only structural difference between a recurrent-event analysis
and a first-event one.

## W-2 - the two models, one covariate set

> Comparison between the {A} and {B} arms for **time to first event** end points was performed using
> primary Cox proportional hazards model, including baseline covariates of {...}. ... For comparison
> of **total (first and recurrent) events**, differences ... were assessed using a **negative binomial
> model including the same covariates that were used for time to first event analyses and including
> logarithm of time as an adjustment for observation time**.
> - PMID 38581389

Two things must survive: the two models share one covariate set, and the negative binomial declares
its log-time offset.

## W-6 - the three things a negative binomial must say

> Adjusted annualized event rates ... were derived using a **negative binomial model with the total
> number of events over the {52}-week treatment period as the response variable**; ... and
> **log-transformed treatment duration as an offset variable**. Negative binomial models accounted for
> potential **overdispersion without the strong assumption of the Poisson model, where the mean is
> assumed to be always equal to the variance**. A positive (non-negative) overdispersion parameter
> estimate supports the choice of negative binomial model over Poisson regression model.
> - PMID 42153327

## W-7 - both endpoints in one sentence, in a fixed order

> The risks of **first {event}** and the **total number of {events}** were significantly reduced with
> {drug} compared with {placebo} ({118} versus {153} events; HR, {0.77} [95% CI, {0.60, 0.98}];
> P={0.031} for first {event} and {148} versus {207} events; rate ratio [RR], {0.67} [95% CI, {0.51,
> 0.89}]; P={0.006} for total {events}).
> - PMID 38581389

Order: counts, then measure with point estimate and interval, then P, then which endpoint. `HR` is
never expanded; `rate ratio [RR]` is expanded at its first appearance because RR also means relative
risk.

**The verb is chosen, not copied.** "were significantly reduced" is what this source could write
because both of its intervals excluded the null. The drafted sentence branches on the two intervals
in hand, using the same test as the W-9 disagreement flag and RE-16 (does the interval exclude 1?):

| first | total | sentence |
|---|---|---|
| excludes | excludes, same side | "were significantly reduced / increased with A compared with B" |
| excludes | excludes, opposite sides | "moved in opposite directions ..., both intervals excluding no difference" |
| excludes | includes | "The risk of first {event} was significantly lower ..., while the interval for the total number of {events} included no difference" |
| includes | excludes | the mirror of the row above |
| includes | includes | "Neither the risk of first {event} nor the total number of {events} differed significantly between A and B" |

Two intervals that both contain 1 cannot support "reduced" in any form, and W-9's rule is that the
two endpoints disagreeing is a result to be written rather than smoothed over. The counts, estimates,
intervals and P values that follow the verb are unchanged in every branch.

## W-8 - the event account (three numbers, none optional)

> Overall, **{271} ({4.16}%) patients had at least one {event}, and {59} ({0.9}%) subsequently had a
> recurrent event, with a total of {355} {events}.**
> - PMID 38581389

Without all three, the reader cannot tell how much more information the total-event analysis used.

## W-9 - when the two analyses disagree

> **The estimate for first occurrence of {outcome} was not statistically significant; however, when we
> considered recurrent events, {exposure} was statistically associated with a reduced rate of all
> {five} outcomes.**
> - PMID 40803836, Discussion

The disagreement is the result. Reporting only the side that reached significance is what this
sentence exists to prevent.

## W-10 - two estimators, both reported

> The rate ratio from the **LWYY model** ... was {0.77} (95% CI, {0.67-0.89}) **compared with a hazard
> ratio of {0.82} (95% CI, {0.73-0.92}) for the traditional time to first event composite** ... **In
> the joint frailty model, the rate ratio was {0.72} (95% CI, {0.65-0.81})** ...
> - PMID 37099283

0.77 and 0.72 differ because one is marginal and the other is conditional on the frailty. That is
expected, and it is not something to be reconciled away.

**But that reason belongs to that pair.** It is true of a marginal x frailty-conditional comparison
and of nothing else, so the drafted sentence picks the reason from the classes of the models actually
fitted (`re_model_class()`): a frailty model against anything else gets the sentence above; a model
stratified by event order against a marginal one gets "one conditions on how many events a
participant has already had and the other averages over the whole cohort"; two marginal models (a
negative binomial primary with an LWYY sensitivity analysis, say) get the likelihood-and-time-metric
reason. Printing the frailty sentence for a pair with no frailty model in it states a property of a
model that was never fitted, which is a fabricated statistical justification, not a stylistic slip.

## W-11 - the assumption sentence for the Limitations

> The 2 analytic procedures are valid **when their model assumptions are met**. For example, the
> **LWYY assumes that the 2 curves ... would be proportional over the entire study period**.
> - PMID 37099283
