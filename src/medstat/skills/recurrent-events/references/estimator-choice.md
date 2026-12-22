# Which recurrent-event estimator, and what does it actually estimate

Source: `acceptance/exemplars/recurrent-events/PACK.md`, sections V-1, V-1a, V-3, W-5.
Frequencies below are counted over the PACK's 46-paper corpus (10 read in full, 36 at
abstract-and-table level); every PMID in it was verified by `efetch` title echo.

## The one-line answer

| You have | Default | Flag |
|---|---|---|
| A respiratory outcome (exacerbations, ED visits, corticosteroid courses) | negative binomial annualised rate | `--specialty respiratory` |
| A cardiology outcome (heart-failure hospitalisations, total CV events) | negative binomial or LWYY, joint frailty as a sensitivity analysis | `--specialty cardiology` |
| Anything else, with event times | Andersen-Gill | `--specialty other` |
| Anything else, with only counts and follow-up | negative binomial (nothing else is computable) | `--data-form count` |

## Why the specialty decides, and not a single global default

The corpus splits three ways, and a pooled tally hides it:

| Specialty | n | Distribution | Verdict |
|---|---|---|---|
| Respiratory | 11 | negative binomial 10, annualised rate with no model named 1 | negative binomial, with no runner-up |
| Cardiology | 18 | negative binomial 9, LWYY 3, joint frailty 2, Andersen-Gill 2, multistate 1, crude rate 1 | negative binomial or LWYY; joint frailty as a sensitivity analysis |
| Renal / endocrine | 8 | AG 2, shared frailty 2, negative binomial 1, LWYY 1, weighted Poisson 1, PWP gap time 1 | no majority; the data shape decides |
| Everything else | 9 | AG 3, negative binomial 2, LWYY 1, PWP 1, weighted pooled logistic 1, MCC-IPW 1 | Andersen-Gill leads but does not reach half |

One of the eleven respiratory papers (PMID 42148875, AJRCCM 2026) reports an "adjusted annualized
rate" and an "adjusted rate ratio" while naming **no model at all** in its Methods, deferring to a
supplement. That is why RE-01 exists: this module names the model in the Methods draft, in the
main-table footnote and in the QC record, and does not follow that example.

## What each one estimates

These are not interchangeable summaries of the same number. Writing only "HR" is what W-5 forbids.

**Negative binomial** - a **rate ratio**. The ratio of the mean number of events per unit of
observation time. It uses each participant's total count and total time, and nothing about *when*
the events happened; it cannot express an effect that changes over follow-up. Three things must be
written together (W-6): the response is the total number of events over the period, the log of
follow-up time enters as an offset, and the overdispersion parameter is reported as the reason for
preferring it to Poisson.

**Andersen-Gill** - a **hazard ratio**. A generalisation of the Cox model to the intensity of the
counting process, fitted with a robust sandwich variance for the repeated events within a person.
PMID 37552480 additionally adjusts for the participant's own previous events as a time-varying
cumulative count; `--prior-event-covariate` fits exactly that, and it is off by default because
conditioning on the past is the intensity reading rather than the marginal one.

**LWYY (Lin-Wei-Yang-Ying)** - a **rate ratio**. The same estimating equation as Andersen-Gill, but
read as a marginal proportional-**rates** model: the within-person dependence is left unspecified and
absorbed by the robust standard error rather than modelled. The point estimate is therefore the same
number as Andersen-Gill's; what differs is the interpretation and, following V-3, the name it is
given in every table, figure and sentence. PMID 37286215 fits the model without naming it, describing
only "a clustered sandwich estimator assuming that events are only independent across but not within
individuals" - also legitimate, and also LWYY.

**PWP (Prentice-Williams-Peterson)** - a **hazard ratio** conditional on having already had the
preceding events, with the baseline hazard stratified by event order. Two time scales, and they are
not the same analysis:
- `pwp-total`: the clock runs from study entry.
- `pwp-gap`: the clock restarts at each event, so the estimate describes the time *between*
  consecutive events.
On the PACK's anchor dataset the same stratum gives -0.4242 on total time and -0.2591 on gap time.
An engine returning one number for both has the time scales crossed.

**WLW (Wei-Lin-Weissfeld)** - one **hazard ratio per event order**, from marginal models fitted with
every covariate interacted with event order. This answers "who benefits at the second event, not just
the first". It comes with a required test of whether the order-specific effects are consistent (T-6),
printed as its own closing table row.

**Joint frailty** - a **hazard ratio** for the recurrent process *and* one for the terminal event,
plus the two parameters that are the model's whole reason for existing: the frailty variance
(patient-to-patient heterogeneity) and the parameter linking the two processes. See
`terminal-events.md`.

## Naming, and the names that are not decided by frequency

V-3, over 46 papers: `rate ratio` 22, `hazard ratio` 12, `incidence rate ratio` 6, other 6. The
module reports a **rate ratio** for the rate models (negative binomial, LWYY) and a **hazard ratio**
for the intensity and frailty models (AG, PWP, WLW, joint frailty). `RR` also means relative risk in
epidemiology, so it is spelled out at its first appearance in every draft and abbreviated afterwards
- which is exactly what the W-7 verbatim sentence does.

V-7: three of seven top-journal uses in the corpus misspell **Andersen**-Gill as Anderson-Gill, one
reverses **Lin-Wei-Yang-Ying** into Lin-Wei-Ying-Yang, and one paper spells **Wei-Lin-Weissfeld**
correctly in its text while its own figure artwork drops an s. A person's name has an objectively
correct spelling; this is the one convention in the PACK that the majority does not get to decide.
The module writes Andersen-Gill, Wei-Lin-Weissfeld and Lin-Wei-Yang-Ying, and RE-08 says so.

## Two estimators disagreeing is a result, not an error

PMID 37099283 reports a LWYY rate ratio of 0.77 (0.67-0.89) and a joint frailty rate ratio of 0.72
(0.65-0.81) on the same data, and reports both. They differ because one is marginal and the other is
conditional on the frailty. `--sensitivity` fits the second estimator and the Results draft states
both with the reason for the gap; it never reconciles them or picks the friendlier one.
