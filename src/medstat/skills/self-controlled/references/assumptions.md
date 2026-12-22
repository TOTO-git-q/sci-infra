# The four assumptions, how each one fails, and what to do about it

Sources: the open-access SCCS monograph (Farrington, Whitaker and Ghebremichael-Weldeselassie,
*Self-Controlled Case Series Studies: A Modelling Guide with R*, Chapman & Hall/CRC 2018,
doi:10.1201/9780429491313, section 2.4.1 for the assumptions and sections 3.2-3.5 and 6.8 for the
likelihood) and the exemplar pack's W-8, V-6, V-7 and C-7/C-8 sections. The labels A1-A4 are the
monograph's own printed labels.

---

## 1. The four assumptions, verbatim

> - **A1** Events arise independently within individuals or, if non-recurrent, are uncommon.
> - **A2** Occurrence of an event does not influence the subsequent period of observation.
> - **A3** Occurrence of an event does not influence subsequent exposures.
> - **A4** Exposures do not influence the ascertainment of events.

### A1 - independence of recurrences

Usually the least troublesome. Recurrences within one person are fine as long as a previous event
does not raise or lower the chance of the next; if it does, take only the first event per person,
and then the analysis additionally requires the event to be uncommon.

**When it fails:** a first registration makes a second more likely (A09's own admission:
*"one registration of {outcome} is indeed likely to affect the probability of having a second
registration"*). There is no correction; restrict to first events and say so.

### A2 - the event does not shorten observation

Fails whenever the event carries appreciable short-term mortality. Stroke and myocardial infarction
are the standard examples, and death as the outcome is the extreme case: it ends observation by
definition.

**Handling:** `--event-dependent observation` (with `--censor`) routes to `SCCS::eventdepenobs`,
which estimates the parameters by iteratively reweighting observations toward a counterfactual in
which no exposure could occur after the event, so the end of observation becomes independent of
events. It reports four model variants (EWA, EWI, EGA, EGI) with their log-likelihoods and AICs; on
the packaged nicotine-replacement example EWI has the lowest AIC (58.82). Those fit statistics go
into provenance so the choice is visible.

**A death outcome on the standard route is refused** with `MS_ASSUMPTION_VIOLATED`, because A2 and
A3 fail together.

### A3 - the event does not change later exposures

Fails when the event contraindicates or defers the next exposure. The monograph's own example is
oral rotavirus vaccine and intussusception.

**Two handlings, and they answer different questions:**

- **Short-term dependence** (the exposure is postponed until the patient recovers): a
  **pre-exposure window** absorbs it. This is why SCCS fits one by default and refuses to invent
  its length. A01 used 90 days; A02 chose 21 days *by testing for event dependence* and said so:
  *"These analyses indicated a pre-{exposure} period of 21 days would be adequate to account for
  short-term event dependence and that there was no major concerns regarding longer-term
  dependence."*
- **Long-term dependence** (the exposure is contraindicated outright): `--event-dependent exposure`
  routes to `SCCS::eventdepenexp`. That correction has its own preconditions - the event must make
  further exposure impossible, exposure length must be fixed and finite, and the observation end
  that *would* have applied without the event must be known.

**Reading a pre-exposure window:** a raised rate in the days before exposure is evidence that the
assumption is under strain, not a finding about the exposure. A01 says so directly: the window was
added *"to account for the possibility that the {event} may affect the likelihood of {exposure},
which in turn may introduce bias into the risk estimate during treatment."*

### A4 - exposure does not change how events are found

Fails when being exposed makes an event more likely to be recorded. This is the reason spontaneous
adverse-event reporting systems cannot be used for SCCS at all, and the reason cases must be all
cases in a defined population, or a random sample of them.

**No correction exists.** It becomes a limitation, and the drafted Limitations section already
carries the wording (A09's care-seeking paragraph).

---

## 2. Day 0

Four of the four A-layer papers that take a position exclude the day of exposure (A01, A03, A05,
A08), and the module defaults to `--day0 exclude`, which drops cases whose event fell on an exposure
day, exactly as A01 describes. Two reasons appear in the literature and both are available as
drafted text:

> Individuals where the event occurred on the first day of {exposure} were also excluded to avoid
> outcome misclassification because such events might be attributed to factors before treatment and
> could be incorrectly assigned to the treatment period. (A01)

> Additionally, we excluded day 0 ({exposure} day) from the analyses, because it was
> indistinguishable which event occurred first, the {exposure} or the {event}. (A08)

Two documented exceptions: A05 keeps day 0 inside the risk window for outcomes whose
pathophysiology makes same-day onset plausible (sepsis, anaphylaxis) - `--day0 include`; and A02
analyses day 0 as its own interval - `--day0 separate`. When day 0 is separated, the risk window
cannot also start on day 0, so the module moves the risk window's start to day 1 and records it.

---

## 3. Confounding that survives the design

The design removes everything time-invariant. What remains, in the order reviewers raise it:

1. **Time-varying indication.** The reason for the exposure may itself change the event risk over
   the same window. Adjustable only if measured (A06).
2. **The healthy-vaccinee / healthy-user effect.** Exposures tend to be given during periods without
   illness, which depresses the event rate shortly after exposure and can make a harmful exposure
   look protective. A03 calls this the most important residual: *"This unmeasured time-varying
   confounding is not fully addressed in SCCS designs."* When a self-controlled estimate points the
   opposite way to established cohort evidence, this is the first thing to consider.
3. **Age and calendar time.** SCCS and SCRI adjust both by default (V-8): age as a time-varying
   covariate in bands, calendar time in bands - 4 weeks in A02, 2 weeks in A03, months in A08. A
   time-stratified case-crossover adjusts neither, because the matching already absorbs them, and
   its Methods paragraph says so rather than leaving the absence unexplained.
4. **Care-seeking after exposure.** Publicity or a scheduled follow-up raises ascertainment after
   exposure relative to before (A09).

---

## 4. The likelihood, in the three forms the monograph gives

Useful when checking that an implementation is doing what it claims.

**Piecewise constant (monograph Eq. 3.2)**, for case i, age group j, exposure level k, with n_ijk
events and e_ijk of exposed time:

```
L = const x prod_i prod_{j,k} [ lambda_ijk e_ijk / sum_{r,s} lambda_irs e_irs ] ^ n_ijk
```

with `lambda_ijk = phi_i exp(alpha_j + beta_k)` and `alpha_0 = beta_0 = 0`.

**General form (Eq. 3.5)**, for case i observed over `(a_i, b_i]` with events at t_i1..t_in_i:

```
L = const x prod_i [ prod_j lambda_i(t_ij) ] / [ integral_{a_i}^{b_i} lambda_i(t) dt ] ^ n_i
```

**Aggregated / environmental form (Eq. 6.8)**, for K time windows of J days each, exposure x_jk and
count n_jk:

```
L = const x prod_k prod_j [ exp(beta x_jk) / sum_r exp(beta x_rk) ] ^ n_jk
```

The individual subscript has disappeared: this form needs only an aggregated daily count series.
The monograph states outright that this model is **equivalent to the time-stratified case-crossover
model**, and fits it as a Poisson GLM with `log(nu_jk) = beta x_jk + gamma_k`, the gamma_k being
nuisance parameters that force each window's fitted total to equal its observed total. This is the
theoretical basis for both of the module's case-crossover engines and for anchors C-3 and C-4.

Properties worth knowing (section 3.3): only cases are needed, so the underlying cohort can be
entirely notional; time-invariant multiplicative covariates and random effects cancel in the ratio,
which is why unmeasured fixed confounders are adjusted away; **only relative incidence is
identifiable, never absolute incidence**; recurrent events are admissible provided they are
independent within an individual; and the exposure history must be known for the *whole* observation
period, including the part after the event.

---

## 5. One objection you should know about, and why it is not the default

An arXiv preprint (Wang S and Wang X, *Insight into bias in time-stratified case-crossover studies*,
arXiv:2001.06606) argues that the time-stratified scheme controls the year and month trend but not
the within-week trend, and that the residual weekly trend is a source of overlap bias and of bias in
the point estimate; it proposes adjusting for the weekly trend explicitly.

This is a preprint, it has not been peer reviewed, and it is not consensus. It is therefore **not**
a default and **not** a guardrail. It is offered as an optional limitation in the drafted
Limitations section whenever the run used a time-stratified referent, so it can be included when a
reviewer or a target journal expects it. The same preprint supplies useful vocabulary: overlap bias
entered the case-crossover literature through Lumley and Levy, and a design is *localizable* when an
unbiased conditional-logistic estimating equation exists for it - the time-stratified design is
localizable, the unidirectional and bidirectional designs are not.

---

## 6. Minimum information for an estimate

A risk window holding fewer than two events gets no estimate. A02 states the rule verbatim:
*"RI was not estimated for risk periods with <2 cases."* A05's figure legend states the same thing
from the fitting side: *"NA indicates not available (model did not converge due to an insufficient
number of outcomes)."* The module releases `NA` and prints the reason as a table footnote. `NA` here
means the data could not support an estimate; it does not mean the estimate was null.

For multiplicity, A02 is the only exemplar that tightened its alpha, and it did so in advance and
said why: 48 primary and secondary tests, prespecified significance level of `<0.001`. Above 20
released combinations the module raises an advisory saying the same thing. It does not change alpha
by itself - that decision is prespecified or it is not worth making.
