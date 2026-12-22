# CM-01 .. CM-16 - what each guardrail checks and why

`qc/<prefix>_qc.md` reports all sixteen on every run, triggered or not, with a sentence saying
why. Ten withhold the drafts by default: **CM-01, CM-02, CM-03, CM-04, CM-05, CM-06, CM-07,
CM-08, CM-12, CM-14**. The other six are reported and never block.

The blocking set is defined by one question: *would the finding, left alone, put a wrong or
indefensible number into a manuscript?* CM-09 (no causal diagram) and CM-10 (no path estimates)
are real reporting gaps but they do not corrupt a number, so they warn. CM-01 through CM-04 all
concern the proportion mediated, which is the number most likely to be quoted in an abstract and
least likely to be checked.

| ID | Checks | Severity | Blocks |
|---|---|---|:--:|
| CM-01 | a proportion mediated reported although the total effect's interval crosses the null | high | yes |
| CM-02 | indirect and direct effects act in opposite directions (suppression) | high | yes |
| CM-03 | absolute proportion mediated above 100% | high | yes |
| CM-04 | a proportion mediated reported without an interval | high | yes |
| CM-05 | a common outcome still on the closed-form estimator | high | yes |
| CM-06 | weights declared but no weighting route selected | high | yes |
| CM-07 | a weighted regression diverged | high | yes |
| CM-08 | causal phrasing in a cross-sectional write-up | high | yes |
| CM-09 | no causal diagram produced | medium | no |
| CM-10 | exposure-mediator / mediator-outcome estimates missing | medium | no |
| CM-11 | the fourth identifiability assumption missing from the assumptions paragraph | medium | no |
| CM-12 | continuous exposure with no explicit contrast | high | yes |
| CM-13 | mediator-specific proportions presented as additive | medium | no |
| CM-14 | two estimation frameworks' numbers in one result set | high | yes |
| CM-15 | E-value point estimate reported without the confidence-limit value | medium | no |
| CM-16 | four or more candidate mediators with no stated position on multiplicity | medium | no |

---

## CM-01 - a proportion mediated when the total effect is indistinguishable from the null

**The evidence.** Holding everything else fixed and sliding the direct-effect coefficient so the
total effect passes through zero, the proportion mediated on real estimator output went from
**-5904.9%** at a total effect of -0.0096 to **+1868.5%** at a total effect of +0.0304. At a
total effect of 0.0404 the estimator printed:

```
       est      se        Z      p   lower   upper
te  0.0404  0.0295   1.3695 0.1708 -0.0174  0.0982
pm 14.0586 10.1019   1.3917 0.1640 -5.7407 33.8579
```

A proportion mediated of 1406% with a 95% CI of (-574%, +3386%), and no warning of any kind from
the estimating package.

**What the engine does.** It withholds the proportion mediated - the cell reads `NR`, the
footnote explains, the Results sentence says why - and reports the direct and indirect effects in
full. This rule can therefore only trigger if that interception were bypassed; when it does not
trigger, the message says how many decompositions had their proportion withheld, so the report is
informative either way.

**Early warning.** When `|total effect - null| < 0.5 x SE(total effect)` the proportion mediated
is already unstable even if the interval has not quite crossed. The guard records that
separately.

---

## CM-02 - suppression (inconsistent mediation)

When the indirect effect points one way and the direct effect the other, the ratio of the two is
not a share of anything. The published convention is not to delete the number but to change the
framing to suppression and masking, and to move the emphasis onto the indirect and direct
estimates. Jie L, et al. *Ecotoxicol Environ Saf* 2025;304:119105 (PMID 41027195,
DOI 10.1016/j.ecoenv.2025.119105) is the model: "The negative mediation proportion (-12.1 %)
indicated that the positive direct effect of BPF on diabetes (DE = 0.073, 95 % CI: 0.007-0.14,
P = 0.031) was masked by triglycerides."

The engine writes that framing into the drafted Results automatically and attaches the note to
the table. It blocks so that the framing is read and accepted deliberately rather than skimmed.

---

## CM-03 - proportion mediated beyond 100%

Same underlying cause as CM-02 (opposing effects) or an imprecisely estimated total effect. The
number is reported with the caveat sentence attached, and the indirect effect is presented as the
quantity to interpret. Published examples sit right at the edge of interpretability - Qiu X, et
al. *Front Nutr* 2025;12:1534604 (PMID 40051965, DOI 10.3389/fnut.2025.1534604) report 81.47% and
87.66% and describe the association as "partially mediated", wording that is hard to defend at
those values.

---

## CM-04 - no interval on the proportion mediated

AGReMA Item 18: authors "may choose to report the proportion mediated (or eliminated) along with
their 95% CIs as a descriptive summary of the results. Because there can be considerable
uncertainty around the proportion mediated, especially in small samples, keeping the focus on the
indirect and direct effects of interest is recommended." A point estimate alone hides exactly the
uncertainty that sentence is warning about. The engine always computes the interval, so this rule
is a safety net over the output rather than the primary control.

---

## CM-05 - a common outcome on the closed-form estimator

The closed-form decomposition for a logistic or Cox outcome relies on the outcome being rare. The
packages involved emit a warning and then run anyway, with no check on the actual frequency: on a
76% event rate they produce a complete set of hazard ratios without complaint.

**Three bands, applied automatically:**

| Outcome frequency | Behaviour |
|---|---|
| below 10% | closed form, Methods states the approximation applies |
| 10-15% | closed form primary, plus a simulation-based comparison; both reported side by side |
| above 15% | the primary estimator switches to the simulation-based route, which does not need the approximation |

`--force-rare` keeps the closed form in the third band. That is a legitimate choice - it keeps
comparability with a literature that all uses the closed form - but it is recorded in
`provenance/`, stated in Methods, and repeated in Limitations.

---

## CM-06 - weights declared, no route selected

Neither closed-form implementation has a weights argument at all, and neither accepts a survey
design object. The run stops before fitting anything and names the two routes that genuinely
exist (see the SKILL, "When the data carries survey weights"). Refusing is the point: the
alternative failure is an analysis that silently describes the sample while its Methods section
describes the population.

---

## CM-07 - a weighted regression diverged

NHANES-magnitude weights (mean around 4000) passed to a binomial model are interpreted as trial
counts. The iteratively reweighted least squares diverges to coefficients of order 1e15, and the
mediation estimates computed from that fit come out looking completely reasonable. Measured on
the same simulated data:

| Fit | Total effect | Proportion mediated |
|---|---:|---:|
| survey-weighted regression (correct) | 0.15645 | 0.44254 |
| raw weights in `glm(weights=)` | 0.03127 | **0.12996** |
| weights rescaled to mean 1 | 0.15626 | 0.44238 |
| unweighted | 0.14882 | 0.43362 |

The middle row is the danger: plausible magnitude, correct sign, completely wrong. The engine
rescales to a mean of 1 before fitting (which reproduces the survey-weighted coefficients to
every printed digit) and then checks that no coefficient exceeds a plausible magnitude, stopping
if one does.

---

## CM-08 - causal phrasing in a cross-sectional write-up

Scans the drafted Methods, Results, Limitations and legends for `cause(s|d)`, `leads to`,
`results in`, `due to`, `drives`, `mechanism by which`, `brings about`, `produces`. The
terminology of mediation is unavoidably causal - "direct effect", "indirect effect" - and that is
fine; AGReMA says so. What is not fine is prose that asserts the mechanism has been demonstrated.
AGReMA's introduction: "caution is warranted in interpreting estimated effects as causal
inferences because causal assumptions (ie, there was sufficient control for mediator-outcome
confounding) may be unmet, even in the context of a randomized trial of a treatment."

The engine's own drafted prose is written not to trigger this. It fires when a user has edited
the draft and re-run the check, or when a label supplied through `--var-labels` contains one of
the phrases.

---

## CM-09 - no causal diagram

AGReMA Item 10 asks for "a graphic representation of the assumed causal model including the
exposure, mediator, outcome, and possible confounders", and notes that it is useful to indicate
which variables were adjusted for. The engine draws it on every run, with the adjusted set
annotated, so this rule is a completeness check rather than a live risk. Medium severity because
a missing figure delays a paper; it does not corrupt a number.

---

## CM-10 - missing path estimates

AGReMA Item 18 is unusually firm here: "authors should always report relevant estimates for the
exposure-mediator and mediator-outcome relationships." The reason it gives is that these
relationships need weaker assumptions than the direct and indirect effects do - they are the part
of the analysis a sceptical reader can most nearly take at face value. They also catch internal
contradictions: a near-zero mediator-outcome coefficient sitting next to a large proportion
mediated is a red flag that no summary table would show.

---

## CM-11 - the fourth assumption is missing

The four no-unmeasured-confounding assumptions are: exposure-outcome, mediator-outcome,
exposure-mediator, and - the one that gets dropped - no mediator-outcome confounder that is
itself affected by the exposure. A systematic review of mediation studies (Ebasone PV, et al.
*BMC Med Res Methodol* 2025;25:41, PMID 39979870, DOI 10.1186/s12874-025-02498-1) found
"inconsistencies and gaps in reporting ... particularly in handling missing data, detailing
identifiability assumptions, and the use of sensitivity analyses." All three of those gaps are
things this module fills automatically; this rule checks that the fill actually happened.

The fourth assumption matters because it is not just a caveat: when it is violated, the
regression-based decomposition is not identified at all, and a g-formula or marginal structural
model is needed. This module does not implement those, so it states the assumption where a reader
can see it.

---

## CM-12 - continuous exposure with no contrast

On a ratio scale the decomposition is not invariant to the contrast being decomposed. Measured on
one simulated dataset with a continuous exposure:

| Contrast | Total effect | Indirect effect | Proportion mediated |
|---|---:|---:|---:|
| per unit (0 to 1) | 1.15 | 1.05 | **34.5%** |
| mean +/- SD/2 | 2.48 | 1.41 | **48.7%** |
| interquartile | 3.31 | 1.58 | **52.5%** |
| 20 to 35 | 15.38 | 2.99 | **71.2%** |

Same data, same model, same interaction setting. This is not an artefact of the interaction term
- switching it off gives 39% to 68% across the same contrasts. It is a property of decomposing a
ratio. The engine refuses to pick a contrast for you and offers the three conventional choices in
the error message. The contrast enters the specification hash, so two runs differing only in
contrast cannot be mistaken for the same analysis.

---

## CM-13 - mediator-specific proportions treated as additive

They are not. Measured: two mediators analysed separately gave 48.25% and 40.59%; the joint model
gave **63.27%**, against a naive sum of 88.84%. Real data behaves the same way - Cui J, et al.
*BMC Pregnancy Childbirth* 2025;25:765 (PMID 40670958, DOI 10.1186/s12884-025-07885-6) report
17.7% + 11.1% + 18.9% individually against a joint 37.5%.

The engine reports the joint value from a joint model and prints the non-additivity note on the
table. It also flags, in the same footnote, that the joint estimate comes from a different
estimator than the mediator-specific rows (the closed form supports only one mediator at a time),
so the two are never quietly blended.

---

## CM-14 - two estimation frameworks in one result set

The counterfactual regression framework and the marginalised framework used by the most widely
cited mediation package gave proportions mediated of **0.636** and **0.394** on identical data -
a factor of 1.62. Neither is an error. They decompose on different scales: one on the excess
relative risk scale of the ratio measure, the other on the risk-difference scale marginalised
over the observed covariate distribution.

A paper whose table comes from one and whose abstract percentage comes from the other is
internally inconsistent in a way no reader can detect. The engine picks one framework per run and
writes the scale into every table footnote.

The two also name things differently. The correspondence, verified numerically:

| Marginalised framework | Counterfactual regression framework |
|---|---|
| ACME (control) | pure natural indirect effect |
| ACME (treated) | total natural indirect effect |
| ADE (control) | pure natural direct effect |
| ADE (treated) | total natural direct effect |
| ACME / ADE (average) | *no corresponding estimand* |

The "(average)" rows are a convenience output of that package alone; there is no counterfactual
estimand they correspond to. If you report them, say so.

---

## CM-15 - E-value without the confidence-limit value

The E-value for the point estimate answers "how strong would unmeasured confounding have to be to
move the estimate to the null." The E-value for the confidence limit closest to the null answers
"how strong to make the finding non-significant." The second is the one a reviewer asks about,
and it is always the smaller of the two.

Related trap, handled elsewhere in the engine: the convenience sensitivity function in one of
these packages applies the ordinary E-value formula to whatever ratio it is given and treats an
odds ratio as if it were a risk ratio. On a 15.6% outcome prevalence that turned an E-value of
1.667 into 2.187 - a 31% overstatement of robustness - with no message. This module computes
E-values with an explicitly declared rare-outcome convention (`--outcome-rare`, which it refuses
to guess) and states the convention in the table.

---

## CM-16 - many candidate mediators, no stated multiplicity position

Screening four or more candidate mediators is a multiple-testing problem whether or not it is
described as one. The house rule across this suite is that a correction is **never** applied
automatically - the choice belongs to the analyst and depends on whether the mediators were
pre-specified. What is not acceptable is leaving the question unanswered, so the rule flags a run
that screened four or more without `--multiplicity "..."`.

State it in one line: "a single pre-specified mediator hypothesis; the remaining mediators are
exploratory", or "Benjamini-Hochberg correction applied across the K mediator tests", or whatever
is true.
