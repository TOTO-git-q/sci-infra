# Death, and the other events that end the recurrent process

Source: `acceptance/exemplars/recurrent-events/PACK.md`, sections V-5, V-6, W-4, F-4, T-4.

## Why `--terminal-event` has no default

Of the 21 exemplar papers whose full text the PACK holds, **11 declare nothing at all** about how
death was handled. That is the majority, and the PACK's S1 appendix rules against it anyway - the one
place where it does. The reasoning is that "not writing anything" is not a third method; it is an
omission, and the reader cannot tell which of the three things the authors did.

The authority for treating it as a decision that has to be taken is Cook and Lawless, as quoted
verbatim in PMID 40924421:

> when a terminal event (such as death) prevents us from observing a recurrent event process (such as
> bleeds), it is possible that the 2 events are correlated, so joint modeling of the 2 events may be
> necessary

So `--terminal-event` is required, with three values.

## `censored`

Death ends follow-up and nothing further is done. The Methods draft says so and states the price:
this assumes the terminal event is independent of the recurrent process given the covariates. When
participants who die are also the ones prone to events, the rate is underestimated.

PMID 37286215 is the exemplar for stating it well, because it also gives the assumption's cost:

> We censored infants at the first of the following events: migration, age 12 months, or death (no
> deaths occurred).

Choose this when the terminal event is rare, or genuinely unrelated to the outcome process. Say which.

**With and without `--death`, this branch writes two different paragraphs, and the difference is not
cosmetic.** The exemplar above can write "(no deaths occurred)" because it *ascertained* death and
counted zero. Without a `--death` column the terminal event was never observed at all, so there is no
count to report: the draft says that follow-up ended at the administrative end of the observation
period, that the terminal event was not recorded in the analysis data set, and what the resulting
independence assumption costs. Reporting "0 such events occurred" for something nobody measured is a
fabricated number, and the fact that it reads like the exemplar makes it worse rather than better.
Neither paragraph names a command-line flag or refers to "this module": a Methods section describes
an analysis, not the tool that ran it, so where a flag would have been named the draft names the
model instead ("a joint frailty model that estimates the recurrent and terminal processes together").

## `joint_frailty`

Needs `--death`. Fits `frailtypack::frailtyPenal()` with `recurrentAG = TRUE`: one hazard for the
recurrent process, one for the terminal event, and a shared frailty term linking them.

The resulting table (T-4) has a shape that is not optional. Two blocks of covariate effects with
**two parameter rows sandwiched between them**:

| Row | What it is |
|---|---|
| `Patient-to-patient heterogeneity, estimate (95% CI)` | the frailty variance. Above zero means participants differ in their underlying event rate beyond what the covariates explain |
| `Parameter indicating association between recurrent {events} and {death}, estimate (95% CI)` | the link. `frailtypack` writes the terminal hazard as `u^alpha * lambda_0(t) * exp(X gamma)`, so **0**, not 1, is the value at which the two processes are unrelated; above 0 means participants prone to more events also die sooner. The row carries its own `null_value`, and the P value, the T-4 footnote and the Results sentence all read that one field - the direction is claimed only when the interval excludes it |

Those two rows are the entire information gain of a joint frailty model over two separate Cox models.
RE-11 fails if either is missing.

Two implementation notes worth knowing:
- frailtypack parameterises the frailty variance as the square of its internal parameter, so the
  standard error comes back through the delta method: `SE(theta) = 2 * sqrt(theta) * SE(sqrt-theta)`.
  The module uses the inverse Hessian (`varH`); frailtypack's own `print` shows the `varHIH` variant,
  which differs in the fourth decimal place on the PACK's worked example.
- `--frailty-hazard` selects the baseline. `Weibull` is the default and is what PMID 38581389
  prespecified ("a piecewise constant Weibull baseline hazard").

## `composite`

Needs `--death`. Folds the terminal event into the endpoint: a participant who dies contributes that
death as their final event instead of being censored at it. The analysed outcome becomes the
composite, and the Methods draft says so and counts the terminal events that entered it.

This is what PMID 36469914 ("all hospitalizations or death") and PMID 37632415 ("composite of total
HF hospitalizations and cardiovascular death") do. It sidesteps the dependence problem rather than
modelling it, at the cost of an endpoint that mixes two different things.

## What a terminal event does to the figures

V-6 makes the cumulative-event figure optional - 8 of 21 full texts draw one - but attaches a hard
rule to it once it is drawn.

**With a terminal event present, the naive Nelson-Aalen mean cumulative function is the wrong
curve.** It conditions on remaining alive, so it reports the mean event count among survivors rather
than in the cohort. The module switches to the **Ghosh-Lin** estimator, which weights each increment
by the probability of still being alive:

```
mu(t) = sum over event times s <= t of  S(s-) * dN(s) / Y(s)
```

with `S` the Kaplan-Meier estimator of the terminal event. The curve is always at or below the naive
one. The interval comes from a subject-level bootstrap (`--mcf-boot`, default 200), because the
analytic variance of this estimator is not implemented here and the figure legend says which one it
is. RE-12 fails if a terminal event is present and the figure was drawn with Nelson-Aalen anyway.

The legend follows PMID 37099283 Figure 2 verbatim in naming the competing risk:

> Cumulative incidence of total HF events with cardiovascular death as a competing risk, plotted
> using the method of Ghosh and Lin.

## Where this module ends and `competing-risks` begins

Competing risks are about **event types** - death from this cause versus that one, mutually
exclusive. Recurrent events are about **event counts** - the same event, more than once. They are
orthogonal, and they stack: a recurrent process with a terminal event is exactly the overlap, which
is why joint frailty and Ghosh-Lin live here rather than there. If the question is "what is the
cumulative incidence of the first cardiovascular death when non-cardiovascular death competes", that
is `competing-risks`. If it is "how many heart-failure hospitalisations does each arm accumulate,
given that some patients die along the way", it is this module.
