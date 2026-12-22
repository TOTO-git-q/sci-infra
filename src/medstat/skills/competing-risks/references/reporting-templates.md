# Reporting templates

Source: `research/phase2/P1-competing-risks.md` sec 4.1 (the template library) and sec 3.2/3.4
(the surrounding table/footnote conventions). These are the exact sentences `scripts/cr_report.R`
registers with `_shared/scripts/report_engine.R`'s `declare_template()`/`fill()` and uses to build
`draft/*_draft.md`. Read this file when you want to know exactly what wording a run will produce,
or when adapting the wording for a manuscript.

## Why these are templates, not free prose

Every other Methods/Results sentence in this suite (assoc-workflow, rcs-analysis) is assembled with
ordinary `sprintf()`/`paste0()` glue, because most of that prose has many optional clauses and no
single "this exact wording or nothing" requirement. The five sentences below are different: P1
sec 4.1 is unambiguous that they must be used **verbatim**, because the literature-review evidence
behind them (Austin PC, Fine JP. *Stat Med* 2017;36:4391-4400, PMID 28913837) is specifically about
which *wordings* are wrong, not which numbers are wrong. 44% of 55 surveyed 2015 papers described a
subdistribution hazard ratio as an effect on risk (directionally fine, magnitude wrong); 9% described
it as a literal risk multiplier ("sHR=2 means twice the risk") -- flatly incorrect. `declare_template()`
registering these as fill-in-the-blank templates (rather than hand-writing the sentence at each call
site) is what makes "cannot silently drift into one of those wrong phrasings" a build-time guarantee
instead of a style convention someone might forget.

## The five templates

### `cr.sdhr.direction` -- default, always safe to use when reporting an sdHR

> In the Fine-Gray subdistribution hazard model, {exposure} was associated with a {higher/lower}
> cumulative incidence of {event} (subdistribution hazard ratio [sHR] {est}, 95% CI {ci}; {p}).
> The subdistribution hazard ratio indicates the direction of the association with cumulative
> incidence but does not directly quantify its magnitude.

Why the second sentence is mandatory, not optional decoration: this module's own reproduction of
Austin 2017's finding (`research/phase2/P1-competing-risks.md` sec 4.1) shows the true risk ratio
(CIF ratio at a given time point) for the same sdHR of 2.545 moved between 2.145 and 2.613 across
follow-up -- a **function of time** -- while the sdHR is a single constant. "sHR is approximately
the risk ratio" is not merely imprecise, it compares a constant to a moving target.

### `cr.sdhr.rare` -- appended only when cumulative incidence stayed below 10% throughout

> Because the cumulative incidence of {event} remained below 10% throughout follow-up, the
> subdistribution hazard ratio approximates the odds ratio for the cumulative incidence function.

This is the one place a magnitude-flavoured statement about sdHR is licensed at all (Austin 2017's
low-incidence approximation, verified in P1 sec 4.1: sdHR 2.545 vs OR-of-CIF 2.212-2.696, agreement
within 6% when every group's CIF stayed under 0.10). `run_cmprsk.R` determines this automatically
from the fitted CIF values at the requested time points -- it is never asserted by hand.

### `cr.sdhr.absolute` -- MANDATORY whenever any sdHR is reported (P1 sec 4.1 MUST-4)

> At {horizon}, the adjusted cumulative incidence of {event} was {risk_hi}% (95% CI {ci_hi}%) in
> {group_hi} versus {risk_lo}% (95% CI {ci_lo}%) in {group_lo}, an absolute risk difference of {rd}
> percentage points (95% CI {rd_ci} percentage points).

This is the number a reader actually wants and an sdHR cannot give them (P1 sec 3.3). `cr_qc.R`'s
CR-02 rule refuses to let a draft through with an sdHR sentence and no accompanying instance of this
one (see `qc-rules.md`). Under a complex survey design this sentence still appears but with "not
estimable" in place of every CI (see `troubleshooting.md`'s note on why an adjusted, design-based CI
is not available there) plus a trailing sentence saying so explicitly -- never a fabricated CI.

### `cr.cshr.etiologic` -- for reporting a csHR

> In the cause-specific hazard model, {exposure} was associated with a {N%} {higher/lower} rate of
> {event} among participants who remained event-free (cause-specific hazard ratio [csHR] {est}, 95%
> CI {ci}; {p}). Cause-specific hazard ratios describe the rate of the event among those still at
> risk and do not, on their own, imply a corresponding change in cumulative incidence.

Unlike sdHR, a plain "N% higher/lower rate" magnitude claim IS licensed for a csHR (it is an ordinary
hazard ratio in every sense that matters for that framing) -- what is NOT licensed is inferring
anything about cumulative incidence from it (Austin 2017, quoted verbatim in P1 sec 2.1: "Neither the
direction of the cause-specific hazard ratio nor its statistical significance provides information
about the direction or the significance of the association of the covariate with the CIF"). This
module's own worked example of exactly that trap: age's csHR for PCM progression is 1.16 (higher
rate, not significant) while its sdHR for the same outcome is 0.83 (lower cumulative incidence,
significant) -- both numbers are correct simultaneously, because older participants die of competing
causes before they can progress to PCM.

### `cr.methods.definition` -- Methods, first (and only) occurrence of both abbreviations

> Competing-risks analyses were conducted using two complementary model families. Cause-specific
> hazard models estimate the effect of covariates on the instantaneous rate of the event of interest
> among participants who remain free of any event. Fine-Gray subdistribution hazard models estimate
> the effect of covariates on the cumulative incidence function, with the risk set additionally
> retaining participants who have experienced a competing event.

Every generated Methods section includes this sentence exactly once, regardless of how many event
types or covariates are involved -- it is the reader's only formal definition of what "csHR" and
"sdHR" mean before either abbreviation is used unqualified in Results.

### `cr.sdhr.crossing_override` -- replaces `cr.sdhr.direction` when CR-05 triggers

> The cumulative incidence functions for {group A} and {group B} crossed at approximately {t},
> and the proportional subdistribution hazards assumption was strongly violated ({P value}). A
> single subdistribution hazard ratio therefore does not summarise the association adequately;
> cumulative incidence at prespecified time points is reported instead.

This is not in P1 sec 4.1's original five-item table; it is the sec 8.2 CR-05 mechanism, registered
as its own template (not a variant of `cr.sdhr.direction`) so the two sentences can never accidentally
collide or partially merge. `cr.sdhr.absolute` still follows it -- a crossing CIF pair is exactly the
case where the absolute-risk numbers matter most.

## MUST rules this file exists to make mechanical

1. Never report an sdHR as a risk ratio, relative risk, "X-fold" change, or a literal risk multiplier
   (`cr_qc.R`'s CR-02 scans the drafted text for exactly this pattern and blocks the draft).
2. Never let a csHR's direction/significance stand in for a claim about cumulative incidence.
3. Never report an sdHR without also reporting the absolute-risk number at a specified time.
4. Always define both abbreviations once, in Methods, before either is used unqualified.
5. When the compared CIFs cross under a strongly-violated proportional-subdistribution-hazards
   assumption, do not report a single sdHR for that contrast -- report the absolute risk instead
   (`cr.sdhr.crossing_override`).

See `references/qc-rules.md` for how CR-01..CR-06 enforce the above mechanically, and
`references/troubleshooting.md` for the numbers behind each rule.
