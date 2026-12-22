# RE-01 .. RE-24: what each guardrail checks, and where it comes from

Every rule carries a PACK source line. Under the replication SOP's admission rule, a rule nobody
could point at an exemplar, an official document or a package regression test for does not get to
exist - so there are no speculative "what if the user misuses X" interceptions in this list.

Two of the twenty-four are **hard interlocks**: they stop the run in the CLI with a typed error before the
QC report is written, and their row in the report is the record of what was refused. The rest report,
pass or fail, and never stop anything.

| Code | Check | Severity | Source |
|---|---|---|---|
| RE-01 | The total-event estimator is resolved and named in the Methods, the table footnote and the QC record | info | V-1a, plus its footnote on PMID 42148875, which names no model at all in its Methods |
| RE-02 | `--terminal-event` was declared | **critical, interlock** | V-5: 11 of 21 full texts declare nothing; Cook and Lawless via W-4 |
| RE-03 | Both the first-event and total-event analyses were released | critical in cardiology, warning elsewhere | V-2 and the S1 appendix: cardiology 14/18 dual, respiratory 2/11 |
| RE-04 | Follow-up really does run past the first event | critical | W-1 verbatim (PMID 40803836) |
| RE-05 | The negative binomial run declares response, log-time offset and overdispersion | warning | W-6 verbatim (PMID 42153327) |
| RE-06 | The wide/long reshape left the total follow-up unchanged | **critical, interlock** | C-1d, `?bladder` verbatim |
| RE-07 | The effect measure is named to match the estimator | warning | V-3 |
| RE-08 | Andersen-Gill, Wei-Lin-Weissfeld and Lin-Wei-Yang-Ying are spelled correctly | info | V-7 |
| RE-09 | The event account gives all three numbers | warning | W-8 verbatim (PMID 38581389) |
| RE-10 | WLW reports the consistency test | warning | T-6 (PMID 38581389 Figure 3) |
| RE-11 | Joint frailty prints the frailty variance and the association parameter | critical | T-4 (PMID 40924421 Table 2) |
| RE-12 | The cumulative-event figure names its estimator, and uses Ghosh-Lin when a terminal event is present | critical | V-6, F-3, F-4 |
| RE-13 | Every rate ratio is a model coefficient, not a quotient of printed rates | info | C-2's reverse warning |
| RE-14 | NNT interval is finite only where the rate-difference interval excludes the null; otherwise NNTB to infinity to NNTH | warning when the interval spans the null | T-3 |
| RE-15 | The reference column is written out | info | T-3 |
| RE-16 | A disagreement between the first and total analyses is reported rather than chosen between | warning when they disagree | W-9 verbatim (PMID 40803836 Discussion) |
| RE-17 | Every estimator that was fitted is reported | info with two or more, warning with one | W-10 (PMID 37099283) |
| RE-18 | Labels cover every reader-facing variable | warning | suite convention |
| RE-19 | The proportional-hazards assumption was examined | warning when rejected | W-11 (PMID 37099283 Discussion) |
| RE-20 | Multiplicity advisory above 20 released estimates | advisory | suite convention |
| RE-21 | Every fitted model reached convergence | **critical** when one did not | audit-0902 F-1; frailtypack's own `istop` (?frailtyPenal) |
| RE-22 | No released effect estimate has a zero-width confidence interval | **critical** when one does | audit-0902 F-1 |
| RE-23 | Every released point estimate lies inside its own confidence interval | **critical** when one does not | audit-0902 F-1 |
| RE-24 | The Wei-Lin-Weissfeld follow-up truncation is on the record with its numbers | warning when it happened | audit-0902 F-10 |

## The two interlocks in detail

**RE-02 / `MS_TERMINAL_EVENT_REQUIRED`.** The run stops before anything is fitted. The message names
the three values and says what each is for. There is no default, and no "the data has no death column
so I will assume censoring": the assumption has to be typed.

**RE-06 / `MS_FOLLOWUP_NOT_INVARIANT`.** Every reshape - wide to long, long to wide, per-subject
aggregation, and the composite branch's folding of the terminal event into the endpoint - ends by
comparing the total observed follow-up before and after. A mismatch is a typed error and never a
warning, because `?bladder` records this as a *silent* failure:

> Note that in transforming from the WLW to the AG style data set there is a quite common programming
> mistake that leads to extra follow-up time for 12 subjects: all those with follow-up beyond their
> 4th recurrence. ... it results in the addition of a small amount of immortal time bias and shrinks
> the fitted coefficients towards zero.

A bias that shrinks estimates towards the null and produces no error message is exactly the kind that
survives peer review.

**The one place the invariant is directional, and why.** `?bladder`'s mistake is about the *wide to
long* re-expression, where the same follow-up has to come out of the transform intact. The
`--wlw` by-event-order table is not that transform: it replicates every participant across K marginal
models, and there is no order-(K+1) model for a participant who reached event K and stayed under
observation to contribute their remaining time to. On that branch the assertion therefore keeps only
the half that matters - follow-up being **added** is still `MS_FOLLOWUP_NOT_INVARIANT` - and a
shortfall is reported as `MS_WLW_FOLLOWUP_TRUNCATED`, naming the amount, the number of participants
affected and the flag (`--wlw-orders`) that carries more of it. Applying the strict form here refused
`--wlw` at its own default cap on any cohort where somebody outlives their K-th event, which is
almost all of them; `bladder` passes it only because nobody in `bladder` is observed past their 4th
recurrence.

**RE-10 / `MS_EMPTY_EVENT_ORDER`.** A Cox model containing a stratum with no events returns `NA` for
every coefficient in the fit, so a single empty event order would otherwise turn the whole of T-6,
the consistency test and the by-order rows of the effect table into `NA`. Empty orders are dropped
from the fit with a typed warning naming them, printed as `NA` rows with a footnote saying they are
not estimable, and excluded from the consistency test; every other order is estimated as usual.

## The one rule whose severity depends on `--specialty`

RE-03. V-2 counts 21 of 46 papers reporting both analyses - not a majority overall. Split by
specialty it is 14/18 in cardiology and 2/11 in respiratory medicine, which are two different
traditions rather than one weak one. The S1 appendix ruled: dual reporting is this module's default
everywhere, `--events first` or `--events total` earns a typed warning, and under
`--specialty cardiology` it is refused with `MS_DUAL_COLUMN_REQUIRED`.

## Rules that report "not applicable"

A rule about an analysis that did not run reports `not applicable` rather than `pass`. RE-05 on a run
with no negative binomial model, RE-10 without `--wlw`, RE-11 without a joint frailty fit, RE-12 with
`--no-mcf`, RE-16 when only one of the two analyses was released. A refused branch is never
ambiguous, and "not applicable" never counts as a pass in the summary line.

## RE-21 .. RE-23: the convergence-and-degeneracy gate (audit-0902 F-1)

These three came out of the 2026-09-02 blind-user audit, not the PACK, and they are the only rules
here whose source is this suite's own failure rather than the literature.

On the audit's heart-failure data `frailtypack::frailtyPenal()` returned `istop = 4` -- its own
documented code for "a numerical problem has occurred in the likelihood calculation". The engine
warned on the console and then wrote the optimiser's stopping point into `tables/*_joint_frailty.md`
as a finished table: every one of the twelve covariate cells read `1.65 (1.65-1.65)` with
`P <0.001`, the frailty variance and association parameter sat exactly on their `0.25` / `1.00`
starting values, `qc/*_qc.md` said `0 flagged`, and the drafted Results interpreted the number as a
real, direction-reversed finding. Nothing on disk contained the word "converge".

- **RE-21** reads the fitting package's own convergence status (`istop` for `frailtyPenal`), fails
  at critical severity, and names both the model and the package's return code. The block is then
  withheld everywhere at once: `--` in every estimate cell of T-4 with a footnote saying the model
  did not converge, no sentence in the Results beyond "The joint frailty model did not converge;
  estimates are not reported.", no row in `effect_table.csv`, no entry in W-10's
  "alternative estimators" sentence, and `converged: false` plus the return code in
  `provenance/*_results.json`. The engine also raises the typed warning
  `MS_MODEL_NONCONVERGED` on the console.
- **RE-22** scans every estimate the run actually releases and fails on any confidence interval of
  zero width. A zero-width interval is not a precise estimate; it is the absence of one.
- **RE-23** scans the same set and fails on any point estimate lying outside its own interval, which
  cannot happen for a single fitted model and means the estimate and the interval came from
  different objects.

RE-22 and RE-23 deliberately scan only what is RELEASED, so a block RE-21 has already withheld is
not double-counted. RE-11 stops claiming a pass on a withheld joint frailty block and reports
`not applicable` instead.

## RE-24: the by-order truncation carve-out (audit-0902 F-10)

`MS_WLW_FOLLOWUP_TRUNCATED` is a documented, intended carve-out with real numbers in it (see RE-06
above), and it used to exist only as transient console text. RE-24 puts the same sentence -- event
order K, the number of participants observed past it, and how much follow-up the by-order table
therefore does not carry -- into the QC report, which is the file Step 6 tells the reader to open.
It is a `warning`-severity `pass`, never a failure: the truncation is how a Wei-Lin-Weissfeld table
is built.

**RE-21 / `MS_MODEL_NONCONVERGED` as an interlock.** Withholding a block only works while some other
model still carries the headline number. When the non-converged model IS the primary estimator
(`--estimator joint-frailty`), T-1, the forest figure, the abstract line and `effect_table.csv`
would all be reading from the optimiser's stopping point, so the run is refused with
`MS_MODEL_NONCONVERGED` before any of them is written. As a sensitivity analysis it is withheld and
the run continues.
