# QC guardrail rules: CR-01 .. CR-06

Source: `research/phase2/P1-competing-risks.md`. Implemented in `scripts/cr_qc.R`'s `run_qc()`;
rendered by `render_qc_md()` into `qc/*_warnings.md`. This file has the full rationale, severity,
and blocking status for each rule -- read it when a rule triggers and you want to know why, or when
deciding whether to `--force` past a blocking one.

Blocking set: **CR-02, CR-03**. Every other rule is reported but never withholds the draft.

| Rule | Severity | Blocking | What it checks |
|---|---|---|---|
| CR-01 | low | no | Sum of per-event 1-KM curves exceeds 1 (evidence, not a gate) |
| CR-02 | high | **yes** | sdHR/csHR misreading scan + "sdHR without absolute risk" |
| CR-03 | high | **yes** | Cause-of-death code granularity inconsistent across pooled cycles |
| CR-04 | high | no (structural) | RCS/quantile basis built pre-finegray()-expansion |
| CR-05 | high | no (rewords instead) | CIF crossing + proportional-subdistribution-hazards violation |
| CR-06 | high/medium/low | no (evidence) | Austin's >10% competing-event triage |

## CR-01 -- sum of per-event 1-KM curves exceeds 1

**Source**: P1 sec 1.3. **Never blocking** -- P1 is explicit that this is "a purely mechanical
check", evidence for why CIF is necessary, not a reason to refuse output.

Two proper CIFs (for two mutually exclusive event types) sum to exactly the "any event" 1-S(t); two
1-KM curves (each computed by treating the OTHER event type as censoring) do not have this property
and can sum to more than 1. `km_sum_check()` computes this sum at every requested time point and
records the earliest time it crosses 1. On this module's own `mgus2` worked example the crossing
happens at month 300 (two 1-KM curves sum to 109.2%) -- a concrete, dataset-specific number that is
far more persuasive in a Methods/Discussion paragraph than an abstract argument about estimator bias.

## CR-02 -- sdHR/csHR misreading scan (BLOCKING)

**Source**: P1 sec 4.1's `CR-02` (verbatim rule id from the report). Cannot be disabled by any
`--quiet`-style flag; only an explicit `--force` overrides it, and the override is written to
`provenance/`.

Three independent conditions, any one of which triggers:

1. An sdHR-adjacent risk-ratio phrase is found in the drafted text: `-fold`, `times the risk`,
   `times higher risk`, `risk ratio`, `relative risk`, or a bare `RR`. These are the exact phrasings
   Austin 2017's literature review found in real 2015 papers (see `reporting-templates.md`).
2. A cause-specific hazard ratio sentence sits near `cumulative incidence`/`absolute risk`/
   `probability` language without the required disclaimer nearby.
3. Any sdHR is reported without an accompanying absolute-risk number at a specified time point
   (P1 sec 4.1 MUST-4, `cr.sdhr.absolute` never fires).

If this rule blocks a run and the underlying reason is (3), the fix is usually to supply
`--treatment` so the absolute-risk contrast can be computed -- not to override the rule.

**What the scan actually reads**: by default, ONLY this engine's own generated Methods/Results text
(which, being built entirely from the fixed templates in `reporting-templates.md`, never trips
condition 1 or 2 on its own -- those two conditions exist for user-written prose). Pass
`--scan-draft PATH` to also feed a file of your own manuscript text (a Discussion paragraph, a
manually-edited draft, ...) through the same scan; without it, conditions 1 and 2 cannot trigger on
anything you wrote yourself, only condition 3 (missing absolute risk) is reachable through the CLI
alone.

## CR-03 -- cause-of-death cycle-granularity check (BLOCKING)

**Source**: P1 sec 6.2. Runs only when `--cycle-var` is given.

`ucod_granularity_check()` compares the set of distinct codes in `--raw-cause-var` (defaults to
`--status` if not given) across every level of `--cycle-var`, and flags any cycle that is **missing
at least one code seen in another pooled cycle** -- not merely "has a smaller code count" (a
count-only check misses the case where one cycle's coarser code happens to be assigned the same
number of distinct values as the finer cycles use, verified as a real detection gap while building
this module; see `troubleshooting.md`). The canonical real-world trigger is NHANES's 2015-2018
public-use Linked Mortality File, whose `UCOD_LEADING` field is collapsed to `{001,002,010}` for
disclosure-control reasons while earlier cycles carry up to 10 categories -- a fact that is easy to
miss because it produces no error and no obviously-wrong number, only a cycle-inconsistent outcome
definition. `qc/*_ucod_granularity.csv` lists the exact code set (and the codes missing relative to
other cycles) for every cycle, for the write-up's Methods/Limitations text.

## CR-04 -- RCS/quantile basis built pre-expansion

**Source**: P1 sec 7.2. **Not a runtime data condition** -- this engine's only code path
(`run_cmprsk.R`) computes the spline basis exactly once, on the pre-`finegray()`-expansion
complete-case set, and `cbind()`s it in before any `finegray()` call. There is no CLI flag that
could reorder that. The rule exists as a dormant safety net (it would only ever trigger from a
future code change, not from any data a user could supply) and as an audit-trail record that the
guarantee was checked, not merely assumed.

A separate, purely informational message (not this QC row) reports how much the spline knots
*would* have shifted had they been computed on the expanded data instead -- this demonstrates the
landmine's real magnitude on the actual dataset (P1 sec 7.2's reported range is a 0.3-0.6 knot shift
and up to a 24% change in the nonlinear coefficient) without implying anything went wrong in this run.

## CR-05 -- CIF crossing + proportional-subdistribution-hazards violation

**Source**: P1 sec 8.2. Never blocks the whole draft; instead swaps the wording of the affected
event's sdHR sentence (`cr.sdhr.crossing_override` replaces `cr.sdhr.direction`, see
`reporting-templates.md`).

Triggers only when BOTH conditions hold for the same event/treatment contrast: the two groups' CIF
curves cross at some point in the requested follow-up window, AND `cox.zph()`'s GLOBAL P on the
Fine-Gray model is below 0.001. A crossing alone (curves briefly touch, no real reversal) or a mild
proportional-hazards violation alone (common in large samples, not usually disqualifying) does not
trigger this; both together mean a single sdHR is a time-weighted average across a period where the
association's direction itself reverses, and Austin's guidance (quoted in P1 sec 8.2) is to report
prespecified-timepoint absolute risk instead of a summary hazard ratio for that contrast.

## CR-06 -- Austin's >10% competing-event triage

**Source**: P1 sec 1.1. **Never blocks anything** -- purely a mechanical percentage calculation and
a citation, computed once per run for the nominated `--event-of-interest`.

The percentage's denominator is `n_event + n_compete` -- every participant who had ANY event
(censored participants excluded) -- i.e. "share of all OUTCOMES", matching Austin's own quote
("percentage of competing events") and P1 sec 1.1's table header. This is deliberately NOT
`n_compete / n_total` ("share of the cohort", including censored participants): the two can put the
same configuration in different tiers (a cohort with a low overall event rate but a very
competing-event-dominated outcome mix should still land in the "high" tier).

| Competing-event share (of all outcomes) | Tier | Behaviour |
|---|---|---|
| < 5% | info | Runs normally; 1-KM and CIF differ only slightly |
| 5-10% | medium (warning) | Runs normally; a sensitivity comparison against 1-KM is suggested |
| > 10% | high | Runs normally; Methods automatically cites Austin's threshold; the descriptive KM figure (if produced) carries its disclaimer |

Note this module treats ">10%" as informational everywhere except the one place P1 sec 4.2 makes it
an actual hard block: reading a 1-KM number as a cumulative-incidence number for a table/summary.
That block is not a QC row at all -- it is `guard_cif_estimator()`'s `MS_INVALID_ESTIMATOR` error,
raised at the one seam in this engine that could route a 1-KM estimate into a CIF-labelled output
(see `troubleshooting.md`).
