# SC-01 .. SC-19: what each guardrail checks, and where it comes from

Every rule here carries a source line. Under the replication SOP a rule that cannot point at an
exemplar, a tallied convention, or a methods source does not get written, so there are no
speculative "what if the user does something odd" traps in this list.

Severity means: **critical** - the estimate is wrong or uninterpretable if this fails;
**warning** - the output is usable but a reviewer will ask; **info** - a record of what was done.

Three of these are hard interlocks that stop the run in the engine with a typed error before the
QC report is written. The QC row then records the decision rather than leaving the refusal
ambiguous.

---

| Code | Check | Severity | Typed error | Source |
|---|---|---|---|---|
| SC-01 | The design route is resolved and recorded, and the report says whether it was chosen by `--design` or routed from the supplied columns | info | `MS_DESIGN_UNRESOLVED` when nothing resolves | PACK V-1 routing table |
| SC-02 | An SCCS run has taken a position on the pre-exposure window: either a length, or an explicit waiver | warning | `MS_PRE_WINDOW_REQUIRED` | PACK V-7. Four of the five A-layer SCCS papers fit one: A01 90 days, A02 21 days, A09 two pre-windows, A08 a 14-day washout. The exception, A03, has death as its outcome, so its reference period already sits after the exposure |
| SC-03 | The day-0 policy is recorded, and an exclusion carries its stated reason into the Methods | info | - | PACK V-6: four of four exemplars that take a position exclude day 0. Wording from W-9 |
| SC-04 | Overlapping dose-1 and dose-2 risk windows are not folded into either dose | **critical** | `MS_OVERLAPPING_RISK_WINDOWS` | PACK V-1 last row / A08: folding the overlap into the first interval overestimated the first dose by 6.0-26.0%, into the second by 7.3-34.0% |
| SC-05 | No estimate is released for a risk window holding fewer than two events | warning | - | PACK V-11 / A02: *"RI was not estimated for risk periods with <2 cases."* |
| SC-06 | The main table carries a reference row, printed as `1.00` with no P value | warning | - | PACK T-1. Not applicable to the case-crossover route, whose referent is the matched control day |
| SC-07 | Every window row gives both the event count and the person-time | warning | - | PACK T-1 hard rule; A01, A02, A08 and A09 all do it |
| SC-08 | Aggregated counts were screened for overdispersion before any estimate was reported | info | - | PACK V-4 / A10's own Methods; Armstrong 2014 (anchor C-3) |
| SC-09 | Conditional logistic regression was not used on overdispersed aggregated counts | **critical** | - | Anchor C-3 rule 1: conditional logistic cannot represent overdispersion, so with a dispersion above 1 it understates the uncertainty |
| SC-10 | The time-trend handling matches the route, and any adjustment that was requested but not fitted says so | info | - | PACK V-8: SCCS and SCRI model age and calendar time; the time-stratified case-crossover absorbs both by matching |
| SC-11 | The referent-matching dimensions are recorded | info | - | PACK V-9: year x month x day of week by default, hour added for an hourly exposure |
| SC-12 | The effect-measure name matches the route | warning | - | PACK V-2 |
| SC-13 | Effect modification is carried by an interaction term released as an ROR | **critical** | - | PACK V-10 / A11, which fits a third model precisely so that the two strata can be compared properly |
| SC-14 | An advisory when more than 20 estimates are released across outcomes, windows and doses | info / warning | - | PACK V-12 / A02, which prespecified alpha `<0.001` for 48 tests. Advisory only: nothing is changed automatically |
| SC-15 | A death outcome is not analysed with a standard SCCS | **critical** | `MS_ASSUMPTION_VIOLATED` | PACK V-1 row 5 / A03: death precludes later exposure and ends observation, so A2 and A3 fail together |
| SC-16 | Every reader-facing variable has a label | warning | `MS_MISSING_LABEL` when `--labels` is absent entirely | suite convention: no raw column name on a reader-facing surface |
| SC-17 | The Methods draft states the design's assumptions and how each was handled | warning | - | PACK W-8, monograph section 2.4.1 (A1-A4) |
| SC-18 | A reporting-guideline sentence is emitted | info | - | PACK W-16: six of eleven A-layer papers state STROBE and none states anything else. Suppress with `--no-strobe` |
| SC-19 | The reference-period direction is stated, in the schematic and in the Methods | warning | - | PACK V-5: the direction is never left to a silent default |

---

## The three interlocks in detail

### SC-04, overlapping dose risk windows

Detected by comparing, for every individual, whether dose 2 plus the risk window's start falls
before dose 1 plus its end. If any individual overlaps and `--overlap-model` is not `three-part`,
the run stops and names the bias magnitudes. There is no flag that will merge the overlap silently.

**What to do:** shorten the risk window so the doses separate, drop the second dose from the
analysis, or fit the AJE 2026 three-part model outside this module (it is not implemented here -
see Known limitations in SKILL.md).

### SC-09, conditional logistic on overdispersed counts

The aggregated route always runs a quasi-Poisson fit first and records the dispersion. With
`--overdispersion auto` (the default) the main model switches to quasi-Poisson above 1.2;
`poisson` and `quasipoisson` pin it either way, and the value is in
`qc/<prefix>_diagnostics.csv` regardless. The London worked example that the smoke test pins has a
dispersion of 1.370278, which is exactly the situation Armstrong 2014 warns about.

### SC-15, death as the outcome

`--outcome-is-death` on the standard SCCS route stops immediately. The alternatives, in the error
message: `--design sccs-modified` with `--censor`, `--design scri`, or `--design case-crossover`.

---

## Reading a "not applicable"

A rule that does not apply to the route you ran is reported as `not applicable`, with a sentence
saying why. That is deliberate: a check silently missing from a report is indistinguishable from a
check that was never written, and the whole point of the report is that the reader can see what was
and was not examined.
