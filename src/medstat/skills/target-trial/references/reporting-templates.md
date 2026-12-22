# Reporting templates -- what is fixed, what is filled, and why

Source: `research/phase3/P3-target-trial.md` section 10. The executable copies live in
`scripts/tte_report.R` as `TT_TPL_*` string constants.

## The rule

The templates are **transcribed verbatim and never rewritten with generated prose**. `tt_fill()`
substitutes only brace-delimited `{FIELD}` tokens, and it refuses to render if a field named in the
template was not supplied or resolved to an empty value -- so a template can never silently emit a
literal `{RISK_A}` or a blank where a number belongs. Every value handed to `tt_fill()` is formatted
from the stored numeric fields of `provenance/analysis_bundle.rds`, which is what makes TT-25's
recompute-and-compare check meaningful rather than circular.

This is not stylistic conservatism. A target-trial emulation's Methods and Limitations sections are
where the claim ceiling is set, and free-form generated prose is exactly where an over-claim gets
introduced. Fixing the sentences and filling only the numbers means the ceiling cannot drift from
run to run.

## Which templates a run uses

| Route | Methods sections rendered |
|---|---|
| any | 10.1 design and estimand |
| `msm` | 10.2 MSM-IPTW |
| `ccw` | 10.3 clone-censor-weight, plus one supplementary sentence (below) |
| `sequential` | 10.4 sequential trials, plus the same supplementary sentence |

Results always render 10.5 (cohort and weights, with one of the two `{POSITIVITY_SENTENCE}`
variants), 10.6 (primary effect, with `{HR_SENTENCE}` present only when a hazard ratio was
requested and estimated), and 10.7 (sensitivity). The limitations paragraph of 10.8 is fixed text
with no fields and is always appended.

**The supplementary sentence.** Spec 10.3 and 10.4 describe the CCW and sequential designs but
leave the truncation percentiles, the bootstrap count, the resampling unit and the seed unstated --
and a Methods section has to report them. `TT_TPL_METHODS_NUMBERS` carries exactly those four
facts and nothing else. The earlier alternative, appending the whole MSM paragraph (10.2) to those
routes, was wrong on the substance: 10.2 describes *treatment* weight models, and the CCW route
fits inverse-probability-of-censoring weights instead. Describing models a route never fits is a
worse defect than a missing number.

## No wording deviations: how sections 10.1 and 10.8 are emitted verbatim

Spec 10.1 ends with *"Because treatment was not randomized, residual and unmeasured confounding may
remain."* Spec 10.8 begins *"This target-trial emulation used observational data and was not a
randomized trial."* and ends *"... not as proof that either strategy caused the observed outcome
difference."* A TT-32 that bans the word family unconditionally makes the spec's own mandatory
limitations paragraph unemittable, so a correct run would fail TT-32 on the spec's own text.

**The fix is in the scanner, not in the templates.** TT-32 masks the NEGATED construction -- a
negator (`not`, `never`, `no`) followed by at most one article and then `randomi[sz](ed|ation)` --
before its forbidden-pattern sweep. All three clauses above are now emitted byte-for-byte as the
spec writes them, and the scanner still catches "the randomized trial proved", "randomized
patients", "the emulated randomized trial", "Randomization removes unmeasured confounding" and
"we did not exclude randomized participants" (the last of these is the interesting case: the
negator is separated from the word by a verb, not an article, so it is not masked). Ten cases pin
the behaviour in `tests/run_smoke_test.R`.

**History, recorded because the first version got it wrong.** Until 2026-08-23 the module reworded
the two clauses above to "not randomly allocated by the investigators" and "not a randomly
allocated experiment", and -- undocumented -- also rendered 10.8's "not as **proof** that" as "not
as **evidence** that". The third change was never forced by any pattern (`proves? that` does not
match `proof`) and it overshoots: a target-trial emulation *is* evidence about causation under its
stated assumptions; it is simply not proof. All three are reverted.

## Ordinal suffixes

The spec templates hard-code `{LOWER_PERCENTILE}th and {UPPER_PERCENTILE}th percentiles`, which
renders "1th and 99th" for the conventional 1/99 truncation rule. Rather than edit the verbatim
template, the rendered string passes through `tt_fix_ordinals()`, which repairs the suffix on
integers ending in 1, 2 and 3 (leaving 11, 12 and 13 alone). The template stays byte-identical to
the spec and the drafted prose reads as English. Fractional percentiles such as 0.5, 2.5 and 97.5
already take "th" and are untouched.

## Field sources

Every field is computed once and read from the analysis bundle. The ones worth knowing:

| Field | Source |
|---|---|
| `{STRATEGY_A}` / `{STRATEGY_B}` | the configured strategy `label`s, in declaration order; for the sequential route, "Initiation at this time zero" / "No initiation at this time zero" |
| `{ELIGIBLE_POPULATION}` | `estimand.population` |
| `{TIME_ZERO_DESCRIPTION}` | the single time zero the protocol gate validated, with the configured time unit |
| `{CAUSAL_CONTRAST}` | `estimand.contrast` with underscores turned into hyphens ("per-protocol") |
| `{OUTCOME_LABEL}` | the publication-safe label for the outcome column, keyed either by the column name or by the role name `outcome:`. It cannot be absent: a displayed variable with no label stops the run with `MS_UNSAFE_LABEL` before anything is fitted. The old fallback to the bare word "the outcome" produced "the outcome of the outcome" in spec 10.1 and is gone |
| `{BOOTSTRAP_UNIT}` | "original individual", or "site" when at least ten sites exist and site is the sampling unit |
| `{BOOTSTRAP_REPLICATES}` | rendered as "`{SUCCESSFUL}` successful of `{EXECUTED}`". Neither number on its own is honest: the requested count is not what ran (the private test mode reduces execution to 20), and the executed count is not what produced the interval (a replicate can fail on a resampled rare-event model). `bootstrap_summary.csv` carries all three |
| `{WEIGHT_*}`, `{WEIGHTED_ESS}` | the RAW (pre-truncation) cumulative weight distribution -- the sec-10.5 sentence carrying them opens "Before truncation", so `{WEIGHTED_ESS}` is the raw-weight Kish ESS. The truncated-weight ESS follows in its own supplementary sentence ("After truncation the weighted effective sample size was ..."). Reporting the truncated value in the "before truncation" sentence overstated the surviving information by a factor of 3.85 on this module's own fixture |
| `{PERCENT_TRUNCATED}`, `{MAX_WEIGHTED_SMD}` | `tables/weight_summary.csv`. The maximum-SMD sentence is followed by one sentence naming the balance panel's scope and comparison, because on the cloned routes that panel is deliberately restricted to baseline covariates at time zero |
| `{RISK_A}`, `{RISK_B}`, `{RD_*}` | standardized cumulative risks on the proportion scale and the risk difference; the prose expresses the difference in percentage points, the tables keep the proportion scale so the difference row and the two risk rows stay on one scale |
| `{P_TEXT}` | `P = 0.xxx`, or `P < 0.001`; never `P = 0.000` |

## The positivity sentence

`{POSITIVITY_SENTENCE}` is one of exactly two fixed strings, chosen by whether TT-12 (near
positivity) or TT-14 (extreme weights) fired:

> No prespecified near-positivity threshold was crossed.

> Near-positivity or extreme-weight thresholds were crossed; the primary estimate should be
> interpreted together with the untruncated and alternative-truncation analyses.

There is no third option and no free-form hedging. A reader can therefore tell, from one sentence,
whether the weight diagnostics were clean without opening the QC ledger.

## The hazard-ratio sentence

`{HR_SENTENCE}` is blank unless a weighted Cox model was requested and estimated. When present it
is the spec's fixed sentence, which ends *"this conditional time-to-event summary does not replace
the absolute-risk contrast."* The hazard-ratio row in Table 3 is labelled `Secondary`, and the
canonical effect table records it with `effect_type="HR"`, `scale="ratio"` and a note saying it is
not interpreted as a risk ratio. When TT-23 fires, the QC ledger says so and the warning propagates
to `results.json` and the limitations.

## Table shells

Three shells, rendered into `report/table_shells.md`:

1. **Table 1 -- target-trial protocol and observational mapping.** Four columns: protocol
   component, target-trial specification, observational mapping, deviation/limitation. The
   assignment row's deviation cell is fixed text: *"No random assignment; exchangeability is
   conditional on measured history."* This table is the only reader-facing surface allowed to name
   source columns, because naming them is its purpose -- but the supplied protocol should not use
   that licence: the cells are reproduced verbatim, so database field names written there go
   straight into the manuscript. The shipped demo protocol writes clinical English.
2. **Table 2 -- treatment/censoring weight diagnostics.** One row per decision time: unique
   individuals, treated n (%), weight mean (SD), median with the P1-P99 interval in brackets and a
   comma, maximum, percent truncated, the RAW Kish ESS, the TRUNCATED Kish ESS, and the maximum
   weighted absolute SMD. The spec's shell has one "Kish ESS" column; it is split because those are
   two different numbers and only the pair answers "how much information did the extreme weights
   destroy" (spec section 5.2 asks for diagnostics of raw AND truncated cumulative weights). On the
   module's own 400-subject fixture they are 277.5 and 1068.4.
3. **Table 3 -- standardized effects at the horizon.** The two strategy risks, the risk difference,
   and the optional hazard ratio, each with its interval, P value where applicable, the unique
   original-person count, the event count, and whether the row is Primary or Secondary.

## Figure legends

The five legends of spec 10.9 are rendered with their fields filled into
`report/figure_legends.md`. Three carry load-bearing disclaimers that are fixed text: Figure 1's
*"Clone and person-period counts are not interpreted as independent participants"* -- the sentence
that stops a reader from reading 570 clones as 570 people; Figure 3's *"The vertical reference line
at 0.10 is a diagnostic threshold, not proof that exchangeability holds"*; and Figure 4's *"For
competing-risk estimands, curves are cumulative-incidence functions and do not use one minus
Kaplan-Meier."*
