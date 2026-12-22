# Troubleshooting

Every entry here was reproduced during development of this skill (either in the scoping report,
`research/phase2/P0-trend-analysis.md`, cited as S=section, or while building `run_trend.R` itself,
cited as "engine test"), not copied from a general list. If a symptom below matches, the fix is the
one given; if nothing matches, re-read `_results.json` before assuming the number is right.

## `MS_CYCLE_FORBIDDEN_SPLIT: cycle code '2019-2020' names the 2019-March 2020...`

This is working as designed, not a bug. NHANES's 2017-March 2020 file is a single 3.2-year
pre-pandemic collection; its 2019-March 2020 component was never released, and must never be
analyzed, as an independent cycle (data collection was interrupted mid-stream by COVID, and PSU/
stratum variables were masked specifically to prevent this). Fix: relabel that portion of the data
`"2017-2020"` (or `"2017-March 2020"`) so it merges with 2017-2018 into the combined cycle, rather
than trying to override the guard. The guard fires from `_shared/scripts/survey_design.R`'s
`nchs_cycle_span()` and runs **even for an unweighted analysis** (`guard_cycle_codes()` in
`trend_core.R` calls it regardless of whether `--weights` was supplied) - do not expect omitting
`--weights` to route around it.

## `MS_CYCLE_SPAN_UNKNOWN: cannot determine a merging span for cycle(s): 1999-2000, 2001-2002`

NCHS does not define a span-proportional merge coefficient for the two earliest continuous-NHANES
cycles, because the sampling design itself changed between them (S1.2 in `survey-design`'s scoping
report). Fix: supply `--cycle-weight-map "1999-2000=2,2001-2002=2"` explicitly (both are standard
2-year cycles once combined with any later cycle; if only these two are being pooled together, use
the NCHS-provided 4-year weight directly as `--weights` and drop `--cycle-var` for that portion
instead of trying to force a coefficient).

## Joinpoint reports 0 breakpoints even though the figure looks like it bends

Several independent causes, all by design. `joinpoint.reason` in `_results.json` (and the console
log) names which one actually happened for this run -- read it before assuming the algorithm missed
something real:

1. **Not enough cycles for the requested (or default) breakpoint count** (`kmax_used < 1`). The
   engine's default ceiling requires every segment to keep at least 2 residual degrees of freedom
   (`floor((n_cycles - 4) / 2)`); with fewer than 6 cycles this is 0, meaning no breakpoint is even
   attempted, regardless of how the curve looks.
2. **BIC legitimately selected 0 breakpoints** (`reason` starts "BIC selected 0 breakpoints"): a
   straight-line fit was preferred to every segmented alternative tried. This is not a failure --
   it is the intended outcome when the data do not support a bend -- and is reported with a
   different, more specific message than case 3 below (an earlier version of the engine collapsed
   both into the same "no breakpoint could be fit with an estimable confidence interval" text, which
   was literally false when this was the actual cause; see `tests/audit-findings.md` M2).
3. **A breakpoint was tried but its confidence interval came back `NaN`** (`reason` starts "a
   breakpoint was fit ... but its confidence interval was not estimable"; engine test, reproducing
   S3.2's four-point example: `segmented()` does not error on a segment with 0 residual df, it
   silently returns a point estimate with `confint()` giving `NaN, NaN`). The engine backs off the
   breakpoint count in this case rather than publishing an unbounded cut-point.
4. **`selgmented()` or the `segmented()` refit itself failed** at every candidate breakpoint count
   (`reason` names whichever step failed) -- rare, usually a sign the series is too short or too
   noisy for any segmented fit, not specifically a CI problem.

Case 2 is not a defect to work around; cases 3-4 are not defects to work around by forcing
`--joinpoint-kmax` higher either -- a NaN confidence interval on a forced fit is not a hidden trend,
it is an unidentifiable one.

## The two AAPC numbers in `*_aapc.csv` do not match

They are not supposed to match in general - see `references/method-notes.md`'s AAPC section for
the full explanation. The **point estimates** should be numerically identical or extremely close
(both are the same segment-length-weighted average of the same fitted slopes); if the point
estimates themselves differ by more than rounding, something upstream is wrong (e.g., the two
formulas were computed from refits with different data). The **confidence intervals** are expected
to differ, sometimes by more than 2x in width (S3.3) - that is the entire point of reporting both.

## `--age-var` given but every cycle's table row says `renormalized = TRUE`

Not an error. It means the age range in the data does not span all 19 of the 2000 U.S. standard
population's age groups (most commonly: an adults-only sample, e.g. age >= 18 or >= 20). The engine
renormalizes the standard-population weights to sum to 1 over the groups actually present rather
than refusing to standardize. This is a real, if minor, change in what the number means (see
`references/method-notes.md`); the drafted Methods now states this automatically (a sentence naming
how many of the 19 groups were actually used and that the result is not directly comparable to a
full-19-group standardization) whenever it applies, so there is no need to hand-add the caveat -- if
you edit the draft, keep that sentence rather than deleting it as boilerplate.

## The trend figure's joinpoint line does not reach the edges of the plot

Expected if the fitted segment line is drawn from a `predict()` call restricted to the observed
year range (`min(year_mid)` to `max(year_mid)`, matching `plot_trend_panel()`'s `yr_seq`) - the line
is not extrapolated beyond the study period by design, matching this suite's `rcs-analysis`
convention of never extrapolating a fitted curve past the plotted range without saying so.

## Stratified figure (`--strata-var`) errors with `MS_MISSING_PACKAGE`

`patchwork` is not installed. `install.packages("patchwork")`; there is no single-panel fallback for
this specific figure because overlapping multi-stratum lines on one panel with joinpoint breakpoint
annotations was rejected as a design (S5.1: "do not stack multiple lines on one figure, it makes the
breakpoint annotations collide") - the fix is to install the package, not to force a combined panel.

## A weighted run and an unweighted run of the same data give visibly different trend directions

Not necessarily a bug - check whether the sampling weights correlate with the outcome (e.g., an
oversampled subgroup with different-than-average trend). But first rule out the boring cause: an
unweighted run treats the design as `ids = ~1` (a simple random sample) with **no clustering and no
stratification**, so its standard errors will typically be smaller and its point estimate is a
plain unweighted mean/proportion rather than a population-representative one - the two are
answering different questions ("what did this sample show" vs. "what does this imply about the
sampled population"), and a difference in trend direction between them is itself a finding worth
reporting, not a sign one of the two runs is wrong.

## `MS_CYCLE_SPAN_UNKNOWN` with plain 4-digit-year cycle codes (e.g. an annual survey, 2013..2022)

Fixed: when every cycle code present is a plain 4-digit year (never for a mix with NHANES-style
`"YYYY-YYYY"` codes, which is left alone), the engine now defaults each such code to a 1-year merge
span automatically (an annual survey) and prints a console NOTE saying so, unless `--cycle-weight-map`
already gives that code an explicit span. On an **unweighted** run (no `--weights`), `--cycle-var` is
not even passed to `build_design()` any more, since a merge coefficient is mathematically inert
against a flat weight of 1 for every row -- the 2019-March 2020 forbidden-split guard still fires
either way, independently of this. If the annual rounds are NOT equal-span (e.g., a gap year with no
survey round), override with `--cycle-weight-map "2013=1,2015=1,..."` naming the true span per code.

## Effect table validation warning at the end of a run

`run_trend.R` calls `validate_effect_table()` (not `assert_effect_table()`) on its own output and
only warns, never halts, because the omnibus-test row has no single point estimate (`estimate = NA`
is legitimate for a multi-df test, per this suite's `effect_table.R` schema notes) and can trip a
warning in some downstream consumers that assume every row has one. If the console prints
`WARNING: effect table failed validation`, read the actual message before treating it as broken -
`errors` (from `validate_effect_table()`) are structural problems worth investigating;
the omnibus row alone is expected and, being `NA` rather than absent, is not an error.
