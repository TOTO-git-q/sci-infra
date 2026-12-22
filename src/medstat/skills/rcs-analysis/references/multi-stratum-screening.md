# Multi-stratum RCS screening: many faceted curves in one figure

> Purpose: this skill's default is one curve per figure (`run_rcs.R` fits and plots exactly one
> exposure-outcome-stratum combination per call; see SKILL.md's "one curve per figure" canon and
> the two-curve stratified pattern in `figure-grammar.md` §7.3 / `reporting-templates.md` §3.6).
> This file covers a different scale of problem: reporting RCS dose-response curves for several
> outcomes across many strata (e.g. 5 outcomes x 12-16 age-by-sex bands) in ONE faceted figure.
> Read this when a paper or deck needs that many-panel form, not the ordinary single- or
> two-curve figure.
>
> Source: a validated applied pattern (large health-checkup cohort, ~400k adults, 5 outcomes x
> 12-16 sex-by-age strata reported in one faceted figure per outcome). The pattern below is a
> manual assembly recipe built from repeated `run_rcs.R` runs plus a hand-written wrapper script -
> the engine has no `--facet` flag and does not orchestrate this on its own. Everything that
> follows is guidance for building that wrapper, not a description of new engine behaviour.

---

## 0. Why this is not just "run the two-curve pattern more times"

`figure-grammar.md` §7.3 and `reporting-templates.md` §3.6/§4.3 already cover the two-subgroup
case, and their central rule is that **both curves must come from a single model using the
stratifier as a term** (the BMJ 2019 l6055 golden caption: "Both curves arise from a single
restricted cubic spline analysis using [STRATIFIER] as a stratifier"). That rule does not scale
to 12-16 age bands: a single spline model spanning that many strata would need either an
implausible age-by-spline interaction with dozens of extra parameters, or shared knots that let
one stratum's outliers pull the basis for every other stratum. So this pattern makes a different,
explicit trade:

- **Each (stratum, sex) cell gets its own separately-fitted curve**, not a joint model with a
  stratifier term - the purity `figure-grammar.md` §7.3 point 1 asks for is deliberately given up
  at the curve level.
- **What is not given up**: comparability across panels (fixed reference, shared y-axis,
  consistent knot rule) and a genuine significance test for sex differences (the joint model in
  §4 below), so the trade-off does not leave the figure making claims it cannot support.

State this trade-off in the Methods/caption whenever this pattern is used; a reviewer who knows
the two-curve rule will otherwise reasonably ask "why isn't this one model."

---

## 1. Facet grid structure

- One panel per age band (the "stratum" axis of the facet grid); both sexes overlaid within each
  panel using two colours, following the two-colour convention already used for the two-curve
  case in `figure-grammar.md` §7.3.
- **All panels share one y-axis (`sharey`).** This is `figure-grammar.md`'s existing checklist
  item **☆B5** ("a series of comparison panels - different models / different knot counts /
  male-female strata - must have y-axis limits hand-fixed to one common set"), enforced here
  manually across the whole facet grid rather than across a handful of side-by-side panels. In a
  many-panel figure this stops being a nice-to-have: without a shared axis, adjacent age bands
  with genuinely comparable effect sizes look artificially different, and the reader has no way
  to tell a real cross-stratum difference from an axis-rescaling artefact. Use
  `coord_cartesian(ylim=, expand=FALSE)`, never `scale_y_continuous(limits=)` (§5.3 of
  `figure-grammar.md` - the latter silently breaks the ribbon into gapped segments).

---

## 2. Per-stratum fit specification

- **Harrell 4-knot basis**, knots at the *stratum's own* 5th/35th/65th/95th percentiles - each
  (age band x sex) cell gets its own knot set, computed from that cell's own exposure
  distribution, matching the skill's default `k=4` percentile table in SKILL.md.
- **OLS on the native outcome scale.** This means the fitted quantity is a mean difference versus
  the reference, not a ratio - so the y-axis grammar in `figure-grammar.md` §2 (log-axis
  carrying `log(ratio)`, null line at 0-in-log-space) does not apply here in its ratio form. The
  null/reference line for this pattern sits at the native-scale value 0 directly (the plain linear
  case SKILL.md and §2.4 point 3 of `figure-grammar.md` already describe: `estimate == log_est`
  for a linear model, and it must not be log-scaled).
- **Curve = difference versus a FIXED clinically meaningful reference** (e.g. BMI 22), held to the
  literal same value and unit across every (outcome, stratum, sex) call. This is what makes the
  panels comparable at all; passing `--ref median` (or any stratum-dependent reference) to each
  call individually would silently break comparability, because the median itself differs by
  stratum.
- Drawn only over the stratum's own observed exposure range, linear beyond the outer knots as
  always; the range must be stated in the caption per SKILL.md's existing hard rule ("Always
  state the truncation range of the x-axis") and figure-grammar's **★F9**.

---

## 3. Multiplicity screen: solid vs faded curves

A figure of this shape reports on the order of `outcomes x strata` curves at once (illustrative:
5 outcomes x ~16 age bands is already on the order of 80 cells) - far more than the single
pre-specified hypothesis SKILL.md's `reviewer-checklist.md` **R24** assumes ("This analysis was
pre-specified as a single exposure-outcome hypothesis..."). Reporting all of them at equal visual
weight without a multiplicity control repeats exactly the PLOS Biology 2025 (PMID 40338847)
critique that `reviewer-checklist.md` R24 exists to pre-empt, just spread across strata instead of
across exposures.

The pre-specified screen:

1. **Welch ANOVA** for heterogeneity across exposure classes, run within each (outcome, stratum)
   cell. This tests whether the outcome differs across coarse exposure categories in that cell -
   it is **not** the RCS non-linearity test and must not be reported as one (the same
   don't-conflate-two-different-tests discipline as R3 in `reviewer-checklist.md`, which
   distinguishes "is there any association" from "does it depart from linearity").
2. **Benjamini-Hochberg** correction applied across the **whole** outcome x stratum family, not
   separately within each outcome. Running BH once per outcome and calling it done silently
   loosens the true family-wise false-discovery rate - the correction has to see every test in the
   family at once to mean what it claims to mean.
3. **Gating**: a cell that passes the screen is drawn **solid**, with its normal 95% CI band. A
   cell that fails is still drawn - the information is kept, not deleted - but the curve line is
   rendered at reduced visual opacity (illustratively ~0.3 alpha) while its confidence band is
   still the ordinary two-sided 95% interval. **Do not confuse the two different "0.3 / 0.05"
   numbers here**: the ~0.3 is a rendering/opacity choice with no statistical meaning, and the
   0.05 is the ordinary CI significance level, unchanged and unfaded regardless of screen result.
   A faded curve's CI is not a "looser" or "less confident" interval - it is the identical kind of
   interval as a solid curve's, just visually de-emphasised.
4. The legend must state, in words, what solid and faded mean (screen passed / not passed) - this
   is an addition to the standard F-block (§7 below), not a replacement for any of it.

In the source pattern the screen is computed **separately per sex within each panel** - the gate is
keyed by (age band, sex, outcome), so one panel can legitimately show one sex solid and the other
faded. Whichever level a new analysis chooses, state it explicitly in the Methods/caption rather
than leaving a reader to guess.

---

## 4. Sex-by-spline interaction P (printed per panel)

**One joint model per age band**, separate from the per-sex curves that are actually drawn:

- The joint model pools both sexes together within the age band and uses **pooled-exposure
  knots** - i.e. a single knot set computed from the pooled (both-sex) exposure distribution
  within that band, so both sexes share one basis and an F-test of the sex x spline block is
  well-defined.
- The **displayed curves** are not this joint model's fitted values - they come from the
  per-sex fits described in §2, each with its own stratum-and-sex-specific knots. The joint
  model exists **only** to produce the interaction P-value; it is fit-and-discard.
- Print the resulting P (sex x spline interaction, F-test) in each panel.

**This is two different knot sets that must not be conflated** - the same discipline
`figure-grammar.md` §3.1 insists on for its histogram-scaling constant `K`/`sf` ("the two places
this number appears must be the literal same variable, not two hand-typed copies"). Here it is
two knot vectors instead of one scalar, but the failure mode is the same shape: if the pooled
knots used inside the interaction test quietly become the knots used to draw one of the two
curves (or vice versa), the figure and the printed P-value stop describing the same model and the
error will not raise any warning.

---

## 5. Best-point summary

- The exposure value at which the curve is lowest (or highest, depending on the outcome's
  direction) within the stratum's own observed range.
- A monotone curve has no interior extremum - its "best point" is the range edge, and this must
  be flagged visually (a triangle marker) rather than presented as an interior optimum the curve
  does not actually have.
- 95% CI by bootstrap refits (500x) of the per-stratum model, not a delta-method or profile
  interval - matching the general skill preference (`--boot`) for the inflection-point CI under
  the ordinary single-curve threshold analysis (SKILL.md Step 4) rather than inventing a new CI
  method for this summary.
- Summary figure: best point vs age band (one point per stratum, faceted by outcome and/or sex as
  needed), with a grey bar behind the points showing the stratum's observed exposure range -
  **solid up to the stratum's P95 knot, hatched above it**, because the spline is linear
  (extrapolated, not fitted) beyond the outer knot and the bar's texture should say so at a
  glance, consistent with the skill's existing rule that tails beyond the outer knots are linear
  extrapolation and not separately interpretable.

---

## 6. Deck-grade vs paper-grade: what a slide may relax that a manuscript may not

Everything in §1-§5 above applies at both grades - the facet grid, per-stratum knots, fixed
reference, the solid/faded screen, the per-panel interaction P, and the best-point summary are
not optional at either grade. A manuscript adds three more requirements on top; a slide deck may
omit them without misrepresenting anything, because a deck is read alongside a live presenter and
a manuscript is not.

| Requirement | Deck | Paper | Cross-reference |
|---|---|---|---|
| Facet grid, shared y-axis, per-panel screen + interaction P, best-point summary | required | required | §1-§5 above |
| **Exposure-distribution underlay** (rug or thin histogram per panel) | may omit | **required** | figure-grammar.md **★D1** - "must overlay the exposure distribution: histogram (30 bins) or rug"; in a dense facet grid a thin per-panel rug (`geom_rug`) is the practical choice, not a full histogram, since 60-80 stacked histograms would dominate the figure |
| **P for non-linearity, printed or reported per curve/panel** | may omit | **required** | SKILL.md's own P-non-linearity definition (df = k-2 joint test of the non-linear spline terms) and figure-grammar.md's **F-block** (★F1-★F9 figure-legend elements), which already treats the two P-values as legend-level content when shown |
| **3/4/5 knot-count sensitivity**, run and reported | may omit | **required** | SKILL.md Step 5 ("the knot-count sensitivity analysis runs by default... a shape that only appears at one knot count is not a finding") and figure-grammar.md §7.2 (multi-knot overlay grammar: no CI band, no histogram, legend at bottom, AIC reported alongside) |

A slide deck that skips these three still communicates the shape and the screen honestly to an
audience that can ask the presenter follow-up questions. A manuscript that skips them makes an
unfalsifiable claim about ~80 curves' worth of shape with no reader-facing way to tell whether any
one of them is an artefact of the default knot count, or whether the "curve" in a thin part of the
exposure range is supported by any data at all.

---

## 7. Additions to the standard figure-legend block (F-block)

The eight/nine-element legend block in `figure-grammar.md` §1 section F (★F1-★F9) is still the
baseline - exposure/effect/outcome/model sentence, CI-shading sentence, knot count and location,
reference value, adjustment covariates, histogram meaning, abbreviation table, null-line sentence,
truncation range. A multi-stratum screening figure needs these **in addition**:

- A sentence defining solid vs faded (screen result), stating the screen (Welch ANOVA + BH) and
  the family it was corrected over (the full outcome x stratum set, not per-outcome).
- A sentence disclosing that the per-panel interaction P comes from a separate joint model with
  pooled knots, distinct from the knots used to draw the two displayed curves (§4).
- A legend entry for the best-point triangle marker (range-edge / non-interior flag) if the
  best-point summary figure is shown alongside.
- A legend entry for the grey/hatched exposure-range bar in the best-point summary figure,
  explaining the solid/hatched break at the P95 knot.

---

## 8. Assembly recipe (no `--facet` flag exists)

Since `run_rcs.R` fits and plots one curve per call, this pattern is built by a wrapper script
around repeated engine calls, reusing the palette and axis conventions from `figure-grammar.md`
rather than inventing new ones:

1. Loop over every (outcome, stratum, sex) cell and call `run_rcs.R --model linear --exposure ...
   --outcome ... --ref <FIXED VALUE> --ref-basis "..." --outdir out/<outcome>/<stratum>/<sex>/`
   with the **same literal `--ref`** on every call (§2).
2. Collect each cell's `*_curve_data.csv` (the plotted estimates) - do not hand-transcribe numbers
   out of the console, per the suite-wide rule already stated in SKILL.md.
3. Fit the per-age-band joint model (§4) separately, outside `run_rcs.R` - it never gets plotted,
   only its interaction P is used.
4. Run the Welch ANOVA + BH screen (§3) on the collected cells' outcome-vs-exposure-class data.
5. Assemble the facet grid in a hand-written ggplot wrapper: reuse `RCS_PALETTE` from
   `figure-grammar.md` §4.2 for curve/ribbon/reference-line colours, write the shared `ylim` by
   hand from the union of all cells' ranges (`figure-grammar.md` §5.2's "y-limits must be
   hand-fixed" recipe, generalised from a handful of panels to the whole grid), and use
   `coord_cartesian(ylim=, expand=FALSE)` rather than `scale_y_continuous(limits=)` (§5.3).
6. Build the best-point summary as a second, separate figure from the collected per-cell nadirs
   and their bootstrap CIs (§5) - it is not a panel inside the facet grid itself.

---

## 9. Pitfalls specific to this pattern

- **Reference drift**: passing `--ref median` (or any stratum-computed reference) independently
  per cell instead of one fixed literal value breaks cross-panel comparability silently - the
  curves will still render without error, they just stop answering the same question.
- **Knot-set conflation** (§4): pooled interaction-test knots leaking into a displayed curve, or a
  per-sex curve's own knots leaking into the interaction test.
- **Visual alpha vs statistical alpha** (§3): treating the ~0.3 render opacity of a faded curve as
  though it changed the meaning of its 95% CI.
- **Screening within one outcome only**: applying Benjamini-Hochberg separately per outcome
  instead of once across the whole outcome x stratum family understates the true multiplicity.
- **Test conflation**: reporting the Welch-ANOVA heterogeneity screen as if it were the RCS
  P-for-non-linearity test - they answer different questions (any association across coarse
  exposure classes, vs departure from linearity of the fitted spline) and are not substitutes for
  each other.
- **Sensitivity scope creep**: running the paper-grade 3/4/5 knot-count sensitivity only on one
  pooled/overall model and letting the caption imply it covers every stratum - state explicitly
  which level (overall, or per-stratum) the sensitivity check was run at.
