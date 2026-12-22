# Reporting templates

Exact wording this engine generates, and the wording it deliberately avoids. Quote/adapt these
rather than hand-writing new phrasing - each shape here exists because a hand-written version
of it, somewhere in the real literature, went wrong in a specific, documented way.

## The Knol table footnote (three lines Knol & VanderWeele's paper requires verbatim)

```
Measure of interaction on additive scale: RERI (95% CI) = 1.10 (-1.77, 3.96); AP (95% CI) =
0.19 (-0.29, 0.67); SI (95% CI) = 1.31 (0.61, 2.78).
Measure of interaction on multiplicative scale: ratio of ORs (95% CI) = 0.82 (0.33, 2.00); P = 0.639.
ORs are adjusted for age. The relation between b and the outcome was additionally considered
adjusted for age.
```

("effect modification" replaces "interaction" throughout when `--mode em`.) When no covariates
were adjusted for, the third line reads "ORs are unadjusted." rather than the awkward "adjusted
for no covariates." When `--ci-method mover` was used, the RERI CI shown here is MOVER's, not
delta's - this is the SAME single RERI CI shown in `draft/results.md`, `results.json`, and
`tables/*_interaction_measures.csv`, never a different one (see `tests/audit-findings.md` B-01).
Under `--ci-method both`, this line names the delta CI (the primary row) and appends the MOVER
sensitivity CI explicitly, e.g. `RERI (95% CI) = 1.10 (-1.77, 3.96) (delta method; MOVER
sensitivity RERI 95% CI 1.10 (-2.05, 4.31) in tables/*_interaction_measures.csv)`. With
`--report-p true`, each additive-scale measure's P is appended after its CI, e.g. `RERI (95% CI)
= 1.10 (-1.77, 3.96); P = 0.443`.

A fourth line this engine always adds, which Knol & VanderWeele's paper does not include verbatim
but whose underlying fact their own worked example demonstrates:

```
N with/without outcome are unweighted raw counts; the effect estimates are model-adjusted and
cannot be recomputed directly from these counts (Knol & VanderWeele, Int J Epidemiol
2012;41:514-20). Each cell's P value is from a two-sided Wald test referred to a standard normal
distribution.
```

(The last sentence names a t distribution with the design degrees of freedom instead, under a
weighted/survey fit.)

And, only when a recode actually happened, naming the actual new reference category (not just
"the lowest-risk cell" in the abstract):

```
a and/or b were recoded so that the lowest-risk cell (a = 1, b = 0) is the reference (Knol et
al., Eur J Epidemiol 2011;26:433-8); see provenance/*_spec_used.yaml for the original coding.
```

## The Knol table body - every cell carries a P, not just a CI

Every non-reference cell (the two main-effect cells, the joint-effect cell, and the four
within-strata contrasts) renders `N with/without outcome  OR (95% CI); P` - unconditionally, not
gated behind `--report-p` (that flag only governs the RERI/AP/SI additive-scale rows, per MUST
rule 5's "CI only by default" template). This matches every real full-text-verified paper's Table
1/3 column spec surveyed while building this module (e.g. `RA | MD | OR (95%CI) | P`) and P1 sec
9's own column spec, `OR [95% CI]; P`.

## The AP sentence - fixed wording, never any other shape

**Correct** (what this engine writes for AP in (0, 1]):

> AP = 0.194 indicates that 19.4% of the [outcome] risk among participants exposed to BOTH
> [A] and [B] is attributable to their interaction.

**Correct for a NEGATIVE AP** (a sub-additive joint effect, not a "negative percentage of
cases"):

> AP = -0.880 is negative, indicating a sub-additive (less-than-additive) joint effect of [A]
> and [B] on [outcome] risk among participants exposed to both, rather than a positive
> interaction; per Knol & VanderWeele (Int J Epidemiol 2012;41:514-20), AP is only interpreted
> as a percentage of attributable risk when it falls in the (0, 1] range.

Never write `"AP = -4.937 indicates that -493.7% of the ... risk ... is attributable"` - a
negative percentage of attributable risk is not a meaningful quantity, and printing one straight
through was a real, reproduced defect on a sparse-cell fixture (see `tests/audit-findings.md`
B-05; the same fixture is now caught and withheld by QC rule IA-13 before it reaches a draft at
all).

**Wrong** (a real, repeated pattern in published NHANES-style papers - do not write this, and
flag it if you see it in someone else's draft, per QC rule IA-11):

> "the AP value of 0.35 in Model 3 suggests that 35% of MAFLD cases in the study sample were
> attributed to the interaction between trouble sleeping and diabetes."

The difference is the denominator: AP's denominator is disease among the **doubly exposed
subgroup**, not "all cases in the sample". Reading AP the second way routinely overstates the
population-level impact of the interaction by a large, unstated margin.

## The recoding sentence

```
Because the doubly-unexposed category was not the observed lowest-risk category, a was recoded
so that the stratum with the lowest fitted risk served as the common reference category (a =
1, b = 0), as required for the relative excess risk due to interaction to be interpretable
(Knol et al., Eur J Epidemiol 2011;26:433-8).
```

The explicit `(a = 1, b = 0)` clause names the actual new reference category using the CURRENT
(post-flip) level labels in the raw data's own terms - never a bare "recoded" statement with no
way for a reader to tell which direction. This closes a real, reproduced gap: before this, NO
output product recorded the new reference category or the original coding at all, so a flipped
Knol-table column header (e.g. "Mediterranean diet adherence = 1" after a flip, where "= 1" now
means non-adherent) had nothing anywhere pointing a reader back to the actual meaning (see
`tests/audit-findings.md` B-03/B-04). `provenance/*_spec_used.yaml`'s `recode:` block additionally
records the exposure's ORIGINAL as-observed low/high labels (e.g. `low: '1', high: '2'` for a
1/2-coded exposure) regardless of whether a Knol flip happened at all.

This sentence has no precedent in the ten real papers surveyed while building this module - none
of them state the reference-category rule or cite Knol 2011, even the several that (by luck of
naming their protective exposure's low level "the exposure", e.g. "low physical activity")
happen to satisfy the rule numerically without ever saying so. Writing this sentence when a
recode happens is one of the few places this module can legitimately claim to do better than the
field's own current practice without contradicting it.

## Multiplicative-scale P value

Never copy `interactionR`'s reported P for the additive-scale rows (RERI/AP/SI) into any draft -
see `references/troubleshooting.md` for why. The **multiplicative**-scale P this engine reports
is always a correct two-sided test (`regTermTest(..., method="Wald", df=degf(design))` under a
survey design, a plain two-sided Wald z/t on the product-term coefficient otherwise) - safe to
quote directly.

## IA-08..IA-11 scan YOUR draft, not this engine's own text

Pass `--scan-draft PATH` with your own manuscript text (plain text or markdown) to have these
four rules check it. Without that flag, all four report "not applicable": this engine's own
`draft/methods.md`/`draft/results.md` are written to satisfy this module's own house style
(exactly the templates on this page) and structurally can never contain the flagged phrasings -
scanning the engine's own output was found, during this module's own build-time audit, to
produce zero triggers across 11 varied real runs (see `tests/audit-findings.md` B-09).

## Never write these shapes

- **"X% of all [outcome] cases were caused by the interaction"** - the AP over-generalisation
  above (IA-11).
- **"Significant in [subgroup A] but not in [subgroup B]"** with no interaction test cited nearby
  - the difference-in-significance fallacy (IA-10), same family as `assoc-workflow`'s AW-10.
- **A "joint effect" (the OR11 cell) described as "the interaction"** - a joint/combined-exposure
  category shows the effect of being in both groups at once, not a test of interaction; a real
  published example of this conflation is PMID 38680942 (IA-09).
- **"Synergistic"/"synergy" language with no additive-scale number nearby** - a multiplicative-only
  interaction test cannot support a synergy claim in the biological (sufficient-cause) sense
  Knol & VanderWeele's framework uses (IA-08).
