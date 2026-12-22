# Method notes: Knol & VanderWeele (2012) and the additive/multiplicative framework

Primary source: Knol MJ, VanderWeele TJ. *Recommendations for presenting analyses of effect
modification and interaction.* Int J Epidemiol 2012;41(2):514-520. PMID 22253321, DOI
10.1093/ije/dyr218. This is a rare methodology paper that ships two blank template tables
(Table 1 for effect modification, Table 3 for interaction) - this module's Knol table generator
is those two templates, filled in.

## The four steps

**Effect modification** (one exposure A, one candidate modifier X):
1. Present RR/OR/RD with CI for each stratum of A and X, with a single reference category
   (the stratum with the lowest risk of D).
2. Present RR/OR/RD with CI for A within strata of X.
3. Present measures of effect modification on both the additive (RERI) and multiplicative
   scales, with CIs and P values.
4. List the confounders A's relation with D was adjusted for.

**Interaction** (two exposures A and B, both candidates for intervention) - steps 1 and 3 are
identical to effect modification; steps 2 and 4 differ:
2. Present RR/OR/RD with CI for A within strata of B, **and** for B within strata of A.
4. List the confounders **both** A's and B's relations with D were adjusted for.

Which framing applies is a question about intent, not about the data: "if interest is in
identifying target groups, one is studying effect modification, and control for confounding of
the effect modifier or second exposure is not necessary. If interest is in intervening on both
exposures, ... one is studying interaction, and control for confounding of the second exposure
is necessary." (Knol & VanderWeele 2012, quoted verbatim.) This module's `--mode interaction`
(default) vs `--mode em` is exactly this choice.

Related: VanderWeele TJ. *On the distinction between interaction and effect modification.*
Epidemiology 2009;20:863-71. PMID 19806059.

## The template tables' four structural rules

1. There is exactly **one** reference cell (the top-left, doubly-unexposed cell), written
   `1.0 [Reference]` - never a second reference per row/column the way a subgroup forest plot
   uses.
2. The right-hand (and, for interaction, bottom) column/row header reads "... within strata
   of ...", not "stratified OR".
3. Both the additive and multiplicative footnote lines carry a CI **and** a P value.
4. The confounder list (step 4) is not optional decoration.

Knol & VanderWeele additionally, and explicitly, "encourage" (not require) reporting N with/
without outcome in each cell, citing STROBE - this module reports it by default (the cost is
zero and it is the first line of defense against a data error: Knol & VanderWeele's own worked
example shows the crude OR computed from these same counts has a materially different, and in
one case opposite-signed, value from the adjusted estimate - the counts and the effect estimate
answer different questions and must never be cross-checked against each other as if they should
agree).

## Additive-scale measures

For a 2x2 table with cell odds ratios OR10 (A alone), OR01 (B alone), OR11 (both), relative to
the doubly-unexposed reference:

- **RERI** (relative excess risk due to interaction) = OR11 - OR10 - OR01 + 1. Zero under no
  additive interaction.
- **AP** (attributable proportion due to interaction) = RERI / OR11. The proportion of disease
  risk **among those exposed to both A and B** that is attributable to their interaction - not a
  proportion of all cases in the sample (a documented, repeated misreading in the applied
  literature; see `references/reporting-templates.md`).
- **SI** (synergy index) = (OR11 - 1) / [(OR10 - 1) + (OR01 - 1)]. Requires the doubly-unexposed
  group to be the lowest-absolute-risk group to be meaningful at all (Knol & VanderWeele state
  this explicitly in their Conclusion); see the "SI computability" section below.

Synergism in the sufficient-cause sense: "if both exposures have neutral or causative effects
for all individuals (i.e. the effects are monotonic), RERI > 0 implies such synergism; without
monotonicity, one can still test for synergism by testing RERI > 1." (VanderWeele & Robins,
2007-2008 series, PMID 17435441 and related.) Most applied papers write "synergism" from
`RERI > 0` without ever stating the monotonicity assumption - this module's QC rule IA-10 does
not check this specific point (it is a citation/interpretation matter, not a computable one),
but it is worth knowing when writing Discussion text.

## Reference category and recoding

Knol MJ, VanderWeele TJ, Groenwold RHH, Klungel OH, Rovers MM, Grobbee DE. *Estimating measures
of interaction on an additive scale for preventive exposures.* Eur J Epidemiol 2011;26:433-8.
PMID 21344323, DOI 10.1007/s10654-011-9554-9. This is the paper that makes "lowest-risk cell as
reference" a hard requirement rather than a stylistic preference: when at least one exposure is
preventive (its own OR/RR < 1), RERI and AP are not interpretable computed against the
doubly-unexposed reference - the exposures must be recoded so the lowest-fitted-risk cell of the
four becomes the reference, and the paper reports RERI changing sign on the same data once this
is done correctly (this module reproduces that exact reversal during its own build/test cycle:
RERI -0.26 -> +0.74 on the same synthetic data, flipping only one exposure's coding).

Two widely-used R packages disagree, in their own documentation, about whether SI is affected by
this same requirement: `interactionR`'s help text says "the SI is unaffected"; `epiR`'s warns
that "estimate of SI will be invalid" when a coefficient is negative. Knol & VanderWeele's own
Conclusion ("[SI] should only be used if the doubly unexposed group is the one with the lowest
absolute risk") sides with `epiR`. This module's SI computability gate
(`(OR10-1)+(OR01-1) > 0` and `OR11 >= 1`) enforces the `epiR`-side (correct) reading regardless
of recoding, and never trusts either package's number even when it superficially "looks fine".

## Official CI methods

Knol & VanderWeele point to their own spreadsheet tool, which uses the **delta method**:
Hosmer DW, Lemeshow S. *Confidence interval estimation of interaction.* Epidemiology
1992;3:452-6. PMID 1391139. This is this module's default (`--ci-method delta`).

They also cite, as alternatives, without recommending a single "best" one: Assmann et al. 1996
(PMID 8728443), Kuss 2010 (DOI 10.1097/EDE.0b013e3181cc9bfc), Richardson & Kaufman 2009
(PMID 19211620), and **Zou GY 2008** (PMID 18511428, DOI 10.1093/aje/kwn104) - the MOVER method
(Method of Variance Estimates Recovery), this module's `--ci-method mover`/`both` option for
RERI. MOVER recovers RERI's CI from each ratio's own (correctly asymmetric, log-scale) CI plus
the pairwise correlations implied by the coefficient covariance matrix, rather than a single
normal approximation on RERI itself - it is systematically WIDER than delta (sometimes
substantially so, when one component ratio's own CI is itself wide) and does not have a
published closed-form for AP or SI (this module's own MOVER function, and the popular
`interactionR` package, both only ever compute it for RERI; AP/SI keep their delta-method CI
regardless of `--ci-method`).

Cox-model additive interaction: Li R, Chambless L. *Test for additive interaction in
proportional hazards models.* Ann Epidemiol 2007. DOI 10.1016/j.annepidem.2006.10.009;
VanderWeele TJ. *Sample size and power calculations for additive interactions.* Epidemiology
2011. PMID 21558856.

## What this engine does not implement (v1 scope)

- **Multi-category (>2-level) exposures.** Knol & VanderWeele's Appendix describes a pairwise
  extension (fit once, contrast each non-reference level of the multi-category exposure against
  the reference, separately, against the binary second exposure); neither `interactionR` nor
  `epiR` implement it either. `check_binary01()` refuses (a clear `MS_INVALID_PARAMETER`, not a
  silent collapse) any exposure with more than two distinct values. Manual workaround: dichotomize
  the multi-category exposure into k-1 separate binary contrasts against its own reference level,
  and run this module once per contrast.
- **A design-based (replicate-weight) bootstrap.** `--ci-method boot` only implements a plain
  case-resampling bootstrap, and only for a non-survey (unweighted) fit.
- **A multi-exposure-pair RERI forest plot.** Knol & VanderWeele's paper is about ONE pair of
  exposures; a summary forest of several RERI estimates across different exposure pairs is not
  part of the template and is not produced by default. If you have several pairs, run this
  module once per pair and combine the `tables/*_interaction_measures.csv` rows yourself with
  `_shared/scripts/forest.R::forest_plot(preset="subgroup", ratio=FALSE, ref_line=0)` - never on
  the same figure as SI (whose null value is 1, not 0).
