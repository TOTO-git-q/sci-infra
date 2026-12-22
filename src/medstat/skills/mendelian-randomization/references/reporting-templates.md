# Reporting templates -- IV assumptions, per-estimator robustness, STROBE-MR

These are the exact sentence shapes `scripts/mr_report.R` fills with this run's own numbers
(`iv_assumption_statements()`, `mr_methods_en()`, `mr_results_en()`). This file exists so a
human editing the drafted text by hand knows what each sentence is actually claiming and why,
and so the wording stays anchored to the cited methodology papers rather than drifting into
generic MR boilerplate over time.

## The three instrumental-variable assumptions

Every two-sample MR analysis rests on three assumptions (Lawlor et al. 2008; Skrivankova et al.
2021's STROBE-MR item 4). None of the four estimators below removes the need to state all
three -- they differ only in which one they can tolerate a *violation* of.

1. **Relevance**: the instrument is robustly associated with the exposure. The only assumption
   this module can test directly, via the F-statistic (`(beta_exposure / se_exposure)^2` per
   SNP, averaged). F < 10 is the field's conventional weak-instrument threshold (Staiger & Stock
   1997's original rule of thumb, widely re-cited in the MR literature via Pierce et al. 2011 and
   Burgess & Thompson 2011).
2. **Independence**: the instrument shares no common cause (confounder) with the outcome. Not
   testable from summary association statistics alone -- it is a property of how the instrument
   was selected (e.g. genome-wide significance in a GWAS of the exposure, LD-clumped to
   near-independence), not a number this module computes. The drafted sentence says this
   plainly rather than implying a test occurred.
3. **Exclusion restriction**: the instrument affects the outcome *only* through the exposure (no
   horizontal pleiotropy). This module's quantitative evidence for or against it is the MR-Egger
   intercept test (a non-zero intercept indicates average directional pleiotropy) and, less
   directly, Cochran's Q (heterogeneity consistent with, but not proof of, some instruments being
   invalid).

## Which estimator tolerates which violation

| Estimator | Consistent when | Reference |
|---|---|---|
| IVW (fixed/multiplicative-random-effects) | every instrument is valid, or invalid instruments' pleiotropic effects average to exactly zero ("balanced pleiotropy") | Burgess, Butterworth & Thompson 2013 |
| MR-Egger | InSIDE assumption holds (the pleiotropic effect size is independent of the instrument-exposure effect size), even if EVERY instrument is invalid | Bowden, Davey Smith & Burgess 2015 |
| Weighted median | up to (but strictly less than) 50% of the analysis WEIGHT comes from invalid instruments | Bowden, Davey Smith, Haycock & Burgess 2016 |
| Weighted mode | the largest homogeneous subset of instrument-specific estimates is the valid one (ZEMPA: zero modal pleiotropy assumption) | Hartwig, Davey Smith & Bowden 2017 |

The Results draft states how many of the three sensitivity estimators (Egger/median/mode) agreed
in *direction* with IVW -- concordance across estimators that tolerate different violations is
meaningfully stronger evidence than any one of them alone, which is exactly why all four are
produced together rather than IVW alone with the others as an afterthought.

## STROBE-MR alignment

This module's Methods paragraph (`mr_methods_en()`) states, in order: (1) the number of
instruments and how instrument strength was assessed (STROBE-MR item 4/12), (2) which estimators
were fit and what each one assumes (item 12), (3) the heterogeneity and pleiotropy diagnostics
(item 12/16), (4) the directionality test when computed (item 16), (5) the three IV assumptions
with this run's evidence (item 4), and (6) an explicit statement that this is a local-data
analysis with no live database query (a transparency item this module adds on top of the
checklist, given its own selection audit's finding that a third-party candidate implied network
functionality it never actually implemented -- see `references/troubleshooting.md`). This is not
a substitute for reading the full STROBE-MR checklist (Skrivankova et al. 2021, *BMJ*) against
the finished manuscript -- items outside this module's scope (study design diagram, data
sources, funding, conflicts) are not generated here.

## Methods sentence shapes (illustrative; the real run fills these with actual numbers)

> Two-sample Mendelian randomization was performed using N genetic instrument(s) for
> [exposure] to estimate its causal effect on [outcome], following the STROBE-MR reporting
> guideline (Skrivankova et al. 2021). Instrument strength was assessed with the F-statistic
> (mean F = X.XX, minimum F = X.XX; ... instrument(s) fell below F=10).
>
> The primary analysis used the inverse-variance-weighted (IVW) method under a multiplicative
> random-effects model. MR-Egger regression, the weighted median, and the weighted mode-based
> estimator were fitted as sensitivity analyses, each robust to a different pattern of
> instrument invalidity: ... [the estimator-assumption table above, in prose].
>
> Heterogeneity across instrument-specific estimates was assessed with Cochran's Q. Directional
> (horizontal) pleiotropy was assessed with the MR-Egger intercept test.
>
> [Causal direction sentence: either the Steiger R2/P numbers, or the explicit "not performed:
> [reason]" sentence when n_exposure/n_outcome were not supplied.]

Note: the Q/I^2/Egger-intercept sentence above states the PROCEDURE only (STROBE-MR item
12/16's "how"). The actual Q/df/P/I^2 and intercept/SE/P *values* belong in Results (STROBE-MR
item 16's "what was found") -- `mr_results_en()` states them there, immediately after the four
estimators' own effect statements, not duplicated back into Methods.

## A caveat this module states plainly, not silently

Steiger's directionality test as implemented here (`mr_core.R::steiger_directionality()`)
approximates each arm's variance explained from that arm's own per-SNP F-statistic
(`r2_i = F_i / (F_i + n - 2)`), summed across instruments under the standard MR precondition
that instruments are LD-independent (clumped) -- the same precondition instrument *selection*
already assumes. This is the same underlying Fisher r-to-z logic Hemani et al. (2017) use, but
it is **not** a byte-for-byte port of `TwoSampleMR::mr_steiger()`'s internals (which typically
take `r_exp`/`r_out` computed from allele-frequency-based variance-explained formulas). State
this plainly if a reviewer asks for the exact TwoSampleMR function's output -- re-deriving `r`
from EAF and comparing against this module's F-statistic-based `r` is a reasonable robustness
check when both are available, not something this module currently does automatically.
