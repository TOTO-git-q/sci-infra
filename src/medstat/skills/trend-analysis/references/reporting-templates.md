# Reporting templates

Verbatim-ready wording for the Methods, Results, and figure legend, distilled from the writing
conventions in four real 2023-2025 NHANES joinpoint papers (Kim JE et al., Am J Med
2025;138(6):970-979, PMID 39909293; Francoeur AA et al., Obstet Gynecol 2025;145(3):e107-e116,
PMID 39746203; Qu Q et al., BMC Med 2024;22:245, PMID 38872207; Yang B et al., Front Nutr
2023;10:1124468, PMID 37113294) - these are paraphrased composites of common phrasing, not verbatim
quotes from any single paper. `scripts/trend_report.R` already generates a filled-in version of
this from the fitted objects (`methods_en()`/`results_en()`/`legend_en()`); use these as the
fallback when hand-editing prose or checking that the generated draft still reads naturally.

## Methods

> We used data from N consecutive [survey] cycles ([first cycle]-[last cycle]) to estimate temporal
> trends in [outcome] among [population]. [Outcome] was defined as [definition]. All estimates
> incorporated the complex, multistage probability survey design using the appropriate [X]-year
> MEC/interview weight, primary sampling unit, and stratification variables as recommended by NCHS
> [if applicable: cycles spanning the 2017-March 2020 pre-pandemic collection period were combined
> using the interview weight and analytic guidance issued by NCHS rather than treated as a standard
> 2-year cycle].
>
> Age-standardized [prevalence/means] for each cycle were calculated by the direct method using the
> [year] U.S. standard population ([N] age groups); the age-adjustment weights are shown in
> Supplementary Table S[x]. Temporal trends in the age-standardized estimates were evaluated using
> [the Joinpoint Regression Program (version [x], National Cancer Institute, Bethesda, MD) / the
> `segmented` R package, version [x], as an open-source approximation - state explicitly which
> variance formula was used for the AAPC confidence interval]. Up to [k] joinpoints were permitted;
> the final number of joinpoints was selected by [the permutation test / BIC], and the annual
> percent change (APC) was calculated for each segment. The average annual percent change (AAPC)
> across the entire study period was calculated as the weighted average of the segment-specific
> APCs, weighted by segment length (Clegg et al., 2009). All statistical tests were two-sided with
> alpha = 0.05.

## Results

> The age-standardized [prevalence/mean] of [outcome] [increased/decreased/did not significantly
> change] from [X]% ([cycle 1]) to [Y]% ([cycle N]) (P for trend [<0.001 / =value]). Joinpoint
> analysis identified [k] joinpoint(s) at [year(s)] (95% CI, [a]-[b]). From [cycle 1] to [joinpoint
> year], the APC was [Z]% per year (95% CI, [c] to [d]; P=[value]); from [joinpoint year] to [cycle
> N], the APC was [Z']% per year (95% CI, [e] to [f]; P=[value]). The overall AAPC across
> [first]-[last] was [W]% per year (95% CI, [g] to [h]). [If subgroup differences exist:] Trends
> differed significantly by [subgroup variable] (P for interaction = [value]).

Note the idiom **"P for trend"**, not a bare P value with no label: this is the field's standard
fixed phrase for the linear-trend test (see the exemplar papers cited above). `results_en()`
generates it via `fmt_p(..., prefix = "P for trend")`.

## Figure legend

> **Figure X.** Age-standardized trends in [outcome] among [population], [survey] [cycle range].
> Points and error bars represent cycle-specific age-standardized estimates (direct method, [year]
> U.S. standard population, [N] age groups) with 95% confidence intervals. Dashed vertical lines
> indicate joinpoints identified by [method]; shaded bands/horizontal bars indicate the 95% CI for
> joinpoint location where estimable. Segment-specific annual percent changes (APC) are shown in
> Table X.

## Discordant linear-vs-omnibus result (a sentence worth having on hand)

> The linear trend across cycles was not statistically significant (P=[value]); however, the
> omnibus test for any difference among cycles was significant (P=[value]), indicating a
> non-monotonic pattern. Joinpoint segmentation (below) identifies where the direction changed.

## Reporting the dual AAPC (never report only one number)

> The overall AAPC was [W]% per year (95% CI, [a] to [b]; Clegg et al. 2009 formula, which treats
> breakpoint locations as fixed). Using `segmented::aapc()`'s joint delta method (Muggeo, 2010),
> which additionally propagates breakpoint-location uncertainty, the AAPC point estimate was
> unchanged but the 95% CI was [c] to [d]. The two formulas are both published and both defensible;
> we report [the Clegg formula / the Muggeo formula] as primary because [reason - e.g., matches the
> convention used by the national statistical agency's own software].

## Table shells

**Segment table**

| Segment | Years | APC (95% CI) | P |
|---|---|---|---|
| 1 | [start]-[joinpoint 1] | [X]% ([a] to [b]) | [value] |
| 2 | [joinpoint 1]-[end] | [Y]% ([c] to [d]) | [value] |

**AAPC summary**

| Formula | AAPC (95% CI) |
|---|---|
| Clegg et al. 2009 (NCI convention, breakpoints fixed) | [W]% ([a] to [b]) |
| `segmented::aapc()` (Muggeo joint delta method) | [W]% ([c] to [d]) |
