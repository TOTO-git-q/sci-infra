# Reporting templates

Verbatim sentence shapes the engine actually produces (in `scripts/assoc_report.R`), plus the
exact phrasings from real, PMID-verified NHANES papers they are modelled on. Numbers below are
illustrative; the engine fills real ones from the fitted model. Do not hand-retype a number from
here into a manuscript - regenerate the draft if anything changes.

## Methods

**Study population / complete-case statement** (always present):

> This was a cross-sectional analysis based on an input dataset of 4000 participants.
> Participants with missing data on bmi, mortstat, permth_exm, age, sex, race, smoke, and
> alcohol were excluded under a complete-case approach (158 of 4000 participants excluded,
> 4.0%). The same complete-case analysis set was used for every adjustment tier (Model 1, 2, and
> 3) so that N is identical across models and any change in the estimate across tiers reflects
> adjustment, not sample turnover.

BUG HISTORY: an earlier version of this sentence read "...4000 participants **with non-missing
data on** bmi and mortstat", attaching a completeness claim to the raw input-file count (n_total =
`nrow(data)`, i.e. everyone, including the 158 excluded two sentences later) - false whenever
anything is missing, and the Chinese summary below repeated the same error ("基线数据完整的参与者" =
"participants with complete baseline data"). Fixed 2026-08-14 (audit-findings.md M11); the
non-missing/complete-case claim now belongs only to the second sentence, which was already
correctly attached to the exclusion count.

**Survey weighting** (only when `--weights`/`--svy-strata`/`--svy-psu` were given):

> All estimates for bmi incorporate the complex survey design (sampling weights, strata, and
> primary sampling units), so that the Model 1-3 table, the quartile table, and the subgroup
> forest figure come from the same weighted model.

**Adjustment tiers.** Real precedent (verbatim, PMID 39138465, Xiong Z et al. *BMC Public Health*
2024;24:2203, DOI 10.1186/s12889-024-19632-1):

> Model 1 was not adjusted for any variables. Model 2 was adjusted for nine demographic variables
> (age, sex, race, education level, marital status, PIR, BMI, smoking status, and drinking
> status) and four clinical disease status variables (stroke, CVD, DM, and hypertension). Model 3
> was adjusted for all variables except LDL and PA.

Engine's generated equivalent:

> Model 1 was not adjusted for any covariates. Model 2 was adjusted for age, sex, and race (Tier
> 2: core sociodemographic confounders). Model 3 was adjusted for age, sex, race, smoke, and
> alcohol (Tier 3: full adjustment per prior NHANES literature). Model 2's covariate set is a
> subset of Model 3's by construction. The hazard ratio for bmi was estimated per one unit of the
> raw exposure and, separately, across exposure quartiles.

**Quartile categorization** - this exact sentence is the module's single most important verbatim
line; it is the difference between a defensible "Q1" and a wrong one (see
`references/troubleshooting.md`'s weighted-vs-unweighted quantile section):

> Quartile cut-points for bmi were calculated from the weighted distribution using svyquantile()
> (qrule = 'math'), so that each category represents approximately 25% of the survey-weighted
> population, not 25% of the unweighted sample. For the test for trend, the median value of each
> quartile was entered as a continuous variable to test for a linear trend across categories (P
> for trend).

Real precedent for the QUARTILE-TABLE SHAPE, not the trend-scoring wording (PMID 39331593, Bai J
et al. *PLoS One* 2024;19:e0310243, "Relationship between serum uric acid levels and periodontitis",
DOI 10.1371/journal.pone.0310243, full text via PMC11432880): the paper's Table 2 reports
quartile-specific ORs for three model tiers with a "p-value for trend" row per tier - the same
row shape this module's own Table 1 now emits (see `scripts/assoc_core.R::model_progression()`).
Its Methods section states the quartile cut-points ("Serum uric acid was categorized according to
the quartile distribution ... where the first quartile was designated as the reference group") but
does **not** state which quartile-scoring method (group median, group mean, ordinal rank) produced
the trend P - a full-text search (exhaustive, all 29,582 characters of the PMC full text + abstract)
found zero occurrences of "median value", "linear trend", or "test for trend". An earlier version of
this file quoted this paper for the exact group-median-scoring sentence above; that quotation does
not exist anywhere in the source and was a fabricated citation (caught and corrected during the
2026-08-14 adversarial audit, see `tests/audit-resolution.md`). If a verbatim precedent for the
group-median-scoring sentence itself is wanted, a NEW paper needs to be located and its full text
re-verified before citing it here - do not restore a quote without doing that.

**Subgroup / interaction:**

> Pre-specified subgroup analyses were conducted for sex, race, and smoke, in the order listed.
> Within each subgroup analysis, the stratifying variable itself was excluded from its own
> adjustment set (it has zero within-stratum variance there and cannot be estimated). P for
> interaction was derived from a design-based Wald test (F reference, design degrees of freedom)
> comparing models with and without the exposure x subgroup interaction term.

Under a plain (non-survey) model, the last sentence becomes: "P for interaction was derived from
a likelihood ratio test comparing models with and without the exposure x subgroup interaction
term." Never write "likelihood ratio test" for the survey-weighted case - `svyglm`/`svycoxph` are
quasi-likelihood fits with no true likelihood; `anova(..., method="LRT")` on them is a Rao-Scott
"working LRT" approximation, not a textbook LRT.

## Results

**Continuous exposure, fully adjusted:**

> In the fully adjusted model, the hazard ratio for bmi (per one-unit increment) was 1.01 (95% CI
> 0.94-1.09, P = 0.754).

**Quartile contrast + trend:**

> Compared with the lowest quartile (Q1, reference), participants in the highest quartile (Q4)
> had a hazard ratio of 0.97 (95% CI 0.42-2.24, P = 0.949), indicating a lower risk/outcome
> relative to the reference group. The test for trend across quartiles (group-median scoring) was
> P = 0.979.

**Trend-interpretation caveat** (always attached, phrasing depends on the P value):

> The absence of a significant linear trend does not establish that bmi is unrelated to mortstat;
> a non-monotonic association would not be captured by this test.

or, when the trend is significant:

> This indicates a statistically significant linear trend across quartiles under group-median
> scoring; it does not by itself establish that the association is monotonic or a linear
> dose-response shape (a symmetric U- or inverted-U-shaped association
> can produce a null P for trend, and a plateauing association can produce a spuriously
> significant one -- see references/reporting-templates.md).

**Subgroup summary** - note P for interaction is cited in the SAME sentence as any cross-subgroup
comparison, never left implicit (this is what keeps AW-10 from ever triggering on the engine's own
text):

> The overall association (HR 1.01, 95% CI 0.94-1.09) was consistent with the primary Model 3
> estimate. No significant effect modification was observed for sex, race, and smoke (all P for
> interaction >= 0.05).

or, when a subgroup interaction is nominally significant:

> Effect modification was suggested for sex (P for interaction 0.021).

**Sensitivity, direction-aware** - the word choice (`directionally consistent with` vs. `in the
OPPOSITE direction from`) is derived from the actual sign comparison, never typed by hand (this
is what makes AW-16 close to unreachable from the engine's own generated text):

> In sensitivity analyses, trim_1_99 (HR 1.01, 95% CI 0.93-1.10) was directionally consistent with
> the primary estimate; unweighted (HR 1.02, 95% CI 0.97-1.06) was directionally consistent with
> the primary estimate.

**E-value:**

> E-value for the point estimate was 1.12; for the confidence interval bound closest to the null,
> 1.00.

## Figure legend (subgroup forest)

> Figure. Association between bmi and mortstat across pre-specified subgroups. Squares (levels)
> and the diamond (Overall) represent HR (log scale) with 95% CI; area is proportional to
> precision. Adjusted for age, sex, race, smoke, and alcohol, except the stratifying variable,
> which was not adjusted for in its own analysis. Estimates are weighted to account for the
> complex, multistage probability sampling design. P for interaction was derived from a
> design-based Wald test (F reference, design degrees of freedom). N is the unweighted analytic
> sample size. Events are the unweighted event count.

## Table 1 (model progression) footnote

> Model 1: unadjusted. Model 2: age, sex, race (Tier 2: core sociodemographic confounders). Model
> 3: age, sex, race, smoke, alcohol (Tier 3: full adjustment per prior NHANES literature). N=3842
> for every tier (shared complete-case set).

## Chinese summary (`--lang cn`/`both`)

The Chinese output is a compact, numerically real 2-paragraph summary, not a full parallel
translation of the English Methods/Results (see `references/troubleshooting.md`'s ASCII-source
note for why). Example shape (numbers from the same run as above):

> 这是一项cross-sectional设计的关联性分析，纳入4000名参与者的数据集，对暴露变量bmi与结局变量
> mortstat的关系进行了模型1-3三层递进调整（模型1未调整；模型2调整了age/sex/race；模型3调整了
> age/sex/race/smoke/alcohol）。三个模型使用完全一致的完整病例分析集（N=3842）。复杂抽样设计权重
> 已被纳入所有估计。暴露变量按svyquantile分为4组，组中位数作为连续变量用于趋势检验。
>
> 在完全调整模型（模型3）中，bmi每增加1个单位，mortstat的HR为1.01（95% CI 0.94-1.09），P = 0.754。
> 四分位最高组（Q4）相对最低组（Q1，参照组）的HR为0.97（95% CI 0.42-2.24），趋势检验差异无统计学意义。

BUG HISTORY: this paragraph's first line used to read "...4000名**基线数据完整的**参与者..."
("...4000 participants **with complete baseline data**...") - the same false completeness claim
as the English M11 bug above, attached to n_total rather than n_cc. Also, "svyquantile/quantile"
used to be pasted in literally regardless of which one a given run actually used; it now resolves
to whichever the run's design mode actually calls (`svyquantile` here, since this example has a
declared survey design). Fixed 2026-08-14 (audit-findings.md M11 / acceptance report).

Use the full English draft as the manuscript source; treat the Chinese block as a checkable
summary for a Chinese-speaking co-author, not the section to submit.
