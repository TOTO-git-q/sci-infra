# Reporting templates

Verbatim sentence shapes the engine actually produces (in `scripts/ps_report.R`), plus the exact
phrasings from real, PMID-verified papers they are modelled on. Numbers below are illustrative;
the engine fills real ones from the fitted model. Do not hand-retype a number from here into a
manuscript - regenerate the draft if anything changes.

This module's deliverables are **English-only** by its own spec
(`research/phase2/P2-propensity-score.md` sec 10's landing rule) - unlike `assoc-workflow`,
`--lang cn`/`both` does not produce a Chinese draft here; it only prints a console note.

## Methods

**PS model statement** (always present):

> Participants with a treatment status of statin (n = 1842) or placebo (n = 3011) were compared
> on mace using propensity-score methods. The propensity score for statin (versus placebo) was
> estimated with a logistic-regression model regressing treatment status on age, sex, ldl, egfr,
> hypertension, and diabetes (Brookhart et al. 2006, PMID 16624967).

When the design-matrix condition number triggers auto-standardisation (PS-11), a clause is
appended in place, not as an afterthought:

> ...regressing treatment status on age, sex, ldl, egfr, hypertension, and diabetes (continuous
> covariates age, ldl, and egfr were z-standardised before model fitting because the
> design-matrix condition number exceeded 1000; the fitted propensity score is numerically
> unchanged).

**Overlap statement** (always present, and always BEFORE the method-specific sentences below -
sec 5.4/PS-06's "this is a step before choosing a method, not an after-the-fact diagnostic"):

> Overlap of the propensity-score distributions was assessed before any method was selected
> (Hashimoto & Yasunaga 2025, PMID 40697798): the common support region covered 89.4% of the
> analytic sample.

**Matching** (only when `psm` ran) - this exact wording is the module's single most
non-negotiable sentence (MUST rule 4; see `troubleshooting.md`'s caliper-scale section for why):

> Participants were matched on the logit of the propensity score using a caliper of 0.2 standard
> deviations (Austin 2011, PMID 20925139), with nearest matching (ratio 1:1, without
> replacement), yielding 234 matched participants (117 treated).

Never abbreviated to "caliper 0.1" or "caliper 0.2" without "standard deviations of the logit
propensity score" - real applied papers get away with the abbreviated form (PMID 37976061 writes
"a caliper width of 0.1" with no stated scale), but this engine does not reproduce that gap.

**IPTW** (only when `iptw` ran):

> Inverse probability of treatment weights targeting the average treatment effect in the overall
> population (ATE) were constructed as 1/PS for the treated and 1/(1-PS) for the untreated.

**Overlap weighting** (only when `overlap` ran):

> Overlap weights (1-PS for the treated, PS for the untreated) were constructed to target the
> population with clinical equipoise (Li, Thomas & Li 2019, PMID 30189042); this weighting scheme
> guarantees exact balance of every covariate entering the propensity-score model, verified
> numerically after fitting (Zeng, Li, Wang & Li 2021, PMID 33174296).

**Balance assessment** (always present):

> Covariate balance was assessed with standardised mean differences (pooled-SD denominator,
> binary covariates standardised rather than reported as raw proportion differences), variance
> ratios and Kolmogorov-Smirnov statistics (Austin 2009, PMID 19757444), computed with the cobalt
> package; balance was judged by these statistics, never by hypothesis-test P values on the
> matched/weighted sample, because such P values conflate imbalance with sample size (Austin
> 2009). Standardised mean differences below 0.10 were considered well balanced and below 0.25
> acceptable.

**Variance statement** (always present; the survey clause only appears when a complex survey
design was declared):

> Effects on the matched sample used cluster-robust variance with matched-pair membership as the
> clustering variable; effects on the weighted samples used heteroscedasticity-consistent (HC0)
> robust variance or, under the declared complex survey design, survey-weighted (svyglm/svycoxph)
> variance combining the propensity-score weight with the sampling weight (Hashimoto & Yasunaga
> 2025, PMID 40697798); naive model-based variance was not used for any matched or weighted
> estimate.

**Reference rows** (always present - Elze 2017's "PS is not necessarily better than covariate
adjustment" argument, at near-zero marginal cost):

> An unadjusted comparison and a multivariable-regression-adjusted comparison (covariates: age,
> sex, ldl, egfr, hypertension, and diabetes) were additionally reported as reference rows,
> because propensity-score methods are not necessarily superior to conventional covariate
> adjustment (Elze et al. 2017, PMID 28104076).

**Target-population caveat** (`TARGET_POP_SENTENCE` in `ps_report.R` - reused verbatim in the
Results paragraph, the forest-figure footnote, and the effects-table footnote (`run_ps.R`'s
`_effects_by_method.md`, NOT the balance-table footnote, which carries its own
survey-weighting disclosure instead - see below), on purpose, so it can never read differently
in three different places, MUST rule 3):

> Propensity-score matching, inverse probability of treatment weighting and overlap weighting
> estimate effects in different target populations (the matched subset, the declared ATT/ATE
> population, and the population with clinical equipoise, respectively). Differences between the
> estimates therefore do not by themselves indicate a lack of robustness.

## Results

**Per-method line** (one per requested method):

> PSM (n = 1683): OR = 1.42 (95% CI 1.05-1.91, P = 0.021); maximum absolute standardised mean
> difference = 0.087 (well balanced).
>
> IPTW (n = 4853): OR = 1.38 (95% CI 1.11-1.72, P = 0.004); maximum absolute standardised mean
> difference = 0.274 (poorly balanced, excluded from primary-analysis eligibility).

**Primary-analysis pointer** (always present):

> The declared primary estimand was ATO (role: primary); the primary-analysis row above is
> Overlap weighting.

**Robustness paragraph** (`robustness_paragraph()`, auto-compares only the balance-eligible
methods - never claims "not robust" purely from a magnitude difference across different
estimands, per MUST rule 10):

> 1 of 3 methods were balance-eligible for primary-analysis interpretation (Overlap weighting).
> Across those, the estimates pointed in the same direction relative to the null. [+
> TARGET_POP_SENTENCE]

## Real applied-paper precedent (verified PMIDs; see P2-propensity-score.md sec 9 for the full
table with all 9 papers)

Three-or-more-methods-side-by-side is the 2023+ default, not an unusual choice (PMID 37976061,
Zhu J et al., *JAMA Netw Open* 2023;6(11):e2343781):

> "4 adjustment approaches were used to match the baseline of 2 groups." "Standardized mean
> differences were used to select the optimal adjustment method." "overlap weighting was chosen
> for subsequent research."

Matching-as-primary-plus-overlap-weighting-as-sensitivity is the other common pairing (PMID
38619822, McCormick N et al., *JAMA Intern Med* 2024;184(6):650-660):

> "1:1 propensity score matching (primary analysis) and overlap weighting (sensitivity
> analysis)"

The NHANES-specific structural pattern (PS as a *sensitivity check* on an already-weighted
regression, not the primary analysis - see `SKILL.md`'s "role: primary vs sensitivity" note; PMID
39081677, Xu et al., *Front Nutr* 2024):

> "Stratified analysis and propensity score matching (PSM) to assess the robustness of the
> results."

**A caliper value that is wrong, not just abbreviated** - one third-party library
(`medsci-skills/skills/write-paper`) was found during this module's own literature/library search
to use "a caliper width of 0.001 SD," roughly 200x smaller than Austin's 0.2. This module never
sources caliper wording or defaults from that library.
