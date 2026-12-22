# Reporting templates (verbatim)

These are the exact sentence templates `scripts/nonph_report.R` registers via
`declare_template()` (`_shared/scripts/report_engine.R`) and fills with this run's own numbers.
Read this file when writing a Methods/Results section by hand, when checking that a drafted
sentence matches the module's own wording exactly, or when adapting the wording for a specific
journal. `{{slot}}` placeholders are filled from the fitted models; nothing here is invented text.

## PH diagnostics

No evidence against PH (`nonph.zph.small`):

> Schoenfeld-residual testing ({{transform}} transform) found no evidence against the
> proportional hazards assumption for {{exposure}} (global P {{global_p}}; {{exposure}} P
> {{term_p}}).

A detected violation (`nonph.zph.violated`):

> Schoenfeld-residual testing ({{transform}} transform) indicated a violation of the
> proportional hazards assumption for {{exposure}} (global P {{global_p}}; {{exposure}} P
> {{term_p}}). The scaled Schoenfeld residual slope implied an end-to-end change in the log
> hazard ratio of {{delta_loghr}} over follow-up (implied hazard ratio {{hr_start}} early
> versus {{hr_end}} late){{severity_note}}.

The primary analysis's caveat when PH is violated but Cox remains primary
(`nonph.primary.average_hr_caveat`, P2 sec 2.3's forced Results sentence):

> Because the proportional hazards assumption was not met, the hazard ratio for {{exposure}}
> should be interpreted as a hazard averaged over follow-up rather than as a constant
> instantaneous effect.

Curve crossing (`nonph.crossing.warning`, P2 sec 1.3's highest-severity row - a single HR is
never presented as the sole summary when this fires):

> The survival curves for {{exposure}} cross within follow-up; a single hazard ratio is not
> interpreted as a valid overall summary here, and the restricted mean survival time difference
> is reported instead as the primary single-number summary.

## Piecewise hazard ratio / landmark

`nonph.piecewise`:

> Because the effect of {{exposure}} on {{outcome}} was not constant over follow-up, we fitted a
> piecewise Cox model splitting follow-up at {{cutpoints}} (a period-stratified baseline hazard,
> period-specific hazard ratios estimated jointly). The hazard ratio for {{exposure}} was
> {{period_effects}} (P for interaction with time {{interaction_p}}).

`nonph.landmark` (the mandatory "conditional on" phrase, P2 sec 3.2 - never claim a landmark
result generalizes to everyone, only to those event-free at the landmark time):

> In a landmark analysis conditional on being event-free at {{landmark}} (n={{n_landmark}},
> {{events_landmark}} subsequent events), in which a Cox model with the same covariates was
> re-fitted among those still at risk, the hazard ratio for {{exposure}} was {{hr_ci}}. This
> coincides with the last segment of the piecewise model above only when the model has no
> covariates, because the piecewise model shares its covariate coefficients across follow-up.

## RMST

Unweighted, primary result (`nonph.rmst.primary`):

> Over a pre-specified {{tau}} horizon ({{tau_rationale}}), the restricted mean {{outcome}}-free
> survival time was {{rmst1}} in the {{group1}} group versus {{rmst0}} in the {{group0}} group,
> a difference of {{diff_ci}} (P {{diff_p}}); the restricted mean survival time ratio was
> {{ratio_ci}}.

Complex-survey (design-based) primary result (`nonph.rmst.primary.weighted`):

> Under the complex survey design, the design-based restricted mean {{outcome}}-free survival
> time difference for {{exposure}} over a pre-specified {{tau}} horizon ({{tau_rationale}}) was
> {{diff_ci}} (P {{diff_p}}), estimated from pseudo-observations on the unweighted Kaplan-Meier
> curve, regressed with the sampling weights, strata, and primary sampling units (design degrees
> of freedom).

The unconditional tau-sensitivity note (`nonph.rmst.tau`, P2 sec 4.2 - produced every run
regardless of the pre-specified tau, as the audit trail against post hoc tau selection):

> A tau-sensitivity table (tables/rmst_tau_sensitivity.csv) reports the restricted mean survival
> time difference across {{n_taus}} values of tau spanning {{tau_lo}} to {{tau_hi}}, produced
> unconditionally regardless of the pre-specified value, as an explicit check against post hoc
> tau selection.

## Milestone survival

Unweighted (`nonph.milestone`):

> At {{milestone}}, the estimated {{outcome}}-free survival rate was {{surv1}} in the {{group1}}
> group versus {{surv0}} in the {{group0}} group, an absolute difference of {{diff_ci}} (P
> {{diff_p}}).

Complex-survey (`nonph.milestone.weighted`):

> At {{milestone}}, the design-based risk difference for {{exposure}} was {{diff_ci}} (P
> {{diff_p}}), from the same pseudo-observation + svyglm() route as the weighted restricted mean
> survival time above.

## Complex-survey limitation statement

`nonph.weighted.limitation` - always appended once when a survey design is declared (this is the
"say clearly what weighting cannot yet do" convention P2 sec 8.5 documents from a real published
NHANES paper, PMID 39932805):

> All complex-survey estimates in this section incorporate the sampling weights, strata, and
> primary sampling units of the survey design. The weighted restricted mean survival time and
> milestone risk differences were obtained from pseudo-observations constructed on the unweighted
> Kaplan-Meier estimator and regressed under the design with svyglm() (design degrees of
> freedom); this is a pragmatic approximation rather than an asymptotically rigorous design-based
> estimator, consistent with current practice in this literature (P2 sec 8.3).

## Terms that must never be swapped (P2 sec 4.3 / sec 13.4 NEVER rules 4)

| Say this | Never this | Why |
|---|---|---|
| "restricted mean survival time ratio" | "risk ratio" / "relative risk" | RMST ratio is a ratio of MEAN SURVIVAL TIMES, not of event probabilities - Trinquart 2016 (PMID 26884584) found HR systematically ~11% larger than the RMST ratio for the same comparison, so the two are not interchangeable numbers even loosely. |
| "restricted mean survival time difference" | "median survival difference" | RMST is a mean (area under the curve to tau), not a median; the two can differ substantially, especially with a skewed survival distribution. |
| "hazard ratio, averaged over follow-up" (when PH is violated and Cox remains primary) | a bare "hazard ratio" with no qualifier | An unqualified HR under known non-PH implies a constant instantaneous effect that is not what was estimated. |
| "conditional on being event-free at {{t}}" | an unqualified landmark HR/rate | A landmark result only describes the subset alive/event-free at the landmark time, a different (and smaller, survivor-biased) population than the full cohort. |
| "design-based" vs. "design-unweighted screening" (for any PH test under a survey design) | presenting a `cox.zph(svycoxph(...))` result as if it were the formal judgment | P2 sec 8.1: that combination returns an uninformative near-null result even on a real violation. |

## Chinese terminology (for `references/`-level explanation only, per the house rule)

This module's own PRODUCED artefacts (tables, drafts, figure legends) are English-only, per the
project's own house rule (P2 sec 10). The table below is for talking to a Chinese-speaking user
about the analysis, not for generating Chinese output.

| English | Standard Chinese |
|---|---|
| proportional hazards assumption | 比例风险假定 |
| Schoenfeld residuals | Schoenfeld 残差 |
| non-proportional hazards | 非比例风险 |
| restricted mean survival time (RMST) | 限制平均生存时间 |
| truncation time / tau | 限制时间点 |
| RMST difference / ratio | RMST 的差值 / 比值 |
| restricted mean time lost (RMTL) | 限制平均损失时间 |
| landmark analysis | landmark 分析（英文原词直接用） |
| milestone survival | 里程碑生存率 |
| piecewise / time-segmented HR | 分时段 HR |
| time-varying coefficient | 时依系数 / 时变效应 |
| weighted log-rank test | 加权 log-rank 检验 |

Two corrections worth making explicitly if a user repeats them: (1) "landmark 分析" in Chinese
teaching material is usually associated with guarantee-time/immortal-time bias, a DIFFERENT
motivation than this module's use of it (handling non-PH); (2) "大样本下 PH 检验必然显著" is the
same myth documented in `troubleshooting.md`'s first section - the correct statement is "a real
but clinically negligible drift is what gets detected at scale; a truly proportional hazard stays
calibrated."
