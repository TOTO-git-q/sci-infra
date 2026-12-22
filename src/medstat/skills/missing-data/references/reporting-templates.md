# Reporting templates — verbatim wording for a missing-data section

Everything below is what `scripts/run_mi.R` writes into `draft/methods.md` and
`draft/results.md`, with `{{slots}}` marking the places numbers are injected. The
engine fills them from the fitted objects; you edit the prose, never the numbers.
If a number changes, re-run — do not retype.

Four of these are registered as `report_engine.R` templates (ids `missing.methods.mi`,
`missing.methods.mi_survey`, `missing.methods.cc_vs_mi`, `missing.methods.mnar`), which
means the slot types are checked at fill time: a P-value slot cannot receive a
pre-formatted string, and a direction word cannot be typed in by hand next to a number
that says the opposite. The rest are assembled in R because they are conditional
clauses, not fixed sentences.

---

## Methods

### 1. Analysis set (always)

> Of {{n_total}} records, {{n_dropped}} ({{pct}}) were excluded because the outcome was
> not recorded, leaving {{n_analysis}} participants in the analysis file. Among these,
> {{n_cc}} participants ({{pct_cc}}) had complete data on every analysis variable.

The first clause is dropped when nothing was excluded. Note what this sentence does
**not** claim: it never says the analysed sample had complete data — that claim belongs
only to `n_cc`, a few words later. (A sibling module shipped the opposite error once and
it survived several reviews; see `troubleshooting.md`.)

### 2. Population restriction (only when `--domain` was used)

> Imputation was carried out on the whole file; the analysis was then restricted to
> {{domain_label}} ({{n_kept}} participants), as a subset of the survey design object
> rather than by filtering the data before the design was built.

The order matters and a reader cannot infer it, which is why it is stated. Imputing on
the full file lets the imputation model use information carried by records outside the
analysis population; restricting first throws that away and, under a complex design,
also rebuilds the design on a filtered frame — the failure mode `safe_domain()` exists
to prevent.

### 3. The imputation (`missing.methods.mi`)

> Missing values in {{variables}} (ranging from {{pct_min}} to {{pct_max}} of the
> analysed participants) were multiply imputed by chained equations, generating {{m}}
> imputed datasets with {{maxit}} iterations each. The imputation model included every
> variable in the analysis model{{aux_clause}}, and the outcome was included as a
> predictor. Estimates were combined across the imputed datasets using Rubin's rules.

`{{aux_clause}}`, when auxiliary variables were declared:

> , together with {{aux_vars}}, which were used solely as auxiliary variables to improve
> prediction and excluded from the analysis model

**"The outcome was included as a predictor" is not decoration.** Moons et al. tested
exactly this by assigning missing values to complete data 1,000 times and comparing the
recovered coefficients against the known truth: according to PubMed, they report that
"Regression coefficients based on MI including outcome were close to the truth. MI
without outcome yielded very biased--underestimated--coefficients"
(PMID 16980150, [DOI](https://doi.org/10.1016/j.jclinepi.2006.01.009)).

### 4. Conditional clauses (each appears only if the run did it)

Survey design:

> The stratum indicator and the sampling weight (on the log scale) were included as
> predictors in the imputation model, and no design variable was itself imputed.

Time-to-event outcome:

> Because the outcome is a time-to-event endpoint, the event indicator and the
> Nelson-Aalen estimate of the cumulative hazard were included as predictors in the
> imputation model.

Bounded variables (`--bounds`):

> Imputed values of {{vars}} were constrained to their pre-specified plausible range.

Incomplete auxiliary variables:

> {{vars}} was itself incomplete and was therefore imputed within the same procedure,
> since an incomplete variable cannot serve as a predictor; it remains excluded from the
> analysis model.

Method routing (always):

> Continuous variables were imputed by predictive mean matching, which draws only from
> observed values and therefore cannot produce an out-of-range value; binary, unordered
> and ordered categorical variables were imputed by logistic, polytomous and
> proportional-odds regression respectively, so no imputed categorical value required
> rounding.

### 5. Convergence (always)

> Convergence of the imputation chains was assessed with the between-chain potential
> scale reduction factor of the chain means; the largest value across imputed variables
> was {{max_rhat}} (values below 1.05 are conventionally taken as convergence).

### 6. Pooling (`missing.methods.mi_survey`, survey runs only)

> The complex survey design was applied within each imputed dataset, the model was
> fitted within each dataset, and the estimates were combined using Rubin's rules with
> the design degrees of freedom ({{design_df}}) as the complete-data degrees of freedom.
> The fraction of missing information for {{focal_term}} was {{fmi}}.

Unweighted runs get instead:

> Estimates were combined with Rubin's rules using the Barnard-Rubin adjusted degrees of
> freedom, with the complete-data degrees of freedom taken from the fitted analysis
> model.

Multi-level categorical variables (only when there is one):

> For categorical variables with more than two levels, an overall multi-parameter Wald
> test was used; because no multivariate pooled degrees-of-freedom formula exists for
> this setting, the denominator degrees of freedom were taken as the smallest
> Barnard-Rubin value among the coefficients being tested, which is the conservative
> choice.

That last sentence is mandatory, not optional politeness: the denominator df is an
engineering choice this module made, and a Methods section that hides a choice like that
is the thing reviewers catch.

### 7. Mechanism (always)

> The imputation model assumes that data are missing at random conditional on the
> variables it contains. Little's test {{rejected|did not reject}} the hypothesis that
> data were missing completely at random ({{P}}); this test can reject that hypothesis
> but cannot establish that data are missing at random.

The trailing clause is generated unconditionally. There is no configuration under which
this module writes "the data were missing at random because Little's test was
significant" — that inference does not follow in either direction.

### 8. Which arm is primary (`missing.methods.cc_vs_mi`)

> The {{primary_label}} results are reported as the primary analysis and the
> {{secondary_label}} results as a sensitivity analysis; for {{focal_term}} the two
> estimates were {{consistency_word}} ({{primary_effect}} versus {{secondary_effect}}).

`{{consistency_word}}` is computed, never chosen: "materially similar" (same direction,
same significance, under 10% change), "consistent in direction and statistical
significance", "consistent in direction but not in statistical significance", or
"opposite in direction".

### 9. Delta sensitivity (`missing.methods.mnar`, only with `--mnar-delta`)

> Departures from the missing-at-random assumption were examined with a pattern-mixture
> (delta-adjustment) sensitivity analysis, in which imputed {{target}} values were
> shifted by {{deltas}} standard deviations of the observed distribution; the association
> {{conclusion_word}} across the range examined.

### 10. Weighting scope (always, one of two)

> All estimates in the comparison table, in both the complete-case and the
> multiply-imputed arm, incorporate the complex survey design (sampling weights,
> stratification and clustering); every sample size reported alongside them is the
> unweighted count of records.

or

> No sampling weights were applied: all estimates and all sample sizes reported here are
> unweighted.

One of these always appears. A missing-data section that leaves the reader guessing
which numbers are weighted is a section that will be queried.

---

## Results

### The three-sentence core

> Missing data affected {{var (pct), var (pct), ...}}. {{n_incomplete}} of
> {{n_analysis}} participants ({{pct}}) had at least one missing analysis variable, and
> {{n_patterns}} distinct missingness patterns were observed.

> {{m}} imputed datasets were generated with {{maxit}} iterations each (largest
> between-chain potential scale reduction factor {{max_rhat}}).

> For {{focal_term}}, the complete-case analysis (n = {{n_cc}}) gave {{cc_effect}},
> {{cc_p}}, and the multiple-imputation analysis (n = {{n_mi}}) gave {{mi_effect}},
> {{mi_p}}; the two estimates were {{consistency_word}} (a {{change}}% change in the
> point estimate on moving from the complete-case to the imputed analysis). The fraction
> of missing information for this term was {{fmi}}.

**Both sets of numbers are in the sentence.** This is the module's one non-negotiable
reporting rule, and the reason is measured, not aesthetic: of the studies that ran a
secondary missing-data analysis, according to PubMed, Mainzer et al. report that "A
secondary analysis that used a different approach to handle the missing data was
conducted in 69/130 (53%) studies. Of these 69 studies, 68 (99%) lacked a clear
justification for the secondary analysis" (PMID 39232661,
[DOI](https://doi.org/10.1186/s12874-024-02302-6)). There is no code path in
`mi_report.R` that emits a bare "results were similar".

### Figure legends

> Figure 1. Proportion of missing values by variable, among the {{n}} analysed
> participants.

> Supplementary Figure. Co-occurrence of missing values across variables ({{k}} distinct
> missingness patterns).

> Supplementary Figure. Convergence of the imputation chains: the mean and standard
> deviation of each imputed variable across {{maxit}} iterations in each of {{m}} chains.

> Supplementary Figure. Distribution of observed values (thick line) and imputed values
> (thin lines, one per imputed dataset) for each imputed continuous variable.

Every missingness figure is legended as a **Supplementary** figure except the
per-variable bar chart. That matches practice: missing-data displays are near-universally
supplementary material, and the observed-vs-imputed density plot is rarer still —
according to PubMed, Hayati Rezvan et al. found that of 103 *Lancet*/*NEJM* papers using
multiple imputation, "only two papers compared the distribution of imputed and observed
data" (PMID 25880850, [DOI](https://doi.org/10.1186/s12874-015-0022-1)). Producing it is
a cheap way to be above the field average.

---

## What to say when a reviewer asks

**"Why 20 imputations?"** Cite the fraction of missing information and the two-stage
rule (von Hippel 2020, PMID 39211325); `qc/mi_diagnostics.md` prints both the observed
maximum FMI and the number the rule calls for. The historical "m = 5 is enough" advice
concerns point estimates only; standard errors and P values are markedly less stable —
see `troubleshooting.md` for the measured seed-to-seed spread.

**"Is the missingness mechanism plausible?"** `tables/missingness_predictors.md` gives
the odds of being missing per unit of each fully observed analysis variable, plus
Little's test. Say what those show. Do not say the data "are MAR" — nothing can show
that.

**"Did the conclusions depend on the missing-data method?"** `tables/cc_vs_mi.md`, both
columns, plus the direction/significance agreement flags. If a term disagrees, say so:
a disagreement found and reported is a finding, and one hidden behind "similar" is what
the 99% figure above is measuring.

**"Why is this a complete-case primary analysis with imputation as a sensitivity
analysis?"** That ordering (`--primary cc`, the default) is the common one in this
literature — Carroll et al. found, according to PubMed, that "53% of studies used
complete-case analysis, and 22% used multiple imputation" in observational oncology
time-to-event research (PMID 32471366,
[DOI](https://doi.org/10.1186/s12874-020-01018-7)). Pass `--primary mi` if the imputed
analysis is the one you want to lead with; the drafted text switches with it.
