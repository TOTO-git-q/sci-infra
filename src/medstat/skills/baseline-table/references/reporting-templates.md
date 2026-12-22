# Reporting templates

Distilled from `research/phase2/P0-baseline-table.md` section 7 (which itself cites the primary
literature by PMID/DOI rather than quoting it at length; the templates below are paraphrases of
documented methodological conventions, not verbatim journal text). `run_table1.R` generates a
paragraph in this style automatically in `<prefix>_methods_snippet.md`, with every number/test
name/package list substituted from the actual run - use these as the reference for hand-editing,
not as boilerplate to paste unedited.

## General cohort / cross-sectional Methods paragraph

> Baseline characteristics are presented as mean (standard deviation) for approximately normally
> distributed continuous variables and median (interquartile range) for skewed continuous
> variables, with normality assessed by skewness (|skewness| > 1 indicating a skewed distribution);
> categorical variables are presented as frequency (percentage). Between-group comparisons used the
> Welch's t test or Welch's one-way ANOVA for approximately normal continuous variables, the
> Mann-Whitney U test or Kruskal-Wallis test for skewed continuous variables, and the chi-squared
> test (with Yates' continuity correction on 2x2 tables) or Fisher's exact test (when any expected
> cell count was <5) for categorical variables. Missing data for each variable are reported in
> Table 1. A two-sided P value <0.05 was considered statistically significant. Analyses were
> performed using R version 4.x.x with the gtsummary and tableone packages.

Points that must be filled in from the actual run, not assumed: which correction chi-square used
(this module defaults to Yates-corrected `chisq.test`, deliberately differing from gtsummary
2.5.1's own zero-config default of uncorrected `chisq.test.no.correct` - see
`references/method-notes.md`), and whether any variable's test fell back from the "intended" test
(`<prefix>_test_log.csv`'s `notes` column records this, e.g. ordinal trend tests falling back to
chi-square/Fisher for lack of a gtsummary alias).

## Complex survey (NHANES-type) Methods paragraph

> All analyses accounted for the complex, multistage probability sampling design of [SURVEY NAME],
> incorporating primary sampling units, stratification, and [interview/exam/nutrition]-specific
> sampling weights using the R survey package (Lumley 2004). Weighted means (with standard errors)
> and weighted percentages are reported for continuous and categorical variables, respectively,
> alongside unweighted sample sizes (n) in the column headers. Differences between groups were
> assessed using design-based tests: a design-based t-test (svyttest) or the Rao-Scott
> second-order-corrected chi-squared test (svychisq, statistic="F") for two-group continuous and
> categorical comparisons, respectively, and design-based Kruskal-Wallis / Wald tests
> (svyranktest / regTermTest) for comparisons across three or more groups. Standardized mean
> differences were computed via tableone::svyCreateTableOne(). Statistical significance was set at
> two-sided P < 0.05.

## Propensity-score matched/weighted balance paragraph (SMD, no P)

> Covariate balance before and after propensity score [matching/weighting] was assessed using the
> standardized mean difference (SMD) rather than hypothesis testing, because P values are sensitive
> to the (often reduced) effective sample size after matching/weighting and can therefore
> misleadingly suggest improved balance. An absolute SMD < 0.1 was considered to indicate negligible
> imbalance between groups. SMDs were calculated for each covariate before and after
> [matching/weighting] (tableone::CreateTableOne()/svyCreateTableOne(), Austin 2009 formulation).

Run with `--smd` (no `--strata` P-value suppression flag needed here since PS balance tables
conventionally omit P by convention rather than by RCT rule - pass `--rct` anyway if the paper's
own convention is "SMD only, no P at all" even outside a randomized design).

## RCT baseline table footnote (CONSORT-compliant, `--rct`)

> Table 1. Baseline Characteristics by Randomized Group.
> Data are presented as mean (SD) for approximately normally distributed continuous variables,
> median (IQR) for skewed continuous variables, and n (%) for categorical variables. Per CONSORT
> guidance, formal hypothesis testing of baseline characteristics between randomized groups was not
> performed, as such tests examine the play of chance rather than a substantive hypothesis.

This is exactly what `--rct` produces automatically (P column suppressed, SMD shown instead,
CONSORT cited in the footnote) - the template above is what the run's own
`<prefix>_footnote.md` should read like; if it does not, something about the run's flags is wrong,
not the template.

## Citations used above (PMID/DOI, verified in P0-baseline-table.md)

- Normand ST et al. *J Clin Epidemiol* 2001;54(4):387-398. PMID 11297888 (SMD < 0.1 convention,
  earliest traceable source).
- Austin PC. *Stat Med* 2009;28(25):3083-3107. doi:10.1002/sim.3697 (SMD sampling-distribution
  argument; the formula this module's SMD wraps, via tableone).
- CONSORT 2010 Statement, Item 15 (no baseline-balance hypothesis testing in RCTs).
- Assmann SF et al. *Lancet* 2000;355(9209):1064-1069. PMID 10744093.
- Sherry AD et al. *Eur J Cancer* 2023. PMID 37827064 ("Table 1 Fallacy" prevalence audit).
