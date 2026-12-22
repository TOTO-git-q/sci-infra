# agreement -- verified cases

Runner: `Rscript skills/agreement/tests/verified/run_verified.R` (runs `scripts/run_agreement.R`; reads `tables/<prefix>_effects.csv`).
Independence: every closed-form expected value is computed in the runner from textbook formulas with base R only; the engine uses `vcd::Kappa` (kappa), `irr::icc` / `psych::ICC` (ICC) and its own Bland-Altman code, none of which the runner calls.

## Case `sas_freq_skin` -- Cohen's kappa, linear and quadratic weighted kappa
- Data: SAS "SkinCondition" 4x4 table (two dermatologists; terrible/poor/marginal/clear; counts 10,4,1,0 / 5,10,12,2 / 2,4,12,5 / 0,2,6,13), printed in the SAS documentation.
- Command: `--analysis kappa --format counts --rater-cols derm1,derm2 --count-col n --scale ordinal --levels terrible,poor,marginal,clear --weights both`.
- Expected (published): simple kappa 0.3449, 95% CL 0.2030 to 0.4868. Tolerance 6e-5 (estimate), 1.8e-4 (limits) for 4-decimal rounding.
- Expected (closed form): simple, linear (Cicchetti-Allison / equal spacing) and quadratic (Fleiss-Cohen) weighted kappa and their Wald limits kappa +/- 1.96 ASE with the Fleiss, Cohen and Everitt (1969) large-sample ASE. Tolerance 1e-8 (estimate), 1e-6 (limits).
- Source: SAS Institute. Base SAS 9.4 Procedures Guide: Statistical Procedures, 2nd ed., PROC FREQ "Agreement Study" (Getting Started); formulas in SAS/STAT FREQ "Tests and Measures of Agreement". Fleiss JL, Cohen J, Everitt BS. Large sample standard errors of kappa and weighted kappa. Psychol Bull 1969;72:323-327.
- Why independent: SAS output is a different software; the closed form is written in the runner and does not call vcd.

## Case `bland_altman_1986_pefr` -- Bland-Altman bias, limits and their CIs
- Data: Bland & Altman (1986) Table 1, first Wright and first mini-Wright PEFR reading, 17 subjects; difference = Wright minus mini-Wright (`--difference a-minus-b`).
- Expected (published): mean difference -2.1 l/min (tol 0.051); 95% CI of the bias -22.0 to 17.8 (tol 0.151, the paper rounds the SE to 9.4 before multiplying).
- Expected (closed form): bias, 95% limits bias +/- 1.96 SD, t-based CI of the bias, and CI of each limit with SE = SD*sqrt(1/n + 1.96^2/(2(n-1))) (Bland & Altman 1999). Tolerance 1e-6. (The 1986 paper's limits use 2 SD and SE sqrt(3 s^2/n), so its -79.7/75.5 limits are not compared directly.)
- Source: Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. Lancet 1986;i:307-310. Bland JM, Altman DG. Measuring agreement in method comparison studies. Stat Methods Med Res 1999;8:135-160.
- Why independent: printed numbers from the paper plus formulas coded in the runner.

## Case `shrout_fleiss_1979` -- ICC(2,1) and ICC(3,1)
- Data: Shrout & Fleiss (1979) Table 2, 6 targets x 4 judges.
- Expected (published, Table 4): ICC(2,1) = .29, ICC(3,1) = .71 (tol 0.0051).
- Expected (closed form): two-way ANOVA mean squares -> ICC(2,1), ICC(3,1) and the F-based 95% interval for ICC(3,1) (Shrout & Fleiss 1979; McGraw & Wong 1996). Tolerance 1e-8 / 1e-6.
- Source: Shrout PE, Fleiss JL. Intraclass correlations: uses in assessing rater reliability. Psychol Bull 1979;86:420-428. McGraw KO, Wong SP. Psychol Methods 1996;1:30-46.
- Why independent: published values and ANOVA sums of squares coded in the runner; no irr/psych call.

Not covered here: Fleiss kappa bootstrap interval and QBA simulation (stochastic; point checks would re-run the engine's own path).
