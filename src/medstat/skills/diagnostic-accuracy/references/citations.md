# Citations

Every citation below comes from `research/phase2/P2-diagnostic-accuracy.md` (the build spec for
this module), which PubMed-verified each PMID's title/authors/journal before use. No citation on
this page was added independently of that spec. DOIs are included where the spec gives one.

## Guidelines and reporting standards

| Ref | Citation | PMID | Role in this module |
|---|---|---|---|
| G1 | Bossuyt PM, Reitsma JB, Bruns DE, et al. STARD 2015: an updated list of essential items for reporting diagnostic accuracy studies. *BMJ* 2015;351:h5527. | 26511519 | Source of the 30-item checklist (`references/stard-2015-checklist.md`), transcribed verbatim from BMJ Table 1. Item 24 ("estimates of diagnostic accuracy and their precision") is why this module always reports a CI, not just a point estimate. |
| G2 | Cohen JF, Korevaar DA, Altman DG, et al. STARD 2015 guidelines for reporting diagnostic accuracy studies: explanation and elaboration. *BMJ Open* 2016;6(11):e012799. | 28137831 | Companion explanation-and-elaboration document for the STARD items. |
| G3 | Whiting PF, Rutjes AWS, Westwood ME, et al. QUADAS-2: a revised tool for the quality assessment of diagnostic accuracy studies. *Ann Intern Med* 2011;155(8):529-36. | 22007046 | Out-of-scope marker: QUADAS-2 evaluates someone else's study in a systematic review, not this study's own analysis; not implemented here. |
| G4 | Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement. *BMJ* 2024;385:e078378. | 38626948 | Out-of-scope marker for calibration/prediction-model reporting; that reporting standard belongs to `cpm-pipeline`, not this module. |
| G5 | Bossuyt PM, Irwig L, Craig J, Glasziou P. Comparative accuracy: assessing new tests against existing diagnostic pathways. *BMJ* 2006;332(7549):1089-92. | 16675820 | Basis for the "clinical role of the index test" placeholder in the Methods draft; comparative-accuracy study design is out of scope for this module's analysis layer. |

## Methodology

| Ref | Citation | PMID | Role in this module |
|---|---|---|---|
| M1 | Youden WJ. Index for rating diagnostic tests. *Cancer* 1950;3(1):32-5. | 15405679 | Original definition of J = sensitivity + specificity - 1 (value range [0,1]). This module always computes J with this formula directly; it never reads `pROC::coords(..., ret="youden")`, whose return value is sensitivity+specificity on a 1-2 scale, not J. |
| M2 | Hanley JA, McNeil BJ. The meaning and use of the area under a ROC curve. *Radiology* 1982;143(1):29-36. | 7063747 | AUC = P(a randomly chosen diseased subject is ranked higher than a randomly chosen non-diseased subject); basis for the AUC == Mann-Whitney-U/(n1*n0) equivalence this module's smoke test checks directly. |
| M3 | DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach. *Biometrics* 1988;44(3):837-45. | 3203132 | The DeLong method this module uses for every AUC confidence interval and every paired AUC comparison (`pROC::ci.auc`/`pROC::roc.test`, `method="delong"`). |
| M4 | McClish DK. Analyzing a portion of the ROC curve. *Med Decis Making* 1989;9(3):190-5. | 2668680 | Source of the partial-AUC standardisation formula this module's engine reproduces exactly (`0.5*(1 + (pAUC - min)/(max - min))`). |
| M5 | Simel DL, Samsa GP, Matchar DB. Likelihood ratios with confidence: sample size estimation for diagnostic test studies. *J Clin Epidemiol* 1991;44(8):763-70. | 1941027 | Source of the log-normal confidence interval formula this module uses for LR+ and LR- (the four-term reciprocal form under the square root; a superficially similar but wrong formula understates the CI width by roughly half). |
| M6 | Altman DG, Bland JM. Diagnostic tests 1: Sensitivity and specificity. *BMJ* 1994;308(6943):1552. | 8019315 | Definitional basis for sensitivity/specificity and their denominators. |
| M7 | Altman DG, Bland JM. Diagnostic tests 2: Predictive values. *BMJ* 1994;309(6947):102. | 8038641 | Basis for PPV/NPV's dependence on disease prevalence; this module's predictive-value-by-prevalence table exists because of this dependence. |
| M8 | Hawass NE. Comparing the sensitivities and specificities of two diagnostic procedures performed on the same group of patients. *Br J Radiol* 1997;70(832):360-6. | 9166071 | Basis for requiring a paired method when comparing two index tests' Se/Sp in the same participants (this module's DeLong comparison is AUC-level, not Se/Sp-level, but the paired-vs-unpaired principle is the same). |
| M9 | Newcombe RG. Two-sided confidence intervals for the single proportion: comparison of seven methods. *Stat Med* 1998;17(8):857-72. | 9595616 | Basis for choosing Clopper-Pearson (exact/tail-area) as this module's default CI method for Se/Sp/PPV/NPV/accuracy, with Wilson (score method) as the one opt-in alternative (`--ci-method wilson`); both are on this paper's recommended list. |
| M10 | Deeks JJ, Altman DG. Diagnostic tests 4: likelihood ratios. *BMJ* 2004;329(7458):168-9. | 15258077 | Basis for the clinical interpretation of likelihood ratios. |
| M11 | Robin X, Turck N, Hainard A, et al. pROC: an open-source package for R and S+ to analyze and compare ROC curves. *BMC Bioinformatics* 2011;12:77. | 21414208 | The `pROC` package this module's engine is built on for ROC/AUC/DeLong/partial-AUC. Its own text states DeLong's method "cannot handle pAUC or smoothed ROC curves" - the reason this module always routes partial-AUC inference through bootstrap instead. |
| M12 | Obuchowski NA. Multireader, multimodality ROC curve studies: hypothesis testing and sample size estimation using an ANOVA approach with dependent observations. *Acad Radiol* 1995;2 Suppl 1:S22-9. | 9419702 | Basis for excluding MRMC (multi-reader, multi-modality) designs from this module's scope: MRMC needs a variance decomposition with both reader and case random effects, which this module's fixed-reader DeLong test does not provide. |

## Cut-off (cutpoint) bias

| Ref | Citation | PMID | Role in this module |
|---|---|---|---|
| C1 | Royston P, Altman DG, Sauerbrei W. Dichotomizing continuous predictors in multiple regression: a bad idea. *Stat Med* 2006;25(1):127-41. | 16217841 | Cited only for its general statement that a data-derived "optimal" cutpoint leads to serious bias - this paper's own subject is dichotomising a continuous predictor inside a regression model, not ROC cut-off selection, so its power-loss/residual-confounding conclusions are never attached to this module's diagnostic-accuracy context. Appears in the mandatory caveat sentence (`da.caveat.datadriven_cutpoint`) whenever a Youden/closest-to-(0,1) cut-off is used. |
| C2 | Leeflang MMG, Moons KGM, Reitsma JB, Zwinderman AH. Bias in sensitivity and specificity caused by data-driven selection of optimal cutoff values: mechanisms, magnitude, and solutions. *Clin Chem* 2008;54(4):729-37. | 18258670 | The direct source for this module's central methodological rule: data-driven cut-off selection yields optimistically biased Se/Sp estimates, worse in small studies. Drives DA-12 (mandatory bootstrap cut-off CI + internal validation whenever a data-driven cut-off is used) and DA-17 (small-sample warning). |
| C3 | Perkins NJ, Schisterman EF. The inconsistency of "optimal" cutpoints obtained using two criteria based on the ROC curve. *Am J Epidemiol* 2006;163(7):670-5. | 16410346 | Basis for always computing both the Youden and closest-to-(0,1) criteria and flagging (DA-10) when they select different cut-offs, rather than presenting one criterion's result as if it were the only reasonable choice. |

## Out-of-scope / adjacent

| Ref | Citation | PMID | Role in this module |
|---|---|---|---|
| O1 | Reitsma JB, Glas AS, Rutjes AWS, et al. Bivariate analysis of sensitivity and specificity produces informative summary measures in diagnostic reviews. *J Clin Epidemiol* 2005;58(10):982-90. | 16168343 | Out-of-scope marker: diagnostic-test-accuracy meta-analysis (studies-as-rows input) is a different statistical object from this module's per-subject analysis; belongs to a future `dta-meta` module. |
| O2 | Leeflang MMG, Rutjes AWS, Reitsma JB, Hooft L, Bossuyt PMM. Variation of a test's sensitivity and specificity with disease prevalence. *CMAJ* 2013;185(11):E537-44. | 23798453 | Empirical evidence that sensitivity and specificity themselves (not just PPV/NPV) can vary with prevalence, via mechanisms such as spectrum of disease. Basis for this module's DA-20 rule and for NEVER claiming that Se/Sp are fixed, transportable test properties. |
| O3 | Mallett S, Halligan S, Thompson M, Collins GS, Altman DG. Interpreting diagnostic accuracy studies for patient care. *BMJ* 2012;345:e3999. | 22750423 | General interpretive framing for diagnostic-accuracy results in a clinical-care context. |

## Applied style exemplars (used only to derive reporting conventions, not as method citations)

| Ref | Citation | PMID | Role in this module |
|---|---|---|---|
| A1 | Foti G, et al. Diagnostic Accuracy of Dual-Energy CT for Bone Stress Injury of the Lower Limb. *Radiology* 2024;313(2):e232415. | 39530898 | Source of the "percentage + numerator/denominator + 95% CI" sentence pattern this module's Results template follows. |
| A2 | Li L, et al. Using Artificial Intelligence to Detect COVID-19 and Community-acquired Pneumonia Based on Pulmonary CT. *Radiology* 2020;296(2):E65-E71. | 32191588 | Second exemplar of the same "percentage + numerator/denominator + 95% CI" pattern. |
| A3 | Wildman-Tobriner B, et al. Using Artificial Intelligence to Revise ACR TI-RADS Risk Stratification of Thyroid Nodules: Diagnostic Accuracy and Utility. *Radiology* 2019;292(1):112-119. | 31112088 | Exemplar of a direct two-test specificity comparison reported with numerator/denominator and a P value. |
| A4 | Eijkelenkamp K, et al. Diagnostic Accuracy of Salivary Metanephrines in Pheochromocytomas and Paragangliomas. *Clin Chem* 2021;67(8):1090-1097. | 34096581 | Contrast case: an accepted publication that reports Se/Sp with no confidence interval at all. This module deliberately does not follow that convention (STARD 2015 item 24 requires precision to be reported), and the spec records this as a real, documented split in field convention, not a strawman. |

## A note on what this module does not claim

Section 3.5 of the build spec attempted to reproduce Robin et al. 2011's own published numbers
using the `aSAH` dataset bundled with `pROC`. The reproduction does not match exactly (the
CRAN-distributed `aSAH` has 113 rows; the original paper's text says 141 patients were collected),
though the direction and rough magnitude of every reproduced quantity agree closely (e.g. a
specificity interval of 88.89-98.61 in this module's own run against the paper's reported
89.0-98.9). **This module never claims to reproduce the pROC paper's own published numbers** -
its own regression-tested numeric anchors (in `tests/run_smoke_test.R`) are self-contained
cross-checks (AUC == hand Mann-Whitney, a hand-derived DeLong Z against `pROC::roc.test()`, three
independent Clopper-Pearson computations agreeing to `0.000e+00`, and an `epiR::epi.tests()`
cross-check when that package is installed), not a claim of matching any external publication's
exact figures.
