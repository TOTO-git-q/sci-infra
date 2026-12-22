# Citations used by this module

All PMIDs/DOIs are transcribed VERBATIM from `research/phase2/P2-its-analysis.md` sec 0.5, which
PubMed-verified every one against `get_article_metadata` (title/author/journal/pages). This
module adds no citation of its own. Where a citation appears in generated prose (QC messages,
draft text), it cites exactly one of the rows below.

## Methods (the report's own primary sources)

| # | Citation | PMID | DOI | Used for |
|---|---|---|---|---|
| M1 | Bernal JL, Cummins S, Gasparrini A. Interrupted time series regression for the evaluation of public health interventions: a tutorial. *Int J Epidemiol* 2017;46(1):348-355 | 27283160 | 10.1093/ije/dyw098 | The model skeleton (`time`/`level`/`slope`), the continuous-vs-count branch, offset handling, autocorrelation assessment, and the Fourier-term seasonality worked example |
| M2 | Lopez Bernal J, Soumerai S, Gasparrini A. A methodological framework for model selection in interrupted time series studies. *J Clin Epidemiol* 2018;103:82-91 | 29885427 | 10.1016/j.jclinepi.2018.05.026 | Impact-model a priori specification (IT-06); "testing multiple models increases the risk of false positives" (single-series design note, lag/washout sensitivity framing) |
| M3 | Lopez Bernal J, Cummins S, Gasparrini A. The use of controls in interrupted time series studies of public health interventions. *Int J Epidemiol* 2018;47(6):2082-2093 | 29982445 | 10.1093/ije/dyy135 | Single-series limitation sentence (uncontrolled ITS cannot exclude co-intervention confounding) |
| M6 | Penfold RB, Zhang F. Use of interrupted time series analysis in evaluating health care quality improvements. *Acad Pediatr* 2013;13(6 Suppl):S38-44 | 24268083 | 10.1016/j.acap.2013.08.002 | IT-03's "8 pre / 8 post" minimum-data-point rule |
| M7 | Zhang F, Wagner AK, Soumerai SB, Ross-Degnan D. Methods for estimating confidence intervals in interrupted time series analyses of health interventions. *J Clin Epidemiol* 2009;62(2):143-8 | 19010644 | 10.1016/j.jclinepi.2008.08.007 | `--rel-ci delta|bootstrap` (default delta, per this paper's own "produced similar results" finding) |
| M8 | Zhang F, Wagner AK, Ross-Degnan D. Simulation-based power calculation for designing interrupted time series analyses of health policy interventions. *J Clin Epidemiol* 2011;64(11):1252-61 | 21640554 | 10.1016/j.jclinepi.2011.02.007 | IT-04's pre/post balance rule |
| M11 | Ramsay CR, Matowe L, Grilli R, Grimshaw JM, Thomas RE. Interrupted time series designs in health technology assessment. *Int J Technol Assess Health Care* 2003;19(4):613-23 | 15095767 | 10.1017/s0266462303000576 | Empirical evidence that short/underpowered ITS analyses commonly lose significance on reanalysis |
| M12 | Hudson J, Fielding S, Ramsay CR. Methodology and reporting characteristics of studies using interrupted time series design in healthcare. *BMC Med Res Methodol* 2019;19(1):137 | 31272382 | 10.1186/s12874-019-0777-x | The `level+slope` default impact model (level 70%, slope 84% reported); MUST-03's "report all three effects" |
| M13 | Turner SL, Karahalios A, Forbes AB, et al. Design characteristics and statistical methods used in interrupted time series studies. *J Clin Epidemiol* 2020;122:1-11 | 32109503 | 10.1016/j.jclinepi.2020.02.006 | MUST-10's "always report the estimated autocorrelation coefficient" (only 1% of published series did) |
| M14 | Turner SL, Karahalios A, Forbes AB, et al. Creating effective interrupted time series graphs: Review and recommendations. *Res Synth Methods* 2021;12(1):106-117 | 32657532 | 10.1002/jrsm.1435 | The Figure 1 grammar (MUST-12): unjoined points, dashed counterfactual only in the post-period, labelled interruption line, widening CI band |
| M15 | Turner SL, Karahalios A, Forbes AB, Taljaard M, Grimshaw JM, McKenzie JE. Comparison of six statistical methods for interrupted time series studies. *BMC Med Res Methodol* 2021;21(1):134 | 34174809 | 10.1186/s12874-021-01306-w | IT-10 (method-choice disagreement changes 4-25% of significance calls; report both, never one) |
| M16 | Turner SL, Forbes AB, Karahalios A, Taljaard M, McKenzie JE. Evaluation of statistical methods used in the analysis of interrupted time series studies: a simulation study. *BMC Med Res Methodol* 2021;21(1):181 | 34454418 | 10.1186/s12874-021-01364-0 | IT-07/IT-08 (DW unreliable, low power under n<24); the OLS-preferred-under-12-points note in IT-03 |
| M18 | Schaffer AL, Dobbins TA, Pearson SA. Interrupted time series analysis using ARIMA models. *BMC Med Res Methodol* 2021;21(1):58 | 33752604 | 10.1186/s12874-021-01235-8 | IT-14's ARIMA pointer (this module never auto-switches engines) |
| M19 | Bhaskaran K, Gasparrini A, Hajat S, Smeeth L, Armstrong B. Time series regression studies in environmental epidemiology. *Int J Epidemiol* 2013;42(4):1187-95 | 23760528 | 10.1093/ije/dyt092 | Overdispersion scaling and seasonality method choice (Bernal 2017's own cross-reference) |

## Applied papers (reporting-template sources)

| # | Citation | PMID | DOI | Used for |
|---|---|---|---|---|
| A1 | Zhang HY, Ramlogan RR, Talarico R, Grammatopoulos G, Papp S, McIsaac DI. A quasi-experimental evaluation ... interrupted time series analysis. *Can J Anaesth* 2024;71(6):751-760 | 38409524 | 10.1007/s12630-024-02702-8 | The "immediate (level) change, trend (slope), and total counterfactual differences" three-part reporting convention (MUST-03) |
| A2 | MacDonald T, Dorcely O, Ewusie JE, Darling EK, Moll S, Mbuagbaw L. The effect of a new maternity unit on maternal outcomes in rural Haiti. *BMC Pregnancy Childbirth* 2021;21(1):601 | 34481461 | 10.1186/s12884-021-04062-3 | The beta/95% CI/P three-part sentence structure for pre-trend/level/slope in Results |

## Not used, on purpose

The spec's own sec 0.2 quotes Lopez Bernal, Soumerai & Gasparrini 2018 (PMID 29885427, same as M2)
on the risk of testing multiple models; the spec's sec 7 explicitly declines to cite an
unverified "EPOC requires >=3 pre/post points" rule because no primary source was located --
this module follows that same restraint and does not print that rule anywhere.
