# Verified citations -- `agreement`

Every entry below is transcribed from the module's specification,
`research/phase3/P3-agreement.md` section 11, where each PMID was opened on PubMed and checked
against title, first author, journal, and year on 2026-08-22, and the book DOI was checked on the
publisher page. Nothing has been added here that was not verified there.

Package versions are recorded in each run's `provenance/<prefix>_session.txt`; they are software
provenance, not literature, and are deliberately not listed as citations.

## Ledger

| # | PMID or DOI | First author | Journal/publisher | Year | Verified title and role |
|---:|---|---|---|---:|---|
| 1 | PMID 843571 | Landis JR | Biometrics | 1977 | The measurement of observer agreement for categorical data - interpretation convention |
| 2 | PMID 8501467 | Byrt T | Journal of Clinical Epidemiology | 1993 | Bias, prevalence and kappa - PABAK and paradox components |
| 3 | PMID 23092060 | McHugh ML | Biochemia Medica | 2012 | Interrater reliability: the kappa statistic - clinical interpretation guidance |
| 4 | PMID 2189948 | Cicchetti DV | Journal of Clinical Epidemiology | 1990 | High agreement but low kappa: II. Resolving the paradoxes |
| 5 | PMID 10812322 | Hoehler FK | Journal of Clinical Epidemiology | 2000 | Bias and prevalence effects on kappa viewed in terms of sensitivity and specificity |
| 6 | PMID 12819342 | Kundel HL | Radiology | 2003 | Measurement of observer agreement |
| 7 | PMID 15733050 | Sim J | Physical Therapy | 2005 | The kappa statistic in reliability studies: use, interpretation, and sample size requirements |
| 8 | PMID 16324069 | Jakobsson U | Scandinavian Journal of Caring Sciences | 2005 | Statistical methods for assessing agreement for ordinal data |
| 9 | PMID 25516203 | Vanbelle S | Psychometrika | 2016 | A New Interpretation of the Weighted Kappa Coefficients |
| 10 | PMID 18839484 | Shrout PE | Psychological Bulletin | 1979 | Intraclass correlations: uses in assessing rater reliability |
| 11 | PMID 27330520 | Koo TK | Journal of Chiropractic Medicine | 2016 | A Guideline of Selecting and Reporting Intraclass Correlation Coefficients for Reliability Research |
| 12 | PMID 21514934 | Kottner J | International Journal of Nursing Studies | 2011 | Guidelines for Reporting Reliability and Agreement Studies (GRRAS) were proposed |
| 13 | PMID 2868172 | Bland JM | Lancet | 1986 | Statistical methods for assessing agreement between two methods of clinical measurement |
| 14 | PMID 10501650 | Bland JM | Statistical Methods in Medical Research | 1999 | Measuring agreement in method comparison studies |
| 15 | PMID 26110027 | Giavarina D | Biochemia Medica | 2015 | Understanding Bland Altman analysis |
| 16 | PMID 25080530 | Lash TL | International Journal of Epidemiology | 2014 | Good practices for quantitative bias analysis |
| 17 | PMID 16172102 | Fox MP | International Journal of Epidemiology | 2005 | A method to automate probabilistic sensitivity analyses of misclassified binary variables |
| 18 | PMID 9027513 | Greenland S | International Journal of Epidemiology | 1996 | Basic methods for sensitivity analysis of biases |
| 19 | PMID 871121 | Copeland KT | American Journal of Epidemiology | 1977 | Bias due to misclassification in the estimation of relative risk |
| 20 | PMID 25217446 | Gilbert R | Statistical Methods in Medical Research | 2016 | Misclassification of outcome in case-control studies: Methods for sensitivity analysis |
| 21 | PMID 25120106 | Johnson CY | Epidemiology | 2014 | Potential sensitivity of bias analysis results to incorrect assumptions of nondifferential or differential binary exposure misclassification |
| 22 | PMID 39245702 | Ma W | American Journal of Epidemiology | 2025 | Nondifferential misclassification of outcome under (near-) perfect specificity: a simulation study |
| 23 | PMID 19141660 | Fox MP | Journal of Epidemiology and Community Health | 2009 | Creating a demand for bias analysis in epidemiological research |
| 24 | DOI 10.1007/978-0-387-87959-8 | Lash TL | Springer | 2009 | Applying Quantitative Bias Analysis to Epidemiologic Data |
| 25 | PMID 32936971 | Banks JT | International Journal of Paediatric Dentistry | 2021 | Survey and electronic health record-based medication use agreement in children with cystic fibrosis: A retrospective cross-sectional study |
| 26 | PMID 33006179 | McGinnis KA | Pharmacoepidemiology and Drug Safety | 2020 | High concordance between chart review adjudication and electronic medical record data to identify prevalent and incident diabetes mellitus among persons with and without HIV |
| 27 | PMID 34741892 | Yin AL | International Journal of Medical Informatics | 2022 | Comparing automated vs. manual data collection for COVID-specific medications from electronic health records |
| 28 | PMID 36512600 | King BL | PLOS ONE | 2022 | Accuracy of the electronic health record's problem list in describing multimorbidity in patients with heart failure |
| 29 | PMID 35505933 | Pawlukiewicz AJ | Journal of the American College of Emergency Physicians Open | 2022 | Interrater agreement of the HEART score history component: A chart review study |
| 30 | PMID 36394937 | Shi J | JMIR Formative Research | 2022 | Postpartum Migraine Headache Coding in Electronic Health Records of a Large Integrated Health Care System: Validation Study |
| 31 | PMID 37693103 | Rao V | Journal of Mood and Anxiety Disorders | 2023 | Diagnosing major depressive disorder and substance use disorder using the electronic health record: A preliminary validation study |
| 32 | PMID 38355486 | Guo LL | BMC Medical Informatics and Decision Making | 2024 | Characterizing the limitations of using diagnosis codes in machine learning for healthcare |

Direct verification URLs follow the stable patterns `https://pubmed.ncbi.nlm.nih.gov/<PMID>/` and
`https://doi.org/10.1007/978-0-387-87959-8`.

## Which citation supports which behaviour

| Module behaviour | Entries |
|---|---|
| Landis-Koch interpretation bands and the caveat attached to every label | 1, 7 |
| McHugh interpretation bands | 3 |
| PABAK, prevalence index, bias index, and the paradox rule | 2, 4, 5 |
| Reporting observed agreement alongside the chance-corrected coefficient | 2, 4, 6, 7 |
| Ordered levels and weighted kappa for ordinal scales; linear primary, quadratic companion | 8, 9 |
| ICC form, model, definition, and unit as part of the estimand | 10, 11 |
| Reporting requirements for a reliability and agreement study | 12 |
| Limits of agreement, their confidence intervals, and the refusal to treat correlation as agreement | 13, 14, 15 |
| Quantitative bias analysis conduct and reporting | 16, 18, 23, 24 |
| Probabilistic bias analysis with distributions rather than point values | 17, 24 |
| Misclassification of a binary outcome and its effect on the relative risk | 19, 20, 22 |
| Why a nondifferential assumption must be stated rather than assumed harmless | 21 |
| Applied chart-review / EHR agreement studies used as reporting exemplars | 25-32 |
