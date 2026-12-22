# DA-counted-2x2

- Data: deterministic 40-row synthetic example, with TP=18, FN=2, FP=4, TN=16 at prespecified score threshold 0.5.
- Engine: `run_diagacc.R --score score --reference truth --positive-class 1 --direction higher-is-positive --cutpoint 0.5 --cutpoint-source prespecified`. Output: `tables/accuracy_primary.csv` and `tables/auc_summary.csv`.
- Expected and tolerance: sensitivity = TP/(TP+FN), specificity = TN/(TN+FP), PPV = TP/(TP+FP), and AUC = the proportion of positive-negative pairs with the positive score larger, plus half the tied proportion. All are computed directly from row counts in the runner; tolerance 1e-10.
- Source: NIST, [Positive Predictive Value](https://www.nist.gov/glossary-term/29561); Bamber D. The area above the ordinal dominance graph and the area below the receiver operating characteristic graph. *J Math Psychol*. 1975;12:387-415, Eq. 2 (pair-ranking interpretation).
- Why independent: the reference uses Boolean counts and pair enumeration in base R. It never calls the engine's diagnostic estimators or pROC.
