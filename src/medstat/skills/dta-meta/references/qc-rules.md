# dta-meta QC rules (DM-01..DM-10)

Written to `qc/<prefix>_qc.{csv,md}` on every run. The text of record is `scripts/dtameta_qc.R`
(`DM_QC_RULES`); this file mirrors it.

| Rule | Severity | Trigger | Action | Source |
|---|---|---|---|---|
| DM-01 | blocking | fewer than 4 studies; `--force` runs and records a warning; fewer than 3 is refused even with `--force` | pool sensitivity and specificity separately in `meta-engine`, or force and call the result exploratory | WP-N12 spec; Cochrane Handbook for DTA Reviews ch. 10; Reitsma 2005 |
| DM-02 | warning | abs(Spearman rho) > 0.6, logit sensitivity vs logit false-positive rate; positive rho = threshold pattern, strongly negative rho = check the extraction | SROC curve is the primary summary; summary point secondary | WP-N12 spec; Deville et al. 2002 BMC Med Res Methodol 2:9 |
| DM-03 | warning | any zero cell | 0.5 added to the four cells of that study for the display only; glmer fit exact; mada adds 0.5 internally | Chu and Cole 2006 J Clin Epidemiol 59:1331 |
| DM-04 | warning | `--covariate` with fewer than 10 studies or a group with fewer than 3 | describe as hypothesis-generating | Cochrane Handbook ch. 10; Higgins and Thompson 2004 Stat Med 23:1663 |
| DM-05 | warning | primary and cross-check engines differ by more than 0.05 on pooled logit sensitivity or specificity | report both, say which is primary; glmer is the exact likelihood | WP-N12 spec |
| DM-06 | warning | non-convergence, singular fit, or abs(correlation) > 0.99 | prediction region and curve unreliable; simplify the model only with a statistician | lme4 documentation (isSingular) |
| DM-07 | info | always | state that I-squared is not used; report variance components and prediction region | Zhou and Dendukuri 2014 Stat Med 33 |
| DM-08 | warning | duplicated study names (made unique with a suffix); covariate without a label | unique names; pass `--labels` | suite convention |
| DM-09 | warning | covariate missing for some studies (dropped from the meta-regression only) | the Methods states the count | suite convention |
| DM-10 | info / warning | curve drawn over the observed FPR range only, no AUC; warning when the curve cannot be drawn (a variance at zero) | report the summary point with its regions | Harbord 2007 Biostatistics 8:239 |
