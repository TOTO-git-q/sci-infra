# dta-meta method notes: rulings and why

## Model and parameterisation
- Parameters are logit sensitivity and logit specificity (not logit false-positive rate). The reported
  between-study correlation is therefore corr(logit sensitivity, logit specificity), which is NEGATIVE under
  a threshold effect. mada works on (logit sensitivity, logit FPR); the module flips the sign of every FPR
  coefficient and covariance so both engines return the same object. The Harbord/HSROC quantities use the
  (logit TPR, logit FPR) scale, i.e. correlation r = -rho.
- glmer formula: `cbind(y, n - y) ~ 0 + sens + spec + (0 + sens + spec | study)`, binomial logit, long format
  (one row per study and measure). Optimiser bobyqa (2e5 evaluations), Nelder-Mead on error. Wald intervals on
  the logit scale, back-transformed.
- mada: `reitsma(method = "reml", correction = 0.5, correction.control = "single")`: the 0.5 goes to the four
  cells of a study with a zero cell only.

## Engine choice (spec ruling made explicit)
- Spec: mada primary when installed, glmer always run as cross-check, glmer primary otherwise. Implemented as
  `--engine auto` (default). Added `--engine glmer|mada` to pin either; pinning glmer still cross-checks against
  mada when it is installed. Consequence: native Windows R (no mada here) and the container can differ in the
  second decimal on the same data; the Methods names the engine and the diagnostics file records the difference.
- Agreement tolerance 0.05 on pooled logit sensitivity and specificity (spec).

## Intervals
- Pooled sensitivity/specificity: logit-scale Wald with the normal quantile (mada/lme4 convention).
- Marginal prediction intervals for sensitivity and specificity: logit mean +/- z * sqrt(se^2 + tau^2).
- LR+, LR-, DOR: plug-in from the pooled sensitivity and specificity; 95% intervals are percentile intervals from
  `--nsim` (default 1000) draws from the bivariate normal sampling distribution of the two pooled logits (seeded).
  The spec allowed the delta method or simulation; simulation was chosen because the ratios are strongly skewed.
  If a plug-in estimate ever fell outside its percentile interval the interval would be widened to include it so the
  effect table stays self-consistent; in practice this does not happen.
- Confidence region: ellipse {x: (x-mu)' V^-1 (x-mu) <= chi2_2(1-alpha)} on the logit scale, mapped to ROC space.
  Prediction region: the same with V + Sigma. Neither accounts for uncertainty in Sigma (standard practice).

## HSROC equivalence (Harbord 2007)
With sigma_Y, sigma_X the between-study SDs of logit TPR and logit FPR and (mu_Y, mu_X) the pooled logits:
beta = log(sigma_X / sigma_Y); Lambda = (sigma_X/sigma_Y)^(1/2) mu_Y - (sigma_Y/sigma_X)^(1/2) mu_X;
Theta = half the sum of the same two terms; var(alpha) = 2 sigma_X sigma_Y (1 - r); var(theta) = sigma_X sigma_Y (1 + r) / 2.
The curve is logit(sens) = mu_Y + (sigma_Y/sigma_X)(logit(FPR) - mu_X), drawn only over the observed FPR range. If
either SD is below 1e-6 the slope is undefined and no curve is drawn (DM-10 warns). No AUC is reported.

## Display correction
0.5 added to all four cells of a study with any zero cell, for the forest plot, study table, per-study effect rows and
the Spearman check; per-study intervals are Wilson score intervals on the corrected counts (the spec ties the display
to the 0.5 correction, so an exact interval on raw counts was not mixed in). The glmer fit never sees the correction.

## Threshold effect
Spearman across studies, logit sensitivity vs logit FPR (display-corrected values), flag at abs(rho) > 0.6 (spec).
Ties fall back to the asymptotic P. A strongly NEGATIVE rho is not the threshold pattern; the message says to check the
extraction. If a numeric `threshold` column exists, descriptive Spearman rows of the reported threshold against each
logit are added (no flag).

## Meta-regression
One binary covariate in both equations (glmer `sens:cov + spec:cov`; mada `~ cov`). Reference level = first level in
numeric-aware sorted order. Reported: odds ratio per equation (Wald), group-specific pooled values, absolute
difference with a simulation interval, joint 2-df Wald test. Studies with a missing covariate value are dropped from
this analysis only (DM-09). Likelihood-ratio tests were not used because the mada fit is REML.

## Not done, on purpose
I-squared; Deeks funnel / publication-bias test; AUC; more than one covariate; multiple thresholds per study;
comparative accuracy; imperfect reference standards. The first three are statistical choices (DM-07, DM-10), the rest
are scope.
