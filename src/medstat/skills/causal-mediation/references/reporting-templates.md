# Reporting templates - verbatim wording

Every sentence the engine can emit, with the slots it fills and the reason the wording is what
it is. Copy from here when you are editing a draft by hand; the engine builds the same sentences
from the run's own numbers, so a draft and this file should never disagree in structure, only in
values.

Two conventions run through all of it:

1. **Nothing is asserted that did not happen.** There is no boilerplate paragraph. If no
   interaction term was fitted, the interaction sentence says so and reports what including it
   would have given. If no weights were used, no sentence claims population representativeness.
   If the estimator was a quasi-Bayesian Monte Carlo approximation, the draft says quasi-Bayesian
   Monte Carlo, not "bootstrap" - a mismatch between a Methods sentence and the estimator that
   actually ran is one of the easiest things for a reader to check and one of the commonest
   discrepancies in this literature.
2. **`{{slot}}` names are display names**, from `--var-labels` or a readable fallback. Raw column
   names stay in the `.csv` output.

---

## Methods

### M1. Framework and estimands (always)

> Mediation was analysed in the counterfactual framework, decomposing the association of
> {{exposure}} with {{outcome}} into the total effect, the pure natural direct effect, the total
> natural indirect effect and the controlled direct effect through {{mediator}}. The mediator
> model was a {{mreg}} regression and the outcome model a {{yreg}}.

With `--em-interaction false` the estimand list becomes "the total effect, the natural direct
effect, the natural indirect effect and the controlled direct effect" - without the pure/total
prefixes, because with no interaction term the four quantities collapse to two and the prefixes
would imply a model that was not fitted.

AGReMA Item 9 asks for the effects of interest to be specified, and lists the standard names:
exposure-mediator effect, mediator-outcome effect, controlled direct effect, natural direct and
indirect effects, interventional direct and indirect effects, path-specific effects. Use those
names; do not invent new ones.

### M2. The contrast (continuous exposure only)

> Because {{exposure}} is continuous, all effects are reported for a contrast of {{a1}} versus
> {{a0}} ({{contrast_desc}}); on a ratio scale the decomposition is not invariant to the size of
> the contrast, so the contrast is stated wherever an estimate appears.

### M3. The controlled direct effect's mediator level (always)

> The controlled direct effect was evaluated with {{mediator}} fixed at {{m_cde}} (its median in
> the analysed sample).

"its mean in the analysed sample" when `--m-cde mean`; the parenthesis is dropped when an
explicit numeric value was given.

### M4. Adjustment and missing data (always)

> Both the mediator and the outcome model were adjusted for {{covariates}}.

> Analyses used the {{n_cc}} participants with complete data on every variable entering the
> models; {{n_dropped}} of {{n_total}} ({{pct}}%) were excluded for missing data.

AGReMA Item 14 asks for the missing-data method and Item 17 for the analysed N and the number
excluded. Both are here rather than left to the reader to reconstruct.

### M5. The interaction-term justification (always, in whichever direction)

AGReMA Item 14 asks for the "justification for the inclusion or exclusion of possible interaction
terms". It asks for a reason, not for a particular choice. Included:

> An exposure-mediator interaction term was included in the outcome model, so that the natural
> direct and indirect effects are identified without assuming the absence of interaction; the
> interaction term was {{significance}} (P = {{p_int}}).

Excluded:

> No exposure-mediator interaction term was included in the outcome model. A sensitivity analysis
> including the interaction term yielded an indirect effect of {{nie_int}} and a proportion
> mediated of {{pm_int}}, compared with {{nie_main}} and {{pm_main}} in the main model, and did
> not alter the conclusions.

The second version is generated from the paired fit that the engine always runs, so the numbers
in it are real. If they *do* alter the conclusions, the sensitivity table's last column says so
and the sentence should be rewritten by hand rather than left as-is.

### M6. Outcome frequency and the estimator (binary and time-to-event outcomes)

Below 10%:

> The outcome {{prevalence|event rate}} was {{p}}%, so the odds ratio approximates the risk ratio
> and the closed-form decomposition is applicable.

10-15%:

> The outcome {{kind}} was {{p}}%. Because that is at the edge of the range in which the
> closed-form decomposition's rare-outcome approximation holds, the analysis was repeated with a
> Monte-Carlo estimator that does not rely on it, and both sets of estimates are reported.

Above 15%, estimator switched (default):

> The outcome {{kind}} was {{p}}%, above the range in which the closed-form decomposition's
> rare-outcome approximation holds, so the primary estimates come from a Monte-Carlo estimator
> that does not require it.

Above 15%, closed form retained by `--force-rare`:

> The outcome {{kind}} was {{p}}%, above the range in which the closed-form decomposition's
> rare-outcome approximation holds; the closed-form estimator was retained by explicit choice and
> the estimates should be read with that approximation in mind.

### M7. Scale and inference (always)

> Effects are reported as {{scale}}s.

> Point estimates and {{level}} confidence intervals were obtained with {{estimator}}.

`{{estimator}}` is one of: "a closed-form estimator with delta-method standard errors"; "a
Monte-Carlo (imputation-based) estimator with N nonparametric bootstrap resamples"; "a
quasi-Bayesian Monte Carlo approximation with N simulations"; "a nonparametric bootstrap with N
resamples (percentile/BCa intervals)". It is read off the fitted object, never chosen by the
template.

### M8. The internal re-computation (when it ran)

> As an internal check, the identical specification was re-estimated with a second, independent
> software implementation of the same closed-form decomposition; the two agreed on every effect
> to within {{gap}}%.

Two variants exist because the comparator is chosen by configuration, not by preference - see
`troubleshooting.md`, "the second package's closed form is wrong for a continuous exposure with
an interaction term":

> As an internal check, every effect was recomputed from the fitted mediator and outcome models
> using an independent re-derivation of the same closed-form expressions; the two agreed to
> within {{gap}}%.

> As an internal check, the identical specification was re-estimated with an independent,
> simulation-based estimator that uses no closed-form expression; the two agreed on every effect
> to within {{gap}}%, the residual difference reflecting the rare-outcome approximation the
> closed form makes and the simulation-based estimator does not.

### M9. The identifiability assumptions (always)

AGReMA Item 11 asks for the causal assumptions to be specified, and notes that assumptions such
as effect modification, positivity and consistency are better expressed as written statements
than as a diagram. This is that statement. The fourth assumption is the one a systematic review
of mediation reporting found most often missing (Ebasone PV, et al. *BMC Med Res Methodol*
2025;25:41, PMID 39979870), which is why it is spelled out rather than folded into "no
unmeasured confounding".

> Identification of the natural direct and indirect effects requires four
> no-unmeasured-confounding assumptions: (i) no unmeasured confounding of the
> {{exposure}}-{{outcome}} relationship; (ii) no unmeasured confounding of the
> {{mediator}}-{{outcome}} relationship; (iii) no unmeasured confounding of the
> {{exposure}}-{{mediator}} relationship; and (iv) no {{mediator}}-{{outcome}} confounder that is
> itself affected by {{exposure}}. Assumptions (i) to (iii) were addressed by adjusting for
> {{covariates}}. Assumption (iv) cannot be verified with the available data and is assumed on
> subject-matter grounds. We further assume consistency (the observed outcome under the observed
> exposure and mediator equals the corresponding potential outcome) and positivity (every
> combination of {{exposure}} and {{mediator}} levels has non-zero probability within strata of
> the covariates). The controlled direct effect requires only assumptions (i) and (ii) - no
> unmeasured confounding of the {{exposure}}-{{outcome}} and {{mediator}}-{{outcome}}
> relationships - and is therefore reported as the more weakly identified companion to the
> natural effects.

### M10. Weighting (only when weights were declared)

Weighted-regression route:

> Survey weights ({{weight_var}}) were incorporated into both the mediator and the outcome
> regression model after rescaling to a mean of 1. Because no available implementation of
> counterfactual mediation analysis fully accommodates a stratified, clustered survey design in
> the marginalisation step, the reported direct and indirect effects should be regarded as
> weighted-regression estimates rather than fully design-consistent estimates; unweighted results
> are reported alongside them for comparison.

Unweighted-primary route:

> Sampling weights ({{weight_var}}) were available but the primary decomposition is unweighted,
> because the estimator used for the primary analysis has no weight entry point. A weighted
> comparison fitted with a weighted-regression estimator is reported alongside it, and the two
> are compared directly rather than one being presented as if it were the other.

Do not write "nationally representative" anywhere near either of these.

### M11. Multiple mediators (only with more than one)

> Each mediator was first analysed on its own; a joint model containing all mediators
> simultaneously was then fitted to obtain the joint indirect effect and joint proportion
> mediated. Mediator-specific proportions are not additive and were never summed.

### M12. The sensitivity menu and the software statement (always)

> Sensitivity analyses comprised {{list of what actually ran}}.

> Analyses were performed in R {{version}} using {{packages with versions}}; a two-sided
> {{alpha}} was considered statistically significant.

AGReMA Item 14 asks for a reference to the statistical software and package used; Item 15 asks
for sensitivity analyses to be described and the approach cited.

---

## Results

The order is fixed and follows AGReMA Item 18: the two path estimates, then the decomposition,
then - last, and optional - the proportion mediated. Item 18's own words are that the proportion
mediated may be reported "along with their 95% CIs as a descriptive summary", and that "because
there can be considerable uncertainty around the proportion mediated, especially in small
samples, keeping the focus on the indirect and direct effects of interest is recommended."

### R1. Path estimates

> {{exposure}} was associated with {{mediator}} (coefficient {{a}} ({{level}} CI ...)), and
> {{mediator}} was associated with {{outcome}} after adjustment for {{exposure}} (coefficient
> {{b}} ({{level}} CI ...)).

### R2. The decomposition

> The total effect of {{exposure}} on {{outcome}} was {{a|an}} {{scale}} of {{te}}, of which the
> {{direct_name}} (the part not explained by {{mediator}}) was {{nde}} and the {{indirect_name}}
> (the part explained by {{mediator}}) was {{nie}}.

The "(the part not explained by X)" / "(the part explained by X)" glosses are the convention in
the applied literature - for example Wada Y, et al. *BJOG* 2024;131:977-984 (PMID 37957809, DOI
10.1111/1471-0528.17718) write: "OR of total effect of conisation on PTB was 2.71, OR of natural
indirect effect (effect explained by clinical CAM) was 1.04, and OR of natural direct effect
(effect unexplained by clinical CAM) was 2.61. The proportion mediated was 5.9%." Note the order
- total, indirect, direct - and the proportion mediated as a separate closing sentence.

> The controlled direct effect, with {{mediator}} held at {{m_cde}}, was {{cde}}.

### R3. The proportion mediated - four versions, chosen by the guardrail

Normal:

> The proportion mediated was {{pm}} ({{level}} CI {{lo}} to {{hi}}).

Withheld (total effect's interval crosses the null):

> The proportion mediated is not reported for {{mediator}} because the total effect was not
> statistically distinguishable from the null; the direct and indirect effects above are the
> quantities to interpret.

Suppression (indirect and direct effects point opposite ways):

> {{mediator}} did not transmit the association but acted in the opposite direction to the direct
> effect: the indirect effect was {{nie}} while the direct effect was {{nde}}, so the direct
> effect of {{exposure}} on {{outcome}} was masked by {{mediator}}. The proportion mediated was
> {{pm}} ({{level}} CI ...), and is reported as a suppressive rather than a mediating
> contribution.

This mirrors how it is handled in print. Jie L, et al. *Ecotoxicol Environ Saf* 2025;304:119105
(PMID 41027195, DOI 10.1016/j.ecoenv.2025.119105): "The negative mediation proportion (-12.1 %)
indicated that the positive direct effect of BPF on diabetes (DE = 0.073, 95 % CI: 0.007-0.14,
P = 0.031) was masked by triglycerides." The number is not suppressed - the framing changes.

Above 100%:

> The proportion mediated was {{pm}} ({{level}} CI ...). A value beyond 100% indicates that the
> direct and indirect effects act in opposite directions or that the total effect is imprecisely
> estimated, so the indirect effect itself is the quantity to interpret.

### R4. Joint mediation (more than one mediator)

> With {{mediators}} entered jointly, the joint indirect effect was {{nie_joint}} against a total
> effect of {{te_joint}}, a joint proportion mediated of {{pm_joint}} ({{level}} CI ...). The
> joint value is estimated in a single model and is not the sum of the mediator-specific values.

The closing clause is not pedantry. Cui J, et al. *BMC Pregnancy Childbirth* 2025;25:765 (PMID
40670958, DOI 10.1186/s12884-025-07885-6) report "individual gestational complications mediated
17.7% (GDM), 11.1% (gestational hypertension), and 18.9% (preeclampsia) of the TyG-LBW
association, with a joint mediation effect of 37.5%" - the three individual values sum to 47.7%
against a joint 37.5%.

### R5. E-value

> An unmeasured confounder would need to be associated with both {{mediator}} and {{outcome}} by
> a risk ratio of at least {{ev}}, above and beyond the measured covariates, to explain away the
> indirect effect, and at least {{ev_ci}} to move its confidence limit to the null. For
> comparison, the strongest measured covariate in the outcome model, {{cov}}, had {{a|an}}
> {{scale}} of {{cov_effect}}.

The comparison with the strongest measured confounder is what turns an E-value into something a
reader can calibrate against. The confidence-limit value, not the point estimate, is the one a
reviewer reads.

---

## Limitations

Assembled from what the run actually did, in this order.

### L1. Cross-sectional temporal ordering (design is cross-sectional)

> Because the exposure, mediator, and outcome were measured at the same time point in this
> cross-sectional design, the temporal ordering required by the mediation model could not be
> empirically verified, and reverse causation cannot be excluded. The direct and indirect effects
> reported here should therefore be interpreted as associations decomposed under an assumed
> causal ordering rather than as established mechanisms; longitudinal studies are needed to
> confirm these findings.

Cross-sectional mediation is common and this module does not refuse to run it. AGReMA's own
introduction is the reason the limitation is mandatory rather than optional: "caution is
warranted in interpreting estimated effects as causal inferences because causal assumptions (ie,
there was sufficient control for mediator-outcome confounding) may be unmet, even in the context
of a randomized trial of a treatment."

### L2. Prospective outcome, concurrent mediator (time-to-event outcome)

> Although {{outcome}} was ascertained prospectively, {{exposure}} and {{mediator}} were measured
> concurrently at the baseline examination; the assumption that {{mediator}} temporally follows
> {{exposure}} therefore rests on subject-matter knowledge rather than on the study design.

This is the structure of a survey linked to a mortality file, and it is not the same situation as
L1 - the outcome really is downstream, the mediator really is not established as downstream of
the exposure.

### L3. The fourth assumption (always)

> The estimates rest on four no-unmeasured-confounding assumptions. The fourth - that no
> confounder of the {{mediator}}-{{outcome}} relationship is itself affected by {{exposure}} -
> cannot be assessed with these data, and the E-values reported above quantify how strong an
> unmeasured confounder would have to be.

The trailing clause appears only when an E-value was actually computed.

### L4. Measurement error (always)

> Measurement error in {{mediator}} would bias the decomposition in an unpredictable direction;
> the indirect effect is attenuated when the mediator is measured with error, which tends to
> understate the proportion mediated.

### L5. Weighting (when weights were declared), L6. Multiple mediators, L7. Rare-outcome override

> Because the weights enter the regression models but not the marginalisation step, the direct
> and indirect effects are weighted-regression estimates and their standard errors do not
> incorporate the stratified, clustered sampling design.

> The mediators examined here are not exhaustive and may themselves be causally ordered; the
> joint decomposition treats them as a block and does not identify path-specific effects through
> individual mediators in the presence of mediator-mediator causation.

> The outcome occurred in {{p}}% of participants, so the rare-outcome approximation used by the
> closed-form decomposition is not strictly satisfied and the ratio measures reported here should
> be read as approximations.

---

## Figure legends

### Assumed causal model (AGReMA Item 10)

> Assumed causal model. {{exposure}} is the exposure, {{mediator}} the mediator and {{outcome}}
> the outcome. Measured covariates adjusted for in both models: {{covariates}}. Solid arrows are
> the relationships the decomposition assumes; the dashed arrow marks the exposure-mediator
> interaction {{included|omitted}} in the outcome model. Unmeasured confounding of any of the
> three relationships, and any mediator-outcome confounder itself affected by the exposure, would
> invalidate the natural direct and indirect effects.

Item 10 asks for a graphic representation of the assumed causal model including the exposure,
mediator, outcome and possible confounders, and for the analysis to indicate which variables were
adjusted for. The annotation in the figure is what satisfies the second half.

### Indirect-effect figure

> Indirect effect of {{exposure}} on {{outcome}} through each candidate mediator, expressed as
> {{scale}}s with {{level}} confidence intervals. Each row is a separate model containing that
> mediator alone, adjusted for {{covariates}}. The proportion mediated shown alongside each row is
> specific to that mediator and cannot be added across rows. Effects correspond to a contrast of
> {{a1}} versus {{a0}} in {{exposure}}.

### Path diagram

> Path diagram: {{exposure}} -> {{mediator}} -> {{outcome}}. a, exposure-mediator coefficient; b,
> mediator-outcome coefficient adjusted for the exposure; c', exposure-outcome coefficient
> adjusted for the mediator.

A path diagram is the figure most readers of this literature expect, and the abbreviation gloss
in the legend is the convention (Wen Q, et al. *BMC Public Health* 2024;24:2412, PMID 39232706,
DOI 10.1186/s12889-024-19898-5, label their figure "Mediational models" with the abbreviations
spelled out in the legend). It does not replace the causal diagram: a path diagram shows fitted
coefficients, a causal diagram shows assumptions, and AGReMA Item 10 asks for the second.

---

## Supplementary: the traditional decomposition

> For comparability with the earlier literature, the traditional causal-steps decomposition and
> the Sobel test are reported in Supplementary Table S{{n}}. These approaches are valid under
> restricted conditions - linear models without exposure-mediator interaction - whereas the
> counterfactual-based estimates reported in the main analysis remain valid under general
> (including non-linear) model specifications and make the required causal assumptions explicit.

The characterisation is AGReMA's own: "Earlier approaches to mediation analyses, including the
causal steps of Baron and Kenny or the product and difference-of-coefficients framework, are
valid under restricted conditions (linear models without interactions). In contrast, causal
mediation analyses based on the counterfactual-based framework can be valid under general
conditions (arbitrary linear and nonlinear models) and explicitly outline the causal assumptions
that are required for making causal inferences."

The default within the legacy branch is the bootstrap interval for the coefficient product, with
the Sobel statistic beside it. That is deliberate: it satisfies a collaborator who expects the
traditional vocabulary while following the methodological advice - including from Chinese-language
methodological reviews that ask authors to stop using the causal-steps procedure - to test the
product directly rather than chain three significance decisions.
