# AGReMA - what the guideline asks for, and where this module's output answers it

**AGReMA**: Lee H, Cashin AG, Lamb SE, Hopewell S, Vansteelandt S, VanderWeele TJ, MacKinnon DP,
et al. *A Guideline for Reporting Mediation Analyses of Randomized Trials and Observational
Studies: The AGReMA Statement.* **JAMA 2021;326(11):1045-1056.** PMID 34546296,
DOI [10.1001/jama.2021.14075](https://doi.org/10.1001/jama.2021.14075). EQUATOR-registered.

It has two forms: a **25-item long form** for papers whose primary focus is the mediation
analysis, and a **9-item short form (AGReMA-SF)** for papers where the mediation analysis sits
inside a larger trial or observational report. The nine short-form items are objectives, effects
of interest, causal assumptions, measurement, statistical methods, participants, outcomes and
estimates, limitations, and interpretation.

**The short form is this module's default**, because in the literature this module serves the
mediation analysis is almost always a secondary analysis - it appears after the main association
tables, often as a single sentence in the abstract. Use `--agrema full` when the mediation
analysis *is* the paper; AGReMA itself notes that the long form is preferable when possible,
especially when the total effect has already been published separately.

---

## The nine short-form items

| Item | What AGReMA asks | Where this module's run answers it |
|---|---|---|
| **4. Objectives** | State the mediation-specific objectives, and whether the aim is to *test* for a direct/indirect effect or to *estimate* its magnitude. | **You write this.** The module cannot infer why you are asking. Say which of "test" or "estimate" you mean - it changes how the reader reads a non-significant indirect effect. |
| **9. Effects of interest** | Specify which effects are being estimated, from the standard menu: exposure-mediator effect, mediator-outcome effect, controlled direct effect, natural direct and indirect effects, interventional direct and indirect effects, path-specific effects. | `draft/*_methods.md` first paragraph and `tables/*_effect_decomposition.md` row names. The module uses the standard names and never invents alternatives. |
| **11. Causal assumptions** | Specify the assumptions of the causal model. The guideline notes that assumptions such as effect modification, positivity and consistency are better expressed as written statements than as a diagram. | `draft/*_methods.md`, the identifiability-assumptions paragraph: all four no-unmeasured-confounding assumptions, the weaker pair the controlled direct effect needs, plus consistency and positivity. Guardrail CM-11 checks the fourth is present. |
| **12. Measurement** | Describe the exposure, mediator, outcome, confounders and moderators; how and when each was measured; measurement properties; blinding. | **Partly.** The module names the variables and their roles and states the analysis population. How and when each was measured, and with what instrument, is yours to add. |
| **14. Statistical methods** | Describe the estimation method, model building, the justification for including or excluding interaction terms, modelling assumptions, missing-data handling, and the software and package used. | `draft/*_methods.md`: estimator and inference method (named as what actually ran), the interaction justification in whichever direction, complete-case counts, and package names with versions. |
| **17. Participants** | Report the analysed sample size and the number lost or excluded for missing data. | `draft/*_methods.md` and the N/Events columns of every table. |
| **18. Outcomes and estimates** | Always report the exposure-mediator and mediator-outcome estimates. Report the direct and indirect effects with their uncertainty, and state the scale. The proportion mediated is optional and needs its interval. | `tables/*_path_coefficients.md` (Item 18's "always"), `tables/*_effect_decomposition.md` (with the scale in the footnote), `tables/*_proportion_mediated.md` (separate table, always with an interval). Guardrails CM-04 and CM-10. |
| **20. Limitations** | Discuss limitations including potential sources of bias. | `draft/*_limitations.md`, assembled from what the run actually did - design, the fourth assumption, measurement error, weighting, multiple mediators, any rare-outcome override. |
| **21. Interpretation** | Interpret the estimates given their magnitude, uncertainty, the plausibility of the causal assumptions, limitations, generalisability, and other studies. | **Partly.** `draft/*_results.md` gives magnitude and uncertainty; the substantive interpretation and the comparison with other studies are yours. |

---

## The sixteen further long-form items

Produced by `--agrema full`. Most are about the paper, not the analysis, and the checklist marks
them accordingly.

| Item | Asks for | Status |
|---|---|---|
| 1. Title | Identify in the title that mediation analysis was used. | author |
| 2. Abstract | Structured summary of the mediation objectives, methods, results, conclusions. | author |
| 3. Background and rationale | Why this mechanism: why the exposure should affect the mediator, and the mediator the outcome. | author |
| 5. Study registration | Reference the protocol or registration for the mediation analysis, or declare it exploratory. | author |
| 6. Study design and data source | The design of the original study and where its details are published. | author |
| 7. Participants | Target population, eligibility, locations, dates. | author |
| 8. Sample size | Whether a sample size calculation was done for the mediation analysis. | author |
| **10. Assumed causal model** | A graphic representation of the assumed causal model with exposure, mediator, outcome and possible confounders. | **produced**: `figures/*_dag.png`, with the adjusted set annotated. Guardrail CM-09. |
| 13. Measurement levels | If relevant, the level (individual or cluster) at which each variable was measured. | author |
| **15. Sensitivity analyses** | Describe the sensitivity analyses used to explore the causal or statistical assumptions, and cite the approach. The guideline names the mediational E-value as an example. | **produced**: `draft/*_methods.md` lists exactly what ran, with citations. |
| 16. Ethical approval | Approving committee and consent or its waiver. | author |
| **19. Sensitivity parameters** | Report the results of those sensitivity analyses. | **produced**: `tables/*_emint_sensitivity.md`, `tables/*_evalue.md`, `tables/*_mediational_evalue.md`, `tables/*_weight_sensitivity.md`, `tables/*_rare_outcome_sensitivity.md`. |
| 22. Implications | Implications for practice, policy and research. | author |
| 23. Funding | Funding sources and the sponsor's role. | author |
| 24. Conflicts of interest | Conflicts and financial disclosures. | author |
| 25. Data and code | A data and code availability statement. | author - the `provenance/` directory gives you a replayable specification and the package versions to point at. |

---

## The two AGReMA passages this module is built around

**On sensitivity analysis (Item 15):** "If sensitivity analyses (such as the mediational E-value)
are used to explore violation of such assumptions, authors should describe and cite the approach
that was used." That is the guideline naming the mediational E-value specifically, which is why
`--mediational-evalue` exists even though no available package implements it.

**On the proportion mediated (Item 18):** "Authors may choose to report the proportion mediated
(or eliminated) along with their 95% CIs as a descriptive summary of the results. Because there
can be considerable uncertainty around the proportion mediated, especially in small samples,
keeping the focus on the indirect and direct effects of interest is recommended." Optional,
needs an interval, and secondary to the effects themselves - which is exactly the order the
drafted Results use, and the reason the proportion mediated has its own table rather than a row
in the main one.

## And the one that governs the tone of everything

From AGReMA's introduction: "caution is warranted in interpreting estimated effects as causal
inferences because causal assumptions (ie, there was sufficient control for mediator-outcome
confounding) may be unmet, even in the context of a randomized trial of a treatment."

That is why guardrail CM-08 scans the drafted text for causal verbs in a cross-sectional design,
and why the standard temporal-ordering limitation is attached automatically rather than offered
as an option.

## Related reading cited by AGReMA or built on it

| Topic | Reference |
|---|---|
| AGReMA in *Nature Medicine* | Cashin AG, et al. *Nat Med* 2022;28:432-434. PMID 35145309, DOI 10.1038/s41591-021-01674-2 |
| AGReMA introduced for epidemiologists | VanderWeele TJ, et al. *Epidemiology* 2022;33(4):e16-e18. PMID 35447630, DOI 10.1097/EDE.0000000000001475 |
| The development protocol | Cashin AG, et al. *BMC Med Res Methodol* 2020;20:19. PMID 32013883, DOI 10.1186/s12874-020-0915-5 |
| Reporting gaps found in practice | Ebasone PV, et al. *BMC Med Res Methodol* 2025;25:41. PMID 39979870, DOI 10.1186/s12874-025-02498-1 |
| Mediational E-value | Smith LH, VanderWeele TJ. *Epidemiology* 2019;30(6):835-837. PMID 31348008, DOI 10.1097/EDE.0000000000001064 |
| E-value | VanderWeele TJ, Ding P. *Ann Intern Med* 2017;167(4):268-274. PMID 28693043, DOI 10.7326/M16-2607 |
| Regression-based decomposition with interaction | Valeri L, VanderWeele TJ. *Psychol Methods* 2013;18(2):137-150. PMID 23379553, DOI 10.1037/a0031034 |
| Practical guide to causal mediation | VanderWeele TJ. *Annu Rev Public Health* 2016;37:17-32. PMID 26653405, DOI 10.1146/annurev-publhealth-032315-021402 |
