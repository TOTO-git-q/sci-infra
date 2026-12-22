# Reporting templates

Verbatim sentence shapes the engine produces (`scripts/lc_report.R`'s `lc.*` templates, registered
in `report_engine.R`), plus the literature phrasings they are modelled on (all PMID-verified in
`research/phase2/P2-latent-class.md`). Numbers below are illustrative; the engine fills real ones
from the fitted model. Regenerate the draft rather than hand-editing a number.

## Methods

**Model identification (first mention; QC rule LC-12 enforces this shape):**

> A latent class growth analysis (LCGA; a group-based trajectory model with no within-class
> random effects) was fitted to MMSE over age for 150 subjects (492 observations).

or, cross-sectional:

> A latent class analysis (LCA) was fitted to 5 indicators (binary) on an analytic sample of
> n=300 (missing-data strategy: complete_case).

Nguena Nguefack 2020 (PMID 33154677) is why this three-piece shape (full name + abbreviation +
random-effects setting) is mandatory at first mention:

> "are used inconsistently and often interchangeably in the available scientific literature"

**Entropy (`lc.entropy.report`, always present):**

> Relative entropy for the 3-class solution was 0.807, indicating clear separation between
> classes; entropy was used to describe classification uncertainty and not as a criterion for
> selecting the number of classes.

**Entropy below the 0.80 one-step/three-step equivalence threshold (`lc.entropy.low`):**

> Relative entropy was 0.659, below the 0.80 threshold at which one- and three-step estimates are
> expected to agree; class-membership uncertainty was propagated using a three-step approach with
> pseudo-class draws (Rubin-combined).

With `--step three_step_modal`, the final clause instead says classification uncertainty was **not**
propagated in the primary modal estimates and names the pseudo-class-draw and posterior-weighted
sensitivity estimates. With `--step one_step`, it says that the implemented estimator is pseudo-class
draws and that a one-step model was not fitted.

Herle 2020 (PMID 32140937) is the source of the 0.80 line:

> "unless the classes are well separated, e.g. entropy > 0.8"

**Classification adequacy (`lc.appa.report`, always present):**

> Average posterior probabilities of assignment ranged from 0.780 to 0.965 across classes (all
> >= 0.70), and odds of correct classification ranged from 17.85 to 23.90.

The 0.70 APPA / 5.0 OCC thresholds are Lennon 2018's (PMID 29982203), the field's only place both
are written down together:

> "APPA: average of maximum probabilities should be greater than 70% for all classes."
> "OCC values greater than 5.0."

**Survey weighting (`lc.methods.weights`, only when a complex survey design was declared; QC rule
LC-08 requires this sentence in the draft or blocks it):**

> Latent LCA models were estimated on the unweighted analytic sample (n = 300), because no
> maximum-likelihood implementation available in R accepts non-integer survey weights for finite
> mixture models. Class prevalences are therefore reported both unweighted and as survey-weighted
> proportions of the modal class assignment. All subsequent associations between class membership
> and outcome were estimated using survey-weighted models accounting for the complex survey
> design (strata strata, PSU psu, weight wt), with 4 degrees of freedom.

Real precedent for this exact route -- unweighted fitting, weighted third-arm inference -- is
Smagula 2022 (PMID 36044201, *JAMA Psychiatry*, NHANES 2011-2014 accelerometer LPA):

> "The actual clustering sample size was 1800"
> "Covariate-adjusted sample-weighted regressions assessed associations of subgroup membership
> with..."

**BLRT (when requested and computed):**

> A bootstrap likelihood ratio test (BLRT, 100 bootstrap samples) was used as a supplementary
> class-count criterion; naive chi-square-based p-values for this comparison are NOT reported,
> because the boundary-parameter likelihood ratio is not chi-square distributed (P2 sec 4.3).

For poLCA, the table records attempted, converged, and non-converged bootstrap replicates. The
BLRT P value uses converged replicates only; when none converges, it is withheld. The floor label
uses the number of converged replicates.

**BLRT skipped on cost grounds (poLCA path; automatic when n*k_max exceeds the 3000 auto-run
threshold and `--blrt` was left at its `auto` default):**

> BLRT was not computed for the LCA solution (computational cost scales roughly linearly with k
> for poLCA's parametric bootstrap, P2 sec 4.4; n*k_max = 12000 exceeds the 3000 auto-run
> threshold). k selection relied on BIC/aBIC, minimum class size, and interpretability instead.

**Trajectory multistart / reproducibility:**

> Models were fitted for k=1 to k=4 classes across 4 random-effects structure(s) (fixed,
> intercept, slope, quadratic), each with lcmm::gridsearch() (rep=50, maxiter=30) plus 10
> additional independent random starts (MUST-4). The 3-class solution was selected (...). Best-
> solution reproducibility across independent starts was 84%.

## Results

**Class sizes (always present; note the required double-number phrasing when LC-03 triggers):**

> Class sizes (modal assignment) were Class 1: 69.0%; Class 2: 31.0% (n=207/93).

If `|pct_modal - pct_model| > 5` percentage points for any class (LC-03):

> Modal-assignment and model-estimated class prevalences diverged by more than 5 percentage
> points for class(es) 3; both figures are reported in tables/*_class_adequacy.csv.

**Class-to-outcome association:**

> Associations between class membership and outcome used a three-step approach with pseudo-class
> draws (D=20 draws, Rubin-combined), with modal-assignment, posterior-probability-weighted
> estimates reported alongside for comparison; the reference category was Class 1 (69.0% of the
> analytic sample, n=207).
>
> Compared with Class 1, Class 2 had a higher odds ratio (1.74 [1.23-2.46]; P = 0.002).

The estimator sentence follows `--step`: `three_step_modal` names modal assignment and does not
claim propagation of classification uncertainty; `one_step` explicitly identifies the pseudo-class
draws fallback. Survey-weighted class-to-outcome intervals and P values use the survey design degrees
of freedom; all intervals use the requested `--alpha` and display that confidence level.

The reference-class disclosure (label, %, n) is not optional -- a reader cannot judge "OR = 0.04
vs. Class 1" without knowing whether Class 1 has 341 people or 23. The numeric estimate + CI + P
line is not optional either -- a Results paragraph that names an estimator but never states the
estimate is not reporting a result (HARNESS rule 2). The posterior-probability-weighted arm shown
here is a true classification-uncertainty-weighted estimator (case weights = posterior
probability, distinct from any survey weighting); when a complex survey design is also declared, a
SEPARATELY labelled survey-weighted arm is added, never merged into this one.

## by-class Table 1 footnote (block A/block B split, sec 9.2, QC rule LC-09)

> Block A: class-defining indicators (entered the measurement model). Between-class differences
> here are constructive by design, not a finding (Sinha 2021, PMID 33165028); no P-value is
> reported. Rows are ranked by between-class divergence, the basis for class naming.
> Block B: external characteristics (not part of the measurement model). Normal descriptive
> comparison across classes.

Sinha 2021's exact words behind the P-value ban on block A:

> "there is a circularity when doing so based on indicators used to fit the model"
> "Finding that the classes differ on most variables is, therefore, uninformative."

## Class naming (sec 9.4, QC rule LC-10)

Three legitimate styles, each with a real published precedent:

| Style | Precedent | Example |
|---|---|---|
| "Start -> end" (trajectory) | Lennon 2018, PMID 29982203 (BMI, 5 classes) | `stable normal weight`, `rapid early obesity` |
| "Level + shape" (cross-sectional, slash-joined) | Smagula 2022, PMID 36044201 (activity, 4 classes) | `earlier rising/robust`, `shorter active period/very weak` |
| Mechanism-based | Calfee 2014, PMID 24853585 (ARDS, 2 classes) -- only with independent biomarker evidence NOT in the measurement model | `hyperinflammatory` |

**Banned words** (any of these in a proposed label is rejected by `check_label_value_judgment()`):
`good`, `poor`, `bad`, `healthy`, `unhealthy`, `favourable`/`favorable`, `unfavourable`/
`unfavorable`, `at-risk`, `best`, `worst`, `normal`, `abnormal`, `ideal`, `optimal`, `suboptimal`.

**Label consistency is mandatory**: Lennon 2018 -- a widely-cited BMJ Open methods paper -- itself
wrote "rapid early obesity" in the text and "Rapid increase to obese" in a table header for the
SAME class. QC rule LC-10 exists specifically to catch this; use the label from
`provenance/class_labels.json` verbatim everywhere.

## Banned sentence shapes (wording scan, cannot be turned off)

- **LC-04**: "we selected the k-class solution because it had the highest entropy" / "entropy
  indicates good model fit" -- entropy describes classification uncertainty, never model fit or
  the basis for choosing k (Sinha 2021: "the absolute values of entropy should not be used as a
  metric"; this module's own experiment found the highest-entropy covariance structure had the
  WORST classification accuracy against a known grouping, P2 sec 3.3).
- **LC-06**: a standalone chi-square p-value for the class-count test (`1-pchisq(2*deltaLL, df)`)
  -- report the bootstrap LRT p-value instead (or alongside, for contrast, but never as the sole
  figure).
- **LC-09**: "the classes differed significantly in {class-defining indicator}" -- block A never
  carries a P-value.
