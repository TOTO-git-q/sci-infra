# Reporting templates -- the exact wording, and why it is fixed

Every sentence the engine drafts comes from a template in `scripts/tde_report.R`, and every number
in it comes from `provenance/<prefix>_results.json`. Nothing is retyped, and no rounded string is
ever parsed back into a table or a figure. The templates are fixed rather than free prose for three
reasons: the claim ceiling of each estimand is part of the sentence, the direction word is derived
from the estimate rather than typed by hand, and a reviewer looking for a specific phrase should
find it in the place they expect.

Source of record for the wording: `research/phase3/P3-time-dependent-exposure.md` section 9.

## Conventions that apply to every sentence

- **Confidence intervals** use a single separator throughout a document: an en dash, padded with
  spaces when a bound is negative so `-0.11 - 2.12` cannot be misread as one negative number.
- **P values** never appear as `P = 0.000`, `P = <0.001` or `P = 1.000`. Below 0.001 the sentence
  says `P < 0.001`; above 0.99 it says `P > 0.99`.
- **Direction words** are derived, never typed. The naive-versus-time-dependent label is one of
  `downward`, `upward`, `toward null`, `away from null`, `direction reversal` (the CSV and the table
  carry the label verbatim; prose renders it as a grammatical noun phrase). A direction reversal is
  flagged only when the two hazard ratios lie on opposite sides of 1.
- **Mid-sentence labels** lower only their leading letter, and only when the first word is not an
  acronym. "ICU-acquired bloodstream infection" survives intact; "In-hospital death" becomes
  "in-hospital death".
- **Unavailable branches are omitted, not apologised for.** If a route was refused, its sentence
  does not appear at all and the reason is in `qc/<prefix>_qc.md`.

---

## Methods

### Cohort and exposure clock

> We analysed {n} index stays. {n_incident} patient(s) acquired {exposure} after admission
> (incident exposure), {n_prevalent} carried it at admission and were classified as prevalent
> without any artificial time offset, and {n_never} never acquired it. There were {n_death}
> in-hospital deaths and {n_discharge} discharges alive; {n_censored} stays were administratively
> censored.

### Time-dependent cause-specific models

> Follow-up began at {origin_label} and was measured in {time_unit}. {Exposure_label} was
> represented as an irreversible time-dependent covariate that changed from unexposed to exposed at
> the recorded onset. We constructed counting-process intervals with `survival::tmerge()` and fitted
> cause-specific Cox models for {death_label} and {discharge_label}, treating the alternative
> terminal event as competing. Models adjusted for {covariate_labels} and used patient-clustered
> robust standard errors. Aalen-Johansen estimates summarized absolute state probabilities at
> {timepoint_labels}. To demonstrate the effect of exposure-time classification, we also fitted a
> deliberately naive model that treated eventual exposure as a baseline covariate in the identical
> cohort with the identical adjustment set.

The last sentence is not optional. It is what makes the signature table interpretable, and it tells
the reader before they reach Results that the naive number is a diagnostic.

### Fine-Gray sensitivity (only with `--finegray-td sensitivity`)

> As a sensitivity analysis, we fitted a weighted Fine-Gray model for the irreversible
> time-dependent exposure. Because the exposure was internal and its post-competing-event history is
> not observed, we interpret this coefficient only as a subdistribution-hazard association and not
> as an intervention effect on cumulative incidence.

### Landmark

> We repeated the analysis at landmarks {landmark_labels}. At each landmark, eligibility was
> restricted to patients who were alive, still admitted, and free of a terminal event immediately
> beforehand; exposure denoted acquisition by that landmark. The landmark at {primary} {time_unit}
> was {prespecified|data-driven}, and other landmarks were sensitivity analyses.

### Risk-set matching

> At each incident exposure time, we matched each newly exposed patient to {ratio} patient(s) who
> were alive, admitted, and unexposed immediately beforehand, using a {caliper}-SD caliper on the
> onset-risk score. Matching used covariate history available before exposure. Controls were
> censored if they subsequently became exposed, and pooled outcome models were stratified by matched
> set with patient-clustered robust standard errors.

### Multi-state excess length of stay

> We represented admission, {exposure_label}, {discharge_label}, and {death_label} in a multi-state
> model and estimated state-occupation probabilities nonparametrically. Attributable excess length
> of stay was estimated with `etm::clos()` over {los_horizon} {time_unit}; 95% confidence intervals
> used {bootstrap_n} whole-patient bootstrap resamples with seed {seed}. A naive comparison based on
> eventual exposure status was retained only as an immortal-time-biased comparator.

### Association PAF

> We estimated an association-scale time-dependent population attributable fraction by contrasting
> the observed Aalen-Johansen death risk with standardized no-exposure risk at {timepoint_labels}.
> Confidence intervals used {bootstrap_n} whole-patient bootstrap resamples. This estimand describes
> the fraction of observed in-hospital deaths statistically associated with exposure and does not
> imply preventability.

### Causal PAF (released only after the TD-17 gate)

> Under the hypothetical intervention "{intervention}" and the stated consistency,
> sequential-exchangeability, positivity, censoring, and model-adequacy assumptions, we estimated a
> causal PAF using censor-at-exposure inverse-probability weighting and weighted Aalen-Johansen
> risks.

---

## Results

### The signature contrast

> Among {n} patients with {death_events} {death_label_lower} events, the naive baseline
> classification gave an HR of {naive_hr} (95% CI {naive_ci}), whereas the time-dependent model gave
> an HR of {td_hr} (95% CI {td_ci}); this was {bias_phrase} in the naive-versus-time-dependent
> comparison. The contrast is a diagnostic of exposure-time classification and is not a formal
> estimate of causal bias.

When the two hazard ratios fall on opposite sides of 1, the middle clause is replaced verbatim by:

> the naive estimate suggested a protective association while the time-dependent estimate suggested
> a harmful association

That exact wording is asserted by the smoke test against the spec's 20-patient trap fixture.

### The competing transition

> For {discharge_label_lower}, the same cohort and adjustment set gave a naive HR of {naive_hr}
> (95% CI {naive_ci}) and a time-dependent HR of {td_hr} (95% CI {td_ci}); the
> naive-versus-time-dependent comparison was {bias_phrase}. Discharge alive is modelled as a
> competing transition rather than as noninformative censoring for {death_label_lower}.

### Absolute state probabilities

> Aalen-Johansen state-occupation probabilities were as follows: by {t} {time_unit} ({state}
> {pct}%, ...), ... These absolute summaries come from the same multi-state history as the hazard
> models and are never computed as one minus a Kaplan-Meier estimate.

### Fine-Gray sensitivity

> The Fine-Gray sensitivity yielded a subdistribution HR of {sdhr} (95% CI {ci}; {p}). This estimate
> did not replace the primary cause-specific and Aalen-Johansen results.

### Landmark

> Among patients eligible at {landmark} {time_unit}, {exposed_n} were exposed and {unexposed_n}
> remained unexposed. The adjusted cause-specific HR for {endpoint_label} was {hr} (95% CI {ci};
> {p}). Estimates across supported landmarks were {stability_summary} (time-dependent primary HR
> {td_hr}). Every landmark estimate is conditional on reaching the landmark and is not pooled with
> the admission-origin estimate.

`{stability_summary}` is derived, not typed: "based on a single supported landmark", "consistent in
direction with the time-dependent primary analysis", or "not consistent in direction across
landmarks".

### Risk-set matching

> Risk-set matching retained {matched}/{eligible} exposure onsets and {unique_controls} unique
> controls; {reuse_n} controls were reused across risk sets. The largest postmatch absolute
> standardized mean difference was {max_smd}. The matched cause-specific HR for {endpoint_label} was
> {hr} (95% CI {ci}; {p}).

### Excess length of stay

> The estimated excess length of stay associated with {exposure_label_lower} was {clos} {time_unit}
> (95% CI {ci}). The discharge-alive and death components were {clos_discharge} and {clos_death}
> {time_unit}, respectively. [The two components do not sum to the total because {n} stays were
> still under observation at the administrative horizon; neither component is clipped or rescaled to
> force agreement.] The naive eventual-exposure comparison was {naive_los_diff} {time_unit} and
> should not be interpreted as an attributable effect.

The bracketed sentence appears only when the components genuinely do not sum, which is the normal
case under administrative censoring. When the terminal cause is unavailable, the component sentence
is replaced by: *"Terminal causes were unavailable; therefore, only total excess length of stay was
estimated."*

### Association PAF

> By {t} {time_unit}, the association PAF was {paf} (95% CI {ci}); this is the estimated fraction of
> observed {death_label_lower} statistically associated with {exposure_label_lower} under the fitted
> model. The corresponding estimates were {t2}, {paf2} (95% CI {ci2}) and {t3}, {paf3} (95% CI
> {ci3}). The same claim ceiling applies at every time point.

Permitted: "statistically associated with", "the fraction of observed deaths associated with".
Forbidden on this route: "preventable", "caused", "avoided", "attributable" in a causal sense.

### Causal PAF

> Under that intervention and those assumptions, the estimated preventable fraction by {t}
> {time_unit} was {paf} (95% CI {ci}). ... This statement is conditional on the recorded causal
> assumptions and weight diagnostics.

---

## Figure legends

**Figure 1. Naive versus time-dependent exposure classification.** Cause-specific hazard ratios and
95% confidence intervals for {endpoint_labels} from models using eventual exposure as a baseline
covariate and exposure as a counting-process time-dependent covariate. Models use identical patients
and adjustment sets. The comparison diagnoses immortal-time-sensitive exposure classification; it is
not a formal causal-bias estimate.

**Figure 2. Landmark sensitivity analysis.** Adjusted cause-specific hazard ratios and 95%
confidence intervals among patients alive, admitted, and event-free at each supported landmark. The
vertical line denotes no association; the dashed reference shows the primary time-dependent Cox
estimate. Filled symbols denote prespecified landmarks and open symbols denote data-driven
sensitivities.

**Figure 3. State occupation after admission.** Aalen-Johansen probabilities of occupying
{state_labels} over {time_unit} since {origin_label}. Probabilities sum to 1 at each displayed time.
Numbers below the axis show patients remaining under observation.

**Figure 4. Time-dependent population attributable fraction.** {Association|Causal} PAF estimates
with 95% whole-patient bootstrap confidence intervals. {Claim ceiling sentence.}

Figure 1's caption lives here rather than inside the panel: `forestploter` draws an in-panel title as
a floating annotation whose top margin is not part of the plot's layout budget, so the glyph tops get
clipped at the canvas edge. A caption below the figure is where a journal wants it anyway.

---

## Table shells

| Table | Columns |
|---|---|
| **1. Cohort construction and event history** | input stays; invalid times; unresolved repeated stays; prevalent/day-0 exposure; incident exposure; never exposure; death; discharge alive; censoring; primary Cox eligible; landmark eligible; matching retained; multi-state eligible; PAF eligible |
| **2. Naive versus time-dependent exposure classification** | endpoint; exposure; N / events; naive ever-exposed HR (95% CI); time-dependent exposure HR (95% CI); naive/TD HR ratio; log-HR shift; bias direction. Footnote states the shared cohort, endpoint, adjustment set and adjustment status, and that the difference is not a formal bias estimate |
| **3. Landmark and risk-set-matched sensitivities** | design; landmark/origin; eligible N; exposed N; controls; events; adjusted HR; 95% CI; P value; maximum postmatch SMD; support note |
| **4. Multi-state excess length of stay** | horizon; total cLOS; 95% CI; discharge-alive component; death component; successful/requested bootstrap replicates; naive LOS difference; interpretation label |
| **5. PAF estimates** | estimand; time; observed death risk; standardized no-exposure risk; PAF; 95% CI; successful/requested bootstrap replicates; weight ESS; claim ceiling |

The estimand column of Table 5 is not decoration: MUST-15 requires `association` or `causal` in
every PAF row, heading, legend and sentence, so that attributable wording can never outrun the
assumptions that licence it.
