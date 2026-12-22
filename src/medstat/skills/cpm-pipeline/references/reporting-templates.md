# Reporting templates (verbatim)

These are the exact sentence templates `scripts/cpm_report.R` registers with `_shared/scripts/
report_engine.R`'s `declare_template()`/`fill()` mechanism (id prefix `cpm.`), plus the
hand-written structural prose around them. Read this file when you want to know EXACTLY what
words a number will be wrapped in before you run anything, or when adapting the wording for a
specific journal.

## `cpm.methods.sample_size`

```
A minimum sample size of {{n_required}} participants ({{events_required}} events) was estimated a
priori following Riley et al. (pmsampsize, {{criterion}}), assuming a target shrinkage factor of
{{shrinkage}} and an anticipated model {{assumed_metric}} of {{assumed_value}} (source:
{{assumed_source}}). The final analytic sample comprised {{n_actual}} participants ({{events_actual}}
events).
```

Worked example (rotterdam, prognostic, 6 predictors, `--sample-size-csrsquared` omitted so the
Cox-Snell R-squared is auto-derived from a full-candidate-model fit on THIS dataset):

> A minimum sample size of 578 participants (260 events) was estimated a priori following Riley et
> al. (pmsampsize, Riley et al., minimum sample size for a multivariable prediction model),
> assuming a target shrinkage factor of 0.9 and an anticipated model Cox-Snell R-squared of 0.14
> (source: Wang 2021, PMID xxxxxxx -- NOTE: the assumed Cox-Snell R-squared (0.1400) was
> auto-estimated from a full-candidate-model fit on THIS analytic dataset -- this is circular, not
> an independent justification; supply --sample-size-csrsquared from an independent source to
> remove this caveat.). The final analytic sample comprised 2982 participants (1713 events).

Note the `assumed_source` slot is what makes this sentence honest: it always echoes
`--sample-size-source` verbatim (a required CLI argument -- if it ever prints "not recorded", the
run should not be trusted as-is; see `references/troubleshooting.md`), and whenever the
C-statistic/Cox-Snell R-squared itself was auto-derived rather than supplied via
`--sample-size-cstatistic`/`--sample-size-csrsquared`, this same slot -- and the matching footnote
in `tables/sample_size.md` -- also carry the "NOTE: ... auto-estimated ... circular ..." caveat
above, not just a console-only message.

## `cpm.results.discrimination`

```
Discrimination was assessed using {{c_kind}}. The apparent (development-set) estimate was
{{apparent_c}}; after {{boot_b}}-repetition bootstrap optimism correction ({{engine_note}}), the
corrected estimate was {{corrected_c}} (optimism {{optimism}}).
```

Followed, when applicable, by a hand-written sentence (not a registered template, since it is
conditional on `task=prognostic`): `" Uno's C-statistic (IPCW-weighted, less dependent on the
censoring distribution) was {C}."`

Worked example:

> Discrimination was assessed using Harrell's C-index. The apparent (development-set) estimate was
> 0.6809; after 1000-repetition bootstrap optimism correction (rms::validate(bw=FALSE)), the
> corrected estimate was 0.6698 (optimism 0.0111). Uno's C-statistic (IPCW-weighted, less dependent
> on the censoring distribution) was 0.658.

**Never** write the apparent number alone in a Results sentence -- `CPM-04` exists specifically to
catch a drafted sentence that mentions "apparent" without a corrected number nearby.

## `cpm.results.calibration`

```
The bootstrap-corrected calibration slope was {{slope}} (a value below 1.00 indicates predictions
that are too extreme -- too widely spread, not necessarily wrong on average -- Van Calster et al.
2019, PMID 31842878). {{citl_sentence}}
```

`citl_sentence` differs by task (this is composed in `cpm_report.R`, not itself a separate
registered template, because it needs a conditional structure `declare_template()`'s flat-slot
model does not fit well):

- **diagnostic**: `"Calibration-in-the-large (the intercept of a model regressing the outcome on
  the linear predictor as an offset, never rms::val.prob()'s own 'Intercept') was {value}."`
- **prognostic**: `"The observed/expected event ratio at {horizon} {unit} was {value} (1.00 =
  perfect agreement on average)."`

## `cpm.results.dca`

```
At the pre-specified clinically relevant threshold-probability range of {{lo}} to {{hi}} (P2/
Vickers 2019: this range must be stated in advance, not read off the curve), the model's net
benefit was {{nb_lo}} at the lower bound and {{nb_hi}} at the upper bound, compared with
{{nb_lo_all}} and {{nb_hi_all}} for a treat-all strategy and 0 for treat-none at the same
thresholds. A net benefit of {{nb_mid}} at threshold {{mid}} corresponds to identifying the
equivalent of {{tp100}} additional true positives per 100 patients at that threshold, at no
additional false-positive cost, relative to treating none.
```

The "true positives per 100 patients" phrasing is deliberate, not a paraphrase -- Vickers 2019
(PMID 31592444) states explicitly: "The unit of net benefit is true positives," and gives the
worked example "7 true positives for every 100 patients in the target population" for a net
benefit of 0.07. Never translate a net-benefit number into "% of patients who benefit" or any
other unit; it already IS a true-positive count per 100 (or per however many) patients, by the
statistic's own definition.

## Figure legends

Figure 1 (nomogram, when produced):

```
Figure 1. Nomogram for predicting {outcome} at {horizon}/{horizon}/... {unit} (nint={nint};
read-off fidelity: max absolute error {max_error} across {n} analytic-sample subjects).[ The points
axis for {predictor} is non-monotonic because that predictor entered the model as a restricted
cubic spline (or other non-monotone term); read the axis from the predictor value to the points,
not the reverse (P2 sec 8.3).]
```

The bracketed sentence is appended automatically, once per non-monotonic axis, only when at least
one exists -- never hand-delete it if it appears; it is required reading for anyone using the
figure, not an optional caveat.

Figure 2 (calibration):

```
Figure 2. Calibration plot: predicted versus observed probability, with the 45-degree line of
perfect calibration (calibration slope {slope}, intercept-equivalent {citl}).
```

Figure 3 (DCA):

```
Figure 3. Decision curve analysis: net benefit versus threshold probability, with treat-all and
treat-none reference strategies. The shaded/marked range indicates the pre-specified clinically
relevant threshold range stated in Methods.
```

## What is deliberately NOT templated

Source-of-data/participants/eligibility prose (TRIPOD+AI items 4-5) is hand-written per run from
`res$design`/`res$task`/`res$mode` rather than templated sentence-by-sentence, because it has too
many independently-optional clauses (development vs. validation vs. both; cohort vs. case-control;
external validation present or absent) for a flat slot-fill template to stay readable -- the same
design choice `assoc-workflow/scripts/assoc_report.R` documents for its own Methods paragraph.
