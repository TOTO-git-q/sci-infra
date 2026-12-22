# `--engine rp` — the Royston-Parmar second engine

Read this when you are actually using `--engine rp`, not up front.

Everything here comes from `acceptance/exemplars/flexparam-survival/PACK.md` (12 fully-read
A-layer papers, 40 B-layer papers for variant frequencies, and five printed numerical anchors),
which is frozen. Where this file says "the exemplars do X", X was counted, not assumed.

---

## 1. What the three branches are

| Branch | Turned on by | Produces |
|---|---|---|
| RP baseline | `--engine rp` alone | continuous HR(t) with a CI band, smoothed baseline hazard, model-based survival that can be projected past the last event |
| Relative / net survival | any of `--bhazard`, `--bhazard-lifetable`, `--relsurv-ratetable` | excess hazard ratios, relative or net survival curves, the non-parametric Ederer/Pohar-Perme estimates |
| Cure | `--cure true` | cure fraction with CI, uncured survival, optionally time to cure and cure prevalence |

They compose: a relative survival cure model is `--bhazard-lifetable ... --cure true`.

---

## 2. Option list

### Exposure coding

| Option | Default | Notes |
|---|---|---|
| `--exposure-type binary\|multilevel` | `binary` | `binary` accepts at most two levels; three or more is `MS_INVALID_ARM`, because fitting the numeric codes as one term reports a slope per code step and not a group contrast. `multilevel` expands the exposure into one 0/1 indicator per non-reference level, named the way R names factor coefficients (`stageRegional`), so each level gets its own table row, its own HR(t) curve, its own time slices and its own effect-table rows. A character or factor exposure is expanded this way whatever the flag says - it cannot reach `stpm2`'s `tvc` machinery otherwise. Pair with `--level-labels` to name the levels in tables, figures and prose. |

### Splines

| Option | Default | Notes |
|---|---|---|
| `--df N` | `4` | baseline spline d.f. = 3 internal knots at the 25/50/75 percentiles of uncensored log event times. Range 1–9. `--df 1` reduces the model to Weibull. Above 4 you get a note, never a rejection. |
| `--dftvc N` | `df - 2`, floor 1 | `0` removes the time-dependent term entirely. |
| `--tvc a,b` | the exposure | which variables get a time-dependent effect. |
| `--rp-scale hazard\|odds\|normal` | `hazard` | log cumulative hazard / log cumulative odds / inverse normal CDF. |
| `--knots-by fixed\|aic\|bic` | `fixed` | `aic`/`bic` search df 1–6 and write the comparison table. |

### Reporting

| Option | Default | Notes |
|---|---|---|
| `--hr-times N,N,...` | 10/25/50/75/100% of follow-up | the slices Table 1 and the Results sentences use. |
| `--surv-times N,N,...` | 25/50/100% of follow-up | the times the survival table uses. |
| `--hr-axis ratio\|linear` | `ratio` | ratio ticks step 0.1 below 1.0 and 0.2 above (IJE); `linear` gives even spacing (AJE). Neither writes "log scale" in the axis title. |
| `--risk-table on\|off` | `on` | numbers-at-risk block under the SURVIVAL figure. The HR(t) figure never gets one. |
| `--projection-max N` | max requested time | anything past observed follow-up is labelled a projection everywhere. |
| `--ci-sep dash\|to\|comma`, `--ci-brackets round\|square` | `dash`, `round` | typography only. |
| `--effect-word association\|effect` | `association` | see rule 4's note. |
| `--second-engine true\|false` | `true` | cross-check against `flexsurv::flexsurvspline`. |
| `--ph-test on\|off\|main` | `on` | reuses the DEFAULT engine's Schoenfeld diagnostics; output goes to `qc/`. |
| `--cuts N,N,...` | none | also fit the default engine's piecewise table and check it against HR(t). |

### Background mortality

| Option | Notes |
|---|---|
| `--bhazard COL` | a per-row expected-hazard column you already have. |
| `--bhazard-lifetable PATH` + `--bhazard-match 'age=agecol;sex=sexcol;year=yearcol'` | a life table in the `popmort` shape (one rate per age/year/sex cell). Also gives S*(t), which is what makes the R = S/S* audit possible. Pair it with `--bhazard-time-scale` whenever the data's time unit is not the table's: S*(t) is walked forward in TABLE units, so a day-scale time column with the default scale of 1 walks every subject a thousand years up the age axis. |
| `--bhazard-rate-col NAME` (`rate`), `--bhazard-time-scale N` (`1`) | life table details. |
| `--bhazard-source TEXT` | **required** whenever any of the above is used. |
| `--bhazard-strata a,b,c` | default `age, sex, calendar year`. |
| `--relsurv-ratetable EXPR` + `--relsurv-rmap '...'` | the non-parametric route, e.g. `relsurv::slopop`. |
| `--rs-method ederer2\|ederer1\|pohar-perme` | decides the noun. See rule 7. |
| `--rs-rationale registry` | opt in to one recorded-but-not-adopted sentence. See rule 7's note. |
| `--bg-sensitivity true\|false` | refit with the background rates scaled 0.8/1.0/1.2. |

### Cure

`--cure true` `--cure-model mixture|non-mixture` (default mixture) `--cure-dist NAME`
(default `weibullPH`) `--cure-link logistic|loglog|identity` `--cure-extras true|false`
`--cure-ttc-window N` `--cure-ttc-threshold P` (default 0.95).

**Which likelihood the cure model uses (WP-F2 F2.3).** With a background hazard (`--bhazard` or
`--bhazard-lifetable`) the cure model is fitted on the excess-hazard likelihood
(`flexsurvcure(..., bhazard = <expected hazard at exit>)`), so the cure fraction is a statistical
cure fraction and the Methods keep the net-survival wording ("cured patients having no excess
mortality compared with the general population"). Without one the model stays ALL-CAUSE: the Methods
say "all-cause cure model", define "cured" as no further risk of death from any cause over the
modelled horizon, never use "excess"/"net", and QC rule RP-13 warns. `rp_cure_curves()`,
`rp_cure_fraction()` and `rp_cure_aac()` work unchanged on a bhazard fit because
`summary.flexsurvreg()` (which `flexsurvcure` objects dispatch to) never reads `bhazard` - it only
enters the likelihood - so `summary(fit, type = "survival"/"hazard")` returns the modelled
excess-hazard (net) survival and hazard (read from flexsurv 2.3.2's source; the smoke test asserts
that `body(summary.flexsurvreg)` contains no `bhazard`).

---

## 3. Rules RP-01..RP-13, with the line that admitted each

No rule enters this engine without a source. Speculative "what if the user does X" interceptions
were considered and rejected; see section 6.

| # | Rule | Source | Blocking |
|---|---|---|---|
| RP-01 | Baseline df defaults to 4 (3 internal knots at the 25/50/75 percentiles) | `stpm2`'s own default table; Royston & Parmar 2002 Table I; the A layer's median | no |
| RP-02 | The time-dependent term uses fewer d.f. than the baseline | Lambert & Royston 2009, explicit: time-dependent effects "tended to over-parameterize … because, generally, the underlying shape of the baseline hazard is more complex than any departures from it". A-layer exemplars 5/5 | no |
| RP-03 | `--df 1` reduces to Weibull | Lambert & Royston 2009, explicit | no |
| RP-04 | A time-varying ratio is never reported as a single number; the HR(t) curve is mandatory | L&R 2009 "it is generally best to plot it, with 95% confidence intervals, as a function of time"; PLoS Med 40794818 "it is an oversimplification to report a single numeric hazard ratio" | **yes** |
| RP-05 | The HR(t) figure carries the null reference line and a CI band | all three A-layer HR(t) figures | no |
| RP-06 | HR(t) figures carry no risk table; survival figures must | 39191479 and 39198871 (none) versus 42012828 (all four panels have one) | no |
| RP-07 | Pohar-Perme → "net survival"; Ederer → "relative survival"; never mixed for one quantity | relsurv's JSS paper defines relative survival as a ratio of averages and net survival as an average of ratios, and says `method="ederer2"` "results in biased estimation of net survival"; B-layer Ederer group 4/4, Pohar-Perme group 7/9 | **yes** |
| RP-08 | With a background hazard, every ratio is an excess hazard ratio | L&R 2009 "In a relative survival model, we get excess hazard ratios as opposed to hazard ratios" | no |
| RP-09 | Excess hazard ratios above their all-cause counterparts are flagged for inspection | L&R 2009's printed output, 4/4 age groups (1.116→1.051, 1.284→1.073, 1.980→1.412, 4.155→2.651). **Scope limited by the main-session ruling of 2026-08-28** (PACK appendix D row 9-S4): a TYPED WARNING, not a defect claim - the direction follows only where the exposure and background mortality move together, and L&R's 4/4 example is age groups. The finding carries the mechanism note and never blocks | no (warning) |
| RP-10 | Relative survival with no declared background-mortality source is an error | all 12 relative survival exemplars declare it; relsurv's JSS paper lists a readable population table as an assumption | **yes** (rejected at the command line) |
| RP-11 | Estimates above 100% are reported as they stand | 42012828 prints 106.6% and 107.0% and explains them; relsurv JSS: "There is no reason why this curve could not also increase, it is not a survival function" | no |
| RP-12 | Estimates beyond observed follow-up are labelled projections | 40991150 Methods: "for long-term projections at 10-year and 15-years"; 39378385 marks the extrapolation start on the figure | no |
| RP-13 | A cure model fitted without background mortality is an all-cause cure model; its cure fraction is not a statistical cure fraction (warning: "cure model fitted without background mortality; in a population-based setting the cure fraction is not interpretable as statistical cure") | Lambert, Thompson, Weston & Dickman, Biostatistics 2007;8:576-594 (statistical cure is defined on the excess hazard). Added by WP-F2. Silent when `--bhazard`/`--bhazard-lifetable` is given | no (warning) |

**RP-04's word choice.** A PLoS Med reviewer objected in writing to "had a significant
time-dependent *effect*" — "we feel this is an overstatement and the term 'effect' should only be
used if causality can be inferred" — and the authors changed it to "association". That is why
`--effect-word` exists and why `association` is the default.

**RP-07's one exception.** `--rs-rationale registry` emits a sentence copied from 42580674 that
deliberately names both nouns to contrast them ("relative rather than net survival is reported,
as it is more appropriate for population-based registry data…"). The PACK records that sentence
without adopting it, so it is opt-in, and RP-07's scanner excises it before checking — otherwise
the flag would block its own output. Two B-layer papers label Pohar-Perme results "relative
survival"; the PACK keeps them on record as the failure mode, not as a pattern to copy.

---

## 4. Numerical anchors and self-consistency checks

Every anchor below is re-run by `tests/run_rp_smoke_test.R` and compared digit by digit at the
tolerance the exemplar pack wrote down.

| Anchor | Command | Asserted |
|---|---|---|
| 1 | `stpm2(Surv(recyear, censrec==1) ~ hormon, brcancer, df=4)` | coefficient −0.36406 (±5e-5), SE 0.12491 (±5e-5), −2logL 1684.412 (±0.01), `exp` 0.6948520 [0.5636727, 0.8449352] (±1e-5) |
| 1b | the same versus `coxph` | Cox 0.6948843; relative difference < 1e-4 (measured 4.7e-5) |
| 2 | `flexsurvspline(Surv(recyrs, censrec) ~ group, bc, k=1, scale="hazard")` | groupMedium 0.8345026, groupPoor 1.6120990 (±1e-5); versus Cox, absolute difference < 0.01 |
| 2b | the proportional-odds spline | −2logL 1578.0 / AIC 1588.0 (±0.1) |
| 2c | `1 - psurvspline(5, ...)` | 0.6897025 (±1e-6) |
| 3 | `rs.surv(..., method="ederer1")` on `colrec` + `slopop` | 5-year 0.409 / 0.497 (±0.001); n = 2003 (883 + 1120), exact |
| 3b | `method="pohar-perme"` on the age<80 subset | 5-year 0.414 / 0.509 (±0.001); n = 1724 (752 + 972), exact |
| 3c | `rs.diff` | statistic 9.254295 (±1e-5), P 0.002349437 (±1e-8) |
| 4 | `flexsurvcure(Surv(rectime, censrec) ~ group, bc, "weibullPH", "logistic", mixture=TRUE)` | theta 0.673 [0.584, 0.752], logLik −2580.012, AIC 5170.025, N/events/censored 686/299/387 |
| 4b | `summary(..., t=3000, type="survival")` | Good group 0.67959584 (±1e-6), still above theta |
| 5c | `--df 1` versus `flexsurvreg(dist="weibullPH")` | log ratio within 1e-4, −2logL within 0.01 |

Two quantities have no printed anchor anywhere, so the pack supplies algebraic substitutes, and
both are wired in as run-time checks written to `qc/*_rp_selfchecks.csv`:

| Check | What it means |
|---|---|
| `tvc_df0_hrt_is_constant` | with `--dftvc 0` the HR(t) curve must be identically the time-invariant ratio (< 1e-8; measured 1e-15 to 1e-16) |
| `R_equals_S_over_Sexpected` | the model's R(t) against S(t)/S*(t) over the follow-up where the risk set is still large, at a 25% relative tolerance. The three series have three sources: R(t) from the excess-hazard fit, S*(t) from the life table, S(t) from a Kaplan-Meier estimate. An exact identity is not available between independent estimators, and a BAND criterion would be red on correct input (a Royston-Parmar R(t) is bounded above by 1, an Ederer ratio is not - rule 11 exists because it routinely exceeds 1); a wrong life-table time scale moves S*(t) by orders of magnitude, not by 25%. Band coverage is reported alongside, as information. **This replaces a check that was vacuous**: the engine used to build S(t) as R(t) x S*(t), reducing the comparison to x == x |
| `expected_survival_grid_usable` | the Ederer I expected survival S*(t) (cohort average: every subject walked forward through the life table from entry, whether or not still at risk at t - Ederer II would average over the subjects still at risk) must be present, inside (0, 1] and monotone on at least 95% of the grid. Added because the vacuous check above certified a run whose S*(t) was NA on 199 of 200 grid points |
| `bg_sensitivity_matches_main_table` | the `--bg-sensitivity` multiplier = 1 row must reproduce the main table's constant ratio exactly (it is refitted at `dftvc = 0`, the same estimand) |
| `reported_ratios_estimable` | (the constant-ratio table's intervals are Wald, exp(coef +/- z*se) from the same `summary()` that gives the P value - WP-F2 F2.4; they used to be `confint()` profile intervals beside a Wald P) every reported ratio's 95% CI must strictly contain it and be positive. Catches the boundary fit you get when the reference level has no excess mortality |
| `rp_vs_cox_hr` | the proportional RP fit against Cox, absolute log-ratio difference < 0.01 (anchor-2's own tolerance) |
| `rstpm2_vs_flexsurv` | the same model through a second, independent implementation |
| `ehr_below_all_cause_hr` | rule 9's direction, term by term, comparing the PROPORTIONAL (`dftvc = 0`) excess-hazard and all-cause refits - in a model that also carries time-dependent spline terms the exposure main effect is the log ratio at the spline basis origin, not the hazard ratio (WP-F2 F2.5) |
| `cure_plateau_matches_table` | the dashed cure-fraction line and the CF column are the same number, and survival never falls below it |
| `piecewise_hr_within_hrt_range` | each piecewise segment's CI overlaps the HR(t) range over that period |

### Two traps the packages set

- `stpm2` objects are S4 (mle2 family). `logLik()` has **no applicable method**; `−2 log L` is
  `2 * fit@details$value`. Calling `stats::coef`/`stats::confint`/`stats::summary` with the
  package prefix bypasses S4 dispatch and lands in `coef.default`, which errors with
  "$ operator not defined for this S4 class".
- `rs.surv()` and `rs.diff()` do `rmap <- substitute(rmap)` internally, so `rmap` has to arrive as
  an unevaluated `list(...)` **call**. `do.call()` — even with `quote = TRUE` — forces the promise
  and hands `rformulate()` a plain list, which it rejects with "Invalid rcall argument".
- `flexsurvcure` fit objects carry `$N` and `$events` but no `$censored`; derive it.
- Modern `relsurv` stores `colrec$diag` as a base R `Date`, so the JSS paper's `as.date()` calls
  no longer apply.

---

## 5. Table, figure and prose conventions

**Numbers.** Ratios and their CIs: 2 decimals. Survival, relative survival, net survival and cure
fractions: 1 decimal as a **percentage** — the R packages return proportions, so the ×100 happens
at render time. P values carry no leading zero (`P = .03`, `P < .001`). Thousands are separated by
a space, not a comma, and four-digit numbers take no separator. The A-layer main results carry
almost no P values at all — point estimate plus 95% CI is the house style.

**Figures.** The HR(t) figure: ratio-scale ticks, a dashed line at 1 running the full width, a
semi-transparent CI band with no drawn edges, no grid lines, no risk table, and a band that
overflows is CLIPPED rather than allowed to rescale the whole axis. The survival figure: an axis
that may run past 100%, a fine dotted line at 100%, curves labelled at their right-hand ends
instead of a legend box, and a numbers-at-risk block. The cure figure: overall (blue) and uncured
(red) survival per group with a black dashed line at the cure fraction, y ticks 0/25/50/75/100,
one shared legend at the bottom.

**Prose.** Methods are past tense, first person plural, active. Effect sizes are written point
estimate → (95% CI) → time point. The curve-shape vocabulary is fixed and not extended:
`L-shaped`, `U-shaped parabola`, `bell-shaped parabola`, `plateaued but remained elevated`,
`95% CIs included the null`. In the body text HR(t) appears only as slices at fixed times; the
first slice carries the full `(HR, 95% CI at {t})` label and later ones drop it.

---

## 6. Deliberately not implemented

Recorded so nobody proposes them again:

- **Rejecting a large `--df`.** Royston & Parmar 2002 call df > 4 "potentially unstable", which is
  not a prohibition; Lambert & Royston 2009's default table runs to df = 10, and one B-layer paper
  uses df = 6 in a sensitivity analysis. A note is issued; the run proceeds.
- **User-specified knot positions.** None of the 12 A-layer papers places knots anywhere but at
  quantiles.
- **A pre-test for whether a cure plateau exists.** None of the 5 cure exemplars performs one.
