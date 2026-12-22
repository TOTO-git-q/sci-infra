# Panel person-wave input (M-08)

The authoritative exchange convention is topic-exchange's
`contracts/ADAPTER-CONTRACT.md` section "Panel person-wave convention". M-08
delivers documents and invented contract fixtures; it does not register HRS,
ELSA, SHARE, NHATS or CHARLS adapters (P2 X-07).

Select baseline/follow-up waves explicitly. Sealed person-wave keys are unique
within a bound product/release; a three-person x three-wave table has nine rows
and three people. Cross-sectional input filters one wave. Change input aligns
two wave-specific values per person, preserving missingness and units. Ratio
is an existing exchange derive; difference waits for E-11 executor support.

Longitudinal-change uses `--subject` for a stable, task-local opaque grouping
code, `--time` for ordered wave/time, `--group`, `--outcome` and an explicit
`--design`. Source IDs and sealed join keys must not be exported as model
covariates or published artifacts. Numeric wave labels are not automatically
elapsed years; nonnumeric wave levels need explicit ordering. Continuous,
binary and count outcomes retain the module's existing estimand/engine rules.

Event input needs a declared time origin, time unit, censoring and event codes.
Interval-censored-survival requires genuine interval bounds; an interview wave
or midpoint is not an exact event date. Competing-risks requires competing
event status and explicit objective. Adapters must bind these precomputed
concepts before a model can consume them.

Keep round/cross-sectional/cohort/longitudinal weights distinct and unscaled;
choose the one appropriate to the approved population and wave set. NHATS
Tracker and SP analytic weights serve different populations and response
adjustments. Repeated rows and replicate weights are not additional people.
Already-imputed sets are a separate dimension: use the M-06 pooling interface
where supported, never stack them as independent observations.

No automatic last-observation carry-forward, complete-panel restriction,
survivor-only cohort or unknown-status-to-zero conversion is introduced.
The synthetic panel acceptance checks are in the exchange repository at
`contracts/tests/test_panel_contract.py`; no participant records accompany
this document.
