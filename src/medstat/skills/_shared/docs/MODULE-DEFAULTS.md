# Minimal module defaults (M-07)

Four `outputs.json` files now declare `defaults`, validated by
`module_output.v1.schema.json`. This is metadata for an executor; it does not
change any engine default or implement the executor's E-series tasks.

- `outcome_unit_to_flag` maps a supported semantic outcome type to literal CLI
  values. Here "unit" means binary/continuous/count/time-to-event, not a physical
  unit such as kg or months.
- `exposure_unit_to_flag` maps supported exposure types. An empty object means
  no extra type flag, not an automatically chosen variable or model.
- `input_role_to_flag` names the native column-binding flags. Two interaction
  exposures remain separate; longitudinal participant binding is `--subject`.
- `always.seed` is 103. A consuming executor applies explicit plan flags after
  these defaults; it must not silently overwrite the author's seed/estimand.
- `required_user_flags` and `required_flags_by_outcome_unit` identify scientific
  choices that must come from the approved plan. Omitted types are unsupported,
  not an invitation to fall back to a nearby model. Module validation remains
  authoritative for conditional requirements.

Interaction maps binary to logistic and time-to-event to Cox; it does not
pretend a continuous outcome has a linear RERI/AP/SI model. It still requires
two binary exposures and the interaction/effect-modification decision.

Competing risks leaves objective (etiologic/prognostic) and timepoints explicit;
status must contain competing event codes. Survival-nonph leaves primary
estimand and route-specific horizons/cuts explicit and supports binary or
categorical group metadata, not an invented continuous-exposure default.

Longitudinal-change declares outcome-type but never chooses population-averaged
GEE/survey versus conditional GLMM from a binary/count outcome alone. Trial vs
cohort and trial baseline handling remain plan choices. A weighted design's
documented svyglm dispatch still applies.

Acceptance: `mcp/test_module_defaults.py` checks the schema, every native flag,
unsupported/explicit-choice boundaries, four real `--help` invocations and,
with `MEDSTAT_DEFAULTS_SMOKES` set, four actual seed-103 synthetic CLI outputs.
The external smoke mapping/receipts are test input, not repository data.

The actual longitudinal cohort smoke also corrected one M-01 classification:
`*_interaction_test.csv` contains omnibus F statistics with numerator/denominator
df, not effect-size estimates. Its role is `model_test` (no effect-table schema).
The engine's original file bytes and omitted N fields are not rewritten.
