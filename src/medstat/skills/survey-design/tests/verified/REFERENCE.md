# Survey-design verified case

SV-V1 creates eight strata with two PSUs and six observations per PSU. It runs `run_survey_audit.R --weights w --svy-strata strat --svy-psu psu` and reads `survey_design_audit.json`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `design_df` / `checks.design_df.value` | `number of distinct (stratum, PSU) pairs - number of strata = 16 - 8 = 8` | 0 |
| `lonely_psu` / `checks.lonely_psu_count.value` | `0`, since each stratum has two PSUs | 0 |

Source: the stratified multistage-design degrees-of-freedom rule, computed by base R `unique` and `table` in the runner. The runner never constructs a `survey::svydesign` or calls the engine's design-audit functions. This case checks design geometry, not a survey outcome estimate.
