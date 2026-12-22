# Time-dependent-exposure verified case

TD-V1 uses the 20-stay literal immortal-time fixture from the module's specification (`tests/tde_testdata.R`) and invokes `run_tde.R --analysis all --bootstrap 50`. The runner reads `tables/tde_cohort_flow.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `input_stays` / `Input stays` | `length(unique(id)) = 20` | 0 |
| `incident_exposures` / `Incident exposure after admission` | `sum(!is.na(onset) & onset>admission & onset<end) = 10` | 0 |
| `deaths` / `In-hospital deaths` | `sum(status==1) = 12` | 0 |

The independent source for each expectation is closed-form base R counting over the input rows. This verifies cohort and endpoint accounting and does not claim to verify the time-dependent Cox hazard ratio.
