# Recurrent-events verified case

RE-V1 uses `survival::bladder2`, the bladder tumour recurrence worked example distributed with the survival package. The runner calls `run_recur.R --estimator ag` on the counting-process records, with treatment arm and tumour size/number covariates, then reads `tables/effect_table.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `HR_treatment` / total-events treatment estimate | `0.63142` | 1e-5 |
| `event_count` / total-events `n_events` | `sum(bladder2$event == 1) = 112` | 0 |

The independent source for the HR is the [CAMIS recurrent-events worked example](https://psiaims.github.io/CAMIS/R/recurrent_events.html), section "Modelling recurrent events using the survival package", which prints an Andersen-Gill treatment coefficient of -0.45979, hazard ratio 0.63142, and 112 events for `bladder2` (178 records). The runner recomputes the raw event count in base R. The estimator check does not call `survival::coxph` or any engine fitting function.
