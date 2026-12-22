# Trend-analysis verified case

TR-V1 creates six annual cycles (2010 to 2015), each with the same 60 deterministic within-cycle deviations around `10 + 0.8*cycle_index`. It runs `run_trend.R --outcome y --outcome-type continuous --cycle-var cycle --joinpoint no` and reads `trend_results.json`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `cycle_slope` / `trend_linear.estimate` | `sum((i-mean(i))*(y-mean(y)))/sum((i-mean(i))^2) = 0.8` | 1e-6 |
| `analytic_N` / `n_analytic` | `nrow(d) = 360` | 0 |

Source: closed-form ordinary least-squares slope with an intercept, implemented in base R arithmetic in the runner. The engine fits a survey GLM; the runner does not call `survey`, `lm`, or the module's trend functions. It checks the unweighted linear trend and analysis count, not joinpoint segmentation.
