# Sample-size verified cases

| Case | Data and engine command | Quantity and independent expectation | Tolerance | Independent source |
|---|---|---|---|---|
| SS-V1_mean | Two arms, means 0 and 0.5, SD 1, alpha 0.05, power 0.8; `run_samplesize.R --design mean_2sample ...` | `n1 = ceiling(stats::power.t.test(...)$n)` and `n_total = 2*n1` | 0 | R `stats::power.t.test` manual, two sample noncentral t calculation. The runner calls R base `stats`, while the engine uses `pwr::pwr.t.test`. |
| SS-V2_logrank | Balanced arms, HR 0.67, alpha 0.05, power 0.8, event probability 0.4; `run_samplesize.R --design survival_logrank ...` | `events = ceiling(4*(qnorm(.975)+qnorm(.8))^2/log(.67)^2)`, `n_total = ceiling(events/.4)` | 0 | Schoenfeld DA. Sample-size formula for the proportional-hazards regression model. Biometrics 1983;39:499-503, Eq. 1 for balanced assignment. The runner uses base R quantiles and arithmetic; the engine calls `gsDesign::nEvents`. |

The exact arguments and formulas are in `run_verified.R`. The expected values are computed independently of the engine's functions. `n_total` is an arithmetic consequence of equal allocation or the specified event probability.
