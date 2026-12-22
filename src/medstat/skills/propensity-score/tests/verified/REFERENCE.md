# Propensity-score verified case

PS-V1 uses `MatchIt::lalonde`, the public Lalonde training-program example dataset. The runner writes the original dataset to CSV, runs `run_ps.R --treatment treat --outcome re78 --model linear --estimand ATO --confounders age,educ,race,married,nodegree,re74,re75`, and reads the `Unadjusted` row of `tables/ps_effects_by_method.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `unadjusted_MD` / `estimate` | `sum(re78[treat==1])/n1 - sum(re78[treat==0])/n0` | 1e-6 |
| `unadjusted_N` / `n_unweighted` | `nrow(lalonde) = 614` | 0 |

Source: difference of two sample means, a closed-form base R calculation in the runner. This checks the unadjusted comparator only; it does not validate the matching or weighting estimands. The calculation does not call `MatchIt`, a propensity fit, or any engine function; the package is used solely to load its public dataset.
