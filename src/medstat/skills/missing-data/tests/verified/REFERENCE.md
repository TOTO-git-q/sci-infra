# Missing-data verified case

MI-V1 creates 120 deterministic continuous-outcome records with a missing `x` value at every eleventh row starting at row 7. It runs `run_mi.R --vars x --outcome y --outcome-type continuous --exposure x --covars z --m 5 --maxit 3 --seed 103` and reads `tables/cc_vs_mi.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| Complete-case sample size / `n_cc` | `sum(complete.cases(d))` | 0 |
| Complete-case slope / `cc_estimate` at term `x` | second element of `(X'X)^(-1)X'y`, with `X = [1,x,z]` on complete rows | 1e-6 |

Source: ordinary least-squares normal equations (base R matrix operations in the runner). This calculation never calls `lm`, `mice`, or the module's imputation and analysis functions. The chosen output is the complete-case comparator; the imputed estimate remains outside the claim of this case.
