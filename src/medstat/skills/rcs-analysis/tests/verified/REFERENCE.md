# Restricted-cubic-spline verified case

RC-V1 builds 120 observations with `x` repeated on 1 to 9 and `y = 2 + 0.75*x`. It runs `run_rcs.R --model linear --knot-values 1,3,6,9 --ref 5 --contrast-at 7 --threshold no --no-sensitivity` and reads `rcs_point_contrasts.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| Difference at 7 versus 5 / `estimate` | `0.75*(7-5) = 1.5` | 1e-5 |

Source: closed-form substitution into the known deterministic linear data equation, written in base R in the runner. A restricted cubic spline includes the linear function, so its fitted contrast on these exact data should equal the difference from that equation. The oracle does not call `Hmisc::rcspline.eval` or the engine's fitting path. This case checks a linear function within the spline model; it does not validate nonlinear basis construction.
