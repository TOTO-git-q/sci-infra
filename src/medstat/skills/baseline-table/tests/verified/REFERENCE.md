# BT-welch

- Data: deterministic synthetic groups A (ages 1?20) and B (ages 3?22), 20 observations each.
- Engine: `run_table1.R --strata group --vars age --no-smd`. Output: `table1_table1_data.csv`, variable `age`, `p_value`.
- Expected: Welch two-sided t test using independently computed group means, unbiased variances, `SE? = sA?/nA + sB?/nB`, and Welch-Satterthwaite degrees of freedom; tolerance 1e-8.
- Source: NIST/SEMATECH e-Handbook of Statistical Methods, [Two-Sample t-Test](https://www.itl.nist.gov/div898/handbook/eda/section3/eda353.htm), unequal-variance formula.
- Why independent: the runner computes sums of squares and the t-tail from base R; it does not call `t.test`, `gtsummary`, or the engine's table code.
