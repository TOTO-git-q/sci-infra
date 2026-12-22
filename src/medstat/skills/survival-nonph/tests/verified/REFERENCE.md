# Survival-nonph verified case

SN-V1 creates 160 seeded two-arm event and censoring records, runs `run_nonph.R --primary rmst --tau 10 --tau-rationale "prespecified ten-unit horizon"`, and reads the unadjusted RMST difference in `tables/nonph_rmst.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `difference` / unadjusted `RMST (arm=1)-(arm=0)` | Difference of two hand-integrated Kaplan-Meier areas from time 0 to 10 | 1e-5 |

For each arm, the runner calculates the survival step at each failure time as `S(t) = S(t-) * (1 - d(t)/n(t))` using raw risk-set counts, then sums rectangle areas up to 10. This is the product-limit and restricted-mean definition (Kaplan and Meier 1958, JASA 53:457-481; Royston and Parmar 2013, BMC Med Res Methodol 13:152). The calculation uses base R arithmetic and never calls `survRM2`, `survival::survfit`, or the engine's RMST function.
