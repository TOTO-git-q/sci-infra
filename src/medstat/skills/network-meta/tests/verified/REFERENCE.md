# Network-meta verified case

NM-V1 uses six independent two-arm contrast rows: three B versus A (`TE` 0.2, 0.4, 0.3) and three C versus A (`TE` 0.5, 0.7, 0.6); all `seTE` 0.2. The runner invokes `run_nma.R --format contrast --sm MD --model common --reference A` and reads `tables/nma_network_estimates.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `MD_B` / `estimate` | `sum(TE_B/seTE_B^2)/sum(1/seTE_B^2) = 0.3` | 1e-6 |
| `ci_low_B` | `MD_B - qnorm(.975)*sqrt(1/sum(1/seTE_B^2))` | 1e-5 |
| `ci_high_B` | `MD_B + qnorm(.975)*sqrt(1/sum(1/seTE_B^2))` | 1e-5 |
| `MD_C` / `estimate` | `sum(TE_C/seTE_C^2)/sum(1/seTE_C^2) = 0.6` | 1e-6 |

Source: standard fixed-effect inverse-variance meta-analysis normal equations, computed directly in base R in the runner. This star network has independent B-A and C-A coefficients, so each normal equation is scalar. The calculation does not invoke `netmeta`, the engine's fitting package. `--force` allows the small network to emit results despite its reporting guardrails; it does not change the estimator. 
NM-V0 (added 2026-10-02, after D-NM-1 in `research/p1-0927/VERIFIED_DISCREPANCIES_d.md` was fixed) uses four independent B versus A rows (`TE` 0.2, 0.4, 0.6, 0.3; `seTE` 0.2) with the same flags and `--order A,B`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `MD` / `estimate` | inverse-variance mean = 0.375 | 1e-6 |
| `ci_low`, `ci_high` | `0.375 -/+ qnorm(.975) * sqrt(1/(4/0.2^2))` | 1e-5 |
| `SUCRA` and `P-score` for B (`tables/nma_ranking_supplement.csv`) | `pnorm(-0.375 / 0.1)` (two treatments: SUCRA = P(rank 1) = P-score; small values desirable) | 1e-4 (table prints 4 dp) |
