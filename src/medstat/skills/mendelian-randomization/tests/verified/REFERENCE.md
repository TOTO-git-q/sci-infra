# mendelian-randomization verified cases

Runner: `Rscript skills/mendelian-randomization/tests/verified/run_verified.R` (runs `scripts/run_mr.R` into a temp dir; exits non-zero on any FAIL).

## MR-V1 LDL cholesterol -> coronary heart disease, 28 variants

- **Dataset**: the `ldlc`, `ldlcse`, `chdlodds`, `chdloddsse` vectors shipped with CRAN MendelianRandomization (summary statistics for 28 LDL-C variants; source as documented in `?ldlc`). Written to a temp `instruments.csv` (SNP ids `snp1..snp28`, already harmonised). No file shipped.
- **medstat command**: `run_mr.R --instruments instruments.csv --exposure-name LDL-C --outcome-name CHD --effect-scale OR --nboot 50 --outdir <tmp>` (the bootstrap only feeds weighted median/mode SEs, which are not checked, so 50 draws keep the run light).

### (a) Printed worked example

Source: Yavorska OO, Burgess S. MendelianRandomization: an R package for performing Mendelian randomization analyses using summarized data. *Int J Epidemiol* 2017;46(6):1734-1739, doi:10.1093/ije/dyx034, and the package vignette's printed output for the same data (log-odds scale, 3 decimals).

| Quantity | Engine field | Expected | Tolerance |
|---|---|---|---|
| IVW (multiplicative random effects) | log(`mr_mr_results.csv` IVW estimate) | 2.834 | 5e-4 |
| IVW 95% CI | log(ci_low), log(ci_high) | 1.796, 3.873 | 5e-4 |
| MR-Egger slope | log(MR-Egger estimate) | 3.253 | 5e-4 |
| Weighted median | log(Weighted median estimate) | 2.683 | 5e-4 |
| Cochran's Q (IVW, 27 df) | `mr_diagnostics.csv` | 99.5304 | 5e-3 (table rounds to 2 dp) |

### (b) Live recomputation with a different package

CRAN MendelianRandomization (`mr_ivw()` default random-effects model, `mr_egger(distribution = "t-dist")` because the engine's Egger P uses t(n-2), `mr_median(weighting = "weighted")`) run inside the test on the same vectors.

| Quantity | Expected (package) | Tolerance |
|---|---|---|
| IVW log OR, CI bounds | `@Estimate`, `@CILower`, `@CIUpper` | 1e-6 |
| IVW P | `@Pvalue` | 1e-9 |
| MR-Egger slope, P | `@Estimate`, `@Pvalue.Est` | 1e-6, 1e-8 |
| MR-Egger intercept | `@Intercept` | 5e-6 (table prints 5 dp) |
| Weighted median point estimate | `@Estimate` | 1e-6 |

| MR-Egger CI bounds | `@CILower.Est`, `@CIUpper.Est` (t-dist) | 1e-6 |

### (c) Weighted mode (D1)

Second engine run on the same data with `--effect-scale beta --nboot 1000`, compared with `mr_mbe(weighting = "weighted", stderror = "simple", seed = 314159265, iterations = 10000)` (Hartwig 2017 ratio bootstrap, SE = mad of bootstrap modes; the engine implements the same algorithm).

| Quantity | Expected (package) | Tolerance |
|---|---|---|
| Weighted mode point estimate | `@Estimate` | 1e-6 |
| Weighted mode SE (CI width / 2 / qnorm(0.975)) relative to `@StdError` | 1 | 0.25 (stochastic SE) |
| Weighted mode P | normal P from the engine's own estimate/SE (CI and P on one distribution) | 1e-6 |

**Not checked**: weighted median SE and CI (parametric bootstrap, stochastic). The MR-Egger CI check was added once D-b1 (`research/p1-0927/VERIFIED_DISCREPANCIES_b.md`) was resolved: the engine now uses t(n-2) for both the MR-Egger CI and P.

**Why independent**: the engine hand-codes IVW, MR-Egger and weighted median in `mr_core.R` and never calls MendelianRandomization; (a) are published numbers and (b) comes from a separately written package.
