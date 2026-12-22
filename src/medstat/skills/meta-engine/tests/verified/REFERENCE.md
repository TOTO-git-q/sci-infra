# meta-engine verified cases

Runner: `Rscript skills/meta-engine/tests/verified/run_verified.R` (runs `scripts/run_meta.R` into a temp dir; exits non-zero on any FAIL).

## ME-V1 BCG vaccine trials, risk ratio, random effects (REML)

- **Dataset**: `metadat::dat.bcg`, 13 trials of BCG vaccine against tuberculosis (Colditz GA et al. JAMA 1994;271:698-702). Built into the metadat package; no file shipped.
- **medstat command**:
  `run_meta.R --data bcg.csv --design pairwise --input binary-2x2 --measure RR --pool-method inverse --tau2 reml --outcome-label Tuberculosis --group-e BCG --group-c Control --outdir <tmp>`
  (columns `event_e = tpos`, `n_e = tpos + tneg`, `event_c = cpos`, `n_c = cpos + cneg`).

### (a) Published worked example

Source: Viechtbauer W. Conducting meta-analyses in R with the metafor package. *J Stat Softw* 2010;36(3):1-48, doi:10.18637/jss.v036.i03, printed output of `rma(yi, vi, data = dat)` (log RR, REML), section 3/4.

| Quantity | Engine field | Expected | Tolerance |
|---|---|---|---|
| pooled log RR | log(`effect_table.estimate`) | -0.7145 | 5e-4 (4-decimal print) |
| 95% CI lower (log) | log(`ci_low`) | -1.0669 | 5e-4 |
| 95% CI upper (log) | log(`ci_high`) | -0.3622 | 5e-4 |
| P value | `p_value` | 2*pnorm(-3.9744) = 7.056e-5 | 2e-6 |
| tau^2 (REML) | `results.json$tau2` | 0.3132 | 5e-5 |
| Cochran Q (df 12) | `results.json$q` | 152.2330 | 5e-4 |

### (b) Closed-form from the published numbers

| Quantity | Formula | Expected | Tolerance |
|---|---|---|---|
| I^2 (%) | (Q - df)/Q, Higgins & Thompson, Stat Med 2002;21:1539 | 92.117 | 0.01 |
| 95% prediction interval (RR) | exp(mu +/- t(k-2) * sqrt(tau^2 + SE^2)), Higgins, Thompson & Spiegelhalter, JRSS A 2009;172:137 | 0.1342 to 1.7847 | 2e-3 / 5e-3 (rounding of printed inputs) |

### (c) Independent recomputation in the test file

Written out in `run_verified.R` from the 2x2 counts with base R only: inverse-variance common effect and its CI; Cochran Q; DerSimonian-Laird tau^2 (DerSimonian & Laird, Control Clin Trials 1986;7:177) and the DL random-effects RR with CI (compared with the engine's `tau_sensitivity$dl`); Egger regression test (Egger et al. BMJ 1997;315:629) as `lm(y/se ~ 1/se)` intercept t and P (compared with `bias_all$Egger`). Tolerance 1e-6.

**Why independent**: (a) and (b) are numbers printed in a peer-reviewed software paper, and (c) is re-derived from the raw counts with explicit formulas in this file; the engine computes these through `meta::metabin`/`metabias`, which none of the checks call.
