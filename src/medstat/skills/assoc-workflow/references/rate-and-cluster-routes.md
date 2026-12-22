# Rate outcomes and clustered binary outcomes -- the sources behind the two routes

Read this when you are choosing a count family, choosing between GLMM and GEE, reading an ICC or a
median odds ratio, or answering a reviewer who asked why the engine did what it did.

Every PMID below was verified against its PubMed record for first author, year, journal and title
during the research phase for this extension (`research/phase3/P3-assoc-extensions.md` sec 12).
The CDC manual was checked directly because it is an authoritative surveillance document rather
than a PubMed article. **Nothing was added here that was not verified there.**

---

## 1. Rate outcomes: what an offset buys you, and what it does not

An incidence density is `events / observed exposure time`. Multiplying by 1000 (or 100, or
100,000) changes the displayed unit and nothing else. In regression, a count model with a log link
and `offset(log(exposure_time))` puts covariate effects on the **rate** scale, so exponentiated
coefficients are incidence rate ratios. The offset's coefficient is fixed at one by definition and
is never estimated.

| Claim | Source |
|---|---|
| Poisson, overdispersed-Poisson and negative-binomial are distinct count routes with distinct behaviour | Gardner 1995, *Psychological Bulletin* -- PMID [7501743](https://pubmed.ncbi.nlm.nih.gov/7501743/) |
| Quasi-Poisson and negative binomial assume different variance functions and can give **different covariate estimates**, not merely different standard errors | Ver Hoef 2007, *Ecology* -- PMID [18051645](https://pubmed.ncbi.nlm.nih.gov/18051645/) |
| Exposure-adjusted event rates and the assumptions behind their Poisson intervals | Scosyrev 2022, *Pharmaceutical Statistics* -- PMID [34342122](https://pubmed.ncbi.nlm.nih.gov/34342122/) |
| Exact inference and Poisson regression for incidence-density data | Guess 1990, *Epidemiology* -- PMID [2081244](https://pubmed.ncbi.nlm.nih.gov/2081244/) |
| Device-associated pressure-injury rate reported per 1000 ventilator-days -- an example of the reporting shell, not a benchmark | Clay 2018, *Journal of Pediatric Nursing* -- PMID [29397270](https://pubmed.ncbi.nlm.nih.gov/29397270/) |
| Device-associated modules and the device-day x 1000 rate convention | CDC NHSN Patient Safety Component Manual -- [cdc.gov](https://www.cdc.gov/nhsn/pdfs/pscmanual/pscmanual_current.pdf) |

**What the engine does with this.** Crude rates are the ratio of sums with an exact one-sample
Poisson interval; adjusted IRRs come from the selected regression and are never called exact. The
`phi > 1.50` dispersion trigger and the 2-point AIC switch are reproducible engineering thresholds
chosen so `--count-family auto` is deterministic and auditable -- they carry no citation because
they are not a finding. What IS cited is the reason the choice matters at all: Gardner and Ver Hoef
above.

**What an offset does not fix.** It corrects for unequal exposure time. It does not model
correlation between repeated events in the same person, and it does not model a zero-generating
mechanism. AW-26 measures excess zeros and blocks the draft; it does not fit a zero-inflated or
hurdle model, and a triggered AW-26 is a signal to route the question elsewhere.

---

## 2. Clustered binary outcomes: two estimands, chosen before fitting

For a **nonlinear** link, the cluster-specific and the population-averaged odds ratio are not two
estimates of one number. They differ even when both models are correctly specified. This is why
the engine requires `--cluster-method` explicitly and refuses to rank the two by P value, AIC or
coefficient size.

| Claim | Source |
|---|---|
| GEE: marginal modelling of correlated data with an asymptotic robust ("sandwich") variance | Zeger 1986, *Biometrics* -- PMID [3719049](https://pubmed.ncbi.nlm.nih.gov/3719049/) |
| Subject-specific and population-averaged targets are different parameters | Zeger 1988, *Biometrics* -- PMID [3233245](https://pubmed.ncbi.nlm.nih.gov/3233245/) |
| The latent-scale ICC and the median odds ratio for multilevel logistic models | Merlo 2006, *J Epidemiol Community Health* -- PMID [16537344](https://pubmed.ncbi.nlm.nih.gov/16537344/) |
| Cluster-specific vs marginal effects; how to interpret MOR and the variance partition | Austin 2017, *Statistics in Medicine* -- PMID [28543517](https://pubmed.ncbi.nlm.nih.gov/28543517/) |
| ICC/MOR precision improves with the number and the size of clusters | Adam 2021, *BMC Med Res Methodol* -- PMID [34772354](https://pubmed.ncbi.nlm.nih.gov/34772354/) |

### The two formulas the engine reports (GLMM only)

For `logit(P(Y_ij = 1 | b_j)) = beta_0 + X_ij beta + b_j`, with `b_j ~ Normal(0, sigma_b^2)`:

- latent-scale ICC = `sigma_b^2 / (sigma_b^2 + pi^2/3)`
- median odds ratio = `exp(qnorm(0.75) * sqrt(2 * sigma_b^2))`, with `qnorm(0.75) = 0.67448975`

MOR is at least 1 by construction and equals exactly 1 at zero variance. It translates residual
between-cluster heterogeneity onto the odds-ratio scale so it can be compared with the covariate
odds ratios in the same model -- **it is not an exposure effect**, and the drafted Results says so.

Both intervals come from transforming **one** profile-likelihood interval for the random-intercept
standard deviation, because both quantities are monotone functions of that same variance. Deriving
them from fixed-effect Wald standard errors would be a different (and wrong) interval; when the
profile fails, the engine reports the point estimates and leaves the limits missing (AW-40).

### Why the cluster-count guardrails exist, and what grade of evidence they are

| Guardrail | Evidence | Grade |
|---|---|---|
| Fewer than 2 nonempty clusters -- hard error | arithmetic | definitional |
| Fewer than 10 clusters -- AW-27, blocks | Austin 2010, *Int J Biostat* -- PMID [20949128](https://pubmed.ncbi.nlm.nih.gov/20949128/): poor frequentist variance-component estimation below 10 clusters **in its simulation settings** | moderate, scenario-dependent |
| Minimum cluster size below 5 -- AW-30, blocks | Austin 2010 (same): poor variance estimation with five subjects per cluster across its scenarios | moderate, scenario-dependent |
| GEE with 10-39 clusters -- AW-28, blocks | Mancl 2001, PMID [11252587](https://pubmed.ncbi.nlm.nih.gov/11252587/); Fay 2001, PMID [11764261](https://pubmed.ncbi.nlm.nih.gov/11764261/); Li 2015, PMID [25345738](https://pubmed.ncbi.nlm.nih.gov/25345738/) -- the ordinary sandwich is downward biased and the Wald test is anticonservative with few clusters | an implementation safety boundary, design-dependent |
| GLMM with 10-49 clusters -- AW-29, reports only | Moineddin 2007, *BMC Med Res Methodol* -- PMID [17634107](https://pubmed.ncbi.nlm.nih.gov/17634107/) recommended at least 50 groups of size 50 **in its simulated conditions**; later work warns against generic rules | a conservative reporting flag, NOT a refusal rule |

Note what AW-28 does **not** claim. geepack's `jack`, `j1s` and `fij` are its own covariance
options; they are not implementations of Mancl-DeRouen, Fay-Graubard or Kauermann-Carroll, and this
engine does not relabel them as such. The papers above are cited for the *problem*, not for a
correction this version implements.

### Why the fit diagnostics are not optional

A returned `glmerMod` object is not evidence that anything converged, and a returned `geeglm` is
not evidence that the robust inference is trustworthy. The engine audits optimizer code and
messages, the maximum scaled gradient, the Hessian, singularity (`isSingular(tol = 1e-4)`), the
variance boundary, the profile status, the geese error code, and the exchangeable working
correlation's distance from its boundary.

| Claim | Source |
|---|---|
| GLMM fitting and inference require explicit diagnostics; convergence must be checked, not assumed | Bolker 2009, *Trends Ecol Evol* -- PMID [19185386](https://pubmed.ncbi.nlm.nih.gov/19185386/) |
| Estimation method and sparse random effects materially affect GLMM performance | Capanu 2013, *Statistics in Medicine* -- PMID [23839712](https://pubmed.ncbi.nlm.nih.gov/23839712/) |
| Adaptive quadrature matters in multilevel binary models | Olsen 2008, *Statistics in Medicine* -- PMID [18825655](https://pubmed.ncbi.nlm.nih.gov/18825655/) |
| Laplace, PQL and adaptive quadrature can disagree for sparse binary GLMMs | Ju 2020, *BMC Med Res Methodol* -- PMID [32539721](https://pubmed.ncbi.nlm.nih.gov/32539721/) |
| Mixed-effects binary-model bias and coverage in clustered designs | Localio 2006, *Statistics in Medicine* -- PMID [16345043](https://pubmed.ncbi.nlm.nih.gov/16345043/) |
| Logistic separation yields divergent maximum-likelihood estimates; Firth penalisation is the standard remedy | Heinze 2002, *Statistics in Medicine* -- PMID [12210625](https://pubmed.ncbi.nlm.nih.gov/12210625/) |

---

## 3. The fixed-effects alternative, and why it is not automated here

A conditional (fixed-effects) logistic analysis answers a **within**-cluster question: it controls
every stable characteristic of a cluster, measured or not. It is a legitimate and sometimes
preferable design. It is not automated here because:

- it estimates a different target from both routes above, so it cannot be offered as a "sensitivity
  analysis" of either;
- it cannot estimate the effect of a cluster-invariant exposure at all -- clusters where the
  exposure does not vary contribute nothing;
- it brings its own incidental-parameter and separation problems (Heinze 2002 above).

Adding a few hundred cluster dummies to an ordinary logistic model is **not** a casual way to get
it. That changes identification, discards cluster-invariant information, and invites separation.
If a within-cluster contrast is the actual question, specify that analysis deliberately.

---

## 4. Package routes actually used

| Package | Role in this module | When it is loaded |
|---|---|---|
| `stats` | `glm`, `poisson`/`quasipoisson`, `poisson.test` (exact crude limits) | always |
| `MASS` | `glm.nb` | only when the negative-binomial candidate is fitted or requested |
| `lme4` | `glmer`, `isSingular`, `confint(method = "profile")` | only for `--cluster-method glmm` |
| `geepack` | `geeglm` with `corstr = "exchangeable"` and its own robust covariance | only for `--cluster-method gee` |
| `survey` | `svyglm(..., quasipoisson())` for the design-based rate route | only when a survey design is declared |
| `GLMMadaptive` | optional alternative GLMM engine -- **not implemented in this version** | never; requesting it is a named hard error |

The drafted Methods names only the packages a run actually loaded. An `auto` route that retained
Poisson does not claim MASS; a GEE run does not claim lme4.

Two implementation details worth knowing if you extend this code: `stats::coef()` on a `merMod`
returns a list of per-cluster coefficients rather than the fixed-effect vector (use
`lme4::fixef()`), and `vcov()` on a `merMod` must be coerced with `as.matrix()` before `diag()`.
