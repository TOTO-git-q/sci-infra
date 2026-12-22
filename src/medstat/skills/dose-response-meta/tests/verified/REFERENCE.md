# DR-linear-exact

- Data: four synthetic studies, each with doses 0/1/2 and true log RR `0.08*dose`; study-specific log-scale CI widths are supplied in the extraction table.
- Engine: binary dose-response meta-analysis, linear, two-stage, independent covariance, one dose unit. Output `tables/drmeta_pooled_trend.csv`.
- Expected: within-study weighted through-origin slope `sum(w*dose*logRR)/sum(w*dose?)`, with `w=1/SE?` and `SE` recovered from log CI width; all four slopes are equal, so every positive-weight pooled estimator must give `exp(mean(slopes))`. Tolerance 1e-5.
- Source: Greenland S, Longnecker MP. Methods for trend estimation from summarized dose-response data. *Am J Epidemiol* 1992;135:1301-1309, linear trend; Crippa A et al. A dose-response meta-analysis framework. *Stat Methods Med Res* 2019;28:1579-1596, two-stage model.
- Why independent: direct weighted sums in base R, no `dosresmeta` or engine trend fit.
