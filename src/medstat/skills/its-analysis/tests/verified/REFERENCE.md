# ITS-segmented-OLS

- Data: synthetic 48-month series from January 2000, intervention at January 2002 (month 25), with a known level and slope shift and small deterministic residual.
- Engine: continuous segmented regression, same-period intervention, no seasonality, OLS SE. Output: `tables/its_segmented_estimates.csv`.
- Expected: coefficients of `X=[1,time,post,max(0,time-25)]` obtained via `solve(X'X,X'y)` in base R. Checks pre-trend and slope change with tolerance 1e-8.
- Source: Bernal JL et al. Interrupted time series regression for the evaluation of public health interventions: a tutorial. *Int J Epidemiol* 2017;46:348-355, segmented regression equation and Figure 2; [open text](https://pmc.ncbi.nlm.nih.gov/articles/PMC5407170/).
- Why independent: the runner uses explicit normal equations, never the engine's segmented fitting functions or `lm`.
