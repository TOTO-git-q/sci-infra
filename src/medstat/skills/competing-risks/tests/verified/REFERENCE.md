# CR-mgus2-cif

- Data: `survival::mgus2` (Mayo Clinic MGUS cohort), with progression coded 1 and death without progression coded 2, complete records for time, status, age, sex.
- Engine: `run_cmprsk.R --objective etiologic --covariates age,sex --exposure age --timepoints 365`. Output `tables/cr_cif_timepoints.csv`, event 1 at time 365.
- Expected: manual Aalen-Johansen update over unique event times: `F1 += S(t-)*d1(t)/Y(t)` and `S(t) *= 1-(d1(t)+d2(t))/Y(t)`; tolerance 1e-8.
- Source: Aalen OO, Johansen S. An empirical transition matrix for non-homogeneous Markov chains based on censored observations. *Scand J Stat* 1978;5:141-150, product-integral estimator; Austin PC et al. Introduction to the analysis of survival data in the presence of competing risks. *Circulation* 2016;133:601-609, cumulative incidence section.
- Why independent: direct risk-set counts and product accumulation in base R, not `tidycmprsk`, `survfit`, or an engine helper.
