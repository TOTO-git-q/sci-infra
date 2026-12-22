# LC-one-class

- Data: seeded synthetic n=180 sample with three binary (1/2 coded) indicators.
- Engine: `run_lca.R --mode cross_sectional --indicator-scale binary --k-range 1:2 --k-selected 1 --missing complete_case --blrt never`. Output `tables/lc_model_selection.csv`, k=1 row.
- Expected: one-class log likelihood is the sum of three independent Bernoulli log likelihoods at their observed item proportions; BIC = -2 log likelihood + 3 log(180). Tolerance 1e-5.
- Source: Schwarz G. Estimating the dimension of a model. *Ann Stat* 1978;6:461-464, BIC definition; Collins LM, Lanza ST. *Latent Class and Latent Transition Analysis*. Wiley 2010, Ch. 2, local-independence likelihood.
- Why independent: empirical proportions and logarithms in base R, no `poLCA` or engine model-selection function.
