# HCE-parachute-counts

- Data: the fixed count fixture from this repository's hierarchical-endpoints smoke test (anchor A), with three ordered components. Treatment wins are 38,781/16,438/47,867; control wins are 37,225/14,664/15,208; arm sizes are 462/460. The provenance of those counts as published trial data was not independently checked here; the numerical oracle is the formula applied to the stated counts.
- Engine: `run_hce.R --analysis win-ratio --format counts`, output `machine/hce_results.json`, `win_statistics`.
- Expected: win ratio `sum(treatment wins)/sum(control wins)` and net benefit `(treatment wins-control wins)/(462*460)`, computed in base R. Tolerance 1e-8.
- Source: Pocock SJ et al. The win ratio: a new approach to the analysis of composite endpoints in clinical trials based on clinical priorities. *Eur Heart J* 2012;33:176-182, Methods definition of win ratio; [method summary](https://academic.oup.com/ehjacc/article/12/1/74/6986031). The runner checks the count-table arithmetic.
- Why independent: direct sums and division of source counts; no `wins` or engine helper call.
