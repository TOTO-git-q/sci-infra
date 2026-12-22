# Self-controlled verified case

SC-V1 uses the SCCS package's `itpdat` worked example (MMR and idiopathic thrombocytopenic purpura). It runs `run_selfctrl.R` with day 0 through day 42 divided into three windows, age cutpoints 427,488,549,610,671, and reads `tables/s_main_results.csv`.

| Quantity / field | Independent expectation | Tolerance |
|---|---|---|
| `risk_15_28_events` / second risk-window `n_events` | Count of `itp` times from `mmr+15` through `mmr+28` | 0 |
| `all_events` / sum of `n_events` | `sum(!is.na(itpdat$itp))` | 0 |

Source: closed-form raw event-window counts in base R, using the SCCS package's documented `itpdat` fields. The [SCCS reference manual](https://stat.ethz.ch/CRAN/web/packages/SCCS/SCCS.pdf), `itpdat` and `standardsccs` examples, defines the event and vaccination times and the `expogrp=c(0,15,29)` window boundaries. Neither expectation invokes the engine's SCCS fitting path. This case checks classification and accounting, not the relative-incidence estimate.
