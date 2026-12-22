# CM-linear-path

- Data: deterministic seeded synthetic binary exposure, continuous mediator and outcome (n=400).
- Engine: `run_mediation.R --ytype linear --em-interaction false --evalue false`. Output `tables/mediation_effect_decomposition.csv`.
- Expected: `a` from the two-column mediator normal equation, direct effect `c'` and mediator coefficient `b` from the three-column outcome normal equation; natural indirect `a*b`, total `c'+a*b`. Tolerance 1e-5.
- Source: Baron RM, Kenny DA. The moderator-mediator variable distinction in social psychological research. *J Pers Soc Psychol* 1986;51:1173-1182, pp. 1176-1177, linear path decomposition; VanderWeele TJ. *Explanation in Causal Inference*. Oxford 2015, Ch. 2.
- Why independent: base-R cross-product normal equations, no `regmedint`, `cmaverse`, `mediation`, `lm`, or engine functions.
