# IA-four-cells

- Data: synthetic 2x2 exposure table with 100 people per cell and event counts 10, 20, 30, 60 in `00,10,01,11` order.
- Engine: unadjusted logistic `run_interaction.R --mode em --recode never`; output `tables/int_interaction_measures.csv`.
- Expected: cell odds `events/(100-events)`; `RERI = OR11 - OR10 - OR01 + 1`, `AP = RERI/OR11`. Tolerance 1e-6.
- Source: Knol MJ et al. Estimating measures of interaction on an additive scale for preventive exposures. *Eur J Epidemiol* 2011;26:433-438, Methods equations for RERI and AP.
- Why independent: direct cell counts and arithmetic in base R, no `glm` or interaction engine function.
