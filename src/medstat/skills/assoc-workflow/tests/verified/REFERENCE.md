# AW-linear-slope

- Data: synthetic 90-row continuous `x`, with `y = 5 + 0.7*x + sin(row)/3`.
- Engine: `run_assoc.R --model linear --exposure x --outcome y --quantiles 3 --force`. Output: `tables/assoc_model_progression.csv`, model1 continuous `x` row.
- Expected: ordinary least-squares slope `sum((x-mean(x))*(y-mean(y)))/sum((x-mean(x))?)`; tolerance 1e-8.
- Source: NIST/SEMATECH e-Handbook, [Linear Least Squares Regression](https://www.itl.nist.gov/div898/handbook/pmd/section1/pmd141.htm), normal-equation slope.
- Why independent: direct cross-products in base R, without calling the engine's `assoc_fit`, `lm`, or table construction.
