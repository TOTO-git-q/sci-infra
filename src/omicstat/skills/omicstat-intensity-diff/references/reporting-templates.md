# Reporting templates

Filled from the actual run; the engine writes `draft/methods_results.md` from these two blocks.

```template methods
Differential abundance of {n_tested} of {n_input} features between {target} (n = {n_target}) and {reference} (n = {n_reference}) samples was tested with {test_sentence}. {transform_sentence} A feature was tested when at least {min_valid} values were observed in each group; {n_untested} features did not meet this and were not tested. Missing values were not imputed. P values were adjusted by the Benjamini-Hochberg procedure across the {n_tested} tested features, and adjusted P < {alpha} was called significant. {class_sentence}
```

```template results
Of {n_tested} tested features, {n_sig} had Benjamini-Hochberg adjusted P < {alpha} ({n_up} higher and {n_down} lower in {target} than in {reference}). The complete table, with raw P, adjusted P and the number of observed values per group, is tables/intensity_full.csv; the canonical feature table is tables/feature_table.csv.
```
