# Method notes: SMD formulas, the package matrix, and gtsummary/tableone quirks hit while building this

## SMD formulas (what `tableone::ExtractSmd()` actually computes)

Continuous (not the textbook pooled-SD denominator - the simple mean of the two variances, per
Austin 2009):

```
SMD = (mean1 - mean2) / sqrt((var1 + var2) / 2)
```

Binary (same structure, Bernoulli variance substituted):

```
SMD = (p1 - p2) / sqrt((p1*(1-p1) + p2*(1-p2)) / 2)
```

Weighted (survey/PS-weighting), same structure with weighted moments:

```
SMD_w = (wmean1 - wmean2) / sqrt((wvar1 + wvar2) / 2)
```

3+ groups: `tableone::ExtractSmd()` does **not** return a single generalized (Mahalanobis-style)
SMD - it returns every pairwise SMD plus an unweighted `average` column across all pairs. This
module's `<prefix>_table1.md` shows the `average` column; the full pairwise matrix is in
`<prefix>_smd.csv`. State this explicitly in a table footnote if the paper reports 3+-group SMD -
"SMD" alone is ambiguous between this pairwise-average convention and a generalized multivariate
one, and a reviewer familiar with the Yang & Dalton (2012) generalized-SMD literature may otherwise
assume the latter.

0.1 is a **conventional operating threshold**, not a significance level - it traces to Normand et
al. 2001 (PMID 11297888) and is most often cited via Austin 2009 (doi:10.1002/sim.3697), which
gives the threshold its first real sampling-distribution justification. Some fields use 0.2-0.25
instead; state whichever threshold is actually used and its source in the footnote (this module's
default footnote cites both papers and states the 0.1 default explicitly).

## Why SMD goes through tableone, never gtsummary's own `add_difference(~"smd")`

Confirmed on this machine (gtsummary 2.5.1): `add_difference(everything() ~ "smd")` on a `tbl_summary()`
with a 3-level `by` variable errors with "must have exactly two levels". Using tableone uniformly
for both the 2-group and 3+-group cases avoids stitching together two different SMD engines
mid-project, and is the backend `P0-baseline-table.md` section 4 identifies as the only one that
correctly produces the 3+-group pairwise+average structure at all.

## Test-name translation: `recommend_test()` -> gtsummary alias

`var_typing.R::recommend_test()`'s vocabulary (`independent_t`, `mann_whitney_u`, `anova`,
`kruskal_wallis`, `chi_square`, `fisher_exact`, ...) is this suite's single routing decision;
gtsummary needs specific string aliases, live-checked against
`tools::Rd_db("gtsummary")[["tests.Rd"]]` on this machine (gtsummary 2.5.1) rather than assumed:

| `recommend_test()` outcome | unweighted alias | survey alias |
|---|---|---|
| `independent_t` | `t.test` | `svy.t.test` |
| `mann_whitney_u` | `wilcox.test` | `svy.wilcox.test` |
| `anova` (3+ groups, normal) | `oneway.test` | *no gtsummary alias* -> custom `bt_svy_wald_test()` (`survey::regTermTest(svyglm(...), method="Wald")`) |
| `kruskal_wallis` | `kruskal.test` | `svy.kruskal.test` |
| `chi_square` | `chisq.test` (Yates-corrected) | `svy.chisq.test` (Rao-Scott F) |
| `fisher_exact` | `fisher.test` | *no design-based equivalent* -> falls back to `svy.chisq.test` with a note |

Two deliberate deviations from gtsummary's own zero-config defaults, both because the defaults
silently contradict this suite's routing rules rather than just being a different reasonable
choice:

1. **Every continuous variable's test/statistic/type must be passed explicitly.** `add_p()` with
   no arguments defaults every continuous comparison to `wilcox.test` regardless of distribution
   (confirmed live). Skipping this means a variable this module's own routing says is normal (and
   therefore reports as mean(SD)) would get tested with a rank-based test anyway - the exact
   statistic/test mismatch `P0-baseline-table.md` section 6 lists as reviewer error #3.
2. **Chi-square uses Yates' continuity correction** (plain `chisq.test`), not gtsummary 2.5.1's own
   zero-config default (`chisq.test.no.correct`). This matches what `recommend_test()`'s own
   `test_r_call` field documents as "the" R call for this cell. Either choice is defensible; what is
   not defensible is a paper's Methods section silently describing one while gtsummary computed the
   other - this module picks one, applies it consistently, and states it in the default footnote.

## Custom test function constraint (do not copy this mistake)

A custom `add_p()` test function (this module's `bt_svy_wald_test()`) must return a data.frame/tibble
with **only** the columns gtsummary's `broom::tidy()`-shaped contract actually needs
(`p.value`/`estimate`/`statistic`/`std.error`/`conf.low`/`conf.high`/`method`) - and specifically
must **not** return a `parameter` column that is character in one call and numeric in another.
Confirmed on this machine: including `parameter` (as a character degrees-of-freedom string, e.g.
`"3,14"`) crashes `dplyr::bind_rows()` inside gtsummary's internal `pivot_wider()` with a vctrs
type-combine error the moment `add_p()` is asked to test more than one variable with mixed test
functions in the same call. Dropping the field (report `p.value`/`statistic`/`method` only) fixes
it and loses nothing this module's own test log needs.

## `type=`/`statistic=`/`test=`/`value=` must be UNNAMED lists of formulas

Building these programmatically (one formula per analysis variable, `var ~ "value"` via
`as.formula(paste0(...))`) is natural to accumulate into a NAMED list (`specs$type[["age"]] <- ...`)
for this module's own bookkeeping. Handing gtsummary that named list directly breaks an internal
default-value-assignment helper (`.assign_default_values`) with `the condition has length > 1` -
some internal gtsummary code also calls `names()` on the same object gtsummary expects to read
formula-by-formula, and a named list makes it see the variable name twice. `unname()` immediately
before the four `tbl_summary()`/`tbl_svysummary()`/`add_p()` calls that actually consume these
lists fixes it; the named form stays useful everywhere else in this file (filling in `value_l[[v]]`
by name after `.bt_build_specs()` returns, for instance).

## `by=` and `include=` want different tidyselect idioms, and `by=` warns either way

`include=` wants `tidyselect::all_of(character_vector)` when the variable list is held in a
variable rather than typed literally (standard tidyselect >=1.1.0 deprecation). `by=`, despite
gtsummary's own documentation describing it as accepting "a quoted or unquoted column name",
produces a deprecated-selection warning on this machine whichever way it is spelled (bare string OR
`all_of()`-wrapped) when the name is held in a variable - confirmed by triggering both and reading
which internal `select()` call each warning names. This module passes a bare string and wraps the
two calls that build the table in `suppressWarnings()`, with a comment, rather than chasing a
warning neither documented calling convention actually avoids.

## R/package versions this was built and tested against

R 4.6.0 (2026-04-24 ucrt) - tableone 0.13.2 - gtsummary 2.5.1 - gt 1.3.0 - survey 4.5 -
tidyselect (transitive dependency of gtsummary). Full comparison matrix (tableone vs gtsummary vs
table1 vs furniture, on SMD/survey/missing-row/docx-export support) is in
`research/phase2/P0-baseline-table.md` section 4 - not reproduced here since it does not change
based on how this skill is built, only on which package version is installed.


## Paired / pre-post route and ordered-group trend: the statistical rulings (WP-N2)

Everything below is base R. DescTools, clinfun and coin are used only to cross-check this module's own
arithmetic where they happen to be installed (the container has all three; the native Windows R has none
of them), so the numbers are identical on every platform.

**Paired route** (`scripts/baseline_paired.R`)

- *Routing a continuous pair.* The paired DIFFERENCES (post minus pre) go through `classify_variable()`
  exactly as an ordinary variable does: `|skewness| <= 1` and at least 20 pairs -> approximately normal,
  otherwise skewed (fewer than 20 observations default to skewed, the conservative branch). Normal ->
  mean (SD) in both columns and `stats::t.test(post, pre, paired = TRUE)`; skewed -> median (Q1, Q3) and
  `stats::wilcox.test(post, pre, paired = TRUE, exact = FALSE, correct = TRUE, conf.int = TRUE)`. The
  summary and the test are decided together (the module's coupling rule). Pre/Post summaries use the complete
  pairs only.
- *Signed-rank details.* `exact = FALSE` with continuity correction, as the spec states; the Difference is
  the Hodges-Lehmann estimate (the pseudo-median of the paired differences) with the interval
  `wilcox.test` returns. Zero differences are dropped by the test (counted in the test-log notes); with ties
  R warns that the interval is approximate - the warning text is copied into the notes column.
- *McNemar.* The 2 x 2 table of discordant pairs b (not event -> event) and c (event -> not event). Exact
  binomial test (`binom.test(b, b + c, 0.5)`) when **either** discordant count is below 10 (the spec's
  rule); otherwise the continuity-corrected chi-square (`mcnemar.test(correct = TRUE)`, statistic
  (|b - c| - 1)^2 / (b + c); R applies no correction when b = c). Relation to the module's Fisher rule
  (expected cell count < 5 -> exact): under H0 each discordant cell has expected count (b + c)/2, so the Fisher
  rule would switch at b + c < 10; "either count < 10" is stricter (it switches earlier). The exact test is valid at
  any size, so the stricter rule can only cost a little power, never validity. No discordant pair gives P = 1.
- *Difference for a binary variable.* Risk difference (post minus pre) = (b - c)/n, reported in percentage
  points with the Wald interval from the discordant pairs, `SE = sqrt(b + c - (b - c)^2 / n) / n`, clamped to
  [-1, 1] (Fleiss, Levin and Paik, *Statistical Methods for Rates and Proportions*, matched-pairs chapter). The
  Wald interval for paired proportions has poor coverage when b + c is small or the difference is large;
  Newcombe's MOVER-R interval is the better choice there (not implemented; the spec asks for Wald).
- *More than two levels: Bowker's symmetry test.* `B = sum over i < j of (n_ij - n_ji)^2 / (n_ij + n_ji)` on
  as many df as there are symmetric pairs with `n_ij + n_ji > 0`. Verified here: base R's
  `mcnemar.test()` on a k x k table IS this statistic (same value, same df) **but returns NaN as soon as
  one symmetric pair of cells is empty**, and DescTools 0.99.60 exports no `BowkerTest`; so Bowker is computed
  by `bt_bowker_test()` (equal to `mcnemar.test()` whenever every pair is non-empty - asserted in the smoke
  test - and finite otherwise, with the df reduced to the non-empty pairs). No single difference is defined for
  a multi-level variable, so the Difference cell is `--`.
- *Level order and the shown level.* A binary variable shows the last level in factor/sorted-value order, as
  `--dichotomize` does (`.bt_pick_level()`), stated in the row label ("Smoker: 1"); McNemar and the Wald
  difference are about that level. `--level-labels` applies to the pre and the post column alike (key = the pre
  column name in the wide format).
- *Confidence level.* `1 - alpha` (95% by default); the column header and the footnote state it.

**Trend route** (`scripts/baseline_trend.R`)

- *Scores.* The declared `--strata-order` positions 1..k, applied to the strata AFTER `--level-labels`.
  The order is mandatory because a trend across levels in alphabetical order is a test nobody asked for;
  it also orders the table columns.
- *Cochran-Armitage.* `stats::prop.trend.test(x, n, score = 1..k)`, a 1-df chi-square without continuity
  correction; identical to `DescTools::CochranArmitageTest` (asserted when DescTools is installed) and to the
  hand formula `(sum(s x) - p sum(s n))^2 / (p q (sum(n s^2) - (sum(n s))^2 / N))` (asserted always). For a
  two-level variable the P does not depend on which level is the "event".
- *Jonckheere-Terpstra.* `JT = sum over group pairs i < j of #(x_j > x_i) + 0.5 #(ties)`, null mean
  `(N^2 - sum n_i^2) / 4`, variance by Hollander and Wolfe (1999) sec 6.2 **with the tie terms**, two-sided P
  from the normal approximation, no continuity correction, no exact distribution. DescTools and clinfun (checked
  by reading their code) use the variance WITHOUT the tie correction even when the data have ties; the corrected
  variance was verified against a 10,000-permutation variance in the smoke test (tied integer data: permutation
  5252, tie-corrected 5236, no-tie 5720 in the scratch probe). The no-tie variant of this module's own code
  reproduces the package P exactly and is what the runtime cross-check compares against. The test is rank-based
  even when the row is summarised as mean (SD): it tests a monotone stochastic ordering, not a trend in means.
- *Linear-by-linear association.* `M2 = (N - 1) r^2` on 1 df, r = Pearson correlation of the group score and
  the category score; equals `coin::lbl_test` and `DescTools::MHChisqTest`. The category scores are the
  positions of the levels in the displayed order (numeric order for numeric codes). That is only a scale when the
  categories are ordinal, so BT-26 fires for nominal variables.
- *Survey design.* `survey::svyglm(y ~ score)` on the design the table used (quasibinomial for binary,
  gaussian for continuous, gaussian on the level-position score for a categorical variable with more than two
  levels - the design-based analogue of the linear-by-linear statistic, a ruling the spec did not settle) and
  `regTermTest(method = "Wald")` on the score, design degrees of freedom. The score is added with `update()` to
  the design that `build_design()` + `safe_domain()` produced, never to a row-filtered copy.
- *No multiplicity adjustment* on the trend column; `--p-adjust` still adjusts only the ordinary P column.
