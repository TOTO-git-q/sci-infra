# Reporting templates (verbatim, English only)

Source: `research/phase2/P2-network-meta.md` sec 11. Registered in `scripts/nma_report.R`'s
`.nma_register_templates()` via `_shared/scripts/report_engine.R`'s `declare_template()`/`fill()`
(placeholders here use `{}` per the spec's own prose notation; the actual registered templates use
`{{slot_name}}`, `report_engine.R`'s convention). Every number reaching these templates comes from
the single fitted `netmeta` object (`scripts/nma_core.R`) - never recomputed separately for the
draft.

## Methods (`nma.methods.*`)

`nma.methods.model` -- We performed a frequentist random-effects network meta-analysis within a
graph-theoretical framework, which combines direct and indirect evidence for all `{n_treatments}`
interventions simultaneously. Treatment effects are reported as `{effect_label}` with 95%
confidence intervals. Between-study heterogeneity was estimated with the DerSimonian-Laird
estimator and assumed to be common across all comparisons in the network.
(Model outcome: Rucker, *Res Synth Methods* 2012;3:312-24, PMID 26053424.)

`nma.methods.data_contrast` -- Effect estimates and standard errors were extracted at the contrast
level for every pairwise comparison reported in each trial. For multi-arm trials, all within-trial
pairwise comparisons were included and the correlation induced by the shared control arm was
accounted for by reducing the weight assigned to each of these comparisons.
(Multi-arm handling: Rucker & Schwarzer, *Stat Med* 2014;33:4353-69, PMID 24942211.)

`nma.methods.data_arm` -- Arm-level data (events and participants per arm) were converted into all
within-trial pairwise contrasts before analysis. A continuity correction of 0.5 was applied only to
trials containing a zero cell.

`nma.methods.transitivity` -- The transitivity assumption was assessed conceptually rather than
statistically, by tabulating the distribution of the following potential effect modifiers across
the direct comparisons contributing to the network: `{modifier_list}`. Network meta-analysis is
valid only if these characteristics are similarly distributed across the different types of direct
comparison. (Jansen & Naci, *BMC Med* 2013;11:159, PMID 23826681.)

`nma.methods.transitivity_not_assessed` (used when `--modifiers` is empty) -- **[TRANSITIVITY NOT
ASSESSED]** No potential effect modifiers were supplied for this run...

`nma.methods.consistency` -- Consistency between direct and indirect evidence was evaluated
globally with the design-by-treatment interaction model and locally by separating direct from
indirect evidence for every comparison informed by both (node-splitting, `{method_name}` method).
Local inconsistency was additionally displayed in a net heat plot.
(Higgins et al., *Res Synth Methods* 2012;3:98-110, PMID 26062084; Dias et al., *Stat Med*
2010;29:932-44, PMID 20213715; Krahn et al., *BMC Med Res Methodol* 2013;13:35, PMID 23496991.)

`nma.methods.ranking` (A2's real sentence style, PMID 31474542) -- To rank treatments, we used
P-scores, which measure the extent of certainty that a treatment is better than another treatment,
averaged over all competing treatments. P-scores range from 0 to 1 and are the frequentist
analogue of the surface under the cumulative ranking curve (SUCRA); rankings are presented
alongside, and never in place of, the corresponding effect estimates and confidence intervals.
(Rucker & Schwarzer, *BMC Med Res Methodol* 2015;15:58, PMID 26227148; Salanti et al., *J Clin
Epidemiol* 2011;64:163-71, PMID 20688472.)

`nma.methods.smallstudy` -- Small-study effects were examined with a comparison-adjusted funnel
plot in which treatments were ordered `{order_rationale}`, together with Egger's regression test
applied to the comparison-adjusted effect estimates.
(Chaimani et al., *PLoS One* 2013;8:e76654, PMID 24098547.)

`nma.methods.heterogeneity` -- Heterogeneity was quantified by the between-study variance
tau-squared and by I-squared computed as (Q - df)/Q from the total Q statistic of the network.

`nma.methods.software` -- All analyses were performed in R version `{r_version}` using the
netmeta package version `{netmeta_version}`.
(Balduzzi et al., *J Stat Softw* 2023;106(2):1-40, DOI 10.18637/jss.v106.i02.)

`nma.methods.reporting` -- This network meta-analysis is reported in accordance with the PRISMA
extension statement for network meta-analyses.
(Hutton et al., *Ann Intern Med* 2015;162:777-84, PMID 26030634.)

## Results (`nma.results.*`)

`nma.results.geometry` -- The evidence network comprised `{k}` trials contributing `{m}` pairwise
comparisons among `{n_treatments}` interventions across `{d}` distinct designs. `{n_direct}` of the
`{n_possible}` possible pairwise comparisons were informed by direct evidence; `{n_multiarm}`
trials had more than two arms.

`nma.results.primary` -- Compared with `{reference_label}`, `{treatment_label}` was associated
with `{estimate_ci}` (`{effect_label}`).

`nma.results.heterogeneity` -- Between-study heterogeneity was `{heterogeneity_word}`
(tau-squared `{tau2}`, I-squared `{i2}`%, 95% CI `{i2_lo}`% to `{i2_hi}`%). `{heterogeneity_word}`
in {low (I2<25%), moderate (25-50%), substantial (50-75%), considerable (>=75%)}.

`nma.results.prediction` -- The 95% prediction interval for `{treatment_label}` versus
`{reference_label}` was `{pi_lo}` to `{pi_hi}`, indicating the range of effects expected in a
future comparable trial.

`nma.results.consistency_ok` -- ...gave no evidence of global inconsistency... Node-splitting
showed no comparison in which direct and indirect estimates differed materially...

Template choice is keyed on global_sig x any(local_sig) (D4): neither -> `consistency_ok`; global only -> `consistency_conflict`; local only -> `consistency_local_only`; both -> `consistency_both`; no local evaluation -> `consistency_global_no_local`. The global test is the design-by-treatment interaction test under the PRIMARY model (D3: random -> `decomp.design()$Q.inc.random`).

`nma.results.consistency_conflict` (global only; NM-07 all-vs-none) -- ...indicated global inconsistency
..., whereas node-splitting did not identify any single comparison... A global test of incoherence
should not be used to judge incoherence at the level of individual comparisons, and the two
findings are therefore reported together rather than reconciled...
(Brignardello-Petersen et al., *J Clin Epidemiol* 2018;93:36-44, PMID 29051107.)

`nma.results.consistency_local_flag` (used per NM-06-flagged comparison) -- For
`{comparison_label}`, the direct estimate (...) and the indirect estimate (...) differed (...).
Both estimates are reported alongside the network estimate (...), and the certainty of the
evidence for this comparison was rated down for incoherence.

`nma.results.star_network` (used when NM-10 fires, in place of any consistency-test sentence) --
Because the network contained no closed loops, the consistency assumption could not be evaluated
statistically; all estimates for comparisons without head-to-head trials rest entirely on the
transitivity assumption.

`nma.results.transitivity` -- The distribution of `{modifier_list}` across the direct comparisons
is shown in Table `{table_no}`. `{transitivity_sentence}` -- exactly one of two fixed sentences
(similar distribution -> supports transitivity; uneven distribution -> names the modifier and the
design-level spread), never free text.

`nma.results.ranking` (A3's real sentence style, PMID 34376515) -- Interventions were ranked
according to their P-score. `{top_label}` had the highest P-score (...), followed by
`{second_label}` (...) and `{third_label}` (...). P-scores... do not by themselves establish
superiority: the confidence intervals for `{top_label}` versus `{second_label}` (...)
`{overlap_clause}`.

`nma.results.ranking_caution` (mandatory, cannot be turned off) -- Treatment rankings derived from
network meta-analyses carry substantial imprecision, and the highest-ranked intervention is
frequently not the truly best one; rankings should therefore be read together with the effect
estimates, their confidence intervals, and the certainty of the evidence.
(Trinquart et al., *Ann Intern Med* 2016;164:666-73, PMID 27089537 -- verbatim from the abstract:
"Treatment rankings derived from network meta-analyses have a substantial degree of imprecision.")

`nma.results.smallstudy_done` / `nma.results.smallstudy_skipped` (NM-12's fixed skip sentence
below 10 study-comparisons) -- Small-study effects were not formally assessed because fewer than
10 study-comparisons contributed to the network.

`nma.limitations.default` -- Estimates for comparisons not informed by head-to-head trials rely on
the transitivity assumption, which cannot be verified statistically. `{inconsistency_clause}`
`{ranking_clause}` Certainty in the network estimates was not formally graded in this analysis; a
CINeMA or GRADE assessment is recommended before the results are used for decision-making.
(CINeMA: Nikolakopoulou et al., *PLoS Med* 2020;17:e1003082, PMID 32243458.)

## Table footnotes (`nma.table.*`) and figure legends (`nma.legend.*`)

See `scripts/nma_report.R` for the full registered text of
`nma.table.network_estimates_footnote`, `nma.table.league_footnote`,
`nma.table.transitivity_footnote`, and `nma.legend.{netgraph,forest,rankogram,netheat,funnel,
transitivity}` -- all transcribed verbatim from P2-network-meta.md sec 11.3/11.4.

## Forbidden wording (mechanically scanned, `scripts/nma_core.R`'s `NMA_FORBIDDEN_RANKING_PATTERNS`
and `NMA_FORBIDDEN_P_PATTERNS`)

| Banned | Correct form |
|---|---|
| `P = 0.000`, `P = <0.001`, `< 0.0001` (netmeta's own print string) | `P<0.001` via `_shared`'s `fmt_p()` |
| "X was the best treatment" / "the optimal intervention" | "X had the highest P-score ({v}); see the confidence intervals in Table {n}" |
| "X showed the most significant improvement" | "X was associated with {est} ({ci}) and had the highest P-score ({v})" |
| "the network was consistent" (star network) | "the consistency assumption could not be evaluated statistically" |
| "SUCRA proved X superior to Y" | "X ranked above Y (P-scores {a} vs {b}); the estimate for X versus Y was {est} ({ci})" |
| "transitivity was satisfied / tested" | "the distribution of effect modifiers was tabulated and appeared similar across comparisons" |
| Raw treatment code (`plac`, `rosi`, ...) in prose/legend/`.md` table | Display label via `--labels`/`--labels-file` (`.csv` always keeps the raw code) |
| "I2 = 81.4%" with no definition | "I-squared, computed as (Q - df)/Q, was 81.4% (95% CI 72.0% to 87.7%)" |

The `NM-09` scanner is negation-aware: it does not flag the module's own mandatory caution
sentence ("...the highest-ranked intervention is frequently NOT the truly best one...") even
though it contains both a rank word and a "best" word in the same sentence - see
`scripts/nma_core.R`'s `NMA_FORBIDDEN_RANKING_PATTERNS` comment for the exact construction and
`tests/run_smoke_test.R` section 13 for the regression test that would catch this breaking again.
