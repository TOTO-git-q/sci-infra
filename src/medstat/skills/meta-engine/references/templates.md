# Reporting templates

Source: `research/phase2/P2-meta-engine.md` sec 11, implemented in `scripts/meta_report.R`
(`build_methods_draft()`, `build_results_draft()`, `build_legends_draft()`, plus
`report_engine.R`-registered templates prefixed `me.` for the fixed refusal/limitation
sentences). Every `{slot}` in every sentence below is filled from the SAME fitted object that
produced every table and figure in the same run (`results.json` is the single source of truth).

## Methods (sec 11.1, M-1..M-9)

Nine short paragraphs, assembled conditionally on `--input`/`--design`/what analyses ran:
effect measures and data preparation; the pooling model (pairwise or single-arm variant);
heterogeneity methods; subgroup/meta-regression (only if requested); sensitivity analyses
(pairwise only); small-study effects (pairwise only); zero-cell handling (binary-2x2 only); a
software statement with R/package versions read back from the actual session.

## Results headline sentences (sec 11.2-11.4)

**Pairwise:** `Pooling {k} studies ({n} participants, {events} events), the summary {measure}
was {est} (95% CI {lo} to {hi}; {p}; I-squared = {i2}%, 95% CI {i2lo}% to {i2hi}%; tau-squared =
{tau2}; 95% prediction interval {pi_lo} to {pi_hi}).` -- followed, for RR/OR, by an absolute-
effect sentence (events per 1000, from the pooled control-group risk) and, if `--report both`,
the Mantel-Haenszel common-effect estimate alongside.

**Single-arm:** `The pooled {outcome} across {k} studies ({n} participants, {cases} cases) was
{pct}% (95% CI {lo}% to {hi}%; 95% prediction interval {pi_lo}% to {pi_hi}%). Reported {outcome}s
in the individual studies ranged from {min}% to {max}% (median {med}%). I-squared was {i2}%; ...`
-- deliberately does NOT apply the Cochrane I2 interpretation bands (Migliavaca 2022,
PMID 35088937), leaning on the prediction interval and observed study range instead.

## Fixed refusal / limitation sentences (sec 11.6) -- byte-identical every time

These ten sentences are registered as `report_engine.R` templates (`me.refusal.*`) precisely so
they are never re-typed with a word changed: `bias_low_k`, `pi_low_k`, `singlearm_bias`,
`trimfill_het`, `metareg_underpowered`, `subgroup_small_k`, `k_small`, `k1`, `boundary`,
`doublezero`, `bias_inconsistent`. Full text of each lives in `scripts/meta_report.R`'s
`.me_register_templates()`, copied verbatim from the spec's own sec 11.6 table -- this file
does not duplicate the wording a second time to avoid the two copies drifting apart.

## Figure legends (sec 11.5)

Main forest plot, single-arm forest plot, contour-enhanced funnel plot, leave-one-out forest
plot, meta-regression bubble plot -- each legend's heterogeneity clause is the SAME string
`.me_het_sentence()` produces for the figure's own `text.addline1=` (P2 MUST #19): the graphic
and the caption can never state two different I2/tau2/Q numbers because they are built from one
function call, not two independently-formatted ones.

## Table shells (sec 11.7)

Table 1 (study characteristics), Table 2 (summary estimate + heterogeneity), Table 3
(subgroup, conditional), Table 4 (sensitivity -- Primary/Paule-Mandel/DerSimonian-Laird/
Hartung-Knapp/common-effect/Peto/excluding-high-ROB/trim-and-fill), Table 5 (small-study
effects, k>=10 only, all nine tests for audit with the pre-specified one flagged).
