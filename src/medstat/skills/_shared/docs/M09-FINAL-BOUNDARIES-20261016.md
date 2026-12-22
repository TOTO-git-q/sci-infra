# M09 final formal-boundary acceptance (2026-10-16)

This supplement supersedes the pending family/CI decisions in the earlier P1 and display-repair receipts. The original receipts remain historical evidence. All 34 registered engines are covered by representative synthetic scenarios (first six plus 28 P1); this is not a claim that every optional mode is submission-ready.

## Decisions

- Source: [formal 0815Z ruling](https://github.com/TOTO-git-q/topic-exchange/blob/main/coordination/msgs/20261016-0815Z-claude-manifests-and-final-boundaries.md), blob `69fa64735b3a8bda29126ab50ec42cc4ec49a216`.
- Formal vocabulary now includes scatter, box, heatmap, network, balance, funnel and composite. CI is not applicable to balance, funnel, heatmap, network, box or DCA.
- Scatter fitted lines require their own drawn confidence bands and corresponding existing bound values. Point error bars are not a regression-line band. Composite panels are checked separately, with no shared CI waiver.
- Scree, model diagnostics and legacy rug calibration remain diagnostic attachments. Existing estimate curves lacking original CI are explicitly non-submission, never repaired with invented intervals. Both scopes are suite-owned declarations and are excluded from submission lists, with reasons retained.
- Width warnings remain nonblocking. Individual marks, minimum support and all existing privacy restrictions remain independent. Network transitivity box outliers retain study/summary-unit metadata and unknown support; a content pass cannot permit export.

## Actual verification

- Frozen source v20: **300 Python tests and 257 subtests passed, 12 explicit Windows/R4.6 skips, zero failures**. The three real R scatter-capture cases distinguish points, fitted lines and confidence ribbons.
- First six labeled scenarios pass. The 28 P1 scenarios contain **350 artifacts: 204 pass, 122 width warnings, 24 explicit exclusions, zero blocked** under the formal decision.
- 308 P1 and 51 first-six pre-existing non-display CSVs are byte-identical through this metadata re-audit. This count includes QC CSVs and must not be confused with the earlier 176 scientific CSV / 24,747 numeric-cell paired regression, which remains preserved.
- Missing-label verification: 28 content blocks plus five typed CLI refusals; one pre-existing survey audit-only route has no submission artifacts and is reported separately. No silent successful submission without labels.
- Full tested production/test hashes and count-only acceptance are in the adjacent JSON. No model was refitted by this re-audit; no new scientific CI was computed.

## Explicit representative exclusions

| Module | Artifact | Scope | Reason |
| --- | --- | --- | --- |
| competing-risks | figures/cr_km_vs_cif.pdf | non_submission | The existing comparison curves have no confidence bands. |
| competing-risks | figures/cr_km_vs_cif.png | non_submission | The existing comparison curves have no confidence bands. |
| corr-structure | figures/t_scree.pdf | diagnostic_only | Model diagnostic or model-selection display; excluded by the 2026-10-16 final publication decision. |
| corr-structure | figures/t_scree.png | diagnostic_only | Model diagnostic or model-selection display; excluded by the 2026-10-16 final publication decision. |
| did-analysis | figures/t_parallel_trends.pdf | non_submission | The existing parallel-trends mean curves have no confidence bands. |
| did-analysis | figures/t_parallel_trends.png | non_submission | The existing parallel-trends mean curves have no confidence bands. |
| interval-censored-survival | figures/t_turnbull.png | non_submission | The existing Turnbull display has no confidence bands. |
| interval-censored-survival | figures/t_turnbull.pdf | non_submission | The existing Turnbull display has no confidence bands. |
| its-analysis | figures/its_residual_diagnostics.png | diagnostic_only | Model diagnostic or model-selection display; excluded by the 2026-10-16 final publication decision. |
| its-analysis | figures/its_residual_diagnostics.pdf | diagnostic_only | Model diagnostic or model-selection display; excluded by the 2026-10-16 final publication decision. |
| latent-class | figures/lca_class_profiles.pdf | non_submission | The existing class-profile estimates have no confidence intervals. |
| latent-class | figures/lca_class_profiles.png | non_submission | The existing class-profile estimates have no confidence intervals. |
| mendelian-randomization | figures/run1_scatter.pdf | non_submission | SNP point error bars are not confidence bands for the fitted MR lines. |
| mendelian-randomization | figures/run1_scatter.png | non_submission | SNP point error bars are not confidence bands for the fitted MR lines. |
| meta-engine | figures/bubble_ablat.png | non_submission | The existing fitted meta-regression line has no confidence band. |
| meta-engine | figures/bubble_ablat.pdf | non_submission | The existing fitted meta-regression line has no confidence band. |
| missing-data | figures/mi_convergence.png | diagnostic_only | Model diagnostic or model-selection display; excluded by the 2026-10-16 final publication decision. |
| missing-data | figures/mi_convergence.pdf | diagnostic_only | Model diagnostic or model-selection display; excluded by the 2026-10-16 final publication decision. |
| recurrent-events | figures/x_dual_panel.pdf | non_submission | The existing event curves have no confidence bands. |
| recurrent-events | figures/x_annualized_rate.png | non_submission | The cumulative-count panel has no confidence band; a CI in the rate panel cannot cover it. |
| recurrent-events | figures/x_annualized_rate.pdf | non_submission | The cumulative-count panel has no confidence band; a CI in the rate panel cannot cover it. |
| recurrent-events | figures/x_dual_panel.png | non_submission | The existing event curves have no confidence bands. |
| time-dependent-exposure | figures/alias_state_occupation.png | non_submission | The existing state-occupation curves have no confidence bands. |
| time-dependent-exposure | figures/alias_state_occupation.pdf | non_submission | The existing state-occupation curves have no confidence bands. |

Legacy CPM rug calibration remains diagnostic-only in the first-six inventory; its binned calibration is the submission alternative. The inventory is explicit rather than treating excluded artifacts as passing scientific figures.

## Reproduction

Run `python -m pytest mcp` with the supported native R runtime configured. Focused final-boundary tests: `python -m pytest mcp/test_content_final_boundaries.py`. Run `Rscript skills/_shared/tests/test_content_scatter_evidence.R` for real plotting capture. The existing `skills/_shared/tests/replay_m09_p1.py` consumes synthetic CLI directories and verifies paired scientific results and missing-label refusals; see `CONTENT-GATE-M09.md` for the complete representative replay protocol.

This cloud evidence uses isolated R4.5.0. Twelve Windows/R4.6 checks remain explicitly skipped. Production review, editorial width decisions, privacy export decisions and deployment remain external.
