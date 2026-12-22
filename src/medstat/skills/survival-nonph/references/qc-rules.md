# QC guardrail rules (NP-01 .. NP-11)

Source: `research/phase2/P2-survival-nonph.md` sec 13.3 (MUST) / sec 13.4 (NEVER). Every rule
below corresponds to a specific, previously-measured defect - see `references/troubleshooting.md`
for the numbers behind each one.

Blocking set (withholds `draft/methods.md`/`draft/results.md` unless `--force`): **NP-05, NP-06,
NP-08**. The other seven rules are reported in `qc/*_warnings.md` but never withhold output -
most of them describe guarantees this module's engine enforces mechanically (arm coding, split
formula shape, the adjusted-RMST sign self-check), so a "[TRIGGERED]" state on one of those in
practice means the run already stopped earlier with a hard `MS_*` error; the QC row exists so a
provenance reader can audit that the guarantee actually held for a given run, not just assume it.
Each field `run_nonph.R` feeds into `qc_ctx` for these rules is evidence read back from what the
run actually did (a call counter incremented inside `rmst_check_arm()`, whether
`adjusted_curves_rmst()`/`ph_wald_design()` returned an object, an attribute
`rmst_weighted()`/`milestone_weighted()` attach, the interaction test's own recorded method) - see
`references/troubleshooting.md`'s "QC guardrail: what triggered actually measures" section for
where each one is computed and the failure mode (a hardcoded literal, or a restatement of the
rule's own relevance condition) this replaced.

NP-05/NP-06 are also enforced earlier and harder, as `MS_MISSING_TAU`/`MS_MISSING_PRIMARY` errors
at CLI argument parsing in `run_nonph.R` - a normal CLI run can never reach the QC stage with
either missing. They remain in this table as defense-in-depth for a programmatic caller that
constructs `qc_ctx` directly (bypassing argument parsing), not as the sole enforcement point.

| ID | Severity | Blocks | What it checks |
|---|---|---|---|
| NP-01 | high | no | `rmst_check_arm()` ran before every `survRM2::rmst2()` call (2-group, `{0,1}`-coded exposure). `rmst2()` silently drops any group past the first two rather than erroring (P2 sec 4.5). |
| NP-02 | high | no | When the G-formula adjusted-curve route (`adjustedCurves`) is used: >=200-point time grid, `bootstrap=TRUE`, explicit `group_1`/`group_2`, and the independent trapezoidal sign self-check all passed (P2 sec 4.6). |
| NP-03 | high | no | Under a declared complex survey design, the formal PH judgment came from `ph_wald_design()` (design-based Wald), never from `cox.zph()` on a `svycoxph` object, which returns an uninformative near-null result even on a real, large violation (P2 sec 8.1). |
| NP-04 | medium | no | `--zph-magnitude-threshold` is recorded in `provenance/` whenever a PH classification is produced (P2 sec 1.3's engineering default is not a literature value and must always be traceable). |
| NP-05 | high | **yes** | `--tau`, `--tau-rationale`, and the unconditional tau-sensitivity table are all present before an RMST result is reported (P2 sec 4.2 - three independent methodological sources require tau to be prespecified with a stated clinical justification). |
| NP-06 | high | **yes** | `--primary` is explicitly `cox`/`rmst`/`piecewise` - there is no default, and the engine never substitutes one analysis for another (P2 sec 2.3, the Freidlin & Korn position on RCT-style predesignation). |
| NP-07 | medium | no | When a landmark analysis is run, the drafted text carries the "conditional on being event-free at" phrase (P2 sec 3.2) - a landmark conclusion only holds for the subset alive/event-free at the landmark time. |
| NP-08 | high | **yes** | Every weighted RMST/milestone standard error in the run came from the pseudo-observation + `svyglm()` route, never `survfit(weights=)$se(rmean)`, which understates the true design-based SE by roughly 50-fold (P2 sec 8.3). |
| NP-09 | high | no | When the survival curves cross within follow-up, the drafted text does not present a bare hazard ratio without the required caveat - a single HR is not a valid summary when the effect reverses direction (P2 sec 1.3 highest-severity row / sec 2.3). |
| NP-10 | medium | no | The design-based interaction-with-time test used explicit per-period dummy variables (`build_period_dummies()`), never `exposure*period` directly in a `svycoxph` formula, which is not identifiable and fails with an unrelated-looking Lapack singularity error (P2 sec 3.3). |
| NP-11 | medium | no | A piecewise period with no events in one exposure arm (or a coxph "coefficient may be infinite" / non-convergence fit) is reported as not estimable (HR/CI/P = NA with a note) instead of the boundary value coxph prints (HR ~ 0, CI 0-Inf, P ~ 0.99); this row lists such periods. |

## Descriptive Kaplan-Meier route (`--primary descriptive`): KM-01 .. KM-03

Evaluated in `qc/*_km_warnings.{md,csv}` (never mixed into the NP-01..NP-11 table, which belongs to the
Cox/RMST/piecewise route).

| Rule | Severity | Blocking | What it checks |
|---|---|---|---|
| KM-01 | medium | no (warning; only the internal-audit failure below blocks) | A group's median survival was not reached (the curve stays above 50%). Tables print `NR` for that median and for any interval limit not reached, never a number; the rule also audits that every such median cell really printed `NR`. A median difference cannot be stated; the survival at fixed times, RMST and the log-rank test carry the comparison. The drafted Results print the median as "not reached (NR)" with the survival at the reported fixed times beside it and say that a difference in medians is not stated; the tables, figure and draft are all produced (an unreached median is routine in a low-event group, so it does not withhold the draft). The one blocking case is the audit itself failing - a not-reached median that printed as a number, which the CLI cannot produce. |
| KM-02 | medium | no | Fewer than 10 events in at least one group: medians, fixed-time survival and the crude HR are imprecise or unstable; the message names the groups and counts. |
| KM-03 | medium | no | The proportional-hazards screen (the module's own `cox.zph()` Schoenfeld diagnostics, primary transform `--zph-transform`; under a declared survey design the design-based Wald test for two groups, the weighted screening test otherwise) gave P < 0.05. The log-rank P is then reported with the Peto-Peto companion, the drafted text says the curves may cross (and says they did when `detect_survival_curve_crossing()` found a crossing), and the tests table footnote points to `--primary rmst|piecewise|cox` and `--engine rp`. |

## Reading a blocked run

A blocked draft is not a bug - it means one of the three non-negotiable inputs (a pre-specified
`tau`/`tau_rationale`, or an explicit `--primary`) was missing, or (structurally, should be
unreachable via this module's own CLI) a weighted SE contract was violated somewhere downstream.
Fix the underlying gap, or re-run with `--force` once you have made a deliberate decision to
proceed anyway - the override is recorded in `provenance/*_spec_used.yaml`
(`force_override_used: TRUE`), never taken silently.

## Why NP-01/02/03/08/09/10 almost never actually trigger via the CLI

This module's engine (`scripts/nonph_core.R`) enforces these guarantees by construction rather
than by a downstream check: `rmst_check_arm()` is called unconditionally before every `rmst2()`
invocation; `adjusted_curves_rmst()` always builds its own >=200-point grid and forces
`strata(exposure)` in the outcome model; `ph_wald_design()`, not a raw `cox.zph()`, is the only
code path that produces a survey-weighted PH judgment; `forbid_survfit_weighted_se()` exists so
the banned SE can never even be constructed; `build_period_dummies()` is the only code path that
builds a survey-weighted interaction-with-time test. A "[TRIGGERED]" row on one of these in a real
run's `qc/*_warnings.md` would mean either a direct call into `scripts/nonph_core.R` bypassed
`run_nonph.R` entirely, or a genuine engine regression - either way, worth investigating
immediately rather than overriding with `--force`.
