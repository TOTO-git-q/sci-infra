# QC rules (IA-01 .. IA-13)

Implemented in `scripts/interaction_qc.R::run_qc()`. Source:
`research/phase2/P1-interaction-analysis.md` section 10's QC rule table, plus IA-13 (added after
this module's own build-time audit, see `tests/audit-findings.md` B-05).

**Blocking set: IA-01, IA-02, and IA-13.** IA-01/IA-02 are the two rules the source report
explicitly marks "(default withholds the draft)"; IA-13 was added for the same reason (see
below); every other rule is "high" or "medium" severity but non-blocking - reported in
`qc/*_warnings.md`, never silently dropped. This mirrors `assoc-workflow`'s own documented
resolution of the same "not every high-severity row blocks" ambiguity (see that module's
`references/qc-rules.md`).

| ID | Severity | Blocking | Triggers when |
|---|---|---|---|
| IA-01 | High | **Yes** | The additive-scale measures (RERI/AP/SI) could not be computed at all. Should be unreachable in normal operation (the engine always attempts both scales) - a safety net, not the expected path. |
| IA-02 | High | **Yes** | The doubly-unexposed cell is not the lowest-risk of the four cells, and `--recode never` was given. RERI/AP are not interpretable on this reference category (Knol et al. 2011) and can change sign once correctly recoded. |
| IA-03 | Medium | No | SI's denominator, `(OR10-1)+(OR01-1)`, is close to zero (`< 0.2` in absolute value). SI is technically computable but numerically unstable - Knol & VanderWeele's own worked example has this (SI=5.38 in their Table 4, not itself discussed in their prose). |
| IA-04 | High | No (enforced earlier as a hard error) | `--mode interaction` without `--covars-b` stops the run before this QC report is ever generated (`MS_MISSING_FIELD`); this row documents that the requirement was satisfied, for auditability. |
| IA-05 | High | No | Weighted (or plain) outcome prevalence exceeds 20% and `--sampling incidence_density` was not declared - the field-convention OR can meaningfully exaggerate RERI/AP/S once the outcome is not rare. An RR-scale sensitivity table is auto-generated when this triggers. |
| IA-06 | Medium | No | Prevalence is 10-20% - a milder version of IA-05. |
| IA-07 | High | No | RERI/AP/SI disagree on statistical significance (one measure's CI excludes its null value while another's does not). All three are different parameterisations of the same null hypothesis and should agree in direction; two real published NHANES papers (PMID 39373628, PMID 37069558) show this exact disagreement while still claiming "significant interaction". |
| IA-08 | High | No | The draft uses synergy/synergistic language while the additive scale could not be computed (see IA-01) - a synergy claim in the biological sense is an additive-scale statement. |
| IA-09 | High | No | The draft describes a "joint effect"/"combined effect" (the OR11 cell) without mentioning RERI nearby - joint categories are not the same statement as interaction (PMID 38680942). |
| IA-10 | High | No | A bare within-stratum significance contrast ("significant in X but not in Y") with no interaction-test mention nearby - the difference-in-significance fallacy. |
| IA-11 | High | No | The AP sentence in the draft reads "of all cases"/"cases were caused by the interaction" - the documented over-generalisation (see `references/reporting-templates.md`). |
| IA-12 | High | No | Optional: this run's `model_spec_hash` does not match a companion `assoc-workflow` run's hash, supplied via `--assoc-model-spec-hash`. Only checked when that flag is given. |
| IA-13 | High | **Yes** | At least one Knol-table cell is empty, has fewer than 10 total participants, has a non-finite confidence-interval bound, or has a fitted ratio more extreme than 1e3 (or its reciprocal 1e-3) - a hallmark of complete/quasi-complete separation. A converged `glm()`/`coxph()` fit does not rule this out. |

**IA-08..IA-11 scan a USER-SUPPLIED draft, not this engine's own output.** Pass `--scan-draft
PATH` to check your own manuscript text; without it, these four rules report "not applicable" -
this engine's own generated Methods/Results text is written to satisfy this module's own house
style and can never itself trigger any of the four flagged phrasings (see
`tests/audit-findings.md` B-09 for how this was discovered: 11 real runs, 0 triggers, because the
scanned text was always the engine's own guaranteed-safe prose).

## Why IA-01/IA-02/IA-13 block and the rest do not

IA-01, IA-02, and IA-13 are the conditions under which the numbers this module would otherwise
print are not just imprecise but **not about the question being asked** - a failed additive
computation means half of Knol & VanderWeele's required report is simply absent, an unrecoded,
non-lowest-risk reference means RERI/AP can have the wrong sign entirely (a real, reproduced
reversal, see `references/method-notes.md`), and a sparse/separated cell means the point
estimate is an artifact of near-empty data rather than a precise-but-legitimate number (a real,
reproduced case: an OR of 1,496,931.28 with an infinite CI bound, propagating into a RERI of
-2,015,353.03 with no other warning anywhere - see `tests/audit-findings.md` B-05). Every other
rule flags a genuine, documented risk (prevalence bias, measure disagreement, a misleading
sentence shape) that a reader/author should weigh, but the underlying number is still the number
the model actually produced - withholding it by default would remove information rather than
protect against a wrong one.

## IA-08/09/10 provenance

These three are adapted, with attribution, from the `clinical-skills` 845-skill library's
`medsci-skills/skills/self-review` review probe **O14** ("Interaction scale (additive vs
multiplicative) for joint-effect/synergy claims") - the one piece of directly reusable material
that library had for interaction analysis (see `research/phase2/P1-interaction-analysis.md`
section 8 for the full search). O14's three judgement criteria (scale-conflation,
joint-categories-not-interaction, difference-in-significance fallacy) map one-to-one onto
IA-08/09/10.
