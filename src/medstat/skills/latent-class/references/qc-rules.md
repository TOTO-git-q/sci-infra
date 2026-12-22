# QC guardrail rules (LC-01 .. LC-13)

Implemented in `scripts/lc_qc.R:run_qc()`. Source: `research/phase2/P2-latent-class.md` sec
13.3/13.4, itself built from an 8-methods + 7-application literature review (PubMed-verified
PMIDs) and 11 groups of local R experiments (`latent-class-probe.R`/`latent-class-exp1.R`
through `exp11.R`).

## Which codes are verbatim vs. this module's own fill-in

LC-01, LC-02, LC-03, LC-04, LC-05, LC-06, LC-07, LC-08, LC-09, LC-10, and LC-12 are individually
named with that exact code in P2-latent-class.md. **LC-11 and LC-13 are not** -- the source
report only says the QC report runs "LC-01..LC-13" (its sec 12 deliverables table) without
spelling out the last two codes. This module's LC-11 (analytic-N stability across k + a k=1
baseline, operationalizing MUST-1/MUST-3) and LC-13 (trajectory local-maxima reproducibility,
operationalizing MUST-4) fill that declared 01-13 range with two MUST items the source report
left uncoded, rather than being invented content unconnected to the report. This is stated
honestly here and in `scripts/lc_qc.R`'s header comment -- do not cite LC-11/LC-13 as if they
were verbatim P2-latent-class.md codes in a manuscript's Methods section.

## Blocking set

`{LC-02, LC-06, LC-08, LC-09}`. Every other rule is reported in `qc/*_qc.md` but never withholds
`draft/*_draft.md`. Change `.LC_BLOCKING_IDS` in `scripts/lc_qc.R` if a future audit wants a
different set; every rule carries `severity` independent of `blocking`.

**Only LC-02 can actually fire against this engine's own output.** LC-06 scans the drafted text for
naive-chi-square phrasing that `lc_report.R`'s fixed sentence templates never emit; LC-08 checks
for a sentence (`lc.methods.weights`) `run_lca.R` emits unconditionally whenever a survey design is
declared; LC-09 checks a `p_value` column that `table1_by_class()` hard-sets to `NA` regardless of
what was computed (`lc_report.R:147`). All three remain in `.LC_BLOCKING_IDS` as a safety net
against a hand-edited `draft/*_draft.md` or `tables/*_table1_by_class.csv` -- a future edit that
changes the templates or the P-value handling could make them fire for real -- but under a normal
run of this module they cannot trigger. `qc/*_qc.md` marks their non-triggered rows
`[satisfied by construction]`, distinct from a plain `[pass]`, and says this explicitly. When LC-02
DOES block, it withholds only the drafted PROSE (`draft/*_draft.md`); `tables/*_class_outcome.csv`
and the forest figure are still written in full either way.

## The table

| ID | Severity | Blocks draft | Triggers when | Why (evidence) |
|---|---|:-:|---|---|
| LC-01 | high | no | the eligible (non-disqualified) minimum of AIC/BIC/aBIC sits at the largest k actually tested (compared against the largest k TESTED in the run, not the largest k among non-disqualified rows -- an interior minimum whose higher-k rows all got disqualified is not a boundary minimum) | Lennon 2018 (PMID 29982203): "the BIC value might not always provide the optimum selection criteria." Verified on real data twice in this module's own experiments (`poLCA::election`, `lcmm::paquid` LCGA/GMM): the information criteria decreased monotonically to the tested k upper bound with no interior minimum. In **cross-sectional mode** the engine auto-expands k_max by 2 once and writes `figures/*_ic_elbow.png`; in **trajectory mode** this rule still fires but does not auto-expand or plot (re-run with a wider `--k-range`). `k_selected` must still be justified in `k_rationale`. |
| LC-02 | high | **yes** | the selected k's row is `disqualified` (an empty/near-empty class < 1%, any class's APPA < 0.70, or relative entropy < the floor, default 0.50) | Lennon 2018 table 3's worked example (model E, women): a 95:5:0:0:0 class split and one class's APPA = 0.49, at BIC 2 188 224 -- a model that outranks D/B/C/A on BIC but is NOT itself the lowest-BIC row of the whole table (the selected model F, BIC 2 169 793, is lower still). The point stands regardless: a model that beats several competitors on BIC can still be a garbage model on APPA/class-size grounds, so BIC is never sufficient by itself. The drafted PROSE (`draft/*_draft.md`) is withheld on a disqualified k unless explicitly overridden (`--force`, recorded in `provenance/`); the class-to-outcome estimates themselves (`tables/*_class_outcome.{csv,md}`, the forest figure) are still written in full either way, for expert review. |
| LC-03 | medium | no | any class's modal-assignment prevalence and model-estimated prevalence (`colMeans(posterior)`) differ by more than 5 percentage points | Verified on `lcmm::paquid` LCGA (P2 sec 3.2): the largest class's modal prevalence was 68.2% vs. 58.9% model-estimated, a 9.3-point gap driven by systematic over-assignment of the modal class. Most published papers report only the modal figure. |
| LC-04 | high | no | drafted text uses entropy as a model-selection or goodness-of-fit criterion (e.g. "selected because it had the highest entropy") | Sinha 2021 (PMID 33165028): "the absolute values of entropy should not be used as a metric." This module's own six-covariance-structure experiment on `mclust::diabetes` (a dataset with a known 3-group clinical answer) found the HIGHEST-entropy structure (EEI, 0.9941) had the WORST classification accuracy (62.8%), and the LOWEST-entropy structure (VVV, 0.8558) had the BEST (86.2%) -- entropy and classification quality were inversely related on this data. |
| LC-05 | medium | no | BLRT was requested and the output table is missing `blrt_p_display`/`blrt_nboot` | A bootstrap p-value at its floor must be printed as `<1/(B_valid+1)`, never the raw decimal. Non-converged poLCA bootstrap fits are excluded and counted; with no valid replicate, no p-value is reported. Verified: `tidyLPA`'s default `nboot=100` gave exactly `0.00990099` for every k=2..5 comparison on `mclust::diabetes`, the theoretical minimum when all 100 replicates are valid (Sinha 2021). |
| LC-06 | high | **yes** | drafted text reports a naive `1-pchisq(2*deltaLL, df)` p-value for the class-count test, standing alone (not alongside a bootstrap figure) | The boundary-parameter LRT is not chi-square distributed. This module's own hand-written parametric bootstrap on `poLCA::carcinoma` found the true (bootstrap) null distribution's 95th percentile was 10.79 vs. chi-square-8's 15.51 on the same comparison -- naive chi-square was CONSERVATIVE here, but that direction is not guaranteed and must never be relied on. |
| LC-07 | medium | no | any pair of classes shows near-total sign concordance across indicators (100% at >=4 indicators, >=90% at >=10) -- the "Salsa effect" | Sinha 2021's term for class profiles that "roughly form a set of parallel lines" -- a continuum forced into discrete classes that differ mainly in overall level, not shape. Verified on a constructed single-cluster dataset (P2 sec 5.2/5.3): BIC correctly selected k=1, but forcing k=2/3 produced exactly this signature. Never blocks -- a level-only split (e.g. mild/moderate/severe) can be clinically useful, but the reader deserves to know it is not a morphologically distinct phenotype. |
| LC-08 | high | **yes** | a complex survey design was declared (`--weights`/`--svy-strata`/`--svy-psu`) but the Methods draft is missing the unweighted-fitting statement | No R finite-mixture engine accepts non-integer survey weights (verified: `poLCA`/`glca`/`mclust`/`tidyLPA`/`lcmm::hlme` have no `weights=` argument at all; `flexmix`'s `weights=` exists but throws `only integer weights allowed`). Route A (this module's default): unweighted fitting, survey-weighted third-arm class-to-outcome inference -- must be stated explicitly, per the one NHANES-weighted LPA paper this report could find that does this correctly (Smagula 2022, PMID 36044201). |
| LC-09 | high | **yes** | `table1_by_class`'s block A (class-defining indicators) carries a non-NA P-value on any row | Sinha 2021 (PMID 33165028): "there is a circularity ... Finding that the classes differ on most variables is, therefore, uninformative." A between-class difference on a variable that DEFINED the classes is constructive, not a finding. |
| LC-10 | medium | no | a declared class label (`provenance/class_labels.json`) does not appear verbatim in every artifact that names classes | Lennon 2018 itself drifted between "rapid early obesity" (text) and "Rapid increase to obese" (a table header) for the same class in the same widely-cited methods paper -- this rule exists specifically to catch that exact pattern. |
| LC-11 | high | no | n_analytic is not constant across every fitted k in one run, or k=1 is missing from the table | This module's fill-in of MUST-1/MUST-3 (not individually coded in the source report, see above). `poLCA`'s own `na.rm=FALSE` landmine (P2 sec 6.4): `fit$Nobs` silently stays at the complete-case count even when the model actually used the full (FIML) sample -- reading `$Nobs` instead of `$N` produces a k-selection table that is secretly comparing different analysis sets. |
| LC-12 | medium | no | drafted text uses a bare LCA/LPA/LCGA/GBTM/GMM abbreviation without, at first mention, giving the mode-appropriate disambiguating statement: in **trajectory mode**, full name + abbreviation + random-effects setting (e.g. "latent class growth analysis (LCGA; a group-based trajectory model with no within-class random effects)"); in **cross-sectional mode**, full name + abbreviation + indicator scale (e.g. "latent class analysis (LCA) ... (binary)") -- a random-effects clause is meaningless for a cross-sectional model and is not required | Nguena Nguefack 2020 (PMID 33154677): these terms "are used inconsistently and often interchangeably in the available scientific literature." |
| LC-13 | high | no | (trajectory mode only) best-solution reproducibility across gridsearch + independent extra starts is < 20% or not computable | This module's fill-in of MUST-4 (not individually coded in the source report, see above). Verified on `lcmm::paquid` LCGA k=4: five different random starts, ALL reporting `conv=1` ("normal convergence"), spanned a 34.9-unit BIC range -- `conv=1` does not mean the global optimum was found. |

## Reading `qc/<prefix>_qc.md`

- `[pass]` / `[TRIGGERED]` marks whether the rule fired on this run; every `[pass]` row states
  *why* it did not trigger (never silence), matching the convention in `assoc-workflow`/
  `competing-risks`. `[satisfied by construction]` (LC-06/LC-08/LC-09, see above) means the
  triggering condition cannot currently arise from this engine's own output, not merely that it
  did not arise this run. `[not evaluated]` (e.g. LC-07 in trajectory mode) means the inputs the
  check needs were never computed for this mode. `[remediated]` (LC-01 only) means the check fired
  against the originally-requested `--k-range` and the auto-expansion resolved it.
- `(blocking)` appears only on a triggered row from the blocking set.
- A `## BLOCKING` section at the top only appears when at least one blocking rule fired; it says
  whether `--force` was used to proceed anyway.
- `qc/<prefix>_qc.csv` has the same information as `id,severity,triggered,blocking,message`.

## `--force`

Overriding a block is a legitimate workflow step (e.g. a user has independent evidence a
disqualified small class is real and clinically meaningful). `--force` proceeds; the QC report
still lists every finding it would otherwise have blocked on, and the disqualification reasoning
stays visible in `tables/*_model_selection.csv`'s `notes` column either way.
