# Troubleshooting / known limitations

## Why there is no OpenGWAS/IEU/live-database mode

This module's selection audit (`research/phase2/audit3p-mendelian-randomization.md`) reviewed
the one third-party MR engine in the local skill library with actual executable code, and found
its instrument-loading path crashed on the exact field-name format its own documentation told
users to supply, among five other confirmed defects. None of those defects were about network
access -- but the audit's broader task brief also flagged that `TwoSampleMR`'s own
`extract_instruments()`/`extract_outcome_data()` functions query the OpenGWAS API, which needs
an IEU-issued access token and a live network call, and that a "local-data mode" was the
priority given this project's general no-network-credential-dependency posture for skill
scripts. This module resolves that by never depending on a live query at all: `mr_core.R`
reimplements IVW, MR-Egger, the weighted median, and the weighted mode directly (each formula's
correctness is documented against a CRAN cross-check in that file's own header comment), so
there is nothing in the computational path that needs `TwoSampleMR`, an OpenGWAS token, or
network access, at the cost of the user needing to have the instrument summary statistics
already in a file. If genuinely live extraction from OpenGWAS is needed, that is a different,
explicitly network-enabled task outside this module's scope -- do not add a silent fallback that
queries a database when a local file is missing; ask the user for the file instead.

## `TwoSampleMR` is not installed and not required

The task brief for this module asked that "`TwoSampleMR`'s installation and data interface be
handled per the selection audit's tested findings." The audit's own tested finding was that the
one candidate with real executable code was a **from-scratch Python implementation**, not a
wrapper around the `TwoSampleMR` R package -- and separately, that `TwoSampleMR` itself (via
`bio-causal-genomics-pleiotropy-detection`, one of the audit's other candidates) is only ever
referenced through short, never-executed code snippets, one of which the audit caught in an
internal self-contradiction (a variable named `mr_conmix` with a comment claiming "does not
require majority valid assumption," calling `method_list = 'mr_raps'`, a method that assumes the
opposite). Given that, this module does not depend on `TwoSampleMR` at runtime: `mr_core.R`'s
formulas are original R, cross-validated against CRAN `MendelianRandomization` results recorded
in the audit rather than against `TwoSampleMR`. If a future task specifically needs
`TwoSampleMR`'s own harmonisation/extraction functions (e.g. to match a published analysis's
exact pipeline), install it fresh from CRAN/Bioconductor (`TwoSampleMR` itself is a GitHub-only
package, `remotes::install_github("MRCIEU/TwoSampleMR")`, no CRAN release, no version pin by
default -- pin a commit SHA if reproducibility matters) and treat every function call as needing
independent verification, per the audit's own finding above.

## Steiger directionality needs both sample sizes -- and is an approximation, not a port

`steiger_directionality()` returns `computed = FALSE` with a stated reason whenever
`--n-exposure`/`--n-outcome` are not both supplied. This is deliberate: the third-party engine
this module's audit reviewed had *no* sample-size input anywhere in 672 lines of code and still
printed a directionality P-value on every run, which the audit identified as a structural
inability to implement the method it cited (Hemani et al. 2017), not a legitimate approximation.
When the two sample sizes ARE supplied, this module's implementation approximates each arm's
variance explained from that arm's own F-statistic (`r2 = F/(F+n-2)`, summed across instruments)
rather than from allele-frequency-derived `r` values the way `TwoSampleMR::mr_steiger()`
typically does -- see `references/reporting-templates.md`'s closing section for the exact
caveat wording to carry into a manuscript.

## Weighted median / weighted mode standard errors will not exactly match a fixed-seed rerun of a different tool

Both SEs come from a `--nboot`-iteration parametric bootstrap (default 1000) that perturbs both
`beta_exposure` and `beta_outcome` at every draw. Two consequences:

- **Re-running this module twice with different `--seed` values will give slightly different
  SEs** (typically a few percent, shrinking as `--nboot` grows) -- this is bootstrap Monte Carlo
  noise, not a bug. Increase `--nboot` if a tighter, more reproducible SE is needed; the
  trade-off is runtime (each additional 1000 draws re-fits the weighted-median/mode point
  estimate that many more times).
- **This will not exactly reproduce `MendelianRandomization::mr_median()`'s default SE**, which
  by default only perturbs the outcome arm (a documented, defensible simplification with a
  smaller but real gap from the fully paired bootstrap this module uses -- the audit's own
  cross-check found roughly a 7% SE difference from that simplification on real data). This
  module's paired-perturbation choice is the one Bowden et al. (2016)'s original method
  describes; state the choice in a Methods paragraph if reviewer familiarity with a specific
  package's default is a concern.

## Weighted mode bandwidth (`--mode-phi`)

`--mode-phi` (default 1) scales a Silverman's-rule-of-thumb bandwidth computed fresh from each
run's own ratio distribution, not a fixed constant. If the weighted-mode point estimate looks
implausibly close to IVW even when the funnel plot visibly shows a cluster of outlying
instruments, try a smaller `--mode-phi` (narrower bandwidth, more sensitive to a distinct mode
separate from the main cluster); if the mode estimate looks noisy/unstable across nearby data
perturbations, try a larger value. This mirrors the tunable `phi` parameter in Hartwig et al.
(2017)'s own method and in `MendelianRandomization::mr_mbe()`.

## `--exposure-data`/`--outcome-data` harmonisation is a real but incomplete implementation

`harmonize_two_arm_data()` in `mr_core.R` aligns alleles, flips `beta_outcome`'s sign when the
outcome file's effect allele is the exposure file's other allele, and drops SNPs whose alleles
mismatch entirely or whose palindromic strand cannot be resolved from allele-frequency distance
from 0.5 (`--palindrome-eaf-margin`, default 0.08) on both arms. It does **not** attempt indel
normalisation, multi-allelic-site handling, or a build/liftover check between the two files'
genome coordinates -- if either input file used a different genome build, the SNP-id join will
either silently produce zero overlap (caught: `MS_EMPTY_DATA`) or, worse, spuriously match same-
named but non-equivalent variants across builds if using non-rsID identifiers. Confirm both
files use the same identifier system (rsID is safest) and genome build before running this mode.

## No `--spec` replay yet

Unlike `assoc-workflow`/`rcs-analysis`, this module does not yet integrate with
`_shared/scripts/spec.R`'s YAML schema (that schema is built around participant-level survey
data, not summary-statistic instrument tables, and extending it was out of this module's scope).
`provenance/<prefix>_run_settings.yaml` is a human-readable settings record for an analyst
re-running the same command, not a machine-replayable `--spec` file.
