# Publication rules v1

This directory contains the versioned, data-only publication-policy layer for
medstat.  It deliberately does not select estimators, alter module defaults,
or invoke runners.  A post-run finalizer can load these JSON files with the R
or Python standard library and use them to classify artifacts and create a
publication review.

Files:

- `universal_rules_v1.json` defines the stable schema, categories, severities,
  and rules that apply across modules.
- `module_rules_v1.json` supplies exactly one policy record for each of the 27
  supported analysis modules.  It maps legacy artifact names without moving
  them.
- `test_publication_rules.py` is a read-only standard-library validation test.

Run the validation from any working directory:

```powershell
python src\medstat\skills\_shared\publication\test_publication_rules.py
```

`universal_hard`, `design_conditional`, and `advisory` participate in a
general publication review.  `journal_specific` records differences between
journals and is warning-only until a named journal profile is supplied.

The release gate records one `rule_execution` row for every applicable catalog
rule. Rules the finalizer did not actually check produce a human-reviewable
pending finding; they cannot be treated as a pass merely because no finding
was previously emitted. `journal_specific` remains traceable but warning-only
by default.

Reviewer decisions are a core trust boundary. Accepted/rejected decisions must
use fixed local, non-publication evidence and an exact per-location SHA-256 map;
the finalizer rechecks every hash even when decisions came from an imported
manifest. The reproducibility gate records the Git commit/dirty state, module
entry-script hash, Python and R package inventories, R `sessionInfo()`, and the
immutable container image ID. Missing required provenance blocks readiness.

Modules exposing reportable estimates cannot opt out of canonical validation.
In particular, `rcs-analysis` is blocked until its reportable point contrasts,
nonlinearity tests, and thresholds are persisted through the canonical effect
table contract.


## M09 content gate

All 34 registered engines use `content_rules_v1.json` and the shared validator.
See [caller contract and formal Decisions](../docs/CONTENT-GATE-M09.md) and the
[count-only acceptance supplement](../docs/M09-P1-ACCEPTANCE-20261016.md).
`submission_figures` contains only eligible, content-approved artifacts; explicitly
retained diagnostic attachments do not enter it. A blocked legacy image is still
visible in the run inventory with exact FT rule IDs. No publication waiver can
turn a content block into a pass.
