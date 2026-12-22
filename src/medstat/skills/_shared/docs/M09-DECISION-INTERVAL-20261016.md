# M09: declared NI/TOST decision intervals (1104Z supplement)

This resolves the FT-T05-only block recorded in
[the optional assoc integration receipt](ASSOC-CONTENT-INTEGRATION-20261016.md).
The [1104Z formal decision](https://github.com/TOTO-git-q/topic-exchange/blob/main/coordination/msgs/20261016-1104Z-claude-nhats-shards-and-ni-interval.md)
permits the already computed 90% decision interval at alpha = 0.05. This changes
content verification and the method footnote only. No estimate, confidence bound,
P value, verdict, scientific test or execution-side renderer was recalculated.

## Decisions

The exception is restricted to the original assoc `_ni.csv` source, its declared
NI/equivalence framing, recognized one-sided Wald test, alpha = 0.05,
ci_level = 0.9, finite margin and consistent one-sided P metadata. Original CSV
hashes, every source row, all effect-cell lineage and the closed exception
inventory are checked again by the gate. A free-form test-name flag is not enough.

The actual table header must say `90% CI`. Its footnote names the original test,
alpha and margin. For equivalence, the original lower and upper margins and
`two one-sided tests at alpha = 0.05` are stated. For non-inferiority, the original
implementation performs **one one-sided test**, which is stated explicitly with
the harm direction and corresponding two-sided 90% decision interval. Claiming
that NI performed TOST would misrepresent the actual algorithm and is rejected.

Other FT-T05 cases still require 95%. Missing/forged declarations, other families,
ordinary 90% tables, 80% intervals at alpha = 0.1, incorrect margins/P metadata,
missing margin notes and falsely relabeled 95% headers fail closed. Width remains
an honest warning. Existing diagnostic/non-submission figure exclusions and
per-case mark safeguards are unchanged. PR4 Methods remain separately owned.

## Real verification

- Full existing assoc smoke: **472 passed, 0 failed**.
- Full MCP: **323 passed + 257 subtests**, 12 explicit platform skips, 0 failed.
- Two fully labeled actual R CLI runs, NI and equivalence: **19 checks passed**.
  Both estimates and original 90% t limits match an independently fitted `lm`
  exactly after the same CSV serialization. Their main-model CSV bytes match.
- All **437** pre-existing non-display table CSVs from the prior complete assoc
  smoke are byte-identical: **15,648 numeric cells** unchanged.
- Read-only replay of all 34 saved representative modules: all **402** artifacts
  retain every prior rule status (256 pass, 122 width warnings, 24 explicitly
  excluded diagnostic/non-submission artifacts). No baseline output was rewritten.
- 19 new positive/negative unit cases exercise the narrow exception, in addition
  to existing incomplete-proof controls.

The frozen source was identical across these tests. The adjacent count-only JSON
binds exact code/test hashes. Native runtime was isolated Linux R 4.5.0/Python
3.12; the 12 Windows/R4.6-specific skips are not production certification.
No real-topic fixtures, patient rows or result values are included in this receipt.

## Reproduce

Run from a fresh checkout with R/Python dependencies already installed:

```sh
python -m pytest -q mcp/test_decision_interval.py mcp/test_assoc_content_integration.py
MEDSTAT_PUBLICATION_PYTHON=/path/to/python MEDSTAT_TEST_RSCRIPT=/path/to/Rscript MEDSTAT_ASSOC_CONTENT_TEST_OUTPUT=/new/output Rscript skills/assoc-workflow/tests/test_content_optional_tables.R
Rscript skills/assoc-workflow/tests/run_smoke_test.R
python -m pytest -q mcp
```

The full MCP suite needs its documented external fixture/native-engine variables;
missing optional external/platform inputs must be reported as skipped. Preserve
old and new public/synthetic smoke outputs to repeat the byte-level CSV comparison.
This supplement is development acceptance for the existing draft PR3; main merge,
production verification and deployment remain owner decisions.
