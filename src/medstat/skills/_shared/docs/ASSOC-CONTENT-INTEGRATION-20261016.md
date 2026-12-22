# Assoc optional-table integration acceptance

This supplement follows the original P0/P1 stack and M09 final-boundary receipt.
It restores optional reader content without changing fitting, machine tables or
publication rules. The expected remote base is PR3 head
`724c5440f98e3423de483467a697c0ffae642cc4`.

## Changes and decisions

- Mutually exclusive `--labels` / `--labels-file` retain the original typed
  `MS_INVALID_PARAMETER` error before either file is read.
- Quantile tables retain the original rate/cluster display headers and source
  columns, plus the binary-exposure no-quantile explanation.
- Non-inferiority/equivalence tables retain their actual decision-interval level,
  margins, direction, one-sided/TOST P and verdict. No interval is recalculated.
- Renderer column lists are copied before optional additions; repeated rendering
  does not accumulate duplicate columns.
- Existing rate/cluster smoke assertions remain intact. Only their header locator
  accepts the current human-readable `Quantile` header as well as the legacy name.
  The existing 10000 linear-predictor ceiling and its refusal test are unchanged.

## Real verification

- Full combined assoc smoke: **472 passed, 0 failed**.
- Full MCP: **304 passed + 257 subtests**, 12 explicit Windows/R4.6 skips, 0 failed.
- Focused Python: 20 passed. Shared R validation passed, including parameter
  precedence and preservation of original RNG advancement.
- **412 original non-display machine-table CSVs are byte-identical** to the saved
  pre-fix smoke outputs; **14,791 numeric cells are exact**. Display CSVs are the
  intended changed artifacts and are excluded from that denominator.
- Two fully labeled actual NI/equivalence CLI runs: **15 checks passed**. Both
  estimates and original 90% t intervals exactly equal independently fitted lm
  results after the same canonical CSV serialization. Main model tables are
  byte-identical across the two framing choices.
- A separate source snapshot combines the current PR4 patch with these changes:
  it applies cleanly and all **21 actual quantile-tie checks** pass. This commit
  does not include PR4 code, claim its merge, or alter its owner-managed Methods.

## Deliberate remaining block

Both fully labeled optional decision-interval tables have **FT-T05 as their only
blocking check**, because the existing scientific interval is 90% while the
formal table rule requires 95%. Width remains a non-blocking FT-T08 warning.
The source interval is neither relabeled nor replaced to obtain a pass. Formal
submission treatment for this optional family still requires an explicit rule
decision. The independent negative tests preserve this boundary.

## Reproduction

Use an isolated supported R installation and a real Git checkout (repository
provenance is deliberately part of the MCP trust tests):

```sh
Rscript skills/assoc-workflow/tests/run_smoke_test.R
Rscript skills/_shared/tests/test_content_gate.R
MEDSTAT_TEST_RSCRIPT=/path/to/Rscript Rscript skills/assoc-workflow/tests/test_content_optional_tables.R
python -m pytest -q mcp/test_assoc_content_integration.py mcp/test_content_p1.py
```

For the full MCP suite follow the existing M09 acceptance setup and explicit
platform skip reporting. This run used native Linux R 4.5.0; it does not certify
Windows or native R 4.6. Optional environment variable
`MEDSTAT_ASSOC_CONTENT_TEST_OUTPUT` selects a fresh output path for the labeled
route test. The test generates its own synthetic data. No patient rows, private
cross-repository fixtures or real topic indexes are shipped.

Source hashes, exact counts and retained initial harness failures are recorded
in the adjacent JSON receipt. The initial combined smoke found six genuine
regressions before these fixes; those failures are not concealed by the later
pass. A Git-less archive also failed repository-provenance tests; the final
source-identical Git snapshot passed without weakening those tests.
