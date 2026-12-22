# Round-two review repairs (2026-10-16)

This checklist addresses the six findings in the 1337Z review and the two 1404Z additions. It supersedes earlier partial round-two status, not the existing scientific boundary decisions. The original PR1/PR2/PR3 stack includes actual main `4b9c372` and all merged PR4 Methods/quantile fixes. No main merge or deployment is performed by this delivery.

## Completion checklist

1. FT-F01 audits actual PDF text anywhere on the page. Interior prose and an almost-full-page border cannot hide a title. Left-, centered- and right-aligned short-word paragraphs are checked as complete geometric blocks. Only exact full source-bound identities can wrap; changed, missing, extra or disconnected words are rejected. Adjacent legitimate legends and numeric forest columns remain distinct structural roles.
2. Reported summaries apply the bound scale and requested digits before handling unavailable CI. Independent literals require `200.000 (100.000, 300.000)` with CI and `200.000 (NR)` without CI for estimate2/scale100/digits3; withheld values remain `NR`. A deliberately consistent producer/gate wrong display is rejected.
3. Topic `dose_response_shape` requires a primary `rcs-analysis` step.
4. Topic headline step, module-specific statistic and primary-step subgroup requirements match REASON-CODES.
5. Every string, including nested open annotations and object keys, is scanned for the unresolved TODO sentinel.
6. Priority claims include case-insensitive, multiline `first to ...`; ordinary data definitions remain accepted.
7. Scheme sample-size no longer receives auto-injected unsupported data. Actual standalone/scheme table bytes agree; explicitly provided unsupported data remains an error. Failed steps preserve a bounded public-code/severity stderr tail with rows, paths and credentials redacted.
8. New scheme directories use16 hash characters with full64 identity/collision checking before force, reuse or execution. Legacy full-hash directories remain usable. Actual symlink privilege failures skip only that case; path traversal still runs.

## Actual verification

- Final full combination: **422 MCP tests +257 subtests pass,5 explicit platform/R4.6 skips,0 failures**.
- Full assoc smoke: **472/0**. Final merged-PR4 quantile regression: **39/0**.
- Independent PR1 scheme/review layer: **72 tests +47 subtests pass,0 failures**, including actual native sample-size runs. Focused content:106 pass; its one standalone missing-gold skip is supplied in the full MCP run.
- Six actual R display reruns: all exit0; **75 original scientific CSVs remain byte-identical**. Legitimate explanations were retained in caption drafts; intervention/event/exposure labels remain bound to original resolved inputs and aggregate support.
- Representative final re-audit: **34 modules,402 artifacts,256 pass,122 nonblocking width warnings,24 formal exclusions,0 blocked**. **353 original non-display CSVs are byte-identical**.
- Topic contract/adapter suite: **176 pass,0 skips**; all3 adapter checksum manifests pass. External metadata/history fixtures were read in place and are not shipped.
- The adjacent count-only JSON records exact changed-source hashes and source binding. All R source bytes used by the retained actual runs equal final. The final full MCP and34-module audit use the complete final immutable source tree.

## Decisions and limits

Existing0815 family/CI boundaries and1104 source-bound NI/TOST interval decisions are unchanged. No statistic, confidence interval, estimator or dpi300 setting was altered to make a test pass. Unknown prose remains blocking; a sidecar cannot whitelist arbitrary titles. Short Windows paths are an improvement, not a promise that arbitrary nested directories fit MAX_PATH.

The extra optional HCE win-ratio scenario retains the same10 already-blocked artifact paths and every prior blocking rule. Six of those figure paths also lack complete typed text roles under the stricter all-page audit and are refused by FT-F01. This optional adapter set is not submission-ready and has not received a waiver. The402-artifact representative audit does not imply every optional mode passes.

This is isolated Linux R4.5.0 development verification. The five skips are one Windows route, two Windows junction cases and two unavailable native R4.6 cases. Editorial, privacy and production-platform acceptance remain external. PRs stay draft/unmerged until the owner decides otherwise.

## Reproduce

- Run `python -m pytest mcp`; use the caller-owned optional fixture variables documented in the existing1134 acceptance and MCP README. No private fixtures are bundled.
- Focused round-two checks: `python -m pytest mcp/test_review_round2.py mcp/test_review_round2_scheme.py mcp/test_content_gate.py mcp/test_review.py mcp/test_scheme.py`.
- Native R: `Rscript skills/assoc-workflow/tests/run_smoke_test.R` and `Rscript skills/assoc-workflow/tests/test_quantile_ties.R`, from a fresh empty working directory with caller-owned libraries.
- On a non-Windows development host, the test launcher explicitly sets `server.NATIVE_RSCRIPT` to the caller-owned executable and `MEDSTAT_TEST_RSCRIPT` to the same path; this is a test-process override, not a changed production default. Set `MEDSTAT_SCHEME_E2E_ENGINE=native` for native scheme E2E.
- Topic: `python -m pytest contracts answers/code/db-adapters`, supplying the existing authorized external fixture variables. Run each adapter's checked-in SHA-256 manifest from its documented repository root.

Only project code, synthetic tests and aggregate verification receipts are delivered. No patient rows, actual topic payloads or external regression fixtures are uploaded.
