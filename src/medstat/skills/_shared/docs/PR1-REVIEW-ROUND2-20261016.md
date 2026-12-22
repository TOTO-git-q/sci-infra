# PR1 round-two scheme repairs (2026-10-16)

Design-only sample-size runs no longer acquire unsupported participant data from a scheme. Explicit `data` still refuses; other modules retain frozen snapshot binding. Actual standalone and scheme sample-size tables are byte-identical.

Failed steps expose a bounded, redacted stderr tail with fixed public error codes and R severity markers. Arbitrary console text, paths, credentials and participant rows never enter the scheme manifest.

New scheme directory names use16 hash characters. Under the same lock, complete64-character identity is checked before force, idempotent reuse or execution; unreadable or unbound existing directories fail closed. Existing64-character directories remain addressable. Keep a short caller-owned Windows runs root when long paths are unavailable.

Independent native PR1 verification: **72 tests +47 subtests passed;0 failures;0 skips**. Commands: `python -m pytest mcp/test_scheme.py mcp/test_review.py mcp/test_review_round2_scheme.py`. The non-Windows test launcher binds `server.NATIVE_RSCRIPT` and `MEDSTAT_TEST_RSCRIPT` to the same caller-owned R executable, with `MEDSTAT_SCHEME_E2E_ENGINE=native`; no production default is changed.

Actual merged main4b9c372 and PR4 Methods/quantile work are synchronized into this original work branch. The final combined stack's quantile39 and assoc472 tests pass. This is Linux R4.5.0 development verification, not Windows/R4.6 certification. No main merge, deployment or scientific estimator change. Changed source and synthetic tests only; no external real fixtures.
