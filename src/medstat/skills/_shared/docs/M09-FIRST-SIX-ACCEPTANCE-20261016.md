# M09 first-six acceptance — 2026-10-16

Historical first-six snapshot. The [P1/formal-decision supplement](M09-P1-ACCEPTANCE-20261016.md) supersedes the pending-boundary status below; original measurements are retained.

**Engineering regression passed; full M09 acceptance remains blocked.** This is
six of 34 registered analysis engines. Remaining 28-engine P1 work is separate.

- Final full Python suite: **247 passed, 257 subtests passed, 12 platform/R4.6 skips,
  zero failures** on isolated Linux R4.5.0 / Python3.12.
- **48** M09 positive/negative fixtures cover all 16 FT rules, malformed/tampered
  evidence, source lineage, scale semantics, category references, rendered PDF
  overlap, orphan display CSVs and atomic rollback of both new report files.
- All **14** existing/new shared R test scripts exit zero.
- Standard synthetic pair: **18 actual CLI runs**, **28 old CSVs / 5,989 numeric
  cells exact**. Labeled baseline/association/spline/distribution pass; labeled
  CPM/diagnostic preserve their documented scientific/family blockers. All six
  unlabeled runs are blocked with FT-T02/FT-F02.
- Scaled synthetic pair: **12 actual CLI runs**, **15 CSVs / 3,578 numeric cells
  exact**, four labeled modules pass after display-only original-unit conversion.
- Categorical CPM pair: **3 actual CLI runs**, **6 CSVs / 2,248 numeric cells exact**;
  fitted reference levels retained, N not invented, DCA/nomogram still blocked.
- Native scheme subgroup/FDR regression passes with explicit labels/metadata;
  original header-row/canonical assertions remain intact. The actual forest PDF
  and PNG pass geometry checks, and the PNG was visually inspected.

The original machine CSV estimands were compared as persisted numeric strings,
without tolerance or rounded-value substitution. Presentation CSVs are separate.
Source records retain their native values. `render_docx.R` is unchanged.

Read [the implementation and replay guide](CONTENT-GATE-M09.md) for metadata,
commands, all known blocks and the first-six/remaining-P1 boundary. The adjacent
JSON is a counts-only receipt, not a data/result fixture. Raw synthetic run logs
are retained by the builder but are not published. No patient records, private
cross-repository result values, actual topic identifiers or feedback indexes are
included. Root performs authorized branch/PR publication; this receipt does not
claim merge or deployment.
