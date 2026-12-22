> 分发说明：以下保留上游开发环境示例。路径、环境和启用方式请以压缩包根目录 README.md 为准。

# medstat MCP thin shell

A FastMCP stdio server that exposes the medstat R engines as **seven generic
tools plus three document resources** (five original tools, plus
`medstat_run_scheme` and `medstat_review`, below). Statistical estimators and routing stay
in the module SKILL.md/R files. The shell now also finalizes versioned
publication contracts, provenance and rule-based review without re-estimating
results.

Design: `../research/audit-0902/MCP-DESIGN.md` (section 3B tools, section 4
decisions, section 5 verified facts). Envelope additions: `../research/audit-0902/blind-user-simulation.md`,
"What the tool should return".

## Tools

| Tool | Input | Output |
|---|---|---|
| `medstat_list_modules` | -- | JSON: 27 rows of `{module, summary, entry}` |
| `medstat_describe` | `module` | SKILL.md (capped at 20k chars) + the module's full `--help` + its `references/` file list |
| `medstat_run` | `module`, `args{}`, `engine`, optional `study_contract` | JSON manifest (capped at 8k chars) |
| `medstat_validate_publication` | exactly one of `run_id`, `outdir` | Re-run publication validation and return the compact JSON manifest |
| `medstat_read` | `path` | verbatim text for `.md .csv .txt .json .yml .yaml .tsv` (capped at 60k chars; oversized JSON becomes a valid shape summary); path + size only for figures and other binaries |
| `medstat_run_scheme` | `scheme{}`, `engine`, `force` | JSON scheme manifest: per-step run ids, output dirs, publication-manifest paths + sha256, execution status and an aggregate status. See "Analysis schemes" |
| `medstat_review` | exactly one of `run_id` / `scheme_id`, `backend`, `dry_run` | JSON result of an advisory LLM review (status, overall verdict, written files, manifest reference). See "Advisory LLM review" |

Resources: `medstat://router` (the routing map), `medstat://skill/{module}`,
`medstat://help/{module}`.

There is deliberately **no** `medstat_job` / background mode. The stdio idle
timeout is 30 minutes (MCP-DESIGN section 5), which covers every module, so
everything runs synchronously and is hard-killed at 25 minutes.

## `args` convention

`args` is a free dictionary whose keys are flag names **without** the leading
dashes. No flag list is duplicated anywhere in this shell.

| Value | Becomes |
|---|---|
| `true` | a bare flag (`--robust`) for a genuine switch; `--flag true` for a flag whose `--help` documents an explicit value (`BOOL`, `true\|false`, `TRUE\|FALSE`) |
| `false` | omitted for a genuine switch; `--flag false` for an explicit-value flag (so a default-TRUE flag such as latent-class `--nest` can really be turned off) |
| `null` | omitted entirely |
| list `["age","sex"]` | `--covars age,sex` |
| number / string | `--alpha 0.05` |

`outdir` is accepted inside `args` but always means a **parent directory**.
Every execution receives an exclusive UUID v4 leaf beneath that parent. When
omitted, the parent is the local system temporary `medstat-runs\<module>\`
directory (or the explicit `MEDSTAT_RUNS_ROOT`). The
response returns both the actual leaf in `outdir` and the caller's parent in
`requested_outdir`, preventing stale artifacts from entering a new run.

`study_contract` is optional, so old calls remain valid. When supplied it is
validated as StudyContract v1 before R starts. Omitting it yields
`needs_input`, because design-dependent publication checks cannot be completed.
Each `outcomes` entry is an object with an outcome `name` (or `definition`) and
either a `timepoint` or `time_horizon`; this prevents a time label without an
identified outcome from passing the publication contract. Required declarations
are recursively meaningful: surrounding whitespace is normalized, while
whitespace-only strings, booleans, and empty objects/arrays are rejected.

**Validation is the module's own `--help`, parsed once and cached.** A flag
that does not appear there is refused with the three closest known flags. This
is the whole point of the thin-shell design: one contract, zero drift, nothing
to update when an engine gains a flag.

Path-looking values (absolute paths, or relative paths carrying a file
extension) must resolve under the installed suite, its explicit workspace/run
root, or the local temporary directory. Everything else is refused before the
engine starts.

## Analysis schemes (`medstat_run_scheme`)

MedStat is the only analysis layer: an upstream planner (for example the GT103 topic-discovery
automation) hands it a declarative, frozen *analysis scheme* and carries no estimators of its own.
The Python function `server.run_scheme(scheme, engine="container", force=False)` returns the same
manifest as a dict for in-process callers; `medstat_run_scheme` returns it as JSON text.

The scheme is validated against `skills/_shared/schemas/analysis_scheme.v1.schema.json`:
`schema_version` (`medstat.analysis-scheme.v1`), `scheme_id`, `frozen_hash`, `study_contract`
(StudyContract v1), `data {path, sha256}`, `steps [{step_id, module, args, required, purpose}]`
and an optional `provenance {source, plan_ref, notes}`.

- **`frozen_hash`** is the SHA-256 (lowercase hex) of the UTF-8 canonical JSON of the scheme with
  the `frozen_hash` member removed: keys sorted at every level, separators `,` and `:`, non-ASCII
  characters not escaped, NaN/Infinity not allowed (`server.scheme_frozen_hash`).
- **Typed refusals before anything runs** (`SchemeRefusal`, a `ValueError` whose message starts
  with the code and which carries `.code`): `MS_SCHEME_INVALID` (schema, duplicate or unknown
  step, `args.outdir`, `args.data` differing from `data.path`, an unknown flag or out-of-root
  path in a step), `MS_SCHEME_HASH_MISMATCH`, `MS_SCHEME_DATA_MISMATCH` / `MS_SCHEME_DATA_MISSING` /
  `MS_SCHEME_DATA_REFUSED`, `MS_CONTRACT_INVALID`.
- **Same path as `medstat_run`.** Each step runs through `server._execute_run`, the function
  `medstat_run` itself uses: identical flag whitelist, path guards, UUID leaf, publication
  finalization and registry. A scheme freezes one dataset, so a step may not name a different
  `data` file.
- **The frozen bytes are the analysed bytes.** The dataset is copied into
  `<scheme dir>/data/` and the COPY is verified against the frozen sha256; every step receives the
  snapshot path as `args.data` (the original is kept as `data.source_path`). After each step the
  snapshot is re-hashed and the step manifest's recorded input sha256 for it must equal the frozen
  value; any mismatch (or a missing input record) fails the whole scheme (`integrity_failure`).
  The snapshot lies under the runs root, which is an allowed root and is mounted read-only by the
  Linux runner.
- **Cross-process lock.** Everything that writes the scheme directory (the run, the idempotent
  return, a review attachment) holds `<scheme dir>/.scheme.lock`, an `fcntl` / `msvcrt` file lock
  (`mcp/file_lock.py`), so two processes (for example the MCP server and the GT103 automation
  importing `server`) cannot interleave. A second caller waits for a running scheme and then gets
  its manifest.
- **Sequential execution.** A failed *required* step marks the remaining steps `skipped`.
  Step statuses are `completed`, `failed` (non-zero exit, timeout or exception), `non_estimable`
  (exit 0 but the engine reported `MS_NON_ESTIMABLE` / `MS_NOT_ESTIMABLE`, or its results say
  `estimable: false`) and `skipped`.
- **Aggregate status**: `failed` when a required step failed; otherwise `non_estimable` when a
  required step is non-estimable (passed through, never coerced); otherwise
  `completed_with_failures` when only non-required steps failed or were non-estimable; otherwise
  `completed`.
- **Output**: `<runs root>/schemes/<first 16 hash characters>/scheme_manifest.json` (plus `scheme.json`, the
  scheme as received, and `steps/<step_id>/<run uuid>/` run directories). A repeat call with the
  same frozen spec, engine commit (or archive code-tree hash), container image reference and
  publication-layer version returns the stored manifest with `idempotent_return: true` and
  `reused_from`. The directory hash is this complete execution identity; the manifest records
  `execution_hash`, `engine_head`, `image` and `publication_version`. Changed identities create
  new directories and leave previous outputs untouched. Reuse applies unless
  `force=true`, which keeps the old manifest as `scheme_manifest.superseded-<utc>.json` and runs
  again. No network access.

### Design-only steps, diagnostics and Windows paths

`sample-size` accepts design assumptions, so schemes do not inject participant
`--data` merely because that unsupported flag is documented in help. Explicit
unsupported input is still refused. Other data-consuming modules retain frozen
snapshot binding and integrity checks.

New scheme directory names use 16 hash characters; `scheme_identity.json`,
`scheme.json` and the manifest retain the complete 64-character hash. Under the
same lock, a mismatching or unverifiable existing identity refuses, including
`force=true`. Existing full-hash directories remain addressable. Review lookup
accepts the full hash or scheme ID and checks the manifest identity.

Failed step records include a bounded `stderr_tail` and `stderr_redacted=true`.
Only fixed public error codes and R severity markers survive; arbitrary console
content, file paths, credentials and input rows do not. Authorized local review
may inspect the original run stderr when more detail is needed. Nothing is sent
to a network reviewer by this path.

A shorter path does not guarantee arbitrary deeply nested Windows workspaces
fit below 260 characters. Set `MEDSTAT_RUNS_ROOT` to a short caller-owned path
(or enable Windows long-path support through the owner). Symlink tests skip only
when actual creation is refused for permissions; path-traversal tests always run.
Linux synthetic permission simulation does not certify native Windows operation.

## Advisory LLM review (`medstat_review`)

`medstat_review(run_id=None, scheme_id=None, backend=None, dry_run=False)` implemented in
`mcp/review_slot.py`. It reviews **result logic and wording only** (claim strength against design
and estimand, causal wording, that the numbers in the text equal the effect table, interval / P /
direction consistency, diagnostics and QC adequacy, required limitations). It is advisory and
outside the run path: `medstat_run` and `medstat_run_scheme` never import or call it and stay
network-free (a test asserts both). It never edits estimates, `reviewer_decisions` or human statuses.

- **Packet** (aggregates only, allowlisted): per run, the canonical effect rows (known columns
  only), engine QC findings (id, severity, blocking, message), publication-review findings,
  `qc/model_diagnostics` records, degenerate-estimate flags (`{effect_row_label, issue}`) and the
  drafted Methods/Results; plus the StudyContract (and, for a scheme, the step list). Keys that
  look like row-level data (`rows`, `records`, `subject_id`, `hadm_id`, `stay_id`, ...) are
  refused (`MS_REVIEW_PRIVACY`; plural group words such as `participants` only when their value is
  a container). EVERY string that reaches the prompt is sanitised: counts 1..9 become `<10` in
  structured fields, in prose (`n = 4.`, `Events: 3`, `Deaths 4`, `four deaths`, `3 died`,
  `2 survivors`, `2/15`) and in Markdown table cells (count-labelled columns and rows), and
  identifier-like text is redacted (`subject_id: 12345`, `hadm_id=...`, `MRN ...`, `123-45-6789`,
  runs of 7+ digits). Prose sanitising is pattern-based and therefore best-effort; the structured
  fields are the guaranteed boundary, so do not put patient-level text into drafts. The packet is capped at 120,000
  characters (`MEDSTAT_REVIEW_MAX_CHARS`), shrunk in a fixed order, then refused
  (`MS_REVIEW_PACKET_TOO_LARGE`).
- **Prompt** `skills/_shared/review/prompt_review_v1.md`; **answer schema**
  `skills/_shared/schemas/llm_review.v1.schema.json` (`overall` accept / revise / reject,
  `findings`, `wording_flags`, `unsupported_claims`). An answer that does not parse or validate
  (or says `accept` beside a blocker) is recorded as a *failed* review and never repaired.
- **Backends**: a JSON file named by `MEDSTAT_REVIEW_BACKENDS` (template:
  `mcp/review_backends.example.json`). `codex_exec` runs `codex exec` ephemeral, read-only, tools
  and web disabled, prompt on stdin, answer through `-o`; `command` runs any local program that
  reads the prompt on stdin and writes the answer on stdout; `none` writes nothing. With no
  backend configured, or `dry_run=true`, only the packet and prompt are written and the manifest is
  left untouched.
- **Files**: `review/review_packet.json`, `review/review_prompt.md`, `review/llm_review.json`
  (`reviewer_type: automated_llm`) and `review/llm_review_receipt.json` (backend, model, reasoning
  effort, prompt / packet / answer SHA-256, started / finished, return code), under the run
  directory or, for a scheme (`scheme_id` may be a `frozen_hash` or a scheme id), the scheme
  directory. The run's publication manifest, or the scheme manifest, gains an `llm_review`
  reference. A scheme review is bound to a generation digest of the scheme manifest read at its
  start (the manifest without `llm_review`) and runs in a staging directory; under the scheme lock
  the digest is re-read, and if the scheme was rerun meanwhile the result is archived under
  `stale_reviews/<review id>/` (status `stale`) instead of touching the live directory, otherwise
  only the `llm_review` member of the freshly re-read manifest is replaced. These four paths are excluded from the immutable engine-output anchor and cannot be
  cited as evidence for a human reviewer decision (`publication.NON_INVENTORY`). Attaching the
  reference re-finalizes publication exactly like `medstat_validate_publication`, so it needs the
  same R route; a failure there is reported in `manifest_update` and leaves the review files in place.

## Linux execution (`mcp/linux_runner.py`)

On a POSIX host the `container` engine runs the pinned R image through `linux_runner.py`: no
network, read-only root filesystem, all capabilities dropped, `no-new-privileges`, caller uid:gid,
cpu / memory / pids limits, tmpfs scratch, the suite and the read roots mounted read-only at
identical paths, and only the existing output leaf read-write. A SIGTERM or timeout removes the
container. Server and runner share ONE root configuration: with `MEDSTAT_RUNS_ROOT` unset the
server allocates runs under `<first read root>/medstat_runs` (what the runner expects), the
server's argument guards (`ALLOWED_ROOTS`) include every `MEDSTAT_LINUX_READ_ROOTS` entry, and the
mounts use the same roots. A mismatch (different runs root, explicit output parent outside the
runs root, absolute input outside the suite / read roots / runs root, missing read root) is
refused with `MS_LINUX_CONFIG` before any run leaf is allocated. Settings come from the
environment: `MEDSTAT_LINUX_IMAGE` (default: the pinned digest),
`MEDSTAT_LINUX_READ_ROOTS` (`os.pathsep`-separated; default `/srv/research/mimic/automation`),
`MEDSTAT_RUNS_ROOT` (default `<first read root>/medstat_runs`), `MEDSTAT_SUITE_ROOT`,
`MEDSTAT_LINUX_LABEL_PREFIX` (container label prefix, default `medstat.runner`) and
`MEDSTAT_LINUX_DOCKER`. `build()` constructs the argv without starting Docker and is what
`test_linux_runner.py` checks.

## `engine`

| `engine` | How | When |
|---|---|---|
| `container` (default) | `powershell -File bin/medstat-r-route.ps1 Rscript ...` -> WSL -> `docker run medstat-r:latest` | The reference environment. Use it for anything that will be reported. |
| `native` | `C:\Program Files\R\R-4.6.0\bin\Rscript.exe` | Faster startup; useful for iterating. |

**Route decision.** MCP-DESIGN flagged a risk that the router's stdout might be
truncated when PowerShell is driven through a pipe, with a fallback plan of
re-implementing the path translation in Python and shipping a temp bash script
to `wsl -e bash`. That risk was measured on 2026-09-02 and does not exist:
driven from a Python subprocess with captured pipes, the router returned
`--help` byte-identical to native Rscript (same sha256 after CRLF
normalization) and passed a deliberately large 502,893-character / 4000-line
stdout through intact. So **the shell reuses the router** and the single source
of truth for Windows -> WSL path translation stays in the one place the suite
already maintains it.

`--help` text is identical from both engines, so it is cached once per module,
acquired natively when native R is present and from the container otherwise.

## Manifest

```
schema_version, run_id, status, module, engine, exit_code, duration_s,
outdir, requested_outdir, command, artifact_count, total_artifact_count
artifacts            grouped as tables/figures/draft/qc/provenance/
                     publication/machine/other,
                     each {name, bytes}
qc_triggered         [{id, severity, message}] -- rows where triggered==TRUE
engine_warnings      MS_* codes and convergence/NaN/singularity lines scraped
structured_warnings  `{code, message}` companion records for engine_warnings
                     out of stderr+stdout
effect_table         up to 20 estimate rows
effect_table_sources / effect_table_schema
degenerate_estimates [{row, issue}]
results_summary      top-level scalars of the module's results JSON (optional)
stderr_tail (40 lines) / stdout_tail (20 lines) / notes
```

For compatibility, `artifact_count` and `artifacts` continue to describe only
engine outputs. `all_artifact_count` and `all_artifacts` describe the complete
on-disk inventory except `provenance/publication_manifest.json`: a manifest
cannot accurately self-report its own bytes because it is written after the
inventory. `total_artifact_count` uses that same explicit exclusion. Do not
infer a fixed `+4`: the v1 finalizer writes five dynamic publication artifacts.

The five publication artifacts written by every finalized run are:

```
provenance/publication_manifest.json
publication/review.json
publication/artifact_index.json
publication/results_outline.md
publication/value_map.json
```

The status vocabulary is `blocked`, `needs_input`, `review_required`, and
`ready_for_manuscript_integration`. `review.json` separates checks the
finalizer actually performed (`automated_checks`) from work it did not claim
to automate (`human_review_pending`). This wave checks artifact presence using
module aliases/expectations, real canonical effect-table schema validation,
caption-sidecar evidence, PNG pixel dimensions, QC dialects, and hashes.
Canonical effect tables and other mappable CSV/JSON estimate rows are compared
through `value_map.json`, which records included, skipped and unmappable
sources. One-sided missing/NA fields are recorded as coverage gaps, while
contradictory finite values and non-finite values remain blocking conflicts.
Markdown, DOCX, caption semantics and visual font/cropping/colour
review remain explicitly pending where they cannot be verified reliably.

Accepted or rejected reviewer decisions are revalidated inside the publication
core regardless of whether they arrived through the MCP call or were already
present in an imported manifest. Every such decision must reference fixed local
engine evidence, provide exact SHA-256 coverage for every evidence path, and
match the current bytes. Dynamic publication artifacts and unverifiable URLs
cannot be used as decision evidence.

Three of those fields come from the blind-user simulation and are the reason
the envelope is not just a file tree:

- **`engine_warnings`** -- the blind run found a non-converged joint-frailty
  model whose only trace anywhere was a console line: no QC rule fired and
  nothing was written to disk. The shell now scrapes those lines (including the
  bodies under a bare `Warning message:` header, which on its own says nothing)
  and puts them next to the QC block. **Read this field before quoting any
  number.**
- **`effect_table`** -- the primary machine payload. `results.json` has no
  cross-module schema (four modules, four disjoint key sets, three different
  locations), while the effect table does, so the effect table leads and
  `results_summary` is optional. Detection is by **column header**, not
  filename, because filenames are not predictable across modules:
  `effect_table_schema` says `shared-schema` only when all 20 canonical columns
  are present and the persisted CSV is then passed through the real shared R
  `validate_effect_table()` implementation. It says
  `module-local` when the shell fell back to a small estimate+CI+P table.
  RCS currently produces such a point-contrast table, but its publication rule
  now requires a canonical effect table, so module-local RCS estimates cannot
  clear the publication gate.
- **`degenerate_estimates`** -- a purely mechanical scan of those same rows for
  a zero-width confidence interval or a point estimate outside its own
  interval. No engine was touched to add it.

The response manifest is held under 8,000 characters by shrinking in a fixed order
(stderr tail, stdout tail, `results_summary`, QC rows, artifact listing, and
only last the effect table and engine warnings), recording what it dropped in
`notes`. It is never truncated as raw text, so it remains valid strict JSON at
every budget. Non-finite values become `null` and are recorded as structured
serialization warnings in the full manifest. Full content and streaming
SHA-256 hashes are always available through `medstat_read`.

The manifest also records the Git commit and dirty state, the selected module
entry-script hash, structured Python and R package inventories, R session
information, and an immutable container image ID when the container engine is
used. Missing required provenance is a blocking finding. Validator/finalizer
and rule-catalog records are strictly typed and SHA-constrained; a validator
with no canonical candidates is labeled `not_applicable`, not `executed`.

The schemas live in `skills/_shared/schemas/`:
StudyContract v1, LiteratureEvidence v1, PublicationReview v1 and
PublicationManifest v1. The publication rule catalogs are versioned separately
under `skills/_shared/publication/`; journal-specific rules remain warning-only
unless a future explicit profile opts in.

## One pitfall worth remembering

Engine subprocesses are spawned with `stdin=subprocess.DEVNULL`, and that is
load-bearing rather than tidiness. In a **stdio** MCP server the process's own
stdin is the protocol channel from the client. A child that inherits it hangs:
measured on 2026-09-02, `run_recur.R --help` returned in 1.3 s with
`stdin=DEVNULL` and sat at 0% CPU indefinitely when it inherited the MCP pipe.
It would also let the engine eat protocol bytes. Anything added here that
shells out must keep that keyword -- and the phase-two HTTP server should keep
it too, since it costs nothing there.

Two other places where reality differs from MCP-DESIGN section 2, both already
handled: the output layout is **not** uniformly `tables/figures/draft/qc/
provenance/` (sample-size uses those subdirectories, rcs-analysis writes a flat
directory), so artifacts are classified by subdirectory first and filename
second; and QC CSV column sets vary between modules, so they are read by column
name with missing columns tolerated.

## Known limits

- **Windows-first.** Absolute paths, the PowerShell router and `taskkill` are
  hard-coded for this machine; a POSIX host uses the Linux adapter above for
  the `container` engine only. The remote/Streamable-HTTP variant on the
  small host is phase two (MCP-DESIGN section 3C).
- **Timeout kill is best-effort across the WSL boundary.** `taskkill /F /T` by
  PID (never by image name) reliably kills the PowerShell tree; a `docker run`
  already started inside WSL may survive it and need `docker ps` / `docker
  stop`. No module currently approaches 25 minutes.
- **The flag whitelist is permissive by construction.** The regex harvests
  every `--flag` token in the help text, so a flag named only in prose is
  accepted. It rejects typos and hallucinated flags, which is what it is for;
  it is not an argument type-checker. Values are not validated at all -- the
  engine's own `parse_args` remains the authority.
  The regex allows uppercase (`--[A-Za-z0-9][A-Za-z0-9-]*`) rather than the
  lowercase-only form sketched in MCP-DESIGN, because `cpm-pipeline` really has
  `--boot-B` and `its-analysis` really has `--boot-R`; the narrower pattern
  clipped them and then rejected the real flag.
- **No composite pipeline tools.** The blind simulation suggested exposing the
  router's multi-module recipes as single tools; that is a separate decision,
  not part of this prototype.
- **The `--help` cache is per process.** It is never invalidated; restart the
  server after editing an engine's argument parser.
- **Entry scripts come from the router SKILL.md section 1 table**, which is the
  only place that disambiguates the two modules shipping an alias runner
  (`target-trial/run_targettrial.R` and `time-dependent-exposure/run_tdexp.R`
  both re-exec the real runner). Adding a module means adding its row there,
  which you would do anyway.

## Enabling it in Claude Code

Point the stdio registration at this archive's `mcp/server.py` (or set
`MEDSTAT_SUITE_ROOT` to the installed archive root). The server resolves its
own package-local `bin/medstat-r-route.ps1`; it never falls back to a developer
checkout. Verify with your MCP client -- exactly seven tools should be listed.

The CLI path is untouched: every module still runs from `Rscript
<module>/scripts/run_*.R` exactly as its SKILL.md documents, which is what the
small host (no `mcp` package) and any non-MCP host still use.

## Tests

```
python mcp/test_client.py
python mcp/test_publication.py
python mcp/test_scheme.py          # analysis schemes (set MEDSTAT_SCHEME_E2E=0 to skip the real container run)
python mcp/test_review.py          # advisory LLM review slot (fake backends only)
python mcp/test_linux_runner.py    # Linux adapter argv construction (no Docker needed)
```

`test_client.py` drives the server over real MCP stdio: tool/resource surface,
the 27-module
listing, `describe`, all three refusal paths (unknown flag, out-of-root `--data`,
out-of-root `--outdir`), and real runs of `sample-size` and `rcs-analysis` on
**both** engines, ending with `medstat_read` on the produced draft and on a
figure. It opens with offline checks that drive `engine_warnings` and
`degenerate_estimates` on planted input, since a healthy run cannot exercise
either. It writes to the session scratchpad and exits non-zero if any assertion
fails. `test_publication.py` covers schema validation, strict JSON budgeting,
UUID allocation/path guards, artifact aliases, QC normalization, hash tamper
detection, the five standard artifacts, and persisted effect-table validation
through the shared R implementation.
