# Production discipline

## Number provenance (hard rule)

- Every number on a slide traces to a validated engine output file (csv/json) —
  validated means: blind re-computation by an independent agent, cross-check against
  a reference implementation, or the engine's own passing QC. Keep one master
  summary file per result family; slides quote it, never re-derive.
- When a sub-agent's prose summary and its own csv disagree, the csv wins — audit
  the csv before repeating any claim in slide copy.
- Sample sizes are asserted, not assumed: scripts that rebuild a cohort must
  `assert n == <expected>` against the documented cascade before producing anything.
- **Never hand-transcribe console output into slide literals.** Even a "small
  descriptive table" gets a persisted generator script + csv artifact, and the
  slide builder reads the file. Hand-typed cells are untraceable, unauditable, and
  quietly drop the engine conventions (units in headers, CI/test columns).
- Where the project has a lab-evidence ledger, the ledger is the master summary:
  numbers are read with `ask`, and the audit is
  `check(target=<deck>, against=[<final manuscript>])` on the built file, run by the
  tool, not by the eye that wrote the slide (SKILL.md, "The builder is not the grader").

## Figures = assembly, not analysis

- The drawing layer reads engine curve/point files and STYLES them; it never
  re-fits, re-aggregates, or "smooths". If a figure needs different content,
  re-run the engine.
- Regenerate figures at slide-legible sizes (fonts ≥ ~12pt equivalent after
  placement). Never paste a paper-resolution figure small.
- No in-figure titles (the page titles it) and no in-figure hypothesis language —
  a figure caption baked into an image cannot be corrected when the interpretation
  changes (this has bitten: an image title claimed "from the 40s" after the data
  said "from the 50s, men only").
- Scale placed images by WIDTH against the canvas; height-scaling a wide figure
  overflows the page silently.

## The QA loop (per page, no exceptions)

1. Build/edit the page → export it as an image → **actually look at it**.
2. Check first: text overflow/wrapping collisions, images past the canvas,
   floating orphan elements, misaligned baselines (chip vs page ref), duplicated
   chrome shapes left by a crashed script.
3. Fix → re-export → look again. Only then move to the next page.
Common defects come from partial script failures — always make build scripts
idempotent (delete-by-name-prefix, then rebuild) so a re-run heals a half-built page.

## The review loop with the owner

- The owner calls pages; change exactly what was called, show the re-render,
  wait for the next call. Do not batch-"improve" pages that were not called.
- When the owner says a page is ugly, diagnose STRUCTURALLY before restyling:
  monotonous repetition (N identical rows), trapped whitespace, orphan elements,
  a text page in a visual deck. Name the cause, propose the fix, build a sample
  page for approval before applying the pattern deck-wide.
- **Build that sample page in its OWN throwaway pptx — never in the approved
  deck.** Same libs, same engine cells, claims verbatim, one slide; export a
  render, get the owner's yes/no, and only then touch the real file. An approved
  deck is not a sketchpad: a layout experiment applied in place costs a rebuild
  when the answer is no.
- Standing decisions (title grammar, band style, pip semantics) get recorded in the
  project's style/SSOT file the moment they are made — the next page must not
  re-litigate them.
- **When the owner is away, review against a written rubric, not against taste.**
  Distill the owner's accumulated corrections into a rubric file carrying: a
  how-they-think preamble · pass-by-pass PASS/FAIL checks, each quoting the
  evidence it is judged against · a severity key splitting FIX-class findings
  (mechanical applications of an existing rule, zero changes to numbers, claims,
  or page count — agents may apply these autonomously) from DECISION-class
  findings, which go to a list for the owner · explicit red lines, including
  granted exceptions and already-fixed items so reviewers do not re-report them.
  Keep the rubric's examples current: a stale example (an already-fixed engine
  quirk still cited as live) nearly misled a reviewer into "correcting" a page
  that was already right.

## Sensitive findings

A result that could undermine a conclusion the audience has already accepted goes
on the page ONLY as a neutral factual statement (directions + numbers, no verdict
language). How to frame it — and whether it appears at all — is the owner's call,
made explicitly, before the deck ships.

## Delegation economy

- Heavy computation, literature verification, and style-fingerprinting go to
  sub-agents (match model tier to the task; reserve the strongest model for taste
  and judgment work like voice analysis).
- Sub-agents that run long jobs keep a worklog (verified state + breakpoint +
  output inventory) so a retry resumes instead of restarting; serialize access to
  any shared heavyweight resource (one container/engine job at a time).
- References cited on any page are verified against a bibliographic database
  (PMID/DOI) by the researching agent — never trusted from memory.
