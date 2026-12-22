# Page primitives — slots, geometry, anti-patterns

All coordinates assume a 960 × 540 pt canvas (16:9). Every page carries the
standard chrome; primitives fill the space between subtitle and caption.

## Standard chrome (every page)

| Slot | Geometry | Format |
|---|---|---|
| Kicker | 40, 27, 878×23 | 12pt bold muted · `3  Section name  ·  sub-part` |
| Title | 40, 46, 882×32 | 22pt bold ink · the page's OBJECT, never its conclusion |
| Subtitle | 40, 78, 882×22 | 13.5pt muted · ONE line, the conclusion, carries the key contrast |
| PageNum | 896, 508, 43×12 | 10pt faint, right-aligned |
| Caption | 40, 498, 848×14 | 9pt faint prose · provenance, engine, cross-references; ends with a period |

Palette (tokens; swap per house style): INK #33434B · MUTED #6F7E86 · FAINT #9AA7AE ·
ACCENT-1 (teal #0D5C66) · ACCENT-2 (warm red #C4644F) · LINE #C9D2D7 · CARD #F8F5F1 ·
TINT (light accent fill) · reference-marker orange #C77F2E. Font: one family
throughout (e.g. Calibri), weight and size carry all hierarchy. No shadows ever.

## 1 · Funnel (selection cascade)

Any sequential filter: cohort inclusion, data cleaning, screening.
- Left (~55% width): vertical-spine flow, one box per stage with explicit N,
  exclusion boxes branching right with count + short noun-phrase reason. Regenerate
  the image at slide-legible font (≥12pt equivalent after placement) — a
  paper-resolution figure pasted small is the #1 legibility defect.
- Right: instant-read text mirror — `KEPT` label + one chip per inclusion criterion;
  `DROPPED` label + rows of `reason ……… n` (label left, bold number right-aligned);
  closing rule + `analysed  N` line in accent.
- Anti-patterns: analysis pipeline mixed into the flow; boxes without N; per-item
  coverage drawn as a fake sequential cascade when items are independently missing.

## 2 · Engine-faithful table

For any table a validated tool produced (Table 1 generators, model outputs).
- Reproduce the engine's table VERBATIM: same rows (including indented level rows),
  same columns (including P/q), same footnote wording. Do not merge, drop, or
  re-derive cells. Three-line style: top rule (2pt), header rule (1–1.5pt), bottom
  rule (2pt), nothing vertical, no fills except an optional header tint.
- Cell font 8.5–12pt depending on density; first column left-aligned, data columns
  right-aligned; thousands separators; minus = U+2212.
- Takeaway band below highlights 2 lines the audience should carry away.
- Anti-pattern: "improving" the engine's table (放飞自我) — collapsing level rows,
  dropping the test column, rounding differently. If the table needs a different
  shape, re-run the engine with different options.
- **Stratified tables (any grouping variable — sex, arm, site): the group is a bold
  spanning SUBHEADER row with indented level rows under it** (`Men` / `    20s` …
  then `Women` / `    20s` …), never a row-label prefix (`M 20s`). Subheader rows
  carry no data cells; the level rows are indented four spaces. This is the
  journal convention and applies to appendix receipts too.

## 3 · Concept cards (methods / definitions)

2×2 (or 1×N) cards, each: numbered heading (accent, 13.5pt bold) + a small drawn
glyph (~150pt wide, schematic of the concept: a spline with knots, a piecewise bend,
dots-with-CI, items flowing into score boxes) + 3–5 keyword lines (11pt, ` · `
separated fragments — no sentences).
- If one card needs real detail (e.g. a composite's construction), give it item
  lists inline with the two groups' names bolded in their accent colors and drop
  its glyph — text priority over decoration.
- Anti-patterns: paragraphs in cards; glyphs that are decoration rather than the
  concept's actual shape; four cards forced symmetric when one deserves more room.
- **A construction/derivation page carries BOTH layers**: the plain-language step
  chain (one bold verb phrase + one why-line per step) AND the exact formula per
  step on its own line (unicode math, italic serif face) — flow for the room,
  formulas for the one person who will check them.
- **Arrow semantics must be literally true.** In any flow diagram, arrows encode
  the actual data path (e.g. BOTH item groups feed step 1) — never route arrows
  for visual variety; a decorative arrow that points at the wrong step is a
  factual error, not a style choice.

## 4 · Evidence page (the workhorse)

- **Gate before layout — CLASSES → table, continuous scale → figure.** When the
  exposure is an ordered set of named classes (BMI categories, stages, grades),
  the page's primary element is the engine TABLE — class means (SD), or contrasts
  vs the reference class with 95% CI, bold = CI excludes 0 — and the dot-panel
  figure demotes to the appendix. A figure stays primary only with a positive
  justification: distribution (box), a two-way crossing (grouped bar), many
  contrasts at once (forest), or SHAPE on a continuous axis (spline/RCS).
  Evidence: an 11-paper OA survey (categorical BMI classes, continuous outcomes)
  found per-class tables in 10 of 11 and table-primary in 7 of 11; connected
  dot/line class-means panels are the rarest published idiom (2 of 11, never
  primary) — a many-panel grid of them reads as "a table drawn as a figure".
  Full tally: `karada-eda/study02_bmi/report_skin2/research_presentation_conventions.md`
  and `medstat/research/landscape/presentation-categorical-classes.md`.
  **The owner-approved plain-table page recipe** (three review rounds, 2026-08-29):
  kicker · title · one-line subtitle · per-table label (`<Outcome>, <unit>` — no
  claim phrases) · the table · one-line footnote caption, and NOTHING else — no
  WHAT/READ, no takeaway band ("表格以外的字太多了…就是个很简单的 anova 和事后分析").
  Cells = class mean (95% CI) with bold = contrast-vs-reference CI excludes 0 +
  an omnibus q column ("标上CI95显得专业点"); columns sized to content and the
  table centered, never stretched full-width ("表内的空白太多"). The contrast
  (Δ, 95% CI) receipts live in the appendix. Conclusions ride the subtitle and
  the summary page, not per-table prose.
- **Orientation lines** under the subtitle, for readers who don't own the project:
  `WHAT` (9.5pt: what the measured thing IS, its unit, where it comes from) and
  `READ` (how to read the figure: what a panel is, what the axes mean, which side
  is "good", what shading/reference marks are). Label bold accent, text muted.
- **Figure**: full-width (880pt, scale by WIDTH — height-scaling overflows the
  page), top ~140. Assembled from engine outputs; consistent per-panel n labels;
  reference lines marked; no in-figure title (the page already has one) and no
  in-figure interpretation text.
- **Axis labels carry measure + unit + direction cue only** (`Skin age (years)
  ▼ lower = younger`). The reference/contrast explanation ("difference vs a
  BMI-22 peer") lives once in the READ line — never duplicated into the axis.
- **Four curves in one panel is one too many.** When panels would carry
  group × condition (e.g. sex × index), split the GROUP into stacked rows
  sharing one y-scale (reader compares rows at a glance) and encode the
  CONDITION by linestyle (solid/dashed) within the group's own accent color.
  This also keeps each accent color meaning exactly one thing deck-wide.
  Row labels = the group names as colored ylabels; measure + direction cue
  become one rotated label spanning the rows; READ line starts
  `rows = <group A>, then <group B>`. Owner-set reading order: whichever
  group carries the headline effect goes on top.
- **Takeaway band** (40, 424, 880×70, CARD fill): three labeled fragment blocks
  separated by vertical hairlines at x≈334/626. Each block, top to bottom:
  `LABEL` 9pt caps bold (muted, or accent when it's a verdict) → bold claim 12.5pt
  ink → detail line 9.5pt ink → detail line 9.5pt muted. Details carry the numbers
  (per-group trajectories, CIs, thresholds). ≤55 chars per line at 9.5pt/262pt —
  longer wraps and collides.
  Good labels: direction words and questions the block answers — FLIP · LARGEST ·
  SHAPE · DIRECTION · SIZE · VS <other measure> · H1 VERDICT.
- **Caption**: engine + truncation/reference note + `appendix X` pointer.

## 5 · Pathway bridge (framework / hypotheses)

Left-to-right causal read: source node (ellipse, accent outline, tint fill, the
driver) → branch arrows (one accent color per branch) → mechanism boxes (CARD fill:
bold mechanism name + one consequence line + the operational items as small
white chips with an accent `= score/measure` tag chip) → prediction boxes (white,
accent outline: big `H1` + scope chip (`FROM THE 40s` / `EVERY AGE`) + bold
prediction + big direction glyph ▲/▼ + `tested on p. X`).
- Band below: `EVIDENCE FOR H1` / `EVIDENCE FOR H2` / `HOW TESTED` blocks — each
  evidence block cites 2–3 REAL references (verified against a bibliographic
  database before they go on the page; never from memory).
- Anti-patterns: re-listing definitions already on a methods page; face/clip-art
  schematics in an austere deck; hypothesis stated without direction + scope.

## 6 · Verdict fingerprints (summary)

One card per result object (4 across: x = 40 + i·226, 210 wide, ~216 tall):
- name (13.5 bold) → **compact visual fingerprint** → hairline divider → bold
  one-line verdict (ink, 12.5) → detail line (muted 9.5) → verdict chip
  (`H1  MEN ONLY`, tint fill + accent outline) and page ref on the SAME baseline.
- The fingerprint must show the RESULT's shape at a glance. Best default: a
  direction-pip grid (rows = groups, cols = ordered strata; filled squares
  colored good/bad/none by a stated rule, dark = large effect) — data-true,
  legend once under the card row. Avoid raw spaghetti thumbnails (12 overlaid
  curves at stamp size read as noise).
- Below the cards: one labeled 3-block band — the open question (with numbers),
  what's next, LIMITS (flat declaratives naming what is missing).
- Anti-pattern: N identical grey text rows ("blinds" look) — a summary with no
  visual is the ugliest page in the deck; abstract framing titles ("What X answers
  and what it does not") — title it `Summary of results` and list concrete results.

## 7 · Appendix receipts

Per result object one page: left table = group means (SD) per stratum + omnibus
q; right table = pairwise contrasts vs reference with 95% CI, **bold = CI excludes
0**. Both three-line style, 8.5pt cells, 12–13 rows fit at 17pt row height.
Caption states test, correction, class bounds. Every result page's caption points
here; the appendix is what lets the deck survive a hostile "show me the numbers".
