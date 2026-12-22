---
name: slidedoc
description: Turn a FINISHED analysis into a stakeholder-grade slide report (slidedoc) - the professor/organization-facing deck that walks Question -> Data -> Methods -> Evidence -> Framework -> Verdict -> Appendix receipts. Use whenever someone asks to 做汇报 / 组会汇报 / 给教授做deck / 研究汇报PPT / 把分析结果做成幻灯片 / 整理成一个完整研究的ppt / academic slide report / results deck / progress-report deck. Encodes the narrative spine (section information contracts), seven content-agnostic page primitives (funnel, engine-faithful table, concept cards, evidence page, pathway bridge, verdict fingerprints, appendix receipts), a copy grammar with a voice-fingerprint step (learn the owner's style from their own hand-tuned deck BEFORE writing any copy), production discipline (numbers only from validated outputs, figures assembled never recomputed, per-page QA render-and-look loop), and a quarantined PowerPoint COM toolbox with the field-tested pitfall list and helper libraries. NOT for journal formatting or submission styling (physically separate concern), and NOT for running the analysis itself - it starts where the numbers are already validated. For a deck the owner will PRESENT with animation / transitions (组会演讲、要酷炫、先做 HTML 再出 PPT) use the motion-deck skill as the build route; this skill's spine and copy discipline still apply.
---

# slidedoc — 把做完的分析装订成汇报级 deck

This skill turns validated analysis outputs into a slide report an owner can put in
front of a professor, a lab meeting, or an organization. It is **content-agnostic**
(medical, survey, engineering, progress reports) and **layers tool specifics away**:
L1–L3 below never mention PowerPoint; the COM toolbox is one reference module.

## Inputs contract — check before starting

1. **Validated numbers.** Every figure/table cell must trace to an engine output file
   (csv/json) that has been verified (blind re-check, cross-validation, or an
   engine's own QC). If numbers are not settled, stop — this skill does not analyse.
   When the project has a lab-evidence ledger (`brief(project=…)` shows it), the
   ledger is that verified source: see "The builder is not the grader" below.
2. **A reference deck** the owner has personally hand-tuned (for the voice
   fingerprint). If none exists, ask for 2–3 examples of writing they like.
3. **The audience** and what decision/understanding the deck must produce.

## Workflow (7 steps, user gates marked ◉)

| # | Step | Output |
|---|---|---|
| 1 | **Voice fingerprint** — spawn an agent to read the owner's reference deck and distill a style guide (slot grammar, sentence shapes, vocabulary, anti-patterns, stat formats) | `STYLE_GUIDE.md` |
| 2 | **Spine plan** — map the material onto the narrative spine (references/narrative_spine.md); one line per page: primitive + information contract ◉ | page list |
| 3 | **Copy draft** — write every page's slot text per the style guide and copy rules ◉ | copy doc in chat |
| 4 | **Figure factory** — assemble all figures FROM engine outputs (references/production_discipline.md §figures); regenerate at slide-legible font sizes | png set |
| 5 | **Build** — construct pages with the page primitives (references/page_patterns.md) and the toolbox libs; QA-render EVERY page and look at it before moving on | deck file |
| 6 | **Page-by-page review** — the owner calls pages; fix, re-render, confirm ◉ | revisions |
| 7 | **Receipts** — appendix tables (means + post-hoc / raw evidence), pointers from result pages, final full-deck QA pass, then the number check on the finished file (below) | final deck |

Never skip step 1 (copy written before the fingerprint reads as AI filler) and never
skip the QA-look in step 5 (the first render always has real defects: overflow,
overlap, wrapped tags, figure wider than the page).

## The builder is not the grader

Whoever builds the deck has looked at its numbers too often to vouch for them: by
page 20 every number looks right. So the numbers are taken from, and graded by,
something that did not write the deck. With a lab-evidence ledger for the project:

- **Take.** Every number comes out of the ledger (`ask('name or glob')`,
  `ask(panel='Fig2B')` for one figure's worth), never from memory, an earlier chat or
  a previous deck. Results that exist only as engine outputs go in first:
  `record(file=<run dir | evidence.json | csv>)` takes a minute and is what makes
  the grading possible.
- **Grade.** Before the owner's review (step 6) and again on the final file (step 7):
  `check(target='<deck>.pptx', against=['<final manuscript>'], report=true)`.
  `against` makes the manuscript the authority: a number that differs from it is a
  contradiction, not a variant. The deck is not finished while the answer still lists
  a number as unbacked, stale or in conflict; fix it at the source file, not on the
  slide. Numbers backed "by value only" are short numbers that may match by
  coincidence — look at each one.
- **Show.** `report=true` writes an annotated page beside the deck. The Receipts
  appendix says what was graded and how ("N numbers traced to the ledger, M looked at
  by hand"), so the audience's trust rests on a check they could repeat.
- **Numbers the owner dictates** and no ledger holds are recorded as theirs
  (`record(values=[{name, value, label}], origin='owner, <date>')`) rather than left
  as one cell nobody can trace.

No ledger for this project: the csv/json rule in references/production_discipline.md
stands alone, and the owner is told the numbers were traced by hand.

## The narrative spine (summary — full contracts in references/narrative_spine.md)

**Question → Who/Data (funnel + description) → How (methods) → What we saw
(primary evidence) → Why it might be (framework bridge) → Test → Verdict summary →
Receipts (appendix).**

Progress-report variant: Question → Where we were → What was done → What it shows →
Next. Single-analysis variant: collapse bridge/test into one evidence section.

## Page primitives (choose per page — full specs in references/page_patterns.md)

funnel · engine-faithful table · concept cards · evidence page ·
pathway bridge · verdict fingerprints · appendix receipts

## Hard rules digest

- Title = the page's object; the conclusion lives in the subtitle. (copy_rules.md)
- Every direction word carries a magnitude with a unit on the same line.
- Count strata/cases ("9 of 12"), never percent them in takeaways.
- Orientation lines (WHAT / READ) on every evidence page a non-owner will see.
- Takeaway bands are labeled fragment blocks (LABEL → bold claim → detail lines),
  never prose paragraphs; separate columns with hairlines.
- Tables reproduce the generating engine's output faithfully — never freestyle.
- Figures are ASSEMBLED from engine output files; the drawing layer never re-fits.
- Sensitive findings (anything that could undermine a conclusion the audience has
  already accepted): neutral wording on the page, framing decided by the owner.
- Appendix receipts exist for every summarized statistic; result pages point to them.

## References

- `references/narrative_spine.md` — section information contracts + variants
- `references/page_patterns.md` — the 7 primitives: slots, geometry, anti-patterns
- `references/copy_rules.md` — slot grammar, 10 copy rules, voice fingerprint how-to
- `references/production_discipline.md` — provenance, QA loop, review loop, delegation
- `references/powerpoint_com.md` — COM pitfalls + `scripts/deck_lib.ps1` / `scripts/fig_lib.py`
