# The narrative spine — section information contracts

A slidedoc is a chain of sections. Each section has an **information contract**:
what the reader must be able to answer after its pages. Plan the deck by writing
one line per page — `primitive · contract · data source` — and get the owner's nod
before drafting copy.

## Full-study spine (the default)

| § | Section | Contract (reader can answer…) | Typical primitive |
|---|---|---|---|
| 1 | Cover | what this is, on what data, by whom | (chrome only) |
| 2 | Who / Data | who was included and why; who was dropped and why; how big | **funnel** |
| 3 | Sample description | what the analysed people look like | **engine-faithful table** |
| 4 | How | what was computed, in what order, with what safeguards | **concept cards** |
| 5 | Primary evidence | what the data shows, before any interpretation | **evidence page** ×N |
| 6 | Framework bridge | why it might look that way; the testable predictions | **pathway bridge** |
| 7 | Test | does each prediction hold, where, how big | **evidence page** ×N |
| 8 | Verdict summary | the few concrete results + what stays open + limits | **verdict fingerprints** |
| 9 | Receipts | every summarized statistic in full table form | **appendix receipts** |

Ordering rule: evidence BEFORE framework. The reader must see the puzzle before
being handed the explanation — it makes the hypothesis page feel earned, not
imposed, and matches how the owner will present it live.

## Variants

- **Progress report** (lab meeting): Question → Where we were (1 page, pointers to
  the previous deck) → What was done since → What it shows → Next experiment.
  Keep §2–4 to one page each; the audience already knows the setup.
- **Single-analysis report**: collapse §6–7; the evidence pages carry small verdict
  chips instead of a separate test section.
- **Combined deck** (two projects in one meeting): each project keeps its own spine;
  a shared cover + contents page with one card per project (title, 3–5 content
  fragments, page range).

## Assembly rules

- Every section ends where the next one's question begins — write the bridge into
  the last takeaway line of the section ("skin is the next deep-dive" → the next
  section IS the skin deep-dive).
- **Every quantity is introduced before its first use** — its construction page
  (both layers: step chain + per-step formula, see `page_patterns` §3), typical
  values from THIS cohort rather than the vendor's brochure, and its measurement
  provenance down to the device level (which instrument, which model, what it
  physically senses). "Defined in the appendix" does not count; the reader meets
  the number in §4, not §9.
- **A claimed motivation gets its own grounding page with real numbers.** "The
  existing classes are too coarse" earns a class-occupancy page built from the
  actual data (n per class, where the mass sits) — a motivation asserted without
  its own evidence is the first place a reader stops believing the deck.
- Anything the audience already accepted lives in ONE pointer line, not re-argued.
- One deck = one question. Material serving a different question goes to its own
  deck, however good it is.
- Number sections in the kicker (`3  Methods · statistics`); appendices letter
  (`Appendix A`). Result pages cross-reference by page number (`tested on p. 8`,
  `class tables: appendix A`) — these pointers are what make a slidedoc navigable
  when read alone, without a presenter.
