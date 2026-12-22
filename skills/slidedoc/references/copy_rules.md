# Copy rules — slot grammar, the 17 rules, voice fingerprint

## Step 0: the voice fingerprint (never skip)

Before writing ANY copy, spawn an agent (a strong model is worth it) to read the
owner's own hand-tuned reference deck/documents and produce a style guide covering:

1. **Slot grammar** — what kind of content each named slot carries, its length,
   register, punctuation, where terminal periods are allowed.
2. **Sentence shape** — fragments vs sentences; where verbs sit; how numbers embed.
3. **Vocabulary fingerprint** — the recurring verb set, hedging style, plain-English
   substitutions the owner prefers over jargon.
4. **What is ABSENT** — the anti-pattern census (see below), with 3 concrete
   "generic AI would write X / this owner writes Y" title–subtitle contrasts.
5. **Stat formatting conventions** — P, CI, n, ranges, minus signs.

Write it to a file; apply it line-by-line while drafting. When no reference deck
exists, ask the owner for writing they like, or default to the 10 rules below.

## The 10 rules (defaults; the fingerprint overrides)

1. **Title names the page's object, not its conclusion.** Sentence case, one line,
   no period. The conclusion goes in the subtitle.
2. **Subtitle = one line ≤ ~110 chars carrying the key contrast** (between groups,
   over strata). Never restates the title. No period.
3. **Every direction word carries a magnitude with a unit on the same line.**
   "rises" alone is a defect; "rises with BMI · +0.8 y (50s) to +1.9 y (70s) at
   30 vs 22" is the standard.
4. **Count, don't percent, in takeaways:** "9 of 12 strata differ", "all 12",
   "1 of 12". Banned: "75%", "most", "the majority".
5. **Hedge with a bound, not an adverb:** "under 1 y", "≤ 0.3 points", "never more
   than a year". Banned: may, could potentially, somewhat, relatively, fairly.
6. **Use a small house verb set** (rises / falls / flat / flattens / flips / moves /
   differ / spread / stays / peaks / tracks / no relation). A verb outside the set
   is usually jargon or marketing.
7. **Punctuation:** ` · ` separates fragments inline; en dash for ranges and the
   single spaced clause break ` – `; **U+2212 for every negative**; no em dashes,
   no exclamation marks, no bullet glyphs, no Title Case.
8. **Terminal periods only in**: the one full-sentence slot (core-result line),
   right-column prose, and captions/footnotes. Kicker, title, subtitle, takeaway
   lines, chips, labels all end bare.
9. **Stats format fixed:** effect → `(lower, upper)` CI; `P < 0.001` with spaces
   (exact P above it); "95% confidence interval" spelled out in subtitle/methods,
   "95% CI" in footnotes; `n = 401,277` with thousands commas; deltas always carry
   explicit `+`/`−`.
10. **Limitations are flat declaratives naming what is missing** ("sun, smoking and
    skincare unmeasured", "cross-sectional, not a weight recommendation"). Banned:
    "further research is needed", "should be interpreted with caution",
    "In conclusion".

## Rules 11–17 (field-added)

11. **State positively; never write defensively.** Phrases that pre-answer an
    imagined attack — "no cross-age artefact", "weights are a choice, not an
    estimate", "not a weight recommendation", "no distribution pathology" — become
    positive claims: "the fair comparison for every age", "all items count
    equally", "associations, not causes". Limits are stated as plain facts, never
    as disclaimers.
12. **Titles are plain object names, no rhetorical flourish.** "Taking the relation
    apart" reads as contrived; "BMI and skin aging" does not. Echo the naming
    voice of the owner's sibling decks.
13. **Direction cues use plain evaluative words** the audience already owns:
    "higher = worse", "lower = younger" — not descriptive jargon ("more
    aged-looking") once the owner signals a preference.
14. **New numbers never silently overturn an established claim.** When a re-run
    nudges a borderline value across a significance line, the previously accepted
    claim stands (describe the borderline as "flat"/"transition") unless the owner
    explicitly decides to revise the record. Flag the tension; don't rewrite
    history from one fit.
15. **Claim verbs never outrun the engine's own labels.** "saturates"/"flattens"/
    "flat" only where the engine labels saturation or the post-bend slope CI
    includes 0; when the slope merely shrinks (e.g. halves but stays positive),
    write "rise slows", never "saturates". Caught in the field: a claim said
    "men saturate above BMI ≈ 23" while the engine labeled two of the four bands
    monotonic increasing — the audit standard is the shape label + slope CI, not
    the eyeballed curve.
16. **A name's valence must agree with its direction.** A score named "quality"
    reads higher = better; when its convention is higher = worse, rename the
    DISPLAY name until the direction reads naturally ("Quality aging score")
    rather than re-signing the data or fighting the name with direction-cue
    labels. Owner ruling 2026-08-29. Display layer only — algorithms, csv columns
    and signs never change for a naming fix.
17. **A title may carry the finding — but as a report PHRASE, never a forced
    sentence.** "Checking the two scores before using them" says only that work
    happened; "Structure and quality are two different things" says something but
    reads as a manufactured sentence; "Two distinct, well-behaved scores" is the
    form the owner accepted (2026-08-31, "用汇报式的短语，不要强行凑句子"). Noun
    phrase, no verb spine, no colon headline; the supporting numbers go to the
    subtitle. This refines rule 1: object-only titles are the default, a
    finding-carrying phrase is better when the page's whole point IS the finding.

## Anti-pattern census (the AI tells to grep your own draft for)

Key Takeaways · comprehensive · delve · leverage · robust · insight(ful) · crucial ·
notably · furthermore · In conclusion · holistic · remarkable · striking ·
actionable · substantial · dramatic · novel · strategic · significant-as-filler ·
symmetric triads · colon-everywhere headlines · exclamation marks.

A "significant" is allowed only as a literal statistical claim with its test.

## Orientation lines (for non-owner audiences)

Evidence pages carry two lines under the subtitle:
- `WHAT   <measure>, <unit> = <plain-language definition, one line>`
- `READ   <panel meaning> · <axis meaning> · <which side is good> · <what shading
  and reference marks are>`
Label bold accent; text 9.5pt muted. Rewrite READ whenever the figure type changes.
Keep both lines to ONE clause each in non-native-friendly words; statistical
vocabulary (strata, outcome variable, shared variance) stays out of the top of
the page — it lives in the takeaway band details and captions.
**Measure the slot before rewriting it**: on pages where a table or figure occupies one half, the WHAT/READ box is narrower than the standard 880pt (a study-1 baseline page carries 520pt), so a line that fits everywhere else wraps and collides with the line below. Read the shape's Width first, then budget characters against THAT.

## Compression order

When a line is too long: drop adjectives → convert clause to ` · ` fragment →
move the number's CI to the appendix pointer → split into the band's second detail
line. Never compress by deleting the unit or the group label.
