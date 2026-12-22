# What the literature actually does — and what `--field` changes

Two independent counts, kept separate rather than pooled, from
`acceptance/exemplars/hierarchical-endpoints/PACK.md` section 4.

- **Source 1**: PMID 42518231, JAMA Network Open 2026, a scoping review of **92
  randomised trials** with a hierarchical composite endpoint (45 with published
  results), double extracted at 88% agreement. The largest systematic count of
  practice in this method family.
- **Source 2**: the 23 applied papers in this module's own exemplar pool.

Where they disagree, source 1 decides.

---

## Headline statistic by specialty

This is the single most useful finding in the pack, and it is why `--field`
exists.

| Specialty | Conventional headline | Evidence |
|---|---|---|
| cardiology / heart failure / interventional | **win ratio** (12 of 12 papers) | PMIDs 41335448, 39602173, 39470698, 36254693, 39556714, 38599221, 38197816, 39475399, 41910380, 41144631, 37622681, 38587233 |
| critical care | **win ratio**, or **days alive and free** | 38873723, 41159835, 38019968 versus 41105050, 41805231 |
| infectious disease | **DOOR probability** (2 of 2) | 40802264, 41999287 |
| nephrology | **win odds** | 40139566, 41903707 (both Kidney International) |
| respiratory | win ratio | 41794122 |
| haematology / oncology | win ratio with a Finkelstein-Schoenfeld test | 42212672 |

`--field nephrology` therefore defaults `--estimand` to `win-odds`; every other
field defaults to `win-ratio`. **The field switch is a rendering switch.** It
changes which statistic is called the headline and one sentence of wording. It
does not change the algorithm, and all three statistics are computed and
tabulated whatever it is set to. (That boundary was drawn explicitly at S1 to
stop the specialty split turning into an engine branch.)

---

## Frequency counts behind the defaults

| Question | Majority practice | This module's default |
|---|---|---|
| Which summary measure? | win ratio 46.7% of published trials | win ratio, with win odds and net benefit alongside |
| Report ties? | **~75% report nothing about ties** | **reports them — a deliberate departure**, see below |
| Say where the hierarchy came from? | **82.2% never say** | **mandatory — a deliberate departure** |
| What is at the top of the hierarchy? | death, 80.4% | recommended, not enforced |
| What is at the bottom? | a continuous component, 64.1% | supported natively, no default imposed |
| How many levels? | median 4 (IQR 3–5), range 2–7 | no hard cap; more than 7 draws a note |
| How is a continuous level compared? | raw values, 71.6%; a minimum difference, 10.8% | raw values; `min_diff` and `bins` are switches |
| Both had the event at a level? | **38.0% never say**; otherwise 22 / 21 / 19 | **must be declared — a deliberate departure** |
| Matched or unmatched? | unmatched, 90.5% | unmatched |
| Missing data | no imputation 31.1%; unclear 28.8%; only 4/45 report per-component missingness | no imputation, an unresolvable level ties; **per-component missingness always tabulated — a deliberate departure** |
| Covariate adjustment | none, 82.2% | none; stratification only, categorical only |
| How are results shown? | component table 44.4%, bar chart 22.2%, forest plot 3 of 45 | forest plot **and** cascade **and** the two tables |

### The four deliberate departures from majority practice

Each one is a departure with a citation behind it, not a preference:

1. **Ties are always reported.** The guide this method family reports to says
   the win ratio ignores them and gives no information about similarity between
   groups when they are frequent; the scoping review found a median unresolved
   fraction of 23.8% and a maximum of 77.3%, meaning the estimate can rest on
   under a quarter of the pairs.
2. **The hierarchy's provenance is mandatory.** The review names its absence as
   the field's leading reporting defect.
3. **The tie-break rule must be declared.** With practice split three ways and
   38% silent, there is no convention to inherit, and inheriting silence would
   reproduce the field's largest reproducibility gap.
4. **Per-component missingness is always tabulated.** Reported by 4 of 45
   trials; the review names this as a defect too.

### Where the two sources disagreed

Source 1 found forest plots in only 3 of 45 trials; source 2, drawn from the
four general medical journals and the cardiology flagships, has one in almost
every paper. The module produces the forest **and** the cascade: source 1's
sample spans all journal tiers, source 2's is the target readership, and the two
figures carry complementary information — the effect size against which level
drove it.

---

## Number formatting

Counted directly across the 17 applied win-ratio papers.

| Convention | Count | Default here |
|---|---|---|
| win statistics to 2 decimals | 16 of 17 | 2 (`--digits-win`) |
| win statistics to 1 decimal | 1 of 17 | switch |
| win percentages to 1 decimal | all | 1 (`--digits-pct`) |
| confidence interval separated by an en dash | JAMA / Circulation / Chest | default (`--ci-sep endash`) |
| separated by " to " | NEJM, part of Lancet | `--ci-sep to` |
| `P<0.001` with a leading zero | Circulation / NEJM / Lancet / Chest | default |
| `P < .001` without | JAMA | `--p-style no-leading-zero` |
| percentages of **pairs**, never of participants | universal | enforced, and stated in a mandatory footnote |
