# HE-01 … HE-16 — the guardrail catalogue

Every rule carries its source. A rule that could not be traced to an exemplar
paper, a reporting guide, or a package's own documentation was **not admitted**,
which is why there is nothing here of the "what if the user misuses X" kind.

Implemented in `scripts/hce_qc.R`; every run writes the whole catalogue to
`qc/<prefix>_warnings.csv/.md`, including the rules that did not apply, so the
report always has the same shape.

| Rule | What it enforces | Source |
|---|---|---|
| **HE-01** | The level-by-level win / loss / tie chain closes exactly, and the eight algebraic identities hold to 1e-9 | arithmetic; the chain equalities are set out in PACK T2's self-consistency constraints |
| **HE-02** | Every trial arm, outcome category and stratum level that reaches a reader has an English label; no raw column name, absolute path, or CLI flag survives the release scan | suite-wide labelling convention |
| **HE-03** | Wins, losses **and unresolved ties** are all reported, with the win odds and net benefit beside the win ratio | JAMA win-ratio guide (PMID 41604184): "The win ratio ignores ties, does not provide information about the similarity between treatment groups if ties are frequent"; scoping review (PMID 42518231) recommends the four target parameters together; AJRCCM Perspective (PMID 38285595) lists ignoring ties as the method's main drawback |
| **HE-04** | Comparisons below the first level are marked as conditioned on being tied above, and the drafted text repeats the caveat | PMID 41604184 verbatim: the lower-priority comparisons only include those who did not experience the higher-priority outcome, introducing selection bias; the balance of wins and losses can only be considered quantitatively at the first-ordered level. PMID 42212672 reports the same survivor bias about its own analysis |
| **HE-05** | The unresolved-tie fraction is disclosed, and flagged when it reaches 30% | PMID 42518231: among the trials that reported ties, the median unresolved fraction was 23.8% (IQR 3.1–31.8), maximum 77.3% |
| **HE-06** | Matched versus unmatched pairing and the stratification factors are stated explicitly | PMID 41604184 rule 3; PMID 41794122 self-reports "unmatched" |
| **HE-07** | `--hierarchy-source` and `--prespecified` are mandatory; a hierarchy that was not prespecified forces the permutation sensitivity table and may not switch it off | PMID 41604184 rule 5; PMID 42518231 found 82.2% of trials never say how the hierarchy was arrived at; PMID 41794122 is the worked example of the full permutation set |
| **HE-08** | `--tie-break-at-level` must be declared; there is no default | PMID 42518231: 38.0% of trials never report the rule, and among those that do the three options split 22 / 21 / 19 |
| **HE-09** | Every run warns that win statistics depend on the censoring distribution and follow-up length, limiting cross-study comparison and meta-analysis | PMID 41604184 verbatim |
| **HE-10** | A time-to-event component awards a win only on comparable follow-up; otherwise the pair ties at that level | PMID 38599221 verbatim ("based on similar observation time") |
| **HE-11** | Missingness is tabulated per component; `--missing fail` refuses instead | PMID 42518231: only 4 of 45 trials reported per-component missingness, and the review names this as a defect |
| **HE-12** | `--strata` accepts categorical variables only, and the weighting scheme must be chosen explicitly | PMID 36254693 verbatim ("can be stratified only by categorical variables"); WINS v1.5.1 shows the four schemes give materially different intervals |
| **HE-13** | DOOR superiority is judged by the lower confidence limit exceeding 50%, never by a P value; RADAR is off by default and carries a warning | PMIDs 40802264 and 41999287 Methods; PMID 39049448 shows RADAR concluding placebo superiority (56%) where DOOR correctly favoured the drug (41%) |
| **HE-14** | Days alive and free of X states the death coding in the table footnote, and the analysis route must be declared | PMIDs 41105050 (median difference) and 41805231 (proportional odds) use different routes; PMID 40153559 ranks death as the worst grade |
| **HE-15** | The engine behind the estimate and its interval is named on every artifact, and a counts-only input has no interval to name | numbers-are-self-consistent rule; the withheld interval follows the same discipline as the deterministic mode of the `agreement` module |
| **HE-16** | No reader-facing artifact restates a win statistic as a risk reduction, a "times more effective" claim, or a component-specific effect from a lower level | PMID 41604184 rules 1, 2 and 4; the banned-wording list in PACK section 3 (W7) |

## The banned-wording scan

Before promotion, every rendered `.md` and `.csv` outside `machine/` is scanned.
The run aborts with `MS_CLAIM_CEILING` if any of these appear:

- "reduced the risk of X by n%" applied to a win statistic — a win ratio is not
  a risk ratio and does not convert into one
- "n times more effective"
- a win ratio restated as a risk reduction or as a hazard ratio

What **is** allowed, and what the module writes itself:

> for a randomly chosen {treatment}-{control} pair with a winner, the
> probability that the {treatment} participant was the winner was p%

with `p = WR/(1+WR)`. That is PMID 41794122's own wording, and it is the one
restatement of a win ratio that is arithmetically exact.

The same scan also blocks a raw column name (`MS_RAW_NAME_LEAK`), an absolute
filesystem path (`MS_PATH_LEAK`), a CLI flag name inside the drafted report
(`MS_FLAG_LEAK`), and a pairwise-comparison count that disagrees between the
machine result and the tables (`MS_RELEASE_BLOCKED`).

## Typed errors

All error codes carry the suite's `MS_` prefix. The ones specific to this
module:

| Code | Meaning |
|---|---|
| `MS_CHAIN_BROKEN` | the level-by-level tie chain does not close |
| `MS_IDENTITY_VIOLATED` | the algebraic identities between the win statistics fail |
| `MS_ENGINE_DISAGREEMENT` | the module kernel and WINS disagree on the win proportions |
| `MS_ENGINE_NOT_APPLICABLE` | the requested engine cannot express the requested analysis |
| `MS_ENGINE_FAILED` | the underlying package raised an error |
| `MS_FIGURE_NOT_APPLICABLE` | a figure was requested for a hierarchy of the wrong shape |
| `MS_CLAIM_CEILING` | a reader-facing artifact exceeded the module's claim ceiling |
| `MS_RELEASE_BLOCKED` | a cross-artifact count disagreed |

A failed run leaves nothing behind: the staging directory is removed, and an
output directory the run created is removed too, because an empty `results/`
folder reads as "the analysis ran and produced nothing".
