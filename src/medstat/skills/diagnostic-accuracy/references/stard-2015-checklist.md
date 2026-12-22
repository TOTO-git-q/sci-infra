# STARD 2015 checklist (30 items, transcribed verbatim)

Source: Bossuyt PM, Reitsma JB, Bruns DE, et al. STARD 2015: an updated list of essential items
for reporting diagnostic accuracy studies. *BMJ* 2015;351:h5527 (PMID 26511519), Table 1. Taken
directly from the BMJ original, **not** from any second-hand transcription - a prior audit of a
third-party skill in this codebase found its own STARD list had scrambled item numbers, and the
EQUATOR Network's own summary page independently drops item 21b (it lists only "21a. Participants
with and without the target condition", merging 21a/21b and losing 21b's "distribution of
alternative diagnoses" content). Two different sources, two different kinds of incompleteness -
this file exists so there is exactly one place in this module that is not either of them.

The text below must stay byte-for-byte identical to `STARD_ITEMS` in
`scripts/diagacc_report.R` - that R object is the one actually used to render
`draft/stard_checklist.md` at run time; this file is the human-readable mirror, kept in sync by
hand (per that script's own header comment).

There are four "a/b" item pairs (10a/10b, 12a/12b, 13a/13b, 21a/21b) plus 26 single-numbered
items, for 30 items total.

| Section | No | Item |
|---|---|---|
| Title or abstract | 1 | Identification as a study of diagnostic accuracy using at least one measure of accuracy (such as sensitivity, specificity, predictive values, or AUC) |
| Abstract | 2 | Structured summary of study design, methods, results, and conclusions |
| Introduction | 3 | Scientific and clinical background, including the intended use and clinical role of the index test |
| Introduction | 4 | Study objectives and hypotheses |
| Methods - Study design | 5 | Whether data collection was planned before the index test and reference standard were performed (prospective study) or after (retrospective study) |
| Methods - Participants | 6 | Eligibility criteria |
| Methods - Participants | 7 | On what basis potentially eligible participants were identified |
| Methods - Participants | 8 | Where and when potentially eligible participants were identified (setting, location, and dates) |
| Methods - Participants | 9 | Whether participants formed a consecutive, random, or convenience series |
| Methods - Test methods | 10a | Index test, in sufficient detail to allow replication |
| Methods - Test methods | 10b | Reference standard, in sufficient detail to allow replication |
| Methods - Test methods | 11 | Rationale for choosing the reference standard (if alternatives exist) |
| Methods - Test methods | 12a | Definition of and rationale for test positivity cut-offs or result categories of the index test, distinguishing pre-specified from exploratory |
| Methods - Test methods | 12b | ...of the reference standard, distinguishing pre-specified from exploratory |
| Methods - Test methods | 13a | Whether clinical information and reference standard results were available to the performers or readers of the index test |
| Methods - Test methods | 13b | Whether clinical information and index test results were available to the assessors of the reference standard |
| Methods - Analysis | 14 | Methods for estimating or comparing measures of diagnostic accuracy |
| Methods - Analysis | 15 | How indeterminate index test or reference standard results were handled |
| Methods - Analysis | 16 | How missing data on the index test and reference standard were handled |
| Methods - Analysis | 17 | Any analyses of variability in diagnostic accuracy, distinguishing pre-specified from exploratory |
| Methods - Analysis | 18 | Intended sample size and how it was determined |
| Results - Participants | 19 | Flow of participants, using a diagram |
| Results - Participants | 20 | Baseline demographic and clinical characteristics of participants |
| Results - Participants | 21a | Distribution of severity of disease in those with the target condition |
| Results - Participants | 21b | Distribution of alternative diagnoses in those without the target condition |
| Results - Participants | 22 | Time interval and any clinical interventions between index test and reference standard |
| Results - Test results | 23 | Cross tabulation of the index test results (or their distribution) by the results of the reference standard |
| Results - Test results | 24 | Estimates of diagnostic accuracy and their precision (such as 95% confidence intervals) |
| Results - Test results | 25 | Any adverse events from performing the index test or the reference standard |
| Discussion | 26 | Study limitations, including sources of potential bias, statistical uncertainty, and generalisability |
| Discussion | 27 | Implications for practice, including the intended use and clinical role of the index test |
| Other information | 28 | Registration number and name of registry |
| Other information | 29 | Where the full study protocol can be accessed |
| Other information | 30 | Sources of funding and other support; role of funders |

## What this module can and cannot fill in automatically

This module is an analysis engine, not a manuscript-writing assistant. Of the 30 items above, it
has real data behind exactly 8:

| Item | Filled from |
|---|---|
| 12a | `--cutpoint` and `--cutpoint-source` (or `--cutpoint youden`/`closest.topleft`) |
| 14 | The estimation/comparison methods this run actually used |
| 15 | `--indeterminate` policy and the count of indeterminate results found |
| 16 | The complete-case count this run actually excluded |
| 17 | Whether a cut-off-optimism analysis and/or a subgroup analysis was run |
| 19 | `tables/participant_flow.{csv,md}` |
| 23 | `tables/contingency_2x2.{csv,md}` |
| 24 | `tables/accuracy_primary.{csv,md}` and `tables/auc_summary.{csv,md}`, both with confidence intervals |

The remaining 22 items are written into `draft/stard_checklist.md` as an explicit
`[TO BE COMPLETED BY AUTHORS: <item text>]` placeholder - never guessed, never left blank. A STARD
checklist that quietly fabricates a sentence for, say, "rationale for choosing the reference
standard" is worse than one that visibly asks the authors to fill it in themselves; that is the
zero-fabrication line this project holds everywhere else, applied here too.
