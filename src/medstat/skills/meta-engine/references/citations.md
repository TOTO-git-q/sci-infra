# Citations

Every citation below is copied from `research/phase2/P2-meta-engine.md`'s own citation tables
(sec 0.5), each already PubMed-verified there (title/author/journal re-read against the PMID) --
no new citation has been added independently by this module's builder. The spec's own sec 0.5
records a specific warning worth repeating here: its first draft wrote five PMIDs from memory
and all five turned out to be wrong on re-verification (e.g. one remembered as a trim-and-fill
methods paper was actually an unrelated paper on time-delayed neural network stability) -- the
rule that produced is **never write a PMID from memory**; if this file is ever extended, the new
entry's PMID must be looked up and title/author/journal re-read against it before being added.

## Reporting guidelines

| Ref | Citation | PMID | Used for |
|---|---|---|---|
| G1 | Page MJ, et al. The PRISMA 2020 statement. *BMJ* 2021;372:n71 | 33782057 | Report template skeleton |
| G2 | Page MJ, et al. PRISMA 2020 explanation and elaboration. *BMJ* 2021;372:n160 | 33781993 | Item-level detail |
| G3 | Cochrane Handbook, current version, ch.10 (official page, full text) | -- | MH vs IV, tau2/CI, zero-cell, rare-event, prediction-interval defaults |
| G4 | Cochrane Handbook, current version, ch.13 (official page, full text) | -- | Small-study-effects testing: contour funnels, k>=10 rule |
| G5 | AHRQ Methods Guide, "Conducting Quantitative Synthesis" (NCBI Bookshelf NBK49407, full text) | -- | Meta-regression study-count minimum; subgroup minimum-4 rule |
| G6 | Stroup DF, et al. MOOSE. *JAMA* 2000;283:2008-12 | 10789670 | Observational-evidence reporting conventions (no dedicated CLI flag; this module has no `--guideline` option) |
| G7 | Sterne JAC, et al. RoB 2. *BMJ* 2019;366:l4898 | 31462531 | RCT risk-of-bias tool (read-only routing) |
| G8 | Sterne JA, et al. ROBINS-I. *BMJ* 2016;355:i4919 | 27733354 | Non-randomised risk-of-bias tool (read-only routing) |

## Methodology

| Ref | Citation | PMID | Used for |
|---|---|---|---|
| M1 | DerSimonian R, Laird N. *Control Clin Trials* 1986;7:177-88 | 3802833 | DerSimonian-Laird tau2 (legacy option) |
| M2 | Higgins JPT, Thompson SG. *Stat Med* 2002;21:1539-58 | 12111919 | I2/H definition (Q-based) |
| M3 | Higgins JPT, Thompson SG, Spiegelhalter DJ. *J R Stat Soc Ser A* 2009;172:137-59 | 19381330 | HTS prediction-interval formula (this module's default) |
| M4 | IntHout J, Ioannidis JPA, Borm GF. *BMC Med Res Methodol* 2014;14:25 | 24548571 | Hartung-Knapp CI |
| M5 | Veroniki AA, et al. *Res Synth Methods* 2016;7:55-79 | 26332144 | tau2 estimator choice (REML default) |
| M6 | Langan D, et al. *Res Synth Methods* 2019;10:83-98 | 30067315 | tau2 estimator choice (REML/PM recommended) |
| M7 | IntHout J, et al. *BMJ Open* 2016;6:e010247 | 27406637 | Routine prediction-interval reporting |
| M8 | Jackson D, Turner R. *Res Synth Methods* 2017;8:290-302 | 28378395 | Small-k random-effects caution (ME-19 basis) |
| M9 | Sweeting MJ, Sutton AJ, Lambert PC. *Stat Med* 2004;23:1351-75 | 15116347 | Continuity-correction guidance (MH.exact=TRUE default) |
| M10 | Bradburn MJ, et al. *Stat Med* 2007;26:53-77 | 16596572 | Rare-event / Peto method, its preconditions |
| M11 | Stijnen T, Hamza TH, Ozdemir P. *Stat Med* 2010;29:3046-67 | 20827667 | GLMM for sparse event data (single-arm default) |
| M12 | Tierney JF, et al. *Trials* 2007;8:16 | 17555582 | HR extraction convention (generic input's own boundary) |

## Single-proportion pooling (the field's own PFT-vs-GLMM disagreement)

| Ref | Citation | PMID | Position |
|---|---|---|---|
| P1 | Schwarzer G, et al. *Res Synth Methods* 2019;10:476-83 | 30945438 | Against PFT (primary basis for the logit+GLMM default) |
| P2 | Rover C, Friede T. *Res Synth Methods* 2022;13:645-8 | 35837800 | Against PFT ("issues of monotonicity and invertibility") |
| P3 | Doi SA, Xu C. *J Evid Based Med* 2021;14:259-61 | 34632718 | Defends PFT (cited only to document the disagreement exists; content not otherwise used, no abstract on PubMed) |
| P4 | Barker TH, et al. *BMC Med Res Methodol* 2021;21:189 | 34544368 | Operational guidance for proportion synthesis |
| P5 | Migliavaca CB, et al. *Res Synth Methods* 2022;13:363-7 | 35088937 | I2 not reliable for proportion pools -- basis for skipping Cochrane bands on single-arm output |

## Publication bias / small-study effects

| Ref | Citation | PMID | Used for |
|---|---|---|---|
| B1 | Egger M, et al. *BMJ* 1997;315:629-34 | 9310563 | Egger's test |
| B2 | Begg CB, Mazumdar M. *Biometrics* 1994;50:1088-101 | 7786990 | Begg's test |
| B3 | Sterne JA, Egger M. *J Clin Epidemiol* 2001;54:1046-55 | 11576817 | Funnel-plot y-axis = SE convention |
| B4 | Harbord RM, Egger M, Sterne JA. *Stat Med* 2006;25:3443-57 | 16345038 | Harbord's test (default for ratio-measure outcomes) |
| B5 | Peters JL, et al. *J Clin Epidemiol* 2008;61:991-6 | 18538991 | Contour-enhanced funnel plots |
| B6 | Duval S, Tweedie R. *Biometrics* 2000;56:455-63 | 10877304 | Trim-and-fill |
| B7 | Terrin N, et al. *Stat Med* 2003;22:2113-26 | 12820277 | Trim-and-fill can impute bias under heterogeneity (ME-06 basis) |
| B8 | Peters JL, et al. *Stat Med* 2007;26:4544-62 | 17476644 | Trim-and-fill as sensitivity-only, not a corrected estimate |
| B9 | Sterne JA, et al. *BMJ* 2011;343:d4002 | 21784880 | Overall funnel-plot interpretation guidance |

Three PMIDs the spec explicitly identifies as illustrative journal usage samples (not
methodology citations this module builds a rule from): *Lancet* 2025 (PMID 40840478), *JAMA*
2022 (PMID 36318133), *BMJ* 2022 (PMID 35236664) -- used only to calibrate the Results template's
wording (I2 immediately after the pooled effect, k and n in the sentence, an absolute effect
alongside a relative one), not reproduced here as data.
