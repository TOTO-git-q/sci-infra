# Citations (distilled from the module's own spec, PMID/DOI pre-verified)

Every citation below is transcribed from `research/phase2/P2-network-meta.md` sec 0.5, which
verified all PMID/DOI/journal/author details against PubMed directly. **No citation in this file
was added by the module's author** - only the spec's own pre-verified list is reproduced here,
scoped to the ones this module's templates/SKILL.md/QC reference actually cite.

## Methodology and guidance

| Ref | Citation | PMID | DOI | Used for |
|---|---|---|---|---|
| M1 | Hutton B, Salanti G, Caldwell DM, et al. The PRISMA extension statement for reporting of systematic reviews incorporating network meta-analyses of health care interventions: checklist and explanations. *Ann Intern Med* 2015;162(11):777-84 | 26030634 | 10.7326/M14-2385 | `nma.methods.reporting` |
| M2 | Salanti G, Ades AE, Ioannidis JP. Graphical methods and numerical summaries for presenting results from multiple-treatment meta-analysis: an overview and tutorial. *J Clin Epidemiol* 2011;64(2):163-71 | 20688472 | 10.1016/j.jclinepi.2010.03.016 | SUCRA's original source; `nma.methods.ranking` |
| M3 | Rucker G, Schwarzer G. Ranking treatments in frequentist network meta-analysis works without resampling methods. *BMC Med Res Methodol* 2015;15:58 | 26227148 | 10.1186/s12874-015-0060-8 | P-score's sole authoritative source; ranking-caution wording |
| M4 | Rucker G. Network meta-analysis, electrical networks and graph theory. *Res Synth Methods* 2012;3(4):312-24 | 26053424 | 10.1002/jrsm.1058 | `netmeta`'s model source (graph theory/weighted least squares) |
| M5 | Rucker G, Schwarzer G. Reduce dimension or reduce weights? Comparing two approaches to multi-arm studies in network meta-analysis. *Stat Med* 2014;33(25):4353-69 | 24942211 | 10.1002/sim.6236 | multi-arm weight reduction; `nma.methods.data_contrast` |
| M6 | Higgins JPT, Jackson D, Barrett JK, Lu G, Ades AE, White IR. Consistency and inconsistency in network meta-analysis: concepts and models for multi-arm studies. *Res Synth Methods* 2012;3(2):98-110 | 26062084 | 10.1002/jrsm.1044 | design-by-treatment interaction's original source |
| M7 | Dias S, Welton NJ, Caldwell DM, Ades AE. Checking consistency in mixed treatment comparison meta-analysis. *Stat Med* 2010;29(7-8):932-44 | 20213715 | 10.1002/sim.3767 | node-splitting / back-calculation's original source |
| M8 | Krahn U, Binder H, Konig J. A graphical tool for locating inconsistency in network meta-analyses. *BMC Med Res Methodol* 2013;13:35 | 23496991 | 10.1186/1471-2288-13-35 | net heat plot; its fixed-effects-only caveat |
| M9 | Chaimani A, Higgins JPT, Mavridis D, Spyridonos P, Salanti G. Graphical tools for network meta-analysis in STATA. *PLoS One* 2013;8(10):e76654 | 24098547 | 10.1371/journal.pone.0076654 | comparison-adjusted funnel plot's standard citation |
| M10 | Chaimani A, Salanti G. Using network meta-analysis to evaluate the existence of small-study effects in a network of interventions. *Res Synth Methods* 2012;3(2):161-76 | 26062088 | 10.1002/jrsm.57 | funnel plots uninterpretable with few studies (NM-12's basis) |
| M11 | Jansen JP, Naci H. Is network meta-analysis as valid as standard pairwise meta-analysis? It all depends on the distribution of effect modifiers. *BMC Med* 2013;11:159 | 23826681 | 10.1186/1741-7015-11-159 | transitivity's clearest statement |
| M12 | Salanti G, Del Giovane C, Chaimani A, Caldwell DM, Higgins JPT. Evaluating the quality of evidence from a network meta-analysis. *PLoS One* 2014;9(7):e99682 | 24992266 | 10.1371/journal.pone.0099682 | GRADE-NMA original framework |
| M13 | Brignardello-Petersen R, Bonner A, Alexander PE, et al. Advances in the GRADE approach to rate the certainty in estimates from a network meta-analysis. *J Clin Epidemiol* 2018;93:36-44 | 29051107 | 10.1016/j.jclinepi.2017.10.005 | global test must not judge comparison-level incoherence; `nma.results.consistency_conflict` |
| M14 | Nikolakopoulou A, Higgins JPT, Papakonstantinou T, et al. CINeMA: An approach for assessing confidence in the results of a network meta-analysis. *PLoS Med* 2020;17(4):e1003082 | 32243458 | 10.1371/journal.pmed.1003082 | six-domain confidence framework; `nma.limitations.default` |
| M15 | Trinquart L, Attiche N, Bafeta A, Porcher R, Ravaud P. Uncertainty in Treatment Rankings: Reanalysis of Network Meta-analyses of Randomized Trials. *Ann Intern Med* 2016;164(10):666-73 | 27089537 | 10.7326/M15-2521 | ranking-caution sentence's primary source |
| M16 | Mbuagbaw L, Rochwerg B, Jaeschke R, et al. Approaches to interpreting and choosing the best treatments in network meta-analyses. *Syst Rev* 2017;6(1):79 | 28403893 | 10.1186/s13643-017-0473-z | ranking display/limitations |
| M17 | Jansen JP, Trikalinos T, Cappelleri JC, et al. Indirect treatment comparison/network meta-analysis study questionnaire... ISPOR-AMCP-NPC Good Practice Task Force report. *Value Health* 2014;17(2):157-73 | 24636374 | 10.1016/j.jval.2014.01.004 | supplementary QC checklist reference |
| M18 | Lunny C, Higgins JPT, White IR, et al. Risk of Bias in Network Meta-Analysis (RoB NMA) tool. *BMJ* 2025;388:e079839 | 40101916 | 10.1136/bmj-2024-079839 | correct citation for the RoB-NMA tool this module does NOT itself produce; referenced only in `draft/limitations.md`'s pointer to a separate assessment |
| M19 | Balduzzi S, Rucker G, Nikolakopoulou A, Papakonstantinou T, Salanti G, Efthimiou O, Schwarzer G. netmeta: An R Package for Network Meta-Analysis Using Frequentist Methods. *J Stat Softw* 2023;106(2):1-40 | (none) | 10.18637/jss.v106.i02 | `netmeta`'s own official citation; `nma.methods.software` |

## Applied papers (real-world sentence style this module's templates borrow from)

| Ref | Citation | PMID | Borrowed for |
|---|---|---|---|
| A1 | Cipriani A, Furukawa TA, Salanti G, et al. Comparative efficacy and acceptability of 21 antidepressant drugs... *Lancet* 2018;391(10128):1357-1366 | 29477251 | "wide CrIs on most of the comparative analyses" -- a top-tier journal's own caution about ranking overinterpretation |
| A2 | Luthra P, Camilleri M, Burr NE, Quigley EMM, Black CJ, Ford AC. Efficacy of drugs in chronic idiopathic constipation... *Lancet Gastroenterol Hepatol* 2019;4(11):831-844 | 31474542 | `nma.methods.ranking`'s real sentence |
| A3 | Black CJ, Staudacher HM, Ford AC. Efficacy of a low FODMAP diet in irritable bowel syndrome... *Gut* 2022;71(6):1117-1126 | 34376515 | `nma.results.ranking`'s real sentence style |
| A4 | Palmer SC, Saglimbene V, Mavridis D, Salanti G, et al. Erythropoiesis-stimulating agents for anaemia in adults with chronic kidney disease... *Cochrane Database Syst Rev* 2014;(12):CD010590 | 25486075 | Cochrane-style conclusion wording |
| A5 | Zhang H, Guo Y, Hua G, et al. Exercise training modalities in prediabetes... *Front Endocrinol* 2024;15:1308959 | 38440785 | The negative example NM-09 exists to block ("showed the most significant improvements... P-score=0.82") |

## Not cited by this module

`Cochrane Handbook for Systematic Reviews of Interventions, Chapter 11 "Undertaking network
meta-analyses"` (Chaimani A, Caldwell DM, Li T, Higgins JPT, Salanti G) is referenced only at the
chapter level in the spec (its own verbatim-quote check failed on the retrieved text) - this
module does not quote a sentence from it either.
