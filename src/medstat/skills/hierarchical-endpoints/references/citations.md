# Citation ledger

All 28 PMIDs below were verified against title, journal, year and DOI during
exemplar collection on 2026-08-27 (`acceptance/exemplars/hierarchical-endpoints/PACK.md`,
appendix A). None is invented and none is mismatched. Two further PMIDs were
collected and then **excluded** with reasons, recorded at the bottom.

## Method guidance and evidence synthesis

| PMID | Journal / year | DOI | Why it is load-bearing here |
|---|---|---|---|
| 41604184 | JAMA 2026 | 10.1001/jama.2025.25686 | The win-ratio guide. Source for HE-03, HE-04, HE-06, HE-07, HE-09, HE-16, and for anchor A's raw pair counts (verified verbatim: 38 781 / 37 225 / 16 438 / 14 664 / 47 867 / 15 208 / 42 337 / 212 520) |
| 42518231 | JAMA Netw Open 2026 | 10.1001/jamanetworkopen.2026.25935 | Scoping review of 92 trials. Every frequency count in `field-conventions.md` |
| 38285595 | Am J Respir Crit Care Med 2024 | 10.1164/rccm.202309-1644CP | Perspective naming ignored ties as the method's main drawback |
| 39049448 | Am J Epidemiol 2025 | 10.1093/aje/kwae237 | Simulation showing RADAR can invert the DOOR conclusion; source for HE-13 |
| 40153559 | Am J Respir Crit Care Med 2025 | 10.1164/rccm.202408-1582OC | Outcome development; death as the worst grade |

## Applied trials — win ratio

| PMID | Journal / year | DOI |
|---|---|---|
| 39470698 | Circulation 2024 (PEERLESS) | 10.1161/CIRCULATIONAHA.124.072364 |
| 36254693 | Eur Heart J 2023 (EMPULSE) | 10.1093/eurheartj/ehac530 |
| 39556714 | Circulation 2024 (SUMMIT) | 10.1161/CIRCULATIONAHA.124.072679 |
| 38599221 | Lancet 2024 (STEP-HFpEF pooled) | 10.1016/S0140-6736(24)00469-0 |
| 42212672 | J Clin Oncol 2026 (CARES) | 10.1200/JCO-26-00755 |
| 41794122 | Chest 2026 (BOREAS/NOTUS) | 10.1016/j.chest.2026.02.005 |
| 41335448 | JAMA 2026 (PARACHUTE-HF) | 10.1001/jama.2025.19808 |
| 41159835 | JAMA 2025 (ANDROMEDA-SHOCK-2) | 10.1001/jama.2025.20402 |
| 38197816 | N Engl J Med 2024 (ATTRibute-CM) | 10.1056/NEJMoa2305434 |
| 41910380 | N Engl J Med 2026 (high-risk PCI) | 10.1056/NEJMoa2515704 |
| 39475399 | N Engl J Med 2024 | 10.1056/NEJMoa2401918 |
| 38587233 | N Engl J Med 2024 | 10.1056/NEJMoa2313917 |
| 41144631 | N Engl J Med 2025 | 10.1056/NEJMoa2509766 |
| 37622681 | N Engl J Med 2023 | 10.1056/NEJMoa2306963 |
| 39602173 | JAMA 2025 | 10.1001/jama.2024.21189 |
| 38873723 | JAMA 2024 | 10.1001/jama.2024.10510 |
| 38019968 | JAMA 2023 | 10.1001/jama.2023.24391 |

## Applied trials — the other two routes

| PMID | Journal / year | DOI | Route |
|---|---|---|---|
| 40802264 | JAMA 2025 (DOTS) | 10.1001/jama.2025.12543 | DOOR |
| 41999287 | JAMA 2026 (FAST) | 10.1001/jama.2026.5487 | DOOR |
| 41105050 | Crit Care Med 2025 (TARTARE-2S) | 10.1097/CCM.0000000000006899 | days alive and free, median difference |
| 41805231 | Crit Care Med 2026 | 10.1097/CCM.0000000000007077 | days alive and free, proportional odds |
| 40139566 | Kidney Int 2025 | 10.1016/j.kint.2025.03.011 | win odds as the headline |
| 41903707 | Kidney Int 2026 | 10.1016/j.kint.2026.02.032 | win odds as the headline |

## Excluded, with the reason

| PMID | Why it was excluded |
|---|---|
| 41167201 | Lancet 2025, transcatheter mitral valve replacement. Its own abstract says the primary endpoint was a **non-hierarchical** composite — an equally weighted composite is the comparator this method family exists to replace, not an instance of it |
| 42584185 | Crit Care Med 2026, acute hypoxaemic respiratory failure registry. Ventilator-free days appear only as a secondary descriptive measure, with no pairwise comparison and no win statistic |

## Software

| Package | Version used | Role |
|---|---|---|
| WINS | 1.5.1 (CRAN 2025-07-02, DOI 10.32614/CRAN.package.WINS) | default engine: win ratio, win odds, net benefit, four stratum weightings, IPCW |
| maraca | 1.1.0 (CRAN 2025-11-20, AstraZeneca) | the maraca figure and its win-odds annotation |
| BuyseTest | 3.3.9 (CRAN 2026-06-01) | independent cross-check only; not an engine here |
| survival | base recommended | component-level hazard ratios and the event-composite figure |
| MASS | base recommended | proportional-odds route for days alive and free |

`WR` 1.0 and `WinRatio` 1.0 exist on CRAN but have not been updated since 2021
and 2020 respectively and are not used.
