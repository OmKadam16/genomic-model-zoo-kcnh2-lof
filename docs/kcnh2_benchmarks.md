# KCNH2 similar models and their benchmarks

Searched 2026-12-08 (papers via the Firecrawl paper index, MaveDB pages, PMC, bioRxiv/medRxiv). Status: **read** = numbers taken from a page or abstract I read; **not read** = found, abstract only or full text unavailable; do not quote numbers from those rows.

## 1. Comparable models

| Model | Task and labels | Train / test | Reported result | Leakage control | Public? | Status |
|---|---|---|---|---|---|---|
| Ng et al., AJHG 2022 (PMC9300756) trafficking assay vs predictors | Assay as a classifier of functional LoF (patch clamp) | n not read | Trafficking assay AUC 0.94; REVEL and CardioBoost AUC 0.81 (quoted from the paper's summary) | Not a trained model | Data yes | read (summary only) |
| O'Neill et al., Circulation 2024 | Trafficking vs patch-clamp, ClinGen calibration | 22,824 trafficking, 533 APC, 1,458 patients | Spearman rho 0.69 between assays (n=433); OddsPath normal 0.098 (BS3 Moderate), abnormal 11.895 (PS3 Moderate); 20-year event AUC 0.80 (sex + QTc) to 0.86 with penetrance scores + MAVE | n/a | MaveDB, CC0 | read |
| SPARC, Europace 2026 (PMC12877647) | Structural score (5 metrics) as binary hERG classifier | Scored 1,727 ClinVar + French-cohort variants; 33 variants checked by automated patch clamp | No AUROC. 260 flagged high-risk; 215 (82.7%) also AlphaMissense-pathogenic; 38% of high-scoring variants are ACMG P/LP | None; the authors note ACMG labels are very imbalanced | Python tool, free | read |
| PAS-domain Kv11.1 ML (J Mol Cell Cardiol 2023) | Trafficking vs not, PAS domain only | 75 variants (45 trafficking, 30 not) | Random forest on MD features about 76% accuracy; 59% to 67% for the non-trafficking class with added bioinformatics scores | Simple held-out split | Not checked | read |
| GENESIS, Circ Arrhythm Electrophysiol 2022 (PMC9018586) | Gene-specific ML for RYR2, KCNQ1, KCNH2, SCN5A, ClinVar-style labels | not read | Summary says it beat existing tools; KCNH2 AUROC not retrieved | Not read | Not checked | not read |
| MissION, medRxiv 2025 | Gain vs loss of function across ion channels, protein language model | 3,176 variants in the abstract (1,996 in an older version) | ROC-AUC 0.925 overall; predictions for over 600,000 channel variants | Not read | Web tool | read (abstract) |
| Multi-task multi-kernel learning, PLoS Comput Biol 2023 (PMC10019634) | Gain vs loss of function across channels with phenotype data | not read | AUROC 0.912 (SD 0.025), accuracy 0.853 | Not read | Not checked | read (abstract) |
| MeTAL, bioRxiv 2026 | Multiparametric ECG/QT risk model, not a variant ranker | 41 KCNH2 variants | No AUROC given in the summary | n/a | Not checked | read (summary) |
| AlphaMissense in cardiac clinic (J Am Heart Assoc 2024, PMC11935564) | Reclassify VUS | 339 missense variants in 266 patients | 86.1% of VUS moved to LP/LB; 90.5% agreement with 109 ClinVar P/LP/B/LB calls | Circular: ClinVar labels | Yes | read (abstract) |
| Heterogeneous VEP performance (Sci Rep 2024) | 35 VEPs, 963 genes | n/a | AUROC varies a lot by gene; disordered regions inflate AUROC | n/a | n/a | read (abstract) |

Found but only titles seen, not read: risk stratification of non-missense KCNH2 variants with deep generative models; nationwide functional profiling of French LQT2 variants; expression-system biases in KCNH2 assays (bioRxiv 2026, says heterozygous expression ratio changes the pathogenicity call for dominant-negative variants); KCNQ1 multimodal variant-effect maps and KCNQ1 classification models (sibling channel); ESMRank (learning-to-rank from DMS).

## 2. What these numbers tell us

- Nobody has published a KCNH2 model trained on the 22.8k-variant trafficking map and tested with spatial control. The closest are small (75 variants), ClinVar-based (GENESIS, circular) or cross-channel (MissION, 0.925 for gain vs loss of function, an easier question than normal vs loss).
- The assay itself sets a ceiling. Trafficking vs patch clamp rho is 0.69, so a model trained on trafficking should not be expected to track current much better than that. A trafficking-based LoF call reached AUC 0.94 against functional LoF, and REVEL/CardioBoost 0.81.
- Realistic bar: AUROC around 0.85 to 0.90 for held-out trafficking LoF, and Spearman about 0.5 to 0.65 against current. These are my estimates, not published numbers.
- AlphaMissense on this exact map is unknown. M0 should score the public AlphaMissense table on the training-block variants only and set the margin from that, before the test is opened.

## 3. Caveats

- SPARC and GENESIS use clinical labels or structure rules, so they are not comparable to a model scored on measured function.
- Several rows are abstract-level only. Treat the table as a map of what to read, not a leaderboard.
