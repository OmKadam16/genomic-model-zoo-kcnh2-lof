# KCNH2 (hERG, Kv11.1) data inventory for model 2

Searched 2026-12-08: web (papers, preprints, Dryad, Zenodo, GitHub, LOVD, ClinVar Miner), Hugging Face datasets and models, Kaggle. Gene: KCNH2, protein Q12809 (1,159 aa), transcript NM_000238.4. Status tags: **verified** = read on the source page; **to check** = seen in a search snippet or not confirmable from here.

## A0. Found 2026-12-08: the trafficking map is on MaveDB (CC0)

Gene page https://mavedb.org/genes/KCNH2 lists 4 published score sets (read directly):
- urn:mavedb:00001231-a-2, O'Neill 2024 trafficking, 22,824 variants, **CC0**, published Oct 2025, scores as % of WT trafficking with SE and ClinGen log-likelihood-ratio columns, SEM > 0.20 variants already filtered. Download buttons for Scores and Annotated Variants on the page.
- urn:mavedb:00001216-a-1, same trafficking data, 22,806 variants, published Feb 2025 (an earlier version, do not double count). Licence not read.
- urn:mavedb:00001230-a-2, Jiang 2022 automated patch clamp, 76 variants. Licence not read.
- urn:mavedb:00001229-a-2, Kozek S5 pilot, 231 variants. Licence not read.
The 533-variant patch-clamp set from the Circulation paper is **not** on MaveDB; get it from the paper supplement or the authors.

## A. Functional labels (the training and test signal)

| # | Dataset | What it is | Size | Where | Licence / access | Status |
|---|---|---|---|---|---|---|
| A1 | O'Neill, Ng ... Vandenberg, Kroncke, Circulation 2024;150:1869-1881 (preprint medRxiv 10.1101/2024.02.01.24301443) | Trafficking MAVE (cell-surface abundance) across KCNH2 plus automated patch-clamp (APC) peak tail current | Published: 18,796 trafficking variants, 533 APC variants, 1,458 patients. Preprint v1: 18,323 / 506 / 1,150. 420 variants have both assays; rho = 0.69 between them | Scores said to be public at variantbrowser.org; preprint cites Supplemental Table 1 (trafficking) and Table 3 (APC) | Preprint is CC-BY-NC-ND 4.0 (non-commercial, no derivatives). Journal licence **to check**. The browser page showed no download link or terms | verified (counts, licence on preprint); download path **to check** |
| A2 | Ng et al., AJHG 2022 (PMID 35688148): exon 2 hotspot | Trafficking MAVE of all exon 2 SNVs plus heterozygous APC | 458 SNVs by APC | Dryad 10.5061/dryad.zpc866t9x (patch clamp, 155 GB raw plus xlsx of variant locations); Dryad 10.5061/dryad.dbrv15f3f (trafficking, 167 GB raw); Zenodo record 6507250; code github.com/kroncke-lab/KCNH2_DMS | Dryad/Zenodo licence **to check** (Dryad is usually CC0). The raw files are huge; take the exported CSVs and the xlsx first | verified (sizes, 458 SNVs) |
| A3 | Jiang et al., AJHG 2022 (PMID 35688147) | Calibrated APC assay with variant controls | 31 controls (17 P/LP, 14 B/LB); 44 VUS tested; 6 reclassified | Dryad 10.5061/dryad.m905qfv38 (39 GB incl. CSV and variant_locations.xlsx) | **to check** | verified (counts) |
| A4 | Thomson, Jiang ... Ng, 2024 (PMC10840334) | Extends A3: 30 benign plus 30 pathogenic curated controls; Z score of -2 = 55% of WT function; 18 cohort variants | 60 controls | Paper and its supplement | **to check** | verified |
| A5 | Kozek et al., Heart Rhythm 2020 (PMC7704534) | Pilot trafficking DMS, 11 residues in S5 (Y545-C555) | 220 of 231 missense scored | Paper supplement | **to check** | verified |
| A6 | Ng et al. 2021 methods paper (PMC8046900) and UNSW example dataset | Flp-In HEK293 heterozygous APC protocol, example gating data | small example | UNSW dataset page | **to check** | verified (exists) |
| A7 | Literature manual patch clamp and Western/trafficking studies | The long tail of single-variant papers (e.g. T634S, L693P, SIDS cohort of Smith 2024, PMC11081002) | Alameh 2023 reviewed 1,322 missense variants but found functional data patchy and heterogeneous | Alameh et al., Front Physiol 2023 (PMC9968853) and its tables; Kroncke's curated tables in the Bayes penetrance repo | Paper licences differ; extraction by hand | verified (review exists); extraction is a task |
| A8 | Ngo/Clancy 2024-25, eLife 104901 | AlphaFold2-guided closed/open/inactivated hERG structure models, residue-network analysis | structural, not variant labels | elifesciences.org/articles/104901 | open access (CC BY **to check**) | verified (exists) |
| A9 | Sibling channels: KCNQ1 four-assay map (PMC12724399), KCNE1 MAVE (Genome Med 2024, 2,554 surface / ~2,534 function variants), Kir2.1 DMS (Coyote-Maestas, eLife 76903), our SCN5A v7 table | Same kind of label (trafficking or function) on other cardiac channels | thousands each | papers and their supplements | **to check** each | verified (exist) |

Gaps: no KCNH2 set on MaveDB found (the API call from this sandbox failed, so **to check** manually at mavedb.org). Nothing KCNH2-specific on Hugging Face or Kaggle.

## B. Clinical and population labels (weaker, partly circular)

| # | Source | Content | Notes |
|---|---|---|---|
| B1 | ClinVar | ClinVar Miner for "long QT syndrome" lists KCNH2 with 379 pathogenic, 150 likely pathogenic, 1,220 VUS, 827 likely benign, 59 benign (2,615 incl. other types and not-provided); counts include non-missense. Recompute from the ClinVar VCF for missense only | Public domain. Many P/LP calls already used functional or in-silico evidence, so tests on ClinVar are partly circular |
| B2 | gnomAD v4.1 (v4.1.1 released March 2026) | Allele counts, constraint | CC0. Already used in v7 as a feature |
| B3 | LOVD shared KCNH2 | 1,170 public variants, 738 unique, 2,012 individuals; full download link on the gene page | Open; quality varies; many duplicates of ClinVar |
| B4 | Bayes penetrance repo (Kroncke lab, Circ Genom Precis Med 2021) | 871 unique missense/in-frame variants, 4,810 heterozygotes plus 933-person validation cohort of 266 variants | github.com/kroncke-lab/Bayes_KCNH2_LQT2_Penetrance; licence **to check**. Also curated in the KCNH2 Variant Browser |
| B5 | HGMD, CardioClassifier, ClinGen LQTS VCEP | Curated pathogenicity | HGMD is licensed (paid); ClinGen VCEP calls **to check** |
| B6 | Patient-level cohort (1,458 people) | ECG and events | Withheld by the authors for privacy; not usable |

## C. Features and inputs (we mostly already have the pipeline)

AlphaFold DB model AF-Q14524-style entry for Q12809 (CC BY 4.0); PDB 5VA2 (open, 3.8 A), 8ZYN inhibitor-free and 8ZYO astemizole-bound (2024, 3.29 A); AlphaMissense table; ESM-2 650M/3B, ESM-1v x5 (note: KCNH2 is 1,159 aa and these models take about 1,022 tokens, so score in overlapping windows); UniRef/ortholog alignments for conservation; gnomAD counts; neighbour-in-3D features (v7 recipe). Optional: EVE, PrimateAI-3D (licences **to check**), dbNSFP.

## D. Drug-side data (optional extension, different task)

hERG blocker datasets exist on Hugging Face (scikit-fingerprints/TDC_herg, TDC_herg_karim, TDC_herg_central, jablonkagroup/herg_*, woongworks/herg-ncgc-ml-ready-preview). They label molecules, not variants. Useful later for a "does this variant change drug block" model, not for model 2.

## E. Prior models to benchmark against

AlphaMissense, REVEL, CardioBoost (all quoted in Ng 2022 and the Circulation paper), the GENESIS gene-specific models (KCNH2 included, PMID 35357185), the PAS-domain trafficking ML paper (Univ. Kentucky), evolutionary-coupling trafficking predictor (Front Pharmacol 2022).

## Licence check of MaveDB KCNH2 sets (read from the MaveDB pages, 2026-12-12)
All three sets below state "License: CC0 (Public domain), no special data usage policies". No email to the authors is needed to use them.
- urn:mavedb:00001216-a-1 (O'Neill 2024 trafficking, 22,806 variants): the first rows are identical to our training set 00001231-a-2, so this is the same data, not new labels.
- urn:mavedb:00001230-a-2 (Jiang 2022 automated patch clamp, 76 variants, calibrated OddsPath: normal [0.78, 1.22], abnormal below 0.78): small, different assay. Use as an external check, not training.
- urn:mavedb:00001229-a-2 (Kozek 2020 trafficking pilot, 231 variants in one 20-residue S5 region, normal threshold 75): small, other lab and normalisation. Use as an external check.
Still unresolved: the 533-variant patch-clamp table from O'Neill 2024 (supplement terms not seen).
