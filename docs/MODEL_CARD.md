# KCNH2 (hERG) trafficking-loss scores (model kcnh2_lof_v3) — model card

**Research predictions only. Not a clinical tool and not a clinical interpretation.**

## What it is
For every KCNH2 (Kv11.1, UniProt Q12809) missense variant (22,021 = 1,159 positions x 19) the model gives `p_abnormal_trafficking`: the estimated probability that the variant reduces surface trafficking in HEK293 cells below 58% of wild type (the lower edge of the normal range in the source assay). Higher = more likely abnormal. Table: `release/kcnh2_scores.csv`. Each row also has a coarse evidence category (fixed probability cut-offs: abnormal strong >= 0.90, moderate 0.70-0.90, supporting 0.50-0.70, indeterminate 0.30-0.50, normal supporting 0.15-0.30, normal strong < 0.15) and an `in_training` flag.

It predicts a **lab trafficking measurement**, not patient outcome, not channel current, and not drug block. Trafficking and current agree only partly (Spearman 0.69 in the source study).

## How it was built
- Labels: MaveDB urn:mavedb:00001231-a-2 (O'Neill 2024 flow-cytometry trafficking map, CC0). 20,683 missense variants; abnormal = score < 58% of wild type.
- Features (all label-free): ESM-2 650M and 3B, five ESM-1v models (masked-marginal log-likelihood ratios and hidden states), AlphaFold monomer structure (burial, confidence, neighbours), per-position tolerance, BLOSUM62, amino-acid properties. AlphaMissense is NOT an input; it is only the comparison baseline.
- Model: gradient-boosted trees, logistic regression and a boosted regressor, stacked by logistic regression into one probability. Base models were refit on all 16,289 non-test labelled variants.
- Split: 20-residue blocks, 20% of blocks held out as the test (12 blocks, 4,394 variants), with 10-residue and 12 A buffers so neighbouring sites cannot leak. Pre-registered (`specs/002-prereg.md`), frozen before the test was opened (`splits/FROZEN.txt`, commit d867e0b), opened once.

## How well it works (honest)
Test: 4,394 variants never seen in any form (17.6% abnormal), compared with AlphaMissense on the same variants.

| | this model | AlphaMissense |
|---|---|---|
| AUROC, all test variants | **0.828** | 0.792 |
| AUROC, low-noise subset (SE <= 15, n = 2,433) | **0.896** | 0.852 |
| Spearman with measured trafficking | 0.387 | 0.334 |
| Brier score (after the same recalibration) | **0.100** | 0.140 |
| Expected calibration error | **0.022** | 0.105 |

- Gain over AlphaMissense +0.036 AUROC; 95% block-bootstrap CI [+0.002, +0.080]. Pre-registered outcome: **WIN** (the CI lower bound clears zero only just). The test contains only 12 independent blocks, so the interval is wide.
- **Calibration: not passed.** The pre-registered bar was slope 0.85-1.15; the model's slope on test was 1.16 (slightly underconfident). ECE and the Brier comparison passed. By the pre-registered rule this release is "ranking improved, calibration not shown".
- Evidence categories on test (observed abnormal rate): p >= 0.90: 96% (n = 82); 0.70-0.90: 83% (126); 0.50-0.70: 63% (130); 0.30-0.50: 48% (266); 0.15-0.30: 24% (675); < 0.15: 7% (3,115).
- Cross-validation on non-test blocks gave a larger gap (0.883 vs 0.839); the test blocks are harder for both models.
- **Unseen-domain check** (whole PAS domain, residues 1-135, held out with buffers, 2,256 variants, 6 blocks): AUROC 0.904 vs AlphaMissense 0.770 (gain +0.134, block CI [+0.049, +0.215]). Ranking carries over to a new domain, but **probabilities do not**: calibration slope 1.66, ECE 0.27, Brier 0.210 vs 0.203 for AlphaMissense. Treat probabilities in a region with no nearby training data as rankings only.

## Limits
- Variants in `in_training` = 1 have in-sample scores (optimistic). Only the 12 test blocks (`split` = test) and the unmeasured variants are out-of-sample.
- Trafficking assay only (flow cytometry, HEK293). Variants that traffic normally can still fail to conduct current.
- AlphaFold structure features come from a single-chain model; contacts between the four subunits are not modelled.
- ClinVar check (exploratory, 2026-12-12, ClinVar build 261209): 152 KCNH2 missense variants with an out-of-sample score and a pathogenic/likely pathogenic (141) or benign/likely benign (11) label. AUROC: this model 0.998, AlphaMissense 0.994, ESM-1v 0.991, the measured trafficking value itself 0.941. This does **not** show our model is better: with only 11 benign variants every predictor is near the ceiling, and ClinVar labels are partly circular (predictors such as AlphaMissense and this assay's own data feed ClinVar classifications). It only shows the scores do not contradict clinical labels. Data: `data/kcnh2_clinvar_missense.tsv` (NCBI ClinVar, public domain), `scripts/clinvar_concordance.py`.
- Not run: the 533-variant patch-clamp set (terms not confirmed); formal ClinGen OddsPath calibration (needs enough clinical controls; there are only 11 benign ones).
- Position 1 (start-loss) and splice effects of the underlying DNA change are not modelled.
- The test was opened once; any further claims about it need new untouched data.

## Reproduce
`scripts/train_v3.py` (training), `scripts/evaluate_run.py` (one-shot test, hash-checked against `splits/FROZEN.txt`), `scripts/pas_holdout.py`, `scripts/make_release_table.py`. ESM features are in `features/esm/` (made by `scripts/esm_features.py` on a Kaggle GPU).

## Licence and attribution
Code MIT. Labels: MaveDB 00001231-a-2, CC0 (O'Neill et al., Circulation 2024). Structure: AlphaFold DB model AF-Q12809-F1 (CC BY 4.0, Jumper et al. 2021; Varadi et al. 2022). ESM-2 and ESM-1v (MIT, Meta AI). AlphaMissense (Cheng et al. 2023) used only as a baseline.

## Engine and MCP server (M4)

A Rust engine (`engine/`) and an MCP server (`mcp_server/kcnh2_server.py`) serve the frozen v3 model. The engine reproduces the Python model exactly: across all 22,021 missense variants the largest absolute difference in `p_abnormal_trafficking` is 4.4e-16 and no variant changes evidence category. The engine and server do not change any model weight, split or result; every limit stated above (calibration slope 1.16 above the 1.15 bar, assay rather than disease, probabilities that do not transfer to unseen regions) is returned with each MCP reply.
