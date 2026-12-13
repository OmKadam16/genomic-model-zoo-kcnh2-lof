---
license: cc-by-4.0
library_name: other
tags:
  - biology
  - genomics
  - variant-effect-prediction
  - KCNH2
  - hERG
  - ion-channel
  - long-qt-syndrome
  - protein-language-model
  - mcp
pipeline_tag: other
---

# KCNH2 (hERG) trafficking-loss scores (kcnh2_lof_v3)

**Research predictions only. Not a clinical interpretation, not for diagnosis, and not evidence that a variant is pathogenic or benign.**

Scores for all 22,021 possible missense variants of KCNH2 (hERG, Kv11.1, UniProt Q12809, 1,159 aa). The model predicts one specific thing: the probability that a variant has **abnormal protein trafficking** (below 58% of wild-type surface abundance) in the O'Neill et al. 2024 cell assay. Trafficking loss is the best-known way hERG variants cause long QT syndrome type 2, but it is not the only one, and an assay result is not a disease call.

## What we can and cannot claim
- **Can claim:** on a locked, pre-registered, one-shot test (4,394 variants from 12 residue blocks the model never saw, with buffers around them) the model ranks abnormal-trafficking variants **modestly better than AlphaMissense** (AUROC 0.828 vs 0.792, difference +0.036, block-bootstrap 95% CI +0.002 to +0.080). The pre-registered verdict was **WIN**, and the CI lower bound is close to zero.
- **Cannot claim:** that it predicts disease better than AlphaMissense. We never tested that. The ClinVar check is too small to say anything (11 benign variants).
- **Calibration did not fully pass.** Our pre-registered bar needed slope 0.85-1.15, ECE <= 0.05 and a better Brier score than recalibrated AlphaMissense. ECE (0.022) and Brier (0.100 vs 0.140) passed; **slope was 1.16, just outside the bar**. So the release is labelled "ranking improved, calibration not shown".
- **The comparison favours us.** We trained on this assay and the baselines did not.

## Results on the locked test
![AUROC vs baselines](figures/auroc_vs_baselines.png)

| predictor (test, n = 4,394) | AUROC | model minus predictor (block 95% CI) | pre-registered? |
|---|---|---|---|
| **this model** | **0.828** | | |
| AlphaMissense | 0.792 | +0.036 (+0.002 to +0.080) | **yes (the decision rule)** |
| ESM-1v, 5-model mean LLR, zero-shot | 0.790 | +0.038 (+0.008 to +0.074) | no, post hoc |
| ESM-2 3B LLR, zero-shot | 0.772 | +0.056 (+0.019 to +0.091) | no, post hoc |
| ESM-2 650M LLR, zero-shot | 0.763 | +0.065 (+0.018 to +0.116) | no, post hoc |
| BLOSUM62 (negated) | 0.639 | +0.190 (+0.099 to +0.248) | no, post hoc |
| hydrophobicity change | 0.568 | +0.260 (+0.168 to +0.317) | no, post hoc |

Only 12 test blocks, so the intervals are wide; a DeLong p-value (1.3e-7) treats variants as independent and is shown for completeness, not as the decision rule. The post-hoc rows use a separate bootstrap, so the AlphaMissense interval there differs slightly from the pre-registered one in the first line. On the 2,433 low-noise variants (SE <= 15) the numbers are 0.896 vs 0.852 (+0.044). Spearman correlation with the measured trafficking value: 0.387 vs 0.334.

### Calibration
![Calibration on the locked test](figures/calibration_test.png)

Reliability is close to the diagonal, with the slope slightly above the bar. Most variants (3,115 of 4,394) land in the lowest band.

### Evidence categories
![Evidence categories](figures/evidence_categories.png)

The tools report an ACMG-style evidence category with fixed probability cut-offs, not a yes/no call. These numbers are what happened on the locked test; they are descriptive, not a validated classifier. Strong-normal (p < 0.15) is **not evidence a variant is harmless**: 7% of those variants were still abnormal, and trafficking is only one failure mode.

| category | p range | test variants | observed abnormal |
|---|---|---|---|
| abnormal strong | >= 0.90 | 82 | 96% |
| abnormal moderate | 0.70-0.90 | 126 | 83% |
| abnormal supporting | 0.50-0.70 | 130 | 63% |
| indeterminate | 0.30-0.50 | 266 | 48% |
| normal supporting | 0.15-0.30 | 675 | 24% |
| normal strong | < 0.15 | 3,115 | 7% |

### A region the model never saw (PAS domain, residues 1-135)
![Unseen domain](figures/unseen_domain.png)

We retrained without residues 1-135 (plus buffers) and scored them: 2,256 variants, 6 blocks. **Ranking held (AUROC 0.904 vs 0.770, +0.134, CI +0.049 to +0.215), calibration did not** (slope 1.66, ECE 0.27; Brier 0.210 vs 0.203 for AlphaMissense). **In a protein region unlike the training data, use the scores as a ranking only, not as probabilities.**

### ClinVar (exploratory, not informative for ranking models)
152 KCNH2 missense variants with a P/LP or B/LB label that we could score honestly: 141 pathogenic/likely pathogenic and only **11** benign/likely benign. All predictors are near ceiling, and ClinVar labels are partly circular with the tools used to classify variants.

| predictor | AUROC | 95% CI |
|---|---|---|
| this model | 0.998 | 0.992-1.000 |
| AlphaMissense | 0.994 | 0.982-1.000 |
| ESM-1v | 0.991 | 0.974-1.000 |
| measured trafficking value | 0.941 | 0.899-0.977 |

## How it was built
- **Label:** MaveDB `urn:mavedb:00001231-a-2` (O'Neill 2024 trafficking map, CC0). Abnormal = score below 58% of wild type. 20,683 missense variants measured.
- **Features (63, all label-free):** seven ESM masked-marginal log-likelihood ratios (ESM-2 650M and 3B, five ESM-1v), their mean and SD, BLOSUM62 and amino-acid property changes, per-position features (entropy, intolerance, neighbour averages, 3D neighbour counts from AlphaFold AF-Q12809, pLDDT) and 24 PCA components of ESM hidden states. **AlphaMissense is not an input**; it is only a baseline.
- **Model:** gradient-boosted trees + regularised logistic regression + a boosted regressor, combined by a logistic stacker.
- **Split:** 20-residue blocks with 10-residue and 12 A buffers around them, so no test variant is a sequence or structural neighbour of a training variant. Train 8,459, validation 958, buffer 6,872 (kept out of model selection and out of every evaluation; used only in the final refit), test 4,394. Seed 20261208.
- **Pre-registration:** the success rule (AUROC difference vs AlphaMissense with a block-bootstrap CI, plus calibration bars) was written and hash-frozen with the model **before the test labels were opened**, and the test was opened once. Hashes are in `splits/FROZEN.txt`; the full rule is in `specs/002-prereg.md`.
- After the test, the final base models were refit on all 16,289 non-test variants. **Scores for training, validation and buffer variants are therefore in-sample and optimistic** (`in_training = 1`). Test and unmeasured variants are honest out-of-sample scores.
- **Learning curve:** accuracy was still rising by about +0.012 to +0.017 AUROC per doubling of training data when we stopped, so more data would probably help.

## Files
- `kcnh2_scores.csv`: all 22,021 variants: `pos, ref, alt, p_abnormal_trafficking, evidence_category, split, in_training, measured_trafficking_pct_wt`.
- `kcnh2_bundle.json.gz`: the exported frozen model for the Rust engine (trees, logistic head, stacker, per-position tables, precomputed ESM log-probabilities); 4.5 MB unzipped. It is stored gzipped, so run `gunzip -k kcnh2_bundle.json.gz` before using the commands below.
- `parity_reference.csv`: unrounded Python scores for all 22,021 variants, used to check the Rust engine.
- `figures/`, `results/` (test, PAS, post-hoc baselines, ClinVar JSON), `docs/` (model card, data inventory, benchmarks), `specs/002-prereg.md`, `splits/FROZEN.txt`.
- `engine/` (Rust source), `mcp_server/kcnh2_server.py`, `scripts/` (training, evaluation, export, figures).

## The Rust engine, honestly
`engine/` is a small Rust crate, `kcnh2-engine`, that serves the **frozen** model. What it does:
- Loads `kcnh2_bundle.json`, then for a variant such as `R56Q` it looks up the stored ESM scores and position features, builds the 63 features, runs the trees, the logistic head and the stacker, and returns the probability and evidence category. It also scans a whole position (19 substitutions) and can write the full table.
- It reproduces the Python model **exactly**: over all 22,021 variants the largest absolute difference is 4.4e-16 and no variant changes category. That check is `kcnh2-engine parity` against `parity_reference.csv`.
- Speed: all 22,021 variants in about 0.4 s on one CPU core; the bundle loads in about 13 ms.

What it does **not** do:
- **It does not run the protein language models.** The ESM scores for every possible KCNH2 substitution were computed once (on a Kaggle GPU) and stored in the bundle. So it can only score missense variants of KCNH2 Q12809, not other genes, other isoforms or new sequences. (The SCN5A engine can run ESM live in Rust; this one does not.)
- It does **not train** anything, and it does not make the model more accurate. A CSV lookup of the table gives the same numbers equally fast; the engine's value is a dependency-light, tested reimplementation (no Python or GPU) of the inference path, and parsing of `p.Arg56Gln`-style input with per-variant errors.
- A bug caught during parity testing: reading the JSON with default float parsing moved five variants by up to 0.0066 (a tree threshold equal to a feature value flipped by one unit in the last place). The crate now enables exact float parsing.

```bash
cd engine && cargo build --release
./target/release/kcnh2-engine score --bundle ../kcnh2_bundle.json --variants R56Q,p.Arg56Gln,A561V
./target/release/kcnh2-engine position --bundle ../kcnh2_bundle.json --pos 628
./target/release/kcnh2-engine parity --bundle ../kcnh2_bundle.json --reference ../parity_reference.csv --tol 1e-9
```

## Use it with Claude or other agents (MCP server)
Like the SCN5A release, this one ships an MCP server (`mcp_server/kcnh2_server.py`) so Claude and any MCP-compatible agent can score variants. It calls the Rust engine and adds in-training flags and measured assay values from the table:
```bash
KCNH2_ENGINE=engine/target/release/kcnh2-engine KCNH2_BUNDLE=kcnh2_bundle.json KCNH2_TABLE=kcnh2_scores.csv python mcp_server/kcnh2_server.py
```
Tools: `score_kcnh2_variants` (up to 200 variants; an invalid variant gets its own error and never stops the rest), `scan_kcnh2_position` (all 19 substitutions at a residue), and `kcnh2_model_info`. Every reply carries the caveats above, including that the calibration bar was missed and that probabilities do not transfer to unseen regions. A real MCP client handshake is tested in `scripts/test_mcp_handshake.py`.

## Limits, in one place
- Predicts a **cell-assay trafficking** result, not disease, penetrance or clinical significance. Missense only; no gain-of-function, gating or other functional readouts.
- Wins on one pre-registered comparison, with only 12 test blocks and a lower CI bound of +0.002.
- Calibration slope missed its bar (1.16); calibration breaks down in unseen domains.
- Not compared with REVEL, CADD, EVE or PrimateAI-3D (their KCNH2 tables could not be downloaded); the 533-variant patch-clamp set was not used.
- In-sample scores for 16,289 variants used in training; the ClinVar check has only 11 benign variants.

## Code and reproduction
https://github.com/OmKadam16/genomic-model-zoo-kcnh2-lof (sibling: https://huggingface.co/OmKadam16/scn5a-lof-v7). Training and evaluation scripts, the frozen hashes and the pre-registration are in this repo.

## Attribution
- Training labels: O'Neill et al., Circulation 2024, trafficking map via MaveDB (CC0).
- AlphaFold structure of KCNH2 (AF-Q12809), Google DeepMind / EMBL-EBI, CC BY 4.0: Jumper et al. 2021; Varadi et al. 2022. Used for 3D-neighbour features. This table is a derived work and is shared under CC BY 4.0; please credit the sources.
- AlphaMissense scores (Cheng et al. 2023, CC BY 4.0) are used only as a comparison baseline, not as an input.
- Protein language models ESM-2 and ESM-1v (Meta AI, MIT). ClinVar (NCBI) for the exploratory concordance check.
