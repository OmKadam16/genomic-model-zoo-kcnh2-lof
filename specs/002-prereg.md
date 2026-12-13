# Pre-registration: KCNH2 loss-of-function model (FROZEN 2026-12-12)

Status: FROZEN 2026-12-12 on Om's approval ("freeze"). The sha256 of this file, the splits, the model and the code are recorded in `splits/FROZEN.txt`; nothing below may change after that. The model is `scripts/train_v3.py` (v1 features, stacked calibrated ensemble, base models refit on train+val+buffer), file `models/final_v3.pkl`.

## Data and split (fixed 2026-12-08)
- Labels: MaveDB urn:mavedb:00001231-a-2 trafficking scores (% of WT), missense only: 20,683 variants (22,824 total; 1,084 nonsense and 1,057 synonymous excluded from the main fit).
- Split: 20-residue blocks, seed 20261208, 20% of blocks test, 10% validation, rest train. Variants within 10 residues or 12 A (CB-CB, AlphaFold model v6, monomer) of any test residue are `buffer` and used for nothing but optional extra training after validation choices are final.
- Counts: train 8,459; validation 958; buffer 6,872; test 4,394. Split map sha256 `06526ee7c181a828bff405405d57ade82cb9fbe898048ffed5c6f482d5c0f3ec` (`splits/variant_splits.csv`, manifest in `splits/split_manifest.json`, script `scripts/make_splits.py`).
- Limitation: the 3D buffer uses the single-chain model, so contacts between the four subunits are not covered.

## Label
Abnormal = trafficking score below 58% of WT (the lower edge of the normal range in the MaveDB method note). Prevalence on non-test variants is 34.7%.

## Primary test
AUROC of the model for abnormal vs normal on the 4,394 test variants, compared with AlphaMissense on the same variants. The 95% CI of the paired difference comes from a **block bootstrap** (resampling the 12 test blocks of 20 residues, 2,000 resamples, seed 20261208), not from DeLong. Reason (found 2026-12-12): variants in the same block are correlated, so the test has about 12 independent units, not 4,394; on the non-test blocks the block-bootstrap CI half-width was about 0.03 (58 blocks), so on 12 blocks it can be about 0.06. A paired DeLong CI is also reported but is not the decision rule.

## Pass rule (set 2026-12-12, Om delegated the numbers; revised 2026-12-12 after the block-CI finding)
Decided by the difference in AUROC (model minus AlphaMissense) on the test set:
- **Strong win:** difference >= +0.04 and the block-bootstrap 95% CI lower bound > 0.
- **Win (the release bar):** difference >= +0.025 and the block-bootstrap 95% CI lower bound > 0. The model must also be no worse than AlphaMissense on the low-noise subset (SE <= 15).
- **Positive, not shown:** difference >= +0.025 but the CI includes zero. Reported as "ahead, not statistically established on 12 blocks".
- **Tie:** difference between -0.025 and +0.025. **Loss:** difference <= -0.025. Both published as such.
Supporting evidence that does not replace the rule: block-cross-validation over all 58 non-test blocks of the frozen recipe, with the same block-bootstrap CI (v1 result before freezing: model 0.883 vs AlphaMissense 0.839, difference +0.043, CI [+0.016, +0.072]).
Why these numbers: AlphaMissense scores 0.839 on non-test data (0.880 on the low-noise subset); +0.025 is about 0.865, below the likely assay-noise ceiling. +0.05 was dropped because it may sit at the ceiling.

## Secondary (reported either way)
1. Spearman with measured trafficking score on the test.
2. Low-noise subset (SE <= 15) AUROC.
3. The 533-variant patch-clamp set as a different-assay test, once obtained (current < 55% of WT).
4. One domain-held-out run (whole PAS domain, residues 1 to about 135), run once.
5. Calibration is a required result, not optional (see next section).
6. Clinical concordance (see section below).

## Calibration (required, reported either way)
- Goal: a score should mean a probability. Output P(abnormal trafficking) per variant, calibrated on out-of-fold predictions from train blocks only (isotonic or Platt, chosen by cross-validation, method fixed before the test is opened).
- Reported on the test set: reliability curve (10 equal-count bins), Brier score, expected calibration error, calibration slope and intercept, each with a block-bootstrap CI. AlphaMissense is put through the same procedure (its score recalibrated on the same train blocks) so the comparison is fair.
- Evidence-strength mapping: score cut-offs for ClinGen-style strong / moderate / supporting / indeterminate, derived from train-block cross-validation only, using the OddsPath approach. Report how many test variants land in each category and the observed abnormal rate inside each.
- Pass condition (set 2026-12-08): on the test set, all three of (a) calibration slope between 0.85 and 1.15, (b) ECE <= 0.05, (c) Brier score lower than AlphaMissense after the same recalibration, with the paired bootstrap 95% CI for the difference excluding zero. (c) is the part that matters in practice: a model is only useful over AlphaMissense if its probabilities are also more trustworthy. Missing any of the three is reported as a calibration failure even if AUROC passes, and the model is released only as "ranking improved, calibration not shown".
- Limit: this calibrates to the trafficking assay, not to patient outcomes. The claim made is "probability of abnormal trafficking", nothing stronger.

## Clinical concordance (required, reported either way)
- Compare scores with ClinVar pathogenic/likely pathogenic vs benign/likely benign KCNH2 missense variants, restricted to variants in the test blocks and buffer-excluded from training. Report AUROC and the count of variants.
- Caveat stated in the report: ClinVar calls are partly circular (many were assigned using predictors such as AlphaMissense) and the set is small, so this is a sanity check on assay-to-disease transfer, not a pass criterion.
- Also report agreement with the trafficking-vs-current relationship (Spearman 0.69 in the source study) on the 533 patch-clamp variants, as the assay-to-assay bridge.

## Rules
- Test rows are opened once, by `evaluate_run.py`, after the model and thresholds are frozen.
- No tuning, feature selection or threshold choice on test or on patch-clamp data.
- Out-of-fold predictions are stored for every ensemble member.
- Fail or tie is reported as such.
