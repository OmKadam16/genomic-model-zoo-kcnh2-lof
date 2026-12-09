# Pre-registration: KCNH2 loss-of-function model (DRAFT, not frozen)

Status: DRAFT until Om approves. After approval, record the sha256 of this file and the splits in `splits/FROZEN.txt`; nothing below may change after that.

## Data and split (fixed 2026-12-08)
- Labels: MaveDB urn:mavedb:00001231-a-2 trafficking scores (% of WT), missense only: 20,683 variants (22,824 total; 1,084 nonsense and 1,057 synonymous excluded from the main fit).
- Split: 20-residue blocks, seed 20261208, 20% of blocks test, 10% validation, rest train. Variants within 10 residues or 12 A (CB-CB, AlphaFold model v6, monomer) of any test residue are `buffer` and used for nothing but optional extra training after validation choices are final.
- Counts: train 8,459; validation 958; buffer 6,872; test 4,394. Split map sha256 `06526ee7c181a828bff405405d57ade82cb9fbe898048ffed5c6f482d5c0f3ec` (`splits/variant_splits.csv`, manifest in `splits/split_manifest.json`, script `scripts/make_splits.py`).
- Limitation: the 3D buffer uses the single-chain model, so contacts between the four subunits are not covered.

## Label
Abnormal = trafficking score below 58% of WT (the lower edge of the normal range in the MaveDB method note). Prevalence on non-test variants is 34.7%.

## Primary test
AUROC of the model for abnormal vs normal on the 4,394 test variants, compared with AlphaMissense by paired DeLong test. At this size the 95% CI half-width is about 0.012 (`scripts/power_calc.py`).

## Pass rule (proposal, Om sets the margin)
Pass if model AUROC is at least 0.05 above AlphaMissense and the paired 95% CI for the difference excludes zero. Context from non-test data: AlphaMissense alone scores AUROC 0.839 (train+val, n=9,417) and 0.880 on the lower-noise subset (SE <= 15), so 0.05 means about 0.89 on the full test; the assay noise ceiling may sit near there. Alternative margins: +0.03 (smaller but still significant) or "better than AM with CI excluding zero".

## Secondary (reported either way)
1. Spearman with measured trafficking score on the test.
2. Low-noise subset (SE <= 15) AUROC.
3. The 533-variant patch-clamp set as a different-assay test, once obtained (current < 55% of WT).
4. One domain-held-out run (whole PAS domain, residues 1 to about 135), run once.
5. Calibration is a required result, not optional (see next section).
6. Clinical concordance (see section below).

## Calibration (required, reported either way)
- Goal: a score should mean a probability. Output P(abnormal trafficking) per variant, calibrated on out-of-fold predictions from train blocks only (isotonic or Platt, chosen by cross-validation, method fixed before the test is opened).
- Reported on the test set: reliability curve (10 equal-count bins), Brier score, expected calibration error, calibration slope and intercept, each with bootstrap CI over residue blocks. AlphaMissense is put through the same procedure (its score recalibrated on the same train blocks) so the comparison is fair.
- Evidence-strength mapping: score cut-offs for ClinGen-style strong / moderate / supporting / indeterminate, derived from train-block cross-validation only, using the OddsPath approach. Report how many test variants land in each category and the observed abnormal rate inside each.
- Pass condition for this section (proposal, Om sets it): calibration slope between 0.8 and 1.2 and ECE <= 0.05 on test. Missing this is reported as a calibration failure even if AUROC passes.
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
