# genomic-model-zoo-kcnh2-lof

Open, fast, Rust-served missense model for **KCNH2 (hERG, Kv11.1)** loss of function, linked to long QT syndrome type 2. Research use only.

Status: **model trained, pre-registered test run once, results below** (see `docs/MODEL_CARD.md`).

On 4,394 sealed test variants: AUROC 0.828 vs AlphaMissense 0.792 (+0.036, block CI +0.002 to +0.080, pre-registered outcome WIN). Calibration bar missed narrowly (slope 1.16 vs 0.85-1.15). Scores for all 22,021 missense variants: `release/kcnh2_scores.csv`. Research use only.

- Plan: `specs/001-kcnh2-plan.md`
- Data inventory (sources, sizes, licences): `docs/kcnh2_data_inventory.md`
- Similar models and benchmarks: `docs/kcnh2_benchmarks.md`

Sibling project: [genomic-model-zoo](https://github.com/OmKadam16/genomic-model-zoo) (SCN5A loss-of-function, released). The evaluator and engine are copied in here at a pinned version when M1 starts, so a change in one repo cannot alter the other's results.

Main label source: KCNH2 trafficking map on MaveDB, urn:mavedb:00001231-a-2 (CC0).
