# genomic-model-zoo-kcnh2-lof

Open, fast, Rust-served missense model for **KCNH2 (hERG, Kv11.1)** loss of function, linked to long QT syndrome type 2. Research use only.

Status: **model trained, pre-registered test run once, results below** (see `docs/MODEL_CARD.md`).

On 4,394 sealed test variants: AUROC 0.828 vs AlphaMissense 0.792 (+0.036, block CI +0.002 to +0.080, pre-registered outcome WIN). Calibration bar missed narrowly (slope 1.16 vs 0.85-1.15). Scores for all 22,021 missense variants: `release/kcnh2_scores.csv`. Research use only.

- Plan: `specs/001-kcnh2-plan.md`
- Data inventory (sources, sizes, licences): `docs/kcnh2_data_inventory.md`
- Similar models and benchmarks: `docs/kcnh2_benchmarks.md`

Sibling project: [genomic-model-zoo](https://github.com/OmKadam16/genomic-model-zoo) (SCN5A loss-of-function, released). The evaluator and engine are copied in here at a pinned version when M1 starts, so a change in one repo cannot alter the other's results.

Main label source: KCNH2 trafficking map on MaveDB, urn:mavedb:00001231-a-2 (CC0).

## Rust engine and MCP server

`engine/` is a small Rust crate (`kcnh2-engine`, no GPU libraries) that loads `release/kcnh2_bundle.json` (the frozen v3 trees, logistic head, stacker and lookup tables) and scores any KCNH2 missense variant. All 22,021 variants score in about 0.4 s on one CPU core; the bundle loads in about 13 ms.

```bash
cd engine && cargo build --release
./target/release/kcnh2-engine score --bundle ../release/kcnh2_bundle.json --variants R56Q,p.Arg56Gln,A561V
./target/release/kcnh2-engine position --bundle ../release/kcnh2_bundle.json --pos 628
./target/release/kcnh2-engine parity --bundle ../release/kcnh2_bundle.json --reference ../release/parity_reference.csv --tol 1e-9
```

**Parity (checked):** Rust against the unrounded Python frozen model over all 22,021 variants: max absolute difference 4.4e-16, 0 evidence-category disagreements. `serde_json` is built with `float_roundtrip`; without it a tree threshold that equals a feature value can flip by 1 ulp and five variants shift by up to 0.0066.

`mcp_server/kcnh2_server.py` exposes `score_kcnh2_variants`, `scan_kcnh2_position` and `kcnh2_model_info` to Claude over MCP (stdio). Every reply carries the real results and limits, including that the calibration bar was missed. `scripts/test_mcp_handshake.py` runs a real client against it.

Rebuild the bundle and reference: `scripts/export_engine_bundle.py`, `scripts/make_parity_reference.py` (same five path arguments as the training scripts). The bundle is derived from the frozen `models/final_v3.pkl`; its sha256 starts `55d4523ad2552c67`.
