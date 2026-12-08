# Spec 001: KCNH2 (hERG) model 2, plan

Status: PLAN, not yet approved by Om. Nothing here is trained. Data facts are in `docs/kcnh2_data_inventory.md`; items marked "to check" there must be resolved in M0.

## 1. Goal

A fast, open, Rust-served KCNH2 missense model that ranks all ~22,000 possible KCNH2 missense variants (1,159 residues x 19) by loss of function, with an honest uncertainty statement. Research use only.

Success is defined **before** training (section 7). If it is missed, we report it as missed, as we did for SCN5A v7.

## 2. What went wrong with SCN5A v7 and what changes

| v7 problem | Effect | Model 2 change |
|---|---|---|
| Only 385 training variants (272 with measured current) | Wide error bars, the stack could only be 9 simple members | Train on the ~18.8k-variant trafficking map (up to ~50x more labels; the missense-only count is not yet known, M0 task); use ~530 patch-clamp variants as the gold test |
| Locked holdout of 88 reused across v6 and v7; thresholds set after reading its reliability table | A 95% CI of 0.778-0.934 and a tie with AlphaMissense; post-hoc category edges | One locked test used once; thresholds fixed from cross-validation on training blocks only; a second, newer confirmatory set kept in reserve |
| Neighbouring residues leaked between train and test | Optimistic scores | Spatial buffer from day one: 10-residue and 12 A buffers (the `train_v7_spatial.py` recipe), decided in advance, not as a repair |
| Isotonic map fitted on 272 rows compressed the estimate | "fraction normal current" over-stated mid-range current | Fit the label map on trafficking-to-current pairs (420 variants have both) and report its error bars |
| Out-of-fold predictions not stored | Could not audit stack behaviour later | Save OOF predictions for every member from the first run |
| No uncertainty or applicability flag | A grey "no signal" read as "fine" | Add per-variant uncertainty (ensemble spread) and an in-domain flag from the start |
| Licence of the label source unresolved at release time | Release delayed and wording hedged | Resolve licence in M0, before any training (section 8) |
| Audit came after release | Fixes shipped as a remediation patch | Independent audit script set (leakage, calibration, error maps) runs as a gate before release |

## 3. Labels (three tiers, never mixed silently)

- **Tier A, gold function:** automated patch-clamp current density, ~533 variants (Circulation 2024) plus the 458-SNV exon 2 set, 31 and 60 control sets, and curated manual patch-clamp literature. Used for calibration and for the locked test. Never used to fit the main model.
- **Tier B, proxy at scale:** trafficking MAVE (surface abundance), ~18.8k variants including nonsense and synonymous; keep missense only for the main fit (synonymous and nonsense used for noise estimates). Trafficking is the dominant LoF mechanism for KCNH2 but not the only one: some trafficking-normal variants have gating defects. State this limit in the card.
- **Tier C, clinical:** ClinVar P/LP vs B/LB (missense only), LOVD, population frequency. Secondary evaluation only. AlphaMissense and similar tools saw ClinVar-like labels, so Tier C comparisons are labelled circular.

Target definition: primary model predicts WT-normalised trafficking; a second small head maps it to expected peak tail current, fitted on the ~420 variants with both measurements.

## 4. Splits and leakage control

1. Build one variant table: Tier A, B, C joined on variant, with source and assay noise.
2. Cut the protein into 20-residue blocks. Assign blocks (not variants) to train / validation / locked test with a fixed seed and publish the sha256 of the assignment **before** any model sees it.
3. Locked test = Tier A variants in held-out blocks, with a buffer: drop training variants within 10 residues in sequence or 12 A in 3D (5VA2 and the AlphaFold model) of any test residue. Report how many variants this removes.
4. A variant in the locked test is excluded from training even if it also has a trafficking score (the 420 shared variants are the main case).
5. Domain-held-out check (e.g. hold out the whole PAS domain or the pore) as a harder secondary test, run once.
6. Never tune on the locked test. Never reuse it. Any later model gets a new test set (section 7).

## 5. Model design

- Start from the v7 recipe so results are comparable: frozen protein language model features (ESM-2 650M/3B, ESM-1v x5 as in v7; KCNH2 is 1,159 aa, over the ~1,022-token limit, so score in overlapping windows and average), AlphaMissense, conservation, structure (5VA2, AlphaFold; try the closed/open/inactivated models of Ngo 2024 as extra features), gnomAD, 3D-neighbour features.
- Replace the 9-member Ridge stack with a small number of models that the larger label set can support: ridge and gradient-boosted trees on the features, plus a light head on residue embeddings; keep the stack simple, 3 to 5 members. Choose by validation blocks only.
- Test whether adding the sibling-channel labels (KCNQ1, KCNE1, SCN5A) helps through a multi-task or pre-fit step. It is an ablation, run once on validation, kept only if it wins.
- Uncertainty: ensemble spread and a conformal-style interval from validation residuals. Output: score, estimated normalised trafficking, expected current band, uncertainty, in-domain flag, `in_training`.
- All inference in Rust (`engine/`), parity-checked against Python on real weights as for SCN5A. MCP server updated with the same caveats text.
- GPU budget: embeddings for ~22k variants are minutes to a few hours on a T4 and are cached; the 30 h/week Kaggle limit is not the bottleneck.

## 5b. Test-set design change (from the 2026-12-08 data search)

Because the trafficking map is public and large, the locked test can be whole held-out protein blocks of the trafficking map itself (thousands of variants, so the confidence interval is tight), with the ~533 patch-clamp variants as a second, different-assay test. This replaces the plan of using the patch-clamp set alone. Benchmarks and realistic targets are in `docs/kcnh2_benchmarks.md`: the assay ceiling is rho 0.69 between trafficking and current, so the pass bar in section 7 should be set from AlphaMissense and ESM baselines measured on training blocks in M0, not from the test.

## 6. Baselines (same variants, same test)

AlphaMissense; ESM-1v and ESM-2 heads alone; REVEL and CardioBoost where scores are available; the previously published gene-specific KCNH2 models if their predictions can be obtained (to check). The trafficking map itself, used as a predictor of current, is the "experimental ceiling" reference (rho 0.69 with patch clamp in the paper).

## 7. Pre-registration and pass/fail

Written to `specs/002-prereg.md` and hashed before training:
- Primary metric: AUROC for current <= 55% of WT (the Z = -2 threshold used by the patch-clamp group) on the locked Tier A test; secondary: Spearman with measured current.
- Pass: AUROC at least 0.05 above AlphaMissense with a paired DeLong 95% CI that excludes zero, **and** calibration slope within a preset range. The size is a proposal for Om to set; the power calculation in M0 decides the minimum test size. Rough guide: with ~530 gold variants the CI half-width should be near 0.03 instead of the ~0.08 we had with 88.
- Fail or tie is reported as such. No post-hoc cut-offs. Category edges (strong / uncertain / none) come from training-block cross-validation and are frozen before the test is opened.
- Confirmatory set: any KCNH2 functional dataset published after the freeze date is kept untouched as a second test with a new hash.

## 8. Licence and release

- Update 2026-12-08: the trafficking scores are on MaveDB (urn:mavedb:00001231-a-2, 22,824 variants) and the record states CC0 (public domain). The earlier worry was the preprint's CC-BY-NC-ND 4.0 notice. Working basis: CC0 on the deposited scores. M0 task: still email the Kroncke and Vandenberg labs to confirm they are happy with a derived model. The 533-variant patch-clamp table is not on MaveDB, so its terms are still open.
- Until the patch-clamp terms are settled, anything derived from that table gets the safer release: code under MIT, score table under a non-commercial licence, no CC BY 4.0 claim. SCN5A v7 shipped as CC BY 4.0; check that the same question was answered for its Kroncke/O'Neill inputs (open item from the remediation report).
- Model card: same structure as v7, with the evidence categories, the limits, the in-training flag and the audit folder.

## 9. Milestones

- **M0 (data, no GPU):** resolve "to check" items in the inventory; download the Circulation supplement tables, the exon 2 and control Dryad CSVs, ClinVar, LOVD; build the joined variant table; licence emails; power calculation; write and hash the prereg and split files. Exit: table and prereg committed.
- **M1 (features, Kaggle):** windowed ESM-2/ESM-1v embeddings, structure features, all cached. Exit: feature parity checks.
- **M2 (fit and validate):** train on training blocks, choose on validation blocks, store OOF. Exit: frozen model plus frozen thresholds.
- **M3 (locked test, once):** run `evaluate_run.py` on the locked test and the ClinVar secondary set; write the report whatever the result.
- **M4 (audit and Rust):** independent audit scripts, Rust parity, MCP server, annotated score table.
- **M5 (release):** Hugging Face, Kaggle, Space, GitHub; Om approves.

## 10. Risks and open questions for Om

1. Licence (section 8) may force a non-commercial release.
2. The headline data are trafficking, not current. The result is a trafficking-first model with a current estimate, and must be described that way.
3. The supplement tables may not be machine-readable or may need author contact. Fallback: the exon 2 Dryad sets and the Bayes repo tables give a few hundred labelled variants, fewer than the plan assumes.
4. The pass bar in section 7 is a proposal.
5. Optional extension after release: variant-aware hERG drug-block model using the hERG blocker datasets on Hugging Face.
