"""MCP server: KCNH2 (hERG) trafficking-loss scores for Claude (research use only).

Scores any KCNH2 missense variant live with the Rust engine (`kcnh2-engine`) and the exported frozen model bundle. Run:
  KCNH2_ENGINE=engine/target/release/kcnh2-engine KCNH2_BUNDLE=release/kcnh2_bundle.json python mcp_server/kcnh2_server.py
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
from pathlib import Path

try:  # mcp 2.x renamed FastMCP
    from mcp.server.mcpserver import MCPServer as FastMCP
except ImportError:
    from mcp.server.fastmcp import FastMCP

ROOT = Path(__file__).resolve().parents[1]
ENGINE = Path(os.environ.get("KCNH2_ENGINE", ROOT / "engine/target/release/kcnh2-engine"))
BUNDLE = Path(os.environ.get("KCNH2_BUNDLE", ROOT / "release/kcnh2_bundle.json"))
TABLE = Path(os.environ.get("KCNH2_TABLE", ROOT / "release/kcnh2_scores.csv"))
MAX_VARIANTS = 200

CAVEATS = (
    "Research prediction only. Not a clinical interpretation, not a diagnosis, and not evidence for classifying a variant as "
    "pathogenic or benign. p_abnormal_trafficking is the model's estimate that a KCNH2 (hERG, UniProt Q12809) missense variant "
    "has abnormal protein trafficking (below 58% of wild type) in the O'Neill 2024 cell assay; it is not the probability of "
    "disease. On the one-shot locked test (4,394 variants, 12 residue blocks) the model reached AUROC 0.828 versus 0.792 for "
    "AlphaMissense (difference +0.036, block-bootstrap 95% CI +0.002 to +0.080): a modest ranking improvement on this assay, "
    "not shown for clinical disease. Calibration did NOT fully pass the pre-registered bar (slope 1.16, bar 0.85-1.15; "
    "ECE 0.022 and Brier 0.100 did pass). In protein regions the model never saw (a held-out PAS-domain check) the ranking "
    "held up (AUROC 0.90) but the probabilities were badly calibrated, so treat probabilities there as rankings only. "
    "Variants with in_training=true were used to fit the model, so their scores are in-sample."
)

CATEGORY_TEXT = {
    "abnormal_strong": "Strongest abnormal-trafficking signal (p >= 0.90). On the locked test 96% of the 82 variants in this band were abnormal.",
    "abnormal_moderate": "Moderate abnormal-trafficking signal (0.70-0.90). On the locked test 83% of 126 variants were abnormal.",
    "abnormal_supporting": "Supporting abnormal-trafficking signal (0.50-0.70). On the locked test 63% of 130 variants were abnormal.",
    "indeterminate": "Indeterminate (0.30-0.50). On the locked test 48% of 266 variants were abnormal; the score cannot separate them.",
    "normal_supporting": "Supporting normal-trafficking signal (0.15-0.30). On the locked test 24% of 675 variants were still abnormal.",
    "normal_strong": "Strongest normal-trafficking signal (p < 0.15). On the locked test 7% of 3,115 variants were still abnormal. "
                     "This is not evidence the variant is harmless: trafficking is only one way hERG can fail.",
}

mcp = FastMCP("kcnh2-variant-scores")
_annot: dict[tuple[int, str], dict] | None = None


def _annotations() -> dict[tuple[int, str], dict]:
    """in_training / split / measured trafficking value from the release table (optional; missing table is not fatal)."""
    global _annot
    if _annot is None:
        _annot = {}
        if TABLE.exists():
            for r in csv.DictReader(TABLE.open()):
                _annot[(int(r["pos"]), r["alt"])] = r
    return _annot


def _engine(args: list[str]) -> list[dict]:
    out = subprocess.run([str(ENGINE), args[0], "--bundle", str(BUNDLE), *args[1:]], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(out.stderr.strip()[-300:] or "engine failed")
    return json.loads(out.stdout)


def _decorate(r: dict) -> dict:
    if "error" in r:
        return r
    r["interpretation"] = CATEGORY_TEXT[r["evidence_category"]]
    r["research_use_only"] = True
    v = r["variant"]
    a = _annotations().get((int(v[1:-1]), v[-1]))
    if a:
        r["in_training"] = a["in_training"] == "1"
        r["split"] = a["split"]
        if a.get("measured_trafficking_pct_wt"):
            r["measured_trafficking_pct_wt"] = float(a["measured_trafficking_pct_wt"])
        if r["in_training"]:
            r["note"] = "This variant (or its neighbourhood) was used to train the model; its score is in-sample and optimistic."
    return r


@mcp.tool()
def score_kcnh2_variants(variants: list[str]) -> dict:
    """Score KCNH2 (hERG, Kv11.1, UniProt Q12809) missense variants for abnormal protein trafficking.

    variants: e.g. ["R56Q", "p.Arg56Gln", "KCNH2:p.R56Q"]; positions use UniProt Q12809 numbering (1-1159). Returns, per variant,
    p_abnormal_trafficking (probability-like, see caveats), an ACMG-style evidence_category, whether the variant was in the
    training data, and the measured assay value when one exists. Invalid variants (stop, synonymous, wrong reference residue)
    get their own error entry and do not stop the others. Research use only, not a clinical interpretation."""
    clean = [v.strip() for v in variants if isinstance(v, str)]
    if not clean or len(clean) > MAX_VARIANTS or any(("," in v) or not v for v in clean):
        return {"error": f"give between 1 and {MAX_VARIANTS} variants, each non-empty and without commas", "caveats": CAVEATS}
    try:
        rows = _engine(["score", "--variants", ",".join(clean)])
    except RuntimeError as e:
        return {"error": str(e), "caveats": CAVEATS}
    return {"results": [_decorate(r) for r in rows], "caveats": CAVEATS}


@mcp.tool()
def scan_kcnh2_position(position: int) -> dict:
    """Score all 19 possible missense substitutions at one KCNH2 residue (UniProt Q12809 numbering, 1-1159)."""
    if not isinstance(position, int) or not 1 <= position <= 1159:
        return {"error": "position must be an integer from 1 to 1159", "caveats": CAVEATS}
    try:
        rows = _engine(["position", "--pos", str(position)])
    except RuntimeError as e:
        return {"error": str(e), "caveats": CAVEATS}
    return {"position": position, "results": [_decorate(r) for r in rows], "caveats": CAVEATS}


@mcp.tool()
def kcnh2_model_info() -> dict:
    """What this model is, how it was validated, how to read its outputs, and its limits."""
    return {"model": "kcnh2_lof_v3: stack of gradient-boosted trees, regularised logistic regression and a boosted regressor "
                     "over 63 label-free features (seven ESM masked-marginal scores, amino-acid and 3D-neighbourhood features); "
                     "AlphaMissense is a baseline only, not an input.",
            "label": "O'Neill 2024 hERG trafficking assay (MaveDB urn:mavedb:00001231-a-2); abnormal = below 58% of wild type",
            "coverage": "all 22,021 possible KCNH2 missense variants",
            "validation": {"test_variants": 4394, "blocks": 12, "auroc_model": 0.8284, "auroc_alphamissense": 0.7925,
                           "difference": 0.0359, "difference_ci95_block_bootstrap": [0.0020, 0.0796], "verdict": "win (pre-registered)",
                           "calibration": {"slope": 1.161, "slope_bar": [0.85, 1.15], "ece": 0.0218, "brier": 0.1003,
                                           "brier_alphamissense_recalibrated": 0.1397, "passed": False}},
            "evidence_categories": CATEGORY_TEXT, "caveats": CAVEATS}


if __name__ == "__main__":
    mcp.run()
