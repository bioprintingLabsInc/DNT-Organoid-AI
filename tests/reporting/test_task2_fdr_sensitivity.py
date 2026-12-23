"""Regression tests for Task 2 FDR 0.05 vs 0.01 sensitivity analysis."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
TASK2_DIR = REPO_ROOT / "docs/results/scientific_audit/task2_fdr_sensitivity"


def test_task2_inventory_and_strict_subset_invariant() -> None:
    comp_df = pd.read_csv(TASK2_DIR / "1_comparison_level_fdr_sensitivity_242.csv")
    assert len(comp_df) == 242
    assert comp_df["dataset_id"].nunique() == 26
    assert comp_df["compound_name"].nunique() == 112
    assert (comp_df["sig_001"] <= comp_df["sig_005"]).all()
    assert comp_df["is_strict_subset"].all()

    # Verify non-accepted comparisons are excluded
    reg = pd.read_csv(REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv")
    excluded_cids = set(reg[~reg["acceptance_decision"].isin(["ACCEPT", "ACCEPT_WITH_LIMITATIONS"])]["contrast_id"])
    assert len(excluded_cids) == 31
    assert set(comp_df["contrast_id"]).isdisjoint(excluded_cids)


def test_task2_gse210682_and_pathway_threshold_consistency() -> None:
    summary = json.loads((TASK2_DIR / "4_gene_overlap_and_signature_implications.json").read_text(encoding="utf-8"))
    assert summary["gse210682_verified"]["ipsc_line_a"] == {"sig_005": 10145, "sig_001": 8061}
    assert summary["gse210682_verified"]["ipsc_line_b"] == {"sig_005": 6373, "sig_001": 4227}

    pw_df = pd.read_csv(TASK2_DIR / "5_pathway_threshold_comparison.csv")
    assert len(pw_df) == 242
    assert (pw_df["go_sig_001"] <= pw_df["go_sig_005"]).all()
    assert (pw_df["kegg_sig_001"] <= pw_df["kegg_sig_005"]).all()
    assert (pw_df["go_brain_dev_001"] <= pw_df["go_brain_dev_005"]).all()
    assert (pw_df["kegg_brain_dev_001"] <= pw_df["kegg_brain_dev_005"]).all()
