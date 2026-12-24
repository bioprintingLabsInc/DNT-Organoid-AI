"""Regression tests for Task 4B Cross-Study Validation Assessment."""
from __future__ import annotations

from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
TASK4_DIR = REPO / "docs/results/scientific_audit/task4_validation_strategy"


def test_task4b_inventory_and_repeated_chemicals_reconcile() -> None:
    ds_csv = TASK4_DIR / "1_dataset_by_dataset_112_chemical_inventory.csv"
    rep_csv = TASK4_DIR / "2_repeated_chemicals_and_study_families.csv"
    md_path = TASK4_DIR / "TASK_4B_CROSS_STUDY_VALIDATION_ASSESSMENT.md"

    for p in (ds_csv, rep_csv, md_path):
        assert p.exists() and p.stat().st_size > 0

    ds_df = pd.read_csv(ds_csv)
    rep_df = pd.read_csv(rep_csv)

    assert len(ds_df) == 26
    assert int(ds_df["total_comparisons"].sum()) == 242
    # GSE63935 holds 16 of 17 binary negative chemicals
    g63 = ds_df[ds_df["dataset_id"] == "GSE63935"].iloc[0]
    assert int(g63["negative_chems"]) == 16

    # 6 repeated chemicals total; 3 across independent study families
    assert len(rep_df) == 6
    assert int(rep_df["cross_study_reproducibility_eligible"].sum()) == 3
    # DEAB and Montelukast share dependent study family FAM_DEAB_MONTELUKAST_ORGANOID
    deab_row = rep_df[rep_df["canon_key"].str.startswith("deab")].iloc[0]
    assert bool(deab_row["cross_study_reproducibility_eligible"]) is False
