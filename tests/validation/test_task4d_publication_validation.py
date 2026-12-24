"""Regression tests for Task 4D Evidence-Based Publication Validation (28 datasets, 254 comparisons)."""
from __future__ import annotations

from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "docs/results/scientific_audit/task4f_evidence_hierarchy"


def test_task4d_28_datasets_254_comparisons_and_corrected_gse129241() -> None:
    ds_csv = OUT_DIR / "3_task4d_28_dataset_publication_validation.csv"
    cp_csv = OUT_DIR / "4_task4d_254_comparison_evidence_register.csv"
    md_path = OUT_DIR / "TASK_4D_PUBLICATION_VALIDATION_REPORT.md"
    xlsx_path = REPO / "outputs/Task_4D_254_Comparison_Publication_Validation.xlsx"

    for p in (ds_csv, cp_csv, md_path, xlsx_path):
        assert p.exists() and p.stat().st_size > 0

    ds_df = pd.read_csv(ds_csv)
    cp_df = pd.read_csv(cp_csv)

    assert len(ds_df) == 28
    assert len(cp_df) == 254
    assert int(ds_df["comparisons"].sum()) == 254

    # Verify GSE129241 reference was corrected from Krug et al. to Chanda 2019 (PMID:31155484)
    g129 = ds_df[ds_df["dataset_id"] == "GSE129241"].iloc[0]
    assert "31155484" in str(g129["geo_pmids"])
    assert "MARCKSL1" in str(g129["observed_marker_checks"])

    # Verify outcomes are strictly from allowed taxonomy
    allowed = {"CONCORDANT", "PARTIALLY_CONCORDANT", "DISCORDANT", "NOT_ASSESSABLE"}
    assert set(ds_df["validation_outcome"].unique()) <= allowed
    assert set(cp_df["validation_outcome"].unique()) <= allowed
