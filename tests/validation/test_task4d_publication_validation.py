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

    # Verify GSE129241 reference & limma-trend method
    g129 = ds_df[ds_df["dataset_id"] == "GSE129241"].iloc[0]
    assert "31155484" in str(g129["geo_pmids"])
    assert g129["analysis_method"] == "limma_trend"
    assert "limma-trend" in str(g129["methodological_differences"])

    # Verify independent comparison-level evaluation uses the 4 explicit categories
    allowed = {
        "QUANTITATIVE_REPRODUCTION",
        "QUALITATIVE_BIOLOGICAL_AGREEMENT",
        "CONFLICTING_FINDINGS",
        "UNAVAILABLE_EVIDENCE",
    }
    assert set(ds_df["dataset_rollup_outcome"].unique()) <= allowed
    assert set(cp_df["validation_outcome"].unique()) <= allowed
    assert int((cp_df["validation_outcome"] == "CONFLICTING_FINDINGS").sum()) == 0
    assert int((cp_df["validation_outcome"] == "QUALITATIVE_BIOLOGICAL_AGREEMENT").sum()) == 24
    assert int((cp_df["validation_outcome"] == "UNAVAILABLE_EVIDENCE").sum()) == 230
    # GSE252522 (scRNA-seq vs bulk) is UNAVAILABLE_EVIDENCE, not conflicting
    g252_cp = cp_df[cp_df["dataset_id"] == "GSE252522"]
    assert int((g252_cp["validation_outcome"] == "UNAVAILABLE_EVIDENCE").sum()) == 2
    # GSE129241 has 1 QUALITATIVE_BIOLOGICAL_AGREEMENT (Day 1) and 2 UNAVAILABLE_EVIDENCE (Day 21, Day 50-56)
    g129_cp = cp_df[cp_df["dataset_id"] == "GSE129241"]
    assert int((g129_cp["validation_outcome"] == "QUALITATIVE_BIOLOGICAL_AGREEMENT").sum()) == 1
    assert int((g129_cp["validation_outcome"] == "UNAVAILABLE_EVIDENCE").sum()) == 2

    # Verify the 3 Dr. Lee Milestone 1 Word documents exist and use Arial Normal 12pt / Heading 1 14pt bold
    from docx import Document
    outputs_dir = Path(__file__).resolve().parents[2] / "outputs"
    for fname in [
        "1_Dr_Lee_DNT_Chemical_Classification.docx",
        "2_Dr_Lee_Pipeline_Validation_Report.docx",
        "3_Dr_Lee_Model_Development_and_Validation_Plan.docx",
    ]:
        doc_path = outputs_dir / fname
        assert doc_path.exists(), f"Missing {doc_path}"
        doc = Document(str(doc_path))
        normal_style = doc.styles["Normal"]
        assert normal_style.font.name == "Arial"
        assert normal_style.font.size.pt == 12
        h1_style = doc.styles["Heading 1"]
        assert h1_style.font.name == "Arial"
        assert h1_style.font.size.pt == 14
        assert h1_style.font.bold is True
