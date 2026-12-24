"""Regression tests for Task 4F Evidence-Hierarchy Reassessment (113 chemicals)."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
T4F_DIR = REPO / "docs/results/scientific_audit/task4f_evidence_hierarchy"


def test_task4f_113_chemicals_hierarchy_and_totals() -> None:
    reg_csv = T4F_DIR / "1_task4f_113_chemical_reassessment_register.csv"
    tot_json = T4F_DIR / "2_task4f_totals_and_comparison_counts.json"
    rep_md = T4F_DIR / "TASK_4F_EVIDENCE_HIERARCHY_REPORT.md"

    for p in (reg_csv, tot_json, rep_md):
        assert p.exists() and p.stat().st_size > 0

    df = pd.read_csv(reg_csv)
    totals = json.loads(tot_json.read_text(encoding="utf-8"))

    assert len(df) == 113
    assert int(df["active_comparisons"].sum()) == 254
    assert totals["baseline_preserved"] == {"datasets": 26, "comparisons": 242, "unique_chemicals": 112, "unique_gsms": 756}
    assert totals["expanded_candidate_totals"] == {"datasets": 28, "comparisons": 254, "unique_chemicals": 113, "unique_gsms": 832}
    assert totals["approval_status"] == "PENDING_TEAM_APPROVAL"
    assert (df["approval_status"] == "PENDING_TEAM_APPROVAL").all()
    assert totals["task4f_proposed_chemical_counts"] == {
        "POSITIVE": 43, "NEGATIVE": 20, "AMBIGUOUS": 25, "UNLABELED": 25
    }
    assert (T4F_DIR / "3_task4d_28_dataset_publication_validation.csv").exists()
    assert (T4F_DIR / "TASK_4D_PUBLICATION_VALIDATION_REPORT.md").exists()
    assert (T4F_DIR / "TASK_4F_VALIDATION_FEASIBILITY_AND_ALLOCATIONS.md").exists()
    assert (REPO / "outputs/Task_4F_113_Chemical_DNT_Evidence_Audit.xlsx").exists()
    docx_p = REPO / "outputs/Task_4F_Dr_Lee_Chemical_Classification_Lists.docx"
    assert docx_p.exists()
    from docx import Document
    doc = Document(docx_p)
    assert len(doc.tables) == 4
    for tbl in doc.tables:
        assert [c.text for c in tbl.rows[0].cells] == ["Chemical Name", "Scientific Evidence with References"]

    by_ck = df.set_index("canon_key")
    # Tier 1/2 negatives retained/restored with conflict notes preserved separately
    for ck in ("acetaminophen", "aspirin", "amoxicillin", "glyphosate", "sorbitol", "glycerol", "glucosamine", "metformin"):
        assert by_ck.loc[ck, "task4f_proposed_classification"] == "NEGATIVE"
        assert by_ck.loc[ck, "evidence_tier"] in ("TIER1_REGULATORY", "TIER2_BENCHMARK")
    assert len(str(by_ck.loc["acetaminophen", "conflicting_literature_note"])) > 20
    assert len(str(by_ck.loc["aspirin", "conflicting_literature_note"])) > 20
    assert by_ck.loc["chir99021", "task4f_proposed_classification"] == "AMBIGUOUS"
