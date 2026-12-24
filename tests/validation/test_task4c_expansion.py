"""Regression tests for Task 4C DNT-Negative Expansion & Cross-Study Validation."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
T4C_DIR = REPO / "docs/results/scientific_audit/task4c_negative_expansion"


def test_task4c_deliverables_and_reconciliation() -> None:
    req_files = [
        "1_dataset_discovery_and_eligibility_register.csv",
        "2_task4c_chemical_evidence_and_reassessment_register.csv",
        "3_expanded_dataset_by_dataset_inventory.csv",
        "4_candidate_exclusion_register.csv",
        "5_task4c_feasibility_totals.json",
        "TASK_4C_SUMMARY_FOR_DR_LEE_AND_PRANAV.md",
    ]
    for f in req_files:
        p = T4C_DIR / f
        assert p.exists() and p.stat().st_size > 0, f"Missing Task 4C file: {p}"

    exp_ds = pd.read_csv(T4C_DIR / "3_expanded_dataset_by_dataset_inventory.csv")
    totals = json.loads((T4C_DIR / "5_task4c_feasibility_totals.json").read_text(encoding="utf-8"))
    reassess = pd.read_csv(T4C_DIR / "2_task4c_chemical_evidence_and_reassessment_register.csv")

    assert len(exp_ds) == 28
    assert int(exp_ds["total_comparisons"].sum()) == 254
    assert totals["expanded_totals"]["total_accepted_datasets"] == 28
    assert totals["expanded_totals"]["total_comparisons"] == 254
    assert totals["expanded_totals"]["total_unique_chemicals"] == 113

    # Verify CHIR99021, Acetaminophen, Aspirin, Sorbitol, Metformin, and 6 Task3B preserved
    names = set(reassess["chemical_name"])
    for expected in ("Metformin", "CHIR99021", "Acetaminophen", "Aspirin", "Sorbitol", "Glycerol", "GBR 12909"):
        assert expected in names
