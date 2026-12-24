"""Regression tests for Task 4 Modeling Cohort Preparation & Scientific Validation Strategy."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
TASK4_DIR = REPO / "docs/results/scientific_audit/task4_validation_strategy"


def test_task4_draft_partition_manifest_feasibility_and_zero_leakage() -> None:
    manifest_csv = TASK4_DIR / "draft_partition_manifest_75_25.csv"
    summary_json = TASK4_DIR / "draft_partition_summary.json"
    plan_md = TASK4_DIR / "TASK_4_VALIDATION_STRATEGY_AND_COHORT_PLAN.md"

    for p in (manifest_csv, summary_json, plan_md):
        assert p.exists() and p.stat().st_size > 0

    df = pd.read_csv(manifest_csv)
    summary = json.loads(summary_json.read_text(encoding="utf-8"))

    # Status gates: must remain draft / uninitiated
    assert summary["manifest_status"] == "DRAFT_PENDING_TEAM_APPROVAL"
    assert summary["signature_discovery_initiated"] is False
    assert summary["model_training_initiated"] is False
    assert (df["manifest_status"] == "DRAFT_PENDING_TEAM_APPROVAL").all()

    # Exact target counts: 60 binary (43P/17N) -> 45 Dev (33P/12N) + 15 Test (10P/5N)
    assert len(df) == 60
    assert summary["development_cv"]["total_chemicals"] == 45
    assert summary["development_cv"]["positive_chemicals"] == 33
    assert summary["development_cv"]["negative_chemicals"] == 12
    assert summary["test_reserved"]["total_chemicals"] == 15
    assert summary["test_reserved"]["positive_chemicals"] == 10
    assert summary["test_reserved"]["negative_chemicals"] == 5

    dev = df[df["draft_partition"] == "DEVELOPMENT_CV"]
    test = df[df["draft_partition"] == "TEST_RESERVED"]

    # Zero chemical, connectivity, or group overlap
    assert len(set(dev["canon_key"]) & set(test["canon_key"])) == 0
    assert len(set(dev["chemical_group_id"]) & set(test["chemical_group_id"])) == 0

    # Retinoic acid + Isotretinoin must share the same partition (CONN_SHGAZHPCJJPHSC)
    ret_parts = set(df[df["parent_inchikey_connectivity"] == "SHGAZHPCJJPHSC"]["draft_partition"])
    assert len(ret_parts) == 1

    # Multi-dataset chemicals must be strictly contained in one partition
    for ck in ("valproic acid", "acetaminophen", "dexamethasone", "deab (n,n-diethylaminobenzaldehyde)"):
        parts = set(df[df["canon_key"] == ck]["draft_partition"])
        assert len(parts) == 1, f"{ck} split across partitions: {parts}"

    # Verify plan explicitly prohibits full-cohort Task 2 recurrent-gene feature selection
    plan_txt = plan_md.read_text(encoding="utf-8")
    assert "Task 2 recurrent-gene" in plan_txt
    assert "MUST NOT be used" in plan_txt
