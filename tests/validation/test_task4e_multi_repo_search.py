"""Regression tests for Task 4E Multi-Repository Search & Feasibility Report."""
from __future__ import annotations

from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
T4E_DIR = REPO / "docs/results/scientific_audit/task4e_multi_repo_search"


def test_task4e_registers_and_unsupported_separation() -> None:
    for fn in (
        "1_multi_repository_candidate_register.csv",
        "2_task4e_chemical_coverage_matrix.csv",
        "3_unsupported_format_archive_register.csv",
        "TASK_4E_FEASIBILITY_REPORT.md",
    ):
        p = T4E_DIR / fn
        assert p.exists() and p.stat().st_size > 0, f"Missing Task 4E file: {p}"

    cand = pd.read_csv(T4E_DIR / "1_multi_repository_candidate_register.csv")
    unsup = pd.read_csv(T4E_DIR / "3_unsupported_format_archive_register.csv")

    # GSE119291 (array/L1000) and GSE126786 (TPM-only, n=1) must be excluded/archived separately
    assert "GSE119291" in set(unsup["accession"])
    assert "GSE126786" in set(unsup["accession"])
    # E-MTAB-14543 excluded (FX-only, no WT+AsA)
    em = cand[cand["accession"] == "E-MTAB-14543"].iloc[0]
    assert em["disposition"] == "EXCLUDED"
    # Baseline 26-dataset register remains untouched at 242 accepted comparisons
    acc = pd.read_csv(REPO / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv")
    assert len(acc[acc["acceptance_decision"].isin(["ACCEPT", "ACCEPT_WITH_LIMITATIONS"])]) == 242
