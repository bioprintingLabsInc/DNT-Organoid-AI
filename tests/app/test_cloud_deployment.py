"""Tests for Streamlit Community Cloud deployment compatibility, auth, and memory safety."""

import json
import os
from pathlib import Path

import pytest

from src.app.cloud_data import load_cloud_governance_bundle
from src.collaboration.auth import AuthenticationManager, hash_password


def test_cloud_governance_bundle_accuracy_links_and_memory() -> None:
    """Verify lightweight cloud bundle loads accurately without local Windows paths or bulk archives."""
    bundle = load_cloud_governance_bundle()
    assert bundle["is_available"] is True
    assert bundle["workbook_bytes"] is not None
    assert len(bundle["workbook_bytes"]) < 2 * 1024 * 1024  # < 2 MB

    kpis = bundle["kpis"]
    assert kpis["total_v21_datasets"] == 52
    assert kpis["total_comparisons_rows"] == 272
    assert kpis["total_chemicals"] == 131
    assert kpis["total_gsm_rows"] == 3089
    assert kpis["validation_requirements"] == 19
    assert kpis["gse210682_pending"] is True

    # Verify GSE222509 remains CORRECTION_REQUIRED and GSE63935 has 2 NEEDS_REVIEW
    comps = bundle["comparisons"]
    assert comps[comps["dataset_id"] == "GSE222509"]["acceptance_decision"].iloc[0] == "CORRECTION_REQUIRED"
    assert int((comps["acceptance_decision"] == "NEEDS_REVIEW").sum()) == 2

    # Verify 100% HTTPS Google Drive links and zero file:///G:/ or C:\ paths in Processed Scientific Results
    proc = bundle["processed_results"]
    link_cols = [
        "geo_url",
        "stage7b_differential_expression_link",
        "stage8a_registry_link",
        "stage8c_go_kegg_link",
        "stage8d_evidence_link",
        "gdrive_folder_url",
    ]
    for col in link_cols:
        vals = proc[col].dropna().astype(str)
        assert not vals.str.contains("file:///G:/", regex=False).any(), f"Found file:///G:/ in {col}"
        assert not vals.str.contains(r"C:\\", regex=True).any(), f"Found C:\\ in {col}"

    https_drive_count = sum(
        int(proc[col].dropna().astype(str).str.startswith("https://drive.google.com/").sum())
        for col in link_cols
    )
    assert https_drive_count == 1356


def test_cloud_auth_manager_from_env_mapping(tmp_path: Path, monkeypatch) -> None:
    """Verify PBKDF2-HMAC-SHA256 team accounts load from DNT_AUTH_USERS_JSON for cloud deployment."""
    p_hash, salt = hash_password("SecureLabPass123!")
    mapping = {
        "dr_lee": {"role": "reviewer", "email": "lee@lab.org", "password_hash": p_hash, "salt": salt},
        "dr_pranav": {"role": "reviewer", "email": "pranav@lab.org", "password_hash": p_hash, "salt": salt},
    }
    monkeypatch.setenv("DNT_AUTH_USERS_JSON", json.dumps(mapping))
    mgr = AuthenticationManager(storage_path=tmp_path / "nonexistent_users.json")

    assert mgr.authenticate("dr_lee", "SecureLabPass123!") is not None
    assert mgr.authenticate("dr_pranav", "SecureLabPass123!") is not None
    assert mgr.authenticate("dr_lee", "WrongPassword") is None


def test_requirements_txt_includes_cloud_dependencies() -> None:
    """Verify requirements.txt contains all packages imported at top level by app.py."""
    reqs = Path("requirements.txt").read_text(encoding="utf-8").lower()
    for pkg in ("streamlit", "pandas", "numpy", "plotly", "openpyxl", "pyyaml"):
        assert pkg in reqs
