"""Lightweight, cloud-safe data loader for Streamlit Community Cloud.

Reads only repository-tracked audit artifacts and the 8-sheet consolidated
master Excel workbook (< 1 MB) without loading the 19.92 GiB Google Drive archive
or depending on local Windows C:\\ or G:\\ paths.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_WORKBOOK_PATH = REPO_ROOT / "outputs" / "DNT_Master_Consolidated_Review_Workbook.xlsx"
DEFAULT_ACCEPTANCE_REGISTER = REPO_ROOT / "docs" / "results" / "scientific_audit" / "FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
DEFAULT_VALIDATION_REGISTER = REPO_ROOT / "docs" / "results" / "scientific_audit" / "MASTER_SCIENTIFIC_VALIDATION_REGISTER.csv"
DEFAULT_TXIMPORT_REPORT = REPO_ROOT / "docs" / "results" / "scientific_audit" / "GSE222509_TXIMPORT_SCIENTIFIC_CORRECTION_REPORT.md"
DEFAULT_VALIDATION_PACKAGE = REPO_ROOT / "docs" / "results" / "scientific_audit" / "MASTER_SCIENTIFIC_VALIDATION_PACKAGE.md"


def load_consolidated_workbook_sheets(
    workbook_path: str | Path = DEFAULT_WORKBOOK_PATH,
) -> dict[str, pd.DataFrame]:
    """Load all sheets of the consolidated master Excel workbook into DataFrames."""
    p = Path(workbook_path)
    if not p.exists():
        return {}
    xl = pd.ExcelFile(p, engine="openpyxl")
    return {name: xl.parse(name) for name in xl.sheet_names}


def load_consolidated_workbook_bytes(
    workbook_path: str | Path = DEFAULT_WORKBOOK_PATH,
) -> bytes | None:
    """Return raw bytes of the consolidated master Excel workbook for download."""
    p = Path(workbook_path)
    return p.read_bytes() if p.exists() else None


def load_cloud_governance_bundle(
    workbook_path: str | Path = DEFAULT_WORKBOOK_PATH,
) -> dict[str, Any]:
    """Load lightweight cloud-ready governance tables, reports, and KPIs."""
    sheets = load_consolidated_workbook_sheets(workbook_path)
    wb_bytes = load_consolidated_workbook_bytes(workbook_path)

    comps = sheets.get("Treatment-Control Comparisons", pd.DataFrame())
    proc = sheets.get("Processed Scientific Results", pd.DataFrame())
    datasets = sheets.get("Dataset Overview", pd.DataFrame())
    chems = sheets.get("Chemical & DNT Labels", pd.DataFrame())
    gsm = sheets.get("GSM Metadata", pd.DataFrame())
    val = sheets.get("Scientific Validation", pd.DataFrame())
    exec_sum = sheets.get("Executive Summary", pd.DataFrame())
    hist = sheets.get("Processing History & Superseded", pd.DataFrame())

    tx_report = DEFAULT_TXIMPORT_REPORT.read_text(encoding="utf-8") if DEFAULT_TXIMPORT_REPORT.exists() else ""
    val_pkg = DEFAULT_VALIDATION_PACKAGE.read_text(encoding="utf-8") if DEFAULT_VALIDATION_PACKAGE.exists() else ""

    pending_gse210682 = False
    if not comps.empty and "dataset_id" in comps.columns and "acceptance_decision" in comps.columns:
        pending_gse210682 = bool(
            ((comps["dataset_id"] == "GSE210682") & (comps["acceptance_decision"] == "PENDING")).any()
        )

    return {
        "is_available": bool(sheets),
        "workbook_bytes": wb_bytes,
        "sheets": sheets,
        "executive_summary": exec_sum,
        "datasets": datasets,
        "comparisons": comps,
        "processed_results": proc,
        "chemicals": chems,
        "gsm_metadata": gsm,
        "validation_register": val,
        "processing_history": hist,
        "gse222509_tximport_report_md": tx_report,
        "master_validation_package_md": val_pkg,
        "kpis": {
            "total_v21_datasets": int(len(datasets)),
            "total_comparisons_rows": int(len(comps)),
            "total_chemicals": int(len(chems)),
            "total_gsm_rows": int(len(gsm)),
            "validation_requirements": int(len(val)),
            "gse210682_pending": pending_gse210682,
        },
    }
