"""Automated consistency checks for DNT-Organoid-AI inventory reconciliation.

Validates the three authoritative local files:
1. DNT_MASTER_INVENTORY_v21_corrected (1).xlsx
2. DNT_Metadata_Verification_Workbook.xlsx
3. DNT_v21_Correction_Report.md

Prevents reporting discrepancies, conflation of row counts with unique samples,
or premature claims of dataset readiness without local files.
"""

import gzip
import json
from pathlib import Path
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
INVENTORY_PATH = Path("C:/Users/chari/Downloads/challange/dataset/DNT_MASTER_INVENTORY_v21_corrected (1).xlsx")
VERIFICATION_PATH = Path("C:/Users/chari/Downloads/challange/dataset/DNT_Metadata_Verification_Workbook.xlsx")
REPORT_PATH = Path("C:/Users/chari/Downloads/challange/dataset/DNT_v21_Correction_Report.md")
RAW_DATA_DIR = REPO_ROOT / "data" / "raw"


def test_authoritative_files_exist():
    assert INVENTORY_PATH.exists(), f"Missing {INVENTORY_PATH}"
    assert VERIFICATION_PATH.exists(), f"Missing {VERIFICATION_PATH}"
    assert REPORT_PATH.exists(), f"Missing {REPORT_PATH}"


def test_unique_accession_counts():
    xl = pd.ExcelFile(INVENTORY_PATH)
    u_df = xl.parse("Usable_For_Training")
    nu_df = xl.parse("Not_Usable")
    by_ds = xl.parse("By_Dataset")

    u_datasets = set(u_df["Dataset ID"].dropna().unique())
    nu_datasets = set(nu_df["Dataset ID"].dropna().unique())
    all_datasets = u_datasets | nu_datasets

    assert len(u_datasets) == 35, f"Expected 35 usable datasets, got {len(u_datasets)}"
    assert len(all_datasets) == 52, f"Expected 52 unique total datasets, got {len(all_datasets)}"
    assert len(all_datasets - u_datasets) == 17, "Expected 17 excluded-only datasets"


def test_sample_counts_unique_vs_repeated_rows():
    xl = pd.ExcelFile(INVENTORY_PATH)
    u_df = xl.parse("Usable_For_Training")
    nu_df = xl.parse("Not_Usable")

    # Usable sheet: 2,165 rows representing 1,620 unique biological samples (GSMs)
    # The 545 duplicate rows arise from multiplexed/shared controls
    assert len(u_df) == 2165, f"Expected 2165 usable rows, got {len(u_df)}"
    assert u_df["Sample ID"].nunique() == 1620, f"Expected 1620 unique usable GSMs, got {u_df['Sample ID'].nunique()}"

    # Not_Usable sheet: 924 rows representing 924 unique excluded GSMs
    assert len(nu_df) == 924, f"Expected 924 excluded rows, got {len(nu_df)}"
    assert nu_df["Sample ID"].nunique() == 924, f"Expected 924 unique excluded GSMs, got {nu_df['Sample ID'].nunique()}"

    # Total unique biological samples in inventory
    total_unique_gsms = len(set(u_df["Sample ID"].dropna().unique()) | set(nu_df["Sample ID"].dropna().unique()))
    assert total_unique_gsms == 2544, f"Expected 2544 total unique GSMs, got {total_unique_gsms}"


def test_verification_workbook_reconciled_metrics():
    xl_ver = pd.ExcelFile(VERIFICATION_PATH)
    ds_audit = xl_ver.parse("Dataset_Level_Audit")
    cmp_readiness = xl_ver.parse("Comparison_Level_Readiness")
    samp_ver = xl_ver.parse("Sample_Level_Verification")
    pilot_ver = xl_ver.parse("Pilot_Phase1_Verification")

    # 28 candidate datasets with biological replication >= 2/2
    assert len(ds_audit) == 28, f"Expected 28 candidate datasets, got {len(ds_audit)}"

    # 262 single-chemical candidate comparisons meeting replication gate (N >= 2/2)
    assert len(cmp_readiness) == 262, f"Expected 262 candidate comparisons, got {len(cmp_readiness)}"

    # 985 unique candidate GSMs supporting the 262 replicated comparisons
    assert len(samp_ver) == 985, f"Expected 985 verified candidate GSMs, got {len(samp_ver)}"
    assert samp_ver["GSM"].nunique() == 985

    # 31 Phase 1 pilot comparisons across GSE232218 (3), GSE166297 (10), GSE335920 (18)
    assert len(pilot_ver) == 31, f"Expected 31 pilot comparisons, got {len(pilot_ver)}"
    assert (pilot_ver["GSE"] == "GSE232218").sum() == 3
    assert (pilot_ver["GSE"] == "GSE166297").sum() == 10
    assert (pilot_ver["GSE"] == "GSE335920").sum() == 18


def test_gse335920_bijective_mapping():
    xl_ver = pd.ExcelFile(VERIFICATION_PATH)
    samp_ver = xl_ver.parse("Sample_Level_Verification")
    gse335_samples = samp_ver[samp_ver["GSE"] == "GSE335987"]  # Listed under SuperSeries accession
    assert len(gse335_samples) == 48, f"Expected 48 verified GSMs for GSE335920, got {len(gse335_samples)}"

    raw_path = RAW_DATA_DIR / "GSE335920" / "GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz"
    assert raw_path.exists(), f"Missing GSE335920 raw file at {raw_path}"

    with gzip.open(raw_path, "rt") as f:
        cols = pd.read_csv(f, nrows=1).columns[1:].tolist()
    assert len(cols) == 48, f"Expected 48 sample columns in raw matrix, got {len(cols)}"

    # Check bijective mapping
    def title_to_col(title: str) -> str:
        parts = title.replace("Cortical_organoid_", "").split("_")
        prefix = parts[0].replace("Treated", "")
        rep = parts[1] if len(parts) > 1 else "rep1"
        return f"{prefix}_2" if rep == "rep2" else prefix

    mapped_cols = {title_to_col(t) for t in gse335_samples["Sample_Title"]}
    assert mapped_cols == set(cols), f"Mismatch between mapped columns and matrix headers: {set(cols) ^ mapped_cols}"


def test_distinction_actual_preflight_vs_inferred_eligibility():
    local_datasets = {p.name for p in RAW_DATA_DIR.iterdir() if p.is_dir() and any(p.glob("*"))}
    # Pilot and batch candidate datasets have local raw files
    assert {"GSE232218", "GSE166297", "GSE335920"}.issubset(local_datasets)

    # GSE232218 and GSE166297 are completed production runs
    # GSE335920 is BLOCKED until alias table and concentration reconciliation
    # All other 32 usable datasets are INPUT NOT AVAILABLE
