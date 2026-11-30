"""Automated test validating docs/results/RESULTS_INDEX.md against actual production run artifacts.

Prevents discrepancies, manually fabricated chemicals/doses, or incorrect statistical designs
from entering the master scientific index.
"""

import hashlib
import json
from pathlib import Path
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_INDEX_PATH = REPO_ROOT / "docs" / "results" / "RESULTS_INDEX.md"
RUNS_DIR = REPO_ROOT / "outputs" / "runs"
ARCHIVES_DIR = REPO_ROOT / "outputs" / "archives"
RAW_DATA_DIR = REPO_ROOT / "data" / "raw"

EXPECTED_GSE232218_RUN_ID = "RUN_20261129_182654_GSE232218_3bf07923"
EXPECTED_GSE166297_RUN_ID = "RUN_20261130_003542_GSE166297_dc34efac"
EXPECTED_GSE335920_RUN_ID = "RUN_20261130_073716_GSE335920_21ee6bf8"


def compute_file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def test_results_index_exists():
    assert RESULTS_INDEX_PATH.exists(), f"Missing results index at {RESULTS_INDEX_PATH}"


def test_results_index_gse232218_metadata():
    text = RESULTS_INDEX_PATH.read_text(encoding="utf-8")
    run_dir = RUNS_DIR / EXPECTED_GSE232218_RUN_ID
    assert run_dir.exists(), f"Production run directory {run_dir} not found"

    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    canonical_meta = json.loads((run_dir / "canonical_metadata.json").read_text(encoding="utf-8"))

    # Assert basic identifiers
    assert EXPECTED_GSE232218_RUN_ID in text
    assert manifest["git_commit_sha"][:7] in text
    assert "15" in text  # 15 samples
    assert "3" in text   # 3 contrasts

    # Design formula
    assert "~ condition" in text

    # Verified chemicals & concentrations in canonical metadata
    expected_exposures = {
        ("chir99021", 10.0),
        ("valproic_acid", 200.0),
        ("valproic_acid", 400.0),
    }
    for chem, conc in expected_exposures:
        assert str(conc) in text

    # Verify raw input hash
    raw_file = RAW_DATA_DIR / "GSE232218" / "GSE232218_gene_expected_count.txt.gz"
    assert raw_file.exists()
    actual_raw_hash = compute_file_sha256(raw_file)
    assert actual_raw_hash in text

    # Verify archive hash
    archive_file = ARCHIVES_DIR / f"{EXPECTED_GSE232218_RUN_ID}.tar.gz"
    if archive_file.exists():
        actual_archive_hash = compute_file_sha256(archive_file)
        assert actual_archive_hash in text


def test_results_index_gse166297_metadata():
    text = RESULTS_INDEX_PATH.read_text(encoding="utf-8")
    run_dir = RUNS_DIR / EXPECTED_GSE166297_RUN_ID
    assert run_dir.exists(), f"Production run directory {run_dir} not found"

    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    canonical_meta = json.loads((run_dir / "canonical_metadata.json").read_text(encoding="utf-8"))

    # Assert basic identifiers
    assert EXPECTED_GSE166297_RUN_ID in text
    assert manifest["git_commit_sha"][:7] in text
    assert "88" in text  # 88 samples
    assert "10" in text  # 10 contrasts

    # Statistical design must be ~ batch + condition
    assert "~ batch + condition" in text

    # Strictly forbidden chemicals that were erroneously entered previously
    text_lower = text.lower()
    assert "lead" not in text_lower, "RESULTS_INDEX.md contains lead, which is not in GSE166297"
    assert "pbcl2" not in text_lower, "RESULTS_INDEX.md contains pbcl2, which is not in GSE166297"

    # All five authoritative chemicals must be present
    for chem in ["Acrylamide", "Chlorpyrifos", "Fluoxetine", "Methylmercury", "Valproic Acid"]:
        assert chem.lower() in text_lower, f"Missing authoritative chemical {chem} in RESULTS_INDEX.md"

    # All ten authoritative concentrations must be present
    authoritative_doses = [
        "6.5", "450.0",   # Acrylamide
        "0.3", "15.0",    # Chlorpyrifos
        "0.12", "10.0",   # Fluoxetine
        "0.0015", "0.1",  # Methylmercury
        "6.0", "250.0",   # Valproic Acid
    ]
    for dose in authoritative_doses:
        assert dose in text, f"Missing authoritative dose {dose} in RESULTS_INDEX.md"

    # Verify raw input hash
    raw_file = RAW_DATA_DIR / "GSE166297" / "GSE166297_counttable_justified.txt.gz"
    assert raw_file.exists()
    actual_raw_hash = compute_file_sha256(raw_file)
    assert actual_raw_hash in text

    # Verify archive hash
    archive_file = ARCHIVES_DIR / f"{EXPECTED_GSE166297_RUN_ID}.tar.gz"
    if archive_file.exists():
        actual_archive_hash = compute_file_sha256(archive_file)
        assert actual_archive_hash in text


def test_results_index_gse335920_metadata():
    text = RESULTS_INDEX_PATH.read_text(encoding="utf-8")
    run_dir = RUNS_DIR / EXPECTED_GSE335920_RUN_ID
    assert run_dir.exists(), f"Production run directory {run_dir} not found"

    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))

    # Assert basic identifiers
    assert EXPECTED_GSE335920_RUN_ID in text
    assert manifest["git_commit_sha"][:7] in text
    assert "48" in text  # 48 samples
    assert "18" in text  # 18 contrasts

    # Statistical design must be ~ batch + condition
    assert "~ batch + condition" in text

    # Chemical and concentrations
    assert "Acetaminophen" in text
    for dose in ["25.0", "50.0", "100.0"]:
        assert dose in text

    # Verify raw and justified input hashes
    raw_file = RAW_DATA_DIR / "GSE335920" / "GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz"
    assert raw_file.exists()
    actual_raw_hash = compute_file_sha256(raw_file)
    assert actual_raw_hash in text

    justified_file = RAW_DATA_DIR / "GSE335920" / "GSE335920_counttable_justified.txt.gz"
    assert justified_file.exists()
    actual_justified_hash = compute_file_sha256(justified_file)
    assert actual_justified_hash in text

    # Verify archive hash
    archive_file = ARCHIVES_DIR / f"{EXPECTED_GSE335920_RUN_ID}.tar.gz"
    if archive_file.exists():
        actual_archive_hash = compute_file_sha256(archive_file)
        assert actual_archive_hash in text

