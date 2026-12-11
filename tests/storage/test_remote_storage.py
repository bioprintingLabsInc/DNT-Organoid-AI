"""Tests for Google Drive persistent storage and local temporary compute caching."""

from pathlib import Path
import pandas as pd
import pytest

from src.pipeline.remote_storage import GoogleDriveStorageManager, compute_sha256


def test_gdrive_lossless_compression_staging_and_checksum_verification(tmp_path: Path) -> None:
    """Verify lossless .csv.gz archival, dual SHA-256 verification, and local temp retrieval."""
    gdrive_root = tmp_path / "gdrive" / "DNT_Organoid_AI"
    gdrive_root.parent.mkdir(parents=True)
    local_tmp = tmp_path / "local_temp"
    mgr = GoogleDriveStorageManager(gdrive_root=gdrive_root, local_temp_root=local_tmp)
    assert mgr.is_available()
    mgr.ensure_structure()

    # Create a >64 KB CSV so lossless gzip is triggered
    src_csv = tmp_path / "deseq2_results.csv"
    df_orig = pd.DataFrame({
        "gene_id": [f"ENSG{i:011d}" for i in range(2500)],
        "log2_fold_change": [0.1 * (i % 7 - 3) for i in range(2500)],
        "adjusted_p_value_bh": [0.001 * ((i % 50) + 1) for i in range(2500)],
    })
    df_orig.to_csv(src_csv, index=False)
    orig_sha = compute_sha256(src_csv)

    rec = mgr.copy_with_lossless_compression(
        local_file=src_csv,
        remote_dir=gdrive_root / "active" / "GSE_TEST" / "stage7b_differential_expression",
        tier="active",
        dataset_id="GSE_TEST",
        stage_folder="stage7b_differential_expression",
    )
    assert rec.compression == "gzip"
    assert rec.remote_path.endswith("deseq2_results.csv.gz")
    assert rec.source_sha256 == orig_sha
    assert rec.remote_bytes < rec.source_bytes

    # Retrieve via local temp cache and verify exact DataFrame & SHA-256 parity
    staged_path = mgr.stage_to_local_temp(
        rec.remote_path,
        expected_source_sha256=rec.source_sha256,
        expected_remote_sha256=rec.remote_sha256,
    )
    assert staged_path.exists()
    assert compute_sha256(staged_path) == orig_sha

    df_loaded = mgr.read_dataframe(rec.remote_path, expected_source_sha256=rec.source_sha256)
    pd.testing.assert_frame_equal(df_orig, df_loaded)

    # Tamper check: wrong expected checksum must raise ValueError
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        mgr.stage_to_local_temp(rec.remote_path, expected_remote_sha256="0" * 64)
