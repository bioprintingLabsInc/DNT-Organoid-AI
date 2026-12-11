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


def test_isolated_gdrive_operation_without_local_runs(tmp_path: Path) -> None:
    """Verify pipeline retrieval & dashboard/workbook operate from Google Drive without local runs."""
    import json
    from src.app.dashboard_data import load_governed_active_runs
    from src.reporting.excel_export import build_consolidated_review_workbook_data

    gdrive_root = Path(r"G:\My Drive\DNT_Organoid_AI")
    if not gdrive_root.exists():
        pytest.skip("G:\\My Drive\\DNT_Organoid_AI not mounted")

    # Simulate an isolated workspace with an EMPTY local runs directory
    empty_runs = tmp_path / "empty_outputs_runs"
    empty_runs.mkdir(parents=True)

    # 1. Verify GoogleDriveStorageManager retrieves active GSE222509 Stage 7B & 8A from Google Drive
    manifest = json.loads(Path("docs/results/scientific_audit/evidence/gdrive_migration_manifest.json").read_text(encoding="utf-8"))
    rec_7b = next(r for r in manifest["files"] if r["dataset_id"] == "GSE222509" and r["stage_folder"] == "stage7b_differential_expression" and "deseq2_results.csv" in r["remote_path"])
    mgr = GoogleDriveStorageManager(gdrive_root=gdrive_root, local_temp_root=tmp_path / "compute_cache")
    df_7b = mgr.read_dataframe(rec_7b["remote_path"], expected_source_sha256=rec_7b["source_sha256"], nrows=25)
    assert len(df_7b) == 25
    assert "log2_fold_change" in df_7b.columns

    # 2. Verify dashboard & consolidated workbook operate with empty local runs_dir
    gov = load_governed_active_runs(base_output_dir=empty_runs)
    assert gov["governed_run_ids"]["GSE222509"] == "RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d"

    inv_p = Path(r"C:\Users\chari\Downloads\challange\dataset\DNT_MASTER_INVENTORY_v21_corrected (1).xlsx")
    if inv_p.exists():
        dfs = build_consolidated_review_workbook_data(inventory_path=inv_p, runs_dir=empty_runs)
        assert len(dfs["Processed Scientific Results"]) == 272
        gse222_row = dfs["Processed Scientific Results"][dfs["Processed Scientific Results"]["dataset_id"] == "GSE222509"].iloc[0]
        assert gse222_row["availability_scope"] in ("GDRIVE_CLOUD_VERIFIED", "GDRIVE_VERIFIED")


def test_audit_gdrive_cloud_unlimited_pagination_over_20_items(tmp_path: Path, monkeypatch) -> None:
    """Regression test: audit_gdrive_cloud must pass --max 0 and handle >20 items per folder."""
    import json
    from scripts.storage import audit_gdrive_cloud as mod

    assert "--max" in mod.build_ls_args("FOLDER_X")
    assert "0" in mod.build_ls_args("FOLDER_X")

    fake_items = [
        {"id": f"id_{i:02d}", "name": f"file_{i:02d}.csv.gz", "mimeType": "application/gzip", "size": "1024", "modifiedTime": "2026-12-10T00:00:00Z"}
        for i in range(35)
    ]

    def _fake_run(args: list[str], **_kwargs):
        if args[0] == "permissions":
            return [{"emailAddress": "owner@example.com", "role": "owner", "type": "user"}]
        assert args == ["ls", mod.ROOT_FOLDER_ID, "--max", "0"]
        return fake_items

    out_json = tmp_path / "cloud_inv.json"
    monkeypatch.setattr(mod, "OUT_JSON", out_json)
    monkeypatch.setattr(mod, "_run_gdrive_json", _fake_run)
    monkeypatch.setattr(mod.sys, "argv", ["audit_gdrive_cloud.py", "--fresh"])
    mod.main()

    saved = json.loads(out_json.read_text(encoding="utf-8"))
    assert len(saved["files"]) == 35
