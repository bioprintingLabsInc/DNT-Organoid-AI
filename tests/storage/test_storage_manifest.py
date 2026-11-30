"""Unit tests for cryptographic storage manifests, verification, and packaging."""

from __future__ import annotations

import json
from pathlib import Path
import unittest

import pytest

from src.storage.manifest import (
    generate_run_checksum_manifest,
    package_run_archive,
    sha256_file,
    unpack_and_verify_archive,
    verify_run_checksum_manifest,
)


class StorageManifestTests(unittest.TestCase):
    """Verifies SHA-256 generation, verification, tampering detection, and tar packaging."""

    def setUp(self):
        self.tmp_dir = Path("outputs/test_scratch/test_storage")
        self.tmp_dir.mkdir(parents=True, exist_ok=True)

        self.mock_run_dir = self.tmp_dir / "RUN_20261130_MOCK_TEST_12345678"
        self.mock_run_dir.mkdir(parents=True, exist_ok=True)

        # Write mock artifacts
        (self.mock_run_dir / "deseq2_results.csv").write_text("gene,log2FoldChange,padj\nENSG1,2.0,0.01\n", encoding="utf-8")
        (self.mock_run_dir / "gsea_results.csv").write_text("pathway,NES,padj\nGO:0007399,1.8,0.02\n", encoding="utf-8")
        manifest_data = {
            "run_id": "RUN_20261130_MOCK_TEST_12345678",
            "dataset_id": "GSE_TEST",
            "git_commit_sha": "abc123def456",
            "overall_status": "PASSED",
        }
        (self.mock_run_dir / "run_manifest.json").write_text(json.dumps(manifest_data), encoding="utf-8")

    def test_generate_and_verify_checksum_manifest(self):
        """Manifest generation must record all files and pass verification."""
        manifest_path, catalog_path = generate_run_checksum_manifest(self.mock_run_dir)
        assert manifest_path.exists()
        assert catalog_path.exists()

        is_valid, errors = verify_run_checksum_manifest(self.mock_run_dir)
        assert is_valid is True
        assert len(errors) == 0

        # Check catalog content
        with open(catalog_path, "r", encoding="utf-8") as f:
            catalog = json.load(f)
        assert catalog["run_id"] == "RUN_20261130_MOCK_TEST_12345678"
        assert catalog["total_artifacts"] == 3

    def test_verification_detects_tampering(self):
        """Modifying any artifact file after manifest generation must trigger verification failure."""
        manifest_path, _ = generate_run_checksum_manifest(self.mock_run_dir)

        # Tamper with an artifact
        (self.mock_run_dir / "deseq2_results.csv").write_text("CORRUPTED_DATA_INJECTED\n", encoding="utf-8")

        is_valid, errors = verify_run_checksum_manifest(self.mock_run_dir)
        assert is_valid is False
        assert len(errors) == 1
        assert "Checksum mismatch" in errors[0]

    def test_verification_detects_missing_file(self):
        """Deleting an artifact after manifest generation must trigger verification failure."""
        manifest_path, _ = generate_run_checksum_manifest(self.mock_run_dir)

        # Delete an artifact
        (self.mock_run_dir / "gsea_results.csv").unlink()

        is_valid, errors = verify_run_checksum_manifest(self.mock_run_dir)
        assert is_valid is False
        assert any("Missing file" in e for e in errors)

    def test_archive_packaging_and_unpack_verification(self):
        """Packaging run into tar.gz and unpacking on a destination dir must verify cryptographically."""
        archive_path = self.tmp_dir / "archives" / "mock_run.tar.gz"
        package_run_archive(self.mock_run_dir, archive_path)
        assert archive_path.exists()
        assert archive_path.stat().st_size > 0

        extract_dir = self.tmp_dir / "extracted_destination"
        is_valid, errors = unpack_and_verify_archive(archive_path, extract_dir)
        assert is_valid is True
        assert len(errors) == 0

        # Verify extracted files exist
        extracted_run = extract_dir / self.mock_run_dir.name
        assert (extracted_run / "deseq2_results.csv").exists()
        assert (extracted_run / "checksums.sha256").exists()


if __name__ == "__main__":
    unittest.main()
