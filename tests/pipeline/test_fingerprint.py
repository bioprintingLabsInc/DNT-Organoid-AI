"""Unit tests for cryptographic analysis fingerprinting in DNT-Organoid-AI."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import unittest

import pytest

from src.pipeline.fingerprint import (
    AnalysisFingerprint,
    canonicalize_metadata,
    compute_analysis_fingerprint,
)
from src.pipeline.models import AnalysisRunConfig
from tests.pipeline.test_historical_regression import (
    _build_multi_contrast_metadata,
    _create_synthetic_count_file,
    _get_test_genes,
)


class AnalysisFingerprintTests(unittest.TestCase):
    """Verifies tamper-evident sensitivity of analysis fingerprinting."""

    def setUp(self):
        import uuid
        self.tmp_dir = Path(f"outputs/test_scratch/test_fingerprint_{uuid.uuid4().hex[:8]}")
        self.tmp_dir.mkdir(parents=True, exist_ok=True)
        self.genes = _get_test_genes(10)
        self.meta, self.samples = _build_multi_contrast_metadata("GSE_FP_TEST")
        self.matrix_path = self.tmp_dir / "counts.tsv"
        _create_synthetic_count_file(self.matrix_path, self.samples, self.genes)

        self.config = AnalysisRunConfig(
            dataset_id="GSE_FP_TEST",
            input_path=self.matrix_path,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
            design_formula="~ condition",
            enable_stage8a=True,
            enable_stage8b=True,
            enable_stage8c=True,
            enable_stage8d=True,
        )

    def test_fingerprint_deterministic(self):
        """Identical configurations must produce exact same fingerprint hash."""
        fp1 = compute_analysis_fingerprint(self.config, code_version="commit_abc123")
        fp2 = compute_analysis_fingerprint(self.config, code_version="commit_abc123")
        assert fp1.fingerprint_hash == fp2.fingerprint_hash
        assert fp1.input_file_sha256 == fp2.input_file_sha256
        assert fp1.metadata_sha256 == fp2.metadata_sha256
        assert fp1.scientific_config_sha256 == fp2.scientific_config_sha256

    def test_fingerprint_sensitive_to_chemical_concentration(self):
        """GSE166297-like scenario: modifying concentration from 50 uM to 15 uM must change fingerprint."""
        fp_original = compute_analysis_fingerprint(self.config, code_version="commit_abc123")

        meta_corrected = deepcopy(self.meta)
        # Modify first exposure concentration
        meta_corrected["exposures"][0]["concentration_or_dose"] = 15.0

        config_corrected = AnalysisRunConfig(
            dataset_id="GSE_FP_TEST",
            input_path=self.matrix_path,
            canonical_metadata=meta_corrected,
            output_base_dir=self.tmp_dir / "runs",
        )
        fp_corrected = compute_analysis_fingerprint(config_corrected, code_version="commit_abc123")

        assert fp_original.metadata_sha256 != fp_corrected.metadata_sha256
        assert fp_original.fingerprint_hash != fp_corrected.fingerprint_hash

    def test_fingerprint_sensitive_to_input_data_change(self):
        """Altering raw count matrix bytes must change fingerprint."""
        fp_original = compute_analysis_fingerprint(self.config, code_version="commit_abc123")

        # Create altered matrix file
        altered_matrix = self.tmp_dir / "counts_altered.tsv"
        _create_synthetic_count_file(altered_matrix, self.samples, self.genes, values=None)
        # Append an extra row to guarantee different sha256
        with open(altered_matrix, "a", encoding="utf-8") as f:
            f.write("EXTRA_GENE\t10\t10\t10\t10\t10\t10\n")

        config_altered = AnalysisRunConfig(
            dataset_id="GSE_FP_TEST",
            input_path=altered_matrix,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        fp_altered = compute_analysis_fingerprint(config_altered, code_version="commit_abc123")

        assert fp_original.input_file_sha256 != fp_altered.input_file_sha256
        assert fp_original.fingerprint_hash != fp_altered.fingerprint_hash

    def test_fingerprint_sensitive_to_design_formula(self):
        """Changing design formula (e.g. adding batch covariate) must change fingerprint."""
        fp1 = compute_analysis_fingerprint(self.config, code_version="commit_abc123")

        config_batch = AnalysisRunConfig(
            dataset_id="GSE_FP_TEST",
            input_path=self.matrix_path,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
            design_formula="~ batch + condition",
        )
        fp2 = compute_analysis_fingerprint(config_batch, code_version="commit_abc123")

        assert fp1.scientific_config_sha256 != fp2.scientific_config_sha256
        assert fp1.fingerprint_hash != fp2.fingerprint_hash


if __name__ == "__main__":
    unittest.main()
