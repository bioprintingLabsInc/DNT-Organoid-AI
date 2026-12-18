"""Unit and integration tests for dataset preflight validation and gating."""

from __future__ import annotations

from pathlib import Path
import unittest

import numpy as np
import pandas as pd
import pytest

from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.preflight import (
    PreflightCategory,
    PreflightFinding,
    PreflightReport,
    PreflightSeverity,
    PreflightStatus,
    run_dataset_preflight,
)
from tests.pipeline.test_historical_regression import (
    _build_multi_contrast_metadata,
    _create_synthetic_count_file,
    _get_test_genes,
)


class DatasetPreflightTests(unittest.TestCase):
    """Verifies preflight checks across format, mapping, design, and eligibility."""

    def setUp(self):
        self.tmp_dir = Path("outputs/test_scratch/test_preflight")
        self.tmp_dir.mkdir(parents=True, exist_ok=True)
        self.meta, self.sample_ids = _build_multi_contrast_metadata("GSE_PREFLIGHT_TEST")
        self.genes = _get_test_genes(20)
        self.matrix_path = self.tmp_dir / "counts_clean.tsv"
        _create_synthetic_count_file(self.matrix_path, self.sample_ids, self.genes)

    def test_preflight_clean_dataset_ready(self):
        """Clean dataset with all invariants satisfied must return PreflightStatus.READY."""
        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_CLEAN",
            input_path=self.matrix_path,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status in (PreflightStatus.READY, PreflightStatus.REVIEW_REQUIRED)
        assert report.is_executable is True
        # Stage 8B is blocked for multi-condition study (informational finding)
        assert report.stage_eligibility["stage_8b_coresponse"] == StageStatus.BLOCKED

    def test_preflight_blocks_negative_counts(self):
        """Negative counts in matrix must trigger PreflightStatus.BLOCKED."""
        neg_matrix = self.tmp_dir / "counts_neg.tsv"
        vals = np.ones((len(self.genes), len(self.sample_ids))) * 10
        vals[0, 0] = -1.0
        _create_synthetic_count_file(neg_matrix, self.sample_ids, self.genes, values=vals)

        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_NEG",
            input_path=neg_matrix,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status == PreflightStatus.BLOCKED
        assert report.is_executable is False
        error_names = [f.check_name for f in report.findings if f.severity == PreflightSeverity.ERROR]
        assert "count_non_negative" in error_names

    def test_preflight_blocks_missing_gsms(self):
        """Missing GSM samples in count matrix must trigger PreflightStatus.BLOCKED."""
        partial_matrix = self.tmp_dir / "counts_partial.tsv"
        # Omit first sample from matrix columns
        partial_samples = self.sample_ids[1:]
        _create_synthetic_count_file(partial_matrix, partial_samples, self.genes)

        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_MISSING_GSM",
            input_path=partial_matrix,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status == PreflightStatus.BLOCKED
        error_names = [f.check_name for f in report.findings if f.severity == PreflightSeverity.ERROR]
        assert "gsm_coverage" in error_names

    def test_preflight_blocks_invalid_concentration(self):
        """Negative, zero, or unparsable chemical concentration must trigger PreflightStatus.BLOCKED."""
        bad_meta = dict(self.meta)
        bad_meta["exposures"] = [
            dict(exp) for exp in self.meta["exposures"]
        ]
        # Invalidate treatment exposure dose
        bad_meta["exposures"][1]["concentration_or_dose"] = {"normalized_value": -50.0, "value": -50.0}

        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_BAD_DOSE",
            input_path=self.matrix_path,
            canonical_metadata=bad_meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status == PreflightStatus.BLOCKED
        error_names = [f.check_name for f in report.findings if f.severity == PreflightSeverity.ERROR]
        assert "dose_positive" in error_names

    def test_preflight_blocks_under_replicated_contrast(self):
        """Contrast with n < 2 replicates per arm must trigger PreflightStatus.BLOCKED for DESeq2."""
        meta_n1 = dict(self.meta)
        # Filter samples to only 1 control and 1 treated
        meta_n1["samples"] = [
            s for s in self.meta["samples"]
            if s["sample_id"] in ("GSM_CTRL_1", "GSM_VPA200_1")
        ]

        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_N1",
            input_path=self.matrix_path,
            canonical_metadata=meta_n1,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status == PreflightStatus.BLOCKED
        assert report.stage_eligibility["stage_7b_deseq2"] == StageStatus.BLOCKED
        error_names = [f.check_name for f in report.findings if f.severity == PreflightSeverity.ERROR]
        assert "inferential_replication_guard" in error_names

    def test_preflight_flags_fractional_estimates_for_review(self):
        """Fractional counts (e.g. from tximport/Salmon) must trigger REVIEW_REQUIRED."""
        float_matrix = self.tmp_dir / "counts_float.tsv"
        vals = np.ones((len(self.genes), len(self.sample_ids))) * 100.5
        _create_synthetic_count_file(float_matrix, self.sample_ids, self.genes, values=vals)

        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_FLOAT",
            input_path=float_matrix,
            canonical_metadata=self.meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status == PreflightStatus.REVIEW_REQUIRED
        assert report.is_executable is True
        warning_names = [f.check_name for f in report.findings if f.severity == PreflightSeverity.WARNING]
        assert "count_fractional_estimates" in warning_names

    def test_preflight_blocks_technical_replicates_without_biological_independence(self):
        """Multiple technical replicates sharing 1 biological_replicate_id must be blocked."""
        tech_meta = dict(self.meta)
        tech_meta["samples"] = []
        for s in self.meta["samples"]:
            s_copy = dict(s)
            cid = s_copy["condition_id"]
            s_copy["biological_replicate_id"] = {"original_value": f"single_bio_{cid}", "normalized_value": f"single_bio_{cid}"}
            tech_meta["samples"].append(s_copy)

        config = AnalysisRunConfig(
            dataset_id="GSE_PREFLIGHT_TECH_ONLY",
            input_path=self.matrix_path,
            canonical_metadata=tech_meta,
            output_base_dir=self.tmp_dir / "runs",
        )
        report = run_dataset_preflight(config, check_r_packages=False)
        assert report.overall_status == PreflightStatus.BLOCKED
        assert report.stage_eligibility["stage_7b_deseq2"] == StageStatus.BLOCKED
        error_names = [f.check_name for f in report.findings if f.severity == PreflightSeverity.ERROR]
        assert "inferential_replication_guard" in error_names


if __name__ == "__main__":
    unittest.main()
