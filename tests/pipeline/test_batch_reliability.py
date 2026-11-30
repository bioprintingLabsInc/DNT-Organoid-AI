"""Comprehensive test suite for governed batch execution, failure isolation, and idempotency."""

from __future__ import annotations

import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
import pytest

from src.pipeline.batch import (
    BatchDatasetResult,
    BatchExecutionPlan,
    BatchRunReport,
    execute_governed_batch,
)
from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.storage import CanonicalRunStore
from tests.pipeline.test_historical_regression import (
    _build_multi_contrast_metadata,
    _create_synthetic_count_file,
    _get_test_genes,
    _mock_gsea_runner,
    _mock_multi_deseq2,
)


class BatchReliabilityTests(unittest.TestCase):
    """Verifies batch isolation, failure tolerance, idempotency, and feature quarantine."""

    def setUp(self):
        import uuid
        self.tmp_dir = Path(f"outputs/test_scratch/test_batch_reliability_{uuid.uuid4().hex[:8]}")
        self.tmp_dir.mkdir(parents=True, exist_ok=True)
        self.genes = _get_test_genes(20)

        # Dataset 1: Clean
        self.meta1, self.samples1 = _build_multi_contrast_metadata("GSE_BATCH_DS1")
        self.matrix1 = self.tmp_dir / "counts_ds1.tsv"
        _create_synthetic_count_file(self.matrix1, self.samples1, self.genes)
        self.config1 = AnalysisRunConfig(
            dataset_id="GSE_BATCH_DS1",
            input_path=self.matrix1,
            canonical_metadata=self.meta1,
            output_base_dir=self.tmp_dir / "runs",
            enable_stage8a=True,
            enable_stage8b=True,
            enable_stage8c=True,
            enable_stage8d=True,
        )

        # Dataset 2: Clean
        self.meta2, self.samples2 = _build_multi_contrast_metadata("GSE_BATCH_DS2")
        self.matrix2 = self.tmp_dir / "counts_ds2.tsv"
        _create_synthetic_count_file(self.matrix2, self.samples2, self.genes)
        self.config2 = AnalysisRunConfig(
            dataset_id="GSE_BATCH_DS2",
            input_path=self.matrix2,
            canonical_metadata=self.meta2,
            output_base_dir=self.tmp_dir / "runs",
            enable_stage8a=True,
            enable_stage8b=True,
            enable_stage8c=True,
            enable_stage8d=True,
        )

        # Dataset 3: Fatal preflight flaw (negative counts)
        self.meta3, self.samples3 = _build_multi_contrast_metadata("GSE_BATCH_DS3_BAD")
        self.matrix3 = self.tmp_dir / "counts_ds3_neg.tsv"
        neg_vals = np.ones((len(self.genes), len(self.samples3))) * 10
        neg_vals[0, 0] = -50.0
        _create_synthetic_count_file(self.matrix3, self.samples3, self.genes, values=neg_vals)
        self.config3 = AnalysisRunConfig(
            dataset_id="GSE_BATCH_DS3_BAD",
            input_path=self.matrix3,
            canonical_metadata=self.meta3,
            output_base_dir=self.tmp_dir / "runs",
        )

    def test_multi_dataset_batch_success(self):
        """Batch with multiple valid datasets must execute and report all as PASSED."""
        plan = BatchExecutionPlan(
            configs=(self.config1, self.config2),
            output_base_dir=self.tmp_dir / "runs",
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=False,
        )

        report = execute_governed_batch(plan)
        assert report.total_datasets == 2
        assert report.passed_count == 2
        assert report.failed_count == 0
        assert report.blocked_count == 0
        assert report.overall_success is True

        res1 = report.dataset_results["GSE_BATCH_DS1"]
        res2 = report.dataset_results["GSE_BATCH_DS2"]
        assert res1.status == "PASSED"
        assert res2.status == "PASSED"
        assert res1.run_id != res2.run_id

    def test_failure_isolation_in_batch(self):
        """A fatal failure or preflight block in Dataset 1 must NOT abort Dataset 2."""
        # Queue: [DS3_BAD, DS1_CLEAN]
        plan = BatchExecutionPlan(
            configs=(self.config3, self.config1),
            output_base_dir=self.tmp_dir / "runs",
            continue_on_failure=True,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=False,
        )

        report = execute_governed_batch(plan)
        assert report.total_datasets == 2
        assert report.blocked_count == 1  # DS3_BAD blocked at preflight
        assert report.passed_count == 1   # DS1_CLEAN completed successfully

        res_bad = report.dataset_results["GSE_BATCH_DS3_BAD"]
        res_good = report.dataset_results["GSE_BATCH_DS1"]

        assert res_bad.status == "BLOCKED"
        assert "count_non_negative" in str(res_bad.preflight_report)
        assert res_good.status == "PASSED"

    def test_idempotent_skip_of_already_passed_runs(self):
        """Repeated batch runs must skip datasets that already passed, preserving existing artifacts without duplication."""
        run_store_dir = self.tmp_dir / "runs_idempotent"

        cfg1 = AnalysisRunConfig(
            dataset_id="GSE_IDEMPOTENT_DS",
            input_path=self.matrix1,
            canonical_metadata=self.meta1,
            output_base_dir=run_store_dir,
        )

        plan1 = BatchExecutionPlan(
            configs=(cfg1,),
            output_base_dir=run_store_dir,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=True,
        )

        # First pass: executes
        report1 = execute_governed_batch(plan1)
        assert report1.passed_count == 1
        assert report1.skipped_count == 0
        original_run_id = report1.dataset_results["GSE_IDEMPOTENT_DS"].run_id

        # Second pass: must skip
        plan2 = BatchExecutionPlan(
            configs=(cfg1,),
            output_base_dir=run_store_dir,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=True,
        )
        report2 = execute_governed_batch(plan2)
        assert report2.passed_count == 0
        assert report2.skipped_count == 1

        res_skipped = report2.dataset_results["GSE_IDEMPOTENT_DS"]
        assert res_skipped.status == "SKIPPED_ALREADY_PASSED"
        assert res_skipped.run_id == original_run_id  # Reused identical run ID, did not overwrite

    def test_scientific_stage_quarantine_integrity(self):
        """Scientifically blocked stages (e.g. Stage 8B) must produce 0 inferred edges and cannot leak into evidence."""
        plan = BatchExecutionPlan(
            configs=(self.config1,),
            output_base_dir=self.tmp_dir / "runs_quarantine",
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=False,
        )
        report = execute_governed_batch(plan)
        res = report.dataset_results["GSE_BATCH_DS1"]
        assert res.status == "PASSED"
        assert res.stage_statuses["stage_8b_coresponse"] == StageStatus.BLOCKED

        # Verify artifacts in output dir
        out_dir = Path(res.canonical_output_dir)
        # Stage 8B must not have created edge lists or co-expression networks
        network_files = list(out_dir.glob("*coexpression*.csv")) + list(out_dir.glob("*network_edges*.csv"))
        assert len(network_files) == 0, f"Blocked Stage 8B leaked network files: {network_files}"


if __name__ == "__main__":
    unittest.main()
