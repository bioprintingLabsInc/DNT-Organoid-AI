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

    def test_fingerprint_invalidates_skip_when_concentrations_change(self):
        """GSE166297 scenario: changing chemical concentrations invalidates skip and forces a fresh run."""
        from copy import deepcopy
        run_store_dir = self.tmp_dir / "runs_fp_invalidation"

        meta_50um, samples_50um = _build_multi_contrast_metadata("GSE_FP_CONC_DS")
        matrix_path = self.tmp_dir / "counts_fp_conc.tsv"
        _create_synthetic_count_file(matrix_path, samples_50um, self.genes)

        # Pass 1: Run with initial 50 uM concentration
        meta_50um["exposures"][1]["concentration_or_dose"]["normalized_value"] = 50.0
        meta_50um["exposures"][1]["concentration_or_dose"]["original_value"] = "50.0"

        cfg_50um = AnalysisRunConfig(
            dataset_id="GSE_FP_CONC_DS",
            input_path=matrix_path,
            canonical_metadata=meta_50um,
            output_base_dir=run_store_dir,
        )

        plan1 = BatchExecutionPlan(
            configs=(cfg_50um,),
            output_base_dir=run_store_dir,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=True,
        )
        report1 = execute_governed_batch(plan1)
        assert report1.passed_count == 1
        run_id_50um = report1.dataset_results["GSE_FP_CONC_DS"].run_id

        # Pass 2: Same dataset ID, but corrected concentration (15 uM)
        # Fingerprint MUST differ; existing 50 uM run must NOT be reused!
        meta_15um = deepcopy(meta_50um)
        meta_15um["exposures"][1]["concentration_or_dose"]["normalized_value"] = 15.0
        meta_15um["exposures"][1]["concentration_or_dose"]["original_value"] = "15.0"

        cfg_15um = AnalysisRunConfig(
            dataset_id="GSE_FP_CONC_DS",
            input_path=matrix_path,
            canonical_metadata=meta_15um,
            output_base_dir=run_store_dir,
        )

        plan2 = BatchExecutionPlan(
            configs=(cfg_15um,),
            output_base_dir=run_store_dir,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=True,
        )
        report2 = execute_governed_batch(plan2)
        assert report2.passed_count == 1
        assert report2.skipped_count == 0  # NOT skipped because concentration changed!
        run_id_15um = report2.dataset_results["GSE_FP_CONC_DS"].run_id
        assert run_id_15um != run_id_50um

        # Pass 3: Re-run with 15 uM; fingerprint matches -> now safely SKIPPED_ALREADY_PASSED
        report3 = execute_governed_batch(plan2)
        assert report3.passed_count == 0
        assert report3.skipped_count == 1
        assert report3.dataset_results["GSE_FP_CONC_DS"].status == "SKIPPED_ALREADY_PASSED"
        assert report3.dataset_results["GSE_FP_CONC_DS"].run_id == run_id_15um

    def test_force_run_cannot_bypass_preflight_blocked(self):
        """force_run=True must NEVER bypass mandatory preflight BLOCKED invariants."""
        run_store_dir = self.tmp_dir / "runs_force_run_safety"

        plan = BatchExecutionPlan(
            configs=(self.config3,),  # Fatal negative counts flaw
            output_base_dir=run_store_dir,
            force_run=True,  # Attempt to force execution
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
        )

        report = execute_governed_batch(plan)
        assert report.total_datasets == 1
        assert report.passed_count == 0
        assert report.blocked_count == 1

        res = report.dataset_results["GSE_BATCH_DS3_BAD"]
        assert res.status == "BLOCKED"
        assert "force_run" in res.error_message or "preflight blocked" in res.error_message.lower()

    def test_review_required_policy_halts_without_approval_and_proceeds_with_approval(self):
        """REVIEW_REQUIRED datasets must halt without approval and only proceed when explicitly authorized."""
        run_store_dir = self.tmp_dir / "runs_review_policy"

        meta_rev, samples_rev = _build_multi_contrast_metadata("GSE_REVIEW_DS")
        matrix_rev = self.tmp_dir / "counts_review.tsv"
        _create_synthetic_count_file(matrix_rev, samples_rev, self.genes)

        # Introduce unmodeled biological source/donor covariate across samples
        meta_rev["biological_sources"].append({
            "biological_source_id": "source_H9_donor2",
            "species": {"original_value": "Homo sapiens", "normalized_value": "Homo sapiens", "value_status": "reported", "assertion_provenance_ids": []},
            "source_material_type": {"original_value": None, "normalized_value": None, "value_status": "unknown", "assertion_provenance_ids": []},
            "cell_line_or_source_identifier": {"original_value": "H9_clone2", "normalized_value": "H9_clone2", "value_status": "reported", "assertion_provenance_ids": []},
            "metadata_validation_status": "not_validated",
        })
        for i, s in enumerate(meta_rev["samples"]):
            if i % 2 == 1:
                s["biological_source_id"] = "source_H9_donor2"

        cfg_review = AnalysisRunConfig(
            dataset_id="GSE_REVIEW_DS",
            input_path=matrix_rev,
            canonical_metadata=meta_rev,
            output_base_dir=run_store_dir,
            design_formula="~ condition",  # biological source is unmodeled
        )

        # 1. Without approval: must halt with HALTED_REVIEW_REQUIRED
        plan_unapproved = BatchExecutionPlan(
            configs=(cfg_review,),
            output_base_dir=run_store_dir,
            allow_review_required=False,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
        )
        report_unapproved = execute_governed_batch(plan_unapproved)
        assert report_unapproved.passed_count == 0
        assert report_unapproved.blocked_count == 1
        res_unapproved = report_unapproved.dataset_results["GSE_REVIEW_DS"]
        assert res_unapproved.status == "HALTED_REVIEW_REQUIRED"
        assert "unmodeled_batch_covariates" in res_unapproved.error_message

        # 2. With explicit approval: executes and completes
        plan_approved = BatchExecutionPlan(
            configs=(cfg_review,),
            output_base_dir=run_store_dir,
            allow_review_required=True,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
        )
        report_approved = execute_governed_batch(plan_approved)
        assert report_approved.passed_count == 1
        assert report_approved.blocked_count == 0
        res_approved = report_approved.dataset_results["GSE_REVIEW_DS"]
        assert res_approved.status == "PASSED"

    def test_corrupted_artifact_invalidates_skip(self):
        """Corrupted or missing artifacts in an existing run must invalidate reuse and trigger fresh execution."""
        run_store_dir = self.tmp_dir / "runs_corrupted_artifact"

        cfg = AnalysisRunConfig(
            dataset_id="GSE_CORRUPT_TEST",
            input_path=self.matrix1,
            canonical_metadata=self.meta1,
            output_base_dir=run_store_dir,
        )

        # Pass 1: Initial successful run
        plan1 = BatchExecutionPlan(
            configs=(cfg,),
            output_base_dir=run_store_dir,
            mock_deseq2_runner=_mock_multi_deseq2(self.genes),
            mock_gsea_runner=_mock_gsea_runner,
            skip_already_passed=True,
        )
        report1 = execute_governed_batch(plan1)
        assert report1.passed_count == 1
        run_dir = Path(report1.dataset_results["GSE_CORRUPT_TEST"].canonical_output_dir)
        original_run_id = report1.dataset_results["GSE_CORRUPT_TEST"].run_id

        # Tamper with an output artifact (e.g. deseq2_results.csv)
        deseq2_csv = run_dir / "deseq2_results.csv"
        assert deseq2_csv.exists()
        with open(deseq2_csv, "w", encoding="utf-8") as f:
            f.write("corrupted data byte tamper\n")

        # Pass 2: Re-run with skip_already_passed=True
        # Checksum manifest verification MUST fail and trigger a fresh run!
        report2 = execute_governed_batch(plan1)
        assert report2.passed_count == 1
        assert report2.skipped_count == 0  # Invalidation triggered fresh run
        fresh_run_id = report2.dataset_results["GSE_CORRUPT_TEST"].run_id
        assert fresh_run_id != original_run_id


if __name__ == "__main__":
    unittest.main()
