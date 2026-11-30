"""Permanent regression test suite for historical software defects in DNT-Organoid-AI.

Covers:
- Defect 1: Multi-contrast iteration in Stage 8C (preventing truncation after comparison 1).
- Defect 2: Shared controls across multiple treatment contrasts (preventing false validation rejections).
- Defect 3: Excel Analysis Results deduplication (handling unmapped/null canonical gene IDs).
- Defect 4: Dictionary metadata in Stage 8B within-study coexpression (TypeError: unhashable type: 'dict').
- Defect 5: Stage 8B multi-condition co-expression gating (StageStatus.BLOCKED with 0 inferred edges).
- Defect 6: Column name consistency between contrast_id and condition_id in Stage 8A/8D tables.
- Defect 7: Negative count rejection in pipeline inputs.
- Defect 8: Inferential replication guard (n < 2 halts before DESeq2).
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any
import unittest

import numpy as np
import pandas as pd
import pytest

from src.differential_expression.models import (
    DifferentialExpressionContrastResult,
    DifferentialExpressionDataset,
    GeneDifferentialExpressionResult,
)
from src.features.coresponse.within_study import (
    CoresponseQCStatus,
    analyze_within_study_coexpression,
)
from src.features.pathway.mapping import EnsemblToEntrezAdapter
from src.features.pathway.models import (
    PathwayEnrichmentResult,
    StatisticallyEligibleGeneFeature,
)
from src.metadata.adapters.base import RawSampleRecord, StudyContext
from src.metadata.mapper import CanonicalMetadataMapper
from src.metadata.validator import MetadataValidator, Severity
from src.pipeline.models import (
    AnalysisRunConfig,
    StageStatus,
)
from src.pipeline.orchestrator import run_governed_pipeline
from src.reporting.excel_export import build_master_workbook_data
from src.response_builder.models import ContrastStatus, Status as BuildStatus


# ---------------------------------------------------------------------------
# Schema-Compliant Fixture Helpers
# ---------------------------------------------------------------------------

def _get_test_genes(n: int = 30) -> list[str]:
    adapter = EnsemblToEntrezAdapter()
    return [r.ensembl_gene_id for r in adapter.gene_reference.records if r.gene_biotype == "protein_coding"][:n]


def _build_multi_contrast_metadata(study_id: str = "GSE_MOCK_MULTI") -> tuple[dict[str, Any], list[str]]:
    ctx = StudyContext(
        study_id=study_id,
        study_title="Multi-contrast Study with Shared Controls",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": study_id, "url": None},),
        experiment_id="exp_01",
    )
    recs = []
    # 3 controls
    for i in range(1, 4):
        recs.append(RawSampleRecord(
            sample_id=f"GSM_CTRL_{i}",
            attributes={
                "condition": "control", "control_type": "vehicle", "compound": "DMSO",
                "dose": "0.0", "dose_unit": "uM", "duration": "24", "duration_unit": "hours",
                "stage": "Day 28", "species": "Homo sapiens", "cell_line": "H9",
                "organoid": "cerebral organoid", "region": "cortex", "replicate": f"rep_{i}",
            },
            source_file="meta.csv", source_locator=f"row_ctrl_{i}"
        ))
    # 3 treatment arms: VPA 200uM, VPA 400uM, CHIR 10uM
    treatments = [
        ("Valproic Acid", "200.0", "VPA200"),
        ("Valproic Acid", "400.0", "VPA400"),
        ("CHIR99021", "10.0", "CHIR10"),
    ]
    for cmp, dose, tag in treatments:
        for i in range(1, 4):
            recs.append(RawSampleRecord(
                sample_id=f"GSM_{tag}_{i}",
                attributes={
                    "condition": "treatment", "compound": cmp,
                    "dose": dose, "dose_unit": "uM", "duration": "24", "duration_unit": "hours",
                    "stage": "Day 28", "species": "Homo sapiens", "cell_line": "H9",
                    "organoid": "cerebral organoid", "region": "cortex", "replicate": f"rep_{i}",
                },
                source_file="meta.csv", source_locator=f"row_{tag}_{i}"
            ))
    mapper = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h")
    doc, _ = mapper.map_study(ctx, recs, source_reference="meta.csv")
    sample_ids = [r.sample_id for r in recs]
    return doc, sample_ids


def _create_synthetic_count_file(out_path: Path, sample_ids: list[str], genes: list[str], values: np.ndarray | None = None) -> None:
    if values is None:
        values = np.random.randint(10, 1000, size=(len(genes), len(sample_ids)))
    df = pd.DataFrame(values, index=genes, columns=sample_ids)
    df.index.name = "gene_id"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t")


def _mock_multi_deseq2(canonical_genes: list[str]):
    def mock_runner(contrast_dataset):
        results_list = []
        for c in contrast_dataset.contrasts:
            res = [
                GeneDifferentialExpressionResult(
                    canonical_gene_id=g, approved_symbol=f"SYM_{g[-4:]}",
                    base_mean=200.0, log2_fold_change=1.5, lfc_standard_error=0.2,
                    wald_statistic=5.0, p_value=1e-4, adjusted_p_value_bh=1e-3,
                ) for g in canonical_genes
            ]
            results_list.append(
                DifferentialExpressionContrastResult(
                    contrast_id=c.contrast_id, study_id=c.study_id, experiment_id=c.experiment_id,
                    cohort_id=c.cohort_id, relationship_id=c.relationship_id,
                    treatment_condition_id=c.treatment_condition_id, matched_control_condition_ids=c.matched_control_condition_ids,
                    treatment_sample_ids=c.treatment_sample_ids, control_sample_ids=c.control_sample_ids,
                    treatment_biological_replicate_ids=c.treatment_biological_replicate_ids,
                    control_biological_replicate_ids=c.control_biological_replicate_ids,
                    treatment_replicate_count=c.treatment_replicate_count, control_replicate_count=c.control_replicate_count,
                    treatment_exposures=c.treatment_exposures, agent_name=c.agent_name,
                    agent_identifier=c.agent_identifier, vehicle=c.vehicle,
                    concentration_or_dose=c.concentration_or_dose, concentration_or_dose_unit=c.concentration_or_dose_unit,
                    developmental_age_or_stage_at_exposure=c.developmental_age_or_stage_at_exposure,
                    exposure_duration=c.exposure_duration, exposure_duration_unit=c.exposure_duration_unit,
                    organoid_context_ids=c.organoid_context_ids, biological_source_ids=c.biological_source_ids,
                    gene_results=tuple(res), excluded_genes=(), status=ContrastStatus.ELIGIBLE,
                    total_input_genes_count=len(res),
                )
            )
        return DifferentialExpressionDataset(
            status=BuildStatus.PASS, findings=(), contrast_results=tuple(results_list),
            source_asset_id="asset_synth", reference_identity="ensembl_112", builder_version="1.0.0",
        )
    return mock_runner


def _mock_gsea_runner(contrast_result):
    go_res = [
        PathwayEnrichmentResult(
            contrast_id=contrast_result.contrast_id,
            source_database="GO_BP",
            pathway_id="GO:0007399",
            pathway_name="nervous system development",
            enrichment_score=0.65,
            normalized_enrichment_score=1.85,
            p_value=0.001,
            adjusted_p_value=0.015,
            pathway_size=42,
            direction="POSITIVE",
            leading_edge_gene_ids=("ENSG00000000003", "ENSG00000000419"),
            leading_edge_symbols=("SYM_0003", "SYM_0419"),
            ranking_metric="wald_statistic",
            analysis_version="clusterProfiler_4.14.6",
            is_significant=True,
        )
    ]
    gene_list = getattr(contrast_result, "gene_results", None) or getattr(contrast_result, "results", [])
    univ = [
        StatisticallyEligibleGeneFeature(
            canonical_gene_id=r.canonical_gene_id,
            approved_symbol=r.approved_symbol,
            gene_biotype="protein_coding",
            entrez_gene_id="1234",
            base_mean=r.base_mean,
            log2_fold_change=r.log2_fold_change,
            lfc_standard_error=r.lfc_standard_error,
            wald_statistic=r.wald_statistic,
            p_value=r.p_value,
            adjusted_p_value_bh=r.adjusted_p_value_bh,
            result_status="ELIGIBLE",
            annotation_status="ENTREZ_MAPPED",
            statistical_eligibility=True,
        )
        for r in gene_list
    ]
    class MockGseaDataset:
        def __init__(self):
            self.contrast_id = contrast_result.contrast_id
            self.go_results = tuple(go_res)
            self.kegg_results = ()
            self.statistically_eligible_universe = tuple(univ)
            self.retained_non_entrez_genes = ()
    return MockGseaDataset()


# ---------------------------------------------------------------------------
# Test Cases
# ---------------------------------------------------------------------------

class HistoricalDefectsRegressionTests(unittest.TestCase):
    """Permanent regression tests for all identified historical software defects."""

    def test_defect_1_multi_contrast_stage_8c_iteration(self):
        """Defect 1: Stage 8C must iterate over ALL contrasts without truncating after comparison 1."""
        meta, sample_ids = _build_multi_contrast_metadata("GSE_MOCK_MULTI")
        genes = _get_test_genes(20)

        tmp_dir = Path("outputs/test_scratch/test_defect_1")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        matrix_path = tmp_dir / "counts.tsv"
        _create_synthetic_count_file(matrix_path, sample_ids, genes)

        mock_deseq2 = _mock_multi_deseq2(genes)

        config = AnalysisRunConfig(
            dataset_id="GSE_MOCK_MULTI",
            input_path=matrix_path,
            canonical_metadata=meta,
            output_base_dir=tmp_dir / "runs",
            enable_stage8a=True,
            enable_stage8b=True,
            enable_stage8c=True,
            enable_stage8d=True,
        )

        result = run_governed_pipeline(
            config=config,
            mock_deseq2_runner=mock_deseq2,
            mock_gsea_runner=_mock_gsea_runner,
        )

        assert result.manifest.overall_status in (StageStatus.PASSED, StageStatus.BLOCKED)

        # Confirm Stage 8C processed ALL 3 contrasts
        stage8c_record = result.stage_records.get("stage_8c_pathway")
        assert stage8c_record is not None
        assert stage8c_record.status == StageStatus.PASSED
        assert stage8c_record.metrics.get("contrasts_evaluated") == 3

        # Every contrast must have its own GO output file in artifacts
        go_files = [f for f in result.artifacts.keys() if "gsea_go_bp_contrast_" in f]
        assert len(go_files) == 3, f"Expected 3 contrast-specific GO files in artifacts, found {len(go_files)}"

        # Confirm Stage 8D has 3 contrast-specific evidence files in artifacts
        stage8d_record = result.stage_records.get("stage_8d_evidence")
        assert stage8d_record is not None
        evidence_contrast_files = [f for f in result.artifacts.keys() if "chemical_gene_pathway_evidence_contrast_" in f]
        assert len(evidence_contrast_files) == 3, f"Expected 3 contrast-specific Stage 8D evidence files, got {len(evidence_contrast_files)}"

    def test_defect_2_shared_controls_validation(self):
        """Defect 2: Shared controls across multiple contrasts must validate cleanly."""
        meta, _ = _build_multi_contrast_metadata("GSE_MOCK_SHARED_CTRL")
        validator = MetadataValidator()
        report = validator.validate(meta)

        ctrl_errors = [
            f for f in report.findings
            if f.severity == Severity.ERROR and "cond_ctrl" in str(f.message)
        ]
        assert len(ctrl_errors) == 0, f"Shared control incorrectly triggered errors: {ctrl_errors}"
        assert len(meta["treatment_control_relationships"]) == 3

    def test_defect_3_excel_analysis_results_deduplication(self):
        """Defect 3: Excel export must handle unmapped or missing gene IDs without collision."""
        tmp_dir = Path("outputs/test_scratch/test_defect_3")
        tmp_dir.mkdir(parents=True, exist_ok=True)

        meta, sample_ids = _build_multi_contrast_metadata("GSE_MOCK_DEDUP")
        genes = _get_test_genes(15)

        matrix_path = tmp_dir / "counts.tsv"
        _create_synthetic_count_file(matrix_path, sample_ids, genes)

        mock_deseq2 = _mock_multi_deseq2(genes)

        config = AnalysisRunConfig(
            dataset_id="GSE_MOCK_DEDUP",
            input_path=matrix_path,
            canonical_metadata=meta,
            output_base_dir=tmp_dir / "runs",
            enable_stage8a=True,
            enable_stage8b=False,
            enable_stage8c=True,
            enable_stage8d=True,
        )

        result = run_governed_pipeline(
            config=config,
            mock_deseq2_runner=mock_deseq2,
            mock_gsea_runner=_mock_gsea_runner,
        )

        dfs = build_master_workbook_data(runs=[result.canonical_output_dir])
        ar_df = dfs["Analysis Results"]

        valid_genes = ar_df[ar_df["canonical_gene_id"].notna() & (ar_df["canonical_gene_id"] != "")]
        duplicates = valid_genes.duplicated(subset=["contrast_id", "canonical_gene_id"])
        assert duplicates.sum() == 0, f"Found {duplicates.sum()} duplicate (contrast_id, canonical_gene_id) rows in Analysis Results"

    def test_defect_4_dict_metadata_in_stage_8b(self):
        """Defect 4: Dictionary metadata in biological_replicate_id must not crash Stage 8B."""
        samples = [f"sample_{i}" for i in range(12)]
        expr = pd.DataFrame(
            np.random.lognormal(3.0, 0.5, size=(20, 12)),
            index=[f"ENSG{i:06d}" for i in range(20)],
            columns=samples,
        )
        sample_df = pd.DataFrame({
            "sample_id": samples,
            "condition_id": ["cond_single_arm"] * 12,
            "biological_replicate_id": [
                {"original_value": f"rep_{i}", "normalized_value": f"rep_{i}", "value_status": "reported"}
                for i in range(12)
            ],
        }).set_index("sample_id")

        net, summary = analyze_within_study_coexpression(
            expression_matrix=expr,
            study_id="GSE_MOCK_DICT",
            sample_metadata=sample_df,
            min_independent_samples=10,
        )
        assert summary.status == CoresponseQCStatus.VALID

    def test_defect_5_stage_8b_multi_condition_gating(self):
        """Defect 5: Stage 8B must block multi-condition cohorts against Simpson's paradox."""
        samples = [f"sample_{i}" for i in range(16)]
        expr = pd.DataFrame(
            np.random.lognormal(3.0, 0.5, size=(20, 16)),
            index=[f"ENSG{i:06d}" for i in range(20)],
            columns=samples,
        )
        sample_df = pd.DataFrame({
            "sample_id": samples,
            "condition_id": ["cond_control"] * 8 + ["cond_treated"] * 8,
            "biological_replicate_id": [f"rep_{i}" for i in range(16)],
        }).set_index("sample_id")

        net, summary = analyze_within_study_coexpression(
            expression_matrix=expr,
            study_id="GSE_MOCK_MULTI",
            sample_metadata=sample_df,
            min_independent_samples=10,
        )
        assert summary.is_eligible is False
        assert summary.inferred_edges_count == 0
        assert net.edge_count == 0
        assert "Heterogeneous experimental conditions detected" in summary.scientific_limitations

    def test_defect_6_column_name_consistency_contrast_id(self):
        """Defect 6: Condition registry and Stage 8D evidence tables must contain contrast_id."""
        meta, sample_ids = _build_multi_contrast_metadata("GSE_MOCK_COLS")
        genes = _get_test_genes(15)

        tmp_dir = Path("outputs/test_scratch/test_defect_6")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        matrix_path = tmp_dir / "counts.tsv"
        _create_synthetic_count_file(matrix_path, sample_ids, genes)

        mock_deseq2 = _mock_multi_deseq2(genes)

        config = AnalysisRunConfig(
            dataset_id="GSE_MOCK_COLS",
            input_path=matrix_path,
            canonical_metadata=meta,
            output_base_dir=tmp_dir / "runs",
            enable_stage8a=True,
            enable_stage8b=False,
            enable_stage8c=True,
            enable_stage8d=True,
        )

        result = run_governed_pipeline(
            config=config,
            mock_deseq2_runner=mock_deseq2,
            mock_gsea_runner=_mock_gsea_runner,
        )

        # Check Stage 8A output columns
        reg_path = result.artifacts.get("condition_gene_response_registry.csv")
        assert reg_path is not None and reg_path.exists()
        reg_df = pd.read_csv(reg_path, nrows=5)
        assert "contrast_id" in reg_df.columns
        assert "compound_name" in reg_df.columns
        assert "dose_value" in reg_df.columns
        assert "dose_unit" in reg_df.columns

        # Check Stage 8D output columns
        ev_path = result.artifacts.get("chemical_gene_pathway_evidence.csv")
        assert ev_path is not None and ev_path.exists()
        ev_df = pd.read_csv(ev_path, nrows=5)
        assert "contrast_id" in ev_df.columns
        assert "compound_name" in ev_df.columns
        assert "dose_value" in ev_df.columns
        assert "dose_unit" in ev_df.columns

    def test_defect_7_negative_count_rejection(self):
        """Defect 7: Negative count values must be rejected during input routing / QC."""
        meta, sample_ids = _build_multi_contrast_metadata("GSE_MOCK_NEG")
        genes = _get_test_genes(10)

        tmp_dir = Path("outputs/test_scratch/test_defect_7")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        matrix_path = tmp_dir / "counts_neg.tsv"

        neg_vals = np.ones((len(genes), len(sample_ids))) * 10
        neg_vals[0, 0] = -5.0
        _create_synthetic_count_file(matrix_path, sample_ids, genes, values=neg_vals)

        config = AnalysisRunConfig(
            dataset_id="GSE_MOCK_NEG",
            input_path=matrix_path,
            canonical_metadata=meta,
            output_base_dir=tmp_dir / "runs",
            enable_stage8a=False,
            enable_stage8b=False,
            enable_stage8c=False,
            enable_stage8d=False,
        )

        result = run_governed_pipeline(config=config)
        assert result.manifest.overall_status in (StageStatus.BLOCKED, StageStatus.FAILED)
        assert result.stage_records["stage_1_routing"].status in (StageStatus.BLOCKED, StageStatus.FAILED)

    def test_defect_8_replication_guard_halts_inferential_analysis(self):
        """Defect 8: Inferential replication guard (n < 2) must halt before DESeq2."""
        ctx = StudyContext(
            study_id="GSE_MOCK_N1",
            study_title="Under-replicated Study",
            source_type="public",
            public_accessions=({"namespace": "GSE", "identifier": "GSE_MOCK_N1", "url": None},),
            experiment_id="exp_01",
        )
        recs = [
            RawSampleRecord(
                sample_id="GSM_CTRL_1",
                attributes={
                    "condition": "control", "control_type": "vehicle", "compound": "DMSO",
                    "dose": "0.0", "dose_unit": "uM", "duration": "24", "duration_unit": "hours",
                    "stage": "Day 28", "species": "Homo sapiens", "cell_line": "H9",
                    "organoid": "cerebral organoid", "region": "cortex", "replicate": "rep1",
                },
                source_file="meta.csv", source_locator="row_1"
            ),
            RawSampleRecord(
                sample_id="GSM_TRT_1",
                attributes={
                    "condition": "treatment", "compound": "Valproic Acid",
                    "dose": "200.0", "dose_unit": "uM", "duration": "24", "duration_unit": "hours",
                    "stage": "Day 28", "species": "Homo sapiens", "cell_line": "H9",
                    "organoid": "cerebral organoid", "region": "cortex", "replicate": "rep1",
                },
                source_file="meta.csv", source_locator="row_2"
            ),
        ]
        mapper = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h")
        meta, _ = mapper.map_study(ctx, recs, source_reference="meta.csv")

        sample_ids = ["GSM_CTRL_1", "GSM_TRT_1"]
        genes = _get_test_genes(10)

        tmp_dir = Path("outputs/test_scratch/test_defect_8")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        matrix_path = tmp_dir / "counts_n1.tsv"
        _create_synthetic_count_file(matrix_path, sample_ids, genes)

        config = AnalysisRunConfig(
            dataset_id="GSE_MOCK_N1",
            input_path=matrix_path,
            canonical_metadata=meta,
            output_base_dir=tmp_dir / "runs",
        )

        result = run_governed_pipeline(config=config)
        stage7b = result.stage_records.get("stage_7b_deseq2")
        assert stage7b is not None
        assert stage7b.status in (StageStatus.BLOCKED, StageStatus.SKIPPED)


if __name__ == "__main__":
    unittest.main()
