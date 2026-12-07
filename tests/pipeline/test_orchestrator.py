"""Unit and integration tests for the unified governed pipeline orchestrator and canonical storage.

Verifies:
1. Run ID generation uniqueness and format.
2. Canonical storage non-overwriting guarantees and SHA-256 manifest tracking.
3. End-to-end synthetic pipeline execution across Stages 1 through 8.
4. Lossless GSM accession preservation across all stages without ID replacement.
5. Biological replication safeguards (n >= 2) gating inferential DESeq2.
6. Stage 8 data eligibility (single-contrast Stage 8B blocked, GSEA universe reconciliation).
7. Strict DNT reference label quarantine preventing feature leakage.
8. Run isolation: repeat runs create independent timestamped directories without overwriting.
"""

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any
import pandas as pd
import pytest

from src.differential_expression.models import (
    DifferentialExpressionContrastResult,
    DifferentialExpressionDataset,
    GeneDifferentialExpressionResult,
)
from src.features.pathway.models import (
    PathwayAnalysisQC,
    PathwayEnrichmentDataset,
    PathwayEnrichmentResult,
    StatisticallyEligibleGeneFeature,
)
from src.metadata.adapters.base import RawSampleRecord, StudyContext
from src.metadata.mapper import CanonicalMetadataMapper
from src.pipeline.models import (
    AnalysisRunConfig,
    StageStatus,
    UnifiedPipelineResult,
)
from src.pipeline.orchestrator import run_governed_pipeline
from src.pipeline.storage import (
    CanonicalRunStore,
    generate_run_id,
    probe_runtime_environment,
    sha256_file,
)
from src.response_builder.models import ContrastStatus, Status as BuildStatus


def _build_synthetic_canonical_metadata(
    study_id: str = "GSE_SYNTH_001",
    include_under_replicated: bool = False,
    include_dnt_labels: bool = False,
) -> dict[str, Any]:
    """Helper using CanonicalMetadataMapper to produce schema-compliant hierarchical metadata with explicit GSMs."""
    ctx = StudyContext(
        study_id=study_id,
        study_title="Synthetic Human Cortical Organoid VPA Exposure Study",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": study_id, "url": None},),
        experiment_id="exp_01",
    )

    if include_under_replicated:
        recs = [
            RawSampleRecord(
                sample_id="GSM_CTRL_1",
                attributes={
                    "condition": "control",
                    "control_type": "vehicle",
                    "compound": "DMSO",
                    "dose": "0.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": "rep1",
                },
                source_file="meta.csv",
                source_locator="row_1",
            ),
            RawSampleRecord(
                sample_id="GSM_TRT_1",
                attributes={
                    "condition": "treatment",
                    "compound": "Valproic Acid",
                    "dose": "200.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": "rep1",
                },
                source_file="meta.csv",
                source_locator="row_2",
            ),
        ]
    else:
        recs = [
            RawSampleRecord(
                sample_id="GSM_CTRL_1",
                attributes={
                    "condition": "control",
                    "control_type": "vehicle",
                    "compound": "DMSO",
                    "dose": "0.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": "rep1",
                },
                source_file="meta.csv",
                source_locator="row_1",
            ),
            RawSampleRecord(
                sample_id="GSM_CTRL_2",
                attributes={
                    "condition": "control",
                    "control_type": "vehicle",
                    "compound": "DMSO",
                    "dose": "0.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": "rep2",
                },
                source_file="meta.csv",
                source_locator="row_2",
            ),
            RawSampleRecord(
                sample_id="GSM_TRT_1",
                attributes={
                    "condition": "treatment",
                    "compound": "Valproic Acid",
                    "dose": "200.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": "rep1",
                },
                source_file="meta.csv",
                source_locator="row_3",
            ),
            RawSampleRecord(
                sample_id="GSM_TRT_2",
                attributes={
                    "condition": "treatment",
                    "compound": "Valproic Acid",
                    "dose": "200.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": "rep2",
                },
                source_file="meta.csv",
                source_locator="row_4",
            ),
        ]

    mapper = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h")
    doc, _ = mapper.map_study(ctx, recs, source_reference="meta.csv")

    if include_dnt_labels:
        doc["dnt_reference_evidence"] = [
            {"compound_name": "Valproic Acid", "dnt_label": "positive", "source": "EPA_DNT_DIVER"}
        ]
        # Inject raw DNT label on sample to test quarantine
        doc["samples"][0]["dnt_outcome_label"] = "positive"

    return doc


def _create_synthetic_count_file(
    out_path: Path,
    sample_ids: list[str],
    n_genes: int = 50,
) -> None:
    """Generate a valid non-negative integer TSV count matrix with genuine Ensembl IDs."""
    import random
    from src.features.pathway.mapping import EnsemblToEntrezAdapter

    adapter = EnsemblToEntrezAdapter()
    genes = [r for r in adapter.gene_reference.records if r.gene_biotype == "protein_coding"][:n_genes]

    rng = random.Random(42)
    header = "gene_id\t" + "\t".join(sample_ids)
    lines = [header]

    for i, g in enumerate(genes):
        base = 200 + i * 20
        row = [g.ensembl_gene_id]
        for s in sample_ids:
            is_trt = "TRT" in s
            fold = 2.0 if (is_trt and i < 15) else (0.5 if (is_trt and i < 30) else 1.0)
            count = max(10, int(base * fold * rng.uniform(0.95, 1.05)))
            row.append(str(count))
        lines.append("\t".join(row))

    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _mock_deseq2_runner_factory(canonical_genes: list[str]):
    """Construct a deterministic mock DESeq2 runner that emulates Stage 7B output."""
    def mock_runner(contrast_dataset):
        from src.response_builder.models import Status as BuildStatus
        crs = []
        for c in contrast_dataset.contrasts:
            results = []
            for i, g_id in enumerate(canonical_genes):
                lfc = 1.8 if i < 15 else (-1.5 if i < 30 else 0.05)
                stat = 4.2 if i < 15 else (-3.8 if i < 30 else 0.2)
                p_val = 0.0001 if i < 30 else 0.65
                padj = 0.002 if i < 30 else 0.75
                results.append(
                    GeneDifferentialExpressionResult(
                        canonical_gene_id=g_id,
                        approved_symbol=f"SYM_{g_id[-4:]}",
                        base_mean=250.0,
                        log2_fold_change=lfc,
                        lfc_standard_error=0.25,
                        wald_statistic=stat,
                        p_value=p_val,
                        adjusted_p_value_bh=padj,
                    )
                )
            crs.append(
                DifferentialExpressionContrastResult(
                    contrast_id=c.contrast_id,
                    study_id=c.study_id,
                    experiment_id=c.experiment_id,
                    cohort_id=c.cohort_id,
                    relationship_id=c.relationship_id,
                    treatment_condition_id=c.treatment_condition_id,
                    matched_control_condition_ids=c.matched_control_condition_ids,
                    treatment_sample_ids=c.treatment_sample_ids,
                    control_sample_ids=c.control_sample_ids,
                    treatment_biological_replicate_ids=c.treatment_biological_replicate_ids,
                    control_biological_replicate_ids=c.control_biological_replicate_ids,
                    treatment_replicate_count=c.treatment_replicate_count,
                    control_replicate_count=c.control_replicate_count,
                    treatment_exposures=c.treatment_exposures,
                    agent_name=c.agent_name,
                    agent_identifier=c.agent_identifier,
                    vehicle=c.vehicle,
                    concentration_or_dose=c.concentration_or_dose,
                    concentration_or_dose_unit=c.concentration_or_dose_unit,
                    developmental_age_or_stage_at_exposure=c.developmental_age_or_stage_at_exposure,
                    treatment_collection_age_or_stage=c.treatment_collection_age_or_stage,
                    control_collection_age_or_stage=c.control_collection_age_or_stage,
                    exposure_duration=c.exposure_duration,
                    exposure_duration_unit=c.exposure_duration_unit,
                    organoid_context_ids=c.organoid_context_ids,
                    biological_source_ids=c.biological_source_ids,
                    gene_results=tuple(results),
                    excluded_genes=(),
                    status=ContrastStatus.ELIGIBLE,
                    total_input_genes_count=len(results),
                )
            )
        return DifferentialExpressionDataset(
            status=BuildStatus.PASS,
            findings=(),
            contrast_results=tuple(crs),
            source_asset_id="asset_synth",
            reference_identity="ensembl_112",
            builder_version="1.0.0",
        )
    return mock_runner


def _mock_gsea_runner(contrast_result):
    """Construct a mock GSEA runner emulating Stage 8C output."""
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
        for r in gene_list[:40]
    ]
    class MockGseaDataset:
        def __init__(self):
            self.contrast_id = contrast_result.contrast_id
            self.go_results = tuple(go_res)
            self.kegg_results = ()
            self.statistically_eligible_universe = tuple(univ)
            self.retained_non_entrez_genes = ()
    return MockGseaDataset()


def test_run_id_generation_and_uniqueness():
    """Verify Run ID format and guaranteed entropy uniqueness."""
    r1 = generate_run_id("GSE232218")
    r2 = generate_run_id("GSE232218")

    assert r1 != r2
    assert r1.startswith("RUN_")
    assert "GSE232218" in r1
    parts = r1.split("_")
    assert len(parts) >= 5  # RUN, YYYYMMDD, HHMMSS, DATASET, HASH


def test_canonical_storage_and_manifest(tmp_path: Path):
    """Verify CanonicalRunStore creates isolated directories and rejects overwrites."""
    store = CanonicalRunStore(base_dir=tmp_path / "runs")
    run_id = "RUN_TEST_001"
    run_dir = store.initialize_run_directory(run_id)

    assert run_dir.exists()
    assert run_dir.is_dir()

    # Re-initialization must fail-closed to prevent silent overwrite
    with pytest.raises(FileExistsError):
        store.initialize_run_directory(run_id)


def test_synthetic_bulk_count_pipeline_end_to_end(tmp_path: Path):
    """Verify end-to-end execution of Stages 1-8 on synthetic replicated count data."""
    matrix_file = tmp_path / "counts_synth.tsv"
    sample_ids = ["GSM_CTRL_1", "GSM_CTRL_2", "GSM_TRT_1", "GSM_TRT_2"]
    _create_synthetic_count_file(matrix_file, sample_ids, n_genes=50)

    meta = _build_synthetic_canonical_metadata(study_id="GSE_SYNTH_001")
    config = AnalysisRunConfig(
        dataset_id="GSE_SYNTH_001",
        input_path=matrix_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
    )

    import pandas as pd
    genes = pd.read_csv(matrix_file, sep="\t")["gene_id"].tolist()
    mock_de = _mock_deseq2_runner_factory(genes)

    res = run_governed_pipeline(
        config=config,
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_mock_gsea_runner,
    )

    assert res.is_success is True
    assert res.canonical_output_dir.exists()

    # Verify Stage records
    assert res.stage_records["stage_1_routing"].status == StageStatus.PASSED
    assert res.stage_records["stage_3_metadata"].status == StageStatus.PASSED
    assert res.stage_records["stage_5_ingestion"].status == StageStatus.PASSED
    assert res.stage_records["stage_6a_qc"].status == StageStatus.PASSED
    assert res.stage_records["stage_6b_harmonization"].status == StageStatus.PASSED
    assert res.stage_records["stage_6c_normalization"].status == StageStatus.PASSED
    assert res.stage_records["stage_7a_contrasts"].status == StageStatus.PASSED
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED

    # Stage 8B MUST be BLOCKED because single contrast cannot infer data-adaptive networks
    assert res.stage_records["stage_8b_coresponse"].status == StageStatus.BLOCKED
    assert "single-contrast" in res.stage_records["stage_8b_coresponse"].warnings[0]

    assert res.stage_records["stage_8c_pathway"].status == StageStatus.PASSED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.PASSED

    # Verify output artifacts
    manifest_path = res.canonical_output_dir / "run_manifest.json"
    assert manifest_path.exists()
    status_summary_path = res.canonical_output_dir / "stage_status.json"
    assert status_summary_path.exists()
    deseq2_csv = res.canonical_output_dir / "deseq2_results.csv"
    assert deseq2_csv.exists()
    ev_csv = res.canonical_output_dir / "chemical_gene_pathway_evidence.csv"
    assert ev_csv.exists()

    # Verify checksums recorded
    manifest_data = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert "deseq2_results.csv" in manifest_data["artifacts"]
    assert len(manifest_data["artifacts"]["deseq2_results.csv"]) == 64


def test_gsm_traceability_across_all_stages(tmp_path: Path):
    """Verify that original GSM identifiers are retained losslessly and never replaced by Run ID."""
    matrix_file = tmp_path / "counts_trace.tsv"
    sample_ids = ["GSM_CTRL_1", "GSM_CTRL_2", "GSM_TRT_1", "GSM_TRT_2"]
    _create_synthetic_count_file(matrix_file, sample_ids, n_genes=40)

    meta = _build_synthetic_canonical_metadata(study_id="GSE_GSM_TRACE")
    config = AnalysisRunConfig(
        dataset_id="GSE_GSM_TRACE",
        input_path=matrix_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
    )

    import pandas as pd
    genes = pd.read_csv(matrix_file, sep="\t")["gene_id"].tolist()
    mock_de = _mock_deseq2_runner_factory(genes)

    res = run_governed_pipeline(
        config=config,
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_mock_gsea_runner,
    )

    # 1. Check in DESeq2 CSV
    df = pd.read_csv(res.canonical_output_dir / "deseq2_results.csv")
    assert "treatment_gsm_ids" in df.columns
    assert "control_gsm_ids" in df.columns
    assert "GSM_TRT_1" in df["treatment_gsm_ids"].iloc[0]
    assert "GSM_CTRL_1" in df["control_gsm_ids"].iloc[0]

    # 2. Check in ConditionGeneResponseRegistry (Stage 8A)
    assert res.registry is not None
    rec = res.registry.records[0]
    assert "GSM_TRT_1" in rec.treatment_sample_ids
    assert "GSM_CTRL_1" in rec.control_sample_ids

    # 3. Check that Run ID does not replace GSMs
    assert res.run_id not in rec.treatment_sample_ids
    assert res.run_id != res.dataset_id


def test_biological_replication_guard_halts_inferential_analysis(tmp_path: Path):
    """Verify that under-replicated contrasts (N=1 vs N=1) halt before DESeq2 with BLOCKED status."""
    matrix_file = tmp_path / "counts_under_rep.tsv"
    sample_ids = ["GSM_CTRL_1", "GSM_TRT_1"]
    _create_synthetic_count_file(matrix_file, sample_ids, n_genes=30)

    meta = _build_synthetic_canonical_metadata(study_id="GSE_UNDER_REP", include_under_replicated=True)
    config = AnalysisRunConfig(
        dataset_id="GSE_UNDER_REP",
        input_path=matrix_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
    )

    res = run_governed_pipeline(config=config)

    # Exploratory stages passed
    assert res.stage_records["stage_6a_qc"].status == StageStatus.PASSED
    assert res.stage_records["stage_6c_normalization"].status == StageStatus.PASSED

    # Inferential DESeq2 gated
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.BLOCKED
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.SKIPPED
    assert res.stage_records["stage_8c_pathway"].status == StageStatus.SKIPPED
    assert res.manifest.overall_status == StageStatus.BLOCKED


def test_dnt_reference_label_quarantine(tmp_path: Path):
    """Verify that DNT reference labels in input metadata are quarantined from feature generation."""
    matrix_file = tmp_path / "counts_dnt.tsv"
    sample_ids = ["GSM_CTRL_1", "GSM_CTRL_2", "GSM_TRT_1", "GSM_TRT_2"]
    _create_synthetic_count_file(matrix_file, sample_ids, n_genes=40)

    meta = _build_synthetic_canonical_metadata(study_id="GSE_DNT_LEAK", include_dnt_labels=True)
    config = AnalysisRunConfig(
        dataset_id="GSE_DNT_LEAK",
        input_path=matrix_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
    )

    import pandas as pd
    genes = pd.read_csv(matrix_file, sep="\t")["gene_id"].tolist()
    mock_de = _mock_deseq2_runner_factory(genes)

    res = run_governed_pipeline(
        config=config,
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_mock_gsea_runner,
    )

    # Stage 8D evidence must contain strictly zero DNT outcome labels
    ev_df = pd.read_csv(res.canonical_output_dir / "chemical_gene_pathway_evidence.csv")
    for col in ev_df.columns:
        assert "dnt_label" not in col.lower()
        assert "outcome_label" not in col.lower()

    # Log file must record quarantine event
    log_content = (res.canonical_output_dir / "execution.log").read_text(encoding="utf-8")
    assert "Quarantined" in log_content
    assert "DNT reference label" in log_content


def test_repeat_run_isolation_and_no_overwrite(tmp_path: Path):
    """Verify that running the same dataset repeatedly produces independent run directories."""
    matrix_file = tmp_path / "counts_repeat.tsv"
    sample_ids = ["GSM_CTRL_1", "GSM_CTRL_2", "GSM_TRT_1", "GSM_TRT_2"]
    _create_synthetic_count_file(matrix_file, sample_ids, n_genes=35)

    meta = _build_synthetic_canonical_metadata(study_id="GSE_REPEAT")
    import pandas as pd
    genes = pd.read_csv(matrix_file, sep="\t")["gene_id"].tolist()
    mock_de = _mock_deseq2_runner_factory(genes)

    config1 = AnalysisRunConfig(
        dataset_id="GSE_REPEAT",
        input_path=matrix_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
    )
    res1 = run_governed_pipeline(config=config1, mock_deseq2_runner=mock_de, mock_gsea_runner=_mock_gsea_runner)

    config2 = AnalysisRunConfig(
        dataset_id="GSE_REPEAT",
        input_path=matrix_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
    )
    res2 = run_governed_pipeline(config=config2, mock_deseq2_runner=mock_de, mock_gsea_runner=_mock_gsea_runner)

    assert res1.run_id != res2.run_id
    assert res1.canonical_output_dir != res2.canonical_output_dir
    assert res1.canonical_output_dir.exists()
    assert res2.canonical_output_dir.exists()

    # Run index records both
    index_path = tmp_path / "runs" / "run_index.json"
    index_data = json.loads(index_path.read_text(encoding="utf-8"))
    assert res1.run_id in index_data["runs"]
    assert res2.run_id in index_data["runs"]


def test_published_deg_table_route_end_to_end(tmp_path: Path):
    """Verify that published differential expression tables execute end-to-end through Stage 8.
    
    Enforces:
    - Raw count QC and size factor normalization are marked NOT_APPLICABLE.
    - Raw-count DESeq2 is NOT re-run on published statistics.
    - Published statistics flow losslessly into Stage 8A, 8C, and 8D.
    - GSM/sample IDs are preserved.
    """
    fixture_path = Path("tests/fixtures/vpa_organoid_deg_published.tsv")
    assert fixture_path.exists(), f"Fixture missing: {fixture_path}"

    trt_samples = ["AB66V1", "AB66V2", "AB67V1", "AB67V2", "AB69V1", "AB69V2", "AB70V1", "AB70V2"]
    ctrl_samples = ["AB66C1", "AB66C2", "AB67C1", "AB67C2", "AB69C1", "AB69C2", "AB70C1", "AB70C2"]
    recs = []
    for i, s_id in enumerate(ctrl_samples):
        recs.append(
            RawSampleRecord(
                sample_id=s_id,
                attributes={
                    "condition": "control",
                    "control_type": "vehicle",
                    "compound": "DMSO",
                    "dose": "0.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": f"rep_{i+1}",
                },
                source_file="meta.csv",
                source_locator=f"row_{i+1}",
            )
        )
    for i, s_id in enumerate(trt_samples):
        recs.append(
            RawSampleRecord(
                sample_id=s_id,
                attributes={
                    "condition": "treatment",
                    "compound": "Valproic Acid",
                    "dose": "200.0",
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "exposure_start_stage": "Day 28",
                    "species": "Homo sapiens",
                    "cell_line": "H9",
                    "organoid": "cerebral organoid",
                    "region": "cortex",
                    "replicate": f"rep_{i+1}",
                },
                source_file="meta.csv",
                source_locator=f"row_{len(ctrl_samples)+i+1}",
            )
        )
    ctx = StudyContext(
        study_id="E-MTAB-15191",
        study_title="Human dorsal forebrain organoids exposed to valproate",
        source_type="public",
        public_accessions=({"namespace": "ArrayExpress", "identifier": "E-MTAB-15191", "url": None},),
        experiment_id="exp_01",
    )
    mapper = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h")
    meta, _ = mapper.map_study(ctx, recs, source_reference="meta.csv")

    config = AnalysisRunConfig(
        dataset_id="E-MTAB-15191",
        input_path=fixture_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        force_route="DIFFERENTIAL_EXPRESSION_PIPELINE",
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
    )

    res = run_governed_pipeline(
        config=config,
        mock_gsea_runner=_mock_gsea_runner,
    )

    assert res.is_success is True
    assert res.manifest.overall_status == StageStatus.PASSED

    # Invariants for published route
    assert res.stage_records["stage_1_routing"].status == StageStatus.PASSED
    assert res.stage_records["stage_5_ingestion"].status == StageStatus.PASSED
    assert res.stage_records["stage_6a_qc"].status == StageStatus.NOT_APPLICABLE
    assert res.stage_records["stage_6b_harmonization"].status == StageStatus.PASSED
    assert res.stage_records["stage_6c_normalization"].status == StageStatus.NOT_APPLICABLE
    assert res.stage_records["stage_7a_contrasts"].status == StageStatus.PASSED
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED

    # Stage 8 outputs
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    assert res.stage_records["stage_8b_coresponse"].status == StageStatus.BLOCKED
    assert res.stage_records["stage_8c_pathway"].status == StageStatus.PASSED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.PASSED

    # Artifacts exist and record sample IDs
    deseq2_csv = res.canonical_output_dir / "deseq2_results.csv"
    assert deseq2_csv.exists()
    df_de = pd.read_csv(deseq2_csv)
    assert "AB66V1" in df_de["treatment_gsm_ids"].iloc[0]
    assert "AB66C1" in df_de["control_gsm_ids"].iloc[0]

    # Verify Stage 8A & Stage 8D canonical metadata propagation
    reg_df = pd.read_csv(res.artifacts["condition_gene_response_registry.csv"])
    assert (reg_df["study_id"] == "E-MTAB-15191").all()
    assert (reg_df["compound_name"] == "Valproic Acid").all()
    assert (reg_df["dose_value"] == 200.0).all()
    assert (reg_df["exposure_duration"] == 24.0).all()
    assert (reg_df["developmental_stage"] == "Day 28").all()

    ev_files = [p for k, p in res.artifacts.items() if k.startswith("chemical_gene_pathway_evidence_")]
    assert len(ev_files) >= 1
    ev_df = pd.read_csv(ev_files[0])
    assert (ev_df["study_id"] == "E-MTAB-15191").all()
    assert (ev_df["compound_name"] == "Valproic Acid").all()
    assert (ev_df["dose_value"] == 200.0).all()


def test_processed_expression_route_blocks_deseq2(tmp_path: Path):
    """Verify that processed continuous expression (TPM/FPKM) strictly blocks DESeq2."""
    fixture_path = Path("tests/fixtures/gse232218_human_brain_organoid_tpm.tsv")
    assert fixture_path.exists(), f"Fixture missing: {fixture_path}"

    meta = {
        "study": {
            "study_id": "GSE232218",
            "study_title": "Human Cortical Organoids VPA Exposure",
        },
        "samples": [
            {"sample_id": "GSM7321024", "condition_id": "cond_vehicle", "biological_replicate_id": "rep1"},
            {"sample_id": "GSM7321026", "condition_id": "cond_vpa200", "biological_replicate_id": "rep1"},
            {"sample_id": "GSM7321027", "condition_id": "cond_vpa400", "biological_replicate_id": "rep1"},
        ],
        "sequencing_assays": [
            {
                "assay_id": "assay_gse232218",
                "sample_ids": ["GSM7321024", "GSM7321026", "GSM7321027"],
                "rna_seq_modality": "bulk_rna_seq",
            }
        ],
        "processing_provenance": {
            "expression_unit": "TPM",
            "transformation_scale": "linear",
            "normalization_method": "tpm",
            "software_pipeline": "Kallisto v0.48.0",
            "reference_annotation": "Ensembl Release 112",
        },
        "dnt_reference_evidence": [],
    }

    config = AnalysisRunConfig(
        dataset_id="GSE232218",
        input_path=fixture_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        force_route="PROCESSED_EXPRESSION_PIPELINE",
    )

    res = run_governed_pipeline(config=config)

    # Invariants for processed continuous route
    assert res.manifest.overall_status == StageStatus.BLOCKED
    assert res.stage_records["stage_6a_qc"].status == StageStatus.NOT_APPLICABLE
    assert res.stage_records["stage_6c_normalization"].status == StageStatus.NOT_APPLICABLE
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.BLOCKED
    assert "DESeq2 is strictly blocked" in res.stage_records["stage_7b_deseq2"].warnings[0]


def test_raw_reads_route_planning_and_gating(tmp_path: Path):
    """Verify that raw reads (FASTQ) route to quantification_bridge and gate before count QC."""
    fastq_file = tmp_path / "sample_reads_1.fastq.gz"
    fastq_file.write_bytes(b"@r1/1\nACGT\n+\nIIII\n")

    meta = {
        "study": {
            "study_id": "GSE_RAW_FASTQ",
            "study_title": "Synthetic FASTQ Study",
        },
        "sequencing_assays": [
            {
                "assay_id": "assay_raw_01",
                "sample_ids": ["GSM_RAW_01"],
                "rna_seq_modality": "bulk_rna_seq",
            }
        ],
        "dnt_reference_evidence": [],
    }

    config = AnalysisRunConfig(
        dataset_id="GSE_RAW_FASTQ",
        input_path=fastq_file,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        force_route="RAW_READ_PIPELINE",
    )

    res = run_governed_pipeline(config=config)

    assert res.manifest.overall_status == StageStatus.BLOCKED
    assert res.stage_records["stage_1_routing"].status == StageStatus.PASSED
    assert res.stage_records["stage_5_ingestion"].status == StageStatus.PASSED
    assert res.stage_records["stage_6a_qc"].status == StageStatus.BLOCKED
    assert "RAW_READ_ALIGNMENT_HANDOFF_REQUIRED" in res.stage_records["stage_6a_qc"].metrics["reason"]


def _build_mapper_metadata(
    study_id: str,
    ctrl_ids: list[str],
    trt_ids: list[str],
    input_format: str | None = None,
    asset_path: Path | None = None,
) -> dict:
    recs = []
    for i, s_id in enumerate(ctrl_ids):
        recs.append(RawSampleRecord(
            sample_id=s_id,
            attributes={
                "condition": "control", "control_type": "vehicle", "compound": "DMSO",
                "dose": "0.0", "dose_unit": "uM", "duration": "72", "duration_unit": "hours",
                "stage": "Day 42", "species": "Homo sapiens", "cell_line": "H9",
                "organoid": "forebrain organoid", "region": "cortex", "replicate": f"rep_{i+1}",
            },
            source_file="meta.csv", source_locator=f"ctrl_{i+1}",
        ))
    for i, s_id in enumerate(trt_ids):
        recs.append(RawSampleRecord(
            sample_id=s_id,
            attributes={
                "condition": "treatment", "compound": "Valproic Acid",
                "dose": "1000.0", "dose_unit": "uM", "duration": "72", "duration_unit": "hours",
                "stage": "Day 42", "species": "Homo sapiens", "cell_line": "H9",
                "organoid": "forebrain organoid", "region": "cortex", "replicate": f"rep_{i+1}",
            },
            source_file="meta.csv", source_locator=f"trt_{i+1}",
        ))
    ctx = StudyContext(
        study_id=study_id, study_title=f"Synthetic {study_id}", source_type="public",
        public_accessions=({"namespace": "GEO", "identifier": study_id, "url": None},),
        experiment_id="exp_01",
    )
    meta, _ = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h").map_study(ctx, recs, source_reference="meta.csv")
    for exp in meta.get("exposures", []):
        if isinstance(exp, dict):
            exp["developmental_age_or_stage_at_exposure"] = {"original_value": "Day 42", "normalized_value": "Day 42", "value_status": "reported", "assertion_provenance_ids": []}
    if input_format and asset_path:
        meta["input_data_assets"][0]["input_data_format"]["original_value"] = input_format
        meta["input_data_assets"][0]["input_data_format"]["normalized_value"] = input_format
        meta["input_data_assets"][0]["source_file_identifier_or_reference"]["original_value"] = str(asset_path)
        meta["input_data_assets"][0]["source_file_identifier_or_reference"]["normalized_value"] = str(asset_path)
    return meta


def test_processed_expression_route_limma_trend_end_to_end(tmp_path: Path):
    """Verify opted-in PROCESSED_EXPRESSION_PIPELINE executes limma-trend via dispatch_route_execution -> Stage 8."""
    import pandas as pd

    tpm_path = tmp_path / "gse_log2_tpm.tsv"
    genes = [f"ENSG0000000000{i}" for i in range(1, 10)]
    rows = []
    for idx, g in enumerate(genes):
        shift = 2.5 if idx < 3 else 0.0
        rows.append({
            "gene_id": g,
            "GSM_C1": -1.2 + idx * 0.3,
            "GSM_C2": -1.0 + idx * 0.3,
            "GSM_C3": -1.1 + idx * 0.3,
            "GSM_T1": -1.2 + idx * 0.3 + shift,
            "GSM_T2": -1.0 + idx * 0.3 + shift,
            "GSM_T3": -1.1 + idx * 0.3 + shift,
        })
    pd.DataFrame(rows).to_csv(tpm_path, sep="\t", index=False)

    meta = _build_mapper_metadata(
        study_id="GSE_PROC_LIMMA",
        ctrl_ids=["GSM_C1", "GSM_C2", "GSM_C3"],
        trt_ids=["GSM_T1", "GSM_T2", "GSM_T3"],
        input_format="processed_expression_matrix",
        asset_path=tpm_path,
    )
    meta["processing_provenance"] = {
        "expression_unit": "TPM",
        "transformation_scale": "log2",
        "normalization_method": "tpm",
        "software_pipeline": "RSEM v1.3.3",
        "reference_annotation": "Ensembl Release 112",
    }

    r_bin = r"C:/Users/chari/.r/R-4.4.3/bin/x64/Rscript.exe"
    if not Path(r_bin).exists():
        r_bin = "Rscript"

    config = AnalysisRunConfig(
        dataset_id="GSE_PROC_LIMMA",
        input_path=tpm_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        r_binary_path=r_bin,
        enable_processed_execution=True,
        enable_stage8c=True,
        enable_stage8d=True,
    )

    from src.pipeline.preflight import PreflightStatus, run_dataset_preflight
    pf = run_dataset_preflight(config, check_r_packages=False)
    assert pf.overall_status == PreflightStatus.READY

    res = run_governed_pipeline(config=config, mock_gsea_runner=_mock_gsea_runner)
    assert res.manifest.overall_status == StageStatus.PASSED
    assert res.stage_records["stage_1_routing"].metrics["route"] == "PROCESSED_EXPRESSION_PIPELINE"
    assert res.stage_records["stage_6a_qc"].status == StageStatus.NOT_APPLICABLE
    assert res.stage_records["stage_6c_normalization"].status == StageStatus.NOT_APPLICABLE
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED
    assert res.stage_records["stage_7b_deseq2"].metrics["engine"] == "limma-trend"
    assert res.stage_records["stage_7b_deseq2"].metrics["test_statistic"] == "moderated_t"
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    assert res.stage_records["stage_8c_pathway"].status == StageStatus.PASSED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.PASSED
    de_df = pd.read_csv(res.artifacts["deseq2_results.csv"])
    assert (de_df["analysis_method"] == "limma_trend").all()
    assert (de_df["test_statistic_type"] == "moderated_t").all()
    assert de_df["lfc_standard_error"].isna().all()
    reg_df = pd.read_csv(res.artifacts["condition_gene_response_registry.csv"])
    assert (reg_df["study_id"] == "GSE_PROC_LIMMA").all()
    assert (reg_df["compound_name"] == "Valproic Acid").all()
    assert (reg_df["dose_value"] == 1000.0).all()
    assert (reg_df["exposure_duration"] == 72.0).all()
    assert (reg_df["developmental_stage"] == "Day 42").all()
    ev_files = [p for k, p in res.artifacts.items() if k.startswith("chemical_gene_pathway_evidence_")]
    assert len(ev_files) >= 1
    ev_df = pd.read_csv(ev_files[0])
    assert (ev_df["compound_name"] == "Valproic Acid").all()
    assert (ev_df["dose_value"] == 1000.0).all()


def test_single_cell_route_gating_and_mixed_format_batch(tmp_path: Path):
    """Verify SINGLE_CELL_COUNT_PIPELINE blocks cleanly when disabled and mixed-format batch isolates blocks."""
    from src.pipeline.batch import BatchExecutionPlan, execute_governed_batch

    # 1. Disabled single-cell UMI route must block cleanly without falling into bulk read_matrix
    sc_dir = tmp_path / "sc_10x"
    sc_dir.mkdir()
    (sc_dir / "matrix.mtx.gz").write_bytes(b"placeholder")
    sc_cfg = AnalysisRunConfig(
        dataset_id="GSE_SC_DISABLED",
        input_path=sc_dir,
        canonical_metadata={"samples": [{"sample_id": "GSM_SC1", "condition_id": "c1"}]},
        output_base_dir=tmp_path / "runs",
        force_route="SINGLE_CELL_COUNT_PIPELINE",
        enable_single_cell_execution=False,
    )
    sc_res = run_governed_pipeline(config=sc_cfg)
    assert sc_res.manifest.overall_status == StageStatus.BLOCKED
    assert "Single-cell" in (sc_res.error_message or "")

    # 2. Mixed-format batch: blocked N=1 TPM + eligible published DE table
    tpm_n1 = Path("tests/fixtures/gse232218_human_brain_organoid_tpm.tsv")
    blocked_cfg = AnalysisRunConfig(
        dataset_id="GSE_BLOCKED_TPM",
        input_path=tpm_n1,
        canonical_metadata={
            "study": {"study_id": "GSE_BLOCKED_TPM", "study_title": "N=1 TPM"},
            "samples": [
                {"sample_id": "GSM7321024", "condition_id": "cond_vehicle", "biological_replicate_id": "rep1"},
                {"sample_id": "GSM7321026", "condition_id": "cond_vpa200", "biological_replicate_id": "rep1"},
            ],
            "sequencing_assays": [{"assay_id": "a1", "sample_ids": ["GSM7321024", "GSM7321026"], "rna_seq_modality": "bulk_rna_seq"}],
            "processing_provenance": {"expression_unit": "TPM", "transformation_scale": "linear", "normalization_method": "tpm"},
        },
        output_base_dir=tmp_path / "runs",
        force_route="PROCESSED_EXPRESSION_PIPELINE",
    )

    deg_fixture = Path("tests/fixtures/vpa_organoid_deg_published.tsv")
    deg_meta = _build_mapper_metadata(
        study_id="E-MTAB-15191",
        ctrl_ids=["AB66C1", "AB66C2", "AB67C1", "AB67C2"],
        trt_ids=["AB66V1", "AB66V2", "AB67V1", "AB67V2"],
    )
    deg_cfg = AnalysisRunConfig(
        dataset_id="E-MTAB-15191",
        input_path=deg_fixture,
        canonical_metadata=deg_meta,
        output_base_dir=tmp_path / "runs",
        force_route="DIFFERENTIAL_EXPRESSION_PIPELINE",
        enable_deg_execution=True,
        enable_stage8c=False,
        enable_stage8d=False,
    )

    plan = BatchExecutionPlan(
        configs=(blocked_cfg, deg_cfg),
        continue_on_failure=True,
        run_preflight=False,
        output_base_dir=tmp_path / "runs",
    )
    report = execute_governed_batch(plan)
    assert report.blocked_count == 1
    assert report.passed_count == 1
    assert report.dataset_results["GSE_BLOCKED_TPM"].status == "BLOCKED"
    assert report.dataset_results["E-MTAB-15191"].status == "PASSED"


def test_single_cell_h5ad_pseudobulk_end_to_end(tmp_path: Path):
    """Verify opted-in SINGLE_CELL_OBJECT_PIPELINE executes pseudobulk -> BULK_RAW_COUNT_PIPELINE -> Stage 8."""
    import h5py
    import numpy as np
    from scipy import sparse

    h5_path = tmp_path / "sc_test.h5ad"
    meta = _build_mapper_metadata(
        study_id="GSE_SC_PB",
        ctrl_ids=["GSM_SC_C1", "GSM_SC_C2"],
        trt_ids=["GSM_SC_T1", "GSM_SC_T2"],
        input_format="H5AD",
        asset_path=h5_path,
    )
    meta["sequencing_assays"][0]["rna_seq_modality"]["original_value"] = "scRNA_seq"
    meta["sequencing_assays"][0]["rna_seq_modality"]["normalized_value"] = "scRNA_seq"

    ctrl_cid = meta["conditions"][0]["condition_id"]
    trt_cid = meta["conditions"][1]["condition_id"]
    n_cells, n_genes = 100, 250
    gene_ids = [f"ENSG{100000 + i:011d}" for i in range(n_genes)]
    gene_symbols = [f"GENE_{i}" for i in range(n_genes)]
    gene_symbols[0] = "MT-CO1"
    cell_ids = [f"CELL_{j:04d}-1" for j in range(n_cells)]
    donors = [f"donor_{(j % 2) + 1}" for j in range(n_cells)]
    cell_types = ["cortical_neuron" for _ in range(n_cells)]
    conditions = [ctrl_cid if j < 50 else trt_cid for j in range(n_cells)]

    rng = np.random.default_rng(42)
    raw_counts = rng.poisson(5, size=(n_cells, n_genes)).astype(np.int64)
    csr = sparse.csr_matrix(raw_counts)
    with h5py.File(h5_path, "w") as f:
        xg = f.create_group("X")
        xg.attrs["encoding-type"] = "csr_matrix"
        xg.attrs["shape"] = csr.shape
        xg.create_dataset("data", data=csr.data)
        xg.create_dataset("indices", data=csr.indices)
        xg.create_dataset("indptr", data=csr.indptr)
        obs = f.create_group("obs")
        obs.attrs["_index"] = "cell_id"
        obs.create_dataset("cell_id", data=np.array(cell_ids, dtype=object))
        obs.create_dataset("donor_id", data=np.array(donors, dtype=object))
        obs.create_dataset("cell_type", data=np.array(cell_types, dtype=object))
        obs.create_dataset("condition_id", data=np.array(conditions, dtype=object))
        var = f.create_group("var")
        var.attrs["_index"] = "gene_id"
        var.create_dataset("gene_id", data=np.array(gene_ids, dtype=object))
        var.create_dataset("gene_symbol", data=np.array(gene_symbols, dtype=object))

    config = AnalysisRunConfig(
        dataset_id="GSE_SC_PB",
        input_path=h5_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        enable_single_cell_execution=True,
        enable_stage8a=True,
        enable_stage8b=False,
        enable_stage8c=True,
        enable_stage8d=True,
    )
    res = run_governed_pipeline(
        config=config,
        mock_deseq2_runner=_mock_deseq2_runner_factory(gene_ids),
        mock_gsea_runner=_mock_gsea_runner,
    )
    assert res.manifest.overall_status == StageStatus.PASSED
    assert res.stage_records["stage_1_routing"].metrics["route"] == "SINGLE_CELL_OBJECT_PIPELINE"
    assert res.stage_records["stage_5_ingestion"].status == StageStatus.PASSED
    assert "pseudobulk_counts.tsv" in res.artifacts
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    assert res.stage_records["stage_8c_pathway"].status == StageStatus.PASSED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.PASSED
    import pandas as pd
    reg_df = pd.read_csv(res.artifacts["condition_gene_response_registry.csv"])
    assert (reg_df["study_id"] == "GSE_SC_PB").all()
    assert (reg_df["compound_name"] == "Valproic Acid").all()
    assert (reg_df["dose_value"] == 1000.0).all()
    assert (reg_df["exposure_duration"] == 72.0).all()
    assert (reg_df["developmental_stage"] == "Day 42").all()
    ev_files = [p for k, p in res.artifacts.items() if k.startswith("chemical_gene_pathway_evidence_")]
    assert len(ev_files) >= 1
    ev_df = pd.read_csv(ev_files[0])
    assert (ev_df["compound_name"] == "Valproic Acid").all()
    assert (ev_df["dose_value"] == 1000.0).all()


def test_multi_contrast_memory_bounded_stage8d(tmp_path: Path):
    """Verify multi-contrast Stage 8D executes per-contrast streaming and produces exact master + per-contrast CSVs."""
    gene_ids = ["ENSG00000141510", "ENSG00000171862", "ENSG00000134057"]
    samples = [f"GSM_MC{i}" for i in range(1, 10)]
    counts_path = tmp_path / "counts.tsv"
    rows = ["Geneid\t" + "\t".join(samples)]
    for g in gene_ids:
        rows.append(f"{g}\t" + "\t".join(["100"] * len(samples)))
    counts_path.write_text("\n".join(rows), encoding="utf-8")

    recs = []
    for i, s in enumerate(samples[:3]):
        recs.append(RawSampleRecord(sample_id=s, attributes={"condition": "control", "control_type": "vehicle", "compound": "DMSO", "dose": "0.0", "dose_unit": "uM", "duration": "24", "duration_unit": "hours", "exposure_start_stage": "Day 14", "species": "Homo sapiens", "cell_line": "H9", "organoid": "forebrain organoid", "region": "cortex", "replicate": s}, source_file="m.csv", source_locator=s))
    for i, s in enumerate(samples[3:6]):
        recs.append(RawSampleRecord(sample_id=s, attributes={"condition": "treatment", "compound": "Valproic Acid", "dose": "100.0", "dose_unit": "uM", "duration": "24", "duration_unit": "hours", "exposure_start_stage": "Day 14", "species": "Homo sapiens", "cell_line": "H9", "organoid": "forebrain organoid", "region": "cortex", "replicate": s}, source_file="m.csv", source_locator=s))
    for i, s in enumerate(samples[6:9]):
        recs.append(RawSampleRecord(sample_id=s, attributes={"condition": "treatment", "compound": "Valproic Acid", "dose": "500.0", "dose_unit": "uM", "duration": "24", "duration_unit": "hours", "exposure_start_stage": "Day 14", "species": "Homo sapiens", "cell_line": "H9", "organoid": "forebrain organoid", "region": "cortex", "replicate": s}, source_file="m.csv", source_locator=s))

    ctx = StudyContext(study_id="GSE_MC_8D", study_title="Multi-contrast Stage 8D test", source_type="public", experiment_id="exp_mc")
    meta, _ = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h").map_study(ctx, recs, source_reference="m.csv")

    config = AnalysisRunConfig(
        dataset_id="GSE_MC_8D",
        input_path=counts_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        enable_stage8a=True,
        enable_stage8b=False,
        enable_stage8c=True,
        enable_stage8d=True,
    )
    res = run_governed_pipeline(config=config, mock_deseq2_runner=_mock_deseq2_runner_factory(gene_ids), mock_gsea_runner=_mock_gsea_runner)
    assert res.manifest.overall_status == StageStatus.PASSED
    s8d = res.stage_records["stage_8d_evidence"]
    assert s8d.status == StageStatus.PASSED
    assert s8d.metrics["contrasts_evaluated"] == 2
    assert s8d.metrics["is_qc_valid"] is True

    master_df = pd.read_csv(res.artifacts["chemical_gene_pathway_evidence.csv"])
    assert len(master_df) == s8d.metrics["total_evidence_records"]
    assert set(master_df["dose_value"].dropna().unique()) == {100.0, 500.0}
    per_c_files = [p for k, p in res.artifacts.items() if k.startswith("chemical_gene_pathway_evidence_")]
    assert len(per_c_files) == 2
    assert sum(len(pd.read_csv(p)) for p in per_c_files) == len(master_df)
